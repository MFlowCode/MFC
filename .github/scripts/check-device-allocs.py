#!/usr/bin/env python3
"""Fail if a GPU kernel in an AMD build can reach a device heap allocator.

Usage: check-device-allocs.py [--allowlist FILE] BINARY_OR_DIR...

A directory is searched for bin/{simulation,pre_process,post_process}. For each binary, the AMDGPU code objects
embedded in it (.llvm.offloading for amdflang, else anywhere in the file) are disassembled with llvm-objdump, a call
graph is built from the s_getpc_b64/s_add_u32 call sequences, and every kernel that reaches an allocator (device
malloc, __llvm_libc::gpu::allocate, __kmpc_alloc_shared, __cray_device_alloc_vla, ...) is reported with its source
routine and call path. Kernels named in the allowlist (module::routine, a reason per entry) are reported but pass.
Needs llvm-objdump on PATH (AFAR's lib/llvm/bin); no GPU.
"""

import argparse
import concurrent.futures
import os
import re
import struct
import subprocess
import sys
import tempfile
from collections import defaultdict, deque

ALLOC = re.compile(r"^(malloc|calloc|realloc|__kmpc_alloc_shared|__ockl_dm_alloc|__cray_device_alloc\w*)$|gpu8allocate")
KERNEL_PREFIX = re.compile(r"^__omp_offloading_[0-9a-f]+_[0-9a-f]+_")
TARGETS = ("simulation", "pre_process", "post_process")


def section(data, name):
    """Bytes of the named section of a 64-bit little-endian ELF, or None."""
    if data[:4] != b"\x7fELF":
        return None
    shoff = struct.unpack_from("<Q", data, 0x28)[0]
    shentsize, shnum, shstrndx = struct.unpack_from("<HHH", data, 0x3A)
    hdr = [struct.unpack_from("<IIQQQQ", data, shoff + i * shentsize) for i in range(shnum)]
    strtab = hdr[shstrndx]
    for sh_name, _, _, _, off, size in hdr:
        start = strtab[4] + sh_name
        if data[start : data.index(b"\0", start)].decode() == name:
            return data[off : off + size]
    return None


def code_objects(path):
    """Every AMDGPU ELF (e_machine 0xE0) embedded in the binary at path."""
    data = open(path, "rb").read()
    blob = section(data, ".llvm.offloading") or data
    i = blob.find(b"\x7fELF")
    while i >= 0:
        if blob[i + 18] == 0xE0:
            shoff = struct.unpack_from("<Q", blob, i + 0x28)[0]
            shentsize, shnum = struct.unpack_from("<HH", blob, i + 0x3A)
            yield blob[i : i + shoff + shentsize * shnum]
        i = blob.find(b"\x7fELF", i + 4)


def call_graph(co):
    """(kernels, callees by function) of one code object."""
    with tempfile.NamedTemporaryFile(suffix=".co") as f:
        f.write(co)
        f.flush()
        syms = subprocess.run(["llvm-objdump", "-t", f.name], capture_output=True, text=True, check=True).stdout
        dis = subprocess.run(["llvm-objdump", "-d", f.name], capture_output=True, text=True, check=True).stdout
    kernels = {m.group(1) for m in re.finditer(r"\s(\S+)\.kd$", syms, re.M)}
    addr = {int(m.group(1), 16): m.group(2) for m in re.finditer(r"^([0-9a-f]+) <(.+)>:$", dis, re.M)}
    calls, cur, pc = defaultdict(set), None, None
    for ln in dis.splitlines():
        m = re.match(r"^[0-9a-f]+ <(.+)>:$", ln)
        if m:
            cur, pc = m.group(1), None
        elif m := re.search(r"s_getpc_b64.*// ([0-9A-F]+):", ln):
            pc = int(m.group(1), 16) + 4  # s_getpc returns the address of the next instruction
        elif pc is not None and (m := re.search(r"s_add_u32 s\d+, s\d+, (0x[0-9a-f]+)", ln)):
            off = int(m.group(1), 16)
            target = addr.get(pc + (off - (1 << 32) if off >= 1 << 31 else off))
            if target:
                calls[cur].add(target)
            pc = None
    return kernels, calls


def alloc_path(kernel, calls):
    """Shortest call path from kernel to an allocator, or None."""
    prev, todo = {kernel: None}, deque([kernel])
    while todo:
        f = todo.popleft()
        if ALLOC.search(f):
            path = []
            while f:
                path.append(f)
                f = prev[f]
            return path[::-1]
        for c in sorted(calls.get(f, ())):
            if c not in prev:
                prev[c] = f
                todo.append(c)
    return None


def routine(sym):
    """Fortran source routine of a kernel or function: _QMm_ibmPs_foo_l94 (amdflang) -> m_ibm::s_foo (line 94)."""
    name = KERNEL_PREFIX.sub("", sym)
    if m := re.match(r"_QM(\w+?)P(\w+?)(?:_l(\d+))?(\.\..*)?$", name):  # amdflang
        mod, proc, line = m.groups()[:3]
    elif m := re.match(r"(\w+)\$(\w+)_\$ck_L(\d+)", name):  # CCE
        proc, mod, line = m.groups()
    else:
        return name
    return f"{mod}::{proc}" + (f" (line {line})" if line else "")


def scan(path):
    """(number of kernels, {kernel routine: call path}) of one binary."""
    hits, n = {}, 0
    for co in code_objects(path):
        kernels, calls = call_graph(co)
        n += len(kernels)
        for k in sorted(kernels):
            p = alloc_path(k, calls)
            if p:
                hits[routine(k)] = " -> ".join(routine(s) for s in p[1:])
    return n, hits


def binaries(paths):
    for p in paths:
        if os.path.isdir(p):
            for root, _, files in os.walk(p):
                if os.path.basename(root) == "bin":
                    yield from (os.path.join(root, t) for t in TARGETS if t in files)
        else:
            yield p


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--allowlist", help="file of 'module::routine  reason' lines")
    ap.add_argument("paths", nargs="+")
    args = ap.parse_args()

    allowed = {}
    if args.allowlist:
        for raw in open(args.allowlist):
            ln = raw.split("#", 1)[0].strip()
            if ln:
                name, _, reason = ln.partition(" ")
                if not reason.strip():
                    sys.exit(f"{args.allowlist}: entry '{name}' has no reason")
                allowed[name] = reason.strip()

    bins = sorted(set(binaries(args.paths)))
    if not bins:
        sys.exit("no binaries found in " + " ".join(args.paths))
    failed, total = False, 0
    with concurrent.futures.ThreadPoolExecutor() as pool:
        for b, (n, hits) in zip(bins, pool.map(scan, bins)):
            total += n
            bad = {k: v for k, v in hits.items() if k.split(" (")[0] not in allowed}
            print(f"{b}: {n} kernels, {len(hits)} reach a device allocator, {len(bad)} not allowlisted")
            for k, v in sorted(hits.items()):
                print(f"  {'ERROR' if k in bad else 'allowed'}: {k}\n      via {v}")
            failed |= bool(bad)
    if total == 0:
        sys.exit("no GPU kernels found: is this a GPU build?")
    if failed:
        print("\nGPU kernels must not allocate on the device heap: see 'Device heap allocations in kernels' in")
        print("docs/documentation/gpuParallelization.md.")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
