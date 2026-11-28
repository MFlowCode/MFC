#!/usr/bin/env python3
"""Turn one benchmark result file into one line of the benchmark history.

    bench-record.py <bench.yaml> <cluster> <device> <interface> <sha> <date> <subject> [hardware] [compare.json]

Run from the root of the benchmarked checkout. Prints a JSON object: the commit (hash, date,
subject, pull request), the lane (with the GPU model where a cluster has several), and for each case its grind time (ns per grid point, equation and RK
stage) and `def`, a hash of what the case is: its input file, its arguments and the
benchmark invocation. A grind time is only comparable with another of the same `def`, and of
the same `env`: a hash of what sets the cluster's compiler and environment at that commit (see environment()).
With compare.json (the API's `compare/<previously benchmarked commit>...<sha>`), the line also
lists `covers`: every commit since the previous benchmark, as [sha, subject, pull request]. Any
of them can be behind a change in the numbers.
The history (one such line per lane per scheduled run) feeds docs/dashboard/benchmarks.html.
"""

import hashlib
import json
import math
import re
import sys

import yaml


def definition(description: dict, invocation: list, read=None) -> str:
    """Hash of what a case is. `read(path)` returns the input file's bytes (default: from disk)."""
    # Left out because they vary with the runner or node, not the case: the output path
    # (-o <file>), the GPU ids (-g <ids...>) and the checkout the input file sits in.
    def stable(args):
        out, skip = [], None
        for a in args or []:
            if skip == "-o" or (skip == "-g" and a.isdigit()):
                skip = None if skip == "-o" else skip
                continue
            skip = a if a in ("-o", "--output", "-g", "--gpus") else None
            if skip in ("--output", "--gpus"):
                skip = skip[1:3]
            if skip is None:
                out.append(a)
        return out

    path = description.get("path") or ""
    path = path[path.rfind("benchmarks/") :] if "benchmarks/" in path else path
    h = hashlib.sha1(json.dumps([stable(description.get("args")), stable(invocation)]).encode())
    try:
        h.update(read(path) if read else open(path, "rb").read())
    except (OSError, ValueError):
        pass
    return h.hexdigest()[:10]


PR = re.compile(r"\(#(\d+)\)\s*$")  # a squash merge's subject ends with its pull request number


def covers(compare_path: str) -> list:
    try:
        with open(compare_path) as f:
            commits = json.load(f).get("commits", [])
    except (OSError, ValueError):
        return []
    out = []
    for c in commits:
        subject = (c.get("commit", {}).get("message") or "").split("\n")[0]
        pr = PR.search(subject)
        out.append([c.get("sha"), subject, int(pr.group(1)) if pr else None])
    return out


SLUGS = {"frontier": "f", "frontier_amd": "famd", "phoenix": "p"}  # each cluster's `mfc.sh load -c` slug
TEMPLATES = {"phoenix": "phoenix-bench"}  # the batch template a lane runs with (`-c`), when not named after the cluster

TEST = re.compile(r"""\$\{?u_c\}?"?\s+['"]?(==|=|!=)['"]?\s+['"]?([\w-]+)""")  # modules.sh's test of the slug
QUIET = ("log", "log_n", "ok", "warn", "error", "echo")  # messages: they change no environment


def loader_lines(text: str, slug: str) -> list:
    """The commands toolchain/bootstrap/modules.sh runs only for some computers, and runs for `slug`.

    A line counts when every `if`/`elif`/`else` arm around it holds for the slug and at least one
    of them tests the slug (`"$u_c" == 'famd'`, `!= 'c'`, ...): so AFAR's path counts for famd
    alone, and the loader's code for every computer counts for none. A test of anything else
    (the mode, a file) may hold. Comments, messages and the if/fi lines themselves are left out,
    so moving a command into a new branch changes nothing while it still runs.
    """

    def arm(cond: str):  # -> (holds, tests the slug)
        holds, about, op = True, False, "&&"
        for part in re.split(r"(&&|\|\|)", cond):
            if part in ("&&", "||"):
                op = part
                continue
            m = TEST.search(part)
            value = (m.group(2) == slug) == (m.group(1) != "!=") if m else True
            about |= bool(m)
            holds = (holds and value) if op == "&&" else (holds or value)
        return holds, about

    stack, out = [], []  # per open `if`: [this arm holds, it depends on the slug, an earlier arm surely ran, the chain tests the slug]
    for raw in text.splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or line == "then":
            continue
        word, _, rest = line.partition(" ")
        cond = re.sub(r";?\s*then$", "", rest)
        if word == "if" and not re.search(r"\bfi$", line):  # (a one-line if is a command)
            holds, about = arm(cond)
            stack.append([holds, about, holds and about, about])
        elif word == "elif" and stack:
            holds, about = arm(cond)
            _, _, taken, tested = stack[-1]
            stack[-1] = [holds and not taken, about or tested, taken or (holds and about), tested or about]
        elif word == "else" and stack:
            _, _, taken, tested = stack[-1]
            stack[-1] = [not taken, tested, True, tested]
        elif word == "fi" and stack:
            stack.pop()
        elif word not in QUIET and all(f[0] for f in stack) and any(f[1] for f in stack):
            out.append(line)
    return out


def environment(cluster: str, read=None) -> str:
    """Hash of what decides the cluster's compiler and environment, as the repository states it.

    Each lane builds and runs after `mfc.sh load -c <slug>`, and its jobs run from the cluster's batch
    template, so the hash covers: the slug's lines of toolchain/modules (module set and variables),
    the commands toolchain/bootstrap/modules.sh runs for that slug (e.g. Frontier AMD's AFAR path,
    see loader_lines), and toolchain/templates/<cluster>.mako. A change to another computer's
    lines leaves it alone. `read(path)` returns a file's bytes at the benchmarked commit (default:
    from disk); a file that is not there adds nothing.
    """

    def text(path):
        try:
            return (read(path) if read else open(path, "rb").read()).decode(errors="replace")
        except (OSError, ValueError):
            return ""

    slug = SLUGS.get(cluster, cluster)
    modules = [line.strip() for line in text("toolchain/modules").splitlines() if re.match(rf"^{slug}(-|\s)", line)]
    loader = loader_lines(text("toolchain/bootstrap/modules.sh"), slug)
    template = text(f"toolchain/templates/{TEMPLATES.get(cluster, cluster)}.mako")
    return hashlib.sha1(json.dumps([modules, loader, template]).encode()).hexdigest()[:10]


def record(path: str, cluster: str, device: str, interface: str, sha: str, date: str, subject: str, hardware: str = "", compare: str = "", read=None) -> dict:
    with open(path) as f:
        data = yaml.safe_load(f)

    invocation = (data.get("metadata") or {}).get("invocation") or []
    cases = {}
    for slug, case in (data.get("cases") or {}).items():
        grind = ((case.get("output_summary") or {}).get("simulation") or {}).get("grind")
        if isinstance(grind, (int, float)) and math.isfinite(grind):
            cases[slug] = {"grind": grind, "def": definition(case.get("description") or {}, invocation, read)}

    pr = PR.search(subject)
    return {"sha": sha, "date": date, "subject": subject, "pr": int(pr.group(1)) if pr else None, "cluster": cluster, "device": device, "interface": interface, "hardware": hardware, "env": environment(cluster, read), "covers": covers(compare) if compare else [], "cases": cases}


if __name__ == "__main__":
    if len(sys.argv) not in (8, 9, 10):
        sys.exit(__doc__)
    rec = record(*sys.argv[1:])
    if not rec["cases"]:
        sys.exit(f"{sys.argv[1]}: no case with a grind time")
    print(json.dumps(rec, separators=(",", ":"), sort_keys=True))
