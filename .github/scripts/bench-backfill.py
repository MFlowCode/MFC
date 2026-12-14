#!/usr/bin/env python3
"""Recompute the derived fields of every line of a benchmark history from the files at its commit.

    bench-backfill.py <benchmarks.jsonl> <MFC clone with full history> > corrected.jsonl

For use after bench-record.py changes a rule: a lane's `env` and a case's `cmd` must be one rule over
the whole history, or the dashboard reads a change of rule as a change of compiler or harness.
- `env`: environment() at the line's commit.
- `cmd`: rebuilt as bench.py ran the case at that commit (RUN below): the invocation's arguments
  are the ones whose definition() reproduces the stored `def`, the build configuration is
  MFCConfig's defaults with the lane's offload model, and the variables are fault_diagnostic_env()'s
  on the AMD lanes, where ROCm's debug agent is reachable. A `cmd` the recorder wrote from what
  ran is kept; one that differs from the rebuild is reported.
- `dflt`: the defaults the case uses that changed since the lane's previous line.
Lines are written in their order, otherwise unchanged. On stderr: each point where a lane's `env`,
or a case's `cmd`, now changes and the stored value did not, and each `dflt`.
"""

import importlib.util
import itertools
import json
import re
import sys
from datetime import datetime
from pathlib import Path

import yaml

spec = importlib.util.spec_from_file_location("bench_record", Path(__file__).with_name("bench-record.py"))
bench_record = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench_record)

# How bench.py has called `mfc.sh run` since 2026-08; a commit whose bench.py says otherwise stops the backfill.
RUN = '["./mfc.sh", "run", case.path] + ["--targets"] + [t.name for t in targets] + ["--output-summary", summary_filepath] + case.args + ["--", "--gbpp", str(ARG("mem"))]'
AMD = ("frontier", "frontier_amd")
GPU = {"acc": "acc", "omp": "mp"}


def rebuilt(r, slug, read):
    """`cmd` of a case as bench.py ran it at the line's commit, or None if no invocation reproduces `def`."""
    bench = read("toolchain/mfc/bench.py").decode()
    if RUN not in bench:
        sys.exit(f"{r['sha'][:9]}: bench.py no longer runs cases as RUN says; update RUN")
    targets = re.search(r"DEFAULT_TARGET_NAMES = (\[.*\])", read("toolchain/mfc/cli/commands.py").decode()).group(1)
    config = read("toolchain/mfc/state.py").decode().split("class MFCConfig", 1)[1].split("def ", 1)[0]
    lock = {k: v == "True" for k, v in re.findall(r"(\w+): bool = (\w+)", config)} | {"gpu": GPU.get(r["interface"], "no")}
    env = {}
    if "fault_diagnostic_env" in bench and r["cluster"] in AMD:
        env = {"HSA_TOOLS_LIB": re.search(r'ROCM_DEBUG_AGENT = "(.+)"', read("toolchain/mfc/gpu_diagnostics.py").decode()).group(1)}
    case = f"benchmarks/{slug.strip()}/case.py"
    args = next((c.get("args") or [] for c in yaml.safe_load(read("toolchain/bench.yaml")) if c["slug"].strip() == slug.strip()), [])
    gpu = ["--gpu", GPU[r["interface"]]] if r["device"] == "gpu" else []
    for mem, flag, n in itertools.product(("4", "1"), (r["cluster"], "phoenix-bench"), range(1, 17)):
        rest = ["-c", flag, *gpu, "-n", str(n)]
        if bench_record.definition({"path": case, "args": args + rest}, ["bench", "--mem", mem, "-o", "x", "--", *rest], read) == r["cases"][slug]["def"]:
            command = ["run", case, "--targets", *json.loads(targets), "--output-summary", "x", *args, *rest, "--", "--gbpp", mem]
            return bench_record.harness(command, lock, env)
    return None


def main(history: str, clone: str) -> None:
    with open(history) as f:
        records = [json.loads(line) for line in f if line.strip()]
    readers, envs, dflts, params, missing = {}, {}, {}, {}, []
    read = lambda sha: readers.setdefault(sha, bench_record.git_reader(sha, clone))  # noqa: E731
    stored = {"env": 0, "cmd": 0, "dflt": 0}
    when = lambda r: datetime.fromisoformat(r["date"].replace("Z", "+00:00"))  # noqa: E731
    last = {}  # (lane, case or None) -> (stored value, new value, sha) of its previous line in time
    for r in sorted(records, key=when):
        sha, lane = r["sha"], (r["cluster"], r["device"], r["interface"], r.get("hardware", ""))
        name = "-".join(filter(None, lane))
        if (sha, r["cluster"]) not in envs:
            envs[sha, r["cluster"]] = bench_record.environment(r["cluster"], read(sha))
        if sha not in dflts:
            dflts[sha] = bench_record.defaults(read(sha))
        old, new = r.get("env", ""), envs[sha, r["cluster"]]
        if lane in last and last[lane][1] != new and last[lane][0] == old:
            print(f"{name}: env {last[lane][1]} -> {new} by {r['date'][:10]} {sha[:9]} (#{r.get('pr')}), stored env stayed {old}", file=sys.stderr)
        last[lane] = (old, new, sha)
        stored["env"] += r.get("env") != new
        r["env"] = new
        for slug, c in r["cases"].items():
            cmd = rebuilt(r, slug, read(sha))
            if cmd is None:
                missing.append(f"{name} {slug} {sha[:9]}")
            if c.get("cmd") and c["cmd"] != cmd:  # the recorder's, from what ran: kept, and it says the rebuild is off
                print(f"{name} {slug} {sha[:9]}: recorded cmd {c['cmd']}, rebuilt {cmd}", file=sys.stderr)
                cmd = c["cmd"]
            prev = last.get((lane, slug))
            if prev and prev[1] != cmd and prev[0] == c.get("def"):
                print(f"{name} {slug}: cmd {prev[1]} -> {cmd} by {r['date'][:10]} {sha[:9]} (#{r.get('pr')}), def stayed {c.get('def')}", file=sys.stderr)
            if (sha, slug) not in params:
                params[sha, slug] = bench_record.case_params(f"benchmarks/{slug.strip()}/case.py", r["device"], read(sha))
            changed = bench_record.default_changes(dflts[prev[2]], dflts[sha], params[sha, slug] or {}) if prev else []
            if changed:
                print(f"{name} {slug}: defaults by {r['date'][:10]} {sha[:9]} (#{r.get('pr')}): {', '.join(changed)}", file=sys.stderr)
            stored["cmd"] += c.get("cmd") != cmd
            stored["dflt"] += c.get("dflt") != (changed or None)
            c.pop("dflt", None)
            c.update({k: v for k, v in (("cmd", cmd), ("dflt", changed)) if v})
            last[lane, slug] = (c.get("def"), cmd, sha)
    for r in records:
        print(json.dumps(r, separators=(",", ":"), sort_keys=True))
    print(f"{len(records)} lines; new values: " + ", ".join(f"{v} {k}" for k, v in stored.items()), file=sys.stderr)
    if missing:
        sys.exit(f"no invocation reproduces the stored def of {len(missing)} cases, e.g. {missing[:3]}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
