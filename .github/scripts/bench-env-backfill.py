#!/usr/bin/env python3
"""Recompute `env` for every line of a benchmark history, from the files at each line's commit.

    bench-env-backfill.py <benchmarks.jsonl> <MFC clone with full history> > corrected.jsonl

For use after environment() in bench-record.py changes what it hashes: a lane's `env` has to be one
rule over its whole history, or the dashboard marks a change of rule as a change of compiler. Lines
are written in their order, otherwise unchanged. On stderr: each point where a lane's `env` now
changes and the stored `env` did not, i.e. a change of compiler or environment the history missed.
"""

import importlib.util
import json
import subprocess
import sys
from pathlib import Path

spec = importlib.util.spec_from_file_location("bench_record", Path(__file__).with_name("bench-record.py"))
bench_record = importlib.util.module_from_spec(spec)
spec.loader.exec_module(bench_record)


def main(history: str, clone: str) -> None:
    files = {}

    def reader(sha):
        def read(path):
            if (sha, path) not in files:
                p = subprocess.run(["git", "-C", clone, "show", f"{sha}:{path}"], capture_output=True, check=False)
                files[sha, path] = p.stdout if p.returncode == 0 else None
            if files[sha, path] is None:
                raise OSError(f"{path} not at {sha}")
            return files[sha, path]

        return read

    with open(history) as f:
        records = [json.loads(line) for line in f if line.strip()]
    envs, changed = {}, 0
    last = {}  # lane -> (old env, new env) of its previous line in time
    for r in sorted(records, key=lambda r: r["date"]):
        key = (r["sha"], r["cluster"])
        if key not in envs:
            envs[key] = bench_record.environment(r["cluster"], reader(r["sha"]))
        lane = (r["cluster"], r["device"], r["interface"], r.get("hardware", ""))
        old, new = r.get("env", ""), envs[key]
        if lane in last and last[lane][1] != new and last[lane][0] == old:
            print(f"{'-'.join(filter(None, lane))}: env {last[lane][1]} -> {new} by {r['date'][:10]} {r['sha'][:9]} (#{r.get('pr')}), stored env stayed {old}", file=sys.stderr)
        last[lane] = (old, new)
    for r in records:
        new = envs[r["sha"], r["cluster"]]
        changed += r.get("env") != new
        r["env"] = new
        print(json.dumps(r, separators=(",", ":"), sort_keys=True))
    print(f"{changed} of {len(records)} lines have a new env", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
