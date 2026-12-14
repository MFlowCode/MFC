#!/usr/bin/env python3
"""Turn one benchmark result file into one line of the benchmark history.

    bench-record.py <bench.yaml> <cluster> <device> <interface> <sha> <date> <subject> [hardware] [compare.json] [base]

Run from the root of the benchmarked checkout. Prints a JSON object: the commit (hash, date,
subject, pull request), the lane (with the GPU model where a cluster has several), and for each case:
- `grind`: grind time (ns per grid point, equation and RK stage);
- `def`: hash of what the case is (its input file, its arguments and the benchmark invocation);
- `cmd`: hash of how bench.py ran it (the `mfc.sh run` arguments, build configuration and
  variables it added: see harness());
- `dflt`, with `base`: the MFC defaults the case uses that changed since `base` (see defaults()).
A grind time is only comparable with another of the same `def`, `cmd` and `env`: a hash of what
sets the cluster's compiler and environment at that commit (see environment()). A `dflt` is a code
change and only flagged. With compare.json (the API's `compare/<base>...<sha>`), the line also
lists `covers`: every commit since the previous benchmark, as [sha, subject, pull request]. Any
of them can be behind a change in the numbers.
The history (one such line per lane per scheduled run) feeds docs/dashboard/benchmarks.html.
"""

import ast
import functools
import hashlib
import json
import math
import re
import subprocess
import sys
from pathlib import Path

import yaml


def in_repo(path: str) -> str:
    """A case file's path from benchmarks/ on, whichever checkout it sits in."""
    return path[path.rfind("benchmarks/") :] if "benchmarks/" in path else path


def stable(args) -> list:
    """`args` without what varies with the runner or node, not the case: the output paths
    (-o, --output-summary) and the GPU ids (-g <ids...>)."""
    out, drop = [], None
    for a in args or []:
        if drop == "value" or (drop == "ids" and a.isdigit()):
            drop = None if drop == "value" else drop
            continue
        drop = "value" if a in ("-o", "--output", "--output-summary") else "ids" if a in ("-g", "--gpus") else None
        if drop is None:
            out.append(a)
    return out


def definition(description: dict, invocation: list, read=None) -> str:
    """Hash of what a case is. `read(path)` returns the input file's bytes (default: from disk)."""
    path = in_repo(description.get("path") or "")
    h = hashlib.sha1(json.dumps([stable(description.get("args")), stable(invocation)]).encode())
    try:
        h.update(read(path) if read else open(path, "rb").read())
    except (OSError, ValueError):
        pass
    return h.hexdigest()[:10]


def harness(command: list, lock: dict, env: dict) -> str:
    """Hash of how bench.py ran a case: the `mfc.sh run` arguments it passed (with what bench.py adds
    itself, e.g. --targets and --gbpp), the build configuration (lock) and the variables it set.
    The checkout the case file sits in, output paths and GPU ids are left out."""
    command = [in_repo(a) for a in stable(command)]
    return hashlib.sha1(json.dumps([command, lock or {}, env or {}], sort_keys=True).encode()).hexdigest()[:10]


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


SLUGS = {"frontier": "fcce", "frontier_amd": "f", "phoenix": "p"}  # fallback when a template has no `mfc.sh load -c` line
LOAD = re.compile(r"mfc\.sh load\s+-c\s+([\w-]+)")  # the slug a template loads (it changed meaning at #2574)
# The batch template a lane runs with (`-c`), first name that exists at the commit. Frontier's templates were renamed
# after the compiler (frontier_amd -> frontier, frontier -> frontier_cce), and a backfill reads older commits.
TEMPLATES = {"phoenix": ("phoenix-bench",), "frontier": ("frontier_cce", "frontier"), "frontier_amd": ("frontier_amd", "frontier")}

TEST = re.compile(r"""\$\{?u_c\}?"?\s+['"]?(==|=|!=)['"]?\s+['"]?([\w-]+)""")  # modules.sh's test of the slug
QUIET = ("log", "log_n", "ok", "warn", "error", "echo")  # messages: they change no environment


def loader_lines(text: str, slug: str) -> list:
    """The commands toolchain/bootstrap/modules.sh runs only for some computers, and runs for `slug`.

    A line counts when every `if`/`elif`/`else` arm around it holds for the slug and at least one
    of them tests the slug (`"$u_c" == 'f'`, `!= 'c'`, ...): so AFAR's path counts for f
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
    see loader_lines), and the lane's toolchain/templates/*.mako (see TEMPLATES). A change to another computer's
    lines leaves it alone. `read(path)` returns a file's bytes at the benchmarked commit (default:
    from disk); a file that is not there adds nothing.
    """

    def text(path):
        try:
            return (read(path) if read else open(path, "rb").read()).decode(errors="replace")
        except (OSError, ValueError):
            return ""

    template = next((t for name in TEMPLATES.get(cluster, (cluster,)) if (t := text(f"toolchain/templates/{name}.mako"))), "")
    load = LOAD.search(template)
    slug = load.group(1) if load else SLUGS.get(cluster, cluster)
    modules = [line.strip() for line in text("toolchain/modules").splitlines() if re.match(rf"^{slug}(-|\s)", line)]
    loader = loader_lines(text("toolchain/bootstrap/modules.sh"), slug)
    return hashlib.sha1(json.dumps([modules, loader, template]).encode()).hexdigest()[:10]


DEFAULT_SOURCES = ("src/simulation/m_global_parameters.fpp", "src/common/m_global_parameters_common.fpp")
CONSTANTS = "src/common/m_constants.fpp"


@functools.cache
def named_values() -> str:
    """The constants toolchain/mfc/params generates for enumerated inputs (eos_stiffened_gas = 1, ...),
    from this checkout: they are input values, the same at every commit. Empty if it cannot load."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "toolchain"))
    try:
        from mfc.params.generators.fortran_gen import generate_constants_fpp

        return generate_constants_fpp()
    except (ImportError, OSError):
        return ""
    finally:
        sys.path.pop(0)


def _code(line: str) -> str:
    """A Fortran line without its comment ("!" outside quotes)."""
    quote = None
    for i, ch in enumerate(line):
        if quote:
            quote = None if ch == quote else quote
        elif ch in "'\"":
            quote = ch
        elif ch == "!":
            return line[:i].strip()
    return line.strip()


def _unroll(lines: list) -> list:
    """Fypp `#:for x in [...]` blocks expanded; other directives dropped, keeping every branch."""
    out, i = [], 0
    while i < len(lines):
        m = re.match(r"#:for\s+(\w+)\s+in\s+(\[.*\])$", lines[i])
        if not m:
            out += [] if lines[i].startswith("#:") else [lines[i]]
            i += 1
            continue
        depth, j = 1, i + 1
        while depth and j < len(lines):
            depth += lines[j].startswith("#:for") - lines[j].startswith("#:endfor")
            j += 1
        body = _unroll(lines[i + 1 : j - 1])
        for v in ast.literal_eval(m.group(2)):
            out += [b.replace("${" + m.group(1) + "}$", str(v)) for b in body]
        i = j
    return out


def defaults(read=None) -> dict:
    """simulation's default for each input, as s_assign_default_values_to_user_inputs assigns it
    (with the s_assign_*default* routines it calls): {name: value}. Indices are dropped from names
    (patch_ib(i)%slip -> patch_ib%slip), named constants (m_constants.fpp, named_values()) are resolved, and
    repeated assignments to one name are joined with "; "."""

    def text(path):
        try:
            return (read(path) if read else open(path, "rb").read()).decode(errors="replace")
        except (OSError, ValueError):
            return ""

    src = "\n".join(text(p) for p in DEFAULT_SOURCES)
    consts = {}
    for decl in re.findall(r"parameter\s*::([^!\n]+)", text(CONSTANTS) + "\n" + named_values()):
        consts.update((k.strip(), v.strip()) for k, v in re.findall(r"(\w+)\s*=\s*([^,]+)", decl))

    def body(name, seen):
        m = re.search(rf"subroutine\s+{name}\b[^\n]*\n(.*?)\n\s*end\s+subroutine\s+{name}\b", src, re.S | re.I)
        if not m or name in seen:
            return []
        lines = []
        for raw in m.group(1).splitlines():
            line = _code(raw)
            if lines and lines[-1].endswith("&"):
                lines[-1] = lines[-1][:-1] + " " + line.lstrip("&")
            elif line:
                lines.append(line)
        out = []
        for line in _unroll(lines):
            call = re.match(r"call\s+(s_assign_\w*default\w*)$", line, re.I)
            out += body(call.group(1), seen | {name}) if call else [line]
        return out

    values = {}
    for line in body("s_assign_default_values_to_user_inputs", set()):
        for st in line.split(";"):
            m = re.match(r"([A-Za-z_][\w%(),: ]*?)\s*=\s*(.+)$", st.strip())
            if not m or re.match(r"(do|if|else|end)\b", st.strip(), re.I):
                continue
            name = re.sub(r"\([^()]*\)", "", m.group(1)).replace(" ", "")
            value = " ".join(consts.get(t, t) for t in m.group(2).split())
            values[name] = f"{values[name]}; {value}" if name in values else value
    return values


def case_params(path: str, device: str, read=None):
    """The parameters a benchmark case sets: the dict its case file prints (None if it cannot run)."""
    try:
        src = read(path) if read else open(path, "rb").read()
        mfc = json.dumps({"gpu": device == "gpu", "nodes": 1, "tasks_per_node": 1})
        run = subprocess.run([sys.executable, "-I", "-", "--mfc", mfc, "--gbpp", "1"], input=src, capture_output=True, timeout=120, check=True)
        return json.loads(run.stdout)
    except (OSError, ValueError, subprocess.SubprocessError):
        return None


def default_changes(before: dict, after: dict, params: dict) -> list:
    """The defaults that changed value from `before` to `after` and that a case with `params` uses:
    it does not set them, and no logical switch it leaves off gates them. A switch gates the inputs
    named after it (ib: ib_*, patch_ib%*; weno_Re_flux: weno_Re_flux_*). Inputs that appear or
    disappear are not changes. Returns "name: old -> new" strings."""
    given = {re.sub(r"\([^()]*\)", "", k) for k in params}
    on = {k for k, v in params.items() if str(v).upper() in ("T", "TRUE", ".TRUE.")}
    switches = {k for k, v in after.items() if v == ".false." and "%" not in k} - on

    def gated(name):
        head = name.split("%")[0]
        return any(name.startswith(s + "_") or head in (s, "patch_" + s) for s in switches if s != name)

    return [f"{k}: {before[k]} -> {after[k]}" for k in sorted(before.keys() & after.keys()) if before[k] != after[k] and k not in given and not gated(k)]


def git_reader(sha: str, clone: str = "."):
    """`read(path)`: a file's bytes at `sha` in the git clone `clone`."""
    files = {}

    def read(path):
        if path not in files:
            p = subprocess.run(["git", "-C", clone, "show", f"{sha}:{path}"], capture_output=True, check=False)
            files[path] = p.stdout if p.returncode == 0 else None
        if files[path] is None:
            raise OSError(f"{path} not at {sha}")
        return files[path]

    return read


def record(path: str, cluster: str, device: str, interface: str, sha: str, date: str, subject: str, hardware: str = "", compare: str = "", base: str = "", read=None, base_read=None) -> dict:
    """One history line. With `base` (the previously benchmarked commit, fetched into this clone) or
    `base_read`, each case also gets `dflt`: the defaults it uses that changed since then."""
    with open(path) as f:
        data = yaml.safe_load(f)

    invocation = (data.get("metadata") or {}).get("invocation") or []
    if base and not base_read:
        base_read = git_reader(base)
    now, before = (defaults(read), defaults(base_read)) if base_read else (None, None)
    cases = {}
    for slug, case in (data.get("cases") or {}).items():
        summary, description = case.get("output_summary") or {}, case.get("description") or {}
        grind = (summary.get("simulation") or {}).get("grind")
        if not (isinstance(grind, (int, float)) and math.isfinite(grind)):
            continue
        cases[slug] = {"grind": grind, "def": definition(description, invocation, read), "cmd": harness(summary.get("invocation"), summary.get("lock"), case.get("env"))}
        params = case_params(in_repo(description.get("path") or ""), device, read) if now else None
        changed = default_changes(before, now, params) if params is not None else []
        if changed:
            cases[slug]["dflt"] = changed

    pr = PR.search(subject)
    return {"sha": sha, "date": date, "subject": subject, "pr": int(pr.group(1)) if pr else None, "cluster": cluster, "device": device, "interface": interface, "hardware": hardware, "env": environment(cluster, read), "covers": covers(compare) if compare else [], "cases": cases}


if __name__ == "__main__":
    if len(sys.argv) not in range(8, 12):
        sys.exit(__doc__)
    rec = record(*sys.argv[1:])
    if not rec["cases"]:
        sys.exit(f"{sys.argv[1]}: no case with a grind time")
    print(json.dumps(rec, separators=(",", ":"), sort_keys=True))
