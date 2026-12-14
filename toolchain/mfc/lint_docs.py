"""Check that file paths, cite keys, parameters, and @ref targets in docs still exist, and that docs render under Doxygen."""

import json
import os
import re
import sys
from html.parser import HTMLParser
from pathlib import Path

# Docs to scan for file path references (all hand-written docs with code refs)
DOCS = [
    "docs/documentation/contributing.md",
    "docs/documentation/gpuParallelization.md",
    "docs/documentation/running.md",
    "docs/documentation/case.md",
    "docs/documentation/amr.md",
    "docs/documentation/equations.md",
    "docs/documentation/testing.md",
    "docs/documentation/getting-started.md",
    "docs/documentation/docker.md",
    "docs/documentation/troubleshooting.md",
    "docs/documentation/visualization.md",
    "docs/documentation/expectedPerformance.md",
    "docs/documentation/ib_accuracy_limits.md",
    *sorted(f"docs/documentation/{p.name}" for p in (Path(__file__).resolve().parents[2] / "docs" / "documentation").glob("validation*.md")),
    ".github/copilot-instructions.md",
    ".claude/CLAUDE.md",
]

# Match backtick-wrapped strings that look like repo-relative file paths
PATH_RE = re.compile(r"`((?:src|toolchain|\.github|\.claude|docs|examples|tests)/[^`]+)`")

# Skip paths with placeholders, globs, or patterns (not real file paths)
SKIP_RE = re.compile(r"[<>*()\[\]{}]|/\.\.\.|%|\$")

# Match \cite Key references in markdown (Doxygen-style). The key runs to the next space, as in Doxygen:
# "\cite Key:" looks up "Key:". Trailing . , ; ) are not taken into the key.
CITE_RE = re.compile(r"\\cite\s+([^\s.,;)]+)")

# Match backtick-quoted parameter names like `param = value`, `param > 0`, or `param`
PARAM_RE = re.compile(r"`([a-z_][a-z0-9_%]*)(?:\s*[=><][^`]*)?\s*`")

# Parameter-like names to skip (not actual MFC parameters)
PARAM_SKIP = re.compile(
    r"^(src/|toolchain/|\.github|docs/|examples/|tests/)"  # file paths
    r"|^\.(?:true|false)\.$"  # Fortran logicals
    r"|^\d"  # numeric values
    r"|^[A-Z]"  # constants/types (uppercase start)
)

# Backtick tokens in case.md that are not real parameters (analytical shorthands,
# stress tensor component names, prose identifiers, hardcoded constants)
CASE_MD_SKIP = {
    # Analytical shorthand variables (stretching formulas, "Analytical Definition" table)
    "eps",
    "lx",
    "ly",
    "lz",
    "xc",
    "yc",
    "zc",
    "ri",
    "ro",
    "dx",
    "dy",
    "dz",
    "x_cb",
    # Stress tensor component names (descriptive, not params)
    "tau_xx",
    "tau_xy",
    "tau_xz",
    "tau_yy",
    "tau_yz",
    "tau_zz",
    # Prose identifiers (example names, math symbols)
    "scaling",
    "c_h",
    "thickness",
    # Hardcoded Fortran constants (not case-file params)
    "init_dir",
    "zeros_default",
    # Analytic expression language: module name (not a case param)
    "m_constants",
    # Build/run target name (not a case param)
    "pre_process",
    # Output file column names (ib_surface_wrt)
    "area",
    "mdot",
}

# Docs to check for parameter references, with per-file skip sets
PARAM_DOCS = {
    "docs/documentation/equations.md": {"bub_pp%"},
    "docs/documentation/case.md": CASE_MD_SKIP,
}

# Match @ref and @subpage page_id patterns (page IDs may contain hyphens)
REF_RE = re.compile(r"@(ref|subpage)\s+([^\s.,;)\"]+)")


def _exists(repo_root: Path, rel: str) -> bool:
    """Path.exists with exact case, so a case-insensitive file system (macOS) fails where Linux CI does."""
    here = repo_root
    for part in Path(rel).parts:
        if not here.is_dir() or part not in os.listdir(here):
            return False
        here = here / part
    return True


def check_docs(repo_root: Path) -> list[str]:
    """Check that file paths referenced in documentation still exist."""
    errors = []
    for doc in DOCS:
        doc_path = repo_root / doc
        if not doc_path.exists():
            continue
        text = doc_path.read_text(encoding="utf-8")
        for match in PATH_RE.finditer(text):
            path_str = match.group(1)
            if SKIP_RE.search(path_str):
                continue
            # Strip trailing punctuation that may have leaked in
            path_str = path_str.rstrip(".,;:!?")
            if not _exists(repo_root, path_str):
                errors.append(f"  {doc} references '{path_str}' but it does not exist. Fix: update the path or remove the reference")
    return errors


def parse_bib_keys(bib_path: Path) -> set[str]:
    """Parse references.bib and return the set of valid citation keys (lowercase)."""
    text = bib_path.read_text(encoding="utf-8")
    return {m.group(1).lower() for m in re.finditer(r"@\w+\{(\w+),", text)}


def check_cite_keys(repo_root: Path) -> list[str]:
    """Check that \\cite keys in doc files exist in references.bib."""
    bib_path = repo_root / "docs" / "references.bib"
    if not bib_path.exists():
        return []

    valid_keys = parse_bib_keys(bib_path)
    errors = []

    doc_dir = repo_root / "docs" / "documentation"
    if not doc_dir.exists():
        return []

    for md_file in sorted(doc_dir.glob("*.md")) + _readmes(repo_root):
        text = md_file.read_text(encoding="utf-8")
        rel = md_file.relative_to(repo_root)
        for match in CITE_RE.finditer(text):
            key = match.group(1)
            if key.lower() in valid_keys:
                continue
            bare = re.sub(r"\W+$", "", key)
            if bare.lower() in valid_keys:
                errors.append(f"  {rel} uses \\cite {key}: Doxygen takes '{key}' as the key and prints it raw. Fix: separate the punctuation, e.g. (\\cite {bare}){key[len(bare):]}")
            else:
                errors.append(f"  {rel} uses \\cite {key} but no bib entry found. Fix: add entry to docs/references.bib or fix the key")

    return errors


def _strip_code_blocks(text: str) -> str:
    """Remove fenced code blocks (``` ... ```) from markdown text."""
    lines = text.split("\n")
    result = []
    in_block = False
    for line in lines:
        if line.strip().startswith("```"):
            in_block = not in_block
            continue
        if not in_block:
            result.append(line)
    return "\n".join(result)


def _is_valid_param(param: str, valid_params: set, sub_params: set) -> bool:
    """Check if a param name (possibly with %) is valid against REGISTRY."""
    if "(" in param or ")" in param:
        return True  # Skip indexed refs like patch_icpp(i)%vel(j)

    base = param.split("%", maxsplit=1)[0] if "%" in param else param

    if base in valid_params or base in sub_params:
        return True

    # Compound params (with %): validate both family prefix and attribute
    if "%" in param:
        sub = param.rsplit("%", maxsplit=1)[-1]
        family_ok = any(p.startswith(base + "%") for p in valid_params)
        return family_ok and sub in sub_params

    # Simple params: family prefix check at structural boundaries
    if any(p.startswith(base + b) for b in ("(", "%", "_") for p in valid_params):
        return True

    return False


def check_param_refs(repo_root: Path) -> list[str]:
    """Check that parameter names in documentation exist in the MFC registry."""
    # Import REGISTRY from the toolchain
    toolchain_dir = str(repo_root / "toolchain")
    if toolchain_dir not in sys.path:
        sys.path.insert(0, toolchain_dir)
    try:
        from mfc.analytic_expr import INTRINSICS, PASSTHROUGH
        from mfc.params import REGISTRY
        from mfc.params.definitions import CONSTRAINTS
    except ImportError:
        print("  Warning: could not import REGISTRY, skipping parameter check")
        return []

    # Collect all enumerated value names from CONSTRAINTS (e.g. "hll", "hllc", "rk3")
    _constraint_names: set[str] = set()
    for _entry in CONSTRAINTS.values():
        if isinstance(_entry, dict) and "names" in _entry:
            _constraint_names.update(_entry["names"].keys())

    valid_params = set(REGISTRY.all_params.keys())
    # Build set of sub-parameter base names (strip trailing (N) indexes)
    _sub_raw = {p.split("%")[-1] for p in valid_params if "%" in p}
    sub_params = set()
    for s in _sub_raw:
        sub_params.add(s)
        base = re.sub(r"\(\d+(?:,\s*\d+)*\)$", "", s)
        if base != s:
            sub_params.add(base)

    errors = []

    for doc_rel, extra_skip in PARAM_DOCS.items():
        doc_path = repo_root / doc_rel
        if not doc_path.exists():
            continue

        text = _strip_code_blocks(doc_path.read_text(encoding="utf-8"))
        seen = set()

        # Check plain params
        for match in PARAM_RE.finditer(text):
            param = match.group(1)
            if param in seen:
                continue
            seen.add(param)

            if PARAM_SKIP.search(param):
                continue
            if len(param) <= 1:
                continue
            if param in extra_skip:
                continue
            if param in _constraint_names or param in INTRINSICS or param in PASSTHROUGH:
                continue
            if "(" in param or ")" in param:
                continue
            if "[" in param:
                continue  # Bracket shorthand (e.g., x[y,z]_domain%%beg[end])

            # Normalize %% to % for lookup
            normalized = param.replace("%%", "%")
            if not _is_valid_param(normalized, valid_params, sub_params):
                errors.append(f"  {doc_rel} references parameter '{param}' not in REGISTRY. Fix: check spelling or add to definitions.py")

    return errors


def check_math_syntax(repo_root: Path) -> list[str]:
    """Check that docs use Doxygen math syntax (\\f$, \\f[) not raw $$/$."""
    doc_dir = repo_root / "docs" / "documentation"
    if not doc_dir.exists():
        return []

    errors = []
    for md_file in sorted(doc_dir.glob("*.md")):
        text = md_file.read_text(encoding="utf-8")
        rel = md_file.relative_to(repo_root)
        in_code = False

        for i, line in enumerate(text.split("\n"), 1):
            if line.strip().startswith("```"):
                in_code = not in_code
                continue
            if in_code:
                continue

            # Strip inline code and Doxygen math before checking
            cleaned = re.sub(r"`[^`\n]+`", "", line)
            cleaned = re.sub(r"\\f\$.*?\\f\$", "", cleaned)
            cleaned = re.sub(r"\\f\[.*?\\f\]", "", cleaned)

            if "$$" in cleaned:
                errors.append(f"  {rel}:{i} uses $$...$$ display math. Fix: replace $$ with \\f[ and \\f]")
                continue

            for m in re.finditer(r"\$([^$\n]+?)\$", cleaned):
                if re.search(r"\\[a-zA-Z]", m.group(1)):
                    errors.append(f"  {rel}:{i} uses $...$ with LaTeX commands. Fix: replace $ delimiters with \\f$ and \\f$")
                    break  # one error per line

    return errors


def _gitignored_docs(repo_root: Path) -> set[str]:
    """Return set of gitignored doc file basenames."""
    import subprocess

    doc_dir = repo_root / "docs" / "documentation"
    try:
        result = subprocess.run(
            ["git", "ls-files", "--ignored", "--exclude-standard", "-o"],
            capture_output=True,
            text=True,
            cwd=repo_root,
            check=False,
        )
        return {Path(f).name for f in result.stdout.splitlines() if f.startswith(str(doc_dir.relative_to(repo_root)))}
    except FileNotFoundError:
        return set()


def check_section_anchors(repo_root: Path) -> list[str]:
    """Check that markdown ](#id) links have matching {#id} definitions."""
    doc_dir = repo_root / "docs" / "documentation"
    if not doc_dir.exists():
        return []

    ignored = _gitignored_docs(repo_root)

    errors = []
    for md_file in sorted(doc_dir.glob("*.md")):
        if md_file.name in ignored:
            continue
        text = md_file.read_text(encoding="utf-8")
        rel = md_file.relative_to(repo_root)

        # Collect all {#id} anchors (outside code blocks)
        anchors = set()
        in_code = False
        for line in text.split("\n"):
            if line.strip().startswith("```"):
                in_code = not in_code
                continue
            if not in_code:
                anchors.update(re.findall(r"\{#([\w-]+)\}", line))

        # Check all ](#id) links
        in_code = False
        for i, line in enumerate(text.split("\n"), 1):
            if line.strip().startswith("```"):
                in_code = not in_code
                continue
            if in_code:
                continue
            for m in re.finditer(r"\]\(#([\w-]+)\)", line):
                if m.group(1) not in anchors:
                    errors.append(f"  {rel}:{i} links to #{m.group(1)} but no {{#{m.group(1)}}} anchor exists. Fix: add {{#{m.group(1)}}} to the target section header")

    return errors


def check_doxygen_percent(repo_root: Path) -> list[str]:
    """Check that Fortran % accessors inside backtick code spans use %% (Doxygen escape).

    Doxygen treats %<word> as "suppress auto-link" and silently eats the %
    character, even inside backtick code spans.  Writing %% produces a
    literal %.  Only flag % followed by [a-zA-Z_] (the pattern Doxygen
    consumes); %[, %(, etc. are safe.
    """
    doc_dir = repo_root / "docs" / "documentation"
    if not doc_dir.exists():
        return []

    ignored = _gitignored_docs(repo_root)
    code_span_re = re.compile(r"``([^`\n]+)``|`([^`\n]+)`")
    bad_pct_re = re.compile(r"(?<!%)%(?=[a-zA-Z_])")

    errors = []
    for md_file in sorted(doc_dir.glob("*.md")):
        if md_file.name in ignored:
            continue
        text = md_file.read_text(encoding="utf-8")
        rel = md_file.relative_to(repo_root)
        in_code = False
        for i, line in enumerate(text.split("\n"), 1):
            if line.strip().startswith("```"):
                in_code = not in_code
                continue
            if in_code:
                continue
            for m in code_span_re.finditer(line):
                span = m.group(1) or m.group(2)
                if bad_pct_re.search(span):
                    fixed = bad_pct_re.sub("%%", span)
                    errors.append(f"  {rel}:{i} Doxygen will eat the % in `{span}`. Fix: `{fixed}`")

    return errors


def check_page_refs(repo_root: Path) -> list[str]:
    """Check that @ref targets in docs reference existing page identifiers."""
    doc_dir = repo_root / "docs" / "documentation"
    if not doc_dir.exists():
        return []

    # Collect all @page identifiers (IDs may contain hyphens)
    # Include Doxygen built-ins and auto-generated pages (created by ./mfc.sh generate)
    page_ids = {"citelist", "parameters", "case_constraints", "physics_constraints", "examples", "cli-reference", "architecture"}
    for md_file in doc_dir.glob("*.md"):
        text = md_file.read_text(encoding="utf-8")
        m = re.search(r"^\s*@page\s+([\w-]+)", text, flags=re.MULTILINE)
        if m:
            page_ids.add(m.group(1))

    # Also collect {#id} anchors (valid @ref targets across files)
    for md_file in doc_dir.glob("*.md"):
        text = md_file.read_text(encoding="utf-8")
        in_code = False
        for line in text.split("\n"):
            if line.strip().startswith("```"):
                in_code = not in_code
                continue
            if not in_code:
                page_ids.update(re.findall(r"\{#([\w-]+)\}", line))

    errors = []
    for md_file in sorted(doc_dir.glob("*.md")):
        text = _strip_code_blocks(md_file.read_text(encoding="utf-8"))
        rel = md_file.relative_to(repo_root)
        for match in REF_RE.finditer(text):
            cmd, ref_target = match.groups()
            if ref_target in page_ids:
                continue
            bare = re.sub(r"\W+$", "", ref_target)
            if bare in page_ids:
                errors.append(f"  {rel} uses @{cmd} {ref_target}: Doxygen takes '{ref_target}' as the target and drops the link. Fix: separate the punctuation from @{cmd} {bare}")
            else:
                errors.append(f"  {rel} uses @{cmd} {ref_target} but no @page with that ID exists. Fix: check the page ID or add @page declaration")

    return errors


VALIDATION_HUB = "validation.md"
VALIDATION_GROUP_GLOB = "validation_group_*.md"
VALIDATION_STATUS_LINES = 12


def _page_id(text: str):
    m = re.search(r"^\s*@page\s+([\w-]+)", text, flags=re.MULTILINE)
    return m.group(1) if m else None


def _subpages(text: str) -> list[str]:
    return [t for cmd, t in REF_RE.findall(_strip_code_blocks(text)) if cmd == "subpage"]


def check_validation_tree(repo_root: Path) -> list[str]:
    """Check that every validation page sits in exactly one group page, every group is in the hub, and each page has a status line."""
    doc_dir = repo_root / "docs" / "documentation"
    hub = doc_dir / VALIDATION_HUB
    if not hub.exists():
        return []

    groups = {}  # group page id -> (file name, subpage ids)
    for g in sorted(doc_dir.glob(VALIDATION_GROUP_GLOB)):
        text = g.read_text(encoding="utf-8")
        groups[_page_id(text) or g.stem] = (g.name, _subpages(text))
    group_files = ", ".join(name for name, _ in groups.values())

    errors = []
    hub_subs = _subpages(hub.read_text(encoding="utf-8"))
    for gid, (name, _) in groups.items():
        if gid not in hub_subs:
            errors.append(f"  docs/documentation/{name} (@page {gid}) is not listed in {VALIDATION_HUB}. Fix: add '- @subpage {gid}' to docs/documentation/{VALIDATION_HUB}")
    for sub in hub_subs:
        if sub not in groups:
            errors.append(f"  docs/documentation/{VALIDATION_HUB} lists @subpage {sub}, which is not a group page. Fix: move it to one of {group_files}")

    group_files_set = {name for name, _ in groups.values()}
    for md in sorted(doc_dir.glob("*.md")):
        if md.name == VALIDATION_HUB or md.name in group_files_set:
            continue
        text = md.read_text(encoding="utf-8")
        pid = _page_id(text)
        if not (md.name.startswith("validation_") or md.name == "ib_accuracy_limits.md" or (pid or "").startswith("validation")):
            continue
        rel = md.relative_to(repo_root)
        if pid is None:
            errors.append(f"  {rel} has no @page line. Fix: start it with '@page <id> <Title>'")
            continue
        homes = [name for name, subs in groups.values() if pid in subs]
        if not homes:
            errors.append(f"  {rel} (@page {pid}) is in no validation group, so it is orphaned in the sidebar. Fix: add '- @subpage {pid}' to one of {group_files}")
        elif len(homes) > 1:
            errors.append(f"  {rel} (@page {pid}) is listed in several validation groups ({', '.join(homes)}). Fix: keep it in one")
        if "**Status:**" not in "\n".join(text.splitlines()[:VALIDATION_STATUS_LINES]):
            errors.append(f"  {rel} has no '**Status:**' line in its first {VALIDATION_STATUS_LINES} lines. Fix: state its status near the top with the status words of {VALIDATION_HUB}")
    return errors


def check_physics_docs_coverage(repo_root: Path) -> list[str]:
    """Check that all check methods with enforcement calls have PHYSICS_DOCS entries."""
    toolchain_dir = str(repo_root / "toolchain")
    if toolchain_dir not in sys.path:
        sys.path.insert(0, toolchain_dir)
    try:
        from mfc.case_validator import PHYSICS_DOCS
        from mfc.params.ast_analyzer import analyze_case_validator
    except ImportError:
        return []

    # Methods without PHYSICS_DOCS entries. Add a PHYSICS_DOCS entry (with math,
    # references, and explanation) to case_validator.py to remove from this set.
    skip = {
        # Private helpers - called from check_* methods, not check methods themselves
        "_check_order_fits_grid",
        "_check_cloud_shape",
        "_check_cloud_sizes",
        "_check_mean_controller_gain",
        "_get_recon_type",
        # Structural/mechanical checks (no physics meaning)
        "check_parameter_types",  # type validation
        "check_output_format",  # output format selection
        "check_restart",  # restart file logistics
        "check_parallel_io_pre_process",  # parallel I/O settings
        "check_build_flags",  # build-flag compatibility (no physics meaning)
        "check_geometry_precision_simulation",  # build-flag compatibility (no physics meaning)
        "check_misc_pre_process",  # miscellaneous pre-process flags
        "check_bc_patches",  # boundary patch geometry
        "check_grid_stretching",  # grid stretching parameters
        "check_qbmm_pre_process",  # QBMM pre-process settings
        "check_probe_output",  # probe output settings
        "check_finite_difference",  # fd_order value validation
        "check_flux_limiter",  # output dimension requirements
        "check_liutex_post",  # output dimension requirements
        "check_momentum_post",  # output dimension requirements
        "check_velocity_post",  # output dimension requirements
        "check_surface_tension_post",  # output feature dependency
        "check_no_flow_variables",  # output variable selection
        "check_partial_domain",  # output format settings
        "check_perturb_density",  # parameter pairing validation
        "check_qm",  # output dimension requirements
        "check_sim_data",  # output dimension requirements
        "check_chemistry",  # runtime Cantera validation only
        # Awaiting proper physics documentation (math, references, explanation)
        "check_adaptive_time_stepping",
        "check_adv_n",
        "check_body_forces",
        "check_continuum_damage",
        "check_grcbc",
        "check_interface_compression",
        "check_ibm",
        "check_igr_simulation",
        "check_mhd_simulation",
        "check_model_eqns_simulation",
        "check_muscl_simulation",
        "check_partial_density",
        "check_qbmm_and_polydisperse",
        "check_riemann_solver",
        "check_schlieren",
        "check_volume_fraction",
        "check_weno_simulation",
    }

    validator_path = repo_root / "toolchain" / "mfc" / "case_validator.py"
    analysis = analyze_case_validator(validator_path)
    rules = analysis["rules"]

    # Find methods that have at least one prohibit/warn call
    methods_with_rules = {r.method for r in rules}

    errors = []
    for method in sorted(methods_with_rules):
        if method in PHYSICS_DOCS:
            continue
        if method in skip:
            continue
        errors.append(f"  {method} has validation rules but no PHYSICS_DOCS entry. Fix: add entry to PHYSICS_DOCS in case_validator.py or add to skip set in lint_docs.py")

    return errors


# Important Python identifiers in contributing.md mapped to files where they must exist.
# If an identifier is renamed or removed, this check catches the stale doc reference.
_CONTRIBUTING_IDENTIFIERS = {
    "PHYSICS_DOCS": "toolchain/mfc/case_validator.py",
    "CONSTRAINTS": "toolchain/mfc/params/definitions.py",
    "DEPENDENCIES": "toolchain/mfc/params/definitions.py",
    "REGISTRY": "toolchain/mfc/params/__init__.py",
}


def check_identifier_refs(repo_root: Path) -> list[str]:
    """Check that important identifiers referenced in contributing.md still exist."""
    doc_path = repo_root / "docs" / "documentation" / "contributing.md"
    if not doc_path.exists():
        return []

    text = _strip_code_blocks(doc_path.read_text(encoding="utf-8"))
    errors = []

    for identifier, source_file in _CONTRIBUTING_IDENTIFIERS.items():
        # Check identifier is actually referenced in the doc
        if f"`{identifier}" not in text:
            continue
        source_path = repo_root / source_file
        if not source_path.exists():
            errors.append(f"  contributing.md references `{identifier}` in {source_file} but {source_file} does not exist")
            continue
        source_text = source_path.read_text(encoding="utf-8")
        if identifier not in source_text:
            errors.append(f"  contributing.md references `{identifier}` but it was not found in {source_file}. Fix: update the docs or the identifier")

    return errors


_CASE_TABLE_ROW_RE = re.compile(r"^\|\s*`([^`]+)`\s*\|[^|]*\|(.*)\|\s*$")
_BRACKETED_INT_RE = re.compile(r"\[(-?\d+)\]")


def check_documented_enum_values(repo_root: Path) -> list[str]:
    """Check that integer values documented as '[n]' in case.md rows are accepted by the parameter's choices."""
    doc_path = repo_root / "docs" / "documentation" / "case.md"
    toolchain_dir = str(repo_root / "toolchain")
    if toolchain_dir not in sys.path:
        sys.path.insert(0, toolchain_dir)
    try:
        from mfc.params import REGISTRY, definitions  # noqa: F401  (definitions registers the parameters)
    except ImportError:
        print("  Warning: could not import REGISTRY, skipping enum value check")
        return []

    errors = []
    for line in doc_path.read_text(encoding="utf-8").splitlines():
        row = _CASE_TABLE_ROW_RE.match(line)
        param = REGISTRY.all_params.get(row.group(1)) if row else None
        choices = (param.constraints or {}).get("choices") if param else None
        if not choices:
            continue
        for value in sorted({int(v) for v in _BRACKETED_INT_RE.findall(row.group(2))} - set(choices)):
            errors.append(f"  case.md documents {param.name} = {value}, but definitions.py only accepts {sorted(choices)}. Fix: update the table row")
    return errors


# Match ./mfc.sh <command> patterns (the subcommand name)
_CLI_CMD_RE = re.compile(r"\./mfc\.sh\s+([a-z][a-z_-]*)")


def check_cli_refs(repo_root: Path) -> list[str]:
    """Check that ./mfc.sh commands referenced in docs exist in the CLI schema."""
    toolchain_dir = str(repo_root / "toolchain")
    if toolchain_dir not in sys.path:
        sys.path.insert(0, toolchain_dir)
    try:
        from mfc.cli.commands import MFC_CLI_SCHEMA
    except ImportError:
        return []

    valid_commands = set(MFC_CLI_SCHEMA.get_all_command_names())
    # Also accept "init" (shell function) and "load" (shell function)
    valid_commands.update({"init", "load"})

    errors = []
    for doc in ["docs/documentation/running.md", *DOCS]:
        doc_path = repo_root / doc
        if not doc_path.exists():
            continue
        text = _strip_code_blocks(doc_path.read_text(encoding="utf-8"))
        for cmd in sorted({m.group(1) for m in _CLI_CMD_RE.finditer(text)} - valid_commands):
            errors.append(f"  {doc} references './mfc.sh {cmd}' but '{cmd}' is not a known CLI command. Fix: update the command name or remove the reference")

    return errors


def check_unpaired_math(repo_root: Path) -> list[str]:
    """Check for unpaired \\f$ inline math and unbalanced \\f[/\\f] display math."""
    doc_dir = repo_root / "docs" / "documentation"
    if not doc_dir.exists():
        return []

    ignored = _gitignored_docs(repo_root)
    errors = []

    for md_file in sorted(doc_dir.glob("*.md")):
        if md_file.name in ignored:
            continue
        text = md_file.read_text(encoding="utf-8")
        rel = md_file.relative_to(repo_root)
        in_code = False
        display_math_open = 0  # line number where \f[ was opened, 0 = closed

        for i, line in enumerate(text.split("\n"), 1):
            if line.strip().startswith("```"):
                in_code = not in_code
                continue
            if in_code:
                continue

            # Count \f$ occurrences (should be even per line for inline math)
            inline_count = len(re.findall(r"\\f\$", line))
            if inline_count % 2 != 0:
                errors.append(f"  {rel}:{i} has {inline_count} \\f$ delimiter(s) (odd). Fix: ensure every \\f$ has a matching closing \\f$")

            # Track \f[ / \f] balance
            opens = len(re.findall(r"\\f\[", line))
            closes = len(re.findall(r"\\f\]", line))
            for _ in range(opens):
                if display_math_open:
                    errors.append(f"  {rel}:{i} opens \\f[ but previous \\f[ from line {display_math_open} is still open. Fix: add missing \\f]")
                display_math_open = i
            for _ in range(closes):
                if not display_math_open:
                    errors.append(f"  {rel}:{i} has \\f] without a preceding \\f[. Fix: add missing \\f[ or remove extra \\f]")
                else:
                    display_math_open = 0

        if display_math_open:
            errors.append(f"  {rel}:{display_math_open} opens \\f[ that is never closed. Fix: add \\f] to close the display math block")

    return errors


# Doxygen block commands that are incorrectly processed inside backtick
# code spans (known Doxygen bug, see github.com/doxygen/doxygen/issues/6054).
_DOXYGEN_BLOCK_CMDS = {
    "code",
    "endcode",
    "verbatim",
    "endverbatim",
    "dot",
    "enddot",
    "msc",
    "endmsc",
    "startuml",
    "enduml",
    "latexonly",
    "endlatexonly",
    "htmlonly",
    "endhtmlonly",
    "xmlonly",
    "endxmlonly",
    "rtfonly",
    "endrtfonly",
    "manonly",
    "endmanonly",
    "docbookonly",
    "enddocbookonly",
    "todo",
    "deprecated",
    "bug",
    "test",
    "note",
    "warning",
    "attention",
    "remark",
    "brief",
    "details",
    "param",
    "return",
    "returns",
}


def check_doxygen_commands_in_backticks(repo_root: Path) -> list[str]:
    """Check for Doxygen @/\\ commands inside backtick code spans.

    Doxygen processes certain block commands even inside backtick code
    spans, which can break rendering.  Flag these so authors can
    restructure or use fenced code blocks instead.
    """
    doc_dir = repo_root / "docs" / "documentation"
    if not doc_dir.exists():
        return []

    ignored = _gitignored_docs(repo_root)
    code_span_re = re.compile(r"``([^`\n]+)``|`([^`\n]+)`")
    # Match @cmd or \cmd where cmd is a known Doxygen block command
    cmd_pattern = "|".join(re.escape(c) for c in sorted(_DOXYGEN_BLOCK_CMDS))
    doxy_cmd_re = re.compile(rf"(?:@|\\)({cmd_pattern})\b")

    errors = []
    for md_file in sorted(doc_dir.glob("*.md")):
        if md_file.name in ignored:
            continue
        text = md_file.read_text(encoding="utf-8")
        rel = md_file.relative_to(repo_root)
        in_code = False
        for i, line in enumerate(text.split("\n"), 1):
            if line.strip().startswith("```"):
                in_code = not in_code
                continue
            if in_code:
                continue
            for m in code_span_re.finditer(line):
                span = m.group(1) or m.group(2)
                cmd_match = doxy_cmd_re.search(span)
                if cmd_match:
                    cmd = cmd_match.group(0)
                    errors.append(f"  {rel}:{i} backtick span contains Doxygen command '{cmd}' which may be processed. Fix: use a fenced code block or rephrase")

    return errors


def check_single_quote_in_backtick(repo_root: Path) -> list[str]:
    """Check for single quotes inside single-backtick code spans.

    Doxygen treats a single quote inside a single-backtick code span as
    ending the span (backward-compat quirk).  Use double backticks instead.
    """
    doc_dir = repo_root / "docs" / "documentation"
    if not doc_dir.exists():
        return []

    ignored = _gitignored_docs(repo_root)
    # Match single-backtick spans (not double-backtick)
    single_bt_re = re.compile(r"(?<!`)`([^`\n]+)`(?!`)")

    errors = []
    for md_file in sorted(doc_dir.glob("*.md")):
        if md_file.name in ignored:
            continue
        text = md_file.read_text(encoding="utf-8")
        rel = md_file.relative_to(repo_root)
        in_code = False
        for i, line in enumerate(text.split("\n"), 1):
            if line.strip().startswith("```"):
                in_code = not in_code
                continue
            if in_code:
                continue
            for m in single_bt_re.finditer(line):
                span = m.group(1)
                if "'" in span:
                    errors.append(f"  {rel}:{i} single-backtick span `{span}` contains a single quote, which Doxygen treats as ending the span. Fix: use double backticks ``{span}``")

    return errors


def check_mathjax_config(repo_root: Path) -> list[str]:
    """Check that docs/config.js keeps the AMS extensions.

    Its MathJax.Hub.Config call replaces the extension list of Doxygen's own config; without
    TeX/AMSmath.js every \\tfrac, \\dfrac and align environment renders as a red error.
    """
    config = repo_root / "docs" / "config.js"
    if not config.exists():
        return []
    text = config.read_text(encoding="utf-8")
    return [f"  docs/config.js does not load {ext}. Fix: keep it in the extensions list" for ext in ("TeX/AMSmath.js", "TeX/AMSsymbols.js") if ext not in text]


def check_param_math_symbols(repo_root: Path) -> list[str]:
    """Check that every math= symbol in the parameter registry is wrapped in \\f$...\\f$ (the Symbol column prints it as is)."""
    toolchain_dir = str(repo_root / "toolchain")
    if toolchain_dir not in sys.path:
        sys.path.insert(0, toolchain_dir)
    try:
        from mfc.params import REGISTRY
    except ImportError:
        return []
    errors = []
    for name, param in REGISTRY.all_params.items():
        sym = param.math_symbol
        if sym and (not sym.startswith("\\f$") or sym.count("\\f$") % 2):
            errors.append(f"  toolchain/mfc/params/definitions.py: math symbol of {name} is not wrapped in \\f$...\\f$: {sym}")
    return errors


# Doxygen markdown pitfalls. Each rule names a construct that Doxygen renders differently from
# GitHub, found on the live site (toolchain/mfc/doxygen_md.py escapes generated pages the same way).

_SPAN_RE = re.compile(r"(`+).+?\1|<code[^>]*>.*?</code>", re.S)
_DMATH_RE = re.compile(r"\\f\$.*?\\f\$|\\f\[.*?\\f\]", re.S)
_GMATH_RE = re.compile(r"(?<![\\$])\$[^$\n]+?\$")
_URL_RE = re.compile(r"https?://[^\s)>]+|\]\([^)]*\)")


def _readmes(repo_root: Path) -> list[Path]:
    """Example READMEs: docs/examples.sh splices them into the Example Cases page."""
    return sorted((repo_root / "examples").glob("*/README.md"))


def _hand_docs(repo_root: Path) -> list[Path]:
    """Hand-written docs/documentation pages (generated, gitignored pages are checked through their generators)."""
    doc_dir = repo_root / "docs" / "documentation"
    ignored = _gitignored_docs(repo_root)
    return sorted(f for f in doc_dir.glob("*.md") if f.name not in ignored)


def _paragraphs(text: str):
    """Yield (first line number, paragraph text) outside fenced code. Spans and quotes may wrap lines."""
    para, start, in_code = [], 0, False
    for i, raw in enumerate(text.split("\n") + [""], 1):
        fence = raw.strip().startswith("```")
        if fence:
            in_code = not in_code
        line = "" if fence else raw
        if in_code or not line.strip():
            if para:
                yield start, "\n".join(para)
            para = []
            continue
        if not para:
            start = i
        para.append(line)


def _blank(m: re.Match, fill: str = " ") -> str:
    """Replace a match by fill characters, keeping newlines so offsets still map to lines."""
    return re.sub(r"[^\n]", fill, m.group(0))


def _solid(m: re.Match) -> str:
    """Like _blank, but with a non-space fill: code and math still count as text next to a ** marker."""
    return _blank(m, "x")


def _markdown_issues(para: str, hand_written: bool) -> list[tuple[int, str]]:
    """(line offset in para, message) for each Doxygen pitfall in one paragraph."""
    issues = []

    def at(pos: int, msg: str):
        issues.append((para.count("\n", 0, pos), msg))

    no_code = _SPAN_RE.sub(_blank, para)
    no_math = _GMATH_RE.sub(_blank, _DMATH_RE.sub(_blank, no_code))
    prose = _URL_RE.sub(_blank, no_math)
    solid = _GMATH_RE.sub(_solid, _DMATH_RE.sub(_solid, _SPAN_RE.sub(_solid, para)))

    for line_start, line in ((m.start(), m.group(0)) for m in re.finditer(r"[^\n]+", para)):
        if line.lstrip().startswith("|"):
            spans = list(_DMATH_RE.finditer(line)) + list(_GMATH_RE.finditer(_DMATH_RE.sub(_blank, line))) + list(_SPAN_RE.finditer(line))
            for m in spans:
                if re.search(r"(?<!\\)\|", m.group(0)):
                    at(line_start, f"a | inside {m.group(0)[:40]!r} ends the table cell and prints the whole table as text. Fix: \\vert in math; reword code")
        delims = list(re.finditer(r"\\f\$", line))
        for close in delims[1::2]:
            if re.match(r"\d", line[close.end() : close.end() + 1]):
                at(line_start, f"a digit right after \\f$ ({line[max(0, close.start() - 20) : close.end() + 4]!r}) is swallowed with the formula. Fix: move the number inside the math or add a space")

    for m in re.finditer(r"(?<!`)`([^`]+)`(?!`)", para):
        if "\n" in m.group(1):
            at(m.start(), f"code span {m.group(0)[:40]!r} breaks across lines and renders with the line break. Fix: keep it on one line")
    for m in re.finditer(r"\]\(([^)#:\s]+\.md)(?:#[^)]*)?\)", para):
        at(m.start(), f'markdown link to {m.group(1)} points at a page Doxygen does not generate. Fix: @ref <page id> "text"')
    for m in re.finditer(r"(?<![\\*])\*\*(?=\S)([^\n]+?)(?<=[^\s\\])\*\*", no_code):
        if "\\f$" in m.group(1) or "\\f[" in m.group(1) or _GMATH_RE.search(m.group(1)):
            at(m.start(), "**bold** containing math is not bolded by Doxygen. Fix: <b>...</b>")
    no_esc = solid.replace("\\*", "xx")  # an escaped \* is a literal star, not a marker
    stars = list(re.finditer(r"(?<!\*)\*\*(?!\*)", no_esc))
    for opening, closing in zip(stars[0::2], stars[1::2]):
        before = no_esc[opening.start() - 1] if opening.start() else " "
        after = no_esc[closing.end()] if closing.end() < len(no_esc) else " "
        if not (before.isspace() or before in "([") or after.isalnum():
            at(
                opening.start(),
                f"Doxygen prints these ** literally: {para[max(0, opening.start() - 15) : closing.end() + 5]!r}. Fix: whitespace or ( before the opening **, no letter after the closing **",
            )
    for m in re.finditer(r'"[^"\n]*(?:\n[^"\n]*)?"', para):
        if "`" in m.group(0) or "**" in m.group(0):
            at(m.start(), f"Doxygen does not process markdown inside double quotes: {m.group(0)[:60]!r}. Fix: move the code or bold out of the quotes")

    if hand_written:
        for m in re.finditer(r"(?<![\w`-])--[A-Za-z][\w-]*", prose):
            at(m.start(), f"{m.group(0)} in prose renders with an en-dash. Fix: `{m.group(0)}`")
        for m in re.finditer(r"%%(?![A-Za-z_])", _DMATH_RE.sub(_blank, para)):
            at(m.start(), "%% not followed by a letter prints as %%. Fix: a single %")
        for m in re.finditer(r"(?<!%)%(?=[A-Za-z_])", _URL_RE.sub(_blank, _DMATH_RE.sub(_blank, para))):
            at(m.start(), "Doxygen deletes a % before a letter, even in code. Fix: %%")
        for m in re.finditer(r"docs/documentation/([\w-]+)\.md", _URL_RE.sub(_blank, para)):
            at(m.start(), f"{m.group(0)} links to a page Doxygen does not generate. Fix: @ref <page id of {m.group(1)}.md>")
    return issues


# Files whose text reaches the documentation site: pages, READMEs, templates, and the generators and
# the validator messages, parameter descriptions and CLI help that the generated pages print.
_ASCII_GLOBS = (
    "docs/documentation/*.md",
    "docs/documentation/*.md.in",
    "examples/*/README.md",
    "docs/*.py",
    "docs/*.sh",
    "docs/*.html",
    "docs/*.js",
    "docs/*.css",
    "docs/references.bib",
    "toolchain/mfc/doxygen_md.py",
    "toolchain/mfc/lint_docs.py",
    "toolchain/mfc/gen_*.py",
    "toolchain/mfc/case_validator.py",
    "toolchain/mfc/params/descriptions.py",
    "toolchain/mfc/params/definitions.py",
    "toolchain/mfc/params/ast_analyzer.py",
    "toolchain/mfc/params/generators/docs_gen.py",
    "toolchain/mfc/cli/docs_gen.py",
    "toolchain/mfc/cli/commands.py",
)


def _non_ascii(path: Path, rel) -> list[str]:
    errors = []
    for i, line in enumerate(path.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
        bad = sorted({c for c in line if ord(c) > 126})
        if bad:
            shown = " ".join(f"U+{ord(c):04X}" for c in bad)
            errors.append(f"  {rel}:{i} has non-ASCII characters ({shown}). Fix: plain ASCII; math as \\f$...\\f$ (\\rho, ^2, \\dagger), - for dashes")
    return errors


def check_ascii(repo_root: Path) -> list[str]:
    """Check that every source of documentation text is plain ASCII."""
    ignored = _gitignored_docs(repo_root)
    errors = []
    for pattern in _ASCII_GLOBS:
        for path in sorted(repo_root.glob(pattern)):
            if path.name not in ignored:
                errors.extend(_non_ascii(path, path.relative_to(repo_root)))
    return errors


def _fortran_names(repo_root: Path) -> tuple[set, set]:
    """(lowercase identifiers declared or defined in src/, Fypp macro names defined in src/)."""
    names, macros = set(), set()
    for path in (repo_root / "src").rglob("*.[fF]*"):
        text = path.read_text(encoding="utf-8", errors="replace")
        names.update(m.lower() for m in re.findall(r"(?im)^\s*(?:[a-z]+\s+)*(?:subroutine|function|module|program|type)\s+(\w+)", text))
        for decl in re.findall(r"(?m)::\s*([^!\n]+)", text):
            names.update(t.lower() for t in re.findall(r"\b([A-Za-z_]\w*)\b", decl))
        names.update(m.lower() for m in re.findall(r"(?im)^\s*use\s+(\w+)", text))  # includes generated modules (m_thermochem)
        macros.update(re.findall(r"(?m)^\s*#:def\s+(\w+)", text))
    return names, macros


def _macro_signatures(repo_root: Path) -> dict:
    """GPU_* macro name -> argument names, from src/common/include/parallel_macros.fpp."""
    import ast  # pylint: disable=import-outside-toplevel

    path = repo_root / "src" / "common" / "include" / "parallel_macros.fpp"
    if not path.exists():
        return {}
    sigs = {}
    for m in re.finditer(r"#:def (GPU_\w+)\((.*?)\)\s*$", path.read_text(encoding="utf-8"), re.S | re.M):
        args = re.sub(r"&\s*\n\s*&?", "", m.group(2))
        sigs[m.group(1)] = {a.arg for a in ast.parse(f"def f({args}): pass").body[0].args.args} - {"code"}
    return sigs


def check_code_references(repo_root: Path) -> list[str]:
    """Check that code the docs name still exists: Fortran routines and modules, Fypp macros and their
    documented arguments, example directories, ./mfc.sh flags, and family%attr parameters."""
    toolchain_dir = str(repo_root / "toolchain")
    if toolchain_dir not in sys.path:
        sys.path.insert(0, toolchain_dir)
    try:
        from mfc.cli.commands import MFC_CLI_SCHEMA
        from mfc.cli.docs_gen import _get_command_arguments
        from mfc.params import REGISTRY
    except ImportError:
        return []

    names, macros = _fortran_names(repo_root)
    sigs = _macro_signatures(repo_root)
    families = {n.split("%")[0].split("(")[0] for n in REGISTRY.all_params if "%" in n}
    build_flags = {"--mpi", "--gpu", "--debug", "--reldebug", "--gcov", "--single", "--mixed", "--help"}
    flags = {}
    for cmd in MFC_CLI_SCHEMA.commands:
        accepted = set(build_flags)
        for arg in _get_command_arguments(cmd, MFC_CLI_SCHEMA) + [a for sc in cmd.subcommands or [] for a in sc.arguments]:
            accepted.add("--" + arg.name)
        for name in [cmd.name, *(cmd.aliases or [])]:
            flags[name] = accepted

    errors = []
    for path in _hand_docs(repo_root) + _readmes(repo_root):
        rel = path.relative_to(repo_root)
        text = path.read_text(encoding="utf-8")
        for m in re.finditer(r"`([sfm]_[a-z]\w*)`", text):
            if m.group(1).lower() not in names:
                errors.append(f"  {rel} names `{m.group(1)}`, which is not defined or declared in src/. Fix: update the name")
        for m in re.finditer(r"\$:([A-Z_]+)\b|`(GPU_[A-Z_]+)\b|#:call\s+([A-Z_]+)", text):
            name = m.group(1) or m.group(2) or m.group(3)
            if name not in macros:
                errors.append(f"  {rel} uses the Fypp macro {name}, which src/ does not define. Fix: update or remove it")
        for m in re.finditer(r"(?<![\w/])examples/([A-Za-z0-9][\w.-]*[A-Za-z0-9])(?![_*\w])", text):
            if not _exists(repo_root, f"examples/{m.group(1)}"):
                errors.append(f"  {rel} refers to examples/{m.group(1)}, which does not exist. Fix: update or remove the reference")
        for line in text.splitlines():
            for m in re.finditer(r"\./mfc\.sh\s+([a-z][\w-]*)([^`\n|]*)", line):
                accepted = flags.get(m.group(1))
                for flag in re.findall(r"(?<![\w-])(--[a-z][\w-]*)", m.group(2).split(" -- ")[0]) if accepted and m.group(1) != "run" else []:
                    if flag not in accepted and flag.replace("--no-", "--") not in accepted:
                        errors.append(f"  {rel}: ./mfc.sh {m.group(1)} has no {flag} option. Fix: update the command line")
        for m in re.finditer(r"`([a-z_]+)(\([^`)]*\))?%%?([a-z_]\w*)(\([^`)]*\))?`", text):
            if m.group(1) not in families or re.search(r"[<\[]", m.group(0)):
                continue
            idx = ("(1)", "(2)") if m.group(2) else ("",)  # some members exist only from the second patch on
            sub = "(1)" if m.group(4) else ""
            if not any(f"{m.group(1)}{i}%{m.group(3)}{sub}" in REGISTRY.all_params for i in idx):
                errors.append(f"  {rel} names the parameter `{m.group(0).strip('`')}`, which is not in the registry. Fix: update the name")

    gpu_doc = repo_root / "docs" / "documentation" / "gpuParallelization.md"
    if gpu_doc.exists() and sigs:
        for block in re.finditer(r"<summary><code>(GPU_\w+)</code>(.*?)</details>", gpu_doc.read_text(encoding="utf-8"), re.S):
            documented = set(re.findall(r"^\|\s*`(\w+)`\s*\|", block.group(2), re.M)) - {"code"}
            real = sigs.get(block.group(1))
            if real is None:
                continue  # reported above as an undefined macro
            for arg in sorted(real - documented):
                errors.append(f"  {gpu_doc.relative_to(repo_root)}: {block.group(1)} has an argument {arg} that its table does not document")
            for arg in sorted(documented - real):
                errors.append(f"  {gpu_doc.relative_to(repo_root)}: {block.group(1)} documents an argument {arg} that it no longer takes")
    return errors


def check_duplicate_titles(repo_root: Path) -> list[str]:
    """Check that no page repeats its @page title as its first heading (it shows twice, and again in the sidebar)."""
    errors = []
    for path in _hand_docs(repo_root):
        text = _strip_code_blocks(path.read_text(encoding="utf-8"))
        title = re.search(r"^\s*@page\s+\S+\s+(.+?)\s*$", text, flags=re.MULTILINE)
        first = re.search(r"^#{1,6}\s+(.+?)\s*(?:\{#[\w-]+\})?\s*$", text, flags=re.MULTILINE)
        if title and first and first.group(1).casefold() == title.group(1).casefold():
            errors.append(f"  {path.relative_to(repo_root)} repeats its @page title '{title.group(1)}' as its first heading. Fix: drop the heading (Doxygen shows the @page title)")
    return errors


def check_readme_names(repo_root: Path) -> list[str]:
    """Check that example READMEs are named README.md exactly: docs/examples.sh skips readme.md on case-sensitive file systems (CI)."""
    errors = []
    for case_dir in sorted(p for p in (repo_root / "examples").iterdir() if p.is_dir()):
        for name in os.listdir(case_dir):
            if name.lower() == "readme.md" and name != "README.md":
                errors.append(f"  examples/{case_dir.name}/{name} is not on the Example Cases page (docs/examples.sh reads README.md). Fix: git mv it to README.md")
    return errors


def check_readme_titles(repo_root: Path) -> list[str]:
    """Check that every example README starts with a '# ' title (docs/examples.sh splices them into one page)."""
    return [
        f"  {p.relative_to(repo_root)} does not start with a '# Title' line, so its text runs into the previous example on the Example Cases page"
        for p in _readmes(repo_root)
        if not p.read_text(encoding="utf-8").lstrip().startswith("# ")
    ]


def check_doxygen_markdown(repo_root: Path) -> list[str]:
    """Check hand-written docs and example READMEs for markdown that Doxygen renders wrong.

    READMEs are GitHub-facing; docs/examples.sh escapes %, --flags, doc paths and $ math for
    them, so only the rules that escaping cannot fix apply there.
    """
    errors = []
    for files, hand_written in ((_hand_docs(repo_root), True), (_readmes(repo_root), False)):
        for path in files:
            rel = path.relative_to(repo_root)
            for start, para in _paragraphs(path.read_text(encoding="utf-8")):
                errors.extend(f"  {rel}:{start + off} {msg}" for off, msg in _markdown_issues(para, hand_written))
    return errors


_MODULE_RE = re.compile(r"^\s*module\s+(m_\w+)\s*$", re.IGNORECASE)
_BRIEF_LINE_RE = re.compile(r"^!>\s*@brief\s+(.+)", re.IGNORECASE)
_CONTAINS_RE = re.compile(r"^Contains\s+(module|program)\s+\w+", re.IGNORECASE)


def check_module_briefs(repo_root: Path) -> list[str]:
    """Check that every m_*.fpp/.f90 has a module-level !> @brief before the module declaration."""
    src_dir = repo_root / "src"
    if not src_dir.exists():
        return []

    errors = []
    for fpp in sorted(src_dir.rglob("m_*.[fF]*")):
        if fpp.suffix not in (".fpp", ".f90", ".F90"):
            continue

        lines = fpp.read_text(encoding="utf-8").splitlines()
        # Find the "module m_xxx" declaration
        mod_idx = None
        for i, line in enumerate(lines[:80]):
            if _MODULE_RE.match(line):
                mod_idx = i
                break
        if mod_idx is None:
            continue

        # Scan lines before the module declaration for !> @brief
        found_brief = False
        for i in range(mod_idx):
            m = _BRIEF_LINE_RE.match(lines[i].strip())
            if m and not _CONTAINS_RE.match(m.group(1)):
                found_brief = True
                break

        if not found_brief:
            rel = fpp.relative_to(repo_root)
            errors.append(f"  {rel} has no module-level !> @brief before the module declaration. Fix: add '!> @brief <description>' on the line before 'module ...'")

    return errors


def check_module_categories(repo_root: Path) -> list[str]:
    """Check that every m_*.fpp/.f90 module is listed in module_categories.json."""
    categories_file = repo_root / "docs" / "module_categories.json"
    if not categories_file.exists():
        return []

    categories = json.loads(categories_file.read_text(encoding="utf-8"))
    categorized = set()
    for entry in categories:
        categorized.update(entry["modules"])

    src_dir = repo_root / "src"
    if not src_dir.exists():
        return []

    errors = []
    for fpp in sorted(src_dir.rglob("m_*.[fF]*")):
        if fpp.suffix not in (".fpp", ".f90", ".F90"):
            continue
        name = fpp.stem
        if name not in categorized:
            rel = fpp.relative_to(repo_root)
            cats = ", ".join(e["category"] for e in categories)
            errors.append(
                f"  {rel}: module {name} is not in docs/module_categories.json.\n"
                f'    Fix: open docs/module_categories.json and add "{name}" to one of: {cats}.\n'
                f"    This ensures it appears on the Code Architecture page."
            )

    return errors


def check_page_date_footers(repo_root: Path) -> list[str]:
    """Check that no tracked doc is staged with a last-updated footer (docs/inject-dates.py adds it at build time).

    Reads the index, not the working tree: a local docs build writes footers into every page, and only a staged one
    would freeze its date.
    """
    import subprocess

    try:
        tracked = subprocess.run(["git", "ls-files", "docs/documentation/*.md"], capture_output=True, text=True, cwd=repo_root, check=True).stdout.split()
    except (FileNotFoundError, subprocess.CalledProcessError):
        return []
    errors = []
    for rel in tracked:
        staged = subprocess.run(["git", "show", f":{rel}"], capture_output=True, text=True, cwd=repo_root, check=False).stdout
        if "Page last updated:" in staged:
            errors.append(f"  {rel} is staged with a 'Page last updated' footer, which freezes its date. Fix: drop the footer (the docs build adds it from git history)")
    return errors


# Built-site checks (python3 toolchain/mfc/lint_docs.py --html <doxygen html dir> [--warnings <log>]):
# the rendered result of the generated pages, which the source checks above cannot see.


class _ProseParser(HTMLParser):
    """Collect the visible text of a Doxygen page body as (kind, text) with kind "text" or "code", and its links."""

    _VOID = {"br", "img", "hr", "input", "meta", "link", "wbr"}

    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.stack: list[tuple[str, str]] = []
        self.parts: list[tuple[str, str]] = []
        self.links: list[str] = []

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if tag == "a" and a.get("href"):
            self.links.append(a["href"])
        if tag in self._VOID:
            return
        cls = (a.get("class") or "").split()
        kind = "skip" if tag in ("script", "style", "pre") or "fragment" in cls else "code" if tag == "code" or "tt" in cls else ""
        self.stack.append((tag, kind))

    def handle_endtag(self, tag):
        if any(t == tag for t, _ in self.stack):
            while self.stack and self.stack.pop()[0] != tag:
                pass

    def handle_data(self, data):
        kinds = {k for _, k in self.stack}
        if "skip" not in kinds:
            self.parts.append(("code" if "code" in kinds else "text", data))


_HTML_MATH_RE = re.compile(r"\\\(.*?\\\)|\\\[.*?\\\]|\\begin\{(\w+\*?)\}.*?\\end\{\1\}|(?<!\\)\$[^$\n]+?\$", re.S)

_HTML_TEXT_RULES = [
    (re.compile(r"(?:^|\s)\|[^|\n]{1,200}\|[^|\n]{0,200}\|(?:\s|$)|\|\s*[\u2014\u2013-]+:?\s*\|"), "a markdown table printed as text (a | in a cell's code or math)"),
    (re.compile(r"\[[A-Za-z][\w-]*[:;]\]"), "an unresolved \\cite key"),
    (re.compile(r"\w\*\*|\*\*\w"), "** that Doxygen did not turn into bold"),
    (re.compile(r"`"), "a backtick that did not open a code span"),
    (re.compile("(?:^|[\\s(\\[])\u2013[a-zA-Z][\\w-]*"), "a --flag rendered with an en-dash"),
    (re.compile(r"(?<![\w\\])[@\\](?:cite|ref|subpage|f\$|f\[|f\])(?![a-zA-Z])"), "an unprocessed Doxygen command"),
    (re.compile(r"\\(?:frac|tfrac|mathrm|text|alpha|beta|gamma|delta|rho|sigma|tau|mu|nu|pi|infty|partial|nabla|sum|sqrt|cdot|times|Delta)(?![a-zA-Z])"), "TeX outside math"),
    (re.compile(r"\{[^{}\n]*(?:\.join\(|\.items\(\)|\bfor \w+ in\b)[^{}\n]*\}|'\s*,\s*'\.join\("), "Python source printed instead of its value"),
    (re.compile(r"%%"), "a literal %%"),
]


def check_built_html(html_dir: Path) -> list[str]:
    """Scan built Doxygen HTML for markup that did not render: raw tables, citations, bold, flags, TeX and links."""
    errors = []
    for page in sorted(html_dir.glob("*.html")):
        text = page.read_text(encoding="utf-8", errors="replace")
        m = re.search(r'<div class="contents">(.*)', text, re.S)
        parser = _ProseParser()
        parser.feed(m.group(1) if m else text)
        prose = _HTML_MATH_RE.sub(" ", "".join(d if k == "text" else " " for k, d in parser.parts))
        code = [d for k, d in parser.parts if k == "code"]
        for rx, what in _HTML_TEXT_RULES:
            for hit in {prose[max(0, x.start() - 40) : x.end() + 40].replace("\n", " ").strip() for x in rx.finditer(prose)}:
                errors.append(f"  {page.name}: {what}: ...{hit}...")
        errors.extend(f"  {page.name}: a literal %% in code: `{c}`" for c in code if "%%" in c)
        for href in parser.links:
            target = href.split("#")[0]
            if target and not re.match(r"[a-z]+:|\.\./", target) and not (html_dir / target).exists():
                errors.append(f"  {page.name}: link to missing page {href}")
    return errors


# Doxygen warnings that mean a page renders wrong (raw \cite keys, dropped links, eaten formulas, raw TeX)
_DOXYGEN_WARNING_RE = re.compile(
    r"\\cite command|unable to resolve reference|Wrong formula id|unknown command|Unsupported xml/html tag|Unexpected html tag|end of comment block while|outside of section context"
)


def check_doxygen_warnings(log: Path) -> list[str]:
    """Report the Doxygen warnings that correspond to broken rendering."""
    if not log.exists():
        return [f"  {log} not found"]
    return [f"  {line.strip()}" for line in log.read_text(encoding="utf-8", errors="replace").splitlines() if _DOXYGEN_WARNING_RE.search(line)]


# Stale issue references (python3 toolchain/mfc/lint_docs.py --issues; needs the gh CLI and network, run by the
# Lint Gate in test.yml): text that calls a closed issue open.
_ISSUE_REF_RE = re.compile(r"(?:(?<![\w/&])#|MFlowCode/MFC/(?:issues|pull)/)(\d{3,5})\b")
_STILL_OPEN_RE = re.compile(r"\bopen\b|\bpending\b|\buntil\b|\bnot yet\b|\btracked\b|\bunfixed\b|to be fixed|\bwaiting\b", re.I)


def check_issue_states(repo_root: Path) -> list[str]:
    """Flag docs that describe a closed MFC issue or merged PR as still open, by the words around the reference."""
    import subprocess  # pylint: disable=import-outside-toplevel

    refs = []
    for path in _hand_docs(repo_root) + _readmes(repo_root):
        for i, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            for m in _ISSUE_REF_RE.finditer(line):
                if "github.com/" in line[max(0, m.start() - 60) : m.start()] and "MFlowCode/MFC" not in line[max(0, m.start() - 60) : m.end()]:
                    continue  # another repository's issue
                refs.append((m.group(1), path.relative_to(repo_root), i, line[max(0, m.start() - 80) : m.end() + 60]))
    states = {}
    for num in sorted({r[0] for r in refs}, key=int):
        query = f'query{{repository(owner:"MFlowCode",name:"MFC"){{issueOrPullRequest(number:{num}){{... on Issue{{state}} ... on PullRequest{{state}}}}}}}}'
        res = subprocess.run(["gh", "api", "graphql", "-f", f"query={query}", "--jq", ".data.repository.issueOrPullRequest.state"], capture_output=True, text=True, check=False)
        states[num] = res.stdout.strip()
    return [
        f"  {rel}:{line} calls #{num} open or pending, but it is {states[num].lower()}: ...{context.strip()}... Fix: update the text"
        for num, rel, line, context in refs
        if states.get(num) in ("CLOSED", "MERGED") and _STILL_OPEN_RE.search(context)
    ]


def main():
    repo_root = Path(__file__).resolve().parents[2]

    if "--issues" in sys.argv:
        errors = check_issue_states(repo_root)
        if errors:
            print("Stale issue references:")
            print("\n".join(errors))
            sys.exit(1)
        return

    if "--html" in sys.argv:
        # Post-build mode (docs workflow): lint_docs.py --html <html dir> [--warnings <doxygen log>]
        args = sys.argv[1:]
        errors = check_built_html(Path(args[args.index("--html") + 1]))
        # The generated pages exist only after a build: check they came out ASCII too
        for name in sorted(_gitignored_docs(repo_root)):
            if name.endswith(".md"):
                path = repo_root / "docs" / "documentation" / name
                errors += _non_ascii(path, path.relative_to(repo_root))
        if "--warnings" in args:
            errors += check_doxygen_warnings(Path(args[args.index("--warnings") + 1]))
        if errors:
            print("Built documentation check failed:")
            print("\n".join(errors))
            sys.exit(1)
        return

    all_errors = []
    all_errors.extend(check_docs(repo_root))
    all_errors.extend(check_cite_keys(repo_root))
    all_errors.extend(check_param_refs(repo_root))
    all_errors.extend(check_documented_enum_values(repo_root))
    all_errors.extend(check_page_refs(repo_root))
    all_errors.extend(check_validation_tree(repo_root))
    all_errors.extend(check_math_syntax(repo_root))
    all_errors.extend(check_unpaired_math(repo_root))
    all_errors.extend(check_doxygen_percent(repo_root))
    all_errors.extend(check_doxygen_commands_in_backticks(repo_root))
    all_errors.extend(check_single_quote_in_backtick(repo_root))
    all_errors.extend(check_mathjax_config(repo_root))
    all_errors.extend(check_param_math_symbols(repo_root))
    all_errors.extend(check_doxygen_markdown(repo_root))
    all_errors.extend(check_readme_names(repo_root))
    all_errors.extend(check_readme_titles(repo_root))
    all_errors.extend(check_duplicate_titles(repo_root))
    all_errors.extend(check_ascii(repo_root))
    all_errors.extend(check_code_references(repo_root))
    all_errors.extend(check_section_anchors(repo_root))
    all_errors.extend(check_physics_docs_coverage(repo_root))
    all_errors.extend(check_identifier_refs(repo_root))
    all_errors.extend(check_cli_refs(repo_root))
    all_errors.extend(check_module_briefs(repo_root))
    all_errors.extend(check_module_categories(repo_root))
    all_errors.extend(check_page_date_footers(repo_root))

    if all_errors:
        print("Doc reference check failed:")
        for e in all_errors:
            print(e)
        sys.exit(1)


if __name__ == "__main__":
    main()
