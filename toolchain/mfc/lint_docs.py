"""Check that file paths, cite keys, parameters, and @ref targets in docs still exist."""

import json
import re
import sys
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

# Match \cite Key references in markdown (Doxygen-style)
CITE_RE = re.compile(r"\\cite\s+(\w+)")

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
    "docs/documentation/equations.md": {"bub_pp%%"},
    "docs/documentation/case.md": CASE_MD_SKIP,
}

# Match @ref and @subpage page_id patterns (page IDs may contain hyphens)
REF_RE = re.compile(r"@(ref|subpage)\s+([\w-]+)")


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
            if not (repo_root / path_str).exists():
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

    for md_file in sorted(doc_dir.glob("*.md")):
        text = md_file.read_text(encoding="utf-8")
        rel = md_file.relative_to(repo_root)
        for match in CITE_RE.finditer(text):
            key = match.group(1)
            if key.lower() not in valid_keys:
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
            if ref_target not in page_ids:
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
        # Private helpers — called from check_* methods, not check methods themselves
        "_check_order_fits_grid",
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


# LaTeX commands that require AMSmath but are not reliably loaded by the
# MathJax configuration (config.js).  Use the standard alternatives instead.
_AMSMATH_ONLY_CMDS = {
    "dfrac": "frac",
    "tfrac": "frac",
    "dbinom": "binom",
    "tbinom": "binom",
    "dddot": "dot",
    "ddddot": "dot",
}


def check_amsmath_in_doxygen_math(repo_root: Path) -> list[str]:
    """Flag AMSmath-only commands in Doxygen math that may not render."""
    doc_dir = repo_root / "docs" / "documentation"
    if not doc_dir.exists():
        return []

    ignored = _gitignored_docs(repo_root)
    # Match \f$...\f$ inline or content between \f[ and \f]
    inline_re = re.compile(r"\\f\$(.*?)\\f\$")
    cmd_names = "|".join(re.escape(c) for c in sorted(_AMSMATH_ONLY_CMDS))
    ams_re = re.compile(rf"\\({cmd_names})\b")

    errors = []
    for md_file in sorted(doc_dir.glob("*.md")):
        if md_file.name in ignored:
            continue
        text = md_file.read_text(encoding="utf-8")
        rel = md_file.relative_to(repo_root)
        in_code = False
        in_display = False

        for i, line in enumerate(text.split("\n"), 1):
            if line.strip().startswith("```"):
                in_code = not in_code
                continue
            if in_code:
                continue

            # Check inline math \f$...\f$
            for m in inline_re.finditer(line):
                for cm in ams_re.finditer(m.group(1)):
                    alt = _AMSMATH_ONLY_CMDS[cm.group(1)]
                    errors.append(f"  {rel}:{i} uses \\{cm.group(1)} (AMSmath) in math. Fix: use \\{alt} instead")

            # Check display math lines between \f[ and \f]
            if "\\f[" in line:
                in_display = True
            if in_display:
                for cm in ams_re.finditer(line):
                    alt = _AMSMATH_ONLY_CMDS[cm.group(1)]
                    errors.append(f"  {rel}:{i} uses \\{cm.group(1)} (AMSmath) in math. Fix: use \\{alt} instead")
            if "\\f]" in line:
                in_display = False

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


def main():
    repo_root = Path(__file__).resolve().parents[2]

    all_errors = []
    all_errors.extend(check_docs(repo_root))
    all_errors.extend(check_cite_keys(repo_root))
    all_errors.extend(check_param_refs(repo_root))
    all_errors.extend(check_page_refs(repo_root))
    all_errors.extend(check_validation_tree(repo_root))
    all_errors.extend(check_math_syntax(repo_root))
    all_errors.extend(check_unpaired_math(repo_root))
    all_errors.extend(check_doxygen_percent(repo_root))
    all_errors.extend(check_doxygen_commands_in_backticks(repo_root))
    all_errors.extend(check_single_quote_in_backtick(repo_root))
    all_errors.extend(check_amsmath_in_doxygen_math(repo_root))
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
