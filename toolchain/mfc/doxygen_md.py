"""Escape markdown for Doxygen.

Doxygen differs from GitHub markdown in ways that silently corrupt pages:

- ``%`` before a letter or ``_`` is deleted, even inside a code span: ``a%b`` renders ``ab``.
  ``%%`` before a letter renders ``%``; elsewhere ``%%`` stays ``%%``.
- ``--`` in prose becomes an en-dash, so ``--mpi`` renders with an en-dash. Code spans keep it.
- A ``|`` in a table cell ends the cell, even inside a code span or math, and breaks the table.
- A mention of ``docs/documentation/<name>.md`` links to a file page that is never generated.
- TeX in GitHub ``$...$`` math is parsed as Doxygen commands and markdown (``_`` as emphasis).

Generators escape their output here; ``lint_docs.py`` checks hand-written pages for the same patterns.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

_PCT_RE = re.compile(r"(?<!%)%(?=[A-Za-z_])")
_FLAG_RE = re.compile(r"(?<![\w`-])(--(?:[A-Za-z][\w*-]*)?)(?![\w*-])")
_ENV_RE = re.compile(r"(?<![\w`\\])(\$[A-Z_][A-Z0-9_]*[^\s,;)]*)")
_SPAN_RE = re.compile(r"(`+)(.+?)\1|<code[^>]*>.*?</code>")
_URL_RE = re.compile(r"https?://[^\s)>]+|\]\([^)]*\)")
_DOC_PATH_RE = re.compile(r"`?(?:docs/documentation/)?\b([\w-]+)\.md\b`?")
_INLINE_MATH_RE = re.compile(r"(?<![\\$\w])\$(?=\S)([^$\n]+?)(?<=\S)\$(?![\w$])")
_DISPLAY_MATH_RE = re.compile(r"\$\$(.+?)\$\$")
_FENCE_RE = re.compile(r"^\s*(```|~~~)")


def _outside(pattern: re.Pattern, text: str, fn) -> str:
    """Apply fn to the parts of text that pattern does not match."""
    out, pos = [], 0
    for m in pattern.finditer(text):
        out.append(fn(text[pos : m.start()]))
        out.append(m.group(0))
        pos = m.end()
    out.append(fn(text[pos:]))
    return "".join(out)


def escape_percent(text: str) -> str:
    """Double every ``%`` that precedes a letter or ``_`` (Doxygen deletes it otherwise). URLs are left alone."""
    return _outside(_URL_RE, text, lambda s: _PCT_RE.sub("%%", s))


def _code_flags(text: str, bare: bool) -> str:
    """Put --flags in prose (outside code spans) in backticks; bare=True also a lone --."""

    def sub(s: str) -> str:
        return _FLAG_RE.sub(lambda m: f"`{m.group(1)}`" if bare or len(m.group(1)) > 2 else m.group(1), s)

    return _outside(_SPAN_RE, text, sub)


_HTML_TAGS = "code|b|i|em|strong|br|details|summary|p|ul|li|ol|a|pre|table|tr|td|th|sup|sub|hr|div|span"


def escape_prose(text: str) -> str:
    """Make generated prose (help text, validator messages) render as written.

    Beyond the module-level rules: ``#word`` would be a section reference, a bare ``<word>``
    placeholder an unknown XML tag, and ``$HOME ... $PATH`` inline math, so all are escaped.
    """
    text = _code_flags(text, bare=True)
    # $VARS in code, where MathJax ($...$ math) does not look
    text = _outside(_SPAN_RE, text, lambda s: _ENV_RE.sub(r"`\1`", s))
    text = _outside(_SPAN_RE, text, lambda s: re.sub(r"(?<![\\&\w])#([A-Za-z])", r"\\#\1", s))
    text = _outside(_SPAN_RE, text, lambda s: re.sub(rf"<(?!/?(?:{_HTML_TAGS})\b)(\w+)>", r"\\<\1>", s))
    return escape_percent(text)


def escape_cell(text: str) -> str:
    """escape_prose for a table cell, with ``|`` escaped (Doxygen ends the cell at a bare ``|``)."""
    return re.sub(r"(?<!\\)\|", r"\\|", escape_prose(text))


def page_ids(doc_dir: Path) -> dict:
    """Map each <doc_dir>/<name>.md basename to its @page id."""
    ids = {}
    for md in doc_dir.glob("*.md"):
        m = re.search(r"^\s*@page\s+([\w-]+)", md.read_text(encoding="utf-8"), flags=re.MULTILINE)
        if m:
            ids[md.stem] = m.group(1)
    return ids


def _github_math(text: str) -> str:
    """Rewrite GitHub $...$ / $$...$$ math as Doxygen \\f$...\\f$ / \\f[...\\f]."""
    text = _DISPLAY_MATH_RE.sub(lambda m: f"\\f[{m.group(1)}\\f]", text)
    return _INLINE_MATH_RE.sub(lambda m: f"\\f${m.group(1)}\\f$", text)


def escape_document(text: str, ids: dict | None = None, readme: bool = False) -> str:
    """Escape a whole markdown document for Doxygen, leaving fenced and indented code alone.

    ids maps doc basenames to @page ids, so a mention of docs/documentation/<name>.md becomes
    @ref <id>. readme=True also demotes headings one level and converts GitHub math, for a
    README spliced into a docs page.
    """
    ids = ids or {}

    def doc_ref(m: re.Match) -> str:
        return f"@ref {ids[m.group(1)]}" if m.group(1) in ids else m.group(0)

    out, in_fence, prev_blank, in_indented = [], False, True, False
    for raw in text.split("\n"):
        if _FENCE_RE.match(raw):
            in_fence = not in_fence
            out.append(raw)
            continue
        in_indented = bool(re.match(r"(?: {4}|\t)", raw)) and (prev_blank or in_indented)
        prev_blank = not raw.strip()
        if in_fence or in_indented:
            out.append(raw)
            continue
        line = raw
        if readme:
            line = ("#" + line) if line.startswith("#") else line
            line = _outside(_SPAN_RE, line, _github_math)
        line = _outside(_URL_RE, line, lambda s: _DOC_PATH_RE.sub(doc_ref, s))
        out.append(escape_percent(_code_flags(line, bare=False)))
    return "\n".join(out)


if __name__ == "__main__":
    # README filter for docs/examples.sh: python3 doxygen_md.py <docs/documentation> < README.md
    sys.stdout.write(escape_document(sys.stdin.read(), page_ids(Path(sys.argv[1])), readme=True))
