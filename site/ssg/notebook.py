"""Jupyter notebooks (.ipynb) as course sources.

The site shows a notebook as a page: Markdown cells as text, code cells
highlighted, and text outputs (if the notebook was saved with any) as output
blocks. Images and other rich outputs are left out: the course's notebooks are
committed without outputs and executed by `make run`. Only the standard
library is used, so the site needs no Jupyter packages."""

from __future__ import annotations

import json


def _text(value: str | list[str]) -> str:
    return value if isinstance(value, str) else "".join(value)


def _fence(body: str, lang: str = "") -> str:
    ticks = "```"
    while ticks in body:  # a cell that itself contains ``` needs a longer fence
        ticks += "`"
    return f"{ticks}{lang}\n{body.rstrip()}\n{ticks}"


def cells(text: str) -> list[dict]:
    nb = json.loads(text)
    return [c for c in nb.get("cells", []) if isinstance(c, dict)]


def language(text: str) -> str:
    nb = json.loads(text)
    meta = nb.get("metadata", {})
    return (meta.get("language_info", {}).get("name")
            or meta.get("kernelspec", {}).get("language") or "python")


def to_markdown(text: str) -> str:
    """The notebook as one Markdown document (for the site page)."""
    lang = language(text)
    parts = []
    for cell in cells(text):
        source = _text(cell.get("source", ""))
        kind = cell.get("cell_type")
        if kind == "markdown":
            parts.append(source.strip())
        elif kind == "code" and source.strip():
            parts.append(_fence(source, lang))
            for out in cell.get("outputs", []):
                if out.get("output_type") == "stream":
                    body = _text(out.get("text", ""))
                else:
                    body = _text(out.get("data", {}).get("text/plain", ""))
                if body.strip():
                    parts.append(_fence(body, "text"))
    return "\n\n".join(p for p in parts if p) + "\n"


def to_script(text: str) -> str:
    """The notebook as a percent-format script (for the PDF's source appendix):
    code cells as code, Markdown cells as comments under '# %% [markdown]'."""
    parts = []
    for cell in cells(text):
        source = _text(cell.get("source", "")).rstrip()
        if cell.get("cell_type") == "markdown":
            body = "\n".join(("# " + line).rstrip() for line in source.splitlines())
            parts.append("# %% [markdown]\n" + body)
        elif cell.get("cell_type") == "code" and source:
            parts.append("# %%\n" + source)
    return "\n\n".join(parts) + "\n"
