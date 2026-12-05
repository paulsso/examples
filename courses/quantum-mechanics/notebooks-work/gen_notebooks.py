"""Write the twelve chapter notebooks of the quantum-mechanics course (nbformat v4, no outputs)."""
import sys
from pathlib import Path

import nbformat
from nbformat.v4 import new_code_cell, new_markdown_cell, new_notebook

sys.path.insert(0, str(Path(__file__).parent))
from gen_part1 import CHAPTERS_1_6      # noqa: E402
from gen_part2 import CHAPTERS_7_12     # noqa: E402

COURSE = Path.home() / "Projects/examples-wt/quantum-mechanics/quantum-mechanics"
SETUP = """\
import sys, pathlib
sys.path.insert(0, str(pathlib.Path.cwd().parent))

import numpy as np
import matplotlib.pyplot as plt
import qm"""
META = {"kernelspec": {"name": "python3", "display_name": "Python 3", "language": "python"},
        "language_info": {"name": "python"}}


def build(ch):
    n = ch["n"]
    first = (f"# Chapter {n} — {ch['title']}\n\n"
             f"[THEORY.md, Chapter {n}](../THEORY.md#{ch['anchor']})\n\n{ch['intro']}")
    cells = [new_markdown_cell(first), new_code_cell(SETUP)]
    for kind, src in ch["cells"]:
        cells.append(new_markdown_cell(src) if kind == "md" else new_code_cell(src))
    for i, c in enumerate(cells):
        c["id"] = f"ch{n:02d}-{i:02d}"
    nb = new_notebook(cells=cells, metadata=META)
    nbformat.validate(nb)
    return nb


def main():
    out = COURSE / "notebooks"
    out.mkdir(exist_ok=True)
    for ch in CHAPTERS_1_6 + CHAPTERS_7_12:
        path = out / f"{ch['slug']}.ipynb"
        nbformat.write(build(ch), path)
        print("wrote", path.relative_to(COURSE))


if __name__ == "__main__":
    main()
