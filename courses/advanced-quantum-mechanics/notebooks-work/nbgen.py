"""Generate the twelve chapter notebooks of advanced-quantum-mechanics with nbformat.

Usage: python nbgen.py [chapter numbers...]   (default: all twelve)
Each chapter module chNN.py defines SLUG, TITLE, ANCHOR, INTRO and CELLS
(a list of ("md" | "code", source) pairs). Notebooks are written without
outputs into the course's notebooks/ directory.
"""
import importlib
import sys
import textwrap
from pathlib import Path

import nbformat
from nbformat import v4

COURSE = Path.home() / "Projects/examples-wt/advanced-quantum-mechanics/advanced-quantum-mechanics"
SETUP = ("import sys, pathlib; sys.path.insert(0, str(pathlib.Path.cwd().parent))\n"
         "import numpy as np\n"
         "import matplotlib.pyplot as plt\n"
         "import aqm")
META = {"kernelspec": {"name": "python3", "display_name": "Python 3", "language": "python"},
        "language_info": {"name": "python"}}


def clean(src: str) -> str:
    return textwrap.dedent(src).strip("\n")


def build(num: int) -> Path:
    mod = importlib.import_module(f"ch{num:02d}")
    nb = v4.new_notebook()
    nb.metadata = META
    head = (f"# Chapter {num} — {mod.TITLE}\n\n"
            f"[THEORY.md, Chapter {num}](../THEORY.md#{mod.ANCHOR})\n\n"
            + clean(mod.INTRO))
    cells = [v4.new_markdown_cell(head), v4.new_code_cell(SETUP)]
    for kind, src in mod.CELLS:
        cells.append(v4.new_markdown_cell(clean(src)) if kind == "md" else v4.new_code_cell(clean(src)))
    for c in cells:
        if c.cell_type == "code":
            c.outputs, c.execution_count = [], None
    nb.cells = cells
    for i, c in enumerate(nb.cells):
        c.id = f"ch{num:02d}-{i:02d}"
    nbformat.validate(nb)
    out = COURSE / "notebooks" / f"ch{num:02d}-{mod.SLUG}.ipynb"
    nbformat.write(nb, out)
    return out


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).parent))
    nums = [int(a) for a in sys.argv[1:]] or list(range(1, 13))
    for n in nums:
        print(build(n))
