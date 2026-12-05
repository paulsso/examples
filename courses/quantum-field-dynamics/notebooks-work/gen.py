"""Generate the twelve chapter notebooks of quantum-field-dynamics with nbformat.

    python3 gen.py <course-dir>

Every notebook: a title cell (chapter title, link into THEORY.md, what the
reader will do), the setup cell, then Markdown/code pairs. Written without
outputs and with fixed cell ids, so regenerating gives identical files.
"""

import sys
from pathlib import Path

import nbformat
from nbformat.v4 import new_code_cell, new_markdown_cell, new_notebook

sys.path.insert(0, str(Path(__file__).parent))
import nb_ch01_04  # noqa: E402
import nb_ch05_08  # noqa: E402
import nb_ch09_12  # noqa: E402

SETUP = (
    "import sys, pathlib; sys.path.insert(0, str(pathlib.Path.cwd().parent))\n"
    "import numpy as np\n"
    "import matplotlib.pyplot as plt\n"
    "import qfd"
)

METADATA = {
    "kernelspec": {"name": "python3", "display_name": "Python 3", "language": "python"},
    "language_info": {"name": "python"},
}


def build(spec):
    num, slug, title, anchor = spec["num"], spec["slug"], spec["title"], spec["anchor"]
    head = (f"# Chapter {num} — {title}\n\n"
            f"[THEORY.md, Chapter {num}](../THEORY.md#{anchor})\n\n"
            f"{spec['intro'].strip()}")
    cells = [new_markdown_cell(head), new_code_cell(SETUP)]
    for md, code in spec["pairs"]:
        cells.append(new_markdown_cell(md.strip()))
        cells.append(new_code_cell(code.strip()))
    assert 4 <= len(cells) - 2 <= 8, (num, len(cells))
    for i, cell in enumerate(cells):
        cell["id"] = f"ch{num:02d}-cell{i:02d}"
        if cell["cell_type"] == "code":
            cell["execution_count"] = None
            cell["outputs"] = []
    nb = new_notebook(cells=cells, metadata=METADATA)
    nbformat.validate(nb)
    return f"ch{num:02d}-{slug}.ipynb", nb


def main():
    out = Path(sys.argv[1]) / "notebooks"
    out.mkdir(parents=True, exist_ok=True)
    specs = nb_ch01_04.NOTEBOOKS + nb_ch05_08.NOTEBOOKS + nb_ch09_12.NOTEBOOKS
    assert [s["num"] for s in specs] == list(range(1, 13))
    for spec in specs:
        name, nb = build(spec)
        nbformat.write(nb, out / name)
        print("wrote", out / name)


if __name__ == "__main__":
    main()
