"""Generate specs, skeletons and the anchor list for the four quantum courses.

    python3 gen.py              # specs + ANCHORS.md only
    python3 gen.py --skeletons  # also (re)write the course skeletons in the worktrees
"""
import sys
from pathlib import Path

QC = Path.home() / "scratch/qc"
WT = Path.home() / "Projects/examples-wt"
sys.path.insert(0, str(QC))
sys.path.insert(0, str(Path.home() / "Projects/examples/site"))
from courses import COURSES  # noqa: E402
from ssg.slug import github_slug  # noqa: E402

CORE = (QC / "core.py").read_text()


def anchor(n, title):
    return github_slug(f"Chapter {n} — {title}")


def spec(c):
    lines = [f"# Course spec: {c['dir']}", "",
             "## The course",
             f"- **Directory:** `{c['dir']}`",
             f"- **Title:** {c['title']} (THEORY.md: \"{c['title']} — Theory Companion\")",
             f"- **Summary:** {c['summary']}",
             f"- **Language and tooling:** Python 3.10+, NumPy, SciPy (theory); matplotlib + Jupyter (notebooks). "
             f"Notebook course: shared module `{c['module']}.py`, notebooks `notebooks/chNN-<slug>.ipynb`.",
             "- **Platform the numbers come from:** x86-64 Linux, Python 3.11, NumPy 2.4, SciPy 1.17 "
             "(CODATA 2022 constants via scipy.constants: α⁻¹ = 137.035999177).",
             f"- **Reader:** {c['reader']}",
             f"- **Site track:** Quantum physics; short = \"{c['short']}\", lang = \"Python · Jupyter\"",
             f"- **Sibling courses to cross-reference:** {c['siblings']}",
             f"- **The thread through the course:** {c['thread']}"]
    if c["extra"]:
        lines.append(f"- **Course-specific rules:** {c['extra']}")
    lines += ["", "## Chapters", ""]
    for n, (title, guide) in enumerate(c["chapters"], 1):
        lines += [f"### Chapter {n} — {title}",
                  f"- Anchor: `#{anchor(n, title)}`",
                  f"- Content, worked examples and the numbers to show (verify every one; if one is wrong, "
                  f"use the right value and report it): {guide}",
                  ""]
    return "\n".join(lines) + "\n"


def theory_skeleton(c):
    toc = [f"{n}. [{t}](#{anchor(n, t)})" for n, (t, _) in enumerate(c["chapters"], 1)]
    toc.append(f"{len(c['chapters']) + 1}. [Further reading](#further-reading)")
    return (f"# {c['title']} — Theory Companion\n\n<!-- PREAMBLE: written at assembly -->\n\n"
            "## Table of Contents\n\n" + "\n".join(toc)
            + "\n\n---\n\n<!-- CHAPTERS -->\n\n## Further reading\n\n<!-- READING -->\n")


def module_skeleton(c):
    return (f'"""{c["module"]}.py — the shared code of the {c["title"]} course.\n\n'
            "The chapter notebooks (notebooks/chNN-*.ipynb) import this module, and\n"
            "theory_examples.py checks every number THEORY.md quotes through it.\n"
            "Units: SI where constants appear; model units (ħ = m = 1, or natural\n"
            "units) inside the calculations, as each function's docstring says.\n"
            '"""\n\n' + CORE + "\n# <!-- CHAPTER BLOCKS -->\n")


def main():
    anchors = ["# Chapter anchors of the four quantum courses", "",
               "Link to a sibling chapter as `../<dir>/THEORY.md#<anchor>`. These files are being written in "
               "parallel; the anchors below are final.", ""]
    for c in COURSES:
        anchors.append(f"## {c['dir']} — {c['title']}")
        for n, (t, _) in enumerate(c["chapters"], 1):
            anchors.append(f"- Chapter {n} — {t}: `../{c['dir']}/THEORY.md#{anchor(n, t)}`")
        anchors.append("")
        d = QC / c["dir"]
        d.mkdir(exist_ok=True)
        (d / "SPEC.md").write_text(spec(c))
        if "--skeletons" in sys.argv:
            root = WT / c["dir"] / c["dir"]
            (root / "THEORY.md").write_text(theory_skeleton(c))
            (root / f"{c['module']}.py").write_text(module_skeleton(c))
    (QC / "ANCHORS.md").write_text("\n".join(anchors))


if __name__ == "__main__":
    main()
