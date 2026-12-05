#!/usr/bin/env python3
"""Assemble a course from its writers' fragment folders.

    ~/.venvs/examples/bin/python ~/scratch/qc/assemble.py <course-dir>

Reads ~/scratch/qc/<course>/w*/ and writes, in the course's worktree:
  <module>.py         core + every chNN_module.py in chapter order, imports hoisted
  theory_examples.py  the harness with every chapter_N filled in
  THEORY.md           preamble + TOC + chapters + merged Further reading
Then runs `make theory` and the worktree's site/theory_check.py (structure, agreement, quoted outputs).
"""
import ast
import re
import subprocess
import sys
from pathlib import Path

QC = Path.home() / "scratch/qc"
WT = Path.home() / "Projects/examples-wt"
PY = str(Path.home() / ".venvs/examples/bin/python")
sys.path.insert(0, str(QC))
from courses import COURSES, RADAR  # noqa: E402
from gen import module_skeleton, theory_skeleton  # noqa: E402
from run_fragment import build  # noqa: E402

PREAMBLE = """[DOCUMENTATION.md](DOCUMENTATION.md) explains what each chapter's notebook
explores and what every function of [`{module}.py`]({module}.py) computes. This
companion explains **why**: {why}. Each chapter keeps the course's numbering
and has four parts: *Theory*, *Worked example*, *Exercises* (with answers)
and *Test sketch*.

The reader: {reader}

Every number below is printed and checked by
[`theory_examples.py`](theory_examples.py), which uses the same module the
notebooks in [`notebooks/`](notebooks/) import:

```bash
make theory     # runs theory_examples.py: NumPy and SciPy only, no Jupyter
```

```text
{tail}
```

Platform for every number: x86-64 Linux, Python 3.11, NumPy 2.4, SciPy 1.17,
with CODATA 2022 constants from `scipy.constants`. The computations are
deterministic (seeded where random); results are printed to at most about
eight significant digits so they do not depend on the linear-algebra library.

{thread}
"""

WHY = {
    "quantum-mechanics": "the derivations behind each result, the closed forms the numerics are checked against, and the places where classical intuition or a naive calculation gives the wrong answer",
    "advanced-quantum-mechanics": "the concepts behind each chapter, derived compactly, and a larger set of exercises than usual, each with a full worked solution whose numbers are checked by the program",
    "quantum-field-theory": "the derivations behind each result in natural units (ħ = c = 1, metric (+, −, −, −)), the closed forms the numerics are checked against, and the places where single-particle intuition or a naive calculation fails",
    "radar-engineering": "the derivations behind each stage of a radar, from the radar equation to SAR image formation, the closed forms the simulations are checked against, and the places where intuition or a naive design gives the wrong answer",
    "quantum-field-dynamics": "the derivations behind each result in natural units (ħ = c = 1), first on a lattice or in zero dimensions where everything can be checked exactly, then the continuum statement, and the places where a naive calculation fails",
}


def hoist_imports(text: str) -> tuple[list[str], str]:
    """Split a module fragment into its top-level import lines and the rest."""
    tree = ast.parse(text)
    lines = text.splitlines()
    imports, drop = [], set()
    for node in tree.body:
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            seg = lines[node.lineno - 1: node.end_lineno]
            imports.append("\n".join(seg))
            drop.update(range(node.lineno - 1, node.end_lineno))
    rest = "\n".join(l for i, l in enumerate(lines) if i not in drop).strip("\n")
    return imports, rest


def main() -> int:
    cdir = sys.argv[1]
    c = next(x for x in COURSES + [RADAR] if x["dir"] == cdir)
    folders = sorted((QC / cdir).glob("w*-*"), key=lambda p: int(p.name[1:].split("-")[0]))
    root = WT / cdir / cdir
    # Start from fresh skeletons, so assembly can be re-run.
    # The module skeleton is the file as first committed (its core), whatever the course.
    added = subprocess.run(["git", "log", "--diff-filter=A", "--format=%h", "--", f"{c['module']}.py"],
                           cwd=root, capture_output=True, text=True, check=True).stdout.split()[-1]
    skeleton = subprocess.run(["git", "show", f"{added}:{cdir}/{c['module']}.py"],
                              cwd=root, capture_output=True, text=True, check=True).stdout
    (root / f"{c['module']}.py").write_text(skeleton)
    subprocess.run(["git", "checkout", "--", "theory_examples.py"], cwd=root, check=True)

    # Harness and clash check against the bare core (build() does the substitution).
    _, _, harness, problems = build(cdir, folders)

    # Module: core + fragments in chapter order, imports hoisted to one block after the core's.
    module = (root / f"{c['module']}.py").read_text()
    core_imports = {l for l in module.splitlines() if l.startswith(("import ", "from "))}
    extra_imports, blocks = [], []
    frags = sorted((f for d in folders for f in d.glob("ch[0-9][0-9]_module.py")), key=lambda p: p.name)
    for frag in frags:
        n = int(frag.name[2:4])
        imps, rest = hoist_imports(frag.read_text())
        for imp in imps:
            if imp not in core_imports and imp not in extra_imports:
                extra_imports.append(imp)
        title = c["chapters"][n - 1][0]
        blocks.append(f"# {'=' * 76}\n#  Chapter {n} — {title}\n# {'=' * 76}\n\n{rest}\n")
    module = module.replace("from scipy import linalg\n",
                            "from scipy import linalg\n" + "".join(i + "\n" for i in extra_imports), 1)
    module = module.replace("# <!-- CHAPTER BLOCKS -->\n", "\n\n".join(blocks))
    (root / f"{c['module']}.py").write_text(module)

    (root / "theory_examples.py").write_text(harness)
    names = {}
    for frag in frags:
        for node in ast.parse(frag.read_text()).body:
            if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
                if node.name in names:
                    problems.append(f"'{node.name}' defined in {names[node.name]} and {frag.name}")
                names[node.name] = frag.name

    # THEORY.md
    chapters = sorted((f for d in folders for f in d.glob("ch[0-9][0-9].md")), key=lambda p: p.name)
    body = "\n\n".join(f.read_text().strip() for f in chapters)
    reading, seen = [], set()
    for d in folders:
        rf = d / "reading.md"
        if rf.exists():
            for line in rf.read_text().splitlines():
                if line.startswith("- "):
                    key = re.sub(r"\W+", "", line.lower())
                    if key not in seen:
                        seen.add(key)
                        reading.append(line)

    def sort_key(entry: str) -> str:  # by first author's surname
        m = re.match(r"- (?:[A-Z]\.[\s-]?)*\s*([^,]+)", entry)
        return (m.group(1) if m else entry).lower()

    reading.sort(key=sort_key)
    run = subprocess.run([PY, "-B", "theory_examples.py"], cwd=root, capture_output=True, text=True, timeout=900)
    tail = "\n".join(run.stdout.rstrip().splitlines()[-3:])
    pre = PREAMBLE.format(module=c["module"], why=WHY[cdir], reader=c["reader"][0].lower() + c["reader"][1:],
                          tail=tail, thread=c["thread"])
    import textwrap
    paras = re.split(r"\n\n", pre)
    in_fence = False
    out = []
    for para in paras:
        fences = para.count("```")
        if not in_fence and fences == 0:
            para = textwrap.fill(" ".join(para.split()), 76, break_on_hyphens=False)
        if fences % 2:
            in_fence = not in_fence
        out.append(para)
    pre = "\n\n".join(out)
    theory = theory_skeleton(c)
    theory = theory.replace("<!-- PREAMBLE: written at assembly -->", pre.strip())
    theory = theory.replace("<!-- CHAPTERS -->", body.rstrip().removesuffix("---").rstrip() + "\n\n---")
    theory = theory.replace("<!-- READING -->", "\n".join(reading))
    (root / "THEORY.md").write_text(theory)

    print(tail)
    if run.returncode:
        print("make theory FAILED:\n" + "\n".join(l for l in run.stdout.splitlines() if "[FAIL]" in l) + run.stderr[-2000:])
    for p in problems:
        print("PROBLEM:", p)
    env = {**__import__("os").environ, "PATH": str(Path(PY).parent) + ":" + __import__("os").environ["PATH"]}
    chk = subprocess.run([PY, str(WT / cdir / "site/theory_check.py"), cdir],
                         cwd=WT / cdir, capture_output=True, text=True, env=env)
    print(chk.stdout.strip())
    return run.returncode or (1 if problems else 0)


if __name__ == "__main__":
    sys.exit(main())
