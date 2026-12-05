#!/usr/bin/env python3
"""Run a writer's chapter fragments inside the course's real harness and module.

    ~/.venvs/examples/bin/python ~/scratch/qc/run_fragment.py <course-dir> <fragment-folder>

The folder holds, per chapter N: chNN.md (the THEORY.md chapter),
chNN_examples.py (the full `def chapter_N():` function, plus any private
helpers it needs, named _chNN_…), and chNN_module.py (the chapter's block of
module functions). The script builds a temporary copy of the course with the
module = core + every chNN_module.py in the folder, and the harness with
those chapter functions, runs it, and prints its output. It also reports
top-level name clashes between the module fragments and the core.
"""
import ast
import re
import subprocess
import sys
import tempfile
from pathlib import Path

WT = Path.home() / "Projects/examples-wt"
PY = str(Path.home() / ".venvs/examples/bin/python")


def top_names(src: str) -> list[str]:
    names = []
    for node in ast.parse(src).body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            names.append(node.name)
        elif isinstance(node, ast.Assign):
            names += [t.id for t in node.targets if isinstance(t, ast.Name)]
    return names


def build(course: str, folders: list[Path]) -> tuple[str, str, str, list[str]]:
    """(module name, module source, harness source, problems) for the given fragment folders."""
    src = WT / course / course
    module_name = next(p.stem for p in src.glob("*.py") if p.name != "theory_examples.py")
    module = (src / f"{module_name}.py").read_text()
    harness = (src / "theory_examples.py").read_text()
    seen = {n: "core" for n in top_names(module)}
    problems = []
    frags = sorted((f for d in folders for f in d.glob("ch[0-9][0-9]_module.py")), key=lambda p: p.name)
    for frag in frags:
        text = frag.read_text()
        for n in top_names(text):
            if n in seen and not n.isupper():
                problems.append(f"{frag.name}: '{n}' already defined in {seen[n]}")
            seen[n] = frag.name
        module += f"\n\n# {'=' * 76}\n# {frag.name}\n# {'=' * 76}\n" + text
    exs = sorted((f for d in folders for f in d.glob("ch[0-9][0-9]_examples.py")), key=lambda p: p.name)
    for frag in exs:
        n = int(frag.name[2:4])
        text = frag.read_text().rstrip() + "\n"
        if not re.search(rf"^def chapter_{n}\(", text, re.M):
            problems.append(f"{frag.name}: no 'def chapter_{n}():'")
        stub = re.compile(rf"^def chapter_{n}\(\):\n    pass  # CHAPTER {n}\n", re.M)
        if not stub.search(harness):
            problems.append(f"harness has no stub for chapter {n}")
        harness = stub.sub(lambda _m: text, harness)
    return module_name, module, harness, problems


def main() -> int:
    course, folders = sys.argv[1], [Path(a) for a in sys.argv[2:]]
    module_name, module, harness, problems = build(course, folders)
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / f"{module_name}.py").write_text(module)
        (Path(tmp) / "theory_examples.py").write_text(harness)
        run = subprocess.run([PY, "-B", "theory_examples.py"], cwd=tmp, capture_output=True, text=True, timeout=600)
    print(run.stdout, end="")
    if run.stderr:
        print(run.stderr, end="", file=sys.stderr)
    for p in problems:
        print("PROBLEM:", p)
    return run.returncode or (1 if problems else 0)


if __name__ == "__main__":
    sys.exit(main())
