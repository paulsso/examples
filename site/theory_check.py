#!/usr/bin/env python3
"""Check a course's THEORY.md: structure, agreement with the course, and real outputs.

    python3 site/theory_check.py <course>            # structure + run `make theory`
    python3 site/theory_check.py <course> --no-run   # structure only

Written for new courses (the new-course skill); older courses predate some rules.

  structure   # <Course title> — Theory Companion                (exactly one h1)
              ## Chapter N — Title                               N = 1, 2, … with no gaps
                ### Theory, ### Worked example(s), ### Exercises, ### Test sketch
                                                                 in this order, in every chapter;
                                                                 Exercises has a <details> answer block
              ## Further reading                                 last h2, a non-empty list
  agreement   DOCUMENTATION.md has '## Chapter k — …' for k = 1…N, and no other numbers;
              README.md's '## Chapters' list has N numbered items
  outputs     `make -C <course> theory` exits 0, and every ```text block in
              THEORY.md appears verbatim (trailing spaces ignored) in its stdout

Exit status 0 only if every check passes.
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
_FENCE = re.compile(r"^```([^\n`]*)\n(.*?)^```\s*$", re.M | re.S)
_HEADING = re.compile(r"^(#{1,3}) (.+?)\s*$", re.M)
_CHAPTER = re.compile(r"Chapter (\d+) — \S.*")
PARTS = ("Theory", "Worked example", "Exercises", "Test sketch")


def strip_fences(text: str) -> str:
    return _FENCE.sub(lambda m: "\n" * m.group(0).count("\n"), text)


def headings(text: str) -> list[tuple[int, str, int]]:
    prose = strip_fences(text)
    return [(len(m.group(1)), m.group(2), prose[: m.start()].count("\n") + 1)
            for m in _HEADING.finditer(prose)]


def check_theory(text: str, errors: list[str]) -> int:
    heads = headings(text)
    h1 = [h for h in heads if h[0] == 1]
    if len(h1) != 1 or not h1[0][1].endswith("— Theory Companion"):
        errors.append(f"THEORY.md needs exactly one '# <Course title> — Theory Companion' (found {[h[1] for h in h1]})")

    h2 = [h for h in heads if h[0] == 2]
    chapters = [(int(m.group(1)), line) for _, t, line in h2 if (m := _CHAPTER.fullmatch(t))]
    numbers = [n for n, _ in chapters]
    if not numbers:
        errors.append("THEORY.md has no '## Chapter N — Title' headings")
        return 0
    if numbers != list(range(1, len(numbers) + 1)):
        errors.append(f"THEORY.md chapter numbers are not 1, 2, 3, … in order: {numbers}")
    if not h2 or h2[-1][1] != "Further reading":
        errors.append("THEORY.md's last '##' heading must be 'Further reading'")
    else:
        tail = text.splitlines()[h2[-1][2]:]
        if not any(line.startswith("- ") for line in tail):
            errors.append("THEORY.md's Further reading has no '- ' list entries")

    lines = text.splitlines()
    for i, (n, start) in enumerate(chapters):
        end = next((line for _, _, line in h2 if line > start), len(lines) + 1)
        parts = [(t, line) for lvl, t, line in heads if lvl == 3 and start < line < end]
        found, pos = [], 0
        for want in PARTS:
            hit = next((k for k in range(pos, len(parts)) if parts[k][0].startswith(want)), None)
            if hit is None:
                errors.append(f"Chapter {n} (line {start}): no '### {want}' after "
                              f"{'the chapter heading' if not found else '### ' + found[-1]}")
                continue
            found.append(want)
            pos = hit + 1
            if want == "Exercises":
                ex_start = parts[hit][1]
                ex_end = parts[hit + 1][1] if hit + 1 < len(parts) else end
                if "<details>" not in "\n".join(lines[ex_start:ex_end - 1]):
                    errors.append(f"Chapter {n}: Exercises (line {ex_start}) has no <details> answers")
    return len(numbers)


def check_agreement(course: Path, n: int, errors: list[str]) -> None:
    doc = course / "DOCUMENTATION.md"
    if not doc.exists():
        errors.append("DOCUMENTATION.md is missing")
    else:
        nums = [int(m.group(1)) for lvl, t, _ in headings(doc.read_text(encoding="utf-8"))
                if lvl == 2 and (m := _CHAPTER.fullmatch(t))]
        if nums != list(range(1, n + 1)):
            errors.append(f"DOCUMENTATION.md chapters {nums} do not match THEORY.md's 1…{n}")
    readme = course / "README.md"
    if not readme.exists():
        errors.append("README.md is missing")
    else:
        m = re.search(r"^## Chapters\s*\n(.*?)(?=^## |\Z)", readme.read_text(encoding="utf-8"), re.M | re.S)
        items = re.findall(r"^\d+\. ", m.group(1), re.M) if m else []
        if len(items) != n:
            errors.append(f"README.md's '## Chapters' list has {len(items)} numbered items, THEORY.md has {n} chapters")


def check_outputs(course: Path, text: str, errors: list[str]) -> int:
    blocks = [m.group(2) for m in _FENCE.finditer(text) if m.group(1).strip() == "text"]
    run = subprocess.run(["make", "--no-print-directory", "-C", str(course), "theory"],
                         capture_output=True, text=True, timeout=900)
    if run.returncode != 0:
        tail = (run.stdout + run.stderr).strip().splitlines()[-8:]
        errors.append(f"make theory exited {run.returncode}:\n      " + "\n      ".join(tail))
    norm = lambda s: "\n".join(l.rstrip() for l in s.strip("\n").splitlines())  # noqa: E731
    out = norm(run.stdout)
    for b in blocks:
        if norm(b) not in out:
            first = norm(b).splitlines()[0] if norm(b) else ""
            errors.append(f"```text block not in make theory's output: starts {first[:70]!r}")
    return len(blocks)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("course")
    ap.add_argument("--no-run", action="store_true", help="skip running make theory")
    args = ap.parse_args(argv)

    course = REPO / args.course
    theory = course / "THEORY.md"
    if not theory.exists():
        print(f"no {theory.relative_to(REPO)}", file=sys.stderr)
        return 2
    text = theory.read_text(encoding="utf-8")
    errors: list[str] = []
    n = check_theory(text, errors)
    check_agreement(course, n, errors)
    outputs = 0 if args.no_run else check_outputs(course, text, errors)
    words = len(re.findall(r"\w+", strip_fences(text)))
    status = "ok  " if not errors else "FAIL"
    checked = "not run" if args.no_run else f"{outputs} checked outputs"
    print(f"{status} {args.course}/THEORY.md  {n} chapters  {words} words of prose  {checked}")
    for e in errors:
        print(f"     - {e}")
    return 0 if not errors else 1


if __name__ == "__main__":
    sys.exit(main())
