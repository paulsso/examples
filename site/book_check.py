#!/usr/bin/env python3
"""Check a course book: structure, numbering, and that every quoted output is real.

    python3 site/book_check.py computational-physics            # all chapters
    python3 site/book_check.py computational-physics --chapter 3

For each chapter file <course>/book/NN-slug.md (NN = chapter number):

  structure   # Chapter N — Title                    (exactly one)
              ## N.k Title                           sub chapters, k = 1, 2, …
              ### N.k.m Title                        sections, m = 1, 2, … within N.k
              #### Topic title                       topics inside a section
              #### Exercises                         last heading of every section
              ## Further reading                     optional, last
  labels      **Example N.j**    j = 1, 2, … through the chapter; at least one per topic
              **Exercise N.j.**  j = 1, 2, … through the chapter; at least two per section
  outputs     every ```text block appears verbatim in the stdout of the chapter's
              example program (<course>/book/examples/build/chNN), which must exit 0

Exit status 0 only if every chapter passes. Word counts are reported against
the target (TARGET_WORDS) but do not fail the check.
"""

from __future__ import annotations

import argparse
import re
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
TARGET_WORDS = (11500, 12500)  # a 300–400 page book: ~12k words per chapter
_FENCE = re.compile(r"^```([^\n`]*)\n(.*?)^```\s*$", re.M | re.S)
_HEADING = re.compile(r"^(#{1,4}) (.+?)\s*$", re.M)


@dataclass
class Report:
    chapter: int
    path: Path
    errors: list[str] = field(default_factory=list)
    words: int = 0
    examples: int = 0
    exercises: int = 0
    outputs: int = 0

    @property
    def ok(self) -> bool:
        return not self.errors


def strip_fences(text: str) -> str:
    return _FENCE.sub(lambda m: "\n" * m.group(0).count("\n"), text)


def check_structure(text: str, n: int, r: Report) -> None:
    prose = strip_fences(text)
    heads = [(len(m.group(1)), m.group(2), prose[: m.start()].count("\n") + 1) for m in _HEADING.finditer(prose)]
    h1 = [h for h in heads if h[0] == 1]
    if len(h1) != 1 or not re.fullmatch(rf"Chapter {n} — .+", h1[0][1]):
        r.errors.append(f"needs exactly one '# Chapter {n} — Title' heading (found {[h[1] for h in h1]})")

    sub, sec, in_section, section_topics, section_has_ex, topic_examples = 0, 0, None, 0, False, None
    further = False

    def close_topic(line: int) -> None:
        nonlocal topic_examples
        if topic_examples is not None and topic_examples[1] == 0:
            r.errors.append(f"line {topic_examples[0]}: topic '{topic_examples[2]}' has no **Example {n}.j**")
        topic_examples = None

    def close_section(line: int) -> None:
        nonlocal in_section
        if in_section is not None:
            close_topic(line)
            if section_topics == 0:
                r.errors.append(f"section {in_section} has no #### topics")
            if not section_has_ex:
                r.errors.append(f"section {in_section} does not end with '#### Exercises'")
        in_section = None

    lines = prose.split("\n")
    head_at = {h[2]: h for h in heads}
    for i, line in enumerate(lines, start=1):
        if i in head_at:
            level, title, _ = head_at[i]
            if level == 2:
                close_section(i)
                if title == "Further reading":
                    further = True
                    continue
                if further:
                    r.errors.append(f"line {i}: '## {title}' after Further reading")
                sub += 1
                sec = 0
                if not re.fullmatch(rf"{n}\.{sub} \S.*", title):
                    r.errors.append(f"line {i}: expected '## {n}.{sub} Title', got '## {title}'")
            elif level == 3:
                close_section(i)
                sec += 1
                if not re.fullmatch(rf"{n}\.{sub}\.{sec} \S.*", title):
                    r.errors.append(f"line {i}: expected '### {n}.{sub}.{sec} Title', got '### {title}'")
                in_section, section_topics, section_has_ex = f"{n}.{sub}.{sec}", 0, False
            elif level == 4:
                if in_section is None:
                    r.errors.append(f"line {i}: '#### {title}' outside a ### section")
                    continue
                close_topic(i)
                if title == "Exercises":
                    section_has_ex = True
                    topic_examples = None
                elif section_has_ex:
                    r.errors.append(f"line {i}: topic '{title}' after the section's Exercises")
                else:
                    section_topics += 1
                    topic_examples = [i, 0, title]
            continue
        for _ in re.finditer(rf"\*\*Example {n}\.\d+\*\*", line):
            if topic_examples is not None:
                topic_examples[1] += 1
    close_section(len(lines))
    if sub == 0:
        r.errors.append(f"no '## {n}.k' sub chapters")

    # Sequential labels through the chapter.
    examples = [int(m) for m in re.findall(rf"\*\*Example {n}\.(\d+)\*\*", prose)]
    exercises = [int(m) for m in re.findall(rf"\*\*Exercise {n}\.(\d+)\.\*\*", prose)]
    for name, seq in (("Example", examples), ("Exercise", exercises)):
        if seq != list(range(1, len(seq) + 1)):
            r.errors.append(f"{name} numbers are not 1, 2, 3, … in order: {seq[:40]}")
    r.examples, r.exercises = len(examples), len(exercises)
    # Every section has at least two exercises.
    for m in re.finditer(r"^### (\S+) .*?(?=^### |^## |\Z)", prose, re.M | re.S):
        count = len(re.findall(rf"\*\*Exercise {n}\.\d+\.\*\*", m.group(0)))
        if count < 2:
            r.errors.append(f"section {m.group(1)} has {count} exercise(s); needs at least 2")
    stray = re.findall(r"\*\*(?:Example|Exercise) (\d+)\.", prose)
    if any(int(s) != n for s in stray):
        r.errors.append(f"Example/Exercise labels from another chapter: {sorted(set(stray))}")
    # Strip only real HTML tags (<details>, </summary>): a C comparison such as
    # "a <= b" in a code block must not swallow the text up to the next '>'.
    r.words = len(re.findall(r"\w+", re.sub(r"</?[A-Za-z][A-Za-z0-9]*(?:\s[^<>]*)?>", " ", text)))


def check_outputs(text: str, program: Path, r: Report) -> None:
    blocks = [m.group(2) for m in _FENCE.finditer(text) if m.group(1).strip() == "text"]
    r.outputs = len(blocks)
    if not program.exists():
        r.errors.append(f"example program {program.relative_to(REPO)} not built")
        return
    run = subprocess.run([str(program)], capture_output=True, text=True, timeout=600, cwd=program.parent)
    if run.returncode != 0:
        tail = (run.stdout + run.stderr).strip().splitlines()[-8:]
        r.errors.append(f"{program.name} exited {run.returncode}:\n      " + "\n      ".join(tail))
    norm = lambda s: "\n".join(l.rstrip() for l in s.strip("\n").splitlines())  # noqa: E731
    out = norm(run.stdout)
    for b in blocks:
        if norm(b) not in out:
            first = norm(b).splitlines()[0] if norm(b) else ""
            r.errors.append(f"```text block not in {program.name}'s output: starts {first[:70]!r}")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("course")
    ap.add_argument("--chapter", type=int)
    ap.add_argument("--structure-only", action="store_true", help="skip running the example programs")
    ap.add_argument("--target", metavar="LO-HI", help="per-chapter word target, e.g. 9500-10500 "
                    f"(default {TARGET_WORDS[0]}-{TARGET_WORDS[1]}, for a 12-chapter book)")
    args = ap.parse_args(argv)

    book = REPO / args.course / "book"
    files = sorted(p for p in book.glob("[0-9][0-9]-*.md") if int(p.name[:2]) > 0)
    if args.chapter:
        files = [p for p in files if int(p.name[:2]) == args.chapter]
    if not files:
        print(f"no chapter files in {book}", file=sys.stderr)
        return 2
    reports = []
    for path in files:
        n = int(path.name[:2])
        r = Report(n, path)
        text = path.read_text(encoding="utf-8")
        check_structure(text, n, r)
        if not args.structure_only:
            check_outputs(text, book / "examples" / "build" / f"ch{n:02d}", r)
        reports.append(r)
        lo, hi = (tuple(int(x) for x in args.target.split("-")) if args.target else TARGET_WORDS)
        note = "" if lo <= r.words <= hi else f"  (target {lo}–{hi})"
        status = "ok  " if r.ok else "FAIL"
        print(f"{status} {path.name:44} {r.words:6d} words{note}  {r.examples:3d} examples  "
              f"{r.exercises:3d} exercises  {r.outputs:3d} checked outputs")
        for e in r.errors:
            print(f"     - {e}")
    total = sum(r.words for r in reports)
    print(f"{sum(r.ok for r in reports)}/{len(reports)} chapters pass; {total} words")
    return 0 if all(r.ok for r in reports) else 1


if __name__ == "__main__":
    sys.exit(main())
