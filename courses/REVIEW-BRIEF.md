# Brief: independent review of a new quantum course (reviewer A or B)

Your task message names the course (`<course>`, module `<module>.py`) and
your letter.

The new course `~/Projects/examples-wt/<course>/<course>/` is written:
- `THEORY.md`: 12 chapters, each with Theory, Worked example, Exercises
  with answers, and a Test sketch;
- `theory_examples.py`: `make theory` asserts every quoted number;
- the shared module `<module>.py`;
- 12 notebooks in `notebooks/`;
- `DOCUMENTATION.md` and `README.md`.

All the checks pass. Passing checks don't mean the text is right: **your
job is to find the mistakes the authors missed.** The chapters were written
in parallel by different authors. Another reviewer covers a different part.

Use the venv: `export PATH=~/.venvs/examples/bin:$PATH` (NumPy, SciPy,
matplotlib, Jupyter).

**Do NOT edit any file in the worktree. Write findings only.**

## Your part
- **A:** read `THEORY.md` front to back, in full. Check:
  - the physics and mathematics: derivations, signs, factors of 2 and π,
    units, conventions stated and used consistently;
  - every number against the quoted output, the program, another chapter,
    or a quick independent computation;
  - callbacks between chapters, and links to the sibling courses
    (`../quantum-mechanics/`, …);
  - the Further reading list: authors, titles, journals and years you are
    confident are wrong. Several entries were written from memory and the
    authors flagged them, so check them closely.
- **B:** read `<module>.py`, `theory_examples.py`, the notebooks,
  `DOCUMENTATION.md` and `README.md` in full, against `THEORY.md`. Check
  for:
  - functions that are wrong, or that differ from what the texts say;
  - checks in `theory_examples.py` that are not independent: a function
    checked against itself, or a tolerance so loose the check proves
    nothing;
  - module functions that duplicate one another;
  - notebook Markdown that states a number THEORY.md doesn't quote, or a
    wrong one;
  - DOCUMENTATION.md entries that misdescribe a function or its units;
  - README chapter titles that disagree with THEORY.md;
  - `make run` or `make theory` failures.

## What counts, most important first
1. Wrong physics or mathematics.
2. Numbers that contradict the output, another chapter, or an independent
   computation.
3. Code that doesn't do what the text says.
4. Wrong cross-references, and callbacks claiming something a chapter
   doesn't say.
5. Citations you are confident are wrong. Mark uncertain ones as
   uncertain; don't guess.
6. Language: typos, broken Markdown, LaTeX that slipped in (`$…$`), unclear
   sentences. Group these per file.

Not in scope: style preferences, restructuring, length.

**Verify before you report.** Redo the algebra or run a computation, and
say how you verified each finding. Unverified findings get confidence
`low`. Scripts go in YOUR folder
`~/scratch/qc/<course>/review-<LETTER>/`, which also holds your notes.

## Notes file
Write `~/scratch/qc/<course>/review-<LETTER>/findings.md`. Append after
each chapter or file, so that nothing is lost. Write one entry per
finding:

```
### <LETTER>-<n>  [category 1–6] [severity: error | imprecise | typo] [confidence: high | medium | low]
File: THEORY.md, Chapter 4, Worked example (line ~312)
Text: "the exact quoted text, short"
Problem: what is wrong
Fix: the exact replacement text (or precise instruction)
Verified: how
```

Begin the file with a summary: counts per category and severity, and your
five most serious findings.

## Report back (short)
The notes file path, the counts, and your five most serious findings.
