# Brief: independent review of the new course <course-dir> (reviewer <A|B>)

<!-- Template. A: THEORY.md front to back (mathematics, claims, numbers). B: code, DOCUMENTATION.md and README.md against THEORY.md. -->

The new course `<REPO>/<course-dir>/` (<one-line description>) is written:
`THEORY.md`, `theory_examples.<ext>` (`make theory` asserts every quoted
number), the course code, `DOCUMENTATION.md` and `README.md`. All the
checks pass. Passing checks don't mean the text is right: **your job is to
find the mistakes the authors missed.** Another reviewer covers a
different part.

**Do NOT edit any repository file. Write findings only.**

## Your part
- **A:** read `THEORY.md` front to back, in full. Check the mathematics
  and derivations, the claims about <the domain, the language, the tools>,
  the citations, the callbacks between chapters, and every number against
  the quoted output or a quick independent computation.
- **B:** read the course code, `DOCUMENTATION.md` and `README.md` in full,
  against `THEORY.md`. Check for:
  - bugs in the code, unless THEORY.md says the bug is deliberate;
  - functions whose behaviour differs from what either text says;
  - numbers in DOCUMENTATION.md that the code doesn't produce;
  - chapter titles or lists that disagree;
  - make targets or run instructions that don't work.

## What counts, most important first
1. Wrong statements: mathematics, the language or tool's rules, physics or
   engineering facts, complexity and bounds.
2. Numbers that contradict the program's output, another chapter, or an
   independent computation.
3. Code that doesn't do what the text says, or is undefined behaviour,
   or leaks or races.
4. Cross-references that point at the wrong place, or callbacks claiming
   something a section doesn't say.
5. Citations you are confident are wrong. Flag uncertain ones as
   uncertain; don't guess.
6. Language: typos, broken Markdown, unclear sentences. Group these per
   file.

Not in scope: style preferences, restructuring, length.

**Verify before you report.** Redo the algebra, run a computation, or read
the referenced section, and say how you verified each finding. Unverified
findings get confidence `low`. Throwaway scripts go in YOUR folder
`<SCRATCH>/course-<name>/review-<LETTER>/`, which is also where you write
your notes.

## Notes file
Write `<SCRATCH>/course-<name>/review-<LETTER>/findings.md`. Append to it
after each chapter or file, so that nothing is lost if your context runs
long. Write one entry per finding:

```
### <LETTER>-<n>  [category] [severity: error | imprecise | typo] [confidence: high | medium | low]
File: THEORY.md, Chapter 4, Worked example (line ~312)
Text: "the exact quoted text, short"
Problem: what is wrong
Fix: the exact replacement text (or precise instruction)
Verified: how
```

## Report back (short)
The notes file path, the counts per category, and your five most serious
findings.
