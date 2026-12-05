# Brief: proofread a course textbook (independent review)

Your task message names the course (`<course>`, module `<module>`), your
letter (A, B or C) and your reading order.

The book is `~/Projects/examples-wt/books/<course>/book/`: an
`00-introduction.md` and chapters `01-…` to `12-…`, about 150,000 words.
Each chapter was written by a different author, in parallel.

Each chapter has a self-checking Python program, `book/examples/chNN.py`.
It imports the course module `<module>.py` and checks every number the
chapter states. `make -C <course> book-check` verifies the structure and
the quoted outputs. All of that passes, but passing checks don't mean the
text is right. **Your job is to find the mistakes the authors missed.** Two
other proofreaders are doing the same review independently; afterwards you
will compare notes.

The book's parameters, including the reader, are in
`~/scratch/qc/books/<course>.md`. Use the venv:
`export PATH=~/.venvs/examples/bin:$PATH`.

**In this phase, do NOT edit any book file or program.** Write findings
only.

## Read
- Read every book file in full, in the order your task gives.
- Also read `site/BOOKS.md` (format and conventions).
- Skim `<course>/THEORY.md`, `DOCUMENTATION.md` and `<module>.py` for
  context.

## What to look for, most important first
1. **Errors of physics, engineering or mathematics:**
   - wrong statements or derivations, and wrong signs, factors or units;
   - conventions stated one way and used another;
   - code excerpts that don't do what the text claims;
   - claims about the module that the code contradicts;
   - mathematical errors (limits, bounds, counts, asymptotics).
2. **Numbers:** a number in the prose that contradicts the chapter's quoted
   output, its program, another chapter, THEORY.md, or a quick independent
   computation. You may run the programs, and write throwaway scripts in
   YOUR scratch folder. Never edit `chNN.py`.
3. **Cross-references and callbacks:** a callback pointing at the wrong
   section, or claiming an earlier section said something it doesn't. The
   "Chapter N"/"§N.k" wording disagreeing with the link target. An analogy
   or comparison that is misleading or wrong.
4. **Consistency across chapters:** the same quantity, notation, convention
   or claim stated differently in two places, for example a sign
   convention, units, a symbol's meaning, or a constant's value.
5. **Citations:** author, title, venue or year you are confident is wrong.
   Mark uncertain ones as uncertain; don't guess.
6. **Language:** typos, grammar, broken sentences, garbled Markdown
   (unclosed backticks, broken tables, a stray `|`, a `|` inside backticks
   in a table cell), unclear sentences, words repeated by accident, LaTeX
   (`$…$`) that slipped in. Report these compactly, grouped per file.

Not in scope: stylistic preferences, restructuring, length. Don't report
something you merely would have written differently.

**Verify before you report.** For every category 1–5 finding, redo the
algebra, run a computation, or read the referenced section, and record how
you verified it. If you can't verify a finding, report it with confidence
`low`.

## Notes: write as you go
Write your findings to
`~/scratch/qc/books/<course>/proof/<YOUR LETTER>.md`. **Append after each
chapter**, so that nothing is lost if your context runs long.
- If the environment refuses to let you write that file, keep the findings
  and return them in full in your final report.
- Put scripts in `~/scratch/qc/books/<course>/proof/<LETTER>-work/`. Don't
  write anywhere else.

Write one entry per finding:

```
### <LETTER>-<n>  [category] [severity: error | imprecise | typo] [confidence: high | medium | low]
File: 05-harmonic-oscillator.md, §5.2.1 (line ~123)
Text: "the exact quoted text, short"
Problem: what is wrong
Fix: the exact replacement text (or precise instruction)
Verified: how
```

Number the entries A-1, A-2, … (or B-…, C-…). Language-only items can be
grouped into one entry per file, listing `"old" → "new"` pairs.

## Finish
When every file is read:
- Add a short summary at the top of your notes: counts per category and
  severity, and your 5 most serious findings.
- Report back briefly: the notes file path (or the full findings if you
  couldn't write it), the counts, and your top findings.

The next phase, comparing notes, comes as a follow-up message.

No commits. No edits to the repository. No AI or model names in any file.

## Reference convention (the book's rule; report violations)
- Every reference to this book is a Markdown link:
  `[§5.2](05-harmonic-oscillator.md#52-…)`, `[Chapter 5](…)`, or
  `[§5.2.1](#521-…)` within a chapter.
- Example and Exercise references are plain text.
- Sister books are cited in plain text, e.g. "the computational-physics
  book, §11.2".
- A bare unlinked "§N.k", or "Section N.k", that means this book is a
  finding.

## Things already known to check
See `~/scratch/qc/books/<course>/proof-known.md`, and check each item in
it. Also check that every chapter that restates a fact which a writer
corrected (listed in `~/scratch/qc/books/<course>/course-errors.md`) uses
the corrected version, and not THEORY.md's original.
