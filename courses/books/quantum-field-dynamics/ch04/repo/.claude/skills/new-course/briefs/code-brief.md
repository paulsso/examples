# Brief: write the course code, DOCUMENTATION.md and README.md of <course-dir>

<!-- Template. Fill in every <…>. One agent (or the coordinator) does this: the course code is one coherent program. -->

`<REPO>/<course-dir>/THEORY.md` is finished: <N> chapters, each with
theory, worked examples, exercises and a test sketch. `theory_examples.<ext>`
checks every number in it, using reference implementations (`ref_…`) of the
course functions the text names. Now write the course itself to match.

## Read first
1. `<SCRATCH>/course-<name>/SPEC.md`: the functions and the demo of
   each chapter.
2. `<REPO>/<course-dir>/THEORY.md` in full, and
   `theory_examples.<ext>`.
3. A model course: `<REPO>/<model-course>/` (its `main.<ext>`,
   `DOCUMENTATION.md`, `README.md` and `Makefile`).

## 1. The course code
- Write `<course-dir>/main.<ext>` (or the language's layout, e.g.
  `src/` for Rust). Put each chapter in its own clearly marked block,
  with its functions and one `demo_…()` that `make run` calls in chapter
  order.
- The demos print what the chapter shows. They may print timings, which
  vary by machine and are never asserted.
- Use the names and signatures that THEORY.md uses, exactly. If one has
  to change, change THEORY.md to match and list the change in your
  report.
- Build warning-free with the course flags: <flags>. C and C++ must also
  be clean under ASan+UBSan.
- Where THEORY.md says the course deliberately keeps a naive version (a
  bug, a slow loop) as the lesson, write it that way, with a comment
  naming the THEORY.md section that develops the fix. Nothing else is
  naive.

## 2. Check the code with the theory
In `theory_examples.<ext>`, replace each `ref_<f>` call with the course's
`<f>`. Keep the reference implementation, and add a check that the two
agree on the example's inputs.
- When they disagree, find out which one is wrong. If it's the course
  code, fix it. If it's THEORY.md, fix the text, and re-paste the
  output.
- `make -C <course-dir> theory` must pass and
  `python3 site/theory_check.py <course-dir>` must print `ok` (it starts
  checking DOCUMENTATION.md and README.md once they exist).

## 3. DOCUMENTATION.md
- The H1 is `# <Title> — Documentation`. Under it, a pointer to THEORY.md
  and a short description of the course and how to run it.
- Then a Table of Contents, then `## Chapter N — <title, identical to
  THEORY.md>` per chapter.
- Under each chapter, a `### \`function(args)\`` per function: what it
  does, the concepts, the numbers to expect, and pointers to production
  tools.
- Model: `<model-course>/DOCUMENTATION.md`.

## 4. README.md
- The H1 is the course title. The first paragraph is the summary; the
  site's catalogue shows it.
- Then the course's thread through the chapters, and `## Chapters`: a
  numbered list `N. **Title** — one line`, with the same N titles.
- Then pointers to DOCUMENTATION.md and THEORY.md, `## Running` (the
  prerequisites and every make target), and the output files, if any.
- End with `## Layout` (a table of the files) and the sibling courses.
- Model: `<model-course>/README.md`.

## Rules
- Edit only `<course-dir>/`. Don't commit.
- Every quoted output in THEORY.md stays verbatim `make theory` output.
- No AI or model names in any file.

## Verify
    make -C <course-dir> run
    make -C <course-dir> theory
    python3 site/theory_check.py <course-dir>
    python3 site/build.py --out <SCRATCH>/course-<name>/site   # after the coordinator adds it to site.toml

## Report back (short)
The files written; `make theory`'s scorecard line; every disagreement
between the course code and THEORY.md, with which side was wrong and the
fix; every name or signature changed in THEORY.md.
