# Brief: write chapters <A>–<B> of <course-dir>/THEORY.md

<!-- Template. Fill in every <…>. <REPO> is the repository root, <SCRATCH> the session scratchpad. -->

The repository <REPO> holds self-contained courses, one per directory. Each
has a `THEORY.md` ("theory companion") whose every quoted number is printed
and asserted by a self-checking program behind `make theory`. We are adding
a new course, `<course-dir>/` (<one-line description>), and writing its
`THEORY.md` **before** its code. Later the course code will be written to
this text, and the theory program will check it. Other agents write the
other chapters in parallel. You write **chapters <A>–<B>**.

## Read first, in full
1. The course spec: `<SCRATCH>/course-<name>/SPEC.md`. Your chapters'
   theory, worked examples, numbers and course functions are listed there.
   Also read the other chapters' entries for callbacks and forward
   references.
2. `<REPO>/.claude/skills/new-course/SKILL.md`, the section "The format of
   THEORY.md". Follow it exactly.
3. A model companion: `<REPO>/<model-course>/THEORY.md` (read two chapters
   in full) and its `theory_examples.<ext>` (how the checks are written).
4. The skeleton: `<REPO>/<course-dir>/THEORY.md` (preamble, Table of
   Contents) and `<REPO>/<course-dir>/theory_examples.<ext>` (the harness:
   `check`, `check_close`, the chapter headers and the empty
   `chapter_N()` functions).

## What to write
For each chapter N in <A>–<B>, two fragment files in YOUR folder
`<SCRATCH>/course-<name>/theory-<A>-<B>/`:
- `chNN.md`: the chapter, from `## Chapter N — <exact title from the
  spec>` to the `---` that ends it. It has `### Theory`,
  `### Worked example`, `### Exercises` (with `<details>` answers) and
  `### Test sketch`, about <W> words of prose.
- `chNN.<ext>`: the body of the harness's `chapter_N()`. It computes and
  prints every number the chapter quotes and `check`s each one against an
  independent value: a closed form, a second method, or a known constant.
  Below a printed `exercise answers` line, it also checks the numeric
  exercise answers. It uses only the harness's helpers and the language's
  standard library<, plus NumPy>.

The course code does not exist yet. Where the chapter discusses a course
function named in the spec (e.g. `<example_function>`), write a reference
implementation in your fragment under a name such as `ref_<function>`.
Call the function by its spec name in the prose. After the course code
lands, the coordinator will check the course's version against yours.

## Content
- The reader is an expert, as in the model companion. Be rigorous and
  quantitative: state the rule and its source (a standard's section, a
  paper), derive the result, and show the number.
- Each chapter needs a place where intuition or the naive code fails.
  This is the material the book will later expand.
- Paste the real output of your fragment into a ```` ```text ```` block,
  verbatim. Build and run it inside a copy of the harness in your folder.
  Output blocks only in `text` fences; anything else goes in another
  fence.
- Deterministic output only: seeded RNGs, and no addresses or thread IDs.
  Timings are printed with a *(one run)* note and never asserted, except
  as loose orderings.
- Links: `[§K](#chapter-k--…)` within THEORY.md (GitHub anchor rules:
  lowercase, punctuation dropped, spaces to `-`), and
  `../<sibling>/THEORY.md#…` for sibling courses. Check that every
  sibling anchor exists.
- Further reading: works you are certain exist, in the form `Initials
  Surname, *Title*, Publisher, Year.` Never invent a reference.
- No AI or model names in any file.

## Rules
- Write ONLY into `<SCRATCH>/course-<name>/theory-<A>-<B>/`. Don't edit
  the repository and don't commit; the coordinator assembles the
  fragments.
- If the spec is wrong or can't work (a number that isn't what it says,
  or a function that needs a different signature), do what is right and
  say so in your report.

## Report back (short)
Per chapter: file names, word count, number of checks (all passing), the
course functions the chapter uses with the signatures you assumed, spec
changes you made and why, and anything you couldn't verify.
