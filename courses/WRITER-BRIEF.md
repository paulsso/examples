# Brief: write chapters A–B of a quantum course's THEORY.md

Your task message names the course (`<course>`) and your chapters (A–B).

The repository `~/Projects/examples` holds self-contained courses, one per
directory. Each has a `THEORY.md` ("theory companion") whose every quoted
number is printed and asserted by a self-checking program behind
`make theory`. Four new physics courses are being written in parallel:
quantum-mechanics → advanced-quantum-mechanics → quantum-field-theory →
quantum-field-dynamics. They are **notebook courses**: light on
programming, with one illustrative Jupyter notebook per chapter (written
later by someone else), a shared Python module the notebooks import, and
`theory_examples.py`, which checks every number through that module. Other
agents write the other chapters of your course at the same time. You write
**chapters A–B of `<course>`**.

## Read first
1. `~/scratch/qc/<course>/SPEC.md`: the course (reader, thread, siblings,
   course-specific rules) and your chapters' content and numbers. Skim the
   other chapters' entries too, for callbacks and forward references.
2. `~/Projects/examples/.claude/skills/new-course/SKILL.md`: the sections
   "The format of THEORY.md" and "Notebook courses". Follow them exactly.
3. Model companions, for tone and depth: read two chapters each of
   `~/Projects/examples/python-fluids/THEORY.md` and
   `~/Projects/examples/computational-physics/THEORY.md`, and skim
   `python-fluids/theory_examples.py`.
4. The course skeleton in `~/Projects/examples-wt/<course>/<course>/`: the
   module `<module>.py` (its shared core: constants, `grid`,
   `fd_hamiltonian`, `eigenstates`, `evolve`, Pauli matrices,
   `partial_trace`, …) and `theory_examples.py` (the harness: `check`,
   `check_close`, `exercise_answers()`, `course` = the module). Read both;
   don't edit them.
5. `~/scratch/qc/ANCHORS.md`: the final anchors of every chapter of all
   four courses, for cross-course links.

## What to write
Write into YOUR folder `~/scratch/qc/<course>/w<A>-<B>/`, per chapter N:

- **`chNN.md`:** the chapter, from `## Chapter N — <exact title from the
  spec>` up to and including a closing `---` line. It has `### Theory`,
  `### Worked example` (or `### Worked examples`), `### Exercises` (a
  numbered list, then `<details><summary>Answers</summary>` with the
  answers) and `### Test sketch` (a short ```` ```python ```` block of
  the asserts CI would run).
  - Length: about 900–1,300 words, counting `\w+` outside code fences.
    advanced-quantum-mechanics chapters may run to 1,800, because of their
    worked solutions.
- **`chNN_module.py`:** the chapter's functions for the shared module.
  - Put the imports the block needs at its top. `np` and `linalg` are
    already imported by the core, but import anything else (e.g.
    `from scipy import special, integrate, optimize`).
  - Every function has a docstring that says its units. Vectorize where
    natural, so the notebooks can plot with them.
  - Use the core helpers instead of re-implementing them. Don't redefine a
    core name.
  - Name functions descriptively, e.g. `finite_well_energies`,
    `rabi_probability`, `klein_nishina`. Other chapters' authors add their
    own names, so avoid generic ones such as `solve` or `run`.
- **`chNN_examples.py`:** the complete `def chapter_N():` for the
  harness.
  - It calls the module as `course.<function>` and prints every number
    the chapter quotes.
  - It `check`s / `check_close`s each number against an **independent**
    value: a closed form, a second method, or a known constant. A
    module function is never checked against itself.
  - Then it calls `exercise_answers()` and checks every numeric exercise
    answer.
  - Private helpers go inside the function, or at top level named
    `_chNN_…`.
- **`reading.md`** (one per folder): the Further reading entries your
  chapters cite, one per line, as
  `- Initials Surname, *Title*, Publisher, Year.` or
  `- Initials Surname, "Article", *Journal* vol, pages (Year).`
  Include only works you are certain exist, with correct details. Never
  invent one.

Test by running all your chapters in the real harness and module:

    ~/.venvs/examples/bin/python ~/scratch/qc/run_fragment.py <course> ~/scratch/qc/<course>/w<A>-<B>

It must print `[PASS]` for every check and no `PROBLEM:` lines. Then paste
the output of each worked example into a ```` ```text ```` block in your
chapter, **verbatim**: the printed lines and the `[PASS]` lines exactly as
printed, excluding the `=== Chapter` header and the scorecard. Only program
output goes in `text` fences. Re-run after any edit, and re-paste.

## Content and rules
- **The reader** is the spec's reader. The text is a theory companion:
  rigorous and compact, deriving results and giving the number, in the
  register of the model companions. (A book will expand it later.)
  - Each chapter needs a "where intuition or the naive approach fails"
    point; the spec suggests one.
  - The worked example should usually be a computation the module does
    (a grid, a matrix, an integral) checked against a closed form.
- **Numbers.** Verify every number in the spec. If one is wrong, use the
  right value and report it.
  - Print with sensible precision: at most about 8 significant digits, so
    the output doesn't depend on the BLAS or the platform.
  - Deterministic only: seed every RNG with `np.random.default_rng(seed)`,
    and print no timings.
  - Each chapter's run takes under about 3 s.
- **Units.** Say which units each function and number uses: SI, atomic
  units, natural units ħ = c = 1, or ħ = m = 1 model units. Use the
  core's constants, which are CODATA 2022 through `scipy.constants`.
- **Math** is Unicode in backticks (`E_n = −13.606 eV/n²`, `ψ(x, t)`,
  `⟨x²⟩`). Displayed equations are blocks indented four spaces, not
  fenced. Don't use LaTeX `$…$`.
- **Links:**
  - within this file, `[Chapter K](#<anchor>)`;
  - to sibling quantum courses, `../<dir>/THEORY.md#<anchor>`, from
    ANCHORS.md;
  - to existing courses (computational-physics, python-audio, …),
    `../<dir>/THEORY.md#<anchor>`. Open the file and check that the
    anchor exists. GitHub slug rules: lowercase, punctuation dropped
    except `-` and `_`, spaces become `-`; an em dash with spaces
    around it gives `--`.
  - Cite literature by author and year in the text, e.g.
    "Bell (1964)".
- **No AI or model names** in any file.
- **Don't edit the repository**, and don't commit. Write only in your
  folder; the coordinator assembles the fragments.

## Report back (short)
Per chapter: word count, number of checks (all passing), the module
functions you added (name and signature, one line each, for the notebook
author), any spec numbers you corrected and why, and anything you couldn't
verify.
