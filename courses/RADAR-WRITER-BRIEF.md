# Brief: write chapters A–B of the radar-engineering THEORY.md

The course is `radar-engineering` (module `radar.py`); your task message names your chapters (A–B). Below, `<course>` means `radar-engineering` and `<module>` means `radar`.

The repository `~/Projects/examples` holds self-contained courses, one per
directory. Each has a `THEORY.md` ("theory companion") whose every quoted
number is printed and asserted by a self-checking program behind
`make theory`. A new course, `radar-engineering`, is being written. It is a
**notebook course**: one illustrative Jupyter notebook per chapter (written
later by someone else), a shared Python module the notebooks import, and
`theory_examples.py`, which checks every number through that module. Other
agents write the other chapters at the same time. You write **chapters A–B**.

## Read first
1. `~/scratch/qc/<course>/SPEC.md`: the course (reader, thread, siblings,
   course-specific rules) and your chapters' content and numbers. Skim the
   other chapters' entries too, for callbacks and forward references.
2. `~/Projects/examples/.claude/skills/new-course/SKILL.md`: the sections
   "The format of THEORY.md" and "Notebook courses". Follow them exactly.
3. Model companions, for tone and depth: read two chapters each of
   `~/Projects/examples/python-fluids/THEORY.md` and
   `~/Projects/examples/computational-physics/THEORY.md`, and skim
   `python-fluids/theory_examples.py`. For this course also read one
   chapter of `~/Projects/examples/python-audio/THEORY.md` (the closest
   sibling: FFT, windows, filters), and one chapter of
   `~/Projects/examples-wt/radar-engineering/quantum-field-theory/THEORY.md` (the newest
   notebook course, to see the format after review).
4. The course skeleton in `~/Projects/examples-wt/<course>/<course>/`: the
   module `radar.py` (its shared core: constants `C_LIGHT`, `K_B`, `T0`,
   `R_EARTH`; `db10`, `db20`, `from_db10`, `from_db20`, `wavelength`,
   `thermal_noise_power`, `complex_noise`, `energy`, `fft_correlate`) and `theory_examples.py` (the harness: `check`,
   `check_close`, `exercise_answers()`, `course` = the module). Read both;
   don't edit them.
5. `~/scratch/qc/radar-engineering/ANCHORS.md`: the final anchors of this
   course's chapters, for links within THEORY.md.

## What to write
Write into YOUR folder `~/scratch/qc/<course>/w<A>-<B>/`, per chapter N:

- **`chNN.md`:** the chapter, from `## Chapter N — <exact title from the
  spec>` up to and including a closing `---` line. It has `### Theory`,
  `### Worked example` (or `### Worked examples`), `### Exercises` (a
  numbered list, then `<details><summary>Answers</summary>` with the
  answers) and `### Test sketch` (a short ```` ```python ```` block of
  the asserts CI would run).
  - Length: about 900–1,300 words, counting `\w+` outside code fences.
- **`chNN_module.py`:** the chapter's functions for the shared module.
  - Put the imports the block needs at its top. `np` and `linalg` are
    already imported by the core, but import anything else (e.g.
    `from scipy import special, integrate, optimize`).
  - Every function has a docstring that says its units. Vectorize where
    natural, so the notebooks can plot with them.
  - Use the core helpers instead of re-implementing them. Don't redefine a
    core name.
  - Name functions descriptively, e.g. `finite_well_energies`,
    `cfar_threshold_factor`, `lfm_chirp`. Other chapters' authors add their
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
  - Simulations (Monte Carlo P_fa/P_d, CFAR, tracking, SAR scenes) are
    seeded and sized to run in about a second; check simulated values
    against closed forms with tolerances justified by the sample size
    (say so in the text, e.g. "3 standard errors").
  - Deterministic only: seed every RNG with `np.random.default_rng(seed)`,
    and print no timings.
  - Each chapter's run takes under about 3 s.
- **Units.** SI and dB. State the dB convention where it matters (10 log₁₀
  power, 20 log₁₀ amplitude; dBsm, dBm, dBi). Use the core's constants and
  helpers. Reference temperature T₀ = 290 K.
- **Math** is Unicode in backticks (`E_n = −13.606 eV/n²`, `ψ(x, t)`,
  `⟨x²⟩`). Displayed equations are blocks indented four spaces, not
  fenced. Don't use LaTeX `$…$`.
- **Links:**
  - within this file, `[Chapter K](#<anchor>)`;
  - to existing courses (computational-physics, python-audio, …),
    `../<dir>/THEORY.md#<anchor>`. Open the file and check that the
    anchor exists. GitHub slug rules: lowercase, punctuation dropped
    except `-` and `_`, spaces become `-`; an em dash with spaces
    around it gives `--`.
  - Cite literature by author and year in the text, e.g.
    "Albersheim (1981)". Standard texts: Skolnik, *Introduction to Radar
    Systems* and *Radar Handbook*; Richards, *Fundamentals of Radar Signal
    Processing*; Levanon and Mozeson, *Radar Signals*; Mahafza; Cumming
    and Wong for SAR; Bar-Shalom for tracking. Cite only what you are
    certain of.
- **No AI or model names** in any file.
- **Don't edit the repository**, and don't commit. Write only in your
  folder; the coordinator assembles the fragments.

## Report back (short)
Per chapter: word count, number of checks (all passing), the module
functions you added (name and signature, one line each, for the notebook
author), any spec numbers you corrected and why, and anything you couldn't
verify.
