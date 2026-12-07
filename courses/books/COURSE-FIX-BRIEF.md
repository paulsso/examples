# Brief: fix a course's errors, and keep its book true

The user has approved fixing the errors that the book writers and
proofreaders found in the course files. Your task message names the course
(`<course>`, module `<module>.py`), the repository worktree (`<REPO>`), and
your scratch folder (`<SCRATCH>`).

The errors are listed in `~/scratch/qc/books/<course>/course-errors.md`.
The course's book PR description repeats them under "Errors found in the
course text". Read both, then read the book chapter that discusses each
error (`<course>/book/NN-*.md`); it usually states the correct version in
detail.

Use the venv: `export PATH=~/.venvs/examples/bin:$PATH`. Work only inside
`<REPO>/<course>/`, and put scratch files only in `<SCRATCH>`.

## 1. Fix the course
For each listed item:
- **A bug in `<module>.py`:** fix it with the smallest correct change.
  Update the docstring. Do NOT add unit tests (the user's standing
  instruction). Where a function silently accepts bad input (for example a
  too-small FFT length), raise a clear `ValueError`.
- **A wrong statement, sign, number or label in THEORY.md,
  DOCUMENTATION.md, a notebook or `theory_examples.py`:** correct it.
- **An imprecise statement:** make it precise with the smallest edit. Use
  the book's wording, which the proofreaders checked, as the reference.
- Keep THEORY.md's structure: headings, exercise numbering and worked
  examples. Every ```` ```text ```` block in THEORY.md must stay verbatim
  output of `theory_examples.py`. If a fix changes an output, re-run it and
  re-paste the output, and update every prose number that quotes it.
- **Notebooks** (`<course>/notebooks/*.ipynb`) are committed without
  outputs. Edit them with `nbformat`, keep them output-free, and make sure
  `make -C <course> run` still executes them all.
  - If the course has a generator (`<course>/notebooks-work/` or
    `~/scratch/qc/<course>/notebooks-work/`), check whether the committed
    notebooks are still generated from it. If they are, edit the generator
    too. Otherwise edit the notebooks directly.
- If an item turns out not to be an error, leave it and say why in your
  log.

## 2. Keep the book true (the course-book skill's code-fix rules)
The book was written against the OLD code and text. After your fix:
- **A chapter that demonstrates a bug by running the course's function**
  (for example "the course's `mode_propagator` grows for ε < 0"): copy the
  ORIGINAL function verbatim into that chapter's `book/examples/chNN.py`
  under a clear name (`first_version_<name>`). Point the example at it and
  keep the quoted output identical. In the prose, call it "the course's
  first version", and say that `<module>.py` now has the fix.
- **A chapter that says THEORY.md, DOCUMENTATION.md, a notebook or the
  module is wrong about something you fixed:** reword it ("an earlier
  version of the course's theory companion said …", or drop the remark).
  No sentence may claim a course file currently says something it no
  longer says.
- **A quoted excerpt of course code that changed:** update it to match the
  code exactly, or label it as the first version.
- **An example whose output legitimately changes:** update the program and
  re-paste the real output.
- Keep headings (anchors), Example and Exercise numbering, and labels.
- Word counts stay about where they are (11,500–12,500 for prose).
- Book references are Markdown links; Example and Exercise references are
  plain text.
- Find every affected place by grepping the whole book for each changed
  function name, each changed number, and "THEORY.md", "theory companion",
  "DOCUMENTATION", "notebook", "first version" and "bug". Read each hit.

## 3. Verify (all must pass)
From `<REPO>`:

    make -C <course> theory                      # all checks pass
    python3 site/theory_check.py <course>        # ok
    make -C <course> run                         # every notebook executes
    make -C <course> book-check                  # 12/12 chapters, 0 failed
    python3 site/build.py --out <SCRATCH>/site   # strict: no broken links

## Rules
- No AI or model names in any file.
- Don't commit; the coordinator commits.
- Don't edit anything outside `<REPO>/<course>/`.

## Log and report
Log every change in `<SCRATCH>/applied.md`: the item → the files and lines
→ what changed, plus `LEFT: reason` for items you didn't change.

Report back briefly:
- what you fixed in the code;
- what changed in THEORY.md, DOCUMENTATION.md and the notebooks;
- any outputs or numbers that changed;
- the book chapters you updated;
- the final verification lines.
