# Brief: notebooks, DOCUMENTATION.md and README.md for a quantum course

Your task message names the course (`<course>`, module `<module>.py`).

The course lives in the worktree `~/Projects/examples-wt/<course>/<course>/`
(a git worktree of the repository `~/Projects/examples`). Its `THEORY.md`
is finished: 12 chapters with theory, worked examples, exercises and test
sketches. `theory_examples.py` checks every quoted number through the
shared module `<module>.py`, and `make theory` passes. It is a **notebook
course**: light on programming. Your job is the illustrative layer and the
two remaining texts.

Use the venv: `export PATH=~/.venvs/examples/bin:$PATH` (NumPy, SciPy,
matplotlib, Jupyter, nbformat).

## Read first
1. `~/Projects/examples/.claude/skills/new-course/SKILL.md`: "Notebook
   courses" and step 5 of the loop.
2. `~/scratch/qc/<course>/SPEC.md`: the course, its reader and its
   thread.
3. The course's `THEORY.md` (all of it) and `<module>.py` (every
   function's docstring).
4. Models of the texts: `~/Projects/examples/python-fluids/README.md` and
   `DOCUMENTATION.md`.

## 1. Twelve notebooks: `notebooks/chNN-<slug>.ipynb`
The slug is short, lowercase and hyphenated, e.g. `ch04-square-wells.ipynb`.
Generate them with a script in YOUR scratch folder
`~/scratch/qc/<course>/notebooks-work/` using `nbformat` (v4). Don't
hand-write the JSON. Each notebook:

- **Cell 1 (Markdown):**
  - `# Chapter N — <exact THEORY.md title>`;
  - one line linking the theory: `[THEORY.md, Chapter N](../THEORY.md#<anchor>)`
    (anchors in `~/scratch/qc/ANCHORS.md`);
  - one paragraph on what the reader will see and try.
- **Cell 2 (code):**
  `import sys, pathlib; sys.path.insert(0, str(pathlib.Path.cwd().parent))`,
  then `import numpy as np`, `import matplotlib.pyplot as plt`, and
  `import <module> as qm` (or an apt alias). Nothing else at the top.
- **Then 4–8 alternating Markdown and code cells.** They illustrate the
  chapter by *showing* what THEORY.md derives: plots (energy levels and
  wave functions, a packet spreading, T(E), Rabi oscillations, Bloch-sphere
  trajectories, a running coupling, …), parameter sweeps the reader can
  change, and a short "try this" at the end.
  - Use the module's functions. A notebook may compute plot data inline,
    but any number it *states* in Markdown must come from the module and
    be one THEORY.md already quotes (so that it is checked). Don't
    introduce new quoted numbers.
- Each notebook is seeded, deterministic, and runs in under about 20 s.
  Use `plt.show()` and no file output: `make run` saves the executed
  notebooks into `out/`.
- Kernel metadata: `{"kernelspec": {"name": "python3", "display_name":
  "Python 3", "language": "python"}, "language_info": {"name": "python"}}`.
- **Commit them without outputs.** Execute all twelve with `make run`;
  every one must finish without errors. Then check that the committed
  files have no outputs (`execution_count` null, `outputs` empty). Your
  generator writes them that way, and `make run` writes its executed
  copies only to `out/`.

## 2. DOCUMENTATION.md
- `# <Course title> — Documentation`.
- A quote line pointing to `THEORY.md`, and a short description of the
  course: its thread, how it uses notebooks plus one checked module, and
  how to run it (`make deps`, `make run`, `make theory`).
- `## Table of Contents`, then `## Chapter N — <exact THEORY.md title>`
  for N = 1…12.
- Under each chapter:
  - a paragraph on what the notebook shows, with a link
    `[notebooks/chNN-….ipynb](notebooks/chNN-….ipynb)`;
  - then `### \`function(args)\`` for every module function of that
    chapter: what it computes, its units, its arguments, and the numbers
    to expect (only ones THEORY.md quotes);
  - and a link to the theory chapter.
- A short final section "The shared core" documents the core helpers
  (`grid`, `fd_hamiltonian`, `eigenstates`, `evolve`, `partial_trace`,
  the constants, …).

## 3. README.md
- `# <Course title>`. Its first paragraph is the summary from SPEC.md:
  the site's catalogue shows it, so keep it to one paragraph.
- The thread through the course, in two or three sentences.
- `## Chapters`: a numbered list, `N. **<exact THEORY.md title>** — one
  line`, 12 items.
- Pointers to DOCUMENTATION.md, THEORY.md and `notebooks/`.
- `## Running`: the prerequisites (Python 3.10+, `make deps`) and the
  targets `run`, `theory`, `deps` and `clean`.
- `## Layout`: a table of the files.
- `## Sibling courses`: links to the other quantum courses
  (`../quantum-mechanics/`, …) and the related existing ones named in
  SPEC.md.

## Rules
- Edit only inside `~/Projects/examples-wt/<course>/<course>/`: the
  notebooks, `DOCUMENTATION.md` and `README.md`.
  - Don't change `THEORY.md`, `<module>.py` or `theory_examples.py`. If a
    module function is wrong or missing something the notebooks need,
    say so in your report and work around it in the notebook.
- Don't commit.
- No AI or model names in any file.

## Verify (from `~/Projects/examples-wt/<course>/`)
    export PATH=~/.venvs/examples/bin:$PATH
    make -C <course> run                              # all 12 notebooks execute
    python3 site/theory_check.py <course>             # must print ok (structure, agreement, outputs)
    python3 site/build.py --out ~/scratch/qc/<course>/site   # no broken links (the course is registered in site.toml)

## Report back (short)
The files you wrote, the `make run` and theory_check results, any module
problems you found, and anything you couldn't do.
