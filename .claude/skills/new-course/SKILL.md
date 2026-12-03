---
name: new-course
description: Add a new course to this repo, theory first. Write THEORY.md and its self-checking theory_examples program, then the course code, DOCUMENTATION.md and README, register the course with the site and the CI gate, review it, and open a PR. The result is in the shape the course-book skill later turns into a textbook. Use when asked to add, create, plan or outline a new course, or to write a THEORY.md for one.
---

# New courses, theory first

A course in this repo has four layers (see the root `README.md`):

| File | Role |
|---|---|
| `THEORY.md` | Why things behave as they do: derivations, worked examples with real output, exercises with answers, test sketches |
| `theory_examples.<ext>` | Prints and asserts every number `THEORY.md` quotes; `make theory` runs it and exits nonzero on any failure |
| `main.<ext>` (or the course's code tree) | The course itself: one runnable demo per chapter, `make run` |
| `DOCUMENTATION.md` | What the code does: every chapter and every function |
| `README.md` | What the course is, its chapter list, how to run it |

This skill writes `THEORY.md` **first**. It is the course's design. It fixes
the chapter list, the results each chapter derives, the numbers it shows
and the functions the course code will need. The code and documentation are
then built to it, and checked against it. Later, the `course-book` skill
expands the same `THEORY.md` into a 300–400 page book. Every choice made
here (the chapter list, the numbers, the code's bugs and fixes) carries
into that book, so get the chapter list right before writing.

Read this file in full, then `briefs/spec-template.md`. Use as models
`python-fluids/` (Python) or `kubernetes-web/`: their `THEORY.md` already
passes `site/theory_check.py --no-run`. Use `c-programming/` for C and C++
courses, and `rust-embedded/` for Rust.

## The format of THEORY.md

`site/theory_check.py <course>` enforces the structure:

````markdown
# <Course title> — Theory Companion

Opening: what DOCUMENTATION.md covers and what this companion adds; the
four parts of each chapter; how to run `make theory` and the tail of a
passing run; the platform the numbers come from; which numbers are
deterministic and which are one-run timings. Optionally, a table of the
interfaces or abstractions the examples share.

## Table of Contents
1. [Chapter title](#chapter-1--chapter-title)
…
N+1. [Further reading](#further-reading)

---

## Chapter 1 — Title

### Theory
Definitions, rules (with their source: a standard's section, a paper), and
derivations. Displayed equations are indented four spaces.

### Worked example
What was computed, the program's real output, and what it shows. The
lesson often lies in what the course's code gets wrong or leaves unsaid.

```text
<verbatim stdout of make theory>
```

### Exercises
1. … (3–5 items: derivations, predictions, programs to write)

<details><summary>Answers and hints</summary>

1. …
</details>

### Test sketch
```python
assert …   # how the chapter's key functions would be tested in CI
```

---

## Further reading
- Initials Surname, *Title*, Publisher, Year.
````

Rules:
- **Chapters** are numbered `## Chapter N — Title` (em dash) from 1, with no
  gaps. The same numbers and titles appear in `DOCUMENTATION.md` and in
  `README.md`'s `## Chapters` list (`1. **Title** — one line`). The checker
  compares the three.
- **Each chapter** has `### Theory`, `### Worked example` (or `examples`),
  `### Exercises` and `### Test sketch`, in that order. More `###` headings
  may go in between.
- **Text fences are program output only.** Every ```` ```text ```` block
  must appear verbatim in `make theory`'s stdout. Compiler diagnostics,
  shell sessions and pseudo-code go in other fences (```` ```console ````,
  ```` ```python ````, …), not `text`.
- **Every number is checked.** Every number the chapter states is printed
  and asserted by `theory_examples`: a measured error, a count, an
  eigenvalue, a speedup ratio. It is asserted against an independent value
  (a closed form, a second method, a known constant). Exercise answers that
  state numbers are checked too. Timings are printed but never asserted
  exactly, and the text marks them *(one run)*. Programs are deterministic:
  seeded RNGs, and no addresses or thread IDs in the output.
- **Depth.** Written for an expert reader, as the existing companions are,
  at about 7,000–11,000 words of prose. The book expands it for students
  later. Each chapter should give the book something to expand: a
  derivation, a quantitative result, and a place where intuition or the
  naive code fails.
- **Math** is Unicode in backticks (`ω₀ = √(k/m)`, `J_n(β)`). Displayed
  equations are indented blocks. See `site/README.md`, "Authoring
  conventions".
- **Links** go to files and anchors that exist; `make site` fails on any
  that don't. Cite literature by author and year in the text, and list it
  under Further reading. Include only works you are certain exist.
- **No AI or model names** anywhere in repository files, commits or PR text.

## Per-language conventions

| Language | Theory program | Reuse of course code | `make theory` | Model |
|---|---|---|---|---|
| C | `theory_examples.c` | `#define main course_main` / `#include "main.c"` / `#undef main` | build with `-std=c11 -Wall -Wextra -pedantic` plus `-fsanitize=address,undefined`, then run | `c-programming/Makefile` |
| C++ | `theory_examples.cpp` | the same, with `main.cpp` | an `-O2` run, plus a run under ASan+UBSan | `cpp-game-engine/Makefile` |
| Python | `theory_examples.py` | `import main as course` | `python3 -B theory_examples.py` | `python-fluids/` |
| Rust | `src/bin/theory_examples.rs` | the course's library crate | `cargo build --release --offline --bin theory_examples` then run (std only, no crates) | `rust-embedded/` |
| YAML / infra | `theory_examples.py` | parse the course's manifests offline (no cluster in the sandbox) | `python3 -B theory_examples.py` | `kubernetes-web/` |

Every theory program uses the same small harness: `check(label, ok)`,
`check_close(label, got, want, tol)`, a printed header per chapter, and a
final line `theory scorecard: P / T checks passed`. It exits 1 if any check
failed. Keep the run under about 30 seconds: the root `make theory` runs
every course. Python courses use the standard library, plus NumPy where
needed, listed in `requirements.txt`.

## Notebook courses (light on programming)

For a course whose code only illustrates the theory (physics or
mathematics, for example), replace `main.<ext>` with notebooks:

```
<course>/
  <module>.py                   the shared functions: the course code that gets checked
  notebooks/chNN-<slug>.ipynb   one notebook per chapter: explanation, plots, explorations
  theory_examples.py            imports <module>, checks every THEORY.md number
  requirements.txt              numpy, scipy, matplotlib (the notebooks also need jupyter)
```

- **The notebooks import `<module>`.** Anything a notebook computes that
  THEORY.md or DOCUMENTATION.md quotes lives in the module, so that
  `theory_examples.py` checks it. The notebooks add plots, parameter
  sweeps and exploration. `make theory` must not need Jupyter.
- **Commit notebooks without outputs** (`jupyter nbconvert
  --clear-output --inplace`), with `"kernelspec": {"name": "python3", …}`.
  Seed every RNG.
- **`make run`** executes every notebook into `out/`, which is
  gitignored:
  `jupyter nbconvert --to notebook --execute --output-dir out notebooks/*.ipynb`.
  Each notebook must run top to bottom without errors.
- **Each notebook starts with a Markdown cell:**
  `# Chapter N — <title>`, a link to the chapter in `../THEORY.md#…`, and
  what the reader will explore. The site renders notebooks as pages
  (`site/ssg/notebook.py`), and links in their Markdown cells are checked
  like any other.
- **DOCUMENTATION.md** keeps `## Chapter N — Title`. Under each chapter, it
  documents the module's functions (`### \`function(args)\``) and what the
  notebook does.
- **Step 4 of the loop** writes the module and the notebooks. Check the
  notebooks run with `make run` before committing.

## The loop

Work on a branch (`git switch -c course-<name>`). Put scratch files in
`<SCRATCH>/course-<name>/`, outside the repository. `<SCRATCH>` is the
session scratchpad, or `mktemp -d`.

1. **Spec, and the user's approval.** Fill in `briefs/spec-template.md` in
   scratch:
   - the course's subject, reader and language;
   - the site track;
   - sibling courses to cross-reference;
   - 10–15 chapters, each with its theory, its worked example and the
     numbers it will show, and the course functions it needs.
   - Show the user the chapter list with one line per chapter, and
     **wait for approval**. The chapter list is hard to change later: the
     site, the tests and any future book depend on it. 12 or 15 chapters
     suit the book's per-chapter word targets.
2. **Skeleton** (coordinator). Create `<course>/` with:
   - the `Makefile` (`run`, `theory`, `deps` if needed, `clean`), from the
     model course for the language;
   - the theory harness with one empty function per chapter;
   - a `THEORY.md` preamble, a Table of Contents and empty chapter
     headings.
   - In Python and other languages that need it, also a stub
     `main.<ext>` whose functions are named as in the spec, so the
     theory program can import it.
3. **THEORY.md** (writer agents, in parallel, in the background). Use
   `briefs/theory-writer-brief.md`, one agent per group of 3–4
   consecutive chapters.
   - Each agent writes fragment files in its own scratch folder:
     `chNN.md` and `chNN.<ext>`, the chapter's function for the harness.
     Agents sharing one file clashed in earlier sessions.
   - At this stage the chapter programs compute everything with their
     own reference implementations. The course code doesn't exist yet.
   - As each group reports, paste its fragments into `THEORY.md` and
     `theory_examples` in chapter order. Then run
     `python3 site/theory_check.py <course>`; it fails on the agreement
     checks until step 5 exists, so read past those. Spot-check the
     numbers. Commit.
4. **Course code** (one agent, or the coordinator).
   `briefs/code-brief.md` covers the code: `main.<ext>`, one demo per
   chapter, with the functions the spec names.
   - Then rewire `theory_examples` so that each chapter checks the
     **course's** functions against its independent reference values.
     This is the point of writing the theory first. A disagreement is a
     bug in one of them; find out which, and fix it.
   - Where a chapter teaches through a naive version (a bug, a slow
     loop), the course code may keep it deliberately. Then `THEORY.md`
     says so and shows the fix. Everything else is fixed.
   - Commit.
5. **DOCUMENTATION.md and README.md** (same agent or the coordinator, also
   in `briefs/code-brief.md`). `DOCUMENTATION.md` has
   `## Chapter N — Title` per chapter, then `### \`function(args)\``
   per function, as in `python-fluids/DOCUMENTATION.md`.
   - Rename a chapter title only in step 1. After that, keep the
     titles identical across the three files.
   - Re-paste every quoted output that changed when the code landed.
   - Commit.
6. **Register the course** (coordinator):
   - the root `Makefile`'s `COURSES`;
   - the root `README.md`'s course table, and its "Related courses"
     paragraph if siblings exist;
   - `site/site.toml`: the course's track, with `short` and `lang`;
   - `site/tests/test_ssg.py`, `test_chapter_counts`: the course and its
     chapter count;
   - `.claude/skills/course-book/STATUS.md`, "Courses without a book
     yet": the course, its chapter count and tooling;
   - the PDF page range quoted in the root `README.md` and
     `site/README.md` ("36–53 pages"), if the new course's PDF falls
     outside it.
7. **Independent review.** Start two fresh agents with
   `briefs/review-brief.md`. Give them the files, not your conclusions.
   - **A** reads `THEORY.md` front to back. It checks the mathematics,
     the claims and the numbers.
   - **B** reads the code, `DOCUMENTATION.md` and `README.md` against
     `THEORY.md`.
   - They write findings only, to scratch. Verify each finding yourself
     before applying it. Apply the fixes, then commit.
8. **Verify, PR.** Run the full list below. Push the branch, then open
   the PR with `gh api repos/<owner>/<repo>/pulls` (only `gh api` REST
   works in the cloud sandbox). Use these sections: summary, chapters,
   verification, issues found and fixed.
   - **Merge only with the user's explicit go-ahead for that PR.**

**Session limits.** Commit and push each verified step, so that a usage
limit or a context reset loses only the work in flight. Agents can be
resumed with SendMessage after a limit resets.

## Verification (from the repo root)

    python3 site/theory_check.py <course>          # structure, agreement, every text block real
    make -C <course> run
    make theory                                    # every course: the CI gate
    python3 site/build.py --out <SCRATCH>/site     # fails on any broken link or anchor
    python3 -m unittest discover -s site/tests
    python3 site/pdf.py <course> --out <SCRATCH>/pdf   # prints the page count

Render one or two PDF pages (`pdftoppm -f P -l P -r 80 -png`) to check
that the math glyphs print.

## After this skill

The course is ready for the `course-book` skill. Its `THEORY.md` is the
outline, and `DOCUMENTATION.md` and the code are the material. Tell the
user it is listed in that skill's `STATUS.md`.

## The user's standing preferences (shared with course-book)

- Every number is verified by a program.
- Be generous with cross-references to sibling courses where they help;
  the root README names the related ones.
- Commits end with the session's attribution trailers, and PR bodies with
  the generated-by line. No model names in commits, files or PRs.
- Merge only with an explicit go-ahead for that PR.
