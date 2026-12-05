# Where the course-book work stands

Last updated when this skill was added (December 2026).

## Finished books (merged to `main`)

| Course | Chapters | Words | A4 pages | Proofreading | PR |
|---|---|---|---|---|---|
| computational-physics | 12 + Introduction | 149,565 | 305 | 67 findings, 66 accepted | #16 |
| c-programming | 12 + Introduction | 150,386 | 370 | 52 findings, all accepted | #17 |
| cpp-game-engine | 15 + Introduction | 157,795 | 374 | 88 findings, all accepted (6 formatting nits optional) | #18, #19 |

PR #18 also fixed the PDF bibliography for every book:
- With book chapters, THEORY.md's reading list no longer feeds the bibliography.
- A work listed by two chapters becomes one entry when the first author,
  year and italic title agree.

## Since then

- **PR #19 (merged):** fixed the cpp-game-engine course-code bugs the book
  found (arena alignment, object pool checks, `EventBus::dispatch`
  re-entrancy and cycles, `draw_text` overflow, empty `Animation`, `Player`
  bounds, `ThreadPool` constructor, and in `theory_examples.cpp` the
  `Subscription` self-move, `slerp` and the FNV basis), without unit tests
  as asked. THEORY.md, DOCUMENTATION.md and the book were brought in line:
  where examples teach a bug, they run a `first_version::` copy of the
  original code.
- This skill was merged in PR #20. Nothing is open.
- **c-programming and computational-physics course code** were never
  reviewed for bugs the way cpp-game-engine's was. Their books document the
  issues their writers found. Fix course code only if the user asks.

## Courses without a book yet

The original request was to make a book "out of each of the courses". After
the pilot, the user named the next courses one at a time. **Ask the user
which course to do next before starting.**

| Course | THEORY.md chapters | Language / tooling | Notes |
|---|---|---|---|
| algorithms | 13 (Chapter 0 is a proof toolkit, then 1–12) | C, Makefile | Decide with the user whether Chapter 0 becomes the Introduction or Chapter 1 |
| analog-synthesis | 10 | Qucs-S circuits + Python (requirements.txt) | 10 chapters → about 15,000 words each, or accept fewer pages |
| c-cpp-patterns | 12 | C/C++, Makefile | closest to the existing C and C++ books |
| python-audio | 13 | Python (requirements.txt) | needs a Python `book_check` helper |
| python-fluids | 12 | Python (requirements.txt) | needs a Python `book_check` helper |
| rust-embedded | 15 | Rust (Cargo) | needs a Rust helper; chapter programs as examples/binaries |
| kubernetes-web | 12 | YAML/shell/Go (Makefile) | "example programs" must be checkable offline: no cluster in the sandbox |
| kubernetes-devsecops | 12 | YAML/shell (Makefile) | same offline constraint |
| quantum-mechanics | 12 | Python + Jupyter notebooks (requirements.txt) | notebook course: the module `qm.py` is the material, not a main program; examples can import it |
| advanced-quantum-mechanics | 12 | Python + Jupyter notebooks (requirements.txt) | notebook course: the module `aqm.py` is the material, not a main program; examples can import it |
| quantum-field-theory | 12 | Python + Jupyter notebooks (requirements.txt) | notebook course: the module `qft.py` is the material, not a main program; examples can import it |
| quantum-field-dynamics | 12 | Python + Jupyter notebooks (requirements.txt) | notebook course: the module `qfd.py` is the material, not a main program; examples can import it |
| radar-engineering | 12 | Python + Jupyter notebooks (requirements.txt) | notebook course: the module `radar.py` is the material; examples can import it |

Count the chapters again when you start, from THEORY.md's chapter headings;
the format varies between courses.

## Files and history

- `briefs/`: the generalized writer, proofreader, cross-review,
  decisions and code-fix briefs used for the three books. Fill in the
  `<…>` placeholders.
- Branch `book-work-notes` (never merged): `PLAN.md`, the exact
  per-course briefs, and the full proofreading notes. These are
  `proofreading/<course>/A.md`, `B.md`, `C.md`, the `review-*` and
  `applied-*` files and `decisions.md`.
  Read it with `git fetch origin book-work-notes && git show origin/book-work-notes:PLAN.md`.
- Latent issues found in course text, as examples of what writers catch:
  - wrong "exact" values in THEORY.md;
  - standard section names cited from the wrong standard edition;
  - claims that a listing compiles "warning-free" when it doesn't;
  - an alignment trick that is only correct up to 16 bytes.

  Ask writers to report such errors, and keep the course files unchanged
  unless the user asks for fixes.
