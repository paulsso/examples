# Brief: write one chapter of the Computational Physics textbook

The repository /home/user/examples has a course, `computational-physics/`: advanced computational physics in C, 12 chapters. We are turning it into a college-level textbook of about 300 pages. Each chapter is one Markdown file of **7,000–8,500 words** (about 22–25 printed pages), plus one self-checking C program that produces and asserts every number the chapter states.

You write ONE chapter (named in your task). Other agents write the other chapters in parallel.

## Read first, in full
1. `/home/user/examples/site/BOOKS.md`: the authoring guide. It defines the exact format: headings, numbering, Example/Exercise labels, output blocks, Further reading. Follow it exactly.
2. Your chapter in `computational-physics/THEORY.md`. This is the **outline and the content to keep**: every result, derivation and number in it must appear in your chapter, explained at college pace.
3. Your chapter in `computational-physics/DOCUMENTATION.md`, and the code it describes in `computational-physics/main.c`. The book teaches the physics and numerics the course's code implements; refer to the course's functions by name where useful.
4. The matching parts of `computational-physics/theory_examples.c`. It shows how the existing worked examples were computed and checked.

## The reader and the depth
A third- or fourth-year undergraduate in physics or engineering. They know calculus, linear algebra, ODEs, introductory classical and quantum mechanics, and some C. Define every term at first use. Derive results step by step, showing the intermediate algebra a student needs. Give physical intuition and say when a method fails. Draw connections to the other chapters, especially spectral views, eigenproblems, Hamiltonian structure and stability. The existing THEORY.md is written for an expert, so expand it; don't summarize it.

## Structure (the checker enforces it)
- `# Chapter N — Title`, using the exact title given in your task.
- An opening of 2–4 paragraphs: motivation, what the reader will be able to do, where it sits in the book.
- **3–5 sub chapters** `## N.k`, each with **2–4 sections** `### N.k.m`. Each section has **2–4 topics** `#### …`, and each topic has **at least one worked example** `**Example N.j** (title).`, numbered through the chapter.
- Every section ends with `#### Exercises`: **at least 2, ideally 3–5** `**Exercise N.j.**` items, numbered through the chapter. Mix derivations, numerical experiments to run and conceptual questions. Each has an answer or hint in `<details><summary>Answer</summary> … </details>`.
- End with `## Further reading`: 5–12 canonical references (books and papers) in the form `Initials Surname, *Title*, Publisher/Journal, Year.` Include only works you are certain exist, with correct authors and years. Never invent a reference. Mention authors with their year in the text where you use their result, e.g. "Feigenbaum (1978)".

## Worked examples and the example program
- Write `computational-physics/book/examples/chNN.c` (NN = two digits). Include `book_check.h`, which is already there. For each Example, call `example("N.j", "title")`, print the numbers the example quotes, and `CHECK`/`CHECK_CLOSE` every one of them against an independent value: an analytic result, a second method, a conservation law, or a known constant. End with `return book_finish(N);`.
- In the chapter, paste the program's output for that example into a ```` ```text ```` block, verbatim. Start the block with the `--- Example N.j: title` line, then the printed lines. Only program output goes in `text` fences. Code excerpts go in ```` ```c ```` fences; they should be real excerpts of chNN.c or main.c, short and focused.
- Purely analytic examples (a derivation worked by hand) still need their final numbers checked in the program whenever a number appears.
- Exercise answers that state numbers: check those numbers in the program too, under a clearly labelled section of output (e.g. print `--- Exercise answers`), but don't quote that output in the chapter.
- The program must be deterministic: seed any RNG, and print no timings. It must compile warning-free with the course flags (`-std=c11 -Wall -Wextra -pedantic -O2 -lm`) and run in under 30 s. It may reuse the course's code: `#define main course_main`, `#include "../../main.c"`, `#undef main`; check that this compiles cleanly. Otherwise, write small self-contained functions. Prefer clear, reusable abstractions where several examples share them, e.g. a function-pointer integrator interface.

## Verify before you finish
From `/home/user/examples/computational-physics`:

    make book-check CH=N

It must print `ok` for your chapter with 0 failed checks. Iterate until it does. Also confirm the word count is 7,000–8,500.

## Rules
- Create ONLY `computational-physics/book/NN-<slug>.md` and `computational-physics/book/examples/chNN.c`. Don't edit any other file and don't touch other chapters. Don't git commit or push.
- Physics and mathematics must be correct. If THEORY.md contains an error, correct it in your chapter and mention it in your report.
- Mathematics: Unicode math in backticks for inline formulas, and displayed equations as 4-space-indented blocks, as in THEORY.md. See BOOKS.md "Style".
- Cross-references to other chapters are file-level Markdown links only (no anchors), using the file names in the chapter list below.
- No AI or model names anywhere in files.

## The book's chapters (file names for cross-references)
- 00-introduction.md: Introduction
- 01-floating-point.md: Chapter 1 — Floating Point and Finite Differences
- 02-linear-algebra.md: Chapter 2 — Linear Algebra: Ax = b and Eigenvalues
- 03-ode-integrators.md: Chapter 3 — ODE Integrators: Order, Symplecticity, Shadow Hamiltonians
- 04-normal-modes.md: Chapter 4 — Normal Modes and the Dispersion Relation
- 05-pendulum.md: Chapter 5 — The Nonlinear Pendulum
- 06-coupled-systems.md: Chapter 6 — Coupled Nonlinear Systems
- 07-logistic-map.md: Chapter 7 — The Logistic Map: Feigenbaum and Lyapunov
- 08-lorenz.md: Chapter 8 — The Lorenz System and the Lyapunov Spectrum
- 09-information-theory.md: Chapter 9 — Information Theory: Shannon, KL, Free Energy
- 10-ising.md: Chapter 10 — The 2D Ising Model
- 11-quantum-stationary.md: Chapter 11 — Quantum Stationary States
- 12-quantum-dynamics.md: Chapter 12 — Quantum Dynamics: Unitarity and Transmission

## Report back (short)
File names; word count; numbers of examples, exercises and checked outputs; the final `make book-check CH=N` line; any errors you found in THEORY.md; anything you couldn't verify.
