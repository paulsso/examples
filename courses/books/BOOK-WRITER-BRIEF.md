# Brief: write one chapter (or the Introduction) of a course book

Your task message names the course (`<course>`, module `<module>`) and
your chapter: N and its file name, or the Introduction. The course's
parameters are in `~/scratch/qc/books/<course>.md`: the chapter list with
file names, the reader, analogies and references. Read it first.

The repository is checked out at `~/Projects/examples-wt/books/`, on the
branch `book-quantum-mechanics`. It holds every course, including the four
quantum courses and radar-engineering. Each course has a `THEORY.md`
(a theory companion written for an expert), `DOCUMENTATION.md`, a shared
Python module `<module>.py`, 12 notebooks and `theory_examples.py`, which
checks every number THEORY.md quotes.

We are turning `<course>` into a college-level textbook of **300–400
pages**. Each chapter is one Markdown file of **11,500–12,500 words**, as
`site/book_check.py` counts them (about 25–28 printed pages). Each chapter
has one self-checking Python program that produces and checks every number
and output the chapter states. Other agents write the other chapters in
parallel. You write ONE.

Use the venv: `export PATH=~/.venvs/examples/bin:$PATH` (NumPy, SciPy,
matplotlib).

## Read first, in full
1. `site/BOOKS.md`: the authoring guide. It defines the exact format:
   headings, numbering, Example/Exercise labels, output blocks, Further
   reading, and the "Explanations" style rule. Follow it exactly.
2. Your chapter in `<course>/THEORY.md`. This is the **outline and the
   content to keep**: every result, derivation, number, exercise and
   "where it fails" point must appear in your chapter, taught at a
   student's pace.
3. Your chapter in `<course>/DOCUMENTATION.md`, the module functions it
   names in `<course>/<module>.py`, and the chapter's notebook in
   `<course>/notebooks/`. The book teaches through the course's own code:
   refer to the functions by name and quote short real excerpts.
4. A model chapter of a finished book, for format, depth and tone:
   `computational-physics/book/11-quantum-stationary.md`, or
   `computational-physics/book/03-ode-integrators.md`. Read one in full and
   skim its program `computational-physics/book/examples/ch11.c`. Our
   programs are in Python but follow the same pattern.
5. For callbacks: the chapters before yours in this book, once they exist,
   and the sister books named in the parameters file.

## The reader and the depth
The reader is given in the parameters file. Define every term at first
use. Teach both how to compute and why the physics or engineering works
the way it does: derivations step by step, intuition, what the numbers
mean, and what goes wrong and why.

**Be generous in the explanations**, as the author has asked: say each idea
more than one way.
- Use *analogies*. The parameters file suggests some; invent apt ones of
  your own.
- Use *comparisons*: this method against the previous one, classical
  against quantum, ideal against real. Small tables are welcome.
- Use *callbacks* to earlier chapters, linked to the exact section:
  `[§3.2](03-uncertainty.md#32-…)`. Section ids are the heading
  lowercased, with punctuation dropped, the dots of the number dropped,
  and spaces turned into `-`.

## Structure (the checker enforces it)
- `# Chapter N — Title`, with the exact title from the parameters file.
  The Introduction is `# Introduction` and has no numbered parts. Its
  format is described below.
- An opening of 2–4 paragraphs: the motivation, what the reader will be
  able to do, and where the chapter sits in the book.
- **3–4 sub chapters** `## N.k`, each with **2–3 sections** `### N.k.m`.
  - Each section has **2–4 topics** `#### …`.
  - Each topic has **at least one worked example**,
    `**Example N.j** (title).`, numbered through the chapter.
- Every section ends with `#### Exercises`, containing **2–4**
  `**Exercise N.j.**` items numbered through the chapter.
  - Mix derivations, computations to run (with the module), predictions,
    and conceptual questions.
  - Each has an answer or hint in
    `<details><summary>Answer</summary> … </details>`.
- End with `## Further reading`: 5–10 references in the form
  `Initials Surname, *Title*, Publisher/Journal, Year.` Include only works
  you are certain exist, with correct details. Never invent a reference.

## The example program
- Write `<course>/book/examples/chNN.py` (NN is two digits). Start it with:

      import math, sys
      import numpy as np
      from book_check import example, CHECK, CHECK_CLOSE, book_finish
      import <module>

  `book_check` puts the course directory on `sys.path`. End it with
  `sys.exit(book_finish(N))`.
- For each Example, call `example("N.j", "title")`, print the output the
  example quotes, and `CHECK` / `CHECK_CLOSE` every number and result it
  states against an **independent** value: a hand computation, a closed
  form, a second method, or a known constant. Never check a function
  against itself.
  - Prefer calling the course module's functions. Add helpers inside the
    program only where the module has none.
- In the chapter, paste the program's output for each example into a
  ```` ```text ```` block, verbatim, starting with its
  `--- Example N.j: title` line. Only program output goes in `text`
  fences. Code goes in ```` ```python ```` fences, and displayed equations
  in blocks indented four spaces.
- **Determinism:** seed every RNG (`np.random.default_rng(seed)`), print no
  timings, and print at most about 8 significant digits.
- **Exercise answers** that state numbers are checked in the program too,
  under a printed `--- Exercise answers` section that the chapter does not
  quote.
- The program runs in under about 30 s.
- Don't import matplotlib. Describe figures in words or as small tables
  (the book is text), and point to the chapter's notebook for plots.

## Verify before you finish
From `~/Projects/examples-wt/books`:

    export PATH=~/.venvs/examples/bin:$PATH
    make -C <course> book-check CH=N
    python3 site/build.py --out ~/scratch/qc/books/<course>/ch<NN>/site

1. The first must print `ok` for your chapter, with 11,500–12,500 words and
   0 failed checks.
2. The second must succeed; it fails on any broken link or `#anchor`. Use
   YOUR OWN `--out` directory, as shown. Other chapters may not exist yet,
   so link only to chapters whose files exist when you finish. If a
   callback target doesn't exist yet, phrase it without a link ("Chapter 7
   returns to this"). Re-run the build at the end.

## The Introduction (if it is your task)
- Write `<course>/book/00-introduction.md`: `# Introduction`, then `##`
  sections, about 6,000–8,000 words.
- Its parts:
  - what the subject is and why it matters;
  - how the book is organised: each chapter in a paragraph, with the
    result it builds to;
  - a dependency table of the chapters, and reading paths;
  - what the reader needs to know beforehand, and how the notebooks,
    `<module>.py` and the self-checking programs are used;
  - conventions: units, notation, the reference convention.
- It has no example program. Every figure it quotes must be one THEORY.md
  states. Link chapters as `[Chapter N](NN-slug.md)` only if the file
  exists when you finish; otherwise use plain "Chapter N".
- Verify with the site build only.

## Rules
- Create ONLY your chapter file and your program, or `00-introduction.md`.
  Put every scratch file in YOUR OWN folder,
  `~/scratch/qc/books/<course>/ch<NN>/` (or `intro/`).
- Don't edit any other file. Don't commit or push.
- Everything must be correct. Where THEORY.md, DOCUMENTATION.md or the
  module is wrong or imprecise, be right in your chapter, and report it
  (don't fix the course files).
- **Reference convention:**
  - Every reference to this book is a Markdown link (`[§5.2](…)`,
    `[Chapter 5](…)`).
  - Example and Exercise references are plain text.
  - Sister books are cited in plain text, as the parameters file says.
- No AI or model names anywhere in files.

## Report back (short)
- File names; word count; numbers of examples, exercises and checked
  outputs; the final book-check line.
- Errors you found in THEORY.md, DOCUMENTATION.md or the module.
- Anything you couldn't verify.
