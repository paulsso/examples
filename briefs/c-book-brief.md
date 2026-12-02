# Brief: write one chapter of the C Programming textbook

The repository /home/user/examples has a course, `c-programming/`: C from beginner to advanced, 12 chapters. We are turning it into a college-level textbook of **300–400 pages**. Each chapter is one Markdown file of **11,500–12,500 words** as `site/book_check.py` counts them (about 25–30 printed pages), plus one self-checking C program that produces and asserts every number and output the chapter states.

A sister book already exists and has been proofread: `computational-physics/book/`. Look at one of its chapters to see the finished format, depth and tone (e.g. `computational-physics/book/03-ode-integrators.md`). You write ONE chapter of the C book (named in your task). Other agents write the other chapters in parallel.

## Read first, in full
1. `/home/user/examples/site/BOOKS.md`: the authoring guide. It defines the exact format: headings, numbering, Example/Exercise labels, output blocks, Further reading, and the "Explanations" style rule. Follow it exactly.
2. Your chapter in `c-programming/THEORY.md`. This is the **outline and the content to keep**: every rule (with its C11 section number), derivation, measurement and number in it must appear in your chapter, taught at a student's pace.
3. Your chapter in `c-programming/DOCUMENTATION.md`, and the code it describes in `c-programming/main.c`. The book teaches C through the course's own code; refer to its functions by name and quote short real excerpts.
4. The matching parts of `c-programming/theory_examples.c`, which show how the existing worked examples were computed and checked.
5. For callbacks: the chapters before yours, once they exist (see below). Until then, rely on the chapter list below and THEORY.md's earlier chapters.

## The reader and the depth
A first- or second-year university student in computer science, physics or engineering who has programmed before (e.g. in Python) but is new to C, and who will go on to write systems or scientific code. Define every term at first use. Teach both how to write C and how C really behaves:
- the abstract machine and undefined behaviour (with C11 section numbers);
- what the compiler and the hardware actually do (memory layout, caches, calling conventions where relevant);
- how to write correct, safe code: bounds, ownership of memory, error handling, sanitizers.

Show complete small programs, and say what goes wrong and why.

**Be generous in the explanations**, as the author has asked: say each idea more than one way.
- Use *analogies*, for example a pointer as a street address, `malloc` as a hotel front desk, or the stack as a pile of plates.
- Use *comparisons*: C against Python where that helps the reader, an array against a linked list, `strcpy` against `snprintf`, iteration against recursion. Small tables are welcome.
- Use *callbacks* to earlier chapters, linked to the exact section: `[§5.2](05-pointers.md#52-…)`. Section ids are the heading lowercased: punctuation dropped, the dots of the number dropped, spaces become `-`.

## Structure (the checker enforces it)
- `# Chapter N — Title`, using the exact title given in your task.
- An opening of 2–4 paragraphs: motivation, what the reader will be able to do, where it sits in the book.
- **3–5 sub chapters** `## N.k`, each with **2–4 sections** `### N.k.m`. Each section has **2–4 topics** `#### …`, and each topic has **at least one worked example** `**Example N.j** (title).`, numbered through the chapter.
- Every section ends with `#### Exercises`, containing **3–5** `**Exercise N.j.**` items numbered through the chapter. Mix programs to write, bugs to find, predictions of output, and conceptual questions. Each has an answer or hint in `<details><summary>Answer</summary> … </details>`.
- End with `## Further reading`: 5–10 canonical references in the form `Initials Surname, *Title*, Publisher/Journal, Year.` For example Kernighan & Ritchie, the C11 standard (ISO/IEC 9899:2011), Seacord's *Effective C*, Goldberg 1991, Drepper 2007, Knuth's TAOCP. Include only works you are certain exist, with correct details. Never invent a reference.

## Worked examples and the example program
- Write `c-programming/book/examples/chNN.c` (NN = two digits). Include `book_check.h`, which is already there. You may reuse the course's code: `#define main course_main`, `#include "../../main.c"`, `#undef main`. This is how theory_examples.c works, and it compiles cleanly.
- For each Example, call `example("N.j", "title")`, print the output the example quotes, and `CHECK`/`CHECK_CLOSE` every number and result it states against an independent value: a hand computation, a second method, a known constant, or `sizeof`/`offsetof`/limits from the headers.
- In the chapter, paste the program's output for that example into a ```` ```text ```` block, verbatim, starting with its `--- Example N.j: title` line. Only program output goes in `text` fences; code goes in ```` ```c ```` fences.
- **Undefined behaviour.** Never execute undefined behaviour in the checked program. The build runs ASan and UBSan with `-fno-sanitize-recover`, so it aborts. Show UB in code excerpts that are *not* run, or demonstrate the defined alternative, or explain what a sanitizer reports. Describe any sanitizer output in prose rather than quoting it.
- **No leaks.** LeakSanitizer fails the run on any leak, so free everything.
- **Determinism.** Seed any RNG, print no timings or addresses, and keep output independent of the platform where you can. If a value is platform-specific (`sizeof(long)`, struct padding), say so in the text: the book's platform is x86-64 Linux, GCC, glibc, LP64.
- **Exercise answers** that state numbers or outputs: check them in the program too, under a printed `--- Exercise answers` section that the chapter does not quote.
- File I/O (Chapter 10): write only to files under the program's own temporary directory (e.g. `tmpfile()` or a path from `mkstemp`), and remove them.
- The program must compile warning-free and run in under 30 s.

## Verify before you finish
From `/home/user/examples`:

    make -C c-programming book-check CH=N
    python3 site/build.py --out /tmp/claude-0/-home-user-examples/2a3683c9-fe3b-5e96-a15d-1c49fc604855/scratchpad/site-cbook-NN

1. The first must print `ok` for your chapter with 11,500–12,500 words and 0 failed checks.
2. The second must succeed; it fails on any broken link or `#anchor`. Use YOUR OWN `--out` directory as shown. Other chapters may not exist yet while you work, so link only to chapters whose files exist when you finish. If a callback target doesn't exist yet, phrase it without a link ("Chapter 7 returns to this"). Re-run the build at the end.

## Rules
- Create ONLY `c-programming/book/NN-<slug>.md` and `c-programming/book/examples/chNN.c`. Don't edit any other file. Don't commit or push.
- Everything must be correct C and correct about C. Where THEORY.md is wrong or imprecise, fix it in your chapter and say so in your report.
- No AI or model names anywhere in files.

## The book's chapters (file names for cross-references)
- 00-introduction.md: Introduction
- 01-fundamentals.md: Chapter 1 — Fundamentals: Types, Operators and Control Flow
- 02-functions.md: Chapter 2 — Functions and Recursion
- 03-arrays-strings.md: Chapter 3 — Arrays and Strings
- 04-matrices.md: Chapter 4 — Matrices and Two-Dimensional Arrays
- 05-pointers.md: Chapter 5 — Pointers
- 06-structs-enums-unions.md: Chapter 6 — Structs, Enums and Unions
- 07-dynamic-memory.md: Chapter 7 — Dynamic Memory
- 08-data-structures.md: Chapter 8 — Data Structures
- 09-algorithms.md: Chapter 9 — Algorithms: Searching and Sorting
- 10-file-io.md: Chapter 10 — File I/O
- 11-bit-manipulation.md: Chapter 11 — Bit Manipulation
- 12-advanced-topics.md: Chapter 12 — Advanced Topics: Variadics, Macros, Generic Code and Interfaces

## Report back (short)
File names; word count; numbers of examples, exercises and checked outputs; the final book-check line; errors you found in THEORY.md; anything you couldn't verify.
