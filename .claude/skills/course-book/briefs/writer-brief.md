# Brief: write one chapter of the <COURSE TITLE> textbook

<!-- Template. Fill in every <…>. The C++ Game Engine version is kept as the example text; replace its specifics (language, flags, platform, analogies, references, chapter list) for the new course. <SCRATCH> is the session scratchpad directory. -->

The repository /home/user/examples has a course, `cpp-game-engine/`: modern C++ through building a 2D game engine, 15 chapters. We are turning it into a college-level textbook of **300–400 pages**. Each chapter is one Markdown file of **9,500–10,500 words** as `site/book_check.py` counts them (about 22–25 printed pages), plus one self-checking C++ program that produces and asserts every number and output the chapter states.

Two sister books already exist and have been proofread: `c-programming/book/` (the closest model: read one chapter, e.g. `c-programming/book/05-pointers.md`, for format, depth, tone and the reference convention) and `computational-physics/book/`. You write ONE chapter of the C++ book (named in your task). Other agents write the other chapters in parallel.

## Read first, in full
1. `/home/user/examples/site/BOOKS.md`: the authoring guide. It defines the exact format: headings, numbering, Example/Exercise labels, output blocks, Further reading, and the "Explanations" style rule. Follow it exactly.
2. Your chapter in `cpp-game-engine/THEORY.md`. This is the **outline and the content to keep**: every rule (with its C++ standard reference), derivation, measurement and number in it must appear in your chapter, taught at a student's pace.
3. Your chapter in `cpp-game-engine/DOCUMENTATION.md`, and the code it describes in `cpp-game-engine/main.cpp`. The book teaches C++ through the course's own code; refer to its functions by name and quote short real excerpts.
4. The matching parts of `cpp-game-engine/theory_examples.cpp`, which show how the existing worked examples were computed and checked.
5. For callbacks: the chapters before yours, once they exist (see below). Until then, rely on the chapter list below and THEORY.md's earlier chapters.

## The reader and the depth
A second- or third-year university student in computer science or engineering who knows C (pointers, structs, manual memory: the sister C book is the prerequisite) and is learning modern C++ and how real-time systems such as game engines are built. Define every term at first use. Teach both how to write modern C++ and why the language and the engine work the way they do:
- the language rules (overload resolution, object lifetime, value categories, templates, the rule of zero/three/five), citing the standard by stable name, e.g. `C++20 [class.copy.ctor]`;
- what the compiler and hardware do (object and vtable layout under the Itanium ABI, inlining and devirtualization, caches and memory bandwidth, threads and the memory model);
- engine design: why each subsystem is shaped as it is, its invariants and trade-offs, and the mathematics and physics behind it (vectors and transforms, integrators, collision, sampling and timing).

Show complete small programs, and say what goes wrong and why.

**Be generous in the explanations**, as the author has asked: say each idea more than one way.
- Use *analogies*, for example RAII as a hotel key card that deactivates when you check out, a vtable as a switchboard, or an ECS as a spreadsheet of columns.
- Use *comparisons*: C++ against C (the sister book) wherever that helps, virtual dispatch against `std::variant`, AoS against SoA, fixed against variable time steps. Small tables are welcome.
- Use *callbacks* to earlier chapters, linked to the exact section: `[§5.2](05-polymorphism.md#52-…)`. Section ids are the heading lowercased: punctuation dropped, the dots of the number dropped, spaces become `-`.

## Structure (the checker enforces it)
- `# Chapter N — Title`, using the exact title given in your task.
- An opening of 2–4 paragraphs: motivation, what the reader will be able to do, where it sits in the book.
- **3–4 sub chapters** `## N.k`, each with **2–3 sections** `### N.k.m`. Each section has **2–4 topics** `#### …`, and each topic has **at least one worked example** `**Example N.j** (title).`, numbered through the chapter.
- Every section ends with `#### Exercises`, containing **2–4** `**Exercise N.j.**` items numbered through the chapter. Mix programs to write, bugs to find, predictions of output, and conceptual questions. Each has an answer or hint in `<details><summary>Answer</summary> … </details>`.
- End with `## Further reading`: 5–10 canonical references in the form `Initials Surname, *Title*, Publisher/Journal, Year.` For example Stroustrup's *The C++ Programming Language* (4th ed., 2013), Meyers' *Effective Modern C++* (2014), the C++20 standard (ISO/IEC 14882:2020), Gregory's *Game Engine Architecture*, Ericson's *Real-Time Collision Detection* (2005), Nystrom's *Game Programming Patterns* (2014), Drepper 2007. Include only works you are certain exist, with correct details. Never invent a reference.

## Worked examples and the example program
- Write `cpp-game-engine/book/examples/chNN.cpp` (NN = two digits). Include `book_check.h`, which is already there; it works in C++. You may reuse the course's code: `#define main course_main`, `#include "../../main.cpp"`, `#undef main`. This compiles cleanly.
- For each Example, call `example("N.j", "title")`, print the output the example quotes (with `std::printf` or `std::cout`), and `CHECK`/`CHECK_CLOSE` every number and result it states against an independent value: a hand computation, a second method, a known constant, or `sizeof`/`alignof`/`std::numeric_limits`.
- In the chapter, paste the program's output for that example into a ```` ```text ```` block, verbatim, starting with its `--- Example N.j: title` line. Only program output goes in `text` fences; code goes in ```` ```cpp ```` fences.
- **The build:** `-std=c++20 -Wall -Wextra -pedantic -O1 -g -pthread` with AddressSanitizer and UBSan (`-fno-sanitize-recover=undefined`). Never execute undefined behaviour (dangling references or pointers, e.g. into a vector after reallocation or to a destroyed object; data races; out-of-range access; signed overflow): show it in excerpts that are not run, or demonstrate the defined alternative. Note that a moved-from standard-library object is *valid but unspecified*, so using it is not UB; be precise about this. Data races are a ThreadSanitizer matter, which can't be combined with ASan: describe TSan in prose if your chapter needs it. Free everything (LeakSanitizer runs).
- **Determinism:** seed every RNG and print no timings, addresses or thread IDs. For performance claims (cache effects, SoA vs AoS, devirtualization, the job system's speedup), print and assert only orderings or loose ratios, or counts that don't depend on timing. Describe measured timings in prose as one run on the book's platform: x86-64 Linux, GCC 13.3, libstdc++, Itanium C++ ABI. Threaded examples must print results that don't depend on scheduling (e.g. sums, sorted outputs).
- **Exercise answers** that state numbers or outputs: check them in the program too, under a printed `--- Exercise answers` section that the chapter does not quote.
- The program must compile warning-free and run in under 30 s.

## Verify before you finish
From `/home/user/examples`:

    make -C cpp-game-engine book-check CH=N
    python3 site/build.py --out <SCRATCH>/cpp-chNN/site

1. The first must print `ok` for your chapter with 9,500–10,500 words and 0 failed checks.
2. The second must succeed; it fails on any broken link or `#anchor`. Use YOUR OWN `--out` directory as shown. Other chapters may not exist yet while you work, so link only to chapters whose files exist when you finish. If a callback target doesn't exist yet, phrase it without a link ("Chapter 7 returns to this"). Re-run the build at the end.

## Rules
- Create ONLY `cpp-game-engine/book/NN-<slug>.md` and `cpp-game-engine/book/examples/chNN.cpp`. Put every scratch file (test programs, drafts) in YOUR OWN folder `<SCRATCH>/cpp-chNN/`, never in the scratchpad's top level: other agents work there in parallel. Don't edit any other file. Don't commit or push.
- Everything must be correct C++ and correct about C++, the ABI and the engine. Where THEORY.md is wrong or imprecise, fix it in your chapter and say so in your report.
- **Reference convention** (as in the C book): every reference to this book is a Markdown link (`[§5.2](…)`, `[Chapter 5](…)`); Example/Exercise references are plain text. The C++ standard is cited in plain text by stable name with the version, `C++20 [expr.shift]`, never linked; the sister C book is cited in plain text as "the C book, §5.3".
- No AI or model names anywhere in files.

## The book's chapters (file names for cross-references)
- 00-introduction.md: Introduction
- 01-from-c-to-cpp.md: Chapter 1 — From C to C++
- 02-classes-raii.md: Chapter 2 — Classes and RAII
- 03-game-math.md: Chapter 3 — Game Math
- 04-templates-stl.md: Chapter 4 — Templates and the Standard Library
- 05-polymorphism.md: Chapter 5 — Polymorphism and Virtual Dispatch
- 06-move-semantics.md: Chapter 6 — Move Semantics and Smart Pointers
- 07-memory-performance.md: Chapter 7 — Memory and Performance
- 08-ecs.md: Chapter 8 — The Entity Component System
- 09-game-loop.md: Chapter 9 — The Game Loop and Timing
- 10-events-input.md: Chapter 10 — Events and Input
- 11-collision-physics.md: Chapter 11 — Collision and Physics
- 12-renderer.md: Chapter 12 — The Renderer Abstraction
- 13-pathfinding-ai.md: Chapter 13 — Pathfinding and AI
- 14-concurrency.md: Chapter 14 — Concurrency: A Job System
- 15-mini-game.md: Chapter 15 — The Mini Game

## Report back (short)
File names; word count; numbers of examples, exercises and checked outputs; the final book-check line; errors you found in THEORY.md or DOCUMENTATION.md; anything you couldn't verify.
