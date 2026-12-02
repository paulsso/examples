# <COURSE> book proofreading: decisions (after the three cross-reviews)

<!-- Template: the real decisions file of the C++ book, kept as an example of the form. Replace the verdicts and fixes with the new book's. -->

Sources: proof-<course>/A.md, B.md, C.md (findings) and review-A.md, review-B.md, review-C.md (verdicts). Rule: a finding is accepted when its finder and at least one other reviewer accept it.

## Verdicts
- **Every finding A-1…A-16, B-1…B-47 (except the four "no findings" entries) and C-1…C-29 is ACCEPTED.** Each has its finder plus at least one other reviewer. Nothing is rejected outright.
- **Formatting-only bullets** (first bullet of B-14, B-20, B-25, B-32, B-39, first bullet of B-42): long source lines and one double blank line. C confirmed and A rejected them because nothing changes in the rendered book. Apply them only if trivial. They are optional and must not touch headings.
- **A-14 = C-28 (THEORY.md's reading list in the PDF bibliography):** done by the coordinator in site/ssg/book.py. Make no book edit.
- **Duplicates:** apply each set once, using the duplicate map in review-C.md. Use the amended or chosen fix below where one is given.

## Amended or chosen fixes
- **A-1 (Introduction, LeakSanitizer):** use C's wording: "fails the run if any allocation has leaked, that is, is no longer reachable at exit".
- **A-3 + C-29 (Ch 1, C11 `struct S {}`):**
  - Not "undefined": the C11 grammar requires at least one member, so the compiler must diagnose it. Cite "C11 §6.7.2.1p8"; both C11 references get the "C11".
  - Table cell: "not valid C11 (GCC extension: size 0)".
- **A-2 = B-41 = C-15 (Ch 1, "warning-free"):** fix the claim. Also fix Exercise 1.2, as B-41 points out.
- **A-6 = B-26 = C-22 (Ch 7, SoA rate):**
  - It is 39.8 GB/s everywhere: the table row and every repetition.
  - If ch07.cpp prints or CHECKs 39.9 in a quoted block, change the program and re-paste its real output.
  - Check the Introduction for the same figure (A's range).
- **A-9 (Ch 10):** `std::bind_front` is C++20 [func.bind.front]. [func.bind.partial] is the C++23 name.
- **A-15 = B-44 = C-12 (Introduction, dependency table):** apply the union of all three sets of row changes. This includes:
  - Ch 10 depends on Ch 9.
  - Ch 15 depends on Ch 7 and Ch 8.
  - Row 8's "used by" is "15, (10), (13), (14)".
  - Every row must agree with the chapter openings.
- **B-7, B-17, B-24 (aggregate, Ch 13/8/11):** use ONE definition, matching C++20 [dcl.init.aggr]p1. An aggregate is an array, or a class with:
  - no user-declared or inherited constructors;
  - no private or protected direct non-static data members;
  - no virtual functions;
  - no virtual, private or protected base classes.

  Public non-virtual bases are allowed since C++17. Each chapter may state as much of this as it needs, but nothing contradicting it.
- **B-22 (Ch 9):** "The change as a fraction of one token, `alpha = accumulator/Δ` in [0, 1), says how far …" (the coin analogy stays).
- **B-28 = C-24 (Ch 7, implicit-lifetime types):** use C-24's text, AND change the next sentence to "A type with a non-trivial destructor …".
- **B-29 (Hennessy & Patterson, 6th ed.):** use the copyright year 2019 (Morgan Kaufmann), as for Ericson 2005.
- **C-2 (Ch 8) and C-18 (Ch 4):** "(C++20 [unord.req]; the default 1.0 is in [unord.map.cnstr])".
- **C-14:** use C's fix; it is a typo-level change.
- **B-1 = C-10 (Ch 15, moved-from vector):** valid but unspecified. Any operation without preconditions is allowed (`size()`, `clear()`, assignment, destruction). Make it agree with Exercise 15.5 and the Introduction.
- **B-43 = C-11 (Introduction, Ch 14 roadmap):** say bandwidth is the likeliest explanation, as Ch 14 does, not a measured fact.
- **B-11 = C-7 (Ch 12, Exercise 12.1):** under the book's ASan build the run aborts with new-delete-type-mismatch first. Say so; LeakSanitizer would report the leak only without that check.
- **B-8 (Ch 13):** ASan does not catch the one-element dangling `top()` reference (the buffer is still allocated). It does with `-D_GLIBCXX_SANITIZE_VECTOR`, or under a debug-mode library. Say that.
- **B-35 (Ch 4, Exercise 4.6):** replace the wrong witness with B's (three `std::string`s). The exercise's conclusion (ambiguous) stays.
- **C-25 (Ch 10, Ch 11):** §5.4.1's `std::variant` closed set is shapes (`CircleV`/`SquareV`), not enemies.

## Reference convention
Every reference to this book is a Markdown link (`[§7.2](07-memory-performance.md#72-…)`, `[Chapter 9](09-game-loop.md)`). Example/Exercise references are plain text. The C++ standard is cited in plain text by stable name with "C++20". The C book is cited as "the C book, §N.k". Convert every bare reference the notes list, including the Introduction's reading-path lists (A-16, second bullet).

## Who edits what (no two agents on the same file)
- **A:** 00-introduction.md, 01–05 (and ch01–ch05.cpp)
- **B:** 06–10 (and ch06–ch10.cpp)
- **C:** 11–15 (and ch11–ch15.cpp)

A finding belongs to the file that contains the text being changed, whoever found it. Cross-chapter findings (e.g. C-25 touches Ch 10 and Ch 11) are split by file.

## Rules
- Make the smallest edit that fixes each problem.
- Keep headings, labels, numbering and every ```text block.
- A changed number in prose or in an exercise answer must be printed and CHECKed in the program's unquoted section. If a quoted output must change, change the program and re-paste its real output.
- Never rename a heading: other chapters link to the anchors.
- No AI or model names in files.
- Don't commit.

## Verify
    make -C cpp-game-engine book-check CH=N         # for each of your chapters: ok, 0 failed
    python3 site/build.py --out <SCRATCH>/proof-<course>/site-fix-<LETTER>
Chapter word counts must stay within 9,500–10,700.

Log every fix in proof-<course>/applied-<LETTER>.md (finding id → file and line → one line), plus "SKIPPED: reason" for anything you couldn't apply.
