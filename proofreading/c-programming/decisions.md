# C book proofreading: decisions (after the three cross-reviews)

Sources: proof-c/A.md, B.md, C.md (findings) and review-A.md, review-B.md, review-C.md (verdicts).

## Verdicts
- **Every finding A-1…A-21, B-1…B-16 and C-1…C-15 is ACCEPTED.** Each has its finder plus at least one other reviewer. Nothing is rejected or withdrawn.
- Where a duplicate set exists, apply it once, using the amended or preferred fix below.

## Amended or chosen fixes
- **A-12 = C-1 (Ch 7, "the exact bound is 3n + 2"):** use **C-1's** wording. Drop "exact" and state the exact identity (total = 3n − 4 − Φₙ, so the total is at most 3n − 4 and in particular ≤ 3n + 2). Leave `ch07.c` and its quoted "≤ 3n + 2" output unchanged.
- **B-1 = C-8 (Ch 12, Exercise 12.32):** RK4's energy loss per unit time on the pendulum scales as h⁵ (ratio 31.7 per halving, measured by A, B and C). Halving h makes the crossover time about 8× and the step count about 16×. Check the new numbers in `ch12.c`'s unquoted exercise section.
- **A-3, A-4 (Ch 2, gcd_rec depth):** the maximum depth is one more when a < b, because the first call only swaps the arguments. That gives (F45, F46) 46 nested calls and (F92, F93) 93. State the bound for a ≥ b and note the swap step. Check both in `ch02.c`.
- **A-8 (Ch 3, is_palindrome):** the `if (j > 0)` guard is **required**. Without it, "a!" reads past the string (ASan heap-buffer-overflow). Correct the text and explain why.
- **A-1 (Ch 1, Exercise 1.20):** `p & *p` does not compile. Replace it with an example that compiles and still makes the exercise's point.
- **A-2 = A-10 (ISO title), amended by C:** use ONE form in every Further reading list that cites the standard (at least 01, 05, 07, 10):
  `ISO/IEC 9899:2011, *Information technology — Programming languages — C*, International Organization for Standardization, 2011.`
- **A-6 = B-8 (Seacord), amended by C:** use ONE form everywhere (all chapters that cite it, including 02, 04 and 07):
  `R. C. Seacord, *Effective C: An Introduction to Professional C Programming*, 2nd ed., No Starch Press, 2024.`
  Make every in-text mention say "Seacord (2024)".
- **B-2 (strtok), amended by C:** `strtok` returns pointers into the caller's string and keeps hidden static state; it does not return a static buffer. Fix this in BOTH places: B-2's location, and `05-pointers.md` around lines 566–570 (`strtok_r` listed among the fixes for static-buffer functions).
- **A-15 (binary-search history, Ch 9):** don't attribute "first correct version 1962" to Knuth alone. Write that Knuth (1998) traces the first published binary search to 1946, and the first versions correct for every n to Lehmer (1960) and Bottenbruch (1962), the latter the figure Bentley quotes. Keep it brief.
- **C-7 (bsearch):** the ordering requirement is C11 §7.22.5.1p3.
- **B-13 = C-12 = A-20 (Introduction's FFT figure 2.7×10⁻¹⁴):** replace it with what Chapter 11 actually checks ("below 10⁻¹³").
- **B-12 = C-11 = A-16:** the Introduction says 9 multiplications for 2⁶², matching Chapter 2.
- **B-15 = C-13 = A-17:** §8.2.1 has only 2 exercises. Fix the Introduction's wording ("at least two, usually three to five") rather than inventing an exercise.
- **C-15 (spelling):** use -ize throughout (organize, recognize, …), the book's dominant form. Don't change quoted program output or code.

## Book-wide reference convention (A-11 = B-14 = C-14, and A-7)
1. **Every reference to the book is a Markdown link** whose text is `§N.k`, `§N.k.m`, `Chapter N`, `Example N.j` or `Exercise N.j`, including references within the same chapter (`[§7.4.2](07-dynamic-memory.md#742-…)`). Bare book references such as "(§6.2)" and "Section N.k" are not allowed; convert them to links.
2. **Citations of the C standard are never links.** Write them as plain text with "C11", e.g. `C11 §6.5.5p6`, at least at the first citation in each paragraph. Later citations in the same paragraph may drop "C11" only when unambiguous.
3. So **an unlinked § always means C11, and a linked § always means the book.** The Introduction's conventions paragraph (around lines 133–137) is reworded to say exactly that.
4. Fix the specific wrong pointers too: "(footnote 95, §6.4.1)" in Ch 6; §6.4.3 → §6.4.2 for aliasing in Ch 10 (A-21 = B-5); realloc §7.22.3.5p3 (A-13 = B-7 = C-2); §1.5.2 → the right place, or drop the claim (A-5 = B-11); §2.2.1 → §2.2.3 for Fibonacci (B-10 = C-9); the `scanf` callback in Ch 5 (C-10); "seven" → "eight" functions in Ch 9 (C-6); Example 6.3 → Example 6.13 in the Introduction (A-18 = B-16).

## Who edits what (no two agents on the same file)
- **A:** 00-introduction.md, 01, 02, 03, 04 (and ch01–ch04.c)
- **B:** 05, 06, 07, 08 (and ch05–ch08.c)
- **C:** 09, 10, 11, 12 (and ch09–ch12.c)

A finding belongs to the file that contains the text being changed, whoever found it.

## Rules
- Make the smallest edit that fixes each problem. Keep headings, labels, numbering and every ```text block. A changed number in prose or an exercise answer must be printed and CHECKed in the program's unquoted section. If a quoted output must change, change the program and re-paste its real output.
- Section anchors: never rename a heading.

## Verify
    make -C c-programming book-check CH=N         # for each of your chapters: ok, 0 failed
    python3 site/build.py --out /tmp/claude-0/-home-user-examples/2a3683c9-fe3b-5e96-a15d-1c49fc604855/scratchpad/proof-c/site-fix-<LETTER>
Chapter word counts must stay within 11,000–12,700; the link conversions add a little.

Log every fix in proof-c/applied-<LETTER>.md (finding id → file and line → one line), plus "SKIPPED: reason" for anything you couldn't apply.
