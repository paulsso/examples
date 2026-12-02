# Applied by C (files: 09, 10, 11, 12, examples/ch09–ch12.c)

## Findings
- C-6 → 09-algorithms.md l.7: "seven small functions" changed to "eight".
- A-15 → 09 l.251–253: binary-search history now reads "Knuth (1998) traces the first published binary search to 1946, and the first versions correct for every n to Lehmer (1960) and Bottenbruch (1962), the latter the date Bentley (2000) quotes."
- C-7 → 09 l.459: "(§7.22.5.1p2)" changed to "(C11 §7.22.5.1p3)".
- C-9 = B-10 → 09 l.1072–1075: §2.2.1 is now credited with "factorials and Euclid's algorithm", and Fibonacci is linked to [§2.2.3](02-functions.md#223-exponential-recursion-and-memoization).
- A-21 = B-5 → 10-file-io.md §10.4.2 (l.~1540): the aliasing rules now link [§6.4.2], and [§6.4.3] is named as listing the legal routes.
- B-6 → 10 l.~449 and l.~1452: "a full disk" became "a full disk or an exceeded size limit (Example 10.21)".
- B-4 → 11-bit-manipulation.md l.471–474: "THEORY.md's summary names the first, `−1 << 1`, … but omits the second: `1 << 31` …".
- C-8 = B-1 → 12-advanced-topics.md, Exercise 12.32 answer (l.1898–1905): the answer now says O(h⁶) per step and O(h⁵) per unit time, a factor of about 32, so the crossover time grows about 8× and the step count about 16×. The measured 31.7 / 4.00 / 7.9 are quoted.
  - examples/ch12.c, exercise section: added an unquoted block. It runs the pendulum at h = 0.05 (20000 steps) and h = 0.025 (40000 steps), prints "halving h on the pendulum: RK4 loss ratio 31.7, Verlet bound ratio 4.00, crossover time x7.9, steps x15.8", and CHECKs ratio ∈ (30.5, 33), (3.95, 4.05), time ×(7.5, 8.5), steps ×(15, 17).
- B-2 → 12 §12.3.1 (l.~770): `strerror`/`asctime`/`localtime` return static buffers, while `strtok` "keeps a hidden static position between calls while returning pointers into the caller's own string". (The 05-pointers.md half of B-2 is B's file.)
- B-3 → 12 §12.5.2 (l.1707–1708): "the energy by `|R(−ih)|²`, which equals `|R(ih)|²` since the two are complex conjugates:".

## Bibliography forms (A-2/A-10, A-6/B-8)
- 09: ISO entry "ISO" changed to "International Organization for Standardization"; Seacord now in the full-title 2nd-ed. 2024 form.
- 10: ISO title changed from "*Programming Languages — C*" to "*Information technology — Programming languages — C*"; Seacord now in the full form.
- 11: Seacord now in the full form; ISO entry was already correct.
- 12: both entries were already in the agreed form.
- No in-text Seacord mentions in 09–12.

## Reference convention (A-11 = B-14 = C-14, A-7)
- 09: "Section 9.1.3 / 9.2.2 / 9.4.2" became links; plain "Chapter 3/5/6/12" became links.
- 10: "(10.1) … (10.4)" in the opening became [§10.1]…[§10.4] links; bare "(§10.1.3)", "(§10.3)" ×2, "§10.4" and "§10.4.2" became links; plain "Chapter 7" and "Chapter 3" became links.
- 11: "sub chapter 11.3" became a [§11.3] link.
- 12: bare §12.1.2, §12.2.1, §12.2.2, §12.3.1 ×2, §12.3.2, §12.4.2 and §12.5.3 became links.
- "The course's Chapter 9 / Chapter 12 code" was left unlinked: it means the course's chapter in main.c, not the book.
- Per the coordinator's clarification, Example/Exercise references are left as plain text.
- C11 prefix: added "C11 " to the first unlinked standard citation of every prose paragraph (09: 7, 10: 39, 11: 26, 12: 38), skipping headings, code and output. I then removed three cases where it doubled an adjacent "C11": 11 "C11's `<complex.h>` (§7.3)", 12 "C11 truncates toward zero (§6.5.5p6", 10 "`rename` (C11 §7.21.4.2, …)" (the old "in C" dropped). After the pass, no unlinked § in 09–12 matches a book heading except "C11's `<complex.h>` (§7.3)", which is explicitly C11.

## Spelling (C-15)
- 09: optimiser, unoptimised, optimised.
- 10: initialise, uninitialised, minimise.
- 11: parenthesise, generalises, standardises, amortised.
- 12: over-generalising, Parenthesising, parenthesise, standardised, initialised ×3, initialiser ×2, unsynchronised, specialised.
- All changed to -ize in prose only. No code or output was touched. "catalogue" and "behaviour" were kept (British -our/-ue spellings are house style).

## Verify
- make -C c-programming book-check CH=9: `ok 09-algorithms.md 12494 words 31 examples 38 exercises 31 checked outputs`
- CH=10: `ok 10-file-io.md 12611 words (target 11500–12500) 30 examples 32 exercises 30 checked outputs`. This passes, but it is above book_check's 12,500 advisory target and within decisions.md's 11,000–12,700. The link conversions added the words.
- CH=11: `ok 11-bit-manipulation.md 12452 words 30 examples 33 exercises 30 checked outputs`
- CH=12: `ok 12-advanced-topics.md 12418 words 31 examples 33 exercises 31 checked outputs`
- python3 site/build.py --out proof-c/site-fix-C: "built 162 pages (11 courses, 101 source files)", no warnings.

SKIPPED: none of the findings in my files. Not mine (other files): the 05 half of B-2 (B), Introduction items (A).
