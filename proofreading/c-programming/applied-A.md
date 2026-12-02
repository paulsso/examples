# Applied fixes by A (files: 00-introduction.md, 01–04, examples/ch01.c–ch04.c)

## Finding-specific fixes
- A-16 = B-12 = C-11 → 00 l.~188: "2⁶² with 10 multiplications" → 9.
- A-20 = B-13 = C-12 → 00 l.~259: FFT "to `2.7×10⁻¹⁴`" → "to within `10⁻¹³`".
- A-18 = B-16 → 00 l.~144 and l.~351: sample header and call now "Example 6.13: The course's Student and TaggedValue" / `example("6.13", …)`.
- A-17 = B-15 = C-13 → 00 l.~146: "at least two and usually three to five at the end of every section".
- A-19 → 00 dependency table: row 6 uses + (2), (3); row 9 uses + (6), (8); row 10 uses + (7); row 11 uses "1, 6, (10)" (dropped (4)); row 12 uses + (9). "Used by" column updated to match (2: +(6); 3: +(6); 4: −(11); 6: +11, (9); 7: +(10); 8: +(9); 9: (12); 10: (11)).
- Reference convention, Introduction → 00 l.~134–140: paragraph reworded. Book chapters and sections are always links; examples and exercises are named in plain text; C-standard references are never links and are introduced by "C11"; an unlinked § means C11 and a linked § means the book. Notation examples (`§5.2`) set in code.
- Reading paths and "In a looser sense Chapter 1" → 00 l.~293–308: chapter numbers now "[Chapter N](…)" links.
- A-6 = B-8 (Seacord, one form) → 00, 01, 02, 04 Further reading: "R. C. Seacord, *Effective C: An Introduction to Professional C Programming*, 2nd ed., No Starch Press, 2024." (03 already had it.) No in-text Seacord mentions in my files.
- A-2 = A-10 (ISO title, one form) → 01, 03, 04 Further reading: "ISO/IEC 9899:2011, *Information technology — Programming languages — C*, International Organization for Standardization, 2011." (00 and 02 already had it.)
- A-1 → 01 Ex. 1.20 answer: `p & *p` (does not compile) → "`(p != NULL) & (*p > 0)` dereferences a null `p` that `p != NULL && *p > 0` would protect."
- A-3 → 02 after Example 2.21: bound restated for `a ≥ b`, plus the swap step (`gcd_rec(F(45), F(46))`: 45 steps, 46 calls); table "at most 45" → "at most 46 for `int`"; Ex. 2.26 question and answer restricted to `a ≥ b`, with the swap note.
- A-4 → 02 Ex. 2.23 answer: worst pair with `a ≥ b` is (F93, F92), 91 steps / 92 calls; swapped (F92, F93): 92 steps / 93 calls.
  - ch02.c (exercise-answer section, unquoted): prints and CHECKs gcd_steps_u64(F92, F93) == 92, and gcd(F45, F46) giving 45 steps, depth 46.
- A-5 = B-11 → 02 after Example 2.20: "as §1.5.2 explains" replaced by the reason (partial sums and their errors stay small) plus "[§1.5.2](…) gives the error bound of naive summation and Kahan's compensated alternative".
- A-7 → 02: every "[Section N.k.m](…)" link text → "[§N.k.m](…)" (11 links).
- A-8 → 03 §3.4.2 "Palindromes with Skipping": the guard is now described as required, with the "a!" walk-through (j reaches 0; an unguarded j-- wraps to SIZE_MAX and the skip loop reads past the terminator, an ASan heap-buffer-overflow).
  - ch03.c: new helper `palindrome_guard_hits` (is_palindrome's loop, counting guard hits) and a CHECK that `is_palindrome("a!")` is true with exactly one guard hit (unquoted).
- B-9 → 04 Ex. 4.30 answer: "This order and *kji*, which has the same inner loop, are the worst of the six."
- C-15 (-ize) → 01 l.28 "recognise" → "recognize"; 04 l.70 "recognise" → "recognize"; 04 l.976 "summarises" → "summarizes".

## Book-wide reference convention (A-11 = B-14 = C-14, plus the coordinator's clarification)
- Bare book references converted to links (checked by a script: every link resolves, and its §/Chapter number matches the target):
  - 01: "Sub chapter 1.1 … 1.5" → §1.1–§1.5 links; bare "Chapter 2/3/12" and "(Chapters 10 and 11)" → links.
  - 02: "Section" link texts → §.
  - 03: "Section 3.x.y" (11 places) → links; "Chapter 2/4/7" → links.
  - 04: bare "§4.x.y" book references (15 places) and "Section 4.3.1/4.4.1" → links; "Chapter 3" → links.
  - 00: chapter mentions → links.
- "the course's Chapter N …" (course chapters of main.c: 02 l.11, 58, 177; 04 l.16) left as plain text, since they don't refer to the book.
- Example/Exercise references left as plain text (per the clarification). Links I had briefly added were removed again.
- "C11 " added before the first unlinked § citation in every paragraph: 01: 35, 02: 21, 03: 30, 04: 27 (00 already complied). Two redundant cases dropped ("C11 permits both (§6.5.2.2p11)", "C11 made them optional (§6.10.8.3)").
- 01 l.~1887 "(Higham 2002, §4.3)" → "(Higham 2002, section 4.3)", so an unlinked § only ever means C11.

## SKIPPED
- C-15 "organised" in 00 heading "## How the book is organised": renaming a heading is forbidden by decisions.md (its anchor would change).
- C-15 entries for other files (08–12) are not mine.

## Verification
- make -C c-programming book-check CH=1..4: all "1/1 chapters pass". Programs: ch01 200 passed / 0 failed; ch02 147 / 0; ch03 135 / 0; ch04 122 / 0. Words: 12473, 12421, 12572, 12551 (within 11,000–12,700).
- python3 site/build.py --out proof-c/site-fix-A: "built 162 pages … in 6.4 s", no errors or warnings.
