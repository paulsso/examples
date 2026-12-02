# Review by C of A.md and B.md (phase 2)

I reproduced the requested cases in C-work/:
- A-1: `amp.c` (`int f(int *p){ return p & *p; }`) → gcc -std=c11: "error: invalid operands to binary & (have 'int *' and 'int')".
- A-8: `pal.c` is main.c's is_palindrome, with and without the `if (j > 0)` guard, run on a heap copy of "a!" under ASan. Guarded: returns 1. Unguarded: "heap-buffer-overflow … READ of size 1". Trace: i=0, j=1 → the skip loop gives j=0 → s[0]==s[0] → i=1; the guard keeps j=0 and the loop ends, while without it j wraps to SIZE_MAX.
- A-3/A-4: Euclid call-depth count in Python. depth(F46,F45)=45, depth(F45,F46)=46, depth(F93,F92)=92, depth(F92,F93)=93. F45 and F46 are both < 2³¹, and F92 and F93 are both < 2⁶⁴.
- B-1: already reproduced in phase 1 (C-work/rk4p.py, ratio 31.7).

## A.md

- **A-1 CONFIRM** (cat 1, error). Reproduced: hard compile error. Fix as A proposes, or `p != 0 & *p > 0` (the parenthesised form is clearer).
- **A-2 AMEND** (cat 5/4). Right problem, but it is broader. The short title "*Programming Languages/languages — C*" appears in 01 l.1916, 05 l.1940, 07 l.1959 and 10 l.1736; the other nine lists use "*Information technology — Programming languages — C*". Fix: use the Introduction's entry (l.508–509) verbatim in all four. A-10 is the same finding; merge them.
- **A-3 CONFIRM** (cat 1, error). Reproduced: gcd_rec(F45, F46) needs 45 steps and depth 46. I missed this in phase 1. Affected text: §2.3.2 sentence after Example 2.21, the table row "at most 45 for `int`", and Exercise 2.26. A's fix (restrict to a ≥ b, or say depth 46) is right. The simpler book-wide wording: "at most 45 steps, depth 46 (44 steps when a ≥ b)".
- **A-4 CONFIRM** (cat 1). Reproduced: 92 steps / depth 93 for (F92, F93).
- **A-5 CONFIRM** (cat 3). §1.5.2 has no summation-order discussion; I read it in phase 1. Dup of B-11.
- **A-6 AMEND** (cat 5/4). Seacord 2020 also appears in 07 l.1960, besides 02 l.1964 and 04 l.1775. Full title vs short title also splits the entry: 02/03/04/06/08/12 use the subtitle and 00/01/05/09/10/11 do not. Adopt B-8's fix: one entry form in all thirteen lists. Merge A-6 with B-8.
- **A-7 CONFIRM** (cat 6, optional). "Section N.k" plain text appears 39 times book-wide, not only in 02. Folded into the § convention below.
- **A-8 CONFIRM** (cat 1, error). Reproduced (see top). Fix as A proposes.
- **A-9 CONFIRM** (cat 1/3). main.c:1784 is `swap(&arr[i], &arr[min_index])`. A's fix is right.
- **A-10 CONFIRM, merge into A-2** (dup).
- **A-11 CONFIRM** (cat 3). Dup of C-14 and B-14; resolved by the convention below.
- **A-12 CONFIRM, dup of C-1** (cat 1). Same derivation. On the fix: I prefer C-1's wording ("the exact total is 3n − 4 − Φₙ, which never exceeds 3n + 2"). It removes the false word "exact" without touching ch07.c or the quoted output line `<= 3n + 2 = 3000002`. A's alternative (state ≤ 3n − 4 and change the program's output) is also correct, but it needs a ch07.c edit.
- **A-13 CONFIRM, dup of C-2** (= B-7).
- **A-14 CONFIRM** (cat 2/3). ch08.c:289 returns `strlen(s)` for an unclosed opener. The function comment says so ("or the length, if an opener was never closed"), but the book text does not. The unclosed opener in "((x)" is at index 0. A's fix is right.
- **A-15 CONFIRM, low–medium** (cat 5). I share A's recollection: Knuth Vol. 3 §6.2.1 credits Lehmer (1960) with the first version correct for all N, and "1962" is Bentley's figure. I cannot check the printed page either. Safest fix: "Bentley (2000) notes … only in 1962". Bentley is already in Ch. 9's Further reading.
- **A-16 CONFIRM, dup of C-11** (= B-12).
- **A-17 CONFIRM, dup of C-13** (= B-15).
- **A-18 CONFIRM** (cat 3, imprecise; I missed it). Example 6.3 is "Dot, arrow and pointers to array elements" and the padding example is 6.13. Use the real header `--- Example 6.13: The course's Student and TaggedValue`, also in the `example(...)` call at l.351.
- **A-19 CONFIRM, medium** (cat 4). Cross-chapter link counts back it up. Ch 9 links to 06 (2) and 08 (2). Ch 10 links to 07 (4) and has no link to 05. Ch 11 links to 06 (4) and 10 (2) and has none to 04. Ch 12 links to 09 (3). Ch 6 links to 02 (3) and 03 (2). Which entries are "light" is the authors' call, but the missing ones should be added.
- **A-20 CONFIRM, dup of C-12** (= B-13). My severity is imprecise and confidence high. Chapter 11 explicitly refuses to quote that figure, so the conflict is certain.
- **A-21 CONFIRM** (cat 3; I missed it). Dup of B-5. The rule is stated in §6.4.2; §6.4.3 gives the legal routes. A's fix is right.

## B.md

- **B-1 CONFIRM, dup of C-8.** Identical reproduction: 31.7 and 4.00.
- **B-2 AMEND** (cat 1). Right problem: strtok returns pointers into the caller's string and keeps hidden static state (C11 §7.24.5.8). The same misclassification is in 05-pointers.md l.566–570: "a function that returns a pointer to its own `static char buf[...]` … which is why POSIX added reentrant versions of such library functions, `strtok_r` beside `strtok`". Fix both places. In 05: "…reentrant versions such as `localtime_r` beside `localtime` (and `strtok_r`, for `strtok`'s hidden static position)".
- **B-3 CONFIRM** (cat 6, optional). The moduli are equal; the fix in the sentence only is fine.
- **B-4 CONFIRM** (cat 3). THEORY.md l.~1210 names the negative-operand case. Note: in phase 1 I recorded this sentence as correct ("THEORY's summary omits 1 << 31"), but B's reading is right: "Two cases follow that THEORY.md's summary omits" claims both are omitted. B's fix is right.
- **B-5 CONFIRM**, dup of A-21.
- **B-6 CONFIRM, low** (cat 3, optional). Example 10.21 provokes EFBIG via RLIMIT_FSIZE, not a full disk (10-file-io.md l.449, l.1448). B's fix is right.
- **B-7 CONFIRM, dup of C-2** (= A-13).
- **B-8 CONFIRM** (cat 5/4). This is the complete version of A-6: 02 l.1964, 04 l.1775, 07 l.1960 say 2020, and the title form is split as above.
- **B-9 CONFIRM** (cat 1). kji has the same innermost loop over i as jki: `c[i][j] += a[i][k]*b[k][j]`, with A and C both walked down columns, so they tie at 2 lines per iteration. B's fix is right.
- **B-10 CONFIRM, dup of C-9.**
- **B-11 CONFIRM, dup of A-5.**
- **B-12 CONFIRM, dup of C-11.**
- **B-13 CONFIRM, dup of C-12.**
- **B-14 CONFIRM, dup of C-14 and A-11.** Convention below.
- **B-15 CONFIRM, dup of C-13.**
- **B-16 CONFIRM, dup of A-18.**

## My own entries in light of A and B

- C-1 (= A-12), C-2 (= A-13, B-7), C-8 (= B-1), C-9 (= B-10), C-11 (= A-16, B-12), C-12 (= A-20, B-13), C-13 (= A-17, B-15), C-14 (= A-11, B-14): independently confirmed by the others.
- C-7 (bsearch partition rule is §7.22.5.1p3, not p2): **KEEP, medium**. A's checked list counts "7.22.5.1p2" as correct but gives no reasoning. In N1570, p2 is the search description and p3 holds the comparator contract plus "The array shall consist of: …". This needs one look at N1570 to settle.
- C-3, C-4, C-5, C-6, C-10, C-15: not raised by A or B, and nothing in their notes contradicts them. A's and B's "checked" lists don't touch these sentences. C-10 re-checked: `grep scanf 01-fundamentals.md ../main.c` is empty. No WITHDRAW.
- Gaps I missed in phase 1: A-3/A-4, A-8, A-9, A-14, A-15, A-18, A-19, A-21/B-5, B-2, B-4, B-6, B-9, and the Seacord/ISO title splits.

## Proposed book-wide § convention (resolves A-11, B-14, C-14; also A-7)

1. **Every reference to a part of this book is a Markdown link**, and its text is `§N.k`, `§N.k.m`, `Chapter N` or `Example N.j`/`Exercise N.j`. That includes references within the same chapter (`[§6.2](#62-layout-alignment-offsets-and-padding)`). Plain "Section N.k", "sub chapter N.k" or a bare `§N.k` pointing into the book is not allowed.
2. **A citation of the C standard is never a link.** It is plain text: `C11 §6.5p2`, `§6.5.2.3p3`, `§7.22.3.4`, `C11 Annex J.2`, `C11 footnote 95 (§6.5.2.3p3)`. The "C11" prefix is required at least at the first citation in each paragraph. Paragraph numbers are given where the point is a specific paragraph.
3. So **an unlinked § always means the standard, and a linked § always means the book.** Reword the Introduction (l.133–137): "Such references are always links, which become page numbers in print; any § that is not a link cites the C standard (C11 §6.5p2), so the two never collide."
4. To make it checkable, add a rule to site/book_check.py: flag any `§X.Y[.Z]` outside link text that (a) equals the number of a heading in the book, (b) has no `p` paragraph suffix, and (c) has no "C11" earlier in the same sentence. This catches exactly the collisions listed in C-14/B-14 (06 l.99, 259, 269, 523, 653, 1242, 1496, 1789; 07 l.342, 354, 442, 564, 982, 1085, …) without touching the hundreds of correct standard citations.
The editing cost is about 40 links plus the 39 "Section N.k" instances. No standard citation needs to change.

## Counts

A: 21 entries. CONFIRM 19 (A-12 with a fix preference; A-10 merged into A-2), AMEND 2 (A-2, A-6), REJECT 0.
B: 16 entries. CONFIRM 15, AMEND 1 (B-2), REJECT 0.
Own: WITHDRAW 0. C-7 kept at medium, against A's unexplained "correct".
