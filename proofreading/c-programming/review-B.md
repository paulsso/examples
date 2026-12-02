# Review by proofreader B of A.md and C.md

Test programs are in B-work: a1.c (A-1), a8.c (A-8, ASan), plus an inline Python gcd-depth check (A-3/A-4) and greps of main.c, ch08.c and the book.

## A entries

- **A-1 CONFIRM.** `int f(int *p){ return p & *p; }` fails under gcc -std=c11 with "invalid operands to binary & (have 'int *' and 'int')". The example cannot dereference anything; A's fix `(p != NULL) & (*p > 0)` is right. I missed it.
- **A-2 CONFIRM.** Ch 1 has "*Programming Languages — C*". The same variant also appears in 05 (l.1940) and 10 (l.1736), and 07 (l.1959) has "*Programming languages — C*". All four should use the Introduction's title. A-10 duplicates this.
- **A-3 CONFIRM.** Reproduced: Euclid depth(F46, F45) = 45 but depth(F45, F46) = 46 (one extra swapping step). The claims "no pair of nonnegative ints goes deeper", "at most 45" and the Ex 2.26 answer hold only for a ≥ b. I missed it.
- **A-4 CONFIRM.** Same mechanism: depth(F93, F92) = 92 but depth(F92, F93) = 93; F93 < 2⁶⁴.
- **A-5 CONFIRM.** Duplicate of B-11.
- **A-6 CONFIRM.** Duplicate of B-8 (B-8 also lists 04 and 07).
- **A-7 CONFIRM** (language, low). 02-functions.md writes "[Section 2.x.y]" 11 times where the rest of the book writes "§".
- **A-8 CONFIRM.** Reproduced: is_palindrome copied from main.c without the `if (j > 0)` guard, run on a heap copy of "a!" under ASan, gives "heap-buffer-overflow READ of size 1" in the `s[i]` skip loop. The guarded version returns true. The book's "defensive, since j > i whenever it runs" is false. I missed it.
- **A-9 CONFIRM.** main.c l.1763 has `swap(&arr[i], &arr[i + 1])` (bubble) and l.1784 has `swap(&arr[i], &arr[min_index])` (selection).
- **A-10 CONFIRM.** Duplicate of A-2.
- **A-11 CONFIRM.** Duplicate of B-14 (the Chapter 6 part). A's link fixes are fine.
- **A-12 AMEND.** The problem is real: "exact" is wrong, and the exact total is 3n − 4 − Φₙ. But 3n + 2 is still a true upper bound (Φₙ ≥ −2), so this is imprecise, not an error. Prefer C-1's fix, which states the exact identity and keeps 3n + 2 as a valid bound, so ch07.c's check and output need not change. A's alternative (≤ 3n − 4) is also correct but forces a program change.
- **A-13 CONFIRM.** Duplicate of B-7 and C-2.
- **A-14 CONFIRM.** ch08.c l.289 returns `strlen(s)` for an unclosed opener, and its comment says so; the prose does not.
- **A-15 CONFIRM** (medium, citation). Bentley's *Programming Pearls* is the source of "1962". Knuth's §6.2.1 history credits Lehmer (1960) with the first version that works for all N. Not checkable against the printed page here.
- **A-16 CONFIRM.** Duplicate of B-12 and C-11.
- **A-17 CONFIRM.** Duplicate of B-15 and C-13.
- **A-18 CONFIRM.** Duplicate of B-16.
- **A-19 CONFIRM** (medium, judgement). Chapter openings checked: 9 cites Ch 6 and §8.4.1; 10 cites Ch 7 and does not link Ch 5; 11 cites Ch 6 and Ch 10, not Ch 4; 12 cites §9.4.1. The table rows disagree with these.
- **A-20 CONFIRM.** Duplicate of B-13 and C-12. I'd raise confidence to high, because Chapter 11 explicitly says the digits are not printed.
- **A-21 CONFIRM.** Duplicate of B-5.
- **A's "checked and correct" note on Ex 12.32 (×4 time, ×8 steps): disagree.** See B-1/C-8. Two independent integrations give a ratio of 31.7 for RK4 loss per unit time when h is halved, i.e. h⁵.

## C entries

- **C-1 CONFIRM.** Same issue as A-12. C's severity (imprecise) and fix are the better ones.
- **C-2 CONFIRM.** Duplicate of B-7.
- **C-3 CONFIRM** (medium). Since the OVERCOMMIT_GUESS rework, the heuristic mode rejects a single request larger than RAM + swap, so the exercise needs a swap or overcommit condition. The "may" hedges, but the answer should name the condition.
- **C-4 CONFIRM.** For a singly linked list the table's "O(1) given the pointer to it" contradicts Exercise 8.8's own reasoning. The fix ("given the link that points to it") is right.
- **C-5 CONFIRM** (low severity). §6.2.5p22 says only that an unknown-content struct is incomplete. "Incomplete until immediately after the }" is §6.7.2.1p8 or §6.7.2.3p4; using §6.7.2.3p4 also matches Ch 6.
- **C-6 CONFIRM.** The sentence lists 8 functions after saying "seven". Fix "eight".
- **C-7 CONFIRM** (medium). In N1570 §7.22.5.1, p2 only describes the search; the ordered-partition requirement and the comparator contract are p3.
- **C-8 CONFIRM.** Duplicate of B-1; the numbers match my run exactly.
- **C-9 CONFIRM.** Duplicate of B-10.
- **C-10 CONFIRM.** grep finds no `scanf` in 01-fundamentals.md or main.c, so the callback points at nothing. I missed it.
- **C-11 CONFIRM.** Duplicate of B-12.
- **C-12 CONFIRM.** Duplicate of B-13.
- **C-13 CONFIRM.** Duplicate of B-15.
- **C-14 CONFIRM.** Duplicate of B-14; it adds the §7.3.1 = complex.h collision, which is correct.
- **C-15 CONFIRM.** Recounted: 24 -ise forms (one per listed line) against 159 -ize forms. The noun "parenthesis" in Ch 12 is correctly left out.

## Own entries

No withdrawals. B-1 is independently reproduced by C-8; A's contrary "checked" note is outnumbered by two numerical runs. B-4 is supported by C's remark that THEORY.md names negative left operands. B-2, B-3, B-6 and B-9 were not raised by A or C and still stand.
