# Review by A of B.md and C.md (phase 2)

Format: entry | verdict | note | how checked

## B entries
B-1 | CONFIRM | Ex. 12.32: RK4's loss per unit time is O(h⁵), not O(h⁴), so the crossover grows ×8 in time and ×16 in steps (not ×4 and ×8). I accepted this in phase 1; that was my miss. Same as C-8. | Own RK4 pendulum run (A-work/rk4p.py, amplitude 2.5, t = 1000): h = 0.05 → −1.956e-6 (matches Example 12.30), h = 0.025 → −6.171e-8, ratio 31.7. Also h⁶/72 per step on the oscillator ⇒ h⁵ per unit time.
B-2 | CONFIRM | strtok returns pointers into the caller's string; it is non-reentrant because of a hidden saved position, not a static buffer. | C11 §7.24.5.8 semantics; 12 l.773.
B-3 | CONFIRM (typo/clarity) | R(−ih) is defined, then |R(ih)|² is used; the values are equal because the two are conjugates, so the result stands. Low priority. | Read l.1704–1708.
B-4 | CONFIRM | THEORY.md's Ch. 11 rules do name "left-shifting a negative signed value is UB"; only `1 << 31` is missing, so "two cases … THEORY.md's summary omits" is half wrong. I missed this. | THEORY.md l.~1208–1211.
B-5 | CONFIRM | Duplicate of A-21 (§6.4.3 → §6.4.2). | Same as phase 1.
B-6 | CONFIRM (low) | Example 10.21 shows EFBIG from a size limit, not a full disk. This matters most at l.1448 ("a full disk (Example 10.21)"). B's fix is fine. | Read l.449, l.1448, Example 10.21.
B-7 | CONFIRM | Duplicate of A-13 (§7.22.3.5p3–4); same as C-2. | —
B-8 | CONFIRM | Duplicate of A-6, but broader: three chapters (02, 04, 07) use 2020, and the short and long title forms also differ. Better than my A-6 (02 only, with 04 noted). | grep "Effective C" across book/*.md.
B-9 | CONFIRM | jki and kji have the same innermost loop over i (two column walks), so they tie for worst; "the worst of the six orders" should name both. | Enumerated the six loop orders by hand.
B-10 | CONFIRM | §2.2.1 uses factorial and gcd_rec; Fibonacci is in §2.2.3. Same as C-9. I missed it. | Read §2.2.1 / §2.2.3 (phase 1).
B-11 | CONFIRM | Duplicate of A-5. | —
B-12 | CONFIRM | Duplicate of A-16 (same as C-11). | —
B-13 | CONFIRM | Duplicate of A-20. B rates it "error", I rate it "imprecise/low". The figure is printed by theory_examples (2.66e-14), so it is not unchecked; the problem is only that "the chapter named" doesn't derive it. I'd keep it imprecise. Fix agreed. | Ran theory_examples.
B-14 | CONFIRM | Duplicate of A-11, extended to Chapter 7 (bare §7.4.2 = C11 ctype case mapping, §7.3.1 = complex.h intro). Better than A-11: A-11 should take B's/C-14's Chapter 7 list and the alternative of softening the Introduction. | grep of bare §7.x in 07; C11 clause titles.
B-15 | CONFIRM | Duplicate of A-17 (same as C-13). | —
B-16 | CONFIRM | Duplicate of A-18. | —

## C entries
C-1 | CONFIRM | Duplicate of A-12. Both fixes are valid: C keeps 3n + 2 as a loose bound and drops "exact"; A tightens it to 3n − 4. Editors choose. | Algebra (phase 1).
C-2 | CONFIRM | Duplicate of A-13 / B-7. | —
C-3 | CONFIRM (medium) | Under heuristic overcommit (mode 0) current Linux refuses a single request larger than RAM + swap, so 10 GiB on an 8 GiB box needs ≥ 2 GiB of swap or overcommit_memory = 1. Adding the condition is right. | From memory of mm/util.c __vm_enough_memory (OVERCOMMIT_GUESS: pages > totalram + total_swap → ENOMEM); not run (no swap control here).
C-4 | CONFIRM | Singly linked deletion needs the predecessor's link. The table contradicts Ex. 8.8 and §8.1.2's cursor. I missed it. | Read §8.1.2, §8.1.3 table, Ex. 8.8.
C-5 | CONFIRM (low) | §6.2.5p22 is about completion by a later declaration; "incomplete until the closing brace" is §6.7.2.1p8 / §6.7.2.3p4 (Ch. 6 cites §6.7.2.3p4). Imprecise rather than wrong. | C11 wording of 6.2.5p22, 6.7.2.1p8, 6.7.2.3p4.
C-6 | CONFIRM | "seven small functions" followed by a list of eight. I missed it. | Counted the list (2 + 4 + 2); grep main.c l.1718–1860.
C-7 | CONFIRM (medium) | The partition requirement ("The array shall consist of …") is in §7.22.5.1p3, which also describes the comparator; p2 is only the description of the search. | N1570 layout from memory: p1 synopsis, p2 search description, p3 compar + ordering, p4 returns. Same confidence as C.
C-8 | CONFIRM | Duplicate of B-1. | rk4p.py, ratio 31.7.
C-9 | CONFIRM | Duplicate of B-10. | —
C-10 | CONFIRM | No scanf in Chapter 1 or main.c, so the callback is false. C's second fix (`__builtin_add_overflow(…, &w)` in §1.3.3) is the better one. | grep -n scanf 01-fundamentals.md main.c → nothing.
C-11 | CONFIRM | Duplicate of A-16. | —
C-12 | CONFIRM | Duplicate of A-20 (see B-13). | —
C-13 | CONFIRM | Duplicate of A-17. | —
C-14 | CONFIRM | Duplicate of A-11 / B-14 (adds Ch. 7). | As B-14.
C-15 | CONFIRM | -ise outliers against dominant -ize. My grep reproduces the counts (organised 1, recognise 3, initialise 2, initialised 3, initialiser 2, parenthesise 2, generalises 2, …), against 104 initializ-/optimiz- forms. | grep -o -w counts over book/*.md.

## Own entries in light of B and C
- No WITHDRAW. Every A-entry duplicated by B or C is confirmed by them: A-5, A-6, A-11, A-12, A-13, A-16, A-17, A-18, A-20, A-21.
- A-11: AMEND own scope to include Chapter 7's bare §7.x references (B-14, C-14).
- A-6: AMEND own scope to 02, 04 and 07 plus the title form (B-8).
- A-15 (Knuth 1960 vs Bentley 1962): neither B nor C gives evidence (C lists no citation errors; B checked Ch. 9 citations without comment). Kept as is, confidence medium, from memory only.
- A-1, A-2, A-3, A-4, A-7, A-8, A-9, A-10, A-14, A-19 were not raised by B or C. No contrary evidence; they stand. A-3/A-4 (gcd depth 46) was reproduced in Python in phase 1; B and C both checked the Lamé counts without considering the swapped-argument case.
