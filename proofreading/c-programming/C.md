# Proofreader C notes

## Summary

Read in full, in the order 07–12, 01–06, 00, with callbacks checked at their targets. Every chapter program was run, every `text` block's numbers were spot-checked against an independent computation, and GCC/Clang assembly claims were recompiled. The scratch scripts are in C-work/.

15 entries (C-1 … C-15): 4 errors, 10 imprecise, 1 grouped typo entry (24 spelling fixes).

| Category | error | imprecise | typo | total |
|---|---|---|---|---|
| 1 C/computing/maths | 1 | 6 | – | 7 |
| 2 numbers | 2 | 1 | – | 3 |
| 3 cross-references / callbacks | 1 | 1 | – | 2 |
| 4 consistency | – | 2 | – | 2 |
| 5 citations | – | – | – | 0 |
| 6 language | – | – | 1 | 1 |

Confidence: high 12, medium 3 (C-3, C-5, C-7), low 0. No citation errors found. I spot-checked every Further-reading list, and Seacord appears as both the 2020 1st edition and the 2024 2nd edition, but both are real.

Five most serious:
1. **C-8** (12, Exercise 12.32). RK4's energy loss per unit time scales as h⁵, not h⁴, so halving h changes the crossover by about ×8 in time and ×16 in steps, not ×4 and ×8. Verified by integrating the pendulum: ratio 31.7.
2. **C-11** (00). The Introduction still says "10 multiplications" for 2⁶²; Chapter 2 derives 9.
3. **C-10** (05 opening). The callback "`scanf("%d", &n)` in Chapter 1" is false: Chapter 1 and main.c never use scanf.
4. **C-6** (09 opening). "seven small functions" is followed by a list of eight.
5. **C-4** (08 §8.1.3 table). "delete a known node O(1) given the pointer to it" contradicts Exercise 8.8: a singly linked list needs the predecessor's link.
Next: C-1 (07 "exact bound 3n + 2" is not exact; exact is 3n − 4 − Φ_n), C-12 (Introduction quotes THEORY's 2.7e-14 FFT error, which Ch. 11 deliberately does not check), C-14 (bare book § references collide with C11 section numbers in Ch. 6/7, contrary to the Introduction's promise).

Checked against THEORY.md corrections. These chapters correct THEORY and are consistent wherever the same fact recurs: Ch. 5's backward loop (`p-- > a` also forms a − 1), Ch. 6's "16 optimal orders, not only decreasing alignment", Ch. 11's `1 << 31`, Ch. 3's my_strlcpy hint, Ch. 10's memset-padding remark, Ch. 12's "RK4 drifts monotonically" and "10 significant digits". The macro-height recurrence (Ch. 8 and Ch. 12), Student = 48 bytes, the glibc chunk formula (Ch. 7 and Ch. 8), the 76× figure, the 8 MiB/1023 stack numbers (Ch. 4 and Ch. 7) and next_id's `3, 2, 1` (Ch. 1, 2, 12) are stated identically everywhere.

## 07-dynamic-memory.md

Checked and found correct (no entry): §6.2.4p2 quote, §6.7.9p10, §7.22.3.x numbers, Ex 7.3 / Exercise 7.3 arithmetic (8,372,232 / 16,376), GCC -O2 null return (compiled: -O2 emits `xorl %eax,%eax; ret`, -O0 does not), chunk(n)/usable formulas and Ex 7.18-7.27 (all recomputed), tcache bin index = glibc csize2tidx, mmap chunk sizes 200704/303104, ASan shadow addresses, toy-arena offsets Ex 7.24-7.29, amortized counts Ex 7.31-7.36, golden-ratio search values (8.125/7.594, 43.073/42.950), Ex 7.35-7.37. All 13 cross-reference anchors resolve and match their § numbers.

### C-1  [1 C/computing] [severity: imprecise] [confidence: high]
File: 07-dynamic-memory.md, §7.4.2 "Counting Copies and the Potential Function" (line 1793)
Text: "and `Φ` drops from 0 to −2, so the exact bound is `3n + 2`."
Problem: 3n + 2 is not "exact". With the amortized costs the text itself derives (−1 for push 1, 3 for every later push) and Φ₀ = 0, the identity is: actual total = −1 + 3(n − 1) − Φ_n = 3n − 4 − Φ_n. That is ≤ 3n − 4 for n ≥ 2 and equals 1 for n = 1. 3n + 2 is only a loose bound you get by charging every push 3 and using Φ_n ≥ −2. Example 7.32's own sentence ("equals −1 + 3(n − 1) − 951424") is the exact identity. 3n + 2 is still a valid upper bound (the program checks ≤), so the only error is the word "exact".
Fix: "…and `Φ` drops from 0 to −2, so its amortized cost is −1. Exactly, the total is `3n − 4 − Φ_n`, which never exceeds `3n + 2` (since `Φ_n ≥ −2`)."
Verified: algebra; n=10⁶: 3·10⁶ − 4 − 951424 = 2048572 = the printed total.

### C-2  [1 C/computing] [severity: imprecise] [confidence: high]
File: 07-dynamic-memory.md, §7.4.1 "The realloc Temporary" (line 1656)
Text: "If `realloc` fails, it returns `NULL` and leaves the old block alive (§7.22.3.5p4)"
Problem: In C11 the sentence "the old object is not deallocated and its value is unchanged" is §7.22.3.5p3. p4 is the Returns paragraph, which gives only the null return.
Fix: "(§7.22.3.5p3–4)" or "(§7.22.3.5p3)".
Verified: C11 (N1570) §7.22.3.5 paragraph layout: p2 description, p3 null ptr / mismatch / "old object is not deallocated", p4 Returns.

### C-3  [1 C/computing] [severity: imprecise] [confidence: medium]
File: 07-dynamic-memory.md, Exercise 7.12 (line 648)
Text: "On a Linux machine with 8 GiB of memory and default overcommit settings, `malloc` of 10 GiB may succeed … the default heuristic overcommit policy may accept it."
Problem: Under the default heuristic mode (vm.overcommit_memory = 0), the kernel refuses any single request larger than total RAM plus swap (`__vm_enough_memory`, OVERCOMMIT_GUESS: pages > totalram + total_swap → -ENOMEM). A 10 GiB malloc on an 8 GiB machine succeeds only if there is at least ~2 GiB of swap, or with overcommit_memory = 1. The "may" hedges it, but the answer doesn't name the condition.
Fix: Add to the question "and 4 GiB of swap", or to the answer: "(the heuristic refuses only requests larger than RAM plus swap, so this needs swap or vm.overcommit_memory = 1)".
Verified: Linux mm/util.c __vm_enough_memory, OVERCOMMIT_GUESS branch (from memory of the kernel source; not run here).

## 08-data-structures.md

Checked and correct (no entry): ListNode/ParticleAoS/Task/IdxNode layouts, push_back step count (n−1)(n−2)/2 and 4,999,850,001, Ex 8.12–8.16 ring traces and 2³² mod 10 = 6, moving-average gains (0.6407, 0.6284 = 0.6407·cos(π/16), 0.6472), CIC wrap count (≈ 10⁵·2²³/2³² = 195), Little's-law 0.625 ns, Fisher–Yates n = 3 counts 4/5/5/5/4/4, sum 2,145,386,496 and the ratios 76× / ~40× / ~2×, random-BST mean depth 11.03 and height 26.1, perfect-tree depth 8.01, macro-height recurrences (3070, 3,145,726, 40, 88,573, 309 digits, 3,221,225,470), djb2 mod 16/32/17 by hand incl. alternating sums (listen = enlist = 7, silent −11, tinsel 1, inlets −3 → buckets 16/15/16/10/6), "ab"/"ba" hashes, probe-count theory 2.9995 and m·e^−α = 18.8. C11 §§6.7.2.1p3/p15, 6.5.2.2p4, 6.5.5p6, 6.3.1.3p2, 6.2.5p9, 5.1.2.4p25, 6.3.2.3p7, 6.5.15p4, 7.17, 7.26 all correctly cited.

### C-4  [1 C/computing] [severity: imprecise] [confidence: high]
File: 08-data-structures.md, §8.1.3 table "Operations Side by Side" (line 478)
Text: "| delete a known node | `O(1)` given the pointer to it |"
Problem: For the course's *singly* linked list a pointer to the node is not enough. You need the pointer to the link that points to it (the predecessor's `next`, or the `ListNode **` cursor of §8.1.2). Exercise 8.8 says exactly this: a doubly linked node "buys `O(1)` deletion given only a pointer to the node itself (no need for the predecessor)". So the table contradicts the exercise.
Fix: "`O(1)` given the link that points to it (the predecessor's `next`); `O(n)` from the node pointer alone"
Verified: section read (§8.1.2 cursor, Exercise 8.8 answer).

### C-5  [1 C/computing] [severity: imprecise] [confidence: medium]
File: 08-data-structures.md, §8.1.1 "Self-Referential Structures" (line 65)
Text: "`struct ListNode` is incomplete until its closing brace (C11 §6.2.5p22)"
Problem: §6.2.5p22 is the general statement that a struct of unknown content is incomplete. The rule that a struct type "is incomplete until immediately after the `}` that terminates the list" is C11 §6.7.2.1p8.
Fix: "(C11 §6.7.2.3p4)", the paragraph [§6.1.4](06-structs-enums-unions.md#614-self-referential-and-flexible-structs) cites for the same fact ("incomplete until immediately after the closing brace"), or §6.7.2.1p8. Either keeps the two chapters consistent.
Verified: N1570 §6.7.2.3p4 and §6.7.2.1p8 wording (from memory); 06-structs-enums-unions.md §6.1.4 and Exercise 6.10 cite §6.7.2.3p4.

## 09-algorithms.md

Checked and correct (no entry): (n+1)/2, ⌊log₂n⌋+1, the midpoint-overflow numbers (−794,967,296, −397,483,648, 1,352,516,352), the bubble/selection/insertion counts and inversions of the demo array (14), Exercise 9.15/9.19/9.20/9.21 arithmetic, inversion mean/variance (2475, 167.9, z = 0.52; 14, 16.333), merge-sort recurrences incl. the random expectation 8947.2 (Σ_{j=0}^{9} 1/(2^j+1) = 1.26253) and limit 1.2645, W(1000) = 8977 vs ⌈log₂1000!⌉ = 8530, Ex 9.23 n = 5 bottom-up 9 vs top-down 8, Example 9.24 table (all four columns recomputed, incl. F(n) = Σ⌈log₂(3k/4)⌉), Stirling check 15.28, x−y wrap cycle, 2n/c − 1 call counts. C11 §§6.5.6p8/p9, 6.5p5, 6.3.1.3p3, 6.2.5p9, 7.22.5p2, 7.22.5p4, 6.5.13p4, 6.5.8p6, 6.3.2.3p7/p8, 4p2 correct.

### C-6  [2 numbers] [severity: error] [confidence: high]
File: 09-algorithms.md, chapter opening (line 7)
Text: "The course's Chapter 9 answers both questions with seven small functions in `main.c`: `linear_search` and `binary_search_int`, `bubble_sort`, `selection_sort`, `insertion_sort` and `merge_sort`, and the comparators `compare_ints_asc` and `compare_ints_desc`"
Problem: The sentence names eight functions (2 searches + 4 sorts + 2 comparators). main.c actually has eleven chapter-9 functions if you count `merge` and `merge_sort_range` too, so "seven" is wrong either way.
Fix: "eight small functions"
Verified: counted the list. `grep '^static' main.c` shows lines 1718–1860: linear_search, binary_search_int, bubble_sort, selection_sort, insertion_sort, merge, merge_sort_range, merge_sort, compare_ints_asc, compare_ints_desc.

### C-7  [1 C/computing] [severity: imprecise] [confidence: medium]
File: 09-algorithms.md, §9.1.3 "bsearch from the Standard Library" (line 459)
Text: "The array must be *partitioned* with respect to the key: elements less than it, then equal, then greater (§7.22.5.1p2)."
Problem: In N1570, §7.22.5.1p2 only describes the search ("searches an array of nmemb objects … for an element that matches"). The "array shall consist of: all the elements that compare less than, … equal to, … greater than the key object, in that order" requirement is in p3, together with the comparator's return convention.
Fix: "(§7.22.5.1p3)"
Verified: from memory of the N1570 paragraph layout; I could not fetch the standard (network blocked), so medium.

## 10-file-io.md

No findings. Checked: line lengths 26/27/34/23 → 114 and 90 bytes; 4096+4096+1808; buffering counts (4, 10, 200; 16; 269, 372×, 135); 37² etc. at byte 148/152; Student 48 vs 44 bytes, 44,012 and 8.3%; 1001 = 0x3e9 and 0xe9030000 ≈ 3.9·10⁹; 3.85 = 0x400ecccccccccccd; CSV 30 + 28 = 58 bytes; 188,978,560,992 and 97,612,894·44 = 2³² + 40; %.15g of 0.1+0.2 = "0.3". C11 §§7.21.2p2/p3, 7.21.3p3/p4/p5/p7, 7.21.5.3p5/p6/p7, 7.21.7.1p3, 7.21.7.2p3, 7.21.8.1p2, 7.21.9.2p4/p5, 7.21.6.2p10, 7.22.4.5, 6.2.6.1p6, 6.5.7p4, 7.4p1, 7.5p3, 5.2.4.2.2 correctly cited. setvbuf line verified in theory_examples.c:1240; THEORY Exercise 1/3 and the /dev/full test sketch exist as described.

## 11-bit-manipulation.md

No findings. Checked: 0xABCD/0xB5/0755/0640 conversions, two's-complement table, Ex 11.4 masks, RGB565 0xFC08/0xFFE8 and the GCC bit-field layout 0x441F, Fenwick sums (35, 51, index walks 13→12→8, 5→6→8→16), ctz/clz of 0x58, next_pow2 range, Σ(k+1)2ᵏ = (n−1)2ⁿ+1 → 15.000015, SWAR intermediates for 0xDEADBEEF (recomputed: 0x9959699a, 0x33233334, 0x06050607, 0x18120d07), 0x9E3779B1 = 2654435761 (prime near 2³²/φ), Gray-code facts, reverse32(0x12345678) = 0x1E6A2C48, bit-reversal fixed points, DFT/FFT values (−8i, 4, Parseval 10), the operation-count table and 2N/log₂N ratios, 2²⁰ samples ≈ 23.8 s of CD audio. C11 §§6.5.7p3/p4/p5, 6.5.3.3p4, 6.2.6.2p2, 6.3.1.3p2/p3, 6.3.1.2, 6.7.2.1p11, 6.7.2p5, 6.5.3.2p1, 6.5p7, 6.2.6.1p4, 7.3, 7.20 correct. The claim that THEORY.md's summary omits `1 << 31` is true (THEORY ch. 11 only names negative left operands).

## 12-advanced-topics.md

Checked and correct (no entry): Ex 12.3 join_words truncation, log_msg 52 chars, macro expansions (5, 8, 11, 100, 4), MAX side-effect results, T(n) = 3·2ⁿ − 2 and (3^{k+1} − 1)/2 (both consistent with §8.4.2), 3.3·10¹² at n = 40, isort_generic counts (re-derived from ch12.c's input {42, −7, 19, 0, 3, 19, −100, 8}: 16 inversions, 2 elements reach the front, 21 comparisons), Ex 12.19 bit patterns and 2·10⁻⁷ relative error, sizes 8/16/24/16024/32000, (3.9+3.1+3.7+3.95)/4, energies (1 − cos 1, 1 − cos 2.5 = 1.80), Euler (1+h²)ⁿ, all four determinants, both shadow invariants (checked numerically), |R(ih)|² expansion, 1.0025²⁰⁰⁰ − 1 = 146.49, Yoshida weights and the 16.09 ratio, crossover 4.47·10⁶ steps. C11 §§7.16.1.1p2, 7.16.1.3, 6.5.2.2p6–7/p10, 7.19p3, 7.21.6.1p7/p9, 6.10.3.1, 6.7.6.3p7, 6.5p2/p3, 6.5.15p4/p5, 6.5.1.1p2, 5.1.2p1, 6.7.9p4/p10, 6.5.5p5/p6, 7.5p3, 7.22.1.4p8, 6.3.2.3p1/p7, 6.7.2.1p15, 6.7.3p6, 5.1.2.4p25 correct.

### C-8  [1 C/computing (mathematics)] [severity: error] [confidence: high]
File: 12-advanced-topics.md, Exercise 12.32 answer (line 1896)
Text: "Verlet's bound falls by about 4 (O(h²)), RK4's loss per unit time by about 16 (O(h⁴)), so the crossover *time* grows about fourfold and, with twice as many steps per unit time, the step count about eightfold."
Problem: For the run of Example 12.30 (pendulum, amplitude 2.5), RK4's energy loss per unit time scales as h⁵, not h⁴. Halving h divides it by about 32. (The text itself derives h⁶/72 per step for the oscillator, which is h⁵ per unit time; the pendulum shows the same scaling.) So the crossover time grows about 32/4 = 8-fold and the step count about 16-fold.
Fix: "…RK4's loss per unit time by about 32 (its energy error per step is O(h⁶), as §12.5.2 derived for the oscillator, so O(h⁵) per unit time), so the crossover *time* grows about eightfold and, with twice as many steps per unit time, the step count about sixteenfold."
Verified: script C-work/rk4p.py integrates the pendulum from 2.5 rad to t = 1000. h = 0.05: RK4 final dE/E = −1.956e−06 (matches Example 12.30's first row); h = 0.025: −6.171e−08, ratio 31.7. Verlet max |dE/E|: 4.375e−04 → 1.0935e−04, ratio 4.00. Crossover time 2.24e5 → 1.77e6 (×7.9), i.e. 4.5e6 → 7.1e7 steps (×16).

## 01-fundamentals.md

No findings. Checked: the GCC 13 -O2 assembly for unused_loop/two_stores/plus_one_greater (with and without -fwrapv), compiled here and identical to the text; Clang 18.1.3 -O2 turns sum_to into a `mul` and GCC keeps a 2×-unrolled loop (both confirmed); K&R table max discrepancy 0.78; constant types; 1e300 exponent 996; 1e16+1 tie to even; spacing 2⁻³³ at 10⁶; 46340²/46341²; Collatz 27 (111, 9232) and 97 (118); 3367; leap years 1901–2000 = 25; cancellation values incl. x = 10⁻⁶ naive 0.50004445029117051; √(10¹²+1) − √10¹² both forms (recomputed); clock float spacing 2⁻¹⁰ at 8192. C11 §§3.4.1/3.4.3/3.4.4, 5.1.1.2, 5.1.2.3p2/p3/p6, 5.2.1p3, 5.2.4.2.1, 6.2.5p8/p9, 6.3.1.1p2, 6.3.1.4p1, 6.4.4.1p5, 6.4.4.4p10, 6.4.5p6, 6.5.3.4p4, 6.5.8p6, 6.5.13–17, 6.7.3p7, 6.8.4.1p2/p3, 6.8.5p4, 7.22.6.1 correct.

## 02-functions.md

No errors found in the chapter itself. Checked: GCC 13 -O2 assembly of factorial_recursive and sum8 (compiled here, identical), and harmonic_rec keeps its recursion; Ex 2.18 alignment table (all five rows from 8 + 8k + s ≡ 0 mod 16); stack depths 262144/174762/7943; C(n) = 2F(n+1) − 1 (177, 21891, 2692537, 331160281); memo 2n − 1; 2L − 1 = 369511; digit sums 10/57; Fibonacci/factorial limits (F46, F47, F92, F93, F94 > 2⁶⁴, 12!, 13!, 20!, 21! ≈ 5.5·LLONG_MAX); Lamé n − 1 steps, (987, 610) = (F16, F15); gcd sign traces; lcm(65536, 65537) = 4295032832; 3³⁹; squaring counts (6/4/9/10/14, matrix 9) and 4 + 1 + … addition chain for x¹⁵; (2³² − 1)²; 23170 trial divisions; Mertens estimates 17887/201182/2194142 and ratios 0.765/0.790/0.808, ln ln 10⁶ = 2.63, ln ln 10⁹ = 3.03; π(1000) = 168, sum 76127. The Introduction's "9 multiplications for 2⁶²" and "F(92), 20!" agree with this chapter.

### C-9  [3 cross-reference] [severity: imprecise] [confidence: high]
File: 09-algorithms.md, §9.3.1 "Divide and Conquer" opening (line 1072)
Text: "[§2.2.1](02-functions.md#221-thinking-recursively) introduced recursion with factorials and Fibonacci numbers"
Problem: §2.2.1 "Thinking Recursively" uses factorial and the recursive gcd. Fibonacci appears only in §2.2.3 ("Exponential Recursion and Memoization").
Fix: "[§2.2.1](02-functions.md#221-thinking-recursively) introduced recursion with factorials and Euclid's algorithm" (or "Chapter 2 introduced recursion with factorials and Fibonacci numbers" linked to `#22-recursion`).
Verified: read §2.2.1 (factorial_recursive, gcd_rec, factorial_iterative) and §2.2.3 (fib_naive, fib_memo).

## 03-arrays-strings.md

No findings. Checked: initializer rules and Ex 3.2; 8,589,934,588 between 2³² and 2³³ (30 spare bits); `sizeof (char *)"abc"` really is a syntax error (gcc: "expected ')' before string constant"); C11 vs C17 `_Alignof` in §6.3.2.1p3; strcmp rows incl. 255 − 97 = 158 vs −98; (n+1)² and Σ(iL+1) formulas (99,700; 10,000,200,001); Ritchie's BCPL/B remark; ARM "every line but the third" claim; UTF-8 byte/code-point counts; Exercise 3.23/3.29/3.31/3.35 answers. C11 §§6.2.5p15/p20, 6.3.2.1p1/p3, 6.4.5p6/p7, 6.5.2.1p2, 6.5.6p8, 6.5.9p2, 6.7.6.3p7, 6.7.9p10/p14/p17/p21, 7.1.1p1, 7.4p1, 7.24.1p2, 7.24.2.4, 7.24.4p1, 7.24.5.2p2 correct. Callbacks into this chapter from Ch. 7, 8, 9, 12 (§3.3.1, §3.3.3, §3.2.2) say what these sections say.

## 04-matrices.md

No findings. Checked: all matrix products by hand (a·b, buggy a·bᵀ, b·a with only (1,0) shared, a², the in-place transpose and in-place multiply traces 4 9 16), initializer sums 6/15/16, byte offsets and strides, Hilbert/Pascal numbers (168 vs 196 bytes), 8 MiB VLA table (consistent with Ch. 7 Ex. 7.3), cache-line counts 1.125/0.25, the claim that ijk and ikj are bitwise equal (operation order argued and blocked order kk-outside-jj checked), roofline table (I = b/8; 16n³/b bytes), 45 for a 48 KiB L1, I = b/4 for float, Pauli identities and U σx U† entry. The const-quirk diagnostics reproduced with GCC 13: silent under `-std=c11 -Wall -Wextra`, "invalid use of pointers to arrays with different qualifiers in ISO C before C2X" with `-pedantic`, silent under `-std=c2x -pedantic`. C11 §§6.2.5p13/p20, 6.3.2.3p7, 6.5.2.1p2/p3, 6.5.3p1, 6.5.6p8, 6.5.9p6, 6.5.16.1p1, 6.7.2.1p17, 6.7.3p9/p10, 6.7.6.2p1/p4/p5/p6, 6.7.6.3p1/p7, 6.7.9p6/p17/p20/p21/p22, 6.10.8.3, 7.3.1p4, Annex J.2 quote correct.

## 05-pointers.md

Checked and correct (no entry): sizes/offsets, Ex 5.3/5.11/5.21/5.23 answers, safe_divide refusals, the backward-loop analysis (THEORY's `p-- > a` fix really forms a − 1; THEORY.md:609 has that wording), memmove/forward_copy strings 121234589 / 121212189 / 345676789 (traced by hand), axpy/dot values, 5 − INT_MIN = 2147483653, dispatch-table sizes, PNVI-ae-udi / TS 6010. C11 §§3.15, 6.2.4p2, 6.2.5p20/p28, 6.2.6.1p2, 6.3.2.1p3/p4, 6.3.2.3p1/p2/p3/p5–6/p7/p8, 6.4.5p6/p7, 6.5.2.1p2, 6.5.2.2p1/p4, 6.5.3.2p3/p4, 6.5.3.3p5, 6.5.5p5/p6, 6.5.6p2/p7/p8/p9, 6.5.8p5, 6.5.9p6, 6.7.3p6, 6.7.3.1, 6.7.6.3p7, 7.19p3, 7.20.1.4p1, 7.21.6.1p8, 7.22.1.4, 7.22.3.3p2, 7.24.2.1p2, 7.24.2.2, J.5.7 correct.

### C-10  [3 callback] [severity: error] [confidence: high]
File: 05-pointers.md, chapter opening (line 4)
Text: "`scanf("%d", &n)` in Chapter 1 handed `scanf` the address of `n` so that it could store into it"
Problem: Chapter 1 never uses `scanf` (grep finds no `scanf` in 01-fundamentals.md, and main.c has none either). The callback points at something the earlier chapter doesn't contain. The two callbacks after it, Chapter 3's `const int *arr` and Chapter 4's row pointer, are correct.
Fix: "A call such as `scanf("%d", &n)` hands `scanf` the address of `n` so that it can store into it; the array functions of Chapter 3 …". Or point at something Chapter 1 really did: "`__builtin_add_overflow(a, b, &w)` in [§1.3.3](01-fundamentals.md#133-overflow) received the address of `w` so that it could store the result".
Verified: `grep -n scanf 01-fundamentals.md main.c` returns nothing; §1.3.3 Example 1.23 contains `__builtin_add_overflow(INT_MAX, 1, &w)`.

## 06-structs-enums-unions.md

No findings. Checked: GCC 13 -O2 output for `alias` (with and without -fno-strict-aliasing), `sid` (`mov eax, DWORD PTR 40[rsp]`) and `load_le32` (one `mov`), all compiled here and identical to the text; Example 6.14 brute-forced (16 orders at 16 bytes, 92 at 24, 12 at 32), and the hand count 2 × 8 is right; layouts in Ex 6.12/6.13/6.15 and Exercises 6.13–6.18; straddle counts and 64 × 15 = 960; union sizes; 0x02000001 = 33554433; float decodings; the Newton-step error expansion 1 − 3e²/2 − e³/2, 1.5·0.03432² ≈ 0.00177, 1158 samples, and Lomont's 0.00175228. C11 §§6.2.3p1, 6.2.5p20/p28, 6.2.6.1p4/p6/p7, 6.2.8p1/p4, 6.3.2.3p7, 6.5p6/p7, 6.5.2.3p3/p4 + fn 95, 6.5.2.5, 6.5.3.4p4, 6.5.9p2, 6.5.16.1, 6.7.2p5, 6.7.2.1p3/p9–11/p13/p15/p16/p17/p18, 6.7.2.2p2/p3/p4, 6.7.2.3p4, 6.7.9p6/p10/p17/p19, 6.7.10, 6.8.4.2, 7.19p2/p3, 7.20.1.1, 7.22.3p1 correct. Every callback into this chapter from Ch. 3, 4, 5, 7, 8, 9, 10, 11, 12 says what the target section says.

## 00-introduction.md

I checked every figure the Introduction quotes against the chapter that derives it: 32-byte list node, `x + 1 > x` → 1, 24 vs 16 bytes, 100 → 112-byte chunk, 76×, `3, 2, 1`, `-1 < 0u`, ε = 2⁻⁵², 1 ulp, 1.6 μs / 220 s, six register arguments, Lamé n − 1, F(92)/20!, 9592, sizeof 40 vs 8, 4,004,001 vs 2001, (AB)ᵀ = BᵀAᵀ, σxσy = iσz, 4/8/48-byte steps, `pair.x + 4`, Student 48 + 4 padding, TaggedValue 16, 0.175%, 3744/3600, 19 reallocations, 1.05/2.10/31,249.5, 4-byte wrapped request, djb2 and 33 ≡ 1 (mod 16), heights 1023/24/10, 17 vs 16, 2563, INT_MIN − 1, 48-byte dump with `e9 03 00 00`, 44-byte format, 65,536 words, MAX(i++, j) = 6 with i = 7, (1 + h²) and 20,959, h²/4, −1294967296, ~2,400 lines of main.c (2410), "All chapters completed successfully." (main.c:2408), "73 checks, 0 failed" (ran ./theory_examples), three bugs found (THEORY.md:60 counts two plus the array_reverse fix at :421). Two figures disagree with their chapters (C-11, C-12). The structural claims and the citation convention are entries C-13 and C-14.

### C-11  [2 numbers] [severity: error] [confidence: high]
File: 00-introduction.md, roadmap, Chapter 2 paragraph (line 188)
Text: "exponentiation by squaring computes `2⁶²` with 10 multiplications where `int_power` uses 62"
Problem: Chapter 2 gives 9 (§2.4.3: "For `n = 62 = 111110₂` that is `5 + 5 − 1 = 9`", Example 2.27 row `62  5  4  9`). It mentions 10 only as the count of a loop that also does the trivial `1 · x²`. (This is the known item from the brief.)
Fix: "computes `2⁶²` with 9 multiplications where `int_power` uses 62"
Verified: ⌊log₂ 62⌋ + popcount(62) − 1 = 5 + 5 − 1 = 9; Example 2.27 output in out02.txt.

### C-12  [2 numbers] [severity: imprecise] [confidence: high]
File: 00-introduction.md, roadmap, Chapter 11 paragraph (line 260)
Text: "the FFT matches a direct transform to `2.7×10⁻¹⁴` and obeys Parseval's theorem"
Problem: The roadmap promises that "the chapter named derives" each number, but Chapter 11 deliberately does not print or check this figure. Its FFT computes each twiddle factor directly (unlike THEORY's `wk *= w`). Example 11.29 prints only "max error below 1e-13", and the text says "(THEORY.md printed `2.66e-14`; the digits depend on rounding), so only the bound is printed". 2.66e-14 is theory_examples' figure for a different implementation.
Fix: "the FFT matches a direct transform to better than 10⁻¹³ and obeys Parseval's theorem"
Verified: Example 11.29 in out11.txt; ./theory_examples prints "FFT vs naive DFT max error 2.66e-14"; ch11 §11.4.2 text.

### C-13  [4 consistency] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "How the book is organised" (line 146)
Text: "**Exercises** are numbered **Exercise N.j.**, three to five at the end of every section."
Problem: §8.2.1 "The Array-Backed Stack" has only two exercises (8.10, 8.11). Every other section has 3–5.
Fix: Either add a third exercise to §8.2.1, or write "two to five".
Verified: counted `**Exercise N.j.**` per `###` section in all twelve chapters (script output: only "2 ### 8.2.1").

### C-14  [4 consistency / cross-reference] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "How the book is organised" (line 137), against Chapters 6 and 7
Text: "Such references are always links, which become page numbers in print; references to the C standard are plain text introduced by "C11", so the two never collide."
Problem: Many book-section references are plain text, and many C-standard references lack the "C11" prefix, so the two do collide. Bare book references that are also valid C11 section numbers, read next to bare C11 citations:
 - 06 l.269 "§6.2 derives the offsets", l.523/653 "(§6.2)" (C11 §6.2 = Concepts);
 - 06 l.1242 "(§6.3.2)" (C11 §6.3.2 = Other operands);
 - 06 l.1496 "(§6.4.3)" (C11 §6.4.3 = Universal character names);
 - 06 l.1789 "footnote 95, §6.4.1" (C11 §6.4.1 = Keywords; the footnote is to C11 §6.5.2.3);
 - 07 l.354/442/564 "§7.4.2" (C11 §7.4.2 = character case mapping), l.982/1085 "§7.3.1" (C11 §7.3.1 = complex.h introduction), l.342 "§7.2.3".
 The same chapters cite the standard bare in the same way, e.g. 07 "(§7.22.3p1)", 06 "(§6.7.2.1p15)".
Fix: Turn these into links, e.g. `[§7.4.2](#742-amortized-cost-and-growth-policy)`, `[§6.2](#62-layout-alignment-offsets-and-padding)`, `[§6.4.3](#643-legal-type-punning)`, `[§6.4.1](#641-unions)`, `[§6.3.2](#632-enums-in-practice-switches-states-and-flags)`, `[§7.3.1](#731-glibcs-chunks-bins-and-arenas)`, `[§7.2.3](#723-sanitizers-and-valgrind)`. Optionally also soften the Introduction to "book references are links; references to the C standard are plain text".
Verified: grep of bare `§` in both files (line numbers above); C11 section titles from memory of N1570's table of contents.

## Language (all files), grouped

### C-15  [6 language] [severity: typo] [confidence: high]
Mixed -ise/-ize spelling. The book uses -ize overwhelmingly (initializ- 73×, optimiz- 37×, standardiz- 12×, amortiz- 19×). These -ise forms are the outliers:
- 00 l.120 "organised" → "organized"
- 01 l.28, 04 l.70, 08 l.29 "recognise" → "recognize"
- 04 l.976 "summarises" → "summarizes"
- 08 l.101 "initialise" → "initialize"; l.1074 "generalises" → "generalizes"; l.1699 "optimisation" → "optimization"
- 09 l.337 "optimiser" → "optimizer"; l.1649 "unoptimised" → "unoptimized"; l.1686 "optimised" → "optimized"
- 10 l.467 "initialise" → "initialize"; l.932 "uninitialised" → "uninitialized"
- 11 l.329 "parenthesise" → "parenthesize"; l.548 "generalises" → "generalizes"; l.1297 "standardises" → "standardizes"; l.1584 "amortised" → "amortized"
- 12 l.232 "over-generalising" → "over-generalizing"; l.401 "Parenthesising" → "Parenthesizing"; l.404 "parenthesise" → "parenthesize"; l.602 "standardised" → "standardized"; l.623/709/1303 "initialised" → "initialized"; l.711 "initialiser" → "initializer"; l.764 "initialiser" → "initializer"
(British "behaviour/neighbour/colour" is used consistently, so the house style is Oxford spelling: -ize with British -our.)
Verified: grep counts per file.

An automated scan (doubled words, odd backtick counts per paragraph) found nothing else. I saw no broken tables or garbled Markdown while reading.

