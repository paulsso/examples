# Proofreader A — notes (C Programming book)

## Summary

Read in full: 00-introduction.md and chapters 01–12 (all ~23,400 lines), plus site/BOOKS.md; skimmed THEORY.md, DOCUMENTATION.md, main.c. Built all twelve chNN.c programs and theory_examples.c with the book flags in my scratch folder (all pass), and compiled small test programs (GCC 13.3, Clang 18.1) for the claims about code generation and diagnostics.

21 findings (A-1 … A-21):

| Category (primary) | Count | Entries |
|---|---|---|
| 1 C/computing/math | 7 | A-1, A-3, A-4, A-8, A-9, A-12, A-13 |
| 2 Numbers | 3 | A-14, A-16, A-20 |
| 3 Cross-references | 4 | A-5, A-11, A-18, A-21 |
| 4 Consistency | 3 | A-6, A-17, A-19 |
| 5 Citations | 3 | A-2, A-10, A-15 |
| 6 Language | 1 | A-7 |

Severity: error 5 (A-1, A-3, A-8, A-12, A-16); imprecise 14; typo 2 (A-7, A-10).
Confidence: high 14, medium 6 (A-2, A-13, A-14, A-15, A-19, A-21), low 1 (A-20).

Five most serious:
1. A-8 (Ch. 3 §3.4.2): says the `if (j > 0)` guard in `is_palindrome` is merely defensive "since j > i whenever it runs". False: for "a!" j reaches 0, and without the guard the loop reads past the string (ASan heap-buffer-overflow, reproduced).
2. A-3 (Ch. 2 §2.3.2 and Ex. 2.26, also Ex. 2.23 / A-4): "No pair of nonnegative ints makes gcd_rec go deeper" than 44 steps / depth 45. False: gcd_rec(F45, F46) needs 45 steps / depth 46, because the first step only swaps the arguments. Lamé's bound assumes a > b.
3. A-12 (Ch. 7 §7.4.2): "the exact bound is 3n + 2". The telescoped sum gives exactly 3n − 4 − Φₙ ≤ 3n − 4. The +2 reasoning goes the wrong way.
4. A-16 (Introduction): "2⁶² with 10 multiplications"; Chapter 2 derives and prints 9.
5. A-1 (Ch. 1 Ex. 1.20): the example `p & *p` does not compile (binary & on a pointer is a constraint violation), so it cannot illustrate dereferencing a null pointer.


## Chapter 1 — 01-fundamentals.md

### A-1  [1 C/computing] [severity: error] [confidence: high]
File: 01-fundamentals.md, Exercise 1.20 answer (line ~971)
Text: "`p & *p` dereferences a null `p` that `p && *p` would protect."
Problem: `p & *p` with a pointer `p` does not compile: the operands of binary `&` must have integer type (C11 §6.5.10p2, a constraint). GCC 13: "invalid operands to binary & (have 'int *' and 'int')". So it cannot "dereference a null p"; the example does not illustrate the point.
Fix: "`(p != NULL) & (*p > 0)` dereferences a null `p` that `p != NULL && *p > 0` would protect."
Verified: compiled `int f(int *p){ return p & *p; }` with gcc -std=c11: hard error.

### A-2  [5 citations / 4 consistency] [severity: imprecise] [confidence: medium]
File: 01-fundamentals.md, Further reading (line ~1916) vs 00-introduction.md Further reading (line ~508)
Text: "ISO/IEC 9899:2011, *Programming Languages — C*"
Problem: The Introduction gives the official title "*Information technology — Programming languages — C*"; Chapter 1 shortens it and capitalises "Languages". The two entries will merge into one bibliography item only if they agree.
Fix: "ISO/IEC 9899:2011, *Information technology — Programming languages — C*, International Organization for Standardization, 2011. …"
Verified: compared both entries; the official ISO title is "Information technology — Programming languages — C".

Checked and found correct in Ch. 1 (no entry): GCC 13 -O2 asm for unused_loop/two_stores/plus_one_greater and `if (x+1<x)` → return 0 (compiled); "GCC keeps the loop, unrolled twice" and "Clang 18 uses mul, no loop" (both compiled locally, clang 18.1.3); all C11 § numbers cited (5.1.2.3p2/p3/p6, 5.1.2.4p25, 6.7.3p7, 6.5.3.4p4, 6.4.4.4p10, 5.2.1p3, 6.4.4.1p5, 7.21.6.1p9, 6.5.5p6, 6.5.8p6, 6.3.1.1p2, 6.3.1.3p2/p3, 6.3.1.4p1, 6.2.5p8/p9, 6.5p2/p5, 6.4.5p6, 6.8.4.1p2/p3, 7.22.6.1); Ex. 1.19, 1.21, 1.25–1.27, 1.31, 1.34, 1.41, 1.42 (recomputed in Python: 5.00003807246685e-07 / 4.999999999998749e-07); clock drift 1.6 µs / 220 s matches output.

## Chapter 2 — 02-functions.md

### A-3  [1 C/computing (math)] [severity: error] [confidence: high]
File: 02-functions.md, §2.3.2 after Example 2.21 (line ~1307), table (line ~1314), Exercise 2.26 (line ~1522–1528)
Text: "No pair of nonnegative `int`s makes `gcd_rec` go deeper, at any optimization level" / "`O(log b)`, at most 45 for `int`" / "why is that the most any pair of nonnegative `int`s can need? … A pair needing 45 steps must be at least `(F(47), F(46))`"
Problem: Lamé's bound (a ≥ F(k+2), b ≥ F(k+1)) is for a > b. With the arguments swapped, the first step only exchanges them: gcd_rec(F(45), F(46)) = gcd_rec(1134903170, 1836311903) takes 45 steps and nests 46 calls, deeper than the claimed maximum of 44 steps / depth 45. Both arguments are valid nonnegative ints.
Fix: Either restrict the claim to `a ≥ b` ("No pair with `a ≥ b ≥ 0` …; with `a < b` one extra swapping step makes it 45 steps, depth 46"), or change the numbers to "at most 45 steps, depth 46". In Ex. 2.26: "… is the most any pair `a ≥ b ≥ 0` of `int`s can need? (With `a < b` the first step only swaps the arguments, so one more step is possible.)"
Verified: Python Euclid loop counting calls: depth(F46,F45)=45, depth(F45,F46)=46; similarly depth(F93,F92)=92 but depth(F92,F93)=93.

### A-4  [1 math] [severity: imprecise] [confidence: high]
File: 02-functions.md, Exercise 2.23 answer (line ~1337–1339)
Text: "the worst pair is `(F(93), F(92))`, which takes 91 steps and so 92 nested calls"
Problem: Same swap issue as A-3: `(F(92), F(93))` takes 92 steps / 93 nested calls for unsigned long long.
Fix: "the worst pair with `a ≥ b` is `(F(93), F(92))`, 91 steps and 92 nested calls; the swapped pair `(F(92), F(93))` adds one swapping step."
Verified: same Python script (depth 92 vs 93).

### A-5  [3 cross-reference] [severity: imprecise] [confidence: high]
File: 02-functions.md, after Example 2.20 (line ~1279–1281)
Text: "Summing small terms first is generally more accurate for positive series, as [§1.5.2](01-fundamentals.md#152-cancellation-and-accumulation) explains."
Problem: §1.5.2 never discusses summation order. It covers catastrophic cancellation, the (n−1)u·Σ|xᵢ| bound and Kahan summation; "small terms first" appears nowhere in Chapter 1 (grep).
Fix: "Summing small terms first is generally more accurate for positive series (Higham 2002, §4.2); [§1.5.2](…) gives the error bound of naive summation and Kahan's cure." Or drop the "as §1.5.2 explains".
Verified: read §1.5.2 in full; grep for "small"/"order" in 01-fundamentals.md.

### A-6  [4 consistency / 5 citation] [severity: imprecise] [confidence: high]
File: 02-functions.md, Further reading (line ~1964)
Text: "R. C. Seacord, *Effective C: An Introduction to Professional C Programming*, No Starch Press, 2020."
Problem: The Introduction and Chapter 1 cite the 2nd edition (2024) as "*Effective C*, 2nd ed., No Starch Press, 2024". The merged bibliography will list two Seacord entries. (2020 is the correct year of the 1st edition, so neither is wrong in itself.)
Fix: Use the same entry as the Introduction: "R. C. Seacord, *Effective C*, 2nd ed., No Starch Press, 2024."
Verified: compared the Further reading lists of 00, 01, 02.

### A-7  [6 language] [severity: typo] [confidence: high]
File: 02-functions.md — cross-reference wording
- Self-references are written "[Section 2.2.2](…)", "[Section 2.3.1](…)", "[Section 2.4.1](…)" (lines ~346, 564, 608, 620, 672, 727, 771, 1121, 1299, 1403, 1623), while the rest of the book and the Introduction ("A reference such as §5.2…") use "§". → write "§2.2.2", "§2.3.1", etc.

Checked and found correct (no entry): fib call count 2F(n+1)−1 and memo count 2n−1; Ex. 2.13, 2.16, 2.17, 2.27, 2.33, 2.35, 2.36; stack-alignment table (Ex. 2.18) by hand; Lamé n−1 steps; log_φ10 = 4.785; exponentiation counts (62 → 9, 1000 → 14, 92 → 9); trial-division count 23170; sieve ratios 3.9/7.5 and "within 6%"; C11 § numbers.

## Chapter 3 — 03-arrays-strings.md

### A-8  [1 C/computing] [severity: error] [confidence: high]
File: 03-arrays-strings.md, §3.4.2 "Palindromes with Skipping" (line ~1740–1743)
Text: "the `if (j > 0)` guard is defensive, since `j > i` whenever it runs."
Problem: False. The inner skip loops can bring `j` down to `i`, and `i` can be 0. For `"a!"`: i = 0, j = 1; the second inner loop moves j to 0 (= i); s[0] is compared with itself; then `i++` makes i = 1 and the guard sees j == 0. Without the guard `j--` wraps to SIZE_MAX, the loop continues, and the first inner loop reads past the terminator. So the guard is load-bearing, not defensive.
Fix: "… the inner `i < j` tests stop the pointers crossing; the empty string returns `true` before `j` could wrap, and the `if (j > 0)` guard is needed: for `"a!"` the skip loop brings `j` down to 0, and an unguarded `j--` would wrap to `SIZE_MAX` and send `i` past the terminator."
Verified: copied main.c's is_palindrome without the guard, ran on a heap copy of "a!" under ASan: heap-buffer-overflow READ at the `s[i]` skip loop.

Language (03-arrays-strings.md): no typos found. Internal references are often plain text without a link ("Section 3.2.2 shows…" l.~113, "Section 3.3.1" l.~135, "Section 3.1.3", "Section 3.4.2", "Section 3.3.3", …), unlike the "§N.k.m" links required by site/BOOKS.md; low priority.

Checked and found correct (no entry): Ex. 3.1 sizes; Example 3.6 bit counts (8589934588 between 2^32 and 2^33; 30 spare bits); GCC 13 -Wstringop-overflow "accessing 40 bytes in a region of size 20" (compiled); `sizeof (char *)"abc"` is a syntax error (grammar); strlen-in-condition (n+1)² and Schlemiel L·k(k−1)/2+k (Ex. 3.25, 3.26); Ritchie 1993 BCPL/B quotation; C11 § numbers (6.2.5p20, 6.7.9p10/14/17/21, 6.3.2.1p1/p3, 6.5.2.1p2, 6.7.6.3p7, 6.5.9p2, 7.1.1p1, 6.4.5p6/p7, 7.24.4p1, 7.24.5.2p2, 7.24.1p2, 7.4p1); UTF-8 counts.

## Chapter 4 — 04-matrices.md

No errors found. (The Seacord 2020 entry in Further reading, line ~1775, is the same inconsistency as A-6.)

Checked and found correct (no entry): all hand products (Ex. 4.10, 4.11 buggy a·bᵀ, 4.12 b·a and "only (1,0) agrees", 4.13), Ex. 4.14 in-place transpose result, Ex. 4.15 row 0 = 4 9 16, Ex. 4.17, Ex. 4.18 stack table (1023²·8 = 8372232, 16376 spare), Ex. 4.26 (n = 362), 4.28, 4.32 (b = 45), 4.33; cache-line table 1.125 vs 0.25; roofline table and I = b/8 derivation; Pauli products and Ex. 4.35 entry; bit-identical ijk/ikj argument (GCC -std=c11 implies -ffp-contract=off); C11 § numbers (6.5.2.1p3, 6.7.9p6/17/20/21/22, 6.7.6.2p1/p4/p5/p6, 6.5.9p6, 6.3.2.3p7, 6.7.3p9/p10, 6.5.16.1p1, 6.7.2.1p17, 6.10.8.3, 6.5.3p1, 6.2.5p13, 7.3.1p4); N2607; citations (Williams et al. 2009, Goto & van de Geijn 2008, Golub & Van Loan 2013, Sakurai & Napolitano 2011).

## Chapter 5 — 05-pointers.md

### A-9  [1 / 3 accuracy of a claim about the course code] [severity: imprecise] [confidence: high]
File: 05-pointers.md, §5.1.2 after Example 5.4 (line ~328–330)
Text: "Chapter 9's `bubble_sort` and `selection_sort` call `swap(&arr[i], &arr[i + 1])`"
Problem: Only `bubble_sort` calls `swap(&arr[i], &arr[i + 1])` (main.c line 1763). `selection_sort` calls `swap(&arr[i], &arr[min_index])` (main.c line 1784).
Fix: "Chapter 9's `bubble_sort` calls `swap(&arr[i], &arr[i + 1])` and `selection_sort` calls `swap(&arr[i], &arr[min_index])`, which works because …"
Verified: grep 'swap(&' main.c.

### A-10  [4 consistency / 5 citation] [severity: typo] [confidence: high]
File: 05-pointers.md, Further reading (line ~1940); same in 01-fundamentals.md (A-2)
Text: "ISO/IEC 9899:2011, *Programming Languages — C*, ISO, 2011."
Problem: Title differs from the Introduction's (correct) "*Information technology — Programming languages — C*"; the merged bibliography will show variants.
Fix: use the Introduction's entry verbatim.
Verified: compared entries.

Checked and found correct (no entry): Ex. 5.3, 5.13, 5.18, 5.21–5.24, 5.35, 5.36, 5.41; Example 5.22 memmove/forward-copy strings by hand; Example 5.20 aliasing values; the backward-loop analysis (`p-- > a` forms a−1); `_Generic` dropping top-level qualifiers; C11 § numbers (3.15, 6.2.6.1p2, 6.5.3.2p3/p4, 7.21.6.1p8, 6.2.5p20/p28, 6.5.6p7/p8/p9, 6.5.2.2p4, 6.5.5p5/p6, 6.3.2.3p1/p2/p3/p5/p6/p7/p8, 7.19p3, 6.5.3.3p5, 6.2.4p2, 6.4.5p6/p7, 7.22.1.4, 7.22.3.3p2, 6.5.9p6, 6.5.8p5, 7.20.1.4p1, 6.7.3.1, 6.7.3p6, 7.24.2.1p2, 7.24.2.2, 6.3.2.1p4, 6.5.2.2p1, 7.22.5.2, J.5.7); Memarian et al. POPL 2019 author list; TS 6010.

## Chapter 6 — 06-structs-enums-unions.md

### A-11  [3 cross-reference] [severity: imprecise] [confidence: high]
File: 06-structs-enums-unions.md, lines ~99, 259, 269, 523, 653, 1242, 1496, 1789
Text: "(§6.1.4)", "§6.1.3 shows", "(§6.2 derives the offsets)", "(§6.2) have unspecified values (§6.2.6.1p6)", "(§6.2).", "gets compiler warnings (§6.3.2)", "`1.0f` is `0x3f800000` (§6.4.3)", "(footnote 95, §6.4.1)"
Problem: These are references to the book's own §6.x sections, written as bare unlinked "§6.x". In Chapter 6 they are indistinguishable from the C11 citations that surround them in the same style (§6.2.6.1p6, §6.3.2.1p1 …), and several name real C11 clauses with different content (C11 §6.2 Concepts, §6.3.2 Other operands, §6.4.3 Universal character names, §6.4.1 Keywords). The worst case is l.~1789: "(footnote 95, §6.4.1)" reads as "C11 footnote 95 of §6.4.1"; footnote 95 belongs to C11 §6.5.2.3p3. The Introduction promises that book references "are always links" and standard references are introduced by "C11", "so the two never collide"; here they do.
Fix: Make each a link: "[§6.2](#62-layout-alignment-offsets-and-padding)", "[§6.1.4](#614-self-referential-and-flexible-structs)", "[§6.1.3](#613-structs-as-values)", "[§6.3.2](#632-enums-in-practice-switches-states-and-flags)", "[§6.4.3](#643-legal-type-punning)", and at l.~1789 "(C11 footnote 95; see [§6.4.1](#641-unions))".
Verified: grep of unlinked "§6.x" in the chapter; compared with the C11 table of contents.

Checked and found correct (no entry): all layout numbers (Ex. 6.12–6.16, Exercises 6.13, 6.16–6.19, 6.28); the hand count of 16 optimal orders out of 120 (double at 0 or 8 × 2 int positions × 2 short positions × 2 char orders) and the 32-byte worst order; `sid` → `mov eax, DWORD PTR 40[rsp]` and the strict-aliasing asm (compiled with GCC 13); Newton expansion 1 − 3e²/2 − e³/2; 1158 samples = ⌈ln 10⁵ / ln 1.01⌉; 0.175 % vs Lomont 0.00175228; Ex. 6.32 (33554433), 6.35, 6.36 argument; C11 § numbers (6.2.3p1, 6.7.9p6/10/17/19, 6.5.2.5, 6.5.2.3p3/p4, 6.5.9p2, 6.2.6.1p4/p6/p7, 6.7.2.3p4, 6.7.2.1p3/p9–11/p13/p15–p18, 6.2.8p1/p4, 7.19p2/p3, 7.22.3p1, 7.22.3.1, 6.7.5, 6.7.10, 6.7.2.2p2–p4, 6.7.2p5, 6.5p6/p7, 7.20.1.1, footnote 95).

## Chapter 7 — 07-dynamic-memory.md

### A-12  [1 math] [severity: error] [confidence: high]
File: 07-dynamic-memory.md, §7.4.2 "Counting Copies and the Potential Function" (line ~1789–1793)
Text: "The first push is the exception: it grows the empty vector to capacity 4 with no copies, and `Φ` drops from 0 to −2, so the exact bound is `3n + 2`."
Problem: The telescoped sum gives the exact total, and it is below 3n, not 3n + 2. Amortized costs are −1 for push 1 and 3 for every later push, so Σ amortized = 3n − 4, and actual = Σ amortized + Φ₀ − Φₙ = 3n − 4 − Φₙ. Since Φₙ ≥ 0 for n ≥ 2, the actual cost is at most 3n − 4 (n = 1 costs 1). A first push whose amortized cost is −1 (below 3) can only lower the total, so it cannot be why the bound goes up. 3n + 2 is true but not tight, and calling it "exact" is wrong. Example 7.32's own numbers confirm it: 3·10⁶ − 4 − 951424 = 2048572.
Fix: "The first push is the exception: it grows the empty vector to capacity 4 with no copies, `Φ` drops from 0 to −2, and its amortized cost is −1. Summing, the total actual cost is exactly `3n − 4 − Φ_n`, so `n ≥ 2` pushes cost at most `3n − 4`." Example 7.32's output line "<= 3n + 2 = 3000002" would then become "<= 3n - 4 = 2999996" (ch07.c output and check; editors' decision).
Verified: algebra above; numbers checked against Example 7.32 (−1 + 3(n−1) − 951424 = 2048572 = 3n − 4 − Φₙ).

### A-13  [1 C11 citation] [severity: imprecise] [confidence: medium]
File: 07-dynamic-memory.md, §7.4.1 "The realloc Temporary" (line ~1656–1657)
Text: "If `realloc` fails, it returns `NULL` and leaves the old block alive (§7.22.3.5p4)"
Problem: In C11, "the old object is not deallocated and its value is unchanged" is §7.22.3.5p3. p4 is the Returns paragraph (null pointer on failure).
Fix: "(§7.22.3.5p3–4)".
Verified: C11/N1570 §7.22.3.5 paragraph structure (p2 description, p3 null ptr / failure keeps old object, p4 Returns).

Checked and found correct (no entry): glibc chunk formula and every number in Examples 7.18–7.23 and Exercises 7.24–7.27 (recomputed by hand: 112, 200704 = 49 pages, 200688, 200016/200008, bins 0/1/5/61/63, 303104/303088, bin 30); ASan shadow addresses (Ex. 7.16, 7.22); toy allocator offsets (16/144/368, 3600, 32-byte remainder, 3744 free / 3600 largest, 22 bytes internal); IntVector counts (19 reallocations, 1048572 copies, Ex. 7.31, 7.34, 7.35); golden-ratio table (8.125 ≥ 7.594 at k = 5; 43.073 ≥ 42.950 at k = 8; 4+6+9 = 19) and Ex. 7.36 limit; 2⁶³+1 wrap to 4; tcache 64 bins 32–1040, fastbin 128, 32 MiB threshold cap, 8 arenas/core.

## Chapter 8 — 08-data-structures.md

### A-14  [2 numbers / clarity] [severity: imprecise] [confidence: medium]
File: 08-data-structures.md, Example 8.11 (line ~670–685)
Text: "`check_brackets` … returns the index of the first offending character, with a reason" / output "((x)  opener never closed at index 4"
Problem: For an unclosed opener `check_brackets` returns `strlen(s)` (ch08.c line 289), not the index of an offending character. Index 4 is one past the end of "((x)", while the unclosed opener is at index 0. The prose doesn't say this, so the output looks wrong.
Fix: "… returns the index of the first offending character, or the string's length when an opener is never closed, with a reason".
Verified: read ch08.c lines 271–289.

Checked and found correct (no entry): push_back steps (n−1)(n−2)/2 and Ex. 8.7 (4,999,850,001); chunk prices (8×); Example 8.12 ring trace; 3815 = 476·8 + 7; free-running counter numbers (Ex. 8.16, 8.15) and 2³² mod 10 = 6; SPSC sum and 3125 wraps; moving-average gain 0.6407, 0.6407·cos(π/16) = 0.6284, Ex. 8.18 (0.6472), CIC 195 wraps, Ex. 8.19; cache-line counts (Ex. 8.20, 8.21, 8.22); naive-shuffle counts 4 5 5 5 4 4 and Ex. 8.24 proof; 76× = 116.10/1.53 and "about 40×" = 116.10/2.99; AoS/SoA and container_of offset 24; random-BST mean depth 11.03 (H₁₀₂₃ computed), height formula 26.1, perfect-tree mean depth 8194/1023; macro call recurrences 3·2ⁿ−2 and (3^{h+1}−1)/2 and all table entries; 309 digits; djb2 residues (mod 16, 32, 17 alternating sums = 7) and Ex. 8.36; probe formulas and m·e^{−4} = 18.8; citations (Hogenauer 1981, Devroye 1986, Reed 2003).
Note: §8.2.1 has only two exercises (8.10, 8.11), against the Introduction's "three to five at the end of every section" (see A-17).

## Chapter 9 — 09-algorithms.md

### A-15  [5 citation] [severity: imprecise] [confidence: medium]
File: 09-algorithms.md, §9.1.2 "Sorted Input and the Half-Open Range" (line ~251–252)
Text: "Knuth (1998) records that binary search was first published in 1946, but the first version without bugs only in 1962."
Problem: "1962" is Bentley's figure (*Programming Pearls*, column 4: "the first binary search that works correctly for all values of n did not appear until 1962", i.e. Bottenbruch). As I recall, Knuth's own history in Vol. 3 §6.2.1 credits D. H. Lehmer (1960) with the first published version that works for every N and gives Bottenbruch's 1962 paper as a later variant. Attributing "1962" to Knuth (1998) is therefore probably a misattribution.
Fix: "Bentley (2000) notes that binary search was first published in 1946, but the first version that works for every n only in 1962." Or keep Knuth and write "… only in 1960 (Lehmer)".
Verified: from memory of Bentley and Knuth (and Wikipedia's binary-search history, which cites Knuth 1998 for Lehmer 1960); could not check the printed page. Confidence medium.

Checked and found correct (no entry): Example 9.3 trace and Ex. 9.5; worst-case probes ⌊log₂ n⌋+1 (Ex. 9.4); overflow numbers (−794,967,296 → −397,483,648; unsigned 1,352,516,352); lower/upper bounds (Ex. 9.7, 9.10); bubble/selection/insertion counts (Ex. 9.9, 9.12, 9.13, 9.15, 9.19, 9.20); inversion statistics (2475, σ = 167.9, z = 0.52; 16.333; Ex. 9.21 σ = 5274.4); merge copies 672 and comparisons 316/356 on sorted/reversed n = 100 (Python re-implementation); W(n) formulas, (n/2)lg n = 5120, worst 9217, expected 8947.15 (constant 1.2645 recomputed); Ex. 9.23 (bottom-up n = 5 → 9 vs 8), 9.25 (⌈log₂ 1000!⌉ = 8530, W = 8977); table of Example 9.24 (all four columns recomputed by hand, including F(n) = Σ⌈log₂(3k/4)⌉ and S(12) = 30); Ex. 9.29–9.31 (15.28 vs 15.30); wrapped x−y cycle; 12619/10⁵ ≈ 1/8; hybrid calls 2n/c − 1; C11 § numbers (6.5.6p8/p9, 7.22.5p2/p4, 7.22.5.1p2, 7.22.5.2p4, 6.5.13p4, 6.5.8p6, 6.3.2.3p7/p8, 4p2, 6.5p5, 6.2.5p9, 6.3.1.3p3).

## Chapter 10 — 10-file-io.md

### A-21  [3 cross-reference] [severity: imprecise] [confidence: medium]
File: 10-file-io.md, §10.4.2 "Encoding Values with Shifts" (line ~1535–1536)
Text: "(a pointer cast would break the aliasing rules of [§6.4.3](06-structs-enums-unions.md#643-legal-type-punning))"
Problem: The aliasing rules are stated in §6.4.2 "Effective Type and Strict Aliasing". §6.4.3 is "Legal Type Punning", which gives the alternatives, `memcpy` among them.
Fix: "(a pointer cast would break the aliasing rules of [§6.4.2](06-structs-enums-unions.md#642-effective-type-and-strict-aliasing); [§6.4.3](…) lists the legal routes)".
Verified: read Chapter 6 §6.4.2/§6.4.3.

(Further reading l.~1736: same ISO-title variant as A-2/A-10.)

Checked and found correct (no entry): line lengths 26/27/34/23 → 114 and 90 bytes; Ex. 10.1 (118), 10.4, 10.7, 10.11, 10.13 (16 doublings); fgets pieces of Example 10.10; read_line six doublings; fscanf out-of-step trace; buffering counts (4/10/200; 269 = ⌈1100000/4096⌉; 372×; Ex. 10.21 = 16; Ex. 10.22 = 135); squares 1369/1296/1444 and position 152; byte dumps of 1001 and 3.85 (0x400ecccccccccccd); 0xe9030000 ≈ 3.9 billion; Ex. 10.26–10.28 (44-byte big-endian layout, 24/16, 8.3 %); header bytes "CSTU"; Ex. 10.31 (188,978,560,992 bytes; 97,612,894 × 44 = 2³² + 40); C11 § numbers (7.21.2p2/p3, 7.21.3p3/p4/p5/p7, 7.21.5.1–7.21.5.3p5–p7, 7.21.5.6, 7.5p3, 7.24.6.2, 7.21.10.1–4, 7.21.4.2–4, 7.21.7.1p3, 7.21.7.2p3, 7.21.8.1p2, 7.21.8.2, 7.21.9.2p4/p5, 7.21.9.4/5, 7.21.6.2p10, 7.22.4.4/5, 6.5.7p4, 5.2.4.2.2); glibc ≥ 2.28 sticky-EOF fix; citations (Pillai et al. OSDI 2014, RFC 8949, APUE 3rd ed. 2013).

## Chapter 11 — 11-bit-manipulation.md

No errors found.

Checked and found correct (no entry): GCC 13 warning text for `~c == 0xF0` (-Wsign-compare), `__builtin_popcount` → `call __popcountdi2` without -mpopcnt, safe rotate → single `rol` (all compiled); Examples 11.1–11.30 values by hand (0xABCD = 43981; RGB565 0xFC08/0xFFE8 and bit-field 0x441F; Fenwick sums 35/51/7 and index walks; ctz/clz of 0x58; Kernighan vs shift-loop mean 15.000015 and the Σ(k+1)2ᵏ identity; SWAR stages of 0xDEADBEEF; reverse32(0x12345678) = 0x1E6A2C48; bit-reversal table, 4 fixed points/6 swaps; two-tone DFT coefficients −8i/4; Parseval 10; butterfly table incl. 682.7 and 104857.6); Exercises 11.1–11.33; 2²⁰ samples ≈ 23.8 s of CD audio; C11 § numbers (6.2.6.2p2, 6.5.3.3p4, 6.5.10–12, 6.5.7p3–p5, 6.3.1.2, 6.3.1.3p2/p3, 6.5.3.2p1, 6.7.2.1p11, 6.7.2p5); citations (Wegner 1960, Fenwick 1994, Cooley–Tukey 1965, Warren 2012, Knuth 4A 2011, Ritchie 1993 on & precedence). The Introduction's FFT figure 2.7×10⁻¹⁴ is printed by theory_examples ("2.66e-14"); ch11.c prints only "below 1e-13" (see the Introduction list).

## Chapter 12 — 12-advanced-topics.md

No errors found.

Checked and found correct (no entry): log_msg length 52; Ex. 12.3 (snprintf truncation → "red", 1), 12.4 (144), 12.7, 12.8, 12.9 (88,573 vs 2,047), 12.14 (GCC prints 6 5 4), 12.16, 12.19 (7, 28); macro call recurrence 3·2ⁿ − 2 and 3.3×10¹² at n = 40; generic insertion-sort count 16 + 7 − 2 = 21; generic_swap with the wrong size (only the low halves swap, about 2×10⁻⁷ relative error); vtable sizes 8/16/24 and 16024/32000; Euler (1 + h²) algebra and 1.01¹⁰⁰⁰ = 20959.16; one-step matrices and determinants; shadow invariants x² + v² − hxv and (1 − h²/4)x² + v² (verified numerically); the bounds (h/2)/(1 − h/2) = 0.0526316, −0.047619, h²/4; RK4 |R(ih)|² = 1 − h⁶/72 + h⁸/576 (expanded by hand) and the first-order loss 1.3889×10⁻⁵; Ex. 12.28 (146.49 vs 147.41); pendulum energy 1.80; ratios 221×, 15.84×, 4.5×10⁶ steps; Yoshida weights and 16.09 ≈ 2⁴; Ex. 12.32 (×4 time, ×8 steps); C11 § numbers (7.16.1.1p2, 7.16.1.3, 6.5.2.2p6–7, 7.21.6.1p7/p9, 6.10.3.1, 6.5.15p4/p5, 6.5.1.1p2, 6.7.4, 5.1.2p1, 6.7.9p4/p10, 5.1.2.4p25, 6.7.1, 6.7.2.4, 6.5.5p5/p6, 7.5p3, 7.22.1.4p8, 6.3.2.3p1/p7, 6.7.2.1p15, 6.7.3p6, 7.19p3); citations (Hanson 1996, GoF 1994, Hairer–Lubich–Wanner 2006, Yoshida 1990); POSIX.1-2024 qsort_r.

## Introduction — 00-introduction.md (checked against every chapter)

### A-16  [2 numbers / 4 consistency] [severity: error] [confidence: high]
File: 00-introduction.md, roadmap, Chapter 2 paragraph (line ~188)
Text: "exponentiation by squaring computes `2⁶²` with 10 multiplications where `int_power` uses 62"
Problem: Chapter 2 (§2.4.3, Example 2.27) derives and prints ⌊log₂ 62⌋ + popcount(62) − 1 = 5 + 5 − 1 = 9. A loop starting from result = 1 counts 10 only because of one trivial 1·x² product, which §2.4.3 explicitly sets aside. Chapter 2's own opening also says 9.
Fix: "… computes `2⁶²` with 9 multiplications where `int_power` uses 62".
Verified: read §2.4.3 and Example 2.27's output row "62  5  4  9  9"; recomputed.

### A-17  [4 consistency] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "How the book is organised" (line ~146)
Text: "**Exercises** are numbered **Exercise N.j.**, three to five at the end of every section."
Problem: §8.2.1 (08-data-structures.md) has only two exercises (8.10 and 8.11). Every other section has 3–5. (site/BOOKS.md requires "at least two", so the chapter is valid; the Introduction's claim is what's wrong.)
Fix: Either add a third exercise to §8.2.1 or write "two to five at the end of every section".
Verified: script counting `**Exercise N.j.**` per `### N.k.m` section in all twelve chapters (scratch: A-work/struct.py).

### A-18  [3 cross-reference] [severity: imprecise] [confidence: high]
File: 00-introduction.md, lines ~141–142 and ~351
Text: "a line such as `--- Example 6.3: padding inside Student`" / "a call such as `example("6.3", "padding inside Student")`"
Problem: The illustration uses a real example number with the wrong title. In Chapter 6 and ch06.c, Example 6.3 is "Dot, arrow and pointers to array elements" (ch06.c line 261). The padding of `Student` is Example 6.13, "The course's Student and TaggedValue". A reader who looks it up finds a different example.
Fix: Quote a real header, e.g. "`--- Example 6.13: The course's Student and TaggedValue`" and "`example("6.13", "The course's Student and TaggedValue")`".
Verified: grep of "padding inside" in the book and the examples (only the Introduction has it); ch06.c line 261.

### A-19  [4 consistency] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, "Dependencies between chapters" table (lines ~278–291)
Problem: Several rows contradict the chapters' own opening paragraphs and their links:
- Row 9 "Uses 3, 5, (2), (7)": Chapter 9's opening says it leans on "the `Student` struct from Chapter 6" and "the binary search tree of §8.4.1" (it links to 06 and 08).
- Row 10 "Uses 6, (3), (5)": Chapter 10's opening builds on "ownership (Chapter 7)". It links to 07, and has no link to 05.
- Row 11 "Uses 1, (4)": Chapter 11's opening "draws on … Chapter 1, … Chapter 6 … and … Chapter 10". It never links to Chapter 4.
- Row 12 "Uses 5, 6, (1), (2), (7), (8)": Chapter 12's opening lists "`qsort` from Chapter 9", and §12.4.1 builds on §9.4.1/§9.2.2. Correspondingly "9 … Used by (none)" and "10 … Used by (none)" are wrong (12 uses 9, 11 uses 10).
- Row 6 "Uses 5, (1)": Chapter 6's opening builds on "the calling convention of Chapter 2, the strings of Chapter 3".
Fix: Add (6), (8) to row 9; (7) to row 10; 6, (10) to row 11 and drop (4); (9) to row 12; (2), (3) to row 6; update the "Used by" column to match (9 → (12); 10 → (11)).
Verified: read each chapter's opening; listed cross-chapter link targets per chapter with grep. Classing a dependency as light or strong is a judgement call, hence medium confidence.

### A-20  [2 numbers] [severity: imprecise] [confidence: low]
File: 00-introduction.md, roadmap, Chapter 11 paragraph (line ~259–260)
Text: "the FFT matches a direct transform to `2.7×10⁻¹⁴`"
Problem: The roadmap says "Every number quoted is printed and checked by the course's programs, and the chapter named derives it". Chapter 11 prints only "max error below 1e-13". It mentions 2.66e-14 only as THEORY.md's printed value and says the digits depend on rounding. theory_examples prints 2.66e-14 but checks only "matches".
Fix: "the FFT matches a direct transform to within 10⁻¹³ (a few times 10⁻¹⁴)".
Verified: ch11 Example 11.29 text and output; ran theory_examples (line "FFT vs naive DFT max error 2.66e-14").

All other figures quoted in the Introduction were checked against the chapter that derives them and agree: 1.6 µs/220 s clock, 2⁻⁵², 1 ulp, Lamé n − 1, F(92)/20!, 9592 primes, sizeof 40 / 8, 4,004,001/2001, σ_xσ_y = iσ_z, p+1 = 4/8/48, Student 48 (4 padding), TaggedValue 16, 0.175 %, 3744/3600, 19 reallocations, 1.05/2.10/31,249.5, 4-byte wrapped request, 2³² wrap, djb2 mod 16, heights 1023/24/10, 17 vs 16 and 40,320, 2563, e9 03 00 00, 44 bytes, 65,536 words, MAX(i++, j) → 6 and i = 7, 1 + h² and 20,959, h²/4, 76×, 112-byte chunk, 24/16-byte structs, -1L < 1u on LP64/LLP64, (unsigned)3000000000 → −1294967296, `73 checks, 0 failed` (ran theory_examples), Makefile targets. Citations in the Introduction's list are correct.

