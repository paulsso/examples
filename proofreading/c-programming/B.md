# Proofreader B notes

## Summary

Read in order 12 → 01, then 00-introduction.md; every file read in full, plus site/BOOKS.md and the relevant parts of THEORY.md. All twelve chapter programs, theory_examples.c and main.c were compiled and run in B-work (outputs out01–out12.txt); no repository file was touched. 16 findings.

Counts by category (primary category):
- 1 C / standard / maths: 4 (B-1, B-2, B-7, B-9)
- 2 numbers: 2 (B-12, B-13)
- 3 cross-references and callbacks: 7 (B-4, B-5, B-6, B-10, B-11, B-14, B-16)
- 4 consistency: 1 (B-15; B-8 and B-14 also touch consistency)
- 5 citations: 1 (B-8)
- 6 language: 1 (B-3)

Counts by severity: error 3 (B-1, B-12, B-13); imprecise 12; typo 1 (B-3).
Confidence: high 7, medium 8, low 1 (B-6).

Five most serious:
1. B-1: Exercise 12.32 answer scales RK4's energy loss per unit time as h⁴ (factor 16). It goes as h⁵ (factor 32, re-run of Example 12.29 gives 31.7), so the crossover grows ~8× in time and ~16× in steps, not 4× and 8×.
2. B-12: Introduction says 2⁶² takes 10 multiplications by squaring; Chapter 2 derives and prints 9.
3. B-13: Introduction quotes the FFT error as 2.7×10⁻¹⁴, a figure Chapter 11 deliberately does not print or check (it prints only "below 1e-13").
4. B-14: Introduction promises that book references are links and standard references carry "C11"; Chapters 6 and 7 have unlinked book references (§6.2, §6.4.1, §6.4.3, §7.4.2, …) that read as C11 clauses, sometimes in the same sentence as a real C11 citation.
5. B-11: Chapter 2 says summing small terms first is more accurate "as §1.5.2 explains"; §1.5.2 never discusses summation order.

Language: an automated scan for repeated words and unbalanced backticks found nothing; no garbled Markdown or broken tables seen while reading. All 243 in-book links resolve and their "§N.k"/"Chapter N" wording matches the target heading.

## Chapter 12 — 12-advanced-topics.md

### B-1  [1 math] [severity: error] [confidence: high]
File: 12-advanced-topics.md, §12.5.3, Exercise 12.32 answer (line ~1880)
Text: "Verlet's bound falls by about 4 (O(h²)), RK4's loss per unit time by about 16 (O(h⁴)), so the crossover *time* grows about fourfold and, with twice as many steps per unit time, the step count about eightfold."
Problem: RK4's energy loss per step on this problem scales as h⁶ (the chapter itself derives h⁶/72 per step on the oscillator, §12.5.2), so the loss per unit time scales as h⁵ and falls by about 32 when h is halved, not 16. The crossover time therefore grows about 32/4 = 8-fold and the step count about 16-fold.
Fix: "Verlet's bound falls by about 4 (O(h²)), RK4's loss per unit time by about 32 (O(h⁵): its loss per step is O(h⁶), as on the oscillator), so the crossover *time* grows about eightfold and, with twice as many steps per unit time, the step count about sixteenfold."
Verified: Python re-run of Example 12.29's pendulum (amplitude 2.5, t = 1000): RK4 final dE/E = −1.956e-06 at h = 0.05 (matches the book) and −6.171e-08 at h = 0.025, ratio 31.7; Verlet max |dE/E| 4.375e-04 → 1.094e-04, ratio 4.00. Script B-work/pend.py.

### B-2  [1 C/library] [severity: imprecise] [confidence: medium]
File: 12-advanced-topics.md, §12.3.1 "Static Buffers and Reentrancy" (line ~771)
Text: "several old library functions return pointers into static buffers: `strerror`, `asctime`, `localtime`, `strtok`."
Problem: `strtok` does not return a pointer into a static buffer; it returns pointers into the caller's own string. It is non-reentrant because it keeps a hidden static *position* between calls (§7.24.5.8). Lumping it with the static-buffer functions misstates why.
Fix: "several old library functions return pointers into static buffers (`strerror`, `asctime`, `localtime`) or keep hidden static state between calls (`strtok`)."
Verified: C11 §7.24.5.8 (strtok saves a pointer for the next call; returns a pointer into s1).

### B-3  [6 notation] [severity: typo] [confidence: medium]
File: 12-advanced-topics.md, §12.5.2 "RK4: Accurate but Not Symplectic" (lines ~1705–1708)
Text: "multiplies `z` by `R(−ih) = …`, … and the energy by  |R(ih)|² = …"
Problem: the factor just defined is R(−ih); the display switches to R(ih). The two moduli are equal (complex conjugates), so the result is right, but the switch is unexplained. (Same in the program's printed label, which cannot be changed in the prose alone, so the minimal fix is in the sentence.)
Fix: "and the energy by |R(−ih)|² = |R(ih)|² = …" (or add "(the same as |R(ih)|², its conjugate)").
Verified: R(ih) = conj(R(−ih)) for real h.

## Chapter 11 — 11-bit-manipulation.md

### B-4  [3 callback/THEORY] [severity: imprecise] [confidence: medium]
File: 11-bit-manipulation.md, §11.1.3 "Shifting Signed Values" (line ~477)
Text: "Two cases follow that THEORY.md's summary omits: `−1 << 1` is undefined because the operand is negative, but so is `1 << 31`"
Problem: THEORY.md's Chapter 11 rules do state the first case ("Left-shifting a negative signed value is UB"). Only the second (`1 << 31`, a non-negative value whose product is not representable) is missing there. As written the sentence says THEORY.md omits both.
Fix: "Two cases follow. THEORY.md's summary names the first, `−1 << 1`, undefined because the operand is negative, but omits the second: `1 << 31` with a 32-bit `int` is undefined too, because `2³¹` does not fit."
Verified: read THEORY.md, Chapter 11 "Rules" paragraph (line ~1210).

No other errors found in Chapter 11: every worked number re-derived (0xABCD, RGB565 0xFC08/0xFFE8/0x441F, Fenwick sums, SWAR 0x9959699A…0x18120D07, Gray table, rev tables, FFT bins and Parseval 10, butterfly/ratio table, shift-loop mean 15.000015).

## Chapter 10 — 10-file-io.md

### B-5  [3 cross-reference] [severity: imprecise] [confidence: medium]
File: 10-file-io.md, §10.4.2 "Encoding Values with Shifts" (line ~1536)
Text: "a pointer cast would break the aliasing rules of [§6.4.3](06-structs-enums-unions.md#643-legal-type-punning)"
Problem: the aliasing rules (§6.5p7, effective type) are stated in §6.4.2 "Effective Type and Strict Aliasing"; §6.4.3 is "Legal Type Punning", the remedy (memcpy, unions). The callback names the wrong section for "the aliasing rules".
Fix: "a pointer cast would break the aliasing rules of [§6.4.2](06-structs-enums-unions.md#642-effective-type-and-strict-aliasing); [§6.4.3](06-structs-enums-unions.md#643-legal-type-punning) shows the legal routes"
Verified: read the headings and topics of 06-structs-enums-unions.md §6.4.2 ("The Rule of §6.5p7") and §6.4.3 ("Three Legal Routes").

### B-6  [3 cross-reference] [severity: imprecise] [confidence: low]
File: 10-file-io.md, §10.1.3 (line ~436) and §10.4.1 "Partial Records and Truncated Files" (line ~1448)
Text: "a write error such as a full disk first appears (Example 10.21)"; "a full disk (Example 10.21)"
Problem: Example 10.21 does not show a full disk; it provokes EFBIG with a file-size limit (RLIMIT_FSIZE). The full-disk case (ENOSPC on /dev/full) is only discussed in Exercise 10.23. A reader following the reference finds a different error.
Fix: "a write error such as a full disk or an exceeded size limit first appears (Example 10.21)"; and "a full disk or an exceeded size limit (Example 10.21)".
Verified: read Example 10.21 and Exercise 10.23.

Otherwise verified in Chapter 10: line lengths 26/27/34/23 → 114 and 90; 10,000 = 2·4096 + 1808; capacity doublings 6 and 16; 64-byte buffer write counts 4 and 16; ⌈1,100,000/4096⌉ = 269, /8192 = 135, ratio 372; 3.85 bit pattern 0x400ecccccccccccd; CSV 58 bytes; 44 × (2³² − 1) + 12 = 188,978,560,992; 97,612,894 × 44 = 2³² + 40; all C11 clause numbers cited.

## Chapter 9 — 09-algorithms.md

No findings. Re-derived: merge-sort copy/compare counts for n = 100 (672 copies, 316 sorted, 356 reversed, via the recurrences), expected random merge count for n = 1024 (8947.15) and Σ1/(2ʲ+1) → 1.2645, worst cases W(n) for n = 1..12, ⌈lg n!⌉ and Ford–Johnson F(n) = 0,1,3,5,7,10,13,16,19,22,26,30, inversion mean/SD for n = 8, 100, 1000, Ex 9.20 pass count, Ex 9.23 bottom-up n = 5 count, Ex 9.25 W(1000) = 8977 vs 8530, Ex 9.31 Stirling 15.28, Example 9.5 wrapped midpoints.

## Chapter 8 — 08-data-structures.md

No findings. Re-derived: push_back steps (n−1)(n−2)/2; glibc chunk formula values; Example 8.16 counters and 2³² mod 10 = 6; moving-average gains 0.6407/0.6284 (delay 3.5 samples), Ex 8.18 gain 0.6472; CIC 195 wraps; Fisher–Yates n = 3 counts 4/5/5/5/4/4; sum 2,145,386,496; measured ratios 76×, ~40×, ~2× against THEORY.md's 1.53/2.99/116.10; ParticleAoS 32, Task offset 24; random-BST mean depth 11.03, Devroye–Reed height 26.1 and 29.9, perfect-tree 8.01; macro-height counts 3070, 3,145,726, 40, 88,573 and the 309-digit count; djb2 mod 16/17 hand values (alternating sums 7, 7, −11), Ex 8.36 values; Poisson 18.8 and probe theory.

## Chapter 7 — 07-dynamic-memory.md

### B-7  [1 C11 citation] [severity: imprecise] [confidence: medium]
File: 07-dynamic-memory.md, §7.4.1 "The realloc Temporary" (line ~1657)
Text: "If `realloc` fails, it returns `NULL` and leaves the old block alive (§7.22.3.5p4)"
Problem: In C11 §7.22.3.5 the rule that the old object "is not deallocated and its value is unchanged" is paragraph 3; p4 is the Returns paragraph (it only says a null pointer is returned). The key half of the sentence is therefore cited to the wrong paragraph.
Fix: "(§7.22.3.5p3–4)"
Verified: C11 §7.22.3.5 structure: p1 synopsis, p2 description, p3 null ptr / mismatch / "If memory for the new object cannot be allocated, the old object is not deallocated and its value is unchanged", p4 returns.

### B-8  [5/4 citation consistency] [severity: imprecise] [confidence: high]
File: 02-functions.md (line ~1964), 04-matrices.md (line ~1775), 07-dynamic-memory.md (line 1960), Further reading
Text: "R. C. Seacord, *Effective C: An Introduction to Professional C Programming*, No Starch Press, 2020."
Problem: The other ten bibliographies (00, 01, 03, 05, 06, 08, 09, 10, 11, 12) and THEORY.md cite the 2nd edition, 2024. The PDF merges all lists into one bibliography, so the same book appears as two entries (2020 and 2024). Also the short title "*Effective C*" (00, 01, 05, 09, 10, 11) vs the full subtitle (others) splits the entry further.
Fix: In 02, 04 and 07 write "R. C. Seacord, *Effective C: An Introduction to Professional C Programming*, 2nd ed., No Starch Press, 2024." and use one title form in all thirteen lists.
Verified: grep of "Effective C" over book/*.md and THEORY.md.

Otherwise verified in Chapter 7: 8,000,000 B = 7.63 MiB, Ex 7.3 (8,372,232 / 16,376), chunk and usable sizes for 1, 24, 25, 40, 100, 120, 500, 1000, 1033, 200000, 300000; size-field decodes 0x71, 0x31002, 0x30d51, 0x421; tcache bins 0/1/5/30/61/63; ASan shadow addresses; toy-arena offsets 16/144/368/480/3600, split remainders 32 and 64, fragmentation 3744 and 22; vector copies 1,048,572, potential-function totals (2,048,572, Φ = 951,424), growth ×1.5 freed-block searches (8.125 ≥ 7.594, 43.073 ≥ 42.950, 4+6+9 = 19), additive 31,249,500,000; 2⁶³+1 wrap to 4.

## Chapter 6 — 06-structs-enums-unions.md

No findings. Re-derived: all layouts (Student 48 / pad 36..39, Padded 24, Reordered 16, Mixed 24 → 16, the 16-of-120 hand count, worst 32), straddle counts and 960, union sizes 8/8/16, bit patterns of 1.0f, −2.5, 0.15625, −0.0f, 2.0f, 0.5f, big-endian 0x02000001 = 33,554,433, q_rsqrt Newton error expansion 1 − 3e²/2 − e³/2, 1158 samples, 1.5·0.0343² ≈ 0.00177, second-step estimate; all clause numbers (§6.2.5p20, §6.7.9p10/p17/p19, §6.7.2.3p4, §6.2.5p28, §6.7.2.1p3/p13/p15/p16/p18, footnote 95, §6.2.6.1p6/p7, §6.5p6/p7, §6.3.2.3p7).

## Chapter 5 — 05-pointers.md

No findings. Checked: memmove/forward-copy strings (121234589, 121212189, 345676789), axpy/dot values, Example 5.12 sums, sizes in Examples 5.15/5.16 and Ex 5.21–5.23, 5 − INT_MIN = 2,147,483,653; THEORY.md's backward-loop exercise (line 599–609) matches the book's critique; clause numbers (§6.5.6p7–9, §6.5.8p5, §6.5.9p6, §6.5.3.2p3–4, §6.3.2.1p3–4, §6.7.6.3p7, §6.3.2.3p1–8, §7.20.1.4p1, §7.24.2.1p2, §6.4.5p6–7, §J.5.7).

## Chapter 4 — 04-matrices.md

### B-9  [1 math/claim] [severity: imprecise] [confidence: medium]
File: 04-matrices.md, §4.4.1, Exercise 4.30 answer (line ~1630)
Text: "two new lines per iteration, 2048 per inner loop. This is the worst of the six orders."
Problem: jki is not uniquely worst. In kji the innermost loop is also over `i`, reading `A[i][k]` and updating `C[i][j]` down columns with stride 8 KiB, so it too touches two new lines per iteration. jki and kji tie for worst (ijk/jik ≈ 1.125, ikj/kij 0.25).
Fix: "This order and kji, which has the same inner loop, are the worst of the six."
Verified: enumerated the six loop orders; the inner loop of jki and kji is identical (`c[i][j] += a[i][k] * b[k][j]` over i with j, k fixed).

Otherwise verified in Chapter 4: all hand products (a·b, b·a, a·bᵀ, a·a), Ex 4.14 in-place transpose result and Ex 4.15 row 4 9 16, offsets 68/13/23, Example 4.18 spares, Pascal 168 vs 196 bytes, Ex 4.26 n = 362, packed index 24, cache-line counts 1.125/0.25, roofline table (0.625, 5, 40, 80, 100), traffic 16n³/b → I = b/8, Ex 4.32 b ≤ 45, Pauli products, Ex 4.35 entry e^{−iθ}; clause numbers §6.5.2.1p2–3, §6.7.9p6/p17/p20–22, §6.7.6.2p1/p4–6, §6.7.3p9–10, §6.5.16.1p1, §6.10.8.3, §6.2.5p13, §7.3.1p4, Annex J.2 quote.

## Chapter 3 — 03-arrays-strings.md

No findings. Checked: 8,589,934,588 bit count, rotation by reversal, Ex 3.17 offset 184, strcmp table (158, −98), strlen-in-condition (n+1)² and Schlemiel L·k(k−1)/2 + k (k², 99,700), Ex 3.25 10,000,200,001, UTF-8 byte/code-point counts, palindrome answers; compiled the claim that GCC 13 warns `-Wstringop-overflow` ("accessing 40 bytes in a region of size 20") for `int[5]` passed to `int arr[10]` without `static` (confirmed); the `sizeof (char *)"abc"` syntax-error claim is correct per the unary-expression grammar; Ritchie (1993) BCPL/B quote matches. Callbacks into Chapter 3 from Chapters 4, 7, 8 and 12 land on the right sections.

## Chapter 2 — 02-functions.md (and a callback into it)

### B-10  [3 callback] [severity: imprecise] [confidence: medium]
File: 09-algorithms.md, §9.3.1 "Divide and Conquer" intro (line ~1095)
Text: "[§2.2.1](02-functions.md#221-thinking-recursively) introduced recursion with factorials and Fibonacci numbers"
Problem: §2.2.1 "Thinking Recursively" introduces recursion with `factorial_recursive` and Euclid's `gcd_rec`; the Fibonacci recursion (`fib_naive`, its call tree and memoization) is in §2.2.3 "Exponential Recursion and Memoization". The callback says §2.2.1 contains something it does not.
Fix: "[§2.2.1](02-functions.md#221-thinking-recursively) introduced recursion with factorials and Euclid's algorithm, and [§2.2.3](02-functions.md#223-exponential-recursion-and-memoization) with Fibonacci numbers"
Verified: read §2.2.1 and §2.2.3 of 02-functions.md.

No errors found inside Chapter 2. Re-derived: naive-Fibonacci calls 2F(n+1) − 1 (177, 21891, 2692537, 331160281), memo calls 2n − 1, Lamé step counts (39, 44, 91; max 14 at (987, 610)), log_φ 10 = 4.785, Example 2.13 depths, Example 2.18 stack adjustments, squaring counts for 13/15/16/62/63/92/1000, the x¹⁵ addition chain, (2³²−1)², trial-division count 23170 and 46340²/46341², sieve crossings ratios 3.9/7.5 and Mertens estimates 17887 etc., 168 primes summing to 76127, digit sums 10 and 57, lcm 4,295,032,832.

## Chapter 1 — 01-fundamentals.md (and a callback into it)

### B-11  [3 callback] [severity: imprecise] [confidence: high]
File: 02-functions.md, §2.3.2, after Example 2.20 (line ~1280)
Text: "Summing small terms first is generally more accurate for positive series, as [§1.5.2](01-fundamentals.md#152-cancellation-and-accumulation) explains."
Problem: §1.5.2 ("Catastrophic Cancellation", "The Simulation Clock and Compensated Summation") never discusses the order of summation; it gives the naive bound (n − 1)u Σ|xᵢ| and Kahan's method. The claim that small-first ordering helps is not explained there (nor anywhere in Chapter 1).
Fix: either drop the callback ("Summing small terms first is generally more accurate for positive series, because the partial sums, and so the rounding errors, stay smaller while the small terms are added.") or point to what §1.5.2 does say: "…; [§1.5.2](…) shows how compensated summation removes the order dependence altogether."
Verified: read §1.5.2 in full; grep for "small", "order", "increasing" in that section finds nothing on summation order.

No errors found inside Chapter 1. Checked: Fahrenheit table and the 0.8° claim, bit patterns of 1, −2.5, 0.1, 1e300, spacing 2⁻³³ at 10⁶, tie cases 1 + eps/2 and 1 + 1.5 eps, 10¹⁶ + 1, Collatz 27 (111 steps, peak 9232) and 97 (118 steps), 3367, the leap-year count 25, conversions (−1294967296, −56, 4464, −25536), usual-arithmetic-conversion rules for LP64/LLP64, `-fwrapv` asm, Ex 1.28 sequencing of `x = x++ ? 1 : 2`, Ex 1.41/1.42 numbers; Example 1.32 exists as Ex 1.8 promises.

## Introduction — 00-introduction.md

### B-12  [2 number] [severity: error] [confidence: high]
File: 00-introduction.md, "A roadmap", Chapter 2 paragraph (line 188)
Text: "exponentiation by squaring computes `2⁶²` with 10 multiplications where `int_power` uses 62"
Problem: Chapter 2 (intro line ~20 and §2.4.3, Example 2.27) gives 9 = ⌊log₂ 62⌋ + popcount(62) − 1 = 5 + 5 − 1; 10 is only the count of a loop that also performs the trivial `1 · x²`, which §2.4.3 explicitly sets aside. The 10 is THEORY.md's old figure (THEORY.md lines 305, 327).
Fix: "with 9 multiplications"
Verified: 62 = 111110₂; Example 2.27 row "62  5  4  9  9".

### B-13  [2 number] [severity: error] [confidence: high]
File: 00-introduction.md, "A roadmap", Chapter 11 paragraph (line 260)
Text: "the FFT matches a direct transform to `2.7×10⁻¹⁴`"
Problem: Chapter 11 does not print or check this figure. Example 11.29 prints only "FFT vs naive DFT max error below 1e-13: yes", and the text says "THEORY.md printed 2.66e-14; the digits depend on rounding, so only the bound is printed". The roadmap promises "Every number quoted is printed and checked by the course's programs, and the chapter named derives it", which this one is not.
Fix: "the FFT matches a direct transform to better than 10⁻¹³" (or "to a few times 10⁻¹⁴").
Verified: out11.txt line 191; §11.4.2 text after Example 11.29.

### B-14  [3/4 conventions vs practice] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "How the book is organised" (lines ~133–137); concrete collisions in 06-structs-enums-unions.md and 07-dynamic-memory.md
Text: "A reference such as §5.2 means sub chapter 2 of Chapter 5 … Such references are always links …; references to the C standard are plain text introduced by "C11", so the two never collide."
Problem: In practice most chapters cite the standard without "C11" (e.g. "(§6.5.5p6)", "(§7.22.3.3p2)" throughout Ch 7, 11, 12), and many book cross-references are plain unlinked text. Where the chapter number equals a C11 clause number they do collide, sometimes in one sentence:
- 06 l.523: "the padding bytes the compiler inserts (§6.2) have unspecified values (§6.2.6.1p6)" (book §6.2 next to C11 §6.2.6.1);
- 06 l.1496: "`1.0f` is `0x3f800000` (§6.4.3)" (C11 §6.4.3 is "Universal character names");
- 06 l.1789: "(footnote 95, §6.4.1)" (C11 §6.4.1 is "Keywords"; footnote 95 belongs to C11 §6.5.2.3);
- 06 l.99, 259, 269, 653, 1242: "(§6.1.4)", "§6.1.3", "(§6.2 …)", "(§6.3.2)";
- 07 l.342, 354, 442, 564, 982, 1085, 1216, 1331, 1724: "(§7.2.3)", "(§7.4.2)", "(§7.3.1)", "§7.1.2" (C11 §7.4.2 is the ctype case-mapping functions, §7.2 is assert.h).
Fix: make every book cross-reference in 06 and 07 a link (e.g. "([§6.2](06-structs-enums-unions.md#62-layout-alignment-offsets-and-padding))", "([§7.4.2](07-dynamic-memory.md#742-amortized-cost-and-growth-policy))"); and either add "C11" before standard citations or soften the Introduction: "references to the C standard carry a paragraph number (§6.5p2) or are introduced by "C11"".
Verified: script listing unlinked §N.k references that match the chapter's own headings (B-work, inline python); C11 clause titles.

### B-15  [4 consistency] [severity: imprecise] [confidence: high]
File: 00-introduction.md (line 146) vs 08-data-structures.md §8.2.1
Text: "**Exercises** are numbered **Exercise N.j.**, three to five at the end of every section."
Problem: §8.2.1 "The Array-Backed Stack" has only two exercises (8.10, 8.11). Every other section has 3–5.
Fix: add a third exercise to §8.2.1, or say "two to five" in the Introduction (site/BOOKS.md's own rule is "at least two").
Verified: script counting **Exercise** lines per ### section in all chapters.

### B-16  [3 example reference] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, lines 142 and 351
Text: "a line such as `--- Example 6.3: padding inside Student`"; "`example("6.3", "padding inside Student")`"
Problem: Example 6.3 is "Dot, arrow and pointers to array elements"; Student's padding is Example 6.13 ("The course's Student and TaggedValue"). A reader who looks the example up finds a different one.
Fix: use a real header, e.g. "`--- Example 6.13: The course's Student and TaggedValue`" and `example("6.13", "The course's Student and TaggedValue")`.
Verified: 06-structs-enums-unions.md headers of Examples 6.3 and 6.13.

Other Introduction figures checked against their chapters and found consistent: 3, 2, 1; −1 < 0u; 2⁻⁵²; one ulp; 1.6 μs / 220 s; n − 1 Lamé steps; F(92), 20!; 62; 9592; 40 / 8 bytes; 4,004,001 vs 2001; 4/8/48-byte strides; Student 48 with 4 padding, TaggedValue 16; 0.175%; 3744/3600; 19 reallocations; 1.05 / 2.10 / 31,249.5; 4-byte wrap; 2³²; 33 ≡ 1 mod 16; heights 1023/24/10; 40,320, 17, 16; 2563; e9 03 00 00; 44 bytes; 65,536 words; MAX(i++, j) → 6, i = 7; 1 + h² per step and 1.01¹⁰⁰⁰ = 20,959 (a factor, so correct); h²/4; 24 vs 16 bytes; 112-byte chunk; 76×; −1294967296; −1L < 1u. Also confirmed by compiling into B-work: theory_examples prints "73 checks, 0 failed", and main.c builds with the course flags with zero warnings and ends "All chapters completed successfully."

