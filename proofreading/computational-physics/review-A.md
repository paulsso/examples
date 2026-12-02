# Review by proofreader A of B.md and C.md (phase 2)

Format: `ID | verdict | relation to A.md | how checked / fix`

## B.md

B-1 | CONFIRM | new (I missed it) | checked ch12.c lines 676–715: the "errors" are L² norms ‖ψ − ψ_ref‖ against the same method on the same grid at Δt/64, so the FD spatial error cancels from the errors and from the factor 34.5; B's fix is right.
B-2 | CONFIRM | new | ch12 output: peak k = 3.7429 vs predicted 3.7242, difference 0.019 < spacing 2π/204.8 = 0.0307. "within one k spacing" is the right wording.
B-3 | CONFIRM | dup of A-20 (first bullet) | log2(1e32) = 106.3. B's fix is better than mine because it also says the seed that doubles is the squared norm (10⁻³²), not the amplitude. Adopt B's wording.
B-4 | CONFIRM | dup of A-20 (bullets 2–3) | read lines 343–344 and 477–478.
B-5 | CONFIRM | dup of A-21 | (−1.37255 + 1.379116)/0.00318 = 2.06σ. Either wording works; B's "Metropolis at 0.9σ, Glauber at 2.1σ" is more informative.
B-6 | CONFIRM | new (I missed it) | read 08-lorenz.md Example 8.12 and the paragraph after it: lag-1 correlation −0.41, "so the block spread is well below the naive σ/√500"; Exercise 8.15 gives 0.027 < 0.064. Anticorrelation made the mean *more* precise, so the Ch. 9 callback states the opposite of what Example 8.12 found. B's fix is right.
B-7 | CONFIRM | dup of A-13 | read line 347–348.
B-8 | CONFIRM | dup of A-10 | πR⁴/24 with R⁴ = 4E² gives πE²/6. B's numerical area check (0.5237 → π/6) agrees with my exact-fraction series check.
B-9 | CONFIRM | dup of A-12 | x_{n+1} = (1 + h − hy_n)x_n = −10⁻¹⁰ x_n.
B-10 | CONFIRM | new (language) | checked line 417 "(section 6.4.1 explains why)" and line 33 "(Strogatz (2015))". Low priority; check what the PDF citation linker accepts before removing the inner parentheses.
B-11 | CONFIRM | dup of A-9 | read all of Ch. 6; grep finds no FPU, Fermi or lattice. Either fix works.
B-12 | CONFIRM | dup of A-4 | |λ| = 1.21044 at h = 1.04; Verlet run gives 6.4e164. B's near-threshold form 1 + √(h²ω² − 4) gives 1.19, close enough as an explanation.
B-13 | CONFIRM | dup of A-6 | rotation counts are exactly sweeps × N(N−1)/2; the ratio of the two columns is (N − 1)/N.
B-14 | AMEND | (a) dup of A-5; (b) new | (a) confirmed: 4 mult + 2 add is per pair, 3 flops per element. (b) The 4N³ in Exercise 4.19 is derivable, so deleting it is not needed: counting only the multiplications (4 per pair, 2N pairs per rotation = 8N, times N²/2 rotations) gives 4N³. Better fix: "Counting multiplications only (8N per rotation) gives `4N³` per sweep, or `4×10¹⁰`, the same order."
B-15 | AMEND | new (format) | Confirmed: Ch. 4's (and Ch. 2's) reading lists put article titles in quotes, unlike BOOKS.md and the other chapters. The second half is not right as stated: "(Author, Year)" with a comma is not specific to Ch. 4. Ch. 1 (Goldberg, 1991; Higham, 2002; Knuth, 1997; …) and Ch. 9 (Landauer, 1961; Pesin, 1977; Wilks, 1938) use it too, so this is a book-wide choice. Fix: normalise either across the whole book or not at all.
B-16 | CONFIRM | new (language) | I noticed "section 3.3" in phase 1 but did not report it; capitalising is right.
B-17 | AMEND | new (format/citation) | Quote-style titles confirmed. On Schönhage, low confidence in either direction: as I recall, the quadratic-convergence result for cyclic Jacobi is A. Schönhage, Numer. Math. 6 (1964), with an earlier 1961 convergence paper in Numer. Math. 3. If a year is added it is probably 1964 for the quadratic-convergence claim. Safest fix: drop "Schönhage" or add a reading-list entry after checking the year.
B-18 | CONFIRM | new (related to my A-15/A-17 ε/u theme) | Ch. 2 line 5 says "Chapter 1 showed … relative error of about ε = 2⁻⁵²"; Ch. 1 §1.1.2 shows |δ| ≤ u = 2⁻⁵³. I saw this in phase 1 and wrongly passed it as "about". B's fix is good.
B-19 | CONFIRM | new (language/notation) | line 609 switches from u to ε within the general-law paragraph. Keep the ε in Example 1.20's discussion, though: there the program deliberately uses ε ("~eps^(1/5) = 7.40e-04"), as the text says.
B-20 | CONFIRM | complements A-1 (same table, different rows) | Ch. 4's and Ch. 10's openings list Ch. 1/3 and Ch. 2 respectively. The reading-path point is the same as my A-1 addendum. Merge A-1 and B-20 into one table fix.
B-21 | CONFIRM | new | Example 3.4 is "Global order on the pendulum"; the shadow examples are 3.13–3.15. (book_check.h's comment uses the same fictitious call, but code comments are out of scope.)
B-22 | CONFIRM | new | ch12 line 3 says "mean energy E = 2", intro line 403 says "mean energy equals the barrier height". ⟨k²⟩/2 = (4 + 1/16)/2 = 2.03125, matching Example 12.9's continuum line; the lattice ⟨H⟩ is 2.0240. "Central energy" is the correct term.

## C.md

C-1 | CONFIRM | new (I missed it) | Python: the linear model alone gives 1e-3·0.9¹³¹ = 1.013e-9 > 1e-9, so it already needs 132 steps; the full logistic iteration from x* ± 1e-3 takes 132 steps in both directions. The "quadratic term slows the start" explanation is wrong. C's fix is right.
C-2 | CONFIRM | new (I missed it; I had checked the guess only roughly) | R₃ + (R₃ − R₂)/4.680771 = 3.5666216, not the printed 3.5666236. ch07.c line 380 divides by the literal 4.68, and that gives 3.56662359. C's fix (say the program uses 4.68) is fine.
C-3 | CONFIRM | new | Example 7.13's long-double δ₁₇ is 1.4e-5 off, and δ₁₆ is 3e-6 off. By the answer's own 10⁻⁵ criterion, long double degrades at about n = 17, four levels after double's 13, not "holds until 18". Imprecise only; C's wording is fine.
C-4 | CONFIRM | dup of A-13 (and B-7) |
C-5 | CONFIRM | dup of A-14 | same diagnosis and same fix; medium confidence on the venue, as in mine.
C-6 | CONFIRM | dup of A-15 | C's fix chooses the book's u = 1.1e-16 → 4.8e-6; mine offered either. C's choice is the cleaner one; adopt it.
C-7 | CONFIRM | new | |−1.2069 − (−1.2082)| = 1.3e-3 > 10⁻³; the other one is 7e-4. "within about 10⁻³" is the right fix.
C-8 | CONFIRM | dup of A-17 | identical fix.
C-9 | CONFIRM | new (I missed it) | ch10 line 591: "a grid of spacing h cannot represent waves shorter than h". §1.3.2 and §4.3.2 say the shortest wave is two spacings (kh = π). The fix should read "shorter than 2h".
C-10 | CONFIRM | dup of A-21 (and B-5) |
C-11 | CONFIRM | new | 1 − 1/1.01 = 0.0099; 20 × 1.98669 × 0.0099 = 0.393. Typo-level.
C-12 | CONFIRM | dup of A-20 (and B-3/B-4) |
C-13 | CONFIRM | dup of B-18 | same misattribution of the per-operation bound to ε.
C-14 | CONFIRM | dup of B-17 (format part) |
C-15 | CONFIRM | dup of A-9 (and B-11) |
C-16 | CONFIRM | dup of A-6 (and B-13) |
C-17 | CONFIRM | dup of A-5 (and B-14a) |
C-18 | CONFIRM | dup of A-4 (and B-12) |
C-19 | CONFIRM | dup of B-15 (format part) |
C-20 | REJECT (keep the Ch. 5 sentence; at most add a pointer) | new | C's replacement says RK4's per-step energy error "is O(h⁶)" and "the leading h⁵ local error term is energy-neutral at every step". That is true for the linear oscillator (|R(ih)|² − 1 = −h⁶/72) but false for the pendulum. One RK4 step from (q, p) = (1, 0.5) changes H by 6.26e-7, 2.14e-8, 6.95e-10, 2.21e-11 at h = 0.2, 0.1, 0.05, 0.025, ratios 29.2, 30.8, 31.4 → 2⁵, i.e. O(h⁵) per step. So the h⁵ energy error is present at each step and cancels only over the closed orbit, which is exactly what Ch. 5 says ("produces no net drift over this closed orbit"). C's own C-22 uses this same mechanism, so C-20 and C-22 contradict each other. Ch. 3's Exercise 3.15 is about *area*, not energy, and does not support the per-step claim. Optional improvement: add "as for the oscillator of §3.2.2, where it is exact step by step" after "the drift comes from the next order".
C-21 | CONFIRM | dup of A-10 (and B-8) |
C-22 | CONFIRM | new, important (I missed it: in phase 1 I accepted "O(t h⁴)") | Ran RK4 on LV in (q, p) from (0, ln 2) to t = 500 (A-work/lvrk4.py): H − H₀ = −1.5789e-3 at h = 0.2 (matches Example 6.10's printed −1.579e-3) and −5.034e-5 at h = 0.1, ratio 31.4 ≈ 2⁵. The drift is O(t h⁵), not O(t h⁴). My pendulum test (see C-20) shows the mechanism: the per-step defect is O(h⁵) but cancels over each cycle, and the coherent part is one order higher. This contradicts Ch. 3 §3.2.2 (h⁵/72 per unit time) and Ch. 5 Exercise 5.3 (factor 32). C's fixes for line ~400 and Exercise 6.9 (including the question's "drift per step is O(h⁵)") are right.
C-23 | CONFIRM | dup of A-1 (and B-20) | C's row-by-row fix is the most complete of the three; use it as the merged fix, adding B-20's "Used by" update for row 2 (9, 10).
C-24 | CONFIRM | dup of B-21 | (C files it as language, B as cross-ref; same fix.)

## Own findings (A.md) re-read in light of B and C

No WITHDRAW. Neither B nor C contradicts any A entry. Independent confirmations: A-4, A-5, A-6, A-9, A-10, A-12, A-13, A-14, A-15, A-17, A-20, A-21 were each found by B and/or C; A-1 is shared with B-20/C-23. Not found by B or C, but still stand on my phase-1 checks: A-2, A-3, A-7, A-11, A-16, A-18, A-19.
Adjustments to my own entries and to my record:
- A-15: adopt C-6's fix (use the book's u = 1.1e-16 → 4.8e-6) rather than my either/or.
- A-20 bullet 1: adopt B-3's wording, which also corrects the seed to the squared norm 10⁻³².
- Related gap in my phase-1 work: C-22 shows that Ch. 6's "O(t h⁴)" drift statement, which I checked and passed, is wrong; B-6, B-18, C-1, C-2, C-9 are further misses of mine.

## Counts
B: 22 entries → CONFIRM 19, AMEND 3 (B-14, B-15, B-17), REJECT 0.
C: 24 entries → CONFIRM 23, REJECT 1 (C-20), AMEND 0.
Own: WITHDRAW 0.
