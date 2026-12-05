# Applied by A (00-introduction.md, 01–04, ch01–ch04.py)

## 00-introduction.md
- A-1 = C-11 → l. ~265–267 → Davisson–Germer sentence now gives 0.1669 nm for 54 eV and ties 50.9° to "54 eV electrons".
- B-26 → l. ~94 → "binding energy is 13.6 eV (13.605693 eV for an infinitely heavy nucleus, 13.598287 eV with the proton's motion)".
- A-12 = B-29 = C-12 → l. ~334 → "misses a prefactor, `16E(V₀ − E)/V₀²` for a thick rectangular barrier (4 at half the barrier height)".
- A-27 = B-27 = C-13 → dependency table l. ~425–434 → 4 used by +(11); 6 used by (11); 9 used by +(12); 11 uses +(4), (6), used by (12); 12 uses +(9), (11). Text l. ~439: "Chapter 6 is a branch that later chapters touch only lightly, and Chapter 12 can follow Chapter 8 directly, borrowing `s(s + 1)` from [§9.1.2] and the first-order energy shift from [§11.1.1]" (both linked).
- A-30 → l. ~680 → "printed to the precision their checks support" (replaces "at most about eight significant digits").
- B-28 (Intro part) and decision "drop does-not-treat fine structure" → l. ~846 → "(density operators beyond the spin and reduced density matrices of Chapters 8 and 12, the general addition of angular momenta, …, the derivation of fine structure, …)".
- A-5 = B-25 = C-14 → whole file → every bare "Chapter N"/"Chapters N–M"/"Chapters N and M" in the body linked to the chapter file (script A-work/linkchap.py; ~80 links). Left plain, as intended: l. ~660 (quoted output format in backticks), l. ~845 (sister book's Chapters 11 and 12), l. ~513 (sister book §2.3–2.4, §12.2), dependency-table rows.
- NOTE (word count): the prose is 7,979 words with link targets removed, but book_check's counter also counts the words inside link URLs, so the Introduction now counts 8,436 against the 6,000–8,000 target. The two rules conflict (every reference linked vs the word target); I did not cut prose. Coordinator's call.

## 01-planck-and-photons.md
- No accepted findings in this file; unchanged.

## 02-schrodinger-equation.md
- A-2 = B-23 = C-15 → §2.3.2 l. ~647 → "about 17 milliseconds times the square of `σ₀` in millimetres". ch02.py: new exercise-section line printing τ(1 mm) = 17.28 ms and ħ/m, with two CHECK_CLOSEs.
- A-3 → §2.1.1 l. ~79 → "continuous slopes except where the potential is infinite (an infinite wall, or the delta function of [§4.3.1](04-square-wells.md#431-…))".
- A-4 → Example 2.3 intro l. ~81 → names the three wave functions (the column headings) and their densities.
- B-24 → after Example 2.2 l. ~73 → "no *local* hidden variables, values fixed in advance and carried by each particle, reproduce all the predictions of quantum mechanics".
- B-11 (Ch 2 part) → l. 3 "[Chapter 1](01-planck-and-photons.md)" (anchor dropped: refers to the chapter); l. ~175 text → "[§3.2.1]"; l. ~230 text → "[§1.3.2]".

## 03-uncertainty.md
- A-6 = B-21 = C-16 → l. 25, 39 (×2, incl. the Example 3.1 title), 130, 255, 294, 324, 744 → linked "Chapter N" to chapter files; l. 37 "Section 3.1.2" → "[§3.1.2](#312-the-measurement-postulate)".
- A-7 → 15 in-chapter links "](03-uncertainty.md#…)" → "](#…)".
- B-28 (Ch 3 part) → l. ~995 → "([§8.3.2](08-spin.md#832-…) and [§12.3.3](12-entanglement-and-bell.md#1233-…) describe ensembles by density matrices.)"
- B-11 (Ch 3 part) → l. 3 → "[Chapter 2](02-schrodinger-equation.md)" (anchor dropped).

## 04-square-wells.md
- A-10 = C-18 (and B-13's Ch 4 list) → l. 7 (×4), 60, 208, 264, 275, 447, 613, 648, 669, 745, 762, 764, 767, 824, 934 → all 18 "Sub chapter 4.x"/"Section 4.x.y" now "[§4.x](#…)"/"[§4.x.y](#…)".
- A-8 = B-18 = C-17 → Exercise 4.12 answer l. ~403 → C-17's wording (just above z₀ = π/2, far below the 3π/2 a second s state needs).
- A-9 = B-20 → Exercise 4.9 l. ~295 → "evaluate the even-state formula for level 2 of the standard well (`E = −23.32709173`)". No program change.
- B-19 → §4.2.3 "Below the Infinite Well" l. ~451–459 → infinite-well levels `n = 1, 2, …`, "Branch `k` ends at `n = k + 1`", displays now `E_k + V₀ < (k + 1)²π²ħ²/(8ma²)` and `E_k + V₀ ≈ (k + 1)²π²ħ²/(8ma²(1 + 1/z₀)²)`.

## Verification
- make book-check CH=1..4: all ok, 0 failed (words 12444, 12455, 12473, 12443; ch02: 174 checks passed). CH=0 has no make target (no ch00 program).
- Link audit (A-work/anchors.py) on 00–04: no missing anchors or number mismatches. Unlinked-reference scan: only sister-book refs and the quoted output format remain.
- python3 site/build.py --out ~/scratch/qc/books/quantum-mechanics/proof/site-fix-A: built 319 pages, no errors.
- Nothing committed.

SKIPPED: none.
