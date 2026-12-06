# Applied by A (00-introduction.md, 01–04, ch01–ch04.py)

## 01-density-operators.md
- A-5 = B-29 = C-25 → line 75 → "Five independent real numbers (three states, …)" → "Eight independent real numbers (two for each of the three pure states, two for the three weights summing to 1)".
- A-6 = B-30 = C-24 → line 536 → "a quarter of the way in angle" → "halfway in angle".
- A-7 = B-31 = C-26 → line 214 → "Sub chapter 1.2" linked to `#12-mixtures-ensembles-and-their-ambiguity`.
- A-23 = B-7 = C-16 → lines 201, 498, 548, 612, 757, 840 → "This is THEORY.md's N-th exercise." → "This is Exercise N of the course's theory companion." (Chapter 4's form).
- B-32 → line 283 → "The book's image for decoherence fits" → "A picture this book returns to in [Chapter 10](10-open-systems.md#1031-relaxation-and-dephasing-of-a-qubit) fits".
- Verify: book-check CH=1 ok (12298 words, 27 checked outputs). ch01.py unchanged (no number changed).

## 02-time-reversal.md
- A-8 = B-28 = C-28 (Ch 2 part) → line 7 → "Chapter 1 gave the states" linked to `01-density-operators.md`; "Chapter 12" linked to `12-dirac.md#1223-spin-helicity-and-total-angular-momentum`.
- A-8/B-28 → line 21 → "of Chapter 1" linked to `01-density-operators.md#111-from-state-vectors-to-density-operators`.
- A-8/B-28/C-28 → lines 65, 410 → "Sub chapter 2.3" → `[Sub chapter 2.3](#23-time-reversal)`; lines 67, 513 → "(Section 2.1.2)" → `([§2.1.2](#212-generators-translations-and-rotations))`; line 157 → "Section 2.3.2" → `[§2.3.2](#232-time-reversal-with-spin)`; line 634 → "Section 2.2.1" → `[§2.2.1](#221-noethers-theorem-in-quantum-mechanics)`; lines 648, 867 → "Section 2.4.2" → `[§2.4.2](#242-integer-spin-no-protection)`.
- A-24 → line 7 → "whose own parity and time-reversal operators follow the pattern set here" → "whose spinors share the `2π` sign behind `Θ² = −1`" (softened to what Chapter 12 delivers; shortened to keep the word count ≤ 12,500).
- B-27 = C-27 → line 91 (Exercise 2.1) → "… + 2 Re⟨φ|iψ⟩ = ‖φ‖² + ‖ψ‖² + 2 Im⟨φ|ψ⟩" → "… − 2 Im⟨φ|ψ⟩"; "‖Aφ − iAψ‖² = … − 2 Im⟨Aφ|Aψ⟩" → "… + 2 Im⟨Aφ|Aψ⟩" (conclusion unchanged).
- Verify: book-check CH=2 ok (12497 words). ch02.py unchanged.

## 03-clebsch-gordan.md
- A-9 = B-25 = C-28 (Ch 3 part) → line 7 → "of Chapter 2" → `[Chapter 2](02-time-reversal.md)`; lines 9, 107 → "Sub chapter 3.3" → `[Sub chapter 3.3](#33-tensor-operators-and-the-wignereckart-theorem)`; lines 222, 511 → "the swap rule of Sub chapter 3.4" → `[§3.4.1](#341-phases-of-the-coefficients)`; line 656 → "(Section 3.3.3)" → `([§3.3.3](#333-the-projection-theorem-and-the-landé-factor))`; lines 881, 924 → "Section 3.2.3" → `[§3.2.3](#323-wigner-3j-symbols)`.
- B-26 (with B-3/B-13: the single g-sign convention note; Chapter 3 is the earliest of 3, 9, 12) → line 746 → the citation "(the quantum mechanics book, §8.4.1; …)" removed from the `g_s ≈ 2` parenthesis; added: "The quantum mechanics book, §8.4.1, writes the same moment as `μ = γS` with `g = −2.0023`, putting the electron's negative charge into `g`; this book keeps `g_s` positive and the sign explicit." (Chapters 9 and 12 should only fix their citations, not repeat the note.)
- A-10 = C-14 (Ch 3 part) → lines 939–940 → Racah and Eckart entries rewritten in the BOOKS.md form ("G. Racah, *Theory of complex spectra. II*, Physical Review, 1942."; "C. Eckart, *The application of group theory to the quantum dynamics of monatomic systems*, Reviews of Modern Physics, 1930.").
- Verify: book-check CH=3 ok (12483 words). ch03.py unchanged.

## 04-golden-rule.md
- A-12 = B-23 = C-30(1) → line 9 → "the Born approximation of Chapter 6" → linked `[Chapter 6](06-scattering.md#621-scattering-as-a-fourier-transform)`.
- A-12 = B-14 = C-30(2) → line 223 → "the two-level formula of the first course (§7.4.1 there)" → "the two-level formula of the quantum mechanics book, §7.4.1".
- B-14 → line 138 → "the shift that Example 11.1 of the first course found" → "the shift that the quantum mechanics book's Example 11.1 found".
- B-24/C-31 → Ch 4 already uses "the course's theory companion" (the chosen name); no change.
- Verify: book-check CH=4 ok (12465 words). ch04.py unchanged.

## 00-introduction.md (script A-work/fix_intro.py; every replacement asserted to match exactly once)
- A-1 = B-33 = C-17 → line ~362 (Ch 7 roadmap) → "…21.4 decades, to within 1.2 decades, and explains the Geiger–Nuttall law." → "…21.4 decades: five of them to within half a decade, while Po-210, with its closed shell of 126 neutrons, lives 1.6 decades longer than predicted. It also explains the Geiger–Nuttall law."
- A-14 → line ~333 (Ch 5 roadmap) → "extracts the latter to `2 × 10⁻⁵`" → "`3 × 10⁻⁶`".
- A-4 = B-34 = C-19 → line ~101 → "for any qubit obeying a Lindblad equation" → "for a qubit relaxing through decay, excitation and dephasing (a phase-covariant Lindblad equation)" (C-19's fix); "Chapter 10" linked to `10-open-systems.md#1031-relaxation-and-dephasing-of-a-qubit`.
- A-11 = B-36 = C-20 → line ~718 → "`1/(1 − 4V²/(δW))`" → "`1/(1 − 4V²/(δB))`, with `B = Nδ` the band width,".
- A-2 = B-35 = C-18 → line ~725 → "The remainder is recoil, QED and the proton's finite size." → "The remainder is a sum of partly cancelling pieces: the relativistic (Breit) correction, +79.9 ppm, higher-order QED, recoil, and the proton's finite size and structure."
- A-3 = B-37 = C-29 → lines ~804–806 → Edmonds sentence replaced with C-29's fix ("…; Edmonds writes a phase and a 3j symbol, which defines the same reduced element as this book ([§3.4.2](03-clebsch-gordan.md#342-reduced-matrix-elements-and-their-normalizations)). Mixing conventions is safe only for quantities such as `|⟨…⟩|²` summed into line strengths, and energies.").
- B-39(a) → line ~741–743 → the "Model units" bullet re-wrapped (continuation line indented).
- B-39(b) → same bullet → "Chapters 4–7, 10 and 11" → "Chapters 2–7 and 10".
- B-39(c) = C-21 → line ~790 → "`γ₅`" → "`γ⁵`".
- B-39(d) → line ~468 → "Chapter 9 quotes one result from Chapter 12, that the Dirac equation gives `g_s = 2`, and can be read first with that taken on trust." → "…quotes two results from Chapter 12, `g_s = 2` and the exact Dirac–Coulomb levels, and can be read first with both taken on trust."
- C-23 → dependency table (lines ~448–459) → added the light dependencies the link census shows: 2 uses (1); 6 uses (1), (2), (3), (4); 7 uses (5); 8 uses 7, (2); 9 uses 3, (2), (4), (5); 12 uses 9, (2), (3), (11); "Used by" updated to match (1: 10, 11, (2), (6); 2: 3, (5), (6), (8), (9), (12); 3: 9, (4), (6), (12); 4: 5, 10, (6), (9); 5: (7), (9); 11: (12)). Line ~465 "Chapter 5 is a leaf, although its phases…" → "Chapter 5 is nearly a leaf: only Chapters 7 and 9 use it, lightly, and its phases…".
- A-26 = B-38 = C-22 → every in-book "Chapter N" / "Chapters N, M …" in running text (lines ~101–131, 162, 206–211, 217–257, 430, 461–488, 510–512, 576–577, 601–603, 717–728, 741–765, 789–793, 810, 816, 827) → Markdown links to the chapter files (each number of a plural "Chapters …" linked). Three hard-wrapped "Chapter\nN" cases re-wrapped. Left plain: sister-book references (computational-physics "(Chapter 3)", "(Chapter 9)", "(§11.3)"; quantum mechanics book §7.1–12.4, §7.4, §8.3), table cells, the bare "(2) … (12)" list after "(Chapter 1)" and the reading-path number lists.
- C-33 → no change needed in my files: 00–04 already use "tunneling" only.
- B-7/C-16 group → the Introduction already uses "theory companion"; no change.
- Verify: links.py reports no missing anchors in any book file; remaining "BARE" hits in 00 are all sister-book references. book_check.py does not check the Introduction; its word count (wc) is ~7,900 including link URLs (prose unchanged in length to within ~100 words).

## Coordinator note (g-sign convention, B-3/B-13/B-26)
- Confirmed: the single convention note is in Chapter 3, §3.3.3 ("The Landé g-Factor", line ~746, inside §3.3.3, which runs from line 720 to 812): "The quantum mechanics book, §8.4.1, writes the same moment as `μ = γS` with `g = −2.0023`, putting the electron's negative charge into `g`; this book keeps `g_s` positive and the sign explicit." Chapters 9 and 12 (C's range) point to it as "§3.3.3 compares the conventions".

## Final verification
- `book_check.py advanced-quantum-mechanics --target 11500-12500` (all chapters, including the other proofreaders' in-progress edits): 12/12 chapters pass; 01: 12298, 02: 12497, 03: 12483, 04: 12465 words.
- `python3 site/build.py --out ~/scratch/qc/books/advanced-quantum-mechanics/proof/site-fix-A`: built 344 pages, no errors.
- No ch01–ch04.py changes were needed: no number printed by a program changed.
- SKIPPED: none.
