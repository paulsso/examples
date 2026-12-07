# Cross-review by C (quantum-field-dynamics)

Summary of verdicts on A (21) and B (29): 50 CONFIRM, 0 AMEND, 0 REJECT. Duplicates are marked so each fix is applied once. Two corrections to remarks the others made in passing, not to finding ids:
- A's Ch 12 "checked" list calls `U_p = exp(ia²gF)` with `F = ∂A − ∂A − ig[A,A]` "consistent with D = ∂ − igA". It is not: see B-1 = C-16, which B and I checked independently and numerically.
- B's summary says Lüscher (1998) needs no Further-reading entry because it is "auto-cited". The autocite code says otherwise; see A-18.

## Verdicts on A

- A-1: CONFIRM (= B-29 = C-22). The three-space indent at Intro lines ~418–420 is there in the source.
- A-2: CONFIRM (= B-23 = C-23). Two bare "Chapter 11" in Ch 1. B's targets (#1132-the-dilute-instanton-gas, #1122-gauge-anomalies-must-cancel) are the most specific; both anchors exist.
- A-3: CONFIRM (= C-24). Berezin rescaling line.
- A-4: CONFIRM (= B-21 = C-25). B-21 and C-25 also list line 5 ("Sub chapter 2.1 … 2.4") and line 773 ("Chapters 7 and 12"); apply the union.
- A-5: CONFIRM (= B-20 = C-27).
- A-6: CONFIRM (= B-19 = C-28). The anchor resolves to 05 §5.3.2 Momentum Subtraction; the QFT book's §5.3.2 is "Symmetry Factors".
- A-7: CONFIRM (= B-16 = C-2). M_W/G_F^{−1/2} = g/2^{5/4} = 0.27.
- A-8: CONFIRM (= B-12 = C-6). 0.018875/0.003557 = 5.31.
- A-9: CONFIRM (= B-15). I missed it: I had checked the KPSV value but not the missing year and entry. The code agrees: book.py's autocite needs an entry and a year, and the surname-only pattern needs ≥ 4 letters, so "Kos" with no year gets no citation. The title and venue match my memory (JHEP 08 (2016) 036, ν = 0.629971(4)).
- A-10: CONFIRM (= B-13 = C-7).
- A-11: CONFIRM (= B-17). I missed it; my notes wrongly said "no clash". Line ~780, "the one of [§6.4.1], where the flow was continuous with `b = e^{−Δt}`", attributes `b` as a scale factor to Chapter 6, where `b` is 3/16π² and the scale factor is `s`. Preferred fix: B-17's second option. Keep `b` in §7.3, add "(Chapter 6 calls this factor `s`; its `b` is the one-loop coefficient)" at first use, and reword line ~780 to "… with rescaling factor `s = e^{ℓ}`".
- A-12: CONFIRM (= B-11 = B-27 = C-14 = C-18). One fix covers the Introduction (~761), Ch 4 (line ~9 and Ex 4.14) and Ch 10 (line ~9): add the exception for Ch 8, or convert Ch 8 to d = 4 − ε.
- A-13: CONFIRM (= B-10 = C-11).
- A-14: CONFIRM. I noticed it while reading and did not report it. Comp-phys §10.3.2 is Onsager's solution and spontaneous magnetization, with no zero-field domain discussion.
- A-15: CONFIRM. I missed it. Ch 8 line 374 has `D_μ = ∂_μ + ieA_μ` with e = +0.3028 (Example 8.12), the opposite of the Introduction's and Ch 9's `∂ − igA`. Only e² enters.
- A-16: CONFIRM (= B-7 = C-13). Apply B-7's line-by-line list, which includes line 176 "§5.4.1".
- A-17: CONFIRM. I missed it. The five-loop β₄ has been known since 2016–17 (Baikov–Chetyrkin–Kühn, PRL 118 (2017) 082002; Herzog et al. 2017).
- A-18: CONFIRM (= C-17, Lüscher part). This is a real error, not a style point. site/ssg/book.py `autocite` adds a surname-only pattern for any unique surname of ≥ 4 letters. The only Lüscher entry (THEORY.md's Further reading, and Ch 11's) is the 1982 topology paper, so "Lüscher (1998)" in Ch 12 would be auto-cited to the wrong paper. The entry must be added.
- A-19: CONFIRM (= B-24 = C-19).
- A-20: CONFIRM (= B-25 = C-20).
- A-21: CONFIRM, all four bullets.
  - Bullet 1: re-read Ch 6 lines 232–233 and 1539–1540; the code spans are broken across the hard wrap.
  - Bullet 2: = B-14 = C-8 (first bullet). B-14 also covers line ~418; apply both lines.
  - Bullet 3: the "F F̃" spelling.
  - Bullet 4: = B-28.

## Verdicts on B

- B-1: CONFIRM (= C-16). Same result as my C-work/plaq_sign.py: the +ig form is matched with an O(a) residual, and the −ig form misses by O(1).
- B-2: CONFIRM. I missed it. The local ΔS evaluates 4 cosines (2 plaquettes × before/after); the whole lattice evaluates 2 × 64 = 128. "Four cosines replace 128".
- B-3: CONFIRM. I missed it. Madras–Sokal error τ√(2(2W+1)/N) with τ ≈ 33, W ≈ 200, N = 3000 is ≈ 17. The long run's 34.9 agrees with 33.3 and cannot show that 33.3 "was uncertain"; the sentence's logic is wrong, and B's wording fixes it.
- B-4: CONFIRM. I missed it. Ch 12 line ~559: the display ends with "," and the next sentence starts "This rises". The second bullet (the heading "Compared with Chapter 4") needs no change, as B says.
- B-5: CONFIRM (= C-15).
- B-6: CONFIRM, low confidence. Lüscher 1982 (CMP 85, 39) constructs the charge for SU(2) lattice fields in 4D, so citing it for the 2D U(1) geometric charge is loose. The same applies to Ch 12 line ~204.
- B-7: = A-16 (see there).
- B-8: CONFIRM. I noticed it and did not report it. Ch 9's ring uses `θ_x → θ_x + α_{x+1} − α_x`; Ch 11/12 use `+α(x) − α(x+μ̂)`. The B-1/C-16 fix (U = e^{−iagA}) does not change Ch 12's angle rule, so B-8's fix in Ch 9 stays valid.
- B-9: CONFIRM (= C-10).
- B-10: = A-13.
- B-11: = A-12.
- B-12: = A-8.
- B-13: = A-10.
- B-14: = A-21 bullet 2 = C-8.
- B-15: = A-9.
- B-16: = A-7.
- B-17: = A-11.
- B-18: CONFIRM. I noticed it and did not report it. At the Gaussian point M = diag(−2, −ε), so the `[g]` are the RG eigenvalues `y` (minus the eigenvalues of M).
- B-19: = A-6.
- B-20: = A-5.
- B-21: = A-4.
- B-22: CONFIRM. I missed it. Ch 2 lines 834–838: "is the five-point derivative [display] approximates …" has two main verbs; "which approximates" fixes it.
- B-23: = A-2.
- B-24: = A-19.
- B-25: = A-20.
- B-26: CONFIRM. I missed it. Ch 8's opening (line 7) says it uses Ch 4's dimensional regularization and the β functions of Chs 5 and 6, and §8.2.3 uses Ch 6's λ(t). Ch 11's opening (line 5) uses Ch 4's power counting and surface terms and Ch 10's running coupling. The table rows understate both.
- B-27: = A-12.
- B-28: = A-21 bullet 4.
- B-29: = A-1.

## My own findings after the review

- WITHDRAW, in part: C-17's Madras–Sokal half. THEORY.md's Further reading, which the PDF merges into the bibliography, already lists N. Madras and A. D. Sokal, "The pivot algorithm …", J. Stat. Phys. 1988, so "Madras and Sokal (1988)" is auto-cited correctly. The Lüscher (1998) half stands (= A-18) and is stronger than I wrote: the autocite would attach it to the 1982 paper.
- Kept; nobody contradicted them, though A's and B's Ch 6/Ch 8 passes did not flag them:
  - C-1: Ch 6 "coefficients beyond the first … scheme dependent", against §5.3.2 and Ch 10.
  - C-3: Ch 6's "lattice simulations (Chapter 12) saw it" — Ch 12 shows no φ⁴ triviality simulation.
  - C-4 and C-29: m vs m² wording.
  - C-5: "ratio … is small" should be "close to 1".
  - C-9: Ch 8 line 61, "V_eff … the sum of all 1PI graphs", without the sign. B and A judged Ch 8's sign usage correct elsewhere, and so do I; line 61 alone is loose.
  - C-12: 't Hooft ξ-averaging; low confidence.
  - C-21: the Introduction's "flips the sign of the anomaly".
  - C-26: Ex 3.25 "≈ 0.13" should be 0.09–0.10.
  - C-30: Ch 6's link to §5.3.1 for the MOM coupling.
  - C-8 second bullet: "within 2%" (trivial).
- Missed by me, found by the others: A-9/B-15, A-11/B-17 (I had wrongly judged it no clash), A-14, A-15, A-17, B-2, B-3, B-4, B-6, B-8, B-18, B-22, B-26.
