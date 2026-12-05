# Applied fixes, C (chapters 09–12 and ch09–ch12.py)

Original copies of the files are in `C-work/orig/`, for diffing.

## 09-angular-momentum.md
- B-11 → all 40 links of the form "[Chapter N](NN-x.md#<section anchor>)": the link text now names the section, e.g. "[§4.4.1](04-square-wells.md#441-…)" and "[§10.1.2](10-hydrogen.md#1012-…)". I made the change by script and checked the context of every one. Targets are unchanged.
- A-20 → Further reading, l. 1029: "*Calculation of Gauss quadrature rules*" → "*Calculation of Gauss Quadrature Rules*" (now the same as Ch 5).
- A-19 → not applied (rejected in decisions.md).

## 10-hydrogen.md and ch10.py
- A-21 = B-8 = C-4 → Exercise 10.9 answer, l. ~270. Rewrote the garbled sentence: "the `2 → 1` line is at `121.502/9 = 13.500 nm`, in the extreme ultraviolet: 121.502 nm is Lyman α for an infinitely heavy nucleus, while hydrogen's 121.568 nm includes the proton's reduced mass and would give 13.508 nm." ch10.py now prints 121.502, 121.568 and 13.508 in the Ex 10.9 line and CHECKs that 121.502/9 equals the Li²⁺ line, that it is 121.502, and that 121.568/9 is 13.508.
- B-9 = C-5 → §10.1.2, l. ~104: "closer the electron comes to the axis" → "… to the nucleus".
- A-22 = B-7, part 1 → §10.4.2, l. ~783: "Pushing the wall in from 0 to `a` raises the level" → "Growing the hard sphere from radius 0 to `a` raises the level".
- A-22 = B-7, part 2 → Exercise 10.25 answer, l. ~839: "A wall at `a` moving outward lowers the energy …" → "Moving the hard sphere's surface outward, from `a` to `a + δ`, raises the energy at the rate `(ħ²/2m)u′(a)²`, the force of the wave on the wall … Growing the sphere from radius 0 to `a` raises it by …".
- A-22, consistency → Exercise 10.25 question: "pushing a hard wall in from `r = 0` to `r = a`" → "growing a hard sphere at the nucleus from radius `0` to `a`".
- A-23 = B-10 → Example 10.20.
  - ch10.py no longer prints the LAPACK-dependent eigenvalues. It now prints "bisection on M: 1s and 2s both off by more than 1 hartree (garbage)".
  - The check now covers both levels being off by more than 1 hartree, plus a new CHECK that the bisection error is within ε‖M‖.
  - The quoted block is re-pasted from the real output.
  - Prose: "returns garbage of exactly the permitted size" → "returns garbage, wrong by more than a hartree yet within the error `ε‖M‖` it is allowed".

## 11-approximation-methods.md and ch11.py
- B-4 → after Example 11.1, l. 49: "The error is almost exactly `−λ⁴`, the first term left out" → "The error (second order minus exact) is almost exactly `−λ⁴`, minus the first term left out".
- A-24 = B-3 + C-7 → Exercise 11.14. Used the combined rewrite from review-A.md.
  - Question: links [§10.3.2](10-hydrogen.md#1032-lines-in-vacuum-and-in-air) and Example 10.17. It says 2p₃/₂ lies about 4.5e-5 eV above the pair 2s₁/₂, 2p₁/₂, which the Lamb shift (about 4.4e-6 eV) separates. "Which this book does not treat" is removed; it occurred nowhere else in 09–12.
  - Answer: added "The pair `2s₁/₂`, `2p₁/₂` stays degenerate under fine structure, so its mixing stays linear down to about `1.4 × 10⁴ V/m`, a field ten times weaker, and turns quadratic only below that."
  - ch11.py prints and CHECKs the Lamb shift (h × 1057.8 MHz = 4.37e-6 eV), the field 1.38e4 V/m, and the ratio 10.4 (CHECKed between 8 and 12).
- B-5 = C-21 → Exercise 11.17 question and answer: the exponent `p` → `q` throughout (`|x|^q`, `2⟨T⟩ = q⟨V⟩`, `V₁s^q`, `qV₁s^{q−1}`, "For `q = 4`").
- C-6 = A-25 = B-6 → Further reading: the four entries (Bender–Wu 1969, Bender–Wu 1973, Dyson 1952, Clementi–Roetti 1974) are now in the "Initials Surname, *Title*, Journal, Year." form, with no volume or pages.

## 12-entanglement-and-bell.md and ch12.py
- C-8 = A-26 = B-1 → all bare references are now links:
  - l. 5: "Sub chapters 12.1 and 12.2" and "12.3 and 12.4" → [§12.1] and [§12.2], [§12.3] and [§12.4].
  - l. 87: "Sub chapter 12.2" → [§12.2].
  - l. 111: "Section 12.2.2" → [§12.2.2].
  - l. 348: "Sub chapter 12.3" → [§12.3].
  - l. 449: "Sub chapter 12.1" → [§12.1].
  - l. 476 and 699: "Section 12.3.2" → [§12.3.2].
  - l. 550: "Section 12.3.3" → [§12.3.3].
  - l. 650: "Section 12.4.3" → [§12.4.3].
  - l. 677: "Sub chapter 12.4" → [§12.4].
  - Every anchor resolves (C-work/anchors.py: bad 0).
- C-10 = B-22 → l. 13: "Quantum particles have no trajectories ([§3.4.3]…)" → "Quantum particles have no trajectories, since position and momentum are never both sharp ([§3.3.2](03-uncertainty.md#332-robertsons-inequality))".
- C-9 = B-14 → l. 48: "`P₁₂` is Hermitian ([§7.2.1](…)) and unitary ([§7.3.1](07-two-level-systems.md#731-unitary-operators-and-the-propagator)): both an observable and a symmetry operation."
- B-2 → Exercise 12.19 answer: "perfectly correlated or anticorrelated along every axis at once" → "correlated perfectly along `x` and `z` and anticorrelated along `y`, so every axis of Alice's has a perfectly correlated partner axis for Bob". ch12.py prints and CHECKs ⟨σ_y⊗σ_y⟩ = −1, and a correlation of 0 along (x + y)/√2 on both sides.
- A-28 → after the §12.4.3 code excerpt, added: "The division assumes `p > 0`, which holds for every state below."
- Word count → to bring Ch 12 back under 12,500 after the links (which count as words), I removed three redundant sentences: "The two combinations treat the labels evenhandedly." (§12.1.1), "All three vanish to rounding." (after Example 12.4), and "Entanglement correlates results but cannot carry a message." (end of §12.4.3).

## Verification
- `make -C quantum-mechanics book-check CH=9`, `10`, `11` and `12`: each ok, with 0 failed checks.
  - Ch 9: 12,267 words; 327 checks.
  - Ch 10: 12,254 words; 269 checks.
  - Ch 11: 12,497 words; 198 checks.
  - Ch 12: 12,496 words; 288 checks.
- C-work/anchors.py over the whole book: bad 0. C-work/unlinked.py on 09–12: nothing left.
- `python3 site/build.py --out ~/scratch/qc/books/quantum-mechanics/proof/site-fix-C`: built 319 pages, with no warnings or errors.

SKIPPED: none, apart from A-19 (rejected).
