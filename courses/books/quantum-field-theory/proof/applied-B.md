# Applied by B (chapters 05–08, ch05–ch08.py)

## 05-feynman-diagrams.md
- A-12 → 05 line ~189, 210, 212: "Since H₀|0⟩ = 0 … = U(0, −T)|0⟩" → "Since H₀|0⟩ = E₀|0⟩ (zero for the normal-ordered field Hamiltonian, ω/2 for the one-mode laboratory below), e^{−iHT}|0⟩ = e^{−iE₀T}e^{−iHT}e^{iH₀T}|0⟩ = e^{−iE₀T}U(0, −T)|0⟩"; the two denominators e^{−iE_Ω·2T} → e^{−i(E_Ω − E₀)·2T}, matching line 218 and Example 5.6.
- B-18 → ch05.py line ~583 and 05 Example 5.27 output: "best partial sum S_(n*-1) = S_14 …" → "partial sum before the smallest term, S_(n*-1) = S_14: … S_15: error 2.18e-08 (the best)"; added CHECK that S_15 beats S_14. Output re-pasted. book-check CH=5: ok (12500 words).

## 06-scattering.md
- A-14 = B-16 = C-1 → 06 lines 9 (×2), 40, 244, 287, 298: bare "Chapter 3/4/7" linked ([Chapter 3](03…#331-…) ×2, [Chapter 7](07-dirac-field.md), [Chapter 4](04…#433-…) ×2, and line 287 "Chapter 4 found" → "[§4.3.2](04…#432-…) found").
- C-5 → 06 Exercise 6.4 answer (line ~188): "the square of the value 0.129851" → "the square of the first-order value 0.129854".
- C-4 → 06 after Example 6.11 (line ~411): "The nine other diagrams are disconnected: some external points join directly … belong to the 1 of S" → C's text (six with a tadpole-corrected line, three with a vacuum bubble; none is scattering or contributes to M). ch06.py: two CHECKs added for the 6/3 split (no output change).
- C-6 item 2 → 06 Exercise 6.18 answer (line ~716): "ratio 3.18" → "a ratio of 3.18 from the unrounded errors".
- C-2 → 06 line ~812: "The threshold laws of potential scattering (AQM §6.3.3) show the same two behaviours." → "Potential scattering has its own threshold laws (the advanced quantum mechanics book, §6.3.3): there the elastic cross section tends to the constant `4πa²`."
- B-17 (= C-6 item 1) → 06 Exercise 6.22 answer (line ~828): "|p_f| by −0.7 × 10⁻⁴, relative, and the two nearly cancel" → "|p_f| by 0.7 × 10⁻⁴, relative, in the same direction; since σ ∝ |p_f|/s the two nearly cancel".
- A-15 → 06 §6.4.1 (line ~885): "moving particle 2 to the final state as its antiparticle exchanges the roles of s and t" → "exchanging an incoming particle 2 with an outgoing particle 3, each replaced by its antiparticle (p₂ ↔ −p₃), exchanges the roles of s and t".
- B-15 = C-3 → 06 line ~912: "(Peskin and Schroeder 1995, Section 4.7)" → "Sections 4.7 and 4.8".
- A-13 = B-14 = C-23 → 06 Example 6.25 (line ~914): link §1.3.2 → [§1.4.2](01-why-fields.md#142-a-particle-outside-its-light-cone).
- book-check CH=6: ok (12245 words); no bare refs left; all anchors resolve.

## 07-dirac-field.md
- No accepted finding has its text in Ch 7 (B-12/C-13 edit Ch 10, B-26b edits the Introduction). No bare in-book refs remain (only sister-book §s). No change.

## 08-photons.md
- B-22 (Ch 8 part) → 08 line ~257: "`e` times the Noether current of the global phase symmetry ([§2.3.3] derived the scalar analogue …)." → "…, taken with the sign convention of [§2.3.1](02-classical-fields.md#231-symmetries-and-conserved-currents), where the rotation is `e^{−iα}` and [§2.3.3](…) derived the scalar analogue …".
- C-7 → 08 line ~228: "spanned by `dx^μ` and `dx^ν` … `exp(−ieF_{μν}dx^μdx^ν)`" → "spanned by two small displacements `a^μ` and `b^ν` … `exp(−ieF_{μν}a^μb^ν)`".
- B-13 → 08 line ~294: "`∇²λ = −∇·A`" → "`∇²λ = ∇·A`".
- B-20 = C-29 (Ch 8 part, with A's AMEND) → 08 Further reading: Gupta, Bleuler, Casimir, Lamoreaux, Bressi et al. brought to "Initials Surname, *Title*, Journal, Year." (abbreviated journals spelled out; volume and pages dropped).
- book-check CH=8: ok (12441 words).

## Verification
- book-check CH=5, 6, 7, 8: all ok, 0 failed (12500, 12245, 12465, 12441 words).
- B-work/links.py over book/: all anchors resolve; B-work/bare.py: no bare in-book references left in 05–08.
- site build: `python3 site/build.py --out ~/scratch/qc/books/quantum-field-theory/proof/site-fix-B` → built 369 pages, no errors.

SKIPPED: none.
