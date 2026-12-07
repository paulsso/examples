# Review C — cross-review of A.md and B.md (quantum-field-theory)

Every quoted text below was re-located in the book before giving a verdict.

## Verdicts on A

- A-1: CONFIRM (= B-23 Ch 1 part). Missed by me. Δp = 1/(2Δx) gives m/2 at Δx = 1/m; Example 1.23 prints 0.500000. Fix as A or B (same wording).
- A-2: CONFIRM (= B-23 Intro part). Missed by me. Apply one fix only, B-23's Intro wording or A-2's.
- A-3: CONFIRM (= C-25 second item). A's fix ("The slope of U … iK₂(2)/(8π²) = 3.2139 × 10⁻³ i") is the cleanest.
- A-4: CONFIRM. 1.30 mPa is a pressure ("Casimir force … is 1.30 mPa"). Missed by me.
- A-5: CONFIRM (= B-21 = C-26). Eleven bare chapter references in Ch 2, same line list in all three notes.
- A-6: CONFIRM (typo, low priority). Ex. 2.10 prints e^(i 0.73), but the chapter's convention is e^{−iα}. Either the program or the text should change.
- A-7: CONFIRM as optional style (also noted in B-21). Same-chapter links written with the file name do resolve.
- A-8: CONFIRM. Missed by me. E_bulk = L/(2πε²), so F = −dE/dL = −1/(2πε²). That is attraction in the chapter's own sign convention (F = −π/(24L²) is called attractive). So "push the walls apart" has the wrong direction.
- A-9: CONFIRM (= C-27). Same computation: amplitude 0.97272, square 0.94619.
- A-10: CONFIRM (= C-28 = B-19). Apply one fix; B-19's list of anchors is the most complete.
- A-11: REJECT (keep as an optional style choice). "[Chapter 1](01-why-fields.md#142-…)" points to a section inside Chapter 1, so the wording and the target agree. The brief objects only to a mismatch, such as "§3.2" linking into Chapter 4. Changing the text to "§1.4.2" is fine if the coordinator wants it, but it is not an error.
- A-12: CONFIRM (imprecise). Missed by me. Line 189 sets H₀|0⟩ = 0 and line 212 writes e^{−iE_Ω·2T}, but line 218 and Example 5.6 use E_Ω − E₀ with E₀ = ω/2. A's fix is right.
- A-13: CONFIRM (= B-14 = C-23).
- A-14: CONFIRM (= B-16 = C-1). B-16's section-level anchors are the better fix.
- A-15: CONFIRM. Missed by me. s ↔ t needs p₂ ↔ −p₃, i.e. particle 2 crossed out and particle 3 crossed in; crossing particle 2 alone makes the process 1 → 3.
- A-16: CONFIRM (= B-24 = C-20). A's provenance is right: THEORY.md line ~1326 prints "16 + 256 + 68 + 256" = 596. I amend my own C-20 accordingly (see below).
- A-17: CONFIRM. Missed by me: I had accepted "twice the correction it meant to neglect". The neglected term is r sin²θ, and the miss is 2r − r²/4. At cos θ = 0.6 the ratio is 2/sin²θ = 3.1, and Example 9.14's own lines show it (7.14e-5 against 2.23e-4). The two are equal only at 90°. B marked this passage as fine; A is right.
- A-18: CONFIRM (= C-8, overlaps B-22). Combined fix: link §2.3.1 and §7.2.1 (A-18/C-8), and state the sign convention in a half-sentence (B-22).
- A-19: CONFIRM (= B-6 = C-12).
- A-20: CONFIRM (= B-7 = C-11). Either fix works. Keeping the stated moves and renaming the process e⁻μ⁺ → e⁻μ⁺ (A's first option, and B's "alternative minimal fix") is the smaller edit. If the μ⁺ is crossed instead, the variable map changes (s → t′, u → s′, t → u′) and the "physical regions" sentence must change too (C-11 and B-7 give the text).
- A-21: CONFIRM (= B-9 = C-16).
- A-22: CONFIRM (= B-11 = C-14). The A/C fix also covers the "nucleus of charge Ze" sentence; B-11 covers line 9 only.
- A-23: CONFIRM (= B-1 = C-18).
- A-24: CONFIRM (= B-2 = C-17). I recomputed both readings: 78.75 GeV with the angle held fixed, 80.47 GeV from the on-shell quadratic.
- A-25: CONFIRM (= B-3). Missed by me. 15.085 = (2√2/3)·8/0.5 for μ = 2, λ = 0.5, and also 16·(2√2/3) = L·S₀ at L = 16 in §12.1.3; the equality is a coincidence. This edit goes into the same sentence as A-23/B-1/C-18 at line 98, so apply them together: "[§12.1.3](#1213-…) meets the tension again, as the tunnelling exponent per unit volume."

## Verdicts on B

- B-1: CONFIRM (= A-23 = C-18). Merge with B-3/A-25 at line 98.
- B-2: CONFIRM (= A-24 = C-17).
- B-3: CONFIRM (= A-25).
- B-4: CONFIRM (= C-19, known item).
- B-5: CONFIRM (imprecise). Z₁ = Z₂ makes charge renormalization universal, which keeps the bare-charge ratio. It does not explain why the electron and proton charges are opposite in the first place. I had read the sentence as acceptable; B's fix is better.
- B-6: CONFIRM (= A-19 = C-12).
- B-7: CONFIRM (= A-20 = C-11). See the note on A-20 for which fix to choose.
- B-8: CONFIRM (= C-15). Either 2E/|q² − m²| (B) or "1/ΔE with ΔE ≈ |q² − m²|/(2E)" (C) works.
- B-9: CONFIRM (= A-21 = C-16).
- B-10: CONFIRM (imprecise). Missed by me. "e = −|e| … so e = √(4πα) = 0.3028" contradicts itself; write |e| = √(4πα). The ch09.py print label could also say |e|.
- B-11: CONFIRM (= A-22 = C-14).
- B-12: CONFIRM (= C-13).
- B-13: CONFIRM (error-level sign, imprecise severity is fine). Missed by me. With A_μ → A_μ + ∂_μλ and A_i = −A^i, the 3-vector goes A → A − ∇λ, so ∇·A′ = ∇·A − ∇²λ. Removing the divergence therefore needs ∇²λ = +∇·A; the text has −∇·A.
- B-14: CONFIRM (= A-13 = C-23).
- B-15: CONFIRM (= C-3). Neither of us could check against a copy of the book; both from memory.
- B-16: CONFIRM (= A-14 = C-1); prefer B's anchors.
- B-17: CONFIRM (= C-6 first item). B's wording ("in the same direction; since σ ∝ |p_f|/s the two nearly cancel") is better than mine; use B-17.
- B-18: CONFIRM (imprecise). Example 5.27's output line labels S₁₄ "best" while printing a smaller error for S₁₅ in the same line, and Example 5.28 gives the best as N = 15. I noted both values but missed that the label is wrong. Fix in ch05.py as B says.
- B-19: CONFIRM (= A-10 = C-28).
- B-20: CONFIRM (= C-29, extended). B is right that Ch 8 differs from the majority too: italic title, but with volume and pages instead of journal name and year. Make all chapters use one style.
- B-21: CONFIRM (= A-5 = C-26). Its optional note duplicates A-7.
- B-22: CONFIRM. It covers the Ch 9 part of A-18/C-8 and adds Ch 8 line 257 and Ch 12 line 448, which I missed. Apply the half-sentence convention note in all three places, plus the Ch 9 link change from A-18/C-8.
- B-23: CONFIRM (= A-1 + A-2).
- B-24: CONFIRM (= A-16 = C-20). B's count, 1092 + 272 + 272 = 1636, is a usable replacement number, although "every index combination" is safer.
- B-25: CONFIRM (= C-21). Whether to link ranges and lists is the coordinator's call. Pairs such as "Chapters 5 and 9" should be linked.
- B-26: CONFIRM. (a) = C-22; (b) {b_p, b_q†} "for fermions" is new, missed by me, and valid given B-12/C-13.
- B-27: CONFIRM. Missed by me. Ch 12 line 898 ends "…that belongs to a second course." while the book's fixed phrase is "a second course in quantum field theory"; Ch 11 line 50 has a trailing space.

## My own findings

- Withdrawn: none. Nothing in A or B shows any of my findings to be wrong.
- C-20, amended: my claim that 596 "appears nowhere else" was wrong. THEORY.md's Chapter 7 worked example prints 16 + 256 + 68 + 256 = 596 (A-16, B-24). The finding stands, and so does the fix ("every index combination").
- C-6, first item: superseded by B-17's better fix. The second item, the Exercise 6.18 ratio 3.18 printed from rounded inputs, stands; it is minor.
- Found only by me (the others did not flag them):
  - C-2 and C-10: callbacks to the advanced QM book's §6.3.3 claim content that section does not have (the 1/v law and production thresholds). A and B checked only that the section exists.
  - C-4: Ch 6, the nine non-connected first-order diagrams.
  - C-7: Ch 8, F_{μν}dx^μdx^ν vanishes as written.
  - C-9: Ch 9, e²/16π² = α/4π, not α/π.
  - C-24: Ch 1, the skater analogy suggests repulsion for an attractive Yukawa potential.
  - C-5: Exercise 6.4 compares with the numerical 0.129851 where it should use the first-order 0.129854.
  - C-25 first item: Ch 1, "(Lieb and Robinson (1972))".
- Missed by me, found by A and/or B: A-1/A-2/B-23 (factor 2 in Δp), A-4, A-6, A-8, A-12, A-15, A-17, A-25/B-3, B-5, B-10, B-13, B-18, B-22 (Ch 8 and Ch 12 parts), B-26(b), B-27.

## Counts

Verdicts on the other 52 findings (A: 25, B: 27): CONFIRM 51, AMEND 0, REJECT 1 (A-11, a style choice, not an error). Own: 0 withdrawn, 1 amended in wording (C-20), 1 superseded by a better fix (C-6 item 1 → B-17).
