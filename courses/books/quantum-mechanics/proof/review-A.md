# Review by A of B.md and C.md (quantum-mechanics)

Checks in this pass: re-ran the numbers for B-2 (⟨Φ⁺|(n·σ)⊗(n·σ)|Φ⁺⟩ = 0 for n = (x̂+ŷ)/√2), C-19 (1/√(2.98e27) = 1.83e-14), counted the B-11 links (40 in Ch 9, 7 elsewhere), and read the quoted lines for B-4, B-9/C-5, B-14/C-9, B-17, B-19, B-22/C-10, B-24, B-26, B-28, C-7. Every other item duplicates one of mine (already verified in A.md) or was checked by reading.

## Verdicts on B

- B-1: CONFIRM (= A-26 = C-8).
- B-2: CONFIRM (new; I missed it). For (|00⟩+|11⟩)/√2 the correlation tensor is diag(1, −1, 1); along n = (x̂+ŷ)/√2 on both sides ⟨(n·σ)⊗(n·σ)⟩ = 0 (computed). B's fix is right.
- B-3: CONFIRM (= A-24; C-7 concerns the same exercise). Apply one combined fix: see C-7 below.
- B-4: CONFIRM (new). The printed error (second order − exact) is −λ⁴, minus the first left-out term +λ⁴; the sentence's appositive misnames it.
- B-5: CONFIRM (= C-21). `p` as momentum and as exponent.
- B-6: CONFIRM (= A-25 = C-6). Prefer C-6's exact replacement lines (venue without volume/pages, as the other chapters do).
- B-7: CONFIRM (= A-22). B's fix is good; also change the section text "Pushing the wall in from 0 to a" (A-22).
- B-8: CONFIRM (= A-21 = C-4).
- B-9: CONFIRM (= C-5; new to me). "closer … to the axis" should be "to the nucleus".
- B-10: CONFIRM (= A-23, second half).
- B-11: CONFIRM, low priority (new to me). 40 such links in Ch 9 and 7 elsewhere (grep). The chapter number always matches the target, so no reader is misdirected; changing the text to "§N.k.m" is a consistency improvement, not a correction.
- B-12: CONFIRM (= A-17 = C-3).
- B-13: CONFIRM (= A-15 = C-2). Its record note says the Introduction has no unlinked references; that is wrong (see B-25 / A-5 / C-14), but B-25 covers it.
- B-14: CONFIRM (= C-9; new to me). §7.2.1 covers Hermitian operators only; unitarity is §7.3.1.
- B-15: CONFIRM (part of A-14 = C-1).
- B-16: CONFIRM, low confidence. The Ramsauer–Townsend minimum for Ar is a few tenths of an eV and for Xe about 0.6–0.7 eV; "a fraction of an electronvolt" is safe and costs nothing.
- B-17: CONFIRM (new). §5.1.1 defines x₀, p₀, E₀ = ħω, and the same chapter later uses x₀, p₀ for the coherent centre and E₀ for the ground energy. Minimal fix: drop "E₀ = ħω" (say "and the energy ħω") and rename the scale length (e.g. ℓ); either of B's options is fine.
- B-18: CONFIRM (= A-8 = C-17).
- B-19: CONFIRM (new). Finite-well levels are numbered from 0 elsewhere in the chapter; "with n = k + 1" once is the smallest fix.
- B-20: CONFIRM (= A-9).
- B-21: CONFIRM (= A-6 = C-16).
- B-22: CONFIRM (= C-10; new to me). §3.4.3 never says this; §3.3.2 is the right target.
- B-23: CONFIRM (= A-2 = C-15).
- B-24: CONFIRM (new; serious). Bell's theorem excludes *local* hidden variables; de Broglie–Bohm hidden positions reproduce all predictions. B's fix is right.
- B-25: CONFIRM (= A-5 = C-14).
- B-26: CONFIRM (new). Line 94: hydrogen's binding energy is 13.598 eV; 13.605693 eV is R∞hc. B's fix is fine (or simply "13.6 eV").
- B-27: CONFIRM (= A-27 = C-13). B's fix is the most complete (also Ch 11 → (4), (6)); use it, plus C-13's softening of "Chapter 6 is a branch that nothing later needs".
- B-28: CONFIRM (new). §8.3.2 and §12.3.3 do introduce density matrices, so "leaves density operators for later" (Intro l. 842) and Ch 3 l. 995 overstate.
- B-29: CONFIRM (= A-12 = C-12).
- B-30: CONFIRM (= A-29 = C-20).

## Verdicts on C

- C-1: CONFIRM (= A-14; with B-15).
- C-2: CONFIRM (= A-15 = B-13).
- C-3: CONFIRM (= A-17 = B-12).
- C-4: CONFIRM (= A-21 = B-8). C's fix wording is the clearest of the three.
- C-5: CONFIRM (= B-9).
- C-6: CONFIRM (= A-25 = B-6). Use C's replacement lines.
- C-7: AMEND (same exercise as A-24 = B-3). "Does not treat" contradicts §10.3.2, but the exercise's physics also needs the A-24/B-3 correction. Combined fix for the exercise: "Real hydrogen's `n = 2` level is not exactly degenerate: fine structure, whose size [§10.3.2](10-hydrogen.md#1032-lines-in-vacuum-and-in-air) computed (Example 10.17), lifts `2p₃/₂` by about `4.5 × 10⁻⁵ eV` above the pair `2s₁/₂`, `2p₁/₂`, which the Lamb shift separates by only about `4.4 × 10⁻⁶ eV`. Estimate the field above which the Stark splitting `6eFa₀` exceeds the fine-structure interval, and say what happens below it." Answer: add "The pair `2s₁/₂`, `2p₁/₂` stays degenerate under fine structure, so its mixing stays linear down to fields about ten times weaker; only below the Lamb-shift scale does it become quadratic."
- C-8: CONFIRM (= A-26 = B-1).
- C-9: CONFIRM (= B-14).
- C-10: CONFIRM (= B-22).
- C-11: CONFIRM (= A-1).
- C-12: CONFIRM (= A-12 = B-29).
- C-13: CONFIRM (= A-27 = B-27). Merge with B-27's table edits.
- C-14: CONFIRM (= A-5 = B-25).
- C-15: CONFIRM (= A-2 = B-23).
- C-16: CONFIRM (= A-6 = B-21).
- C-17: CONFIRM (= A-8 = B-18).
- C-18: CONFIRM (= A-10).
- C-19: CONFIRM (new to me; I had passed over it). 1/|α| = 1/√(2.98e27) = 1.8e-14: "a few parts in 10¹⁴".
- C-20: CONFIRM (= A-29 = B-30).
- C-21: CONFIRM (= B-5).

## My own findings

- A-19 (Ch 9 Ex 9.21 deuteron): WITHDRAW. B and C both read the two-sentence wording as acceptable, and on rereading there is no causal "which is why"; the juxtaposition alone is not an error.
- A-11 (Ch 5 "the finite-difference method … errs low"): KEEP, but low priority. C reads it as oscillator-specific; the sentence is nonetheless stated for "the finite-difference method" in general, which Ch 4 Example 4.20 contradicts. A two-word qualifier ("for the oscillator") fixes it.
- A-24: superseded by the combined C-7 fix above (= B-3).
- A-27: superseded by B-27 + C-13.
- All my other findings stand. Not found by B or C (still mine alone): A-3, A-4, A-7, A-13, A-16, A-20, A-28, A-30, plus the A-22 note on the section text and the A-23 suggestion to stop printing the LAPACK garbage.
- Found by others and missed by me: B-2, B-4, B-5/C-21, B-9/C-5, B-11, B-14/C-9, B-16, B-17, B-19, B-22/C-10, B-24, B-26, B-28, C-7 (partly), C-19.

## Tally
B: 30 CONFIRM, 0 AMEND, 0 REJECT. C: 20 CONFIRM, 1 AMEND (C-7), 0 REJECT. Own: 1 WITHDRAW (A-19).
