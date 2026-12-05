# Review C: cross-review of A.md and B.md (quantum-mechanics)

Counts (verdicts on A and B findings): CONFIRM 57, AMEND 3, REJECT 0.
The three AMENDs are A-9 (use B-20's fix), B-6 (drop volume and pages) and B-15 (drop the Ch 5 line 64 item).

Duplicate groups. Apply each fix once, from the entry named first:
- 17 ms, not 17 s (Ch 2): C-15 = A-2 = B-23.
- Davisson–Germer 54 eV vs 100 eV (Intro): C-11 = A-1.
- Li²⁺ line, Ex 10.9: C-4 = A-21 = B-8.
- Deuteron, Ex 4.12: C-17 = A-8 = B-18. A-19 (Ex 9.21) is related; it is optional.
- Hard-wall sign, Ex 10.25: A-22 = B-7.
- Ch 8 table pipes: C-20 = A-29 = B-30.
- "Closer to the axis" (Ch 10): C-5 = B-9.
- WKB prefactor (Intro): C-12 = A-12 = B-29.
- Dependency table (Intro): B-27 = A-27 = C-13. Use B-27's fix, which is the most complete.
- Ch 11 citation format: C-6 = A-25 = B-6. Use A-25's or C-6's fix.
- Fine structure in Ex 11.14: A-24 = B-3, and C-7 is related. Merge them into one fix (see C-7 below).
- "Bell's theorem … no hidden position" (Ch 2): B-24 only.
- "Exactly the permitted size" (Ch 10): A-23 = B-10.
- §3.4.3 "no trajectories" callback (Ch 12): C-10 = B-22.
- §7.2.1 cited for "unitary" (Ch 12): C-9 = B-14.
- `|x|ᵖ` notation (Ch 11): C-21 = B-5.
- Ex 4.9 odd/even: A-9 = B-20.
- Unlinked references, by file:
  - Ch 3: C-16 = A-6 = B-21.
  - Ch 4: C-18 = A-10, plus the Ch 4 list inside B-13.
  - Ch 6: C-1 = A-14, plus B-15 and the Ch 6 list inside B-13.
  - Ch 7: C-2 = A-15 = B-13.
  - Ch 8: C-3 = A-17 = B-12.
  - Ch 12: C-8 = A-26 = B-1.
  - Intro: C-14 = A-5 = B-25.

## Verdicts on A

- A-1: CONFIRM (= C-11). Example 1.19 gives 54 eV → 50.9°; arcsin(0.1226/0.215) = 34.8°.
- A-2: CONFIRM (= C-15 = B-23).
- A-3: CONFIRM. A delta well (Ch 4 §4.3.1) makes ψ′ jump, so "continuous slopes except at infinite steps" is incomplete. A's fix is good.
- A-4: CONFIRM. The sentence names densities, while the column headings and the next paragraph name the wave functions. A's wording is fine.
- A-5: CONFIRM (= C-14 = B-25).
- A-6: CONFIRM (= C-16 = B-21).
- A-7: CONFIRM, cosmetic and optional. There are 15 in-chapter links in Ch 3 that carry `03-uncertainty.md#`. They work; the brief's convention is the short `#…` form.
- A-8: CONFIRM (= C-17 = B-18).
- A-9: AMEND (= B-20). The finding is right, but prefer B-20's fix: "…and evaluate the even-state formula for level 2…". It changes no number and no check in ch04.py. A's fix to level 3 (0.07016) also works but needs a program change.
- A-10: CONFIRM (= C-18).
- A-11: CONFIRM. I missed this. §5.4.2 opens with "The finite-difference method is not; it errs low.", a general claim that Ch 4 Example 4.20 contradicts (levels 0–2 lie above). A's fix is good.
- A-12: CONFIRM (= C-12 = B-29).
- A-13: CONFIRM. e^57.226 = 7.1e24, so "≈ 7 × 10²⁴" is better. Minor.
- A-14: CONFIRM (= C-1; B-15 and B-13 cover part of it). The §6.1.2 slug contains "+" and "=", so the site build should verify the anchor.
- A-15: CONFIRM (= C-2 = B-13).
- A-16: CONFIRM, optional and low. In 1939 the journal was *Proceedings of the Cambridge Philosophical Society*; it was renamed *Mathematical Proceedings* in 1975.
- A-17: CONFIRM (= C-3 = B-12).
- A-18: CONFIRM.
  - (a) "latitude" here means height, so write "height `z = cos 2α`".
  - (b) Order of rotations: about fixed axes, x then y sends +z → −y, which is R_y R_x, the *second* printed product. The text calls R_x R_y "the first order" ("carries +z to +x … just as the book does"), so the description and the products are swapped. A's fix (describe y then x) is right. I checked R_y(90°) on +z → +x, then R_x leaves it.
- A-19: CONFIRM as optional. Ex 9.21 makes no causal claim and is not wrong (B and I accepted it). A's wording adds the real reason (z₀ just above π/2, while 3π/2 is needed for a second s state) and makes it consistent with the C-17 fix.
- A-20: CONFIRM. Ch 5 line 974 has "Calculation of Gauss Quadrature Rules"; Ch 9 line 1029 has "…Gauss quadrature rules". Unify them.
- A-21: CONFIRM (= C-4 = B-8).
- A-22: CONFIRM (= B-7). I missed this. I verified the Wronskian sign in §10.4.2 but not in the exercise. E′ − E = ½u′(a)²δ > 0, so an inner hard sphere growing outward *raises* E, and the answer's "moving outward lowers the energy" is wrong. A's extra change to the §10.4.2 text ("Pushing the wall in from 0 to `a`" → "Growing the hard sphere from radius 0 to `a`") is optional: "in" is defensible from the electron's side, but A's wording is clearer.
- A-23: CONFIRM (= B-10; proof-known item). −3.2e4 is within ε‖M‖ ≈ 1.2e5, not "exactly" that size.
- A-24: CONFIRM (= B-3). Dirac energies depend only on n and j, so 2s₁/₂ and 2p₁/₂ stay degenerate, and Ex 11.14's "shifts become quadratic" is wrong for that pair; the Lamb shift is 4.4e-6 eV. Merge with my C-7. Suggested combined question: "…relativistic fine structure ([§10.3.2](10-hydrogen.md#1032-lines-in-vacuum-and-in-air)) separates `2p₃/₂` from the pair `2s₁/₂`, `2p₁/₂` by `4.53 × 10⁻⁵ eV`…". Use A's answer text for the Lamb-shift remark.
- A-25: CONFIRM (= C-6). Prefer this form (no volume or pages) over B-6's.
- A-26: CONFIRM (= C-8 = B-1).
- A-27: CONFIRM (= C-13). Apply B-27's fuller fix, which also adds (4) and (6) to Ch 11's "Uses".
- A-28: CONFIRM, optional. The excerpt quotes the module's unguarded `branch / p`, which is a known module bug, and no printed number is affected.
- A-29: CONFIRM (= C-20 = B-30).
- A-30: CONFIRM. Many quoted outputs have 10–13 significant digits (Examples 1.8, 1.9, 2.25, 5.15, the Ch 4 energies), so "at most about eight" is false as stated. A's fix is good.

## Verdicts on B

- B-1: CONFIRM (= C-8 = A-26).
- B-2: CONFIRM. I missed this. A script gives ⟨(n·σ)⊗(n·σ)⟩ = 2e-17 ≈ 0 for Φ⁺ = (|00⟩+|11⟩)/√2 with n = (1,1,0)/√2, and ⟨σ_i⊗σ_j⟩ = diag(1, −1, 1). "Perfectly correlated or anticorrelated along every axis at once" is false. B's fix is good.
- B-3: CONFIRM (= A-24; merge with C-7).
- B-4: CONFIRM, minor. The first term left out is +λ⁴, and the error (second order minus exact) is −λ⁴. B's wording is fine.
- B-5: CONFIRM (= C-21).
- B-6: AMEND (= A-25 = C-6). The finding is right, but B's fix keeps "184, 1231–1260", which still breaks the "Initials Surname, *Title*, Venue, Year." form of BOOKS.md and the other chapters. Use A-25's fix: "C. M. Bender and T. T. Wu, *Anharmonic oscillator*, Physical Review, 1969." and the same pattern for the other three entries.
- B-7: CONFIRM (= A-22).
- B-8: CONFIRM (= C-4 = A-21).
- B-9: CONFIRM (= C-5).
- B-10: CONFIRM (= A-23).
- B-11: CONFIRM, imprecise and low priority. I missed this systematic item. "[Chapter N](NN-x.md#nnn-…)" links whose target is a section (about 40 in Ch 9, 7 elsewhere) are the "wording disagreeing with the link target" case in the brief. I had seen Ch 8 line 71 and let it pass. B's scripted fix is good.
- B-12: CONFIRM (= C-3 = A-17).
- B-13: CONFIRM (= C-2 = A-15, with the Ch 4/6/3 lists = C-18/C-1/C-16). B says the Intro has no "Section N.k" form; that is true, and its "Chapter N" references are in B-25.
- B-14: CONFIRM (= C-9).
- B-15: AMEND. The Ch 6 lines 25, 172 and 323 are right (= part of C-1/A-14). Drop the side remark that Ch 5 line 64 ("used by every Chapter 5 function of `qm.py`") is a reference: it names a block of the module, not a part of the book.
- B-16: CONFIRM, low. The Ramsauer–Townsend minima are around 0.2–0.3 eV for Ar and about 0.6–0.7 eV for Xe, so "a fraction of an electronvolt" is safer than "about 1 eV". I did not check this against a source.
- B-17: CONFIRM. Ch 5 defines `E₀ = ħω` in §5.1.1, but E₀ = ½ is the ground state later in the same chapter (Example 5.23, §5.4.2), and `x₀`, `p₀` are reused for the coherent-state centre (§5.3.1, Example 5.21, Ex 5.17). Removing "E₀ = ħω" is the minimum fix; renaming the length scale as B proposes is better.
- B-18: CONFIRM (= C-17 = A-8).
- B-19: CONFIRM. In §4.2.3, "E_n … n²π²/8" counts n from 1 while the chapter's levels are k = 0…5; Example 4.13 silently uses n = k + 1. B's fix is fine.
- B-20: CONFIRM (= A-9). This is the preferred fix.
- B-21: CONFIRM (= C-16 = A-6).
- B-22: CONFIRM (= C-10). B's fix ("…no state has sharp position and momentum at once ([§3.3.2]…)") is better than mine.
- B-23: CONFIRM (= C-15 = A-2).
- B-24: CONFIRM. I missed this. Bell's theorem (§12.4.2) excludes *local* hidden variables, and Ch 12 never discusses hidden positions; de Broglie–Bohm reproduces all predictions with hidden positions. B's fix is good.
- B-25: CONFIRM (= C-14 = A-5).
- B-26: CONFIRM, minor. 13.605693 eV is R∞hc; hydrogen's binding energy is 13.598287 eV (Example 10.13, and the Intro's own line 377).
- B-27: CONFIRM (= A-27 = C-13). This is the fix to apply.
- B-28: CONFIRM. I considered this and wrongly let it pass. §8.3.2 and §12.3.3 do introduce density matrices (ρ = (1 + r·σ)/2, partial trace, purity), so listing "density operators" among the topics left for a second course, and Ch 3's remark, contradict the book. (Ch 3 line 995 is long, so I matched the remark by content.) B's fixes are good.
- B-29: CONFIRM (= C-12 = A-12).
- B-30: CONFIRM (= C-20 = A-29).

## My own findings

Withdrawn: none.

Changes to my own fixes:
- C-7: merge with A-24/B-3. My point ("does not treat" vs §10.3.2) stands, but the physics fix in A-24/B-3 is the main one.
- C-9 and C-10: B-14's and B-22's wordings are equivalent or better; either is fine.
- C-6: use A-25's form.
- C-13: use B-27's form.

Missed by me (found by A or B): A-3, A-4, A-7, A-9/B-20, A-11, A-13, A-16, A-18, A-19 (optional), A-20, A-22/B-7, A-23/B-10, A-24/B-3 (physics part), A-28, A-30, B-2, B-4, B-11, B-16, B-17, B-19, B-24, B-26, B-28.

Unique to me, not found by A or B:
- C-19: Ch 5 "parts in 10¹³" should be "a few parts in 10¹⁴" (1/√2.98e27 = 1.8e-14).
- C-7: the "this book does not treat" wording itself.
