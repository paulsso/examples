# Review B: cross-review of A.md and C.md (quantum-mechanics)

Verdicts on every finding of A and C, then my own findings (withdrawals, misses).
Re-checks were done against the book files and with quick computations (B-work scripts and Python one-liners).

## Verdicts on A

- A-1: CONFIRM (= C-11). I missed it. Re-read Intro l. 265–267 and Ex 1.19: 50.9° belongs to 54 eV (0.1669 nm); asin(0.1226/0.215) = 34.77° for 100 eV. A's fix is fine.
- A-2: CONFIRM (= B-23 = C-15). τ(1 mm) = 0.0173 s.
- A-3: CONFIRM. Ch 2 l. 79 says "continuous slopes except at infinite steps of the potential", and Ch 4's delta well has a kink. The fix is right.
- A-4: CONFIRM (language, imprecise). The column headings of Example 2.3 are wave functions; the sentence names densities. I saw this and had judged it tolerable, but A's fix is clearer.
- A-5: CONFIRM (= B-25 = C-14).
- A-6: CONFIRM (= B-21 = C-16).
- A-7: CONFIRM (cosmetic, typo). In-chapter links in Ch 3 carry the file name; they work, and the brief's convention writes `(#…)`. Low priority.
- A-8: CONFIRM (= B-18 = C-17). For a single fix, use C-17's wording, which is the clearest of the three.
- A-9: CONFIRM (= B-20). Either fix works. I prefer A's option of switching to level 3 (odd, P = 0.07016, recomputed), because that makes the exercise use the formula it asks for. ch04.py must change with it.
- A-10: CONFIRM (= C-18; listed in B-13's "same pattern elsewhere" note).
- A-11: CONFIRM. I had read §5.4.2 as oscillator-specific, but l. 874 "The finite-difference method is not; it errs low." is stated in general and contradicts Example 4.20 (levels 0–2 above the exact ones). A's fix is right.
- A-12: CONFIRM (= B-29 = C-12).
- A-13: CONFIRM (minor). exp(57.226) = 7.13 × 10²⁴, so "≈ 10²⁴" is loose. The fix "≈ 7 × 10²⁴" matches Ex 6.17.
- A-14: CONFIRM (= C-1 = B-15 + Ch 6 part of B-13).
- A-15: CONFIRM (= C-2 = B-13).
- A-16: CONFIRM, optional (low). The journal was "Proceedings of the Cambridge Philosophical Society" in 1939 and took the name "Mathematical Proceedings…" in 1975. Either form is defensible.
- A-17: CONFIRM (= C-3 = B-12).
- A-18: CONFIRM, both parts. (1) Ch 8 l. 818 says "latitude `z = cos 2α`", but §8.3.1 defines latitude as an angle; "height" is right. (2) l. 882 says "Turn it 90° about x, then 90° about y", while R_x(90°)R_y(90°) applies y first. Example 8.25's "first order carries +z to +x" agrees with the y-then-x physical order: x-then-y takes z → −y. A's fix, swapping the prose order, is right.
- A-19: CONFIRM as optional (typo or imprecise at most). C and I judged the Ch 9 wording acceptable because it states no causal link. A's rewording removes the risk of reading one in, at no cost.
- A-20: CONFIRM. grep shows "Calculation of Gauss Quadrature Rules" (Ch 5 l. 974) against "…Gauss quadrature rules" (Ch 9 l. 1029). Unify them.
- A-21: CONFIRM (= B-8 = C-4).
- A-22: CONFIRM (= B-7). **AMEND my B-7** to include A's second fix, to §10.4.2 l. ~783 ("Pushing the wall in from 0 to `a`" → "Growing the hard sphere from radius 0 to `a`"). Without it the source of the confusion in the answer remains.
- A-23: CONFIRM (= B-10 + known item). Its fix (print only a platform-independent statement) is better than mine; adopt A-23's.
- A-24: CONFIRM (= B-3 = C-7). Apply one combined fix: A-24's reworded question and answer, plus C-7's callback to §10.3.2 in place of "which this book does not treat".
- A-25: CONFIRM (= B-6 = C-6). Use C-6's explicit four replacement lines.
- A-26: CONFIRM (= B-1 = C-8).
- A-27: CONFIRM (= B-27 = C-13). For the complete table, use C-13's fix: it also adds Ch 11 → (6) and Ch 6 "Used by (11)". B-27 also adds Ch 11 → (4), which Ch 11's opening ("the wells of Chapter 4") supports.
- A-28: CONFIRM, optional (low). It is a module bug that the excerpt reproduces faithfully, and no printed number is wrong.
- A-29: CONFIRM (= B-30 = C-20).
- A-30: CONFIRM. Examples 1.8 (`4.9651142317`) and 1.9 (`6.493939402267`) print more than eight digits; the Intro's "at most about eight" is untrue as stated. A's fix is fine.

## Verdicts on C

- C-1: CONFIRM (= A-14 = B-15 + B-13 part).
- C-2: CONFIRM (= A-15 = B-13).
- C-3: CONFIRM (= A-17 = B-12).
- C-4: CONFIRM (= A-21 = B-8). Any of the three fixes works; C's shows the derivation.
- C-5: CONFIRM (= B-9).
- C-6: CONFIRM (= A-25 = B-6). Its replacement lines are ready to paste.
- C-7: CONFIRM (merge with A-24 = B-3). "Which this book does not treat" contradicts §10.3.2 and Example 10.17. Apply C-7's callback together with A-24's physics correction.
- C-8: CONFIRM (= A-26 = B-1).
- C-9: CONFIRM (= B-14).
- C-10: CONFIRM (= B-22). C and I read Ch 3 independently and found no statement about trajectories. I now rate it medium confidence.
- C-11: CONFIRM (= A-1).
- C-12: CONFIRM (= A-12 = B-29).
- C-13: CONFIRM (= A-27 = B-27). This is the preferred fix; optionally add Ch 11 → (4) from B-27.
- C-14: CONFIRM (= A-5 = B-25).
- C-15: CONFIRM (= A-2 = B-23).
- C-16: CONFIRM (= A-6 = B-21).
- C-17: CONFIRM (= A-8 = B-18). This is the preferred wording.
- C-18: CONFIRM (= A-10).
- C-19: CONFIRM. 1/√(2.98 × 10²⁷) = 1.83 × 10⁻¹⁴, i.e. a few parts in 10¹⁴. I had let "parts in 10¹³" pass. The fix is fine.
- C-20: CONFIRM (= A-29 = B-30).
- C-21: CONFIRM (= B-5). I prefer C's letter `q`.

## My own findings

Withdrawn: none.

Revised:
- B-7: amended to include A-22's fix of the §10.4.2 sentence (see A-22).
- B-10: superseded by A-23's fix.
- B-11 (Ch 9 "[Chapter N](…#section)" links): A's anchor script accepts these, because the link text names the right chapter. They do not disagree with the target's number, only with its level (chapter text, section link). I keep B-11 but downgrade it to optional and cosmetic (typo).

Found only by me, so far unconfirmed by A or C; the editor should weigh these:
- B-2 (Ch 12 Ex 12.19, Φ⁺ "correlated along every axis"): error. Re-checked: for n = (1,1,0)/√2, ⟨Φ⁺|(n·σ)⊗(n·σ)|Φ⁺⟩ = n_x² − n_y² + n_z² = 0.
- B-4 (Ch 11 after Ex 11.1, "−λ⁴, the first term left out"): imprecise.
- B-16 (Ch 6, Ramsauer–Townsend "about 1 eV"): low confidence, from memory.
- B-17 (Ch 5, `x₀`, `p₀`, `E₀ = ħω` reused as the coherent-state centre and the ground energy): imprecise.
- B-19 (Ch 4 §4.2.3, `E_n … n²π²` against the 0-based level labels): imprecise.
- B-24 (Ch 2 after Ex 2.2, "Bell … no such hidden position"): error. Bell excludes only *local* hidden variables.
- B-26 (Intro, hydrogen binding energy given as 13.605693 eV rather than 13.598287 eV): imprecise.
- B-28 (Intro and Ch 3: density operators said to be left to a second course, but §8.3.2 and §12.3.3 develop them): imprecise.

Missed by me, found by A or C: A-1/C-11 (Davisson–Germer angle in the Intro), A-3, A-4, A-7, A-11, A-13, A-16, A-18, A-19, A-20, A-28, A-30, C-19, and the "does not treat" half of C-7.

## Duplicate map (apply each fix once)

| Issue | IDs |
|---|---|
| 17 seconds → milliseconds | A-2 = B-23 = C-15 |
| Davisson–Germer angle in the Intro | A-1 = C-11 |
| Li²⁺ 13.500 nm | A-21 = B-8 = C-4 |
| hard-wall sign | A-22 = B-7 |
| deuteron (Ch 4) | A-8 = B-18 = C-17; Ch 9 optional A-19 |
| fine structure, Ex 11.14 | A-24 = B-3 = C-7 |
| WKB prefactor in the Intro | A-12 = B-29 = C-12 |
| dependency table | A-27 = B-27 = C-13 |
| Ex 4.9 | A-9 = B-20 |
| "closer to the axis" | B-9 = C-5 |
| P₁₂ and §7.2.1 | B-14 = C-9 |
| "no trajectories" and §3.4.3 | B-22 = C-10 |
| `p` used as an exponent | B-5 = C-21 |
| Ch 11 citation format | A-25 = B-6 = C-6 |
| Ch 8 table pipes | A-29 = B-30 = C-20 |
| Example 10.20 garbage | A-23 = B-10 |
| unlinked refs, Ch 3 | A-6 = B-21 = C-16 |
| unlinked refs, Ch 4 | A-10 = C-18 (B-13 note) |
| unlinked refs, Ch 6 | A-14 = C-1 = B-15 (+ B-13 note) |
| unlinked refs, Ch 7 | A-15 = C-2 = B-13 |
| unlinked refs, Ch 8 | A-17 = C-3 = B-12 |
| unlinked refs, Ch 12 | A-26 = C-8 = B-1 |
| unlinked refs, Intro | A-5 = C-14 = B-25 |

Counts for A and C (51 findings): CONFIRM 51, AMEND 0, REJECT 0. Several CONFIRMs carry a preference between duplicate fixes; it is noted on each line.
