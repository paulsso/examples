# Review by B of A.md and C.md (quantum-field-theory)

Counts: 54 verdicts on the others' findings (A-1…A-25, C-1…C-29): CONFIRM 53, AMEND 0, REJECT 1 (A-11). The fixes chosen for a few duplicates are noted.
My own findings: none withdrawn. B-18 kept, but at low priority (A and C both read Ch 5 as consistent).

## Verdicts on A

- A-1: CONFIRM (= B-23 Ch 1 part; C missed it). Δp = 1/(2Δx) = m/2 at Δx = 1/m. Matches Ch 1 line 97 and Example 1.23 (0.500000).
- A-2: CONFIRM (= B-23 Intro part). A's fix and mine say the same thing; either one.
- A-3: CONFIRM (= C-25b; I missed it). ∂_tD = m²tK₂(ms)/(4π²s²) has slope K₂(2)/(16π²) = 1.607e-3 at r = 2. 3.2139e-3 = K₂(2)/(8π²) is the slope of U/i. Use A's fix.
- A-4: CONFIRM (missed). 1.30 mPa is a pressure; Ch 8 itself says "pressure".
- A-5: CONFIRM (= B-21 = C-26).
- A-6: CONFIRM (missed). Example 2.10 prints "e^(i 0.73)" while §2.3.1 uses e^{−iα}. Prefer A's text-only alternative ("either sense of rotation leaves ℒ unchanged"), so ch02.py need not change.
- A-7: CONFIRM (= the optional note in B-21). Style only; low priority.
- A-8: CONFIRM (missed). E_bulk = L/(2πε²) gives −dE/dL = −1/(2πε²) < 0. By the chapter's own sign rule (F = −π/(24L²) < 0 is "attract") that is a pull, not "push apart". A's fix is right.
- A-9: CONFIRM (= C-27; missed). Recomputed: det√K = 2, det(√2·1) = 2√2, det((√K + √2)/2) = 2.51368. The stated formula gives 0.97272; its square, 0.94619, is the printed 0.946192.
- A-10: CONFIRM (= B-19 = C-28).
- A-11: REJECT. The chapter-level "[Chapter N](file#section)" form is the pattern BOOKS.md itself shows: `[Chapter 5](05-pendulum.md#52-…)`. Text and file agree (my links.py checks Chapter N against the file, and C's checker agrees). Chs 6, 11 and 12 use the same form, so changing only Ch 4 would make the book less consistent. At most an optional book-wide style decision.
- A-12: CONFIRM (missed). Line 189 assumes H₀|0⟩ = 0 and line 212 follows it (e^{−iE_Ω·2T}), but line 218 and Example 5.6 (E_Ω − ω/2) use E₀ ≠ 0. A's fix makes the two agree. Low severity.
- A-13: CONFIRM (= B-14 = C-23).
- A-14: CONFIRM (= B-16 = C-1).
- A-15: CONFIRM (noticed it while reading, did not record it). Moving only particle 2 gives a 1 → 3 process; s ↔ t needs p₂ ↔ −p₃.
- A-16: CONFIRM (= B-24 = C-20). C's observation that Ch 9 Example 9.11 checks 592 makes it plainer that 596 matches nothing. "every index combination" is the safe fix.
- A-17: CONFIRM (missed; I accepted "twice" as the course-errors correction). Exact − shortcut = 2r − r²/4. The neglected mass term is r sin²θ, so the ratio is 2/sin²θ = 3.1 at cos θ = 0.6 (Example 9.14: 2.23e-4 against 7.14e-5). "twice" holds only at 90°.
- A-18: CONFIRM (= C-8; overlaps B-22). Merge with B-22: point the link at §7.2.1 and make the sign convention explicit. C-8's wording does both; use it, and apply B-22's half-sentence in Chs 8 and 12, which A and C did not cover.
- A-19: CONFIRM (= B-6 = C-12). Spinor sum ΣAB* = −45000 = −8u² at √s = 10 GeV, cos θ = 0.5 (B-work/bhabha_int.py).
- A-20: CONFIRM (= B-7 = C-11). Either fix works. A's "rename to e⁻μ⁺ → e⁻μ⁺ and note the same tree-level |M|²" is the smallest. If C's alternative (cross the μ⁺ instead) is chosen, C's companion change "u > 0 and s < 0" must go with it. I checked that this is right: s′ = old u > 0, t′ = old s < 0.
- A-21: CONFIRM (= B-9 = C-16).
- A-22: CONFIRM (= B-11 = C-14). The extra point about the nucleus "of charge Ze" with e < 0 is right too.
- A-23: CONFIRM (= B-1 = C-18).
- A-24: CONFIRM (= B-2 = C-17). Same numbers (78.75 against 80.47 GeV).
- A-25: CONFIRM (= B-3).

## Verdicts on C

- C-1: CONFIRM (= A-14 = B-16).
- C-2: CONFIRM (missed). AQM §6.3.3 "Low Energy and the Scattering Length" has only the elastic threshold law δ_l ∝ k^{2l+1} and no 1/v law or production threshold; grep "1/v", "inelastic", "absorb" in AQM 06-scattering.md finds nothing. C's fix is right.
- C-3: CONFIRM (= B-15). From memory; medium confidence, as both of us say.
- C-4: CONFIRM (missed), low severity. Of the nine, three are external pairings times a figure-eight vacuum bubble, which the denominator removes, not "the 1". Six are a free line plus a tadpole-corrected line. C's fix is fine.
- C-5: CONFIRM (noticed, not recorded). 0.129851² = 0.016861; 16πe⁻⁸ = 0.0168622 is the square of the first-order 0.129854.
- C-6: CONFIRM. (a) = B-17; C's and my fixes are equivalent. (b) 0.00046/0.00014 = 3.29, not 3.18; missed by me.
- C-7: CONFIRM (missed). F_{μν}dx^μdx^ν with one symbol for both sides vanishes by antisymmetry; the two sides need different names (a^μ, b^ν).
- C-8: CONFIRM (= A-18, part of B-22). Use C's wording.
- C-9: CONFIRM (missed). e²/(16π²) = α/(4π) ≈ 0.06%, not α/π. C's fix is right.
- C-10: CONFIRM (missed), low. Same looseness as C-2 for production thresholds; C's fix is fine.
- C-11: CONFIRM (= A-20 = B-7); see A-20 for which fix.
- C-12: CONFIRM (= A-19 = B-6). C grades it a typo and A and I an error; the fix is the same.
- C-13: CONFIRM (= B-12).
- C-14: CONFIRM (= A-22 = B-11).
- C-15: CONFIRM (= B-8).
- C-16: CONFIRM (= A-21 = B-9).
- C-17: CONFIRM (= A-24 = B-2).
- C-18: CONFIRM (= A-23 = B-1).
- C-19: CONFIRM (= B-4).
- C-20: CONFIRM (= A-16 = B-24).
- C-21: CONFIRM (= B-25).
- C-22: CONFIRM (= B-26a).
- C-23: CONFIRM (= A-13 = B-14).
- C-24: CONFIRM (missed). The game-of-catch picture repels, while the potential just written, −g²e^{−Mr}/(4πr), attracts (§6.4.1). The picture gives the range, not the sign. C's added sentence is right.
- C-25: CONFIRM. (a) nested parentheses "(Lieb and Robinson (1972))": missed. (b) = A-3.
- C-26: CONFIRM (= A-5 = B-21).
- C-27: CONFIRM (= A-9).
- C-28: CONFIRM (= A-10 = B-19). C also lists line 703 ("from §3.2.1"), which is in my list too.
- C-29: CONFIRM (= B-20). C correctly notes that Ch 8 uses italics for the title (not quotes) but adds volume and pages. The target style is the majority form of Chs 5, 7 and 9–12, as B-20 says. Make Ch 3 and Ch 8 match each other at least, since the bibliography merges the same three papers.

## My own findings

Withdrawn: none.

Confirmed by both A and C: B-1, B-2, B-3 (A only), B-4 (C), B-6, B-7, B-8 (C), B-9, B-11, B-12 (C), B-14, B-15 (C), B-16, B-17 (C), B-19, B-20 (C), B-21, B-23 (A), B-24, B-25 (C), B-26a (C).

Found only by me (still stand, re-checked):
- B-5: the charge-universality claim in §11.4.
- B-10: Ch 9 says e = −|e| and then e = √(4πα) = 0.3028.
- B-13: Ch 8 Coulomb gauge. With A_μ → A_μ + ∂_μλ, the vector A → A − ∇λ, so ∇·A′ = ∇·A − ∇²λ and the condition is ∇²λ = +∇·A. Re-checked: A^i = −A_i.
- B-18: Ch 5 Example 5.27 prints "best partial sum … S_14" with the smaller S_15 error beside it. Low priority.
- B-22: the parts in Ch 8 and Ch 12, beyond the Ch 9 link of A-18/C-8.
- B-26b: the Intro's "{b_p, b_q†} … for fermions" against Ch 7's a/b.
- B-27: Ch 12 line 898 "a second course" not followed by "in quantum field theory"; trailing space in Ch 11 line 50.

Found by the others and missed by me: A-3/C-25b, A-4, A-6, A-8, A-9/C-27, A-12, A-15, A-17, C-2, C-4, C-5, C-6b, C-7, C-9, C-10, C-24, C-25a.
