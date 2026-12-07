# Review A — cross-review of B.md and C.md (quantum-field-theory)

Verdicts: CONFIRM / AMEND / REJECT. "= X-n" marks duplicates so each fix is applied once; the canonical id to apply is given first where several exist.

## Verdicts on B

- B-1: CONFIRM (= A-23 = C-18). Same four lines; same anchors.
- B-2: CONFIRM (= A-24 = C-17). Re-solved: fixed s² = 0.2311 gives 78.75 GeV; the on-shell quadratic gives 80.47 GeV. Any of the three fix texts works; C-17's is the most complete (it names the physical root).
- B-3: CONFIRM (= A-25). 16·(2√2/3) = (2√2/3)·8/0.5 = 15.085, a coincidence.
- B-4: CONFIRM (= C-19). Known item, still open.
- B-5: CONFIRM. Z₁ = Z₂ keeps the ratio of the bare charges; it does not explain why the charges are opposite. Missed by A.
- B-6: CONFIRM (= A-19 = C-12). The cross term is 2η Re ΣAB*/(st) with ΣAB* = −8u²; checked against Example 10.21's −9.
- B-7: CONFIRM (= A-20 = C-11). Of the three fixes, prefer C-11's full version: cross the μ⁺(p₄) into an incoming μ⁻ (p₂′ = −p₄), so that s → t′, u → s′, t → u′. Also change the later "where `t > 0` and `s < 0`" to "where `u > 0` and `s < 0`". Example 10.23 then compares e⁻μ⁻ with e⁻μ⁻ exactly. I re-derived the map: (t² + u²)/s² → (u′² + s′²)/t′². The minimal fix (rename the reaction to e⁻μ⁺ → e⁻μ⁺ and note that the tree-level |M|² is equal) is acceptable if the coordinator prefers the smaller edit.
- B-8: CONFIRM (= C-15). 1/|q² − m²| has dimension GeV⁻², not that of a time. Either fix works; C-15's wording ("1/ΔE, with ΔE ≈ |q² − m²|/(2E)") is slightly clearer. Missed by A.
- B-9: CONFIRM (= A-21 = C-16). For the anchors, use C-16's list (§7.2.3, §3.3.1, §7.4.1).
- B-10: CONFIRM. Line 42 declares e = −|e| and then writes e = √(4πα) = 0.3028; should be |e|. Missed by A.
- B-11: CONFIRM (= A-22 = C-14). A-22 and C-14 also cover the nucleus "of charge Ze" in §10.3.1; apply the union.
- B-12: CONFIRM (= C-13). Ch 10 line ~671 uses b/d; Ch 7 (line 703) and Ch 9 (line 124) use a/b. Missed by A (I read the passage and did not see the clash).
- B-13: CONFIRM. With A_μ → A_μ + ∂_μλ and A_i = −A^i, the 3-vector becomes A′ = A − ∇λ, so ∇·A′ = ∇·A − ∇²λ, which needs ∇²λ = +∇·A. The book's −∇·A is wrong. Missed by A.
- B-14: CONFIRM (= A-13 = C-23).
- B-15: CONFIRM (= C-3). From memory: P&S §4.7 ends with the Yukawa potential and §4.8 derives the Coulomb potential, where like charges repel. "Sections 4.7 and 4.8" is right. Confidence medium; no copy at hand.
- B-16: CONFIRM (= A-14 = C-1). For anchors, use B-16's (§3.3.1, §4.3.3, §4.3.2).
- B-17: CONFIRM (= C-6 first bullet). s and |p_f| both fall from |p_i| = 0.01 to 0.001 (by 0.99e-4 and 0.66e-4); the net ratio is 10(1 + 0.33e-4) = 10.0003. Use C-6's fix text; it is the clearest. Missed by A.
- B-18: CONFIRM. Example 5.27 prints "best partial sum … S_14: error 2.25e-08; S_15: error 2.18e-08", which contradicts itself. The fix belongs in the program's label. I had judged it acceptable and should not have.
- B-19: CONFIRM (= A-10 = C-28). Take the union of the line lists. B also notes the chapter-level links at lines 443 and 920; fine.
- B-20: CONFIRM (supersedes C-29). Ch 3 quotes titles, Ch 8 adds volume and pages, every other chapter uses "*Title*, Journal, Year". Bring Ch 3 and Ch 8 to the majority form (B-20's fix), not Ch 3 to Ch 8's form.
- B-21: CONFIRM (= A-5 = C-26). The parenthetical note on `02-classical-fields.md#…` self-links = A-7.
- B-22: CONFIRM, merged with A-18 = C-8 for Ch 9 line 26: apply C-8's text there (link §7.2.1 and §2.3.1, "up to an overall sign, which is conventional"). For Ch 8 line 257 and Ch 12 line 448, B-22's half-sentence ("with the sign convention of §2.3.1") is enough. Re-derived: Δψ = +iψ gives −ψ̄γψ.
- B-23: CONFIRM (= A-1 for Ch 1 + A-2 for the Intro). B's fix texts are fine.
- B-24: CONFIRM (= A-16 = C-20). 596 = 16 + 256 + 68 + 256, THEORY.md line ~1325.
- B-25: REJECT, as a style call. The series convention leaves plural and range references plain. The advanced-quantum-mechanics and computational-physics introductions use plain "Chapters 2 and 3", "Chapters 1–3" and so on, with zero linked "[Chapters". The brief's rule targets bare "§N.k" and "Section N.k" and singular "Chapter N". If the coordinator wants pairs linked anyway, B-25's fix is correct as written. (= C-21)
- B-26: CONFIRM (part a = C-22). (a): Ch 11 lines 522 and 750 use β = √(1 + 4m²/Q²). (b): the Intro's "{b_p, b_q†} … for fermions" against Ch 7's a/b. Missed by A.
- B-27: CONFIRM. Trailing space at 11:50; Ch 12 line 898 "a second course" should read "a second course in quantum field theory". Missed by A.

## Verdicts on C

- C-1: CONFIRM (= A-14 = B-16).
- C-2: CONFIRM. AQM §6.3.3 has only the elastic threshold law (δ_l ∝ k^{2l+1}, σ → 4πa²); grep shows no 1/v law and no inelastic channel. "Show the same two behaviours" overclaims. C-2's fix is fine. Missed by A.
- C-3: CONFIRM (= B-15).
- C-4: CONFIRM. Recounted Example 6.11's 10 diagrams as 1 + 6 + 3. The 6 are a free line plus a tadpole on the other pair. The 3 are pairings times a figure-eight, which cancel against the vacuum denominator rather than belong to the "1". The fix text is fine. Missed by A.
- C-5: CONFIRM. 16πe⁻⁸ = 0.0168622 = 0.129854²; 0.129851² = 0.016861. Missed by A.
- C-6: first bullet CONFIRM (= B-17; apply this text). Second bullet CONFIRM: 0.00046/0.00014 = 3.29, against the printed "ratio 3.18". Missed by A.
- C-7: CONFIRM. With summation, F_{μν}dx^μdx^ν ≡ 0; name the two displacements a and b. I saw this and dismissed it as loose notation; it deserves the fix.
- C-8: CONFIRM (= A-18; merged with B-22, see there).
- C-9: CONFIRM. e²/(16π²) = α/4π ≈ 5.8e-4, not α/π. Missed by A.
- C-10: CONFIRM (low). The citation is loose for the same reason as C-2; C-10's fix is fine.
- C-11: CONFIRM (= A-20 = B-7). Apply this fix text (see B-7).
- C-12: CONFIRM (= A-19 = B-6).
- C-13: CONFIRM (= B-12).
- C-14: CONFIRM (= A-22 = B-11).
- C-15: CONFIRM (= B-8). Apply this text.
- C-16: CONFIRM (= A-21 = B-9). Apply this anchor list.
- C-17: CONFIRM (= A-24 = B-2). Apply this text.
- C-18: CONFIRM (= A-23 = B-1).
- C-19: CONFIRM (= B-4).
- C-20: AMEND (= A-16 = B-24). The finding and fix are right, but the stated origin is not. 596 is THEORY.md's own count, "16 + 256 + 68 + 256 index combinations" (THEORY line ~1325, in the ch7 worked-example output); it is not 592 + 4. Fix as in A-16: "checked over every index combination".
- C-21: REJECT as a style call (= B-25, same reasoning).
- C-22: CONFIRM (= B-26a).
- C-23: CONFIRM (= A-13 = B-14).
- C-24: CONFIRM. The skaters' game of catch is repulsive, while the Yukawa potential written just before it is attractive. The analogy explains the range, not the sign, and C-24's added sentence is right. Missed by A.
- C-25: first bullet CONFIRM: "(Lieb and Robinson (1972))" should be "(Lieb and Robinson 1972)", Ch 1 line 538. Second bullet = A-3.
- C-26: CONFIRM (= A-5 = B-21).
- C-27: CONFIRM (= A-9).
- C-28: CONFIRM (= A-10 = B-19).
- C-29: AMEND (= B-20). Do not copy Ch 8's entries, which also deviate (they add volume and pages, with the journal plain). Bring both Ch 3 and Ch 8 to the majority "Initials Surname, *Title*, Journal, Year." form.

## Own findings

Withdrawn: none. Every A finding is independently confirmed by B or C, or stands unchallenged.
- Confirmed by others: A-1 (B-23), A-2 (B-23), A-3 (C-25), A-5 (B-21, C-26), A-9 (C-27), A-10 (B-19, C-28), A-13 (B-14, C-23), A-14 (B-16, C-1), A-16 (B-24, C-20), A-18 (C-8, B-22), A-19 (B-6, C-12), A-20 (B-7, C-11), A-21 (B-9, C-16), A-22 (B-11, C-14), A-23 (B-1, C-18), A-24 (B-2, C-17), A-25 (B-3).
- Found only by A: A-4 (the Intro's "Casimir force … 1.30 mPa", which is a pressure), A-6 (the Example 2.10 label e^{+i0.73}), A-7 (Ch 2 self-links written with the file name), A-8 (Ch 3: the bulk term "push apart" has the wrong direction), A-11 (Ch 4 "[Chapter N](…#section)" wording), A-12 (Ch 5 E₀ in the Gell-Mann–Low denominator), A-15 (Ch 6 crossing described as moving only particle 2), A-17 (Ch 9 "twice the correction"). B, and C (who ran a link-text checker), report no link-text mismatches. A-11 is about "Chapter N" text pointing to a section anchor, which their checkers did not test, so it stands as low-priority style.

Missed by A and found by others: B-5, B-8/C-15, B-10, B-12/C-13, B-13, B-15/C-3, B-17/C-6, B-18, B-20, B-22, B-26/C-22, B-27, C-2, C-4, C-5, C-6 (second bullet), C-7, C-9, C-10, C-24, C-25 (first bullet).

## Counts

On the 56 findings of B and C: CONFIRM 52, AMEND 2 (C-20, C-29), REJECT 2 (B-25, C-21, both the plural-reference style question).
