# Cross-review by proofreader B — quantum-field-dynamics

I read A.md and C.md in full and re-checked every category 1–5 item I had not already verified myself: the CP book §10.3.2 text, the Ch 6 lines 231–234, 299–301, 629–631 and 1049–1053, Ch 3 Ex 3.25, and Ch 5 Example 5.5. No repository file was edited.

Verdicts: 51 findings reviewed (A: 21, C: 30). 49 CONFIRM, 2 AMEND (C-1, C-9), 0 REJECT.

## A's findings

- A-1: CONFIRM (= B-29, = C-22). Stray 3-space indent, Intro lines 418–420.
- A-2: CONFIRM (= B-23, = C-23). Prefer the specific anchors of B-23/C-23: `#1132-the-dilute-instanton-gas` for the zero modes and `#1122-gauge-anomalies-must-cancel` for Witten.
- A-3: CONFIRM (= C-24). Missed by me. The display integrates an expression in θ′ with dθ. The fix "∫dθ f(θ) = b, ∫dθ′ (a + bcθ′) = bc, so dθ = (1/c)dθ′" is right.
- A-4: CONFIRM (= B-21, = C-25). Also link line 5 ("Sub chapter 2.1 … 2.4") and line 773 ("Chapters 7 and 12"), as B-21/C-25 list.
- A-5: CONFIRM (= B-20, = C-27). Best anchor: `11-anomalies-instantons.md#1111-two-currents-and-one-triangle`.
- A-6: CONFIRM (= B-19, = C-28).
- A-7: CONFIRM (= B-16, = C-2). 80.4/292.8 = 0.275 = g/2^{5/4}.
- A-8: CONFIRM (= B-12, = C-6).
- A-9: CONFIRM (= B-15). C states the KPSV value is correct but made no entry for the missing year and Further-reading line; the fix is needed.
- A-10: CONFIRM (= B-13, = C-7).
- A-11: CONFIRM (= B-17). C argues there is no clash because Ch 7's `b` is a real-space step. But it is the same rescaling factor that Ch 6 calls `s`, and Ch 7 line ~780 explicitly attributes "b = e^{−Δt}" to §6.4.1, where `b` means 3/16π². A's minimal fix (one sentence at first use, "the `s` of §6.3.1") suffices.
- A-12: CONFIRM (= B-11, = B-27, = C-14, = C-18). Apply the qualifier in three places: Intro lines ~760–765, Ch 4 line ~9 together with Ex 4.14, and Ch 10 line ~9. Alternatively convert Ch 8 to d = 4 − ε.
- A-13: CONFIRM (= B-10, = C-11).
- A-14: CONFIRM. Missed by me. Re-checked: CP §10.3.2 (lines 491–584) never mentions domains or intermediate magnetization; domain walls appear in §10.3.1 (line 450) and §10.4. A's fix is right.
- A-15: CONFIRM, low priority. Missed by me. Ch 8 writes `∂ + ieA` with e = +0.3028, the opposite sign to the Intro's stated `∂ − igA`. Only e² enters. The parenthetical fix is enough.
- A-16: CONFIRM (= B-7, = C-13).
- A-17: CONFIRM. Missed by me. β₄ has been known since 2016–17 (Baikov–Chetyrkin–Kühn; Herzog et al.). "All four coefficients used here" is the minimal fix.
- A-18: CONFIRM (= part of C-17). I had noted Lüscher (1998) but not entered it, assuming automatic citation. A Further-reading entry is still needed so the bibliography has the data.
- A-19: CONFIRM (= B-24, = C-19). Any of the three fixes works; A's ("about 35 at β = 4 (34.9 in a 15 000-sweep run)") is the shortest.
- A-20: CONFIRM (= B-25, = C-20).
- A-21: CONFIRM, all four bullets.
  - (a) Re-checked Ch 6 lines 232–233: the code span `λ_a = 1/(2 − 0.0949886)` is broken across a hard wrap. Missed by me.
  - (b) = B-14 = C-8a.
  - (c) "F F̃" against "FF̃" spelling: trivial, fine.
  - (d) = B-28.

## C's findings

- C-1: AMEND (missed by me). Re-checked Ch 6 lines 1049–1053. Per shell, 1/λ gains b ln2 + b² ln²2 λ. In flow form that is dλ/dℓ = −(bλ² + b² ln2 λ³), so the discrete step shifts the λ³ (two-loop) coefficient. §5.3.2 shows that coefficient is scheme independent, so "changes only coefficients beyond the first, which are scheme dependent anyway" is wrong. Exact fix: "It is the same order as a two-loop term: a step of finite size discretizes the flow, so it shifts the `λ³` coefficient, which [§5.3.2](…) shows is the same in every scheme; the shift, `b² ln 2`, vanishes as the step shrinks."
- C-2: CONFIRM (= B-16, = A-7).
- C-3: CONFIRM, imprecise. Ch 12 contains no φ⁴ triviality simulations; its one mention points back to Chs 5–6. C's fix is fine.
- C-4: CONFIRM (missed by me). Line 300 says "the mass has grown less than threefold". The column exp∫γ_m is m²(t)/m²(0) = 2.71, so the mass itself grew 1.65×. C's fix is fine.
- C-5: CONFIRM (missed by me). Line 630: "Their ratio 1/(1 − x²) is small for x ≪ 1" should read "is close to 1".
- C-6: CONFIRM (= B-12, = A-8).
- C-7: CONFIRM (= B-13, = A-10).
- C-8: CONFIRM. First bullet = B-14. Second bullet ("within 2%" for 2.1%) is optional, trivial.
- C-9: AMEND (missed by me; known item). Ch 8 line 61, "the sum of all 1PI graphs", has the wrong sign under Ch 3's convention: Γ⁽ⁿ⁾ = −Σ(amputated 1PI) for n ≥ 3 and Γ⁽²⁾ = G₀⁻¹ − Σ. Ch 8's own ring expansion carries the minus sign. C's fix is wordy. Exact fix: "So `V_eff` is the generating function of the 1PI vertices at zero momentum: apart from the free term ½m²φ², it is *minus* the sum of all 1PI graphs with vertices `−λ` (the sign of [§3.3.2](03-generating-functional.md#332-one-particle-irreducibility)), each external leg carrying zero momentum and a factor `φ`."
- C-10: CONFIRM (= B-9).
- C-11: CONFIRM (= B-10, = A-13).
- C-12: CONFIRM as low confidence, unverified. The ω-averaging device is usually credited to 't Hooft (1971). Apply only if someone can check Faddeev–Popov (1967); the safe fix is "The standard device is to use …", with no attribution.
- C-13: CONFIRM (= B-7, = A-16).
- C-14: CONFIRM (= B-11, = A-12).
- C-15: CONFIRM (= B-5).
- C-16: CONFIRM (= B-1). Independently verified by my B-work/ch12_bch.py (SU(3), residual O(a) for +ig, 2.98 for −ig). C's U(1) gauge-transformation argument is also right. Note: A's Ch 12 check list says the formula is "consistent with D = ∂ − igA", which it is not with the displayed link `e^{iagA}`. Use the fix `U = e^{−iagA}`, `U_p = exp(−ia²gF)`.
- C-17: CONFIRM (Lüscher = A-18). Madras–Sokal (1988) also lacks an entry. The pivot-algorithm paper (J. Stat. Phys. 1988) is the one with the automatic-window prescription; I am fairly confident.
- C-18: CONFIRM (= B-27, = A-12).
- C-19: CONFIRM (= B-24, = A-19).
- C-20: CONFIRM (= B-25, = A-20).
- C-21: CONFIRM (missed by me). The opposite ε convention flips the sign of the FF̃ form, not the anomaly; Ch 11 line 85 and Ex 11.3 say the E·B form is convention independent. C's fix is right.
- C-22: CONFIRM (= B-29, = A-1).
- C-23: CONFIRM (= B-23, = A-2).
- C-24: CONFIRM (= A-3).
- C-25: CONFIRM (= B-21, = A-4).
- C-26: CONFIRM (missed by me). e^{−3/2}/√π = 0.126 drops the √N*. The chapter's own estimate e^{−N*}/√(πN*) at N* = 1.5 gives 0.103. The terms at λ = 1 are 1, 0.125, 0.091, 0.125, so the actual smallest is 0.091. C's fix is right.
- C-27: CONFIRM (= B-20, = A-5).
- C-28: CONFIRM (= B-19, = A-6).
- C-29: CONFIRM (missed by me). Example 5.5's printed values are m² (1 → 1.00729) and m_P² (0.99841686 → 0.99836374), so the 0.7% and 0.005% are changes of the squared masses. Same slip as C-4.
- C-30: CONFIRM. The MOM symmetric-point vertex is in §5.3.2, so the link should go there. The "Chapter 5 ended with" remark is very minor.

## My own findings

- Withdrawn: none. No one argued any of mine is wrong. C's "no s/b clash" view is answered under A-11.
- Found only by me, not by A or C:
  - B-2: "Two cosines replace 128".
  - B-3: "35 shows the short run's 33 was itself uncertain" is a non-sequitur.
  - B-6: Lüscher 1982 cited for the 2D U(1) charge (low).
  - B-8: opposite U(1) link-transformation signs in Ch 9 against Chs 11/12.
  - B-18: "[g] are these eigenvalues" should say minus the eigenvalues of M.
  - B-21: the Ch 2 line 5 "Sub chapter 2.k" overview links (also in C-25).
  - B-22: Ch 2 five-point-derivative sentence with two main verbs.
  - B-26: Intro dependency table understates Chs 8 and 11.
- Missed by me, found by others:
  - A-3/C-24: Berezin rescaling display.
  - A-14: CP §10.3.2 domains.
  - A-15: Ch 8 ∂ + ieA sign.
  - A-17: β₄ is known.
  - A-18/C-17: Lüscher 1998 and Madras–Sokal 1988 Further-reading entries.
  - A-21a, c: code span across a wrap; F F̃ spelling.
  - C-1: discrete step and the universal second coefficient.
  - C-3: Ch 6 link to Ch 12 for triviality simulations.
  - C-4: mass against mass² in Ch 6.
  - C-5: "small" should be "close to 1".
  - C-8b: "within 2%".
  - C-9: V_eff sign, a known item I overlooked.
  - C-12: 't Hooft averaging attribution.
  - C-21: anomaly sign under the opposite convention.
  - C-26: Ex 3.25 smallest term.
  - C-29: Ch 5 mass² percentages.
  - C-30: Ch 6 link to §5.3.1 should be §5.3.2.

## Duplicate map (apply each fix once)

- Ch 12 plaquette sign: B-1 = C-16 (A missed it).
- Ch 6 M_W factor: B-16 = A-7 = C-2.
- Ch 7 "three times": B-12 = A-8 = C-6.
- Ch 5 wrong sister link: B-19 = A-6 = C-28.
- Ch 8 mixing entropy: B-9 = C-10.
- d = 4 − ε claim: B-11, B-27 = A-12 = C-14, C-18.
- Intro 33.3: B-24 = A-19 = C-19.
- Intro three colours: B-25 = A-20 = C-20.
- Ch 11 E/B citation: B-5 = C-15.
- KPSV: B-15 = A-9.
- Ch 7 `s`/`b`: B-17 = A-11.
- Ch 7 r notation: B-14 = A-21b = C-8a.
- Bare references:
  - Ch 10: B-7 = A-16 = C-13.
  - Ch 7: B-13 = A-10 = C-7.
  - Ch 8: B-10 = A-13 = C-11.
  - Ch 4: B-20 = A-5 = C-27.
  - Ch 2: B-21 = A-4 = C-25.
  - Ch 1: B-23 = A-2 = C-23.
  - Intro plurals: B-28 = A-21d.
- Intro indent: B-29 = A-1 = C-22.
- Berezin display: A-3 = C-24.
- Lüscher 1998: A-18 = C-17.
