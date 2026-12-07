# Cross-review by A (quantum-field-dynamics)

Read B.md and C.md in full. Re-checks that needed new work are in A-work/ (cites.py, plus the plaquette BCH done by hand below). Duplicates are grouped so each fix is applied once; the canonical id for each group is given first.

## Verdicts on B

- B-1: CONFIRM (= C-16; I missed it, and wrongly ticked this formula as "consistent with D = ∂ − igA" in my Ch 12 notes). Re-derived by BCH: for constant A, e^{X}e^{Y}e^{−X}e^{−Y} = e^{[X,Y]+…} with X = iagA_μ, Y = iagA_ν gives exp(−a²g²[A_μ,A_ν]) = exp(ia²g·(+ig[A_μ,A_ν])), so the `e^{iagA}` link has F with +ig[A,A]. For U(1), A → A + ∂α/g (Ch 9's convention) sends e^{iagA(x)} to Ω†(x)UΩ(x+μ̂), not ΩUΩ†(x+μ̂). Prefer C-16's fix (U = e^{−iagA}, U_p = exp(−ia²gF)); see B-8 for the knock-on in Ch 9.
- B-2: CONFIRM. The local ΔS has four cosines; the whole-lattice difference has 2 × 64 = 128. "Four cosines replace 128."
- B-3: CONFIRM. Agreement of 34.9 with 33.3 cannot show that 33.3 was uncertain; its Madras–Sokal error is ≈ 33√(2·401/3000) ≈ 17. B's fix is fine; a shorter one: "its `τ_int` of 35 agrees with the short run's 33, but with only 53 changes of `Q` the short-run estimate carried an error of about 50%."
- B-4: CONFIRM the first bullet (the display ends in "," and the next sentence starts "This rises"). The heading "Compared with Chapter 4" needs no change.
- B-5: CONFIRM (= C-15). QFT book 08-photons.md line 23 (§8.1.1) defines F_{0i} = E^i, F_{ij} = −ε_{ijk}B^k; §7.1.1 and §7.3.1 do not mention E or B.
- B-6: CONFIRM at low confidence. Lüscher (1982) constructs the charge for SU(2) in four dimensions. B's wording is safe either way.
- B-7: CONFIRM (= A-16 = C-13).
- B-8: AMEND. The two signs do differ, but which chapter changes depends on the fix chosen for B-1/C-16. Ch 9's θ_x → θ_x + α_{x+1} − α_x is exactly the continuum A → A + ∂α/g of Ch 9's own convention for an angle θ = +aA (Ch 9 line 867 calls θ_x "the lattice aA(x)"). Ch 11/12's θ + α(x) − α(x+μ̂) is right only for θ = −agA, i.e. after C-16's fix. Apply both together. In Ch 9 write "Each link carries an angle `θ_x` (the lattice `−agA(x)` of §12.1.2) … a gauge transformation acts as `θ_x → θ_x + α_x − α_{x+1}`, as in [§12.1.2](12-lattice-field-theory.md#1212-gauge-fields-on-links)". Stationarity and M are unchanged.
- B-9: CONFIRM (= C-10; I missed it, having checked only the number). ½(1+p)ln(1+p) + ½(1−p)ln(1−p) = ln 2 − S_mix((1+p)/2) (algebra redone), so Ex 8.16's "mixing entropy reaches ln 2" is backwards.
- B-10: CONFIRM (= A-13 = C-11).
- B-11: CONFIRM (= C-14). This is the Ch 10 instance of the A-12/B-27/C-18 family, which I missed (I flagged only the Introduction and Ch 4). Fix it together with A-12.
- B-12: CONFIRM (= A-8 = C-6).
- B-13: CONFIRM (= A-10 = C-7).
- B-14: CONFIRM (= C-8 first bullet = A-21 second bullet). B also catches line ~418, which is right; use B's fix for both lines.
- B-15: CONFIRM (= A-9).
- B-16: CONFIRM (= A-7 = C-2).
- B-17: CONFIRM (= A-11). Against C's "no clash": line ~780 attributes `b = e^{−Δt}` to §6.4.1, where `b` is 3/16π².
- B-18: CONFIRM (minor). M has eigenvalues −2 and −ε at the Gaussian point; `[g]` equals the RG eigenvalue y = −(eigenvalue). B's fix is fine.
- B-19: CONFIRM (= A-6 = C-28).
- B-20: CONFIRM (= A-5 = C-27).
- B-21: CONFIRM (= A-4 = C-25). B and C also list line 5 and line 773; include them.
- B-22: CONFIRM (missed by me). Read lines 834–838: "is the five-point derivative [display] approximates …" has two main verbs; B's fix is right.
- B-23: CONFIRM (= A-2 = C-23).
- B-24: CONFIRM (= A-19 = C-19).
- B-25: CONFIRM (= A-20 = C-20).
- B-26: CONFIRM (imprecise). Ch 8 relies on §4.2.2 (master integral) and on §6.2.2 (λ(t)). Ch 11 relies on §4.1.1/§4.3.2 and §10.4.3. B's table edits are right. Also soften the paragraph line "[Chapter 8] … needs only the Gaussian integral and the effective action".
- B-27: CONFIRM (= A-12 = C-18).
- B-28: CONFIRM (= A-21 fourth bullet). B's form "Chapters [5](…) and [6](…)" is the book's own (Ch 12 line 785).
- B-29: CONFIRM (= A-1 = C-22).
- On B's summary, "Lüscher (1998) … is auto-cited (not reported)": REJECT that reasoning. site/ssg/book.py `autocite` links a prose mention only to an *existing* bibliography entry. "Lüscher (1998)" matches no 1998 entry. Its bare-surname fallback is the 1982 entry, which in Ch 12 has already been cited at line 204. So 1998 is never cited. A-18/C-17 stand.

## Verdicts on C

- C-1: CONFIRM (missed by me). §5.3.2 (Example 5.17) and Ch 10 §10.2.2 show that the first *two* coefficients are universal. The per-shell excess b²ln²2·λ is a λ³ term in β, so "coefficients beyond the first, which are scheme dependent anyway" contradicts the section it cites. C's fix is right; the shortest version drops "which are scheme dependent anyway" and adds "a discrete step is not a change of scheme".
- C-2: CONFIRM (= A-7 = B-16).
- C-3: CONFIRM. grep "trivial" in Ch 12 finds only line 785, which points back to Chapters 5 and 6. Drop the link or rephrase as C suggests.
- C-4: CONFIRM. The table column is m²(t)/m²(0) = 2.71; the mass grew by 1.65.
- C-5: CONFIRM. 1/(1 − x²) is close to 1, not small, for x ≪ 1.
- C-6: CONFIRM (= A-8 = B-12).
- C-7: CONFIRM (= A-10 = B-13).
- C-8: CONFIRM. First bullet = B-14. Second bullet ("within 2%" for 2.1%) is optional: "about 2% above 0.3265".
- C-9: CONFIRM (a proof-known item I passed over). With vertex −λ, Γ⁽ⁿ⁾ = −(amputated 1PI), and the chapter's own ring signs agree. Simpler wording: "…at zero momentum: minus the sum of all 1PI graphs (vertex −λ, the sign of [§3.3.2](03-generating-functional.md#332-one-particle-irreducibility)), each external leg carrying zero momentum and a factor `φ`."
- C-10: CONFIRM (= B-9).
- C-11: CONFIRM (= A-13 = B-10).
- C-12: AMEND (low). I cannot confirm from memory whether the Gaussian average over ω is in Faddeev–Popov 1967 or due to 't Hooft (1971); the latter is the usual attribution. Safest fix, with no historical claim: "Take `G^a = ∂^μAᵃ_μ − ωᵃ(x)` with an arbitrary `ω`. …", dropping "Faddeev and Popov used".
- C-13: CONFIRM (= A-16 = B-7).
- C-14: CONFIRM (= B-11; part of the A-12 family).
- C-15: CONFIRM (= B-5).
- C-16: CONFIRM (= B-1). C's fix (U = e^{−iagA}) is the better one: it keeps Ch 9's convention and needs only the B-8 amendment in Ch 9.
- C-17: CONFIRM (= A-18 for Lüscher). Adding Madras–Sokal is also right. I am fairly confident of N. Madras and A. D. Sokal, *The pivot algorithm: a highly efficient Monte Carlo method for the self-avoiding walk*, Journal of Statistical Physics, 1988, which is where the automatic window is set out. See the new A-22 for the same mechanism elsewhere.
- C-18: CONFIRM (= A-12 = B-27).
- C-19: CONFIRM (= A-19 = B-24).
- C-20: CONFIRM (= A-20 = B-25).
- C-21: CONFIRM. Ch 11 lines 85 and 121 say the E·B form is convention independent; only the sign of the FF̃ form flips. C's wording is right.
- C-22: CONFIRM (= A-1 = B-29).
- C-23: CONFIRM (= A-2 = B-23).
- C-24: CONFIRM (= A-3; C files it as a typo and I as imprecise, same fix).
- C-25: CONFIRM (= A-4 = B-21).
- C-26: CONFIRM. e^{−1.5}/√(1.5π) = 0.103, and the actual smallest term is |c₂| = 0.0911. C's fix is right.
- C-27: CONFIRM (= A-5 = B-20). Its second remark (Ch 4 line 9) belongs to A-12.
- C-28: CONFIRM (= A-6 = B-19).
- C-29: CONFIRM (missed by me; I had noticed it and wrongly let it pass). Both figures are for squared masses: m² rises 1 → 1.00729 (0.7 %) and m_P² falls by 0.0053 %.
- C-30: CONFIRM. Ch 6 line 164 links §5.3.1 for the MOM vertex, which is defined in §5.3.2. Re-link to `#532-momentum-subtraction-and-scheme-independence`.

## My own findings

Withdrawn: none.

- A-1 = B-29 = C-22.
- A-2 = B-23 = C-23.
- A-3 = C-24.
- A-4 = B-21 = C-25.
- A-5 = B-20 = C-27.
- A-6 = B-19 = C-28.
- A-7 = B-16 = C-2.
- A-8 = B-12 = C-6.
- A-9 = B-15.
- A-10 = B-13 = C-7.
- A-11 = B-17.
- A-12 = B-27 = C-18, plus B-11 = C-14 (Ch 10's instance): one fix covers the Introduction, Ch 4 line 9 and Ex 4.14, and Ch 10 line 9.
- A-13 = B-10 = C-11.
- A-14: mine alone. Neither B nor C commented, and I still stand by it (grep of computational-physics §10.3.2 for domains finds nothing).
- A-15: mine alone (Ch 8's `∂ + ieA` with positive e). It is in the same family as B-1/C-16 and B-8: sign of g in the covariant derivative. Fix all three together.
- A-16 = B-7 = C-13.
- A-17: mine alone. The five-loop β₄ has been known since 2016/17.
- A-18 = C-17.
- A-19 = B-24 = C-19.
- A-20 = B-25 = C-20.
- A-21: bullet 2 = B-14/C-8, bullet 4 = B-28; bullets 1 and 3 are mine alone.

I missed B-1/C-16, B-2, B-3, B-4, B-5/C-15, B-6, B-8, B-9/C-10, B-11/C-14, B-18, B-22, B-26, C-1, C-3, C-4, C-5, C-9, C-12, C-21, C-26, C-29 and C-30.

## New finding from this review (missed by all three)

### A-22  [citation: auto-citation mis-links] [severity: error] [confidence: medium-high]
site/ssg/book.py `autocite` cites a work at the first prose mention of its first author. It uses a surname-plus-year pattern, or the bare surname when that surname is unique in the merged bibliography. Author-year mentions that have no entry of their own are therefore attached to another work by the same author:
- **Aizenman (1981)**: 05 line ~832, 06 line ~794, 07 line ~523. The only Aizenman entry is Aizenman–Duminil-Copin 2021. Text nodes are split at code spans (`d > 4`), so the bare "Aizenman" pattern fires at the 1981 mention and prints the 2021 paper's number there.
- **Gross and Jackiw 1972**: 11 line ~422. "Gross" is unique as a first surname (Gross–Wilczek 1973), so the PDF will cite Gross–Wilczek at the Gross–Jackiw mention.
- **Weinberg 1975** (11 line ~877) and **Lüscher 1998** (12 line ~890; = A-18) have no entry, so nothing is cited. That is wrong by omission.
- Possible: "Nielsen 1981" in Ch 10 and "Nielsen and Ninomiya (1981)" in Chs 11 and 12 both match the pattern "Nielsen … 1981" of *both* 1981 entries (N. K. Nielsen, AJP; Nielsen–Ninomiya, NPB). Whichever has the lower bibliography number is cited at both places. Confidence low; check in the built PDF.

Fix: add to Further reading:
- M. Aizenman, *Proof of the triviality of φ⁴_d field theory and some mean-field features of Ising models for d > 4*, Physical Review Letters, 1981. Add it to Chs 5, 6 and 7, or at least to one of them, since the bibliography is merged.
- D. J. Gross and R. Jackiw, *Effect of anomalies on quasi-renormalizable theories*, Physical Review D, 1972. Add to Ch 11.
- S. Weinberg, *The U(1) problem*, Physical Review D, 1975. Add to Ch 11.
- the Lüscher 1998 and Madras–Sokal 1988 entries of A-18/C-17. Add to Ch 12.

Then rebuild the PDF and check that the citation numbers land on the right works.

Verified: read site/ssg/book.py lines 155–182, the autocite patterns. A-work/cites.py lists every "Surname … year" mention whose (surname, year) has no bibliography entry: Aizenman 1981 ×3, Gross 1972, Weinberg 1975 and Lüscher 1998; the Callan/Symanzik hits are false positives from wrapped entries. Titles from memory, high confidence for all three new ones.
