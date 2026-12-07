# Proofreader B — quantum-field-dynamics (reading order 12 → 01, then 00)

## Summary

Read in full: 00–12 (back to front, then the Introduction), plus BOOKS.md and the relevant parts of THEORY.md, DOCUMENTATION.md and qfd.py. All twelve chapter programs exit 0 and `theory_examples.py` scores 257/257. Every number I recomputed agrees with its program; the findings below are errors of statement, convention, cross-reference and interpretation rather than wrong program output. Scripts: B-work/ (links.py = link/bare-reference scanner, ch12_bch.py, ch07_checks.py).

29 findings:

| category | error | imprecise | typo/language | total |
|---|---|---|---|---|
| 1 physics / maths / convention | 2 (B-1, B-16) | 4 (B-9, B-14, B-18, B-25) | – | 6 |
| 2 numbers | 1 (B-12) | 3 (B-2, B-3, B-24) | – | 4 |
| 3 cross-references | 7 (B-7, B-10, B-13, B-19, B-20, B-21, B-23) | 1 (B-28) | – | 8 |
| 4 consistency across chapters | – | 5 (B-8, B-11, B-17, B-26, B-27) | – | 5 |
| 5 citations | – | 3 (B-5, B-6 low, B-15) | – | 3 |
| 6 language | – | – | 3 (B-4, B-22, B-29) | 3 |

Five most serious:
1. **B-1** (Ch 12 §12.1.2): with the chapter's link `U = e^{iagA}`, the plaquette is `exp(ia²g(∂A − ∂A + ig[A,A]))`; the text writes `−ig[A,A]`, which is Chapter 9's `D = ∂ − igA` convention. Two conventions mixed in one formula (checked numerically, B-work/ch12_bch.py).
2. **B-16** (Ch 6 Ex 6.21): "`M_W` lies below `G_F^{−1/2}` by a factor of the weak coupling `g ≈ 0.65`". The factor is `g/2^{5/4} ≈ 0.27` (80.4/292.8 = 0.275).
3. **B-19** (Ch 5 after Example 5.7): the quantum field theory book's §5.3.2 (symmetry factors) is cited as a link into *this* chapter's §5.3.2 (momentum subtraction): a wrong target and a breach of the sister-book rule.
4. **B-12** (Ch 7 after Example 7.29): "the spread, 0.019, is three times the error of the ν series"; it is five times (0.0189 against 0.0036).
5. **B-9** (Ch 8 §8.3.2 and Ex 8.16): the Γ gap `½(1+p)ln(1+p) + ½(1−p)ln(1−p)` is called "the entropy of mixing". It is the *loss* of mixing entropy, `ln 2 − S_mix`, and Ex 8.16 then says the mixing entropy "reaches ln 2" as the mixture becomes pure, which is backwards.

Also notable: the known item "Chapters 10 and 1 cited later chapters in plain text" is not fixed. Ch 10 still has about 19 unlinked references (B-7) and Ch 1 has two (B-23). Chapters 2, 7 and 8 have many more (B-21, B-13, B-10). The Introduction quotes τ_int(Q²) = 33.3 without qualification (B-24, a known item). Its anomaly-cancellation claim (B-25) is the unqualified version that Chapter 11 corrects. And "d = 4 − ε from Chapter 5 on" is contradicted by Chapter 8 (B-11, B-27).

Known items, results: links into Ch 3 after the 3.3.3 merge are all correct; "barbell"/"dumbbell" are used only in Ch 3, consistently; the Γ⁽ⁿ⁾ sign is used correctly in Chs 4, 5, 6 and 8; no chapter restates THEORY's FF̃ sign; the Gaussian point above d = 4 is never called plainly "stable"; the W and Higgs masses (80.4/80.37, 125/125.2) never clash visibly; 1/α(M_Z) is labelled leading-log 132.200 against full one-loop 132.73 in Ch 10, the only chapter that compares; `s` against `b` is not consistent between Ch 6 and Ch 7 (B-17). Citations checked: Kac 1949, Glimm–Jaffe 2nd ed. 1987, Montvay–Münster 1994, Jona-Lasinio 1964, Dyson 1952, Bender–Wu 1969, Pelissetto–Vicari 2002, Nielsen–Ninomiya 1981 and 1983, Bär–Wiese 2001, Creutz 1983, Rothe 4th ed. 2012, Gattringer–Lang 2010, Neuberger 1998, Wolff 2004 are all correct as given. Mermin–Wagner no longer appears in Ch 2. The KPSV bootstrap ν lacks a year and a Further-reading entry (B-15). Lüscher (1998) in Ch 12 has no Further-reading entry; it is cited by author and year, so it is auto-cited (not reported).

## Chapter 12 — Lattice Field Theory

Programs: all twelve `chNN.py` run and exit 0 (outputs saved in B-work/). Every number in Ch 12's prose that I recomputed agrees (tadpole 0.154933 and 1/16, Bessel series, Richardson 0.499986 and −(11/48)/16384, aΛ and Δβ = 0.5794/0.2575, AR(1) bias 0.0097 and error 0.15, Ex 12.13/12.15 sample counts, Cayley–Hamilton Tr X⁴ = ½(Tr X²)², Ex 12.20 algebra). Sister-book citations checked: computational-physics §10.2.1 (detailed balance), §10.2.2 (sequential sweeps: global but not detailed balance), §10.4.1 (autocorrelation); advanced QM §8.3.2 (transfer matrix); QFT book Chapter 12 (symmetry breaking). All internal links resolve and match their text. Known item (τ_int(Q²) = 33.3): the chapter presents it correctly as the short, under-sampled run.

### B-1  [physics: convention] [severity: error] [confidence: high]
File: 12-lattice-field-theory.md, §12.1.2 "The Plaquette and Wilson's Action" (line ~170)
Text: "U_p = exp(i a² g F_μν(x) + O(a³)),    F_μν = ∂_μA_ν − ∂_νA_μ − ig[A_μ, A_ν]"
Problem: With the chapter's own link `U_μ(x) = e^{iagA_μ(x)}` (line ~137), Baker–Campbell–Hausdorff gives exponent `i a² g (∂_μA_ν − ∂_νA_μ + ig[A_μ, A_ν])`: the commutator sign is +ig, not −ig. Equivalently, `ψ̄(x)U_μ(x)ψ(x+μ̂)` with `U = e^{iagA}` produces `D = ∂ + igA`, the opposite sign of g from Chapter 9's `D_μ = ∂_μ − igAᵃ_μTᵃ` (09, line ~126), whose field strength is the −ig one quoted here. So the chapter mixes two conventions. Harmless for the Wilson action (even in F) but wrong as written.
Fix: keep Chapter 9's convention and write the link as `U_μ(x) = e^{−iagA_μ(x)}` (line ~137, and the table/Ex 12.3 accordingly; for U(1) only the overall sign of θ_p changes), with `U_p = exp(−i a² g F_μν(x) + O(a³))`; or keep `e^{iagA}` and write `F_μν = ∂_μA_ν − ∂_νA_μ + ig[A_μ, A_ν]` with a remark that this is Chapter 9's convention with g → −g.
Verified: B-work/ch12_bch.py — random SU(3) fields linear in x, logm of the plaquette at a = 0.01, 0.005: matches +ig form with residual O(a) (0.029, 0.015); the −ig form misses by 2.98.

### B-2  [numbers] [severity: imprecise] [confidence: high]
File: 12-lattice-field-theory.md, §12.3.1, after Example 12.12 (line ~461)
Text: "Two cosines replace 128"
Problem: The local formula evaluates four cosines (two plaquettes, before and after); the whole-lattice difference on 8×8 evaluates 2 × 64 = 128. "Two" counts plaquettes, "128" counts cosines.
Fix: "Four cosines replace 128" (or "Two plaquettes replace all 64").
Verified: count of plaquettes on the 8×8 torus (64) and the ΔS formula on line ~432.

### B-3  [numbers/logic] [severity: imprecise] [confidence: medium]
File: 12-lattice-field-theory.md, §12.3.3 "Topological Freezing" (line ~697)
Text: "its `τ_int` of 35 also shows that the short run's 33 was itself uncertain."
Problem: The long run's 34.9 agrees with the short run's 33.3 to 5%; it cannot show the short value was uncertain. What is badly off in the short run is ⟨Q²⟩ (0.221 vs 0.482), and with only 53 changes of Q the short-run τ_int estimate is statistically weak (its Madras–Sokal error ≈ τ√(2(2W+1)/N) ≈ 33√(2·401/3000) ≈ 17), whatever its central value.
Fix: "its `τ_int` of 35 is close to the short run's 33, but the short run, with only 53 changes of `Q`, could not have established that value: its own statistical error is about half its size."
Verified: Madras–Sokal error formula on line ~526 with W ≈ 6τ ≈ 200, N = 3000.

### B-4  [language] Chapter 12
- line ~561: the displayed formula ends with "," and the next sentence starts "This rises …" → either end the display with "." or continue "which rises to a **plateau** …".
- line ~87: the topic heading "The Lattice Cutoff Compared with Chapter 4" contains an unlinked chapter reference (headings cannot carry the link; acceptable, noted only for consistency with the reference rule).

## Chapter 11 — Anomalies, Instantons and Topology

Checked and found correct: the anomaly sign and the `FF̃ = −4E·B` identity (recomputed by hand from F_{0i} = E^i, F_{ij} = −ε_{ijk}B^k: εFF = −8E·B), the spectral-flow sums and Hurwitz ζ, Landau-level rate 0.0101321, `α_z = γ⁵Σ_z` (by hand), π⁰ width numbers (7.7796, 7.7855, 8.6013 eV, 8.4607e-17 s), the corrected N_c/6 (τ³/2) and Bär–Wiese discussion (course-errors items applied), SM anomaly sums and the N_c tables, B−L sums, instanton action/ω relations, Pöschl–Teller bound states and determinant ratio (μ²/12ω², ℓ = 1 case 1/4ω²), K = ω√(6S₀/π), pendulum S₀ = 8√(IV₀), Ex 11.17 (S₀ = 16.2255, 2.41), Ex 11.19 (0.970), BPST density normalization and half-inside-ρ, e^{−120π} = 10^{−163.7}, Weinberg bound numbers. Sister-book references verified: advanced QM §5.4.2 (Aharonov–Bohm), §7.4.3, §8.3.3, §12.3.1 (Pauli equation), Example 7.24 (1.354598e-02 at a = 3, ratio 0.8072) and Example 7.26 (+3.5%); computational-physics §1.3.2. All internal links resolve and match. Known item (FF̃ sign): Ch 11 itself is consistent.

### B-5  [citation: sister book] [severity: imprecise] [confidence: high]
File: 11-anomalies-instantons.md, Conventions paragraph (line ~7)
Text: "`E^i = F^{i0}` and `B^i = −½ε^{ijk}F^{jk}`, as in the quantum field theory book (§7.1.1 and §7.3.1)"
Problem: §7.1.1 and §7.3.1 of the QFT book fix `γ⁵` and `ε^{0123} = +1` (via the trace), but the field-strength conventions (`F_{0i} = E^i`, `F_{ij} = −ε_{ijk}B^k`, `F^{0i} = −E^i`) are in its §8.1.1 ("Maxwell's Equations from a Lagrangian", line 23 of 08-photons.md). Neither cited section mentions E or B.
Fix: "… as in the quantum field theory book (§7.1.1 and §7.3.1 for `γ⁵` and `ε`, §8.1.1 for `E` and `B`)".
Verified: grep of quantum-field-theory/book for F^{0i}/E^i; only 08-photons.md §8.1.1 defines them.

### B-6  [citation] [severity: imprecise] [confidence: low]
File: 11-anomalies-instantons.md, §11.4.3 intro (line ~909); also 12-lattice-field-theory.md line ~204
Text: "In two dimensions, for U(1), it can, and it is exactly an integer (Lüscher 1982)."
Problem: Lüscher's 1982 paper (Commun. Math. Phys. 85, 39) constructs the topological charge of SU(2) lattice fields in four dimensions; the 2D U(1) geometric charge with principal-value plaquette angles is older folklore and its integrality is the elementary argument the chapter gives. Citing Lüscher for the 2D U(1) statement is loose rather than wrong.
Fix: "… it is exactly an integer; Lüscher (1982) showed how to define such a charge for SU(2) in four dimensions." (or keep, if the writer wants a general pointer).
Verified: from memory of the paper's scope; marked low.

## Chapter 10 — Asymptotic Freedom and Running in QCD

Checked and found correct: every coefficient (β₀…β₃ for n_f = 3–6; Casimir forms of β₁ and β₂ reduce to 102 − 38n_f/3 and 2857/2 − 5033n_f/18 + 325n_f²/54 by hand), Ex 10.1 c_k, Ex 10.2 rescaling, term-by-term slopes and percentages of Example 10.2, counterterm z's and z_g = −11C_A/6 + 2T_Fn_f/3 in all three gauges, the a_B derivation, Nielsen spin counting incl. N = 4 and N = 1 SYM, one-loop/two-loop solutions and partial fractions, scheme-change formula and 2695/54, Banks–Zaks values, Λ_MS-bar/Λ_MS = 2.6562, Λ⁽⁴⁾ = 119.6 MeV, the matching steps 0.078 %/0.232 %, lever arm 5.61/8.165/3.0, Ex 10.16 (0.1247), two-loop Λ expansion (BBDM), Ex 10.18 (1.0601, 23/27), QED slopes, Landau pole 10^92.14 GeV and the QFT book's 10^277 (its §11.3.1, line 453 — correct), Ex 10.20 (−40/9π), Λ⁽³⁾ = 142.5 MeV and Ex 10.21 (0.2864). Known item 1/α(M_Z): the chapter says "leading-log 132.200" and "full one loop 132.73" explicitly and gets the 3.8 hadronic share right (matches QFT book §11.3.3 line 630). Known item "Ch 10 plain-text chapter references": NOT all fixed — see B-7.

### B-7  [cross-reference: reference rule] [severity: error] [confidence: high]
File: 10-asymptotic-freedom.md, many places
Problem: References to this book's chapters and sections in plain text, which the book's rule forbids (known item: these were written before the files existed and should now be links). Each needs a Markdown link:
- line 5: "The Lie algebra of Chapter 9 supplies" → `[Chapter 9](09-gauge-theories.md)` (better: `[§9.1](09-gauge-theories.md#91-non-abelian-gauge-invariance)`)
- line 7: "the lattice of Chapter 12" → `[Chapter 12](12-lattice-field-theory.md)`
- line 9: "The conventions are those of Chapter 9" → link
- line 17: "Yang–Mills theory of Chapter 9" → link
- line 26: "ghost terms of Chapter 9" → link (`#92-quantizing-gauge-fields-faddeevpopov`)
- line 28: "which Chapter 9 computed from the matrices" → link
- line 176: "the logic of the φ⁴ case of §5.4.1" → `[§5.4.1](05-phi4-renormalization.md#541-the-β-function-from-the-bare-coupling)`
- line 189: "the BRST symmetry of Chapter 9" → `[Chapter 9](09-gauge-theories.md#931-the-brst-transformation)`
- line 270: "Chapter 6's ultraviolet Landau pole" → `[Chapter 6](06-renormalization-group.md#621-solving-the-flow)`
- line 278: "compared in Sub chapter 10.4" → `[§10.4](#104-dimensional-transmutation-and-the-limits-of-perturbation-theory)`
- line 284: "Section 10.4.1 takes up the meaning of Λ" → `[§10.4.1](#1041-λ_qcd)` (check the generated anchor of "10.4.1 Λ_QCD")
- line 335: "Section 10.4.1 shows that it is where" → same link
- line 355: "where Section 10.4.3 shows it" → `[§10.4.3](#1043-where-perturbation-theory-ends)`
- line 446: "Sub chapter 10.3 shows" → `[§10.3](#103-running-through-the-quark-thresholds)`
- line 638: "Section 10.2.1 introduced Λ" → `[§10.2.1](#1021-one-loop-running)`
- line 644: "the lattice of Chapter 12" → link
- line 676: "The instanton effects of Chapter 11" → `[Chapter 11](11-anomalies-instantons.md#113-instantons)`
- line 754: "where Section 10.4.3 shows perturbation theory failing" → link
- line 827: "on a lattice (Chapter 12)" → link
Also "Section N.k" wording should be "§N.k" for consistency with the rest of the book.
Verified: B-work/links.py scan (BARE list); no other chapter uses "Section 10.x" wording.

## Chapter 9 — Gauge Theories, Ghosts and BRST

Checked and found correct: BCH second-order term, f-trace formula, SU(3) f-table and Σf² = 24, Jacobi form, Ex 9.1 commutator by hand, Ex 9.3, the gauge-transformation law of A, δA = (1/g)Dα, [D,D] = −igF with +gf in F (consistent with D = ∂ − igA), cubic/quartic YM vertices, adjoint representation identity, C_R d_R = T_R d_G, completeness relation (Ex 9.7, incl. the 2Tr inner product), Ex 9.8/9.9 channel eigenvalues, the 2×2 toy Hessians and Ex 9.10, compact-orbit Z = 5.13038121, Example 9.13 slice algebra, gauge-averaged inverse Hessian ⟨x₂²⟩ = ξ, ⟨x₁²⟩ = ξ + 1/a, Ex 9.14 cancellation, Grassmann conventions (∫dθ̄dθ θ̄θ = −1, Ex 9.15), det M = 2.571 by cofactors, FP operator M = k² − g n·T_A (derived by hand from −∂D), det = k²(k⁴ − g²n²), Nakanishi–Lautrup elimination and Ex 9.18, BRST rules and s(Ψ), Ex 9.20 (s²ψ = 0), Z(ξ,γ) determinant a(1+γ)²/ξ and 11.13665599, light-cone polarization sum trace, Ex 9.26 (4.76413791, 0.36624330), ring stationary condition, local-maxima counts (N = 3, 4, Φ = 3.0), Morse/Euler counts, matrix-tree det′, Ex 9.28 (16 maxima, 0.996, 0.601), horizon gA = 2π/L and holonomies. QFT book sections cited (§8.1.3, §8.3.1, §8.3.2, §8.3.3) exist with matching content. Further reading entries correct.

### B-8  [consistency: convention] [severity: imprecise] [confidence: high]
File: 09-gauge-theories.md, §9.4.2 "Copies on a Lattice Ring" (line ~867) vs 11-anomalies-instantons.md line ~917 and 12-lattice-field-theory.md line ~151
Text (Ch 9): "A gauge transformation acts as `θ_x → θ_x + α_{x+1} − α_x`"
Text (Ch 11, Ch 12): "`θ_μ(x) → θ_μ(x) + α(x) − α(x + μ̂)`"
Problem: Two chapters that link to each other (Ch 9 cites §12.1.2 for the link variable right there) use opposite signs for the U(1) link transformation. Ch 12's sign follows from its `U_μ(x) → Ω(x)U_μ(x)Ω†(x+μ̂)` with `Ω = e^{iα}`. Physically harmless (α → −α) but a reader comparing the two gets two rules.
Fix: in Ch 9, "A gauge transformation acts as `θ_x → θ_x + α_x − α_{x+1}`, as in §12.1.2" (the stationarity condition and M are unchanged, since F is even under α → −α).
Verified: read the three passages; Ω(x)U Ω†(x+μ̂) with U = e^{iθ} gives θ + α(x) − α(x+μ̂).

(See also B-1: Ch 12's link `e^{iagA}` has the opposite sign of g from Ch 9's `D = ∂ − igA`.)

## Chapter 8 — The Effective Potential and Symmetry Breaking

Checked and found correct: Example 8.1 residual ratios (72, 104, 149) and λħ²/8, Γ⁽²⁾/Γ⁽⁴⁾ series and diagram attributions (sign convention Γ⁽²⁾ = G₀⁻¹ − Σ, Γ⁽⁴⁾ = −Σ amputated 1PI: consistent with the Ch 3 correction, known item ✓), 21/4 and −45/2, ring expansion and 1/(2n), Γ⁽⁶⁾ = 15λ³/32π², Γ⁽⁸⁾ = −105λ⁴/32π², MS-bar expansion with Γ(−1+ε) and c = 3/2, the (d−1)-polarization argument for c = 5/6, fermion −4 × ½ Tr ln, Γ(−2+ε), the cutoff closed form (antiderivative differentiated), its large-Λ expansion and a, b, c, Example 8.9 closed form and 1 − 2m²/Λ², Example 8.10 deviation 2m²/(3Λ²), Ex 8.6 (Λ = 14.09m), species sums (W, Z, top, ratio 23.21), scalar-QED masses, B, (5/54)λ²/e⁴, V′ and the minimum condition, v = μ/e, one-curve form, m_S²/m_V² = 3α/2π, tree/loop ratio −2/5, Ex 8.10 depths, O(N) Hessian and β = (N+8)λ²/48π², scalar-QED β_λ ⊃ 9e⁴/4π² and λ(0.5), λ_eff(v) = −12B and v = φ₀e^{−1/4}, pure-φ⁴ minimum and Example 8.20 (−524.38, 0.050095), Ex 8.14 (⟨y⟩ = −3/4N), Laplace correction 3/(4N) and −7.5e-7 (corrected THEORY value used ✓), tanh/artanh mixture and 0.130812, Ex 8.16 number 0.494632, Im V₁ = m⁴/64π by mode counting, Ex 8.17, Ward identity, Ex 8.20 (−0.085342), counting and Example 8.30 depth. Sister references: QFT §12.3.1, §12.3.3, §12.2.1; AQM §8.4.1; CP §10.3.2 exist.

### B-9  [physics: interpretation] [severity: imprecise] [confidence: high]
File: 08-effective-potential.md, §8.3.2 "A Mixture of Two Vacua" (line ~757), Example 8.24 output label, Exercise 8.16 answer (line ~787)
Text: "the entropy of mixing two species in proportions `(1 ± φ_c)/2`"; Ex 8.16: "At `φ_c → 1` the mixture becomes pure …, and the mixing entropy reaches `ln 2 = 0.693`, the entropy of one choice out of two."
Problem: `½(1+p)ln(1+p) + ½(1−p)ln(1−p)` is not the entropy of mixing. The mixing entropy of proportions `(1 ± p)/2` is `S_mix(p) = −Σ x ln x = ln 2 − [½(1+p)ln(1+p) + ½(1−p)ln(1−p)]`, which is largest (ln 2) at p = 0 and zero for a pure state. The quantity in the text is `S_mix(0) − S_mix(p)`, the entropy *lost* by forcing unequal proportions (a free-energy cost, hence positive and growing with p). Ex 8.16's sentence then says the mixing entropy "reaches ln 2" as the mixture becomes pure, which is backwards: a pure state has zero mixing entropy, and the cost ln 2 is the entropy of the two-well choice that has been given up.
Fix: line ~757: "… the entropy lost by fixing the proportions at `(1 ± φ_c)/2` instead of ½ : ½, `ln 2 − S_mix`, with `S_mix = −Σ x ln x` the entropy of mixing." Ex 8.16: "At `φ_c → 1` the mixture becomes pure and the whole mixing entropy `ln 2 = 0.693` of the symmetric state is lost: the cost of one choice out of two." (Example 8.24's label "mixing entropy" → "lost mixing entropy".)
Verified: S_mix(0.5) = −0.75 ln 0.75 − 0.25 ln 0.25 = 0.5623; ln 2 − 0.5623 = 0.1308 = the quoted 0.130812.

### B-10  [cross-reference: reference rule] [severity: error] [confidence: high]
File: 08-effective-potential.md
- line ~237: "of the kind Chapter 11 meets as the anomaly" → `[Chapter 11](11-anomalies-instantons.md#111-the-axial-anomaly)`
- line ~858: "Chapter 11 shows what happens when the measure is not invariant" → `[Chapter 11](11-anomalies-instantons.md#1113-the-anomaly-in-the-measure)`
Verified: links.py BARE list.

### B-11  [consistency: dim-reg convention] [severity: imprecise] [confidence: medium]
File: 08-effective-potential.md, Conventions (line ~9) vs 10-asymptotic-freedom.md line ~9
Text (Ch 8): "loops are regulated in `d = 4 − 2ε` … as in Chapter 4". Text (Ch 10): "`d = 4 − ε` dimensions, the convention of Chapter 5 onward".
Problem: Ch 10's claim that d = 4 − ε is the convention "of Chapter 5 onward" is contradicted by Ch 8, which (legitimately, and explicitly) uses d = 4 − 2ε. A reader moving from Ch 8 to Ch 10 is told the book has used 4 − ε since Ch 5. (To be cross-checked against the Introduction's convention statement — see the Introduction entry.)
Fix: Ch 10: "Loop integrals are regulated in `d = 4 − ε` dimensions, as in Chapters 5–7 (Chapter 8 used `4 − 2ε`), …" — or have the Introduction list Ch 8 as a 4 − 2ε chapter.
Verified: read both convention paragraphs.

## Chapter 7 — Critical Phenomena and Universality

Checked and found correct: K_c/T_c and self-duality, soft-spin identities and r₀ = −Kz − λ/6, the e^{−ax⁴+bx²} Bessel formula and Z(a), equipartition limit 12/λ, Yang amplitude 8√2K_c(−t) (by hand), scaling-relation algebra, P–V 3D exponents (γ = 1.2373 etc.), Fisher's integral 2πΓ(2−η)ξ^{2−η}, Ex 7.5 δ derivation, H_MF, m² = 3(T_c−T)T²/T_c³, χ below T_c and the ratio 2, Ex 7.7, Ex 7.9 (Yang M(2) = 0.9113, M(0.99T_c) = 0.6858 by hand), Landau a, b and −T y⁶/45, OZ Bessel form and its d = 3 reduction, Ex 7.11 contour, Ex 7.12 (C = 3/2), Ginzburg exponent and t_G = 4.42e-4, Ex 7.15 ξ₀^{−2d/(4−d)}, chain decimation (K′, A, Z₈ ≈ 9160), ξ halving, ½e^{2K}, free-energy recursion and Ex 7.19, Ex 7.16–7.18, 2D decimation couplings incl. cosh 4K_c = 3, MK maps and K* = 0.304689, ν = 1.3383, the duality conjugation identity (by hand) and the cubic, Ex 7.22 (T_c = 15.32/3.83, ν = 1.065, B-work/ch07_checks.py), Maris–Kadanoff fixed point/eigenvalues/ν = 0.6385, Ex 7.24 left eigenvector, Ex 7.25 (y₂ = −2.736), Wilson–Fisher stability matrix, η = ε²/54, O(N) two-loop ν and η incl. N → ∞ and N = −2 limits, Example 7.26 rows, Ex 7.26–7.31 numbers, Example 7.30 eigenvalues. Known items: the Gaussian point above d = 4 is described as having one relevant direction (correct, not "stable"); MK duals and the "two orderings = two directions of one step" are both stated correctly (course-errors item applied); Aizenman 1981 phrased as "began to prove".

### B-12  [numbers] [severity: error] [confidence: high]
File: 07-critical-phenomena.md, §7.4.2 "An Asymptotic Series", after Example 7.29 (line ~1010)
Text: "The spread, 0.019, is three times the error of the `ν` series itself."
Problem: The ν series at ε = 1 gives 0.626543; against the 3D value 0.6301 (or the bootstrap 0.62997) its error is 0.0036 (0.0034). The spread 0.0189 is 5.3 (5.5) times that, not three times.
Fix: "The spread, 0.019, is five times the error of the `ν` series itself."
Verified: 0.645418 − 0.626543 = 0.018875; 0.6301 − 0.626543 = 0.003557; ratio 5.31.

### B-13  [cross-reference: reference rule] [severity: error] [confidence: high]
File: 07-critical-phenomena.md
Unlinked references to this book (and "Section" used for what the book calls sub chapters §7.1–§7.4):
- line 7: "Section 7.1 defines …", "Section 7.2 solves …", "Section 7.3 does …", "Section 7.4 turns the Wilson–Fisher fixed point of Chapter 6 …" → `[§7.1](#71-critical-behaviour-and-its-exponents)`, `[§7.2](#72-mean-field-theory-and-its-failure)`, `[§7.3](#73-real-space-renormalization)`, `[§7.4](#74-universality-and-the-ε-expansion)`, `[Chapter 6](06-renormalization-group.md#642-the-wilsonfisher-point-and-universality)`
- line 9: "Section 7.4 is Euclidean" and "of Chapter 6" → links
- line 33: "The duality map returns in Section 7.3." → `[§7.3.2](#732-the-migdalkadanoff-approximation)`
- line 35: "Mean field (Section 7.2)" → `[§7.2](#72-…)`
- line 61: "irrelevant in the sense of Chapter 6" → `[§6.3.2](06-renormalization-group.md#632-relevant-irrelevant-and-marginal)`
- line 158: "Section 7.3 explains why" → `[§7.3.3](#733-fixed-points-and-universality)`
- line 186: "which Section 7.4 computes" → link
- line 818: "the subject of Section 7.4" → link
- line 856: "the one-loop flow of Chapter 6 is" → `[§6.4.2](06-renormalization-group.md#642-the-wilsonfisher-point-and-universality)`
Verified: links.py BARE list plus grep for "Section 7.".

### B-14  [notation] [severity: imprecise] [confidence: high]
File: 07-critical-phenomena.md, §7.2.2 (lines ~400 and ~418)
Text: "So `ξ ∝ t^{−1/2}`, **ν = ½**, and at `r = 0` the Coulomb law `G ∝ r^{−(d−2)}` gives **η = 0**." and "`[r] = 2`, so `ξ = r^{−1/2}` and `G ∝ r^{−(d−2)}`."
Problem: In each sentence `r` is first the mass parameter (`r ∝ t`) and then the distance. "At r = 0 … G ∝ r^{−(d−2)}" reads as a contradiction.
Fix: line ~400: "… and at the critical point (`r = 0`) the Coulomb law `G(x) ∝ |x|^{−(d−2)}` gives η = 0"; line ~418: "… so `ξ = r^{−1/2}` and `G(x) ∝ |x|^{−(d−2)}`."
Verified: reading.

### B-15  [citation] [severity: imprecise] [confidence: medium]
File: 07-critical-phenomena.md, after Example 7.29 (line ~1010)
Text: "gives `ν = 0.62997` (Kos, Poland, Simmons-Duffin and Vichi)."
Problem: No year and no Further-reading entry, so the PDF's automatic citation (author + year) cannot pick it up; the bibliography lacks the source of a quoted number. The value 0.62997 matches Kos, Poland, Simmons-Duffin and Vichi, "Precision islands in the Ising and O(N) models", JHEP 2016 (ν = 0.629971(4)) — I am fairly confident of this, but not of every bibliographic detail.
Fix: "(Kos, Poland, Simmons-Duffin and Vichi 2016)" and add "- F. Kos, D. Poland, D. Simmons-Duffin and A. Vichi, *Precision islands in the Ising and O(N) models*, Journal of High Energy Physics, 2016." to Further reading.
Verified: memory; marked medium.

(Open item: Ch 7 uses `b` for the RG scale factor (§7.3, line ~780 "b = e^{−Δt}"); to be compared with Ch 6's `s` — see the Chapter 6 entry.)

## Chapter 6 — The Renormalization Group

Checked and found correct: λ_B relation and β = −ελ + 3λ²/16π² derivation (incl. the leftover λ³/ε handled per course-errors), Example 6.1 deficit, CS equation and its G⁽ⁿ⁾ variant, F(L, λ) residue 2b²λ³L and Example 6.2 numbers, Ex 6.3, tadpole and δ_m (sign consistent with Ch 3's corrected Γ⁽²⁾ = G₀⁻¹ − Σ), γ_m = λ/16π², m² ∝ λ^{1/3}, Example 6.3 values, γ = λ²/(12(16π²)²), Example 6.4/6.5 (drifts 1.0436, 1.1365, 1.2916), Ex 6.5 exponents, Example 6.6/6.7 (9 and 51 terms, 1 − x²), Landau poles and Ex 6.7/6.9, Example 6.10 and the 1%/twenty-decade claims, MOM β and the q²/6m² tail (3.513e-6), Ex 6.11 (−3.745e-5), two-loop β and λ₂* = 83.6014, Ex 6.14 partial fractions, triviality bounds (11.430), Higgs bound (v = 246.22, m_H² = λv²/3 consistent with λ_SM = λ/6, all four rows, Λ = 3.68e24), shell integrals I₁–I₃ and the matches δm², δλ = −b λ² ln s, g₆ = 15λ³I₃, Wilson flow dr/dℓ incl. the constant u/16π², Ex 6.18 (r* = −0.2), Example 6.17 excess b ln2 ln(λ₀/λ), Ex 6.17 heavy-field limit, coupling dimensions and Ex 6.19/6.20, G_F^{−1/2} = 292.8 GeV, Example 6.20, u* and Example 6.21, stability matrices, Ex 6.22 (39.051), Ex 6.24 ν values, r(t) closed form (Ex 6.25), Example 6.23 slopes −1.833/−1.333, Example 6.24, Ex 6.27 (0.50144). Further-reading entries correct. All links resolve. Known items: Ch 6 uses `s` for Wilson's rescaling and `b` for 3/16π² consistently; Ch 6 does not call the d > 4 Gaussian point "stable" ("only r is relevant", correct). Physical constants: Ch 6 quotes the W only as "about 80 GeV" and m_H = 125 GeV; Ch 4 uses 80.4, Ch 8 80.37 and m_h⁴ for 125.2 — no visible numerical clash (symbol m_H in Ch 6 vs m_h in Ch 8 only).

### B-16  [physics: number/factor] [severity: error] [confidence: high]
File: 06-renormalization-group.md, Exercise 6.21 answer (line ~1248)
Text: "It breaks down at the mass of the exchanged particle, `M_W = gv/2 ≈ 80 GeV`, which lies below `G_F^{−1/2}` by a factor of the weak coupling `g ≈ 0.65`"
Problem: With `v = (√2 G_F)^{−1/2} = 2^{−1/4}G_F^{−1/2}`, `M_W = gv/2 = (g/2^{5/4}) G_F^{−1/2} ≈ 0.42 g G_F^{−1/2} ≈ 0.27 G_F^{−1/2}`. Numerically 80.4/292.8 = 0.275, not 0.65. The factor is g/2^{5/4}, i.e. it contains the weak coupling but is not equal to it.
Fix: "… which lies below `G_F^{−1/2}` by the factor `g/2^{5/4} ≈ 0.27` (with `g ≈ 0.65`, from `G_F/√2 = g²/(8M_W²)`)".
Verified: G_F = 1.1663787e-5 GeV⁻² → G_F^{−1/2} = 292.8; 0.65/2^{1.25} = 0.273; 80.4/292.8 = 0.275.

### B-17  [consistency: notation, known item s vs b] [severity: imprecise] [confidence: high]
File: 07-critical-phenomena.md, §7.3.3 (line ~776–780) vs 06-renormalization-group.md §6.3.1 and §6.1.1
Text (Ch 7): "The RG eigenvalue `y_t` is the one of [§6.4.1](…), where the flow was continuous with `b = e^{−Δt}`."
Problem: In Chapter 6, `b` is the one-loop coefficient 3/16π² ("From now on the number is `b`", line ~126) and Wilson's rescaling factor is `s` (`s = e^ℓ`, line ~1022). Chapter 7 uses `b` for the rescaling factor throughout §7.3 (b = 2, √2, 3), and line ~780 then attributes `b = e^{−Δt}` to Chapter 6, where `b` means something else and no such relation appears (Ch 6 writes `s = e^ℓ`, `μ ∝ e^{−ℓ}`). This is exactly the THEORY ambiguity the book set out to remove (known item).
Fix: either rename Ch 7's scale factor to `s` (`ν = ln s/ln λ`, `ξ → ξ/s`, `f_s(t,h) = s^{−d}…`), or keep `b` in §7.3 with a sentence "(Chapter 6 calls this factor `s`; its `b` is the one-loop coefficient)" and change line ~780 to "… where the flow was continuous, with rescaling factor `s = e^{ℓ}` (`ℓ = −Δt`)".
Verified: read Ch 6 lines ~126, ~910, ~1020 and Ch 7 §7.3.

### B-18  [precision] [severity: imprecise] [confidence: medium]
File: 06-renormalization-group.md, §6.4.1 "The Stability Matrix" (line ~1319)
Text: "The `[g]` of §6.3 are these eigenvalues at the Gaussian point without loops."
Problem: At the Gaussian point the eigenvalues of `M` are `−2` and `−ε`, i.e. `−[g]`; the `[g]` are the RG eigenvalues `y` defined two sentences earlier, not the eigenvalues of `M`.
Fix: "The `[g]` of §6.3 are these RG eigenvalues `y` (minus the eigenvalues of `M`) at the Gaussian point without loops."
Verified: M = diag(−2, −ε) at the Gaussian point (Example 6.22) vs [r] = 2, [u] = ε.

## Chapter 5 — Renormalization of φ⁴ Theory

Checked and found correct: D = d − (d−2)E/2 + (d−4)V from 4V = 2I + E and Euler, Ex 5.1 (φ⁶ in 3D, four counterterms), [λ_B] = ε, the split of the action, Feynman rules and Γ⁽²⁾ (sign consistent with Ch 3's corrected Γ⁽²⁾ = G₀⁻¹ − Σ and Γ⁽⁴⁾ = −Σ amputated 1PI — known item ✓), tadpole expansion incl. ln 4π and γ_E, MS-bar δ_m and m_P², γ_m from fixed m_P, Example 5.5 numbers, cutoff tadpole and the 1583/10²⁹ fine-tuning figures, Ex 5.5, Wick counts 576 = 2·12·12·2 and 2304, s+t+u identity and the tetrahedral symmetric point, Ex 5.8 tensor contraction (N+4, 2, 2 → (N+8)T, by hand) and λ = 6λ_H, β_{λ_H} = 24λ_H²/16π², bubble expansion and the 1.954 MS/MS-bar offset, J closed form derivation, its limits, the threshold continuation (s = 2, 5 by hand), Im M = λ²β/(32π) against 2√s|p|σ with σ = λ²/32πs (QFT book §6.4.2 and Example 6.7 in §6.1.3 confirmed), Ex 5.10 (−0.49290096), Ex 5.11, μ̄ = 2.656μ direction (and consistent with Ch 10's Λ_MS-bar/Λ_MS — opposite-sign β explains λ_MS > λ_MS-bar here vs α_MS < α_MS-bar there), Example 5.12, Ex 5.14 (0.4952506), Example 5.14/5.15 numbers, the conversion residual −2a²λ³ − a³λ⁴, Ex 5.17 (3.8485e-5), the universal-coefficient algebra (agrees with Ch 10's β₂′ formula), Ex 5.15/5.16 (J = −0.259160), β derivation and the spurious −2a²λ³/ε (course-errors item applied), Example 5.18 6.5%, Example 5.19, Ex 5.20, MOM slope and closed form, Ex 5.22 (0.376775), Ex 5.23 incl. +3a²/70, cutoff bubble B_Λ(0), Example 5.23 (0.508608, 0.511181, 5.26e45), Example 5.24, Further reading. Convention d = 4 − ε stated and used consistently.

### B-19  [cross-reference: wrong link / sister-book rule] [severity: error] [confidence: high]
File: 05-phi4-renormalization.md, after Example 5.7 (line ~259)
Text: "The quantum field theory book, [§5.3.2](#532-momentum-subtraction-and-scheme-independence), counted symmetry factors as relabellings of a diagram"
Problem: A sister-book section is written as a Markdown link into *this* book: the link goes to this chapter's §5.3.2 "Momentum Subtraction and Scheme Independence", which has nothing to do with symmetry factors. The intended target is the quantum field theory book's §5.3.2 "Symmetry Factors", which must be cited in plain text.
Fix: "The quantum field theory book, §5.3.2, counted symmetry factors as relabellings of a diagram; …"
Verified: links.py (line 259 → 05 5.3.2 Momentum Subtraction…); quantum-field-theory/book/05-feynman-diagrams.md line 564 "### 5.3.2 Symmetry Factors".

## Chapter 4 — Loops, Divergences and Regularization

Checked and found correct: L = I − V + 1 and nV = E + 2I, Example 4.1 rows, [g] and d_c, the D formula, Example 4.3 rows, Ex 4.2 (incl. the corrected (4,2) tree — course-errors item applied) and Ex 4.3 (Yukawa box D = 0), power-counting predictions Λ²/16π², ln Λ²/16π², 1/(16π²Λ²), Weinberg 1960, Example 4.5 counts, Ex 4.5 (0.00658616), Example 4.6 and the d = 3 search, G_F scales and 10⁻¹⁰ at beta-decay energies, G/(ħc) and M_Pl, Ex 4.6–4.8, Wick counts, S_d and the cutoff bubble, Ex 4.9/4.10 (smooth cutoff −γ_E − 1, 12.2383), master formula and its d = 3 check, the pole and the slope (ln 4π − γ_E)/16π² (derived), d = 4 − 2ε expansion and Ex 4.12/4.13, MS/MS-bar relation μ̄ = 2.656μ, cutoff−MS-bar = −1/16π², Example 4.17 and Ex 4.17 (4.2% shortfall), Feynman identity incl. Jacobian of Ex 4.18 and Ex 4.19 (1/9), completing the square, B₃ closed form, surface term a/32π² (consistent with Ch 11's π²a/2), closed-form B̄ (√5 case −0.15204470), small/large-p limits, V(Q²) limits and −5/18, Ex 4.24 (e³), Ward-identity argument, P and its sign-change radius, P_Λ = −Λ⁴/(32π²(Λ²+m²)) (by hand), P = 0 in dim reg (by hand), Example 4.28 term values (the corrected numbers of course-errors are used, not THEORY's |I(d,1)|), Example 4.29, Ex 4.25 (3/(d(d+2))), Ex 4.27–4.29 (c₁ = −1.33, c₂ = 0.33). QFT book claims checked: §11.2.1 has 0.02295572 at Λ = 10. Further reading correct.

### B-20  [cross-reference: reference rule] [severity: error] [confidence: high]
File: 04-loops-regularization.md, §4.3.2 "Surface Terms" (line ~714)
Text: "The same surface term, in the fermion triangle, is the origin of the chiral anomaly of Chapter 11."
Problem: unlinked chapter reference.
Fix: "… of [§11.1.1](11-anomalies-instantons.md#1111-two-currents-and-one-triangle)."
Verified: links.py BARE list.

(Addendum to B-11 — see also B-27 for the Introduction: Ch 4 line ~9 also says "from Chapter 5 on the book writes `d = 4 − ε`", and Ex 4.14 repeats it; Chapter 8 uses `d = 4 − 2ε`. Either qualify these statements ("in Chapters 5–7 and 9–10") or note Ch 8's exception there.)

## Chapter 3 — Perturbation Theory from the Generating Functional

Checked and found correct: Gaussian moments and p₆, the two-site A and G with the three four-field moments, ∂⁴e^{J²/2} and the order-λ terms, every symmetry factor of Example 3.4 by hand (8, 2, 1, 16, 48, 4, 4, 6, 2, 2) and Ex 3.3 counts, closed form of Z (matches QFT book Exercise 5.20 / line 770), the pure-quartic bound 0.9001, c_n and 35/384 = 1/16 + 1/48 + 1/128, W₂ = 1/12, W₃ = −11/96 and the λ³ disconnected sum −11/1024, ⟨x²⟩ series incl. 34/9 (QFT §5.3.3 line 681 confirms the "ten diagrams"), cumulants, the J ↔ βh table (Tχ), Binder U = −G4/(3G2²), the quartic limit 0.81156 (Ex 3.11 Gamma values), Ex 3.10, Legendre relations and the Schwinger–Dyson 0.273, Γ″ = 1/W″, Example 3.13 values, the Dyson equation and the corrected signs Γ⁽²⁾ = G₀⁻¹ − Σ, Γ⁽ⁿ⁾ = −Σ amputated 1PI (known item; chapters 4, 5, 6, 8 all follow it), Σ = −λ/2 + 5λ²/12, Γ⁗ including the 3W‴²/W″⁵ term (course-errors item applied), G4 = −λ + 7λ²/2, G6 tree formula and −65 − 15 = −80, W_tree and 6!/72 = 10, Ex 3.17 (four diagrams 1/48 + 1/48 + 1/32 + 1/24 = 11/96), ħ counting, Example 3.18 ħ/12 term, the two-loop bracket and 5/162, ring counts and (2k)!/(2^{k+1}k), the −5/24 expansion, factorial ratio and the 1 − 3/(16n) approach, optimal-truncation numbers (10× and 14×, √(πN*) = 4.85, 6.86), the Laplace-transform density ρ (and the Stieltjes remark, which is correct as stated: ρ = c t^{−3/4}e^{−√(6t)} is completely monotone, so Z is a Stieltjes function — the course-errors objection is answered), the negative-coupling saddle, DLMF 10.34 continuation formula, Example 3.24 percentages, dispersion integral and leading estimate, Ex 3.22–3.25. Sister citations: QFT §5.3.2, §5.3.3, §5.4, §5.4.2, Exercise 5.20; QM §11.2.2 (Bender–Wu); AQM §7.4.3, §8.4.1; CP §1.3.2, §10.1.1, §10.3.3 — all exist with matching content. Known item (barbell/dumbbell): Ch 3 uses "dumbbell" for the 1PI two-line λ² vacuum graph and "barbell" for the reducible cubic one-line graph; no other chapter uses either word, so no conflict. Known item (links into Ch 3 after the 3.3.3 → 3.3.2 merge): all links from Chs 4, 6, 7, 8, 11 point at sections holding the cited content (Ch 4's "−(3/2)λ² … found in §3.3.2" is Example 3.15 in §3.3.2 ✓). Citations Jona-Lasinio 1964, Dyson 1952, Bender–Wu 1969: correct.

No errors found in Chapter 3.

## Chapter 2 — Euclidean Field Theory and Statistical Mechanics

Checked and found correct: the Wick rotation of S_M (sign of every term), the ray argument, pole positions and the counterclockwise rotation (−iπ/ω), Ex 2.2 residues, heat kernel and G = mK₁(mr)/(4π²r), Example 2.3 ratios (0.9854, 20×, 1 + 3/8mr), Ex 2.3 (0.985), λ = 6 for x⁴/4, Ex 2.4 (1.4090), slicing formula and measure, Example 2.5 leading error βa²cosh/(96 sinh²) = 2.2731e-5 (by hand), m̂/a expansion and its next term −5m⁷a⁶/7168, fermion trace sign and the corner entry, det M = 1 ± r^N (Ex 2.7 by hand), Matsubara frequencies, the root-of-unity product and Euler's product, Example 2.7 eigenvalues, Example 2.8 constants (1.4138 fm, 1.7407e12 K, 1.3155 fm, 25.461 fs), AR(1) σ², Ex 2.9, residue propagator, Example 2.10/2.11 values, G(0) = 1/√(m²(4 + m²a²)), cosh image form, Example 2.12 (2 ln 1.125), O(a²) continuum expansion and the x = 3/m crossing, Ex 2.13 (0.485425, coth 4), Example 2.15 (sinh 1), tadpole proper-time form (consistent with Ch 12's 0.15493339), Ex 2.15–2.17, lattice-field units and the Mehler matching (cross term, φ² term, prefactor 1/√2π), λ_k, |⟨0|φ|1⟩|² = 1/(2 sinh m̂) = 0.970142, Ex 2.18 (μ = 1.04133), Example 2.19 (−3.95910, −3.99966), Example 2.20 asymptotics, Ising transfer matrix and Z₁₀ = 83522, ring correlator, Ex 2.20–2.22 (1.29544, e²/2, 0.98987), reflection-positivity statements (site vs link — the corrected version of the course-errors item is used), Example 2.22 eigenvalues, improved-action symbol (1 − c)(7 − c)/3 (by hand), its poles 4 ∓ √(9 − 3M²), E₁ = 1.00630, E₂ = 2.5511, w₁ = 0.51680 by partial fractions, plateau from below, Ex 2.23 (arccosh 7 = 2.6339). Sister references verified: QFT §4.3.3, §6.4.1 (Yukawa from t-channel exchange is there), AQM §8.3.1 (ring polymer), §8.3.2, §8.4.2, Example 8.16 (0.98986585 at Δτ = 0.5), CP Exercise 10.5 (transfer matrix), §10.2.1, §10.3.2. Further reading entries correct (Wick 1954, Osterwalder–Schrader 1973, Kac 1949, Coleman 1973, Onsager 1944, Glimm–Jaffe 2nd ed. 1987, Montvay–Münster 1994). Known item: Mermin–Wagner (1966) is not cited anywhere in the chapter any more (the 2D statement cites Coleman 1973 instead) — nothing to check.

### B-21  [cross-reference: reference rule] [severity: error] [confidence: high]
File: 02-euclidean-lattice.md
Unlinked references to this book:
- line 5: "Sub chapter 2.1 makes …", "Sub chapter 2.2 builds …", "Sub chapter 2.3 solves …", "Sub chapter 2.4 recovers …" → `[Sub chapter 2.1](#21-the-wick-rotation)` etc. (Ch 9 line 5 does exactly this)
- line 9: "From §2.1.2 on" → `[§2.1.2](#212-euclidean-conventions-and-schwinger-functions)`
- line 49: "(§1.3.3 found a truncation error …)" → `[§1.3.3](01-path-integrals.md#133-where-it-fails-the-minkowski-integral-oscillates)` (line 33 links the same section)
- line 184: "(§2.3.2)"; line 224: "§2.3.3 shows"; line 339: "the lattice propagator of §2.3.1"; line 702 and 706: "§2.3.2"; line 714: "(§2.2.1)"; line 834: "errors of §2.3.3" → links
- line 773: "and Chapters 7 and 12 follow the two-dimensional story" → `[Chapters 7](07-critical-phenomena.md) and [12](12-lattice-field-theory.md)`
Verified: links.py BARE list.

### B-22  [language] Chapter 2
- line ~834–838: "A tempting remedy for the `O(a²)` errors of §2.3.3 is the five-point derivative [display] approximates `−∂²` with an `O(a⁴)` error" — two main verbs; → "… is the five-point derivative [display], which approximates `−∂²` with an `O(a⁴)` error instead of `O(a²)`."

## Chapter 1 — Path Integrals for Fields

Checked and found correct: slice kernel and prefactor, A and J of Example 1.1, the determinant bookkeeping (2πε)^{−N/2}(2πε)^{(N−1)/2}/√N = (2πT)^{−1/2}, D_n = n + 1, e^{−0.16}/√(4π), Ex 1.2, the lattice kernel code and a^{d−2}, Example 1.3 ln det = 3.920944 (by hand), Example 1.4 correlation length 2.02, Example 1.5 (m̂/a = 0.99990, deficit 1.6e-4 = (ma)²/8 relative), Ex 1.4 (2 097 152 variables, 35.2 TB), Ex 1.5, Example 1.6 aliasing formula (−3.196e-5 at h = 1, by hand), Example 1.7 det 2.57 and 61³, Example 1.8 (det S = 2.75, factor 0.957; the course-errors note on grid symmetrization is stated), Ex 1.7/1.8, Example 1.10 moment 0.50266, Ex 1.11 (0.903011), Ex 1.12 grouping 1+2+2+2+8, iS → A = i(∂² + m²), A(p) with iε and D_F, Example 1.13 (i/(a + iε) at a = 1.25 by hand), lattice propagator and sum rule, Ex 1.14 (0.5857864, 0.5851416), static energy and Yukawa form, Example 1.16 ratio e^{−m̂}, Ex 1.16 sign argument, Ex 1.17 (0.24935349, 0.77930445, 4.010), Ex 1.18 formula, Fresnel tail 2/L and Ex 1.19, damping offset (ε/2)√(2π) via (−i)^{−1/2} = e^{iπ/4}, Ex 1.20 (0.04 per factor), Ex 1.21, Grassmann algebra examples, Berezin rescaling dθ = dθ′/c, pair integral a (sign worked by hand; consistent with Ch 9's ∫dθ̄dθ θ̄θ = −1), Ex 1.23 delta function, Ex 1.24 (4^N), det A from the Leibniz formula, Example 1.21 det 9.86 (by hand) and sym-part 5.4375, ⟨θ_iθ̄_j⟩ = (A⁻¹)_ij entries, the loop-sign paragraph (uses the corrected complex-fermion vs complex-boson comparison of course-errors ✓), Pf formula and Example 1.23 (8, 64), Ex 1.26 (three swaps; rightmost-first integration gives +1, by hand), Ex 1.27 cross-term cancellation. Sister references verified: QFT §2.2.1, Chapter 3, §4.3.2, Example 4.1 (e^{−i}/2), Exercise 4.19 ((□ + m²)D_F = −iδ⁴), §5.2, §5.2.3, §7.4.1; AQM Chapter 8, §8.1.1, §8.1.2, §8.2.1, Exercise 8.1. Further reading entries correct.

### B-23  [cross-reference: reference rule] [severity: error] [confidence: high]
File: 01-path-integrals.md
- line ~273: "gauge fields ([Chapter 9](…)) and instantons (Chapter 11) have such zero modes" → `instantons ([§11.3.2](11-anomalies-instantons.md#1132-the-dilute-instanton-gas))`
- line ~855: "Witten's global SU(2) anomaly, which Chapter 11 meets as …" → `[Chapter 11](11-anomalies-instantons.md#1122-gauge-anomalies-must-cancel)`
(Known item: "Ch 1 originally cited later chapters in plain text; check all are now links" — these two remain.)
Verified: links.py BARE list.

## Introduction

Checked: every number in "Why it matters", the roadmap and "Why every number is checked" against the chapters' own output (0.118 → 0.2794/0.3191, 0.31–0.33, 7.78/7.80 ± 0.12/0.86 eV and "nine times", ν = 0.583/0.627(0.6265)/0.630, 76%, G_F^{−1/2} = 292.81 GeV, 61³, 65 536, ln Z = −3.95909953, −1/8, 1/12, 1, −3/2, 2.18e-8, 4.8%, −0.00633257, 0.01899743/0.01899772, 0.9%/0.06%/8.02, 1.76/4.17, 52.64, −5/3 and +1, 24%, T_c 4 vs 2.2691853, 3.28/1.64, ν = 1.34, m_S = 0.059 m_V, Γ″/N = 0.96/0.11/0.010, 10.26076242/5.13038121, 87.8 and 211.9 MeV, 0.358/0.473, 142.5 MeV, 1.3 binned errors, −1.27 → −71/72, β(σ/g² − ½) → ¼, η = 0.0185, 2.2σ): all agree. The theory scorecard "257 / 257" is what `theory_examples.py` prints today (ran it). Conventions section agrees with Chs 9–11 (D = ∂ − igA, F with +gf, ε^{0123} = +1, β per ln μ for φ⁴ and per ln μ² for QCD; no FF̃ sign stated, so the known Ch 11 item is safe here). Sister references verified: QFT §4.3, §5.2–5.4, §8.3, §9.4, §11.1–11.3.3, §11.2.2 (d = 4 − ε), §12.2–12.3, e = −|e| convention (QFT 08-photons line 7, 09 line 42); QM §5.1.2/§5.1.3; AQM §7.4.3, §8.1, §8.3.1–§8.3.3; CP §10.1–§10.4. All Markdown links resolve and match.

### B-24  [numbers: known item τ_int(Q²) = 33.3] [severity: imprecise] [confidence: high]
File: 00-introduction.md, roadmap, Chapter 12 paragraph (line ~415)
Text: "The topological charge freezes: its autocorrelation time grows from 0.8 to 33.3 sweeps between `β = 1` and 4."
Problem: Known item: 33.3 is the under-sampled 3000-sweep estimate (only 53 changes of Q; ⟨Q²⟩ = 0.221 against the exact 0.482). Chapter 12 (Example 12.22) presents it as such and quotes the 15 000-sweep run, τ_int(Q²) = 34.9, ⟨Q²⟩ = 0.476 ± 0.042. The Introduction quotes 33.3 without qualification, as if it were a measurement.
Fix: "… its autocorrelation time grows from 0.8 sweeps at `β = 1` to about 35 at `β = 4` (a 15 000-sweep run; the 3000-sweep course run, which visits only a few charges, even gets `⟨Q²⟩` wrong by a factor of two)."
Verified: Example 12.22 output; proof-known.md item.

### B-25  [physics: precision of a claim] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Why it matters" (line ~116–118) and roadmap Chapter 11 (line ~403–404)
Text: "The anomalies of gauge currents must cancel within each generation, and they do only if quarks come in three colours." / "Gauge anomalies cancel within one Standard Model generation, quarks against leptons, only for three colours."
Problem: Chapter 11 (§11.2.2, Examples 11.13–11.14, following the course-errors correction and Bär–Wiese 2001) shows that this holds only *with the observed hypercharges*: if the quark charges are allowed to follow `Y_Q = 1/(2N_c)`, every perturbative anomaly cancels for every `N_c` (only Witten's condition, odd `N_c`, survives). The Introduction states the unqualified version that the chapter explicitly corrects.
Fix: "… and, with the quark charges 2/3 and −1/3 that are measured, they do so only if quarks come in three colours." and in the roadmap "… only for three colours, given the measured hypercharges."
Verified: 11-anomalies-instantons.md lines ~476 and ~498; course-errors.md Ch 11 item.

### B-26  [consistency: dependency table] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, "Dependencies between chapters" (lines ~431–450)
Problem: The table and the paragraph under it understate what Chapters 8 and 11 use, judged by the chapters' own opening paragraphs and links:
- Ch 8 "Uses 1, 3, (5)", "can follow Chapter 3 directly": Ch 8 itself says it "uses … the dimensional regularization of Chapter 4, the β functions of Chapters 5 and 6"; §8.1.2 relies on the Ch 4 master integral and MS-bar, §8.2.3 on Ch 6 RG improvement (λ(t) = λ/(1 − 3λt/16π²)), and §8.3 on Ch 7 is only a comparison.
- Ch 11 "Uses 2, 9, (1), (3)": Ch 11 says it uses "the power counting and surface terms of Chapter 4 … and the running coupling of Chapter 10" (§11.1.1 links §4.1.1 and §4.3.2; §11.4.1 links §10.4.3).
- Correspondingly Ch 4 "Used by 5, 6, (10), (12)" omits 8 and 11; Ch 10 "Used by (12)" omits (11).
Fix: Ch 8 row "1, 3, 4, (5), (6)"; Ch 11 row "2, 9, (1), (3), (4), (10)"; Ch 4 "Used by 5, 6, 8, (10), (11), (12)"; Ch 10 "Used by (11), (12)"; and soften "can follow Chapter 3 directly" to "can follow Chapter 3 once the dimensional regularization of §4.2.2 is known".
Verified: opening paragraphs of 08 (line 7) and 11 (line 5); links.py output for both chapters.

### B-27  [consistency: dim-reg convention] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Regularization and renormalization" (lines ~760–765)
Text: "From Chapter 5 on, the book follows Peskin and Schroeder (1995) in writing `d = 4 − ε` …"
Problem: Chapter 8 regulates in `d = 4 − 2ε` (its Conventions, line 9; §8.1.2 expands Γ(−1 + ε), c = 3/2, 5/6). See B-11.
Fix: "From Chapter 5 on, the book follows … `d = 4 − ε`, except Chapter 8, which keeps Chapter 4's `d = 4 − 2ε` for the effective potential." (or convert Ch 8 to 4 − ε).
Verified: 08-effective-potential.md lines 9 and 186–200.

### B-28  [cross-reference: reference rule] [severity: imprecise] [confidence: medium]
File: 00-introduction.md
Problem: The linker linked every singular "Chapter N" but none of the plural references, which stay plain text: line 55 "Chapters 1 and 3", 62 "Chapters 2, 7 and 12", 67 "Chapters 4 to 6 and 10", 232 "Chapters 3 and 8", 270 "(Chapters 3 and 8)", 282 "(Chapters 5, 7 and 10)", 460 "Chapters 4 and 5", 496 "Chapters 7 and 12", 727 "Chapters 4 and 5", 751 "Chapters 9–11", 765 "Chapters 6 and 7" (the Part headings and reading-path ranges such as "Chapters 1–3" may reasonably stay plain). Ch 12 line 785 shows the book's form for plurals: "Chapters [5](05-….md) and [6](06-….md)".
Fix: link each number in the non-range plurals in that style.
Verified: links.py BARE list.

### B-29  [language] Introduction
- lines ~418–420: the last three lines of the Chapter 12 roadmap paragraph are indented by three spaces ("   `O(a²)` correction. The failures: …"), unlike every other paragraph; harmless in CommonMark but a leftover of reflowing — remove the indentation.

