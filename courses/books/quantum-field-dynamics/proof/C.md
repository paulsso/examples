# Proofreader C notes: quantum-field-dynamics

## Summary

Reading order: 06, 07, 08, 09, 10, 11, 12, 00, 01, 02, 03, 04, 05; every file read in full. 30 entries (C-1 … C-30). Scripts are in C-work/: links.py lists every link with its target heading and every bare reference; plaq_sign.py checks the plaquette commutator sign.

Counts by category (primary category), with severity:
- 1 Physics/maths: 7 (2 errors: C-1, C-16; 4 imprecise: C-2, C-4, C-10, C-21; 1 typo: C-24)
- 2 Numbers: 3 (1 error: C-6; 2 imprecise: C-19, C-26)
- 3 Cross-references and the reference convention: 9 (1 error: C-28; 8 imprecise: C-3, C-30, and bare in-book references C-7, C-11, C-13, C-23, C-25, C-27)
- 4 Consistency across chapters: 4 imprecise (C-9, C-14, C-18, C-20)
- 5 Citations: 3 imprecise (C-12 low confidence, C-15, C-17)
- 6 Language/markdown: 4 typos (C-5, C-8, C-22, C-29)
- Totals: 4 errors, 21 imprecise, 5 typos.

Five most serious:
1. C-16 (Ch 12 §12.1.2): the link `U = e^{iagA}` with `U → ΩUΩ†(x+μ̂)`, and the plaquette `exp(ia²gF)` with `F = ∂A − ∂A − ig[A,A]`, together belong to the `D = ∂ + igA` convention, the opposite of Ch 9's `D = ∂ − igA`. BCH and a numerical check give `+ig[A,A]` for this link. The fix is `U = e^{−iagA}`.
2. C-1 (Ch 6 after Ex 6.17): "coefficients beyond the first, which are scheme dependent anyway" contradicts §5.3.2 (cited in the same sentence) and Ch 10, which both show that the first TWO coefficients are universal.
3. C-28 (Ch 5 line 259): a citation of the QFT book's §5.3.2 ("Symmetry Factors") is linked to this chapter's own §5.3.2 (momentum subtraction).
4. C-6 (Ch 7 Ex 7.29): "the spread, 0.019, is three times the error of the ν series" should be five times (0.0189/0.0036 = 5.3).
5. C-10 (Ch 8 §8.3.2, Ex 8.16): the quantity ½(1+φ)ln(1+φ) + ½(1−φ)ln(1−φ) is the mixing entropy LOST (ln 2 − S_mix), not "the entropy of mixing"; Ex 8.16 then says the mixing entropy "reaches ln 2" as the mixture becomes pure, which is backwards.
Also notable: C-20 (the Introduction says gauge anomalies cancel "only for three colours" without the "observed hypercharges" qualifier that Ch 11 insists on); C-18/C-14 (the Introduction, Ch 4 and Ch 10 all say "d = 4 − ε from Chapter 5 on", but Ch 8 uses 4 − 2ε); C-9 (Ch 8 calls V_eff "the sum of all 1PI graphs", against Ch 3's corrected sign).

Known items (proof-known.md), status:
- Intro links and figures: all 80 links resolve; every roadmap figure matches its chapter, except the τ_int 33.3 (C-19).
- d-convention: stated in each chapter, but Ch 8 breaks "from Ch 5 on" (C-14, C-18). β per ln μ (φ⁴) and per ln μ² (QCD) are used consistently.
- 132.200 vs 132.73: Ch 10 says which value is which and uses 3.8 for the hadronic part. Correct.
- Ch 1 and Ch 10 later-chapter links: some remain bare (C-23, C-13).
- Links into Ch 3 from Chs 4, 6, 7, 8 and 11 hit the right sections.
- barbell/dumbbell: used consistently.
- Γ⁽ⁿ⁾ sign: correct in Ch 3, Ch 4 and Ch 5. Ch 8 line 61 is imprecise (C-9).
- Anomaly sign: only Ch 11 states it, with the correct +(e²/2π²)E·B. The Introduction's convention note is slightly off (C-21).
- s vs b: Ch 6 uses s. Ch 7 uses b for the real-space step and Ch 12 for block length; no clash.
- Gaussian point above d = 4: Chs 6 and 7 describe it by its single relevant direction, never as plainly "stable".
- M_W/m_H values (80.4/125 vs 80.37/125.2): rounding only, nothing visible.
- τ_int 33.3: Ch 12 handles it correctly. The Introduction quotes it as the measured value (C-19).
- Citations: Kac 1949, Glimm–Jaffe 2nd ed. 1987, Montvay–Münster 1994, Jona-Lasinio 1964, Dyson 1952, Bender–Wu 1969, Pelissetto–Vicari 2002 exponents, KPSV ν = 0.62997, Nielsen–Ninomiya 1983, Bär–Wiese 2001, Creutz 1983, Rothe 4th ed. 2012, Gattringer–Lang 2010, Neuberger 1998 and Wolff 2004 are all correct. Mermin–Wagner is not cited anywhere in the book. Lüscher (1998) still has no Further-reading entry (C-17).
- course-errors.md corrections: every chapter that restates a corrected fact uses the corrected version (checked for Chs 1, 2, 3, 4, 5, 7, 8, 10, 11 and 12). The only exception is the Introduction's colour-counting sentence (C-20).

## Chapter 6 (06-renormalization-group.md)

Checked: all derivations of §6.1 (β from λ_B, CS equation, tadpole and γ_m, η = 2γ*), every example number by hand or script (Ex 6.1–6.25, Exercises 6.3, 6.5, 6.7, 6.9, 6.11, 6.14, 6.16, 6.17, 6.18, 6.22, 6.24, 6.25, 6.27), the Higgs-bound normalization (λ_SM = λ/6, so β = λ²/4π² for N = 4 and m_H² = λv²/3 are consistent), the shell expansion and its matching, all 43 links (anchors resolve; § numbers match headings). Known items: d = 4 − ε stated (line 44); s used for Wilson's factor; Gaussian point above d = 4 correctly described as having r relevant (§6.4.2); m_H = 125 GeV only.

### C-1  [consistency/physics] [severity: error] [confidence: high]
File: 06-renormalization-group.md, §6.3.1, after Example 6.17 (line ~1052)
Text: "a finite step changes only coefficients beyond the first, which are scheme dependent anyway ([§5.3.2](…))"
Problem: The cited §5.3.2 (05, line ~580, Example 5.17) proves the opposite for the second coefficient: the first TWO coefficients of a single-coupling β function are scheme independent; Ch 10 (line ~419) says the same. The discrete-shell excess here, b² ln2 · λ per shell, is exactly a λ³ (two-loop-order) term, so the sentence as written contradicts §5.3.2 on precisely the coefficient at issue. (A discrete RG step is not a change of coupling scheme, which is why it can alter the λ³ term.)
Fix: "It is the same order as a two-loop term: a finite step is a discretization of the flow, not a redefinition of the coupling, so it can shift the λ³ coefficient that [§5.3.2](…) shows is otherwise universal; it disappears as the step shrinks (ln 2 → dℓ)." Or simply drop "which are scheme dependent anyway".
Verified: read 05 §5.3.2 line 580–624 and 10 line 415–419; summed the per-shell excess (agrees with the chapter's 0.011127).

### C-2  [physics] [severity: imprecise] [confidence: high]
File: 06, Exercise 6.21 answer (line ~1248)
Text: "`M_W = gv/2 ≈ 80 GeV`, which lies below `G_F^{−1/2}` by a factor of the weak coupling `g ≈ 0.65`"
Problem: With v = (√2 G_F)^{−1/2}, M_W = (g/2)v = g·2^{−5/4}·G_F^{−1/2} = 0.42 g G_F^{−1/2}. The ratio M_W/G_F^{−1/2} = 80.4/292.8 = 0.275, not g ≈ 0.65 (g·G_F^{−1/2} would be 190 GeV).
Fix: "which lies below `G_F^{−1/2}` by the factor `g/2^{5/4} ≈ 0.27`, set by the weak coupling `g ≈ 0.65`".
Verified: G_F/√2 = g²/(8M_W²) ⇒ M_W/G_F^{−1/2} = g(√2/8)^{1/2}; numerically 0.4204 × 0.653 = 0.2746.

### C-3  [cross-reference] [severity: imprecise] [confidence: medium]
File: 06, §6.2.3 "Triviality" (line ~795)
Text: "and lattice simulations ([Chapter 12](12-lattice-field-theory.md)) saw it long before"
Problem: Chapter 12 does not present lattice simulations of φ⁴ triviality; its only mention (12, line ~785) is "the triviality met in Chapters 5 and 6", i.e. it points back here. The link implies Ch 12 contains the evidence.
Fix: "and lattice simulations of the 1980s saw it long before (Chapter 12 introduces the lattice method)" — or drop the link.
Verified: grep -i trivial 12-lattice-field-theory.md (one hit, line 785).

### C-4  [physics] [severity: imprecise] [confidence: high]
File: 06, §6.1.2 after Example 6.3 (line ~300)
Text: "where the coupling has grown twentyfold, the mass has grown less than threefold"
Problem: The table column is m²(t)/m²(0) = 2.71; the mass itself grew by √2.71 = 1.65.
Fix: "the squared mass has grown less than threefold (the mass by 1.65)".
Verified: table row t = 50.

### C-5  [language] [severity: typo] [confidence: high]
File: 06
- line ~630: "Their ratio `1/(1 − x²)` is small for `x ≪ 1`" → "is close to 1 for `x ≪ 1`" (the ratio, not its deviation, is meant; it equals 1 at x = 0).

## Chapter 7 (07-critical-phenomena.md)

Checked: soft-spin action and r₀, Bessel form of Z(a), Yang's near-T_c amplitude 8√2K_c, scaling/Widom/Rushbrooke/Fisher/hyperscaling algebra, every mean-field formula (Curie–Weiss, χ± and ratio 2, δ = 3, Landau a, b, specific-heat jump 3/2), OZ propagator and the 3D Fourier transform, Ginzburg numbers, chain decimation (K', A, free-energy recursion, Ex 7.16–7.19), checkerboard couplings, Migdal–Kadanoff fixed points and the duality conjugation (redid the cubic and R'(K*)), Maris–Kadanoff fixed point and eigenvalues, Ex 7.22 3D MK (T_c = 15.32/3.83, ν = 1.065, recomputed), ε-expansion formulas and every row of Ex 7.24–7.30, Exercises 7.26–7.31. Code excerpt of curie_weiss_magnetization matches qfd.py. All links resolve and § numbers match. Known items: s/b — this chapter uses b as the real-space scale factor (§7.3.3, Ex 7.23), consistent with "b = e^{−Δt}" and not clashing with Ch 6's s (it is a different, real-space step); the Gaussian point above d = 4 is described by its one relevant direction (lines 1027, 433), not as "stable"; MK duality and the two orderings as two directions of one step are stated correctly (lines 696, 718–726); mean-field exactness above d = 4 is attributed with care to Aizenman (1981) (line 523). Pelissetto–Vicari (2002) exponents and KPSV ν = 0.62997 are correct (Kos, Poland, Simmons-Duffin, Vichi, JHEP 2016, ν = 0.629971(4)).

### C-6  [numbers] [severity: error] [confidence: high]
File: 07-critical-phenomena.md, §7.4.2 after Example 7.29 (line ~1010)
Text: "The spread, 0.019, is three times the error of the `ν` series itself."
Problem: The ν series gives 0.626543; its error against 0.6301 is 0.0036 (against the bootstrap 0.62997, 0.0034). 0.0189/0.0036 = 5.3, so the spread is about five times the error, not three.
Fix: "The spread, 0.019, is five times the error of the `ν` series itself."
Verified: script C-work (1/(2 − 1/3 − 19/162) − 0.626543 = 0.018875; ratio to 0.6301 − 0.626543 is 5.31, to 0.62997 − 0.626543 is 5.51).

### C-7  [reference convention] [severity: imprecise] [confidence: high]
File: 07, bare in-book references that should be links (brief: "A bare unlinked §N.k, or Section N.k, that means this book is a finding")
- line 7: "Section 7.1 … Section 7.2 … Section 7.3 … Section 7.4" and "the Wilson–Fisher fixed point of Chapter 6"
- line 9: "Section 7.4 is Euclidean" and "`u = λμ^{−ε}` of Chapter 6"
- line 33: "The duality map returns in Section 7.3."
- line 35: "Mean field (Section 7.2)"
- line 61: "irrelevant in the sense of Chapter 6"
- line 158: "Section 7.3 explains why"
- line 186: "which Section 7.4 computes"
- line 818: "the subject of Section 7.4"
- line 856: "the one-loop flow of Chapter 6 is"
Fix: make each a link, e.g. `[§7.3](#73-real-space-renormalization)`, `[Chapter 6](06-renormalization-group.md#641-fixed-points-and-their-linearization)` (and "Section 7.k" → "§7.k" to match the book's style).
Verified: links.py BARE output.

### C-8  [language] [severity: typo] [confidence: medium]
File: 07
- line ~400: "and at `r = 0` the Coulomb law `G ∝ r^{−(d−2)}` gives **η = 0**" — `r` is used in one clause for the mass parameter and for the distance; → "and at criticality, `r = 0`, the Coulomb law `G ∝ |x|^{−(d−2)}` gives …" (or say "at `t = 0`").
- line ~994: "`β = 1/3` is within 2% of 0.3265" — 0.3333/0.3265 = 1.021; → "about 2% above 0.3265" (minor).

## Chapter 8 (08-effective-potential.md)

Checked: every example and exercise number (Ex 8.1–8.30; Exercises 8.2–8.23), the dim-reg expansion of dV₁/dm² and the integrated V₁ (c = 3/2), the gauge-boson c = 5/6 via (3 − 2ε)/ε, the fermion determinant power, the cutoff closed form and its large-Λ expansion (a, b, c), ring-diagram factors Γ⁽⁶⁾ and Γ⁽⁸⁾, scalar-QED minimum, mass ratio 3α/2π, tree/loop ratio −2/5, λ_eff and v = φ₀e^{−1/4}, pure-φ⁴ would-be minimum, β from μ-independence (N + 8), the Laplace correction 3/(4N) (course-errors item: book correctly has −7.53 × 10⁻⁷), Im V₁ = m⁴/64π by mode counting, the Ward identity, Exercise 8.20 (−0.085342). Code excerpt of scalar_qed_potential matches qfd.py. All links resolve. m_W = 80.37, m_Z = 91.1876, m_t = 172.5, m_h = 125.2 GeV here vs 80.4 (Ch 4), "≈ 80" (Ch 6), m_H = 125 GeV (Ch 6): rounding only, no visible contradiction.

### C-9  [consistency / known item: Γ sign] [severity: imprecise] [confidence: high]
File: 08-effective-potential.md, §8.1.1 "The Generating Function of 1PI Vertices" (line ~61)
Text: "So `V_eff` is the generating function of the 1PI vertices at zero momentum: the sum of all 1PI graphs, each external leg carrying zero momentum and a factor `φ`."
Problem: Ch 3 (line 501) fixes the convention: with weight e^{−S} the vertex is −λ, and Γ⁽ⁿ⁾ (n ≥ 3) is MINUS the sum of amputated 1PI diagrams. So V_eff is minus the sum of 1PI graphs (the n ≥ 3 part; Γ⁽²⁾ = G₀⁻¹ − Σ). The chapter's own ring sum (line ~166–168) agrees with the minus sign: the n-ring term of V₁, ((−1)^{n+1}/2n)(λφ²/2)ⁿIₙ, is −(1/2n)(−λφ²/2)ⁿIₙ, i.e. minus the diagram with vertex factors −λφ²/2. This is the proof-known item "check Chs 4, 5, 8 use the corrected sign".
Fix: "…at zero momentum: up to the overall sign fixed in [§3.3](03-generating-functional.md#33-the-1pi-effective-action) (Γ⁽ⁿ⁾ is minus the sum of amputated 1PI graphs, vertices −λ), the sum of all 1PI graphs, each external leg carrying zero momentum and a factor `φ`."
Verified: compared with 03 line 501 and with the ring expansion signs at 08 line 166.

### C-10  [physics] [severity: imprecise] [confidence: high]
File: 08, §8.3.2 "A Mixture of Two Vacua" (line ~755–757), Example 8.24 prose, Exercise 8.16 answer (line ~787)
Text: "the entropy of mixing two species in proportions `(1 ± φ_c)/2`"; Ex 8.16: "the mixing entropy reaches `ln 2 = 0.693`, the entropy of one choice out of two"
Problem: ½(1+φ)ln(1+φ) + ½(1−φ)ln(1−φ) = ln 2 − S_mix(p), with S_mix(p) = −p ln p − (1−p)ln(1−p), p = (1 + φ_c)/2. It is the mixing entropy LOST relative to the 50/50 mixture at φ_c = 0, not the mixing entropy itself (which is largest, ln 2, at φ_c = 0 and zero for a pure state). Ex 8.16 says the mixing entropy "reaches ln 2" as the mixture becomes pure — backwards. (The program's label "mixing entropy" in Example 8.24's output has the same slip.)
Fix: line 757: "the loss of mixing entropy, `ln 2 − S_mix`, when the proportions move from ½ : ½ to `(1 ± φ_c)/2`". Ex 8.16: "At `φ_c → 1` the mixture becomes pure, all its mixing entropy `ln 2` is lost, and the cost reaches `ln 2 = 0.693`." Optionally relabel the program's output line.
Verified: algebra; at φ_c = 0.5, ln 2 − S_mix(0.75) = 0.693147 − 0.562335 = 0.130812, the printed value.

### C-11  [reference convention] [severity: imprecise] [confidence: high]
File: 08
- line ~237: "of the kind Chapter 11 meets as the anomaly" → `[Chapter 11](11-anomalies-instantons.md#…)` (the anomaly sub chapter).
- line ~858: "Chapter 11 shows what happens when the measure is not invariant." → link likewise.
Verified: links.py BARE output.

## Chapter 9 (09-gauge-theories.md)

Checked: f^{abc} trace formula and code excerpt, Σf² = 24, Exercise 9.1 commutator, covariant-derivative transformation and its infinitesimal form, F_μν from [D, D], expansion of ℒ_YM, adjoint representation, Casimirs/indices, completeness relation and Exercise 9.7's derivation, qq̄ and qq colour factors (−4/3, 1/6, −2/3, 1/3, −3/4, 1/4), toy Hessians and inverse (⟨x₁²⟩ = ξ + 1/a), slice independence √(2π/a), gauge propagator inversion (Exercise 9.14), Grassmann det by hand (Exercise 9.15) and the cofactor 2.571, ghost operator k² − g n·T_A and det = k²(k⁴ − g²n²), B elimination, BRST s and s² on c, A, ψ, s(Ψ), Z(ξ, γ) = (2π)^{3/2}/√a via det = a(1+γ)²/ξ, cohomology toy, polarization sum, SO(2) Gribov factors, Exercise 9.26 (4.76413791, 0.36624330), ring copies count, matrix-tree det′M and Exercise 9.28 (16 maxima; cos³¹β = 0.996, 0.601), horizon gA = 2π/L and the holonomies. All links resolve; QFT-book §8.1.3, §8.3.1–8.3.3 exist with matching titles. Citations in Further reading are correct. The sun_generators/gell_mann ordering difference (course-errors) is disclosed at line 50. No error found in this chapter beyond:

### C-12  [citation/history] [severity: imprecise] [confidence: low]
File: 09, §9.2.2 "Averaging over Gauges" (line ~443)
Text: "Faddeev and Popov used `G^a = ∂^μAᵃ_μ − ωᵃ(x)` with an arbitrary `ω` … averaged over `ω` with the normalized weight"
Problem: The Gaussian average over ω that produces the general-ξ term is usually credited to 't Hooft (1971); Faddeev and Popov (1967) worked with the Landau/Feynman gauges without this averaging device. Not certain how the original paper phrases it.
Fix (if confirmed): "'t Hooft's device is to use `G^a = ∂^μAᵃ_μ − ωᵃ(x)` …".
Verified: memory only (low).

## Chapter 10 (10-asymptotic-freedom.md)

Checked: β₀–β₃ values for n_f = 3–6 against the Casimir formulas and the vRVL decimal form; Example 10.2 term-by-term (c_k = 8π/(4π)^{k+2}; 95 %/4.5 %/0.25 % split); Exercise 10.2 renormalization of generators; QED β₀ = −4/3 per Dirac fermion; z₂, z₃, z₁F and Z_g in three gauges (β₀ = −2z_g = 23/3), the a_B = μ^εZ_g²a derivation; spin-effect counting (11/3, −2/3 per Weyl, −1/3 per complex scalar, N = 4 and N = 1 SYM); one-loop running (Ex 10.8–10.10, Exercise 10.8: 1.7264 × 10⁵ GeV); two-loop partial fractions and G(a); scheme-change formula β₂′ and Example 10.12 (2695/54); Example 10.13 ratios; Banks–Zaks α* (0.04161, 0.1428); Λ_MS-bar/Λ_MS = 2.6562; one-loop matching and the 11/72 step (0.078 %, 0.232 %); Λ⁽⁴⁾ = 119.6, Λ⁽³⁾ = 142.5 MeV; lever arm (5.61, 8.165, ×3); Exercise 10.16 (0.1247); two-loop Λ expansion; Exercise 10.18 (1.0601, 5 %); QED Landau pole 10^{92.1} and 10^{277}; Exercise 10.20 (−40/9π); Exercise 10.21 (0.2864 GeV). P&S §16.5 is indeed "One-loop divergences of non-Abelian gauge theory". Known items: 132.200 vs 132.73 handled correctly (line 754, hadronic ≈ 3.8, per course-errors); β per ln μ² stated and used (line 45–58); 11/72 step stated precisely. Further-reading entries are correct.

### C-13  [reference convention / known item] [severity: imprecise] [confidence: high]
File: 10-asymptotic-freedom.md — bare in-book references that should be links (proof-known: "Ch 10 … originally cited later chapters in plain text; check all are now links" — several remain):
- later chapters: line 7 "handing over to the lattice of Chapter 12"; line 644 "one for the lattice of Chapter 12"; line 676 "The instanton effects of Chapter 11"; line 827 "on a lattice (Chapter 12)".
- earlier chapters: line 5 "The Lie algebra of Chapter 9"; line 9 "The conventions are those of Chapter 9"; line 17 "Yang–Mills theory of Chapter 9"; line 26 "ghost terms of Chapter 9"; line 28 "which Chapter 9 computed"; line 189 "the BRST symmetry of Chapter 9"; line 176 "the φ⁴ case of §5.4.1" (bare §, the same section is linked at line 156); line 270 "Chapter 6's ultraviolet Landau pole".
- own chapter: line 278 "compared in Sub chapter 10.4"; line 284 "Section 10.4.1 takes up"; line 335 "Section 10.4.1 shows"; line 355 "where Section 10.4.3 shows"; line 446 "Sub chapter 10.3 shows"; line 638 "Section 10.2.1 introduced"; line 754 "where Section 10.4.3 shows".
Fix: link each, e.g. `[Chapter 12](12-lattice-field-theory.md#…)`, `[§10.4.1](#1041-λ_qcd)` (check slug), `[§5.4.1](05-phi4-renormalization.md#541-the-β-function-from-the-bare-coupling)`.
Verified: links.py BARE output + grep for "Sub chapter".

### C-14  [consistency: dim-reg convention] [severity: imprecise] [confidence: high]
File: 10, line 9 (and Intro, see later entry if repeated there)
Text: "Loop integrals are regulated in `d = 4 − ε` dimensions, the convention of [Chapter 5] onward, in which the one-loop pole reads `2/ε`."
Problem: Chapter 8 (line 9, 186–192) regulates in `d = 4 − 2ε` "as in Chapter 4" and writes poles as 1/ε. So "Chapter 5 onward" is not true of the whole book; a reader moving from Ch 8's `−(m²/32π²)[1/ε …]` to Ch 10's `Z = 1 + z a (2/ε)` meets a silent convention switch. (Ch 6 line 44 states 4 − ε explicitly; Ch 8 states 4 − 2ε explicitly; so each chapter is internally consistent, but this cross-chapter claim is wrong.)
Fix: "the convention of Chapters 5–7 (Chapter 8 uses Chapter 4's `d = 4 − 2ε`), in which the one-loop pole reads `2/ε`". Alternatively change Ch 8's convention sentence to point out the difference.
Verified: read 08 lines 9, 186–200.

## Chapter 11 (11-anomalies-instantons.md)

Checked: classical axial divergence 2imψ̄γ⁵ψ; S/P rotation by 2α; the 1D and 4D surface terms (π²a/2 via ⟨k̂k̂⟩ = δ/4); FF̃ = −4E·B and FF = 2(B² − E²) from the stated conventions (redone by hand: ε^{μνρσ}F_μνF_ρσ = 4ε^{0ijk}F_{0i}F_{jk} = −8E·B), hence ∂j⁵ = +(e²/2π²)E·B = −(e²/8π²)FF̃; Tr γγγγγ⁵ = −4iε with ε^{0123} = +1 (direct computation, matches QFT book 09 line 482); spectral-flow sums and Q_R = Φ − ½; LLL algebra (π×π = iqB, α_z = γ⁵Σ_z), 4D rate q²EB/2π²; 2D heat-kernel traces; 4D index N₁₂N₃₄ = 6; π⁰ width (g, Γ = g²m³/64π = α²m³N_c²/576π³f², 7.78 eV; N_c table; τ = 8.46 × 10⁻¹⁷ s; Exercises 11.9, 11.10); d-symbol values; SM anomaly sums incl. ΣY³ term by term, N_c dependence (3 − N_c)/4 and (N_c − 3)/6, anomaly-free charges for general N_c; B − L sums; instanton profile, S₀ forms, Pöschl–Teller spectrum and det′ ratio 1/12ω², K and the splitting formula; Example 11.18/11.20 numbers; the AQM cross-check (its Example 7.24 exact 1.354598e-02 = 0.1219138/9 ✓; its Example 7.26 "+3.5 %" ✓); Exercises 11.15–11.19, 11.21–11.27; BPST density normalization (Q = 1, half inside ρ); pendulum S₀ = 8√(IV₀), ℓ = 1 det′/det₀ = 1/4ω², band width 4ω√(2S₀/π)e^{−S₀}; Weinberg bound 233.79 MeV. Known items: the anomaly sign is stated as +(e²/2π²)E·B and no other chapter or the Introduction restates THEORY's FF̃ sign (grep for "8π²)F" / "E·B" outside Ch 11 finds nothing); N_c/6 vs N_c/3 for τ³/2 is handled (line 344–346, course-errors item); Bär–Wiese 2001 and Nielsen–Ninomiya 1983 citations correct. All links resolve; AQM §5.4.2, §7.4.3, §8.3.3, §12.3.1 and QFT §7.1.1, §7.3.1, §7.3.2, §12.2.2 exist with matching content.

### C-15  [citation, sister book] [severity: imprecise] [confidence: medium]
File: 11, Conventions paragraph (line ~7)
Text: "`E^i = F^{i0}` and `B^i = −½ε^{ijk}F^{jk}`, as in the quantum field theory book (§7.1.1 and §7.3.1)"
Problem: The QFT book's §7.1.1 (Clifford algebra) and §7.3.1 (trace theorems, ε^{0123} = +1) fix the metric, γ⁵ and ε; the E and B conventions are in its §8.1.1 (08-…md line 23: `F_{0i} = E^i`, `F_{ij} = −ε_{ijk}B^k`, equivalent to the chapter's choice).
Fix: "(§7.1.1, §7.3.1 and §8.1.1)".
Verified: grep in quantum-field-theory/book.

## Chapter 12 (12-lattice-field-theory.md)

### C-16  [physics: convention mixing] [severity: error] [confidence: high]
File: 12-lattice-field-theory.md, §12.1.2 (lines ~137–141 and ~170)
Text: "`U_μ(x) = e^{i a g A_μ(x)}` … transforming as `U_μ(x) → Ω(x) U_μ(x) Ω†(x + μ̂)`" and "`U_p = exp(i a² g F_μν(x) + O(a³))`, `F_μν = ∂_μA_ν − ∂_νA_μ − ig[A_μ, A_ν]`"
Problem: The chapter says it follows §9.1, where `D = ∂ − igA`, `A′ = UAU⁻¹ − (i/g)(∂U)U⁻¹` and `F = ∂A − ∂A − ig[A,A]`. A link `e^{iagA}` that transforms as `Ω(x)UΩ†(x+μ̂)` belongs to the OPPOSITE convention, `D = ∂ + igA`. Check with U(1): `A → A + ∂α/g` sends `e^{iagA}` to `e^{iagA}e^{i(α(x+a)−α(x))}`, but `ΩUΩ†(x+μ̂)` needs `e^{i(α(x)−α(x+a))}`. Also, by BCH the plaquette of `e^{iagA}` links is `exp(ia²g(∂_μA_ν − ∂_νA_μ + ig[A_μ,A_ν]))`, so the displayed `F` with `−ig[A,A]` is wrong for the displayed link. The Wilson action is unaffected (it depends on Re Tr U_p, which is even under A → −A), but the formulas as written contradict each other and Ch 9.
Fix: use `U_μ(x) = e^{−iagA_μ(x)}` (the convention consistent with §9.1's `D_μ = ∂_μ − igA_μ`), which gives `U_p = exp(−ia²gF_μν + O(a³))` with Ch 9's `F`; the expansion `1 − (1/N)Re Tr U_p = (1/2N)Tr X² + …` and everything after is unchanged. Alternatively, keep `e^{iagA}`, write `F = ∂A − ∂A + ig[A,A]` and say that this is the `D = ∂ + igA` convention, opposite to Chapter 9.
Verified: algebra (BCH to second order) and script C-work/plaq_sign.py: for random constant SU(2) A₁, A₂, log(U_p)/(ia²g) matches +ig[A₁,A₂] (difference → 0 as a, 0.078 → 0.039) and not −ig[A₁,A₂] (difference 1.37).

Checked (rest of Ch 12): Example 12.1 arithmetic; p̂ and Example 12.2 (S_kin = L sin²(k/2) = (L/4)p̂²); the Bessel form of the lattice tadpole, 0.154933 and the 1/16 sphere value, slope 1/16π²; Exercise 12.2 (0.494933); Wilson-action expansion and β = 2N/g², β = 1/(g²a^{4−d}); Example 12.5 ratio correction −ε²TrX⁴/(12TrX²) and Tr X⁴ = ½(Tr X²)² for 2×2 and 3×3 traceless; Example 12.6 and Exercise 12.4 (1.232710, e^{−1.23} = 0.29); axial-gauge counts; strong-coupling series to β⁵/96 and weak series to 1/(8β³) (redone from the Bessel asymptotics); Exercise 12.6 (⟨θ²⟩ = 1/β + 1/2β²); Exercise 12.7 (σ₂/σ₁ = 3.3251); area law numbers; character-expansion finite-volume corrections (4.7 × 10⁻¹¹ at β = 2, 7.4 × 10⁻⁶ at β = 4, recomputed); ΔS formula and the u1_metropolis excerpt (matches qfd.py, as do the phi4_lattice_action, integrated_autocorrelation_time and binning_errors excerpts); AR(1) τ_int, window bias 0.0097 and error 0.149; binning plateau and the 7 % noise at 97 blocks; Exercise 12.13 (6.0 × 10⁷ samples, 3.8 × 10⁶ sweeps); Examples 12.19–12.22 deviations (−0.12, −0.12, +1.27; naive 2.22σ; χ_t = 0.0075; ×20 τ ratio; 0.14σ); Exercises 12.14 (0.4835), 12.15 (4.6 × 10⁴); σ = g²/2 and the a² expansion ½ + x/4 + 11x²/48; Richardson 0.499986 and remainder −(11/48)/16384; aΛ = exp(−4π²β/(Nβ₀)), Δβ = 0.5794 (SU(3)) and 0.2575 (SU(2)); naive and Wilson doubler counting; GW relation and overlap identities (Exercise 12.20). Known items: τ_int(Q²) = 33.3 is presented as the short, under-sampled run and corrected by the 15 000-sweep run (0.476 ± 0.042, τ = 34.9) — correctly handled; s/b: Ch 12 uses b only for block length, no clash. Further-reading entries verified (Wilson 1974, Creutz 1983, Montvay–Münster 1994, Rothe 4th ed. 2012, Gattringer–Lang 2010, Nielsen–Ninomiya 1981 (I), Ginsparg–Wilson 1982, Neuberger 1998, Flyvbjerg–Petersen 1989, Wolff 2004). All 19 links resolve; sister refs (CP §10.2.1, §10.2.2, §10.4.1; AQM §8.3.2) exist with matching titles.

### C-17  [citation, known item] [severity: imprecise] [confidence: high]
File: 12, §12.4.2 (line ~890) and §12.3.2 (line ~526)
Text: "Lüscher (1998) found an exact, deformed lattice chiral symmetry"; "Madras and Sokal (1988) take the smallest W ≥ c·τ_int(W)"
Problem: Both are cited author–year in the text but have no Further-reading entry (proof-known flags Lüscher 1998). The only Lüscher entry in the book is the 1982 topology paper (Ch 11's list).
Fix: add "M. Lüscher, *Exact chiral symmetry on the lattice and the Ginsparg–Wilson relation*, Physics Letters B, 1998." and "N. Madras and A. D. Sokal, *The pivot algorithm: a highly efficient Monte Carlo method for the self-avoiding walk*, Journal of Statistical Physics, 1988." (the paper with the automatic-window prescription; confidence on that title medium — verify).
Verified: read the Further-reading list; titles from memory (Lüscher title high confidence).

## Introduction (00-introduction.md)

Checked: every roadmap figure for Chapters 6–12 against those chapters (52.64; 1.76/4.17; −5/3, +1; 24 %; 0.583/0.627/0.630; 3.28/1.64; ν = 1.34; 76 %; m_S = 0.059 m_V; Γ''/N 0.96/0.11/0.010; 10.26076242/5.13038121; 0.2794/0.3191; 87.8/211.9 MeV; 0.358/0.473; 142.5 MeV; 7.78/0.86 eV; 1 % from S₀ = 10; −1.27 → −71/72; β(σ/g² − ½) → ¼; 1.3 binned errors; G_F^{−1/2} = 292.81 GeV; 0.01899743). The Chapter 1–5 figures are checked as I read those chapters (entries below if any fail). All 80 links resolve; every sister-book section cited in "What you need to know beforehand" exists with a matching title (QFT §4.3, 5.2–5.4, 8.3, 9.4, 11.1–11.2, 11.2.2, 11.3.3, 12.2–12.3; QM §5.1.2–5.1.3; AQM §7.4.3, 8.1, 8.3.1–8.3.3; CP §10.1–10.4). Known items: anomaly sign not restated; d-convention statement — see C-18; 33.3 — see C-19.

### C-18  [consistency: dim-reg convention, known item] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Regularization and renormalization" (line ~761)
Text: "From [Chapter 5] on, the book follows Peskin and Schroeder (1995) in writing `d = 4 − ε`, so the same pole reads `2/ε`"
Problem: Chapter 8 regulates in `d = 4 − 2ε` (08 lines 9 and 186: "loops are regulated in `d = 4 − 2ε` … as in Chapter 4", pole `1/ε`). The Introduction's convention table and Ch 10 (C-14) both say "from Chapter 5 on". Either the statement or Ch 8 must change.
Fix: "From [Chapter 5] on, except in the effective-potential calculation of [Chapter 8], which keeps Chapter 4's `d = 4 − 2ε`, the book follows …" (or convert Ch 8 to 4 − ε).
Verified: read 08 lines 9, 186–200.

### C-19  [known item: τ_int = 33.3] [severity: imprecise] [confidence: high]
File: 00, roadmap for Chapter 12 (line ~415–417)
Text: "The topological charge freezes: its autocorrelation time grows from 0.8 to 33.3 sweeps between `β = 1` and 4."
Problem: 33.3 comes from the 3000-sweep run that Chapter 12 itself shows under-samples topology (⟨Q²⟩ = 0.221 vs exact 0.482); Ch 12 (line ~697) says the short run's 33 "was itself uncertain" and the 15000-sweep run gives 34.9. Quoting 33.3 to three figures as the measured value is what proof-known asks to avoid.
Fix: "…grows from 0.8 sweeps at `β = 1` to about 35 at `β = 4`, where a short run samples it so poorly that it gets `⟨Q²⟩` wrong by half."
Verified: 12 Example 12.22 and line 697.

### C-20  [physics, consistency with Ch 11] [severity: imprecise] [confidence: high]
File: 00, lines ~116–118 and ~403–404 (also the hook at lines 13–14)
Text: "The anomalies of gauge currents must cancel within each generation, and they do only if quarks come in three colours." / "Gauge anomalies cancel within one Standard Model generation, quarks against leptons, only for three colours."
Problem: Chapter 11 (§11.2.2, "Charges Fixed by Consistency", Example 11.14) shows the opposite in general: for any N_c the hypercharges can be chosen anomaly free, and then the π⁰ width does not count colours at all (Bär–Wiese). N_c = 3 is selected only together with the OBSERVED hypercharges (course-errors, Ch 11 item). The Introduction states the unconditional version.
Fix: "…and with the observed quark and lepton charges they do only if quarks come in three colours." Same qualifier at line 404 ("only for three colours, given the measured hypercharges").
Verified: 11 lines 457–498.

### C-21  [conventions] [severity: imprecise] [confidence: medium]
File: 00, "Gauge theories" (line ~798–800)
Text: "**Anomalies** use `ε^{0123} = +1` and `F̃^{μν} = ½ε^{μνρσ}F_ρσ` …; the opposite convention flips the sign of the anomaly."
Problem: The opposite convention flips the sign of the `FF̃` form of the anomaly equation, not the anomaly; Ch 11 (line 85, Exercise 11.3) stresses that `∂j⁵ = (e²/2π²)E·B` is convention independent.
Fix: "the opposite convention flips the sign with which the anomaly is written in terms of `FF̃`; the `E·B` form is the same in both."
Verified: 11 lines 81–85, 117–121.

### C-22  [language/markdown] [severity: typo] [confidence: high]
File: 00
- lines ~418–420: the last three lines of the Chapter 12 roadmap paragraph are indented by three spaces ("   `O(a²)` correction. The failures: …"), unlike every other paragraph; harmless in CommonMark but a stray formatting slip → remove the indentation.

## Chapter 1 (01-path-integrals.md)

Checked: the sliced kernel algebra (A, J, det tridiag = N, prefactor → (2πT)^{−1/2}; 0.2403853247), Example 1.3 eigenvalues and ln det 3.92094821, m̂ = 0.4949 (1/m̂ ≈ 2), Example 1.5 (m̂/a = 0.999896, (ma)²ω/24 ≈ 10⁻⁴), Exercise 1.4 (35.2 TB), Exercise 1.6 (0.37131295, 0.56914206, recomputed), aliasing formula of Example 1.6, Example 1.7 determinant, Example 1.8 (√(2.75/3) = 0.957), Exercises 1.7–1.8, 1.12 (1+2+2+2+8 = 15), (2n−1)!! counts, the iε algebra A(p) = ε − i(p² − m²) and D_F = i/(p² − m² + iε), Example 1.13 (0.063593 + 0.794913i), Exercise 1.14 (0.5857864 etc.), W = G(0) + G(r) and the static energy, Example 1.16 (m̂ = 0.49493292, −0.59141031, e^{−m̂}), Exercise 1.17 (0.24935349, 0.77930445, 4.010), Fresnel tails 2/L, Example 1.18 first-order shift (ε/2)√(2π), contour-rotation sector argument, Grassmann sign bookkeeping (Example 1.19, Exercises 1.22–1.23, 1.26 three swaps), Example 1.21 determinants (5.5, 9.86, 5.4375), Example 1.22 entries, Pfaffian sign rule and 1·6 − 2·5 + 3·4 = 8, Exercise 1.27 cross-term cancellation. Course-errors items: the fermion-loop sign is stated in the corrected form (complex fermion +Tr ln A vs complex boson −Tr ln A, line 819) and the grid integrator's silent symmetrization is disclosed (line 307). Sister refs all exist with matching titles (QFT §2.2.1, §4.3.2, §5.2, §5.2.3, §7.4.1, Example 4.1, Exercise 4.19; AQM §8.1.1, §8.1.2, §8.2.1, Exercise 8.1). Intro claims for Ch 1 (105 pairings, 2/L) confirmed. Further reading correct.

### C-23  [reference convention, known item] [severity: imprecise] [confidence: high]
File: 01-path-integrals.md (proof-known: "Ch 10 and Ch 1 originally cited later chapters in plain text; check all are now links" — two remain)
- line ~273: "gauge fields ([Chapter 9](…)) and instantons (Chapter 11) have such zero modes" → `[Chapter 11](11-anomalies-instantons.md#1132-the-dilute-instanton-gas)`.
- line ~855: "Witten's global SU(2) anomaly, which Chapter 11 meets as the requirement that the number of fermion doublets be even" → link to `11-anomalies-instantons.md#1122-gauge-anomalies-must-cancel`.
Verified: links.py BARE output.

### C-24  [math notation] [severity: typo] [confidence: medium]
File: 01, §1.4.1 "Berezin's Integral" (line ~744)
Text: "`∫dθ f(θ) = ∫dθ (a + bcθ′) → bc,  so  dθ = (1/c) dθ′`"
Problem: As written it integrates an expression in θ′ with dθ and gets bc; the intended statement is ∫dθ f(θ) = b while ∫dθ′ f(cθ′) = ∫dθ′(a + bcθ′) = bc, hence dθ = (1/c)dθ′.
Fix: "`∫dθ f(θ) = b`, but `∫dθ′ (a + bcθ′) = bc`, so `dθ = (1/c) dθ′`".

## Chapter 2 (02-euclidean-lattice.md)

Checked: the Wick rotation of S_M, Example 2.2 pole bookkeeping and Exercise 2.2, proper-time representation and K₁ asymptotics (8.8 % = 3/(8mr) − …), Exercise 2.3 (0.985), Exercise 2.4 (1.4090), sliced trace, Example 2.5 leading error βa² cosh(β/2)/(96 sinh²(β/2)) = 2.2731 × 10⁻⁵, fermion determinants 1 ± r^N (Exercise 2.7, N = 3), Matsubara product identity and Euler product, physical-units numbers (1.4138 fm, 1.7407 × 10¹² K, 1.3155 fm, 25.461 fs; Exercise 2.9), AR(1) variance a/(2 sinh m̂), residue derivation of G(n), Example 2.10 eigenvalues (and that they are 2× Example 2.7's), G(0) = 1/√(m²(4 + m²a²)), image sum/cosh form, ξ = 1.010238, the O(a²) continuum expansion and crossing at x = 3/m, Exercise 2.13 (0.48542431, 0.50033558), arcsinh series and the next term −5m⁷a⁶/7168, tuned bare mass, proper-time tadpole integral and the d = 2/4 behaviours, Exercises 2.15–2.17, Mehler matching (μω = sinh m̂, cosh m̂ = 1 + M²/2, prefactor 1/√2π, μ = 1.04133), |⟨0|φ|1⟩|² = 1/(2 sinh m̂), Example 2.19 ln Z = −3.95909953 vs −3.99966448 (the Introduction's figure ✓), F → ω/2 and Exercise 2.22 (0.98987), Ising-chain T, Z₁₀, ⟨s₀s₃⟩ with images, ξ(1) = 3.6718609, Exercises 2.20–2.21, link vs site reflection and T = DKD positivity, Example 2.22 (T² eigenvalues), the improved-action symbol (1 − c)(7 − c)/3, poles 4 ∓ √(9 − 3M²), partial fractions and the signs of w₁, w₂, Exercise 2.23 (arccosh 7 = 2.6339). Course-errors item (reflection positivity ⇔ T positive only for link reflection) is stated correctly (line 817). Sister refs exist and match (QFT §4.3.3, §6.4.1 = Example 6.25 Yukawa; AQM §8.3.1, §8.3.2, Example 8.16 = 0.98986585, §8.4.2; CP §10.2.1, §10.3.2, Exercise 10.5). Known item: Mermin–Wagner 1966 is not cited anywhere in the book (grep), so nothing to check; Kac 1949, Glimm–Jaffe 2nd ed. 1987, Montvay–Münster 1994, Wick 1954, Osterwalder–Schrader 1973, Coleman 1973, Onsager 1944 entries are correct.

### C-25  [reference convention] [severity: imprecise] [confidence: high]
File: 02-euclidean-lattice.md — bare in-book references:
- line 5: "Sub chapter 2.1 makes … Sub chapter 2.2 builds … Sub chapter 2.3 solves … Sub chapter 2.4 recovers"
- line 9: "From §2.1.2 on"; line 49: "(§1.3.3 found a truncation error …)"; line 184: "(§2.3.2)"; line 224: "§2.3.3 shows"; line 339: "the lattice propagator of §2.3.1"; lines 702, 706: "§2.3.2"; line 714: "(§2.2.1)"; line 834: "the `O(a²)` errors of §2.3.3"; line 773: "Chapters 7 and 12 follow".
Fix: link each (`[§2.3.2](#232-correlation-length-and-the-continuum-limit)`, `[§1.3.3](01-path-integrals.md#133-where-it-fails-the-minkowski-integral-oscillates)`, etc.).
Verified: links.py BARE output.

## Chapter 3 (03-generating-functional.md)

Checked: Example 3.2 (G, JGJ = 0.18, moments 17/25 etc.), p₆ (Exercise 3.1), Example 3.3 polynomial and the 12 + 3 split, every symmetry factor in Example 3.4 by hand (8, 2, 1, 16, 48, 4, 4, 6, 2, 2) and Exercise 3.3 counts, the Bessel closed form and the pure-quartic bound 0.9001 (ratio 0.797), c_n and c₂, c₃, 35/384 = 1/16 + 1/48 + 1/128, W = −λ/8 + λ²/12 − 11λ³/96 and the −11/1024 disconnected part, Example 3.8 numerator/division and the (34/9)λ⁴ next term (2.4 × 10⁻⁵), Exercise 3.7, cumulant formulas, Binder U = −G₄/(3G₂²), the quartic ratio 3 − Γ(1/4)Γ(5/4)/Γ(3/4)² = 0.81156 and U = 0.27, Γ″ = 1/W″, Γ‴ and the corrected Γ⁗ = −W⁗/W″⁴ + 3W‴²/W″⁵ (course-errors item handled, line 518), Γ⁽²⁾ = 1 − Σ and Γ⁽ⁿ⁾ = −(1PI) (line 501), the six-point tree relation and the −65λ³/−15λ³ split, triangle S = 1, Exercise 3.16 (W_tree, 6!/72 = 10), Exercise 3.17 (1/48 + 1/48 + 1/32 + 1/24 = 11/96, each S re-derived), ħ counting and W(λ, ħ)/ħ = W(λħ, 1), the two-loop bracket and 5/162, ring count (2k)!/(2^{k+1}k), the −5/12 from the bracket, ratio test and Stirling estimate, optimal truncation e^{−N*}/√(πN*) and the "10 to 14 times" claim, the Laplace density ρ(t) and the Lagrange-remainder bound, the Stieltjes remark (correct: ρ is completely monotone as a product of t^{−3/4} and e^{−√(6t)}), saddles x² = 6/g, S = 3/(2g), S″ = −2, the K_ν continuation (DLMF 10.34.2 with m = −1), dispersion integral and leading (2/3)ⁿ(n−1)!/(π√2), the n = 20 correction 0.990132, Exercises 3.23–3.24. Known items: "barbell" (reducible cubic one-line, line 662) and "dumbbell" (1PI two-line λ², Example 3.4) used as stated; links into Ch 3 from Chs 4, 6, 7, 8, 11 all point at sections that hold the cited content (3.3 exists only as 3.3.1–3.3.2; Ch 4's §3.3.2 link is about 1PI ✓). Sister refs exist (QFT §5.3.2, §5.3.3, §5.4, §5.4.2, Exercise 5.20; QM §11.2.2; AQM §7.4.3, §8.4.1; CP §1.3.2, §10.1.1, §10.3.3). Intro claims for Ch 3 (−1/8, 1/12, 1, −3/2, n!(2/3)ⁿ, 2.18 × 10⁻⁸ at N = 15, 4.8 % at λ = 1) confirmed. Citations (Jona-Lasinio 1964, Dyson 1952, Bender–Wu 1969, NIST Handbook 2010) correct.

### C-26  [numbers] [severity: imprecise] [confidence: high]
File: 03, Exercise 3.25 answer (line ~929)
Text: "its smallest term, about `e^{−3/2}/√π ≈ 0.13`, sets a floor of order 10%."
Problem: The chapter's own estimate of the smallest term is `e^{−N*}/√(πN*)` with `N* = 3/(2λ)`; at λ = 1 that is `e^{−3/2}/√(3π/2) = 0.103`, not `e^{−3/2}/√π = 0.126` (the √N* was dropped). The actual smallest term is `|c₂| = 0.091` (terms 1, 0.125, 0.091, 0.125, …).
Fix: "its smallest term, `|c₂| = 0.091` (the estimate `e^{−N*}/√(πN*)` with `N* = 3/2` gives 0.10), sets a floor of order 10%."
Verified: c₁ = −1/8, c₂ = 35/384 = 0.0911, c₃ = −0.1253; e^{−1.5}/√(1.5π) = 0.1028.

## Chapter 4 (04-loops-regularization.md)

Checked: L, nV = E + 2I and D for all eight diagrams of Example 4.1, D = d − ((d−2)/2)E − [g]V derivation, Examples 4.2–4.3 tables, Exercise 4.2 (D and loop counts 1, 2, 1, 0 — the course-errors item about (4, 2) being a tree is handled), Exercise 4.3 Yukawa counting, closed forms of I₁, I₂, I₃ and the 16π²-scaled limits, Exercise 4.5 (0.00658616), Example 4.6 rows, Fermi/Planck numbers (292.81, 246.22, 6.70883 × 10⁻³⁹, 1.22089 × 10¹⁹, 4.959 × 10¹⁶, 10⁻¹⁰ at a few MeV), Exercises 4.6–4.8, Example 4.9 counts, S_d and the cutoff bubble closed form, decade increment ln100/16π², Exercise 4.10 smooth cutoff (−1 − γ_E, 12.2383), Exercise 4.11 (0.60403181), master integral, Example 4.12 d = 3 hand value, residue 1/8π² and slope (ln4π − γ_E)/16π² (re-derived), the MS-bar expansion, Exercise 4.13 tadpole expansion, Exercise 4.14 (ε = ε′/2), μ̄ = 2.656μ, cutoff − MS-bar = −1/16π², Exercise 4.15 (μ = Λ/√e), Exercise 4.17 (0.00841259, 4 % = m₂²/Λ²), Feynman identities and Exercise 4.18 Jacobian, Exercise 4.19 (1/9), completing the square and Δ, B₃ = arctan(p/2m)/(4πp) (1/32 at p = 2m), surface term a/(32π²) (consistent with Ch 11's π²a/2), Exercise 4.20, the bubble closed form ln(μ²/m²) + 2 − β ln((β+1)/(β−1)) (−0.15204470, −0.49290096), small/large-p limits, V(Q²) limits and the (α/3π)[ln − 5/3] connection, ⟨n₁⁴⟩ = 3/(d(d+2)), sign-change radius √(d/(2−d)), P_Λ = −Λ⁴/(32π²(Λ²+m²)) (algebra redone), P = 0 in dim reg via m²I(d,2) = (1 − d/2)I(d,1), Example 4.29 numbers, Exercises 4.27–4.29 (c₁ = −1.33, c₂ = 0.33). Course-errors items: the "terms of P" use 0.0311/0.641 (not |I(d,1)|) and "about 0.5" at d = 0.8–1.5, as corrected. Sister refs all exist and match (QFT §3.4.2, §11.1.1, §11.2.1, §11.2.2, §11.3.1, §11.3.2, §11.4.1). The Intro's Ch 4 claims (D = 4 − E, −0.00633257, photon mass ∝ Λ² vs 0) confirmed. Further reading correct ('t Hooft–Veltman 1972, Bollini–Giambiagi 1972, Weinberg 1960, Feynman 1949, Collins 1984).

### C-27  [reference convention] [severity: imprecise] [confidence: high]
File: 04, line ~714: "The same surface term, in the fermion triangle, is the origin of the chiral anomaly of Chapter 11." → link `[Chapter 11](11-anomalies-instantons.md#1111-two-currents-and-one-triangle)`.
Also (C-18 location): line ~9 "from [Chapter 5] on the book writes `d = 4 − ε`" — not true of Chapter 8.

## Chapter 5 (05-phi4-renormalization.md)

Checked: D formula and Example 5.1, dimensions in d = 4 − ε, the bare/renormalized split (Exercise 5.2), Exercise 5.1 (φ⁶ in d = 3, consistent with Ch 4 Exercise 4.6), tadpole Feynman rules and sign (Γ⁽²⁾ gets +(μ^ελ/2)∫), the Γ(−1 + x) expansion and the tadpole finite part (consistent with Ch 4 Exercise 4.13 under ε → ε/2 and with Ch 6's −λm²/(16π²ε)), Example 5.4, δ_m (MS-bar) and the finite Γ⁽²⁾, m_P², γ_m = λ/16π² from fixed m_P (matches Ch 6), Example 5.5 (0.99841686, 1.00729065, ratio ≈ 4), T_Λ and the bare mass at Λ = 10, 1000 (0.848992, −1582.12, 1583.14), Exercise 5.6, contraction counts 576/2304, s + t + u = Σp², tetrahedron (cos = −1/3) and Exercise 5.9, the O(N) tensor identity (N + 4)δδ + 2δδ + 2δδ → (N + 8)T and the λ_H translation (24λ_H²/16π²), bubble expansion and the 1.954 MS/MS-bar offset, the J(p²) derivation by parts and partial fractions (re-derived), Example 5.10 integral 0.0907013, threshold continuation (J(2) = −0.42920, J(5) = −1.56959 − 1.40496i) and the optical-theorem check λ²β/(32π) = 0.00770506, Exercises 5.10–5.12, MS (δ_λ = 3λ²/16π²ε) vs MS-bar and λ_MS = λ_MS-bar + (3/2)cλ² = 0.50463974, Example 5.13 (−0.00475/ε), Exercise 5.14 (0.4952506), MOM conversion and residual −2a²λ³ − a³λ⁴ (−8.08 × 10⁻⁵), prediction difference −2abλ³ − a²bλ⁴ (Exercise 5.17: a = 0.017941, b = −0.068490, 3.848 × 10⁻⁵), the universal-coefficient algebra (λ′⁴ coefficient g + a(d − c²) − bc re-derived; 1.69599 × 10⁻⁵), Exercise 5.16 (J = −0.259160), β from λ_B incl. the −2a²λ³/ε remainder (course-errors item handled) and the summed poles λ/(1 − aλ/ε), Example 5.18 (6.5 %), μ-independence of the vertex and Example 5.19, Exercise 5.20 (52.638ε, 39.478ε, 1/3, 1/4), MOM slope closed form, Examples 5.20–5.22 and Exercises 5.22 (0.376775), 5.23 (+3a²/70), cutoff bare coupling and leading-log sum (Example 5.23), triviality bound (Example 5.24, matches Ch 6 Ex 6.13), Exercise 5.25. Intro claims for Ch 5 (0.01899743, 0.9 %/0.06 %/8.02) confirmed. Known item: Γ⁽⁴⁾ sign stated correctly (line 245, "opposite sign of the amputated four-point function"). QFT sister refs exist and match (§6.1.3 Example 6.7 optical theorem, §6.2.2 LSZ, §6.4.2 σ = λ²/(32πs), §11.3.2, §11.3.3). Further reading correct ('t Hooft 1973, BBDM 1978, Appelquist–Carazzone 1975, Aizenman–Duminil-Copin 2021, Collins 1984).

### C-28  [cross-reference] [severity: error] [confidence: high]
File: 05-phi4-renormalization.md, §5.2.1 after Example 5.7 (line ~259)
Text: "The quantum field theory book, [§5.3.2](#532-momentum-subtraction-and-scheme-independence), counted symmetry factors as relabellings of a diagram"
Problem: A sister-book citation has been turned into a link to THIS chapter's §5.3.2 ("Momentum Subtraction and Scheme Independence"), which has nothing to do with symmetry factors. The intended target is the QFT book's §5.3.2 "Symmetry Factors" (exists, quantum-field-theory/book/05-…), and sister books must be cited in plain text, never linked.
Fix: "The quantum field theory book, §5.3.2, counted symmetry factors as relabellings of a diagram".
Verified: links.py target heading; grep of QFT book headings.

### C-29  [language] [severity: typo] [confidence: medium]
File: 05, after Example 5.5 (line ~181)
Text: "The MS-bar mass changes by 0.7% between `μ = 1` and `μ = 10`, the physical mass by 0.005%"
Problem: Both figures are for the squared masses (m²: 1 → 1.00729; m_P²: 0.99841686 → 0.99836374, i.e. 0.0053 %); the masses themselves change by 0.36 % and 0.0027 %. Same slip as C-4 in Ch 6.
Fix: "The MS-bar mass squared changes by 0.7% …, the physical mass squared by 0.005%".

### C-30 (addendum to Chapter 6)  [cross-reference] [severity: imprecise] [confidence: medium]
File: 06, §6.1.1 (line ~164)
Text: "The one-loop vertex of [Chapter 5](05-phi4-renormalization.md#531-minimal-subtraction-and-ms-bar), written in terms of the MOM coupling defined at `μ`, is F(L, λ) = λ + bλ²L"
Problem: The link goes to §5.3.1 (MS and MS-bar), but the sentence is about the MOM coupling, which Chapter 5 defines and uses for exactly this vertex in §5.3.2 (symmetric-point condition, `phi4_symmetric_vertex`). (Also, Ch 6 line 3 says "Chapter 5 ended with" the number 3/16π² from two places; Ch 5 actually ends with §5.4.3 on triviality — the two measurements are §5.4.1–5.4.2. Very minor.)
Fix: link `05-phi4-renormalization.md#532-momentum-subtraction-and-scheme-independence`.
Verified: read 05 §5.3.1 and §5.3.2.

