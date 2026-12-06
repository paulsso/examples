# Proofreader C — quantum-field-theory book

Reading order: 06, 07, …, 12, 00, 01, …, 05.
Mechanical checks run over the whole book (C-work/links.py): every `[§N.k](file#anchor)` and
`[Chapter N](file)` link's text agrees with its target file and anchor, and every anchor
exists. No mismatches found. Bare unlinked references are listed per chapter below.

## Summary

29 findings (C-1 … C-29). All twelve chapters and the Introduction read in full; every chapter program run (all exit 0; `make book-check` passes; `theory_examples.py` 239/239).

| category | count | error | imprecise | typo |
|---|---|---|---|---|
| 1 physics / math | 8 | 1 (C-11) | 6 (C-4, C-7, C-9, C-15, C-17, C-27) | 1 (C-12) |
| 2 numbers | 3 | 0 | 2 (C-19, C-20) | 1 (C-5) |
| 3 cross-references / analogies | 11 | 1 (C-23) | 9 (C-1, C-2, C-8, C-10, C-16, C-18, C-24, C-26, C-28) | 1 (C-21) |
| 4 consistency | 3 | 0 | 2 (C-13, C-14) | 1 (C-22) |
| 5 citations | 1 | 0 | 1 (C-3) | 0 |
| 6 language / format | 3 | 0 | 0 | 3 (C-6, C-25, C-29) |
| total | 29 | 2 | 20 | 7 |

Five most serious:
1. **C-11** (10 §10.4.2): crossing the outgoing μ⁻ into the initial state makes it a μ⁺; the stated moves give e⁻μ⁺ → e⁻μ⁺, not e⁻μ⁻ → e⁻μ⁻ (formula survives only because tree-level |M|² is the same).
2. **C-23** (06 Example 6.25): `radial_fourier_3d` is attributed to §1.3.2 (Causality in Quantum Theory); it is introduced in §1.4.2 (Chapter 8 links it correctly).
3. **C-17** (12 §12.4.3): "m_W² = πα/(√2G_F sin²θ_W(1 − Δr))… raising m_W" is true only with the on-shell sin²θ_W solved self-consistently; with the fixed 0.2311 of the preceding pages the same formula lowers m_W to 78.75 GeV.
4. **C-12** (10 Exercise 10.19): the cross-term factor is written (−η) — with η = −1 that gives −4e⁴u²/(st), not the stated (and correct) +4e⁴u²/(st).
5. **C-27** (03 Example 3.3): the Gaussian-overlap formula quoted is the amplitude (0.9727), but the printed and program value is its square (0.9462), compared with |⟨000|0⟩|².

Also notable: C-13 (Chapter 10 renames the electron/positron operators b, d while Chapters 7 and 9 use a, b), C-20 (the Introduction's "596 index combinations" matches no chapter), C-4 (Ch 6: six of the nine "disconnected" first-order diagrams are tadpole corrections, not part of the 1 of S). Proof-known items still open: bare chapter references in Ch 3, 6, 10 (C-28, C-1, C-16); Example 12.6 noisy rows (C-19); P&S section numbers in Ch 6 checked (C-3: 4.7 should be 4.7–4.8; 4.5 and 10.2 fine). Ch 10 follows the e = −|e| convention except for the wording in C-14; γ⁵/ε conventions consistent everywhere.


## Chapter 6

### C-1  [3 cross-ref] [severity: imprecise] [confidence: high]
File: 06-scattering.md, lines 9, 40, 244, 287, 298
Text: "normalized as in Chapter 3", "spinors enter in Chapter 7", "`a_p†|0⟩` of Chapter 3", "The `iε` of Chapter 4", "For the free field, Chapter 4 found", "the small friction of Chapter 4"
Problem: bare unlinked "Chapter N" references to this book (listed in proof-known.md; still present).
Fix: link each: [Chapter 3](03-canonical-quantization.md), [Chapter 7](07-dirac-field.md), [Chapter 4](04-propagators.md) (preferably to the exact section: e.g. the Feynman propagator section of Ch 4 for line 287).
Verified: C-work/bare.py scan.

### C-2  [3 cross-ref] [severity: imprecise] [confidence: medium]
File: 06-scattering.md, §6.3.3 "Inelastic Reactions and the 1/v Law" (line ~812)
Text: "The threshold laws of potential scattering (the advanced quantum mechanics book, §6.3.3) show the same two behaviours."
Problem: AQM §6.3.3 ("Low Energy and the Scattering Length") treats elastic potential scattering only: δ_l ∝ k^{2l+1}, σ → 4πa². It has neither the 1/v law of an exothermic (inelastic) channel nor the β-rise of an endothermic channel; `grep "1/v"` finds nothing in that chapter. The callback claims the sister book shows something it does not.
Fix: "Potential scattering has its own threshold laws (the advanced quantum mechanics book, §6.3.3): there the elastic cross section tends to the constant 4πa²." — or drop the sentence.
Verified: read AQM 06-scattering.md §6.3.3 headings and grep for 1/v, inelastic, absorption.

### C-3  [5 citation] [severity: imprecise] [confidence: medium]
File: 06-scattering.md, §6.4.1 (line ~912)
Text: "whereas vector exchange, as by the photon, repels like charges (Peskin and Schroeder 1995, Section 4.7)."
Problem: In P&S, §4.7 ("Feynman Rules for Fermions") ends with the Yukawa potential (scalar exchange, attractive); the Coulomb potential and repulsion of like charges by vector exchange is derived in §4.8 ("Feynman Rules for Quantum Electrodynamics"). The other two P&S section numbers in the chapter (4.5 cross sections and the S-matrix; 10.2 renormalized perturbation theory, φ⁴ one-loop V(p²)) are right as far as I recall.
Fix: "(Peskin and Schroeder 1995, Sections 4.7 and 4.8)".
Verified: from memory of P&S table of contents; not checked against the book.

### C-4  [1 physics] [severity: imprecise] [confidence: medium]
File: 06-scattering.md, Example 6.11 discussion (line ~411)
Text: "The nine other diagrams are disconnected: some external points join directly, with no vertex, and belong to the `1` of `S = 1 + iT`."
Problem: Of the nine, three are two free propagators times a figure-eight vacuum bubble (cancelled by the vacuum denominator, not "the 1"), and six join two external points directly while the other two attach to the vertex through a tadpole loop — a self-energy (mass-shift) correction on one line with a spectator, i.e. part of the disconnected piece of S that renormalizes the propagator, not the identity. Only the vertex-free piece belongs to the "1".
Fix: "The nine other diagrams are disconnected: in six, two external points join directly while the other two pass through a tadpole on the vertex, a correction to one particle's propagation; in three, the external points pair off and the vertex forms a vacuum bubble. None of them is scattering, and none contributes to `M`."
Verified: counted the 10 diagrams of ⟨φ⁴(φ⁴)⟩: 1 connected + C(4,2)=6 (pair joined, tadpole on the other pair) + 3 (pairings × figure eight) = 10.

### C-5  [2 numbers] [severity: typo] [confidence: high]
File: 06-scattering.md, Exercise 6.4 answer (line ~188)
Text: "`16πe^{−8} = 0.016862`, the square of the value 0.129851 in Example 6.4."
Problem: 0.129851² = 0.016861; 0.016862 is the square of the first-order value 0.129854 in the same row (16πe⁻⁸ = 0.0168622). The prediction is first-order, so it should be compared with the first-order column (or say "the square of the numerical 0.129851 to five digits").
Fix: "the square of the first-order value 0.129854 in Example 6.4 (the numerical 0.129851 squares to 0.016861)."
Verified: hand computation.

### C-6  [6 language] [severity: typo] [confidence: medium]
File: 06-scattering.md
- Exercise 6.22 answer: "between the two momenta `s` changes by `1.0 × 10⁻⁴` and `|p_f|` by `−0.7 × 10⁻⁴`, relative" — the two signs refer to opposite directions (the program checks s(0.01)/s(0.001) − 1 = +1e-4 and p_f(0.001)/p_f(0.01) − 1 = −0.7e-4). → "from |p_i| = 0.01 to 0.001, `s` falls by `1.0 × 10⁻⁴` and `|p_f|` by `0.7 × 10⁻⁴`, relative; `σ ∝ |p_f|/s` and the two nearly cancel."
- Exercise 6.18 answer: "The program finds 0.00046 and 0.00014, ratio 3.18" — the rounded values give 3.29; say "ratio 3.18 (from the unrounded errors)" or print more digits.

## Chapter 7

No errors found. Verified by hand: Clifford/γ⁵ algebra and (γ⁵)² sign count; S^{0i}, S^{ij} hermiticity; boost/rotation conventions (ω_{01} = η gives p = m(cosh η, sinh η), ω_{12} = θ is a positive rotation about z); spinor components of Examples 7.12–7.13 (incl. v = iγ²u* entry by entry); P_R fraction (E + h|p|)/2E; spin sums and Example 7.16 numbers (p·q = 3.844752, 17.939006, 6.899006); four-gamma trace derivation and the 40-of-256 count; Tr γ⁰γ¹γ²γ³γ⁵ = −4i with ε^{0123} = +1 (Intro convention); C = iγ²γ⁰, C^T = −C, C² = −1; parity relations and Example 7.22 bilinears; Exercise 7.17 helicity; Exercise 7.19 anticommutator; six-mode levels and Exercise 7.21 E₀ = −4.8108807; Pauli–Jordan timelike value ≈ 0.0339i; [AB, CD] identity. "No faithful finite-dimensional unitary representation" uses the corrected course-errors wording. Sister-book refs (AQM §12.2.1, §12.2.3, §12.4; QM §8.4.3) checked against those books' headings. Citations (Dirac 1928, Jordan–Wigner 1928, Pauli 1940, Rauch et al. 1975, Werner et al. 1975, Streater–Wightman 1964) correct.

## Chapter 8

### C-7  [1 math notation] [severity: imprecise] [confidence: medium]
File: 08-photons.md, §8.1.3 "The Covariant Derivative" (line ~228)
Text: "Carry a phase around a small parallelogram spanned by `dx^μ` and `dx^ν`: by Stokes's theorem it returns multiplied by `exp(−ieF_{μν}dx^μdx^ν)`"
Problem: with the summation convention `F_{μν}dx^μdx^ν` is identically zero (antisymmetric F against a symmetric product). The two sides of the parallelogram need different names.
Fix: "spanned by two small displacements `a^μ` and `b^ν`: by Stokes's theorem it returns multiplied by `exp(−ieF_{μν}a^μb^ν)`".
Verified: ∮A_μdx^μ around the parallelogram a, b equals (∂_μA_ν − ∂_νA_μ)a^μb^ν = F_{μν}a^μb^ν; the sign then matches transport with D = ∂ + ieA.

(Other checks, all fine: F_{0i} = E^i, F_{12} = −B^z; Example 8.1 invariants (E² = 1.69, B² = 0.75, −4E·B = 2.92 with ε^{0123} = +1); Exercise 8.2 Bianchi components; Exercise 8.8 scalar-QED current and seagull term; helicity (k̂·S)v = ik̂ × v and e^{−iφ} phase; ε₂ = k̂ × ε₁ numbers; Exercise 8.11 ε_L; −¼F² − ½(∂·A)² identity; propagator inverse coefficient; Example 8.22 D_00, D_11; Example 8.21 shift −2c Re M⁰ − c²; 1D Casimir series incl. the −t⁴/6048 term; Weyl surface terms ∓Ω²/(8π); f(n) closed form and Euler–Maclaurin derivatives f‴(0) = −π²/a³, f⁽⁵⁾(0) = −6π⁴δ²/a⁵, B₆ term π⁴δ²/(5040a⁵); Exercise 8.23 dim-reg integral −κ³/(6π); a = 2 check 1.51e-6; SI pressures, PFA formula and ring-area substitution; Exercises 8.12, 8.27–8.29. The "no surface term" explanation uses the corrected course-errors wording. Sister-book refs QM §1.1.1, §1.2.2, §5.1.3; AQM §4.4.2, §5.3.1, §5.4.2; computational-physics §1.3.2 all exist with matching topics. Citations (Gupta 1950, Bleuler 1950, Casimir 1948, Lamoreaux 1997, Bressi et al. 2002) correct.)

Cross-chapter note (resolved under Chapter 1 below): 08 line ~304 says `radial_fourier_3d` is "from [§1.4.2]", 06 line ~914 says "the Gauss–Legendre routine of [§1.3.2]".

## Chapter 9

### C-8  [3 cross-ref] [severity: imprecise] [confidence: medium]
File: 09-qed-tree-level.md, §9.1.1 "The Gauge Principle" (line ~26)
Text: "By Noether's theorem ([§2.3.3](02-classical-fields.md#233-the-u1-charge-of-the-complex-field)) this global symmetry gives the conserved current `j^μ = ψ̄γ^μψ`"
Problem: §2.3.3 is the U(1) charge of the complex *scalar*; the Dirac current ψ̄γ^μψ is derived in §7.2.1 ("The Conserved Current"), which also fixes its sign by taking ψ → e^{−iα}ψ. With the transformation written here, ψ → e^{+iλ}ψ, the Noether recipe (∂ℒ/∂(∂_μψ))δψ/λ gives −ψ̄γ^μψ; the overall sign is a convention, but the reader following the link finds a different field and no Dirac current.
Fix: "By Noether's theorem ([§7.2.1](07-dirac-field.md#721-the-lagrangian-and-the-hamiltonian); the general recipe is [§2.3.1](02-classical-fields.md#231-symmetries-and-conserved-currents)) this global symmetry gives the conserved current `j^μ = ψ̄γ^μψ` (up to an overall sign, which is conventional)".
Verified: read 07 §7.2.1 and the 02 section headings.

### C-9  [1 math] [severity: imprecise] [confidence: medium]
File: 09-qed-tree-level.md, §9.1.1 (line ~42)
Text: "each closed loop adds two vertices and a `1/(16π²)`, so diagrams without loops (**tree diagrams**) are accurate to about `α/π ≈ 0.2%` times logarithms."
Problem: two vertices and 1/(16π²) give e²/(16π²) = α/(4π) ≈ 0.06 %, not α/π. The quoted α/π is the customary size of QED corrections (e.g. the Schwinger term α/2π, the 3α/4π of §9.4.1), but it does not follow from the stated counting.
Fix: "each closed loop adds two vertices and a `1/(16π²)`, a factor `e²/(16π²) = α/4π` times numbers of order one and logarithms, so tree diagrams are accurate to a few tenths of a percent (the customary measure is `α/π ≈ 0.2%`)."
Verified: e² = 4πα ⇒ e²/(16π²) = α/(4π) = 5.8e-4.

### C-10  [3 cross-ref] [severity: imprecise] [confidence: low]
File: 09-qed-tree-level.md, §9.3.3 (line ~766)
Text: "a linear rise in velocity, the signature of an S-wave (the threshold laws of the advanced quantum mechanics book, §6.3.3)"
Problem: same issue as C-2. AQM §6.3.3 gives the elastic phase-shift law δ_l ∝ k^{2l+1}; it does not discuss production cross sections rising like β^{2l+1}. The analogy is defensible, the attribution is loose.
Fix: "(the production analogue of the threshold law δ_l ∝ k^{2l+1} of the advanced quantum mechanics book, §6.3.3)".
Verified: read AQM §6.3.3.

(Other checks, all fine: σ·s = 86.85 nb GeV²; Exercises 9.2, 9.3; Wick assignment of u, v̄, ū, v to the four fields; iM = (−ie)²(−i)… = ie²…; Exercise 9.5 sign (7 exchanges); the tensor contraction 32[…] expanded term by term; massless limit; the "massive t, u into massless formula" discussion (r(1 + cos²θ) short of 1 + cos²θ, 2r short of exact) matches the corrected course-errors statement; Exercise 9.13 algebra; γ⁵ = γ⁵Σ relation and chirality/helicity of v; departure √(2(1 − |p|/E)); d¹ entries; threshold σ, Examples 9.21–9.22 numbers; Sommerfeld X = πα/β (v_rel = 2β); Z couplings, ρ(s) via G_F, first-order A_FB, s ≪ M_Z² limit and the 10.58 GeV value −0.00765; Exercise 9.26 integrals. e carries the electron's sign (e = −|e|) as the proof-known list requires; ε^{0123} = +1 and Tr γ⁰γ¹γ²γ³γ⁵ = −4i as in the Intro. QM §9.1.3 and AQM §12.2.1 refs exist.)

## Chapter 10

### C-11  [1 physics] [severity: error] [confidence: high]
File: 10-compton-mott-bhabha.md, §10.4.2 "Crossing Symmetry" (line ~755)
Text: "Take `e⁻(p₁)e⁺(p₂) → μ⁻(p₃)μ⁺(p₄)` and move the positron to the final state as an electron of momentum `p₃′ = −p₂`, and the `μ⁻` to the initial state with momentum `p₂′ = −p₃`. The new reaction is `e⁻μ⁻ → e⁻μ⁻`"
Problem: crossing an outgoing μ⁻ into the initial state turns it into an incoming μ⁺. The reaction obtained by the stated moves is e⁻μ⁺ → e⁻μ⁺ (outgoing μ⁺(p₄) stays). The stated invariant map (s → t′, t → s′, u → u′) is correct for that reaction. Only because tree-level |M|² is the same for e⁻μ⁺ and e⁻μ⁻ (2e⁴(s² + u²)/t², symmetric in s ↔ u) does the final formula still hold. To get e⁻μ⁻ → e⁻μ⁻ one must move the μ⁺(p₄) instead (as Peskin & Schroeder §5.4 do), which maps s → t′, u → s′, t → u′, and (t² + u²)/s² → (u′² + s′²)/t′², the same result.
Fix: "…and the `μ⁺` to the initial state as a `μ⁻` of momentum `p₂′ = −p₄`, keeping the outgoing `μ⁻(p₃)`. The new reaction is `e⁻μ⁻ → e⁻μ⁻`; the old `s = (p₁ + p₂)²` becomes `(p₁ − p₃′)² = t′`, the old `u = (p₁ − p₄)²` becomes `(p₁ + p₂′)² = s′`, and the old `t` becomes `u′`. So `2e⁴(t² + u²)/s²` becomes `¼Σ|M(e⁻μ⁻ → e⁻μ⁻)|² = 2e⁴(s² + u²)/t²`." Then also change the next paragraph's "and `e⁻μ⁻ → e⁻μ⁻` where `t > 0` and `s < 0`" to "where `u > 0` and `s < 0`". Alternatively keep the moves and write `e⁻μ⁺ → e⁻μ⁺`, adding that at tree level its `|M|²` equals that of `e⁻μ⁻ → e⁻μ⁻`.
Verified: charge-conjugation rule of crossing; recomputed both maps of the Mandelstam variables by hand.

### C-12  [1 math] [severity: typo] [confidence: high]
File: 10-compton-mott-bhabha.md, Exercise 10.19 answer (line ~720)
Text: "In `¼Σ|M|²` the cross term is `¼e⁴ · 2 · (−η)(−8u²)/(st) = 4e⁴u²/(st)` for `η = −1`"
Problem: with `η = −1`, `(−η)(−8u²) = −8u²`, and the left side evaluates to `−4e⁴u²/(st)`, not `+4e⁴u²/(st)`. The cross term of `|e²(A/t + ηB/s)|²` is `2η Re(AB*)/(st)`, so the factor is `η`, not `−η`. The final `4e⁴u²/(st)` (and the formula of §10.4.2) is right.
Fix: "`¼e⁴ · 2 · η(−8u²)/(st) = 4e⁴u²/(st)` for `η = −1`".
Verified: redid the trace (ΣAB* = −32(p₁·p₄)(p₂·p₃) = −8u²) and the cross term; agrees with the bracket 2u²/(st) of §10.4.2 and Example 10.21's −9.

### C-13  [4 consistency] [severity: imprecise] [confidence: high]
File: 10-compton-mott-bhabha.md, §10.4.1 "Where the Minus Sign Comes From" (line ~671) and Example 10.20
Text: "The field `ψ` contains `b` (destroy an electron) and `d†` (create a positron), and `ψ̄` contains `b†` and `d`."
Problem: Chapters 7 and 9 name the electron and positron operators `a` and `b` (`ψ ⊃ a u e^{−ip·x} + b† v e^{ip·x}`, §7.4.1, §9.1.2). Here `b` suddenly means the *electron* annihilator, the letter Chapter 7 used for the positron. A reader following the callbacks will misread every string (`b₃†b₁`, `d₂d₄†`).
Fix: rename to the book's letters: `a` (destroy an electron), `b†` (create a positron); strings `a₃†a₁`, `b₂b₄† = −b₄†b₂`, `a₃†b₄†`, `b₂a₁`; Example 10.20's printed labels would need the same change in ch10.py (or say explicitly "in this section we write b, d for Chapter 7's a, b").
Verified: 07 §7.4.1 eq. for ψ(x), 09 §9.1.2 line ~124.

### C-14  [4 consistency] [severity: imprecise] [confidence: medium]
File: 10-compton-mott-bhabha.md, line ~9 and §10.3.1 (lines ~481, ~485)
Text: "As in §9.1.1, `e` is the electron's charge, of either sign by convention"; "Treat the nucleus of charge `Ze` … `A⁰(x) = Ze/(4π|x|)`"
Problem: §9.1.1 fixes `e = −|e|` (and proof-known asks Ch 10 to follow it). "of either sign by convention" contradicts that, and with `e = −|e|` a nucleus "of charge `Ze`" is negatively charged. Harmless for |M|², but the statements disagree with the book's stated convention.
Fix: line 9: "As in §9.1.1, `e = −|e|` is the electron's charge; only `e²` appears at tree level". §10.3.1: "the nucleus of charge `Z|e| = −Ze`", `A⁰(x) = −Ze/(4π|x|)` (or keep `+` and say the overall sign drops out of `|M|²`, as line 485 already notes).
Verified: read 09 §9.1.1 line ~42.

### C-15  [1 physics] [severity: imprecise] [confidence: medium]
File: 10-compton-mott-bhabha.md, §10.2.1 (line ~199)
Text: "The uncertainty principle permits either loan for a time of order `1/|q² − m²|`"
Problem: `1/|q² − m²|` has dimension energy⁻², not time. The energy borrowed by an intermediate electron of momentum `q` is `ΔE ≈ |q² − m²|/(2E_q)`, so the time is of order `2E_q/|q² − m²|` (in the rest frame of Example 10.6, `|q² − m²|/(2E)` with `E ≈ m`).
Fix: "for a time of order `1/ΔE`, with `ΔE ≈ |q² − m²|/(2E)` the energy borrowed".
Verified: dimensional analysis; ΔE = E_q − √(q² …) expansion.

### C-16  [3 cross-ref] [severity: imprecise] [confidence: high]
File: 10-compton-mott-bhabha.md, lines 7, 285, 523, 673, 675
Text: "completeness relations of Chapter 7", "`Σ_s u ū = p̸ + m` (Chapter 7)", "chosen in Chapter 3", "The scalar operators of Chapter 3", "`qft.jordan_wigner_annihilators(4)` from Chapter 7"
Problem: bare unlinked chapter references (proof-known item; still present).
Fix: link: [Chapter 7](07-dirac-field.md#723-spin-sums-and-completeness) (lines 7, 285), [Chapter 3](03-canonical-quantization.md#331-the-vacuum-and-one-particle-states) (line 523), [Chapter 3](03-canonical-quantization.md) (673), [Chapter 7](07-dirac-field.md#741-mode-expansion-and-the-sign-problem) (675).
Verified: C-work/bare.py scan.

(Other checks, all fine: Compton kinematics and Examples 10.1–10.3, Exercises 10.1–10.2; three electron lengths; Larmor/Thomson derivation in HL units and σ_T; Exercise 10.5 (Z⁴/A² ≈ 1000 for gold, ~2.6 × 10⁵ electrons/nucleus); M for Compton matches P&S (5.74); both Ward-identity derivations incl. Exercise 10.7; KN numerator reduction to −sin²θ; lab phase-space Jacobian mω/(ω′E′) and dσ/dΩ; KN total formula, small-k series 1 − 2k + 26k²/5 − 133k³/10, high-energy (πr_e²/k)(ln 2k + ½); water numbers; Mott spin sum and helicity split; Rutherford/NR ratio (2E/(E + m))²; Exercise 10.14 recoil; Exercise 10.15 |q| = 7.17 fm⁻¹; Bhabha terms 50, 1.25, −9 and 5, −1, ½; small-angle 16α²/(sθ⁴) and luminometer integral 89.13 nb; Exercises 10.22–10.23. computational-physics §1.2.2 (1 − cos x cancellation) and P&S §5.5 refs correct. Citations (Compton 1923, Klein–Nishina 1929, Mott 1929, Bhabha 1936) correct.)

## Chapter 11

No errors found. Verified by hand or by a quick computation: loop/vertex counting of all eight diagrams of Example 11.1 and D = 4 − 3N_e/2 − N_γ; Exercise 11.1 (D = (d − 4)V + d − (d − 2)N/2) and 11.2; γ^μ(k̸ + m)γ_μ; Furry trace identity (C γ^μ C⁻¹ = −γ^{μT} is equivalent to Chapter 7's C γ^{μT} C⁻¹ = −γ^μ since C⁻¹ = −C); Wick rotation sign i(−1)ⁿ and Example 11.5 closed form; cutoff bubble, its 1/x expansion (Exercise 11.6 gap 1.257e-4); d-dimensional bubble via the Beta function; Γ(−1 + ε/2) tadpole; cutoff slope (1 − 2m²/Λ²); −γ_E + ln 4π = 1.9538085; J(Λ) closed form and the cancellation (d/2 − 1) + (1 − d/2) = 0; transverse chain sum; Π₂(0); Landau pole 10^277.2 GeV and Exercise 11.10 (10^72.5 GeV); Feynman-parameter shift Δ; Π̂ large- and small-Q limits incl. −5/18 and 1/140; Uehling contact term (4α/15m²), 2/5 integral, 2S contact shift −27.129 MHz (recomputed: 4α⁵m c²/(15π·8h) = 27.1288 MHz) and the (25π/64)α correction; lepton running numbers (134.470, 132.199 LL; 2.39, 1.26, 0.66); R_ℓ = β(3 − β²)/2 identity; Δα_had = 0.0279; Exercise 11.14 (0.0275, 0.0410); F₂(0) = α/2π and the ξ substitution, closed form at Q = m (0.8608); C₂ = −0.328479; heavy-VP 1/45 limit; Exercise 11.15 (1.08276 + 0.01193); IR virtual/real logs and sum 0.7886; Sudakov table; beam radiator angular integral (8π[ln(s/m²) − 1]) and 0.1077 at the Z; Exercises 11.17–11.18 (0.202, 0.149, 0.668), which use the corrected course-errors statement. Sister-book refs AQM §9.4.2 (Bethe formula with 19/30 = 5/6 − 1/5), §12.3.1, §12.4.3 (Schwinger, C₂) checked. Citations correct (Uehling 1935, 't Hooft–Veltman 1972, Gell-Mann–Low 1954, Bloch–Nordsieck 1937, YFS 1961, Laporta 2017, Schwinger 1948).

## Chapter 12

### C-17  [1 physics] [severity: imprecise] [confidence: medium]
File: 12-symmetry-breaking.md, §12.4.3 "The Top Quark's Shadow" (line ~888)
Text: "In `m_W² = πα/(√2G_F sin²θ_W (1 − Δr))` it enters as `Δr ⊃ −(cos²θ_W/sin²θ_W)Δρ`, raising `m_W`."
Problem: read with the `sin²θ_W = 0.2311` of the preceding pages held fixed, a negative Δr (1 − Δr = 1.031) *lowers* m_W (to 78.75 GeV). The quoted 80.47 GeV (and "raising") is right only because here `sin²θ_W` is the on-shell `1 − m_W²/M_Z²`, so the relation is the quadratic `m_W²(1 − m_W²/M_Z²) = πα/(√2G_F(1 − Δr))` solved for m_W; the smaller right-hand side then gives the larger root. The text never says which sin²θ_W is meant, and the previous topic just distinguished the two.
Fix: "In the on-shell form `m_W²(1 − m_W²/M_Z²) = πα/(√2G_F(1 − Δr))`, with `sin²θ_W = 1 − m_W²/M_Z²`, it enters as `Δr ⊃ −(cos²θ_W/sin²θ_W)Δρ`; a negative `Δr` lowers the right-hand side and so raises `m_W` (the physical root has `m_W² > M_Z²/2`)."
Verified: solved the quadratic with A = πα(M_Z)/(√2G_F) = 1477.5 GeV²: Δr = 0 gives 79.96 GeV, Δr = −0.03106 gives 80.47 GeV (matches Example 12.26); the fixed-angle reading gives 78.75 GeV.

### C-18  [3 cross-ref] [severity: imprecise] [confidence: high]
File: 12-symmetry-breaking.md, lines 98, 456, 597, 702
Text: "Section 12.1.3 meets the tension 15.08 again", "the O(2) hat of Section 12.1", "The proof of Section 12.2.1 assumed", "with the inputs of Section 12.4.3"
Problem: bare "Section N.k" references to this book (the book's rule requires links).
Fix: [§12.1.3](#1213-infinite-volume-and-the-choice-of-vacuum), [§12.1](#121-hidden-symmetry), [§12.2.1](#1221-the-theorem-at-tree-level), [§12.4.3](#1243-numbers-from-three-inputs).
Verified: grep for "Section [0-9]".

### C-19  [proof-known item] [severity: imprecise] [confidence: high]
File: 12-symmetry-breaking.md, Example 12.6 (lines ~191–193)
Text: rows "1e-05 2.69e-06 +1.41e-06" and "1e-06 2.33e-04 +7.32e-06"
Problem: proof-known item still unfixed: these rows (and arguably the 1e-04 row, 3.57e-09 / 5.80e-10) are rounding noise whose digits are platform-dependent; the quoted-output check passes here only because this machine reproduces them.
Fix: print a bound for the rounding-dominated rows (e.g. "< 1e-5", "< 1e-3"), as proof-known asks.
Verified: re-ran ch12.py; same digits on this machine.

(Other checks, all fine: v, V(v), 2v sin 0.35; kink tension (2√2/3)μ³/λ and profile; Exercise 12.2 algebra; expansion about the vacuum; Example 12.4 numbers; the Example 12.6 truncation shift 2λh² (4-point formula = second difference with step 2h); Exercise 12.4–12.6 numbers (ΔE(20) = 1.039e-7); instanton formula matches AQM §7.4.3; Goldstone derivation; Example 12.9 axis = φ₀/|φ₀|; twist energy and winding ratios 3.994, 8.963; tilted hat (v = 2.840845, ε/v, 3λv² − μ²), Exercise 12.10; doublet generator images and Q; Abelian Higgs |Dφ|², m_A = ev, M² = Φ₀†{X_a, X_b}Φ₀; unitary-gauge couplings; London equation and penetration depths; κ = m_h/(√2 m_A) = √λ/e with ξ = √2/m_h (corrected course-errors version); ε_L and ε_L − k/m; R_ξ cross-term cancellation and partial fractions; electroweak mass matrix, mixing, e = g sinθ_W, Z coupling (g/cosθ_W)(T₃ − s²Q); W± sign; ρ formula (doublet 1, triplet ½, septet 1) and the triplet m_W = gu = 32.47; v = 246.22, sin²2θ_W = 0.71077, m_W(α(M_Z)) = 79.96, m_W(α(0)) = 80.94; muon lifetime incl. 1 − 8x and 1 + (α/2π)(25/4 − π²); Δρ = 0.00934; Exercise 12.23 λ = 0.1293. Sister-book refs AQM §5.4.2, §7.4.3, §8.3.3, QM §8.1.2, §9.1.3, computational-physics §1.4.1, §10.3.2, Ch. 4 checked. Citations correct.)

## Introduction (00-introduction.md)

### C-20  [2 numbers] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, roadmap paragraph on Chapter 7 (line ~369)
Text: "the trace theorems, checked over all 596 index combinations"
Problem: no chapter checks 596 combinations, and the number appears nowhere else (THEORY, DOCUMENTATION, programs). Chapter 7 checks 1092 odd traces (Example 7.17), 16 + 256 two- and four-gamma traces (7.18) and 256 γ⁵ traces (7.20); Chapter 9's Example 9.11 checks 16 + 64 + 256 + 256 = 592 (ch09.py lines ~295–332). 596 looks like 592 + 4.
Fix: "checked over every index combination" (or "checked over 592 index combinations in Chapter 9 and over 1600 in Chapter 7").
Verified: grep "596" over the course; read the loops in ch09.py and the counts printed by ch07.py.

### C-21  [3 cross-ref] [severity: typo] [confidence: medium]
File: 00-introduction.md, lines ~115, ~145, ~179–189, ~239–254, ~458–482
Text: "built with the rules of Chapters 5 and 9", "Chapters 3, 4 and 7 answer each", "tensor (2); … (3); … (12)", "(Chapters 1–4)", "Chapters 5 and 6", "Chapters 7 and 8", "Chapters 1–6", "Chapters 1–9", "Chapters 10–12"
Problem: proof-known says every "Chapter N" of the Introduction should be linked; singular ones now are, but plural/range mentions and the bare numbers in parentheses are not. Whether plural lists need links is a style decision; flagging so the coordinator can decide. At least "Chapters 5 and 9" and "Chapters 3, 4 and 7" read as references that a PDF reader would want as page references.
Fix: e.g. "built with the rules of [Chapter 5](05-feynman-diagrams.md) and [Chapter 9](09-qed-tree-level.md)"; leave ranges such as "Chapters 1–4" as they are if the book's rule allows.
Verified: C-work/bare.py scan.

### C-22  [4 consistency] [severity: typo] [confidence: medium]
File: 00-introduction.md, "Overloaded letters" (line ~835)
Text: "`β` is a velocity `v/c`, the threshold factor `√(1 − 4m²/s)` or the radiator of soft photons in Chapter 11."
Problem: Chapter 11 also uses `β = √(1 + 4m²/Q²)` (§11.3.2, §11.4.1, vacuum polarization and F₂ closed forms), which is not a velocity and not `√(1 − 4m²/s)` (it is that expression continued to spacelike `s = −Q²`). The list claims completeness ("always saying which is meant").
Fix: add ", or its spacelike continuation `√(1 + 4m²/Q²)` in [§11.3.2](11-running-alpha.md#1132-the-vacuum-polarization-function)".
Verified: read 11 §11.3.2 line ~522 and §11.4.1 line ~750.

(Other checks, all fine: 99 MeV / 193 m_e (minimum Δp, corrected course-errors form); 35/37 and 18.92° (cos θ = (γ₁ + γ₂)/(1 + γ₁γ₂)); 52 THEORY exercises (5,4,4,5,4,4,4,4,5,5,4,4); 1728 = 12³; φ⁴ zero-dimensional coefficients through −385/3072; 9!! = 945; −0.02583 eV vs k_BT; D(1, 2) = 2.9298e-3 and iJ₁(√3)/(4π√3) = 0.026621i; K₁ asymptotic ratio 1.0364185 at x = 10; theory scorecard 239/239 (re-ran theory_examples.py); Python 3.11 / NumPy 2.4 / SciPy 1.17 match the venv; CHECK_CLOSE tolerance description matches book_check.py; conventions (γ⁵, ε^{0123} = +1, Tr … γ⁵ = −4iε, ūu = 2m, D = ∂ + ieA with e < 0, vertex −ieγ^μ) are used consistently in Chapters 7–12 — Chapter 12's electroweak `∂ − ig…` is flagged in the text itself. Intro's "error falls for 15 orders to 2.18 × 10⁻⁸" — see Chapter 5 below.)

## Chapter 1

### C-23  [3 cross-ref] [severity: error] [confidence: high]
File: 06-scattering.md, Example 6.25 (line ~914)
Text: "with the module's `radial_fourier_3d`, the Gauss–Legendre routine of [§1.3.2](01-why-fields.md#132-causality-in-quantum-theory)"
Problem: `radial_fourier_3d` and its Gauss–Legendre panels are introduced in §1.4.2 ("A Particle Outside Its Light Cone", topic "The Amplitude as a Momentum Integral", Example 1.20). §1.3.2 is "Causality in Quantum Theory" (no-signalling, Lieb–Robinson) and never mentions the routine. Chapter 8 (line ~304) links the right section.
Fix: `[§1.4.2](01-why-fields.md#142-a-particle-outside-its-light-cone)`.
Verified: read 01 §1.3.2 and §1.4.2.

### C-24  [3 analogy] [severity: imprecise] [confidence: medium]
File: 01-why-fields.md, §1.1.2 "The Reduced Compton Wavelength" (line ~99)
Text: "Exchanging a particle of mass `M` gives the Yukawa potential `−g²e^{−Mr}/(4πr)` … Picture two skaters on a frozen lake throwing a ball back and forth. They push each other apart at any distance they can throw across"
Problem: the analogy is offered for the potential just written, which is attractive (and §6.4.1 stresses that scalar exchange between like particles always attracts), while the skaters repel. The picture explains the range, not the sign; a reader takes away the wrong sign.
Fix: add "The picture explains the range, not the sign: this Yukawa potential attracts, which no game of catch can mimic ([§6.4.1](06-scattering.md#641-mandelstam-invariants) derives the sign)."
Verified: §6.4.1 line ~912 and the sign of −g²e^{−Mr}/(4πr).

### C-25  [6 language] [severity: typo] [confidence: high]
File: 01-why-fields.md
- line ~538: "with only exponentially small tails ahead of a front (Lieb and Robinson (1972))" → "(Lieb and Robinson 1972)".
- Exercise 1.20 answer (line ~760): "which vanishes at `t = 0` for `r > 0`. Its slope there at `r = 2` is `K₂(2)/(8π²) = 3.2139 × 10⁻³`" — "its" grammatically refers to ∂_tD, whose slope is K₂(2)/(16π²); K₂(2)/(8π²) is the slope of U/i = 2∂_tD. → "The slope of `U/i` there at `r = 2` is `K₂(2)/(8π²) = …`".
- line 9: "as in the advanced quantum mechanics book, Chapter 12" — fine (sister book, plain).

(Other checks, all fine: conversion constants; Bohr radius 268.17 MeV⁻¹, 2/α² ≈ 37,600; Exercise 1.2 (M_Pl, 6 × 10⁻³⁹); Compton wavelengths and ratios (459×, ¼); Thomson and μμ numbers, ratio m_e²/(2s); Exercises 1.3–1.5; Galilean defect matrix; Exercise 1.7 Cauchy–Schwarz; active/passive boost statement (matches the corrected course-errors note); (3¹⁰ − 1)/(3¹⁰ + 1); Exercise 1.9 (γ = 7247.36, η = 9.5815, 9.52e-9); B_yB_x product and four-velocities by hand; Thomas–Wigner formula and the small-angle limit; Example 1.14/1.15 numbers; Exercise 1.14 algebra; Exercise 1.16 Pauli algebra; KG density E/m; the √(p² + m²) kernel −m²K₂(mr)/(2π²r²) from ∂_ε of the regulated D; Exercise 1.19 minimum −0.25; radial reduction (1/2π²r)∫p sin(pr)f; ∂_tD and U closed forms via (K₁(z)/z)′ = −K₂(z)/z; K₂ asymptotic terms 15/(8z), 105/(128z²); U(1, 10) = 1.1614e-8 i; Exercise 1.21 Lagrange weights; Example 1.23 numbers; (t − iε)² − (−t − iε)² = −4itε; inside-cone commutator 0.02383i = iJ₁(σ)/(4πσ); lattice dispersion expansion and 2.083e-5; Exercise 1.25. Sister-book refs AQM §6.2.2, §9.1.1, §9.1.3 (Thomas half), §12.1, §12.1.2, §12.4.1; QM §5.1.2, §12.3.3, §12.4.3; computational-physics §4.3.1, §5.3.2 (Gauss–Legendre vs rectangle) exist and match. Citations correct (Newton–Wigner 1949, Hegerfeldt 1974, Wigner 1939, Thomas 1926, Yukawa 1935, Lieb–Robinson 1972).)

## Chapter 2

### C-26  [3 cross-ref] [severity: imprecise] [confidence: high]
File: 02-classical-fields.md, lines 36, 253, 273, 298, 317, 379, 400, 661, 1003, 1057, 1456
Text: "Chapter 3 quantizes exactly the oscillators…", "momentum that Chapter 3 will turn into an operator", "as Chapter 4 proves for the quantum field", "is the starting point of Chapter 12", "the symmetry breaking of Chapter 12", "and Chapter 3 quantizes it oscillator by oscillator", "like the zero-point energy … of Chapter 3", "in Chapter 3 it will tell particles from antiparticles", "Chapter 3 quantizes the complex field and finds two kinds of quanta", "For the Dirac field of Chapter 7"
Problem: eleven bare "Chapter N" references to this book; not in proof-known.md.
Fix: link each, e.g. [Chapter 3](03-canonical-quantization.md), [Chapter 4](04-propagators.md#421-a-c-number-commutator) (line 273), [Chapter 12](12-symmetry-breaking.md), [Chapter 7](07-dirac-field.md); line 661 best to [§3.4.1](03-canonical-quantization.md#341-the-infinite-zero-point-energy-and-normal-ordering).
Verified: C-work/bare.py scan.

(No physics errors found. Checked: Example 2.1 boost numbers; Example 2.2 integration-by-parts identity; Exercise 2.3 ([λ] = 4 − d); phase/group velocities; ℋ and Example 2.4 (½A²ω²L), Exercise 2.4 standing wave; lattice Lagrangian and stiffness-1/a argument; N = 4 ring eigenvalues 1, 9, 9, 17; (sin x/x)² series through (ka)⁶/20160; Exercise 2.8 endpoints 1.047801, 2.214071; Example 2.7 entries; a² error law and Exercise 2.9; zone-edge numbers, pion cutoff 4384.7 MeV; Exercise 2.10 (0.780492 vs 0.883384); Noether current for φ → e^{−iα}φ gives i(φ*∂φ − φ∂φ*) — the book uses the corrected sign relative to THEORY (course-errors); T^{μν}, T^{0i} = −π∂_iφ, Example 2.12 P = ½A²ωkL; trace formula; Exercise 2.15 bound; Q = 2ω∫|f|², Poisson aliasing e^{−π²/a²}; Example 2.15 2√π(√5 − √2) = 2.91340; lattice packet energy with ⟨cos ka⟩ = cos(k₀a)e^{−a²/4}; discrete-Noether argument for kick and drift; leapfrog θ, shadow energy v² + ω²(1 − ω²dt²/4)x², θ/dt = 2.233275; CFL growth factor 1.25056; Exercises 2.18–2.20; Maxwell canonical tensor, gauge A⁰ → −0.3x, T_c^{00} = ½(E² + B²) + E·∇A⁰ derivation; Belinfante algebra and tracelessness; ∂_μM^{μνρ} = T^{νρ} − T^{ρν}; Exercise 2.23 (p = u/3). Sister-book refs AQM §12.1.1, §12.1.2; computational-physics §1.3.2, §3.4.1, §3.4.2, §4.2.1, §4.3.1 exist and match. Citations correct (Noether 1918, Belinfante 1940, Goldstein–Poole–Safko 2002, Hairer–Lubich–Wanner 2006).)

## Chapter 3

### C-27  [1 math] [severity: imprecise] [confidence: high]
File: 03-canonical-quantization.md, Example 3.3 (line ~151)
Text: "The program also computes the probability that the site vacuum is found in the true ground state, `|⟨000|0⟩|²`, and compares it with the overlap of two Gaussians. … for normalized Gaussians `exp(−½φᵀAφ)` and `exp(−½φᵀBφ)` the overlap is `(det A det B)^{1/4}/det((A + B)/2)^{1/2}`"
Problem: the formula given is the overlap *amplitude* ⟨000|0⟩ (= 0.97272 here), but the printed "Gaussian overlap formula 0.946192" and ch03.py (line ~85: `sqrt(det A det B)/det((A+B)/2)`) use its square, the probability. As written, a reader who evaluates the stated formula gets 0.9727, not the printed 0.9462.
Fix: "the overlap amplitude is `(det A det B)^{1/4}/det((A + B)/2)^{1/2}`, so the probability is `(det A det B)^{1/2}/det((A + B)/2)`".
Verified: det √K = 2, det B = 2^{3/2}, det((√K + B)/2) = 2.51366 → amplitude 0.97272, square 0.94618; read ch03.py lines 75–90.

### C-28  [3 cross-ref] [severity: imprecise] [confidence: high]
File: 03-canonical-quantization.md, lines 9, 13, 165, 227, 233, 249, 287 (×2), 396, 411, 518, 526, 575, 587, 648, 689 (×2), 695, 721, 855, 869
Text: "Chapter 4 uses the mode expansion …; Chapter 5 adds interactions", "Sub chapter 3.2", "The decoupling argument of §3.1.1", "(Chapter 5)", "The chain of Sub chapter 3.1", "of §3.1.1", "(§3.2.2)", "from §3.1.1", "the subject of Sub chapter 3.4", "the Casimir energy of Sub chapter 3.4", "the propagator of Chapter 4", "(after normal ordering, §3.4.1)", "the Casimir effect of Sub chapter 3.4", "fermions (Chapter 7)", "The negative-charge solutions of Chapter 2", "Chapter 4 computes …; Chapter 7 quantizes …", "The Hamiltonian of §3.2.2", "it returns in §3.4.3", "Chapter 8 turns it into …", "The chain of Sub chapter 3.1 is a third regulator"
Problem: bare unlinked references to this book (proof-known lists Chapters 4 and 7 for this file; the bare §-references and "Sub chapter 3.x" ones are additional). The "§3.2.1" in line ~703 ("from §3.2.1") is another.
Fix: link each, e.g. [§3.1.1](#311-one-oscillator-then-many), [§3.2.2](#322-hamiltonian-momentum-and-time-evolution), [§3.4.1](#341-the-infinite-zero-point-energy-and-normal-ordering), [§3.4.3](#343-a-lattice-regulator-and-regulator-independence), [Sub chapter 3.4](#34-the-vacuum-energy-and-the-casimir-effect), [Chapter 4](04-propagators.md), [Chapter 7](07-dirac-field.md#741-mode-expansion-and-the-sign-problem), [Chapter 8](08-photons.md#841-zero-point-energy-between-plates) (its Exercise 8.23 does the ζ(−3) sum).
Verified: C-work/bare.py scan plus grep for "Sub chapter".

### C-29  [6 language] [severity: typo] [confidence: medium]
File: 03-canonical-quantization.md, Further reading (lines ~967–971)
Text: `H. B. G. Casimir, "On the attraction between two perfectly conducting plates", *Proc. K. Ned. Akad. Wet.* 51, 793–795, 1948.`
Problem: this file (alone with the Ch 8 list using italics for the title) puts article titles in quotes and the journal in italics; BOOKS.md asks for the "Initials Surname, *Title*, Publisher, Year." form used by every other chapter, including Chapter 8 for the very same three papers. The PDF bibliography merges lists, so the same reference will appear in two formats (or twice).
Fix: copy Chapter 8's entries: `H. B. G. Casimir, *On the attraction between two perfectly conducting plates*, Proc. K. Ned. Akad. Wet. 51, 793–795, 1948.` etc. (also for Lamoreaux, Bressi et al., Pauli).
Verified: compared with 08-photons.md and 07-dirac-field.md Further reading.

(Other checks, all fine: [a, a†] algebra; Example 3.2 eigenvectors; Exercise 3.3 (ω = 1.259280, √3, 2.101003; E₀ = 2.546167); Example 3.3 energies; Example 3.5 ratios (≈50; 20→35; 138×, 1757×); Exercise 3.6 (12¹⁰, 3 × 10²² bytes); lattice rescaling and [φ, Π] = iδ/a; Example 3.6 entries; mode-function commutator sum; inversion and the ½(√(E_p/E_q) + √(E_q/E_p)) step; Exercise 3.9 errors (−0.0024, −0.0181, −0.0479, −0.0901); a_pa_{−p} cancellation and E_p coefficient in H; finite-size leftover e^{−8m′}/√2 = 2.572e-4; Exercise 3.10 coefficient p/2; coherent-state ⟨φ⟩; Exercise 3.13 small-m limit; ½K^{−1/2}; Example 3.12 E′ = 3.259284; Example 3.13 level assignments (indices 9, 10, 12, 13 = 2ω₁+ω₂, 4ω₁, 2ω₁+ω₃, ω₁+2ω₂); complex-field a, b and Q = φ₂π₁ − φ₁π₂ = −L_z (sign consistent with Ch 2's e^{−iα} convention); Exercise 3.17; ρ(Λ, m) closed form; lattice density 2/(πa²); Exercise 3.20 (5.253e-10 J/m³ = (2.24 meV)⁴, 10^{120.7}); E(L, ε) and Laurent series; piston force; Exercise 3.23 sums; Exercise 3.25 Euler–Maclaurin; lattice cot formula and its expansion through π⁵a⁴/(967680L⁵); Example 3.23 (0.2583 eV, 0.4138 pN); Exercise 3.26 (cot(π/320), −0.523602); Exercise 3.27. QM §5.1.2, §5.1.3, §5.2.3, §5.3.1, §12.1.1, §12.3.1; AQM §12.1.2; computational-physics §4.1.2, §4.2.1 refs exist.)

## Chapter 4

No errors found; no bare chapter/section references. Verified: Example 4.1 grid h = 12/601 (the course-errors note) and Exercise 4.3 phase-lag arithmetic (4.5e-5 + 1.0e-5); measure proof; Example 4.2 boost (p′_x = 0.953395, E′ = 2.169665); D(r) = (1/4π²r)∫(p/E)sin(pr)dp = mK₁(mr)/(4π²r) via K₀′ = −K₁; Abel limit and the −m²/(2p²) + 3m⁴/(8p⁴) remainder; small- and large-r limits, Exercise 4.4 (0.999739) and 4.5; 1+1-dimensional correlator K₀(mr)/(2π) and ⟨φφ⟩ = K^{−1/2}/(2a); one-oscillator commutator and Exercise 4.12 (0.81045 − 0.42074i); Exercise 4.11 (Λ⁰₀ = γ²(1 + v²) = 5/3, v = 4/5, Λ = R_z(π)B(−2η)); timelike Cauchy–Schwarz bound; Exercise 4.10; C_ε ≈ −εU and Exercise 4.14 residuals (7.6e-4, 8.4e-6, ratio 91); boundary values s → ±iσ; K₁(±ix) = −(π/2)H₁^{(2,1)}(x) and C = imJ₁(mσ)/(4πσ); massless Sokhotski–Plemelj result −(i/2π)sgn(t)δ(t² − r²); Exercise 4.18 antiderivative and −1/(4πr) + arctan(ε/r)/(2π²r) (0.077046 at ε = 0.05); residues for G_R, G_A, G_F and Exercises 4.19–4.20; G_R − G_A and G_F − G_R; principal value = i Im G_F; vacuum projection exp(−|α|²e^{−2εT}) and Exercise 4.25 (εT = 2.647); Wick-rotation quadrants and Exercise 4.26; ω′ closed form and Exercise 4.27 (3.0000463 − 0.0166664i); slope dG_F/dε = 0.4353978 + 0.3506120i; Exercise 4.28; anti-Feynman = −G_F(t)* and the warning about `mode_propagator` at ε < 0 (the book documents the course-errors module bug correctly, Example 4.29 shows −0.2552546 − 0.4884719i); Exercise 4.29 tail estimate 4e-4. Sister refs QM Ch. 5, §5.1.2, §5.3.1, §5.4.1, §12.4.3; AQM §8.3.3, §12.4 exist. Citations correct (Jordan–Pauli 1928, Feynman 1949, Hegerfeldt 1974, Watson 1944).

## Chapter 5

No errors found; no bare chapter/section references. Verified: d = 2n/(n − 2) zeros of [g_n]; U(t, 0) = e^{iH₀t}e^{−iHt} and i∂_tU = H_IU; Example 5.3 (J̃(1) = 0.76017, N̄ = 0.28893, e^{−N̄} = 0.74906; errors 0.037 and 0.0035) and Exercise 5.4 (0.2164); Re A = −|J̃|²/(4ω); Example 5.5 factor 98.4 → E₂ − E₀ = 2.294 (even states only); Example 5.6 residuals 6.6e-5/T and −6.6e-4/T and Exercise 5.6 branch (phase −4.44 rad, −0.011); x⁴ = :x⁴: + 6G:x²: + 3G²; Exercises 5.7–5.8; Example 5.9 equal total time spans (3.5); ⟨2|:x_kx_l:|0⟩ = √2e^{iω(t_k+t_l)}/(2ω); matchings (2j − 1)!!; Exercise 5.12 (19!! = 654 729 075, 27!! ≈ 2.1e14, 2.5 days); first-order 3 + 12 contractions, factors 1/8 and 1/2; tadpole δ⟨x²⟩ = −λ/(16ω⁴) (∫G_F² = 1/(4iω³)); L = V − E/2 + 1; S = n!(4!)ⁿ/count and the 74 diagrams; second-order counts 288, 288, 192 and Exercise 5.15; Example 5.18 (105/128 = 2/3 + 1/16 + 35/384); ⟨x²⟩ series and the (34/9)λ⁴ next term; ln Z coefficients 1/12 and W₃ = −11/96 with the four three-vertex symmetry factors 48, 48, 32, 24; ΔE₁ = λ/(32ω²), ΔE₂ = −7λ²/(1536ω⁵), (3/4)g − (21/8)g²; Example 5.23 sum 385/3072; c₄ = 25025/98304; Z(λ) closed form (re-derived the substitution and checked numerically at λ = 0.7: 0.93754413); Stirling estimate (2/3)ⁿn!/(√2πn) with correction 1 − 3/(16n) (the corrected course-errors form); exact ratio 2n/3 − 2/3 + 1/(8n); Example 5.25 barrier e^{−3/(2|λ|)}; smallest-term estimate e^{−n*}/√(πn*) = 4.456e-8; "falls for 15 orders to 2.18e-8" is consistent with Example 5.26 and the S₁₄/S₁₅ line of Example 5.27 (the book reports both, so the THEORY/module mismatch of course-errors is handled); Example 5.28 and Exercise 5.23; Exercise 5.24. Sister refs AQM §4.1.1, §4.1.2, §8.3; QM §5.3, §11.2, §11.2.1, §11.2.2 (Bender–Wu ratio ≈ 3k) exist and match. Citations correct (Wick 1950, Gell-Mann–Low 1951, Dyson 1952, Bender–Wu 1969).
