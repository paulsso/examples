# Proofreader B — findings

## Summary

All 13 files read in full (ch12 → ch01, then the Introduction), plus site/BOOKS.md, and THEORY.md/DOCUMENTATION.md skimmed. Every chapter program was compiled and run (outputs in B-work/chNN.out); throwaway checks in B-work/.

22 findings:

| category | error | imprecise | typo | total |
|---|---|---|---|---|
| 1 maths/physics | 1 (B-8) | 1 (B-22) | – | 2 |
| 2 numbers | 2 (B-12, B-13) | 5 (B-1, B-2, B-3, B-5, B-9) | – | 7 |
| 3 cross-refs/callbacks | 2 (B-6, B-11) | 1 (B-21) | – | 3 |
| 4 consistency | – | 3 (B-14, B-18, B-20) | – | 3 |
| 5 citations | – | – | – | 0 (no wrong author/title/venue/year found; format issues under 6) |
| 6 language/markdown/format | – | – | 7 (B-4, B-7, B-10, B-15, B-16, B-17, B-19) | 7 |
| total | 5 | 10 | 7 | 22 |

Five most serious:
1. B-8 (ch06 §6.2.2): LV enclosed area written `2πE + (π/3)E²`; correct `(π/6)E²` (algebra + numerical area). The following `T = 2π(1 + E/6)` only holds with π/6.
2. B-6 (ch09 §9.4.3): callback says Example 8.12 showed correlated samples carry *less* information; Example 8.12 found anticorrelation making block means *less* noisy than σ/√n.
3. B-11 (ch04 §4.1.2): "nonlinear lattices, which Chapter 6 takes up" — Chapter 6 has no lattices/FPU at all.
4. B-12 (ch04 Exercise 4.3): growth factor at h = 1.04 is 1.21 per step, not "barely above 1".
5. B-13 (ch04 §4.4.3): the shortfall of Jacobi's flop count below 6N³ is the factor (N−1)/N; no zeros are skipped (rotation counts are exactly sweeps × N(N−1)/2).
Next in line: B-22 ("mean energy E = 2" contradicts Example 12.9's ⟨H⟩ = 2.031), B-18 (ch02 says ch01 showed per-operation error ε; ch01 says u = ε/2), B-1 (Example 12.13's 35× is a self-referenced L² error from which the FD error cancels).

## Chapter 12 — 12-quantum-dynamics.md

Checked and found correct (not findings): RK4 |R(−iy)|² algebra; Cayley factor and phase-error series incl. 1 − 3(EΔt)²/20; leapfrog roots; CN slowdown v/(1+(EΔt/2)²); barrier formula and its three cases; resonances E_n; BCH symmetric formula and its Dirac/Poisson translation (signs agree with ch03 line 1134); [T,[T,V]] = −p², [V,[V,T]] = −x²; H̃ coefficients (1+Δt²/6),(1−Δt²/12); Exercises 12.1–12.30 numbers (against ch12 output "Exercise answers"); citations in Further reading.

### B-1  [2 numbers / 1 clarity] [severity: imprecise] [confidence: high]
File: 12-quantum-dynamics.md, §12.3.2 Example 12.13 discussion (line ~589)
Text: "CN's `⟨x⟩` error also includes the finite-difference error at `h = 0.078`."
Problem: The "errors" row and the factor 34.5 are not ⟨x⟩ errors: ch12.c (lines 687–706) computes the L² distance ‖ψ − ψ_ref‖ between each method and *the same method on the same grid* at Δt/64. The spatial finite-difference error therefore cancels from these errors and from the ratio of 35. The sentence, placed right after "35 times more accurate", suggests the FD error contributes to that factor. The reader also cannot reconcile the split-operator "error" 1.48e-3 with its printed ⟨x⟩ deviation |1.079903 − 1.080605| = 7.0e-4 without knowing the error is a wave-function norm.
Fix: Before the output block say "The errors are the L² distances ‖ψ − ψ_ref‖ at t = 1." Replace the sentence with: "Because each method is compared with itself on the same grid, the spatial error cancels from these errors and from the factor of 35; it does show in CN's ⟨x⟩ against 2 cos 1, which also contains the finite-difference error at `h = 0.078`."
Verified: read ch12.c lines 676–715; arithmetic above.

### B-2  [2 numbers] [severity: imprecise] [confidence: high]
File: 12-quantum-dynamics.md, Exercise 12.25 answer (line ~784)
Text: "the ratio peaks at `k = 3.743` with `T = 1.000` (within `5×10⁻⁴`), one `k` spacing from 3.724."
Problem: 3.7429 − 3.7242 = 0.019, less than the spacing 2π/L = 0.0307; it is not "one spacing" away (the grid point nearest 3.724 is actually 121·0.0307 = 3.712).
Fix: "…, within one `k` spacing (0.031) of 3.724."
Verified: ch12 output "spectral-ratio resonance: k = 3.7429, T = 1.0005; predicted k = 3.7242"; 2π/204.8 = 0.03068.

### B-3  [1 imprecise statement] [severity: imprecise] [confidence: high]
File: 12-quantum-dynamics.md, §12.1.2 after Example 12.3 (line ~137)
Text: "and `2^{106} ≈ 10³²` doublings bring that to order one"
Problem: 106 is the number of doublings; 2^106 ≈ 10³² is the growth factor. Also the seed that doubles is the *squared* norm, 10⁻³², not the amplitude 10⁻¹⁶.
Fix: "Without the barrier only rounding, about `10⁻¹⁶` in amplitude (`10⁻³²` in squared norm), seeds them, and 106 doublings, a factor `2^{106} ≈ 10³²`, bring that to order one: 106 steps, as measured."
Verified: log2(1e32) = 106.3.

### B-4  [6 language/markdown] [severity: typo] [confidence: high]
File: 12-quantum-dynamics.md
- line 343–344: no blank line between the paragraph ending "…left of it (`R`)." and "**Example 12.8**", so the example label is run into the previous paragraph. Insert a blank line.
- line 477–478: the comparison table is followed immediately by "### 12.3.1 …" with no blank line. Insert a blank line (some renderers/PDF converters swallow the heading into the table).

## Chapter 11 — 11-quantum-stationary.md

Checked and found correct (no entry): Example 11.1 units (ħ²/(m·1nm²) = 0.0762 eV); FD/FEM expansions incl. k⁴π⁴h⁴/360 and k⁶π⁶h⁴/720; lumped/consistent mass matrices and the (h/12)tridiag(1,10,1) average; Numerov derivation, local error −h⁶ψ⁽⁶⁾/240 (1/360 − 1/144), stability a = ½ ⇒ h²k < 6, phase error φ⁵/480 (c = 1 − φ²/2 + φ⁴/24 − φ⁶/288); ⟨p⁴⟩ ladder formula and spacing 1 − h²(n+1)/8; Bohr–Sommerfeld checks; Sturm pivot ↔ node identity; DVR T_ii = π²/(6h²) and band average; double-well ω = 2, S = 4a²/3, e^{20/3} = 786; Examples 11.18/11.19 point counts; all exercise numbers against ch11 output. Callbacks into ch12 (k²π²/2, lattice artefacts, sinc-DVR, shooting) verified. No findings in this chapter beyond those recorded under the chapters it cites (callbacks to ch2/ch4/ch5 are checked when those chapters are read).

## Chapter 10 — 10-ising.md

Checked and found correct (no entry): ΔE table and binomial weights; ∂lnZ/∂β identities; Exercise 10.1 bound 2N − 4L; g(E) of the 4×4 torus (sums to 65536); Exercise 10.4 two-level C (2.881e-5); high-T expansion t⁴ + 2t⁶, cycle-space dimension 17, n₄ = 24, n₆ = 128 count; duality algebra and K_c, T_c; Onsager u, u(T_c) = −√2, amplitude 8K_c²/π = 0.4945; Yang M and its near-T_c form (4.9858, 0.6874); all scan/finite-size/Binder numbers (crossing percentages, 2/75, Richardson T_c = 2.297); τ_int formulas, AR(1) τ = 9.5, ½coth(1/(2τ)); Example 10.19/10.20/10.21 arithmetic (0.256, τ_M = 763.9); Exercise 10.13 error 0.017; Exercise 10.18 (20.2, 790, 324×); Wolff detailed-balance derivation; citations. Callbacks to ch9 (Jacobi on the symmetrised ladder chain, H-theorem not needing reversibility) and §1.4.1 golden section verified.

### B-5  [3/1 claim vs output] [severity: imprecise] [confidence: medium]
File: 10-ising.md, §10.2.2 after Example 10.10 (line ~394)
Text: "Both agree with the exact value within their errors."
Problem: The Glauber run is 2.1σ from the exact value (output: "+2.1 sigma"); that is not "within its error", and the next paragraph itself has to explain away a two-sigma deviation. The two statements pull against each other.
Fix: "Both are consistent with the exact value: Metropolis at 0.9σ, Glauber at 2.1σ."
Verified: (−1.37255 + 1.379116)/0.00318 = 2.06.

## Chapter 9 — 09-information-theory.md

Checked and found correct (no entry): all entropy/KL values (H₂(0.1), 1.48548, 3.2744, ½ln(25/9), 0.3681, 0.8 ln 9 = exactly twice 0.8 ln 3); repetition-code error 0.028; BSC table; Sanov rate, Bahadur–Rao prefactor and Example 9.8 "almost 2%" (excess 3.7e-4 = (½ln n − 0.893)/n); Exercise 9.12 (0.082283, 1.84e-36, 0.048, 8.8e-38); Gaussian KL closed form, ½(x − 1 − ln x), 0.314365/0.734372; Poisson-summation exponent and Exercise 9.15; free-energy identity and Example 9.11 bookkeeping; ladder π, gap, λ₂² = 0.7462; S_eq = 1.3307; 2-cycle and 4-cycle points and words; tent-map conjugacy, arcsine CDF, ∫ln|cos πy| = −ln 2; Miller–Madow 0.0505; KL floor numbers 3.00e-5, 1.923e-3, 2nD = 84.7, √126; Exercises 9.26–9.28. Callbacks: Exercise 7.19 (53 steps) and Example 2.14 verified; §7.4.2 invariant-density anchor and Introduction xorshift* exist.

### B-6  [3 callback] [severity: error] [confidence: high]
File: 09-information-theory.md, §9.4.3 after Example 9.21 (line ~1524–1528)
Text: "The first caveat is the one Example 8.12 met for finite-time Lyapunov exponents in §8.2.3: correlated samples carry less independent information than their number suggests"
Problem: Example 8.12 shows the opposite. There consecutive windows are *anti*correlated (lag-1 −0.41) and the text of §8.2.3 says "so the block spread is well below the naive σ/√500": correlation made the mean *more* precise than the independence assumption, not less. The callback misstates what the earlier section found. (The general point, that correlation changes the effective sample size, is right; Example 10.18/§10.4.1 is the example where positive correlation reduces it.)
Fix: "The first caveat is the one Example 8.12 met for finite-time Lyapunov exponents in §8.2.3: correlated samples do not carry the information of the same number of independent ones (there anticorrelation made the block means *less* noisy than σ/√n; positive correlation, as in §10.4.1, makes them noisier)."
Verified: read 08-lorenz.md lines 440–470 (Example 8.12 output "lag-1 correlation of consecutive windows: -0.41" and the following paragraph).

## Chapter 8 — 08-lorenz.md

Checked and found correct (no entry): fixed points and C± for ρ = 28, 20; divergence −41/3 and e^{−41/3}; origin eigenvalues and discriminant identity (σ−1)² + 4σρ; cubic at C±, Hopf condition ab = c and ρ_H = 470/19, ω² = β(σ+ρ_H); Exercise 8.4 Lyapunov function algebra; bounding function V̇/2; all six time-average identities and their boundary-term bounds; Example 8.5–8.11 arithmetic (0.77, 20.3/20.5, 2.57, 41.0, e^{22.5} ≈ 60, 0.4467); Exercise 8.15 (0.027); QR collapse time 2.4; Kaplan–Yorke 2.0620/2.0621/2.0616; Example 8.19/Exercise 8.22 ratios; ρ = 20 eigenvalues/Vieta/turns; Floquet quadratic after dividing out μ = 1; Exercise 8.26/8.27; citations. Callbacks into ch3 (Lady Windermere's fan remark on chaos in §3.1.2, RK4 real-axis bound 2.785, RK4 area factor |R(ih)|² in §3.3.1) verified. Callbacks into ch6/ch7 are checked when those chapters are read (see their sections).

## Chapter 7 — 07-logistic-map.md

Checked and found correct (no entry): fixed point/multiplier algebra, exact error recursion, Newton-map derivative; f²(x) − x factorization, x±, μ₂ = 4 + 2r − r² via Vieta; R₁ cubic and factorization; r₂ = 1 + √6; Exercise 7.1 interval; Exercise 7.2 (131.1); δ₃ = 4.6808; forward-mode dg₁/dr = −0.546875 by hand; Example 7.10 step ratio 124 and 0.4%; δₙ/αₙ definitions against the table; Aitken = geometric extrapolation (Exercise 7.8); precision-wall statements (fifth/third decimal, 2×10⁻⁵); Exercise 7.9 (4.95); Gₙ recursion; Exercise 7.13 (α² + 2α − 2 = 0, 9%); cycle exponents (−0.916291, −0.309647, 200000 = 3·66666 + 2, −8e-6 bias); Example 7.21 (ln(2R₃·2.2e-16) = −34.1, −3.95); tent conjugacy and telescoping; arcsine bins (0.20483, 0.0641); Example 7.24 (89.8%); tent-map death K + 1 = 55; Example 7.26 (36.5); citations. Callbacks from ch8/ch9 into this chapter (ln(1/η₀)/λ, windows in §7.4.2, twin orbits both giving ln 2, invariant density, Exercise 7.19's 53 steps) verified.

### B-7  [6 markdown] [severity: typo] [confidence: high]
File: 07-logistic-map.md, line 347–348
Problem: the paragraph ending "…reproduced to the last bit." is followed directly by "#### Newton's Method and the Extrapolated Guess" with no blank line. Insert a blank line (several converters require it before an ATX heading).

## Chapter 6 — 06-coupled-systems.md

Checked and found correct (no entry): LV Jacobians, quarter-period lag of predators; trace/determinant classification; Example 6.2 eigenvalues; Exercise 6.1/6.3 (fixed point (c/d, a/b), period 2π/√(ac), first integral); V separation and Example 6.3 turning point 0.406376; LV divergence x − y = d/dt ln(xy) and Example 6.4 det = 0.17949; canonical variables and H = V; series inversion b = −1/6, c = 1/36 and Exercise 6.8 (a₄ = 1/864, disc moments πR⁶/8, πR⁶/24, final 1/144); separable Poisson brackets U′²T″, T′²U″ and H̃; Exercise 6.10 axis ratio; energy balance r = 2 and Exercise 6.12 (3√3/2 per interval); variation-of-parameters equations and averaged ṙ; u = 1/r² solution; logistic form of R; Exercise 6.14 (t ≈ 128); Rayleigh averaging; Liénard variables, fold, (x−1)²(x+2)/3, slow-branch integral; Airy scalings, Riccati → Airy, matching X ≈ √(−s), 3a₁μ^{−1/3} correction; Exercise 6.17 (162.88); Floquet/averaging −μ and 0.08%; LV shear M = I − (dT/dE) f∇Hᵀ (dT/dE from the series ≈ 1.074 vs 1.0725 measured); RK4 arg R = h − h⁵/120; Example 6.19 factor 400. Callbacks from ch7/ch8 into this chapter (Poincaré–Bendixson in §6.1.1, divergence x − y, Example 6.1 saddle, Example 6.4, Exercise 6.18, Floquet exponent ln λ₂/T, event detection with linear interpolation, one-period energy balance in §6.3.1) verified.

### B-8  [1 math] [severity: error] [confidence: high]
File: 06-coupled-systems.md, §6.2.2 "Amplitude Dependence of the Period" (line ~332)
Text: "A = πR² + 2 · (1/12) · πR⁴/4 + O(R⁶) = 2πE + (π/3)E² + O(E³),"
Problem: With R² = 2E, 2·(1/12)·πR⁴/4 = πR⁴/24 = π(4E²)/24 = (π/6)E², not (π/3)E². The next line, T = dA/dE = 2π(1 + E/6), is only consistent with (π/6)E²; (π/3)E² would give 2π(1 + E/3). Exercise 6.8's own formula T = 2π[1 + 2a₂E + …] with a₂ = 1/12 also implies A = 2πE + 2πa₂E² = 2πE + (π/6)E².
Fix: "A = πR² + 2 · (1/12) · πR⁴/4 + O(R⁶) = 2πE + (π/6)E² + O(E³),"
Verified: algebra above; numerical area of the LV level set H = 2 + E in (q, p) (script B-work/lvarea.py): (A − 2πE)/E² = 0.52374, 0.52389, 0.52418 at E = 0.01, 0.02, 0.04, against π/6 = 0.52360 (π/3 = 1.0472).

### B-9  [2 numbers] [severity: imprecise] [confidence: high]
File: 06-coupled-systems.md, Exercise 6.5 answer (line ~273)
Text: "For `h = 0.1`, `y_n = 11 + 10⁻⁹` already gives `x_{n+1} = −10⁻¹⁰`."
Problem: x_{n+1} = x_n(1 + h − h y_n) = −10⁻¹⁰ x_n; the stated value silently assumes x_n = 1.
Fix: "… already gives `x_{n+1} = −10⁻¹⁰ x_n < 0`."
Verified: arithmetic.

### B-10  [6 language] [severity: typo] [confidence: high]
File: 06-coupled-systems.md
- line ~417: "(section 6.4.1 explains why)" → "(Section 6.4.1 explains why)" (capitalised everywhere else).
- Nested parentheses in citations read awkwardly: line 33 "(Strogatz (2015))", line 85 "(van der Pol (1926))", line 451 "(Liénard (1928); Strogatz (2015))", line 523 "(Bogoliubov and Mitropolsky (1961))", line 555 "(Nayfeh and Mook (1979))", line 655 "(Abramowitz and Stegun (1964))", line 687 "(Guckenheimer and Holmes (1983))". Other chapters write "(Strogatz 2015)". Suggest "(Strogatz 2015)" etc., provided the citation auto-linker accepts "Name Year" without inner parentheses (ch08 uses "(Strogatz 2015)", so it should). Low priority.

## Chapter 5 — 05-pendulum.md

Checked and found correct (no entry): dimensional conversion (ω₀ = 3.1321, T₀ = 2.0061, 2.6659 s); energy identity; RK4/Verlet crossover t ≈ 2.6×10⁴; Jacobians and eigenvectors at both equilibria; separatrix q(t) = 4 arctan(eᵗ) − π and Exercise 5.4 identities; e⁵ ≈ 150 growth; midpoint √Δ analysis; substitution sin(θ/2) = k sin φ and cancellation of 2k cos φ; Exercise 5.6 (rotation period) and 5.7 (Γ(1/4)²); interpolation error and Exercise 5.8; 40,389 steps; Gauss's AGM identity (all three substitution identities expanded); gap identity and e²/(8M); Brent–Salamin values; Exercise 5.10/5.11; aliasing derivation; d = arccosh(1/k) (1.3652, 0.0709), m^{−1/2} prefactor; Bernstein ρ = 2.194 and 4.147 recomputed from the singularity position; e^{−4d} = 0.0043; Exercise 5.13 (d = 7.96e-4, N ≈ 21,700); K series and the θ₀ series through 22931/1321205760; Example 5.15 terms; Lindstedt equation and ω₂ = −1/16, θ₀⁴/3072; Exercise 5.14 (1225/16384) and 5.15 (−1/192); separatrix asymptotics ln(4/k′), ln 2 remainder, 4 ln(8/δ); escape arccosh; Exercise 5.16 (16.588, 17.974, 2 ln 2), 5.17, 5.18 (ulp 4.4e-16, 5e-19); sn Fourier series, nome 0.076357, λ-series, Exercise 5.20. Callbacks into ch3 (Examples 3.10, 3.15, shadow formula, anchors) and from ch6/ch11 into this chapter (Example 5.6, Example 5.18, §5.2.1 dθ/|θ̇|, §5.2.2 inflection-point crossing, Exercise 5.5) verified. No findings.

## Chapter 4 — 04-normal-modes.md

Checked and found correct (no entry): Examples 4.1/4.2 (ω² = (3 ± √3)/2); mass weighting and similarity M⁻¹K = M^{−1/2}DM^{1/2}; Exercise 4.2 beat 128.73; center-pluck energies; Verlet modal recurrence, Ω = ω(1 + h²ω²/24), invariant ½v² + ½ω²q²(1 − h²ω²/4); h_crit and growth root 1.6763; Exercise 4.4 (3x⁵/640, 0.001562); sine ansatz; continuum-limit ratio sin x/x and π²/24; Exercise 4.5 (N = 20, 1.03e-3 at N = 19); DST-I orthogonality and Exercise 4.7 cosine sum; end-pluck amplitudes/energies; circulant argument; Verlet at h = 1 giving Ω = k; group/phase velocities (0.900316, 0.703893); aliasing of 3π/2; evanescent k = π + iκ with cosh(κ/2) = ω/2 and ln 2 at ω = 2.5; DOS G, g = 1/(πv_g), 0.20217; LC ladder 63246 rad/s; diatomic determinant, branches, k = π roots, stop band cos k = −5/4; SSH gap; acoustic speed 1/√6; impurity mode r = m′/(2 − m′), ω² = 4/(1 − ε²), IPR 0.275/0.75² and Exercise 4.18 3/(2(N+1)); block formula. Callbacks into ch2 (stiffness ratio in §2.2.1, Exercise 2.12, crowding in §2.3.1, 3n³ in §2.4.1) and from ch5/ch9/ch11/ch12 into this chapter verified.

### B-11  [3 callback] [severity: error] [confidence: high]
File: 04-normal-modes.md, §4.1.2 "Modal Coordinates and Energy Mode by Mode" (line ~285–288)
Text: "That surprise opened the field of nonlinear lattices, which [Chapter 6](06-coupled-systems.md) takes up."
Problem: Chapter 6 treats Lotka–Volterra and the Van der Pol oscillator, two-variable systems; it contains nothing on nonlinear lattices, FPU or energy sharing among modes (grep for "Fermi", "FPU", "lattice" in 06-coupled-systems.md finds nothing). The forward reference promises content the book does not have.
Fix: "That surprise opened the field of nonlinear lattices. This book's nonlinear systems start with the single pendulum of [Chapter 5](05-pendulum.md) and the coupled two-variable systems of [Chapter 6](06-coupled-systems.md)." (or simply end the sentence at "nonlinear lattices.")
Verified: read all of ch06; grep.

### B-12  [2 numbers] [severity: error] [confidence: high]
File: 04-normal-modes.md, Exercise 4.3 answer (line ~456)
Text: "`h = 1.04` is unstable. The growth factor per step is barely above 1, but after 2000 steps the displacement reaches about `10¹⁶⁴`."
Problem: At h = 1.04, hω_max = 2.00913 and the larger root of λ² − (2 − h²ω²)λ + 1 = 0 has modulus 1.2104: the mode grows by 21% per step, not "barely above 1" (just past the limit |λ| − 1 ≈ √(h²ω² − 4) rises like a square root, so even a 0.5% overshoot gives a large factor). 1.2104²⁰⁰⁰ = 10^{165.9}, which with the end-pluck's small projection on the top mode is consistent with the program's 6.4×10¹⁶⁴; a factor barely above 1 could not produce that.
Fix: "`h = 1.04` is unstable. Although `h` is only 0.5% above `h_crit`, the growth factor per step is already 1.21, because just past the limit it rises like `1 + √(h²ω²_max − 4)`; after 2000 steps the displacement reaches about `10¹⁶⁴`."
Verified: computed root (python one-liner): |λ| = 1.21044 at h = 1.04, 1.67626 at h = 1.07 (matches Example 4.5); ch04 output "h = 1.04 -> 6.4e+164".

### B-13  [2 claim vs output] [severity: error] [confidence: high]
File: 04-normal-modes.md, §4.4.3 after Example 4.20 (line ~1433–1435)
Text: "The flop count falls slightly short of `6N³` per sweep because the first sweep skips the zeros of the tridiagonal matrix."
Problem: The printed rotation counts are exactly sweeps × N(N−1)/2 (270 = 6·45, 1330 = 7·190, 7020 = 9·780, 31600 = 10·3160): no pair is ever skipped (jacobi_vec skips only |a_pq| < 10⁻³⁰⁰, and fill-in from earlier rotations of the first sweep makes the tridiagonal zeros nonzero before they are visited). The shortfall is exactly the factor (N − 1)/N: 12N·N(N−1)/2 = 6N³(1 − 1/N), i.e. 0.900, 0.950, 0.975, 0.9875 for N = 10…80, matching the two printed columns.
Fix: "The flop count falls short of `6N³` per sweep only by the factor `(N − 1)/N`, since a sweep visits `N(N − 1)/2` pairs, not `N²/2`."
Verified: arithmetic on the Example 4.20 output; read ch04.c lines 32–70.

### B-14  [4 consistency] [severity: imprecise] [confidence: medium]
File: 04-normal-modes.md, §4.4.3 (line ~1411–1412) and Exercise 4.19 (line ~1472–1473)
Text: "Each updated element costs 4 multiplications and 2 additions, so a rotation costs `12N` flops." / "A coarser count of the rotation cost gives `4N³` per sweep"
Problem: (a) 4 multiplications and 2 additions is the cost of updating a *pair* (a_kp, a_kq); per element it would give 24N per rotation, not 12N. (b) The Jacobi sweep cost is now stated three ways in the book: ≈3n³ (ch02 §2.4.1, using symmetry), 6N³ (here, rows and columns), and an unexplained "coarser" 4N³ in Exercise 4.19. The 4N³ has no derivation anywhere and confuses the comparison.
Fix: (a) "Each updated pair of elements costs 4 multiplications and 2 additions, so a rotation, which updates 2N pairs, costs `12N` flops." (b) Delete the sentence "A coarser count of the rotation cost gives `4N³` per sweep, or `4×10¹⁰`, which is the same order." (or derive where 4N³ comes from).
Verified: counted flops of the inner loops in ch04.c; grep "n³" in 02-linear-algebra.md (line 735: "about 3n³ flops exploiting symmetry").

### B-15  [5/6 format] [severity: typo] [confidence: high]
File: 04-normal-modes.md, Further reading (lines 1501–1513)
Problem: article titles are in double quotes ("The occurrence of …", "Solitons in polyacetylene", "An algorithm for …", "The discrete cosine transform", "Jacobi's method is more accurate than QR") with the journal in italics, whereas BOOKS.md prescribes "Initials Surname, *Title*, Publisher, Year." and every other chapter italicises the title. Also in-text "(Golub and Van Loan, 2013)" and "(Cooley and Tukey, 1965)" use a comma, unlike "(Strogatz 2015)" elsewhere. Make consistent (italic title, plain venue).
Verified: compared with BOOKS.md and other chapters' lists.

## Chapter 3 — 03-ode-integrators.md

Checked and found correct (no entry): the three headline numbers (e^{4π}-type 2.859e5, 31416·h⁶/72 = 2.79e-8, h²/4); Euler local and global expansions (1 + h/3 + h²/12; 1 − 11h/12 + 7h²/8, Exercise 3.4); Lady Windermere bound; reversibility argument ρC(ρy) = −C(y) of Exercise 3.3; |R(ih)|² algebra and the even-function argument; Exercises 3.8 (3.497e-6), 3.10 (1733 steps, 5.5 periods, 18.1), 3.11 (7.245e5, 11,500 periods), 3.12; Verlet matrix, det = 1, trace 2 − h², θ = h(1 + h²/24), |λ| = 1.2213 at h = 2.01; symplecticity derivative Ψ′ = 0; Exercise 3.13 invariant (expanded by hand) and its 0.05263; Exercise 3.14; symmetric ⇒ even modified field; Yoshida weights and 4.4048; [D_F, D_G] = D_{{G,F}} via Jacobi; pendulum and oscillator brackets; oscillator shadow ½(p² + (1 − h²/4)q²), BCH factor (1 + h²/6), H − H₀ = −(h²/8)(1 − q²); Exercise 3.20 entries; Exercise 3.21 (symplectic Euler H̃ = H − (h/2)pU′); Kepler v_p/v_a = 4; Examples 3.16–3.19 ratios (20.7, 1070 orbits, 3.986, 8.8). Callbacks from ch4/5/6/8/12 into this chapter all verified (§3.2.1 w′ = −iw, §3.2.2 (1 + h²)ⁿ and h²/24, §3.3.1 J and Example 3.9/3.10, §3.4.1 shadow formula and ellipse, Examples 3.15–3.17, §3.3.2 even modified field, Lady Windermere's chaos remark, implicit midpoint in the Exercise 3.22 hint).

### B-16  [6 language] [severity: typo] [confidence: high]
File: 03-ode-integrators.md
- Cross-references are written in lower case, "(section 3.3)", "sections 3.3 and 3.4", "(section 3.3.2)", "section 3.4", "section 3.4.1", "section 3.4.", "section 3.1.1", "(section 3.4.1)", "section 3.2.2" (lines 163, 175, 195, 610, 672, 787, 831–832, 934, 982, 1172, 1187), while line 290 and every other chapter write "Section 3.x". Capitalise for consistency.

## Chapter 2 — 02-linear-algebra.md

Checked and found correct (no entry): b = A x_true by hand; 0.5 − 2⁻⁵³ and tick spacing; Example 2.2 analysis; LU flop sum (2/3)n³ − n²/2 − n/6 and ratio 1 − 3/(4n) − 1/(4n²); det A = 245 (numpy 244.99999999999991) and eigenvalues; Wilkinson growth 2^{n−1}; κ₁(W₆₀) = 60.0 (numpy); Example 2.5 (2.44ε, 34, 58 orders, factor 1220); norms of the 4×4 (column sums 6, 8, 9, 5; ‖A‖_F² = 100; diagonal dominance); Example 2.7 (A⁻¹, κ∞ = 40004, perturbed solution); κ₂ = cot² and the (2/3)x² correction (1.4%, 0.02%); κ₁ = n(n+2)/2 via the Green's-function inverse; Hilbert κ growth 4 ln(1 + √2) = 3.5255, H₄⁻¹ column sum 13620 and κ₁ = 28375; 1/ε = 4.50e15; eigen-spectrum ratios 0.255/0.940; power/inverse/RQI rates (0.0540 digits/step, 0.06511, Exercise 2.14 ≈ 3π²/(2(n+1)²) and ~15,860 steps, Exercise 2.15 factors 0.1746/0.0305/0.134); Rayleigh-quotient identity; Jacobi angle quadratic, off(A′)² identity, 2a_pq² = 1.871; Example 2.19 ratios and 6 × 28 = 168 rotations; Exercise 2.19 (27/28)^14 = 0.6010; Sturm recursion, Example 2.21 pivots, zero pivot at x = 1, 3; shooting = Sturm sequence ψ_{i+1} = p_i/c^i; Exercise 2.22 levels. Callbacks from ch4/ch9/ch10/ch11/ch12 into this chapter verified (Thomas link, LU, growth factor, stiffness ratio, 3n³, Examples 2.14/2.22/2.23, Exercise 2.12).

### B-17  [5/6 format] [severity: typo] [confidence: high]
File: 02-linear-algebra.md, Further reading (lines 870–878) and line 703
Problem: As in ch04 (B-15), article titles are in double quotes with the venue in italics ("Error analysis of direct methods …", *Journal of the ACM*), contrary to BOOKS.md's "*Title*, Publisher, Year" form used by the other chapters. Line 703 "(Henrici (1958); Schönhage)" has nested parentheses and an unyeared author (Schönhage is not in the reading list); suggest "(Henrici 1958; Schönhage 1961)" or drop Schönhage. Low confidence on Schönhage's exact year (1961 Numer. Math. paper on quadratic convergence of Jacobi is my recollection); flag only.

## Chapter 1 — 01-floating-point.md

Checked and found correct (no entry): 10M − 2⁵⁶ = 4 and the 2⁻⁵⁴ representation error; ulp table (2, 128, 1.19e-7); ε/u definitions; Exercises 1.1–1.4; Example 1.6 (4.5036ε, 0.4964ε < u, 11.02%); Sterbenz proof and the 68% rounded; κ of xⁿ, eˣ, subtraction, 1 − cos x; Example 1.8 bounds (0.222, 0.111, 99%); Exercise 1.7 (7.4505805969e-9 = 2⁻²⁷, 25%); D₊/D₀ expansions and Examples 1.10/1.11 next-term sizes; Exercise 1.9 sign argument; Richardson −1/480 and 8000×; modified wavenumber 1% at kh = 0.2453 (25.6 points); D₂ symbol; Exercise 1.11 (k̃ = k(1 − (kh)⁴/30 + (kh)⁶/252), kh = 0.7527, 8.35 points); optimal-step formulas for p = 1, 2, general p (closed-form E* checked), Examples 1.16–1.18; Example 1.20 model numbers (2.98e-8, 2.40e-8, 1.01e-5, 2.65e-11, 7.40e-4) and the factors 3, 5, 8, 100; Exercise 1.15 (48666 ulps on both sides, errors 1.1687e-6; at h = 7e-12: 4.34e-6 and 1.68e-5, recomputed in Python); complex-step and dual-number algebra; Example 1.23 (5.55e-11, 1.11e-3, 1.38e6 ulps); Kahan four ops; pairwise bound 2.66e-9; one-pass κ 8.89e16 and data-κ 2.11e8; Welford M₂ = 4.5, 42, 90 and Exercise 1.22; citations. All callbacks from chapters 2–12 into ch01 verified (Example 1.2, 1.8, 1.12, 1.15, 1.16, Exercises 1.7, 1.9, 1.11, 1.18, §1.1.2 underflow remark, §1.4.2 V-curve, §1.5.1/§1.5.2).

### B-18  [4 consistency] [severity: imprecise] [confidence: high]
File: 02-linear-algebra.md, opening (line 5) — reported here because it misquotes ch01
Text: "[Chapter 1](01-floating-point.md) showed that each floating-point operation commits a relative error of about `ε = 2⁻⁵² ≈ 2.2×10⁻¹⁶`."
Problem: Chapter 1 (§1.1.1 "Machine Epsilon", §1.1.2 standard model) shows the per-operation relative error is at most u = 2⁻⁵³ ≈ 1.1×10⁻¹⁶ and stresses "Keep the two constants apart. ε is the gap…; u is the worst distance to the nearest tick, half a gap". The callback states the opposite. (Using ε as the unit in Chapter 2's bounds is fine, and ch01 line 78 even says "The course's text uses ε; the error bounds below use u"; only the claim about what Chapter 1 showed is wrong.)
Fix: "[Chapter 1](01-floating-point.md) showed that each floating-point operation commits a relative error of at most `u = 2⁻⁵³`; this chapter quotes errors in units of machine epsilon `ε = 2u = 2⁻⁵² ≈ 2.2×10⁻¹⁶`."
Verified: read 01-floating-point.md lines 76–131.

### B-19  [6 language] [severity: typo] [confidence: medium]
File: 01-floating-point.md, §1.4.1 "The General Law" (line ~609)
Text: "Order 4, the Richardson rule, gives `h* ~ ε^{1/5}` and a best error near `ε^{4/5} ≈ 3×10⁻¹³`."
Problem: the derivation two lines above is written in u (`h* ~ u^{1/(p+1)}`, `E* ~ u^{p/(p+1)}`) and Example 1.18 prints u-based values; switching to ε mid-paragraph is inconsistent with §1.1.1's insistence on keeping ε and u apart. (The number 3×10⁻¹³ happens to fit both: ε^{4/5} = 3.0e-13, model E* with u = 2.84e-13.)
Fix: "gives `h* ~ u^{1/5}` and a best error near `u^{4/5}`, about `3×10⁻¹³` with the constant of Example 1.18."
Verified: arithmetic.

## Introduction — 00-introduction.md

Checked and found correct (no entry): every number in the roadmap against the chapters (ε, u, 11%, 2.00/4.00, 1.1e-16, 2.9e5/2.8e-8/1.0e-4 and h²/4, ω_k formula, 1.001/2.57/16.1555, 3e-15 and 2.020, 4.681, −0.92, 0.693146, 0.898/0.906, −41/3, ≈2.5 time units, 0.469/0.531, 1.000 bit, 0.986/0.124/2.25/2.2692, 0.49969, 0.457/0.543, 0.503, 0.4573, 3e-7); main.c ≈1100 lines (1076); 85 theory checks (THEORY.md line 16); CHECK_CLOSE relative tolerance above one (book_check.h line 53); Ising peak tolerance 0.3 (main.c line 846); notation (ε, u, ulp, 1 nat = 1.443 bits); anchors used by ch01/ch12. Citations fine.

### B-20  [4 consistency] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, "Dependencies between chapters" table and reading paths (lines ~276–299)
Problem: The table disagrees with what the chapters themselves say they use.
- Row "4 Normal modes | Uses: 2": ch04's opening says "The chapter draws on each of the three before it" and its table lists §1.3.2, §2.3.1/§2.4.1 and §3.2.2; Verlet mode-by-mode (§4.1.2) rests on ch03.
- Row "10 Ising model | Uses: 1, (9)": ch10's opening says it uses "the symmetric eigenproblems of Chapter 2", and §10.2.1/§10.4.2 run power iteration from §2.3.2; ch02's "Used by" column correspondingly omits 9 and 10 (ch09 calls jacobi_eigenvalues and uses §2.3.2 too).
- Reading path "Quantum mechanics … with Chapter 3 needed only for the comparison with Verlet in Chapter 12": §12.1.2 is built entirely on ch03's amplification-factor and stability-region analysis (Euler, RK4 on the imaginary axis), and the table itself lists 3 as a full dependence of 12.
Fix: Row 4: "Uses 1, 2, 3"; row 10: "Uses 1, (2), (9)"; row 2 "Used by 4, 8, (9), (10), 11, 12"; reading path: "with Chapter 3 needed for the stability analysis of §12.1.2 and the Verlet comparison."
Verified: read each chapter's opening paragraphs and the cited sections.

### B-21  [3 cross-ref] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "How to use the code" (line ~342)
Text: "Each example begins with a call such as `example("3.4", "Verlet's shadow energy")`"
Problem: Example 3.4 is "Global order on the pendulum"; the shadow-energy examples are 3.13–3.15 (3.14 is "Verlet's exact shadow energy on the oscillator"). A reader who checks ch03.c will not find this call.
Fix: `example("3.14", "Verlet's exact shadow energy on the oscillator")` (or `example("3.4", "Global order on the pendulum")`).
Verified: grep '^\*\*Example 3\.' 03-ode-integrators.md.

## Found late (cross-chapter)

### B-22  [1/4 physics consistency] [severity: imprecise] [confidence: high]
File: 12-quantum-dynamics.md line 3; also 00-introduction.md lines ~266 and ~403
Text: ch12 "a Gaussian wave packet with mean energy `E = 2` strikes a rectangular barrier of height `V₀ = 2`, exactly its own energy"; intro "a packet whose mean energy equals the barrier height" / "A Gaussian packet with energy equal to the barrier height".
Problem: k₀²/2 = 2 is the packet's *central* (carrier) energy, not its mean energy. Ch12's own Example 12.9 shows ⟨H⟩ = k₀²/2 + 1/(8σ²) = 2.03125 in the continuum (2.0240 on the lattice): the momentum spread adds kinetic energy. Calling 2 the mean energy contradicts Example 12.9, and the distinction is exactly what §12.4.2's packet-averaging argument is about.
Fix: ch12: "a Gaussian wave packet with central energy `k₀²/2 = 2` (mean energy 2.03, Example 12.9) strikes a rectangular barrier of height `V₀ = 2`, its central energy." Intro line ~403: "for a packet whose central energy `k₀²/2` equals the barrier height"; line ~266 "with central energy equal to …".
Verified: Example 12.9 output; ⟨k²⟩/2 = (k₀² + 1/(4σ²))/2 = 2 + 1/32.
