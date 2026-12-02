# Proofreader A — findings

## Summary

Read in full: 00-introduction.md and Chapters 1–12 (plus site/BOOKS.md, skims of THEORY.md and DOCUMENTATION.md). All twelve example programs were compiled and run from my work folder; independent checks in Python where noted. 21 entries.

Counts by category (severity):
- math: 3 (2 error, 1 imprecise) — A-2, A-5, A-10
- numbers: 4 (3 error, 1 imprecise) — A-3, A-4, A-6, A-18
- cross-references: 2 (1 error, 1 imprecise) — A-9, A-16
- consistency across chapters: 5 (1 error, 4 imprecise) — A-1, A-11, A-15, A-17, A-19
- citations: 2 (2 imprecise, medium confidence) — A-7, A-14
- language/Markdown: 5 grouped entries — A-8, A-12, A-13, A-20, A-21

Most serious:
1. A-10 (Ch. 6, §6.2.2): the LV orbit area is printed as `2πE + (π/3)E²`; the correct coefficient is `π/6`, and `π/3` contradicts the `T = 2π(1 + E/6)` derived from it on the next line.
2. A-11 (Ch. 3 §3.4.2 vs Ch. 6): Chapter 3 calls Chapter 6's systems non-Hamiltonian with "no structure to preserve, RK4 the right tool", while Chapter 6 shows Lotka–Volterra is Hamiltonian in log variables and that leapfrog beats RK4 there.
3. A-18 (Ch. 11, Exercise 11.27): "about 20 points per wavelength" for 10⁻³ accuracy; the chapter's own θ²/12 law needs ≈57 (20 gives 8×10⁻³).
4. A-4 (Ch. 4, Exercise 4.3): "growth factor per step is barely above 1" at h = 1.04; it is 1.210 (that is why 2000 steps reach 10¹⁶⁴).
5. A-6 and A-5 (Ch. 4, §4.4.3): the flop shortfall of Example 4.20 is explained by "the first sweep skips the zeros", but the printed rotation counts show nothing is skipped (the shortfall is exactly (N − 1)/N); and "each updated element costs 4 mult + 2 add" would give 24N, not 12N, per rotation.
Also notable: A-9 (Ch. 4 promises Chapter 6 "takes up" FPU/nonlinear lattices; it does not).


## 00-introduction.md

### A-1  [consistency] [severity: imprecise] [confidence: high]
File: 00-introduction.md, "Dependencies between chapters" table (lines ~276–299)
Text: "| 4 Normal modes | 2 | 11, 12 |" … "| 12 Quantum dynamics | 3, 11, (2) | (none) |"; "| 6 Coupled systems | 3, (5) | 8 |" … "| 8 Lorenz | 3, 7, (2) | 9 |"
Problem: The "Uses" and "Used by" columns contradict each other. Row 4 says Chapter 4 is used by 12, but row 12 does not list 4 (and the introduction itself says Ch. 12's transmission is explained by "the lattice dispersion of Chapter 4"). Row 6 says Chapter 6 is used by 8, but row 8 does not list 6. Row 1 says Chapter 1 is used "especially" by 4 and 11, but rows 4 and 11 do not list 1. Also the reading-path bullet says Chapter 3 is "needed only for the comparison with Verlet in Chapter 12", i.e. a light dependence, but the table lists 3 for Chapter 12 without parentheses.
Fix: Make the columns agree, e.g. row 12 "Uses: 3, 4, 11, (2)"; row 8 "Uses: 3, (6), 7, (2)" or drop 8 from row 6's "Used by"; row 4 "Uses: (1), 2" and row 11 "Uses: (1), 2, 4", or drop "especially 4, 11" from row 1.
Addendum: the same bullet understates Chapter 3's role. Chapter 12's whole §12.1.2 is Chapter 3's amplification-factor analysis (stability regions, RK4 on the imaginary axis), §12.3.2 is its BCH/shadow-Hamiltonian analysis, and Chapter 11 also leans on §3.1.2 and on a Verlet/Numerov comparison table; "needed only for the comparison with Verlet in Chapter 12" should read e.g. "with Chapter 3 needed for the stability and shadow-Hamiltonian arguments of Chapter 12".
Verified: cross-checked every row's "Used by" against the other rows' "Uses"; Chapter 12 line 9 itself lists Chapters 1, 2, 3 and 4 as prerequisites.

## 01-floating-point.md

### A-2  [math] [severity: imprecise] [confidence: medium]
File: 01-floating-point.md, Exercise 1.8 (line ~329–333)
Text: "explain why `log(1 + x)` evaluated naively at `x = 10⁻¹⁰` loses about eight digits"
Problem: By the chapter's own rule of thumb ("`log₁₀ κ` digits are lost", §1.2.2) the answer's `κ ≈ 10¹⁰` predicts about ten lost digits, and the measured relative error the answer quotes, `8.27×10⁻⁸`, is `≈ 7.4×10⁸ u`, i.e. about nine digits lost (about seven correct). "About eight" matches neither.
Fix: "loses about nine digits" (or "loses most of its sixteen digits"), and optionally add in the answer that the measured loss (`8.27×10⁻⁸ ≈ 10⁹ u`) is a little below the worst case `κu ≈ 10⁻⁶` because `1 + 10⁻¹⁰` happened to round by less than half an ulp.
Verified: fl(1 + 1e-10) = 1 + 450360ε, relative error of x = 8.27e-8 (Python); log10(8.27e-8 / 1.11e-16) = 8.87.

(No other errors found in Chapter 1: every closed form, Taylor coefficient and table entry in Examples 1.1–1.27 and Exercises 1.1–1.22 was rechecked by hand or in Python — e.g. 10M − 2⁵⁶ = 4, the −1/480 Richardson coefficient, h* and E* of Examples 1.16–1.18, the 0.7527 / 8.35 points-per-wavelength root of Exercise 1.11, the Welford M₂ table, κ ≈ 2.11×10⁸ of Exercise 1.21.)

## 02-linear-algebra.md

(No errors found. Rechecked: b of Example 2.1, the flop sum (2/3)n³ − n²/2 − n/6 and its ratio expansion, det A = 245, κ₁(A) = 5.9143, κ₁(W₆₀) = 60.0, Example 2.7 algebra, cot² expansion, exact κ₁ of H_n for n = 4…12 (2.8375e4 … 4.1154e16, H₁₁ = 1.2337e15), Exercise 2.13 sums, Exercise 2.14 rate 0.998549 / 15863 steps, Exercise 2.15 factors, Exercise 2.19 bound, Sturm pivots of Example 2.21, lattice levels E₄, E₅ of Exercise 2.22.)

## 03-ode-integrators.md

### A-3  [numbers] [severity: imprecise] [confidence: high]
File: 03-ode-integrators.md, after Example 3.3 (line ~309–310)
Text: "The ratio column follows `1 − 11h/12 + 7h²/8`, which is 0.917 at `h = 0.1`."
Problem: The ratio column printed directly above says 0.9163 at h = 0.1, not 0.917. The truncated series gives 0.91708; the measured ratio is 0.91631, and the remaining −0.0008 is the O(h³) term. As written, the sentence says the column "follows" a value it visibly does not show.
Fix: "The ratio column follows `1 − 11h/12 + 7h²/8 + O(h³)`: the two terms give 0.9171 at `h = 0.1` against the measured 0.9163, the rest being the `h³` term, and agree to six digits at `h = 0.01`."
Verified: Python: (e − 1.1¹⁰)/(0.05e) = 0.916309; series 0.917083; at h = 0.01: 0.990920 vs 0.990921. Coefficient 7/8 rederived (1 − eˣ through h³ = h/2 − 11h²/24 + 7h³/16).

(Everything else in Chapter 3 checked: Example 3.1/3.3 expansions and bound (e − 1)(e/2) = 2.3354; the Verlet matrix, det = 1, trace 2 − h², θ = h(1 + h²/24); |R(ih)|² for RK4; Exercises 3.8 (3.497e-6), 3.10 (1733 steps, 5.5 periods, 18.1 doublings), 3.11 (7.245e5 steps, 11,500 periods), 3.12; Poisson brackets of the shadow H̃ and its agreement with the exact oscillator invariant up to the factor 1 + h²/6; Exercise 3.13's invariant and maximum error 0.05263; Exercise 3.20 hint algebra; Yoshida weights and 4.4048; Exercise 3.3's reversibility argument; Kepler ratios 21×, 9.68, 1070 orbits, nine-times; Example 3.18 L = 0.89. A possible inconsistency with Chapter 6 at line ~1430 is reported under Chapter 6, A-11.)

## 04-normal-modes.md

### A-4  [numbers] [severity: error] [confidence: high]
File: 04-normal-modes.md, Exercise 4.3 answer (line ~455–457)
Text: "`h = 1.04` is unstable. The growth factor per step is barely above 1, but after 2000 steps the displacement reaches about `10¹⁶⁴`."
Problem: The growth factor at h = 1.04 is not "barely above 1". With hω_max = 2.00913, tr = 2 − h²ω² = −2.0366 and the larger root is |λ| = 1.2104 — a 21% growth per step (that is how 2000 steps reach 10¹⁶⁴: 2000·log₁₀1.2104 = 165.9). What is barely above its limit is h (1.04 vs h_crit = 1.0353), not the growth factor; the square-root behaviour of the root just past the edge makes λ jump quickly.
Fix: "`h = 1.04` is unstable. Although `h` exceeds `h_crit` by less than 0.5%, the growth factor per step is already 1.210 (the larger root grows like the square root of `hω − 2`), and after 2000 steps the displacement reaches about `10¹⁶⁴`."
Verified: Python: Verlet on the 5-mass chain from the end pluck, 2000 steps: max|q| = 0.971 at h = 1.03 and 6.4e164 at h = 1.04; root of λ² − (2 − h²ω²)λ + 1 = 0 gives 1.21044.

### A-5  [math] [severity: error] [confidence: high]
File: 04-normal-modes.md, §4.4.3 "Counting Jacobi's Work" (line ~1411–1413)
Text: "Each updated element costs 4 multiplications and 2 additions, so a rotation costs `12N` flops."
Problem: A rotation updates 4N elements (two rows and two columns). At 6 flops per element that would be 24N, not 12N. The 4 multiplications and 2 additions are the cost of updating a *pair* of elements (a'_pj = c·a_pj − s·a_qj, a'_qj = s·a_pj + c·a_qj), i.e. 3 flops per element, which does give 12N.
Fix: "Each pair of elements `(a_pj, a_qj)` costs 4 multiplications and 2 additions, 3 flops per element, so a rotation, which updates `4N` elements, costs `12N` flops."
Verified: algebra of the plane-rotation update; 4N × 3 = 12N.

### A-6  [numbers] [severity: error] [confidence: high]
File: 04-normal-modes.md, after Example 4.20 (line ~1433–1435)
Text: "The flop count falls slightly short of `6N³` per sweep because the first sweep skips the zeros of the tridiagonal matrix."
Problem: The table's own rotation counts show nothing is skipped: 270 = 6 × 45, 1330 = 7 × 190, 7020 = 9 × 780, 31600 = 10 × 3160, i.e. exactly sweeps × N(N−1)/2 rotations. The shortfall is the factor (N − 1)/N between N(N−1)/2 · 12N = 6N²(N − 1) and 6N³: 32400/36000 = 0.900 at N = 10, 3.034e7/3.072e7 = 0.9875 at N = 80, exactly (N − 1)/N.
Fix: "The flop count falls slightly short of `6N³` per sweep only because a sweep has `N(N − 1)/2` pairs, not `N²/2`: the ratio is exactly `(N − 1)/N`."
Verified: arithmetic on the printed table (all four rows).

### A-7  [citation] [severity: imprecise] [confidence: medium]
File: 04-normal-modes.md, §4.3.2 (line ~933–934)
Text: "It is the **first Brillouin zone**, named after Brillouin (1946)."
Problem: The zones are named after Léon Brillouin, who introduced them around 1930; the 1946 book (Wave Propagation in Periodic Structures) is a later treatment. Attaching the year to "named after" suggests the concept dates from 1946.
Fix: "It is the **first Brillouin zone**, named after Léon Brillouin; Brillouin (1946) gives a unified treatment of waves in periodic structures."
Verified: history of the concept (Brillouin, J. Phys. Radium 1930); confidence medium because the year of the original paper is from memory.

### A-8  [language] grouped, 04-normal-modes.md
- §4.3.3 (line ~1068–1073) and §4.4.2: the symbol `κ` is used for the decay constant (`k = π + iκ`, `κ = 2 arccosh(ω/2)`) and, in the very next sentence, for the spring constant ("cutoff `2√(κ/m)`"; also `κ₁`, `κ₂` in Exercise 4.15). Rename the decay constant (e.g. `μ`, "`k = π + iμ`") or write the cutoff as `2√(K/m)`/"in units of `√(κ/m)`" with a remark.
- Example 4.14 discussion (line ~1097): "the amplitude falls by twelve orders of magnitude in 20 sites" → `q₂₀/q₁ = 3.6×10⁻¹²` is 11.4 orders: "by more than eleven orders of magnitude".

## 05-pendulum.md

(No errors found. Rechecked: Example 5.1 conversion; Exercise 5.1 (2.3678 s); separatrix solution and Exercise 5.4 identities; the e⁵ ≈ 150 growth in Example 5.4; Example 5.5 endpoint analysis; Exercise 5.6 (T = 3.3132763405 by AGM); Gauss's substitution t = (x − ab/x)/2 algebra; Brent–Salamin π₁; Exercise 5.11 ratio argument; d = arccosh(1/k) values 1.3652 / 0.0709 and the Bernstein ρ = 2.194 / 4.147 of Example 5.14; the 11/3072, 173/737280 coefficients and Example 5.15 terms; Lindstedt ω₂ = −1/16 and the 1/3072 frequency coefficient; the ln 2 remainder and 4 ln(8/δ); Exercises 5.16–5.18; Fourier coefficients b₁, b₃ at θ₀ = 2 and Exercise 5.20's q, λ, b₃/b₁ at θ₀ = 0.2.)

### A-9  [cross-ref] [severity: error] [confidence: high]
File: 04-normal-modes.md, §4.1.2 "Modal Coordinates and Energy Mode by Mode" (line ~285–288)
Text: "Fermi, Pasta and Ulam (1955) added a weak nonlinearity to such a chain … That surprise opened the field of nonlinear lattices, which [Chapter 6](06-coupled-systems.md) takes up."
Problem: Chapter 6 does not take up nonlinear lattices or the FPU problem. It treats two two-variable systems (Lotka–Volterra and Van der Pol); no chain, no FPU, no energy sharing among modes appears anywhere in it (grep for Fermi/FPU/lattice in 06-coupled-systems.md finds nothing). The forward reference promises content the book does not contain.
Fix: "That surprise opened the field of nonlinear lattices. This book does not follow it further; [Chapter 6](06-coupled-systems.md) takes the first step, to two coupled nonlinear variables." (or drop the clause and leave FPU as a pointer to the literature).
Verified: read all of Chapter 6; grep over the book.

## 06-coupled-systems.md

### A-10  [math] [severity: error] [confidence: high]
File: 06-coupled-systems.md, §6.2.2 "Amplitude Dependence of the Period" (line ~332)
Text: "A = πR² + 2 · (1/12) · πR⁴/4 + O(R⁶) = 2πE + (π/3)E² + O(E³),"
Problem: With R² = 2E, the R⁴ term is 2·(1/12)·π(2E)²/4 = πE²/6, not (π/3)E². The stated area also contradicts the next line: T = dA/dE of 2πE + (π/3)E² is 2π(1 + E/3), not the 2π(1 + E/6) that follows (and that Examples 6.7–6.8 confirm). Exercise 6.8's own bookkeeping, T = 2π[1 + 2a₂E + …] with a₂ = 1/12, requires the E² coefficient of A to be 2πa₂ = π/6.
Fix: "A = πR² + 2 · (1/12) · πR⁴/4 + O(R⁶) = 2πE + (π/6)E² + O(E³),"
Verified: algebra (πR⁴/24 with R⁴ = 4E²); series inversion of e^u − u − 1 = w²/2 rechecked with exact fractions (b = −1/6, c = 1/36, then −1/270, 1/4320); dA/dE consistency.

### A-11  [consistency] [severity: error] [confidence: high]
File: 03-ode-integrators.md, §3.4.2 "Adaptive Steps and Production Codes" (line ~1429–1432), against 06-coupled-systems.md opening, table and §6.2
Text (Ch. 3): "For the non-Hamiltonian systems of [Chapter 6](06-coupled-systems.md) and [Chapter 8](08-lorenz.md) there is no structure to preserve, and RK4 and its adaptive relatives remain the right tools."
Problem: Chapter 6 says the opposite for half of its material: "Lotka–Volterra is a Hamiltonian system in disguise … so leapfrog and its shadow Hamiltonian apply unchanged"; its comparison table lists the "natural integrator" for Lotka–Volterra as "leapfrog in logarithmic variables"; and Examples 6.6, 6.9, 6.10 show leapfrog beating RK4 over long runs precisely because it preserves that structure. The Introduction also says LV is "Hamiltonian" in log variables. Only Van der Pol (and Lorenz) lack structure.
Fix (Ch. 3): "For the dissipative systems of [Chapter 6](06-coupled-systems.md) (Van der Pol) and [Chapter 8](08-lorenz.md) there is no such structure to preserve, and RK4 and its adaptive relatives remain the right tools; Chapter 6's Lotka–Volterra model, by contrast, turns out to be Hamiltonian in logarithmic variables, and leapfrog wins there."
Verified: read §3.4.2 and §6.1–6.2, Examples 6.6/6.9/6.10.

### A-12  [language] grouped, 06-coupled-systems.md
- Exercise 6.5 answer (line ~273): "For `h = 0.1`, `y_n = 11 + 10⁻⁹` already gives `x_{n+1} = −10⁻¹⁰`." → the factor is `1 + h − hy_n = −10⁻¹⁰`, so "gives `x_{n+1} = −10⁻¹⁰ x_n`".

## 07-logistic-map.md

### A-13  [language] grouped, 07-logistic-map.md
- Line ~347–348: the paragraph ending "…is reproduced to the last bit." is followed directly by "#### Newton's Method and the Extrapolated Guess" with no blank line. It renders in CommonMark, but every other heading in the book is preceded by a blank line; insert one.

(No mathematical or numerical errors found. Rechecked: f²(x) − x factorization, μ₂ = 4 + 2r − r², R₁ cubic and factorization, Example 7.5 multipliers, Exercise 7.1 interval, Exercise 7.2 (131.1), Example 7.9 hand derivative, extrapolated Newton guess 3.5666236, |s₂|/s₁² ≈ 124, δ₂…δ₃, Aitken identity, the 2.4e-9 spacing and Exercise 7.9 (4.95 doublings), d₁ = (√5 − 1)/4, Exercise 7.13 (α = −1 − √3), Example 7.21 (−34.1, −3.95), conjugacy and telescoping, invariant-density bin masses (0.20483, 0.0641), 387/431, Example 7.25 (K + 1 = 55), Exercise 7.18–7.19. Main.c bifurcation parameters agree with §7.1.2.)

## 08-lorenz.md

### A-14  [citation] [severity: imprecise] [confidence: medium]
File: 08-lorenz.md, §8.4.1 (line ~773) and Further reading
Text: "This is **transient chaos**, or preturbulence (Kaplan and Yorke 1979; Yorke and Yorke 1979)."
Problem: The only Kaplan–Yorke 1979 entry in the reading list is "Chaotic behavior of multidimensional difference equations", Lecture Notes in Mathematics 730 — the paper that introduced the Kaplan–Yorke dimension (correctly cited in §8.3.3). The term "preturbulence" comes from a different 1979 paper: J. L. Kaplan and J. A. Yorke, "Preturbulence: a regime observed in a fluid flow model of Lorenz", Communications in Mathematical Physics 67 (1979). Since the PDF auto-links "Kaplan and Yorke 1979" to the bibliography, the preturbulence citation resolves to the dimension paper.
Fix: add "- J. L. Kaplan and J. A. Yorke, *Preturbulence: a regime observed in a fluid flow model of Lorenz*, Communications in Mathematical Physics, 1979." to Further reading and make the two in-text citations distinguishable (e.g. "Kaplan and Yorke (1979a/1979b)", or cite only Yorke and Yorke (1979) for preturbulence).
Verified: read both citation sites and the reading list; title/venue of the preturbulence paper from memory (medium confidence on the exact volume, high that it is a different paper).

### A-15  [consistency] [severity: imprecise] [confidence: high]
File: 08-lorenz.md, Exercise 8.18 (line ~557–561)
Text: "What `ε` minimizes the error of the central difference in Example 8.13? Take `u ≈ 2.2×10⁻¹⁶`." … "`ε ~ u^{1/3} = 6.06×10⁻⁶`"
Problem: Chapter 1 and the Introduction define the unit roundoff `u = ε/2 = 2⁻⁵³ ≈ 1.11×10⁻¹⁶` and machine epsilon `ε = 2⁻⁵² ≈ 2.22×10⁻¹⁶`. Here `u` is given the value of ε (and `ε` is reused for the finite-difference offset), so 6.06e-6 is actually `(2⁻⁵²)^{1/3}`. A reader who uses the book's `u` gets 4.8e-6.
Fix: "Take the round-off level as machine epsilon, `2.2×10⁻¹⁶`." and in the answer "at offset `~(2.2×10⁻¹⁶)^{1/3} = 6.06×10⁻⁶`" (or use `u = 1.1×10⁻¹⁶` and `4.8×10⁻⁶`; either way "near optimal" for 10⁻⁶ stands). Consider renaming the offset (e.g. `η`) to avoid the clash with machine epsilon.
Verified: (2.2204e-16)^{1/3} = 6.057e-6; (1.11e-16)^{1/3} = 4.81e-6; definitions in §1.1.1.

(Everything else checked: C± and the cubic, ρ_H = 470/19, Exercise 8.4 Lyapunov function, the bounding-function derivative, all four exact time-average identities and Example 8.6 (1761 − 1680), Exercise 8.7 bounds, Exercise 8.9 (0.0037), butterfly rates 0.77 and 20.3, e^{22.5} ≈ 60, Exercise 8.13 (0.4467), Lyapunov time 1.104 vs lobe period 0.616, Exercise 8.15 (0.027), the 2.4 time-unit QR horizon, Kaplan–Yorke 2.0620/2.0621, Exercise 8.22 (259.5), Exercises 8.25–8.27, μ₂μ₃ = 1.435e-7.)

## 09-information-theory.md

(No errors found. Rechecked: 1.75-question average; H(0.5,0.3,0.2) and grouping; two-dice entropy 3.2744; repetition-code error 0.028; Example 9.4 rows and Exercise 9.6; D(fair‖90/10), D(90/10‖fair); Example 9.6 — the "exactly twice" claim is exact, D(0.1‖0.5) + D(0.5‖0.9) = 0.8 ln 3 = ½·0.8 ln 9; Exercise 9.11 (2.625, 0.875); Sanov quadratic 0.02 vs 0.020136; Exercise 9.12 (0.082283, 1.84e-36, prefactor 0.048, 8.8e-38); Gaussian KL closed form both directions; Exercise 9.15 (e^{−1.5π²} = 3.7e-7); Example 9.11 bookkeeping (0.231059, 0.110944, 0.120115); Exercise 9.17 (0.493069); ladder π and −ln π₅ = 4.035, λ₂² = 0.7462; Exercise 9.20 S_eq = 1.3307; Example 9.17 symbol words; Example 9.18 noise 0.0078 and 2.4σ; Lorenz 1.3 bits/unit time; Miller–Madow values in Examples 9.16, 9.19, 9.20; Example 9.21 floors 3.00e-5 and 1.923e-3, 2nD = 84.7, χ² std 11.2; Exercises 9.26, 9.28.)

## 10-ising.md

### A-16  [cross-ref] [severity: imprecise] [confidence: medium]
File: 07-logistic-map.md, chapter opening (line ~7), §7.3.1 (line ~589) and §7.3.2 (line ~656), all pointing at 10-ising.md
Text: "Feigenbaum's renormalization uses the same mathematics as the Ising model's critical exponents in [Chapter 10]"; "much as dimension and symmetry label the classes of critical phenomena in [Chapter 10]"; "the single relevant direction plays the role of `T − T_c` in [Chapter 10]".
Problem: Chapter 10 never mentions renormalization, universality classes, relevant directions, or dimension/symmetry as labels of a class (grep for renormal/universal/Wilson in 10-ising.md finds nothing). Its critical exponents (α = 0, β = 1/8, ν = 1, z) come from Onsager's and Yang's exact solutions and from finite-size scaling, not from an RG fixed point. A reader who follows these callbacks will not find what they promise; the first one also overstates the connection ("uses the same mathematics").
Fix: point the reader to Chapter 10 only for what it contains, e.g. line 7: "Feigenbaum's renormalization is the one-dimensional prototype of the renormalization-group theory of critical points, whose exponents [Chapter 10](10-ising.md) meets for the Ising model."; line 589: "…much as dimension and symmetry label the universality classes of critical phenomena (the Ising exponents of [Chapter 10](10-ising.md) are those of one such class)."; line 656 can stay if "in Chapter 10" is changed to "for the Ising model of Chapter 10, whose finite-size scaling uses `T − T_c` the same way (§10.3.3)".
Verified: read all of Chapter 10; grep.

### A-17  [consistency] [severity: imprecise] [confidence: high]
File: 10-ising.md, §10.1.2 "Cancellation in ⟨E²⟩ − ⟨E⟩²" (line ~173) and Example 10.5 discussion (line ~189)
Text: "the relative rounding error of their difference is about `κε`, with `ε` the unit roundoff and `κ = ⟨E²⟩/Var(E)`"; "In single precision (`ε ≈ 6×10⁻⁸`)"
Problem: Chapter 1 (and the Introduction's notation section, which says "every later chapter quotes its errors in these units") reserves `ε` for machine epsilon (2⁻⁵² in double, 2⁻²³ ≈ 1.2×10⁻⁷ in single) and calls the unit roundoff `u` (2⁻⁵³; 2⁻²⁴ ≈ 6×10⁻⁸ in single). Here `ε` denotes the unit roundoff, so "ε ≈ 6×10⁻⁸" contradicts Exercise 1.2's `ε_float = 2⁻²³ ≈ 1.19×10⁻⁷`. Together with A-15 (Chapter 8 writes `u ≈ 2.2×10⁻¹⁶`) the two symbols are used in both meanings across the book.
Fix: "about `κu`, with `u` the unit roundoff" and "In single precision (`u = 2⁻²⁴ ≈ 6×10⁻⁸`)". (Optionally note that this κ, ⟨E²⟩/Var, is half the ≈ 2⟨x⟩²/Var of §1.5.2's subtraction condition number, which is why the measured errors sit near κu.)
Verified: §1.1.1 definitions, Exercise 1.2 answer; 2⁻²⁴ = 5.96e-8.

(Numbers checked: Example 10.1 binomial; Exercise 10.1 bound; g(E) hand counts and n₄ = 24, n₆ = 128 (Exercise 10.11); Exercise 10.4 (2.8809e-5); Example 10.6 λ₂ = −e^{−1} and 3.319e-5; Example 10.8 (3 − 2√2); duality algebra and Exercise 10.10; Onsager u(2.0) = −1.745565, u(3.0) = −0.817310, u(T_c) = −√2, 8K_c²/π = 0.4945; Exercise 10.12 amplitude 4.9858, M(0.99T_c) = 0.6859; Example 10.15 differences 0.031/0.081; Exercise 10.13 error 0.017; Example 10.16 scaled shifts and slope 0.552; Binder U = 2/(3N); Exercise 10.15 (2.297); Example 10.19 σ-ratios; Example 10.20 predictions 8.7%/14.9%; Exercise 10.16 coth formula; Example 10.21 τ and Arrhenius ratio 0.256; Exercises 10.18–10.19, 10.22–10.23.)

## 11-quantum-stationary.md

### A-18  [numbers] [severity: error] [confidence: high]
File: 11-quantum-stationary.md, Exercise 11.27 answer (line ~856)
Text: "For the step, spectral convergence is lost. Build an FD or FEM grid with about 20 points per wavelength at level 200 (Exercise 11.10)…" (the question asks for all 200 levels to `10⁻³`)
Problem: By the chapter's own `θ²/12` law (§11.2.2, Exercise 11.10), 20 points per wavelength gives a relative error of `(2π/20)²/12 = 8.2×10⁻³`, eight times the 10⁻³ target; Exercise 11.10 itself derived ≈18 points for 1%, not 0.1%. For 10⁻³ one needs `θ = √0.012 = 0.110`, i.e. `2π/θ ≈ 57` points per wavelength — about three times as many, roughly 5700 points across a box holding level 200's 100 wavelengths. (If "10⁻³" is meant as an absolute error on levels of size ~2×10⁵, the requirement is far stricter still.)
Fix: "…with about 60 points per wavelength at level 200 (`θ²/12 = 10⁻³` gives `θ ≈ 0.11`; compare the 18 points for 1% of Exercise 11.10), roughly 6000 grid points, and use Sturm bisection…" (and state in the question that 10⁻³ is a relative accuracy).
Verified: Python: θ for θ²/12 = 1e-3 is 0.1095 → 57.4 points per wavelength; at 20 ppw the exact lattice error 1 − (sin(θ/2)/(θ/2))² = 8.2e-3.

(Everything else checked: Example 11.1 unit 0.0762 eV and Exercise 11.1 (1.128 eV, 1099 nm); Example 11.2 percentages; Example 11.3 relative errors = −k²π²h²/12; the oscillator correction −h²(2n² + 2n + 1)/32 via ⟨p⁴⟩ and Exercise 11.19's spacing and second difference; Exercises 11.4, 11.6, 11.8; the 1/360 coefficient of the lattice expansion; the polygon ratio; Example 11.8 (11.1 levels, ratio 0.4133); FEM eigenvalues and Exercise 11.11; the (h/12)tridiag(1, 10, 1) average; Numerov's −h⁶ψ⁽⁶⁾/240 (Exercise 11.13) and the sign of the local error; stability limit h²k = 6 and |r| = 1.2335; phase error φ⁵/480 from the φ⁶/288 vs φ⁶/720 coefficients; Exercises 11.16, 11.17; Example 11.15 (317, 25h²/32); first-order λ⟨x⁴⟩ values of Exercise 11.20; Richardson 3.500000003526 (Exercise 11.21); pivot ↔ node identity; Bohr–Sommerfeld for oscillator and box; Example 11.18 (C₄ = 0.247, 313 vs 14143 points); DVR diagonal π²/(6h²); Exercise 11.25 (S = 4a²/3, e^{20/3} = 786, ratio 446, FD error 1.25e-3); Exercise 11.26 slopes 6.7 and 8.5.)

## 12-quantum-dynamics.md

### A-19  [consistency] [severity: imprecise] [confidence: high]
File: 02-linear-algebra.md, §2.1.1 (line ~29), against 12-quantum-dynamics.md §12.2.2 and Exercise 12.10
Text (Ch. 2): "The factorization does not depend on `b`, so inverse iteration below and the Crank–Nicolson propagator of [Chapter 12](12-quantum-dynamics.md) factor once and solve many times."
Problem: Chapter 12 says the opposite about the course's propagator: the Thomas code quoted in §12.2.2 (from `demo_quantum_dynamics`) recomputes `c′_i` and `m_i` on every one of the 4000 steps, and Exercise 12.10 ("`main.c` recomputes `c′_i` every step … describe the saving") presents factoring once as an improvement the reader can make. main.c lines ~971–985 confirm the factorization is inside the time loop.
Fix (Ch. 2): "…so inverse iteration below factors once and solves many times, and so could the Crank–Nicolson propagator of [Chapter 12](12-quantum-dynamics.md), whose matrix never changes (Exercise 12.10)."
Verified: read main.c's CN loop and §12.2.2/Exercise 12.10.

### A-20  [language] grouped, 12-quantum-dynamics.md
- §12.1.2 after Example 12.3 (line ~137): "and `2^{106} ≈ 10³²` doublings bring that to order one: 106 steps" → "and 106 doublings, a factor `2^{106} ≈ 10³²`, bring that to order one: 106 steps" (as written, 10³² is called the number of doublings).
- Line ~343–344: the paragraph ending "…left of it (`R`)." is followed on the next line by "**Example 12.8** (main.c's tunnelling run)." with no blank line, so the example heading is rendered as the last sentence of the previous paragraph. Insert a blank line.
- Line ~477–478: the comparison table is followed directly by "### 12.3.1 Strang Splitting…" with no blank line; insert one (every other heading has it).
- Example 12.8: the bold title says "main.c's tunnelling run" while the program's header line reads "main.c's tunneling run" (and Example 12.19's output "main.c tunneling setup"). The rest of the book's prose uses "tunnelling"; either align the program string (requires a ch12.c change in a later phase) or accept the mismatch knowingly.

(Everything else checked: Example 12.1 (E₁ = π²/(2·80.1²), 0.33%, 0.67%); the qp-oscillator form of the Schrödinger equation; CN discrete hopping formula cos²(2N arctan(JΔt/2)); Exercises 12.1–12.3; Euler (1.0001)²⁰⁰⁰ = 1.2214; RK4 |R|² and the 0.01414 limit; the "no explicit RK is unitary" argument; Exercises 12.4–12.6 (2.4e-11, 2.8e-11, leapfrog roots); Cayley factor at EΔt = 1 (0.6 − 0.8i, −0.927295) and at 100; the −2 arctan series and 1 − 3(EΔt)²/20; Exercises 12.8, 12.9 (0.8187); Thomas dominance (1.030776 vs 0.25); Exercise 12.11; ⟨H⟩ = 2.0239645 and 0.36%; v_CN and Exercise 12.14 (0.39 → ×1.156); Example 12.11 width √26; Exercise 12.16, 12.17 (493.5, π²/4); BCH coefficients and the Dirac-rule match with Ch. 3; oscillator commutators and H̃; Exercise 12.20 (1.000417 vs 1.000416); barrier formula derivation, T(1) = 0.210771, T(3) = 0.754588, E = V₀ limit, resonances 6.9348/21.7392 and T(13.1033) = 0.993174; Exercise 12.23 (8.2560e-4 vs 8.2594e-4); Exercise 12.24; Example 12.17 second-order estimate 0.5041; Exercise 12.27 (e^{−8}); 11-point inclusive barrier (also checked in floating point); the lattice recursion and amplitude extraction; Example 12.20 ratios; Exercise 12.30 (−0.415, −0.0207).)

### A-21  [language] grouped, 10-ising.md
- After Example 10.10 (line ~394): "Both agree with the exact value within their errors." The Glauber run is 2.1σ off (its own output says "+2.1 sigma"), and the next paragraph has to argue why that is acceptable. Suggest "Both agree with the exact value to within about two standard errors."
