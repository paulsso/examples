# Proofreader C — findings

## Summary

Files read in full in the assigned order (07, 08, 09, 10, 11, 12, 01, 02, 03, 04, 05, 06, 00), plus site/BOOKS.md; THEORY.md and DOCUMENTATION.md skimmed. All 12 example programs were compiled and run (all exit 0); numbers were checked by hand or with throwaway scripts in proof/C-work/.

Counts (24 entries):
- 1 Mathematics/physics: 4 (C-1, C-16, C-21, C-22)
- 2 Numbers: 7 (C-2, C-3, C-7, C-10, C-11, C-17, C-18)
- 3 Cross-references/callbacks: 4 (C-9, C-13, C-15, C-20)
- 4 Consistency: 3 (C-6, C-8, C-23)
- 5 Citations: 1 (C-5)
- 6 Language/format: 5 grouped entries (C-4, C-12, C-14, C-19, C-24)

By severity (categories 1–5): error 5 (C-5, C-15, C-16, C-21, C-22); imprecise 13; typo 1 (C-11). Language entries are typos/format.
By confidence (categories 1–5): high 14, medium 5, low 0.

Five most serious:
1. C-22 (ch06 §6.2.3 + Ex 6.9): RK4's invariant drift is claimed to be O(t h⁴) from a sign-definite O(h⁵) per-step defect. Measured on the chapter's own setup it is O(t h⁵) (ratio ≈ 31 per halving), as Chapter 3 (h⁵/72 per unit time, Ex 3.15) and Chapter 5 (Ex 5.3, factor 32) already say: a cross-chapter contradiction.
2. C-21 (ch06 §6.2.2): area expansion A = 2πE + (π/3)E² should be (π/6)E²; as written it gives T = 2π(1 + E/3), contradicting the next line and Example 6.8.
3. C-15 (ch04 §4.1.2): "nonlinear lattices, which Chapter 6 takes up" — Chapter 6 never treats FPU or nonlinear lattices.
4. C-16 (ch04 Example 4.20): the explanation of the flop shortfall ("the first sweep skips the zeros") is wrong; rotation counts are exactly sweeps × N(N−1)/2 and the shortfall is exactly (N−1)/N.
5. C-5 (ch08 §8.4.1): "preturbulence (Kaplan and Yorke 1979)" resolves to the Kaplan–Yorke dimension paper (LNM 730); the preturbulence paper (Commun. Math. Phys. 1979) is missing from Further reading.

## Chapter 07 — The Logistic Map

### C-1  [1 math/physics] [severity: imprecise] [confidence: high]
File: 07-logistic-map.md, §7.1.1, Exercise 7.2 answer (line ~106)
Text: "Iterating takes 132 steps, one more than the estimate, because the quadratic term slows the start."
Problem: The explanation is wrong. With the purely linear model, 1e-3·0.9^131 = 1.013e-9 > 1e-9 and 1e-3·0.9^132 = 9.12e-10, so the linear estimate of 131.1 already means 132 whole steps. The quadratic term `−2.9eₙ²` alternates between helping and hurting (the error alternates in sign) and does not change the count: starting from +1e-3 or −1e-3 both take 132 steps.
Fix: "Iterating takes 132 steps: the estimate 131.1 rounded up to a whole number of steps; the quadratic term, which alternately helps and hurts because the error changes sign, makes no difference to the count."
Verified: script (pure linear count 132; full logistic iteration from x*±1e-3 gives 132 both ways); program output "r = 2.9: 132 iterations".

### C-2  [2 numbers] [severity: imprecise] [confidence: high]
File: 07-logistic-map.md, §7.2.1, Example 7.10 (lines ~354–362)
Text: "guess = R_{n−1} + (R_{n−1} − R_{n−2}) / δ_{n−1}, where δ_{n−1} is the latest ratio of spacings" … "extrapolated guess 3.566623590"
Problem: With δ₃ = 4.680771 the formula gives 3.566621576. The quoted guess 3.566623590 comes from `ch07.c` line 380, which divides by the rounded constant 4.68, not by δ₃. (`feigenbaum_table` does use δ_{n−1}.) Harmless to the conclusion, but the printed guess does not follow from the formula stated just above it.
Fix: in the Example 7.10 sentence add "(the program uses `δ₃ ≈ 4.68`)" after "Find `R₄` from the extrapolated guess", or say "with `δ_{n−1}` rounded to 4.68".
Verified: hand computation 3.554640862769 + 0.056079163441/4.680771 = 3.5666216; 0.056079163441/4.68 = 0.0119827 → 3.5666236; code read.

### C-3  [2 numbers] [severity: imprecise] [confidence: medium]
File: 07-logistic-map.md, §7.2.2, Exercise 7.9 answer (line ~501)
Text: "so long double should hold until `n ≈ 18`. That fits Example 7.13."
Problem: Example 7.13 shows the long-double δ₁₇ = 4.669216, already 1.4×10⁻⁵ off, i.e. the same 10⁻⁵ level that the answer uses to define "degraded" for double at n = 13. The data show a gain of about four doublings, not five, so "holds until 18" is not what the table shows.
Fix: "so long double should degrade about five levels later, near `n ≈ 17–18`; in Example 7.13 the long-double δ₁₇ is off by 1.4×10⁻⁵, about four levels later than double, consistent with the estimate given the noisy threshold."
Verified: read Example 7.13 table (δ₁₃ double off 1.1e-5, δ₁₇ long double off 1.4e-5).

### C-4  [6 language] Chapter 07
- Line ~347–348: the paragraph ending "…is reproduced to the last bit." is followed directly by "#### Newton's Method and the Extrapolated Guess" with no blank line. Insert a blank line before the heading.

## Chapter 08 — The Lorenz System

### C-5  [5 citation] [severity: error] [confidence: medium]
File: 08-lorenz.md, §8.4.1 intro (line ~773) and Further reading (line ~881)
Text: "This is **transient chaos**, or preturbulence (Kaplan and Yorke 1979; Yorke and Yorke 1979)."
Problem: The only Kaplan–Yorke 1979 entry in the bibliography is *Chaotic behavior of multidimensional difference equations*, Lecture Notes in Mathematics 730 — the paper that introduced the Kaplan–Yorke dimension (correctly cited at §8.3.3). Preturbulence was introduced in a different paper: J. L. Kaplan and J. A. Yorke, *Preturbulence: a regime observed in a fluid flow model of Lorenz*, Communications in Mathematical Physics 67, 1979. Because author–year citations resolve automatically, this "Kaplan and Yorke 1979" links to the dimension paper.
Fix: add "- J. L. Kaplan and J. A. Yorke, *Preturbulence: a regime observed in a fluid flow model of Lorenz*, Communications in Mathematical Physics, 1979." to Further reading (or drop "Kaplan and Yorke 1979;" from the §8.4.1 sentence and keep Yorke and Yorke 1979 alone).
Verified: read both citation sites and the bibliography; the preturbulence title/venue is from memory (confident about the paper's existence and title, venue CMP 67 (1979) 93–108).

### C-6  [4 consistency] [severity: imprecise] [confidence: high]
File: 08-lorenz.md, §8.3.1, Exercise 8.18 (lines ~557–561)
Text: "Take `u ≈ 2.2×10⁻¹⁶`." … "at `ε ~ u^{1/3} = 6.06×10⁻⁶`"
Problem: Everywhere else (00-introduction "Notation and conventions", §1.1.1) `u = ε/2 = 2⁻⁵³ ≈ 1.11×10⁻¹⁶`; 2.2×10⁻¹⁶ is machine epsilon `ε`, not `u`. With the book's `u`, `u^{1/3} = 4.8×10⁻⁶`. Conclusion (10⁻⁶ near optimal) unchanged.
Fix: "Take `u ≈ 1.1×10⁻¹⁶`." and "at `ε ~ u^{1/3} ≈ 4.8×10⁻⁶`".
Verified: grep of all `u ≈` / `u =` definitions; (1.11e-16)^(1/3) = 4.81e-6.

### C-7  [2 numbers] [severity: imprecise] [confidence: high]
File: 08-lorenz.md, §8.4.2, after Example 8.24 (line ~854)
Text: "The other two multipliers give `−1.2069` and `−12.4598`, within `10⁻³` of the QR spectrum"
Problem: −1.2069 vs the QR value −1.2082 differ by 1.3×10⁻³, not within 10⁻³.
Fix: "within about `10⁻³` of the QR spectrum" (or "within `1.5×10⁻³`").
Verified: subtraction from Example 8.23/8.24 outputs.

## Chapter 09 — Information Theory

No findings. Checked by hand or script: all example numbers (H₂, BSC table, KL coin values, Pinsker, triangle example — exactly 2×, Sanov rate and prefactor, Exercise 9.12 refined tail vs exact binomial = 1.004, Gaussian KL both directions, Poisson-summation ratio, two-level free energy bookkeeping, ladder chain eigenvalues and entropy monotonicity for Exercise 9.20, 4-cycle block entropies, Miller–Madow and Wilks floors, Example 9.21 2nD = 84.7), and callbacks to §1.1.2, §7.4.2, §7.4.3, §8.2.3, Chapter 4 mass-weighted matrix, `logistic_entropy_rate` word count (200,001).

## Chapter 10 — The 2D Ising Model

### C-8  [4 consistency] [severity: imprecise] [confidence: high]
File: 10-ising.md, §10.1.2 "Cancellation in ⟨E²⟩ − ⟨E⟩²" (lines ~173 and ~189)
Text: "about `κε`, with `ε` the unit roundoff" … "In single precision (`ε ≈ 6×10⁻⁸`)"
Problem: The book defines `ε` as machine epsilon (gap at 1) and `u = ε/2` as the unit roundoff (Introduction "Notation and conventions"; §1.1.1). Here `ε` is called the unit roundoff, and the single-precision value 6×10⁻⁸ = 2⁻²⁴ is `u`, not `ε` (single-precision `ε` = 1.19×10⁻⁷).
Fix: "about `κu`, with `u` the unit roundoff" and "In single precision (`u ≈ 6×10⁻⁸`)".
Verified: §1.1.1 line 78 and Introduction line 436 definitions; 2⁻²⁴ = 5.96e-8.

### C-9  [3 callback] [severity: imprecise] [confidence: high]
File: 10-ising.md, §10.3.3 "Rounding and Shifting of the Peak" (line ~591)
Text: "where a grid of spacing `h` cannot represent waves shorter than `h`"
Problem: §1.3.2 (line ~501) says the grid cannot carry a wave shorter than *two* spacings (`kh = π`, the sampling theorem). The callback misstates it.
Fix: "cannot represent waves shorter than `2h`"
Verified: read §1.3.2 spectral-view paragraph.

### C-10  [2 numbers] [severity: imprecise] [confidence: high]
File: 10-ising.md, §10.2.2, after Example 10.10 (line ~394)
Text: "Both agree with the exact value within their errors."
Problem: The Glauber run is +2.1σ from the exact value, outside its error bar; the next paragraph then argues that 2σ is unremarkable. The sentence contradicts the printed output.
Fix: "Both agree with the exact value to within about two standard errors."
Verified: (−1.37255 + 1.379116)/0.00318 = 2.06.

## Chapter 11 — Quantum Stationary States

No findings. Checked: Example 11.1 unit (0.0762 eV), λ = 1099 nm, lattice expansion and the `1/360`, `1/720` coefficients, polygon ratio, FEM eigenvalues and expansion, Numerov local error `−h⁶ψ⁽⁶⁾/240` sign convention vs Example 11.11, `c` expansion and `φ⁵/480`, stability limit and max|r| = 1.2335, FD oscillator perturbation formula `h²(2n²+2n+1)/32`, Example 11.15 orders/ratio, Richardson 3.5000000035, Bohr–Sommerfeld half-disc, pivot/node identity, Example 11.18 point counts, DVR diagonal integral, double-well action `4a²/3` and ratio 786, DVR slopes 6.8/8.5; callbacks to §1.3.2 (Example 1.15), Examples 2.14, 2.22, 2.23, 4.7, 4.8, 5.6, 5.18, Exercise 1.11.

## Chapter 12 — Quantum Dynamics

### C-11  [2 numbers] [severity: typo] [confidence: high]
File: 12-quantum-dynamics.md, §12.2.3, Exercise 12.14 answer (line ~451)
Text: "the slowdown is `1/1.01 = 0.9901`, giving `20 v(k₀) × 0.0098 ≈ 0.39`"
Problem: The fractional slowdown is 1 − 1/1.01 = 0.0099, not 0.0098 (the sentence itself just printed 0.9901). 20 × 1.98669 × 0.0099 = 0.393.
Fix: "`20 v(k₀) × 0.0099 ≈ 0.39`"
Verified: arithmetic.

### C-12  [6 language] Chapter 12
- Line ~137: "and `2^{106} ≈ 10³²` doublings bring that to order one" says 10³² doublings. → "and 106 doublings, a factor `2^{106} ≈ 10³²`, bring that to order one".
- Lines ~343–344: the paragraph ending "…and left of it (`R`)." runs straight into "**Example 12.8** (main.c's tunnelling run)." with no blank line, so the example label is rendered inside the previous paragraph. Insert a blank line.
- Lines ~477–478: the comparison table's last row is followed directly by "### 12.3.1 Strang Splitting…" with no blank line. Insert a blank line.

## Chapter 01 — Floating Point and Finite Differences

No findings. Checked: 0.1 significand arithmetic (10M − 2⁵⁶ = 4), ulp table, Sterbenz proof and Exercise 1.6, Example 1.8 bound, quadratic-root value, forward/central/Richardson expansions and the −1/480 coefficient, optimal-step formulas (h*, E*, general (p+1)p^{−p/(p+1)} law and Example 1.18 rows), averaged model constants 0.8068/0.5181, Exercise 1.15 (48666 ulps), five-point stencil symbol and (kh)⁴/30, summation bounds and ulp count 1383191, Welford M₂ values, variance condition numbers; callbacks to §3.3.1 (Richardson Jacobian, 5×10⁻⁴), §5.2.2 (t += dt), Chapter 8 Exercise 8.18.

## Chapter 02 — Linear Algebra

### C-13  [3 callback / 4 consistency] [severity: imprecise] [confidence: medium]
File: 02-linear-algebra.md, chapter opening (line ~5)
Text: "[Chapter 1] showed that each floating-point operation commits a relative error of about `ε = 2⁻⁵² ≈ 2.2×10⁻¹⁶`."
Problem: Chapter 1 (§1.1.2, the standard model) showed the per-operation relative error is at most `u = 2⁻⁵³ ≈ 1.1×10⁻¹⁶`, and explicitly separates `ε` (gap) from `u` (worst rounding error). The callback attributes the bound to `ε`, a factor 2 too large, contradicting the definitions it points back to. (The rest of Chapter 2 legitimately quotes errors in units of `ε`, e.g. "2.44 eps"; only this attribution is wrong.)
Fix: "showed that each floating-point operation commits a relative error of at most `u = 2⁻⁵³ ≈ 1.1×10⁻¹⁶`, half the machine epsilon `ε = 2⁻⁵²`."
Verified: read §1.1.1 line 78 and §1.1.2 line 129.

### C-14  [6 language/format] Chapter 02
- Further reading (lines ~870–880): every journal-article entry uses the form `"Title", *Journal*, Year` (title in quotes, journal in italics), whereas site/BOOKS.md and every other chapter use `*Title*, Journal, Year`. Change e.g. `J. H. Wilkinson, "Error analysis of direct methods of matrix inversion", *Journal of the ACM*, 1961.` → `J. H. Wilkinson, *Error analysis of direct methods of matrix inversion*, Journal of the ACM, 1961.` (same for Rigal–Gaches, Jacobi, Henrici, Demmel–Veselić).

## Chapter 03 — ODE Integrators

No findings. Checked: course energy numbers (e^{4π}, (1+h²)ⁿ, (1 − h⁶/72)ⁿ), Euler global-error series (re-derived 1 − 11h/12 + 7h²/8), |R(ih)|² algebra, Verlet matrix, det, trace, θ expansion and |λ| at h = 2.01, Exercise 3.8/3.10/3.11/3.12 numbers, symplectic-Euler invariant and its 0.05263 bound (verified MᵀQM = Q), Exercise 3.14, Poisson brackets for the pendulum, Lie-bracket identity [D_F, D_G] = D_{{G,F}} via Jacobi, oscillator shadow vs BCH (1 + h²/6), H − H₀ = −(h²/8)(1 − q²), Exercise 3.20/3.21, Yoshida weights and 4.4048, Kepler ratios (21×, 9×, v_p/v_a = 4), Exercise 3.15 orders; callbacks to §1.3.1/§1.3.2/§1.5.1 and §2.3.2/§2.4.1.

## Chapter 04 — Normal Modes

### C-15  [3 callback] [severity: error] [confidence: high]
File: 04-normal-modes.md, §4.1.2 "Modal Coordinates and Energy Mode by Mode" (line ~285–288)
Text: "Fermi, Pasta and Ulam (1955) added a weak nonlinearity to such a chain … That surprise opened the field of nonlinear lattices, which [Chapter 6](06-coupled-systems.md) takes up."
Problem: Chapter 6 is about two-dimensional flows (Lotka–Volterra, Van der Pol, Floquet multipliers). It never mentions Fermi–Pasta–Ulam, nonlinear lattices or energy sharing between modes (grep for Fermi/Pasta/FPU/lattice in 06-coupled-systems.md: no hits). No chapter of the book takes up nonlinear lattices.
Fix: "That surprise opened the field of nonlinear lattices, which lies beyond this book; [Chapter 5](05-pendulum.md) takes the first step past linearity with a single nonlinear oscillator." (or simply end the sentence at "nonlinear lattices.")
Verified: grep of 06-coupled-systems.md and the ch06 heading list.

### C-16  [1 math] [severity: error] [confidence: high]
File: 04-normal-modes.md, §4.4.3, after Example 4.20 (line ~1433–1435)
Text: "The flop count falls slightly short of `6N³` per sweep because the first sweep skips the zeros of the tridiagonal matrix."
Problem: The printed rotation counts are exactly sweeps × N(N − 1)/2 (270 = 6·45, 1330 = 7·190, 7020 = 9·780, 31600 = 10·3160), so no rotation is skipped. The shortfall is just that a sweep has N(N − 1)/2 pairs, not N²/2: 12N·N(N − 1)/2 = 6N²(N − 1), which reproduces the printed flop column exactly (e.g. 6·100·9·6 = 32,400).
Fix: "The flop count falls short of `6N³` per sweep by exactly the factor `(N − 1)/N`, because a sweep visits `N(N − 1)/2` pairs, not `N²/2`."
Verified: arithmetic on all four rows of Example 4.20.

### C-17  [2 numbers] [severity: imprecise] [confidence: high]
File: 04-normal-modes.md, §4.4.3 "Counting Jacobi's Work" (line ~1411–1413)
Text: "Each updated element costs 4 multiplications and 2 additions, so a rotation costs `12N` flops."
Problem: A rotation updates 4N elements (two rows, two columns). At 6 flops per element that would be 24N. The 4 multiplications and 2 additions are the cost of updating a *pair* of elements, (a, b) ↦ (ca − sb, sa + cb); 2N pairs × 6 = 12N.
Fix: "Each updated pair of entries, `(a_pj, a_qj) ↦ (c a_pj − s a_qj, s a_pj + c a_qj)`, costs 4 multiplications and 2 additions, so a rotation costs `12N` flops."
Verified: count.

### C-18  [2 numbers] [severity: imprecise] [confidence: high]
File: 04-normal-modes.md, §4.1.2, Exercise 4.3 answer (line ~455–457)
Text: "`h = 1.04` is unstable. The growth factor per step is barely above 1, but after 2000 steps the displacement reaches about `10¹⁶⁴`."
Problem: At h = 1.04, hω_max = 2.0091, and the larger root of λ² − (2 − h²ω²)λ + 1 = 0 has modulus 1.2104: 21% growth per step, not "barely above 1". (Near the threshold the growth factor rises like the square root of the excess, so even a 0.5% excess in h gives 21%.) The quoted 10¹⁶⁴ itself is consistent with 1.21²⁰⁰⁰ ≈ 10¹⁶⁶.
Fix: "The growth factor per step is already 1.21, although `h` exceeds `h_crit` by only 0.5%; after 2000 steps the displacement reaches about `10¹⁶⁴`."
Verified: script (|λ| = 1.21044).

### C-19  [6 language/format] Chapter 04
- Further reading: journal-article entries (Van Hove, Su–Schrieffer–Heeger, Cooley–Tukey, Strang, Demmel–Veselić) use `"Title", *Journal*` instead of the book's `*Title*, Journal` form (same issue as C-14).

## Chapter 05 — The Nonlinear Pendulum

### C-20  [3 callback] [severity: imprecise] [confidence: medium]
File: 05-pendulum.md, §5.1.1, Exercise 5.3 answer (line ~107)
Text: "A fourth-order method suggests an RK4 drift `∝ h⁴`, a factor of 16, but the measured factor is 32, i.e. `h⁵`: evidently the leading-order error term produces no net drift over this closed orbit, and the drift comes from the next order."
Problem: The `h⁵` drift rate is not a surprise to be explained "evidently … over this closed orbit": Chapter 3 derived it. §3.2.1 showed that the per-step energy error of an order-p method on the oscillator is `O(h^{p+2})` when `p + 1` is odd (RK4: `|R(ih)|² − 1 = −h⁶/72`), i.e. a drift of `h⁵/72` per unit time (§3.2.2), and Exercise 3.15 measured the same `h⁶` area defect per step on this pendulum. The leading `h⁵` local error term is energy-neutral at every step, not only after averaging over an orbit.
Fix: "… but the measured factor is 32, i.e. `h⁵`, as [§3.2.1](03-ode-integrators.md#321-the-amplification-factor) predicts: the per-step energy error of RK4 is `O(h⁶)`, one order below its local error, so the drift per unit time is `O(h⁵)` (compare Exercise 3.15). Measure exponents; do not assume them."
Verified: read §3.2.1 (lines ~499–508), §3.2.2 line ~609, Exercise 3.15; program output "RK4 drift ratio 32.03".

## Chapter 06 — Coupled Nonlinear Systems

### C-21  [1 math] [severity: error] [confidence: high]
File: 06-coupled-systems.md, §6.2.2 "Amplitude Dependence of the Period" (line ~332)
Text: "A = πR² + 2 · (1/12) · πR⁴/4 + O(R⁶) = 2πE + (π/3)E² + O(E³),"
Problem: With R² = 2E, 2·(1/12)·πR⁴/4 = πR⁴/24 = π(4E²)/24 = (π/6)E², not (π/3)E². With (π/3)E² the next line would give T = dA/dE = 2π(1 + E/3), contradicting the stated (and measured, Example 6.8: (T/2π − 1)/E → 0.1667) T = 2π(1 + E/6). Exercise 6.8's own bookkeeping (R⁴ term = 2πa₂E² with a₂ = 1/12) also gives π/6.
Fix: "= 2πE + (π/6)E² + O(E³),"
Verified: algebra (∬_disk w_q² = πR⁴/4; R⁴ = 4E²), cross-checked against T = dA/dE and Example 6.8.

### C-22  [1 math / 4 consistency] [severity: error] [confidence: high]
File: 06-coupled-systems.md, §6.2.3 "Shadow Hamiltonians and Coherent Error Accumulation" (line ~400) and Exercise 6.9 answer (line ~425)
Text: "RK4 conserves no modified invariant. Its `O(h⁵)` defect per step has a definite sign along a given orbit family, so the defects add coherently: after `t/h` steps the drift is `O(t h⁴)`, linear in time." / Exercise 6.9: "error ≈ steps × defect `∝ t h⁴`."
Problem: The secular RK4 drift on Lotka–Volterra scales as `t h⁵`, not `t h⁴`. Re-running Example 6.10's setup (RK4 in (q, p) from (0, ln 2), which reproduces the printed −1.579e-3, −3.139e-3, −6.202e-3 at h = 0.2) at h = 0.1 gives −5.03e-5, −1.00e-4, −2.00e-4: ratio 31.1–31.4 ≈ 2⁵ (in (x, y) variables, h = 0.2/0.1/0.05: ratios 32–33). The `h⁵` part of each step's energy defect does not keep one sign; it averages out over a cycle (leaving a bounded O(h⁴) wobble), and the coherent part is O(h⁶) per step. This is also what Chapter 3 (§3.2.1–3.2.2: RK4 loses energy at `h⁵/72` per unit time; Exercise 3.15: area defect `h⁶` per step) and Chapter 5 (Exercise 5.3: measured drift factor 32 per halving) say, so Chapter 6 contradicts both.
Fix (line ~400): "RK4 conserves no modified invariant. The `O(h⁵)` part of its per-step defect averages out over each cycle, leaving only a bounded `O(h⁴)` wobble, but the next part, `O(h⁶)` per step, has a definite sign along a given orbit family, so it adds coherently: after `t/h` steps the drift is `O(t h⁵)`, linear in time (compare §3.2.2 and Exercise 5.3)."
Fix (Exercise 6.9): "… so they add coherently: error ≈ steps × defect `∝ t h⁵` (halving `h` divides the drift by about 32). …" and change the question's "even though the drift per step is `O(h⁵)`" to "even though the defect per step is tiny".
Verified: scripts /tmp/claude-0/-home-user-examples/2a3683c9-fe3b-5e96-a15d-1c49fc604855/scratchpad/proof/C-work/lv_rk4qp.py and lv_rk4.py; read §3.2.1/§3.2.2 and Exercise 5.3.

## Introduction (00-introduction.md)

### C-23  [4 consistency] [severity: imprecise] [confidence: medium]
File: 00-introduction.md, "Dependencies between chapters" table (lines ~276–289) and reading paths (line ~298)
Text: rows "| 4 Normal modes | 2 | 11, 12 |", "| 8 Lorenz | 3, 7, (2) | 9 |", "| 12 Quantum dynamics | 3, 11, (2) | (none) |"; "with Chapter 3 needed only for the comparison with Verlet in Chapter 12"
Problem: The table contradicts itself and the chapters. (a) Row 4 says Chapter 4 is used by 12, but row 12 does not list 4 (Chapter 12 builds on the lattice dispersion of Chapter 4 throughout). (b) Row 6 says Chapter 6 is used by 8, but row 8 does not list 6 (Chapter 8 calls back §6.1.1, §6.1.2, §6.4.1, §6.4.2 repeatedly). (c) Row 4 lists only Chapter 2, but Chapter 4 itself says it "draws on each of the three before it", and its §4.1.2 (Verlet mode by mode, Examples 4.4–4.5) depends on §3.2.2; row 3's "used by" likewise omits 4. (d) Chapter 10's opening says it uses "the symmetric eigenproblems of Chapter 2" (§10.4.2), but row 10 lists only 1, (9). (e) Chapter 12's §12.1.2 is built on the stability analysis of §3.2.1, not only a Verlet comparison.
Fix: row 3 → `| 3 ODE integrators | 1 | 4, 5, 6, 8, 12 |`; row 4 → `| 4 Normal modes | 2, 3, (1) | 11, 12 |`; row 6 → `| 6 Coupled systems | 3, (5) | 8 |` (unchanged) and row 8 → `| 8 Lorenz | 3, 7, (2), (6) | 9 |`; row 10 → `| 10 Ising model | 1, (2), (9) | (none) |`; row 12 → `| 12 Quantum dynamics | 3, 4, 11, (2) | (none) |`; reading path → "with Chapter 3 needed for the stability analysis and the comparison with Verlet in Chapter 12."
Verified: read each chapter's opening and the callbacks listed.

### C-24  [6 language] Introduction
- Line ~342: "a call such as `example("3.4", "Verlet's shadow energy")`" — Example 3.4 in the book is "Global order on the pendulum"; Verlet's shadow energy is Example 3.14. Use a real pair, e.g. `example("3.14", "Verlet's exact shadow energy on the oscillator")`, to avoid a misleading cross-reference.

