# Quantum Field Dynamics: Path Integrals, Renormalization and the Renormalization Group — Documentation

> Companion text: [THEORY.md](THEORY.md) — the derivations behind each
> chapter, worked examples whose every number is checked by
> [`theory_examples.py`](theory_examples.py), exercises with answers, and
> the places where a naive calculation fails.

A second course in quantum field theory, about how fields behave across
scales. Its thread is one object, the generating functional, read three
ways: as a quantum amplitude (Chapters 1 and 3), as a statistical
partition function (Chapters 2, 7 and 12), and as a flow of couplings with
scale (Chapters 4–6 and 10). Each is computed first on a lattice or in
zero dimensions, where everything can be checked exactly, and only then
stated in the continuum. Natural units ħ = c = 1 throughout. Euclidean
conventions (metric δ_μν, propagator 1/(p² + m²)) are used from Chapter 2
on, and stated where they matter.

The course is light on programming. Each chapter has a Jupyter notebook in
[`notebooks/`](notebooks/) that *shows* what THEORY.md derives: plots,
parameter sweeps and a short "try this" at the end. All the computation
lives in one module, [`qfd.py`](qfd.py), which the notebooks import and
which `theory_examples.py` checks. A number quoted in THEORY.md or below
comes from a function of `qfd.py` and is checked by `make theory`. The
notebooks add pictures, not new numbers.

```bash
make deps     # python3 -m pip install -r requirements.txt (NumPy, SciPy, matplotlib, Jupyter)
make run      # execute all 12 notebooks into out/ (needs Jupyter)
make theory   # THEORY.md's worked examples, self-checking: 257 / 257 checks, NumPy and SciPy only
make clean    # remove out/ and caches
```

Open a notebook with `jupyter lab notebooks/` (or any notebook viewer).
The notebooks are committed without outputs. `make run` writes the
executed copies, figures included, to `out/`. Every Monte Carlo run is
seeded, so the output is the same on every run.

---

## Table of Contents

1. [Path Integrals for Fields](#chapter-1--path-integrals-for-fields)
2. [Euclidean Field Theory and Statistical Mechanics](#chapter-2--euclidean-field-theory-and-statistical-mechanics)
3. [Perturbation Theory from the Generating Functional](#chapter-3--perturbation-theory-from-the-generating-functional)
4. [Loops, Divergences and Regularization](#chapter-4--loops-divergences-and-regularization)
5. [Renormalization of φ⁴ Theory](#chapter-5--renormalization-of-φ⁴-theory)
6. [The Renormalization Group](#chapter-6--the-renormalization-group)
7. [Critical Phenomena and Universality](#chapter-7--critical-phenomena-and-universality)
8. [The Effective Potential and Symmetry Breaking](#chapter-8--the-effective-potential-and-symmetry-breaking)
9. [Gauge Theories, Ghosts and BRST](#chapter-9--gauge-theories-ghosts-and-brst)
10. [Asymptotic Freedom and Running in QCD](#chapter-10--asymptotic-freedom-and-running-in-qcd)
11. [Anomalies, Instantons and Topology](#chapter-11--anomalies-instantons-and-topology)
12. [Lattice Field Theory](#chapter-12--lattice-field-theory)
13. [The shared core](#the-shared-core)

---

## Chapter 1 — Path Integrals for Fields

**Notebook:** [notebooks/ch01-path-integrals.ipynb](notebooks/ch01-path-integrals.ipynb).
It checks the N-dimensional Gaussian integral by brute force on a grid
(an equal-weight sum, which converges exponentially), counts Wick's pairings,
compares Berezin integrals of random non-symmetric matrices with det A,
inverts the kernel of the free field on an 8×8 lattice against the
momentum sum, and plots one mode of the Minkowski path integral spiralling
towards its value only as 2/L.

### `gaussian_integral_closed(a_matrix, source=None)`

The closed form ∫dᴺx exp(−½xᵀAx + Jᵀx) = (2π)^{N/2}(det A)^{−1/2}exp(½JᵀA⁻¹J)
for a symmetric positive-definite A (dimensionless; raises `ValueError`
otherwise). For the worked example's A = [[2, 0.5, 0], [0.5, 1.5, 0.3],
[0, 0.3, 1]] and J = (0.3, −0.2, 0.5) it returns 12.21475627
(det A = 2.57).

### `gaussian_integral_grid(a_matrix, source=None, half_width=10.0, points=61)`

The same integral by an equal-weight sum (weight h per node, equivalent
to the trapezoid rule here, since the endpoints are negligible) on a
tensor-product grid of `points` nodes per axis on
[−half_width, half_width]^N (fine for N ≤ 3).
Returns `(Z, mean, second)` with `mean[i] = ⟨x_i⟩` and
`second[i, j] = ⟨x_i x_j⟩` under the normalized weight. A must be
symmetric (`ValueError` otherwise, like `gaussian_integral_closed`):
xᵀAx sees only (A + Aᵀ)/2, so a non-symmetric A would silently be
integrated as its symmetric part. On the 61³ grid it
reproduces 12.21475627, ⟨x⟩ = A⁻¹J and the covariance A⁻¹ to 10⁻¹⁰.

### `gaussian_moment_grid(a_matrix, powers, half_width=10.0, points=61)`

⟨Π_i x_i^{powers[i]}⟩ under exp(−½xᵀAx) on the same grid. The four-point
moment ⟨x₁²x₂²⟩ = 0.50265712 equals G₁₁G₂₂ + 2G₁₂², the sum over the three
Wick pairings.

### `wick_pairings(n)`

All perfect matchings of the labels 0 … n − 1 (empty for odd n): the
terms of Wick's theorem. There are (n − 1)!! of them: 3 for n = 4, 105 for
n = 8.

### `free_field_kernel(shape, mass, spacing=1.0)`

The dense matrix A of the free scalar lattice action S = ½φᵀAφ on a
periodic hypercubic lattice, A = a^{d−2}(−Δ_lat + m²a²), with d =
`len(shape)`; mass in inverse length, spacing a in length. Its inverse is
the propagator. On an 8×8 lattice with m = 0.5: G(0,0) = 0.38550119,
G(1,0) = 0.15959501, G(4,4) = 0.02737348, and two unit sources at (0,0)
and (3,0) give W = ln Z[J]/Z[0] = 0.43565355 = G(0) + G(3,0). Chapter 2
uses it in one dimension.

### `lattice_propagator_fourier(shape, mass)`

The same propagator from momentum space, G(x) = (1/V)Σ_p e^{ip·x}/(m² + p̂²)
with p̂² = Σ_μ 4 sin²(p_μ/2), by an inverse FFT; lattice units (a = 1).
Returns an array of the lattice's shape. It equals a row of
`inv(free_field_kernel(...))` to 10⁻¹².

### `Grassmann(terms=None)`

An element of a finite Grassmann algebra: a dict from sorted tuples of
generator indices (monomials θ_{i1}θ_{i2}…) to coefficients, with signs
from counting inversions. `Grassmann.generator(i)` and
`Grassmann.scalar(c)` build elements. `+`, `−` and `*` follow the
algebra (θ_iθ_j = −θ_jθ_i, θ_i² = 0). `.exp()` sums the series, which
stops because the element is nilpotent. `.integrate(i)` is the Berezin
integral ∫dθ_i acting from the left, and `.body()` returns the scalar
part.

### `berezin(expr, measure)`

∫dθ_{measure[0]} dθ_{measure[1]} … expr, the rightmost differential acting
first.

### `grassmann_gaussian(a_matrix, insert=None)`

∫Π_i dθ̄_i dθ_i X exp(−θ̄ᵀAθ) for N complex pairs, by explicit algebra.
With X = 1 the result is det A, to the power +1, not −½. One pair with
a = 1.7 gives 1.7, A = [[2, 1], [0.5, 3]] gives 5.5, and three pairs give
9.86. A need not be symmetric. With `insert=(i, j)`, X = θ_iθ̄_j, and
dividing by det A gives the propagator: ⟨θ₁θ̄₂⟩ = (A⁻¹)₁₂ = −0.18181818.

### `grassmann_pfaffian(a_antisym)`

∫dθ_N … dθ₁ exp(½θᵀAθ) for N real generators and antisymmetric A: the
Pfaffian, with Pf(A)² = det A. The worked example's four generators give
Pf = a₁₂a₃₄ − a₁₃a₂₄ + a₁₄a₂₃ = 8.

### `fresnel_truncated(half_width, eps=0.0)`

I(L) = ∫_{−L}^{L} exp((i − ε)x²/2) dx, one mode of the Minkowski path
integral with Feynman damping ε ≥ 0, via the complex error function.
Undamped, |I(L) − √(2π)e^{iπ/4}| ≈ 2/L: 0.39848 at L = 5, 0.19995 at
L = 10, 0.10000 at L = 20. With ε = 0.01, I(1000) = √(2π/(ε − i)) =
1.781249 + 1.763526i.

Theory: [THEORY.md, Chapter 1](THEORY.md#chapter-1--path-integrals-for-fields).

---

## Chapter 2 — Euclidean Field Theory and Statistical Mechanics

**Notebook:** [notebooks/ch02-euclidean-lattice.ipynb](notebooks/ch02-euclidean-lattice.ipynb).
It compares the inverted 1D lattice kernel with the closed-form propagator
and the continuum, reads the mass off the correlator as an effective mass,
plots the O(a²) shift of the lattice mass m̂/a from the bare m, diagonalizes
the transfer matrix (eigenvalues and oscillator eigenfunctions), follows
the free energy −ln Z/β down to the zero-point energy ω/2, and, as a
"try this", the correlation length of the 1D Ising chain.

### `lattice_mass(mass, spacing)`

The dimensionless lattice mass m̂ of the 1D (or zero-momentum) free field,
cosh m̂ = 1 + m²a²/2, i.e. m̂ = 2 arcsinh(ma/2). The measured mass is
m̂/a ≠ m. For m = 1, a = 0.5: m̂ = 0.49493292 and m̂/a = 0.98986585, so the
correlation length is ξ = a/m̂ = 1.010238 instead of 1/m. Vectorized.

### `lattice_propagator_1d(n, mass, spacing, sites=None)`

The closed-form two-point function ⟨φ_nφ₀⟩ of the 1D Euclidean lattice
field in physical units: a e^{−m̂|n|}/(2 sinh m̂) on the infinite lattice,
a cosh(m̂(N/2 − n))/(2 sinh m̂ sinh(Nm̂/2)) on N periodic sites. For m = 1,
a = 0.5, N = 64: G = 0.48507125 at x = 0 (continuum 0.5) and 0.00925193 at
x = 4 (continuum 0.00915782).

### `effective_mass(correlator, spacing=1.0)`

m_eff(n) = ln(G(n)/G(n+1))/a, one element shorter than the correlator.
For the free field it is 0.98986585 = m̂/a at every n = 0 … 4.

### `gaussian_transfer_matrix(mass, spacing, phi_max=10.0, points=201)`

The transfer matrix T(φ, φ') = exp(−¼M²φ² − ½(φ − φ')² − ¼M²φ'²), M = ma,
in lattice-field units (φ_lat = φ/√a), on a uniform grid of `points` field
values with the equal weight h (equivalent to the trapezoid rule here,
since the endpoints are negligible). Returns `(T, phi)`. Its eigenvalues are
λ_k = √(2π)e^{−m̂(k+½)}: for m = 1, a = 0.5, λ_k/√(2π) = 0.78077641,
0.47597051, 0.29015724, 0.17688327, and ln(λ₀/λ₁) = m̂. So
T/√(2π) = e^{−aH} with H an oscillator of frequency ω = m̂/a.

### `lattice_log_partition_1d(sites, mass, spacing)`

ln Z of the periodic 1D free field with the measure Π dφ_n/√(2π), as
−½ ln det(−Δ_lat + m²a²) (through `free_field_kernel`). For N = 16, m = 1,
a = 0.5 it is −3.95909953, equal to Tr T^N and to the thermal oscillator
−ln(2 sinh(βω/2)) at β = 8. The free energy −ln Z/β = 0.49488744 is
already close to ω/2 = 0.49493292.

### `ising_chain_correlation_length(coupling)`

ξ (in sites) of the 1D Ising chain at K = J/(k_BT), from the eigenvalues
2 cosh K and 2 sinh K of its 2×2 transfer matrix: ξ = 1/ln coth K =
1.2954428 at K = 0.5. Finite at every K: no phase transition in 1D.
Chapter 7's `ising_chain_xi_closed_form` gives the same ξ in closed form.

Theory: [THEORY.md, Chapter 2](THEORY.md#chapter-2--euclidean-field-theory-and-statistical-mechanics).

---

## Chapter 3 — Perturbation Theory from the Generating Functional

**Notebook:** [notebooks/ch03-generating-functional.ipynb](notebooks/ch03-generating-functional.ipynb).
In zero dimensions, it prints the exact coefficients of W, G₂, G₄, Γ⁽²⁾ and
Γ⁽⁴⁾, compares W(λ) with its truncated series, performs the Legendre
transform at shrinking ħ to watch (Γ − S)/ħ approach the one-loop term
½ ln S'', checks Γ'' = 1/W'', and plots the error of the partial sums of
Z(λ) against the order: an asymptotic series, best truncated near
N* ≈ 3/(2λ).

### `zero_dim_action(x, lam)`

S(x) = x²/2 + λx⁴/4!, the Euclidean action of zero-dimensional φ⁴ with
m = 1. Vectorized in x.

### `zero_dim_w(lam, source=0.0, hbar=1.0, moment=0, points=4001)`

W(J) = ħ ln Z(J) with Z(J) = ∫dx/√(2πħ) exp(−[S(x) − Jx]/ħ), by the
trapezoid rule on ±40√ħ around the saddle (dimensionless; Z = 1 at λ = 0).
With `moment=k` it returns ⟨x^k⟩_J instead. At λ = 1, Z = e^W =
0.9189189059, the Bessel closed form √(3/(2πλ))e^{3/(4λ)}K_{1/4}(3/(4λ)).

### `zero_dim_effective_action(phi, lam, hbar=1.0)`

The 1PI effective action Γ(φ) = Jφ − W(J), with J found by root-finding on
⟨x⟩_J = φ. Returns `(Γ, J)`. At φ = λ = 1, S = 0.54166667, the one-loop
term ½ ln S'' = 0.20273255 and the two-loop coefficient 5/162 = 0.03086420.
Γ = 0.56225511 at ħ = 0.1 and 0.54420566 at ħ = 0.0125, and Richardson
extrapolation recovers 5/162 to 2 × 10⁻⁵.

### `zero_dim_series(order=2)`

Exact perturbative coefficients (`Fraction`s) by expanding e^{−λx⁴/24}
under the Gaussian with ⟨x^{2k}⟩₀ = (2k − 1)!!. Returns a dict of lists
[c₀, …, c_order] for `'Z'`, `'W'`, `'G2'`, `'G4'`, `'Gamma2'`, `'Gamma4'`.
To λ²: W = −λ/8 + λ²/12, G₂ = 1 − λ/2 + 2λ²/3, G₄ = −λ + 7λ²/2,
Γ⁽²⁾ = 1 + λ/2 − 5λ²/12, Γ⁽⁴⁾ = λ − 3λ²/2, the symmetry-factor sums of the
diagram table. The λ³ coefficient of W is −11/96.

### `zero_dim_partial_sums(lam, nmax)`

The partial sums Z_N(λ) = Σ_{n≤N}(−λ/24)ⁿ(4n − 1)!!/n!, N = 0 … nmax. At
λ = 1 the best is N = 1, 0.8750, 4.8% below Z. At λ = 0.2 the best is N = 7
(0.97786016 against 0.97791537). At λ = 0.1 the best is N = 15, with an
error of 2 × 10⁻⁸, and the series diverges beyond.

Theory: [THEORY.md, Chapter 3](THEORY.md#chapter-3--perturbation-theory-from-the-generating-functional).

---

## Chapter 4 — Loops, Divergences and Regularization

**Notebook:** [notebooks/ch04-loops-regularization.ipynb](notebooks/ch04-loops-regularization.ipynb).
It plots the superficial degree of divergence of φ⁴ against the number of
vertices in d = 3, 4, 6 and the mass dimension of φⁿ couplings against d;
the dimensionally regularized master integral as a function of continuous
d, with radial quadrature where it converges and the pole at d = 4; the
cutoff and MS-bar bubbles a constant −1/(16π²) apart; the MS-bar bubble
against momentum; and the photon-mass integral that a cutoff makes grow
like Λ².

### `coupling_mass_dimension(dim, field_power)`

[g] = d − n(d − 2)/2 for the coupling of gφⁿ/n! in d dimensions, with
[φ] = (d − 2)/2. Renormalizable by power counting if [g] ≥ 0. For φ³, φ⁴,
φ⁶ in d = 4: 1, 0, −2; φ⁶ in d = 3 and φ³ in d = 6: 0; φ⁸ in d = 2: 2.
Chapter 6's `operator_coupling_dimension(n, k, d)` extends it to operators
with k derivatives.

### `superficial_degree(dim, external, vertices, field_power=4)`

D = d − (d − 2)E/2 − [g]V. For φ⁴ in d = 4 this is D = 4 − E at every
order (2 for E = 2, 0 for E = 4). In d = 3 it falls with V, and in d = 6 it
grows. The worked example checks it against D = dL − 2I from the topology.

### `loop_integral_dimreg(dim, power, delta)`

The Euclidean master integral ∫d^dk/(2π)^d (k² + Δ)^{−n} =
Γ(n − d/2)Δ^{d/2−n}/((4π)^{d/2}Γ(n)), analytic in d, with poles where
n − d/2 = 0, −1, … Δ in mass², the result in mass^{d−2n}. Vectorized in d
and Δ. With Δ = 1.3: 0.06121344 (d = 2, n = 2), 0.03489703 (d = 3, n = 2),
0.040483493 (d = 3.5, n = 2). Near d = 4, (4 − d)I(d, 2) → 1/(8π²) =
0.01266515.

### `loop_integral_radial(dim, power, delta, cutoff=np.inf, numerator=0)`

The same integral by direct radial quadrature,
S_d/(2π)^d ∫₀^Λ dk k^{d−1+2·numerator}/(k² + Δ)ⁿ with S_d = 2π^{d/2}/Γ(d/2),
for any real d > 0. It agrees with the formula to 10⁻¹¹ wherever the
integral converges, and with a finite `cutoff` it regularizes it.

### `bubble_cutoff(cutoff, mass)`

The one-loop φ⁴ bubble at zero momentum with a hard cutoff,
[ln(1 + Λ²/m²) − Λ²/(Λ² + m²)]/(16π²): 0.02295572 at Λ = 10m, 0.08115518
at Λ = 1000m. Its difference from MS-bar at μ = Λ tends to −1/(16π²) =
−0.00633257.

### `bubble_msbar(p2, mass2, mu2)`

The MS-bar bubble at Euclidean p² ≥ 0, (1/16π²)∫₀¹dx ln(μ²/(m² + x(1−x)p²)),
by Feynman-parameter quadrature. 16π²B = −0.15204470 at p² = m² = μ², and
−0.49290096 at p² = 4m², μ = m, both equal to
ln(μ²/m²) + 2 − β ln((β + 1)/(β − 1)) with β = √(1 + 4m²/p²).
Chapter 5's `phi4_bubble_msbar(p2, m, mu)` is the same integral, written in
terms of m and μ.

### `feynman_parameter_integral(a, b)`

∫₀¹dx [xa + (1 − x)b]⁻², which Feynman's identity says is 1/(ab):
0.1 for a = 2, b = 5.

### `vacuum_polarization_zero(dim, mass, cutoff=np.inf)`

P = ∫d^dk/(2π)^d [(2/d)k²/(k² + m²)² − 1/(k² + m²)], the photon-mass
combination the Ward identity forces to vanish, by radial quadrature
(mass^{d−2}). Zero to 10⁻¹² for d = 0.8, 1.2, 1.5, where it converges with
no regulator. With a 4D cutoff it is −Λ⁴/(32π²(Λ² + m²)): −0.31349376 at
Λ = 10m, −31.65970392 at Λ = 100m.

### `G_FERMI_GEV2`

The Fermi constant from CODATA 2022, 1.1663787 × 10⁻⁵ GeV⁻², the classic
coupling of negative mass dimension: v = (√2 G_F)^{−1/2} = 246.22 GeV.

Theory: [THEORY.md, Chapter 4](THEORY.md#chapter-4--loops-divergences-and-regularization).

---

## Chapter 5 — Renormalization of φ⁴ Theory

**Notebook:** [notebooks/ch05-phi4-renormalization.ipynb](notebooks/ch05-phi4-renormalization.ipynb).
It plots the MS-bar finite part of the bubble for several μ with the
closed form −J(p²), the renormalized vertex Γ⁽⁴⁾ at the symmetric point
against q, the MOM β function from the vertex's slope (3λ²/16π² above the
mass, decoupling like q²/(6m²) below), and the scheme-independence test:
couplings that differ at O(λ²) and predictions that differ only at O(λ³).
Conventions: Euclidean, S_E = ∫[½(∂φ)² + ½m²φ² + (λ/4!)φ⁴]; masses, momenta
and scales share one unit; λ is dimensionless.

### `LOOP_16PI2`

16π², the one-loop factor of four dimensions.

### `phi4_beta_one_loop(lam, n_components=1)`

The one-loop β = μ dλ/dμ = (N + 8)λ²/(3·16π²) of (λ/4!)(φ²)² with N real
components: 3λ²/(16π²) for N = 1, and 1/(4π²) × λ² = 0.025330λ² for N = 4.

### `phi4_bubble_msbar(p2, m=1.0, mu=1.0)`

The MS-bar finite part B̄(p²) = −(1/16π²)∫₀¹dx ln[(m² + x(1−x)p²)/μ²], by
quadrature, vectorized over p² (it calls Chapter 4's
`bubble_msbar(p2, m², μ²)`). 16π²B̄ = −2.71646729 at p² = 100 and
−11.81554019 at p² = 10⁶ (m = μ = 1), equal to −J(p²) with
J = −2 + r ln((r + 1)/(r − 1)), r = √(1 + 4m²/p²).

### `phi4_vertex_one_loop(s, t, u, lam, m=1.0, mu=1.0)`

The renormalized 1PI four-point vertex at one loop in MS-bar,
Γ⁽⁴⁾ = λ − (λ²/2)[B̄(s) + B̄(t) + B̄(u)], with s, t, u the Euclidean squared
channel momenta. Dimensionless: the effective quartic coupling.

### `phi4_symmetric_vertex(q, lam, m=1.0, mu=1.0)`

Γ⁽⁴⁾ at the symmetric point s = t = u = q², which defines the MOM coupling
λ_MOM(q). With λ = 0.5, m = μ = 1: 0.52805854 at q = 1000 and 0.53135055 at
q = 2000. Their difference divided by λ² ln 2 is 0.01899743, the β
function's 3/(16π²) = 0.01899772 measured from two amplitudes.

### `phi4_mom_beta(lam, q, m=1.0)`

The mass-dependent β function of the MOM coupling,
q dΓ⁽⁴⁾/dq = (3λ²/16π²)∫₀¹dx x(1−x)q²/(m² + x(1−x)q²). Divided by λ² it is
0.00003160 at q = 0.1m (decoupling, ≈ (3/16π²)q²/(6m²)), 0.00264414 at
q = m (14% of the asymptotic value), 0.01727460 at q = 10m and 0.01899720
at q = 1000m.

### `phi4_msbar_from_mom(lam_mom, q_ref, m=1.0, mu=1.0)`

One-loop scheme conversion, λ = λ_MOM + (3/2)λ_MOM²B̄(q_ref²): the MS-bar
coupling at μ that reproduces a measured MOM coupling. λ_MOM(10) = 0.5
becomes λ_MS-bar(10) = 0.50448513. Predicting Γ⁽⁴⁾ at Q = 1000 from either
gives 0.52160771 (MOM) and 0.52191627 (MS-bar). The difference, O(λ³),
shrinks by 8.02 when λ is halved.

### `phi4_mom_prediction(lam_mom, q_ref, q, m=1.0)`

The one-loop prediction in the MOM scheme, Γ⁽⁴⁾(q) =
λ_MOM + (3/2)λ_MOM²[B̄(q_ref²) − B̄(q²)], in which μ cancels. From
λ_MOM(10) = 0.5 it gives 0.52160771 at q = 1000 (m = 1), the MOM side of
the comparison above. Vectorized over `lam_mom`.

Theory: [THEORY.md, Chapter 5](THEORY.md#chapter-5--renormalization-of-φ⁴-theory).

---

## Chapter 6 — The Renormalization Group

**Notebook:** [notebooks/ch06-renormalization-group.ipynb](notebooks/ch06-renormalization-group.ipynb).
It runs the one-loop coupling to its Landau pole for three starting values
(closed form against Runge–Kutta), compares one- and two-loop running from
λ₀ = 1, sets the fixed-order vertex beside the RG-improved one, shows how
little a fixed-order prediction depends on μ, and draws the infrared flow
of (r, u) in d = 4 − ε with its Gaussian and Wilson–Fisher fixed points,
followed by a table of relevant, marginal and irrelevant operators.
RG time t = ln(μ/μ₀); all couplings dimensionless.

### `phi4_beta_two_loop(lam)`

The two-loop MS-bar β of single-component λφ⁴/4!,
3λ²/(16π²) − (17/3)λ³/(16π²)². Its nontrivial zero is at
λ = 9·16π²/17 = 83.6014. At λ = 19.95 the two-loop term is already 24% of
the one-loop term.

### `phi4_running_coupling(t, lam0)`

The closed-form one-loop running λ(t) = λ₀/(1 − 3λ₀t/(16π²)). From λ₀ = 1:
1.234533 at t = 10, 2.325212 at t = 30, 19.95454 at t = 50, 82.51874 at
t = 52. Also the RG-improved vertex: λ(q) = 4.165085 at q/μ = e⁴⁰, where
the fixed-order vertex is 1.759909.

### `phi4_landau_pole(lam0)`

The RG time of the one-loop Landau pole, ln(μ_L/μ₀) = 16π²/(3λ₀):
52.637890 for λ₀ = 1 (μ_L/μ₀ = 7.2501 × 10²²) and 526.379 for λ₀ = 0.1.

### `phi4_flow_numeric(t_values, lam0, beta=None, rtol=1e-11, atol=1e-13)`

Integrates dλ/dt = β(λ) with DOP853 to the times `t_values`, which must
run monotonically away from 0 (increasing for t > 0, decreasing for t < 0);
`beta` defaults to the one-loop function. It matches the closed form to
10⁻⁸ relative. With `beta=phi4_beta_two_loop` from λ₀ = 1 it reaches only
λ = 23.8971 at the one-loop pole's t_L. Any one-coupling flow can be passed,
for instance the ε-dimensional u flow; negative times flow into the
infrared.

### `phi4_fixed_order_vertex(q_over_mu, lam_mu)`

The leading-log one-loop vertex of the massless theory at the symmetric
point, λ(μ) + (3λ(μ)²/16π²) ln(q/μ), with λ(μ) the MOM coupling Γ⁽⁴⁾(μ):
the first two terms of the leading-log series that `phi4_running_coupling`
sums. In MS-bar the massless vertex has an extra constant −3λ²/16π².

### `phi4_beta_epsilon(couplings, eps)`

The one-loop flow of (r, u) = (m²/μ², λμ^{−ε}) in d = 4 − ε:
μ dr/dμ = (−2 + u/16π²)r, μ du/dμ = −εu + 3u²/(16π²). Returns (β_r, β_u);
works elementwise on arrays (the notebook's stream plot).

### `phi4_wilson_fisher_point(eps)`

The nontrivial fixed point (r*, u*) = (0, 16π²ε/3): u*/(16π²) = 1/3 at
ε = 1.

### `rg_stability_matrix(beta, point, step=1e-6)`

M_ij = ∂β_i/∂g_j at a fixed point by central differences, and its
eigenvalues in ascending order. A negative eigenvalue −y is a relevant
direction with RG eigenvalue y. At the Wilson–Fisher point for ε = 1 the
eigenvalues are −1.666667 = −(2 − ε/3) and +1 = ε: one relevant direction,
so ν = 1/(2 − ε/3).

### `operator_coupling_dimension(n_fields, n_derivatives=0, d=4)`

[g] = d − n(d − 2)/2 − k for ∂ᵏφⁿ, i.e. Chapter 4's
`coupling_mass_dimension(d, n)` minus k. In d = 4: φ² has 2, φ⁴ 0, φ⁶ −2,
(∂φ)²φ² −2. In d = 3: φ⁴ has 1, φ⁶ 0. In d = 6, φ³ has 0.

### `operator_relevance(n_fields, n_derivatives=0, d=4)`

`'relevant'`, `'marginal'` or `'irrelevant'` by the sign of the coupling
dimension.

Theory: [THEORY.md, Chapter 6](THEORY.md#chapter-6--the-renormalization-group).

---

## Chapter 7 — Critical Phenomena and Universality

**Notebook:** [notebooks/ch07-critical-phenomena.ipynb](notebooks/ch07-critical-phenomena.ipynb).
It plots the Curie–Weiss and Onsager–Yang magnetizations and fits the
exponent β from each (½ and 1/8), iterates exact 1D decimation and the
Migdal–Kadanoff map as cobweb diagrams with the fixed point and Onsager's
K_c, and plots the ε-expansion of ν and η for N = 1, 2, 3 against the 3D
values, with ν = 1/y_t from Chapter 6's stability matrix. Monte Carlo
sampling of the 2D model is in
[computational-physics, Chapter 10](../computational-physics/THEORY.md#chapter-10--the-2d-ising-model).
Ising units: J = k_B = 1, K = J/(k_BT).

### `curie_weiss_magnetization(T, h=0.0, z=4, J=1.0)`

The mean-field magnetization, the root of m = tanh((zJm + h)/T) with the
sign of h (the positive branch at h = 0); T_c^MF = zJ = 4 on the square
lattice. Fits give β = 0.49999 and γ = 1.00000. χ(T = 4.1) = 10 =
1/(T − zJ). Vectorized over T.

### `onsager_tc(J=1.0)`

T_c = 2J/ln(1 + √2) = 2.2691853 J/k_B, the self-dual point sinh(2J/T_c) = 1.
The mean-field T_c is 1.7627 times higher.

### `onsager_magnetization(T, J=1.0)`

Yang's spontaneous magnetization (1 − sinh⁻⁴(2J/T))^{1/8} below T_c, 0
above. A log-log fit near T_c gives β = 0.12500.

### `ising_ring_partition(n_sites, K)`

Z of a periodic Ising chain from its transfer matrix,
(2 cosh K)^N + (2 sinh K)^N. Z₈(1) = 9160.438723.

### `ising_ring_partition_brute(n_sites, K)`

The same Z by summing all 2^N states: the check for small N.

### `decimate_chain(K)`

Exact b = 2 decimation of the chain, tanh K' = tanh² K, i.e.
K' = ½ ln cosh 2K. Returns `(K', A)` with A = 2√(cosh 2K) per removed spin,
so Z₈(K) = A⁴Z₄(K'). From K = 1: K' = 0.66250137, and the flow
1 → 0.6625 → 0.3501 → 0.1137 → 0.0128 → 0.0002 has no finite-T fixed point.

### `ising_chain_xi_closed_form(K)`

ξ = −1/ln tanh K in lattice spacings, the closed form of Chapter 2's
transfer-matrix `ising_chain_correlation_length`; it halves at each
decimation.
ξ(K = 2) = 27.296, below one spacing after 5 decimations.

### `migdal_kadanoff_2d(K, bond_moving_first=True)`

One b = 2 Migdal–Kadanoff step on the square lattice: K' = ½ ln cosh 4K
when bonds are moved first, K' = ln cosh 2K when decimating first.

### `rg_fixed_point_1d(recursion, bracket)`

The nontrivial fixed point K* = R(K*) in `bracket` and ν = ln 2/ln R'(K*)
for b = 2. Bond-moving first: K* = 0.304689 (T_c = 3.2820), ν = 1.3383.
Decimating first: K* = 0.609378 (T_c = 1.6410). The two are Kramers–Wannier
duals, bracketing Onsager's K_c = 0.440687, where ν = 1.

### `epsilon_expansion_exponents(eps, n_components=1, order=2)`

The O(N) Wilson–Fisher exponents in d = 4 − ε,
ν = ½ + (N+2)ε/(4(N+8)) + (N+2)(N²+23N+60)ε²/(8(N+8)³) and
η = (N+2)ε²/(2(N+8)²). Returns (ν, η); `order=1` keeps ν to O(ε) and η = 0.
At ε = 1, N = 1: ν = 0.583333 (O(ε)) and 0.626543 (O(ε²)),
η = 0.018519 = 1/54, against the 3D Ising ν = 0.6301, η = 0.0364. For
N = 2: ν = 0.6550, η = 0.0200.

### `phi4_anomalous_dimension(lam)`

The two-loop field anomalous dimension γ_φ = λ²/(12(16π²)²); at the
one-loop fixed point η = 2γ_φ(u*) = ε²/54.

### `log_log_slope(x, y)`

Least-squares slope of ln y against ln x: an exponent from data y ∝ x^slope.
The notebooks also use it to measure the λ² and λ³ scalings of Chapter 5.

Theory: [THEORY.md, Chapter 7](THEORY.md#chapter-7--critical-phenomena-and-universality).

---

## Chapter 8 — The Effective Potential and Symmetry Breaking

**Notebook:** [notebooks/ch08-effective-potential.ipynb](notebooks/ch08-effective-potential.ipynb).
It plots the one-loop Coleman–Weinberg term and its imaginary part where
m² < 0, breaks massless scalar QED radiatively (the potential in units of
its own minimum is the same curve for every λ, and m_S²/m_V² follows
3e²/(8π²) over a range of couplings), finds the Goldstone direction as a
zero eigenvalue of the Hessian, and compares the exact convex Γ of a
zero-dimensional double well with the classical potential, its convex
hull and the complex one-loop expansion. Natural units; fields and masses
in one unit, potentials in unit⁴.

### `cw_one_loop(m2, mu=1.0, c=1.5)`

The one-loop MS-bar contribution of one real bosonic degree of freedom,
V₁ = m⁴/(64π²)[ln(m²/μ²) − c], with c = 3/2 for scalars and fermions and
5/6 for gauge bosons. Multiply by the number of degrees of freedom,
negatively for fermions. Complex for m² < 0, with Im V₁ = m⁴/(64π) =
0.00497359 at m² = −1. Its third m²-derivative is regulator independent:
1/(32π²) = 0.00316629 at m² = 1.

### `scalar_qed_potential(phi, e, lam, mu=1.0)`

The one-loop potential of massless scalar QED for the radial field
φ = √2|Φ|: λφ⁴/4! + 3V₁(m_V² = e²φ², c = 5/6). Scalar loops (O(e⁸)) are
dropped. It depends on the components of Φ only through φ².

### `scalar_qed_masses(e, lam, mu=1.0)`

The minimum v (root of dV/dφ), m_S² = V''(v) by finite differences, and
m_V² = e²v². At the CODATA α (e = 0.302822) with λ = 3e⁴/(8π²):
v = 3.302269μ, m_V² = 1, m_S² = 3.484232 × 10⁻³, so
m_S²/m_V² = 3e²/(8π²) = 3α/(2π) and m_S/m_V = 0.05903. The ratio does not
depend on λ. At e = 1 it is 3/(8π²) = 0.037995.

### `potential_hessian(potential, x, step=1e-4)`

∂²V/∂φ_a∂φ_b by central differences, and its ascending eigenvalues (the
fluctuation masses²). At (v, 0) in scalar QED: 0 (the Goldstone direction)
and m_S². For an O(4)-symmetric potential at (v, 0, 0, 0): three zeros.

### `double_well_effective_action_0d(phi_c, n)`

The exact effective action of Z(J) = ∫dφ exp(−N s(φ) + Jφ),
s(φ) = −φ²/2 + φ⁴/4, by Legendre transform on a fine grid (|φ_c| < 1.5).
Returns (Γ/N, Γ''(φ_c)/N), with Γ'' = 1/W'' > 0: Γ is convex.
Γ''(0)/N = 0.959880, 0.114763 and 0.010104 for N = 1, 10 and 100, while the
classical s''(0) = −1. Γ(0)/N = −0.239708 at N = 100 and −0.247812 at
N = 1000, approaching the two-saddle Laplace estimate
−¼ − (ln 2 + ½ ln(π/N))/N.

### `double_well_one_loop_action_0d(phi, n)`

The loop expansion of the same Γ to one loop,
s(φ) + ½ ln(N s''(φ)/2π)/N. Complex where s'' = 3φ² − 1 < 0: at φ = 0,
N = 10 it is 0.023235 + 0.157080i, with Im Γ/N = π/(2N).

Theory: [THEORY.md, Chapter 8](THEORY.md#chapter-8--the-effective-potential-and-symmetry-breaking).

---

## Chapter 9 — Gauge Theories, Ghosts and BRST

**Notebook:** [notebooks/ch09-gauge-theories.ipynb](notebooks/ch09-gauge-theories.ipynb).
It lists the nonzero SU(3) structure constants from the Gell-Mann
matrices, maps which generators fail to commute, checks the Jacobi
identity for SU(2) … SU(6), plots C_F, C_A and T_F computed from the
matrices against (N² − 1)/(2N), N and ½, diagonalizes the quark–antiquark
colour factor, and gauge-fixes a two-variable model to show the Gribov
copies, the naive and corrected Faddeev–Popov determinants, and the
cancellation produced by the signed (ghost) determinant. Dimensionless
throughout.

### `gell_mann_matrices()`

The eight Gell-Mann matrices λ¹ … λ⁸, shape (8, 3, 3), standard order,
Tr(λᵃλᵇ) = 2δᵃᵇ.

### `sun_generators(n)`

The fundamental generators of SU(N), shape (N² − 1, N, N): the
generalized Gell-Mann matrices divided by 2, Tr(TᵃTᵇ) = ½δᵃᵇ (σ/2 for
N = 2). Order: for each pair j < k the symmetric then the antisymmetric
matrix, then the N − 1 diagonal ones. This is not the standard Gell-Mann
order: `sun_generators(3)` is `gell_mann_matrices()/2` permuted as
(λ¹, λ², λ⁴, λ⁵, λ⁶, λ⁷, λ³, λ⁸)/2, so traces, Casimirs and Σ(f^{abc})²
agree but individual f^{abc} entries carry different labels. For the
textbook f¹²³ = 1, f⁴⁵⁸ = √3/2 feed `gell_mann_matrices()/2` to
`structure_constants`.

### `structure_constants(generators)`

f^{abc} = −2i Tr([Tᵃ, Tᵇ]Tᶜ), real, shape (n, n, n). For SU(3):
f¹²³ = 1, f¹⁴⁷ = −f¹⁵⁶ = f²⁴⁶ = f²⁵⁷ = f³⁴⁵ = −f³⁶⁷ = ½,
f⁴⁵⁸ = f⁶⁷⁸ = √3/2, totally antisymmetric, with Σ(f^{abc})² = N(N² − 1) = 24.
For SU(2), f^{abc} = ε^{abc}.

### `jacobi_violation(f)`

max |f^{abe}f^{ecd} + f^{bce}f^{ead} + f^{cae}f^{ebd}|: below 10⁻¹⁴ for
genuine structure constants.

### `adjoint_generators(f)`

(T_A^a)_{bc} = −i f^{abc}, the adjoint representation in which the gluons
live.

### `quadratic_casimir(generators)`

C_R from Σ_a TᵃTᵃ = C_R·1. Fundamental: C_F = (N² − 1)/(2N) = 0.75, 4/3,
1.875, 2.4 for N = 2 … 5. Adjoint: C_A = N.

### `dynkin_index(generators)`

T_R from Tr(TᵃTᵇ) = T_R δᵃᵇ: T_F = ½ in the fundamental, T_A = N in the
adjoint.

### `gauge_orbit_model_action(r)`

S = (r² − 1)² for r = |x|, x ∈ ℝ²: a "gauge-invariant" action of the
two-variable model, whose gauge group SO(2) rotates x.

### `gauge_orbit_partition_function()`

Z = ∫d²x e^{−S} without gauge fixing, by 2D quadrature:
(π^{3/2}/2)(1 + erf 1) = 5.13038121.

### `gauge_fixed_partition_function(mode)`

Z with the gauge condition x₂ = 0 inserted à la Faddeev–Popov,
2π∫dx₁ Δ(x₁)e^{−S}. `"naive"`: Δ = |x₁|, which counts both Gribov copies
x₁ = ±r of each orbit and gives 10.26076242, twice Z. `"copies"`:
Δ = |x₁|/2, the true determinant, giving Z. `"signed"`: Δ = x₁, what a
ghost integral computes. The copies cancel and Z = 0, the lattice 0/0 in
miniature.

Theory: [THEORY.md, Chapter 9](THEORY.md#chapter-9--gauge-theories-ghosts-and-brst).

---

## Chapter 10 — Asymptotic Freedom and Running in QCD

**Notebook:** [notebooks/ch10-asymptotic-freedom.ipynb](notebooks/ch10-asymptotic-freedom.ipynb).
It builds β₀ from the Casimirs of Chapter 9 and plots it against n_f for
SU(2), SU(3), SU(4), runs α_s from M_Z to 1 GeV at one to four loops through
the quark thresholds (with the τ-decay range at m_τ), shows that Λ⁽⁵⁾ at one
and two loops does not depend on the starting scale, and sets the running
of 1/α in QED beside that of 1/α_s in QCD. Energies in GeV; α_s in MS-bar.
β-function convention, with a = α_s/4π:
da/d ln μ² = −β₀a² − β₁a³ − β₂a⁴ − β₃a⁵.

### `M_Z_GEV`, `ALPHA_S_MZ`, `M_CHARM_GEV`, `M_BOTTOM_GEV`, `M_TOP_GEV`, `M_TAU_GEV`, `M_MU_GEV`, `M_E_GEV`

The inputs: M_Z = 91.1876 GeV, α_s(M_Z) = 0.118, the thresholds
m_c(m_c) = 1.27 GeV, m_b(m_b) = 4.18 GeV and the top mass, and the charged
lepton masses from CODATA 2022 (m_τ = 1.7768 GeV).

### `qcd_beta0(n_f, n_c=3)`

β₀ = (11C_A − 4T_F n_f)/3 = (11n_c − 2n_f)/3: 9, 8.3333, 7.6667, 7 for
n_f = 3 … 6. It vanishes at n_f = 11n_c/2, which is 16.5 for QCD, 11 for
SU(2) and 22 for SU(4). Vectorized.

### `qcd_beta_coefficients(n_f)`

(β₀, β₁, β₂, β₃) of QCD in MS-bar, with β₁ = 102 − 38n_f/3 and the three-
and four-loop coefficients of Tarasov–Vladimirov–Zharkov and van
Ritbergen–Vermaseren–Larin. At n_f = 16, β₀ = 1/3 and β₁ = −302/3, so the
two-loop β function has the Banks–Zaks zero α* = −4πβ₀/β₁ = 0.04161.

### `alpha_s_one_loop(q, alpha_ref, q_ref, n_f)`

The closed-form one-loop running at fixed n_f,
1/α_s(Q) = 1/α_s(Q_ref) + (β₀/2π) ln(Q/Q_ref). Q in GeV; vectorized.

### `lambda_qcd_one_loop(alpha, q, n_f)`

Λ = Q exp(−2π/(β₀α_s(Q))), from α_s(Q) = 4π/(β₀ ln(Q²/Λ²)). Λ⁽⁵⁾ = 87.8 MeV
from any Q between 10 and 150 GeV. Λ⁽³⁾ = 142.5 MeV, the one-loop Landau
pole of three-flavour QCD.

### `lambda_qcd_two_loop(alpha, q, n_f)`

Λ defined by the exact two-loop relation
ln(Q²/Λ²) = 1/(β₀a) + (β₁/β₀²) ln(β₀²a/(β₀ + β₁a)). Λ⁽⁵⁾ = 211.9 MeV,
RG-invariant under two-loop running: a different definition of the same
scale, not a different scale.

### `n_flavours(q)`

The number of active flavours at Q (GeV): 3 below m_c, then 4, 5, and 6
above the top mass.

### `alpha_s_run(q, alpha_ref=ALPHA_S_MZ, q_ref=M_Z_GEV, loops=1)`

α_s(Q) by integrating the `loops`-loop β function (1 … 4) in ln μ² with
DOP853, changing n_f at the thresholds with α_s continuous there (exact at
one loop; the neglected matching step at three loops and beyond, of
relative size (11/72)(α_s/π)² at μ = m_q(m_q), is about 0.08% at m_b
and 0.2% at m_c).
Scalar or array Q in GeV. From α_s(M_Z) = 0.118:

| Q | 1 loop | 2 loops | 3 loops | 4 loops |
|---|---|---|---|---|
| m_b | 0.2122 | 0.2236 | 0.2243 | 0.2246 |
| m_τ | 0.2794 | 0.3133 | 0.3174 | 0.3191 |
| m_c | 0.3192 | 0.3743 | 0.3828 | 0.3868 |
| 1 GeV | 0.3583 | 0.4444 | 0.4627 | 0.4730 |

The four-loop α_s(m_τ) lies inside the τ-decay range 0.31–0.33. One loop is
more than 10% low.

### `qed_inverse_alpha_leptonic(q)`

Leading-logarithmic one-loop 1/α(Q) with only the three charged leptons
running from the on-shell α(0): 1/α − (2/3π)Σ_ℓ ln(Q/m_ℓ) above each
lepton mass. It falls from 137.036 to 132.200 at M_Z, with slope −2/π per
unit ln Q, against QCD's +23/(6π) for 1/α_s with five flavours. The full
one-loop lepton loops, with their non-logarithmic terms, give 132.73; the
hadronic vacuum polarization (not computable perturbatively; taken from
data) supplies the remaining ≈ 3.8 down to the measured 128.9. Vectorized.

Theory: [THEORY.md, Chapter 10](THEORY.md#chapter-10--asymptotic-freedom-and-running-in-qcd).

---

## Chapter 11 — Anomalies, Instantons and Topology

**Notebook:** [notebooks/ch11-anomalies-instantons.ipynb](notebooks/ch11-anomalies-instantons.ipynb).
It compares Γ(π⁰ → γγ) for N_c = 1 … 5 with the PrimEx-II measurement and
plots the anomaly sums of one generation against N_c; plots double-well
instantons and integrates their action; compares the exact tunnelling
splitting with the dilute-instanton-gas formula, with and without the
two-loop factor; and shows that the topological charge of an 8×8 U(1)
lattice field survives gauge transformations and deformations and is an
integer even for random fields. Units: MeV and eV for the pion; ħ = m = 1
for the double well; radians for link angles.

### `M_PI0_MEV`, `F_PI_MEV`, `PI0_WIDTH_MEASURED_EV`

m_π⁰ = 134.9768 MeV, f_π = 92.1 MeV (the f_π⁺/√2 convention), and the
PrimEx-II width 7.80 eV (± 0.12 eV).

### `pi0_two_photon_width(n_c=3, f_pi=F_PI_MEV, m_pi=M_PI0_MEV, alpha=ALPHA)`

Γ(π⁰ → γγ) = (α²m_π³/64π³f_π²)[n_c(Q_u² − Q_d²)]² in eV, with
n_c(Q_u² − Q_d²) = n_c/3 for the current ūγγ⁵u − d̄γγ⁵d (n_c/6 with τ³/2;
same rate). N_c = 3 gives 7.7796 eV, inside the measurement;
N_c = 1 gives 0.8644 eV, excluded by the factor 9, with the measured quark
charges 2/3 and −1/3 held fixed. With f_π = 130.2/√2 MeV:
7.7855 eV. Vectorized in n_c.

### `SM_GENERATION`

One Standard-Model generation as left-handed Weyl fields
(name, colour dimension, SU(2) dimension, Y) with Q = T₃ + Y:
Q (Y = 1/6), u^c (−2/3), d^c (1/3), L (−1/2), e^c (1).

### `sm_anomaly_sums(fields=SM_GENERATION, n_c=3)`

The gauge-anomaly coefficients in exact `Fraction`s: `'U1^3'` (ΣY³),
`'grav^2 U1'` (ΣY), `'SU3^2 U1'`, `'SU2^2 U1'`, `'SU3^3'`, and
`'SU2 Witten'`, the number of doublets. For one generation every sum
vanishes and there are 4 doublets. Quarks give ΣY³ = −3/4 and leptons +3/4.
For other N_c with the measured hypercharges, ΣY³ = (3 − N_c)/4 and
SU(2)²U(1) = (N_c − 3)/6; with hypercharges re-chosen for each N_c every
perturbative sum can vanish, and only the Witten count (N_c + 1 doublets,
so N_c odd) still constrains N_c. A
right-handed neutrino (Y = 0) changes nothing.

### `double_well_parameters(action)`

For V = λ(x² − 1)², the λ that gives instanton action S₀,
λ = (3S₀/(4√2))², and the well frequency ω = √(8λ). S₀ = 4 gives λ = 4.5,
ω = 6.

### `double_well_instanton(tau, lam, a=1.0)`

The Euclidean instanton x(τ) = a tanh(ωτ/2), the solution of ẍ = V'(x)
from −a to +a.

### `double_well_instanton_action(lam, a=1.0)`

S₀ = ∫ẋ²dτ = (4√2/3)√λ a³.

### `double_well_splitting_instanton(lam, a=1.0, correction=False)`

The dilute-gas splitting E₁ − E₀ = 2ω√(6S₀/π)e^{−S₀}, optionally times the
two-loop factor 1 − 71/(72S₀). It is 10⁻⁶ω at S₀ = 16.2255.

### `double_well_splitting_exact(lam, a=1.0, n=1600, half_width=3.0)`

E₁ − E₀ by diagonalizing the finite-difference Hamiltonian of the shared
core (`grid`, `fd_hamiltonian`) with a tridiagonal eigensolver, plus one
Richardson step. At S₀ = 4, 8, 12: 4.145071 × 10⁻¹, 2.717059 × 10⁻²,
9.664523 × 10⁻⁴. The ratio to the dilute gas rises towards 1 (0.6823,
0.8634, 0.9127). With the two-loop factor the agreement is within 1% from
S₀ = 10.

### `winding_number(phases)`

(1/2π)Σ arg e^{i(φ_{k+1} − φ_k)} around a closed loop of phases: an integer,
equal to k for e^{ikφ}.

### `u1_plaquette_angles(theta)`

θ_p(x, y) = θ₁(x, y) + θ₂(x+1, y) − θ₁(x, y+1) − θ₂(x, y) for a 2D periodic
U(1) field of link angles, shape (…, 2, L, L) (leading axes are a batch).
Gauge invariant.

### `u1_topological_charge(theta)`

Q = (1/2π)Σ_p arg e^{iθ_p}. On a torus the unwrapped θ_p sum to zero, so Q
is an integer for any field, smooth or random. Batched.

### `u1_charge_q_field(L, q)`

A smooth L×L field with uniform flux 2πq/L² per plaquette and charge q: a
lattice "instanton" in 2D.

Theory: [THEORY.md, Chapter 11](THEORY.md#chapter-11--anomalies-instantons-and-topology).

---

## Chapter 12 — Lattice Field Theory

**Notebook:** [notebooks/ch12-lattice-field-theory.ipynb](notebooks/ch12-lattice-field-theory.ipynb).
It runs Metropolis for 2D compact U(1) on an 8×8 torus at β = 1, 2, 4 (the
worked example's seeded run) against the exact plaquette, shows how
binned errors grow to √(2τ_int) times the naive ones, follows the
topological charge as it freezes at larger β, compares a 4×4 Ising
Monte Carlo at T_c with exact enumeration, takes the continuum limit of
the string tension, and plots why naive lattice fermions double. Lattice
units (a = 1); every Monte Carlo routine takes a seed for
`np.random.default_rng`. It builds on the Metropolis and Ising treatment of
[computational-physics, Chapter 10](../computational-physics/THEORY.md#chapter-10--the-2d-ising-model).

### `u1_wilson_action(theta, beta)`

S = βΣ_p(1 − cos θ_p) for a 2D periodic U(1) field of shape (2, L, L).

### `u1_plaquette_exact(beta, volume=None)`

⟨cos θ_p⟩ exactly: I₁(β)/I₀(β) in infinite volume, or on a torus of
`volume` plaquettes from the character expansion Z = Σ_n I_n(β)^V.
0.446390, 0.697775 and 0.863523 at β = 1, 2, 4 (0.863530 on the 8×8 torus).
Vectorized in β.

### `u1_string_tension(beta)`

σa² = −ln(I₁(β)/I₀(β)) from the area law ⟨W⟩ = (I₁/I₀)^A. With
β = 1/(g²a²), σ/g² = βσa² → ½: 0.806562 at β = 1, 0.516607 at β = 16,
0.500980 at β = 256, and β(σ/g² − ½) → ¼. The 2×2 loop at β = 2:
⟨W⟩ = 0.237061, σa² = 0.359859.

### `u1_metropolis(L, betas, sweeps, seed, step=1.5, therm=200)`

Metropolis for 2D compact U(1) on an L×L torus, one chain per β run side by
side; each sweep updates the links in four non-interacting sublattices
with uniform proposals in [−step, step]. Returns the plaquette series
(B, sweeps), the topological-charge series (integers) and the acceptance
per chain. With L = 8, 3000 sweeps, seed 7: ⟨cos θ_p⟩ = 0.44615 ± 0.00200,
0.69759 ± 0.00156, 0.86453 ± 0.00079 at β = 1, 2, 4 (binned errors), all
within 1.3 binned standard errors of the exact values (β = 1 and 2 within
0.2). τ_int of Q² grows from 0.8 to 33.3
sweeps between β = 1 and 4, while the plaquette's stays below 2. At β = 4
this run under-samples topology: Q changes only 53 times and ⟨Q²⟩ = 0.221
against the exact 0.482, although the plaquette passes; 15,000 sweeps
(same seed) give ⟨Q²⟩ = 0.476 ± 0.042 and τ_int(Q²) = 34.9.

### `ising_exact_enumeration(L, T)`

Exact ⟨E⟩/N, ⟨|M|⟩/N and C/N of the L×L periodic Ising model by summing all
2^{L²} states (L ≤ 4; L = 5 needs ~15 GB). At T_c on 4×4: −1.565624, 0.843860, 0.783267.

### `ising_metropolis(L, T, sweeps, seed, chains=16, therm=200)`

Checkerboard Metropolis, `chains` independent chains side by side from a
random start; returns the energy per site after each sweep, shape
(chains, sweeps). On 4×4 at T_c with 2000 sweeps and seed 3: −1.56546,
within the binned error of the exact value.

### `integrated_autocorrelation_time(series, window=6.0)`

τ_int = ½ + Σ_{t≥1}ρ(t), summed up to the smallest window W ≥ c·τ_int(W),
c = `window` (the automatic windowing of Madras and Sokal 1988); for
(chains, n) input the autocorrelation function is averaged over chains.
In sweeps. 1.201 for the 4×4 Ising energy at T_c.

### `binning_errors(series, levels=None)`

The standard error of the mean from blocks of 2^k samples,
k = 0 … levels − 1 (k = 0 is the naive error). Blocks never straddle
chains. The error rises with k and plateaus at ≈ σ√(2τ_int/N): for the
Ising run, binned/naive = 1.512 against √(2τ_int) = 1.550. By default
`levels = ⌊log₂ n⌋ − 5`, so the blocking stops while 64–128 blocks per
chain remain (fewer would make the estimate itself too noisy).

### `phi4_lattice_action(phi, m2, lam)`

The Euclidean lattice action of a real scalar with λφ⁴/4!,
Σ_x[½Σ_μ(φ(x+μ̂) − φ(x))² + ½m²φ² + (λ/24)φ⁴], in any dimension (the
number of axes of `phi`). A constant field gives V(m²φ²/2 + λφ⁴/24). A
plane wave's kinetic term carries the lattice momentum p̂ = 2 sin(k/2).

### `naive_fermion_zero_modes(d, n=8)`

The number of Brillouin-zone momenta where Σ_μ sin²p_μ = 0: the 2^d
doublers of the naive lattice Dirac operator, 2, 4, 8, 16 for d = 1 … 4.

### `wilson_doubler_masses(d, r=1.0, m=0.0)`

The masses m + 2r·n_π of the 2^d Wilson-fermion species at the corners of
the Brillouin zone, as {mass: multiplicity}. For d = 4, r = 1:
{0: 1, 2: 4, 4: 6, 6: 4, 8: 1}. One massless species remains, at the price
of explicit chiral-symmetry breaking.

Theory: [THEORY.md, Chapter 12](THEORY.md#chapter-12--lattice-field-theory).

---

## The shared core

The top of `qfd.py` holds helpers shared with the other quantum courses of
this repository. Units are SI where constants appear and model units
(ħ = m = 1, or natural units) inside calculations.

### Constants

`HBAR`, `H_PLANCK`, `C_LIGHT`, `K_B`, `E_CHARGE`, `M_E`, `M_P`, `ALPHA`,
`EV`, `A0` (Bohr radius), `HARTREE_EV` and `HBARC_MEV_FM`, all from CODATA
2022 through `scipy.constants`. `ALPHA` (1/α = 137.035999) is the one this
course uses: in Chapter 8's scalar QED, Chapter 10's QED running and
Chapter 11's pion width.

### `grid(n, length, centered=True)`

n equally spaced interior points of a box of the given length (Dirichlet
walls just outside), returned with the spacing h. Centered on 0 by
default.

### `fd_hamiltonian(potential, h, mass=1.0, hbar=1.0)`

The dense second-order finite-difference H = −ħ²/(2m)d²/dx² + V on that
grid, with `potential` the array V(x_i). Chapter 11 diagonalizes it for the
double well.

### `eigenstates(hamiltonian, k=None, h=None)`

The lowest k eigenvalues and eigenvectors (columns) of a Hermitian matrix.
With h given, the eigenvectors are normalized so that Σ|ψ|²h = 1.

### `evolve(hamiltonian, psi0, t, hbar=1.0)`

ψ(t) = exp(−iHt/ħ)ψ(0) through the eigendecomposition of H.

### `norm_on_grid(psi, h)`

Σ|ψ|²h.

### `dagger(a)`, `commutator(a, b)`, `anticommutator(a, b)`, `kron(*ops)`

The conjugate transpose, [A, B], {A, B}, and the Kronecker product of any
number of operators.

### `expectation(op, state)`

⟨ψ|A|ψ⟩ for a state vector, or Tr(ρA) for a density matrix.

### `partial_trace(rho, dims, keep)`

The reduced density matrix of the subsystems listed in `keep`, for a
density matrix on subsystems of dimensions `dims`.

### `SIGMA_0`, `SIGMA_X`, `SIGMA_Y`, `SIGMA_Z`, `PAULI`

The identity and the Pauli matrices, and the tuple (σ_x, σ_y, σ_z).
Chapter 9's notebook builds SU(2) from `PAULI` / 2.
