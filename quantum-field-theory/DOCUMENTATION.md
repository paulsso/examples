# An Introduction to Quantum Field Theory — Documentation

> Companion text: [THEORY.md](THEORY.md) — the derivations behind each
> chapter, worked examples with real output, exercises with answers, and test
> sketches, all checked by `make theory`.

This is a first course in quantum field theory, built around one idea:
**fields as infinitely many oscillators**. It starts from a lattice of coupled
oscillators that the module can diagonalize, takes the continuum limit, and
then computes real observables (Casimir energies, cross sections, the running
of α, the electron's g − 2), checking each against its closed form.

The course is a notebook course and is light on programming. Each chapter has
a Jupyter notebook in [`notebooks/`](notebooks/) that plots, sweeps and
explores; all the physics the notebooks use lives in one module,
[`qft.py`](qft.py), which [`theory_examples.py`](theory_examples.py) imports
to check every number THEORY.md quotes. A notebook may compute its own plot
data, but every number stated in a notebook's text comes from the module and
is one that THEORY.md quotes and the theory program asserts.

Conventions: natural units `ħ = c = 1` and the metric `(+, −, −, −)`
throughout. Energies, masses and momenta are in GeV (MeV where a docstring
says so), and the two conversions back to the laboratory are
`ħc = 197.327 MeV fm` and `1 GeV⁻² = 0.3894 mb`. Four-vectors are NumPy arrays
whose last axis is `(x⁰, x¹, x², x³)`. Gamma matrices are in the Dirac
representation unless stated.

```bash
make deps     # python3 -m pip install -r requirements.txt (NumPy, SciPy, matplotlib, Jupyter)
make run      # execute all 12 notebooks into out/ (gitignored)
make theory   # THEORY.md's worked examples, self-checking (NumPy and SciPy only)
make clean    # remove out/ and caches
```

The notebooks are committed without outputs. Open them in Jupyter from the
`notebooks/` directory (their first cell puts the course directory on
`sys.path`), or read the executed copies that `make run` writes to `out/`.

---

## Table of Contents

1. [Why Fields: Relativity, Causality and Natural Units](#chapter-1--why-fields-relativity-causality-and-natural-units)
2. [Classical Field Theory and Noether's Theorem](#chapter-2--classical-field-theory-and-noethers-theorem)
3. [Canonical Quantization of the Free Scalar Field](#chapter-3--canonical-quantization-of-the-free-scalar-field)
4. [Causality, Propagators and the Feynman iε](#chapter-4--causality-propagators-and-the-feynman-iε)
5. [Interacting Fields, Wick's Theorem and Feynman Diagrams](#chapter-5--interacting-fields-wicks-theorem-and-feynman-diagrams)
6. [Scattering: The S-Matrix, LSZ and Cross Sections](#chapter-6--scattering-the-s-matrix-lsz-and-cross-sections)
7. [The Dirac Field](#chapter-7--the-dirac-field)
8. [The Electromagnetic Field and Photons](#chapter-8--the-electromagnetic-field-and-photons)
9. [Quantum Electrodynamics at Tree Level](#chapter-9--quantum-electrodynamics-at-tree-level)
10. [More QED Processes: Compton, Mott and Bhabha](#chapter-10--more-qed-processes-compton-mott-and-bhabha)
11. [Radiative Corrections: Loops, Regularization and Running α](#chapter-11--radiative-corrections-loops-regularization-and-running-α)
12. [Symmetry Breaking: Goldstone Bosons and the Higgs Mechanism](#chapter-12--symmetry-breaking-goldstone-bosons-and-the-higgs-mechanism)
13. [The shared core](#the-shared-core)

---

## Chapter 1 — Why Fields: Relativity, Causality and Natural Units

The notebook [notebooks/ch01-why-fields.ipynb](notebooks/ch01-why-fields.ipynb)
converts particle masses to Compton wavelengths, follows a timelike and a
spacelike event through a family of boosts (each stays on its hyperbola, and
the spacelike one changes its time order), compares relativistic with naive
velocity addition, plots the Thomas–Wigner rotation left by two boosts along
different axes, and plots the amplitude of a particle with `H = √(p² + m²)`
outside its own light cone.

### `METRIC`, `HBARC_GEV_FM`, `GEV_INV2_MB`, `M_E_MEV`

The metric `g = diag(1, −1, −1, −1)` (it is its own inverse); `ħc` in GeV fm
(0.1973); `1 GeV⁻² = 0.3894 mb` (0.38937937); and the electron rest energy in
MeV from CODATA 2022. The module's other copies of these numbers are derived
from them: `M_E_GEV` (Chapter 10), `LEPTON_MASSES_GEV["e"]` (Chapter 11),
`GEV2_TO_MB` (Chapter 6) and `GEV2_TO_NB` (Chapter 9).

### `compton_wavelength_fm(mass_mev)`

The reduced Compton wavelength `ħ/(mc) = ħc/(mc²)` in fm for a rest energy in
MeV; vectorized. Expect 386.159 fm for the electron and 1.414 fm for the
charged pion (139.570 MeV), the range of the one-pion-exchange potential.

### `minkowski_dot(a, b)`

`a·b = a⁰b⁰ − a·b` over the last axis, for arrays of four-vectors in any
units. The interval `x·x` of a spacelike event is negative.

### `boost_matrix(rapidity, direction=(1, 0, 0))`

The 4 × 4 pure boost `Λ^μ_ν` with rapidity `η` (`v = tanh η`, `γ = cosh η`)
along a unit vector, acting on contravariant components. Applied to a
particle at rest it sets it moving with velocity `+v n` (active reading); as
a change of frame it gives `t′ = γ(t + v n·x)`, the coordinates of an observer
moving with velocity `−v n` (passive reading; the notebook's "one event, many
frames" plot uses it this way). Collinear boosts compose by adding rapidities: `B(ln 2)B(ln 3) = B(ln 6)`, which is
`v = 0.6` and `0.8` composing to `35/37`.

### `rotation_matrix(angle, axis=(0, 0, 1))`

The 4 × 4 spatial rotation by `angle` (radians) about `axis`, by Rodrigues'
formula.

### `is_lorentz(lam, tol=1e-12)`

True if `Λᵀ g Λ = g` to within `tol`: the defining property of the Lorentz
group. A product of three seeded random boosts and three rotations passes at
`10⁻¹²`.

### `velocity_addition(v1, v2)`

Collinear relativistic velocity addition `(v₁ + v₂)/(1 + v₁v₂)` in units of
`c`; vectorized. `velocity_addition(0.6, 0.8) = 35/37 = 0.94594595`.

### `boost_rotation_decomposition(lam)`

The polar decomposition `Λ = B R` of a proper orthochronous Lorentz matrix
into a symmetric pure boost `B` and a rotation `R`. Returns `(B, R, angle)`,
the angle in radians. For `B_y(0.8)B_x(0.6)` the rotation is 18.92° about z,
with `cos θ = (γ₁ + γ₂)/(1 + γ₁γ₂) = 35/37`: the Thomas–Wigner rotation.

### `radial_fourier_3d(f, r, pmax, panel=0.25, order=20)`

The three-dimensional Fourier integral `∫d³p/(2π)³ e^{ip·x} f(|p|)` of a
radial function, written as `(1/(2π²r))∫₀^pmax p sin(pr) f(p) dp` and done by
Gauss–Legendre panels of width `panel` with `order` nodes each. `f` must be
vectorized and may be complex. Chapters 1 and 4 use it for momentum-space
integrals regulated by `e^{−εE}`.

### `sqrt_hamiltonian_amplitude(t, r, m)`

The amplitude `U(t, r) = ⟨x|e^{−iHt}|0⟩` for `H = √(p² + m²)` in closed form,
`i m² t K₂(ms)/(2π²s²)` with `s = √(r² − t²)`; valid for spacelike separation,
and for complex `t − iε` (the regulated amplitude). At `m = t = 1` it is
`6.5903 × 10⁻³ i` at `r = 2`, `1.2605 × 10⁻⁵ i` at `r = 5` and
`1.1612 × 10⁻⁸ i` at `r = 10`: small, falling like `e^{−ms}`, never zero.

### `sqrt_hamiltonian_amplitude_numeric(t, r, m, eps)`

The same amplitude by direct momentum integration with the convergence factor
`e^{−εE}`, which equals the closed form at complex time `t − iε` (to `10⁻¹²`
at `ε = 0.3`). Quadratic extrapolation from `ε = 0.02, 0.01, 0.005` recovers
the real-time value to `10⁻⁵`.

Theory: [THEORY.md, Chapter 1](THEORY.md#chapter-1--why-fields-relativity-causality-and-natural-units).

---

## Chapter 2 — Classical Field Theory and Noether's Theorem

The notebook [notebooks/ch02-classical-fields.ipynb](notebooks/ch02-classical-fields.ipynb)
compares the normal modes of a ring of masses and springs with the lattice
dispersion relation and shows the `a²` convergence to the continuum, evolves
a complex φ⁴ wave packet with leapfrog and plots the energy and the U(1)
charge against time (bounded wobble versus exact conservation), draws the
packet as a space–time picture, kicks a single site to show the CFL
instability, and prints the canonical and Belinfante tensors of a Maxwell
field before and after a gauge transformation.

### `lattice_kg_stiffness(n, a, m, periodic=True)`

The `n × n` matrix `K` of `φ̈ = −Kφ` for the chain that discretizes the
Klein–Gordon field: `(2/a² + m²)` on the diagonal and `−1/a²` to each
neighbour. A periodic ring by default (correct for any `n`, including the
one-site ring `K = m²` and the two-site ring with its doubled bond), fixed
(Dirichlet) ends otherwise. Units 1/length². Its eigenvalues are `ω²`.

### `lattice_kg_dispersion(k, a, m)`

`ω(k) = √(m² + (2/a)² sin²(ka/2))`, the lattice dispersion relation;
vectorized. For a ring of length 10 with `m = 1`, the mode `k = 6π/L` has
`ω = 2.07309382` at `a = 0.5`, `2.11844075` at `a = 0.25` and `2.12994136` at
`a = 0.125`, against the continuum `2.133789`; the error falls by 4 when `a`
halves and matches `−k⁴a²/(24ω²)` to 0.1% at `N = 80`.

### `lattice_laplacian(phi, a)`

The periodic second difference `(φ_{j+1} − 2φ_j + φ_{j−1})/a²`.

### `lattice_field_force(phi, a, m, lam)`

The right-hand side of the equation of motion `φ̈_j = −(1/a)∂H/∂φ_j*`, with
`H` the energy of `lattice_field_energy` (`V = m²|φ|² + (λ/4)|φ|⁴`):
`∇²φ − m²φ − (λ/2)|φ|²φ` on the periodic lattice.

### `lattice_field_energy(phi, v, a, m, lam)`

The Noether energy `H = aΣ_j[|φ̇|² + |φ_{j+1} − φ_j|²/a² + m²|φ|² + (λ/4)|φ|⁴]`
of the complex lattice field with velocity `v = φ̇`.

### `lattice_field_charge(phi, v, a)`

The U(1) Noether charge `Q = aΣ_j i(φ*φ̇ − φφ̇*)`, positive for
positive-frequency fields. For the packet `φ = e^{−x²/2 + 2ix}`,
`φ̇ = −iω₀φ` (`a = 0.1`), `Q = 2ω₀√π = 7.926655`.

### `leapfrog_field(phi, v, dt, nsteps, a, m, lam, record_every=0)`

Velocity-Verlet (kick–drift–kick) evolution of the complex lattice field.
Returns `(phi, v)`, and with `record_every > 0` also the arrays of energy and
charge sampled every `record_every` steps (including `t = 0`). On the
256-site packet with `λ = 1`, to `t = 20`: the charge is conserved to
`10⁻¹³` (relative), and the energy wobbles by `1.5 × 10⁻⁴` at `dt = 0.02` and
`3.8 × 10⁻⁵` at `dt = 0.01` (ratio 3.992), with no drift. With `a = 0.1` and
`m = 1` it is stable only for `dt < 2/ω_max = 0.09988`.

### `em_field_strength(dA)`

`F_{μν} = ∂_μA_ν − ∂_νA_μ` from the 4 × 4 gradient `dA[μ, ν] = ∂_μA_ν` (lower
indices).

### `em_canonical_stress_tensor(dA)`

The canonical Noether tensor of `ℒ = −¼F²`,
`T_c^{μν} = −F^{μλ}∂^νA_λ + ¼g^{μν}F_{αβ}F^{αβ}` (upper indices,
Heaviside–Lorentz units). Not symmetric and not gauge invariant: for
`E = x̂`, `B = ŷ` it gives `T^{00} = 0`, `T^{03} = 0.5`, `T^{30} = 0`.

### `em_belinfante_stress_tensor(dA)`

The Belinfante tensor `T^{μν} = F^{μλ}F_λ^{ ν} + ¼g^{μν}F_{αβ}F^{αβ}`:
symmetric, traceless and gauge invariant, with `T^{00} = ½(E² + B²)` and
`T^{0i} = (E × B)^i`. For `E = x̂`, `B = ŷ`, `T^{00} = T^{03} = T^{30} = 1` in any
gauge.

### `em_gradient_for_fields(e_field, b_field)`

A gradient `dA[μ, ν] = ∂_μA_ν` of the static potential `A⁰ = −E·x`,
`A = ½B × x`, which has uniform fields `E` and `B`. Feed it to the two tensor
functions.

Theory: [THEORY.md, Chapter 2](THEORY.md#chapter-2--classical-field-theory-and-noethers-theorem).

---

## Chapter 3 — Canonical Quantization of the Free Scalar Field

The notebook [notebooks/ch03-canonical-quantization.ipynb](notebooks/ch03-canonical-quantization.ipynb)
diagonalizes three coupled oscillators in a truncated Fock basis and draws the
level diagram next to `E₀ + Σn_kω_k`, plots the truncation error against the
number of levels per site, and extracts the 1D Casimir energy `−π/(24L)`
twice: from the eigenvalues of a massless chain and from an exponentially
regulated mode sum. A last plot shows both regulators converging to the same
finite part as `L` grows.

### `chain_zero_point_energy(stiffness)`

The ground-state energy `E₀ = ½Σ_kω_k` of the quantized chain `φ̈ = −Kφ`, from
the square roots of the eigenvalues of `K`. Eigenvalues within rounding of
zero are set to 0, so the zero mode of a massless periodic ring counts as
`ω = 0` (`cot(π/(2N))` for a ring of `N` sites, `a = 1`). Units 1/length
(`ħ = 1`).

### `chain_fock_hamiltonian(stiffness, nmax)`

`H = Σ½π_j² + ½Σ K_ij φ_iφ_j` for a chain of `n` unit-mass oscillators, written
in the truncated occupation basis of the uncoupled sites (`nmax` levels each),
as a dense real symmetric `nmax^n × nmax^n` matrix. For three massless sites
with fixed ends and `nmax = 12` (dimension 1728), the normal modes are
0.765367, 1.414214, 1.847759 and the lowest levels are
`2.013670, 2.779037, 3.427883, 3.544404, 3.861429, 4.193250`, which is
`E₀ + Σn_kω_k` with `E₀ = 2.013670`; the fourth level has the largest
truncation error, 1.3 × 10⁻⁷, enough to flip its sixth decimal.

### `casimir_lattice_energy(n, a=1.0)`

The zero-point energy of the massless chain with `n` interior sites and fixed
ends, `L = (n + 1)a`, by diagonalizing `K`. Energy in units of `1/a`. Expect
6.4909135 at `N = 10`, 25.5982179 at `N = 40` and 101.9949703 at `N = 160`.
Subtracting `2L/(πa²) − 1/(2a)` and multiplying by `L` gives −0.1308999 at
`N = 160`, against `−π/24 = −0.1309`.

### `casimir_lattice_closed_form(n, a=1.0)`

The same sum in closed form, `(1/(2a))[cot(πa/(4L)) − 1]`, which expands as
`2L/(πa²) − 1/(2a) − π/(24L) − π³a²/(5760L³) − π⁵a⁴/(967680L⁵) − …` (at
`L ≈ 10a` the last term is still needed for `10⁻⁹`). Agrees with the
eigenvalue sum to `10⁻⁹`.

### `casimir_cutoff_energy(length, eps)`

`E(L, ε) = ½Σ_n ω_n e^{−εω_n}`, `ω_n = nπ/L`: the zero-point energy of a
massless field between Dirichlet points with an exponential cutoff, summed
term by term up to `n = 60L/(πε)`, where the damping has fallen below
`e^{−60} ≈ 10⁻²⁶`. At `L = 1` it is 15.785238 for `ε = 0.1` and 159154.812192 for
`ε = 0.001`, dominated by the bulk term `L/(2πε²)`.

### `casimir_cutoff_finite_part(length, eps)`

`E(L, ε)` minus its divergent bulk term `L/(2πε²)`. Tends to `−π/(24L)` as
`ε → 0`: −0.13025625 at `ε = 0.1`, −0.13089323 at `ε = 0.01` and −0.13089963
at `ε = 0.001` (`L = 1`), matching `−π/24 + (π/2)(t²/240 − t⁴/6048)`,
`t = πε`, to `10⁻⁸`. Zeta regularization gives the same with `ζ(−1) = −1/12`.

Theory: [THEORY.md, Chapter 3](THEORY.md#chapter-3--canonical-quantization-of-the-free-scalar-field).

---

## Chapter 4 — Causality, Propagators and the Feynman iε

The notebook [notebooks/ch04-propagators.ipynb](notebooks/ch04-propagators.ipynb)
plots the equal-time correlator against the massless one, maps the regulated
correlator and the commutator over the `(r, t)` plane (the first is nonzero
everywhere, the second vanishes outside the light cone), follows the
regulated commutator at a spacelike and a timelike point as `ε → 0`, plots the
Feynman, retarded and advanced Green's functions of one mode with numerical
real-axis integrals as dots, and computes an oscillator's `⟨0|x(t)x(0)|0⟩`
from a finite-difference Hamiltonian. Units `m = 1`.

### `wightman_function(t, r, m)`

`D(t, r) = ⟨0|φ(t, x)φ(0)|0⟩ = m K₁(ms)/(4π²s)`, `s = √(r² − t²)`, for the free
scalar of mass `m > 0`. Exact at spacelike `(t, r)`; for complex `t − iε` it is
the regulated function, analytic in the lower half `t`-plane. Vectorized over
`t` and `r`. Expect `D(0, 1) = K₁(1)/(4π²) = 0.01524648825` and
`D(1, 2) = 2.929840 × 10⁻³`: the correlator does not vanish at spacelike
separation.

### `wightman_equal_time_numeric(r, m)`

`D(0, r)` by numerical momentum integration,
`(1/(4π²r))∫₀^∞(p/E) sin(pr) dp`: the massless part is done analytically and
the rest by QUADPACK's Fourier quadrature. Agrees with `m K₁(mr)/(4π²r)` to
`10⁻⁸` (relative) from `r = 0.1` (2.496008) to `r = 4` (7.905268 × 10⁻⁵).

### `pauli_jordan_numeric(t, r, m, eps)`

The commutator `⟨0|[φ(t, x), φ(0)]|0⟩` regulated by `e^{−εE}`, by numerical
momentum integration. It equals `D(t − iε, r) − D(−t − iε, r)` to `10⁻¹¹`. At
the spacelike point `(1, 2)` it is `−1.74872 × 10⁻³ i`, `−6.49818 × 10⁻⁴ i` and
`−1.97458 × 10⁻⁴ i` at `ε = 0.3, 0.1, 0.03`, shrinking linearly to zero; at the
timelike point `(2, 1)` it approaches `0.02662 i`.

### `pauli_jordan(t, r, m)`

The `ε → 0` commutator off the light cone: zero for `r > |t|`, and
`i sgn(t) m J₁(mσ)/(4πσ)`, `σ = √(t² − r²)`, inside (the light-cone δ-function
is left out). Vectorized. At `(2, 1)`: `0.02662075225 i`.

### `mode_propagator(t, omega, eps, kind="feynman")`

The closed-form Green's function of one field mode,
`G(t) = ∫dk₀/(2π) e^{−ik₀t} G̃(k₀)`, at finite `ε`: `kind="feynman"` gives
`e^{−iω′|t|}/(2ω′)` with `ω′² = ω² − iε` and the root chosen with `Im ω′ ≤ 0`
(the principal root for `ε > 0`, minus it for `ε < 0`, where the same formula
then gives the decaying anti-Feynman function `−G_F(t)*`); `"retarded"` gives
`−iθ(t)e^{−εt} sin(ωt)/ω`; `"advanced"` gives `+iθ(−t)e^{εt} sin(ωt)/ω`.
`ε` has units of `ω²` for the Feynman case and of `ω` otherwise. At `ω = 1`,
`ε = 0.1`, `t = ±2`: Feynman `−0.1681953 − 0.4188412i`; retarded at `t = 2` and
advanced at `t = −2`: `−0.7444698i`. The Feynman poles sit at
`±(1.0012461 − 0.0499378i)`.

### `mode_propagator_numeric(t, omega, eps, kind="feynman")`

The same Green's function by numerical `k₀`-integration along the real axis,
with no contour: QUADPACK on a finite interval with the near-poles flagged,
plus the tails by Fourier quadrature. `t` must be a float. Agrees with the
closed forms to `10⁻⁹` for `|ε| ≥ 10⁻³`; below that the peaks at `±ω` are too
narrow for the quadrature and the result is wrong (at `t = 1`, `ε = 10⁻⁴`:
`Im −0.58` instead of `−0.42`), so the function issues a `RuntimeWarning`.

Theory: [THEORY.md, Chapter 4](THEORY.md#chapter-4--causality-propagators-and-the-feynman-iε).

---

## Chapter 5 — Interacting Fields, Wick's Theorem and Feynman Diagrams

The notebook [notebooks/ch05-feynman-diagrams.ipynb](notebooks/ch05-feynman-diagrams.ipynb)
lists every Feynman diagram of the φ⁴ correlators up to three vertices with
its symmetry factor, draws the connected ones from the module's edge lists,
plots the factorial growth of the zero-dimensional series coefficients
against their large-order estimate, and shows optimal truncation: the error
of the partial sums against the exact integral falls, bottoms out at
`n* ≈ 3/(2λ)` and climbs, for several couplings. A last plot compares
truncated series with the exact `Z(λ)`.

### `phi4_zero_dim_coefficient(n)`

The coefficient `c_n` of `λⁿ` in `Z(λ) = ∫dx e^{−x²/2 − λx⁴/4!}/√(2π)` as an
exact `Fraction`: `c_n = (−1)ⁿ(4n − 1)!!/(4!ⁿ n!)`. The first four are
`1, −1/8, 35/384, −385/3072`. `|c_n|` is the sum of `1/S` over the `n`-vertex
vacuum diagrams.

### `phi4_zero_dim_partition(lam)`

`Z(λ)` by adaptive quadrature, for `λ ≥ 0`; vectorized. `Z(0.1) = 0.9883063981`
and `Z(1) = 0.9189189059`.

### `phi4_zero_dim_partition_bessel(lam)`

The same `Z(λ)` in closed form, `½√(12/λ) e^{3/(4λ)} K_{1/4}(3/(4λ))/√(2π)`, for
`λ > 0` (computed with the exponentially scaled Bessel function). Agrees with
the quadrature to `10⁻¹²`.

### `phi4_zero_dim_partial_sums(lam, n_max)`

The partial sums `S_N = Σ_{n≤N} c_nλⁿ` for `N = 0 … n_max`, as an array. At
`λ = 0.1` the error `|S_N − Z|` falls from `8.06 × 10⁻⁴` at `N = 1` to
`2.18 × 10⁻⁸` at `N = 15`, then grows: `6.83 × 10⁻⁶` at `N = 30`.

### `phi4_optimal_truncation(lam, n_max=60)`

Optimal truncation of the asymptotic series: the order `n*` of the smallest
term `|c_nλⁿ|` (`n ≥ 1`), that term, and the partial sum `S_{n*−1}` that stops
just before it. Returns `(n_star, smallest_term, partial_sum)`. At `λ = 0.1`:
`n* = 15 = 3/(2λ)`, smallest term `4.425 × 10⁻⁸`, within 0.7% of the
large-order estimate `e^{−3/(2λ)}/√(πn*)`; the returned `S₁₄` is off by
`2.25 × 10⁻⁸`, and `S₁₅` is marginally better (`2.18 × 10⁻⁸`). At `λ = 1` the best one can do is
the first-order term, off by 0.044 (4.8%).

### `phi4_wick_diagrams(n_vertices, n_external)`

Enumerates every Wick contraction of `⟨φ(x₁)…φ(x_E)(φ⁴)ⁿ⟩` and groups them
into Feynman diagrams (labelled external points, unlabelled vertices).
Returns a list of dicts, one per diagram, largest count first: `edges` (the
canonical multigraph, with `e0, e1, …` for external points and `v0, v1, …`
for vertices; `v0-v0` is a self-loop), `count` (contractions giving it),
`weight` (`count/(4!ⁿ n!) = 1/S` as a `Fraction`), `connected`, and
`vacuum_free` (every vertex joined to an external point). The number of
contractions is `(4n + E − 1)!!`: 3, 105, 15 and 945 for `(n, E) = (1, 0)`,
`(2, 0)`, `(1, 2)`, `(2, 2)`. Expect the figure-eight `1/8`, the connected
two-vertex vacuum diagrams `1/16` and `1/48`, the tadpole `1/2`, and the
connected two-point diagrams at order `λ²` with `1/4, 1/4, 1/6` (the last is
the sunset). The connected three-vertex vacuum diagrams sum to `11/96`.
Practical for `4n + E ≤ 14`; the grouping is cached. The helpers
`_wick_matchings` (all perfect matchings of a list) and `_phi4_wick_classes`
(the cached grouping) are internal.

Theory: [THEORY.md, Chapter 5](THEORY.md#chapter-5--interacting-fields-wicks-theorem-and-feynman-diagrams).

---

## Chapter 6 — Scattering: The S-Matrix, LSZ and Cross Sections

The notebook [notebooks/ch06-scattering.ipynb](notebooks/ch06-scattering.ipynb)
boosts a 2 → 2 event and prints `s, t, u` unchanged, draws the momentum shell
of a two-body final state in three frames and integrates the phase space by
Monte Carlo at five rapidities, plots the tree-level φ⁴ cross section in
nanobarns from 1 GeV to 1 TeV with and without the identical-particle factor,
and computes a two-body decay width and its threshold.

### `GEV2_TO_MB`

`1 GeV⁻² = (ħc)² = 0.3894 mb`, an alias of Chapter 1's `GEV_INV2_MB`.

### `kallen(a, b, c)`

The Källén triangle function `λ(a, b, c) = a² + b² + c² − 2ab − 2bc − 2ca` of
squared masses; vectorized.

### `cm_momentum(sqrt_s, m1, m2)`

The CM momentum `|p*| = √λ(s, m₁², m₂²)/(2√s)` of either particle of a
two-body state of invariant mass `√s`. For `√s = 10 GeV`, masses 1 and 3 GeV:
4.489989 GeV.

### `two_body_phase_space(sqrt_s, m1, m2)`

The Lorentz-invariant two-body phase space `∫dΠ₂ = |p*|/(4π√s)` for
distinguishable particles, dimensionless: 0.035730 for the example above, and
`1/(8π)` for two massless particles at any energy.

### `two_body_phase_space_mc(sqrt_s, m1, m2, rapidity=0.0, n=2_000_000, eps=0.01, seed=1)`

A Monte Carlo estimate of the six-dimensional phase-space integral in a frame
where the pair moves along z with the given rapidity. The δ³ sets
`p₂ = P − p₁`; the energy δ becomes a box of half-width `eps·√s`; `p₁` is drawn
uniformly (seeded) in a box around the shell. Returns `(estimate, standard
error)`. With `seed=5` (THEORY.md's run; the default is `seed=1`), at
rapidities 0 and 1 the estimates agree with `|p*|/(4π√s)` within the
statistical error of 0.4%.

### `mandelstam_invariants(p1, p2, p3, p4)`

`s = (p₁ + p₂)²`, `t = (p₁ − p₃)²`, `u = (p₁ − p₄)²` for `1 + 2 → 3 + 4`. For
masses 0.5, 1.5 → 1.0, 2.0 GeV at `√s = 7 GeV` and `θ = 0.8`, boosted along y:
`s = 49`, `t = −6.333463`, `u = −35.166537` GeV², and `s + t + u = 7.5 = Σm²`.

### `dsigma_domega_cm(msq, sqrt_s, m_in, m_out)`

The CM differential cross section `|M|²|p_f|/(64π²s|p_i|)` for `2 → 2` with
equal masses in each pair, in GeV⁻² per steradian when `|M|²` is
dimensionless. For φ⁴ with `λ = 1` at `√s = 10 GeV`: `1.58314 × 10⁻⁵`.

### `cross_section_2to2(msq_of_cos, sqrt_s, m_in, m_out, identical_final=False)`

The total cross section from the general formula
`σ = (1/(4|p_i|√s))∫|M|²dΠ₂`, integrating `|M|²(cos θ)` numerically over the
CM sphere, with a factor ½ for identical final particles. Returns GeV⁻². For
φ⁴ (`msq_of_cos = lambda c: 1.0`, identical particles) it gives `λ²/(32πs)`:
`9.94718 × 10⁻⁵ GeV⁻² = 38.73 nb` at `√s = 10 GeV` for any mass, and 1 nb at
`√s = 62.2 GeV`. Without the ½ it is twice too large, 77.46 nb.

### `two_body_decay_width(msq, big_m, m1, m2, identical=False)`

The decay rate `Γ = |p*||M|²/(8πM²)` of a particle of mass `M` into two bodies
with a constant (spin-summed or averaged) `|M|²`; ½ for identical daughters.
GeV for masses in GeV. For `Φ → χχ` through `−(μ/2)Φχ²` with `M = 1 GeV`,
`μ = 0.1 GeV` and massless `χ`: `Γ = μ²/(32πM) = 9.947 × 10⁻⁵ GeV`, a lifetime
`ħ/Γ = 6.62 × 10⁻²¹ s`.

Theory: [THEORY.md, Chapter 6](THEORY.md#chapter-6--scattering-the-s-matrix-lsz-and-cross-sections).

---

## Chapter 7 — The Dirac Field

The notebook [notebooks/ch07-dirac-field.ipynb](notebooks/ch07-dirac-field.ipynb)
checks the Clifford algebra in two representations and the trace theorems
over all index combinations at once, verifies the spin sums and `v = iγ²u*` at
seeded random momenta, plots a spinor and a vector under a rotation from 0 to
`4π` (the spinor needs `4π`) and the non-unitarity of a boost (`sinh η`), and
quantizes a six-mode Dirac field in 1 + 1 dimensions as fermions, plotting the
lowest energy in each particle-number sector against the bosonic `−N E_max`.

### `dirac_gamma_matrices(representation="dirac")`

`γ^μ` for `μ = 0…3` as an array of shape `(4, 4, 4)`. `"dirac"`:
`γ⁰ = diag(1, −1)` in 2 × 2 blocks, `γⁱ = [[0, σⁱ], [−σⁱ, 0]]`. `"weyl"`
(chiral): `γ⁰ = [[0, 1], [1, 0]]`, the same `γⁱ`. Both satisfy
`{γ^μ, γ^ν} = 2g^{μν}` to `10⁻¹³`.

### `dirac_gamma5(representation="dirac")`

`γ⁵ = iγ⁰γ¹γ²γ³`: Hermitian, `(γ⁵)² = 1`, anticommutes with every `γ^μ`. With
it, `Tr γ^μγ^νγ^ργ^σγ⁵ = −4iε^{μνρσ}` (`ε^{0123} = +1`).

### `feynman_slash(p, representation="dirac")`

`p̸ = γ^μp_μ = p⁰γ⁰ − p·γ` for a four-vector `p`.

### `dirac_bar(psi, representation="dirac")`

The Dirac adjoint `ψ̄ = ψ†γ⁰` as a row vector, with `γ⁰` in the given
representation (`"dirac"` or `"weyl"`), which must be the one the spinor is
written in.

### `dirac_spinor_u(p3, m, s)`

The positive-energy spinor `u(p, s) = (√(E + m)χ_s, (σ·p)χ_s/√(E + m))` in the
Dirac representation, `s = 0` (spin up along z) or 1 (down), from the
three-momentum `p3`. Normalized to `ūu = 2m`: 1.6 at `p = (0.3, −0.7, 1.1) GeV`,
`m = 0.8 GeV`.

### `dirac_spinor_v(p3, m, s)`

The negative-energy spinor `v(p, s) = ((σ·p)η_s/√(E + m), √(E + m)η_s)` with
`η_s` chosen so that `v(p, s) = iγ²u(p, s)*`. Normalized to `v̄v = −2m`.

### `dirac_spin_sum(p3, m, kind="u")`

`Σ_s u ū` (`kind="u"`) or `Σ_s v v̄` (`kind="v"`) as a 4 × 4 matrix. Equals
`p̸ + m` and `p̸ − m` to `10⁻¹³`, the completeness relations behind every QED
trace.

### `spinor_lorentz_generators(representation="dirac")`

The generators `S^{μν} = (i/4)[γ^μ, γ^ν]`, shape `(4, 4, 4, 4)`.

### `spinor_transformation(omega, representation="dirac")`

`S(Λ) = exp(−(i/2)ω_{μν}S^{μν})` for an antisymmetric `ω_{μν}` (lower indices).
A boost of rapidity `η` along x has `ω₀₁ = −ω₁₀ = η`; a rotation by `θ` about z
has `ω₁₂ = −ω₂₁ = θ`. It satisfies `S⁻¹γ^μS = Λ^μ_νγ^ν`, maps the rest spinor
to `u(Λp)`, gives `S = −1` for a `2π` rotation, and for a boost is not unitary:
`max|S†S − 1| = sinh η` (0.7586 at `η = 0.7`), while `S†γ⁰S = γ⁰`.

### `vector_transformation(omega)`

The vector representation `Λ = exp(ω^μ_ν)` for the same `ω_{μν}`, with
`ω^μ_ν = g^{μρ}ω_{ρν}`. A `2π` rotation gives `Λ = +1`.

### `jordan_wigner_annihilators(n_modes)`

Fermionic annihilation operators `c_j = Z ⊗ … ⊗ Z ⊗ a ⊗ 1 ⊗ … ⊗ 1`
(`a = |0⟩⟨1|`) on the `2ⁿ`-dimensional Fock space. They satisfy
`{c_i, c_j†} = δ_ij` exactly.

### `lattice_dirac_fock_hamiltonian(momenta, m)`

The second-quantized free Dirac Hamiltonian in 1 + 1 dimensions,
`H = Σ_k Σ_ab c†_{ka}h(k)_{ab}c_{kb}` with `h(k) = kσ_x + mσ_z`, for the listed
momenta, built with Jordan–Wigner fermions. Returns `(H, N, single-particle
energies)`. For `L = 10`, `m = 0.5`, `k = 2πn/L` with `n = −1, 0, 1` (six modes,
Fock dimension 64): single-particle energies ±0.802985 (twice) and ±0.5; the
ground state is the filled sea at `N = 3`, `E₀ = −Σ_k√(k² + m²) = −2.1059691`,
and the lowest excitation costs `m = 0.5`.

Theory: [THEORY.md, Chapter 7](THEORY.md#chapter-7--the-dirac-field).

---

## Chapter 8 — The Electromagnetic Field and Photons

The notebook [notebooks/ch08-photons.ipynb](notebooks/ch08-photons.ipynb)
checks the two transverse polarizations at seeded random momenta, sweeps a
violation of the Ward identity and shows the `−g_{μν}` polarization sum
departing from the physical one, prints the one-photon norms of covariant
quantization with and without the Lorenz condition, plots the regulated
Casimir mode sum converging to `−π²/720` with its predicted `δ²` error, and
plots the ideal-plate pressure in pascals from 5 nm to 10 μm.

### `photon_polarizations(k3)`

Two real transverse polarization vectors `ε₁, ε₂` for a photon of
three-momentum `k`: orthonormal and orthogonal to `k` (Coulomb gauge). Shape
`(2, 3)`.

### `transverse_projector(k3)`

`P^{ij}(k) = δ^{ij} − k^ik^j/|k|²`, the Coulomb-gauge polarization sum
`Σ_λ ε_λ^i ε_λ^j`. Its eigenvalues are 0, 1, 1 (trace 2): two physical
polarizations. The Ward-identity check of THEORY.md, Chapter 8, sums over the
two `photon_polarizations` vectors: for `k = (0.3, −1.2, 0.5)` and an
amplitude obeying `k·M = 0`, that physical sum and `−g_{μν}M^μM^{ν*}` agree
(10.191900); with `|k·M| = 4.002` they give 10.191900 and 12.087557.

### `photon_gram_matrix(k3, lorenz_subspace=False)`

The norm (Gram) matrix `−g_{μν}` of the one-photon states `ε^μa_μ†|0⟩` of
covariant (Gupta–Bleuler) quantization, `[a_μ, a_ν†] = −g_{μν}`. Its
eigenvalues are −1, 1, 1, 1: one negative-norm state. With
`lorenz_subspace=True` it is restricted to an orthonormal basis of the
states with `k·ε = 0`, and the eigenvalues are 0, 1, 1: two photons and one
null direction parallel to `k^μ`.

### `casimir_mode_sum_finite_part(a, delta)`

The Casimir energy per unit area between ideal plates a distance `a` apart,
from the zero-point sum regulated by `e^{−δω}` (the `n = 0` term, one
polarization, weighted ½), minus the bulk term `3a/(π²δ⁴)`. Tends to
`−π²/(720a³)` as `δ → 0`, with error `π⁴δ²/(5040a⁵)`. For `a = 1`: −0.01089929 at
`δ = 0.4`, −0.01365954 at `δ = 0.05`, −0.01369571 at `δ = 0.025`; Richardson
extrapolation from the last two gives −0.01370777 against
`−π²/720 = −0.01370778`. Same length unit for `a` and `δ`; the result is in
(length)⁻³.

### `casimir_energy_per_area_si(a)`

`E/A = −π²ħc/(720a³)` in J/m² for `a` in metres: `−0.4334 nJ/m²` at 1 μm.

### `casimir_pressure_si(a)`

The magnitude of the attractive pressure `P = π²ħc/(240a⁴)` in pascals for
`a` in metres: 1.30 mPa at 1 μm, 13.0 Pa at 100 nm, one atmosphere at
10.64 nm (where real plates are far from ideal). On 1 cm² at 1 μm the force is
`1.30 × 10⁻⁷ N`.

Theory: [THEORY.md, Chapter 8](THEORY.md#chapter-8--the-electromagnetic-field-and-photons).

---

## Chapter 9 — Quantum Electrodynamics at Tree Level

The notebook [notebooks/ch09-qed-tree-level.ipynb](notebooks/ch09-qed-tree-level.ipynb)
compares the spin-averaged `|M|²` of `e⁻e⁺ → μ⁻μ⁺` from explicit spinors and
from numerical traces over the whole angular range at three energies, draws
the angular distribution in a polar plot from threshold (flat) to 20 GeV
(`1 + cos²θ`), plots the cross section in nanobarns with its threshold factor,
and draws the R-ratio with and without colour.

### `GEV2_TO_NB`, `QUARK_CHARGES`

`1 GeV⁻²` in nanobarns (`GEV_INV2_MB × 10⁶`, from `(ħc)² = 0.389379 mb`), and the quark charges as exact fractions
(`u, c, t`: 2/3; `d, s, b`: −1/3).

### `qed_cm_kinematics(sqrt_s, m_in, m_out, theta)`

The four-momenta `(p1, p2, p3, p4)` in GeV for `a + b → c + d` in the CM
frame, with masses `m_in` for `a, b` and `m_out` for `c, d`; `p1` along +z and
`p3` at angle `theta` in the x–z plane.

### `ee_mumu_msq_spinors(p1, p2, p3, p4, m_e, m_mu, e=1.0)`

The spin-averaged `¼Σ|M|²` for `e⁻(p1)e⁺(p2) → μ⁻(p3)μ⁺(p4)` from the 16
explicit amplitudes `M = (e²/s)[v̄₂γ^μu₁][ū₃γ_μv₄]`, with both masses kept.
Dimensionless; with the default `e = 1` it is `¼Σ|M|²/e⁴`. Expect 1.96055655 at `√s = 0.22 GeV`,
`cos θ = −0.7`; 1.25254723 at 0.5 GeV, `cos θ = 0.3`; 1.36007145 at 20 GeV,
`cos θ = 0.6`.

### `ee_mumu_msq_traces(p1, p2, p3, p4, m_e, m_mu, e=1.0)`

The same quantity from the trace form
`(e⁴/4s²)Tr[(p̸₂ − m_e)γ^μ(p̸₁ + m_e)γ^ν]Tr[(p̸₃ + m_μ)γ_μ(p̸₄ − m_μ)γ_ν]`, with
the traces of 4 × 4 matrices taken numerically. Agrees with the spinor sum to
12 digits.

### `ee_mumu_msq_massless(s, t, u, e=1.0)`

`¼Σ|M|² = 2e⁴(t² + u²)/s²` with all masses neglected; in the CM frame it is
`e⁴(1 + cos²θ)`. At 20 GeV and `cos θ = 0.6` (fed the massive `t`, `u`):
1.359848, against `1 + cos²θ = 1.36`.

### `ee_mumu_dcs(sqrt_s, cos_theta, m_mu=0.0, alpha=ALPHA)`

`dσ/dΩ = (α²/4s)β[1 + 4m²/s + (1 − 4m²/s)cos²θ]` in GeV⁻²/sr, with
`β = √(1 − 4m²/s)` and `m_e = 0`. Even in `cos θ`: no forward–backward
asymmetry at tree level.

### `ee_mumu_sigma(sqrt_s, m_mu=0.0, alpha=ALPHA)`

The total cross section `(4πα²/3s)β(3 − β²)/2` in GeV⁻² (multiply by
`GEV2_TO_NB` for nb); `4πα²/(3s)` for `m_μ → 0`. Expect
`σ·s = 86.85 nb GeV²`, 0.2171 nb at `√s = 20 GeV`, 0.776 nb at the Υ(4S)
(`√s = 10.58 GeV`), and a threshold suppression to 0.725 of the massless
value at `√s = 0.25 GeV`.

### `r_ratio(flavours, n_colours=3)`

The parton-model `R = N_c Σ_q Q_q²` for a string of flavours such as `"uds"`,
returned exactly as a `Fraction`: 2 for `uds`, 10/3 for `udsc`, 11/3 for
`udscb`. With `n_colours=1`: 2/3, 10/9, 11/9, a factor 3 below the data.

Theory: [THEORY.md, Chapter 9](THEORY.md#chapter-9--quantum-electrodynamics-at-tree-level).

---

## Chapter 10 — More QED Processes: Compton, Mott and Bhabha

The notebook [notebooks/ch10-compton-mott-bhabha.ipynb](notebooks/ch10-compton-mott-bhabha.ipynb)
plots the scattered photon's energy fraction against angle, draws the
Klein–Nishina distribution in a polar plot from the Thomson limit to `k = 10`
and checks it against 16 spinor and polarization amplitudes, plots the total
Compton cross section over six decades of energy with its high-energy
asymptote and finds where it halves, plots the Mott/Rutherford spin factor
with spinor sums as dots, and splits Bhabha scattering into t-channel,
s-channel and interference, with spinor sums for both relative signs.

### `R_E_CLASSICAL`, `LAMBDA_COMPTON`, `M_E_GEV`

The classical electron radius `r_e = α/m_e` in metres (2.818 fm), the Compton
wavelength `h/(m_e c)` in metres (2.426 pm), and the electron mass in GeV
(`M_E_GEV`, Chapter 1's `M_E_MEV` converted), all from CODATA 2022.

### `thomson_cross_section()`

`σ_T = (8π/3)r_e²` in barns: 0.66525 b.

### `compton_energy_ratio(k, theta)`

`ω′/ω = 1/(1 + k(1 − cos θ))` for a photon of energy `k = ω/m` scattered
through `theta` (radians) off an electron at rest. A 662 keV photon at 90°
keeps 288.3901 keV.

### `compton_shift(theta)`

The wavelength shift `λ′ − λ = λ_c(1 − cos θ)` in metres, independent of the
energy: 2.426310 pm at 90°.

### `klein_nishina_dcs(k, theta)`

The Klein–Nishina `dσ/dΩ` in units of `r_e²` per steradian (lab frame),
`½P²(P + 1/P − sin²θ)` with `P = ω′/ω`. Tends to `½(1 + cos²θ)` as `k → 0`.

### `klein_nishina_total(k)`

The total Klein–Nishina cross section in units of `r_e²`, in closed form;
tends to `8π/3` as `k → 0` (at very small `k` the closed form loses digits to
cancellation). As a
fraction of `σ_T`: 0.98050702 at `k = 0.01`, 0.84133815 at 0.1, 0.31748457 at
1.957 (1 MeV), 0.12275976 at 10 and 0.00303382 at 1000, where the asymptote
`(3/8k)(ln 2k + ½)` holds to 0.13%. It is half of `σ_T` at `k = 0.6902`
(352.7 keV).

### `compton_msq_spinors(k, theta, m=1.0, e=1.0)`

The spin- and polarization-averaged `|M|²` for `γe⁻ → γe⁻` in the electron rest
frame, from explicit Dirac spinors and transverse polarization vectors (both
diagrams, no `−g_{μν}` shortcut). Equals `2e⁴(ω′/ω + ω/ω′ − sin²θ)`:
2.50000050 at `k = 0.001`, 3.46786682 at `k = 1.957` (both at 60°), 188.12374900
at `k = 50`, 150°.

### `rutherford_dcs(p, theta, Z=1, m=M_E_GEV, alpha=ALPHA)`

The Rutherford cross section with relativistic kinematics for a spinless
charge of momentum `p` (GeV) off a static charge `Ze`:
`Z²α²E²/(4p⁴ sin⁴(θ/2))` in GeV⁻²/sr.

### `mott_dcs(p, theta, Z=1, m=M_E_GEV, alpha=ALPHA)`

The Mott cross section: Rutherford × `(1 − β² sin²(θ/2))`, in GeV⁻²/sr. At
1 GeV and 90° the ratio to Rutherford is 0.50000013.

### `mott_spin_factor_spinors(p, theta, m=M_E_GEV)`

`½Σ_spins|ū(p′)γ⁰u(p)|²/(4E²)` from explicit spinors, which reproduces the
Mott factor: 0.75 at `p = m_e`, 90° (`β² = ½`); 0.50000013 at 1 GeV, 90°;
0.00759638 at 1 GeV, 170°; and `1 − β² = (m/E)² = 2.6112 × 10⁻⁷` for 1 GeV
backscattering.

### `bhabha_msq_spinors(p1, p2, p3, p4, m=M_E_GEV, e=1.0, relative_sign=-1)`

`¼Σ|M|²` for `e⁻(p1)e⁺(p2) → e⁻(p3)e⁺(p4)` from explicit spinors,
`M = e²{[ū₃γ^μu₁][v̄₂γ_μv₄]/t + relative_sign·[ū₃γ^μv₄][v̄₂γ_μu₁]/s}`. Fermi
statistics fixes `relative_sign = −1`. At `√s = 10 GeV`, `cos θ = 0.5`: 42.25
with the physical sign and 60.25 with `+1`.

### `bhabha_msq_massless(s, t, u, e=1.0)`

`2e⁴[(s² + u²)/t² + 2u²/(st) + (t² + u²)/s²]`: t-channel, interference and
s-channel, masses neglected. At `√s = 10 GeV`, `cos θ = 0.5`, the three terms
are `50 − 9 + 1.25 = 42.25` (in units of `e⁴`); at 90° the total is `9e⁴`. The
t-channel term is `e⁺e⁻ → μ⁺μ⁻` with `s ↔ t` (crossing).

### `bhabha_dcs(sqrt_s, cos_theta, alpha=ALPHA)`

The Bhabha `dσ/dΩ = |M|²/(64π²s)` in the CM frame with `e² = 4πα`, masses
neglected, in GeV⁻²/sr.

Theory: [THEORY.md, Chapter 10](THEORY.md#chapter-10--more-qed-processes-compton-mott-and-bhabha).

---

## Chapter 11 — Radiative Corrections: Loops, Regularization and Running α

The notebook [notebooks/ch11-running-alpha.ipynb](notebooks/ch11-running-alpha.ipynb)
plots the cutoff-regulated bubble and the slope of its logarithm, plots the
electron's vacuum polarization from the Uehling regime to the Z mass with its
leading-log approximations, runs `1/α` with lepton loops (and, at leading
log, with quark loops for two choices of quark masses), shows the electron's
`g − 2` converging order by order to the measured value, and plots the
initial-state soft-photon radiator against the collision energy.

### `M_Z_GEV`, `LEPTON_MASSES_GEV`, `A_E_C3`, `A_E_C4`

The Z mass, 91.1876 GeV (the LEP average, the PDG value through 2023); the
charged-lepton masses in GeV (`"e"`, `"mu"`, `"tau"`, from CODATA 2022; `"e"`
is `M_E_GEV`); and the three- and four-loop coefficients of
`a_e`, `C₃ = 1.181241` (Laporta and Remiddi 1996) and `C₄ = −1.912246`
(Laporta 2017).

### `euclidean_bubble_cutoff(cutoff, m)`

`∫d⁴k_E/(2π)⁴ (k² + m²)⁻²` with `|k_E| < Λ`, closed form
`[ln(1 + Λ²/m²) − Λ²/(Λ² + m²)]/16π²`; dimensionless. 0.02295572 at `Λ/m = 10`
and 0.08115518 at 1000; its coefficient of `ln Λ²` is `1/16π² = 0.006333`, the
same as the coefficient of `ln μ²` in dimensional regularization.

### `vacuum_polarization(q, m, charge=1.0, n_colours=1, alpha=ALPHA)`

The renormalized one-loop vacuum polarization `Π̂(−Q²)` of a fermion of mass
`m` (GeV), charge `charge` (units of `e`) and `n_colours` colours, at spacelike
momentum transfer `Q = q` (GeV); dimensionless and vectorized. Closed form
`(α/3π)N_cQ_f²[−5/3 + r + (1 − r/2)β ln((β + 1)/(β − 1))]`, `r = 4m²/Q²`,
`β = √(1 + r)`, with a power series below `Q² = 0.1m²` (the internal helper
`_ch11_bubble_integral`). For the electron: `5.9062062 × 10⁻⁶` at
`Q = 10⁻⁴ GeV`, `1.0446200 × 10⁻²` at 1 GeV and `1.7434663 × 10⁻²` at `M_Z`.

### `vacuum_polarization_leading_log(q, m, charge=1.0, n_colours=1, alpha=ALPHA)`

The leading log `(α/3π)N_cQ_f² ln(Q²/m²)`. Useless near and below `2m`, and
below `Q = m` it even has the wrong sign (for the electron at `Q = 10⁻⁴ GeV`
it is −2.525985 × 10⁻³);
above 1 GeV, subtracting `(5/3)(α/3π)` matches the exact result.

### `alpha_running(q, fermions=None, leading_log=True, alpha=ALPHA)`

The effective coupling `α(Q²) = α/(1 − Σ_fΠ̂_f(−Q²))` at spacelike `Q = q`
(GeV). `fermions` is a list of `(mass GeV, charge, colours)`, by default the
three charged leptons; `leading_log=False` uses the full one-loop
`vacuum_polarization`. At `M_Z`: `1/α = 134.470` (leading log) and 134.647 (one
loop) from the electron alone; 132.200 and 132.730 from all three leptons,
`Δα_lep = 0.03142`. The measured `1/α(M_Z) = 128.9` then needs
`Δα_had = 0.0279`. At `Q = 10 GeV`, the one-loop lepton value is 134.120.

### `electron_anomaly_c2()`

The two-loop coefficient
`C₂ = 197/144 + π²/12 − (π²/2) ln 2 + (3/4)ζ(3) = −0.328478965579` of `(α/π)²`
in `a_e`.

### `electron_anomaly_qed(order, alpha=ALPHA)`

The mass-independent QED part of `a_e = (g − 2)/2` through `(α/π)^order`,
`order = 1…4`. Order 1 is Schwinger's `α/2π = 0.0011614097321`; then
0.0011596374270, 0.0011596522312 and 0.0011596521756, which differ from the
measured `a_e = 0.00115965218046` (CODATA 2022) by `+1.758 × 10⁻⁶`,
`−1.475 × 10⁻⁸`, `+5.078 × 10⁻¹¹` and `−4.892 × 10⁻¹²`.

### `electron_anomaly_heavy_vp(m_heavy, alpha=ALPHA)`

The leading contribution of a heavy-lepton vacuum-polarization loop inside
the vertex, `(1/45)(m_e/M)²(α/π)²`, valid for `M ≫ m_e`. The muon and tau
together add `2.814 × 10⁻¹²`, leaving theory and measurement `2.08 × 10⁻¹²`
apart, 1.8 parts per billion.

### `isr_radiator(sqrt_s, m=None, alpha=ALPHA)`

The soft-photon radiator `β = (2α/π)[ln(s/m²) − 1]` of an `e⁺e⁻` (by default)
initial state at CM energy `sqrt_s` (GeV): the soft-photon spectrum is
`dP ≈ β dω/ω`. `β = 0.0877` at `√s = 10.58 GeV`, so at first order about one
event in five (`β ln 10 = 0.202`) radiates a photon with `1% < ω/E < 10%`;
resumming soft emissions (`βx^{β−1}dx`) gives `0.1^β − 0.01^β = 0.149`.

Theory: [THEORY.md, Chapter 11](THEORY.md#chapter-11--radiative-corrections-loops-regularization-and-running-α).

---

## Chapter 12 — Symmetry Breaking: Goldstone Bosons and the Higgs Mechanism

The notebook [notebooks/ch12-symmetry-breaking.ipynb](notebooks/ch12-symmetry-breaking.ipynb)
draws the O(2) Mexican hat with eight numerical vacua from eight seeds, plots
the fluctuation spectrum at the numerical minimum for `N = 1…6` (always
`N − 1` zeros and one `2μ²`), plots the Abelian Higgs photon mass against the
coupling, and builds the electroweak gauge-boson masses, then plots the
tree-level W mass against the value of `1/α` used as input, with the measured
mass for comparison.

### `G_FERMI`

The Fermi constant `G_F/(ħc)³` in GeV⁻² from CODATA 2022 (1.1663787 × 10⁻⁵).

### `mexican_hat_potential(phi, mu=1.0, lam=1.0)`

The O(N) potential `V(φ) = −½μ²|φ|² + ¼λ|φ|⁴` for a real N-vector along the
last axis of `phi`; `μ` in mass units, `λ` dimensionless, `V` in mass⁴.

### `mexican_hat_minimum(n, mu=1.0, lam=1.0, seed=0)`

Minimizes the O(n) potential with BFGS from a seeded random start and
returns the minimizing n-vector. Its length is the vev `v = μ/√λ`
(2.82842712 for `μ = 2`, `λ = 0.5`); its direction is exactly the start's,
because the gradient of `V` is radial and BFGS stays on that ray.

### `hessian_fd(func, x0, h=1e-4)`

The central-difference Hessian `∂²f/∂x_i∂x_j` of a scalar function at `x0`, as
a symmetric `(n, n)` array.

### `mexican_hat_spectrum(n, mu=1.0, lam=1.0, seed=0)`

The squared masses (ascending) of the `n` fluctuation modes about the
numerical minimum: the eigenvalues of the finite-difference Hessian. For
`μ = 2`, `λ = 0.5` and `N = 1…4`: `N − 1` zeros (to the `10⁻⁵` finite-difference
noise) and one `m² = 2μ² = 8`, so `m_h = √2μ`.

### `gauge_boson_mass_matrix(generators, vacuum)`

The gauge-boson mass² matrix `M²_ab = Φ₀†{X_a, X_b}Φ₀` from `|D_μΦ|²` with
`D_μ = ∂_μ − iΣ_aA^a_μX_a`, for Hermitian generators that include their
couplings and a complex vacuum vector `Φ₀`. Returns a real symmetric matrix in
GeV²; its eigenvalues are the `m²`. In the Abelian Higgs model
(`[e * np.eye(1)]`, `[v/√2]`) it gives `m_A = ev`: 1.5 for `e = 0.3`, `v = 5`.
With the electroweak generators it gives the masses 0, 79.9596, 79.9596 and
91.1876 GeV (photon, two W's, Z), `ρ = 1`, and the photon
`0.4807 W³ + 0.8769 B = sin θ_W W³ + cos θ_W B`.

### `electroweak_vev(g_fermi=G_FERMI)`

The Higgs vacuum expectation value `v = (√2 G_F)^{−1/2} = 246.22 GeV`.

### `electroweak_tree_level(alpha_mz, m_z=None, g_fermi=G_FERMI)`

Tree-level electroweak parameters from the inputs `(α(M_Z), G_F, M_Z)`, using
`sin²2θ_W = 4πα/(√2 G_F M_Z²)`. Returns a dict with `v`, `sin2_theta_w`, `g`,
`g_prime`, `m_w` (GeV) and `generators`, the four SU(2) × U(1) generators
acting on the Higgs doublet (hypercharge ½). With `α(M_Z) = 1/128.9`:
`sin²θ_W = 0.2311`, `g = 0.6495`, `g′ = 0.3561`, `m_W = 79.96 GeV`, 0.52% below
the measured 80.377 GeV; with `α(0) = 1/137.036` instead, `m_W = 80.94 GeV`.

### `higgs_doublet_vacuum(v)`

The Higgs doublet vacuum `Φ₀ = (0, v/√2)` (GeV) as a complex 2-vector.

Theory: [THEORY.md, Chapter 12](THEORY.md#chapter-12--symmetry-breaking-goldstone-bosons-and-the-higgs-mechanism).

---

## The shared core

The top of [`qft.py`](qft.py) holds a small core shared with the other
quantum courses: constants, a finite-difference toolkit for one-dimensional
Hamiltonians, and linear-algebra helpers. This course uses the grid tools in
Chapter 4 (an oscillator's correlator from a grid Hamiltonian) and the
operator helpers throughout.

### Constants

`HBAR`, `H_PLANCK` (J s), `C_LIGHT` (m/s), `K_B` (J/K), `E_CHARGE` (C), `M_E`,
`M_P` (kg), `ALPHA` (`≈ 1/137.036`), `EV` (J per eV), `A0` (Bohr radius, m),
`HARTREE_EV` (the Hartree energy in eV) and `HBARC_MEV_FM` (`ħc = 197.327 MeV fm`), all from
CODATA 2022 through `scipy.constants`.

### `grid(n, length, centered=True)`

`n` equally spaced interior points of a box of the given length, and the
spacing `h = length/(n + 1)`. Returns `(x, h)`; with `centered=True` the box is
`[−L/2, L/2]`.

### `fd_hamiltonian(potential, h, mass=1.0, hbar=1.0)`

The second-order finite-difference `H = −ħ²/(2m) d²/dx² + V` on a uniform grid
with Dirichlet walls, as a dense matrix; `potential` is the array `V(x_i)`.

### `eigenstates(hamiltonian, k=None, h=None)`

The lowest `k` eigenvalues and eigenvectors (columns) of a Hermitian matrix;
with the grid spacing `h`, eigenvectors are normalized so that
`Σ|ψ|²h = 1`. For the oscillator `V = x²/2` on `grid(600, 12.0)`, the
correlator `Σ_n|⟨0|x|n⟩|²e^{−i(E_n − E₀)t}` at `t = 2` is
`−0.20802 − 0.45465i`, against the exact `e^{−2i}/2 = −0.20807 − 0.45465i`.

### `evolve(hamiltonian, psi0, t, hbar=1.0)`

`ψ(t) = exp(−iHt/ħ)ψ(0)` through the eigendecomposition of `H`.

### `norm_on_grid(psi, h)`

`Σ|ψ|²h`, the norm of a grid wave function.

### `dagger(a)`, `commutator(a, b)`, `anticommutator(a, b)`

The conjugate transpose, `[A, B] = AB − BA` and `{A, B} = AB + BA`. Chapter 7
uses them for the Jordan–Wigner algebra and `[H, N] = 0`.

### `kron(*ops)`

The Kronecker product of any number of operators, left to right. Chapter 3
builds the multi-site Fock Hamiltonian with it, Chapter 7 the Jordan–Wigner
strings.

### `expectation(op, state)`

`⟨ψ|A|ψ⟩` for a state vector, or `Tr(ρA)` for a density matrix.

### `partial_trace(rho, dims, keep)`

The reduced density matrix of the subsystems listed in `keep`, for a density
matrix on a tensor product with the given dimensions.

### `SIGMA_0`, `SIGMA_X`, `SIGMA_Y`, `SIGMA_Z`, `PAULI`

The identity and the Pauli matrices (complex 2 × 2), and the tuple
`(σ_x, σ_y, σ_z)`. The gamma matrices of Chapter 7 and the SU(2) generators of
Chapter 12 are built from them.
