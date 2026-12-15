# An Introduction to Quantum Mechanics — Documentation

> Companion text: [THEORY.md](THEORY.md). It has the derivations behind each
> chapter, the closed forms the numerics are checked against, exercises with
> answers, and self-checking worked examples (`make theory`).

A first course in quantum mechanics, from Planck's radiation law to Bell's
theorem. The thread: each chapter turns one physical question into a
linear-algebra problem on a grid or a small matrix, solves it numerically,
and checks the number against the closed form. The same finite-difference
Hamiltonian serves the box, the oscillator and the radial equation; the same
three-point stencil on a logarithmic grid serves hydrogen and helium;
scattering uses transfer matrices.

The course is light on programming. All of its code is one module,
[`qm.py`](qm.py), which the twelve chapter notebooks in
[`notebooks/`](notebooks/) import. The notebooks draw the plots, run the
parameter sweeps and end with a few things to try. Every number that
THEORY.md or this file quotes is computed by `qm.py` and checked by
[`theory_examples.py`](theory_examples.py), which needs only NumPy and SciPy.

```bash
make deps     # python3 -m pip install -r requirements.txt (NumPy, SciPy, matplotlib, Jupyter)
make run      # execute all 12 notebooks into out/
make theory   # THEORY.md's worked examples, self-checking (no Jupyter needed)
make clean    # remove out/ and caches
```

Units: SI where physical constants appear; model units (`ħ = m = 1`,
oscillator units, atomic units) inside the calculations, as each section
says. The numbers below come from x86-64 Linux, Python 3.11, NumPy 2.4 and
SciPy 1.17, with CODATA 2022 constants from `scipy.constants`.

---

## Table of Contents

1. [Why Quantum: Planck, Photons and de Broglie Waves](#chapter-1--why-quantum-planck-photons-and-de-broglie-waves)
2. [The Wave Function and the Schrödinger Equation](#chapter-2--the-wave-function-and-the-schrödinger-equation)
3. [Observables, Operators and Uncertainty](#chapter-3--observables-operators-and-uncertainty)
4. [Square Wells and Bound States](#chapter-4--square-wells-and-bound-states)
5. [The Harmonic Oscillator](#chapter-5--the-harmonic-oscillator)
6. [Scattering in One Dimension: Steps, Barriers and Tunneling](#chapter-6--scattering-in-one-dimension-steps-barriers-and-tunneling)
7. [Dirac Notation and Two-Level Systems](#chapter-7--dirac-notation-and-two-level-systems)
8. [Spin One-Half](#chapter-8--spin-one-half)
9. [Angular Momentum in Three Dimensions](#chapter-9--angular-momentum-in-three-dimensions)
10. [The Hydrogen Atom](#chapter-10--the-hydrogen-atom)
11. [Approximation Methods: Perturbation Theory and the Variational Principle](#chapter-11--approximation-methods-perturbation-theory-and-the-variational-principle)
12. [Identical Particles, Entanglement and Bell's Theorem](#chapter-12--identical-particles-entanglement-and-bells-theorem)
13. [The shared core](#the-shared-core)

---

## Chapter 1 — Why Quantum: Planck, Photons and de Broglie Waves

The notebook [notebooks/ch01-planck-and-photons.ipynb](notebooks/ch01-planck-and-photons.ipynb)
plots Planck's law against Rayleigh–Jeans at three temperatures and shows
that their ratio is exactly `(eˣ − 1)/x`. It marks Wien's peak `b/T` on the
`B_λ` curves and integrates the spectrum to recover `σT⁴`. It then draws
Einstein's stopping-voltage lines for two work functions, with slope `h/e`,
and the de Broglie wavelength from 10 meV to 1 MeV together with its
relativistic correction. Last, it builds a two-slit pattern one seeded
detection at a time. SI units throughout (Hz, m, K), except where a name
ends in `_ev`.

### `planck_radiance_nu(nu, temperature)`

Planck's spectral radiance per unit frequency,
`B_ν(T) = (2hν³/c²)/(e^{hν/kT} − 1)`, in W m⁻² sr⁻¹ Hz⁻¹; vectorized over
`nu` (Hz), `temperature` in K. It uses `expm1`, so it stays accurate for
`hν ≪ kT`.

### `rayleigh_jeans_radiance_nu(nu, temperature)`

The classical radiance `2ν²k_BT/c²` (same units), the `hν ≪ kT` limit of
Planck's law. It grows as `ν²` without bound. The ratio to Planck's law at
`hν/kT = 0.01, 1, 10` is 1.00502, 1.71828 and 2202.5.

### `planck_radiance_lambda(wavelength, temperature)`

Planck's radiance per unit wavelength, `B_λ = (2hc²/λ⁵)/(e^{hc/λkT} − 1)`,
in W m⁻² sr⁻¹ m⁻¹, with `wavelength` in m.

### `wien_peak_x(power=5)`

The root `x > 0` of `x = power·(1 − e^{−x})`, by `brentq`. `power=5` locates
the peak of `B_λ`, `x = 4.9651142317`. `power=3` locates the peak of `B_ν`,
`x = 2.821439`. The two differ because the densities are per unit `λ` and
per unit `ν`.

### `wien_displacement_constant()`

Wien's constant `b = hc/(x k_B)` with `x = wien_peak_x(5)`:
`b = 2.8977720 mm K`, equal to the CODATA value.

### `planck_integral()`

`∫₀^∞ x³/(eˣ − 1) dx` by adaptive quadrature: 6.493939402267, which is
`π⁴/15`.

### `stefan_boltzmann_from_planck()`

`σ = 2πk_B⁴I/(h³c²)`, with `I` the numerical integral above:
5.670374 × 10⁻⁸ W m⁻² K⁻⁴, equal to CODATA's Stefan–Boltzmann constant to
`10⁻¹¹`.

### `photon_energy_ev(wavelength)`

`E = hc/λ` in eV, with `λ` in m. A 400 nm photon carries 3.0996 eV;
`hc = 1239.84198 eV nm`.

### `stopping_voltage(wavelength, work_function_ev)`

Einstein's law `eV_s = hc/λ − φ`, returned as `V_s` in volts and clipped to
0 below threshold. For `φ = 2.28 eV` (about that of sodium):
`V_s(400 nm) = 0.8196 V`, `V_s(250 nm) = 2.6794 V`, and 0 at 550 nm. The
threshold is at 543.8 nm.

### `de_broglie_wavelength(kinetic_energy_ev, mass=M_E, relativistic=False)`

`λ = h/p` in m for a particle of the given kinetic energy (eV) and mass
(kg). By default `p = √(2mK)`; `relativistic=True` uses
`pc = √(K² + 2Kmc²)`. For an electron at 100 eV, 0.1226426 nm
(relativistic 0.1226366 nm, shorter by about `K/(4mc²)`). At the 54 eV of
Davisson and Germer it is 0.1669 nm, which puts the first maximum on the
0.215 nm nickel rows at 50.9°.

### `double_slit_intensity(y, wavelength, slit_separation, screen_distance, slit_width=0.0)`

The Fraunhofer two-slit intensity on a screen,
`cos²(πd sinθ/λ) · sinc²(πw sinθ/λ)` with `sinθ = y/√(y² + L²)`,
normalized to 1 at `y = 0`. All lengths in m; vectorized over `y`. With the
default `slit_width=0` the slits are points and there is no envelope.

### `fringe_spacing(wavelength, slit_separation, screen_distance)`

The small-angle fringe spacing `Δy = λL/d` in m. For a HeNe laser
(632.8 nm), `d = 0.25 mm` and `L = 1 m` it is 2.5312 mm. The maxima of
`double_slit_intensity` over ±12 mm are spaced 2.5313 mm on average; the
0.13 μm excess is the difference between `sinθ` and `tanθ` at the outer
fringes.

Theory: [THEORY.md, Chapter 1](THEORY.md#chapter-1--why-quantum-planck-photons-and-de-broglie-waves).

---

## Chapter 2 — The Wave Function and the Schrödinger Equation

The notebook [notebooks/ch02-schrodinger-equation.ipynb](notebooks/ch02-schrodinger-equation.ipynb)
propagates a free Gaussian packet exactly by FFT. Its snapshots lie on the
closed form, the width follows `σ(t)`, the centre moves at `ħk₀/m`, and the
norm stays 1 to round-off. It reads the chirp off the unwrapped phase and
compares the local wave number with the velocity field. It draws the
probability current at `t = 3` against `ρv`, checks the continuity equation,
and shows a real packet that spreads in place. Last, it sweeps the grid
spacing of the finite-difference Hamiltonian and plots how far the packet
lags behind the exact one. Units `ħ = m = 1` by default; every function
takes `mass` and `hbar`.

### `fft_periodic_grid(n, length)`

`n` points of the periodic box `[−L/2, L/2)` and the matching angular wave
numbers for `np.fft`. Returns `(x, dx, k)`. The worked example uses
`n = 4096`, `L = 200`, so `dx = 0.04883`.

### `gaussian_packet(x, sigma0, k0=0.0, x0=0.0)`

The normalized Gaussian `(2πσ₀²)^{−1/4} exp(−(x − x₀)²/(4σ₀²) + ik₀x)`.
`σ₀` is the standard deviation of `|ψ|²`, and `k₀` the mean wave number
(1/length). A real packet (`k0=0`) has `⟨p⟩ = 0` and carries no current
at `t = 0`; once evolved it acquires a chirp and a current odd in `x`,
outward on both sides (max `|j| = 0.0417` at `t = 5`), with zero total.

### `free_gaussian_exact(x, t, sigma0, k0=0.0, x0=0.0, mass=1.0, hbar=1.0)`

The closed-form free evolution of `gaussian_packet`, with
`s_t = σ₀(1 + iħt/(2mσ₀²))`. It is the reference the FFT propagation is
checked against; they agree to better than `10⁻¹²`.

### `gaussian_width(t, sigma0, mass=1.0, hbar=1.0)`

`σ(t) = σ₀√(1 + (ħt/(2mσ₀²))²)`, vectorized over `t`. For `σ₀ = 1` it is
1.41421356, 2.69258240 and 5.09901951 at `t = 2, 5, 10`.

### `free_evolve_fft(psi, dx, t, mass=1.0, hbar=1.0)`

Exact free propagation on a periodic grid: each Fourier component is
multiplied by `e^{−iħk²t/(2m)}`. It is unitary to round-off and needs no
time step. It stays exact as long as the packet stays clear of the box
edges. It is the kinetic half of a split-operator step.

### `position_moments(psi, x)`

`(norm, ⟨x⟩, Δx)` of `ψ` on a uniform grid, by Riemann sums; `⟨x⟩` and
`Δx` use `|ψ|²/norm`. For the packet with `k₀ = 2` the centre is at
`2t` and the norm stays within `10⁻¹⁴` of 1.

### `probability_current(psi, dx, mass=1.0, hbar=1.0, spectral=True)`

`j = (ħ/m) Im(ψ*∂ₓψ)`, in probability per unit time. With `spectral=True`
the derivative is taken by FFT, which is exact for a periodic band-limited
`ψ`: at `t = 3`, `∫j dx = 2.0000000000 = ⟨p⟩/m`. `spectral=False` uses
central differences (`np.gradient`). Their flux integrates to
`⟨sin(k dx)⟩/dx` instead of `⟨k⟩`: 1.9962275903, 0.19% too low.

The naive alternative is evolution with the dense `fd_hamiltonian` of the
core. At `h = 0.1` it puts the packet at 9.921057 instead of 10 at `t = 5`.
That is exactly the lattice group velocity `ħ sin(kh)/(mh)` averaged over
the packet.

Theory: [THEORY.md, Chapter 2](THEORY.md#chapter-2--the-wave-function-and-the-schrödinger-equation).

---

## Chapter 3 — Observables, Operators and Uncertainty

The notebook [notebooks/ch03-uncertainty.ipynb](notebooks/ch03-uncertainty.ipynb)
computes the momentum distribution of the Chapter 2 Gaussian and follows
`Δx·Δp` in time against `√(1 + (t/2)²)/2`. For the infinite well it plots
the momentum densities of the lowest states on a log-log scale, with their
`p⁻⁴` tail, and compares `Δx·Δp` for `n = 1 … 5` with
`ħ√(n²π²/12 − 1/2)`. A convergence plot shows the finite-difference
estimate of `Δp` converging at second order and the FFT estimate at first.
Last, it puts `[X, P]` on a grid: the expectation over every sine mode,
`cos(mπ/(n + 1))`, and a histogram of the Robertson ratio for 500 seeded
random states. Units `ħ = 1`; momenta in `ħ`/length.

### `momentum_distribution(psi, x, hbar=1.0, pad=1)`

The momentum-space wave function `φ(p)` by FFT of `ψ` on a uniform grid,
with the phase factor of the grid origin. `ψ` is zero-padded to
`pad·len(ψ)` points, which refines the `p` grid. Returns `(p, φ)` sorted
by `p` and normalized so that `Σ|φ|²Δp = 1`. For a Gaussian it matches the
closed form to `10⁻¹²`.

### `momentum_spread_fft(psi, x, hbar=1.0, pad=1)`

`(⟨p⟩, Δp)` from `momentum_distribution`. It has spectral accuracy for
smooth `ψ` that vanishes at the grid ends: for the `σ₀ = 1`, `k₀ = 2`
Gaussian it gives `⟨p⟩ = 2`, `Δp = 0.5`. For the infinite-well state, whose
kinks at the walls give `|φ|² ∝ p⁻⁴`, it converges only at first order
(error ratio 2 when `h` halves).

### `momentum_spread_fd(psi, h, hbar=1.0)`

`(⟨p⟩, Δp)` by finite differences with `ψ = 0` just outside the grid:
`⟨p²⟩ = ħ²Σ|ψ_{j+1} − ψ_j|²/h`, which is the kinetic energy of
`fd_hamiltonian` times `2m`. For the infinite-well ground state (`L = 1`)
the product `Δx·Δp` converges at second order to
`√(π²/12 − 1/2) = 0.56786181`. It is 0.56786035 at `n = 399`.

### `fd_momentum_matrix(n, h, hbar=1.0)`

The Hermitian central-difference momentum matrix `P = −iħ d/dx` on `n`
points with Dirichlet walls. With `X = diag(x)`, `[X, P] = (iħ/2)(S + S†)`,
so its trace is 0. On the `n = 199`, `h = 0.1` grid its expectation over the
`k₀ = 2` Gaussian is `0.97884226 iħ`, and over the top lattice mode
`−0.99987663 iħ`.

### `operator_spread(op, state)`

`ΔA = √(⟨A²⟩ − ⟨A⟩²)` for a Hermitian matrix and a normalized state
vector, in the units of `A`.

### `robertson_bound(a, b, state)`

The right-hand side of Robertson's inequality, `½|⟨[A, B]⟩|`. For every
state, `operator_spread(A)·operator_spread(B)` is at least this. The lattice
Gaussian reaches 1.000026 times the bound; 500 random states stay at least
453 times above it.

Theory: [THEORY.md, Chapter 3](THEORY.md#chapter-3--observables-operators-and-uncertainty).

---

## Chapter 4 — Square Wells and Bound States

The notebook [notebooks/ch04-square-wells.ipynb](notebooks/ch04-square-wells.ipynb)
solves the finite well `a = 1`, `V₀ = 32` graphically, plotting the even and
odd branches against the quarter circle with the six roots marked. It draws
the six grid eigenfunctions at their energies inside the well. It plots the
bound-state count against `z₀` next to `⌈2z₀/π⌉`, and the error of the
ground state against `h` with the edge point averaged and with the step
sampled naively. It shrinks the box to show the top level rising through
zero, and shrinks the well at fixed area to reach the delta well. Units
`ħ = m = 1` by default. The finite well is `V = −V₀` for `|x| < a`, so its
half-width is `a`.

### `infinite_well_energy(n, length, mass=1.0, hbar=1.0)`

`E_n = n²π²ħ²/(2mL²)`, vectorized over `n`. For an electron in a 1 nm box
(`mass=M_E`, `hbar=HBAR`, `length=1e-9`, converted to eV) `E₁ = 0.37603 eV`.

### `finite_well_z0(a, v0, mass=1.0, hbar=1.0)`

The dimensionless strength `z₀ = a√(2mV₀)/ħ`; 8 for `a = 1`, `V₀ = 32`.

### `finite_well_bound_count(z0)`

`⌈2z₀/π⌉`, the number of bound states; at least 1 for any `z₀ > 0`, and 6
for `z₀ = 8`.

### `finite_well_energies(a, v0, mass=1.0, hbar=1.0)`

The bound-state energies by `brentq` on the even and odd conditions
`z tan z = √(z₀² − z²)` and `−z cot z = √(z₀² − z²)`, written without `tan`
and `cot` so they stay finite on each bracket `[kπ/2, (k + 1)π/2]`. Returns
`E = ħ²z²/(2ma²) − V₀`, ascending and negative. For `a = 1`, `V₀ = 32`:
−31.02633712, −28.11937471, −23.32709173, −16.75681466, −8.67094412,
−0.34051732.

### `finite_well_potential(x, a, v0, edge_average=True)`

The sampled well. With `edge_average=True` a grid point exactly on an edge
`|x| = a` gets `−V₀/2`, which restores second-order convergence.
`edge_average=False` samples the step naively and converges only at first
order. At `h = 0.01` the naive error is 54.6 times larger, at the same
cost.

### `finite_well_fd_energies(a, v0, box_length, n, k=None, edge_average=True, mass=1.0, hbar=1.0)`

The lowest `k` eigenvalues of `fd_hamiltonian` for the well centred in a
Dirichlet box, on `n` interior points (spacing `box_length/(n + 1)`). The
matrix is tridiagonal, so `eigh_tridiagonal` does the work. Returns
`(energies, h)`. In a box `L = 10`, Richardson's extrapolation from
`h = 0.02` and `0.01` agrees with root finding to `10⁻⁵` for levels 0–4.
In a box `L = 3` only five eigenvalues are negative, and level 5 sits at
+0.5771.

### `delta_well_energy(alpha, mass=1.0, hbar=1.0)`

The single bound state of `V = −αδ(x)`, `E = −mα²/(2ħ²)`: −0.5 for
`α = 1`. A finite well of half-width `10⁻⁶` and the same area gives
−0.499999.

Theory: [THEORY.md, Chapter 4](THEORY.md#chapter-4--square-wells-and-bound-states).

---

## Chapter 5 — The Harmonic Oscillator

The notebook [notebooks/ch05-harmonic-oscillator.ipynb](notebooks/ch05-harmonic-oscillator.ipynb)
draws the first six Hermite functions in the parabola, and `|ψ₄₀|²` against
the classical density. It shows the truncated `[a, a†]` and
`(x² + p²)/2` failing on the top level, and checks that the truncated `x`
yields the Gauss–Hermite nodes. A coherent state with `α = 2` gives a
Poisson distribution, a centre on the classical orbit and a space–time
density map. A squeezed packet on the grid breathes at `2ω` beside the
coherent one. Last, the notebook compares the finite-difference level
errors with `−h²(2n² + 2n + 1)/32`. Oscillator units `ħ = m = ω = 1`:
lengths in `√(ħ/mω)`, energies in `ħω`, times in `1/ω`.

### `ladder_operators(n_levels)`

The truncated `(a, a†)` in the number basis `|0⟩ … |N − 1⟩`, with
`a|n⟩ = √n|n − 1⟩`. For `N = 10` the diagonal of `[a, a†]` is
`1, …, 1, −9`: its trace must vanish.

### `oscillator_xp_matrices(n_levels)`

`x = (a + a†)/√2` and `p = i(a† − a)/√2`, truncated. `(x² + p²)/2` is
diagonal with `n + ½` except a top entry `(N − 1)/2`, which is 4.5 for
`N = 10`. The eigenvalues of the truncated `x` are the zeros of `H_N`; the
largest for `N = 10` is 3.4361591.

### `oscillator_energy(n, omega=1.0, hbar=1.0)`

`E_n = ħω(n + ½)`, vectorized over `n`.

### `hermite_function(n, x)`

The normalized eigenfunction `ψ_n(x) = (2ⁿn!√π)^{−1/2} H_n(x) e^{−x²/2}`, by
the three-term recurrence
`ψ_{k+1} = √(2/(k + 1)) xψ_k − √(k/(k + 1)) ψ_{k−1}`. This is stable for any
`n` and does not overflow. `ψ₀ … ψ₅` are orthonormal by quadrature to
`10⁻¹²`.

### `coherent_state(alpha, n_levels)`

The number-basis amplitudes `e^{−|α|²/2} αⁿ/√n!` of `|α⟩`, computed through
logarithms and truncated to `n_levels`. For `α = 2` and 60 levels the
neglected tail is below `10⁻³⁰`, and `⟨n⟩ = Var n = 4`.

### `coherent_wavefunction(alpha, x)`

The coherent state in position space, the ground state displaced to
`(x₀, p₀) = √2(Re α, Im α)`. Under the oscillator `|α⟩ → |αe^{−it}⟩`, so
`⟨x⟩(t) = √2|α| cos(t − arg α)` (`√2α cos t` for real `α`) and
`Δx·Δp = ½` at all times. On the `h = 0.05` grid,
evolved with the core's `evolve`, the packet arrives at −2.828387 after
`t = π` (exact `−2√2`), with its width intact.

### `fd_oscillator_levels(n_points, length, k=4)`

The lowest `k` eigenvalues of the finite-difference `H = p²/2 + x²/2` on
`[−L/2, L/2]`, solved in tridiagonal form. Returns `(energies, h)`. On `[−10, 10]`:
`E₀ = 0.49968730` at `h = 0.1` and 0.49992186 at `h = 0.05`. The errors fall
by 4.00–4.01 when `h` halves, and follow `−h²(2n² + 2n + 1)/32` to within
0.3%.

Theory: [THEORY.md, Chapter 5](THEORY.md#chapter-5--the-harmonic-oscillator).

---

## Chapter 6 — Scattering in One Dimension: Steps, Barriers and Tunneling

The notebook [notebooks/ch06-tunneling.ipynb](notebooks/ch06-tunneling.ipynb)
plots `R`, `T` and `|t|²` for the potential step and the barrier
transmission `T(E)` for widths 1 and 2, with transfer-matrix points on the
closed form and the resonances marked. It compares the exact and WKB
transmissions against barrier width, with their ratio tending to 4, and a
`sech²` barrier as a 6000-step staircase. It shows resonant tunneling
through two barriers against one barrier and against the naive product of
probabilities. Last, two SI examples: an electron at a thin barrier and the
STM current against the gap. Units `ħ = m = 1` unless SI is stated; every
function takes `mass` and `hbar` (energies in J and lengths in m for SI).

### `step_amplitudes(energy, v0, mass=1.0, hbar=1.0)`

The complex amplitudes `r = (k₁ − k₂)/(k₁ + k₂)` and `t = 2k₁/(k₁ + k₂)` for
a wave `e^{ik₁x}` incident on the step `V = v0` for `x > 0`. Vectorized over
energy; `k₂` is imaginary below the step. At `E = 2V₀`, `r = 0.171573` and
`t = 1.171573`.

### `step_coefficients(energy, v0, mass=1.0, hbar=1.0)`

`(R, T)` with the flux factor, `T = (k₂/k₁)|t|²` (0 below the step). At
`E = 2V₀`: `R = 0.029437`, `T = 0.970563`, `R + T = 1`, while
`|t|² = 1.372583`.

### `barrier_transmission(energy, v0, width, mass=1.0, hbar=1.0)`

The closed-form `T` of the rectangular barrier `V = v0` on `[0, width]`:
the `sinh²` form below the top, the `sin²` form above it, and
`1/(1 + mV₀a²/(2ħ²))` at `E = V₀`. Vectorized over energy (and width). For
`V₀ = 1`, `a = 1`: 0.19407250 at `E = 0.2`, 0.80904547 at `E = 1.5`.
`T = 1` at the resonances `E_n = V₀ + n²π²/(2a²)`, which for `a = 2` are
2.233701, 5.934802 and 12.103305. In SI, an electron at 1 eV on a 2 eV,
0.5 nm barrier has `T = 0.023547`.

### `transfer_matrix_scattering(energy, edges, potentials, mass=1.0, hbar=1.0)`

`(R, T)` for any piecewise-constant potential: `edges` are the `M`
interfaces and `potentials` the `M + 1` region values. It starts from an
outgoing wave on the right and matches `ψ` and `ψ′` leftwards, `O(M)` work.
Each region's waves are referred to its own left edge, so only layer
widths enter the exponentials: the barrier `[800, 801]` at `E = 0.5` gives
the same `T = 0.419974` as `[0, 1]` (the first version used absolute
positions and overflowed to `nan` there). The energy must differ from
every `V_j`. Nothing in the algorithm enforces
`R + T = 1`, which makes that a test: an 11-layer random stack (seed 1) at
`E = 0.8` gives `R = 0.134389`, `T = 0.865611`. It agrees with
`barrier_transmission` to `10⁻¹²`. A 6000-step staircase of
`sech²(x/2)` reproduces the exact `T = 7.208327 × 10⁻³` at `E = 0.5` to
`4 × 10⁻⁶`. Two barriers of width 2 with a gap of 3 transmit fully at
`E = 0.244935`, where one barrier alone passes 0.021544.

### `wkb_transmission(energy, x, potential, mass=1.0, hbar=1.0)`

The WKB estimate `exp(−2∫κ dx)`, `κ = √(2m(V − E))/ħ`, integrated by the
trapezoid rule over the forbidden part of a sampled potential. For the
rectangular barrier at `E = V₀/2` the exact result is larger by 2.1378,
3.1032, 3.8574 and 3.9996 at `a = 0.5, 1, 2, 5`. The ratio tends to the
missing prefactor `16E(V₀ − E)/V₀² = 4`. For the smooth `sech²` barrier it
is still off by a factor 1.3134.

The STM estimate needs only `κ`: for a 4.5 eV work function,
`κ = 10.8679 nm⁻¹`, and the current falls by 8.790 per ångström.

Theory: [THEORY.md, Chapter 6](THEORY.md#chapter-6--scattering-in-one-dimension-steps-barriers-and-tunneling).

---

## Chapter 7 — Dirac Notation and Two-Level Systems

The notebook [notebooks/ch07-two-level-systems.ipynb](notebooks/ch07-two-level-systems.ipynb)
checks the spectral theorem on a random 6×6 Hermitian matrix and plots
`max|U†U − 1|` and the conserved populations against time. It overlays
Rabi's formula on numerical evolution for four detunings, and draws the
detuning–time "chevron" with `P_max` as a Lorentzian. It colours the
avoided crossing `V = 0.3` by the character of the lower eigenvector, and
shows that two eigensolvers agree only up to phases until the gauge is
fixed. Last, a π pulse in SI units. Matrices are in the caller's energy
unit and times in `ħ`/(that unit); with `ħ = 1`, rates and energies share
one unit.

### `random_hermitian(n, seed=0)`

A reproducible `n × n` complex Hermitian matrix with entries of order 1,
`(M + M†)/2` from `np.random.default_rng(seed)`. With `n = 6`,
`seed = 7` its eigenvalues are −3.7781, −2.3690, −0.1787, 0.9220, 2.2881,
3.3366.

### `unitary_propagator(hamiltonian, t, hbar=1.0)`

`U(t) = e^{−iHt/ħ} = Σ_n e^{−iE_n t/ħ}|n⟩⟨n|` from the eigendecomposition. It
equals `scipy.linalg.expm(−iHt)` to `10⁻¹²`, is unitary to `10⁻¹³`, and
satisfies `U(1)U(1.5) = U(2.5)`. The notebooks also use it as a fixed time
step, applied repeatedly.

### `rabi_hamiltonian(rabi, detuning, hbar=1.0)`

The rotating-frame two-level Hamiltonian
`H = (ħ/2)(Ωσ_x + Δσ_z) = (ħ/2)[[Δ, Ω], [Ω, −Δ]]` in the basis
`(|g⟩, |e⟩)`, within the rotating-wave approximation, with the detuning
`Δ = ω − ω₀`. `Ω` and `Δ` are angular frequencies.

### `rabi_probability(t, rabi, detuning)`

Rabi's formula `P_e(t) = Ω²/(Ω² + Δ²) · sin²(√(Ω² + Δ²) t/2)` from `|g⟩`;
vectorized (broadcasts over `t` and `detuning`). For `Ω = 1`, `Δ = 0.5`:
generalized frequency 1.118034, `P_max = 0.8` at `t = 2.809926`. Numerical
evolution with `evolve` agrees at 401 times to `10⁻¹²`. On resonance a π
pulse gives `P = 1`. With `Ω/2π = 1 MHz` the π pulse takes 0.500 μs.

### `two_level_energies(e1, e2, coupling)`

The eigenvalues `(E₋, E₊) = (E₁ + E₂)/2 ∓ √(((E₁ − E₂)/2)² + |V|²)`;
vectorized. For `±ε/2` and `V = 0.3` the minimum gap is 0.6 = `2|V|` at
`ε = 0`, and the gap at `ε = ±2` is 2.088061.

### `fix_eigenvector_gauge(vectors)`

Multiplies each column by the phase that makes its largest component real
and positive; a tie, to `10⁻⁹` of the column's largest magnitude whatever
its norm, goes to the earlier component. After this, `eigh` and `eig`
eigenvectors of the same matrix agree column by column to `10⁻¹²`; before
it, only gauge-invariant quantities (`|⟨u|v⟩|`, projectors) do. It does
not help inside a degenerate eigenspace, and any gauge rule can flip when
two components are nearly equal in size.

Theory: [THEORY.md, Chapter 7](THEORY.md#chapter-7--dirac-notation-and-two-level-systems).

---

## Chapter 8 — Spin One-Half

The notebook [notebooks/ch08-spin.ipynb](notebooks/ch08-spin.ipynb) checks
the Pauli product rule exactly. On a 3D Bloch sphere it draws Larmor
precession about `z` and a flip about `x`. Seeded measurement counts
follow `cos²(Θ/2)`. A chain of `N` Stern–Gerlach filters turns a beam from
`+z` to `−z` with probability `cos^{2N}(π/(2N))`. The spinor components of
`|+x⟩` change sign under a `2π` rotation while the Bloch vector does not.
Last, the Larmor frequencies of the electron and the proton against field.
Spin operators are `S = (ħ/2)σ` (in units of `ħ` with the default
`hbar = 1`); angles in radians, fields in tesla, gyromagnetic ratios in
rad s⁻¹ T⁻¹.

### `MU_B`, `MU_N`

The Bohr and nuclear magnetons in J/T (CODATA 2022).

### `G_ELECTRON`, `G_PROTON`

The electron and proton g-factors (CODATA 2022): `−2.00231930` and
`5.58569469`. With the magnetons they give the gyromagnetic ratios.

### `spin_operators(hbar=1.0)`

`(S_x, S_y, S_z) = (ħ/2)(σ_x, σ_y, σ_z)`. `[S_x, S_y] = iħS_z` and
`S² = (3/4)ħ²` hold exactly in floating point.

### `spin_state(theta, phi)`

The spinor `(cos(θ/2), e^{iφ} sin(θ/2))` pointing along
`n̂ = (sinθ cosφ, sinθ sinφ, cosθ)`. At `θ = 60°`, `P(S_z = +ħ/2) = 0.75`.

### `bloch_vector(state)`

`(⟨σ_x⟩, ⟨σ_y⟩, ⟨σ_z⟩)` of a spinor or a 2×2 density matrix; length 1 for a
pure state, and `n̂` itself for `spin_state(θ, φ)`.

### `spin_projector(theta, phi)`

`|n̂+⟩⟨n̂+| = (1 + n̂·σ)/2`, the projector onto the `+` outcome along `n̂`.
Through a `+z → x → z` sequence, ½ passes the `x` filter and ¼ of the beam
leaves `−z`. With nine equally spaced filters from `z` to `−z`, 0.759148 of
the beam is turned around.

### `spin_rotation(angle, axis)`

`R = e^{−iϑn̂·σ/2} = cos(ϑ/2) − i sin(ϑ/2) n̂·σ` for a rotation by `angle`
about `axis` (normalized internally). It equals `expm` to `10⁻¹⁴`.
`R(2π) = −1` and `R(4π) = +1`: a spinor changes sign under one full turn.

### `gyromagnetic_ratio(g_factor, magneton)`

`|γ| = |g|μ/ħ` in rad s⁻¹ T⁻¹. With CODATA's `g` factors: electron
(`g = −2.00231930`, `MU_B`) and proton (`g = 5.58569469`, `MU_N`); their
ratio is 658.211.

### `larmor_frequency(gamma, field)`

The precession frequency `γB/(2π)` in Hz; vectorized over the field. The
electron: 28.024951 GHz/T, 9.8087 GHz at 0.35 T (X-band ESR). The proton:
42.57748 MHz/T, 127.732 MHz at 3 T (MRI).

Theory: [THEORY.md, Chapter 8](THEORY.md#chapter-8--spin-one-half).

---

## Chapter 9 — Angular Momentum in Three Dimensions

The notebook [notebooks/ch09-angular-momentum.ipynb](notebooks/ch09-angular-momentum.ipynb)
checks the angular-momentum algebra for `j = ½ … 3`. It plots the
distribution of `L_x` outcomes in each `|2, m⟩` and the polar shapes
`|Y_l^m|²` for `l ≤ 3`. It shows the Gram matrix of the harmonics reaching
the identity once the quadrature has enough points. It draws the effective
radial potentials and the level diagram of the 3D oscillator with its
degeneracies, and the vector-model cone angle with `ΔL_xΔL_y` in `|l, l⟩`.
Units of `ħ`; angles in radians.

### `angular_momentum_ladders(j)`

`(J₊, J₋)` for integer or half-integer `j`, in the basis
`m = j, j − 1, …, −j`, with
`⟨m + 1|J₊|m⟩ = √(j(j + 1) − m(m + 1))` (Condon–Shortley: real and
positive). Raises `ValueError` if `2j` is not a non-negative integer.

### `angular_momentum_matrices(j)`

`(J_x, J_y, J_z)` as `(2j + 1) × (2j + 1)` complex matrices. They satisfy
`[J_i, J_j] = iε_ijkJ_k` to `10⁻¹³`. `J² = j(j + 1)` times the identity:
2, 3.75 and 6 for `j = 1, 3/2, 2`. `J_x` has the spectrum `j … −j`, and for
`j = ½` the matrices are `σ/2`.

### `spherical_harmonic(l, m, theta, phi)`

`Y_l^m(θ, φ)` with the Condon–Shortley phase, `θ` polar and `φ` azimuthal.
It wraps `scipy.special.sph_harm_y(l, m, θ, φ)`: degree first, polar angle
first. The removed `sph_harm(m, l, φ, θ)` had both pairs swapped.
`Y_1^0(0.7, 1.9) = 0.3737038139 = √(3/4π) cos 0.7`.

### `spherical_harmonic_gram(lmax, n_theta=None, n_phi=None)`

The overlap matrix `∫Y_a*Y_b dΩ` over all `(l, m)` with `l ≤ lmax`, by
Gauss–Legendre quadrature in `cosθ` and the trapezoid rule in `φ`. Both are
exact at the default sizes (`lmax + 2` and `2lmax + 2` points). Returns
`(G, labels)`. For `lmax = 4` there are 25 harmonics, and `G` is the identity
to `10⁻¹³` on 6 × 10 points.

### `centrifugal_potential(l, r, mass=1.0, hbar=1.0)`

The barrier `l(l + 1)ħ²/(2mr²)` of the radial equation; vectorized over
`r > 0`.

### `radial_levels_uniform(potential, l, r_max, n, k=5, mass=1.0, hbar=1.0)`

The lowest `k` levels of `−ħ²u″/(2m) + [V + l(l + 1)ħ²/(2mr²)]u = Eu` with
`u(0) = u(r_max) = 0`, on `n` uniform interior points, with the
three-point stencil of the core's `fd_hamiltonian` in tridiagonal form
(`_fd_lowest_levels`, `eigh_tridiagonal`). `potential` is a callable.
Returns `(energies, eigenvectors, r, h)`. For the 3D oscillator
(`r_max = 10`, `n = 1500`) it gives 1.499993, 3.499965, 5.499915 for
`l = 0`, against `2n_r + l + 3/2`. On the Coulomb problem it shows the cusp
error of Chapter 10.

### `vector_model_angle(l, m)`

The vector model's cone half-angle `arccos(m/√(l(l + 1)))` in radians. It
never reaches zero for `l > 0`: 45° at `l = 1`, 35.26° at `l = 2`, 17.55° at
`l = 10`. In `|l, l⟩`, `ΔL_x = √(l/2)` and `ΔL_xΔL_y = l/2`, which
saturates Robertson's bound.

Theory: [THEORY.md, Chapter 9](THEORY.md#chapter-9--angular-momentum-in-three-dimensions).

---

## Chapter 10 — The Hydrogen Atom

The notebook [notebooks/ch10-hydrogen.ipynb](notebooks/ch10-hydrogen.ipynb)
plots the radial probability densities of 1s to 3d with their mean radii.
It draws the level diagram with Lyman α and the first Balmer lines, and the
Balmer series in air with a table of vacuum and air wavelengths. It runs the
log-grid solver for `l = 0 … 3`, printing energies and node counts, and
compares the grid's local spacing with a uniform grid's. It plots the
uniform-grid errors of 1s and 2p against `+h²/8` and `−h²/384`. Atomic units
(`r` in `a₀`, energies in hartree) unless eV or nm are stated.

### `RYDBERG_EV`

`R∞hc = E_h/2 = 13.605693 eV`, for an infinitely heavy nucleus.

### `reduced_mass_factor(nuclear_mass=None)`

`μ/m_e = 1/(1 + m_e/M)` for a nucleus of mass `M` in kg; 1 for `None`.
For hydrogen (`M_P`): 0.999455679.

### `hydrogen_energy_ev(n, z=1, nuclear_mass=None)`

The Bohr energies `−(μ/m_e)Z²R∞hc/n²` in eV; vectorized over `n`.
`E₁ = −13.605693 eV` for infinite mass, −13.598287 eV for hydrogen (a shift
of 7.4 meV), −54.42277 eV for He⁺ with infinite mass.

### `hydrogen_line_nm(n_lower, n_upper, z=1, nuclear_mass=M_P)`

The **vacuum** wavelength in nm of the `n_upper → n_lower` line, through
the Bohr energies with the reduced mass. Lyman α 121.568 nm, Balmer Hα
656.470 nm, Hβ 486.274 nm.

### `air_refractive_index(vacuum_nm)`

The refractive index of standard dry air from the vacuum wavelength: the
Edlén formula as revised by Birch & Downs (Morton 2000), valid from 200 nm
to 2 μm; below 200 nm (Lyman α, for instance) it raises `ValueError`, since
tables quote vacuum wavelengths there. Dividing by it gives air wavelengths: Hα 656.288 nm
(`n − 1 = 2.7625 × 10⁻⁴`), Hβ 486.138 nm. The familiar 656.28 nm is the
measured air wavelength.

### `hydrogen_radial_function(n, l, r, z=1)`

The normalized `R_nl(r)` with generalized Laguerre polynomials, `r` in `a₀`
and `R` in `a₀^{−3/2}`, `∫R²r² dr = 1`. Quadrature reproduces the norm to
`10⁻¹⁰` and the mean radii.

### `hydrogen_mean_radius(n, l)`

`⟨r⟩_nl = (3n² − l(l + 1))/2` in units of `a₀/Z`: 1.5 (1s), 6 (2s), 5 (2p),
13.5 (3s), 12.5 (3p), 10.5 (3d).

### `log_grid(n, r_min=1e-8, r_max=200.0)`

The logarithmic grid `r_i = r_min e^{x_i}`, with `x` the core's uniform grid
on `[0, ln(r_max/r_min)]`. Returns `(r, dx)`. With `n = 4000`,
`dx = 0.00593`.

### `radial_levels_log(potential, l, k=5, n=4000, r_min=1e-8, r_max=200.0, shift=-1.0)`

The lowest `k` levels of the radial equation on the log grid. With
`u = √r χ(x)` the equation becomes the generalized eigenproblem
`−½χ″ + [(l + ½)²/2 + r²V]χ = E r²χ`. It is solved by `eigsh` in
shift-invert mode around `shift`, which must lie below the lowest level.
Returns `(energies, u, r, dx)`, with `u` normalized so that `Σu²r dx = 1`.
For the Coulomb potential every level converges at second order in `dx`,
and Richardson's extrapolation leaves the `l ≥ 1` levels exact to a few
`10⁻¹²` hartree. The s levels keep a hard-sphere shift `2r_min/n³`, which is
`2 × 10⁻⁸` for 1s.

### `count_radial_nodes(u, tol=1e-8)`

The number of sign changes of a sampled radial function, ignoring the tails
where `|u| < tol·max|u|`. Each computed level has `n − l − 1`.

On a uniform grid from `r = 0` (`radial_levels_uniform`, `h = 0.02`,
`r_max = 30`) the 1s energy is −0.49995001, too high by `h²/8`; the 2p
energy, −0.12500104, is too low by only `h²/384`. This is the cusp of
`e^{−Zr}` at the nucleus.

Theory: [THEORY.md, Chapter 10](THEORY.md#chapter-10--the-hydrogen-atom).

---

## Chapter 11 — Approximation Methods: Perturbation Theory and the Variational Principle

The notebook [notebooks/ch11-approximation-methods.ipynb](notebooks/ch11-approximation-methods.ipynb)
plots the anharmonic ground energy against first- and second-order
perturbation theory for `0 ≤ λ ≤ 1`. It shows the terms and the errors of
the partial sums of the perturbation series to order 25 for three values of
`λ`: an asymptotic series. It draws the linear Stark splitting of `n = 2`
against field, the Gaussian trial energy `E(a)` with the trial and exact
densities on a log scale, and the helium energy `E(ζ)` with the ladder of
approximations down to the measured energy. `ħ = m = ω = 1` for the oscillator; atomic units for hydrogen
and helium.

### `oscillator_basis_xp(size, omega=1.0)`

`x = (a + a†)/√(2Ω)` and `p = i√(Ω/2)(a† − a)` in the first `size` number
states of an oscillator of frequency `Ω`. Products such as `x⁴` are exact in
the upper-left block only: build them at `size + 4` and truncate.

### `quartic_oscillator_levels(lam, omega2=1.0, size=120, basis_omega=None, k=4)`

The lowest `k` levels of `H = p²/2 + ω²x²/2 + λx⁴` by exact diagonalization
in a truncated oscillator basis. The basis frequency is `Ω = 1` by default,
or `Ω = 2λ^{1/3}` for the pure quartic (`omega2 = 0`). The products are
built at `size + 4`, so the kept block is exact. Converged to `10⁻¹²` by 100
states: `E₀ = 0.507256205` (`λ = 0.01`), 0.559146327 (`λ = 0.1`),
0.803770651 (`λ = 1`), and 0.667986259 for `p²/2 + x⁴`.

### `rayleigh_schrodinger_series(h0_diag, v, order, state=0)`

The energy coefficients `E⁽⁰⁾ … E⁽ᵒʳᵈᵉʳ⁾` of non-degenerate perturbation
theory for `H = H₀ + λV` with diagonal `H₀`, by the recursion
`E⁽ᵏ⁾ = ⟨0|V|ψ⁽ᵏ⁻¹⁾⟩` with intermediate normalization. It is exact if the
basis holds every state the series reaches: for `x⁴` at order `k`, number
states up to `4k`. For the anharmonic oscillator, `c₀ … c₄` are 0.5, 0.75,
−2.625, 20.8125 and −241.2890625. `c₂₅ = 1.085523 × 10³⁶` is within 0.4% of
Bender and Wu's large-order formula. At `λ = 0.1` the terms are smallest at
`k = 3`, and by order 10 the partial sum is off by more than 1.

### `gaussian_trial_energy(a, lam, omega2=1.0)`

`⟨H⟩` in the normalized trial state `ψ ∝ e^{−ax²}`:
`E(a) = a/2 + ω²/(8a) + 3λ/(16a²)`; vectorized over `a`.

### `gaussian_variational_ground(lam, omega2=1.0)`

Minimizes `gaussian_trial_energy` over `a > 0` and returns `(a*, E*)`, an
upper bound to the ground energy. Pure quartic: `a* = (3/4)^{1/3} = 0.908560`,
`E* = (3/4)^{4/3} = 0.681420`, 2.01% above the exact value. With
`ω² = 1`, `λ = 0.1`: `a* = 0.610598`, `E* = 0.560307` (+0.21%).

### `hydrogen_z_matrix_element(n1, l1, m1, n2, l2, m2)`

`⟨n₁l₁m₁|z|n₂l₂m₂⟩` in units of `a₀`, by quadrature: the radial integral
`∫R₁R₂r³ dr` times the angular integral of `Y₁* cosθ Y₂`. Zero unless
`m₁ = m₂`.

### `stark_matrix_n2()`

The matrix of `z` in the degenerate `n = 2` shell, basis
`(2s, 2p₀, 2p₊₁, 2p₋₁)`. Its only nonzero element is `⟨2s|z|2p₀⟩ = −3a₀`,
and its eigenvalues are −3, 0, 0, +3. At `F = 1 MV/m` the level splits by
±0.1588 meV.

### `helium_variational_energy(zeta, z=2)`

`E(ζ) = ζ² − 2Zζ + 5ζ/8` in hartree, for two hydrogenic 1s orbitals of
exponent `ζ`. The minimum is at `ζ = Z − 5/16 = 27/16`:
`E = −(27/16)² = −2.847656 hartree = −77.49 eV`. `ζ = Z` is first-order
perturbation theory, −2.75 hartree = −74.83 eV.

### `hartree_potential(r, dx, density)`

The electrostatic potential `(1/r)∫₀ʳρ dr′ + ∫ᵣ^∞ ρ/r′ dr′` of a spherical
charge distribution with `∫ρ dr = 1`, on a log grid. For the `ζ = 27/16`
orbital it gives `⟨1/r₁₂⟩ = 1.054689`, against `5ζ/8 = 1.054688`.

### `helium_hartree(z=2, n=4000, r_min=1e-10, iterations=40, tol=1e-12)`

The self-consistent Hartree energy of a two-electron atom in hartree, which
for the 1s² ground state is the Hartree–Fock energy. Each electron moves in
`−Z/r` plus the Hartree potential of the other; `E = 2ε − J`. Returns
`(E_total, ε, iterations)`. The grid error is `O(dx²)`: Richardson's
extrapolation from 4,000 and 8,000 intervals (`n = 3999` and `7999`
points) gives −2.8616800 hartree, with
`ε_1s = −0.91796`. That is the Clementi–Roetti limit to `10⁻⁸`. The exact
nonrelativistic −2.903724 hartree lies 0.04204 hartree (1.144 eV) lower:
the correlation energy.

### `quartic_ground_state_on_grid(lam, omega2=1.0, n=3000, length=12.0)`

The ground state of `p²/2 + ω²x²/2 + λx⁴` from the core's `fd_hamiltonian`
on `[−L/2, L/2]`. Returns `(x, h, ψ, E₀)` with `Σψ²h = 1` and `ψ > 0`. For
the pure quartic it agrees with the basis result to `5 × 10⁻⁶`. It overlaps
the Gaussian trial state to 0.99842, yet the trial puts 10.5 times too much
probability beyond `|x| = 2` (1.381 × 10⁻⁴ against 1.320 × 10⁻⁵).

Theory: [THEORY.md, Chapter 11](THEORY.md#chapter-11--approximation-methods-perturbation-theory-and-the-variational-principle).

---

## Chapter 12 — Identical Particles, Entanglement and Bell's Theorem

The notebook [notebooks/ch12-entanglement-and-bell.ipynb](notebooks/ch12-entanglement-and-bell.ipynb)
shows the joint densities of two particles in a box, as distinguishable
particles, bosons and fermions, with their separation distributions. It
draws a slice of a three-fermion Slater determinant, and the entanglement
entropy and purity of `cos t|00⟩ + sin t|11⟩`. It compares the singlet's
correlation `−cos θ` with Bell's local model, sampled with a seeded hidden
variable. It plots `|S|` along a family of CHSH angles against the local
bound, with random mixtures of local strategies, and Bob's conditional and
unconditional spin for two entangled states. Lengths in units of the box
width; spins in the basis `|↑↑⟩, |↑↓⟩, |↓↑⟩, |↓↓⟩`.

### `box_orbital(n, x, length=1.0)`

The infinite-well eigenfunction `√(2/L) sin(nπx/L)` on `[0, L]`; vectorized
over `x`.

### `two_particle_box_state(n1, n2, x, kind, length=1.0)`

`ψ(x₁, x₂)` on the grid `x × x` (rows are `x₁`) for one particle in box
state `n1` and one in `n2 ≠ n1`. `kind` is `'distinguishable'` (the plain
product), `'boson'` (symmetric) or `'fermion'` (antisymmetric), each
normalized. The fermion state vanishes on the whole diagonal.

### `mean_square_separation(psi2, x, h)`

`⟨(x₁ − x₂)²⟩ = ∫∫|ψ|²(x₁ − x₂)² dx₁dx₂` on the grid. For `n = 1, 2` on a
1200 × 1200 grid of the unit box: 0.103341 (distinguishable), 0.038450
(bosons), 0.168232 (fermions), in units of `L²`. The difference is the
exchange term `2|⟨1|x|2⟩|² = 0.064891`.

### `slater_determinant(orbitals, positions)`

The normalized Slater determinant `det[φ_i(x_j)]/√N!` for `N` orbitals
(callables) at `N` positions. Swapping two positions flips its sign, and a
repeated orbital makes it vanish.

### `schmidt_decomposition(psi, dims)`

The Schmidt form `Σ_k s_k|a_k⟩|b_k⟩` of a bipartite pure state by the SVD of
its `d_A × d_B` coefficient matrix. Returns `(s, A, B)` with `s` descending
and `Σs² = 1`. The singlet has `s = (0.707107, 0.707107)`; the state
`cos(π/8)|00⟩ + sin(π/8)|11⟩` has 0.923880 and 0.382683.

### `entanglement_entropy(psi, dims)`

`S = −Σ s_k² log₂ s_k²` in bits: 0 for a product state, 0.600876 for
`cos(π/8)|00⟩ + sin(π/8)|11⟩`, 1 for the singlet. The `s_k²` are the
eigenvalues of the reduced density matrix from the core's `partial_trace`.

### `singlet_state()`

`(|↑↓⟩ − |↓↑⟩)/√2` as a 4-vector. Each spin alone is maximally mixed,
`ρ = 𝟙/2`.

### `spin_observable(theta, phi=0.0)`

`n̂·σ` for the unit vector at polar angle `θ` and azimuth `φ`: the
±1-valued spin measurement along `n̂`.

### `spin_correlation(state, theta_a, theta_b)`

`E(a, b) = ⟨(a·σ) ⊗ (b·σ)⟩` for analyzers in the `x–z` plane at angles
`θ_a`, `θ_b` from `z`; `state` is a 4-vector or a 4 × 4 density matrix. For
the singlet `E = −cos(θ_a − θ_b)`: −1, −0.5 and 0.5 at 0°, 60° and 120°.

### `chsh_value(state, a, a2, b, b2)`

`S = E(a, b) − E(a, b′) + E(a′, b) + E(a′, b′)`. For the singlet at
`a = 0`, `a′ = π/2`, `b = π/4`, `b′ = 3π/4`, `S = −2.828427`, so
`|S| = 2√2`. A seeded search over all four angles finds nothing larger
(Tsirelson's bound).

### `chsh_local_strategies()`

All 16 deterministic local strategies `(A, A′, B, B′) ∈ {±1}⁴` with their
CHSH values `AB − AB′ + A′B + A′B′`, as a list of `((A, A′, B, B′), S)`.
Every value is ±2, so every local hidden-variable model, a mixture of
these, has `|S| ≤ 2`.

### `bob_state_after_alice_measures(state, theta)`

Bob's reduced density matrix when Alice measures along `θ` and does not
report the result, `Σ_± Tr_A[(P_± ⊗ 1)ρ(P_± ⊗ 1)]`. Returns
`(ρ_B, [p₊, p₋], [ρ_B|₊, ρ_B|₋])`; an outcome of probability 0 gets the
zero matrix as its conditional state. For the singlet, `p± = 0.5`, Bob's
conditional `⟨σ_z⟩` is `∓cos θ`, and `ρ_B = 𝟙/2` to `10⁻¹⁴` for every
`θ`: no signaling.

Theory: [THEORY.md, Chapter 12](THEORY.md#chapter-12--identical-particles-entanglement-and-bells-theorem).

---

## The shared core

The first block of `qm.py` is used by every chapter: physical constants,
grids and Hamiltonians, time evolution, and the linear-algebra helpers.
Model units are `ħ = m = 1` unless a function takes `mass` and `hbar`.

### Constants

`HBAR`, `H_PLANCK` (J s), `C_LIGHT` (m/s), `K_B` (J/K), `E_CHARGE` (C),
`M_E`, `M_P` (kg), `ALPHA` (≈ 1/137.036), `EV` (J per eV), `A0` (the Bohr
radius, 0.52917721 Å), `HARTREE_EV` (27.2114 eV) and `HBARC_MEV_FM`
(≈ 197.327 MeV fm). All come from `scipy.constants`, CODATA 2022.

### `grid(n, length, centered=True)`

`n` equally spaced interior points of a box of the given length, spacing
`h = length/(n + 1)`, so that the walls sit one step outside the grid.
Returns `(x, h)`. With `centered=True` the box is `[−L/2, L/2]`, otherwise
`[0, L]`.

### `fd_hamiltonian(potential, h, mass=1.0, hbar=1.0)`

The second-order finite-difference `H = −ħ²/(2m) d²/dx² + V` on a uniform
grid with Dirichlet walls, as a dense tridiagonal matrix; `potential` is the
array `V(x_i)`. Its eigenvalues converge as `h²` for smooth potentials, lie
below the exact ones for the free box and the oscillator, and its waves
travel at the lattice group velocity `ħ sin(kh)/(mh)`. The same matrix
serves Chapters 2–5 and 9–12.

### `eigenstates(hamiltonian, k=None, h=None)`

The lowest `k` eigenvalues and eigenvectors (columns) of a Hermitian matrix,
by `scipy.linalg.eigh`. With the grid spacing `h`, the eigenvectors are
normalized so that `Σ|ψ|²h = 1`; without it they are unit vectors.

### `evolve(hamiltonian, psi0, t, hbar=1.0)`

`ψ(t) = e^{−iHt/ħ}ψ(0)` through the eigendecomposition of `H`, exact for
any `t` and unitary to round-off. It recomputes the decomposition on every
call; for many time steps, build `unitary_propagator(H, dt)` once and apply
it repeatedly.

### `norm_on_grid(psi, h)`

`Σ|ψ|²h`, the grid version of `∫|ψ|² dx`.

### `dagger(a)`, `commutator(a, b)`, `anticommutator(a, b)`

The conjugate transpose, `AB − BA` and `AB + BA`.

### `kron(*ops)`

The Kronecker product of any number of matrices, left to right: the tensor
product of operators on `H_A ⊗ H_B ⊗ …`.

### `expectation(op, state)`

`⟨ψ|A|ψ⟩` for a state vector, or `Tr(ρA)` for a density matrix; returns a
complex number (take `.real` for a Hermitian `A`).

### `partial_trace(rho, dims, keep)`

The reduced density matrix of the subsystems listed in `keep`, for a
density matrix on subsystems of dimensions `dims`. For the singlet with
`dims = (2, 2)`, `keep = [0]` gives `𝟙/2`.

### `SIGMA_0`, `SIGMA_X`, `SIGMA_Y`, `SIGMA_Z`, `PAULI`

The identity and the Pauli matrices as complex 2×2 arrays, and the tuple
`(σ_x, σ_y, σ_z)`. Chapter 8 builds spin on them, and Chapter 12 builds
two-spin observables with `kron`.

Theory: [THEORY.md](THEORY.md), which uses these functions in every
chapter.
