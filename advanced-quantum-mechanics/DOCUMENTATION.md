# Advanced Quantum Mechanics: Concepts and Exercises — Documentation

> Companion text: [THEORY.md](THEORY.md) — the concepts behind each chapter,
> derived compactly, with worked examples and a full set of exercises whose
> answers are checked by a program (`make theory`).

This is a second course in quantum mechanics, built around worked
problems. Every chapter is a concept plus a set of exercises worked in
full: the module computes the objects (operators, propagators, phases,
cross sections) and the theory program checks each exercise answer, so the
exercises are part of the tested text.

The course has two layers. [`aqm.py`](aqm.py) is one module of plain
functions, grouped by chapter, that builds every object the course needs:
density matrices and POVMs, rotation and time-reversal operators,
Clebsch–Gordan tables, propagators, phase shifts, path-integral kernels,
Lindblad generators, quantum circuits and Dirac matrices.
[`theory_examples.py`](theory_examples.py) imports it and checks every
number THEORY.md quotes. On top of the module sit twelve Jupyter notebooks
in [`notebooks/`](notebooks/), one per chapter. They import the same
functions and turn them into plots, parameter sweeps and explorations, and
where it fits they let you work through one of the chapter's exercises
numerically. Any number a notebook states in its text is one THEORY.md
quotes and the theory program checks.

```bash
make deps     # python3 -m pip install -r requirements.txt (numpy, scipy, matplotlib, jupyter)
make run      # execute all twelve notebooks into out/
make theory   # THEORY.md's worked examples and exercise answers, self-checking (no Jupyter)
```

Units: each function says which. Most model calculations use `ħ = m = 1`
(or `ħ = c = 1` in Chapter 12); atomic and nuclear numbers are in SI, eV or
MeV and fm, with CODATA 2022 constants from `scipy.constants`.

---

## Table of Contents

1. [Density Operators and the Structure of Quantum Theory](#chapter-1--density-operators-and-the-structure-of-quantum-theory)
2. [Symmetries, Conservation Laws and Time Reversal](#chapter-2--symmetries-conservation-laws-and-time-reversal)
3. [Adding Angular Momenta: Clebsch–Gordan and Wigner–Eckart](#chapter-3--adding-angular-momenta-clebschgordan-and-wignereckart)
4. [Time-Dependent Perturbation Theory and Fermi's Golden Rule](#chapter-4--time-dependent-perturbation-theory-and-fermis-golden-rule)
5. [Adiabatic Evolution and Geometric Phases](#chapter-5--adiabatic-evolution-and-geometric-phases)
6. [Scattering Theory in Three Dimensions](#chapter-6--scattering-theory-in-three-dimensions)
7. [The WKB Approximation and Semiclassical Physics](#chapter-7--the-wkb-approximation-and-semiclassical-physics)
8. [Path Integrals in Quantum Mechanics](#chapter-8--path-integrals-in-quantum-mechanics)
9. [Atomic Structure: Fine Structure, Zeeman and Hyperfine Effects](#chapter-9--atomic-structure-fine-structure-zeeman-and-hyperfine-effects)
10. [Open Quantum Systems and Decoherence](#chapter-10--open-quantum-systems-and-decoherence)
11. [Quantum Information: Qubits, Gates and Algorithms](#chapter-11--quantum-information-qubits-gates-and-algorithms)
12. [Relativistic Quantum Mechanics: Klein–Gordon and Dirac](#chapter-12--relativistic-quantum-mechanics-kleingordon-and-dirac)
13. [The shared core](#the-shared-core)

---

## Chapter 1 — Density Operators and the Structure of Quantum Theory

The notebook [notebooks/ch01-density-operators.ipynb](notebooks/ch01-density-operators.ipynb)
draws the qubit's state space: purity and entropy along a Bloch radius,
with Exercise 1's state marked, and the `x–z` slice of the Bloch ball, in
which two different ensembles are two chords crossing at the same `ρ`. It
takes the partial trace of the singlet, plots the entanglement entropy of
`cos θ|00⟩ + sin θ|11⟩` and of random two-qubit states, draws the trine
POVM's probabilities over the Bloch circle against its Naimark dilation,
and lets you find the entanglement threshold of the Werner state
(Exercise 7) from the sign of its partial transpose.

States are complex vectors and density operators complex matrices, all
dimensionless. Entropies are in nats unless `base=2` is given.

### `pure_density_matrix(psi)`

`ρ = |ψ⟩⟨ψ|`, after normalizing `ψ`. A global phase of `ψ` drops out.

### `ensemble_density_matrix(probabilities, states)`

`ρ = Σ_k p_k |ψ_k⟩⟨ψ_k|`. The ensembles `{|0⟩, |1⟩}` with weights `3/4, 1/4`
and `{(√3|0⟩ ± |1⟩)/2}` with weights ½ each both give `diag(3/4, 1/4)`.

### `is_density_matrix(rho, tol=1e-12)`

True if `ρ` is Hermitian (`|ρ − ρ†| ≤ tol` elementwise, an absolute
tolerance with no relative part), has unit trace and no eigenvalue below
`−tol`.

### `purity(rho)`

`Tr ρ²`, from `1/d` for the maximally mixed state to 1 for a pure one. For
the Bloch vector `r = (0.3, 0, 0.4)` (Exercise 1) it is 0.625.

### `von_neumann_entropy(rho, base=np.e)`

`S(ρ) = −Σ λ_i log λ_i` from the eigenvalues; eigenvalues below `10⁻¹⁵`
count as zero. Exercise 1's state has `S = 0.5623351` nats; each half of
the singlet has `ln 2 = 0.693147` nats, one bit.

### `bloch_vector(rho)`

`r = (Tr ρσ_x, Tr ρσ_y, Tr ρσ_z)` of a qubit.

### `density_from_bloch(r)`

`ρ = (I + r·σ)/2`; a state if and only if `|r| ≤ 1`.

### `two_qubit_singlet()`

`|Ψ⁻⟩ = (|01⟩ − |10⟩)/√2` in the basis `|00⟩, |01⟩, |10⟩, |11⟩`.

### `schmidt_decomposition(psi, dims)`

The Schmidt form `ψ = Σ_k s_k |a_k⟩|b_k⟩` of a bipartite pure state with
`dims = (d_A, d_B)`, from the singular-value decomposition of the
coefficient matrix. Returns `(s, a, b)`, coefficients in descending order
and the Schmidt vectors as columns. The singlet has `s = (1/√2, 1/√2)`;
`(|00⟩ + |01⟩ + |10⟩)/√3` (Exercise 3) has `s = (0.9341724, 0.3568221)`.

### `entanglement_entropy(psi, dims, base=np.e)`

`−Σ s_k² log s_k²`, the entropy of either reduced state. Exercise 3's state
has `S_E = 0.3812641` nats.

### `purify(rho)`

A purification `|Ψ⟩ = Σ_i √p_i |i⟩|i⟩` on `H ⊗ H`, with `Tr_B |Ψ⟩⟨Ψ| = ρ`.

### `partial_transpose(rho, dims, which=1)`

The partial transpose of a bipartite `ρ` on subsystem `which` (0 or 1),
the Peres test for entanglement.

### `werner_state(p)`

`p|Ψ⁻⟩⟨Ψ⁻| + (1 − p) I/4`. At `p = ½` (Exercise 7) its purity is 0.4375 and
the smallest eigenvalue of its partial transpose is −0.125; it is
entangled for `p > 1/3`.

### `trine_states()`

The three qubit states `cos(θ_k/2)|0⟩ + sin(θ_k/2)|1⟩`, `θ_k = 2πk/3`,
whose Bloch vectors are 120° apart on the `x–z` great circle.

### `trine_povm(anti=False)`

The trine POVM `E_k = (2/3)|ψ_k⟩⟨ψ_k|`, with `Σ E_k = I`. With `anti=True`,
the anti-trine `E_k = (2/3)|ψ_k^⊥⟩⟨ψ_k^⊥|`, which never fires on `ψ_k`.

### `povm_probabilities(povm, rho)`

`p_k = Tr(ρE_k)` for a density matrix or a state vector. For the trine and
the input `|0⟩` this is `(2/3, 1/6, 1/6)`; for `|+⟩` (Exercise 5),
`(0.333333, 0.622008, 0.044658)`.

### `naimark_isometry(povm)`

For a rank-one POVM `E_k = |e_k⟩⟨e_k|`, the isometry `V = Σ_k |k⟩⟨e_k|`
(shape outcomes × `d`) with `V†V = I`. Measuring `|k⟩⟨k|` on `Vψ`
reproduces the POVM. For the trine, `V` is 3 × 2.

### `complete_to_unitary(isometry)`

Extends an `n × d` isometry to an `n × n` unitary whose first `d` columns
are the isometry (by QR), so the dilation acts on `(ψ, 0)`.

### `povm_mutual_information(priors, states, povm)`

The mutual information in bits between the label of an ensemble
`{p_x, ψ_x}` and the outcome of a POVM. For the three trine states sent
with probability ⅓ (Exercise 6): `1/3` bit with the trine POVM and
`log₂(3/2) = 0.5849625` bit with the anti-trine, against a Holevo bound of
1 bit.

Theory: [THEORY.md, Chapter 1](THEORY.md#chapter-1--density-operators-and-the-structure-of-quantum-theory).

---

## Chapter 2 — Symmetries, Conservation Laws and Time Reversal

The notebook [notebooks/ch02-time-reversal.ipynb](notebooks/ch02-time-reversal.ipynb)
plots the character of a rotation against its angle, so that half-integer
spins visibly return to `−1` at `2π`. It draws 200 random time-reversal
invariant Hamiltonians (seed 2) for spin ½ with three orbitals and spin 1
with two, and compares their level-spacing histograms: Kramers pairs on
one side, level repulsion on the other. It follows the levels along a
T-even path and under a T-odd field `b S_z`, draws the parity selection
rule of Exercise 4 as a checkerboard of oscillator matrix elements, and
sweeps the crystal field of Exercise 6.

Units `ħ = 1`: angular momenta in units of `ħ`, angles in radians,
Hamiltonians in arbitrary energy units.

### `angular_momentum_matrices(j)`

`(J_x, J_y, J_z)` for integer or half-integer `j`, in the basis
`m = j, j−1, …, −j`, with the Condon–Shortley convention: `J_±` have real
non-negative elements, so `J_x` and `J_z` are real and `J_y` imaginary.

### `rotation_operator(j, axis, angle)`

`D(R) = exp(−iθ n·J)` for the unit vector `n = axis` (normalized here). A
rotation by `2π` about any axis is `(−1)^{2j}` times the identity: the
chapter finds `−1, +1, −1, +1` for `j = ½, 1, 3/2, 2` about `(1, 2, 3)`.

### `time_reversal_unitary(*spins)`

The unitary part `U` of `Θ = U K` for a product of spins:
`U = ⊗ exp(−iπJ_y)`. For one spin ½ this is `−iσ_y = [[0, −1], [1, 0]]`,
and `Θ² = U U* = (−1)^{2j}`.

### `apply_antiunitary(u, psi)`

`Θψ = U ψ*`. For spin ½, `⟨v|Θv⟩ = 0` for every `v`: Θ has no
eigenvectors.

### `time_reverse_operator(u, op)`

`Θ A Θ⁻¹ = U A* U†`. Spin operators are odd, `Θ σ Θ⁻¹ = −σ`; the
crystal-field Hamiltonian `D S_z² + E(S_x² − S_y²)` of Exercise 6 is even.

### `random_time_reversal_invariant_hamiltonian(u, rng)`

A random Hermitian `H` with `U H* U† = H`: the average of a random
Hermitian matrix and its time reverse. `rng` is a NumPy `Generator`. With
`Θ² = −1` every level is a Kramers doublet (pair splittings below `10⁻¹²`);
with `Θ² = +1` the spectra are non-degenerate.

### `kramers_pair_splittings(energies)`

`E₂ − E₁, E₄ − E₃, …` of a sorted spectrum, in the energy unit of the
input: all zero when every level is a Kramers doublet.

### `heisenberg_dimer(coupling=1.0)`

`H = J S₁·S₂` for two spins ½, a 4 × 4 matrix. Its levels are `−3J/4`
(singlet) and `+J/4` three times (triplet) (Exercise 5).

Theory: [THEORY.md, Chapter 2](THEORY.md#chapter-2--symmetries-conservation-laws-and-time-reversal).

---

## Chapter 3 — Adding Angular Momenta: Clebsch–Gordan and Wigner–Eckart

The notebook [notebooks/ch03-clebsch-gordan.ipynb](notebooks/ch03-clebsch-gordan.ipynb)
draws the Clebsch–Gordan tables of `1 ⊗ ½` and `1 ⊗ 1` as matrices and
prints the chapter's selected coefficients and the sign flip under a change
of coupling order. It writes `L` on `(l = 1) ⊗ (s = ½)` in the coupled
basis and divides every matrix element by its Clebsch–Gordan coefficient,
so that each block collapses to one reduced matrix element (with
Exercise 7 on the side). It ends with the Landé factors, projected
numerically and drawn as a weak-field Zeeman pattern, with the true `g_s`
of Exercise 6.

Angular momenta are in units of `ħ`; `j` and `m` may be half-integers.
The product basis `|j₁ m₁⟩|j₂ m₂⟩` has `m₁` as the slow index, the order
of `kron`.

### `coupled_basis(j1, j2)`

The Clebsch–Gordan matrix `C` for `j₁ ⊗ j₂` and its column labels
`(J, M)`, ordered `J = j₁ + j₂ … |j₁ − j₂|`, `M = J … −J`. Column `k` is
`|J M⟩` in the product basis. It is built by diagonalizing `J²` in each
top-`M` subspace and lowering with `J₋`, with Condon–Shortley phases. `C`
is real orthogonal; for all `j₁, j₂ ∈ {½, 1, 3/2, 2}` it agrees with
Racah's closed form to `10⁻¹³`.

### `clebsch_gordan(j1, m1, j2, m2, big_j, big_m)`

`⟨j₁ m₁; j₂ m₂|J M⟩`, zero outside the selection rules (including an `m`
not in its ladder, e.g. half-integer `m₁` with integer `j₁`). Expect
`⟨1 1; 1 −1|0 0⟩ = 1/√3 = 0.577350`, `⟨1 0; 1 0|0 0⟩ = −0.577350`,
`⟨½ ½; ½ −½|1 0⟩ = 0.707107` and `⟨1 0; ½ ½|3/2 ½⟩ = 0.816497`. The order
of coupling matters: `⟨1 1; ½ −½|½ ½⟩ = +0.816497` but
`⟨½ −½; 1 1|½ ½⟩ = −0.816497`.

### `wigner_3j(j1, j2, j3, m1, m2, m3)`

`(j₁ j₂ j₃; m₁ m₂ m₃) = (−1)^{j₁−j₂−m₃} ⟨j₁ m₁; j₂ m₂|j₃ −m₃⟩/√(2j₃ + 1)`.
Exercise 4: `(1 1 1; 1 −1 0) = 1/√6 = 0.408248`, and
`Σ_{m₁} (1 1 1; m₁ −m₁ 0)² = 1/3`.

### `spherical_components(vx, vy, vz)`

The spherical components `{+1: −(V_x + iV_y)/√2, 0: V_z, −1: (V_x − iV_y)/√2}`
of a vector operator given as three matrices. With them the reduced matrix
elements of `L` on `(l = 1) ⊗ (s = ½)` are `2.581989` (`J = 3/2`),
`1.632993` (`J = ½`) and `±1.154701` between the two; the ratio of
Exercise 7 is `−2/√3 = −1.154701`.

### `lande_g_factor(big_j, l, s, g_s=2.0)`

The Landé factor of an LS-coupled level with electron spin factor `g_s`.
With `g_s = 2` it is `1 + [J(J+1) + S(S+1) − L(L+1)]/[2J(J+1)]`: 4/3 for
`²P₃/₂`, 2/3 for `²P₁/₂`, 2 for `²S₁/₂`. With `g_s = 2.0023193`, `²P₃/₂`
has `g_J = 1.3341064` (Exercise 6). Undefined for `J = 0`
(`ValueError`).

### `bohr_magneton_frequency()`

`μ_B/h` in Hz per tesla, 13.996245 GHz/T. The `²P₃/₂, m_J = 3/2` level
moves by 27.9925 GHz at 1 T with `g_s = 2`, and by 28.0087 GHz with the
true `g_s`.

Theory: [THEORY.md, Chapter 3](THEORY.md#chapter-3--adding-angular-momenta-clebschgordan-and-wignereckart).

---

## Chapter 4 — Time-Dependent Perturbation Theory and Fermi's Golden Rule

The notebook [notebooks/ch04-golden-rule.ipynb](notebooks/ch04-golden-rule.ipynb)
plots the first-order sinc² line at three times and rescales it onto one
curve, integrates its area (Exercise 1), and sets first order against
Rabi's formula and an integrated Schrödinger equation, on resonance and
detuned (Exercise 2). A level decaying into a ladder of 801 states shows
the three regimes of the golden rule in one run: quadratic loss at short
times, exponential decay at `Γ = 2πV²ρ`, and the revival at the Heisenberg
time (Exercise 3). The notebook ends with tritium β decay in the sudden
limit (Exercise 4) and the 2p lifetime of hydrogen.

Model calculations use `ħ = 1`. Hydrogenic functions use atomic units
(lengths in `a₀`); `spontaneous_emission_rate` is SI.

### `first_order_transition_probability(coupling, detuning, t)`

First-order `P_{i→f}(t) = 4|V|² sin²(Δt/2)/Δ²`, `|V|²t²` on resonance;
vectorized in detuning and `t`. The line has a full width at half maximum
`5.5662/t` and area `2π|V|²t`. At a π pulse (`V = 0.05`, `t = π/0.1`) it
gives `π²/4 = 2.467401`; first order is 10% too high already at
`Vt = 0.5322` (Exercise 2).

### `two_level_exact_transition_probability(coupling, detuning, t)`

Rabi's formula `(4|V|²/Ω²) sin²(Ωt/2)`, `Ω = √(Δ² + 4|V|²)`. For `V = 0.01`,
`Δ = 0.3`, `t = 10` it gives 0.004405 against first order's 0.004422.

### `integrate_driven_two_level(coupling, omega_fi, omega, t_final, rtol=1e-10, atol=1e-12)`

Integrates `i dc/dt = H(t)c` for `H = [[0, V e^{iωt}], [V* e^{−iωt}, ω_fi]]`
from `c = (1, 0)` with an adaptive Runge–Kutta method (DOP853), and returns
the final excited-state probability. It agrees with Rabi's formula to
`10⁻⁸`.

### `golden_rule_rate(coupling, density_of_states, hbar=1.0)`

`Γ = (2π/ħ)|V|²ρ`. For `V = 0.03` and `ρ = 40` it is 0.226195.

### `discretized_continuum_hamiltonian(n_levels, spacing, coupling, level_energy=0.0)`

A discrete level (index 0) coupled with the same `V` to `n_levels` equally
spaced states centred on zero: a discretized flat continuum of density
`1/spacing`. With 801 levels spaced 0.025 and `V = 0.03`, the fitted decay
rate on `t ∈ [2, 20]` is 0.227836, 0.7% above the golden rule, and the
first revival peaks at `P = 0.5493` at `t = 260.04`.

### `survival_probability(hamiltonian, psi0, times, hbar=1.0)`

`|⟨ψ₀|e^{−iHt/ħ}|ψ₀⟩|²` for an array of times, from one
eigendecomposition.

### `hydrogenic_radial_wavefunction(n, l, r, z=1.0)`

`R_nl(r)` of a one-electron atom of charge `Z`, normalized with
`∫R²r²dr = 1`, `r` in `a₀`; vectorized in `r`.

### `hydrogenic_1s_overlap(z1, z2)`

`⟨1s, Z₁|1s, Z₂⟩ = (2√(Z₁Z₂)/(Z₁ + Z₂))³`. For `Z = 1 → 2` it is
`16√2/27 = 0.838052`.

### `sudden_transition_probability(n_new, n_old, l, z_new, z_old)`

`|⟨n_new l, Z_new|n_old l, Z_old⟩|²` by radial quadrature. Tritium β decay
leaves ³He⁺ in 1s with probability 0.702332 and in 2s with probability ¼
(Exercise 4).

### `radial_dipole_integral(n1, l1, n2, l2, z=1.0)`

`∫R_{n₁l₁}R_{n₂l₂}r³dr` in `a₀`. For 1s–2p it is
`128√6/243 = 1.290266`.

### `spontaneous_emission_rate(omega, dipole_length)`

The Einstein coefficient `A = ω³e²|⟨f|r|i⟩|²/(3πε₀ħc³)` in s⁻¹, for `ω` in
rad/s and the dipole matrix element in metres. For hydrogen 2p → 1s
(`ħω = (3/8)E_h`, `|⟨1s|r|2p m⟩|² = 2¹⁵/3¹⁰ a₀²`) it gives
`A = 6.27 × 10⁸ s⁻¹`, a lifetime of 1.60 ns.

Theory: [THEORY.md, Chapter 4](THEORY.md#chapter-4--time-dependent-perturbation-theory-and-fermis-golden-rule).

---

## Chapter 5 — Adiabatic Evolution and Geometric Phases

The notebook [notebooks/ch05-geometric-phases.ipynb](notebooks/ch05-geometric-phases.ipynb)
draws the Landau–Zener avoided crossing and checks the integrated jump
probability against `exp(−2πV²/α)` over a range of couplings, including
Exercise 1's half-and-half sweep. It shows the `1/N²` convergence of the
discrete Berry phase and the phase against the cone angle for spin ½ and
spin 1 (Exercise 3), and regauges a loop at random (Exercise 4). It
follows a spin on the Bloch sphere while its field rotates, separating the
dynamical from the geometric phase, and maps the Chern number of the
lattice model of Exercise 7 together with its Berry curvature.

Units `ħ = 1`, except `aharonov_bohm_phase` (SI).

### `two_level_step_propagators(field, dt)`

The exact propagators `exp(−i dt b·σ)` of `H = b·σ` for a stack of fields
`b` of shape `(n, 3)`, one per step (the midpoint value); returns shape
`(n, 2, 2)`.

### `landau_zener_probability(coupling, sweep_rate, hbar=1.0)`

`P = exp(−2πV²/(ħ|α|))`, the probability of jumping the gap of
`H = (αt/2)σ_z + Vσ_x`. For `V = 0.2`, `α = 0.5` it is 0.6049
(Exercise 1).

### `landau_zener_numerical(coupling, sweep_rate, t_max=40.0, n_steps=80000)`

The same probability by integrating the Schrödinger equation from `−T` to
`T` with exact midpoint steps, starting in the lower adiabatic state and
projecting on the upper one. With `t_max = 80` and 160000 steps it gives
0.93910144, 0.56808322 and 0.20787805 for `V = 0.1, 0.3, 0.5` (`α = 1`),
within `10⁻⁵` of the formula, and ½ at `α = 2πV²/ln 2 = 0.3626` for
`V = 0.2`.

### `spin_half_along(theta, phi)`

The spin-½ state along `(θ, φ)` in the gauge `(cos θ/2, e^{iφ} sin θ/2)`;
vectorized.

### `spin_coherent_state(j, theta, phi)`

`exp(−iφJ_z) exp(−iθJ_y)|j, j⟩` in the basis `m = j … −j`; vectorized over
`phi`.

### `berry_phase_bargmann(states)`

`γ = −arg ∏_k ⟨ψ_k|ψ_{k+1}⟩` around a closed loop of states (rows), in
`(−π, π]`. It does not change when each state gets its own phase.

### `berry_phase_cone(theta, n_points, j=0.5)`

The discrete Berry phase of the spin-`j` coherent state carried around the
cone of half-angle `θ`. Its limit is `−jΩ`, `Ω = 2π(1 − cos θ)`, modulo
2π: the value is returned in `(−π, π]`, so spin 1 on the equator gives 0
and spin 3/2 at `θ = π/3` gives `+π/2`. For
spin ½ at `θ = π/3` it is −1.57055973 with 128 points, against `−π/2`, and
the error falls as `1/N²` (ratio 4.002 from 64 to 128 points).

### `rotating_field_phases(omega0, omega, theta, n_steps=20000)`

Spin ½ in a field `ω₀` rotating on a cone at rate `ω`, started in the
exactly cyclic state and followed for one period. Returns `(total,
dynamical, geometric, cos θ′)`. For `ω₀ = 1`, `θ = π/3`, `ω = 0.01` the
dynamical phase is −314.14737 and the geometric phase −1.594532, equal to
the Aharonov–Anandan `−π(1 − cos θ′)` to `2 × 10⁻⁵`.

### `aharonov_bohm_phase(flux, charge=E_CHARGE)`

`qΦ/ħ` in radians for a flux in webers. For 1 mT through 1 µm² it is
1.5193 rad; one flux quantum through that ring needs 4.1357 mT
(Exercise 6).

### `chern_number_lattice(d_vector, n_k=60, band=0)`

The Chern number of one band of `H(k) = d(k)·σ`, from the products of
overlaps around each plaquette of the Brillouin zone
(Fukui–Hatsugai–Suzuki sign: `C = (1/2π) Σ arg ∏⟨u|u′⟩`, minus the Berry
flux/2π in THEORY's convention `γ = −arg ∏⟨ψ_k|ψ_{k+1}⟩`). For
`d = (sin k_x, sin k_y, m + cos k_x + cos k_y)`
the lower band has `C = +1` at `m = 1`, `−1` at `m = −1` and 0 at
`|m| = 3` (Exercise 7).

Theory: [THEORY.md, Chapter 5](THEORY.md#chapter-5--adiabatic-evolution-and-geometric-phases).

---

## Chapter 6 — Scattering Theory in Three Dimensions

The notebook [notebooks/ch06-scattering.ipynb](notebooks/ch06-scattering.ipynb)
computes the Yukawa cross section exactly from phase shifts and against the
first Born approximation, for weak and strong coupling, and checks the
optical theorem. It plots the square-well scattering length through its
zero-energy bound states with the radial solver's points on top, marking
Exercises 5 and 7. It takes the hard sphere from `4πa²` to `2πa²` and
draws the forward diffraction peak that carries the extra `πa²`, and it
recovers Rutherford's cross section for 5 MeV alpha particles on gold from
a Yukawa potential with vanishing screening (Exercise 1).

Units `ħ = m = 1`, lengths in units of the range, unless stated;
`rutherford_cross_section` takes any consistent units (MeV and fm with
`e² = αħc = 1.439965 MeV fm`).

### `radial_phase_shifts(potential, k, l_max, r_max=30.0, n_points=10000, mass=1.0, hbar=1.0)`

The phase shifts `δ₀ … δ_lmax` (radians, in `(−π/2, π/2]`) of a central
potential, from Numerov integration of the radial equation for all `l` at
once, matched to Riccati–Bessel functions at two radii near `r_max`.
`potential` is a vectorized function of `r`. For a square well with
`K₀R = 1` at `kR = 1` it gives `δ₀ = 0.3511300` and `δ₁ = 0.0218660`.
Numerov is fourth order in the step for a smooth potential; across a
step (the square well) it is only second order, still `~10⁻⁷` at
`h = 0.002`.

### `hard_sphere_phase_shifts(ka, l_max)`

`tan δ_l = j_l(ka)/y_l(ka)`. At `ka = 0.1`, `δ₀ = −0.1` and
`δ₁ = −3.3135 × 10⁻⁴` (Exercise 4).

### `partial_wave_amplitude(deltas, k, theta)`

`f(θ) = (1/k) Σ (2l+1) e^{iδ_l} sin δ_l P_l(cos θ)`, in units of length;
vectorized over `θ`.

### `partial_wave_cross_section(deltas, k)`

`σ = (4π/k²) Σ (2l+1) sin²δ_l`. For the hard sphere `σ/(πa²)` is 3.999867
at `ka = 0.01`, 3.382438 at `ka = 1` and 2.019852 at `ka = 1000`.

### `integrated_cross_section(amplitude, n_nodes=200)`

`∫|f|²dΩ` for an azimuthally symmetric amplitude, by Gauss–Legendre
quadrature in `cos θ`. For the Yukawa potential at `k = μ = 1` it equals
the optical theorem's `(4π/k) Im f(0)`: 0.106901 at `g = −0.1` and
12.420324 at `g = −1`.

### `born_amplitude(potential, q, r_max=40.0, n_points=40000, mass=1.0, hbar=1.0)`

The first Born amplitude `−(2m/ħ²)∫r V(r) sin(qr)/q dr` of a central
potential by Simpson's rule; vectorized over the momentum transfer `q`.

### `yukawa_born_amplitude(q, strength, mu, mass=1.0, hbar=1.0)`

The closed form `−2mg/(ħ²(μ² + q²))` for `V = g e^{−μr}/r`. Its total cross
section at `g = −0.1`, `μ = k = 1` is 0.10053 (Exercise 2); as `μ → 0`
it reproduces Rutherford (Exercise 1).

### `rutherford_cross_section(theta, coupling, energy)`

`(Z₁Z₂e²/(4E))²/sin⁴(θ/2)`. For 5 MeV alphas on gold at 90° it is
517.6 fm²/sr, with a head-on distance of closest approach of 45.5 fm.

### `square_well_phase_shift(k, depth_k0, radius=1.0)`

The exact s-wave phase shift of the attractive well of depth
`ħ²K₀²/(2m)`, from `tan(kR + δ₀) = (k/k′) tan(k′R)`.

### `square_well_scattering_length(depth_k0, radius=1.0)`

`a = R[1 − tan(K₀R)/(K₀R)]`, which diverges at `K₀R = π/2`. It is
`−0.557408R` at `K₀R = 1`, `−8.400947R` at 1.5, `22.395R` at 1.6
(Exercise 5), and zero again at `K₀R = 4.4934` (Exercise 7). Born gives
`−K₀²R³/3`.

Theory: [THEORY.md, Chapter 6](THEORY.md#chapter-6--scattering-theory-in-three-dimensions).

---

## Chapter 7 — The WKB Approximation and Semiclassical Physics

The notebook [notebooks/ch07-wkb.ipynb](notebooks/ch07-wkb.ipynb) compares
Bohr–Sommerfeld levels with exact ones: exact for the oscillator (and off
by `ħω/2` without the Maslov ½), and for the quartic well with a relative
error falling like `(n + ½)⁻²`. It lays the WKB density of the quartic
state `n = 10` over the exact one, with the classical envelope and the
turning points. It measures the double-well splitting against the
instanton and the textbook WKB formulas (Exercise 7), and puts six alpha
emitters on a Geiger–Nuttall plot with Gamow's model.

Units `ħ = m = 1`, except the alpha-decay functions (MeV, fm, seconds).

### `wkb_action(potential, energy, a, b, mass=1.0, hbar=1.0, n_nodes=96, forbidden=False)`

`(1/ħ)∫_a^b √(2m|E − V|) dx` between two turning points, by
Gauss–Legendre after the substitution `x = (a+b)/2 + (b−a)/2·sin φ`, which
removes the square-root endpoints. `forbidden=True` integrates under a
barrier. Dimensionless.

### `turning_points(potential, energy, x_min, x_lo, x_hi)`

The roots of `V(x) = E` on either side of the minimum `x_min` of a single
well, inside `[x_lo, x_hi]`.

### `bohr_sommerfeld_energies(potential, n_levels, x_min, x_lo, x_hi, maslov=0.5, mass=1.0, hbar=1.0, e_max=None)`

The levels `n = 0 … n_levels − 1` from `∮p dx = 2πħ(n + μ)`. For
`V = x²/2` they are `n + ½` to `10⁻¹²`. For `V = x⁴` they are
`[π(n + ½)/(2√2 I)]^{4/3}` with `I = 0.87402`: 0.5462673 for `n = 0`,
18.2% below the exact 0.6679863. With `maslov = 0` the `n = 0` level is
the bottom of the well, `V(x_min)` (zero action), and the oscillator levels
are `n`.

### `grid_energies(potential, length, n_points, k, mass=1.0, hbar=1.0)`

The lowest `k` eigenvalues of the finite-difference Hamiltonian on the
core's centred `grid`, solved as a tridiagonal matrix and
Richardson-extrapolated from `n` and `2n + 1` points. For `V = x⁴` in a box
of length 12 with 3000 points the ground state is 0.6679862592.

### `double_well_potential(x, a)`

`V = (x² − a²)²/(8a²)`: minima at `±a` with `ω = 1`, barrier height `a²/8`.

### `double_well_splitting_wkb(a, energy=0.5)`

The textbook splitting `(ħω/π) exp(−∫|p|dx/ħ)` between the inner turning
points at `E = ħω/2`. As the barrier deepens its ratio to the instanton
result tends to `√(e/π) = 0.93019`. It needs `E` below the barrier top
`a²/8` (`a > 2` for `E = ½`) and raises `ValueError` otherwise.

### `double_well_splitting_instanton(a)`

`ΔE = (4a/√π) e^{−2a²/3}`. At `a = 3` it is 0.016782 against the exact
0.01355; with the correction `1 − 71/(72S₀)` it becomes 0.01402
(Exercise 7).

### `gamow_exponent(z1, z2, q_mev, radius_fm, mass_mev)`

`2G = (2/ħ)∫_R^b √(2μ(V − Q)) dr` for the Coulomb barrier, in closed form.
For U-238 (`Z = 2, 90`, `Q = 4.270 MeV`) it is 87.975343.

### `alpha_decay_log10_half_life(z_daughter, a_daughter, q_mev, r0_fm=1.2)`

Gamow's model of `log₁₀(t½/s)`: an alpha particle hits the barrier `v/(2R)`
times a second and tunnels with probability `e^{−2G}`, with
`R = r₀(A_d^{1/3} + 4^{1/3})` fm, so `log₁₀ t½ = [ln(ln 2) − ln(v/2R) + 2G]/ln 10`.
For six emitters from Th-232 to Po-214, whose measured half-lives span
21 decades, it is within half a decade of experiment for five; Po-210
(`N = 126`, a closed shell) lives 1.6 decades longer than predicted.

Theory: [THEORY.md, Chapter 7](THEORY.md#chapter-7--the-wkb-approximation-and-semiclassical-physics).

---

## Chapter 8 — Path Integrals in Quantum Mechanics

The notebook [notebooks/ch08-path-integrals.ipynb](notebooks/ch08-path-integrals.ipynb)
draws the sliced oscillator kernel for a few slices against Mehler's and
shows its `1/N²` convergence, follows the phase of the kernel through the
caustics at `ωt = π, 2π` (Exercise 3), computes the lattice oscillator's
levels from the Euclidean transfer matrix (Exercise 5), extracts the
ground-state density from closed imaginary-time paths and `E₀` from the
partition function (Exercises 4 and 7), and compares the midpoint and
prepoint rules for a vector potential (Exercise 6).

Units `ħ = m = 1` by default; times, imaginary times and `β` in units of
`1/ω`.

### `free_propagator(xb, xa, t, mass=1.0, hbar=1.0)`

`K = √(m/(2πiħt)) e^{im(x_b − x_a)²/(2ħt)}`, in units of 1/length.

### `oscillator_classical_action(xb, xa, t, omega=1.0, mass=1.0)`

`S_cl = mω[(x_a² + x_b²) cos ωt − 2x_a x_b]/(2 sin ωt)`. From `x_a = 0` to
`x_b = 1` in `t = 1` it is `cot(1)/2 = 0.32105` (Exercise 1).

### `mehler_kernel(xb, xa, t, omega=1.0, mass=1.0, hbar=1.0)`

The oscillator kernel with its Maslov phase `e^{−iπ/4 − iπν/2}`,
`ν = ⌊ωt/π⌋`; valid away from multiples of `π`. At `t = 1`, `x_a = 0.3`,
`x_b = −0.5` it is `0.38208135 − 0.20773251i`.

### `euclidean_oscillator_kernel(xb, xa, tau, omega=1.0, mass=1.0, hbar=1.0)`

`⟨x_b|e^{−τH/ħ}|x_a⟩` of the oscillator. At `x = 0`,
`K_E(0, 0; β)/Z = √(tanh(β/2)/π)`, 0.564164 at `β = 10` (Exercise 7).

### `time_sliced_kernel(xb, xa, t, n_slices, omega=0.0, gauge_slope=0.0, rule="midpoint", mass=1.0, hbar=1.0)`

The `N`-slice path integral done exactly: each intermediate Fresnel
integral in closed form, with the principal square root, which tracks the
Maslov phase. The free kernel comes out exact for every `N`; the
oscillator kernel converges to Mehler's as `1/N²` (error ratio 4.0000
from 80 to 160 slices). `gauge_slope = λ` adds the pure-gauge vector
potential `A = λx`, evaluated at the midpoint or the prepoint of each
slice; at `λ = t = 1` and 1000 slices the prepoint rule is off by the
factor 1.64831 (Exercise 6).

### `euclidean_transfer_matrix(potential, x, dtau, mass=1.0, hbar=1.0)`

The symmetric transfer matrix
`T_ij = h √(m/(2πħΔτ)) exp{−[m(x_i − x_j)²/(2Δτ) + Δτ(V(x_i) + V(x_j))/2]/ħ}`
on the uniform grid `x`, so that `Tr Tᴺ ≈ Tr e^{−NΔτH/ħ}`.

### `transfer_matrix_spectrum(potential, dtau, length=16.0, n_points=301, k=None, mass=1.0, hbar=1.0)`

The eigenvalues of the transfer matrix in descending order, and the
energies `E_n = −(ħ/Δτ) ln λ_n`. For the oscillator `E₀(Δτ)` equals
`arccosh(1 + Δτ²/2)/(2Δτ)`: 0.4997919007 at `Δτ = 0.1` and 0.49493 at
`Δτ = 0.5` (Exercise 5). The grid must resolve the kinetic Gaussian of
width `√(ħΔτ/m)` (rule of thumb `h ≲ √(ħΔτ/m)/2`); the function raises
`ValueError` when `√(ħΔτ/m)` is below the spacing `h`, where the
rectangle rule fails and `−(ħ/Δτ) ln λ` turns its error into `O(1)`
energies (`Δτ = 0.001` on the default grid would give `E₀ = −1.27`).

### `transfer_matrix_partition_function(potential, beta, n_slices, length=16.0, n_points=301, mass=1.0, hbar=1.0)`

`Z = Tr Tᴺ` with `Δτ = β/N`. At `β = 2` with 200 slices it is 0.4254614,
against the exact `1/(2 sinh 1) = 0.42546` (Exercise 4).

Theory: [THEORY.md, Chapter 8](THEORY.md#chapter-8--path-integrals-in-quantum-mechanics).

---

## Chapter 9 — Atomic Structure: Fine Structure, Zeeman and Hyperfine Effects

The notebook [notebooks/ch09-atomic-structure.ipynb](notebooks/ch09-atomic-structure.ipynb)
splits the `n = 2` fine structure into its kinetic, spin–orbit and Darwin
parts and draws the levels for `n = 1, 2, 3` against the exact Dirac ones.
It follows the 2p levels in a magnetic field from the anomalous Zeeman
effect to Paschen–Back, with Exercise 4's closed form for the `m_j = ½`
pair. It shows the 1s polarizability as a sum over a box spectrum, bound
states and continuum (Exercise 6), and ends with the hierarchy of
hydrogen's splittings and the 21 cm line built step by step.

Energies are in eV, fields in tesla, frequencies in Hz; the Stark parts
use atomic units.

### Constants

`MC2_EV` (the electron rest energy in eV), `RYDBERG_EV`
(`α²mc²/2 = 13.606 eV`, infinite nuclear mass), `MU_B_EV_PER_T`,
`G_PROTON` (5.5856947) and `A_ELECTRON`, all from CODATA 2022.

### `fine_structure_terms(n, l, j, Z=1)`

The relativistic kinetic, spin–orbit and Darwin shifts of `|n l j⟩` in eV.
For `n = 2` in µeV: `2s₁/₂` −147.1684, 0, 90.5652; `2p₁/₂` −26.4148,
−30.1884, 0; `2p₃/₂` −26.4148, 15.0942, 0.

### `fine_structure_energy(n, j, Z=1)`

`E_nj = E_n[1 + (Zα/n)²(n/(j+½) − ¾)]` in eV. The `2p₃/₂–2p₁/₂` splitting
is `α⁴mc²/32 = 10.949 GHz = 0.36523 cm⁻¹`; the `n = 3` intervals of
Exercise 1 are 3.2442 GHz and 1.0814 GHz.

### `lsj_operators(l, s=0.5)`

`L` and `S` as matrices on the product space of orbital `l` and spin `s`,
basis `|m_l⟩ ⊗ |m_s⟩` with `m` descending, in units of `ħ`.

### `zeeman_hamiltonian(b_tesla, xi_ev, l=1, s=0.5, g_s=2.0)`

`H = ξ L·S + μ_B B(L_z + g_s S_z)` in eV on one `n l` manifold, a 6 × 6
matrix for a p level.

### `zeeman_levels(b_tesla, xi_ev, l=1, s=0.5, g_s=2.0)`

The sorted eigenvalues of `zeeman_hamiltonian`; with an array of fields,
shape `(len(B), (2l+1)(2s+1))`. With `x = μ_B B/ξ` the `m_j = ½` pair is
`ξ[(x − ½)/2 ± √(((x + ½)/2)² + ½)]`, `ξ(½ ± √(3/2))` at `B = B*`
(Exercise 4).

### `zeeman_slopes(b_tesla, xi_ev, l=1, s=0.5, g_s=2.0)`

`dE/dB` of each level in units of `μ_B`, by Hellmann–Feynman. In weak
fields the slopes are `g_J m_j` (±2, ±2/3 for `2p₃/₂`, ±1/3 for `2p₁/₂`),
in strong fields `m_l + 2m_s`. The crossover is at
`B* = ΔE_fs/μ_B = 0.7823 T`.

### `zeeman_weak_field_shift(l, s, j, mj, b_tesla, g_s=2.0)`

The anomalous Zeeman shift `g_J μ_B B m_j` in eV, with `g_J` from
`lande_g_factor` (zero for `J = 0`). The `2p₃/₂, m_j = 3/2`
level moves by 2.7992 GHz in 0.1 T (Exercise 3).

### `hydrogen_z_matrix_element(n1, l1, n2, l2, Z=1)`

`⟨n₁ l₁ 0|z|n₂ l₂ 0⟩` in `a₀`, for `l₂ = l₁ ± 1`. `⟨2s|z|2p₀⟩ = −3`, which
splits the degenerate `2s`, `2p₀` pair by `±3eℰa₀`, 3.8386 GHz each way at
`10⁵ V/m`. With the Lamb shift and fine structure included, the
`2s₁/₂`–`2p₁/₂` pair splits as `±√3 eℰa₀` between `2.76 × 10⁴` and
`2.85 × 10⁵ V/m`, and the full `±3eℰa₀` returns only above the 10.95 GHz
fine structure (Exercise 5).

### `polarizability_1s_pseudospectrum(n_grid=2000, r_max=30.0)`

The static polarizability of 1s as `2Σ_k |⟨1s|z|k⟩|²/(E_k − E_1s)` over
the `l = 1` eigenstates of a finite-difference radial Hamiltonian in a box,
bound states and discretized continuum. Returns `(α, E_k, contributions)`
in atomic units. The default box gives 4.5008 against the exact `9/2`
(Exercise 6).

### `hydrogen_hyperfine_frequency(n=1, reduced_mass=True, anomaly=True)`

The s-state hyperfine splitting `(4/3) g_p (m_e/m_p) α⁴ m_e c²/n³` in Hz,
optionally with the reduced-mass factor and `1 + a_e`. For 1s: bare
1421.160 MHz, with the reduced mass 1418.840 MHz, with `a_e` as well
1420.485 MHz, 56 ppm above the measured 1420.405751768 MHz; the predicted
wavelength is 21.105 cm (measured 21.106 cm).

### `lamb_shift_s_leading(n, bethe_log)`

Bethe's leading-order QED shift of the `nS` level in Hz,
`(4α⁵mc²/(3πn³))[ln α⁻² − ln(k₀/Ry) + 19/30]`. With the 2S Bethe logarithm
2.8118 it gives 1039.3 MHz, 1.8% below the measured 1057.8 MHz
(Exercise 8).

Theory: [THEORY.md, Chapter 9](THEORY.md#chapter-9--atomic-structure-fine-structure-zeeman-and-hyperfine-effects).

---

## Chapter 10 — Open Quantum Systems and Decoherence

The notebook [notebooks/ch10-open-systems.ipynb](notebooks/ch10-open-systems.ipynb)
fits `T₁` and `T₂` of a relaxing, dephasing qubit and draws its Bloch
vector spiralling to the ground state. It shows damped Rabi oscillations
and the power-broadened steady-state line of a driven atom (Exercise 4),
the decoherence of cat states of three sizes against the much slower
energy decay (Exercise 6), the quantum Zeno effect (Exercise 7), and a
negative rate pushing an eigenvalue of `ρ` below zero (Exercise 8). It also
prints the Choi eigenvalues of amplitude damping and of the transpose.

Qubit convention: `|0⟩` is the ground state, `|1⟩` the excited state and
`σ₋ = |0⟩⟨1|` (the constant `SIGMA_MINUS`). Units `ħ = 1`, rates and times
in any consistent unit.

### `apply_kraus(rho, kraus_ops)`

`Φ(ρ) = Σ_k K_k ρ K_k†`.

### `kraus_amplitude_damping(p)`

`K₀ = |0⟩⟨0| + √(1−p)|1⟩⟨1|`, `K₁ = √p |0⟩⟨1|`: decay with probability
`p`. For `p = 0.3`, `K₀ = diag(1, 0.836660)` (Exercise 1).

### `kraus_from_unitary(u, env_state, d_sys, d_env)`

The Kraus operators `K_k = ⟨k|_E U|e⟩_E` of the channel
`ρ ↦ Tr_E[U(ρ ⊗ |e⟩⟨e|)U†]`, for `U` on system ⊗ environment.

### `choi_matrix(channel, d)`

`J = Σ_ij |i⟩⟨j| ⊗ Φ(|i⟩⟨j|)` for a linear map given as a callable; `Φ`
is completely positive if and only if `J ≥ 0`. Amplitude damping with
`p = 0.3` has eigenvalues `{0, 0, 0.3, 1.7}`; the transpose has
`{−1, 1, 1, 1}` (Exercise 2).

### `lindblad_superoperator(hamiltonian, jump_ops, rates=None)`

The `d² × d²` matrix `𝓛` with `vec(dρ/dt) = 𝓛 vec(ρ)` for
`dρ/dt = −i[H, ρ] + Σ_k γ_k(L_k ρ L_k† − ½{L_k†L_k, ρ})`, with row-major
`vec`. Rates default to 1; a negative rate gives a generator that is not
of Lindblad form.

### `lindblad_rhs(rho, hamiltonian, jump_ops, rates=None)`

The same right-hand side evaluated directly on matrices; it agrees with the
superoperator.

### `lindblad_propagator(hamiltonian, jump_ops, t, rates=None)`

The superoperator `exp(𝓛t)`, CPTP by construction for non-negative rates.

### `lindblad_evolve(rho0, hamiltonian, jump_ops, times, rates=None)`

`ρ(t)` at increasing times through the exact propagator, reusing it when
the steps are equal. Returns shape `(len(times), d, d)`. Trace is kept to
`10⁻¹²` and `ρ` stays positive. With `T₁ = 1` and `γ_φ = 0.3` the fitted
`T₂` is 1.25.

### `lindblad_steady_state(hamiltonian, jump_ops, rates=None)`

The stationary `ρ` with `𝓛 vec(ρ) = 0` and `Tr ρ = 1`. For the driven
atom, `ρ₁₁ = (Ω²/4)/(Δ² + Ω²/2 + Γ²/4)`: 0.333333 at `Ω = Γ`, `Δ = 0`,
and 0.497512 at `Ω = 10Γ`.

### `driven_two_level_ops(rabi, detuning, gamma, gamma_phi=0.0)`

`(H, jump_ops)` of the optical Bloch equations in the rotating frame:
`H = −Δ|1⟩⟨1| + (Ω/2)σ_x`, `L₁ = √Γ σ₋` and, if `γ_φ > 0`,
`L₂ = √(γ_φ/2) σ_z`.

### `cavity_annihilation(n_max)`

The annihilation operator on the Fock space `n = 0 … n_max − 1`.

### `cavity_coherent_state(alpha, n_max)`

The coherent state `|α⟩` truncated to `n_max` levels and renormalized.

### `cat_coherence(rho, alpha_t)`

The coherence factor `c` of `|β⟩⟨β| + |−β⟩⟨−β| + c(|β⟩⟨−β| + h.c.)`,
`β = alpha_t` real, from the photon-number parity. A cat in a cavity with
`L = a` follows `exp[−2|α|²(1 − e^{−γt})]`: 0.826690, 0.651660 and
0.467059 at `γt = 0.1` for `α = 1, 1.5, 2`.

### `zeno_survival(n_measurements, total_angle=np.pi)`

The probability of still finding `|0⟩` after a Rabi rotation interrupted by
`N` projective measurements: `cos^{2N}(π/2N)`, 0.780546 for `N = 10` and
0.975627 for `N = 100`; it first reaches 0.99 at `N = 246` (Exercise 7).

Theory: [THEORY.md, Chapter 10](THEORY.md#chapter-10--open-quantum-systems-and-decoherence).

---

## Chapter 11 — Quantum Information: Qubits, Gates and Algorithms

The notebook [notebooks/ch11-quantum-information.ipynb](notebooks/ch11-quantum-information.ipynb)
runs Grover's search for one and four marked items out of 1024 and shows
the success probability rising and falling (Exercise 7). It teleports 1000
random qubits and compares with Bob ignoring Alice's bits and with a
measure-and-prepare strategy (Exercise 4). It turns Deutsch–Jozsa into a
measurement of a function's bias, prints the superdense-coding table, and
lets the quantum Fourier transform find a period, for `r = 4`
(Exercise 8) and for an `r` that does not divide 16.

Qubit 0 is the most significant (leftmost) tensor factor; states are
complex vectors of length `2ⁿ`.

### Gates

`GATE_H`, `GATE_S`, `GATE_T`, `GATE_CNOT`, `GATE_CZ` and `GATE_SWAP` as
complex matrices; `HXH = Z`, `T² = S`, `S² = Z` and
`CNOT = (I ⊗ H) CZ (I ⊗ H)` hold as matrix identities (Exercise 1).

### `controlled_phase(phi)`

`diag(1, 1, 1, e^{iφ})`.

### `apply_gate(state, gate, targets, n_qubits)`

Applies a `k`-qubit gate to the listed qubits of an `n`-qubit state by
tensor contraction, without building a `2ⁿ × 2ⁿ` matrix.

### `circuit_unitary(gates, n_qubits)`

The unitary of a gate list `[(gate, targets), …]`, built column by column.

### `teleport(psi)`

Simulates teleportation from qubit 0 to qubit 2 through `|Φ⁺⟩` and returns
the four branches `(m0, m1, probability, Bob's corrected state)`. Every
branch has probability ¼ and fidelity 1 for every input.

### `superdense_probabilities()`

The 4 × 4 table `P[message, outcome]` of superdense coding: the identity,
two bits decoded with certainty (Exercise 5).

### `deutsch_jozsa_zero_probability(f_values)`

The probability of `|0…0⟩` after `H^{⊗n}`, the phase oracle `(−1)^{f(x)}`
and `H^{⊗n}`: 1 for a constant `f`, 0 for a balanced one (Exercise 6).

### `grover_success(n_qubits, marked, iterations)`

The success probability after `k` Grover iterations, by state-vector
simulation. For `N = 1024` and one marked item it follows
`sin²((2k+1)θ)` to `10⁻¹²`: 0.999461 at `k = 25`, 2.3 × 10⁻⁴ at `k = 50`.
With four marked items, 0.999947 at `k = 12`.

### `grover_optimal_iterations(n_items, n_marked=1)`

`⌊π/(4θ)⌋` with `sin θ = √(M/N)`: 25 for `N = 1024`, 12 for four marked
items.

### `qft_matrix(n_qubits)`

`F_jk = e^{2πijk/N}/√N`, `N = 2ⁿ`, the same convention as `√N·ifft`.
Applied to the period-4 state on 16 basis states it gives four peaks of
probability ¼ (Exercise 8).

### `qft_circuit(n_qubits)`

The textbook circuit as a gate list: `n(n+1)/2` Hadamards and controlled
phases and `⌊n/2⌋` swaps (12 gates for `n = 4`). Its `circuit_unitary`
equals `qft_matrix` to `10⁻¹²` for `n = 1 … 6`.

Theory: [THEORY.md, Chapter 11](THEORY.md#chapter-11--quantum-information-qubits-gates-and-algorithms).

---

## Chapter 12 — Relativistic Quantum Mechanics: Klein–Gordon and Dirac

The notebook [notebooks/ch12-dirac.ipynb](notebooks/ch12-dirac.ipynb)
checks the Clifford algebra in both representations and draws the free
Dirac spectrum, with the helicity of Exercise 3. It follows the
hydrogen-like 1s binding energy from `Z = 1` to the collapse of the Dirac
level at `Zα = 1` (the Klein–Gordon level collapses already at `Zα = ½`),
for the α⁴ formula, the Dirac equation and the Klein–Gordon equation, with
uranium as in Exercise 5. It shows the pairing of Dirac Landau levels that
is `g = 2`, scans the Klein step through its three regimes for both choices
of the transmitted momentum (Exercise 6), and plots the Zitterbewegung of
the spinor `(1, 0, 0, 0)` against its closed form (Exercise 7).

Natural units `ħ = c = 1` inside the Dirac matrices (energies and momenta
in units of `m`); hydrogen energies as fractions of `mc²`. The metric is
`MINKOWSKI_METRIC = diag(1, −1, −1, −1)`.

### `dirac_gammas(representation="dirac")`

`γ⁰ … γ³` as an array of shape `(4, 4, 4)`, in the Dirac representation
(`γ⁰ = diag(I, −I)`) or the Weyl representation (`γ⁰` off-diagonal). Both
satisfy `{γ^μ, γ^ν} = 2g^{μν}` exactly.

### `dirac_gamma5(gammas)`

`γ⁵ = iγ⁰γ¹γ²γ³`; in the Weyl representation `diag(−1, −1, 1, 1)`
(Exercise 1).

### `dirac_hamiltonian(p, m, potential=0.0)`

`H = α·p + βm + V` (Dirac representation), a 4 × 4 matrix. Its
eigenvalues are `±√(p² + m²)`, each twice: `±1.640122` for
`p = (0.3, −0.4, 1.2)`, `m = 1` (Exercise 3).

### `dirac_hydrogen_energy(n, j, Z=1, binding=False)`

The exact Dirac–Coulomb energy as a fraction of `mc²`, or with
`binding=True` the binding `1 − E/mc²`, computed without cancellation.
`nan` once `Zα > j + ½`. Hydrogen 1s is bound by 13.6058743 eV; the
`2p₃/₂–2p₁/₂` splitting is 10.94965 GHz. For `Z = 92` the 1s binding is
132.280 keV, against 128.135 keV from the α⁴ formula and 115.159 keV from
Bohr (Exercise 5).

### `klein_gordon_hydrogen_energy(n, l, Z=1, binding=False)`

The exact spin-0 Coulomb energy as a fraction of `mc²`, depending on `n`
and `l`. Its `2p–2s` splitting for hydrogen is 29.201 GHz, with 2s below
2p (Exercise 2).

### `dirac_step_coefficients(energy, v0, m=1.0, branch="group")`

Reflection and transmission `(R, T)` of a spin-up plane wave on the step
`V = V₀θ(z)`, from four-spinors matched at the step and the currents
`ψ†α_zψ`. In the Klein zone `V₀ > E + m` the transmitted momentum is chosen
by its group velocity (`"group"`) or its phase velocity (`"phase"`). For
`E = 2`, `m = 1`, `V₀ = 5`: `R = 0.176571`, `T = 0.823429` (group) and
`R = 5.663429`, `T = −4.663429` (phase). Below the Klein zone: `R = 0.016133`
at `V₀ = 0.5` and `R = 1` at `V₀ = 2` (Exercise 6). At the gap edges
`V₀ = E ± m` the transmitted momentum vanishes, carries no current, and the
function returns `R = 1`, `T = 0`, the limit from either side.

### `dirac_landau_levels(m, qb, n_fock=80)`

The positive levels of `α_xπ_x + α_yπ_y + βm` in a uniform field, on a
Fock space truncated to `n_fock` levels. Eigenvectors with most of their
weight on the top Fock level are dropped: the one truncation artefact at
`E = m`, and with it one of the two exact eigenvectors of the highest
level `n = n_fock − 1`, which therefore appears once. The kept levels are
exact, `√(m² + 2n qB)`, `n = 0` once and every other `n` twice:
for `m = 1`, `qB = 0.1`, 1.00000000, 1.09544512 (twice), 1.18321596
(twice), …

### `zitterbewegung_velocity(p, m, times)`

`⟨α_z⟩(t)` for the spinor `(1, 0, 0, 0)` with momentum `p` along `z`,
evolved with the core's `evolve`. It equals `(mp/E²)(1 − cos 2Et)`; the
position amplitude `mp/2E³` is largest at `p = m/√2`, where it is
`1/(3√3) = 0.192450` (Exercise 7).

Theory: [THEORY.md, Chapter 12](THEORY.md#chapter-12--relativistic-quantum-mechanics-kleingordon-and-dirac).

---

## The shared core

The top of [`aqm.py`](aqm.py) holds the constants and helpers that every
chapter uses.

### Constants

`HBAR`, `H_PLANCK`, `C_LIGHT`, `K_B`, `E_CHARGE`, `M_E`, `M_P`, `ALPHA`,
`EV`, `A0` (the Bohr radius), `HARTREE_EV` and `HBARC_MEV_FM`
(`ħc = 197.33 MeV fm`), from CODATA 2022 via `scipy.constants`
(`1/α = 137.036`). The Pauli matrices are `SIGMA_X`, `SIGMA_Y`,
`SIGMA_Z`, with `SIGMA_0` the identity and `PAULI` the triple.

### `grid(n, length, centered=True)`

`n` equally spaced interior points of a box of the given length, and the
spacing `h = length/(n + 1)`. With `centered=True` the box is
`[−L/2, L/2]`.

### `fd_hamiltonian(potential, h, mass=1.0, hbar=1.0)`

The second-order finite-difference `H = −ħ²/(2m) d²/dx² + V` with
Dirichlet walls, as a dense matrix; `potential` is the array `V(x_i)`.

### `eigenstates(hamiltonian, k=None, h=None)`

The lowest `k` eigenvalues and eigenvectors (columns) of a Hermitian
matrix; with the grid spacing `h`, the vectors are normalized so that
`Σ|ψ|²h = 1`.

### `evolve(hamiltonian, psi0, t, hbar=1.0)`

`ψ(t) = exp(−iHt/ħ)ψ(0)` through the eigendecomposition of `H`.

### `norm_on_grid(psi, h)`

`Σ|ψ|²h`.

### `dagger(a)`, `commutator(a, b)`, `anticommutator(a, b)`

`A†`, `[A, B]` and `{A, B}`.

### `kron(*ops)`

The Kronecker product of any number of matrices, left to right.

### `expectation(op, state)`

`⟨ψ|A|ψ⟩` for a state vector, or `Tr(ρA)` for a density matrix.

### `partial_trace(rho, dims, keep)`

The reduced density matrix of the subsystems listed in `keep`, for a state
on a product of spaces of dimensions `dims`. For the singlet,
`partial_trace(ρ, [2, 2], keep=[0])` is `I/2`.
