# An Introduction to Quantum Field Theory — Theory Companion

[DOCUMENTATION.md](DOCUMENTATION.md) explains what each chapter's notebook
explores and what every function of [`qft.py`](qft.py) computes. This
companion explains **why**: the derivations behind each result in natural
units (ħ = c = 1, metric (+, −, −, −)), the closed forms the numerics are
checked against, and the places where single-particle intuition or a naive
calculation fails. Each chapter keeps the course's numbering and has four
parts: *Theory*, *Worked example*, *Exercises* (with answers) and *Test
sketch*.

The reader: a first-year graduate student (or strong final-year
undergraduate) who knows quantum mechanics at the level of the
advanced-quantum-mechanics course (including the Dirac equation), special
relativity with four-vectors, and classical mechanics in Lagrangian form.

Every number below is printed by
[`theory_examples.py`](theory_examples.py), which uses the same module the
notebooks in [`notebooks/`](notebooks/) import and checks each result
against an independent value (a few exercise answers that are plain
arithmetic on a checked number are only printed):

```bash
make theory     # runs theory_examples.py: NumPy and SciPy only, no Jupyter
```

```text
=============================================
 theory scorecard: 240 / 240 checks passed
=============================================
```

Platform for every number: x86-64 Linux, Python 3.11, NumPy 2.4, SciPy 1.17,
with CODATA 2022 constants from `scipy.constants`. The computations are
deterministic (seeded where random); results are printed to at most about
eight significant digits so they do not depend on the linear-algebra
library.

The test sketches run as written after `import numpy as np` and
`import qft`; anything else a sketch needs, it defines itself.

Fields as infinitely many oscillators: the course starts from a lattice of
coupled oscillators the module can diagonalize, takes the continuum limit,
and then computes real observables — Casimir energies, cross sections, the
running of α, g − 2 — checking each against its closed form.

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
13. [Further reading](#further-reading)

---

## Chapter 1 — Why Fields: Relativity, Causality and Natural Units

### Theory

**Natural units.** Quantum field theory sets `ħ = c = 1`, which leaves one
unit: energy, usually GeV. Mass, energy and momentum are measured in GeV,
length and time in GeV⁻¹. Two conversion constants carry every number
back to the laboratory:

    ħc = 197.327 MeV fm,        (ħc)² = 0.3894 GeV² mb,

so a length of 1 GeV⁻¹ is 0.1973 fm, and a cross section of 1 GeV⁻² is
0.3894 mb. Since the 2019 SI fixed `h`, `c` and `e`, both are exact. A mass `m`
defines a length, the reduced Compton wavelength `ƛ = ħ/(mc) = 1/m`. For
the electron it is 386.159 fm; for the charged pion it is 1.414 fm, which
is the range of the nuclear force.

**The Lorentz group.** Write four-vectors as `x^μ = (t, x)`, with the metric
`g = diag(+1, −1, −1, −1)`, so `x·y = x⁰y⁰ − x·y`. A Lorentz transformation is
any real 4 × 4 matrix with

    Λᵀ g Λ = g,

which is the statement that it preserves every interval `x·x`. Rotations and
boosts generate the proper orthochronous subgroup. A boost along `x̂` is

    Λ = [[cosh η, sinh η, 0, 0], [sinh η, cosh η, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],

with rapidity `η`, velocity `v = tanh η` and `γ = cosh η`. Collinear boosts
form a one-parameter group, `B(η₁)B(η₂) = B(η₁ + η₂)`. Rapidities add, and
taking `tanh` of the sum gives relativistic velocity addition. Boosts along
different axes do not commute, and their product is a boost times a
rotation (the Thomas–Wigner rotation, Exercise 2). An interval is
timelike (`x² > 0`), lightlike or spacelike (`x² < 0`). The time order of two
spacelike-separated events depends on the frame. So if one measurement
could influence another at spacelike separation, some observer would see
the effect before the cause. In quantum theory this means that
observables at spacelike separation must commute.

**Why single-particle relativistic quantum mechanics fails.** The
Klein–Gordon equation read as a wave equation has negative-energy
solutions and a density that is not positive
([advanced-quantum-mechanics, Chapter 12](../advanced-quantum-mechanics/THEORY.md#chapter-12--relativistic-quantum-mechanics-kleingordon-and-dirac)).
The obvious repair is to keep only the positive square root, `H = √(p² + m²)`.
That Hamiltonian is positive but nonlocal, and the price is causality. The
amplitude for a particle released at the origin to be found at `x` a time `t`
later is

    U(t, x) = ⟨x|e^{−iHt}|0⟩ = ∫ d³p/(2π)³ e^{ip·x − iE_p t},    E_p = √(p² + m²).

Writing `D(t, r) = ∫ d³p/((2π)³ 2E_p) e^{ip·x − iE_p t}` gives `U = 2i ∂D/∂t`.
For spacelike separation, `D = m K₁(ms)/(4π² s)` with `s = √(r² − t²)`
([Chapter 4](#chapter-4--causality-propagators-and-the-feynman-iε)), and
`d(K₁(z)/z)/dz = −K₂(z)/z` gives

    U(t, r) = i m² t K₂(ms) / (2π² s²),    r > t.

Since `K₂(z) ≈ √(π/2z) e^{−z}`, this is small, of order `e^{−m√(r² − t²)}`,
but it is not zero: the particle leaks outside its light cone (Peskin and
Schroeder (1995), §2.1, estimate the same integral by stationary phase). Newton and
Wigner (1949) constructed the natural position operator for a relativistic
particle; its localized states have tails of size `1/m`, and Hegerfeldt
(1974) proved that any state localized at `t = 0` spreads faster than light
at once.

**Where intuition fails: localizing a particle better than its Compton
wavelength.** Nonrelativistic intuition says a particle can be confined
as tightly as we like, at the price of a large momentum spread. Relativity
adds a threshold. Confining a particle to `Δx ≲ ƛ = 1/m` needs `Δp ≳ m`, so
the energy uncertainty is `ΔE ≳ m`. That is enough to create a
particle–antiparticle pair, and a state localized this well is no longer a
one-particle state. To confine an electron to 1 fm takes at least
`Δp ≈ 99 MeV` (the minimum `ħc/(2Δx)`), about `193 m_e`. A theory of relativistic quantum particles must allow
particles to be created and destroyed, and it must be local.

The way out is to make the field the basic object. Operators `φ(x)` are
attached to spacetime points and commute at spacelike separation,
`[φ(x), φ(y)] = 0` for `(x − y)² < 0`. Particles are the quanta of the field
([Chapter 3](#chapter-3--canonical-quantization-of-the-free-scalar-field)).
The amplitude computed above survives in the field theory as the
correlator `D(x − y)`. In the commutator its spacelike tail cancels against
the antiparticle's
([Chapter 4](#chapter-4--causality-propagators-and-the-feynman-iε)).

### Worked example

The program checks the conversion constants against the CODATA 2022
table entries that `scipy.constants` carries. It then composes two boosts
along `x` with `v = 0.6` and `v = 0.8`. Their rapidities are `ln 2` and `ln 3`, so
the composition has rapidity `ln 6` and `v = tanh ln 6 = 35/37`. Next it
builds a random Lorentz matrix from three boosts and three rotations
(seeded) and checks `Λᵀ g Λ = g` and the invariance of `x·x` for a spacelike
event. Last, it computes `U(t, r)` at `t = 1` (units `1/m`) by direct
momentum integration. The integral `∫₀^∞ p sin(pr) e^{−iE_p t} dp` does not
converge on its own, so the program inserts `e^{−εE_p}`, which turns `t` into
`t − iε`. It integrates for `ε = 0.02`, 0.01 and 0.005, extrapolates
quadratically to `ε = 0`, and compares the result with the closed form:

```text
  hbar c = 197.32698 MeV fm;  electron hbar/(m_e c) = 386.15927 fm;  1 GeV^-2 = 0.38937937 mb
  [PASS] hbar c vs CODATA table entry (MeV fm): got 197.3269805, expected 197.3269805 (tol 1e-09)
  [PASS] reduced Compton wavelength vs CODATA (fm): got 386.1592674, expected 386.1592674 (tol 1e-06)
  [PASS] (hbar c)^2 in GeV^2 mb vs 0.3893793721: got 0.3893793722, expected 0.3893793721 (tol 1e-09)
  rapidities: atanh(0.6) = 0.69314718 = ln 2, atanh(0.8) = 1.09861229 = ln 3
  B(0.6) B(0.8) along x: v = 0.94594595 = (0.6 + 0.8)/(1 + 0.48) = 35/37
  [PASS] atanh(0.6) = ln 2: got 0.6931471806, expected 0.6931471806 (tol 1e-14)
  [PASS] atanh(0.8) = ln 3: got 1.098612289, expected 1.098612289 (tol 1e-14)
  [PASS] B(eta1) B(eta2) = B(eta1 + eta2) to 1e-13
  [PASS] composed velocity = 35/37: got 0.9459459459, expected 0.9459459459 (tol 1e-14)
  [PASS] velocity_addition(0.6, 0.8) = tanh(ln 6): got 0.9459459459, expected 0.9459459459 (tol 1e-14)
  random Lorentz transformation (3 boosts, 3 rotations): x = [1.0, 2.0, -0.5, 0.3]
    x'^0 = 2.400131, but x.x = -3.34000000 -> x'.x' = -3.34000000
  [PASS] Lambda^T g Lambda = g to 1e-12
  [PASS] interval invariant: got -3.34, expected -3.34 (tol 1e-11)
  U(t, r) = <x|exp(-i t sqrt(p^2 + m^2))|0>, m = 1, t = 1 (outside the light cone):
      r   numeric, eps -> 0   closed form i m^2 t K2(ms)/(2 pi^2 s^2)   e^{-m s}
    2.0    6.5903e-03 i          6.5903e-03 i                        1.7692e-01
  [PASS] r = 2: extrapolated numeric U = closed form to 1e-5 (relative)
    5.0    1.2605e-05 i          1.2605e-05 i                        7.4542e-03
  [PASS] r = 5: extrapolated numeric U = closed form to 1e-5 (relative)
   10.0    1.1612e-08 i          1.1612e-08 i                        4.7734e-05
  [PASS] r = 10: extrapolated numeric U = closed form to 1e-5 (relative)
  [PASS] regulated U(1 - 0.3i, 2): numeric = closed form at complex time to 1e-12
```

At fixed `t`, the amplitude is purely imaginary and falls as `e^{−ms}` times a
power, `s^{−5/2}`. Ten Compton wavelengths out it is `1.2 × 10⁻⁸ m³`: small,
but the light cone should be a sharp boundary, and this amplitude crosses
it. The regulated integral, at complex time `1 − 0.3i`, matches the same
formula to 10⁻¹², which confirms the analytic continuation behind the
`ε`-trick that Chapter 4 uses again.

### Exercises

1. The range of the Yukawa potential from one-pion exchange is the pion's
   reduced Compton wavelength. Compute it for `m_π± = 139.570 MeV`.
2. Boost along `x` with `v = 0.6`, then along `y` with `v = 0.8`. Show that the
   product is not a pure boost, find the leftover rotation angle, and
   check `cos θ = (γ₁ + γ₂)/(1 + γ₁γ₂)`.
3. A pointlike process has `σ ~ 1/s` on dimensional grounds. Express this
   in microbarns at `√s = 10 GeV`.
4. How large is the momentum spread of an electron confined to 1 fm, in
   MeV and in units of `m_e c`? What does this imply for the number of
   particles in the box?
5. Derive `U = 2i ∂D/∂t` and the closed form of `U` from `D`. Show that `U → 0`
   for `r > 0` as `t → 0`, since `U(0, x) = δ³(x)`.

<details><summary>Answers</summary>

1. `ƛ_π = 197.327/139.570 fm = 1.414 fm`.
2. The product `Λ = B_y B_x` maps the rest frame to a four-velocity `u`. The
   pure boost `B(u)` to that four-velocity leaves `R = B(u)⁻¹Λ`, a rotation
   about `z` by 18.92°, with `cos θ = 35/37`. This is the origin of Thomas
   precession.
3. `1/s = 0.01 GeV⁻² = 3.894 μb`.
4. `Δp ≥ ħ/(2Δx) = 98.66 MeV/c ≈ 193 m_e c`. The kinetic energy is far
   above the pair threshold `2m_e`, so the box holds an indefinite number of
   `e⁺e⁻` pairs.
5. `∂D/∂t` brings down `−iE_p`, which cancels the `1/(2E_p)`, so `U = 2i ∂_t D`.
   With `∂s/∂t = −t/s` and `d(K₁(ms)/s)/ds = −m K₂(ms)/s`, the result is
   `∂_t D = m² t K₂(ms)/(4π² s²)`. At `t = 0` this vanishes for `r > 0`.

```text
  --- exercise answers
  1. pion Compton wavelength (Yukawa range) = 1.4138 fm
  [PASS] 1. hbar/(m_pi c) = 197.327/139.570 fm: got 1.413816931, expected 1.41382 (tol 2e-05)
  2. Thomas-Wigner rotation of B_y(0.8) B_x(0.6): 18.92 deg
  [PASS] 2. cos(theta) = (g1 + g2)/(1 + g1 g2) = 35/37: got 0.9459459459, expected 0.9459459459 (tol 1e-12)
  [PASS] 2. the leftover rotation is a rotation (R^T R = 1, det 1)
  3. sigma ~ 1/s at sqrt(s) = 10 GeV: 3.8938 microbarn
  [PASS] 3. 0.01 GeV^-2 in microbarn: got 3.893793722, expected 3.893794 (tol 1e-05)
  4. localizing to 1 fm: dp >= hbar c/(2 fm) = 98.66 MeV = 193 m_e c
  [PASS] 4. 197.327/2 MeV: got 98.66349023, expected 98.66349 (tol 1e-05)
```
</details>

### Test sketch

```python
assert np.allclose(qft.boost_matrix(np.log(2)) @ qft.boost_matrix(np.log(3)),
                   qft.boost_matrix(np.log(6)), atol=1e-13)
lam = qft.rotation_matrix(0.7, (1, 2, 3)) @ qft.boost_matrix(1.3, (0, 1, 1))
assert qft.is_lorentz(lam, 1e-12)
assert abs(qft.velocity_addition(0.6, 0.8) - 35 / 37) < 1e-15
u_num = qft.sqrt_hamiltonian_amplitude_numeric(1.0, 2.0, 1.0, eps=0.3)
assert abs(u_num - qft.sqrt_hamiltonian_amplitude(1.0 - 0.3j, 2.0, 1.0)) < 1e-12
assert abs(qft.GEV_INV2_MB - 0.3893793721) < 1e-9
```

---

## Chapter 2 — Classical Field Theory and Noether's Theorem

### Theory

**Lagrangian densities.** A field theory has an action
`S = ∫ d⁴x ℒ(φ, ∂_μφ)` with a local Lagrangian density. Requiring `δS = 0`
for variations that vanish on the boundary gives the Euler–Lagrange
equation

    ∂_μ ( ∂ℒ/∂(∂_μφ) ) − ∂ℒ/∂φ = 0.

For `ℒ = ½∂_μφ∂^μφ − ½m²φ²`, this is the Klein–Gordon equation
`(∂_t² − ∇² + m²)φ = 0`. The momentum conjugate to `φ` is `π = ∂ℒ/∂φ̇ = φ̇`,
and the Hamiltonian density is `ℋ = ½π² + ½(∇φ)² + ½m²φ²`.

**Klein–Gordon from masses and springs.** Put a mass `a`, the mass of a
length `a` of the field, at each `x_j = ja`. Each one has a displacement `φ_j`,
is coupled to its neighbours by springs of stiffness `1/a`, and is tied to
its rest position by a spring of stiffness `am²`. Then

    L = a Σ_j [ ½φ̇_j² − (φ_{j+1} − φ_j)²/(2a²) − ½m²φ_j² ],
    φ̈_j = (φ_{j+1} − 2φ_j + φ_{j−1})/a² − m²φ_j.

As `a → 0`, `a Σ_j` becomes `∫ dx`, the difference quotient becomes `∂_xφ`, and `L`
becomes `∫ dx ℒ`. Inserting `φ_j ∝ e^{i(kja − ωt)}` gives the lattice
dispersion relation

    ω² = m² + (2/a)² sin²(ka/2) = m² + k² − k⁴a²/12 + …,

so `ω/√(k² + m²) − 1 ≈ −k⁴a²/(24ω²)`. The wavenumbers are confined to the
Brillouin zone `|k| ≤ π/a`, and the lattice is a field theory with an
ultraviolet cutoff (the classical chain is
[computational-physics, Chapter 4](../computational-physics/THEORY.md#chapter-4--normal-modes-and-the-dispersion-relation)).
Quantizing these oscillators is
[Chapter 3](#chapter-3--canonical-quantization-of-the-free-scalar-field).

**Noether's theorem.** Suppose the action is unchanged by a continuous
transformation `φ → φ + αΔφ`, up to `ℒ → ℒ + α∂_μK^μ` (Noether 1918). Then

    j^μ = (∂ℒ/∂(∂_μφ)) Δφ − K^μ,     ∂_μ j^μ = 0 on solutions,

and the charge `Q = ∫ d³x j⁰` is constant in time. Translations `x → x − b`
give `Δφ = b^ν∂_νφ` and `K^μ = b^μℒ`, one current for each `ν`. Together they
form the canonical energy–momentum tensor

    T^{μν} = (∂ℒ/∂(∂_μφ)) ∂^νφ − g^{μν} ℒ,     ∂_μ T^{μν} = 0,

with `T^{00} = ℋ` and `P^i = ∫ T^{0i} d³x`. The complex scalar,
`ℒ = ∂_μφ*∂^μφ − m²|φ|² − (λ/4)|φ|⁴`, is also invariant under `φ → e^{−iα}φ`.
Its Noether current and charge (for this sign of the phase) are

    j^μ = i(φ* ∂^μφ − φ ∂^μφ*),     Q = ∫ d³x i(φ*φ̇ − φφ̇*).

For `φ = f e^{−iωt}` the charge is `Q = 2ω∫|f|²`. Positive frequencies carry
positive charge and negative frequencies negative charge. The
"probability density" of the one-particle Klein–Gordon equation was this
charge density all along
([advanced-quantum-mechanics, Chapter 12](../advanced-quantum-mechanics/THEORY.md#chapter-12--relativistic-quantum-mechanics-kleingordon-and-dirac)).

**Noether on the computer.** Discretize time with the leapfrog
(kick–drift–kick) integrator. A phase rotation commutes with both the kick
and the drift, so the discrete map has the U(1) symmetry exactly, and `Q` is
conserved to rounding error. Time translation by less than one step is not
a symmetry of the map, so the energy is not conserved exactly. Instead a
nearby shadow Hamiltonian is conserved. The energy error stays bounded, of
order `dt²`, and does not drift
([computational-physics, Chapter 3](../computational-physics/THEORY.md#chapter-3--ode-integrators-order-symplecticity-shadow-hamiltonians)).

**Where it fails: the canonical T^{μν} need not be symmetric.** For the
Maxwell field, `ℒ = −¼F_{μν}F^{μν}` with `F_{μν} = ∂_μA_ν − ∂_νA_μ`, and the
recipe gives

    T_c^{μν} = −F^{μλ} ∂^νA_λ + ¼ g^{μν} F_{αβ}F^{αβ}.

This tensor is not symmetric, it changes under gauge transformations
`A → A + ∂Λ`, and `T_c^{00}` is not `½(E² + B²)`. Noether's theorem fixes `T^{μν}`
only up to a term `∂_λK^{λμν}` with `K` antisymmetric in `λμ`. Such a term is
conserved identically and does not change the total charges. Belinfante
(1940) added `K^{λμν} = F^{μλ}A^ν`, which on shell gives

    T^{μν} = F^{μλ} F_λ^{ ν} + ¼ g^{μν} F_{αβ}F^{αβ}.

This is symmetric, gauge invariant and traceless, with `T^{00} = ½(E² + B²)`
and `T^{0i} = (E × B)^i`. Angular momentum
conservation, `∂_μM^{μνρ} = 0` with `M^{μνρ} = x^νT^{μρ} − x^ρT^{μν}`, needs
`T^{νρ} = T^{ρν}`. Gravity couples to the symmetric tensor. Spinning fields
such as the Dirac field ([Chapter 7](#chapter-7--the-dirac-field)) need
the same improvement.

### Worked example

First, the program diagonalizes the stiffness matrix `K`
of a periodic chain (`φ̈ = −Kφ`) of length `L = 10` with `m = 1`. It compares
all eigenfrequencies with the dispersion formula, and it follows one mode,
`k = 6π/L`, as `a → 0`. Second, it evolves a complex φ⁴ field (`λ = 1`) from a
positive-frequency wave packet with the leapfrog integrator and records
the Noether energy and charge at every step. For `λ = 0` it compares the
result with two closed forms: the exact solution, and the exact solution
of the discrete map, whose modes rotate by `θ` with
`cos θ = 1 − dt²ω²/2`. Third, it evaluates both Maxwell tensors for
uniform crossed fields `E = x̂`, `B = ŷ`, in the gauge `A⁰ = −E·x`,
`A = ½B × x`.

```text
  ring of length L = 10, m = 1; mode k = 6 pi/L, continuum omega = sqrt(k^2 + m^2) = 2.133789
      N      a    omega_3 (eigenvalue of K)   omega_3/omega - 1   -k^4 a^2/(24 omega^2)
  [PASS] N = 20: all 20 eigenfrequencies = sqrt(m^2 + (2/a)^2 sin^2(ka/2)) to 1e-10
     20  0.500        2.07309382              -2.84450e-02          -2.88822e-02
  [PASS] N = 20: omega_3 vs closed form: got 2.073093819, expected 2.073093819 (tol 1e-10)
  [PASS] N = 40: all 40 eigenfrequencies = sqrt(m^2 + (2/a)^2 sin^2(ka/2)) to 1e-10
     40  0.250        2.11844075              -7.19318e-03          -7.22055e-03
  [PASS] N = 40: omega_3 vs closed form: got 2.118440753, expected 2.118440753 (tol 1e-10)
  [PASS] N = 80: all 80 eigenfrequencies = sqrt(m^2 + (2/a)^2 sin^2(ka/2)) to 1e-10
     80  0.125        2.12994136              -1.80343e-03          -1.80514e-03
  [PASS] N = 80: omega_3 vs closed form: got 2.129941358, expected 2.129941358 (tol 1e-10)
  error ratios N=20/40: 3.9544, N=40/80: 3.9886 (a^2 -> 4)
  [PASS] N = 80: error / leading term -k^4 a^2/(24 omega^2): got 0.9990521408, expected 1 (tol 0.002)
  [PASS] error ratio N=40/80 -> 4: got 3.988620801, expected 4 (tol 0.02)
  complex phi^4 lattice field: N = 256, a = 0.1, m = 1, lambda = 1.0, packet k0 = 2, t = 0..20
    Q(0) = 7.926655  (2 omega0 sqrt(pi) = 7.926655)
  [PASS] Q(0) = 2 omega0 * integral |phi|^2 dx = 2 omega0 sqrt(pi): got 7.926654595, expected 7.926654595 (tol 1e-09)
    dt = 0.02: E(0) = 18.881742, max |E(t) - E(0)|/E(0) = 1.5303e-04
  [PASS] dt = 0.02: charge conserved to 1e-13 (relative)
    dt = 0.01: E(0) = 18.881742, max |E(t) - E(0)|/E(0) = 3.8338e-05
  [PASS] dt = 0.01: charge conserved to 1e-13 (relative)
    energy-error ratio dt = 0.02 vs 0.01: 3.992 (second order -> 4)
  [PASS] energy error is O(dt^2): ratio: got 3.991726629, expected 4 (tol 0.05)
  [PASS] energy error bounded: below 2e-4 at dt = 0.02
    lambda = 0, t = 20: max |phi - exact| = 4.62e-03 (phase error)
  [PASS] lambda = 0: leapfrog = modes with cos(theta) = 1 - dt^2 omega^2/2, to 1e-10
  [PASS] lambda = 0: that phase error, from the two closed forms: got 0.004623586265, expected 0.004623586265 (tol 1e-09)
  Maxwell field, uniform E = x, B = y (A0 = -E.x, A = B x x/2):
    canonical : T00 = +0.000, T03 = +0.500, T30 = +0.000, max|T - T^T| = 0.500
    Belinfante: T00 = +1.000, T03 = +1.000, T30 = +1.000, max|T - T^T| = 0.000, trace = +0.000
  [PASS] Belinfante T00 = (E^2 + B^2)/2: got 1, expected 1 (tol 1e-14)
  [PASS] Belinfante T03 = (E x B)_z: got 1, expected 1 (tol 1e-14)
  [PASS] canonical T03 - T30 (asymmetry): got 0.5, expected 0.5 (tol 1e-14)
  [PASS] gauge change A -> A + dLambda moves T_canonical
  [PASS] ... and leaves T_Belinfante unchanged (to 1e-14)
  [PASS] random gradient: T00 = (E^2+B^2)/2, T0i = (E x B)_i, traceless, symmetric (1e-13)
```

The relative error of the lattice frequency falls by 4 each time `a` is
halved, and at `N = 80` it is the leading term `−k⁴a²/(24ω²)` to 0.1%. The
charge stays at `7.926655 = 2ω₀√π` to 13 digits at every step of both runs, while
the energy wobbles by 1.5 × 10⁻⁴, a quarter of that at half the step,
with no drift. In the linear case the leapfrog field is the exact solution
of a modified dispersion relation. Space discretization lowers `ω` (the
sine), and time discretization raises it (the arccosine), which leaves a
phase error of 4.6 × 10⁻³ at `t = 20`. The canonical Maxwell tensor puts
zero energy density in a field whose energy density is 1, and its
momentum density `T_c^{03} = 0.5` differs from its energy flux `T_c^{30} = 0`,
which in units `c = 1` must be equal. A gauge transformation changes it. The Belinfante tensor gives
`T^{00} = T^{03} = 1` in any gauge.

### Exercises

1. Find the highest frequency of the lattice field with `a = 0.1` and `m = 1`.
   Use the leapfrog map's eigenvalues to show that the integrator is stable
   only for `dt < 2/ω_max` (the CFL condition), and give that bound.
2. Show that `Q = 2ω∫|f|²` for `φ = f e^{−iωt}`, and that `Q < 0` for
   `φ = f e^{+iωt}`. What is `Q` for a real field?
3. Show that the canonical tensor of a real scalar is symmetric, and that
   its trace is `T^μ_μ = −∂_μφ∂^μφ + 2m²φ²`.
4. Show that the Belinfante term changes the energy density by
   `T^{00} − T_c^{00} = −∇·(A⁰E)` on shell, and check this against the
   worked example.

<details><summary>Answers</summary>

1. `ω_max = √(m² + 4/a²) = √401 = 20.025` at the zone edge `k = π/a`. A mode
   rotates by `θ` per step with `cos θ = 1 − dt²ω²/2`, which is real only if
   `dt ω ≤ 2`. So `dt < 0.09988`. The program finds bounded motion at
   `dt = 0.0995` and exponential growth at `dt = 0.1005`.
2. `φ̇ = −iωφ` gives `i(φ*φ̇ − φφ̇*) = 2ω|f|²`. Flipping the sign of `ω` flips `Q`.
   For real `φ` the current vanishes identically: a real field has no
   charge, and its particles are their own antiparticles.
3. `∂ℒ/∂(∂_μφ) = ∂^μφ`, so `T^{μν} = ∂^μφ∂^νφ − g^{μν}ℒ`, which is symmetric.
   With `g^μ_μ = 4` the trace is `(∂φ)² − 4ℒ = −(∂φ)² + 2m²φ²`.
4. For `μ = ν = 0`, `∂_λ(F^{0λ}A⁰) = ∂_i(F^{0i}A⁰) = −∇·(A⁰E)`. In the
   example, `A⁰E = −x x̂` and `−∇·(A⁰E) = 1`, which is `1 − 0`, the Belinfante
   minus the canonical `T^{00}`.

```text
  --- exercise answers
  1. a = 0.1, m = 1: omega_max = 20.0250, leapfrog stable for dt < 2/omega_max = 0.09988
  [PASS] 1. omega_max = sqrt(m^2 + 4/a^2) = sqrt(401): got 20.02498439, expected 20.02498439 (tol 1e-12)
  [PASS] 1. leapfrog at dt = 0.0995 stays bounded, at dt = 0.1005 blows up (lambda = 0)
```
</details>

### Test sketch

```python
k = qft.lattice_kg_stiffness(40, 0.25, 1.0)
w = np.sqrt(np.linalg.eigvalsh(k))
ks = 2 * np.pi * np.fft.fftfreq(40, d=0.25)
assert np.allclose(w, np.sort(qft.lattice_kg_dispersion(ks, 0.25, 1.0)), atol=1e-10)
x = 0.1 * (np.arange(256) - 128)
phi0 = np.exp(-x**2 / 2 + 2j * x)
v0 = -1j * np.sqrt(5) * phi0
phi, v, en, q = qft.leapfrog_field(phi0, v0, 0.02, 1000, 0.1, 1.0, 1.0, record_every=1)
assert np.ptp(q) < 1e-13 * abs(q[0]) and np.ptp(en) < 3e-4 * en[0]
tb = qft.em_belinfante_stress_tensor(qft.em_gradient_for_fields([1, 0, 0], [0, 1, 0]))
assert np.allclose(tb, tb.T) and abs(tb[0, 0] - 1) < 1e-14
```

---

## Chapter 3 — Canonical Quantization of the Free Scalar Field

### Theory

**A field is a set of oscillators.** Fourier-transform the Klein–Gordon
field of [Chapter 2](#chapter-2--classical-field-theory-and-noethers-theorem).
Each momentum mode is a harmonic oscillator of frequency
`E_p = √(p² + m²)`. Quantize it as in
[quantum-mechanics, Chapter 5](../quantum-mechanics/THEORY.md#chapter-5--the-harmonic-oscillator):

    φ(x) = ∫ d³p/(2π)³ (2E_p)^{−1/2} ( a_p e^{ip·x} + a_p† e^{−ip·x} ),
    π(x) = ∫ d³p/(2π)³ (−i)(E_p/2)^{1/2} ( a_p e^{ip·x} − a_p† e^{−ip·x} ).

The equal-time canonical commutator `[φ(x), π(y)] = iδ³(x − y)` holds if
and only if

    [a_p, a_q†] = (2π)³ δ³(p − q),     [a_p, a_q] = 0.

Substituting into `H = ∫ d³x ½(π² + (∇φ)² + m²φ²)` gives

    H = ∫ d³p/(2π)³ E_p ( a_p†a_p + ½ [a_p, a_p†] ),
    P = ∫ d³p/(2π)³ p a_p†a_p.

In the Heisenberg picture `a_p → a_p e^{−iE_p t}`, so `φ(x)` carries positive
frequencies with `a` and negative frequencies with `a†`.

**Fock space.** The vacuum is defined by `a_p|0⟩ = 0` for every `p`. One
particle is `|p⟩ = √(2E_p) a_p†|0⟩`. The factor `√(2E_p)` makes the
normalization `⟨p|q⟩ = 2E_p(2π)³δ³(p − q)` Lorentz invariant, because
`d³p/(2E_p)` is an invariant measure. Because the `a_p†` commute, a state
`a_p†a_q†|0⟩` is symmetric in `p` and `q`, and the quanta are bosons. The Hilbert
space is the direct sum of the `n`-particle sectors for every `n`. The theory
has room for creation and annihilation from the start, which a
one-particle wave equation lacks
([Chapter 1](#chapter-1--why-fields-relativity-causality-and-natural-units)).
On a chain the same statements are finite-dimensional linear algebra. `N`
coupled oscillators have normal modes `ω_k`. The ground state is the product
of the mode ground states, with energy `E₀ = ½Σ_k ω_k`. Every eigenstate is
labelled by occupation numbers `n_k`, with energy `E₀ + Σ_k n_k ω_k`.

**Where intuition fails: the vacuum energy is infinite.** The term
`½[a_p, a_p†] = ½(2π)³δ³(0)` is the zero-point energy `½E_p` of every mode, and
`(2π)³δ³(0)` is the volume `V`. So `E₀ = V ∫ d³p/(2π)³ ½E_p`, which with a
momentum cutoff `Λ` grows like `VΛ⁴/(16π²)`. Normal ordering, which moves all
`a†` to the left, defines `:H:` with `:H:|0⟩ = 0`. Without gravity only energy
differences are observable, so this is legitimate. What cannot be thrown
away is how the zero-point energy changes when the boundary conditions
change. That change is the Casimir effect (Casimir 1948).

**The 1D Casimir energy.** Take a massless field on a line with `φ = 0` at
two points a distance `L` apart. The modes inside are `ω_n = nπ/L`, and the
zero-point energy `½Σ_n nπ/L` diverges. Regulate it with a smooth cutoff
`e^{−εω_n}`. With `t = επ/L`,

    E(L, ε) = (π/2L) Σ_n n e^{−nt} = (π/2L) e^t/(e^t − 1)²
            = (π/2L) [ 1/t² − 1/12 + t²/240 − t⁴/6048 + … ]
            = L/(2πε²) − π/(24L) + O(ε²).

The divergent term is an energy density `1/(2πε²)` times the length. The
field outside the two points carries the same density, so in a fixed total
length the divergent terms add up to a constant and exert no force. The
finite remainder

    E_Cas = −π/(24L),     F = −dE_Cas/dL = −π/(24L²)

is independent of the regulator and attractive. Zeta-function
regularization gets the same result in one line: `½(π/L)Σn → (π/2L)ζ(−1)`
with `ζ(−1) = −1/12`. A lattice with spacing `a` is a third regulator, and it
has a closed form. For `N` interior sites, `L = (N + 1)a` and
`ω_j = (2/a) sin(jπ/(2(N + 1)))`, so

    E₀ = ½ Σ_j ω_j = (1/(2a)) [cot(πa/(4L)) − 1]
       = 2L/(πa²) − 1/(2a) − π/(24L) − π³a²/(5760 L³) − π⁵a⁴/(967680 L⁵) − … .

(At `L ≈ 10a` the `L⁻⁵` term is still needed to match the sum to `10⁻⁹`.)
The divergent pieces differ: a bulk density `2/(πa²)` instead of `1/(2πε²)`,
plus a boundary energy `−1/(2a)` that does not depend on `L`. The
`L`-dependent finite part, `−π/(24L)`, is the same. Regularization and the
ways it can fail are the subject of
[quantum-field-dynamics, Chapter 4](../quantum-field-dynamics/THEORY.md#chapter-4--loops-divergences-and-regularization).
The three-dimensional version, between conducting plates, is in
[Chapter 8](#chapter-8--the-electromagnetic-field-and-photons).

### Worked example

The program checks three things. First, that the quantized chain really is
a set of independent oscillators. It writes the Hamiltonian of three
coupled sites (massless, `a = 1`, fixed ends) in the Fock basis of the
uncoupled sites, truncated at 12 levels per site, diagonalizes the
1728 × 1728 matrix, and compares the six lowest levels with
`E₀ + Σn_kω_k`. Second, it sums the zero-point energies of the massless
chain from the eigenvalues of `K`, compares the sum with the `cot` formula,
and extracts the finite part. Third, it does the exponentially regulated
sum term by term, and it evaluates `ζ(−1)`.

```text
  3 coupled oscillators (massless chain, a = 1, fixed ends): normal modes 0.765367, 1.414214, 1.847759
  exact diagonalization, site Fock basis truncated at 12 levels (dimension 1728):
    E = 2.013670 2.779037 3.427883 3.544404 3.861429 4.193250
    E0 + sum_k n_k omega_k = 2.013670 2.779037 3.427883 3.544403 3.861429 4.193250
  [PASS] ground state = (1/2) sum omega_k = (sqrt(2 - sqrt2) + sqrt2 + sqrt(2 + sqrt2))/2: got 2.013669746, expected 2.013669746 (tol 1e-06)
  [PASS] six lowest levels = E0 + n.omega (0, w1, w2, 2w1, w3, w1 + w2) to 1e-5
  massless chain, a = 1, fixed ends, L = (N + 1)a: E0 = sum of omega_k/2
      N      L       E0            E0 - 2L/(pi a^2) + 1/(2a)    (that) x L
     10     11      6.4909135       -1.1904018e-02             -0.1309442
  [PASS] N = 10: eigenvalue sum vs (1/(2a))[cot(pi a/(4L)) - 1]: got 6.490913478, expected 6.490913478 (tol 1e-09)
     40     41     25.5982179       -3.1927536e-03             -0.1309029
  [PASS] N = 40: eigenvalue sum vs (1/(2a))[cot(pi a/(4L)) - 1]: got 25.59821791, expected 25.59821791 (tol 1e-09)
    160    161    101.9949703       -8.1304287e-04             -0.1308999
  [PASS] N = 160: eigenvalue sum vs (1/(2a))[cot(pi a/(4L)) - 1]: got 101.9949703, expected 101.9949703 (tol 1e-09)
  [PASS] N = 160: L x (finite part) vs -pi/24 - pi^3/(5760 L^2): got -0.1308999016, expected -0.1308999016 (tol 1e-10)
  exponential cutoff, L = 1: E(eps) = (1/2) sum (n pi/L) e^{-eps n pi/L}
      eps        E(eps)          E - L/(2 pi eps^2)
     0.100       15.785238     -0.13025625
  [PASS] eps = 0.1: sum vs (pi/2) e^t/(e^t - 1)^2: got 15.78523806, expected 15.78523806 (tol 1.6e-08)
  [PASS] eps = 0.1: finite part vs -pi/24 + (pi/2)(t^2/240 - t^4/6048), t = pi eps: got -0.130256251, expected -0.1302562597 (tol 1e-08)
     0.010     1591.418538     -0.13089323
  [PASS] eps = 0.01: sum vs (pi/2) e^t/(e^t - 1)^2: got 1591.418538, expected 1591.418538 (tol 1.6e-06)
  [PASS] eps = 0.01: finite part vs -pi/24 + (pi/2)(t^2/240 - t^4/6048), t = pi eps: got -0.1308932345, expected -0.1308932345 (tol 1e-08)
     0.001   159154.812192     -0.13089963
  [PASS] eps = 0.001: sum vs (pi/2) e^t/(e^t - 1)^2: got 159154.8122, expected 159154.8122 (tol 0.00016)
  [PASS] eps = 0.001: finite part vs -pi/24 + (pi/2)(t^2/240 - t^4/6048), t = pi eps: got -0.1308996293, expected -0.1308996293 (tol 1e-08)
  -pi/24 = -0.130900;  zeta(-1) = -0.08333333, so (pi/(2L)) zeta(-1) = -pi/(24L)
  [PASS] zeta(-1) = -B_2/2 = -1/12: got -0.08333333333, expected -0.08333333333 (tol 1e-14)
```

The coupled Hamiltonian has the Fock spectrum: `E₀ = ½Σω_k = 2.013670`,
then one quantum in mode 1, one in mode 2, two in mode 1, and so on. The
fourth level has the largest truncation error, 1.3 × 10⁻⁷, enough to flip
the last printed digit. The lattice and the exponential
cutoff disagree completely about the divergent terms, yet both give a
finite part that converges to `−π/24 = −0.1309`: −0.1308999 at `N = 160`,
−0.1308996 at `ε = 0.001`. Each approach matches its own closed-form
correction to 10⁻¹⁰ and 10⁻⁸. The leftover divergence did not cancel
here. It was identified as bulk energy and set aside, which is exactly
what renormalization will make systematic.

### Exercises

1. On a periodic ring of `N` sites (`L = Na`, massless), show that
   `E₀ = (1/a) cot(π/(2N))`, and find the Casimir energy. Check it
   numerically at `N = 160`.
2. The Casimir force between plates in 3D needs `Σ n³`. What value does zeta
   regularization assign to it?
3. Restore units and evaluate `E_Cas = −πħc/(24L)` at `L = 1 μm` in eV.
   Compare it with `k_B T` at 300 K.
4. Replace the smooth cutoff by a sharp one, `n ≤ x = ΛL/π`. Show that the
   finite part then depends on the fractional part `f` of `x`, and that its
   average over `f` is `−1/12`.

<details><summary>Answers</summary>

1. `ω_j = (2/a)|sin(πj/N)|` and `Σ_j |sin(πj/N)| = cot(π/(2N))`. Expanding,
   `E₀ = 2L/(πa²) − π/(6L) − π³a²/(360L³) + …`. There is no boundary term on
   a ring, and the Casimir energy is `−π/(6L)`, four times the Dirichlet
   value. At `N = 160`, `L(E₀ − 2L/π) = −0.523602` against
   `−π/6 − π³/(360N²)`.
2. `ζ(−3) = 1/120`. In [Chapter 8](#chapter-8--the-electromagnetic-field-and-photons)
   it gives the `−π²/720` of the plate energy.
3. `−π × 0.19733 eV μm/24 = −0.02583 eV`, almost exactly `k_B T` at 300 K
   (0.02585 eV). A 1D toy, but the scale is right: Casimir forces matter
   at micrometres.
4. `Σ_{n≤N} n = N(N + 1)/2` with `N = x − f` gives
   `x²/2 + x(½ − f) + (f² − f)/2`. The term `x(½ − f)` grows with the cutoff
   and jumps with `L`, so the force picks up a cutoff-sized sawtooth. The
   constant `(f² − f)/2` averages to `(1/3 − 1/2)/2 = −1/12`.

```text
  --- exercise answers
  1. periodic ring N = L = 160: L (E0 - 2L/pi) = -0.523602  (-pi/6 = -0.523599)
  [PASS] 1. ring eigenvalue sum = cot(pi/(2N)): got 101.8558911, expected 101.8558911 (tol 1e-09)
  [PASS] 1. ring Casimir coefficient vs -pi/6 - pi^3/(360 N^2): got -0.52360214, expected -0.52360214 (tol 1e-09)
  2. zeta(-3) = 0.00833333 = 1/120
  [PASS] 2. zeta(-3) = -B_4/4 = 1/120: got 0.008333333333, expected 0.008333333333 (tol 1e-14)
  3. -pi hbar c/(24 L) at L = 1 micron = -0.025830 eV (k_B T at 300 K = 0.025852 eV)
  [PASS] 3. -pi x 0.1973270 eV um / 24: got -0.02583004134, expected -0.02583004128 (tol 1e-08)
```
</details>

### Test sketch

```python
from scipy import special
k = qft.lattice_kg_stiffness(3, 1.0, 0.0, periodic=False)
w = np.sqrt(np.linalg.eigvalsh(k))
e = np.linalg.eigvalsh(qft.chain_fock_hamiltonian(k, 12))
assert abs(e[0] - w.sum() / 2) < 1e-6 and abs(e[1] - e[0] - w[0]) < 1e-6
assert abs(qft.casimir_lattice_energy(40) - qft.casimir_lattice_closed_form(40)) < 1e-9
assert abs(qft.casimir_cutoff_finite_part(1.0, 1e-3) + np.pi / 24) < 1e-6
assert abs(special.zeta(-1.0) + 1 / 12) < 1e-14
```

---

## Chapter 4 — Causality, Propagators and the Feynman iε

### Theory

**The two-point function.** With the mode expansion of
[Chapter 3](#chapter-3--canonical-quantization-of-the-free-scalar-field),
only `a_p a_q†` survives in the vacuum expectation value:

    D(x − y) = ⟨0|φ(x)φ(y)|0⟩ = ∫ d³p/((2π)³ 2E_p) e^{−ip·(x−y)},   p⁰ = E_p.

The measure `d³p/(2E_p)` is Lorentz invariant, so `D` depends only on
`(x − y)²` and the sign of the time difference. For spacelike separation,
go to the frame where the two events are simultaneous. The angular
integral leaves

    D(r) = (1/(4π²r)) ∫₀^∞ (p/E_p) sin(pr) dp = m K₁(mr) / (4π²r),

which tends to `1/(4π²r²)` for `mr ≪ 1` and falls like `e^{−mr}` for `mr ≫ 1`.
The integral is only conditionally convergent: `p/E_p → 1`. Splitting off
`∫₀^∞ sin(pr) dp = 1/r`, its Abel limit with `e^{−εp}`, leaves the massless
correlator plus an absolutely convergent correction, as the program does.

**The commutator.** `[φ(x), φ(y)] = D(x − y) − D(y − x)` is a c-number. If
`x − y` is spacelike, a proper Lorentz transformation, a rotation by `π` in
the simultaneous frame, takes `x − y` to `−(x − y)`. Since `D` is invariant, the
two terms are equal and

    [φ(x), φ(y)] = 0     for (x − y)² < 0.

For a complex field the two terms are a particle going from `y` to `x` and an
antiparticle going from `x` to `y`, and outside the light cone they cancel.
Inside, no continuous transformation reverses the
time order, and the commutator is

    ⟨0|[φ(t, x), φ(0)]|0⟩ = i sgn(t) m J₁(mσ)/(4πσ),   σ = √(t² − r²),

plus a `δ`-function on the light cone. Both statements follow from one
formula. `D(t − iε, r) = m K₁(ms)/(4π²s)`, `s = √(r² − (t − iε)²)`, is analytic
in the lower half `t`-plane. As `ε → 0`, `s²` approaches the positive axis
outside the cone, where `D(t) − D(−t) → 0`, and the negative axis inside,
where `K₁(±imσ)` become Hankel functions that combine into `J₁(mσ)`. Jordan and
Pauli (1928) found this function for the photon field.

**Where it fails: the amplitude outside the light cone is not zero.**
`D(x − y)` is the amplitude for a quantum created at `y` to be found at `x`, and
for spacelike separation it is not zero: it keeps the `e^{−mr}` tail
of the amplitude of
[Chapter 1](#chapter-1--why-fields-relativity-causality-and-natural-units),
and nothing in `D` itself removes it. The vacuum is correlated, and entangled,
across spacelike distances. Causality is a statement about commutators, not
amplitudes. A measurement of `φ` at `x` cannot change any probability at a
spacelike `y`, because the observables commute. These are correlations without
signalling, of the same kind as the Bell pairs of
[quantum-mechanics, Chapter 12](../quantum-mechanics/THEORY.md#chapter-12--identical-particles-entanglement-and-bells-theorem).

**Green's functions and the iε.** A Green's function of the Klein–Gordon
operator satisfies `(□ + m²)G(x) = −iδ⁴(x)`. In Fourier space,
`G̃(p) = i/(p² − m²)`, which has poles at `p⁰ = ±E_p` on the integration
contour. The `p⁰` integral is undefined until we say how to pass the poles,
and each choice is a boundary condition:

- **Retarded:** both poles below the axis. `D_R(x) = θ(x⁰)⟨0|[φ(x), φ(0)]|0⟩`
  vanishes for `t < 0` and outside the light cone. It is the causal response
  to a source.
- **Feynman:** `p² − m² + iε`. The pole at `+E_p` moves below the axis and the
  one at `−E_p` moves above. Closing the contour below for `t > 0` and above for
  `t < 0` gives

      D_F(x) = θ(x⁰) D(x) + θ(−x⁰) D(−x) = ⟨0|T φ(x)φ(0)|0⟩.

  Positive frequencies propagate forward in time, and negative frequencies
  propagate backward, which Feynman (1949) read as antiparticles moving
  forward. `D_F` is the propagator of every Feynman diagram
  ([Chapter 5](#chapter-5--interacting-fields-wicks-theorem-and-feynman-diagrams)).

Each spatial mode is one oscillator, `D_F(x) = ∫ d³p/(2π)³ e^{ip·x} G_{E_p}(t)`,
with

    G_ω(t) = ∫ dk₀/(2π) e^{−ik₀t} i/(k₀² − ω² + iε) = e^{−iω|t|}/(2ω) = ⟨0|T x(t)x(0)|0⟩.

At finite `ε` the poles sit at `±ω′` with `ω′ = √(ω² − iε)`, and the integral is
exactly `e^{−iω′|t|}/(2ω′)`. The small damping is the same `iε` that projects
onto the vacuum in the path integral
([quantum-field-dynamics, Chapter 1](../quantum-field-dynamics/THEORY.md#chapter-1--path-integrals-for-fields)).

### Worked example

The program computes, with `m = 1` and lengths in `1/m`:

- `D(r)` at equal times by numerical `k`-integration, with the massless part
  done analytically and the rest by QUADPACK's Fourier quadrature;
- the commutator at a spacelike point `(t, r) = (1, 2)` and a timelike point
  `(2, 1)`, by `k`-integration with `e^{−εE}` for three values of `ε`, compared at
  each `ε` with the analytically continued `K₁` formula, and as `ε → 0` with the
  `J₁` formula;
- one mode (`ω = 1`, `ε = 0.1`) for the three prescriptions, by integrating
  along the real `k₀` axis, compared with the residue results.

```text
  equal-time correlator D(r) = <0|phi(t, x) phi(t, 0)|0>, m = 1:
      r    numeric k-integral   m K1(mr)/(4 pi^2 r)   massless 1/(4 pi^2 r^2)
     0.1      2.496008e+00         2.496008e+00          2.533030e+00
  [PASS] r = 0.1: k-integral = m K1(mr)/(4 pi^2 r) to 1e-8 (relative)
     0.5      8.391629e-02         8.391629e-02          1.013212e-01
  [PASS] r = 0.5: k-integral = m K1(mr)/(4 pi^2 r) to 1e-8 (relative)
     1.0      1.524649e-02         1.524649e-02          2.533030e-02
  [PASS] r = 1: k-integral = m K1(mr)/(4 pi^2 r) to 1e-8 (relative)
     2.0      1.771422e-03         1.771422e-03          6.332574e-03
  [PASS] r = 2: k-integral = m K1(mr)/(4 pi^2 r) to 1e-8 (relative)
     4.0      7.905268e-05         7.905268e-05          1.583143e-03
  [PASS] r = 4: k-integral = m K1(mr)/(4 pi^2 r) to 1e-8 (relative)
  [PASS] wightman_function(0, 1, 1) = K1(1)/(4 pi^2): got 0.01524648825, expected 0.01524648825 (tol 1e-15)
  commutator C = <0|[phi(t, x), phi(0)]|0> = D(t - i eps, r) - D(-t - i eps, r), m = 1,
  by k-integration with e^{-eps E}:
    (t, r)      eps = 0.3      eps = 0.1      eps = 0.03     eps -> 0
  [PASS] (1, 2), eps = 0.3: k-integral = D(t - ie) - D(-t - ie) to 1e-11
  [PASS] (1, 2), eps = 0.1: k-integral = D(t - ie) - D(-t - ie) to 1e-11
  [PASS] (1, 2), eps = 0.03: k-integral = D(t - ie) - D(-t - ie) to 1e-11
    (1, 2)   -1.74872e-03i -6.49818e-04i -1.97458e-04i   +0.00000e+00i
  [PASS] (1, 2): eps -> 0 of the K1 form = the J1 form to 1e-8
  [PASS] (2, 1), eps = 0.3: k-integral = D(t - ie) - D(-t - ie) to 1e-11
  [PASS] (2, 1), eps = 0.1: k-integral = D(t - ie) - D(-t - ie) to 1e-11
  [PASS] (2, 1), eps = 0.03: k-integral = D(t - ie) - D(-t - ie) to 1e-11
    (2, 1)   +1.52475e-02i +2.25930e-02i +2.54022e-02i   +2.66208e-02i
  [PASS] (2, 1): eps -> 0 of the K1 form = the J1 form to 1e-8
  [PASS] (2, 1): i m J1(m sigma)/(4 pi sigma), sigma = sqrt 3: got 0.02662075225, expected 0.02662075225 (tol 1e-14)
  but at the spacelike point (1, 2): D = m K1(m sqrt 3)/(4 pi^2 sqrt 3) = 2.929840e-03 != 0
  [PASS] D(1, 2) = K1(sqrt 3)/(4 pi^2 sqrt 3): got 0.002929840003, expected 0.002929840003 (tol 1e-15)
  one mode, omega = 1, eps = 0.1: G(t) = int dk0/(2 pi) e^{-i k0 t} G~(k0) on the real k0 axis
    prescription     t     numeric                       closed form
    feynman      +2.0   -0.1681953 -0.4188412i   -0.1681953 -0.4188412i
  [PASS] feynman, t = +2: numeric = closed form to 1e-9
    feynman      -2.0   -0.1681953 -0.4188412i   -0.1681953 -0.4188412i
  [PASS] feynman, t = -2: numeric = closed form to 1e-9
    retarded     +2.0   +0.0000000 -0.7444698i   +0.0000000 -0.7444698i
  [PASS] retarded, t = +2: numeric = closed form to 1e-9
    retarded     -2.0   +0.0000000 +0.0000000i   +0.0000000 +0.0000000i
  [PASS] retarded, t = -2: numeric = closed form to 1e-9
    advanced     +2.0   +0.0000000 +0.0000000i   +0.0000000 +0.0000000i
  [PASS] advanced, t = +2: numeric = closed form to 1e-9
    advanced     -2.0   +0.0000000 -0.7444698i   +0.0000000 -0.7444698i
  [PASS] advanced, t = -2: numeric = closed form to 1e-9
  [PASS] Feynman, eps -> 0: G(2) -> e^{-2i}/2 (real part): got -0.2080734183, expected -0.2080734183 (tol 1e-11)
  Feynman poles at k0 = +-omega', omega' = sqrt(omega^2 - i eps) = 1.0012461 -0.0499378i
  [PASS] Im omega' = -sqrt((|1 - 0.1i| - 1)/2): got -0.04993777184, expected -0.04993777184 (tol 1e-15)
```

The correlator matches `m K₁(mr)/(4π²r)` to 10⁻⁸ at every `r`. It is the
massless `1/(4π²r²)` at short distance and falls far below it beyond one
Compton wavelength. At the spacelike point the regulated commutator is
`−1.97 × 10⁻⁴ i` at `ε = 0.03` and shrinks linearly with `ε` to zero, while `D`
itself is 2.93 × 10⁻³ there. At the timelike point the commutator
converges to `0.02662 i = i J₁(√3)/(4π√3)`. On the real `k₀` axis there is no
contour: where the `iε` sits decides. Added to `k₀² − ω²`, it gives the
time-symmetric `e^{−iω′|t|}/(2ω′)`; added to `k₀` itself, its sign picks a
response only after `t = 0` (retarded) or one only before it (advanced).

### Exercises

1. Show that `D(r)/(1/(4π²r²)) = mr K₁(mr) → 1 + (x²/2)(ln(x/2) + γ − ½)`
   for `x = mr ≪ 1`, and evaluate it at `mr = 0.01`.
2. Compare `D(10)` with its leading large-distance form
   `(m/(4π²r))√(π/(2mr)) e^{−mr}`, and explain the 3.6% difference.
3. For one oscillator (`ω = 1`, unit mass), compute `⟨0|x(t)x(0)|0⟩` at `t = 2`
   from a finite-difference Hamiltonian and compare with `e^{−iωt}/(2ω)`.
4. For a complex field, write `[φ(x), φ†(y)]` as a particle term minus an
   antiparticle term, and show that they cancel at spacelike separation.
5. Derive `D_F(x) = θ(x⁰)D(x) + θ(−x⁰)D(−x)` by closing the `k₀` contour, and
   show that `(□ + m²)D_F = −iδ⁴(x)`.

<details><summary>Answers</summary>

1. `mr K₁(mr) = 0.999739` at `mr = 0.01`, within 3 × 10⁻⁴ of the massless
   value; the correction carries a logarithm, `ln(mr)`.
2. The ratio is 1.036418, the asymptotic Hankel series
   `1 + 3/(8x) − 15/(128x²) + …` of `K₁` at `x = 10`. The 3.6% is mostly the
   first correction, `3/(8x) = 3.75%`, reduced by the next terms.
3. Only `n = 1` contributes, `|⟨0|x|1⟩|² = 1/(2ω)`, so the correlator is
   `e^{−2i}/2 = −0.20807 − 0.45465i`. The grid (`h = 12/601 = 0.01997`) gives
   `−0.20802 − 0.45465i`.
4. `φ = ∫(a_p e^{−ipx} + b_p† e^{ipx})/√(2E_p)` gives
   `[φ(x), φ†(y)] = D(x − y) − D(y − x)`. The first term is from `a, a†`
   (particles) and the second from `b, b†` (antiparticles). They are equal at
   spacelike separation by the Lorentz argument above.
5. For `t > 0`, close below and pick up `−2πi` times the residue at
   `k₀ = E_p − iε`, which gives `e^{−iE_p t}/(2E_p)`. For `t < 0`, close above
   and pick up the pole at `−E_p`. The jump of `∂_t D_F` at `t = 0` is
   `−i∫d³p e^{ip·x}/(2π)³ = −iδ³(x)`, which produces the `−iδ⁴`.

```text
  --- exercise answers
  1. D(0.01)/(massless 1/(4 pi^2 r^2)) = 0.999739
  [PASS] 1. mr K1(mr) at mr = 0.01 = 1 + (x^2/2)(ln(x/2) + gamma - 1/2), x = 0.01: got 0.9997389412, expected 0.9997389449 (tol 1e-08)
  2. D(10) / leading asymptotic form = 1.036418  (Hankel series to 1/x^5: 1.036419)
  [PASS] 2. ratio vs the asymptotic series 1 + 3/(8x) - 15/(128x^2) + ..., x = 10: got 1.036418493, expected 1.03641902 (tol 1e-06)
  3. grid oscillator: <0|x(2) x(0)|0> = -0.20802 -0.45465i;  e^(-2i)/2 = -0.20807 -0.45465i
  [PASS] 3. grid <0|x(t)x(0)|0> = e^{-i t}/2 at t = 2 to 1e-4
```
</details>

### Test sketch

```python
from scipy import special
for r in (0.5, 1.0, 2.0):
    assert abs(qft.wightman_equal_time_numeric(r, 1.0) - special.k1(r) / (4 * np.pi**2 * r)) < 1e-10
c = qft.pauli_jordan_numeric(1.0, 2.0, 1.0, eps=0.1)
assert abs(c - (qft.wightman_function(1 - 0.1j, 2.0, 1.0) - qft.wightman_function(-1 - 0.1j, 2.0, 1.0))) < 1e-11
assert qft.pauli_jordan(1.0, 2.0, 1.0) == 0
for kind in ("feynman", "retarded", "advanced"):
    assert abs(qft.mode_propagator_numeric(2.0, 1.0, 0.1, kind) - qft.mode_propagator(2.0, 1.0, 0.1, kind)) < 1e-9
```

---

## Chapter 5 — Interacting Fields, Wick's Theorem and Feynman Diagrams

### Theory

**The interaction picture.** Split the Hamiltonian of a real scalar with a
quartic self-interaction into `H = H₀ + H_int`, with
`H_int = ∫d³x (λ/4!) φ⁴`. In the interaction picture the field evolves with
`H₀` alone, `φ_I(t, x) = e^{iH₀t} φ(0, x) e^{−iH₀t}`, so `φ_I` is exactly the
free field of [Chapter 3](#chapter-3--canonical-quantization-of-the-free-scalar-field),
expandable in `a_p`, `a_p†`. The rest of the evolution is carried by
`U(t, t₀)`, which solves `i∂_t U = H_I(t) U` and is the time-ordered
exponential (the Dyson series)

    U(t, t₀) = T exp(−i ∫_{t₀}^{t} dt′ H_I(t′)) = Σ_n (−i)ⁿ/n! ∫dt₁…dt_n T{H_I(t₁)…H_I(t_n)}.

The `1/n!` compensates for the `n!` orderings that `T` puts back in order; it
is the field-theory version of the time-dependent perturbation theory of
[advanced-quantum-mechanics Chapter 4](../advanced-quantum-mechanics/THEORY.md#chapter-4--time-dependent-perturbation-theory-and-fermis-golden-rule).
Letting `t → ±∞(1 − iε)` projects the free vacuum `|0⟩` onto the
interacting vacuum `|Ω⟩` (Gell-Mann and Low 1951), and the correlation functions
become

    ⟨Ω|T φ(x₁)…φ(x_k)|Ω⟩ = ⟨0|T φ_I(x₁)…φ_I(x_k) e^{−i∫d⁴z H_I}|0⟩ / ⟨0|T e^{−i∫d⁴z H_I}|0⟩.

**Wick's theorem.** Every term is now a vacuum expectation value of a
time-ordered product of free fields. Splitting `φ = φ⁺ + φ⁻` into
annihilation and creation parts and moving every `φ⁺` to the right costs one
c-number commutator per exchange, which gives (Wick 1950)

    T{φ₁φ₂…φ_k} = N{φ₁φ₂…φ_k + all ways of contracting pairs},

where a contraction of `φ(x)` with `φ(y)` is the Feynman propagator
`D_F(x − y)` of [Chapter 4](#chapter-4--causality-propagators-and-the-feynman-iε).
Normal-ordered terms vanish in `|0⟩`, so only full contractions survive: the
vacuum expectation of `2j` fields is a sum over the `(2j − 1)!!` perfect
matchings, each a product of `j` propagators.

**Feynman rules for φ⁴.** Draw each full contraction as a graph: a line per
propagator, a four-line vertex per `H_I`. In momentum space, a line is
`i/(p² − m² + iε)`, a vertex is `−iλ` with four-momentum conserved at it,
and each loop momentum is integrated with `∫d⁴ℓ/(2π)⁴`. The `1/n!` of the
exponential and the `1/4!` per vertex cancel against the `n!·(4!)ⁿ` ways of
relabelling vertices and their legs, except where a relabelling maps a
contraction onto itself. What is left is `1/S`, with the symmetry factor

    S = (4!)ⁿ n! / (number of Wick contractions that give the diagram).

The figure-eight vacuum bubble has `S = 8` (flip each loop, swap the loops),
the one-loop tadpole correction to the propagator has `S = 2`, and the
two-loop "sunset" has `S = 3! = 6`, from permuting its three identical lines.

**Connected diagrams.** Diagrams with a piece attached to no external point
(vacuum bubbles) factor out, exponentiate, and cancel against the
denominator. Correlators are sums of bubble-free diagrams, and the vacuum
energy density comes from `ln Z`, the sum of connected vacuum bubbles.
[quantum-field-dynamics Chapter 3](../quantum-field-dynamics/THEORY.md#chapter-3--perturbation-theory-from-the-generating-functional)
derives all of this again from a generating functional.

**Zero-dimensional field theory.** Spacetime shrunk to one point leaves the
integral

    Z(λ) = ∫dx e^{−x²/2 − λx⁴/4!} / √(2π).

The "propagator" is `⟨x²⟩₀ = 1`, and Wick's theorem is the Gaussian moment
`⟨x^{2j}⟩₀ = (2j − 1)!!`. Expanding the exponential gives

    Z = Σ c_n λⁿ,   c_n = (−1)ⁿ (4n − 1)!! / (4!ⁿ n!) = (−1)ⁿ Σ_{n-vertex vacuum diagrams} 1/S,

because every diagram's propagators and integrals equal 1. The coefficients
count diagrams, weighted by their symmetry factors. A closed form exists:
`Z = ½√(12/λ) e^{3/(4λ)} K_{1/4}(3/(4λ))/√(2π)`.

**Where the naive approach fails: the series is asymptotic.** By Stirling,
`|c_n| ≈ (2/3)ⁿ n!/(√2 π n)`, so `|c_{n+1}/c_n| ≈ 2n/3` and the series
has zero radius of convergence. Dyson (1952) gave the physical reason: at
`λ < 0` the integral diverges, so `Z` cannot be analytic at `λ = 0`. (In QED
the same holds with `e² → −e²`, where like charges attract and the vacuum
is unstable.) The terms `|c_n|λⁿ` shrink until `n* ≈ 3/(2λ)` and then grow.
Stopping at the smallest term leaves an error of order
`e^{−3/(2λ)}/√(πn*)`, a non-perturbative quantity that no finite order can
see. Bender and Wu (1969) found the same factorial growth for the anharmonic
oscillator. Perturbation theory in QFT is an asymptotic expansion, useful
only while `n*` is large.

### Worked example

`phi4_zero_dim_coefficient` gives the exact `c_n`. They are checked against
the Gaussian moments `⟨x^{4n}⟩₀`, computed by quadrature:

```text
zero-dimensional phi^4: Z(lam) = int dx exp(-x^2/2 - lam x^4/4!)/sqrt(2 pi) = sum c_n lam^n
  c_0..c_3 = 1, -1/8, 35/384, -385/3072
  [PASS] c_1 = (-1)^n <x^4>/(4!^n n!) with the moment by quadrature: got -0.125, expected -0.125 (tol 1e-10)
  [PASS] c_2 = (-1)^n <x^8>/(4!^n n!) with the moment by quadrature: got 0.09114583333, expected 0.09114583333 (tol 1e-10)
  [PASS] c_3 = (-1)^n <x^12>/(4!^n n!) with the moment by quadrature: got -0.1253255208, expected -0.1253255208 (tol 1e-10)
```

`phi4_wick_diagrams(n, E)` enumerates every Wick contraction of
`⟨φ(x₁)…φ(x_E)(φ⁴)ⁿ⟩` and groups contractions that are the same graph (up to
relabelling the vertices). Each group's size divided by `4!ⁿ n!` is its
`1/S`. The edges are printed with `e` for external points and `v` for
vertices; `v0-v0` is a self-loop.

```text
Feynman diagrams of <phi(x1)..phi(xE) (phi^4)^n> by enumerating all Wick contractions:
  n = 1, E = 0: 3 contractions -> 1 diagram:
    1/S =    1/8  connected            v0-v0 v0-v0
  [PASS] n = 1, E = 0: contractions = (4n + E - 1)!! = 3
  [PASS] n = 1, E = 0: connected 1/S = ['1/8'] (hand-derived)
  [PASS] n = 1: sum of all vacuum 1/S = |c_1| = 1/8
  n = 2, E = 0: 105 contractions -> 3 diagrams:
    1/S =   1/16  connected            v0-v0 v0-v1 v0-v1 v1-v1
    1/S =   1/48  connected            v0-v1 v0-v1 v0-v1 v0-v1
    1/S =  1/128  with a vacuum bubble v0-v0 v0-v0 v1-v1 v1-v1
  [PASS] n = 2, E = 0: contractions = (4n + E - 1)!! = 105
  [PASS] n = 2, E = 0: connected 1/S = ['1/16', '1/48'] (hand-derived)
  [PASS] n = 2: sum of all vacuum 1/S = |c_2| = 35/384
  n = 1, E = 2: 15 contractions -> 2 diagrams; the connected ones:
    1/S =    1/2  connected            e0-v0 e1-v0 v0-v0
  [PASS] n = 1, E = 2: contractions = (4n + E - 1)!! = 15
  [PASS] n = 1, E = 2: connected 1/S = ['1/2'] (hand-derived)
  n = 2, E = 2: 945 contractions -> 7 diagrams; the connected ones:
    1/S =    1/4  connected            e0-v0 e1-v0 v0-v1 v0-v1 v1-v1
    1/S =    1/4  connected            e0-v0 e1-v1 v0-v0 v0-v1 v1-v1
    1/S =    1/6  connected            e0-v0 e1-v1 v0-v1 v0-v1 v0-v1
  [PASS] n = 2, E = 2: contractions = (4n + E - 1)!! = 945
  [PASS] n = 2, E = 2: connected 1/S = ['1/4', '1/4', '1/6'] (hand-derived)
  order lam^2 of ln Z: 1/12; connected vacuum diagrams: 1/12
  [PASS] ln Z sums connected diagrams: c_2 - c_1^2/2 = 1/48 + 1/16 = 1/12
```

Every hand-derived symmetry factor comes out of brute-force counting. The
vacuum diagrams at each order sum to `|c_n|`, and the disconnected
figure-eight pair (`1/128 = (1/8)²/2!`) drops out of `ln Z`, which keeps
`1/16 + 1/48 = 1/12`. Next, the series against the exact integral:

```text
Z(0.1) = 0.9883063981 (quadrature), 0.9883063981 (Bessel K_1/4)
  [PASS] Z(0.1) quadrature vs closed form: got 0.9883063981, expected 0.9883063981 (tol 1e-12)
Z(1.0) = 0.9189189059 (quadrature), 0.9189189059 (Bessel K_1/4)
  [PASS] Z(1.0) quadrature vs closed form: got 0.9189189059, expected 0.9189189059 (tol 1e-12)
partial sums at lam = 0.1: |S_N - Z|
  N =  1: 8.06e-04
  N =  2: 1.05e-04
  N =  5: 1.66e-06
  N = 10: 5.44e-08
  N = 15: 2.18e-08
  N = 20: 4.61e-08
  N = 25: 3.40e-07
  N = 30: 6.83e-06
  [PASS] error falls from N = 1 to 15, then grows past N = 25
  smallest term at n* = 15: 4.425e-08; large-order estimate e^(-3/(2 lam))/sqrt(pi n*) = 4.456e-08
  phi4_optimal_truncation returns S_(n*-1) = S_14: error 2.25e-08;  best partial sum N = 15: error 2.18e-08
  [PASS] S_(n*-1) is the partial sum before the smallest term
  [PASS] n* = 3/(2 lam) = 15
  [PASS] smallest term / large-order estimate: got 0.9930805182, expected 1 (tol 0.02)
  [PASS] optimal-truncation error is below the smallest term
at lam = 1: best partial sum N = 1, error 0.0439 = 4.8% of Z
  [PASS] at lam = 1 the best truncation is N = 1, off by 0.044 (4.8% of Z)
```

At `λ = 0.1`, the error falls for 15 orders to `2×10⁻⁸` and then climbs.
`phi4_optimal_truncation` returns the partial sum that stops just before the
smallest term, `S₁₄`, off by `2.25×10⁻⁸`; `S₁₅` is marginally better,
`2.18×10⁻⁸`, since both sides of the smallest term are good to about half of
it. The smallest term is within 0.7 % of the large-order estimate. At `λ = 1`,
where `Z = 0.919` is perfectly finite, the best the series can do is its
first-order term, off by 0.044 (4.8 %).

### Exercises

1. Show that the sunset diagram (two external points, two vertices joined
   by three lines) arises from `2·4·4·3! = 192` of the `9!! = 945`
   contractions, so `S = 4!²·2!/192 = 6`.
2. Compute `c₃` and `W₃`, the `λ³` coefficient of `ln Z`. Show that
   `−W₃` is the sum of the four connected three-vertex vacuum diagrams.
3. Use the large-order estimate to predict `|c₁₀|`, and compare it with the
   exact value.
4. How many Wick contractions contribute to the four-point function at order
   `λ²`?

<details><summary>Answers</summary>

1. Order the vertices (2 ways). `x₁` picks one of the four legs of its
   vertex, `x₂` one of the four of the other vertex, and the remaining
   three legs on each side pair up in `3!` ways: `2·4·4·6 = 192`, and
   `S = 4!²·2!/192 = 1152/192 = 6`.
2. `c₃ = −385/3072`, and `W₃ = c₃ − c₁c₂ + c₁³/3 = −11/96`. The four
   diagrams are the triangle with doubled edges (`1/48`), the triangle with
   a self-loop at each corner (`1/48`), a chain of a self-loop, a double
   line, a double line and a self-loop (`1/32`), and a three-line melon
   with a tadpole on its fourth line (`1/24`). Together they give
   `11/96`.
3. `(2/3)¹⁰·10!/(√2·π·10) = 1416`, against the exact `|c₁₀| = 1390`. The
   2 % gap is the `1/n` correction to Stirling: the exact ratio is
   `1 − 3/(16n) = 0.981` at `n = 10`.
4. `(4·2 + 4 − 1)!! = 11!! = 10395`.
</details>

### Test sketch

```python
from fractions import Fraction as F
assert qft.phi4_zero_dim_coefficient(2) == F(35, 384)
conn = sorted(d["weight"] for d in qft.phi4_wick_diagrams(2, 2) if d["connected"])
assert conn == [F(1, 6), F(1, 4), F(1, 4)]
assert abs(qft.phi4_zero_dim_partition(0.1) - qft.phi4_zero_dim_partition_bessel(0.1)) < 1e-12
n_star, smallest, _ = qft.phi4_optimal_truncation(0.1)
assert n_star == 15 and abs(smallest / (np.exp(-15) / np.sqrt(15 * np.pi)) - 1) < 0.02
```

---

## Chapter 6 — Scattering: The S-Matrix, LSZ and Cross Sections

### Theory

**Asymptotic states and the S-matrix.** A scattering experiment prepares
wave packets that are far apart at `t → −∞` and detects wave packets that
are far apart at `t → +∞`. Far apart, the particles do not interact, so the
in and out states are labelled by free-particle momenta. The S-matrix is the
overlap `⟨p₁p₂…|S|k_A k_B⟩` between an out state and an in state; in the
interaction picture `S = U(+∞, −∞)`. Removing the no-scattering part and
the overall momentum δ-function defines the invariant amplitude `M`:

    S = 1 + iT,   ⟨p₁…p_n|iT|k_A k_B⟩ = (2π)⁴ δ⁴(k_A + k_B − Σp_f) · iM.

**LSZ reduction.** The interacting field does not create exact
one-particle states, so `M` must be extracted from the correlators of
[Chapter 5](#chapter-5--interacting-fields-wicks-theorem-and-feynman-diagrams)
with some care. Lehmann, Symanzik and Zimmermann (1955) showed that the
Fourier-transformed correlator has a pole in each external momentum at the
physical mass, and that the S-matrix element is the coefficient of the
product of poles:

    ∏_f ∫d⁴x_f e^{ip_f·x_f} ∏_i ∫d⁴y_i e^{−ik_i·y_i} ⟨Ω|T φ(x₁)…φ(y₁)…|Ω⟩
        ~ ∏_{all legs} i√Z/(p² − m² + iε) · ⟨p₁…|S|k_A k_B⟩   as every p² → m².

So `iM` is the sum of amputated, connected diagrams: strip the external
propagators and multiply by `√Z` per leg (`Z = 1` at tree level). Here `m`
is the pole mass, not the parameter in the Lagrangian. Vacuum bubbles and
corrections on external legs never contribute to `M`.

**Rates.** For `A + B → f`, with flux factor `|v_A − v_B|` and Lorentz-invariant
phase space `dΠ_n`,

    dσ = |M|² dΠ_n / (2E_A 2E_B |v_A − v_B|),   dΠ_n = ∏_f d³p_f/((2π)³ 2E_f) · (2π)⁴ δ⁴(P − Σp_f),

and a particle of mass `M` decays at the rate `dΓ = |M|² dΠ_n/(2M)`.
Everything except the flux factor is Lorentz invariant, and the flux factor
is invariant under boosts along the beam.

**Two-body phase space.** In the centre-of-mass (CM) frame, `δ³` fixes
`p₂ = −p₁`, and the energy δ-function gives the Jacobian
`d(E₁ + E₂)/d|p| = |p|√s/(E₁E₂)`. This leaves

    ∫dΠ₂ = ∫dΩ |p*|/(16π²√s) = |p*|/(4π√s),   |p*| = √λ(s, m₁², m₂²)/(2√s),

with the Källén function `λ(a, b, c) = a² + b² + c² − 2ab − 2bc − 2ca`.
For `2 → 2` in the CM frame, the flux factor is `4|p_i|√s`, so

    dσ/dΩ|_CM = |M|² |p_f| / (64π² s |p_i|),   Γ(M → 1 + 2) = |p*| |M|² / (8π M²).

**Mandelstam variables.** `s = (p₁ + p₂)²`, `t = (p₁ − p₃)²` and
`u = (p₁ − p₄)²` are invariant. Expanding the squares and using
`p₄ = p₁ + p₂ − p₃` gives `s + t + u = m₁² + m₂² + m₃² + m₄²`. So there are
only two independent invariants, `s` and the scattering angle through `t`.

**φ⁴ at tree level.** The single vertex gives `iM = −iλ` with no angular
dependence. With equal masses, `|p_f| = |p_i|`, and

    dσ/dΩ|_CM = λ²/(64π² s),   σ = ½ ∫dΩ dσ/dΩ = λ²/(32π s),

independent of the mass. To quote a cross section in laboratory units,
multiply by `(ħc)² = 0.3894 mb·GeV²`.

**Where intuition fails: identical particles.** In `φφ → φφ`, the out states
`|p₃p₄⟩` and `|p₄p₃⟩` are the same state. Integrating `p₃` over all
directions therefore counts every final state twice, and the total cross
section carries a factor `1/2` (in general `1/n!` for `n` identical
particles in the final state). The differential cross section has no such
factor. A detector at angle `θ` registers a particle whichever label it
carries, and `dσ/dΩ` integrates to twice `σ`, the rate of particles rather
than of events. Forgetting the `1/2` doubles every rate computed from `σ`.

### Worked example

`two_body_phase_space_mc` integrates the six-dimensional phase space
directly. `δ³` sets `p₂ = P − p₁`, the energy δ becomes a box of half-width
1 % of `√s`, and `p₁` is sampled uniformly (`seed=5`, `2×10⁶` points) in a
box around the shell. The run below uses unequal masses (1 and 3 GeV), once
in the CM frame and once with the pair boosted to rapidity 1, where the
shell is an off-centre ellipsoid:

```text
1 GeV^-2 = 0.3894 mb  (hbar c = 197.327 MeV fm)
  [PASS] 1 GeV^-2 = (hbar c)^2 = 0.3894 mb: got 0.3893793722, expected 0.389379 (tol 2e-06)
two-body phase space, sqrt(s) = 10.0 GeV, m1 = 1.0, m2 = 3.0:
  |p*| = 4.489989 GeV, int dPi_2 = |p*|/(4 pi sqrt s) = 0.035730
  [PASS] |p*| from the Kallen function vs bisection on E1 + E2 = sqrt(s): got 4.489988864, expected 4.489988864 (tol 1e-12)
  Monte Carlo, pair rapidity 0.0: 0.03565 +- 0.00014  (-0.6 sigma)
  [PASS] Monte Carlo at rapidity 0.0 within 3 sigma of |p*|/(4 pi sqrt s)
  Monte Carlo, pair rapidity 1.0: 0.03567 +- 0.00013  (-0.5 sigma)
  [PASS] Monte Carlo at rapidity 1.0 within 3 sigma of |p*|/(4 pi sqrt s)
```

Both frames agree with `|p*|/(4π√s)` within the statistical error of 0.4 %,
which is the Lorentz invariance of `dΠ₂` at work. The Mandelstam check uses
masses 0.5, 1.5 → 1.0, 2.0 GeV at `√s = 7` GeV and `θ = 0.8`, then boosts
the whole event along `y` with rapidity 0.6 (the test sketch below does the
same with an equal-mass event, 1, 1 → 2, 2 GeV, built by `qed_cm_kinematics`):

```text
Mandelstam (boosted frame): s = 49.000000, t = -6.333463, u = -35.166537, s + t + u = 7.500000 GeV^2
  [PASS] s = (sqrt s)^2 after a boost: got 49, expected 49 (tol 1e-12)
  [PASS] s + t + u = sum of m^2 = 7.5: got 7.5, expected 7.5 (tol 1e-12)
```

Finally, `cross_section_2to2` evaluates the general formula: the flux, then a
numerical integral of `|M|²` over the CM sphere, times the phase-space
measure. The result matches `λ²/(32πs)` for massless and massive scalars:

```text
phi^4, lambda = 1.0, sqrt(s) = 10.0 GeV: dsigma/dOmega = 1.58314e-05 GeV^-2 (lambda^2/(64 pi^2 s) = 1.58314e-05)
  [PASS] dsigma/dOmega = lambda^2/(64 pi^2 s) (m = 0.5 GeV): got 1.583143494e-05, expected 1.583143494e-05 (tol 1e-15)
  m = 0.0: sigma (flux x numeric angular integral x 1/2) = 9.94718e-05 GeV^-2 = 38.73 nb
  [PASS] m = 0.0: sigma = lambda^2/(32 pi s) = 9.947e-5 GeV^-2: got 9.947183943e-05, expected 9.947183943e-05 (tol 1e-14)
  m = 0.5: sigma (flux x numeric angular integral x 1/2) = 9.94718e-05 GeV^-2 = 38.73 nb
  [PASS] m = 0.5: sigma = lambda^2/(32 pi s) = 9.947e-5 GeV^-2: got 9.947183943e-05, expected 9.947183943e-05 (tol 1e-14)
  without the identical-particle 1/2: 77.46 nb (twice too large)
  [PASS] sigma without the 1/2 = lambda^2/(16 pi s): got 0.0001989436789, expected 0.0001989436789 (tol 1e-14)
```

`38.73 nb` at `√s = 10 GeV` for `λ = 1`. The cross section falls as `1/s`,
as dimensional analysis requires for a dimensionless coupling.

### Exercises

1. Prove `s + t + u = Σm_i²`.
2. Show that `∫dΠ₂ = 1/(8π)` for two massless particles, at any `√s`.
3. A scalar `Φ` of mass `M = 1 GeV` decays to two massless identical scalars
   through `ℒ ⊃ −(μ/2)Φχ²` with `μ = 0.1 GeV`. Find `Γ` and the lifetime.
4. At what `√s` is the `λ = 1` φ⁴ cross section 1 nb?

<details><summary>Answers</summary>

1. `s + t + u = 3m₁² + m₂² + m₃² + m₄² + 2p₁·(p₂ − p₃ − p₄)`. Replace
   `p₃ + p₄` with `p₁ + p₂`: the bracket becomes `−2m₁²`.
2. `|p*| = √s/2`, so `∫dΠ₂ = (√s/2)/(4π√s) = 1/(8π) = 0.0398`.
3. `|M|² = μ²` (the `1/2` in the coupling cancels the two ways of
   contracting `χ²`). With `|p*| = M/2` and the identical-particle `1/2`,
   `Γ = μ²/(32πM) = 9.947×10⁻⁵ GeV`, and `τ = ħ/Γ = 6.62×10⁻²¹ s`.
4. `s = 0.3894×10⁶ nb·GeV² / (32π·1 nb) = 3873 GeV²`, so `√s = 62.2 GeV`.
</details>

### Test sketch

```python
assert abs(qft.two_body_phase_space(10.0, 1.0, 3.0) - qft.cm_momentum(10.0, 1.0, 3.0) / (40 * np.pi)) < 1e-15
mc, err = qft.two_body_phase_space_mc(10.0, 1.0, 3.0, rapidity=1.0, seed=5)
assert abs(mc - qft.two_body_phase_space(10.0, 1.0, 3.0)) < 3 * err
p = [qft.boost_matrix(1.0, (0, 1, 0)) @ q for q in qft.qed_cm_kinematics(7.0, 1.0, 2.0, 0.8)]
s, t, u = qft.mandelstam_invariants(*p)
assert abs(s - 49) < 1e-12 and abs(s + t + u - (2 * 1.0**2 + 2 * 2.0**2)) < 1e-12
sig = qft.cross_section_2to2(lambda c: 1.0, 10.0, 0.5, 0.5, identical_final=True)
assert abs(sig - 1 / (32 * np.pi * 100)) < 1e-14
```

---

## Chapter 7 — The Dirac Field

### Theory

**The spinor representation.** Any four matrices obeying the Clifford
algebra `{γ^μ, γ^ν} = 2g^{μν}` (checked numerically in
[advanced-quantum-mechanics Chapter 12](../advanced-quantum-mechanics/THEORY.md#chapter-12--relativistic-quantum-mechanics-kleingordon-and-dirac))
give a representation of the Lorentz algebra:

    S^{μν} = (i/4)[γ^μ, γ^ν],   S(Λ) = exp(−(i/2) ω_{μν} S^{μν}),   S(Λ)⁻¹ γ^μ S(Λ) = Λ^μ_ν γ^ν.

The last identity makes `γ^μ` behave as a four-vector, so the Dirac equation
is covariant. The boost generators `S^{0i} = (i/2)γ⁰γ^i` are
anti-Hermitian. `S(Λ)` is therefore not unitary, as no faithful
finite-dimensional representation of the non-compact Lorentz group can be
(only the trivial one is). The invariant
bilinear uses `ψ̄ = ψ†γ⁰`, because `S†γ⁰S = γ⁰`. A rotation by `2π` gives
`S = −1`: spinors are double-valued.

**The Dirac Lagrangian.**

    ℒ = ψ̄ (iγ^μ∂_μ − m) ψ.

Varying `ψ̄` gives the Dirac equation `(iγ^μ∂_μ − m)ψ = 0`. The momentum
conjugate to `ψ` is `π = iψ†`, and `H = ∫d³x ψ†(−iα·∇ + βm)ψ`.

**Plane waves and spin sums.** Positive- and negative-frequency solutions are
`u(p)e^{−ip·x}` and `v(p)e^{+ip·x}`, with `(p̸ − m)u = 0` and
`(p̸ + m)v = 0`, where `p̸ = γ^μp_μ`. In the Dirac representation,

    u(p, s) = ( √(E + m) χ_s ,  (σ·p) χ_s/√(E + m) ),   v(p, s) = iγ² u(p, s)*,

normalized to `ūu = 2m` and `v̄v = −2m`. Every QED trace calculation goes
through the completeness relations

    Σ_s u(p, s) ū(p, s) = p̸ + m,   Σ_s v(p, s) v̄(p, s) = p̸ − m.

**Trace theorems.** From the Clifford algebra and cyclicity: `Tr 1 = 4`; the
trace of an odd number of `γ`s vanishes (insert `(γ⁵)² = 1` and
anticommute); and

    Tr γ^μγ^ν = 4g^{μν},
    Tr γ^μγ^νγ^ργ^σ = 4(g^{μν}g^{ρσ} − g^{μρ}g^{νσ} + g^{μσ}g^{νρ}),
    Tr γ^μγ^νγ^ργ^σγ⁵ = −4i ε^{μνρσ}   (γ⁵ = iγ⁰γ¹γ²γ³, ε^{0123} = +1).

Books differ on the sign of `ε^{0123}`, so this last sign must be checked
against each book's conventions; here it is checked numerically.

**Charge conjugation and γ⁵.** `C = iγ²γ⁰` satisfies
`Cγ^{μT}C⁻¹ = −γ^μ`, so `ψ^c = iγ²ψ*` obeys the Dirac equation with the
opposite charge. `γ⁵` anticommutes with every `γ^μ`, and
`P_{L,R} = (1 ∓ γ⁵)/2` project onto chiralities, the building blocks of the
weak interaction.

**Quantization.** Expanding the field in modes,

    ψ(x) = ∫d³p/((2π)³√(2E_p)) Σ_s ( a_p^s u(p, s) e^{−ip·x} + b_p^{s†} v(p, s) e^{ip·x} ),

the Hamiltonian becomes `H = ∫d³p/(2π)³ Σ_s E_p (a_p^{s†}a_p^s − b_p^s b_p^{s†})`.

**Where the naive approach fails: commutators.** Impose
`[b, b†] = (2π)³δ³` as for the scalar field, and
`−bb† = −b†b − (2π)³δ³(0)`. Then `H` contains `−E_p b†b`, and the
state `(b†)ⁿ|0⟩` has energy `−nE_p`, with no lower bound. Imposing
anticommutators `{b_p, b_q†} = (2π)³δ³(p − q)` turns the sign around,
`−bb† = +b†b − (2π)³δ³(0)`, and gives
`H = ∫E_p(a†a + b†b)` plus a constant, which is bounded below.
Anticommutation also builds in the Pauli principle, `(b†)² = 0`.
Equivalently, in Dirac's picture the vacuum is the filled sea of
negative-energy states. Pauli (1940) proved the general statement for free fields: in a
Lorentz-invariant theory with positive energy and causal observables,
half-integer spin fields anticommute and integer spin fields commute.
The fermionic path integral, with Grassmann variables, is in
[quantum-field-dynamics Chapter 1](../quantum-field-dynamics/THEORY.md#chapter-1--path-integrals-for-fields).

### Worked example

`dirac_gamma_matrices`, `dirac_gamma5` and `feynman_slash` build the algebra.
The traces are checked for every index combination, the `ε` sign against an
inversion count:

```text
dirac representation: max |{g^mu, g^nu} - 2 g^mu nu| = < 1e-13, max |{g5, g^mu}| = < 1e-13, g5^2 = 1: True
  [PASS] dirac: Clifford algebra, {g5, g^mu} = 0, g5^2 = 1
 weyl representation: max |{g^mu, g^nu} - 2 g^mu nu| = < 1e-13, max |{g5, g^mu}| = < 1e-13, g5^2 = 1: True
  [PASS] weyl: Clifford algebra, {g5, g^mu} = 0, g5^2 = 1
trace theorems (max deviation over all index combinations):
  Tr g^mu g^nu = 4 g^mu nu (16): < 1e-13;  Tr of 4 gammas (256): < 1e-13
  Tr of 1 or 3 gammas = 0 (68): < 1e-13;  Tr g^mu g^nu g^rho g^sigma g5 = -4i eps^mu nu rho sigma (256): < 1e-13
  [PASS] trace theorems hold for all 16 + 256 + 68 + 256 index combinations
```

The explicit spinors `dirac_spinor_u`/`dirac_spinor_v` reproduce the
completeness relations at a generic momentum, and `v = iγ²u*`:

```text
spinors at p = (0.3, -0.7, 1.1) GeV, m = 0.8 GeV: ubar u = 1.600000, 1.600000
  max |sum u ubar - (pslash + m)| = < 1e-13,  max |sum v vbar - (pslash - m)| = < 1e-13
  [PASS] ubar u = 2m for both spins
  [PASS] spin sums equal pslash +- m
charge conjugation C = i g^2 g^0: max |C g^mu^T C^-1 + g^mu| = < 1e-13; max |i g^2 u* - v| = < 1e-13
  [PASS] C g^mu^T C^-1 = -g^mu and v(p, s) = i g^2 u(p, s)*
```

`spinor_transformation(ω)` exponentiates `S^{μν}`. It is compared with the
closed-form boost matrix `Λ` (`cosh η`, `sinh η`):

```text
boost eta = 0.7 along x: max |S^-1 g^mu S - Lambda^mu_nu g^nu| = < 1e-13; max |S u(rest) - u(Lambda p)| = < 1e-13
  S is not unitary (max |S^dag S - 1| = 0.7586) but S^dag g^0 S = g^0 (dev < 1e-13)
  [PASS] S(Lambda)^-1 g^mu S(Lambda) = Lambda^mu_nu g^nu with Lambda = cosh/sinh closed form
  [PASS] boosting the rest spinor gives u(Lambda p)
  [PASS] S^dag S = S^2 = cosh(eta) + alpha_x sinh(eta): max |S^dag S - 1| = sinh(eta): got 0.7585837018, expected 0.7585837018 (tol 1e-12)
  [PASS] S^dag g^0 S = g^0, so psibar psi is invariant
rotation by 2 pi about z: S = -1.000000 x 1, Lambda = +1.000000 x 1
  [PASS] 2 pi rotation: S = -1 while Lambda = +1
```

Boosting the rest spinor gives `u(Λp)`, so the explicit `u(p)` is the
boosted rest spinor. The largest entry of `S†S − 1` is exactly `sinh η` (here
`S†S = S² = cosh η + α_x sinh η`), and the `2π` rotation flips the sign
of every spinor while leaving vectors unchanged.

The failure of commutators shows up in a finite system. Take a
`1 + 1`-dimensional Dirac field with `h(k) = kσ_x + mσ_z`, three momenta
`k = 2πn/L` and two components each: six modes. With fermions
(Jordan–Wigner operators `c_j`), the Fock space has `2⁶ = 64` states, and
`lattice_dirac_fock_hamiltonian` builds the second-quantized `H` there:

```text
1+1 D Dirac field, L = 10.0, m = 0.5, k = 2 pi n/L (n = -1, 0, 1): 6 modes, Fock dimension 64
  single-particle energies: -0.802985, -0.802985, -0.500000, +0.500000, +0.802985, +0.802985;  max |{c_i, c_j^dag} - delta_ij| = < 1e-13
  N  fermions: min E (Fock)  sum of N lowest   bosons: -N E_max
  0          +0.0000000        +0.0000000         +0.0000000
  1          -0.8029845        -0.8029845         -0.8029845
  2          -1.6059691        -1.6059691         -1.6059691
  3          -2.1059691        -2.1059691         -2.4089536
  4          -1.6059691        -1.6059691         -3.2119382
  5          -0.8029845        -0.8029845         -4.0149227
  6          +0.0000000        +0.0000000         -4.8179073
  ground state: N = 3, E_0 = -2.1059691 = -sum_k E_k = -2.1059691; lowest excitation 0.500000 = m
  [PASS] fermionic Fock minimum in each N sector = sum of the N lowest single-particle energies
  [PASS] {c_i, c_j^dag} = delta_ij for the Jordan-Wigner operators
  [PASS] filled Dirac sea: E_0 = -sum_k sqrt(k^2 + m^2): got -2.105969086, expected -2.105969086 (tol 1e-12)
  [PASS] gap above the sea = m (one particle or one hole): got 0.5, expected 0.5 (tol 1e-12)
```

Exact diagonalization confirms the anticommutator picture. The ground state
is the filled sea (`N = 3` of 6 modes), at `E₀ = −Σ_k E_k`, and the lowest
excitation (one particle or one hole) costs `m`. Bosons in the same modes
could all pile into the lowest level, `E = −0.803N`, without limit.

### Exercises

1. Evaluate `Σ_s u ū` at rest and interpret it.
2. Show `Tr[(p̸ + m)(q̸ + m)] = 4(p·q + m²)`. Evaluate it for
   `p = (E, 0.3, −0.7, 1.1)` GeV with `m = 0.8` GeV, and
   `q = (2, 0.4, 0.1, −1.3)`.
3. Show that `1, γ^μ, σ^{μν} = (i/2)[γ^μ, γ^ν], γ^μγ⁵, γ⁵` (16 matrices) are
   linearly independent, so they span all 4×4 matrices.
4. In the six-mode model, what does the cheapest charge-neutral excitation
   cost?

<details><summary>Answers</summary>

1. `diag(2m, 2m, 0, 0) = m(1 + γ⁰)`: `2m` times the projector onto the
   upper (positive-energy, rest-frame) components.
2. The terms linear in `m` have an odd number of `γ`s and vanish, so the
   trace is `Tr p̸q̸ + 4m² = 4(p·q + m²) = 20.5508`.
3. They are orthogonal under `Tr(A†B)`, up to normalization. Numerically,
   the 16 flattened matrices have rank 16.
4. A particle–hole pair at `k = 0`, at a cost of `2m = 1.0`: remove the
   `−0.5` level and fill the `+0.5` level.
</details>

### Test sketch

```python
g = qft.dirac_gamma_matrices(); G = np.diag([1, -1, -1, -1])
assert all(np.allclose(g[m] @ g[n] + g[n] @ g[m], 2 * G[m, n] * np.eye(4)) for m in range(4) for n in range(4))
p3, m = np.array([0.3, -0.7, 1.1]), 0.8; p = np.r_[np.sqrt(m**2 + p3 @ p3), p3]
assert np.allclose(qft.dirac_spin_sum(p3, m, "u"), qft.feynman_slash(p) + m * np.eye(4))
w = np.zeros((4, 4)); w[1, 2], w[2, 1] = 2 * np.pi, -2 * np.pi
assert np.allclose(qft.spinor_transformation(w), -np.eye(4))
H, N, eps = qft.lattice_dirac_fock_hamiltonian(2 * np.pi * np.array([-1, 0, 1]) / 10, 0.5)
assert abs(np.linalg.eigvalsh(H)[0] - eps[eps < 0].sum()) < 1e-12
```

---

## Chapter 8 — The Electromagnetic Field and Photons

### Theory

**Maxwell from a field strength.** In Heaviside–Lorentz natural units
(`α = e²/4π`), with `F_{μν} = ∂_μA_ν − ∂_νA_μ`,

    ℒ = −¼ F_{μν}F^{μν} − J^μ A_μ   ⇒   ∂_μ F^{μν} = J^ν,

and the homogeneous equations `∂_{[λ}F_{μν]} = 0` hold identically.
`ℒ` is invariant under `A_μ → A_μ + ∂_μλ` if the current is conserved,
`∂_μJ^μ = 0`. Of the four components of `A_μ`, `A₀` has no conjugate momentum
(`π⁰ = ∂ℒ/∂(∂₀A₀) = 0`) and is fixed by Gauss's law, and one more is pure
gauge. That leaves two physical degrees of freedom.

**Coulomb-gauge quantization.** With `∇·A = 0`, `A₀` is the instantaneous
Coulomb potential of the charges, and the radiation field is

    A(x) = ∫d³k/((2π)³√(2|k|)) Σ_{λ=1,2} ( ε_λ(k) a_{k,λ} e^{−ik·x} + h.c. ),   [a_{k,λ}, a†_{q,λ′}] = (2π)³δ³(k − q) δ_{λλ′},

with two transverse polarizations, `k·ε_λ = 0`, and the polarization sum

    Σ_λ ε_λ^i ε_λ^{j*} = δ^{ij} − k^ik^j/|k|².

Every state has positive norm, but Lorentz covariance is hidden.

**Covariant quantization and where it fails.** Adding the gauge-fixing term
`−(∂·A)²/(2ξ)` with `ξ = 1` (Feynman gauge) turns the field equation into
`□A^μ = 0`: four massless fields, quantized with

    [a_{k,μ}, a†_{q,ν}] = −g_{μν} (2π)³δ³(k − q).

For `μ = ν = 0`, the sign is wrong: the one-photon state `a₀†|0⟩` has norm
`−1`, which cannot be a probability. Gupta (1950) and Bleuler (1950)
restricted the physical states to `∂^μA_μ^{(+)}|ψ⟩ = 0`. In that subspace the
timelike and longitudinal quanta appear only in zero-norm combinations, whose
polarization is proportional to `k^μ`. Such states are pure gauge and
decouple. Negative-norm states are allowed in the larger space only because
the physical subspace never reaches them. In non-Abelian theories, the same
job requires Faddeev–Popov ghosts and BRST symmetry
([quantum-field-dynamics Chapter 9](../quantum-field-dynamics/THEORY.md#chapter-9--gauge-theories-ghosts-and-brst)).

**The Ward identity.** For an amplitude `M = ε_μ*M^μ` with an external photon,
current conservation gives `k_μM^μ = 0`. With `k = (ω, 0, 0, ω)` this says
`M⁰ = M³`, so

    Σ_{λ=1,2} |ε_λ·M|² = |M¹|² + |M²|² = −g_{μν} M^μ M^{ν*}.

The covariant replacement `Σ ε^μ ε^{ν*} → −g^{μν}`, used in every QED
calculation, is valid only because of the Ward identity.

**The photon propagator.**

    ⟨0|T A_μ(x) A_ν(y)|0⟩ = ∫d⁴k/(2π)⁴ · −i(g_{μν} − (1 − ξ)k_μk_ν/k²)/(k² + iε) · e^{−ik·(x−y)}.

The `k_μk_ν` term, and with it the dependence on `ξ`, drops out of physical
amplitudes by the Ward identity.

**Minimal coupling.** Replacing `∂_μ → D_μ = ∂_μ + ieA_μ` in the Dirac
Lagrangian of [Chapter 7](#chapter-7--the-dirac-field) gives

    ℒ_QED = ψ̄(iD̸ − m)ψ − ¼F² = ψ̄(i∂̸ − m)ψ − e ψ̄γ^μψ A_μ − ¼F²,

which is invariant under `ψ → e^{iα(x)}ψ`, `A_μ → A_μ − ∂_μα/e`. The
current `J^μ = eψ̄γ^μψ` is the Noether current of the global phase symmetry
(derived for a complex scalar in
[Chapter 2](#chapter-2--classical-field-theory-and-noethers-theorem)), and the
vertex `−ieγ^μ` is the starting point of
[Chapter 9](#chapter-9--quantum-electrodynamics-at-tree-level).

**The Casimir effect.** Between ideal conducting plates a distance `a` apart,
`k_z = nπ/a`. Each `n ≥ 1` carries two polarizations, and `n = 0` carries
one. The zero-point energy per area is

    E/A = Σ′_{n≥0} ∫d²k/(2π)² ω_n,   ω_n = √(k² + (nπ/a)²),

where `Σ′` weights `n = 0` by `½`. This diverges, as the one-dimensional sum
of [Chapter 3](#chapter-3--canonical-quantization-of-the-free-scalar-field)
did. Damp it with `e^{−δω}`. The `k` integral is then
`f(n) = (1/2π)∫_{nπ/a}^∞ ω² e^{−δω} dω`, and the Euler–Maclaurin formula
gives

    Σ′ f(n) = 3a/(π²δ⁴) − π²/(720a³) + π⁴δ²/(5040a⁵) + O(δ⁴).

The first term is the free-space vacuum energy of the slab, the same with or
without plates. No plate-surface term `∝ 1/δ³` appears: the half-weighted
`n = 0` TM mode in `Σ′` supplies exactly the end term of Euler–Maclaurin, so
the TE and TM surface terms cancel (`f′(0) = 0` only removes the `B₂`
correction). The finite remainder is the Casimir energy. Restoring `ħc`,

    E/A = −π²ħc/(720a³),   P = −∂(E/A)/∂a = −π²ħc/(240a⁴),

an attraction (Casimir 1948). Lamoreaux (1997) measured it between a
sphere and a plate, where the proximity-force approximation turns the
plate formula into a sphere–plate force; Bressi et al. (2002) measured it
between parallel plates. Real metals
become transparent above their plasma frequency, which supplies a physical
cutoff. The result holds for `a` much larger than the plasma wavelength.

### Worked example

Polarizations, the Ward identity and Gupta–Bleuler norms, for
`k = (0.3, −1.2, 0.5)` and a random amplitude
`M = c₁ε₁ + c₂ε₂ + c₃k` (seeded):

```text
Coulomb gauge, k = (0.3, -1.2, 0.5): max |sum eps^i eps^j - (delta^ij - k^i k^j/k^2)| = < 1e-13, max |eps.k| = < 1e-13
  eigenvalues of the transverse projector: +0.000000, +1.000000, +1.000000 -> 2 physical polarizations
  [PASS] polarization sum = transverse projector, eps . k = 0
  [PASS] transverse projector has rank 2 (trace 2, eigenvalues 0, 1, 1)
Ward identity: |k.M| = < 1e-13 -> sum_pol |eps.M|^2 = 10.191900, -g_mu nu M^mu M^nu* = 10.191900
  with |k.M| = 4.002: 10.191900 vs 12.087557 (the -g_mu nu rule fails)
  [PASS] conserved current: -g_mu nu replaces the physical polarization sum: got 10.19189974, expected 10.19189974 (tol 1e-12)
  [PASS] non-conserved amplitude: the two sums differ
covariant quantization, one-photon norms: all 4 polarizations -1.000000, +1.000000, +1.000000, +1.000000; with k.eps = 0: +0.000000, +1.000000, +1.000000
  [PASS] full space has one negative-norm state
  [PASS] Lorenz-condition subspace: norms 0, 1, 1 (no negative norms)
```

The `−g_{μν}` rule reproduces the physical sum only when `k·M = 0`. Adding a
timelike piece breaks it. In the norm (Gram) matrix
`−g_{μν}` of `photon_gram_matrix`, the full space has the negative-norm
state. Restricted to `k·ε = 0`, it has eigenvalues `0, 1, 1`: two photons
and one null, pure-gauge direction.

`casimir_mode_sum_finite_part` sums the regulated modes (with `math.fsum`)
and subtracts the bulk term, for `a = 1`:

```text
Casimir energy per area between plates, a = 1: exact -pi^2/720 = -0.01370778
  delta    finite part   minus exact   predicted pi^4 delta^2/5040
  0.400  -0.01089929  2.808e-03     3.092e-03
  0.200  -0.01295342  7.544e-04     7.731e-04
  0.100  -0.01351570  1.921e-04     1.933e-04
  0.050  -0.01365954  4.824e-05     4.832e-05
  0.025  -0.01369571  1.207e-05     1.208e-05
  [PASS] delta = 0.05: error / (pi^4 delta^2/5040): got 0.9984596312, expected 1 (tol 0.01)
  [PASS] delta = 0.025: error / (pi^4 delta^2/5040): got 0.9996135554, expected 1 (tol 0.01)
  Richardson from delta = 0.05, 0.025: -0.01370777
  [PASS] Richardson-extrapolated finite part = -pi^2/720: got -0.013707765, expected -0.01370778389 (tol 1e-07)
a = 1 um: E/A = -0.4334 nJ/m^2; pressure -d(E/A)/da = -1.3001 mPa (attractive), |P| = pi^2 hbar c/(240 a^4) = 1.3001 mPa
a = 100 nm: P = 13.00 Pa
  [PASS] |P|: d(E/A)/da by central difference vs pi^2 hbar c/(240 a^4) (mPa): got 1.300125817, expected 1.300125773 (tol 1e-06)
  [PASS] P(1 um) = 1.30 mPa: got 1.300125773, expected 1.3 (tol 0.005)
  [PASS] |P(100 nm)| [Pa]: pi^2 hbar c/(240 a^4) vs d(E/A)/da by central difference: got 13.00125773, expected 13.00125817 (tol 1e-05)
```

The error matches the predicted `π⁴δ²/(5040a⁵)` to 0.2 % at `δ = 0.05`.
Richardson extrapolation recovers `−π²/720` to `2×10⁻⁸`. In SI units,
`|P| = 1.30 mPa` at 1 μm and 13.0 Pa at 100 nm.

### Exercises

1. Show that a gauge field in `d` spacetime dimensions has `d − 2`
   polarizations.
2. At what separation would the ideal-plate pressure reach one atmosphere?
   Is the ideal-plate formula still trustworthy there?
3. What force acts on plates of area 1 cm² that are 1 μm apart?
4. Show that the zero-norm state left after the Gupta–Bleuler condition
   has `ε^μ ∝ k^μ`, and that it does not contribute to physical amplitudes.

<details><summary>Answers</summary>

1. There are `d` components. `A₀` is constrained, and one combination is
   pure gauge. In Coulomb gauge, the polarization projector
   `δ^{ij} − k̂^ik̂^j` in `d − 1` space dimensions has rank `d − 2`.
2. `a = (π²ħc/(240·101325 Pa))^{1/4} = 10.64 nm`. That is far below the
   plasma wavelengths of metals (about 100 nm), so real plates are nowhere
   near ideal there, and the true pressure is much smaller.
3. `F = 1.30 mPa × 10⁻⁴ m² = 1.30×10⁻⁷ N`.
4. The null eigenvector of the restricted Gram matrix is parallel to `k^μ`
   (cosine 1 to `10⁻¹²`). Its amplitude is `k_μM^μ = 0` by the Ward
   identity.
</details>

### Test sketch

```python
k = np.array([0.3, -1.2, 0.5]); e = qft.photon_polarizations(k)
assert np.allclose(e.T @ e, qft.transverse_projector(k)) and np.allclose(e @ k, 0)
assert np.allclose(np.linalg.eigvalsh(qft.photon_gram_matrix(k, lorenz_subspace=True)), [0, 1, 1])
assert abs(qft.casimir_mode_sum_finite_part(1.0, 0.025) + np.pi**2 / 720) < 2e-5
assert abs(qft.casimir_pressure_si(1e-6) - 1.300e-3) < 5e-6
```

---

## Chapter 9 — Quantum Electrodynamics at Tree Level

### Theory

**The theory and its rules.** Quantum electrodynamics couples the Dirac
field of [Chapter 7](#chapter-7--the-dirac-field) to the photon of
[Chapter 8](#chapter-8--the-electromagnetic-field-and-photons) by minimal
coupling, `∂_μ → D_μ = ∂_μ + ieA_μ`:

    ℒ = ψ̄(iγ^μD_μ − m)ψ − ¼F_{μν}F^{μν} = ℒ_Dirac + ℒ_Maxwell − e ψ̄γ^μψ A_μ.

Here `e` is the electron's charge; at tree level only `e² = 4πα` appears.
Wick's theorem ([Chapter 5](#chapter-5--interacting-fields-wicks-theorem-and-feynman-diagrams))
applied to the interaction `−eψ̄γ^μψA_μ` gives the Feynman rules for `iM`
(Feynman gauge):

- vertex `−ieγ^μ`, with four-momentum conserved;
- fermion propagator `i(p̸ + m)/(p² − m² + iε)`; photon propagator
  `−ig_{μν}/(q² + iε)`;
- an incoming fermion `u(p)`, an outgoing one `ū(p)`; an incoming
  antifermion `v̄(p)`, an outgoing one `v(p)`; a photon `ε_μ` in, `ε*_μ` out;
- each closed fermion loop carries `−1` and a trace; diagrams that differ by
  exchanging two identical fermions carry a relative `−1`.

The spinor indices run against the arrow of fermion flow: each fermion line
is read backwards, from its arrow's head, into a chain `ū…u`, `v̄…u`,
`ū…v` or `v̄…v`.

**e⁺e⁻ → μ⁺μ⁻.** The lowest-order amplitude for
`e⁻(p₁) e⁺(p₂) → μ⁻(p₃) μ⁺(p₄)` is a single s-channel photon (the
calculation follows Peskin and Schroeder 1995, chapter 5):

    M = (e²/s) [v̄(p₂)γ^μu(p₁)] [ū(p₃)γ_μv(p₄)],    s = (p₁ + p₂)².

Unpolarized beams and unobserved spins mean averaging over the 4 initial
and summing over the 4 final spin states. With the completeness relations
`Σ u ū = p̸ + m` and `Σ v v̄ = p̸ − m` of Chapter 7, each sum over a pair of
spinors closes into a trace:

    ¼Σ|M|² = (e⁴/4s²) Tr[(p̸₂ − m_e)γ^μ(p̸₁ + m_e)γ^ν] Tr[(p̸₃ + m_μ)γ_μ(p̸₄ − m_μ)γ_ν].

Odd numbers of `γ`s trace to zero, and `Tr γ^μγ^ν = 4g^{μν}` and
`Tr γ^μγ^νγ^ργ^σ = 4(g^{μν}g^{ρσ} − g^{μρ}g^{νσ} + g^{μσ}g^{νρ})` do the rest.
With `m_e` neglected,

    ¼Σ|M|² = (8e⁴/s²)[(p₁·p₃)(p₂·p₄) + (p₁·p₄)(p₂·p₃) + m_μ²(p₁·p₂)].

In the massless limit `p₁·p₃ = p₂·p₄ = −t/2` and `p₁·p₄ = p₂·p₃ = −u/2`, so

    ¼Σ|M|² = 2e⁴(t² + u²)/s².

In the centre-of-mass frame `t = −(s/2)(1 − cos θ)` and
`u = −(s/2)(1 + cos θ)`, so `¼Σ|M|² = e⁴(1 + cos²θ)`. The two-body formula
`dσ/dΩ = |M|²/(64π²s)` of [Chapter 6](#chapter-6--scattering-the-s-matrix-lsz-and-cross-sections)
then gives

    dσ/dΩ = α²(1 + cos²θ)/(4s),        σ = 4πα²/(3s) = 86.85 nb / s[GeV²],

with `1 GeV⁻² = 0.3894 mb`. At `√s = 20 GeV` this is 0.2171 nb. With the
muon mass kept, `β = √(1 − 4m_μ²/s)` and

    dσ/dΩ = (α²/4s) β [1 + 4m_μ²/s + (1 − 4m_μ²/s)cos²θ],    σ = (4πα²/3s) β(3 − β²)/2.

**Why 1 + cos²θ.** A vector coupling preserves chirality, so at high energy
only `e⁻_L e⁺_R` and `e⁻_R e⁺_L` annihilate. Each pair has `J_z = ±1` along
the beam. The muon pair leaves along `θ` with `J = 1`, `J_{z'} = ±1`; the
rotation matrix elements `d¹_{1,1}(θ) = (1 + cos θ)/2` and
`d¹_{1,−1}(θ) = (1 − cos θ)/2` give the four helicity amplitudes, and `(1 + cos θ)² + (1 − cos θ)² = 2(1 + cos²θ)`. The
distribution is forward–backward symmetric: QED at tree level has no
asymmetry. Below the Z pole the asymmetry comes from γ–Z interference; on
the pole itself the interference vanishes and the small asymmetry left
comes from Z exchange alone.

**The R-ratio.** Above a few GeV, `e⁺e⁻ → qq̄` is the same diagram with the
muon charge replaced by the quark charge `Q_q`, and each quark comes in
`N_c = 3` colours. The quarks then hadronize with unit probability, so

    R = σ(e⁺e⁻ → hadrons)/σ(e⁺e⁻ → μ⁺μ⁻) = N_c Σ_q Q_q²,

summed over the quarks light enough to be produced: 2 for u, d, s; 10/3
with c; 11/3 with b. The strong interaction corrects this by the factor
`1 + α_s/π + …`, one of the cleanest measurements of `α_s` (its running is
[Chapter 10 of the sequel](../quantum-field-dynamics/THEORY.md#chapter-10--asymptotic-freedom-and-running-in-qcd)).

**Where it fails: forgetting colour.** Count the quarks without colour and
R comes out 2/3, 10/9, 11/9. These are a factor 3 below the measured
plateaus. The factor 3 in R was one of the first quantitative pieces of
evidence that quarks carry a hidden three-valued charge. The same `N_c`
reappears in the hadronic running of α
([Chapter 11](#chapter-11--radiative-corrections-loops-regularization-and-running-α)).

### Worked example

`qft.ee_mumu_msq_spinors` builds the Dirac-representation spinors
`u(p, s)`, `v(p, s)` of [Chapter 7](#chapter-7--the-dirac-field) with
physical electron and muon masses. It evaluates all 16 spin amplitudes
(spins quantized along `z`) as complex numbers and sums `|M|²`. `qft.ee_mumu_msq_traces`
instead multiplies the 4×4 matrices `p̸ ± m` and `γ^μ` and takes the two
traces numerically. The harness compares both with the dot-product formula
above, which keeps the `m_e` terms
`+ m_e²(p₃·p₄) + 2m_e²m_μ²`. The three agree to 12 digits, from just above
threshold (`√s = 0.22 GeV`) to 20 GeV:

```text
  e-(p1) e+(p2) -> mu-(p3) mu+(p4), spin-averaged |M|^2 / e^4 (Dirac representation)
    sqrt(s)  cos(th)   16 spinor amplitudes   numerical traces   dot-product formula
      0.22   -0.70             1.96055655         1.96055655            1.96055655
  [PASS] spinors = traces = formula at sqrt(s) = 0.22 GeV
      0.50    0.30             1.25254723         1.25254723            1.25254723
  [PASS] spinors = traces = formula at sqrt(s) = 0.5 GeV
     20.00    0.60             1.36007145         1.36007145            1.36007145
  [PASS] spinors = traces = formula at sqrt(s) = 20.0 GeV
  massless 2(t^2 + u^2)/s^2 at 20 GeV, cos 0.6: 1.359848   (1 + cos^2 = 1.36)
  [PASS] massless |M|^2/e^4 vs 1 + cos^2(theta) (masses ~ m_mu^2/s): got 1.3598482, expected 1.36 (tol 0.001)
```

At 20 GeV the exact result exceeds `1 + cos²θ` by the mass term
`r sin²θ`, `r = 4m_μ²/s`; the massless formula, fed the massive `t` and `u`,
falls short of `1 + cos²θ` by `r(1 + cos²θ)` (2.1 times the mass term at
`cos θ = 0.6`), so its gap to the exact result is `2r`. The cross section follows by integrating `dσ/dΩ` over
angles, with `ħc` taken from SI constants:

```text
  1 GeV^-2 = (hbar c)^2 = 0.389379 mb
  [PASS] GeV^-2 in mb from SI hbar c: got 0.38937937, expected 0.3893793722 (tol 1e-06)
  sigma * s = 86.8545 nb GeV^2 (4 pi alpha^2/3);  quad of 1 + cos^2: 86.8545
  [PASS] sigma * s [nb GeV^2], closed form vs angular integral: got 86.854477, expected 86.854477 (tol 1e-06)
  sigma(sqrt s = 20 GeV) = 0.2171 nb
  [PASS] sigma(20 GeV) [nb], closed form vs angular integral at 20 GeV: got 0.21713619, expected 0.21713619 (tol 1e-07)
  near threshold, sqrt(s) = 0.25 GeV: sigma/sigma(m = 0) = 0.725232
  [PASS] massive sigma: beta(3 - beta^2)/2 vs angular integral: got 0.0025883106, expected 0.0025883106 (tol 2.6e-12)
  R = N_c sum Q_q^2:
    uds    R = 2     = 2.0000   without colour: 2/3
  [PASS] R(uds) = 2
    udsc   R = 10/3  = 3.3333   without colour: 10/9
  [PASS] R(udsc) = 10/3
    udscb  R = 11/3  = 3.6667   without colour: 11/9
  [PASS] R(udscb) = 11/3
```

The often-quoted "86.8 nb" truncates 86.85. Near threshold the factor
`β(3 − β²)/2` suppresses the rate, to 0.725 of the massless value at `√s = 0.25 GeV`. The R values
are exact fractions (`r_ratio` returns a `Fraction`).

### Exercises

1. Compute `σ(e⁺e⁻ → μ⁺μ⁻)` at the Υ(4S), `√s = 10.58 GeV`.
2. Of the 16 helicity amplitudes of the massless process, show that only
   four are nonzero, and recover `1 + cos²θ` from `(1 ± cos θ)²`.
3. Between the charm and bottom thresholds, what is R including the
   leading QCD correction `1 + α_s/π`, with `α_s = 0.2`?
4. At `√s = 1.1 × 2m_μ`, what is `β`, and what fraction of the massless
   cross section survives?
5. Show that the forward–backward asymmetry
   `A_FB = (σ_F − σ_B)/(σ_F + σ_B)` vanishes in tree-level QED. What changes
   near `√s = M_Z`?

<details><summary>Answers</summary>

1. `σ = 86.85/10.58² nb = 0.776 nb`, the muon-pair rate at the B factories.
2. `e⁻_Re⁺_L → μ⁻_Rμ⁺_L` and `e⁻_Le⁺_R → μ⁻_Lμ⁺_R` give
   `|M|² = e⁴(1 + cos θ)²`, the two that flip the final helicities give
   `e⁴(1 − cos θ)²`; the other twelve vanish by chirality. Summing the four
   and averaging over the 4 initial states gives `e⁴(1 + cos²θ)`.
3. `R = (10/3)(1 + 0.2/π) = 3.546`.
4. `β = √(1 − 1/1.21) = 0.4166`; `β(3 − β²)/2 = 0.5887` of the massless value.
5. `1 + cos²θ` is even in `cos θ`, so `σ_F = σ_B` and `A_FB = 0` (to
   `10⁻¹²` numerically, from the 16 spinor amplitudes). Near the Z the Z's
   axial couplings give terms odd in `cos θ`. Below the pole they come
   from γ–Z interference; on the pole itself the interference vanishes,
   and the small asymmetry left comes from Z exchange alone.
</details>

### Test sketch

```python
from fractions import Fraction
m_e, m_mu = qft.LEPTON_MASSES_GEV["e"], qft.LEPTON_MASSES_GEV["mu"]
p1, p2, p3, p4 = qft.qed_cm_kinematics(0.5, m_e, m_mu, np.arccos(0.3))
assert abs(qft.ee_mumu_msq_spinors(p1, p2, p3, p4, m_e, m_mu)
           - qft.ee_mumu_msq_traces(p1, p2, p3, p4, m_e, m_mu)) < 1e-12
assert abs(qft.ee_mumu_sigma(1.0) * qft.GEV2_TO_NB - 86.8545) < 1e-3
assert abs(qft.ee_mumu_sigma(20.0) * qft.GEV2_TO_NB - 0.2171) < 1e-4
assert qft.r_ratio("udscb") == Fraction(11, 3)
```

---

## Chapter 10 — More QED Processes: Compton, Mott and Bhabha

### Theory

**Compton kinematics.** A photon of energy `ω` scatters off an electron at
rest through angle `θ`. Squaring the electron's final four-momentum
`p′ = p + k − k′` and using `p′² = p² = m²`, `k² = k′² = 0` gives
`p·k − p·k′ = k·k′`, that is `m(ω − ω′) = ωω′(1 − cos θ)`:

    ω′/ω = 1/(1 + k(1 − cos θ)),   k ≡ ω/m;      λ′ − λ = λ_c(1 − cos θ),   λ_c = h/(m_e c) = 2.426 pm.

The shift is independent of `ω`. Its measurement (Compton 1923) showed
that X-rays scatter as particles.

**Klein–Nishina.** Two diagrams contribute at order `e²`: the electron
absorbs the photon first (s-channel, propagator `1/(2p·k)`) or emits the
outgoing photon first (u-channel, `1/(−2p·k′)`):

    M = −e² ε′*_ν ε_μ ū(p′)[γ^ν(p̸ + k̸ + m)γ^μ/(2p·k) + γ^μ(p̸ − k̸′ + m)γ^ν/(−2p·k′)]u(p).

The Ward identity of
[Chapter 8](#chapter-8--the-electromagnetic-field-and-photons),
`k_μM^μ = 0`, lets the sum over physical polarizations be replaced by
`Σ ε_με*_ν → −g_{μν}`. The fermion sums become one trace of up to eight
`γ`s. In the rest frame, `p·k = mω` and `p·k′ = mω′`, and the result is
(Klein and Nishina 1929)

    ¼Σ|M|² = 2e⁴[ω′/ω + ω/ω′ − sin²θ],
    dσ/dΩ = (r_e²/2)(ω′/ω)²[ω′/ω + ω/ω′ − sin²θ],     r_e = α/m_e = 2.818 fm.

As `k → 0`, `ω′ → ω` and `dσ/dΩ → (r_e²/2)(1 + cos²θ)`. Integrated over
angles this is the Thomson cross section `σ_T = (8π/3)r_e² = 0.6652 b`. The
total Klein–Nishina cross section integrates in closed form:

    σ = 2πr_e² { (1+k)/k³ [2k(1+k)/(1+2k) − ln(1+2k)] + ln(1+2k)/(2k) − (1+3k)/(1+2k)² },

which falls as `σ ≈ (πr_e²/k)(ln 2k + ½)` for `k ≫ 1`.

**Where it fails: classical Thomson scattering.** Thomson's classical
electron is driven by the wave's field and re-radiates at the same
frequency. It never recoils, and its cross section is the same at all
energies. The quantum electron recoils, `ω′ < ω`, and the factor
`(ω′/ω)²` cuts the rate. At 1 MeV (`k = 1.957`) the true cross section is
already only 0.317 `σ_T`, and at `k = 1000` it is 0.0030 `σ_T`. Shielding
calculations for gamma rays that use `σ_T` overestimate the attenuation by
these factors.

**Mott scattering.** An electron scatters off a static nucleus of charge
`Ze`. The external potential `A⁰ = Ze/(4π|x|)` has Fourier transform
`Ze/|q|²`, so `M = Ze² ū(p′)γ⁰u(p)/|q|²` with `|q|² = 4p² sin²(θ/2)`.
For a static source `dσ/dΩ = |M|²/(16π²)`, with `|M|²` averaged over the
initial and summed over the final spin. The spin sum is a two-gamma trace:

    ½Σ|ū(p′)γ⁰u(p)|² = ½Tr[(p̸′ + m)γ⁰(p̸ + m)γ⁰] = 2(EE′ + p⃗·p⃗′ + m²) = 4E²(1 − β² sin²(θ/2)),

    dσ/dΩ = Z²α²E²/(4p⁴ sin⁴(θ/2)) × (1 − β² sin²(θ/2))     (Mott 1929).

The first factor is Rutherford's, with relativistic kinematics. The second
is the electron's spin. As `β → 1` it becomes `cos²(θ/2)`, which kills
backscattering. The vector coupling conserves helicity, and turning a
massless electron round at fixed helicity would need a unit of angular
momentum along the axis that a spinless static source cannot supply.

**Bhabha scattering and crossing.** For `e⁻(p₁)e⁺(p₂) → e⁻(p₃)e⁺(p₄)`
the photon can be exchanged (t-channel) or the pair can annihilate
(s-channel) (Bhabha 1936). The two Wick contractions differ by an odd permutation of
fermion operators, so Fermi statistics gives them a relative minus sign:

    M = e² { [ū₃γ^μu₁][v̄₂γ_μv₄]/t − [ū₃γ^μv₄][v̄₂γ_μu₁]/s },
    ¼Σ|M|² = 2e⁴[ (s² + u²)/t² + 2u²/(st) + (t² + u²)/s² ]     (masses neglected).

The last term is [Chapter 9](#chapter-9--quantum-electrodynamics-at-tree-level)'s
`e⁺e⁻ → μ⁺μ⁻`. The first is the same function with `s ↔ t`, which is the
squared amplitude for `e⁻μ⁻ → e⁻μ⁻`. This is **crossing symmetry**: an
amplitude with an incoming particle of momentum `p` continues analytically
into one with an outgoing antiparticle of momentum `−p`. Each fermion moved
across contributes a factor `−1` to the spin-summed `|M|²`. The middle term
is the interference, possible only because the final state is the initial
one. Since `s > 0` and `t < 0` it is negative. The `1/t²` pole makes
small-angle Bhabha scattering huge and calculable, and colliders count it
to measure their luminosity.

### Worked example

The harness checks the kinematics by solving the mass-shell condition
`p′² = m²` with a root finder, not with the formula. It checks the
Klein–Nishina numerator by summing the 16 amplitudes
`qft.compton_msq_spinors` builds from Dirac spinors and explicit
transverse polarization vectors. No `−g_{μν}` shortcut is used, so the
agreement also confirms the Ward identity. The total cross section comes
from quadrature of `dσ/dΩ`:

```text
  sigma_T = (8 pi/3) r_e^2 = 0.66525 b
  [PASS] sigma_T [b] from alpha, m_e: (8 pi/3)(alpha hbar/(m_e c))^2: got 0.66524587, expected 0.6652458705 (tol 1e-08)
  [PASS] r_e = alpha hbar/(m_e c) [fm]: got 2.81794032, expected 2.81794032 (tol 1e-08)
  662 keV photon at 90 deg: omega' = 288.3901 keV (root of p'^2 = m^2: 288.3901)
  lambda' - lambda = 2.426310 pm = lambda_c = h/(m_e c) = 2.426310 pm
  [PASS] omega' [keV]: formula vs root of mass-shell condition: got 288.39012, expected 288.39012 (tol 1e-06)
  [PASS] Compton shift at 90 deg [pm] vs h/(m_e c): got 2.4263102, expected 2.426310235 (tol 1e-06)
  gamma e -> gamma e, <|M|^2>/e^4: 16 spinor/polarization amplitudes vs Klein-Nishina
    k =   0.001  theta =  60.0:  spinors 2.50000050   2(P + 1/P - sin^2) 2.50000050
  [PASS] Compton |M|^2 from spinors = Klein-Nishina at k = 0.001
    k =   1.957  theta =  60.0:  spinors 3.46786682   2(P + 1/P - sin^2) 3.46786682
  [PASS] Compton |M|^2 from spinors = Klein-Nishina at k = 1.957
    k =  50.000  theta = 150.0:  spinors 188.12374900   2(P + 1/P - sin^2) 188.12374900
  [PASS] Compton |M|^2 from spinors = Klein-Nishina at k = 50.0
  total Compton cross section sigma/sigma_T:   quadrature   closed form   (3/8k)(ln 2k + 1/2)
    k =    0.010   0.98050702   0.98050702   -
  [PASS] KN total at k = 0.01: quadrature = closed form
    k =    0.100   0.84133815   0.84133815   -
  [PASS] KN total at k = 0.1: quadrature = closed form
    k =    1.957   0.31748457   0.31748457   0.35729
  [PASS] KN total at k = 1.957: quadrature = closed form
    k =   10.000   0.12275976   0.12275976   0.13109
  [PASS] KN total at k = 10.0: quadrature = closed form
    k = 1000.000   0.00303382   0.00303382   0.00304
  [PASS] KN total at k = 1000.0: quadrature = closed form
  [PASS] high-energy KN, k = 1000: closed form / asymptote: got 0.99867691, expected 1 (tol 0.002)
```

Even a 5 keV photon (`k = 0.01`) loses 2% against Thomson. The asymptotic
form is 7% high at `k = 10` and good to 0.13% only at `k = 1000`.

For Mott scattering, `qft.mott_spin_factor_spinors` sums `|ū′γ⁰u|²`
over spins at `p = m_e` (`β² = ½`) and at 1 GeV; built into `|M|²/(16π²)`,
that spin sum reproduces `mott_dcs` for gold (`Z = 79`). For Bhabha scattering,
`qft.bhabha_msq_spinors` takes the relative sign as an argument:

```text
  Mott factor 1/2 sum |u'bar g0 u|^2 / 4E^2 from spinors vs 1 - beta^2 sin^2(theta/2):
    p = 0.000511 GeV, theta =  90.0:  0.75000000  vs  0.75000000
  [PASS] Mott factor at p = 0.000511 GeV, 90.0 deg
    p = 1.000000 GeV, theta =  90.0:  0.50000013  vs  0.50000013
  [PASS] Mott factor at p = 1 GeV, 90.0 deg
    p = 1.000000 GeV, theta = 170.0:  0.00759638  vs  0.00759638
  [PASS] Mott factor at p = 1 GeV, 170.0 deg
  [PASS] Mott dsigma/dOmega at 90 deg, 1 GeV, Z = 79: formula vs spinor |M|^2/(16 pi^2) [GeV^-2]: got 0.16617094, expected 0.16617094 (tol 1.7e-10)
  Bhabha at sqrt(s) = 10 GeV, cos(theta) = 0.5, <|M|^2>/e^4:
    spinors (relative sign -1): 42.250000    with sign +1: 60.250001
    t-channel 50.0000 + s-channel 1.2500 + interference -9.0000 = 42.2500
  [PASS] Bhabha |M|^2: spinors vs massless closed form: got 42.25, expected 42.25 (tol 1e-06)
  [PASS] t-channel term = e+e- -> mu+mu- with s <-> t (crossing): got 50, expected 50 (tol 1e-12)
  [PASS] the + sign gives t + s - interference instead
```

With the wrong sign the interference term flips and the cross section is
43% too large at this angle. The spinors carry the physical electron mass,
and still reproduce the massless formula to the printed digits: the mass
corrections are of relative order `m_e²/s`.

### Exercises

1. A ¹³⁷Cs source emits 662 keV photons. Where is the Compton edge, the
   largest kinetic energy a scattered electron can take?
2. Show that the Klein–Nishina `dσ/dΩ` tends to `(r_e²/2)(1 + cos²θ)` as
   `k → 0`, and explain the `1 + cos²θ` classically.
3. At what photon energy has the total Compton cross section fallen to
   half of `σ_T`?
4. Evaluate the Bhabha `¼Σ|M|²` at `θ = 90°` in the CM frame.
5. Show that for 1 GeV electrons Mott backscattering (`θ = 180°`) is
   suppressed by exactly `1 − β² = (m/E)²`, and give its value.

<details><summary>Answers</summary>

1. At `θ = 180°`, `T_max = ω·2k/(1 + 2k) = 477.7 keV`, with `k = 662/511`.
2. `ω′/ω = 1 − k(1 − cos θ) + O(k²)` gives `½(1 + 1 − sin²θ) = ½(1 + cos²θ)`
   (0.625 at 60°; numerically 0.62499994 at `k = 10⁻⁷`). Classically the
   dipole radiates `sin²` of the angle to the driving field, and averaging
   over two incident polarizations gives `1 + cos²θ`.
3. Root finding on the closed form gives `k = 0.6902`, `ω = 352.7 keV`. The
   quadrature confirms `σ/σ_T = 0.5` there.
4. `t = u = −s/2`: `2e⁴(5 − 1 + ½) = 9e⁴`, so `dσ/dΩ = 9α²/(4s)`.
5. `sin²(θ/2) = 1` leaves `1 − β² = m²/E² = 2.6112 × 10⁻⁷`, which the
   explicit spinor sum reproduces.
</details>

### Test sketch

```python
assert abs(qft.thomson_cross_section() - 0.66525) < 1e-5
P = qft.compton_energy_ratio(1.957, np.pi / 3)
assert abs(qft.compton_msq_spinors(1.957, np.pi / 3) - 2 * (P + 1 / P - 0.75)) < 1e-10
assert abs(qft.klein_nishina_total(1.957) / (8 * np.pi / 3) - 0.31748457) < 1e-8
assert abs(qft.mott_spin_factor_spinors(1.0, np.pi / 2) - 0.5) < 1e-6
assert abs(qft.bhabha_msq_massless(1.0, -0.5, -0.5) - 9.0) < 1e-12
```

---

## Chapter 11 — Radiative Corrections: Loops, Regularization and Running α

### Theory

**Which loops diverge.** A QED diagram with `N_e` external electron lines
and `N_γ` external photons has superficial degree of divergence
`D = 4 − (3/2)N_e − N_γ`. Only three functions have `D ≥ 0` and are not
forced to vanish or be finite by a symmetry: the electron self-energy
(`D = 1`), the vacuum polarization (`D = 2`) and the vertex (`D = 0`).
Gauge invariance lowers the photon's `D = 2` to a logarithm. The
three-photon function vanishes by charge conjugation (Furry's theorem),
and light-by-light scattering is finite. So QED needs only finitely many counterterms. The general theory is in the sequel's
[Chapter 4](../quantum-field-dynamics/THEORY.md#chapter-4--loops-divergences-and-regularization).

**Regularization.** After Wick rotation every one-loop integral reduces to
forms like

    I = ∫ d⁴k_E/(2π)⁴ 1/(k_E² + m²)².

With a hard cutoff `|k_E| < Λ`,
`I = [ln(1 + Λ²/m²) − Λ²/(Λ² + m²)]/16π² → [ln(Λ²/m²) − 1]/16π²`.
In `d = 4 − ε` dimensions ('t Hooft and Veltman 1972),

    I = Γ(ε/2)(4πμ²/m²)^{ε/2}/16π² = [2/ε − γ_E + ln 4π − ln(m²/μ²)]/16π² + O(ε).

The two regulators disagree on the constant, but the coefficient of the
logarithm, `1/16π²`, is the same, and that coefficient is what makes
couplings run. A momentum cutoff breaks gauge invariance: it gives the
photon a mass term `∝ Λ²`. Dimensional regularization does not, so QED
calculations use it.

**Vacuum polarization.** The Ward identity forces the one-loop photon
self-energy to be transverse,
`iΠ^{μν}(q) = i(q²g^{μν} − q^μq^ν)Π(q²)`, so the photon stays massless.
Summing the chain of bubbles gives the propagator `−ig_{μν}/(q²(1 − Π(q²)))`.
The divergent constant `Π(0)` is absorbed into the charge, `e² = e₀²/(1 − Π(0))`.
The measurable remainder `Π̂(q²) = Π(q²) − Π(0)` is finite. At spacelike
`q² = −Q²`, for a fermion of charge `Q_f` and `N_c` colours,

    Π̂(−Q²) = (2α/π) N_c Q_f² ∫₀¹ dx x(1 − x) ln(1 + x(1 − x)Q²/m²)
            = (α/3π) N_c Q_f² [−5/3 + r + (1 − r/2) β ln((β + 1)/(β − 1))],   r = 4m²/Q², β = √(1 + r),

with the limits

    Q ≫ m:  (α/3π) N_c Q_f² [ln(Q²/m²) − 5/3],        Q ≪ m:  (α/15π) N_c Q_f² Q²/m².

The second is the Uehling potential (Uehling 1935), which shifts hydrogen's
2S level. The first defines the **running coupling**:

    α(Q²) = α/(1 − Σ_f Π̂_f(−Q²)) ≈ α/(1 − (α/3π) Σ_f Q_f² N_c ln(Q²/m_f²)).

Virtual pairs screen a charge. Probing it at distances shorter than `1/m_f`
sees less of the screening cloud, so `α` grows with `Q`. This is the
Gell-Mann and Low (1954) picture that the renormalization group of the
sequel's [Chapter 6](../quantum-field-dynamics/THEORY.md#chapter-6--the-renormalization-group)
makes systematic.

**Where it fails: leptons alone.** The electron loop alone takes
`1/α = 137.036` to `134.65` at `Q = M_Z`; the leading log gives `134.47`.
The muon and tau loops bring it to `132.73`, a shift of
`Δα_lep = 0.0314`. The measured value is `≈ 1/128.9`. The missing
`Δα_had ≈ 0.028` is hadronic vacuum polarization. A quark loop would
supply it, but the `ln(Q²/m_q²)` needs a quark mass, and confined quarks
have no pole mass. Exercise 3 shows the result swinging by half with that
choice. Instead, the optical theorem relates `Im Π` to `σ(e⁺e⁻ → hadrons)`,
and a dispersion relation gives

    Δα_had(−Q²) = (αQ²/3π) ∫_{4m_π²}^∞ ds R(s)/(s(s + Q²)),

with `R(s)` the measured ratio of [Chapter 9](#chapter-9--quantum-electrodynamics-at-tree-level).
Dispersion analyses of the data agree with the 0.028 inferred here.

**The anomalous magnetic moment.** The vertex correction has the form
`Γ^μ = γ^μF₁(q²) + (iσ^{μν}q_ν/2m)F₂(q²)`, and `g = 2[F₁(0) + F₂(0)] = 2 + 2F₂(0)`.
`F₂` is finite. With Feynman parameters, the one-loop vertex reduces to
`F₂(0) = (α/π)∫₀¹ z dz`, so (Schwinger 1948)

    a_e = (g − 2)/2 = α/2π = 0.0011614.

The measured value is `a_e = 0.00115965218` (Fan et al. 2023; CODATA
2022). The series `a_e = Σ C_n(α/π)ⁿ` is known through four loops:
`C₁ = ½`, `C₂ = 197/144 + π²/12 − (π²/2) ln 2 + (3/4)ζ(3) = −0.328479`
(Petermann 1957; Sommerfield 1957), `C₃ = 1.181241` (Laporta and Remiddi
1996) and `C₄ = −1.912246` (Laporta 2017). A muon or tau vacuum-polarization
loop on the vertex's internal photon adds `(1/45)(m_e/m_ℓ)²(α/π)²`. CODATA's α is itself partly fitted
to `a_e`, so the comparison below is a consistency check; the independent
test uses α from atom-recoil measurements.

**Infrared divergences.** With a photon mass `μ_γ` as regulator, `F₁(q²)`
contains `ln μ_γ²`. So does the rate for emitting a photon softer than the
detector resolution `E_ℓ`, with the opposite sign. Only their sum is
observable, and it is finite (Bloch and Nordsieck 1937). For
`−q² ≫ m²` it is

    dσ_obs = dσ₀ [1 − (α/π) ln(−q²/m²) ln(−q²/E_ℓ²) + …],

the Sudakov double logarithm. In `e⁺e⁻` collisions the soft-photon
spectrum radiated by the beams is `dP ≈ β dω/ω`, with
`β = (2α/π)[ln(s/m_e²) − 1]`.

### Worked example

First, the regulators and the bubble. `qft.euclidean_bubble_cutoff`
is checked by radial quadrature, and its `ln Λ²` slope at `Λ = 1000m`
against the `ln μ²` slope of the dimensional-regularization result. Then
`qft.vacuum_polarization`'s closed form (a power series for `Q² < 0.1m²`)
is checked against direct quadrature of the Feynman-parameter integral, at
four scales:

```text
  Euclidean bubble int d^4k/(2pi)^4 (k^2 + m^2)^-2 with |k| < Lambda:
    Lambda/m =     10: closed form 0.02295572, radial quadrature 0.02295572
  [PASS] cutoff bubble at Lambda/m = 10
    Lambda/m =   1000: closed form 0.08115518, radial quadrature 0.08115518
  [PASS] cutoff bubble at Lambda/m = 1000
  coefficient of ln Lambda^2: 0.006333; of ln mu^2 in dim. reg.: 0.006333; 1/16pi^2 = 0.006333
  [PASS] cutoff log coefficient = 1/16pi^2: got 0.0063325613, expected 0.006332573978 (tol 1e-07)
  [PASS] dim-reg log coefficient = 1/16pi^2: got 0.0063325722, expected 0.006332573978 (tol 1e-08)
  electron-loop vacuum polarization Pi(-Q^2):
      Q [GeV]     closed form     quadrature     leading log   LL - 5/3 (alpha/3pi)
       0.0001   5.9062062e-06   5.9062062e-06   -2.525985e-03   -3.816440e-03
  [PASS] Pi at Q = 0.0001 GeV: closed form = quadrature
        0.001   4.3443392e-04   4.3443392e-04   +1.039675e-03   -2.507802e-04
  [PASS] Pi at Q = 0.001 GeV: closed form = quadrature
            1   1.0446200e-02   1.0446200e-02   +1.173665e-02   +1.044620e-02
  [PASS] Pi at Q = 1 GeV: closed form = quadrature
        91.19   1.7434663e-02   1.7434663e-02   +1.872512e-02   +1.743466e-02
  [PASS] Pi at Q = 91.1876 GeV: closed form = quadrature
```

Near and below `Q ≈ 2m_e` the leading log is useless, and below `Q = m_e`
it even has the wrong sign. Above
1 GeV the form with `−5/3` matches the exact result to all printed digits.
Running to the Z, and then `g − 2`:

```text
  1/alpha(Q = M_Z) from lepton loops:
    electron only: leading log 134.470, full one loop 134.647
    e + mu + tau:  leading log 132.200, full one loop 132.730
  [PASS] 1/alpha, leptons, leading log = 1/alpha - sum ln(M_Z^2/m^2)/3pi: got 132.19968, expected 132.1996797 (tol 1e-05)
  [PASS] 1/alpha, leptons, one loop = LL + 3 x 5/(9 pi): got 132.72995, expected 132.7301961 (tol 0.002)
  [PASS] 1/alpha, electron only, one loop: got 134.64682, expected 134.6468228 (tol 0.001)
    Delta alpha_lep = 0.03142; measured 1/alpha(M_Z) = 128.9 needs Delta alpha_had = 0.0279
  [PASS] hadronic Delta alpha inferred in [0.027, 0.029] (dispersion analyses of R(s))
  electron g - 2:  a_e through (alpha/pi)^n   minus measured (CODATA 2022)
    n = 1:   0.0011614097321   +1.758e-06
    n = 2:   0.0011596374270   -1.475e-08
    n = 3:   0.0011596522312   +5.078e-11
    n = 4:   0.0011596521756   -4.892e-12
  [PASS] Schwinger a = alpha/2pi: got 0.001161409732, expected 0.001161409732 (tol 1e-15)
  [PASS] C2 closed form vs the literature value -0.328478965579: got -0.3284789656, expected -0.3284789656 (tol 1e-12)
  mu and tau vacuum polarization: 2.814e-12; remainder 2.08e-12 = 1.8 ppb
  [PASS] (1/45)(m_e/m_mu)^2 vs the full two-loop coefficient 5.19738676e-7: got 5.197801e-07, expected 5.19738676e-07 (tol 1e-10)
  [PASS] four QED orders agree with a_e to better than 5e-12
```

The tau's `−5/3` is not yet asymptotic at `M_Z`, which is why the one-loop
check carries a looser tolerance. The first three orders of `α/π` each
gain about two digits of `a_e`; the fourth gains one, because by then
mass-dependent terms dominate the residual. After four loops and the
heavy-lepton insertions, theory and measurement differ by `2.1 × 10⁻¹²`,
or 1.8 parts per billion. That is the size of the hadronic and five-loop
terms, which this chapter does not compute.

### Exercises

1. Compute `1/α` at `Q = 10 GeV` from the three lepton loops at one loop.
2. Expand `Π̂(−Q²)` for `Q ≪ m` and show that the leading term is
   `αQ²/(15πm²)`. How large is the correction at `Q = 10⁻⁵ GeV`?
3. Put the five light quarks into the leading-log formula with
   `N_c = 3`, first with "constituent" masses `(0.3, 0.3, 0.5, 1.5, 4.5)`
   GeV for u, d, s, c, b, then with "current" masses
   `(0.0022, 0.0047, 0.095, 1.27, 4.18)` GeV. Compare with the 0.028 needed.
4. Compute the beam radiator `β` at `√s = 10.58 GeV`. Roughly what fraction
   of events radiate a photon with `1% < ω/E < 10%`?

<details><summary>Answers</summary>

1. `1/α(10 GeV) = 134.120`. The quadrature of the three Feynman-parameter
   integrals gives the same.
2. `ln(1 + y) ≈ y − y²/2` gives `6∫x²(1 − x)²dx · Q²/m² = Q²/(5m²)`, so
   `Π̂ = αQ²/(15πm²)[1 − (3/28)Q²/m² + …]`. At `Q = 10⁻⁵ GeV ≈ 0.02m_e`
   the ratio is 0.99996.
3. `Δα_had = 0.0275` with constituent masses, close to the data, and
   `0.0410` with current masses. The perturbative quark loop has no
   predictive power here: the answer is whatever mass one assumes.
4. `β = 0.0877`, and `P ≈ β ln 10 = 0.202`: one event in five, at first
   order. Resumming independent soft emissions gives the fraction `x` of the
   beam energy the distribution `βx^{β−1}dx`, and `0.1^β − 0.01^β = 0.149`:
   about one event in seven.
</details>

### Test sketch

```python
m_e = qft.LEPTON_MASSES_GEV["e"]
assert abs(qft.vacuum_polarization(1.0, m_e) - 1.04462e-2) < 1e-7
assert abs(1 / qft.alpha_running(qft.M_Z_GEV, leading_log=False) - 132.730) < 1e-3
assert abs(qft.electron_anomaly_qed(1) - qft.ALPHA / (2 * np.pi)) < 1e-15
assert abs(qft.electron_anomaly_c2() + 0.328478965579) < 1e-12
assert abs(qft.electron_anomaly_qed(4) - 0.00115965218046) < 5e-12
```

---

## Chapter 12 — Symmetry Breaking: Goldstone Bosons and the Higgs Mechanism

### Theory

**Hidden symmetry.** A symmetry is spontaneously broken when the
Lagrangian is invariant but the ground state is not. The simplest case is
`N` real scalars with a global O(N) symmetry:

    ℒ = ½∂_μφ·∂^μφ − V(φ),     V(φ) = −½μ²φ·φ + ¼λ(φ·φ)².

For `μ² > 0` the origin is a maximum. The minima form a sphere
`|φ| = v = μ/√λ`, and the vacuum picks one point, say `φ₀ = (0, …, 0, v)`.
Write `φ = (π₁, …, π_{N−1}, v + σ)` and expand to quadratic order. The
radial mode has `m_σ² = V″(v) = −μ² + 3λv² = 2μ²`, so `m_h = √2μ`; the
`N − 1` angular modes `π_i` have no mass term at all. For `N = 1` the
symmetry `φ → −φ` is discrete. There are no flat directions and no massless
modes. This is the Ising case of the
[2D Ising chapter](../computational-physics/THEORY.md#chapter-10--the-2d-ising-model).

**Goldstone's theorem.** Let the potential be invariant under
`δφ = θ^a T^a φ`, so that `(∂V/∂φ_i) T^a_{ij} φ_j = 0` for every `φ`.
Differentiate once more and evaluate at the minimum, where `∂V/∂φ = 0`:

    M²_{ki} T^a_{ij} φ₀_j = 0,      M²_{ki} = ∂²V/∂φ_k∂φ_i |_{φ₀}.

Every generator that does not annihilate the vacuum, `T^a φ₀ ≠ 0`, gives
a zero eigenvector of the mass matrix. For a symmetry group `G` broken to
the subgroup `H` that leaves `φ₀` invariant, there are `dim G − dim H`
massless bosons. For `O(N) → O(N−1)` this is
`N(N−1)/2 − (N−1)(N−2)/2 = N − 1`. Goldstone (1961) found the modes, and
Goldstone, Salam and Weinberg (1962) proved that they survive
quantization. The pions are the example in nature: chiral
`SU(2) × SU(2) ≅ O(4)` broken to `O(3)` gives three light
pseudo-Goldstones, light rather than massless because the quark masses
break the symmetry slightly. Loop corrections to `V` are the subject of
the sequel's
[effective-potential chapter](../quantum-field-dynamics/THEORY.md#chapter-8--the-effective-potential-and-symmetry-breaking).

**The Abelian Higgs mechanism.** Now gauge the U(1) of a complex scalar,
`ℒ = |D_μφ|² − V(φ) − ¼F²` with `D_μ = ∂_μ + ieA_μ` (the electroweak
section and `gauge_boson_mass_matrix` use `D_μ = ∂_μ − iΣ_a A^a_μ X_a`; the
sign of the charge does not enter the masses) and
`V = −μ²|φ|² + λ|φ|⁴`. Write `φ = (v + h)e^{iπ/v}/√2` with
`v = μ/√λ`. A gauge transformation can remove the phase `π` entirely
(unitary gauge), and then

    |D_μφ|² = ½(∂h)² + ½e²(v + h)²A_μA^μ   ⇒   m_A = ev,   m_h = √2μ.

The would-be Goldstone `π` has become the longitudinal polarization of
the now massive photon. The count of degrees of freedom is unchanged:
2 (complex scalar) + 2 (massless photon) = 1 (h) + 3 (massive vector).
This is Englert and Brout (1964) and Higgs (1964). The same mathematics is
the Meissner effect, where `1/m_A` is the London penetration depth.

**Where it fails: the Goldstones are eaten.** Goldstone's theorem seems to
promise massless scalars, but in a gauge theory there are none. The proof
assumed a global symmetry, and a local symmetry makes `π` a gauge artefact.
In covariant `R_ξ` gauges the would-be Goldstones reappear with mass
`√ξ m_A`, but they are unphysical. Their contributions cancel against
ghosts and the timelike photon, which is the subject of the sequel's
[Chapter 9](../quantum-field-dynamics/THEORY.md#chapter-9--gauge-theories-ghosts-and-brst).

**Electroweak preview.** In the `SU(2)_L × U(1)_Y` theory of Weinberg
(1967), the Higgs doublet has
hypercharge `Y = ½` and vacuum `Φ₀ = (0, v/√2)`, and
`D_μ = ∂_μ − igW^a_μσ^a/2 − ig′YB_μ`. For a vacuum `Φ₀` and Hermitian
generators `X_a` that include their couplings, the gauge-boson mass matrix
is `M²_{ab} = Φ₀†{X_a, X_b}Φ₀`. Here it gives

    m_W = gv/2,   m_Z = √(g² + g′²) v/2 = m_W/cos θ_W,   m_γ = 0,   tan θ_W = g′/g,   e = g sin θ_W.

The photon `A = sin θ_W W³ + cos θ_W B` couples to the unbroken generator
`Q = T₃ + Y`, which annihilates `Φ₀`. Of the four generators three are
broken, so three Goldstones are eaten, by `W±` and `Z`. The ratio
`ρ = m_W²/(m_Z² cos²θ_W) = 1` holds at tree level for any doublet vacuum.
It follows from an accidental (custodial) SU(2) symmetry of the Higgs
potential. Matching W exchange to the Fermi theory, `G_F/√2 = g²/8m_W²`,
fixes

    v = (√2 G_F)^{−1/2} = 246.22 GeV.

Take as inputs the three best-measured quantities, `α(M_Z)`, `G_F` and
`M_Z`. Combining `m_W² = g²v²/4 = πα/(√2 G_F sin²θ_W)` with
`m_Z = m_W/cos θ_W` gives `sin²2θ_W = 4πα/(√2 G_F M_Z²)`, which fixes every
other tree-level quantity.

### Worked example

`qft.mexican_hat_spectrum` minimizes `V` with BFGS from a seeded random
start, so the vacuum direction is arbitrary. It then diagonalizes a
finite-difference Hessian, `qft.hessian_fd`, at that point. Nothing in
it knows which modes "should" be massless. `qft.gauge_boson_mass_matrix`
builds `M²_{ab}` from the Pauli matrices `σ_a` of `qft.py`'s shared core, for the Abelian case
and for `(W¹, W², W³, B)`:

```text
  O(N) potential -mu^2|phi|^2/2 + lam|phi|^4/4, mu = 2.0, lam = 0.5: minimize from a seeded start,
  then diagonalize the finite-difference Hessian there
    N = 1: |v| = 2.82842712, massless modes 0, massive m^2 = 8.000000
  [PASS] N = 1: |v| = mu/sqrt(lam), N - 1 Goldstones, one m^2 = 2 mu^2
    N = 2: |v| = 2.82842712, massless modes 1, massive m^2 = 8.000000
  [PASS] N = 2: |v| = mu/sqrt(lam), N - 1 Goldstones, one m^2 = 2 mu^2
    N = 3: |v| = 2.82842712, massless modes 2, massive m^2 = 8.000000
  [PASS] N = 3: |v| = mu/sqrt(lam), N - 1 Goldstones, one m^2 = 2 mu^2
    N = 4: |v| = 2.82842712, massless modes 3, massive m^2 = 8.000000
  [PASS] N = 4: |v| = mu/sqrt(lam), N - 1 Goldstones, one m^2 = 2 mu^2
  Abelian Higgs, e = 0.3, v = 5.0: m_A = 1.500000 (e v = 1.5)
  [PASS] Abelian Higgs photon mass = e v: got 1.5, expected 1.5 (tol 1e-09)
  v = (sqrt2 G_F)^(-1/2) = 246.22 GeV
  [PASS] v [GeV] from G_F = 1.1663787e-5 GeV^-2: got 246.21965, expected 246.2196508 (tol 0.0001)
  inputs alpha(M_Z) = 1/128.9, G_F, M_Z = 91.1876 GeV ->  sin^2 theta_W = 0.2311, g = 0.6495, g' = 0.3561
  [PASS] sin^2(2 theta_W) = 4 pi alpha/(sqrt2 G_F M_Z^2): got 0.7107728, expected 0.7107727966 (tol 1e-07)
  4x4 mass matrix of (W1, W2, W3, B) from |D Phi|^2: masses 0.0000, 79.9596, 79.9596, 91.1876 GeV
  [PASS] one massless state (the photon), W1 and W2 degenerate
  [PASS] m_W = g v/2 [GeV]: got 79.959579, expected 79.95957942 (tol 1e-05)
  [PASS] m_Z reproduces the input M_Z [GeV]: got 91.1876, expected 91.1876 (tol 1e-05)
  rho = m_W^2/(m_Z^2 cos^2 theta_W) = 1.00000000
  [PASS] rho = 1 at tree level: got 1, expected 1 (tol 1e-09)
  photon = 0.4807 W3 + 0.8769 B   (sin theta_W = 0.4807, cos = 0.8769)
  [PASS] photon = sin(theta_W) W3 + cos(theta_W) B
  measured m_W = 80.377 GeV (tree level 79.96, 0.52% low); on-shell sin^2 theta_W = 0.2230
  [PASS] tree-level m_W within 1% of the measured value
  with alpha(0) = 1/137.036 instead: m_W = 80.94 GeV (+0.70%)
  [PASS] m_W with alpha(0) = M_Z cos(theta_W) [GeV]: got 80.938863, expected 80.93886289 (tol 1e-05)
  [PASS] on-shell sin^2 = 1 - (m_W/m_Z)^2 vs CODATA weak mixing angle: got 0.2230459, expected 0.22305 (tol 0.001)
  degrees of freedom: doublet 4 + four massless vectors 8 = 12; h 1 + W+, W-, Z 9 + photon 2 = 12 (counting, not a check)
```

The numerical vacuum lands on the sphere `|φ| = μ/√λ = 2√2`. The Hessian
there has exactly `N − 1` zero eigenvalues (to `10⁻⁵`, the finite-difference
noise) and one at `2μ² = 8`. The 4×4 mass matrix returns the input `M_Z` as
an eigenvalue, which checks the whole chain `(α, G_F, M_Z) → (g, g′, v) → M²`.
The tree-level `m_W = 79.96 GeV` is 0.52% below the measured
`0.88145 M_Z = 80.377 GeV` (CODATA's mass ratio). With the low-energy
`α = 1/137.036` it would be 0.70% high instead: the running of α in
[Chapter 11](#chapter-11--radiative-corrections-loops-regularization-and-running-α)
is the largest single correction. The rest is mostly the top quark. Its
loops shift ρ by an amount `∝ G_F m_t²`, which is how precision data
predicted the top mass before its discovery. The two definitions of
`sin²θ_W`, 0.2311 from the couplings and 0.2230 from `1 − m_W²/m_Z²`,
differ by the same corrections.

### Exercises

1. A complex triplet with a potential that depends only on `|φ|²` has
   symmetry U(3). How many Goldstone bosons appear when it gets a vev?
2. Given `m_h = 125.2 GeV`, find the doublet's `λ` and `μ`.
3. Show that `Q = T₃ + Y = diag(1, 0)` annihilates `Φ₀`, and explain why that
   makes the photon massless.
4. In the Abelian Higgs model with `e = 0.3` and `λ = 0.1`, find
   `m_A/m_h`. Which kind of superconductor is this?

<details><summary>Answers</summary>

1. `U(3) → U(2)`: `9 − 4 = 5`. As a real 6-vector it is
   `O(6) → O(5)`, also 5. The Hessian of `qft.mexican_hat_spectrum(6)`
   has five zero eigenvalues.
2. `m_h² = 2μ² = 2λv²`: `λ = m_h²/(2v²) = G_F m_h²/√2 = 0.1293` and
   `μ = m_h/√2 = 88.53 GeV`.
3. `Φ₀ = (0, v/√2)` has `T₃ = −½`, `Y = ½`. The photon's row of `M²` is
   `Φ₀†{Q, X_b}Φ₀ = 0`, so the combination coupling to `Q` stays massless.
   Numerically `|QΦ₀| = 0` exactly.
4. `m_A/m_h = e/√(2λ) = 0.6708`. The Higgs is heavier than the photon, so
   the Ginzburg–Landau coherence length `ξ = √2/m_h` is shorter than the
   penetration depth `1/m_A` (`κ = m_h/(√2 m_A) = 1.054 > 1/√2`): a type II
   superconductor.
</details>

### Test sketch

```python
m2 = qft.mexican_hat_spectrum(4, mu=2.0, lam=0.5, seed=4)
assert np.sum(np.abs(m2) < 1e-5) == 3 and abs(m2[-1] - 8.0) < 1e-5
ew = qft.electroweak_tree_level(1 / 128.9)
masses = np.sqrt(np.clip(np.linalg.eigvalsh(
    qft.gauge_boson_mass_matrix(ew["generators"], qft.higgs_doublet_vacuum(ew["v"]))), 0, None))
assert masses[0] < 1e-4 and abs(masses[3] - qft.M_Z_GEV) < 1e-5
assert abs(qft.electroweak_vev() - 246.22) < 0.01
```

---

## Further reading

- F. J. Belinfante, "On the current and the density of the electric charge, the energy, the linear momentum and the angular momentum of arbitrary fields", *Physica* 7, 449–474 (1940).
- C. M. Bender and T. T. Wu, "Anharmonic oscillator", *Phys. Rev.* 184, 1231 (1969).
- H. J. Bhabha, "The Scattering of Positrons by Electrons with Exchange on Dirac's Theory of the Positron", *Proceedings of the Royal Society of London A* 154, 195–206 (1936).
- K. Bleuler, "Eine neue Methode zur Behandlung der longitudinalen und skalaren Photonen", *Helv. Phys. Acta* 23, 567 (1950).
- F. Bloch and A. Nordsieck, "Note on the Radiation Field of the Electron", *Physical Review* 52, 54–59 (1937).
- G. Bressi, G. Carugno, R. Onofrio and G. Ruoso, "Measurement of the Casimir force between parallel metallic surfaces", *Phys. Rev. Lett.* 88, 041804 (2002).
- H. B. G. Casimir, "On the attraction between two perfectly conducting plates", *Proc. K. Ned. Akad. Wet.* 51, 793–795 (1948).
- A. H. Compton, "A Quantum Theory of the Scattering of X-rays by Light Elements", *Physical Review* 21, 483–502 (1923).
- F. J. Dyson, "Divergence of perturbation theory in quantum electrodynamics", *Phys. Rev.* 85, 631 (1952).
- F. Englert and R. Brout, "Broken Symmetry and the Mass of Gauge Vector Mesons", *Physical Review Letters* 13, 321–323 (1964).
- X. Fan, T. G. Myers, B. A. D. Sukra and G. Gabrielse, "Measurement of the Electron Magnetic Moment", *Physical Review Letters* 130, 071801 (2023).
- R. P. Feynman, "The Theory of Positrons", *Phys. Rev.* 76, 749–759 (1949).
- M. Gell-Mann and F. Low, "Bound states in quantum field theory", *Phys. Rev.* 84, 350 (1951).
- M. Gell-Mann and F. E. Low, "Quantum Electrodynamics at Small Distances", *Physical Review* 95, 1300–1312 (1954).
- J. Goldstone, "Field theories with «Superconductor» solutions", *Il Nuovo Cimento* 19, 154–164 (1961).
- J. Goldstone, A. Salam and S. Weinberg, "Broken Symmetries", *Physical Review* 127, 965–970 (1962).
- S. N. Gupta, "Theory of longitudinal photons in quantum electrodynamics", *Proc. Phys. Soc. A* 63, 681 (1950).
- F. Halzen and A. D. Martin, *Quarks and Leptons: An Introductory Course in Modern Particle Physics*, Wiley, 1984.
- G. C. Hegerfeldt, "Remark on causality and particle localization", *Phys. Rev. D* 10, 3320–3321 (1974).
- P. W. Higgs, "Broken Symmetries and the Masses of Gauge Bosons", *Physical Review Letters* 13, 508–509 (1964).
- G. 't Hooft and M. Veltman, "Regularization and renormalization of gauge fields", *Nuclear Physics B* 44, 189–213 (1972).
- P. Jordan and W. Pauli, "Zur Quantenelektrodynamik ladungsfreier Felder", *Z. Phys.* 47, 151–173 (1928).
- O. Klein and Y. Nishina, "Über die Streuung von Strahlung durch freie Elektronen nach der neuen relativistischen Quantendynamik von Dirac", *Zeitschrift für Physik* 52, 853–868 (1929).
- S. K. Lamoreaux, "Demonstration of the Casimir force in the 0.6 to 6 μm range", *Phys. Rev. Lett.* 78, 5 (1997).
- S. Laporta, "High-precision calculation of the 4-loop contribution to the electron g-2 in QED", *Physics Letters B* 772, 232–238 (2017).
- S. Laporta and E. Remiddi, "The analytical value of the electron (g − 2) at order α³ in QED", *Physics Letters B* 379, 283–291 (1996).
- H. Lehmann, K. Symanzik and W. Zimmermann, "Zur Formulierung quantisierter Feldtheorien", *Nuovo Cimento* 1, 205 (1955).
- N. F. Mott, "The Scattering of Fast Electrons by Atomic Nuclei", *Proceedings of the Royal Society of London A* 124, 425–442 (1929).
- T. D. Newton and E. P. Wigner, "Localized States for Elementary Systems", *Rev. Mod. Phys.* 21, 400–406 (1949).
- E. Noether, "Invariante Variationsprobleme", *Nachrichten von der Gesellschaft der Wissenschaften zu Göttingen, Mathematisch-Physikalische Klasse* 1918, 235–257 (1918).
- W. Pauli, "The connection between spin and statistics", *Phys. Rev.* 58, 716 (1940).
- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- A. Petermann, "Fourth order magnetic moment of the electron", *Helvetica Physica Acta* 30, 407–408 (1957).
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- J. Schwinger, "On Quantum-Electrodynamics and the Magnetic Moment of the Electron", *Physical Review* 73, 416–417 (1948).
- C. M. Sommerfield, "Magnetic Dipole Moment of the Electron", *Physical Review* 107, 328–329 (1957).
- E. A. Uehling, "Polarization Effects in the Positron Theory", *Physical Review* 48, 55–63 (1935).
- S. Weinberg, "A Model of Leptons", *Physical Review Letters* 19, 1264–1266 (1967).
- G. C. Wick, "The evaluation of the collision matrix", *Phys. Rev.* 80, 268 (1950).
