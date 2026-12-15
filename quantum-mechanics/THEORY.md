# An Introduction to Quantum Mechanics — Theory Companion

[DOCUMENTATION.md](DOCUMENTATION.md) explains what each chapter's notebook
explores and what every function of [`qm.py`](qm.py) computes. This
companion explains **why**: the derivations behind each result, the closed
forms the numerics are checked against, and the places where classical
intuition or a naive calculation gives the wrong answer. Each chapter keeps
the course's numbering and has four parts: *Theory*, *Worked example*,
*Exercises* (with answers) and *Test sketch*.

The reader: a second-year undergraduate in physics or engineering: calculus,
ordinary differential equations, linear algebra (eigenvalues, complex
vectors), introductory mechanics and electromagnetism, and basic Python. No
prior quantum mechanics.

Every number below is printed and checked by
[`theory_examples.py`](theory_examples.py), which uses the same module the
notebooks in [`notebooks/`](notebooks/) import:

```bash
make theory     # runs theory_examples.py: NumPy and SciPy only, no Jupyter
```

```text
=============================================
 theory scorecard: 339 / 339 checks passed
=============================================
```

Platform for every number: x86-64 Linux, Python 3.11, NumPy 2.4, SciPy 1.17,
with CODATA 2022 constants from `scipy.constants`. The computations are
deterministic (seeded where random); results are printed to at most about
eight significant digits so they do not depend on the linear-algebra
library.

Each chapter turns one physical question into a linear-algebra problem on a
grid or a small matrix, solves it numerically in the module, and checks the
number against the closed form: the same finite-difference Hamiltonian
serves the box, the oscillator and the radial equation; the same
three-point stencil on a logarithmic grid serves hydrogen and helium;
scattering uses transfer matrices.

Each chapter's *Test sketch* is a set of assertions that runs as written,
from this directory, after

```python
import math
import numpy as np
from scipy import constants as sc, linalg, special, stats
from scipy.special import lambertw
import qm
```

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
13. [Further reading](#further-reading)

---

## Chapter 1 — Why Quantum: Planck, Photons and de Broglie Waves

### Theory

**Cavity radiation and equipartition.** Radiation in equilibrium inside a
cavity at temperature `T` is a set of independent electromagnetic standing
waves. In a box of volume `V` the allowed wave vectors fill k-space with
density `V/(2π)³`; two polarizations per wave vector and `ν = ck/(2π)`
give a mode density per unit volume and frequency

    g(ν) = 8πν²/c³.

Each mode is a harmonic oscillator. Classical statistical mechanics gives
every oscillator mean energy `k_B T` (equipartition), so the spectral
energy density is `u_ν = 8πν² k_B T/c³`. The radiance leaving a small hole,
`B_ν = c u_ν/(4π)`, is the Rayleigh–Jeans law (Rayleigh 1900, with the
prefactor corrected by Jeans 1905):

    B_ν^RJ = 2ν² k_B T / c².

It agrees with experiment at low frequency and is absurd at high
frequency: `∫₀^∞ B_ν dν` diverges as `ν³`. A cavity in equilibrium would
hold infinite energy, all of it in the ultraviolet.

**Planck's hypothesis.** Planck (1901) assumed that an oscillator of
frequency `ν` can hold only the energies `nhν`, `n = 0, 1, 2, …`. With
`β = 1/(k_B T)` the Boltzmann average is a geometric series:

    ⟨E⟩ = Σ nhν e^{−βnhν} / Σ e^{−βnhν} = hν / (e^{βhν} − 1),

so that, with `x = hν/(k_B T)`,

    B_ν = (2hν³/c²) · 1/(eˣ − 1).

For `x ≪ 1`, `⟨E⟩ → k_B T` and Rayleigh–Jeans is recovered; for `x ≫ 1`
the mode is frozen out, with `⟨E⟩ ≈ hν e^{−x}`. The ratio of the two laws
is exactly `(eˣ − 1)/x`.

**Wien and Stefan–Boltzmann.** Per unit wavelength,
`B_λ = B_ν |dν/dλ| = (2hc²/λ⁵)/(eˣ − 1)` with `x = hc/(λk_B T)`. Setting
`dB_λ/dλ = 0` gives

    x = 5(1 − e^{−x}),   x = 4.965114…,   λ_max T = b = hc/(x k_B) = 2.898 mm K.

The root also has a closed form, `x = 5 + W₀(−5e^{−5})`, with `W₀` the
principal branch of the Lambert W function. The total flux from a
black surface is `π∫B_ν dν`. Substituting `ν = xk_B T/h`,

    M = (2πk_B⁴T⁴/(h³c²)) ∫₀^∞ x³/(eˣ − 1) dx = σT⁴,

and the integral is `Γ(4)ζ(4) = 6 · π⁴/90 = π⁴/15`, so
`σ = 2π⁵k_B⁴/(15h³c²)`. Since 2019 `h`, `c` and `k_B` are exact in the
SI, so `b` and `σ` carry no uncertainty, and the program reproduces both
from Planck's law to every printed digit.

**Photons.** Einstein (1905) took Planck's quanta literally: light of
frequency `ν` is absorbed in units `hν`. An electron freed from a metal
with work function `φ` then has at most `K_max = hν − φ`, and a reverse
voltage

    eV_s = hν − φ

stops the current. The stopping voltage is linear in `ν`, independent of
the intensity, and there is a threshold `λ_th = hc/φ`. A wave picture
predicts the opposite on each count. Millikan (1916) confirmed the line
and measured `h/e` from its slope. A useful constant is
`hc = 1239.842 eV nm`.

**Matter waves.** de Broglie (1925) proposed the converse: a particle of
momentum `p` has a wavelength

    λ = h/p = h/√(2mK)   (non-relativistic),

which for an electron is `λ = 1.2264 nm/√(K/eV)`. At 100 eV this is
0.1226 nm, the spacing of atoms in a crystal, so crystals diffract
electrons. Davisson and Germer (1927) observed the effect with 54 eV
electrons on nickel. The relativistic momentum `pc = √(K² + 2Kmc²)`
shortens `λ` by a fraction `K/(4mc²)`, which is 5 × 10⁻⁵ at 100 eV.

**Two slits.** Waves through slits a distance `d` apart reach a screen at
distance `L` with a path difference `d sin θ`. Bright fringes sit at
`d sin θ = nλ`, so for small angles they are spaced

    Δy = λL/d.

Electrons sent through a biprism one at a time arrive as single dots,
yet the dots build up the fringe pattern (Tonomura et al. 1989). What
interferes is an amplitude, not a density of particles. The next chapter
gives the rule that turns the amplitude into a probability.

**Where intuition fails.** Equipartition is a theorem of classical
statistical mechanics. It fails here because it gives `k_B T` to every
mode, and the number of modes grows as `ν²` without bound. The
quantitative failure begins well below the peak. The Rayleigh–Jeans
energy stored below `x = X` is `∫₀^X x² dx = X³/3` (in the units of the
integral above). It exceeds Planck's *total*, `π⁴/15`, once
`X > (3π⁴/15)^{1/3} = 2.6908`, which is still below the peak of `B_ν` at
`x = 2.821`. Quantization does not correct the classical law at the
margins; it removes almost all of its energy.

### Worked example

The module evaluates both laws, finds Wien's root by bracketing, and
integrates Planck's spectrum by adaptive quadrature. Each result is
checked against an independent value: the Lambert-W closed form, the
CODATA constants in `scipy.constants`, and `π⁴/15`.

```text
--- 1.1 Planck's law: Wien's constant and Stefan-Boltzmann
  peak of B_lambda: x = 5(1 - e^-x)  ->  x = 4.9651142317
  Wien constant b = hc/(x k_B) = 2.8977720 mm K
  integral x^3/(e^x - 1) = 6.493939402267   (pi^4/15 = 6.493939402267)
  sigma = 2 pi k^4 I/(h^3 c^2) = 5.670374e-08 W m^-2 K^-4
  [PASS] Wien x vs 5 + W0(-5 e^-5): got 4.965114232, expected 4.965114232 (tol 1e-12)
  [PASS] b [m K] vs CODATA (scipy.constants): got 0.002897771955, expected 0.002897771955 (tol 1e-15)
  [PASS] quadrature vs pi^4/15: got 6.493939402, expected 6.493939402 (tol 1e-11)
  [PASS] sigma vs CODATA Stefan-Boltzmann (relative): got 1, expected 1 (tol 1e-11)
  Rayleigh-Jeans/Planck at h nu/kT = 0.01, 1, 10: 1.00502, 1.71828, 2202.5
  RJ energy up to h nu/kT = X exceeds Planck's total once X > 2.6908
  [PASS] RJ/Planck = (e^x - 1)/x at x = 0.01, 1, 10
  [PASS] crossing X vs (3 pi^4/15)^(1/3): got 2.690769495, expected 2.690769495 (tol 1e-12)
```

The ratio column shows the failure growing: Rayleigh–Jeans is right to
0.5% at `x = 0.01`, too high by a factor `e − 1 = 1.72` at `x = 1`, and
too high by a factor 2202 at `x = 10`.

The photoelectric law with a work function of 2.28 eV (about that of
sodium) gives a threshold in the green, at 543.8 nm:

```text
--- 1.2 Photons: photoelectric effect
  hc = 1239.84198 eV nm; 400 nm photon: 3.0996 eV
  work function 2.28 eV: V_s(400 nm) = 0.8196 V, V_s(250 nm) = 2.6794 V, V_s(550 nm) = 0.0 V (threshold 543.8 nm)
  [PASS] hc [eV nm] vs 1239.84198: got 1239.841984, expected 1239.84198 (tol 1e-05)
  [PASS] V_s(400 nm) = 1239.84198/400 - 2.28: got 0.8196049608, expected 0.81960495 (tol 1e-07)
  [PASS] no emission below threshold (550 nm > 543.8 nm)
```

The de Broglie wavelength at 100 eV, its relativistic correction, and
the Davisson–Germer geometry. Here `d = 0.215 nm` is the row spacing of
the nickel surface, and the first-order maximum `sin θ = λ/d` falls at
50.9°, close to the 50° they measured:

```text
--- 1.3 de Broglie waves
  electron, 100 eV: lambda = 0.1226426 nm (relativistic 0.1226366 nm)
  Davisson-Germer, 54 eV: lambda = 0.1669 nm; first maximum at sin(theta) = lambda/d, d = 0.215 nm: theta = 50.9 deg
  [PASS] lambda(100 eV) [nm] vs hc/sqrt(2 mc^2 K): got 0.1226425965, expected 0.1226425965 (tol 1e-09)
  [PASS] relativistic correction ~ K/(4 mc^2) (relative): got 4.892018951e-05, expected 4.892377952e-05 (tol 1e-08)
  [PASS] Davisson-Germer angle [deg] vs measured 50 deg: got 50.91921184, expected 50 (tol 1)
```

Finally `double_slit_intensity` evaluates the Fraunhofer pattern
`cos²(πd sin θ/λ)` on a fine grid across ±12 mm of screen. The maxima
are located numerically. The window holds the maxima `m = −4 … 4` at
`y_m = L tan θ_m`, `sin θ_m = mλ/d`, so their mean spacing is exactly
`L tan θ₄/4`, which the computed pattern reproduces to 0.01 μm. It
exceeds `λL/d` by 0.13 μm per fringe: the difference between `sin θ` and
`tan θ` at the outer fringes.

```text
--- 1.4 Double slit (HeNe 632.8 nm, d = 0.25 mm, L = 1 m)
  fringe spacing from the computed pattern: 2.5313 mm; lambda L/d = 2.5312 mm
  [PASS] mean peak spacing [mm] vs L tan(asin(4 lambda/d))/4: got 2.531325, expected 2.531329749 (tol 2e-05)
```

### Exercises

1. The Sun's effective temperature is 5772 K. Find the wavelength at
   which `B_λ` peaks. Then find the frequency at which `B_ν` peaks
   (solve `x = 3(1 − e^{−x})`) and convert it to `c/ν`. Why do the two
   "peak wavelengths" differ?
2. Show that `∫₀^∞ x³/(eˣ − 1) dx = Γ(4)ζ(4)` by expanding
   `1/(eˣ − 1) = Σ e^{−nx}`, and hence derive `σ = 2π⁵k_B⁴/(15h³c²)`.
3. Thermal neutrons have `K ≈ 0.0253 eV`. Compute their de Broglie
   wavelength and explain why neutron diffraction is a tool of crystal
   structure analysis.
4. A photon and an electron both have energy 100 eV. Compare their
   wavelengths and show that the ratio is `√(2mc²/K)` for `K ≪ mc²`.

<details><summary>Answers</summary>

1. `λ_max = b/T = 502.0 nm`. The `B_ν` peak is at `x = 2.821439`, i.e.
   `ν = 339.3 THz`, and `c/ν = 883 nm`. `B_λ` and `B_ν` are densities
   per unit `λ` and per unit `ν`, related by the Jacobian `c/λ²`, which
   moves the maximum. Neither peak is "the" colour of the Sun.
2. `∫x³e^{−nx}dx = 6/n⁴`, and `Σ 6/n⁴ = 6ζ(4) = 6π⁴/90 = π⁴/15`.
   Multiply by `2πk_B⁴/(h³c²)`.
3. `λ = h/√(2m_n K) = 0.1798 nm`, comparable to interatomic spacings,
   and, having no charge, they scatter from the nuclei and (through their
   magnetic moment) from unpaired electron spins, not from the electron
   cloud as X-rays do.
4. Photon: `λ = hc/E = 12.40 nm`. Electron: 0.1226 nm. The ratio
   `(hc/K)/(h/√(2mK)) = √(2mc²/K) = 101.1`.
</details>

### Test sketch

```python
assert abs(qm.wien_peak_x(5) - (5 + lambertw(-5 * math.exp(-5)).real)) < 1e-12
assert abs(qm.wien_displacement_constant() - 2.897771955e-3) < 1e-12
assert abs(qm.stefan_boltzmann_from_planck() / sc.Stefan_Boltzmann - 1) < 1e-11
assert abs(qm.de_broglie_wavelength(100.0) - 0.1226426e-9) < 1e-16
assert qm.stopping_voltage(550e-9, 2.28) == 0.0
```

---

## Chapter 2 — The Wave Function and the Schrödinger Equation

### Theory

**The Born rule.** The state of a particle in one dimension is a complex
function `ψ(x, t)`. Born (1926) gave it its meaning: `|ψ(x, t)|² dx` is
the probability of finding the particle in `[x, x + dx]` when its
position is measured. Probabilities must add to one, so

    ∫ |ψ(x, t)|² dx = 1,

and admissible states are square-integrable functions. Multiplying `ψ` by
a constant phase `e^{iα}` changes no probability. A state is a ray, not
a vector.

**The Schrödinger equation.** A plane wave `e^{i(kx − ωt)}` with de
Broglie's `p = ħk` and Planck's `E = ħω` satisfies `iħ∂_t ψ = Eψ` and
`−iħ∂_x ψ = pψ`. For a free particle `E = p²/(2m)`, and adding a
potential gives Schrödinger's (1926) equation

    iħ ∂ψ/∂t = −(ħ²/2m) ∂²ψ/∂x² + V(x)ψ ≡ Hψ.

It is first order in time, so `ψ(x, 0)` fixes the future. It is linear,
so solutions superpose, which is what the double slit of
[Chapter 1](#chapter-1--why-quantum-planck-photons-and-de-broglie-waves)
requires.

**Probability current.** Take `ρ = |ψ|²`, use the equation for `∂_t ψ`
and its conjugate for `∂_t ψ*`, and the potential terms cancel for real
`V`:

    ∂ρ/∂t + ∂j/∂x = 0,     j = (ħ/m) Im(ψ* ∂ψ/∂x).

Probability flows like a conserved fluid. Integrating over all `x` gives
`d/dt ∫ρ dx = 0`, so a normalized state stays normalized. A plane wave
`A e^{ikx}` carries `j = (ħk/m)|A|²`: density times velocity. One
integration by parts gives `∫ j dx = ⟨p⟩/m`. Writing `ψ = √ρ e^{iS/ħ}`
turns the current into `j = ρ ∂_x S/m`, so the gradient of the phase is
a velocity field.

**Stationary states.** For time-independent `V`, separation
`ψ = φ(x) e^{−iEt/ħ}` reduces the equation to the eigenvalue problem
`Hφ = E φ`. A single such state has a static `|ψ|²`, hence the name. A
general solution is the superposition

    ψ(x, t) = Σ_n c_n φ_n(x) e^{−iE_n t/ħ},   c_n = ∫ φ_n* ψ(x, 0) dx,

and observables oscillate at the Bohr frequencies `(E_n − E_m)/ħ`
(exercise 1). Every later chapter turns `Hφ = Eφ` into a matrix
eigenproblem.

**The free Gaussian packet.** For `V = 0` each Fourier component evolves
by a phase: `ψ̃(k, t) = ψ̃(k, 0) e^{−iħk²t/(2m)}`. Start from

    ψ(x, 0) = (2πσ₀²)^{−1/4} exp(−x²/(4σ₀²) + ik₀x),

for which `σ₀` is the standard deviation of `|ψ|²`. The Fourier integral
is Gaussian, and completing the square gives the closed form coded in
`free_gaussian_exact`: the centre moves at the group velocity
`dω/dk = ħk₀/m`, and the width grows as

    σ(t) = σ₀ √(1 + (ħt/(2mσ₀²))²).

The spreading time `τ = 2mσ₀²/ħ` grows with the square of the initial
width. Momentum components spread with `Δk = 1/(2σ₀)`, so for `t ≫ τ`
the packet widens at the speed `ħΔk/m`. Its phase acquires a chirp, and
the velocity field `∂_x S/m` is

    v(x, t) = ħk₀/m + (x − ⟨x⟩) σ̇/σ,   σ̇/σ = t/(4σ₀⁴ + t²) (ħ = m = 1).

Fast components run ahead, slow ones lag behind.

**Numerically.** On a periodic grid the FFT diagonalizes the free
Hamiltonian, so `free_evolve_fft` is exact up to round-off for any `t`,
with no time step, as long as the packet stays clear of the box edges.
It is the kinetic half of the split-operator method in
[computational-physics](../computational-physics/THEORY.md#chapter-12--quantum-dynamics-unitarity-and-transmission).
The second-order finite-difference Hamiltonian `fd_hamiltonian` instead
has the lattice dispersion `E(k) = ħ²(1 − cos kh)/(mh²)`, so its waves
travel at `v(k) = ħ sin(kh)/(mh)`, too slowly. For a Gaussian the average
of `sin kh` is `sin(k₀h) e^{−h²/(8σ₀²)}`, which predicts the lag
exactly.

**Where intuition fails.** The overall phase of `ψ` is not observable,
but phase differences are. The relative phase between two stationary
states sets where `⟨x⟩` is at `t = 0` (exercise 1), and the phase
gradient is the velocity. A *real* initial `ψ` has `j = 0` everywhere and
`⟨p⟩ = 0`. The momentum distribution `|ψ̃(k)|² = |ψ̃(−k)|²` is then
symmetric, and the packet only spreads in place. It takes the complex
factor `e^{ik₀x}` to make it move.

### Worked example

Units `ħ = m = 1`. A packet with `σ₀ = 1` and `k₀ = 2` on a periodic grid
of 4096 points over `L = 200` is propagated by FFT and compared with the
closed form at four times:

```text
--- 2.1 Free Gaussian packet, FFT propagation (hbar = m = 1)
  grid N = 4096, L = 200, dx = 0.04883; sigma0 = 1, k0 = 2
     t     <x>        Delta x     sigma(t) closed form
     0    0.000000   1.00000000   1.00000000
     2    4.000000   1.41421356   1.41421356
     5   10.000000   2.69258240   2.69258240
    10   20.000000   5.09901951   5.09901951
  over these times: max |norm - 1| < 1e-14, max |psi - closed form| < 1e-13
  [PASS] norm conserved to round-off (|norm - 1| < 1e-13)
  [PASS] Delta x = sqrt(1 + (t/2)^2) at t = 0, 2, 5, 10 (to 1e-10)
  [PASS] <x> = hbar k0 t / m (group velocity 2, to 1e-10)
  [PASS] FFT result = closed-form psi(x, t) (max error < 1e-12)
```

The width follows `σ(t)` to all printed digits, the centre moves at
`ħk₀/m = 2`, and the norm changes only at round-off: the propagator is a
pure phase in `k`.

The current at `t = 3`, with the spatial derivative taken spectrally,
matches `ρ v(x, t)` from the closed-form velocity field above. Central
differences (`np.gradient`) instead give a flux too low by 0.19%, which
is exactly `⟨sin(k dx)⟩/dx`. The continuity residual comes from the
`dt = 10⁻⁴` time difference used for `∂ρ/∂t`, whose error is
`O(dt²)`:

```text
--- 2.2 Probability current and continuity at t = 3
  integral of j = 2.0000000000   (<p>/m = hbar k0/m = 2)
  j vs rho * [k0 + (x - k0 t) t/(4 sigma0^4 + t^2)]: max relative error < 1e-13
  same with central differences (np.gradient): integral of j = 1.9962275903 (<sin(k dx)>/dx = 1.9962275903)
  continuity residual max|d rho/dt + dj/dx| / max|d rho/dt| = 6.4e-09
  [PASS] integral of j = hbar k0 / m: got 2, expected 2 (tol 1e-10)
  [PASS] spectral j = rho v(x, t) of the spreading Gaussian (rel. error < 1e-12)
  [PASS] central-difference flux = sin(k0 dx)/dx exp(-dx^2/(8 sigma0^2)): got 1.99622759, expected 1.99622759 (tol 1e-10)
  [PASS] continuity: d rho/dt + dj/dx = 0 (rel. residual < 1e-7, dt = 1e-4)
  real packet (k0 = 0): |integral of j| < 1e-15
  [PASS] a real wave function carries no current (|integral j| < 1e-14)
```

The naive alternative is to build `fd_hamiltonian` with `h = 0.1` and
evolve through its eigendecomposition. The evolution is still unitary,
but the packet arrives at 9.921 instead of 10. It runs 0.8% slow, exactly
as the lattice group velocity predicts:

```text
--- 2.3 The naive grid: finite-difference H, h = 0.1, t = 5
  <x>(5): FD 9.921057; lattice group velocity prediction 9.921057; exact continuum 10.0
  [PASS] FD <x> vs 5 sin(k0 h)/h exp(-h^2/(8 sigma0^2)): got 9.921057464, expected 9.921057464 (tol 1e-06)
  [PASS] FD evolution is still unitary (|norm - 1| < 1e-12)
```

The scheme is correct; its dispersion relation is that of a lattice. For
`kh ≪ 1` the error is `(kh)²/6`, so it can be made small but not zero,
and fast packets need a finer grid.

### Exercises

1. In an infinite well `[0, L]` with eigenstates
   `φ_n = √(2/L) sin(nπx/L)`, take
   `ψ(x, 0) = (φ₁ + e^{iα}φ₂)/√2`. Show that
   `⟨x⟩(t) = L/2 − (16L/(9π²)) cos(ωt − α)` with
   `ω = 3π²ħ/(2mL²)`. Which part of the answer does `α` change, and
   which does a global phase change?
2. How long does a Gaussian packet take to double its width? Evaluate
   for an electron with `σ₀ = 1 nm` and for a 1 μg grain with
   `σ₀ = 1 μm`.
3. Show that `∫ j dx = ⟨p⟩/m` and that `j ≡ 0` for any real `ψ`.
4. Derive the lattice group velocity `ħ sin(kh)/(mh)` from
   `fd_hamiltonian`'s plane-wave eigenvalues. What grid spacing keeps the
   speed of a `k₀ = 2`, `σ₀ = 1` packet within 0.1% of `ħk₀/m`?

<details><summary>Answers</summary>

1. `∫₀^L xφ₁φ₂ dx = −16L/(9π²) = −0.180127 L`, and the cross term
   oscillates at `ω = (E₂ − E₁)/ħ = 3π²ħ/(2mL²) = 14.8044 ħ/(mL²)`. The
   relative phase `α` shifts the oscillation in time; a global phase
   changes nothing.
2. `σ(t) = 2σ₀` at `t = 2√3 mσ₀²/ħ`. Electron: 29.9 fs. The grain:
   about 1.04 × 10⁶ years.
3. Integrate `−iħψ*∂_x ψ` by parts; the real part of `ψ*∂_x ψ` is
   `∂_x ρ/2`, which integrates to zero. For real `ψ`, `ψ*∂_x ψ` is real.
4. `E(k) = ħ²(1 − cos kh)/(mh²)` gives `dE/(ħ dk) = ħ sin(kh)/(mh)`, and
   for a plane wave `(kh)²/6 < 10⁻³` needs `h < 0.0387`. The packet
   also loses the factor `e^{−h²/(8σ₀²)}`, so
   `(k₀²/6 + 1/(8σ₀²))h² < 10⁻³`, and `h < 0.0355`.
</details>

### Test sketch

```python
x, dx, _ = qm.fft_periodic_grid(4096, 200.0)
psi = qm.free_evolve_fft(qm.gaussian_packet(x, 1.0, 2.0), dx, 10.0)
norm, mean, width = qm.position_moments(psi, x)
assert abs(norm - 1) < 1e-13 and abs(mean - 20) < 1e-10
assert abs(width - math.sqrt(26)) < 1e-10
assert np.max(np.abs(psi - qm.free_gaussian_exact(x, 10.0, 1.0, 2.0))) < 1e-12
assert abs(np.sum(qm.probability_current(psi, dx)) * dx - 2.0) < 1e-10
```

---

## Chapter 3 — Observables, Operators and Uncertainty

### Theory

**Observables are Hermitian operators.** With the inner product
`⟨f|g⟩ = ∫ f* g dx`, an operator `A` is Hermitian if `⟨f|Ag⟩ = ⟨Af|g⟩`
for all admissible `f, g`. Its eigenvalues are then real, and
eigenvectors of distinct eigenvalues are orthogonal. The measurement
postulate says three things. A measurement of `A` yields an eigenvalue
`a_n`. It does so with probability `|⟨a_n|ψ⟩|²`. Afterwards the state is
the eigenvector `|a_n⟩`. The mean over many identically prepared systems
is

    ⟨A⟩ = Σ a_n |⟨a_n|ψ⟩|² = ⟨ψ|Aψ⟩.

Position acts as multiplication by `x`. Momentum is `p = −iħ d/dx`, which
is Hermitian because the boundary term of the integration by parts
vanishes for normalizable states. The kinetic energy is `p²/(2m)`, and
the Hamiltonian of [Chapter 2](#chapter-2--the-wave-function-and-the-schrödinger-equation)
is `H = p²/(2m) + V(x)`.

**Momentum space.** The eigenfunctions of `p` are plane waves
`e^{ipx/ħ}/√(2πħ)`. Expanding `ψ` in them is a Fourier transform,

    φ(p) = (2πħ)^{−1/2} ∫ e^{−ipx/ħ} ψ(x) dx,

and Plancherel's theorem preserves the norm, so `|φ(p)|²` is the
momentum probability density. In momentum space `p` acts by
multiplication and `x = iħ d/dp`. A Gaussian of position spread `σ₀`
has a Gaussian `φ` with spread `ħ/(2σ₀)`. `momentum_distribution`
computes `φ` by FFT, with the phase factor of the grid origin and the
normalization above.

**Commutators.** Apply `xp − px` to a test function:
`−iħx f′ + iħ(x f)′ = iħ f`, so

    [x, p] = iħ.

Operators that do not commute have no complete set of common
eigenvectors, so in general their values cannot both be sharp. For `x`
and `p`, whose commutator is a non-zero constant, they never can.

**Robertson's inequality.** Let `f = (A − ⟨A⟩)ψ` and
`g = (B − ⟨B⟩)ψ`, so that `ΔA² = ⟨f|f⟩` and `ΔB² = ⟨g|g⟩`. By
Cauchy–Schwarz, and because a complex number is at least as large as its
imaginary part,

    ΔA² ΔB² ≥ |⟨f|g⟩|² ≥ (Im⟨f|g⟩)² = |(⟨f|g⟩ − ⟨g|f⟩)/(2i)|² = |⟨[A, B]⟩|²/4,

that is, `ΔA ΔB ≥ ½|⟨[A, B]⟩|` (Robertson 1929). For `x` and `p` this
gives `Δx Δp ≥ ħ/2` (Kennard 1927). Equality needs both inequalities to
be tight: `g = iλf` with real `λ`. For `x` and `p` that is the
first-order equation `(p − ⟨p⟩)ψ = iλ(x − ⟨x⟩)ψ`, whose solution is a
Gaussian. Gaussians alone saturate the bound. A freely evolving Gaussian
keeps its `Δp`, since free evolution only multiplies `φ(p)` by phases,
while its `Δx = σ(t)` grows. Its product is `(ħ/2)√(1 + (ħt/(2mσ₀²))²)`:
the chirp builds up a position–momentum correlation that Robertson's
bound ignores.

**The infinite-well ground state.** For `φ₁ = √(2/L) sin(πx/L)` on
`[0, L]`, `⟨x⟩ = L/2` and `⟨x²⟩ = L²(1/3 − 1/(2π²))`, so
`Δx = L√(1/12 − 1/(2π²)) = 0.18076 L`. Also `⟨p⟩ = 0` and
`⟨p²⟩ = 2mE₁ = (πħ/L)²`. The product

    Δx Δp = ħ √(π²/12 − 1/2) = 0.568 ħ

exceeds `ħ/2` by 13.6%. The state is not Gaussian. Its momentum density
also has a heavy tail. The kinks of `φ₁` at the walls make
`|φ(p)|² ∝ p⁻⁴` for large `p`, so the integrand of `⟨p²⟩` falls only as
`p⁻²`. `⟨p²⟩` is finite, but `⟨p⁴⟩` diverges. That tail decides which
numerical estimate of `Δp` converges well (worked example).

**Gabor's limit.** Replace `x` by time and `p/h` by frequency, and the
same inequality is `Δt Δf ≥ 1/(4π)`. It limits every windowed Fourier
transform: a short audio frame cannot also resolve close frequencies.
See [python-audio](../python-audio/THEORY.md#9-the-stft-cola-uncertainty-detection-wiener),
where it is derived from the same commutator, and Gabor (1946).

**Where intuition fails.** `Δx` and `Δp` are spreads over an *ensemble*
of identically prepared systems. Measure position on half the copies and
momentum on the other half, and the two histograms have standard
deviations whose product is at least `ħ/2`. The inequality is a property
of the state, not an account of a measurement kicking the particle.
Heisenberg's (1927) microscope argument, in which the photon that
locates the electron disturbs its momentum, is a different and
separately formulated statement. Reading Robertson's bound as
"measurement error" is a category mistake. (Ensembles become density
operators in
[advanced-quantum-mechanics](../advanced-quantum-mechanics/THEORY.md#chapter-1--density-operators-and-the-structure-of-quantum-theory).)

There is also a failure on the computer. `[x, p] = iħ·1` has no
finite-matrix solution, because a commutator of matrices has trace zero
and `iħ·1` does not. On the grid, with `X = diag(x_j)` and the central
difference `P` of `fd_momentum_matrix`, one finds
`[X, P] = (iħ/2)(S + S†)`, where `S` shifts by one site. Hence
`⟨[X, P]⟩ = iħ⟨cos kh⟩`. That is `≈ iħ` for smooth states, but the sign
reverses for the zigzag modes at the top of the lattice spectrum.
[Chapter 5](#chapter-5--the-harmonic-oscillator) meets the same
obstruction when it truncates the oscillator's ladder operators.

### Worked example

Units `ħ = 1`. First, the Gaussian of Chapter 2 (`σ₀ = 1`, `k₀ = 2`):
`momentum_distribution` matches the closed-form `φ(p)`. The product is
exactly ½ at `t = 0`, and at `t = 5` it is the chirped value
`√(1 + (t/2)²)/2`:

```text
--- 3.1 The Gaussian saturates Robertson's bound (hbar = 1)
  t = 0: Delta x = 1.00000000, <p> = 2.00000000, Delta p = 0.50000000, product = 0.50000000
  [PASS] t = 0: Delta x Delta p = sqrt(1 + (t/2)^2)/2: got 0.5, expected 0.5 (tol 1e-10)
  t = 5: Delta x = 2.69258240, <p> = 2.00000000, Delta p = 0.50000000, product = 1.34629120
  [PASS] t = 5: Delta x Delta p = sqrt(1 + (t/2)^2)/2: got 1.346291202, expected 1.346291202 (tol 1e-10)
  |phi(p)| vs (2 pi sigma_p^2)^(-1/4) exp(-(p - k0)^2/(4 sigma_p^2)): max error < 1e-12
  [PASS] FFT momentum amplitude = closed-form Gaussian (to 1e-12)
```

Next the infinite-well ground state, computed as the lowest eigenvector
of `fd_hamiltonian` (`L = 1`). `Δp` is taken two ways. `momentum_spread_fd`
computes `⟨p²⟩ = ħ²Σ|ψ_{j+1} − ψ_j|²/h`, which is `2m` times the kinetic
energy of the same finite-difference operator. `momentum_spread_fft` sums
`p²|φ(p)|²` over the FFT of the zero-padded state:

```text
--- 3.2 Infinite-well ground state (L = 1): Delta x Delta p = sqrt(pi^2/12 - 1/2)
  closed form: Delta x = 0.18075603 L, Delta p = pi hbar/L, product = 0.56786181 hbar (13.6% above hbar/2)
     n      h        Delta x      product (FD p)   error     product (FFT p)  error
    99  0.01000  0.18075602   0.56783843   -2.34e-05   0.56953708   +1.68e-03
   199  0.00500  0.18075603   0.56785597   -5.84e-06   0.56870003   +8.38e-04
   399  0.00250  0.18075603   0.56786035   -1.46e-06   0.56828107   +4.19e-04
  error ratio when h halves: FD 4.001 (second order), FFT 1.999 (first order)
  [PASS] FD product at n = 399 vs sqrt(pi^2/12 - 1/2): got 0.5678603488, expected 0.5678618084 (tol 2e-06)
  [PASS] FD error ratio -> 4: got 4.000908, expected 4 (tol 0.01)
  [PASS] FFT error ratio -> 2 (kink at the walls: |phi|^2 ~ p^-4): got 1.999287, expected 2 (tol 0.05)
  [PASS] box product 0.568 exceeds the Gaussian's 0.5
```

The finite-difference product converges to `√(π²/12 − 1/2)` at second
order. The momentum-space sum converges only at *first* order: on the
grid, the `p⁻²` tail of `φ` beyond the Nyquist momentum `πħ/h` is
aliased back into the zone near its edge, where `p²` is largest, and
because `1/h` is an integer the aliased copies add coherently (the same
`1 + e^{−ip}` factor each), raising the zone-edge density by `π⁴/16`.
The leading error is `⟨p²⟩_FFT − π² = (π²/3)(4 ln 2 − 1) h ≈ 5.83 h`:
`∝ h`, and positive. Spectral accuracy needs a smooth function, and the
box state has corners at the walls.

Last, the commutator on a grid of 199 points with `h = 0.1`. The trace
of `[X, P]` vanishes. For a Gaussian the expectation of `[X, P]` is
`iħ cos(k₀h) e^{−h²/8}`, not `iħ`. On the highest lattice mode it is
almost `−iħ`. Robertson's inequality still holds for every state, since
its proof needs only Cauchy–Schwarz. Random states sit far above the
bound, and the lattice Gaussian sits just above it:

```text
--- 3.3 [x, p] on a grid (n = 199, L = 20, h = 0.1)
  Tr[X, P] = 0.0 (an identity i hbar 1 would give 199i)
  Gaussian, k0 = 2: <[X, P]>/(i hbar) = 0.97884226  (<cos kh> = cos(k0 h) exp(-h^2/8) = 0.97884226)
  highest lattice mode: <[X, P]>/(i hbar) = -0.99987663  (cos(199 pi/200) = -0.99987663)
  [PASS] trace of a commutator of finite matrices vanishes (|Tr| < 1e-10)
  [PASS] Gaussian <[X,P]>/(i hbar) vs cos(k0 h) exp(-h^2/8): got 0.97884226, expected 0.97884226 (tol 1e-10)
  [PASS] top mode <[X,P]>/(i hbar) vs cos(n pi/(n+1)): got -0.9998766325, expected -0.9998766325 (tol 1e-10)
  Robertson Delta X Delta P / (|<[X,P]>|/2): min over 500 random states 453.0; lattice Gaussian 1.000026
  [PASS] Robertson holds for all 500 random states (ratio >= 1)
  [PASS] lattice Gaussian nearly saturates it: got 1.000026203, expected 1 (tol 0.001)
```

### Exercises

1. Show that the `n`-th infinite-well state has
   `Δx Δp = ħ√(n²π²/12 − 1/2)`, and evaluate it for `n = 2`.
2. Prove `[x, p²] = 2iħp` and `[p, V(x)] = −iħV′(x)`. Use them to derive
   Ehrenfest's theorem `d⟨x⟩/dt = ⟨p⟩/m`, `d⟨p⟩/dt = −⟨V′⟩`.
3. A Gaussian audio window has `σ_t = 10 ms` (standard deviation of
   `|w(t)|²`). What is its frequency spread `Δf`?
4. On the grid, show that `⟨[X, P]⟩ = iħ cos(mπ/(n + 1))` exactly for
   the `m`-th sine mode, and explain why this does not contradict
   Robertson's inequality.

<details><summary>Answers</summary>

1. `⟨x²⟩ = L²(1/3 − 1/(2n²π²))` and `Δp = nπħ/L`. For `n = 2` the
   product is `1.67029 ħ`. The finite-difference grid with `h = 1/400`
   gives `1.67027 ħ`.
2. `[x, p²] = p[x, p] + [x, p]p = 2iħp`. Then
   `d⟨A⟩/dt = ⟨[A, H]⟩/(iħ)` gives both equations.
3. `Δf = 1/(4πσ_t) = 7.9577 Hz`, the Gabor minimum.
4. The sine modes satisfy `ψ_{j+1} + ψ_{j−1} = 2cos θ ψ_j` with
   `θ = mπ/(n + 1)`, and `[X, P] = (iħ/2)(S + S†)`. Robertson's bound
   uses whatever `⟨[X, P]⟩` is; it never assumes `[X, P] = iħ`.
</details>

### Test sketch

```python
x, dx, _ = qm.fft_periodic_grid(4096, 200.0)
psi = qm.gaussian_packet(x, 1.0, 2.0)
_, sx = qm.position_moments(psi, x)[1:]
assert abs(sx * qm.momentum_spread_fft(psi, x)[1] - 0.5) < 1e-10
xb, h = qm.grid(399, 1.0, centered=False)
_, v = qm.eigenstates(qm.fd_hamiltonian(np.zeros(399), h), k=1, h=h)
prod = qm.position_moments(v[:, 0], xb)[2] * qm.momentum_spread_fd(v[:, 0], h)[1]
assert abs(prod - math.sqrt(math.pi**2 / 12 - 0.5)) < 2e-6
X, P = np.diag(xb), qm.fd_momentum_matrix(399, h)
assert abs(np.trace(qm.commutator(X, P))) < 1e-10
```

---

## Chapter 4 — Square Wells and Bound States

### Theory

**The infinite well.** For `V = 0` on `[0, L]` and `V = ∞` outside, `ψ`
must vanish at the walls. The solutions of `−(ħ²/2m)ψ″ = Eψ` that do so
are

    ψ_n(x) = √(2/L) sin(nπx/L),   E_n = n²π²ħ²/(2mL²),   n = 1, 2, …

The state `ψ_n` has `n − 1` nodes. The lowest energy is not zero: a
particle confined to a length `L` has `Δp ≳ ħ/L`
([Chapter 3](#chapter-3--observables-operators-and-uncertainty)), so its
kinetic energy cannot vanish. For an electron in a 1 nm box
`E₁ = 0.376 eV`, the scale of quantum-dot and dye-molecule spectra.

**The finite well.** Let `V = −V₀` for `|x| < a` and `0` outside, and
look for bound states with `−V₀ < E < 0`. Inside, `ψ` oscillates with
`k = √(2m(E + V₀))/ħ`. Outside, it decays as `e^{−κ|x|}` with
`κ = √(−2mE)/ħ`. `V` is even, so the states can be taken even
(`cos kx` inside) or odd (`sin kx`). `ψ` and `ψ′` must be continuous at
`x = a`, and their ratio gives `k tan ka = κ` (even) or
`−k cot ka = κ` (odd). In the dimensionless variables

    z = ka = a√(2m(E + V₀))/ħ,   z₀ = a√(2mV₀)/ħ,   (κa)² = z₀² − z²,

the conditions are

    even:  z tan z = √(z₀² − z²),     odd:  −z cot z = √(z₀² − z²).

The left-hand sides have branches on `[kπ/2, (k + 1)π/2]`. Even states
take even `k` and odd states odd `k`. Each branch rises from 0 to `+∞`,
while the right-hand side falls from its value at `kπ/2` to 0 at
`z = z₀`. So branch `k` holds exactly one root if `z₀ > kπ/2` and none
otherwise. The number of bound states is

    N = ⌈2z₀/π⌉,

and the first branch, `z tan z` on `[0, π/2]`, always has a root. **In
one dimension every attractive well binds at least one state**, however
shallow. `finite_well_energies` brackets each branch and solves it with
`brentq`. It multiplies out `tan` and `cot` so that the function stays
finite on the bracket. Every level also lies below the corresponding
level of an infinite well of width `2a`, `E_n + V₀ < n²π²ħ²/(8ma²)`,
because the wave leaks into the walls and lengthens its wavelength.

**The delta well.** Shrink the well while holding its area `2aV₀ = α`
fixed, which gives `V = −α δ(x)`. Integrating the Schrödinger equation
across `x = 0` shows that `ψ′` jumps by `−(2mα/ħ²)ψ(0)`. The decaying
solution `e^{−κ|x|}` has the jump `−2κ`, so `κ = mα/ħ²` and

    E = −mα²/(2ħ²).

There is exactly one bound state: odd functions vanish at the origin and
never feel the delta. The finite-well result agrees in the limit. For
`z₀ ≪ 1`, `κa ≈ z₀²`, so `E ≈ −ħ²z₀⁴/(2ma²) = −mα²/(2ħ²)`.

**Finite differences.** `fd_hamiltonian` replaces `ψ″` by
`(ψ_{j+1} − 2ψ_j + ψ_{j−1})/h²`, whose truncation error is `h²ψ⁗/12`.
For a smooth potential the eigenvalues therefore converge as `h²`. Their
error ratio tends to 4 when `h` halves, and Richardson's extrapolation
`(4E(h/2) − E(h))/3` removes the leading term (Richardson 1911). The
discretization is not variational: its errors take either sign. For the
free box the lattice eigenvalues lie *below* the exact ones, as
[computational-physics](../computational-physics/THEORY.md#chapter-11--quantum-stationary-states)
shows. A step potential needs care. If a grid point sits on the edge
`x = a` and simply takes one side's value, the effective width of the
well is uncertain by `O(h)`, and so is the energy. Giving that point the
average `−V₀/2` (the default of `finite_well_potential`) restores
second order, but the averaged edge samples `∫V|ψ|²dx` by the trapezoid
rule, which overestimates the potential energy. For the finite well of
the test sketch below the negative kinetic error wins for the three
upper levels (lattice values below the exact ones) and the positive edge
error for the three lower ones (lattice values above).

**Where intuition fails.** The grid lives in a box with Dirichlet walls,
which force `ψ = 0` at `±L/2`. A bound state's tail `e^{−κ|x|}` has to
fit inside: the box raises a level appreciably unless
`κ(L/2 − a) ≫ 1`. Deep states decay within a fraction of `a`, but
`κ → 0` as `E → 0`, so the states near threshold, the ones that show the
`⌈2z₀/π⌉` count, have the longest tails. A box that is comfortably large
for the ground state pushes the top level up. If the box is too small,
the top level is pushed through `E = 0` and the state disappears from
the spectrum. Positive-energy eigenvalues of a boxed problem are not
bound states at all; they are the discretized continuum of
[Chapter 6](#chapter-6--scattering-in-one-dimension-steps-barriers-and-tunneling).

### Worked example

Block 4.1 first checks the infinite well: `E₁` for an electron in a
1 nm box against `h²/(8mL²)`. Block 4.2 then takes units `ħ = m = 1` and
a finite well with `a = 1` and `V₀ = 32`, so `z₀ = 8` and
`⌈16/π⌉ = 6` bound states. Root finding is compared with the eigenvalues
of `fd_hamiltonian` in a box `L = 10` (`finite_well_fd_energies`, which
passes the tridiagonal matrix to `eigh_tridiagonal`) at two spacings, and
with their Richardson extrapolation:

```text
--- 4.1 Infinite well
  electron, L = 1 nm: E_1 = 0.37603 eV, E_n = n^2 E_1
  [PASS] E_1 [eV] vs h^2/(8 m L^2): got 0.3760301621, expected 0.3760301621 (tol 1e-12)
--- 4.2 Finite well V = -V0 for |x| < a: a = 1, V0 = 32 (hbar = m = 1)
  z0 = a sqrt(2 m V0)/hbar = 8; ceil(2 z0/pi) = 6
   level   root finding    FD h = 0.02    FD h = 0.01    Richardson
    0     -31.02633712    -31.025715    -31.026181    -31.026336
    1     -28.11937471    -28.117702    -28.118955    -28.119372
    2     -23.32709173    -23.326314    -23.326894    -23.327088
    3     -16.75681466    -16.762511    -16.758236    -16.756812
    4      -8.67094412     -8.692363     -8.676300     -8.670945
    5      -0.34051732     -0.369049     -0.346837     -0.339433
  [PASS] root finding finds ceil(2 z0/pi) = 6 states
  [PASS] FD (L = 10, h = 0.01) has exactly 6 negative eigenvalues
  [PASS] levels 0-4: Richardson-extrapolated FD = root finding (to 1e-5)
  [PASS] roots satisfy z tan z = sqrt(z0^2 - z^2) (even) and -z cot z = ... (odd), to 1e-9
  [PASS] every level lies below the infinite well of width 2a (E_n + V0 < n^2 pi^2/8)
```

Richardson's value agrees with root finding to better than 10⁻⁵ for
levels 0–4. Level 5 extrapolates to −0.3394 instead of −0.3405, because at
`L = 10` its tail (decay length 1.2) still feels the walls. That is a
box error, and no refinement of `h` removes it.

Convergence of the ground state with the edge point averaged, and with
the step sampled naively:

```text
--- 4.3 Convergence of the ground state with h (box L = 10)
     h      error (edge = -V0/2)  ratio    error (naive step)  ratio
   0.04     +2.4538e-03             -     +3.2414e-02            -
   0.02     +6.2171e-04         3.947     +1.6757e-02        1.934
   0.01     +1.5595e-04         3.987     +8.5110e-03        1.969
  at h = 0.01 the naive error is 54.6 times the edge-averaged one
  [PASS] edge-averaged FD: error ratio when h halves -> 4: got 3.986536, expected 4 (tol 0.05)
  [PASS] naively sampled step: ratio -> 2 (first order): got 1.968831, expected 2 (tol 0.1)
```

The ratios are 3.99 (second order) and 1.97 (first order). At
`h = 0.01` the naive grid is 54.6 times less accurate, with exactly the
same matrix size and cost.

Shrinking the box to `L = 3` leaves a margin of only 0.5 beyond each
edge:

```text
--- 4.4 A box that is too small (h = 0.01)
  box L = 3: 5 bound states; level 5 at +0.5771 (true -0.3405); level 0 moves by +1.62e-04 from its L = 10 value
  box L = 10: level 5 at -0.3468; decay length of level 5: 1/kappa = 1.212
  [PASS] L = 3 loses the sixth state (5 negative eigenvalues)
  [PASS] L = 3 raises level 5 above zero
  [PASS] level 0 barely moves (deep state, decay length 1/kappa = 0.127): |shift| < 1e-3
  [PASS] L = 10 level 5 vs root finding: got -0.3468370331, expected -0.3405173189 (tol 0.01)
```

The ground state, with decay length 0.127, moves by 1.6 × 10⁻⁴. The
sixth state, with decay length 1.2, is pushed to `+0.577`, and the grid
reports five bound states instead of six.

Last, the delta well with `α = 1`. On the grid, `V = −α/h` at one point
gives a lattice problem whose bound state `ψ_j = r^{|j|}` can be solved
exactly: `E = −(√(1 + α²h²) − 1)/h² = −α²/2 + O(h²)`. A finite well of
half-width 10⁻⁶ and the same area binds a single state at the same
energy:

```text
--- 4.5 Delta-function well, alpha = 1
  E = -m alpha^2/(2 hbar^2) = -0.5
  FD, V = -alpha/h at one point, h = 0.03: E = -0.49988755 (lattice closed form -0.49988755); next level +0.02193 > 0
  finite well a = 1e-6, V0 = alpha/(2a): 1 bound state, E = -0.499999
  [PASS] FD delta well vs -(sqrt(1 + alpha^2 h^2) - 1)/h^2: got -0.4998875506, expected -0.4998875506 (tol 1e-09)
  [PASS] only one bound state on the grid
  [PASS] narrow finite well -> -alpha^2/2: got -0.4999994174, expected -0.5 (tol 1e-05)
  [PASS] narrow finite well has exactly one bound state
```

### Exercises

1. An electron in a 1 nm infinite well drops from `n = 2` to `n = 1`.
   What wavelength is emitted?
2. For a weak well (`z₀ ≪ 1`), expand the even condition to show
   `E ≈ −(ħ²z₀⁴/(2ma²))(1 − 4z₀²/3)`. Check the result at `z₀ = 0.1`.
3. How many bound states does an electron have in a well 10 eV deep and
   1 nm wide?
4. In three dimensions an s-wave obeys the same radial equation for
   `u = rR` but with `u(0) = 0`, so only the odd branches survive. Show
   that a spherical well binds only if `z₀ > π/2`.

<details><summary>Answers</summary>

1. `E₂ − E₁ = 3E₁ = 1.12809 eV`, so `λ = 8mcL²/(3h) = 1099.1 nm`.
2. With `q = κa`: `z tan z ≈ z² + z⁴/3` and `z² = z₀² − q²` give
   `q ≈ z₀² − 2z₀⁴/3`, and `E = −ħ²q²/(2ma²)`. At `z₀ = 0.1` the root
   finder gives `E/(−z₀⁴/2) = 0.98687`, against `1 − 4z₀²/3 = 0.98667`.
3. `a = 0.5 nm`, so `z₀ = 8.1004` and there are 6 states.
4. The first odd root needs `−z cot z` to reach `√(z₀² − z²)` before
   `z = z₀`, and `−z cot z ≤ 0` for `z ≤ π/2`. In 3D a weak attraction
   need not bind: binding needs `z₀ > π/2`, and a second s state
   `z₀ > 3π/2`. The deuteron's well is only just above the first
   threshold, which is why it has no excited states.
</details>

### Test sketch

```python
e = qm.finite_well_energies(1.0, 32.0)
assert len(e) == qm.finite_well_bound_count(8.0) == 6
w1, _ = qm.finite_well_fd_energies(1.0, 32.0, 10.0, 499, k=6)
w2, _ = qm.finite_well_fd_energies(1.0, 32.0, 10.0, 999, k=6)
assert np.max(np.abs((4 * w2 - w1)[:5] / 3 - e[:5])) < 1e-5
assert len(qm.finite_well_energies(1e-6, 0.5e6)) == 1
assert np.sum(qm.finite_well_fd_energies(1.0, 32.0, 3.0, 299, k=7)[0] < 0) == 5
```

---

## Chapter 5 — The Harmonic Oscillator

### Theory

Every smooth potential is quadratic near a minimum, so the oscillator is
the model for molecular vibrations, phonons and, once the field is
quantized, every mode of the electromagnetic field
([quantum-field-theory, Chapter 3](../quantum-field-theory/THEORY.md#chapter-3--canonical-quantization-of-the-free-scalar-field)).
For `H = p²/(2m) + mω²x²/2` the natural length is `x₀ = √(ħ/(mω))`;
measuring `x` in `x₀`, `p` in `ħ/x₀`, energies in `ħω` and times in `1/ω`
sets `ħ = m = ω = 1` (oscillator units, used by every Chapter 5 function in
`qm.py`), and `H = (p² + x²)/2`.

**Ladder operators.** Define

    a = (x + ip)/√2,      a† = (x − ip)/√2.

From `[x, p] = i` (Chapter 3) follow `[a, a†] = 1` and `H = a†a + ½ = N + ½`.
Then `[N, a] = −a` and `[N, a†] = a†`: if `N|ν⟩ = ν|ν⟩`, `a|ν⟩` has eigenvalue
`ν − 1` and `a†|ν⟩` has `ν + 1`. Because `⟨ψ|N|ψ⟩ = ‖aψ‖² ≥ 0`, lowering
must stop: there is a state with `a|0⟩ = 0`. In position space this is
`(x + d/dx)ψ₀ = 0`, so `ψ₀ = π^(−1/4) e^(−x²/2)`, and the spectrum is

    E_n = ħω(n + ½),   n = 0, 1, 2, …,   a|n⟩ = √n |n−1⟩,   a†|n⟩ = √(n+1) |n+1⟩.

The zero-point energy `ħω/2` is the least the uncertainty principle
allows: `⟨H⟩ ≥ (Δx² + Δp²)/2 ≥ Δx·Δp ≥ ½`.

**Hermite functions.** `ψ_n = (a†)ⁿψ₀/√(n!) = (2ⁿ n! √π)^(−1/2) H_n(x) e^(−x²/2)`.
Evaluating `H_n` and `n!` separately overflows near `n = 170`; instead,
`x = (a + a†)/√2` applied to `ψ_n` gives the three-term recurrence

    ψ_{n+1}(x) = √(2/(n+1)) x ψ_n(x) − √(n/(n+1)) ψ_{n−1}(x),

which `hermite_function` uses and which is stable for any `n`.

**Matrices.** In the number basis `x` and `p` are tridiagonal:
`⟨n−1|x|n⟩ = √(n/2)`, `⟨n−1|p|n⟩ = −i√(n/2)`. The truncated `x` is the
Jacobi matrix of the Hermite polynomials, so its eigenvalues are the zeros
of `H_N`, the Gauss–Hermite quadrature nodes (Golub and Welsch 1969).

**Where the naive approach fails: truncation breaks the commutator.**
Keep only `|0⟩ … |N−1⟩`. The truncated `a` is exact, but in `a a†` the
top diagonal element should be `N` (it passes through `|N⟩`), and in the
truncation it is `0`. So

    [a, a†]_N = diag(1, 1, …, 1, −(N − 1)).

This is not a coding error: `Tr[A, B] = Tr AB − Tr BA = 0` for any finite
matrices, while `Tr 1 = N`. No finite matrices satisfy `[x, p] = iħ`;
quantum mechanics of a particle is irreducibly infinite-dimensional. The
damage is confined to the top level: `(x² + p²)/2` built from truncated
matrices is diagonal, with `n + ½` everywhere except a top entry `(N − 1)/2`.
A truncated basis is trustworthy only for quantities that never reach the
last level (Exercise 2).

**Coherent states.** The eigenstates of `a`, `a|α⟩ = α|α⟩`, are

    |α⟩ = e^(−|α|²/2) Σ_n αⁿ/√(n!) |n⟩,      P(n) = e^(−|α|²) |α|^(2n)/n!,

a Poisson distribution with mean and variance `|α|²` (Schrödinger 1926;
Glauber 1963). Since `|n⟩ → e^(−i(n+½)t)|n⟩`, the state at time `t` is
`|αe^(−it)⟩` (up to a phase): it stays coherent, its centre follows the
classical orbit `⟨x⟩ = √2 |α| cos(t − arg α)`, and `Δx = Δp = 1/√2`
at all times, the minimum-uncertainty product `ħ/2`. In position space it is
the ground state displaced to `(x₀, p₀) = √2 (Re α, Im α)`. Ehrenfest's
theorem makes `⟨x⟩` classical for any packet in a quadratic potential; what
singles out `|α⟩` is that its width does not breathe.

**Finite differences.** The grid Hamiltonian of
[Chapter 4](#chapter-4--square-wells-and-bound-states) replaces `p²/2` by
`(1 − cos ph)/h² = p²/2 − h²p⁴/24 + …`. To first order in `h²` the energy
shift is `−h²⟨n|p⁴|n⟩/24`, and `⟨n|p⁴|n⟩ = 3(2n² + 2n + 1)/4`, so

    E_n(h) = n + ½ − h²(2n² + 2n + 1)/32 + O(h⁴).

The levels lie below the exact ones (the scheme is not variational), and
the error grows like `n²` because higher states oscillate faster on the
same grid. Numerov's method removes the `h²` term
([computational-physics, Chapter 11](../computational-physics/THEORY.md#chapter-11--quantum-stationary-states)).

### Worked example

Truncate to `N = 10` and build `a`, `x` and `p` with `ladder_operators`
and `oscillator_xp_matrices`:

```text
  truncated to N = 10: diag [a, a†] = [ 1.  1.  1.  1.  1.  1.  1.  1.  1. -9.]
  [PASS] [a, a†] = 1 on levels 0..N-2
  [PASS] [a, a†] in the top level = −(N − 1): got -9, expected -9 (tol 1e-12)
  [PASS] Tr [a, a†] = 0 (true of every commutator of finite matrices)
  diag (x² + p²)/2 = [0.5 1.5 2.5 3.5 4.5 5.5 6.5 7.5 8.5 4.5]
  [PASS] (x² + p²)/2 is diagonal
  [PASS] levels 0..N-2 equal n + 1/2
  [PASS] top level: (N − 1)/2 instead of N − 1/2: got 4.5, expected 4.5 (tol 1e-12)
  eigenvalues of the truncated x: largest 3.4361591
  [PASS] eigenvalues of truncated x = zeros of H_N (Gauss–Hermite nodes)
  [PASS] ψ_0..ψ_5 orthonormal by quadrature (max dev < 1e-12)
  [PASS] recurrence ψ_5 = (2⁵5!√π)^(−1/2) H_5(x) e^(−x²/2)
```

The commutator fails exactly where the trace argument says it must, by
exactly `−N` on the last level, and the top "energy" is `4.5` instead of
`9.5`. The same truncated `x` is nevertheless a perfect quadrature
generator: its ten eigenvalues are the zeros of `H₁₀` to round-off.

A coherent state with `α = 2`, kept to 60 levels (the neglected tail is
below `10⁻³⁰`), evolved exactly in the number basis, and the same packet as
a wave function on the `h = 0.05` grid evolved with `evolve`:

```text
  coherent state α = 2.0: ⟨n⟩ = 4.000000, Var n = 4.000000
  [PASS] norm of the truncated coherent state: got 1, expected 1 (tol 1e-12)
  [PASS] neglected Poisson tail P(n ≥ 60) < 1e-30
  [PASS] ⟨n⟩ = |α|²: got 4, expected 4 (tol 1e-10)
  [PASS] Var n = |α|² (Poisson): got 4, expected 4 (tol 1e-10)
  [PASS] P(n) equals the Poisson pmf (scipy.stats)
     t      ⟨x⟩(t)     √2α cos t     Δx·Δp
  0.0000  +2.828427   +2.828427    0.500000
  1.0000  +1.528206   +1.528206    0.500000
  2.0000  -1.177041   -1.177041    0.500000
  3.1416  -2.828427   -2.828427    0.500000
  [PASS] ⟨x⟩(t) = √2 α cos t to 1e-12
  [PASS] Δx·Δp = 1/2 at all times to 1e-12 (minimum uncertainty)
  grid packet (h = 0.05) after t = π: ⟨x⟩ = -2.828387 (off by 4.0e-05), Δx = 0.707078 (off by -2.9e-05)
  [PASS] grid ⟨x⟩(π) = −2√2 within 1e-4: got -2.828387254, expected -2.828427125 (tol 0.0001)
  [PASS] grid Δx(π) = 1/√2 within 1e-4 (no spreading): got 0.7070777893, expected 0.7071067812 (tol 0.0001)
```

The number distribution is Poisson to round-off, the centre follows
`2√2 cos t`, and `Δx·Δp` stays at `½`. On the grid the packet arrives at
the far turning point with its width intact; the deviations of a few
times `10⁻⁵` are the `O(h²)` lattice error.

Finally, the finite-difference levels on `[−10, 10]` at `h = 0.1` and
`h = 0.05`:

```text
  FD levels on [−10, 10]:   h = 0.1         h = 0.05       ratio   predicted error at h = 0.1
    E_0:  0.49968730   0.49992186   4.002   -0.000313 (actual -0.000313)
  [PASS] E_0 error ratio when h halves (→ 4): got 4.001879115, expected 4 (tol 0.01)
  [PASS] E_0(h=0.1) − (n + 1/2) = −h²(2n² + 2n + 1)/32: got -0.0003126956797, expected -0.0003125 (tol 9.4e-07)
    E_1:  1.49843574   1.49960927   4.003   -0.001563 (actual -0.001564)
  [PASS] E_1 error ratio when h halves (→ 4): got 4.003387291, expected 4 (tol 0.01)
  [PASS] E_1(h=0.1) − (n + 1/2) = −h²(2n² + 2n + 1)/32: got -0.00156426333, expected -0.0015625 (tol 4.7e-06)
    E_2:  2.49593063   2.49898395   4.005   -0.004063 (actual -0.004069)
  [PASS] E_2 error ratio when h halves (→ 4): got 4.005074179, expected 4 (tol 0.01)
  [PASS] E_2(h=0.1) − (n + 1/2) = −h²(2n² + 2n + 1)/32: got -0.004069366521, expected -0.0040625 (tol 1.2e-05)
    E_3:  3.49216962   3.49804576   4.007   -0.007813 (actual -0.007830)
  [PASS] E_3 error ratio when h halves (→ 4): got 4.006871607, expected 4 (tol 0.01)
  [PASS] E_3(h=0.1) − (n + 1/2) = −h²(2n² + 2n + 1)/32: got -0.007830378648, expected -0.0078125 (tol 2.3e-05)
```

Halving `h` divides every error by 4.00 to 4.01, and the first-order formula
`−h²(2n² + 2n + 1)/32` predicts each error to within 0.3%; the remainder is
the `O(h⁴)` term, which also grows with `n`.

### Exercises

1. Show that the characteristic polynomial of the `N × N` truncated `x`
   obeys the Hermite recurrence, so its eigenvalues are the zeros of
   `H_N`. Find the largest one for `N = 10`.
2. Compute `⟨3|x⁴|3⟩` from truncated matrices with `N = 5` and `N = 6`,
   and compare with the exact `3(2n² + 2n + 1)/4`. Which matrix elements
   does the smaller basis lose?
3. For `α = 2`, show that `n = 3` and `n = 4` are equally probable and more
   probable than any other `n`, and give that probability.
4. Prove that no pair of finite matrices satisfies `[x, p] = iħ`. Does the
   argument forbid `[a, a†] = 1` on an infinite-dimensional space?
5. A Gaussian of width `σ ≠ 1/√2` placed in the oscillator potential has a
   classical centre but a width that oscillates. At what frequency?

<details><summary>Answers</summary>

1. Expanding `det(λ − x_N)` along the last row gives
   `D_N = λD_{N−1} − ((N−1)/2)D_{N−2}`, the recurrence of `H_N(λ)/2^N`.
   The largest node for `N = 10` is `3.436159`.
2. `13.75` with `N = 5` and `18.75` with `N = 6`, the exact value. Writing
   `⟨3|x⁴|3⟩ = Σ_m |⟨m|x²|3⟩|²` with `m = 1, 3, 5`, the `N = 5` basis loses
   `|⟨5|x²|3⟩|² = 5`.
3. `P(n)/P(n−1) = |α|²/n = 4/n`, which is 1 at `n = 4`, above 1 before and
   below 1 after. `P(3) = P(4) = 32e^(−4)/3 = 0.195367`.
4. The trace of a commutator of finite matrices is zero, the trace of
   `iħ·1` is `iħN`. In infinite dimensions `Tr AB = Tr BA` needs
   trace-class operators, which `x` and `p` are not, so there is no
   contradiction.
5. `Δx²(t)` contains `cos 2ωt`: the width breathes at `2ω`, a "squeezed"
   state.
</details>

### Test sketch

```python
a, ad = qm.ladder_operators(10)
assert np.allclose(np.diag(qm.commutator(a, ad))[:-1], 1) and np.diag(qm.commutator(a, ad))[-1] == -9
x, _ = qm.oscillator_xp_matrices(10)
assert np.allclose(np.linalg.eigvalsh(x), special.roots_hermite(10)[0])
p = abs(qm.coherent_state(2.0, 60))**2
assert np.allclose(p, stats.poisson.pmf(np.arange(60), 4.0))
e1, _ = qm.fd_oscillator_levels(199, 20.0, 4); e2, _ = qm.fd_oscillator_levels(399, 20.0, 4)
assert np.allclose((e1 - np.arange(4) - .5) / (e2 - np.arange(4) - .5), 4, atol=0.01)
```

---

## Chapter 6 — Scattering in One Dimension: Steps, Barriers and Tunneling

### Theory

A particle with `E` above the asymptotic potential is not bound; its
stationary states are plane waves that cannot be normalized, and the
physics is in ratios of **probability currents**. For `ψ = A e^(ikx)` the
current of [Chapter 2](#chapter-2--the-wave-function-and-the-schrödinger-equation),
`j = (ħ/m) Im(ψ*ψ′)`, is `ħk|A|²/m`. In a stationary state
`∂ρ/∂t = 0`, so the continuity equation makes `j` the same everywhere. With
`e^(ik₁x) + r e^(−ik₁x)` on the left and `t e^(ik₂x)` on the right,
`j_in − j_reflected = j_transmitted` reads

    R + T = 1,     R = |r|²,     T = (k₂/k₁)|t|².

The factor `k₂/k₁` is the ratio of speeds: a slower wave carries less
current at the same amplitude. Units below are `ħ = m = 1` unless SI is
stated, and every Chapter 6 function in `qm.py` takes `mass` and `hbar`
for SI work.

**The step.** For `V = V₀ θ(x)` and `E > V₀`, continuity of `ψ` and `ψ′` at
`x = 0` gives `1 + r = t` and `k₁(1 − r) = k₂t`:

    r = (k₁ − k₂)/(k₁ + k₂),      t = 2k₁/(k₁ + k₂),      T = 4k₁k₂/(k₁ + k₂)².

**Where intuition fails: `|t|² > 1`.** For a step up, `k₂ < k₁` and
`t > 1`: the wave slows down and its amplitude piles up. Forget the flux
factor and "the transmission probability" exceeds one. A classical
particle with `E > V₀` always passes; the wave partly reflects, even from
a step *down* (Exercise 1). Below the step `k₂ = iκ`, `|r| = 1`, and the
wave penetrates a depth `1/κ` while carrying no current.

**The rectangular barrier.** For `V = V₀` on `[0, a]`, four matching
conditions give

    T = [1 + V₀² sinh²(κa) / (4E(V₀ − E))]⁻¹,   κ = √(2m(V₀ − E))/ħ,   E < V₀,
    T = [1 + V₀² sin²(qa) / (4E(E − V₀))]⁻¹,    q = √(2m(E − V₀))/ħ,   E > V₀.

Above the top, `T = 1` only at the **transmission resonances**
`qa = nπ`, `E_n = V₀ + n²π²ħ²/(2ma²)`, where the waves reflected at the
two edges cancel, as in a Fabry–Pérot etalon. Below it, for `κa ≫ 1`,

    T ≈ (16E(V₀ − E)/V₀²) e^(−2κa),

the exponential sensitivity behind Gamow's (1928) theory of alpha decay
and the scanning tunneling microscope of Binnig et al. (1982).

**Transfer matrices.** For any piecewise-constant potential, write
`ψ = A_j e^(ik_j x) + B_j e^(−ik_j x)` in region `j`, with `k_j` imaginary
where `E < V_j`. Matching `ψ` and `ψ′` at each edge is a 2×2 linear map
between `(A_j, B_j)` and `(A_{j+1}, B_{j+1})`. Start from a purely outgoing
wave `(1, 0)` on the right, walk to the left, and read off
`T = (k_right/k_left)/|A₀|²` and `R = |B₀/A₀|²`.
`transfer_matrix_scattering` does this in `O(M)` for `M` edges; a smooth
potential is approximated by a staircase. Nothing in the algorithm
enforces `R + T = 1`, which makes it a test. The time-dependent view, a
wave packet that samples `T(k)` across its spectrum, is
[computational-physics, Chapter 12](../computational-physics/THEORY.md#chapter-12--quantum-dynamics-unitarity-and-transmission).

**WKB.** If `V` varies slowly on the scale `1/κ`, the forbidden-region
solutions are `κ^(−1/2) e^(±∫κ dx)`, and to leading order

    T_WKB ≈ exp(−2 ∫ κ(x) dx),   integrated between the turning points

(derived in [advanced-quantum-mechanics, Chapter 7](../advanced-quantum-mechanics/THEORY.md#chapter-7--the-wkb-approximation-and-semiclassical-physics)).
A rectangular barrier violates the premise at its edges: the exponent is
right, the prefactor `16E(V₀ − E)/V₀²` is missing, and for a thin barrier
the error is not even a constant factor. For the smooth barrier
`V₀ sech²(αx)` the exact answer is known in closed form (Landau and
Lifshitz 1977), with `ħ = m = 1`,

    T = sinh²(πk/α) / (sinh²(πk/α) + cosh²(πs)),   s = √(2V₀/α² − ¼),

and the WKB exponent integrates to `2π(√(2V₀) − k)/α`.

**Resonant tunneling.** Two barriers in series do not transmit `T₁T₂`.
Amplitudes, not probabilities, multiply, and the multiple reflections
between the barriers add in phase at the quasi-bound energies of the well
between them. For a symmetric pair `T` then reaches exactly 1, however
opaque each barrier is (Tsu and Esaki 1973).

### Worked example

The step at `E = 2V₀`, where `k₂ = k₁/√2`:

```text
  step, E = 2V0: r = 0.171573, t = 1.171573, |t|² = 1.372583
     R = 0.029437, T = (k2/k1)|t|² = 0.970563, R + T = 1.000000000000
  [PASS] T = 4k1k2/(k1 + k2)²: got 0.9705627485, expected 0.9705627485 (tol 1e-14)
  [PASS] R + T = 1: got 1, expected 1 (tol 1e-14)
  [PASS] |t|² > 1: dropping the flux factor breaks probability
```

`|t|² = 1.37` while the flux-weighted `T = 0.97`. Next the barrier
`V₀ = 1`, `a = 1`, by the closed form and by `transfer_matrix_scattering`,
the resonances of a barrier with `a = 2`, and an 11-layer stack of random
heights and widths (seed 1):

```text
  barrier V0 = 1, a = 1:     E      closed form    transfer matrix
                          0.20    0.19407250     0.19407250
                          0.50    0.41997434     0.41997434
                          0.90    0.62751221     0.62751221
                          1.50    0.80904547     0.80904547
                          2.00    0.89129722     0.89129722
                          5.00    0.99881505     0.99881505
  [PASS] transfer matrix = closed form to 1e-12 at all six energies
  [PASS] R + T = 1 to 1e-12 at all six energies
  resonances k2·a = nπ for a = 2:   E_n = V0 + n²π²/(2a²)    T
                                     2.233701             1.0000000000
  [PASS] T = 1 at resonance n = 1: got 1, expected 1 (tol 1e-12)
                                     5.934802             1.0000000000
  [PASS] T = 1 at resonance n = 2: got 1, expected 1 (tol 1e-12)
                                    12.103305             1.0000000000
  [PASS] T = 1 at resonance n = 3: got 1, expected 1 (tol 1e-12)
  random 11-layer stack (seed 1), E = 0.8: R = 0.134389, T = 0.865611
  [PASS] random stack: R + T = 1 to 1e-12
```

The two methods agree to round-off below and above the top; nothing forces
`R + T = 1` in the random stack except the physics. At `E = V₀/2`
(`κ = 1`) the exact barrier result simplifies to `1/cosh²(κa)`, and WKB's
error is easy to read:

```text
  WKB at E = V0/2:   a     exact T       exp(−2κa)     exact/WKB
                   0.5   7.864477e-01   3.678794e-01   2.1378
  [PASS] exact T = 1/cosh²(κa) at a = 0.5: got 0.786447733, expected 0.786447733 (tol 1e-14)
  [PASS] wkb_transmission on a grid = exp(−2κa) at a = 0.5: got 1.000025, expected 1 (tol 0.0001)
                   1.0   4.199743e-01   1.353353e-01   3.1032
  [PASS] exact T = 1/cosh²(κa) at a = 1.0: got 0.4199743416, expected 0.4199743416 (tol 1e-14)
  [PASS] wkb_transmission on a grid = exp(−2κa) at a = 1.0: got 0.9999900001, expected 1 (tol 0.0001)
                   2.0   7.065082e-02   1.831564e-02   3.8574
  [PASS] exact T = 1/cosh²(κa) at a = 2.0: got 0.07065082485, expected 0.07065082485 (tol 1e-14)
  [PASS] wkb_transmission on a grid = exp(−2κa) at a = 2.0: got 1.000040001, expected 1 (tol 0.0001)
                   5.0   1.815832e-04   4.539993e-05   3.9996
  [PASS] exact T = 1/cosh²(κa) at a = 5.0: got 0.0001815832309, expected 0.0001815832309 (tol 1e-14)
  [PASS] wkb_transmission on a grid = exp(−2κa) at a = 5.0: got 1.00001, expected 1 (tol 0.0001)
  [PASS] thick-barrier limit: exact/WKB → 16E(V0 − E)/V0² = 4: got 3.999636825, expected 4 (tol 0.001)
  V0 sech²(x/2), E = 0.5: exact T = 7.208327e-03, 6000-step staircase 7.208357e-03, WKB 5.488165e-03 (exact/WKB 1.3134)
  [PASS] staircase transfer matrix / exact sech² formula: got 1.000004268, expected 1 (tol 1e-05)
  [PASS] wkb_transmission / closed-form WKB exponent: got 0.9999997681, expected 1 (tol 1e-06)
  exact/WKB at E = 0.1, 0.3, 0.5: 1.3134, 1.3223, 1.3134; exp(pi alpha/(4 sqrt(2 V0))) = 1.3201
  [PASS] exact/WKB within 0.01 of exp(pi alpha/(4 sqrt(2 V0))) at E = 0.1, 0.3, 0.5
```

At `a = 0.5` WKB underestimates by a factor 2.1; for thick barriers the
ratio tends to the missing prefactor, 4. For the smooth `sech²` barrier of
the same height the 6000-step staircase reproduces the exact formula to
`4×10⁻⁶`, and WKB is off by a factor 1.31 even though the barrier is
smooth. The factor hardly depends on `E`: it is
`≈ exp(πα/(4√(2V₀))) = 1.32`, from the `−¼` in `s`, and goes to 1 only
when `α ≪ √(2mV₀)/ħ = 1.41`. Two barriers of width 2 with a gap of 3, and
the SI numbers:

```text
  double barrier: first resonance E = 0.244935, T = 1.00000000; one barrier alone T = 0.021544
  [PASS] symmetric double barrier: T = 1 at resonance: got 1, expected 1 (tol 1e-08)
  [PASS] two barriers transmit more than one, at resonance
  electron, E = 1 eV, V0 = 2 eV, a = 0.5 nm: κ = 5.1232 /nm, T = 0.023547
  [PASS] T = 1/cosh²(κa) in SI: got 0.02354711984, expected 0.02354711984 (tol 1e-12)
  STM gap, work function 4.5 eV: κ = 10.8679 /nm, current falls by e^(2κ·1 Å) = 8.790 per ångström
  [PASS] κ = √(φ/(Ry·a0²)) in 1/Å: got 1.086787885, expected 1.086787885 (tol 1e-09)
```

At the first resonance two barriers that each pass 2.2% transmit
everything. An electron at half a 2 eV barrier height crosses 0.5 nm with
probability 2.4%, and with a 4.5 eV work function the tunneling current of
an STM drops by a factor 8.8 for each ångström of extra gap.

### Exercises

1. A particle with energy `E` meets a step *down* to `V₀ = −3E`. Find `R`.
   What does classical mechanics predict?
2. Derive the `E → V₀` limit of the barrier transmission from either side,
   and evaluate it for `V₀ = 1`, `a = 1` (`ħ = m = 1`).
3. In the STM estimate, by what factor does the current grow when the tip
   approaches by 0.5 Å?
4. Make the double barrier asymmetric (widths 2 and 2.5). Why can the peak
   transmission no longer reach 1?

<details><summary>Answers</summary>

1. `k₂ = 2k₁`, so `R = ((1 − 2)/(1 + 2))² = 1/9 = 0.111111`; classically
   `R = 0`.
2. As `E → V₀`, `sinh²(κa)/(V₀ − E)` and `sin²(qa)/(E − V₀)` both tend to
   `2ma²/ħ²`, so `T → 1/(1 + mV₀a²/(2ħ²))`, which is `2/3 = 0.666667` here.
   `transfer_matrix_scattering` at `E = V₀ + 10⁻⁷` agrees to `4×10⁻⁸`.
3. `e^(2κ·0.5 Å) = 2.965`, the square root of the factor per ångström.
4. In the Fabry–Pérot picture the peak is `4T₁T₂/(T₁ + T₂)²` to leading
   order, which equals 1 only for `T₁ = T₂`.
</details>

### Test sketch

```python
R, T = qm.step_coefficients(2.0, 1.0); assert abs(R + T - 1) < 1e-14
for E in (0.2, 0.5, 2.0):
    assert abs(qm.transfer_matrix_scattering(E, [0, 1], [0, 1, 0])[1] - qm.barrier_transmission(E, 1, 1)) < 1e-12
assert abs(qm.transfer_matrix_scattering(1 + np.pi**2 / 8, [0, 2], [0, 1, 0])[1] - 1) < 1e-12
rng = np.random.default_rng(1); edges = np.cumsum(rng.uniform(.2, 1, 12))
assert abs(sum(qm.transfer_matrix_scattering(.8, edges, np.r_[0, rng.uniform(-1, 2, 11), .3])) - 1) < 1e-12
assert abs(qm.barrier_transmission(0.5, 1, 5) / np.exp(-10) - 4) < 1e-3
```

---

## Chapter 7 — Dirac Notation and Two-Level Systems

### Theory

**Kets and bras.** A state is a vector `|ψ⟩` in a complex vector space with
inner product `⟨φ|ψ⟩`, linear in the second slot and conjugate
symmetric, `⟨φ|ψ⟩ = ⟨ψ|φ⟩*` (hence antilinear in the first). The bra
`⟨φ|` is the linear map `|ψ⟩ ↦ ⟨φ|ψ⟩`; in
components it is the conjugate transpose of the column `|φ⟩` (Dirac 1939).
In an orthonormal basis `{|n⟩}`, `|ψ⟩ = Σ_n |n⟩⟨n|ψ⟩` for every `|ψ⟩`,
which is the **completeness relation**

    Σ_n |n⟩⟨n| = 1.

The wave function of Chapter 2 is the component `ψ(x) = ⟨x|ψ⟩` in the
continuous basis of position eigenstates, with `∫|x⟩⟨x| dx = 1`; the
momentum wave function of
[Chapter 3](#chapter-3--observables-operators-and-uncertainty) is
`⟨p|ψ⟩`, and `⟨x|p⟩ = e^(ipx/ħ)/√(2πħ)` makes the change of basis a Fourier
transform. An operator has matrix elements `A_mn = ⟨m|A|n⟩`, and inserting
`1` between factors turns operator algebra into matrix algebra. Changing to
another orthonormal basis `{|n′⟩}` uses the unitary matrix
`S_mn = ⟨m′|n⟩`: components transform as `ψ′ = Sψ`, operators as
`A′ = SAS†`.

**Hermitian and unitary operators.** `A = A†` has real eigenvalues and
orthogonal eigenvectors (`⟨m|A|n⟩` computed both ways gives
`(a_n − a_m*)⟨m|n⟩ = 0`). The **spectral theorem** says these
eigenvectors form a basis:

    A = Σ_n a_n |n⟩⟨n|,      f(A) = Σ_n f(a_n) |n⟩⟨n|.

`U†U = 1` preserves inner products, hence probabilities. For a
time-independent `H` the Schrödinger equation `iħ ∂_t|ψ⟩ = H|ψ⟩` is solved
by

    U(t) = e^(−iHt/ħ) = Σ_n e^(−iE_n t/ħ) |n⟩⟨n|,

unitary because the `E_n` are real, with `U(t₁)U(t₂) = U(t₁ + t₂)`.
`unitary_propagator` builds `U` from the eigendecomposition, like the core's
`evolve`; `scipy.linalg.expm` (Padé approximation with scaling and squaring)
is an independent route. The eigenvalue algorithms themselves are in
[computational-physics, Chapter 2](../computational-physics/THEORY.md#chapter-2--linear-algebra-axb-and-eigenvalues).

**The driven two-level system.** Two levels `|g⟩`, `|e⟩` separated by
`ħω₀` and driven by a field at `ω`: the lab-frame coupling is
`ħΩ cos ωt (|g⟩⟨e| + |e⟩⟨g|)`, with amplitude `ħΩ` (the Rabi frequency
`Ω`), detuning `Δ = ω − ω₀`. In the frame rotating with the field, and
dropping the terms that oscillate at `2ω` (the rotating-wave approximation,
good for `Ω, |Δ| ≪ ω`),

    H = (ħ/2)(Ω σ_x + Δ σ_z) = (ħW/2) n̂·σ,    W = √(Ω² + Δ²),   n̂ = (Ω, 0, Δ)/W,

in the basis (`|g⟩`, `|e⟩`), where `σ_z|g⟩ = |g⟩`.

Since `(n̂·σ)² = 1`, its eigenvalues are `±1` and the spectral theorem gives
`U(t) = cos(Wt/2) − i sin(Wt/2) n̂·σ`. Then
`⟨e|U|g⟩ = −i(Ω/W) sin(Wt/2)`, which is Rabi's (1937) formula

    P_e(t) = Ω²/(Ω² + Δ²) · sin²(√(Ω² + Δ²) t/2).

On resonance a **π pulse**, `Ωt = π`, inverts the population completely.
Off resonance the oscillation is faster, at the generalized Rabi frequency
`W`, and never complete: `P_max = Ω²/(Ω² + Δ²)`.

**Avoided crossings.** For `H(ε) = [[ε/2, V], [V, −ε/2]]` the uncoupled
("diabatic") levels `±ε/2` cross at `ε = 0`, but the eigenvalues
`±√(ε²/4 + |V|²)` never meet: the gap `√(ε² + 4|V|²)` has its minimum `2|V|`
at the crossing, and far from it the eigenvectors return to the bare
states. This is level repulsion. For a real symmetric matrix a true crossing
needs two conditions, `ε = 0` and `V = 0`, so it is not generic when only
one parameter is varied (von Neumann and Wigner 1929). Sweeping `ε` through
the crossing at a finite rate gives the Landau–Zener problem of
[advanced-quantum-mechanics, Chapter 5](../advanced-quantum-mechanics/THEORY.md#chapter-5--adiabatic-evolution-and-geometric-phases).

**Where the naive approach fails: eigenvectors have no phase.** If
`H|v⟩ = E|v⟩`, so does `e^(iφ)|v⟩`; a solver returns one member of the ray,
by a convention of its own. Two solvers, or the same solver after a
library upgrade, can return columns that differ by arbitrary phases, and a
test comparing raw eigenvectors then fails for no physical reason.
Compare gauge-invariant quantities, such as `|⟨u|v⟩|`, projectors `|v⟩⟨v|`
and expectation values, or fix the gauge first: `fix_eigenvector_gauge`
makes the largest component of each column real and positive. For a
degenerate eigenvalue even that is not enough: only the projector onto the
eigenspace is defined.

### Worked example

A random 6×6 Hermitian matrix (seed 7): the spectral theorem, and `U(t)`
two ways.

```text
  random Hermitian 6×6 (seed 7): eigenvalues [-3.7781 -2.3690 -0.1787  0.9220  2.2881  3.3366]
  [PASS] completeness: Σ|n⟩⟨n| = 1 to 1e-13
  [PASS] spectral theorem: Σ E_n|n⟩⟨n| = H to 1e-13
  [PASS] U(2.5) from the eigendecomposition = scipy expm(−iHt) to 1e-12
  [PASS] U†U = 1 to 1e-13
  [PASS] U(1)U(1.5) = U(2.5) to 1e-12
  [PASS] core evolve(H, ψ, t) = U(t)ψ to 1e-12
```

The Rabi problem with `Ω = 1`, `Δ = 0.5` (`ħ = 1`, times in `1/Ω`),
evolved numerically with `evolve` and compared with the formula at 401
times:

```text
  Rabi, Ω = 1.0, Δ = 0.5: generalized frequency √(Ω²+Δ²) = 1.118034, P_max = Ω²/(Ω²+Δ²) = 0.8000 at t = π/√(Ω²+Δ²) = 2.809926
  [PASS] numerical evolution = Rabi formula on 401 times to 1e-12
  [PASS] evolved P at t = π/√(Ω²+Δ²) = Ω²/(Ω²+Δ²): got 0.8, expected 0.8 (tol 1e-12)
  on resonance, a π pulse (Ωt = π): P = 1.000000000000
  [PASS] π pulse on resonance gives full inversion: got 1, expected 1 (tol 1e-12)
```

Detuned by half the Rabi frequency, the drive transfers at most 80% of
the population and cycles at `1.118Ω` instead of `Ω`. The numerical curve
matches the formula at all 401 times to round-off, which tests the
rotating-frame Hamiltonian and `evolve` together.

The avoided crossing with `V = 0.3`, scanned over 4001 values of `ε`:

```text
  avoided crossing, V = 0.3: minimum gap 0.600000 at ε = 0; gap at ε = ±2: 2.088061
  [PASS] minimum gap = 2|V|: got 0.6, expected 0.6 (tol 1e-12)
  [PASS] the minimum sits at ε = 0
  [PASS] closed-form E₊ − E₋ = numerical gap on all 4001 points
  [PASS] far from the crossing the gap → |ε| (√(4 + 4·0.09) at ε = 2): got 2.088061302, expected 2.088061302 (tol 1e-12)
  [PASS] at ε = 2 the gap is within 5% of the diabatic |ε|
```

The minimum gap is `2|V|` exactly, and at `ε = 2` the gap is already
within 5% of the diabatic `|ε|`.

Finally, `scipy.linalg.eigh` against `numpy.linalg.eig` on the same
matrix. The raw columns may differ by solver-dependent phases, so they are
not compared, but every gauge-invariant comparison agrees, and so do the
columns once the gauge is fixed:

```text
  [PASS] eigh and eig give the same rays: |⟨v_eigh|v_eig⟩| = 1 for every column
  [PASS] projectors |v⟩⟨v| agree to 1e-12 (gauge invariant)
  [PASS] after fix_eigenvector_gauge the vectors agree to 1e-12
```

### Exercises

1. Show that `det U(t) = e^(−i Tr H t/ħ)` and that `U(t)` is unitary for
   every real `t`. What goes wrong if `H` has a complex eigenvalue?
2. For `Δ = Ω = 1`, find the largest excited-state probability and the
   first time it is reached.
3. For `H(ε)` at `ε = 2V`, what is the weight of the lower eigenstate on
   the diabatic state `|2⟩`?
4. A resonant drive with `Ω/2π = 1 MHz`: how long is a π pulse? Check by
   evolving in SI units.

<details><summary>Answers</summary>

1. In the eigenbasis `U` is diagonal with entries `e^(−iE_n t/ħ)`, whose
   product is `e^(−i Σ E_n t/ħ)`. A complex `E_n` gives a factor of
   modulus `e^(Im E_n t/ħ) ≠ 1`, and the norm grows or decays.
2. `P_max = Ω²/(Ω² + Δ²) = 0.5` at `t = π/√2 = 2.221441`.
3. `(1 + ε/√(ε² + 4V²))/2 = (1 + 1/√2)/2 = 0.853553`.
4. `t = π/Ω = 0.500 μs`; `evolve` with `hbar = HBAR` gives `P = 1` to
   `10⁻¹²`.
</details>

### Test sketch

```python
H = qm.random_hermitian(6, seed=7)
U = qm.unitary_propagator(H, 2.5)
assert np.allclose(U, linalg.expm(-2.5j * H), atol=1e-12)
assert np.allclose(qm.dagger(U) @ U, np.eye(6), atol=1e-13)
t = np.linspace(0, 20, 401); Hr = qm.rabi_hamiltonian(1.0, 0.5)
P = [abs(qm.evolve(Hr, np.array([1, 0j]), s)[1])**2 for s in t]
assert np.allclose(P, qm.rabi_probability(t, 1.0, 0.5), atol=1e-12)
v1 = linalg.eigh(H)[1]; w, v2 = np.linalg.eig(H); v2 = v2[:, np.argsort(w.real)]
assert np.allclose(qm.fix_eigenvector_gauge(v1), qm.fix_eigenvector_gauge(v2), atol=1e-12)
```

---

## Chapter 8 — Spin One-Half

### Theory

**Stern–Gerlach.** A neutral atom with magnetic moment `μ` in a field
gradient feels `F_z = μ_z ∂B_z/∂z`. Classically `μ_z` takes every value
between `−|μ|` and `|μ|`, and a beam of silver atoms should smear into a
band. Gerlach and Stern (1922) saw two spots. The moment comes from an
intrinsic angular momentum, the electron's spin (Uhlenbeck and Goudsmit
1925), whose component along any axis takes only the values `±ħ/2`. The
state space is `ℂ²`, with basis `|↑⟩`, `|↓⟩` along `z`, and the spin
operators are `S = (ħ/2)σ` with the Pauli (1927) matrices of `qm.py`.

**Pauli algebra.** Direct multiplication gives

    σ_i σ_j = δ_ij 1 + i ε_ijk σ_k,

so `σ_i² = 1`, distinct Pauli matrices anticommute, and
`[S_i, S_j] = iħ ε_ijk S_k`: spin obeys the angular-momentum algebra of
[Chapter 9](#chapter-9--angular-momentum-in-three-dimensions), with
`S² = (3/4)ħ² = s(s + 1)ħ²` for `s = ½`. Contracting with two vectors,
`(a·σ)(b·σ) = (a·b) 1 + i σ·(a × b)`; in particular `(n̂·σ)² = 1` for a unit
vector, so `n̂·σ` has eigenvalues `±1` and `S·n̂` has `±ħ/2` along every
axis.

**The Bloch sphere.** Up to an overall phase, every normalized spinor is

    |n̂+⟩ = cos(θ/2) |↑⟩ + e^(iφ) sin(θ/2) |↓⟩,

the `+1` eigenvector of `n̂·σ` with `n̂ = (sin θ cos φ, sin θ sin φ, cos θ)`,
and its Bloch vector `⟨σ⟩` is `n̂` itself. A state prepared along `n̂` and
analyzed along an axis at angle `Θ` to it gives `+` with probability
`cos²(Θ/2)`. Orthogonal spinors are *antipodal* points: the half-angles
map `180°` on the sphere to `90°` in Hilbert space. The projector onto
the `+` outcome is `(1 + n̂·σ)/2`; mixtures fill the inside of the ball,
`ρ = (1 + r·σ)/2` with `|r| ≤ 1`
([advanced-quantum-mechanics, Chapter 1](../advanced-quantum-mechanics/THEORY.md#chapter-1--density-operators-and-the-structure-of-quantum-theory)).

**Sequential Stern–Gerlach.** Prepare `+z`, pass the `+x` output of an
`x` analyzer, then measure `z`. The `x` filter passes `½`, and the
`+x` state then splits `½ : ½` along `z`, so `¼` of the original beam comes out
`−z` although none entered that way. Measuring `S_x` erased what was known
about `S_z`: they are incompatible observables (Chapter 3), and the
Born-rule probabilities multiply along the chain.

**Larmor precession.** A moment `μ = γS` in a field `B ẑ` has
`H = −γB S_z = ω₀S_z` with `ω₀ = −γB`. The propagator `e^(−iω₀tS_z/ħ)` is a
rotation about `z` by the angle `ω₀t`, and the Bloch vector precesses at
`|γ|B`. In general a rotation by `ϑ` about `n̂` is

    R(ϑ, n̂) = e^(−iϑ n̂·σ/2) = cos(ϑ/2) 1 − i sin(ϑ/2) n̂·σ,

by the spectral theorem of
[Chapter 7](#chapter-7--dirac-notation-and-two-level-systems). With
`γ = gμ/ħ` (negative for the electron), `|γ|/2π` is `≈ 28.0 GHz/T` for the
electron (`g = −2.0023`, Bohr magneton `μ_B`), the scale of electron spin
resonance, and `42.58 MHz/T` for the proton (`g = 5.5857`, nuclear
magneton `μ_N`), the scale of NMR and MRI; `gyromagnetic_ratio` returns
`|γ|`. The ratio, `≈ 658`, is `(|g_e|/g_p)(m_p/m_e)`. That the
electron's `g` is 2 and not 1 is explained by the Dirac equation
([advanced-quantum-mechanics, Chapter 12](../advanced-quantum-mechanics/THEORY.md#chapter-12--relativistic-quantum-mechanics-kleingordon-and-dirac));
the Zeeman effect in atoms is in
[advanced-quantum-mechanics, Chapter 9](../advanced-quantum-mechanics/THEORY.md#chapter-9--atomic-structure-fine-structure-zeeman-and-hyperfine-effects).

**Where intuition fails: a spinor is not a vector.** At `ϑ = 2π` the
formula gives `R = cos π · 1 = −1`. Every observable, including the Bloch
vector, returns to itself after one turn, but the state vector changes
sign, and only a `4π` rotation restores it. The sign is invisible for an
isolated spin but measurable against an unrotated reference: neutron
interferometers in which one beam precesses in a field showed the `4π`
periodicity directly (Rauch et al. 1975; Werner et al. 1975).

### Worked example

The algebra, checked on all nine products and with the spin operators:

```text
  max |σᵢσⱼ − δᵢⱼ − iεᵢⱼₖσₖ| over the 9 products: 0.0e+00
  [PASS] Pauli product rule holds exactly
  [PASS] [S_x, S_y] = iħS_z (ħ = 1), exactly
  [PASS] S² = (3/4)ħ² · 1, exactly
```

The products hold *exactly*: all entries are `0`, `±1` and `±i`, so
floating point makes no error. A state on the Bloch sphere and the
three-magnet experiment, with `spin_state`, `bloch_vector` and
`spin_projector`:

```text
  |n+⟩ at θ = 60°: P(S_z = +ħ/2) = 0.750000; Bloch vector [0.797662 0.337246 0.500000]
  [PASS] P(+z) = cos²(θ/2): got 0.75, expected 0.75 (tol 1e-14)
  [PASS] n̂·σ |n+⟩ = +|n+⟩
  [PASS] Bloch vector of |n+⟩ is n̂
  z+ → x filter passes 0.5000; then z: +z 0.2500, −z 0.2500 of the original beam
  [PASS] fraction through the x filter = 1/2: got 0.5, expected 0.5 (tol 1e-14)
  [PASS] fraction ending as −z = ½·½: got 0.25, expected 0.25 (tol 1e-14)
  [PASS] without the x filter, −z fraction = 0 (to 1e-30)
```

Rotations from `spin_rotation` against `scipy.linalg.expm`, then Larmor
precession of `|+x⟩` under `H = ωS_z` with `ω = 2π` (period `T = 1`),
evolved with `evolve`:

```text
  rotation about (1,1,0)/√2:   angle   R₀₀ = cos(angle/2)
                              0.5π     +0.707107
  [PASS] R(0.5π) = expm(−i angle n̂·σ/2) to 1e-14
  [PASS] R(0.5π)₀₀ = cos(angle/2): got 0.7071067812, expected 0.7071067812 (tol 1e-14)
                              2.0π     -1.000000
  [PASS] R(2.0π) = expm(−i angle n̂·σ/2) to 1e-14
  [PASS] R(2.0π)₀₀ = cos(angle/2): got -1, expected -1 (tol 1e-14)
                              4.0π     +1.000000
  [PASS] R(4.0π) = expm(−i angle n̂·σ/2) to 1e-14
  [PASS] R(4.0π)₀₀ = cos(angle/2): got 1, expected 1 (tol 1e-14)
  [PASS] R(2π) = −1 to 1e-15
  [PASS] R_y(θ)|+z⟩ = |n̂(θ, 0)+⟩
  [PASS] ⟨σ⟩(t) = (cos ωt, sin ωt, 0) to 1e-13
  after one Larmor period: Bloch vector back to (1, 0, 0), state ratio ψ(T)/ψ(0) = [-1.000000 -1.000000]
  [PASS] Bloch vector at t = T is (1, 0, 0) to 1e-13
  [PASS] ψ(T) = −ψ(0) after one full precession
  [PASS] ψ(2T) = +ψ(0) after two
```

The Bloch vector completes its circle at `t = T`, but every component of
the state has turned into its negative; at `2T` it is back. Finally, the
gyromagnetic ratios from the CODATA 2022 `g`-factors and magnetons,
compared with CODATA's own listed values:

```text
  electron: g = -2.00231930, γ/2π = 28.024951 GHz/T; at 0.35 T: 9.8087 GHz
  proton:   g = 5.58569469, γ/2π = 42.57748 MHz/T; at 3 T: 127.732 MHz
  γ_e/γ_p = 658.211
  [PASS] electron γ/2π vs CODATA listed value (MHz/T): got 28024.95139, expected 28024.95139 (tol 0.0001)
  [PASS] proton γ/2π vs CODATA listed value (MHz/T): got 42.57747846, expected 42.57747846 (tol 1e-07)
  [PASS] γ_e/γ_p vs CODATA γ_e/γ_p (listed ratios): got 658.2106879, expected 658.2106879 (tol 1e-05)
```

An ESR spectrometer at 0.35 T works near 9.8 GHz (X band), and a 3 T MRI
scanner near 127.7 MHz.

### Exercises

1. A spin prepared along `+z` is analyzed along an axis at 120° to `z`.
   What is the probability of `+`?
2. Take a `+z` beam through `N` filters whose axes step in equal angles
   from `z` to `−z` in the `xz` plane, keeping the `+` output each time.
   What fraction comes out of the last one? Evaluate for `N = 9` and the
   limit `N → ∞`. What does the beam give with no intermediate filters?
3. In a 10 mT field, how long does a neutron's spin take to precess by
   `2π`, and by `4π`?
4. Prove `(a·σ)(b·σ) = (a·b) 1 + iσ·(a × b)` from the product rule, and
   use it to show that `R(ϑ₁, n̂)R(ϑ₂, n̂) = R(ϑ₁ + ϑ₂, n̂)`.

<details><summary>Answers</summary>

1. `cos²(60°) = 0.250000`.
2. Each step passes `cos²(π/(2N))`, so the total is `cos^(2N)(π/(2N))`:
   `0.759148` for `N = 9`, tending to 1 because
   `cos^(2N)(π/(2N)) ≈ 1 − π²/(4N)`. With no intermediate filters the `−z`
   output of a `+z` beam is exactly zero.
3. `γ_n/2π = 29.1647 MHz/T`, so `2π` takes `3.4288 μs` and `4π` takes
   `6.8576 μs`.
4. Expand `a_i b_j σ_i σ_j` with the product rule. For a common axis the
   cross product vanishes and `(n̂·σ)² = 1`, so the cosines and sines
   combine by the angle-addition formulas.
</details>

### Test sketch

```python
eps = np.zeros((3, 3, 3)); eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1; eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1
th, ph = 1.1, 0.7
for i in range(3):
    for j in range(3):
        assert np.array_equal(qm.PAULI[i] @ qm.PAULI[j], (i == j) * qm.SIGMA_0 + 1j * sum(eps[i, j, k] * qm.PAULI[k] for k in range(3)))
assert np.allclose(qm.bloch_vector(qm.spin_state(th, ph)), [np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)])
assert np.allclose(qm.spin_rotation(2 * np.pi, [1, 1, 0]), -np.eye(2), atol=1e-15)
psi = qm.spin_state(np.pi / 2, 0); assert np.allclose(qm.evolve(2 * np.pi * qm.spin_operators()[2], psi, 1.0), -psi)
assert abs(qm.larmor_frequency(qm.gyromagnetic_ratio(5.5856946893, qm.MU_N), 1.0) / 1e6 - 42.577478) < 1e-5
```

---

## Chapter 9 — Angular Momentum in Three Dimensions

### Theory

**The algebra.** Orbital angular momentum `L = r × p` inherits its
commutators from `[x_i, p_j] = iħδ_ij` ([Chapter 3](#chapter-3--observables-operators-and-uncertainty)):

    [L_i, L_j] = iħ ε_ijk L_k,      [L², L_i] = 0.

Any three Hermitian operators that obey these relations are called an
angular momentum `J`: orbital `L`, the spin `S` of
[Chapter 8](#chapter-8--spin-one-half), or a sum of the two. Everything
below follows from the commutators alone. `J²` commutes with every
component, but the components do not commute with each other, so the
largest set of compatible observables is `{J², J_z}`, with simultaneous
eigenstates `|j, m⟩`.

**Ladder operators.** Define `J± = J_x ± iJ_y`. Then `[J_z, J±] = ±ħJ±`,
so `J±|j, m⟩` is again an eigenvector of `J_z`, with eigenvalue
`(m ± 1)ħ`. This is how `a†` raised the oscillator energy in
[Chapter 5](#chapter-5--the-harmonic-oscillator). Write the `J²`
eigenvalue as `j(j + 1)ħ²`. Since `J∓J± = J² − J_z² ∓ ħJ_z`, the squared
norm of the raised state is

    ‖J±|j, m⟩‖² = ħ² [j(j + 1) − m(m ± 1)] ≥ 0.

So `m` is bounded and the ladder must stop: `J₊|j, m_max⟩ = 0` forces
`m_max = j`, and likewise `m_min = −j`. The two ends are an integer number
of steps apart, so `2j` is an integer. Hence `j = 0, ½, 1, 3/2, …`,
`m = −j, …, j`, and

    J²|j, m⟩ = j(j + 1)ħ² |j, m⟩,        J_z|j, m⟩ = mħ |j, m⟩,
    J±|j, m⟩ = ħ √(j(j + 1) − m(m ± 1)) |j, m ± 1⟩,

where the phase of `J±` is chosen real and positive (Condon & Shortley
1935). These three lines are a recipe for matrices.
`angular_momentum_ladders(j)` fills the superdiagonal of `J₊`, and
`J_x = (J₊ + J₋)/2`, `J_y = (J₊ − J₋)/(2i)`. For `j = ½` the result is
`σ/2`.

**Orbital angular momentum.** In spherical coordinates `L_z = −iħ ∂_φ`, and

    L² = −ħ² [ (1/sin θ) ∂_θ(sin θ ∂_θ) + (1/sin²θ) ∂_φ² ],
    L± = ħ e^{±iφ} (±∂_θ + i cot θ ∂_φ).

The eigenfunctions are the spherical harmonics
`Y_l^m(θ, φ) ∝ P_l^m(cos θ) e^{imφ}`, orthonormal on the sphere:
`∫ Y_l^m* Y_l′^m′ dΩ = δ_ll′ δ_mm′`. The wave function must be
single-valued in `φ`, so `m` must be an integer, and with it `l`.
Half-integer `j` occurs only for spin. SciPy provides the harmonics as
`scipy.special.sph_harm_y(l, m, θ, φ)`: degree first, then the polar
angle `θ`. The older `sph_harm(m, l, φ, θ)` swapped both pairs. It is gone
from SciPy 1.17, but code ported from it with the old argument order
still runs and silently returns a different function (or zero, when the
swapped `m` exceeds `l`: `l = 1, m = 3` does not exist). The course wraps the
new call as `spherical_harmonic(l, m, θ, φ)`.

**Separation in three dimensions.** For a central potential `V(r)` the
Laplacian splits as `∇² = (1/r) ∂_r² (r ·) − L²/(ħ²r²)`. With
`ψ = R(r) Y_l^m(θ, φ)` and `u = rR`,

    −(ħ²/2m) u″ + [V(r) + l(l + 1)ħ²/(2mr²)] u = E u,      u(0) = 0.

This is the one-dimensional problem of
[Chapter 4](#chapter-4--square-wells-and-bound-states) on a half-line,
with a wall at `r = 0` and an added centrifugal barrier
`l(l + 1)ħ²/(2mr²)`. The same finite-difference Hamiltonian therefore
applies (`radial_levels_uniform`). `m` does not enter, so every level is
at least `(2l + 1)`-fold degenerate. For the isotropic oscillator
`V = mω²r²/2` the levels are `E = ħω(2n_r + l + 3/2)`, with `n_r` the
number of radial nodes. Levels with the same `N = 2n_r + l` coincide even
for different `l`, so level `N` has degeneracy `(N + 1)(N + 2)/2`, more
than rotation symmetry requires. The extra degeneracy comes from a larger
hidden symmetry (SU(3)).

**Where intuition fails: the vector model.** The textbook picture draws
`L` as an arrow of length `√(l(l + 1)) ħ` that precesses on a cone about
`z`. The part of this picture that holds is one inequality. Even for
`m = l`,

    ⟨L_x²⟩ + ⟨L_y²⟩ = (l(l + 1) − m²) ħ² > 0,

so `L` can never point along `z`: the smallest cone angle is
`arccos(l/√(l(l + 1)))`. The arrow itself does not exist. In `|l, m⟩`,
`L_x` has no value. A measurement returns one of `−l … l` (`L_x` has the
same spectrum as `L_z`), with `⟨L_x⟩ = 0` and
`ΔL_x = ħ √((l(l + 1) − m²)/2)`. Robertson's inequality from
[Chapter 3](#chapter-3--observables-operators-and-uncertainty), with
`[L_x, L_y] = iħL_z`, gives `ΔL_x ΔL_y ≥ ħ|⟨L_z⟩|/2`. The state `|l, l⟩`
saturates it: it is the minimum-uncertainty state of rotations, as the
coherent state is for the oscillator. The cone angle shrinks only like
`1/√l`, so the classical limit is approached slowly.
[Chapter 3 of the sequel](../advanced-quantum-mechanics/THEORY.md#chapter-3--adding-angular-momenta-clebschgordan-and-wignereckart)
adds two such vectors.

### Worked example

The matrices for `j = 1, 3/2, 2` satisfy the algebra to round-off,
`J²` is exactly `j(j + 1)` times the identity, and the rotated component
`J_x` has the same spectrum as `J_z`:

```text
angular-momentum matrices (units of hbar), basis m = j..-j:
  j =   1: dim 3, J^2 eigenvalues 2.000000..2.000000, J_x spectrum +1.0000 +0.0000 -1.0000
  [PASS] j = 1: [J_i, J_j] = i eps_ijk J_k to 1e-13
  [PASS] j = 1: J^2 = j(j+1) = 2 times the identity
  [PASS] j = 1: J_x has the J_z spectrum j..-j (rotational symmetry)
  j = 3/2: dim 4, J^2 eigenvalues 3.750000..3.750000, J_x spectrum +1.5000 +0.5000 -0.5000 -1.5000
  [PASS] j = 3/2: [J_i, J_j] = i eps_ijk J_k to 1e-13
  [PASS] j = 3/2: J^2 = j(j+1) = 3.75 times the identity
  [PASS] j = 3/2: J_x has the J_z spectrum j..-j (rotational symmetry)
  j =   2: dim 5, J^2 eigenvalues 6.000000..6.000000, J_x spectrum +2.0000 +1.0000 +0.0000 -1.0000 -2.0000
  [PASS] j = 2: [J_i, J_j] = i eps_ijk J_k to 1e-13
  [PASS] j = 2: J^2 = j(j+1) = 6 times the identity
  [PASS] j = 2: J_x has the J_z spectrum j..-j (rotational symmetry)
  [PASS] j = 1/2: (J_x, J_y, J_z) = sigma/2 (Chapter 8's Pauli matrices)
```

Next come the functions. The overlap matrix of all 25 harmonics with
`l ≤ 4` is computed by Gauss–Legendre quadrature in `cos θ` and the
trapezoid rule in `φ`. Both rules are exact here: `n` Gauss points
integrate polynomials of degree `2n − 1`, and `N` equally spaced points
integrate `e^{ikφ}` exactly for `|k| < N`. So 6 × 10 points give the
identity to round-off (5 × 9 is the minimum: degree 8 in `cos θ`,
`|k| ≤ 8`). Applying the differential `L₊` to `Y_2^0` by
central differences gives `√6 Y_2^1`, the matrix element
`⟨2, 1|J₊|2, 0⟩` of the abstract algebra, including the Condon–Shortley
sign:

```text
spherical harmonics l <= 4: 25 functions, quadrature 6 x 10 points, max |G - I| below 1e-13
  [PASS] (lmax + 1)^2 = 25 harmonics for lmax = 4
  [PASS] int Y*_lm Y_l'm' dOmega = delta (Gauss-Legendre x trapezoid, exact)
  [PASS] Y_1^0(0.7, 1.9) = sqrt(3/4pi) cos(theta): got 0.3737038139, expected 0.3737038139 (tol 1e-14)
  [PASS] Y_1^1 = -sqrt(3/8pi) sin(theta) e^{i phi} (Condon-Shortley sign)
L+ Y_2^0 / Y_2^1 by finite differences: 2.44948974 (matrix element <2,1|L+|2,0> = 2.44948974)
  [PASS] differential L+ Y_2^0 = sqrt(6) Y_2^1: got 2.449489743, expected 2.449489743 (tol 1e-08)
  [PASS] the matrix element agrees: <2,1|J+|2,0> = sqrt(6)
```

The radial equation with the centrifugal term, for the 3D oscillator on
the same finite-difference grid as Chapter 4, reproduces
`2n_r + l + 3/2` to `O(h²)`. The `l = 0` and `l = 2` levels at `E = 7/2`
agree up to the discretization error:

```text
3D oscillator V = r^2/2 (hbar = m = omega = 1), radial FD, r_max = 10, n = 1500:
  l = 0: 1.499993  3.499965  5.499915   exact 1.5  3.5  5.5
  [PASS] l = 0: E = 2 n_r + l + 3/2 to 1e-4 (h = 0.00666)
  l = 1: 2.499991  4.499964  6.499915   exact 2.5  4.5  6.5
  [PASS] l = 1: E = 2 n_r + l + 3/2 to 1e-4 (h = 0.00666)
  l = 2: 3.499993  5.499968  7.499922   exact 3.5  5.5  7.5
  [PASS] l = 2: E = 2 n_r + l + 3/2 to 1e-4 (h = 0.00666)
  accidental degeneracy N = 2: E(n_r=1, l=0) - E(n_r=0, l=2) = -2.8e-05
  [PASS] l = 0 and l = 2 agree at E = 7/2 to the O(h^2) discretization error
```

Finally, the vector model. The cone angle falls from 45° at `l = 1` to
17.5° at `l = 10`, while `ΔL_x` grows like `√(l/2)`. The product
`ΔL_x ΔL_y` equals Robertson's bound `lħ²/2` exactly:

```text
vector model: L can never point along z
  l =  1, m = l: cone angle 45.00 deg, Delta L_x = 0.7071 hbar, Delta L_x Delta L_y = 0.5000 hbar^2
  [PASS] l = 1: cone angle arccos(l/sqrt(l(l+1))): got 45, expected 45 (tol 1e-10)
  [PASS] l = 1: Delta L_x = hbar sqrt(l/2): got 0.7071067812, expected 0.7071067812 (tol 1e-12)
  [PASS] l = 1: Robertson bound |<L_z>|/2 = l/2 saturated: got 0.5, expected 0.5 (tol 1e-12)
  l =  2, m = l: cone angle 35.26 deg, Delta L_x = 1.0000 hbar, Delta L_x Delta L_y = 1.0000 hbar^2
  [PASS] l = 2: cone angle arccos(l/sqrt(l(l+1))): got 35.26438968, expected 35.26438968 (tol 1e-10)
  [PASS] l = 2: Delta L_x = hbar sqrt(l/2): got 1, expected 1 (tol 1e-12)
  [PASS] l = 2: Robertson bound |<L_z>|/2 = l/2 saturated: got 1, expected 1 (tol 1e-12)
  l = 10, m = l: cone angle 17.55 deg, Delta L_x = 2.2361 hbar, Delta L_x Delta L_y = 5.0000 hbar^2
  [PASS] l = 10: cone angle arccos(l/sqrt(l(l+1))): got 17.54840061, expected 17.54840061 (tol 1e-10)
  [PASS] l = 10: Delta L_x = hbar sqrt(l/2): got 2.236067977, expected 2.236067977 (tol 1e-12)
  [PASS] l = 10: Robertson bound |<L_z>|/2 = l/2 saturated: got 5, expected 5 (tol 1e-12)
```

### Exercises

1. Show from `[L_i, L_j] = iħε_ijk L_k` that `[L², L_z] = 0`, and that
   `J₊J₋ = J² − J_z² + ħJ_z`.
2. For `j = 1`, find the eigenvector of `J_x` with eigenvalue `+ħ` in the
   `J_z` basis. If `J_z` is then measured, what are the probabilities of
   `m = 1, 0, −1`?
3. Compute `⟨L_x²⟩` in the state `|l = 2, m = 1⟩`.
4. Count the states of the 3D isotropic oscillator at `E = (9/2)ħω`
   (`N = 3`), and compare with `(N + 1)(N + 2)/2`.
5. Why must `u = rR` vanish at the origin for `l = 0`? What is wrong with
   the solution `R ∝ 1/r` of the free radial equation?

<details><summary>Answers</summary>

1. `[L², L_z] = Σ_i (L_i[L_i, L_z] + [L_i, L_z]L_i)`; the `x` and `y`
   terms cancel: `−iħ(L_xL_y + L_yL_x) + iħ(L_yL_x + L_xL_y) = 0`.
   `J₊J₋ = J_x² + J_y² − i[J_x, J_y] = J² − J_z² + ħJ_z`.
2. `(1/2, 1/√2, 1/2)`: probabilities `1/4, 1/2, 1/4`. This is the spin-1
   analogue of [Chapter 8](#chapter-8--spin-one-half)'s `cos²(θ/2)`.
3. `(l(l + 1) − m²)ħ²/2 = 5ħ²/2`.
4. `N = 3` allows `(n_r, l) = (1, 1)` and `(0, 3)`: `3 + 7 = 10 = 4·5/2`.
5. `R` must be finite at the origin, so `u = rR → 0`. `R = 1/r` solves
   `∇²R = 0` only away from the origin: `∇²(1/r) = −4πδ³(r)`, so it is
   not an eigenfunction of `H` at `r = 0`.
</details>

### Test sketch

```python
jx, jy, jz = qm.angular_momentum_matrices(1.5)
assert np.allclose(qm.commutator(jx, jy), 1j * jz, atol=1e-13)
assert np.allclose(jx @ jx + jy @ jy + jz @ jz, 3.75 * np.eye(4))
G, labels = qm.spherical_harmonic_gram(4)
assert len(labels) == 25 and np.abs(G - np.eye(25)).max() < 1e-13
E, *_ = qm.radial_levels_uniform(lambda r: r**2 / 2, 1, 10.0, 1500, k=2)
assert np.allclose(E, [2.5, 4.5], atol=1e-4)
assert abs(np.degrees(qm.vector_model_angle(1, 1)) - 45) < 1e-12
```

---

## Chapter 10 — The Hydrogen Atom

### Theory

**Scales.** An electron in the Coulomb field of a nucleus of charge `Ze`
has `V = −Z k_e e²/r`, with `k_e = 1/(4πε₀)`. Three constants combine into
a length and an energy:

    a₀ = ħ²/(k_e m_e e²) = 0.52917721 Å,      E_h = k_e e²/a₀ = 2 R∞hc = 27.2114 eV.

In these atomic units (`ħ = m_e = e = k_e = 1`) the radial equation of
[Chapter 9](#chapter-9--angular-momentum-in-three-dimensions) reads

    −½ u″ + [l(l + 1)/(2r²) − Z/r] u = E u,      u(0) = 0.

**The spectrum.** For large `r`, `u ~ e^{−κr}` with `E = −κ²/2`. Near the
origin `u ~ r^{l+1}`. Writing `u = r^{l+1} e^{−κr} f(r)`, the power series
for `f` must terminate, or `f` grows like `e^{2κr}`. It terminates only if
`κ = Z/n`, with `n = n_r + l + 1` and `n_r = 0, 1, …` the number of radial
nodes. Hence

    E_n = −Z²/(2n²) hartree = −13.605693 eV · Z²/n²,

independent of `l`. With `l = 0 … n − 1` and `2l + 1` values of `m`
each, the degeneracy is `n²` (`2n²` with spin). The `l`-degeneracy is a
hidden symmetry special to `1/r` (a conserved Runge–Lenz vector) and to
the isotropic oscillator of
[Chapter 9](#chapter-9--angular-momentum-in-three-dimensions), the two
potentials whose classical bound orbits all close (Bertrand's theorem).
Screening in alkali atoms splits the `l`-degeneracy. The
normalized radial functions are

    R_nl(r) = √((2Z/n)³ (n − l − 1)!/(2n (n + l)!)) e^{−ρ/2} ρ^l L_{n−l−1}^{2l+1}(ρ),      ρ = 2Zr/n,

with the generalized Laguerre polynomials (`hydrogen_radial_function`).
Moments follow from them, for example

    ⟨r⟩_nl = (a₀/2Z) [3n² − l(l + 1)]        (1s: 1.5 a₀,  2s: 6 a₀,  2p: 5 a₀).

**Reduced mass.** The nucleus is not infinitely heavy. Separating the
centre-of-mass motion replaces `m_e` by `μ = m_e M/(m_e + M)`, so every
level is scaled by `μ/m_e = 1/(1 + m_e/M)`. For hydrogen this factor is
`0.999455679`, and `E₁ = −13.598287 eV` instead of `−13.605693 eV`: large
by spectroscopic standards, and different for H and D.

**Lines, in vacuum and in air.** Photons from `n₂ → n₁` have
`1/λ = R_H Z² (1/n₁² − 1/n₂²)` with `R_H = R∞ μ/m_e`. That gives Lyman α at
121.568 nm and Balmer Hα at 656.470 nm. These are **vacuum** wavelengths.
By convention, tables give wavelengths above 200 nm in standard air,
where light is slower by `n − 1 ≈ 2.76 × 10⁻⁴` (Edlén 1966; Morton 2000).
The Bohr levels thus put Hα at 656.288 nm in air; the familiar 656.28 nm
is the measured air wavelength, which fine structure moves by hundredths
of a nanometre (Exercise 3;
[the sequel](../advanced-quantum-mechanics/THEORY.md#chapter-9--atomic-structure-fine-structure-zeeman-and-hyperfine-effects)).
Always say which medium you mean.

**A radial solver on a logarithmic grid.** 1s varies on the scale `a₀/Z`
at the nucleus, while `n = 4` reaches 40 `a₀`. A logarithmic grid
`r = r_min eˣ`, uniform in `x`, puts points where the function varies.
Substituting `u = √r χ(x)` gives

    −½ χ″ + [(l + ½)²/2 + r² V(r)] χ = E r² χ,

the core's three-point stencil in `x`, but as a generalized eigenproblem
`Aχ = EBχ` with `B = diag(r²)`. One trap remains: the obvious reduction
`B^{−1/2} A B^{−1/2}` has entries near `1/(dx² r_min²) ≈ 3 × 10²⁰`, and a
symmetric eigensolver is allowed an absolute error of about `ε‖M‖`: the
bisection and MRRR solvers (`stebz`, `stemr`) return garbage, off by
more than a hartree, while the QL/QR iteration (`sterf`, `stev`, dense
`eigh`) happens to get the levels right because the matrix is graded.
`radial_levels_log` instead solves the shift-inverted problem
`(A − σB)⁻¹B` with `σ` below the spectrum. The huge entries are then only
factored, in the positive definite `A − σB`, and the wanted levels are the
largest eigenvalues `1/(E − σ)`. The inner boundary `u(r_min) = 0` is a
hard sphere of radius `r_min`. Pushing a wall in by `a` raises a level by
`½u′(0)²a`
(Exercise 4). For `ns` states `u′(0)² = 4Z³/n³`, so the shift is
`2Z³r_min/n³`.

**Where intuition fails: the cusp on a uniform grid.** On a uniform grid
from `r = 0` the 1s energy is far less accurate than the 2p energy, and it
is even too high. The three-point stencil gives `u″ + (h²/12)u⁗ + …`, so to
first order `E_h − E = −(h²/24)⟨u|u⁗⟩`. Integrating by parts twice with
`u(0) = 0` gives

    ⟨u|u⁗⟩ = ∫ (u″)² dr + u′(0) u″(0).

Near the origin `u ≈ u′(0) r`, and the radial equation forces
`u″(0) = −2Z u′(0)` for `l = 0`. This is Kato's cusp condition (Kato
1957), the kink of `e^{−Zr}` at the nucleus. Hence

    E_h − E ≈ −(h²/24) [∫ (u″)² dr − 2Z u′(0)²].

For `l ≥ 1`, `u′(0) = 0`, and the error is small and negative (2p:
`−h²/384`). For s states the boundary term dominates. For 1s,
`∫(u″)² dr = 5` and `2Zu′(0)² = 8`, so `E_h − E = +h²/8`: positive, and
48 times larger than for 2p. The Dirichlet wall at `r = 0` implicitly
extends `u` as an odd function, whose second derivative jumps from `+4` to
`−4` at the origin. The stencil differentiates across that jump.

### Worked example

The scales from the SI formulas agree with CODATA; the reduced mass
shifts the ground state by 7.4 meV:

```text
Bohr radius a0 = hbar^2/(k_e m_e e^2) = 0.52917721 angstrom
Rydberg energy m_e e^4 k_e^2/(2 hbar^2) = 13.605693 eV; E_1 = -13.605693 eV
  [PASS] a0 from SI constants vs CODATA (angstrom): got 0.5291772105, expected 0.5291772105 (tol 1e-08)
  [PASS] R_inf hc vs hartree/2 (eV): got 13.60569312, expected 13.60569312 (tol 1e-06)
  [PASS] R_inf hc vs scipy's Rydberg constant times hc (eV): got 13.60569312, expected 13.60569312 (tol 1e-08)
reduced mass: mu/m_e = 0.999455679, hydrogen E_1 = -13.598287 eV (shift +0.007406 eV)
  [PASS] hydrogen E_1 = -R_inf hc m_p/(m_p + m_e) (eV): got -13.59828726, expected -13.59828726 (tol 1e-08)
  [PASS] He+ (Z = 2, infinite mass) E_1 = 4 x 13.6057 eV: got -54.42277249, expected -54.42277249 (tol 1e-07)
```

The lines, checked against the Rydberg formula with SciPy's `R∞`. Those
above 200 nm are converted to air with two versions of Edlén's formula
(agreeing to `10⁻⁵` nm); Lyman α, in the vacuum ultraviolet, has only a
vacuum wavelength, and `air_refractive_index` refuses it:

```text
lines of hydrogen (Bohr levels with reduced mass):
  Lyman alpha     2->1: vacuum 121.568 nm (vacuum UV: no air wavelength)
  [PASS] Lyman alpha: 1/lambda = R_H (1/1^2 - 1/2^2) with scipy's R_inf (nm): got 121.5684456, expected 121.5684456 (tol 1e-08)
  [PASS] Lyman alpha: air_refractive_index refuses 121.568 nm (valid from 200 nm)
  Balmer H-alpha  3->2: vacuum 656.470 nm, standard air 656.288 nm (n - 1 = 2.7625e-04)
  [PASS] Balmer H-alpha: 1/lambda = R_H (1/2^2 - 1/3^2) with scipy's R_inf (nm): got 656.4696063, expected 656.4696063 (tol 1e-08)
  [PASS] Balmer H-alpha: air wavelength vs Edlen (1966) (nm): got 656.2883061, expected 656.288315 (tol 0.0001)
  Balmer H-beta   4->2: vacuum 486.274 nm, standard air 486.138 nm (n - 1 = 2.7935e-04)
  [PASS] Balmer H-beta: 1/lambda = R_H (1/2^2 - 1/4^2) with scipy's R_inf (nm): got 486.2737825, expected 486.2737825 (tol 1e-08)
  [PASS] Balmer H-beta: air wavelength vs Edlen (1966) (nm): got 486.1379791, expected 486.1379858 (tol 0.0001)
```

Normalization and `⟨r⟩` by quadrature:

```text
radial functions R_nl (atomic units): normalization and <r> by quadrature
  1s: norm 1.0000000000, <r> = 1.50000000 a0 (closed form 1.5)
  [PASS] 1s: int R^2 r^2 dr = 1: got 1, expected 1 (tol 1e-10)
  [PASS] 1s: <r> = (3n^2 - l(l+1))/2: got 1.5, expected 1.5 (tol 1e-08)
  2s: norm 1.0000000000, <r> = 6.00000000 a0 (closed form 6)
  [PASS] 2s: int R^2 r^2 dr = 1: got 1, expected 1 (tol 1e-10)
  [PASS] 2s: <r> = (3n^2 - l(l+1))/2: got 6, expected 6 (tol 1e-08)
  2p: norm 1.0000000000, <r> = 5.00000000 a0 (closed form 5)
  [PASS] 2p: int R^2 r^2 dr = 1: got 1, expected 1 (tol 1e-10)
  [PASS] 2p: <r> = (3n^2 - l(l+1))/2: got 5, expected 5 (tol 1e-08)
  3s: norm 1.0000000000, <r> = 13.50000000 a0 (closed form 13.5)
  [PASS] 3s: int R^2 r^2 dr = 1: got 1, expected 1 (tol 1e-10)
  [PASS] 3s: <r> = (3n^2 - l(l+1))/2: got 13.5, expected 13.5 (tol 1e-08)
  3p: norm 1.0000000000, <r> = 12.50000000 a0 (closed form 12.5)
  [PASS] 3p: int R^2 r^2 dr = 1: got 1, expected 1 (tol 1e-10)
  [PASS] 3p: <r> = (3n^2 - l(l+1))/2: got 12.5, expected 12.5 (tol 1e-08)
  3d: norm 1.0000000000, <r> = 10.50000000 a0 (closed form 10.5)
  [PASS] 3d: int R^2 r^2 dr = 1: got 1, expected 1 (tol 1e-10)
  [PASS] 3d: <r> = (3n^2 - l(l+1))/2: got 10.5, expected 10.5 (tol 1e-08)
```

The log-grid solver for `l = 0 … 3`, at `dx` and `dx/2`, with
`r ∈ [10⁻⁸, 200] a₀`. For `l ≥ 1` every error falls by 4.000 when `dx`
halves, so the scheme is second order. The s waves reach the same ratio
once their constant wall shift is removed. After Richardson extrapolation
`(4E_{dx/2} − E_dx)/3`, the `l ≥ 1` levels are exact to a few `10⁻¹²`. The
s levels keep exactly the hard-sphere shift `2r_min/n³`
(`2 × 10⁻⁸`, `2.5 × 10⁻⁹`, …). Each eigenvector has `n − l − 1` nodes,
and summing `2l + 1` over the computed
levels recovers the `n²` degeneracy:

```text
log-grid radial solver, r in [1e-8, 200] a0: E_nl + 1/(2n^2) (hartree)
  1s: dx = 0.00593: -8.957e-07   dx/2: -2.089e-07   ratio 4.287   Richardson +2.00e-08   nodes 0
  [PASS] 1s: radial nodes = n - l - 1 = 0
  [PASS] 1s: Richardson E - 2 r_min/n^3 = -1/(2n^2) to 1e-11 hartree: got -0.499999999999, expected -0.5 (tol 1e-11)
  2s: dx = 0.00593: -7.529e-07   dx/2: -1.864e-07   ratio 4.040   Richardson +2.50e-09   nodes 1
  [PASS] 2s: radial nodes = n - l - 1 = 1
  [PASS] 2s: Richardson E - 2 r_min/n^3 = -1/(2n^2) to 1e-11 hartree: got -0.124999999998, expected -0.125 (tol 1e-11)
  3s: dx = 0.00593: -7.386e-07   dx/2: -1.841e-07   ratio 4.012   Richardson +7.44e-10   nodes 2
  [PASS] 3s: radial nodes = n - l - 1 = 2
  [PASS] 3s: Richardson E - 2 r_min/n^3 = -1/(2n^2) to 1e-11 hartree: got -0.0555555555522, expected -0.0555555555556 (tol 1e-11)
  4s: dx = 0.00593: -7.351e-07   dx/2: -1.835e-07   ratio 4.005   Richardson +3.18e-10   nodes 3
  [PASS] 4s: radial nodes = n - l - 1 = 3
  [PASS] 4s: Richardson E - 2 r_min/n^3 = -1/(2n^2) to 1e-11 hartree: got -0.0312499999942, expected -0.03125 (tol 1e-11)
  [PASS] l = 0: error ratio for dx -> dx/2, wall shift removed (second order: 4): got 4.00001, expected 4 (tol 0.01)
  2p: dx = 0.00593: -2.518e-07   dx/2: -6.295e-08   ratio 4.000   Richardson +3.60e-13   nodes 0
  [PASS] 2p: radial nodes = n - l - 1 = 0
  [PASS] 2p: Richardson E = -1/(2n^2) to 1e-11 hartree: got -0.125, expected -0.125 (tol 1e-11)
  3p: dx = 0.00593: -4.273e-07   dx/2: -1.068e-07   ratio 4.000   Richardson +1.50e-12   nodes 1
  [PASS] 3p: radial nodes = n - l - 1 = 1
  [PASS] 3p: Richardson E = -1/(2n^2) to 1e-11 hartree: got -0.0555555555541, expected -0.0555555555556 (tol 1e-11)
  4p: dx = 0.00593: -5.351e-07   dx/2: -1.338e-07   ratio 4.000   Richardson +3.57e-12   nodes 2
  [PASS] 4p: radial nodes = n - l - 1 = 2
  [PASS] 4p: Richardson E = -1/(2n^2) to 1e-11 hartree: got -0.0312499999964, expected -0.03125 (tol 1e-11)
  [PASS] l = 1: error ratio for dx -> dx/2, wall shift removed (second order: 4): got 4.000017, expected 4 (tol 0.01)
  3d: dx = 0.00593: -1.153e-07   dx/2: -2.883e-08   ratio 4.000   Richardson +2.20e-13   nodes 0
  [PASS] 3d: radial nodes = n - l - 1 = 0
  [PASS] 3d: Richardson E = -1/(2n^2) to 1e-11 hartree: got -0.0555555555553, expected -0.0555555555556 (tol 1e-11)
  4d: dx = 0.00593: -2.661e-07   dx/2: -6.653e-08   ratio 4.000   Richardson +1.23e-12   nodes 1
  [PASS] 4d: radial nodes = n - l - 1 = 1
  [PASS] 4d: Richardson E = -1/(2n^2) to 1e-11 hartree: got -0.0312499999988, expected -0.03125 (tol 1e-11)
  [PASS] l = 2: error ratio for dx -> dx/2, wall shift removed (second order: 4): got 4.000023, expected 4 (tol 0.01)
  4f: dx = 0.00593: -6.581e-08   dx/2: -1.645e-08   ratio 4.000   Richardson +1.62e-13   nodes 0
  [PASS] 4f: radial nodes = n - l - 1 = 0
  [PASS] 4f: Richardson E = -1/(2n^2) to 1e-11 hartree: got -0.0312499999998, expected -0.03125 (tol 1e-11)
  [PASS] l = 3: error ratio for dx -> dx/2, wall shift removed (second order: 4): got 4.00003, expected 4 (tol 0.01)
  [PASS] 1s residual after Richardson = wall shift 2 r_min = 2e-8 hartree: got 2.000076e-08, expected 2e-08 (tol 2e-10)
  n = 1: degeneracy from the computed levels (sum of 2l + 1) = 1
  [PASS] n = 1: degeneracy n^2 = 1
  n = 2: degeneracy from the computed levels (sum of 2l + 1) = 4
  [PASS] n = 2: degeneracy n^2 = 4
  n = 3: degeneracy from the computed levels (sum of 2l + 1) = 9
  [PASS] n = 3: degeneracy n^2 = 9
  n = 4: degeneracy from the computed levels (sum of 2l + 1) = 16
  [PASS] n = 4: degeneracy n^2 = 16
```

The uniform grid at `h = 0.02` shows the cusp. The 1s error is
`+h²/8` and the 2p error is `−h²/384`, as derived above:

```text
uniform grid from r = 0 (h = 0.02, r_max = 30): error E_h - E
  1s: E_h = -0.49995001, error +4.9990e-05, error/h^2 = +0.12498, predicted +h^2/8 (cusp term dominates)
  [PASS] 1s: uniform-grid error/h^2 vs -(1/24)[int u''^2 - 2Z u'(0)^2]: got 0.124975007, expected 0.125 (tol 0.0013)
  2p: E_h = -0.12500104, error -1.0404e-06, error/h^2 = -0.00260, predicted -h^2/384
  [PASS] 2p: uniform-grid error/h^2 vs -(1/24)[int u''^2 - 2Z u'(0)^2]: got -0.002600927785, expected -0.002604166667 (tol 2.6e-05)
```

At the same `h`, 1s is 48 times worse than 2p; the log grid's spacing
near the nucleus, `r · dx`, is far below `a₀/Z`. Numerov's fourth-order
alternative is compared in
[computational-physics](../computational-physics/THEORY.md#chapter-11--quantum-stationary-states).

### Exercises

1. Compute the vacuum wavelength of the `2 → 1` line of He⁺, using the
   α-particle mass for the reduced mass.
2. What is the probability of finding the 1s electron farther than
   `2a₀` from the nucleus?
3. With the Dirac energies
   `E_nj = −(1/2n²)[1 + (α²/n²)(n/(j + ½) − 3/4)]` hartree, find how far
   the five `j`-components of Hα (`3, j′ → 2, j`) move from the Bohr
   wavelength.
4. Show that pushing a hard wall in from `r = 0` to `r = a` raises a level
   by `ΔE ≈ (ħ²/2m) u′(0)² a`.

<details><summary>Answers</summary>

1. `1/λ = 4R∞ (3/4)/(1 + m_e/m_α)`: `λ = 30.3797 nm`, close to a quarter of
   Lyman α.
2. `∫₂^∞ 4r² e^{−2r} dr = 13e^{−4} = 0.238103`.
3. They range from `−0.0173 nm` (`3p₃/₂ → 2s₁/₂`) to `+0.0031 nm`
   (`3s₁/₂ → 2p₃/₂`). To first order in `α²`, each shift is
   `−λ(72/5)ΔE_fs`, where `ΔE_fs` is the fine-structure change of the
   transition energy in hartree. Most components move to shorter
   wavelengths, so the observed blend sits slightly below the Bohr value
   of 656.288 nm in air. Tables round it to 656.28 nm.
4. A wall at `r = a` moving outward lowers the energy at the rate
   `(ħ²/2m) u′(a)²`, the force on the wall; integrate with `u′ ≈ u′(0)`.
</details>

### Test sketch

```python
assert abs(qm.hydrogen_energy_ev(1) + 13.605693) < 1e-6
assert abs(qm.hydrogen_line_nm(2, 3) - 656.4696) < 1e-4
lam = qm.hydrogen_line_nm(2, 3); assert abs(lam / qm.air_refractive_index(lam) - 656.2883) < 1e-4
E, u, r, dx = qm.radial_levels_log(lambda r: -1 / r, 1, k=2, n=7999)
assert np.allclose(E, [-1 / 8, -1 / 18], atol=2e-7)
assert [qm.count_radial_nodes(u[:, i]) for i in range(2)] == [0, 1]
```

---

## Chapter 11 — Approximation Methods: Perturbation Theory and the Variational Principle

### Theory

**Non-degenerate perturbation theory.** Let `H = H₀ + λV`, where
`H₀|n⁰⟩ = E_n⁰|n⁰⟩` is solved and `E_n⁰` is non-degenerate. Expand
`E_n = Σ λᵏ E⁽ᵏ⁾` and `|n⟩ = Σ λᵏ |n⁽ᵏ⁾⟩`, normalized so that
`⟨n⁰|n⁽ᵏ⁾⟩ = 0` for `k ≥ 1`. Collecting powers of `λ` in `H|n⟩ = E_n|n⟩`
gives

    (E_n⁰ − H₀) |n⁽ᵏ⁾⟩ = V|n⁽ᵏ⁻¹⁾⟩ − Σ_{j=1..k} E⁽ʲ⁾ |n⁽ᵏ⁻ʲ⁾⟩.

Projecting onto `⟨n⁰|` kills the left side and gives
`E⁽ᵏ⁾ = ⟨n⁰|V|n⁽ᵏ⁻¹⁾⟩`. The first two orders are

    E⁽¹⁾ = ⟨n⁰|V|n⁰⟩,      E⁽²⁾ = Σ_{m≠n} |⟨m⁰|V|n⁰⟩|² / (E_n⁰ − E_m⁰).

Second order always lowers the ground state, or leaves it unchanged if
`V` couples it to nothing. In a basis where `H₀` is
diagonal the recursion runs to any order (`rayleigh_schrodinger_series`).

**The anharmonic oscillator.** Take `H = p²/2 + x²/2 + λx⁴` (`ħ = m = ω = 1`).
With `x = (a + a†)/√2` from [Chapter 5](#chapter-5--the-harmonic-oscillator),
`x⁴|0⟩ = ¼(3|0⟩ + 6√2|2⟩ + 2√6|4⟩)`. So `E⁽¹⁾ = 3/4`, and the two
excited components give `E⁽²⁾ = −21/8` (Exercise 1). The series begins

    E₀(λ) = ½ + (3/4)λ − (21/8)λ² + (333/16)λ³ − (30885/128)λ⁴ + …

The coefficients grow factorially. Their large-order behaviour is
`c_k ≈ (−1)^{k+1} (√6/π^{3/2}) 3ᵏ Γ(k + ½) [1 − 95/(72k)]` (Bender & Wu 1969,
1973). The series has **zero radius of convergence**. Dyson's argument (Dyson 1952)
explains why: for `λ < 0` the potential is unbounded below, there is no
ground state, and so `E₀(λ)` cannot be analytic at `λ = 0`. The series is
*asymptotic*. At fixed order it becomes exact as `λ → 0`, but at fixed
`λ` the terms shrink only until `k ≈ 1/(3λ)` and then grow. The best
answer stops at the smallest term, and its error is about the size of
that term.

**Degenerate perturbation theory.** If `E_n⁰` is degenerate, the energy
denominators vanish unless `V` is first diagonalized inside the degenerate
subspace. The first-order shifts are the eigenvalues of the matrix
`⟨n⁰_a|V|n⁰_b⟩`, and its eigenvectors are the correct zeroth-order
states. In the linear Stark effect, a hydrogen atom sits in a field `F`
along `z`, so `V = eFz`. Parity and `L_z` symmetry leave only one nonzero
element in the `n = 2` block, `⟨2s|z|2p₀⟩ = −3a₀`. The level splits into
`eFa₀ × (−3, 0, 0, +3)`, linear in `F`. A linear shift is possible only
because 2s and 2p are degenerate, by the `l`-degeneracy of
[Chapter 10](#chapter-10--the-hydrogen-atom). The new states
`(2s ± 2p₀)/√2` have permanent dipole moments. A non-degenerate ground
state of a Hamiltonian with inversion symmetry has definite parity and
no linear Stark effect: its shift starts at `F²`.

**The variational principle.** For any normalized `|φ⟩`,
`⟨φ|H|φ⟩ ≥ E₀`. Expanding `φ = Σ c_n|n⟩` gives
`⟨H⟩ − E₀ = Σ |c_n|²(E_n − E₀) ≥ 0`. Minimizing over a family of trial
states therefore gives an upper bound. The energy is also stationary: if
`φ = ψ₀ + εχ`, the error is `O(ε²)`. For a Gaussian trial `e^{−ax²}` and
`H = p²/2 + ω²x²/2 + λx⁴`,

    E(a) = a/2 + ω²/(8a) + 3λ/(16a²).

For the pure quartic (`ω = 0`, `λ = 1`), `dE/da = 0` gives `a³ = 3/4` and
`E* = (3/4)^{4/3} = 0.681420`, 2.0% above the exact 0.667986.

**Helium.** In atomic units,
`H = −½∇₁² − ½∇₂² − Z/r₁ − Z/r₂ + 1/r₁₂`, with `Z = 2`. Take as trial state
the product of two hydrogenic 1s orbitals with exponent `ζ`. The kinetic
energy is `ζ²`, the nuclear attraction `−2Zζ`, and the repulsion
`⟨1/r₁₂⟩ = 5ζ/8`:

    E(ζ) = ζ² − 2Zζ + 5ζ/8,      ζ* = Z − 5/16 = 27/16,      E* = −(27/16)² = −2.847656 hartree = −77.49 eV.

`ζ = Z` is first-order perturbation theory in `1/r₁₂`:
`−Z² + 5Z/8 = −2.75 hartree = −74.83 eV`. The optimum `27/16 < 2`
expresses screening by the other electron.
If the orbital may take any radial shape, the best product of one
orbital shared by both electrons is the Hartree–Fock solution,
`−2.86168 hartree`. Each electron then moves in
`−Z/r` plus the electrostatic potential of the other's charge cloud,
solved self-consistently (`helium_hartree`, on the log grid of Chapter 10).
The remaining `−0.0420 hartree` (−1.14 eV) to the exact nonrelativistic
`−2.903724 hartree` is the **correlation energy**: the electrons avoid
each other more than any product state allows.

**Where intuition fails.** First, more terms do not help: at
`λ = 0.1` the perturbation series is best at second or third order, and by tenth
order it is off by more than 1. Second, a good variational energy says
little about the wave function. Because the energy error is quadratic in
the wave-function error, a 2% energy error can hide a much larger error in
other observables. The Gaussian for the quartic oscillator overlaps the
exact state to 0.998, yet it puts ten times too much probability beyond
`|x| = 2`. Its tail `e^{−ax²}` is much fatter than the true
`e^{−√2|x|³/3}`. Eckart's inequality makes the link quantitative: for an
even trial state, the infidelity is at most
`(E_trial − E₀)/(E₂ − E₀)`.

### Worked example

The recursion in 102 number states reproduces the hand-derived
coefficients, and at order 25 (`c₂₅ ≈ 10³⁶`) it is within 0.4% of
Bender–Wu:

```text
RS coefficients of E_0(lam) = sum c_k lam^k (recursion in the number basis):
  c0 = 0.5  c1 = 0.75  c2 = -2.625  c3 = 20.8125  c4 = -241.289
  [PASS] c_1 (hand calculation / Bender-Wu): got 0.75, expected 0.75 (tol 7.5e-10)
  [PASS] c_2 (hand calculation / Bender-Wu): got -2.625, expected -2.625 (tol 2.6e-09)
  [PASS] c_3 (hand calculation / Bender-Wu): got 20.8125, expected 20.8125 (tol 2.1e-08)
  [PASS] c_4 (hand calculation / Bender-Wu): got -241.2890625, expected -241.2890625 (tol 2.4e-07)
  c25 = 1.085523e+36; Bender-Wu large-order formula 1.089779e+36 (ratio 0.9961)
  [PASS] c_25 / Bender-Wu asymptotics (factorial growth, alternating): got 0.9960946, expected 1 (tol 0.01)
```

Exact diagonalization converges well before 100 states. Second order is
good to `2 × 10⁻⁵` at `λ = 0.01`, to 0.01 at `λ = 0.1`, and gives a negative
energy at `λ = 1`:

```text
ground energy: exact diagonalization (100 and 200 states) vs 1/2 + 3lam/4 - 21lam^2/8
  lam = 0.01 : exact 0.507256205, second order 0.5072375, error -1.870e-05
  [PASS] lam = 0.01: basis converged (100 vs 200 states agree to 1e-12)
  lam = 0.1  : exact 0.559146327, second order 0.5487500, error -1.040e-02
  [PASS] lam = 0.1: basis converged (100 vs 200 states agree to 1e-12)
  [PASS] lam = 0.1: E_0 vs the literature value: got 0.5591463272, expected 0.559146327 (tol 1e-09)
  lam = 1.0  : exact 0.803770651, second order -1.3750000, error -2.179e+00
  [PASS] lam = 1.0: basis converged (100 vs 200 states agree to 1e-12)
  [PASS] lam = 1.0: E_0 vs the literature value: got 0.8037706512, expected 0.803770651 (tol 1e-09)
```

The asymptotic series at `λ = 0.1`: the terms shrink until `k = 3`, the
partial sums are best at `k = 2–3` with error ±0.0104, and then the series
diverges:

```text
asymptotic series at lam = 0.1: order, term, error of the partial sum
  0: +0.500000  -0.059146
  1: +0.075000  +0.015854
  2: -0.026250  -0.010396
  3: +0.020812  +0.010416
  4: -0.024129  -0.013713
  5: +0.035810  +0.022097
  6: -0.063983  -0.041886
  7: +0.132973  +0.091088
  8: -0.314482  -0.223395
  [PASS] smallest term at k = 3 ~ 1/(3 lam): optimal truncation
  [PASS] error of the optimally truncated sum ~ the smallest term (0.0104 < 0.021)
  [PASS] by order 10 the partial sum is off by more than 1 (divergence)
```

The Stark matrix, built by quadrature from the radial functions of
Chapter 10 and the spherical harmonics of Chapter 9, has eigenvalues
`−3, 0, 0, +3` in units of `a₀`:

```text
n = 2 Stark block: <2s|z|2p0> = -3.000000 a0, eigenvalues of z: -3.000000 +0.000000 +0.000000 +3.000000
  at F = 1e6 V/m the n = 2 level splits by +-3 e F a0 = +-0.1588 meV
  [PASS] <2s|z|2p0> = -3 a0 (closed form): got -3, expected -3 (tol 1e-09)
  [PASS] eigenvalues of z in n = 2: -3, 0, 0, +3 (a0)
  [PASS] max eigenvalue x e F at 1 MV/m (meV) vs 3 a0 F, a0 = hbar^2/(k_e m_e e^2): got 0.1587531632, expected 0.1587531632 (tol 1e-09)
```

The variational bounds, and the wave-function test of the last section:

```text
Gaussian trial psi ~ exp(-a x^2):
  H = p^2/2 + x^4:        a* = 0.908560, E = 0.681420, exact 0.667986 (+2.01%)
  [PASS] pure quartic: a* = (3/4)^(1/3): got 0.9085603, expected 0.9085603 (tol 1e-07)
  [PASS] pure quartic: E* = (3/4)^(4/3): got 0.6814202223, expected 0.6814202223 (tol 1e-12)
  [PASS] pure quartic: exact E_0 vs the literature value 0.667986259: got 0.6679862592, expected 0.667986259 (tol 1e-09)
  H = p^2/2 + x^2/2 + 0.1x^4: a* = 0.610598, E = 0.560307, exact 0.559146 (+0.21%)
  [PASS] both trial energies lie above the exact ground energies
  [PASS] lam = 0.1: dE/da = 1/2 - 1/(8a^2) - 3lam/(8a^3) = 0 at a* (to 1e-7)
  quartic: |<trial|exact>|^2 = 0.99842; Eckart bound 1 - F <= (E - E0)/(E2 - E0) = 0.00333
  P(|x| > 2): exact 1.320e-05, trial 1.381e-04 (x10.5)
  [PASS] grid ground state agrees with the basis result: got 0.6679847593, expected 0.6679862592 (tol 5e-06)
  [PASS] Eckart: 1 - F <= (E_trial - E0)/(E2 - E0)
  [PASS] the 2% energy error hides a tail probability off by a factor > 10
```

Helium, from first-order perturbation theory to experiment. The
self-consistent log-grid solver, Richardson-extrapolated from 4,000 and
8,000 points, matches the Hartree–Fock limit of Clementi & Roetti (1974)
to `10⁻⁸`. The measured binding, the sum of the two ionization energies,
differs from the nonrelativistic value by 0.009 eV of relativistic and
recoil corrections:

```text
helium ground state (hartree, then eV):
  first-order perturbation (zeta = 2):   -2.750000  -74.83 eV
  variational zeta* = 1.687500 (27/16):  -2.847656  -77.49 eV
  <1/r12> at zeta = 27/16 by the Hartree integral: 1.054689 (5 zeta/8 = 1.054688)
  Hartree-Fock on the log grid (Richardson): -2.8616800  -77.87 eV, eps_1s = -0.91796
  exact nonrelativistic:                 -2.903724  -79.01 eV
  measured (24.587 + 54.418 eV):        -2.903386  -79.005 eV
  correlation energy E_exact - E_HF = -0.04204 hartree = -1.144 eV
  [PASS] variational minimum at zeta = Z - 5/16 = 27/16: got 1.6875, expected 1.6875 (tol 1e-07)
  [PASS] E_var = -(27/16)^2 hartree: got -2.84765625, expected -2.84765625 (tol 1e-14)
  [PASS] E_var = -77.49 eV as quoted: got -77.48867411, expected -77.49 (tol 0.005)
  [PASS] first order = -Z^2 + 5Z/8 = -2.75 hartree (-74.83 eV): got -74.83131218, expected -74.83131218 (tol 1e-12)
  [PASS] <1/r12> = 5 zeta/8 (numerical Hartree integral): got 1.054689353, expected 1.0546875 (tol 3e-06)
  [PASS] Hartree-Fock limit -2.8616800 hartree (Clementi-Roetti): got -2.861679993, expected -2.86168 (tol 1e-07)
  [PASS] ordering: E_pt1 > E_var > E_HF > E_exact (variational bounds)
  [PASS] measured binding vs exact nonrelativistic (relativity, recoil: < 0.02 eV): got -79.005152, expected -79.01436557 (tol 0.02)
```

### Exercises

1. Derive the components of `x⁴|0⟩` and from them `E⁽²⁾ = −21/8`.
2. Show that the first-order shift of oscillator level `n` is
   `3λ(2n² + 2n + 1)/4`, and evaluate it for `n = 1`.
3. Use the trial `e^{−αr²}` for the hydrogen ground state. Find `α*` and
   the bound on `E₀`.
4. Apply the helium trial with `Z = 1` to the hydride ion H⁻. Does it
   predict a bound ion?
5. Why can the hydrogen ground state have no linear Stark effect?

<details><summary>Answers</summary>

1. `(a + a†)⁴|0⟩ = 3|0⟩ + 6√2|2⟩ + 2√6|4⟩`, divided by 4. Then
   `E⁽²⁾ = −(6√2/4)²/2 − (2√6/4)²/4 = −9/4 − 3/8 = −21/8`.
2. `⟨n|x⁴|n⟩ = (6n² + 6n + 3)/4`; for `n = 1`, `15λ/4`.
3. `E(α) = 3α/2 − 2√(2α/π)`, minimal at `α* = 8/(9π) = 0.282942`, where
   `E = −4/(3π) = −0.424413` hartree, 15% above `−½`.
4. `ζ* = 11/16`, `E = −(11/16)² = −0.472656` hartree. This is above the
   `−0.5` hartree of a hydrogen atom plus a free electron, so the trial
   predicts no bound H⁻. Yet H⁻ is bound: a product of identical orbitals
   cannot describe one tight and one loose electron, which is the
   correlation that binds it.
5. `⟨1s|z|1s⟩ = 0` by parity, and 1s has no degenerate partner of opposite
   parity. The shift is second order, `−½α_pol F²`.
</details>

### Test sketch

```python
x, _ = qm.oscillator_basis_xp(30)
c = qm.rayleigh_schrodinger_series(np.arange(26) + 0.5, np.linalg.matrix_power(x, 4)[:26, :26], 3)
assert np.allclose(c, [0.5, 0.75, -2.625, 20.8125])
assert abs(qm.quartic_oscillator_levels(0.1, size=100, k=1)[0] - 0.559146327) < 1e-9
assert np.allclose(np.linalg.eigvalsh(qm.stark_matrix_n2()), [-3, 0, 0, 3], atol=1e-9)
assert abs(qm.gaussian_variational_ground(1.0, omega2=0.0)[1] - 0.75 ** (4 / 3)) < 1e-12
assert abs(qm.helium_variational_energy(27 / 16) + (27 / 16) ** 2) < 1e-15
```

---

## Chapter 12 — Identical Particles, Entanglement and Bell's Theorem

### Theory

**Exchange symmetry.** Identical particles cannot be labelled, so the
Hamiltonian commutes with the exchange operator,
`P₁₂ ψ(x₁, x₂) = ψ(x₂, x₁)`, and the exchange symmetry of a state is
conserved. Since `P₁₂² = 1`, its eigenvalues are `±1`. That physical
states are eigenstates of `P₁₂` at all is the symmetrization postulate,
and nature uses both eigenvalues. States of identical **bosons**
(integer spin) are symmetric, and states of identical **fermions**
(half-integer spin) are antisymmetric. This spin–statistics connection is
a theorem of relativistic quantum field theory (Pauli 1940;
[the Dirac field](../quantum-field-theory/THEORY.md#chapter-7--the-dirac-field)).
For two particles in orbitals `a ≠ b`,

    ψ_±(x₁, x₂) = [ψ_a(x₁) ψ_b(x₂) ± ψ_b(x₁) ψ_a(x₂)] / √2.

For `N` fermions the antisymmetrized product is the **Slater determinant**
`det[φ_i(x_j)]/√N!`. A determinant vanishes when two rows are equal, so no
two fermions can share an orbital. That is Pauli exclusion. It also
vanishes when two columns are equal, so two fermions in the same spin
state are never found at the same point (opposite spins may coincide:
"point" includes every label of the orbital).

**The exchange "force".** Expanding `|ψ_±|²` gives

    ⟨(x₁ − x₂)²⟩_± = ⟨x²⟩_a + ⟨x²⟩_b − 2⟨x⟩_a⟨x⟩_b ∓ 2|⟨a|x|b⟩|²,

with the upper sign for bosons. The first three terms are the result for
distinguishable particles. The **exchange term** `2|⟨a|x|b⟩|²` pulls
bosons together and pushes fermions apart. For a box of width `L` with
`n = 1, 2`: `⟨x⟩ = L/2`, `⟨x²⟩_n = L²(1/3 − 1/(2n²π²))` and
`⟨1|x|2⟩ = −16L/(9π²)`. Hence

    distinguishable: L²(1/6 − 5/(8π²)) = 0.103341 L²,      bosons: 0.038450 L²,      fermions: 0.168232 L².

No force acts. The shift follows from symmetry alone, and it needs
overlap: for `n = 1, 3` it vanishes, because `⟨1|x|3⟩ = 0` by parity
(Exercise 1). For electrons, spin and space share the antisymmetry. The
spin singlet has a symmetric spatial part and the triplet an
antisymmetric one, so the triplet keeps the electrons apart and lowers
their repulsion. This is the origin of Hund's first rule and of
ferromagnetism.

**Tensor products and entanglement.** Two systems live in
`H_A ⊗ H_B`, with basis `|i⟩|j⟩`. A pure state `|ψ⟩ = Σ c_ij |i⟩|j⟩` is a
product `|α⟩|β⟩` exactly when the coefficient matrix `c` has rank 1.
Otherwise it is **entangled**. The singular value decomposition
`c = U S V†` gives the **Schmidt decomposition**

    |ψ⟩ = Σ_k s_k |a_k⟩|b_k⟩,      s_k ≥ 0,   Σ s_k² = 1,

with orthonormal `|a_k⟩` and `|b_k⟩` (`schmidt_decomposition`). The
entanglement entropy `S = −Σ s_k² log₂ s_k²` is 0 for a product and 1 bit
for the singlet `(|↑↓⟩ − |↓↑⟩)/√2`. The singlet has total spin zero, so it
looks the same along every axis.

**Density matrices and the partial trace.** One half of an entangled
pair is in no pure state at all. All of A's statistics are in the reduced
density matrix `ρ_A = Tr_B |ψ⟩⟨ψ|`, through `⟨O_A⟩ = Tr(ρ_A O_A)`. Its
eigenvalues are the `s_k²`, and its purity `Tr ρ_A² = Σ s_k⁴` is 1 for a
product state and ½ for the singlet, where `ρ_A = 𝟙/2` is maximally mixed
([density operators in the sequel](../advanced-quantum-mechanics/THEORY.md#chapter-1--density-operators-and-the-structure-of-quantum-theory)).

**EPR and Bell.** For the singlet,
`E(a, b) = ⟨(a·σ) ⊗ (b·σ)⟩ = −a·b = −cos θ_ab`. The outcomes are perfectly
anticorrelated along any common axis. From this, Einstein, Podolsky &
Rosen (1935) argued that the outcomes must be fixed in advance by
"elements of reality" that quantum mechanics omits. Bell (1964) turned
the argument into a test. Suppose the outcomes are `A(a, λ) = ±1` and
`B(b, λ) = ±1`, with hidden variables `λ` distributed independently of the
settings. Consider the CHSH combination (Clauser, Horne, Shimony & Holt
1969)

    S = E(a, b) − E(a, b′) + E(a′, b) + E(a′, b′).

For each `λ`, `S = A(B − B′) + A′(B + B′)`. One bracket is 0 and the other
is `±2`, so `|S| ≤ 2`, and averaging over `λ` keeps the bound. Quantum
mechanics, with `a = 0`, `a′ = π/2`, `b = π/4`, `b′ = 3π/4`, gives
`|S| = 4 cos(π/4) = 2√2 = 2.828`. No angles and no state do better
(Tsirelson 1980). Experiments violate the bound (Aspect, Dalibard &
Roger 1982), since 2015 also with the detection and locality loopholes
closed together (Hensen et al. 2015).

**Where intuition fails: no signaling.** Alice's measurement does change
what Bob holds *conditionally*. After she finds `±1` along `n`, Bob's spin
points along `∓n`. But Bob does not know her result. His state is the
average over her outcomes, and since the projectors `P_±` act only on A
and sum to `𝟙`,

    Σ_± Tr_A[(P_± ⊗ 𝟙) ρ (P_± ⊗ 𝟙)] = Tr_A[(Σ_± P_±) ρ] = Tr_A ρ = ρ_B,

whatever axis Alice chose. Nothing Bob can measure reveals her choice.
The correlations appear only when the two records are compared over an
ordinary channel. Entanglement can correlate results, but it cannot carry
a message.

### Worked example

The two-particle wave functions on a 1200 × 1200 grid of the unit box
give the three closed forms. The fermion wave function vanishes on the
diagonal `x₁ = x₂`, and the Slater determinant changes sign under exchange
and vanishes for a repeated orbital:

```text
two particles in a box of width L = 1, states n = 1 and n = 2: <(x1 - x2)^2> / L^2
  distinguishable: 0.103341   rms separation 0.3215 L   (norm 1.000000)
  [PASS] distinguishable: <(x1-x2)^2> vs closed form (grid, h = 1/1201): got 0.1033409269, expected 0.1033409269 (tol 2e-06)
  boson          : 0.038450   rms separation 0.1961 L   (norm 1.000000)
  [PASS] boson: <(x1-x2)^2> vs closed form (grid, h = 1/1201): got 0.0384497798, expected 0.0384497798 (tol 2e-06)
  fermion        : 0.168232   rms separation 0.4102 L   (norm 1.000000)
  [PASS] fermion: <(x1-x2)^2> vs closed form (grid, h = 1/1201): got 0.168232074, expected 0.168232074 (tol 2e-06)
  exchange term 2|<1|x|2>|^2 = 2 (16/(9 pi^2))^2 = 0.064891
  [PASS] fermions: psi(x, x) = 0 on the whole diagonal (Pauli)
  [PASS] fermions: psi(x2, x1) = -psi(x1, x2)
  [PASS] Slater determinant: swapping two particles flips the sign
  [PASS] Slater determinant with a repeated orbital vanishes
```

The bosons have an rms separation of 0.20 L and the fermions 0.41 L,
against 0.32 L for distinguishable particles, with the same orbitals and no
interaction.

Entanglement, computed two ways: from the SVD of the coefficient matrix,
and from the core's `partial_trace`:

```text
entanglement of two-qubit states:
  product |0>|+>                : Schmidt s = 1.000000, 0.000000; S = 0.000000 bits; Tr rho_A^2 = 1.000000
  [PASS] product |0>|+>: s_k^2 = eigenvalues of the reduced density matrix (partial trace)
  [PASS] product |0>|+>: entropy: got 0, expected 0 (tol 1e-12)
  cos(pi/8)|00> + sin(pi/8)|11> : Schmidt s = 0.923880, 0.382683; S = 0.600876 bits; Tr rho_A^2 = 0.750000
  [PASS] cos(pi/8)|00> + sin(pi/8)|11>: s_k^2 = eigenvalues of the reduced density matrix (partial trace)
  singlet                       : Schmidt s = 0.707107, 0.707107; S = 1.000000 bits; Tr rho_A^2 = 0.500000
  [PASS] singlet: s_k^2 = eigenvalues of the reduced density matrix (partial trace)
  [PASS] singlet: entropy: got 1, expected 1 (tol 1e-12)
  [PASS] cos(pi/8)|00> + sin(pi/8)|11>: S = H2(cos^2(pi/8)): got 0.6008760367, expected 0.6008760367 (tol 1e-12)
  [PASS] singlet: each spin alone is maximally mixed, rho = 1/2
```

Bell. The singlet correlation is `−cos θ`. At the CHSH angles `|S| = 2√2`.
Twenty seeded random starts of a maximization over all four angles find
nothing larger. The 16 deterministic local strategies give only `S = ±2`:

```text
  [PASS] singlet E(0, 0.0000) = -cos(theta): got -1, expected -1 (tol 1e-14)
  [PASS] singlet E(0, 1.0472) = -cos(theta): got -0.5, expected -0.5 (tol 1e-14)
  [PASS] singlet E(0, 2.0944) = -cos(theta): got 0.5, expected 0.5 (tol 1e-14)
CHSH, singlet, a = 0, a' = pi/2, b = pi/4, b' = 3pi/4: S = -2.828427   |S| = 2 sqrt 2 = 2.828427
  max |S| over all measurement angles (20 seeded BFGS starts): 2.828427
  local deterministic strategies: 16, max |S| = 2, values taken: [-2, 2]
  [PASS] |S| at the optimal angles = 2 sqrt 2: got 2.828427125, expected 2.828427125 (tol 1e-13)
  [PASS] Tsirelson: no angles do better than 2 sqrt 2: got 2.828427, expected 2.828427 (tol 1e-08)
  [PASS] local strategies: max |S| = 2 (S = A(B - B') + A'(B + B'), one bracket is 0)
  [PASS] quantum violation: 2 sqrt 2 > 2
```

No signaling. Bob's conditional `⟨σ_z⟩` follows Alice's axis as
`∓cos θ`, but his unconditional state is `𝟙/2` for every axis:

```text
no signaling: Bob's state after Alice measures along theta (outcome unknown to Bob)
  theta = 0.0000: P(+-) = 0.5000, 0.5000; conditional <sigma_z>_B = -1.0000, +1.0000; max |rho_B - 1/2| < 1e-14
  [PASS] theta = 0.0000: conditional <sigma_z>_B = -cos(theta) for Alice's +1 (to 1e-13)
  theta = 1.0000: P(+-) = 0.5000, 0.5000; conditional <sigma_z>_B = -0.5403, +0.5403; max |rho_B - 1/2| < 1e-14
  [PASS] theta = 1.0000: conditional <sigma_z>_B = -cos(theta) for Alice's +1 (to 1e-13)
  theta = 1.5708: P(+-) = 0.5000, 0.5000; conditional <sigma_z>_B = +0.0000, +0.0000; max |rho_B - 1/2| < 1e-14
  [PASS] theta = 1.5708: conditional <sigma_z>_B = -cos(theta) for Alice's +1 (to 1e-13)
  theta = 2.5000: P(+-) = 0.5000, 0.5000; conditional <sigma_z>_B = +0.8011, -0.8011; max |rho_B - 1/2| < 1e-14
  [PASS] theta = 2.5000: conditional <sigma_z>_B = -cos(theta) for Alice's +1 (to 1e-13)
  [PASS] rho_B = 1/2 for every choice of Alice's axis (deviation < 1e-14)
```

### Exercises

1. Repeat the box calculation for the orbitals `n = 1` and `n = 3`.
2. Find the entanglement entropy of `cos t|00⟩ + sin t|11⟩` as a function
   of `t`.
3. Bell's own local model: `λ` is uniform on a circle,
   `A = sign cos(a − λ)` and `B = −sign cos(b − λ)`. Compute `E(θ)` and
   `S` at the CHSH angles.
4. What is the ground energy of three spinless fermions in a box, in units
   of `E₁ = π²ħ²/(2mL²)`? And of three bosons?
5. Show that `E(a, b) = −a·b` for the singlet, using only its rotational
   invariance.

<details><summary>Answers</summary>

1. All three cases give `L²(1/6 − 5/(9π²)) = 0.110377 L²`. Since
   `⟨1|x|3⟩ = 0`, there is no exchange term. Only this second moment
   coincides; the distributions differ, the fermion density still
   vanishing on the diagonal.
2. `S = H₂(cos²t) = −cos²t log₂cos²t − sin²t log₂sin²t`. At `t = π/8` it is
   0.600876 bits, at `t = π/4` 1 bit.
3. `E(θ) = −1 + 2θ/π` for `0 ≤ θ ≤ π`: linear where quantum mechanics has
   `−cos θ`. At `θ = π/4` it is `−0.5` against `−0.707`. `|S| = 2`
   exactly: the model reaches the local bound but cannot pass it.
4. Fermions fill `n = 1, 2, 3`: `E = 14E₁`. Bosons all occupy `n = 1`:
   `3E₁`.
5. `(a·σ) ⊗ (b·σ)` has singlet expectation `Σ a_i b_j ⟨σ_i ⊗ σ_j⟩`. By
   invariance, `⟨σ_i ⊗ σ_j⟩ = c δ_ij`. Then `(σ·σ)` on the singlet is
   `4S₁·S₂ = 2(S² − S₁² − S₂²) = −3`, so `c = −1`.
</details>

### Test sketch

```python
x, h = qm.grid(1200, 1.0, centered=False)
f = qm.mean_square_separation(qm.two_particle_box_state(1, 2, x, "fermion"), x, h)
assert abs(f - (1/6 - 5/(8*np.pi**2) + 2*(16/(9*np.pi**2))**2)) < 2e-6
assert abs(qm.entanglement_entropy(qm.singlet_state(), (2, 2)) - 1) < 1e-12
assert abs(abs(qm.chsh_value(qm.singlet_state(), 0, np.pi/2, np.pi/4, 3*np.pi/4)) - 2*np.sqrt(2)) < 1e-13
assert max(abs(s) for _, s in qm.chsh_local_strategies()) == 2
rho_b, _, _ = qm.bob_state_after_alice_measures(qm.singlet_state(), 1.0)
assert np.allclose(rho_b, np.eye(2) / 2, atol=1e-14)
```

---

## Further reading

- A. Aspect, J. Dalibard and G. Roger, "Experimental test of Bell's inequalities using time-varying analyzers", *Phys. Rev. Lett.* 49, 1804–1807 (1982).
- J. S. Bell, "On the Einstein Podolsky Rosen paradox", *Physics Physique Fizika* 1, 195–200 (1964).
- C. M. Bender and T. T. Wu, "Anharmonic oscillator", *Phys. Rev.* 184, 1231–1260 (1969).
- C. M. Bender and T. T. Wu, "Anharmonic oscillator. II. A study of perturbation theory in large order", *Phys. Rev. D* 7, 1620–1636 (1973).
- G. Binnig, H. Rohrer, Ch. Gerber and E. Weibel, "Surface Studies by Scanning Tunneling Microscopy", *Physical Review Letters* 49, 57–61 (1982).
- M. Born, "Zur Quantenmechanik der Stoßvorgänge", *Zeitschrift für Physik* 37, 863–867 (1926).
- J. F. Clauser, M. A. Horne, A. Shimony and R. A. Holt, "Proposed experiment to test local hidden-variable theories", *Phys. Rev. Lett.* 23, 880–884 (1969).
- E. Clementi and C. Roetti, "Roothaan-Hartree-Fock atomic wavefunctions", *At. Data Nucl. Data Tables* 14, 177–478 (1974).
- E. U. Condon and G. H. Shortley, *The Theory of Atomic Spectra*, Cambridge University Press, 1935.
- C. Davisson and L. H. Germer, "Diffraction of electrons by a crystal of nickel", *Physical Review* 30, 705–740 (1927).
- L. de Broglie, "Recherches sur la théorie des quanta", *Annales de Physique* 3, 22–128 (1925).
- P. A. M. Dirac, "A new notation for quantum mechanics", *Mathematical Proceedings of the Cambridge Philosophical Society* 35, 416–418 (1939).
- F. J. Dyson, "Divergence of perturbation theory in quantum electrodynamics", *Phys. Rev.* 85, 631–632 (1952).
- B. Edlén, "The refractive index of air", *Metrologia* 2, 71–80 (1966).
- A. Einstein, "Über einen die Erzeugung und Verwandlung des Lichtes betreffenden heuristischen Gesichtspunkt", *Annalen der Physik* 17, 132–148 (1905).
- A. Einstein, B. Podolsky and N. Rosen, "Can quantum-mechanical description of physical reality be considered complete?", *Phys. Rev.* 47, 777–780 (1935).
- D. Gabor, "Theory of communication", *Journal of the Institution of Electrical Engineers* 93, 429–457 (1946).
- G. Gamow, "Zur Quantentheorie des Atomkernes", *Zeitschrift für Physik* 51, 204–212 (1928).
- W. Gerlach and O. Stern, "Der experimentelle Nachweis der Richtungsquantelung im Magnetfeld", *Zeitschrift für Physik* 9, 349–352 (1922).
- R. J. Glauber, "Coherent and Incoherent States of the Radiation Field", *Physical Review* 131, 2766–2788 (1963).
- G. H. Golub and J. H. Welsch, "Calculation of Gauss Quadrature Rules", *Mathematics of Computation* 23, 221–230 (1969).
- W. Heisenberg, "Über den anschaulichen Inhalt der quantentheoretischen Kinematik und Mechanik", *Zeitschrift für Physik* 43, 172–198 (1927).
- B. Hensen et al., "Loophole-free Bell inequality violation using electron spins separated by 1.3 kilometres", *Nature* 526, 682–686 (2015).
- T. Kato, "On the eigenfunctions of many-particle systems in quantum mechanics", *Commun. Pure Appl. Math.* 10, 151–177 (1957).
- E. H. Kennard, "Zur Quantenmechanik einfacher Bewegungstypen", *Zeitschrift für Physik* 44, 326–352 (1927).
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic Theory*, 3rd ed., Pergamon Press, 1977.
- Lord Rayleigh, "Remarks upon the law of complete radiation", *Philosophical Magazine* 49, 539–540 (1900).
- J. H. Jeans, "On the partition of energy between matter and æther", *Philosophical Magazine* 10, 91–98 (1905).
- R. A. Millikan, "A direct photoelectric determination of Planck's 'h'", *Physical Review* 7, 355–388 (1916).
- D. C. Morton, "Atomic data for resonance absorption lines. II. Wavelengths longward of the Lyman limit for heavy elements", *Astrophys. J. Suppl. Ser.* 130, 403–436 (2000).
- W. Pauli, "Zur Quantenmechanik des magnetischen Elektrons", *Zeitschrift für Physik* 43, 601–623 (1927).
- W. Pauli, "The connection between spin and statistics", *Phys. Rev.* 58, 716–722 (1940).
- M. Planck, "Ueber das Gesetz der Energieverteilung im Normalspectrum", *Annalen der Physik* 4, 553–563 (1901).
- I. I. Rabi, "Space Quantization in a Gyrating Magnetic Field", *Physical Review* 51, 652–654 (1937).
- H. Rauch, A. Zeilinger, G. Badurek, A. Wilfing, W. Bauspiess and U. Bonse, "Verification of coherent spinor rotation of fermions", *Physics Letters A* 54, 425–427 (1975).
- L. F. Richardson, "The approximate arithmetical solution by finite differences of physical problems involving differential equations, with an application to the stresses in a masonry dam", *Philosophical Transactions of the Royal Society A* 210, 307–357 (1911).
- H. P. Robertson, "The uncertainty principle", *Physical Review* 34, 163–164 (1929).
- E. Schrödinger, "Quantisierung als Eigenwertproblem (Erste Mitteilung)", *Annalen der Physik* 79, 361–376 (1926).
- E. Schrödinger, "Der stetige Übergang von der Mikro- zur Makromechanik", *Die Naturwissenschaften* 14, 664–666 (1926).
- A. Tonomura, J. Endo, T. Matsuda, T. Kawasaki and H. Ezawa, "Demonstration of single-electron buildup of an interference pattern", *American Journal of Physics* 57, 117–120 (1989).
- B. S. Tsirelson (Cirel'son), "Quantum generalizations of Bell's inequality", *Lett. Math. Phys.* 4, 93–100 (1980).
- R. Tsu and L. Esaki, "Tunneling in a finite superlattice", *Applied Physics Letters* 22, 562–564 (1973).
- G. E. Uhlenbeck and S. Goudsmit, "Ersetzung der Hypothese vom unmechanischen Zwang durch eine Forderung bezüglich des inneren Verhaltens jedes einzelnen Elektrons", *Die Naturwissenschaften* 13, 953–954 (1925).
- J. von Neumann and E. P. Wigner, "Über das Verhalten von Eigenwerten bei adiabatischen Prozessen", *Physikalische Zeitschrift* 30, 467–470 (1929).
- S. A. Werner, R. Colella, A. W. Overhauser and C. F. Eagen, "Observation of the Phase Shift of a Neutron Due to Precession in a Magnetic Field", *Physical Review Letters* 35, 1053–1055 (1975).
