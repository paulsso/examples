# Chapter 2 — The Wave Function and the Schrödinger Equation

[Chapter 1](01-planck-and-photons.md) ended with a puzzle. Electrons sent one at a time through two slits land at single points on a screen, like particles, yet the points pile up into interference fringes, like a wave. Something passes through both slits and adds with a phase, and something else arrives at one place. This chapter gives that something a name and an equation. The name is the *wave function* `ψ(x, t)`, a complex number at every point of space. The equation is Schrödinger's, which says how `ψ` changes in time. Together they replace Newton's `F = ma` for everything small.

The chapter answers four questions. What does `ψ` mean? Where does the equation come from? What does a free particle do? And how does probability flow?

By the end you will be able to compute probabilities from a wave function, tell which of its phases are physical, separate the Schrödinger equation into stationary states, derive how a free packet spreads, compute the probability current, and propagate a packet on a grid, exactly by FFT or approximately by finite differences with an error you can predict. [Chapter 3](03-uncertainty.md) turns the phase gradient into the momentum operator and the spreading into the uncertainty principle; Chapters [4](04-square-wells.md) and [5](05-harmonic-oscillator.md) solve the eigenvalue problem `Hφ = Eφ` of [§2.2.3](#223-stationary-states); [Chapter 6](06-tunneling.md) uses the current of [§2.4](#24-probability-current-and-the-grid) to define transmission.

Units are `ħ = m = 1` in every grid calculation, as the docstrings of the course module `qm.py` say; Examples 2.7 and 2.18 and a few exercises use SI units, and say so. The program `book/examples/ch02.py` prints and checks every number below, and the notebook `notebooks/ch02-schrodinger-equation.ipynb` draws the pictures described here in words.

## 2.1 The Wave Function and the Born Rule

Classical mechanics describes a particle by two numbers, a position and a velocity. Quantum mechanics describes it by a whole function. [§2.1.1](#211-probability-from-the-wave-function) reads the modulus of that function, which gives probabilities. [§2.1.2](#212-phase-what-can-and-cannot-be-measured) reads its phase, which gives none directly but steers everything.

### 2.1.1 Probability from the Wave Function

The wave function `ψ(x, t)` assigns a complex number to every point `x` at every instant `t`. Everything that can be known about the particle is in it. The first task is to learn to read it.

#### A Complex Number at Every Point

Picture a wave function as an arrow (a phasor, as in AC circuit theory) planted at every point of the line: its length is the modulus `|ψ|`, its direction the phase. Where the arrows are long the particle is likely to be found. Where they turn quickly as `x` advances, the particle has a large momentum ([§2.1.2](#212-phase-what-can-and-cannot-be-measured)).

Born (1926) gave the rule that connects `ψ` to experiment. If the position is measured at time `t`, the probability of finding the particle in `[x, x + dx]` is

    P(x ≤ X ≤ x + dx) = |ψ(x, t)|² dx.

So `ρ = |ψ|² = ψ*ψ` is a *probability density*, a probability per unit length. The particle is found somewhere with certainty, so

    ∫ |ψ(x, t)|² dx = 1   (over the whole line),

and a wave function that satisfies this is *normalized*. In one dimension `ψ` has units of `(length)^{−1/2}`.

The rule does not say where any single particle will land; it says how often, in many identical experiments, it lands in each interval. That is the double slit of [§1.4.2](01-planck-and-photons.md#142-one-particle-at-a-time): each electron makes one dot, and the dots accumulate into `|ψ|²`. A rain-probability map is a fair analogy: a smooth field, while tomorrow it either rains at your house or not. `|ψ|²` is not a picture of a smeared-out particle.

The course builds its first wave function with `gaussian_packet`:

```python
def gaussian_packet(x, sigma0, k0=0.0, x0=0.0):
    x = np.asarray(x, dtype=float)
    return (2 * np.pi * sigma0**2) ** -0.25 * np.exp(-(x - x0) ** 2 / (4 * sigma0**2) + 1j * k0 * x)
```

In formulas, `ψ(x, 0) = (2πσ₀²)^{−1/4} exp(−(x − x₀)²/(4σ₀²) + ik₀x)`. The modulus is a Gaussian bump at `x₀`. The factor `e^{ik₀x}` is pure phase: it turns the arrows at the rate `k₀` per unit length. The `4σ₀²` is chosen so that `|ψ|² ∝ exp(−(x − x₀)²/(2σ₀²))` is the normal distribution with standard deviation `σ₀`.

**Example 2.1** (A normalized Gaussian on a grid). The chapter's standard packet has `σ₀ = 1` and `k₀ = 2`, sampled on `fft_periodic_grid(4096, 200.0)`: 4096 points covering `[−100, 100)`. The function `position_moments` returns the norm `Σ|ψ_j|² dx`, the mean `⟨x⟩` and the spread `Δx`, the standard deviation of `|ψ|²`:

```text
--- Example 2.1: A normalized Gaussian on a grid
grid N = 4096, L = 200, dx = 0.0488281; sigma0 = 1, k0 = 2
norm = 1.00000000   <x> = 0.00000000   Delta x = 1.00000000
peak density |psi(0)|^2 = 0.39894228   1/sqrt(2 pi sigma0^2) = 0.39894228
```

The norm is one, the spread is `σ₀`, and the peak density is that of a normal distribution; a plain Riemann sum is this accurate because the Gaussian is smooth and dies out long before the grid ends. The value `k₀ = 2` appears nowhere: none of these quantities sees the phase.

#### The Born Rule for an Interval

For a finite interval the probabilities of its pieces add:

    P(a ≤ X ≤ b) = ∫_a^b |ψ(x, t)|² dx.

For the Gaussian this is an integral of a normal density, and with `erf(z) = (2/√π)∫₀^z e^{−s²} ds` it gives `P(|X| ≤ cσ₀) = erf(c/√2)`.

**Example 2.2** (The Born rule for an interval). The program integrates `|ψ|²` of the standard packet with `scipy.integrate.quad`:

```text
--- Example 2.2: The Born rule for an interval
P(-1 < x < 1) = 0.68268949   erf(1/sqrt 2)       = 0.68268949
P(-2 < x < 2) = 0.95449974   erf(sqrt 2)         = 0.95449974
P(x > 3)      = 0.00134990   erfc(3/sqrt 2) / 2  = 0.00134990
```

These are the 68–95–99.7 numbers of statistics, with a physical reading: of a thousand electrons prepared in this state, about 683 are found within one unit of the origin and one or two beyond `x = 3`. The probability does not express ignorance of a position the particle already had; [Chapter 12](12-entanglement-and-bell.md) shows, with Bell's theorem, that no *local* hidden variables, values fixed in advance and carried by each particle, reproduce all the predictions of quantum mechanics.

Two mistakes are common. One is to integrate `ψ` instead of `|ψ|²`; the result is a complex number with no probabilistic meaning. The other is to compute `ψ²` without the conjugate. The density is always `ψ*ψ`, real and non-negative.

#### Normalizable States

Not every function can be a wave function. `∫|ψ|² dx` must be finite, so that a constant can scale it to one. Such functions are *square-integrable*, and they form the space `L²` that [Chapter 7](07-two-level-systems.md) treats as a vector space. Because the Schrödinger equation contains `∂²ψ/∂x²`, physical states are also continuous, with continuous slopes except where the potential is infinite (an infinite wall, or the delta function of [§4.3.1](04-square-wells.md#431-the-limit-of-a-narrow-deep-well)). Decay at large `|x|` is necessary but not sufficient: the density must fall off fast enough for its integral to converge.

**Example 2.3** (Normalizable and non-normalizable). The program integrates `|ψ|²` for three candidate wave functions, `e^{−|x|}`, `(1 + x²)^{−1/2}` and `(1 + x²)^{−1/4}` (the column headings), whose densities are `e^{−2|x|}`, `1/(1 + x²)` and `1/√(1 + x²)`, over `[−L, L]`:

```text
--- Example 2.3: Normalizable and non-normalizable
    L    exp(-|x|)    (1+x^2)^(-1/2)   (1+x^2)^(-1/4)
     10   1.000000     2.942255         5.996446
    100   1.000000     3.121593         10.596685
   1000   1.000000     3.139593         15.201805
  limit   1            pi = 3.141593    diverges like 2 ln(2L)
```

The first is already normalized. The second converges to `π`, so `(1 + x²)^{−1/2}/√π` is a legitimate state despite its long tails. The third grows like `2 ln(2L)`, adding about `2 ln 10 = 4.6` for every tenfold increase of `L`, and no constant can normalize it.

The plane wave `e^{ikx}` is the most important non-normalizable function: its density is 1 everywhere. It describes a beam filling all space, not one particle. We use plane waves constantly as building blocks ([§2.3](#23-the-free-gaussian-wave-packet)) and idealized beams ([Chapter 6](06-tunneling.md)), but a real particle is a normalizable superposition of them, a wave packet. Alternatively one puts the system in a large box of length `L` and normalizes there, `ψ = e^{ikx}/√L`.

#### Exercises

**Exercise 2.1.** Find the constant `A > 0` that normalizes `ψ(x) = A x e^{−x²/2}` on the whole line. (This is the first excited state of the oscillator of [Chapter 5](05-harmonic-oscillator.md), in its natural units.)

<details><summary>Answer</summary>

`∫x² e^{−x²} dx = √π/2`, so `A² √π/2 = 1` and `A = (2/√π)^{1/2} = 1.0622519`. The program checks the normalization by quadrature.

</details>

**Exercise 2.2.** Using Example 2.2, find the probability that the standard packet is found between `x = 1` and `x = 2`. Why can you use the numbers for symmetric intervals?

<details><summary>Answer</summary>

The density is even about 0, so `P(1 < X < 2) = [P(|X| < 2) − P(|X| < 1)]/2 = (0.95449974 − 0.68268949)/2 = 0.1359051`. The program confirms this by direct quadrature.

</details>

**Exercise 2.3.** In SI units, what are the units of `ψ` for one particle in one dimension? In three dimensions? Why can't `ψ` itself be a probability?

<details><summary>Answer</summary>

`|ψ|² dx` is dimensionless, so `ψ` has units `m^{−1/2}` in one dimension and `m^{−3/2}` in three. A probability must be real and non-negative; `ψ` is complex with an arbitrary global phase ([§2.1.2](#212-phase-what-can-and-cannot-be-measured)), so only a phase-independent quantity like `|ψ|²` can be a frequency of outcomes.

</details>

### 2.1.2 Phase: What Can and Cannot Be Measured

The Born rule uses only `|ψ|`, and it is tempting to conclude that the phase carries no physics. That is half right. A constant added to the angle of every arrow is invisible. Everything else about the phase, its differences from place to place and from component to component, is physical.

#### A Global Phase Changes Nothing

Multiply a wave function by a constant of modulus one, `ψ → e^{iα}ψ`. Every arrow turns by the same angle, and `|e^{iα}ψ|² = |ψ|²` everywhere. Because the Schrödinger equation is linear ([§2.2.2](#222-linearity-and-superposition)), `e^{iα}ψ(t)` is a solution whenever `ψ(t)` is, so the phase rides along forever. Every measurable quantity is an integral `∫ψ*(…)ψ dx` ([Chapter 3](03-uncertainty.md)), in which `e^{−iα}` and `e^{iα}` cancel. A state is therefore a *ray*, not a vector: the whole family `{e^{iα}ψ}` is one physical state. Think of a clock whose numerals have been rubbed off: you can read the angle between two hands, but not the time, and turning the whole dial changes nothing you can read.

**Example 2.4** (A global phase changes nothing). The program evolves the standard packet to `t = 3` (with `free_evolve_fft`, [§2.3.1](#231-solving-the-free-particle-in-fourier-space)), multiplies it by `e^{1.234i}`, and compares everything it can compute:

```text
--- Example 2.4: A global phase changes nothing
alpha = 1.234; at t = 3, x = 6.0059:
  psi          = +0.340047 -0.325054i
  e^(i alpha) psi = +0.419166 +0.213524i
  change in (norm, <x>, Delta x): < 1e-14;  in integral of j: < 1e-14
  change in |psi~(k)|^2 (relative): < 1e-14;  in the state 2 time units later: < 1e-14
```

At `x ≈ 6` the two complex numbers differ, yet the norm, moments, current, momentum distribution and the state two time units later agree to round-off. Two arrays in the computer, one physical state.

#### Relative Phase Is Physical

Things change as soon as a state is a sum of parts. For `ψ = (φ₁ + e^{iα}φ₂)/√2`, `α` is a *relative* phase, and

    |ψ|² = ½(|φ₁|² + |φ₂|²) + Re(φ₁* φ₂ e^{iα}).

The last term, the *interference term*, depends on `α`. In the double slit, the relative phase of the waves from the two slits places the fringes.

The cleanest test uses the infinitely deep box of [Chapter 4](04-square-wells.md), on `[0, L]`, whose two lowest states are `φ_n = √(2/L) sin(nπx/L)`. `φ₁` is a single arch; `φ₂` is positive on the left half and negative on the right. Adding them piles amplitude on the left; subtracting them (`α = π`) piles it on the right.

**Example 2.5** (Relative phase moves the particle). With `L = 1`, the program integrates the density of `(φ₁ + e^{iα}φ₂)/√2`:

```text
--- Example 2.5: Relative phase moves the particle
psi = (phi_1 + e^(i alpha) phi_2)/sqrt 2 in a box [0, 1]
  alpha     <x>/L       P(left half)   |c1|^2  |c2|^2
  0        0.319873    0.924413       0.5     0.5
  pi/2     0.500000    0.500000       0.5     0.5
  pi       0.680127    0.075587       0.5     0.5
  x12 = -16/(9 pi^2) = -0.180127;  integral of phi_1 phi_2 over the left half = 4/(3 pi) = 0.424413
```

The weights `|c₁|² = |c₂|² = ½` are the same in every row, yet with `α = 0` the particle is on the left half 92% of the time, and with `α = π` on the right half 92% of the time. In formulas, `⟨x⟩ = L/2 + x₁₂ cos α` with `x₁₂ = ∫xφ₁φ₂ dx = −16L/(9π²)`, and `P_left = ½ + (4/(3π)) cos α`. [§2.2.3](#223-stationary-states) shows that time evolution turns `α` steadily, so the particle sloshes from side to side. Two arrows of equal length add to twice the length or cancel, depending only on the angle between them: that is all of interference, and why the phase cannot be thrown away.

#### The Phase Gradient Carries Momentum

The other physical part of the phase is its change from point to point. A plane wave `e^{ik₀x}` has a phase growing by `k₀` per unit length, and de Broglie's `p = ħk` gives it momentum `ħk₀`. The rate at which the arrows turn along `x` is the momentum.

For a general state the mean momentum is

    ⟨p⟩ = ∫ ψ*(x) (−iħ ∂ψ/∂x) dx,

which [§3.2.1](03-uncertainty.md#321-the-momentum-operator) derives as the expectation value of the operator `p̂ = −iħ∂/∂x`. Write `ψ = g(x) e^{ik₀x}` with a real envelope `g`. Then `−iħψ′ = ħk₀ψ − iħg′e^{ik₀x}`, and

    ⟨p⟩ = ħk₀ ∫ g² dx − iħ ∫ g g′ dx = ħk₀ − (iħ/2)[g²]_{−∞}^{∞} = ħk₀.

The envelope contributes nothing; the momentum is all in the phase gradient.

**Example 2.6** (The phase gradient carries momentum). The program computes `⟨p⟩` (units `ħ = 1`) by the derivative formula, with the derivative taken by FFT, and from the momentum distribution of `momentum_spread_fft` ([Chapter 3](03-uncertainty.md)). The last row uses the envelope `sech(x)/√2` with `k₀ = −1.5`:

```text
--- Example 2.6: The phase gradient carries momentum
  state                        k0     <p> derivative   <p> Fourier
  Gaussian, sigma0 = 1          0.0    +0.00000000      +0.00000000
  Gaussian, sigma0 = 1          2.0    +2.00000000      +2.00000000
  Gaussian, sigma0 = 1          5.0    +5.00000000      +5.00000000
  sech(x)/sqrt 2               -1.5    -1.50000000      -1.50000000
```

Multiplying any real envelope by `e^{ik₀x}` gives exactly `ħk₀`, whatever its shape and sign. A real wave function cannot carry a mean momentum; [§2.3.2](#232-spreading-chirp-and-the-classical-limit) shows that a real packet spreads without moving, and [§2.4.1](#241-the-continuity-equation) that it carries no net current.

#### Exercises

**Exercise 2.4.** Show that `⟨x⟩`, `Δx` and `⟨p⟩` are unchanged when `ψ` is replaced by `e^{iα}ψ` with constant real `α`. What changes if `α` depends on `x`?

<details><summary>Answer</summary>

Each is an integral of `ψ*(…)ψ`; with constant `α` the factors cancel, also under `∂/∂x`. If `α = α(x)`, the derivative gives an extra term: `⟨p⟩ → ⟨p⟩ + ħ∫|ψ|² α′(x) dx`. A position-dependent phase is physical; it changes the momentum.

</details>

**Exercise 2.5.** For the box state of Example 2.5, find `α` such that `P_left = 0.75`. Can any `α` put the particle on the left half with certainty?

<details><summary>Answer</summary>

`½ + (4/(3π)) cos α = 0.75` gives `cos α = 3π/16 = 0.589`, `α = ±0.941`. The largest value is `½ + 4/(3π) = 0.9244`, at `α = 0`. Certainty needs more states: a state confined to the left half is a sum of infinitely many box states.

</details>

**Exercise 2.6.** Show that `⟨p⟩ = 0` for every real normalizable `ψ`.

<details><summary>Answer</summary>

For real `ψ`, `⟨p⟩ = −iħ∫ψψ′ dx = −(iħ/2)[ψ²]_{−∞}^{∞} = 0`. A real wave function has no phase gradient (its phase is 0 or `π`), so nothing carries momentum; the `k₀ = 0` row of Example 2.6 is this case.

</details>

## 2.2 The Schrödinger Equation

A wave function at one instant is not enough; physics must say how it changes. Newton's law takes a position and a velocity and returns an acceleration. Schrödinger's equation takes a wave function and returns its rate of change. [§2.2.1](#221-from-plane-waves-to-a-wave-equation) motivates the equation from the quantum relations of [Chapter 1](01-planck-and-photons.md), [§2.2.2](#222-linearity-and-superposition) draws out the consequences of its linearity, and [§2.2.3](#223-stationary-states) separates it for time-independent potentials, which turns quantum dynamics into an eigenvalue problem.

### 2.2.1 From Plane Waves to a Wave Equation

Schrödinger (1926) did not derive his equation from anything more basic; no one can. It is the simplest equation consistent with what was known, and a century of tests support it.

#### Planck and de Broglie in One Wave

[§1.3.2](01-planck-and-photons.md#132-diffraction-and-the-matter-wave) put `E = ħω` and `p = ħk` into one plane wave, `ψ(x, t) = e^{i(kx − ωt)}`, and noted that it satisfies a wave equation. Here we take that equation seriously. On the plane wave, `iħ ∂ψ/∂t = ħωψ = Eψ` and `−iħ ∂ψ/∂x = ħkψ = pψ`: the derivatives act as multiplication by energy and momentum, the seed of the operators of [Chapter 3](03-uncertainty.md). For a free particle `E = p²/(2m)`, and a second derivative brings down `p²`, so the plane wave satisfies

    iħ ∂ψ/∂t = −(ħ²/2m) ∂²ψ/∂x²

exactly when `ω(k) = ħk²/(2m)`, the free-particle *dispersion relation*. This is the free Schrödinger equation: one time derivative, two space derivatives, an asymmetry forced by `E ∝ p²`. A wave with `ω ∝ k²` is *dispersive*: different wavelengths travel at different speeds, so a packet changes shape as it goes ([§2.3](#23-the-free-gaussian-wave-packet)). Its crests move at the *phase velocity* `ω/k = p/(2m)`, and a packet at the *group velocity* `dω/dk = p/m`, the classical velocity. Nothing observable moves at the phase velocity.

**Example 2.7** (An electron of 1 eV as a plane wave, SI). Example 1.21 did this for 100 eV; at 1 eV the program computes `p = √(2mE)`, the wave number, wavelength and angular frequency, and the three velocities, the group velocity by differentiating `ω(k)` numerically:

```text
--- Example 2.7: An electron of 1 eV as a plane wave (SI)
k = p/hbar = 5.1232e+09 1/m;  lambda = 2 pi/k = 1.2264 nm  (qm.de_broglie_wavelength: 1.2264 nm)
omega = E/hbar = 1.5193e+15 rad/s;  f = 2.4180e+14 Hz
particle speed p/m      = 5.9310e+05 m/s
phase velocity omega/k  = 2.9655e+05 m/s   (ratio to p/m: 0.500000)
group velocity d omega/dk = 5.9310e+05 m/s   (ratio to p/m: 1.000000)
```

The wavelength agrees with `de_broglie_wavelength`, and every quantity scales from Example 1.21 as `√E` or `E`. The frequency, `2.4 × 10¹⁴ Hz`, would be infrared light, but it is not observable: shifting the zero of energy (Example 2.8) changes it at will. The group velocity is the classical speed of a 1 eV electron, 593 km/s, and the crests drift at half of it.

#### Adding a Potential

With a potential, `E = p²/(2m) + V(x)`, and Schrödinger added `V` as a multiplication:

    iħ ∂ψ/∂t = −(ħ²/2m) ∂²ψ/∂x² + V(x, t)ψ ≡ Hψ.

The operator `H = −(ħ²/2m)∂²/∂x² + V(x)` is the *Hamiltonian*, mirroring the classical `p²/(2m) + V`: kinetic energy becomes a second derivative, potential energy a multiplication. This is the time-dependent Schrödinger equation, the central equation of the course. The recipe motivates it and no more, since a plane wave is not a solution when `V` varies; it earns its place by its predictions, from tunnelling ([Chapter 6](06-tunneling.md)) to the hydrogen spectrum ([Chapter 10](10-hydrogen.md)).

A quick consistency check is a *constant* potential `V₀`, which classically exerts no force. If `ψ₀` solves the free equation, then `ψ_V = e^{−iV₀t/ħ}ψ₀` solves the equation with `V = V₀`: differentiating the extra factor produces exactly the extra term `V₀ψ_V`. A constant potential multiplies the state by a global phase.

**Example 2.8** (A constant potential only turns the phase). The program builds `fd_hamiltonian` ([§2.4.2](#242-exact-and-naive-propagation)) on 599 points with `h = 0.1`, with `V = 0` and with `V = 0.7`, and evolves the same packet to `t = 2` with `evolve`, which diagonalizes `H` and applies `e^{−iHt/ħ}`:

```text
--- Example 2.8: A constant potential only turns the phase
fd_hamiltonian on 599 points, h = 0.100; V0 = 0.7, t = 2
  max |psi_V - e^(-i V0 t) psi_0| < 1e-12;  max |rho_V - rho_0| < 1e-12
  phase of <psi_0(t)|psi_V(t)> = -1.40000000 rad  (-V0 t = -1.4)
```

The two states differ only by `e^{−iV₀t}`, and their densities agree to round-off. Only differences of potential, that is forces, are physical, as in classical mechanics. The absolute frequency `E/ħ` shifts with the zero of energy and is not measurable; the frequency *differences* of [§2.2.3](#223-stationary-states) are.

#### First Order in Time

The equation contains `∂ψ/∂t` and no higher time derivative. Given `ψ(x, 0)`, the right side gives the rate of change and the future follows: the wave function at one instant is the complete initial condition. Newton's `mẍ = F` needs both `x(0)` and `ẋ(0)`; a vibrating string needs both its shape and its velocity. Schrödinger's equation needs only the shape, but the shape is complex, and its phase carries what the classical velocity carries ([§2.1.2](#212-phase-what-can-and-cannot-be-measured)). One complex function holds as much as two real ones.

The solution is `ψ(t) = U(t)ψ(0)` with `U(t) = e^{−iHt/ħ}`. Evolutions compose, `U(t₁)U(t₂) = U(t₁ + t₂)`, like successive rotations, and `U(−t)` undoes `U(t)`.

**Example 2.9** (The present fixes the future, and the past). The program evolves the standard packet to `t = 10`, where it is five times wider, and back again; checks composition; and repeats the round trip with the finite-difference `evolve`:

```text
--- Example 2.9: The present fixes the future, and the past
forward to t = 10: Delta x = 5.09901951;  back to t = 0: Delta x = 1.00000000
  FFT: max |U(-10) U(10) psi0 - psi0| < 1e-13;  max |U(6) U(4) psi0 - U(10) psi0| < 1e-13
  fd_hamiltonian, evolve: max |U(-5) U(5) psi - psi| < 1e-12
```

The spreading is completely undone. Nothing was lost, because the evolution itself is deterministic; probability enters only through the Born rule, when a measurement is made. Exercise 2.21 builds a packet "spread backward" and watches it focus.

#### Exercises

**Exercise 2.7.** Show that `e^{i(kx + ωt)}` with `ω = ħk²/(2m) > 0` does not satisfy the free Schrödinger equation, while `e^{−i(kx + ωt)}` does. Which way does the second move?

<details><summary>Answer</summary>

For `e^{i(kx + ωt)}`, `iħ∂_tψ = −ħωψ` while the right side is `(ħ²k²/2m)ψ`; they agree only if `ω < 0`. For `e^{−i(kx + ωt)}`, `iħ∂_tψ = ħωψ` and the right side is again `(ħ²k²/2m)ψ`, so it is a solution. Its phase is constant where `x = −(ω/k)t`: it moves in the `−x` direction, with momentum `−ħk`. Solutions always turn as `e^{−iEt/ħ}`; the direction of motion is set by the spatial phase gradient.

</details>

**Exercise 2.8.** Repeat Example 2.7 for a thermal neutron (mass `1.675 × 10⁻²⁷ kg`) of 0.025 eV: find `λ`, the group velocity and the phase velocity.

<details><summary>Answer</summary>

`p = √(2mE) = 3.66 × 10⁻²⁴ kg m/s`, so `λ = h/p = 0.1809 nm`, comparable to atomic spacings, which is why slow neutrons diffract from crystals. The group velocity is `p/m = 2187 m/s`, the phase velocity half of it, 1093 m/s.

</details>

**Exercise 2.9.** Show that `ψ_V = e^{−iV₀t/ħ}ψ₀` solves the equation with `H + V₀` if `ψ₀` solves it with `H`. Why does this fail for a potential `V(x)` that depends on position, and what is the physical difference?

<details><summary>Answer</summary>

`iħ∂_tψ_V = V₀ψ_V + e^{−iV₀t/ħ}Hψ₀ = (H + V₀)ψ_V`, because `H` commutes with the constant factor. With `e^{−iV(x)t/ħ}` the kinetic term differentiates the factor, and the phase gradient `−V′(x)t/ħ` grows in time. By [§2.1.2](#212-phase-what-can-and-cannot-be-measured) that is a momentum changing at the rate `−V′`: Newton's force. A non-uniform potential pushes; a uniform one does not.

</details>

### 2.2.2 Linearity and Superposition

The Schrödinger equation is *linear*: `ψ` appears only to the first power. If `ψ_a` and `ψ_b` are solutions, so is `aψ_a + bψ_b` for any complex `a` and `b`, and `U(t)(aψ_a + bψ_b) = aU(t)ψ_a + bU(t)ψ_b`: each part evolves as if the other were absent. Classical waves superpose the same way. What is new is that the superposition is the state of a *single* particle. A particle in `(ψ_a + ψ_b)/√2`, with `ψ_a` on the left and `ψ_b` on the right, is neither half here and half there nor secretly in one of the two; it is in a third state, which interference can reveal. (The program confirms that `free_evolve_fft` is linear to `10⁻¹³`.)

#### Two Packets Interfere

When superposed parts overlap, the density is not the sum of their densities:

    |(ψ_a + ψ_b)/√2|² = ½|ψ_a|² + ½|ψ_b|² + Re(ψ_a* ψ_b).

The cross term can double the density or cancel it. Send two identical packets towards each other with momenta `±ħk₀`. Where they overlap, `e^{ik₀x}` and `e^{−ik₀x}` combine into a standing wave `2cos(k₀x)`, whose square has zeros spaced `π/k₀` apart, half the de Broglie wavelength. This is the double-slit pattern of [§1.4.1](01-planck-and-photons.md#141-the-two-slit-pattern) in one dimension: there the two waves meet at a small angle, here head on.

**Example 2.10** (Two packets interfere). Packets with `σ₀ = 1` and `k₀ = ±4` start at `x = ∓10` and meet at `x = 0` at `t = 2.5`. The program locates the dark and bright fringes:

```text
--- Example 2.10: Two packets interfere
sigma0 = 1, k0 = +-4, starting at x0 = -+10; they meet at x = 0 when t = 2.5
  rho(0) / [(|psi_a|^2 + |psi_b|^2)/2] at x = 0: 2.00000000
  dark fringes near the centre: -2.7489, -1.9635, -1.1781, -0.3927, +0.3927, +1.1781, +1.9635, +2.7489
  mean spacing of the dark fringes 0.785398;  pi/k0 = 0.785398
  rho at x = pi/(2 k0) = 0.392699: < 1e-15
  bright fringes: +0.0000, +0.7761, +1.5522, +2.3283 (pulled inward by the envelope)
  at t = 5 the packets have passed through each other: P(x < 0) = 0.50000000
```

At the centre the density is exactly twice the sum of the two densities. The dark fringes are exact zeros at `x = (n + ½)π/k₀`, spaced `π/k₀ = 0.785398`. The bright fringes sit at 0.7761 rather than 0.7854, because the density is `cos²(k₀x)` times an envelope falling away from the centre, and the product peaks slightly inward. Zeros are robust against a smooth envelope; peaks are not, which is why careful fringe measurements locate the dark lines.

By `t = 5` the packets have passed through each other unchanged and the probability is split evenly. The norm stays one throughout: interference moves probability around but never creates or destroys it.

#### Why the i

Remove the `i` from the Schrödinger equation and it becomes `∂ψ/∂t = (ħ/2m)∂²ψ/∂x²`, the *heat* or diffusion equation, which describes ink spreading in water. It also spreads a Gaussian; what does the `i` add?

In Fourier space the answer is immediate. Over a time `t`, a plane wave `e^{ikx}` is multiplied by `e^{−iħk²t/(2m)}` under the Schrödinger equation and by `e^{−ħk²t/(2m)}` under the heat equation. The first has modulus one: each component only turns. The second is real and less than one: each component decays, short wavelengths fastest. The heat equation smooths and forgets; the Schrödinger equation forgets nothing, as Example 2.9 showed.

**Example 2.11** (Why the i: Schrödinger against the heat equation). The program evolves the standard Gaussian, at rest and with `k₀ = 2`, to `t = 2` under both equations (`ħ = m = 1`), each by multiplying the Fourier components by its factor:

```text
--- Example 2.11: Why the i: Schrodinger against the heat equation
  equation       k0    norm at t = 2    closed form
  Schrodinger     0    1.00000000       1
  heat            0    0.70710678       0.70710678
  Schrodinger     2    1.00000000       1
  heat            2    0.01295111       0.01295111
```

The Schrödinger norm stays one. The heat-equation norm falls to `1/√2` for the packet at rest and to 1.3% for the moving one: diffusion kills the large wave numbers that carry the motion. The closed form is derived in Exercise 2.12. The `i` turns damping into oscillation, and it is why the solutions are complex: a real state of the heat equation stays real, while a real state of the Schrödinger equation at once acquires the complex chirp of [§2.3.2](#232-spreading-chirp-and-the-classical-limit).

#### Exercises

**Exercise 2.10.** Suppose the equation had an extra term `g|ψ|²ψ` (such equations describe Bose–Einstein condensates, approximately). Show that superposition fails. Is the norm still constant?

<details><summary>Answer</summary>

For `ψ_a + ψ_b` the extra term `g|ψ_a + ψ_b|²(ψ_a + ψ_b)` contains cross terms like `g|ψ_a|²ψ_b` that the separate equations lack, so the sum is not a solution. The norm is still conserved for real `g`: `g|ψ|²` acts as a real potential, and the derivation of [§2.4.1](#241-the-continuity-equation) goes through. Linearity and conservation of probability are separate properties.

</details>

**Exercise 2.11.** Predict the dark-fringe spacing in Example 2.10 for `k₀ = ±2`. Would more or fewer fringes be visible?

<details><summary>Answer</summary>

`π/k₀ = π/2 = 1.5708`, twice as wide. The overlap region, a few `σ(t)` wide, is about the same, so fewer fringes fit. For `k₀ ≲ 1/σ₀` the fringes would be no finer than the envelope.

</details>

**Exercise 2.12.** Derive the heat-equation norm of Example 2.11, using `|ψ̃(k)|² ∝ exp(−2σ₀²(k − k₀)²)` ([§2.3.1](#231-solving-the-free-particle-in-fourier-space)) and the factor `e^{−k²t}` the heat equation applies to `|ψ̃|²` (`ħ = m = 1`).

<details><summary>Answer</summary>

The norm is `∫e^{−2σ₀²(k−k₀)² − k²t} dk / ∫e^{−2σ₀²(k−k₀)²} dk`. Completing the square, the exponent is `−(2σ₀² + t)(k − k₁)² − 2σ₀²k₀²t/(2σ₀² + t)`, so the ratio is `√(2σ₀²/(2σ₀² + t)) exp(−2σ₀²k₀²t/(2σ₀² + t))`. For `σ₀ = 1`, `t = 2`: `0.70710678` at `k₀ = 0` and `0.70710678 e^{−4} = 0.01295111` at `k₀ = 2`.

</details>

### 2.2.3 Stationary States

Most potentials of interest, the box, the oscillator, the atom, do not change with time. Then the Schrödinger equation separates into a time part, solved once and for all, and a space part that is an eigenvalue problem. This is the workhorse of the subject.

#### Separation of Variables

Try `ψ(x, t) = φ(x)T(t)`. Substituting and dividing by `φT` gives `iħT′/T = (Hφ)/φ`. The left side depends only on `t`, the right only on `x`, so both equal a constant `E`. Then `T = e^{−iEt/ħ}`, and

    Hφ = Eφ,    i.e.   −(ħ²/2m) φ″(x) + V(x)φ(x) = Eφ(x),

the *time-independent Schrödinger equation*, an eigenvalue equation for the energy `E`. Boundary conditions allow only certain `E`; Chapters [4](04-square-wells.md) and [5](05-harmonic-oscillator.md) find them.

A solution `φ(x)e^{−iEt/ħ}` is a *stationary state*. Its density `|φ|²` does not depend on time, because the time factor is a global phase: every arrow turns at the same rate `E/ħ`, like clocks all set going together. An atom in a stationary state therefore does not radiate, which removes the classical puzzle of why orbiting electrons do not spiral into the nucleus.

**Example 2.12** (A stationary state only turns its phase). The box `[0, 1]` (`ħ = m = 1`) is discretized by `fd_hamiltonian` on 399 points, and `eigenstates` returns its lowest eigenvector `φ₁`. The program evolves `φ₁` to `t = 0.3` and projects back onto `φ₁`:

```text
--- Example 2.12: A stationary state only turns its phase
box [0, 1], fd_hamiltonian on 399 points, h = 1/400
  E_1 = 4.93477683   lattice (1 - cos(pi h))/h^2 = 4.93477683   continuum pi^2/2 = 4.93480220
  t = 0.3: max |rho(t) - rho(0)| < 1e-12;  <phi_1|psi(t)> = 1.00000000 e^(i -1.48043305)
  -E_1 t = -1.48043305
```

The density is unchanged to round-off, and the overlap `∫φ₁*ψ(t) dx` has modulus 1 and phase exactly `−E₁t`. The grid energy is the exact matrix eigenvalue `(1 − cos πh)/h²`, slightly below the continuum `π²/2`; the computational-physics book, §11.2, explains this lattice error, and [§2.4.2](#242-exact-and-naive-propagation) meets its time-dependent version.

#### Expanding in Eigenstates

Motion appears when stationary states are superposed. The eigenfunctions `φ_n` of a Hermitian `H` are orthonormal, `∫φ_m*φ_n dx = δ_mn`, and complete: any normalizable `ψ(x, 0) = Σ c_n φ_n(x)`, with

    c_n = ∫ φ_n*(x) ψ(x, 0) dx.

By linearity each term evolves with its own phase:

    ψ(x, t) = Σ_n c_n φ_n(x) e^{−iE_n t/ħ}.

Diagonalize `H` once, then turn each coefficient: the module's `evolve` does exactly that with a matrix:

```python
def evolve(hamiltonian, psi0, t, hbar=1.0):
    w, v = linalg.eigh(hamiltonian)
    return v @ (np.exp(-1j * w * t / hbar) * (v.conj().T @ psi0))
```

Read right to left: `v.conj().T @ psi0` computes the `c_n`, the exponential turns them, and `v @` sums the series. In a piano chord each string likewise vibrates at its own frequency, and the `c_n` say how hard each key was struck. The probabilities `|c_n|²` of measuring `E_n` add to one and never change.

**Example 2.13** (Expanding a parabola in box states). In the box `[0, 1]` take `ψ(x, 0) = √30 x(1 − x)`, normalized and vanishing at the walls. In `φ_n = √2 sin(nπx)` its coefficients are `c_n = 8√15/(nπ)³` for odd `n` and zero for even `n` (the parabola is symmetric about the centre; the even states are antisymmetric). The program computes them by quadrature and sums the probabilities and the mean energy `Σ|c_n|²E_n`, `E_n = n²π²/2`:

```text
--- Example 2.13: Expanding a parabola in box states
   n    c_n (quadrature)   8 sqrt(15)/(n pi)^3 (odd n)
   1    +0.99927725        +0.99927725
   2    +0.00000000        +0.00000000
   3    +0.03701027        +0.03701027
   4    +0.00000000        +0.00000000
   5    +0.00799422        +0.00799422
   6    +0.00000000        +0.00000000
   N    sum_{n<=N} |c_n|^2    sum_{n<=N} |c_n|^2 E_n
   1    0.99855501            4.92767148
   3    0.99992477            4.98850693
   9    0.99999905            4.99919460
  99    1.00000000            4.99999918
  <H> directly: integral of psi (-psi''/2) dx = 5.00000000
```

The parabola is 99.86% ground state, and the probabilities sum to one. The mean energy converges to 5, the direct value `∫ψ*(−ψ″/2) dx = ½ · 2√30 · √30 · ∫x(1 − x) dx = 5`, but more slowly, because its terms fall only like `1/n⁴`. What feeds the high states is the walls: every sine has zero curvature there, while the parabola's curvature `−2√30` does not vanish, and only a long tail of short sines can build that up.

#### Bohr Frequencies

Any observable built from `|ψ|²`, such as `⟨x⟩(t)`, contains products `c_m*c_n φ_m*φ_n e^{i(E_m − E_n)t/ħ}`. The diagonal terms are constant; the others oscillate at the *Bohr frequencies*

    ω_mn = (E_m − E_n)/ħ.

Observables oscillate at energy *differences*, never at the energies themselves, consistent with Example 2.8's arbitrary zero of energy. It is also how atoms emit light: Bohr postulated in 1913 that the emitted frequency is `(E_m − E_n)/h`, and here it appears as the frequency at which the charge distribution of a two-state superposition oscillates.

**Example 2.14** (Bohr frequencies: a sloshing particle). The state `(φ₁ + φ₂)/√2` of Example 2.5 (`α = 0`) is evolved with the finite-difference Hamiltonian on 999 points and compared with `⟨x⟩ = ½ + x₁₂ cos(ωt)`, `ω = (E₂ − E₁)/ħ = 3π²/2`, at quarter periods:

```text
--- Example 2.14: Bohr frequencies: a sloshing particle
psi = (phi_1 + phi_2)/sqrt 2; omega = (E_2 - E_1)/hbar = 3 pi^2/2 = 14.8044, period 0.424413
   t/T     <x> fd_hamiltonian   1/2 + x12 cos(omega t)
   0.00    0.31987              0.31987
   0.25    0.50000              0.50000
   0.50    0.68013              0.68013
   0.75    0.50000              0.50000
   1.00    0.31987              0.31987
  max difference < 2e-5 (the lattice levels of h = 1/1000)
```

The particle starts on the left, crosses the centre at a quarter period, reaches the right at half a period, and returns. In the language of Example 2.5, evolution turns the relative phase, `α(t) = α(0) − ωt`, while the common global phase drops out. The `10⁻⁵`-level differences come from the lattice energies, which shift `ω` slightly.

#### Exercises

**Exercise 2.13.** In an infinite well `[0, L]` with eigenstates `φ_n = √(2/L) sin(nπx/L)`, take `ψ(x, 0) = (φ₁ + e^{iα}φ₂)/√2`. Show that

    ⟨x⟩(t) = L/2 − (16L/(9π²)) cos(ωt − α),   ω = 3π²ħ/(2mL²).

Which part of the answer does `α` change, and which does a global phase change?

<details><summary>Answer</summary>

`|ψ|² = ½(φ₁² + φ₂² + 2φ₁φ₂ cos(ωt − α))` with `ω = (E₂ − E₁)/ħ`, `E_n = n²π²ħ²/(2mL²)`, so `ω = 3π²ħ/(2mL²) = 14.8044 ħ/(mL²)`. Each `φ_n²` gives `L/2`. For the cross term, `2 sin a sin b = cos(a − b) − cos(a + b)` gives `x₁₂ = (1/L)∫₀^L x[cos(πx/L) − cos(3πx/L)] dx`, and `∫₀^L x cos(nπx/L) dx = (L/(nπ))²((−1)ⁿ − 1)`, which is `−2L²/(nπ)²` for odd `n`. Hence `x₁₂ = −2L/π² + 2L/(9π²) = −16L/(9π²) = −0.180127 L`. The relative phase `α` shifts the oscillation in time; a global phase changes nothing.

</details>

**Exercise 2.14.** Show that `|c_n(t)|²` and `⟨E⟩ = Σ|c_n|²E_n` do not depend on time for any time-independent `V`.

<details><summary>Answer</summary>

`c_n(t) = c_n e^{−iE_n t/ħ}` has modulus `|c_n|`, so every probability, and any sum of them, is constant. Energy is conserved in the strong sense that the whole distribution of energy outcomes is frozen.

</details>

**Exercise 2.15.** Repeat Exercise 2.13 for `(φ₁ + φ₃)/√2`. What is the Bohr frequency? Does `⟨x⟩` oscillate? Does the density?

<details><summary>Answer</summary>

`ω₃₁ = (9 − 1)π²ħ/(2mL²) = 4π² = 39.4784` in units `ħ/(mL²)`. But `x₁₃ = 0`: both states are symmetric about `L/2`, so `⟨x⟩ = L/2` for all `t`. The density still oscillates, breathing symmetrically about the centre at `ω₃₁`, which `⟨(x − L/2)²⟩` would show. A constant `⟨x⟩` does not mean nothing moves.

</details>

## 2.3 The Free Gaussian Wave Packet

A free particle, `V = 0`, is classically the dullest system there is: it moves in a straight line at constant speed. Quantum mechanically it already shows the main features of the theory. Its packet moves at the classical velocity, but it also spreads, at a rate fixed by the momentum uncertainty it was born with. The Gaussian packet can be solved in closed form, which makes it the standard against which the course's numerics are checked.

### 2.3.1 Solving the Free Particle in Fourier Space

The free equation is awkward in position space and trivial in momentum space, where the second derivative is a multiplication. This section switches, solves, and switches back.

#### Each Plane Wave Turns Its Own Phase

Any normalizable `ψ(x)` is a superposition of plane waves, its Fourier integral:

    ψ(x) = (1/√(2π)) ∫ ψ̃(k) e^{ikx} dk,    ψ̃(k) = (1/√(2π)) ∫ ψ(x) e^{−ikx} dx.

Each plane wave evolves by `e^{−iω(k)t}` ([§2.2.1](#221-from-plane-waves-to-a-wave-equation)), so by linearity

    ψ̃(k, t) = ψ̃(k, 0) e^{−iħk²t/(2m)}.

That is the complete solution. `|ψ̃(k, t)|` never changes: with no force, no momentum changes. Only the relative phases change, faster for larger `k`, so components that started in step drift out of step, and that drift moves and spreads the packet.

The Fourier transform of the Gaussian packet (with `x₀ = 0`) is a Gaussian centred at `k₀`:

    ψ̃(k, 0) = (2σ₀²/π)^{1/4} exp(−σ₀²(k − k₀)²).

Its density has standard deviation `Δk = 1/(2σ₀)`, so `Δp = ħ/(2σ₀)` and `Δx Δp = ħ/2` at `t = 0`. A narrow packet in space is broad in momentum, and vice versa. [Chapter 3](03-uncertainty.md) proves that no state does better than `ħ/2`: Heisenberg's uncertainty relation, which the Gaussian saturates. A drum hit is the acoustic version: a short click contains a wide band of frequencies, while a pure tone must last a long time.

**Example 2.15** (The momentum distribution does not change). `momentum_distribution` ([Chapter 3](03-uncertainty.md)) returns `ψ̃` on a momentum grid by FFT, and `momentum_spread_fft` its mean and spread. The program compares the standard packet at `t = 0` and `t = 10`:

```text
--- Example 2.15: The momentum distribution does not change
t = 0:  <p> = 2.00000000   Delta p = 0.50000000   sigma0 Delta p = 0.50000000
t = 10: <p> = 2.00000000   Delta p = 0.50000000
  max change of |phi(p)|^2 between t = 0 and 10: < 1e-12
```

At `t = 10` the packet is five times wider in position, yet its momentum distribution is untouched. `σ₀Δp = ½` (in units of `ħ`) is the minimum of [Chapter 3](03-uncertainty.md); after spreading, `ΔxΔp` exceeds it by `σ(t)/σ₀`, because position and momentum have become correlated (the chirp of [§2.3.2](#232-spreading-chirp-and-the-classical-limit)).

#### The Closed Form

Multiply `ψ̃(k, 0)` by `e^{−iħk²t/(2m)}` and invert. The integrand is the exponential of a quadratic in `k`:

    −σ₀²(k − k₀)² − iħk²t/(2m) + ikx = −(σ₀² + iħt/(2m)) k² + (2σ₀²k₀ + ix) k − σ₀²k₀².

The Gaussian integral `∫e^{−ak² + bk} dk = √(π/a) e^{b²/(4a)}` holds for complex `a` with positive real part. With `a = σ₀s_t`,

    s_t = σ₀ (1 + iħt/(2mσ₀²)),

completing the square gives the closed form that the module codes as `free_gaussian_exact`:

    ψ(x, t) = (2πσ₀²)^{−1/4} √(σ₀/s_t) exp( −(x − x₀ − ħk₀t/m)²/(4σ₀ s_t) + ik₀x − iħk₀²t/(2m) ).

The Gaussian is centred at `x₀ + ħk₀t/m`: it moves at the group velocity. The width parameter `σ₀s_t` is complex, and the real part of `1/(4σ₀s_t)` gives the density

    |ψ(x, t)|² = (2πσ(t)²)^{−1/2} exp(−(x − x₀ − ħk₀t/m)²/(2σ(t)²)),

with the width

    σ(t) = σ₀ √(1 + (ħt/(2mσ₀²))²).

The imaginary part puts a quadratic term into the phase, the chirp of [§2.3.2](#232-spreading-chirp-and-the-classical-limit). The factor `√(σ₀/s_t)` keeps the norm at one as the packet widens, and `e^{−iħk₀²t/(2m)}` is the phase `e^{−iEt/ħ}` of the central plane wave.

**Example 2.16** (The closed form solves the Schrödinger equation). A long derivation deserves an independent check. The program estimates `∂ψ/∂t` of the closed form at `t = 4` by a central difference with step `10⁻⁴`, computes `∂²ψ/∂x²` spectrally, and measures how far `i∂_tψ + ½∂²_xψ` is from zero (`ħ = m = 1`):

```text
--- Example 2.16: The closed form solves the Schrodinger equation
t = 4: max|i dpsi/dt + (1/2) d2psi/dx2| / max|dpsi/dt| = 2.2e-08  (time step 1e-4)
  norm 1.00000000, <x> 8.00000000, Delta x 2.23606798, sigma(4) = sqrt 5 = 2.23606798
  density at the centre x = 8: 0.17841241;  1/(sqrt(2 pi) sigma(4)) = 0.17841241
```

The residual, `2 × 10⁻⁸`, is the `O(dt²)` error of the time difference: with `dt = 10⁻³` it is a hundred times larger, as the program checks. The centre is at `k₀t = 8`, the width is `σ(4) = √5`, and the peak density has fallen by exactly `σ₀/σ(4)`: the same probability over a wider bump.

#### Group Velocity and Spreading

The centre moves at `ħk₀/m = p/m`, the classical velocity, a first instance of Ehrenfest's theorem ([Chapter 3](03-uncertainty.md)).

The width grows. Define the *spreading time*

    τ = 2mσ₀²/ħ.

For `t ≪ τ`, `σ(t) ≈ σ₀(1 + t²/(2τ²))`: the growth is quadratic and slow. For `t ≫ τ`, `σ(t) ≈ ħt/(2mσ₀) = (ħΔk/m)t`: the width grows linearly, at the velocity spread `Δv = Δp/m`. The late-time picture is classical: a cloud of particles leaving a small region with velocities spread by `Δv` has width `Δv·t`, and the quantum packet behaves like that cloud, with `Δv` fixed by the uncertainty relation. The narrower the start, the faster the late spreading, so the narrowest packet at a given time is not the one that starts narrowest (Exercise 2.20).

The course propagates on the grid with `free_evolve_fft`, which applies exactly the phase factor above to each discrete Fourier component:

```python
def free_evolve_fft(psi, dx, t, mass=1.0, hbar=1.0):
    k = 2 * np.pi * np.fft.fftfreq(len(psi), dx)
    return np.fft.ifft(np.exp(-1j * hbar * k**2 * t / (2 * mass)) * np.fft.fft(psi))
```

Transform, multiply by a phase, transform back: no time step, any `t` in one call. [§2.4.2](#242-exact-and-naive-propagation) explains when this is the continuum answer.

**Example 2.17** (Free Gaussian packet, FFT propagation). The standard packet (`σ₀ = 1`, `k₀ = 2`, so `τ = 2`) is propagated to four times and compared with `gaussian_width` and with the closed form at every grid point:

```text
--- Example 2.17: Free Gaussian packet, FFT propagation
grid N = 4096, L = 200, dx = 0.04883; sigma0 = 1, k0 = 2
    t     <x>        Delta x     sigma(t) closed form
     0    0.000000   1.00000000   1.00000000
     2    4.000000   1.41421356   1.41421356
     5   10.000000   2.69258240   2.69258240
    10   20.000000   5.09901951   5.09901951
over these times: max |norm - 1| < 1e-14, max |psi - closed form| < 1e-13
```

The centre moves at `ħk₀/m = 2`. The width follows `σ(t)` to all printed digits: `√2` at `t = τ`, `√7.25` at `t = 5`, `√26` at `t = 10`. The norm changes only at round-off, because the propagator is a pure phase in `k`, and the FFT agrees with the closed form at all 4096 points to `10⁻¹³`. A fast Fourier transform and a page of algebra give the same complex numbers.

#### Exercises

**Exercise 2.16.** Compute `ψ̃(k)` for the Gaussian packet and show that `|ψ̃|²` has standard deviation `Δk = 1/(2σ₀)`.

<details><summary>Answer</summary>

`ψ̃(k) = (2π)^{−1/2}(2πσ₀²)^{−1/4} ∫exp(−x²/(4σ₀²) − i(k − k₀)x) dx = (2π)^{−1/2}(2πσ₀²)^{−1/4} √(4πσ₀²) e^{−σ₀²(k−k₀)²} = (2σ₀²/π)^{1/4} e^{−σ₀²(k−k₀)²}`. Its square is `∝ exp(−(k − k₀)²/(2Δk²))` with `2Δk² = 1/(2σ₀²)`, so `Δk = 1/(2σ₀)`, as Example 2.15 shows.

</details>

**Exercise 2.17.** Predict `⟨x⟩` and `Δx` of the standard packet at `t = 20`. Then run `free_evolve_fft`, and explain why the agreement is now only about `10⁻⁶`.

<details><summary>Answer</summary>

`⟨x⟩ = 40` and `σ(20) = √101 = 10.049876`. The box ends at `x = 100`, six widths from the centre, and the far tail, about `e^{−18}` in density, has wrapped round the periodic box ([§2.4.2](#242-exact-and-naive-propagation)), slightly shifting the moments.

</details>

**Exercise 2.18.** In the standard packet, the crests of `Re ψ` and the envelope `|ψ|` move at different speeds. Which is faster, and by how much? What would an animation of `Re ψ` show?

<details><summary>Answer</summary>

The envelope moves at the group velocity `ħk₀/m = 2`, the central crests at the phase velocity `ħk₀/(2m) = 1`. Crests are born at the front of the packet, drift backward through it, and die out at the trailing edge. Deep-water wave groups show the opposite, crests outrunning the group; the ratio is set by the dispersion relation.

</details>

### 2.3.2 Spreading, Chirp and the Classical Limit

The width formula explains why electrons are quantum objects and dust grains are not, and the phase of the closed form explains how a packet spreads: not by diffusion, but by sorting its components by speed.

#### The Spreading Time

At `t = τ = 2mσ₀²/ħ` the width has grown by `√2`. `τ` grows with the mass, since a heavier particle has a smaller velocity spread for the same momentum spread, and with the *square* of the width, since a wider packet has a smaller momentum spread and more width to double. For an electron `ħ/m ≈ 1.16 × 10⁻⁴ m²/s`, so `τ` is about 17 milliseconds times the square of `σ₀` in millimetres.

**Example 2.18** (Spreading times in SI units). The program evaluates `τ` for an electron localized to 0.1 nm (an atom's size) and to 1 μm, and for a C₆₀ fullerene (720 u) localized to 10 nm, and checks with `gaussian_width` in SI units that `σ(τ) = √2 σ₀`:

```text
--- Example 2.18: Spreading times in SI units
  particle            sigma0      tau = 2 m sigma0^2/hbar   sigma(tau)/sigma0
  electron           0.1 nm         0.1728 fs             1.41421356
  electron           1 um          17.2760 ns             1.41421356
  C60 (720 u)        10 nm          2.2674 us             1.41421356
```

An electron squeezed to the size of an atom spreads in less than a femtosecond, faster than one period of visible light, so it cannot be pictured as a little ball at a point. Bound states (Chapters [4](04-square-wells.md), [5](05-harmonic-oscillator.md), [10](10-hydrogen.md)) escape spreading because the potential pulls the components back. A fullerene, 1.3 million times heavier than an electron, keeps a 10 nm shape for microseconds, long enough for the experiments of Arndt et al. (1999), which sent such molecules through a grating and saw interference. A macroscopic grain (Exercise 2.19) would take longer than human history.

#### The Chirp

How does a packet whose momentum distribution never changes manage to spread? Write `ψ = √ρ e^{iS/ħ}`. The phase gradient is a momentum ([§2.1.2](#212-phase-what-can-and-cannot-be-measured)), so `v(x, t) = (1/m)∂S/∂x` is a local velocity field. For the spreading Gaussian, the imaginary part of `1/(4σ₀s_t)` gives (`ħ = m = 1`)

    v(x, t) = ħk₀/m + (x − ⟨x⟩) σ̇/σ,    σ̇/σ = t/(4σ₀⁴ + t²).

The front runs faster than the centre, the back slower, like runners who start together at different speeds and end up sorted with the fastest in front. A wave whose local wave number changes linearly along it is *chirped*, after the rising pitch of a bird's call. The factor `σ̇/σ` is the relative expansion rate of a uniformly expanding cloud, and at late times it tends to `1/t`: every part has travelled from the origin at its own constant velocity, `v = x/t`.

**Example 2.19** (The chirp: fast components run ahead). At `t = 10` the program reads the local wave number `∂S/∂x` off the closed form at the centre and one width on either side, and across the packet from the unwrapped phase of the FFT result:

```text
--- Example 2.19: The chirp: fast components run ahead
t = 10: centre 20, sigma(10) = 5.099020; slope t/(4 sigma0^4 + t^2) = 0.0961538
   x          local wave number    k0 + (x - 20) slope
   14.90098   1.509710             1.509710
   20.00000   2.000000             2.000000
   25.09902   2.490290             2.490290
  over |x - 20| < 2.5 sigma: max |unwrapped-phase gradient - formula| < 1e-9
```

One width behind the centre the local momentum is 1.51; one width ahead, 2.49. The mean is still `k₀ = 2`, and the spread of 0.49 across one width is the momentum spread `Δk = 0.5` laid out in space. At late times the momentum distribution is mapped onto position, as a prism spreads white light into a spectrum. The notebook's plot of `Re ψ` at `t = 10` shows the wavelength shortening from back to front.

#### A Real Packet Spreads in Place

Set `k₀ = 0`. Then `ψ` is real, and for any real `ψ`, `ψ̃(−k) = ψ̃(k)*`, so the momentum distribution is symmetric: as many components move left as right. The packet cannot go anywhere, but it can spread, its left-moving part going left and its right-moving part going right.

**Example 2.20** (A real packet spreads in place). The program evolves the real Gaussian to `t = 5` and reports its moments, mean momentum, the symmetry of its momentum distribution, and the probability current `j` (defined in [§2.4.1](#241-the-continuity-equation); here it is enough that `j` measures the flow of probability, positive to the right):

```text
--- Example 2.20: A real packet spreads in place
    t     <x>         Delta x      <p>          integral of j   max |j|
     0   0.00000000   1.00000000   0.00000000   < 1e-14        0.000000
     5   0.00000000   2.69258240   0.00000000   < 1e-14        0.041719
  |phi(p)|^2 against |phi(-p)|^2 at t = 5: max relative difference < 1e-12
  max |j| at t = 5 from rho x t/(4 + t^2): 0.041719
```

The centre stays at zero and the width grows exactly as for the moving packet: spreading does not depend on `k₀`. At `t = 0` the current vanishes everywhere, because a real `ψ` has no phase gradient. By `t = 5` the packet has a chirp, the right half flows right and the left half left, and the local current reaches 0.0417, yet the total is zero. To move a packet, the complex factor `e^{ik₀x}` is required.

#### Exercises

**Exercise 2.19.** How long does a Gaussian packet take to double its width? Evaluate for an electron with `σ₀ = 1 nm` and for a 1 μg grain with `σ₀ = 1 μm`.

<details><summary>Answer</summary>

`σ(t) = 2σ₀` when `1 + (t/τ)² = 4`, at `t = √3 τ = 2√3 mσ₀²/ħ`. Electron: 29.9 fs. The grain: `2√3 × 10⁻⁹ kg × 10⁻¹² m² / 1.0546 × 10⁻³⁴ J s = 3.3 × 10¹³ s`, about `1.04 × 10⁶` years. Quantum spreading of everyday objects is real but irrelevant; collisions with air molecules and thermal photons dominate by enormous factors.

</details>

**Exercise 2.20.** An electron is to be detected 1 μs after it is prepared, and its position then should be as sharply predictable as possible. What initial width should be prepared, and what width results? (Minimize `σ(t)² = σ₀² + (ħt/(2mσ₀))²` over `σ₀`.)

<details><summary>Answer</summary>

The minimum is at `σ₀² = ħt/(2m)`, that is `τ = t`, where `σ(t)² = ħt/m`. Numerically `σ₀ = 7.608 μm` and `σ(t) = √2 σ₀ = 10.760 μm`. A narrower start spreads faster and a wider one starts too wide. This trade-off limits how well the future position of any free mass can be predicted.

</details>

**Exercise 2.21.** Take as initial state `free_gaussian_exact` at `t = −5` (with `σ₀ = 1`, `k₀ = 2`). Predict its width now and after free evolution for a time 5. What does its phase look like?

<details><summary>Answer</summary>

Its width is `σ(5) = √7.25 = 2.692582`, and after a time 5 it reaches the minimum `σ₀ = 1.000000` (the program checks both). Its chirp has the opposite sign: the back has the larger local wave number, so the fast back catches up with the slow front, and the packet focuses before spreading again. Spreading is reversible (Example 2.9); this is a spreading packet run backward.

</details>

## 2.4 Probability Current and the Grid

Conservation of the total probability would still allow probability to vanish in one place and reappear far away. Quantum mechanics obeys a local law: probability flows like a fluid, with a *probability current*. [§2.4.1](#241-the-continuity-equation) derives it; [§2.4.2](#242-exact-and-naive-propagation) asks what the grid does to the physics.

### 2.4.1 The Continuity Equation

Charge obeys the continuity equation `∂ρ_q/∂t + ∇·J = 0`: the charge in a region changes only by what flows through its boundary. The Schrödinger equation implies the same for probability.

#### Deriving the Current

Differentiate `ρ = ψ*ψ`: `∂ρ/∂t = ψ*∂ψ/∂t + ψ∂ψ*/∂t`. Take `∂ψ/∂t = (iħ/2m)ψ″ − (i/ħ)Vψ` from the Schrödinger equation and its conjugate `∂ψ*/∂t = −(iħ/2m)ψ*″ + (i/ħ)Vψ*`, valid for real `V`. Substituting,

    ∂ρ/∂t = (iħ/2m)(ψ*ψ″ − ψψ*″) − (i/ħ)V|ψ|² + (i/ħ)V|ψ|².

The potential terms cancel. The bracket is a total derivative, `∂_x(ψ*ψ′ − ψψ*′)`, since the cross terms `ψ*′ψ′` cancel, and `ψ*ψ′ − ψψ*′ = 2i Im(ψ*ψ′)`. Hence

    ∂ρ/∂t + ∂j/∂x = 0,     j = (ħ/m) Im(ψ* ∂ψ/∂x).

In one dimension `j` is a probability per unit time, the net rate of crossing `x` from left to right. The module computes it with `probability_current`:

```python
def probability_current(psi, dx, mass=1.0, hbar=1.0, spectral=True):
    psi = np.asarray(psi, dtype=complex)
    if spectral:
        k = 2 * np.pi * np.fft.fftfreq(len(psi), dx)
        dpsi = np.fft.ifft(1j * k * np.fft.fft(psi))
    else:
        dpsi = np.gradient(psi, dx)
    return hbar / mass * np.imag(np.conj(psi) * dpsi)
```

For a plane wave `A e^{ikx}`, `ψ*ψ′ = ik|A|²` and `j = (ħk/m)|A|²`: density times velocity, like cars per kilometre times speed on a road. For `ψ = A e^{ikx} + B e^{−ikx}` the cross terms drop out of `Im` (Exercise 2.23), leaving `j = (ħk/m)(|A|² − |B|²)`: right-moving flux minus left-moving flux, constant in `x` although the density has fringes. [Chapter 6](06-tunneling.md) defines reflection and transmission coefficients with this formula.

**Example 2.21** (Currents of plane waves). On the periodic grid, with a wave number that fits the box exactly, the program computes the current of four (unnormalized) states:

```text
--- Example 2.21: Currents of plane waves
k = 2 pi 64/L = 2.0106193 (a wave that fits the periodic box)
  state                        min j        max j        (hbar k/m)(|A|^2 - |B|^2)
  e^(ikx)                     +2.0106193   +2.0106193   +2.0106193
  0.5 e^(ikx)                 +0.5026548   +0.5026548   +0.5026548
  cos(kx)                     +0.0000000   +0.0000000   +0.0000000
  e^(ikx) + 0.5 e^(-ikx)      +1.5079645   +1.5079645   +1.5079645
```

The current of `e^{ikx}` is `k` everywhere; halving the amplitude quarters it. The standing wave `cos(kx)`, equal parts left and right movers, carries nothing although its density swings between 0 and 1. The mixture with `B = ½` carries `(1 − ¼)k` uniformly: a steady flux through a pattern of fringes, like a river through standing ripples.

#### Local Conservation

Integrate the continuity equation over `[a, b]`:

    d/dt ∫_a^b ρ dx = j(a) − j(b).

Over the whole line `j` vanishes at `±∞` for a normalizable state, so `d/dt ∫ρ dx = 0`: a normalized state stays normalized, guaranteed by the equation as long as `V` is real. (A complex potential `V − iΓ/2` makes probability leak away at the rate `Γ/ħ`; it is used on purpose to model decay or absorption.) In the language of [Chapter 7](07-two-level-systems.md), `e^{−iHt/ħ}` is *unitary* because `H` is Hermitian, and continuity is the point-by-point form of that unitarity.

**Example 2.22** (Probability is conserved locally). For the standard packet at `t = 3`, the program computes `∂j/∂x` spectrally and `∂ρ/∂t` from the FFT solution at `t ± dt` by a central difference:

```text
--- Example 2.22: Probability is conserved locally
t = 3: residual max|d rho/dt + dj/dx| / max|d rho/dt|, with d rho/dt by central differences
  dt = 2e-04: 2.6e-08
  dt = 1e-04: 6.4e-09
  ratio 4.00 (O(dt^2): 4);  d/dt of the norm: |integral of d rho/dt| < 1e-12
```

The residual is `6.4 × 10⁻⁹` of the size of `∂ρ/∂t` with `dt = 10⁻⁴`, and four times larger with twice the step. The factor four identifies it as the `O(dt²)` error of the time difference; the continuity equation itself holds exactly, and the integral of `∂ρ/∂t` vanishes to round-off.

#### Current as Density Times Velocity

Integrating over all `x`,

    ∫ j dx = ⟨p⟩/m,

by one integration by parts (Exercise 2.22): the total flow of probability is the mean velocity. And with `ψ = √ρ e^{iS/ħ}`, `ψ*ψ′ = √ρ(√ρ)′ + iρS′/ħ`, so

    j = ρ (1/m) ∂S/∂x = ρ v.

The current is the density times the velocity field read off the phase. This hydrodynamic picture is due to Madelung (1927): probability behaves like a compressible fluid whose velocity is the phase gradient. It is exact for the continuity equation, though the force driving the quantum fluid has an extra "quantum pressure" with no classical counterpart. For the spreading Gaussian, the velocity field of [§2.3.2](#232-spreading-chirp-and-the-classical-limit) predicts `j` everywhere.

**Example 2.23** (Current equals density times velocity). At `t = 3` the program compares the spectral current with `ρv`, `v = k₀ + (x − k₀t)t/(4σ₀⁴ + t²)`, and its integral with `⟨p⟩/m` from the derivative formula of [§2.1.2](#212-phase-what-can-and-cannot-be-measured):

```text
--- Example 2.23: Current equals density times velocity
t = 3: integral of j = 2.0000000000;  <p>/m = 2.0000000000  (hbar k0/m = 2)
  j against rho [k0 + (x - k0 t) t/(4 sigma0^4 + t^2)]: max relative error < 1e-13
  real packet (k0 = 0) at t = 0: max |j| < 1e-14
```

The integral of `j` is `ħk₀/m = 2` to ten digits, and `j = ρv` holds at every grid point to round-off. The real packet carries no current at `t = 0`, because `ψ*ψ′` is then real. Example 2.20 showed what follows: a chirp develops, and with it a current odd in `x`, outward on both sides, with zero total. A real wave function means no flow *now*, not no flow ever.

#### Exercises

**Exercise 2.22.** Show that `∫ j dx = ⟨p⟩/m` for any normalizable `ψ`, and that `j ≡ 0` for any real `ψ`.

<details><summary>Answer</summary>

`⟨p⟩ = −iħ∫ψ*ψ′ dx`. The real part of `ψ*ψ′` is `½∂_x|ψ|²`, which integrates to zero for a normalizable state, so `⟨p⟩ = −iħ · i∫Im(ψ*ψ′) dx = ħ∫Im(ψ*ψ′) dx = m∫j dx`. For real `ψ`, `ψ*ψ′` is real and `j = 0` at every point.

</details>

**Exercise 2.23.** Derive `j = (ħk/m)(|A|² − |B|²)` for `ψ = A e^{ikx} + B e^{−ikx}`, and check the last row of Example 2.21.

<details><summary>Answer</summary>

`ψ*ψ′ = ik(|A|² − |B|²) + ik(B*A e^{2ikx} − A*B e^{−2ikx})`. The second bracket is `z* − z` with `z = A*Be^{−2ikx}`, pure imaginary, so times `ik` it is real and drops out of `Im`. Hence `j = (ħk/m)(|A|² − |B|²)`; with `A = 1`, `B = ½`, `k = 2.0106193`, `j = 0.75k = 1.5079645`.

</details>

**Exercise 2.24.** In three dimensions `j = (ħ/m) Im(ψ*∇ψ)`. What are its SI units? Interpret `∮ j · dA` over a closed surface.

<details><summary>Answer</summary>

`ψ` has units `m^{−3/2}`, so `j` has `(m²/s) m⁻⁴ = m⁻² s⁻¹`: probability per unit area per unit time. The surface integral is the probability per unit time that the particle leaves the enclosed volume, equal by continuity to the rate of decrease of the probability inside.

</details>

### 2.4.2 Exact and Naive Propagation

Every calculation in this chapter ran on a grid. The FFT method of [§2.3](#23-the-free-gaussian-wave-packet) is exact for the problem it actually solves, a particle on a ring. The finite-difference Hamiltonian of the module's core, which later chapters use for bound states, solves the problem of a particle on a lattice, and its waves run slow.

#### The FFT Diagonalizes the Free Hamiltonian

On a periodic grid of `N` points the discrete plane waves `e^{ik_m x_j}`, `k_m = 2πm/L`, form an orthogonal basis, and the fast Fourier transform of Cooley and Tukey (1965) computes the coefficients in `O(N log N)` operations. Each discrete plane wave is an exact eigenvector of the spectral kinetic energy, so the FFT diagonalizes the free Hamiltonian, and the phase factor `e^{−iħk_m²t/(2m)}` is the exact evolution of the grid problem, for any `t`, with no time step. It is the kinetic half of the split-operator scheme of the computational-physics book, §12.3.1, which adds a potential by alternating this step with a multiplication in position space.

Exact for the grid is not exact for the continuum. The grid is periodic: what leaves at `x = 100` re-enters at `x = −100`. And it is band-limited: wave numbers beyond the Nyquist limit `π/dx` cannot be represented. While the packet stays well inside the box and its momenta well below `π/dx`, both differences are invisible, which is the regime of every example so far.

**Example 2.24** (Exact on a ring: the FFT and wrap-around). The program checks that a plane wave is an eigenvector of the FFT kinetic energy, then propagates the standard packet to `t = 40`, when its front has passed the box edge:

```text
--- Example 2.24: Exact on a ring: the FFT and wrap-around
H e^(ikx) by FFT against (k^2/2) e^(ikx), k = 2.0106193: max difference < 1e-10
t = 40 on the box [-100, 100): FFT <x> = 48.1494, Delta x = 61.7551, norm = 1.00000000
  free line: <x> = 80.0000, sigma(40) = 20.0250; fraction beyond x = 100: 0.1590
  FFT against the closed form wrapped around the ring: max difference < 1e-12
```

The FFT says `⟨x⟩ = 48` and `Δx = 62`, badly wrong for a particle on a line: 16% of the packet has wrapped round to the far left. Yet there is no numerical error. Summing the closed form over copies shifted by multiples of `L`, the wave function on a ring of circumference 200, reproduces the FFT result to `10⁻¹²`. The method answered its question exactly; we asked the wrong question. The remedy is a box chosen from `σ(t)` before the run.

#### Central Differences Undercount the Flux

The central difference `(ψ_{j+1} − ψ_{j−1})/(2dx)`, which `np.gradient` uses, acts on `e^{ikx}` as multiplication by `i sin(k dx)/dx` instead of `ik`, a relative error `(k dx)²/6` for small `k dx`. A current built with it weights each Fourier component with `sin(k dx)/dx` instead of `k`. For the Gaussian momentum distribution, centred at `k₀` with spread `Δk = 1/(2σ₀)`,

    ⟨sin(k dx)⟩ = Im ⟨e^{ik dx}⟩ = sin(k₀dx) e^{−dx²Δk²/2} = sin(k₀dx) e^{−dx²/(8σ₀²)},

since the average of `e^{ik dx}` over a normal distribution is its characteristic function.

**Example 2.25** (Central differences undercount the flux). At `t = 3` the program integrates the current computed both ways:

```text
--- Example 2.25: Central differences undercount the flux
t = 3: integral of j, spectral        = 2.0000000000
       integral of j, np.gradient     = 1.9962275903
       sin(k0 dx)/dx exp(-dx^2/8)     = 1.9962275903   (shortfall 0.189%)
```

The spectral current gives exactly `⟨p⟩/m = 2`. The central-difference flux is 0.19% low, and `⟨sin(k dx)⟩/dx` accounts for the shortfall to all ten digits. Nothing here is noise: the finite-difference derivative is a different operator, with a known effect on every wave number.

#### The Lattice Dispersion of the Finite-Difference Hamiltonian

The module's `fd_hamiltonian` replaces `−(ħ²/2m)∂²/∂x²` by the three-point second difference, with Dirichlet walls:

```python
def fd_hamiltonian(potential, h, mass=1.0, hbar=1.0):
    v = np.asarray(potential, dtype=float)
    n = v.size
    t = hbar**2 / (2 * mass * h**2)
    return np.diag(v + 2 * t) - t * np.eye(n, k=1) - t * np.eye(n, k=-1)
```

On a lattice plane wave `e^{ikjh}` with `V = 0`, row `j` gives `t(2 − e^{ikh} − e^{−ikh})`, so the lattice energy is

    E(k) = ħ²(1 − cos kh)/(mh²),

which matches `ħ²k²/(2m)` for `kh ≪ 1` and falls below it as `kh` grows. A packet moves at the group velocity `dE/(ħ dk)`, on the lattice

    v(k) = ħ sin(kh)/(mh),

too slow by `sin(kh)/(kh) ≈ 1 − (kh)²/6`. Averaging over the packet brings in the factor `e^{−h²/(8σ₀²)}` of Example 2.25, so the centre should move as `⟨x⟩(t) = t sin(k₀h)/h · e^{−h²/(8σ₀²)}`. It is the lattice error that also puts the box level of Example 2.12 below `π²/2` (the computational-physics book, §11.2.1).

**Example 2.26** (The naive grid runs slow). The standard packet is evolved to `t = 5` with `evolve` on the finite-difference Hamiltonian of the box `[−30, 30]`, for three grid spacings:

```text
--- Example 2.26: The naive grid runs slow
  h        <x>(5) fd_hamiltonian   5 sin(k0 h)/h exp(-h^2/8)   lag      |norm - 1|
  0.05     9.980222                9.980222                   0.0198   < 1e-12
  0.10     9.921057                9.921057                   0.0789   < 1e-12
  0.20     9.686903                9.686903                   0.3131   < 1e-12
```

At `h = 0.1` the packet arrives at 9.921057 instead of 10: 0.8% slow, exactly as the lattice group velocity predicts, `(k₀h)²/6 = 0.67%` from the plane-wave factor plus `h²/8 = 0.125%` from the width. Halving `h` cuts the lag by four, the mark of a second-order method. The evolution is still exactly unitary, because the matrix is Hermitian. The scheme is correct; its dispersion relation is that of a lattice. The error grows like `(kh)²`, so fast packets need fine grids; that is why free propagation uses the FFT, and why later chapters check every `fd_hamiltonian` level against a closed form.

#### Exercises

**Exercise 2.25.** Derive the lattice group velocity `ħ sin(kh)/(mh)` from `fd_hamiltonian`'s plane-wave eigenvalues. What grid spacing keeps the speed of a `k₀ = 2`, `σ₀ = 1` packet within 0.1% of `ħk₀/m`?

<details><summary>Answer</summary>

`E(k) = ħ²(1 − cos kh)/(mh²)` gives `dE/(ħ dk) = ħ sin(kh)/(mh)`. For a plane wave `(kh)²/6 < 10⁻³` needs `h < √(6 × 10⁻³)/k₀ = 0.0387`. The packet also loses `e^{−h²/(8σ₀²)}`, so `(k₀²/6 + 1/(8σ₀²))h² < 10⁻³`, and `h < 0.0355`; solving `sin(k₀h)/(k₀h) · e^{−h²/8} = 0.999` exactly gives the same 0.0355.

</details>

**Exercise 2.26.** The standard grid has `dx = 200/4096`. What is the largest wave number it represents? What happens to a `gaussian_packet` built on it with `k₀ = 70`?

<details><summary>Answer</summary>

The Nyquist limit is `π/dx = 64.3398`. On the grid, `k = 70` is indistinguishable from `70 − 2π/dx = −58.68`, so the sampled packet has mean momentum `−58.68` and moves *left*. This is aliasing, the effect that makes wagon wheels turn backward in films. The remedy is a grid with `π/dx` many `Δk` above `k₀`.

</details>

**Exercise 2.27.** The finite-difference evolution of Example 2.26 conserves the norm to `10⁻¹²` but puts the packet in the wrong place. Why is there no conflict? Name another quantity it conserves exactly.

<details><summary>Answer</summary>

Unitarity follows from the Hermiticity of the matrix, whatever its entries; accuracy depends on how well the matrix approximates the continuum operator. The finite-difference `H` is Hermitian with the lattice dispersion: an exact, unitary evolution of the wrong system. It also conserves its own energy `⟨ψ|H|ψ⟩` and the probability of each of its eigenstates, as in Exercise 2.14.

</details>

## Further reading

- M. Born, *Zur Quantenmechanik der Stoßvorgänge*, Zeitschrift für Physik, 1926.
- E. Schrödinger, *Quantisierung als Eigenwertproblem (Erste Mitteilung)*, Annalen der Physik, 1926.
- E. Schrödinger, *Der stetige Übergang von der Mikro- zur Makromechanik*, Die Naturwissenschaften, 1926.
- E. H. Kennard, *Zur Quantenmechanik einfacher Bewegungstypen*, Zeitschrift für Physik, 1927.
- E. Madelung, *Quantentheorie in hydrodynamischer Form*, Zeitschrift für Physik, 1927.
- M. Arndt, O. Nairz, J. Vos-Andreae, C. Keller, G. van der Zouw and A. Zeilinger, *Wave–particle duality of C60 molecules*, Nature, 1999.
- J. W. Cooley and J. W. Tukey, *An algorithm for the machine calculation of complex Fourier series*, Mathematics of Computation, 1965.
- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press, 2018.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Vol. 1, Wiley, 1977.
- R. Shankar, *Principles of Quantum Mechanics*, 2nd ed., Springer, 1994.
