# Chapter 5 — The Harmonic Oscillator

A marble in a bowl, a mass on a spring, a pendulum, the two atoms of a molecule: all rock back and forth about an equilibrium, and for small motions all obey the same law. The restoring force is proportional to the displacement, the potential is a parabola, and the period does not depend on the amplitude. That is the harmonic oscillator, the most important single system in physics, because every smooth potential looks like a parabola close enough to a minimum. Molecular vibrations, the sound waves of a crystal (whose quanta are *phonons*) and every mode of the electromagnetic field are oscillators. Planck's oscillators, which settled the blackbody problem in [§1.1.2](01-planck-and-photons.md#112-plancks-quantum-hypothesis), were exactly these.

[Chapter 4](04-square-wells.md) found bound states by solving a differential equation piece by piece and matching at the edges of a well. The oscillator has a far better solution. Its Hamiltonian factors into a *lowering operator* `a` and a *raising operator* `a†`, and the whole spectrum `E_n = ħω(n + ½)` follows from one commutator, without solving a differential equation. The same operators give the wave functions, turn position and momentum into matrices, show why no finite matrix can reproduce the commutator `[x, p] = iħ` of [§3.3.1](03-uncertainty.md#331-commutators), and build the *coherent states*, which move like a classical particle without spreading. The method is a template: angular momentum in [§9.1.2](09-angular-momentum.md#912-ladder-operators-and-the-spectrum) is solved with ladder operators of the same kind, and the quantized electromagnetic field of a second course is a collection of oscillators handled by exactly this algebra.

After this chapter you will be able to derive the spectrum and eigenfunctions from the ladder operators, evaluate the eigenfunctions stably for any `n`, know where a truncated matrix can be trusted, follow coherent and squeezed states in time, and predict the error of the finite-difference levels of [§4.4.1](04-square-wells.md#441-the-grid-hamiltonian-in-a-box). Each step uses the course module `qm.py`, and every number quoted is printed and checked by the chapter's program `book/examples/ch05.py`. The notebook `ch05-harmonic-oscillator.ipynb` draws the figures described here in words. Most of the chapter uses *oscillator units*, `ħ = m = ω = 1`, introduced in [§5.1.1](#511-why-the-oscillator-is-everywhere); where SI units appear, the text says so.

## 5.1 From a Parabola to a Ladder

This sub chapter sets up the problem, strips it of its constants, and solves it by factorization. [§5.1.1](#511-why-the-oscillator-is-everywhere) shows why the parabola is universal and what the natural units of an oscillator are. [§5.1.2](#512-ladder-operators) introduces the ladder operators, and [§5.1.3](#513-zero-point-energy) derives the spectrum and its most surprising feature: the lowest energy is not zero.

### 5.1.1 Why the Oscillator Is Everywhere

Two facts about the classical oscillator come first: where the parabola comes from, and which combinations of constants set its scale.

#### Every Minimum Is a Parabola

Let `V(x)` be a smooth potential with a minimum at `x_m`, and expand it in a Taylor series in `u = x − x_m`:

    V(x) = V(x_m) + V′(x_m)u + ½V″(x_m)u² + (1/6)V‴(x_m)u³ + … .

At a minimum the slope `V′(x_m)` vanishes, and the constant only shifts the zero of energy. For small `u` what remains is

    V ≈ ½ k u²,      k = V″(x_m) > 0,

a parabola with *spring constant* `k`. Newton's law `m ü = −k u` gives `u(t) = A cos(ωt − φ)` with `ω = √(k/m)`. The cubic and higher terms are *anharmonic* corrections, important at large amplitude and the subject of [§11.2](11-approximation-methods.md#112-the-anharmonic-oscillator-and-asymptotic-series). Under a magnifying glass a smooth curve looks straight; at a minimum the straight part is gone, so the first thing the glass shows is curvature.

**Example 5.1** (The Lennard-Jones minimum is a parabola). A standard model of the force between two neutral atoms is the Lennard-Jones potential `V(r) = 4ε[(σ/r)¹² − (σ/r)⁶]`: steep repulsion at short range, weak attraction at long range. Setting `V′ = 0` gives the minimum at `r_m = 2^{1/6}σ`, where `(σ/r_m)⁶ = ½` and `V(r_m) = −ε`. Differentiating twice,

    V″(r_m) = (4ε/r_m²)(156/4 − 42/2) = 72ε/r_m² = 72ε/(2^{1/3}σ²).

The program checks the curvature with a numerical second difference and compares `V` with its parabola at displacements of 0.1%, 1% and 10% of `σ`:

```text
--- Example 5.1: The Lennard-Jones minimum is a parabola
r_min = 2^(1/6) sigma = 1.1224620 sigma,  V(r_min) = -1.0000000 eps
curvature k = V''(r_min): numerical 57.14645, closed form 72/2^(1/3) = 57.14644 eps/sigma^2
   u/sigma    V - V_min      k u^2/2      ratio
   +0.001    0.00002840   0.00002857   0.9938
   -0.001    0.00002875   0.00002857   1.0063
   +0.010    0.00268593   0.00285732   0.9400
   -0.010    0.00304275   0.00285732   1.0649
   +0.100    0.16058990   0.28573219   0.5620
   -0.100    0.56315769   0.28573219   1.9709
```

At 0.1% of `σ` the parabola is right to 0.6%, at 1% to about 6%, and at 10% it is badly wrong. The true well is softer outside (ratio below 1) and stiffer inside, because the `r⁻¹²` wall rises far faster than the `r⁻⁶` tail falls; that asymmetry is the cubic term, `V‴(r_m) = −1512ε/r_m³`. Every well, however anharmonic, has a region small enough to be a parabola, and a molecule in its lowest vibrational states stays mostly in that region.

#### Oscillator Units

The quantum oscillator has the Hamiltonian

    H = p²/(2m) + ½ m ω² x²,

with `p = −iħ d/dx` the momentum operator of [§3.2.1](03-uncertainty.md#321-the-momentum-operator). From `ħ`, `m` and `ω` one can build exactly one length, one momentum and one energy:

    x₀ = √(ħ/(mω)),     p₀ = ħ/x₀ = √(ħmω),     ħω.

Measuring `x` in `x₀`, `p` in `ħ/x₀`, energies in `ħω` and times in `1/ω` turns the Hamiltonian into

    H = (p² + x²)/2,       [x, p] = i,

the same as setting `ħ = m = ω = 1`. These *oscillator units* are used by every Chapter 5 function of `qm.py`.

The length `x₀` is where two pressures balance. Confining a particle to a size `L` costs kinetic energy of order `ħ²/(mL²)` by the uncertainty principle of [§3.3.2](03-uncertainty.md#332-robertsons-inequality), while the potential energy is of order `mω²L²`; the two are equal at `L = x₀`. It is the same competition that set the confinement energy of the box in [§4.1.1](04-square-wells.md#411-standing-waves-between-hard-walls).

**Example 5.2** (Oscillator units for a trapped ion and a laboratory mass). A single ion in an electromagnetic trap is a nearly perfect quantum oscillator. The program evaluates `x₀` and `ħω` in SI units for an ion of mass 40 u (a calcium ion, say) in a trap of frequency `ω = 2π × 1 MHz`, and for a 1 g mass oscillating once a second, together with the number of quanta `n ≈ E/(ħω)` in a 1 cm swing, `E = ½mω²A²`:

```text
--- Example 5.2: Oscillator units for a trapped ion and a laboratory mass
ion, m = 40 u, omega = 2 pi x 1 MHz: x0 = 15.896 nm, hbar omega = 4.1357 neV = k_B x 47.992 uK
1 g at 1 Hz: x0 = 1.296e-16 m; 1 cm amplitude is n = 2.98e+27 quanta
```

For the ion, `x₀` is 16 nm, about a hundred atomic diameters, and `ħω = h × 1 MHz` corresponds to 48 μK, a temperature laser cooling reaches: trapped-ion experiments routinely prepare an ion in its lowest oscillator state. For the laboratory mass, `x₀` is smaller than a proton and a gentle swing holds `3 × 10²⁷` quanta, so the discreteness is invisible. One Hamiltonian describes both.

#### Exercises

**Exercise 5.1.** A pendulum of length `l` has `V(θ) = mgl(1 − cos θ)` and kinetic energy `½ml²θ̇²`. Find the angular frequency of small oscillations, and evaluate it and the period for `l = 1 m` and `g = 9.80665 m/s²`.

<details><summary>Answer</summary>

`1 − cos θ ≈ θ²/2` gives `V ≈ ½mglθ²`, so with "mass" `ml²` and "spring constant" `mgl`, `ω = √(g/l) = 3.1316 rad/s` and `T = 2π/ω = 2.0064 s`. The next term, `−mglθ⁴/24`, makes the true period grow with amplitude.

</details>

**Exercise 5.2.** An electron in a semiconductor feels a parabolic potential with `ħω = 1 meV`. Find its oscillator length, using `x₀ = ħc/√(mc² · ħω)` with `ħc = 197.327 eV nm` and `mc² = 511.0 keV`.

<details><summary>Answer</summary>

`x₀ = √(ħ²/(m · ħω)) = ħc/√(mc² · ħω) = 197.327/√(511 000 × 0.001) nm = 8.729 nm`, which the program confirms from `√(ħ/(m_e ω))` in SI units. Ten nanometres and a meV are typical of a semiconductor quantum dot.

</details>

### 5.1.2 Ladder Operators

One could solve `−½ψ″ + ½x²ψ = Eψ` by a power series and ask which energies give a normalizable solution. That works, but it is long and hides the reason for the even spacing of the levels. Dirac's route, followed here, factors the Hamiltonian instead.

#### Factoring the Hamiltonian

For numbers, `x² + p² = (x + ip)(x − ip)`. For operators the factorization almost works, and the small discrepancy is the whole point. Define

    a = (x + ip)/√2 = (x + d/dx)/√2,       a† = (x − ip)/√2 = (x − d/dx)/√2.

Since `x` and `p` are Hermitian ([§3.1.1](03-uncertainty.md#311-operators-and-expectation-values)), `a†` is the adjoint of `a`; neither is Hermitian, and neither is an observable. Multiplying in order,

    a†a = ½(x² + p² + i(xp − px)) = ½(x² + p²) + ½ i[x, p] = H − ½,

because `i[x, p] = −1`. So `H = a†a + ½`. The other order gives `aa† = H + ½`, and subtracting,

    [a, a†] = 1.

The *number operator* `N = a†a` differs from `H` only by `½`, so the eigenvalues of `N` give the energies. Factoring has done to the Hamiltonian what `(x − y)(x + y)` does to `x² − y²`: replaced one second-order object by first-order pieces. The commutator `[a, a†] = 1` is the remainder the factorization leaves because `x` and `p` do not commute, and it is that remainder which makes the levels discrete.

**Example 5.3** (Checking [a, a+] = 1 and H = a+a + 1/2 on a test function). Operator identities can be tested on any function. The program samples `f(x) = (1 + x + x²)e^{−x²/3}` on a periodic grid from `fft_periodic_grid` ([§2.3.1](02-schrodinger-equation.md#231-solving-the-free-particle-in-fourier-space)) and differentiates spectrally:

```text
--- Example 5.3: Checking [a, a+] = 1 and H = a+a + 1/2 on a test function
f(x) = (1 + x + x^2) exp(-x^2/3) on 512 points of [-20, 20)
max |[a, a+] f - f| < 1e-12
max |(p^2 + x^2)/2 f - (a+a + 1/2) f| < 1e-12
```

Both hold to round-off for a function that has nothing to do with the oscillator: they are statements about operators.

#### Climbing and Descending

From `[a, a†] = 1` and `[AB, C] = A[B, C] + [A, C]B`,

    [N, a] = −a,       [N, a†] = a†.

If `Nψ = νψ`, then `N(aψ) = (aN − a)ψ = (ν − 1)aψ`: unless it is zero, `aψ` is an eigenfunction with eigenvalue `ν − 1`. Likewise `a†ψ` has `ν + 1`. Hence the name *ladder operators*: `a†` moves a state up one rung, `a` down one, and the rungs are spaced by exactly 1, that is, by `ħω`. The even spacing, which a power-series solution reveals only at the end, is built into the commutator from the start.

The step sizes follow from norms. With the inner product `⟨f|g⟩ = ∫ f* g dx` and `⟨f|Ag⟩ = ⟨A†f|g⟩`,

    ‖aψ‖² = ⟨ψ|a†aψ⟩ = ν‖ψ‖²,      ‖a†ψ‖² = ⟨ψ|(N + 1)ψ⟩ = (ν + 1)‖ψ‖².

So for normalized eigenfunctions `ψ_n`, with real positive phases, `aψ_n = √n ψ_{n−1}` and `a†ψ_n = √(n+1) ψ_{n+1}`. In the label notation that [§7.1.1](07-two-level-systems.md#711-states-as-vectors) develops, `ψ_n` is written `|n⟩` and

    a|n⟩ = √n |n−1⟩,       a†|n⟩ = √(n+1) |n+1⟩.

Here `|n⟩` is just a short name for `ψ_n`, and `⟨m|A|n⟩` means `∫ ψ_m* (Aψ_n) dx`.

**Example 5.4** (The ladder in position space). The program applies `a` and `a†` in position space to `hermite_function(n, x)` for `n = 0 … 4`:

```text
--- Example 5.4: The ladder in position space
  n   ||a psi_n||^2   ||a+ psi_n||^2   max|a+ psi_n - sqrt(n+1) psi_(n+1)|
  0   0.0000000000    1.0000000000     < 1e-13
  1   1.0000000000    2.0000000000     < 1e-13
  2   2.0000000000    3.0000000000     < 1e-13
  3   3.0000000000    4.0000000000     < 1e-13
  4   4.0000000000    5.0000000000     < 1e-13
```

The norms are `n` and `n + 1`, and raising `ψ_n` gives `√(n+1)ψ_{n+1}` to round-off. The first row matters most: `aψ₀ = 0`, the lowering operator annihilates the ground state.

#### Exercises

**Exercise 5.3.** Starting from `[x, p] = i`, show that `[a, a†] = 1` by expanding `(x + ip)(x − ip) − (x − ip)(x + ip)`.

<details><summary>Answer</summary>

`(x + ip)(x − ip) = x² + p² − i[x, p] = x² + p² + 1` and `(x − ip)(x + ip) = x² + p² − 1`. The difference is 2, and the definitions divide it by `√2 · √2 = 2`.

</details>

**Exercise 5.4.** With the ground state `ψ₀ = π^{−1/4}e^{−x²/2}` of [§5.1.3](#513-zero-point-energy) and `ψ₁ = √2 x ψ₀`, apply `a† = (x − d/dx)/√2` by hand and show that `a†ψ₁ = √2 ψ₂` with `ψ₂ = (2x² − 1)ψ₀/√2`.

<details><summary>Answer</summary>

`d(xψ₀)/dx = (1 − x²)ψ₀`, so `(x − d/dx)(xψ₀) = (2x² − 1)ψ₀`, and `a†ψ₁ = (2x² − 1)ψ₀ = √2 ψ₂`, as `a†ψ₁ = √2 ψ₂` requires. [§5.2.1](#521-the-eigenfunctions) gives the same `ψ₂` in closed form.

</details>

### 5.1.3 Zero-Point Energy

The ladder has a bottom rung, and it is not at zero energy. This section finds the ground state and explains the half quantum it carries.

#### The Bottom Rung

Can the ladder go down forever? No: `ν‖ψ‖² = ‖aψ‖² ≥ 0`, so every eigenvalue of `N` is non-negative. Lowering reduces it by 1 each time, so repeated lowering would reach a negative eigenvalue, unless at some point the result is not an eigenfunction but zero. There must be a state with

    a ψ₀ = 0,

and then `Nψ₀ = 0`. Climbing from it gives `ν = 1, 2, 3, …`; a non-integer `ν` would reach a negative value without passing through zero, so none exists. The spectrum is

    E_n = ħω(n + ½),       n = 0, 1, 2, … .

It is a staircase with equal steps of height `ħω` and a floor, but the floor is half a step up, at `ħω/2`.

In position space `aψ₀ = 0` is a first-order equation, `ψ₀′ = −xψ₀`, so `ψ₀ = C e^{−x²/2}`, and `∫e^{−x²}dx = √π` gives `C = π^{−1/4}`. One line of calculus produces the ground state.

**Example 5.5** (The ground state from a psi_0 = 0). The program builds `ψ₀`, checks the equation, and measures its spreads with the tools `position_moments` and `momentum_spread_fft` of [Chapter 2](02-schrodinger-equation.md) and [§3.4.1](03-uncertainty.md#341-two-estimates-of-the-momentum-spread):

```text
--- Example 5.5: The ground state from a psi_0 = 0
pi^(-1/4) = 0.75112554;  max |(x + d/dx) psi_0| < 1e-13
norm = 1.0000000000  <x> < 1e-15  dx = 0.70710678  dp = 0.70710678  <H> = 0.5000000000
```

The ground state is centred, with `Δx = Δp = 1/√2` and energy `½`. In SI units `Δx·Δp = ħ/2`: the ground state is a *minimum-uncertainty state*, the Gaussian that saturates Heisenberg's inequality of [§3.3.2](03-uncertainty.md#332-robertsons-inequality).

#### The Uncertainty Floor

A classical oscillator can rest at the bottom with energy zero. The quantum one cannot; its least energy `ħω/2` is the *zero-point energy*. Resting at the bottom would need `x = 0` and `p = 0` at once, which the uncertainty principle forbids. Quantitatively, `⟨x²⟩ = Δx² + ⟨x⟩² ≥ Δx²` and likewise for `p`, so

    ⟨H⟩ = (⟨p²⟩ + ⟨x²⟩)/2 ≥ (Δx² + Δp²)/2 ≥ Δx · Δp ≥ ½.

The middle step is `(Δx − Δp)² ≥ 0` and the last is Heisenberg's inequality in oscillator units. Equality needs a centred state with `Δx = Δp` and minimum uncertainty, which is exactly `ψ₀`. Squeezing the particle towards the bottom lowers its potential energy but raises its kinetic energy; the zero-point energy is the best compromise, half kinetic and half potential.

**Example 5.6** (The uncertainty floor for Gaussians of every width). A centred Gaussian `gaussian_packet(x, σ)` ([§2.3](02-schrodinger-equation.md#23-the-free-gaussian-wave-packet)) has `Δx = σ` and `Δp = 1/(2σ)`, hence `⟨H⟩ = (σ² + 1/(4σ²))/2`. The program measures both spreads on the grid:

```text
--- Example 5.6: The uncertainty floor for Gaussians of every width
  sigma    dx         dp         <H> on grid   (sigma^2 + 1/(4 sigma^2))/2
  0.3000  0.300000  1.666667   1.433889      1.433889
  0.5000  0.500000  1.000000   0.625000      0.625000
  0.7071  0.707107  0.707107   0.500000      0.500000
  1.0000  1.000000  0.500000   0.625000      0.625000
  1.5000  1.500000  0.333333   1.180556      1.180556
```

Every row has `Δx·Δp = ½`, yet only `σ = 1/√2` reaches `⟨H⟩ = ½`. A narrow Gaussian pays in kinetic energy, a wide one in potential energy, and widths a factor `√2` either side of `1/√2` cost the same `0.625`. [§11.4.1](11-approximation-methods.md#1141-an-upper-bound-from-any-trial-state) turns this calculation into the variational method.

The zero-point energy is not a bookkeeping artefact. Helium is light and weakly bound, and its zero-point motion is large enough that it stays liquid at atmospheric pressure down to absolute zero. Two isotopes share the same chemical spring constant but not the same mass, so the heavier one sits lower in the well: for `H₂` and `D₂` the zero-point energies differ by a factor `√(m_p/m_d) ≈ 1/√2`, and chemists observe the consequences as isotope effects in reaction rates.

#### Exercises

**Exercise 5.5.** Show that the Gaussian energy `(σ² + 1/(4σ²))/2` of Example 5.6 is smallest at `σ² = ½`, with value `½`.

<details><summary>Answer</summary>

The derivative `σ − 1/(4σ³)` vanishes at `σ⁴ = ¼`, and there `⟨H⟩ = (½ + ½)/2 = ½`. The Gaussian of that width is `e^{−x²/(4σ²)} = e^{−x²/2}`, which is `ψ₀`.

</details>

**Exercise 5.6.** A student argues: "In the ground state `⟨x⟩ = ⟨p⟩ = 0`, so the particle is at rest at the bottom and its energy should be zero." Find the flaw.

<details><summary>Answer</summary>

The energy depends on `⟨x²⟩` and `⟨p²⟩`, not on `⟨x⟩²` and `⟨p⟩²`. A distribution can have zero mean and a large spread, like the positions of a pendulum averaged over a swing. In the ground state `⟨x²⟩ = ⟨p²⟩ = ½`, and the uncertainty principle forbids both from vanishing.

</details>

## 5.2 Hermite Functions and the Number-Basis Matrices

The ladder operators gave the energies. This sub chapter turns them into objects a computer can hold. [§5.2.1](#521-the-eigenfunctions) evaluates the eigenfunctions for any `n` without overflow, [§5.2.2](#522-position-and-momentum-as-matrices) writes position and momentum as matrices, and [§5.2.3](#523-truncation-and-the-commutator) truncates those matrices and finds a deep fact hiding in a numerical detail.

### 5.2.1 The Eigenfunctions

Every eigenfunction is the ground state raised `n` times, `ψ_n = (a†)ⁿψ₀/√(n!)`, the `√(n!)` undoing the factors `√1 … √n` of the steps. That formula is exact, but it is not how one should compute.

#### Building psi_n with the Raising Operator

Applied to a polynomial times `e^{−x²/2}`, the operator `x − d/dx` gives another polynomial times `e^{−x²/2}`, one degree higher. Applying it `n` times to `e^{−x²/2}` gives `H_n(x)e^{−x²/2}`, where `H_n` is the *Hermite polynomial* of degree `n`. Collecting constants,

    ψ_n(x) = (2ⁿ n! √π)^{−1/2} H_n(x) e^{−x²/2},

with `H₀ = 1`, `H₁ = 2x` and `H_{n+1} = 2xH_n − 2nH_{n−1}`. Three properties can be read off.

- **Parity.** `H_n` has only even powers for even `n` and only odd ones for odd `n`, so `ψ_n(−x) = (−1)ⁿψ_n(x)`, a consequence of `V(−x) = V(x)` as for the finite well of [§4.2.1](04-square-wells.md#421-inside-outside-and-the-matching-conditions).
- **Nodes.** `ψ_n` has exactly `n` zeros, as the node theorem of [§4.1.1](04-square-wells.md#411-standing-waves-between-hard-walls) requires.
- **Turning points.** A classical particle of energy `n + ½` turns back at `x = ±√(2n + 1)`; beyond, `ψ_n` decays like a power of `x` times `e^{−x²/2}`.

The guitar-string picture of the box in [§4.1.1](04-square-wells.md#411-standing-waves-between-hard-walls) applies with one change. A string fits whole half-wavelengths between fixed clamps; the oscillator's "clamps" are its turning points, which move outward as the energy rises, so each new node gets more room. That is why box levels grow like `n²` but oscillator levels only like `n`.

**Example 5.7** (The first Hermite functions). The program builds `H₀ … H₄` from the recurrence, checks them against SciPy's `special.hermite`, evaluates `ψ_n(0)` with `hermite_function`, and counts sign changes:

```text
--- Example 5.7: The first Hermite functions
  n   H_n(x) coefficients (x^0 ... x^n)    psi_n(0)     nodes  turning point sqrt(2n+1)
  0   +1                                    +0.751126    0     1.000000
  1   +0 +2                                 +0.000000    1     1.732051
  2   -2 +0 +4                              -0.531126    2     2.236068
  3   +0 -12 +0 +8                          +0.000000    3     2.645751
  4   +12 +0 -48 +0 +16                     +0.459969    4     3.000000
```

The odd functions vanish at the origin; the even ones alternate in sign there, since `H_n(0) = (−1)^{n/2} n!/(n/2)!`. The node counts are `0 … 4`, and `ψ₅` from the recurrence matches SciPy's `eval_hermite` to `10⁻¹³`.

#### Overflow and the Three-Term Recurrence

The closed form is dangerous in floating point. Both `n!` and `H_n(x)` grow enormously, while `ψ_n` stays of order 1. A double cannot exceed about `1.8 × 10³⁰⁸`, and `171!` already does, so evaluating the pieces separately fails near `n = 170`, returning `0`, `inf` or `nan` instead of an ordinary number.

The cure is never to form the large numbers. Since `x = (a + a†)/√2`, the ladder rules give `xψ_n = (√n ψ_{n−1} + √(n+1) ψ_{n+1})/√2`, or

    ψ_{n+1}(x) = √(2/(n+1)) x ψ_n(x) − √(n/(n+1)) ψ_{n−1}(x).

Starting from `ψ₀` and `ψ₋₁ = 0`, this *three-term recurrence* only handles numbers of the size of the answer, so it neither overflows nor loses precision. It is what `hermite_function` does:

```python
prev = np.zeros_like(x)
cur = np.pi ** -0.25 * np.exp(-x**2 / 2)
for k in range(n):
    prev, cur = cur, np.sqrt(2 / (k + 1)) * x * cur - np.sqrt(k / (k + 1)) * prev
return cur
```

Computing `n!` and `H_n` separately is like measuring the height of a mountain hut as the difference of two distances from the centre of the Earth: both numbers are huge and the answer drowns in them. The recurrence measures the hut from the ground.

**Example 5.8** (The closed form overflows, the recurrence does not). For `n = 200` at `x = 3`, `H₂₀₀(3)` is still representable but `200!` is not. The program evaluates the closed form naively and in logarithms (with `ln n!` from `gammaln`), compares with the recurrence, and checks `ψ₂₀₀` for normalization, orthogonality to `ψ₁₉₈`, and its value at the origin:

```text
--- Example 5.8: The closed form overflows, the recurrence does not
n = 200, x = 3.0: H_n(x) = -7.5534e+218, n! = inf, closed form gives -0.0
recurrence: psi_200(3) = -0.17704505;  closed form in logarithms: -0.17704505
norm of psi_200 = 1.0000000000, <psi_198|psi_200> < 1e-13, psi_200(0) = +0.17830094
```

The naive formula divides `10²¹⁸` by infinity and returns zero, a silent and complete failure. The recurrence and the logarithmic form agree to eight digits, and `ψ₂₀₀` is normalized and orthogonal to its neighbour. A wrong answer that looks like a number is the worst kind of numerical error; recurrences of this kind are the standard defence for every family of orthogonal polynomials.

#### Orthonormality and the Classical Limit

Eigenfunctions of a Hermitian operator with different eigenvalues are orthogonal ([§3.1.1](03-uncertainty.md#311-operators-and-expectation-values)), so `∫ψ_mψ_n dx = δ_mn`. They are also complete: any reasonable function can be expanded in them, as a periodic function can in sines and cosines. Completeness is what lets us write states as columns of coefficients and operators as matrices.

**Example 5.9** (Orthonormality by quadrature). The program forms all overlaps of `ψ₀ … ψ₅` on 2000 points of `[−15, 15]`:

```text
--- Example 5.9: Orthonormality by quadrature
Gram matrix of psi_0..psi_5 on 2000 points of [-15, 15]: max |G - I| < 1e-12
```

The *Gram matrix* of overlaps is the identity to round-off. A plain sum is this accurate because the integrands are smooth and vanish well inside the interval; for such functions the trapezoidal rule converges faster than any power of the spacing.

How does the quantum particle compare with a classical one of the same energy? A classical oscillator of amplitude `A` moves fastest through the centre and lingers near the turning points. The fraction of time it spends in `dx` gives the classical density

    ρ_cl(x) = 1/(π √(A² − x²)),   |x| < A,

smallest at the centre and rising towards the ends. The ground state is the opposite, peaked at the centre. The *correspondence principle* says the two pictures must agree at large quantum numbers.

**Example 5.10** (psi_40 and the classical particle). Classically the probability of `|x| < A/2` is `(2/π) arcsin ½ = 1/3` for any amplitude. The program compares `∫|ψ_n|²` over that region for `n = 0, 4, 40`, with `A = √(2n + 1)`, and measures the probability of being *outside* the turning points:

```text
--- Example 5.10: psi_40 and the classical particle
  n   A = sqrt(2n+1)  P(|x| < A/2) quantum  classical 1/3   P(|x| > A) quantum
   0  1.000000       0.520478             0.333333       0.157320
   4  3.000000       0.361228             0.333333       0.078968
  40  9.000000       0.337821             0.333333       0.038811
```

The ground state is in the central half more than half the time; `ψ₄₀` is within 0.005 of the classical third. In the notebook's plot `|ψ₄₀|²` oscillates through 40 nodes, but its local average follows `ρ_cl`. The last column is the leakage into the forbidden region, `erfc(1) = 0.1573` for the ground state (reproduced to the resolution of the grid) and shrinking with `n`. It is the evanescent tail that [§4.2.1](04-square-wells.md#421-inside-outside-and-the-matching-conditions) found outside a finite well, and it makes the tunnelling of [§6.3.1](06-tunneling.md#631-tunnelling-below-the-top) possible.

#### Exercises

**Exercise 5.7.** Prove by induction from the recurrence that `ψ_n(−x) = (−1)ⁿψ_n(x)`.

<details><summary>Answer</summary>

True for `ψ₀` and `ψ₋₁ = 0`. If true for `n − 1` and `n`, both terms of `ψ_{n+1}(−x) = √(2/(n+1))(−x)(−1)ⁿψ_n(x) − √(n/(n+1))(−1)^{n−1}ψ_{n−1}(x)` carry the sign `(−1)^{n+1}`.

</details>

**Exercise 5.8.** Find the probability that a particle in `ψ₁` is found outside its turning points `|x| = √3`. Use `∫_a^∞ x²e^{−x²}dx = ae^{−a²}/2 + (√π/4)erfc(a)`.

<details><summary>Answer</summary>

`|ψ₁|² = 2x²e^{−x²}/√π`, and doubling for the two sides gives `P = (2a/√π)e^{−a²} + erfc(a)` with `a = √3`, that is `0.097304 + 0.014306 = 0.11161`, between the 0.157 of `n = 0` and the 0.079 of `n = 4`.

</details>

### 5.2.2 Position and Momentum as Matrices

The `ψ_n` form a basis, the *number basis*, and any operator is represented by its matrix elements `⟨m|A|n⟩` in it. For the oscillator these matrices are remarkably simple.

#### Tridiagonal x and p

Inverting the definitions of the ladder operators,

    x = (a + a†)/√2,       p = i(a† − a)/√2.

Since `a` connects `|n⟩` only to `|n−1⟩` and `a†` only to `|n+1⟩`,

    ⟨n−1|x|n⟩ = ⟨n|x|n−1⟩ = √(n/2),     ⟨n−1|p|n⟩ = −i√(n/2),    ⟨n|p|n−1⟩ = +i√(n/2),

and all other elements vanish: both matrices are *tridiagonal*. One application of `x` or `p` moves the oscillator up or down one quantum, never more. This is the selection rule of molecular infrared spectra: a dipole proportional to `x` connects only neighbouring vibrational levels, so a harmonic molecule absorbs at the single frequency `ω`.

The module builds the truncated matrices from the ladder operators. `ladder_operators(n_levels)` puts `√1, √2, …, √(N − 1)` on the superdiagonal,

```python
a = np.diag(np.sqrt(np.arange(1, n_levels, dtype=float)), k=1).astype(complex)
return a, dagger(a)
```

and `oscillator_xp_matrices(n_levels)` combines them:

```python
a, ad = ladder_operators(n_levels)
return (a + ad) / np.sqrt(2), 1j * (ad - a) / np.sqrt(2)
```

Position `n` of an array holds `|n⟩`, so `⟨m|A|n⟩` is `A[m, n]`.

**Example 5.11** (x and p in the number basis). The program prints the `5 × 5` matrices and computes the elements independently as integrals, `∫ψ_{n−1}xψ_n dx` and `−i∫ψ_{n−1}ψ_n′ dx`:

```text
--- Example 5.11: x and p in the number basis
x (N = 5):
    0.00000  0.70711  0.00000  0.00000  0.00000
    0.70711  0.00000  1.00000  0.00000  0.00000
    0.00000  1.00000  0.00000  1.22474  0.00000
    0.00000  0.00000  1.22474  0.00000  1.41421
    0.00000  0.00000  0.00000  1.41421  0.00000
p/i (N = 5):
    0.00000 -0.70711  0.00000  0.00000  0.00000
    0.70711  0.00000 -1.00000  0.00000  0.00000
    0.00000  1.00000  0.00000 -1.22474  0.00000
    0.00000  0.00000  1.22474  0.00000 -1.41421
    0.00000  0.00000  0.00000  1.41421  0.00000
  n   <n-1|x|n> quadrature   sqrt(n/2)      <n-1|p|n> quadrature
  1   0.7071067812         0.7071067812   -0.7071067812i
  2   1.0000000000         1.0000000000   -1.0000000000i
  3   1.2247448714         1.2247448714   -1.2247448714i
  4   1.4142135624         1.4142135624   -1.4142135624i
```

The integrals reproduce `√(n/2)` to ten digits. `x` is real symmetric and `p` is `i` times a real antisymmetric matrix, so both are Hermitian, as observables must be. The elements grow like `√n` because a highly excited oscillator swings widely.

#### Matrix Elements of Powers

Powers of `x` are products of tridiagonal matrices, and `⟨m|x^k|n⟩` is a sum over all walks from level `n` to level `m` in `k` steps of ±1, each weighted by the elements it uses. For `x²` from `n` back to `n` there are two walks, up-down and down-up:

    ⟨n|x²|n⟩ = (n + 1)/2 + n/2 = n + ½.

So `⟨V⟩ = (n + ½)/2 = E_n/2` and therefore `⟨T⟩ = E_n/2`: kinetic and potential energy share equally in every eigenstate, the quantum form of the classical *virial theorem* for a parabola. For `x⁴`, write `⟨n|x⁴|n⟩ = Σ_m |⟨m|x²|n⟩|²`; `x²` connects `n` to `n − 2`, `n` and `n + 2` with elements `√(n(n−1))/2`, `n + ½` and `√((n+1)(n+2))/2`, so

    ⟨n|x⁴|n⟩ = [n(n−1) + (2n+1)² + (n+1)(n+2)]/4 = 3(2n² + 2n + 1)/4.

By the symmetry of `H = (p² + x²)/2`, `⟨n|p⁴|n⟩` is the same. This number returns in [§5.4.1](#541-the-finite-difference-levels) as the source of the finite-difference error.

**Example 5.12** (Diagonal elements of x^2, x^4 and p^4). The program forms the powers from `oscillator_xp_matrices(20)` and compares with quadratures and the closed form:

```text
--- Example 5.12: Diagonal elements of x^2, x^4 and p^4
  n   <x^2> matrix  quadrature   <x^4> matrix  quadrature   3(2n^2+2n+1)/4   <p^4> matrix
  0   0.50000000    0.50000000   0.75000000   0.75000000    0.75000000      0.75000000
  1   1.50000000    1.50000000   3.75000000   3.75000000    3.75000000      3.75000000
  2   2.50000000    2.50000000   9.75000000   9.75000000    9.75000000      9.75000000
  3   3.50000000    3.50000000   18.75000000   18.75000000    18.75000000      18.75000000
  4   4.50000000    4.50000000   30.75000000   30.75000000    30.75000000      30.75000000
```

Matrices, integrals and formula agree in every digit; the matrix route needs no grid at all. For `n = 0`, `¾` is the fourth moment `3σ⁴` of a Gaussian of variance `½`.

#### Exercises

**Exercise 5.9.** Show from `x² = (a² + a†² + aa† + a†a)/2` that `⟨n|x²|n⟩ = n + ½`, and explain without calculation why `⟨n|x³|n⟩ = 0`.

<details><summary>Answer</summary>

`a²` and `a†²` have no diagonal elements, and `aa† + a†a = 2N + 1`, giving `(2n + 1)/2`. For `x³`, an odd number of ±1 steps cannot return to the start; equivalently `|ψ_n|²` is even and `x³` odd.

</details>

**Exercise 5.10.** Find `⟨5|x²|3⟩` and `⟨1|x²|3⟩`, and check that the squares of the three elements in column 3 of `x²` add to `⟨3|x⁴|3⟩ = 18.75`.

<details><summary>Answer</summary>

`⟨5|x²|3⟩ = √(4·5)/2 = √5 = 2.236068` and `⟨1|x²|3⟩ = √(3·2)/2 = √1.5`. With `⟨3|x²|3⟩ = 3.5`, the sum is `1.5 + 12.25 + 5 = 18.75`. Exercise 5.12 shows what is lost when the `√5` term is missing.

</details>

### 5.2.3 Truncation and the Commutator

A computer holds `N × N` matrices, so every calculation keeps only `|0⟩ … |N−1⟩`: it *truncates* the basis. That looks like a harmless approximation, and for most purposes it is, but it hides a trap that reveals something fundamental.

#### What a Finite Basis Loses

The truncated `a` is exact: every `√n` it contains is the true one. The product `aa†` is not. Its top element is `Σ_k ⟨N−1|a|k⟩⟨k|a†|N−1⟩`, whose only true term passes through `k = N` and equals `N`; the truncation has no level `N`, so the element is `0`. Meanwhile `a†a` keeps its exact top element `N − 1`. Hence

    [a, a†]_N = diag(1, 1, …, 1, −(N − 1)).

The same happens to `(x² + p²)/2`: it is diagonal with `n + ½`, except a top entry `(N − 1)/2` instead of `N − ½`. A ladder with its top rung sawn off is the picture: every lower rung is where it should be, but whoever stands on the top rung finds nothing to reach for.

**Example 5.13** (Truncation to N = 10). The program forms the commutator of `ladder_operators(10)` with the module's `commutator`, and `(x² + p²)/2` from `oscillator_xp_matrices(10)`:

```text
--- Example 5.13: Truncation to N = 10
diag [a, a+]       = [1 1 1 1 1 1 1 1 1 -9]
Tr [a, a+]         = 0.0
diag (x^2 + p^2)/2 = [0.5 1.5 2.5 3.5 4.5 5.5 6.5 7.5 8.5 4.5]
largest off-diagonal |(x^2 + p^2)/2| < 1e-14
```

The commutator is `1` on nine levels and `−9` on the tenth; the "energy" is exactly diagonal, correct on levels 0 to 8, and `4.5` instead of `9.5` on level 9. Nothing is wrong with the code, and the next topic shows that no code could do better.

#### The Trace Argument

The *trace*, the sum of the diagonal elements, satisfies `Tr(AB) = Tr(BA)` for finite square matrices, since both equal `Σ_ij A_ij B_ji`. Therefore `Tr[A, B] = 0` for every pair of finite matrices, while `Tr 1 = N`. No pair of `N × N` matrices satisfies `[a, a†] = 1`, or `[x, p] = i`, for any finite `N`. Truncation must spoil the commutator somewhere; in the number basis the damage lands on the top level, with exactly the `−(N − 1)` that makes the trace vanish.

This is physics, not numerics: *the quantum mechanics of a particle on a line cannot be represented by finite matrices*. Spin, in [§8.2.1](08-spin.md#821-products-commutators-and-anticommutators), lives in two dimensions, but its commutators, such as `[S_x, S_y] = iħS_z`, have traceless right-hand sides; the canonical commutator, a multiple of the identity, is different in kind. A bookkeeping picture: in a closed economy every payment is someone's receipt, so net transfers sum to zero; a commutator is a net transfer, and a trace of `N` would need money from outside the books, a level `|N⟩` that the truncation has removed.

**Example 5.14** (Every finite commutator is traceless). The program draws two random complex `6 × 6` matrices from a seeded generator, and forms `[x, p]` from the truncated `N = 10` matrices:

```text
--- Example 5.14: Every finite commutator is traceless
random 6x6 A, B: Tr AB = -4.422158-0.148361i, |Tr [A, B]| < 1e-12
truncated x, p (N = 10): diag [x, p]/i = [1 1 1 1 1 1 1 1 1 -9]
Tr [x, p] = 0.0, while Tr(i 1) would be 10i
```

`Tr AB` is unremarkable, but the trace of the commutator vanishes to round-off. The truncated `[x, p]` equals `i[a, a†]` exactly and fails in the same place. In infinite dimensions there is no contradiction, because `x` and `p` have no trace at all (Exercise 5.13).

#### Gauss–Hermite Nodes from the Truncated x

The truncated `x` has a second life. Its characteristic polynomial `D_N(λ) = det(λ − x_N)`, expanded along the last row, obeys

    D_N = λ D_{N−1} − ((N − 1)/2) D_{N−2},

the Hermite recurrence divided by powers of 2, so `D_N(λ) = H_N(λ)/2^N` and the eigenvalues of `x_N` are exactly the zeros of `H_N`. A tridiagonal matrix built from the recurrence of orthogonal polynomials is a *Jacobi matrix*, and Golub and Welsch (1969) showed that its eigenvalues are the nodes of *Gaussian quadrature*, with weights given by `√π` times the squared first components of the normalized eigenvectors. Gauss–Hermite quadrature with `N` nodes integrates `f(x)e^{−x²}` exactly for every polynomial `f` of degree up to `2N − 1`. The truncation that cannot hold the commutator is a perfect quadrature generator, because the characteristic polynomial never needed the missing level.

**Example 5.15** (Gauss-Hermite quadrature from the truncated x). The program diagonalizes `x_N` for `N = 10`, compares with SciPy's `roots_hermite`, and integrates two functions against `e^{−x²}`:

```text
--- Example 5.15: Gauss-Hermite quadrature from the truncated x
eigenvalues of x (N = 10): [-3.4362 -2.5327 -1.7567 -1.0366 -0.3429 0.3429 1.0366 1.7567 2.5327 3.4362]
largest 3.4361591;  max |eig - zeros of H_10| < 1e-12
weights sqrt(pi) v_0^2: max |w - Gauss-Hermite w| < 1e-12
int x^8 e^(-x^2) dx: quadrature 11.6317283966, exact 105 sqrt(pi)/16 = 11.6317283966
int cos x e^(-x^2) dx: quadrature 1.3803884470, exact sqrt(pi) e^(-1/4) = 1.3803884470
```

The eigenvalues are the zeros of `H₁₀` to round-off, the largest `3.4361591`, and the weights are the Gauss–Hermite weights. Ten nodes integrate `x⁸e^{−x²}` exactly, `Γ(9/2) = 105√π/16`, and `cos x · e^{−x²}` to ten digits.

#### Exercises

**Exercise 5.11.** Show that the characteristic polynomial of the `N × N` truncated `x` obeys `D_N = λD_{N−1} − ((N − 1)/2)D_{N−2}`, so that its eigenvalues are the zeros of `H_N`. Find the largest one for `N = 10`.

<details><summary>Answer</summary>

Expanding `det(λ − x_N)` along the last row, the diagonal entry `λ` multiplies `D_{N−1}`, and the off-diagonal entry `−√((N−1)/2)` multiplies a minor whose last column holds the single entry `−√((N−1)/2)`, giving `−((N−1)/2)D_{N−2}`. This is the recurrence of the monic `H_N(λ)/2^N`. The largest node for `N = 10` is `3.436159`.

</details>

**Exercise 5.12.** Compute `⟨3|x⁴|3⟩` from truncated matrices with `N = 5` and `N = 6`, and compare with the exact `3(2n² + 2n + 1)/4`. Which matrix elements does the smaller basis lose? How large must `N` be for `⟨n|x^k|n⟩` in general?

<details><summary>Answer</summary>

`13.75` with `N = 5` and `18.75`, the exact value, with `N = 6`. In `Σ_m |⟨m|x²|3⟩|²` over `m = 1, 3, 5`, the `N = 5` basis loses `|⟨5|x²|3⟩|² = 5`. A walk of `k` steps returning to `n` climbs at most to `n + k/2`, so the basis needs `N ≥ n + k/2 + 1`.

</details>

**Exercise 5.13.** Prove that no pair of finite matrices satisfies `[x, p] = iħ`. Does the argument forbid `[a, a†] = 1` on an infinite-dimensional space?

<details><summary>Answer</summary>

The trace of a finite commutator is zero, the trace of `iħ·1` is `iħN`. In infinite dimensions `Tr AB = Tr BA` needs *trace-class* operators, those with a finite, basis-independent trace, and `x`, `p`, `a`, `a†` are not; `Tr 1` is itself infinite. There is no contradiction.

</details>

## 5.3 Coherent States

The eigenstates `ψ_n` are stationary: their densities never move. A classical oscillator swings. Where is the swinging pendulum in quantum mechanics? [§5.3.1](#531-eigenstates-of-the-lowering-operator) constructs the *coherent states*, superpositions of all the `ψ_n` that Schrödinger (1926) found while looking for exactly this, and that Glauber (1963) made the foundation of quantum optics. [§5.3.2](#532-motion-without-spreading) follows them in time, compares them with states that do change shape, and runs them on a grid.

### 5.3.1 Eigenstates of the Lowering Operator

A classical oscillator is a point `(x, p)` in phase space, which can be packed into one complex number `α = (x + ip)/√2`. The quantum counterpart of "the oscillator is at `α`" is "the state is an eigenstate of `a` with eigenvalue `α`".

#### Constructing the Coherent State

Look for `|α⟩ = Σ c_n|n⟩` with `a|α⟩ = α|α⟩`. Since `a|α⟩ = Σ_n c_{n+1}√(n+1)|n⟩`, the coefficients satisfy `c_{n+1} = αc_n/√(n+1)`, so `c_n = αⁿc₀/√(n!)`, and normalization (`Σ|α|^{2n}/n! = e^{|α|²}`) fixes `c₀`:

    |α⟩ = e^{−|α|²/2} Σ_n αⁿ/√(n!) |n⟩.

There is one for every complex `α`, that is, for every point of phase space, and `α = 0` is the ground state. Because `a` is not Hermitian, its eigenvalues can be complex and its eigenvectors are not orthogonal (Exercise 5.15). The module computes the amplitudes through logarithms, avoiding the overflow of `n!`:

```python
n = np.arange(n_levels)
log_mag = n * np.log(abs(alpha) + 1e-300) - 0.5 * special.gammaln(n + 1) - abs(alpha) ** 2 / 2
return np.exp(log_mag) * np.exp(1j * n * np.angle(alpha))
```

The tiny `1e-300` keeps the logarithm finite for `α = 0`.

**Example 5.16** (A coherent state with alpha = 2). The program builds `coherent_state(2.0, 60)`, checks the probability beyond the 60 kept levels with SciPy's Poisson survival function, computes the mean and variance of `n`, and tests the eigenvalue equation with the truncated `a`:

```text
--- Example 5.16: A coherent state with alpha = 2
norm = 1.000000000000, neglected tail P(n >= 60) = 3.1e-48
<n> = 4.000000, Var n = 4.000000, max |P(n) - Poisson(4)| < 1e-14
max |a c - alpha c| on levels 0..58 < 1e-14
```

Sixty levels hold the state completely. The eigenvalue equation holds on every kept level but the last, where `a` would need the missing amplitude `c₆₀`: the truncation lesson of [§5.2.3](#523-truncation-and-the-commutator), harmless here because `c₆₀` is negligible.

#### Poisson Statistics

The probability of `n` quanta is

    P(n) = e^{−|α|²} |α|^{2n}/n!,

a *Poisson distribution*, the law of counts of independent random events, such as raindrops on a tile in a minute. Its variance equals its mean, so `⟨n⟩ = |α|²`, `Δn = |α|` and `Δn/⟨n⟩ = 1/|α|`. The light of a well-stabilized laser is very nearly a coherent state of the field mode, and the photons reaching a detector show exactly these statistics; `Δn = √⟨n⟩` is the *shot noise*. A bright beam has large absolute but tiny relative fluctuations, which is why a laser looks steady.

**Example 5.17** (Relative number fluctuations fall as 1/|alpha|). The program builds coherent states with `|α| = 1, 2, 5, 10`, each truncated well beyond its distribution:

```text
--- Example 5.17: Relative number fluctuations fall as 1/|alpha|
   alpha   levels   <n>          dn          dn/<n>     1/|alpha|
     1.0     40      1.000000    1.000000   1.000000   1.000000
     2.0     60      4.000000    2.000000   0.500000   0.500000
     5.0    120     25.000000    5.000000   0.200000   0.200000
    10.0    250    100.000000   10.000000   0.100000   0.100000
```

One quantum on average comes with a 100% spread, a hundred quanta with 10%. A macroscopic oscillation, with `|α|²` of order `10²⁷` (Example 5.2), fluctuates by a few parts in `10¹⁴`: one way the classical world emerges from the quantum one.

#### The Coherent State in Position Space

Write `α = (x_c + ip_c)/√2`, with the centre `(x_c, p_c)` in phase space (`x0` and `p0` in the code below). In position space `aψ = αψ` reads `(x + d/dx)ψ = (x_c + ip_c)ψ`, a first-order equation whose normalized solution is

    ψ_α(x) = π^{−1/4} exp(−(x − x_c)²/2 + i p_c x − i x_c p_c/2):

the ground-state Gaussian moved to `x_c` and given momentum `p_c` by the plane wave `e^{ip_c x}` of [§2.1.2](02-schrodinger-equation.md#212-phase-what-can-and-cannot-be-measured). The constant phase `e^{−ix_c p_c/2}` makes it agree exactly with the number-basis sum. The module implements this as `coherent_wavefunction`:

```python
x0, p0 = np.sqrt(2) * alpha.real, np.sqrt(2) * alpha.imag
return np.pi ** -0.25 * np.exp(-((x - x0) ** 2) / 2 + 1j * p0 * x - 0.5j * x0 * p0)
```

A coherent state is the ground state picked up and set down elsewhere in phase space: same shape, same spreads `Δx = Δp = 1/√2`, new centre.

**Example 5.18** (The coherent state is a displaced ground state). For `α = 1 + 0.5i` the program sums `Σc_nψ_n(x)` and compares with `coherent_wavefunction`:

```text
--- Example 5.18: The coherent state is a displaced ground state
alpha = 1 + 0.5i: max |sum c_n psi_n(x) - psi_alpha(x)| < 1e-12
<x> = 1.41421356 (sqrt2 Re alpha = 1.41421356),  <p> = 0.70710678 (sqrt2 Im alpha = 0.70710678)
dx = 0.70710678, dp = 0.70710678
```

The two constructions agree point by point, phase included. The real part of `α` is a position and the imaginary part a momentum, each in units of `1/√2`.

#### Exercises

**Exercise 5.14.** For `α = 2`, show that `n = 3` and `n = 4` are equally probable and more probable than any other `n`, and give that probability.

<details><summary>Answer</summary>

`P(n)/P(n−1) = |α|²/n = 4/n`, which is 1 at `n = 4`, above 1 before and below 1 after. So `P(3) = P(4) = e^{−4}4³/3! = 32e^{−4}/3 = 0.195367`.

</details>

**Exercise 5.15.** Show that `|⟨α|β⟩|² = e^{−|α−β|²}`. Evaluate it for `α = 2, β = −2` and for `α = 2, β = 2.5`.

<details><summary>Answer</summary>

`⟨α|β⟩ = e^{−|α|²/2 − |β|²/2} Σ(α*β)ⁿ/n! = e^{−|α|²/2 − |β|²/2 + α*β}`, whose squared modulus is `e^{−|α−β|²}`. For `β = −2` it is `e^{−16} = 1.1254 × 10⁻⁷`: packets on opposite sides of the well are practically orthogonal. For `β = 2.5` it is `e^{−0.25} = 0.778801`: packets closer than their width overlap strongly.

</details>

### 5.3.2 Motion Without Spreading

Each number state evolves by a phase, `|n⟩ → e^{−iE_nt}|n⟩`, as the stationary states of [§2.2.3](02-schrodinger-equation.md#223-stationary-states) do, with `E_n = n + ½`. A superposition changes in time because the phases turn at different rates. For a coherent state the result is remarkably simple.

#### Exact Time Evolution in the Number Basis

Applying the phases,

    c_n(t) = e^{−it/2} e^{−|α|²/2} (αe^{−it})ⁿ/√(n!).

Apart from the undetectable overall phase `e^{−it/2}`, this is the coherent state with `α(t) = αe^{−it}`. The state stays coherent forever, and its label turns clockwise in the complex plane at rate `ω`. Since `⟨x⟩ = √2 Re α(t)` and `⟨p⟩ = √2 Im α(t)`,

    ⟨x⟩(t) = √2 |α| cos(t − arg α),      ⟨p⟩(t) = −√2 |α| sin(t − arg α),

exactly the classical orbit, while `Δx = Δp = 1/√2` at all times. In phase space a classical oscillator is a point circling clockwise; a coherent state is a small round blob riding the same circle, like a coin glued to a turning record. Because the blob is round, rotation never changes its projections on the `x` and `p` axes.

**Example 5.19** (The coherent state follows the classical orbit). The program evolves `coherent_state(2.0, 60)` exactly and evaluates `⟨x⟩` and `Δx·Δp` with `oscillator_xp_matrices(60)` and the helpers `expectation` and `operator_spread` of [Chapter 3](03-uncertainty.md):

```text
--- Example 5.19: The coherent state follows the classical orbit
     t      <x>(t)     sqrt2 alpha cos t   dx dp
  0.0000  +2.828427   +2.828427          0.500000
  1.0000  +1.528206   +1.528206          0.500000
  2.0000  -1.177041   -1.177041          0.500000
  3.1416  -2.828427   -2.828427          0.500000
```

The centre follows `2√2 cos t` to twelve digits, and `Δx·Δp` stays at its minimum `½`. The program also checks that the evolved state is `|αe^{−it}⟩` up to a phase. The notebook's space–time density map shows the result: a Gaussian swinging between `±2√2` without changing shape, the quantum pendulum.

#### Ehrenfest's Theorem and the Classical Orbit

Is the classical motion of `⟨x⟩` special to coherent states? For an operator `A` without explicit time dependence, `i dψ/dt = Hψ` gives

    d⟨A⟩/dt = i⟨Hψ|Aψ⟩ − i⟨ψ|AHψ⟩ = i⟨[H, A]⟩,

using the Hermiticity of `H`. With `[H, x] = −ip` and `[H, p] = iV′(x)`, this is *Ehrenfest's theorem* (Ehrenfest 1927), met in [§3.3.1](03-uncertainty.md#331-commutators):

    d⟨x⟩/dt = ⟨p⟩,       d⟨p⟩/dt = −⟨V′(x)⟩.

These are Newton's equations with one catch: the force is the average of `V′`, not `V′` at the average position. For the oscillator `V′(x) = x` is linear, the two coincide, and the means obey the classical equations exactly *for every state*. What singles out coherent states is therefore not their classical centre but their unchanging width.

**Example 5.20** (Ehrenfest without coherence: (|0> + |1>)/sqrt2). The equal superposition of the two lowest levels is far from coherent. From the matrix elements, `⟨x⟩ = cos t/√2`, and since `x²` has no element between `|0⟩` and `|1⟩`, `⟨x²⟩ = ½(½ + 3/2) = 1` and `Δx² = 1 − cos²t/2`:

```text
--- Example 5.20: Ehrenfest without coherence: (|0> + |1>)/sqrt2
     t      <x>      cos t/sqrt2     dx       sqrt(1 - cos^2 t/2)
  0.0000  +0.707107  +0.707107     0.707107  0.707107
  0.7854  +0.500000  +0.500000     0.866025  0.866025
  1.5708  +0.000000  +0.000000     1.000000  1.000000
  3.1416  -0.707107  -0.707107     0.707107  0.707107
```

The centre swings classically, and the program confirms `⟨p⟩ = d⟨x⟩/dt = −sin t/√2`. But the width breathes, from `0.707` at the turning points to `1.000` in the middle: this lopsided state, with a large lobe on one side and a small one on the other, reshapes as it swings. Ehrenfest guarantees the centre; only coherence guarantees the shape.

#### A Squeezed Packet Breathes

A Gaussian of width `σ ≠ 1/√2` starts with minimum uncertainty, `Δx = σ` and `Δp = 1/(2σ)`, but its phase-space blob is an ellipse, and as the oscillator turns phase space the ellipse's projection on the `x` axis changes. Applying `d⟨A⟩/dt = i⟨[H, A]⟩` to `x²`, `p²` and `xp + px` gives a closed linear system,

    d⟨x²⟩/dt = ⟨xp + px⟩,   d⟨p²⟩/dt = −⟨xp + px⟩,   d⟨xp + px⟩/dt = 2⟨p²⟩ − 2⟨x²⟩,

the equations of a cloud of points each turning rigidly, `x(t) = x cos t + p sin t`. For an unchirped Gaussian (`⟨xp + px⟩ = 0` about its centre at `t = 0`),

    Δx²(t) = σ² cos²t + sin²t/(4σ²) = (σ² + 1/(4σ²))/2 + ((σ² − 1/(4σ²))/2) cos 2t,

and the same about a moving centre. The width breathes at `2ω`, twice the orbital frequency, unless `σ² = ½`; an ellipse looks the same after half a turn, so its projection repeats twice per orbit. Such states are called *squeezed*: one quadrature is pressed below the ground-state value, at the cost of the other.

**Example 5.21** (A squeezed packet breathes at 2 omega). The program takes `σ = 0.35`, half the ground-state width, displaced to `x_c = 2√2` as in the notebook, expands it in 120 Hermite functions by quadrature, and evolves it exactly:

```text
--- Example 5.21: A squeezed packet breathes at 2 omega
sigma = 0.35, x_c = 2 sqrt2: 120 number states hold 1.000000000000 of the norm
     t      <x>        x_c cos t    dx        formula    dp        formula
  0.0000  +2.828427  +2.828427   0.350000  0.350000   1.428571  1.428571
  0.7854  +2.000000  +2.000000   1.040028  1.040028   1.040028  1.040028
  1.5708  +0.000000  +0.000000   1.428571  1.428571   0.350000  0.350000
  2.3562  -2.000000  -2.000000   1.040028  1.040028   1.040028  1.040028
  3.1416  -2.828427  -2.828427   0.350000  0.350000   1.428571  1.428571
dx^2 at t = 0 is 0.245 of the vacuum value, -6.11 dB; dx dp at t = pi/4 is 1.081658
```

The centre follows the classical orbit, but the width grows from `0.35` at the turning point to `1/(2σ) = 1.428571` in the middle and is back after half a period: two breaths per orbit, with `Δx` and `Δp` trading places. At `t = π/4` the tilted ellipse projects badly on both axes and `Δx·Δp` rises to `(σ² + 1/(4σ²))/2 = 1.081658`. At `t = 0` the variance of `x` is `0.245` of the vacuum value, `6.11 dB` of squeezing in the language of optics. Gravitational-wave detectors such as LIGO inject squeezed light in this spirit, lowering the quantum noise of the quadrature they measure. The notebook shows the breathing packet beside the coherent one on the grid.

#### The Packet on the Grid

The same coherent packet can be evolved as a wave function with the finite-difference Hamiltonian of [§4.4.1](04-square-wells.md#441-the-grid-hamiltonian-in-a-box) and the time evolution of [§2.4.2](02-schrodinger-equation.md#242-exact-and-naive-propagation). The program builds `fd_hamiltonian(x²/2, h)` on 399 points of `[−10, 10]` (`h = 0.05`), loads `coherent_wavefunction(2, x)`, and applies the core's `evolve` for half a period.

**Example 5.22** (The coherent packet on the finite-difference grid).

```text
--- Example 5.22: The coherent packet on the finite-difference grid
grid h = 0.05, after t = pi: <x> = -2.828387 (off by 4.0e-05), dx = 0.707078 (off by -2.9e-05)
```

The packet reaches the far turning point with its width intact, within a few times `10⁻⁵` of `−2√2` and `1/√2`. The deviations are the `O(h²)` grid error, and they have a sign: the packet falls slightly short. [§5.4.1](#541-the-finite-difference-levels) shows that the grid levels are too low by an amount growing with `n`, so their spacings are slightly less than 1, and the grid oscillator runs slow (Exercise 5.18).

#### Exercises

**Exercise 5.16.** Derive `d⟨x⟩/dt = ⟨p⟩` and `d⟨p⟩/dt = −⟨x⟩` for the oscillator from `d⟨A⟩/dt = i⟨[H, A]⟩`, and solve them.

<details><summary>Answer</summary>

`[H, x] = ½[p², x] = ½(p[p, x] + [p, x]p) = −ip` and `[H, p] = ½[x², p] = ix`, so `d⟨x⟩/dt = ⟨p⟩` and `d⟨p⟩/dt = −⟨x⟩`. Hence `⟨x⟩ = ⟨x⟩₀ cos t + ⟨p⟩₀ sin t` for every state.

</details>

**Exercise 5.17.** Where does the coherent state with `α = 2i` start, and in which direction does it move? Give `⟨x⟩(t)`.

<details><summary>Answer</summary>

`x_c = 0` and `p_c = 2√2`: it starts at the centre moving right at full speed. With `arg α = π/2`, `⟨x⟩ = 2√2 sin t`, which is `2.380039` at `t = 1` and reaches `2√2` at `t = π/2`.

</details>

**Exercise 5.18.** In Example 5.22 the grid packet reaches only `−2.828387`. Using `E_n(h) = n + ½ − h²(2n² + 2n + 1)/32` from [§5.4.1](#541-the-finite-difference-levels), show that neighbouring grid levels are spaced by `1 − h²(n + 1)/8`, and with `n = ⟨n⟩ = 4` predict `⟨x⟩(π)`.

<details><summary>Answer</summary>

The difference of consecutive levels is `1 − h²(4n + 4)/32 = 1 − h²(n + 1)/8`, which is `ω_eff = 0.998437` at `h = 0.05`, `n = 4`. After `t = π` the packet has turned through `πω_eff`, so `⟨x⟩ ≈ −2√2 cos(π(1 − ω_eff)) = −2.828393`, within `10⁻⁵` of the grid value.

</details>

**Exercise 5.19.** A Gaussian of width `σ ≠ 1/√2` in the oscillator has a classical centre but an oscillating width. At what frequency? Where is the width smallest if `σ > 1/√2`?

<details><summary>Answer</summary>

`Δx²(t)` contains `cos 2ωt`, so the width breathes at `2ω`: a squeezed state. For `σ > 1/√2` the coefficient of `cos 2t` is positive, so the width is largest at the turning points and smallest, `1/(2σ)`, a quarter period later; for `σ = 1.2` that is `0.416667`.

</details>

## 5.4 The Oscillator on a Grid

The oscillator is the one potential where the finite-difference method of [§4.4.1](04-square-wells.md#441-the-grid-hamiltonian-in-a-box) can be checked against exact levels for every `n`, and where its error can be predicted in closed form. [§5.4.1](#541-the-finite-difference-levels) derives the error formula; [§5.4.2](#542-not-variational-and-what-comes-next) compares the grid with a method that errs high, removes the leading error, and finds where a grid stops being trustworthy.

### 5.4.1 The Finite-Difference Levels

On a grid `x_j` with spacing `h`, [§4.4.1](04-square-wells.md#441-the-grid-hamiltonian-in-a-box) replaced the kinetic energy `−½ d²/dx²` by the three-point difference, so that the Hamiltonian becomes the tridiagonal matrix with `1/h² + V_j` on the diagonal and `−1/(2h²)` beside it, and walls one step outside the grid force `ψ = 0` there. The module wraps this for the oscillator:

```python
x, h = grid(n_points, length)
w, _ = eigenstates(fd_hamiltonian(x**2 / 2, h), k=k)
return w, h
```

That is all of `fd_oscillator_levels(n_points, length, k)`: the lowest `k` eigenvalues on `n_points` interior points of `[−L/2, L/2]`.

#### Two Errors of Opposite Sign

A grid calculation of a bound state makes two separate approximations, and for the oscillator they push in opposite directions.

- **The walls.** The true oscillator lives on the whole line. The grid puts hard walls at `±L/2`, which squeeze the wave function and, as [§4.4.3](04-square-wells.md#443-the-box-around-the-well) showed for the finite well, raise its energy. This *domain error* is positive. It is tiny once the walls are far beyond the turning point, because the wave function there is already of order `e^{−(L/2)²/2}`.
- **The grid.** The three-point difference sees too little curvature. Apply it to a plane wave `e^{ipx}`:

      −(e^{ip(x+h)} − 2e^{ipx} + e^{ip(x−h)})/(2h²) = ((1 − cos ph)/h²) e^{ipx}.

  So the grid replaces the kinetic energy `p²/2` by `(1 − cos ph)/h²`. Expanding the cosine,

      (1 − cos ph)/h² = p²/2 − h²p⁴/24 + h⁴p⁶/720 − …,

  which is smaller than `p²/2` for every `p`, since `cos y ≥ 1 − y²/2`. This *discretization error* is negative.

Which one wins depends on the box. A small box with a fine grid is dominated by the walls; a large box by the grid. Good practice makes the box large enough that the domain error is invisible, and then studies the grid error alone.

**Example 5.23** (Two errors of opposite sign: walls and grid). The program fixes `h = 0.05` and varies the box length `L`, using `fd_oscillator_levels(n, L, 1)` with `n = L/h − 1` points:

```text
--- Example 5.23: Two errors of opposite sign: walls and grid
   box L   points   E_0(h = 0.05)      E_0 - 1/2
     5.0     99     0.5048806398    +4.881e-03
     6.0    119     0.5003139987    +3.140e-04
     8.0    159     0.4999223589    -7.764e-05
    10.0    199     0.4999218629    -7.814e-05
    20.0    399     0.4999218628    -7.814e-05
grid-only prediction -h^2/32 = -7.813e-05
```

With walls at `±2.5`, only two and a half times the turning point `x = 1` of the ground state, the walls dominate and `E₀` is too high by `4.9 × 10⁻³`. At `±3` the walls still win; between `L = 6` and `L = 8` the two errors cancel exactly, a coincidence a careless check would take for accuracy. From `L = 8` on, the error settles at the grid's `−7.81 × 10⁻⁵`. Boxes of `L = 10` and `L = 20` agree to `10⁻⁹`.

#### The h² Error Formula

To find the grid error of level `n`, treat the extra term `−h²p⁴/24` as a small change of the Hamiltonian. When a Hamiltonian changes by a small amount `δH`, each energy changes, to first order, by the average of `δH` in the unperturbed state:

    δE_n ≈ ⟨n|δH|n⟩.

This is the leading result of *perturbation theory*, which [§11.1.1](11-approximation-methods.md#1111-expanding-in-a-small-parameter) derives. It is plausible already, since a small change of the operator should change its average in the old state by the average of the change. With `δH = −h²p⁴/24` and `⟨n|p⁴|n⟩ = 3(2n² + 2n + 1)/4` from [§5.2.2](#522-position-and-momentum-as-matrices),

    E_n(h) = n + ½ − h²(2n² + 2n + 1)/32 + O(h⁴).

Three predictions follow. The levels lie *below* the exact ones. The error is proportional to `h²`, so halving `h` divides it by 4. And it grows like `n²`, because higher states oscillate faster on the same grid: their momenta reach `√(2n + 1)`, and the relative error of the three-point formula grows with `(ph)²`.

**Example 5.24** (The h^2 law for the finite-difference levels). The program computes the four lowest levels on `[−10, 10]` with `h = 0.1` (199 points) and `h = 0.05` (399 points):

```text
--- Example 5.24: The h^2 law for the finite-difference levels
  n   E_n(h = 0.1)  E_n(h = 0.05)  ratio   predicted  actual (h = 0.1)
  0   0.49968730    0.49992186     4.002   -0.000313  -0.000313
  1   1.49843574    1.49960927     4.003   -0.001563  -0.001564
  2   2.49593063    2.49898395     4.005   -0.004063  -0.004069
  3   3.49216962    3.49804576     4.007   -0.007813  -0.007830
```

Halving `h` divides every error by 4.00 to 4.01, and the formula `−h²(2n² + 2n + 1)/32` predicts each error at `h = 0.1` to within 0.3%. The remainder is the `O(h⁴)` term, which also grows with `n` and is why the ratio creeps above 4 for the higher levels. The computational-physics book, §11.1.2, finds the same ladder with its own Jacobi solver and the same error formula.

#### Exercises

**Exercise 5.20.** Show that `⟨n|p⁴|n⟩ = ⟨n|x⁴|n⟩ = 3(2n² + 2n + 1)/4`, using `p = i(a† − a)/√2`.

<details><summary>Answer</summary>

`p⁴ = (a† − a)⁴/4`, since `i⁴ = 1`. A diagonal element counts paths of four steps returning to `n`: two up and two down. Each such term contains two factors of `−a` and so carries the sign `(−1)² = +1`, exactly as in `(a + a†)⁴`. Hence `⟨n|p⁴|n⟩ = ⟨n|x⁴|n⟩`, which [§5.2.2](#522-position-and-momentum-as-matrices) found to be `[n(n−1) + (2n+1)² + (n+1)(n+2)]/4 = 3(2n² + 2n + 1)/4`.

</details>

**Exercise 5.21.** Predict the error of `E₂` at `h = 0.2` on `[−10, 10]` and compare with `fd_oscillator_levels(99, 20.0, 3)`.

<details><summary>Answer</summary>

`−h² · 13/32 = −0.04 · 13/32 = −0.01625`. The grid gives `E₂ − 5/2 = −0.01636`, so the first-order formula is now off by 0.7%, more than at `h = 0.1`, because the neglected `O(h⁴)` term has grown by a factor of 16 while the leading term grew by 4.

</details>

### 5.4.2 Not Variational, and What Comes Next

A method whose levels are guaranteed to lie above the true ones is called *variational*. The finite-difference method is not; for the oscillator it errs low. This section explains the difference, uses the known form of the error to remove it, and maps out the range of levels a given grid can be trusted for.

#### Levels Below the Truth

The *variational principle*, which [§11.4.1](11-approximation-methods.md#1141-an-upper-bound-from-any-trial-state) develops, says that for any normalized trial function `φ`, the average `⟨φ|H|φ⟩` is at least the ground-state energy `E₀`. Expanding `φ = Σ c_n ψ_n` gives `⟨φ|H|φ⟩ = Σ |c_n|² E_n`, a weighted average of the levels, which cannot lie below the smallest. The *Rayleigh–Ritz method* restricts `H` to a finite set of basis functions and diagonalizes; each eigenvalue it gives is an upper bound to the corresponding exact level.

The grid does not work this way. It does not restrict the true `H` to a subspace; it replaces `H` by a different operator, with a smaller kinetic energy, and no bound survives the change of operator. For a smooth potential like this one the grid levels lie below because the grid's kinetic operator is smaller, not because of any principle; at a step in the potential the sampling error can push them above ([§4.4.1](04-square-wells.md#441-the-grid-hamiltonian-in-a-box), Example 4.20).

**Example 5.25** (Finite differences below, Rayleigh-Ritz above). For a variational comparison the program uses the eigenfunctions of the infinite well of [§4.1.1](04-square-wells.md#411-standing-waves-between-hard-walls), `√(2/L) sin(kπ(x + L/2)/L)` on `[−10, 10]`, as a basis. The kinetic energy is diagonal in that basis, `(kπ/L)²/2`, and the matrix of `x²/2` is computed by Gauss–Legendre quadrature. Diagonalizing the `K × K` matrix gives Ritz upper bounds:

```text
--- Example 5.25: Finite differences below, Rayleigh-Ritz above
  method                    E_0             E_1
  FD, h = 0.2000            0.4987468513    1.4937215171
  FD, h = 0.1000            0.4996873043    1.4984357367
  Ritz, 20 box sines        0.5000837832    1.5006492759
  Ritz, 30 box sines        0.5000000004    1.5000000041
  Ritz, 40 box sines        0.5000000000    1.5000000000
  Ritz, 60 box sines        0.5000000000    1.5000000000
  exact                     0.5000000000    1.5000000000
```

The finite-difference levels approach `½` and `3/2` from below, the Ritz levels from above, and both converge. The Ritz values fall as the basis grows, because a larger subspace can only lower a constrained minimum, and they converge very fast once the basis resolves the momenta of the state: 30 sines reach `k = 30π/20 ≈ 4.7`, enough for a ground state whose momentum spread is `0.71`. The grid gives no such bound, but its error has a known form, which is just as useful.

#### Richardson Extrapolation

Since `E_n(h) = E_n + C_n h² + O(h⁴)`, two grids determine the unknown `C_n` and eliminate it. With `h` and `h/2`,

    4E_n(h/2) − E_n(h) = 4E_n + C_n h² − E_n − C_n h² + O(h⁴) = 3E_n + O(h⁴),

so `(4E_n(h/2) − E_n(h))/3` has an error of order `h⁴`. This is *Richardson extrapolation* (Richardson 1911): use the known structure of an error to cancel it, at the cost of one more calculation. An archer who knows that every arrow lands the same distance low can aim high by that distance; Richardson's trick learns the distance from two shots.

**Example 5.26** (Richardson extrapolation removes the h^2 term). From the levels of Example 5.24:

```text
--- Example 5.26: Richardson extrapolation removes the h^2 term
  n   E_n(0.1) - exact   E_n(0.05) - exact   (4E(0.05) - E(0.1))/3 - exact
  0   -3.127e-04         -7.814e-05          +4.894e-08
  1   -1.564e-03         -3.907e-04          +4.412e-07
  2   -4.069e-03         -1.016e-03          +1.719e-06
  3   -7.830e-03         -1.954e-03          +4.476e-06
```

The extrapolated ground state is good to `5 × 10⁻⁸`, more than a thousand times better than the finer grid alone. The remaining errors are the `O(h⁴)` terms, now positive and growing with `n` faster than the `h²` term did. A different way to remove the `h²` term is to build it into the stencil: Numerov's method (Numerov 1924) uses the Schrödinger equation itself to correct the second difference and reaches `O(h⁴)` with the same three-point structure. The computational-physics book, §11.3, derives and implements it.

#### Errors Grow like n² Until the Walls Take Over

The `n²` growth of the error means that a fixed grid describes only a limited range of levels well. The higher a state, the more nodes it has, the shorter its local wavelength, and the fewer grid points sample each wiggle. At the same time its classical turning point `√(2n + 1)` moves outward, until it reaches the walls. Then the state no longer fits in the box, and the box, not the oscillator, sets its energy.

**Example 5.27** (Errors grow like n^2 until the walls take over). The program computes the lowest 80 levels on `[−10, 10]` with `h = 0.05` and compares their errors with the formula:

```text
--- Example 5.27: Errors grow like n^2 until the walls take over
   n    E_n(h = 0.05)    error       -h^2(2n^2+2n+1)/32   turning point
    0       0.499922   -7.814e-05   -7.813e-05           1.000
    5       5.495230   -4.770e-03   -4.766e-03           3.317
   10      10.482706   -1.729e-02   -1.727e-02           4.583
   20      20.434084   -6.592e-02   -6.570e-02           6.403
   30      30.353908   -1.461e-01   -1.454e-01           7.810
   40      40.242775   -2.572e-01   -2.563e-01           9.000
   50      50.480236   -1.976e-02   -3.985e-01           10.050
   60      63.050556   +2.551e+00   -5.720e-01           11.000
   70      78.194592   +7.695e+00   -7.766e-01           11.874
first level above n + 1/2: n = 51 (turning point 10.149, wall at 10)
```

Up to `n = 40` the formula tracks the error within 1%, and the error grows from `10⁻⁴` to `0.26` as `n²` predicts. At `n = 50` the turning point has reached the wall at `10`; the walls push the level up by almost `0.4`, nearly cancelling the grid error. From `n = 51` on, the levels lie above `n + ½`, and by `n = 70` they are off by 7.7: these are states of a box with a parabolic floor, whose spacing grows as the box's `n²` law takes over. Any grid calculation must check both the resolution, in points per local wavelength, and the domain, against the classical turning point.

#### Exercises

**Exercise 5.22.** What grid spacing makes the relative error of `E₁₀` equal to `10⁻⁴`? Check your answer with `fd_oscillator_levels`.

<details><summary>Answer</summary>

The relative error is `h²(2n² + 2n + 1)/(32(n + ½)) = 221h²/336` for `n = 10`. Setting it to `10⁻⁴` gives `h² = 1.52 × 10⁻⁴` and `h = 0.0123`. With 1621 points on `[−10, 10]` (`h = 0.0123`) the program finds a relative error of `1.00 × 10⁻⁴`. For `E₀` the same relative accuracy needs only `h = 0.04`, since its relative error is `h²/16`: the tenth level needs about three times as many points.

</details>

**Exercise 5.23.** Why does Richardson extrapolation with the factor 4 work for the finite-difference levels, and why would it fail if the error contained a term proportional to `h³`?

<details><summary>Answer</summary>

The symmetric three-point difference has an error expansion in even powers of `h` only, because it is unchanged when `h → −h`. The combination `(4E(h/2) − E(h))/3` cancels the `h²` term and leaves `h⁴`. An `h³` term would survive with `(4/8 − 1)/3 = −1/6` of its size, so the result would be only `O(h³)`. The method needs the form of the error, not just its order.

</details>

**Exercise 5.24.** On `[−10, 10]` with `h = 0.05`, how many levels are within 1% of `n + ½`? Is the limit set by the grid or by the walls?

<details><summary>Answer</summary>

The program finds that levels `n = 0 … 53` are within 1%, 54 levels in all, and that no level above `n = 53` is. The grid alone would allow more: its relative error `≈ h²n/16` reaches 1% only near `n = 64`. The walls set the limit. From `n = 51` the levels are above `n + ½`, and at `n = 54` the error is `+1.2%`, almost all of it from the walls.

</details>

## Further reading

- P. A. M. Dirac, *The Principles of Quantum Mechanics*, 4th ed., Oxford University Press, 1958.
- E. Schrödinger, *Der stetige Übergang von der Mikro- zur Makromechanik*, Die Naturwissenschaften, 1926.
- P. Ehrenfest, *Bemerkung über die angenäherte Gültigkeit der klassischen Mechanik innerhalb der Quantenmechanik*, Zeitschrift für Physik, 1927.
- R. J. Glauber, *Coherent and Incoherent States of the Radiation Field*, Physical Review, 1963.
- G. H. Golub and J. H. Welsch, *Calculation of Gauss Quadrature Rules*, Mathematics of Computation, 1969.
- B. V. Numerov, *A method of extrapolation of perturbations*, Monthly Notices of the Royal Astronomical Society, 1924.
- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press, 2018.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Vol. 1, Wiley, 1977.
