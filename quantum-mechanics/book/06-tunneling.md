# Chapter 6 — Scattering in One Dimension: Steps, Barriers and Tunneling

The chapters so far dealt with trapped particles. A particle in a box, a finite well or an oscillator has too little energy to escape, its wave function dies away at large distances, and only a discrete set of energies is allowed. Most particles in a laboratory are not trapped. An electron fired from a cathode, an alpha particle leaving a nucleus, or a conduction electron meeting the oxide layer between two wires moves freely far away and interacts only in a limited region. Its energy is not quantized. The question it poses is different: given a particle sent in from the left with a definite energy, what is the probability that it comes out on the right, and what is the probability that it bounces back?

This is **scattering**, and in one dimension it reduces to two numbers, the reflection probability `R` and the transmission probability `T`. Classically, `T = 1` if the energy exceeds the potential everywhere and `T = 0` if the particle meets a hill higher than its energy. Quantum mechanics replaces both answers. A particle with ample energy is partly reflected by a mere step, even a step *down*, and a particle with too little energy passes through a barrier it could never climb. That second effect, **tunnelling**, is the principle of the scanning tunnelling microscope, the reason uranium lives for billions of years while polonium-212 lives for a fraction of a microsecond, and the mechanism of flash memory.

After this chapter you will be able to define `R` and `T` correctly through the probability current, derive the transmission of a step and of a rectangular barrier, compute both with the course module `qm.py` and with a transfer-matrix method that handles any staircase, estimate tunnelling through a smooth barrier by the WKB formula and know when that estimate is off, and explain why two barriers in a row can transmit perfectly when one alone barely transmits at all. The chapter builds on the probability current of [§2.4.1](02-schrodinger-equation.md#241-the-continuity-equation), the momentum spread of [Chapter 3](03-uncertainty.md), and the matching conditions and finite well of [§4.2](04-square-wells.md#42-the-finite-square-well). [Chapter 7](07-two-level-systems.md) then turns from wave functions on a line to the vectors and matrices of Dirac notation.

Units are `ħ = m = 1` unless SI is stated, as in the module's docstrings, so a wave number is `k = √(2E)` and a speed `v = k`. Every Chapter 6 function in `qm.py` also takes `mass` and `hbar` for SI work (energies in joules, lengths in metres). The notebook `notebooks/ch06-tunneling.ipynb` draws every curve this chapter describes in words, and the program `book/examples/ch06.py` prints and checks every number quoted below.

## 6.1 Unbound States and Probability Current

A bound state is normalized; a scattering state is a plane wave that goes on forever, and no constant makes `∫|ψ|² dx` equal to 1. This sub chapter explains why that is no disaster, which quantity carries the physics instead (the probability current), and why it makes `R + T = 1` an exact law.

### 6.1.1 Plane Waves That Cannot Be Normalized

The stationary states of a free particle are the plane waves `e^{ikx}`. They are the language of scattering, but they are idealizations.

#### Bound and Unbound States

Take a potential that settles to a constant far away on both sides; set that constant to zero on the left. The time-independent Schrödinger equation of [§2.2.3](02-schrodinger-equation.md#223-stationary-states) is, in model units,

    −½ ψ″(x) + V(x) ψ(x) = E ψ(x).

Far to the left `V = 0`, the equation reads `ψ″ = −k²ψ` with `k = √(2E)`, and for `E > 0` its solutions are `e^{ikx}` and `e^{−ikx}`. Neither grows or decays. When `E < 0` the solutions are `e^{±κx}` instead, one of which blows up, and demanding that `ψ` stay finite on both sides is a condition only special energies can meet: that is how the bound-state energies of [Chapter 4](04-square-wells.md) were found. For `E > 0` nothing blows up, no condition is imposed, and **every** positive energy is allowed. The spectrum is continuous.

The price is normalization. The wave `A e^{ikx}` has `|ψ|² = |A|²` everywhere, so over a box of length `L` its integral is `|A|² L`, which grows without bound. A plane wave describes a particle equally likely to be anywhere on an infinite line. No real particle is like that, but over the region where the scattering happens a very long wave train looks exactly like a plane wave. In SI the wave number is `k = √(2mE)/ħ`, the wavelength `λ = 2π/k`, and the speed `v = ħk/m`.

**Example 6.1** (An electron at 1 eV as a plane wave). For an electron of kinetic energy 1 eV the program computes `k`, the wavelength `2π/k`, and the speed `ħk/m`. It checks the wavelength against `de_broglie_wavelength` of [§1.3.1](01-planck-and-photons.md#131-the-de-broglie-hypothesis), which computes `h/p` independently, and the speed against `√(2E/m)`:

```text
--- Example 6.1: An electron at 1 eV as a plane wave
k = sqrt(2mE)/hbar = 5.1232 /nm   wavelength 2 pi/k = 1.2264 nm
speed hbar k/m = 5.9310e+05 m/s   sqrt(2E/m) = 5.9310e+05 m/s
```

The wavelength, 1.23 nm, is a few atomic spacings, so a sub-nanometre barrier is *thin* for this electron. The speed, about 600 km/s, is the group velocity of a packet built from waves near `k`.

#### Wave Packets and the Stationary Picture

A real particle is a **wave packet**, a superposition of plane waves with wave numbers spread around a central `k₀`. [§2.3.1](02-schrodinger-equation.md#231-solving-the-free-particle-in-fourier-space) showed that a Gaussian packet whose density has standard deviation `σ` has a spread of wave numbers `Δk = 1/(2σ)`, the minimum product `Δx Δk = ½` of [§3.3.2](03-uncertainty.md#332-robertsons-inequality).

This is the trade-off between a drum hit and a sustained note: a short click contains a broad band of frequencies, a long note has a sharp pitch. A well-defined energy needs a long "note", a packet many wavelengths wide, and in the limit a single plane wave. The stationary picture asks how each single frequency is transmitted. A packet is transmitted component by component, each with its own `T(k)`, and its transmission is the average of `T(k)` over its spectrum. The computational-physics book, §12.4, finds exactly that average for a Gaussian packet hitting a barrier.

**Example 6.2** (A broad packet is nearly a plane wave). The program builds normalized Gaussian packets `gaussian_packet(x, σ, k0=1)` on an 800-unit periodic grid and measures their spread of wave numbers with `momentum_spread_fft`, the FFT routine of [§3.4.1](03-uncertainty.md#341-two-estimates-of-the-momentum-spread). The last column is the relative energy spread: with `E = k²/2`, a small spread `Δk` gives `ΔE ≈ k₀Δk`, so `ΔE/E₀ ≈ 2Δk/k₀`:

```text
--- Example 6.2: A broad packet is nearly a plane wave
  sigma    Delta k    1/(2 sigma)   Delta E/E0 ~ 2 Delta k/k0 (k0 = 1)
      2   0.250000   0.250000      0.500000
     20   0.025000   0.025000      0.050000
     50   0.010000   0.010000      0.020000
```

A packet of width 2, a third of a wavelength, has an energy spread of 50%: a "click" that probes many energies at once. A packet of width 50, eight wavelengths, has a spread of 2%, and it is practically a plane wave of energy `E₀`.

#### Probability Current of a Plane Wave

If `|ψ|²` cannot be normalized, what is a probability in scattering? The answer is the **probability current** of [§2.4.1](02-schrodinger-equation.md#241-the-continuity-equation),

    j(x) = (ħ/m) Im(ψ* ∂ψ/∂x),

the rate at which probability flows past the point `x`, in probability per unit time. For a plane wave `ψ = A e^{ikx}` we have `ψ′ = ikψ`, so `ψ*ψ′ = ik|A|²` and

    j = ħk|A|²/m = v |A|².

The current is the density `|A|²` times the speed `v = ħk/m`, the same law as for cars on a road (cars per kilometre times speed).

The current, not the density, is what a detector counts. A counter far to the right of a barrier clicks at a rate proportional to the transmitted current, one far to the left counts the reflected current. So we define

    R = j_reflected / j_incident,     T = j_transmitted / j_incident.

Both are ratios, so the overall scale of the plane waves cancels.

**Example 6.3** (The current of a plane wave). The course function `probability_current(psi, dx)` evaluates `(ħ/m) Im(ψ*ψ′)` on a periodic grid, taking the derivative by FFT. For waves that fit the box exactly the result must be `k|A|²` at every grid point:

```text
--- Example 6.3: The current of a plane wave
  A = 1.0, k = 1.0:  j = 1.0000000000 at every grid point   hbar k |A|^2/m = 1.0000
  A = 0.5, k = 1.0:  j = 0.2500000000 at every grid point   hbar k |A|^2/m = 0.2500
  A = 1.0, k = 0.5:  j = 0.5000000000 at every grid point   hbar k |A|^2/m = 0.5000
```

Halving the amplitude quarters the current; halving the wave number halves it. Both rules matter at a step, where the wave number changes and the amplitude adjusts.

#### Exercises

**Exercise 6.1.** Repeat Example 6.1 for a proton of kinetic energy 1 eV. How does its wavelength compare with the electron's, and what do you expect for its tunnelling through a 0.5 nm barrier?

<details><summary>Answer</summary>

`k = √(2m_p E)/ħ = 219.5 nm⁻¹` and `λ = 28.62 pm`, smaller than the electron's by `√(m_p/m_e) = 42.85`. The proton's wave is short compared with a 0.5 nm barrier, so the barrier is "thick" for it, and tunnelling is suppressed enormously (Exercise 6.10 puts a number on it).

</details>

**Exercise 6.2.** A packet has `σ = 20` and `k₀ = 1` in model units. Estimate its energy spread. How wide must a packet be for its energy to be defined to 1%?

<details><summary>Answer</summary>

`ΔE ≈ ħ²k₀Δk/m = k₀/(2σ) = 0.0250`, which is 5% of `E₀ = ½`. For `ΔE/E₀ = 2Δk/k₀ < 0.01` we need `Δk < 0.005`, i.e. `σ > 100` with `k₀ = 1`, about sixteen wavelengths.

</details>

### 6.1.2 The Continuity Equation and R + T = 1

In a stationary state probability cannot pile up anywhere. That fixes the current to be the same at every point, and makes reflection and transmission add up to one.

#### Why the Current Is Constant in a Stationary State

[§2.4.1](02-schrodinger-equation.md#241-the-continuity-equation) derived the **continuity equation** from the Schrödinger equation with a real potential:

    ∂ρ/∂t + ∂j/∂x = 0,     ρ = |Ψ|².

Probability in a short interval changes only by current flowing in or out at its ends. In a stationary state `Ψ(x, t) = ψ(x) e^{−iEt/ħ}`, the density `|ψ|²` does not depend on time, so `∂ρ/∂t = 0` and therefore `∂j/∂x = 0`. **The current has the same value at every `x`.**

To see it directly, differentiate `j = Im(ψ*ψ′)` (model units): `j′ = Im(ψ*′ψ′ + ψ*ψ″) = Im(ψ*ψ″)`, because `ψ*′ψ′ = |ψ′|²` is real. The Schrödinger equation gives `ψ″ = 2(V − E)ψ`, so `ψ*ψ″ = 2(V − E)|ψ|²`, which is real when `V` and `E` are real. Its imaginary part vanishes, and `j′ = 0`.

The constant current now gives the scattering balance. On the far left the wave is `e^{ik₁x} + r e^{−ik₁x}`: an incident wave of unit amplitude and a reflected one of amplitude `r`. On the far right it is `t e^{ik₂x}`, a transmitted wave only, since nothing comes in from the right. The next example shows that the current of the left-hand combination is the difference of the two currents, with no cross term. Constancy of `j` then says

    (ħk₁/m)(1 − |r|²) = (ħk₂/m)|t|²,

and dividing by the incident current `ħk₁/m`,

    R + T = 1,     R = |r|²,     T = (k₂/k₁)|t|².

The factor `k₂/k₁` is the ratio of the speeds on the two sides: as in the traffic analogy, a slower wave carries less current at the same amplitude.

**Example 6.4** (Density ripples, current does not). Take `ψ = e^{ix} + r e^{−ix}` with `|r| = 0.4` and an arbitrary phase. The incident and reflected waves interfere, so the density ripples like a standing wave. The current should be `k(1 − |r|²) = 0.84` at every point:

```text
--- Example 6.4: Density ripples, current does not
psi = e^(ix) + r e^(-ix), |r| = 0.4
  density: min 0.360065 = (1 - |r|)^2 = 0.360000,  max 1.959935 = (1 + |r|)^2 = 1.960000
  current: min 0.8400000000, max 0.8400000000;  1 - |r|^2 = 0.8400000000
```

The density swings between `(1 − |r|)²` and `(1 + |r|)²`, a factor of more than five (the grid samples the extremes only to 10⁻⁴). The current does not move at all. With `r = |r|e^{iφ}` the density is `1 + |r|² + 2|r| cos(2x − φ)`, and its cross term oscillates. In the current the cross terms drop out. With `w = r e^{−2ix}`, the derivative is `ψ′ = i(e^{ix} − r e^{−ix})`, and

    ψ*ψ′ = i(1 − |r|²) + i(w* − w).

Since `w* − w = −2i Im w` is purely imaginary, `i(w* − w)` is real and contributes nothing to `Im(ψ*ψ′)`, which is therefore `1 − |r|²` at every point. Incident and reflected waves *interfere in the density but not in the current* (Exercise 2.23 made the same point), which is what justifies adding currents to get `R + T = 1`.

#### Evanescent Waves Carry No Current

Where `E < V` the solutions are `e^{−κx}` and `e^{κx}` with `κ = √(2(V − E))`, called **evanescent** waves: they fade instead of propagating. A single real exponential has `ψ*ψ′ = −κ e^{−2κx}`, a real number, so its current is zero.

That seems to forbid tunnelling: if the wave under a barrier carries no current, how can any current reach the far side? A single exponential carries none, but a *mixture* of the growing and the decaying ones can. For `ψ = a e^{κx} + b e^{−κx}`, multiplying out `ψ*ψ′` gives the real terms `κ|a|²e^{2κx}` and `−κ|b|²e^{−2κx}` and the cross terms `κ(a b* − a* b)`. The imaginary part of the cross terms survives:

    j = (2ħκ/m) Im(a b*).

The current is constant, and nonzero when `a` and `b` differ in phase. Under a barrier the wave function is such a mixture: mostly the decaying exponential, with a small admixture of the growing one needed to match the transmitted wave at the far edge, and that admixture carries the current.

**Example 6.5** (Evanescent waves and the current under a barrier). The program evaluates `probability_current(..., spectral=False)`, which uses central differences on a fine grid, for a pure decaying exponential and for the mixture `0.3 e^{x} + e^{0.5i} e^{−x}` (`κ = 1`):

```text
--- Example 6.5: Evanescent waves and the current under a barrier
psi = e^(-x):                 max |j| < 1e-14: True
psi = 0.3 e^(x) + e^(0.5i) e^(-x): j from -0.28765532 to -0.28765532
  2 kappa Im(a b*) = -0.28765532
```

The mixture carries `2κ Im(a b*) = −2(0.3) sin 0.5 = −0.2877` at every point, although `|ψ|²` varies across the interval. The sign is negative, so probability flows to the left; reversing the relative phase reverses the flow. The phase between the two exponentials, invisible in the density, carries the particle through.

The optical analogy, met in [§4.2.1](04-square-wells.md#421-inside-outside-and-the-matching-conditions), is **frustrated total internal reflection**. Light in glass striking the surface beyond the critical angle is totally reflected, and the evanescent field that leaks into the air carries no energy. Bring a second prism within a fraction of a wavelength, and light appears in it, transmitted across a gap it could not cross as a ray. The field in the gap is a mixture of growing and decaying exponentials, like `ψ` under a barrier. [§6.3.1](#631-tunnelling-below-the-top) computes the quantum version.

#### Exercises

**Exercise 6.3.** Show that the standing wave `ψ = cos(kx)` carries zero current. What does this say about the reflection coefficient of a perfect mirror?

<details><summary>Answer</summary>

`cos(kx)` is real, so `ψ*ψ′` is real and `j = 0`. Writing `cos kx = (e^{ikx} + e^{−ikx})/2` shows equal incident and reflected waves, `|r| = 1`, so `R = 1` and the net current vanishes. The program confirms `max |j| < 10⁻¹³` on a grid. Bound states ([Chapters 4](04-square-wells.md) and [5](05-harmonic-oscillator.md)) can be chosen real and carry no current.

</details>

**Exercise 6.4.** Show that for a stationary state of a *complex* potential `V = V_r − iΓ/2`, the current is not constant: `dj/dx = −(Γ/ħ)|ψ|²`. Interpret this.

<details><summary>Answer</summary>

Repeating the calculation above with `ψ″ = (2m/ħ²)(V − E)ψ` gives `ψ*ψ″ = (2m/ħ²)(V_r − E − iΓ/2)|ψ|²`, whose imaginary part is `−(m/ħ²)Γ|ψ|²`, so `dj/dx = (ħ/m)Im(ψ*ψ″) = −(Γ/ħ)|ψ|²`. Probability disappears at a rate proportional to the local density. Such "optical potentials" model absorption, for example a neutron captured by a nucleus; then `R + T < 1`, and the deficit is the absorption probability. With a real potential, `R + T = 1` exactly.

</details>

## 6.2 The Potential Step

The simplest scattering potential is a single step, `V = V₀θ(x)`: zero for `x < 0` and `V₀` for `x > 0`, with the unit step function `θ`. It idealizes a sudden change of environment, such as an electron crossing into a metal whose conduction band sits higher. Classically a particle with `E > V₀` slows down and goes on, and one with `E < V₀` turns around. Quantum mechanically the step already shows both characteristic effects of this chapter: reflection where classical mechanics has none, and penetration where it forbids it.

### 6.2.1 Above the Step: Partial Reflection

For `E > V₀` the wave propagates on both sides, with wave number `k₁ = √(2mE)/ħ` on the left and the smaller `k₂ = √(2m(E − V₀))/ħ` on the right.

#### Matching ψ and ψ′

The trial solution has an incident and a reflected wave on the left and only a transmitted wave on the right:

    ψ(x) = e^{ik₁x} + r e^{−ik₁x}   (x < 0),        ψ(x) = t e^{ik₂x}   (x > 0).

The amplitudes are fixed by the **matching conditions** of [§4.2.1](04-square-wells.md#421-inside-outside-and-the-matching-conditions): `ψ` and `ψ′` are continuous at a finite jump of the potential. To recall why, integrate `ψ″ = (2m/ħ²)(V − E)ψ` across `[−ε, ε]`. The right side is bounded, so its integral vanishes as `ε → 0`, and the slope has no jump; a finite slope means `ψ` has no jump either. A step in `V` makes only the curvature `ψ″` jump, like a road that is straight on one side of a point and curved on the other, with no kink at the joint.

At `x = 0` the two conditions read

    1 + r = t,                 (continuity of ψ)
    ik₁(1 − r) = ik₂ t.        (continuity of ψ′)

Substitute the first into the second: `k₁(1 − r) = k₂(1 + r)`, so `r(k₁ + k₂) = k₁ − k₂`. Then `t = 1 + r`. The results are

    r = (k₁ − k₂)/(k₁ + k₂),       t = 2k₁/(k₁ + k₂).

Both are real and positive for a step up. The course function `step_amplitudes(energy, v0)` returns them as complex numbers, with `k₂` imaginary below the step.

**Example 6.6** (Step amplitudes at E = 2V₀). Take `V₀ = 1` and `E = 2`. Then `k₁ = 2` and `k₂ = √2`, so `r = (2 − √2)/(2 + √2)`. Multiplying numerator and denominator by `2 − √2` gives `r = (6 − 4√2)/2 = 3 − 2√2`, and `t = 1 + r = 4 − 2√2`. The program compares the module with these forms and checks both matching conditions:

```text
--- Example 6.6: Step amplitudes at E = 2V0
k1 = 2, k2 = sqrt(2):  r = 0.171573  (3 - 2 sqrt 2 = 0.171573)
                      t = 1.171573  (4 - 2 sqrt 2 = 1.171573)
1 + r = 1.171573 = t;  k1(1 - r) = 1.656854 = k2 t = 1.656854
```

The transmitted amplitude is **larger than 1**. The wave slows down at the step, and to carry nearly the same current at a lower speed it needs a larger amplitude, as cars bunch up where a speed limit drops. The reflected amplitude 0.17 is real and positive: the reflected wave leaves `x = 0` in phase with the incident one.

#### R, T and the Flux Factor

[§6.1.2](#612-the-continuity-equation-and-r--t--1) showed that the probabilities are `R = |r|²` and `T = (k₂/k₁)|t|²`. For the step,

    R = (k₁ − k₂)²/(k₁ + k₂)²,     T = (k₂/k₁)·4k₁²/(k₁ + k₂)² = 4k₁k₂/(k₁ + k₂)².

Since `(k₁ − k₂)² + 4k₁k₂ = (k₁ + k₂)²`, `R + T = 1` identically. The course function `step_coefficients(energy, v0)` returns `(R, T)` with the flux factor, and `T = 0` below the step.

**Where intuition fails.** It is tempting to read `|t|²` as "the transmission probability". For a step up `t > 1`, and `|t|²` exceeds 1. A "probability" greater than one is the alarm bell that a factor has been dropped: `|t|²` compares densities, a probability must compare currents, and the transmitted particles move more slowly.

**Example 6.7** (The flux factor). The table compares the three quantities at several energies above a step of height 1. The program checks `T` against the closed form `4k₁k₂/(k₁ + k₂)²` and `R + T = 1` at every energy:

```text
--- Example 6.7: The flux factor
  E/V0    R          T = (k2/k1)|t|^2   |t|^2      R + T
   1.05   0.411833   0.588167           2.695318   1.0000000000
   1.25   0.145898   0.854102           1.909830   1.0000000000
   2.00   0.029437   0.970563           1.372583   1.0000000000
   5.00   0.003106   0.996894           1.114562   1.0000000000
  10.00   0.000693   0.999307           1.053362   1.0000000000
```

At `E = 2V₀`, `|t|² = 1.37` while `T = 0.97`. At `E = 1.05V₀` the transmitted density is 2.7 times the incident one, yet 41% of the particles are reflected. The notebook plots the three curves; `|t|²` comes down from 4 at the threshold and stays above 1. In summary:

| | Classical particle | Quantum wave |
|---|---|---|
| `E > V₀` | passes, slows from `v₁` to `v₂` | partly reflects, `R = ((k₁ − k₂)/(k₁ + k₂))²` |
| `E` just above `V₀` | passes, very slowly | reflects almost completely (`R → 1`) |
| `E ≫ V₀` | passes | `R ≈ (V₀/4E)² → 0` |
| `E < V₀` | turns around at `x = 0` | `R = 1`, but penetrates a depth `1/κ` |

#### Quantum Reflection and the Classical Limit

Why does a wave reflect from a step it has the energy to climb? A wave responds to any abrupt change in its medium, whatever the direction of the change. Light reflects from a pane of glass even though it can enter the glass, with the Fresnel reflectivity `R = ((n₁ − n₂)/(n₁ + n₂))²` at normal incidence. Since the wave number is proportional to the refractive index, `k ∝ n`, this is *the same formula* as the quantum step: the step is a change of "refractive index" for the matter wave.

`R` is symmetric in `k₁` and `k₂`, so a wave reflects equally from either side of a step, and it vanishes when the step is small compared with the energy. For `E ≫ V₀`, `k₂ = k₁√(1 − V₀/E) ≈ k₁(1 − V₀/2E)`, so `k₁ − k₂ ≈ k₁V₀/2E` and `k₁ + k₂ ≈ 2k₁`, giving

    R ≈ (V₀/4E)².

The classical limit is recovered because at high energy the wave barely notices the step.

**Example 6.8** (Quantum reflection: high energy and the other side). The program evaluates `R` at `E = 10V₀` and `100V₀` against the asymptotic formula. It then sends in a wave from the high side, a drop by 1 with energy 1 above the upper level (`step_coefficients(1, -1)`), which has the same pair of wave numbers as Example 6.6. Last, the Fresnel value for glass:

```text
--- Example 6.8: Quantum reflection: high energy and the other side
R(10 V0) = 6.9348e-04   (V0/4E)^2 = 6.2500e-04
R(100 V0) = 6.3131e-06   (V0/4E)^2 = 6.2500e-06
same wave numbers, incident from the high side: R = 0.029437, T = 0.970563
light at normal incidence on glass, n = 1.5: R = ((n - 1)/(n + 1))^2 = 0.0400
```

The asymptote is good to 11% at `E = 10V₀` and to 1% at `100V₀`. From the high side the wave reflects exactly as much as from the low side, `R = 0.029437`, against every classical picture: a ball rolling *down* a cliff edge does not bounce back. For scale, a step with `k₂/k₁ = 1/1.5`, i.e. `E = 1.8V₀`, reflects 4% of the matter wave, as a window reflects 4% of the light.

#### Exercises

**Exercise 6.5.** A particle with energy `E` meets a step *down* to `V₀ = −3E`. Find `R`. What does classical mechanics predict?

<details><summary>Answer</summary>

`k₂ = √(2m(E + 3E))/ħ = 2k₁`, so `R = ((1 − 2)/(1 + 2))² = 1/9 = 0.111111` and `T = 0.888889`. Classically `R = 0`: a particle gains speed going down a step and never turns back. The module gives the same with `qm.step_coefficients(E, -3 * E)`.

</details>

**Exercise 6.6.** Show that just above the step `1 − R ≈ 4√((E − V₀)/E)`, and evaluate `R` at `E = 1.01V₀` and `1.001V₀`.

<details><summary>Answer</summary>

For `k₂ ≪ k₁`, `T = 4k₁k₂/(k₁ + k₂)² ≈ 4k₂/k₁ = 4√((E − V₀)/E)`. The exact values are `R = 0.6708` at `1.01V₀` and `R = 0.8812` at `1.001V₀`. The approximation gives `1 − R ≈ 0.398` and `0.126` against the exact `0.329` and `0.119`, improving as `E → V₀`. The transmission rises like a square root, steeply, from zero at the threshold.

</details>

### 6.2.2 Below the Step: Total Reflection and Penetration

For `E < V₀` a classical particle cannot enter `x > 0` at all. The wave can, a little, and it always comes back.

#### Total Reflection with a Phase

Below the step the wave number on the right is imaginary, `k₂ = iκ` with `κ = √(2m(V₀ − E))/ħ`. We keep the decaying solution `t e^{−κx}`; the growing `e^{κx}` would blow up. Nothing else in the matching changes, so

    r = (k − iκ)/(k + iκ),       t = 2k/(k + iκ),

with `k = k₁`. The numerator and denominator of `r` are complex conjugates, so they have the same modulus: **`|r| = 1` exactly**. Every particle is reflected, `R = 1`, and `T = 0` because the evanescent wave carries no current ([§6.1.2](#612-the-continuity-equation-and-r--t--1)). Write `k + iκ = ρe^{iα}` with `tan α = κ/k`. Then `r = e^{−iα}/e^{iα} = e^{−2iα}`, a pure phase:

    r = e^{−2i arctan(κ/k)}.

The reflected wave is delayed in phase. The delay grows from 0 at the threshold (`κ = 0`) to `π` far below it (`κ ≫ k`), where `r → −1`.

**Example 6.9** (Below the step: total reflection with a phase). At three energies below a step of height 1 the program checks `|r| = 1`, `T = 0`, and the phase against `−2 arctan(κ/k)`:

```text
--- Example 6.9: Below the step: total reflection with a phase
  E/V0   kappa/k    r                     |r|        phase/pi   -2 arctan(kappa/k)/pi
   0.1   3.000000   -0.800000-0.600000i   1.0000000000   -0.795167   -0.795167
   0.5   1.000000   +0.000000-1.000000i   1.0000000000   -0.500000   -0.500000
   0.9   0.333333   +0.800000-0.600000i   1.0000000000   -0.204833   -0.204833
```

At `E = V₀/2`, `κ = k` and `r = (1 − i)/(1 + i) = −i`, a quarter-period delay. At `E = 0.1V₀`, `r = (1 − 3i)/(1 + 3i) = −0.8 − 0.6i`, close to the `−1` of a hard wall. For light at total internal reflection the same phase shift appears as a sideways displacement of the beam (the Goos–Hänchen shift).

#### Penetration into the Forbidden Region

The density inside the step is `|t|² e^{−2κx}`. Over the **penetration depth** `1/κ` the amplitude falls by a factor `e` and the density by `e²`; [§4.2.1](04-square-wells.md#421-inside-outside-and-the-matching-conditions) met the same tails outside a finite well. The particle has a nonzero density where its kinetic energy `E − V` would be negative, yet no measurement finds a negative kinetic energy. To catch the particle within a depth `1/κ`, a measurement must localize it to that width and so, by the uncertainty principle of [§3.3.2](03-uncertainty.md#332-robertsons-inequality), give it momentum of order `ħκ`, a kinetic energy of order `ħ²κ²/2m = V₀ − E`: exactly enough to make up the deficit.

**Example 6.10** (How far the wave gets in). An electron with 1 eV meets a step of 2 eV. Then `V₀ − E = E`, so `κ = k`, and the module (in SI, with `mass=M_E, hbar=HBAR`) gives `t = 2k/(k + ik) = 1 − i`:

```text
--- Example 6.10: How far the wave gets in
electron at 1 eV, step of 2 eV: kappa = 5.1232 /nm, depth 1/kappa = 0.1952 nm
  t = 1.000000-1.000000i,  |psi(0)|^2 = |t|^2 = 2.000000  (incident density 1)
  |psi(1/kappa)|^2 = 0.270671, |psi(1 nm)|^2 = 7.097e-05
  current inside: max |j| / (hbar k/m) < 1e-14: True
```

The density at the face of the step is **twice** the incident density, because incident and reflected waves add there (`|1 + r|² = 2`). It falls to 0.27 at one penetration depth, 0.195 nm, and to `7×10⁻⁵` at 1 nm, and the current inside is zero. A barrier a few ångströms wide should therefore let a sizeable fraction of this electron's wave through.

#### The Hard Wall as a Limit

[§4.1.1](04-square-wells.md#411-standing-waves-between-hard-walls) imposed `ψ = 0` at an infinite wall. The step shows where that comes from: as `V₀ → ∞`, `r → −1`, so `ψ(0) = 1 + r → 0` and the penetration depth shrinks to nothing. For a finite `V₀`,

    |ψ(0)| = |t| = 2k/√(k² + κ²) ≈ 2k/κ.

**Example 6.11** (The hard wall as a limit). At `E = 1` the program raises the step from 10 to 10⁴:

```text
--- Example 6.11: The hard wall as a limit
  V0        kappa       r                     |psi(0)| = |1 + r|   2k/sqrt(k^2 + kappa^2)
       10      4.2426   -0.800000-0.600000i   0.632456             0.632456
      100     14.0712   -0.980000-0.198997i   0.200000             0.200000
    10000    141.4143   -0.999800-0.019999i   0.020000             0.020000
```

Each factor of 100 in `V₀` cuts `ψ(0)` by 10, as `2k/κ ∝ V₀^{−1/2}` predicts, so the limit is reached slowly: a wall 10⁴ times higher than the energy still leaves 2% of the amplitude at its face. This leakage is why the finite-well energies of [§4.2.3](04-square-wells.md#423-root-finding-and-the-spectrum) lie below the infinite-well ones: the wave reaches about `1/κ` into each wall and sees a wider well.

#### Exercises

**Exercise 6.7.** Repeat Example 6.10 for a proton (1 eV against a 2 eV step). By what factor is its penetration depth smaller than the electron's?

<details><summary>Answer</summary>

`1/κ = ħ/√(2m_p × 1 eV) = 4.555 pm`, smaller than the electron's 0.1952 nm by `√(m_p/m_e) = 42.85`. This is why tunnelling is mostly an electron phenomenon in chemistry and solids.

</details>

**Exercise 6.8.** From `r = e^{−2i arctan(κ/k)}`, find the phase of `r` at `E → V₀` and at `E → 0`. Which limit corresponds to a hard wall?

<details><summary>Answer</summary>

As `E → V₀`, `κ → 0`, the phase tends to 0 and `r → +1`: `ψ′(0) = ik(1 − r) → 0`, a node of the slope, the wave reflecting like a string with a free end. As `E → 0`, `κ/k → ∞`, the phase tends to `−π` and `r → −1`: `ψ(0) → 0`, a node, the hard-wall condition. The phases at `E/V₀ = 0.1, 0.5, 0.9` in Example 6.9 lie between these limits.

</details>

## 6.3 The Rectangular Barrier

Two steps back to back, up at `x = 0` and down at `x = a`, make a rectangular barrier: `V = V₀` on `[0, a]`, zero elsewhere. It models an insulating layer between two conductors or the vacuum gap under a microscope tip. Below the top the particle tunnels; above it, the two edges act like the two surfaces of a thin film.

### 6.3.1 Tunnelling Below the Top

For `0 < E < V₀` a classical particle is reflected at `x = 0` with certainty. The wave reaches the far edge with a small amplitude and continues from there as a travelling wave.

#### Four Matching Conditions

The trial solution now has three regions:

    x < 0:      e^{ikx} + r e^{−ikx},
    0 < x < a:  C e^{κx} + D e^{−κx},
    x > a:      t e^{ikx},

with `k = √(2mE)/ħ` outside and `κ = √(2m(V₀ − E))/ħ` inside. Four unknowns, `r`, `C`, `D`, `t`, meet four conditions: `ψ` and `ψ′` continuous at each edge. Inside, both exponentials are kept: the region is finite, so neither blows up, and [§6.1.2](#612-the-continuity-equation-and-r--t--1) showed that a mixture is needed to carry current.

The algebra is cleanest if one works from the right, where only `t` is unknown. At `x = a`,

    C e^{κa} + D e^{−κa} = t e^{ika},       κ(C e^{κa} − D e^{−κa}) = ik t e^{ika}.

Adding and subtracting give `C = ½ t e^{ika}(1 + ik/κ) e^{−κa}` and `D = ½ t e^{ika}(1 − ik/κ) e^{κa}`. At `x = 0`,

    1 + r = C + D,       ik(1 − r) = κ(C − D).

Divide the second by `ik` and add it to the first to eliminate `r`: `2 = C(1 − iκ/k) + D(1 + iκ/k)`. Insert `C` and `D`. The products of brackets are `(1 + ik/κ)(1 − iκ/k) = 2 + i(k/κ − κ/k)` and its complex conjugate, so

    2 = ½ t e^{ika} [ 4 cosh κa + 2i (κ² − k²)/(kκ) · sinh κa ],

which gives

    t e^{ika} = 1 / [ cosh κa + i (κ² − k²)/(2kκ) · sinh κa ].

The wave number is the same on both sides, so there is no flux factor, `T = |t|²`. Using `cosh² = 1 + sinh²`,

    1/T = 1 + sinh²κa · [1 + ((κ² − k²)/(2kκ))²] = 1 + (k² + κ²)² sinh²κa / (4k²κ²).

In terms of energies, `k² + κ² = 2mV₀/ħ²` and `k²κ² = 4m²E(V₀ − E)/ħ⁴`, so the factor is `V₀²/(4E(V₀ − E))` and

    T = [ 1 + V₀² sinh²(κa) / (4E(V₀ − E)) ]⁻¹,     E < V₀.

This is what the course function `barrier_transmission(energy, v0, width)` evaluates below the top.

**Example 6.12** (Solving the four matching conditions). A closed form is easy to get wrong by a factor of 2 or a sign. The program checks it independently: it writes the four conditions as a 4×4 complex linear system for `(r, C, D, t)` with the plane-wave values at the two edges and solves it numerically with `np.linalg.solve`, then compares `|t|²` with `barrier_transmission` for `V₀ = 1`, `a = 1`:

```text
--- Example 6.12: Solving the four matching conditions
  V0 = 1, a = 1:   E     |r|^2 + |t|^2    T (4x4 solve)    T (closed form)
                  0.2   1.0000000000   0.19407250       0.19407250
                  0.5   1.0000000000   0.41997434       0.41997434
                  0.9   1.0000000000   0.62751221       0.62751221
```

The two agree, and `|r|² + |t|² = 1` without having been imposed. A barrier about a fifth of the wavelength `2π/k = 4.7` wide lets 63% of the particles through at `E = 0.9`, although none has the energy to cross it, and at `E = 0.2` one in five still gets through.

#### Tunnelling and Frustrated Total Internal Reflection

The word **tunnelling** describes the result, not a mechanism: the particle appears beyond a hill as if it had gone through a tunnel, but it is never observed "halfway through" with negative kinetic energy ([§6.2.2](#622-below-the-step-total-reflection-and-penetration)). What happens is the two-prism effect of [§6.1.2](#612-the-continuity-equation-and-r--t--1). The evanescent wave has not died out at the far edge, where it turns back into a travelling wave, and the current is carried by the phase between the growing and decaying exponentials. Close two prisms to a fraction of a wavelength and light crosses; thin a barrier to a fraction of `1/κ` and electrons cross.

At `E = V₀/2`, `κ = k` and the formula collapses to `T = 1/cosh²(κa)`.

**Example 6.13** (An electron at a thin barrier). An electron at 1 eV meets a 2 eV barrier. The program calls `transfer_matrix_scattering` ([§6.4.1](#641-transfer-matrices-for-any-staircase)) in SI units and compares it with `1/cosh²(κa)`:

```text
--- Example 6.13: An electron at a thin barrier (SI)
E = 1 eV, V0 = 2 eV: kappa = 5.1232 /nm
  a (nm)   T (transfer matrix)   1/cosh^2(kappa a)
   0.25    2.660724e-01          2.660724e-01
   0.50    2.354712e-02          2.354712e-02
   1.00    1.419393e-04          1.419393e-04
```

A quarter-nanometre barrier, about one atom, passes 27% of the electrons, half a nanometre 2.4%, a full nanometre 0.014%. Doubling the width from 0.5 to 1 nm divides `T` not by 2 but by 166. That exponential sensitivity is the story of tunnelling technology: a tunnel junction in a superconducting circuit is an oxide layer one or two nanometres thick, whose resistance is set by its thickness to the ångström.

#### The Thick-Barrier Limit

When `κa ≫ 1`, `sinh κa ≈ e^{κa}/2`, the 1 in `1/T` is negligible, and

    T ≈ (16E(V₀ − E)/V₀²) e^{−2κa}.

A prefactor of order 1, which depends on the energy but not the width, multiplies `e^{−2κa}`, the square of the amplitude attenuation across the barrier. On a logarithmic plot `T` against `a` is a straight line of slope `−2κ`.

**Example 6.14** (The thick-barrier limit). For `V₀ = 1` and `E = 0.2`, the prefactor is `16 × 0.2 × 0.8 = 2.56` and `κ = √1.6 = 1.2649`. The program compares the exact `T` with the asymptotic form at increasing widths and measures the logarithmic slope by a centred difference at `a = 4`:

```text
--- Example 6.14: The thick-barrier limit
  V0 = 1, E = 0.2:  a     exact T        16E(V0-E)/V0^2 e^(-2 kappa a)   ratio
                  0.5   5.838028e-01   7.225969e-01                    0.807923
                  1.0   1.940725e-01   2.039634e-01                    0.951507
                  2.0   1.619220e-02   1.625041e-02                    0.996418
                  4.0   1.031523e-04   1.031546e-04                    0.999977
d ln T/da at a = 4: -2.529765   -2 kappa = -2.529822
```

By `κa ≈ 2.5` (`a = 2`) the asymptotic form is good to 0.4%, by `a = 4` to `2×10⁻⁵`. For thin barriers it overestimates `T`, by 24% at `a = 0.5`, and for `a → 0` it would give 2.56, an impossible probability: the prefactor is only a coefficient in front of a small exponential.

#### The Scanning Tunnelling Microscope

Binnig, Rohrer, Gerber and Weibel (1982) turned the exponential into an instrument. A metal tip is held a few ångströms above a conducting surface at a small voltage. Electrons at the top of the occupied states face a vacuum barrier of height `φ`, the **work function** needed to pull an electron out of the metal, typically 4–5 eV. The tunnelling current across a gap `d` is `∝ e^{−2κd}` with `κ = √(2mφ)/ħ`. To evaluate `κ`, note that `ħ²/(2m_e)` equals the Rydberg energy times the Bohr radius squared, `Ry · a₀² = 13.606 eV × (0.52918 Å)² = 3.81 eV Å²`, so `κ = √(φ/(Ry · a₀²))` in inverse ångströms when `φ` is in eV.

**Example 6.15** (The tunnelling microscope). For a work function of 4.5 eV the program computes `κ` from `√(2m_eφ)/ħ` with CODATA constants, checks it against the Rydberg form, and evaluates the factor by which the current changes for each ångström of gap:

```text
--- Example 6.15: The tunnelling microscope
work function 4.5 eV: kappa = 10.8679 /nm = 1.0868 /angstrom
current ratio per angstrom of gap: e^(2 kappa * 1 A) = 8.790
over 5 angstrom: 5.246e+04
```

The current changes by a factor of almost 9 per ångström, so a feedback loop that holds it constant holds the gap to a hundredth of an ångström, and scanning the tip traces individual atoms. The image is sharp because the tip atom that sticks out furthest dominates: a neighbour set back by one ångström carries nine times less current. Binnig and Rohrer shared the 1986 Nobel Prize in Physics for the invention.

#### Exercises

**Exercise 6.9.** Derive the `E → V₀` limit of the barrier transmission from either side, and evaluate it for `V₀ = 1`, `a = 1` (`ħ = m = 1`).

<details><summary>Answer</summary>

As `E → V₀` from below, `κ → 0` and `sinh κa ≈ κa`, so `sinh²(κa)/(V₀ − E) → κ²a²/(V₀ − E) = 2ma²/ħ²`. From above, `sin²(qa)/(E − V₀) → q²a²/(E − V₀) = 2ma²/ħ²` ([§6.3.2](#632-above-the-top-transmission-resonances)). Both give `T → 1/(1 + mV₀a²/(2ħ²))`, which is `2/3 = 0.666667` here. `barrier_transmission` uses this value at `E = V₀`, where its branches would divide by zero; `transfer_matrix_scattering` at `E = V₀ ± 10⁻⁷` gives 0.66666670 and 0.66666663, within `4×10⁻⁸` of the limit.

</details>

**Exercise 6.10.** Repeat the 0.5 nm case of Example 6.13 for a proton (1 eV, 2 eV barrier). Estimate the result before computing it.

<details><summary>Answer</summary>

`κ` grows by `√(m_p/m_e) = 42.85`, so `κa = 109.8` instead of 2.56. Then `T = 1/cosh²(κa) ≈ 4e^{−2κa} = 1.83×10⁻⁹⁵`. `transfer_matrix_scattering(..., mass=M_P)` confirms it.

</details>

**Exercise 6.11.** In the STM estimate, by what factor does the current grow when the tip approaches by 0.5 Å?

<details><summary>Answer</summary>

`e^{2κ × 0.5 Å} = e^{1.0868} = 2.965`, the square root of the factor 8.790 per ångström.

</details>

### 6.3.2 Above the Top: Transmission Resonances

For `E > V₀` a classical particle always passes. The wave is reflected at both edges, and the two reflections interfere.

#### The sin² Formula

Above the top the wave number inside is real, `q = √(2m(E − V₀))/ħ`. Nothing in the derivation of [§6.3.1](#631-tunnelling-below-the-top) needs redoing. Replace `κ` by `iq`: then `sinh(κa) = sinh(iqa) = i sin(qa)`, so `sinh²(κa) = −sin²(qa)`, while `V₀ − E = −(E − V₀)`. The two sign changes cancel, and

    T = [ 1 + V₀² sin²(qa) / (4E(E − V₀)) ]⁻¹,     E > V₀.

`barrier_transmission` uses this branch above the top. The reflection drops to zero whenever `sin(qa) = 0`.

**Example 6.16** (Above the top). For `V₀ = 1`, `a = 1` the program compares the `sin²` formula with the 4×4 linear solve of Example 6.12 (with `q` real now):

```text
--- Example 6.16: Above the top
  V0 = 1, a = 1:   E      T (closed form)   T (4x4 solve)   classical
                  1.5    0.80904547        0.80904547      1
                  2.0    0.89129722        0.89129722      1
                  5.0    0.99881505        0.99881505      1
```

At 1.5 times the barrier height 19% of the particles are still reflected. The reflection fades as `E` grows, as for the step, but not monotonically.

#### Resonances and the Fabry–Pérot Etalon

`T = 1` exactly when `qa = nπ`, `n = 1, 2, …`, that is, at

    E_n = V₀ + n²π²ħ²/(2ma²).

These are the **transmission resonances**: the barrier holds a whole number of half-wavelengths, `a = nλ_inside/2`. Why does that cancel the reflection? The front edge, a step up, reflects with amplitude `(k − q)/(k + q)`; the back edge, a step down seen from inside, with the opposite sign. The back reflection travels an extra `2a`, a phase `2qa = 2πn`, so the two reflections have equal size, opposite sign and equal phase, and cancel. This is the principle of the **Fabry–Pérot etalon**, two parallel partial mirrors that transmit only the wavelengths for which a whole number of half-wavelengths fits between them.

The energies `E_n − V₀ = n²π²ħ²/(2ma²)` are also exactly the levels of an infinite well of width `a` ([§4.1.1](04-square-wells.md#411-standing-waves-between-hard-walls)): full transmission occurs at the standing-wave energies of the "box" above the barrier top, as a guitar string resonates at its harmonics.

**Example 6.17** (Transmission resonances of a barrier with a = 2). The program evaluates `T` with `transfer_matrix_scattering` at the predicted `E_n`, checks that the inside wavelength is `2a/n`, and finds the first minimum of `T` by a scan and Brent's method:

```text
--- Example 6.17: Transmission resonances of a barrier with a = 2
  n   E_n = V0 + n^2 pi^2/(2a^2)   T (transfer matrix)   inside wavelength 2 pi/q
  1    2.233701                   1.0000000000          4.000000
  2    5.934802                   1.0000000000          2.000000
  3   12.103305                   1.0000000000          1.333333
  minimum between n = 1 and 2: E = 3.352924, T = 0.973270
  at q a = 3 pi/2 (sin^2 = 1): E = 3.775826, T = 0.976703
```

`T` is 1 to ten digits at each resonance, where the wavelengths are 2, 1 and 2/3 times the width. Between the first two `T` dips only to 0.973, and the dip lies below the midpoint `qa = 3π/2` because the prefactor `V₀²/(4E(E − V₀))` falls with energy. In the notebook's plot the barrier with `a = 2` tunnels less than `a = 1` below the top and oscillates faster above it, as `n²/a²` says.

In three dimensions the same physics produces the **Ramsauer–Townsend effect**: electrons of a fraction of an electronvolt pass through argon or xenon gas almost without scattering, because the wave crossing each atom's attractive well picks up just the phase for the scattered waves to cancel (Exercise 6.13 is a one-dimensional version).

#### Exercises

**Exercise 6.12.** Evaluate `T` at `E = V₀` for `V₀ = 1` and `a = 2`. Compare with `a = 1` (Exercise 6.9). Why does it fall?

<details><summary>Answer</summary>

`T = 1/(1 + V₀a²/2) = 1/(1 + 2) = 1/3 = 0.333333`. At `E = V₀` the solution inside is linear in `x`, neither oscillating nor decaying, and the reflection grows with the width as `a²`.

</details>

**Exercise 6.13.** Replace the barrier by a well, `V = −1` on `[0, 2]`. At which positive energies is `T = 1`? Use `barrier_transmission` with a negative `v0` to check.

<details><summary>Answer</summary>

Inside the well `q = √(2(E + 1))`, and `qa = nπ` gives `E_n = n²π²/8 − 1`. The first is `E_1 = 0.233701`, the second `E_2 = 3.934802`, and `barrier_transmission(E, -1, 2)` returns 1 to ten digits at both. The `sin²` formula holds for a well unchanged, since only `V₀²` and `E − V₀ = E + 1` enter. Between resonances the well reflects, for example `T = 0.935469` at `E = 0.1`.

</details>

## 6.4 Transfer Matrices, WKB and Resonant Tunnelling

Real potentials are rarely a single rectangle: a semiconductor heterostructure is a stack of layers, a nuclear barrier is a Coulomb tail. Transfer matrices solve any piecewise-constant potential exactly and approximate a smooth one by a staircase. The WKB formula estimates smooth barriers quickly. Two barriers in series then show the most striking interference effect of the chapter: perfect transmission through a structure whose parts each transmit almost nothing.

### 6.4.1 Transfer Matrices for Any Staircase

In every region the solution is a combination of two exponentials, and at every edge two matching conditions link the coefficients on the two sides. The transfer-matrix method organizes this bookkeeping at one small step per edge.

#### A 2×2 Map per Edge

Divide the line at `M` edges `x₁ < x₂ < … < x_M` into `M + 1` regions with constant potentials `V₀, V₁, …, V_M`. In region `j` write

    ψ(x) = A_j e^{ik_j x} + B_j e^{−ik_j x},     k_j = √(2m(E − V_j))/ħ,

with `k_j = iκ_j` imaginary where `E < V_j`, so one formula covers propagating and evanescent regions. At the edge `x_j` between region `j − 1` (wave number `k_l`) and region `j` (wave number `k_r`), the conditions "same `ψ`, same `ψ′`" are two linear equations. Given the right-hand coefficients, compute the value and the slope at the edge:

    ψ = A_r e^{ik_r x_j} + B_r e^{−ik_r x_j},       ψ′ = ik_r (A_r e^{ik_r x_j} − B_r e^{−ik_r x_j}).

Then solve the left-hand form for its coefficients. Adding and subtracting `ψ` and `ψ′/(ik_l)` gives

    A_l = ½ (ψ + ψ′/(ik_l)) e^{−ik_l x_j},       B_l = ½ (ψ − ψ′/(ik_l)) e^{ik_l x_j}.

The map from `(A_r, B_r)` to `(A_l, B_l)` is linear, a 2×2 **transfer matrix**. Start with a purely outgoing wave on the far right, `(A_M, B_M) = (1, 0)`, and walk the edges from right to left. On the far left `(A₀, B₀)` are the incident and reflected amplitudes, and dividing by `A₀` normalizes the incident wave to 1:

    t = 1/A₀,     r = B₀/A₀,     T = (k_M/k₀)/|A₀|²,     R = |B₀/A₀|².

The heart of `transfer_matrix_scattering(energy, edges, potentials)` is this loop:

```python
a, b = 1.0 + 0j, 0.0j                     # outgoing wave only on the right
for j in range(len(edges) - 1, -1, -1):   # walk the matching leftwards
    kl, kr = k[j], k[j + 1]
    d = edges[j] - edges[j - 1] if j > 0 else 0.0   # left layer's width
    psi, dpsi = a + b, 1j * kr * (a - b)            # ψ, ψ′ at the edge
    a = 0.5 * (psi + dpsi / (1j * kl)) * np.exp(-1j * kl * d)   # invert the 2×2
    b = 0.5 * (psi - dpsi / (1j * kl)) * np.exp(1j * kl * d)    # matching matrix
```

Each region's waves are referred to its own left edge, so only layer widths `d` enter the exponentials (Exercise 6.15 shows why). The work is `O(M)` for `M` edges. Starting on the transmitted side, where only one wave is present, makes this an initial-value problem, and it is the stable direction: under a barrier the wave grows toward the incident side, so walking leftwards follows the dominant exponential instead of picking out a small decaying one, the inverted-pendulum problem of shooting (computational-physics book, §11.3). The module requires `E ≠ V_j` in every region: at `k_j = 0` the two exponentials coincide and the division by `ik_l` fails (Exercise 6.9 approaches that point).

**Example 6.18** (Transfer matrix against the closed form). For the barrier `V₀ = 1`, `a = 1` the transfer matrix has two edges, `[0, 1]`, and three regions, `[0, 1, 0]`. Below and above the top it should reproduce `barrier_transmission`:

```text
--- Example 6.18: Transfer matrix against the closed form
  barrier V0 = 1, a = 1:   E      closed form    transfer matrix   |R + T - 1| < 1e-12
                          0.20    0.19407250     0.19407250        True
                          0.50    0.41997434     0.41997434        True
                          0.90    0.62751221     0.62751221        True
                          1.50    0.80904547     0.80904547        True
                          2.00    0.89129722     0.89129722        True
                          5.00    0.99881505     0.99881505        True
```

The two agree to `10⁻¹²` at all six energies, with the middle `k` imaginary below the top and real above it. The loop knows nothing of `sinh` or `sin`, so their agreement checks both.

#### R + T = 1 as a Test

`transfer_matrix_scattering` computes `R` from `B₀` and `T` from `A₀` separately, and nothing in the loop forces `R + T = 1`. The sum is 1 only if every matching step is right, so it is a free and sensitive test: a sign error in one exponential or a wrong flux factor breaks it at once. It is a law of physics the algorithm does not enforce, like the energy conservation that tests a symplectic integrator.

A second law gives a second test. For a real potential the transmission is the same from either side, even when the potential is lopsided and the outer regions have different heights. This **reciprocity** follows from the constancy of the Wronskian `ψ₁ψ₂′ − ψ₁′ψ₂` of any two solutions at the same energy, applied to the left- and right-incident solutions.

**Example 6.19** (A random staircase). The program draws 12 edges with gaps uniform in `[0.2, 1]` and 11 inner potentials uniform in `[−1, 2]` (seed 1), with `V = 0` on the left and `0.3` on the right, and sends in `E = 0.8` from each side. The reversed stack is the mirror image `x → −x`:

```text
--- Example 6.19: A random staircase
11 layers (seed 1), edges 0.609 ... 7.517, V from -0.598 to 1.365
E = 0.8 from the left:  R = 0.134389, T = 0.865611, |R + T - 1| < 1e-12: True
E = 0.8 from the right: R = 0.134389, T = 0.865611
layers with V > E (forbidden): 2
```

Two layers are classically forbidden, yet 87% get through, and with the flux factor for the different outer heights `R + T = 1` to round-off. From the right `T` is the same to all digits, as reciprocity requires.

#### Smooth Potentials as Staircases

Any potential can be replaced by a staircase: cut the line into `N` cells of width `h` and give each cell the potential at its midpoint, at a cost linear in `N`. Like the midpoint rule for an integral, it should have an error of order `h²`, falling by four each time `N` doubles. A smooth barrier with an exact solution is the test. For `V(x) = V₀ sech²(αx)`, a bump of height `V₀` and width of order `1/α`, Landau and Lifshitz (1977) give, in model units,

    T = sinh²(πk/α) / ( sinh²(πk/α) + cosh²(πs) ),     s = √(2V₀/α² − ¼),

valid when `8V₀ > α²` (otherwise `cosh(πs)` becomes a cosine).

**Example 6.20** (A smooth barrier as a staircase). The program builds staircases of `sech²(x/2)` (`V₀ = 1`, `α = 1/2`) on `[−30, 30]`, where the potential has fallen to `4×10⁻¹³`, with 750 to 6000 steps, at `E = 0.5`:

```text
--- Example 6.20: A smooth barrier as a staircase
V0 sech^2(x/2), E = 0.5: exact T = 7.208327e-03
  steps   staircase T     relative error   error ratio
    750   7.210297e-03    +2.734e-04       -
   1500   7.208819e-03    +6.830e-05       4.002
   3000   7.208450e-03    +1.707e-05       4.001
   6000   7.208357e-03    +4.268e-06       4.000
```

The error ratio is 4.000, second-order convergence, and 6000 steps reproduce the exact `T` to `4×10⁻⁶`. Richardson extrapolation cancels the known `h²` term: `(4T₆₀₀₀ − T₃₀₀₀)/3` is good to `2×10⁻¹⁰`. The same `O(h²)` law governs the finite-difference levels of the computational-physics book, §11.2.

#### Exercises

**Exercise 6.14.** Sample `sech²(x/2)` at the *left* end of each cell instead of the midpoint, with 1500 steps. The error is `+6.830×10⁻⁵`, identical to the midpoint staircase. Why does this not contradict the midpoint rule?

<details><summary>Answer</summary>

The left-end staircase of `V(x)` is the midpoint staircase of the shifted potential `V(x − h/2)` (apart from the outermost cells, where `V ≈ 4×10⁻¹³`). A shift changes only the phases of `r` and `t`, so `T` is the same: the first-order error of the left-end rule is a pure translation and drops out.

</details>

**Exercise 6.15.** The course's first version of `transfer_matrix_scattering` (`first_version_transfer_matrix_scattering` in the program) measured every `x` from the origin. With it, move the barrier `[0, 1]` to `[x₀, x₀ + 1]` and compute `T` at `E = 0.5` for `x₀ = 0, 400, 800`. Explain what you see and how to avoid it.

<details><summary>Answer</summary>

`T = 0.41997434` for `x₀ = 0` and `400`, as translation invariance requires, but `nan` for `x₀ = 800`. In the barrier `k = i`, so the first version computes `e^{±x}`, and `e^{800}` exceeds the largest double, about `e^{709}`. The physics is unchanged; only the representation overflows. Shift the coordinates so the structure sits near `x = 0`, or refer each region's solution to its own left edge, as `qm.py` now does.

</details>

### 6.4.2 The WKB Approximation

For a barrier whose height varies, the natural generalization of `e^{−2κa}` replaces `κa` by an integral. That is the WKB approximation, after Wentzel, Kramers and Brillouin (1926).

#### Where exp(−2∫κ dx) Comes From

In a forbidden region `ψ″ = κ(x)² ψ` with `κ(x) = √(2m(V(x) − E))/ħ`. Try the obvious generalization of `e^{−κx}`, `ψ = exp(−∫κ dx)`. Then `ψ′ = −κψ` and

    ψ″ = (κ² − κ′) ψ.

This differs from the required `κ²ψ` by `κ′ψ`, so the guess is good where `|κ′| ≪ κ²`: `κ` must change by a small fraction of itself over one decay length `1/κ`. That is the WKB condition, a potential that varies slowly on the scale of the wave's own length. The next order adds a slowly varying amplitude, `ψ ≈ κ^{−1/2} exp(±∫κ dx)`; a second course derives it, with the connection formulas at the turning points. Across a barrier the amplitude falls by `exp(−∫κ dx)`, and the transmission by its square:

    T_WKB ≈ exp( −2 ∫ κ(x) dx ),     integrated between the two turning points where V = E.

The course function `wkb_transmission(energy, x, potential)` computes `κ` where `V > E` on a sampled potential and integrates by the trapezoid rule. For a rectangle the result is `e^{−2κa}`, the thick-barrier limit without its prefactor. The rectangle violates the WKB premise at its edges, where `κ` jumps. Inside, `κ` is constant and the exponentials are exact, so the exponent is right; the joining at the edges is wrong, and it costs the prefactor `16E(V₀ − E)/V₀²`, and for a thin barrier more.

**Example 6.21** (WKB against the exact rectangular barrier). At `E = V₀/2`, `κ = k = 1` and the exact transmission is `1/cosh²(κa)`. The program samples the rectangle on a fine grid, checks that `wkb_transmission` returns `exp(−2κa)`, and prints the ratio of exact to WKB:

```text
--- Example 6.21: WKB against the exact rectangular barrier
  E = V0/2:   a     exact T        exp(-2 kappa a)   exact/WKB
             0.5   7.864477e-01   3.678794e-01      2.1378
             1.0   4.199743e-01   1.353353e-01      3.1032
             2.0   7.065082e-02   1.831564e-02      3.8574
             5.0   1.815832e-04   4.539993e-05      3.9996
```

WKB *underestimates* the transmission at every width. For thick barriers the ratio tends to the missing prefactor, `16 × ½ × ½ = 4`; for thin ones it is not even constant. Since `1/cosh²(κa) = 4e^{−2κa}/(1 + e^{−2κa})²`, the ratio is exactly `4/(1 + e^{−2κa})²`, climbing from 1 at `a = 0` to 4. WKB is an *exponent* estimate, not a precise formula.

#### A Smooth Barrier

For a smooth barrier the premise holds better. The `sech²` barrier of Example 6.20 has a closed-form WKB exponent,

    2 ∫ κ dx = 2π(√(2V₀) − k)/α,

with `k = √(2E)` (model units, Exercise 6.16).

**Example 6.22** (WKB on a smooth barrier). The program compares `wkb_transmission` on a grid with this closed form, then computes the ratio of the exact Landau–Lifshitz result to WKB at three energies and three widths, against the estimate `exp(πα/(4√(2V₀)))` derived below:

```text
--- Example 6.22: WKB on a smooth barrier
V0 = 1, alpha = 0.5, E = 0.5: exact 7.208327e-03, WKB 5.488165e-03, exact/WKB 1.3134
  alpha   exact/WKB at E = 0.1, 0.3, 0.5     exp(pi alpha/(4 sqrt(2 V0)))
  0.50    1.3134  1.3223  1.3134             1.3201
  0.25    1.1492  1.1493  1.1492             1.1489
  0.10    1.0571  1.0571  1.0571             1.0571
```

At `α = 0.5` WKB is off by a factor 1.31 although the barrier is smooth: better than the 3–4 of the rectangle, but not small. The factor barely depends on the energy and shrinks toward 1 as the barrier widens: 1.15 at `α = 0.25`, 1.06 at `α = 0.1`. To see why, note that well below the top both `sinh` and `cosh` are large, `sinh²(πk/α) ≈ e^{2πk/α}/4` and `cosh²(πs) ≈ e^{2πs}/4`, so `T ≈ exp(−2π(s − k/α))`. WKB has `√(2V₀)/α` where the exact result has `s = √(2V₀/α² − ¼)`. Expanding the square root, `s ≈ √(2V₀)/α − α/(8√(2V₀))`, so

    T_exact / T_WKB ≈ exp( πα/(4√(2V₀)) ).

The discrepancy comes from the `−¼` in `s`, and it vanishes only when `α ≪ √(2mV₀)/ħ = 1.41`, a barrier wide compared with the decay length at its top.

| Barrier | Edges | exact/WKB | Why |
|---|---|---|---|
| rectangle, thick | abrupt | → `16E(V₀ − E)/V₀²` | prefactor lost at the edges |
| rectangle, thin | abrupt | 1 to 4, depends on `a` | not even the exponent dominates |
| `sech²`, `α = 0.5` | smooth | 1.31 | barrier only ~3 decay lengths wide |
| `sech²`, `α = 0.1` | smooth | 1.06 | slowly varying: WKB's home ground |

#### Gamow's Theory of Alpha Decay

Gamow (1928), and independently Gurney and Condon, explained with tunnelling why alpha emitters live from microseconds to billions of years. An alpha particle (charge `2e`) is held inside a nucleus of radius `R` by the short-range nuclear force. Outside, the daughter nucleus (charge `Z′e`) repels it with `V(r) = 2Z′e²/(4πε₀r)`, about 35 MeV at `r = R`, far above the alpha's few MeV. The alpha tunnels from `R` to the turning point `b = 2Z′e²/(4πε₀E)`. For zero angular momentum the radial motion obeys a one-dimensional Schrödinger equation ([§10.1.2](10-hydrogen.md#1012-the-radial-equation-for-the-coulomb-potential)), so WKB gives `T = e^{−G}` with

    G = 2 ∫_R^b κ(r) dr = (2√(2mE)/ħ) · b · [ arccos√(R/b) − √((R/b)(1 − R/b)) ].

In a crude model the alpha rattles inside at speed `v`, hits the wall every `2R/v`, and escapes with probability `e^{−G}` per hit, so the mean life is `τ ≈ (2R/v) e^{G}`.

**Example 6.23** (Gamow's estimate for alpha decay). The program takes uranium-238 (`Q = 4.27` MeV, daughter thorium, `Z′ = 90`, `A = 234`) and polonium-212 (`Q = 8.95` MeV, daughter lead, `Z′ = 82`, `A = 208`), with the nuclear radius `R = 1.2 fm × A^{1/3}` and the alpha's energy set equal to `Q` (the daughter's recoil, a 2% correction, is ignored). It evaluates `G` from the closed form and from `wkb_transmission` on a grid in SI units:

```text
--- Example 6.23: Gamow's estimate for alpha decay
  nucleus   Q (MeV)  Z'  R (fm)  b (fm)   G (closed)  G (wkb_transmission)  e^-G        tau = (2R/v) e^G
  U-238      4.27    90   7.39    60.7     97.383      97.383               5.09e-43    2.0e+21 s
  Po-212     8.95    82   7.11    26.4     40.157      40.157               3.63e-18    1.9e-04 s
  measured mean lives t_1/2/ln 2: U-238 2.0e+17 s (estimate/measured 1e+04), Po-212 4.3e-07 s (estimate/measured 436)
  lifetime ratio U/Po: estimate 1.1e+25, measured 4.7e+23, off by a factor 23
```

The nuclei have similar sizes and charges, but polonium's alpha has twice the energy, so its turning point is less than half as far and its exponent is 40 instead of 97. The difference, a factor `e^{57} ≈ 7 × 10²⁴` in the tunnelling probability, is why uranium-238 lives 4.5 billion years and polonium-212 about 0.3 microseconds. The absolute lifetimes come out too long, by 10⁴ and 400, because the model is crude and a 10% change in `G` moves `τ` by orders of magnitude. The *ratio*, across 24 orders of magnitude, is right to within a factor of 23.

#### Exercises

**Exercise 6.16.** Derive the WKB exponent of the `sech²` barrier, and check it at `E = 0.3` with `wkb_transmission`.

<details><summary>Answer</summary>

`κ = √(2V₀)·√(sech²(αx) − ε)` with `ε = E/V₀`. Substitute `u = sinh(αx)`: `sech²(αx) = 1/(1 + u²)`, `dx = du/(α√(1 + u²))`, and the integral becomes `(√(2V₀)/α) ∫ √(1 − ε(1 + u²)) / (1 + u²) du` over `|u| ≤ √(1/ε − 1)`. This standard integral equals `π(1 − √ε)`. Hence `2∫κ dx = 2π√(2V₀)(1 − √(E/V₀))/α = 2π(√(2V₀) − k)/α`. At `E = 0.3` (`V₀ = 1`, `α = 0.5`) both `wkb_transmission` on a 600001-point grid and the closed form give `3.230631×10⁻⁴`.

</details>

**Exercise 6.17.** In Example 6.23, how much of the 24 orders of magnitude between the two lifetimes comes from the tunnelling exponent, and how much from the prefactor `2R/v`?

<details><summary>Answer</summary>

`G(U) − G(Po) = 57.23`, so `e^{ΔG} = 7.1×10²⁴`. The prefactor ratio is `(R_U/R_Po)(v_Po/v_U) = (7.39/7.11)·√(8.95/4.27) ≈ 1.5`. Essentially all of the difference is the exponent. This is the content of the Geiger–Nuttall law, found empirically in 1911: the logarithm of the lifetime is almost linear in `Z′/√E`. That is the `R → 0` limit of `G`, `2πη`, with the Sommerfeld parameter `η = 2Z′e²/(4πε₀ħv) ∝ Z′/√E`.

</details>

### 6.4.3 Resonant Tunnelling Through Two Barriers

One barrier of width 2 transmits about 2% at a quarter of its height. Common sense predicts `2% × 2% = 0.04%` for two in a row. At most energies the truth is even less; at a few special energies it is 100%.

#### Amplitudes, Not Probabilities

Common sense multiplies probabilities, as for two filters in series; quantum mechanics multiplies and adds amplitudes. A wave that has crossed the first barrier is partly reflected by the second, then by the first again, and so on, and the transmitted wave is the sum of all these paths. If `t₁` and `t₂` are the transmission amplitudes of the two barriers, `r′₁` and `r₂` the reflection amplitudes seen from the gap, and `θ` the phase accumulated on one round trip across the gap, the paths form a geometric series:

    t = t₁ t₂ e^{iφ} (1 + r′₁r₂e^{iθ} + (r′₁r₂e^{iθ})² + …) = t₁ t₂ e^{iφ} / (1 − r′₁r₂ e^{iθ}).

Taking the squared modulus, with `R_j = 1 − T_j` and the reflection phases absorbed into a total round-trip phase `Θ`,

    T = T₁T₂ / |1 − √(R₁R₂) e^{iΘ}|² = T₁T₂ / (1 − 2√(R₁R₂) cos Θ + R₁R₂).

This is the transmission of a Fabry–Pérot etalon. When `Θ` is a multiple of `2π` the round trips add in phase, and

    T_peak = T₁T₂ / (1 − √(R₁R₂))².

For identical barriers `1 − R = T`, so `T_peak = T²/T² = 1`, **however opaque each barrier is**. Between peaks, at `cos Θ = −1`, the paths interfere destructively and `T ≈ T₁T₂/4`. Tsu and Esaki (1973) predicted resonant tunnelling in semiconductor layers, and the resonant tunnelling diode built on it is one of the fastest electronic switches.

**Example 6.24** (Two barriers in series). Two barriers of height 1 and width 2, on `[0, 2]` and `[5, 7]`, enclose a gap of width 3. The program scans `T(E)` with `transfer_matrix_scattering` and refines the first peak with Brent's method:

```text
--- Example 6.24: Two barriers in series
barriers [0, 2] and [5, 7], V0 = 1: first resonance E = 0.244935, T = 1.00000000
  one barrier alone T1 = 0.021544, product T1 T2 = 4.641e-04
  off resonance, E = 0.15: two barriers 7.520e-05, one barrier 1.108e-02, product 1.228e-04
```

At `E = 0.244935` two barriers that each pass 2.2% transmit *everything*, to eight digits. Off resonance, at `E = 0.15`, they pass `7.5×10⁻⁵`, less than the naive product `1.2×10⁻⁴`. In the notebook's log plot the two-barrier curve lies below the product almost everywhere and rises to `T = 1` in narrow spikes.

#### Quasi-Bound States

The round-trip phase is `2πn` when a standing wave fits between the barriers: the condition for a bound state of the gap, a well of width 3 and depth 1 as in [§4.2.3](04-square-wells.md#423-root-finding-and-the-spectrum), if the barriers were infinitely thick. With finite barriers the particle leaks out, so the state is **quasi-bound** and lives a finite time. A wave fed in at its energy fills it up, like a swing pushed in time with its period, and the stored wave leaks out on the far side as fast as it is fed in.

**Example 6.25** (The resonances are the levels of the well). The program compares the two resonances below the barrier top with the bound levels of a finite well of width 3 and depth 1, measured from the well bottom (`finite_well_energies(1.5, 1.0) + 1`; the module uses the half-width):

```text
--- Example 6.25: The resonances are the levels of the well
finite well, width 3, depth 1: levels 0.245905, 0.854977 (above the bottom)
double-barrier resonances:     E = 0.244935, 0.882508   (T = 1.000000, 1.000000)
infinite well of width 3: pi^2/18 = 0.548311, 4 pi^2/18 = 2.193245
relative offsets: -0.0039, +0.0322;  kappa a at the resonances: 2.458, 0.970
```

The first resonance lies within 0.4% of the finite-well ground state, far from the infinite-well value 0.548, because the wave penetrates the walls. The second is 3% off the second level: there `κa = 0.97`, the barriers are thinner than a decay length, and the picture of solid walls fails. The resonance is still perfect, `T = 1`, because that depends only on the symmetry of the barriers.

#### Width, Lifetime and Asymmetry

A resonance has a width. Near a peak the Fabry–Pérot formula reduces to a Lorentzian,

    T(E) ≈ 1 / (1 + (2(E − E_r)/Γ)²),

with full width at half maximum `Γ`. The quasi-bound particle bounces in the gap with speed `v`, a round trip taking `2L_eff/v`, and leaks out with probability `T₁ + T₂` per round trip. Its decay rate is `(T₁ + T₂)v/(2L_eff)`, and the relation `Γ = ħ/τ` between a lifetime and an energy width gives

    Γ ≈ ħ (T₁ + T₂) v / (2L_eff).

The reflection phase of each wall changes with `k` as if the wall stood `1/κ` further out, so `L_eff = L + 2/κ`.

**Example 6.26** (Width and lifetime of the resonance). The program finds the half-maximum points of the first resonance with Brent's root finder and compares the width with the estimate:

```text
--- Example 6.26: Width and lifetime of the resonance
full width at half maximum: Gamma = 3.292589e-03
estimate (T1 + T2) v/(2 L_eff): v = 0.699907, L_eff = 3 + 2/kappa = 4.627507, Gamma = 3.258441e-03
lifetime hbar/Gamma = 303.7 time units, round trip 2 L_eff/v = 13.22
Lorentzian check: T(E_res + Gamma) = 0.2073 (Lorentzian 0.2)
```

The estimate agrees with the measured width to 1%. The width is 1.3% of the energy, and the lifetime `ħ/Γ = 304` time units is 23 round trips, `1/(T₁ + T₂)`: the particle bounces about 23 times before it escapes. One width from the centre `T = 0.207`, close to the Lorentzian 0.2. A sharp resonance means a long-lived state, the relation behind the natural width of atomic spectral lines.

An asymmetric pair cannot reach `T = 1`. With `T₁ ≪ 1` and `T₂ ≪ 1`, `1 − √(R₁R₂) ≈ (T₁ + T₂)/2`, and the peak becomes

    T_peak ≈ 4T₁T₂ / (T₁ + T₂)²,

which equals 1 only for `T₁ = T₂`, like impedance matching in a circuit: full transfer requires the two "ports" of the cavity to be equally leaky.

#### Exercises

**Exercise 6.18.** Make the double barrier asymmetric (widths 2 and 2.5, gap 3). Find the peak transmission numerically and compare with `4T₁T₂/(T₁ + T₂)²`. Why can it no longer reach 1?

<details><summary>Answer</summary>

The first peak is at `E = 0.245278` with `T = 0.6996`. There `T₁ = 0.021587` and `T₂ = 0.006350`, and `4T₁T₂/(T₁ + T₂)² = 0.7026`, within 0.5% (the formula is the leading order in `T₁` and `T₂`). In the Fabry–Pérot picture the peak is `T₁T₂/(1 − √(R₁R₂))²`, which equals 1 only if `R₁ = R₂`: then the wave leaking back out through the first barrier cancels the reflected wave exactly. With unequal barriers that cancellation is incomplete and some of the wave is reflected even on resonance.

</details>

**Exercise 6.19.** Predict the width of the first resonance if both barriers are thickened from 2 to 2.5 with the same gap. Check with the transfer matrix.

<details><summary>Answer</summary>

`Γ ∝ T₁`, and `T₁` drops by about `e^{−2κ × 0.5} = e^{−κ} = 0.293` with `κ = 1.229`. The computed resonance moves only slightly, to `E = 0.245620`, still with `T = 1.000000`, and its width falls to `Γ = 9.666×10⁻⁴`, a ratio of 0.2936 against the predicted 0.2926 (or 0.2955 from the exact `T₁` values). Thicker walls make a sharper, longer-lived resonance with the same peak height.

</details>

**Exercise 6.20.** Explain why, off resonance, two barriers transmit *less* than the product `T₁T₂`.

<details><summary>Answer</summary>

The product would be correct if the waves bouncing in the gap added incoherently, as for classical particles. Coherent paths interfere. Off resonance their phases are mixed, and near `Θ = π` they cancel, giving `T ≈ T₁T₂/(1 + √(R₁R₂))² ≈ T₁T₂/4`. At `E = 0.15`, Example 6.24 gives `7.5×10⁻⁵` against the product `1.2×10⁻⁴`, between the product and a quarter of it. Interference enhances on resonance and suppresses off it.

</details>

## Further reading

- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press, 2018.
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic Theory*, 3rd ed., Pergamon Press, 1977.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Wiley, 1977.
- R. Shankar, *Principles of Quantum Mechanics*, 2nd ed., Springer, 1994.
- G. Gamow, *Zur Quantentheorie des Atomkernes*, Zeitschrift für Physik, 1928.
- G. Binnig, H. Rohrer, Ch. Gerber and E. Weibel, *Surface Studies by Scanning Tunneling Microscopy*, Physical Review Letters, 1982.
- R. Tsu and L. Esaki, *Tunneling in a finite superlattice*, Applied Physics Letters, 1973.
