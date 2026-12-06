# Chapter 6 — Scattering Theory in Three Dimensions

Most of what we know about matter at small scales was learned by throwing one thing at another and counting what came out at each angle. Rutherford found the nucleus this way, and every particle collider is a scattering experiment. The measured quantity is always a *cross section*: an effective target area, resolved by angle. This chapter shows how quantum mechanics predicts it from a potential, and what the prediction teaches about the potential in turn.

The quantum mechanics book treated scattering in one dimension, where a particle is either reflected or transmitted (the quantum mechanics book, §6.1–§6.4). In three dimensions it can leave in any direction, and the two numbers `R` and `T` become a function of angle, the *scattering amplitude*. Two methods carry the chapter. The *Born approximation* treats the potential as weak and makes the amplitude a Fourier transform of the potential; it gives Rutherford's formula and fails instructively when the potential can bind. The *partial-wave expansion* sorts the wave by angular momentum, and each angular momentum `l` is described by one real number, the *phase shift* `δ_l`. Phase shifts are exact, conserve probability through the *optical theorem*, and at low energy reduce the interaction to a single length.

After the chapter you will be able to compute cross sections both ways with the course module `aqm`, judge when Born can be trusted, read bound states off low-energy data, and explain why a hard sphere has a cross section of `2πa²` at high energy, twice its classical value. The Born approximation is the golden rule of [Chapter 4](04-golden-rule.md#43-fermis-golden-rule) in another guise, and the classical limit met at the end returns in [Chapter 7](07-wkb.md). Units are `ħ = m = 1` with lengths in units of the range of the potential, except in the nuclear examples, which use MeV and fm; `m` is always the reduced mass. The program `book/examples/ch06.py` checks every number quoted, and the notebook `notebooks/ch06-scattering.ipynb` draws the figures described in words.

## 6.1 The Scattering Problem

A scattering experiment has a beam, a target and a detector. This sub chapter turns that picture into a boundary-value problem, defines the cross section, and rewrites the problem as an integral equation with the boundary condition built in.

### 6.1.1 Amplitude and Cross Section

A scattering state is not normalizable and has no quantized energy. It is specified by its behaviour far from the target.

#### The Stationary Scattering State

A real experiment sends wave packets wide compared with the target and long compared with the wavelength. As in one dimension (the quantum mechanics book, §6.1.1), a packet narrow in energy is described by the stationary state at its central energy.

We therefore look for a solution at energy `E = ħ²k²/(2m)` that contains an incident plane wave along `z` plus whatever the target sends out. Far away the potential has died off, and the scattered wave is a free wave travelling *outwards*. The free outgoing solutions at large `r` are spherical waves `e^{ikr}/r` with an angle-dependent strength:

    ψ⁺(r) → e^{ikz} + f(θ, φ) e^{ikr}/r,      r → ∞.

The `+` marks the outgoing boundary condition, and `f(θ, φ)` is the **scattering amplitude**, a length. The form holds for potentials that fall faster than `1/r`; the Coulomb tail distorts even the far waves, and [§6.2](06-scattering.md#62-the-born-approximation) reaches it as the limit of a screened potential. The `1/r` is a ripple on a pond: spreading over an area `4πr²`, its height must fall like `1/r` to carry the same flux.

**Example 6.1** (An outgoing spherical wave carries constant flux). The probability current is `j = (ħ/m) Im(ψ*∇ψ)` (the quantum mechanics book, §2.4.1). For `ψ_sc = f e^{ikr}/r`, `ψ*∂_rψ = |f|²(ik/r² − 1/r³)`, so `j_r = (ħk/m)|f|²/r²`. The program differentiates `ψ_sc` numerically for an arbitrary complex `f`:

```text
--- Example 6.1: An outgoing spherical wave carries constant flux
psi_sc = f e^(ikr)/r with f = 0.3-0.2i, k = 2: (hbar = m = 1)
      r      radial current j_r     r^2 j_r     k|f|^2
       1    2.600000e-01        0.260000    0.260000
      10    2.600000e-03        0.260000    0.260000
     100    2.600000e-05        0.260000    0.260000
```

`r²j_r` stays at `k|f|² = 0.26`: a detector can sit anywhere far away.

#### Flux and the Differential Cross Section

A detector of small area `dA` at distance `r` subtends `dΩ = dA/r²` and counts `j_r dA = (ħk/m)|f|² dΩ` particles per second. The incident wave carries `ħk/m` per unit area. Their ratio is the area of beam whose particles end up in `dΩ`:

    dσ/dΩ = |f(θ, φ)|²,      σ = ∫|f|² dΩ.

These are the **differential** and **total cross section**; the nuclear unit is the barn, `1 b = 10⁻²⁸ m² = 100 fm²`. A cross section is the umbrella area the target presents to a rain of particles. One subtlety: the current of `e^{ikz} + f e^{ikr}/r` also has cross terms. Away from the forward direction they oscillate with angle and average out over any aperture, but in the forward direction they form the target's shadow, and [§6.3.2](06-scattering.md#632-unitarity-and-the-optical-theorem) shows that they fix the total cross section.

**Example 6.2** (The classical hard sphere). Classically a particle with *impact parameter* `b`, its sideways distance from the axis, is deflected by `θ(b)`. The ring `2πb db` maps onto the cone `2π sin θ dθ`, so `dσ/dΩ = (b/sin θ)|db/dθ|`. Reflection from a sphere of radius `a` gives `b = a cos(θ/2)` (Exercise 6.1):

```text
--- Example 6.2: The classical hard sphere
b(theta) = a cos(theta/2); dsigma/dOmega = (b/sin theta)|db/dtheta|, a = 1:
  theta (deg):   17.2    53.6    90.0   126.4   162.8
  dsigma/dOmega: 0.2500  0.2500  0.2500  0.2500  0.2500
  sigma = int (a^2/4) dOmega = 3.141593 = pi a^2 x 1.000000
```

A classical hard sphere scatters isotropically, `a²/4` per steradian, and removes its silhouette, `πa²`. [§6.4](06-scattering.md#64-the-hard-sphere-and-the-classical-limit) finds `4πa²` at low energy and `2πa²` at high energy, never `πa²`.

#### Two Bodies Become One

As for hydrogen (the quantum mechanics book, §10.3.1), the centre of mass of two colliding bodies moves freely, and the relative motion is a one-body problem with the **reduced mass** `m = m₁m₂/(m₁ + m₂)`. `E` is then the kinetic energy of relative motion. For a projectile of laboratory energy `E_lab` on a target at rest, `E = E_lab m₂/(m₁ + m₂)`.

**Example 6.3** (Reduced mass and centre-of-mass energy). Masses are given as energies `mc²`, the nuclear habit:

```text
--- Example 6.3: Reduced mass and centre-of-mass energy
alpha (m = 3727.4 MeV) on gold-197 (M = 183473.2 MeV):
  reduced mass 3653.2 MeV = 0.9801 m_alpha
  E_lab = 5 MeV -> E_cm = E_lab M/(m + M) = 4.9004 MeV
neutron on proton: reduced mass 469.459 MeV; E_cm = E_lab/2 to 3.4e-04
```

For alphas on gold the corrections are 2%, and the classic analysis of [§6.2.2](06-scattering.md#622-yukawa-and-rutherford) treats the nucleus as fixed. For neutrons on protons they are a factor of two.

#### Exercises

**Exercise 6.1.** Derive `b = a cos(θ/2)` from the law of reflection, and show that any target that deflects exactly the particles with `b < a` has classical cross section `πa²`.

<details><summary>Answer</summary>

The normal at impact makes the angle `α` with the axis, `sin α = b/a`. Reflection turns the direction by `π − 2α`, so `θ = π − 2α` and `b = a cos(θ/2)`. Then `|db/dθ| = (a/2) sin(θ/2)`, and `(b/sin θ)|db/dθ| = a²/4`. For the second part, `σ` counts each deflected particle once, and those are the particles in the disk `b < a`.

</details>

**Exercise 6.2.** For a repulsive Coulomb field the classical orbit gives `b = (d/2) cot(θ/2)`, where `d = Z₁Z₂e²/E` is the head-on distance of closest approach. Derive Rutherford's formula `dσ/dΩ = (d/4)²/sin⁴(θ/2)`.

<details><summary>Answer</summary>

`|db/dθ| = (d/4)/sin²(θ/2)`, and with `sin θ = 2 sin(θ/2) cos(θ/2)`, `(b/sin θ)|db/dθ| = (d/4)²/sin⁴(θ/2)`. At `d = 2`, `θ = 1` both sides are 4.732116.

</details>

**Exercise 6.3.** Neutrons of 1 MeV hit protons and, separately, carbon-12 nuclei. Find the centre-of-mass energies.

<details><summary>Answer</summary>

`E = E_lab m₂/(m₁ + m₂)`: `0.4997` MeV on protons, and `m_C/(m_n + m_C)` MeV `= 0.9225` MeV on carbon (close to `12/13 = 0.9231`).

</details>

### 6.1.2 The Lippmann–Schwinger Equation

The Schrödinger equation and the outgoing boundary condition fit into one integral equation, the starting point of the Born approximation.

#### The Outgoing Green's Function

Write `H = H₀ + V` with `H₀ = p²/(2m)`. Then `(E − H₀)ψ = Vψ` is the free equation with a source, solved by a **Green's function**, the response to a point source:

    (E − H₀) G₀(r, r′) = δ³(r − r′),   i.e.   (∇² + k²) G₀ = (2m/ħ²) δ³(r − r′).

Away from `r′` the solutions are `e^{±ik|r−r′|}/|r − r′|`. Near `r′` both behave like `1/|r − r′|`, and since `∇²(1/r) = −4πδ³(r)` the coefficient is `−m/(2πħ²)`. The sign in the exponent is the boundary condition; choosing `+` makes every point source radiate outwards:

    G₀⁺(r, r′) = −(m/2πħ²) e^{ik|r−r′|}/|r − r′| = ⟨r|(E − H₀ + iε)⁻¹|r′⟩,   ε → 0⁺.

The `+iε` is the stationary trace of "nothing was scattered before the beam arrived": a wave packet built from `ψ⁺` has no scattered part in the remote past. The scattering state obeys the **Lippmann–Schwinger equation** (Lippmann and Schwinger 1950),

    ψ⁺ = φ_k + G₀⁺ V ψ⁺,      φ_k = e^{ik·r}.

Applying `E − H₀` recovers the Schrödinger equation, and every term but the plane wave radiates outwards.

**Example 6.4** (The outgoing Green's function). With `ħ = m = 1`, `G₀⁺ = 2g` with `g = −e^{ikr}/(4πr)`, which must solve `(∇² + k²)g = 0` for `r > 0` and have unit flux of `∇g` through a small sphere (Gauss's theorem for the delta function). The program checks both, using `∇²g = u″/r` with `u = rg`:

```text
--- Example 6.4: The outgoing Green's function
g(r) = -e^{ikr}/(4 pi r), k = 1:
  r = 0.5:  |(lap + k^2) g| = 1.3e-08   (|g| = 0.1592)
  r =   2:  |(lap + k^2) g| = 3.3e-09   (|g| = 0.0398)
  r =   5:  |(lap + k^2) g| = 1.3e-09   (|g| = 0.0159)
  r = 0.01: flux of grad g through the sphere 4 pi r^2 g'(r) = 1.00005000+0.00000033i
  r = 0.0001: flux of grad g through the sphere 4 pi r^2 g'(r) = 1.00000001+0.00000000i
  hbar = m = 1: G0+ = 2g = -(1/2pi) e^{ikr}/r, the -(m/2 pi hbar^2) of the text
```

The residuals are the `h²` error of the second difference, and the flux tends to 1 as `1 + (kr)²/2`: near the source `g` is the Coulomb potential of a unit charge.

#### The Amplitude from the Far Field

For `r` far outside the potential only `r′ ≪ r` contributes, and `|r − r′| ≈ r − r̂·r′`. The correction can be dropped in the denominator but not in the phase. With `k′ = k r̂`, the wave vector pointing at the detector, `e^{ik|r−r′|}/|r − r′| ≈ (e^{ikr}/r) e^{−ik′·r′}`, and comparison with the asymptotic form gives the exact amplitude

    f(k′, k) = −(m/2πħ²) ∫ e^{−ik′·r′} V(r′) ψ⁺(r′) d³r′ = −(m/2πħ²)(2π)³ ⟨k′|V|ψ⁺⟩,

where in the second form `|k′⟩` and `|ψ⁺⟩` are normalized like `⟨r|k⟩ = (2π)^{−3/2}e^{ik·r}`. The amplitude is the overlap of "what the potential does to the true wave" with a plane wave heading for the detector. The step `|r − r′| ≈ r − r̂·r′` is the Fraunhofer approximation of optics; it drops the phase `kr′²/(2r)`, so it needs `r ≫ kR²` for a target of size `R`.

**Example 6.5** (The far-field approximation). A source displaced by `r′ = 1`, seen at right angles, where the linear term vanishes:

```text
--- Example 6.5: The far-field approximation
|r - r'| -> r - r_hat.r' : relative error of e^{ik|r-r'|}/|r-r'|, r' = 1 along z, r along x, k = 1
        r       error       k r'^2/(2r)
       10    4.9993e-02    5.0000e-02
      100    5.0000e-03    5.0000e-03
     1000    5.0000e-04    5.0000e-04
    10000    5.0000e-05    5.0000e-05
```

The error is the dropped phase `kr′²/(2r)` to four digits. A nuclear detector sits `10¹⁴` fm away, which makes it negligible (Exercise 6.5).

#### The Integral Equation as Multiple Scattering

Iterating the Lippmann–Schwinger equation gives the **Born series**,

    ψ⁺ = φ_k + G₀⁺Vφ_k + G₀⁺VG₀⁺Vφ_k + ⋯:

the wave scatters once and propagates outwards, or scatters twice, and so on, like the direct sound in a hall plus its echoes. The series is geometric in the operator `G₀⁺V`, so it converges when the largest eigenvalue of `G₀⁺V` in size, its *spectral radius*, is below 1. A bound state solves `ψ = G₀Vψ` with no incident wave. An attractive potential strong enough to bind therefore has an eigenvalue of size above 1 near zero energy, and there the Born series must diverge.

**Example 6.6** (The Born series as repeated scattering). For `l = 0` and `u = rψ`, the radial Green's function is `−(1/k) sin(kr_<) e^{ikr_>}`, with `r_<`, `r_>` the smaller and larger of `r`, `r′`:

    u(r) = sin kr + ∫₀^∞ G(r, r′) 2V(r′) u(r′) dr′,      u → sin kr + e^{ikr} T,      T = e^{iδ₀} sin δ₀,

`T` being the s-wave amplitude times `k` ([§6.3.1](06-scattering.md#631-phase-shifts)). For the Yukawa potential `V = g e^{−r}/r` of [§6.2](06-scattering.md#62-the-born-approximation), the program solves the discretized equation `(1 − K)u = sin kr` as a linear system, compares with the Numerov phase shift of the course function `radial_phase_shifts`, and sums the Born series:

```text
--- Example 6.6: The Born series as repeated scattering
l = 0 Lippmann-Schwinger equation for V = g e^{-r}/r (trapezoid, 800 points on (0, 25]):
     g     k    spectral radius   T exact (linear solve)   Numerov e^{i d}sin d    relative error of Born sums n = 1, 2, 4, 8
   -0.1    1     0.0715        0.0830+0.0069i         0.0830+0.0069i      8.9e-02  6.8e-03  3.6e-05  9.5e-10
   -1.0    1     0.7153        0.4090+0.7877i         0.4086+0.7881i      9.9e-01  7.9e-01  4.2e-01  1.1e-01
   -1.0    3     0.3117        0.4775+0.3518i         0.4777+0.3525i      6.3e-01  2.8e-01  3.5e-02  3.6e-04
   -1.0  0.1     1.1778        -0.4932+0.4178i         -0.4930+0.4169i      1.2e+00  1.5e+00  2.1e+00  4.0e+00
```

The integral and differential equations agree to the grid's accuracy. The relative error of the Born sums falls by about the spectral radius per term: 0.07 for `g = −0.1`, 0.72 for `g = −1`. At `g = −1` and `k = 0.1` the radius exceeds 1 and the series diverges, although the exact answer is finite: this potential binds ([§6.2.3](06-scattering.md#623-when-born-works)). At `k = 3` it converges again: a fast particle spends less time in the potential.

#### Exercises

**Exercise 6.4.** `G₀⁻ = −(m/2πħ²) e^{−ik|r−r′|}/|r − r′|` also solves the Green's-function equation. What state does it produce, and why does no experiment prepare it?

<details><summary>Answer</summary>

`ψ⁻ = φ_k + G₀⁻Vψ⁻` is a plane wave plus a spherical wave converging *onto* the target. It is the time reverse of an outgoing state ([§2.3.1](02-time-reversal.md#231-why-time-reversal-is-antiunitary)), and an accelerator cannot make it.

</details>

**Exercise 6.5.** A nucleus of radius 7 fm is probed with `k = 1` fm⁻¹ and observed 10 cm away. How large is the phase neglected by the far-field approximation?

<details><summary>Answer</summary>

`kR²/(2r) = 49/(2 × 10¹⁴) = 2.45 × 10⁻¹³` rad. The condition `r ≫ kR²` only matters in optics and acoustics, where apertures span many wavelengths.

</details>

**Exercise 6.6.** From Example 6.6, how wrong is the first Born term for the s wave at `k = 1`, for `g = −0.1` and `g = −1`?

<details><summary>Answer</summary>

Its relative error is 0.089 at `g = −0.1` and 0.993 at `g = −1`, of the order of the spectral radii 0.07 and 0.72, as for a geometric series, and larger because all the later terms add up. At `g = −1` the first Born term is barely an estimate: `g = −1` is not weak coupling.

</details>

## 6.2 The Born Approximation

If the potential is weak, the wave inside it is nearly the incident plane wave. Putting `ψ⁺ ≈ φ_k` into the exact amplitude gives the first Born approximation (Born 1926), which turns scattering into Fourier analysis.

### 6.2.1 Scattering as a Fourier Transform

This section derives the Born amplitude and shows how the angular distribution measures the size of the target.

#### The First Born Amplitude

With `ψ⁺ ≈ e^{ik·r′}` the exact formula of [§6.1.2](06-scattering.md#612-the-lippmannschwinger-equation) becomes

    f_B(k′, k) = −(m/2πħ²) ∫ e^{−iq·r′} V(r′) d³r′ = −(m/2πħ²) Ṽ(q),      q = k′ − k,

the Fourier transform of the potential at the **momentum transfer** `ħq`. Because `|k′| = |k|`, the triangle of `k`, `k′` and `q` is isosceles with apex angle `θ`, and `|q| = 2k sin(θ/2)`. To resolve structure of size `d`, the beam must transfer momentum of order `ħ/d`. For a central potential, doing the angular integral with `q` along the polar axis, `2π∫e^{−iqr cos ϑ} sin ϑ dϑ = 4π sin(qr)/(qr)`, leaves

    f_B(q) = −(2m/ħ²q) ∫₀^∞ r V(r) sin(qr) dr.

The course function `born_amplitude(potential, q)` evaluates this by Simpson's rule, vectorized over `q`:

```python
rv = np.nan_to_num(r * np.asarray(potential(r)), nan=0.0, posinf=0.0, neginf=0.0)
rv[0] = 0.0                                   # r V(r) r sin(qr)/(qr) -> 0 at r = 0
integrand = rv * r * np.sinc(np.outer(q, r) / np.pi)
return -2 * mass / hbar**2 * simpson(integrand, x=r, axis=-1)
```

Writing `sin(qr)/q = r sinc(qr/π)` keeps `q = 0` finite.

The Born amplitude is the golden rule of [§4.3.1](04-golden-rule.md#431-from-a-probability-to-a-rate) applied to transitions from `|k⟩` into the continuum of plane waves `|k′⟩`. The rate into `dΩ` is `(2π/ħ)|⟨k′|V|k⟩|²` times the density of final states, and dividing by the incident flux gives exactly `|f_B|²dΩ`. In that section's leaky-bucket picture, the beam leaks into every direction with no feedback from the leaked waves.

**Example 6.7** (Born amplitudes by quadrature). For the Yukawa potential `V = g e^{−μr}/r`, `g∫e^{−μr} sin(qr)dr = gq/(μ² + q²)`, so `f_B = −2mg/(ħ²(μ² + q²))` (the course's `yukawa_born_amplitude`). A Gaussian `V₀e^{−r²/b²}` has the transform `V₀π^{3/2}b³e^{−q²b²/4}`. The program compares both with `born_amplitude`:

```text
--- Example 6.7: Born amplitudes by quadrature
f_B(q) = -(2m/hbar^2 q) int r V sin(qr) dr  (Simpson) against closed forms, hbar = m = 1:
     q      Yukawa g = -0.1, mu = 1: quad / 2|g|/(1+q^2)      Gaussian V0 = -0.5, b = 1: quad / closed
  0.0000      0.20000000  0.20000000              0.44311346  0.44311346
  1.4142      0.06666667  0.06666667              0.26876190  0.26876190
  2.0000      0.04000000  0.04000000              0.16301233  0.16301233
  4.0000      0.01176471  0.01176471              0.00811591  0.00811591
```

The Yukawa amplitude falls like `1/q²`, a power law, because the `1/r` singularity is sharp in space; the smooth Gaussian has a Gaussian transform, down to 0.008 by `q = 4`. Attraction gives a positive Born amplitude.

#### Momentum Transfer and the Size of the Target

A narrow function has a wide Fourier transform, so the angular width of the cross section measures the size of the target. For a uniform sphere, the square well `V = −V₀` for `r < R` with `V₀ = ħ²K₀²/(2m)`,

    f_B(q) = (2mV₀/ħ²)(sin qR − qR cos qR)/q³ = K₀²R³ (sin x − x cos x)/x³,   x = qR,

which is `K₀²R³/3` at `q = 0` and first vanishes where `tan x = x`, at `x = 4.4934`. A sphere produces diffraction minima, like the dark rings of light through a round hole, and their positions give `R`.

**Example 6.8** (The form factor of a uniform sphere). The program sets the well to half its depth exactly at `r = R`, so that Simpson's rule treats the step fairly, and finds the first zero of the quadrature by Brent's method:

```text
--- Example 6.8: The form factor of a uniform sphere
square well K0 R = 1: f_B = K0^2 (sin qR - qR cos qR)/q^3, R = 1:
  q:          0.5000    1.0000    2.0000    3.0000
  quad:     0.325074  0.301169  0.217699  0.115226
  closed:   0.325074  0.301169  0.217699  0.115226
  f_B(0) = K0^2 R^3/3 = 0.333333; first zero of the quadrature at qR = 4.493409
  root of tan x = x: 4.493409; on a nucleus of R = 7 fm the minimum sits at q = 0.6419 fm^-1
```

Hofstadter's electron scattering of the 1950s used such minima to measure nuclear radii, about `1.2 A^{1/3}` fm for mass number `A`. The number 4.4934 returns in [§6.3.3](06-scattering.md#633-low-energy-and-the-scattering-length), as the depth at which a well becomes transparent to slow particles.

#### Exercises

**Exercise 6.7.** Derive the Born amplitude of the Gaussian `V₀e^{−r²/b²}` and evaluate `f_B(0)` for `V₀ = −0.5`, `b = 1` (`ħ = m = 1`).

<details><summary>Answer</summary>

The transform factorizes: `∫e^{−iq_x x − x²/b²}dx = √π b e^{−q_x²b²/4}`, and three factors give `π^{3/2}b³e^{−q²b²/4}`. So `f_B = −(√π/2)(mV₀b³/ħ²)e^{−q²b²/4}`, and `f_B(0) = (√π/2)(0.5) = 0.443113`, the first Gaussian entry of Example 6.7.

</details>

**Exercise 6.8.** Derive the square-well Born amplitude.

<details><summary>Answer</summary>

`f_B = (2mV₀/ħ²q)∫₀^R r sin(qr) dr`, and by parts `∫₀^R r sin(qr)dr = (sin qR − qR cos qR)/q²`. For small `x`, `sin x − x cos x = x³/3 − x⁵/30 + ⋯`, so `f_B(0) = 2mV₀R³/(3ħ²) = K₀²R³/3`.

</details>

**Exercise 6.9.** Show that at zero energy `f_B = −a_B` with `a_B = (2m/ħ²)∫₀^∞ V r² dr`, and evaluate `a_B` for the square well and the Yukawa potential.

<details><summary>Answer</summary>

At `k = 0`, `q = 0` at every angle, so `f_B = −(2m/ħ²)∫r²V dr`. Since the exact amplitude tends to `−a` with `a` the scattering length ([§6.3.3](06-scattering.md#633-low-energy-and-the-scattering-length)), `a_B` is the Born scattering length. Square well: `a_B = −K₀²R³/3`. Yukawa: `∫g e^{−μr} r dr = g/μ²`, so `a_B = 2mg/(ħ²μ²)`, `−0.2` for `g = −0.1`, `μ = 1`. Weak attraction gives a negative scattering length in this convention.

</details>

### 6.2.2 Yukawa and Rutherford

The Yukawa potential describes a force carried by a massive particle, or a screened Coulomb field, and becomes the Coulomb potential as its range grows.

#### The Yukawa Amplitude

Yukawa proposed in 1935 that the nuclear force comes from exchanging a massive particle, now the pion. Exchange of a particle of mass `M_x` gives `g e^{−μr}/r` with range `1/μ = ħ/(M_x c)`; the same form describes a nucleus whose charge is screened by its electrons beyond `1/μ`. With `q² = 4k² sin²(θ/2)`,

    dσ/dΩ = (2mg/ħ²)² / (μ² + 4k² sin²(θ/2))²,

forward-peaked, with forward-to-backward ratio `(1 + 4k²/μ²)²`.

**Example 6.9** (Yukawa: the Born angular distribution). For `g = −0.1` at `k = μ = 1`:

```text
--- Example 6.9: Yukawa: the Born angular distribution
V = g e^{-r}/r, g = -0.1, k = mu = 1: q = 2 sin(theta/2), dsigma/dOmega = 4g^2/(1 + q^2)^2
  theta =   0:  q^2 = 0.0000   dsigma/dOmega = 0.040000
  theta =  90:  q^2 = 2.0000   dsigma/dOmega = 0.004444
  theta = 180:  q^2 = 4.0000   dsigma/dOmega = 0.001600
```

The forward value is `(1 + 4)² = 25` times the backward one.

#### Rutherford's Formula

Let `μ → 0` with `g = Z₁Z₂e²` (Gaussian units, `e² = αħc = 1.44` MeV fm). Then `f_B = −2mZ₁Z₂e²/(ħ²q²)`, and with `ħ²k² = 2mE`,

    dσ/dΩ = (Z₁Z₂e²/(4E))² / sin⁴(θ/2),

**Rutherford's formula** (Rutherford 1911), the formula Exercise 6.2 derived from classical orbits. Classical mechanics, the first Born approximation and the exact quantum solution all give it, and `ħ` cancels. The coincidence is special to `1/r`. The exact Coulomb amplitude differs from `f_B` only by a phase depending logarithmically on angle, which drops out of `|f|²`. Rutherford was lucky: for any other force law his classical analysis would have failed.

**Example 6.10** (Rutherford from Yukawa: 5 MeV alphas on gold). The program compares `rutherford_cross_section` with `yukawa_born_amplitude` for ever smaller `μ`, with the alpha mass and `ħc = 197.33` MeV fm:

```text
--- Example 6.10: Rutherford from Yukawa: 5 MeV alphas on gold
e^2 = alpha hbar c = 1.439965 MeV fm; Z1 Z2 e^2 = 227.514 MeV fm; Z1 Z2 e^2/(4E) = 11.3757 fm
k = sqrt(2 m_alpha E)/hbar c = 0.9784 fm^-1 (lambda = 6.42 fm)
Rutherford at 90 deg: 517.6 fm^2/sr = 5.176 b/sr
  Yukawa Born, mu = 1e-03 fm^-1: 517.6275 fm^2/sr  (ratio to Rutherford 0.99999896)
  Yukawa Born, mu = 1e-04 fm^-1: 517.6280 fm^2/sr  (ratio to Rutherford 0.99999999)
  Yukawa Born, mu = 1e-06 fm^-1: 517.6280 fm^2/sr  (ratio to Rutherford 1.00000000)
head-on distance of closest approach d = Z1 Z2 e^2/E = 45.5 fm; gold radius 1.2 A^(1/3) = 7.0 fm
```

At 90° the cross section is `(11.38 fm)²/sin⁴45° = 517.6 fm²/sr = 5.176 b/sr`. The screened result approaches it as `(1 + μ²/q²)⁻²`; at 90°, `q = 1.38` fm⁻¹, and `μ = 10⁻³` fm⁻¹ changes it by `10⁻⁶`. Head-on, the kinetic energy is all Coulomb energy at `d = Z₁Z₂e²/E = 45.5` fm, six times the nuclear radius: the alphas never touch the nucleus, which is why the pure Coulomb formula worked. (The example treats gold as fixed; with Example 6.3's centre-of-mass energy of 4.90 MeV the corrections are about 2%.)

#### Screening and the Counting Rate

Rutherford's cross section has an infinite integral, because the Coulomb force has infinite range. In a real target the electrons screen the nucleus beyond about the Thomas–Fermi radius `a_TF = 0.8853 a₀ Z^{−1/3}`, and `μ = 1/a_TF` makes a fair Yukawa model. In the Born picture screening acts for `q ≲ μ`, that is `θ ≲ μ/k`, and the total becomes finite (Exercise 6.10):

    σ_B = 16πm²g²/(ħ⁴μ²(μ² + 4k²)).

Here Born must be checked, not trusted. The natural measure of Coulomb strength is the **Sommerfeld parameter** `η = mg/(ħ²k) = Z₁Z₂e²/(ħv)`, half the ratio of `d` to the reduced wavelength. When `η ≫ 1` the alpha is a classical particle on a hyperbola, and a particle passing at the screening radius is deflected by about `d/a_TF = 2ημ/k`, far more than Born's `μ/k`. Rutherford's formula survives at large angles, where the alpha samples pure Coulomb, but Born's `σ_B` for a screened heavy nucleus is not a physical prediction.

A beam of `I` particles per second on a foil of `n` atoms per unit volume and thickness `t` sends `I n t (dσ/dΩ) ΔΩ` particles per second into a detector of solid angle `ΔΩ`, if each particle scatters through a large angle at most once.

**Example 6.11** (Screening and a counting rate). For 5 MeV alphas on gold, and a 1 nA beam of He²⁺ on a 1 μm foil (19.32 g/cm³) with a 1 msr detector at 90°:

```text
--- Example 6.11: Screening and a counting rate
Thomas-Fermi screening length 0.8853 a0 Z^(-1/3) = 10918 fm, mu = 9.159e-05 fm^-1
Born: screening acts below theta ~ mu/k = 9.36e-05 rad
validity: 2m|g|/(hbar^2 mu) = 4.76e+05;  eta = m g/(hbar^2 k) = 22.3
classical: deflection at b = a_TF is d/a_TF = 4.17e-03 rad = 0.24 deg
1 nA of alphas = 3.121e+09 /s on 1 um of gold (n t = 5.907e+22 m^-2),
  1 msr detector at 90 deg: rate = I n t (dsigma/dOmega) dOmega = 95 counts/s
```

Born's validity parameter `2m|g|/(ħ²μ)` is half a million. Classically, screening acts below a quarter of a degree, `2η = 44.6` times the Born estimate; either way, only inside the unscattered beam. The detector counts about 95 alphas per second.

#### Exercises

**Exercise 6.10.** Integrate the Yukawa Born cross section over angles, and evaluate it for `g = −0.1`, `μ = k = 1` (`ħ = m = 1`).

<details><summary>Answer</summary>

With `q² = 2k²(1 − cos θ)`, `dΩ = 2π d(cos θ) = (π/k²) d(q²)` for `q²` from 0 to `4k²`:

    σ_B = (π/k²)(2mg/ħ²)² ∫₀^{4k²} dq²/(μ² + q²)² = (π/k²)(2mg/ħ²)² [1/μ² − 1/(μ² + 4k²)] = 16πm²g²/(ħ⁴μ²(μ² + 4k²)).

For `g = −0.1`, `μ = k = 1`: `σ_B = 16π × 0.01/5 = 0.10053`, which `integrated_cross_section` reproduces (Example 6.18). As `μ → 0` it diverges like `1/μ²`. It is trustworthy only where Born is, `2m|g|/(ħ²μ) ≪ 1`.

</details>

**Exercise 6.11.** By what factor does Rutherford's formula predict the rate at 15° to exceed that at 150°?

<details><summary>Answer</summary>

`sin⁴(75°)/sin⁴(7.5°) = 2999`. Thomson's diffuse positive charge could never have turned back one alpha in a few thousand.

</details>

**Exercise 6.12.** Find the head-on distance of closest approach for 7.7 MeV alphas (from polonium-214, used in the early experiments) on gold and on aluminium (`Z = 13`), and compare with the sum of the radii, `1.2(A₁^{1/3} + A₂^{1/3})` fm.

<details><summary>Answer</summary>

`d = Z₁Z₂e²/E`. Gold: `158 × 1.44/7.7 = 29.5` fm, well outside the nucleus: pure Rutherford. Aluminium: `4.86` fm, less than `1.2(27^{1/3} + 4^{1/3}) = 5.50` fm, so backward alphas touch the nucleus and the strong force spoils Rutherford's formula.

</details>

### 6.2.3 When Born Works

Born assumes the wave inside the potential is undistorted. That condition can be made quantitative.

#### The Validity Condition

The scattered wave at the centre must be small compared with the incident wave. To first order,

    ψ_sc(0) = −(m/2πħ²)∫(e^{ikr′}/r′)V(r′)e^{ik·r′}d³r′,

and at low energy both exponentials are close to 1, leaving `|ψ_sc(0)| ≈ (2m/ħ²)|∫₀^∞ rV dr|`. Born therefore needs

    (2m/ħ²) |∫₀^∞ r V(r) dr| ≪ 1,

which for the Yukawa potential is `2m|g|/(ħ²μ) ≪ 1`: the potential must be weak compared with the kinetic energy `ħ²μ²/(2m)` of a particle confined to its range. At high energy the two exponentials oscillate against each other and the condition relaxes, to `(m|g|/ħ²k) ln(2k/μ) ≪ 1` for the Yukawa potential (Sakurai and Napolitano 2020). A fast particle crosses the potential before it is much disturbed.

**Example 6.12** (Born against the exact Yukawa cross section). The exact cross section comes from `radial_phase_shifts` and `partial_wave_amplitude` with `l ≤ 25` ([§6.3](06-scattering.md#63-partial-waves) explains both):

```text
--- Example 6.12: Born against the exact Yukawa cross section
Yukawa V = g e^{-r}/r (hbar = m = mu = 1), k = 1, l <= 25:
     g     theta   dsigma/dOmega exact   Born     ratio  |  2m|g|/(hbar^2 mu)
   -0.1      0      0.041556          0.040000   1.039  |  0.2
   -0.1     90      0.004827          0.004444   1.086
   -0.1    180      0.001783          0.001600   1.114
   -1.0      0      3.889862          4.000000   0.972  |  2.0
   -1.0     90      0.671810          0.444444   1.512
   -1.0    180      0.405995          0.160000   2.537
```

At validity parameter 0.2 Born is within 15% at every angle, and too small: the attraction pulls the wave in and strengthens it inside the potential. At 2 it gets the forward direction to 3% but misses the backward cross section by a factor of 2.5. Backward scattering needs a large momentum transfer, which the `1/q²` transform supplies weakly; the exact amplitude gets there by two moderate deflections, the second Born term.

#### A Bound State the Born Approximation Cannot See

In three dimensions an attractive potential needs a minimum strength to bind (the s wave is the odd half of a one-dimensional well, which binds only above a threshold, the quantum mechanics book, §4.2.2). For the Yukawa potential the threshold is `2m|g|/(ħ²μ) = 1.6798`, the very parameter Born needs small. Born's domain and the domain without bound states nearly coincide, and Example 6.6 showed why: a bound state makes the Born series diverge.

**Example 6.13** (A bound state the Born approximation cannot see). The program finds the threshold from the zero-energy equation `u″ = 2Vu` (a zero-energy bound state has a flat tail, `u′ → 0`), the `g = −1` bound state by finite differences, and the scattering length both from the zero-energy solution (outside, `u = c(r − a)`) and from the phase shift at `k = 0.001`:

```text
--- Example 6.13: A bound state the Born approximation cannot see
zero-energy bound state of g e^(-mu r)/r appears at 2m|g|/(hbar^2 mu) = 1.67981
g = -1: lowest l = 0 level, finite differences on (0, 80): n = 4000: -0.0102708, n = 8000: -0.0102820, n = 16000: -0.0102849
  Richardson: E_b = -0.010286, kappa = sqrt(-2E) = 0.1434
scattering length a = r - u/u' at zero energy: g = -1: 7.9114, g = -0.1: -0.2226
  Born a_B = 2m g/(hbar^2 mu^2): -2.0 and -0.2;  -tan(delta_0)/k at k = 0.001: 7.9114
  1/a = 0.1264 against kappa = 0.1434
```

At `g = −1` the potential holds one shallow state, `E_b = −0.0103`, and the scattering length is large and positive, `a = 7.91`. Born predicts `−2.0`, wrong in sign and size. At `g = −0.1` Born's `−0.2` is 10% smaller in magnitude than the exact `−0.2226`. The levels converge at second order (differences `1.1 × 10⁻⁵`, then `2.9 × 10⁻⁶`), so one Richardson step gives `E_b` to five significant digits. The link between `1/a = 0.126` and `κ = 0.143` is the subject of [§6.3.3](06-scattering.md#633-low-energy-and-the-scattering-length).

#### Exercises

**Exercise 6.13.** Derive the low-energy validity condition for the Yukawa potential, and compare it with the depth of the potential at its range.

<details><summary>Answer</summary>

`∫₀^∞ rV dr = ∫₀^∞ g e^{−μr} dr = g/μ`, so the condition is `2m|g|/(ħ²μ) ≪ 1`. At `r = 1/μ` the potential is `|g|μ/e`, and its ratio to `ħ²μ²/(2m)` is the same parameter divided by `e`. The values 0.2 and 2 of Example 6.12 are safely small and above the binding threshold 1.68, respectively.

</details>

**Exercise 6.14.** Test the high-energy claim for `g = −1` at `k = 5` (`radial_phase_shifts` with `l ≤ 40`).

<details><summary>Answer</summary>

Exact/Born is 0.997 at 0° and 1.092 at 180°, against 0.972 and 2.537 at `k = 1`. The potential that defeated Born at `k = 1` is described within 10% at `k = 5`, where `(m|g|/ħ²k) ln(2k/μ) = ln(10)/5 = 0.46`.

</details>

## 6.3 Partial Waves

A central potential conserves angular momentum, so the problem splits into independent radial problems, each solved by one real number.

### 6.3.1 Phase Shifts

This section takes the plane wave apart by angular momentum and finds what a central potential does to each piece.

#### Concentric Rings: The Plane Wave by Angular Momentum

A plane wave along `z` is symmetric about the axis, so it expands in Legendre polynomials `P_l(cos θ)`, the `m = 0` spherical harmonics (the quantum mechanics book, §9.2.2), with regular free radial functions `j_l(kr)`. This is **Rayleigh's expansion**:

    e^{ikz} = Σ_{l=0}^∞ (2l+1) i^l j_l(kr) P_l(cos θ).

Since `j_l(x) ≈ x^l/(2l+1)!!` for `x ≪ l`, partial wave `l` hardly penetrates inside `r ≈ l/k`, the closest approach of a classical particle with angular momentum `ħl`. Classically `L = ħkb`, so `l ≈ kb`. Picture the target as concentric archery rings: the ring between `b = l/k` and `(l+1)/k`, of area `π(2l+1)/k²`, belongs to partial wave `l`. A potential of range `R` affects only the rings it covers, `l ≲ kR`. At low energy only the bull's-eye matters.

**Example 6.14** (The plane wave as a sum of partial waves). Rayleigh's series at `kr = 5` against `e^{ikr cos θ}`:

```text
--- Example 6.14: The plane wave as a sum of partial waves
e^(ikr cos theta) = sum (2l+1) i^l j_l(kr) P_l(cos theta) at kr = 5, theta = 0.7:
  l <=  2: |sum - exact| = 5.28e-01
  l <=  5: |sum - exact| = 2.14e-01
  l <=  8: |sum - exact| = 8.98e-03
  l <= 12: |sum - exact| = 1.93e-05
  l <= 20: |sum - exact| = 8.01e-13
```

Up to `l ≈ kr = 5` the error stays of order 1; beyond it the error collapses faster than exponentially.

#### The Phase Shift and the Amplitude

Far away each partial wave is an incoming plus an outgoing spherical wave of equal strength, `j_l(kr) → [e^{i(kr − lπ/2)} − e^{−i(kr − lπ/2)}]/(2ikr)`. A central potential cannot change `l`, cannot change the incoming part, which is fixed by the beam, and cannot change the size of the outgoing part, because the flux that enters in wave `l` must leave in wave `l`. Only a phase is left: the outgoing wave is multiplied by `S_l = e^{2iδ_l}`, which defines the **phase shift** `δ_l`. Beyond the potential

    R_l(r) ∝ cos δ_l j_l(kr) − sin δ_l y_l(kr) → sin(kr − lπ/2 + δ_l)/(kr),

with `y_l` the irregular spherical Bessel function, allowed where the origin is excluded. Attraction pulls the wave in, `δ_l > 0`; repulsion pushes it out, `δ_l < 0`. Subtracting the incident wave leaves `(2l+1)P_l (e^{2iδ_l} − 1)/(2ik) · e^{ikr}/r` (using `i^l e^{−ilπ/2} = 1`), so with `(e^{2iδ} − 1)/(2i) = e^{iδ} sin δ`,

    f(θ) = (1/k) Σ (2l+1) e^{iδ_l} sin δ_l P_l(cos θ),      σ = (4π/k²) Σ (2l+1) sin²δ_l,

the second by `∫P_l P_{l′} dΩ = 4πδ_{ll′}/(2l+1)`: partial waves interfere in `dσ/dΩ` but not in `σ`. The course functions `partial_wave_amplitude` and `partial_wave_cross_section` evaluate the sums. Where one dimension needed two amplitudes constrained by `R + T = 1` (the quantum mechanics book, §6.1.2), three dimensions need a set of phases, each automatically conserving probability.

The phase shift comes from integrating the radial equation (the quantum mechanics book, §9.3.1–§9.3.2) for `u_l = rR_l`,

    u_l″ = [l(l+1)/r² + 2mV/ħ² − k²] u_l,      u_l(0) = 0,

outwards and matching beyond the potential.

**Example 6.15** (Square well: Numerov against the closed forms). For `V = −ħ²K₀²/(2m)` inside `R`, the s wave inside is `sin(k′r)` with `k′² = k² + K₀²`, and matching `k′cot(k′R) = k cot(kR + δ₀)` gives `tan(kR + δ₀) = (k/k′)tan(k′R)`, the course function `square_well_phase_shift`. For `l = 1` the matching uses `j₁`, `y₁` and their derivatives (Exercise 6.16):

```text
--- Example 6.15: Square well: Numerov against the closed forms
square well K0 R = 1, kR = 1, Numerov h = 0.002: delta_0 = 0.3511300, delta_1 = 0.0218660
  closed forms: delta_0 = 0.3511299  (tan(kR + delta) = (k/k') tan k'R),  delta_1 = 0.0218659
  delta_2 = 5.977e-04, delta_3 = 9.460e-06
```

The agreement is to about `10⁻⁷`. Both phases are positive, as expected for an attraction too weak to bind, and they fall steeply with `l`: at `kR = 1` only s and p waves reach the well.

#### Numerov on the Radial Equation

`radial_phase_shifts(potential, k, l_max)` integrates all `l` at once with Numerov's fourth-order recursion (the computational-physics book, §11.3), for `u″ = w(r)u`:

    (1 − h²w_{n+1}/12) u_{n+1} = 2(1 + 5h²w_n/12) u_n − (1 − h²w_{n−1}/12) u_{n−1}.

It starts from the regular `u ≈ r^{l+1}`, rescales large columns every 64 steps against overflow, and stores `u` at `r₁`, forty steps before `r₂ = r_max`. Beyond the potential `u ∝ r[j_l cos δ − y_l sin δ]`, so the ratio `ρ = u(r₂)/u(r₁)` fixes `tan δ`:

```python
rho = u_curr / u_match
j1, j2 = special.spherical_jn(ls, k * r1), special.spherical_jn(ls, k * r2)
y1, y2 = special.spherical_yn(ls, k * r1), special.spherical_yn(ls, k * r2)
tan_delta = (r2 * j2 - rho * r1 * j1) / (r2 * y2 - rho * r1 * y1)
return np.arctan(tan_delta)
```

The arctangent gives `δ_l` only modulo `π`, in `(−π/2, π/2]`. Cross sections do not care, since `e^{iδ} sin δ` is unchanged by `δ → δ + π`; Levinson's theorem in [§6.3.3](06-scattering.md#633-low-energy-and-the-scattering-length) does.

**Example 6.16** (How fast Numerov converges). The error of `δ₀` for the square well against the closed form, as `h` halves:

```text
--- Example 6.16: How fast Numerov converges
square well K0 R = 1, kR = 1: error of delta_0 against the closed form (r_max = 20)
      h        error          ratio
  0.0080   1.279e-06
  0.0040   4.434e-07      2.89
  0.0020   1.266e-07      3.50
  0.0010   3.230e-08      3.92
Yukawa g = -1 (no step): h = 0.008 -> 0.004 cuts the error 7.8x
```

The error ratio approaches 4: the step at `R` degrades Numerov to second order, even with the half-depth value on the node at `R`. The smooth Yukawa potential does better, 7.8 per halving, short of 16 because of its `1/r` singularity.

#### Exercises

**Exercise 6.15.** How many partial waves does Rayleigh's series need at `kr = 5` for an error below `10⁻⁴`? Give a rule for general `kr`.

<details><summary>Answer</summary>

Example 6.14 has `0.21` with `l ≤ 5` and `1.9 × 10⁻⁵` with `l ≤ 12`, so about 12. In general `l_max ≈ kr + C(kr)^{1/3}` plus a few, because `j_l(x)` turns from oscillation to decay across a zone of width `∝ l^{1/3}` around `l ≈ x`.

</details>

**Exercise 6.16.** With `β = k′R j₁′(k′R)/j₁(k′R)`, show that the square-well p wave has `tan δ₁ = [kR j₁′(kR) − β j₁(kR)]/[kR y₁′(kR) − β y₁(kR)]`.

<details><summary>Answer</summary>

Inside `R₁ ∝ j₁(k′r)`, outside `R₁ ∝ j₁(kr) − tan δ₁ y₁(kr)`. Continuity of `R₁` and `R₁′` at `R` means continuity of `rR₁′/R₁`. Equate `β` with `kR[j₁′ − tan δ₁ y₁′]/[j₁ − tan δ₁ y₁]` at `kR` and solve the linear equation for `tan δ₁`. The program uses this for Examples 6.15 and 6.20 and Exercise 6.23.

</details>

**Exercise 6.17.** Predict the signs of `δ₀` and `δ₁` for a repulsive Yukawa potential, `g = +0.1`, `k = μ = 1`, and check with `radial_phase_shifts`.

<details><summary>Answer</summary>

Both negative: to first order, minus the Born values of Example 6.19, `−0.080472` and `−0.020708`. The solver gives `−0.077659` and `−0.020416`, slightly smaller in size, while the attractive values (0.083418, 0.021010) are slightly larger: the second-order correction is a term in `g²`, with the same sign for both.

</details>

### 6.3.2 Unitarity and the Optical Theorem

Probability conservation, built into `|S_l| = 1`, limits how much each partial wave can scatter and ties the forward amplitude to the total cross section.

#### The Unitarity Bound and the Impact Parameter

Since `sin²δ_l ≤ 1`, each partial wave contributes at most

    σ_l ≤ 4π(2l+1)/k²,

the **unitarity bound**, reached at `δ_l = π/2`, a *resonance*. It is four times the area of the partial wave's archery ring: scattering is interference, and the scattered wave can be twice the incident one in that ring (`|S_l − 1| ≤ 2`).

**Example 6.17** (Partial waves of the Yukawa potential). Phase shifts and partial cross sections at `k = μ = 1`, beside the bound:

```text
--- Example 6.17: Partial waves of the Yukawa potential
k = mu = 1: phase shifts and partial cross sections sigma_l = (4 pi/k^2)(2l+1) sin^2 delta_l
   l    g = -0.1: delta_l   sigma_l       g = -1: delta_l   sigma_l     bound 4 pi (2l+1)
   0     0.083418     0.087242         1.092446      9.903683     12.5664
   1     0.021010     0.016639         0.243026      2.183081     37.6991
   2     0.006394     0.002569         0.067587      0.286577     62.8319
   3     0.002091     0.000385         0.021375      0.040184     87.9646
   4     0.000710     0.000057         0.007165      0.005806     113.0973
   5     0.000247     0.000008         0.002477      0.000848     138.2301
  sum over l <= 25: 0.106901 (g = -0.1), 12.420324 (g = -1)
```

The phase shifts fall by about 3 per unit of `l`: higher waves reach the exponentially decaying potential only through their `(kr)^l` tails. At `g = −1` the s wave has `δ₀ = 1.09`, near the resonant `π/2`; it uses 79% of its bound and carries 80% of `σ`.

#### The Optical Theorem

At `θ = 0` every `P_l = 1`, so

    Im f(0) = (1/k) Σ (2l+1) sin²δ_l = kσ/(4π).

This **optical theorem** holds for any potential (Exercise 6.20), because it is conservation of probability. The flux removed from the beam must show up in the forward direction, where `f(0)e^{ikr}/r` interferes with `e^{ikz}`: the two partly cancel behind the target, and the flux missing from this shadow equals the flux scattered everywhere.

**Example 6.18** (The optical theorem). `integrated_cross_section`, Gauss–Legendre quadrature of `|f|²` in `cos θ`, against `(4π/k) Im f(0)`, with the Born total beside them:

```text
--- Example 6.18: The optical theorem
     g     sigma = int |f|^2 dOmega   (4 pi/k) Im f(0)   Born sigma 16 pi g^2/(mu^2(mu^2 + 4k^2))
   -0.1      0.106901               0.106901           0.100531
   -1.0      12.420324               12.420324           10.053096
```

An integral over all angles and one forward value agree to round-off. Born's total is 6% low at `g = −0.1` and 19% low at `g = −1`.

#### Born Phase Shifts

Expanding both plane waves of `⟨k′|V|k⟩` with Rayleigh's formula gives the partial-wave form of Born,

    f_B = (1/k) Σ (2l+1) δ_l^B P_l(cos θ),      δ_l^B = −(2mk/ħ²) ∫₀^∞ V(r) j_l(kr)² r² dr.

Born replaces `e^{iδ_l} sin δ_l = δ_l + iδ_l² + ⋯` by `δ_l`. Its amplitude is real for a real potential and misses the `iδ²` that carries `Im f(0)`: Born is first order in `V`, the cross section second order, and the optical theorem balances only when the second Born term is added (Exercise 6.18).

**Example 6.19** (Born phase shifts). For the Yukawa potential, `∫₀^∞ e^{−μr} j_l(kr)² r dr = Q_l(1 + μ²/(2k²))/(2k²)`, with `Q_l` the Legendre function of the second kind, so `δ_l^B = −(mg/ħ²k) Q_l(1 + μ²/(2k²))`. The program computes `Q_l` from Neumann's integral `Q_l(z) = ½∫₋₁¹ P_l(t)/(z − t)dt`, compares with direct quadrature, and resums into `f_B`:

```text
--- Example 6.19: Born phase shifts
g = -0.1, k = mu = 1: delta_l^B = -(2mk/hbar^2) int V j_l^2 r^2 dr = -(m g/(hbar^2 k)) Q_l(1 + mu^2/2k^2)
   l    exact delta_l   Born (quadrature)   Born (Q_l)
   0    0.083418       0.080472            0.080472
   1    0.021010       0.020708            0.020708
   2    0.006394       0.006357            0.006357
   3    0.002091       0.002087            0.002087
  (1/k) sum (2l+1) delta_l^B P_l(cos theta) at theta = 0, 1, pi: 0.200000, 0.104199, 0.040000  (closed f_B: 0.200000, 0.104199, 0.040000)
```

`Q₀(3/2) = ½ ln 5`, so `δ₀^B = (|g|/2) ln 5 = 0.0805`, 3.5% below the exact value. Born improves with `l`: 1.4% at `l = 1`, 0.2% at `l = 3`, because high partial waves feel only the weak tail.

#### Exercises

**Exercise 6.18.** Show that the Born amplitude of a real potential is real, so the optical theorem fails at first order. With exact phase shifts, compare `Im f(0)` with `kσ_B/(4π)` for the Yukawa potential at `k = μ = 1`, `g = −0.1` and `−0.01`.

<details><summary>Answer</summary>

`f_B = −(2m/ħ²q)∫rV sin(qr) dr` is real for real `V`, while `kσ/(4π)` is positive and of order `V²`. The order-`V²` part of `Im f(0)` is in the second Born term, `−(m/2πħ²)(2π)³⟨k|VG₀⁺V|k⟩`. Writing `G₀⁺ = P(E − H₀)⁻¹ − iπδ(E − H₀)`, the principal part is real, and the delta function, which puts the intermediate plane waves on the energy shell, gives exactly `(k/4π)∫|f_B|²dΩ = kσ_B/(4π)`. The exact ratio `Im f(0)/(kσ_B/4π)` is **1.0634** at `g = −0.1` and **1.0063** at `g = −0.01`: the deviation shrinks tenfold with `g`, a third-order term against a second-order one.

</details>

**Exercise 6.19.** What is the largest possible s-wave cross section at `k = 1` (`ħ = m = 1`), and how close does the `g = −1` Yukawa potential come?

<details><summary>Answer</summary>

`4π/k² = 12.5664`, at `δ₀ = π/2`. The `g = −1` potential has `σ₀ = 4π sin²(1.0924) = 9.9037`, 79% of it.

</details>

**Exercise 6.20.** Prove the optical theorem without partial waves, from the current of `e^{ikz} + f e^{ikr}/r` through a large sphere.

<details><summary>Answer</summary>

The net outward flux of a stationary state vanishes. The incident wave alone contributes nothing net, and the scattered wave contributes `(ħk/m)σ`. The cross terms contain `e^{ikr(1 − cos θ)}`; integrated over `cos θ` at large `r`, all but the forward endpoint give terms oscillating like `e^{2ikr}` that average out, and the forward endpoint gives `−(4πħ/m) Im f(0)`. So `kσ = 4π Im f(0)`. The forward interference is the shadow.

</details>

### 6.3.3 Low Energy and the Scattering Length

At low energy one length summarizes the interaction, which is why slow neutrons, cold atoms and nucleon pairs can be described without the details of their forces.

#### The Threshold Law

For small `k`, `j_l(kr) ≈ (kr)^l/(2l+1)!!` is tiny inside the potential for `l ≥ 1`: the centrifugal barrier keeps slow particles with angular momentum away (the quantum mechanics book, §9.3.2). The Born integral shows the scaling, `δ_l^B ∝ k · k^{2l}`, and the exact **threshold law**, for potentials falling faster than any power, is

    δ_l ∝ k^{2l+1},      k → 0.

So `σ_l ∝ k^{4l}`, the s wave dominates, and low-energy scattering is isotropic.

**Example 6.20** (The threshold law). The program follows the square well with `K₀R = 1` towards `k = 0` with the closed-form matching of Example 6.15 and Exercise 6.16. Expanding that matching with `j₁ ≈ x/3` and `y₁ ≈ −1/x²` gives the p-wave limit `δ₁/(kR)³ → (1 − x cot x)/x² − 1/3`, `x = K₀R`:

```text
--- Example 6.20: The threshold law
square well K0 R = 1 (closed-form matching): delta_0/k and delta_1/k^3 as k -> 0
      kR       delta_0/(kR)     delta_1/(kR)^3
     0.4     0.509991        0.024152
     0.2     0.544714        0.024469
     0.1     0.554176        0.024548
    0.01     0.557375        0.024574
  limits: -a/R = 0.557408;  (1 - x cot x)/x^2 - 1/3 at x = K0 R = 1: 0.024574
```

Both ratios settle to constants, `δ₀ → −ka` with `a = −0.5574R`, and `δ₁ → 0.0246(kR)³`. At `kR = 0.01` the p-wave phase is `2.5 × 10⁻⁸` against `0.0056` for the s wave.

#### The Scattering Length

The s-wave limit

    δ₀ → −ka,      f → −a,      σ → 4πa²

defines the **scattering length** `a`. At zero energy the outside radial equation is `u″ = 0`, so `u = c(r − a)`: `a` is where the straight continuation of the outer wave function crosses zero. A hard sphere of radius `R` has `a = R`; repulsion pushes the wave out, `a > 0`; weak attraction pulls it in, so the line crosses zero at negative `r`, `a < 0`. Letting `k → 0` in `tan(kR + δ₀) = (k/k′)tan(k′R)` gives

    a = R[1 − tan(K₀R)/(K₀R)],

the course function `square_well_scattering_length`, against Born's `a_B = −K₀²R³/3` (Exercise 6.9).

**Example 6.21** (Scattering lengths: exact, numerical and Born). The closed form, `−tan(δ₀)/k` from Numerov at `kR = 0.001`, and Born:

```text
--- Example 6.21: Scattering lengths: exact, numerical and Born
square-well scattering length a/R: closed form, -tan(delta_0)/k at kR = 0.001, Born -K0^2 R^2/3
  K0 R = 0.1:  -0.003347   -0.003347   -0.003333
  K0 R = 1.0:  -0.557408   -0.557408   -0.333333
  K0 R = 1.5:  -8.400947   -8.400924   -0.750000
  Born at threshold K0 R = pi/2: -pi^2/12 = -0.822467
```

The solver agrees to `3 × 10⁻⁶` relative (the residual at `K₀R = 1.5` is the `k`-dependence of `δ₀` at `kR = 0.001`). Born is excellent for the shallow well, 40% off at `K₀R = 1`, and absurd at `K₀R = 1.5`, where the exact `−8.40R` is eleven times Born's `−0.75R`. At `K₀R = π/2` the exact length diverges while Born's stays at `−π²R/12`: near a bound-state threshold no perturbation series can follow.

#### Bound States at Threshold and Levinson's Theorem

At `K₀R = π/2` the inside solution `sin(K₀r)` reaches `R` with zero slope, the outside solution is flat, and `a = ∞`: a bound state sits at zero energy. Just deeper, `a` is large and positive, and the shallow bound state has

    E_b ≈ −ħ²/(2ma²).

Outside the well the bound state is `e^{−κr} ≈ 1 − κr`, which crosses zero at `1/κ`, while the zero-energy scattering solution crosses at `a`; for a shallow state they are nearly the same function, so `κ ≈ 1/a`. A large positive `a` signals a bound state, a large negative one a *virtual state* that just fails to bind.

Following `δ₀(k)` continuously rather than modulo `π` reveals **Levinson's theorem**: with `δ₀(∞) = 0`, because a fast particle hardly notices the potential,

    δ₀(0) − δ₀(∞) = n_b π,

with `n_b` the number of s bound states (barring one exactly at zero energy). Each bound state pulls one more half wavelength of the low-energy wave into the well.

**Example 6.22** (Levinson's theorem). The program unwraps the square-well phase, `kR + δ₀ = arg(k′cos k′R + ik sin k′R)`, from `kR = 200` down to `0.001`, and counts bound states, `K₀R > (2n − 1)π/2`:

```text
--- Example 6.22: Levinson's theorem
square well: delta_0 followed continuously from kR = 200 down to kR = 0.001 (closed form)
   K0 R    bound s states   delta_0(200)   delta_0(0.001)   delta_0(0.001)/pi
  1.0000        0            0.0025         0.000557        0.0002
  1.6000        1            0.0064         3.119201        0.9929
  3.0000        1            0.0225         3.140545        0.9997
  4.4934        1            0.0506         3.141593        1.0000
  5.0000        2            0.0626         6.281509        1.9995
```

At `K₀R = 1.6`, just past threshold, `δ₀ = π − arctan(ka) = 3.1192` with `a = 22.4R`, still approaching `π`. At `K₀R = 4.4934`, where `a = 0` (Exercise 6.23), the phase sits at `π` to seven digits: the s wave is transparent, yet the phase remembers the bound state.

#### The Deuteron and the Effective Range

A neutron and proton with parallel spins (the triplet, total spin 1) bind into the deuteron, `B = 2.224566` MeV, and scatter with `a_t = 5.42` fm. At the universal limit `1/κ` would equal `a_t`. Bethe (1949) supplied the next term,

    k cot δ₀ = −1/a + r_e k²/2 + O(k⁴),

with the **effective range** `r_e` of the order of the range of the force. A bound state is a pole of the amplitude at `k = iκ`, where `cot δ₀ = i`, so `−κ = −1/a − r_eκ²/2`, or `1/a = κ − r_eκ²/2`.

**Example 6.23** (The deuteron and the effective range). With the reduced mass of Example 6.3 and `r_e = 1.75` fm, the program predicts `a_t` from the binding energy, then extracts `r_e` for the `K₀R = 1.6` square well both from its bound state and from `k cot δ₀` at two small `k`:

```text
--- Example 6.23: The deuteron and the effective range
deuteron: B = 2.224566 MeV, reduced mass 469.459 MeV: kappa = sqrt(2 mu B)/hbar c = 0.23161 fm^-1
  1/kappa = 4.318 fm against a_t = 5.42 fm
  with r_e = 1.75 fm: 1/a = kappa - r_e kappa^2/2 gives a = 5.415 fm
square well K0 R = 1.6: r_e from the bound state 0.9818 R, from k cot delta_0 0.9819 R
```

`1/κ = 4.32` fm misses `a_t` by 20%; with the effective range the prediction is 5.415 fm, within 0.1% of experiment. For the square well the two routes to `r_e` agree to `10⁻⁴`.

#### Exercises

**Exercise 6.21.** Find the scattering length of the square well with `K₀R = 1.6`, and compare its exact bound-state energy with `−ħ²/(2ma²)`.

<details><summary>Answer</summary>

`tan 1.6 = −34.23`, so `a = R(1 + 34.23/1.6) = 22.395R`. The bound state solves `K cot(KR) = −κ` with `K² = K₀² − κ²` (inside `sin(Kr)` matched to `e^{−κr}`): `κR = 0.04568`, against `R/a = 0.04465`. So `E_b = −1.0432 × 10⁻³ ħ²/(mR²)`, against `−1/(2a²) = −9.969 × 10⁻⁴`. The 2% offset is the effective-range term, `r_e = 0.982R`.

</details>

**Exercise 6.22.** The neutron–proton scattering lengths are `a_t = 5.42` fm (triplet) and `a_s = −23.7` fm (singlet). Find the low-energy cross section for unpolarized neutrons on protons.

<details><summary>Answer</summary>

Two spin-½ particles form three triplet states and one singlet ([§3.1.2](03-clebsch-gordan.md#312-building-coupled-states-by-hand)). Unpolarized beam and target make the maximally mixed two-spin state of [§1.1.1](01-density-operators.md#111-from-state-vectors-to-density-operators), a uniform deck of four cards, so the triplet is drawn with weight ¾ and the singlet ¼. The force conserves total spin, so the cross sections add with these weights:

    σ = 4π(¾a_t² + ¼a_s²) = π(3a_t² + a_s²) = 20.4 b,

of which the triplet gives only 2.77 b and the singlet 17.65 b. The large negative `a_s`, a singlet that just fails to bind, dominates; the measured 20 b of slow neutrons on hydrogen revealed it.

</details>

**Exercise 6.23.** Find the shallowest square well deeper than the first threshold with zero scattering length. What is `σ` as `k → 0`? Explain with Levinson's theorem.

<details><summary>Answer</summary>

`a = 0` needs `tan(K₀R) = K₀R`: **K₀R = 4.4934**, the number of Example 6.8, between the thresholds `π/2` and `3π/2`, so one s bound state. At `k → 0` the s wave is transparent: Numerov at `kR = 0.001` gives `|a| = 1.4 × 10⁻⁵R`. The closed-form matching there gives `δ₀ = π + 1.667 × 10⁻¹⁰` and `δ₁ = −3.333 × 10⁻¹⁰`, that is `δ₀ − π ≈ (kR)³/6` and `δ₁ ≈ −(kR)³/3` (the p-wave limit of Example 6.20 is `−1/3` when `tan x = x`). Both cross sections go like `k⁴`, and the p wave carries `3(1/3)²/[(1/6)² + 3(1/3)²] = 12/13 = 0.923` of the total, which vanishes as `k → 0`. Levinson puts `δ₀(0)` at `π`: the transparency is an extra half wavelength, not the absence of interaction. Slow electrons cross argon almost freely for the same reason (the Ramsauer–Townsend effect; compare the transmission resonances of the quantum mechanics book, §6.3.2).

</details>

## 6.4 The Hard Sphere and the Classical Limit

The impenetrable sphere has phase shifts in closed form at every energy, and classically a cross section `πa²` at all energies. Quantum mechanics gives `4πa²` at low energy and `2πa²` at high energy, and the second result is the chapter's lesson about the classical limit.

### 6.4.1 Low Energy: Four Times the Geometric Area

A slow particle's wavelength is much longer than the sphere, and it scatters only in the s wave.

#### Hard-Sphere Phase Shifts

The wave function must vanish on the surface, `R_l(a) = 0`. With `R_l ∝ cos δ_l j_l(kr) − sin δ_l y_l(kr)` outside, this gives

    tan δ_l = j_l(ka)/y_l(ka),

the course function `hard_sphere_phase_shifts(ka, l_max)`. For `l = 0`, `j₀ = sin x/x` and `y₀ = −cos x/x`, so `tan δ₀ = −tan(ka)` and `δ₀ = −ka` exactly, at every energy: the s wave is simply pushed out by the radius of the sphere, `sin(kr) → sin(k(r − a))`. For `ka ≪ 1` the small-argument forms of `j_l` and `y_l` give `tan δ_l ≈ −(ka)^{2l+1}/[(2l+1)!!(2l−1)!!]` (Exercise 6.24), the threshold law of [§6.3.3](06-scattering.md#633-low-energy-and-the-scattering-length) with the scattering length `a` equal to the radius. All the phase shifts are negative, as for any repulsion.

**Example 6.24** (Hard-sphere phase shifts). At `ka = 1` the program compares the exact phase shifts with the small-`ka` law:

```text
--- Example 6.24: Hard-sphere phase shifts
tan delta_l = j_l(ka)/y_l(ka) at ka = 1, and the small-ka law -(ka)^(2l+1)/((2l+1)!!(2l-1)!!)
  l = 0:  delta_l = -1.000000e+00   leading term -1.000000e+00
  l = 1:  delta_l = -2.146018e-01   leading term -3.333333e-01
  l = 2:  delta_l = -1.720628e-02   leading term -2.222222e-02
  l = 3:  delta_l = -5.411530e-04   leading term -6.349206e-04
  l = 4:  delta_l = -8.955111e-06   leading term -1.007811e-05
```

`δ₀ = −1` exactly. At `ka = 1` the leading term overestimates the others by 12–55%, yet the steep fall with `l`, a factor of 5 to 60 per step, is already there: even when the wavelength equals the circumference, the sphere is seen almost entirely by `l ≤ 2`.

#### Why 4πa²

With only the s wave, `σ = (4π/k²)sin²(ka) → 4πa²` as `k → 0`. The angular distribution is isotropic, `|f|² → a²`, four times the classical `a²/4` in every direction. The quantum cross section is the full surface area of the sphere, not its silhouette.

In the archery picture of [§6.3.1](06-scattering.md#631-phase-shifts), the s wave occupies a bull's-eye of area `π/k²`, vastly larger than the sphere. The sphere cannot block the bull's-eye; it can only shift its phase by `−ka`. The scattered amplitude is `(S₀ − 1)/(2ik) ≈ −a` in every direction, so `|f|² = a²` per steradian and `4πa²` in all. A long wave diffracts around the sphere so completely that there is no shadow, only an isotropic wave whose strength is fixed by the one length available, `a`. A pebble scatters a deep note the same way, with no acoustic shadow.

**Example 6.25** (Four times the geometric cross section). The program evaluates `|f|²` at three angles and the total cross section at `ka = 0.1` and `ka = 1`:

```text
--- Example 6.25: Four times the geometric cross section
hard sphere at ka = 0.1 and 1: |f|^2/a^2 at 0, 90, 180 degrees (classical a^2/4 = 0.25)
  ka = 0.1:  1.0165  0.9967  0.9770   sigma/(pi a^2) = 3.986816
  ka =   1:  2.0810  0.6698  0.3365   sigma/(pi a^2) = 3.382438
```

At `ka = 0.1` the distribution is isotropic to 4%, the small tilt coming from s–p interference, and `|f(90°)|² = sin²(ka)/(ka)² = 0.9967a²`. At `ka = 1` the p and d waves have arrived, the distribution leans forward by a factor of 6 between 0° and 180°, and the cross section has begun to fall.

#### Exercises

**Exercise 6.24.** Derive `δ₀ = −ka` and the small-`ka` law `tan δ_l ≈ −(ka)^{2l+1}/[(2l+1)!!(2l−1)!!]`. Evaluate `δ₀`, `δ₁` and `σ/(πa²)` at `ka = 0.1`.

<details><summary>Answer</summary>

`tan δ₀ = j₀/y₀ = −tan x`, so `δ₀ = −x = −ka`. For small `x`, `j_l ≈ x^l/(2l+1)!!` and `y_l ≈ −(2l−1)!!/x^{l+1}`, whose ratio is the stated law; for `l = 1` it is `−(ka)³/3`. At `ka = 0.1`: `δ₀ = −0.1`; `δ₁ = −3.3135 × 10⁻⁴` from the exact `j₁ = sin x/x² − cos x/x` and `y₁ = −cos x/x² − sin x/x`, against `−3.3333 × 10⁻⁴` from the leading term; and `σ/(πa²) = [4 sin²(0.1) + 12 sin²δ₁]/0.01 = 3.98682`. The p wave contributes `1.3 × 10⁻⁴` to this sum.

</details>

**Exercise 6.25.** A soft sphere is a repulsive square barrier `V = +ħ²κ₀²/(2m)` for `r < R`. Show that its scattering length is `a = R[1 − tanh(κ₀R)/(κ₀R)]`, evaluate it for `κ₀R = 1, 3, 10`, and check against `radial_phase_shifts`.

<details><summary>Answer</summary>

At zero energy the inside solution is `sinh(κ₀r)` and the outside `c(r − a)`. Matching `u′/u` at `R`: `κ₀ coth(κ₀R) = 1/(R − a)`, so `a = R − tanh(κ₀R)/κ₀`. The same result follows from the attractive formula by `K₀ → iκ₀`, since `tan(ix)/(ix) = tanh x/x`. The values are `0.2384R`, `0.6683R` and `0.9000R`, and Numerov at `kR = 0.001` reproduces all three. As `κ₀ → ∞`, `a → R`: a finite barrier lets the wave leak in and acts smaller than its size.

</details>

### 6.4.2 High Energy: Shadow and Diffraction

When `ka ≫ 1` the wavelength is short, about `ka` partial waves contribute, and one might expect classical mechanics with its `πa²`. The exact answer approaches `2πa²` instead.

#### The Approach to 2πa²

For `l < ka` the phase shifts of a hard sphere are large and vary rapidly with `l`, so `sin²δ_l` averages to ½. The partial waves `l < ka` cover the sphere's disk, and

    σ ≈ (4π/k²) Σ_{l<ka} (2l+1) · ½ = (2π/k²)(ka)² = 2πa².

The same estimate with `sin²δ_l → 1` would give the unitarity limit `4πa²`; the averaging halves it.

**Example 6.26** (From 4πa² to 2πa²). The program sums `partial_wave_cross_section` over `l ≤ ka + 3(ka)^{1/3} + 15` from `ka = 0.01` to 1000. The last column multiplies the excess over `2πa²` by `(ka)^{2/3}`:

```text
--- Example 6.26: From 4 pi a^2 to 2 pi a^2
hard sphere: sigma/(pi a^2) = (4/(ka)^2) sum (2l+1) sin^2 delta_l, l <= ka + 3(ka)^(1/3) + 15
      ka      sigma/(pi a^2)   (sigma/(2 pi a^2) - 1)(ka)^(2/3)
     0.01    3.999867         0.0464
      0.1    3.986816         0.2140
        1    3.382438         0.6912
       10    2.397229         0.9219
      100    2.090949         0.9797
     1000    2.019852         0.9926
```

At `ka = 0.01` the cross section is `4πa²(1 − (ka)²/3)` to eight digits. It falls through `3.38πa²` at `ka = 1` and reaches `2.02πa²` at `ka = 1000`. The last column settles near 1: the excess falls like `(ka)^{−2/3}`. It comes from the edge of the sphere, where grazing rays creep around the surface: a strip about `(ka)^{1/3}` partial waves wide, `a(ka)^{−2/3}` in impact parameter, whose area `2πa · a(ka)^{−2/3}` sets the excess (Nussenzveig 1992). The same `(ka)^{1/3}` is why the sums keep `3(ka)^{1/3}` extra waves.

#### The Forward Peak

At `ka ≫ 1`, `|f(θ)|²` has two parts: the classical `a²/4` over most angles, integrating to `πa²`, and a forward peak of height about `(ka)²a²/4` and width about `1/(ka)`, integrating to another `πa²`.

The peak is the shadow. Behind the sphere the incident wave is absent, and in the language of the scattering state this absence is produced by a scattered wave equal and opposite to the incident wave over the sphere's cross section. By Babinet's principle of optics, a wave cancelling the beam over a disk of radius `a` diffracts exactly as a wave passing through a hole of radius `a`: an Airy pattern, `|f|² = (ka²)²[J₁(kaθ)/(kaθ)]²`, with its first dark ring at `kaθ = 3.8317`, the first zero of `J₁`. Any obstacle, absorbing or reflecting, that removes the beam over an area `A` must also diffract `A`, and so has total cross section `2A` at short wavelength. Optics knows this as the **extinction paradox**.

**Example 6.27** (The forward diffraction peak). At `ka = 30` and `100` the program computes the forward amplitude, checks the optical theorem `Im f(0) = kσ/(4π)`, and locates the first minimum of `|f|²` by a scan and Brent's method:

```text
--- Example 6.27: The forward diffraction peak
hard sphere, a = 1: forward amplitude and the first minimum of |f|^2
     ka     Re f(0)     Im f(0)    (ka/2)(sigma/2 pi a^2)   |f(0)|^2/(ka)^2   first min ka*theta
     30    -2.7804    16.4911         16.4911              0.3108           3.6556
    100    -4.0712    52.2737         52.2737              0.2749           3.7476
  black disk (Fraunhofer): |f(0)|^2 = (ka)^2/4 a^2, first zero at ka*theta = j_1,1 = 3.8317
```

The forward amplitude is nearly imaginary, as a shadow-forming amplitude must be, and its imaginary part is the optical theorem's `kσ/(4π)` exactly. The peak height and the first minimum approach the black-disk values as `ka` grows: `|f(0)|²/(ka)²` falls from 0.311 to 0.275 towards 0.25, and the first minimum moves from 3.66 to 3.75 towards 3.83.

#### What a Detector Counts

The quantum cross section never approaches `πa²`, however short the wavelength: the diffraction peak narrows but never disappears. What approaches the classical answer is what a real detector measures. A detector cannot separate particles deflected by less than its angular resolution from the unscattered beam, so it counts only `θ > θ_d`. Once `θ_d` covers the diffraction peak, `kaθ_d ≫ 1`, the count is `πa²`, and classical mechanics is recovered. The classical limit is a statement about what is measured, not about the wave function. [Chapter 7](07-wkb.md) returns to the semiclassical limit.

**Example 6.28** (What a detector counts). At `ka = 100` the program integrates `|f|²` over `θ > θ_d` with 600-point Gauss–Legendre quadrature, and compares with a black-disk model: the Airy pattern outside the cone, `πa²[J₀(x)² + J₁(x)²]` with `x = kaθ_d`, plus the isotropic classical reflection outside it:

```text
--- Example 6.28: What a detector counts
ka = 100: cross section outside a forward cone theta < theta_d, in units of pi a^2
   ka*theta_d    counted     black disk + reflection: 1 + J0^2 + J1^2 - (1 - cos theta_d)/2
         2        1.4265       1.3826
         5        1.1762       1.1382
        10        1.0923       1.0599
        20        1.0411       1.0224
```

The counted cross section falls toward `πa²` as the excluded cone widens, tracking the model to within 0.05. The remaining difference is the edge excess of Example 6.26, `2πa² × 0.98/(ka)^{2/3} ≈ 0.09πa²` in total at `ka = 100`, part of which lies outside the cone. For 1 MeV neutrons on a nucleus of radius 7 fm, `ka ≈ 1.5` and the peak is broad, so no detector sees `πa²`. For light on a raindrop, `ka ≈ 10⁴`, and the peak hides inside almost any detector's opening.

#### Exercises

**Exercise 6.26.** How wide is the forward diffraction peak, to its first minimum, at `ka = 100` and `ka = 1000`?

<details><summary>Answer</summary>

`θ₁ ≈ 3.8317/(ka)`: 0.0383 rad = 2.20° at `ka = 100`, and 0.220° at `ka = 1000`. The exact minimum at `ka = 100` lies 2% inside this (Example 6.27). A detector with a 1° opening would count `πa²` well at `ka = 1000` but not at `ka = 100`.

</details>

**Exercise 6.27.** Show that the Airy pattern `|f|² = (ka²)²[J₁(kaθ)/(kaθ)]²` integrates to `πa²` over small angles, using `∫₀^X J₁(x)²/x dx = ½[1 − J₀(X)² − J₁(X)²]`.

<details><summary>Answer</summary>

For small angles `dΩ ≈ 2πθ dθ = 2πx dx/(ka)²` with `x = kaθ`. Then `σ_diff = (ka²)²(2π/(ka)²)∫₀^∞ J₁(x)²/x dx = 2πa² · ½ = πa²`. The program checks the integral formula at `X = 50` (both sides 0.493688) and its limit ½. The same formula, `1 − J₀² − J₁²` being the fraction of the peak inside the cone, is the black-disk model of Example 6.28.

</details>

## Further reading

- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Wiley, 1977.
- L. D. Landau and E. M. Lifshitz, *Quantum Mechanics: Non-Relativistic Theory*, 3rd ed., Pergamon Press, 1977.
- J. R. Taylor, *Scattering Theory: The Quantum Theory of Nonrelativistic Collisions*, Wiley, 1972.
- R. G. Newton, *Scattering Theory of Waves and Particles*, 2nd ed., Springer, 1982.
- H. M. Nussenzveig, *Diffraction Effects in Semiclassical Scattering*, Cambridge University Press, 1992.
- E. Rutherford, *The scattering of α and β particles by matter and the structure of the atom*, Philosophical Magazine, 1911.
- M. Born, *Quantenmechanik der Stoßvorgänge*, Zeitschrift für Physik, 1926.
- B. A. Lippmann and J. Schwinger, *Variational principles for scattering processes. I*, Physical Review, 1950.
- H. A. Bethe, *Theory of the effective range in nuclear scattering*, Physical Review, 1949.
