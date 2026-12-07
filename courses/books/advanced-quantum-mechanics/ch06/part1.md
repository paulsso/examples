# Chapter 6 — Scattering Theory in Three Dimensions

Almost everything we know about the structure of matter at small scales was learned by throwing one thing at another and counting what came out at each angle. Rutherford found the nucleus by scattering alpha particles from gold foil. Hofstadter measured the size of the proton by scattering electrons from it. Neutron scattering maps the atoms of crystals and the magnetism of solids, and every particle collider is a scattering experiment on a grand scale. The experimental quantity is always the same: a *cross section*, an effective target area per scatterer, resolved by angle. This chapter shows how quantum mechanics predicts it from a potential, and what the prediction teaches about the potential in turn.

The quantum mechanics book treated scattering in one dimension, where a particle can only be reflected or transmitted (the quantum mechanics book, §6.1–§6.4). In three dimensions the particle can leave in any direction, so the two numbers `R` and `T` become a function of angle, the *scattering amplitude* `f(θ, φ)`. Two complementary ways of computing it carry the chapter. The *Born approximation* treats the potential as a small disturbance and turns the amplitude into a Fourier transform of the potential. It is quick, it gives Rutherford's formula exactly, and it fails in an instructive way when the potential is strong enough to bind. The *partial-wave expansion* sorts the incoming wave by angular momentum. Each angular momentum `l` then scatters independently and is described by one real number, the *phase shift* `δ_l`. Phase shifts are exact, they make probability conservation manifest through the *optical theorem*, and at low energy they reduce the whole interaction to one length, the *scattering length*.

After the chapter you will be able to compute cross sections both ways with the course module `aqm`, judge when the Born approximation can be trusted, read bound states off low-energy scattering data, and explain why a hard sphere has a quantum cross section of `2πa²` at high energy, twice its classical value. The chapter uses the time-independent methods of the quantum mechanics book (radial equation, spherical harmonics) and links to Chapter 4 of this book, whose golden rule is the Born approximation in another guise. Chapter 7 returns to the semiclassical limit that the hard sphere approaches here. Units are `ħ = m = 1` with lengths in units of the range of the potential, except in the nuclear examples, which use MeV and fm. Here `m` always means the reduced mass. The book's program `book/examples/ch06.py` checks every number quoted below, and the notebook `notebooks/ch06-scattering.ipynb` draws the figures described in words.

## 6.1 The Scattering Problem

A scattering experiment has a beam, a target and a detector. This sub chapter turns that picture into a boundary-value problem for the Schrödinger equation, defines the cross section, and rewrites the problem as an integral equation that contains the boundary conditions from the start.

### 6.1.1 Amplitude and Cross Section

The first task is to say what "the solution" of a scattering problem is. Unlike a bound state, a scattering state is not normalizable, and it is specified by its behaviour far away rather than by a quantized energy.

#### The Stationary Scattering State

A real experiment sends wave packets, one particle at a time, from far away. Each packet is wide compared with the target and long compared with the wavelength, so near the target it looks like a plane wave of definite momentum `ħk`. The quantum mechanics book used the same reasoning in one dimension (the quantum mechanics book, §6.1.1): a packet can be built from stationary states, and as long as the packet is spread narrowly in energy, the stationary state at the central energy answers every question about probabilities.

So we look for a solution of the time-independent equation at energy `E = ħ²k²/(2m)` that contains an incident plane wave travelling along `z` plus whatever the target sends out. Far from the target the potential has died away, the scattered wave obeys the free equation, and it must travel *outwards*. The free outgoing solutions at large `r` are spherical waves `e^{ikr}/r` with an angle-dependent strength. The scattering state therefore has the asymptotic form

    ψ⁺(r) → e^{ikz} + f(θ, φ) e^{ikr}/r,      r → ∞.

The superscript `+` marks the outgoing boundary condition. The function `f(θ, φ)` is the **scattering amplitude**. It has the dimension of a length, because `e^{ikz}` is dimensionless and `e^{ikr}/r` is an inverse length. The form holds for potentials that fall faster than `1/r`. The Coulomb potential falls so slowly that even the far waves keep a logarithmic phase distortion. Sub chapter 6.2 recovers the Coulomb cross section as the limit of a screened potential, which is how real atoms behave anyway.

Why `1/r`? Picture a stone dropped into a pond, seen from above: the ring spreads and its height falls so that the energy in the ring stays the same. In three dimensions the wave spreads over a sphere of area `4πr²`. If the same probability per second crosses every sphere, then `|ψ_sc|² r²` must be constant, and the amplitude must fall like `1/r`.

**Example 6.1** (An outgoing spherical wave carries constant flux). The probability current is `j = (ħ/m) Im(ψ*∇ψ)` (the quantum mechanics book, §2.4.1). For `ψ_sc = f e^{ikr}/r` its radial component is `j_r = (ħk/m)|f|²/r²` plus a term of order `1/r³` that is purely real inside the `Im` and drops out. The program differentiates `ψ_sc` numerically at three radii, for an arbitrary complex `f`:

```text
--- Example 6.1: An outgoing spherical wave carries constant flux
psi_sc = f e^(ikr)/r with f = 0.3-0.2i, k = 2: (hbar = m = 1)
      r      radial current j_r     r^2 j_r     k|f|^2
       1    2.600000e-01        0.260000    0.260000
      10    2.600000e-03        0.260000    0.260000
     100    2.600000e-05        0.260000    0.260000
```

The current falls by a factor of 100 for every factor of 10 in `r`, while `r²j_r` stays at `k|f|² = 2 × 0.13`. The flux into a fixed solid angle is the same at every distance, so a detector can be placed anywhere far away.

#### Flux and the Differential Cross Section

A detector at angle `(θ, φ)` with a small aperture of area `dA` at distance `r` subtends the solid angle `dΩ = dA/r²`. It counts scattered particles at the rate `j_r dA = (ħk/m)|f|² dΩ`. The incident plane wave `e^{ikz}` carries the current `ħk/m` per unit area. The ratio of the two is an area, the area of incident beam whose particles end up in `dΩ`:

    dσ/dΩ = (scattered rate into dΩ)/(incident flux × dΩ) = |f(θ, φ)|².

This is the **differential cross section**. Its integral over all directions, `σ = ∫|f|² dΩ`, is the **total cross section**: the area of beam the target removes. A practical unit in nuclear physics is the barn, `1 b = 10⁻²⁸ m² = 100 fm²`.

The derivation hides one subtlety. At the detector the full wave is `e^{ikz} + f e^{ikr}/r`, and the current of a sum contains cross terms. Away from the forward direction they oscillate rapidly with angle and average to zero over any real aperture. Real detectors also sit outside the beam. In the forward direction, though, the cross term is the whole story: it is how the target casts a shadow, and Section 6.3.2 shows that it fixes the total cross section.

The cross section is like the rate at which raindrops hit an umbrella: the number per second is the rain's flux times the umbrella's area. A cross section is the "umbrella area" the target presents to the beam, sliced by the direction into which each drop is deflected.

**Example 6.2** (The classical hard sphere). Classically each particle has an *impact parameter* `b`, its sideways distance from the axis through the target. If the deflection angle depends only on `b`, the particles in the ring between `b` and `b + db` (area `2πb db`) go into the cone between `θ` and `θ + dθ` (solid angle `2π sin θ dθ`), so

    dσ/dΩ = (b/sin θ) |db/dθ|.

For an impenetrable sphere of radius `a`, a ray hitting at impact parameter `b` reflects off a surface whose normal makes the angle `α` with the axis, `sin α = b/a`, and leaves at `θ = π − 2α`. Thus `b = a cos(θ/2)`. The program evaluates the formula with a numerical derivative:

```text
--- Example 6.2: The classical hard sphere
b(theta) = a cos(theta/2); dsigma/dOmega = (b/sin theta)|db/dtheta|, a = 1:
  theta (deg):   17.2    53.6    90.0   126.4   162.8
  dsigma/dOmega: 0.2500  0.2500  0.2500  0.2500  0.2500
  sigma = int (a^2/4) dOmega = 3.141593 = pi a^2 x 1.000000
```

A classical hard sphere scatters isotropically, `dσ/dΩ = a²/4`, and its total cross section is its silhouette, `πa²`. Sub chapter 6.4 computes the same sphere quantum mechanically and finds `4πa²` at low energy and `2πa²` at high energy: never `πa²`.

#### Two Bodies Become One

A real collision has two moving bodies. As for the hydrogen atom (the quantum mechanics book, §10.3.1), the centre of mass separates. It moves freely and the relative coordinate obeys a one-body equation with the **reduced mass** `m = m₁m₂/(m₁ + m₂)`. Everything in this chapter is computed in the centre-of-mass frame, with `E` the kinetic energy of the relative motion. A target at rest in the laboratory receives part of the beam energy as recoil: for a projectile of mass `m₁` and laboratory energy `E_lab` on a target of mass `m₂`, the centre-of-mass energy is `E = E_lab m₂/(m₁ + m₂)`. Angles transform too, but for a heavy target the change is small.

**Example 6.3** (Reduced mass and centre-of-mass energy). For alpha particles on gold the target is 49 times heavier; for neutrons on protons the two masses are almost equal:

```text
--- Example 6.3: Reduced mass and centre-of-mass energy
alpha (m = 3727.4 MeV) on gold-197 (M = 183473.2 MeV):
  reduced mass 3653.2 MeV = 0.9801 m_alpha
  E_lab = 5 MeV -> E_cm = E_lab M/(m + M) = 4.9004 MeV
neutron on proton: reduced mass 469.459 MeV; E_cm = E_lab/2 to 3.4e-04
```

For gold the corrections are 2%, and the classic treatment of alpha scattering (Section 6.2.2) ignores them by treating the nucleus as fixed. For neutron–proton scattering they are a factor of two and cannot be ignored. The masses are energies `mc²`, the natural unit in nuclear physics.

#### Exercises

**Exercise 6.1.** Derive `b = a cos(θ/2)` for the hard sphere from the law of reflection, and show that the classical cross section of any target that deflects every particle with `b < a` and none with `b > a` is `πa²`, whatever the angular distribution.

<details><summary>Answer</summary>

At impact the surface normal points along the radius, at angle `α` from the beam axis with `sin α = b/a`. Reflection reverses the normal component of the velocity, turning the direction by `π − 2α`, so `θ = π − 2α` and `b = a sin α = a sin(π/2 − θ/2) = a cos(θ/2)`. Then `db/dθ = −(a/2) sin(θ/2)`, and `(b/sin θ)|db/dθ| = a cos(θ/2)(a/2) sin(θ/2)/(2 sin(θ/2) cos(θ/2)) = a²/4`. For the second part, `σ = ∫(dσ/dΩ)dΩ` counts every particle once, and the particles that are deflected are exactly those in the disk `b < a`, of area `πa²`.

</details>

**Exercise 6.2.** In a repulsive Coulomb field `V = Z₁Z₂e²/r`, the classical orbit is a hyperbola with `b = (d/2) cot(θ/2)`, where `d = Z₁Z₂e²/E` is the head-on distance of closest approach. Derive Rutherford's formula `dσ/dΩ = (d/4)²/sin⁴(θ/2)`.

<details><summary>Answer</summary>

`db/dθ = −(d/4)/sin²(θ/2)`. Then `(b/sin θ)|db/dθ| = (d/2)(cos(θ/2)/sin(θ/2)) (d/4)/(sin²(θ/2) · 2 sin(θ/2) cos(θ/2)) = (d/4)²/sin⁴(θ/2)`. With `d/4 = Z₁Z₂e²/(4E)` this is Rutherford's formula. The program checks it numerically at `d = 2`, `θ = 1`: both sides equal 4.732116. Section 6.2.2 obtains the same formula quantum mechanically.

</details>

**Exercise 6.3.** Neutrons of 1 MeV in the laboratory hit protons and, separately, carbon-12 nuclei. Find the centre-of-mass energy in each case.

<details><summary>Answer</summary>

`E = E_lab m₂/(m₁ + m₂)`. For protons, `m_p/(m_n + m_p) = 0.4997`, so `E = 0.4997 MeV`: half the energy goes into moving the centre of mass. For carbon, with a mass ratio close to 12, `E = (12/13) MeV = 0.9231 MeV`. The heavier the target, the closer the two frames.

</details>

### 6.1.2 The Lippmann–Schwinger Equation

The Schrödinger equation plus an outgoing boundary condition can be packed into one integral equation. The integral form is the starting point of the Born approximation and the clearest way to see what "scattering" does to a wave.

#### The Outgoing Green's Function

Split the Hamiltonian as `H = H₀ + V`, with `H₀ = p²/(2m)` the free part. The Schrödinger equation `(E − H₀)ψ = Vψ` looks like the free equation with a source `Vψ`. A source problem is solved with a **Green's function**, the response to a point source. We need `G₀(r, r′)` with

    (E − H₀) G₀(r, r′) = δ³(r − r′),   i.e.   (∇² + k²) G₀ = (2m/ħ²) δ³(r − r′).

Away from `r′` the function solves the free Helmholtz equation, and for a spherically symmetric response the two solutions are `e^{±ik|r−r′|}/|r − r′|`. Near `r′` both behave like `1/|r − r′|`, and since `∇²(1/r) = −4πδ³(r)`, the coefficient is fixed at `−(m/2πħ²)`. The sign of the exponent is our choice, and it is the boundary condition. Choosing `e^{+ik|r−r′|}` makes every point source radiate outwards:

    G₀⁺(r, r′) = −(m/2πħ²) e^{ik|r−r′|}/|r − r′|.

The same object arises formally as `G₀⁺ = lim_{ε→0⁺} (E − H₀ + iε)⁻¹`. The small positive imaginary part makes a wave packet built from the solution vanish in the remote past. It is the stationary trace of "nothing scattered before the beam arrived", and it is the same `+iε` that appeared with the golden rule in Chapter 4. The scattering state then satisfies the **Lippmann–Schwinger equation** (Lippmann and Schwinger 1950):

    ψ⁺ = φ_k + G₀⁺ V ψ⁺,      φ_k = e^{ik·r}.

Apply `E − H₀` to both sides: `φ_k` gives zero and `G₀⁺` gives the delta function, so the Schrödinger equation is recovered. The boundary condition is built in because every term on the right other than the plane wave radiates outwards.

**Example 6.4** (The outgoing Green's function). With `ħ = m = 1`, `G₀⁺ = 2g` where `g = −e^{ikr}/(4πr)` solves `(∇² + k²)g = δ³(r)`. Two properties define `g`: it solves the Helmholtz equation for `r > 0`, and the flux of `∇g` through a small sphere around the origin is 1 (Gauss's theorem applied to the delta function). The program checks the first with a second difference of `u = rg`, using `∇²g = u″/r`, and the second at two small radii:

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

The residuals are the `h²` error of the second difference. The flux tends to 1 as `1 + (kr)²/2`: close to the source the `e^{ikr}` hardly varies and `g` is the Coulomb potential of a unit charge.

#### The Amplitude from the Far Field

To read off `f`, look at `r` far outside the potential. In the integral `∫G₀⁺(r, r′)V(r′)ψ⁺(r′)d³r′`, only `r′` inside the range of `V` contributes, so `r′ ≪ r`. Expand the distance:

    |r − r′| = √(r² − 2r·r′ + r′²) ≈ r − r̂·r′ + O(r′²/r).

In the denominator the correction is negligible. In the phase it is not, because it is multiplied by `k`. Writing `k′ = k r̂` for the wave vector pointing at the detector,

    e^{ik|r−r′|}/|r − r′| ≈ (e^{ikr}/r) e^{−ik′·r′}.

Comparing with `ψ⁺ → e^{ikz} + f e^{ikr}/r` gives the exact formula

    f(k′, k) = −(m/2πħ²) ∫ e^{−ik′·r′} V(r′) ψ⁺(r′) d³r′ = −(m/2πħ²)(2π)³ ⟨k′|V|ψ⁺⟩,

the second form with plane waves normalized as `⟨r|k⟩ = (2π)^{−3/2}e^{ik·r}`. The amplitude is the overlap of "what the potential does to the true wave" with a plane wave heading for the detector. Nothing has been approximated yet: `f` is exact if `ψ⁺` is.

The step `|r − r′| ≈ r − r̂·r′` is the **Fraunhofer** or far-field approximation of optics. A diffraction pattern on a screen is sharp only when the screen is far enough away that light from different points of the aperture arrives with phases linear in position. The dropped term is `kr′²/(2r)` in the phase, so the condition is `r ≫ kR²` for a target of size `R`.

**Example 6.5** (The far-field approximation). The program compares the exact spherical wave from a source displaced by `r′ = 1` with its far-field form, at a detector perpendicular to the displacement, where the linear term vanishes and the quadratic one is all that remains:

```text
--- Example 6.5: The far-field approximation
|r - r'| -> r - r_hat.r' : relative error of e^{ik|r-r'|}/|r-r'|, r' = 1 along z, r along x, k = 1
        r       error       k r'^2/(2r)
       10    4.9993e-02    5.0000e-02
      100    5.0000e-03    5.0000e-03
     1000    5.0000e-04    5.0000e-04
    10000    5.0000e-05    5.0000e-05
```

The error is the dropped phase `kr′²/(2r)` to four digits. A detector in a nuclear experiment, `10¹⁴` fm from a nucleus, makes it utterly negligible (Exercise 6.5).

#### The Integral Equation as Multiple Scattering

Substitute the Lippmann–Schwinger equation into itself:

    ψ⁺ = φ_k + G₀⁺Vφ_k + G₀⁺VG₀⁺Vφ_k + ⋯.

Read from right to left, each term is a story. The plane wave scatters once off the potential and propagates outwards. Or it scatters, propagates, and scatters again. And so on. The expansion is the **Born series**, and it is the quantum version of the echoes in a concert hall: what reaches a listener is the direct sound plus one reflection, plus two reflections, each weaker than the last if the walls absorb enough. The first term after the plane wave is the *first Born approximation*, the subject of Sub chapter 6.2.

A geometric series converges when its ratio is smaller than 1 in size. The "ratio" here is the operator `G₀⁺V`, and the series converges when the largest eigenvalue of `G₀⁺V` in size, its *spectral radius*, is below 1. A bound state is precisely a solution of `ψ = G₀Vψ` with no incident wave, at negative energy. So when an attractive potential is strong enough to bind, `G₀⁺V` has an eigenvalue of size above 1 near zero energy, and the Born series must diverge there.

**Example 6.6** (The Born series as repeated scattering). For a spherically symmetric potential and `l = 0` the equation becomes one-dimensional. With `u(r) = rψ(r)`, the radial Green's function is `−(1/k) sin(kr_<) e^{ikr_>}`, where `r_<` and `r_>` are the smaller and larger of `r` and `r′`, and

    u(r) = sin kr + ∫₀^∞ G(r, r′) 2V(r′) u(r′) dr′,      u → sin kr + e^{ikr} T,      T = e^{iδ₀} sin δ₀.

The last form anticipates Section 6.3.1: `T` is the s-wave amplitude times `k`. The program discretizes the integral with the trapezoid rule, solves the linear system `(1 − K)u = sin kr` exactly, compares the result with the Numerov phase shift of the course function `radial_phase_shifts`, and sums the Born series term by term. The potential is the attractive **Yukawa potential** `V = g e^{−r}/r` that Sub chapter 6.2 introduces:

```text
--- Example 6.6: The Born series as repeated scattering
l = 0 Lippmann-Schwinger equation for V = g e^{-r}/r (trapezoid, 800 points on (0, 25]):
     g     k    spectral radius   T exact (linear solve)   Numerov e^{i d}sin d    |error| of Born sums n = 1, 2, 4, 8
   -0.1    1     0.0715        0.0830+0.0069i         0.0830+0.0069i      8.9e-02  6.8e-03  3.6e-05  9.5e-10
   -1.0    1     0.7153        0.4090+0.7877i         0.4086+0.7881i      9.9e-01  7.9e-01  4.2e-01  1.1e-01
   -1.0    3     0.3117        0.4775+0.3518i         0.4777+0.3525i      6.3e-01  2.8e-01  3.5e-02  3.6e-04
   -1.0  0.1     1.1778        -0.4932+0.4178i         -0.4930+0.4169i      1.2e+00  1.5e+00  2.1e+00  4.0e+00
```

Three lessons sit in the table. First, the integral equation and the differential equation agree to the accuracy of the crude 800-point grid: they are the same physics. Second, the error of the partial Born sums falls by a factor of about the spectral radius per term, 0.07 for the weak potential and 0.72 for the strong one at `k = 1`. Third, at `g = −1` and `k = 0.1` the radius exceeds 1 and the series diverges, even though the exact answer is perfectly finite. Section 6.2.3 shows that this potential has a bound state. Raising the energy to `k = 3` tames the series again: a fast particle spends less time in the potential, and each echo is weaker.

#### Exercises

**Exercise 6.4.** The function `G₀⁻ = −(m/2πħ²) e^{−ik|r−r′|}/|r − r′|` also solves the Green's-function equation. What scattering state does it produce, and why is it not the one an experiment prepares?

<details><summary>Answer</summary>

`ψ⁻ = φ_k + G₀⁻Vψ⁻` behaves as `e^{ikz} + f′e^{−ikr}/r`: a plane wave plus a spherical wave converging *onto* the target. In time, it describes a wave coming in from all directions that conspires to leave as a pure plane wave. An accelerator cannot prepare such a state. It is the time reverse of `ψ⁺` (Chapter 2's antiunitary time reversal maps outgoing onto incoming waves), and it is still useful: the exact amplitude can also be written with `ψ⁻` in the bra, `f ∝ ⟨ψ⁻_{k′}|V|φ_k⟩`.

</details>

**Exercise 6.5.** A nucleus of radius `R = 7` fm is probed with `k = 1` fm⁻¹ and observed by a detector 10 cm away. How large is the phase neglected in the far-field approximation?

<details><summary>Answer</summary>

`kR²/(2r) = 1 × 49/(2 × 10¹⁴) = 2.45 × 10⁻¹³` radians, since 10 cm is `10¹⁴` fm. The far-field form is exact for all practical purposes. The condition `r ≫ kR²` only bites in optics and acoustics, where apertures are many wavelengths wide.

</details>

**Exercise 6.6.** Use Example 6.6 to estimate how wrong the first Born approximation is for the s wave of the Yukawa potential at `k = 1`, for `g = −0.1` and `g = −1`. Relate the answer to the spectral radius.

<details><summary>Answer</summary>

The relative error of the first term is 0.089 at `g = −0.1` and 0.993 at `g = −1`. In a geometric series the first neglected term is about the spectral radius times the first, so the first Born term errs by roughly the radius: 0.07 and 0.72. The actual errors are somewhat larger because the next terms also add up, and at `g = −1` the series converges so slowly that the first term is barely an estimate at all. Born is a weak-coupling approximation, and `g = −1` is not weak.

</details>
