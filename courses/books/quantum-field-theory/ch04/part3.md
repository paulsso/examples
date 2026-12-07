## 4.3 Green's Functions and the iε

The correlator and the commutator are properties of the vacuum. A propagator is a tool: the response of the field to a point source, from which the response to any source follows by superposition. This sub chapter shows that the Klein–Gordon equation alone does not fix that response, that the missing information is a boundary condition in time, and that Feynman's `iε` is the boundary condition quantum field theory needs.

### 4.3.1 A Green's Function Needs a Boundary Condition

A Green's function of the Klein–Gordon operator satisfies

    (□ + m²) G(x) = −iδ⁴(x).

The factor `−i` is a convention that makes `G` a vacuum expectation value without extra factors. Because the operator has constant coefficients, a Fourier transform turns it into multiplication: with `G(x) = ∫ d⁴p/(2π)⁴ e^{−ip·x} G̃(p)` and `□e^{−ip·x} = −p² e^{−ip·x}`,

    G̃(p) = i/(p² − m²) = i/((p⁰)² − E_p² ).

#### Poles on the Integration Path

Do the `p⁰` integral first. Each spatial momentum `p` gives an oscillator of frequency `ω = E_p`, and

    G(x) = ∫ d³p/(2π)³ e^{ip·x} G_{E_p}(t),     G_ω(t) = ∫ dk₀/(2π) e^{−ik₀t} i/(k₀² − ω²).

The integrand has poles at `k₀ = ±ω`, right on the path of integration, and the integral is undefined until we say how to pass them. This is not a technicality. The Green's function equation fixes `G` only up to solutions of the free equation, which can be added at will, and the choice of route around the poles is a choice of which free solution to add. Physically, it is a boundary condition in time: does the response come after the source, before it, or some mixture?

Every choice obeys the same equation, so near `t = 0` every choice looks the same. For one mode the equation reads `(d²/dt² + ω²)G = −iδ(t)`: `G` is continuous, and its slope jumps by `−i` at `t = 0`. Away from `t = 0` it solves the free equation. A plucked string behaves the same way: the pluck fixes the kink at the plucking point, and the boundary conditions at the ends decide everything else.

**Example 4.17** (Three Green's functions, one jump). `qft.mode_propagator` gives the three standard choices in closed form, derived in [§4.3.2](#432-retarded-feynman-and-advanced). The program measures the jump of `dG/dt` across `t = 0` by one-sided differences, and the residual of the free equation at `t = 1.3`:

```text
--- Example 4.17: Three Green's functions, one jump
one mode, omega = 1, eps -> 0: jump of dG/dt across t = 0, and (d^2/dt^2 + omega^2) G at t = 1.3
  feynman   jump = +0.00000 -1.00000i   residual at t = 1.3: 4.2e-08
  retarded  jump = +0.00000 -1.00000i   residual at t = 1.3: 8.0e-08
  advanced  jump = +0.00000 -1.00000i   residual at t = 1.3: 0.0e+00
```

All three have the jump `−i` and solve the free equation elsewhere (the residuals are the error of the second difference; the advanced function is identically zero at `t > 0`). They are three different solutions of one equation.

#### Differences Are Free Solutions

If two functions satisfy the same inhomogeneous equation, their difference satisfies the homogeneous one. The differences of the three Green's functions are the two functions we already know:

    G_R − G_A = ⟨0|[x(t), x(0)]|0⟩ = −i sin(ωt)/ω,     G_F − G_R = ⟨0|x(0)x(t)|0⟩ = e^{iωt}/(2ω).

The commutator and the correlator, the two vacuum functions of the previous sub chapters, are exactly the free solutions that convert one boundary condition into another.

**Example 4.18** (Differences are free solutions). At `t = ±2`, from the closed forms with `ε → 0`:

```text
--- Example 4.18: Differences are free solutions
    t     G_R - G_A          -i sin(t)          G_F - G_R          e^{+it}/2
  -2.0   +0.00000 +0.90930i   +0.00000 +0.90930i   -0.20807 -0.45465i   -0.20807 -0.45465i
  +2.0   +0.00000 -0.90930i   +0.00000 -0.90930i   -0.20807 +0.45465i   -0.20807 +0.45465i
```

Both differences are smooth across `t = 0` and valid at all times, as free solutions must be.

#### At Zero Frequency: the Yukawa Potential

The advanced quantum mechanics book, §6.1.2, met the same ambiguity in scattering theory: `(∇² + k²)G = δ³` has the outgoing solution `e^{ik|r−r′|}/|r − r′|` and the incoming one `e^{−ik|r−r′|}/|r − r′|`, and the choice was made by `E + iε`, "nothing was scattered before the beam arrived". The Klein–Gordon propagator contains that problem: at fixed energy transfer `p⁰` it is a static Green's function. When `p⁰ = 0` there are no poles on the real `|p|` axis at all, since `p² − m² = −(p² + m²) < 0`, and no prescription is needed:

    ∫ d³p/(2π)³ e^{ip·x}/(p² + m²) = e^{−mr}/(4πr).

This is the Yukawa potential, the static field of a point source of a massive field, and the reason an exchanged particle of mass `m` produces a force of range `1/m`. It is the three-dimensional analogue of `D(r)`; the extra factor `1/E_p` in `D` is what turns `e^{−mr}/r` into `K₁(mr)/r`.

**Example 4.19** (At zero frequency: the Yukawa potential). The program evaluates the radial Fourier integral `(1/(2π²r))∫₀^∞ p sin(pr)/(p² + m²) dp` with QUADPACK's Fourier quadrature:

```text
--- Example 4.19: At zero frequency: the Yukawa potential
int d3p/(2 pi)^3 e^{ip.x}/(p^2 + m^2), by Fourier quadrature, against e^{-mr}/(4 pi r):
  r = 0.5:  numeric 0.09653235   e^(-mr)/(4 pi r) 0.09653235
  r = 1.0:  numeric 0.02927492   e^(-mr)/(4 pi r) 0.02927492
  r = 2.0:  numeric 0.00538482   e^(-mr)/(4 pi r) 0.00538482
```

The integrand decays only like `1/p`, so this is another integral that converges only thanks to its oscillation, and the Fourier-weighted routine is the right tool. Exchanging a massive quantum between two sources produces exactly this potential, which is Yukawa's explanation of the range of the nuclear force (Chapter 1).

#### Exercises

**Exercise 4.19.** Derive `D_F(x) = θ(x⁰)D(x) + θ(−x⁰)D(−x)` by closing the `k₀` contour of `i/(k₀² − E_p² + iε)`, and show that `(□ + m²)D_F = −iδ⁴(x)`.

<details><summary>Answer</summary>

The poles are at `k₀ = ±(E_p − iε′)`. For `t > 0`, close below (where `e^{−ik₀t}` decays) and pick up `−2πi` times the residue at `k₀ = E_p − iε′`, which gives `e^{−iE_p t}/(2E_p)`. For `t < 0`, close above and pick up the pole at `−E_p`, which gives `e^{iE_p t}/(2E_p)`. With `∫ d³p/(2π)³ e^{ip·x}` (and `p → −p` in the second term) these are `D(x)` and `D(−x)`. Acting with `∂_t²` on the θ-functions produces `δ(t)∂_t(D(x) − D(−x))` plus a `δ′(t)` term multiplying `D(x) − D(−x)`, which vanishes at `t = 0`; together they leave `δ(t)` times the jump of `∂_t D_F`, which is `−i∫ d³p e^{ip·x}/(2π)³ = −iδ³(x)` (Exercise 4.10). So `(□ + m²)D_F = −iδ⁴(x)`.

</details>

**Exercise 4.20.** Show that the outgoing Green's function of scattering theory, `(E − H₀ + iε)⁻¹`, is the Fourier transform of a retarded propagator: `∫ dE/(2π) e^{−iEt} i/(E − H₀ + iε) = θ(t) e^{−iH₀t}`.

<details><summary>Answer</summary>

The pole at `E = H₀ − iε` lies below the real axis. For `t > 0`, close below: `(−2πi/2π) · i e^{−iH₀t} = e^{−iH₀t}`. For `t < 0`, close above, where there is no pole: 0. The `+iε` of stationary scattering theory is the statement that the evolution runs forward from the moment the beam is switched on.

</details>

**Exercise 4.21.** At what distance is the Yukawa potential half the Coulomb potential `1/(4πr)` of a massless field? Evaluate it for pion exchange.

<details><summary>Answer</summary>

`e^{−mr} = 1/2` at `r = ln 2/m = 0.693/m`. With `1/m_π = 1.414 fm`, this is 0.980 fm: beyond about a femtometre, pion exchange falls off much faster than electromagnetism.

</details>

### 4.3.2 Retarded, Feynman and Advanced

Three routes around the two poles are worth names. Each gives a function with a clear meaning in terms of the operators of the previous sub chapters.

#### The Retarded Propagator

Push both poles below the real axis, replacing `k₀` by `k₀ + iε`: `G̃_R = i/((k₀ + iε)² − ω²)`, with poles at `±ω − iε`. For `t < 0`, close the contour above, where `e^{−ik₀t}` decays; it encloses nothing, and `G_R = 0`. For `t > 0`, close below and collect both residues:

    G_R(t) = −i θ(t) sin(ωt)/ω  =  θ(t) ⟨0|[x(t), x(0)]|0⟩.

For the field, `D_R(x) = θ(x⁰)⟨0|[φ(x), φ(0)]|0⟩`. It vanishes for `t < 0` and, by microcausality, outside the light cone. It is the causal response to a source: if `(□ + m²)φ = J`, then `φ = φ₀ + i∫ d⁴y D_R(x − y) J(y)` responds only inside the future cone of the source. A bell rings only after it is struck.

**Example 4.20** (Retarded = θ(t) times the commutator). The program builds the commutator from the finite-difference oscillator, multiplies by `θ(t)`, and compares with the closed form:

```text
--- Example 4.20: Retarded = theta(t) times the commutator
oscillator, omega = 1: theta(t) <0|[x(t), x(0)]|0> from the grid, against mode_propagator(kind='retarded', eps=0)
  t = -1.0: grid +0.00000 +0.00000i   closed form +0.00000 +0.00000i
  t = +1.0: grid +0.00000 -0.84140i   closed form +0.00000 -0.84147i
  t = +2.0: grid +0.00000 -0.90929i   closed form +0.00000 -0.90930i
```

The retarded propagator is a commutator, a c-number, so it is the same classical response function as for a classical oscillator: `i G_R(t) = sin(ωt)/ω` is the displacement after a unit kick.

#### The Feynman Propagator

Feynman's choice is to add `iε` to `k₀² − ω²` itself: `G̃_F = i/(k₀² − ω² + iε)`. The poles move to `k₀ = ±ω′`, `ω′ = √(ω² − iε) ≈ ω − iε/(2ω)`: the positive pole moves *below* the axis and the negative pole moves *above* it. For `t > 0` close below and pick up `+ω′`; for `t < 0` close above and pick up `−ω′`:

    G_F(t) = e^{−iω|t|}/(2ω) = θ(t)⟨0|x(t)x(0)|0⟩ + θ(−t)⟨0|x(0)x(t)|0⟩ = ⟨0|T x(t)x(0)|0⟩.

`T` is the *time-ordering* symbol: it puts the later operator on the left. For the field,

    D_F(x) = ∫ d⁴p/(2π)⁴ i e^{−ip·x}/(p² − m² + iε) = θ(x⁰)D(x) + θ(−x⁰)D(−x) = ⟨0|T φ(x)φ(0)|0⟩.

This is the propagator of every Feynman diagram (Chapter 5), because perturbation theory produces time-ordered products of fields. Unlike `D_R`, it does not vanish outside the light cone: there it equals `D`, which is harmless for the reasons of [§4.1.3](#413-where-it-fails-the-amplitude-outside-the-light-cone).

**Example 4.21** (Feynman = the time-ordered product). The grid oscillator gives `⟨0|T x(t)x(0)|0⟩` at `t = ±2`; for `t < 0` the time ordering puts `x(0)` on the left, and `⟨0|x(0)x(t)|0⟩ = ⟨0|x(|t|)x(0)|0⟩` by time translation:

```text
--- Example 4.21: Feynman = the time-ordered product
oscillator, omega = 1: <0|T x(t) x(0)|0> from the grid, against e^{-i omega |t|}/(2 omega)
  t = -2.0: grid -0.20802 -0.45465i   e^(-2i)/2 -0.20807 -0.45465i
  t = +2.0: grid -0.20802 -0.45465i   e^(-2i)/2 -0.20807 -0.45465i
```

The function is even in `t`: time ordering has made the result depend only on how long the quantum travelled, not on which way.

#### The Advanced Propagator and the Half-and-Half

Push both poles above the axis and the mirror image follows: `G_A(t) = +iθ(−t) sin(ωt)/ω`, nonzero only *before* the source acts. It is the solution that converges onto a sink, a ripple that runs inward and vanishes into the stone at the moment it is dropped. It is legitimate mathematics and useless as a description of an experiment.

A fourth choice is the *principal value*, the symmetric average of passing above and below. It gives `(G_R + G_A)/2 = −i sin(ω|t|)/(2ω)`, half retarded and half advanced; Wheeler and Feynman tried to build electrodynamics on it. It is even in `t`, like `G_F`, but it is purely imaginary: it equals `i Im G_F`. The real part of `G_F`, `cos(ωt)/(2ω)`, is what the principal value lacks. It is half the vacuum expectation value of the anticommutator, `⟨0|{x(t), x(0)}|0⟩/2`: the part of `D` that the commutator does not see.

**Example 4.22** (Advanced, and the half-and-half).

```text
--- Example 4.22: Advanced, and the half-and-half
    t     G_A               (G_R + G_A)/2     -i sin(|t|)/2     i Im G_F
  -2.0   +0.00000 -0.90930i   +0.00000 -0.45465i   +0.00000 -0.45465i   +0.00000 -0.45465i
  +2.0   +0.00000 +0.00000i   +0.00000 -0.45465i   +0.00000 -0.45465i   +0.00000 -0.45465i
```

| Prescription | poles | lives at | equals |
|---|---|---|---|
| retarded | both below | `t > 0` | `θ(t)⟨[x(t), x(0)]⟩` |
| advanced | both above | `t < 0` | `−θ(−t)⟨[x(t), x(0)]⟩` |
| Feynman | `+ω` below, `−ω` above | all `t`, even | `⟨T x(t)x(0)⟩` |
| principal value | on the axis, averaged | all `t`, even | `(G_R + G_A)/2 = i Im G_F` |

#### Exercises

**Exercise 4.22.** Show that `G_A(t) = G_R(−t)` and `G_F(t) = G_F(−t)` for one mode, and say what each statement means physically.

<details><summary>Answer</summary>

From the closed forms, `G_R(−t) = −iθ(−t) sin(−ωt)/ω = iθ(−t) sin(ωt)/ω = G_A(t)`: the advanced function is the retarded one run backwards. `G_F` depends only on `|t|`: time ordering makes the amplitude depend on the elapsed time, whichever operator came first.

</details>

**Exercise 4.23.** Which of `D_R` and `D_F` vanish at the spacelike point `(1, 2)`? Give the values.

<details><summary>Answer</summary>

`D_R(1, 2) = θ(1)⟨[φ, φ]⟩ = 0` by microcausality. `D_F(1, 2) = D(1, 2) = 2.929840 × 10⁻³` (Example 4.6), not zero. The Feynman propagator is not a causal response function; it is an amplitude, and its spacelike tail cancels in physical quantities in the same way as in the commutator.

</details>

**Exercise 4.24.** A classical unit-mass oscillator is driven by a force `f(t)`. Show that `x(t) = i∫ G_R(t − s) f(s) ds` solves `ẍ + ω²x = f` and is the familiar `∫_{−∞}^{t} sin(ω(t − s))/ω f(s) ds`.

<details><summary>Answer</summary>

`(d²/dt² + ω²) i G_R(t − s) = i(−i)δ(t − s) = δ(t − s)`, so `x` solves the equation. Substituting `G_R = −iθ(t − s) sin(ω(t − s))/ω` gives `i(−i) = 1` times the stated integral, which runs only over past times. The quantum retarded propagator is the classical response function.

</details>

### 4.3.3 Feynman's Reading and the Vacuum

Why should quantum field theory prefer Feynman's choice? Two answers: it is the one that treats particles and antiparticles symmetrically, and it is the one that selects the vacuum.

#### Antiparticles Forward in Time

Read `D_F` mode by mode. For `t > 0` it contains only positive frequencies, `e^{−iE_p t}`, propagating forward. For `t < 0` it contains only `e^{+iE_p t}`: negative frequencies, propagating backward in time. Feynman (1949) read a negative-energy solution going backward in time as a positive-energy antiparticle going forward. For a complex field, `⟨0|Tφ(x)φ†(0)|0⟩` for `x⁰ < 0` is `⟨0|φ†(0)φ(x)|0⟩`: an antiparticle created at `x`, the earlier point, and absorbed at `0`. One function describes both processes, with no negative-energy states and no Dirac sea. This is the single-particle problem of the advanced quantum mechanics book, §12.4, solved.

In position space the time ordering takes a compact form. For either sign of `t`, `D_F(t, r) = D(|t| − iε, r)`, and the argument of the square root is `r² − t² + 2iε|t|`, so

    D_F(x) = m K₁(m√(−x² + iε)) / (4π² √(−x² + iε)).

`D_F` is a function of the invariant `x²` alone: the `+iε` in momentum space becomes `−x² + iε` in position space.

**Example 4.23** (The Feynman propagator depends only on x²). Five points, two values of `x²`:

```text
--- Example 4.23: The Feynman propagator depends only on x^2
D_F(t, r) = D(|t| - i0, r) against m K1(m s)/(4 pi^2 s), s = sqrt(-x^2 + i0):
  (t, r) = (+2.000, 1.000)  x^2 = +3.0   D_F = -0.0060867 +0.0133104i   invariant form -0.0060867 +0.0133104i
  (t, r) = (-2.000, 1.000)  x^2 = +3.0   D_F = -0.0060867 +0.0133104i   invariant form -0.0060867 +0.0133104i
  (t, r) = (+3.000, 2.449)  x^2 = +3.0   D_F = -0.0060867 +0.0133104i   invariant form -0.0060867 +0.0133104i
  (t, r) = (+1.000, 2.000)  x^2 = -3.0   D_F = +0.0029298 +0.0000000i   invariant form +0.0029298 +0.0000000i
  (t, r) = (+0.000, 1.732)  x^2 = -3.0   D_F = +0.0029298 +0.0000000i   invariant form +0.0029298 +0.0000000i
```

The future and past points `(±2, 1)` give the same value, the particle term `D(x)` of Example 4.12: the antiparticle travelling from `(−2, 1)` to the origin has the same amplitude as the particle travelling from the origin to `(2, 1)`.

#### The iε Projects onto the Vacuum

There is a second way to see the `iε`. With `ω′ ≈ ω − iε/(2ω)`, the Feynman function decays in both time directions, `e^{−iω|t|} e^{−ε|t|/(2ω)}`. That is what one gets by giving time a small negative imaginary part, `t → t(1 − iε)`. Now apply `e^{−iHT(1−iε)}` to any state `|ψ⟩ = Σ c_n|n⟩`:

    e^{−iHT(1−iε)}|ψ⟩ = Σ_n c_n e^{−iE_nT} e^{−εE_nT} |n⟩.

The excited states are damped relative to the ground state by `e^{−ε(E_n − E₀)T}`. After a long time, only the vacuum survives. The small friction drains every excitation, whichever way time runs, and leaves the system in its ground state. This is why the `iε` produces vacuum expectation values, and why the path integral of a second course in quantum field theory uses it to pick out `|0⟩`. It is also the imaginary-time projection of the advanced quantum mechanics book, §8.3.3, applied gently.

**Example 4.24** (The iε projects onto the vacuum). Displace the oscillator's ground state to `x₀ = 2`. That is a coherent state with `|α|² = x₀²/2 = 2` and Poisson weights `|c_n|² = e^{−2}2ⁿ/n!` (the quantum mechanics book, §5.3.1). After `e^{−iHT(1−iε)}` and normalization the ground-state weight is `exp(−|α|² e^{−2εT})`:

```text
--- Example 4.24: The i eps projects onto the vacuum
oscillator ground state displaced to x0 = 2 (a coherent state, |alpha|^2 = x0^2/2 = 2),
evolved with exp(-i H T (1 - i eps)) and normalized; overlap with the ground state:
   eps     T    eps T    |<0|psi>|^2 grid    exp(-|alpha|^2 e^{-2 eps T})
   0.00    20    0.0      0.13533              0.13534
   0.05    20    1.0      0.76285              0.76287
   0.05    40    2.0      0.96403              0.96403
   0.10    20    2.0      0.96403              0.96403
   0.10    60    6.0      0.99999              0.99999
```

Without damping the vacuum weight stays at `e^{−2} = 0.135`. With it, only the product `εT` matters, and by `εT = 6` the state is the vacuum to `10⁻⁵`. However small `ε` is, a long enough time does the job.

#### Wick Rotation

The Feynman poles sit in the second and fourth quadrants of the complex `k₀` plane. So the integration contour along the real axis can be rotated *counterclockwise* by 90°, through the first and third quadrants, onto the imaginary axis without crossing a pole. With `k₀ = ik₄` and, correspondingly, `t = −iτ`, the oscillating Minkowski integral becomes a decaying Euclidean one:

    G_F(−iτ) = ∫ dk₄/(2π) e^{−ik₄τ} 1/(k₄² + ω²) = e^{−ω|τ|}/(2ω).

The Euclidean propagator `1/(k_E² + m²)` has no poles on the real axis and needs no prescription. The `iε` is what tells us which way to rotate; the clockwise rotation would cross both poles. This is the *Wick rotation*, the bridge between quantum field theory and statistical mechanics, and it is how loop integrals are done in Chapter 11.

**Example 4.25** (Wick rotation: the Euclidean propagator).

```text
--- Example 4.25: Wick rotation: the Euclidean propagator
int dk/(2 pi) e^{ik tau}/(k^2 + omega^2) by Fourier quadrature, against G_F(t = -i tau) = e^{-omega tau}/(2 omega):
  tau = 0.5:  numeric 0.30326533   e^(-tau)/2 0.30326533
  tau = 1.0:  numeric 0.18393972   e^(-tau)/2 0.18393972
  tau = 2.0:  numeric 0.06766764   e^(-tau)/2 0.06766764
```

The Euclidean integral is an ordinary, absolutely convergent integral, and its value is the Feynman function at imaginary time: the oscillation `e^{−iω|t|}` has become the decay `e^{−ωτ}`.

#### Exercises

**Exercise 4.25.** Show that `D_F(t, r) = D(|t| − iε, r)` and derive the invariant form `m K₁(m√(−x² + iε))/(4π²√(−x² + iε))`.

<details><summary>Answer</summary>

For `t > 0`, `D_F = D(x)`, which is the boundary value of `D(t − iε, r)`. For `t < 0`, `D_F = D(−x) = D(−t − iε, r)` with `−t = |t|`. In both cases `s² = r² − (|t| − iε)² = r² − t² + 2iε|t| + ε²`, which is `−x² + iε′` with `ε′ > 0`.

</details>

**Exercise 4.26.** In Example 4.24, what value of `εT` brings the vacuum weight to 0.99?

<details><summary>Answer</summary>

`exp(−2e^{−2εT}) = 0.99` gives `e^{−2εT} = −ln(0.99)/2 = 0.0050252`, so `εT = 2.647`.

</details>

**Exercise 4.27.** Why must the Wick rotation be counterclockwise? What would go wrong with the retarded prescription?

<details><summary>Answer</summary>

The poles are at `+ω − iε′` (fourth quadrant) and `−ω + iε′` (second quadrant). A counterclockwise rotation sweeps the first and third quadrants, which are empty; a clockwise one sweeps the second and fourth and crosses both poles. For the retarded function both poles are in the lower half-plane, one in the third quadrant, so no 90° rotation avoids them: the retarded propagator has no simple Euclidean form.

</details>

