# Chapter 8 — The Effective Potential and Symmetry Breaking

A first course decides whether a symmetry is broken by looking at the classical potential: if `V(φ)` has its minimum away from `φ = 0`, the symmetry is hidden. That is a tree-level rule. Quantum fluctuations shake the field about any point, and the shaking costs an energy that depends on where the field sits, because the fluctuation masses depend on the field. The landscape the field actually feels, with the cost of the shaking added, is the *effective potential* `V_eff(φ)`, and it, not `V`, decides where the vacuum is.

This chapter computes `V_eff` and follows four consequences. The one-loop term of Coleman and Weinberg (1973) can create a minimum where the classical potential has none: massless scalar electrodynamics breaks its own symmetry through the photon loop, and the scalar comes out lighter than the photon by a factor fixed by `α` alone. The exact effective potential is always *convex*, so the double wells of every textbook are never exact effective potentials; the flat bottom of the Maxwell construction replaces them. Where the one-loop potential is not convex it becomes complex, and its imaginary part is a decay rate (Weinberg and Wu 1987). Finally, the symmetry of `Γ` alone proves Goldstone's theorem to all orders.

After the chapter you will be able to derive `V₁ = (1/64π²) m⁴(φ)[ln(m²(φ)/μ²) − c]` and say why `c` is `3/2` or `5/6`, separate what a regulator changes from what it cannot, find the radiative minimum of scalar QED and its mass ratio, read the β function off `V_eff`, compute an exact convex `Γ` and compare it with its loop expansion, and count Goldstone modes. The chapter uses the effective action of [Chapter 3](03-generating-functional.md#33-the-1pi-effective-action), the dimensional regularization of [Chapter 4](04-loops-regularization.md#422-dimensional-regularization), the β functions of [Chapters 5](05-phi4-renormalization.md) and [6](06-renormalization-group.md), and the tree-level symmetry breaking of the quantum field theory book, Chapter 12. [Chapter 7](07-critical-phenomena.md#72-mean-field-theory-and-its-failure)'s mean-field theory is the saddle point of the same `Γ` for the Ising model.

Conventions: `ħ = c = 1`; Euclidean signature (propagator `1/(k² + m²)`), so that `Γ` is real and the vacuum energy density is `+V_eff`; the coupling is `λφ⁴/4!`; loops are regulated in `d = 4 − 2ε` and subtracted in MS-bar at scale `μ`, as in [Chapter 4](04-loops-regularization.md). Fields and masses are in units of `μ` unless stated. The module functions are `cw_one_loop`, `scalar_qed_potential`, `scalar_qed_masses`, `potential_hessian`, `double_well_effective_action_0d` and `double_well_one_loop_action_0d`. The program `book/examples/ch08.py` checks every number below, and the notebook `notebooks/ch08-effective-potential.ipynb` draws the curves described in words.

## 8.1 The Effective Potential

The vacuum of a translation-invariant theory is a constant field, and for a constant field the effective action of [Chapter 3](03-generating-functional.md#331-the-legendre-transform) collapses from a functional to a function. This sub chapter defines that function, reads it diagrammatically, and computes its one-loop part with three regulators.

### 8.1.1 From the Effective Action to a Potential

Recall the chain of [Chapter 3](03-generating-functional.md), in Euclidean form. The generating functional `Z[J] = ∫Dφ e^{−S[φ] + ∫Jφ}` gives `W[J] = ln Z[J]`, the generator of connected correlation functions. Its Legendre transform

    Γ[φ_c] = ∫J φ_c − W[J],    φ_c(x) = δW/δJ(x),

is the effective action, the generator of one-particle-irreducible (1PI) vertices, those diagrams that stay connected when any one internal line is cut. The *classical field* `φ_c` is the expectation value of the field in the presence of the source `J`. Below we drop the subscript where no confusion arises.

#### Constant Fields and the Effective Potential

Take `φ_c(x) = φ`, a constant. Translation invariance makes every point contribute the same amount to `Γ`, so `Γ` is proportional to the Euclidean volume `Ω = ∫d⁴x`:

    Γ[φ] = Ω · V_eff(φ).

This defines the effective potential. At tree level `Γ = S = Ω·V(φ)` for a constant field, so `V_eff = V + (loop corrections)`, the energy density of the fluctuations about `φ`.

Think of a marble on a vibrating tray. Where the tray is steep the shaking throws the marble up the walls; where it is flat the shaking barely matters. The average energy of a marble held at a given position is not the bare height of the tray, and the effective potential is the tray's shape *as felt* once the shaking is averaged in.

The cleanest place to watch this is zero dimensions, where the path integral is an ordinary integral. For [Chapter 3](03-generating-functional.md)'s `S(x) = x²/2 + λx⁴/4!`, `zero_dim_effective_action(phi, lam, hbar)` computes the exact `Γ(φ)` by numerical Legendre transform of `Z(J) = ∫dx/√(2πħ) e^{−(S − Jx)/ħ}`; with no volume, `Γ` is the effective potential.

**Example 8.1** (The exact effective action against the classical one). At `λ = 1` the program compares the exact `Γ` with the classical `S` and with the one-loop approximation `S + (ħ/2) ln S''(φ)` derived in [§8.1.2](#812-the-one-loop-potential), for `ħ = 1` and `ħ = 0.1`:

```text
--- Example 8.1: The exact effective action against the classical one
zero-dimensional phi^4, S = x^2/2 + lam x^4/24, lam = 1
  hbar   phi    exact Gamma    S(phi)     S + (hbar/2) ln S''   residual
   1.0   0.0     0.0845574   0.0000000     0.0000000        +8.456e-02
   1.0   1.0     0.7771646   0.5416667     0.7443992        +3.277e-02
   1.0   2.0     3.2183979   2.6666667     3.2159728        +2.425e-03
   0.1   0.0     0.0011763   0.0000000     0.0000000        +1.176e-03
   0.1   1.0     0.5622551   0.5416667     0.5619399        +3.152e-04
   0.1   2.0     2.7216135   2.6666667     2.7215973        +1.624e-05
```

The classical action misses a large piece at `ħ = 1` (0.542 against 0.777 at `φ = 1`), and the one-loop term recovers most of it. Lowering `ħ` tenfold cuts the residual by a factor of 70 to 150, close to the factor 100 of an `O(ħ²)` term; at `φ = 0` the residual is `0.1176ħ²`, near the two-loop figure-eight value `λħ²/8`. The residual is smaller at large `φ`, where `S'' = 1 + λφ²/2` is large: the stiffer the well, the less the shaking matters.

#### The Generating Function of 1PI Vertices

Expand `Γ[φ]` in powers of the field. By definition of the 1PI vertices `Γ⁽ⁿ⁾`,

    Γ[φ] = Σₙ (1/n!) ∫d⁴x₁ … d⁴xₙ Γ⁽ⁿ⁾(x₁, …, xₙ) φ(x₁) … φ(xₙ).

For constant `φ` each `φ(xᵢ)` comes out of the integral, and the remaining integral of `Γ⁽ⁿ⁾` over all positions sets every external momentum to zero, giving `Ω` times the momentum-space vertex at zero momentum. Dividing by `Ω`,

    V_eff(φ) = Σₙ (1/n!) Γ⁽ⁿ⁾(0, …, 0) φⁿ.

So `V_eff` is the generating function of the 1PI vertices at zero momentum: apart from the free term `½m²φ²`, it is *minus* the sum of all 1PI graphs with vertices `−λ` (the sign of [§3.3.2](03-generating-functional.md#332-one-particle-irreducibility)), each external leg carrying zero momentum and a factor `φ`. Coleman and Weinberg computed their potential this way; [§8.1.2](#812-the-one-loop-potential) does the sum in one line.

The coefficient of `φ²` is `½Γ⁽²⁾(0)`, half the zero-momentum inverse propagator, and that of `φ⁴` is the zero-momentum four-point vertex divided by `4!`. A function of one variable thus encodes an infinite tower of Green's functions, all at zero momentum; the momentum dependence lives in the derivative terms of `Γ`.

**Example 8.2** (Taylor coefficients of Γ are the 1PI vertices). In zero dimensions the Taylor coefficients are plain numbers. `zero_dim_series` expands them exactly in powers of `λ`; `Γ''(0)` is also `1/⟨x²⟩` at `J = 0`, and `Γ''''(0) = −⟨x⁴⟩_c/⟨x²⟩⁴` with `⟨x⁴⟩_c = ⟨x⁴⟩ − 3⟨x²⟩²`, which `zero_dim_w` evaluates by quadrature:

```text
--- Example 8.2: Taylor coefficients of Gamma are the 1PI vertices
perturbative 1PI vertices at zero momentum (zero dimensions):
  Gamma2(0) = 1 + 1/2 lam + (-5/12) lam^2 + ...
  Gamma4(0) = lam + (-3/2) lam^2 + ...
lam = 0.1:
  Gamma''(0): second difference 1.0464886   1/<x^2> 1.0464885   two-loop series 1.0458333
  Gamma''''(0): -<x^4>_c/<x^2>^4 0.0887237   series through lam^2, lam^3, lam^4: 0.0850000, 0.0902500, 0.0880000
```

Every coefficient is a diagram count. In `Γ⁽²⁾` the `λ/2` is the tadpole and `−5/12` is the sunset (`−1/6`) plus the double scoop (`−1/4`); in `Γ⁽⁴⁾` the `−3/2` is the bubble `λ²/2` in three channels. The partial sums 0.0850, 0.0903, 0.0880 bracket the exact 0.0887, with alternating, growing coefficients `21/4` and `−45/2`: an asymptotic series.

#### Vacua and Masses

Two properties of the Legendre transform make `V_eff` the right object for the vacuum. First,

    δΓ/δφ_c(x) = J(x).

This is the *quantum equation of motion*: the classical field equation `δS/δφ = J` with `S` replaced by `Γ`. With the source switched off, `J = 0`, the allowed constant expectation values are the stationary points of `V_eff`:

    V_eff'(v) = 0.

Second, the curvature at a stationary point is the inverse propagator at zero momentum. Differentiating `φ_c = δW/δJ` once more gives `δ²W/δJδJ · δ²Γ/δφδφ = 1`: the connected propagator and the second derivative of `Γ` are inverse operators. For constant `v` and zero momentum,

    V_eff''(v) = G(p = 0)⁻¹ = m²_phys(at p = 0).

A minimum with `V_eff'' > 0` is a stable vacuum, and its curvature is the mass² of the particle that lives there, defined at zero momentum rather than on the mass shell; the difference is a finite momentum dependence of the self-energy.

The Legendre transform is a change of control knob. `W[J]` answers "if I turn the source knob to `J`, what is the free energy?"; `Γ[φ]` answers "if I insist that the field average to `φ`, what does it cost?" The second is the question symmetry breaking asks.

**Example 8.3** (Γ′(φ) is the source). `zero_dim_effective_action` returns the source `J` it had to apply to make `⟨x⟩_J = φ`. A central difference of the returned `Γ` must reproduce it:

```text
--- Example 8.3: Gamma'(phi) is the source
phi    J from the Legendre transform   dGamma/dphi (central difference)   classical S'(phi)
0.5    0.6790779                       0.6790779                          0.5208333
1.0    1.4401131                       1.4401131                          1.1666667
2.0    3.6581516                       3.6581516                          3.3333333
```

`Γ'(φ) = J` holds to all printed digits. The classical guess `S'(φ)` underestimates the source: the fluctuations stiffen the well, so it takes a stronger push to hold the mean at `φ`.

#### Exercises

**Exercise 8.1.** Show that for `λ = 0` the exact `Γ` of the zero-dimensional theory equals `S(φ) = φ²/2`, with no loop corrections at all.

<details><summary>Answer</summary>

With `λ = 0`, `Z(J) = e^{J²/(2ħ)}`, so `W = J²/2`, `φ = W'(J) = J` and `Γ = Jφ − W = φ²/2`. In a free theory `S''` is constant, so the one-loop term is a constant (zero with this normalization), and there are no vertices for higher loops.

</details>

**Exercise 8.2.** From `⟨x²⟩ = 1 − λ/2 + 2λ²/3 + O(λ³)`, derive the series for `Γ''(0)` quoted in Example 8.2, and identify the diagram behind each term.

<details><summary>Answer</summary>

`Γ''(0) = 1/⟨x²⟩ = 1 + (λ/2 − 2λ²/3) + (λ/2)² + O(λ³) = 1 + λ/2 − (5/12)λ²`. Inverting removes the reducible chain of two tadpoles (the `(λ/2)²` in `⟨x²⟩`) and leaves the 1PI terms: the tadpole `λ/2`, the sunset `−1/6` and the double scoop `−1/4`.

</details>

### 8.1.2 The One-Loop Potential

The loop expansion of [Chapter 3](03-generating-functional.md) gives `Γ` as a series in `ħ`: `Γ = S + ħΓ₁ + ħ²Γ₂ + …`. The first correction is a Gaussian integral, and for a constant field it can be done in closed form.

#### The Gaussian Integral Around a Constant Field

Expand the action about the classical field, `φ = φ_c + η`, to second order in `η`. The linear term is cancelled by the source, and the quadratic term is `½∫η S''[φ_c] η`. The Gaussian integral of [Chapter 1](01-path-integrals.md#12-gaussian-integrals-in-n-dimensions) gives `(det S'')^{−1/2}`, so

    Γ₁[φ_c] = ½ ln det S''[φ_c] = ½ Tr ln S''[φ_c].

For a single scalar with potential `V`, the fluctuation operator is `S'' = −∂² + V''(φ_c)`. For constant `φ_c` it is diagonal in momentum space, with eigenvalue `k² + m²(φ)` for the plane wave `e^{ik·x}`, where

    m²(φ) = V''(φ)

is the *field-dependent mass*. The trace is a sum over momenta, and in a volume `Ω` that sum becomes `Ω∫d⁴k/(2π)⁴`. Dividing by `Ω`:

    V₁(φ) = ½ ∫ d⁴k/(2π)⁴ ln(k² + m²(φ)).

Each momentum mode is a harmonic oscillator of frequency `ω_k = √(k² + m²)`. Integrating `k₀` turns `½∫ln(k² + m²)` into `∫d³k/(2π)³ ½ω_k` up to a φ-independent constant: at one loop the effective potential is the classical potential plus the zero-point energy `½ω` of every mode, with frequencies set by the field. The marble analogy is now literal: the fluctuations are springs whose stiffness depends on where the field sits.

In zero dimensions there is no momentum integral, and the same derivation gives `Γ₁ = ½ ln S''(φ)` with the normalized measure `dx/√(2πħ)` of Example 8.1 (its column `S + (ħ/2) ln S''`), or `½ ln(S''/2π)` with the bare measure `dx` used in [Sub chapter 8.3](#83-convexity-and-the-maxwell-construction).

**Example 8.4** (Tr ln on a lattice is a volume times a momentum sum). `free_field_kernel` builds the matrix `A = −Δ_lat + m²` of [Chapter 2](02-euclidean-lattice.md#231-the-lattice-action-and-its-propagator) on a periodic `6⁴` lattice (1296 sites, lattice units). Its log-determinant per site is compared with the average over the lattice momenta of `ln(m² + p̂²)`, `p̂² = Σ_μ 4 sin²(p_μ/2)`:

```text
--- Example 8.4: Tr ln on a lattice is a volume times a momentum sum
periodic 6^4 lattice, A = -Lattice Laplacian + m^2 (lattice units)
  m^2    (1/2V) ln det A     (1/2V) sum_p ln(m^2 + p_hat^2)
  1.00   1.06939328          1.06939328
  0.50   1.03622468          1.03622468
  V1(m^2 = 1) - V1(m^2 = 0.5) per site: 0.0331686
```

The columns agree because plane waves are the exact eigenvectors of `A`. The lattice is a crystal of spacetime whose Brillouin zone is a natural cutoff, so its `V₁` is finite. The absolute value depends on that cutoff; the difference between two masses, 0.033 per site, is what responds to the field. [§8.1.3](#813-cutoffs-counterterms-and-species) makes this separation exact.

#### Summing the Rings

The same answer comes from Feynman diagrams, and seeing it that way explains the factor `½` and why the result is a logarithm. Split the field-dependent mass into a reference mass and a field-dependent insertion, `m²(φ) = m₀² + λφ²/2`. Expand the logarithm:

    ½ ln(k² + m₀² + λφ²/2) = ½ ln(k² + m₀²) + Σ_{n≥1} ((−1)^{n+1}/(2n)) (λφ²/2)ⁿ/(k² + m₀²)ⁿ.

The `n`-th term is a ring of `n` propagators joined by `n` two-leg insertions, each of which is a `λφ⁴/4!` vertex with two of its legs on the constant background. Choosing those two legs in `(4 choose 2) = 6` ways turns `(λ/4!)(φ + η)⁴` into `(λ/4)φ²η² = ½(λφ²/2)η²`, a mass insertion `λφ²/2` in the quadratic form of `η`. The ring has the symmetry of a regular `n`-gon, rotations and reflections, `2n` in all, which is the `1/(2n)`; the alternating sign is the sign of `−S` in the exponent. Coleman and Weinberg summed exactly these polygons. A ring with `n` insertions has `2n` external legs at zero momentum, so it contributes to `Γ⁽²ⁿ⁾(0)`. The logarithm is the sum of all the rings.

Power counting: the `n`-th ring behaves like `∫d⁴k k⁻²ⁿ`, divergent for `n ≤ 2` (the tadpole renormalizes the mass, the bubble the coupling) and finite for `n ≥ 3`. Everything from `φ⁶` on is finite and regulator independent.

**Example 8.5** (The six-point vertex from the ring diagram). The `n = 3` ring gives `Γ⁽⁶⁾(0) = 6! · (1/6)(λ/2)³ I₃` with `I₃ = ∫d⁴k/(2π)⁴ (k² + m₀²)⁻³ = 1/(32π²m₀²)`, so `Γ⁽⁶⁾(0) = 15λ³/(32π²m₀²)`. The same number must come from the third derivative of `cw_one_loop` with respect to `m²`, since the `φ⁶` term of `V₁(m₀² + λφ²/2)` is `(λ/2)³V₁'''(m₀²)φ⁶/3!`:

```text
--- Example 8.5: The six-point vertex from the ring diagram
lam = 1, m0 = 1: ring with three mass insertions, I3 = int d^4k/(2pi)^4 (k^2+m0^2)^-3 = 0.00316629
  Gamma6(0) from the ring           = 0.04749430
  Gamma6(0) from d^3 V1/d(m^2)^3    = 0.04749430
  closed form 15 lam^3/(32 pi^2 m0^2) = 0.04749430
```

The ring integral (`loop_integral_radial`) and the MS-bar derivative agree with the closed form. The MS-bar formula was obtained by throwing away poles; what was thrown away cannot touch the finite vertices.

#### MS-bar and the Constant c

Now regulate `V₁` dimensionally, in `d = 4 − 2ε` as in [Chapter 4](04-loops-regularization.md#422-dimensional-regularization), not the `d = 4 − ε` of [Chapters 5](05-phi4-renormalization.md) to [7](07-critical-phenomena.md). It is easiest to differentiate first. Since `d/dm² ln(k² + m²) = 1/(k² + m²)`,

    dV₁/dm² = ½ ∫ d^dk/(2π)^d 1/(k² + m²) = ½ Γ(1 − d/2) (m²)^{d/2−1}/(4π)^{d/2},

using the master integral of [Chapter 4](04-loops-regularization.md#422-dimensional-regularization) (`loop_integral_dimreg(d, 1, m²)`). Expand at `d = 4 − 2ε`, with `μ^{2ε}` restoring the dimension, using `Γ(−1 + ε) = −1/ε − 1 + γ + O(ε)`, `(4π)^{−2+ε} = (1/16π²)(1 + ε ln 4π)` and `(m²/μ²)^{−ε} = 1 − ε ln(m²/μ²)`:

    dV₁/dm² = −(m²/32π²)[1/ε − γ + ln 4π + 1 − ln(m²/μ²)] + O(ε).

MS-bar removes the combination `1/ε − γ + ln 4π`. After integration over `m²` the removed pole is proportional to `m⁴(φ)`, a constant plus a `φ²` plus a `φ⁴` term, so the counterterms that remove it have the form of terms already in the Lagrangian (Exercise 8.4). What remains is

    dV₁/dm² = (m²/32π²)[ln(m²/μ²) − 1].

Integrate from `m² = 0`, using `∫x(ln x − 1)dx = (x²/2)(ln x − 3/2)`:

    V₁ = (m⁴(φ)/64π²)[ln(m²(φ)/μ²) − 3/2].

This is `cw_one_loop(m2, mu, c=1.5)`. The constant `c = 3/2` is scheme dependent: a change of `μ` by a factor `e^{δ}` shifts it by `2δ`. Physical predictions cannot depend on it, and [§8.2.3](#823-the-renormalization-group-view) checks that they don't.

**Example 8.6** (c = 3/2 from the d-dimensional integral). The program evaluates `½I₁` at `d = 4 − 2ε` with `loop_integral_dimreg`, removes the MS-bar pole, and watches the finite part approach the limit at `m² = 2`:

```text
--- Example 8.6: c = 3/2 from the d-dimensional integral
dV1/dm^2 = (1/2) int d^dk/(2pi)^d 1/(k^2 + m^2), d = 4 - 2 eps, m^2 = 2, mu = 1
    eps      (1/2) I1 minus its MS-bar pole
    1e-02    -0.00219184
    1e-03    -0.00196776
    1e-04    -0.00194562
  linear extrapolation to eps = 0: -0.00194317
  limit (m^2/32 pi^2)(ln m^2 - 1) = -0.00194317;  slope of cw_one_loop = -0.00194317
  integral of the slope from 0 to m^2: -0.00510946 = m^4 (ln m^2 - 3/2)/(64 pi^2) = -0.00510946
```

The error falls tenfold with each tenfold step in `ε`, and a linear extrapolation hits the limit; integrating the slope rebuilds `V₁` with `c = 3/2`.

A massive vector boson in Landau gauge has `d − 1` polarizations in `d` dimensions, not 3. The extra `−2ε` multiplies the `1/ε` pole and leaves a finite remainder, `(3 − 2ε)·(−m²/32π²)(1/ε) ⊃ +2m²/(32π²)`, which per polarization raises `−1` to `−1/3` in `dV₁/dm²`; after integration `c = 3/2 − 2/3 = 5/6`. A Dirac fermion counts four degrees of freedom with the opposite sign: the Grassmann Gaussian of [Chapter 1](01-path-integrals.md#142-determinants-propagators-and-pfaffians) gives `det(∂̸ + m)` to the power `+1`, and `det(∂̸ + m) = det(−∂² + m²)²` over four spinor components, so `Γ₁ = −4 × ½ Tr ln(−∂² + m²)`. Fermion zero-point energies are negative. Altogether

    V₁ = Σ_species (−1)^F n_dof (m⁴/64π²)[ln(m²/μ²) − c],

with `c = 3/2` for scalars and fermions and `c = 5/6` for gauge bosons. Ghosts in a general gauge add their own terms; [Chapter 9](09-gauge-theories.md#923-ghosts) develops them.

**Example 8.7** (c = 5/6 for a gauge boson). The same computation with the factor `(d − 1)/3` per polarization:

```text
--- Example 8.7: c = 5/6 for a gauge boson
(d - 1) polarizations: per polarization, (d-1)/3 x (1/2) I1 minus the pole, m^2 = 2
  eps = 1e-03: 0.00226352
  eps = 1e-04: 0.00227705
  linear extrapolation to eps = 0: 0.00227855
  limit (m^2/32 pi^2)(ln m^2 - 1/3) = 0.00227855;  slope of cw_one_loop(c = 5/6) = 0.00227855
```

The vector's constant differs from the scalar's only because dimensional regularization counts polarizations in `d` dimensions: an `ε × (1/ε)` effect, a finite piece left behind by a regulator as it is removed, of the kind [Chapter 11](11-anomalies-instantons.md#111-the-axial-anomaly) meets as the anomaly.

#### Exercises

**Exercise 8.3.** Use the `n = 4` ring to find `Γ⁽⁸⁾(0)` for `λ = m₀ = 1`, and check it against the fourth `m²`-derivative of `V₁`.

<details><summary>Answer</summary>

The ring gives `8! · (−1/8)(λ/2)⁴ I₄` with `I₄ = ∫d⁴k/(2π)⁴ (k² + m₀²)⁻⁴ = 1/(96π²m₀⁴)`, so `Γ⁽⁸⁾(0) = −105λ⁴/(32π²m₀⁴) = −0.332460`. From `V₁`: `d⁴V₁/d(m²)⁴ = −1/(32π²m⁴)`, and the `φ⁸` coefficient is `(λ/2)⁴V₁''''/4!`, so `Γ⁽⁸⁾ = 8!·(1/16)·(−1/(32π²))/24 = −105/(32π²)`, the same.

</details>

**Exercise 8.4.** Derive the pole of `V₁` itself: show that `½∫d^dk/(2π)^d ln(k² + m²) = −(m⁴/64π²)[1/ε − γ + ln 4π + 3/2 − ln(m²/μ²)] + O(ε)`, and say which counterterm absorbs the pole when `m² = m₀² + λφ²/2`.

<details><summary>Answer</summary>

Integrate the derivative found in the text: `∫₀^{m²} −(x/32π²)[1/ε − γ + ln 4π + 1 − ln(x/μ²)]dx = −(m⁴/64π²)[1/ε − γ + ln 4π + 3/2 − ln(m²/μ²)]`. (Directly: `½∫ln(k² + m²) = −½Γ(−d/2)(m²)^{d/2}/(4π)^{d/2}` with `Γ(−2 + ε) = ½(1/ε + 3/2 − γ) + O(ε)`.) The pole is proportional to `m⁴ = m₀⁴ + m₀²λφ² + λ²φ⁴/4`: a vacuum-energy, a mass (`∝ λφ²`) and a coupling (`∝ λ²φ⁴`) counterterm, all of the form of the original Lagrangian.

</details>

### 8.1.3 Cutoffs, Counterterms and Species

Dimensional regularization hides divergences in poles; a momentum cutoff shows them as powers of `Λ`. Comparing the two separates physics from bookkeeping.

#### The Cutoff Potential

Cut the Euclidean momentum integral off at `|k| = Λ`. In four dimensions `d⁴k = 2π²k³dk`, so

    V₁^Λ = (1/16π²) ∫₀^Λ k³ ln(k² + m²) dk.

Substitute `u = k²` and use `∫u ln(u + m²)du = ½(u² − m⁴) ln(u + m²) − u²/4 + m²u/2`, which you can check by differentiating:

    V₁^Λ = (1/64π²)[(Λ⁴ − m⁴) ln(Λ² + m²) + m⁴ ln m² − Λ⁴/2 + m²Λ²].

**Example 8.8** (The cutoff potential in closed form). The closed form against direct radial quadrature:

```text
--- Example 8.8: The cutoff potential in closed form
V1 with |k| < Lambda: closed form against radial quadrature
  Lambda =    10, m^2 = 1:  closed 65.2992707   quadrature 65.2992707
  Lambda =    10, m^2 = 4:  closed 66.1623838   quadrature 66.1623838
  Lambda =   100, m^2 = 1:  closed 1379003.52   quadrature 1379003.52
```

The numbers are of order `Λ⁴ ln Λ²/64π²` and barely move when `m²` quadruples. The physics is a small field-dependent part of a large field-independent number, as in Example 8.4.

#### What the Counterterms Absorb

Expand for `Λ ≫ m`, using `ln(Λ² + m²) = ln Λ² + m²/Λ² − m⁴/(2Λ⁴) + O(m⁶/Λ⁶)`:

    V₁^Λ = (1/64π²)[Λ⁴(ln Λ² − ½) + 2m²Λ² + m⁴(ln(m²/Λ²) − ½)] + O(m⁶/Λ²).

Subtract the MS-bar result `(m⁴/64π²)[ln(m²/μ²) − 3/2]`. The `m⁴ ln m²` terms cancel, and

    V₁^Λ − V₁^MS = a + b m² + c m⁴ + O(m⁶/Λ²),
    a = Λ⁴(ln Λ² − ½)/(64π²),   b = Λ²/(32π²),   c = (ln(μ²/Λ²) + 1)/(64π²).

The difference between two regulators is a polynomial of degree two in `m²`, hence, with `m²(φ) = m₀² + λφ²/2`, of degree four in `φ`: exactly the terms the vacuum-energy, mass and coupling counterterms absorb. Renormalization is recalibrating an instrument: two instruments with different offsets, gains and nonlinearities read the same once each is calibrated against three standards, here the measured vacuum energy, mass and coupling. What survives calibration is the response beyond the quadratic, the `m⁴ ln m²`.

The cleanest statement of what survives is a derivative. Three derivatives with respect to `m²` kill any quadratic polynomial, so

    d³V₁/d(m²)³ = 1/(32π²m²)

in every regulator. This is the `n = 3` ring of Example 8.5 again, now seen from the side of the counterterms.

**Example 8.9** (The third m²-derivative does not know the regulator). The program differentiates the MS-bar formula numerically, integrates the third derivative of the cutoff integrand, `(1/16π²)∫2k³/(k² + m²)³dk`, and compares with `1/(32π²)`; at finite `Λ` the integral is `(1/32π²)Λ⁴/(Λ² + 1)²` in closed form:

```text
--- Example 8.9: The third m^2-derivative does not know the regulator
at m^2 = 1: MS-bar formula 0.00316629, cutoff integral (Lambda -> infinity) 0.00316629, 1/(32 pi^2) = 0.00316629
  finite cutoff, (1/16 pi^2) int_0^Lambda 2k^3/(k^2 + 1)^3 dk against (1/32 pi^2) Lambda^4/(Lambda^2 + 1)^2:
    Lambda =     3: 0.00256469   0.00256469
    Lambda =    10: 0.00310390   0.00310390
    Lambda =   100: 0.00316565   0.00316565
```

The finite-cutoff values approach the universal one as `1 − 2m²/Λ²`, a remainder that vanishes as the cutoff is removed: that is what "regulator independent" means in practice.

**Example 8.10** (Cutoff minus MS-bar is a quadratic polynomial in m²). To see the coefficient `c` directly, the program forms `R = [V₁^Λ − V₁^MS − a − bm²]/m⁴` with `log1p` so that the large terms cancel analytically, and prints `64π²R − ln(μ²/Λ²)`, which should be 1:

```text
--- Example 8.10: Cutoff minus MS-bar is a quadratic polynomial in m^2
R = [V1_cut - V1_MSbar - a - b m^2]/m^4 at mu = 1, against c = (ln(mu^2/Lambda^2) + 1)/(64 pi^2):
  Lambda    m^2    64 pi^2 R - ln(mu^2/Lambda^2)
      10    0.5    0.99667290
      10    2.0    0.98676561
     100    0.5    0.99996667
     100    2.0    0.99986668
    1000    0.5    0.99999967
    1000    2.0    0.99999867
```

The deviation from 1 is `2m²/(3Λ²)`, the first `O(m⁶/Λ²)` term divided by `m⁴`. The coefficient `c` depends on `ln Λ`: the `φ⁴` counterterm needed to keep the physics fixed changes logarithmically with the cutoff, the seed of the running coupling.

#### Counting Species

The weight `(−1)^F n_dof` makes `V₁` a *supertrace*, `Str M⁴ = Σ_bosons n m⁴ − Σ_fermions n m⁴`, whose sign decides whether the one-loop potential bends up or down at large field. If every boson has a fermion partner of equal mass, as in unbroken supersymmetry, the zero-point energies cancel and `V₁ = 0`.

**Example 8.11** (Counting species with (−1)^F). In the Standard Model the masses of the `W`, `Z` and top quark are all proportional to the Higgs field, so their `m⁴` measures their weight in `V₁`. The `W±` have six degrees of freedom, the `Z` three, the top twelve (four spinor components, three colours):

```text
--- Example 8.11: Counting species with (-1)^F
sum of (-1)^F n m^4 (GeV^4), with m_W = 80.37 GeV, m_Z = 91.1876 GeV, m_t = 172.5 GeV:
  W+, W- (6 dof): 2.5034e+08   Z (3 dof): 2.0743e+08   top (12 dof): -1.0625e+10
  total -1.0167e+10   top / gauge bosons = 23.21
```

The top quark outweighs the gauge bosons 23 to 1: its mass enters to the fourth power and it carries colour. (The Higgs boson, `m_h⁴ = 2.5 × 10⁸ GeV⁴`, is as small as the `W` term.) A negative coefficient of `φ⁴ ln φ²` bends the potential down at large field, the one-loop root of the question whether the electroweak vacuum is absolutely stable or only long-lived; a careful answer needs the RG-improved potential of [§8.2.3](#823-the-renormalization-group-view) and higher loops.

#### Exercises

**Exercise 8.5.** Show that the cutoff `V₁` minus the MS-bar `V₁` is `a + bm² + cm⁴` up to `O(m⁶/Λ²)`, and find `c`.

<details><summary>Answer</summary>

Expand `(1/64π²)[(Λ⁴ − m⁴) ln(Λ² + m²) + m⁴ ln m² − Λ⁴/2 + m²Λ²]` in `m²/Λ²`, as in the text. The `m⁴ ln m²` terms cancel against the MS-bar `m⁴ ln m²`, and `c = (ln(μ²/Λ²) + 1)/(64π²)`, with `a = Λ⁴(ln Λ² − ½)/(64π²)` and `b = Λ²/(32π²)`. Example 8.10 checks `c` to `10⁻⁶` at `Λ = 1000`.

</details>

**Exercise 8.6.** How large must `Λ/m` be for the cutoff third derivative to be within 1% of `1/(32π²m²)`?

<details><summary>Answer</summary>

`Λ⁴/(Λ² + m²)² = 0.99` gives `Λ²/(Λ² + m²) = 0.994987`, so `Λ² = 198.5m²` and `Λ = 14.09m`. A cutoff only an order of magnitude above the mass already reproduces the universal part to a percent.

</details>

## 8.2 Radiative Symmetry Breaking

Can loops alone break a symmetry? Coleman and Weinberg (1973) asked this of a theory with no mass parameter, whose classical potential `λφ⁴/4!` has its only minimum at the origin. The answer is yes, if another coupling makes the loop competitive with the tree term. This sub chapter works out their example and reads it through the renormalization group.

### 8.2.1 Massless Scalar QED at One Loop

The model is the Abelian Higgs model of the quantum field theory book, §12.3.1, with the mass term switched off.

#### The Model and Its Field-Dependent Masses

A complex scalar `Φ` of charge `e` couples to the photon through `|D_μΦ|²`, `D_μ = ∂_μ + ieA_μ` (the sign of `e` is irrelevant here; only `e²` enters). Write `Φ = (φ₁ + iφ₂)/√2` and `φ² = φ₁² + φ₂²`. The tree potential is `λφ⁴/4!` with no `φ²` term: the theory is classically scale invariant.

In a constant background `φ`, the term `e²A_μA^μ|Φ|² = ½e²φ²A²` is a photon mass term, so the photon has the field-dependent mass

    m_V²(φ) = e²φ²,

with three polarizations in four dimensions and `c = 5/6` (in Landau gauge). The scalars have field-dependent masses from the second derivatives of `λφ⁴/4!`: `λφ²/2` for the radial mode and `λφ²/6` for the angular one (Exercise 8.19 derives them). Each enters `V₁` with the weight of [§8.1.2](#812-the-one-loop-potential).

Now compare sizes. The photon loop contributes `3 × (e⁴φ⁴/64π²)[ln(e²φ²/μ²) − 5/6]`, of order `e⁴`; the scalar loops `(λ²/4 + λ²/36)φ⁴/(64π²)` times logarithms, of order `λ²`. If `λ` is of order `e⁴`, the photon loop competes with the tree term and the scalar loops, of order `e⁸`, are negligible. That is the regime Coleman and Weinberg chose, and the only one consistent power counting allows.

**Example 8.12** (Weighing the loops of scalar QED). At the CODATA fine-structure constant, `e = √(4πα)`, with `λ = 3e⁴/(8π²)` (a choice explained in Example 8.13):

```text
--- Example 8.12: Weighing the loops of scalar QED
e = 0.302822, lam = 3e^4/(8 pi^2) = 3.1951e-04
  coefficient of phi^4 ln phi^2: photon loop 3e^4/(64 pi^2) = 3.9939e-05
  scalar loops (radial lam/2, Goldstone lam/6): (lam^2/4 + lam^2/36)/(64 pi^2) = 4.4893e-11
  ratio scalar/photon = 1.124e-06
```

The scalar loops are a millionth of the photon loop, `(5/54)λ²/e⁴`, so dropping them is safe. `scalar_qed_potential` therefore keeps only the tree term and the photon loop:

```python
def scalar_qed_potential(phi, e, lam, mu=1.0):
    r2 = np.asarray(phi, dtype=float) ** 2
    return lam * r2**2 / 24 + 3 * np.real(cw_one_loop(e**2 * r2, mu, 5.0 / 6.0))
```

It depends on the field components only through `φ²`, which is the `U(1)` symmetry in code.

#### The Minimum and Dimensional Transmutation

Write the potential as

    V(φ) = λφ⁴/4! + (3e⁴φ⁴/64π²)[ln(e²φ²/μ²) − 5/6].

Differentiate, using `d/dφ[φ⁴ ln φ²] = 4φ³ ln φ² + 2φ³`:

    V'(φ) = φ³[λ/6 + (3e⁴/16π²)(ln(e²φ²/μ²) − 5/6 + ½)] = φ³[λ/6 + (3e⁴/16π²)(ln(e²φ²/μ²) − 1/3)].

Besides `φ = 0`, where `V` is flat to fourth order, there is a stationary point where the bracket vanishes:

    ln(e²v²/μ²) = 1/3 − 8π²λ/(9e⁴).

Near `φ = 0` the logarithm is large and negative, so `V` falls below zero; at large `φ` it is large and positive, and `V` rises. The stationary point is a minimum with `V(v) < 0 = V(0)`: a theory whose classical potential has its only minimum at the origin breaks its symmetry once the photon's zero-point energy is included.

Look at what has happened to the parameters. The classical theory has two dimensionless couplings and no scale. The quantum theory needs `μ`, and the minimum condition ties `λ` to `ln(v/μ)`: the dimensionless `λ` is traded for the dimensionful `v`. Coleman and Weinberg called this *dimensional transmutation*; it reappears in QCD ([Chapter 10](10-asymptotic-freedom.md#104-dimensional-transmutation-and-the-limits-of-perturbation-theory)), where the coupling is traded for `Λ_QCD`. A ruler has been manufactured out of a pure number and a logarithm.

**Example 8.13** (The minimum of massless scalar QED). `scalar_qed_masses` finds the minimum by root finding on `V'(φ)/φ³` in `ln φ`, then takes `m_S² = V''(v)` by finite differences. With `λ = 3e⁴/(8π²)` the right-hand side of the minimum condition is `1/3 − 1/3 = 0`, so the logarithm vanishes at the minimum, `v = μ/e` and `m_V = μ`:

```text
--- Example 8.13: The minimum of massless scalar QED
e = 0.302822, lam = 3.1951e-04, mu = 1
  v = 3.302269, m_V^2 = e^2 v^2 = 1.000000, m_S^2 = V''(v) = 3.484232e-03
  closed form (mu/e) exp(1/6 - 4 pi^2 lam/(9 e^4)) = 3.302269
```

The numerical root agrees with the closed form `v = (μ/e) e^{1/6 − 4π²λ/(9e⁴)}` to all digits. The choice of `λ` is a convenience, not physics: it chooses `μ` at the vector mass, so that no large logarithm appears at the minimum.

#### One Curve for Every λ

Write `V = φ⁴(a + B ln φ²)` with `B = 3e⁴/(64π²)` and `a = λ/24 + B[ln(e²/μ²) − 5/6]`. The minimum condition reads `a + B ln v² = −B/2`, so `a = −B/2 − B ln v²`, and

    V(φ) = B φ⁴ [ln(φ²/v²) − ½].

Every trace of `λ` and `μ` has disappeared into `v`: in units of its own minimum, `V/v⁴` against `x = φ/v` is the single curve `Bx⁴(ln x² − ½)` for every `λ`. Changing `λ` only changes the unit of field, like a zoom lens that enlarges the photograph and moves only the scale bar.

**Example 8.14** (One curve for every λ). Three values of `λ`, three different `v`, one curve:

```text
--- Example 8.14: One curve for every lambda
V(phi)/v^4 at phi/v = 0.5, 1, 1.5, and B x^4 (ln x^2 - 1/2)
  lam = 0.3 x 3e^4/(8 pi^2): v =   3.7109   -4.708487e-06  -1.996926e-05  +6.286659e-05
  lam = 1.0 x 3e^4/(8 pi^2): v =   3.3023   -4.708487e-06  -1.996926e-05  +6.286659e-05
  lam = 2.0 x 3e^4/(8 pi^2): v =   2.7953   -4.708487e-06  -1.996926e-05  +6.286659e-05
  B x^4 (ln x^2 - 1/2):                  -4.708487e-06  -1.996926e-05  +6.286659e-05
```

A larger `λ` gives a smaller `v`, because a larger tree term needs a more negative logarithm to be balanced. The depth of the well, `V(v) = −Bv⁴/2`, is set by `e` and `v` alone.

#### Exercises

**Exercise 8.7.** Derive the minimum condition `ln(e²v²/μ²) = 1/3 − 8π²λ/(9e⁴)` and show that `V''(0) = 0`, so that the origin is not a local minimum in the usual sense but a point where `V` starts as `φ⁴ ln φ²`.

<details><summary>Answer</summary>

`V'` is given in the text. At small `φ`, `V ≈ Bφ⁴ ln φ²` dominates every polynomial term, and all derivatives up to the third vanish at `φ = 0`. Because `ln φ² → −∞`, the one-loop `V` is negative for small `φ ≠ 0`, however small `e` is: the origin is a local *maximum* in every direction, but an extremely flat one.

</details>

**Exercise 8.8.** Take `λ = 0` at the scale `μ`. Find `v` in units of `μ` at the CODATA `e`.

<details><summary>Answer</summary>

`ln(e²v²/μ²) = 1/3`, so `v = (μ/e)e^{1/6} = 3.302269 × 1.181360 = 3.901169μ`. A vanishing `λ` at one scale is not a special theory: by [§8.2.3](#823-the-renormalization-group-view) it is the same theory as `λ = 3e⁴/(8π²)` at the scale `μe^{1/6}`.

</details>

### 8.2.2 The Light Scalar

The curvature of `V` at the minimum is the scalar mass², and it comes out tied to the vector mass by a pure number.

#### The Mass Ratio

From `V = φ⁴(a + B ln φ²)`, differentiate twice:

    V' = φ³(4a + 4B ln φ² + 2B),
    V'' = 3φ²(4a + 4B ln φ² + 2B) + 8Bφ².

At the minimum the bracket vanishes, so `V''(v) = 8Bv²`. Hence

    m_S² = 8Bv² = 3e⁴v²/(8π²),    m_S²/m_V² = (3e⁴v²/8π²)/(e²v²) = 3e²/(8π²) = 3α/(2π),

using `e² = 4πα`. The ratio depends on neither `λ` nor `μ`. At `α = 1/137`, `m_S ≈ 0.059 m_V`: the scalar is seventeen times lighter than the photon it gave a mass to.

Why so light? The scalar mass is the curvature of a potential whose depth comes entirely from a loop, while the vector mass `eφ` is a tree-level effect, so the squared masses differ by one loop factor. The scalar is the pseudo-dilaton of the broken scale invariance: its mass can only come from the loop that breaks it.

**Example 8.15** (The light scalar). At the CODATA `α`, and over a range of `e` and `λ`:

```text
--- Example 8.15: The light scalar
  m_S^2/m_V^2 = 3.484232e-03, 3 alpha/(2 pi) = 3.484229e-03, m_S/m_V = 0.05903
   e        lam/(3e^4/8pi^2)    v           m_S^2/m_V^2     3e^2/(8 pi^2)
  0.1000    0.3                    11.2374   3.799548e-04    3.799544e-04
  0.1000    1.0                    10.0000   3.799548e-04    3.799544e-04
  0.3028    0.3                     3.7109   3.484232e-03    3.484229e-03
  0.3028    1.0                     3.3023   3.484232e-03    3.484229e-03
  0.6000    0.3                     1.8729   1.367837e-02    1.367836e-02
  0.6000    1.0                     1.6667   1.367837e-02    1.367836e-02
```

The numerical ratio matches `3e²/(8π²)` to `10⁻⁶` relative, the accuracy of the finite-difference `V''`, for every `e` and both values of `λ`, while `v` changes.

#### Tree Against Loop

It is tempting to say that the loop "beats" the tree term, which would signal a breakdown of perturbation theory. It does not. At the minimum the tree term is `λv⁴/24` and, by the minimum condition, the loop term is `−(B/2 + λ/24)v⁴`. Their sum is `−Bv⁴/2`, and

    tree/loop = −(λ/24)/(B/2 + λ/24),

which lies between −1 and 0 for any `λ > 0`. The two terms are always of the same order. Nothing is out of control: `λ` is itself of order `e⁴`, the logarithm is of order one for `μ ≈ m_V`, and two loops are smaller by `e²/(16π²)`. The tree term is small, not the loop term large.

**Example 8.16** (Tree term against loop term at the minimum).

```text
--- Example 8.16: Tree term against loop term at the minimum
  tree lam v^4/24 = 1.583143e-03, loop = -3.957859e-03, ratio tree/loop = -0.400000
  V(v) = -2.374715e-03 = -B v^4/2 = -2.374715e-03
  lam = 0.3 x 3e^4/(8 pi^2): tree/loop = -0.166667, -(lam/24)/(B/2 + lam/24) = -0.166667
  lam = 2.0 x 3e^4/(8 pi^2): tree/loop = -0.571429, -(lam/24)/(B/2 + lam/24) = -0.571429
```

For `λ = 3e⁴/(8π²)`, `λ/24 = B/3` and the ratio is `−2/5`. It changes with `λ` only because `μ` was held fixed; [§8.2.3](#823-the-renormalization-group-view) shows that changing `λ` at fixed `μ` is changing `μ`, which reshuffles "tree" and "loop" without changing their sum.

#### Exercises

**Exercise 8.9.** Compute `m_S²/m_V²` for scalar QED at `e = 1`.

<details><summary>Answer</summary>

`3/(8π²) = 0.037995`. `scalar_qed_masses(1.0, 3/(8π²))` agrees to `1 × 10⁻⁶` relative; `m_S/m_V = 0.195`.

</details>

**Exercise 8.10.** Show that `V(v) = −m_S²v²/16`, and interpret the depth of the well in terms of the scalar mass.

<details><summary>Answer</summary>

`V(v) = −Bv⁴/2` and `m_S² = 8Bv²`, so `V(v) = −(m_S²/8)v²/2 = −m_S²v²/16`. For a classical quartic double well the same relation reads `V_min = −m_S²v²/8`; the radiative well is half as deep for the same curvature and minimum, because `φ⁴ ln φ²` is flatter near the origin than `−φ²`.

</details>

### 8.2.3 The Renormalization Group View

`V_eff` is the vacuum energy density as a function of the field, so it cannot depend on the arbitrary scale `μ`: the explicit `ln μ²` in `V₁` must be compensated by running couplings. This reproduces the β functions of [Chapters 5](05-phi4-renormalization.md) and [6](06-renormalization-group.md) and explains where the radiative minimum comes from.

#### μ-Independence and the β Function

Take massless `O(N)` φ⁴ theory, `V = (λ/4!)(φ²)²` with `N` real components. Its fluctuation masses at the point `(φ, 0, …, 0)` are the eigenvalues of `∂²V/∂φ_a∂φ_b = (λ/6)(δ_ab φ² + 2φ_aφ_b)`: `λφ²/2` once (radial) and `λφ²/6` `N − 1` times (angular). Since `μ ∂/∂μ` of `m⁴ ln(m²/μ²)/(64π²)` is `−m⁴/(32π²)`,

    μ ∂V₁/∂μ = −(φ⁴/32π²)[(λ/2)² + (N − 1)(λ/6)²] = −(N + 8)λ²φ⁴/(36 · 32π²).

At one loop the field is not renormalized in this theory, so the only way to cancel this is through the tree term: `μ dV/dμ = (β/24)φ⁴ + μ∂V₁/∂μ = 0` requires

    β(λ) = μ dλ/dμ = (N + 8)λ²/(48π²) = (N + 8)λ²/(3 · 16π²),

which is the one-loop β function of [Chapter 5](05-phi4-renormalization.md#541-the-β-function-from-the-bare-coupling), `3λ²/(16π²)` for `N = 1`. The effective potential knows the β function: its logarithms are the running coupling in disguise.

**Example 8.17** (The effective potential knows the beta function). The program differentiates the one-loop sum numerically in `μ` at `φ = 1`, `λ = 0.5`, and compares `−24 μ∂V₁/∂μ` with `phi4_beta_one_loop`:

```text
--- Example 8.17: The effective potential knows the beta function
massless O(N) phi^4, V = lam (phi^2)^2/24 + one loop; beta from mu dV/dmu = 0 at phi = 1
  N = 1: beta from V1 = 0.00474943   phi4_beta_one_loop = 0.00474943   (N+8) lam^2/(48 pi^2) = 0.00474943
  N = 2: beta from V1 = 0.00527714   phi4_beta_one_loop = 0.00527714   (N+8) lam^2/(48 pi^2) = 0.00527714
  N = 4: beta from V1 = 0.00633257   phi4_beta_one_loop = 0.00633257   (N+8) lam^2/(48 pi^2) = 0.00633257
```

The `N + 8` counts the loops: 9 units from the radial mode and one from each angular mode. In scalar QED the same argument applied to the photon loop gives `β_λ ⊃ 24 × 6e⁴/(64π²) = 9e⁴/(4π²)`: the photon loop drives `λ` up as `μ` grows, independently of `λ`.

**Example 8.18** (Changing μ moves λ, not the vacuum). Run `λ` with its `e⁴` term, `λ(μ) = λ(1) + (9e⁴/4π²) ln μ` (the `e²λ` and `λ²` terms of the full β function are of order `e⁶` and `e⁸` here), and minimize at three different `μ`:

```text
--- Example 8.18: Changing mu moves lambda, not the vacuum
scalar QED: mu dlam/dmu = 9 e^4/(4 pi^2) = 1.9170e-03 (e^4 term)
  mu = 0.5: lam(mu) = -1.009289e-03   v = 3.302269   m_S^2 = 3.484232e-03
  mu = 1.0: lam(mu) = 3.195081e-04   v = 3.302269   m_S^2 = 3.484232e-03
  mu = 2.0: lam(mu) = 1.648305e-03   v = 3.302269   m_S^2 = 3.484232e-03
```

The vacuum and the scalar mass do not move. The coupling does, and at `μ = 0.5` it is even negative: the sign of `λ` says nothing about stability unless we say at which scale it is defined. Analytically, `8π²λ(μ)/(9e⁴)` grows by exactly `ln μ²`, cancelling the `−ln μ²` in `ln(e²v²/μ²)`. Changing `λ` at fixed `μ` in Example 8.16 was the same as changing `μ`: there is one theory for each `e`, with one scale `v`.

#### The Running Quartic Turns Negative

The RG view gives a picture of the minimum. Define the effective quartic coupling at field `φ` by `V = λ_eff(φ)φ⁴/24`:

    λ_eff(φ) = λ + 24B[ln(e²φ²/μ²) − 5/6].

To this order it is the running coupling at a scale of order `eφ = m_V(φ)`: probing the potential at field `φ` probes the theory at the mass of the heaviest particle in the background. As `φ` decreases, `λ_eff` falls, crosses zero at some `φ₀`, and turns negative, and there `V < 0`. The minimum condition reads `λ_eff(v) = −12B`, and since `λ_eff` changes by `24B` per unit of `ln φ²`, the minimum sits half a unit of `ln φ²` below the zero,

    v = φ₀ e^{−1/4}.

The radiative minimum is the place where the running quartic, followed down to low scales, has just turned negative. Running couplings are a zoom lens, and zooming out on scalar QED, the scalar self-repulsion first fades and then becomes an attraction; the field condenses where the attraction appears.

**Example 8.19** (The minimum sits where the running quartic has turned negative).

```text
--- Example 8.19: The minimum sits where the running quartic has turned negative
  lam_eff(phi) = 24 V/phi^4: at phi = v: -4.792622e-04 = -12 B = -4.792622e-04
  V(phi0) = 0 at phi0 = 4.240197;  v/phi0 = 0.778801,  exp(-1/4) = 0.778801
```

#### Pure φ⁴: A Minimum Outside Perturbation Theory

Remove the photon and try the same trick on massless φ⁴ theory with `N = 1`. Now `m²(φ) = λφ²/2`, and

    V = λφ⁴/4! + (λ²φ⁴/256π²)[ln(λφ²/(2μ²)) − 3/2].

With `B' = λ²/(256π²)` the same algebra gives a minimum at `ln(λv²/(2μ²)) = 1 − 32π²/(3λ)`. For small `λ` this logarithm is of order `1/λ`, so the one-loop term `λ² ln` matches the tree term `λ` only *because* the logarithm is huge. That is fatal: the two-loop term `λ³ ln²`, and every leading logarithm `λ^{n+1} lnⁿ`, is also of order `λ`. The expansion parameter at the minimum, `(3λ/16π²) × ln = 3λ/16π² − 2`, is about −2 for every small `λ`. In scalar QED two orders of perturbation theory competed with a logarithm of order one; here perturbation theory has broken down.

The renormalization group repairs this by summing the leading logarithms: the improved potential is `λ(t)φ⁴/24` with `t = ln(φ/μ)` and the one-loop running coupling `λ(t) = λ/(1 − (3λ/16π²)t)` of [Chapter 6](06-renormalization-group.md#622-rg-improvement). Toward small `φ` (negative `t`) this coupling decreases but stays positive, so the improved potential has no minimum. The one-loop minimum of pure φ⁴ is an artefact.

**Example 8.20** (Pure φ⁴: a minimum outside perturbation theory). The program finds the would-be minimum numerically in the variable `ln φ²` (`v⁴` would underflow double precision), checks the closed form, and evaluates the running coupling there with `phi4_running_coupling`:

```text
--- Example 8.20: Pure phi^4: a minimum outside perturbation theory
massless phi^4 at one loop: ln(lam v^2/(2 mu^2)) = 1 - 32 pi^2/(3 lam) at the would-be minimum
   lam    log at minimum     (3 lam/16 pi^2) x log   ln(v/mu)       lam(mu = v), one-loop running
   0.1     -1051.7578        -1.998100          -524.3810     0.050095
   0.5      -209.5516        -1.990501          -104.0826     0.251425
   1.0      -104.2758        -1.981002           -51.7913     0.504053
```

The "minimum" sits at `v ≈ μe^{−524}` for `λ = 0.1`, the expansion parameter there is −2 whatever `λ` is, and the running coupling at that scale is about `λ/2`, still positive. In scalar QED with `μ = m_V` the logarithm at the minimum is zero (Example 8.13). A minimum is trustworthy only if some choice of `μ` makes the logarithms at it small.

#### Exercises

**Exercise 8.11.** Evaluate the one-loop β-function coefficient `(N + 8)/(48π²)` for `N = 4`, the case of the Standard Model Higgs doublet, and check it with `phi4_beta_one_loop(1, 4)`.

<details><summary>Answer</summary>

`12/(48π²) = 1/(4π²) = 0.025330`. The module gives `(N + 8)λ²/(3 · 16π²) = 12/(48π²)`, the same.

</details>

**Exercise 8.12.** For pure φ⁴, show that at the one-loop minimum `(3λ/16π²) ln(λv²/2μ²) = 3λ/16π² − 2` exactly, and explain why the RG-improved potential has no minimum.

<details><summary>Answer</summary>

Multiply `ln(λv²/2μ²) = 1 − 32π²/(3λ)` by `3λ/16π²`: `3λ/16π² − 2`. The improved potential `λ(t)φ⁴/24` is positive for all `φ` because `λ(t) = λ/(1 − 3λt/16π²) > 0` for every `t < 0`; at large positive `t` it runs into the Landau pole of [Chapter 6](06-renormalization-group.md), which is a statement about the ultraviolet, not about a vacuum.

</details>

## 8.3 Convexity and the Maxwell Construction

Every picture of symmetry breaking shows a double well. The exact effective potential can never look like that: it is convex, because variances are positive. This sub chapter proves it, computes an exact convex `Γ` in zero dimensions, and explains the flat bottom between the minima.

### 8.3.1 Why the Exact Γ Is Convex

Convexity is a property of the Legendre transform, and it holds for any theory whatever its potential.

#### Variances Are Positive

Take one variable for clarity, `Z(J) = ∫dφ e^{−S(φ) + Jφ}` and `W = ln Z`. Differentiate twice:

    W'(J) = ⟨φ⟩_J,    W''(J) = ⟨φ²⟩_J − ⟨φ⟩_J² = ⟨(φ − ⟨φ⟩_J)²⟩_J ≥ 0.

`W''` is the variance of `φ` in the ensemble tilted by `J`, so `W` is convex. In field theory the same computation gives `δ²W/δJδJ` as the connected two-point function, a positive operator. The generating functional is a moment-generating function, and moment-generating functions of real variables have convex logarithms.

Now the Legendre transform. With `φ_c = W'(J)` and `Γ(φ_c) = Jφ_c − W(J)`,

    Γ'(φ_c) = J,    Γ''(φ_c) = dJ/dφ_c = 1/W''(J) > 0.

So `Γ` is convex wherever some real `J` reaches. The source knob and the field knob turn in the same direction: a larger source always produces a larger mean field. A non-convex `Γ` would need the source turned down somewhere to raise the field, which no ensemble can do.

**Example 8.21** (Variances make W convex and Γ convex). For the zero-dimensional double well of the next topic, `Z(J) = ∫dφ e^{−Ns(φ) + Jφ}` with `s(φ) = −φ²/2 + φ⁴/4` and `N = 10`, the program finds by its own quadrature the source that gives `φ_c = 0.3`, and compares `W''` with the variance, and `Γ''/N` from `double_well_effective_action_0d` with `1/(NW'')`:

```text
--- Example 8.21: Variances make W convex and Gamma convex
N = 10, phi_c = 0.3: J = 0.355037
  W''(J): second difference 0.7942703   variance <phi^2> - <phi>^2 0.7942704
  Gamma''/N: second difference of Gamma/N 0.1259017   1/(N W'') 0.1259017   module 0.1259017
```

At `φ_c = 0.3` the classical curvature is `s''(0.3) = −0.73`, negative. The exact curvature `Γ''/N = 0.126` is positive.

#### The Zero-Dimensional Double Well

Zero dimensions make the statement exact and the computation cheap. Take

    Z(J) = ∫dφ e^{−N s(φ) + Jφ},    s(φ) = −φ²/2 + φ⁴/4,

with minima at `φ = ±1`, `s(±1) = −¼`, and inflection points at `±1/√3`. `N` multiplies the action, so it plays the volume of a field theory (`S = Ω × potential` for constant fields), or `1/ħ`; large `N` is the classical, infinite-volume limit. `double_well_effective_action_0d(phi_c, n)` finds `J` by root finding on `⟨φ⟩_J = φ_c` and returns `Γ/N` and `Γ''/N = 1/(N·W'')`. The measure `dφ` is not normalized, so `Γ` carries an `N`-dependent additive constant.

**Example 8.22** (The exact Γ of a double well).

```text
--- Example 8.22: The exact Gamma of a double well
s(phi) = -phi^2/2 + phi^4/4 (classical s: 0 at phi = 0, -0.109375 at 0.5; s''(0) = -1)
  N =   1: Gamma(0)/N = -1.362293, Gamma(0.5)/N = -1.239499, Gamma''(0)/N = 0.959880
  N =  10: Gamma(0)/N = -0.271933, Gamma(0.5)/N = -0.256934, Gamma''(0)/N = 0.114763
  N = 100: Gamma(0)/N = -0.239708, Gamma(0.5)/N = -0.238386, Gamma''(0)/N = 0.010104
  N = 10: min Gamma''/N over phi_c in [-0.9, 0.9] = 0.114763
  N x Gamma''(0)/N = 0.9599, 1.1476, 1.0104  (-> 1)
  gap Gamma(0.5) - Gamma(0): 0.1228, 0.1500, 0.1322
```

The classical `s` has a hump at the origin, `s(0) = 0` above `s(0.5) = −0.109`. The exact `Γ` has the opposite order, `Γ(0) < Γ(0.5)`, and its curvature at the origin is `+0.96`, `+0.11` and `+0.010` against the classical −1, flattening like `1/N`. At `N = 10` the smallest curvature on the grid is at the origin, still positive. The gap `Γ(0.5) − Γ(0)` does not grow with `N`, so per unit of `N` it shrinks, from `0.015` to `0.0013`: in the infinite-volume limit `Γ/N` is flat between the wells, at the depth `−¼`.

#### Exercises

**Exercise 8.13.** Prove `W'' = ⟨φ²⟩_J − ⟨φ⟩_J²` from `W = ln Z`, and state the field-theory version.

<details><summary>Answer</summary>

`W' = Z'/Z = ⟨φ⟩_J`, and `W'' = Z''/Z − (Z'/Z)² = ⟨φ²⟩_J − ⟨φ⟩_J²`. In field theory `δ²W/δJ(x)δJ(y) = ⟨φ(x)φ(y)⟩_J − ⟨φ(x)⟩_J⟨φ(y)⟩_J`, the connected propagator, whose integral against any real test function `f` is the variance of `∫fφ` and so is non-negative.

</details>

**Exercise 8.14.** At large `N`, show that `⟨φ²⟩ ≈ 1 − 1/N` at `J = 0`, so that `N · Γ''(0)/N ≈ 1 + 1/N`. Compare with Example 8.22 at `N = 100`.

<details><summary>Answer</summary>

Near `φ = 1` write `φ = 1 + y`, `s = −¼ + y² + y³ + y⁴/4`, so `s'' = 2`, `s''' = 6`. The Gaussian gives `⟨y²⟩ = 1/(2N)`, and the cubic term shifts the mean, `⟨y⟩ = −s'''/(2N s''²) = −3/(4N)`. Then `⟨φ²⟩ = 1 + 2⟨y⟩ + ⟨y²⟩ = 1 − 1/N`, the same in the other well, and `Γ''(0) = 1/⟨φ²⟩ ≈ 1 + 1/N`. At `N = 100` this is 1.0100 against the exact 1.0104; the rest is `O(1/N²)`.

</details>

### 8.3.2 The Flat Bottom

The exact `Γ/N` between the wells approaches a constant. Two calculations make this precise: the Laplace method for the depth, and a mixture of two vacua for the shape.

#### Two Saddles and the Laplace Estimate

At `J = 0` the symmetry gives `φ_c = 0`, so `Γ(0) = −W(0) = −ln Z(0)`. For large `N` the integral is dominated by the two minima, each a Gaussian of curvature `Ns''(±1) = 2N`. The Laplace method (the real-exponent version of the stationary phase of the advanced quantum mechanics book, §8.4.1) gives

    Z(0) ≈ 2 · e^{N/4} √(2π/(2N)) = 2 e^{N/4} √(π/N),

and therefore

    Γ(0)/N ≈ −¼ − [ln 2 + ½ ln(π/N)]/N.

The leading term is the depth of the wells, `ln 2` is the entropy of two wells instead of one, and `½ ln(π/N)` is the width of each. At the next order the standard Laplace correction factor `1 + [5s'''²/(24s''³) − s''''/(8s''²)]/N`, with `s'' = 2`, `s''' = s'''' = 6`, is `1 + 3/(4N)`, which lowers `Γ(0)/N` by `3/(4N²)`.

**Example 8.23** (Two saddles and the Laplace estimate).

```text
--- Example 8.23: Two saddles and the Laplace estimate
   N      exact Gamma(0)/N    Laplace -1/4 - (ln 2 + ln(pi/N)/2)/N    difference     -3/(4 N^2)
    100   -0.2397076           -0.2396293                         -7.828e-05     -7.500e-05
   1000   -0.2478124           -0.2478116                         -7.530e-07     -7.500e-07
```

The difference is the predicted `−3/(4N²)` to 4% at `N = 100` and 0.4% at `N = 1000`. The exact `Γ(0)/N` tends to `−¼`: the origin, classically at the top of the hump, costs nothing extra per unit volume.

#### A Mixture of Two Vacua

How can the field average to `0.5` at the cost of the wells' minimum? Not by sitting at `φ = 0.5`, but by spending some of its time in each well. A small source tilts the wells, weighting the right one by `e^{+J}` and the left by `e^{−J}`, so for large `N`

    φ_c ≈ (e^J − e^{−J})/(e^J + e^{−J}) = tanh J,    so    J ≈ artanh(φ_c),

a finite source, independent of `N`, and the weight in the right well is `(1 + φ_c)/2`. Since `Γ' = J` stays finite while `Γ` itself is of order `N`, `Γ/N` has zero slope between the wells: flat. What remains of order one is the cost of choosing the proportions. Integrating `Γ' = artanh φ_c` from 0,

    Γ(φ_c) − Γ(0) → ½(1 + φ_c) ln(1 + φ_c) + ½(1 − φ_c) ln(1 − φ_c),

the entropy lost by fixing the proportions at `(1 ± φ_c)/2` instead of ½ : ½, `ln 2 − S_mix`, with `S_mix` the entropy of mixing. As `N → ∞`, `Γ/N` becomes the convex hull of `s`: `s` outside the wells, flat at `−¼` between them. This is the Maxwell construction. Water boiling at fixed pressure does not pass through homogeneous states of intermediate density; it is a mixture of liquid and vapour, and its free energy against the average density is the straight line between the phases.

**Example 8.24** (A mixture of two vacua). The program finds `J` for `φ_c = 0.5` by its own quadrature, measures the weight at `φ > 0`, and compares `Γ(0.5) − Γ(0)` (not divided by `N`) with the lost mixing entropy:

```text
--- Example 8.24: A mixture of two vacua
phi_c = 0.5: J -> artanh(phi_c) = 0.549306, weight in the right well -> (1 + phi_c)/2 = 0.75
N Gamma gap -> lost mixing entropy (1+p)/2 ln(1+p) + (1-p)/2 ln(1-p) = 0.130812
     N        J          weight phi > 0    Gamma(0.5) - Gamma(0)
     10    0.629009    0.753378          0.149990
    100    0.555002    0.750512          0.132174
   1000    0.549854    0.750050          0.130943
```

All three columns converge to the mixture values, with `O(1/N)` corrections. In `d` dimensions the mixture is a pattern of domains, and its cost is the tension of the domain walls, of order `L^{d−1}`, which per unit volume still vanishes as `L → ∞`. A ferromagnet below the Curie point does the same at zero field: an intermediate magnetization is a pattern of oppositely magnetized domains.

#### Exercises

**Exercise 8.15.** Use the Laplace estimate for `Γ(0)/N` at `N = 1000` and compare with the exact Legendre transform.

<details><summary>Answer</summary>

`−¼ − (ln 2 + ½ ln(π/1000))/1000 = −0.247812`. The exact value is −0.247812, and the difference, `−7.5 × 10⁻⁷`, is the `−3/(4N²)` of the next Laplace term.

</details>

**Exercise 8.16.** Evaluate the large-`N` limit of `Γ(0.9) − Γ(0)` and explain why it stays finite as `φ_c → 1`.

<details><summary>Answer</summary>

`½(1.9 ln 1.9 + 0.1 ln 0.1) = 0.494632`. At `φ_c → 1` the mixture becomes pure (all weight in the right well), and the whole mixing entropy `ln 2 = 0.693` of the symmetric state is lost: the cost of one choice out of two. Beyond `φ_c = 1` the field must leave the well's minimum, the cost becomes of order `N`, and `Γ/N` rejoins `s`.

</details>

### 8.3.3 Where It Fails: Complex One-Loop Potentials

The loop expansion builds `Γ` from the classical action and its curvature. Where the curvature is negative, it builds a non-convex function, and at one loop it takes the logarithm of a negative number.

#### The Loop Expansion Is Not Convex

In zero dimensions the one-loop `Γ` is, from [§8.1.2](#812-the-one-loop-potential) with the bare measure,

    Γ₁loop/N = s(φ) + ½ ln(N s''(φ)/2π)/N,

which is `double_well_one_loop_action_0d`. Between the inflection points `s'' < 0`, the logarithm has an imaginary part `iπ`, and `Im Γ/N = π/(2N)`. The loop expansion treats `φ` as a stable vacuum; there it is a saddle of the action, and the `iπ` is what the Gaussian formula returns when asked about an unstable direction.

**Example 8.25** (The one-loop Γ is complex where s'' < 0).

```text
--- Example 8.25: The one-loop Gamma is complex where s'' < 0
phi = 0, N = 10: one-loop Gamma/N = 0.023235 + 0.157080i   exact -0.271933
phi = 1.2, N =  10: one-loop -0.118366 (imaginary part 0)   exact -0.118921   difference -5.55e-04
phi = 1.2, N = 100: one-loop -0.181764 (imaginary part 0)   exact -0.181769   difference -5.04e-06
```

At the origin the one-loop value has the wrong real part (above `s(0) = 0`, while the exact value is below `−¼`) and an imaginary part `π/20`. Outside the wells, at `φ = 1.2`, where `s'' > 0`, the one-loop value is real and good to `O(1/N²)`: the error falls a hundredfold from `N = 10` to `N = 100`. The loop expansion is reliable exactly where the classical potential is convex.

#### The Imaginary Part as a Decay Rate

In four dimensions, a field-dependent mass² can be negative: in a double well `m²(φ) = V''(φ) < 0` between the inflection points. Then `ln(m²/μ²)` has an imaginary part `iπ`, and

    |Im V₁| = π m⁴(φ)/(64π²) = m⁴(φ)/(64π).

Only the modes with `k² < |m²|` give the logarithm a negative argument, each contributing `iπ/2`. The four-ball of radius `|m|` has volume `π²m⁴/2`, so `Im V₁ = (π/2)(π²m⁴/2)/(2π)⁴ = m⁴/(64π)`. The imaginary part counts the unstable long-wavelength modes: about a homogeneous state on the hump, fluctuations longer than `1/|m|` grow exponentially, as in spinodal decomposition. No ultraviolet mode enters, so the imaginary part is regulator independent and the same for any `c`.

Weinberg and Wu (1987) showed that `2|Im V₁|` is the decay rate per unit volume of the homogeneous state at `φ`: in real time its persistence amplitude goes like `e^{−iVΩT}`, and an imaginary part of `V` makes the modulus decay. It is not a correction to an energy and must not be minimized. On the hump a homogeneous state does not stay homogeneous.

**Example 8.26** (Im V₁ counts the unstable modes). At `m² = −1`:

```text
--- Example 8.26: Im V1 counts the unstable modes
m^2(phi) = -1: Im V1 = 0.00497359   (pi/2) x (modes with k^2 < |m^2|) = 0.00497359   m^4/(64 pi) = 0.00497359
  gauge-boson c = 5/6: Im V1 = 0.00497359;  decay rate per volume 2|Im V1| = 0.00994718
```

The module's principal branch gives `Im V₁ = +m⁴/(64π)`; the sign of an imaginary part depends on the `iε` prescription, the rate on its magnitude. The one-loop `V_eff` is reliable only where every `m²(φ) > 0` and the logarithms are small. Near the origin of a double well it is neither.

#### Exercises

**Exercise 8.17.** Compute the decay rate per unit volume of the homogeneous state whose fluctuation mass² is `m² = −4μ²`.

<details><summary>Answer</summary>

`2|Im V₁| = 2 × 16μ⁴/(64π) = μ⁴/(2π) = 0.159155μ⁴`. The rate grows like `|m²|²`: the deeper into the spinodal region, the more modes are unstable and the faster they grow.

</details>

**Exercise 8.18.** Is the one-loop potential of massless scalar QED ever complex?

<details><summary>Answer</summary>

No. The photon's `m_V² = e²φ²` is non-negative for every `φ`, and the scalar masses `λφ²/2` and `λφ²/6`, if they were kept, are non-negative for `λ > 0`. The Coleman–Weinberg potential is real everywhere; its non-convexity near the origin is a real, not complex, failure, and the exact `V_eff` would again be flat inside the circle `|φ| < v` in the infinite-volume limit.

</details>

## 8.4 Goldstone's Theorem from the Effective Action

At tree level, Goldstone's theorem follows from differentiating the invariance of the classical potential twice (the quantum field theory book, §12.2.1). The same two differentiations applied to `V_eff` prove it to all orders, because they use nothing but the symmetry of `Γ`.

### 8.4.1 The Symmetry of Γ

If the action and the measure are invariant under a linear transformation of the fields, so is `Γ`: a change of variables carries the symmetry from `S` to `W`, and the Legendre transform from `W` to `Γ`. [Chapter 11](11-anomalies-instantons.md#1113-the-anomaly-in-the-measure) shows what happens when the measure is not invariant.

#### A Ward Identity for V_eff

Let the fields `φ_a` transform as `δφ_a = θ T_ab φ_b`, with `T` a real antisymmetric generator. Invariance of `V_eff` under this change, for every `φ`, reads

    (∂V/∂φ_a) T_ab φ_b = 0.

Differentiate with respect to `φ_c`:

    (∂²V/∂φ_c∂φ_a) T_ab φ_b + (∂V/∂φ_a) T_ac = 0.

At a minimum `v` the first derivatives vanish, and what is left is

    M²_ca (T v)_a = 0,    M²_ca = ∂²V_eff/∂φ_c∂φ_a |_v.

Every generator that moves the vacuum, `Tv ≠ 0`, gives a zero eigenvector of the mass matrix (Goldstone, Salam and Weinberg 1962). Since `M²` from `V_eff` is the exact inverse propagator at zero momentum, the zero eigenvalue is a massless particle to all orders: only the symmetry of `V_eff` was used, so no loop can lift it. Moving along the valley floor costs nothing.

**Example 8.27** (The Hessian of V_eff at the scalar-QED minimum). `potential_hessian` differentiates the one-loop potential of [§8.2](#82-radiative-symmetry-breaking) as a function of the two real components `(φ₁, φ₂)` by central differences:

```text
--- Example 8.27: The Hessian of V_eff at the scalar-QED minimum
Hessian at (v, 0), in units of m_S^2:
  [[+0.999999, +0.000000], [+0.000000, +0.000000]]
  eigenvalues 0 m_S^2 (to 1e-5) and 1.00000 m_S^2
```

The radial direction has curvature `m_S²`, the angular direction none. The potential came out of a loop, and the flat direction survived the loop, as the theorem says. The angular curvature of any `O(2)`-symmetric function at `(φ, 0)` is `V'(φ)/φ`, which vanishes exactly where `V'` does.

#### The Zero Mode Points Along Tv

The theorem says more than "there is a zero eigenvalue": it names the eigenvector, `Tv`, the direction in which the symmetry moves the vacuum. Choosing a different vacuum on the circle `|φ| = v` rotates the eigenvector with it.

**Example 8.28** (The zero mode points along Tv). At the vacuum `v(cos θ, sin θ)` with `θ = 0.7`, the generator of `O(2)` gives `Tv = v(−sin θ, cos θ)`:

```text
--- Example 8.28: The zero mode points along T v
vacuum at angle theta = 0.7: (phi1, phi2) = (2.525714, 2.127380)
  eigenvalues/m_S^2: |lowest| < 1e-6, 1.00000;  |<zero mode, T v/|T v|>| = 1.00000000
```

The zero mode is tangent to the circle of vacua. A marble in the brim of a hat rolls around the brim for free.

#### Exercises

**Exercise 8.19.** For `V = U(φ²)` with `N` components, show that the Hessian is `2U'δ_ab + 4U''φ_aφ_b`, and derive from it the radial and angular masses at any point and at a minimum.

<details><summary>Answer</summary>

`∂V/∂φ_a = 2U'φ_a` and `∂²V/∂φ_a∂φ_b = 2U'δ_ab + 4U''φ_aφ_b`. Along `φ` the eigenvalue is `2U' + 4U''φ²`, and in each of the `N − 1` transverse directions it is `2U' = V'(φ)/φ`. At a minimum `U' = 0`, so the transverse masses vanish and the radial mass² is `4U''v²`. For `U = λu²/24` with `u = φ²`, away from a minimum, this gives `λφ²/2` and `λφ²/6`, the masses used in [§8.2](#82-radiative-symmetry-breaking).

</details>

**Exercise 8.20.** In scalar QED with `λ = 3e⁴/(8π²)`, evaluate the angular eigenvalue of the Hessian at `φ = 0.9v`, in units of `m_S²`. Why is it negative?

<details><summary>Answer</summary>

`V'(φ)/φ = φ²(3e⁴/16π²) ln(e²φ²/μ²)` for this `λ`. At `φ = 0.9v`, `e²φ² = 0.81μ²`, and dividing by `m_S² = 3e²/(8π²)μ²` gives `0.81 × ½ × ln 0.81 = −0.085342`. Inside the minimum `V' < 0`, so a sideways step, which increases `|φ|` at second order, lowers `V`: the Hessian of a point on the inner slope has a negative angular eigenvalue. It vanishes only on the circle of minima.

</details>

**Exercise 8.21.** The double well `s(φ)` of [Sub chapter 8.3](#83-convexity-and-the-maxwell-construction) has a symmetry `φ → −φ`. Does Goldstone's theorem predict a massless mode at `φ = 1`?

<details><summary>Answer</summary>

No. `Z₂` is discrete: it has no generator `T` and no infinitesimal transformation to differentiate. The curvature at `φ = 1` is `s''(1) = 2`, a massive mode. Discrete broken symmetries give degenerate vacua and domain walls, not Goldstone bosons.

</details>

### 8.4.2 Counting Goldstone Modes

The number of zero modes is the number of independent vectors `Tv`, which is a property of the symmetry group and the vacuum, not of the potential.

#### Broken Generators

If the symmetry group `G` has `dim G` generators and the vacuum is invariant under a subgroup `H` (the generators with `Tv = 0`), the vectors `Tv` span a space of dimension `dim G − dim H`. For `O(N)` broken to `O(N − 1)` by `v = (v, 0, …, 0)`, `dim O(N) = N(N − 1)/2` and

    dim O(N) − dim O(N − 1) = N(N − 1)/2 − (N − 1)(N − 2)/2 = N − 1.

**Example 8.29** (Counting broken generators of O(N)). The program builds the `N(N − 1)/2` generators, computes the rank of the set `{Tv}`, and counts the zero eigenvalues of the Hessian of the scalar-QED radial profile extended to `N` components:

```text
--- Example 8.29: Counting broken generators of O(N)
   N   generators   rank of {T v}   zero eigenvalues of the Hessian at (v, 0, ..., 0)
   2       1            1            1
   3       3            2            2
   4       6            3            3
   5      10            4            4
```

The rank and the count agree for every `N`.

#### The Photon Eats the Goldstone

In scalar QED the `U(1)` is gauged, and the would-be Goldstone mode is not a physical particle: it becomes the longitudinal polarization of the massive photon (the quantum field theory book, §12.3.3). The flat direction of `V_eff` remains, as Example 8.27 shows, because it is a direction in field space that a gauge transformation can undo.

A caution comes with gauge fields: `V_eff` off its minima depends on the gauge-fixing (our `c = 5/6` is the Landau-gauge value), but its values at the extrema, such as the vacuum energy, and the masses derived from them are physical. [Chapter 9](09-gauge-theories.md) introduces the ghost fields that complete the one-loop count in a general gauge.

**Example 8.30** (Degrees of freedom and the depth of the vacuum).

```text
--- Example 8.30: Degrees of freedom and the depth of the vacuum
  symmetric phase: complex scalar (2) + massless photon (2) = 4
  broken phase:    real scalar (1) + massive vector (3)     = 4
  m_V = e v = 1.000000 mu;  V(v) = -2.374715e-03 = -3/(128 pi^2) mu^4 = -2.374715e-03
```

The depth `V(v) = −Bv⁴/2 = −3e⁴v⁴/(128π²) = −3m_V⁴/(128π²)` is fixed by the vector mass alone, for every `λ`: the radiative vacuum has only one scale. With `λ = 3e⁴/(8π²)`, `m_V = μ`.

#### Exercises

**Exercise 8.22.** Repeat the Hessian test for an `O(4)`-symmetric potential with the same radial profile. How many zero eigenvalues appear at `(v, 0, 0, 0)`?

<details><summary>Answer</summary>

Three, one for each broken generator of `O(4) → O(3)`. In the Standard Model the Higgs doublet is four real fields, and these three are the modes eaten by `W±` and `Z`.

</details>

**Exercise 8.23.** The electroweak group `SU(2) × U(1)` (dimension 4) breaks to the electromagnetic `U(1)`. How many Goldstone modes appear, and where do they go?

<details><summary>Answer</summary>

`4 − 1 = 3`. The broken generators are gauged, so the three modes become the longitudinal polarizations of `W⁺`, `W⁻` and `Z`, as in Exercise 8.22.

</details>

## Further reading

- S. Coleman and E. Weinberg, *Radiative corrections as the origin of spontaneous symmetry breaking*, Physical Review D, 1973.
- E. J. Weinberg and A. Wu, *Understanding complex perturbative effective potentials*, Physical Review D, 1987.
- J. Goldstone, A. Salam and S. Weinberg, *Broken symmetries*, Physical Review, 1962.
- G. Jona-Lasinio, *Relativistic field theories with symmetry-breaking solutions*, Il Nuovo Cimento, 1964.
- S. Coleman, *Aspects of Symmetry*, Cambridge University Press, 1985.
- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed., Oxford University Press, 2002.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
