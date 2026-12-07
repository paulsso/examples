
## 5.4 Running, Decoupling and the Meaning of the Coupling

The scale `μ` entered as a bookkeeping device in §5.1.1, to keep the coupling dimensionless. It does not stay one. Requiring that physics not depend on it produces the β function, and the β function says how the effective strength of the interaction changes with the scale at which it is probed.

### 5.4.1 The β Function from the Bare Coupling

The bare coupling is a property of the regulated theory and knows nothing about `μ`. The renormalized coupling must therefore change with `μ` to compensate.

#### The Bare Coupling Does Not Know μ

At one loop in MS, with `Z = 1`, the definitions of §5.1.1 give

    λ_B = μ^ε (λ + aλ²/ε),     a = 3/(16π²).

Apply `μ d/dμ` at fixed `λ_B` and write `β(λ) = μ dλ/dμ`:

    0 = ε μ^ε (λ + aλ²/ε) + μ^ε (1 + 2aλ/ε) β.

The `O(λ)` terms, `ελ + β`, force `β = −ελ + β₀(λ)` with `β₀` of order `λ²`. Substituting, the `O(λ²)` terms are `aλ² − 2aλ² + β₀`, which vanish only if `β₀ = aλ²`. (The leftover `2aλβ₀/ε` is of order `λ³` and is discussed below.) Hence

    β(λ) = −ελ + 3λ²/(16π²) + O(λ³),

and at `d = 4`, `β = 3λ²/(16π²)`: the coupling grows as the scale increases. The pole's residue *is* the β function. In `d = 4 − ε`, `β` has a second zero at `λ* = 16π²ε/3`, the Wilson–Fisher fixed point that Chapters 6 and 7 use to compute critical exponents.

The truncated relation `λ + aλ²/ε` does not give `β` exactly. Solving it for `λ(μ)` and differentiating gives `−(ελ + aλ²)/(1 + 2aλ/ε) = −ελ + aλ² − 2a²λ³/ε + …`, with a spurious term of order `λ³/ε`. Two-loop diagrams supply a double pole `a²λ³/ε²` in `λ_B` that removes it, and so on at every order. If `β` were exactly `−ελ + aλ²`, the leading poles would sum to a geometric series, `λ_B μ^{−ε} = λ/(1 − aλ/ε)`, as one checks by differentiating. This is the first of 't Hooft's (1973) consistency conditions: the higher poles are fixed by the simple ones.

**Example 5.18** (The β function from the bare coupling). At `ε = 0.05` the program holds `λ_B` fixed, solves for `λ` at `μ = e^{±h}`, and differentiates numerically, once with the one-loop relation and once with the summed leading poles:

```text
--- Example 5.18: The beta function from the bare coupling
d = 4 - eps, eps = 0.05: lambda_B fixed, beta = mu d lambda/d mu by central difference
  lambda = 0.1: one-loop pole only -0.00482344   leading poles summed -0.00481002   -eps lambda + 3 lambda^2/16pi^2 = -0.00481002
  lambda = 0.5: one-loop pole only -0.02155827   leading poles summed -0.02025057   -eps lambda + 3 lambda^2/16pi^2 = -0.02025057
  d = 4: beta/lambda^2 = 3/(16 pi^2) = 0.01899772;  d = 4 - eps zero at 16 pi^2 eps/3 = 2.631895
```

With the leading poles summed, `β` is exactly `−ελ + 3λ²/16π²`. With the one-loop pole only, it is off by the `λ³/ε` term, small at `λ = 0.1` and 6.5% at `λ = 0.5`. The lesson is that `μ dλ_B/dμ = 0` must be applied order by order, consistently.

#### The Vertex Does Not Know μ

The same coefficient appears from the finite vertex. Each `B̄` contains `+ln μ²/16π²`, so at fixed `λ`,

    μ ∂Γ⁽⁴⁾/∂μ = −(λ²/2) · 3 · 2/(16π²) = −3λ²/(16π²),

independent of `s`, `t`, `u` and `m`. For the vertex, a physical quantity, to be independent of `μ`, the coupling must move: `β ∂Γ⁽⁴⁾/∂λ = β + O(λ³)` must cancel `−3λ²/16π²`, so `β = 3λ²/16π²`. This is the Callan–Symanzik equation of Chapter 6 in its simplest form.

**Example 5.19** (The vertex does not know μ). At `(s, t, u) = (3, 2, 1)` the program differentiates the vertex with respect to `μ` at fixed `λ`, then computes it from `(λ(1), μ = 1)` and from `(λ(10), μ = 10)` with `λ(10)` from the one-loop flow:

```text
--- Example 5.19: The vertex does not know mu
(s, t, u) = (3, 2, 1), m = 1: mu dGamma4/dmu at fixed lambda = -0.00474943;  -3 lambda^2/16pi^2 = -0.00474943
  lambda(1) =  0.5: lambda(10) = 0.51118051; Gamma4 with mu = 1: 0.50065416, with mu = 10: 0.50043374, difference -2.20e-04
  lambda(1) = 0.25: lambda(10) = 0.25276422; Gamma4 with mu = 1: 0.25016354, with mu = 10: 0.25013661, difference -2.69e-05
  difference ratio when lambda halves: 8.1860
```

The coupling moves by 2.2% between the two scales; the vertex by 0.04%, and that residue shrinks like `λ³`. The renormalization scale is like the reference point of a surveyor: moving it changes every coordinate, but not the distance between two landmarks.

#### Exercises

**Exercise 5.19.** From `λ_B = μ^ε(λ + aλ²/ε)`, derive `β = −ελ + aλ²`, and show that `λ_B = μ^ελ/(1 − aλ/ε)` gives it with no remainder.

<details><summary>Answer</summary>

The first part is in the text. For the second, with `F(λ) = λ/(1 − aλ/ε)`, `0 = εF + F′β` gives `β = −εF/F′ = −ελ(1 − aλ/ε) = −ελ + aλ²`, exactly.

</details>

**Exercise 5.20.** Find the nontrivial zero of `β` in `d = 4 − ε` for one field and for the `O(N)` model of Exercise 5.8. Evaluate it at `ε = 1` for `N = 1`, and for `N = 4` per unit `ε`. Is perturbation theory reliable there?

<details><summary>Answer</summary>

`λ* = 16π²ε/3 = 52.638ε` for `N = 1`, and `λ* = 3·16π²ε/(N + 8)`, which is `4π²ε = 39.478ε` for `N = 4`. At `ε = 1`, `λ* = 52.6` for `N = 1`. The loop expansion parameter at the fixed point is `λ*/16π² = 3ε/(N + 8)`, which is `1/3` for `N = 1` and `1/4` for `N = 4` at `ε = 1`: useful, but not small. Chapter 7 takes it up.

</details>

**Exercise 5.21.** Show that `μ ∂Γ⁽⁴⁾/∂μ` at fixed `λ` is independent of the momenta and the mass at one loop. Why must that be so for a mass-independent scheme?

<details><summary>Answer</summary>

`μ` enters each `B̄` only through `−ln(1/μ²)`, an additive `ln μ²/16π²`, so the derivative is `−(λ²/2)·3·2/16π²` whatever `s, t, u, m`. In a mass-independent scheme the counterterms, and hence the `μ` dependence they introduce, come from the ultraviolet pole, which knows nothing about masses or external momenta.

</details>

### 5.4.2 The MOM β Function and Decoupling

The MS-bar β function was derived from poles. The same information is in the measured amplitude, with an extra lesson: the coupling stops running below the mass of the particles in the loop.

#### The Slope of the Vertex

Differentiate the symmetric-point vertex with respect to `q`. Only `B̄(q²)` depends on it, and `q ∂/∂q ln(m² + x(1 − x)q²) = 2x(1 − x)q²/(m² + x(1 − x)q²)`, so

    q dΓ⁽⁴⁾/dq = (3λ²/16π²) ∫₀¹ dx x(1 − x)q²/(m² + x(1 − x)q²),

which `qfd.phi4_mom_beta(lam, q, m)` evaluates. Since `λ_MOM(q) = Γ⁽⁴⁾(q)`, this is the MOM β function at one loop, with no mention of `ε`. The integrand is `1 − 1/f` with `f` from §5.2.2, so the closed form follows from the integral already done: `q dΓ⁽⁴⁾/dq = (3λ²/16π²)[1 − (2/(ar)) ln((r + 1)/(r − 1))]` with `a = q²/m²`.

**Example 5.20** (The slope of the vertex). The program compares the module's quadrature with the closed form and with a finite difference of `phi4_symmetric_vertex`:

```text
--- Example 5.20: The slope of the vertex
q dGamma4/dq / lambda^2, lambda = 0.5, m = 1  (3/16 pi^2 = 0.01899772):
  q =     0.1: integral 0.00003160   closed form 0.00003160   fraction of 3/16pi^2: 0.0017
  q =     1.0: integral 0.00264414   closed form 0.00264414   fraction of 3/16pi^2: 0.1392
  q =    10.0: integral 0.01727460   closed form 0.01727460   fraction of 3/16pi^2: 0.9093
  q =  1000.0: integral 0.01899720   closed form 0.01899720   fraction of 3/16pi^2: 1.0000
  q = 10: finite difference of Gamma4 / lambda^2 = 0.01727460
```

At `q = m` the slope is 14% of its asymptotic value; at `q = 0.1m`, 0.17%; at `q = 10m`, 91%; and at `q = 1000m` the MS-bar coefficient `3/16π²` is reached to five digits.

#### The β Function from Two Amplitudes

An experimenter needs no derivative. Measure the vertex at two scales far above the mass, and divide the difference by `λ² ln(q₂/q₁)`.

**Example 5.21** (The β function from two amplitudes). With `λ = 0.5`, `m = 1`, at `q = 1000` and `2000`:

```text
--- Example 5.21: The beta function from two amplitudes
Gamma4(q = 1000) = 0.52805854, Gamma4(q = 2000) = 0.53135055
  [Gamma4(2000) - Gamma4(1000)] / (lambda^2 ln 2) = 0.01899743;  3/(16 pi^2) = 0.01899772
  mean of the closed-form slope over ln q: 0.01899743
```

Two amplitudes give `3/16π²` to `3 × 10⁻⁷`, and the small deficit is exactly the average of the slope over the interval, which has not quite reached its asymptote. This is the β function measured, not derived. Nothing divergent was used, only two finite amplitudes of the renormalized theory.

#### Decoupling

For `q ≪ m` expand the integrand: `x(1 − x)q²/m²` integrates to `q²/(6m²)`, so the slope vanishes like `(3λ²/16π²)q²/(6m²)`. A particle of mass `m` stops contributing to the running below `m`. This is the Appelquist–Carazzone (1975) decoupling theorem in its simplest form, and it is why the physics of atoms does not depend on top quarks except through a few renormalized parameters. The MOM scheme shows decoupling automatically because its coupling is an amplitude. MS-bar is mass-independent, so its `β = 3λ²/16π²` holds at every `μ`, even far below `m`, where the logarithms it resums are not really there. In MS-bar one handles a heavy particle by hand: below its mass one switches to an effective theory without it, matched to the full theory at `μ ≈ m`. Chapter 10 does exactly this with quark flavours in QCD.

**Example 5.22** (Decoupling below the mass). The program checks the small-`q` series, scans the mass at fixed `q`, and finds where the slope reaches half its asymptotic value:

```text
--- Example 5.22: Decoupling below the mass
fraction of the asymptotic slope at q << m, against q^2/(6 m^2):
  q/m =   0.1: fraction 1.663340e-03   q^2/(6m^2) = 1.666667e-03   ratio 0.998004
  q/m =  0.01: fraction 1.666633e-05   q^2/(6m^2) = 1.666667e-05   ratio 0.999980
  q = 1, m =  0.1: fraction 0.909299
  q = 1, m =  1.0: fraction 0.139182
  q = 1, m = 10.0: fraction 0.001663
  the slope reaches half its asymptotic value at q = 2.633622 m
```

The ratio approaches 1 as `1 − q²/(5m²)`, the next term of the series. The mass scan reproduces the slope at `q/m = 10`, `1` and `0.1`: the slope depends only on `q/m`. The crossover is broad, centred near `q ≈ 2.6m`, a little above `2m`, where the largest value `q²/4` of the momentum term `x(1 − x)q²` in `Δ` first exceeds `m²`. A zoom lens again: below the mass the heavy particle is out of focus and stops changing the picture.

#### Exercises

**Exercise 5.22.** Evaluate the fraction of the asymptotic slope at `q = 2m` in closed form.

<details><summary>Answer</summary>

`a = 4`, `r = √2`: `1 − (2/(4√2)) ln((√2 + 1)/(√2 − 1)) = 1 − (1/(2√2))·2 ln(1 + √2) = 1 − ln(1 + √2)/√2 = 0.376775`.

</details>

**Exercise 5.23.** Derive the next term of the small-`q` expansion, `q dΓ⁽⁴⁾/dq ≈ (3λ²/16π²)(q²/6m²)(1 − q²/5m²)`.

<details><summary>Answer</summary>

`x(1 − x)a/(1 + x(1 − x)a) = ax(1 − x) − a²x²(1 − x)² + …`, and `∫₀¹ x²(1 − x)² dx = 1/30`. So the integral is `a/6 − a²/30 = (a/6)(1 − a/5)`. The program checks it, with the following term `+3a²/70`.

</details>

**Exercise 5.24.** An MS-bar calculation at `μ = 0.01m` uses `β = 3λ²/16π²`. Is it wrong?

<details><summary>Answer</summary>

Not wrong, but inefficient. Predictions in MS-bar still decouple, because the explicit finite parts of the amplitudes contain `ln(m²/μ²)` terms that cancel the spurious running; but those logarithms are large at `μ ≪ m` and spoil perturbation theory. The cure is the effective theory: integrate out the heavy field, then run with the light fields' β function.

</details>

### 5.4.3 Where It Fails: The Bare Coupling Is Not the Measured Coupling

It is tempting to read `λ` in the Lagrangian as "the" coupling of the theory. With a cutoff instead of dimensional regularization the temptation is stronger, because the cutoff theory looks like a physical system with a bare coupling at the lattice scale. This section shows where that reading leads.

#### The Bare Coupling With a Cutoff

Impose the condition `Γ⁽⁴⁾(0, 0, 0) = λ` at zero momentum, with a hard cutoff `Λ`. At one loop `λ = λ_B − (3λ_B²/2)B_Λ(0)`, where `B_Λ(0) = [ln(1 + Λ²/m²) − Λ²/(Λ² + m²)]/16π²` is Chapter 4's `bubble_cutoff`. Inverting,

    λ_B(Λ) = λ + (3λ²/32π²) ln(Λ²/m²) + finite.

The bare coupling depends on the regulator and grows without bound as `Λ → ∞`. Summing the leading logarithms (Chapter 6 shows this is what the RG does) gives

    1/λ_B = 1/λ − (3/16π²) ln(Λ/m).

**Example 5.23** (The bare coupling with a cutoff). For `λ = 0.5`, `m = 1`:

```text
--- Example 5.23: The bare coupling with a cutoff
condition Gamma4(0, 0, 0) = lambda = 0.5, m = 1, hard cutoff Lambda:
  Lambda =   1e+01: one loop lambda_B = 0.508608   leading logs summed 0.511181
  Lambda =   1e+03: one loop lambda_B = 0.530433   leading logs summed 0.535112
  Lambda =   1e+06: one loop lambda_B = 0.563241   leading logs summed 0.575527
  Lambda =   1e+12: one loop lambda_B = 0.628857   leading logs summed 0.677932
  leading-log lambda_B diverges at ln(Lambda/m) = 16 pi^2/(3 lambda) = 105.2758, Lambda = 5.26e+45 m
```

The bare coupling creeps up logarithmically, and at `Λ ≈ 5 × 10⁴⁵ m` it would be infinite. Nothing measured has changed along the way: every row describes the same `Γ⁽⁴⁾(0) = 0.5`.

#### Triviality

Turn the relation around. Hold the bare coupling fixed at a positive value and let the cutoff grow:

    λ = 1/(1/λ_B + (3/16π²) ln(Λ/μ)) ≤ 16π²/(3 ln(Λ/μ)).

The bound is reached as `λ_B → ∞`. As `Λ → ∞` at any finite, positive `λ_B`, the renormalized coupling goes to zero. Removing the cutoff leaves a free theory. This is the *triviality* of `φ⁴` in four dimensions, proved rigorously by Aizenman (1981) for `d > 4` and by Aizenman and Duminil-Copin (2021) in `d = 4`.

**Example 5.24** (Triviality: the largest renormalized coupling).

```text
--- Example 5.24: Triviality: the largest renormalized coupling
lambda(mu) = 1/(1/lambda_B + (3/16pi^2) ln(Lambda/mu)) at leading log:
  Lambda/mu =   1e+03: lambda_B = 1 -> lambda = 0.883992;  lambda_B -> inf -> lambda_max = 7.620115
  Lambda/mu =   1e+06: lambda_B = 1 -> lambda = 0.792102;  lambda_B -> inf -> lambda_max = 3.810058
  Lambda/mu =   1e+16: lambda_B = 1 -> lambda = 0.588269;  lambda_B -> inf -> lambda_max = 1.428772
  Lambda/mu =  1e+100: lambda_B = 1 -> lambda = 0.186068;  lambda_B -> inf -> lambda_max = 0.228603
```

However strong the interaction at the cutoff, it is weak far below. Read physically, `φ⁴₄` is an effective theory, valid below some scale `Λ`, and the larger the window between `μ` and `Λ`, the weaker the coupling must be. The Higgs sector inherits this as an upper bound on its quartic coupling, and so on the Higgs mass, for a given scale of new physics. Leading-log formulas are not trustworthy near the pole, which is why Chapter 6 adds the two-loop term and finds that the two truncations disagree there; triviality itself is a non-perturbative statement.

The general lesson is the one this chapter began with. Even the finite renormalized couplings are conventions: `λ_MOM(10) = 0.5` and `λ_MS-bar(10) = 0.5045` describe the same theory (Example 5.15). Only amplitudes at specified momenta are measured. The QED analogue is the running of `α` in the quantum field theory book, §11.3.3, where vacuum polarization makes the effective charge grow with momentum; there too the coupling "at a scale" is a convention, and the measured quantities are cross sections.

#### Exercises

**Exercise 5.25.** For `λ = 1` at scale `μ`, find the scale at which the leading-log coupling diverges.

<details><summary>Answer</summary>

`ln(Λ/μ) = 16π²/3 = 52.638`, so `Λ ≈ 7.3 × 10²² μ`, the Landau pole that Chapter 6 quotes.

</details>

**Exercise 5.26.** A colleague says the triviality bound proves `φ⁴` theory is inconsistent. Correct the statement.

<details><summary>Answer</summary>

`φ⁴₄` with a cutoff is perfectly consistent; what fails is the continuum limit with a nonzero coupling. As an effective theory below `Λ` it makes accurate predictions with corrections suppressed by powers of `E/Λ` (Chapter 6). Triviality bounds the coupling, given `Λ`, or `Λ`, given the coupling.

</details>
