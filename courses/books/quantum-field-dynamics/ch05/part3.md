
## 5.3 Renormalization Conditions and Schemes

A counterterm must cancel the pole, but nothing fixes its finite part. Each rule for fixing it is a *renormalization scheme*, and each scheme gives the symbol `λ` a different meaning. This sub chapter imposes two schemes, converts between them, and shows that what they predict agrees.

### 5.3.1 Minimal Subtraction and MS-bar

The simplest rule subtracts as little as possible. It defines a coupling that has no direct experimental meaning, but which makes calculations short.

#### MS and MS-bar

In the *minimal subtraction* (MS) scheme of 't Hooft (1973), the counterterm is the pole alone. Three bubbles each contribute `−(λ²/2)(1/16π²)(2/ε)`, so

    δ_λ = 3λ²/(16π²ε)     (MS).

The *modified* scheme MS-bar (Bardeen, Buras, Duke and Muta 1978) also removes the constants `−γ_E + ln 4π` that always ride along with the pole:

    δ_λ = (3λ²/32π²)(2/ε − γ_E + ln 4π)     (MS-bar).

The two differ by a finite amount, but the difference is of a special kind. Since `ln 4π − γ_E` always appears beside `ln μ²`, removing it is the same as rescaling the arbitrary scale: the MS coupling at scale `μ` is the MS-bar coupling at `μ̄ = μ√(4π e^{−γ_E})`. Think of two rulers whose zero marks are offset: every length measured with one is the length measured with the other, read at a shifted origin.

**Example 5.12** (MS against MS-bar). The program forms the MS finite part of the bubble at `μ = 1` and compares it with the MS-bar finite part from `qfd.phi4_bubble_msbar` evaluated at `μ̄`:

```text
--- Example 5.12: MS against MS-bar
ln 4pi - gamma_E = 1.95380858;  mubar/mu = sqrt(4 pi e^-gamma) = 2.656221
  p^2 =     1: MS finite part at mu = 1: 0.0114098030;  MS-bar at mu = 2.6562: 0.0114098030
  p^2 =   100: MS finite part at mu = 1: -0.0048295927;  MS-bar at mu = 2.6562: -0.0048295927
```

They agree at every momentum. A scheme change that is only a rescaling of `μ` is harmless and almost trivial, and MS-bar is the universal choice in practice because it makes the finite remainders shortest.

#### The Pole Cancels in the Vertex

With the MS-bar counterterm the one-loop vertex is

    Γ⁽⁴⁾(s, t, u) = λ − (λ²/2) [B̄(s) + B̄(t) + B̄(u)],

which `qfd.phi4_vertex_one_loop(s, t, u, lam, m, mu)` evaluates:

```python
def phi4_vertex_one_loop(s, t, u, lam, m=1.0, mu=1.0):
    return lam - 0.5 * lam**2 * (phi4_bubble_msbar(s, m, mu) + phi4_bubble_msbar(t, m, mu)
                                 + phi4_bubble_msbar(u, m, mu))
```

No `ε` appears in it. The physical statement is that the full regulated vertex, bubbles plus counterterm, has a finite limit as `ε → 0`, and the limit is this function.

**Example 5.13** (The pole cancels in the vertex). The program builds the regulated vertex at `(s, t, u) = (3, 2, 1)` from the exact `d`-dimensional bubbles, integrating `loop_integral_dimreg(4 − ε, 2, Δ(x))` over the Feynman parameter, with and without the counterterm:

```text
--- Example 5.13: The pole cancels in the vertex
Gamma4(s, t, u) = (3, 2, 1), lambda = 0.5, m = mu = 1, d = 4 - eps:
  eps =  0.100: without counterterm     0.448243   with delta_lambda 0.50037678
  eps =  0.010: without counterterm     0.021045   with delta_lambda 0.50062742
  eps =  0.001: without counterterm    -4.253419   with delta_lambda 0.50065150
  eps -> 0 limit, phi4_vertex_one_loop: 0.50065416
```

Without the counterterm the vertex falls like `−3λ²/(16π²ε) = −0.00475/ε` and has no limit. With it, the vertex settles on `0.50065416`, approaching linearly in `ε`. The counterterm is the recalibration of the instrument: the raw reading drifts without bound as the regulator is removed, and the calibrated reading does not.

#### Exercises

**Exercise 5.13.** Show that the MS counterterm `δ_λ = 3λ²/(16π²ε)` cancels the pole of the three bubbles, and that in MS the finite remainder of each bubble is `B̄ + (ln 4π − γ_E)/16π²`.

<details><summary>Answer</summary>

Each bubble's pole is `2/(16π²ε)`, so the loops contribute `−(λ²/2)·3·2/(16π²ε) = −3λ²/(16π²ε)`, cancelled by `δ_λ`. What remains of each bubble is `(1/16π²)[−γ_E + ln 4π − ∫ln(Δ/μ²)] = B̄ + (ln 4π − γ_E)/16π²`.

</details>

**Exercise 5.14.** Show that for a massless field the MS-bar vertex at the symmetric point is `Γ⁽⁴⁾ = λ + (3λ²/16π²) ln(q/μ) − 3λ²/16π²`. Evaluate it at `q = μ` for `λ = 0.5`.

<details><summary>Answer</summary>

With `m = 0`, `B̄(q²) = −(1/16π²)∫ln(x(1 − x)q²/μ²) = −(1/16π²)[ln(q²/μ²) − 2]`, since `∫₀¹ ln(x(1 − x))dx = −2`. Then `Γ⁽⁴⁾ = λ − (3λ²/2)B̄ = λ + (3λ²/32π²)(ln(q²/μ²) − 2)`. At `q = μ`, `Γ⁽⁴⁾ = λ − 3λ²/16π² = 0.4952506`; the program reproduces it with `m = 10⁻⁴`. The MS-bar coupling is not the amplitude even at `q = μ`.

</details>

### 5.3.2 Momentum Subtraction and Scheme Independence

The MS-bar coupling is a parameter, not an amplitude. The alternative defines the coupling to *be* an amplitude.

#### The Symmetric-Point Condition

In the *momentum-subtraction* (MOM) scheme the condition is

    Γ⁽⁴⁾(μ², μ², μ²) = λ_MOM(μ):

the coupling at scale `μ` is the 1PI vertex at the Euclidean symmetric point of Example 5.8. Any experiment that can determine the four-point vertex at that point measures `λ_MOM` directly, with no reference to dimensional regularization. The function `qfd.phi4_symmetric_vertex(q, lam, m, mu)` gives the vertex at `s = t = u = q²` from an MS-bar coupling, and is therefore `λ_MOM(q)` expressed through `λ_MS-bar(μ)`. At `μ = m` it is `λ + (3λ²/32π²)J(q²)`.

**Example 5.14** (The MOM coupling read off the vertex). With `λ(μ = 1) = 0.5` and `m = 1`:

```text
--- Example 5.14: The MOM coupling read off the vertex
Gamma4 at s = t = u = q^2, lambda(mu = 1) = 0.5, m = 1:
  q =     0.1: Gamma4 = 0.50000395   lambda + (3 lambda^2/32 pi^2) J(q^2) = 0.50000395
  q =     1.0: Gamma4 = 0.50036106   lambda + (3 lambda^2/32 pi^2) J(q^2) = 0.50036106
  q =    10.0: Gamma4 = 0.50645084   lambda + (3 lambda^2/32 pi^2) J(q^2) = 0.50645084
  q =  1000.0: Gamma4 = 0.52805854   lambda + (3 lambda^2/32 pi^2) J(q^2) = 0.52805854
  q =  2000.0: Gamma4 = 0.53135055   lambda + (3 lambda^2/32 pi^2) J(q^2) = 0.53135055
```

Below the mass the effective coupling barely moves. Above it, it grows by about the same amount for each factor of ten in `q`. One theory therefore has a whole family of MOM couplings, one per scale, and quoting "the coupling" means quoting a number and the scale at which it holds. A zoom lens is the picture: the scene is fixed, and `λ_MOM(q)` is the scene at magnification `q`.

#### Converting Between Schemes

Suppose `λ_MOM` has been measured at `q_ref`. The MS-bar coupling that reproduces it satisfies `λ − (3/2)λ²B̄(q_ref²) = λ_MOM`. Solving to second order,

    λ_MS-bar(μ) = λ_MOM + (3/2)λ_MOM² B̄(q_ref²; μ) + O(λ³),

which is `qfd.phi4_msbar_from_mom`. Writing `a = (3/2)B̄(q_ref²)`, the conversion is `λ = λ_MOM + aλ_MOM²`, and substituting back gives `Γ⁽⁴⁾(q_ref) = λ_MOM − 2a²λ_MOM³ − a³λ_MOM⁴`. The conversion is exact to the order it was derived, and its error is visible.

**Example 5.15** (Converting a measured MOM coupling to MS-bar). Take `λ_MOM(10) = 0.5`, `m = 1`, and convert at `μ = q_ref = 10`:

```text
--- Example 5.15: Converting a measured MOM coupling to MS-bar
lambda_MOM(10) = 0.5: (3/2) Bbar(100; mu = 10) = 0.01794053
  lambda_MSbar(10) = 0.50448513   (shift 0.90%)
  Gamma4(q_ref) from lambda_MSbar(10) = 0.49991917, residual -8.082652e-05
  -2 a^2 lambda^3 - a^3 lambda^4 = -8.082652e-05
```

The two couplings of one theory at one scale differ by 0.9%. Neither is wrong. They are two calibrations of the same instrument, and the 0.9% is the offset between the calibration curves.

#### Two Schemes, One Prediction

The real test is a prediction. Given `λ_MOM(10) = 0.5`, predict the vertex at `Q = 1000`. In the MOM scheme the answer is `λ_MOM + (3/2)λ_MOM²[B̄(q_ref²) − B̄(Q²)]` (`qfd.phi4_mom_prediction`), in which `μ` cancels. In MS-bar one converts first and then evaluates the vertex. With `b = (3/2)B̄(Q²)` the two answers differ by exactly

    Γ_MS-bar − Γ_MOM = −2abλ³ − a²bλ⁴,

starting at `O(λ³)`. Each answer is correct to `O(λ²)`; they disagree only in the terms neither calculation kept.

**Example 5.16** (Two schemes, one prediction). The program checks the difference formula and halves `λ` twice:

```text
--- Example 5.16: Two schemes, one prediction
lambda_MOM given at q_ref = 10, predict Gamma4 at Q = 1000 (m = 1):
  lambda_MOM =   0.5: lambda_MSbar = 0.50448513  MOM 0.52160771  MS-bar 0.52191627  difference 3.086e-04
  lambda_MOM =  0.25: lambda_MSbar = 0.25112128  MOM 0.25540193  MS-bar 0.25544041  difference 3.848e-05
  lambda_MOM = 0.125: lambda_MSbar = 0.12528032  MOM 0.12635048  MS-bar 0.12635529  difference 4.805e-06
  coupling gap ratio when lambda halves: 4.0000, 4.0000
  prediction gap ratio when lambda halves: 8.0179, 8.0090
```

| quantity | λ_MOM = 0.5 | scaling |
|---|---|---|
| couplings, `λ_MS-bar − λ_MOM` | 0.9% | `λ²` (ratio 4) |
| predictions, `Γ_MS-bar − Γ_MOM` | 0.06% | `λ³` (ratio → 8) |

The couplings differ at `O(λ²)`, the predictions at `O(λ³)`. Scheme dependence is pushed to the first order not computed, as it must be. The ratio `8.0179` exceeds 8 because of the `λ⁴` term; at smaller `λ` it approaches 8. A two-loop calculation would push the discrepancy to `O(λ⁴)`.

#### Universal Coefficients

The β function of a scheme, `β(λ) = μ dλ/dμ`, depends on the scheme too, but not entirely. Let two mass-independent schemes be related by `λ′ = λ + cλ² + dλ³ + …`, and let `β(λ) = aλ² + bλ³ + gλ⁴ + …`. By the chain rule `β′(λ′) = β(λ) dλ′/dλ = (aλ² + bλ³ + gλ⁴)(1 + 2cλ + 3dλ²)`. Re-expressing in `λ′` with the inverse series `λ = λ′ − cλ′² + (2c² − d)λ′³`, the `λ′²` coefficient is `a`, the `λ′³` coefficient is `b + 2ac − 2ac = b`, and the `λ′⁴` coefficient is `g + a(d − c²) − bc`. The first two coefficients are universal, the third is not. Physically, `a` and `b` are fixed by the leading and next-to-leading logarithms of any amplitude, which no reshuffling of the finite constants can change.

**Example 5.17** (The first two coefficients are universal). The program composes the power series numerically, using the one-loop `a = 3/16π²`, the two-loop `b = −(17/3)/(16π²)²` that Chapter 6 uses, `g = 0`, the shift `c` of Example 5.15 and an arbitrary `d`:

```text
--- Example 5.17: The first two coefficients are universal
beta = a lambda^2 + b lambda^3, a = 0.01899772, b = -2.272418e-04;  lambda' = lambda + c lambda^2 + d lambda^3,
  c = 0.017941, d = 1e-03
  beta'(lambda'): a' = 0.01899772, b' = -2.272418e-04, third coefficient 1.695991e-05
  hand formula for the third: g + a(d - c^2) - bc = 1.695991e-05
```

A three-loop coefficient of zero in one scheme has become `1.7 × 10⁻⁵` in the other. Statements such as "the three-loop β function is small" are therefore statements about a scheme. The MOM scheme with a mass is not mass-independent, and its β function depends on `q/m` (§5.4.2), but far above the mass it reduces to this case.

#### Exercises

**Exercise 5.15.** Convert `λ_MOM(100) = 0.5` to `λ_MS-bar(100)` with `m = 1`, and compare with the massless limit.

<details><summary>Answer</summary>

`λ_MS-bar = 0.5 + 0.25 × (3/2)(ln 10⁴ − J(10⁴))/16π² = 0.504745`. In the massless limit `ln(q²/m²) − J → 2` and the shift is `3λ²/16π² = 0.0047494`, giving `0.504749`. It is the constant of Exercise 5.14 with the opposite sign, as it must be.

</details>

**Exercise 5.16.** For on-shell Minkowski scattering, `s + t + u = 4m²`. Show that the on-shell symmetric point `s = t = u = 4m²/3` lies below threshold, and evaluate `J` there.

<details><summary>Answer</summary>

`4m²/3 < 4m²`, so `f(x) = 1 − x(1 − x)s/m² ≥ 1 − 1/3 > 0` and the vertex is real. With `y = √(4m²/s − 1) = √2`, `J = −2 + 2√2 arctan(1/√2) = −0.259160`, which the program confirms by quadrature. Such a point is a legitimate renormalization condition, although `t > 0` is outside the physical scattering region.

</details>

**Exercise 5.17.** Derive the prediction difference `−2abλ³ − a²bλ⁴` of Example 5.16 and evaluate it at `λ = 0.25`.

<details><summary>Answer</summary>

`Γ_MS-bar = λ_s − bλ_s²` with `λ_s = λ + aλ²`, so `Γ_MS-bar = λ + (a − b)λ² − 2abλ³ − a²bλ⁴`. `Γ_MOM = λ + (a − b)λ²` because `B̄(q_ref²) − B̄(Q²)` is independent of `μ`. The difference is `−2abλ³ − a²bλ⁴`. With `a = 0.017941` and `b = −0.068490` it is `3.848 × 10⁻⁵` at `λ = 0.25`.

</details>

**Exercise 5.18.** Show that the third β coefficient changes by `a(d − c²) − bc` under `λ′ = λ + cλ² + dλ³`. Can a scheme be chosen in which all coefficients beyond the second vanish?

<details><summary>Answer</summary>

The derivation is in the text. Since `d` enters the third coefficient linearly with coefficient `a ≠ 0`, one can choose `d` to cancel it, and similarly each higher coefficient with the next term of the series. The resulting 't Hooft scheme has `β = aλ² + bλ³` exactly, at least as a formal power series. It shows that higher coefficients carry no scheme-independent information by themselves.

</details>
