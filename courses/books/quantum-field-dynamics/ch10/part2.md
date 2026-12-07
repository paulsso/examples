
## 10.2 Solving the Renormalization Group Equation

A β function is a local statement: it says how fast the coupling changes at one scale. To compare a measurement at the Z mass with one at the τ mass, the equation has to be integrated across a factor of 50 in energy. At one loop that integration has a closed form, which shows at once what "running" means. Beyond one loop the closed forms become implicit or disappear, and the module integrates numerically. This sub chapter does both, and then asks which parts of the β function are physics and which are conventions.

### 10.2.1 One-Loop Running

At one loop, with a fixed number of flavours, the flow equation can be solved with pencil and paper. The solution resums an infinite series of large logarithms, and it turns Chapter 6's ultraviolet Landau pole of φ⁴ theory inside out.

#### Integrating the Flow

Keep only `β₀`. The equation `μ dα_s/dμ = −(β₀/2π)α_s²` separates, because `d(1/α_s) = −dα_s/α_s²`:

    μ d(1/α_s)/dμ = β₀/2π    ⇒    1/α_s(Q) = 1/α_s(μ) + (β₀/2π) ln(Q/μ).

The *inverse* coupling is a straight line in `ln Q`, with slope `β₀/2π`. Positive `β₀` means that `1/α_s` grows with `Q`, so `α_s` shrinks. This linearity is the single most useful fact about running couplings. On a plot of `1/α` against `ln Q` every one-loop running coupling is a straight line, and the slopes of QED and QCD, compared in Sub chapter 10.4, are the whole story of screening against antiscreening.

The solution can be put in a form with no reference scale. Collect everything that does not depend on `Q` into one constant, written as `(β₀/2π) ln(1/Λ)`:

    1/α_s(Q) = (β₀/2π) ln(Q/Λ)    ⇔    α_s(Q) = 4π / (β₀ ln(Q²/Λ²)).

The pair `(α_s(μ), μ)` and the single number `Λ` carry the same information. Any point on the line fixes the line, because the slope is known. Section 10.4.1 takes up the meaning of `Λ`. For now it is a constant of integration.

The module has the closed form as `qfd.alpha_s_one_loop`:

```python
def alpha_s_one_loop(q, alpha_ref, q_ref, n_f):
    return 1.0 / (1.0 / alpha_ref + qcd_beta0(n_f) / (2 * np.pi) * np.log(np.asarray(q) / q_ref))
```

and the general integrator `qfd.alpha_s_run`, which solves the differential equation numerically in `ln μ²` with an eighth-order Runge–Kutta method (DOP853) at a relative tolerance of `10⁻¹²`. At one loop and fixed `n_f` the two must agree.

**Example 10.8** (One-loop α_s at the bottom mass). Run from `α_s(M_Z) = 0.118` down to `m_b = 4.18 GeV` with five flavours. By hand, `1/α_s(m_b) = 1/0.118 − (23/6π) ln(91.1876/4.18)`:

```text
--- Example 10.8: One-loop alpha_s at the bottom mass
1/alpha_s(M_Z) = 8.474576;  ln(M_Z/m_b) = 3.082608;  (beta0/2pi) ln = 3.761361
1/alpha_s(m_b) = 4.713216  ->  alpha_s(m_b) = 0.212169
alpha_s_one_loop: 0.212169   alpha_s_run(loops=1): 0.212169
```

Over a factor of 22 in energy, `ln(M_Z/m_b) = 3.08`, the inverse coupling falls from 8.47 to 4.71 and the coupling almost doubles, from 0.118 to 0.212. The hand calculation, the closed-form function and the numerical integrator agree to the six printed digits, and the program checks the integrator to `10⁻¹⁰`. A factor of 22 in `Q` is modest. Hadron colliders reach a few TeV and B-meson decays happen at a few GeV, and `α_s` changes by a factor of two between them.

#### Leading Logarithms Resummed

Why bother with the differential equation at all? Fixed-order perturbation theory could compute the effective coupling at `Q` directly in terms of `α_s(M_Z)`. The one-loop result would be

    α_s(Q) ≈ α₀ − (β₀/2π) α₀² ln(Q/M_Z),     α₀ = α_s(M_Z).

The correction is small only if `(β₀/2π) α₀ |ln(Q/M_Z)| ≪ 1`. At `m_b` that product is 0.44, which is not small at all. Each further order in fixed-order perturbation theory brings a further power of `α₀ ln`, and the *leading logarithms* `α₀ⁿ⁺¹ lnⁿ` all have to be kept. The one-loop solution does exactly that. Write `x = (β₀/2π) α₀ ln(Q/M_Z)`:

    α_s(Q) = α₀/(1 + x) = α₀ (1 − x + x² − x³ + …).

It is a geometric series of leading logarithms, summed in closed form. This is the *RG improvement* of Chapter 6 again. A large logarithm in a fixed-order result is traded for a coupling evaluated at the physical scale, and the trade sums the logarithms to all orders. A zoom lens is a good picture. Fixed-order perturbation theory takes a photograph at one focal length and tries to extrapolate the picture at another, while the RG turns the zoom ring continuously, refocusing at every step.

**Example 10.9** (Leading logarithms summed). The program prints the partial sums of the series at `Q = m_b`:

```text
--- Example 10.9: Leading logarithms summed
x = (beta0/2pi) alpha_s(M_Z) ln(m_b/M_Z) = -0.443841
  terms kept   alpha_s(m_b) = alpha0 (1 - x + x^2 - ...)
  1            0.118000
  2            0.170373
  3            0.193619
  4            0.203936
  5            0.208515
  6            0.210547
  7            0.211449
  8            0.211850
  all (resummed) 0.212169
```

Because `x` is negative (running down), all terms are positive and the series creeps upward. Fixed order at one loop, the second row, gives 0.170, which is 20 % below the answer. Eight terms are needed to come within 0.2 %. The sum converges only for `|x| < 1`. Running down with five flavours, that means `Q` above `M_Z e^{−2π/(β₀α₀)} = 87.8 MeV`. Below that point the closed form `α₀/(1 + x)` is still a formula, but the series it sums no longer converges. That point is `Λ`, and Section 10.4.1 shows that it is where the one-loop coupling blows up.

#### Asymptotic Freedom in Numbers

Running upward, `x` is positive, the series alternates, and the coupling falls. It falls slowly: `1/α_s` grows only like `ln Q`. The top quark, at `m_t = 172.5 GeV`, adds a sixth flavour, and above it `β₀ = 7`.

**Example 10.10** (Asymptotic freedom in numbers). The program runs `α_s` upward at one loop through the top threshold to 1 TeV, 10 TeV, `10¹⁶ GeV` and the Planck mass, `1.22089 × 10¹⁹ GeV`, checking each value against the two-segment closed form. It also compares with the φ⁴ Landau pole of Chapter 6:

```text
--- Example 10.10: Asymptotic freedom in numbers
  Q (GeV)      alpha_s, one loop   1/alpha_s
  9.1188e+01   0.118000            8.4746
  1.0000e+03   0.089204            11.2103
  1.0000e+04   0.072592            13.7755
  1.0000e+16   0.022442            44.5588
  1.2209e+19   0.019056            52.4770
phi^4 with lambda0 = 1 reaches its Landau pole after ln(mu/mu0) = 52.64
QCD over the same span from M_Z: alpha_s = 0.014899 (n_f = 6)
```

Seventeen orders of magnitude in energy reduce `α_s` by a factor of six, from 0.118 to 0.019. Freedom is approached, never reached: `α_s` would vanish only at infinite `Q`. This logarithmic slowness is typical of a *marginal* coupling in Chapter 6's classification, one with mass dimension zero, whose flow is driven by loops rather than by power counting. The comparison with φ⁴ theory shows the reversal. For `λφ⁴/4!` the one-loop coefficient `3/16π²` is positive, so the coupling *grows* toward the ultraviolet. Starting from `λ₀ = 1`, it diverges after `ln(μ/μ₀) = 16π²/3 = 52.64`. Over the same span QCD's coupling, run with six flavours from `M_Z` for simplicity, has dropped to 0.0149. The equation is the same, `dg/dt = −bg²`. Only the sign of `b` differs, and the sign moves the pole from the ultraviolet, where it threatens the consistency of the theory, to the infrared, where Section 10.4.3 shows it to be an artifact of perturbation theory.

#### Exercises

**Exercise 10.7.** Derive the one-loop solution from the differential equation, and show that `Λ = μ exp(−2π/(β₀α_s(μ)))` gives the same value at every `μ`.

<details><summary>Answer</summary>

`d(1/α_s)/d ln μ = −α_s^{−2} dα_s/d ln μ = β₀/2π`, so `1/α_s` is linear in `ln μ`. Then `ln Λ = ln μ − 2π/(β₀α_s(μ))`, and `d ln Λ/d ln μ = 1 − (2π/β₀) d(1/α_s)/d ln μ = 1 − 1 = 0`.

</details>

**Exercise 10.8.** At one loop, at what scale has `α_s` fallen to half its `M_Z` value? Take `β₀ = 23/3` up to `m_t` and `β₀ = 7` above.

<details><summary>Answer</summary>

`1/α_s` must rise by `1/0.118 = 8.475`. The five-flavour segment to `m_t` supplies `(23/6π) ln(172.5/91.19) = 0.778`, and the rest needs `ln(Q/m_t) = 7.697/(7/2π) = 6.908`, so `Q = 1.7264 × 10⁵ GeV`, about 170 TeV. Halving the coupling takes more than three orders of magnitude in energy, as the program confirms by root finding on `alpha_s_run`.

</details>

**Exercise 10.9.** In Chapter 6, a relevant coupling changes like a power of the scale. Why does `α_s` change only logarithmically?

<details><summary>Answer</summary>

`g` is dimensionless in four dimensions, a marginal coupling, so the classical scaling `b^{[g]}` with `[g] = 0` does nothing. Only the loop term `−β₀g³/16π²` moves it, and a flow of the form `dg/dt ∝ g³` gives `1/g² ∝ t = ln μ`. A power law would need a nonzero mass dimension.

</details>

### 10.2.2 Two Loops and Beyond

Two-loop running still has an exact, if implicit, solution. Beyond that the module integrates numerically. This section checks the two-loop solution, finds out which coefficients are conventions and which are physics, and measures how large each term of the series is in practice.

#### The Two-Loop Equation and Its Exact Solution

With `t = ln μ²` the two-loop equation `da/dt = −β₀a² − β₁a³` again separates:

    dt = −da / (a²(β₀ + β₁a)).

Partial fractions split the integrand as

    1/(a²(β₀ + β₁a)) = 1/(β₀a²) − β₁/(β₀²a) + β₁²/(β₀²(β₀ + β₁a)),

and integrating term by term gives

    ln(μ²/μ₀²) = G(a) − G(a₀),      G(a) = 1/(β₀a) + (β₁/β₀²) ln(a/(β₀ + β₁a)).

`G` is monotonic in `a`, so the equation can be solved for `a` at any `μ` by root finding. The program uses `brentq`. For small `a`, `G ≈ 1/(β₀a) + (β₁/β₀²) ln(a/β₀)`. The first term is the one-loop solution. The second is a logarithm of the coupling itself, a correction of relative size `β₁a/β₀ · ln(1/a)`. For `n_f = 5`, `β₁/β₀ = 5.04`, so the two-loop term moves faster than a naive power counting in `a` suggests.

**Example 10.11** (Two loops at the bottom mass). The program compares the two-loop `alpha_s_run` with the implicit solution:

```text
--- Example 10.11: Two loops at the bottom mass
alpha_s(m_b): two-loop ODE 0.22358181   exact implicit solution 0.22358181
two loops minus one loop: +0.011412  (5.38 %)
```

The two agree to all eight digits printed. The program checks them to `10⁻¹⁰`. Two-loop running gives a coupling 5.4 % larger at `m_b`. Since `β₁ > 0`, the second term adds to the first: it makes the coupling grow faster toward the infrared. A 5 % change matters, because `α_s(m_b)` is measured to a few percent.

#### What Is Universal: Changes of Scheme

A renormalized coupling is a definition. A different subtraction rule (MS instead of MS-bar, or a momentum-subtraction scheme like Chapter 5's MOM) defines a different coupling `a′`. In a massless theory, two such couplings at the same scale are related by a power series, `a′ = a + c₁a² + c₂a³ + …`, with constant `c_k`. The new coupling obeys its own β function `da′/dt = (da′/da)(da/dt)`. Expand, substitute `a = a′ − c₁a′² + (2c₁² − c₂)a′³ + …`, and collect powers of `a′`:

    β₀′ = β₀,      β₁′ = β₁,      β₂′ = β₂ − c₁β₁ + (c₂ − c₁²)β₀.

The first two coefficients are the same in every scheme. Every higher coefficient depends on the scheme. There even exist schemes, first used by 't Hooft, in which `β₂′ = β₃′ = … = 0`, so that the two-loop equation is exact. The reason for the universality is simple. `β₀` is the coefficient of the leading logarithm, which a finite redefinition cannot touch. `β₁` survives because the `c₁` shifts it receives from `da′/da` and from re-expressing `a²` in terms of `a′` cancel exactly. That cancellation does not happen at the next order.

**Example 10.12** (A change of scheme leaves β₀ and β₁ alone). The program composes truncated power series with exact fractions. It inverts `a′(a) = a + 2a² − 3a³`, multiplies `da′/da` by the five-flavour β function, substitutes, and reads off the new coefficients:

```text
--- Example 10.12: A change of scheme leaves beta0 and beta1 alone
a' = a + 2 a^2 + (-3) a^3,  n_f = 5
  beta0' = 23/3   beta1' = 116/3   beta2' = 2695/54 = 49.907407
  beta2 - c1 beta1 + (c2 - c1^2) beta0 = 2695/54 = 49.907407
```

`β₀` and `β₁` come through unchanged, and `β₂` drops from 180.9 to 49.9, exactly as the formula predicts. With a different choice of `c₁` and `c₂` it could be made zero or negative. The lesson concerns which numbers to compare: the two-loop coefficients are unambiguous, while `β₂` and `β₃` are meaningful only together with the scheme in which they were computed, here MS-bar. Within MS-bar they do not depend on the gauge parameter, for the reason Example 10.5 showed at one loop: `Z_g` does not.

#### How Large Is Each Term?

The four known coefficients grow quickly with the loop order: `β₃/β₀` is 630 for five flavours. What decides whether the series is useful is the product `β_k a^k`, compared with `β₀`. That product depends on where the coupling is evaluated.

**Example 10.13** (How large is each term of the β function?). The program evaluates the ratios `β_k a^k/β₀` with the four-loop coupling at the Z mass, the τ mass and 1 GeV, using the number of flavours active at each:

```text
--- Example 10.13: How large is each term of the beta function?
  scale    n_f  alpha_s(4 loop)  beta1 a/beta0  beta2 a^2/beta0  beta3 a^3/beta0
  M_Z      5    0.1180           0.0474         0.0021           0.0005
  m_tau    4    0.3191           0.1564         0.0314           0.0158
  1 GeV    3    0.4730           0.2677         0.1014           0.0716
```

At the Z mass the series is excellent. The two-loop term is a 5 % correction to the one-loop term and the four-loop term a 0.05 % one. At the τ mass the two-loop term is 16 % and the four-loop term still 1.6 %. At 1 GeV the two-loop term is 27 % of the one-loop term, and the three- and four-loop terms are 10 % and 7 %: the last step shrinks the term by a factor of only 1.4. A series whose terms decrease that slowly gives no reliable estimate of what the unknown fifth term will do. This is the quantitative content of "perturbation theory degrades at low `Q`". Sub chapter 10.3 shows what it does to the running coupling itself.

#### Exercises

**Exercise 10.10.** Show that `β₁` changes sign at `n_f = 153/19`. For `n_f` just below 16.5 the two-loop β function then has an infrared fixed point `α* = −4πβ₀/β₁` (Banks and Zaks 1982). Evaluate it for `n_f = 16` and for `n_f = 15`.

<details><summary>Answer</summary>

`102 − 38n_f/3 = 0` at `n_f = 306/38 = 153/19 = 8.0526`. At `n_f = 16`, `β₀ = 1/3` and `β₁ = −302/3`, so `α* = 4π/302 = 0.04161`: running toward the infrared, the coupling stops at this value instead of growing, and the theory becomes a weakly coupled conformal theory at long distances. At `n_f = 15`, `β₀ = 1` and `β₁ = −88`, so `α* = 4π/88 = 0.1428`. The fixed point is stronger, and less trustworthy at two loops, the further `n_f` is from 16.5.

</details>

**Exercise 10.11.** Verify the partial-fraction decomposition used for the two-loop solution, and show that `G′(a) = −1/(a²(β₀ + β₁a))`.

<details><summary>Answer</summary>

Put the three fractions over the common denominator `β₀²a²(β₀ + β₁a)`. The numerator is `β₀(β₀ + β₁a) − β₁a(β₀ + β₁a) + β₁²a² = β₀²`, as required. Differentiating `G`: `−1/(β₀a²) + (β₁/β₀²)(1/a − β₁/(β₀ + β₁a)) = −1/(β₀a²) + β₁/(β₀a(β₀ + β₁a))`. Over a common denominator this is `−1/(a²(β₀ + β₁a))`.

</details>

**Exercise 10.12.** MS subtracts the pole `2/ε` alone; MS-bar subtracts `2/ε − γ_E + ln 4π`. At one loop this makes `a_MS-bar = a_MS + c₁a²` with `c₁ = β₀(ln 4π − γ_E)`. Show that a scheme change `a′ = a + c₁a²` multiplies `Λ` by `exp(c₁/2β₀)`, and evaluate `Λ_MS-bar/Λ_MS`.

<details><summary>Answer</summary>

`1/a′ = 1/a − c₁ + O(a)`, and `1/a = β₀ ln(μ²/Λ²)`. So `1/a′ = β₀ ln(μ²/Λ²) − c₁ = β₀ ln(μ²/Λ′²)` with `ln(Λ′²/Λ²) = c₁/β₀`. Hence `Λ_MS-bar/Λ_MS = exp((ln 4π − γ_E)/2) = √(4π e^{−γ_E}) = 2.6562`. A value of Λ quoted without its scheme is meaningless.

</details>
