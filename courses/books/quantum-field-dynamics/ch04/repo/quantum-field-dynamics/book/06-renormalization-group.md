# Chapter 6 — The Renormalization Group

Chapter 5 ended with a number, `3/(16π²) = 0.01899772`, that appeared in
two very different places. It was the coefficient of the `1/ε` pole that
the counterterm `δ_λ` had to cancel, and it was also the slope of the
renormalized four-point vertex `Γ⁽⁴⁾` against the logarithm of its
momentum, measured from two finite amplitudes with no pole anywhere in
sight. That coincidence is the subject of this chapter. The scale `μ` is
bookkeeping, and nothing physical depends on it, so a change of `μ` must
be compensated by a change of the coupling. The rule for that
compensation, the β function, says how the strength of the interaction
depends on the scale at which it is probed.

The *renormalization group* (RG) is the set of consequences of that
observation, read three ways. First, as the **Callan–Symanzik equation**,
which every renormalized vertex obeys. Solved along its characteristics,
it replaces the large logarithms `ln(q/μ)` of a fixed-order calculation
by a coupling evaluated at the physical scale `q`, summing an infinite
series of diagrams. Second, as **Wilson's picture**: take the cutoff `Λ`
seriously, integrate out the fluctuations between `Λ/s` and `Λ`, and
watch the couplings of the long-wavelength theory move. Couplings sort
themselves into relevant, marginal and irrelevant ones, and it becomes
plain why renormalizable theories describe the world. Third, as
a **dynamical system** in the space of couplings: its fixed points are
scale-invariant theories, and linearizing the flow around them gives the
exponents that Chapter 7 compares with the
Ising model.

A good mental image is a zoom lens. Turning the zoom changes how big
everything looks, but not the scene. The running coupling `λ(μ)` is the
lens law for the strength of the interaction: the scene is the set of
measurable amplitudes, `μ` is the zoom setting, and β says how `λ` must
change as the setting turns. Wilson's version is a photograph
coarse-grained pixel block by pixel block, each blurring step a new
photograph of a related scene.

After this chapter you can write and solve the Callan–Symanzik equation,
run couplings and masses with `qfd.phi4_running_coupling` and
`qfd.phi4_flow_numeric`, locate the Landau pole and say why it is not to
be trusted, carry out one step of Wilson's momentum-shell integration,
classify any operator by power counting, and linearize a flow at its
fixed points with `qfd.rg_stability_matrix`. The conventions are those of
Chapter 5: Euclidean signature, the coupling `λφ⁴/4!`, dimensional
regularization in `d = 4 − ε` (Peskin and Schroeder's convention, whose
pole reads `2/ε` where Chapter 4's `d = 4 − 2ε` gave `1/ε`), MS-bar
unless a momentum-subtraction (MOM) scheme is named, and the *RG time*
`t = ln(μ/μ₀)`, positive toward the ultraviolet and negative toward the
infrared. The numbers come from `book/examples/ch06.py`; the notebook
`notebooks/ch06-renormalization-group.ipynb` draws the flows.

## 6.1 The Callan–Symanzik Equation

Everything here follows from one sentence: the bare theory does not know
about `μ`. This sub chapter turns it into a differential equation and
computes the functions in it, β, `γ_m` and `γ`, at lowest order.

### 6.1.1 The Scale Nobody Chose

Renormalized perturbation theory needs a scale at which to state the
coupling. That scale is a choice, and choices carry no physics.

#### Bare Quantities Do Not Know About μ

Recall the setup of Chapter 5. The Euclidean action is written in terms of
bare quantities,

    S_E = ∫ dᵈx [ ½(∂φ_B)² + ½m_B²φ_B² + (λ_B/4!)φ_B⁴ ],

and rewritten in terms of renormalized ones by `φ_B = Z^{1/2}φ`,
`Z m_B² = m² + δ_m` and `Z²λ_B = μ^ε(λ + δ_λ)`. The bare quantities are
fixed once the regulator (`ε`, or a cutoff `Λ`) is fixed, and contain no
scale `μ`. The renormalized `λ`, `m` and `Z` are defined by conditions
imposed at `μ`, so they depend on it. The factor `μ^ε` is there because
in `d = 4 − ε` the bare coupling has mass dimension `ε`; writing it as
`μ^ε` times a dimensionless `λ` is what brings a scale into the problem.

At one loop `δ_Z = 0`, and minimal subtraction gives
`δ_λ = aλ²/ε` with `a = 3/(16π²)`: the three bubbles each contribute a
pole `(λ²/2)(2/ε)/(16π²)`. So

    λ_B = μ^ε (λ + aλ²/ε + O(λ³)).

The left side does not depend on `μ`. Apply `μ d/dμ` to both sides and
write `β(λ) = μ dλ/dμ`:

    0 = ε(λ + aλ²/ε) + β(λ)(1 + 2aλ/ε) + O(λ³).

Try `β = −ελ + cλ²`. The product `β · 2aλ/ε` contributes
`−ελ · 2aλ/ε = −2aλ²`, plus a term `2acλ³/ε`. The terms of order `λ`
cancel at once, `ελ − ελ = 0`. At order `λ²` the equation reads
`aλ² − 2aλ² + cλ² = 0`, so `c = a`. Everything left is of order
`λ³/ε`, which the two-loop counterterm cancels. The result is

    β(λ) = −ελ + 3λ²/(16π²) + O(λ³),

and at `d = 4` the coupling grows with the scale at the rate
`3λ²/(16π²)`. The pole coefficient of the counterterm has become the
rate of change of a finite quantity: holding the bare coupling fixed
transfers the counterterm's dependence on `λ` onto `μ`.

A recalibrated instrument is a useful picture. A voltmeter calibrated at
1 V or at 10 V gives different dial readings for the same voltage.
Knowing how the readings shift between calibrations is knowing how the
instrument responds across its range. `μ` is the calibration point; `β`
is the shift rule.

**Example 6.1** (Three measurements of `3/16π²`). Chapter 5 gave three
routes to `b = 3/(16π²)`: the counterterm's pole coefficient; the MOM
slope `q dΓ⁽⁴⁾/dq` divided by `λ²` at `q ≫ m`, from
`qfd.phi4_mom_beta(λ, q)`; and the difference of
`qfd.phi4_symmetric_vertex` at `q = 1000` and `2000` (`λ = 0.5`)
divided by `λ² ln 2`. The program prints all three beside
`qfd.phi4_beta_one_loop(1)`:

```text
--- Example 6.1: Three measurements of 3/16pi^2
counterterm pole coefficient a = 3/(16 pi^2)      = 0.01899772
MOM slope q dGamma4/dq / lambda^2 at q = 1000 m   = 0.01899720
[Gamma4(2000) - Gamma4(1000)] / (lambda^2 ln 2)   = 0.01899743
qfd.phi4_beta_one_loop(1) (the module's b)        = 0.01899772
```

The MOM slope is low by `5 × 10⁻⁷` because the mass still matters a
little at `q = 1000m`; the slope approaches its massless value like
`(m/q)² ln(q/m)`. The finite difference averages the slope over
`1000 ≤ q ≤ 2000` and lies between. From now on the number is `b`.

#### Deriving the Callan–Symanzik Equation

The same argument works for any amputated 1PI vertex `Γ⁽ⁿ⁾`, the
`n`-point vertex function of the effective action (Chapter 3). The bare
vertex `Γ_B⁽ⁿ⁾(p_i; λ_B, m_B, ε)` depends on bare quantities only. Since
`φ_B = Z^{1/2}φ`, a bare Green's function is `Z^{n/2}` times the
renormalized one, and amputating the legs (each an inverse propagator,
which scales the opposite way) turns this into

    Γ⁽ⁿ⁾(p_i; λ, m, μ) = Z^{n/2} Γ_B⁽ⁿ⁾(p_i; λ_B, m_B, ε).

Now apply `μ d/dμ` with the bare quantities held fixed. On the right, only
`Z` depends on `μ`, and it gives `(n/2)(μ d ln Z/dμ)` times the vertex. On
the left, `μ` enters explicitly and through `λ(μ)`, `m(μ)`. Define

    β(λ) = μ dλ/dμ,    γ_m(λ) = (μ/m²) dm²/dμ,    γ(λ) = ½ μ d ln Z/dμ,

all at fixed bare quantities. The chain rule gives the
**Callan–Symanzik equation** (Callan 1970, Symanzik 1970):

    [μ ∂/∂μ + β(λ) ∂/∂λ + γ_m m² ∂/∂m² − nγ(λ)] Γ⁽ⁿ⁾(p_i; λ, m, μ) = 0.

Read it as a conservation law. A change of `μ` alone would change
`Γ⁽ⁿ⁾`; if `λ`, `m²` and the field normalization change at the same time,
by `β`, `γ_m m²` and `γ`, nothing changes. The three functions are
exchange rates between the scale and the parameters. In a
mass-independent scheme like MS-bar they depend on `λ` alone.

For the massless four-point vertex, `γ` vanishes at one loop (Section
6.1.2), there is no mass, and `Γ⁽⁴⁾` is dimensionless, so at the
symmetric point it depends on `q` and `μ` only through
`L = ln(q/μ)`: `Γ⁽⁴⁾ = F(L, λ)`. Then `μ ∂/∂μ = −∂/∂L`, and

    [−∂/∂L + β(λ) ∂/∂λ] F(L, λ) = 0.

This is the equation the rest of the chapter solves. The one-loop vertex
of Chapter 5, written in terms of the MOM coupling defined at `μ`, is

    F(L, λ) = λ + bλ² L + O(λ³)

(the function `qfd.phi4_fixed_order_vertex(q/μ, λ)`). Applying the
operator leaves `2b²λ³L` (Exercise 6.2): the one-loop vertex obeys the
equation up to a term of order `λ³`. A calculation to order `λ²` cannot
know the `λ³` terms, and the residue is the size of what was left out.

**Example 6.2** (A vertex that obeys the Callan–Symanzik equation to
`O(λ³)`). Fix the physical momentum at `q = e²⁰μ₀` and run the coupling
from `λ(μ₀) = 0.5` to `μ = e⁵μ₀` with `qfd.phi4_running_coupling`. The
program evaluates the fixed-order vertex at `q` using the coupling at
`μ = e^{5 ± h}μ₀` and differentiates numerically in `ln μ`. Then it
repeats with `λ(μ₀) = 0.25`:

```text
--- Example 6.2: A vertex that obeys the Callan-Symanzik equation to O(lambda^3)
lambda(mu0) = 0.5: lambda(e^5 mu0) = 0.524931, beta = 5.234876e-03, d Gamma4/d ln mu = 1.566144e-03, 2 b^2 lambda^3 ln(q/mu) = 1.566144e-03
lambda(mu0) = 0.25: lambda(e^5 mu0) = 0.256081, beta = 1.245825e-03, d Gamma4/d ln mu = 1.818266e-04, 2 b^2 lambda^3 ln(q/mu) = 1.818266e-04
residual ratio when lambda(mu0) halves: 8.6134  (cube of the lambda(e^5 mu0) ratio: 8.6134)
```

The prediction depends on the arbitrary `μ` by `1.57 × 10⁻³` per unit of
`ln μ`, not by the `5.2 × 10⁻³` of `β` itself: the coupling moves by `β`
and the explicit logarithm moves back by almost as much. What is left is
the residue `2b²λ³ ln(q/μ)`, cubic in the coupling (Exercise 6.3 explains
the 8.6). The `μ` dependence of a truncated result measures the terms the
truncation dropped, which is why varying `μ` is the standard estimate of
theoretical uncertainty.

#### Exercises

**Exercise 6.1.** The connected Green's functions obey
`G⁽ⁿ⁾ = Z^{−n/2}G_B⁽ⁿ⁾`. Derive their Callan–Symanzik equation and
explain the sign change relative to the one for `Γ⁽ⁿ⁾`.

<details><summary>Answer</summary>

Applying `μ d/dμ` at fixed bare quantities gives
`[μ∂_μ + β∂_λ + γ_m m²∂_{m²} + nγ]G⁽ⁿ⁾ = 0`. The sign of the `nγ` term
flips because `G` carries a factor `Z^{−1/2}` per leg, while amputation
divides each leg by a full propagator, which carries `Z^{−1}`, leaving
`Γ` with `Z^{+1/2}` per leg.

</details>

**Exercise 6.2.** Show that for the massless vertex the `μ`-dependence of
`λ(μ) + bλ(μ)² ln(q/μ)` at fixed `q` is exactly `2b²λ³ ln(q/μ)` when `λ`
runs at one loop.

<details><summary>Answer</summary>

`d/d ln μ` of the expression is `β(1 + 2bλL) − bλ²`, with
`L = ln(q/μ)`: the first term from the running of `λ`, the second from the
explicit `−ln μ` in `L`. With `β = bλ²` the `bλ²` terms cancel and
`2b²λ³L` remains.

</details>

**Exercise 6.3.** In Example 6.2, halving `λ(μ₀)` divided the residual by
8.6134 rather than by 8. Show that the exact ratio is
`(λ_a/λ_b)³` with `λ_a, λ_b` the couplings at `e⁵μ₀`, and evaluate
`λ_a/λ_b` from `1/λ = 1/λ₀ − bt`.

<details><summary>Answer</summary>

The residual is `2b²λ(μ)³L` with the same `L = 15` in both runs, so the
ratio is `(λ_a/λ_b)³`. With `bt = 0.0949886`, `λ_a = 1/(2 − 0.0949886)
= 0.524931` and `λ_b = 1/(4 − 0.0949886) = 0.256081`, so the ratio is
`2.04986³ = 8.6134`. The couplings at `e⁵μ₀` are not in the ratio 2
because the larger one has run further.

</details>

### 6.1.2 Anomalous Dimensions

The other two functions in the Callan–Symanzik equation say how the
mass and the field normalization run. Both are called *anomalous
dimensions*: they add to the dimensions that dimensional analysis
assigns, "anomalous" meaning only "beyond the classical value".

#### The Running Mass

The mass anomalous dimension comes from the same argument applied to the
mass counterterm. The only one-loop self-energy is the tadpole, a loop
attached at a single vertex with symmetry factor ½. It adds to
`Γ⁽²⁾ = p² + m² + …` the amount

    (λ/2) μ^ε ∫ dᵈk/(2π)ᵈ 1/(k² + m²) = (λ/2) Γ(1 − d/2) m² (m²/4πμ²)^{−ε/2} /(16π²)
                                      = −λm²/(16π²ε) + finite,

using the master integral of Chapter 4 and `Γ(−1 + ε/2) = −2/ε + …`. The
counterterm that cancels the pole is `δ_m = λm²/(16π²ε)`. With `δ_Z = 0`,
the bare mass is

    m_B² = m² + δ_m = m² (1 + λ/(16π²ε) + O(λ²)).

Apply `μ d/dμ` and use `β = −ελ + …`:
`0 = γ_m m²(1 + …) + m² · (−ελ)/(16π²ε) + O(λ²)`, so

    γ_m(λ) = λ/(16π²) + O(λ²).

The mass grows toward the ultraviolet, more slowly than the coupling.
Along the flow, `dm²/dt = γ_m m²` and `dλ/dt = bλ²`, so

    d ln m²/dλ = γ_m/β = (λ/16π²)/(3λ²/16π²) = 1/(3λ),

and integrating from `λ₀` to `λ(t)`:

    m²(t) = m²(0) (λ(t)/λ₀)^{1/3}.

The running mass is a power of the running coupling. The power `1/3` is
the ratio of the tadpole's weight to that of the three bubbles.

In units of the running scale, the dimensionless `r = m²/μ²` obeys

    μ dr/dμ = (−2 + γ_m) r = (−2 + λ/16π²) r.

The `−2` is pure dimensional analysis, present with no interaction at
all; `λ/16π²` is the anomalous part. This is the first component of
`qfd.phi4_beta_epsilon((r, u), eps)`, used in Section 6.4.

**Example 6.3** (The running mass). From `λ₀ = 1`, the program
integrates `γ_m = λ(t)/16π²` by quadrature, exponentiates, and compares
with `(λ/λ₀)^{1/3}`. The last column is `r(t)/r₀`:

```text
--- Example 6.3: The running mass
  t     lambda(t)    exp(int gamma_m dt)   (lambda/lambda0)^(1/3)   r(t)/r0 = e^{-2t} m^2(t)/m0^2
   10     1.234533             1.072756                 1.072756   2.2111e-09
   30     2.325212             1.324812                 1.324812   1.1601e-26
   50    19.954542             2.712360                 2.712360   1.0090e-43
```

Even at `t = 50`, near the Landau pole of Section 6.2, where the
coupling has grown twentyfold, the mass has grown less than threefold.
In units of `μ` it has fallen by 43 orders of magnitude: the classical
`−2` dominates completely. That is the sense in which the mass term is
*relevant* (Section 6.3): its importance is set by its dimension, and
loops only nudge it.

#### The Field Anomalous Dimension

The third function, `γ = ½μ d ln Z/dμ`, vanishes at one loop because the
tadpole does not depend on the external momentum: a mass counterterm
cancels it, and no `δ_Z p²` is needed. The first momentum-dependent
self-energy is the two-loop *sunset*, two vertices joined by three
propagators. Its pole proportional to `p²` gives

    γ(λ) = λ²/(12(16π²)²) + O(λ³),

which is the module's `qfd.phi4_anomalous_dimension(lam)`, introduced for
Chapter 7.

**Example 6.4** (How large the anomalous dimensions are). The program
tabulates the fractional rates `β/λ`, `γ_m` and `γ` for `λ = 0.1`, 1 and
10:

```text
--- Example 6.4: How large the anomalous dimensions are
  lambda    beta/lambda    gamma_m       gamma (field)   gamma/gamma_m
     0.1   1.899772e-03   6.332574e-04   3.341791e-08    5.277145e-05
     1.0   1.899772e-02   6.332574e-03   3.341791e-06    5.277145e-04
    10.0   1.899772e-01   6.332574e-02   3.341791e-04    5.277145e-03
```

`β/λ = 3γ_m` on every row, and `γ/γ_m = λ/(12·16π²)`, `5.3 × 10⁻⁴` at
`λ = 1`. For weak coupling the field anomalous dimension is tiny. It
matters at a fixed point, where everything else has stopped moving and
the power laws that `γ` controls are all that remain.

#### Scaling Dimensions

At a fixed point, `β(λ*) = 0`, the massless propagator `G⁽²⁾(p)`, whose
equation (Exercise 6.1) is
`[μ∂_μ + β∂_λ + 2γ]G⁽²⁾ = 0`, obeys `μ∂_μ G = −2γ*G`. Dimensional analysis says `G = p^{−2} f(p/μ)`, and
`μ∂_μ f(p/μ) = −(p/μ)f′`, so `x f′(x) = 2γ* f(x)` and `f ∝ x^{2γ*}`. Thus

    G⁽²⁾(p) ∝ 1/p^{2 − η},    η = 2γ*.

In position space `G(x) ∝ 1/|x|^{d−2+η}`: the field behaves as if its
dimension were `Δ_φ = (d − 2)/2 + γ*`, the canonical value plus the
anomalous one. This `η` is the exponent critical phenomena measure.

**Example 6.5** (η at the fixed point and the propagator's power law).
Section 6.4 finds a fixed point at `u* = 16π²ε/3` in `d = 4 − ε`. The
two-loop `γ` there gives `η = 2γ(u*)`:

```text
--- Example 6.5: eta at the fixed point and the propagator's power law
eps = 1: u* = 52.637890, eta = 2 gamma(u*) = 0.018519  (eps^2/54 = 0.018519)
Delta_phi = (d - 2)/2 + gamma(u*) = 0.509259 in d = 3
over a factor     1e+01 in p: G(p) p^2 changes by 1.043563
over a factor     1e+03 in p: G(p) p^2 changes by 1.136464
over a factor     1e+06 in p: G(p) p^2 changes by 1.291550
```

`η = 2(16π²ε/3)²/(12(16π²)²) = ε²/54`, `0.0185` at `ε = 1`, about half
the three-dimensional Ising value (Chapter 7 compares them). The effect
is small but cumulative: `p²G(p)` drifts by 14% over three decades of
momentum and by 29% over six, where a free field would not drift at all.

#### Exercises

**Exercise 6.4.** Derive `γ_m = λ/16π²` from the bare relation
`m_B² = m²(1 + λ/(16π²ε))` by the same steps used for β, and check that
the `1/ε` terms cancel at this order.

<details><summary>Answer</summary>

`0 = μ d m_B²/dμ = γ_m m²(1 + λ/(16π²ε)) + m² β/(16π²ε)`. With
`β = −ελ + O(λ²)`, the second term is `−λm²/(16π²) + O(λ²/ε)`. At order
`λ` the equation gives `γ_m = λ/(16π²)`. The term `γ_m λ/(16π²ε)` and the
`λ²/ε` part of `β/(16π²ε)` are of order `λ²/ε` and are cancelled by the
two-loop mass counterterm, which is what makes `γ_m` finite.

</details>

**Exercise 6.5.** For `N` components with `(λ/4!)(φ·φ)²` the tadpole
carries the group factor `(N + 2)/3`, so `γ_m = (N + 2)λ/(3·16π²)`, while
`β = (N + 8)λ²/(3·16π²)` (Chapter 5). Show that
`m² ∝ λ^{(N+2)/(N+8)}` along the flow, and evaluate the exponent for
`N = 1` and `N = 4`.

<details><summary>Answer</summary>

`d ln m²/dλ = γ_m/β = (N + 2)/((N + 8)λ)`, so
`m²(t)/m²(0) = (λ(t)/λ₀)^{(N+2)/(N+8)}`. The exponent is `3/9 = 1/3` for
`N = 1` and `6/12 = 1/2` for `N = 4`; the program confirms the `N = 4`
case by quadrature of `γ_m` along the `N = 4` flow.

</details>

**Exercise 6.6.** Explain without calculation why `γ` must vanish at one
loop in `φ⁴` theory but not in Yukawa theory, where the one-loop
self-energy of the scalar is a fermion loop with two vertices.

<details><summary>Answer</summary>

A field-strength counterterm is needed only when the self-energy has a
divergence proportional to `p²`. The `φ⁴` tadpole has a single vertex, so
no external momentum flows through its loop: it is independent of `p`.
The Yukawa fermion loop has the external momentum flowing through two
propagators, its divergent part contains `p²`, and `δ_Z ≠ 0` at one loop.

</details>

## 6.2 Running Couplings and RG Improvement

The β function is a differential equation for the coupling. This sub
chapter solves it, uses the solution to remove large logarithms from
fixed-order predictions, and shows where it fails: at the Landau pole
and, more seriously, in the triviality of `φ⁴` theory in four dimensions.

### 6.2.1 Solving the Flow

At one loop `dλ/dt = bλ²` is separable, and most of what the RG says
about `φ⁴` theory can be read off its solution.

#### The Closed Form

Divide by `λ²`: `dλ/λ² = b dt`, so `−d(1/λ) = b dt` and

    1/λ(t) = 1/λ₀ − bt,      λ(t) = λ₀/(1 − bλ₀t),      b = 3/(16π²).

The inverse coupling falls linearly with the logarithm of the scale:
plotted against `ln μ`, `1/λ` is a straight line of slope `−b`, and that
is how a β function is tested against data. The QED version is the
running of `1/α` in the quantum field theory book, §11.3.3, where each
charged lepton adds a slope `−2/(3π)` above its mass.

The module gives the closed form as `qfd.phi4_running_coupling(t, lam0)`
and integrates any one-coupling flow with an adaptive Runge–Kutta method
(DOP853) in `qfd.phi4_flow_numeric`:

```python
def phi4_flow_numeric(t_values, lam0, beta=None, rtol=1e-11, atol=1e-13):
    beta = phi4_beta_one_loop if beta is None else beta
    t_values = np.atleast_1d(np.asarray(t_values, dtype=float))
    sol = integrate.solve_ivp(lambda t, y: [float(beta(y[0]))], (0.0, float(t_values[-1])), [lam0],
                              method="DOP853", t_eval=t_values, rtol=rtol, atol=atol)
    return sol.y[0]
```

The two-loop flow of Section 6.2.3 and the flows of Section 6.4 have no
such simple closed form and are integrated this way.

**Example 6.6** (Runge–Kutta against the closed form). From `λ₀ = 1`:

```text
--- Example 6.6: Runge-Kutta against the closed form
t =   10: lambda = 1.234533 (closed form 1.234533), 1/lambda = 0.8100228
t =   30: lambda = 2.325212 (closed form 2.325212), 1/lambda = 0.4300683
t =   50: lambda = 19.95454 (closed form 19.95454), 1/lambda = 0.0501139
t =   52: lambda = 82.51874 (closed form 82.51874), 1/lambda = 0.0121185
```

The two agree to `10⁻⁸` relative even at `t = 52`. The inverse coupling
falls by `0.190 = 10b` every ten units of `t`. Over the first 30 units,
13 orders of magnitude in `μ`, the coupling a little more than doubles;
over the next 22 it grows by a factor 35. Logarithmic running is slow
until it is suddenly fast.

#### Leading Logarithms as a Geometric Series

Expand the closed form in powers of `λ₀`:

    λ(t) = λ₀/(1 − bλ₀t) = λ₀ [1 + bλ₀t + (bλ₀t)² + (bλ₀t)³ + …].

The term `λ₀(bλ₀t)ᵏ` is of order `λ₀^{k+1}`, from diagrams with `k`
loops, and carries `k` logarithms, the most `k` loops can produce. The
series is the sum of the *leading logarithms*. They come from chains of
`k` bubbles in a row, each contributing a factor `bλt`, which is why the
sum is geometric.

A fixed-order one-loop calculation keeps only `1 + x`, with `x = bλ₀t`.
Whether that suffices depends on `x`, not on `λ₀`: a small coupling times
a large logarithm can be of order one, and then no fixed order is
adequate. A two-loop β function, `bλ² + b₂λ³`, adds the terms
`λ₀^{k+2}t^k`, the *next-to-leading logarithms*; each improvement of β
sums a further tower.

**Example 6.7** (Partial sums of the leading-log series). From
`λ₀ = 1`, the series to 2, 5 and 20 terms at `t = 10` and 40, the terms
needed for `10⁻⁶` accuracy, and fixed order against resummed:

```text
--- Example 6.7: Partial sums of the leading-log series
  t    x = b lambda0 t   terms   partial sum      closed form    fixed order (2 terms)
  10   0.189977          2     1.18997722     1.23453318   1.189977
  10   0.189977          5     1.23422768     1.23453318
  10   0.189977         20     1.23453318     1.23453318
      terms for 1e-6 relative accuracy: 9;  fixed order / resummed = 0.963909 (1 - x^2 = 0.963909)
  40   0.759909          2     1.75990888     4.16508528   1.759909
  40   0.759909          5     3.10965029     4.16508528
  40   0.759909         20     4.14791196     4.16508528
      terms for 1e-6 relative accuracy: 51;  fixed order / resummed = 0.422538 (1 - x^2 = 0.422538)
```

At `t = 10` fixed order is 3.6% low and nine terms reach `10⁻⁶`; at
`t = 40` it is 58% low and fifty-one terms are needed. The ratio is
exactly `(1 + x)(1 − x) = 1 − x²`. Twenty terms, nineteen loops of bubble
chain, get within half a percent of what the closed form gives in one
line.

#### The Landau Pole

The closed form has a singularity where its denominator vanishes,

    t_L = ln(μ_L/μ₀) = 1/(bλ₀) = 16π²/(3λ₀),

the *Landau pole*, after Landau's analysis of QED. In the geometric
series it is `x = 1`, the radius of convergence. It can also be found as
`t_L = ∫_{λ₀}^∞ dλ/β(λ)`, finite because `β ∝ λ²` grows fast enough; a β
growing only like `λ` would give no pole.

**Example 6.8** (Landau poles for three starting couplings).
`qfd.phi4_landau_pole(lam0)` for `λ₀ = 0.5`, 1 and 2, each checked
against the quadrature of `1/β`:

```text
--- Example 6.8: Landau poles for three starting couplings
lambda0 = 0.5: t_L = ln(mu_L/mu0) = 105.275780, mu_L/mu0 = 5.2564e+45, log10 = 45.72
lambda0 = 1.0: t_L = ln(mu_L/mu0) = 52.637890, mu_L/mu0 = 7.2501e+22, log10 = 22.86
lambda0 = 2.0: t_L = ln(mu_L/mu0) = 26.318945, mu_L/mu0 = 2.6926e+11, log10 = 11.43
```

Halving `λ₀` doubles `t_L` and squares `μ_L/μ₀`: 23 orders of magnitude
for `λ₀ = 1`, 46 for `λ₀ = 0.5`. The pole of a weakly coupled `φ⁴`
theory is no practical obstacle at accessible energies. Whether it is
real is the question of Section 6.2.3.

#### Exercises

**Exercise 6.7.** Where is the one-loop Landau pole for `λ₀ = 0.1`?
Express it as `log₁₀(μ_L/μ₀)`.

<details><summary>Answer</summary>

`t_L = 16π²/(3 × 0.1) = 526.379`, so `μ_L/μ₀ = 10^{228.6}`. That is far
beyond any physical cutoff, so for weak coupling the pole, and the
triviality it signals, is no practical obstacle.

</details>

**Exercise 6.8.** Show from the geometric series that the coefficient of
`λ₀^{k+1}` in `λ(t)` is `(bt)ᵏ`, and that a two-loop term `b₂λ³` in β
first changes the coefficient of `λ₀³`, not of `λ₀²`.

<details><summary>Answer</summary>

The first part is the expansion `λ₀ Σ (bλ₀t)ᵏ`. For the second, iterate
`λ(t) = λ₀ + ∫₀ᵗ β(λ(t′)) dt′` with `λ ≈ λ₀` inside: the one-loop term
gives `bλ₀²t`, the two-loop term gives `b₂λ₀³t`. So at order `λ₀³` the
coefficient is `b²t² + b₂t`: the `t²` is the leading log, the single `t`
is the first next-to-leading log.

</details>

**Exercise 6.9.** The Higgs doublet is the `N = 4` model, with
`β = λ²/(4π²)` (Chapter 5). Where is its one-loop Landau pole from
`λ₀ = 1`?

<details><summary>Answer</summary>

`b = 1/(4π²)`, so `t_L = 1/b = 4π² = 39.4784`, which is `μ_L/μ₀ ≈ 1.4 × 10¹⁷`.
More components mean more bubbles, a larger `b` and a nearer pole. The
program checks that `qfd.phi4_flow_numeric` with the `N = 4` β reaches
`λ = 1000` at `0.999 t_L`, as `1/(1 − 0.999)` requires.

</details>

### 6.2.2 RG Improvement

Solved, the Callan–Symanzik equation expresses the vertex at any
momentum through the coupling at that momentum, and the large logarithms
disappear from the expansion.

#### Solving the Equation Along Characteristics

The equation `[−∂_L + β(λ)∂_λ]F(L, λ) = 0` is first-order and linear,
and is solved by the *method of characteristics*: find curves in the
`(L, λ)` plane along which `F` is constant. Along `λ = λ̄(L)`,
`dF/dL = ∂_L F + (dλ̄/dL)∂_λ F`; if `dλ̄/dL = −β(λ̄)` this is minus the
left side of the equation, so `F` is constant. Following the curve from
`(L, λ)` back to `L = 0` runs the coupling forward by `L`, to `λ(q)`.
Hence

    Γ⁽⁴⁾(q; λ(μ), μ) = F(L, λ(μ)) = F(0, λ(q)) = Γ⁽⁴⁾(q; λ(q), q).

The vertex at `q` computed with the coupling at `μ` equals the vertex at
`q` computed with the coupling at `q`. In MOM the right side is exactly
`λ(q)`; in MS-bar it is `λ(q) + O(λ(q)²)` with no large logarithm. The
logarithm has moved out of the expansion and into the argument of the
coupling. That trade is *RG improvement*.

A train timetable is a homely version. A passenger reading another
station's departures must add a long, roughly known travel time, and the
error grows with the distance; better to read the local timetable.
Choosing `μ = q` is reading the local timetable, and the running coupling
is the network that keeps all timetables consistent.

**Example 6.9** (Moving `μ` at fixed `q`). With `q = e²⁰μ₀` and
`λ(μ₀) = 0.5`, the fixed-order vertex for five choices of `μ`:

```text
--- Example 6.9: Moving mu at fixed q
q = e^20 mu0, lambda(mu0) = 0.5
  ln(mu/mu0)   lambda(mu)    fixed-order Gamma4(q)
         0     0.500000     0.594989
         5     0.524931     0.603454
        10     0.552479     0.610467
        15     0.583079     0.615373
        20     0.617267     0.617267
spread of lambda(mu): 0.117267;  spread of Gamma4(q): 0.022278;  RG-improved lambda(q) = 0.617267
```

The coupling moves by 0.117, the prediction by 0.022: the explicit
logarithm compensates most of the running, leaving the `O(λ³)` term of
Example 6.2, largest where the logarithm is largest. At `μ = q` fixed
order coincides with the RG-improved `λ(q)`.

#### Large Logarithms

With `x = bλ(μ) ln(q/μ)`, fixed order gives `λ(1 + x)` and the improved
result `λ/(1 − x)`. Their ratio `1/(1 − x²)` is small for `x ≪ 1`, two at
`x = 0.71`, and infinite at the Landau pole.

**Example 6.10** (Fixed order against RG-improved). With `λ(μ) = 1`,
`qfd.phi4_fixed_order_vertex(q/μ, 1)` against
`qfd.phi4_running_coupling(ln(q/μ), 1)`:

```text
--- Example 6.10: Fixed order against RG-improved
lambda(mu) = 1
  ln(q/mu)   fixed order   RG-improved   ratio
        5     1.094989      1.104958     1.0091
       10     1.189977      1.234533     1.0374
       20     1.379954      1.612785     1.1687
       30     1.569932      2.325212     1.4811
       40     1.759909      4.165085     2.3666
```

At `q/μ = e⁴⁰` the two differ by a factor 2.37. The same mechanism makes
RG improvement indispensable in QCD, where processes at `q ~ 100 GeV`
are compared with couplings measured near 1 GeV (Chapter 10). Fixed order
is safe to 1% while `bλ ln(q/μ) ≲ 0.1`: here `ln(q/μ) ≲ 5`, for
`λ = 0.1` out to `ln(q/μ) ≈ 50`, over twenty decades. Weak coupling buys
a long range of validity, never an infinite one.

#### Thresholds and Decoupling

With a mass `m`, MS-bar's β function is unchanged, but the physical
running is not. Chapter 5 computed the MOM β function,

    q dΓ⁽⁴⁾/dq = (3λ²/16π²) ∫₀¹ dx x(1−x)q²/(m² + x(1−x)q²),

which is `3λ²/16π²` for `q ≫ m` and `(3λ²/16π²)q²/(6m²)` for `q ≪ m`.
Integrated, it gives the coupling a low-energy experiment measures. Below
the mass the loop stops producing a logarithm and the coupling
*freezes*: the *decoupling* of heavy particles (Appelquist and Carazzone
1975).

**Example 6.11** (Running through a mass threshold). The program
integrates `dλ/d ln q = qfd.phi4_mom_beta(λ, q)` downward from
`λ_MOM(1000m) = 0.5` and compares with massless running:

```text
--- Example 6.11: Running through a mass threshold
  q/m        lambda_MOM(q)   massless one loop   difference
      1000   0.50000000      0.50000000       +0.000e+00
       100   0.48930268      0.48929810       +4.576e-06
        10   0.47928740      0.47904473       +2.427e-04
         1   0.47375629      0.46921226       +4.544e-03
       0.1   0.47343590      0.45977530       +1.366e-02
      0.01   0.47343239      0.45071045       +2.272e-02
change from q = 0.1 to 0.01: 3.5094e-06  (b lambda^2 (q1^2 - q2^2)/12 = 3.5129e-06)
```

Above `100m` the flows agree to `5 × 10⁻⁶`; near `m` they part. Between
`0.1m` and `0.01m` the MOM coupling changes by only `3.5 × 10⁻⁶`, the
integral `bλ²(q₁² − q₂²)/12` of the `q²/(6m²)` tail, while the massless
one falls by another `0.009`. In practice one uses MS-bar above each
threshold and an *effective theory* without the heavy particle below it,
matching couplings at `q ≈ m`.

#### Exercises

**Exercise 6.10.** Verify the characteristic solution directly: show that
`F(L, λ) = G(λ̄(L, λ))`, with `λ̄` the solution of `dλ̄/dL = β(λ̄)`,
`λ̄(0) = λ`, obeys `[−∂_L + β∂_λ]F = 0` for any function `G`. For one-loop
running use `1/λ̄ = 1/λ − bL`.

<details><summary>Answer</summary>

With `1/λ̄ = 1/λ − bL`, `∂_Lλ̄ = bλ̄²` and `∂_λλ̄ = λ̄²/λ²`. Then
`[−∂_L + bλ²∂_λ]G(λ̄) = G′(λ̄)(−bλ̄² + bλ² · λ̄²/λ²) = 0`. Any function of
the running coupling solves the equation; the boundary condition at
`L = 0` (`G(λ) = λ` in MOM) picks the one that is the vertex.

</details>

**Exercise 6.11.** A common estimate of the uncertainty of a fixed-order
prediction is to vary `μ` from `q/2` to `2q`. With `λ(q) = 0.6`, compute
the fixed-order `Γ⁽⁴⁾(q)` for `μ = q/2`, `q` and `2q`, and show that the
shifts are `−b²λ³ ln² 2 + O(λ⁴)`.

<details><summary>Answer</summary>

Write `μ = fq` and `λ_f = λ(fq) = λ + bλ² ln f + b²λ³ ln² f + …`. Then
`λ_f + bλ_f² ln(1/f) = λ − b²λ³ ln² f + O(λ⁴)`, the same for `f = 1/2`
and `f = 2`. The program finds 0.5999631, 0.6000000 and 0.5999619, against
the predicted shift `−3.745 × 10⁻⁵`; the small asymmetry is `O(λ⁴)`.
Scale variation probes only the logarithmic part of the missing terms;
constant terms of the next order, which no choice of `μ` generates, are
not estimated by it.

</details>

**Exercise 6.12.** In Example 6.11, the MOM coupling freezes at 0.473432
below the mass, while MS-bar running from the same start would give
0.450710 at `q = 0.01m`. Which one is "right"? Explain what an MS-bar
user must do to describe experiments at `q ≪ m`.

<details><summary>Answer</summary>

Both are correct couplings in their schemes, but only the MOM one equals
a measured amplitude at `q`. In MS-bar the logarithms `ln(q/m)` reappear
in the vertex at `q ≪ m` and are large, so MS-bar perturbation theory with
`μ ≈ q` is not improved there. The cure is to integrate out the heavy
field: below `m` use an effective theory without it, whose couplings are
fixed by matching to the full theory at `μ ≈ m`. Here that effective
theory has no light particles at all, so the coupling simply stops
running.

</details>

### 6.2.3 Where One Loop Fails

The Landau pole is a prediction of one-loop running, which is least
reliable exactly where the coupling is large.

#### Two Loops Against One

The two-loop MS-bar β function of single-component `λφ⁴/4!` is

    β(λ) = 3λ²/(16π²) − (17/3) λ³/(16π²)²,

`qfd.phi4_beta_two_loop`. The second term has the opposite sign and
grows one power faster, and at

    λ₂* = 9·16π²/17 = 83.6

the two cancel: a nontrivial zero where one loop had none. The ratio of
the two terms is `λ/λ₂*`, and the two-loop flow from `λ₀ = 1` creeps up
to `λ₂*` forever instead of diverging. The truncations disagree
qualitatively, and neither should be believed: near `λ ≈ 20` the
two-loop term is already a quarter of the one-loop term, and the
three-loop term would change the picture again. When successive
approximations disagree in kind, the region lies outside perturbation
theory.

**Example 6.12** (Two loops against one). The zero of the two-loop β by
root finding, the ratio of the terms at `t = 50`, and the two-loop
coupling at the one-loop pole's `t_L`:

```text
--- Example 6.12: Two loops against one
two-loop beta: nontrivial zero at lambda = 83.6014  (9 * 16 pi^2/17 = 83.6014)
at t = 50 (one-loop lambda = 19.95): two-loop term / one-loop term = 0.2387
from lambda0 = 1 at the one-loop pole t_L = 52.6379: two-loop lambda = 23.8971
```

When the one-loop coupling is infinite, the two-loop one is 23.9. The
program checks this twice more: `∫₁^{23.8971} dλ/β₂(λ)` returns `t_L`,
and so does the implicit solution of Exercise 6.14.

#### Triviality

What does the exact theory do? Take a cutoff `Λ`, a bare coupling `λ_B`
at `Λ`, and run down to `μ`. At one loop

    1/λ(μ) = 1/λ_B + b ln(Λ/μ) > b ln(Λ/μ),

so `λ(μ) < 1/(b ln(Λ/μ))` for any positive `λ_B`, even an infinite one.
Removing the cutoff at fixed `μ` drives the renormalized coupling to
zero: the continuum limit is free. This is *triviality*, which Chapter 5
met from the other side, `λ_B` reaching infinity at finite `Λ`. The
one-loop argument is only suggestive, but the theorems exist: `φ⁴` is
trivial for `d > 4` (Aizenman 1981) and in `d = 4` (Aizenman and
Duminil-Copin 2021), and lattice simulations (Chapter 12) saw it long
before. `φ⁴₄` exists only as an *effective theory* with a cutoff. In the
screening picture of QED (the quantum field theory book, §11.3.3), a
bare charge, however large, is screened completely by an infinitely
extended medium; only a finite `ln(Λ/μ)` leaves a residual charge.

**Example 6.13** (The coupling a cutoff allows). `λ(μ)` from bare
couplings 1, 100 and infinity, the `λ_B = 1` column checked against a
downward Runge–Kutta flow:

```text
--- Example 6.13: The coupling a cutoff allows
lambda at mu from a bare coupling lambda_B at the cutoff Lambda (one loop):
  log10(Lambda/mu)   lambda_B = 1    lambda_B = 100   lambda_B -> infinity
           2         0.919551        10.257700        11.430173
           5         0.820533        4.372170        4.572069
          20         0.533368        1.130100        1.143017
         100         0.186068        0.228082        0.228603
```

A cutoff two decades above `μ` allows couplings up to 11.4, one at
`10¹⁰⁰μ` only 0.229. As the cutoff recedes the columns converge: the
low-energy theory forgets the bare coupling, the insensitivity to
short-distance details that Section 6.3 makes systematic.

#### A Bound on the Higgs Coupling

The Higgs sector is an `N = 4` scalar theory, with `β = λ²/(4π²)` from
scalar loops. If it holds up to `Λ`, then at the electroweak scale `v`

    λ(v) < 4π²/ln(Λ/v).

With `−½μ²φ² + (λ/4!)φ⁴` the minimum is at `v² = 6μ²/λ` with curvature
`2μ²`, so `m_H² = λv²/3` and the bound on `λ` bounds `m_H`.

**Example 6.14** (A bound on the Higgs coupling). `v = (√2 G_F)^{−1/2}`
from `qfd.G_FERMI_GEV2`, the Planck mass from CODATA, and the largest `λ`
and `m_H` for four cutoffs:

```text
--- Example 6.14: A bound on the Higgs coupling
v = (sqrt2 G_F)^(-1/2) = 246.22 GeV;  Planck mass sqrt(hbar c/G) c^2 = 1.2209e+19 GeV
  Lambda [GeV]    ln(Lambda/v)   lambda_max = 4 pi^2/ln   m_H max = v sqrt(lambda_max/3)
   1.000e+03       1.4015           28.1681                 754.5 GeV
   1.000e+04       3.7041           10.6580                 464.1 GeV
   1.000e+10      17.5196            2.2534                 213.4 GeV
   1.221e+19      38.4425            1.0269                 144.1 GeV
m_H = 125 GeV: lambda(v) = 0.7732; scalar-only Landau pole at ln(Lambda/v) = 51.06, Lambda = 3.68e+24 GeV
```

Surviving to the Planck scale allows `m_H` up to about 144 GeV in this
crude estimate; a 1 TeV cutoff allows 750 GeV. The measured 125 GeV
gives `λ(v) = 0.77`, whose scalar-only pole lies beyond the Planck mass.
The real analysis adds the top-quark Yukawa and gauge couplings, which
change the running substantially (the top quark pulls `λ` *down*, raising
the separate question of vacuum stability), but the structure of the
bound is the triviality argument above.

#### Exercises

**Exercise 6.13.** Find the zero of the two-loop β function and show that
the ratio of the two-loop term to the one-loop term is `λ/λ₂*`. Evaluate
it at the one-loop coupling for `t = 50`.

<details><summary>Answer</summary>

With `g = λ/16π²`, `β = 16π²(3g² − (17/3)g³)`, zero at `g = 9/17`, so
`λ₂* = 9·16π²/17 = 83.6014`. The ratio is `(17/9)g = λ/λ₂*`. At `t = 50`,
`λ = 19.9545` and the ratio is 0.2387.

</details>

**Exercise 6.14.** Integrate `dt = dλ/(Aλ² − Cλ³)` with `A = 3/16π²` and
`C = 17/(3(16π²)²)` in closed form, using partial fractions, and confirm
that `λ = 23.8971` is reached at `t = t_L = 52.6379` from `λ₀ = 1`.

<details><summary>Answer</summary>

`1/(λ²(A − Cλ)) = 1/(Aλ²) + C/(A²λ) + C²/(A²(A − Cλ))`, so
`t(λ) = F(λ) − F(λ₀)` with `F(λ) = −1/(Aλ) + (C/A²) ln(λ/(A − Cλ))`.
The program evaluates it at `λ = 23.8971` and gets `t = 52.637890`. As
`λ → λ₂* = A/C` the logarithm diverges, so `t → ∞`: the zero is approached
but never reached.

</details>

**Exercise 6.15.** Repeat the Higgs bound of Example 6.14 for
`Λ = 10 TeV` by hand.

<details><summary>Answer</summary>

`ln(10⁴/246.22) = 3.7041`, so `λ_max = 4π²/3.7041 = 10.658` and
`m_H ≤ 246.22 √(10.658/3) = 464.1 GeV`. At such low cutoffs the
"bound" is really a statement that a heavy Higgs boson would be strongly
coupled, with new physics close by.

</details>

## 6.3 Wilson's Renormalization Group

The Callan–Symanzik equation treats `μ` as an arbitrary bookkeeping
scale and the cutoff as something to be removed. Wilson (Wilson and
Kogut 1974) turned the picture around. Suppose the cutoff `Λ` is real:
the lattice spacing of a crystal, the size of a molecule, or simply the
shortest distance a theory is meant to describe. Then ask what the
theory looks like at a much longer wavelength. The answer is obtained by
doing the path integral in stages, the shortest wavelengths first, and
the couplings that describe the remaining long-wavelength fluctuations
flow as the stages proceed. The flow is the same as before; the reading
is new, and it explains why the world at accessible energies is
described by renormalizable theories.

### 6.3.1 Integrating Out a Momentum Shell

One step of Wilson's procedure has three parts: split the field into slow
and fast modes, integrate out the fast ones, and rescale. This section
does the first two exactly at one loop.

#### Fast and Slow Modes

Work in Euclidean momentum space with a sharp cutoff: the field has
Fourier modes only for `|k| < Λ`. Pick a factor `s > 1` and split

    φ = φ_< + φ_>,     φ_<: |k| < Λ/s,     φ_>: Λ/s < |k| < Λ.

The fast field `φ_>` lives on a *momentum shell*. The partition function
can be integrated over `φ_>` first:

    Z = ∫Dφ_< ∫Dφ_> e^{−S[φ_< + φ_>]} = ∫Dφ_< e^{−S_eff[φ_<]},
    e^{−S_eff[φ_<]} = ∫Dφ_> e^{−S[φ_< + φ_>]}.

The new action `S_eff`, the *Wilsonian effective action*, describes the
same physics for every question that involves only wavelengths longer
than `s/Λ`. No approximation has been made yet: this is an exact
rewriting, as summing a double sum one index at a time is exact.

The free part of the action does not mix the two sets of modes. It is
diagonal in momentum, `S₀ = ½∫ dᵈk/(2π)ᵈ (k² + m²)|φ(k)|²`, so it splits
as `S₀[φ_<] + S₀[φ_>]` with no cross term. If the theory were free, the
`φ_>` integral would be a constant and `S_eff = S₀[φ_<]`: integrating out
modes would change nothing. The interaction is what couples them. In
`(φ_< + φ_>)⁴`, the cross terms such as `6φ_<²φ_>²` mean that the fast
modes respond to the slow ones, and integrating them out leaves a residue
in `S_eff` that changes its couplings.

This is the pixel-block coarse-graining of a photograph. A photograph's
fine detail is not independent of its coarse structure: the texture of a
brick wall depends on the light falling on the wall. Blurring away the
texture leaves a coarser image whose shading has absorbed some of what
the texture carried. In a free theory there would be nothing to absorb.

**Example 6.15** (The free action splits, the interaction does not). On an
8×8 periodic lattice with `m = 0.5`, the program draws a random field with
a seeded generator, splits it by FFT into slow modes (both components of
the lattice momentum below `π/2`) and fast ones, and evaluates the free
lattice action `½φᵀAφ` from `qfd.free_field_kernel` and the lattice sum of
`φ⁴` for the whole field and for the two parts:

```text
--- Example 6.15: The free action splits, the interaction does not
8x8 lattice, m = 0.5, slow modes |p_mu| < pi/2: 9 of 64 momenta
free action: S[phi] = 139.394497, S[slow] + S[fast] = 139.394497, cross term < 1e-12
sum phi^4:  total = 155.111308, slow + fast = 141.831573, cross terms 13.279735
```

The free action is additive to rounding error, because the lattice
Laplacian is diagonal in momentum and the two parts share no momenta.
The quartic sum is not: 8.6% of it lives in cross terms, and those are
the terms through which integrating out the fast modes changes the
slow ones' couplings. The lattice is the "crystal of spacetime" of
Chapter 12, and on it the cutoff is real.

#### The One-Loop Shell Action

To one loop the `φ_>` integral can be done for any slowly varying
`φ_<`. Take `φ_<` constant, which is enough to find the potential. Then
the fast modes see a mass shifted by the background,
`m² → m² + (λ/2)φ_<²`, from the second derivative of `(λ/4!)φ⁴`, and the
Gaussian integral over them gives `(det)^{−1/2}`, that is a term
`½ Tr ln` in the action. Per unit volume, for a massless theory,

    V_shell(φ_<) = ½ ∫_shell dᵈk/(2π)ᵈ ln(1 + λφ_<²/(2k²)).

(There are no terms linear in `φ_>`: a constant `φ_<` has zero momentum,
and `φ_>` has none below `Λ/s`.) Expand the logarithm,
`ln(1 + x) = x − x²/2 + x³/3 − …`, and define the shell integrals
`I_n = ∫_shell d⁴k/(2π)⁴ k^{−2n}`. With `∫d⁴k/(2π)⁴ = (1/8π²)∫k³dk`:

    I₁ = (Λ²/2)(1 − s^{−2})/(8π²),   I₂ = ln s/(8π²),   I₃ = (s² − 1)/(2Λ²·8π²).

The first three terms of `V_shell` are

    (λI₁/4) φ_<² − (λ²I₂/16) φ_<⁴ + (λ³I₃/48) φ_<⁶ + …

Match them to `½δm²φ²`, `(δλ/4!)φ⁴` and `(g₆/6!)φ⁶`:

    δm² = λI₁/2,      δλ = −(3/2)λ²I₂ = −(3λ²/16π²) ln s,      g₆ = 15λ³I₃.

Each has a meaning. The mass shift is the tadpole restricted to the
shell, proportional to `Λ²`: integrating out fast modes generates a mass
even in a massless theory, so keeping the slow theory near criticality
requires tuning the bare mass against `Λ²`. The quartic shift is the
three bubbles restricted to the shell, and it is *negative*, with
coefficient `b ln s`: the slow modes see a weaker coupling than the fast
ones did. That is the one-loop β function again, now as a statement
about coarse-graining: since the coupling decreases toward long
wavelengths, it increases toward short ones. And a `φ⁶` term appears that
was not in the original action at all. Integrating out modes generates
every interaction the symmetry `φ → −φ` allows, with coefficients set by
powers of `Λ`.

**Example 6.16** (Expanding `½ Tr ln` over one shell). With `Λ = 1`,
`s = 2` and `λ = 1`, the program computes the shell integrals by
quadrature, compares `I₂` with the difference of Chapter 4's cutoff
bubbles `qfd.bubble_cutoff(Λ) − qfd.bubble_cutoff(Λ/2)`, and then checks
the expansion by a second method: it evaluates `V_shell` itself at 61
values of `φ²` and fits a polynomial:

```text
--- Example 6.16: Expanding (1/2) Tr ln over one shell
I_1 = int_shell k^(-2) = 4.74943048e-03  (closed form 4.74943048e-03)
I_2 = int_shell k^(-4) = 8.77881160e-03  (closed form 8.77881160e-03)
I_3 = int_shell k^(-6) = 1.89977219e-02  (closed form 1.89977219e-02)
lambda = 1, s = 2: delta m^2 = 2.374715e-03 Lambda^2,  delta lambda = -1.316822e-02,  generated g6 = 2.849658e-01 / Lambda^2
V_shell(phi) = c1 phi^2 + c2 phi^4 + c3 phi^6 + ...:
  c1: fit +1.18735762e-03   expansion of ln +1.18735762e-03
  c2: fit -5.48675725e-04   expansion of ln -5.48675725e-04
  c3: fit +3.95785874e-04   expansion of ln +3.95785874e-04
```

The fit reproduces the three coefficients to eight digits. One shell of
`s = 2` lowers `λ = 1` by `0.013168 = b ln 2`, and generates a `φ⁶`
coupling `0.285/Λ²`. That `g₆` is not small in units of the cutoff, but
its effect at long wavelengths is: Section 6.3.2 shows that it is
suppressed by `(E/Λ)²` at energy `E`.

#### Rescaling and the Flow

After the shell is integrated out, the slow theory has cutoff `Λ/s`. To
compare it with the original, Wilson restores the cutoff by rescaling
lengths and the field. Let `x = s x′`, so that momenta scale as
`k = k′/s` and the new cutoff in `k′` is again `Λ`, and let
`φ(x) = s^{−Δ_φ}φ′(x′)`. A term `g ∫dᵈx ∂ᵏφⁿ` (with `k` derivatives and
`n` fields) becomes

    g ∫dᵈx ∂ᵏφⁿ = g s^{d − k − nΔ_φ} ∫dᵈx′ ∂′ᵏφ′ⁿ,

because `dᵈx = sᵈdᵈx′`, each derivative brings `s^{−1}` and each field
`s^{−Δ_φ}`. Choose `Δ_φ` to keep the kinetic term `½(∂φ)²` (`n = 2`,
`k = 2`) fixed: `d − 2 − 2Δ_φ = 0`, so `Δ_φ = (d − 2)/2`, the canonical
dimension of the field. Then every coupling is multiplied by `s^{[g]}`,

    g′ = s^{[g]} g,     [g] = d − n(d − 2)/2 − k,

which is exactly the mass dimension of `g` (`qfd.operator_coupling_dimension`).
In units of the cutoff, each coarse-graining step multiplies a coupling by
its scale factor and then adds the loop shifts from the shell. For the
two couplings of `φ⁴` in `d = 4 − ε` with `Λ = 1`, `r = m²` and `u = λ`,
taking `s = e^ℓ` with `ℓ` small:

    du/dℓ = εu − bu²,      dr/dℓ = (2 − u/16π²) r + u/16π²,

where `−u r/16π²` comes from expanding the tadpole's `1/(k² + r)` to first
order in `r`. Since `ℓ` grows toward the infrared, `μ ∝ e^{−ℓ}`, and in
terms of `μ` these are the equations
`μ du/dμ = −εu + bu²` and `μ dr/dμ = (−2 + u/16π²)r` of
`qfd.phi4_beta_epsilon`, apart from the constant `u/16π²`, which only
shifts where the critical point lies (Exercise 6.18). Wilson's
coarse-graining and the bookkeeping scale of Section 6.1 give the same
flow.

**Example 6.17** (Discrete shells against the continuous flow). In
`d = 4` the coupling `λ` is dimensionless, so rescaling leaves it alone
and only the loop shift acts. The program iterates the one-shell map
`λ → λ − bλ² ln 2` from `λ = 1` and compares with the continuous flow
toward the infrared, `λ(t = −n ln 2)`:

```text
--- Example 6.17: Discrete shells against the continuous flow
integrating out shells of s = 2, lambda_{n+1} = lambda_n - (3 lambda_n^2/16 pi^2) ln 2, from lambda = 1:
  shells   ln(Lambda/mu)   discrete      continuous    difference
       1       0.6931     0.98683178   0.98700293   -1.711e-04
      10       6.9315     0.88234712   0.88364032   -1.293e-03
     100      69.3147     0.42955343   0.43162578   -2.072e-03
  excess of 1/lambda after 100 shells 0.011177; b ln2 ln(lambda0/lambda) = 0.011127
```

After 100 halvings of the cutoff, 30 decades, the discrete map and the
flow agree to 0.5%. The difference is not numerical error but a real
difference in the approximation. Each shell adds `b ln 2 + b² ln²2 λ_n +
…` to `1/λ`, while the flow adds exactly `b ln 2`; summed along the
trajectory the excess is `b ln 2 · ln(λ₀/λ)`, as the last line confirms.
That excess is of order `λ²` relative to `β`, the same order as a
two-loop term: a finite step size changes the coefficients beyond the
first, which are scheme dependent anyway (Chapter 5).

#### Exercises

**Exercise 6.16.** Derive `I₁`, `I₂` and `I₃` and check the numbers of
Example 6.16 for `Λ = 1`, `s = 2`.

<details><summary>Answer</summary>

`∫d⁴k/(2π)⁴ f(|k|) = (2π²/(2π)⁴)∫k³f dk = (1/8π²)∫k³f dk`. Then
`∫k dk = (Λ²/2)(1 − s^{−2})`, `∫dk/k = ln s`,
`∫k^{−3}dk = (s² − 1)/(2Λ²)`. For `s = 2`: `(3/8)/(8π²) = 4.749 × 10⁻³`,
`ln 2/(8π²) = 8.779 × 10⁻³` and `(3/2)/(8π²) = 1.900 × 10⁻²`.

</details>

**Exercise 6.17.** Repeat the shell bubble `∫_shell 1/(k² + m²)²` with a
mass, for `m = 0.1Λ` and `m = 10Λ` (`s = 2`), and compare with the
massless `I₂`. What does the second case say about heavy fields?

<details><summary>Answer</summary>

The integral is
`(1/16π²)[ln((Λ² + m²)/(Λ²/s² + m²)) + m²/(Λ² + m²) − m²/(Λ²/s² + m²)]`.
It is `0.958 I₂` for `m = 0.1Λ` and `3.33 × 10⁻⁵ I₂` for `m = 10Λ`, close
to `(1 − s^{−4})Λ⁴/(32π²m⁴)`. A field much heavier than the shell's
momenta barely contributes to the running: decoupling, in Wilson's
language.

</details>

**Exercise 6.18.** With the cutoff's constant term, the flow is
`μ dr/dμ = (−2 + u/16π²)r − u/16π²`, `μ du/dμ = −εu + bu²`. Find the
nontrivial fixed point at `ε = 1` and show that the eigenvalues of the
stability matrix (Section 6.4) are the same as without the constant term.

<details><summary>Answer</summary>

`u*` is unchanged, `u*/16π² = 1/3`, and `r* = −(1/3)/(2 − 1/3) = −0.2`.
`β_u` does not depend on `r`, so the matrix is triangular and its
eigenvalues are its diagonal entries, `−2 + 1/3 = −5/3` and `ε = 1`, as
before; `qfd.rg_stability_matrix` confirms them. The critical point moves
(a non-universal shift, like the different critical temperatures of
different magnets), the exponents do not.

</details>

### 6.3.2 Relevant, Irrelevant and Marginal

The rescaling law `g′ = s^{[g]}g` sorts every possible coupling into three
classes by the sign of its mass dimension. That classification is the
power counting of Chapter 4 read from the other end, and it is the basis
of effective field theory.

#### Power Counting from the Other End

A coupling with `[g] > 0` grows under coarse-graining, `s^{[g]} > 1`: it
is *relevant*, its effects become more important at longer wavelengths.
One with `[g] < 0` shrinks: *irrelevant*, its effects die away as powers
of `1/s`. One with `[g] = 0` is *marginal*: rescaling leaves it alone,
and the loop corrections decide its fate. In four dimensions, with
`[φ] = 1`:

| operator | `[g]` in `d = 4` | class | Chapter 4 reading |
|---|---|---|---|
| `φ²` | 2 | relevant | super-renormalizable |
| `φ⁴` | 0 | marginal | renormalizable |
| `φ⁶`, `(∂φ)²φ²` | −2 | irrelevant | non-renormalizable |

Chapter 4 classified the same couplings by whether the superficial
degree of divergence `D = d − (d − 2)E/2 − [g]V` grows with the number of
vertices: a coupling with `[g] < 0` makes the ultraviolet worse at each
order. Wilson reads it from the infrared side: the same coupling makes
the long-wavelength physics *less* sensitive at each step. The two
statements are one fact, seen from the two ends of the momentum axis.

**Example 6.18** (Coupling dimensions). The program classifies a set of
operators in several dimensions with `qfd.operator_coupling_dimension`
and `qfd.operator_relevance`, and checks each against a direct count of
dimensions:

```text
--- Example 6.18: Coupling dimensions
coupling mass dimensions [g] = d - n(d-2)/2 - k:
  d = 4, n = 2, k = 0: [g] = 2 (relevant)
  d = 4, n = 4, k = 0: [g] = 0 (marginal)
  d = 4, n = 6, k = 0: [g] = -2 (irrelevant)
  d = 4, n = 4, k = 2: [g] = -2 (irrelevant)
  d = 3, n = 4, k = 0: [g] = 1 (relevant)
  d = 3, n = 6, k = 0: [g] = 0 (marginal)
  d = 6, n = 3, k = 0: [g] = 0 (marginal)
  d = 2, n = 8, k = 0: [g] = 2 (relevant)
```

The classification depends on `d`. In three dimensions `φ⁴` is relevant
and `φ⁶` marginal; in six, `φ³` is marginal; in two, where the field is
dimensionless, every polynomial in `φ` is relevant. The dimension in
which an operator turns marginal is its *critical dimension*, and it is
where the ε-expansion of Section 6.4 starts.

#### Effective Field Theory

Suppose nature at some very high scale `Λ` is described by a theory with
every coupling the symmetry allows, each of natural size in units of `Λ`:
`g ≈ c Λ^{[g]}` with `c` of order one. At an energy `E ≪ Λ`, the effect
of an irrelevant coupling on any dimensionless amplitude is of order
`c(E/Λ)^{−[g]}`. A `φ⁶` coupling contributes `(E/Λ)²`, a dimension-eight
operator `(E/Λ)⁴`. At long distances only the relevant and marginal
couplings survive, and those are exactly the couplings of a
renormalizable theory. So a renormalizable theory is not a fundamental
principle. It is what any theory looks like from far enough away, and
the irrelevant operators are small corrections suppressed by powers of
`E/Λ`, which can be included systematically as an *effective field
theory*.

The same argument says what to expect of relevant couplings: of natural
size `Λ²` for a mass. A light scalar, `m ≪ Λ`, needs its relevant
coupling tuned against the `Λ²` that Example 6.16 found, which is the
fine-tuning or hierarchy problem of the Higgs mass, and in statistical
physics the need to tune the temperature to reach a critical point.

The classic case of an irrelevant coupling is Fermi's theory of the weak
interaction, a four-fermion contact term with coupling `G_F` of
dimension −2 (Chapter 4). Its amplitudes grow like `G_F E²` and become of
order one near `G_F^{−1/2}`. Before that, the W boson appears and
replaces the contact interaction by an exchange: the effective theory
announces its own breakdown.

**Example 6.19** (Fermi's constant as an irrelevant coupling). The
program prints the dimensionless strength `G_F E²` of the weak
interaction at four energies, and the strength of the `φ⁶` coupling
generated in Example 6.16 at two energies below its cutoff:

```text
--- Example 6.19: Fermi's constant as an irrelevant coupling
G_F = 1.1663787e-05 GeV^-2, [G_F] = -2;  G_F^(-1/2) = 292.8 GeV
  E =    0.1 GeV: dimensionless strength G_F E^2 = 1.1664e-07
  E =      1 GeV: dimensionless strength G_F E^2 = 1.1664e-05
  E =     10 GeV: dimensionless strength G_F E^2 = 1.1664e-03
  E =    100 GeV: dimensionless strength G_F E^2 = 1.1664e-01
  generated phi^6 at E = 0.1 Lambda: g6 E^2 = 2.8497e-03
  generated phi^6 at E = 0.01 Lambda: g6 E^2 = 2.8497e-05
```

The weak interaction is weak at low energy because its coupling is
irrelevant: at 1 GeV it is `10⁻⁵`, and at 0.1 GeV a hundred times less.
Each decade of energy is a factor 100. The scale `G_F^{−1/2} = 293 GeV` marks
where it would become strong, and the W (about 80 GeV) and the
electroweak scale `v = 246 GeV` sit just below. The generated `φ⁶`
follows the same law with `Λ` in place of `G_F^{−1/2}`.

#### Marginal Couplings: Loops Decide

A marginal coupling neither grows nor shrinks under rescaling, so the
first loop correction decides. For `φ⁴` in `d = 4`, `β = bλ² > 0`: the
coupling decreases toward the infrared, but only logarithmically, like
`1/(b|t|)`. It is *marginally irrelevant*. QCD's gauge coupling, with
`β < 0`, is *marginally relevant* and grows toward the infrared
(Chapter 10). The difference between a logarithm and a power is enormous
in practice: a marginally irrelevant coupling can stay important over
many decades.

**Example 6.20** (`φ⁴` in the infrared: marginally irrelevant). From
`λ = 1` at `μ₀`, the program flows toward the infrared with
`qfd.phi4_flow_numeric` at negative `t`, prints `b|t|λ(t)`, which tends
to 1 if `λ ∝ 1/(b|t|)`, and for comparison the logarithm of the factor
`e^{2t}` by which an irrelevant coupling of dimension −2 would have
shrunk:

```text
--- Example 6.20: phi^4 in the infrared: marginally irrelevant
from lambda = 1 at mu0, flowing to mu = e^t mu0, t < 0:
  t        lambda(t)     b|t| lambda(t)   irrelevant [g] = -2 for comparison: log10 e^{2t}
      -10   8.403522e-01   0.159648        -8.7
     -100   3.448547e-01   0.655145        -86.9
    -1000   5.000570e-02   0.949994        -868.6
   -10000   5.236227e-03   0.994764        -8685.9
```

After 100 e-folds, 43 decades of scale, the quartic coupling has fallen
only to a third of its value, while a dimension −2 coupling would have
shrunk by 87 orders of magnitude. Eventually the asymptotic law
`λ ≈ 1/(b|t|)` takes over, independent of the starting value: the
infrared is free, but approached with exasperating slowness. This is the
behaviour at the upper critical dimension, where mean-field exponents
hold up to logarithmic corrections (Exercise 6.27).

#### Exercises

**Exercise 6.19.** Show that `φⁿ` is marginal at `d_c = 2n/(n − 2)`. Find
`d_c` for `n = 3`, 4 and 6.

<details><summary>Answer</summary>

Set `d − n(d − 2)/2 = 0`. This gives `d(n − 2) = 2n`, so `d_c = 6` for
`φ³`, 4 for `φ⁴` and 3 for `φ⁶`. Below `d_c` the operator is relevant,
above it irrelevant.

</details>

**Exercise 6.20.** Classify `(∂φ)²φ²` in `d = 3`, and `φ⁸` and `φ¹⁰⁰` in
`d = 2`. Why are all polynomial interactions relevant in two dimensions?

<details><summary>Answer</summary>

In `d = 3`, `[φ] = ½` and `[g] = 3 − 2 − 2 = −1`: irrelevant. In
`d = 2`, `[φ] = 0`, so `[g] = 2` for every `φⁿ`: all relevant. A
dimensionless field can appear to any power without changing dimensions,
which is why two-dimensional models (sigma models, sine-Gordon) can have
non-polynomial potentials and still be renormalizable.

</details>

**Exercise 6.21.** At what energy does the weak interaction reach a
dimensionless strength `G_F E² = 0.01`?

<details><summary>Answer</summary>

`E = √(0.01/G_F) = 0.1 G_F^{−1/2} = 29.3 GeV`. The Fermi theory itself
fails sooner than its strength suggests. It breaks down at the mass of the
exchanged particle, `M_W = gv/2 ≈ 80 GeV`, which lies below `G_F^{−1/2}`
by a factor of the weak coupling `g ≈ 0.65`; the W propagator corrects the
contact interaction by `E²/M_W²`, already 13% at 29.3 GeV. An effective
theory's breakdown scale is `Λ`, not `|g|^{1/[g]}`, and the two differ by
powers of the underlying coupling.

</details>

## 6.4 Fixed Points

A flow in the space of couplings is a dynamical system, and the first
thing to find in a dynamical system is where it stands still. A fixed
point of the RG is a theory that looks the same at every scale. Near one,
the flow is linear, and its eigenvalues are the critical exponents.

### 6.4.1 Fixed Points and Their Linearization

#### Scale Invariance Where β Vanishes

If `β(g*) = 0` for every coupling, nothing runs: the theory has no
intrinsic scale, and correlation functions are pure power laws, with
exponents set by the anomalous dimensions (Section 6.1.2). The free
theory, `g = 0`, is always one: the *Gaussian fixed point*. Others need a
balance between the classical scaling and the loops.

In `d = 4 − ε` the dimensionless coupling `u = λμ^{−ε}` has the flow

    μ du/dμ = −εu + bu²,

the classical term `−εu` (since `[λ] = ε` is now relevant) against the
one-loop `bu²`. Besides `u = 0` there is a zero at

    u* = ε/b = 16π²ε/3,

the *Wilson–Fisher fixed point* (Wilson and Fisher 1972). It is small when
`ε` is small, which is what makes the *ε-expansion* possible: the fixed
point of `d = 4 − ε` is in reach of perturbation theory, and its
properties come out as power series in `ε`. For `ε > 0` the flow toward
the infrared carries any positive `u` to `u*`, from below or above. The
equation is solved like the four-dimensional one: with `x = 1/u`,
`dx/dt = εx − b`, so

    u(t) = 1/(b/ε + (1/u₀ − b/ε) e^{εt}),

and as `t → −∞` the exponential dies and `u → ε/b`. The approach is
exponential in `t`, a power of `μ`: the deviation shrinks like `e^{εt}`.

**Example 6.21** (Flowing into the Wilson–Fisher coupling). In `d = 3`
(`ε = 1`) the program flows from `u₀ = 1` (below `u*`) and `u₀ = 500`
(above) toward the infrared with `qfd.phi4_flow_numeric`, passing the
`ε`-dimensional β as a lambda, and compares with the closed form:

```text
--- Example 6.21: Flowing into the Wilson-Fisher coupling
d = 3 (eps = 1): u* = 16 pi^2/3 = 52.637890
  u0      t       u(t), DOP853     closed form     (u - u*)/u*
      1    -10       52.514777        52.514777    -2.3389e-03
      1    -20       52.637885        52.637885    -1.0643e-07
    500     -2       59.889813        59.889813    +1.3777e-01
    500     -5       52.957148        52.957148    +6.0652e-03
    500    -10       52.640028        52.640028    +4.0622e-05
deviation ratio between t = -10 and t = -20: 21974.95  (e^(10 eps) = 22026.47)
```

Both starts end at `u* = 52.638`, which is large in absolute terms but
`u*/16π² = 1/3` in loop units, the true expansion parameter. Ten e-folds
apart the deviation shrinks by `e^{10}` to 0.2%, the small difference
being the nonlinear part of the approach. The fixed point attracts along
`u`: whatever the microscopic quartic coupling, the long-distance theory
has the same one.

#### The Stability Matrix

With several couplings `g_i`, linearize the flow near a fixed point:
`g = g* + δg`, and

    μ dδg_i/dμ = M_ij δg_j,     M_ij = ∂β_i/∂g_j at g*.

If `M` has an eigenvector `v` with eigenvalue `−y`, a deviation along `v`
evolves as `μ^{−y}`. For `y > 0` it *grows* toward the infrared
(`μ → 0`): a *relevant* direction with *RG eigenvalue* `y`. For `y < 0`
it dies: irrelevant. This generalizes `[g]` of Section 6.3, which are the
eigenvalues at the Gaussian point when loops are ignored; at an
interacting fixed point the eigenvalues include loop corrections.

For `(r, u)` in `d = 4 − ε`, with `β_r = (−2 + u/16π²)r` and
`β_u = −εu + bu²`,

    M = [[−2 + u*/16π²,  r*/16π²],
         [0,             −ε + 2bu*]].

At the Gaussian point `(0, 0)` the eigenvalues are `−2` and `−ε`: both
relevant for `ε > 0`, so the Gaussian point is unstable in two
directions. At the Wilson–Fisher point `u*/16π² = ε/3` and `2bu* = 2ε`,
so the eigenvalues are `−(2 − ε/3)` and `+ε`. Only `r` is relevant, with

    y_t = 2 − ε/3,

and `u` is irrelevant with eigenvalue `ω = ε`, the rate of the approach in
Example 6.21. The relevant direction is the "temperature": `r` is the
distance from criticality. The module computes `M` by central
differences in `qfd.rg_stability_matrix(beta, point)`, which works for any
flow handed to it.

**Example 6.22** (Eigenvalues at the Gaussian and Wilson–Fisher points).
At `ε = 1`:

```text
--- Example 6.22: Eigenvalues at the Gaussian and Wilson-Fisher points
Gaussian       (r*, u*/16pi^2) = (0, 0.000000): M = [[-2.000000, +0.000000], [+0.000000, -1.000000]], eigenvalues -2.000000, -1.000000
Wilson-Fisher  (r*, u*/16pi^2) = (0, 0.333333): M = [[-1.666667, +0.000000], [+0.000000, +1.000000]], eigenvalues -1.666667, 1.000000
nu = 1/y_t = 1/(2 - eps/3) = 0.600000
```

The numerical matrices agree with the hand formulas, and the Wilson–Fisher
point has exactly one relevant direction. That is the structure behind
universality: a one-parameter family of systems (one knob, the
temperature) must be tuned to reach the fixed point, and every other
deviation, including whatever the microscopic coupling was, fades away.
The last line anticipates Section 6.4.2: `ν = 1/y_t`.

#### Exercises

**Exercise 6.22.** In `d = 3` (`ε = 1`), solve `μ du/dμ = −εu + bu²` in
closed form. Starting from `u = 1` at `μ₀`, find `u` at `μ = μ₀e⁻⁵` and
compare with `u*`.

<details><summary>Answer</summary>

With `x = 1/u`, `dx/dt = εx − b`, so
`u(t) = 1/(b/ε + (1/u₀ − b/ε)e^{εt})`. At `t = −5`, `u = 39.051`,
approaching `u* = 52.638` from below. The infrared flow is attracted to
the Wilson–Fisher point.

</details>

**Exercise 6.23.** Derive the stability matrix of the `(r, u)` flow by
hand, and show that the Wilson–Fisher eigenvalues are `−(2 − ε/3)` and
`+ε` for any `ε`.

<details><summary>Answer</summary>

`∂β_r/∂r = −2 + u/16π²`, `∂β_r/∂u = r/16π²`, `∂β_u/∂r = 0`,
`∂β_u/∂u = −ε + 2bu`. At `r* = 0`, `u* = ε/b`, the matrix is diagonal
with entries `−2 + ε/(16π²b) = −2 + ε/3` and `−ε + 2ε = ε`.

</details>

**Exercise 6.24.** For `N` components, `β_u = −εu + (N + 8)u²/(3·16π²)`
and `γ_m = (N + 2)u/(3·16π²)`. Show that `y_t = 2 − (N + 2)ε/(N + 8)` and
evaluate `ν = 1/y_t` at `ε = 1` for `N = 1` to 4.

<details><summary>Answer</summary>

`u*/16π² = 3ε/(N + 8)`, so `−2 + γ_m(u*) = −2 + (N + 2)ε/(N + 8)`. At
`ε = 1`: `ν = 0.600000`, `0.625000`, `0.647059` and `0.666667` for
`N = 1, 2, 3, 4`, which the program confirms with
`qfd.rg_stability_matrix`. Larger `N` means larger `ν`, the trend of the
measured three-dimensional exponents (Chapter 7).

</details>

### 6.4.2 The Wilson–Fisher Point and Universality

The eigenvalues of the stability matrix become observable through the
correlation length. This section follows trajectories that start near,
but not at, the critical surface, and shows that the exponent does not
depend on where they start.

#### Crossover to the Fixed Point

The `r` equation is linear in `r`, so it can be integrated along any
`u(t)`: `ln(r/r₀) = −2t + ∫₀ᵗ u/16π² dt′`. With the closed-form `u(t)`
the integral is elementary (Exercise 6.25), and the result is

    r(t) = r₀ e^{−(2−ε/3)t} ((c + d)/(c + d e^{εt}))^{1/3},    c = b/ε, d = 1/u₀ − c.

For `t → −∞` the last factor tends to `(u*/u₀)^{1/3}`, a constant. So
every trajectory eventually grows like `e^{−y_t t}` with the same
`y_t`, but with an amplitude that depends on the starting coupling.
Exponents are universal; amplitudes are not. The local exponent
`d ln r/d ln μ = −2 + u(t)/16π²` slides from its starting value to
`−y_t` as `u` reaches `u*`: a *crossover* from the initial behaviour to
the fixed point's.

**Example 6.23** (Same exponent, different amplitude). The program
integrates the two-coupling flow with DOP853 (carrying `ln r`, so that
`r₀ = 10⁻¹²` keeps full accuracy), from `u₀ = u*/2` and `u₀ = 2u*`, and
prints the local exponent and the amplitude `r e^{y_t t}/r₀`, checked
against the closed form at every row:

```text
--- Example 6.23: Same exponent, different amplitude
r0 = 1e-12; local exponent d ln r/d ln mu and amplitude r e^{y_t t}/r0, y_t = 5/3:
  t        u0 = u*/2: slope   amplitude     u0 = 2u*: slope   amplitude
     -1   -1.756314       1.134995      -1.591533       0.849342
     -2   -1.706401       1.207727      -1.642474       0.812456
     -5   -1.668898       1.257104      -1.665540       0.794594
    -10   -1.666682       1.259902      -1.666659       0.793707
    -15   -1.666667       1.259921      -1.666667       0.793701
limits: slope -(2 - eps/3) = -1.666667; amplitudes (u*/u0)^(1/3) = 1.259921 and 0.793701
```

The two trajectories start with different exponents, `−1.83` and `−1.33`
at `t = 0`, and both reach `−5/3` to six digits by `t = −15`. Their
amplitudes settle at different values, `2^{1/3}` and `2^{−1/3}`. Two
magnets with different microscopic couplings have different critical
temperatures and different prefactors, but the same exponents.

#### The Correlation Length Exponent

The flow stops being critical when `r` becomes of order one: then the
mass term dominates, fluctuations at longer wavelengths are suppressed,
and the correlation length is the inverse of the scale where that
happens, `ξ ≈ 1/μ_ξ` with `r(μ_ξ) = 1`. Near the fixed point
`r(t) ≈ A r₀ e^{−y_t t}`, so `μ_ξ/μ₀ = (A r₀)^{1/y_t}` and

    ξ ∝ r₀^{−ν},     ν = 1/y_t.

Since `r₀` is proportional to `T − T_c` near the critical temperature,
this is the law `ξ ∝ |T − T_c|^{−ν}` of critical phenomena, with
`ν = 1/(2 − ε/3)`: 0.6 at `ε = 1`, against ½ in mean field.

This is universality in the sense of the opening. Different liquids at
their critical points, water, carbon dioxide or xenon, have different
critical temperatures and pressures, but the same exponent `ν`, because
their microscopic differences are irrelevant directions that die out
under coarse-graining. They all flow to the same fixed point and inherit
its single relevant eigenvalue.

**Example 6.24** (`ν` from the flow for four starting couplings). The
program finds `ξ = 1/μ` at the point where `r` reaches 1, by an event
in the ODE solver, for `r₀ = 10⁻⁴` to `10⁻¹⁰`, and fits
`qfd.log_log_slope` over the last three:

```text
--- Example 6.24: nu from the flow for four starting couplings
xi = 1/mu where r(mu) reaches 1, from r0 at mu0 = 1; nu = -slope of ln xi against ln r0
  u0/u*      xi(1e-4)      xi(1e-6)      xi(1e-8)      xi(1e-10)     nu
    0.0   1.000000e+02  1.000000e+03  1.000000e+04  1.000000e+05   0.500000
    0.5   2.188719e+02  3.465924e+03  5.492823e+04  8.705508e+05   0.599994
    1.0   2.511886e+02  3.981072e+03  6.309573e+04  1.000000e+06   0.600000
    2.0   2.884399e+02  4.572951e+03  7.247787e+04  1.148698e+06   0.600002
```

Starting exactly at `u = 0`, the flow stays on the Gaussian point and
`ν = ½`, the mean-field value. Any positive `u₀` gives `ν = 0.6` to five
digits, with different correlation lengths at the same `r₀`. At
`u₀ = u*` the law is exact, `ξ = r₀^{−3/5}`. The small deviations for
`u₀ ≠ u*` are *corrections to scaling*, of relative size `r₀^{ων}`, from
the irrelevant direction. The one-loop `ν = 0.6` is not the
three-dimensional Ising value 0.6301; Chapter 7 takes the ε-expansion to
second order and compares.

#### Above Four Dimensions

For `ε < 0`, `d > 4`, the fixed point `u* = ε/b` is negative, where the
potential is unbounded below: unphysical. The Gaussian point now has
eigenvalues `−2` and `−ε > 0`, so `u` is irrelevant there and only `r` is
relevant. Every positive `u₀` flows to `u = 0` in the infrared, and the
exponents are the Gaussian ones: mean-field theory is exact above four
dimensions. At `d = 4` exactly, `u` is marginal and decays logarithmically
(Example 6.20), so mean-field exponents hold with logarithmic corrections.
Four is the *upper critical dimension* of the Ising class.

**Example 6.25** (Above four dimensions the Gaussian point takes over). At
`ε = −0.5` the program locates the fixed points and repeats the `ν`
measurement of Example 6.24 from `u₀/16π² = 0.5`:

```text
--- Example 6.25: Above four dimensions the Gaussian point takes over
d = 4.5 (eps = -0.5): Wilson-Fisher point at u*/16pi^2 = -0.166667 (negative: unphysical)
Gaussian eigenvalues -2.000000, 0.500000: one relevant direction (r), u irrelevant
u0/16pi^2 = 0.5: xi = 1.245396e+02, 1.255436e+03, 1.258513e+04, 1.259477e+05;  nu = 0.500349
closer to criticality, r0 = 1e-16 ... 1e-20: nu = 0.500001
```

The exponent is ½, the mean-field value, and the corrections to scaling
are larger than at `ε = 1` because the irrelevant eigenvalue, `|ε| = 0.5`,
is smaller: the coupling dies more slowly. Closer to criticality they
fade, as they must.

#### Exercises

**Exercise 6.25.** Derive the closed form for `r(t)` used in Example 6.23
and its limit `(u*/u₀)^{1/3}`.

<details><summary>Answer</summary>

With `u = 1/(c + de^{εt})`,
`∫₀ᵗ dt′/(c + de^{εt′}) = (1/c)[t − (1/ε) ln((c + de^{εt})/(c + d))]`.
Multiply by `1/16π²` and use `1/(16π²c) = ε/(16π²b) = ε/3`:
`ln(r/r₀) = −(2 − ε/3)t + (1/3) ln((c + d)/(c + de^{εt}))`. As
`t → −∞`, `(c + d)/c = 1/(u₀c) = u*/u₀`.

</details>

**Exercise 6.26.** The flow gives `ν = 0.6` at `ε = 1`, the expansion
`ν = ½ + ε/12` gives 0.5833, and the three-dimensional Ising value is
0.6301. Explain why `1/(2 − ε/3)` and `½ + ε/12` differ, and why neither
should be expected to match the measured value.

<details><summary>Answer</summary>

`1/(2 − ε/3) = ½(1 + ε/6 + ε²/36 + …)`: it agrees with `½ + ε/12` at
first order and differs by a partial, uncontrolled set of higher-order
terms. At `ε = 1` the terms of order `ε²`, which one loop does not
determine (they need the two-loop β and `γ`), are not small. Chapter 7
adds them.

</details>

**Exercise 6.27.** At `ε = 0`, from `u₀ = 1`, show that `r(t) =
r₀e^{−2t}(λ(t)/λ₀)^{1/3}` and hence `ξ ∝ r₀^{−1/2}(1 + bλ₀ ln ξ)^{1/6}`.
Evaluate `ln ξ/ln(1/r₀)` for `r₀ = 10⁻¹⁰` and `10⁻⁴⁰`.

<details><summary>Answer</summary>

This is the running mass of Example 6.3 read toward the infrared:
`r = r₀e^{−2t}(λ/λ₀)^{1/3}` with `λ = 1/(1 + b|t|)` for `λ₀ = 1`.
Setting `r = 1` at `t = −ln ξ` gives
`ξ² = r₀^{−1}(1 + b ln ξ)^{1/3}`. The program finds
`ln ξ/ln(1/r₀) = 0.501435` and `0.501139`: mean field with a logarithmic
correction that fades only as the inverse logarithm.

</details>

## Further reading

- C. G. Callan, *Broken scale invariance in scalar field theory*,
  Physical Review D, 1970.
- K. Symanzik, *Small distance behaviour in field theory and power
  counting*, Communications in Mathematical Physics, 1970.
- K. G. Wilson and M. E. Fisher, *Critical exponents in 3.99 dimensions*,
  Physical Review Letters, 1972.
- K. G. Wilson and J. Kogut, *The renormalization group and the ε
  expansion*, Physics Reports, 1974.
- T. Appelquist and J. Carazzone, *Infrared singularities and massive
  fields*, Physical Review D, 1975.
- M. Aizenman and H. Duminil-Copin, *Marginal triviality of the scaling
  limits of critical 4D Ising and φ⁴₄ models*, Annals of Mathematics,
  2021.
- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field
  Theory*, Addison-Wesley, 1995.
- J. Cardy, *Scaling and Renormalization in Statistical Physics*,
  Cambridge University Press, 1996.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed.,
  Oxford University Press, 2002.
