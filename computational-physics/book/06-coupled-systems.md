# Chapter 6 — Coupled Nonlinear Systems

The pendulum of [Chapter 5](05-pendulum.md) showed the first lesson of nonlinear dynamics with a single degree of freedom: the period depends on the amplitude. This chapter couples two variables nonlinearly and studies the two systems that started the subject. In the Lotka–Volterra predator–prey model, prey `x` and predators `y` feed back on each other and their populations cycle without end. The Van der Pol oscillator is a circuit whose nonlinear damping pumps energy into small oscillations and drains it from large ones. The first system conserves a quantity and has a continuous family of cycles. The second conserves nothing and has a single cycle that attracts every orbit.

The two systems sit on opposite sides of the line between conservative and dissipative dynamics. Lotka–Volterra is a Hamiltonian system in disguise. In logarithmic variables it takes the separable form `H = T(p) + U(q)` of [Chapter 3](03-ode-integrators.md), so leapfrog and its shadow Hamiltonian apply unchanged. Van der Pol has a *limit cycle*, an isolated periodic orbit that attracts its neighbours, which no linear and no Hamiltonian system can have. We derive its amplitude and period in two limits. For weak nonlinearity we use averaging. For strong nonlinearity we use a slow–fast analysis whose Airy-function correction the numerics confirm to about three digits.

After this chapter you can classify planar fixed points, find and use a conserved quantity, choose an integrator that respects it, measure periods reliably, derive amplitude equations by averaging, and compute the Floquet multipliers that decide whether a periodic orbit is stable. In [Chapter 7](07-logistic-map.md) and [Chapter 8](08-lorenz.md) the attractors stop being closed curves, and Floquet multipliers turn into Lyapunov exponents. The course code is `demo_coupled_nonlinear()` in `main.c`. The worked examples come from `book/examples/ch06.c`, which defines a `System` interface (a vector field, optionally separable) and an `Integrator` interface (one step of a method). That program prints and checks every number quoted below.

## 6.1 Phase-Plane Analysis of Two-Dimensional Flows

Fixed points and conserved quantities tell us much about a planar system before we integrate anything.

### 6.1.1 Fixed Points and Linearization

Near a fixed point a nonlinear system looks linear, and the eigenvalues of that linear system describe the local motion.

#### Autonomous Systems and the Phase Plane

An *autonomous* system `ẏ = f(y)` has a right-hand side with no explicit time dependence. For `y ∈ ℝ²`, the space of states is the *phase plane*. Solutions of a smooth ODE are unique, so exactly one *trajectory* passes through each point and two trajectories never cross. The Poincaré–Bendixson theorem (Strogatz (2015)) turns this into a strong statement: a bounded planar orbit can only approach a fixed point or a closed orbit, so there is no chaos in two dimensions. A *fixed point* `y*` has `f(y*) = 0`. Setting `y = y* + δ` and keeping first-order terms gives the *linearization*

    δ̇ = J δ,    J_ij = ∂f_i/∂y_j at y*,

where `J` is the *Jacobian*. The Lotka–Volterra (LV) model of Lotka (1925) and Volterra (1926), with unit rates, is

    ẋ = x − xy,    ẏ = xy − y.

Alone, the prey grow (`ẋ = x`) and the predators die out (`ẏ = −y`). The `xy` terms are encounters, which remove prey and feed predators. The fixed points are `(0, 0)` and `(1, 1)`, and

    J(x, y) = [[1 − y, −x], [y, x − 1]].

**Example 6.1** (Fixed points of Lotka–Volterra). The program evaluates `J` by central differences, checks that every entry is an integer to `10⁻⁹`, and gets the eigenvalues from the trace and determinant:

```text
--- Example 6.1: Fixed points of Lotka-Volterra
(x, y) = (1, 1): J = [[0, -1], [1, 0]], trace 0.0, det 1.0, eigenvalues +-1.0000 i
(x, y) = (0, 0): J = [[1, 0], [0, -1]], trace 0.0, det -1.0, eigenvalues +1.0000, -1.0000
linear period at (1, 1): 2 pi / 1 = 6.283185
```

At `(1, 1)` the linearized motion is a rotation at unit frequency, so small cycles have period `2π`. The origin is a *saddle*: prey grow along the `x` axis and predators decay along the `y` axis. Both axes are invariant, since a population that starts at zero stays at zero.

#### Classifying Fixed Points by Trace and Determinant

For a 2 × 2 matrix with trace `τ` and determinant `Δ`, the eigenvalues solve `λ² − τλ + Δ = 0`:

    λ = τ/2 ± √(τ²/4 − Δ).

If `Δ < 0` the point is a *saddle*. If `Δ > 0` and `τ² > 4Δ` it is a *node*, and if `Δ > 0` and `τ² < 4Δ` a *focus* (spiral). Either is stable for `τ < 0` and unstable for `τ > 0`. If `τ = 0` and `Δ > 0` it is a linear *center*. By the Hartman–Grobman theorem, the linearization predicts the local nonlinear behaviour only at a *hyperbolic* fixed point, one where no eigenvalue has zero real part. A center is not hyperbolic. A small nonlinear term can turn it into a slow spiral (`ẍ + x = −εẋ³` spirals inward), so the LV center needs the conserved quantity of 6.1.2.

The Van der Pol oscillator (van der Pol (1926)), `ẍ − μ(1 − x²)ẋ + x = 0`, becomes the system `ẋ = v`, `v̇ = μ(1 − x²)v − x`. At its only fixed point, the origin, `J = [[0, 1], [−1, μ]]`, so `τ = μ` and `Δ = 1`.

**Example 6.2** (The Van der Pol origin is a repeller). For `μ = 0.1` the eigenvalues `μ/2 ± i√(1 − μ²/4)` make the origin an unstable focus. In a simulation started at `x = 0.01`, successive maxima of `x` should grow at the rate `μ/2` and be spaced by the damped period `2π/√(1 − μ²/4)`:

```text
--- Example 6.2: The Van der Pol origin is a repeller
mu = 0.1: eigenvalues 0.050000 +- 0.998749i  (mu/2 = 0.05, sqrt(1 - mu^2/4) = 0.998749)
RK4 from x = 0.01: maxima grow at rate 0.0500 per unit time, spacing 6.291
linear theory: rate 0.0500, damped period 2 pi / 0.998749 = 6.291
mu = 3:   eigenvalues 2.618034 and 0.381966 (unstable node)
```

For `μ > 2` the origin is an unstable node, with eigenvalues `(3 ± √5)/2` at `μ = 3`. Either way, orbits leave the origin. Section 6.3.1 shows they cannot escape to infinity either, so something must lie in between.

#### Exercises

**Exercise 6.1.** For `ẋ = ax − bxy`, `ẏ = dxy − cy` with positive constants, find the coexistence fixed point and show that the linearized period there is `2π/√(ac)`. Evaluate it for `a = 2`, `c = 0.5`.

<details><summary>Answer</summary>

The fixed point is `(c/d, a/b)`, where `J = [[0, −bc/d], [ad/b, 0]]`. The trace is 0 and the determinant `ac`, so `λ = ±i√(ac)` and the period is `2π/√(ac)`. For `a = 2`, `c = 0.5` this is `2π ≈ 6.283185`.

</details>

**Exercise 6.2.** Classify the Van der Pol origin for every real `μ`.

<details><summary>Answer</summary>

`τ = μ` and `Δ = 1`. The origin is an unstable focus for `0 < μ < 2` and an unstable node for `μ > 2`. It is a stable focus for `−2 < μ < 0` and a stable node for `μ < −2`. At `|μ| = 2` the node is degenerate, and at `μ = 0` it is the harmonic center. At `μ = 1.99` the imaginary part is still about 0.0999. At `μ = 2.01` it is zero.

</details>

### 6.1.2 Conserved Quantities and Phase-Space Volume

A conserved quantity confines each orbit to a curve. Without one, and with area contracting, attractors become possible.

#### First Integrals

A *first integral* is a function `V(x, y)` with `dV/dt = ∇V · f = 0` along every trajectory. For LV, divide the two equations to eliminate time and separate the variables:

    dy/dx = y(x − 1) / (x(1 − y))   ⟹   (1 − y)/y dy = (x − 1)/x dx.

Integrating gives `ln y − y = x − ln x + const`, so

    V(x, y) = x − ln x + y − ln y

is conserved. Each term `u − ln u` is convex with its minimum 1 at `u = 1`. So `V` has a single minimum `V = 2` at `(1, 1)`, and its level sets in the positive quadrant are closed convex curves. **Every LV orbit with `x, y > 0` is periodic.** The nonlinear center really is a center. The course monitors this `V` in `demo_coupled_nonlinear()`. When no analytic solution exists, an invariant is how we gain trust in a simulation.

**Example 6.3** (The Lotka–Volterra invariant). The program checks `∇V · f = 0` at random points. It then predicts the range of the orbit through `(2, 1)` without integrating anything. The prey are extremal where `ẋ = 0`, that is, at `y = 1`, so `x − ln x = V₀ − 1`, which Newton's method solves. Since `V` is symmetric in `x` and `y`, the predators have the same range:

```text
--- Example 6.3: The Lotka-Volterra invariant
grad V . f at 1000 random points: max relative size 3.5e-16
orbit through (2, 1): V0 = 3 - ln 2 = 2.306853
turning points from x - ln x = V0 - 1: x = 0.406376 and x = 2.000000
RK4, h = 1e-3, t = 40: x in [0.406376, 2.000000], y in [0.406376, 2.000000]
```

The simulation reproduces the level-set prediction to every printed digit.

#### Liouville's Theorem and Why Conservative Systems Cannot Attract

A blob of initial conditions changes its area at the rate `dA/dt = ∫ (∇ · f) dA`, where `∇ · f` is the *divergence*. Along one trajectory, the Jacobian of the flow map `Φ_t` obeys `d/dt ln det DΦ_t = ∇ · f`, which is Jacobi's formula, the identity behind `det e^{tA} = e^{t tr A}`. A Hamiltonian flow `q̇ = ∂H/∂p`, `ṗ = −∂H/∂q` has divergence `∂²H/∂q∂p − ∂²H/∂p∂q = 0`, so it preserves area (Liouville's theorem). An attracting cycle would squeeze a ring of initial conditions onto a curve of zero area. **An area-preserving flow cannot attract.**

LV in `(x, y)` has divergence `(1 − y) + (x − 1) = x − y ≠ 0`. That does not contradict the conservation of `V`. Because `ẋ/x = 1 − y` and `ẏ/y = x − 1`, we have `x − y = d/dt ln(xy)`, and Jacobi's formula integrates to `det DΦ_t = x(t)y(t)/(x₀y₀)`.

**Example 6.4** (Phase-space area in two coordinate systems). The program integrates the *variational equations* `δ̇ = Jδ` for two tangent vectors from `(2, 1)` to `t = 3`, both in `(x, y)` and in the variables `q = ln y`, `p = ln x` of 6.2.1:

```text
--- Example 6.4: Phase-space area in two coordinate systems
flow map over t = 3 from (x, y) = (2, 1); now at (0.412854, 0.869495)
det D Phi in (x, y): 0.1794872502   x(t) y(t) / (x0 y0) = 0.1794872502
det D Phi in (q, p): 1.0000000000
```

In `(x, y)` the blob shrinks to 18% of its area, exactly as predicted. In `(q, p)` it keeps its area. The preserved measure is `dx dy/(xy) = dq dp`, the first sign that LV is Hamiltonian in logarithmic variables.

#### Exercises

**Exercise 6.3.** Find the first integral of `ẋ = ax − bxy`, `ẏ = dxy − cy`.

<details><summary>Answer</summary>

Separating variables gives `(a − by)/y dy = (dx − c)/x dx`, so `V = dx − c ln x + by − a ln y`. Its minimum is at `(c/d, a/b)`.

</details>

**Exercise 6.4.** Show that Van der Pol (`μ > 0`) has no continuous first integral other than a constant.

<details><summary>Answer</summary>

Every orbit except the fixed point approaches the limit cycle (6.3.1). By continuity a conserved `V` takes on each orbit the value it has on the cycle. So `V` is constant on the whole plane minus the origin, and by continuity everywhere.

</details>

## 6.2 Lotka–Volterra as a Hamiltonian System

The invariant `V` and the area-preserving logarithmic variables point to a Hamiltonian structure. In canonical variables LV is separable, the symplectic integrators of [Chapter 3](03-ode-integrators.md) apply to it, and its period follows from an area integral.

### 6.2.1 Canonical Logarithmic Variables

A change of variables decides which integrators are natural and which errors are impossible.

#### The Change of Variables

Let `q = ln y` and `p = ln x`. Then `q̇ = ẏ/y = e^p − 1` and `ṗ = ẋ/x = 1 − e^q`. For

    H(q, p) = e^q − q + e^p − p

we have `∂H/∂p = e^p − 1` and `−∂H/∂q = 1 − e^q`, so `q̇ = ∂H/∂p` and `ṗ = −∂H/∂q`. These are Hamilton's equations, and `H` is exactly the invariant `V`. The predator log-population is the coordinate and the prey log-population its momentum. `H` is *separable*, `H = T(p) + U(q)` with `T = e^p − p` and `U = e^q − q`. The "kinetic energy" is not quadratic, but splitting methods only need each part's flow to be solvable exactly.

**Example 6.5** (The same flow in two sets of variables). At `(x, y) = (2, 0.5)` the program evaluates the LV vector field and the generic `separable_rhs` with `dTdp = e^p − 1` and `dUdq = e^q − 1`:

```text
--- Example 6.5: The same flow in two sets of variables
at (x, y) = (2, 0.5): x'/x = 0.500000, y'/y = 1.000000
at (q, p) = (ln 0.5, ln 2): p' = 0.500000, q' = 1.000000
V(x, y) = 2.500000000000   H(q, p) = 2.500000000000
```

The fields agree (`ṗ = 1 − y`, `q̇ = x − 1`), and `H = V`. In `ch06.c`, LV in `(q, p)` is just another separable `System`, so every separable integrator accepts it.

#### Separable Structure and the Leapfrog Splitting

The flow of `U` alone is a *kick*, `p ← p − hU′(q)`. The flow of `T` alone is a *drift*, `q ← q + hT′(p)`. Leapfrog (velocity Verlet) composes them symmetrically:

```c
static void leapfrog_step(const Integrator *self, const System *s, double *y, double h)
{
    (void)self;
    int n = s->dim / 2;
    double f[MAXDIM];
    s->dUdq(s, y, f);
    for (int i = 0; i < n; i++) y[n + i] -= h / 2 * f[i];
    s->dTdp(s, y + n, f);
    for (int i = 0; i < n; i++) y[i] += h * f[i];
    s->dUdq(s, y, f);
    for (int i = 0; i < n; i++) y[n + i] -= h / 2 * f[i];
}
```

Each sub-step is an exact Hamiltonian flow, so the composition is *symplectic*. It is also time-symmetric and second order. And since `x = e^p` and `y = e^q`, **the populations stay positive automatically**. Explicit Euler in `(x, y)` has no such protection. Its update `x_{n+1} = x_n(1 + h(1 − y_n))` goes negative as soon as `y_n > 1 + 1/h`.

**Example 6.6** (Explicit Euler loses positivity, leapfrog cannot). With `h = 0.1` from `(2, 1)`, Euler spirals outward, as it does on any center ([Chapter 3](03-ode-integrators.md)), until the predator peak passes 11:

```text
--- Example 6.6: Explicit Euler loses positivity, leapfrog cannot
explicit Euler, h = 0.1, from (2, 1): after 560 steps V has grown
  from 2.3069 to 29.55 and y = 31.619 > 1 + 1/h = 11; step 561 gives x = -4.4441
leapfrog in (q, p), h = 0.1, 10^6 steps: min x = 0.406005, max |H - H0| = 1.27e-03
```

At `t ≈ 56` Euler predicts a negative number of prey. Leapfrog with the same step runs to `t = 10⁵`. Its minimum prey value stays within 0.1% of the exact 0.406376, and its invariant error never exceeds `1.3 × 10⁻³`.

#### Exercises

**Exercise 6.5.** Prove that an Euler step makes `x` negative exactly when `y_n > 1 + 1/h`. Does any fixed `h` avoid this forever?

<details><summary>Answer</summary>

`x_{n+1} = x_n(1 + h − hy_n) < 0` if and only if `y_n > 1 + 1/h`. For `h = 0.1`, `y_n = 11 + 10⁻⁹` already gives `x_{n+1} = −10⁻¹⁰`. No fixed `h` is safe. Euler raises `V` on every cycle, so `y_max` eventually passes any threshold.

</details>

**Exercise 6.6.** Show that `(x, y) → (q, p)` has Jacobian determinant of magnitude `1/(xy)`, and deduce that the `(x, y)` flow preserves `dx dy/(xy)`.

<details><summary>Answer</summary>

`∂(q, p)/∂(x, y) = [[0, 1/y], [1/x, 0]]` has determinant `−1/(xy)`, so `dq dp = dx dy/(xy)`. The `(q, p)` flow preserves `dq dp` by Liouville's theorem, so the `(x, y)` flow preserves `dx dy/(xy)`, consistent with Example 6.4.

</details>

### 6.2.2 Period of the Cycles

For the pendulum the period was an elliptic integral. For LV there is no closed form, but the area of the orbit gives the expansion in the energy.

#### Small Oscillations: Period 2π

Expanding `e^u − u = 1 + u²/2 + u³/6 + u⁴/24 + …` gives

    H = 2 + (q² + p²)/2 + (q³ + p³)/6 + (q⁴ + p⁴)/24 + ….

Close to the fixed point the quadratic part dominates: it is a unit harmonic oscillator, with period `2π`. To measure periods numerically, `measure_period` times *upward zero crossings* of one coordinate. When the sign changes between two steps, it locates the crossing by linear interpolation:

```c
        if (prev < 0 && cur >= 0) {
            double tc = t - h * cur / (cur - prev);
            if (crossings == 0) t_first = tc;
            t_last = tc;
            crossings++;
        }
```

The period is `(t_last − t_first)/ncyc`.

**Example 6.7** (Small cycles have period 2π). The orbit through `(1.001, 1)` has `E = H − 2 ≈ (0.001)²/2`. RK4 with `h = 10⁻³` over five cycles gives:

```text
--- Example 6.7: Small cycles have period 2 pi
x0 = 1.001: E = H - 2 = 4.9967e-07, measured T = 6.28318583
2 pi = 6.28318531, T - 2 pi = 5.23e-07, 2 pi E / 6 = 5.23e-07
```

The period equals `2π` to seven digits. The excess `5.23 × 10⁻⁷` is not an error. It is the first amplitude correction `2πE/6`, derived next.

#### Amplitude Dependence of the Period

For one degree of freedom, the period of the orbit at energy `E` is the derivative of the area it encloses:

    T(E) = dA/dE.

The ring between `H = E` and `H = E + dE` has width `dE/|∇H|`, so `dA = dE ∮ dℓ/|∇H|`. The phase-space speed `|(∂H/∂p, −∂H/∂q)|` equals `|∇H|`, so `dℓ/|∇H| = dt` and `dA = T dE`.

To compute `A(E)`, define `w` by `e^u − u − 1 = w²/2`, with `w` taking the sign of `u`. The orbit `H − 2 = E` becomes the circle `w_q² + w_p² = 2E` of radius `R = √(2E)`. Inverting the series with `u = w + bw² + cw³ + …` and matching powers gives `b = −1/6` and `c = 1/36`, so `du/dw = 1 − w/3 + w²/12 + …`. The area `A = ∬ u′(w_q) u′(w_p) dw_q dw_p` over the disk loses every odd term by symmetry. With `∬ w_q² = πR⁴/4`,

    A = πR² + 2 · (1/12) · πR⁴/4 + O(R⁶) = 2πE + (π/3)E² + O(E³),

    T(E) = 2π (1 + E/6 + E²/144 + O(E³)).

The `E²/144` term comes from carrying the inversion one order further (Exercise 6.8). Since `E ≈ a²/2`, the correction is **quadratic in the amplitude `a`**. The cubic terms of `H` shift the frequency only at second order (Exercise 6.7). Large swings are slow because the populations linger near zero.

**Example 6.8** (The period grows with the energy). The program measures `T` for orbits through `(x₀, 1)`. As an independent check, it also computes the areas of two neighbouring orbits with the shoelace formula `A = ½∮(q dp − p dq)` and differences them:

```text
--- Example 6.8: The period grows with the energy
   x0      E = H - 2    T (RK4)     2 pi (1 + E/6)   (T/2pi - 1)/E
  1.10   0.004690   6.288097   6.288096         0.1667
  1.25   0.026856   6.311341   6.311309         0.1669
  1.50   0.094535   6.382568   6.382182         0.1673
  2.00   0.306853   6.608483   6.604521         0.1687
  3.00   0.901388   7.258792   7.227116         0.1723
x0 = 2: dA/dE from enclosed areas = 6.608486
```

The last column tends to `1/6`, and its slow rise is the `E/144` term. The course's orbit through `(2, 1)` has `T = 6.608483`, about 5% above `2π`. Crossing times and area differences agree to `3 × 10⁻⁶`.

#### Exercises

**Exercise 6.7.** Explain why the period correction is quadratic, not linear, in the cycle amplitude.

<details><summary>Answer</summary>

On the unperturbed orbit `q = a cos t`, `p = −a sin t`, the cubic terms of `H` average to zero, so they shift the frequency only at second order in perturbation theory, `O(a²)`. The quartic terms contribute `O(a²)` at first order. The total shift is `O(a²) = O(E)`.

</details>

**Exercise 6.8.** Carry the inversion `u(w)` to order `w⁵` and show that the next period term is `2πE²/144`.

<details><summary>Answer</summary>

`u = w − w²/6 + w³/36 − w⁴/270 + w⁵/4320 + …`, so `u′ = 1 + a₁w + a₂w² + a₃w³ + a₄w⁴` with `a₂ = 1/12` and `a₄ = 1/864`. Using `∬ w_q⁴ = πR⁶/8` and `∬ w_q²w_p² = πR⁶/24`, the `R⁶` term of `A` is `π(a₄/4 + a₂²/24)R⁶`. Then `T = 2π[1 + 2a₂E + 3(a₄ + a₂²/6)E²] = 2π(1 + E/6 + E²/144)`. Numerically, `(T/2π − 1 − E/6)/E² = 0.0069` at `E = 0.00121` and at `E = 0.00469`, against `1/144 = 0.00694`.

</details>

### 6.2.3 Long-Time Invariant Error: Leapfrog versus RK4

Over a short run RK4 beats any second-order method. Over a long run the order reverses.

#### Equal Force Budget

A fair comparison fixes the number of vector-field evaluations. RK4 makes four per step. Leapfrog makes one `T′` and, after merging the last kick of each step with the first kick of the next, one `U′`. So leapfrog at `h = 0.05` and RK4 at `h = 0.2` both make 20 evaluations per unit time.

**Example 6.9** (Invariant error over a long run, equal work). Both methods integrate the orbit through `(2, 1)` to `t = 2000`, about 300 cycles. The program records the largest `|H − H₀|` in the first and in the last tenth of the run:

```text
--- Example 6.9: Invariant error over a long run, equal work
max |H - H0|, t = 0-200 vs 1800-2000, from (x, y) = (2, 1):
  leapfrog h = 0.05: 3.17e-04 -> 3.17e-04   (late/early 1.00)
  RK4      h = 0.2:  6.46e-04 -> 6.20e-03   (late/early 9.60)
```

At first the two are comparable. By the end, RK4's error is almost ten times larger, while leapfrog's has not changed. The course's check, an RK4 drift of `3 × 10⁻¹⁵` at `dt = 10⁻³` over `t = 40` (Example 6.20), is true but short-horizon.

#### Shadow Hamiltonians and Coherent Error Accumulation

By backward error analysis ([Chapter 3](03-ode-integrators.md); Hairer, Lubich and Wanner (2006)), leapfrog is the exact time-`h` flow of a *shadow Hamiltonian* `H̃ = H + h²H₂ + O(h⁴)`. For the symmetric composition `e^{(h/2)U} e^{hT} e^{(h/2)U}`, the Baker–Campbell–Hausdorff formula gives `H₂ = −{U,{U,T}}/24 + {T,{T,U}}/12`. For separable `H` the Poisson brackets are `{U,{U,T}} = U′²T″` and `{T,{T,U}} = T′²U″`, so

    H̃ = H − (h²/24) U′(q)² T″(p) + (h²/12) T′(p)² U″(q) + O(h⁴).

For the oscillator this is `H − h²q²/24 + h²p²/12`. For LV, `U′ = e^q − 1`, `U″ = e^q`, `T′ = e^p − 1` and `T″ = e^p`. The leapfrog orbit lies on a level set of `H̃`, so `H − H₀` is a bounded `O(h²)` oscillation and cannot grow. RK4 conserves no modified invariant. Its `O(h⁵)` defect per step has a definite sign along a given orbit family, so the defects add coherently: after `t/h` steps the drift is `O(t h⁴)`, linear in time.

**Example 6.10** (Leapfrog's shadow Hamiltonian). The program tracks `H` and the truncated `H̃` along leapfrog orbits at two step sizes, and samples RK4's drift at three times:

```text
--- Example 6.10: Leapfrog's shadow Hamiltonian
leapfrog, t = 0-2000     max |H - H0|   max |H~ - H~0|
  h = 0.1                1.274e-03      4.358e-06
  h = 0.05               3.172e-04      2.711e-07
  ratio                  4.02          16.08
RK4 h = 0.2: H - H0 = -1.579e-03, -3.139e-03, -6.202e-03 at t = 500, 1000, 2000
```

Halving `h` divides the `H` error by 4 and the `H̃` error by 16, the size of the `O(h⁴)` term we left out. At `h = 0.05`, `H̃` is conserved over a thousand times better than `H`. RK4's drift is negative and doubles each time `t` doubles.

#### Exercises

**Exercise 6.9.** Explain why RK4's invariant error must grow, even though the drift per step is `O(h⁵)`.

<details><summary>Answer</summary>

The local defects have the same sign along a cycle (RK4 is consistently dissipative on this orbit family), so they add coherently: error ≈ steps × defect `∝ t h⁴`. A non-symplectic method has no shadow Hamiltonian to bound the sum. Example 6.10 shows the drift doubling from `t = 1000` to `t = 2000`.

</details>

**Exercise 6.10.** Show that the oscillator's truncated `H̃` has elliptical level sets with axis ratio `√((1 + h²/6)/(1 − h²/12)) ≈ 1 + h²/8`. Along which axis is the ellipse longer?

<details><summary>Answer</summary>

`H̃ = (1 + h²/6)p²/2 + (1 − h²/12)q²/2`. The semi-axes scale as `1/√(1 − h²/12)` along `q` and `1/√(1 + h²/6)` along `p`. Their ratio is `≈ 1 + h²/8`, with the ellipse longer along `q`.

</details>

## 6.3 The Van der Pol Oscillator and Limit Cycles

Van der Pol (1926) studied a triode circuit that settles to a fixed amplitude whatever its initial state. His equation `ẍ − μ(1 − x²)ẋ + x = 0` is an oscillator with damping coefficient `−μ(1 − x²)`. The damping is negative, pumping energy in, for `|x| < 1`, and positive, draining energy out, for `|x| > 1`.

### 6.3.1 Limit Cycles and Nonlinear Damping

A *limit cycle* is an *isolated* closed orbit. Neighbouring orbits are not closed, and they spiral towards it (stable) or away from it (unstable).

#### Self-Sustained Oscillation

No linear system has a limit cycle. If `y(t)` is a periodic solution of `ẏ = Ay`, so is `c y(t)` for every `c`, so periodic orbits come in continuous families. No Hamiltonian system has an attracting one (6.1.2). The Van der Pol divergence `μ(1 − x²)` changes sign: the flow expands area near the origin and contracts it far away.

Liénard's theorem (Liénard (1928); Strogatz (2015)) settles existence and uniqueness. Write the equation as `ẍ + f(x)ẋ + g(x) = 0`, with `g` odd and `g(x) > 0` for `x > 0`, and `f` even. Suppose `F(x) = ∫₀ˣ f` has a single positive zero `a`, is negative on `(0, a)`, and is positive and increasing to `∞` beyond `a`. Then there is exactly one limit cycle, and it is stable. For Van der Pol, `g = x`, `f = μ(x² − 1)`, `F = μ(x³/3 − x)` and `a = √3`, so the theorem applies for every `μ > 0`. For `μ < 0`, time reversal maps the system to `+μ`, and the cycle becomes a repeller.

**Example 6.11** (One cycle attracts everything). The course starts Van der Pol at `μ = 2` from `x₀ = 0.01` and from `x₀ = 6`. The program adds two more starts and a run at half the step:

```text
--- Example 6.11: One cycle attracts everything
mu = 2, RK4 h = 1e-3, max |x| over t = 80-100:
  x0 = 0.01 -> amplitude 2.019891
  x0 = 0.50 -> amplitude 2.019891
  x0 = 3.00 -> amplitude 2.019891
  x0 = 6.00 -> amplitude 2.019891
  (h = 5e-4 check: 2.019891)
```

Every start ends on the same cycle to six decimals. Its amplitude, 2.0199, lies between the two regimes below: amplitude 2 in the weak limit, and a relaxation shape for large `μ`.

#### Energy Balance over a Cycle

With `E = (x² + ẋ²)/2`, multiplying the equation by `ẋ` gives

    dE/dt = μ (1 − x²) ẋ²,

so a periodic orbit must satisfy `∮ (1 − x²) ẋ² dt = 0`. For small `μ` the cycle is nearly `x = r cos t`, and `⟨sin²⟩ = 1/2`, `⟨cos² sin²⟩ = 1/8` give `∮ = 2πr²(1/2 − r²/8)`, which vanishes only at `r = 2`. For `x = 2cos t` the energy pumped in while `|x| < 1` is `3√3 μ` (Exercise 6.12), and the same amount drains out while `|x| > 1`.

**Example 6.12** (Energy pumped in and drained out over one cycle). The program places a point exactly on the cycle and integrates `μ(1 − x²)ẋ²` over one period, summing the positive and negative parts separately:

```text
--- Example 6.12: Energy pumped in and drained out over one cycle
mu = 0.1: T = 6.287111  pumped +0.520093  drained -0.520093  net +1.1e-09
  small-mu prediction: +-3 sqrt(3) mu = +-0.519615
mu = 2.0: T = 7.629874  pumped +13.711201  drained -13.711201  net +8.9e-08
```

The net is zero to quadrature accuracy. At `μ = 0.1` the circular-orbit prediction is good to 0.1%. At `μ = 2` the orbit is far from circular, and it moves fast through the pumping region.

#### Exercises

**Exercise 6.11.** Derive `dE/dt = μ(1 − x²)ẋ²` and argue that very large orbits must shrink.

<details><summary>Answer</summary>

`Ė = xẋ + ẋ(μ(1 − x²)ẋ − x) = μ(1 − x²)ẋ²`. A large orbit spends most of each cycle at `|x| > 1`, where `Ė ≤ 0`, and its brief passages through `|x| < 1` pump in only a bounded amount, so `E` falls from cycle to cycle.

</details>

**Exercise 6.12.** For `x = 2cos t`, compute the energy pumped in, `μ ∫_{|x|<1} (1 − x²)ẋ² dt`, over one period.

<details><summary>Answer</summary>

The integrand is `μ(4 sin²t − 4 sin²2t)`. The condition `|x| < 1` holds on `(π/3, 2π/3)` and on `(4π/3, 5π/3)`. On the first interval, `∫ 4 sin²t = 2π/3 + √3` and `∫ 4 sin²2t = 2π/3 − √3/2`, a difference of `3√3/2`. The two intervals give `3√3 μ ≈ 5.196152 μ`.

</details>

### 6.3.2 Weakly Nonlinear Regime: Averaging

For `μ ≪ 1` the motion is nearly harmonic, and the amplitude and phase drift slowly. Averaging over the fast oscillation gives equations for that slow drift.

#### Krylov–Bogoliubov Averaging

Write `x = r cos θ` and `ẋ = −r sin θ` with `θ = t + φ`, where `r(t)` and `φ(t)` are unknown (*variation of parameters*). Consistency of the two definitions requires `ṙ cos θ − rφ̇ sin θ = 0`. Substituting into `ẍ + x = h`, with `h = μ(1 − x²)ẋ`, gives `−ṙ sin θ − rφ̇ cos θ = h`. Solving,

    ṙ = −h sin θ = μ r sin²θ (1 − r² cos²θ),
    r φ̇ = −h cos θ = μ r sin θ cos θ (1 − r² cos²θ).

Both rates are `O(μ)`, so over one turn of `θ` the variables `r` and `φ` barely change. The *method of averaging* of Krylov and Bogoliubov (Bogoliubov and Mitropolsky (1961)) replaces the rates by their averages over `θ`:

    ṙ = (μ r/2)(1 − r²/4),    φ̇ = O(μ²).

The fixed point `r = 0` is unstable, and `r = 2` is stable and independent of `μ`. Gain saturation in a laser and amplitude stabilization in an electronic oscillator follow the same averaged equation. With `u = 1/r²` it becomes linear, `u̇ = −μ(u − 1/4)`, so

    r(t) = 2 / √(1 + (4/r₀² − 1) e^{−μt}).

**Example 6.13** (The averaged amplitude equation). From `x = 0.5` at `μ = 0.1`, the program compares `r = √(x² + ẋ²)` with the averaged solution:

```text
--- Example 6.13: The averaged amplitude equation
mu = 0.1, x0 = 0.5:   t     r = sqrt(x^2 + x'^2)   averaged r(t)
                        10   0.7668                0.7834
                        20   1.1246                1.1490
                        30   1.5349                1.5132
                        40   1.8178                1.7714
                        50   1.9091                1.9060
                        60   1.9547                1.9638
max difference 0.0463 (averaging error is O(mu))
```

The averaged curve tracks the growth from 0.5 to 2. The deviations stay below `μ/2`. They are the `O(μ)` wobble within each cycle that averaging discards.

#### Frequency Correction at Second Order

Since `φ̇ = 0` at first order, the frequency correction is second order. Second-order averaging, or the Lindstedt–Poincaré method (Nayfeh and Mook (1979)), gives `ω = 1 − μ²/16 + O(μ⁴)`:

    T = 2π (1 + μ²/16 + O(μ⁴)).

Only even powers appear because of a symmetry. If `x(t)` solves the equation for `μ`, then `x(−t)` solves it for `−μ`, which traces the same closed curve backwards with the same period. So `T(μ) = T(−μ)`, and likewise for the amplitude.

**Example 6.14** (Weakly nonlinear period and amplitude). The program measures the period and amplitude after a long transient, for three small values of `μ`:

```text
--- Example 6.14: Weakly nonlinear period and amplitude
mu = 0.1: period 6.287111 (2 pi (1 + mu^2/16) = 6.287112), amplitude 2.000104
   mu     (T/2pi - 1)/mu^2   (amp - 2)/mu^2
  0.05   0.06250            0.0104
  0.10   0.06248            0.0104
  0.20   0.06243            0.0103
```

The period matches `2π(1 + μ²/16)` to `10⁻⁶`, and the scaled column is flat at `1/16 = 0.0625`. The amplitude exceeds 2 by an `O(μ²)` amount whose coefficient is close to `1/96 ≈ 0.0104`.

#### Exercises

**Exercise 6.13.** Derive `ṙ = (μr/2)(1 − r²/4)`.

<details><summary>Answer</summary>

From variation of parameters, `ṙ = −h sin θ = μr sin²θ(1 − r²cos²θ)`. Averaging with `⟨sin²⟩ = 1/2` and `⟨cos² sin²⟩ = 1/8` gives `μr(1/2 − r²/8)`.

</details>

**Exercise 6.14.** Using the averaged solution, find the time for the amplitude to grow from `r₀ = 0.01` to `r = 1.9` at `μ = 0.1`.

<details><summary>Answer</summary>

`e^{−μt} = (1/1.9² − 1/4)/(10⁴ − 1/4) ≈ 2.70 × 10⁻⁶`, so `t ≈ 128`. Most of this time is spent at small amplitude, growing at the linear rate `μ/2`.

</details>

**Exercise 6.15.** Average Rayleigh's equation `ẍ + x = μ(ẋ − ẋ³/3)`. What is the amplitude of its cycle?

<details><summary>Answer</summary>

`ṙ = −h sin θ = μ(r sin²θ − r³ sin⁴θ/3)`. With `⟨sin⁴⟩ = 3/8` this averages to `(μr/2)(1 − r²/4)`, so `r = 2`. In fact, differentiating Rayleigh's equation shows that `v = ẋ` obeys exactly `v̈ + v = μ(1 − v²)v̇`. A simulation at `μ = 0.1` gives a velocity amplitude of 2.0001.

</details>

### 6.3.3 Relaxation Oscillations

For `μ ≫ 1`, long stretches of slow creep alternate with abrupt jumps: a *relaxation oscillation*.

#### Liénard Variables and the Slow Manifold

Since `ẍ − μ(1 − x²)ẋ = d/dt[ẋ + μF(x)]` with `F(x) = x³/3 − x`, the *Liénard variable* `y = ẋ/μ + F(x)` gives

    ẋ = μ (y − F(x)),    ẏ = −x/μ.

Here `x` is fast and `y` is slow. Off the curve `y = F(x)`, the variable `x` moves at speed `O(μ)`. On the curve it moves only as fast as `y` allows. This curve is the *slow manifold*. Its outer branches `|x| > 1` attract, since `∂ẋ/∂x = −μ(x² − 1) < 0` there. The orbit creeps down the right branch from `x = 2` to the *fold* `(1, −2/3)`, where `F′ = 0`. There it jumps at fixed `y` to where `F(x) = −2/3`. Since `x³/3 − x + 2/3 = (x − 1)²(x + 2)/3`, it lands at `x = −2`, and the second half cycle mirrors the first. On the branch `ẏ = F′(x)ẋ = −x/μ`, so the time from `x = 2` to `x = 1` is

    μ ∫₁² (x − 1/x) dx = μ (3/2 − ln 2).

The jumps take only `O(1/μ)`, so `T ≈ (3 − 2 ln 2) μ ≈ 1.613706 μ`.

**Example 6.15** (Time spent on the slow manifold). The program checks the integral with Simpson's rule and measures, at `μ = 40`, the fraction of one period with `|y − F(x)| = |ẋ|/μ < 0.1`:

```text
--- Example 6.15: Time spent on the slow manifold
int_1^2 (x - 1/x) dx: Simpson 0.8068528194, exact 3/2 - ln 2 = 0.8068528194
leading period (3 - 2 ln 2) mu = 1.613706 mu
mu = 40: fraction of the period with |y - F(x)| < 0.1: 0.9963
```

The orbit spends more than 99.6% of the period on the manifold, so the jumps are effectively instantaneous.

#### The Fold and the Airy Boundary Layer

The orbit does not leave the branch exactly at the fold. It overshoots first. Near the fold, `ξ = x − 1` and `η = y + 2/3` obey `ξ̇ = μ(η − ξ²)` and `η̇ ≈ −1/μ`, using `F ≈ −2/3 + ξ²`. Balancing all terms requires `ξ ∼ μ^{−2/3}`, `η ∼ μ^{−4/3}` and `t ∼ μ^{−1/3}`. In the scaled variables `ξ = μ^{−2/3}X`, `η = −μ^{−4/3}s`, `t = μ^{−1/3}s`, the equation becomes the *Riccati equation* `X′ = −s − X²`. The substitution `X = φ′/φ` turns it into Airy's equation `φ″ + sφ = 0`. The solution that matches the slow branch (`X ≈ √(−s)` as `s → −∞`) is `φ = Ai(−s)`. It blows up (`X → −∞`, the jump) at the first zero `s = a₁ = 2.33810741`. This has two effects per half cycle. First, the jump is delayed by `a₁μ^{−1/3}`. Second, it starts lower by `δy = a₁μ^{−4/3}`, so it lands beyond `x = −2` by `δy/F′(−2) = δy/3`. At `|x| = 2` the slow branch takes `dt/d|x| = μ(x² − 1)/|x| = 3μ/2`, so the landing shift adds `a₁μ^{−1/3}/2`. Hence

    T ≈ (3 − 2 ln 2) μ + 3 a₁ μ^{−1/3}.

The next terms are of order `ln μ/μ` and `1/μ`. The full series is Dorodnicyn's; see Grasman (1987).

**Example 6.16** (Relaxation period and the Airy correction). The program finds `a₁` by bisection on the Maclaurin series of `Ai`, then measures `T`:

```text
--- Example 6.16: Relaxation period and the Airy correction
first zero of Ai(-x) by series + bisection: a1 = 2.33810741
Van der Pol relaxation regime (T vs (3 - 2 ln 2) mu + 3 a1 mu^(-1/3)):
  mu =   10: T = 19.0784   leading 16.1371   two-term 19.3928   (rel. err 1.65e-02)
  mu =   20: T = 34.6823   leading 32.2741   two-term 34.8582   (rel. err 5.07e-03)
  mu =   40: T = 66.5014   leading 64.5482   two-term 66.5992   (rel. err 1.47e-03)
remainder T - two-term: -0.3144, -0.1759, -0.0979 (ratios 0.56, 0.56)
```

The value of `a₁` matches the tabulated 2.33810741 (Abramowitz and Stegun (1964)). At `μ = 10` the leading term alone is 15% low. The Airy term reduces the error to 1.7% there and to 0.15% at `μ = 40`. The remainder roughly halves each time `μ` doubles, as next terms of order `ln μ/μ` and `1/μ` should.

#### Exercises

**Exercise 6.16.** Derive the slow-branch time `μ(3/2 − ln 2)`.

<details><summary>Answer</summary>

On the manifold, `ẏ = (x² − 1)ẋ = −x/μ`, so `dt = −μ(x² − 1)/x dx`. Then `t = μ∫₁²(x − 1/x)dx = μ[x²/2 − ln x]₁² = μ(3/2 − ln 2) ≈ 0.806853 μ`.

</details>

**Exercise 6.17.** Predict `T` at `μ = 100` and check it by simulation. Why does RK4 need `h` well below `2.8/(3μ)`?

<details><summary>Answer</summary>

`T ≈ 161.37 + 3 × 2.33810741 × 100^{−1/3} = 162.88`. RK4 with `h = 5 × 10⁻⁴` gives 162.84, within 0.03%. On the branch near `|x| = 2`, the fast eigenvalue is `−μF′ = −3μ`, and RK4's real stability limit is `h|λ| ≈ 2.8`. The jumps last only `O(1/μ)` and must be resolved too.

</details>

## 6.4 Stability of Periodic Orbits and the Numerical Toolkit

Fixed points have eigenvalues. Periodic orbits have *Floquet multipliers*. Computing them exposes the difference between an attracting cycle and the neutral orbits of a center. The sub chapter ends with the chapter's two measurement tools.

### 6.4.1 Floquet Multipliers of a Limit Cycle

Linearizing about a periodic orbit gives a matrix eigenproblem of the kind studied in [Chapter 2](02-linear-algebra.md).

#### The Monodromy Matrix

Let `y*(t)` have period `T`. Perturbations obey the variational equation `δ̇ = J(y*(t))δ`. Its fundamental matrix `Φ(t)` satisfies `Φ̇ = JΦ` with `Φ(0) = I`, and after one period `δ(T) = Mδ(0)`, where `M = Φ(T)` is the *monodromy matrix*. Its eigenvalues are the *Floquet multipliers* (Guckenheimer and Holmes (1983)). Two facts always hold. First, the velocity `f(y*(0))` has multiplier 1, because a shift along the orbit is a shift in time (Exercise 6.18). Second, `det M = exp(∮ ∇·f dt)` by the Abel–Liouville formula. In the plane this fixes the second multiplier:

    λ₂ = exp( μ ∮ (1 − x²) dt )   (Van der Pol).

The *Floquet exponent* `ln λ₂/T` is the periodic-orbit version of the Lyapunov exponents of [Chapter 8](08-lorenz.md). Averaging predicts it: linearizing `ṙ = (μr/2)(1 − r²/4)` at `r = 2` gives `−μ`, so `λ₂ ≈ e^{−2πμ}`.

**Example 6.17** (Floquet multipliers of the Van der Pol cycle). The program integrates the orbit, two tangent vectors, and `∫ ∇·f dt` over one period, starting on the cycle:

```text
--- Example 6.17: Floquet multipliers of the Van der Pol cycle
mu = 0.1: T = 6.287111, multipliers 1.000000 and 0.533069
   det M = 5.330693e-01, exp(int div dt) = 5.330693e-01
   averaging: exp(-2 pi mu) = 0.533488
mu = 1.0: T = 6.663287, multipliers 1.000000 and 0.000860
   det M = 8.596951e-04, exp(int div dt) = 8.596951e-04
```

One multiplier is 1, and the other equals `exp(∮ ∇·f)`. At `μ = 0.1` it matches the averaging estimate to 0.08%. At `μ = 1`, perturbations shrink by a factor of more than a thousand per cycle, which is why every start in Example 6.11 converged so quickly.

#### Centers versus Limit Cycles: the Shear of a Hamiltonian Orbit

For an LV orbit, `det M = 1` and one multiplier is 1, so both are 1. Yet `M ≠ I`. A perturbation `δ` across the orbit changes the energy by `∇H·δ` and the period by `(dT/dE)∇H·δ`. After time `T` the perturbed point therefore lags by that time, a displacement of that amount times `−f`:

    M = I − (dT/dE) f ∇Hᵀ.

Since `∇H·f = 0`, the correction squares to zero, and `M` is a *Jordan block*: a shear. Neighbouring orbits dephase linearly in time. This *twist* is generic in integrable systems, and it is why the orbits of a center are only neutrally stable.

**Example 6.18** (The monodromy matrix of a center is a shear). At `(q, p) = (0, ln 2)` on the orbit through `(2, 1)`, `f = (1, 0)` and `∇H = (0, 1)`. The program computes `M` from the variational equations and `dT/dE` from the periods of two neighbouring orbits:

```text
--- Example 6.18: The monodromy matrix of a center is a shear
x0 = 2 (T = 6.608483): M = [[1.000000, -1.072537], [0.000000, 1.000000]]
   det M = 1.0000000000, trace M = 2.0000000000
   dT/dE = 1.072538; predicted M - I = [[0.000000, -1.072538], [0.000000, 0.000000]]
```

The shear entry is `−dT/dE` to six digits. It is the same `dT/dE > 0` that makes the period rise in Example 6.8.

#### Exercises

**Exercise 6.18.** Prove that `Mf(y*(0)) = f(y*(0))`.

<details><summary>Answer</summary>

`y*(t + s)` is a solution for every `s`. Differentiating with respect to `s` shows that `δ(t) = f(y*(t))` solves the variational equation. By periodicity, `δ(T) = f(y*(0)) = δ(0)`.

</details>

**Exercise 6.19.** Prove `det Φ(t) = exp(∫₀ᵗ tr J dt′)`.

<details><summary>Answer</summary>

Jacobi's formula gives `d/dt det Φ = det Φ · tr(Φ⁻¹Φ̇) = det Φ · tr(Φ⁻¹JΦ) = det Φ · tr J`. Integrate, using `det Φ(0) = 1`.

</details>

**Exercise 6.20.** Show by averaging that the weakly nonlinear Floquet exponent is `−μ`, and compare `e^{−2πμ}` with Example 6.17.

<details><summary>Answer</summary>

`d/dr[(μr/2)(1 − r²/4)] = (μ/2)(1 − 3r²/4) = −μ` at `r = 2`. Over one period `≈ 2π` this gives `e^{−2πμ} = 0.533488` at `μ = 0.1`, against the measured 0.533069. The difference comes from `O(μ²)` corrections.

</details>

### 6.4.2 Measuring Periods and Monitoring Invariants

A measured period or invariant error carries errors of its own, separate from the dynamics. A good test varies one error source at a time.

#### Event Detection by Zero Crossings

Linear interpolation misplaces a crossing by `O(h² s″/s′)` unless the crossing is at an inflection point. This error depends on where the step grid falls, so averaging over `n` cycles divides it by `n`. The integrator's error is systematic. RK4 on `ẍ = −x` multiplies the state by `R(ih) = 1 + ih − h²/2 − ih³/6 + h⁴/24` per step, a rotation by `arg R = h − h⁵/120 + O(h⁷)`. Its period is therefore `2π(1 + h⁴/120)` on every cycle.

**Example 6.19** (Two error sources in a measured period). The program measures the oscillator's period at `h = 0.1` from crossings of `x = 0.5`, where `ẍ ≠ 0`:

```text
--- Example 6.19: Two error sources in a measured period
harmonic oscillator, RK4 h = 0.1, crossings of x = 0.5:
   exact RK4 period 2 pi h / arg R(ih) = 6.283190524 (2 pi (1 + h^4/120) = 6.283190543)
     1 cycles: T = 6.282981362, T - T_RK4 = -2.09e-04, T - 2 pi = -2.04e-04
    10 cycles: T = 6.283183634, T - T_RK4 = -6.89e-06, T - 2 pi = -1.67e-06
   100 cycles: T = 6.283191043, T - T_RK4 = +5.19e-07, T - 2 pi = +5.74e-06
```

Averaging over 100 cycles cuts the interpolation error by a factor of 400. The estimate then converges to RK4's period, not to `2π`. The 10-cycle line is closer to `2π` only because the two errors happen to cancel. Agreement with the expected answer is not proof of accuracy.

#### Monitoring Invariants as a Test

The course's `demo_coupled_nonlinear()` checks the LV invariant with an inline RK4. It then runs Van der Pol from two starts:

```c
    for (int s = 0; s < 2; s++) {
        double px = starts[s], pv = 0.0;
        double mu = 2.0;
        dt = 1e-3;
        for (long i = 0; i < 100000; i++) {   /* t = 100: well past transients */
```

**Example 6.20** (The course's Chapter 6 run). The program calls the course function unchanged and checks its numbers independently: the prey minimum against the level set of Example 6.3, and the amplitude against a run at half the step. It then measures how the invariant drift scales with `h`:

```text
--- Example 6.20: The course's Chapter 6 run
Lotka-Volterra over t = 40: prey cycles between 0.406 and 2.000
conserved quantity V drift: 3.27e-15 (relative)
  [PASS] LV invariant conserved to 1e-8 by RK4
Van der Pol limit cycle: amplitude 2.0199 from x0=0.01, 2.0199 from x0=6.0
  [PASS] both initial conditions converge to the SAME limit cycle
  [PASS] limit-cycle amplitude is ~2 (theory for moderate mu): got 2.01989, expected 2 (tol 0.05)
RK4 invariant drift at t = 40 vs step (relative):
  h = 0.0500: 3.608e-08
  h = 0.0250: 1.833e-09   (ratio 19.7)
  h = 0.0125: 1.014e-10   (ratio 18.1)
```

At `dt = 10⁻³` the drift `3.27 × 10⁻¹⁵` is pure rounding, so it tests nothing about the method's order. At coarser steps the ratio per halving approaches `2⁴ = 16` from above, as a fourth-order method with a sizeable next-order term should. A sound test suite combines an invariant with a known `h`-scaling, independent reference values (a level set, an asymptotic period), and convergence runs that vary one error source at a time.

#### Exercises

**Exercise 6.21.** With cubic Hermite interpolation (using `s` and `ṡ` at both ends of the step), what is the order of the crossing-time error? When is it worth the trouble?

<details><summary>Answer</summary>

`O(h⁴)`, matching RK4, so even a single cycle is as accurate as the integrator. Over 100 cycles linear interpolation is already below RK4's phase error (Example 6.19). Hermite interpolation pays off when only a few cycles are available, as in the relaxation regime.

</details>

**Exercise 6.22.** The course's test "LV invariant conserved to 1e-8" passes by seven orders of magnitude. Design a test that would catch an RK4 bug that makes it third order.

<details><summary>Hint</summary>

Use steps where truncation dominates rounding (`h = 0.05` to `0.0125` at `t = 40`), and assert that the drift ratio per halving lies between about 14 and 24. A third-order method gives ratios near 8.

</details>

## Further reading

- A. J. Lotka, *Elements of Physical Biology*, Williams & Wilkins, 1925.
- V. Volterra, *Variazioni e fluttuazioni del numero d'individui in specie animali conviventi*, Memorie della Reale Accademia dei Lincei, 1926.
- B. van der Pol, *On "relaxation-oscillations"*, Philosophical Magazine, 1926.
- A. Liénard, *Étude des oscillations entretenues*, Revue générale de l'électricité, 1928.
- N. N. Bogoliubov and Y. A. Mitropolsky, *Asymptotic Methods in the Theory of Non-Linear Oscillations*, Gordon and Breach, 1961.
- M. Abramowitz and I. A. Stegun, *Handbook of Mathematical Functions*, National Bureau of Standards, 1964.
- A. H. Nayfeh and D. T. Mook, *Nonlinear Oscillations*, Wiley, 1979.
- J. Guckenheimer and P. Holmes, *Nonlinear Oscillations, Dynamical Systems, and Bifurcations of Vector Fields*, Springer, 1983.
- J. Grasman, *Asymptotic Methods for Relaxation Oscillations and Applications*, Springer, 1987.
- E. Hairer, C. Lubich and G. Wanner, *Geometric Numerical Integration*, 2nd ed., Springer, 2006.
- S. H. Strogatz, *Nonlinear Dynamics and Chaos*, 2nd ed., Westview Press, 2015.
