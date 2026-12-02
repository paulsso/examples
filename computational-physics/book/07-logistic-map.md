# Chapter 7 — The Logistic Map: Feigenbaum and Lyapunov

The previous chapters integrated differential equations, approximating smooth flows by maps that advance the state one step `h`. In [Chapter 3](03-ode-integrators.md#311-the-one-step-map-and-its-local-error) the map `Φ_h` was a means to an end, judged by how faithfully it imitated the flow `φ_h`. This chapter studies a map for its own sake. There is no flow behind it to imitate and no step size to shrink: the map is the whole system, and every question about it is a question about what repeated application of one function does. The logistic map `x_{n+1} = r xₙ(1 − xₙ)` is one line of arithmetic with one parameter. As `r` grows it passes from a stable equilibrium through an infinite cascade of period doublings into chaos, with windows of order embedded in the chaos. May (1976) brought this behaviour to the attention of physicists and biologists. Feigenbaum (1978) discovered that the cascade carries two numbers, `δ = 4.6692…` and `α = −2.5029…`, that do not depend on the details of the map.

The course's `demo_logistic` in `main.c` computes three results, and they organize the chapter. The first is the bifurcation diagram, written to `out/bifurcation.dat`. The second is Feigenbaum's `δ`, computed from the *superstable parameters* `Rₙ`. The third is the Lyapunov exponent `λ`, the mean rate at which nearby orbits separate. It is negative on periodic attractors, positive in chaos, and exactly `ln 2` at `r = 4`, where the map is a disguised bit shift.

By the end of the chapter the reader can do five things: compute superstable parameters of any one-hump map to near machine precision, extract and extrapolate `δ` and `α`, explain why these constants are universal, compute Lyapunov exponents and check them against exact values, and judge when a floating-point orbit can be trusted. Cycle multipliers are the one-dimensional case of the Jacobian eigenvalues of [Chapter 2](02-linear-algebra.md) and the amplification factors of [Chapter 3](03-ode-integrators.md). The Lyapunov exponent becomes the Lorenz system's spectrum in [Chapter 8](08-lorenz.md) and an entropy rate in [Chapter 9](09-information-theory.md). Feigenbaum's renormalization is the one-dimensional prototype of the renormalization-group theory of critical points, whose exponents [Chapter 10](10-ising.md) meets for the Ising model.

The logistic map plays the role in chaos that the fruit fly plays in genetics: it is not realistic, but it is cheap and breeds fast, and what is learned from it holds for far more complicated organisms. Questions that are hard to settle for the Lorenz flow of [Chapter 8](08-lorenz.md) can be settled here to near machine precision.

## 7.1 The Logistic Map as a Dynamical System

A *map* is a rule `x_{n+1} = f(xₙ)`. Applied repeatedly to an initial value, it produces the *orbit* `x₀, x₁, x₂, …`. This sub chapter covers fixed points and their stability, the first period doubling, and the bifurcation diagram.

A one-dimensional map can do things a one-dimensional flow cannot. The trajectory of `ẋ = F(x)` moves monotonically along the line, because it cannot pass through a zero of `F`; it can only creep toward an equilibrium or run off to infinity. Even in the plane, the Poincaré–Bendixson theorem of [§6.1.1](06-coupled-systems.md#611-fixed-points-and-linearization) rules out chaos. A map has no such restriction, because it jumps: one step can carry a point across a fixed point, or send two distant points to the same place. That is why a single number updated by a quadratic rule already contains oscillation, period doubling and chaos.

### 7.1.1 Maps, Fixed Points and Stability

Fixed points and multipliers are the discrete-time version of the linear stability analysis of equilibria in ODEs.

#### The Logistic Map

Let `xₙ` be a population in generation `n`, as a fraction of the largest population the environment supports. With ample resources each individual leaves `r` offspring. Crowding reduces the yield in proportion to the occupied fraction:

    x_{n+1} = f_r(xₙ),   f_r(x) = r x (1 − x).

The parabola `f_r` has a single maximum at the *critical point* `x_c = ½`, where `f_r(½) = r/4` and `f_r′(½) = 0`. For `0 ≤ r ≤ 4` it maps `[0, 1]` into itself. For `r > 4` points near `½` leave the interval and run off to `−∞`. The map is not invertible, because `x` and `1 − x` have the same image. This folding, combined with stretching, is what produces chaos.

A baker kneading dough gives the picture. For `r` near 4, the left half `[0, ½]` is stretched to nearly twice its length and laid over almost all of `[0, 1]`. The right half is stretched the same way, turned over, and laid on top. Stretching pulls neighbouring points apart; folding keeps the dough in the bowl so that the stretching can go on forever. Either alone is harmless: stretching without folding, `x ↦ 2x` on the line, sends everything to infinity, and folding without stretching, as at small `r`, squeezes everything onto a fixed point. Together they mix.

**Example 7.1** (three kinds of orbit). Iterate from `x₀ = 0.2` at `r = 2.8`, `3.2` and `3.9`.

```text
--- Example 7.1: three kinds of orbit
   n     r = 2.8     r = 3.2     r = 3.9
    0    0.200000    0.200000    0.200000
    1    0.448000    0.512000    0.624000
    2    0.692429    0.799539    0.915034
    3    0.596319    0.512884    0.303214
    4    0.674023    0.799469    0.823973
    5    0.615205    0.513019    0.565661
  100    0.642857    0.799455    0.925874
  101    0.642857    0.513045    0.267664
fixed point 1 - 1/r at r = 2.8: 0.642857
```

At `r = 2.8` the orbit settles on `1 − 1/r = 0.642857`. At `r = 3.2` it settles onto a *2-cycle*, alternating between `0.799455` and `0.513045`. At `r = 3.9` it never settles. The program checks the first two limits to `10⁻⁸` and confirms that the third orbit has no period up to 64.

A drawing called a *cobweb diagram* makes these orbits visible. Plot the parabola `y = f_r(x)` and the diagonal `y = x` on the same axes. From `x₀`, go vertically to the parabola to read off `x₁`, then horizontally to the diagonal, which turns the output into the next input, and repeat. Fixed points are where the parabola crosses the diagonal. At `r = 2.8` the cobweb spirals inward around that crossing, because the parabola's slope there is negative and shallower than `−1`. At `r = 3.2` the slope is steeper than `−1`, the spiral opens up, and it settles onto a square that the orbit traces once every two steps. At `r = 3.9` the web never closes; it fills a band of the picture.

#### Linear Stability and Superstability

A *fixed point* satisfies `x* = f(x*)`. For the logistic map, `r x(1 − x) = x` holds either for `x = 0` or, dividing by `x`, for `r(1 − x) = 1`. So the fixed points are `0` and `x* = 1 − 1/r`, and the second lies in `[0, 1]` only for `r ≥ 1`: below that the population dies out. Write `xₙ = x* + eₙ` and expand:

    e_{n+1} = f′(x*) eₙ + ½ f″(x*) eₙ² + … .

The zeroth-order terms cancel because `f(x*) = x*`. For small errors the quadratic term is negligible against the linear one, so `eₙ ≈ μⁿ e₀`, where `μ = f′(x*)` is the *multiplier*. The fixed point is stable if `|μ| < 1`. If `μ < 0`, the orbit approaches from alternating sides. Since `f′(x) = r(1 − 2x)`, we have `f′(0) = r` and `f′(x*) = r(1 − 2 + 2/r) = 2 − r`, so `x*` is stable for `1 < r < 3`.

The sign of `μ` has an everyday picture. A thermostat with `0 < μ < 1` corrects a temperature error partially, from the same side each time. One with `−1 < μ < 0` overcorrects: too cold becomes slightly too hot, then slightly too cold, each swing smaller than the last. With `μ < −1` the swings grow. That is what happens to `x*` at `r = 3`.

Because `f` is quadratic the expansion is exact:

    e_{n+1} = (2 − r) eₙ − r eₙ².

At `r = 2` the multiplier vanishes and `e_{n+1} = −2eₙ²`, so convergence is quadratic, like Newton's method. A fixed point or cycle with multiplier zero is *superstable*. This happens exactly when the critical point `½` lies on it, because `f′(½) = 0`.

The likeness to Newton's method is more than a likeness. Newton's iteration for a root of `g` is the map `N(x) = x − g(x)/g′(x)`, and differentiating gives `N′(x) = g(x)g″(x)/g′(x)²`, which vanishes at a simple root. Newton's method *is* a map with a superstable fixed point, and that is the whole reason it converges quadratically. The arithmetic–geometric mean of [§5.3.1](05-pendulum.md#531-the-arithmeticgeometric-mean) squares its gap at every step for the same reason. Whenever an iteration doubles its correct digits per step, look for a zero derivative at the fixed point.

The multiplier plays the role of an integrator's amplification factor in [§3.2.1](03-ode-integrators.md#321-the-amplification-factor), and the comparison is exact for explicit Euler. On the test equation `y′ = λy`, Euler is the linear map `y_{n+1} = (1 + hλ)yₙ`, a map with multiplier `μ = 1 + hλ`. Its stability condition `|1 + hλ| ≤ 1` is the condition `|μ| ≤ 1`. For a decaying mode with `1 < h|λ| < 2` the multiplier is negative, and Euler approaches zero from alternating sides, like the logistic orbit at `r = 2.8`. Past `h|λ| = 2` the multiplier drops below `−1` and the oscillation grows: the same flip that destroys `x*` at `r = 3`. The difference is the nonlinear term. On a linear equation Euler's oscillation grows forever; in the logistic map the term `−r eₙ²` caps it, and a stable cycle results instead of a blow-up. In higher dimensions the multiplier becomes the Jacobian matrix, whose eigenvalues decide stability ([Chapter 2](02-linear-algebra.md)), as the eigenvalues of `J` classified the fixed points of planar flows in [§6.1.1](06-coupled-systems.md#611-fixed-points-and-linearization).

**Example 7.2** (linear and quadratic convergence to the fixed point). At `r = 2.8` the error ratio should tend to `2 − r = −0.8`. At `r = 2` the errors should obey `e_{n+1} = −2eₙ²`.

```text
--- Example 7.2: linear and quadratic convergence to the fixed point
r = 2.8, multiplier f'(x*) = 2 - r = -0.8
  n =  5  e_n = -2.765e-02  e_n/e_(n-1) = -0.887265
  n = 10  e_n = +8.279e-03  e_n/e_(n-1) = -0.769889
  n = 20  e_n = +8.998e-04  e_n/e_(n-1) = -0.796838
  n = 40  e_n = +1.039e-05  e_n/e_(n-1) = -0.799964
r = 2.0, superstable: e_(n+1) = -2 e_n^2
  n = 0  e_n = -3.000e-01
  n = 1  e_n = -1.800e-01
  n = 2  e_n = -6.480e-02
  n = 3  e_n = -8.398e-03
  n = 4  e_n = -1.411e-04
  n = 5  e_n = -3.979e-08
  n = 6  e_n = -3.164e-15
```

At `r = 2.8` the ratio is `−0.887` at `n = 5`, while the quadratic term still matters, and `−0.799964` at `n = 40`. Forty steps reduce the error only to `10⁻⁵`. At `r = 2` the number of correct digits doubles each step, and machine precision is reached in seven steps. Linear convergence adds a fixed number of digits per step; quadratic convergence doubles the number of digits per step.

#### Exercises

**Exercise 7.1.** For `r = 4.1`, find the interval of `x` that leaves `[0, 1]` in one step.

<details><summary>Answer</summary>

`4.1x(1 − x) > 1` for `x = ½ ± ½√(1 − 4/4.1)`, that is on `(0.4219, 0.5781)`.

</details>

**Exercise 7.2.** At `r = 2.9`, estimate how many iterations reduce an error of `10⁻³` to `10⁻⁹`. Then check by iterating.

<details><summary>Answer</summary>

`|μ| = 0.9`, so `n ≈ ln(10⁻⁶)/ln 0.9 = 131.1`. Iterating takes 132 steps: the estimate 131.1 rounded up to a whole number of steps; the quadratic term, which alternately helps and hurts because the error changes sign, makes no difference to the count.

</details>

### 7.1.2 Period Doubling and the Bifurcation Diagram

At `r = 3` the multiplier of `x*` passes through `−1`. Perturbations then grow while alternating in sign, and a cycle of period 2 takes over.

Why a cycle, and why of period 2? Look at every second step. Under `f²` the fixed point `x*` has multiplier `μ² = (2 − r)²`, which rises through `+1` at `r = 3`. An alternating perturbation of `f` is a perturbation of `f²` that grows on one side, without alternating. It cannot grow forever, because the quadratic term bends `f²` back toward the diagonal, so it stops at a new fixed point of `f²` on each side of `x*`. Two new fixed points of `f²` that are not fixed points of `f` are, by definition, a 2-cycle of `f`: the map hops between them. The thermostat that overcorrects ends up in a steady alternation of too hot and too cold, with an amplitude set by its nonlinearity.

#### The Two-Cycle and R₁

A 2-cycle `x₊ ≠ x₋` consists of fixed points of `f²` that are not fixed points of `f`. The equation `f²(x) = x` is of degree four, and we already know two of its roots, `0` and `1 − 1/r`, because every fixed point of `f` is also a fixed point of `f²`. Factoring them out,

    f²(x) − x = −x (r x − r + 1) [ r² x² − r(r + 1) x + (r + 1) ],

and the bracket is the quadratic that holds the cycle:

    r² x² − r(r + 1) x + (r + 1) = 0,   x± = [ (r + 1) ± √((r − 3)(r + 1)) ] / (2r).

The roots are real for `r ≥ 3`. At `r = 3` they coincide with `x* = 2/3`, so the cycle is born at the fixed point with zero size, and its size grows like `√(r − 3)`. The square root is typical of a bifurcation: the two branches leave the old solution with infinite slope, like the two arms of a parabola lying on its side.

By the chain rule `(f²)′(x₊) = f′(f(x₊)) f′(x₊) = f′(x₋) f′(x₊)`, so the *cycle multiplier* is the product of `f′` around the cycle. The same product appears whichever point of the cycle we start from, so the multiplier belongs to the cycle, not to one of its points. Vieta's formulas, `x₊ + x₋ = (r + 1)/r` and `x₊x₋ = (r + 1)/r²`, read off the quadratic, then give

    μ₂ = r²(1 − 2x₊)(1 − 2x₋) = r²[1 − 2(x₊ + x₋) + 4x₊x₋]
       = r² − 2r(r + 1) + 4(r + 1) = 4 + 2r − r².

At its birth, `r = 3`, this gives `μ₂ = 4 + 6 − 9 = 1`, which is the multiplier `(−1)²` of `x*` seen through `f²`. The new cycle inherits the old fixed point's marginal stability and becomes stable as `r` increases past 3.

This is the map version of the Floquet multipliers of [§6.4.1](06-coupled-systems.md#641-floquet-multipliers-of-a-limit-cycle). There the monodromy matrix `M` carried a perturbation once around the limit cycle; here a product of `p` slopes carries it around the cycle. The difference is that a flow's cycle always has a multiplier equal to 1, the shift along the orbit (Exercise 6.18), which says nothing about stability. A map's cycle is a finite set of points with no direction along it, so its one multiplier carries all the stability information.

| | fixed point of `f` | `p`-cycle of `f` | limit cycle of a flow |
|---|---|---|---|
| linearization | `f′(x*)` | `∏ f′(xᵢ)` over the cycle | monodromy matrix `M` |
| stable if | `\|μ\| < 1` | `\|μ_p\| < 1` | nontrivial multipliers inside the unit circle |
| trivial multiplier | none | none | `1`, along the orbit |

**Example 7.3** (the 2-cycle at r = 3.2). Evaluate the closed form and the multiplier.

```text
--- Example 7.3: the 2-cycle at r = 3.2
x+ = 0.799455  x- = 0.513045
f(x+) = 0.513045  f(x-) = 0.799455
multiplier f'(x+) f'(x-) = 0.160000  (4 + 2r - r^2 = 0.160000)
```

These are the points that Example 7.1 found by iteration. The multiplier `0.16` means errors shrink by that factor every two steps.

The 2-cycle is superstable when `½` lies on it, at a parameter we call `R₁`. Since `f(½) = r/4`, the condition `f²(½) = ½` reads

    r · (r/4)(1 − r/4) = ½   ⟹   r³ − 4r² + 8 = (r − 2)(r² − 2r − 4) = 0.

To get the cubic, expand the left side to `r²/4 − r³/16` and multiply the equation by `−16`. Multiplying out `(r − 2)(r² − 2r − 4)` returns `r³ − 4r² + 8`, which confirms the factorization. The root `r = 2` is the superstable *fixed point*, `R₀`: a point fixed by `f` is also fixed by `f²`. The other positive root is `R₁ = 1 + √5`. It also follows from `μ₂ = 0`, which is the same quadratic `r² − 2r − 4 = 0`. That agreement is not luck: the multiplier is a product of factors `r(1 − 2xᵢ)`, and it vanishes exactly when one of the `xᵢ` is `½`.

**Example 7.4** (R₁ = 1 + √5). Check the roots, and follow the orbit of `½` at `R₁`.

```text
--- Example 7.4: R_1 = 1 + sqrt(5)
roots of r^3 - 4r^2 + 8: 2, 3.2360679775, -1.2360679775
R_1 = 3.2360679775 = 2 phi (golden ratio phi = 1.6180339887)
orbit of 1/2 at R_1: 0.5 -> 0.8090169944 -> 0.5000000000
```

The orbit of `½` closes after two steps. `R₁` happens to be twice the golden ratio. The point that matters is that the equation for `R₁` also has `R₀` as a root, which affects Newton's method in Section 7.2.1.

#### The Cascade

The 2-cycle is stable while `|4 + 2r − r²| < 1`. It loses stability when the multiplier reaches `−1`, at

    r² − 2r − 5 = 0   ⟹   r₂ = 1 + √6 = 3.449490.

There a 4-cycle is born, exactly as the 2-cycle was born from the fixed point at `r₁ = 3`. This is a *period-doubling* (flip) bifurcation, and it repeats without end: 8, 16, 32, …. The argument is the same at every level. Replace `f` by `f²`, and the 2-cycle becomes a pair of fixed points of `f²`. Each of them loses stability through multiplier `−1` and sheds a 2-cycle of `f²`, which is a 4-cycle of `f`. Then replace `f²` by `f⁴`, and so on.

Each cycle's multiplier sweeps from `+1` through `0` to `−1` during its life, so the superstable parameters interlace with the doubling points: `r₁ < R₁ < r₂ < R₂ < …`. Each cycle's life has three landmarks: birth, marginally stable, at `+1`; its calmest moment, multiplier zero, at `Rₙ`; and death at `−1`, which is the birth of the next generation. Section 7.2 exploits the calm middle.

**Example 7.5** (where the 2-cycle loses stability). Evaluate the multiplier at and around `r₂`, and detect the attractor's period.

```text
--- Example 7.5: where the 2-cycle loses stability
r_2 = 1 + sqrt(6) = 3.449490, multiplier there -1.000000
  r = 3.44  4 + 2r - r^2 = -0.9536  attractor period 2
  r = 3.46  4 + 2r - r^2 = -1.0516  attractor period 4
ordering: r_1 = 3 < R_1 = 3.2361 < r_2 = 3.4495 < R_2 = 3.4986
```

At `3.44` the attractor has period 2. At `3.46` the multiplier `−1.0516` lies outside the unit circle and the attractor has period 4. The 2-cycle still exists at `3.46`, but it is unstable, like a pencil balanced on its tip. Every doubling leaves such an unstable cycle behind.

#### Reading the Diagram

The *bifurcation diagram* plots the values an orbit visits after transients die out, against `r`. The course writes them to `out/bifurcation.dat`: for `r` from `2.5` to `4.0` in steps of `0.002`, it discards 500 iterations from `x₀ = ½` and records the next 64. `plot.py` renders the file. One branch splits at `3`, again at `3.449`, and so on, with the splittings accumulating at `r_∞ ≈ 3.5699`. Beyond lies chaos, crossed by periodic *windows*.

Each vertical slice of the diagram is a long-exposure photograph of the orbit at one parameter. A fixed point records a single dot, a 2-cycle two dots, and a chaotic orbit a smear whose darkness shows where the orbit spends its time. The transient is discarded for the reason a photographer waits for the subject to sit still.

By eye, a long cycle looks like chaos. `attractor_period` in `ch07.c` settles the question numerically. It discards 200,000 iterations, then finds the smallest `p ≤ 64` with `|x_p − x₀| < 10⁻⁹`. As an independent test, the sign of the Lyapunov exponent `λ` (sub chapter 7.4) is negative on a stable cycle and positive on a chaotic attractor.

The widest window opens at `r = 1 + √8 = 3.828427`. There a stable and an unstable 3-cycle appear together in a *tangent* (saddle-node) *bifurcation*, where the graph of `f³` touches the diagonal. Just below, orbits linger near the "ghost" of the 3-cycle between chaotic bursts, a behaviour called *intermittency*. Slightly below the window, the graph of `f³` comes close to the diagonal without touching it. An orbit that enters the narrow channel between them moves through it in tiny steps, like a ball rolling along a nearly flat gutter, and looks periodic until it escapes. At `1 + √8` the channel closes and becomes a pair of cycles.

The two ways a cycle can appear are worth setting side by side:

| | flip (period doubling) | tangent (saddle-node) |
|---|---|---|
| multiplier at the bifurcation | `−1` | `+1` |
| what appears | a cycle of twice the period | a stable and an unstable cycle of the same period |
| where it appears | out of an existing cycle | from nothing, where `fᵖ` touches the diagonal |
| the old cycle | survives, unstable | there is no old cycle |
| examples here | `r = 3`, `1 + √6`, … | `r = 1 + √8` |

Li and Yorke (1975) proved that an interval map with a point of period 3 has points of every period, so "period three implies chaos". Those other cycles are unstable and do not show in the diagram.

**Example 7.6** (periods across the bifurcation diagram). Detect the period and compute `λ` at ten parameters.

```text
--- Example 7.6: periods across the bifurcation diagram
     r     period   lambda
  2.800       1   -0.2231
  3.200       2   -0.9163
  3.500       4   -0.8725
  3.560       8   -0.0771
  3.567      16   -0.1169
  3.600    none   +0.1832
  3.700    none   +0.3552
  3.835       3   -0.3097
  3.900    none   +0.4952
  4.000    none   +0.6931
```

The cascade reads `1, 2, 4, 8, 16`. `r = 3.567` lies close to `R₄ = 3.56667`. Where no period is found, `λ > 0`, and the program checks that the two tests always agree. `λ` is near zero at `3.56`, because the cycles close to `r_∞` are only weakly stable.

**Example 7.7** (the period-3 window). Find the cycle at `r = 3.835` and its multiplier, and test just below the window.

```text
--- Example 7.7: the period-3 window
window opens at r = 1 + sqrt(8) = 3.828427
r = 3.835: period 3, cycle 0.152074 0.494514 0.958635
multiplier of the 3-cycle: -0.394972
r = 3.820 (just below the window): period none
```

The middle point `0.494514` lies close to `½`, so the cycle is nearly superstable (Exercise 7.4). Its multiplier is `−0.394972`. At `3.82`, below `1 + √8`, no period up to 64 appears. Inside the window the 3-cycle doubles in its own cascade, 3 → 6 → 12, with the same ratio `δ`. Near the cycle point closest to `½`, `f³` is a one-hump map, so a window is a small copy of the full diagram.

#### Exercises

**Exercise 7.3.** Show that the 2-cycle loses stability at `1 + √6` and is superstable at `1 + √5`.

<details><summary>Answer</summary>

Setting `4 + 2r − r² = −1` gives `r² − 2r − 5 = 0`, so `r = 1 + √6 = 3.449490`. Setting it to `0` gives `r² − 2r − 4 = 0`, so `r = 1 + √5`.

</details>

**Exercise 7.4.** Find the superstable parameter of the period-3 window by solving `f³(½) = ½` with Newton's method from `3.83`.

<details><summary>Answer</summary>

Use the forward-mode Newton iteration of Section 7.2.1 with three map iterations. It converges to `r = 3.8318740553`.

</details>

**Exercise 7.5.** In the course's diagram the branches look smeared just after each doubling point. Explain why, and suggest a fix.

<details><summary>Answer</summary>

Near a doubling point `|μ| ≈ 1`, so transients decay like `|μ|ⁿ`, very slowly, and at the bifurcation itself only algebraically. Five hundred iterations do not suffice. More transient steps, or starting each `r` from the last `x` of the previous one, sharpen the branches.

</details>

## 7.2 Computing the Superstable Parameters

Feigenbaum's `δ` is defined through the parameters of the cascade. The doubling points `rₙ` are awkward to compute, because orbits converge slowly there (Exercise 7.5). The superstable parameters `Rₙ` are ideal instead. They are the roots of

    gₙ(r) = f_r^{2ⁿ}(½) − ½,

which needs only the orbit of `½`. The two sequences interlace and share a limit and a geometric rate, so both give the same `δ`.

At a doubling point `rₙ` the multiplier is `−1`, perturbations neither grow nor shrink to first order, and an orbit never quite settles, so locating `rₙ` means deciding whether an orbit has settled where it never does. At a superstable point the multiplier is zero, orbits settle quadratically, and the defining condition is an equation on one finite orbit. Choosing `Rₙ` over `rₙ` measures each cycle at its calmest moment instead of its most agitated one.

The task is still demanding. The spacings shrink geometrically, like the ticks of a ruler that crowd together toward one end, so each new `Rₙ` must be located far more precisely than the gap to its neighbour. Section 7.2.1 builds the root finder; Section 7.2.2 runs it until double precision gives out.

### 7.2.1 Root Finding on gₙ(r)

The roots crowd together like `δ⁻ⁿ`, so the method must converge fast and must start close enough to land on the intended root.

#### Bisection, as in the Course

Bisection halves a bracket `[lo, hi]` across which `gₙ` changes sign. The course's `bisect_superstable` does 200 halvings with hand-chosen brackets `[3.10, 3.30]`, `[3.45, 3.52]` and `[3.55, 3.56]`, then forms `δ₃ = (R₂ − R₁)/(R₃ − R₂)`:

```c
static double superstable_g(double r, int n)
{
    long iters = 1L << n;
    return logistic_iterate(r, 0.5, iters) - 0.5;
}
```

**Example 7.8** (the course's bisection). Call the course's functions directly.

```text
--- Example 7.8: the course's bisection
R1 = 3.236068, R2 = 3.498562, R3 = 3.554641
delta_3 = (R2 - R1)/(R3 - R2) = 4.6808  (limit 4.6692)
g_3 at the bracket ends: +0.0047, -0.0070
```

`δ₃ = 4.6808` is the course's `4.681`, within 0.25% of the limit. The bisection roots agree with Newton's to `10⁻¹⁴`. The weakness is the hand-picked bracket. By `R₆` it would have to be narrower than `10⁻³` and still exclude the neighbouring roots.

Bisection cannot fail once the bracket is right: each halving gains one bit, whatever the function does inside, so 200 halvings are far more than a 53-bit significand needs. The same robustness made bisection the method of choice for Sturm sequences in [§2.4.2](02-linear-algebra.md#242-sturm-sequences-and-bisection), where a count of sign changes supplied the bracket automatically. Here nothing supplies it, and a bracket holding the wrong roots returns the wrong answer without complaint. What is needed is faster convergence and a way of knowing where to start.

#### Forward-Mode Differentiation Through an Orbit

Newton's method needs `dgₙ/dr`. A finite difference brings back the step-size trade-off of [§1.4.1](01-floating-point.md#141-the-error-model): truncation error falls with the step, rounding error grows like `u/h`, and the best a central difference can do is about two thirds of the available digits. Here the trade-off is worse than usual, because `gₙ` is the end of a long chain of map iterations, and its rounding noise is amplified along the way. Instead, differentiate the recursion, as [§1.4.3](01-floating-point.md#143-derivatives-without-subtraction) recommended for exactly this problem. With `x′ᵢ = dxᵢ/dr`, the product rule applied to `x_{i+1} = r xᵢ(1 − xᵢ)` gives

    x′_{i+1} = xᵢ(1 − xᵢ) + r(1 − 2xᵢ) x′ᵢ,   x₀ = ½,   x′₀ = 0.

The first term is `∂f/∂r` and the second is the chain rule. Then `dgₙ/dr = x′_{2ⁿ}` exactly, up to rounding, at twice the cost of the orbit. This is *forward-mode automatic differentiation*, the dual-number arithmetic of [§1.4.3](01-floating-point.md#143-derivatives-without-subtraction); Exercise 1.18 derived this very recurrence by seeding `r` as `(r, 1)`.

In words, the orbit keeps two ledgers: where the point is, and how far it would be if `r` were slightly larger. Each step the second ledger receives a fresh deposit, `xᵢ(1 − xᵢ)`, the direct effect of `r` on this step, and its old balance is multiplied by the local slope `r(1 − 2xᵢ)`, like any other perturbation. That multiplication is the variational equation of [§6.4.1](06-coupled-systems.md#641-floquet-multipliers-of-a-limit-cycle) in discrete, one-dimensional form; the deposit appears because we differentiate with respect to a parameter instead of an initial condition. In `ch07.c` it is written once for any one-hump map:

```c
static double orbit_g(const HumpMap *M, double r, long m, double *dgdr)
{
    double x = M->xc, dx = 0.0;
    for (long i = 0; i < m; i++) {
        dx = M->fr(r, x) + M->fx(r, x) * dx;   /* uses x_i, before the update */
        x = M->f(r, x);
    }
    if (dgdr) *dgdr = dx;
    return x - M->xc;
}
```

**Example 7.9** (forward-mode dg/dr against a finite difference). At `r = 3.5` compare with a central difference, step `10⁻⁶`.

```text
--- Example 7.9: forward-mode dg/dr against a finite difference
  n   g_n(3.5)        dg/dr forward    dg/dr central    rel. diff
  1  -0.11718750   -0.54687500     -0.54687500     1.1e-10
  2  +0.00089769   +0.62906599     +0.62906599     4.7e-11
  3  +0.00088380   +0.60950594     +0.60950594     2.2e-10
  4  +0.00088421   +0.61036977     +0.61036977     3.2e-10
```

The agreement, `~10⁻¹⁰`, is the accuracy of the central difference itself: its rounding error is `ε/h ≈ 10⁻¹⁰`. For `n = 1` the hand result `dg₁/dr = (r/4)(1 − r/4) + r(1 − r/2)/4 = −0.546875` is reproduced to the last bit.

#### Newton's Method and the Extrapolated Guess

Newton's iteration `r ← r − gₙ/gₙ′` converges quadratically: successive steps obey `s_{k+1} ≈ C s_k²`. As Section 7.1.1 showed, that is because the Newton map has a superstable fixed point at a simple root. But `gₙ` has many roots. Wherever `½` lies on a cycle of period dividing `2ⁿ`, `gₙ` vanishes, so `gₙ(Rₖ) = 0` for all `k ≤ n`. Each root has its own basin of attraction under the Newton map, and near the accumulation point these basins are narrow and interleaved.

Newton's method is a hiker in fog who sees only the slope underfoot. Where the ground is nearly flat, the tangent line sends the hiker far off, possibly over several ridges into the wrong valley. The remedy is to start close to the right valley, and the cascade supplies such a start. If the spacings shrink by `δ`, then

    guess = R_{n−1} + (R_{n−1} − R_{n−2}) / δ_{n−1},

where `δ_{n−1}` is the latest ratio of spacings. In words: take the last step of the sequence, shrink it by the latest ratio, and add it on. It is the same assumption of geometric shrinking that Section 7.2.2 uses to extrapolate to the end of the cascade, used here to predict only the next term.

**Example 7.10** (Newton's method: good and bad starting guesses). Find `R₄` from the extrapolated guess (the program uses `δ₃ ≈ 4.68`) and from two naive guesses.

```text
--- Example 7.10: Newton's method: good and bad starting guesses
n = 4, extrapolated guess 3.566623590:
  step 1: -4.403e-05
  step 2: +2.399e-07
  step 3: +7.137e-12
  step 4: +1.568e-16
  -> 3.566667379856
  |s_(k+1)| / s_k^2: 123.8, 124.0
n = 4, guess 3.56 -> 3.554640862769 (that is R_3)
n = 4, guess 3.50 -> 3.498561699328 (that is R_2)
```

The first step, `4.4×10⁻⁵`, is 0.4% of the spacing `R₄ − R₃ ≈ 0.012`. The constant ratio `|s_{k+1}|/s_k² ≈ 124` is the signature of quadratic convergence. From `3.56`, between `R₃` and `R₄`, Newton converges to `R₃`, and from `3.50` it converges to `R₂`. Both are genuine roots of `g₄`, just the wrong ones. Between its roots `gₙ` oscillates steeply, and a step from where `g′` is small jumps over roots. A good guess is a necessity, not a refinement.

#### Exercises

**Exercise 7.6.** Show that the roots of `gₙ` in `[2, r_∞)` are exactly `R₀, …, Rₙ`.

<details><summary>Answer</summary>

At `Rₖ` (`k ≤ n`) the point `½` has period `2ᵏ`, which divides `2ⁿ`. Below `r_∞` all cycles have period `2ᵏ`. If `½` is periodic, its cycle has multiplier zero, so it is the superstable cycle at some `Rₖ`. The program checks that `R₀, …, R₃` are roots of `g₃`.

</details>

**Exercise 7.7.** Replace the forward-mode derivative with a central difference, `h = 10⁻⁶`. Does the converged root change?

<details><summary>Answer</summary>

No. Newton stops where `gₙ ≈ 0`, and `gₙ` itself is unchanged. A relative slope error `η ≈ 10⁻¹⁰` adds a linear term `η s_k` to each step, which costs at most one extra iteration.

</details>

### 7.2.2 The Feigenbaum Table

With Newton and the extrapolated guess, `feigenbaum_table` in `ch07.c` builds the sequence up to the limit of double precision.

#### Thirteen Superstable Parameters

Starting from `R₀ = 2` and `R₁ = 1 + √5`, the program computes `R₂, …, R₁₂`. The last of these follows a 4096-cycle. It also computes

    δₙ = (R_{n−1} − R_{n−2}) / (Rₙ − R_{n−1}),   αₙ = dₙ / d_{n+1},   dₙ = f_{Rₙ}^{2^{n−1}}(½) − ½,

where `dₙ` is the signed distance from `½` to the nearest point of its cycle (Section 7.3.1).

**Example 7.11** (the Feigenbaum table). Compute `Rₙ`, `δₙ`, `αₙ` for `n ≤ 12`.

```text
--- Example 7.11: the Feigenbaum table
  n   R_n (superstable)     delta_n     alpha_n
   0  2.000000000000           
   1  3.236067977500              -2.65474
   2  3.498561699328   4.708943   -2.53184
   3  3.554640862769   4.680771   -2.50872
   4  3.566667379856   4.662960   -2.50411
   5  3.569243531637   4.668404   -2.50316
   6  3.569795293750   4.668954   -2.50296
   7  3.569913465422   4.669157   -2.50292
   8  3.569938774233   4.669191   -2.50291
   9  3.569944194608   4.669199   -2.50291
  10  3.569945355486   4.669201   -2.50291
  11  3.569945604111   4.669201   -2.50291
  12  3.569945657359   4.669203
```

The ratios settle on `δ = 4.66920` and `α = −2.50291`. The program checks `δ₁₂` against `4.669201609…` to `10⁻⁶`.

Read the `Rₙ` column as the bounces of a ball dropped on a hard floor. Each bounce is shorter than the last by a fixed factor, so infinitely many bounces fit into a finite time. Here each interval `Rₙ − R_{n−1}` is shorter than the previous one by a factor near `δ`, so infinitely many doublings fit below a finite `r_∞`. The column visibly converges: the leading digits `3.5699` are fixed from `n = 7` on, and every further row adds digits further to the right. The approach is not monotone at first: `δ₄ = 4.663` lies below the limit. The sixth decimal of the last entries is at double precision's noise level (Example 7.13). A different Newton stopping rule, such as the one in `theory_examples.c`, can change it by one unit.

#### Extrapolation to the Accumulation Point

If `r_∞ − Rₙ ≈ A δ⁻ⁿ`, the distance still to go is a geometric series of spacings:

    r_∞ − Rₙ ≈ (Rₙ − R_{n−1})(δ⁻¹ + δ⁻² + …) = (Rₙ − R_{n−1}) / (δ − 1).

The first remaining spacing is the last one divided by `δ`, the next is divided by `δ²`, and so on; the series sums to `1/(δ − 1)` times the last spacing. In the bouncing-ball picture, this is computing when the ball comes to rest from the length of its last bounce and the shrink factor, without waiting for the remaining bounces.

If `δ` is unknown, replace it by `δₙ`. The result is Aitken's `Δ²` formula,

    r_∞ ≈ Rₙ − (Rₙ − R_{n−1})² / (Rₙ − 2R_{n−1} + R_{n−2}),

the sequence analogue of the Richardson extrapolation of [§1.3.2](01-floating-point.md#132-richardson-extrapolation-and-the-spectral-view) and [Chapter 3](03-ode-integrators.md). Both remove the leading term of a known error model, and the difference is what each must know in advance:

| | Richardson (§1.3.2) | Aitken's `Δ²` |
|---|---|---|
| error model | `C hᵖ`, power of a step size | `A qⁿ`, geometric in an index |
| known in advance | the exponent `p` | nothing; `q` is estimated from the data |
| values combined | two (at `h` and `h/2`) | three successive terms |
| fails when | `h` is outside the asymptotic range | the ratio has not yet settled |

Aitken's formula pays for its ignorance with one extra term, and it is only as good as the assumption of a single geometric error term.

**Example 7.12** (extrapolating to the accumulation point). Extrapolate from `R₁₂` and compare with the literature value.

```text
--- Example 7.12: extrapolating to the accumulation point
R_12                     = 3.5699456574   error 1.5e-08
geometric, known delta   = 3.5699456719   error 1.6e-14
Aitken from R_10..R_12   = 3.5699456719   error 2.1e-14
literature r_inf         = 3.5699456719
```

`R₁₂` is short by `1.5×10⁻⁸`. Both extrapolations cut the error to `2×10⁻¹⁴`, and Aitken's formula does it without being told `δ`. At `r_∞` the period is infinite. The attractor there is a Cantor set, the boundary between order and chaos.

#### The Precision Wall

The spacings shrink like `δ⁻ⁿ`, but each computed `Rₙ` keeps an absolute error of a few `10⁻¹⁴`. That error comes from rounding in `2ⁿ` map iterations. The relative error of `δₙ`, a ratio of spacings, therefore grows like `δⁿ`. A `long double` has a 64-bit mantissa on x86-64, 11 bits more than a `double`, and serves as the reference.

This is the catastrophic cancellation of [§1.2.2](01-floating-point.md#122-condition-numbers-and-stable-rewriting) in a new setting. A spacing `Rₙ − R_{n−1}` is a difference of two nearly equal numbers, and the condition number of a subtraction, `κ = (|a| + |b|)/|a − b|`, is about `2Rₙ` divided by the spacing. As the spacing shrinks by `δ` per level, `κ` grows by `δ`. No better root finder can help, because the `Rₙ` are already as accurate as their computation allows; the problem, not the algorithm, has become ill-conditioned. It is like weighing a ship's captain by weighing the ship with and without him aboard: each weighing can be excellent and the difference still useless.

**Example 7.13** (the precision wall). Compute `δₙ` to `n = 17` in both precisions.

```text
--- Example 7.13: the precision wall
  n   delta_n (double)   delta_n (long double)   |R_n(double) - R_n(long)|
  11  4.669201           4.669202                3.3e-15
  12  4.669203           4.669202                1.2e-14
  13  4.669213           4.669202                4.3e-14
  14  4.669177           4.669202                3.6e-14
  15  4.669179           4.669202                3.3e-14
  16  4.664783           4.669199                7.4e-14
  17  4.688751           4.669216                2.9e-15
spacing R_14 - R_13 = 2.4e-09
```

Every double-precision `Rₙ` is good to `10⁻¹³`. At `n = 14`, though, the spacing is only `2.4×10⁻⁹`, so `δ₁₄` is already off in the fifth decimal. By `n = 16` it is wrong in the third. The long-double column stays within `2×10⁻⁵` of `δ` through `n = 17`. Extra bits move the wall but do not remove it: each additional doubling costs a fixed number of bits, `log₂ δ`, so the precision needed grows linearly with the depth reached (Exercise 7.9). Computations of `δ` to thousands of digits drop the cascade and solve the fixed-point equation of Section 7.3.2 directly.

#### Exercises

**Exercise 7.8.** Show that the geometric extrapolation with `δ` replaced by `δₙ` is Aitken's formula.

<details><summary>Answer</summary>

Let `a = R_{n−1} − R_{n−2}` and `b = Rₙ − R_{n−1}`. Then `Rₙ + b/(a/b − 1) = Rₙ + b²/(a − b)`, and `a − b = −(Rₙ − 2R_{n−1} + R_{n−2})`.

</details>

**Exercise 7.9.** How many more doublings should 11 extra mantissa bits buy?

<details><summary>Answer</summary>

`ln 2¹¹ / ln δ = 4.95`, so about five. Double precision degrades from `n ≈ 13` (where `δ₁₃` is off by `10⁻⁵`), so long double should degrade about five levels later, near `n ≈ 17–18`. In Example 7.13 the long-double `δ₁₇` is off by `1.4×10⁻⁵`, about four levels later than double, consistent with the estimate given the noisy threshold.

</details>

## 7.3 Universality and Renormalization

If `δ` and `α` belonged to the logistic map alone, they would be curiosities. Feigenbaum (1978) found that every smooth one-hump map with a quadratic maximum gives the same values. This sub chapter tests that claim and explains it with the renormalization operator of Feigenbaum (1979).

A familiar fact from mechanics prepares the ground. Near the bottom of any smooth potential well, `U(x) ≈ U(x₀) + ½ U″(x₀)(x − x₀)²`, so small oscillations are harmonic whatever the potential, as in [Chapter 4](04-normal-modes.md#small-oscillations-about-equilibrium). The details of `U` enter only through the curvature. Universality rests on the same kind of fact: deep in the cascade only a tiny neighbourhood of the maximum matters, and every smooth maximum looks like a parabola there. A well flat to fourth order, `U ∝ x⁴`, is not harmonic, and a maximum flat to fourth order belongs to a different class.

### 7.3.1 Universality Across Maps

`ch07.c` describes a family by a `HumpMap`: the map, its partial derivatives and its critical point. Newton's method, the table and `λ` are each written once:

```c
typedef struct {
    const char *name;
    double (*f)(double r, double x);    /* f_r(x)          */
    double (*fx)(double r, double x);   /* d f_r / d x     */
    double (*fr)(double r, double x);   /* d f_r / d r     */
    double xc;                          /* critical point  */
} HumpMap;
```

#### The Orbit Scaling α

`δ` describes scaling in parameter. `α` describes scaling in space. At `Rₙ` the cycle point nearest `½` is the one half a period away, at distance `dₙ`. Each doubling shrinks that distance by `|α|` and moves it to the other side of `½`, which is why `α` is negative. Near `½`, the bifurcation diagram at level `n + 1` is a copy of level `n`, reduced by `α` in `x` and by `δ` in `r`.

The picture is a set of nested Russian dolls, each turned upside down relative to the one around it. Open the 2-cycle at `R₁`, and near `½` there is a copy of it, the relevant part of the 4-cycle at `R₂`, smaller by `|α|` and flipped; inside that is another, and so on. `δ` sets how the dolls shrink along the `r` axis of the diagram, `α` along the `x` axis. Why the flip? Near `½`, the iterate `f^{2^{n−1}}` is itself a one-hump function with its extremum at `½`, and `dₙ` is the height of that extremum above `½`. For `n = 1` the hump is `f` itself, a maximum, so `d₁ > 0`. For `n = 2`, `f²` has a local minimum at `½`, because `f(½)` lies on the decreasing side of the parabola, which turns the hump over, so `d₂ < 0`. Each doubling turns the hump over again. Section 7.3.2 makes this precise: the rescaling factor there is `α < 0`, and multiplying by a negative number turns a graph upside down.

**Example 7.14** (the orbit scaling α). Print `dₙ` and `dₙ/d_{n+1}`.

```text
--- Example 7.14: the orbit scaling alpha
  n   d_n = f^(2^(n-1))(1/2) - 1/2 at R_n     d_n / d_(n+1)
  1   +3.090170e-01                          -2.65474
  2   -1.164018e-01                          -2.53184
  3   +4.597521e-02                          -2.50872
  4   -1.832618e-02                          -2.50411
  5   +7.318431e-03                          -2.50316
  6   -2.923675e-03                          -2.50296
  7   +1.168087e-03                          -2.50292
  8   -4.666897e-04                          -2.50291
```

The signs alternate and the ratio tends to `−2.50291`. By hand, `d₁ = R₁/4 − ½ = (√5 − 1)/4 = 0.309017`.

#### The Sine Map

A universality claim is tested by changing everything that is supposed not to matter, as critical exponents are measured in different fluids and magnets. Take a family with nothing algebraic in common with the logistic map: `f_r(x) = r sin(πx)` on `[0, 1]`. Its maximum is `f_r(½) = r`, so `R₀ = ½`, and `R₁` solves `r sin(πr) = ½`. Only the two derivative functions change: `∂f/∂x = rπ cos(πx)` and `∂f/∂r = sin(πx)`.

**Example 7.15** (universality: the sine map). Build the same table (even `n` only, after `n = 2`).

```text
--- Example 7.15: universality: the sine map
  n   R_n (sine map)      delta_n     alpha_n
   0  0.500000000000           
   1  0.777733766172              -2.59070
   2  0.846382171707   4.045742   -2.52138
   4  0.864694180746   4.645182   -2.50370
   6  0.865538661605   4.668106   -2.50294
   8  0.865577406206   4.669151   -2.50291
  10  0.865579183383   4.669199   -2.50291
  12  0.865579264900   4.669202
```

Every `Rₙ` differs from the logistic map's, and so does `δ₂`: 4.046 against 4.709. Yet `δ₁₂ = 4.669202` and `α → −2.50291`, the same constants, checked to `3×10⁻⁶` and `10⁻⁵`. The differences between the maps are forgotten level by level, the way a photocopy of a photocopy forgets the texture of the original paper (Exercise 7.10).

#### Order of the Maximum

A quartic maximum, `f_r(x) = r[1 − (2x − 1)⁴]`, is flat to fourth order at `½`. That changes the class.

**Example 7.16** (a quartic maximum: a different class). Build the table for the quartic map.

```text
--- Example 7.16: a quartic maximum: a different class
  n   R_n (quartic map)   delta_n     alpha_n
   0  0.500000000000           
   1  0.909586256698              -1.76391
   2  0.960781249408   8.000514   -1.70621
   4  0.968472852008   7.330015   -1.69138
   6  0.968616607467   7.289698   -1.69039
   8  0.968619314164   7.285140   -1.69031
  10  0.968619365166   7.284725   -1.69030
  11  0.968619366011   7.284696
literature (z = 4): delta = 7.284686, alpha = -1.690303
```

The route to chaos is still period doubling, but `δ → 7.2847` and `α → −1.6903`, the known values for a quartic maximum. The order `z` of the maximum (`f ≈ f(x_c) − c|x − x_c|^z`) labels the universality class, much as dimension and symmetry label the universality classes of critical phenomena (the Ising exponents of [Chapter 10](10-ising.md) are those of one such class). So any physical system whose once-per-cycle return map has a smooth quadratic maximum must show `δ = 4.669`, whether it is a convection cell or a driven nonlinear circuit. Experiments on both confirmed this soon after Feigenbaum's prediction.

The *return map* is the bridge from flows to maps. Record where a trajectory crosses a surface that a periodic orbit crosses once per cycle. A limit cycle becomes a fixed point of this map, and its nontrivial Floquet multipliers ([§6.4.1](06-coupled-systems.md#641-floquet-multipliers-of-a-limit-cycle)) become that fixed point's multipliers; the trivial multiplier 1 disappears, because the map skips the motion along the orbit. A period doubling of the flow is a Floquet multiplier passing through `−1`, exactly the flip of Section 7.1.2. When the return map contracts strongly in all directions but one, it is nearly a one-hump map, and this chapter's theory applies to the flow. [Chapter 8](08-lorenz.md) returns to flows and finds Floquet multipliers again in a periodic window of the Lorenz system.

#### Exercises

**Exercise 7.10.** Why do `δ₂` values differ by about 15% between the logistic and sine maps, while the `δ₁₂` values agree to six digits?

<details><summary>Answer</summary>

At low `n`, `f^{2ⁿ}` samples most of the interval, where the maps differ. At high `n` only a neighbourhood of `½` of size `~|α|⁻ⁿ` matters, blown up by `|α|ⁿ`. The differences then lie along the irrelevant directions of the renormalization operator, which shrink at every doubling (Section 7.3.2).

</details>

**Exercise 7.11.** Let `F_r = φ⁻¹ ∘ f_r ∘ φ` for a smooth increasing `φ`. Show that `F_r` has the same `Rₙ`.

<details><summary>Answer</summary>

`F_r^m = φ⁻¹ ∘ f_r^m ∘ φ`, so the orbit of `F_r`'s critical point `φ⁻¹(½)` returns exactly when the orbit of `½` under `f_r` does. Hence `δ` is invariant. So is `α`, because `φ` is linear to leading order near the critical point.

</details>

### 7.3.2 The Renormalization Operator

Feigenbaum's explanation of universality works in the space of one-hump functions. Lanford (1982) later made it rigorous with a computer-assisted proof.

#### Iterate Twice, Rescale

Measure `x` from the critical point and normalize so that a map is a function `g(y)` with `g(0) = 1`. The *renormalization operator* iterates twice and rescales:

    (𝓡g)(y) = α g(g(y/α)),   α = 1/g(1),

which keeps `(𝓡g)(0) = 1`. Read the formula from the inside out. Dividing `y` by `α` zooms into a neighbourhood of the critical point, shrunk by `|α|` and turned over. Applying `g` twice looks at every second generation, which is what one doubling does. Multiplying by `α` blows the result back up to the original scale, so that a function with `g(0) = 1` comes out normalized the same way. The choice `α = 1/g(1)` is what makes the normalization work: at `y = 0`, `α g(g(0)) = α g(1) = 1`. Each application discards large-scale features and magnifies the small-scale ones near the critical point, so after a few applications the result no longer depends on what was fed in. It has a fixed point `g* = 𝓡g*`. At `y = 0` the fixed-point equation gives `g*(1) = 1/α`. Feigenbaum (1979) found `g*(y) = 1 − 1.5276330 y² + 0.1048152 y⁴ + …` and `α = −2.5029079…`.

At the accumulation point the convergence to `g*` can be watched. Let `cₙ = f^{2ⁿ}(½) − ½` and

    Gₙ(y) = [ f^{2ⁿ}(½ + cₙ y) − ½ ] / cₙ,   Gₙ(0) = 1.

Since `f^{2^{n+1}} = f^{2ⁿ} ∘ f^{2ⁿ}`, one finds `G_{n+1}(y) = aₙ Gₙ(Gₙ(y/aₙ))` with `aₙ = cₙ/c_{n+1}`. The sequence `Gₙ` is therefore an orbit of `𝓡`.

**Example 7.17** (iterate twice, rescale: the fixed-point function). At `r_∞` compute `cₙ/c_{n+1}`, `Gₙ(1)`, `Gₙ(0.5)` and the curvature `Gₙ″(0)/2`, the last by Richardson extrapolation in `y²`.

```text
--- Example 7.17: iterate twice, rescale: the fixed-point function
  n   c_n = f^(2^n)(1/2) - 1/2   c_n/c_(n+1)   G_n(1)      G_n(0.5)   curvature
  0   +3.924864e-01              -2.49280      -0.401155   0.649711   -1.4012
  2   +6.259245e-02              -2.50340      -0.399457   0.625082   -1.5278
  4   +9.988594e-03              -2.50293      -0.399532   0.625041   -1.5277
  6   +1.594448e-03              -2.50291      -0.399535   0.625046   -1.5276
  8   +2.545192e-04              -2.50291      -0.399535   0.625046   -1.5276
1/alpha = -0.399535; quartic coefficient of G_8: 0.1048
```

The ratio tends to `α`, `Gₙ(1)` tends to `1/α = −0.399535`, and the curvature tends to `−1.5276`. A three-point fit of `G₈` gives the quartic coefficient `0.1048`, again Feigenbaum's value. The value `Gₙ(0.5) = 0.625046` belongs to the universal function. Every map in the class converges to it.

#### Linearization and the Unstable Eigenvalue δ

Linearize around the fixed point: `𝓡(g* + εh) = g* + εLh + O(ε²)`. Here `L` is an infinite-dimensional Jacobian, and its eigenvalues decide the stability of `g*` just as a multiplier decides the stability of a fixed point of `f`. On even functions with `g(0) = 1`, `L` has exactly one eigenvalue outside the unit circle, and that eigenvalue is `δ`.

The step from `f` to `𝓡` is a step up in abstraction: in Section 7.1 a point was moved by a map and classified by a multiplier; here a whole function is moved by an operator and classified by the eigenvalues of `L`. Repeated application of `𝓡` near `g*` is repeated multiplication by `L`, which is power iteration ([§2.3.2](02-linear-algebra.md#232-power-and-inverse-iteration)): the component of a deviation along the eigenvector of the largest eigenvalue, `δ`, grows fastest and soon dominates.

The maps that renormalize to `g*` therefore form a *stable manifold* of codimension one. A family `f_r` crosses it at `r_∞`.

A mountain pass makes this geometric. A ball released on the ridge rolls into the pass; one released beside the ridge rolls off into a valley. The ridge is the stable manifold, one dimension lower than the landscape, and a family `f_r` is a path across it that meets the ridge at `r_∞`. A map slightly off the ridge is carried toward the pass for a while, then rolls off, the sooner the farther it started. The number of doublings it shows first is how deep into the cascade it lies. Near `r_∞` the deviation along the unstable direction is proportional to `r − r_∞` and grows by `δ` per doubling, while all other components shrink. `Rₙ` is reached when `δⁿ(r_∞ − Rₙ)` hits a fixed value, so

    r_∞ − Rₙ ≈ A δ⁻ⁿ,

with a universal ratio `δ` and a family-dependent amplitude `A`. In words: after `n` renormalizations the superstable `2ⁿ`-cycle at `Rₙ` becomes a superstable *fixed point*, one condition that is the same for every `n`. So the distance from the ridge, multiplied `n` times by `δ`, must equal one fixed distance. How the family's path crosses the ridge goes into `A`; the rate `δ` belongs to the pass, which every family shares. The decaying eigenvalues cause the corrections seen in `δₙ`. This is renormalization in Wilson's sense. Coarse-graining drives the system to a fixed point, and the single relevant direction plays the role of `T − T_c` for the Ising model of [Chapter 10](10-ising.md), whose finite-size scaling uses `T − T_c` the same way ([§10.3.3](10-ising.md#1033-finite-size-scaling)).

**Example 7.18** (the scaling amplitude (r_∞ − Rₙ)δⁿ). Compute `(r_∞ − Rₙ)δⁿ` for both quadratic maps.

```text
--- Example 7.18: the scaling amplitude (R_inf - R_n) delta^n
  n   logistic    sine map
   4  1.55818     0.42068
   5  1.55825     0.42077
   6  1.55826     0.42078
   7  1.55826     0.42079
   8  1.55827     0.42079
   9  1.55827     0.42079
  10  1.55827     0.42079
  11  1.55827     0.42079
```

Both columns become constant, which confirms the geometric law. The amplitudes, `1.55827` and `0.42079`, differ from map to map, while `δ` does not. Critical phenomena show the same pattern: universal exponents with non-universal amplitudes. In the language of the mountain pass, the two families cross the ridge at different places and at different angles, which sets their amplitudes, but once near the pass both are governed by the same unstable direction, which sets the ratio. The table tests more than the ratio tables did: it checks the scaling form `A δ⁻ⁿ` itself, not only the ratio of successive spacings.

#### Exercises

**Exercise 7.12.** Derive `g*(1) = 1/α` and compare with Example 7.17.

<details><summary>Answer</summary>

At `y = 0`, `1 = α g(g(0)) = α g(1)`. So `g(1) = 1/α = −0.399535`, as in the table.

</details>

**Exercise 7.13.** Insert `g(y) ≈ 1 + b y²` into the fixed-point equation and match the `y⁰` and `y²` terms.

<details><summary>Answer</summary>

`α g(g(y/α)) = α(1 + b) + 2b² y²/α + O(y⁴)`. Matching gives `α(1 + b) = 1` and `b = α/2`, so `α² + 2α − 2 = 0`. Then `α = −1 − √3 = −2.732051` and `b = −1.366025`, against `−2.5029` and `−1.5276`. This is 9% off, and higher terms converge quickly.

</details>

## 7.4 Lyapunov Exponents

The diagram shows where the map is chaotic. The Lyapunov exponent measures how chaotic it is, in a form that carries over to flows and to information. A cycle multiplier measures the stretching over one closed cycle; the exponent extends this to orbits that never close, by averaging the stretching over an infinitely long orbit.

### 7.4.1 Definition and Periodic Orbits

The definition comes from linearizing along an orbit, the same step that produced multipliers.

#### Average Logarithmic Stretching

A small separation `η` between two orbits changes by the local slope each step, `η_{i+1} ≈ f′(xᵢ)ηᵢ`. After `n` steps

    |ηₙ| ≈ exp( Σ_{i<n} ln|f′(xᵢ)| ) |η₀|,   λ = lim_{n→∞} (1/n) Σ_{i<n} ln|f′(xᵢ)|.

The logarithm turns a product of stretch factors into a sum, just as an investment whose interest rate changes every year grows at the average of the logarithms of its yearly factors, not at their arithmetic mean. If `λ < 0`, nearby orbits converge. If `λ > 0`, they separate like `e^{λn}`, and an uncertainty `η₀` grows to order one in about `ln(1/η₀)/λ` steps. In the language of [§1.2.2](01-floating-point.md#122-condition-numbers-and-stable-rewriting), `e^{λn}` is the condition number of the problem "find `xₙ` from `x₀`", and it grows without bound. It is also the factor `e^{LT}` of Lady Windermere's fan in [§3.1.2](03-ode-integrators.md#312-from-local-to-global-error), with the Lipschitz bound replaced by the actual average rate. This sensitive dependence is the working definition of chaos. For almost every `x₀` in the basin, `λ` depends only on the attractor. The course's `lyapunov_logistic` discards 1000 steps and averages `10⁶` terms of `log(fabs(r * (1 - 2 * x)) + 1e-300)`. The `1e-300` guards against `ln 0`.

**Example 7.19** (the course's Lyapunov exponents and the separation of twin orbits). Call the course's function, and follow two orbits `10⁻¹⁰` apart at `r = 3.9`.

```text
--- Example 7.19: the course's Lyapunov exponents and the separation of twin orbits
lyapunov_logistic: lambda(3.2) = -0.9163, lambda(3.9) = 0.4958, lambda(4.0) = 0.693146
r = 3.9, |x_n - y_n| from 1e-10: 1.0e-10 3.0e-09 1.4e-07 7.9e-05 1.6e-02 1.4e-01
growth rate between n = 10 and 30: 0.509 per step
```

These are the course's values: `−0.92`, where the orbit is periodic and perturbations die; `+0.50`, where it is chaotic; and `0.693146`, against `ln 2 = 0.693147`. The twins separate from `10⁻¹⁰` to `0.14` in 50 steps. Their local growth rate, `0.509`, scatters around `λ = 0.4958`. The long average also fluctuates: Example 7.6, with `2×10⁵` steps, got `0.4952`. For chaotic orbits the third decimal of `λ` is statistical.

#### Exact Values on Cycles

On a `p`-cycle the sum is periodic. Averaged over whole periods it gives

    λ = (1/p) ln|μ_p|,

where `μ_p` is the cycle multiplier. This is the map version of the Floquet exponent `ln λ₂/T` of [§6.4.1](06-coupled-systems.md#641-floquet-multipliers-of-a-limit-cycle): the log of the multiplier per unit time, with one step as the unit. For the fixed point, `λ = ln|2 − r|`. For the 2-cycle, `λ = ½ ln|4 + 2r − r²|`, which at `r = 3.2` is `½ ln 0.16 = −0.916291`. That is exactly the course's printed value.

**Example 7.20** (exact exponents on cycles). Compare time averages with cycle values.

```text
--- Example 7.20: exact exponents on cycles
r = 2.5:   time average -0.693147, ln|2 - r| = -0.693147
r = 3.2:   time average -0.916291, (1/2) ln|4 + 2r - r^2| = -0.916291
r = 3.835: (1/3) ln|multiplier| = -0.309647 (multiplier -0.394972)
           time average over 200000 steps -0.309655, over 200001 steps -0.309647
```

The first two agree to six digits. The 3-cycle shows a subtlety. Since `200000 = 3 × 66666 + 2`, the average includes two terms from an incomplete period, a bias of order `1/N`. Over `200001` steps the exact `−0.309647` is recovered. The theory companion's `λ(3.835) = −0.3097` is the biased value rounded; the exact exponent rounds to `−0.3096`.

#### Superstable Parameters

At a superstable parameter one factor `f′(½)` vanishes, so `λ = −∞`. A computed orbit never lands exactly on `½`, so the computed `λ` stays finite. The doubles are tick marks on a ruler ([§1.1.1](01-floating-point.md#111-representing-real-numbers)); the computed cycle can come within about one tick of `½`, but no closer than rounding allows. How negative `λ` is depends on how near the computed cycle comes to `½`.

**Example 7.21** (a superstable parameter: λ = −∞, almost). At `R₃`, account for the computed `λ`.

```text
--- Example 7.21: a superstable parameter: lambda = -infinity, almost
lambda(R_3) = -3.95
closest approach to 1/2 on the computed cycle: 2.2e-16
sum of ln|f'| over the other seven cycle points: 2.498
predicted lambda = (2.498 + ln(2 R_3 * 2.2e-16)) / 8 = -3.95
```

The cycle misses `½` by `2.2×10⁻¹⁶`, one machine epsilon. The near-zero factor `2R₃ × 2.2×10⁻¹⁶` has logarithm `−34.1`. Adding the other seven terms (`2.498`) and dividing by 8 gives `−3.95`, the measured value. It is a rounding artefact standing in for `−∞`.

#### Exercises

**Exercise 7.14.** For `1 < r < 3`, where is `λ = −∞`, and where does `λ` reach `0`?

<details><summary>Answer</summary>

`λ = ln|2 − r|`. It is `−∞` at `r = 2`, the superstable `R₀`, and it reaches `0` at `r = 1` and `r = 3`, where `|μ| = 1`.

</details>

**Exercise 7.15.** Estimate the bias of a time average over `N = kp + q` steps on a `p`-cycle. How does a chaotic orbit differ?

<details><summary>Answer</summary>

The `q` extra terms shift the average by `(Σ_extra ln|f′| − qλ)/N = O(1/N)`. At `r = 3.835` this is `−8×10⁻⁶`. A chaotic orbit has no period. Its error is statistical, typically decaying like `N^{−1/2}`, which is larger.

</details>

### 7.4.2 The Map at r = 4

At `r = 4` the map covers `[0, 1]` exactly, and everything can be computed in closed form.

#### Conjugacy to the Tent Map

Substitute `x = h(y) = sin²(πy/2)` and write `θ = πy/2`. Then

    f(x) = 4 sin²θ cos²θ = sin²(2θ) = sin²(πy).

The tent map `T(y) = 1 − 2|y − ½|` equals `2y` for `y ≤ ½` and `2 − 2y` for `y > ½`. In both cases `h(T(y)) = sin²(πy)`, so `f ∘ h = h ∘ T`. The logistic map at `r = 4` is the tent map in another coordinate; the two are *conjugate*. Since `|T′| = 2`, the tent map has `λ = ln 2`. Differentiating `f(h(y)) = h(T(y))` gives `f′(xᵢ) h′(yᵢ) = h′(y_{i+1}) T′(yᵢ)`, so each term of the sum is `ln|f′(xᵢ)| = ln 2 + ln|h′(y_{i+1})| − ln|h′(yᵢ)|`. The extra terms telescope, and the change of coordinates adds only `ln|h′(yₙ)/h′(y₀)|` to the sum, which for typical orbits does not grow with `n` and vanishes from the average. Two maps of the same country in different projections distort distances differently, but a journey visits the same towns in the same order on both. So `λ = ln 2` for almost every `x₀`. In binary, `T` shifts the digits of `y` left, complementing them when the leading digit is `1`. One bit of the initial condition surfaces per step. This is the course's "bit shift", and the reason `λ/ln 2 = 1` bit per step is the entropy rate of [Chapter 9](09-information-theory.md).

**Example 7.22** (r = 4 is conjugate to the tent map). Check `f(h(y)) = h(T(y))` on a grid and compute `λ(4)`.

```text
--- Example 7.22: r = 4 is conjugate to the tent map
max |f(h(y)) - h(T(y))| on 1001 points: 7.2e-16
lambda(4) = 0.693147 (ln 2 = 0.693147), from 2e6 iterations
```

The identity holds to rounding, and `λ` matches `ln 2` to six digits. The check uses the course's statistical tolerance, `2×10⁻³`.

#### The Invariant Density

The *invariant density* `ρ(x)` is the long-run fraction of iterates per unit length. For the tent map it is uniform: each `y` has two preimages, both reached with slope 2, so `ρ(y) = ½ρ(y/2) + ½ρ(1 − y/2)` holds for a constant. This is the Perron–Frobenius equation. Transforming with `dx/dy = π√(x(1 − x))` gives

    ρ(x) = 1 / (π √(x(1 − x))),

which is integrably singular where the orbit lingers near the fold. This is the arcsine law of a harmonic oscillator's position, which spends most of its time near the turning points, where it moves slowest; indeed `x = sin²(πy/2)` is the projection of uniform motion on a circle. A bin `[a, b]` carries probability `(2/π)[arcsin√b − arcsin√a]`. Replacing the time average by a space average (*ergodicity*) and substituting back to `y`:

    λ = ∫₀¹ ρ(x) ln|4(1 − 2x)| dx = ∫₀¹ ln|4 cos(πy)| dy = ln 4 − ln 2 = ln 2.

**Example 7.23** (the invariant density at r = 4). Histogram `10⁶` iterates, and evaluate the `y` integral by the midpoint rule.

```text
--- Example 7.23: the invariant density at r = 4
  bin          orbit     exact
  [0.0,0.1)   0.20602   0.20483
  [0.1,0.2)   0.09034   0.09033
  [0.2,0.3)   0.07373   0.07384
  ...
  [0.9,1.0)   0.20448   0.20483
largest deviation over all bins: 1.2e-03
integral of rho ln|f'| (midpoint, 1e6 points) = 0.693148
```

Each end bin holds about 20% of the iterates. The middle bins hold 6–9%; the smallest, `[0.4, 0.5)`, holds 6.4%. The largest deviation, `1.2×10⁻³`, is sampling noise from a correlated sequence. The midpoint rule reaches `ln 2` to `10⁻⁶` despite the logarithmic singularity at `y = ½`.

#### Chaos and Windows Across the Range

Between `r_∞` and `4`, chaos and windows are intertwined. Jakobson (1981) proved that parameters with a chaotic attractor carrying such a density form a set of positive measure. It was later proved that windows are dense, so every interval of `r` contains one.

**Example 7.24** (how much of the chaotic range is chaotic). Count positive `λ` on a grid from `3.570` to `4.000`.

```text
--- Example 7.24: how much of the chaotic range is chaotic
r in [3.570, 4.000], step 0.001: 387 of 431 values have lambda > 0
largest lambda on the grid: 0.6931 at r = 4.000
```

About 90% of the grid is chaotic, and the rest falls in windows. A finer grid reveals narrower windows, but the chaotic fraction does not vanish. The largest exponent on the grid occurs at `r = 4`.

#### Exercises

**Exercise 7.16.** Prove `λ = ln 2` at `r = 4` from `ρ(x)`.

<details><summary>Answer</summary>

Put `x = sin²(πy/2)`. Then `dx = π√(x(1 − x)) dy`, so `ρ dx = dy`, and `1 − 2x = cos πy`. This gives `λ = ln 4 + ∫₀¹ ln|cos πy| dy = 2 ln 2 − ln 2`, using `∫₀^π ln|cos t| dt = −π ln 2`.

</details>

**Exercise 7.17.** At `r = 4`, record the symbol `0` if `x < ½` and `1` otherwise. Argue that the entropy rate is one bit per step.

<details><summary>Answer</summary>

In the tent coordinate the symbol is the leading binary digit of `y`, up to complementation, and each step exposes the next digit. For almost every `y` the digits behave like fair coin flips, so the rate is `ln 2` nats, one bit, per step. That equals `λ`, as Pesin's identity requires. The program checks `λ/ln 2 = 1` to `3×10⁻³`. The course's `logistic_entropy_rate` measures this in Chapter 9.

</details>

### 7.4.3 Floating Point and Shadowing

A positive `λ` amplifies every error, including the rounding error made at each step. What, then, does a computed chaotic orbit tell us?

#### The Tent Map Collapses

Every double in `(0, 1)` is a dyadic rational `m/2ᴷ` with `m` odd. In binary, `2y` and `2 − 2y` are exact, and each turns a denominator `2ᴷ` into `2^{K−1}`. After `K − 1` steps the orbit reaches `½`. Then `T(½) = 1` and `T(1) = 0`, a fixed point. Every orbit dies in `K + 1` steps, because the shift runs out of bits and exact arithmetic never creates new ones. Picture a tape with 53 digits written on it, fed through a reader that discards the front digit each step and appends a zero at the back: after enough steps the tape is blank. The finite significand of [§1.1.1](01-floating-point.md#111-representing-real-numbers) is that tape.

**Example 7.25** (the tent map dies in floating point). Find `K` for `x₀ = 0.31415926` and count the steps.

```text
--- Example 7.25: the tent map dies in floating point
x0 = 0.31415926 = (odd integer) / 2^54
tent map orbit reaches 0 after 55 steps (prediction K + 1 = 55)
```

`x₀` lies in `[¼, ½)`, so its 53 significant bits run from `2⁻²` to `2⁻⁵⁴`, and the last is set. The orbit dies in exactly 55 steps. The theory companion's "after ~53 steps" is the same argument without the bookkeeping. This computed orbit has `λ = −∞`.

#### Why the Logistic Map Survives

`4x(1 − x)` is not exact in binary. Each step rounds, which injects a fresh perturbation of relative size `u ≈ 10⁻¹⁶`. The orbit loses one bit to stretching and gains one from rounding, so it never collapses. It is a *pseudo-orbit*, though: after about `ln(1/u)/λ ≈ 53` steps it has nothing to do with the true orbit of `x₀`. The *shadowing lemma* says that, for uniformly hyperbolic systems, a pseudo-orbit stays close to some true orbit with a nearby initial condition. The logistic map is not uniformly hyperbolic, since `f′(½) = 0`. Hammel, Yorke and Grebogi (1987) nevertheless showed, with a computer-assisted argument, that long computed logistic orbits are shadowed by true ones. Statistics such as `λ` belong to typical true orbits, so they come out right.

Shadowing is backward error analysis applied to a trajectory. In [§2.1.2](02-linear-algebra.md#212-growth-factor-and-backward-stability) a computed solution of `Ax = b` was the exact solution of a nearby system; in [§3.4](03-ode-integrators.md#34-backward-error-analysis-and-shadow-hamiltonians) a Verlet trajectory was the exact trajectory of a nearby Hamiltonian. Here the computed orbit is close to an exact orbit from a nearby initial condition. The forward error is hopeless, the backward error is tiny.

**Example 7.26** (twin orbits at r = 4: wrong trajectories, right statistics). Start two orbits `10⁻¹²` apart.

```text
--- Example 7.26: twin orbits at r = 4: wrong trajectories, right statistics
  n    |x_n - y_n|
   0   1.00e-12
  10   4.31e-10
  20   1.38e-07
  30   1.52e-04
  40   4.08e-01
  50   2.37e-01
  60   7.20e-02
separation first exceeds 0.1 at n = 37 (log2(0.1/1e-12) = 36.5)
lambda from x: 0.693146   from y: 0.693145   ln 2: 0.693147
```

The separation doubles each step on average and passes `0.1` at `n = 37`, against `log₂(10¹¹) = 36.5`. After that the two orbits are unrelated. Yet both give `λ` within `2×10⁻⁶` of `ln 2`. Rounding acts like this offset, starting from `10⁻¹⁶`. The lesson carries over to the Lorenz flow of [Chapter 8](08-lorenz.md) and to molecular dynamics. Beyond the horizon `ln(1/u)/λ`, trust statistics and invariants, not individual trajectories.

The chapter's three results now fit together: cycles and their multipliers, the universal scaling of the cascade, and the exponent that measures chaos. [Chapter 8](08-lorenz.md) carries them to a flow in three dimensions, where one exponent becomes a spectrum of three.

#### Exercises

**Exercise 7.18.** Make the tent map survive with slope `s = 1.999`, using `T_s(y) = s · min(y, 1 − y)`. What is its `λ`?

<details><summary>Answer</summary>

`λ = ln 1.999 = 0.692647`. Multiplying by `1.999` is inexact, so rounding supplies new bits, and the orbit is still alive after `10⁶` steps. Exact dyadic arithmetic always collapses. The fix is to stop the representation from being dyadic.

</details>

**Exercise 7.19.** At `r = 4`, how many steps does it take a rounding error of `10⁻¹⁶` to reach order one?

<details><summary>Answer</summary>

`ln(10¹⁶)/ln 2 = 53.2` steps, consistent with Example 7.26.

</details>

## Further reading

- R. M. May, *Simple mathematical models with very complicated dynamics*, Nature, 1976.
- M. J. Feigenbaum, *Quantitative universality for a class of nonlinear transformations*, Journal of Statistical Physics, 1978.
- M. J. Feigenbaum, *The universal metric properties of nonlinear transformations*, Journal of Statistical Physics, 1979.
- T.-Y. Li and J. A. Yorke, *Period three implies chaos*, American Mathematical Monthly, 1975.
- P. Collet and J.-P. Eckmann, *Iterated Maps on the Interval as Dynamical Systems*, Birkhäuser, 1980.
- O. E. Lanford III, *A computer-assisted proof of the Feigenbaum conjectures*, Bulletin of the American Mathematical Society, 1982.
- M. V. Jakobson, *Absolutely continuous invariant measures for one-parameter families of one-dimensional maps*, Communications in Mathematical Physics, 1981.
- S. M. Hammel, J. A. Yorke and C. Grebogi, *Do numerical orbits of chaotic dynamical processes represent true orbits?*, Journal of Complexity, 1987.
- G. Benettin, L. Galgani, A. Giorgilli and J.-M. Strelcyn, *Lyapunov characteristic exponents for smooth dynamical systems and for Hamiltonian systems; a method for computing all of them*, Meccanica, 1980.
- S. H. Strogatz, *Nonlinear Dynamics and Chaos*, 2nd ed., Westview Press, 2015.
- E. Ott, *Chaos in Dynamical Systems*, 2nd ed., Cambridge University Press, 2002.
