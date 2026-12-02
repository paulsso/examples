# Chapter 3 — ODE Integrators: Order, Symplecticity, Shadow Hamiltonians

Almost every simulation in this book advances a state in time: a pendulum
in [Chapter 5](05-pendulum.md), predator and prey populations in
[Chapter 6](06-coupled-systems.md), the Lorenz attractor in
[Chapter 8](08-lorenz.md). Each one rests on an *integrator*, a rule that
turns the differential equation `y′ = f(y)` into a map `y_{n+1} = Φ_h(y_n)`
with time step `h`. The course's own Chapter 3 experiment is a single
table. On the harmonic oscillator, after 100 periods at `h = 0.02`, explicit
Euler multiplies the energy by about 2.9×10⁵. RK4 loses a fraction
2.8×10⁻⁸ of it. Velocity Verlet, a method of lower order than RK4, never
errs by more than 1.0×10⁻⁴ and does not drift at all.

This chapter explains all three numbers exactly. The tools are the
*order* of a method (how its error scales with `h`), the *amplification
factor* (what one step does to a linear oscillation), *symplecticity*
(Hamiltonian flows preserve phase-space area), and *backward error
analysis*, which shows that Verlet solves a slightly different
Hamiltonian problem exactly. That modified problem has a conserved energy,
the *shadow Hamiltonian*, and its existence is why molecular dynamics and
planetary codes run symplectic methods for billions of steps.

The chapter continues two threads from [Chapter 1](01-floating-point.md).
Explicit Euler is the forward difference of
[§1.3.1](01-floating-point.md#131-truncation-error-and-order) read
backwards: instead of estimating `y′` from two known values of `y`, it uses
the known `y′ = f(y)` to produce the next value. Its error is therefore a
truncation error in exactly the sense of that section, and its order is
measured with the same halving test. What is new is accumulation: an
integrator applies its rule thousands or billions of times, each step
starting from the slightly wrong output of the one before. How errors
pile up over many steps, and when they cancel instead, is the real
subject of the chapter.

Picture three pendulum clocks. Euler's swings a little wider at every
tick; RK4's a little narrower, too slowly to notice in a day but
certainly in a year; Verlet's ticks very slightly fast, but its swing
never changes. The chapter turns each picture into a formula.

After this chapter you can measure the order of an integrator, predict
its long-time energy error, test whether a map is symplectic, and compute
the shadow Hamiltonian of a splitting method. The stability analysis
reuses the eigenvalues of [Chapter 2](02-linear-algebra.md), the
oscillator test returns mode by mode in [Chapter 4](04-normal-modes.md),
and the error-growth argument becomes the Lyapunov exponent of
[Chapter 8](08-lorenz.md).

## 3.1 One-Step Methods and Their Errors

An integrator makes two kinds of error. One is committed in a single step;
the other accumulates over the whole run. This sub chapter defines both,
shows how they are related, and measures them for the five methods used
throughout the chapter.

### 3.1.1 The One-Step Map and Its Local Error

The exact solution of an autonomous ODE defines a map of its own, and an
integrator is judged by how closely its map imitates that one.

#### Flows, Steps, and the Integrator Interface

Write the ODE as `y′ = f(y)` with `y ∈ ℝᵈ`. The *flow* `φ_t` maps an
initial condition `y(0)` to the solution `y(t)`. Flows compose,
`φ_t ∘ φ_s = φ_{t+s}`, so advancing by `h` repeatedly is exact. A *one-step
method* replaces `φ_h` by a computable map `Φ_h`. The simplest is
*explicit Euler*, which follows the tangent line:

    Φ_h(y) = y + h f(y).

The flow is the ideal against which every method is measured, and the
composition rule says why it is a useful ideal. If we could evaluate `φ_h`
exactly, a thousand steps of length `h` would land exactly where one step
of length `1000h` lands: chopping time into pieces would cost nothing.
Every error in this chapter therefore comes from a single source, the
difference between `Φ_h` and `φ_h` within one step, and from how later
steps transport that difference.

Euler's rule is the simplest possible guess at `φ_h`. Picture a hiker in
fog who can read only the slope under her feet: she reads it, walks a
fixed distance that way, and repeats. On a curved path she drifts to the
outside of every bend, because she always follows the direction that was
right at the *start* of the leg. The better methods are cleverer ways of
choosing each leg's direction.

Every method has the same signature: take a state and a step, overwrite
the state. The example program `ch03.c` wraps that function pointer in a
small struct:

```c
struct Integrator {
    const char *name;
    int order;        /* global order p: local error O(h^(p+1)) */
    int symplectic;
    void (*step)(const System *s, double *y, double h);
};
static const Integrator *const ALL[] = { &EULER, &SYMPEULER, &VERLET, &RK4, &YOSHIDA4 };
```

A `System` holds the vector field. Every system here is Hamiltonian and
*separable*, `H(q, p) = T(p) + U(q)`, so Hamilton's equations read
`q′ = ∂T/∂p`, `p′ = −∂U/∂q` for the state `y = (q, p)`. One loop can then
ask the same question of all five integrators.

The *local error* of a method at `y` is `‖Φ_h(y) − φ_h(y)‖`, the
distance after one step from the same starting point. It measures how
well the map imitates the flow, before any accumulation.

The local error is the truncation error of
[§1.3.1](01-floating-point.md#131-truncation-error-and-order) in a new
setting. Write Euler's rule as `(y_{n+1} − y_n)/h = f(y_n)`: the left side
is the forward difference `D₊`, which differs from `y′` by
`(h/2)y″ + O(h²)`. Multiplying by `h` gives a one-step error of
`(h²/2)y″`, as the next example finds; the extra power of `h` appears
because an integrator multiplies by `h` where a difference formula
divides.

**Example 3.1** (Euler's local error on y′ = y). Take `y′ = y`, `y(0) = 1`.
The exact flow gives `e^h = 1 + h + h²/2 + h³/6 + …` and Euler gives `1 + h`,
so the local error is

    e^h − (1 + h) = (h²/2)(1 + h/3 + h²/12 + …).

The ratio of the error to `h²/2` should approach 1 like `1 + h/3`:

```text
--- Example 3.1: Euler's local error on y' = y
h = 1e-01  local error 5.1709e-03  ratio to h^2/2: 1.0342  (1 + h/3 = 1.0333)
h = 1e-02  local error 5.0167e-05  ratio to h^2/2: 1.0033  (1 + h/3 = 1.0033)
h = 1e-03  local error 5.0017e-07  ratio to h^2/2: 1.0003  (1 + h/3 = 1.0003)
```

Each tenfold reduction of `h` cuts the local error a hundredfold. The
leftover in the ratio at `h = 0.1` (1.0342 against 1.0333) is the `h²/12`
term.

#### Consistency and Order

A method has *order p* if its local error is `O(h^{p+1})`. The Taylor
expansion of the exact flow is

    φ_h(y) = y + h f + (h²/2) f′f + O(h³),

where `f′` is the Jacobian of `f`. The second-order term comes from the
chain rule. Since `y′ = f(y)`, differentiating once more gives
`y″ = f′(y) y′ = f′f`: the acceleration of the solution is the rate at which
the vector field changes, `f′`, times the velocity with which the solution
moves through it, `f`. Euler matches the first two terms, so
its local error is `(h²/2) f′f + O(h³)` and its order is 1. A method with
`p ≥ 1` is *consistent*. Why `p`, not `p + 1`, is called the order is the
subject of the next section.

Consistency is the minimum: a method that fails to match even the term
`h f` approximates a different differential equation and does not
converge to the right solution however small the step. Matching more
terms needs more information about `f`, which an explicit method gathers
by evaluating `f` at several trial points per step; that is where RK4's
four evaluations go.

The five methods of this chapter are explicit Euler (order 1);
*symplectic Euler*, which updates `p` first and then uses the new `p` to
update `q` (order 1); *velocity Verlet* (order 2); classical Runge–Kutta
*RK4* (order 4); and *Yoshida-4*, a fourth-order composition of Verlet
steps (Section 3.3). Their main properties, each established later in the
chapter, are worth seeing side by side from the start:

| Method | Order | Force evaluations per step | Symplectic | Symmetric |
|---|---|---|---|---|
| explicit Euler | 1 | 1 | no | no |
| symplectic Euler | 1 | 1 | yes | no |
| velocity Verlet | 2 | 1 (end force reused) | yes | yes |
| RK4 | 4 | 4 | no | no |
| Yoshida-4 | 4 | 3 | yes | yes |

Order and cost are the two columns a textbook on general ODE solvers would
print. The last two columns are the subject of Sections 3.3 and 3.4, and
they will turn out to decide the long-time behaviour more than order does.

**Example 3.2** (Local error order on the pendulum). The pendulum
`H = p²/2 + 1 − cos q` has no elementary solution, so the exact one-step
result comes from RK4 with 2000 substeps. The measured order is
`log₂(err(h)/err(h/2))` for `h = 0.1`:

```text
--- Example 3.2: Local error order on the pendulum
local (one-step) error order from (1, 0.5), h = 0.1 and 0.05:
  explicit Euler    local order 2.00 (theory 2)
  symplectic Euler  local order 1.99 (theory 2)
  velocity Verlet   local order 2.95 (theory 3)
  RK4               local order 5.01 (theory 5)
  Yoshida-4         local order 4.94 (theory 5)
  Yoshida-4 from the special point (1, 0): local order 5.66
```

The last line is a trap. At `(1, 0)` the pendulum is at a turning point
and the time-reversal symmetry of Yoshida-4 (Section 3.3.2) makes the `q`
component of its `h⁵` error term vanish. The remaining `h⁵` part is small,
the `h⁶` term dominates at these step sizes, and the measurement comes out
between 5 and 6. Test convergence orders from generic points.

This is the lesson of Example 1.12 and Exercise 1.9 in
[§1.3.1](01-floating-point.md#measuring-the-order) in a sharper form.
There the next term in the error expansion nudged the observed order of
the forward difference above 1 at large `h`. Here the leading term itself
is accidentally small, so the next term takes over and the measurement
reports an order the method does not have. The observed order is an
asymptotic statement about the leading term, and it can only be read off
where that term dominates.

#### Exercises

**Exercise 3.1.** Compute the local error of Euler on `y′ = y` at
`h = 0.1` exactly and explain why it is not `h²/2 = 5×10⁻³`.

<details><summary>Answer</summary>

`e^{0.1} − 1.1 = 5.1709×10⁻³`. The local error is
`(h²/2)(1 + h/3 + …)`, and `h/3 = 0.033` adds 3.4% at this step size.

</details>

**Exercise 3.2.** Show that velocity Verlet has local error `O(h³)` for
`q″ = −U′(q)`. Write one step as `p_{1/2} = p − (h/2)U′(q)`,
`q₁ = q + h p_{1/2}`, `p₁ = p_{1/2} − (h/2)U′(q₁)` and expand in `h`.

<details><summary>Answer</summary>

`q₁ = q + hp − (h²/2)U′(q)`, which equals the Taylor series of `q(h)` to
`O(h³)`. For `p₁`, `U′(q₁) = U′(q) + h p U″(q) + O(h²)`, so
`p₁ = p − hU′(q) − (h²/2) p U″(q) + O(h³)`. The exact series is
`p(h) = p − hU′ − (h²/2) U″ p + O(h³)`. Both components agree through
`h²`, so the local error is `O(h³)` and the order is 2.

</details>

**Exercise 3.3.** In Example 3.2, which component of the Yoshida-4 error
should scale as `h⁶` at the turning point `(1, 0)`, and which as `h⁵`?
Measure both with `h = 0.025` and `0.0125`.

<details><summary>Answer</summary>

Reversibility gives `ρC(ρy) = −C(y)` for the leading coefficient `C`,
where `ρ(q, p) = (q, −p)`. At `p = 0`, `ρy = y`, so the `q` component of
`C` must vanish. The measured orders are 6.02 for `q` and 5.00 for `p`.

</details>

### 3.1.2 From Local to Global Error

The error that matters is the one after all `N = T/h` steps, with each
local error carried forward by the flow.

#### Lady Windermere's Fan

The global error `E_n = y_n − y(t_n)` changes in two ways per step. The
step commits a new local error `ℓ_n = O(h^{p+1})`, and the error already
present is transported by the flow. Two nearby solutions separate at most
like `e^{Lt}`, where `L` is a Lipschitz constant of `f`
(`‖f(y) − f(z)‖ ≤ L‖y − z‖`). Each local error starts its own solution
curve, and the curves fan out toward the final time. Hairer, Nørsett and
Wanner (1993) call this picture "Lady Windermere's fan". Summing the
transported errors,

    ‖E_N‖ ≤ Σ_{n=1}^{N} e^{L(T − t_n)} ‖ℓ_n‖ ≤ C h^{p+1} Σ_n e^{L(T − t_n)}
          ≈ C h^{p+1} (1/h) ∫₀ᵀ e^{L(T − t)} dt = C (e^{LT} − 1) hᵖ / L.

The second line turns a sum into an integral. The terms
`e^{L(T − t_n)}` are samples of a smooth function of time at spacing `h`,
so `h` times their sum is a Riemann sum for `∫₀ᵀ e^{L(T − t)} dt`. Dividing
by `h` to recover the plain sum is where one power of `h` disappears.

In financial terms, each local error is a deposit on which the flow pays
compound interest at rate `L` until the final time.

Two lessons follow. First, summing `N = T/h` terms loses one power of
`h`: local error `O(h^{p+1})` becomes global error `O(hᵖ)`, which is why
`p` is called the order. This is the counting argument behind the
recursive-summation bound of
[§1.5.1](01-floating-point.md#recursive-summation), where `n` additions,
each with an error of at most `u` times the partial sum, gave a total
bound proportional to `n`. Second, `e^{LT}` makes any such generic bound
useless over long times. For a chaotic system ([Chapter 8](08-lorenz.md))
the exponential growth is not an artefact of the estimate: typical errors
really do grow exponentially, at a rate set by the largest Lyapunov
exponent, so no bound of this kind can do much better.

The bound also treats every transported error as growing at the worst
rate and adding with the same sign. The oscillator's flow does not
amplify errors at all; it rotates them, and whether they then add or
cancel depends on their direction, which the Lipschitz constant cannot
see. Sections 3.2 to 3.4 are needed for exactly this reason.

**Example 3.3** (Euler's global error on y′ = y at T = 1). After `N = 1/h`
steps Euler gives `(1 + h)^{1/h}`, against the exact `e`. Expanding
`ln(1 + h)/h = 1 − h/2 + h²/3 − …` and exponentiating,

    e − (1 + h)^{1/h} = (e h/2)(1 − 11h/12 + O(h²)).

The global error is `O(h)`, one order below the `O(h²)` local error of
Example 3.1. Here `L = 1` and `C = max|y″|/2 = e/2`, so the bound is
`(e − 1)(e/2)h`:

```text
--- Example 3.3: Euler's global error on y' = y at T = 1
h = 1e-01  global error 1.2454e-01  ratio to e*h/2: 0.9163  bound (e-1)(e/2)h = 2.3354e-01
h = 1e-02  global error 1.3468e-02  ratio to e*h/2: 0.9909  bound (e-1)(e/2)h = 2.3354e-02
h = 1e-03  global error 1.3579e-03  ratio to e*h/2: 0.9991  bound (e-1)(e/2)h = 2.3354e-03
```

The bound holds and is pessimistic by less than a factor of two. The
ratio column follows `1 − 11h/12 + 7h²/8 + O(h³)`: the two terms give
0.9171 at `h = 0.1` against the measured 0.9163, the rest being the `h³`
term, and agree to six digits at `h = 0.01`.

#### Measuring the Global Order

To measure `p`, integrate to a fixed time with `h`, `h/2` and `h/4`, and
take `log₂(E(h/2)/E(h/4))`, from the pair closest to the asymptotic
regime. The reference must be far more accurate than the smallest error.

This is the halving test of
[§1.3.1](01-floating-point.md#measuring-the-order), applied to a whole
trajectory, with the same two limits: higher-order terms distort the
ratio at large `h`, and accumulated rounding takes over at small `h`. As
in [§1.3.2](01-floating-point.md#cancelling-the-leading-error-term), a
known error form `E(h) ≈ Chᵖ` can also be exploited: combining runs at
`h` and `h/2` cancels the leading term, the idea behind the
Bulirsch–Stoer method mentioned there.

**Example 3.4** (Global order on the pendulum). Pendulum from
`(θ₀, p₀) = (1, 0)` to `t = 10`. The reference is RK4 with 2×10⁵ steps.
By the fourth-order scaling below its truncation error is under 10⁻¹⁸,
so roundoff, near 10⁻¹³, is all that remains of it:

```text
--- Example 3.4: Global order on the pendulum
global error at t = 10 (pendulum, theta0 = 1), h = 0.1, 0.05, 0.025:
  explicit Euler    errors 6.53e-01 2.98e-01 1.41e-01   measured order 1.08 (nominal 1)
  symplectic Euler  errors 2.81e-03 1.16e-03 5.43e-04   measured order 1.10 (nominal 1)
  velocity Verlet   errors 3.10e-03 7.75e-04 1.94e-04   measured order 2.00 (nominal 2)
  RK4               errors 4.52e-06 2.91e-07 1.85e-08   measured order 3.98 (nominal 4)
  Yoshida-4         errors 3.33e-05 2.08e-06 1.30e-07   measured order 4.00 (nominal 4)
```

Every method shows its nominal order to within 0.1, but equal orders do
not mean equal errors. Symplectic Euler is about 250 times more accurate
than explicit Euler at the same cost, and RK4 beats Yoshida-4 by a factor
of 7. Order says how fast the error falls, not the constant in front, and
not what happens over much longer times.

On a log–log plot of error against `h` each method is nearly a straight
line: the order is its slope, the error constant its height. Methods of
equal order are parallel lines, a constant factor apart; a steeper line
wins once `h` is small enough, however high it starts.

#### Exercises

**Exercise 3.4.** Derive the expansion `e − (1 + h)^{1/h} = (eh/2)(1 − 11h/12 + O(h²))`
used in Example 3.3.

<details><summary>Answer</summary>

Let `x = ln(1 + h)/h − 1 = −h/2 + h²/3 − O(h³)`. Then
`(1 + h)^{1/h} = e·eˣ` and `1 − eˣ = −x − x²/2 − … = h/2 − h²/3 − h²/8 + O(h³) = h/2 − 11h²/24 + O(h³)`.
Multiply by `e` and factor out `eh/2`.

</details>

**Exercise 3.5.** On the Lorenz attractor the largest Lyapunov exponent is
about 0.9. By what factor can a local error made at `t = 0` be amplified
by `t = 30`? What does this mean for a "converged" Lorenz trajectory?

<details><summary>Answer</summary>

`e^{0.9·30} = e^{27} ≈ 5.3×10¹¹`. Even a roundoff-level error of 10⁻¹⁶
grows to about 5×10⁻⁵, and by `t ≈ 45` it reaches the size of the
attractor.
A single trajectory cannot converge in `h` beyond that horizon. Only
statistical quantities, such as the Lyapunov exponent itself, can
([Chapter 8](08-lorenz.md)).

</details>

**Exercise 3.6.** Symplectic Euler measures order 1.10 rather than 1.00
in Example 3.4. Run the same test with `h = 0.025, 0.0125, 0.00625`.
What do you expect, and why is the first measurement off?

<details><summary>Hint</summary>

The error is `C₁h + C₂h² + …` with a small `C₁`, so `C₂h²` still
matters at `h = 0.05`. With smaller `h` the measured order moves toward 1.

</details>

## 3.2 Linear Stability and the Oscillator Test

The global-error bound cannot say whether an energy error grows or stays
bounded. For linear problems one step is multiplication by a number or a
matrix, whose powers are exact. This sub chapter derives the course's
Euler and RK4 energy errors to all printed digits.
Where the bound gives only a worst-case growth rate, the linear analysis
gives the actual rate per step, with its sign. The tool is the eigenvalue
analysis of [Chapter 2](02-linear-algebra.md).

### 3.2.1 The Amplification Factor

On a linear equation every Runge–Kutta method reduces to a polynomial.

#### The Test Equation y′ = λy

*Dahlquist's test equation* is `y′ = λy` with complex `λ`. Its exact flow
multiplies by `e^{hλ}` per step. Any explicit Runge–Kutta method with `s`
stages multiplies by a polynomial `R(z)` of degree `s` in `z = hλ`, the
*stability function* or *amplification factor*. A method of order `p`
reproduces the Taylor series of `e^z` through `zᵖ`:

    explicit Euler:  R(z) = 1 + z,
    RK4:             R(z) = 1 + z + z²/2 + z³/6 + z⁴/24.

To see where the polynomial comes from, apply Euler and then the next
simplest Runge–Kutta step to
`y′ = λy`. Euler gives `y + hλy = (1 + z)y`. The midpoint method takes a
half step to `y + (z/2)y`, evaluates the slope there, `λ(1 + z/2)y`, and
takes the full step with it: `y + z(1 + z/2)y = (1 + z + z²/2)y`. Each stage
multiplies by `z` once more, so a method with `s` stages produces a
polynomial of degree `s`, and its coefficients are fixed by the method
alone, not by `λ` or `h`.

The test equation is less special than it looks. A linear system
`y′ = Ay` with diagonalizable `A` splits, in its eigenvector basis (as in
[§2.3.1](02-linear-algebra.md#exact-eigenpairs)), into scalar equations
`cₖ′ = λₖcₖ`. A Runge–Kutta step, built from sums and products with `A`,
respects that basis and multiplies each component by `R(hλₖ)`. Near any
state a nonlinear system behaves like its linearization, with `λₖ` the
eigenvalues of `f′`. So `y′ = λy` stands for every mode of every system.

After `n` steps `y_n = R(z)ⁿ y₀`. The numerical solution stays bounded
exactly when `|R(z)| ≤ 1`, and the set of such `z` is the *stability
region*. A method is stable for a decaying mode (`Re λ < 0`) only if `hλ`
lies inside it, which limits `h` for stiff problems.

As in power iteration
([§2.3.2](02-linear-algebra.md#power-iteration)), the mode with the
largest `|R(hλₖ)|` comes to dominate, whether or not it matters
physically. A system is *stiff* when a very fast decaying mode, gone
almost at once in the exact solution, still forces `h|λ|` into the
stability region for the whole run. The heat equation on a grid is the
standard case: the extreme eigenvalue of the second difference
([§1.3.2](01-floating-point.md#the-second-difference-and-the-lattice))
grows like the inverse square of the grid spacing, so the time step must
shrink like the square of the spacing.

**Example 3.5** (Stability boundaries of Euler and RK4). Along the
negative real axis, Euler is stable for `|1 + z| ≤ 1`, so `h|λ| ≤ 2`. For
RK4, `R(x) = 1` gives `x(1 + x/2 + x²/6 + x³/24) = 0`. The real root of the
cubic sets the boundary. On the imaginary axis (next topic)
`|R(iy)|² = 1 − y⁶/72 + y⁸/576`, which equals 1 at `y² = 8`. The program
finds the boundaries by bisection on `|R| = 1` and compares with Newton's
method on the cubic and with `2√2`:

```text
--- Example 3.5: Stability boundaries of Euler and RK4
explicit Euler, real axis:   stable for h|lambda| <= 2.000000
RK4, real axis:              stable for h|lambda| <= 2.785294  (cubic root 2.785294)
RK4, imaginary axis:         stable for h|omega|  <= 2.828427  (2 sqrt 2 = 2.828427)
explicit Euler, imaginary axis: |R(ih)| = sqrt(1 + h^2) > 1 for every h > 0
```

The last line is the key fact for oscillators. Euler's stability region is
the disc `|1 + z| ≤ 1`, which touches the imaginary axis only at `z = 0`.
No step is small enough to make Euler stable for an undamped oscillation.

#### The Oscillator as y′ = ±iy

The oscillator `q′ = p`, `p′ = −q` is a two-dimensional linear system with
matrix `A = [[0, 1], [−1, 0]]`. Its eigenvalues are `λ = ±i`, as in the
eigenproblems of [Chapter 2](02-linear-algebra.md). In the complex
variable `w = q + ip` the system becomes a single equation,
`w′ = p − iq = −iw`. A Runge–Kutta method commutes with this linear change
of variables, so one step gives `w ← R(−ih) w`. The energy is
`H = (q² + p²)/2 = |w|²/2`, so each step multiplies it by
`|R(−ih)|² = |R(ih)|²`. The two are equal because `R` has real
coefficients. For RK4, split `R(ih)` into real and imaginary parts:

    Re R(ih) = 1 − h²/2 + h⁴/24,   Im R(ih) = h − h³/6.

Squaring and adding, the `h²` and `h⁴` terms cancel:

    (Re R)² = 1 − h² + h⁴/3 − h⁶/24 + h⁸/576,
    (Im R)² = h² − h⁴/3 + h⁶/36,
    |R(ih)|² = 1 − h⁶/72 + h⁸/576.

For Euler, `|1 + ih|² = 1 + h²`.

Both results have a picture in the complex plane. The exact step rotates
`w` by the angle `h`. Euler moves a distance `h|w|` along the tangent to
the circle through `w`, and by Pythagoras lands at distance
`|w|√(1 + h²)`: a tangent step always lands outside the circle, which is
why no step is small enough for Euler. RK4's curvature terms make it
land just inside.

The cancellation in the RK4 formula is no accident, and seeing why tells
us at which power any method's energy error begins. Because `R` has real
coefficients, `|R(ih)|² = R(ih)R(−ih)`, which is unchanged when `h` is
replaced by `−h`: it is an *even* function of `h`, with no odd powers at
all. A method of order `p` has `R(z) = e^z + O(z^{p+1})`, and
`e^{ih}e^{−ih} = 1`, so `|R(ih)|² = 1 + O(h^{p+1})`. For RK4 the
deviation must be at least `O(h⁵)`, and since odd powers are absent it is
`O(h⁶)`. For Euler the same argument gives `O(h²)`. On the oscillator,
then, the energy error per step is of the same order as the local error
when `p + 1` is even, and one order smaller when `p + 1` is odd.

| Method | `R(z)` | `\|R(ih)\|²` | energy after `n` steps |
|---|---|---|---|
| explicit Euler | `1 + z` | `1 + h²` | `(1 + h²)ⁿ`, exponential growth |
| RK4 | `1 + z + z²/2 + z³/6 + z⁴/24` | `1 − h⁶/72 + h⁸/576` | slow monotone decay |

Neither has `|R(ih)| = 1`, so neither conserves the energy or any other
quadratic invariant. The deviation is set by the first power of `h` at
which `|R(ih)|²` differs from 1: `h²` for Euler, `h⁶` for RK4.

The amplification factor is the time-domain cousin of the modified
wavenumber of [§1.3.2](01-floating-point.md#the-modified-wavenumber):
the method replaces the exact multiplier `e^{−ih}` by `R(−ih)`, as `D₀`
replaced `ik` by `i sin(kh)/h`. Writing `R(ih) = |R(ih)| e^{iθ}`, the
modulus is an *amplitude* error, which changes the energy, and `θ − h` a
*phase* error. The table shows only the amplitude half.

**Example 3.6** (RK4's amplification factor on the imaginary axis). The
program evaluates `R(ih)` in complex arithmetic and compares with the
formulas:

```text
--- Example 3.6: RK4's amplification factor on the imaginary axis
h = 0.02  Re R = 0.9998000067  Im R = 0.0199986667  |R|^2 - 1 = -8.888446e-13  (-h^6/72 + h^8/576 = -8.888446e-13)
h = 0.50  Re R = 0.8776041667  Im R = 0.4791666667  |R|^2 - 1 = -2.102322e-04  (-h^6/72 + h^8/576 = -2.102322e-04)
```

At the course's step `h = 0.02` the energy shrinks by `8.9×10⁻¹³` per step.
It is tiny, but every step loses it in the same direction.

#### Exercises

**Exercise 3.7.** Derive `|R(ih)|² = 1 − h⁶/72 + h⁸/576` for RK4 by hand,
keeping every term of `(Re R)²`.

<details><summary>Answer</summary>

`(1 − h²/2 + h⁴/24)² = 1 − h² + h⁴/4 + h⁴/12 − h⁶/24 + h⁸/576`, and
`(h − h³/6)² = h² − h⁴/3 + h⁶/36`. The `h²` terms cancel,
`h⁴/4 + h⁴/12 − h⁴/3 = 0`, and `h⁶(1/36 − 1/24) = −h⁶/72`.

</details>

**Exercise 3.8.** Implicit Euler, `y_{n+1} = y_n + h f(y_{n+1})`, has
`R(z) = 1/(1 − z)`. Compute `|R(ih)|²` and the energy factor after the
course's 31,415 steps at `h = 0.02`.

<details><summary>Answer</summary>

`|R(ih)|² = 1/(1 + h²)`, the reciprocal of explicit Euler's. After
31,415 steps the energy is multiplied by `(1.0004)^{−31415} = 3.497×10⁻⁶`.
The oscillation is damped away entirely: stable, but just as wrong.

</details>

**Exercise 3.9.** An oscillator with `ω = 10` is integrated with RK4. What
is the largest stable step? What happens to the energy just below it?

<details><summary>Answer</summary>

`hω ≤ 2√2`, so `h ≤ 0.2828`. Just below the limit the energy is stable
but decays fast, since `(hω)⁶/72` is no longer small.

</details>

### 3.2.2 Predicting the Course's Energy Errors

With `|R(ih)|²` in hand, the course's measured energies follow without
running anything. Verlet needs a different tool, because it is not a
Runge–Kutta method, but it is still linear on the oscillator.

#### Euler and RK4 Against the Prediction

The course's `demo_integrators()` in `main.c` starts at `(q, p) = (1, 0)`,
so `E₀ = 1/2`, and takes `n = (long)(100·2π/0.02) = 31415` steps. The
predicted relative energy errors are

    Euler: (1 + h²)ⁿ − 1,   RK4: (1 − h⁶/72 + h⁸/576)ⁿ − 1.

**Example 3.7** (The course's experiment and its prediction). The program
calls the course's own function, then integrates again through the
`Integrator` interface and compares with the formulas:

```text
--- Example 3.7: The course's experiment and its prediction
main.c, demo_integrators():
relative energy error after 100 periods (dt = 0.02):
  Euler  : 2.859e+05   (grows without bound)
  RK4    : 2.792e-08   (tiny, but drifts one way)
  Verlet : 1.000e-04   (worst-case; bounded FOREVER)
  [PASS] Euler's energy error exceeds 100%
  [PASS] RK4 conserves energy to < 1e-6
  [PASS] Verlet's energy error stays bounded < 1e-3
n = 31415 steps of h = 0.02:
  Euler: dE/E = 2.859248e+05, predicted (1+h^2)^n - 1          = 2.859248e+05
  RK4  : dE/E = -2.792305e-08, predicted (1-h^6/72+h^8/576)^n - 1 = -2.792305e-08
```

The agreement is to all seven printed digits: the course's 2.9×10⁵ is
`(1 + h²)ⁿ − 1` and its 2.8×10⁻⁸ is `1 − |R(ih)|²ⁿ`. RK4 *loses* energy
like a weakly damped oscillator, at a rate of about `h⁵/72` per unit
time. The loss never averages out, and Section 3.4 shows what it costs
over long runs.

The size of Euler's energy factor is easy to understand without a calculator.
For small `h`, `(1 + h²)ⁿ ≈ e^{nh²}`, and `nh` is the total time, 100
periods of `2π`. So the exponent is very nearly `nh² = 200πh = 4π`, and
the energy grows by about `e^{4π} ≈ 2.87×10⁵`. The small difference from the exact
`2.859×10⁵` comes from `ln(1 + h²)` being slightly less than `h²`. In
words, Euler's energy grows exponentially in time at a rate equal to the
step size itself. Halving the step halves the rate, but no step makes it
zero, and over a long enough run any rate is fatal. RK4's rate of loss,
`h⁵/72` per unit time, is smaller by many orders of magnitude, but it is
the same kind of thing: a fixed fractional change per unit time.

RK4's drift resembles the recursive summation of
[§1.5.1](01-floating-point.md#recursive-summation), where every rounding
within a binade had the same sign and the errors added linearly. Each
energy error is tiny, all have the same sign, and nothing cancels them.
Verlet, next, makes errors that cancel over each oscillation.

#### Verlet's Matrix Is a Rotation in Disguise

Velocity Verlet on the oscillator is also linear. One step, a half kick
`p ← p − (h/2)q`, a drift `q ← q + hp`, and a half kick, is the matrix
(acting on `(q, p)`)

    M = [[1 − h²/2,        h       ],
         [−h(1 − h²/4),  1 − h²/2 ]].

The first row is the drift `q + h(p − (h/2)q)`; the second subtracts
`(h/2)` times that new position from `p − (h/2)q`.

Verlet has no single amplification factor `R(z)`, but by
[Chapter 2](02-linear-algebra.md) the long-time behaviour of `Mⁿ` is
decided by the eigenvalues of `M`, the roots of
`λ² − (tr M)λ + det M = 0`. Only the trace and determinant are needed.

Its determinant is `(1 − h²/2)² + h²(1 − h²/4) = 1`, and its trace is
`2 − h²`. A 2×2 matrix with determinant 1 has eigenvalues `λ` and `1/λ`
with `λ + 1/λ = tr M`. The discriminant of the characteristic polynomial
is `(tr M)² − 4`, so there are only two cases. If `|tr M| < 2` the
eigenvalues are complex conjugates; their product is 1 and they have
equal modulus, so both lie on the
unit circle, `e^{±iθ}` with `cos θ = 1 − h²/2`. Powers of `M` then stay
bounded forever: the motion is a rotation in suitably stretched
coordinates, at a slightly wrong frequency. If `|tr M| > 2`, that is
`h > 2`, one eigenvalue exceeds 1 in modulus and Verlet blows up. Expanding
`cos θ = 1 − h²/2` gives `θ = h(1 + h²/24 + O(h⁴))`. The numerical
oscillator runs fast by a relative amount `h²/24`.

The unstable case is power iteration again. For `h > 2` the eigenvalues
are real, with product 1, so one of them exceeds 1 in modulus. Exactly as
in [§2.3.2](02-linear-algebra.md#power-iteration), repeated
multiplication by `M` amplifies the component along that eigenvector
until it dominates, and the state grows geometrically by `|λ|max` per
step. Below `h = 2` there is no dominant eigenvalue, since both have
modulus 1, and powers of `M` neither grow nor decay.

A genuine rotation, such as the plane rotation `[c s; −s c]` of
[§2.4.1](02-linear-algebra.md#one-plane-rotation), is orthogonal and
preserves the circle `q² + p²`. Verlet's `M` is not orthogonal (its
off-diagonal entries differ in size), but it has the eigenvalues of a
rotation by `θ`, and Section 3.4.1 shows the squeeze of the `q` axis that
turns it into one. In summary:

| Method on the oscillator | Eigenvalues of one step | Modulus | Long-time energy |
|---|---|---|---|
| explicit Euler | `1 ± ih` | `√(1 + h²) > 1` | grows exponentially |
| RK4 | `R(±ih)` | slightly below 1 | decays slowly, one way |
| velocity Verlet (`h < 2`) | `e^{±iθ}` | exactly 1 | bounded forever |

**Example 3.8** (Verlet's matrix is a rotation in disguise). At the course's
step:

```text
--- Example 3.8: Verlet's matrix is a rotation in disguise
h = 0.02: trace 1.9996000000, det 1.000000000000000, eigenvalues exp(+-i theta), theta = 0.0200003333
  frequency error theta/h - 1 = 1.666742e-05   (h^2/24 = 1.666667e-05)
  phase gained over 31415 steps: n(theta - h) = 0.010472 rad
  at h = 2.01: trace -2.0401, |lambda|max = 1.2213 (unstable); stable iff h < 2
```

Over the course's 100 periods Verlet runs ahead by 0.0105 rad. That is a
phase error, not an energy error. Section 3.4 identifies the quantity that
Verlet conserves exactly and derives the course's 1.000×10⁻⁴ from it.

#### Exercises

**Exercise 3.10.** At `h = 0.02`, after how many explicit Euler steps has
the oscillator's energy doubled? How many periods is that?

<details><summary>Answer</summary>

`n = ln 2 / ln(1 + h²) = 1733` steps, or 5.5 periods. The course's
100-period run doubles the energy about 18 times (`log₂ 2.86×10⁵ = 18.1`).

</details>

**Exercise 3.11.** RK4 is run on the oscillator at `h = 0.1`. After how
many steps has 1% of the energy been lost?

<details><summary>Answer</summary>

`n = ln 0.99 / ln(1 − h⁶/72 + h⁸/576) = 7.245×10⁵` steps, about 11,500
periods. That is a short run for molecular dynamics.

</details>

**Exercise 3.12.** Compute Verlet's phase error per period at `h = 0.1`.
Then confirm numerically that Verlet on the oscillator stays bounded at
`h = 1.99` and blows up at `h = 2.01`.

<details><summary>Answer</summary>

`2π(θ/h − 1) ≈ 2πh²/24 = 0.00262` rad per period. At `h = 2.01`,
`|λ|max = 1.2213`, so 200 steps amplify by about 10¹⁷.

</details>

## 3.3 Symplectic Integrators

Verlet's matrix had determinant exactly 1 and Euler's did not. That is
the defining property of methods built to respect Hamiltonian mechanics.

So far every argument has used the linearity of the oscillator: a matrix,
its eigenvalues, its powers. A pendulum or a planet gives no matrix to
diagonalize. This sub chapter finds the property that made Verlet's
eigenvalues sit on the unit circle and shows that it survives for
nonlinear problems, as a statement about the Jacobian of the step rather
than about the step itself.

### 3.3.1 Hamiltonian Flows Preserve Area

Hamiltonian flows have a geometric invariant, linear or not.

#### Symplectic Maps and Liouville's Theorem

Let `J = [[0, I], [−I, 0]]`, where `I` is the `d×d` identity for `d`
degrees of freedom. Hamilton's equations read `y′ = J∇H(y)` with
`y = (q, p)`. To check, write `∇H = (∂H/∂q, ∂H/∂p)`. Multiplying by `J`
moves the lower block up and the upper block down with a sign change,
giving `(∂H/∂p, −∂H/∂q)`, which are the familiar `q′` and `p′`. The matrix
`J` encodes the antisymmetric pairing of each position with its momentum,
and everything that follows uses only that pairing. A differentiable map
`Φ` is *symplectic* if its Jacobian
`DΦ` satisfies

    DΦᵀ J DΦ = J

at every point. The flow of any Hamiltonian is symplectic. Differentiate
`Ψ(t) = DφₜᵀJDφₜ` in time, using `(Dφₜ)′ = J∇²H Dφₜ`. Then
`Ψ′ = Dφₜᵀ(∇²HJᵀJ + JJ∇²H)Dφₜ = Dφₜᵀ(∇²H − ∇²H)Dφₜ = 0`, because
`JᵀJ = I` and `J² = −I`. So `Ψ` stays equal to `Ψ(0) = J`.

In one degree of freedom every 2×2 matrix `M` satisfies `MᵀJM = (det M)J`.
Symplecticity is then `det DΦ = 1`: the map preserves *area* in the
`(q, p)` plane. This is the discrete form of *Liouville's theorem*, which
says that Hamiltonian flow preserves phase-space volume. A method that
shrinks area acts like friction; one that expands it pumps in energy.

In fluid terms, the points of the `(q, p)` plane form an
*incompressible* fluid: a drop of dye can be drawn into a long filament,
but its area never changes. Euler replaces it by a gas that expands at
every step, RK4 by one very slightly compressed. A symplectic integrator
is a different incompressible flow, moving the dye along slightly wrong
paths.

For a 2×2 linear map the determinant is the product of the eigenvalues
(the companion of the trace identity used in
[§2.4.1](02-linear-algebra.md#eigenvectors-invariants-and-cost)), so
`det M = 1` forces `λ₁λ₂ = 1`: both on the unit circle, or one inside and
one outside. A symplectic map cannot shrink both directions at once, as
damping would require. That is why Verlet's stability analysis in
Section 3.2.2 had only two outcomes, bounded or exponentially growing.

Area preservation concerns a patch of initial conditions, not one
trajectory, and does not by itself conserve any orbit's energy. The link
between the two is the subject of Section 3.4.

**Example 3.9** (Area of a disc of initial conditions). Take 400 points on
a circle of radius 0.1 around `(1, 0)`, apply 100 oscillator steps of
`h = 0.1` to each, and measure the area of the image polygon with the
shoelace formula. A linear map multiplies every area by its determinant.
For Euler and RK4 on the oscillator, `det M = |R(ih)|²`, because the
matrix acts as complex multiplication by `R`:

```text
--- Example 3.9: Area of a disc of initial conditions
oscillator, polygon of 400 points on the circle |y - (1,0)| = 0.1, 100 steps of h = 0.1:
  explicit Euler    area ratio 2.7048138294   (det^n = 2.7048138294)
  RK4               area ratio 0.9999986128   (det^n = 0.9999986128)
  velocity Verlet   area ratio 1.0000000000   (det^n = 1.0000000000)
```

Euler inflates the disc by `1.01¹⁰⁰ = 2.70`. RK4 shrinks it by
`1.4×10⁻⁶`. Verlet maps it to an ellipse of exactly the same area.

#### Kick, Drift, and Their Compositions

For a separable `H = T(p) + U(q)`, split `H` into its two parts. The flow
of `U` alone has `q′ = 0`, `p′ = −∇U(q)`. Since `q` is frozen, it is
solved exactly by the *kick* `p ← p − h∇U(q)`. The flow of `T` alone is
the *drift* `q ← q + h∇T(p)`. Each is the exact flow of a Hamiltonian, so
each is symplectic. In one degree of freedom the kick's Jacobian is
`[[1, 0], [−hU″(q), 1]]`, with determinant 1. The Jacobian of a
composition is the product of Jacobians, so any composition of kicks and
drifts is symplectic too. In one degree of freedom this is the product
rule for determinants, `det(AB) = det A · det B`: a product of factors
equal to 1 equals 1.

The kick is the *impulse approximation* of introductory mechanics: a
bat changes the ball's momentum before the ball has time to move. The
drift is free flight. A splitting replaces smooth motion by coasts and
blows, each exact physics for a simpler universe, and approximates only
in the alternation. RK4 instead averages samples of the full vector
field; nothing in that average knows the field came from a Hamiltonian,
so nothing protects the area. The methods built from kicks and drifts
are:

- *symplectic Euler*: kick by `h`, then drift by `h`;
- *velocity Verlet*: kick by `h/2`, drift by `h`, kick by `h/2`;
- *Yoshida-4*: three Verlet steps of lengths `w₁h, w₀h, w₁h` (Section
  3.3.2).

In `ch03.c`:

```c
static void verlet_step(const System *s, double *y, double h)
{
    kick(s, y, h / 2);
    drift(s, y, h);
    kick(s, y, h / 2);
}
```

Consecutive half kicks use the same force, so Verlet costs one force
evaluation per step (merged, they give the *leapfrog* form); RK4 costs
four.

**Example 3.10** (Determinant of the one-step Jacobian on the pendulum).
The pendulum map is nonlinear, so the Jacobian varies with position. The
program estimates it by central differences with offsets `10⁻³` and
`5×10⁻⁴`, combined by Richardson extrapolation
([Chapter 1](01-floating-point.md)). For explicit Euler,
`q′ = q + hp`, `p′ = p − h sin q`, so `det = 1 + h² cos q`:

```text
--- Example 3.10: Determinant of the one-step Jacobian on the pendulum
det of the one-step Jacobian at (q,p) = (2, 0.3), h = 0.1:
  explicit Euler    det - 1 = -4.16e-03
  symplectic Euler  det - 1 = +1.91e-13   (symplectic)
  velocity Verlet   det - 1 = +4.42e-14   (symplectic)
  RK4               det - 1 = -6.22e-10
  Yoshida-4         det - 1 = +4.96e-13   (symplectic)
  (explicit Euler theory: h^2 cos q = -4.16e-03)
```

The three splittings give 1 to within the finite-difference error. That
error is the trade-off of
[§1.4](01-floating-point.md#14-roundoff-meets-truncation-the-optimal-step)
again: Richardson extrapolation has pushed the truncation error of the
differences far down, and what remains is rounding, the unit roundoff
divided by the offset. The residues of order 10⁻¹³ for the symplectic
methods are that floor, not a property of the methods. RK4
shrinks area by about 6×10⁻¹⁰ per step here. That is tiny, but like the
energy loss of Example 3.7 it does not average out. Its local error is
`O(h⁵)`, yet the area defect on the pendulum scales as `h⁶` (Exercise
3.15), just as `|R(ih)|² − 1 = −h⁶/72 + …` does on the oscillator: the
leading `h⁵` error term turns out to be area-preserving here.

#### Exercises

**Exercise 3.13.** Show that symplectic Euler on the oscillator is the map
`(q, p) ↦ ((1 − h²)q + hp, p − hq)`, that it has determinant 1, and that it
preserves `H̃ = ½(p² + q²) − (h/2)pq` exactly. Why is its energy error
`O(h)` but bounded? Find the maximum relative energy error from `(1, 0)`.

<details><summary>Answer</summary>

`M = [[1 − h², h], [−h, 1]]` has `det M = 1`. Check `MᵀQM = Q` for
`Q = [[1, −h/2], [−h/2, 1]]`. The invariant ellipse is tilted by `O(h)`,
so `H` oscillates with `O(h)` amplitude but cannot drift. On the ellipse
`H/H̃` ranges over `1/(1 ± h/2)`, so the maximum relative error is
`(h/2)/(1 − h/2) = 0.05263` at `h = 0.1`.

</details>

**Exercise 3.14.** Prove that `MᵀJM = (det M) J` for every 2×2 matrix `M`.

<details><summary>Answer</summary>

With `M = [[a, b], [c, d]]`, `JM = [[c, d], [−a, −b]]`, and
`Mᵀ(JM) = [[ac − ca, ad − cb], [bc − da, bd − db]] = (ad − bc)J`.

</details>

**Exercise 3.15.** RK4 commutes with linearization: one RK4 step of the
system plus its variational equation `J′ = Df(y)J` gives the exact
Jacobian of the RK4 map. Use this to measure how `det DΦ − 1` scales with
`h` for the pendulum at `(2, 0.3)`, with `h = 0.1, 0.05, 0.025`.

<details><summary>Answer</summary>

`det − 1 = −6.22×10⁻¹⁰, −1.08×10⁻¹¹, −1.78×10⁻¹³`, with measured orders
5.84 and 5.93, tending to 6. The area defect is one order smaller than the
`O(h⁵)` local error. It is always negative, so RK4 contracts phase space
slowly and steadily.

</details>

### 3.3.2 Building Higher Order by Composition

Verlet is only second order. Composing it with itself at cleverly chosen
step lengths raises the order and keeps the symplectic structure, because
symplectic maps form a group under composition.

#### Symmetry and Time Reversibility

A method is *symmetric* if `Φ_{−h} = Φ_h⁻¹`: stepping backward undoes
stepping forward. Verlet is symmetric. Running its three substeps with
`−h` in reverse order undoes them one by one. For a mechanical system this
is equivalent to *time reversibility*: if you flip the momentum, run `N`
steps, and flip again, you return to the start. Explicit Euler is not
symmetric, and neither is RK4.
Euler fails for the reason the foggy hiker of Section 3.1.1 drifts: on
the way back she would use the slope at the end of the outward leg, not
the start, so she does not retrace her path. Verlet uses the force half
at each end of the step, so both directions use the same information.

Symmetry has a structural consequence. Write a method as the exact flow
of a *modified vector field*, `Φ_h = exp(h f̃_h)`, with
`f̃_h = f + h f₂ + h² f₃ + …`. Symmetry demands
`Φ_{−h} = exp(−h f̃_{−h}) = Φ_h⁻¹ = exp(−h f̃_h)`, so `f̃_{−h} = f̃_h`: the
modified field contains only *even* powers of `h`. To see this term by
term, write out `f̃_{−h} = f − h f₂ + h² f₃ − h³ f₄ + …` and set it equal
to `f̃_h = f + h f₂ + h² f₃ + h³ f₄ + …`. The terms with even powers agree
automatically; each odd one must equal its own negative, so `f₂ = f₄ = … = 0`.
A symmetric method therefore always has even order: if its first error
term were at an odd power it would be forbidden, so the order jumps
straight to the next even number. Verlet's modified field is
`f + h² f₃ + h⁴ f₅ + …`, with no `h³` term. That is what makes the
composition below work.

The same mechanism appeared in
[§1.3.1](01-floating-point.md#the-central-difference). The central
difference is symmetric under `h → −h`, and its error expansion contained
only `h²`, `h⁴`, …, while the one-sided forward difference had every power.
In [§1.3.2](01-floating-point.md#cancelling-the-leading-error-term) that
evenness let one Richardson step gain two orders at once. Symmetric
integrators enjoy exactly the same bonus, and the next topic uses it in
the same way.

**Example 3.11** (Time reversibility of Verlet). Pendulum from `(2, 0)`:
1000 steps of `h = 0.05`, flip `p`, 1000 more steps, flip `p` again:

```text
--- Example 3.11: Time reversibility of Verlet
pendulum from (2, 0): 1000 steps of h = 0.05, flip p, 1000 more steps, flip p:
  explicit Euler    distance from the start 5.970e+01
  velocity Verlet   distance from the start < 1e-10 (roundoff)
  RK4               distance from the start 2.685e-06
```

Euler gains so much energy that the pendulum ends up rotating over the
top. RK4 misses by its accumulated error. Verlet retraces its path to
roundoff.

#### Yoshida's Triple Jump

Compose three steps of a symmetric second-order method `Φ`:
`Ψ_h = Φ_{w₁h} ∘ Φ_{w₀h} ∘ Φ_{w₁h}`. Each substep is
`exp(wh f + w³h³ f₃ + O(h⁵))`. Combine the three exponentials with the BCH
formula (Section 3.4.1). The leading terms simply add, because `f`
commutes with itself, and give `(2w₁ + w₀)hf + (2w₁³ + w₀³)h³f₃`.
Commutator terms first appear at `O(h⁴)`, but `Ψ` is again symmetric, so
every even power cancels. Consistency requires the substeps to add up to
one full step, and fourth order requires the `h³` term to vanish. Yoshida
(1990) therefore imposed

    2w₁ + w₀ = 1,    2w₁³ + w₀³ = 0.

The second condition gives `w₀ = −2^{1/3}w₁`, and the first then gives

    w₁ = 1/(2 − 2^{1/3}),    w₀ = −2^{1/3}/(2 − 2^{1/3}).

The negative weight is forced: a sum of cubes of positive numbers is
positive, so one substep must run backward to cancel the `h³` errors of
the others. The construction is a cousin of Richardson extrapolation
([§1.3.2](01-floating-point.md#cancelling-the-leading-error-term)): both
combine step lengths to cancel the leading term of an even expansion,
gaining two orders. Richardson *averages* two answers, which destroys
area preservation; Yoshida *composes* steps, and a composition of
symplectic maps is symplectic.

The resulting method is symmetric, symplectic and fourth order. The same
construction was found independently by Forest and Ruth (1990). The price
is that `w₀ < 0`: the middle substep runs *backward* in time, and the
substeps are long. The sum `2|w₁| + |w₀| = 4.40` makes the error constant
large compared with RK4's, as Example 3.4 showed. Applying the triple jump
again to Yoshida-4 gives sixth order, and so on.

**Example 3.12** (Yoshida's triple jump). The weights, the two conditions,
and the energy error on the pendulum at two step sizes:

```text
--- Example 3.12: Yoshida's triple jump
w1 = 1.3512071919596578   w0 = -1.7024143839193153
2 w1 + w0 = 1.000000000000000   2 w1^3 + w0^3 = 8.9e-16
pendulum from (2, 0), max |dH| over t = 100:
  velocity Verlet   h = 0.1: 2.706e-03   h = 0.05: 6.762e-04   ratio 4.00 (2^2 = 4)
  Yoshida-4         h = 0.1: 1.145e-05   h = 0.05: 7.169e-07   ratio 15.97 (2^4 = 16)
```

Both energy errors are bounded oscillations, and their amplitudes scale
as `hᵖ` with the method's order.

The modified vector field `f̃_h` has carried this whole section, but so far
only as a bookkeeping device for the order. The next sub chapter asks
what it is physically. For a symplectic method the answer turns out to be
remarkably concrete: `f̃_h` is itself a Hamiltonian vector field, and its
Hamiltonian is the conserved energy that keeps these error amplitudes
bounded.

#### Exercises

**Exercise 3.16.** Prove that the composition `Φ_{w₁h}Φ_{w₀h}Φ_{w₁h}` of a
symmetric second-order method is fourth order if and only if
`2w₁ + w₀ = 1` and `2w₁³ + w₀³ = 0`.

<details><summary>Answer</summary>

The modified field of a symmetric method is even in `h`, so each
substep is `exp(wᵢhf + wᵢ³h³f₃ + O(h⁵))`. To leading order the exponents
add, giving `(2w₁ + w₀)hf + (2w₁³ + w₀³)h³f₃`. The first coefficient must
be 1 (consistency) and the second must vanish. The composition is
symmetric, so no `h⁴` term survives and the order is 4.

</details>

**Exercise 3.17.** Compute `2|w₁| + |w₀|` for Yoshida-4. What does it say
about how far each substep reaches compared with the full step?

<details><summary>Answer</summary>

4.4048. The three substeps sweep a total time 4.4 times the step, one of
them backward. This explains the large error constant of Yoshida-4
compared with RK4 at the same `h`.

</details>

**Exercise 3.18.** Show directly that Verlet is symmetric:
`Φ_{−h} ∘ Φ_h = id`.

<details><summary>Answer</summary>

`Φ_h = K_{h/2} D_h K_{h/2}`, with kick `K` and drift `D`. Each substep
satisfies `K_{−a} = K_a⁻¹` and `D_{−a} = D_a⁻¹`. So
`Φ_{−h}Φ_h = K_{−h/2}D_{−h}K_{−h/2}K_{h/2}D_hK_{h/2}`. The middle pair
cancels, then the next pair, then the outer pair.

</details>

## 3.4 Backward Error Analysis and Shadow Hamiltonians

Backward error analysis turns symplecticity, a property of the map,
into a statement about energy.

The move is the one of
[§2.1.2](02-linear-algebra.md#backward-error-and-the-residual), where
Gaussian elimination's `x̂` turned out to be the *exact* solution of a
slightly perturbed system. A Verlet trajectory is likewise, to an
exponentially small error, the exact trajectory of a nearby Hamiltonian
`H̃`. What remains is a question about the problem, as in
[§1.2.2](01-floating-point.md#122-condition-numbers-and-stable-rewriting):
how different the motion of `H̃` is from that of `H`. For an orbit that is
not chaotic, only slightly.

Verlet thus simulates, almost perfectly, a planet in a slightly wrong but
self-consistent universe, one that obeys Hamiltonian mechanics and so
has a conserved energy. A non-symplectic method corresponds to no such
universe, and nothing stops its energy from wandering.

### 3.4.1 The Modified Hamiltonian

*Backward error analysis* asks not how wrong the numerical solution is,
but which problem it solves exactly.

#### Lie Derivatives and the BCH Formula

The *Poisson bracket* of two functions on phase space is
`{F, G} = ∂F/∂q·∂G/∂p − ∂F/∂p·∂G/∂q`. Along the flow of `H`, any function
`F` changes as `dF/dt = {F, H}`. Define the *Lie derivative*
`D_H F = {F, H}`. The Taylor series of `F(φ_t(y))` in `t` is then
`Σ (tᵏ/k!) D_Hᵏ F`, which we write as `e^{tD_H}F`.

The notation is less exotic than it looks. For a single variable,
`e^{t d/dx} F(x) = F(x) + tF′(x) + (t²/2)F″(x) + … = F(x + t)`: the
exponential of a derivative is a shift, which is Taylor's theorem written
compactly. `D_H` is the derivative along the flow of `H`, so `e^{tD_H}`
shifts every function forward along that flow by a time `t`. Working with
operators rather than with points turns the composition of maps into
multiplication, and the question "what does Verlet do?" into a question
about products of exponentials. The exact flow of `H` is
the operator exponential `e^{tD_H}`, and the kick and drift are
`e^{hD_U}` and `e^{hD_T}`. Verlet is their product:

    Φ_h = e^{(h/2)D_U} e^{hD_T} e^{(h/2)D_U}.

If the operators commuted, this would be `e^{h(D_U + D_T)} = e^{hD_H}`, the
exact flow. They do not. As for matrices, `e^{A}e^{B} = e^{A+B}` needs
`AB = BA`. Kick then drift moves the particle with the new momentum;
drift then kick evaluates the force at the new position. Parallel
parking is the everyday version: alternating small forward moves and
turns produces a sideways shift that neither gives alone, second order in
the moves and equal to their commutator. The formula below collects such extra motions
into a correction to the Hamiltonian. The *Baker–Campbell–Hausdorff
(BCH) formula*
expresses the product of exponentials of non-commuting operators as a
single exponential of a series of nested commutators. For the symmetric
product, even powers of `h` drop out. Commutators of Lie derivatives are
Lie derivatives of Poisson brackets, `[D_F, D_G] = D_{{G,F}}`, so the
exponent is again `h` times the Lie derivative of a function:

    e^{(h/2)D_U} e^{hD_T} e^{(h/2)D_U} = exp( h D_{H̃} ),
    H̃ = H + h² [ {T,{T,U}}/12 − {U,{U,T}}/24 ] + O(h⁴).

**Velocity Verlet is the exact time-`h` flow of a modified Hamiltonian
`H̃`.** The series generally diverges, but truncated at an optimal order
it describes the map up to an error `O(e^{−c/h})`, exponentially small in
`1/h` (Benettin and Giorgilli 1994; Hairer and Lubich 1997).

The corrections are Poisson brackets, so `H̃` is a genuine function on
phase space; a non-symplectic method also has a modified vector field,
but not of the form `J∇H̃`, so it conserves nothing. And an error
`O(e^{−c/h})` per step needs of order `e^{c/h}` steps to matter; halving
`h` squares that number.

For the pendulum, `T = p²/2` and `U = 1 − cos q`. First `{T, U} = −p sin q`,
so `{T,{T,U}} = −p·∂(−p sin q)/∂q = p² cos q`. Similarly `{U, T} = p sin q`
and `{U,{U,T}} = sin q·∂(p sin q)/∂p = sin² q`. Therefore

    H̃ = H + h² (p² cos q/12 − sin² q/24) + O(h⁴).

**Example 3.13** (One-step change of H and of the shadow H̃). If `H̃`
truncated after `h²` differs from the conserved series by `O(h⁴)`, one
Verlet step changes it by `O(h⁵)`, and changes `H` by `O(h³)`:

```text
--- Example 3.13: One-step change of H and of the shadow H~
one Verlet step of the pendulum from (q, p) = (0.5, 1):
h = 0.100  |dH| = 1.488e-04   |dH~| = 3.611e-07
h = 0.050  |dH| = 1.841e-05   |dH~| = 1.148e-08
h = 0.025  |dH| = 2.286e-06   |dH~| = 3.609e-10
orders from the last two steps: H 3.01 (theory 3), H~ 4.99 (theory 5)
```

The two extra powers of `h` confirm the coefficients 1/12 and −1/24; a
wrong one would leave `|dH̃|` at order 3.

#### Verlet's Shadow on the Oscillator

For the oscillator the shadow quantity has a closed form. The Verlet
matrix `M` of Section 3.2.2 preserves the quadratic form

    H̃ = ½ (p² + (1 − h²/4) q²)

exactly, to all orders. To check, write `H̃ = ½yᵀQy` with
`Q = diag(1 − h²/4, 1)` on `(q, p)` and verify `MᵀQM = Q` by
multiplication. Compare with BCH: here `{T,{T,U}} = p²` and
`{U,{U,T}} = q²`, so

    H̃_BCH = H + h²(p²/12 − q²/24) = (1 + h²/6)·½(p² + (1 − h²/4)q²) + O(h⁴).

This is the same invariant up to a constant factor, which does not matter
for a conserved quantity.

The exact invariant also finishes the story of the "rotation in disguise"
from Section 3.2.2. In the stretched coordinates `Q₁ = √(1 − h²/4) q` and
`P₁ = p`, the shadow energy becomes `½(Q₁² + P₁²)`, a circle. A map with
determinant 1 that preserves a circle is a rotation, so in these
coordinates Verlet's `M` is an orthogonal matrix like the plane rotations
of [§2.4.1](02-linear-algebra.md#one-plane-rotation). The disguise is
nothing more than a squeeze of the `q` axis by a factor that tends to 1 as
`h → 0`.

Now the course's 1.0×10⁻⁴ follows. From `(1, 0)`,
`H̃₀ = (1 − h²/4)/2`. Along the orbit, `H − H̃ = h²q²/8`, so

    H − H₀ = (H̃ + h²q²/8) − ½ = −(h²/8)(1 − q²).

This swings between `−h²/8` (at `q = 0`) and 0 (at `q = ±1`). Relative to
`H₀ = ½`, the maximum error is **exactly `h²/4`**, which is 1.000×10⁻⁴ at
`h = 0.02`.

Picture the orbit as a closed racetrack, the shadow ellipse, measured
against the true energy circles: twice per lap the track touches the
circle `H = H₀` and twice it dips inside. The error in `H` is this rise
and fall, the same on every lap. The course's "bounded FOREVER" is a
statement about the geometry of two ellipses.

**Example 3.14** (Verlet's exact shadow energy on the oscillator). The
course's experiment, tracking both `H` and `H̃`:

```text
--- Example 3.14: Verlet's exact shadow energy on the oscillator
Verlet, oscillator, h = 0.02, 31415 steps:
  max relative error of H          = 1.000000e-04   (theory h^2/4 = 1.000000e-04)
  max relative drift of H~ = (p^2 + (1-h^2/4) q^2)/2 = 4.02e-14
  h = 0.1, (q,p) = (0.3, 0.8): H~_BCH / H~ = 1.001667   (1 + h^2/6 = 1.001667)
```

The shadow energy is constant to roundoff. The error in `H` is a fixed
geometric offset between two ellipses, not an accumulation.

#### The Pendulum's Shadow

For a nonlinear problem the BCH series does not terminate, so we can only
correct `H` to some order. The `h²`-corrected `H̃` should be conserved to
`O(h⁴)` for exponentially long times, against `O(h²)` for `H`.

Unlike the oscillator's quadratic form, the pendulum's series brings new
nested brackets at every order, and the series can only be truncated.
Each term included lowers the measured fluctuation by two more powers of
`h`.

**Example 3.15** (The pendulum's shadow energy). A large-amplitude
pendulum, `θ₀ = 2` (about 115°), for 10⁵ steps of `h = 0.05`:

```text
--- Example 3.15: The pendulum's shadow energy
Verlet, pendulum theta0 = 2, h = 0.05, 1e5 steps: max|dH| = 6.76e-04, max|dH~| (h^2-corrected) = 3.56e-07
  ratio max|dH| / max|dH~| = 1900
```

One correction term improves conservation 1900-fold. Over 5000 time units
neither quantity drifts: `|dH|` stays below `h²` and `|dH̃|` below `h⁴`.

#### Exercises

**Exercise 3.19.** For `H = p²/2 + U(q)` with general `U`, compute
`{T,{T,U}}` and `{U,{U,T}}`. Check the pendulum and oscillator cases.

<details><summary>Answer</summary>

`{T, U} = −pU′(q)`, so `{T,{T,U}} = p²U″(q)`. `{U, T} = pU′(q)`, so
`{U,{U,T}} = U′(q)²`. The pendulum (`U′ = sin q`, `U″ = cos q`) gives
`p² cos q` and `sin² q`. The oscillator gives `p²` and `q²`.

</details>

**Exercise 3.20.** Verify `MᵀQM = Q` for the Verlet matrix and
`Q = diag(1 − h²/4, 1)`.

<details><summary>Hint</summary>

Write `c = 1 − h²/2` and `s = h(1 − h²/4)`. Then
`QM = [[(1 − h²/4)c, (1 − h²/4)h], [−s, c]]`. The (1,1) entry of `MᵀQM` is
`(1 − h²/4)(c² + h s)`, and `c² + hs = 1`. The off-diagonal entries cancel,
and the (2,2) entry is `(1 − h²/4)h² + c² = 1`.

</details>

**Exercise 3.21.** Use the first-order BCH formula
`e^{A}e^{B} = e^{A + B + [A,B]/2 + …}` to find the modified Hamiltonian of
symplectic Euler to `O(h)`. Check it against Exercise 3.13. (Mind the order: the
operators `e^{hD}` compose in the reverse order of the maps they
represent.)

<details><summary>Answer</summary>

`H̃ = H − (h/2){U, T} + O(h²) = H − (h/2)pU′(q) + O(h²)`. For the oscillator
this is `½(p² + q²) − (h/2)pq`, the exact invariant of Exercise 3.13. The
correction is `O(h)` because symplectic Euler is not symmetric.

</details>

### 3.4.2 Consequences for Long Simulations

The shadow Hamiltonian explains what symplectic methods do well and what
they still do badly. Both matter in production codes. The test cases now
move from the oscillator and the pendulum, where everything could be
checked against formulas, to the Kepler problem, where the large range of
speeds along an eccentric orbit makes the differences between methods
visible within a few hundred orbits.

#### Bounded Energy, Growing Phase Error

Because `H̃` is conserved and differs from `H` by `O(h²)`, Verlet's
energy error oscillates with amplitude `O(h²)` and does not drift for
exponentially long times. Non-symplectic methods have no such conserved
quantity, and their errors accumulate. The Kepler problem
`H = |p|²/2 − 1/|q|` is a demanding test: at eccentricity 0.6 the speed at
perihelion is four times that at aphelion, and a fixed step must resolve
the fast part.

**Example 3.16** (Kepler orbit over 500 periods). Each method gets about
2000 force evaluations per orbit. Verlet takes 2000 steps (counting its
reusable end-of-step force once), RK4 takes 500 steps of four evaluations,
and Yoshida-4 takes 667 steps of three:

```text
--- Example 3.16: Kepler orbit over 500 periods
Kepler orbit e = 0.6, 500 periods, ~2000 force evaluations per orbit:
  velocity Verlet   max|dE| orbits 0-49: 3.66e-05, 450-499: 3.66e-05 (ratio 1.00); max|dL| 9.4e-14
  RK4               max|dE| orbits 0-49: 1.77e-06, 450-499: 1.71e-05 (ratio 9.68); max|dL| 3.0e-06
  Yoshida-4         max|dE| orbits 0-49: 3.94e-07, 450-499: 3.94e-07 (ratio 1.00); max|dL| 5.2e-14
  RK4 starts 21x better than Verlet
```

RK4 starts about 21 times better than Verlet and degrades linearly (ratio
9.68 for ten times the time); extrapolated, it falls behind Verlet after
roughly 10³ orbits. The symplectic errors stay bounded, and Yoshida-4,
both fourth order and symplectic, is best throughout.

The price is that the trajectory follows `H̃`, not `H`: a nearly correct
energy shell, traversed at slightly wrong frequencies (`h²/24` for the
oscillator, Example 3.8). For Kepler this appears as a slow rotation of
the orbit, a *precession*, so the position error still grows linearly in
time.

Think of two runners on one track, one slightly too fast: neither leaves
the track, but the gap between them grows lap after lap. A non-symplectic
method is worse. On Kepler the period depends on the energy, so RK4's
linear energy drift makes the frequency error grow linearly and the
phase error, its time integral, grow like `t²`. A symplectic method's
frequency error is constant and its phase error grows like `t`, the
general result for integrable Hamiltonian systems (Hairer, Lubich and
Wanner 2006).

| Long-time behaviour on Kepler | RK4 | Verlet, Yoshida-4 |
|---|---|---|
| energy error | drifts linearly | bounded, `O(hᵖ)` |
| phase (position) error | grows like `t²` | grows like `t` |
| angular momentum | not conserved | exact to roundoff |

**Example 3.17** (Verlet's orbits precess). The direction of perihelion
is given by the Runge–Lenz vector `A = p × L − q/|q|`, which is conserved
by the exact Kepler flow. After 100 orbits of Verlet:

```text
--- Example 3.17: Verlet's orbits precess
perihelion angle after 100 orbits (e = 0.6): h = 2pi/2000: -6.4150e-03 rad, h = 2pi/4000: -1.6094e-03 rad
  ratio 3.986 (h^2 scaling predicts 4)
```

The orbit turns steadily at a rate proportional to `h²`, as the `O(h²)`
term in `H̃` predicts. Shape and energy stay correct to `O(h²)`; the
orientation drifts.

#### Conserved Quantities from Symmetry

*Noether's theorem* ties conserved quantities to symmetries. Rotational
symmetry of `H` gives conservation of angular momentum
`L = q × p = q_x p_y − q_y p_x`. A splitting method can inherit such
conservation laws exactly, without any `O(h²)` error, if each substep
respects the symmetry. The drift `q ← q + hp` gives
`(q + hp) × p = q × p`, since `p × p = 0`. A central-force kick
`p ← p − h g(|q|) q` gives `q × (p − hgq) = q × p`. Every Verlet step
therefore conserves `L` up to roundoff. This is a discrete Noether
theorem.

Physically, neither substep exerts a torque: the kick is a blow along
the radius, like the pull of a string on a whirled ball, and the drift is
force-free. Why then is `L` exact while `H` is not? Angular momentum
comes from rotational symmetry, which every substep respects. Energy
comes from symmetry under shifts in time, which a time-stepping method
breaks by its nature; the shadow `H̃` is the best it can do instead.

**Example 3.18** (Angular momentum through kick and drift). One substep
of a large `h = 0.3` from a generic state:

```text
--- Example 3.18: Angular momentum through kick and drift
one sub-step of h = 0.3 from (q, p) = (0.7, -0.4, 0.3, 1.1), L = 0.8900:
  kick : |dL| < 1e-15
  drift: |dL| < 1e-15
  RK4  : dL = -7.680e-05
```

RK4 conserves only *linear* invariants exactly. Over 500 orbits
(Example 3.16) `max|dL|` is about 10⁻¹³ for the splittings and 3×10⁻⁶ for
RK4.

#### Adaptive Steps and Production Codes

The Kepler orbit invites a variable step: small near perihelion, large
near aphelion. But backward error analysis needs the *same* map at every
step. If `h_n` depends on the state, the composed map is no longer the
time-`h` flow of any fixed Hamiltonian. Symplecticity and reversibility
are both lost, and with them the shadow energy.

Picture it this way: each `h` has its own shadow `H̃_h`, and a run whose
step changes hops between their energy surfaces. Nothing forces the hops
to cancel over an orbit, and in general they do not; like the roundings
of [§1.5.1](01-floating-point.md#recursive-summation), they add up.

**Example 3.19** (Variable step sizes break the shadow). Kepler with
`h_n = η r_n^{3/2}`, which matches the step to the local orbital
time scale, against a fixed step of the same average cost:

```text
--- Example 3.19: Variable step sizes break the shadow
Kepler e = 0.6, 500 orbits, velocity Verlet:
  h_n = eta r^(3/2), eta = 2pi/300 (326 steps per orbit): max|dE| orbits 0-49: 1.57e-04, 450-499: 8.28e-04 (ratio 5.29)
  fixed h = 2pi/326               (326 steps per orbit): max|dE| orbits 0-49: 1.38e-03, 450-499: 1.38e-03 (ratio 1.00)
```

The adaptive run starts about nine times more accurate and then drifts. The
fixed-step run never does. The cure is a *time transformation*, introduced
by Sundman for the three-body problem. Change the independent variable to
a fictitious time `s` with `dt/ds = g(q)`. This yields a new Hamiltonian
`K = g(q)(H − E₀)` in an extended phase space, and that system is
integrated with a fixed step in `s`.

Production codes follow these rules. Molecular dynamics (GROMACS, LAMMPS)
runs velocity Verlet or leapfrog (Verlet 1967) at a fixed step, often with
multiple time steps; the r-RESPA scheme of Tuckerman, Berne and Martyna
(1992) is itself a symmetric splitting. Planetary codes use the
Wisdom–Holman map (Wisdom and Holman 1991), which splits `H` into exact
Keplerian motion plus the small planet–planet perturbation. For the
dissipative systems of [Chapter 6](06-coupled-systems.md) (Van der Pol)
and [Chapter 8](08-lorenz.md) there is no such structure to preserve, and
RK4 and its adaptive relatives remain the right tools; Chapter 6's
Lotka–Volterra model, by contrast, turns out to be Hamiltonian in
logarithmic variables, and leapfrog wins there.

The rest of the book applies these tools. In
[Chapter 4](04-normal-modes.md) a chain of masses is a set of
independent oscillators, one per eigenvalue of the stiffness matrix of
[§2.3.1](02-linear-algebra.md#231-the-model-problem-tridiag1-2-1), and
Verlet's stability limit applies to the fastest. In every case three
questions recur: what is the order, what does one step do to a linear
oscillation, and what does the method conserve exactly.

#### Exercises

**Exercise 3.22.** Run Verlet on Kepler (`e = 0.6`) with
`h_n = h·g(q_n)` for `g = r^{3/2}`, and watch the energy drift appear.
Then implement the Sundman-transformed version and compare.

<details><summary>Hint</summary>

With `h_n` depending on the state, the composed map is no longer the flow
of a fixed Hamiltonian (Example 3.19). The transformed `K` is not
separable, so use a symmetric implicit method such as the implicit
midpoint rule, which restores the bounded energy error.

</details>

**Exercise 3.23.** Show that the Verlet step conserves `L = q × p` exactly
for any central force, and explain why the same argument fails for RK4.

<details><summary>Answer</summary>

The drift adds a multiple of `p` to `q`, and the kick adds a multiple of
`q` to `p`. Neither changes `q × p`. An RK4 update `q₁ = q + h(k₁ + …)/6`
mixes stage velocities taken at different positions, so `q₁ × p₁`
contains cross terms that do not cancel.

</details>

**Exercise 3.24.** From the numbers in Example 3.16, estimate after how
many orbits RK4's energy error overtakes Verlet's.

<details><summary>Answer</summary>

RK4's error grows roughly linearly, to `1.71×10⁻⁵` at about 500 orbits.
Reaching Verlet's bounded `3.66×10⁻⁵` takes about
`500 × 3.66/1.71 ≈ 1070` orbits, of order 10³.

</details>

## Further reading

- E. Hairer, S. P. Nørsett and G. Wanner, *Solving Ordinary Differential
  Equations I: Nonstiff Problems*, 2nd ed., Springer, 1993.
- E. Hairer, C. Lubich and G. Wanner, *Geometric Numerical Integration*,
  2nd ed., Springer, 2006.
- B. Leimkuhler and S. Reich, *Simulating Hamiltonian Dynamics*,
  Cambridge University Press, 2004.
- J. M. Sanz-Serna and M. P. Calvo, *Numerical Hamiltonian Problems*,
  Chapman & Hall, 1994.
- H. Yoshida, *Construction of higher order symplectic integrators*,
  Physics Letters A, 1990.
- E. Forest and R. D. Ruth, *Fourth-order symplectic integration*,
  Physica D, 1990.
- G. Benettin and A. Giorgilli, *On the Hamiltonian interpolation of near
  to the identity symplectic mappings with application to symplectic
  integration algorithms*, Journal of Statistical Physics, 1994.
- E. Hairer and C. Lubich, *The life-span of backward error analysis for
  numerical integrators*, Numerische Mathematik, 1997.
- L. Verlet, *Computer "experiments" on classical fluids. I.
  Thermodynamical properties of Lennard-Jones molecules*, Physical Review,
  1967.
- J. Wisdom and M. Holman, *Symplectic maps for the n-body problem*,
  The Astronomical Journal, 1991.
- M. Tuckerman, B. J. Berne and G. J. Martyna, *Reversible multiple time
  scale molecular dynamics*, Journal of Chemical Physics, 1992.
