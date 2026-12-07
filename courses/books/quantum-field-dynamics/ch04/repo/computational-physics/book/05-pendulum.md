# Chapter 5 — The Nonlinear Pendulum

Every chapter so far has been linear at heart: rounding analysis, linear systems, integrators tested on the harmonic oscillator, and the normal modes of a chain all obey superposition, and any motion is a sum of independent sinusoids. The plane pendulum, `θ̈ = −sin θ`, is the first system in the book where that principle fails. Its period depends on its amplitude, its motion is no longer a sum of a few sines, and between swinging and whirling lies a special orbit, the separatrix, on which the period is infinite.

A side-by-side comparison makes the change concrete. The left column is the oscillator of [Chapter 4](04-normal-modes.md#small-oscillations-about-equilibrium), where every frequency was the square root of an eigenvalue and did not care how far the system was displaced:

| | harmonic oscillator `θ̈ = −θ` | pendulum `θ̈ = −sin θ` |
|---|---|---|
| period | `2π` at every amplitude | `4K(k)`, growing with amplitude |
| motion | `θ₀ cos t`, a single frequency | Jacobi `sn`, all odd harmonics |
| equilibria | one center | a center and a saddle |
| orbits in the phase plane | nested ellipses | librations, rotations and a separatrix |
| superposition | holds | fails |

The oscillator is the pendulum's small-angle limit, so the left column is the first term of every expansion in this chapter. It pays to ask, at each step, which properties of the oscillator survive the nonlinearity. Conservation of energy and of phase-space area survive, so the integrator analysis of [Chapter 3](03-ode-integrators.md) still applies. Amplitude-independence of the period and the single frequency do not.

The pendulum is also exactly solvable, which makes it the ideal place to test numerical methods against the truth. Its period is `T = 4K(k)`, a complete elliptic integral with `k = sin(θ₀/2)`, and its motion is a Jacobi elliptic function. Computing `K` well brings in three beautiful ideas of numerical analysis: Gauss's arithmetic–geometric mean, which doubles the number of correct digits at every step; the spectral accuracy of the humble rectangle rule on periodic integrands; and the link between complex singularities and the rate at which Fourier coefficients decay.

After this chapter you will be able to derive the period from energy conservation, compute it to full precision in five iterations, explain how fast each quadrature rule converges and why, expand the period in the amplitude by two routes, analyse the divergence at the separatrix, and evaluate the exact solution. The chapter builds on [Chapter 3](03-ode-integrators.md) (integrators) and [Chapter 1](01-floating-point.md) (rounding); its tools return in [Chapter 6](06-coupled-systems.md), where coupled oscillators lose exact solvability, and in [Chapter 12](12-quantum-dynamics.md), where spectral accuracy reappears. In the course program, `demo_pendulum()` checks the central fact, `T = 4K`, with `pendulum_period()` and `elliptic_K()`; `book/examples/ch05.c` reuses both.

## 5.1 The Pendulum Equation and Its Phase Portrait

We first put the equation in its cleanest form, identify the conserved quantity, and map out all possible motions in the phase plane.

### 5.1.1 From Newton's Law to a Hamiltonian System

A rigid pendulum is a point mass `m` on a massless rod of length `L`, swinging in a vertical plane under gravity `g`. Let `θ` be the angle from the downward vertical.

#### Dimensionless Time

The tangential component of Newton's second law reads `mLθ̈ = −mg sin θ`, so

    θ̈ = −(g/L) sin θ.

The mass has cancelled, so a heavy bob and a light one on the same rod swing alike. The ratio `g/L` plays the part that `k/m` plays for a mass on a spring: in both cases it is a stiffness divided by an inertia, and its square root is the small-oscillation frequency, just as the eigenvalues of `D = M^{−1/2}KM^{−1/2}` were squared frequencies in [§4.1.1](04-normal-modes.md#411-from-newtons-equations-to-m-q--k-q).

For small angles `sin θ ≈ θ`, and the equation becomes the harmonic oscillator with angular frequency `ω₀ = √(g/L)` and period `T₀ = 2π/ω₀`. Measuring time in units of `1/ω₀`, that is setting `τ = ω₀t`, removes every parameter:

    d²θ/dτ² = −sin θ.

From here on we write `t` for the dimensionless time and `θ̈ = −sin θ`. The linear period is then `T₀ = 2π`, and every period we compute is a pure number; multiplying by `1/ω₀` converts it back to seconds. This *nondimensionalization* shows that all pendulums are the same pendulum: only the amplitude `θ₀` distinguishes one motion from another. Nondimensionalization works like the scale bar of a map: a map drawn in units of its scale bar serves for every territory of the same shape, and a period computed in units of `1/ω₀` serves for every pendulum. A long pendulum is a slowed-down recording of a short one released from the same angle, played back at the speed set by `√(g/L)`.

**Example 5.1** (dimensionless time). Take `L = 1 m` and `g = 9.81 m/s²`. Convert the dimensionless period at `θ₀ = 2` (from Section 5.2.1) to seconds and compare with RK4 applied to the dimensional equation:

```text
--- Example 5.1: dimensionless time
L = 1 m, g = 9.81 m/s^2: omega0 = 3.1321 1/s, T0 = 2.0061 s
theta0 = 2: dimensionless T = 8.3498, times 1/omega0 = 2.6659 s
dimensional RK4 (h = 1e-4 s) measures T = 2.6659 s
```

The two routes agree to seven digits: the scaling is exact. At `θ₀ = 2` (about 115°) the true period is a third longer than the small-angle value.

#### Energy and Hamiltonian Structure

Multiply `θ̈ = −sin θ` by `θ̇` and integrate once. This is the step that turns Newton's second law into the work–energy theorem, since force times velocity is power. The chain rule supplies both middle terms below, `d(θ̇²/2)/dt = θ̇θ̈` and `d(−cos θ)/dt = θ̇ sin θ`:

    d/dt (θ̇²/2 − cos θ) = θ̇θ̈ + sin θ θ̇ = θ̇(θ̈ + sin θ) = 0.

So `E = θ̇²/2 − cos θ`, the mechanical energy in units of `mgL`, is constant. The bottom has `E = −1` and the top `E = +1`. A useful picture is a contour map. Draw `E` as a landscape over the plane of `θ` and `θ̇`; conservation of energy says that the state walks along a contour line and never climbs or descends. All of the dynamics is then encoded in the shape of that landscape, which Section 5.1.2 maps out.

With `q = θ` and `p = θ̇` this is a *Hamiltonian system* with `H(q, p) = p²/2 − cos q`:

    q̇ = ∂H/∂p = p,    ṗ = −∂H/∂q = −sin q.

The flow conserves `H` and, by Liouville's theorem, preserves area in the `(q, p)` plane. As [Chapter 3](03-ode-integrators.md) showed (see also Hairer, Lubich and Wanner 2006), a *symplectic* integrator such as velocity Verlet preserves area exactly and conserves a nearby "shadow" Hamiltonian, so its energy error stays bounded for exponentially long times. A non-symplectic method such as RK4 has a tiny but systematic energy drift.

The two invariants act at different levels. Energy is one number per orbit. Area preservation is a property of the flow as a whole: a small blob of neighbouring initial conditions is stretched and sheared as it moves, but its area never changes. [§3.3.1](03-ode-integrators.md#331-hamiltonian-flows-preserve-area) showed that a one-step map preserves area exactly when the determinant of its Jacobian is 1, and Example 3.10 measured that determinant on this very pendulum. [§3.4.1](03-ode-integrators.md#the-pendulums-shadow) then computed what Verlet conserves instead of `H`: the shadow Hamiltonian `H̃ = H + h²(p² cos q/12 − sin² q/24) + O(h⁴)`.

**Example 5.2** (energy along RK4 and Verlet orbits). Integrate from `θ₀ = 2`, `θ̇ = 0` with step `h = 0.1` for `10⁵` steps using both methods and record the energy error `E − E₀`:

```text
--- Example 5.2: energy along RK4 and Verlet orbits
theta0 = 2, h = 0.1
        t      RK4: E - E0    Verlet: max|E - E0| so far
      100      -1.027e-05      2.706e-03
     1000      -1.020e-04      2.706e-03
    10000      -1.024e-03      2.706e-03
```

RK4's error is negative and grows in proportion to `t`: it is slightly dissipative. Verlet's error is more than a hundred times larger at first, because Verlet is only second order, but it never grows. At this step RK4 stays more accurate until about `t ≈ 2.6×10⁴`, where its drift reaches Verlet's oscillation; for long runs of Hamiltonian systems the bounded error wins.

Both behaviours are the ones [§3.2.2](03-ode-integrators.md#322-predicting-the-courses-energy-errors) derived exactly for the linear oscillator, where RK4 multiplies the energy by `|R(ih)|² = 1 − h⁶/72 + …` at every step and acts like a weakly damped oscillator. On the pendulum there is no single amplification factor, because a step is no longer multiplication by a fixed matrix, but the character of the error is the same: a slow leak that always runs one way. Verlet's error is of a different kind. It is the fixed offset between the true energy contour and the shadow contour that Verlet follows exactly, the same effect that Example 3.15 measured at this amplitude. A tyre with a slow puncture and a wheel that is slightly out of round make a fair analogy: the puncture is unnoticeable on a short trip but leaves you stranded on a long one, while the wobble is felt from the first metre and never gets worse.

#### Exercises

**Exercise 5.1.** A 1 m pendulum (with `g = 9.81 m/s²`) is released from rest in the horizontal position, `θ₀ = π/2`. Using the table in Example 5.6, find its period in seconds.

<details><summary>Answer</summary>

At `θ₀ = π/2`, `T/T₀ = 1.18034`, and `T₀ = 2π√(L/g) = 2.0061 s`, so `T = 2.3678 s`.

</details>

**Exercise 5.2.** Show that the area-preservation of the exact flow follows from Hamilton's equations: the divergence of the vector field `(p, −sin q)` is zero. Is the same true for the damped pendulum `θ̈ = −γθ̇ − sin θ`?

<details><summary>Answer</summary>

The divergence is `∂(p)/∂q + ∂(−sin q)/∂p = 0`, and a divergence-free flow preserves area. With damping the field `(p, −γp − sin q)` has divergence `−γ`, so areas shrink like `e^{−γt}`.

</details>

**Exercise 5.3.** (Numerical.) Repeat Example 5.2 with `h = 0.05` up to `t = 1000`. By what factors do you expect the RK4 drift and the Verlet energy oscillation to change? Check your prediction.

<details><summary>Answer</summary>

Verlet's shadow Hamiltonian differs from `H` by `O(h²)`, and its oscillation amplitude indeed drops by 4.00. A fourth-order method suggests an RK4 drift `∝ h⁴`, a factor of 16, but the measured factor is 32, i.e. `h⁵`: evidently the leading-order error term produces no net drift over this closed orbit, and the drift comes from the next order. Measure exponents; do not assume them.

</details>

### 5.1.2 Equilibria, Linearization and the Separatrix

Because `E` is conserved, each orbit lies on a level curve of `H`, and the shape of those curves is set by the equilibria.

#### Fixed Points and Their Linearization

Physically the two equilibria are a marble at the bottom of a bowl and a pencil balanced on its tip. Both are at rest with no net force, but a small nudge returns the marble and topples the pencil. Linearization makes that difference quantitative.

An *equilibrium* (fixed point) is a state where the vector field vanishes: `p = 0` and `sin q = 0`, so `q* = 0` (hanging down) or `q* = π` (balanced upright). Linearizing about it, the Jacobian of the vector field `(p, −sin q)`, whose first row holds the derivatives of `q̇ = p` with respect to `q` and `p` and whose second row those of `ṗ = −sin q`, is

    J = [ 0        1 ]
        [ −cos q*  0 ],

and its eigenvalues, the roots of `det(J − λI) = λ² + cos q* = 0`, satisfy `λ² = −cos q*`. Only the entry `∂(−sin q)/∂q = −cos q` depends on which fixed point we are at. At the bottom, `cos q* = 1` and `λ = ±i`: small motions are oscillations with unit frequency, and the fixed point is a *center*. At the top, `cos q* = −1` and `λ = ±1`: one direction grows like `e^{t}` and the other decays like `e^{−t}`. This is a *saddle*, with unstable eigenvector `(1, 1)` and stable eigenvector `(1, −1)`. In the normal modes of [Chapter 4](04-normal-modes.md) all eigenvalues were imaginary; here one fixed point has real ones.

The comparison with Chapter 4 can be made exact. Linearizing `θ̈ = −sin θ` about `q*` gives `ε̈ = −(cos q*) ε` for the displacement `ε = q − q*`, a one-mass version of `M q̈ = −K q` with stiffness `cos q*`. At the bottom the stiffness is `+1`, positive as the stability condition of [§4.1.1](04-normal-modes.md#small-oscillations-about-equilibrium) requires. At the top it is `−1`: a spring that pushes away from equilibrium. A negative stiffness gives `ω² < 0`, an imaginary frequency, and `e^{±iωt}` turns into `e^{±t}`. In the language of [§3.2.1](03-ode-integrators.md#321-the-amplification-factor), the bottom is the oscillator test `y′ = ±iy` on the imaginary axis, and the top is Dahlquist's test equation `y′ = λy` with real `λ = ±1`: one decaying mode and one growing one.

**Example 5.3** (linearization at the two equilibria). The program builds `J` by central differences and takes `λ = tr/2 ± √(tr²/4 − det)`:

```text
--- Example 5.3: linearization at the two equilibria
theta* = 0   J = [+0.000 +1.000; -1.000 +0.000]  det +1.000000  lambda = +-1.000000 i
theta* = pi  J = [+0.000 +1.000; +1.000 +0.000]  det -1.000000  lambda = +-1.000000
```

Both Jacobians are traceless, as for any Hamiltonian system, so the sign of the determinant alone decides between center and saddle.

#### The Phase Portrait and the Separatrix

Since `−1 ≤ −cos q ≤ 1`, the energy classifies every motion (Strogatz 2015):

- `−1 < E < 1`: *libration*, swinging between turning points `±θ₀` with `E = −cos θ₀`; closed curves around the center.
- `E > 1`: *rotation*, whirling over the top in one direction; `p` never vanishes.
- `E = 1`: the *separatrix*, the boundary between the two families.

The separatrix acts like the ridge of a watershed: two raindrops that land a few centimetres apart on either side of the ridge end up in different oceans. Two pendulums started with energies just below and just above 1 do qualitatively different things forever, one swinging back and forth, the other going round and round.

On the separatrix, `p²/2 = 1 + cos q = 2cos²(q/2)`, so `p = ±2cos(q/2)`. This orbit leaves the saddle at `q = −π` and arrives at the saddle at `q = π`, which is the same physical point. An orbit that connects a saddle to itself is called *homoclinic*. The angles `−π` and `π` describe the same position because `θ` is an angle: the natural phase space is a cylinder, the `(q, p)` plane rolled up so that the lines `q = −π` and `q = π` are glued together. On the cylinder each branch of the separatrix is a loop that leaves the single saddle point and returns to it, and each rotation is a loop that winds once around the cylinder. To solve for `q(t)` on the upper branch, set `u = q/2`. Then `u̇ = q̇/2 = p/2 = cos u`, an equation whose variables separate, `du/cos u = dt`, and integrating both sides gives

    ∫ du / cos u = ln(sec u + tan u) = ln tan(π/4 + u/2) = t.

Starting from `q = 0` at `t = 0`, this gives `tan(π/4 + q/4) = e^t`, that is

    q(t) = 4 arctan(eᵗ) − π.

As `t → ∞`, `q → π` but never reaches it: using `arctan x = π/2 − arctan(1/x)`, the remaining distance is `π − q = 4 arctan(e^{−t}) ≈ 4e^{−t}`. The approach is exponential, at the rate set by the stable eigenvalue `λ = −1`.

**Example 5.4** (riding the separatrix). Start RK4 with `h = 10⁻³` at `(q, p) = (0, 2)`, exactly on the separatrix, and compare with the closed form:

```text
--- Example 5.4: riding the separatrix
start (0, 2), E = 1.0; RK4 h = 1e-3 vs theta = 4 arctan(e^t) - pi:
  t =  5.0  theta = 3.1146412735  exact 3.1146412735  pi - theta = 2.695e-02  error -5.3e-15
  t = 10.0  theta = 3.1414110539  exact 3.1414110539  pi - theta = 1.816e-04  error -6.2e-13
  t = 15.0  theta = 3.1415914299  exact 3.1415914300  pi - theta = 1.224e-06  error -9.2e-11
  t = 20.0  theta = 3.1415926317  exact 3.1415926453  pi - theta = 8.245e-09  error -1.4e-08
```

The error is at rounding level at `t = 5` and then grows by a factor of about 150 every five time units, which is `e⁵`: a growth rate of exactly 1, the unstable eigenvalue of the saddle. Any error along the unstable direction is amplified like `eᵗ`, so the computed orbit inevitably peels away from the separatrix. This is the book's first glimpse of *sensitive dependence on initial conditions*, here confined to one orbit; in [Chapter 8](08-lorenz.md) it covers a whole attractor. The seed of the error is rounding: [§1.1.2](01-floating-point.md#112-the-rounding-model) showed that every operation commits a relative error of at most `u`, and here each such error with a component along the unstable eigenvector `(1, 1)` is amplified rather than forgotten. Near a center, errors are carried around with the orbit without exponential growth; near a saddle, they grow exponentially.

#### Exercises

**Exercise 5.4.** Verify by differentiation that `q(t) = 4 arctan(eᵗ) − π` satisfies `q̈ = −sin q`, and show that `p = q̇ = 2 sech t`.

<details><summary>Answer</summary>

`q̇ = 4eᵗ/(1 + e^{2t}) = 2/cosh t = 2 sech t`. Then `q̈ = −2 sech t tanh t`. With `q/2 + π/2 = 2 arctan(eᵗ)` one finds `cos(q/2) = sech t` and `sin(q/2) = tanh t`, so `sin q = 2 sin(q/2) cos(q/2) = 2 tanh t sech t = −q̈`.

</details>

**Exercise 5.5.** Add linear damping, `θ̈ = −γθ̇ − sin θ`. Find the eigenvalues at both fixed points. Does the top remain a saddle?

<details><summary>Answer</summary>

`λ² + γλ + cos q* = 0`. At the top, `λ = (−γ ± √(γ² + 4))/2`: one positive and one negative real root for every `γ`, so the top is always a saddle. At the bottom, `λ = (−γ ± √(γ² − 4))/2`: a stable spiral for `γ < 2`, a stable node for `γ > 2`.

</details>

## 5.2 The Period as an Elliptic Integral

Energy conservation reduces the motion to a single quadrature, whose singular integrand a change of variables turns into the elliptic integral `K(k)`. Turning a differential equation into an integral in this way is called *reduction to quadrature*. It works because the pendulum has one degree of freedom and one conserved quantity: the energy fixes the speed at every angle, and the elapsed time is then a sum of distance divided by speed.

### 5.2.1 From Energy to K(k)

For a libration of amplitude `θ₀ < π`, the fall from `θ₀` to `0` takes a quarter period.

#### The Quarter-Period Integral

Why a quarter? The equation is unchanged under time reversal, `t → −t`, and under reflection, `θ → −θ`. Time reversal makes the rise from `0` to `θ₀` a mirror image of the fall from `θ₀` to `0`, and reflection makes the half swing on the negative side a copy of the one on the positive side, so a full period consists of four identical legs.

At the turning point `θ̇ = 0`, so `E = −cos θ₀`. Energy conservation then gives `θ̇²/2 − cos θ = −cos θ₀`, that is `|θ̇| = √(2(cos θ − cos θ₀))`. Since `dt = dθ/|θ̇|`,

    T/4 = ∫₀^{θ₀} dθ / √(2(cos θ − cos θ₀)).

The integrand blows up where the pendulum stops. Since `cos θ − cos θ₀ ≈ sin θ₀ (θ₀ − θ)` near `θ₀`, the singularity is `(θ₀ − θ)^{−1/2}`: integrable, but disastrous for quadrature rules that assume smoothness. A ball thrown straight up behaves the same way at the top of its flight. It moves very slowly there and spends a long time per centimetre, yet the total time is finite, because its speed vanishes only like the square root of the distance to the apex. The time per unit angle, `1/|θ̇|`, is infinite at the turning point; the total time is not.

**Example 5.5** (quadrature against the turning-point singularity). Apply the midpoint rule with `N` equal subintervals directly to the integral above, at `θ₀ = 1`:

```text
--- Example 5.5: quadrature against the turning-point singularity
theta0 = 1, midpoint rule in theta on the quarter-period integral:
       N    T estimate      error     error ratio
      10    6.11114358   5.888e-01   
     100    6.51349333   1.865e-01   3.158
    1000    6.64099617   5.898e-02   3.162
   10000    6.68132444   1.865e-02   3.162
  100000    6.69407762   5.898e-03   3.162
  exact 4K(sin 0.5) = 6.69997566; sqrt(10) = 3.162
```

Each tenfold increase of `N` reduces the error by only `√10 = 3.162`: the error is proportional to `N^{−1/2}`. The reason is the last subinterval, of width `Δ = θ₀/N`. There the exact integral of `(θ₀ − θ)^{−1/2}` is `2√Δ`, while the midpoint sample gives `Δ·(Δ/2)^{−1/2} = √2·√Δ`. The mismatch is `O(√Δ)`: a hundred thousand evaluations buy three digits. In the terms of [§1.3.1](01-floating-point.md#measuring-the-order), the observed order is `p = 1/2`. On a smooth integrand the same midpoint rule is second order, and ten times as many points would buy two digits instead of half of one. Nothing is wrong with the rule; its error analysis assumes bounded derivatives, and the turning point violates that assumption at one end of the interval.

#### The Substitution sin(θ/2) = k sin φ

The cure is a change of variables that absorbs the singularity. Use the half-angle identity `cos θ = 1 − 2sin²(θ/2)` to write

    cos θ − cos θ₀ = 2(sin²(θ₀/2) − sin²(θ/2)).

Now define the *modulus* `k = sin(θ₀/2)` and a new variable `φ` by `sin(θ/2) = k sin φ`. As `θ` runs from `0` to `θ₀`, `φ` runs from `0` to `π/2`. The new variable has a simple meaning. For small amplitude `sin(θ/2) ≈ θ/2` and `k ≈ θ₀/2`, so the substitution reads `θ ≈ θ₀ sin φ`: `φ` is the phase angle of the harmonic oscillator, the angle on the reference circle whose projection is the motion. Equal steps in `φ` place points densely near the turning point, where the pendulum lingers, and sparsely near the bottom, where it moves fast. That is exactly the allocation a singular integrand needs. Then

    cos θ − cos θ₀ = 2k²(1 − sin²φ) = 2k² cos²φ.

Differentiating the substitution gives `(1/2) cos(θ/2) dθ = k cos φ dφ`, and `cos(θ/2) = √(1 − k² sin²φ)`, so

    dθ = 2k cos φ dφ / √(1 − k² sin²φ).

Putting the pieces together, the factor `2k cos φ` cancels between numerator and the square root `√(4k² cos²φ)`:

    T/4 = ∫₀^{π/2} dφ / √(1 − k² sin²φ) ≡ K(k),

so `T = 4K(k)` (Landau and Lifshitz 1976), with `K` the *complete elliptic integral of the first kind*. Its integrand is smooth for `k < 1`. Two checks: as `k → 0`, `K → π/2` and `T → 2π = T₀`; as `θ₀ → π`, `k → 1` and the integrand becomes `1/cos φ`, whose integral diverges, so the period becomes infinite on the separatrix.

The substitution is the integral counterpart of the stable rewritings of [§1.2.2](01-floating-point.md#122-condition-numbers-and-stable-rewriting): the quantity is unchanged, but a form that is hard to evaluate becomes one that is easy. In Chapter 1 the enemy was cancellation; here it is a singularity, and the change of variables removes it analytically, before a single number is computed.

**Example 5.6** (period against amplitude). The program evaluates `T = 4K(k)` with the AGM of Section 5.3.1 and checks every value against a 2048-point rectangle rule:

```text
--- Example 5.6: period against amplitude
  theta0      k = sin(theta0/2)   T = 4K(k)     T/T0
  0.1000      0.049979             6.287115    1.000625
  1.0000      0.479426             6.699976    1.066334
  1.5708      0.707107             7.416299    1.180341
  2.0000      0.841471             8.349753    1.328904
  3.0000      0.997495            16.155539    2.571234
```

At `θ₀ = 0.1` the period is 0.06% longer than `2π`; the small-angle approximation is excellent. At `θ₀ = 2` the true period is 33% longer than `T₀`, and at `θ₀ = 3` it is 2.57 times the linear one.

The table records the failure of *isochronism*, the independence of the period from the amplitude. Every normal mode of [Chapter 4](04-normal-modes.md#modal-coordinates-and-energy-mode-by-mode) oscillates at its own fixed frequency however strongly it is excited, which is why a linear system can be decomposed once and for all. The pendulum's frequency depends on how far it swings. This is why a pendulum clock gains or loses time when the swing of its pendulum changes, and why clockmakers keep that swing small and steady. The growth is gentle at first and violent near `θ₀ = π`: the column `T/T₀` changes by a few percent up to `θ₀ = 1` and then climbs steeply.

#### Exercises

**Exercise 5.6.** For a rotating orbit, `E > 1`. Show that one full revolution takes `T = 2K(1/κ)/κ` with `κ² = (E + 1)/2 > 1`. Evaluate it for `E = 2`.

<details><summary>Answer</summary>

`θ̇² = 2(E + cos θ) = 2(E + 1 − 2sin²(θ/2)) = 4(κ² − sin²(θ/2))`. With `φ = θ/2`, the time for `θ` to advance by `2π` is `∫₀^π dφ / √(κ² − sin²φ) = (1/κ)∫₀^π dφ/√(1 − sin²φ/κ²) = 2K(1/κ)/κ`. For `E = 2`, `κ = √1.5`, and `T = 3.3132763405`, which a direct RK4 integration reproduces to ten digits.

</details>

**Exercise 5.7.** At `θ₀ = π/2`, `k = 1/√2`. Use the closed form `K(1/√2) = Γ(1/4)²/(4√π)` (see Example 5.9) to compute `T/T₀`.

<details><summary>Answer</summary>

`T/T₀ = 4K/(2π) = 2K/π = Γ(1/4)²/(2π^{3/2}) = 1.18034`, matching the table in Example 5.6.

</details>

### 5.2.2 Checking the Elliptic Formula by Simulation

The course verifies `T = 4K(k)` by brute force: integrate the motion and time it. The test repays a careful error analysis. Timing a simulated motion is a measurement in the experimental sense, with systematic errors from three sources: the integrator, the location of the event between two steps, and the clock itself. This section separates them.

#### The Course's Measurement

`pendulum_period()` in `main.c` releases the pendulum from rest at `θ₀`, takes RK4 steps of `dt = 10⁻⁴` until `θ` changes sign, and locates the crossing by linear interpolation. The time to reach `θ = 0` is a quarter period:

```c
if (th_new <= 0.0) {
    t += dt * th / (th - th_new);   /* linear interp to the crossing */
    return 4.0 * t;
}
```

The AGM routine it is compared with is equally short:

```c
static double elliptic_K(double k)     /* AGM: K = pi / (2 * AGM(1, k')) */
{
    double a = 1.0, b = sqrt(1.0 - k * k);
    for (int i = 0; i < 60 && fabs(a - b) > 1e-15; i++) {
        double an = 0.5 * (a + b);
        b = sqrt(a * b);
        a = an;
    }
    return M_PI / (2.0 * a);
}
```

**Example 5.7** (the course's simulated periods). Calling both functions at the four amplitudes of `demo_pendulum()`:

```text
--- Example 5.7: the course's simulated periods
  theta0   pendulum_period()   4*elliptic_K()    rel. difference   with t = n*dt
  0.1      6.2871145493       6.2871145493      -1.08e-13         -8.77e-15
  1.0      6.6999756644       6.6999756644      -1.04e-13         -4.00e-15
  2.0      8.3497529269       8.3497529269      -4.44e-15         +4.88e-15
  3.0      16.1555393724       16.1555393724      +9.97e-13         +2.49e-14
```

The course checks agreement to 0.01%; the actual agreement is `10⁻¹³` to `10⁻¹²`. A loose tolerance hides how good a method is. Most of what remains is not truncation error at all. `pendulum_period()` advances its clock with `t += dt`, and tens of thousands of rounded additions accumulate an error of order `10⁻¹²` ([Chapter 1](01-floating-point.md)). Computing the elapsed time as `n·dt` instead, the last column, brings the agreement down to `10⁻¹⁴`. This is the drift of [§1.5.1](01-floating-point.md#151-adding-many-numbers), where adding the same small constant over and over to a growing sum went wrong by far more than a single rounding error: `10⁻⁴` is not exactly representable, and each addition to a growing clock rounds in the same direction for long stretches.

#### Error Budget of the Timing Method

A clock that ticks only once per step has to read the crossing time between two ticks, and interpolation is that reading between the tick marks. Two approximations enter: the RK4 trajectory, with global error `O(dt⁴)`, and the interpolation of the crossing. Linear interpolation has error `−(dt²/2) s(1 − s) θ̈`, with `s ∈ [0, 1]` the fractional position in the step. At the crossing `θ̈ = −sin 0 = 0`, so the error is only `O(dt³)`, with a prefactor that depends on `s`. Geometrically the crossing is an inflection point of `θ(t)`: the curve is nearly straight there, so a straight chord fits it unusually well. The bottom is a lucky choice of event. Timing the crossing of any other angle, where `θ̈ ≠ 0`, would leave an interpolation error of `O(dt²)`, far larger than the integrator's `O(dt⁴)`. A *cubic Hermite* interpolant, which also uses the velocities at both ends of the step, is accurate to `O(dt⁴)` and isolates the integrator's error.

**Example 5.8** (error budget of the timing method). At `θ₀ = 1`, compare both crossing rules over a range of steps:

```text
--- Example 5.8: error budget of the timing method
theta0 = 1, error of the measured period:
    dt        linear crossing   cubic Hermite crossing   Hermite ratio
  0.10000    -5.862e-05        +3.901e-06
  0.05000    +2.461e-07        +2.411e-07               16.18
  0.02500    +1.247e-08        +1.500e-08               16.07
  0.01250    +3.028e-10        +9.356e-10               16.04
  0.00625    -9.954e-11        +5.843e-11               16.01
theta0 = 3 at dt = 1e-4: 40389 RK4 steps for a quarter period
```

With the Hermite crossing the error falls by 16 per halving of `dt`, the signature of a fourth-order method. With linear interpolation the error jumps around and changes sign, as the `s`-dependent term mixes in; it stays below `dt³`. At `dt = 10⁻⁴` both truncation errors are far below the rounding floor of Example 5.7. Five AGM steps are vastly cheaper than the 40,389 RK4 steps a quarter period takes at `θ₀ = 3`.

The Hermite column is the observed-order test of [§3.1.2](03-ode-integrators.md#measuring-the-global-order) applied to a derived quantity. A ratio of 16 per halving means order 4, the global order of RK4: once the event is located accurately enough not to spoil it, the measured period inherits the integrator's order.

#### Exercises

**Exercise 5.8.** Show that the linear-interpolation error in the crossing time is `O(dt³)` when `θ̈ = 0` at the crossing, and estimate its size in terms of `θ⃛` and `θ̇`.

<details><summary>Answer</summary>

Near the crossing time `t*`, `θ(t) ≈ θ̇*(t − t*) + θ⃛*(t − t*)³/6`. The interpolation error in `θ` is `−(dt²/2)s(1 − s)θ̈(ξ)` with `θ̈(ξ) ≈ θ⃛*(ξ − t*) = O(dt)`, so it is `O(dt³ θ⃛)`. Dividing by the slope `θ̇*` converts it to a time error `O(dt³ θ⃛/θ̇)`.

</details>

**Exercise 5.9.** (Numerical.) Run `period_rk4()` at `θ₀ = 3.1` with `dt = 10⁻²`. How many steps does it take, and how does the error compare with `θ₀ = 1` at the same step? Explain using Section 5.4.2.

<details><summary>Answer</summary>

`T = 21.04`, so the quarter period takes 526 steps. The error is `−1.1×10⁻⁸`, about twenty times the `5.9×10⁻¹⁰` at `θ₀ = 1`: the trajectory lingers near the unstable top, where errors along the unstable direction are amplified like `eᵗ` (Example 5.4), and the time spent there grows like `ln(1/δ)`.

</details>

## 5.3 Computing K(k): the AGM and Spectral Quadrature

Two ways to evaluate `K(k)` to full precision, the arithmetic–geometric mean and the rectangle rule, both converge astonishingly fast. This sub chapter explains why. The two are very different in spirit. The AGM is an iteration on two numbers that has, on its face, nothing to do with integrals; the rectangle rule is the most naive quadrature imaginable. Each turns out to exploit a hidden structure of `K`, an invariance in the first case and periodicity with analyticity in the second.

### 5.3.1 The Arithmetic–Geometric Mean

For positive `a₀ ≥ b₀` the *arithmetic–geometric mean* (AGM) iteration is

    aₙ₊₁ = (aₙ + bₙ)/2,    bₙ₊₁ = √(aₙbₙ).

By the inequality of arithmetic and geometric means, `bₙ ≤ bₙ₊₁ ≤ aₙ₊₁ ≤ aₙ`, so `aₙ` decreases, `bₙ` increases, and both converge to a common limit `M(a₀, b₀)`. The inequality has a geometric picture. A rectangle with sides `a` and `b` has the same perimeter as the square of side `(a + b)/2` and the same area as the square of side `√(ab)`. Of all rectangles with a given perimeter the square has the largest area, so `√(ab) ≤ (a + b)/2`, with equality only when the rectangle already is a square.

#### Gauss's Identity

Define

    I(a, b) = ∫₀^{π/2} dφ / √(a² cos²φ + b² sin²φ).

Gauss found that `I` is unchanged by one AGM step. It helps to think of `I` as a conserved quantity of the iteration, the way `H` is conserved by the pendulum's flow: each step moves the pair `(a, b)` but leaves `I(a, b)` fixed, and at the end of the iteration, where `a = b`, the integral is trivial. The strategy is the one already used for the period itself: find what does not change, then evaluate it where that is easy. Proof: first, `t = b tan φ` turns the integral into `I(a, b) = ∫₀^∞ dt / √((a² + t²)(b² + t²))`, which is half the same integral over the whole real line. Then substitute `t = (x − ab/x)/2`, which maps `x ∈ (0, ∞)` onto `t ∈ (−∞, ∞)`. With `a₁ = (a + b)/2` and `b₁ = √(ab)`, direct expansion gives

    t² + a₁² = (x² + a²)(x² + b²)/(4x²),    t² + b₁² = (x + ab/x)²/4,
    dt = (x + ab/x) dx/(2x),

and the integrand becomes `2 dx/√((x² + a²)(x² + b²))`. Hence `I(a₁, b₁) = I(a, b)`. Repeating the step, `I(a, b) = I(M, M) = (π/2)/M`. Finally, `cos²φ + k′² sin²φ = 1 − k² sin²φ` with the *complementary modulus* `k′ = √(1 − k²)`, so `K(k) = I(1, k′)` and

    K(k) = π / (2 M(1, k′)).

For the pendulum, `k′ = √(1 − sin²(θ₀/2)) = cos(θ₀/2)`. Computing it as a cosine, rather than from `k` by the square root, avoids the cancellation that Exercise 5.11 exposes.

**Example 5.9** (Gauss's identity checked). Two independent values are known in closed form: `K(0) = π/2` and the lemniscatic case `K(1/√2) = Γ(1/4)²/(4√π)`. The program also evaluates `I(1, 0.25)` and `I(0.625, 0.5)`, which are related by one AGM step, by a 256-point rectangle rule:

```text
--- Example 5.9: Gauss's identity checked
K(0)       = 1.570796326794897   pi/2 = 1.570796326794897
K(1/sqrt2) = 1.854074677301372   Gamma(1/4)^2/(4 sqrt(pi)) = 1.854074677301372
I(1, 0.25) = 2.801206084665205   I(0.625, 0.5) = 2.801206084665205   pi/(2 AGM) = 2.801206084665204
```

The closed forms are reproduced to 16 digits, and the integrals agree with `π/(2M)` to one unit in the last place.

#### Quadratic Convergence

Let `eₙ = aₙ − bₙ` be the gap. Then

    eₙ₊₁ = (aₙ + bₙ)/2 − √(aₙbₙ) = (√aₙ − √bₙ)²/2 = (aₙ − bₙ)² / (2(√aₙ + √bₙ)²),

using `√a − √b = (a − b)/(√a + √b)`. Near convergence `aₙ ≈ bₙ ≈ M`, so `eₙ₊₁ ≈ eₙ²/(8M)`: the gap is squared at every step. This is *quadratic convergence*, the same rate as Newton's method; the number of correct digits doubles per iteration.

Quadratic convergence is easiest to appreciate against the rates met earlier in the book:

| process | the error per step is | correct digits per step |
|---|---|---|
| bisection ([§2.4.2](02-linear-algebra.md#242-sturm-sequences-and-bisection)) | halved | grow by one bit |
| AGM, Newton's method | squared | double |
| Rayleigh-quotient iteration ([§2.3.3](02-linear-algebra.md#233-rayleigh-quotient-iteration)) | cubed | triple |

A linearly convergent method such as bisection gains a fixed number of digits per step, so the cost grows in proportion to the number of digits wanted. A quadratically convergent one needs only a handful of steps once it is close, and each further step doubles what it has. The catch is the phrase "once it is close": the squaring law holds near the limit, and the first steps from a poor start can be slow, as the next example shows.

**Example 5.10** (quadratic convergence of the AGM). The hardest case in the course is `θ₀ = 3`, where `k′ = cos 1.5 = 0.0707` and `a₀/b₀ ≈ 14`:

```text
--- Example 5.10: quadratic convergence of the AGM
k = sin(1.5), k' = 0.070737: |a_n - b_n| = 9.3e-01 2.7e-01 2.3e-02 1.7e-04 9.8e-09   (5 iterations)
  n   a_n - b_n          (a-b)^2/(2(sqrt a + sqrt b)^2) from step n-1
  1   2.694039e-01       2.694039e-01
  2   2.332179e-02       2.332179e-02
  3   1.748137e-04       1.748137e-04
  4   9.822055e-09       9.822055e-09
  5   0.000000e+00       3.100676e-17
```

The first step only reduces the gap from 0.93 to 0.27, as the means start far apart; then the exponents double: `2.3×10⁻²`, `1.7×10⁻⁴`, `9.8×10⁻⁹`, then below `10⁻¹⁶`. Five iterations give full double precision even this close to the separatrix, and the gap identity holds to all printed digits at every step until the gap itself reaches rounding level.

#### Brent–Salamin: π from the AGM

The same iteration powers the fastest known algorithms for `π`. The key is *Legendre's relation*, an identity that links `K`, its companion `E` (the complete elliptic integral of the second kind) and their complementary values to `π/2`. Both `K` and `E` can be computed by the AGM, so `π` can be too, and it inherits the quadratic convergence. Brent (1976) and Salamin (1976) independently combined the AGM with Legendre's relation between elliptic integrals of the first and second kind into the iteration

    a₀ = 1,  b₀ = 1/√2,  t₀ = 1/4,  p₀ = 1,
    aₙ₊₁ = (aₙ + bₙ)/2,  bₙ₊₁ = √(aₙbₙ),
    tₙ₊₁ = tₙ − pₙ(aₙ − aₙ₊₁)²,  pₙ₊₁ = 2pₙ,
    πₙ = (aₙ + bₙ)²/(4tₙ).

**Example 5.11** (Brent–Salamin: π from the AGM).

```text
--- Example 5.11: Brent-Salamin: pi from the AGM
  n   pi_n                  pi_n - pi
  1   3.1405792505221686    -1.01e-03
  2   3.1415926462135428    -7.38e-09
  3   3.1415926535897940    +8.88e-16
  4   3.1415926535897940    +8.88e-16
```

The errors go `10⁻³`, `7×10⁻⁹`, then rounding: three iterations exhaust double precision. In multiple-precision arithmetic this is how `π` has been computed to billions of digits; see Borwein and Borwein (1987).

#### Exercises

**Exercise 5.10.** Prove that `bₙ ≤ bₙ₊₁ ≤ aₙ₊₁ ≤ aₙ` and conclude that both sequences converge to the same limit.

<details><summary>Answer</summary>

`aₙ₊₁ − bₙ₊₁ = (√aₙ − √bₙ)²/2 ≥ 0`. Also `aₙ₊₁ = (aₙ + bₙ)/2 ≤ aₙ` and `bₙ₊₁ = √(aₙbₙ) ≥ √(bₙbₙ) = bₙ`. So `aₙ` is decreasing and bounded below by `b₀`, `bₙ` is increasing and bounded above by `a₀`; both converge. Since `eₙ₊₁ ≤ eₙ/2` (because `aₙ₊₁ − bₙ₊₁ ≤ aₙ₊₁ − bₙ = eₙ/2`), the limits coincide.

</details>

**Exercise 5.11.** Estimate how many AGM steps are needed for `θ₀ = π − 10⁻⁸`. (Compute `k′ = sin(δ/2)` directly; why not `√(1 − k²)`?)

<details><summary>Answer</summary>

Here `k′ = 5×10⁻⁹`. While `a/b` is large, each step roughly replaces the ratio `a/b` by its square root (`a₁/b₁ ≈ √(a/b)/2`), so about `log₂ log₂(1/k′) ≈ 5` steps bring the ratio near 1; then quadratic convergence takes 3 or 4 more. The program counts 8 iterations: the cost barely depends on the distance to the separatrix. `√(1 − k²)` with `k` within `10⁻¹⁷` of 1 returns rounding noise (catastrophic cancellation).

</details>

### 5.3.2 Spectral Accuracy of the Rectangle Rule

The simplest quadrature rule of all is also exponentially accurate for `K`, and the reason is a theme that runs through the book.

#### Periodic Integrands and Aliasing

The integrand `f(φ) = (1 − k² sin²φ)^{−1/2}` has period `π` and is even, so `K = (1/2)∫₀^π f(φ) dφ`. The `N`-point *rectangle rule* over one period samples `f` at `φⱼ = πj/N`:

```c
static double K_rect(double k, int N)
{
    double s = 0.0;
    for (int j = 0; j < N; j++) {
        double sp = sin(M_PI * j / N);
        s += 1.0 / sqrt(1.0 - k * k * sp * sp);
    }
    return 0.5 * M_PI / N * s;
}
```

For a periodic function this coincides with the trapezoid rule, because the two half-weighted endpoints are the same point. To analyse it, expand `f` in its Fourier series, `f(φ) = Σₘ cₘ e^{2imφ}`. The exact integral over a period is `πc₀`. The rule gives

    (π/N) Σⱼ f(φⱼ) = π Σₘ cₘ · (1/N) Σⱼ e^{2πimj/N}.

The inner sum is 1 when `N` divides `m` and 0 otherwise. So the rule returns `π(c₀ + c_N + c_{−N} + c_{2N} + …)`, and its error is the sum of the *aliased* coefficients `c_{±N}, c_{±2N}, …`: the high frequencies that the grid cannot distinguish from a constant, exactly as in the sampling of a signal.

The wagon wheels in old films show the same effect: a wheel turning at nearly a multiple of the frame rate seems to stand still, because the camera always catches it in the same position. Sampling `N` times per period, the rectangle rule cannot tell `e^{2iNφ}` from the constant 1, so it counts `c_N` as part of the mean. [§4.3.2](04-normal-modes.md#the-brillouin-zone-is-a-nyquist-band) met the identical fact in space: on a lattice, wavenumbers that differ by `2π` give the same displacements at every site.

**Example 5.12** (the rectangle rule for K). The program measures the error against the AGM value at `θ₀ = 1` and `θ₀ = 3`:

```text
--- Example 5.12: the rectangle rule for K
   N    theta0=1      theta0=3
    4   1.66e-05      3.01e+00
    8   2.15e-10      9.24e-01
   16   0.00e+00      1.78e-01
   32   4.44e-16      1.24e-02
   64   6.66e-16      9.47e-05
  128   4.44e-16      7.75e-09
  256   0.00e+00      8.88e-16
```

At `θ₀ = 1`, eight points give ten digits and sixteen points give all of them. At `θ₀ = 3` convergence starts slowly, then the error is roughly squared at each doubling of `N` (`1.2×10⁻²`, `9.5×10⁻⁵`, `7.8×10⁻⁹`): it falls geometrically in `N`. This is *spectral* (exponential) convergence, in contrast to the `N^{−2}` that the Euler–Maclaurin formula gives on a non-periodic interval; on a periodic function all its endpoint corrections cancel (Trefethen and Weideman 2014).

The reason is worth stating in words. The trapezoid rule's error on an interval comes from the ends: the Euler–Maclaurin formula writes it as a series in `h²`, `h⁴`, … whose coefficients are differences of the odd derivatives of `f` between the two endpoints. On a periodic function the two endpoints are the same point, so every term of the series vanishes, and what remains, the aliased coefficients, is smaller than any power of `h`. A running track has no ends to correct for. The quadrature rates of this chapter line up as follows:

| integrand and rule | error with `N` points | what limits it |
|---|---|---|
| midpoint in `θ` (Example 5.5) | `∝ N^{−1/2}` | square-root singularity at the turning point |
| trapezoid, smooth non-periodic integrand | `∝ N^{−2}` | endpoint terms of Euler–Maclaurin |
| rectangle, periodic integrand in `φ` | `≈ e^{−2dN}` | complex singularity at distance `d` |

The first two rates are algebraic, powers of `N`, and the observed-order test of [§1.3.1](01-floating-point.md#measuring-the-order) measures them. The last has no order at all: its error falls faster than any power of `1/N`, and the observed order computed from successive doublings keeps increasing as `N` grows.

#### The Analyticity Strip

How fast do the coefficients `cₘ` decay? If `f` extends to an analytic function in the strip `|Im φ| < d`, one can shift the contour of the Fourier integral `cₘ = (1/π)∫ f(φ) e^{−2imφ} dφ` to `Im φ = −d′` for any `d′ < d`, which multiplies the integrand by `e^{−2md′}`. So `|cₘ| ≲ e^{−2md}`, and the rectangle rule error is about `e^{−2dN}`.

The factor comes from the exponential. On the shifted line `φ = x − id′` the Fourier factor becomes `e^{−2im(x − id′)} = e^{−2imx} e^{−2md′}`, whose modulus is `e^{−2md′}` for `m > 0` (for `m < 0`, shift the other way). Cauchy's theorem guarantees that the shift does not change the integral as long as no singularity is crossed, and periodicity makes the contributions of the two vertical sides of the shifted rectangle cancel. The wider the strip, the further the contour can be pushed and the faster the coefficients decay.

One can think of the strip width as a hidden smoothness budget. Nothing on the real axis reveals it: at `θ₀ = 3` the integrand is finite and infinitely differentiable for every real `φ`. But its singularities sit just off the axis, like rocks just below a calm water surface, and they decide how many Fourier modes are needed to describe it.

The integrand is singular where `k² sin²φ = 1`, which has no real solution for `k < 1`. Off the axis, `sin(π/2 + iy) = cosh y`, so the nearest singularities are at

    φ = π/2 ± i·arccosh(1/k),    d = arccosh(1/k).

These are square-root branch points, where `f` behaves like `(φ − φ*)^{−1/2}`, not poles. The distinction affects the prefactor: for an inverse-square-root singularity the coefficients decay like `m^{−1/2} e^{−2md}`, so the error is `∝ N^{−1/2} e^{−2dN}`.

**Example 5.13** (the singularity distance sets the rate). At `θ₀ = 3`, `k = sin 1.5` and the strip is narrow:

```text
--- Example 5.13: the singularity distance sets the rate
singularity distance d = arccosh(1/k): 1.3652 (theta0=1), 0.0709 (theta0=3)
  N    theta0=3 error   exp(-2dN)    ratio   ratio*sqrt(N)
   16  1.78e-01         1.04e-01     1.72    6.88
   32  1.24e-02         1.07e-02     1.16    6.55
   64  9.47e-05         1.15e-04     0.82    6.58
  128  7.75e-09         1.33e-08     0.59    6.62
```

The plain ratio of measured to predicted error drifts downward, but multiplied by `√N` it is constant to about 1% for `N ≥ 32`, exactly as the branch-point analysis predicts. At `θ₀ = 1` the strip is twenty times wider and eight points suffice. As `θ₀ → π`, `k → 1` and `d ≈ √(2(1 − k)) → 0`: the singularity pinches the real axis and convergence slows to a crawl. This is the quadrature-side signature of the divergence of the period (Section 5.4.2).

#### Gauss–Legendre versus the Rectangle Rule

*Gauss–Legendre* quadrature puts `N` nodes at the roots of the Legendre polynomial `P_N` and is exact for polynomials of degree `2N − 1`. For an analytic function its error is about `ρ^{−2N}`, where `ρ` measures the largest *Bernstein ellipse* (foci at the interval's ends, semi-axes summing to `ρ` half-lengths) inside which the function is analytic; see Trefethen (2013). Each rule is optimal for a particular class of functions. Gauss–Legendre integrates polynomials exactly, so its error is set by how well a polynomial approximates the integrand on the interval, which the Bernstein ellipse measures. The rectangle rule integrates trigonometric polynomials exactly, so its error is set by how well a short Fourier series approximates the integrand, which the strip measures. Which rule wins depends on which assumption the integrand satisfies.

**Example 5.14** (Gauss–Legendre against the rectangle rule). At `θ₀ = 1`, compare the rectangle rule with Gauss–Legendre applied to a full period `[0, π]` and to the quarter period `[0, π/2]`:

```text
--- Example 5.14: Gauss-Legendre against the rectangle rule
theta0 = 1, error in K with N nodes:
   N    rectangle [0,pi)   Gauss-Legendre [0,pi]   Gauss-Legendre [0,pi/2]
    4   1.66e-05           1.01e-03                3.67e-06
    8   2.15e-10           1.43e-06                5.24e-13
   16   0.00e+00           3.62e-12                0.00e+00
rate per node:  0.0652            0.2078 (rho 2.194)       0.0582 (rho 4.147)
per evaluation: 0.0043
```

On a full period Gauss–Legendre is much worse: the singularity at `π/2 + id` faces the middle of the interval, where the ellipse is thinnest, so `ρ = 2.19` and the rate per node is `0.21`, against `e^{−2d} = 0.065`. On the quarter period the singularity lies off the end, `ρ = 4.15`, and Gauss–Legendre edges ahead per node. But the rectangle rule's nodes are symmetric about `π/2`, so `N` nodes need only `N/2 + 1` function values; per evaluation its rate is `e^{−4d} = 0.0043`, an order of magnitude better than either Gauss rule. Gauss–Legendre ignores periodicity, so its error is set by the interval geometry, not by `e^{−2dN}`.

#### Exercises

**Exercise 5.12.** Show that `sin(x + iy) = sin x cosh y + i cos x sinh y`, and use it to find all complex zeros of `1 − k² sin²φ` for `0 < k < 1`.

<details><summary>Answer</summary>

`sin φ = ±1/k` must be real with modulus greater than 1, so `cos x sinh y = 0` with `y ≠ 0`, giving `x = π/2 + nπ`, and then `sin x cosh y = ±cosh y = ±1/k`. The zeros are `φ = π/2 + nπ ± i·arccosh(1/k)`.

</details>

**Exercise 5.13.** At `θ₀ = 3.14`, estimate how many rectangle-rule points are needed for an error of `10⁻¹⁵`, and test your estimate.

<details><summary>Answer</summary>

`k = sin 1.57`, `d = arccosh(1/k) = 7.96×10⁻⁴`, and `N ≈ ln(10¹⁵)/(2d) ≈ 21,700`. At `N = 32,768` the measured error is about `3×10⁻¹²`, a floor set by rounding: near `φ = π/2`, `1 − k² sin²φ` falls below `10⁻⁶` and is computed with cancellation, as is `k′ = √(1 − k²)` in the AGM reference. Writing `cos²φ + k′² sin²φ` with `k′ = cos(θ₀/2)` avoids it ([Chapter 1](01-floating-point.md)).

</details>

## 5.4 Beyond Small Oscillations: Series, Separatrix and the Exact Solution

We now extract the two limits of the elliptic integral, small amplitude and the separatrix, and then write down the motion itself. The elliptic integral contains everything, but in a form that hides the physics at the two ends. Near `θ₀ = 0` we want the corrections to the harmonic oscillator, in powers of the amplitude; near `θ₀ = π` we want the law by which the period blows up. Each limit has its own expansion and its own method, and the exact solution then shows what the motion looks like in between.

### 5.4.1 The Small-Amplitude Series

We compute the corrections to `T₀ = 2π` twice: by expanding `K`, and by a perturbation method that also works for problems without an exact solution.

#### Expanding K and Re-expanding in θ₀

Expand the integrand with the binomial series `(1 − x)^{−1/2} = Σₙ C(2n, n) xⁿ/4ⁿ` and integrate term by term with Wallis's formula `∫₀^{π/2} sin^{2n}φ dφ = (π/2) C(2n, n)/4ⁿ`:

    K(k) = (π/2) Σₙ [C(2n, n)/4ⁿ]² k^{2n} = (π/2)(1 + k²/4 + 9k⁴/64 + 25k⁶/256 + …).

Since `T/T₀ = 4K/(2π) = K/(π/2)`, the bracket is `T/T₀` as a series in `k²`. The modulus `k` is natural for the mathematics, but an experimenter measures the amplitude `θ₀`, and a physicist wants the departure from the oscillator's `2π` in terms of that amplitude. To express it in `θ₀`, substitute `k² = sin²(θ₀/2) = θ₀²/4 − θ₀⁴/48 + …`, so `k⁴ = θ₀⁴/16 + …`. Collecting powers,

    T/T₀ = 1 + (1/4)(θ₀²/4 − θ₀⁴/48) + (9/64)(θ₀⁴/16) + …
         = 1 + θ₀²/16 + (−1/192 + 9/1024) θ₀⁴ + …
         = 1 + θ₀²/16 + 11θ₀⁴/3072 + …,

because `−1/192 + 9/1024 = (−16 + 27)/3072`. Carrying the same bookkeeping further gives

    T/T₀ = 1 + θ₀²/16 + 11θ₀⁴/3072 + 173θ₀⁶/737280 + 22931θ₀⁸/1321205760 + …

The first correction, `θ₀²/16`, is the classic statement that the pendulum is not *isochronous* (amplitude-independent) beyond lowest order: at 10° (`θ₀ = 0.175`) the period is already 0.19% long.

The sign of the correction has a simple explanation. Since `sin θ < θ` for `0 < θ < π`, the pendulum's restoring force is weaker than that of the linear spring with the same small-angle stiffness: the pendulum is a *softening* spring. A weaker pull means a slower swing, and the larger the amplitude, the more of each swing is spent where the spring is soft. A hardening spring, whose force grows faster than linearly, would carry the opposite sign and a period that shrinks with amplitude.

**Example 5.15** (the small-amplitude series). At `θ₀ = 0.5`:

```text
--- Example 5.15: the small-amplitude series
theta0 = 0.5: T/T0 = 1.015852531101, series to theta^6 = 1.015852461921 (diff 6.9e-08, next term 6.8e-08)
  term by term: 1  1.562500e-02  2.237956e-04  3.666348e-06
```

The terms fall by factors of 60 to 70, and the residual after the `θ₀⁶` term, `6.9×10⁻⁸`, equals the first omitted term, `6.8×10⁻⁸`.

#### Lindstedt–Poincaré Perturbation Theory

Suppose we did not know `K`. Expanding `sin θ ≈ θ − θ³/6` gives the *Duffing-type* equation `θ̈ + θ − θ³/6 = 0`. A naive expansion `θ = θ₀ cos t + θ₀³θ₃(t) + …` fails: the cubic term contains `cos³t = (3cos t + cos 3t)/4`, which drives `θ₃` at its own resonant frequency and produces a *secular term* `t sin t` that grows without bound. The true motion is periodic, with a shifted frequency.

The secular term is the mathematics of pushing a child on a swing in time with its natural frequency: a force at the resonant frequency feeds the motion steadily, and the response grows linearly in time. Here, though, the push is the motion's own nonlinearity, and the true motion does not grow. What has gone wrong is the expansion. A slightly shifted frequency, expanded in powers of the shift, produces exactly such a term:

    cos((1 + ε)t) = cos t − εt sin t + O(ε²t²).

The term `εt sin t` is not real growth. It is a phase error written in the wrong form, valid only while `εt ≪ 1`. The same thing happened to Verlet in [§3.4.2](03-ode-integrators.md#bounded-energy-growing-phase-error): a frequency that is off by `O(h²)` shows up as a position error that grows linearly in time, although the energy stays bounded.

The Lindstedt–Poincaré method builds the frequency shift in from the start. Let `τ = ωt` with `ω = 1 + θ₀²ω₂ + …` and `θ = θ₀θ₁(τ) + θ₀³θ₃(τ) + …`. The equation becomes `ω²θ″ + θ − θ³/6 = 0`, with primes for `d/dτ`. At order `θ₀`: `θ₁″ + θ₁ = 0`, so `θ₁ = cos τ`. At order `θ₀³`, the factor `ω² = 1 + 2θ₀²ω₂ + …` contributes `2ω₂θ₁″` and the cubic term contributes `θ₁³/6`. With `θ₁″ = −cos τ` and `cos³τ = (3cos τ + cos 3τ)/4`, the equation for the correction is

    θ₃″ + θ₃ = −2ω₂θ₁″ + θ₁³/6 = (2ω₂ + 1/8) cos τ + (1/24) cos 3τ.

The `cos τ` term is resonant and would produce a secular term, so its coefficient must vanish: `ω₂ = −1/16`. In words, the method spends the freedom in `ω` on keeping the expansion periodic, and the condition that removes the resonance is precisely what fixes the frequency shift. Hence `ω = 1 − θ₀²/16` and `T/T₀ = 1/ω ≈ 1 + θ₀²/16`, in agreement with the elliptic series. Inverting the series of the previous topic, the exact frequency is `ω = 1 − θ₀²/16 + θ₀⁴/3072 + …`, since `1/256 − 11/3072 = 1/3072`. (A fourth-order Lindstedt calculation that reproduced this would need the `θ⁵/120` term of `sin θ` as well.)

**Example 5.16** (Lindstedt–Poincaré frequency). Compare the exact `ω = 2π/T` with `1 − θ₀²/16`, and divide the residual by the predicted `θ₀⁴/3072`:

```text
--- Example 5.16: Lindstedt-Poincare frequency
  theta0   omega = 2pi/T     1 - theta0^2/16   residual*3072/theta0^4
  0.800    0.960124818983    0.960000000000   0.9361
  0.400    0.990008204290    0.990000000000   0.9845
  0.200    0.997500518832    0.997500000000   0.9962
  0.100    0.999375032521    0.999375000000   0.9990
  0.050    0.999843752034    0.999843750000   0.9998
```

The scaled residual tends to 1, confirming both orders. Lindstedt–Poincaré and its relatives (multiple scales, averaging) handle weakly nonlinear oscillators without exact solutions, such as those of [Chapter 6](06-coupled-systems.md); see Nayfeh (1973).

#### Exercises

**Exercise 5.14.** Verify the first three coefficients of the `k²` series of `K` against the AGM at `k = 0.1`.

<details><summary>Answer</summary>

`(π/2)(1 + 0.0025 + 1.40625×10⁻⁵ + 9.77×10⁻⁸) = 1.574745560333`, while the AGM gives `1.574745561517`. The difference, `1.2×10⁻⁹`, is the next term, `(π/2)(1225/16384)k⁸ = 1.17×10⁻⁹`.

</details>

**Exercise 5.15.** Solve the order-`θ₀³` Lindstedt equation for `θ₃` with `θ(0) = θ₀`, `θ′(0) = 0`, and find the amplitude of the third harmonic relative to the fundamental.

<details><summary>Answer</summary>

With `ω₂ = −1/16`, `θ₃″ + θ₃ = cos 3τ/24`. The particular solution is `A cos 3τ` with `(1 − 9)A = 1/24`, so `A = −1/192`; adding `cos τ/192` restores `θ₃(0) = 0`. The third harmonic is `−θ₀³/192`, i.e. `−θ₀²/192` relative to the fundamental. At `θ₀ = 0.2` this is `−2.083×10⁻⁴`, against the exact `−2.088×10⁻⁴` from Section 5.4.3.

</details>

### 5.4.2 Near the Separatrix

As `θ₀ → π` the period diverges logarithmically, a direct consequence of the saddle at the top.

#### The Logarithmic Divergence

Write `δ = π − θ₀`. Then `k′ = cos(θ₀/2) = sin(δ/2) ≈ δ/2 → 0`. Using `K = ∫₀^{π/2} dφ/√(cos²φ + k′² sin²φ)`, add and subtract `∫₀^{π/2} sin φ dφ/√(cos²φ + k′²)`. With `c = cos φ`, the subtracted integral is `∫₀¹ dc/√(c² + k′²) = arcsinh(1/k′) ≈ ln(2/k′)`, since `arcsinh x = ln(x + √(x² + 1)) ≈ ln 2x` for large `x`. The subtraction is chosen so that the subtracted integrand has the same `1/√(cos²φ + k′²)` behaviour near `φ = π/2` as the original but can be integrated in closed form. The remainder has a finite limit at `k′ = 0`:

    ∫₀^{π/2} (1 − sin φ)/cos φ dφ = ∫₀^{π/2} cos φ/(1 + sin φ) dφ = ln 2.

So `K ≈ ln(2/k′) + ln 2 = ln(4/k′)`, and

    T ≈ 4 ln(4/k′) ≈ 4 ln(8/δ).

Halving `δ` adds only `4 ln 2 ≈ 2.8` to the period.

A logarithm is the slowest of the common divergences, and this one is the inverse of the exponential approach to the saddle found in Example 5.4. There the distance to the top shrank by a factor `e` per unit time, so getting a factor `e` closer costs one unit of time. Read backwards: starting a factor `e` closer to the top buys about one more unit of time near it on each leg of the swing. The contrast with the oscillator of [Chapter 4](04-normal-modes.md) is stark. Its period is the same for every amplitude, while the pendulum's can be made as long as we like by starting close enough to the top.

**Example 5.17** (the logarithmic divergence).

```text
--- Example 5.17: the logarithmic divergence
  delta = pi - theta0     T = 4K          4 ln(8/delta)     T/(4 ln(8/delta)) - 1
  1e-01               17.53823371     17.52810654       +5.78e-04
  1e-02               26.73860569     26.73844691       +5.94e-06
  1e-04               45.15912769     45.15912765       +8.39e-10
```

The relative error of the asymptotic formula falls by about a hundred per factor of ten in `δ`; it is `O(δ²)` (up to a logarithm). At `δ = 10⁻⁴` the period is `45.16`, seven times `T₀`, and the formula is good to `10⁻⁹`.

#### Exponential Escape from the Top

Where does the time go? Near the top, write `ε = π − θ`. Then `ε̈ = −θ̈ = sin θ = sin ε ≈ ε`: the linearization at the saddle, with exponents `±1`. The general solution of `ε̈ = ε` is `Aeᵗ + Be^{−t}`; released from rest at `ε₀`, the two exponentials enter equally, `A = B = ε₀/2`, so the solution is `ε = ε₀ cosh t`, and the time to reach a fixed distance `ε₁` is

    t = arccosh(ε₁/ε₀) ≈ ln(2ε₁/ε₀).

Every factor of 1000 in `ε₀` adds `ln 1000 = 6.91`. A libration of amplitude `π − δ` visits the top twice per period, each visit an approach and a departure of about `ln(1/δ)`: four legs give `T ≈ 4 ln(1/δ) + const`, the coefficient found above.

**Example 5.18** (exponential escape from the top). The program integrates `ε̈ = sin ε` with RK4 from rest at `ε₀` until `ε = 0.01`:

```text
--- Example 5.18: exponential escape from the top
released from rest at pi - eps0, time to reach pi - 0.01 (RK4, h = 1e-3):
  eps0     escape time    arccosh(0.01/eps0)   increase
  1e-03    2.993225       2.993223
  1e-06    9.903490       9.903488            6.910264
  1e-09    16.811245       16.811243            6.907755
  1e-12    23.719000       23.718998            6.907755
  ln 1000 = 6.907755
```

The escape times match `arccosh(0.01/ε₀)` to about `2×10⁻⁶`, a small effect of the neglected `−ε³/6` term near `ε = 0.01`, and the increments converge to `ln 1000`. The first increment is slightly larger because `arccosh x` approaches `ln 2x` only for large `x`. The program integrates in the variable `ε` rather than `θ` for a reason explored in Exercise 5.18. In short, it is the lesson of [§1.2.1](01-floating-point.md#121-catastrophic-cancellation): a small quantity stored as the difference of two large ones, `π − θ`, inherits the rounding errors of the large ones.

#### Exercises

**Exercise 5.16.** On the separatrix, `θ(t) = 4 arctan(eᵗ) − π`. Show that the time to travel from `−π + δ` to `π − δ` is `2 ln cot(δ/4)`, and compare with the half period of the libration of amplitude `π − δ` at `δ = 10⁻³`.

<details><summary>Answer</summary>

`θ = π − δ` gives `arctan(eᵗ) = π/2 − δ/4`, so `eᵗ = cot(δ/4)`; by symmetry the full crossing takes `2 ln cot(δ/4) ≈ 2 ln(4/δ) = 16.588`. The half period is `2 ln(8/δ) = 17.974`. The difference is `2 ln 2 = 1.386`: the libration spends extra time turning around near `±(π − δ)`, where the separatrix solution never stops.

</details>

**Exercise 5.17.** The next term of the expansion is `K = Λ + (Λ − 1)k′²/4 + O(k′⁴Λ)` with `Λ = ln(4/k′)`. Check it at `δ = 0.1`.

<details><summary>Answer</summary>

`k′ = sin 0.05`, `Λ = 4.382443336`, and `Λ + (Λ − 1)k′²/4 = 4.384555602`, against the exact `K = 4.384558429`. The leading term alone is off by `2×10⁻³`; with the correction, by `3×10⁻⁶`, consistent with an `O(k′⁴Λ)` remainder.

</details>

**Exercise 5.18.** Integrate the escape problem of Example 5.18 in `θ` instead of `ε`, starting at `θ = π − 10⁻¹²`. What goes wrong?

<details><summary>Answer</summary>

Doubles near `π` are spaced `4.4×10⁻¹⁶` apart, so `π − 10⁻¹²` carries a relative error of order `10⁻⁴` in `ε`, and worse, the early increments `h²ε/2 ≈ 5×10⁻¹⁹` per step are smaller than half a unit in the last place of `θ` and are simply lost (absorption, [Chapter 1](01-floating-point.md)). The escape time comes out wrong by about `8×10⁻³`. Integrating the small quantity `ε` directly avoids both problems.

</details>

### 5.4.3 The Exact Solution and Its Spectrum

The substitution that gave the period also gives the motion, through the Jacobi elliptic functions, the nonlinear generalizations of sine and cosine.

#### Jacobi Elliptic Functions

The *incomplete* elliptic integral `F(φ, k) = ∫₀^φ dψ/√(1 − k² sin²ψ)` has an inverse, the *amplitude* `φ = am(u, k)`, and the Jacobi function `sn u = sin am u` (with `cn u = cos am u`). At `k = 0`, `sn u = sin u`; at `k = 1`, `sn u = tanh u`. `sn` has real period `4K`, imaginary period `2iK′` with `K′ = K(k′)`, and poles at `u = iK′ + 2mK + 2niK′`. The table sets `sn` beside the sine it generalizes:

| | `sin u` | `sn(u, k)` |
|---|---|---|
| inverse of | `∫₀ˣ dt/√(1 − t²)` | `∫₀ˣ dt/√((1 − t²)(1 − k²t²))` |
| real period | `2π` | `4K(k)` |
| imaginary period | none | `2iK′` |
| poles | none | at `iK′ + 2mK + 2niK′` |
| limits | | `sin u` at `k = 0`, `tanh u` at `k = 1` |

The first row explains why `sn` is the right generalization. The arcsine integral measures time along the harmonic oscillator's swing, and the elliptic integral (with `t = sin ψ` it becomes `F`) measures time along the pendulum's; each function is the inverse, giving position as a function of time. A function with two independent periods, one real and one imaginary, is called *doubly periodic*. The imaginary period is invisible on the real axis, but the next topic shows that it fixes the spectrum. The limit `k = 1` is the separatrix: there `sin(θ/2) = tanh t`, exactly the solution `q = 4 arctan(eᵗ) − π` of Exercise 5.4, and the real period has become infinite.

Repeating Section 5.2.1 with upper limit `φ` shows that the time from the bottom to the angle with `sin(θ/2) = k sin φ` is `F(φ, k)`, so `sin(θ/2) = k sn(t′, k)` with `t′` measured from the bottom. Released from rest at `θ₀` at `t = 0`, the pendulum reaches the bottom at `t = K`, and time-reversal symmetry gives

    θ(t) = 2 arcsin(k sn(K − t, k)).

To evaluate `sn` we reuse the AGM. The descending Landen scheme (Abramowitz and Stegun 1964, §16.4) runs the AGM forward, recording `cₙ = (aₙ₋₁ − bₙ₋₁)/2`, starts from `φ_N = 2^N a_N u`, and runs back with `φₙ₋₁ = (φₙ + arcsin((cₙ/aₙ) sin φₙ))/2`:

```c
double phi = ldexp(a[n] * u, n);
for (int j = n; j > 0; j--) phi = 0.5 * (phi + asin(c[j] / a[j] * sin(phi)));
return sin(phi);
```

**Example 5.19** (the exact solution through Jacobi sn). At `θ₀ = 2`, integrate with RK4 (`h = 10⁻³`) for 20 time units and compare with the closed form at every step:

```text
--- Example 5.19: the exact solution through Jacobi sn
theta0 = 2: theta(t) = 2 arcsin(k sn(K - t, k)), K = 2.0874382317
  t =  5.0   RK4 -1.6841244366   sn formula -1.6841244366
  t = 10.0   RK4 +0.7131481806   sn formula +0.7131481806
  t = 15.0   RK4 +0.6369476486   sn formula +0.6369476486
  t = 20.0   RK4 -1.6445675165   sn formula -1.6445675165
  max |difference| over 0 < t <= 20: 4.9e-14
```

The maximum difference over more than two periods is `5×10⁻¹⁴`. The program also confirms `sn(K) = 1` and the limits `k = 0` and `k = 1`.

#### The Fourier Spectrum and the Nome

The pendulum's motion has frequency `ω = π/(2K)` and contains all its odd harmonics, with amplitudes that follow from the Fourier series of `sn`:

    θ(t) = 8 Σₙ₌₀^∞ (−1)ⁿ qⁿ⁺¹ᐟ² / ((2n + 1)(1 + q²ⁿ⁺¹)) · cos((2n + 1)ωt),

with the *nome* `q = e^{−πK′/K}`. Only odd harmonics appear because `θ(t + T/2) = −θ(t)`.

Why do harmonics appear at all? Feed a pure tone `θ = θ₀ cos ωt` into the restoring force: `sin θ ≈ θ − θ³/6` contains `cos³ωt = (3cos ωt + cos 3ωt)/4`, a component at three times the frequency, the same identity that produced the secular term in Lindstedt's method. At the next order the new harmonic mixes with the old ones and generates higher harmonics still. A guitar amplifier driven into distortion does the same to a pure note, and a distortion that is odd, as `sin θ` is, produces only odd harmonics. A linear system cannot do this: in [§4.1.2](04-normal-modes.md#412-decoupling-modal-coordinates-and-energy) energy put into a mode stayed in that mode forever, and no new frequencies were ever created.

The decay rate has the same origin as in Section 5.3.2, now in the time domain. The poles of `sn(K − t)` lie a distance `K′` from the real `t` axis, so the coefficient of frequency `(2n + 1)ω` decays like `e^{−(2n+1)ωK′} = q^{n+1/2}`. For small amplitude `q ≈ k²/16 ≈ θ₀²/64` and the motion is nearly sinusoidal; as `θ₀ → π`, `q → 1` and the spectrum broadens without limit.

**Example 5.20** (the Fourier spectrum of θ(t)). Sample the sn solution at 256 points over one period at `θ₀ = 2`, take the discrete cosine coefficients, and compare with the series:

```text
--- Example 5.20: the Fourier spectrum of theta(t)
theta0 = 2: K = 2.087438, K' = 1.709198, nome q = exp(-pi K'/K) = 0.076357
  n    b_n (DFT)        +-8 q^(n/2)/(n(1+q^n))   b_n/b_(n-2)
   1   +2.053795e+00    +2.053795e+00
   3   -5.624000e-02    -5.624000e-02          -0.0274
   5   +2.577717e-03    +2.577717e-03          -0.0458
   7   -1.405902e-04    -1.405902e-04          -0.0545
   9   +8.349434e-06    +8.349434e-06          -0.0594
  11   -5.216190e-07    -5.216190e-07          -0.0625
nome from k' alone: lambda + 2 lambda^5 + 15 lambda^9 = 0.076357
```

The DFT coefficients agree with the closed form to `10⁻¹²`, the even harmonics vanish, and the ratio of successive odd harmonics approaches `−q`. The nome computed from `K′/K` also matches the rapidly converging series `q = λ + 2λ⁵ + 15λ⁹ + …` with `λ = (1 − √k′)/(2(1 + √k′))`.

The chapter ends where it began, with the comparison against the oscillator. Every property of the harmonic oscillator has a pendulum counterpart that reduces to it as `θ₀ → 0`: `2π` becomes `4K(k)`, `sin` becomes `sn`, the single spectral line becomes a comb of odd harmonics decaying like `q^{n+1/2}`, and the single center acquires a saddle and a separatrix. Two numerical lessons run alongside. First, the rate at which a method converges is set by the singularities of what it approximates: a turning point on the real axis, a branch point at distance `d` in the complex `φ` plane, or poles at `Im t = ±K′`. Second, exact solutions are worth having even when we can simulate, because they let us measure what an integrator does to a nonlinear problem down to the last digit. In [Chapter 6](06-coupled-systems.md) exact solutions run out, and the tools of this chapter, energy conservation, period timing and perturbation theory, change from checks into the main means of analysis.

#### Exercises

**Exercise 5.19.** Locate the complex-time singularities of `θ(t)` and relate their distance from the real axis to the decay of its Fourier series.

<details><summary>Answer</summary>

`sin(θ/2) = k sn(K − t)` has poles where `K − t = iK′ + 2mK + 2niK′`, i.e. at `Im t = ±K′`. `θ = 2 arcsin(k sn)` is singular there and also at the branch points where `k sn = ±1`, which lie on the same lines `Im t = ±K′`. The coefficient of the `(2n + 1)`-th harmonic therefore decays like `e^{−(2n+1)ωK′} = q^{n+1/2}`, with nome `q = e^{−πK′/K}`.

</details>

**Exercise 5.20.** Show that for small amplitude `q ≈ k²/16` and that the ratio of the third harmonic to the fundamental is approximately `−θ₀²/192`. Evaluate both at `θ₀ = 0.2`.

<details><summary>Answer</summary>

From `λ = (1 − √k′)/(2(1 + √k′))` with `√k′ ≈ 1 − k²/4`, `λ ≈ k²/16`, and `q ≈ λ`. The series gives `b₃/b₁ = −q(1 + q)/(3(1 + q³)) ≈ −q/3 ≈ −k²/48 ≈ −θ₀²/192`. At `θ₀ = 0.2`: `q = 6.260×10⁻⁴` versus `k²/16 = 6.229×10⁻⁴`, and `b₃/b₁ = −2.088×10⁻⁴` versus `−θ₀²/192 = −2.083×10⁻⁴`. This matches the Lindstedt result of Exercise 5.15.

</details>

## Further reading

- M. Abramowitz and I. A. Stegun, *Handbook of Mathematical Functions*, National Bureau of Standards, 1964.
- L. D. Landau and E. M. Lifshitz, *Mechanics*, 3rd ed., Pergamon Press, 1976.
- A. H. Nayfeh, *Perturbation Methods*, Wiley, 1973.
- S. H. Strogatz, *Nonlinear Dynamics and Chaos*, 2nd ed., Westview Press, 2015.
- J. M. Borwein and P. B. Borwein, *Pi and the AGM*, Wiley, 1987.
- R. P. Brent, *Fast multiple-precision evaluation of elementary functions*, Journal of the ACM, 1976.
- E. Salamin, *Computation of π using arithmetic-geometric mean*, Mathematics of Computation, 1976.
- L. N. Trefethen and J. A. C. Weideman, *The exponentially convergent trapezoidal rule*, SIAM Review, 2014.
- L. N. Trefethen, *Approximation Theory and Approximation Practice*, SIAM, 2013.
- E. Hairer, C. Lubich and G. Wanner, *Geometric Numerical Integration*, 2nd ed., Springer, 2006.
