# Chapter 8 — The Lorenz System and the Lyapunov Spectrum

[Chapter 7](07-logistic-map.md) found chaos in a one-dimensional map: one number per step, one Lyapunov exponent, and a positive exponent as the signature of sensitive dependence on initial conditions. Physical systems are more often flows, ordinary differential equations in continuous time. A flow needs at least three dimensions to be chaotic, because in the plane the Poincaré–Bendixson theorem allows only fixed points and limit cycles ([§6.1.1](06-coupled-systems.md#611-fixed-points-and-linearization)). The reason is topological: planar trajectories cannot cross, so an orbit hemmed in by its own earlier path has nowhere new to go. A third dimension lets an orbit pass over or under its earlier path, the way a road can cross itself on a bridge, and that freedom is what chaos needs. The Lorenz system is the simplest and most studied chaotic flow. Lorenz (1963) derived it as a drastic truncation of the equations of thermal convection, integrated it on an early computer, and found that two runs started from almost the same numbers soon disagreed completely.

This chapter measures that disagreement in two ways. The first is the largest Lyapunov exponent `λ₁ ≈ 0.906`, computed as the course program does it, by Benettin's renormalization of a twin trajectory. The second is the full spectrum `λ₁ ≥ λ₂ ≥ λ₃`, obtained by evolving tangent vectors and re-orthonormalizing them with Gram–Schmidt. That method is a power iteration on a product of matrices, the power iteration of [§2.3.2](02-linear-algebra.md#232-power-and-inverse-iteration) extended from one vector to several, and the Lorenz flow gives two exact checks on it: one exponent must vanish, and the three must sum to the divergence `−41/3`.

A picture helps to hold the whole chapter together. Drop a tiny ball of initial conditions into the flow, like a drop of dye into a stirred fluid. In [Chapter 7](07-logistic-map.md) the "ball" was an interval on a line, and the only question was whether it grew or shrank. In three dimensions the ball becomes an ellipsoid, and its three axes change at three different rates. One axis is stretched, the way a baker stretches dough; one is squeezed far harder; and one, along the direction of motion, is merely carried along. The baker also folds the dough back onto itself, which keeps the stretched sheet inside a bounded bowl. Stretching makes nearby states disagree, folding keeps the motion bounded, and squeezing makes the attractor thin. The three Lyapunov exponents are the average rates of the three axes, and every result in this chapter reads one of them off a computation.

After the chapter you can classify the fixed points of a three-dimensional flow, integrate a flow and its linearization with one RK4 routine ([Chapter 3](03-ode-integrators.md)), compute the full Lyapunov spectrum and judge its accuracy, turn it into a prediction horizon and a fractal dimension, and tell a fixed point, a limit cycle and a strange attractor apart by the signs of the exponents. The exponent as an information rate returns in [Chapter 9](09-information-theory.md).

## 8.1 The Lorenz Model

Before measuring chaos we need the system: its equations, its fixed points, and a reliable integrator. Each step also provides an exact result to test the numerics against.

### 8.1.1 The Equations and Their Symmetries

The Lorenz equations are three coupled quadratic ODEs. Their structure already explains much of what the trajectories do.

#### From Convection to Three ODEs

A fluid layer heated from below conducts heat while at rest until the dimensionless Rayleigh number `Ra` exceeds a critical value; then it turns over in convection rolls. Saltzman (1962) expanded the two-dimensional convection equations in Fourier modes, and Lorenz (1963) kept three:

    ẋ = σ (y − x)
    ẏ = x (ρ − z) − y
    ż = x y − β z

Here `x` measures the speed of overturning, `y` the temperature difference between rising and sinking fluid, and `z` the departure of the vertical temperature profile from linear. `σ` is the Prandtl number (viscosity over thermal diffusivity), `ρ = Ra/Ra_c`, and `β = 4/(1 + a²)` depends on the aspect ratio `a` of the rolls. The course uses Lorenz's values `σ = 10`, `ρ = 28`, `β = 8/3`.

Each equation can be read as a balance of a drive against a loss. In `ẋ = σ(y − x)` the overturning `x` is pushed by the temperature contrast `y` (warm fluid is buoyant) and slowed by viscosity at rate `σ`. In `ẏ = x(ρ − z) − y` the contrast is created when the rolls carry warm fluid up through a profile that the heating keeps steep (the `ρx` term), reduced when the rolls have already flattened that profile (`−xz`), and smoothed by conduction (`−y`). In `ż = xy − βz` convection redistributes heat (`xy`) and conduction relaxes the profile back (`−βz`). The two products `xz` and `xy` are the only nonlinear terms, and they describe the rolls modifying the very temperature field that drives them.

Keeping three Fourier modes out of infinitely many is like describing an orchestra by three instruments: the result is a caricature of real convection, which at `ρ = 28` would be turbulent in ways the model cannot represent. The value of the model lies elsewhere. It is an exact, low-dimensional dynamical system whose chaos is not an artefact of truncation, and every claim about it can be tested numerically.

A **fixed point** is a state where all derivatives vanish. The origin is one. Otherwise `ẋ = 0` gives `x = y`, `ż = 0` gives `z = x²/β`, and `ẏ = 0` with `x ≠ 0` gives `z = ρ − 1`, so

    C± = ( ±√(β(ρ − 1)), ±√(β(ρ − 1)), ρ − 1 ),

which exist for `ρ > 1`. They are steady rolls turning one way or the other. The origin is the fluid at rest, conducting heat with a linear temperature profile. At `C±` the profile is distorted by the amount `z = ρ − 1`, which grows linearly with the heating: the harder the layer is driven, the more the steady rolls reshape the temperature field.

**Example 8.1** (the three fixed points). For `ρ = 28`, `β(ρ − 1) = (8/3)·27 = 72`, so `C± = (±√72, ±√72, 27)`. Evaluating `f` there:

```text
--- Example 8.1: the three fixed points
C+ = (8.485281, 8.485281, 27.0)   C- = (-8.485281, -8.485281, 27.0)
|f(C+)| = 1.4e-14   |f(C-)| = 1.4e-14   |f(0)| = 0.0e+00
```

The residual `1.4×10⁻¹⁴` is a few units of round-off on numbers of size 27 ([Chapter 1](01-floating-point.md)).

#### Symmetry and Volume Contraction

The equations are unchanged by `(x, y, z) → (−x, −y, z)`, so the mirror image of a solution is a solution. `C±` are mirror images, and the attractor has two mirror-image lobes, one around each.

The **divergence** of the vector field gives the rate of change of phase-space volume: a small blob of volume `V` obeys `dV/dt = ∫ ∇·f dV`. For Lorenz

    ∇·f = ∂ẋ/∂x + ∂ẏ/∂y + ∂ż/∂z = −σ − 1 − β = −41/3,

a constant. Every volume shrinks as `V(t) = V(0) e^{−41t/3}`, by about `10⁶` per time unit. A flow with negative divergence is **dissipative**; a Hamiltonian flow has zero divergence (Liouville's theorem, [§3.3.1](03-ode-integrators.md#331-hamiltonian-flows-preserve-area)).

Why should the divergence govern volume? Take a tiny box with edges `δx`, `δy`, `δz` along the axes. The two faces normal to `x` move at velocities `ẋ` that differ by `(∂ẋ/∂x) δx`, so the edge `δx` changes at the rate `(∂ẋ/∂x) δx`, and likewise for the other edges. The logarithm of the volume `δx δy δz` is the sum of the logarithms of the edges, so it changes at the rate `∂ẋ/∂x + ∂ẏ/∂y + ∂ż/∂z`. The off-diagonal derivatives shear the box without changing its volume to first order. [§6.1.2](06-coupled-systems.md#612-conserved-quantities-and-phase-space-volume) made the same argument in the plane, where the Lotka–Volterra divergence `x − y` varied from point to point, so that how much a blob shrank depended on the path it took. The Lorenz flow is simpler in this respect: its divergence is the same everywhere, so every blob loses volume at exactly the same rate whatever path it takes. In fluid language, a Hamiltonian flow is an incompressible liquid in phase space, and the Lorenz flow is a gas in which every parcel is being compressed at the same steady rate.

**Example 8.2** (the divergence is the same everywhere). Central differences `[fᵢ(x + εeᵢ) − fᵢ(x − εeᵢ)]/(2ε)` with `ε = 10⁻⁴` at three unrelated points:

```text
--- Example 8.2: the divergence is the same everywhere
x = (  1.0,   2.0,   3.0)   div f = -13.6666666667
x = ( -5.0,   7.0,  20.0)   div f = -13.6666666667
x = ( 12.3,  -4.5,  40.1)   div f = -13.6666666667
-(sigma + 1 + beta) = -41/3 = -13.6666666667
volume factor per unit time exp(-41/3) = 1.160e-06
```

Each `fᵢ` is linear in `xᵢ`, so the central difference is exact up to round-off. Since volumes go to zero, the set the trajectories settle on, the **attractor**, has zero volume. Zero volume does not mean small: a sheet of paper has zero volume but a large area, and the attractor reaches from `z = 3.41` to `z = 46.28` (Example 8.6). What volume contraction rules out is a three-dimensional blob; it allows a surface-like object, possibly a very crumpled one. Section 8.3.3 turns this into a fractal dimension.

#### Exercises

**Exercise 8.1.** Show that the `z`-axis is invariant and find the motion on it.

<details><summary>Answer</summary>

With `x = y = 0`, `ẋ = ẏ = 0`, so the orbit stays on the axis, where `ż = −βz` and `z(t) = z(0) e^{−βt}`. The axis belongs to the stable manifold of the origin.

</details>

**Exercise 8.2.** Find `C±` for `ρ = 20`.

<details><summary>Answer</summary>

`β(ρ − 1) = (8/3)·19 = 50.667`, so `C± = (±7.1181, ±7.1181, 19)`, as Example 8.21 prints.

</details>

**Exercise 8.3.** A ball of initial conditions of radius 1 starts near the attractor. What is its volume after one time unit? Does its diameter shrink?

<details><summary>Answer</summary>

`V = (4π/3) e^{−41/3} = 4.861×10⁻⁶`. The diameter does not shrink: the ball is stretched along one direction at rate `λ₁ > 0` and squeezed much harder along another. Volume measures only the sum of the rates (Section 8.3.3).

</details>

### 8.1.2 Fixed Points and Their Stability

Linearizing about a fixed point `x*`, as in [§6.1.1](06-coupled-systems.md#611-fixed-points-and-linearization), a small displacement obeys `δ̇ = Df(x*) δ` with the **Jacobian**

    Df(x) = [ −σ       σ    0  ]
            [ ρ − z   −1   −x  ]
            [ y        x   −β  ]

and the eigenvalues of `Df(x*)` give the growth rates. Entry `(i, j)` says how a displacement in variable `j` feeds the rate of change of variable `i`.

In the plane, [§6.1.1](06-coupled-systems.md#611-fixed-points-and-linearization) classified fixed points by two numbers, the trace and the determinant of a 2×2 Jacobian. A 3×3 Jacobian has a cubic characteristic polynomial with three coefficients: the trace, the sum of the 2×2 principal minors, and the determinant. The ideas carry over unchanged (negative real parts mean decay, a complex pair means rotation), but there are more cases, and in this sub chapter the polynomial either factors or is solved numerically. The multiplier `f′(x*)` of [§7.1.1](07-logistic-map.md#711-maps-fixed-points-and-stability) was the 1×1 Jacobian of a map, with one difference of convention: a map multiplies a displacement by its multiplier at every step, so it is stable when `|f′(x*)| < 1`, while a flow multiplies an eigen-displacement by `e^{λt}`, so it is stable when `Re λ < 0`. The two pictures meet through `|e^{λt}| = e^{t Re λ}`, and this correspondence returns with the Floquet multipliers of Section 8.4.2.

#### Linearization at the Origin

At the origin `Df` splits into `−β` for `z` and a 2×2 block for `(x, y)` with rows `(−σ, σ)` and `(ρ, −1)`. Its trace is `−(σ + 1)` and its determinant `−σ(ρ − 1)`, so

    λ± = [ −(σ + 1) ± √((σ + 1)² + 4σ(ρ − 1)) ] / 2.

The block structure is no accident. On the plane `x = y = 0` every term that couples `z` to the others carries a factor `x` or `y`, so at the origin a displacement in `z` decays on its own at rate `β`, and the `(x, y)` motion is the two-variable problem of [§6.1.1](06-coupled-systems.md#611-fixed-points-and-linearization). Its roots are real for every `ρ ≥ 0`, because the discriminant under the square root above equals `(σ − 1)² + 4σρ`. For `ρ > 1` the determinant is negative, one root is positive and the origin is a **saddle**: the conducting state is unstable. This is the onset of convection, `Ra > Ra_c`, in the language of the model. A saddle is a pencil balanced on its point with two stabilizing directions and one destabilizing one: almost every nudge eventually tips it over along the single unstable direction, just as the Lotka–Volterra origin in Example 6.1 sent prey off along the `x` axis.

**Example 8.3** (the origin is a saddle). For `ρ = 28` the discriminant is `121 + 1080 = 1201`. As an independent check, start at `(10⁻¹², 0, 0)`, integrate one time unit so the displacement aligns with the unstable eigenvector, and measure `ln(|x(2)|/|x(1)|)`:

```text
--- Example 8.3: the origin is a saddle
discriminant (sigma+1)^2 + 4 sigma (rho-1) = 1201
eigenvalues at 0: 11.8277  -2.6667  -22.8277
measured growth rate of a 1e-12 displacement, t = 1..2: 11.8277
```

The displacement grows from `10⁻⁷` to `2×10⁻²` during the measurement, small enough for the quadratic terms not to matter. The spread of rates, `22.8` against `2.67`, is a mild stiffness that limits the RK4 step in Section 8.1.3.

#### The Twin Fixed Points and the Hopf Point

At `C±`, expanding `det(Df − λI)` and using `x² = β(ρ − 1)`, `z = ρ − 1` gives

    λ³ + (σ + β + 1) λ² + β(σ + ρ) λ + 2σβ(ρ − 1) = 0,

the same for both points, as the symmetry requires. A real cubic has one real root and either two more or a complex pair. For `ρ > 1` all four coefficients are positive, so no positive `λ` can be a root (every term would be positive); the real root is negative, and stability is decided entirely by the remaining two. A **Hopf bifurcation** occurs when the pair crosses the imaginary axis. Inserting `λ = iω` into `λ³ + aλ² + bλ + c`, the imaginary part gives `ω² = b` and the real part `aω² = c`, so the crossing is at `ab = c`:

    (σ + β + 1) β (σ + ρ) = 2σβ(ρ − 1)   ⇒   ρ_H = σ(σ + β + 3)/(σ − β − 1).

The algebra behind the arrow: cancel `β`, expand, and collect the terms in `ρ` on one side, `ρ(σ − β − 1) = σ(σ + β + 3)`. In words, `ab` grows with `ρ` at the rate `aβ` and `c` at the rate `2σβ`. Since `2σ > a` for Lorenz's parameters, `c` overtakes `ab` at some `ρ`, and that is where the spiral around `C±` turns from inward to outward. When `ab > c` the pair has negative real part; when `ab < c`, positive. This is the three-dimensional analogue of a trace changing sign in [§6.1.1](06-coupled-systems.md#611-fixed-points-and-linearization), where a stable focus becomes an unstable one.

**Example 8.4** (stability of C+ and the Hopf point). The program finds the real root by bisection, divides it out, solves the quadratic, and checks Vieta's relations (sum of roots `−41/3`, product `−2σβ(ρ − 1)`):

```text
--- Example 8.4: stability of C+ and the Hopf point
rho = 28: l^3 + 13.6667 l^2 + 101.3333 l + 1440.0 = 0
roots: -13.8546   0.0940 +- 10.1945 i
rho_H = sigma(sigma+beta+3)/(sigma-beta-1) = 470/19 = 24.7368
at rho_H: roots -13.6667   8.9e-16 +- 9.6245 i   (omega^2 = beta(sigma+rho_H) = 92.6316)
```

At `ρ = 28` the pair has real part `+0.094`: `C±` are unstable spirals. An orbit near `C+` circles it with angular frequency about 10 while slowly moving outward, which is the motion on each lobe of the attractor. At `ρ_H = 470/19` the real part vanishes to round-off and `ω² = β(σ + ρ_H)`. The Lorenz Hopf bifurcation is *subcritical*: the cycles involved are unstable and exist below `ρ_H`, so when `C±` lose stability no small stable cycle takes over and orbits jump to the large chaotic attractor.

A picture shows the difference. In a *supercritical* Hopf bifurcation a marble rests at the bottom of a bowl whose floor slowly rises into a small hump; the marble ends up circling the hump in a ring that grows smoothly from zero size. In the *subcritical* case the marble sits in a shallow dimple on a hilltop, ringed by a rim (the unstable cycle). As `ρ` grows the rim shrinks onto the dimple, and when they meet at `ρ_H` nothing holds the marble: it rolls off to the strange attractor. A convecting layer just above `ρ_H` does not wobble gently around its steady rolls; it jumps to irregular reversals at once.

#### Exercises

**Exercise 8.4.** Show that for `ρ < 1` every trajectory tends to the origin, using `V = x²/σ + y² + z²`.

<details><summary>Answer</summary>

`V̇/2 = x(y − x) + y(ρx − xz − y) + z(xy − βz) = −x² + (ρ + 1)xy − y² − βz²`; the cubic terms cancel. Completing the square, `V̇/2 = −[x − (ρ + 1)y/2]² − [1 − (ρ + 1)²/4] y² − βz²`, negative away from the origin when `ρ < 1`. So `V` is a Lyapunov function (Strogatz 2015).

</details>

**Exercise 8.5.** Find the eigenvalues at the origin for `ρ = 0.5` and `ρ = 1`. What happens at `ρ = 1`?

<details><summary>Answer</summary>

For `ρ = 0.5`: `λ = (−11 ± √101)/2 = −0.475, −10.525`, and `−β`. At `ρ = 1` the determinant vanishes and one eigenvalue is zero: a pitchfork bifurcation, in which the origin becomes a saddle and `C±` are born.

</details>

**Exercise 8.6.** Find the frequency and period at the Hopf point. Show there is no Hopf bifurcation if `σ < β + 1`.

<details><summary>Answer</summary>

`ω = √(β(σ + ρ_H)) = 9.6245`, period `2π/ω = 0.6528`. If `σ < β + 1` the denominator of `ρ_H` is negative, so `ρ_H < 0` lies outside the physical range and `C±` stay stable.

</details>

### 8.1.3 Integrating the Flow

The course integrates with the classical RK4 of [Chapter 3](03-ode-integrators.md). For a chaotic flow two questions arise: is RK4 really fourth order here, and if every error grows like `e^{λ₁t}`, what can a long run still tell us?

The second question was anticipated in [§3.1.2](03-ode-integrators.md#312-from-local-to-global-error). Lady Windermere's fan carries each local error forward with a factor up to `e^{L(T − t)}`, and Chapter 3 remarked that for a chaotic system the bound is sharp, with `L` the largest Lyapunov exponent. On the oscillators of Chapter 3 the fan stayed narrow; here it opens exponentially. Short runs keep the fourth-order accuracy of Chapter 3, and long runs must be judged by what survives an exponentially opening fan.

#### One Integrator for the State and Its Tangents

The course's `lorenz_rk4` in `main.c` hard-codes the field. `ch08.c` separates flow from integrator, as `theory_examples.c` does with `System` and `Integrator`: a `Flow` holds the field, its action on tangent vectors, and the parameters, and one RK4 routine advances the state with `k` tangent vectors (used from Section 8.3 on):

```c
static void lorenz_tangent(const Flow *fl, const double *x, const double *v, double *dv)
{
    dv[0] = fl->sigma * (v[1] - v[0]);
    dv[1] = (fl->rho - x[2]) * v[0] - v[1] - x[0] * v[2];
    dv[2] = x[1] * v[0] + x[0] * v[1] - fl->beta * v[2];
}
```

Each line is one row of the Jacobian `Df(x)` applied to `v`; compare the three rows of the matrix in Section 8.1.2. A tangent vector is best pictured as a tiny arrow painted on a fluid parcel: the parcel moves with `ẋ = f(x)`, and the arrow is turned and stretched by the local velocity differences, which is what `Df(x) v` measures. Because the arrow's equation contains the current state `x`, the two must be advanced together, stage by stage, with the same RK4 coefficients.

**Example 8.5** (RK4 is fourth order on the Lorenz flow). From a point on the attractor, integrate to `t = 0.5` and compare with a reference of step `0.5/16000`:

```text
--- Example 8.5: RK4 is fourth order on the Lorenz flow
h = 0.040   |x(0.5) - x_ref(0.5)| = 1.518e+00
h = 0.020   |x(0.5) - x_ref(0.5)| = 8.335e-04   ratio 1821.51  order 10.83
h = 0.010   |x(0.5) - x_ref(0.5)| = 5.200e-05   ratio  16.03  order 4.00
h = 0.005   |x(0.5) - x_ref(0.5)| = 3.242e-06   ratio  16.04  order 4.00
```

From `h = 0.02` down, halving divides the error by 16. At `h = 0.04` the error is of order one: `h` times the fastest rate, `0.04 × 22.8 ≈ 0.9`, is not small, and the error expansion in powers of `h` is meaningless. The spurious "order 10.83" only says the first point lies outside the asymptotic regime. The course's `h = 0.005` is well inside it.

Two limits on the step should be kept apart. The *stability* limit of [§3.2.1](03-ode-integrators.md#321-the-amplification-factor) asks whether the fastest decaying mode is amplified: RK4 is stable on the negative real axis for `h|λ| ≤ 2.785`, which with `|λ| = 22.83` allows steps up to `h = 0.122`. The *accuracy* limit asks whether the amplification factor `R(hλ)` is close to `e^{hλ}`, and that requires `h|λ|` well below one. At `h = 0.04` the integration is stable but inaccurate; the step is three times inside the stability bound and still useless. For a non-stiff problem like this one, accuracy, not stability, sets the step.

#### The Strange Attractor and Its Exact Averages

Trajectories stay bounded. With `V = x² + y² + (z − ρ − σ)²`, the cubic terms cancel in

    V̇/2 = −σx² − y² − βz² + β(ρ + σ) z,

which is negative outside a fixed ellipsoid. So every orbit enters a bounded region and then settles on the **strange attractor**, a zero-volume invariant set on which the motion never repeats. Its existence was proved, with computer assistance, only by Tucker (2002).

Without a conserved quantity like the Lotka–Volterra `V` of [§6.1.2](06-coupled-systems.md#612-conserved-quantities-and-phase-space-volume), there is no level set to confine each orbit, and individual trajectories cannot be described in closed form. What survives are balances that hold on average. A bank account whose balance stays between fixed limits must, over a long time, receive as much as it pays out, whatever the pattern of individual transactions. In the same way, if `g(x(t))` is bounded, the long-time average of `dg/dt` is `[g(T) − g(0)]/T → 0`. The Van der Pol cycle of [§6.3.1](06-coupled-systems.md#631-limit-cycles-and-nonlinear-damping) gave a one-period version of this argument: energy pumped in had to equal energy drained out. On a chaotic orbit there is no period, so the balance holds only in the limit `T → ∞`. Applied to `x`, `x²`, `z`, `y²`, `z²` and the `V` above, this gives exact relations between time averages:

    ⟨y⟩ = ⟨x⟩,   ⟨x²⟩ = ⟨xy⟩ = β⟨z⟩,   ⟨y²⟩ = ρ⟨xy⟩ − β⟨z²⟩,
    σ⟨x²⟩ + ⟨y²⟩ + β⟨z²⟩ = β(ρ + σ)⟨z⟩.

For instance `d(z²/2)/dt = xyz − βz²` gives `⟨xyz⟩ = β⟨z²⟩`, and `d(y²/2)/dt = ρxy − xyz − y²` then gives the third relation. The relation `⟨xy⟩ = β⟨z⟩` has a physical reading: the source of `z`, convective heat transport `xy`, balances on average its sink, the conductive relaxation `βz`. The last relation is the energy-like budget of the bounding function `V`, the same function that confines the orbit. None of these relations needs the motion to be periodic, regular or even computed accurately; only boundedness enters.

**Example 8.6** (exact time averages on the attractor). Integrate 1000 time units with `lorenz_rk4` and accumulate averages:

```text
--- Example 8.6: exact time averages on the attractor
T = 1000:  <x> = 0.014  <y> = 0.016  <z> = 23.582
<x^2> = 62.885   <xy> = 62.893   beta<z> = 62.886
<y^2> = 81.062   rho<xy> - beta<z^2> = 81.366
sigma<x^2> + <y^2> + beta<z^2> = 2389.56   beta(rho+sigma)<z> = 2389.66
range: |x| <= 18.80,  3.41 <= z <= 46.28
```

No point of this trajectory is accurate after `t ≈ 40` (Section 8.2.3), yet the identities hold to parts in `10⁴`. The `⟨y²⟩` relation is off by 0.4% because it is a small difference of large averages, `1761 − 1680`, and its boundary term `[z²(T) − z²(0)]/(2T)` is of order one. `⟨x⟩ ≈ 0` reflects the symmetry. Statistics of this kind are what long chaotic simulations deliver reliably.

The distinction is the one between weather and climate. Nobody can say whether it will rain in a given city on a given day a month ahead, but the average rainfall of that month is predictable. [§7.4.3](07-logistic-map.md#743-floating-point-and-shadowing) drew the same line for the logistic map, where two orbits that soon disagreed completely still both gave the exact exponent `ln 2`. The averages here are the flow's version: the trajectory is wrong in detail, its statistics right.

#### Exercises

**Exercise 8.7.** Derive `⟨x²⟩ = ⟨xy⟩` and `⟨xy⟩ = β⟨z⟩` and bound their errors at finite `T`.

<details><summary>Answer</summary>

`d(x²/2)/dt = σ(xy − x²)` gives `⟨xy⟩ − ⟨x²⟩ = [x²(T) − x²(0)]/(2σT)`, and `ż = xy − βz` gives `⟨xy⟩ − β⟨z⟩ = [z(T) − z(0)]/T`. With `|x| ≤ 19` and `3 ≤ z ≤ 47`, the errors are below about `19²/(2σT) = 0.018` and `44/T = 0.044` for `T = 1000`.

</details>

**Exercise 8.8.** Repeating Example 8.5 from `(1, 1, 1)` to `t = 1` gives apparent orders 5.28 and 5.22. How can a measured order exceed the true one?

<details><summary>Answer</summary>

The global error is `C₄h⁴ + C₅h⁵ + …`. At this endpoint the accumulated `C₄` is small, through cancellation between local errors made at different times, so the `h⁵` term dominates over this range of `h`. Order tests need several endpoints; one can mislead either way.

</details>

**Exercise 8.9.** From Example 8.5, what step gives an error of `10⁻⁶` at `t = 0.5`?

<details><summary>Answer</summary>

`h = 0.005 × (10⁻⁶/3.242×10⁻⁶)^{1/4} = 0.0037`.

</details>

## 8.2 Sensitive Dependence and the Largest Exponent

Chaos means that nearby states separate exponentially, on average at the rate `λ₁`. This sub chapter measures `λ₁` as the course does and asks how much predictability remains.

For the logistic map, [§7.4.1](07-logistic-map.md#741-definition-and-periodic-orbits) had a shortcut: the stretching factor of one step was the slope `f′(xᵢ)`, so `λ` was an average of `ln|f′|` along the orbit, with no second orbit needed. A flow has no single slope. Its stretching factor over a time interval depends on the direction of the displacement and comes from integrating the linearization. The simplest way around this, and the one the course takes, is to follow a second orbit and watch the gap; Section 8.3 then returns to the linearization and recovers the full picture.

### 8.2.1 The Butterfly Effect

Lorenz once restarted a run from numbers printed to three decimals and watched the new run drift away from the old. His later question, whether the flap of a butterfly's wings can set off a tornado, named the effect.

#### Twin Trajectories

The course's `demo_lorenz` starts two orbits at `a = (1, 1, 1)` and `b = (1 + 10⁻⁸, 1, 1)` and reports when their distance first exceeds 1. Think of two leaves dropped side by side into a turbulent stream: for a while they drift together, then at some bend one is caught by an eddy the other misses, and from then on their paths are unrelated. The experiment asks how long "for a while" lasts.

**Example 8.7** (twin trajectories 1e-8 apart). The same experiment with `lorenz_rk4` and `h = 0.005`:

```text
--- Example 8.7: twin trajectories 1e-8 apart
t =  5.0   |a - b| = 1.245e-08
t = 10.0   |a - b| = 1.758e-08
t = 15.0   |a - b| = 2.378e-07
t = 20.0   |a - b| = 9.260e-06
t = 25.0   |a - b| = 1.892e-03
first |a - b| > 1 at t = 27.7  (ln(1e8)/lambda_1 = 20.3)
```

The separation barely changes for ten time units, then gains roughly a decade every 2 to 3 units and reaches order one at `t = 27.7`, the course's "butterfly time". From `t = 10` to `25` it grows by `1.9×10⁻³/1.8×10⁻⁸ ≈ 10⁵`, a mean rate `ln(10⁵)/15 ≈ 0.77`. That is close to `λ₁ ≈ 0.9` but not equal: one pair samples only one stretch of the attractor, and this pair starts off the attractor, where stretching is weak.

Every twin experiment has three phases: *alignment*, while the squeezed part of the initial offset dies and the separation hardly grows; *exponential growth* along the unstable direction; and *saturation* at the size of the attractor. Only the middle phase measures `λ₁`.

#### Exponential Growth and Saturation

Averaging `ln d` over many pairs smooths the curve, and its slope is `λ₁` because the exponent is defined through the logarithm:

    λ₁ = lim_{t→∞} lim_{d₀→0} (1/t) ln( d(t)/d₀ ).

The logarithm is natural because stretching compounds. Over successive intervals the separation is multiplied by factors `g₁, g₂, …`, so `ln d` is a *sum* of `ln gₖ`, and the long-run growth rate is the average of the logarithms, not of the factors. Compound interest at a fluctuating rate works the same way: an investment that gains 50% one year and loses 50% the next has an average yearly factor of 1, but ends with three quarters of its value, because `ln 1.5 + ln 0.5 < 0`. The order of the limits also matters. The inner limit `d₀ → 0` keeps the separation in the linear regime for any fixed `t`; taking `t → ∞` first, at fixed `d₀`, would only measure the size of the attractor.

**Example 8.8** (ensemble growth of the log separation). 64 reference points two time units apart along one orbit, each with a twin displaced by `10⁻¹⁰` in `x`:

```text
--- Example 8.8: ensemble growth of the log separation
   t   <ln d>    <ln d>/ln 10
   5   -18.792    -8.16
  10   -14.223    -6.18
  15    -9.681    -4.20
  20    -5.176    -2.25
  25    -0.675    -0.29
  30     2.408     1.05
least-squares slope of <ln d> for 2 <= t <= 16: 0.911
```

Up to `t = 25` the mean log separation climbs by about 4.5 every five units, and the fitted slope `0.911` matches `λ₁ = 0.9055` (Section 8.3) to 0.6%. By `t = 30` growth has stopped: the separations **saturate** near `e^{2.4} ≈ 11`, the size of the attractor, since two points of a bounded set cannot be farther apart than its diameter. The exponent must be measured while the separation is small, which is what renormalization ensures.

#### Exercises

**Exercise 8.10.** Compare the linear estimate `ln(10⁸)/λ₁` of the butterfly time with the course's 27.7.

<details><summary>Answer</summary>

`ln(10⁸)/0.9 ≈ 20.5`. The extra ~7 units come mostly from the first ten units of Example 8.7, when the displacement is not yet along the unstable direction and the orbit is still approaching the attractor; a little comes from the slowdown near saturation.

</details>

**Exercise 8.11.** Why does Example 8.8 average `ln d` rather than `d`?

<details><summary>Answer</summary>

`λ₁` is the mean of the logarithm. Since finite-time stretching fluctuates (Example 8.12), `⟨d⟩` is dominated by rare pairs that stretched far more than average, and by Jensen's inequality `ln⟨d⟩` grows faster than `⟨ln d⟩`. Its slope is a generalized exponent, always at least `λ₁`.

</details>

### 8.2.2 Benettin's Renormalization

Benettin, Galgani, Giorgilli and Strelcyn (1980) made the twin experiment an algorithm: let the twin separate briefly, record the stretch, pull it back to the original distance along the same direction, and repeat. A surveyor measuring a long winding road with a short chain works the same way: lay the chain, note the reading, pick it up and lay it again from the new point. The chain never has to be as long as the road, and the road's curvature never spoils a single reading.

#### The Algorithm

If interval `k` stretches the separation from `d₀` to `dₖ`, the stretches multiply and

    λ₁ ≈ (1/T) Σₖ ln(dₖ/d₀).

Rescaling keeps the direction of the separation, which aligns ever better with the most unstable direction. This is power iteration ([§2.3.2](02-linear-algebra.md#232-power-and-inverse-iteration)) in disguise. There, repeated multiplication by a matrix `A` drew any start toward the dominant eigenvector, and normalizing after each product kept the numbers finite while the normalization factors revealed the eigenvalue. Here the "multiplication" is the flow over one interval, which changes from interval to interval, the normalization is the rescaling to `d₀`, and the logarithms of the normalization factors average to `λ₁`. The convergence of the direction is governed, as in Chapter 2, by a ratio: the gap `λ₁ − λ₂` between the leading and the next rate. The course renormalizes every step; the book's `benettin` takes the interval as a parameter:

```c
        if (i % every == 0) {
            double d = dist3(r, p);
            sum_log += log(d / d0);
            for (int j = 0; j < 3; j++) p[j] = r[j] + (p[j] - r[j]) * (d0 / d);
        }
```

**Example 8.9** (Benettin renormalization, the course's run). As in `demo_lorenz`: 2000 steps onto the attractor, then `d₀ = 10⁻⁸`, `h = 0.005`, 100 000 steps (`T = 500`):

```text
--- Example 8.9: Benettin renormalization, the course's run
d0 = 1e-8, renormalize every step, T = 500:  lambda_1 = 0.898
```

This is the course's `λ = 0.898` against the literature value `0.906`. Section 8.2.3 shows that 500 time units fix `λ₁` only to about 1%, so the difference is sampling noise.

#### Choosing d₀ and the Renormalization Interval

Too large a `d₀` feels the curvature of the flow; too small a `d₀` is comparable to the round-off of the coordinates, about `10 × 2.2×10⁻¹⁶`; too long an interval lets the separation saturate. The first two are the same trade-off as the finite-difference step of [§1.4.1](01-floating-point.md#141-the-error-model): a large step suffers truncation (here, nonlinearity), a small one round-off, and an optimum lies between. The error curve differs in shape: a finite difference divides a rounding error by the step and gives a sharp V, while Benettin's ratio compares separations of the same size, so the valley between the two failures is broad and flat.

**Example 8.10** (choosing d0 and the renormalization interval). Same start and `T` as Example 8.9:

```text
--- Example 8.10: choosing d0 and the renormalization interval
d0 = 1e-12  every step     lambda_1 = 0.8957
d0 = 1e-08  every step     lambda_1 = 0.8976
d0 = 1e-04  every step     lambda_1 = 0.8976
d0 = 3e+00  every step     lambda_1 = 0.8520
d0 = 1e-08  every  1 time units  lambda_1 = 0.8976
d0 = 1e-08  every 10 time units  lambda_1 = 0.8976
d0 = 1e-08  every 25 time units  lambda_1 = 0.8340
d0 = 1e-08  every 50 time units  lambda_1 = 0.4278
```

There is a wide plateau: `d₀` from `10⁻⁸` to `10⁻⁴` and intervals up to 10 give the same digits. `d₀ = 10⁻¹²` loses `2×10⁻³` to round-off, which kicks the separation off the unstable direction every step. `d₀ = 3` is in the nonlinear regime and underestimates by 5%. Over 25 units the separation would grow by `e^{22.5}`, to about 60, beyond the attractor's size, so it saturates; at 50 units the estimate is halved. Renormalizing every step costs nothing and is always safe.

#### Exercises

**Exercise 8.12.** Show that in exact arithmetic, within the linear regime, renormalizing does not change the estimate.

<details><summary>Answer</summary>

In the linear regime the evolution of the separation is linear, so rescaling by `d₀/dₖ` commutes with the later evolution, and the product `Π(dₖ/d₀)` equals the stretch `d(T)/d₀` of the unrescaled vector. Renormalization only keeps the separation small enough for the linearization to hold.

</details>

**Exercise 8.13.** Bound the estimate for interval `τ = 50` if the attractor's diameter is about 50.

<details><summary>Answer</summary>

Each interval contributes at most `ln(D/d₀) = ln(50/10⁻⁸) = 22.3`, so `λ_est ≤ 22.3/50 = 0.4467`. The measured `0.4278` lies just below: nearly every interval saturated.

</details>

### 8.2.3 Predictability and Finite-Time Exponents

A positive exponent does not make a system unpredictable. It makes every extra unit of forecast time cost a fixed factor in initial accuracy.

The natural clock of a chaotic system is the **Lyapunov time** `1/λ₁`, the time over which errors grow by a factor `e`. For Lorenz it is `1/0.9055 = 1.104` time units. That is comparable to the time to go once around a lobe: near `C±` the spiral of Example 8.4 has period `2π/10.1945 = 0.616`, so an orbit makes fewer than two turns per Lyapunov time. Every statement about predictability can be phrased in Lyapunov times.

#### The Prediction Horizon

An initial error `δ₀` grows like `δ₀ e^{λ₁t}` and reaches a tolerance `Δ` at the **prediction horizon**

    t_pred ≈ (1/λ₁) ln(Δ/δ₀).

The dependence on `δ₀` is logarithmic: tenfold better data buys the fixed time `ln 10/λ₁`, however good the data already are. The logistic map of [§7.4.1](07-logistic-map.md#741-definition-and-periodic-orbits) gave the same law in steps, `ln(1/η₀)/λ`; the flow version only measures time in time units instead of iterations. Compare a linear error growth `δ₀ + ct`, as in the phase drift of an integrable orbit: there tenfold better data would multiply the horizon by ten. Exponential growth turns that multiplication into an addition, and that is the practical meaning of chaos.

**Example 8.11** (the prediction horizon). With the course's `δ₀ = 10⁻⁸` and `Δ = 1`:

```text
--- Example 8.11: the prediction horizon
delta0 = 1e-8, Delta = 1:  t_pred = ln(1e8)/lambda_1 = 20.5 (lambda_1 = 0.898), 20.3 (lambda_1 = 0.9055)
10x better data buys ln(10)/lambda_1 = 2.57 time units
1e-16 initial error (machine epsilon) gives t_pred = 41.0
```

`demo_lorenz` prints the rounded value 21. Even an error at machine epsilon reaches order one in about 41 time units, so the particular trajectory a double-precision run produces is not the true one beyond `t ≈ 40`, whatever the integrator. This is why weather forecasts hit a wall that faster computers do not move: the horizon grows only like the logarithm of the effort spent on the data.

#### Finite-Time Exponents Fluctuate

Over a window of length `τ`, the **finite-time exponent** `(1/τ) ln(|v(t + τ)|/|v(t)|)` varies strongly along the attractor. Near the lobe centers orbits spiral outward and stretch steadily; in the switching region between lobes nearby orbits are folded and can converge for a while. `λ₁` is to a finite-time exponent what an annual return is to a daily one: stable because it averages many wild swings.

**Example 8.12** (finite-time exponents fluctuate). One tangent vector (Section 8.3), normalized every step for 2000 time units, with the log-stretch recorded in windows of `τ = 1`:

```text
--- Example 8.12: finite-time exponents fluctuate
2000 windows of tau = 1: mean 0.9073  std 1.433  min -2.315  max 8.128  negative 28.4%
four blocks of 500: 0.8976 0.8994 0.9170 0.9154   spread (std/mean) 1.1%
lag-1 correlation of consecutive windows: -0.41
std of a 500-unit mean if windows were independent: 0.0641
```

One-unit exponents range from −2.3 to +8.1, and more than a quarter of the windows contract. Four 500-unit blocks give 0.898 to 0.917, a 1% spread: the course's 500-unit 0.898 and the 1000-unit 0.9055 of Section 8.3 differ by sampling noise, not by method. Consecutive windows are anticorrelated (−0.41), since a strong stretch is often followed by a fold, so the block spread is well below the naive `σ/√500`.

#### Exercises

**Exercise 8.14.** If forecast errors double every 2 days, how much does tenfold better initial data buy?

<details><summary>Answer</summary>

`ln 2/λ₁ = 2` days, so `ln 10/λ₁ = 2 ln 10/ln 2 = 6.64` days.

</details>

**Exercise 8.15.** With lag-1 correlation `r₁` (longer lags neglected), the variance of a mean of `n` windows is about `(σ²/n)(1 + 2r₁)`. Apply this to Example 8.12.

<details><summary>Answer</summary>

`0.0641 × √(1 − 0.82) = 0.027`, closer to the observed block spread (`0.011 × 0.907 ≈ 0.010`) but still larger: longer lags matter, and four blocks cannot measure a standard deviation precisely. Estimate errors from independent long blocks.

</details>

**Exercise 8.16.** If no double-precision trajectory is right beyond `t ≈ 41`, why trust a `λ₁` averaged over `t = 1000`?

<details><summary>Answer</summary>

`λ₁` belongs to the invariant measure of the attractor and is the same for almost every orbit (Oseledets' theorem, Section 8.3.1). The computed orbit stays close to some true orbit (shadowing, rigorous for hyperbolic systems), which samples the same statistics. Only quantities tied to one initial condition are lost.

</details>

## 8.3 The Lyapunov Spectrum

A single separation vector yields only `λ₁`, because every vector ends up along the most unstable direction. The full **Lyapunov spectrum** of a three-dimensional flow has three exponents, and together they give the rate of volume contraction and the dimension of the attractor.

The step from [Chapter 7](07-logistic-map.md#74-lyapunov-exponents) to here is the step from a number to a matrix, and most of what changes follows from it:

| | logistic map (Chapter 7) | Lorenz flow (this chapter) |
|---|---|---|
| state | one number `xₙ` | three numbers `x(t)` |
| linearization | slope `f′(xₙ)`, a 1×1 matrix | Jacobian `Df(x)`, a 3×3 matrix |
| stretch over many steps | product of numbers, order irrelevant | product of matrices, order matters |
| exponents | one, `λ = ⟨ln\|f′\|⟩` | three, from QR of the product |
| exact check | `λ = ln 2` at `r = 4` | `λ₂ = 0` and `λ₁ + λ₂ + λ₃ = −41/3` |
| cycle stability | multiplier `\|μ_p\| < 1` | Floquet multipliers |

The third row is the crux. Numbers commute, so the logarithm of a product of slopes is a sum and one exponent says everything. Matrices do not commute, and the product stretches different directions by different amounts, with the directions themselves turning from step to step. Untangling them takes linear algebra, which is why Chapter 2 reappears below.

### 8.3.1 Tangent Dynamics

Evolving an infinitesimal displacement exactly removes `d₀` from the problem. Benettin's twin was a finite stand-in for an infinitesimal arrow, and the choice of `d₀` in Example 8.10 was the price of that stand-in. The linearized equations describe the arrow directly, with no nonlinearity to avoid and no saturation to fear.

#### The Variational Equation

Let `φ_t(x)` be the flow map. A displacement `v` evolves to first order by `M(t) = Dφ_t(x)`. Differentiating `ẋ = f(x)` with respect to the initial condition gives the **variational equation**

    v̇ = Df(x(t)) v,   Ṁ = Df(x(t)) M,   M(0) = I,

a linear ODE with time-dependent coefficients, integrated with the trajectory. This is why `ch08.c`'s state is `(x, v₁, v₂, v₃)`, twelve numbers. The **tangent propagator** `M(t)` has the image of `eⱼ` as column `j`.

The derivation is one line of the chain rule. Write the solution from a displaced start as `x(t; x₀ + εv) = x(t; x₀) + ε M(t) v + O(ε²)`. Both sides satisfy `ẋ = f(x)`; expanding `f` to first order in `ε` gives `ε Ṁ v = ε Df(x(t)) M v`, and since `v` is arbitrary, `Ṁ = Df M`. The variational equation is linear even though the Lorenz equations are not, because it describes only infinitesimal displacements, for which the quadratic terms are negligible. It is the same equation that gave the area of a Lotka–Volterra blob in Example 6.4 and the monodromy matrix of [§6.4.1](06-coupled-systems.md#641-floquet-multipliers-of-a-limit-cycle); there the reference orbit was periodic or simple, here it is chaotic, and the coefficients `Df(x(t))` never repeat.

**Example 8.13** (the variational equation against finite differences). Integrate `M(1)` from a point on the attractor and rebuild each column as `[φ₁(x + εeⱼ) − φ₁(x − εeⱼ)]/(2ε)` with `ε = 10⁻⁶`:

```text
--- Example 8.13: the variational equation against finite differences
tangent propagator M(1), first row: 0.25256 0.75120 0.52789
max column error vs central differences (eps = 1e-6): 3.0e-08
```

The agreement is as good as the `O(ε²)` truncation and `O(u/ε)` round-off of the difference quotient allow ([Chapter 1](01-floating-point.md)). In fact the RK4 update of `v` is exactly the derivative of the RK4 update of `x`, so the computed `M` is the true Jacobian of the numerical flow map. This is the forward-mode differentiation of [§1.4.3](01-floating-point.md#143-derivatives-without-subtraction) applied to a whole integration: each arithmetic operation of the step is differentiated alongside the operation itself, and no difference quotient, with its round-off trade-off, is ever formed.

#### Oseledets' Theorem and Liouville's Formula

The singular values `s₁(t) ≥ s₂(t) ≥ s₃(t)` of `M(t)` are the semi-axes of the ellipsoid into which a small sphere is deformed. The largest, `s₁`, is the matrix 2-norm `‖M‖₂` of [§2.2.1](02-linear-algebra.md#221-norms-and-the-condition-number), the largest stretching factor over all directions; `s₃` is the smallest; `s₂` is the stretch of the best direction perpendicular to the first. Press a ball of dough flat with a rolling pin and the ball becomes a pancake: one axis long, one medium, one thin. The singular values are those three lengths.

Why singular values and not eigenvalues? `M(t)` carries vectors at the starting point `x₀` to vectors at a different point `x(t)`, so it makes no sense to ask which directions it maps onto themselves, and its eigenvalues are not invariant under changes of coordinates that differ at the two ends. Lengths, and the volumes they span, do make sense at both ends. At a fixed point the two ends coincide, `M(t) = e^{t Df(x*)}`, and the two notions agree in the limit: the exponents become the real parts of the eigenvalues of `Df(x*)`, as Example 8.17 confirms. Oseledets' **multiplicative ergodic theorem** (Oseledets 1968) states that for almost every initial condition, with respect to the invariant measure, the limits

    λᵢ = lim_{t→∞} (1/t) ln sᵢ(t)

exist and do not depend on the initial condition. These are the **Lyapunov exponents**. In words: the pancake's three axes each grow or shrink exponentially, and their long-run rates are the same for almost every starting point on the attractor, just as `λ` of the logistic map was the same for almost every `x₀` ([§7.4.1](07-logistic-map.md#741-definition-and-periodic-orbits)). Their sum is governed by `|det M| = s₁s₂s₃`, and **Liouville's formula**

    d(det M)/dt = tr(Df) det M   ⇒   det M(t) = exp( ∫₀ᵗ ∇·f dt' )

gives `det M(t) = e^{−41t/3}` for Lorenz, exactly.

**Example 8.14** (Liouville's formula and its numerical limit). Integrate `M(t)` and compute its determinant by cofactor expansion:

```text
--- Example 8.14: Liouville's formula and its numerical limit
t = 0.5   det M = +1.0773e-03   exp(-41t/3) = 1.0773e-03   ratio 1.000000
t = 1.0   det M = +1.1605e-06   exp(-41t/3) = 1.1605e-06   ratio 1.000000
t = 2.0   det M = +1.3466e-12   exp(-41t/3) = 1.3467e-12   ratio 0.999918
t = 3.0   det M = +1.5099e-14   exp(-41t/3) = 1.5629e-18   ratio 9661.018110
```

Up to `t = 1` the formula holds to `10⁻⁶`; at `t = 3` the computed determinant is off by `10⁴`. The integration is fine. The entries of `M` are of size `e^{λ₁t}`, while the determinant `e^{−41}` lies far below the round-off `u·|M|³` of the cofactor sum: the columns have become nearly parallel. This is the catastrophic cancellation of [§1.2.1](01-floating-point.md#121-catastrophic-cancellation): the cofactor sum subtracts large products that agree in their leading digits, and only their rounding noise remains. It is also the Hilbert matrix of [§2.2.2](02-linear-algebra.md#222-the-hilbert-matrix) again, whose nearly parallel columns made it nearly singular in floating point. The next section removes this obstacle.

#### Exercises

**Exercise 8.17.** Derive Liouville's formula from `Ṁ = Df M`.

<details><summary>Answer</summary>

Jacobi's formula gives `d(det M)/dt = det M · tr(M⁻¹Ṁ) = det M · tr(M⁻¹ Df M) = tr(Df) det M`, which integrates to `det M(t) = exp ∫ tr Df dt`.

</details>

**Exercise 8.18.** What `ε` minimizes the error of the central difference in Example 8.13? Take `u ≈ 1.1×10⁻¹⁶`.

<details><summary>Answer</summary>

Truncation `~ε²|φ'''|/6` balances round-off `~u|φ|/ε` at `ε ~ u^{1/3} ≈ 4.8×10⁻⁶` ([Chapter 1](01-floating-point.md)), so `10⁻⁶` is near optimal.

</details>

### 8.3.2 Gram–Schmidt and the QR Method

All tangent vectors are drawn to the most unstable direction, just as all vectors in the power method of [§2.3.2](02-linear-algebra.md#232-power-and-inverse-iteration) are drawn to the dominant eigenvector. The cure is to keep the vectors apart: re-orthonormalize them, so that each one is forced to look for growth in a direction the earlier ones have not already claimed.

#### Collapse onto the Dominant Direction

Left alone, three tangent vectors grow like `e^{λ₁t}` and close up. Picture three compass needles near a strong magnet: whichever way they point at first, all swing toward the field, and after a while nobody can tell from their directions how they started. In exact arithmetic the information that distinguished them survives, but only in differences far smaller than the vectors. The part of `v₃` that carries `λ₃` is smaller than its `λ₁` part by `e^{(λ₃−λ₁)t}`, and once that ratio falls below the unit round-off it is lost. A QR factorization `M(t) = QR` of the final matrix would give `λᵢ ≈ (1/t) ln rᵢᵢ` in exact arithmetic, but in floating point it fails once

    e^{(λ₁ − λ₃) t} ≳ 1/u = 10¹⁶   ⇒   t ≳ ln(10¹⁶)/(λ₁ − λ₃) = 36.8/15.48 ≈ 2.4.

**Example 8.15** (collapse onto the dominant direction). Compare one Gram–Schmidt at the end with Gram–Schmidt after every step (`h = 0.001`). In exact arithmetic both give the same `r₃₃`, since the QR factorization of a product is the product of the step factors:

```text
--- Example 8.15: collapse onto the dominant direction
  t    angle(v1,v2)  ln r33/t: one QR at end   QR every step
 0.5     2.38e-01      -11.29404           -11.29404
 1.0     6.44e-02      -12.96976           -12.96976
 1.5     5.13e-02      -13.07565           -13.07565
 2.0     5.85e-02      -13.21863           -13.21859
 2.5     1.27e-02      -12.76364           -13.74735
 3.0     6.33e-03      -10.80703           -13.84134
```

The two agree to all digits up to `t = 1.5`, differ in the fifth decimal at `t = 2`, and by a full unit at `t = 2.5`, just past the estimate. The failure is not gradual: once the `λ₃` component falls below the rounding level, the single final QR returns noise, here a value of `ln r₃₃/t` that rises from `t = 2` on instead of settling. The angle between `v₁` and `v₂` shrinks more slowly, controlled by `λ₁ − λ₂ ≈ 0.9`. The short-time values of `λ₃` are still far from the asymptotic `−14.57`: convergence needs long runs.

#### Re-orthonormalizing: the Benettin–Shimada–Nagashima Method

Shimada and Nagashima (1979) and Benettin et al. (1980) evolve `k` tangent vectors and apply Gram–Schmidt after every step (or every few steps):

    v₁ ← v₁/r₁₁,   v₂ ← (v₂ − (v₂·v₁)v₁)/r₂₂,   v₃ ← (v₃ − (v₃·v₁)v₁ − (v₃·v₂)v₂)/r₃₃,

where `rⱼⱼ` is the length before normalization, and

    λⱼ = (1/T) Σ_steps ln rⱼⱼ.

Gram–Schmidt has a simple geometric meaning. Keep the direction of `v₁` and record its length. From `v₂` remove its shadow along `v₁`; what remains is the height of the parallelogram spanned by `v₁` and `v₂`, so `r₁₁r₂₂` is the parallelogram's area. From `v₃` remove its shadows on both; what remains is the height of the parallelepiped over that parallelogram, and `r₁₁r₂₂r₃₃` is its volume. So `r₁₁` measures length growth, `r₁₁r₂₂` area growth, `r₁₁r₂₂r₃₃` volume growth, and the exponents follow by subtraction: lengths grow at `λ₁`, areas at `λ₁ + λ₂`, volumes at `λ₁ + λ₂ + λ₃`. Removing the shadows leaves areas and volumes unchanged; it only keeps them computable in floating point.

This is the power iteration of [§2.3.2](02-linear-algebra.md#232-power-and-inverse-iteration) carried from one vector to several, a method known as orthogonal or subspace iteration, and applied to a product `Mₙ ⋯ M₂ M₁` instead of powers of one matrix:

| | power iteration (§2.3.2) | QR method for exponents |
|---|---|---|
| operator | the same `A` every step | a different `Mₙ` every step |
| vectors | one | `k`, kept orthonormal |
| normalization | divide by the length | Gram–Schmidt |
| result | dominant eigenvalue | `k` leading exponents |
| speed of alignment | eigenvalue ratio | gaps between exponents |

In code, modified Gram–Schmidt:

```c
static void gram_schmidt(double *y, int k, double *logr)
{
    for (int j = 0; j < k; j++) {
        double *v = y + 3 + 3 * j;
        for (int m = 0; m < j; m++) {
            double *u = y + 3 + 3 * m;
            double pr = dot3(v, u);
            for (int i = 0; i < 3; i++) v[i] -= pr * u[i];
        }
        double nv = norm3(v);
        logr[j] += log(nv);
        for (int i = 0; i < 3; i++) v[i] /= nv;
    }
}
```

**Example 8.16** (the full Lyapunov spectrum at t = 1000). The run of `theory_examples.c`: start at `(1, 1, 1)`, 1000 steps of `h = 0.01` onto the attractor, tangent vectors set to the identity, then 200 000 steps of `h = 0.005` with Gram–Schmidt after each:

```text
--- Example 8.16: the full Lyapunov spectrum at t = 1000
Lyapunov spectrum (t = 1000): 0.9055  -0.0014  -14.5707   sum = -13.666660 (trace = -13.666667)
```

The sign pattern `(+, 0, −)` marks a strange attractor of a flow: stretching along one direction, neutrality along the flow, strong contraction along the third. These are the baker's three operations from the chapter's opening, now with numbers attached. `λ₁` agrees with the course's Benettin value within the 1% sampling noise. Section 8.3.3 checks `λ₂` and the sum.

#### Calibrating on a Linear Flow

Test a Lyapunov code first where the answer is known. This is the discipline of [§6.4.2](06-coupled-systems.md#642-measuring-periods-and-monitoring-invariants): run the same code on a problem whose answer can be derived before trusting it on one whose answer cannot. For a constant linear flow `v̇ = Av` the exponents are the real parts of the eigenvalues of `A`; the linearization at the origin (Example 8.3) is a natural case.

**Example 8.17** (calibration on a linear flow). The spectrum of `v̇ = Df(0) v` for `T = 100`, `h = 0.001`, from the coordinate vectors and from a generic triple:

```text
--- Example 8.17: calibration on a linear flow
v' = Df(0) v, T = 100, start e_x e_y e_z:   11.826544  -22.826544  -2.666667
v' = Df(0) v, T = 100, generic start:      11.828034  -2.676629  -22.818072
eigenvalues of Df(0):                      11.827723  -2.666667  -22.827723
```

The coordinate start gives the right numbers in the *wrong order*. The `(x, y)` plane and the `z`-axis are invariant, so `v₁, v₂` never leave the plane and `v₃ = e_z` sees only `−β`. Oseledets' ordering needs vectors in general position. The generic start sorts correctly, with an `O(1/T)` bias of about 0.01 from initial misalignment. On the attractor the Jacobian mixes all directions, so the identity start is harmless there.

#### Exercises

**Exercise 8.19.** How rarely can one re-orthonormalize in Example 8.16 before losing `λ₃`?

<details><summary>Answer</summary>

Until `e^{(λ₁−λ₃)τ}` approaches `10¹⁶`: `τ < 36.8/15.48 ≈ 2.4` time units, as Example 8.15 confirms. Every 0.1 to 0.5 units leaves a wide margin; every step is simplest and cheap in three dimensions.

</details>

**Exercise 8.20.** Prove that `Σⱼ ln rⱼⱼ`, accumulated over the run with three vectors, equals `ln|det M(T)|`.

<details><summary>Answer</summary>

Each step performs `Mₙ Qₙ₋₁ = Qₙ Rₙ`. Chaining, `M(T) Q₀ = Q_N R_N ⋯ R₁`, and taking determinants, `|det M| = Πₙ Πⱼ rⱼⱼ⁽ⁿ⁾`. So the exponents sum to `(1/T) ln|det M(T)|`, which is `−41/3` by Liouville's formula.

</details>

### 8.3.3 Exact Constraints

Three facts about the Lorenz spectrum are exact. Each tests the code; one also measures the integrator.

#### The Zero Exponent

Take the perturbation along the flow, `v(0) = f(x₀)`. Differentiating `x(t + s) = φ_t(x(s))` with respect to `s` gives `f(x(t)) = M(t) f(x₀)`: the perturbation is a time shift, changing only as `|f|` changes along the orbit. For a typical orbit `|f|` neither grows nor decays exponentially, so one exponent of a bounded flow that does not converge to a fixed point is exactly zero.

Two cars on the same road, one a few seconds behind the other, illustrate this: their distance in metres changes as they speed up and slow down, but the delay between them stays fixed. A displacement along the flow is such a delay. [§6.4.1](06-coupled-systems.md#641-floquet-multipliers-of-a-limit-cycle) used the same argument for a periodic orbit, where it gave a Floquet multiplier of exactly 1 (Exercise 6.18). The argument there never used the periodicity except to close the loop, and here it holds along a chaotic orbit too.

**Example 8.18** (the zero exponent is the flow direction). Check `M(t) f(x₀) = f(x(t))` at `t = 1`, then follow `λ₂` from Example 8.16's run:

```text
--- Example 8.18: the zero exponent is the flow direction
v(0) = f(x0): |v(1) - f(x(1))| / |f(x(1))| = 2.8e-10
lambda_2 estimate at T = 100, 250, 500, 1000: -0.0098  -0.0042  -0.0034  -0.0014
```

The identity holds to RK4 accuracy, and `λ₂` shrinks roughly like `1/T`, the signature of a bounded quantity divided by the averaging time. A `λ₂` that does not shrink with `T` points to a bug in the tangent equations.

#### The Sum Rule and the Integrator

By Exercise 8.20 the exponents sum to the time-averaged divergence, and for Lorenz that is constant:

    λ₁ + λ₂ + λ₃ = −(σ + 1 + β) = −41/3 = −13.6667,

exactly, on every orbit and for every averaging time. Any departure measures the integrator: the determinant of an RK4 tangent step equals `e^{h tr Df}` only up to `O(h⁵)`, an `O(h⁴)` error per unit time.

[§3.3.1](03-ode-integrators.md#331-hamiltonian-flows-preserve-area) showed the same effect on the oscillator, where an RK4 step multiplied every area by `|R(ih)|²`, slightly less than 1, instead of preserving it. There the exact answer was "area preserved"; here it is "volume shrinks at exactly `41/3`", and RK4 again misses by a small, systematic, `h`-dependent amount. The sum rule works like an accountant's checksum: each exponent carries sampling noise, but their total is fixed independently, so any discrepancy points to the integrator.

**Example 8.19** (the sum rule measures the integrator). The spectrum for `T = 100` at three step sizes:

```text
--- Example 8.19: the sum rule measures the integrator
h = 0.0100  T = 100:  sum + 41/3 = +9.976e-05
h = 0.0050  T = 100:  sum + 41/3 = +6.181e-06   ratio 16.14
h = 0.0025  T = 100:  sum + 41/3 = +3.845e-07   ratio 16.08
```

The bias falls by 16 per halving: RK4's `h⁴` error, isolated from everything else. In Example 8.16 the sum matched the trace to `7×10⁻⁶` at `h = 0.005`; at `h = 0.01` it would be sixteen times worse, which is why the long run uses the smaller step. Chaos does not blur this check at all.

#### The Kaplan–Yorke Dimension

Volumes contract like `e^{−13.67t}` while areas spanned by `v₁, v₂` grow like `e^{(λ₁+λ₂)t}`, so the attractor's dimension lies between 2 and 3. Kaplan and Yorke (1979) proposed

    D_KY = j + (λ₁ + ⋯ + λⱼ)/|λⱼ₊₁|,

with `j` the largest index for which `λ₁ + ⋯ + λⱼ ≥ 0`: the interpolated dimension of a volume element that neither grows nor shrinks. For Lorenz `j = 2`.

The reasoning behind the formula runs as follows. A one-dimensional element (a short curve on the attractor) grows at `λ₁`; a two-dimensional one at `λ₁ + λ₂`; a three-dimensional one at `λ₁ + λ₂ + λ₃`. On the attractor, lengths and areas grow and volumes shrink. An object whose `D`-dimensional "volume" neither grows nor shrinks has `D` where this rate crosses zero. Interpolating linearly between `D = 2` (rate `λ₁ + λ₂ > 0`) and `D = 3` (rate `λ₁ + λ₂ + λ₃ < 0`), the zero lies at `2 + (λ₁ + λ₂)/|λ₃|`. Because `|λ₃|` is large compared with `λ₁ + λ₂`, the crossing comes just past 2.

**Example 8.20** (the Kaplan-Yorke dimension). From Example 8.16's spectrum, and from `λ₁` alone using `λ₂ = 0` and `λ₃ = −41/3 − λ₁`:

```text
--- Example 8.20: the Kaplan-Yorke dimension
Kaplan-Yorke dimension 2 + (l1 + l2)/|l3| = 2.0620
with l2 = 0 and l3 = -41/3 - l1 exactly:  2 + l1/(l1 + 41/3) = 2.0621
from the course's lambda_1 = 0.898:          2.0616
```

The attractor is a little more than a surface: infinitely many sheets folded together. Puff pastry is the kitchen version: rolled out, folded and rolled again, it becomes a stack of very many thin layers, more than a single sheet but far less than a solid. The fractional part of the dimension, the `0.062` of Example 8.20, measures how densely the sheets of the Lorenz attractor stack up. Grassberger and Procaccia (1983) measured its correlation dimension, a closely related quantity, as `2.05 ± 0.01`.

#### Exercises

**Exercise 8.21.** Why must one exponent vanish for a flow but not for a map, such as the logistic map of [Chapter 7](07-logistic-map.md)?

<details><summary>Answer</summary>

For a flow, `f(x(t))` is itself a tangent vector carried by the dynamics, and `|f|` does not change exponentially along a typical orbit. A map has no continuous time shift, so no direction is forced to be neutral. Note that the Lorenz attractor contains the origin as a limit point, so `|f|` is *not* bounded away from zero on it; what makes the exponent vanish is that close passes to the origin are rare enough for `(1/t) ln|f(x(t))| → 0`.

</details>

**Exercise 8.22.** Predict the ratio of the sum-rule biases at `h = 0.01` and `h = 0.0025`.

<details><summary>Answer</summary>

`(0.01/0.0025)⁴ = 256`. Measured: `9.976×10⁻⁵/3.845×10⁻⁷ = 259.5`; the 1.4% excess is the `h⁵` term at the largest step.

</details>

**Exercise 8.23.** What is `D_KY` for a stable fixed point and for a stable limit cycle?

<details><summary>Answer</summary>

At a stable fixed point all exponents are negative: `j = 0`, `D_KY = 0`. On a stable cycle `λ₁ = 0 > λ₂`: `j = 1`, `D_KY = 1 + 0/|λ₂| = 1`. Both are the correct geometric dimensions (Section 8.4).

</details>

## 8.4 The Spectrum Away from ρ = 28

The signs of the exponents classify attractors: all negative for a fixed point, `(0, −, −)` for a limit cycle, `(+, 0, −)` for a strange attractor. Two other values of `ρ` show the first two cases, each with an independent check on the spectrum.

| attractor | signs | `D_KY` | example |
|---|---|---|---|
| fixed point | `(−, −, −)` | 0 | `ρ = 20` |
| limit cycle | `(0, −, −)` | 1 | `ρ = 160` |
| strange attractor | `(+, 0, −)` | between 2 and 3 | `ρ = 28` |

### 8.4.1 Below the Hopf Point: ρ = 20

For `ρ < ρ_H = 24.74` the points `C±` are stable spirals. Between `ρ ≈ 13.93`, where a homoclinic orbit of the origin creates a chaotic invariant set, and `ρ ≈ 24.06`, that set does not attract: orbits wander chaotically for a while, then fall onto `C+` or `C−`. This is **transient chaos**, or preturbulence, the name given in Kaplan and Yorke's 1979 paper *Preturbulence: a regime observed in a fluid flow model of Lorenz* (see also Yorke and Yorke 1979). A pinball game is a fair picture: the ball bounces unpredictably among the bumpers, but sooner or later it finds the drain, and the only question is how long it plays and which drain it takes.

#### Transient Chaos

**Example 8.21** (rho = 20: transient chaos, then a fixed point). Three starts, `h = 0.005`, 2000 time units. The program counts lobe switches (sign changes of `x`) before the orbit first comes within 1 of a fixed point, and measures how fast the distance shrinks afterwards:

```text
--- Example 8.21: rho = 20: transient chaos, then a fixed point
C+- = (+-7.1181, +-7.1181, 19)
from ( 1, 1, 1): 1 lobe switches, within 1 of C- at t = 14.0, distance at t = 2000: 3e-14
from (10,10,10): 5 lobe switches, within 1 of C- at t = 25.6, distance at t = 2000: 4e-14
from ( 1, 1,30): 6 lobe switches, within 1 of C+ at t = 28.8, distance at t = 2000: 3e-14
decay rate of the distance, t = 100..200: -0.1544   (Re of complex eigenvalue -0.1548)
```

The number of switches and the final fixed point depend sensitively on the start; the fate does not, since every orbit ends on `C±` to round-off. The final approach is a slow spiral at the real part of the complex eigenvalue pair, which is why it takes hundreds of time units. Transient lifetimes grow without bound as `ρ → 24.06`, where the chaotic set becomes an attractor.

#### Exponents Are Eigenvalue Real Parts

At a stable fixed point `Df` is constant along the orbit, so the exponents are the real parts of its eigenvalues (Example 8.17). A complex pair `μ ± iω` gives two equal exponents `μ`, because it rotates the plane it spans while shrinking it uniformly. Within one turn the factors `r₁₁` and `r₂₂` rise and fall as the vectors swing round, but over many turns both average to the same rate.

**Example 8.22** (rho = 20: exponents are eigenvalue real parts). After the 2000-unit transient, the spectrum over `T = 1000`:

```text
--- Example 8.22: rho = 20: exponents are eigenvalue real parts
eigenvalues at C+-: -0.1548 +- 8.7087 i,  -13.3571
Lyapunov spectrum (T = 1000): -0.1555  -0.1550  -13.3562   sum = -13.666664
```

`λ₁ ≈ λ₂ ≈ −0.155` and `λ₃ ≈ −13.357`, matching within `10⁻³`. All are negative and there is no zero exponent, since the orbit converges to a point where `f = 0`, the exception noted in Section 8.3.3. The sum rule holds unchanged, because `∇·f` does not depend on `ρ`.

#### Exercises

**Exercise 8.24.** Check the sum rule at `ρ = 20` from the eigenvalues alone.

<details><summary>Answer</summary>

By Vieta, `2(−0.1548) + (−13.3571) = −13.6667 = −41/3`. At a fixed point the sum rule says that the trace of `Df` is the sum of its eigenvalues.

</details>

**Exercise 8.25.** What is the period of the spiral around `C±` at `ρ = 20`, and how many turns does the orbit make while its distance shrinks by a factor `e`?

<details><summary>Answer</summary>

`2π/8.7087 = 0.7215`. Shrinking by `e` takes `1/0.1548 = 6.46` time units, `6.46/0.7215 ≈ 9` turns.

</details>

### 8.4.2 A Periodic Window: ρ = 160

For large `ρ` the Lorenz system has windows of stable periodic motion within the chaotic range, as the logistic map does ([§7.4.2](07-logistic-map.md#742-the-map-at-r--4)), where windows are interleaved with chaos throughout the chaotic range. At `ρ = 160` orbits settle on a stable symmetric limit cycle.

#### The Spectrum of a Limit Cycle

On a limit cycle the flow direction gives `λ₁ = 0`. The other exponents are negative, since nearby orbits are attracted, and they still sum to `−41/3`.

**Example 8.23** (rho = 160: a stable limit cycle). Velocities grow roughly with `ρ`, so the step is reduced to `h = 0.0005`. After 500 units of transient and 100 units of tangent alignment, both discarded, the spectrum over `T = 1000`:

```text
--- Example 8.23: rho = 160: a stable limit cycle
Lyapunov spectrum (T = 1000): 0.0006  -1.2082  -12.4591   sum = -13.666667
```

The pattern is `(0, −, −)`, with `λ₁` zero to `6×10⁻⁴`, a bounded quantity divided by `T` as in Example 8.18.

#### Floquet Multipliers

For a periodic orbit of period `T_p`, the **monodromy matrix** `M(T_p)` has eigenvalues called **Floquet multipliers** `μᵢ`. Since `M(T_p) f(x₀) = f(x₀)`, one multiplier is exactly 1; Liouville gives `μ₂μ₃ = e^{−41T_p/3}`; and the exponents are `λᵢ = ln|μᵢ|/T_p`. This is the flow version of the stability condition `|(fⁿ)'| < 1` for a periodic orbit of a map ([Chapter 7](07-logistic-map.md)). Compared with the Van der Pol cycle of [§6.4.1](06-coupled-systems.md#641-floquet-multipliers-of-a-limit-cycle), one thing is lost: in the plane, the multiplier 1 and Liouville's determinant fixed the second multiplier with no further work, while in three dimensions Liouville fixes only the product `μ₂μ₃`, and the monodromy matrix itself must be computed. The period is located by the event detection of [§6.4.2](06-coupled-systems.md#642-measuring-periods-and-monitoring-invariants), here refined by bisection instead of linear interpolation.

**Example 8.24** (Floquet multipliers of the rho = 160 cycle). The program finds the period from upward crossings of the plane `z = ρ − 1`, locating each crossing to round-off by bisecting the last RK4 step. It integrates `M` over one period, imposes `det M = e^{−41T_p/3}`, and solves `μ² − (tr M − 1)μ + det M = 0`:

```text
--- Example 8.24: Floquet multipliers of the rho = 160 cycle
period T = 1.152949  (4 section crossings per period, return error 1.0e-11)
|x(T) - x(0)| over one period from the crossing point: 2.1e-10
characteristic polynomial at mu = 1: 1 - tr + c2 - det = 1.6e-11
multipliers: 1, 0.248705, 5.770e-07
ln|mu2|/T = -1.2069   ln|mu3|/T = -12.4598   (QR spectrum: -1.2082  -12.4591)
```

The orbit closes to `2×10⁻¹⁰` after one period and crosses the plane four times on the way. The characteristic polynomial of `M` vanishes at `μ = 1` to `10⁻¹¹`, confirming the neutral multiplier independently. The other two multipliers give `−1.2069` and `−12.4598`, within about `10⁻³` of the QR spectrum, the size of a finite run's `O(1/T)` bias. Two different algorithms give the same exponents.

#### Exercises

**Exercise 8.26.** Check `μ₂μ₃` in Example 8.24 against Liouville's formula.

<details><summary>Answer</summary>

`0.248705 × 5.770×10⁻⁷ = 1.435×10⁻⁷ = e^{−41 × 1.152949/3}`. The program imposes this relation, so the independent test is that `μ = 1` is a root of the characteristic polynomial.

</details>

**Exercise 8.27.** How long does a perturbation off the `ρ = 160` cycle take to shrink by `10⁶`?

<details><summary>Answer</summary>

The slow direction dominates: `ln(10⁶)/|ln μ₂| = 13.82/1.391 = 9.93` periods, or `11.45` time units. The fast direction (`μ₃ ≈ 6×10⁻⁷`) is gone after one period.

</details>

## Further reading

- E. N. Lorenz, *Deterministic nonperiodic flow*, Journal of the Atmospheric Sciences, 1963.
- B. Saltzman, *Finite amplitude free convection as an initial value problem*, Journal of the Atmospheric Sciences, 1962.
- V. I. Oseledets, *A multiplicative ergodic theorem. Lyapunov characteristic numbers for dynamical systems*, Transactions of the Moscow Mathematical Society, 1968.
- I. Shimada and T. Nagashima, *A numerical approach to ergodic problem of dissipative dynamical systems*, Progress of Theoretical Physics, 1979.
- G. Benettin, L. Galgani, A. Giorgilli and J.-M. Strelcyn, *Lyapunov characteristic exponents for smooth dynamical systems and for Hamiltonian systems; a method for computing all of them*, Meccanica, 1980.
- J. L. Kaplan and J. A. Yorke, *Chaotic behavior of multidimensional difference equations*, Lecture Notes in Mathematics 730, Springer, 1979.
- J. L. Kaplan and J. A. Yorke, *Preturbulence: a regime observed in a fluid flow model of Lorenz*, Communications in Mathematical Physics, 1979.
- J. A. Yorke and E. D. Yorke, *Metastable chaos: the transition to sustained chaotic behavior in the Lorenz model*, Journal of Statistical Physics, 1979.
- C. Sparrow, *The Lorenz Equations: Bifurcations, Chaos, and Strange Attractors*, Springer, 1982.
- P. Grassberger and I. Procaccia, *Characterization of strange attractors*, Physical Review Letters, 1983.
- J.-P. Eckmann and D. Ruelle, *Ergodic theory of chaos and strange attractors*, Reviews of Modern Physics, 1985.
- W. Tucker, *A rigorous ODE solver and Smale's 14th problem*, Foundations of Computational Mathematics, 2002.
- S. H. Strogatz, *Nonlinear Dynamics and Chaos*, 2nd ed., Westview Press, 2015.
