# Chapter 4 — Normal Modes and the Dispersion Relation

Crystals, bridges, molecules and transmission lines all behave the same way
near equilibrium. Each is a set of masses (or charges) coupled by linear
restoring forces, so pushing one part moves every other part. The equations
of motion look tangled, but they are not. A linear system of coupled
oscillators is always a change of basis away from independent oscillators,
the **normal modes**, each with its own frequency and fixed shape. Finding
that basis is the symmetric eigenproblem that
[Chapter 2](02-linear-algebra.md) solved with Jacobi's method.

A musical picture helps. Strike a bell or a bridge and it does not ring at
one pitch. It sounds a chord, and each note of the chord is a normal mode:
a pattern in which every part of the structure moves in step at one
frequency. The tangled motion you see is these notes played together. A
small-oscillation problem is solved once you know which notes the
structure can play (the frequencies) and how loudly the initial push
plays each one (the modal amplitudes). The rest of the chapter computes
both.

After this chapter you will be able to write any chain of masses as
`M q̈ = −K q`, reduce the problem to a symmetric eigenproblem, and read the
physics from the eigenpairs. When the chain has translation symmetry, the
eigenvectors are sines or plane waves and the eigenvalues follow from one
formula, the **dispersion relation** `ω(k)`. Several ideas shared by
solid-state physics and signal processing come out of it: the Brillouin
zone, which is a Nyquist band, group velocity, the density of states, band
gaps, and localized defect modes.

This chapter closes Part I. The integrators of
[Chapter 3](03-ode-integrators.md) act on each normal mode separately, so
their single-oscillator analysis applies exactly to any linear system. The
fixed chain uses the matrix of the particle in a box in
[Chapter 11](11-quantum-stationary.md). The lattice dispersion relation
returns in [Chapter 12](12-quantum-dynamics.md). From
[Chapter 5](05-pendulum.md) on, the forces become nonlinear and the modes
no longer decouple.

The chapter draws on each of the three before it. The table lists the
tools and where they reappear.

| Earlier result | Where it was met | Its role here |
|---|---|---|
| second difference and the modified wavenumber | [§1.3.2](01-floating-point.md#132-richardson-extrapolation-and-the-spectral-view) | the chain's force law and its dispersion relation |
| eigenpairs of `tridiag(−1, 2, −1)` | [§2.3.1](02-linear-algebra.md#231-the-model-problem-tridiag1-2-1) | the frequencies and shapes of the fixed chain |
| Jacobi rotations | [§2.4.1](02-linear-algebra.md#241-the-jacobi-method) | the general solver for any chain |
| Verlet on the oscillator | [§3.2.2](03-ode-integrators.md#322-predicting-the-courses-energy-errors) | the time-step limit and phase error, mode by mode |

## 4.1 Normal Modes as an Eigenproblem

Every small-oscillation problem has a kinetic energy quadratic in the
velocities and a potential energy quadratic in the displacements. This sub
chapter turns that structure into a symmetric matrix and shows how its
eigenvectors decouple the motion.

Geometrically, a quadratic potential energy is a bowl whose level curves
are ellipses (ellipsoids in more dimensions). In the coordinates of the
masses the ellipses are tilted, and that tilt is the coupling. Rotating
the axes onto the principal axes of the ellipses removes the cross terms,
and the coupled problem falls apart into one-dimensional ones. Normal
modes are those principal axes. The one complication is that the kinetic
energy has its own shape, set by the masses, and both shapes must be
straightened at once.

### 4.1.1 From Newton's Equations to M q̈ = −K q

This section gives a recipe: any linear mechanical system becomes a
symmetric matrix whose eigenvalues are squared frequencies.

#### Small Oscillations about Equilibrium

Let `q = (q₁, …, q_N)` be the displacements of `N` masses from a stable
equilibrium. Expand the potential energy in a Taylor series about it. The
constant term does not affect the motion, and the linear term vanishes
because the force is zero at equilibrium. The first term that matters is
the quadratic one:

    V(q) ≈ ½ qᵀ K q,    Kᵢⱼ = ∂²V/∂qᵢ∂qⱼ |₀.

The cubic and higher terms are dropped. They are smaller than the
quadratic term by a factor of order the displacement over the scale on
which the force changes, so the approximation holds for small amplitudes
and only there. A pendulum swung through a large angle is the standard
case where it fails, and [Chapter 5](05-pendulum.md) treats it.

The **stiffness matrix** `K` is a Hessian, so it is symmetric. Its entries
have a direct reading: `−Kᵢⱼ` is the force on mass `i` when mass `j` alone
is moved by one unit. Symmetry then says that pushing `j` pulls on `i`
exactly as hard as pushing `i` pulls on `j`, a reciprocity familiar to
structural engineers. Stability
means `qᵀKq ≥ 0` for every `q`: `K` is positive semidefinite. In the bowl
picture, every direction leads uphill or, at worst, along a flat valley
floor. A flat direction, `qᵀKq = 0` for some `q ≠ 0`, is a motion that
costs no energy, such as sliding the whole system. Section 4.3 meets one.
With kinetic
energy `T = ½ q̇ᵀ M q̇` and a diagonal **mass matrix** `M`, Lagrange's
equations give

    M q̈ = −K q.

In a chain, mass `j` is pulled by its two springs:
`m_j q̈_j = κ(q_{j+1} − 2q_j + q_{j−1})`. The right-hand side is `κ` times
the second difference of [Chapter 1](01-floating-point.md). With unit
springs and walls at both ends (`q₀ = q_{N+1} = 0`), `K = tridiag(−1, 2, −1)`.
This is the matrix whose eigenvalues Chapter 2 computed. The course builds
it in `demo_normal_modes`. The book's program builds every chain with
`chain_stiffness`, which adds one spring at a time. A spring between `a`
and `b` stores `½κ(q_a − q_b)²`, so it adds `+κ` to two diagonal entries
and `−κ` to two off-diagonal ones. Finite-element codes assemble their
stiffness matrices in the same way.

The same matrix is Chapter 1's second difference for `−f″` with unit
spacing and Chapter 2's model problem (see the table above). A
chain of springs is a second difference built out of hardware: each mass
compares its position with the average of its neighbors, and the spring
force is proportional to the difference.

Try a solution with a fixed shape `v` and a single frequency:
`q = v cos(ωt + φ)`. Then `q̈ = −ω²q`, and

    K v = ω² M v,

a **generalized eigenproblem**. Nonzero solutions exist only when
`det(K − ω²M) = 0`, a polynomial equation of degree `N` in `ω²`.

The trial solution works because the equations are linear with
coefficients that do not depend on time. Time then enters only through
`q̈`, and `cos(ωt + φ)` is a function whose second derivative is a
multiple of itself, so the time dependence cancels and leaves an equation
for the shape alone. This is separation of variables, the same step that
splits the wave equation into a spatial and a temporal part. It also says
what a normal mode demands: every mass shares one frequency and one phase,
reaching its extreme at the same instant. Most shapes do not allow that,
because the springs would pull different masses at different rates. The
eigenvalue condition picks out the `N` shapes that do.

**Example 4.1** (two masses between walls). Two unit masses and three unit
springs give `K = [[2, −1], [−1, 2]]`. Then `(2 − ω²)² − 1 = 0`, so
`ω² = 1` or `3`:

```text
--- Example 4.1: two masses between walls
K = [[2, -1], [-1, 2]]
omega^2 = 1.000000 3.000000   omega = 1.000000 1.732051
mode 1 shape (0.707107, 0.707107)   mode 2 shape (0.707107, -0.707107)
```

In the slow mode the masses move together. The middle spring never
stretches, so each mass feels only its wall spring and `ω = 1`. In the fast
mode they move in antiphase. The middle spring stretches by `2q`, which
adds a force `2q` to the wall spring's `q`, so `ω² = 3`. You can read each
frequency off from the springs its mode stretches.

This reasoning carries to every chain. A mode in which neighbors move
together stretches few springs and is slow. A mode in which neighbors
oppose each other stretches every spring and is fast. Ordering the modes
by frequency therefore orders them by how often the shape changes sign
along the chain, a fact [§2.4.2](02-linear-algebra.md#242-sturm-sequences-and-bisection)
proved exactly for tridiagonal matrices by counting signs.

#### The Mass-Weighted Matrix D

With unequal masses one could diagonalize `M⁻¹K`, but that matrix is not
symmetric. Symmetry is what guarantees real eigenvalues, orthogonal
eigenvectors and Jacobi's convergence. Jacobi's method needs it in a
concrete way: each step in
[§2.4.1](02-linear-algebra.md#241-the-jacobi-method) is a rotation
`JᵀAJ` that zeroes one symmetric pair `a_pq = a_qp`, and a nonsymmetric
matrix has no such pairs to zero.

To keep the symmetry, weight each coordinate
by the square root of its mass, `q = M^{−1/2} u`. The idea is to change
units so that the kinetic energy looks the same in every direction. In
the new coordinates `T = ½ u̇ᵀu̇`: the displacement of a heavy mass counts
`√m` times over, and after that every coordinate carries unit mass. The kinetic-energy ellipse has become a circle. A circle looks the
same in every rotated frame, so the rotations that straighten the
potential-energy ellipse cannot spoil it. Multiplying
`M^{1/2} ü = −K M^{−1/2} u` on the left by `M^{−1/2}` gives

    ü = −D u,    D = M^{−1/2} K M^{−1/2},    Dᵢⱼ = Kᵢⱼ / √(mᵢ mⱼ).

`D` is symmetric, and `uᵀDu = qᵀKq ≥ 0`, so it is positive semidefinite.
Its eigenvalues are the `ω_k² ≥ 0` and its eigenvectors `e_k` are
orthonormal. The matrices are similar, `M⁻¹K = M^{−1/2} D M^{1/2}`, so they
share eigenvalues. The displacement shapes `v_k = M^{−1/2}e_k` are
orthogonal in the **mass-weighted** inner product,
`v_aᵀ M v_b = e_aᵀ e_b = δ_ab`, but not in the ordinary one. In the book's
program, `normal_modes` forms `D` and calls `jacobi_vec`, a version of the
course's Jacobi routine that also accumulates eigenvectors.

The three ways of writing the same problem compare as follows:

| Form | Symmetric? | Eigenvectors orthogonal in | Solve with |
|---|---|---|---|
| `K v = ω² M v` | both sides | `vᵀMv` (mass-weighted) | a generalized solver |
| `M⁻¹K v = ω² v` | no | no inner product of its own | a general nonsymmetric solver |
| `D e = ω² e` | yes | `eᵀe` (ordinary) | Jacobi, unchanged |

All three have the same eigenvalues. Only the last fits the tools of
Chapter 2. The mass-weighted inner product is the kinetic energy in
disguise: `½ v̇ᵀMv̇` measures a velocity with the masses as weights, and
two modes are orthogonal when their cross term in the kinetic energy
vanishes. Orthogonality in this sense is what makes the energy of a
superposition equal to the sum of the energies of its parts.

**Example 4.2** (unequal masses: symmetric D versus M⁻¹K). Set `m₂ = 2` in
Example 4.1. The determinant is
`(2 − ω²)(2 − 2ω²) − 1 = 2ω⁴ − 6ω² + 3 = 0`, so `ω² = (3 ± √3)/2`:

```text
--- Example 4.2: unequal masses: symmetric D versus M^-1 K
M^-1 K off-diagonals: -1.00 and -0.50 (not symmetric)
D off-diagonals: -0.707107 and -0.707107
omega^2 = 0.633975 2.366025   roots of 2w^4 - 6w^2 + 3: 0.633975 2.366025
q1 . q2 = 0.204124   q1^T M q2 = 5.6e-17
```

`D` is symmetric, and its eigenvalues are the roots of the characteristic
polynomial. The last line shows that the two shapes have a plain dot
product of `0.204` while their mass-weighted product is zero to rounding.
Normalizing mode shapes with the plain dot product when the masses differ
is a common bug, and it makes the energy bookkeeping wrong.

#### Exercises

**Exercise 4.1.** Three unit masses hang between two walls on four unit
springs. Find the three squared frequencies by hand.

<details><summary>Answer</summary>

`det(tridiag(−1, 2, −1) − λI) = (2 − λ)[(2 − λ)² − 2]`, which gives
`λ = 2 − √2, 2, 2 + √2`: `0.585786, 2, 3.414214`. This is Chapter 2's
Jacobi test matrix.

</details>

**Exercise 4.2.** Two unit masses are tied to walls by springs `κ = 1` and
to each other by a weak spring `ε = 0.05`. Find the normal frequencies.
Mass 1 is displaced and released. Find the period of the beat with which
energy moves between the masses.

<details><summary>Answer</summary>

In-phase motion leaves the weak spring unstretched, so `ω₁ = 1`. Antiphase
motion gives `ω₂ = √(1 + 2ε) = 1.048809`. Then
`q₁ = ½(cos ω₁t + cos ω₂t) = cos(ω̄t) cos(Δω t/2)`, and the envelope repeats
with period `2π/(ω₂ − ω₁) = 128.73`.

</details>

### 4.1.2 Decoupling: Modal Coordinates and Energy

This section uses the eigenvectors to change basis, splits the energy into
modal parts, and explains the time-step limit of Chapter 3's integrators.
Section 4.1.1 found the modes. Here they become a coordinate system in
which nothing is coupled.

#### Modal Coordinates and Energy Mode by Mode

Put the orthonormal eigenvectors of `D` into the columns of `U`, so
`UᵀDU = Ω² = diag(ω_k²)`. The **modal coordinates** `a = Uᵀu` obey

    ä = −Uᵀ D U a = −Ω² a,   that is   ä_k = −ω_k² a_k,

so each one is an independent oscillator,
`a_k(t) = a_k(0) cos ω_k t + (ȧ_k(0)/ω_k) sin ω_k t`. Because `U` is
orthogonal, the energy separates too:

    H = ½ u̇ᵀu̇ + ½ uᵀDu = Σ_k ( ½ ȧ_k² + ½ ω_k² a_k² ) = Σ_k E_k,

and `dE_k/dt = ȧ_k(ä_k + ω_k² a_k) = 0`. The middle step deserves a word.
Because `U` is orthogonal, `u̇ᵀu̇ = ȧᵀUᵀUȧ = ȧᵀȧ`: lengths do not change
under a rotation, which is the same invariance that kept the Frobenius norm
fixed under Jacobi's rotations in
[§2.4.1](02-linear-algebra.md#241-the-jacobi-method). In the potential term
`uᵀDu = aᵀUᵀDUa = aᵀΩ²a`, and a diagonal matrix has no cross terms. Without
orthogonality the kinetic energy would pick up cross terms `ȧ_k ȧ_l`, and
energy could flow between modes through them.

A linear system with `N` degrees of
freedom therefore has `N` conserved quantities. Think of `N` sealed bank
accounts with no transfers between them: whatever each held at the start
it holds forever. Energy put into a mode stays
there, so a linear system never thermalizes, that is, never shares its
energy out evenly the way a gas does. Fermi, Pasta and Ulam (1955)
added a weak nonlinearity to such a chain and expected the energy to spread
evenly among the modes. It did not. That surprise opened the field of
nonlinear lattices. This book's nonlinear systems start with the single
pendulum of [Chapter 5](05-pendulum.md) and the coupled two-variable
systems of [Chapter 6](06-coupled-systems.md).

**Example 4.3** (modal decomposition of a center pluck). Displace the middle
mass of the five-mass chain by 1, so `q = (0, 0, 1, 0, 0)` and the energy is
`½K₃₃ = 1`. Project `q` on the Jacobi eigenvectors:

```text
--- Example 4.3: modal decomposition of a center pluck
 k   omega_k    a_k        E_k
 1  0.517638  +0.577350  0.044658
 2  1.000000  +0.000000  0.000000
 3  1.414214  -0.577350  0.333333
 4  1.732051  +0.000000  0.000000
 5  1.931852  +0.577350  0.622008
sum a_k^2 = 1.000000000000000   sum E_k = 1.000000000000000   (1/2) q^T K q = 1.0
```

The squared amplitudes add to `|q|² = 1` (Parseval's identity), and the
mode energies add to the total. Modes 2 and 4 are absent. They are
antisymmetric under reflection of the chain, while the pluck is symmetric,
so the projection vanishes. Most of the energy goes into the stiffest mode,
because a sharp, localized displacement is mostly short wavelength.

The amplitudes of modes 1, 3 and 5 are equal in size, yet their
energies differ, because each energy weights its amplitude by `ω_k²`. As
with a stiff spring, the same displacement costs more energy in a stiff
mode.

#### Verlet Acts Mode by Mode

Velocity Verlet from Chapter 3 is written once in the book's program,
behind a function-pointer interface for the acceleration:

```c
static void verlet_step(AccelFn accel, const void *sys, int n, double h,
                        double *q, double *v, double *acc)
{
    for (int i = 0; i < n; i++) { v[i] += 0.5 * h * acc[i]; q[i] += h * v[i]; }
    accel(sys, q, acc);
    for (int i = 0; i < n; i++) v[i] += 0.5 * h * acc[i];
}
```

For a linear force every operation in the step is linear, so the step
commutes with `a = Uᵀq`. Running Verlet on the chain is the same as running
it on each mode `ä_k = −ω_k² a_k` and transforming back. (For unit masses
`u = q`; with unequal masses the same holds in the mass-weighted
coordinates.) A Verlet step is a sequence of additions, scalings and
products with `D`, and each can be done before or after the rotation `Uᵀ`
with the same result. Any integrator built from linear operations on a linear system
acts mode by mode, which is why the single-oscillator analysis of
[§3.2](03-ode-integrators.md#32-linear-stability-and-the-oscillator-test)
is not an idealization but the whole story for coupled linear systems.

Mode by mode, Verlet sees the oscillator `ä = −ω²a`. Rescaling time by
`ω` turns it into Chapter 3's unit oscillator with step `hω`, so every
result of Chapter 3 carries over with `h` replaced by the dimensionless
`hω`. An integrator never sees `h` or `ω` separately, only the fraction of
a radian the mode turns through in one step.

If you eliminate
`v`, you get the recurrence `a_{n+1} − 2a_n + a_{n−1} = −h²ω²a_n`, with
solutions `λⁿ` where `λ² − (2 − h²ω²)λ + 1 = 0`. When the roots are complex
they are `e^{±iΩh}`, with

    cos(Ωh) = 1 − h²ω²/2,   Ω = ω (1 + h²ω²/24 + O(h⁴)).

This is the eigenvalue condition of the Verlet matrix in
[§3.2.2](03-ode-integrators.md#322-predicting-the-courses-energy-errors),
`cos θ = 1 − h²/2`, with `h` replaced by `hω`. Look at the recurrence once
more: its left side is the second difference of
[§1.3.2](01-floating-point.md#132-richardson-extrapolation-and-the-spectral-view),
taken in time instead of space. Chapter 1 found that the second difference
turns `−k²` into `−(4/h²) sin²(kh/2)`. Here the same symbol turns `−Ω²`
into `−(4/h²) sin²(Ωh/2)`, and setting it equal to `−ω²` is the formula
above in another form, since `1 − cos x = 2 sin²(x/2)`. Verlet's
frequency error is Chapter 1's modified wavenumber, read along the time
axis.

The phase error is second order and grows linearly in time. The shadow
Hamiltonian of Chapter 3 also carries over. Verlet conserves
`½v² + ½ω²q²(1 − h²ω²/4)` exactly for each mode, so the true energy
oscillates by a relative amount of about `h²ω²/4` and never drifts.

| Quantity | One oscillator ([Chapter 3](03-ode-integrators.md)) | Mode `k` of a chain |
|---|---|---|
| per-step rotation angle | `cos θ = 1 − h²/2` | `cos(Ω_k h) = 1 − h²ω_k²/2` |
| relative frequency error | `h²/24` | `h²ω_k²/24` |
| maximum relative energy error | `h²/4` | `h²ω_k²/4` |
| stable when | `h < 2` | `hω_k < 2` |

Every entry in the right column depends on the mode, and every one is
worst for the stiffest mode. The rest of this section follows from that.

**Example 4.4** (exact modal evolution versus velocity Verlet). Pluck mass 1
of the five-mass chain and integrate to `t = 20`. The reference is the
exact modal solution `q(t) = U diag(cos ω_k t) Uᵀ q(0)`:

```text
--- Example 4.4: exact modal evolution versus velocity Verlet
h = 0.02: max |q - q_exact| = 6.966e-04   max |dE/E| = 2.379e-04
h = 0.01: max |q - q_exact| = 1.741e-04   max |dE/E| = 5.949e-05
error ratio 4.000 (second order: 4)   bound h^2 w_max^2/4 at h = 0.01: 9.330e-05
```

Halving `h` divides the error by 4.000, as second order requires. The
energy error stays within the shadow bound set by the stiffest mode,
`ω_max = 1.931852`. For a linear system, diagonalizing once and evaluating
cosines is exact and beats any time stepper.

The modal solution reads the answer off a clock face, with no history; a
time stepper walks there and adds a little phase error at every step.
Time steppers earn their keep when the force is nonlinear and no fixed
set of modes exists, from [Chapter 5](05-pendulum.md) on.

#### The Stiffest Mode Sets the Time Step

The two roots multiply to 1. If they are real and distinct, one of them has
`|λ| > 1` and grows. They are complex only when `|2 − h²ω²| ≤ 2`, that is,
when `hω ≤ 2`. Every mode must satisfy this, so the stiffest mode decides:

    h < h_crit = 2 / ω_max.

This is the Courant–Friedrichs–Lewy (CFL) condition for waves. A finer
lattice has a higher `ω_max`, so it forces a smaller step.

A convoy of ships sails at the speed of its slowest member. A time
stepper on a coupled system is the reverse: it must step at the pace of
its *fastest* member, because a single mode that turns through more than
two radians per step is unstable, whatever the others do. The slow modes,
which usually carry the physics of interest, are then resolved with far
more steps per period than they need. The ratio `ω_max/ω_min` measures
the waste. Its square is the condition number of `K` that
[§2.2.1](02-linear-algebra.md#221-norms-and-the-condition-number) computed
for `tridiag(−1, 2, −1)` and called the stiffness ratio there, and it grows
like `N²`. The number of steps needed to follow the slowest mode for one
period therefore grows like `N`.

The bound `hω < 2` is the edge of Verlet's stability interval on the
imaginary axis, like the boundaries
[§3.2.1](03-ode-integrators.md#321-the-amplification-factor) located for
Euler (none) and RK4 (somewhat wider). No explicit method escapes the rule
that the fastest mode sets the step.

**Example 4.5** (the stiffest mode sets Verlet's time step). For the
five-mass chain `h_crit = 2/(2 sin(5π/12))`. Run Verlet just below and just
above it:

```text
--- Example 4.5: the stiffest mode sets Verlet's time step
omega_max = 1.931852   h_crit = 2/omega_max = 1.035276
h = 1.00: max |q| over 200 steps = 1.000
h = 1.07: max |q| over 200 steps = 6.2e+43   growth per step 1.6763 (theory 1.6763)
```

At `h = 1.00` the phases are badly wrong, but the motion stays bounded. At
`h = 1.07` the top mode grows by the larger root `1.6763` each step, and
that single unstable mode ruins the run. In a stiff system the fastest mode
sets the step, even when it carries almost no energy.

#### Exercises

**Exercise 4.3.** Predict whether Verlet is stable for the end-plucked
five-mass chain at `h = 1.03` and `h = 1.04`. Then run 2000 steps of each.

<details><summary>Answer</summary>

`h_crit = 1.035276`, so `h = 1.03` is stable: the largest displacement stays
below 1. `h = 1.04` is unstable. Although `h` exceeds `h_crit` by less than 0.5%,
the growth factor per step is already 1.210, because just past the limit
it rises like the square root of `h²ω²_max − 4`; after 2000 steps the
displacement reaches about `10¹⁶⁴`.

</details>

**Exercise 4.4.** Expand `Ωh = arccos(1 − x²/2)` with `x = hω` to obtain
`Ω/ω = 1 + x²/24 + 3x⁴/640 + …`. Evaluate `Ω/ω − 1` for the top mode of the
five-mass chain at `h = 0.1`.

<details><summary>Answer</summary>

Set `1 − cos θ = θ²/2 − θ⁴/24 + θ⁶/720` equal to `x²/2` and solve by
iteration: `θ = x + x³/24 + 3x⁵/640`. With `x² = 0.03732`, the exact value is
`Ω/ω − 1 = 0.001562`, and the leading term gives `0.001555`.

</details>

## 4.2 The Fixed-End Chain and the Sine Transform

The chain with both ends fixed is the course's own example and the simplest
exactly solvable case. Its eigenvalues follow from a formula, and its
eigenvectors form a fast transform. Sub chapter 4.1 needed Jacobi to find
the modes. Here a symmetry argument finds them by hand, and Jacobi becomes
the check rather than the method.

### 4.2.1 Eigenvalues of tridiag(−1, 2, −1)

This section derives `ω_k = 2 sin(kπ/(2(N + 1)))` and measures how fast the
chain approaches a continuous string.

#### The Standing-Wave Ansatz

The derivation repeats that of
[§2.3.1](02-linear-algebra.md#231-the-model-problem-tridiag1-2-1), where the
same matrix served as a test case with known answers. The algebra is the
same. What is new is the reading: there `λ_k` was a number for checking
convergence rates, and here `√λ_k` is a pitch you could hear.

A clamped string vibrates in sine shapes, so try `q_j = sin(jθ)`. Then
`q₀ = 0` holds automatically. The identity
`sin((j + 1)θ) + sin((j − 1)θ) = 2 sin(jθ) cos θ` gives

    (Kq)_j = −sin((j−1)θ) + 2 sin(jθ) − sin((j+1)θ) = 2(1 − cos θ) sin(jθ),

so the eigenvalue is `2(1 − cos θ) = 4 sin²(θ/2)`, provided the far end also
holds: `sin((N + 1)θ) = 0`, so `θ = kπ/(N + 1)`. The two boundary
conditions play different roles. The left wall is satisfied for free,
because every sine starts at zero. The right wall is what quantizes: only
sines that fit a whole number of half-wavelengths between the walls
survive, exactly as for a guitar string. The values `k = 1, …, N`
are distinct. `k = N + 1` gives the zero vector, and larger `k` repeat
earlier modes, because sampled at integer `j` a sine with a large `θ` is
indistinguishable from one with a smaller angle. Section 4.3.2 explains
this repetition as aliasing. Hence

    ω_k = 2 sin( kπ / (2(N + 1)) ),   v_k(j) = sin( jkπ/(N + 1) ).

All frequencies lie below 2 (in units of `√(κ/m)`). The lowest mode is a
single arch. The highest has neighbors in near antiphase.

The count is worth a remark. A continuous string has infinitely many
modes, one for every whole number of half-wavelengths. A chain of `N`
masses has exactly `N`, because it has `N` degrees of freedom and the
eigenvectors must form a basis. The chain keeps the string's low notes,
slightly flattened, and simply does not have the high ones.

**Example 4.6** (the course's five-mass chain). The book's program calls
the course's `demo_normal_modes` unchanged. It diagonalizes `K` with
`jacobi_eigenvalues(K, N, eig)` from Chapter 2. The program then measures
the worst deviation itself:

```text
--- Example 4.6: the course's five-mass chain
chain of 5 masses: computed vs analytic frequencies
  mode 1: omega = 0.517638  exact = 0.517638
  mode 2: omega = 1.000000  exact = 1.000000
  mode 3: omega = 1.414214  exact = 1.414214
  mode 4: omega = 1.732051  exact = 1.732051
  mode 5: omega = 1.931852  exact = 1.931852
  [PASS] all 5 normal-mode frequencies match theory
max |omega - 2 sin(k pi/12)| = 5.6e-16
```

The course tests to `10⁻⁹`, but the agreement is at the rounding level.
The middle frequencies are `2 sin(π/6) = 1`, `2 sin(π/4) = √2` and
`2 sin(π/3) = √3`.

#### The Continuum Limit and Its Error

Give the chain spacing `a`, length `L = (N + 1)a`, mass `m` and spring `κ`.
It models a string with wave speed `c = a√(κ/m)` and lowest frequency
`πc/L`. In these units the chain's lowest frequency is
`2√(κ/m) sin(πa/(2L))`, so

    ω₁/(πc/L) = sin(x)/x,   x = π/(2(N + 1)),   error ≈ x²/6 = π²/(24(N + 1)²).

This is Chapter 1's truncation error in another form. The second difference
of `sin(kx)`, divided by `a²`, is `−k²(1 − k²a²/12 + …)`, so `ω²` is low by
`k²a²/12` and `ω` by half of that.

To see the step from `ω²` to `ω`, write `ω² = ω₀²(1 − δ)` with
`δ = k²a²/12` small. Then `ω = ω₀√(1 − δ) ≈ ω₀(1 − δ/2)`: a square root
halves a small relative error. For the lowest mode `ka = π/(N + 1)`, so
`δ/2 = π²/(24(N + 1)²)`, the same error as the `sin(x)/x` expansion
gives. The two routes agree because they are one calculation:
[§1.3.2](01-floating-point.md#132-richardson-extrapolation-and-the-spectral-view)
showed that the second difference replaces `k²` by `(4/a²) sin²(ka/2)`,
and the chain frequency is the square root of that.

Why is the chain always too *slow*? The second difference measures
curvature from three points, and a chord drawn across an arch always
bends less than the arch does. A polygon inscribed in a circle has the
same flaw: its sides cut corners, so its perimeter falls short of the
circumference. The spring forces, which respond to the measured
curvature, are therefore a little weak, and a weaker restoring force
gives a lower frequency. Making the lattice finer shrinks the corners
being cut, and the error falls like `a²`.

**Example 4.7** (the continuum limit and its O(1/N²) error). Diagonalize
chains of 10 to 80 masses with Jacobi:

```text
--- Example 4.7: the continuum limit and its O(1/N^2) error
   N   omega_1 (N+1)/pi   rel. error    error*(N+1)^2
  10   0.9966048394    3.3952e-03    0.410814
  20   0.9990677585    9.3224e-04    0.411118
  40   0.9997553817    2.4462e-04    0.411203
  80   0.9999373227    6.2677e-05    0.411226
limit pi^2/24 = 0.411234
```

The scaled error converges to `π²/24`. The chain always vibrates slightly
too slowly, and the error grows like `k²` for higher modes. The top modes
have no continuum counterpart at all. They are lattice modes, which
Section 4.3 explains through the dispersion relation.

| | Continuous string | Chain of `N` masses |
|---|---|---|
| number of modes | infinite | `N` |
| mode shapes | `sin(kπx/L)` | `sin(jkπ/(N + 1))`, the same sines sampled at the masses |
| frequencies | `kπc/L`, evenly spaced | `2√(κ/m) sin(kπ/(2(N + 1)))`, crowded near the top |
| highest frequency | none | `2√(κ/m)` |
| low modes | exact | low by a relative `π²k²/(24(N + 1)²)` |

The mode shapes agree exactly at the masses. All the difference is in the
frequencies, and it is small for long waves and large for short ones.
This is the pattern of every discretization in this book: a grid
represents waves that span many grid points well and those that span only
a few grid points poorly.

#### Exercises

**Exercise 4.5.** How many masses are needed for `ω₁` to match the string
to within 0.1%?

<details><summary>Answer</summary>

`π²/(24(N + 1)²) < 10⁻³` requires `(N + 1)² > 411.2`, so `N + 1 ≥ 21`. The
exact criterion `1 − sin x/x < 10⁻³` confirms `N = 20`, with error
`9.32×10⁻⁴`, while `N = 19` gives `1.03×10⁻³`.

</details>

**Exercise 4.6.** Sketch the highest mode for `N = 5`. Explain why
`ω_N → 2` as `N → ∞` and why 2 bounds every frequency.

<details><summary>Answer</summary>

`sin(5jπ/6) = (½, −√3/2, 1, −√3/2, ½)`: the signs alternate. If neighbors
move exactly in antiphase, a mass at `q` feels `(−q − q) + (−q − q) = −4q`,
so `ω² = 4`. Gershgorin's theorem (Chapter 2) bounds every eigenvalue of
`tridiag(−1, 2, −1)` by `|λ − 2| ≤ 2`.

</details>

### 4.2.2 Mode Shapes: the DST-I Basis

The eigenvectors matter as much as the eigenvalues. For the fixed chain
they are a classical orthogonal transform.

#### Eigenvectors Are Sines

The sine vectors are eigenvectors of a symmetric matrix with distinct
eigenvalues, so they are orthogonal. Their norm follows from a geometric
sum (Exercise 4.7):

    Σ_{j=1}^{N} sin(jkπ/(N+1)) sin(jlπ/(N+1)) = (N + 1)/2 · δ_kl.

So `S_kj = √(2/(N + 1)) sin(jkπ/(N + 1))` is orthogonal. It is also
symmetric, so `S⁻¹ = S`. (Orthogonal means `S⁻¹ = Sᵀ`, and symmetric means
`Sᵀ = S`.) Like a mirror, which undoes itself, the same routine converts
displacements to amplitudes and back. This
is the **type-I discrete sine transform**
(DST-I).

The DST is the discrete cousin of the Fourier sine series that represents
a plucked string as a sum of harmonics. The series needs infinitely many
terms and an integral for each coefficient. The DST needs `N` terms, and
each coefficient is a finite sum, with no approximation, because the
chain has only `N` modes to begin with. Strang (1999) shows that each of the classical sine and cosine
transforms is the eigenbasis of a second-difference matrix with particular
boundary conditions. That is why they appear wherever a Laplacian is
discretized.

**Example 4.8** (Jacobi eigenvectors are the DST-I basis). Jacobi knows
nothing about sines. Compare its eigenvectors with the normalized sine
vectors:

```text
--- Example 4.8: Jacobi eigenvectors are the DST-I basis
fixed chain of 5: max |1 - overlap| with sin(jk pi/(N+1)) = 4.4e-16
```

The overlaps are 1 to two units of machine epsilon. Each eigenvalue is
simple, so its eigenvector is fixed up to sign, and Jacobi finds it to full
precision. The point is worth stating plainly. Jacobi was given a table of
numbers and rotated until the off-diagonal entries vanished. It was never
told that the answer is a sine. The sines appear because the matrix
contains the symmetry of the chain, and any correct method must find
them. When a general solver reproduces a closed form to rounding, it
checks both the solver and the derivation at once. Demmel and Veselić (1992) showed that Jacobi is often more
accurate than QR-based methods.

#### The Sine Transform of an Initial Condition

The modal amplitudes of any displacement are `a = Sq`. No eigensolver is
needed, and an FFT of length `2(N + 1)` evaluates `S` in `O(N log N)`.

Jacobi computes the eigenvectors at `O(N³)` cost and then projects; the
DST uses eigenvectors known in closed form. The first route works for any
chain, the second only for a uniform one, where it is far cheaper
(Section 4.4.3). For
a pluck of mass `j₀` of the five-mass chain,
`a_k = √(1/3) sin(j₀kπ/6)`. With `j₀ = 3` this gives the `±0.577350` of
Example 4.3.

**Example 4.9** (the sine transform of an end pluck). Apply `dst1`, a direct
implementation of `S`, to `q = (1, 0, 0, 0, 0)`, apply it again, and compare
with the Jacobi projections:

```text
--- Example 4.9: the sine transform of an end pluck
 k    a_k (DST)   E_k = w_k^2 a_k^2 / 2
 1    0.288675    0.011165
 2    0.500000    0.125000
 3    0.577350    0.333333
 4    0.500000    0.375000
 5    0.288675    0.155502
sum E_k = 1.000000000000000   |DST(DST(q)) - q| = 2.2e-16   |a_DST - a_Jacobi| = 5.0e-16
```

The amplitudes are symmetric in `k`, since `sin(kπ/6) = sin((6 − k)π/6)`.
The energies are not: the factor `ω_k²` pushes them toward high `k`, and
only 1.1% of the energy is in the fundamental. A guitar string plucked near
the bridge sounds bright for the same reason. Applying `S` twice returns
`q`, and the result agrees with Jacobi to rounding.

Compare this end pluck with the center pluck of Example 4.3. The center
pluck sits at a point of mirror symmetry, so it excites only the
symmetric modes 1, 3 and 5. The end pluck has no such symmetry and
excites all five. Where the chain is struck decides which notes sound,
and a guitarist uses this by moving the picking hand: near the middle for
a mellow tone, near the bridge for a bright one.

#### Exercises

**Exercise 4.7.** Prove the orthogonality relation above. Write
`sin A sin B = ½[cos(A − B) − cos(A + B)]` and use
`Σ_{j=1}^{N} cos(jpπ/(N + 1)) = −(1 + (−1)^p)/2` for `0 < p < 2(N + 1)`.

<details><summary>Answer</summary>

The cosine sum follows from `Σ_{j=0}^{2N+1} e^{ijpπ/(N+1)} = 0` and the
symmetry `j ↔ 2(N + 1) − j`. For `k ≠ l`, `|k − l|` and `k + l` have the
same parity, so the two sums cancel. For `k = l` the first sum is `N` and
the second is `−1`, which gives `(N + 1)/2`.

</details>

**Exercise 4.8.** For the end pluck, compute by hand the fraction of the
energy in mode 5 and in mode 1.

<details><summary>Answer</summary>

`E_k = ½ · 4 sin²(kπ/12) · (1/3) sin²(kπ/6)`. This gives `E₅ = 0.15550` and
`E₁ = 0.011165`. The total is 1, so the fractions are 15.5% and 1.1%.

</details>

## 4.3 The Periodic Ring: Translation Invariance and Dispersion

Join the last mass to the first. A **ring** has no ends, so every site is
equivalent, and that symmetry alone fixes the eigenvectors.

The fixed chain was solved by guessing sines and checking. That works,
but it does not say where the guess came from. The ring answers that
question. Removing the walls removes the last feature that distinguishes
one site from another, and a system that looks the same from every site
must have modes that look the same from every site, up to a phase. Those
are plane waves. This sub chapter makes the argument precise and then
reads the physics from the one formula it produces.

### 4.3.1 Circulant Matrices and the Discrete Fourier Transform

This section shows why the discrete Fourier transform (DFT) diagonalizes
every translation-invariant linear system.

#### Why the DFT Diagonalizes a Circulant

On a ring of `N` unit masses (`q_N ≡ q₀`), `K` is `tridiag(−1, 2, −1)` with
extra `−1` entries in two corners. Each row is the previous one shifted, so
`K_ij = c_{(j−i) mod N}`: the matrix is **circulant**. With the shift
`(Sq)_j = q_{j+1}`, `K = 2I − S − S⁻¹` is a polynomial in `S`, so it shares
the eigenvectors of `S`. `Sv = λv` means `v_{j+1} = λv_j`, and wrapping
around requires `λ^N = 1`:

    v_j = e^{ikj},   k = 2πm/N,   λ_m = Σ_j c_j e^{−ikj} = 2 − 2cos k = 4 sin²(k/2).

The step "shares the eigenvectors" deserves its intermediate line. If
`Sv = λv`, then `S(Kv) = K(Sv) = λ(Kv)`, because `K` and `S` commute. So
`Kv` is again an eigenvector of `S` with the same eigenvalue `λ`. The `N`
values `λ = e^{2πim/N}` are distinct, so each eigenvector of `S` is unique
up to a factor, and `Kv` must be a multiple of `v`. That multiple is the
eigenvalue of `K`. The argument uses only two facts: `K` commutes with the
shift, and the shift has distinct eigenvalues. It never looks at the
entries of `K`, which is why it applies to every translation-invariant
system, whatever its springs.

A round table makes the idea concrete. Seat `N` identical guests, each
connected to their neighbors by identical springs, and rotate the table
by one seat. Nothing observable has changed. A mode is a pattern of
motion, and rotating a mode must give a mode at the same frequency. The
plane waves are the patterns that rotation leaves unchanged except for a
phase `e^{ik}`, so they are the natural modes of the table.

The eigenvectors are the columns of the DFT matrix, and the eigenvalues
are the DFT of one row. Diagonalizing a circulant costs one FFT.

**Example 4.10** (the ring of eight). The allowed wavenumbers are
`k = 0, ±π/4, ±π/2, ±3π/4, π`:

```text
--- Example 4.10: the ring of eight
ring of 8: omega^2 = 0.0000 0.5858 0.5858 2.0000 2.0000 3.4142 3.4142 4.0000
zero mode |omega^2| = 2.6e-17, its shape deviates from uniform 1/sqrt(8) by 3.9e-16
max |omega^2 - 4 sin^2(pi m/8)| = 4.4e-15
```

The program prints values below `5×10⁻⁵` as `0.0000` so that rounding does
not show up as `−0.0000`. A **zero mode** appears: the uniform shape
`ω = 0` is a rigid translation of the whole ring. In field theory it is
called a Goldstone mode, and its conserved quantity is the total momentum
(Noether's theorem). Every other eigenvalue except `k = π` is **doubly
degenerate**, because `±k` are waves running in opposite directions. Within
a degenerate pair, Jacobi returns an arbitrary real orthonormal basis,
usually mixtures of `cos kj` and `sin kj`. Compare eigenvalues or
subspaces, never individual vectors.

A ripple on a circular pond shows why. A standing wave across the pond
can point in any direction, and every direction gives the same frequency.
Which direction one calls "the" mode is a choice, not physics. On the ring
the left- and right-running waves `e^{±ikj}` span a two-dimensional space,
and any rotation of a basis within it is equally valid. Jacobi picks one
basis by accident of rounding.

The ring and the fixed chain compare as follows:

| | Fixed chain | Ring |
|---|---|---|
| boundary | walls, `q₀ = q_{N+1} = 0` | none, `q_N ≡ q₀` |
| eigenvectors | standing sines | running plane waves `e^{ikj}` |
| allowed `k` | `πm/(N + 1)`, `m = 1, …, N` | `2πm/N`, `m = 0, …, N − 1` |
| zero mode | no | yes, rigid translation |
| degeneracy | none | `±k` pairs |
| transform | DST-I | DFT |

The two systems share the bulk law `ω² = 4 sin²(k/2)` and differ only in
which `k` the ends allow, a point the next topic makes formal. The ring's
matrix also appears as Exercise 2.12, under
[§2.3.1](02-linear-algebra.md#231-the-model-problem-tridiag1-2-1).

#### Plane Waves and the Dispersion Relation

Substitute `q_j = e^{i(kj − ωt)}` into `q̈_j = q_{j+1} − 2q_j + q_{j−1}` and
cancel the common factor:

    −ω² = e^{ik} − 2 + e^{−ik}   ⇒   ω(k)² = 2(1 − cos k) = 4 sin²(k/2).

This is the **dispersion relation** of the monatomic chain. The boundary
conditions only select the allowed `k`: `2πm/N` on the ring, and
`πm/(N + 1)` for the fixed chain, whose sines are sums of `±k` waves. The
second choice reproduces `ω_m = 2 sin(mπ/(2(N + 1)))`. The curve itself
belongs to the bulk material.

One way to hold this in mind: the dispersion relation is the menu, and
the boundary conditions decide which dishes reach the table. A longer
chain or a different boundary changes the selection, a denser or sparser
set of points on the same curve, but never the curve.

The formula is also an old acquaintance. It is the symbol of the second
difference from
[§1.3.2](01-floating-point.md#132-richardson-extrapolation-and-the-spectral-view),
`−(4/h²) sin²(kh/2)` with `h = 1`, now carrying physical meaning. In
Chapter 1 the gap between `4 sin²(k/2)` and `k²` was a truncation error to
be reduced. Here it is the physics of a lattice. The discretized wave
equation and the chain of masses are the same equations, so a numerical
analyst's "numerical dispersion" and a solid-state physicist's "phonon
dispersion" are one curve seen from two sides. The difference lies in
which side is the truth. For a crystal the lattice is real and the
continuum is the approximation.

Time discretization adds a dispersion of its own. Verlet's frequency
satisfies `cos(Ωh) = 1 − h²ω²/2` (Section 4.1.2), which makes `Ω > ω`:
time stepping speeds waves up, while the lattice slows them down. For the
chain at `h = 1`, substituting `ω² = 4 sin²(k/2)` gives
`cos Ω = 1 − 2 sin²(k/2) = cos k`, so `Ω = k`. The two errors cancel
exactly, and Verlet on the chain reproduces the continuous string. This
sheds light on Example 4.5, where the phases at `h = 1.00` are badly
wrong: they are wrong for the chain precisely because they are right for
the string. The cancellation is special to a uniform one-dimensional
chain at this one step, and it does not survive unequal masses or more
dimensions.

**Example 4.11** (circulant eigenvalues from one row). Compute `λ_m` as the
DFT of row 0 and check `|Kv − λv|` for all eight plane waves. Only
`m ≤ 4` is printed, since `m` and `8 − m` agree:

```text
--- Example 4.11: circulant eigenvalues from one row
 m   lambda_m = DFT of row 0   2 - 2 cos(2 pi m/8)
 0   +0.000000000000        0.000000000000
 1   +0.585786437627        0.585786437627
 2   +2.000000000000        2.000000000000
 3   +3.414213562373        3.414213562373
 4   +4.000000000000        4.000000000000
max |K v - lambda v| over all plane waves = 9.3e-15
```

Eight DFT coefficients reproduce the full Jacobi spectrum, and every plane
wave is an eigenvector to rounding. Symmetry has turned an eigenvalue
algorithm into a Fourier transform.

#### Exercises

**Exercise 4.9.** List the squared frequencies of a ring of six unit masses
with their multiplicities.

<details><summary>Answer</summary>

`4 sin²(πm/6)` for `m = 0, …, 5` gives `0, 1, 3, 4, 3, 1`. Sorted, that is
`0, 1, 1, 3, 3, 4`. The values `k = 0` and `k = π` are single, and the rest
come in `±k` pairs.

</details>

**Exercise 4.10.** Why does the ring have a zero mode while the fixed chain
does not? Which quantity does Verlet conserve exactly on the ring?

<details><summary>Answer</summary>

The walls break translation symmetry. On the ring every column of `K` sums
to zero, so the forces sum to zero, and each Verlet kick leaves `Σ p_j`
unchanged. The zero mode obeys `ä₀ = 0`, which Verlet integrates exactly:
the center of mass drifts uniformly.

</details>

### 4.3.2 Reading the Dispersion Curve

The curve `ω(k)` holds most of a lattice's physics. This section reads its
periodicity and its slope. Section 4.3.1 derived the curve from symmetry;
here the question is what its shape means for waves that travel.

#### The Brillouin Zone Is a Nyquist Band

For integer `j`, `e^{i(k + 2π)j} = e^{ikj}`. Wavenumbers that differ by `2π`
give the same displacements, because the wave exists only at the sites. One
period, `−π < k ≤ π`, therefore holds every distinct wave. It is the
**first Brillouin zone**, named after Léon Brillouin; Brillouin (1946)
gives a unified treatment of waves in periodic structures. The shortest
wavelength is 2 sites. Sampled signals behave the same way: frequencies `f`
and `f + 1/Δt` are indistinguishable, and the Nyquist frequency is
`1/(2Δt)`. A lattice samples a field at `Δx = a`, so the zone edge `π/a` is
its Nyquist wavenumber. The same reasoning sets the momentum grid of
[Chapter 12](12-quantum-dynamics.md)'s split-operator method.

Films show the effect. A wagon wheel in a film can
appear to turn slowly backward while the wagon speeds forward. The camera
samples the wheel at discrete times, and a spoke that advances almost one
full spoke spacing between frames looks the same as one that slipped back
a little. A lattice samples a wave at discrete places in the same way. A
wave that advances almost a full `2π` of phase from one site to the next
looks like a wave that slips back a little, a long wave running the other
way.

| | Sampled signal | Lattice |
|---|---|---|
| sampling step | time step `Δt` | lattice spacing `a` |
| what is sampled | a function of time | a displacement field in space |
| indistinguishable | `f` and `f + 1/Δt` | `k` and `k + 2π/a` |
| fundamental band | `−1/(2Δt) < f ≤ 1/(2Δt)` | `−π/a < k ≤ π/a`, the Brillouin zone |

The fixed chain of Section 4.2.1 showed the same thing without naming it:
mode numbers above `N + 1` repeated earlier modes, because their sines
alias onto ones already counted.

**Example 4.12** (wavenumbers alias like sampled frequencies). On the ring
of 8, compare `k = 7π/4` with `k − 2π = −π/4`:

```text
--- Example 4.12: wavenumbers alias like sampled frequencies
k = 7pi/4 and k - 2pi = -pi/4: max |cos(k j) - cos((k-2pi) j)| = 3.1e-15
omega(7pi/4) = 0.765367   omega(-pi/4) = 0.765367
```

The two patterns agree at every site, and both have frequency
`2 sin(π/8)`. The apparently fast wave is a long wave moving the other way.

#### Group Velocity and the Zone Edge

A pure plane wave fills the whole ring and carries no message: it has no
beginning or end to watch move. A signal must be localized, and the
simplest localized signal is made of just two waves. Add
`cos((k + δ)j − (ω + δω)t)` and `cos((k − δ)j − (ω − δω)t)`. The identity
`cos A + cos B = 2 cos((A + B)/2) cos((A − B)/2)` gives

    2 cos(kj − ωt) · cos(δ j − δω t).

The first factor is a fast carrier moving at `ω/k`. The second is a slow
envelope, a pattern of beats, and it moves at `δω/δ`. In the limit of
small `δ` that ratio is the slope `dω/dk`. This is Exercise 4.2's beat
again, now spread out in space: there two close frequencies made energy
slosh back and forth between two masses; here two close wavenumbers make
energy travel down the chain.

A general **wave packet** is a sum of many plane waves with `k` near `k₀`.
Expanding `ω(k) ≈ ω₀ + v_g(k − k₀)` turns the packet into a carrier
`e^{i(k₀j − ω₀t)}` times an envelope that depends only on `j − v_g t`. The
envelope, and with it the energy, moves at the **group velocity**

    v_g = dω/dk = cos(k/2)   (0 ≤ k ≤ π),

while crests move at the **phase velocity** `v_p = ω/k`. For long waves
both tend to 1, the sound speed `a√(κ/m)`. At the zone edge `v_g = 0`.
Neighbors move in antiphase, and `k = ±π` are the same wave
(Example 4.12), so the mode is a standing wave. In crystals this is Bragg
reflection.

On a continuous string `ω = ck`, so `v_p = v_g = c` for every
wavelength. Such a medium is **nondispersive**: a packet keeps its shape,
which is why a voice sounds the same across a quiet room. On the lattice
the curve bends over, the two velocities part, and each wavelength
travels at its own speed. A prism separates colors because glass is
dispersive for light in the same sense. Chapter 1 met the numerical
version of the effect in
[§1.3.2](01-floating-point.md#132-richardson-extrapolation-and-the-spectral-view):
a difference formula slows short waves, and a simulated pulse trails a
wake of lagging ripples. On the chain this is not an error but the
correct behavior of the lattice.

**Example 4.13** (a wave packet travels at the group velocity). On a ring of
1024 sites, build a right-moving Gaussian packet 30 sites wide from plane
waves with `0 < k < π`. Evaluate it exactly at `t = 0` and `t = 400`, and
track the center of the energy density
`e_j = ½q̇_j² + ¼[(q_{j+1} − q_j)² + (q_j − q_{j−1})²]`:

```text
--- Example 4.13: a wave packet travels at the group velocity
  k0      v_g = cos(k0/2)   measured    phase velocity omega/k
  1.5708  0.707107          0.706861    0.900316
  2.8000  0.169967          0.169908    0.703893
```

The energy moves at `cos(k₀/2)` to three decimals. The small deficit comes
from the packet's spread of wavenumbers, over which `v_g` varies. Near the
zone edge the crests run at 0.70 while the energy creeps at 0.17. A Verlet
simulation would bend `ω(k)` further through its own dispersion,
`cos(Ωh) = 1 − h²ω²/2`.

#### Exercises

**Exercise 4.11.** Find `v_p` and `v_g` at the zone edge. How can `v_p` be
nonzero when no energy moves?

<details><summary>Answer</summary>

`v_p = 2/π = 0.6366` and `v_g = 0`. The labels `k = π` and `k = −π` name the
same standing wave but give phase velocities of opposite sign, so `v_p`
has no physical meaning here.

</details>

**Exercise 4.12.** A ring is started with `q_j = cos(3πj/2)` and
`q̇_j = ω sin(3πj/2)`, meant to be a fast right-moving wave. Where does the
energy go?

<details><summary>Answer</summary>

`3π/2` aliases to `−π/2`. Since `ω = 2 sin(k/2)` on `0 < k < 2π`,
`v_g = cos(3π/4) = −0.7071`. The packet moves left as fast as a `k = π/2`
wave moves right.

</details>

### 4.3.3 Beyond the Band: Filters and the Density of States

The frequencies fill the band `0 ≤ ω ≤ 2`. This section covers what happens
outside the band and how the modes are distributed inside it.

#### The Chain as a Low-Pass Filter

If you drive the chain at `ω > 2`, the equation `cos k = 1 − ω²/2 < −1` has
no real solution. Try `k = π + iκ` (here `κ` is a decay rate per site,
not a spring constant). Since `cos(π + iκ) = −cosh κ` and
`cosh κ = 2cosh²(κ/2) − 1`,

    cosh(κ/2) = ω/2,   κ = 2 arccosh(ω/2),   q_j ∝ (−1)^j e^{−κj}.

The response is **evanescent**: it alternates in sign and decays. The chain
is a mechanical **low-pass filter** with cutoff `2√(κ/m)` (spring constant
`κ`, mass `m`). An LC ladder is
the same circuit (Exercise 4.14). Brillouin (1946) treats the mechanical,
electrical and optical filters together.

The physical reason for the cutoff is a limit on force. The strongest
restoring force any displacement pattern can produce is the sawtooth's
`4q` (Exercise 4.6). Drive a mass faster than that force can turn it
around and its neighbors cannot keep up. The motion is passed on only
partly, in antiphase, and dies out within a few sites, like a rope shaken
too fast to carry a wave.

**Example 4.14** (driving above the band edge). Apply a unit force to site 1
of a 40-mass fixed chain and solve `(K − ω²I)q = e₁` with the course's
`gauss_solve`. At `ω = 2.5`, `κ/2 = ln(1.25 + 0.75) = ln 2`, so each site
carries `−1/4` of the amplitude of the one before:

```text
--- Example 4.14: driving above the band edge
omega = 2.5: q_{j+1}/q_j for j = 1..5: -0.250000 -0.250000 -0.250000 -0.250000 -0.250000
  q_20/q_1 = -3.6380e-12   (-1/4)^19 = -3.6380e-12
  kappa = 2 arccosh(omega/2) = 1.386294 = 2 ln 2: 1.386294
omega = 1.0: max |q| on sites 1-10 = 1.0000, on sites 31-40 = 1.0000
```

Above the band, the amplitude falls by more than eleven orders of magnitude in 20
sites. Below it, the far end moves as much as the near end. Driving exactly
at a mode frequency makes `K − ω²I` singular. That is an undamped resonance,
and elimination then divides by a pivot that is zero or nearly zero.
In the language of
[§2.2.1](02-linear-algebra.md#221-norms-and-the-condition-number), the
condition number of `K − ω²I` is the largest distance `|λ_k − ω²|` over
the smallest, and it grows without bound as the drive approaches an
eigenvalue. Resonance and ill-conditioning are one phenomenon.

#### The Density of States and the Van Hove Singularity

On a ring the allowed `k` are evenly spaced, `2π/N` apart. The modes below
`ω` are those with `|k| < 2 arcsin(ω/2)`, so their fraction and its
derivative, the **density of states** per mode, are

    G(ω) = (2/π) arcsin(ω/2),   g(ω) = (2/π)/√(4 − ω²) = 1/(π v_g).

Evenly spaced `k` crowd together in `ω` wherever the curve is flat. At the
zone edge `v_g → 0` and `g` diverges like `1/√(2 − ω)`, a **van Hove
singularity**. Van Hove (1953) showed that one occurs at every stationary
point of `ω(k)`. Such singularities shape the heat capacity and optical
spectra of solids.

Picture cars spaced evenly on a road that climbs a hill and levels off
at the top. Seen from the side, their heights crowd together on the flat
summit. The wavenumbers are the evenly spaced cars, and `ω(k)` is the
road's height. Where the curve is flat, many `k` share nearly the same `ω`.
Chapter 2 saw this flatness from the other side: in
[§2.3.1](02-linear-algebra.md#231-the-model-problem-tridiag1-2-1) the top
eigenvalues of `tridiag(−1, 2, −1)` are crowded, which slows the power
iteration of the section after it.

**Example 4.15** (counting modes: the density of states). Count the modes
of a ring of 3000 below several frequencies:

```text
--- Example 4.15: counting modes: the density of states
 omega    fraction below (ring of 3000)   G = (2/pi) arcsin(omega/2)
 1.0000   0.333667                        0.333333
 1.4142   0.500000                        0.500000
 1.9000   0.797667                        0.797835
 1.9800   0.909667                        0.909893
modes in the top 1% of the band [1.98, 2]: 0.0901 of all modes
```

The counts follow `G` to about `1/N`, with `G(1) = 1/3` and `G(√2) = 1/2`
exactly. The top 1% of the band holds 9% of the modes. A uniform grid in
`ω` therefore misrepresents mode sums near the edge, and the substitution
of Exercise 4.13 removes the singularity.

#### Exercises

**Exercise 4.13.** Derive `g(ω)` for the monatomic chain, verify
`∫₀² g dω = 1`, and explain the van Hove singularity at `ω = 2`. What
fraction of the modes lies above `ω = 1.9`?

<details><summary>Answer</summary>

Per mode, counting `±k`, `g(ω) = (dω/dk)⁻¹/π`. With `v_g = cos(k/2)` this is
`(2/π)/√(4 − ω²)`. The substitution `ω = 2 sin θ` gives
`∫₀^{π/2} (2/π) dθ = 1`. The divergence comes from `v_g → 0` at the zone
edge. The fraction above 1.9 is `1 − (2/π) arcsin(0.95) = 0.20217`.

</details>

**Exercise 4.14.** An LC ladder has series inductors `L` and shunt
capacitors `C`. Show that `LC V̈_j = V_{j+1} − 2V_j + V_{j−1}`, and find the
cutoff for `L = 1 mH` and `C = 1 μF`.

<details><summary>Answer</summary>

`C V̇_j = I_{j−1} − I_j` and `L İ_j = V_j − V_{j+1}`. Differentiate the
first equation and substitute the second. The cutoff is
`ω_c = 2/√(LC) = 63246 rad/s`, which is `f_c = 10066 Hz`.

</details>

## 4.4 Two Atoms per Cell, Defects, and Cost

Real crystals have several atoms per cell, and real materials have defects.
The first opens band gaps, and the second creates localized modes. The last
section counts what symmetry saves.

### 4.4.1 The Diatomic Chain

With two masses alternating, the symmetry is translation by two sites.
The argument of Section 4.3.1 still applies to that shift, but each of its
eigenspaces now holds two independent vectors, one per mass in the cell,
so symmetry reduces the problem to a 2×2 block per `k` instead of a single
number.

#### Acoustic and Optical Branches

Put light masses `m₁` at `A_n` and heavy masses `m₂` at `B_n`, joined by
unit springs `A_n–B_n` and `B_n–A_{n+1}`. A **unit cell** holds one of each:

    m₁ Ä_n = B_n − 2A_n + B_{n−1},    m₂ B̈_n = A_{n+1} − 2B_n + A_n.

By **Bloch's theorem** the eigenvectors are plane waves in the cell index
with one amplitude per sublattice: `A_n = A e^{i(kn − ωt)}` and
`B_n = B e^{i(kn − ωt)}`. Substituting gives a 2×2 problem for each `k`:

    m₁ω² A = 2A − (1 + e^{−ik}) B,    m₂ω² B = 2B − (1 + e^{ik}) A.

Setting the determinant to zero gives
`(2 − m₁ω²)(2 − m₂ω²) = |1 + e^{ik}|² = 4cos²(k/2)`, which is
`m₁m₂ω⁴ − 2(m₁ + m₂)ω² + 4 sin²(k/2) = 0`. With `s = 1/m₁ + 1/m₂`,

    ω²_± = s ± √( s² − 4 sin²(k/2)/(m₁m₂) ).

On the **acoustic** branch, `ω → 0` as `k → 0`, and the sublattices move
together. On the **optical** branch, `ω² = 2s` at `k = 0`, and the
sublattices move against each other. In ionic crystals that motion carries
a dipole that couples to light. At `k = π` the root is `|1/m₁ − 1/m₂|`, so
`ω²_− = 2/m₂` and `ω²_+ = 2/m₁`. At the acoustic top only the heavy atoms
move, each held by two springs. At the optical bottom only the light atoms
move. Between them lies the **gap** `(√(2/m₂), √(2/m₁))`.

Think of dancers in couples: in the acoustic branch each couple moves
together, in the optical branch partners pull against each other. To see
why a gap opens, set `m₁ = m₂ = 1`. Then `s = 2` and `ω²_± = 2 ± 2cos(k/2)`,
which is the monatomic curve with its upper half folded back into a zone
half as wide; at `k = π` both roots equal 2 and there is no gap. Unequal
masses split this meeting point, and the split is the gap.

**Example 4.16** (the diatomic ring: acoustic and optical branches). Take
`m₁ = 1`, `m₂ = 2` and 16 cells. Diagonalize the 32×32 matrix `D` with
Jacobi and compare with the branches at `k = 2πc/16`:

```text
--- Example 4.16: the diatomic ring: acoustic and optical branches
diatomic ring (m = 1, 2; 16 cells): acoustic top 1.000000, optical bottom 1.414214, optical top 1.732051
  gap (1.0000, 1.4142) = (sqrt(2/m2), sqrt(2/m1)); max |omega^2 - theory| = 3.1e-14
  eigenvalues strictly inside the gap: 0 of 32
```

All 32 eigenvalues lie on the branches, none falls in the gap, and the
optical top is `√(2s) = √3`. This is the mechanical analog of a band
insulator. With hopping amplitudes in place of springs, the same 2×2
calculation is the tight-binding model of electrons. The grid Hamiltonians
of [Chapter 11](11-quantum-stationary.md) and
[Chapter 12](12-quantum-dynamics.md) are its one-site-per-cell version.

#### The Band Gap as a Stop Band

Solving the determinant for `cos k` gives

    cos k = [ (2 − m₁ω²)(2 − m₂ω²) − 2 ] / 2,

which is below `−1` inside the gap. There `k = π + iκ` with
`cosh κ = −cos k`, and waves decay by `e^{−κ}` per cell. The gap is a
**stop band**, the principle of phononic crystals and optical Bragg
mirrors.

**Example 4.17** (a stop band: driving inside the gap). For `ω² = 1.5`,
`cos k = [(0.5)(−1) − 2]/2 = −5/4`, so `κ = arccosh(5/4) = ln 2`. Drive
site 1 of an 80-site fixed diatomic chain and solve `(K − ω²M)q = e₁`:

```text
--- Example 4.17: a stop band: driving inside the gap
omega^2 = 1.5 (omega = 1.224745, inside the gap (1, 1.414214))
cell-to-cell ratio q_{n+1}/q_n on the light sites: -0.500000 -0.500000 -0.500000 -0.500000 -0.500000
cos k = -1.2500, so k = pi + i kappa with cosh kappa = 1.2500, e^-kappa = 0.500000
```

The amplitude halves and flips sign in every cell, as predicted. The
diatomic chain passes two bands and blocks the frequencies between them,
which makes it a band-stop filter.

#### Exercises

**Exercise 4.15.** Take equal masses with alternating springs `κ₁` and
`κ₂`, the mechanical analog of the model of Su, Schrieffer and Heeger
(1979). Show that the gap closes iff `κ₁ = κ₂`, and find it for `κ₁ = 1`,
`κ₂ = 0.5`.

<details><summary>Answer</summary>

The 2×2 block has diagonal `κ₁ + κ₂` and off-diagonal
`−(κ₁ + κ₂e^{−ik})`, so `ω² = κ₁ + κ₂ ± |κ₁ + κ₂e^{−ik}|`. At `k = π` the
modulus is `|κ₁ − κ₂|`, which gives `ω² = 2 min κ` and `2 max κ`. For the
given springs the gap is `(1, √2) = (1, 1.414214)`. A Jacobi run on a
16-cell ring confirms it, and with equal springs the gap closes to
rounding.

</details>

**Exercise 4.16.** Expand the acoustic branch for small `k` to find the
sound speed per cell and per site.

<details><summary>Answer</summary>

`ω² ≈ k²/(2s m₁m₂) = k²/(2(m₁ + m₂))`, so the speed per cell is
`1/√(2(m₁ + m₂)) = 1/√6 = 0.408248`. A cell is two sites long, so per site
it is `√(2/(m₁ + m₂))`, the sound speed of a monatomic chain with the mean
mass.

</details>

### 4.4.2 Impurities and Localized Modes

A single defect breaks translation symmetry, so Fourier modes no longer
diagonalize the problem. Jacobi still does, and the answer has a closed
form.

#### A Light Impurity Binds a Mode above the Band

Replace the mass at site 0 by `m' = 1 − ε` and look for a mode with `ω > 2`.
Away from site 0 the chain is perfect, so the mode must be the evanescent
wave of Section 4.3.3, decaying on both sides:

    q_j = (−1)^j e^{−κ|j|},   ω² = 2 + 2cosh κ = e^{κ}(1 + e^{−κ})².

At site 0, `m'ω² = 2q₀ − q₁ − q₋₁ = 2(1 + e^{−κ})`. Dividing the two
expressions gives `m'(1 + e^{κ}) = 2`, so

    r = e^{−κ} = m'/(2 − m'),   ω² = 4/(1 − ε²).

A normalizable mode needs `κ > 0`, that is `m' < 1`. A *light* impurity
always binds one mode above the band. The light mass vibrates faster than
any extended wave can carry away. It is the analog of a bound state in a
well ([Chapter 11](11-quantum-stationary.md)), but above the continuum
instead of below. Maradudin, Montroll and Weiss (1963) develop the general
theory. Localization is measured by the **inverse participation ratio**
`IPR = Σ u_j⁴` of the normalized mass-weighted eigenvector. It is of order
1 for a localized mode and of order `1/N` for an extended one. If a mode
is spread evenly over `n` sites, each `u_j² = 1/n` and `IPR = 1/n`, so
`1/IPR` counts the sites that take part.

**Example 4.18** (a light impurity binds a mode above the band). In a
101-mass chain with `m' = 0.5` at the center, theory predicts `ω² = 16/3`
and `r = 1/3`. It also gives `Σ m_j q_j² = 0.5 + 2(1/9)/(8/9) = 0.75` and
`Σ m_j² q_j⁴ = 0.25 + 2(1/81)/(80/81) = 0.275`:

```text
--- Example 4.18: a light impurity binds a mode above the band
N = 101, center mass 0.5: omega_top^2 = 5.3333333333 (theory 16/3 = 5.3333333333)
  omega_top = 2.309401 > 2;  q_{c+1}/q_c = -0.3333333333 (theory -1/3)
  inverse participation ratio = 0.488889 (theory 0.275/0.75^2 = 0.488889)
```

All three predictions hold to ten digits. The walls 50 sites away enter
only as `r^{100}`. The mode lives on the impurity and its nearest
neighbors.

#### A Heavy Impurity Stays inside the Band

For `m' > 1` the formula gives `e^{κ} < 1`. The would-be mode grows away
from the defect, which is not allowed, so no mode is bound above the band.
A heavy mass lowers the nearby frequencies and produces at most a
resonance inside the band.

The Rayleigh quotient of
[§2.3.2](02-linear-algebra.md#232-power-and-inverse-iteration) gives a
second argument. In mass-weighted form the top eigenvalue is
`ω²_max = max qᵀKq / qᵀMq`.
Increasing one mass decreases no quotient, since it can only enlarge the
denominators, so the maximum cannot rise; decreasing a mass can only raise
it. A heavy impurity
therefore cannot push the top above the band edge, and a light one
pushes it up.

**Example 4.19** (a heavy impurity stays inside the band). Repeat with
`m' = 2` and compare with the pure chain, whose top mode is
`2 sin(101π/204)`:

```text
--- Example 4.19: a heavy impurity stays inside the band
N = 101, center mass 2: omega_top = 1.999070 < 2,  IPR = 0.014563
pure chain:             omega_top = 1.999763,      IPR = 0.014706 (sine mode: 3/(2(N+1)) = 0.014706)
```

The top frequency moves down, and the IPR stays at the extended value
`3/(2(N + 1))`. What binds a mode above the band is a locally *raised*
frequency: a lighter mass or a stiffer spring. With many random impurities,
almost all modes localize. This is Anderson localization.

#### Exercises

**Exercise 4.17.** Show that a light impurity produces a localized mode
above the band edge `ω = 2` while a heavy one does not. Evaluate the mode
for `m' = 0.25`.

<details><summary>Answer</summary>

Follow the derivation above. A light impurity's mode lies above the band
and is exponentially localized. A heavy impurity sits inside the band and
only resonates. For `m' = 0.25`, `ω² = 4/(1 − 0.5625) = 9.142857`, so
`ω = 3.023716`, and `r = 1/7`, so the neighbor ratio is `−0.142857`. Jacobi
with `N = 101` agrees to twelve digits.

</details>

**Exercise 4.18.** Show that the sine mode
`u_j = √(2/(N + 1)) sin(jkπ/(N + 1))` has `IPR = 3/(2(N + 1))` when
`2k ≠ N + 1`.

<details><summary>Answer</summary>

Use `sin⁴x = 3/8 − ½cos 2x + ⅛cos 4x`. By Exercise 4.7 each cosine sum is
`−1`, so `Σ sin⁴ = 3N/8 + ½ − ⅛ = 3(N + 1)/8`. Then
`IPR = (4/(N + 1)²) · 3(N + 1)/8 = 3/(2(N + 1))`, which is `0.014706` for
`N = 101`.

</details>

### 4.4.3 What It Costs: Jacobi versus Fourier

The course uses Jacobi for every eigenproblem. This section counts the cost
and what symmetry saves.

#### Counting Jacobi's Work

Each rotation in `jacobi_eigenvalues` updates two rows and two columns.
Each updated pair of elements, `(a_pj, a_qj) ↦ (c a_pj − s a_qj, s a_pj + c a_qj)`,
costs 4 multiplications and 2 additions, 3 flops per element, so a
rotation, which updates `4N` elements, costs `12N` flops. A sweep visits `N(N − 1)/2` pairs and costs
about `6N³`, twice the `3N³` of
[§2.4.1](02-linear-algebra.md#241-the-jacobi-method), which exploits
symmetry: the columns are the transposes of the rows, so only the rows
need updating. Convergence is quadratic
(Chapter 2), so the number of sweeps grows only slowly.

**Example 4.20** (counting Jacobi's work). Count the rotations actually
performed on fixed chains, stopping at `off(A) ≤ 10⁻¹⁵ max|Aᵢⱼ|`:

```text
--- Example 4.20: counting Jacobi's work
   N   sweeps   rotations    flops = 12 N x rotations   6 N^3 x sweeps
  10   6           270       3.240e+04                  3.600e+04
  20   7          1330       3.192e+05                  3.360e+05
  40   9          7020       3.370e+06                  3.456e+06
  80   10         31600       3.034e+07                  3.072e+07
N = 1000, 10 sweeps: 6e+10 flops;  N log2 N = 9966
```

The number of sweeps grows from 6 to 10 while `N` grows eightfold. The flop
count falls short of `6N³` per sweep only by the factor `(N − 1)/N`,
since a sweep visits `N(N − 1)/2` pairs, not `N²/2`. For `N = 1000` the estimate is
`6×10¹⁰` flops. Production solvers first reduce the matrix to tridiagonal
form and then apply QR or divide and conquer (Golub and Van Loan, 2013).
This is still `O(N³)`, with a smaller constant.

#### Block Diagonalization by Symmetry

With `c` sites per cell, Bloch's theorem splits an `N × N` problem into `N/c`
independent `c × c` blocks, one per `k`. Forming them takes an FFT,
`O(N log N)` (Cooley and Tukey, 1965). Solving them is linear in `N`.
Phonon and band-structure codes work this way, one small matrix per `k`
point.

**Example 4.21** (block-diagonalizing the diatomic ring by symmetry). Solve
the 16 Hermitian blocks
`D(k) = [[2/m₁, −(1 + e^{−ik})/√(m₁m₂)], [c.c., 2/m₂]]` with the 2×2 formula
`(α + δ)/2 ± √((α − δ)²/4 + |β|²)`, and compare with the full 32×32
Jacobi result:

```text
--- Example 4.21: block-diagonalizing the diatomic ring by symmetry
32x32 Jacobi: 4960 rotations;  16 blocks of 2x2: 16 closed-form solves
max |omega^2(Jacobi) - omega^2(blocks)| = 3.1e-14
```

The two methods agree to rounding. With `|β|² = 4cos²(k/2)/(m₁m₂)`, the
square root becomes the `√(s² − 4 sin²(k/2)/(m₁m₂))` of Section 4.4.1.
Jacobi still earns its place: it needs no symmetry, so it handles the
impurity, where no blocks exist.

#### Exercises

**Exercise 4.19.** What does `jacobi_eigenvalues` cost for `N = 1000`, and
what would the FFT approach cost for a monatomic ring?

<details><summary>Answer</summary>

About 10 sweeps × `6N³` ≈ `6×10¹⁰` flops. Counting only the
multiplications, `8N` per rotation, gives `4N³` per sweep, or `4×10¹⁰`,
the same order as the `12N` flops per rotation (`6N³` per sweep) counted
with the additions. The FFT
needs about `N log₂ N ≈ 10⁴` operations, `6×10⁶` times fewer. The
closed-form `ω(k)` needs only `N` sines.

</details>

**Exercise 4.20.** Jacobi reports the ring's zero mode as `2.6×10⁻¹⁷`. How
large can it be expected to be, and why might it be negative?

<details><summary>Answer</summary>

A backward-stable solver returns the exact eigenvalues of `K + E` with
`‖E‖ ≈ ε‖K‖ ≈ 2.2×10⁻¹⁶ · 4 ≈ 9×10⁻¹⁶`. A zero mode of either sign within
that size is correct to the available precision. Guard it before taking
`sqrt`, because the square root of a tiny negative number is NaN.

</details>

## Further reading

- H. Goldstein, C. P. Poole and J. L. Safko, *Classical Mechanics*, 3rd ed.,
  Addison-Wesley, 2002.
- N. W. Ashcroft and N. D. Mermin, *Solid State Physics*, Holt, Rinehart and
  Winston, 1976.
- C. Kittel, *Introduction to Solid State Physics*, 8th ed., Wiley, 2005.
- L. Brillouin, *Wave Propagation in Periodic Structures*, McGraw-Hill, 1946.
- A. A. Maradudin, E. W. Montroll and G. H. Weiss, *Theory of Lattice
  Dynamics in the Harmonic Approximation*, Academic Press, 1963.
- L. Van Hove, *The occurrence of singularities in the elastic frequency
  distribution of a crystal*, Physical Review, 1953.
- W. P. Su, J. R. Schrieffer and A. J. Heeger, *Solitons in polyacetylene*,
  Physical Review Letters, 1979.
- E. Fermi, J. Pasta and S. Ulam, *Studies of Nonlinear Problems*, Los
  Alamos report LA-1940, 1955.
- J. W. Cooley and J. W. Tukey, *An algorithm for the machine calculation of
  complex Fourier series*, Mathematics of Computation, 1965.
- G. Strang, *The discrete cosine transform*, SIAM Review, 1999.
- G. H. Golub and C. F. Van Loan, *Matrix Computations*, 4th ed., Johns
  Hopkins University Press, 2013.
- J. Demmel and K. Veselić, *Jacobi's method is more accurate than QR*,
  SIAM Journal on Matrix Analysis and Applications, 1992.
