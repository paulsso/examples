## 2.4 Noether on the Computer, and the Maxwell Field

Noether's theorem is a statement about exact symmetries. A computer
replaces continuous time by steps, and a step can respect some symmetries
and break others. This sub chapter runs the complex φ⁴ field with the
leapfrog integrator and watches the two charges of §2.3 behave
differently. It then turns to the place where the theorem's output, rather
than the computer, is at fault: the energy–momentum tensor of the Maxwell
field.

### 2.4.1 Exact Charge, Shadowed Energy

The lattice field of §2.2, made complex and given a quartic
self-interaction, is a large Hamiltonian system. Its energy and its U(1)
charge are both conserved by the exact equations. The integrator conserves
one of them exactly and the other only approximately, and the reason is a
discrete Noether theorem.

#### The Lattice φ⁴ Field and Its Energy

On the ring, the complex field `φ_j` with velocity `v_j = φ̇_j` has the
energy `T^{00}` summed over sites,

    H = a Σ_j [ |φ̇_j|² + |φ_{j+1} − φ_j|²/a² + m²|φ_j|² + (λ/4)|φ_j|⁴ ],

which `qft.lattice_field_energy` evaluates. (There is no ½ because a
complex field is two real fields, each with its own ½, and
`|φ|² = ½(φ₁² + φ₂²)`.) The equation of motion is
`φ̈_j = −(1/a)∂H/∂φ_j*`, which `qft.lattice_field_force` computes:

```python
def lattice_field_force(phi, a, m, lam):
    force = lattice_laplacian(phi, a) - m**2 * phi
    return force - 0.5 * lam * np.abs(phi) ** 2 * phi if lam else force
```

The factor `λ/2` comes from `∂(|φ|⁴)/∂φ* = 2|φ|²φ`. With `λ > 0`, regions of
large amplitude feel an extra restoring force: the field stiffens where it
is strong, and different parts of a packet oscillate at different rates.
The equation is now nonlinear, and no closed form exists for its
evolution, which is what makes conservation laws valuable as checks.

**Example 2.16** (The energy of the lattice packet). For the packet of
Example 2.14 with `λ = 1`, each term of `H` can be computed in closed form.
The kinetic term is `ω₀²√π`, the mass term `m²√π`, and the quartic term
`(λ/4)∫e^{−2x²}dx = (λ/4)√(π/2)`. The gradient term is the interesting one.
In the continuum, `|∂_xφ|² = (x² + k₀²)e^{−x²}` integrates to
`√π(k₀² + ½)`. On the lattice, the forward difference replaces `k²` by
`(2/a)² sin²(ka/2)`, averaged over the packet's spectrum, a Gaussian about
`k₀` with variance ½, and that average is
`(2/a²)(1 − cos(k₀a) e^{−a²/4})`:

```text
--- Example 2.16: The energy of the lattice packet
H = a sum [ |phi'|^2 + |phi_{j+1} - phi_j|^2/a^2 + m^2|phi|^2 + (lambda/4)|phi|^4 ], lambda = 1
  lattice_field_energy                     = 18.881742
  closed form with lattice gradient term   = 18.881742
  continuum: gradient term sqrt(pi)(k0^2 + 1/2) = 7.976042, H = 18.924094
  lattice gradient term sqrt(pi)(2/a^2)(1 - cos(k0 a) e^(-a^2/4)) = 7.933691
```

The lattice energy is `0.2%` below the continuum value, all of it in the
gradient term. It is the same softening of short waves as in Example 2.6,
now averaged over a packet. As `a → 0` the lattice expression tends to
`k₀² + ½`. The number `E(0) = 18.881742` is the one the integrator must
preserve.

#### Why the Charge Is Exact

`qft.leapfrog_field` advances the field by kick–drift–kick (velocity
Verlet): a half kick `v ← v + (dt/2)F(φ)`, a drift `φ ← φ + dt v`, and a
second half kick. Check each substep against the charge
`Q = −2aΣ Im(φ*v)`.

- **Drift.** `Im((φ + dt v)* v) = Im(φ*v) + dt Im(|v|²) = Im(φ*v)`, since
  `|v|²` is real.
- **Kick.** `Im(φ*(v + dt F)) = Im(φ*v) + dt Im(φ*F)`, and summed over
  sites `Σφ*F` is real: `Σφ_j*(∇²φ)_j = −Σ|φ_{j+1} − φ_j|²/a²` after summing
  by parts on the ring, and `φ*m²φ` and `|φ|²|φ|²` are real.

So each substep conserves `Q` exactly, up to rounding. Behind the algebra
is the symmetry: a phase rotation `φ → e^{−iα}φ`, `v → e^{−iα}v` commutes with
the drift (it is linear) and with the kick (because `F(e^{−iα}φ) = e^{−iα}F(φ)`).
The discrete map has the U(1) symmetry exactly. Better still, each substep
is the exact flow of one part of `H` (the kick of the potential part, the
drift of the kinetic part), and each part is invariant under the rotation,
so Noether's theorem applies to each substep on its own: a discrete Noether
theorem.
The computational-physics book, §3.4.2, makes the same argument for the
angular momentum of an orbit under Verlet.

Time translation is different. The map advances time by `dt` and by no
smaller amount; translation by a fraction of a step is not a symmetry of
the map. The energy is therefore not exactly conserved.

**Example 2.17** (Kick and drift each conserve the charge). One substep of
each kind, at a large step `dt = 0.05`, from a random complex state of 32
sites (seed 17):

```text
--- Example 2.17: Kick and drift each conserve the charge
random complex state, 32 sites, dt = 0.05: Q = +0.822889, E = 1609.980563
  kick  v -> v + dt F(phi):  |dQ|/Q < 1e-13
  drift phi -> phi + dt v:   |dQ|/Q < 1e-13
  one full leapfrog step:    |dQ|/Q < 1e-13,  dE/E = -1.22e-01
```

A random state is as rough as a lattice field can be, with most of its
energy near the zone edge, and `dt = 0.05` is half the stability limit
found below. The step changes the energy by 12%, yet the charge does not
move.

**Example 2.18** (Exact charge, wobbling energy). The packet of Example 2.14
with `λ = 1` runs to `t = 20` at two step sizes, recording `E` and `Q` at
every step:

```text
--- Example 2.18: Exact charge, wobbling energy
complex phi^4: N = 256, a = 0.1, m = 1, lambda = 1.0, packet k0 = 2, t = 0..20
  dt = 0.02: max |Q(t) - Q(0)|/Q(0) < 1e-13,  max |E(t) - E(0)|/E(0) = 1.5303e-04
  dt = 0.01: max |Q(t) - Q(0)|/Q(0) < 1e-13,  max |E(t) - E(0)|/E(0) = 3.8338e-05
  energy-error ratio dt = 0.02 vs 0.01: 3.992
```

The charge stays at `7.926655` to thirteen digits at every one of the 3000
steps. The energy wobbles by `1.5 × 10⁻⁴`, a quarter of that at half the
step: a second-order error. The program also checks that the wobble in the
second half of the run is no larger than in the first. The energy
oscillates about its initial value; it does not drift. The notebook plots
both histories, and the contrast is stark: a flat line for `Q`, a bounded
band for `E`.

#### The Shadow Energy and the Modified Dispersion

For `λ = 0` the field is a set of independent modes, and the leapfrog map
can be solved exactly, mode by mode. For one mode, `ẍ = −ω²x`, one
kick–drift–kick step is a 2 × 2 matrix with determinant 1 and trace
`2 − dt²ω²`. Its eigenvalues are `e^{±iθ}` with

    cos θ = 1 − dt²ω²/2,

so each step rotates the mode by `θ` instead of `ω dt`. Expanding,
`θ/dt = ω(1 + dt²ω²/24 + …)`: time discretization *raises* the frequency,
while space discretization (§2.2.2) *lowers* it. The map also conserves a
quantity exactly, not the energy but the *shadow energy*

    H̃ = Σ_k [ |v_k|² + ω_k² (1 − ω_k²dt²/4) |φ_k|² ]

(with the normalization of `H`), which differs from `H` by a term of
order `dt²` (the computational-physics book, §3.4.1, constructs such shadow
Hamiltonians in general). As the field moves, energy passes between
`|v_k|²` and `|φ_k|²`, which `H̃` weights slightly differently from `H`.
That is the wobble: `H` oscillates because `H̃` is constant.

**Example 2.19** (Leapfrog solves a modified dispersion relation). The
program runs the packet with `λ = 0` and compares the result with two
closed forms built by FFT: every mode rotated by `θ` per step (the leapfrog
prediction), and every mode rotated by the exact lattice `ω t` (the exact
solution of the lattice equation). It also tracks `H̃`:

```text
--- Example 2.19: Leapfrog solves a modified dispersion relation
lambda = 0, dt = 0.02, t = 20; the packet's central mode k0 = 2:
  continuum   omega = sqrt(k0^2 + m^2)                 = 2.236068
  lattice     omega = sqrt(m^2 + (2/a)^2 sin^2(k0 a/2)) = 2.233089
  leapfrog    theta/dt, cos theta = 1 - dt^2 omega^2/2  = 2.233274
  max |phi - leapfrog closed form| < 1e-10
  max |phi - exact lattice solution| = 4.62e-03 (phase error)
  energy        E: max |E(t) - E(0)|/E(0)      = 1.15e-04
  shadow energy  : max |H~(t) - H~(0)|/H~(0)   < 1e-13
```

The leapfrog field is the leapfrog closed form to rounding: the integrator
makes no error *within its own dispersion relation*. Relative to the exact
lattice solution, the error is a phase error of `4.6 × 10⁻³` after 1000
steps, and it grows linearly in time, like a clock that runs slightly fast
but never loses its swing. The three frequencies show the two
discretizations pulling in opposite directions. The lattice lowers `ω`
from `2.236068` to `2.233089`; the time step raises it back to `2.233274`.
The shadow energy is constant to rounding, while `E` wobbles by
`1.15 × 10⁻⁴`.

#### The CFL Bound

`cos θ = 1 − dt²ω²/2` defines a real angle only if `dt ω ≤ 2`. For a larger
step, the eigenvalues of the step matrix are real, with product 1, and one
of them has magnitude `|c| + √(c² − 1) > 1`, where `c = 1 − dt²ω²/2 < −1`: the
mode grows exponentially, flipping sign every step. The fastest mode
decides. On the lattice it is the zone-edge mode with
`ω_max = √(m² + 4/a²)`, so leapfrog is stable only for

    dt < 2/ω_max ≈ a.

This is the Courant–Friedrichs–Lewy (CFL) condition: in one step, a signal
may not travel further than one lattice spacing. The cutoff of §2.2.2
returns as a constraint on the time step. Refine the lattice and the time
step must shrink with it.

**Example 2.20** (The CFL bound). For `a = 0.1`, `m = 1`, the program kicks
a single site of a 64-site ring (which excites every mode, the zone edge
included) and runs 400 steps just below and just above the bound:

```text
--- Example 2.20: The CFL bound
a = 0.1, m = 1: omega_max = sqrt(m^2 + 4/a^2) = 20.0250, stable for dt < 2/omega_max = 0.09988
  single-site kick, 400 steps: dt = 0.0995 -> max|phi| = 0.2448;  dt = 0.1005 -> 5.421e+36
  growth per step at dt = 0.1005: measured 1.25055, predicted |c| + sqrt(c^2 - 1) = 1.25056 (c = -1.025100)
```

A step 0.4% below the bound gives bounded motion; a step 0.6% above it
gives an amplitude of `10³⁶` after 400 steps. The measured growth per step
matches the eigenvalue of the step matrix to five digits. Nothing in the
physics is unstable. The instability belongs to the integrator, and to the
zone-edge mode, the one least like the continuum.

#### Exercises

**Exercise 2.18.** Find the highest frequency of the lattice field with
`a = 0.1` and `m = 1`. Use the leapfrog map's eigenvalues to show that the
integrator is stable only for `dt < 2/ω_max`, and give that bound. What is
the bound for `a = 0.05`?

<details><summary>Answer</summary>

`ω_max = √(m² + 4/a²) = √401 = 20.025` at the zone edge `k = π/a`. A mode
rotates by `θ` per step with `cos θ = 1 − dt²ω²/2`, which is real only if
`dt ω ≤ 2`. So `dt < 0.09988`. The program finds bounded motion at
`dt = 0.0995` and exponential growth at `dt = 0.1005`. For `a = 0.05`,
`ω_max = √1601` and `dt < 0.049984`: halving `a` halves the allowed step.

</details>

**Exercise 2.19.** Predict the energy wobble of Example 2.18 at
`dt = 0.005`, then run it.

<details><summary>Answer</summary>

Second order: a quarter of the `dt = 0.01` value,
`3.8338 × 10⁻⁵/4 = 9.584 × 10⁻⁶`. The run gives `9.587 × 10⁻⁶`.

</details>

**Exercise 2.20.** The phase error of Example 2.19 comes from
`θ/dt − ω ≈ ω³dt²/24`. Estimate the phase drift of the central mode at
`t = 20`, and predict the error at `dt = 0.01`.

<details><summary>Answer</summary>

`ω³dt² t/24 = 2.233³ × 4 × 10⁻⁴ × 20/24 = 3.7 × 10⁻³` radians, the same order
as the measured `4.6 × 10⁻³` on a packet whose peak height is of order 1
(the small change of group velocity, which shifts the envelope, adds to
it). Every part of the error scales as `dt²`, so halving `dt` quarters
it: the program finds `1.156 × 10⁻³` at `dt = 0.01`, a ratio of 4.001.

</details>

### 2.4.2 The Maxwell Field and the Belinfante Tensor

For scalars, Noether's recipe gave a symmetric `T^{μν}` whose `T^{00}` is
the energy density. For the electromagnetic field it does neither, and the
reason teaches what the theorem does and does not determine.

#### The Canonical Tensor of the Maxwell Field

The Maxwell field is the four-potential `A_μ = (A⁰, −A)`, with field
strength `F_{μν} = ∂_μA_ν − ∂_νA_μ` and Lagrangian `ℒ = −¼F_{μν}F^{μν}`
(Heaviside–Lorentz units). With `F^{i0} = E^i` and `F^{ij} = −ε^{ijk}B^k`,
`ℒ = ½(E² − B²)`. The field equation `∂_μF^{μν} = 0` contains Gauss's and
Ampère's laws in vacuum. Each component `A_λ` is a field, and
`∂ℒ/∂(∂_μA_λ) = −F^{μλ}`, so the recipe of §2.3.2, summed over `λ`, gives

    T_c^{μν} = −F^{μλ} ∂^νA_λ + ¼ g^{μν} F_{αβ}F^{αβ}.

`qft.em_canonical_stress_tensor(dA)` evaluates it from the gradient matrix
`dA[μ, ν] = ∂_μA_ν`. Three things are wrong with it. It contains `∂A`, not
only `F`, so it changes under a gauge transformation `A → A + ∂Λ`, which
leaves `E` and `B` and all physics unchanged. It is not symmetric. And its
energy density is not `½(E² + B²)`: working it out gives
`T_c^{00} = ½(E² + B²) + E·∇A⁰`.

**Example 2.21** (The canonical Maxwell tensor). Uniform crossed fields
`E = x̂`, `B = ŷ` come from the potential `A⁰ = −E·x`, `A = ½B × x`, which
`qft.em_gradient_for_fields` turns into `dA`. The program evaluates `T_c`,
then repeats with the gauge function `Λ = 0.7tx`:

```text
--- Example 2.21: The canonical Maxwell tensor
uniform E = x^, B = y^; gauge A0 = -E.x, A = B x x/2
  canonical: T00 = +0.000, T03 = +0.500, T30 = +0.000, max|T - T^T| = 0.500
  after A -> A + d(0.7 t x): T00 = +0.700, T03 = +0.500, T30 = +0.700
  fields from F: E = (1, 0, 0), B = (0, 1, 0);  (E^2 + B^2)/2 = 1.000
```

A field with energy density 1 is assigned zero energy density, because
`E·∇A⁰ = −1` here. The momentum density `T_c^{03} = 0.5` differs from the
energy flux `T_c^{30} = 0`, though with `c = 1` they must be equal. The gauge
change moves `A⁰` to `−0.3x` and the energy density to `0.7`, with no change
in any field. The totals `∫T_c^{0ν}d³x` are still right for fields that
fall off at infinity, since the extra pieces are total divergences, but the
local densities are meaningless.

#### Belinfante's Improvement

Exercise 2.13 showed that a current can be changed by a term that is
conserved identically. For a tensor, add `∂_λK^{λμν}` with `K`
antisymmetric in `λμ`: then `∂_μ∂_λK^{λμν} = 0` and the charges
`∫d³x ∂_λK^{λ0ν} = ∫d³x ∂_iK^{i0ν}` are surface terms. Noether's theorem fixes
`T^{μν}` only up to such terms. Belinfante (1940) chose `K^{λμν} = F^{μλ}A^ν`.
Then, using `∂_λF^{μλ} = 0` on shell,

    ∂_λ(F^{μλ}A^ν) = F^{μλ}∂_λA^ν,
    T^{μν} = T_c^{μν} + F^{μλ}∂_λA^ν = F^{μλ}(∂_λA^ν − ∂^νA_λ) + ¼g^{μν}F² = F^{μλ}F_λ^{ ν} + ¼g^{μν}F_{αβ}F^{αβ}.

The potential has disappeared: only `F` is left, so the tensor is gauge
invariant. It is symmetric, and its trace is
`F^{μλ}F_{λμ} + F² = −F² + F² = 0`. Its components are the familiar ones,

    T^{00} = ½(E² + B²),     T^{0i} = (E × B)^i,

the energy density and the Poynting vector. `qft.em_belinfante_stress_tensor`
evaluates it. Think of the canonical tensor as a correct bank total with
the money assigned to the wrong branches; the improvement moves the money
between branches without changing the total.

**Example 2.22** (The Belinfante tensor). The same fields, both gauges,
and a check that the improvement accounts for the difference,
`T^{00} − T_c^{00} = −∇·(A⁰E)`. Finally a random gradient `dA` (seed 2) tests
all four properties at once:

```text
--- Example 2.22: The Belinfante tensor
  Belinfante: T00 = +1.000, T03 = +1.000, T30 = +1.000, max|T - T^T| = 0.000, trace = +0.000
  after the gauge change: max |T_B change| < 1e-14
  T00(Belinfante) - T00(canonical) = 1.000;  -div(A0 E) = 1.000
  random gradient (seed 2): T00 = (E^2 + B^2)/2, T0i = (E x B)_i, traceless, symmetric: True
```

The energy density is 1, the momentum density and energy flux are both
`(E × B)_z = 1`, and the gauge change does nothing. The difference from
the canonical value is exactly the divergence term.

#### Why Symmetry Matters: Angular Momentum and Gravity

Is the improvement just cosmetics, since the total energy and momentum
were right anyway? No. Lorentz invariance supplies six more conserved
currents, those of rotations and boosts,

    M^{μνρ} = x^ν T^{μρ} − x^ρ T^{μν},

whose charges are the angular momentum (`ν, ρ` spatial) and the boost
charge, which says that the centre of energy moves at constant velocity
(`ν = 0`). Differentiating, with `∂_μx^ν = δ^ν_μ` and `∂_μT^{μν} = 0`,

    ∂_μ M^{μνρ} = T^{νρ} − T^{ρν}.

Angular momentum is conserved with this `M` only if `T` is symmetric.
Gravity gives a second reason: in general relativity the source of the
gravitational field is a symmetric tensor, and the energy density it sees
must be local and gauge invariant. For fields with spin, such as the Dirac
field of Chapter 7, the canonical tensor is again not symmetric, and the
Belinfante construction is what combines orbital and spin angular momentum
into one conserved total.

**Example 2.23** (Angular momentum needs a symmetric tensor). For the
uniform crossed fields `T` is constant, and the program computes
`∂_μM^{μνρ}` by differences:

```text
--- Example 2.23: Angular momentum needs a symmetric tensor
d_mu M^{mu nu rho} for the uniform crossed fields (nonzero entries):
  canonical : (nu,rho) = (0,3): +0.500; (nu,rho) = (3,0): -0.500
  Belinfante: all zero
```

With the canonical tensor, the boost current `M^{μ03}` has a source of
strength 0.5 everywhere: the centre of energy would not move uniformly.
With the Belinfante tensor every component of `M` is conserved.

#### Exercises

**Exercise 2.21.** Show that the Belinfante term changes the energy density
by `T^{00} − T_c^{00} = −∇·(A⁰E)` on shell, and check this against
Example 2.22.

<details><summary>Answer</summary>

For `μ = ν = 0`, `∂_λ(F^{0λ}A⁰) = ∂_i(F^{0i}A⁰) = −∇·(A⁰E)`. In the example,
`A⁰E = −x x̂` and `−∇·(A⁰E) = 1`, which is `1 − 0`, the Belinfante minus the
canonical `T^{00}`.

</details>

**Exercise 2.22.** Derive `T_c^{00} = ½(E² + B²) + E·∇A⁰`, and use it to
explain the value `0.7` after the gauge change of Example 2.21.

<details><summary>Answer</summary>

`T_c^{00} = −F^{0i}∂^0A_i + ½(B² − E²)`, since `¼F_{αβ}F^{αβ} = ½(B² − E²)`.
With `F^{0i} = −E^i` and `A_i = −A^i`, the first term is `−E·∂_tA`, and
`∂_tA = −E − ∇A⁰` gives `E² + E·∇A⁰`. Adding, `½(E² + B²) + E·∇A⁰`. After the
gauge change, `A⁰ → A⁰ + ∂_tΛ = −0.3x`, so `E·∇A⁰ = −0.3` and
`T_c^{00} = 1 − 0.3 = 0.7`.

</details>

**Exercise 2.23.** Show that a traceless `T^{μν}` gives `T^{00} = Σ_i T^{ii}`,
and interpret this for radiation: what is the pressure of an isotropic gas
of photons with energy density `u`?

<details><summary>Answer</summary>

`g_{μν}T^{μν} = T^{00} − Σ_iT^{ii} = 0`. For an isotropic gas `T^{ii} = p`
for each `i`, so `u = 3p` and `p = u/3`, the pressure of black-body radiation. A
traceless tensor is the mark of a theory without a mass scale.

</details>

## Further reading

- E. Noether, *Invariante Variationsprobleme*, Nachrichten von der
  Gesellschaft der Wissenschaften zu Göttingen, 1918.
- F. J. Belinfante, *On the current and the density of the electric
  charge, the energy, the linear momentum and the angular momentum of
  arbitrary fields*, Physica, 1940.
- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field
  Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge
  University Press, 2014.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University
  Press, 1995.
- H. Goldstein, C. Poole and J. Safko, *Classical Mechanics*, 3rd ed.,
  Addison-Wesley, 2002.
- E. Hairer, C. Lubich and G. Wanner, *Geometric Numerical Integration*,
  2nd ed., Springer, 2006.
