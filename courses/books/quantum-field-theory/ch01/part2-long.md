## 1.2 The Lorentz Group

A Lorentz transformation relates the coordinates two inertial observers assign to the same event. This sub chapter sets up the notation, defines the group by one matrix equation, and works through its two kinds of members, boosts and rotations. The last section shows that two boosts along different axes do not combine into a boost: a rotation is left over.

### 1.2.1 Four-Vectors and the Metric

Relativity is easiest in a notation where the invariant quantities are visible. Four-vectors and the metric provide it.

#### Upper and Lower Indices

An event has coordinates `x^μ = (x⁰, x¹, x², x³) = (t, x)`, with the index `μ` running over 0, 1, 2, 3. The *metric* is the matrix

    g_{μν} = diag(+1, −1, −1, −1),

and the *Minkowski product* of two four-vectors is

    x·y = g_{μν} x^μ y^ν = x⁰y⁰ − x·y.

Here and throughout, an index that appears once up and once down is summed over (Einstein's convention). The product `x·x = t² − |x|²` is the squared *interval* between the event and the origin. Unlike the squared Euclidean length, it can be positive, negative or zero. Sub chapter 1.3 is about what its sign means.

Lowering an index means multiplying by the metric: `x_μ = g_{μν}x^ν = (t, −x)`. Then `x·y = x_μ y^μ`. The inverse metric `g^{μν}` raises indices. With the sign convention `(+, −, −, −)` it is the same matrix, `diag(1, −1, −1, −1)`. The derivative `∂_μ = ∂/∂x^μ = (∂_t, ∇)` carries a lower index, because it transforms the opposite way to `x^μ`.

The energy and momentum of a particle form the four-momentum `p^μ = (E, p)`. Its square is fixed by the mass:

    p·p = E² − |p|² = m².

A particle that obeys this is *on shell*: its four-momentum lies on the hyperboloid `p² = m²`, the "mass shell". Chapter 5 meets particles that are off shell, the internal lines of Feynman diagrams.

The minus signs make Minkowski geometry look strange to Euclidean eyes. A good way to think of the metric is as a bookkeeping device that records a physical fact: light travels one unit of space per unit of time. The light ray `(1, 1, 0, 0)` has zero "length" because time and space have cancelled exactly. The module stores four-vectors as NumPy arrays whose last axis is `(x⁰, x¹, x², x³)`, and computes the product with `qft.minkowski_dot(a, b)`:

```python
def minkowski_dot(a, b):
    """a·b = a⁰b⁰ − a·b for four-vectors stored along the last axis (any units)."""
    a, b = np.asarray(a), np.asarray(b)
    return a[..., 0] * b[..., 0] - np.sum(a[..., 1:] * b[..., 1:], axis=-1)
```

**Example 1.7** (Minkowski products and the mass shell). The program takes two lightlike vectors, `x = (3, 1, 2, 2)` and `y = (1, 0, 0, 1)`, and a proton with momentum `p = (0.3, −0.4, 1.2) GeV` and mass `0.938272 GeV`. It puts the proton on shell, boosts it, and checks that `p·p = m²` in both frames:

@@EX 1.7@@

Both `x` and `y` have zero square (`9 − 1 − 4 − 4 = 0`), yet their product is 1, not 0. Two different light rays are not "orthogonal" to each other. The proton's energy changes under the boost from 1.60 to 2.70 GeV, but `p·p` stays `m² = 0.880354 GeV²`. That is what the mass shell means: every observer agrees on the mass, even though they disagree about the energy.

#### The Defining Condition

A *Lorentz transformation* is a linear map `x^μ → Λ^μ_ν x^ν` that preserves every interval. As a matrix equation, `x′·x′ = x′ᵀgx′ = xᵀ(ΛᵀgΛ)x`, and this equals `xᵀgx` for every `x` if and only if

    Λᵀ g Λ = g.

That one condition defines the group. It implies that every Minkowski product is preserved, not just squares, because `x·y = ¼[(x + y)² − (x − y)²]`. It also gives the inverse for free: `Λ⁻¹ = g Λᵀ g`. Compare an ordinary rotation, defined by `RᵀR = 𝟙`, which preserves Euclidean lengths and has `R⁻¹ = Rᵀ`. The Lorentz condition is the same idea with the metric inserted. A Lorentz transformation is a "rotation" of spacetime that respects the minus signs.

How many independent Lorentz transformations are there? A real 4 × 4 matrix has 16 entries. The matrix `ΛᵀgΛ` is symmetric, so `ΛᵀgΛ = g` is 10 conditions, and 6 parameters remain: three rotation angles and three boost rapidities. `qft.is_lorentz(lam, tol)` tests the condition directly:

```python
def is_lorentz(lam, tol=1e-12):
    """True if Λᵀ g Λ = g to within tol (the defining property of the Lorentz group)."""
    return bool(np.max(np.abs(lam.T @ METRIC @ lam - METRIC)) <= tol)
```

**Example 1.8** (Testing Λᵀ g Λ = g). The program applies the test to a boost, a rotation, and the Galilean boost `t′ = t`, `x′ = x − vt` of Newtonian mechanics:

@@EX 1.8@@

The boost and the rotation pass to rounding. The Galilean boost fails, and the defect matrix shows how. Its 00 entry is `−v²`, which says that the Galilean boost changes the interval `t²` of an event at rest, `(t, 0)`, to `t² − v²t²`. Its 01 entry is `+v`. For `v = 0.06` instead of 0.6 the 00 defect would be a hundred times smaller and the 01 defect ten times smaller. Galilean mechanics is what Lorentz invariance looks like when `v ≪ 1`, with the error starting at first order in `v` for mixed space–time terms.

#### The Four Pieces of the Group

Taking the determinant of `ΛᵀgΛ = g` gives `(det Λ)² = 1`, so `det Λ = ±1`. The 00 component of the same equation reads

    (Λ⁰₀)² − Σᵢ (Λⁱ₀)² = 1,

so `(Λ⁰₀)² ≥ 1`, and either `Λ⁰₀ ≥ 1` or `Λ⁰₀ ≤ −1`. These two signs split the group into four pieces that no continuous path can connect. The piece that contains the identity has `det Λ = +1` and `Λ⁰₀ ≥ 1`. It is called *proper* (determinant +1) and *orthochronous* (it preserves the direction of time). Rotations and boosts generate it, and it is the part that the principle of relativity requires. The other three pieces are obtained from it by multiplying by parity `P = diag(1, −1, −1, −1)`, time reversal `T = diag(−1, 1, 1, 1)`, or both.

Nature respects the proper orthochronous group exactly, as far as anyone knows. It does not respect `P` or `T` separately: the weak interaction violates both. A field theory is therefore built to be invariant under the proper orthochronous group, and `P` and `T` are checked separately for each interaction.

**Example 1.9** (The four pieces of the Lorentz group). The program computes `det Λ` and `Λ⁰₀` for a boost combined with a rotation, and for `P`, `T` and `PT`:

@@EX 1.9@@

All four are Lorentz transformations. The boost–rotation product has `Λ⁰₀ = cosh 0.9 = 1.43309`, inside the identity's piece. `P` reverses space and keeps time, `T` reverses time and keeps space, and `PT = −𝟙` reverses everything. `PT` has determinant +1, but it still cannot be reached continuously from the identity, because its `Λ⁰₀` is −1.

#### Exercises

**Exercise 1.7.** Show from `ΛᵀgΛ = g` that `Λ⁻¹ = gΛᵀg`, and that the inverse of a Lorentz transformation and the product of two Lorentz transformations are again Lorentz transformations.

<details><summary>Answer</summary>

Multiply `ΛᵀgΛ = g` on the left by `g` and use `g² = 𝟙`: `(gΛᵀg)Λ = 𝟙`. For a product, `(Λ₁Λ₂)ᵀg(Λ₁Λ₂) = Λ₂ᵀ(Λ₁ᵀgΛ₁)Λ₂ = Λ₂ᵀgΛ₂ = g`. For the inverse, a left inverse of a square matrix is also a right inverse, so `Λ(gΛᵀg) = 𝟙`; multiplying on the right by `g` gives `ΛgΛᵀ = g`. Then `(Λ⁻¹)ᵀgΛ⁻¹ = (gΛg)g(gΛᵀg) = g(ΛgΛᵀ)g = g`. Example 1.13 checks `Λ⁻¹ = gΛᵀg` numerically for a random `Λ`.

</details>

**Exercise 1.8.** Show that a proper orthochronous Lorentz transformation maps the forward light cone, the set of `x` with `x·x ≥ 0` and `x⁰ > 0`, onto itself.

<details><summary>Answer</summary>

The interval is preserved, so `x′·x′ ≥ 0`. For the sign of `x′⁰ = Λ⁰₀x⁰ + Σᵢ Λ⁰ᵢxⁱ`, use Cauchy–Schwarz: `|Σᵢ Λ⁰ᵢxⁱ| ≤ √(Σᵢ(Λ⁰ᵢ)²) |x| = √((Λ⁰₀)² − 1) |x| < Λ⁰₀ x⁰`, since `|x| ≤ x⁰`. Here `Σᵢ(Λ⁰ᵢ)² = (Λ⁰₀)² − 1` comes from `ΛgΛᵀ = g`. So `x′⁰ > 0`. This is why "the future" is a Lorentz-invariant notion for timelike and lightlike separations.

</details>

### 1.2.2 Boosts and Rapidity

A boost changes the velocity of the frame without rotating it. Its natural parameter is not the velocity but the rapidity, which adds under composition.

#### The Boost Matrix

A boost along `x` with rapidity `η` is

    B(η) = [[cosh η, sinh η, 0, 0], [sinh η, cosh η, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],

with velocity `v = tanh η` and Lorentz factor `γ = cosh η = 1/√(1 − v²)`, so that `sinh η = γv`. The identity `cosh² η − sinh² η = 1` is exactly the condition `BᵀgB = g`. A boost is a *hyperbolic* rotation: a rotation turns `(x, y)` along a circle `x² + y² = const` by an angle, and a boost moves `(t, x)` along a hyperbola `t² − x² = const` by a rapidity.

The module's `qft.boost_matrix(rapidity, direction)` builds the boost along any unit vector `n`, using the same `cosh` and `sinh` for the `(t, n·x)` plane and leaving the directions perpendicular to `n` alone:

```python
ch, sh = np.cosh(rapidity), np.sinh(rapidity)
lam = np.eye(4)
lam[0, 0] = ch
lam[0, 1:] = lam[1:, 0] = sh * n
lam[1:, 1:] += (ch - 1.0) * np.outer(n, n)
```

A word on signs, because they cause much confusion. Applied to the four-velocity of a particle at rest, `(1, 0, 0, 0)`, the matrix gives `(cosh η, sinh η n) = γ(1, v n)`: it sets the particle moving with velocity `+v n`. This is the *active* reading. In the *passive* reading the same matrix gives the coordinates `t′ = γ(t + v n·x)` of an event as seen by an observer moving with velocity `−v n`. Both readings describe the same relation between two frames. This book uses the active reading for four-momenta and states the frame's velocity whenever it uses the passive one.

The pure boost matrix is symmetric. That is a useful fingerprint, and §1.2.3 uses it.

**Example 1.10** (The boost matrix for v = 0.6). The program builds `B(atanh 0.6)` and applies it to the two light rays along `±x`:

@@EX 1.10@@

The entries are `γ = 5/4` and `γv = 3/4`. The light rays are the boost's eigenvectors. The forward ray is stretched by `e^η = 2` and the backward ray squashed by `e^{−η} = ½`. These eigenvalues are the relativistic Doppler factor `√((1 + v)/(1 − v))`. A photon with four-momentum `ω(1, 1, 0, 0)`, emitted forward by a source moving at `0.6c`, has twice the frequency of the same photon in the source's rest frame, and one emitted backward has half. Light rays are special because they stay light rays in every frame, so a boost can only rescale them.

#### Rapidities Add

Two boosts along the same axis compose into one boost, and the rapidities add:

    B(η₁) B(η₂) = B(η₁ + η₂).

The proof is the addition formulas for `cosh` and `sinh`, exactly as two rotations about one axis compose by adding angles. Collinear boosts therefore form a one-parameter group, with the rapidity as its additive parameter. Taking `tanh` of `η₁ + η₂` gives the relativistic velocity addition law,

    v = tanh(η₁ + η₂) = (tanh η₁ + tanh η₂)/(1 + tanh η₁ tanh η₂) = (v₁ + v₂)/(1 + v₁v₂).

The rapidity is to velocity what the angle is to slope. Slopes of lines do not add when lines are rotated (the tangent addition formula has the same denominator), but angles do. For small velocities `η ≈ v`, and velocities add as Galileo said. The module computes the collinear law in `qft.velocity_addition(v1, v2)`.

**Example 1.11** (Rapidities add: 0.6 and 0.8). The velocities `0.6` and `0.8` have the convenient rapidities `atanh 0.6 = ½ ln(1.6/0.4) = ln 2` and `atanh 0.8 = ½ ln(1.8/0.2) = ln 3`. Their composition should therefore have rapidity `ln 6` and velocity `tanh ln 6 = (36 − 1)/(36 + 1) = 35/37`:

@@EX 1.11@@

The matrix product, the velocity formula and the closed form `35/37` agree to the last digit. The naive sum 1.4 would exceed the speed of light. The relativistic sum `0.946` is less than either `0.6 + 0.8` or 1, and is closer to 1 than either velocity alone.

#### Never Faster Than Light

Since `|tanh η| < 1` for every finite `η`, no number of boosts can reach the speed of light. Rapidity can grow without limit, but velocity saturates. This is the reason particle physicists prefer rapidity to velocity for fast particles: at the LHC the protons have `v = 0.99999999`, a number that carries almost no information in its leading digits, while their rapidity, about 9.6, is a comfortable number (Exercise 1.11).

**Example 1.12** (Ten boosts of 0.5c). The program adds `v = 0.5` to itself ten times with `velocity_addition`, and multiplies ten boost matrices. Since `atanh 0.5 = ln √3`, the result after `n` boosts is `tanh(n ln √3) = (3ⁿ − 1)/(3ⁿ + 1)`:

@@EX 1.12@@

The naive sum passes the speed of light after two boosts and reaches `5c` after ten. The true velocity approaches 1 exponentially in the number of boosts: `1 − v_n = 2/(3ⁿ + 1) ≈ 2e^{−2nη}`. Each extra boost adds the same rapidity, `0.549`, but buys less and less velocity. A rocket that fires its engine in equal bursts, each giving `Δv = 0.5c` in its momentary rest frame, behaves exactly like this.

#### Exercises

**Exercise 1.9.** Derive the velocity addition law `(v₁ + v₂)/(1 + v₁v₂)` directly from the matrix product `B(η₁)B(η₂)`, without using rapidities. Then show that if `|v₁|, |v₂| < 1` the result also has `|v| < 1`.

<details><summary>Answer</summary>

The 00 entry of the product is `γ₁γ₂(1 + v₁v₂)` and the 01 entry is `γ₁γ₂(v₁ + v₂)`; their ratio is the velocity of the composed boost. For the bound, `1 − v = (1 − v₁)(1 − v₂)/(1 + v₁v₂) > 0`, and similarly `1 + v = (1 + v₁)(1 + v₂)/(1 + v₁v₂) > 0`.

</details>

**Exercise 1.10.** A source moving towards you at `v` emits light of frequency `ω₀` in its rest frame. Use the eigenvalue of Example 1.10 to find the frequency you see, and evaluate it for `v = 0.6`.

<details><summary>Answer</summary>

The photon's four-momentum in the source frame is `ω₀(1, n)` with `n` pointing towards you. Boosting by the source's velocity along `n` multiplies it by `e^η = √((1 + v)/(1 − v))`. At `v = 0.6` this is 2: the light is blueshifted by a factor of two. Receding, the factor is `e^{−η} = ½`.

</details>

**Exercise 1.11.** A proton at the LHC has an energy of 6.8 TeV. Find its Lorentz factor, its rapidity and `1 − v`. Show that for `γ ≫ 1` the rapidity is `η ≈ ln 2γ` and `1 − v ≈ 1/(2γ²)`.

<details><summary>Answer</summary>

`γ = E/m_p = 6800/0.938272 = 7247.36`, so `η = acosh γ = 9.5815` and `1 − v = 9.52 × 10⁻⁹`. For large `γ`, `cosh η ≈ e^η/2`, so `η ≈ ln 2γ` (both give 9.5815 to four decimals), and `1 − tanh η ≈ 2e^{−2η} = 1/(2γ²)`.

</details>

### 1.2.3 Rotations and the Thomas–Wigner Rotation

Boosts along one axis form a tidy subgroup. Boosts along different axes do not: their product is a boost followed by a rotation. That leftover rotation is a purely relativistic effect, and it has a measurable consequence in atoms.

#### Rotations and General Lorentz Matrices

A spatial rotation leaves `t` alone and rotates `x`, so it is a Lorentz transformation with `Λ⁰₀ = 1`. The module builds the 3 × 3 block by Rodrigues' formula: for a rotation by `θ` about a unit vector `n`,

    R = 𝟙 + sin θ K + (1 − cos θ) K²,

where `K` is the matrix of the cross product with `n`, `Kv = n × v`. This is `qft.rotation_matrix(angle, axis)`. A general proper orthochronous Lorentz transformation is a product of rotations and boosts in any order, and every such product can be written as one boost times one rotation.

**Example 1.13** (A random Lorentz transformation). The program multiplies three rotations about random axes and three boosts along random directions, with random angles and rapidities, all from a seeded generator (`np.random.default_rng(1)`). It applies the product to the spacelike event `x = (1, 2, −0.5, 0.3)`:

@@EX 1.13@@

Every component of the event has changed. The time coordinate went from 1 to 2.40, and the three spatial components were mixed. But `x·x = 1 − 4 − 0.25 − 0.09 = −3.34` is unchanged to all eight printed digits, the product passes `is_lorentz` at `10⁻¹²`, and the inverse `gΛᵀg` of Exercise 1.7 is a true inverse. The product of six transformations is still in the identity's piece, with `Λ⁰₀ ≥ 1` and determinant 1. The checks are a good habit: a sign slip anywhere in a boost matrix would show up here at once.

#### Boosts Do Not Commute

Rotations about different axes do not commute; everyone who has turned a book first about one edge and then about another has seen it. Boosts about different axes do not commute either, and the effect is larger than for rotations of comparable size.

**Example 1.14** (Boosts along x and y do not commute). The program forms `B_y(0.8)B_x(0.6)`, a boost along `x` with `v = 0.6` followed by one along `y` with `v = 0.8`, and compares it with the opposite order:

@@EX 1.14@@

The two orders differ by entries of size 1. Both products have the same `Λ⁰₀ = γ₁γ₂ = 25/12`, but they send a particle at rest to different four-velocities: `(25/12, 0.75, 5/3, 0)` against `(25/12, 1.25, 4/3, 0)`. The first is what one expects: the second boost multiplies the time component by `γ₂` and adds `y` momentum, while the `x` momentum it does not touch stays at `0.75`.

The spatial block of `B_y B_x` shows the more important fact. Its `(y, x)` entry is `γ₁v₁γ₂v₂ = 1`, but its `(x, y)` entry is 0. The matrix is not symmetric, so it is *not* a pure boost. A pure boost to the same four-velocity would be symmetric. The difference between the two must be a rotation.

#### The Leftover Rotation

Every proper orthochronous `Λ` can be split as `Λ = B R`, a pure boost `B` times a rotation `R`. The boost is fixed by where `Λ` sends the rest frame: the first column of `Λ` is the four-velocity `u = Λ(1, 0, 0, 0)ᵀ`, and `B` is the pure boost with that four-velocity. Then `R = B⁻¹Λ` leaves `(1, 0, 0, 0)` fixed, so it is a rotation. This is `qft.boost_rotation_decomposition(lam)`:

```python
u = lam[:, 0]                      # Λ maps the rest frame (1,0,0,0) to u = γ(1, v)
gamma, v = u[0], u[1:] / u[0]
b = boost_matrix(np.arctanh(np.linalg.norm(v)), v) if np.linalg.norm(v) > 0 else np.eye(4)
binv = METRIC @ b.T @ METRIC        # Λ⁻¹ = g Λᵀ g
r = binv @ lam
angle = np.arccos(np.clip((np.trace(r[1:, 1:]) - 1.0) / 2.0, -1.0, 1.0))
```

The angle comes from the trace of the 3 × 3 rotation block, `1 + 2 cos θ`. For two perpendicular boosts `v₁` along `x` and then `v₂` along `y`, the rotation is about `z`, by an angle `θ` with

    cos θ = (γ₁ + γ₂)/(1 + γ₁γ₂).

This is the *Thomas–Wigner rotation*. Thomas (1926) found it in the electron's orbit, and Wigner (1939) made it part of the theory of how particles with spin transform.

A picture helps. On the surface of a sphere, walk north for a while, turn right, walk east, and then transport an arrow back to the start without ever twisting it. It comes back rotated, because the sphere is curved. The space of velocities in relativity is curved too: it is a hyperbolic space, with rapidity as distance. Composing boosts is walking in that space, and the Thomas–Wigner rotation is the twist that curvature leaves on the arrow. In Galilean physics the space of velocities is flat, velocities add as vectors, and there is no twist.

**Example 1.15** (Thomas–Wigner angles). The program decomposes `B_y(v₂)B_x(v₁)` for four pairs of velocities and compares `cos θ` with the formula. It then takes two slow boosts, and checks the sense of the rotation:

@@EX 1.15@@

The formula holds to every printed digit. The angle grows quickly with the velocities, from 12.7° at `0.6c` to 74° at `0.99c`. As both `γ`s become large, `cos θ → 0` and the angle approaches 90°. For slow boosts the angle is tiny, `v₁v₂/2` to leading order, here `5.00 × 10⁻⁵` rad; the small excess, `2.5 × 10⁻⁹`, is the next order in `v²`. The rotation turns the `x` axis towards `y`, in the same sense as going from the first boost to the second.

#### Thomas Precession

The slow-boost limit has a famous consequence. An electron in an atom moves on a curved orbit, so its rest frame is boosted along a direction that keeps turning. Each small change of velocity `dv`, perpendicular to `v`, adds a Thomas–Wigner rotation of angle `v dv/2` by the slow-boost rule. The electron's rest frame therefore rotates at the rate `ω_T = ½ a × v` for small `v`, where `a` is the acceleration (the exact factor is `γ²/(γ + 1)` in place of ½). This *Thomas precession* acts on the electron's spin and cancels half of the naive spin–orbit coupling. The advanced quantum mechanics book used this factor of ½ in its spin–orbit Hamiltonian (its §9.1.3), and the Dirac equation produced it automatically. It is a direct, measured consequence of the fact that boosts do not commute. In this book it returns in Chapter 7, where the Lorentz group acts on spinors.

#### Exercises

**Exercise 1.12.** Boost along `x` with `v = 0.6`, then along `y` with `v = 0.8`. Show that the product is not a pure boost, find the leftover rotation angle, and check `cos θ = (γ₁ + γ₂)/(1 + γ₁γ₂)`.

<details><summary>Answer</summary>

The product `Λ = B_yB_x` is not symmetric (Example 1.14), so it is not a pure boost. It maps the rest frame to the four-velocity `u = (25/12, 3/4, 5/3, 0)`. The pure boost `B(u)` to that four-velocity leaves `R = B(u)⁻¹Λ`, a rotation about `z` by 18.92°. With `γ₁ = 5/4` and `γ₂ = 5/3`, `cos θ = (35/12)/(37/12) = 35/37`; the program confirms `R` is orthogonal with determinant 1. The same `35/37` appeared in Example 1.11 for collinear boosts: a coincidence of these two velocities, not an identity.

</details>

**Exercise 1.13.** Show that every pure boost matrix (any direction) is symmetric, and that a rotation matrix is symmetric only if its angle is 0 or `π`.

<details><summary>Answer</summary>

In the module's formula the 0i and i0 entries are both `sinh η nᵢ`, and the spatial block `𝟙 + (cosh η − 1)nnᵀ` is symmetric. A rotation has `Rᵀ = R⁻¹`, so `R` symmetric means `R² = 𝟙`, whose only solutions among rotations are `θ = 0` and `θ = π`. That is why the asymmetry in Example 1.14 diagnosed a rotation.

</details>

**Exercise 1.14.** Expand `cos θ = (γ₁ + γ₂)/(1 + γ₁γ₂)` for small velocities and show that `θ ≈ v₁v₂/2`.

<details><summary>Answer</summary>

With `γ = 1 + a` and `a ≈ v²/2`, the ratio is `(2 + a₁ + a₂)/(2 + a₁ + a₂ + a₁a₂) ≈ 1 − a₁a₂/2 = 1 − v₁²v₂²/8`. Comparing with `cos θ ≈ 1 − θ²/2` gives `θ² = v₁²v₂²/4`, so `θ = v₁v₂/2`. The program finds `5.00025 × 10⁻⁵` at `v₁ = v₂ = 0.01`.

</details>

