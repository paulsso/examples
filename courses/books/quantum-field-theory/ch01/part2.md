## 1.2 The Lorentz Group

A Lorentz transformation relates the coordinates two inertial observers give the same event. This sub chapter defines the group by one matrix equation, works through its boosts and rotations, and shows that two boosts along different axes leave a rotation behind.

### 1.2.1 Four-Vectors and the Metric

Relativity is easiest in a notation where the invariants are visible. Four-vectors and the metric provide it.

#### Upper and Lower Indices

An event has coordinates `x^μ = (x⁰, x¹, x², x³) = (t, x)`. The *metric* is `g_{μν} = diag(+1, −1, −1, −1)`, and the *Minkowski product* of two four-vectors is

    x·y = g_{μν} x^μ y^ν = x⁰y⁰ − x·y,

with an index that appears once up and once down summed over. The square `x·x = t² − |x|²` is the squared *interval* between the event and the origin. Unlike a Euclidean length it can be positive, negative or zero, and Sub chapter 1.3 is about what its sign means. Lowering an index multiplies by the metric, `x_μ = (t, −x)`, so `x·y = x_μ y^μ`; the inverse metric `g^{μν}` is the same matrix. The derivative `∂_μ = (∂_t, ∇)` carries a lower index because it transforms opposite to `x^μ`.

A particle's energy and momentum form `p^μ = (E, p)`, and its square is fixed by the mass, `p·p = E² − |p|² = m²`. A particle that obeys this is *on shell*: its four-momentum lies on the hyperboloid `p² = m²`. Chapter 5 meets off-shell momenta, on the internal lines of Feynman diagrams.

The minus signs look strange to Euclidean eyes. Read the metric as bookkeeping for a physical fact: light covers one unit of space per unit of time, so the light ray `(1, 1, 0, 0)` has zero "length" because time and space cancel exactly. The module stores four-vectors as arrays whose last axis is `(x⁰, x¹, x², x³)` and computes the product with `qft.minkowski_dot(a, b)`.

**Example 1.6** (Minkowski products and the mass shell). The program takes two lightlike vectors, and a proton with `p = (0.3, −0.4, 1.2) GeV` that it puts on shell and then boosts:

@@EX 1.6@@

Both `x` and `y` have zero square (`9 − 1 − 4 − 4 = 0`), yet their product is 1: two different light rays are not "orthogonal". The proton's energy changes from 1.60 to 2.70 GeV under the boost, but `p·p` stays `m² = 0.880354 GeV²`. Observers disagree about the energy and agree about the mass.

#### The Defining Condition

A *Lorentz transformation* is a linear map `x → Λx` that preserves every interval. Since `x′·x′ = xᵀ(ΛᵀgΛ)x` must equal `xᵀgx` for every `x`,

    Λᵀ g Λ = g.

This one condition defines the group. It preserves every product, not only squares, because `x·y = ¼[(x + y)² − (x − y)²]`, and it gives the inverse for free, `Λ⁻¹ = gΛᵀg`. Compare a rotation, defined by `RᵀR = 𝟙` with `R⁻¹ = Rᵀ`: the Lorentz condition is the same idea with the metric inserted, a "rotation" of spacetime that respects the minus signs. A real 4 × 4 matrix has 16 entries, and the symmetric equation `ΛᵀgΛ = g` imposes 10 conditions, leaving 6 parameters: three rotation angles and three boost rapidities. `qft.is_lorentz(lam, tol)` tests the condition directly.

The determinant of `ΛᵀgΛ = g` gives `det Λ = ±1`, and its 00 component, `(Λ⁰₀)² − Σᵢ(Λⁱ₀)² = 1`, gives `Λ⁰₀ ≥ 1` or `Λ⁰₀ ≤ −1`. The group therefore falls into four pieces that no continuous path connects. The piece containing the identity, with `det Λ = +1` and `Λ⁰₀ ≥ 1`, is called *proper orthochronous*. Rotations and boosts generate it, and it is what the principle of relativity requires. The other three pieces follow from it by parity `P = diag(1, −1, −1, −1)`, time reversal `T = diag(−1, 1, 1, 1)`, or both (`PT = −𝟙`). The weak interaction violates `P` and `T` separately, so a field theory is built to be invariant under the proper orthochronous group, and each interaction's behaviour under `P` and `T` is checked separately.

**Example 1.7** (Testing Λᵀ g Λ = g). The program applies the test to a boost, a rotation, and the Galilean boost `t′ = t`, `x′ = x − vt` of Newtonian mechanics:

@@EX 1.7@@

The boost and the rotation pass to rounding. The Galilean boost fails with the defect matrix `[[−v², v], [v, 0]]` in the `(t, x)` block. Its 00 entry says that the Galilean boost changes the interval of an event at rest, `(t, 0)`, from `t²` to `t²(1 − v²)`. Galilean mechanics is what Lorentz invariance looks like at `v ≪ 1`.

#### Exercises

**Exercise 1.6.** Show from `ΛᵀgΛ = g` that `Λ⁻¹ = gΛᵀg`, and that products and inverses of Lorentz transformations are Lorentz transformations.

<details><summary>Answer</summary>

Multiply `ΛᵀgΛ = g` on the left by `g`, with `g² = 𝟙`: `(gΛᵀg)Λ = 𝟙`. For a product, `(Λ₁Λ₂)ᵀgΛ₁Λ₂ = Λ₂ᵀ(Λ₁ᵀgΛ₁)Λ₂ = g`. A left inverse of a square matrix is also a right inverse, so `ΛgΛᵀg = 𝟙`, which gives `ΛgΛᵀ = g`; then `(Λ⁻¹)ᵀgΛ⁻¹ = (gΛg)g(gΛᵀg) = g(ΛgΛᵀ)g = g`. Example 1.10 checks `Λ⁻¹ = gΛᵀg` for a random `Λ`.

</details>

**Exercise 1.7.** Show that a proper orthochronous `Λ` maps the forward light cone, `x·x ≥ 0` with `x⁰ > 0`, onto itself.

<details><summary>Answer</summary>

The interval is kept, so `x′·x′ ≥ 0`. For the sign of `x′⁰ = Λ⁰₀x⁰ + Σᵢ Λ⁰ᵢxⁱ`, the 00 component of `ΛgΛᵀ = g` gives `Σᵢ(Λ⁰ᵢ)² = (Λ⁰₀)² − 1`, and Cauchy–Schwarz gives `|Σᵢ Λ⁰ᵢxⁱ| ≤ √((Λ⁰₀)² − 1)|x| < Λ⁰₀x⁰`, since `|x| ≤ x⁰`. So `x′⁰ > 0`: "the future" is the same for every observer.

</details>

### 1.2.2 Boosts and Rapidity

A boost changes the velocity of the frame without rotating it. Its natural parameter is the rapidity, which adds.

#### The Boost Matrix

A boost along `x` with rapidity `η` is

    B(η) = [[cosh η, sinh η, 0, 0], [sinh η, cosh η, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]],

with velocity `v = tanh η`, `γ = cosh η = 1/√(1 − v²)` and `sinh η = γv`. The identity `cosh² η − sinh² η = 1` is exactly `BᵀgB = g`. A rotation moves `(x, y)` along a circle by an angle; a boost moves `(t, x)` along a hyperbola `t² − x² = const` by a rapidity. `qft.boost_matrix(rapidity, direction)` builds the boost along any unit vector `n`, with the same `cosh` and `sinh` in the `(t, n·x)` plane. Its matrix is symmetric, a fingerprint that §1.2.3 uses.

A word on signs. Applied to a particle at rest, `(1, 0, 0, 0)`, the matrix gives `γ(1, v n)`: it sets the particle moving with velocity `+v n`. That is the *active* reading. In the *passive* reading the same matrix gives the coordinates `t′ = γ(t + v n·x)` that an observer moving with velocity `−v n` assigns to an event. This book uses the active reading for momenta and names the observer's velocity whenever it uses the passive one.

**Example 1.8** (The boost matrix for v = 0.6). The program builds `B(atanh 0.6)` and applies it to the light rays along `±x`:

@@EX 1.8@@

The entries are `γ = 5/4` and `γv = 3/4`. The two light rays are eigenvectors: the forward one is stretched by `e^η = 2`, the backward one squashed by `e^{−η} = ½`. These eigenvalues are the relativistic Doppler factor `√((1 + v)/(1 − v))`. A photon emitted forward by a source moving at `0.6c` has twice the frequency it has in the source's frame. Light rays stay light rays in every frame, so a boost can only rescale them.

#### Rapidities Add

Collinear boosts compose by adding rapidities,

    B(η₁) B(η₂) = B(η₁ + η₂),

by the addition formulas for `cosh` and `sinh`, exactly as rotations about one axis add angles. Taking `tanh` of the sum gives the velocity addition law,

    v = tanh(η₁ + η₂) = (v₁ + v₂)/(1 + v₁v₂),

which the module computes as `qft.velocity_addition(v1, v2)`. Rapidity is to velocity what angle is to slope: slopes do not add when lines are turned, angles do. For small velocities `η ≈ v`, and Galileo's addition returns.

Since `|tanh η| < 1`, no number of boosts reaches the speed of light. Ten boosts of `0.5c` each, which naively make `5c`, give `tanh(10 atanh 0.5) = (3¹⁰ − 1)/(3¹⁰ + 1) = 0.99997`: each boost adds the same rapidity, 0.549, but buys less velocity. For fast particles rapidity is the useful number. An LHC proton has `v = 0.99999999`, a number with almost no information in its leading digits, but a rapidity of 9.58 (Exercise 1.9).

**Example 1.9** (Rapidities add: 0.6 and 0.8). The velocities 0.6 and 0.8 have the rapidities `½ ln(1.6/0.4) = ln 2` and `½ ln(1.8/0.2) = ln 3`, so their composition has rapidity `ln 6` and velocity `tanh ln 6 = (36 − 1)/(36 + 1) = 35/37`:

@@EX 1.9@@

The matrix product, the addition formula and the closed form agree to the last digit. The naive sum 1.4 would beat light; the true sum, 0.946, is below 1 but closer to it than either velocity alone.

#### Exercises

**Exercise 1.8.** Derive `(v₁ + v₂)/(1 + v₁v₂)` from the product `B(η₁)B(η₂)` without rapidities, and show that `|v₁|, |v₂| < 1` implies `|v| < 1`.

<details><summary>Answer</summary>

The product's 00 entry is `γ₁γ₂(1 + v₁v₂)` and its 01 entry `γ₁γ₂(v₁ + v₂)`; their ratio is the velocity. Then `1 − v = (1 − v₁)(1 − v₂)/(1 + v₁v₂) > 0` and `1 + v = (1 + v₁)(1 + v₂)/(1 + v₁v₂) > 0`.

</details>

**Exercise 1.9.** An LHC proton has `E = 6.8 TeV`. Find `γ`, the rapidity and `1 − v`, and show that for `γ ≫ 1`, `η ≈ ln 2γ` and `1 − v ≈ 1/(2γ²)`.

<details><summary>Answer</summary>

`γ = 6800/0.938272 = 7247.36`, `η = acosh γ = 9.5815` and `1 − v = 9.52 × 10⁻⁹`. For large `γ`, `cosh η ≈ e^η/2`, so `η ≈ ln 2γ` (also 9.5815), and `1 − tanh η ≈ 2e^{−2η} = 1/(2γ²)`.

</details>

### 1.2.3 Rotations and the Thomas–Wigner Rotation

Boosts along one axis form a tidy subgroup. Boosts along different axes do not: their product is a boost and a rotation, and that leftover rotation is measurable in atoms.

#### Rotations and General Lorentz Matrices

A spatial rotation leaves `t` alone, so it is a Lorentz transformation with `Λ⁰₀ = 1`. `qft.rotation_matrix(angle, axis)` builds it by Rodrigues' formula, `R = 𝟙 + sin θ K + (1 − cos θ)K²`, where `Kv = n × v`. A general proper orthochronous transformation is any product of rotations and boosts.

**Example 1.10** (A random Lorentz transformation). The program multiplies three rotations and three boosts with random axes, angles and rapidities from a seeded generator (`np.random.default_rng(1)`), and applies the product to the spacelike event `x = (1, 2, −0.5, 0.3)`:

@@EX 1.10@@

Every component changed, but `x·x = 1 − 4 − 0.25 − 0.09 = −3.34` survives to all printed digits, the product passes `is_lorentz` at `10⁻¹²`, and `gΛᵀg` is its inverse.

#### Boosts Do Not Commute

Rotations about different axes do not commute, as anyone who has turned a book about two of its edges knows. Neither do boosts.

**Example 1.11** (Boosts along x and y do not commute). The program forms `B_y(0.8)B_x(0.6)`, a boost along `x` with `v = 0.6` followed by one along `y` with `v = 0.8`, and compares it with the other order:

@@EX 1.11@@

The orders differ by entries of size 1. Both have `Λ⁰₀ = γ₁γ₂ = 25/12`, but they send a particle at rest to different four-velocities, `(25/12, 0.75, 5/3, 0)` and `(25/12, 1.25, 4/3, 0)`. In the first, the second boost scales the time component by `γ₂` and adds `y` momentum, and leaves the `x` momentum `0.75` alone. The spatial block shows the more important fact: its `(y, x)` entry is `γ₁v₁γ₂v₂ = 1` and its `(x, y)` entry is 0. The matrix is not symmetric, so it is *not* a pure boost.

#### The Leftover Rotation

Every proper orthochronous `Λ` splits as `Λ = BR`, a pure boost times a rotation. The boost is fixed by where `Λ` sends the rest frame: its first column is the four-velocity `u`, and `B` is the pure boost to `u`. Then `R = B⁻¹Λ` leaves `(1, 0, 0, 0)` fixed, so it is a rotation. This is `qft.boost_rotation_decomposition(lam)`:

```python
u = lam[:, 0]                      # Λ maps the rest frame (1,0,0,0) to u = γ(1, v)
gamma, v = u[0], u[1:] / u[0]
b = boost_matrix(np.arctanh(np.linalg.norm(v)), v) if np.linalg.norm(v) > 0 else np.eye(4)
binv = METRIC @ b.T @ METRIC        # Λ⁻¹ = g Λᵀ g
r = binv @ lam
angle = np.arccos(np.clip((np.trace(r[1:, 1:]) - 1.0) / 2.0, -1.0, 1.0))
```

The angle comes from the trace `1 + 2 cos θ` of the rotation block. For a boost `v₁` along `x` followed by `v₂` along `y`, the rotation is about `z` with

    cos θ = (γ₁ + γ₂)/(1 + γ₁γ₂).

This is the *Thomas–Wigner rotation*. Thomas (1926) found it in the electron's orbit, and Wigner (1939) built it into the theory of how particles with spin transform.

A picture: on a sphere, carry an arrow north, then east, then back to the start, never twisting it. It returns rotated, because the sphere is curved. The space of relativistic velocities is curved too, a hyperbolic space with rapidity as distance. Composing boosts is walking in it, and the Thomas–Wigner rotation is the twist curvature leaves on the arrow. Galilean velocities add as vectors in a flat space, and leave no twist.

**Example 1.12** (Thomas–Wigner angles). The program decomposes `B_y(v₂)B_x(v₁)` for four pairs of velocities and compares with the formula, then tries two slow boosts:

@@EX 1.12@@

The formula holds to every printed digit. The angle grows from 12.7° at `0.6c` to 74° at `0.99c` and approaches 90° as both `γ`s grow. The rotation turns `x` towards `y`. For slow boosts the angle is `v₁v₂/2` to leading order, `5.00 × 10⁻⁵` rad here (Exercise 1.12).

The slow limit has a famous consequence. An electron in an atom moves on a curved orbit, so its rest frame is boosted along a direction that keeps turning. Each small velocity change `dv` perpendicular to `v` adds a rotation `v dv/2`, so the rest frame rotates at the rate `ω_T = ½ a × v`, with `a` the acceleration (the exact factor is `γ²/(γ + 1)` in place of ½). This *Thomas precession* acts on the electron's spin and cancels half of the naive spin–orbit coupling. The advanced quantum mechanics book used that factor ½ (its §9.1.3), and the Dirac equation produces it automatically. Chapter 7 returns to the Lorentz group acting on spinors.

#### Exercises

**Exercise 1.10.** Boost along `x` with `v = 0.6`, then along `y` with `v = 0.8`. Show that the product is not a pure boost, find the leftover rotation angle, and check `cos θ = (γ₁ + γ₂)/(1 + γ₁γ₂)`.

<details><summary>Answer</summary>

`Λ = B_yB_x` is not symmetric (Example 1.11), so it is not a pure boost. It maps the rest frame to `u = (25/12, 3/4, 5/3, 0)`, and `R = B(u)⁻¹Λ` is a rotation about `z` by 18.92°. With `γ₁ = 5/4` and `γ₂ = 5/3`, `cos θ = (35/12)/(37/12) = 35/37`. The program confirms that `R` is orthogonal with determinant 1. The `35/37` of Example 1.9 is a coincidence of these two velocities.

</details>

**Exercise 1.11.** Show that every pure boost matrix is symmetric, and that a rotation matrix is symmetric only for `θ = 0` or `π`.

<details><summary>Answer</summary>

In the module's formula the 0i and i0 entries are both `sinh η nᵢ`, and the spatial block `𝟙 + (cosh η − 1)nnᵀ` is symmetric. A rotation has `Rᵀ = R⁻¹`, so a symmetric `R` has `R² = 𝟙`, which forces `θ = 0` or `π`.

</details>

**Exercise 1.12.** Expand `cos θ = (γ₁ + γ₂)/(1 + γ₁γ₂)` for small velocities and show that `θ ≈ v₁v₂/2`.

<details><summary>Answer</summary>

With `γᵢ = 1 + aᵢ`, `aᵢ ≈ vᵢ²/2`, the ratio is `(2 + a₁ + a₂)/(2 + a₁ + a₂ + a₁a₂) ≈ 1 − a₁a₂/2 = 1 − v₁²v₂²/8`. Comparing with `1 − θ²/2` gives `θ = v₁v₂/2`; the program finds `5.00025 × 10⁻⁵` at `v₁ = v₂ = 0.01`.

</details>

