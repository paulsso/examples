# Chapter 12 — Symmetry Breaking: Goldstone Bosons and the Higgs Mechanism

Every theory in this book so far has had a vacuum as symmetric as its Lagrangian. Nature is not always so tidy. A magnet obeys rotation-invariant laws and still points north. A superconductor obeys gauge-invariant electrodynamics and still expels magnetic fields as if the photon had a mass. And the weak force, carried by cousins of the photon, has a range of only `ħc/m_W ≈ 2.5 × 10⁻³` fm. All three are one idea: the Lagrangian is symmetric, but the state of lowest energy is not. The symmetry is *spontaneously broken*, or, a better phrase, *hidden*.

Two results organize the chapter. When a continuous *global* symmetry is hidden, massless particles appear, one for each independent direction in which the symmetry moves the vacuum: Goldstone's theorem. When the hidden symmetry is *local*, the would-be Goldstone bosons do not appear at all; they become the longitudinal polarizations of gauge bosons that have acquired a mass. This is the Higgs mechanism of Englert and Brout (1964) and Higgs (1964), and it is how the `W` and `Z` get their masses while the photon stays massless.

After this chapter you will be able to expand a potential about a non-symmetric minimum and read off its masses, count Goldstone bosons from group dimensions, derive the photon mass of the Abelian Higgs model and connect it to the Meissner effect, build the electroweak gauge-boson mass matrix, and compute the tree-level `W` mass from three measured inputs, with an account of why it misses by half a percent. The course module `qft.py` does the numerical work without being told the answers: it minimizes the potential from a random start and diagonalizes the matrix of second derivatives wherever it lands. The program `book/examples/ch12.py` prints and checks every number below, and the notebook `notebooks/ch12-symmetry-breaking.ipynb` draws the figures described in words.

The chapter closes the book. It uses the Lagrangians and Noether currents of [Chapter 2](02-classical-fields.md#231-symmetries-and-conserved-currents), the gauge field and its polarizations from [Chapter 8](08-photons.md#812-gauge-invariance-and-degrees-of-freedom), and the running coupling of [§11.3.3](11-running-alpha.md#1133-the-running-coupling). Units are natural, `ħ = c = 1`, with masses in GeV for electroweak numbers and in units of `μ` for the toy models; the metric is `(+, −, −, −)`. No γ-matrix traces occur. Loop corrections to the potential belong to a second course in quantum field theory.

## 12.1 Hidden Symmetry

The simplest theory with a hidden symmetry has `N` real scalars and a potential shaped like a Mexican hat. This sub chapter locates its vacua, expands the fields about one of them, and asks why an infinite system settles into one vacuum while a finite one does not.

### 12.1.1 Symmetric Laws, Asymmetric Ground States

A symmetry of the Lagrangian guarantees that the set of solutions is symmetric. It does not guarantee that each solution is.

#### What "Spontaneously Broken" Means

Balance a pencil on its tip. Gravity prefers no horizontal direction, and the balanced pencil respects that, but the balanced position is a maximum of the energy. The pencil falls, and afterwards it lies along one line that nothing in the law picked. The symmetry survives only in the statement that every direction was equally likely.

A field theory does the same with its vacuum. Collect `N` real scalar fields in `φ = (φ₁, …, φ_N)` and take

    ℒ = ½ ∂_μφ·∂^μφ − V(φ),     V(φ) = −½μ²φ·φ + ¼λ(φ·φ)²,

with `μ² > 0`, `λ > 0` and `φ·φ = Σ_i φ_i²`. Every term is unchanged by `φ → Rφ` with `R` an orthogonal matrix, because rotations preserve lengths; the group is O(N) and this is the *O(N) model*. The unusual feature is the sign of the quadratic term. With `+½m²φ·φ` the potential would be a bowl with its bottom at `φ = 0`. With `−½μ²φ·φ` the origin is a local *maximum*, like the pencil's tip, and the quartic term turns the potential up again far away.

A *spontaneously broken symmetry* is a symmetry of the Lagrangian that is not a symmetry of the ground state. Nothing breaks, since the theory is exactly as symmetric as before, and nothing happens in time: "spontaneous" means "by the state, not by the law".

**Example 12.1** (A symmetric potential with an asymmetric minimum). The program evaluates `qft.mexican_hat_potential` at `μ = 2`, `λ = 0.5`, checks its invariance under a rotation by 0.7 rad at a random point, and rotates a vacuum:

```text
--- Example 12.1: A symmetric potential with an asymmetric minimum
mu = 2.0, lambda = 0.5: v = mu/sqrt(lambda) = 2.82842712
V(0) = 0.000000   V(v) = -8.000000   -mu^4/(4 lambda) = -8.000000
random point phi = (-0.013654, 2.092287): V(phi) = -6.36000328, V(R phi) = -6.36000328
vacuum (v, 0) rotated by 0.7 rad moves a distance 1.939723 = 2 v sin(0.35); V unchanged
```

The symmetric point lies 8 units of energy density above the minimum, so it is not the vacuum. The rotated vacuum has the same energy but is a different point of field space. The potential is symmetric; any single minimum is not.

#### The O(N) Mexican Hat

With `r = |φ|`, `V = −½μ²r² + ¼λr⁴` and `dV/dr = r(λr² − μ²)`, which vanishes at `r = 0` and at

    r = v = μ/√λ.

There `d²V/dr² = −μ² + 3λv² = 2μ² > 0`, a minimum of depth `V(v) = −μ⁴/(4λ)`. For `N = 2` the graph of `V` is a surface of revolution, a hump at the centre and a circular trough of radius `v`: the Mexican hat, whose trough we call the *brim*. For general `N` the minima form the sphere `|φ| = v`, a continuous family of vacua related by rotations. The quantum theory picks one, `⟨0|φ|0⟩ = φ₀` with `|φ₀| = v`, the *vacuum expectation value* or *vev*. Which one is an accident, as for the pencil.

**Example 12.2** (Eight seeds, eight vacua). `qft.mexican_hat_minimum` starts the BFGS minimizer of SciPy from a seeded random vector:

```python
rng = np.random.default_rng(seed)
x0 = rng.normal(size=n)
res = optimize.minimize(lambda p: mexican_hat_potential(p, mu, lam), x0,
                        jac=lambda p: (-mu**2 + lam * p @ p) * p,
                        method="BFGS", options={"gtol": 1e-12})
```

For `N = 2` and seeds 0 to 7:

```text
--- Example 12.2: Eight seeds, eight vacua
seed 0: vacuum = (+1.949957, -2.048821)  |v| = 2.82842712  angle   -46.42 deg
seed 1: vacuum = (+1.096620, +2.607187)  |v| = 2.82842712  angle   +67.19 deg
seed 2: vacuum = (+0.961934, -2.659828)  |v| = 2.82842712  angle   -70.12 deg
seed 3: vacuum = (+1.764999, -2.210154)  |v| = 2.82842712  angle   -51.39 deg
seed 4: vacuum = (-2.731977, -0.732326)  |v| = 2.82842712  angle  -164.99 deg
seed 5: vacuum = (-1.465029, -2.419440)  |v| = 2.82842712  angle  -121.20 deg
seed 6: vacuum = (+1.442324, +2.433044)  |v| = 2.82842712  angle   +59.34 deg
seed 7: vacuum = (+0.011647, +2.828403)  |v| = 2.82842712  angle   +89.76 deg
```

Every run ends on the circle `|φ| = 2√2` to eight digits, each at a different angle. The gradient of `V` is radial, so every step is radial and the vacuum keeps exactly the direction of the random start (the program checks this). The dynamics fixes the length of the vacuum; nothing in the theory fixes its direction. The notebook marks these eight points on a contour plot of the hat.

#### The Discrete Case N = 1

For one field the symmetry is `φ → −φ`, the two-element group Z₂, and the sphere of minima shrinks to the two points `±v`. This is the field theory of the Ising model, whose low-temperature phase picks one sign (the computational-physics book, §10.3.2). With nothing continuous to roll along, there is no massless mode.

Two vacua allow a *domain wall* or *kink*: a static field at `−v` on the far left and `+v` on the far right. Its energy per area, the *tension*, follows from completing a square. With `ΔV = V − V_min ≥ 0`,

    ½φ′² + ΔV = ½(φ′ − √(2ΔV))² + φ′√(2ΔV).

The last term integrates to `∫_{−v}^{v}√(2ΔV) dφ`, fixed by the end values; the square is smallest, zero, when `φ′ = √(2ΔV)`. With `ΔV = (λ/4)(φ² − v²)²` this gives

    σ = √(λ/2) · 4v³/3 = (2√2/3) μ³/λ,     φ(x) = v tanh(μx/√2).

**Example 12.3** (The discrete case: two vacua and the wall between them). Ten seeds for `N = 1`, the fluctuation mass at `−v`, and the tension computed as the integral `∫√(2ΔV)dφ` and as the grid energy of the `tanh` profile:

```text
--- Example 12.3: The discrete case: two vacua and the wall between them
N = 1, seeds 0-9: vacuum sign + + + + - - + + - -
fluctuation m^2 at -v: 8.000000 (2 mu^2 = 8.0); no zero modes
kink phi = v tanh(mu x/sqrt2): energy per area 15.08494; integral of sqrt(2 dV) 15.08494; (2 sqrt2/3) mu^3/lambda = 15.08494
```

The sign follows the random start. The only fluctuation costs `m² = 2μ² = 8`: no flat direction, no massless particle. [§12.1.3](#1213-infinite-volume-and-the-choice-of-vacuum) meets the tension again, as the tunnelling exponent per unit volume.

#### Exercises

**Exercise 12.1.** Show that `v = μ/√λ` and `V_min = −μ⁴/(4λ)` do not depend on `N`. Evaluate both for `μ = 1`, `λ = 1/4`, and confirm `v` with `qft.mexican_hat_minimum(3, 1.0, 0.25)`.

<details><summary>Answer</summary>

`V` depends only on `r = |φ|`, and minimizing in `r` never mentions `N`. For `μ = 1`, `λ = 1/4`: `v = 2` and `V_min = −1`; the program finds `|φ| = 2.0000` in three dimensions and `V = −1.0000` there.

</details>

**Exercise 12.2.** Verify that `φ = v tanh(μx/√2)` solves `φ″ = dV/dφ`. Over what distance does it climb from `−v tanh 1` to `+v tanh 1`? Express the answer through `m_h = √2μ`.

<details><summary>Answer</summary>

With `u = μx/√2`, `φ″ = −vμ² sech²u tanh u`, and `dV/dφ = −μ²φ + λφ³ = −μ²v tanh u (1 − tanh²u)` using `λv² = μ²`: equal. The climb takes `Δu = 2`, a distance `2√2/μ = 4/m_h`, which is `√2 = 1.4142` for `μ = 2`. The wall is a few Compton wavelengths of the massive particle thick. The program's finite-difference residual along the profile is `4 × 10⁻⁴`, the `O(h²)` error of the second difference.

</details>

**Exercise 12.3.** In Landau's theory of a ferromagnet, the free energy has the form of `V` with `μ²` replaced by `a(T_c − T)`, `a > 0`. What happens to the minimum as `T` falls through `T_c`?

<details><summary>Answer</summary>

Above `T_c` the only minimum is `φ = 0`. Below it the origin becomes a maximum and minima appear at `|φ| = √(a(T_c − T)/λ)`, growing continuously as `(T_c − T)^{1/2}`. (The exact two-dimensional Ising exponent is `1/8`: fluctuations change the exponent, not the picture.)

</details>

### 12.1.2 Expanding About the Vacuum

Particles are small oscillations about the vacuum, as in [§3.1.1](03-canonical-quantization.md#311-one-oscillator-then-many), where the quanta of a field were the quanta of its normal modes. To find them we expand about the chosen vacuum, not about `φ = 0`.

#### Radial and Angular Fluctuations

Choose `φ₀ = (0, …, 0, v)` and write `φ = (π₁, …, π_{N−1}, v + σ)`. Then `φ·φ = v² + X` with `X = 2vσ + σ² + π²`. Insert into `V`, eliminate `μ² = λv²`, and expand `(v² + X)² = v⁴ + 2v²X + X²`: the terms linear in `X` cancel between the two pieces of `V`, leaving

    V = −¼λv⁴ + ¼λ(2vσ + σ² + π²)²
      = −¼λv⁴ + λv²σ² + λvσ(σ² + π²) + ¼λ(σ² + π²)².

The radial field has the mass term `λv²σ² = ½(2λv²)σ²`, so

    m_σ² = 2λv² = 2μ²,     m_σ = √2 μ,

and the `N − 1` angular fields `π_i` have *no* quadratic term: they are massless. Following the Standard Model, the radial mode is often called `h` and its mass `m_h`.

Geometrically, massless modes are the flat directions of the potential at the minimum and massive modes its curved directions. The radial mode is a marble rocking across the brim; the angular modes are the marble rolling *around* the brim, which needs no force at all. One subtlety: the `π_i` are straight-line displacements tangent to the sphere, and a straight line leaves the curved brim at second order, costing `¼λ(π²)²`. That is fourth order in `π`, so the mass is still exactly zero.

**Example 12.4** (Across the brim and along it). From `(v, 0)` the program steps 0.01 radially, along the tangent line, and along the arc of the brim:

```text
--- Example 12.4: Across the brim and along it
step 0.01 radially:            dV = 4.014155e-04   (m^2/2) s^2 + lambda v s^3 + lambda s^4/4 = 4.014155e-04
step 0.01 along the tangent:   dV = 1.249999e-09   lambda s^4/4 = 1.250000e-09
step 0.01 along the brim (arc): dV = 0.0e+00
```

A radial step costs `½m_σ²s²` plus the cubic `λvs³`; a tangent step costs five orders less, the quartic `λs⁴/4`; a step along the brim costs nothing. Flat to second order is what decides a mass.

#### The Hessian on the Computer

A computer needs no help choosing axes. Near a minimum `φ₀`,

    V(φ₀ + δφ) = V(φ₀) + ½ M²_{ij} δφ_i δφ_j + …,     M²_{ij} = ∂²V/∂φ_i∂φ_j |_{φ₀}.

The Hessian `M²` is the *mass matrix*: the fluctuation Lagrangian is `½∂δφ·∂δφ − ½δφᵀM²δφ`, and rotating to its eigenvectors gives decoupled fields whose squared masses are its eigenvalues. This is the normal-mode analysis of coupled oscillators (the computational-physics book, Chapter 4) with field components in place of masses. `qft.hessian_fd` computes `M²` by central differences,

```python
hess[i, j] = (func(x0 + e[i] + e[j]) - func(x0 + e[i] - e[j])
              - func(x0 - e[i] + e[j]) + func(x0 - e[i] - e[j])) / (4 * h * h)
```

and `qft.mexican_hat_spectrum` returns its eigenvalues at the numerical minimum.

**Example 12.5** (Counting zero modes for N = 1 to 4). With `μ = 2`, `λ = 0.5`, seed `N`, and "massless" meaning an eigenvalue below `10⁻⁵`:

```text
--- Example 12.5: Counting zero modes for N = 1 to 4
N = 1: |v| = 2.82842712, massless modes 0, massive m^2 = 8.000000
N = 2: |v| = 2.82842712, massless modes 1, massive m^2 = 8.000000
N = 3: |v| = 2.82842712, massless modes 2, massive m^2 = 8.000000
N = 4: |v| = 2.82842712, massless modes 3, massive m^2 = 8.000000
```

Every time the minimizer lands on `|φ| = 2√2`, in a different direction, and the Hessian there has `N − 1` zero eigenvalues and one at `2μ² = 8`. The eigenvectors change with the vacuum; the count does not.

**Example 12.6** (The finite-difference step and the noise floor). "Zero to `10⁻⁵`" deserves a look. The program repeats the `N = 3` Hessian with steps from `10⁻¹` to `10⁻⁶`:

```text
--- Example 12.6: The finite-difference step and the noise floor
    h       largest |zero mode|   massive m^2 - 8
  1e-01     1.00e-02             +1.00e-02
  1e-02     1.00e-04             +1.00e-04
  1e-03     1.00e-06             +1.00e-06
  1e-04     3.57e-09             +5.80e-10
  1e-05     < 2.5e-05            |.| < 2.5e-05
  1e-06     < 2.5e-03            |.| < 2.5e-03
```

For large steps the error is truncation: for this quartic potential the diagonal second difference of the `φ⁴` term overshoots by exactly `2λh² = h²`, the mixed differences are exact, and every eigenvalue shifts by `h²`. For small steps it is rounding: values of `V` of size 8 carry errors near `10⁻¹⁵`, divided by `4h²`; the digits are then machine dependent, so the table prints ten times that estimate as a bound. The trends cross near the default `h = 10⁻⁴`, where the zero modes come out at a few times `10⁻⁹`. This is the trade-off of the numerical derivative in the computational-physics book, §1.4.1, one derivative higher.

#### Exercises

**Exercise 12.4.** Find the coefficient of the cubic interaction `σπ²` and express it through `m_σ` and `v`. Check it numerically for `μ = 2`, `λ = 0.5`.

<details><summary>Answer</summary>

From `λvσ(σ² + π²)`, the coefficient is `λv = m_σ²/(2v) = 1.414214`; a mixed finite difference at the vacuum gives `1.414213`. The heavy mode couples to Goldstone pairs in proportion to its mass squared.

</details>

**Exercise 12.5.** Write the `N = 2` Lagrangian in polar coordinates `φ = (r sin θ, r cos θ)`. How does the Goldstone mode interact?

<details><summary>Answer</summary>

`∂φ·∂φ = (∂r)² + r²(∂θ)²`, so `ℒ = ½(∂r)² + ½r²(∂θ)² − V(r)`, and `V` does not depend on `θ` at all. With `r = v + σ` and `π = vθ`, `½r²(∂θ)² = ½(1 + σ/v)²(∂π)²`: the Goldstone is exactly massless and interacts only through derivatives, so its interactions switch off at long wavelengths, a hallmark of Goldstone bosons such as the pions.

</details>

### 12.1.3 Infinite Volume and the Choice of Vacuum

Quantum mechanics should object. The ground state of the double well `V(x) = −½μ²x² + ¼λx⁴` is the even combination of the two wells, not a particle in one of them. Why should a field be different? Because of its size.

#### Tunnelling in a Finite Box

Put the `N = 1` field in a box of volume `L` and keep only the uniform mode, `φ(x, t) = φ(t)`. Then `∫dx ℒ = L(½φ̇² − V)`: a particle of mass `L` in the potential `LV`, with

    H = p²/(2L) + L·(V(φ) − V_min).

The volume plays the role of `1/ħ` (rescale `H` by `1/L` and `[φ, p/L] = i/L`). The splitting `E₁ − E₀` between the even and odd states sets the tunnelling time `π/(E₁ − E₀)`, as for the double well of the advanced quantum mechanics book, §7.4.3.

**Example 12.7** (Tunnelling of the uniform mode in a box of size L). The program builds `H` with `qft.fd_hamiltonian(L·ΔV, h, mass=L)` on `qft.grid(1200, 8.0)` and diagonalizes it with `qft.eigenstates`, for `μ = λ = 1`:

```text
--- Example 12.7: Tunnelling of the uniform mode in a box of size L
V = -x^2/2 + x^4/4 (mu = lambda = 1), H = p^2/(2L) + L (V - V_min), 1200 grid points on [-4, 4]
   L    E_1 - E_0
   4    1.1560e-01
   8    4.8583e-03
  12    1.4559e-04
  16    3.9794e-06
```

Each step of 4 in `L` divides the splitting by a growing factor, from 24 to 37; at `L = 16` the tunnelling time is already near `10⁶`. With 2000 grid points the `L = 16` value changes only in the fourth digit.

#### Why the Infinite System Stays Put

Tunnelling of a particle of mass `m` through a barrier `ΔV(x)` goes like `e^{−S}`, with `S = ∫√(2mΔV) dx` the action of the instanton, the path that rolls in imaginary time between the hilltops of `−V` (the advanced quantum mechanics book, §8.3.3). Here the mass is `L`, the coordinate is `φ` and the barrier is `LΔV`, so

    S = ∫√(2L · LΔV) dφ = L ∫√(2ΔV) dφ = L σ,

the kink tension times the volume. That is no coincidence: in imaginary time, a path that takes the uniform field from `−v` to `+v` *is* a domain wall, lying across time instead of space. The full instanton result with its first correction, from the advanced quantum mechanics book, §7.4.3, is `ΔE = 2ω√(mωd²/π) e^{−S}(1 − 71/(72S))`, with `ω = √2μ`, `d = 2v` and `m = L`.

**Example 12.8** (The exponent is the kink's tension). Since the prefactor grows like `√L`, the slope of `ln ΔE − ½ ln L` against `L` should approach `σ`:

```text
--- Example 12.8: The exponent is the kink's tension
slope -d[ln dE - (1/2) ln L]/dL: 0.8790, 0.9276, 0.9359   kink tension S_0 = 0.9428
L =  8: S = L S_0 = 7.5425; instanton 2w sqrt(L w d^2/pi) e^(-S)(1 - 71/(72 S)) = 4.9465e-03, exact/instanton = 0.9822
L = 16: S = L S_0 = 15.0849; instanton 2w sqrt(L w d^2/pi) e^(-S)(1 - 71/(72 S)) = 3.9870e-06, exact/instanton = 0.9981
```

The slopes climb towards `σ = 2√2/3 = 0.9428`, and the instanton formula matches the exact splitting to 2% at `L = 8` and 0.2% at `L = 16`.

Now let the volume grow. A cubic centimetre of an ordered medium is of order `10²⁴` cubic ångström, so the splitting is of order `e^{−10²⁴}`, and the tunnelling time exceeds the age of the universe beyond any comparison. In infinite volume the vacua `|+v⟩` and `|−v⟩` are exactly degenerate and orthogonal, and no local operator connects them, since that would require flipping the field everywhere at once. Each vacuum carries its own Hilbert space of excitations, and the symmetric superposition, though it exists, is as irrelevant as a cat superposed between Paris and Tokyo. For a continuous symmetry the uniform mode is a quantum rotor around the brim, with levels spaced as `1/(Lv²)`, which collapse into a continuum of degenerate vacua as `L → ∞`. Hidden symmetry is an infinite-volume phenomenon.

#### Exercises

**Exercise 12.6.** Use the instanton formula, with its `√L` prefactor and correction factor, to predict the splitting at `L = 20` from the one at `L = 16`, and check it with the program.

<details><summary>Answer</summary>

`ΔE(20) = ΔE(16) e^{−4σ} √(20/16) (1 − 71/(72·20σ))/(1 − 71/(72·16σ)) = 1.039 × 10⁻⁷`. The program computes `1.042 × 10⁻⁷`, 0.3% higher, the size of the next correction.

</details>

**Exercise 12.7.** A student argues that the vacuum cannot sit at one point of the brim, because the ground state of a rotation-invariant Hamiltonian is rotation-invariant. Where is the argument right, and where does it fail?

<details><summary>Answer</summary>

It is right in any finite box, where the exact ground state is the symmetric rotor state. It fails in infinite volume, where the cost of picking a direction (the rotor spacing `∝ 1/(Lv²)`) goes to zero and states built on different vacua are orthogonal and unconnected by local operators. Then an arbitrarily small perturbation, such as a stray field, selects a direction, which persists after the perturbation is removed.

</details>

## 12.2 Goldstone's Theorem

The O(N) model had `N − 1` massless modes because its vacua formed an `(N − 1)`-dimensional sphere. Goldstone's theorem says this is general: every continuous global symmetry that the vacuum does not share produces massless particles, and group theory alone fixes their number. This sub chapter proves the theorem at tree level and counts Goldstone bosons in nature.

### 12.2.1 The Theorem at Tree Level

At tree level, meaning in the classical theory whose quadratic terms define the particles, the proof is two lines of calculus.

#### Differentiating the Invariance Twice

Let the real fields `φ_i` transform as `δφ_i = θ^a T^a_{ij} φ_j` under a group generated by real matrices `T^a`; for O(N) these are the `N(N − 1)/2` antisymmetric matrices that rotate one plane of field space. Invariance of `V` means, to first order in `θ`,

    (∂V/∂φ_i) T^a_{ij} φ_j = 0     for every φ and every a.

This is an identity in `φ`, so it can be differentiated with respect to `φ_k`:

    (∂²V/∂φ_k∂φ_i) T^a_{ij} φ_j + (∂V/∂φ_i) T^a_{ik} = 0.

At the minimum `φ₀` the gradient vanishes, and what remains is

    M²_{ki} T^a_{ij} φ₀_j = 0.

For every generator, `T^aφ₀` is a zero-eigenvalue eigenvector of the mass matrix. If `T^aφ₀ = 0` the statement is empty; if `T^aφ₀ ≠ 0` the generator moves the vacuum, and the direction it moves it in is a massless mode. Since the symmetry maps minima to minima, that direction runs along the valley floor. The proof turns the picture of the hat into an equation.

**Example 12.9** (Generators acting on the O(3) vacuum). The program takes the numerical `N = 3` vacuum from seed 3, which points in no special direction, applies the generators `T_12`, `T_13`, `T_23` of rotations in the coordinate planes, and multiplies by the finite-difference Hessian:

```text
--- Example 12.9: Generators acting on the O(3) vacuum
numerical vacuum (seed 3): (+1.750751, -2.192313, +0.358656)
  T_12 phi_0 = (+2.192313, +1.750751, +0.000000)   |M^2 T phi_0| < 1e-6: True
  T_13 phi_0 = (-0.358656, +0.000000, +1.750751)   |M^2 T phi_0| < 1e-6: True
  T_23 phi_0 = (+0.000000, -0.358656, -2.192313)   |M^2 T phi_0| < 1e-6: True
rank of {T phi_0} = 2; unbroken combination +0.1268 T_12 +0.7751 T_13 +0.6190 T_23 = rotation about (+0.6190, -0.7751, +0.1268) = phi_0/|phi_0|
```

All three generators move this vacuum and all three images are annihilated by `M²`, but they span only the tangent plane of the sphere. The combination that gives zero is the rotation about the axis through `φ₀`, which leaves `φ₀` alone. So there are two Goldstone modes, and the unbroken symmetry is the O(2) of rotations about the vacuum direction.

#### Counting Broken Generators

Let `G` be the symmetry group of the Lagrangian and `H` the subgroup leaving `φ₀` unchanged, the *unbroken subgroup*. The map `T ↦ Tφ₀` sends the `dim G`-dimensional space of generators into field space; its kernel is the space of generators of `H`. By rank–nullity, the image has dimension

    number of Goldstone bosons = dim G − dim H.

Generators outside `H` are *broken*. For O(N) with the vacuum along one axis, `H` is O(N − 1), and

    N(N − 1)/2 − (N − 1)(N − 2)/2 = N − 1.

The points the symmetry can carry the vacuum to form the *vacuum manifold* `G/H`, of dimension `dim G − dim H`; the Goldstone fields are coordinates on it. For O(N) it is the sphere `S^{N−1}`.

**Example 12.10** (dim G − dim H for O(N)). For `N = 2` to 6 the program counts in three independent ways: group dimensions, the rank of the vectors `T^aφ₀`, and the zero eigenvalues of the Hessian:

```text
--- Example 12.10: dim G - dim H for O(N)
  N   dim O(N)  dim O(N-1)  broken   rank{T phi_0}   Hessian zeros
  2      1          0         1           1               1
  3      3          1         2           2               2
  4      6          3         3           3               3
  5     10          6         4           4               4
  6     15         10         5           5               5
```

Group theory, linear algebra and calculus agree in every row. The number of generators grows like `N²/2`, but only `N − 1` are broken, because most rotations of a large field space do not touch the vacuum direction.

#### Rolling Around the Brim

A massless field obeys `□π = 0`, so its quanta have `ω = |k|`, with energy going to zero at long wavelength. Physically, a Goldstone excitation of wavelength `ℓ` is a slow twist of the vacuum direction across space. Locally the field sits in a vacuum, just a rotated one, and the only cost is the gradient energy, which falls as `1/ℓ²`. A radial excitation lifts the field off the brim wherever it is present and costs at least `m_σ`. The marble rolling around the brim needs no force to keep rolling; a field whose direction varies slowly needs no potential energy to hold the variation.

**Example 12.11** (A twist around the brim costs only gradient energy). On a ring of `n` sites with unit spacing, `φ_j = v(cos 2πj/n, sin 2πj/n)` turns once around the brim. Its energy is `½Σ_j|φ_{j+1} − φ_j|² = 2nv² sin²(π/n) → 2π²v²/n`:

```text
--- Example 12.11: A twist around the brim costs only gradient energy
ring of n sites, a = 1, phi_j = v (cos 2 pi j/n, sin 2 pi j/n): potential energy 0, gradient energy E
  n = 10: E = 15.278640   n E = 152.7864   potential 0.0e+00
  n = 20: E = 7.830957   n E = 156.6191   potential 0.0e+00
  n = 40: E = 3.939731   n E = 157.5892   potential 0.0e+00
  n = 80: E = 1.972906   n E = 157.8325   potential 0.0e+00
n E -> 2 pi^2 v^2 = 157.9137
```

The potential energy is exactly zero and the gradient energy halves each time the ring doubles: in an infinite system a twist is free. That is a massless mode seen in real space.

#### Exercises

**Exercise 12.8.** A complex triplet with a potential depending only on `|φ|² = φ†φ` is invariant under U(3). How many Goldstone bosons appear when it gets a vev? Count in two ways.

<details><summary>Answer</summary>

U(3) has 9 generators; a vacuum `(0, 0, v)` is left alone by the U(2) of the first two components, with 4. So `9 − 4 = 5`. As a real 6-vector the potential is O(6)-invariant, broken to O(5): `6 − 1 = 5` again, and `qft.mexican_hat_spectrum(6)` has five zero eigenvalues. Different groups, same vacuum manifold, the five-sphere.

</details>

**Exercise 12.9.** Show that a twist winding `w` times around the brim costs `w²` times the energy of a single twist on a large ring. Why can it not unwind while staying on the brim?

<details><summary>Answer</summary>

The phase gradient is `w` times larger and the energy quadratic in it: `E ≈ 2π²v²w²/n`. On 80 sites the program finds ratios 3.994 and 8.963 for `w = 2, 3`. The winding number is an integer, so a continuous deformation on the circle cannot change it; to unwind, the field must cross `|φ| = 0` and pay for the hump. This topological protection gives the vortices of superfluids and superconductors.

</details>

### 12.2.2 Goldstone Bosons in Nature

No exactly massless spin-0 elementary particle has been seen. Goldstone's theorem nevertheless explains the lightest hadrons and many collective excitations, through explicit breaking: a small non-symmetric term tilts the hat, and the Goldstones become light rather than massless.

#### Pions and the Tilted Hat

QCD with massless `u` and `d` quarks is symmetric under separate SU(2) rotations of left- and right-handed quarks, `SU(2)_L × SU(2)_R`, the *chiral symmetry*. A quark–antiquark condensate hides it, leaving isospin SU(2). `SU(2) × SU(2)` is locally O(4) with 6 generators, isospin is O(3) with 3, and `6 − 3 = 3` Goldstones appear: the pions. The O(4) model with fields `σ` and `π_a` is the *linear sigma model* of Gell-Mann and Lévy, an early model of exactly this.

Pions are not massless, but at about 140 MeV they are far lighter than the nucleon at 938 MeV, because the small quark masses break chiral symmetry slightly. In the sigma model this is a linear term `−εφ_4` that tilts the hat. The minimum moves onto the `φ_4` axis at `v` solving `dV/dr = ε`, that is `λv³ − μ²v = ε`. For a function of `r` alone, the curvature perpendicular to `φ` is `(1/r)dV/dr`, since a sideways step `δ` changes `r` by `δ²/(2r)`; the linear tilt adds no curvature. So the three angular modes get

    m_π² = ε/v,

proportional to the symmetry breaking: the tree-level form of the Gell-Mann–Oakes–Renner relation, in which `m_π²` is proportional to the quark masses. These are *pseudo-Goldstone bosons*.

**Example 12.12** (A tilted hat: pseudo-Goldstone bosons). The program adds `−εφ_4` with `ε = 0.1` to the O(4) potential, minimizes and diagonalizes:

```text
--- Example 12.12: A tilted hat: pseudo-Goldstone bosons
O(4), mu = 2.0, lambda = 0.5, tilt -eps phi_4 with eps = 0.1
vacuum (0, 0, 0, 2.840845) (first three below 1e-6: True); root of lambda v^3 - mu^2 v = eps: 2.840845
m^2: 0.035201, 0.035201, 0.035201 (eps/v = 0.035201); 8.105602 (3 lambda v^2 - mu^2 = 8.105602)
```

The tilt now selects the vacuum. The three pions have `m² = ε/v = 0.0352`, against `8.1` for the radial mode, a ratio of 0.0043 that measures how far from symmetric the hat is.

#### Counting with Complex Fields

A complex doublet `Φ = (Φ₁, Φ₂)` with a potential depending only on `Φ†Φ` is invariant under U(2), with the SU(2) generators `T_a = σ_a/2` (the Pauli matrices of the quantum mechanics book, §8.1.2) and the U(1) generator written `Y = ½·1`. Take `Φ₀ = (0, v/√2)` and count, over the real numbers, the directions in which the four generators move it. This is the Standard Model's Higgs field before gauging, and it shows that "unbroken" can mean a combination of generators.

**Example 12.13** (The complex doublet: four generators, three broken). With `v = 1`:

```text
--- Example 12.13: The complex doublet: four generators, three broken
  T_1 Phi_0 = (+0.3536+0.0000i, +0.0000+0.0000i)
  T_2 Phi_0 = (+0.0000-0.3536i, +0.0000+0.0000i)
  T_3 Phi_0 = (+0.0000+0.0000i, -0.3536+0.0000i)
  Y Phi_0 = (+0.0000+0.0000i, +0.3536+0.0000i)
real rank 3: broken generators 3; unbroken combination (+0.0000, +0.0000, +0.7071, +0.7071) ~ T_3 + Y = Q
```

`T₃Φ₀` and `YΦ₀` are equal and opposite, so `Q = T₃ + Y = diag(1, 0)` annihilates the vacuum and the count is `4 − 1 = 3`. As a real 4-vector the doublet is the O(4) model, with `6 − 3 = 3` zero modes, which the program confirms. `Q` will be the electric charge, and the three broken generators will be eaten by `W⁺`, `W⁻` and `Z`.

Condensed matter is full of Goldstones: phonons for the translations hidden by a crystal, magnons for the spin rotations hidden by a magnet, the phase mode of a superfluid. Without Lorentz invariance the counting can change: in a ferromagnet two broken generators pair into one magnon with `ω ∝ k²`, because their commutator is the non-zero magnetization. Two more limits matter. Quantum fluctuations of a Goldstone field diverge logarithmically at long wavelength in one space dimension, so a continuous symmetry cannot be hidden in two spacetime dimensions (Coleman 1973), or at non-zero temperature in two space dimensions (Mermin and Wagner 1966). And if the symmetry is *local*, moving along the brim is a change of gauge, and the would-be Goldstone is no particle at all. That is the next sub chapter.

#### Exercises

**Exercise 12.10.** Repeat Example 12.12 with `ε = 0.4`. By what factor does `m_π²` grow, and why not exactly 4?

<details><summary>Answer</summary>

The cubic gives `v = 2.877160` and the Hessian `m_π² = 0.139026 = ε/v`, a factor 3.9495, because the vev also grows with `ε`. To first order, `v = μ/√λ + ε/(2μ²)` and `m_π² ≈ ε√λ/μ`.

</details>

**Exercise 12.11.** With three light quarks the chiral symmetry is `SU(3)_L × SU(3)_R → SU(3)`. How many Goldstone bosons are there?

<details><summary>Answer</summary>

`8 + 8 − 8 = 8`: the pseudoscalar octet of three pions, four kaons and the `η`. The kaons and `η` are heavier because the strange quark is heavier, so the hat is tilted more in their directions.

</details>

## 12.3 The Higgs Mechanism

Gauge a symmetry, then hide it, and the massless Goldstone boson and the massless gauge boson combine into one massive vector boson. This sub chapter works it out for a complex scalar coupled to electromagnetism, meets the same mathematics in a superconductor, and explains where the Goldstone went.

### 12.3.1 Gauging the U(1)

The complex scalar of [§2.3.3](02-classical-fields.md#233-the-u1-charge-of-the-complex-field) has the global symmetry `φ → e^{iα}φ`, with the particle number as its Noether charge (the current [Chapter 2](02-classical-fields.md#231-symmetries-and-conserved-currents) derives for the rotation `e^{−iα}`; the other sense flips its sign). [§8.1.3](08-photons.md#813-minimal-coupling) showed how to make such a symmetry local: replace derivatives by covariant ones, with a gauge field that absorbs the derivative of the phase.

#### The Abelian Higgs Model

The *Abelian Higgs model* is

    ℒ = (D_μφ)*(D^μφ) − V(φ) − ¼F_{μν}F^{μν},     D_μ = ∂_μ + ieA_μ,     V = −μ²|φ|² + λ|φ|⁴,

invariant under `φ → e^{iα(x)}φ`, `A_μ → A_μ − ∂_μα/e`, because then `D_μφ → e^{iα}D_μφ`. Gauge invariance is the freedom to choose a reference phase independently at each point, with the gauge field as the device that compares phases at neighbouring points, as the vector potential does for a charged particle (the advanced quantum mechanics book, §5.4.2). With `φ = (φ₁ + iφ₂)/√2` the potential is the O(2) hat of [§12.1](#121-hidden-symmetry), so `|φ| = v/√2` at the minimum with `v = μ/√λ`. Parametrize the field by modulus and phase,

    φ(x) = (1/√2)(v + h(x)) e^{iπ(x)/v}.

Then `D_μφ = (e^{iπ/v}/√2)[∂_μh + i(v + h)(∂_μπ/v + eA_μ)]`, and the phase drops out of

    |D_μφ|² = ½(∂_μh)² + ½(v + h)²(∂_μπ/v + eA_μ)².

To quadratic order the second term is `½(∂π)² + evA^μ∂_μπ + ½e²v²A_μA^μ`. The last piece is a mass term `½m_A²A²` with

    m_A = ev,

the middle piece mixes `A` with `π`, and `h` keeps `m_h = √2μ`.

For several gauge fields, `|D_μΦ|²` with `D_μ = ∂_μ − iΣ_a A^a_μX_a` (generators `X_a` including their couplings) contains `Φ₀†X_aX_bΦ₀ A^aA^b`. Only the symmetric part survives the sum, and a real vector's mass term is `½M²_{ab}A^aA^b`, so

    M²_{ab} = Φ₀†{X_a, X_b}Φ₀.

This is `qft.gauge_boson_mass_matrix`. The sign of the coupling (`+ie` in this book's QED, `−ig` in the electroweak theory) drops out, since `M²` is quadratic in the couplings.

**Example 12.14** (The photon mass in the Abelian Higgs model). With `X = e` and `Φ₀ = v/√2`, `M² = 2e²·v²/2 = e²v²`. The program repeats it with the vacuum rephased by `e^{0.9i}`:

```text
--- Example 12.14: The photon mass in the Abelian Higgs model
e = 0.3, v = 5.0: M^2 = Phi_0^+ {e, e} Phi_0 = 2 e^2 v^2/2 -> m_A = 1.500000 (e v = 1.5)
vacuum rephased by e^(0.9 i): m_A = 1.500000
```

The mass is `ev = 1.5` wherever on the brim the vacuum sits: the phase of the vacuum is now a choice of gauge, and a mass is gauge-invariant. The notebook plots `m_A` against `e`: straight lines through the origin.

#### Unitary Gauge and Couplings Proportional to Mass

Choose the gauge transformation `α = −π/v`. It makes `φ = (v + h)/√2` real everywhere and shifts the gauge field to `A′_μ = A_μ + ∂_μπ/(ev)`. In this *unitary gauge*

    ℒ = ½(∂h)² − V(h) − ¼F′_{μν}F′^{μν} + ½e²(v + h)² A′_μA′^μ.

The field `π` has vanished. It was only the local phase of `φ`, which a gauge transformation sets to zero everywhere, and through `A′ = A + ∂π/(ev)` it now lives inside the massive vector. The gauge boson has *eaten* the Goldstone. Counting degrees of freedom: a complex scalar (2) and a massless photon (2) before, a real scalar (1) and a massive vector (3) after.

The unitary-gauge Lagrangian also fixes every interaction of `h`. Expanding `½e²(v + h)²A′²` and `V(h) = λv²h² + λvh³ + ¼λh⁴ + const`:

    hAA:  e²v = m_A²/v,     hhAA:  ½e² = m_A²/(2v²),     h³:  λv = m_h²/(2v),     h⁴:  ¼λ = m_h²/(8v²).

At fixed `v`, every coupling of the Higgs boson is proportional to a mass squared. That is how the boson discovered at CERN in 2012 was identified: it couples to each particle in proportion to its mass (for fermions, the mass itself).

**Example 12.15** (Couplings proportional to masses). The program fits a quartic to the potential along the radial direction and differentiates `m_A²(v + h)` from the mass matrix, for `μ = 2`, `λ = 0.5`, `e = 0.3`:

```text
--- Example 12.15: Couplings proportional to masses
V(v + h) - V(v) = 4.000000 h^2 + 1.414214 h^3 + 0.125000 h^4   (v = 2 sqrt2, m_h^2 = 8.0)
   m_h^2/2 = 4.000000,  m_h^2/(2v) = 1.414214,  m_h^2/(8v^2) = 0.125000
e = 0.3: (1/2) m_A^2(v + h) A^2 = (1/2) m_A^2 A^2 + 0.254558 h A^2 + 0.045000 h^2 A^2;  m_A^2/v = 0.254558, m_A^2/(2v^2) = 0.045000
```

The fitted coefficients reproduce the table. The Higgs self-couplings are not new parameters: once `m_h` and `v` are known, they are predicted, and measuring the `h³` coupling through Higgs pair production tests the shape of the potential.

A popular analogy, used in 1993 to explain the mechanism to a British science minister, pictures the Higgs field as a crowd at a party that clusters around a celebrity and slows her down. It conveys one true thing: mass comes from interacting with something that fills space, more interaction meaning more mass. Its limits are as important. A crowd exerts *friction* and brings a moving body to rest; the Higgs vacuum gives *inertia*, resistance to acceleration, with no drag, and a massive particle coasts forever. A crowd has a rest frame; the Higgs vacuum is Lorentz-invariant. The analogy says nothing about the new longitudinal polarization. And the Higgs field gives masses to elementary particles, not to everyday matter: about 99% of a proton's mass is QCD field energy. The superconductor of the next section, with the same mathematics, is the better picture.

#### Exercises

**Exercise 12.12.** Show that in the polar parametrization the gauge transformation is `h → h`, `π → π + vα`, and hence that `A + ∂π/(ev)` is gauge-invariant.

<details><summary>Answer</summary>

Multiplying `φ = (v + h)e^{iπ/v}/√2` by `e^{iα}` changes the phase to `π/v + α`. Then `A + ∂π/(ev) → A − ∂α/e + ∂π/(ev) + ∂α/e`. The massive vector of unitary gauge is the gauge-invariant combination of the original fields.

</details>

**Exercise 12.13.** Find the `hhAA` coupling for `e = 0.3`, and show that it depends on `e` alone.

<details><summary>Answer</summary>

From `½e²(v + h)²A²` the `h²A²` coefficient is `½e² = 0.045`, as Example 12.15 found. It comes from the seagull term `e²|φ|²A²` of scalar electrodynamics with `|φ|² = (v + h)²/2`, and contains no `v` or `λ`.

</details>

### 12.3.2 The Superconductor

The Higgs mechanism was first understood, under another name, in superconductors, which expel magnetic fields (the Meissner effect). In relativistic language the photon inside a superconductor has a mass.

#### The Meissner Effect as a Photon Mass

Electrons bind into Cooper pairs of charge `2e`, which condense into one macroscopic state with a complex order parameter and a Mexican-hat free energy. This Ginzburg–Landau theory is the static, non-relativistic Abelian Higgs model with `2e` for `e`. Varying `−¼F² + ½m_A²A²` gives the Proca equation `∂_μF^{μν} + m_A²A^ν = 0`, whose static spatial part is

    ∇ × B = −m_A² A,

Ampère's law with the supercurrent `J = −m_A²A`: London's equation. Taking the curl and using `∇ · B = 0`,

    ∇²B = m_A² B,

so a field at the surface of a superconductor filling `x > 0` decays as `e^{−m_A x}`. The *London penetration depth* is the inverse photon mass, `λ_L = 1/m_A` (`ħ/(m_A c)` in ordinary units), just as the Yukawa potential of a massive particle falls off over its Compton wavelength ([§1.1.2](01-why-fields.md#112-compton-wavelengths-and-cross-sections)). Magnetic fields in a superconductor are short-ranged for the same reason the weak force is.

**Example 12.16** (The penetration depth is the inverse photon mass). The program solves `−B″ + m_A²B = 0` on `[0, 12]` with `B(0) = 1`, `B(12) = 0`, using `qft.fd_hamiltonian` with mass `½` so that its kinetic term is `−d²/dx²`, and converts two penetration depths with `ħc = 197.327 MeV fm`:

```text
--- Example 12.16: The penetration depth is the inverse photon mass
static field in the condensate, -B'' + m_A^2 B = 0 with m_A = 1.5: B(1/m_A) = 0.36788 (e^-1 = 0.36788), decay length 0.66667 (1/m_A = 0.66667)
lambda_L = 50 nm  ->  m_A c^2 = hbar c/lambda_L = 3.9465 eV
lambda_L = 100 nm  ->  m_A c^2 = hbar c/lambda_L = 1.9733 eV
```

The field falls by `e` at `x = 1/m_A`. Real penetration depths of tens to hundreds of nanometres mean a photon of a few electronvolts, about `5 × 10⁻¹¹` of the `W` mass, but a mass from the same mechanism.

#### Coherence Length and the Two Types

The Higgs mode has its own length: a disturbance of the condensate's modulus heals over `1/m_h`. Ginzburg–Landau theory defines the *coherence length* `ξ` by `m_h = √2/ξ`, and the Ginzburg–Landau parameter is

    κ = λ_L/ξ = m_h/(√2 m_A) = √λ/e,

using `m_h = √(2λ)v` and `m_A = ev`. At a wall between a normal region (field in, condensate destroyed) and a superconducting one, the condensate recovers over `ξ`, costing condensation energy, while the field is expelled over `λ_L`, gaining magnetic energy. If `ξ` is longer (small `κ`), walls cost energy and the field is expelled completely until superconductivity fails at once: *type I*. If `λ_L` is longer, walls have negative energy and the field enters as a lattice of flux tubes, each carrying one flux quantum, as Abrikosov showed: *type II*. The boundary is `κ = 1/√2`, that is `m_h = m_A`. A superconductor is type II when its Higgs is heavier than its photon.

**Example 12.17** (Type I or type II?). With `μ = 1`, the program takes `v` and `m_h` from the O(2) Hessian and `m_A` from the mass matrix:

```text
--- Example 12.17: Type I or type II?
  e     lambda   m_A = e v    m_h = sqrt(2 lambda) v   kappa = m_h/(sqrt2 m_A)   type
  0.5   0.1      1.5811       1.4142                  0.6325                   I
  0.2   0.5      0.2828       1.4142                  3.5355                   II
```

`m_h = √2μ` in both rows, since `v` adjusts to `λ`. The first set has a photon slightly heavier than the Higgs, `κ = 0.63`: type I. The second has a light photon, `κ = 3.5`: type II, the kind used in the magnets of MRI scanners and accelerators, because flux tubes survive to high fields.

#### Exercises

**Exercise 12.14.** In the Abelian Higgs model with `e = 0.3` and `λ = 0.1`, find `m_A/m_h`. Which type of superconductor is this?

<details><summary>Answer</summary>

`m_A/m_h = ev/(√(2λ)v) = e/√(2λ) = 0.6708`. The Higgs is heavier than the photon, `κ = √λ/e = 1.0541 > 1/√2`: type II. The coherence length `√2/m_h` is shorter than the penetration depth `1/m_A`, so flux tubes with small cores are cheap. The program gets both numbers from the mass matrix and the Hessian.

</details>

**Exercise 12.15.** What photon mass corresponds to a penetration depth of 100 nm, and what depth to a photon mass of 1 eV?

<details><summary>Answer</summary>

With `ħc = 197.327 eV nm`: `m_A = 1.9733 eV` for 100 nm, and `λ_L = 197.3 nm` for 1 eV.

</details>

### 12.3.3 Where It Fails: The Goldstones Are Eaten

Goldstone's theorem seemed to promise a massless scalar for every broken generator, and the Abelian Higgs model has none. The proof of [§12.2.1](#1221-the-theorem-at-tree-level) assumed a global symmetry. A local symmetry makes the would-be Goldstone a gauge artefact, and its degree of freedom reappears as the longitudinal polarization of the massive vector.

#### Where the Goldstone Went

A massless photon has two transverse polarizations ([§8.1.2](08-photons.md#812-gauge-invariance-and-degrees-of-freedom)); a massive vector has three, the three directions of space in its rest frame. For `k = (E, 0, 0, |k|)` with `E² = |k|² + m²`, the third is the *longitudinal* polarization

    ε_L = (|k|, 0, 0, E)/m,

fixed by `k·ε_L = 0` (the Lorenz condition, which follows from the Proca equation) and `ε_L·ε_L = −1`. Together the three satisfy `Σ_λ ε_λ^μ ε_λ^{ν*} = −g^{μν} + k^μk^ν/m²`. At high energy

    ε_L^μ = k^μ/m + O(m/E),

and the leading term is a pure gradient, `∂^μ(…)/m` in position space, exactly the form of the eaten Goldstone in `A′ = A + ∂π/(ev)`. Far above `m`, the longitudinal vector behaves like the Goldstone it ate. This is the *Goldstone boson equivalence theorem*: amplitudes with longitudinal `W` or `Z` bosons at high energy equal those with the corresponding Goldstone scalars, up to corrections of order `m/E`.

**Example 12.18** (Polarizations of a massive vector). For `m = 1.5` the program checks `ε_L` with `qft.minkowski_dot`, its approach to `k/m`, the completeness relation, and the projector `δ^μ_ν − k^μk_ν/m²`:

```text
--- Example 12.18: Polarizations of a massive vector
|k| =     2: k.eps_L = 0, eps_L.eps_L = -1.000000, eps_L^0 = 1.3333, eps_L - k/m = -0.333333(1,0,0,-1)  [-m/(E+|k|) = -0.333333]
|k| =    20: k.eps_L = 0, eps_L.eps_L = -1.000000, eps_L^0 = 13.3333, eps_L - k/m = -0.037447(1,0,0,-1)  [-m/(E+|k|) = -0.037447]
|k| =   200: k.eps_L = 0, eps_L.eps_L = -1.000000, eps_L^0 = 133.3333, eps_L - k/m = -0.003750(1,0,0,-1)  [-m/(E+|k|) = -0.003750]
sum over 3 polarizations = -g + k k/m^2: True; eigenvalues of delta^mu_nu - k^mu k_nu/m^2: 0, 1, 1, 1
```

`ε_L − k/m` is exactly `−m/(E + |k|)(1, 0, 0, −1)`, shrinking like `m/(2E)` while `ε_L` grows like `|k|/m`. The projector has three unit eigenvalues: three physical polarizations.

#### R_ξ Gauges and Unphysical Goldstones

Unitary gauge makes the particle content plain, but its propagator `−i(g_{μν} − k_μk_ν/m_A²)/(k² − m_A²)` does not fall at large `k`, which makes loops hard to control. 't Hooft's `R_ξ` gauges add instead

    ℒ_gf = −(1/2ξ)(∂_μA^μ − ξ ev π)².

At `v = 0` this is the gauge-fixing term of [§8.3.1](08-photons.md#831-feynman-gauge-and-states-of-negative-norm), with the same `ξ`. The cross term `evπ∂_μA^μ` equals `−evA^μ∂_μπ` up to a total derivative and cancels the mixing exactly; the last term gives the would-be Goldstone a mass `m_π² = ξm_A²`. The vector propagator becomes

    −i/(k² − m_A²) · [g_{μν} − (1 − ξ)k_μk_ν/(k² − ξm_A²)],

which falls like `1/k²` for finite `ξ` and reduces at `m_A = 0` to the photon propagator of [§8.3.3](08-photons.md#833-the-photon-propagator). Partial fractions separate its poles:

    [g − (1 − ξ)kk/(k² − ξm²)]/(k² − m²) = (g − kk/m²)/(k² − m²) + (kk/m²)/(k² − ξm²).

The first term is the unitary-gauge propagator with the physical pole. The second has a pole at the gauge-dependent mass `√ξ m_A`, shared by the Goldstone, and in physical amplitudes these unphysical poles cancel (together, in general, with the ghosts of a second course in quantum field theory). Landau gauge `ξ = 0` has a massless Goldstone, as Goldstone's theorem says; Feynman–'t Hooft gauge `ξ = 1` gives everything the mass `m_A`; unitary gauge `ξ → ∞` removes the Goldstone.

**Example 12.19** (The R_ξ propagator: a physical pole and a gauge pole). Both sides of the identity as `4 × 4` matrices at a random off-shell momentum:

```text
--- Example 12.19: The R_xi propagator: a physical pole and a gauge pole
m_A = 1.5, off-shell k^2 = -7.802917
  xi = 0: Goldstone and gauge pole at k^2 = xi m_A^2 = 0.0000 (mass 0.0000); R_xi = unitary + pole term to 1e-12: True
  xi = 1: Goldstone and gauge pole at k^2 = xi m_A^2 = 2.2500 (mass 1.5000); R_xi = unitary + pole term to 1e-12: True
  xi = 3: Goldstone and gauge pole at k^2 = xi m_A^2 = 6.7500 (mass 2.5981); R_xi = unitary + pole term to 1e-12: True
```

A "mass" that takes any value we choose is not a particle's. Behind this lies Elitzur's theorem (Elitzur 1975): a local symmetry cannot be spontaneously broken, and `⟨φ⟩` vanishes unless a gauge is fixed. The vev is a statement about a gauge-fixed description; what is physical are gauge-invariant quantities such as the masses and `⟨φ†φ⟩`. "Higgs mechanism" is the honest name.

#### Exercises

**Exercise 12.16.** Show that the cross term of `ℒ_gf` cancels the `A`–`π` mixing, and find the mass of `π` in Feynman–'t Hooft gauge for `e = 0.3`, `v = 5`.

<details><summary>Answer</summary>

`−(1/2ξ)(∂·A − ξevπ)² = −(1/2ξ)(∂·A)² + evπ∂_μA^μ − ½ξe²v²π²`, and `evπ∂_μA^μ = ∂_μ(evπA^μ) − evA^μ∂_μπ`. The total derivative drops out and `−evA^μ∂_μπ` cancels the `+evA^μ∂_μπ` of `|D_μφ|²`. For `ξ = 1`, `m_π = m_A = 1.5`, as in Example 12.19.

</details>

**Exercise 12.17.** A longitudinal `W` has energy 1 TeV. How large are the components of `ε_L`, and why does a theory of massive vectors without a Higgs boson fail at high energy?

<details><summary>Answer</summary>

`E/m_W = 1000/80.377 = 12.44`. Four factors of `ε_L` make longitudinal `WW` scattering grow naively like `(E/m_W)⁴`; gauge cancellations leave `(E/m_W)²`, about 155. Without the Higgs that growth violates the unitarity bound near a TeV; Higgs exchange cancels it, which is why a Higgs boson, or something like it, had to appear below about a TeV.

</details>

## 12.4 Electroweak Symmetry Breaking at Tree Level

The weak and electromagnetic interactions form one gauge theory with group `SU(2)_L × U(1)_Y`, hidden by a Higgs doublet: Glashow's gauge group, completed with the Higgs mechanism by Weinberg (1967) and Salam. It is the Abelian Higgs model with four gauge fields. Three eat the three Goldstones of Example 12.13; the fourth, coupled to the unbroken charge `Q`, stays massless and is the photon.

### 12.4.1 The Higgs Doublet and Its Mass Matrix

#### Generators and the Mass Matrix

Three generators belong to SU(2); on a doublet they are `T_a = σ_a/2`, with `[T_a, T_b] = iε_{abc}T_c`, gauge fields `W^a_μ` and coupling `g`. The fourth is the *hypercharge* `Y`, a number for each multiplet, with gauge field `B_μ` and coupling `g′`. The `L` records that the SU(2) acts only on left-handed fermions; for the scalars it plays no role. The Higgs field is a complex doublet with `Y = ½`,

    D_μΦ = (∂_μ − igW^a_μ σ_a/2 − ig′Y B_μ)Φ,     V = −μ²Φ†Φ + λ(Φ†Φ)²,

so the generators with their couplings are `X_a = gσ_a/2` and `X_4 = g′/2 · 1`, which `qft.electroweak_tree_level` builds from the core's Pauli matrices:

```python
gens = [g * s / 2 for s in PAULI] + [gp * 0.5 * SIGMA_0]          # hypercharge Y = ½
```

The vacuum is `Φ₀ = (0, v/√2)` (`qft.higgs_doublet_vacuum(v)`); any other doublet of the same length is a gauge rotation of it. The mass matrix `M²_{ab} = Φ₀†{X_a, X_b}Φ₀` follows by hand:

- `a, b ≤ 3`: `{σ_a, σ_b} = 2δ_ab`, so `M²_{ab} = (g²/2)δ_ab Φ₀†Φ₀ = g²v²/4 δ_ab`;
- `a ≤ 3, b = 4`: `{X_a, X_4} = gg′σ_a/2` and `Φ₀†σ_aΦ₀ = (v²/2)(σ_a)_{22}`, which is −1 for `σ₃` and 0 otherwise, so `M²_{34} = −gg′v²/4`;
- `a = b = 4`: `M²_{44} = g′²v²/4`.

In the basis `(W¹, W², W³, B)`,

    M² = (v²/4) ×  | g²   0    0     0    |
                   | 0    g²   0     0    |
                   | 0    0    g²   −gg′  |
                   | 0    0   −gg′   g′²  |

The `(W³, B)` block is `(v²/4)uuᵀ` with `u = (g, −g′)`, a rank-one matrix: its eigenvalues are 0 and `(g² + g′²)v²/4`.

**Example 12.20** (The mass matrix against its closed form). `qft.gauge_boson_mass_matrix(ew["generators"], qft.higgs_doublet_vacuum(v))`, with the inputs of [§12.4.3](#1243-numbers-from-three-inputs):

```text
--- Example 12.20: The mass matrix against its closed form
M^2 (GeV^2), rows and columns (W1, W2, W3, B):
     6393.53       0.00       0.00       0.00
        0.00    6393.53       0.00       0.00
        0.00       0.00    6393.53   -3505.15
        0.00       0.00   -3505.15    1921.64
closed form v^2/4 [g^2, g^2, (g^2, -g g'; -g g', g'^2)]: g^2 v^2/4 = 6393.53, -g g' v^2/4 = -3505.15, g'^2 v^2/4 = 1921.64
```

The matrix agrees entry by entry with the hand computation, and its `(W³, B)` block is singular. The off-diagonal element mixes `W³` with `B`, so neither is a mass eigenstate.

#### The Mass Eigenstates

The charged bosons `W^±_μ = (W¹_μ ∓ iW²_μ)/√2` have `m_W = gv/2`. The `(W³, B)` block is diagonalized by a rotation through the *weak mixing angle* `θ_W`:

    Z_μ = cos θ_W W³_μ − sin θ_W B_μ,     m_Z = √(g² + g′²) v/2,
    A_μ = sin θ_W W³_μ + cos θ_W B_μ,     m_A = 0,      tan θ_W = g′/g,

since the massless vector is orthogonal to `u = (g, −g′)`, that is, along `(g′, g)`. Compactly, `m_W = m_Z cos θ_W`.

**Example 12.21** (W, Z and the photon). Diagonalizing with `numpy.linalg.eigh`:

```text
--- Example 12.21: W, Z and the photon
inputs alpha(M_Z) = 1/128.9, G_F = 1.1663787e-05 GeV^-2, M_Z = 91.1876 GeV
v = 246.2197 GeV, sin^2 theta_W = 0.2311, g = 0.6495, g' = 0.3561
masses: 0.0000, 79.9596, 79.9596, 91.1876 GeV
photon = 0.4807 W3 + 0.8769 B;  Z = 0.8769 W3 -0.4807 B;  sin theta_W = 0.4807, cos theta_W = 0.8769
```

One massless photon, two `W`s at `gv/2 = 79.96 GeV`, and a `Z` at 91.1876 GeV, the input `M_Z` returned unchanged. That checks the whole chain: inputs to couplings by formula, couplings to generators, generators to a matrix, and an eigenvalue back to `M_Z`. The eigenvectors are the rotation by `θ_W`.

#### Exercises

**Exercise 12.18.** The module's generators include the couplings. Divide them out and check the su(2) algebra, the commutation of `Y` with SU(2), and the normalization `Tr T_aT_b = δ_ab/2`. Why does that normalization matter?

<details><summary>Answer</summary>

`T_a = X_a/g` satisfy `[T₁, T₂] = iT₃` and cyclic, `Y = X_4/g′ = ½·1` commutes with all of them, and `Tr T_aT_b = δ_ab/2`; the program confirms each. The normalization defines `g`: rescaling the generators by a factor would rescale `g` inversely, and `m_W = gv/2` assumes this standard choice.

</details>

**Exercise 12.19.** Show that `T_± = T₁ ± iT₂` satisfy `[Q, T_±] = ±T_±` with `Q = T₃ + Y`. Why does this mean that `W^±` carry charge ±1?

<details><summary>Answer</summary>

`Y` commutes with everything, so `[Q, T_±] = [T₃, T₁] ± i[T₃, T₂] = iT₂ ± T₁ = ±T_±`. The charged-current terms are `g(W¹T₁ + W²T₂) = (g/√2)(W⁺T₊ + W⁻T₋)`, and an operator that changes `Q` by one unit must come with a field carrying one unit of charge.

</details>

### 12.4.2 The Weinberg Angle, the Photon and ρ

#### The Unbroken Charge

The doublet vacuum is annihilated by `Q = T₃ + Y = diag(1, 0)` (Example 12.13), so the gauge field coupling to `Q` is massless: its row of `M²` is `Φ₀†{Q, X_b}Φ₀`, and every term contains `QΦ₀ = 0`. Insert `W³ = sin θ_W A + cos θ_W Z` and `B = cos θ_W A − sin θ_W Z` into the neutral part of `D_μ`:

    gW³T₃ + g′BY = A (g sin θ_W T₃ + g′ cos θ_W Y) + Z (g cos θ_W T₃ − g′ sin θ_W Y).

For the photon to couple to `eQ`, equally to `T₃` and `Y`,

    e = g sin θ_W = g′ cos θ_W,

and then the `Z` couples to `(g/cos θ_W)(T₃ − sin²θ_W Q)`. One angle rotates the mass matrix, relates `e` to `g` and `g′`, and sets the `Z` couplings. That web made the theory testable: the angle measured in neutrino scattering must predict `m_W/m_Z`.

**Example 12.22** (The photon couples to Q, the Z to T_3 − sin²θ_W Q). The program builds both generators from the module's `X_3` and `X_4`:

```text
--- Example 12.22: The photon couples to Q, the Z to T_3 - sin^2 theta_W Q
e = sqrt(4 pi alpha) = 0.31223;  g sin theta_W = 0.31223;  g' cos theta_W = 0.31223
sin theta_W X_3 + cos theta_W X_4 = diag(0.31223, 0.00000) = e Q;  |X_A Phi_0| < 1e-12: True
cos theta_W X_3 - sin theta_W X_4 = (g/cos theta_W)(T_3 - sin^2 theta_W Q): True
```

The photon's generator is `e·diag(1, 0)`: the upper component of the doublet has charge +1, the lower one, which holds the vev, is neutral. A vev gives mass only to gauge bosons whose generators move it. If the vacuum carried electric charge, the photon would be massive everywhere, as it is inside a superconductor.

#### ρ = 1 and Custodial Symmetry

The relation `m_W = m_Z cos θ_W` is expressed through

    ρ = m_W²/(m_Z² cos²θ_W),

equal to 1 at tree level for any doublet vacuum. Its origin: with `Φ = (φ₁ + iφ₂, φ₃ + iφ₄)/√2`, `Φ†Φ = ½Σφ_i²`, so the Higgs potential has an O(4) symmetry, larger than the gauged one. O(4) is locally `SU(2)_L × SU(2)_R`, and the vacuum breaks it to the diagonal SU(2), *custodial symmetry*, which rotates `W¹`, `W²`, `W³` into each other and forces equal masses when `g′ = 0`; switching on `g′` mixes `W³` with `B` in just the way that keeps `ρ = 1`. The symmetry is accidental: a doublet's renormalizable potential cannot avoid it.

Other representations break it. For multiplets with isospin `T_i`, hypercharge `Y_i` and vevs `v_i` in their neutral components (`T₃ = −Y_i`), the same computation gives

    ρ = Σ_i [T_i(T_i + 1) − Y_i²] v_i² / (2 Σ_i Y_i² v_i²),

which is 1 for doublets but not in general. Since `ρ` is measured within a fraction of a percent of 1 after loop corrections, most of the electroweak vev must come from doublets.

**Example 12.23** (ρ = 1 for any doublet vacuum, 1/2 for a triplet). Three random complex doublet vacua of length `v/√2`, then a triplet (`T = 1`, built from the spin-1 matrices of the quantum mechanics book, §9.1.3, with `Y = 1`) with its vev in the `T₃ = −1` component:

```text
--- Example 12.23: rho = 1 for any doublet vacuum, 1/2 for a triplet
  random doublet vacuum (-82.3+49.3j, -129.0+66.8j) GeV: masses 0.0000, 79.9596, 79.9596, 91.1876;  rho = 1.00000000
  random doublet vacuum (+162.0-8.9j, -52.3-35.5j) GeV: masses 0.0000, 79.9596, 79.9596, 91.1876;  rho = 1.00000000
  random doublet vacuum (+134.5+5.7j, +85.7+69.6j) GeV: masses 0.0000, 79.9596, 79.9596, 91.1876;  rho = 1.00000000
  triplet T = 1, Y = 1, vacuum in T_3 = -1, u = 50.0: masses 0.0000, 32.4749, 32.4749, 52.3755;  rho = 0.50000000
```

Each random doublet leaves a different combination of generators unbroken, yet the spectrum is always a photon, two `W`s and a `Z` with `ρ = 1`. The triplet also keeps a massless photon, since its neutral component has `Q = 0`, but its `W` is too light: `ρ = (2 − 1)/2 = 1/2`. A Higgs sector made mainly of such triplets is excluded.

#### Exercises

**Exercise 12.20.** Show that `Q = T₃ + Y = diag(1, 0)` annihilates `Φ₀`, and explain why that makes the photon massless.

<details><summary>Answer</summary>

`Φ₀ = (0, v/√2)` has `T₃ = −½`, `Y = ½`, so `QΦ₀ = 0`, exactly also in the program. The photon's row of the mass matrix, `Φ₀†{Q, X_b}Φ₀`, contains `QΦ₀` in every term and vanishes; numerically `|M² A|` is below `10⁻⁹ GeV²`, rounding error on entries of order 6000 GeV².

</details>

**Exercise 12.21.** Evaluate `T₃ − sin²θ_W Q` for `ν_L`, `e_L`, `e_R` (`T₃ = 0`) and `u_L`, with `sin²θ_W = 0.2311`.

<details><summary>Answer</summary>

`ν_L`: `+0.5000`. `e_L`: `−½ + 0.2311 = −0.2689`. `e_R`: `+0.2311`. `u_L`: `½ − (2/3)(0.2311) = +0.3459`. Left- and right-handed electrons couple differently: neutral currents violate parity. The electron's vector coupling `T₃ − 2 sin²θ_W Q = −½ + 2 × 0.2311 = −0.038` nearly cancels, which makes asymmetries at the `Z` pole very sensitive to `sin²θ_W`.

</details>

**Exercise 12.22.** Show with the ρ formula that a multiplet with `T = 3`, `Y = 2` and its vev in `T₃ = −2` also gives `ρ = 1`, and check with `qft.gauge_boson_mass_matrix` and the spin-3 matrices.

<details><summary>Answer</summary>

`[T(T + 1) − Y²]/(2Y²) = (12 − 4)/8 = 1`. With the vev in the neutral `m = −2` component of the `7 × 7` spin-3 representation, the program finds a massless photon and `ρ = 1.00000000`. Such a septet passes this test; the doublet is the simplest representation that does.

</details>

### 12.4.3 Numbers from Three Inputs

The gauge sector has three parameters, `g`, `g′` and `v`, so three measurements fix it and the rest are predictions. The three best-measured inputs are `α` at the `Z` mass, the Fermi constant from the muon lifetime, and `M_Z` from the `Z` line shape at LEP.

#### The Fermi Constant and v

Far below `m_W`, `W` exchange looks like a contact interaction. The charged current couples as `(g/√2)W⁺_μJ^μ + h.c.` with `J^μ ⊃ ν̄γ^μ(1 − γ⁵)e/2`, and at `q² ≪ m_W²` the propagator is `ig_{μν}/m_W²`. Matching to Fermi's `(G_F/√2)[ν̄γ^μ(1 − γ⁵)μ][ēγ_μ(1 − γ⁵)ν]`, the factors `(g/√2)²/m_W² × (½)²` give

    G_F/√2 = g²/(8m_W²),

and with `m_W = gv/2`, `G_F/√2 = 1/(2v²)`:

    v = (√2 G_F)^{−1/2}.

`G_F` is measured through the muon lifetime, `1/τ_μ = G_F²m_μ⁵/(192π³)` at tree level, times corrections for the electron mass and for QED, the latter `1 + (α/2π)(25/4 − π²)` (Kinoshita and Sirlin; Berman).

**Example 12.24** (The Fermi constant, v and the muon lifetime). With `qft.G_FERMI` (CODATA 2022) and the muon mass of `qft.LEPTON_MASSES_GEV`:

```text
--- Example 12.24: The Fermi constant, v and the muon lifetime
G_F = 1.1663787e-05 GeV^-2:  v = (sqrt2 G_F)^(-1/2) = 246.2197 GeV;  g^2/(8 m_W^2) sqrt2 = 1.1663787e-05 GeV^-2
muon: tau = 192 pi^3 hbar/(G_F^2 m_mu^5) = 2.1873 us; with the electron-mass factor 0.999813 and QED factor 0.995796: 2.19699 us; measured 2.19698 us
```

The scale of electroweak symmetry breaking is `v = 246.22 GeV`, and the `W` of Example 12.21 reproduces `G_F` exactly. The tree-level lifetime is 0.44% short; the two corrections bring it to within `10⁻⁵` of the measured 2.19698 μs. That is a consistency check rather than a prediction, since `G_F` is extracted from this lifetime with these corrections; it confirms that `qft.G_FERMI` means what the chapter assumes.

#### Predicting the W Mass

Combine `m_W² = g²v²/4` with `g = e/sin θ_W`, `e² = 4πα` and `v² = 1/(√2G_F)`:

    m_W² = πα/(√2 G_F sin²θ_W).

With `m_Z = m_W/cos θ_W`, `m_Z² sin²θ_W cos²θ_W = πα/(√2G_F)`, so

    sin²2θ_W = 4πα/(√2 G_F M_Z²),

which fixes `θ_W` (the root with `sin²θ_W < ½`) and then `g`, `g′` and `m_W`; `qft.electroweak_tree_level(alpha_mz)` does exactly this. Which `α`? The coupling runs ([§11.3.3](11-running-alpha.md#1133-the-running-coupling)): vacuum polarization screens the charge, so `α` grows from `1/137.036` at long distances to about `1/128.9` at `M_Z`, where the electroweak relations are applied.

**Example 12.25** (Predicting the W mass). Tree level with `α(M_Z) = 1/128.9` and with `α(0)`, against the measured `W` mass, CODATA's ratio `m_W/m_Z = 0.88145` times `M_Z`:

```text
--- Example 12.25: Predicting the W mass
sin^2 2theta_W = 4 pi alpha/(sqrt2 G_F M_Z^2) = 0.7107728
tree level m_W = 79.9596 GeV; measured 0.88145 M_Z = 80.377 GeV (-0.52%)
with alpha(0) = 1/137.036: m_W = 80.94 GeV (+0.70%)
sin^2 theta_W: 0.2311 from the couplings, 1 - m_W^2/m_Z^2 = 0.2230 on shell (CODATA weak mixing angle 0.22305)
```

Three inputs predict `m_W` to half a percent. The low-energy `α` would make it 0.70% high instead, so the running of `α` moves the prediction by 1.2%, more than the whole remaining discrepancy: it is the largest single correction. The corrections also split two definitions of the mixing angle that agree at tree level: 0.2311 from the couplings, and the *on-shell* `1 − m_W²/m_Z² = 0.2230` from the measured masses, which is CODATA's tabulated value. The 3.6% difference is the size of the loop corrections in this observable.

#### The Top Quark's Shadow

Most of the remaining 0.5% comes from a particle that never appears in the final state. Top and bottom quarks have very different masses, so their loops in the `W` and `Z` self-energies break custodial symmetry and shift ρ by Veltman's

    Δρ = 3G_F m_t²/(8√2 π²).

It grows with the top mass instead of decoupling, a rare exception to the rule that heavy particles have small low-energy effects, and it is how LEP data pointed to the top mass before the Tevatron discovered the quark in 1995. In the on-shell form `m_W²(1 − m_W²/M_Z²) = πα/(√2G_F(1 − Δr))`, where `sin²θ_W = 1 − m_W²/M_Z²` moves with `m_W` and is solved together with it, it enters as `Δr ⊃ −(cos²θ_W/sin²θ_W)Δρ`; a negative `Δr` raises `m_W`. (With `sin²θ_W` held at 0.2311, the same `Δr` would lower it, to 78.75 GeV.)

**Example 12.26** (The top quark's contribution to rho). With `m_t = 172.6 GeV`, keeping only this term in `Δr`:

```text
--- Example 12.26: The top quark's contribution to rho
m_t = 172.6 GeV: Delta rho = 3 G_F m_t^2/(8 sqrt2 pi^2) = 0.00934
Delta r = -(cos^2/sin^2) Delta rho = -0.03106  ->  m_W = 80.47 GeV (tree 79.96, measured 80.38)
with sin^2 held at 0.2311 instead: m_W = tree/sqrt(1 - Delta r) = 78.75 GeV (lower)
```

The top quark alone moves the prediction from 0.52% low to about 0.1 GeV high: the right sign and size, with a modest overshoot that the other one-loop terms, including those of the Higgs boson (logarithmic in its mass), take back. A full one-loop calculation agrees with the measured `W` mass within the uncertainties; that test of the electroweak theory at loop level belongs to a second course in quantum field theory.

The Higgs boson was found at the Large Hadron Collider in 2012 with `m_h = 125.2 GeV`, fixing the last parameter, `λ = m_h²/(2v²)`. The degrees of freedom balance: a complex doublet (4) and four massless gauge fields (`4 × 2 = 8`), 12 in all, become one Higgs boson (1), the massive `W⁺`, `W⁻`, `Z` (`3 × 3 = 9`) and the photon (2), again 12. Three doublet fields are now longitudinal polarizations; the fourth is the Higgs boson.

#### Exercises

**Exercise 12.23.** Given `m_h = 125.2 GeV`, find the doublet's `λ` and `μ`, and check them by minimizing the O(4) potential.

<details><summary>Answer</summary>

`m_h² = 2μ² = 2λv²`: `λ = m_h²/(2v²) = G_F m_h²/√2 = 0.1293`, `μ = m_h/√2 = 88.53 GeV`. As a real 4-vector the doublet potential is `−½μ²|φ|² + ¼λ|φ|⁴`; `qft.mexican_hat_minimum(4, μ, λ)` lands on `|φ| = 246.2197 GeV`, and the Hessian with a step of `10⁻²` GeV gives `m_h = 125.2000 GeV`. The small `λ` means a weakly coupled Higgs sector.

</details>

**Exercise 12.24.** Which `1/α`, used in the tree-level relations, would reproduce `m_W = 80.377 GeV`? What does the answer mean?

<details><summary>Answer</summary>

A root finder on `qft.electroweak_tree_level(1/x)["m_w"]` gives `1/α = 132.17`, between `1/α(M_Z) = 128.9` and `1/α(0) = 137.036`. No single `α` is "correct" at tree level: the running of `α` lowers `m_W`, the top loops raise it, and only a full one-loop calculation separates the effects. Tree level is good to about 1% for any reasonable `α`.

</details>

## Further reading

- J. Goldstone, *Field theories with «Superconductor» solutions*, Il Nuovo Cimento, 1961.
- J. Goldstone, A. Salam and S. Weinberg, *Broken Symmetries*, Physical Review, 1962.
- F. Englert and R. Brout, *Broken Symmetry and the Mass of Gauge Vector Mesons*, Physical Review Letters, 1964.
- P. W. Higgs, *Broken Symmetries and the Masses of Gauge Bosons*, Physical Review Letters, 1964.
- N. D. Mermin and H. Wagner, *Absence of Ferromagnetism or Antiferromagnetism in One- or Two-Dimensional Isotropic Heisenberg Models*, Physical Review Letters, 1966.
- S. Weinberg, *A Model of Leptons*, Physical Review Letters, 1967.
- S. Coleman, *There are no Goldstone bosons in two dimensions*, Communications in Mathematical Physics, 1973.
- S. Elitzur, *Impossibility of spontaneously breaking local symmetries*, Physical Review D, 1975.
- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
