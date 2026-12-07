# Chapter 12 — Symmetry Breaking: Goldstone Bosons and the Higgs Mechanism

Every theory in this book so far has had a vacuum as symmetric as its Lagrangian. The free scalar of Chapter 3 has its ground state at `φ = 0`, the Dirac sea of Chapter 7 is invariant under the phase rotations that give charge conservation, and the QED vacuum of Chapter 9 respects every symmetry of QED. Nature is not always so tidy. A bar magnet obeys rotation-invariant laws and still points north. A superconductor obeys gauge-invariant electrodynamics and still expels magnetic fields as if the photon had a mass. And the weak force, carried by bosons that are clearly cousins of the photon, has a range of `ħc/m_W ≈ 2.5 × 10⁻³` fm instead of an infinite one. All three are examples of one idea: the Lagrangian is symmetric, but the state of lowest energy is not. The symmetry is said to be *spontaneously broken*, or, a better phrase, *hidden*.

This chapter works out what a hidden symmetry does to the particle spectrum. Two results organize everything. When a continuous *global* symmetry is hidden, massless particles appear, one for each independent direction in which the symmetry moves the vacuum. This is Goldstone's theorem, and the particles are Goldstone bosons. When the hidden symmetry is a *local* (gauge) symmetry, the would-be Goldstone bosons do not appear at all. They become the third, longitudinal polarization of gauge bosons that have acquired a mass. This is the Higgs mechanism, found in 1964 by Englert and Brout and by Higgs, and it is how the `W` and `Z` bosons of the weak interaction get their masses while the photon stays massless.

After this chapter you will be able to expand any potential about a non-symmetric minimum and read off its masses; count Goldstone bosons from the dimensions of the symmetry groups; derive the photon mass of the Abelian Higgs model and connect it to the Meissner effect of superconductors; build the electroweak gauge-boson mass matrix from the Higgs doublet and recover `m_W`, `m_Z`, the weak mixing angle and the massless photon; and compute the tree-level `W` mass from the three best-measured electroweak inputs, then explain why it misses the measured value by half a percent. The course module `qft.py` does the numerical work: it minimizes the potential with no hint of where the minimum is, diagonalizes the matrix of second derivatives there, and builds the gauge-boson mass matrix from the generators. The chapter's program, `book/examples/ch12.py`, prints and checks every number quoted below, and the notebook `notebooks/ch12-symmetry-breaking.ipynb` draws the figures described in words.

The chapter closes the book. It uses the Lagrangians and Noether currents of Chapter 2, the gauge field and its polarizations from Chapter 8, and the running coupling of Chapter 11, which turns out to be the largest single correction to the tree-level `W` mass. Units are natural, `ħ = c = 1`, with masses in GeV for the electroweak numbers and in units of the parameter `μ` for the toy models; the metric is `(+, −, −, −)`. No traces of γ-matrices occur, so no `γ⁵` convention is needed here. The quantum version of the story, in which loops correct the shape of the potential, is the subject of a second course in quantum field theory.

## 12.1 Hidden Symmetry

The first sub chapter studies the simplest theory with a hidden symmetry: `N` real scalar fields with a potential shaped like a Mexican hat. It locates the vacua, expands the fields about one of them, and asks why an infinite system settles into one vacuum while a finite one does not.

### 12.1.1 Symmetric Laws, Asymmetric Ground States

A symmetry of the Lagrangian guarantees that the set of solutions is symmetric. It does not guarantee that each solution is. This section makes the distinction concrete with the O(N) model.

#### What "Spontaneously Broken" Means

Balance a pencil on its tip. The law of gravity has no preferred horizontal direction, and the balanced pencil respects that: it looks the same from every side. But the balanced position is a maximum of the potential energy, and the slightest disturbance topples the pencil in some direction. Afterwards the pencil lies along one particular line. Nothing in the law picked that line. The symmetry is still there, in the statement that every direction was equally likely and that a rotated pencil would be an equally good final state, but the state we find is not symmetric.

A field theory does the same thing with its vacuum, the state of lowest energy. Take `N` real scalar fields collected in a vector `φ = (φ₁, …, φ_N)` and the Lagrangian density

    ℒ = ½ ∂_μφ·∂^μφ − V(φ),     V(φ) = −½μ²φ·φ + ¼λ(φ·φ)²,

with `μ² > 0` and `λ > 0`. The dot is the Euclidean product in field space, `φ·φ = Σ_i φ_i²`. Both terms are unchanged by any rotation `φ → Rφ` with `R` an orthogonal `N × N` matrix (`RᵀR = 1`), because a rotation preserves lengths. The group of such matrices is called O(N), and the theory is the *O(N) model*. In Chapter 2 the same kind of invariance gave Noether currents; here it constrains the shape of `V`, which can depend only on the length `|φ|`.

The unusual feature is the sign of the quadratic term. With `+½m²φ·φ` the potential would be a bowl with its bottom at `φ = 0`, the mass term of a free field. With `−½μ²φ·φ` the origin is a local *maximum*, like the pencil's tip. Far from the origin the quartic term wins and the potential rises again. The minimum lies in between.

A *spontaneously broken symmetry* is a symmetry of the Lagrangian (and so of the equations of motion and of the Hamiltonian) that is not a symmetry of the ground state. Two warnings about the words. Nothing breaks: the theory is exactly as symmetric as before, and every prediction must respect the symmetry when the vacuum is rotated along with everything else. And nothing happens spontaneously in time: "spontaneous" means "by the state, not by the law". The phrase *hidden symmetry* says this better, and we use both.

**Example 12.1** (A symmetric potential with an asymmetric minimum). The program evaluates `qft.mexican_hat_potential` at `μ = 2`, `λ = 0.5`. It compares the potential at the origin with its value at `|φ| = v = μ/√λ`, checks the invariance under a rotation by 0.7 rad at a random point, and rotates a vacuum:

```text
--- Example 12.1: A symmetric potential with an asymmetric minimum
mu = 2.0, lambda = 0.5: v = mu/sqrt(lambda) = 2.82842712
V(0) = 0.000000   V(v) = -8.000000   -mu^4/(4 lambda) = -8.000000
random point phi = (-0.013654, 2.092287): V(phi) = -6.36000328, V(R phi) = -6.36000328
vacuum (v, 0) rotated by 0.7 rad moves a distance 1.939723 = 2 v sin(0.35); V unchanged
```

The symmetric point is 8 units of energy density *above* the minimum, so it is not the vacuum. The rotated vacuum has exactly the same energy, yet it is a different point of field space, a distance `2v sin(0.35)` from the first. The potential is symmetric; any single minimum is not.

#### The O(N) Mexican Hat

Write `r = |φ|`. The potential is a function of `r` alone, `V = −½μ²r² + ¼λr⁴`. Its derivative is `dV/dr = −μ²r + λr³ = r(λr² − μ²)`, which vanishes at `r = 0` and at

    r = v = μ/√λ.

The second derivative there is `d²V/dr² = −μ² + 3λv² = 2μ² > 0`, so `r = v` is a minimum, and its depth is `V(v) = −½μ²·μ²/λ + ¼λ·μ⁴/λ² = −μ⁴/(4λ)`. For `N = 2` the graph of `V` over the `(φ₁, φ₂)` plane is a surface of revolution: a hump at the centre, a circular trough of radius `v`, and a rising rim. That is the Mexican hat (a sombrero), and its circular trough is the *brim*. For general `N` the set of minima is the sphere `|φ| = v` in `N` dimensions: a continuous family of vacua, all of the same energy and all related by rotations.

The quantum theory chooses one of them. We write `⟨0|φ|0⟩ = φ₀` with `|φ₀| = v` and call `v` the *vacuum expectation value*, or *vev*. Which point is chosen is an accident of history, exactly as for the pencil. The notebook draws the hat as a contour plot and marks where a numerical minimizer ends up from eight different random starts.

**Example 12.2** (Eight seeds, eight vacua). `qft.mexican_hat_minimum(n, mu, lam, seed)` draws a random starting vector from a seeded generator and lets the BFGS minimizer of SciPy roll downhill:

```python
def mexican_hat_minimum(n, mu=1.0, lam=1.0, seed=0):
    rng = np.random.default_rng(seed)
    x0 = rng.normal(size=n)
    res = optimize.minimize(lambda p: mexican_hat_potential(p, mu, lam), x0,
                            jac=lambda p: (-mu**2 + lam * p @ p) * p,
                            method="BFGS", options={"gtol": 1e-12})
    return res.x
```

For `N = 2` and seeds 0 to 7:

```text
--- Example 12.2: Eight seeds, eight vacua
seed 0: vacuum = (+1.949957, -2.048821)  |v| = 2.82842712  angle   -46.42 deg
seed 1: vacuum = (+1.096620, +2.607187)  |v| = 2.82842712  angle   +67.19 deg
seed 2: vacuum = (+0.961934, -2.659828)  |v| = 2.82842712  angle   -70.12 deg
seed 3: vacuum = (+1.764999, -2.210154)  |v| = 2.82842712  angle   -51.39 deg
seed 4: vacuum = (-2.731977, -0.732326)  |v| = 2.82842712  angle  -164.99 deg
seed 5: vacuum = (-1.465029, -2.419440)  |v| = 2.82842712  angle   -121.20 deg
seed 6: vacuum = (+1.442324, +2.433044)  |v| = 2.82842712  angle   +59.34 deg
seed 7: vacuum = (+0.011647, +2.828403)  |v| = 2.82842712  angle   +89.76 deg
```

Every run ends on the circle `|φ| = 2√2` to eight digits, and every run ends at a different angle. The gradient of `V` points straight towards or away from the centre, so every step of the minimizer is radial and the vacuum keeps exactly the direction of the random start (the program checks this too). The length of the vacuum is fixed by the dynamics; its direction is fixed by the starting point, which is to say by nothing in the theory.

#### The Discrete Case N = 1

For one field the "rotations" are `φ → +φ` and `φ → −φ`, a group of two elements called Z₂. The sphere of minima shrinks to two points, `φ = ±v`, and there is nothing continuous to roll along. This is the field theory of the Ising model of the computational-physics book, §10.1.1, in which every spin is up or down and the low-temperature phase picks one sign: the spontaneous magnetization of the computational-physics book, §10.3.2. The pencil there is the same as ours.

Two vacua with a gap between them allow a new object, a *domain wall* or *kink*: a static field that sits at `−v` on the far left and at `+v` on the far right. Its energy per unit area of wall is the *tension* `σ`. For a static field the energy is `∫dx [½φ′² + V − V_min]`, and the trick of completing a square gives the minimum. Write

    ½φ′² + ΔV = ½(φ′ − √(2ΔV))² + φ′√(2ΔV),     ΔV = V − V_min ≥ 0.

The last term is a total derivative, `d/dx ∫^φ √(2ΔV) dφ`, so its integral depends only on the end values `±v`. The first term is never negative, and vanishes when `φ′ = √(2ΔV)`. The cheapest wall therefore has `σ = ∫_{−v}^{v} √(2ΔV) dφ`. With `ΔV = (λ/4)(φ² − v²)²` this is `√(λ/2) ∫(v² − φ²) dφ = √(λ/2)·4v³/3`, so

    σ = (2√2/3) μ³/λ,     φ(x) = v tanh(μx/√2).

The profile follows from integrating `φ′ = √(λ/2)(v² − φ²)`.

**Example 12.3** (The discrete case: two vacua and the wall between them). Ten seeds for `N = 1`, the fluctuation mass at the negative vacuum, and the wall tension computed twice, once as the integral `∫√(2ΔV)dφ` and once as the energy of the `tanh` profile on a grid:

```text
--- Example 12.3: The discrete case: two vacua and the wall between them
N = 1, seeds 0-9: vacuum sign + + + + - - + + - -
fluctuation m^2 at -v: 8.000000 (2 mu^2 = 8.0); no zero modes
kink phi = v tanh(mu x/sqrt2): energy per area 15.08494; integral of sqrt(2 dV) 15.08494; (2 sqrt2/3) mu^3/lambda = 15.08494
```

The sign of the vacuum follows the sign of the random start. Whichever sign is chosen, the only fluctuation costs `m² = 2μ² = 8`: with no continuous family of vacua there is no direction of zero cost, and so no massless particle. The wall carries an energy of 15.08 per unit area; Section 12.1.3 meets the same number again as a tunnelling exponent.

#### Exercises

**Exercise 12.1.** Show that the depth of the potential, `V_min = −μ⁴/(4λ)`, and the vev `v = μ/√λ` do not depend on `N`. Evaluate both for `μ = 1`, `λ = 1/4`, and confirm `v` with `qft.mexican_hat_minimum(3, 1.0, 0.25)`.

<details><summary>Answer</summary>

`V` depends on `φ` only through `r = |φ|`, and the minimization in `r` never mentions `N`. For `μ = 1`, `λ = 1/4`: `v = 1/√0.25 = 2` and `V_min = −1/(4 · 0.25) = −1`. The program finds `|φ| = 2.0000` for the numerical minimum in three dimensions and `V = −1.0000` there.

</details>

**Exercise 12.2.** Verify that `φ(x) = v tanh(μx/√2)` solves the static field equation `φ″ = dV/dφ`. Over what distance does it climb from `−v tanh 1` to `+v tanh 1`? Express the answer through `m_h = √2μ`.

<details><summary>Answer</summary>

With `u = μx/√2`, `φ′ = (vμ/√2) sech²u` and `φ″ = −vμ² sech²u tanh u`. On the other side, `dV/dφ = −μ²φ + λφ³ = −μ²v tanh u (1 − tanh²u) = −μ²v tanh u sech²u`, using `λv² = μ²`. The two agree. The field goes from `−v tanh 1` to `+v tanh 1` as `u` goes from −1 to 1, a distance `2√2/μ = 4/m_h`: the wall is a few Compton wavelengths of the massive particle thick. For `μ = 2` that is `√2 = 1.4142`; the program's finite-difference residual of `φ″ − V′(φ)` along the profile is `4 × 10⁻⁴`, the `O(h²)` error of the second difference.

</details>

**Exercise 12.3.** In a ferromagnet the magnetization plays the role of `φ`, and Landau's free energy has the form of `V` with `μ²` replaced by `a(T_c − T)`, `a > 0`. Describe what happens to the minimum as the temperature falls through `T_c`.

<details><summary>Answer</summary>

Above `T_c` the coefficient of `φ²` is positive and the only minimum is `φ = 0`: no magnetization, full symmetry. At `T_c` it changes sign, the origin becomes a maximum, and minima appear at `|φ| = √(a(T_c − T)/λ)`. The magnetization grows from zero continuously, as `(T_c − T)^{1/2}` in this mean-field description. (The exact two-dimensional Ising exponent is `1/8` instead, the computational-physics book, §10.3.2: fluctuations change the exponent, not the picture.)

</details>

### 12.1.2 Expanding About the Vacuum

Particles are small oscillations about the vacuum, as they were in Chapter 3, where the quanta of the field were the quanta of its normal modes. To find the particles of a theory with a hidden symmetry we therefore expand the fields about the chosen vacuum, not about `φ = 0`, and read off the masses from the quadratic terms.

#### Radial and Angular Fluctuations

Choose the vacuum along the last axis, `φ₀ = (0, …, 0, v)`; any other choice is a rotation of this one. Write the fields as displacements from it,

    φ = (π₁, …, π_{N−1}, v + σ).

Then `φ·φ = v² + 2vσ + σ² + π²`, with `π² = Σ_i π_i²`. Substituting into `V` and using `μ² = λv²` to eliminate `μ`:

    V = −½λv²(v² + 2vσ + σ² + π²) + ¼λ(v² + 2vσ + σ² + π²)².

Expand the square, `(v² + X)² = v⁴ + 2v²X + X²` with `X = 2vσ + σ² + π²`. The terms linear in `X` cancel between the two pieces: `−½λv²X + ½λv²X = 0`. What is left is the constant `−¼λv⁴` and `¼λX²`:

    V = −¼λv⁴ + ¼λ(2vσ + σ² + π²)²
      = −¼λv⁴ + λv²σ² + λvσ(σ² + π²) + ¼λ(σ² + π²)².

Read off the quadratic part. The radial field `σ` has the mass term `λv²σ² = ½(2λv²)σ²`, so

    m_σ² = 2λv² = 2μ²,     m_σ = √2 μ.

The `N − 1` angular fields `π_i` have *no* quadratic term at all: they are massless. The cubic and quartic terms are interactions, all with couplings fixed by `λ` and `v`. Following the Standard Model's naming, the massive radial mode is often called `h` and its mass `m_h = √2μ`.

There is a clean geometric reason for the result. The vacua form a sphere; moving `φ` along the sphere costs no potential energy, while moving it off the sphere (radially) climbs the walls of the trough. Massless modes are the flat directions of the potential at the minimum, and massive modes are its curved directions. The radial mode is a marble rocking across the brim; the angular modes are the marble rolling *around* the brim, and rolling around a perfectly level brim needs no force at all.

One subtlety: the `π_i` above are straight-line displacements, tangent to the sphere at `φ₀`. A straight line leaves the curved brim at second order, so moving along it does cost energy, but only at fourth order in `π`: the term `¼λ(π²)²`. The mass, which is the quadratic coefficient, is still exactly zero. Along the brim itself, the curve `φ = v(sin θ, cos θ)`, the cost is zero to all orders.

**Example 12.4** (Across the brim and along it). Starting from `(v, 0)` with `μ = 2`, `λ = 0.5`, the program steps a distance 0.01 in three ways: radially, along the straight tangent line, and along the circular arc of the brim:

```text
--- Example 12.4: Across the brim and along it
step 0.01 radially:            dV = 4.014155e-04   (m^2/2) s^2 + lambda v s^3 + lambda s^4/4 = 4.014155e-04
step 0.01 along the tangent:   dV = 1.249999e-09   lambda s^4/4 = 1.250000e-09
step 0.01 along the brim (arc): dV = 0.0e+00
```

A radial step costs `½m_σ²s² = 4 × 10⁻⁴` plus the small cubic correction `λvs³`. A tangent step costs five orders of magnitude less, the quartic `λs⁴/4`, and a step along the brim costs nothing. The second line is the one that confuses people who first meet the Goldstone mode: the potential is not exactly flat along a straight line, but it is flat to second order, and second order is what decides a mass.

#### The Hessian on the Computer

The algebra above relied on choosing a vacuum along an axis. A computer does not need that help. Near any point `φ₀` the potential is, to second order,

    V(φ₀ + δφ) = V(φ₀) + ∂_iV δφ_i + ½ M²_{ij} δφ_i δφ_j + …,     M²_{ij} = ∂²V/∂φ_i∂φ_j |_{φ₀}.

At a minimum the gradient vanishes. The symmetric matrix `M²` is the *Hessian* of `V`, and in field theory it is the *mass matrix*: the Lagrangian of the fluctuations is `½∂δφ·∂δφ − ½δφᵀM²δφ`, so a rotation of field space to the eigenvectors of `M²` gives decoupled fields whose squared masses are the eigenvalues. This is exactly the normal-mode analysis of coupled oscillators (the computational-physics book, Chapter 4), with field components in place of masses on springs.

The module computes `M²` by central differences, with no knowledge of where the minimum is or which modes "should" be massless:

```python
def hessian_fd(func, x0, h=1e-4):
    ...
    for i in range(n):
        for j in range(i, n):
            hess[i, j] = hess[j, i] = (func(x0 + e[i] + e[j]) - func(x0 + e[i] - e[j])
                                       - func(x0 - e[i] + e[j]) + func(x0 - e[i] - e[j])) / (4 * h * h)
```

`qft.mexican_hat_spectrum(n, mu, lam, seed)` finds the numerical minimum from a seeded random start and returns the eigenvalues of this Hessian.

**Example 12.5** (Counting zero modes for N = 1 to 4). With `μ = 2`, `λ = 0.5` and seed `N`:

```text
--- Example 12.5: Counting zero modes for N = 1 to 4
N = 1: |v| = 2.82842712, massless modes 0, massive m^2 = 8.000000
N = 2: |v| = 2.82842712, massless modes 1, massive m^2 = 8.000000
N = 3: |v| = 2.82842712, massless modes 2, massive m^2 = 8.000000
N = 4: |v| = 2.82842712, massless modes 3, massive m^2 = 8.000000
```

A mode counts as massless here when its eigenvalue is below `10⁻⁵` in magnitude. Every time, the minimizer lands on the sphere `|φ| = μ/√λ = 2√2`, and the Hessian there has `N − 1` zero eigenvalues and a single one at `2μ² = 8`. The vacuum direction is different for each seed, and so are the eigenvectors, but the count is not. The zero modes are tangent to the sphere wherever the minimizer stops.

**Example 12.6** (The finite-difference step and the noise floor). "Zero to `10⁻⁵`" deserves a closer look. The program repeats the `N = 3` Hessian with steps `h` from `10⁻¹` to `10⁻⁶`:

```text
--- Example 12.6: The finite-difference step and the noise floor
    h       largest |zero mode|   massive m^2 - 8
  1e-01     1.00e-02             +1.00e-02
  1e-02     1.00e-04             +1.00e-04
  1e-03     1.00e-06             +1.00e-06
  1e-04     3.57e-09             +5.80e-10
  1e-05     2.69e-06             +1.41e-06
  1e-06     2.33e-04             +7.32e-06
```

For large steps the error is the truncation error of the central difference, which for this quartic potential is exactly `2λh² = h²` in every eigenvalue: the diagonal second difference of the `φ⁴` term overshoots by that fixed amount, and the mixed differences are exact. For small steps the error is rounding. Each `V` is about 8 in size and carries a relative error of order `10⁻¹⁶`, and the formula divides a difference of such numbers by `4h²`, so the noise grows like `10⁻¹⁵/h²`. The two trends cross near `h = 10⁻⁴`, the module's default, where the zero modes come out at a few times `10⁻⁹`. This is the same truncation-against-rounding trade-off as the numerical derivative of the computational-physics book, §1.4.1, one derivative higher. The threshold `10⁻⁵` used to count zero modes sits comfortably above the noise at the default step and far below the massive eigenvalue.

#### Exercises

**Exercise 12.4.** From the expansion of `V` above, find the coefficient of the cubic interaction `σπ²` and express it through `m_σ` and `v`. Check it numerically for `μ = 2`, `λ = 0.5`.

<details><summary>Answer</summary>

The cubic terms are `λvσ(σ² + π²)`, so the coefficient of `σπ²` is `λv = m_σ²/(2v)`. For `μ = 2`, `λ = 0.5`: `λv = 0.5 × 2√2 = 1.414214`. A mixed finite difference `∂_σ∂_π²V/2` at the vacuum gives `1.414213`. The coupling of the massive mode to two Goldstones grows with `m_σ²` at fixed `v`, a first instance of couplings proportional to masses (Section 12.3.1).

</details>

**Exercise 12.5.** Polar coordinates `φ = (r sin θ, r cos θ)` make the Goldstone mode exactly flat, not just flat to second order. Write the `N = 2` Lagrangian in these coordinates. Why do the kinetic terms then carry the interaction instead?

<details><summary>Answer</summary>

`∂φ·∂φ = (∂r)² + r²(∂θ)²`, so `ℒ = ½(∂r)² + ½r²(∂θ)² − V(r)`. The potential does not depend on `θ` at all. With `r = v + σ` and `π = vθ`, `½r²(∂θ)² = ½(1 + σ/v)²(∂π)²`: the Goldstone is free and massless, and its interactions with `σ` all carry derivatives of `π`. This is general. Goldstone bosons interact through derivatives, so their interactions switch off at long wavelengths, which is a hallmark of the field (the pion interactions of Section 12.2.2 are the classic case).

</details>

**Exercise 12.6.** Use the error model of Example 12.6, truncation `h²` against rounding `εV/h²` with `ε ≈ 2.2 × 10⁻¹⁶` and `V ≈ 8`, to predict the best step. Compare with the table.

<details><summary>Answer</summary>

Equal errors at `h² = εV/h²`, so `h* = (εV)^{1/4} = (1.8 × 10⁻¹⁵)^{1/4} ≈ 2 × 10⁻⁴`, with an error of order `h*² ≈ 4 × 10⁻⁸`. The table's best step is `10⁻⁴`, with errors of a few times `10⁻⁹`: rounding errors partly cancel in practice, so the model is pessimistic, as models of this kind usually are.

</details>

### 12.1.3 Infinite Volume and the Choice of Vacuum

A careful reader of quantum mechanics should object to everything so far. The ground state of a symmetric Hamiltonian in quantum mechanics is symmetric. A particle in the double well `V(x) = −½μ²x² + ¼λx⁴` does not sit in the left well or the right well; its ground state is the even combination of the two, and the odd combination lies just above it. Why should a field be different? The answer is the size of the system. This section computes how the quantum tunnelling between vacua dies as the volume grows.

#### Tunnelling in a Finite Box

Put the `N = 1` field in a box of volume `L` (one space dimension for simplicity, though nothing below depends on it) and keep only the *uniform mode*, `φ(x, t) = φ(t)`. Then `∫dx ℒ = L(½φ̇² − V(φ))`. This is the Lagrangian of a particle of mass `L` in the potential `L·V`, and its Hamiltonian is

    H = p²/(2L) + L·(V(φ) − V_min).

The volume plays the role of a mass, and so the role of `1/ħ`: the bigger the box, the more "classical" the uniform mode, and the harder it tunnels. The ground state is still the even combination of the two wells, and the splitting `E₁ − E₀` to the odd combination sets the time `π/(E₁ − E₀)` that the field takes to tunnel from `−v` to `+v`, as in the double well of the advanced quantum mechanics book, §7.4.3.

**Example 12.7** (Tunnelling of the uniform mode in a box of size L). The program builds this Hamiltonian with the course's finite-difference tools, `qft.fd_hamiltonian(L * ΔV, h, mass=L)` on `qft.grid(1200, 8.0)`, and diagonalizes it with `qft.eigenstates`, for `μ = λ = 1`:

```text
--- Example 12.7: Tunnelling of the uniform mode in a box of size L
V = -x^2/2 + x^4/4 (mu = lambda = 1), H = p^2/(2L) + L (V - V_min), 1200 grid points on [-4, 4]
   L    E_1 - E_0
   4    1.1560e-01
   8    4.8583e-03
  12    1.4559e-04
  16    3.9794e-06
```

Each step of 4 in `L` divides the splitting by a factor between 24 and 37, and the factor itself grows. A box of size 16 already needs a time of order `10⁶` to tunnel. The grid is fine enough: with 2000 points instead of 1200 the `L = 16` splitting changes in the fourth digit only.

#### Why the Infinite System Stays Put

The exponent can be predicted. The tunnelling amplitude of a quantum particle through a barrier goes like `e^{−S₀/ħ}`, where `S₀ = ∫√(2mΔV) dx` is the action of the *instanton*, the classical path in imaginary time that rolls from one hilltop of `−V` to the other (the advanced quantum mechanics book, §8.3.3). Here the mass is `L`, the potential is `LΔV`, and `ħ = 1`, so the exponent is

    S = ∫√(2L · LΔV) dφ = L ∫√(2ΔV) dφ = L σ.

This is the kink tension of Example 12.3. The coincidence is not an accident. In imaginary time, a path that takes the uniform field from `−v` to `+v` *is* a domain wall, lying across time instead of across space, and its action is its tension times the volume it spans. The advanced quantum mechanics book, §7.4.3, quotes the full instanton result with its first correction,

    ΔE = 2ω √(mωd²/π) e^{−S} (1 − 71/(72S) + …),

with `ω` the oscillation frequency at the bottom of a well and `d = 2v` the distance between the wells. Here `m = L`, `ω = √2μ` and `S = Lσ`.

**Example 12.8** (The exponent is the kink's tension). The prefactor grows like `√L`, so `ln ΔE − ½ ln L` should fall with slope `σ`. The program measures that slope between successive sizes and compares the splittings with the instanton formula:

```text
--- Example 12.8: The exponent is the kink's tension
slope -d[ln dE - (1/2) ln L]/dL: 0.8790, 0.9276, 0.9359   kink tension S_0 = 0.9428
L =  8: S = L S_0 = 7.5425; instanton 2w sqrt(L w d^2/pi) e^(-S)(1 - 71/(72 S)) = 4.9465e-03, exact/instanton = 0.9822
L = 16: S = L S_0 = 15.0849; instanton 2w sqrt(L w d^2/pi) e^(-S)(1 - 71/(72 S)) = 3.9870e-06, exact/instanton = 0.9981
```

The slopes climb towards `σ = 2√2/3 = 0.9428` as `L` grows, and the instanton formula agrees with the exact splitting to 2% at `L = 8` and 0.2% at `L = 16`; the remaining difference is the next term of the series in `1/S`. The tunnelling exponent is proportional to the volume.

Now let the volume grow. A cubic centimetre of a real ordered medium, in units of its microscopic length of an ångström, is a volume of order `10²⁴`; the splitting is then of order `e^{−10²⁴}`, and the tunnelling time exceeds the age of the universe by more powers of ten than there are atoms in it. In the infinite-volume limit the splitting is zero and the two "vacua" `|+v⟩` and `|−v⟩` are exactly degenerate. Worse, they become orthogonal, and no local operator connects them: to get from one to the other an operator would have to flip the field everywhere at once. Each vacuum is then the starting point of its own complete Hilbert space of excitations, and a physical state is built on one or the other, never on a superposition that could be told apart from a mixture. The symmetric superposition that quantum mechanics insists on for the double well exists, but it is as useless as the superposition of a cat sitting in Paris and in Tokyo. The ferromagnet of the computational-physics book, §10.3.2, makes the same point classically: a finite lattice flips between `±|M|` given enough time, an infinite one never does.

The same reasoning applies to the continuous case, with one difference. A finite O(N) system does not tunnel between discrete wells; its uniform mode is a quantum rotor that rotates slowly around the brim, with a tower of rotational levels spaced by an amount proportional to `1/(Lv²)`. As `L → ∞` the tower collapses into a continuum of degenerate vacua, one for each direction, and the system picks one. Hidden symmetry is an infinite-volume phenomenon.

#### Exercises

**Exercise 12.7.** Use the instanton formula, with its `√L` prefactor and correction factor, to predict the splitting at `L = 20` from the one at `L = 16`. Then check your prediction by changing the size in the program.

<details><summary>Answer</summary>

`ΔE(20) = ΔE(16) e^{−4σ} √(20/16) × (1 − 71/(72·20σ))/(1 − 71/(72·16σ))`. With `ΔE(16) = 3.979 × 10⁻⁶` and `σ = 0.9428` this is `1.039 × 10⁻⁷`. The program computes `1.042 × 10⁻⁷`, 0.3% higher, the size of the next correction.

</details>

**Exercise 12.8.** A student argues: "the vacuum of the Mexican hat cannot be at a point of the brim, because the ground state of a rotationally invariant Hamiltonian is rotationally invariant." Where does the argument fail, and where is it right?

<details><summary>Answer</summary>

It is right for any finite system: the exact ground state of a finite box is the symmetric (rotor) ground state, a superposition of all directions. It fails in infinite volume, where the energy cost of picking a direction goes to zero (the rotor levels are spaced as `1/(Lv²)`) and where states built on different vacua become orthogonal and are not connected by any local operator. A tiny symmetry-breaking perturbation, such as a stray magnetic field, then selects one direction, and the selection persists after the perturbation is removed.

</details>

**Exercise 12.9.** In the toy model of Example 12.7, what plays the role of `ħ`? Use the answer to explain why a large box behaves classically.

<details><summary>Answer</summary>

Rescaling `H = p²/(2L) + LΔV` by `1/L` gives `H/L = (p/L)²/2 + ΔV`, a particle of unit mass with momentum `p/L`. The commutator `[φ, p/L] = i/L` shows that `1/L` plays the role of `ħ`. Large volume means small effective `ħ`, so the uniform mode of a large system behaves classically: its wave packet is narrow, and tunnelling is suppressed by `e^{−σ/ħ_eff} = e^{−σL}`.

</details>

