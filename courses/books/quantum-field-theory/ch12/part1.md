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
```

The sign follows the random start. The only fluctuation costs `m² = 2μ² = 8`: no flat direction, no massless particle. Section 12.1.3 meets the tension 15.08 again as a tunnelling exponent.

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
```

Every time the minimizer lands on `|φ| = 2√2`, in a different direction, and the Hessian there has `N − 1` zero eigenvalues and one at `2μ² = 8`. The eigenvectors change with the vacuum; the count does not.

**Example 12.6** (The finite-difference step and the noise floor). "Zero to `10⁻⁵`" deserves a look. The program repeats the `N = 3` Hessian with steps from `10⁻¹` to `10⁻⁶`:

```text
--- Example 12.6: The finite-difference step and the noise floor
```

For large steps the error is truncation: for this quartic potential the diagonal second difference of the `φ⁴` term overshoots by exactly `2λh² = h²`, the mixed differences are exact, and every eigenvalue shifts by `h²`. For small steps it is rounding: values of `V` of size 8 carry errors near `10⁻¹⁵`, divided by `4h²`. The trends cross near the default `h = 10⁻⁴`, where the zero modes come out at a few times `10⁻⁹`. This is the trade-off of the numerical derivative in the computational-physics book, §1.4.1, one derivative higher.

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
```

Each step of 4 in `L` divides the splitting by a growing factor, from 24 to 37; at `L = 16` the tunnelling time is already near `10⁶`. With 2000 grid points the `L = 16` value changes only in the fourth digit.

#### Why the Infinite System Stays Put

Tunnelling of a particle of mass `m` through a barrier `ΔV(x)` goes like `e^{−S}`, with `S = ∫√(2mΔV) dx` the action of the instanton, the path that rolls in imaginary time between the hilltops of `−V` (the advanced quantum mechanics book, §8.3.3). Here the mass is `L`, the coordinate is `φ` and the barrier is `LΔV`, so

    S = ∫√(2L · LΔV) dφ = L ∫√(2ΔV) dφ = L σ,

the kink tension times the volume. That is no coincidence: in imaginary time, a path that takes the uniform field from `−v` to `+v` *is* a domain wall, lying across time instead of space. The full instanton result with its first correction, from the advanced quantum mechanics book, §7.4.3, is `ΔE = 2ω√(mωd²/π) e^{−S}(1 − 71/(72S))`, with `ω = √2μ`, `d = 2v` and `m = L`.

**Example 12.8** (The exponent is the kink's tension). Since the prefactor grows like `√L`, the slope of `ln ΔE − ½ ln L` against `L` should approach `σ`:

```text
--- Example 12.8: The exponent is the kink's tension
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

