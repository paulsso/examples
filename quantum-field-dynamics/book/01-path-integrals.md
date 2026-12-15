# Chapter 1 — Path Integrals for Fields

A first course in quantum field theory builds everything from operators: the Dyson series, time ordering, Wick's theorem, contractions, and only at the end a set of Feynman rules. This book takes a different road to the same rules, the one Feynman (1948) opened for a single particle. The amplitude is a sum over every history of the field, each weighted by the phase `e^{iS}`, where `S` is the classical action of that history. Operators disappear. What remains is an enormous integral, and every exact statement about it reduces to one formula: the Gaussian integral in `N` dimensions.

This chapter builds that integral and reads it three ways. For bosons it gives `(det A)^{−1/2}` and a propagator `A⁻¹`, the inverse of the kinetic operator. Differentiated with respect to a source, it gives Wick's theorem with no operators in sight. For fermions it needs anticommuting Grassmann numbers, and it gives `det A` to the power `+1`, which is where the minus sign of a closed fermion loop comes from. The story ends with a warning: in Minkowski signature every mode contributes an oscillating integral that does not converge absolutely, and the construction exists only because of the Feynman `iε`, or equivalently because the time contour can be rotated. That rotation to Euclidean field theory is the subject of [Chapter 2](02-euclidean-lattice.md).

After this chapter you will be able to derive the generating functional `Z[J]` of a free field and its propagator, compute Gaussian integrals and their moments, count Wick pairings, invert the kinetic operator of a lattice field and read the result as the exchange of a quantum between sources, perform Berezin integrals, and explain why the Minkowski path integral needs a damping to exist. The rest of the book is built on these pieces: perturbation theory is the Gaussian integral with an interaction expanded out of it, renormalization is what happens when its determinants and propagators are taken seriously at short distances, and lattice field theory is the same integral on a computer.

The continuum formulas of this chapter use natural units `ħ = c = 1` and the Minkowski metric `(+, −, −, −)` of the quantum field theory book, so `p² = p₀² − |p|²` and the Feynman propagator is `i/(p² − m² + iε)`. Every lattice in this chapter is Euclidean (no `i` in the weight, metric `δ_μν`), periodic, and in lattice units with spacing `a = 1` unless a spacing is given. The lattice serves as a laboratory whose integrals converge and can be checked exactly; [Chapter 2](02-euclidean-lattice.md) explains why it is the same theory. The course module `qfd.py` provides the Gaussian integrals, the lattice kernel, the Grassmann algebra and the one-mode Fresnel integral. The book's program `book/examples/ch01.py` checks every number quoted below, and the notebook `notebooks/ch01-path-integrals.ipynb` draws the figures described here in words.

## 1.1 From Particles to Fields

This sub chapter recalls the path integral of one particle (the advanced quantum mechanics book, Chapter 8) as a Gaussian integral over many variables, then promotes the particle's label to a point of space and introduces the generating functional `Z[J]`.

### 1.1.1 The Sum over Histories, Revisited

For one degree of freedom `q(t)` with Lagrangian `L = ½q̇² − V(q)` (unit mass), the transition amplitude between position eigenstates is a sum over histories,

    ⟨q_f| e^{−iHT} |q_i⟩ = ∫ Dq e^{iS[q]},     S[q] = ∫₀ᵀ dt [½q̇² − V(q)],

with the paths pinned to `q(0) = q_i` and `q(T) = q_f`. The right side is shorthand for a limit, and this section takes it apart.

#### Slicing Time

Divide `T` into `N` slices of length `ε = T/N`. For one short slice the evolution operator factorizes into a kinetic and a potential part with an error of order `ε³` (the symmetric split of the advanced quantum mechanics book, §8.1.2). Between position states the kinetic factor is the free kernel and the potential factor is a number, so one slice contributes

    ⟨q_{k+1}| e^{−iεH} |q_k⟩ ≈ (2πiε)^{−1/2} exp{i[(q_{k+1} − q_k)²/(2ε) − ε(V(q_k) + V(q_{k+1}))/2]}.

Inserting a complete set of position states `∫dq_k |q_k⟩⟨q_k|` between the slices and chaining them gives an ordinary integral over the `N − 1` intermediate positions,

    ⟨q_f| e^{−iHT} |q_i⟩ = lim_{N→∞} (2πiε)^{−N/2} ∫ dq₁ … dq_{N−1} exp{i Σ_k [(q_{k+1} − q_k)²/(2ε) − ε V̄_k]},

where `V̄_k` is the average of `V` at the two ends of slice `k`. The exponent is the action of a polygon, a path that is straight within each slice, and the measure `Dq` is the product of the `dq_k` with the prefactor. Feynman's sum over histories is the limit of these finite-dimensional integrals.

For a free particle, `V = 0`, the exponent is a *quadratic form* in the intermediate positions plus a linear term from the fixed end points: a Gaussian integral in `N − 1` dimensions. The same is true for every free field, and the interacting theories of later chapters are Gaussian integrals with something extra expanded out of the exponent. The Gaussian integral is not a warm-up; it is most of the subject.

The oscillating `e^{i…}` makes each of these integrals converge only conditionally, a problem [§1.3.3](#133-where-it-fails-the-minkowski-integral-oscillates) faces head on. To see the algebra cleanly first, rotate time, `t = −iτ`, so that `iS` becomes `−S_E` with the Euclidean action `S_E = ∫dτ [½(dq/dτ)² + V]`. The free kernel becomes the heat kernel `(2πτ)^{−1/2} e^{−(q_f − q_i)²/(2τ)}`, and every integral is real and damped. Waves have been traded for diffusion: the Schrödinger equation in imaginary time is the diffusion equation, and a quantum amplitude becomes the probability density of a random walker.

**Example 1.1** (Composing time slices with the N-dimensional Gaussian). For the Euclidean free particle the exponent of the sliced integral is `−Σ_k (q_{k+1} − q_k)²/(2ε)`. Collect the terms. Each intermediate `q_k` appears in two differences, so its square has coefficient `2/(2ε)`, and neighbours are coupled by `−1/(2ε)` twice. The end points contribute linear terms `q_i q₁/ε` and `q_f q_{N−1}/ε` and a constant `−(q_i² + q_f²)/(2ε)`. So the exponent is `−½qᵀAq + Jᵀq + const` with

    A = (1/ε) tridiag(−1, 2, −1),     J = (q_i/ε, 0, …, 0, q_f/ε).

The program hands `A` and `J` to the module's `gaussian_integral_closed`, multiplies by the prefactor `(2πε)^{−N/2}` and the constant, and compares with the one-slice kernel for the whole time `T = 2`, from `q_i = 0.3` to `q_f = 1.1`:

```text
--- Example 1.1: Composing time slices with the N-dimensional Gaussian
Euclidean free particle, x_a = 0.3, x_b = 1.1, total time 2.0
   N   det tridiag(2,-1)   composed kernel     one-slice kernel at T
   2       2.000000        0.2403853247     0.2403853247
   5       5.000000        0.2403853247     0.2403853247
  10      10.000000        0.2403853247     0.2403853247
  40      40.000000        0.2403853247     0.2403853247
```

The composed kernel equals `e^{−0.16}/√(4π) = 0.2403853247` for every `N`: free slicing is *exact*, because a Gaussian convolved with a Gaussian is a Gaussian (the advanced quantum mechanics book, Exercise 8.1). And the determinant of the `(N − 1) × (N − 1)` matrix `tridiag(−1, 2, −1)` is exactly `N` (Exercise 1.1). That determinant turns `(2πε)^{−N/2}·(2πε)^{(N−1)/2}` into `(2πNε)^{−1/2} = (2πT)^{−1/2}`: the fluctuations of all the intermediate points are summarized by one number, a determinant.

#### The Classical Path as the Centre of the Gaussian

The integrand of the Gaussian formula ([§1.2.1](#121-one-variable-then-many)) peaks at `q* = A⁻¹J`, where the exponent is stationary. For the sliced path integral a stationary exponent is a stationary action, so `A⁻¹J` must be the classical path, sampled at the slice times.

**Example 1.2** (The mean path is the classical path). With `N = 10` slices the program solves `Aq = J` and compares with the straight line from `q_i` to `q_f`, the classical path of a free particle. It also evaluates the sliced action of that path:

```text
--- Example 1.2: The mean path is the classical path
N = 10 slices: <x_k> = A^-1 J for k = 1..9
  0.38 0.46 0.54 0.62 0.70 0.78 0.86 0.94 1.02
  straight line x_a + (x_b - x_a) k/N:
  0.38 0.46 0.54 0.62 0.70 0.78 0.86 0.94 1.02
  action of the mean path 0.160000   (x_b - x_a)^2/(2T) = 0.160000
```

The centre of the Gaussian is the straight line, and its action is `(q_f − q_i)²/(2T) = 0.16`, the exponent of Example 1.1. The integral factorizes as `e^{−S_cl}` times a fluctuation factor independent of the end points. This split, classical action times determinant, is the semiclassical expansion of the advanced quantum mechanics book, §8.2.1, and it returns in [§8.1.2](08-effective-potential.md#812-the-one-loop-potential) as the one-loop effective potential. Read statistically, `A⁻¹J` is the *mean* path of a Brownian bridge pinned at both ends, and the contributing paths scatter around it with covariance `A⁻¹`: the classical path is the average history, and quantum mechanics is the spread.

#### Exercises

**Exercise 1.1.** Let `D_n` be the determinant of the `n × n` matrix `tridiag(−1, 2, −1)`. Expand along the first row to show `D_n = 2D_{n−1} − D_{n−2}`, and solve the recursion.

<details><summary>Answer</summary>

Expanding along the first row gives `2D_{n−1}` from the diagonal entry and `−(−1)·(−1)D_{n−2} = −D_{n−2}` from the off-diagonal one. With `D₀ = 1` and `D₁ = 2` the recursion gives `D_n = n + 1`; the program prints `1, 2, …, 12` for `n = 0, …, 11`. With `n = N − 1` intermediate points the determinant is `N`.

</details>

**Exercise 1.2.** Redo Example 1.1 for the Minkowski kernel by replacing `ε` with `iε` in the quadratic form. Which step of the Gaussian formula now needs justification?

<details><summary>Answer</summary>

The matrix becomes `A = (1/(iε))tridiag(−1, 2, −1)`, purely imaginary, so its eigenvalues have zero real part and the Gaussian integral does not converge absolutely. Formally the same algebra gives `(2πiT)^{−1/2} e^{i(q_f − q_i)²/(2T)}`, the free kernel. The step that needs justification is `(det A)^{−1/2}` for a matrix whose quadratic form is not positive: the integral must be defined by a damping `e^{−δq²}` with `δ → 0⁺`, which also fixes the branch of the square root ([§1.3.3](#133-where-it-fails-the-minkowski-integral-oscillates)).

</details>

**Exercise 1.3.** Predict the composed kernel of Example 1.1 for `N = 50` slices before running the program.

<details><summary>Answer</summary>

The same value, `0.2403853247`, because the free slicing is exact for every `N`; the program confirms it. Only a potential makes the result depend on `N`, with an error of order `ε²` for the symmetric split.

</details>

### 1.1.2 Fields as Many Degrees of Freedom

A field is the same construction with more labels: one coordinate `φ(x, t)` at every point of space, the label `i` of `q_i(t)` promoted to the position `x`.

#### Promoting the Label

The quantum field theory book, §2.2.1, built the Klein–Gordon field as the limit of a chain of masses joined by springs, and this is the picture to keep. Put the field on a lattice of spacing `a`. Its Euclidean action is a sum over sites `x` and directions `μ`,

    S = Σ_x a^d [½ Σ_μ ((φ_{x+μ̂} − φ_x)/a)² + ½ m² φ_x²],

the gradient energy of the springs between neighbours plus the energy of a spring tying each site to its rest position. For the path integral, the field at every site and every time is an integration variable, and the measure is `Dφ = Π_x dφ_x`. A modest four-dimensional lattice of `32³ × 64` sites has two million of them (Exercise 1.4).

The action is quadratic, so it can be written `S = ½φᵀAφ` with a symmetric matrix `A`. The module's `free_field_kernel(shape, mass, spacing)` builds it:

```python
lap = np.zeros((nsites, nsites))
for mu in range(d):
    for step in (1, -1):
        nb = np.roll(idx, -step, axis=mu).ravel()
        lap[np.arange(nsites), nb] += 1.0
lap -= 2 * d * np.eye(nsites)
return spacing ** (d - 2) * (-lap + (mass * spacing) ** 2 * np.eye(nsites))
```

The matrix `lap` is the lattice Laplacian `Δ_lat`: each site couples to its `2d` neighbours with `+1` and to itself with `−2d`. So `A = a^{d−2}(−Δ_lat + m²a²)`, the lattice version of the kinetic operator `−∂² + m²`. In lattice units, `a = 1`, it is simply `−Δ_lat + m²`.

The key fact about this matrix is that translations commute with it. On a periodic lattice its eigenvectors are therefore plane waves `e^{ip·x}` with `p_μ = 2πk_μ/L_μ`, and the eigenvalue of a plane wave is

    m² + p̂²,     p̂² = Σ_μ 4 sin²(p_μ/2),

the lattice version of `m² + p²`. In the basis of plane waves the action is a sum of independent terms, one per momentum, and the field is a set of uncoupled oscillators, one per mode, exactly as in the canonical quantization of the quantum field theory book, Chapter 3.

**Example 1.3** (A free field is a set of independent oscillators). For a periodic chain of 8 sites with `m = 0.5`, the program diagonalizes `free_field_kernel((8,), 0.5)` and compares its eigenvalues with `m² + 4 sin²(πk/8)`:

```text
--- Example 1.3: A free field is a set of independent oscillators
periodic chain of 8 sites, m = 0.5: eigenvalues of A against m^2 + 4 sin^2(pi k/8)
  0.25000000   0.25000000
  0.83578644   0.83578644
  0.83578644   0.83578644
  2.25000000   2.25000000
  2.25000000   2.25000000
  3.66421356   3.66421356
  3.66421356   3.66421356
  4.25000000   4.25000000
  ln det A = sum of ln(m^2 + phat^2) = 3.92094821
```

The lowest eigenvalue `m² = 0.25` belongs to the constant mode, `p = 0`. The pairs belong to `±p`, the left- and right-moving waves of the same wavelength. The top eigenvalue `m² + 4` belongs to `p = π`, the mode that alternates from site to site. The Gaussian integral over the field is a product of one-dimensional integrals, one per mode.

#### The Generating Functional

To extract correlation functions, add a source `J(x)` coupled linearly to the field. In Minkowski signature, the vacuum-to-vacuum amplitude in the presence of the source is

    Z[J] = ∫ Dφ exp(i ∫ d⁴x [ℒ(φ, ∂φ) + J φ]).

`Z[J]` is the central object of this book. Differentiating with respect to `J(x₁)` brings down a factor `iφ(x₁)`, so `−i δ/δJ(x₁)` inserts the field `φ(x₁)` into the integral. Repeating, and dividing by `Z[0]` to normalize,

    ⟨0|T φ(x₁)…φ(x_n)|0⟩ = (−i δ/δJ(x₁)) … (−i δ/δJ(x_n)) Z[J]/Z[0] |_{J=0}.

These are the time-ordered correlators that the quantum field theory book built with Wick's theorem (its §5.2). The derivatives of `ln Z[J]` give the *connected* correlators instead; [Chapter 3](03-generating-functional.md) builds perturbation theory on this.

The analogy is the moment-generating function of probability theory. For a random variable `X`, `M(t) = ⟨e^{tX}⟩` gives the moments as derivatives at `t = 0`, and `ln M(t)` gives the cumulants: mean, variance and the higher connected parts. `Z[J]` is a moment-generating function with one knob `J(x)` for every point of spacetime. In Euclidean signature, with `Z[J] = ∫Dφ e^{−S + Jᵀφ}`, the factors of `i` disappear: `∂² ln Z/∂J_x ∂J_y = ⟨φ_x φ_y⟩ − ⟨φ_x⟩⟨φ_y⟩`.

**Example 1.4** (Correlators as derivatives of ln Z[J]). For a periodic chain of 6 sites with `m = 0.5`, the program evaluates `ln Z[J]` with `gaussian_integral_closed` at four source configurations around `J = 0` and forms the mixed central difference `∂² ln Z/∂J₀∂J_n` with step `h = 10⁻³`. It compares with the propagator from the momentum sum, `lattice_propagator_fourier`:

```text
--- Example 1.4: Correlators as derivatives of ln Z[J]
periodic chain of 6 sites, m = 0.5; d^2 ln Z / dJ_0 dJ_n at J = 0 by central differences, h = 1e-3:
  n   d^2 ln Z      momentum sum G(n)
  0   1.07511312    1.07511312
  1   0.70950226    0.70950226
  2   0.52126697    0.52126697
  3   0.46334842    0.46334842
```

Turning two knobs and watching `ln Z` respond measures the correlation between two sites. The difference quotient has no `O(h²)` error here, because `ln Z` is exactly quadratic in `J`. The correlation falls with distance but not to zero at `n = 3`, the farthest point on a ring of 6: the correlation length `1/m̂ ≈ 2` sites is comparable to the ring.

#### Time Ordering for Free

In the canonical formalism `φ(x₁)` and `φ(x₂)` do not commute at timelike separation, and the symbol `T` has to be put in by hand. In the path integral the fields are integration variables, numbers that commute. The slicing puts each field on its own time slice, and the chain of slices runs from early to late, so the field at the earlier time automatically stands to the right. Operator ordering, much of the labour of canonical quantization, becomes the order of integration variables, which do not care.

So a path-integral correlator `⟨φ(t)φ(0)⟩` is symmetric under `t → −t`. It cannot be a plain product of Heisenberg operators, which gives `e^{−iωt}` for one sign of `t` and its conjugate for the other; it is the time-ordered product, `e^{−iω|t|}/(2ω)` for an oscillator of frequency `ω` (the quantum field theory book, Example 4.1, found `⟨0|x(1)x(0)|0⟩ = e^{−i}/2`). In Euclidean time the same function is `e^{−ω|τ|}/(2ω)`.

**Example 1.5** (Time ordering comes for free). A field in zero space dimensions is one oscillator, and its lattice is a chain in Euclidean time. The program builds `free_field_kernel((400,), 1.0, 0.05)`, a periodic time lattice of spacing `a = 0.05` and length `T = 20`, inverts it, and compares one row with the closed-form lattice propagator `a cosh(m̂(N/2 − n))/(2 sinh m̂ sinh(Nm̂/2))` (derived in [§2.3.1](02-euclidean-lattice.md#231-the-lattice-action-and-its-propagator)), where `cosh m̂ = 1 + m²a²/2`, and with the continuum `e^{−ω|τ|}/(2ω)`:

```text
--- Example 1.5: Time ordering comes for free
oscillator omega = 1.0 on a periodic time lattice, a = 0.05, N = 400 (T = 20)
    tau    G(tau) = A^-1    G(-tau)       lattice closed form    e^(-omega|tau|)/(2 omega)
    0.0   0.49984383     0.49984383    0.49984383             0.50000000
    0.5   0.30318639     0.30318639    0.30318639             0.30326533
    1.0   0.18390142     0.18390142    0.18390142             0.18393972
    2.0   0.06766060     0.06766060    0.06766060             0.06766764
  lattice frequency m-hat/a = 0.99989586
```

The columns `G(τ)` and `G(−τ)` agree to every digit: the integral knows only `|τ|`. The lattice values match the closed form to rounding, and the continuum to within `1.6×10⁻⁴`, an artefact of relative order `(ma)² = 0.0025`: the lattice frequency `m̂/a` falls short of `ω` by `(ma)²ω/24 ≈ 10⁻⁴`. At `τ = 0` the correlator is `⟨x²⟩ = 1/(2ω)`, the ground-state spread of an oscillator; the long `T = 20` makes the wrap-around `e^{−ωT}` negligible, which is how a long Euclidean time selects the ground state ([Chapter 2](02-euclidean-lattice.md)).

#### Exercises

**Exercise 1.4.** How many integration variables does a scalar field on a `32³ × 64` lattice have? How many bytes would the dense matrix `free_field_kernel` builds occupy for it, in double precision? What does this say about how lattice codes must store `A`?

<details><summary>Answer</summary>

`32³ × 64 = 2 097 152` variables. The dense matrix has `(2.1×10⁶)²` entries of 8 bytes, about 35.2 TB. Each row has only `2d + 1 = 9` nonzero entries, so lattice codes never store `A`: they apply it by visiting neighbours and invert it iteratively, or by a fast Fourier transform as `lattice_propagator_fourier` does.

</details>

**Exercise 1.5.** Starting from `Z[J] = ∫Dφ exp(i∫(ℒ + Jφ))`, show that `(−iδ/δJ(x))(−iδ/δJ(y))Z[J]/Z[0]` at `J = 0` is the integral of `φ(x)φ(y)e^{iS}` divided by the integral of `e^{iS}`. Why is the factor `−i` needed and not `+i`?

<details><summary>Answer</summary>

`δ/δJ(x)` of `exp(i∫Jφ)` brings down `iφ(x)`. Two derivatives bring down `(iφ(x))(iφ(y)) = −φ(x)φ(y)`, and the two factors `−i` multiply this by `(−i)² = −1`, leaving `φ(x)φ(y)`. With `+i` each insertion would come out as `(+i)(iφ) = −φ`, the wrong sign for an odd number of fields.

</details>

**Exercise 1.6.** Replace the periodic chain of Example 1.4 by an open chain of 8 sites, the matrix `tridiag(−1, 2 + m², −1)`, which is the field with `φ = 0` just outside both ends. Is `G(0, 1)` still equal to `G(3, 4)`? Is `G` still symmetric?

<details><summary>Answer</summary>

No: the program gives `G(0, 1) = 0.37131295` and `G(3, 4) = 0.56914206`. Without periodicity `G` depends on position as well as separation; fluctuations are suppressed near the clamped ends. `G` is still symmetric, because the inverse of a symmetric matrix is symmetric.

</details>


## 1.2 Gaussian Integrals in N Dimensions

Every exact result of this chapter, and every Feynman rule of [Chapter 3](03-generating-functional.md), is one integral:

    ∫ dᴺx exp(−½ xᵀAx + Jᵀx) = (2π)^{N/2} (det A)^{−1/2} exp(½ JᵀA⁻¹J),

for a real symmetric, positive definite `N × N` matrix `A` and a real vector `J`. This sub chapter proves it and extracts its moments. The `x_i` stand for the values of a field at the sites of a lattice, `A` for the kinetic operator and `J` for the source, but nothing in the mathematics depends on that reading.

### 1.2.1 One Variable, Then Many

The proof has three steps: complete the square, rotate to the eigenbasis of `A`, and multiply one-dimensional integrals.

#### Completing the Square

For one variable and `a > 0`, write the exponent as a perfect square plus a remainder,

    −½ax² + Jx = −½a(x − J/a)² + J²/(2a).

Shift the integration variable to `y = x − J/a`; the range is still the whole real line, so

    ∫ dx e^{−½ax² + Jx} = e^{J²/(2a)} ∫ dy e^{−½ay²} = √(2π/a) e^{J²/(2a)}.

The last integral is the square root of `∫∫dy dy′ e^{−½a(y² + y′²)}`, which in polar coordinates is `2π/a`. Two features carry over to `N` dimensions unchanged. The source only *shifts* the Gaussian, to centre `J/a`, and multiplies it by `e^{J²/(2a)}`. And the width of the Gaussian, `1/√a`, appears as the prefactor: a stiff variable (large `a`) fluctuates little and contributes a small factor.

**Example 1.6** (One variable: completing the square). The module's `gaussian_integral_grid` evaluates the integral by brute force, summing the integrand at equally spaced points of `[−10, 10]` with weight `h`. For `a = 2` and `J = 0.6` the program compares it with the closed form, and then coarsens the grid:

```text
--- Example 1.6: One variable: completing the square
a = 2.0, J = 0.6: sqrt(2 pi/a) e^(J^2/2a) = 1.93937342, grid of 61 points = 1.93937342
  points   h       relative error   aliasing estimate 2 e^(-2 pi^2/(a h^2)) cos(2 pi (J/a)/h)
    11   2.000   +9.966e-02       +9.966e-02
    21   1.000   -3.197e-05       -3.197e-05
    31   0.667   -4.315e-10       -4.315e-10
```

With 61 points the sum is exact to all digits shown, and the table explains why. For a smooth function that decays at both ends, the error of the equal-weight sum is pure *aliasing*: by the Poisson summation formula, the sum equals the integral plus the Fourier transform of the integrand at the frequencies `2πk/h`, `k = ±1, ±2, …`. For a Gaussian that transform is a Gaussian, `e^{−2π²k²/(ah²)}`, with a phase set by the centre `J/a`. The prediction matches the measured error to all four digits, and it falls faster than any power of `h`.

#### Rotating to the Eigenbasis

For `N` variables the square is completed in the same way. Let `x* = A⁻¹J`. Then

    −½xᵀAx + Jᵀx = −½(x − x*)ᵀA(x − x*) + ½JᵀA⁻¹J,

which you can check by expanding the right side and using `Aᵀ = A`. Shift to `y = x − x*`. The remaining integral `∫dᴺy e^{−½yᵀAy}` decouples in the eigenbasis of `A`. A real symmetric matrix has real eigenvalues `λ_i` and an orthogonal matrix of eigenvectors `O`, with `A = OᵀΛO`. In the rotated variables `z = Oy` the quadratic form is `Σ_i λ_i z_i²`, and a rotation has Jacobian 1. So

    ∫dᴺy e^{−½yᵀAy} = Π_i ∫dz_i e^{−½λ_i z_i²} = Π_i √(2π/λ_i) = (2π)^{N/2} (det A)^{−1/2}.

Positive definiteness, `λ_i > 0` for all `i`, is exactly what makes each factor converge. A negative eigenvalue, such as a mass term with the wrong sign produces, makes the integral diverge, and [Chapter 8](08-effective-potential.md) expands around the true minima instead. A zero eigenvalue, such as the constant mode of a massless field on a periodic lattice, makes it infinite and leaves `A` without an inverse; gauge fields ([Chapter 9](09-gauge-theories.md)) and instantons ([Chapter 11](11-anomalies-instantons.md#1132-the-dilute-instanton-gas)) have such zero modes, and they must be separated out before the Gaussian formula applies. The picture is a ball shaken in an `N`-dimensional valley: along each principal axis the valley has its own stiffness `λ_i`, the fluctuation along that axis has variance `1/λ_i`, and `(det A)^{−1/2}` is the product of the widths, the volume the fluctuations explore.

**Example 1.7** (Three variables: the course's worked example). For

    A = [[2, 0.5, 0], [0.5, 1.5, 0.3], [0, 0.3, 1]],     J = (0.3, −0.2, 0.5),

the program evaluates the integral three ways: the product of the one-dimensional factors `√(2π/λ_i)` over the eigenvalues, the module's closed form `gaussian_integral_closed`, and the grid sum `gaussian_integral_grid` on `61³` points:

```text
--- Example 1.7: Three variables: the course's worked example
A = [[2, 0.5, 0], [0.5, 1.5, 0.3], [0, 0.3, 1]], J = (0.3, -0.2, 0.5)
  eigenvalues of A: 0.81168781, 1.35972886, 2.32858333
  det A = 2.570000, J.A^-1.J = 0.43556420
  product of sqrt(2 pi/lambda_i) times exp(J.A^-1.J/2) = 12.21475627
  closed form (2 pi)^(3/2) det(A)^(-1/2) exp(J.A^-1.J/2) = 12.21475627
  equal-weight sum, 61^3 points on [-10, 10]^3          = 12.21475627
```

The determinant by cofactors is `2(1.5 − 0.09) − 0.5(0.5) = 2.57`, the product of the three eigenvalues. All three methods give `Z = 12.21475627`. The grid sum knows nothing about eigenvalues or determinants; it adds up 226 981 numbers. That it agrees to ten digits is the whole proof of the formula, done by a computer.

#### Only the Symmetric Part Counts

A quadratic form `xᵀBx` with a non-symmetric `B` is the same function as `xᵀSx` with the symmetric part `S = (B + Bᵀ)/2`, because the antisymmetric part `(B − Bᵀ)/2` gives `Σ_ij x_i x_j (b_ij − b_ji)/2 = 0`: each term cancels against its transpose. Ordinary numbers commute, so `x_i x_j = x_j x_i`, and an antisymmetric matrix is invisible to them. This technicality becomes the first visible difference between bosons and fermions in [§1.4.2](#142-determinants-propagators-and-pfaffians), where the variables anticommute and the antisymmetric part is no longer invisible.

**Example 1.8** (Only the symmetric part of A counts). For the non-symmetric `B = [[2, 1], [0, 1.5]]` the program runs the course's first version of the grid sum, which accepted any matrix (`first_version_gaussian_integral_grid` in `ch01.py`, copied verbatim), and compares it with the closed form for the symmetric part:

```text
--- Example 1.8: Only the symmetric part of A counts
B = [[2, 1], [0, 1.5]] (not symmetric), J = (0.3, -0.2)
  grid sum with B                         = 3.98316453
  closed form with (B + B^T)/2 = [[2, 0.5], [0.5, 1.5]] = 3.98316453
  det B = 3.0000, det (B + B^T)/2 = 2.7500
```

The integral is `(2π)(det S)^{−1/2}e^{…}` with `det S = 2.75`, not `det B = 3`. A formula written with `det B` would be off by a factor `√(2.75/3) = 0.957`, about 4%. The module's `gaussian_integral_closed` refuses a non-symmetric matrix for this reason, with a `ValueError`. Its first version of the grid sum accepted any matrix and silently symmetrized it; `qfd.py` now has the fix, and `gaussian_integral_grid` raises the same `ValueError`, which the program checks.

#### Exercises

**Exercise 1.7.** Evaluate `Z = ∫d²x exp(−½xᵀAx + Jᵀx)` for `A = [[2, 1], [1, 2]]` and `J = (1, 0)` in closed form, and check it with `gaussian_integral_grid`.

<details><summary>Answer</summary>

`A⁻¹ = (1/3)[[2, −1], [−1, 2]]`, so `JᵀA⁻¹J = 2/3`, and `det A = 3`. Then `Z = (2π/√3) e^{1/3} = 5.062722`. The grid on `[−12, 12]²` with 201 points per axis gives the same value.

</details>

**Exercise 1.8.** Without a computer, give `∫d³x exp(−½xᵀAx)` for `A = diag(1, 4, 9)`.

<details><summary>Answer</summary>

The variables decouple: `√(2π)·√(2π/4)·√(2π/9) = (2π)^{3/2}/6 = 2.62493499`. The determinant is `36`, and its square root `6` is the product of the widths `1, 1/2, 1/3` inverted.

</details>

**Exercise 1.9.** Show that `ln Z(J) = const + ½JᵀA⁻¹J` implies that the mean of `x` under the normalized weight is `A⁻¹J` and that the covariance does not depend on `J`.

<details><summary>Answer</summary>

`∂ ln Z/∂J_i = (A⁻¹J)_i = ⟨x_i⟩_J`, and `∂² ln Z/∂J_i∂J_j = (A⁻¹)_ij`, which is the covariance and has no `J` left in it. The source moves the Gaussian without changing its shape, as in one dimension.

</details>

### 1.2.2 Moments and Wick's Theorem

The value of `Z` is one number. The physics is in its moments, the averages `⟨x_i x_j …⟩` under the normalized weight `e^{−½xᵀAx}/Z(0)`, which on a lattice are the correlation functions of the field.

#### The Source as a Knob

Differentiating `Z(J)` with respect to `J_i` brings down a factor `x_i`, so

    ⟨x_{i₁} … x_{i_n}⟩ = (1/Z(0)) ∂ⁿZ/∂J_{i₁}…∂J_{i_n} |_{J=0}.

The source is a knob. Turn it at site `i` and the response of `Z` tells you about `x_i`; turn it at two sites and the joint response tells you how they move together. Since `Z(J)/Z(0) = exp(½JᵀA⁻¹J)` exactly, the two-point moment is

    ⟨x_i x_j⟩ = (A⁻¹)_ij ≡ G_ij.

The covariance of the Gaussian is the inverse of its matrix. A stiff direction, with a large eigenvalue of `A`, has a small variance; a soft one has a large variance. In field language: *the propagator is the inverse of the kinetic operator.* This one sentence is the free-field content of the path integral.

**Example 1.9** (The source is a knob: mean and covariance). The grid sum of Example 1.7 also returns the mean `⟨x_i⟩` and the second moments `⟨x_i x_j⟩` of the normalized weight. The program compares the mean with `A⁻¹J` and the covariance with `A⁻¹`:

```text
--- Example 1.9: The source is a knob: mean and covariance
  <x_i> on the grid:  0.23268482  -0.33073930  0.59922179
  A^-1 J:             0.23268482  -0.33073930  0.59922179
  covariance <x_i x_j> - <x_i><x_j> on the grid, row by row:
    0.54863813  -0.19455253  0.05836576
    -0.19455253  0.77821012  -0.23346304
    0.05836576  -0.23346304  1.07003891
  A^-1, row by row:
    0.54863813  -0.19455253  0.05836576
    -0.19455253  0.77821012  -0.23346304
    0.05836576  -0.23346304  1.07003891
```

The agreement is better than `10⁻¹⁰` in every entry. The signs tell a story: `A₁₂ = 0.5 > 0` penalizes `x₁` and `x₂` having the same sign, so they are anticorrelated, `G₁₂ < 0`. Variables 1 and 3 are not coupled directly (`A₁₃ = 0`), yet `G₁₃ ≠ 0`. They are correlated *through* variable 2, as distant sites of a lattice field are correlated through the sites between them: the inverse of a sparse matrix is dense, and a local action produces correlations at a distance.

#### Pairings

Higher moments follow from differentiating `exp(½JᵀGJ)` more times. Each derivative either brings down a factor `(GJ)_i` from the exponent or differentiates a factor brought down earlier, producing a `G_ij`. At `J = 0` only terms in which every `J` has been differentiated away survive, which means every index has been paired with another by a `G`. So

    ⟨x_i x_j x_k x_l⟩ = G_ij G_kl + G_ik G_jl + G_il G_jk,

and in general a `2n`-point moment is the sum over all ways of splitting the indices into pairs, with a factor `G` for each pair. Odd moments vanish. This is Wick's theorem, with no operators, no normal ordering and no contractions; the quantum field theory book, §5.2.3, showed the one-variable version. Each pairing is a Feynman diagram of the free theory: a set of lines, each line a propagator.

**Example 1.10** (Four-point moments are sums over pairings). The module's `gaussian_moment_grid` computes `⟨Π x_i^{p_i}⟩` on the grid, and `wick_pairings(4)` lists the pairings of four labels. The program checks two moments of the matrix of Example 1.7:

```text
--- Example 1.10: Four-point moments are sums over pairings
  <x1^2 x2^2>   grid 0.50265712   G11 G22 + 2 G12^2     = 0.50265712
  <x1 x2 x3^2>  grid -0.23543127   G12 G33 + 2 G13 G23   = -0.23543127
  the pairings of four labels: [[(0, 1), (2, 3)], [(0, 2), (1, 3)], [(0, 3), (1, 2)]]
```

For `⟨x₁x₁x₂x₂⟩` the three pairings are `(11)(22)`, `(12)(12)` and `(12)(12)`, which gives `G₁₁G₂₂ + 2G₁₂²`. Repeated labels make some pairings equal, and the count of equal terms is the first appearance of the symmetry factors of Feynman diagrams.

#### Counting and the Connected Part

How many pairings are there? Field 1 can pair with any of the other `2n − 1`; then the first unpaired field can pair with any of the remaining `2n − 3`; and so on. The number is `(2n − 1)!! = (2n − 1)(2n − 3)⋯1`. The module's `wick_pairings(n)` enumerates them by exactly this recursion.

There is a second way to say Wick's theorem, through `ln Z`. Because `ln Z(J) = const + ½JᵀGJ` is exactly quadratic, all of its derivatives beyond the second vanish. These derivatives are the *cumulants*, or connected correlators, so a Gaussian has no connected correlations beyond the covariance. An interaction is precisely what produces a nonzero connected four-point function, the scattering of two particles.

**Example 1.11** (Counting pairings, and the connected part). The program counts the pairings for up to 12 fields and computes the moments of one variable with `a = 2`:

```text
--- Example 1.11: Counting pairings, and the connected part
  n    len(wick_pairings(n))   (n - 1)!!
   2                      1           1
   4                      3           3
   6                     15          15
   8                    105         105
  10                    945         945
  12                  10395       10395
  one variable, a = 2: <x^2> = 0.50000000, <x^4> = 0.75000000, <x^6> = 1.87500000
  connected four-point part <x^4> - 3<x^2>^2 = 0.00000000
```

For one variable every pairing gives the same `G = 1/a`, so `⟨x^{2n}⟩ = (2n − 1)!!/aⁿ`: `1/2`, `3/4` and `15/8`. The connected four-point function `⟨x⁴⟩ − 3⟨x²⟩²` vanishes, as it must. The factorial growth is a warning: in [Chapter 3](03-generating-functional.md) the `n`-th order of perturbation theory brings `4n` fields from `n` vertices, of order `(4n − 1)!!` pairings, and the series in the coupling diverges.

#### Exercises

**Exercise 1.10.** Prove that a `2n`-point Gaussian moment has `(2n − 1)!!` Wick pairings, and count them for 8 fields.

<details><summary>Answer</summary>

Field 1 pairs with one of the `2n − 1` others, and the remaining `2n − 2` fields pair recursively: `P(2n) = (2n − 1)P(2n − 2)` with `P(2) = 1`, so `P(2n) = (2n − 1)(2n − 3)⋯1`. For 8 fields this is `7·5·3·1 = 105`, the number of lists `wick_pairings(8)` returns.

</details>

**Exercise 1.11.** For the matrix of Example 1.7, predict `⟨x₁⁴⟩` from Wick's theorem and check it with `gaussian_moment_grid(A, (4, 0, 0))`.

<details><summary>Answer</summary>

All three pairings of `x₁x₁x₁x₁` give `G₁₁²`, so `⟨x₁⁴⟩ = 3G₁₁² = 3(0.54863813)² = 0.90301140`, as the grid confirms. A single component of a multivariate Gaussian is a one-dimensional Gaussian with variance `G₁₁`.

</details>

**Exercise 1.12.** Write `⟨x₁²x₂²x₃²⟩` as a sum over the 15 pairings of the labels `(1, 2, 3, 1, 2, 3)`, group equal terms, and evaluate it for the matrix of Example 1.7.

<details><summary>Answer</summary>

Grouping gives `G₁₁G₂₂G₃₃ + 2G₁₁G₂₃² + 2G₂₂G₁₃² + 2G₃₃G₁₂² + 8G₁₂G₂₃G₁₃`, which has `1 + 2 + 2 + 2 + 8 = 15` terms. The program sums the 15 pairings directly and gets `0.62417991`, equal to the grid moment. The term with coefficient 8 is a closed triangle of propagators `1 → 2 → 3 → 1`; the others are a propagator loop at one site times a line between the other two, or three loops.

</details>


## 1.3 The Free Field

The Gaussian integral of [Sub chapter 1.2](#12-gaussian-integrals-in-n-dimensions), read with `x_i → φ(x)` and sums turned into integrals, is the path integral of a free field. The inverse of its quadratic form is the Feynman propagator, and its source term describes the exchange of a quantum. The sub chapter ends where the translation breaks, at the oscillating Minkowski integral.

### 1.3.1 The Propagator Is the Inverse of the Kinetic Operator

For the free real scalar field the Lagrangian density is `ℒ = ½∂_μφ∂^μφ − ½m²φ²`. The task is to bring `iS = i∫d⁴x ℒ` into the form `−½φAφ`.

#### Integrating by Parts

Integrate the kinetic term by parts, dropping the boundary term for fields that vanish at infinity:

    ∫d⁴x ½∂_μφ∂^μφ = −∫d⁴x ½φ ∂²φ,     ∂² = ∂_μ∂^μ = ∂_t² − ∇².

So `iS = −½∫d⁴x φ [i(∂² + m²)] φ`, a quadratic form with the operator `A = i(∂² + m²)` playing the part of the matrix. The source term `i∫Jφ` is the linear term, with `J → iJ`. On a lattice the same step is summation by parts: `Σ(φ_{x+1} − φ_x)² = φᵀ(−Δ_lat)φ`, exact and without boundary terms on a periodic lattice.

**Example 1.12** (The lattice action is a quadratic form). The program draws a random field (seed 1) and evaluates the Euclidean action as the sum over links and sites of [§1.1.2](#112-fields-as-many-degrees-of-freedom) and as `½φᵀAφ` with the module's matrix, on an `8×8` lattice and on a `4×4×4` lattice with spacing `a = 0.5`:

```text
--- Example 1.12: The lattice action is a quadratic form
random field (seed 1), S = 1/2 phi.A.phi against the sum over links and sites:
  8x8, m = 0.5, a = 1:       quadratic form 95.51927591   link sum 95.51927591
  4x4x4, m = 1, a = 0.5:     quadratic form 84.63812565   link sum 84.63812565
```

The two agree to rounding. The factor `a^{d−2}` is the measure `a^d` of the sum over sites times `1/a²` from each squared difference quotient; [Chapter 12](12-lattice-field-theory.md) keeps track of such powers of `a` in the continuum limit.

#### The Feynman iε Makes the Gaussian Converge

In momentum space the operator `A = i(∂² + m²)` is diagonal. A plane wave `e^{−ip·x}` has `∂² → −p²`, so each mode `φ̃(p)` sees the number

    A(p) = i(m² − p²) = −i(p² − m²).

This is purely imaginary, so the Gaussian of each mode does not decay. The cure is the Feynman prescription of the quantum field theory book, §4.3.2: replace `m² → m² − iε`. Then

    A(p) = −i(p² − m² + iε) = ε − i(p² − m²),

whose real part `ε` is positive: the Feynman `iε` is precisely what makes `Re A > 0`. Inverting gives the propagator,

    D_F(x − y) = A⁻¹ = ∫ d⁴p/(2π)⁴ i e^{−ip·(x−y)}/(p² − m² + iε),

and the `N`-dimensional formula with `J → iJ` gives the generating functional of the free field,

    Z₀[J] = Z₀[0] exp(−½ ∫d⁴x d⁴y J(x) D_F(x − y) J(y)).

Two derivatives `(−iδ/δJ)` give `⟨0|Tφ(x)φ(y)|0⟩ = D_F(x − y)`, obtained here without a mode expansion or a contour argument. The `iε` that the operator formalism needed to select time ordering is the `ε` the path integral needs to exist.

**Example 1.13** (One Minkowski mode: the propagator i/(a + i eps)). One mode with weight `exp(iax²/2 − εx²/2)`, `a = p² − m²`, has variance `1/(ε − ia) = i/(a + iε)`, the integrand of `D_F`. The program computes it by the trapezoid rule on `[−60, 60]` with `ε = 0.1`, off shell on either side and on shell:

```text
--- Example 1.13: One Minkowski mode: the propagator i/(a + i eps)
weight exp(i a x^2/2 - eps x^2/2), eps = 0.1; <x^2> by the trapezoid rule on [-60, 60]
     a     <x^2> quadrature          i/(a + i eps)
  +1.25   0.063593 + 0.794913i    0.063593 + 0.794913i
  -1.25   0.063593 - 0.794913i    0.063593 - 0.794913i
  +0.00   10.000000 + 0.000000i    10.000000 + 0.000000i
```

Off shell, the variance is close to `i/a`. On shell, `a = 0`, the mode's weight is `e^{−εx²/2}` alone, and its variance is `1/ε = 10`, which grows without bound as `ε → 0`. That is the pole of the propagator. A particle that can propagate freely is a mode with no restoring force in the Minkowski weight, a flat direction of the integral, and only the `iε` keeps its fluctuation finite.

#### The Lattice Propagator

On the Euclidean lattice nothing needs rescuing: `A = −Δ_lat + m²` is real and positive definite for `m > 0`. Its inverse is the Euclidean propagator, and because `A` is diagonal in momentum space, the inverse is a momentum sum,

    G(x) = ⟨φ_x φ_0⟩ = (1/V) Σ_p e^{ip·x}/(m² + p̂²),     p̂² = Σ_μ 4 sin²(p_μ/2),

with `V` the number of sites and `p_μ = 2πk_μ/L_μ`. This is the continuum `∫d^dp/(2π)^d e^{ip·x}/(p² + m²)` with two changes. The momentum is restricted to the Brillouin zone `−π < p_μ ≤ π`, an ultraviolet cutoff at `π/a`, and `p²` is replaced by `p̂² = p² − p⁴/12 + …`, which differs from it at the zone edge (`4` instead of `π²`). The module's `lattice_propagator_fourier` evaluates the sum with an inverse FFT.

**Example 1.14** (The lattice propagator: A^-1 equals the momentum sum). On the `8×8` lattice with `m = 0.5` the program inverts the `64×64` matrix and compares a row with the momentum sum, written out explicitly as a double sum over the 64 momenta:

```text
--- Example 1.14: The lattice propagator: A^-1 equals the momentum sum
free scalar field, 8x8 periodic lattice, m = 0.5 (lattice units, a = 1):
  G(0,0): A^-1 0.38550119   momentum sum 0.38550119
  G(1,0): A^-1 0.15959501   momentum sum 0.15959501
  G(1,1): A^-1 0.10617628   momentum sum 0.10617628
  G(4,4): A^-1 0.02737348   momentum sum 0.02737348
  sum over all sites of G(x) = 4.00000000 = 1/m^2
```

The inverse of the kinetic operator and the momentum sum agree on every site to `10⁻¹²`, and with `lattice_propagator_fourier` too. The correlation falls from `0.386` at the origin to `0.027` at `(4, 4)`, the farthest point of the torus. The last line is a sum rule: summing `G(x)` over all sites projects onto `p = 0`, where the propagator is `1/m² = 4`, a useful check of any propagator code.

#### Exercises

**Exercise 1.13.** Show by completing the square in the functional integral that `Z₀[J] = Z₀[0] exp(−½∫JD_FJ)`, starting from `iS + i∫Jφ = −½φAφ + i∫Jφ` with `A = i(∂² + m² − iε)`. Verify that `(∂² + m²)D_F(x) = −iδ⁴(x)`.

<details><summary>Answer</summary>

The `N`-dimensional formula with `J → iJ` gives `exp(½(iJ)A⁻¹(iJ)) = exp(−½JA⁻¹J)`, so `D_F = A⁻¹`. Then `A D_F = δ⁴` reads `i(∂² + m² − iε)D_F = δ⁴`, that is `(∂² + m²)D_F = −iδ⁴` as `ε → 0`, the equation of the quantum field theory book, Exercise 4.19. In momentum space, `∂² → −p²` gives `D̃_F = i/(p² − m² + iε)`.

</details>

**Exercise 1.14.** Expand `p̂² = 4 sin²(p/2)` in powers of `p`, and evaluate it at `p = π/4`. How large is the lattice artefact for a mode with eight sites per wavelength?

<details><summary>Answer</summary>

`4 sin²(p/2) = 2(1 − cos p) = p² − p⁴/12 + p⁶/360 − …`. At `p = π/4`, `p̂² = 0.5857864` against `p² = 0.6168503`, a 5% deficit; the two-term series gives `0.5851416`. Eight sites per wavelength is already coarse. [Chapter 12](12-lattice-field-theory.md) measures and removes these `O(a²)` errors.

</details>

**Exercise 1.15.** Predict `Σ_x G(x)` for a `16×16` lattice with `m = 0.25`, then check it with `lattice_propagator_fourier`.

<details><summary>Answer</summary>

The sum over sites picks out `p = 0`, so `Σ_x G(x) = 1/m² = 16` exactly, on any lattice size; the program prints `16.000000`. The sum rule holds whatever the shape of `G`, because it is the statement `A·(constant) = m²·(constant)`.

</details>

### 1.3.2 Sources and the Exchange of a Quantum

The exponent of `Z₀[J]` is bilinear in the source. That simple fact contains the origin of forces in field theory.

#### W[J] Is Bilinear

Define `W[J] = ln Z[J]/Z[0]`. In the Euclidean lattice theory, with weight `e^{−½φᵀAφ + Jᵀφ}`, the Gaussian formula gives exactly

    W[J] = ½ JᵀGJ = ½ Σ_{x,y} J_x G(x − y) J_y.

For two point sources of unit strength at `x₁` and `x₂`, the double sum has four terms:

    W = ½[G(0) + G(0)] + G(x₁ − x₂) = G(0) + G(x₁ − x₂).

The diagonal terms are each source interacting with its own field, a self-energy independent of where the sources are. The cross term `G(x₁ − x₂)` is a Feynman diagram with one line, a quantum emitted by one source and absorbed by the other. In `e^{W}` it appears to every power, `Σ_n G(x₁ − x₂)ⁿ/n!`: the exchange of `n` identical quanta.

**Example 1.15** (Two sources exchange a quantum). The program places unit sources at `(0, 0)` and `(3, 0)` on the `8×8` lattice and computes `W` three ways: from the ratio of two 64-dimensional Gaussian integrals with `gaussian_integral_closed`, from `½JᵀA⁻¹J`, and from the propagator values:

```text
--- Example 1.15: Two sources exchange a quantum
two unit sources at (0,0) and (3,0) on the 8x8 lattice, m = 0.5:
  W = ln Z[J]/Z[0] from the 64-dimensional closed form = 0.43565355
  1/2 J.A^-1.J = 0.43565355
  G(0,0) + G(3,0) = 0.38550119 + 0.05015236 = 0.43565355
```

The self-energy `G(0) = 0.386` dominates. The exchange term `G(3, 0) = 0.050` is what changes when the sources move, and it is the only part with physical consequences, as the next example shows.

#### A Static Force of Range 1/m

Let the two sources sit still for a long time `T`: `J(t, x) = δ_{x,0} + δ_{x,r}` for every time slice. In Euclidean signature a state of energy `E` evolves by `e^{−ET}`, so the energy of the pair is `E(r) = −W/T`. Summing the propagator over the time separation projects it onto `p₀ = 0`:

    E(r) = −G̃(0) − G̃(r),     G̃(r) = Σ_t G(t, r).

The interaction energy is `E_int(r) = −G̃(r)`. On an infinite lattice with one space dimension, `G̃(r) = e^{−m̂r}/(2 sinh m̂)` with `cosh m̂ = 1 + m²/2`; in the continuum and in three space dimensions the same construction gives `−e^{−mr}/(4πr)`. That is Yukawa's potential (1935), the original model of the nuclear force: a massive quantum exchanged between two sources gives an attraction of range `1/m`.

**Example 1.16** (A static force of range 1/m). The program takes a `32×64` lattice, time by space, with `m = 0.5`, sums `G(t, r)` over `t`, and compares the interaction energy with the closed-form periodic propagator of a 64-site chain:

```text
--- Example 1.16: A static force of range 1/m
two static sources on a 32x64 lattice (time x space), m = 0.5, m-hat = 0.49493292
   r   E_int = -sum_t G(t, r)    closed form -cosh(m-hat(L/2 - r))/(...)   ratio E(r+1)/E(r)
   1   -0.59141031              -0.59141031                            0.60961180
   2   -0.36053070              -0.36053070                            0.60961180
   3   -0.21978377              -0.21978377                            0.60961180
   4   -0.13398278              -0.13398278                            0.60961180
   5   -0.08167748              -0.08167748                            0.60961180
  e^(-m-hat) = 0.60961180; infinite-lattice form -e^(-m-hat r)/(2 sinh m-hat) at r = 1: -0.59141031
```

The interaction energy is negative and rises towards zero as the sources separate, so the force pulls them together: scalar exchange between like sources is *attractive*. Each step in `r` multiplies it by `e^{−m̂} = 0.6096`, a pure exponential with decay rate `m̂ = 0.4949`, slightly less than `m = 0.5` because of the lattice. The wrap-around of the 64-site chain is below `10⁻¹¹`, so the infinite-lattice form agrees to all digits shown. The heavier the exchanged quantum, the shorter the range: massless photons give the long-range Coulomb force, and pions, with `1/m ≈ 1.4 fm`, give the nuclear force its range.

#### Exercises

**Exercise 1.16.** For a source and an "antisource", `J = δ_{x,0} − δ_{x,r}`, what is the sign of the interaction energy? Why does electromagnetism, where like charges repel, not contradict the result that like scalar sources attract?

<details><summary>Answer</summary>

The cross term of `½JᵀGJ` changes sign, so `E_int(r) = +G̃(r)`, positive and falling with distance: opposite scalar charges repel. In electromagnetism the exchanged field is a vector, and the time component of its propagator, `−g₀₀/k²`, has the opposite sign, so like charges repel. Spin-2 graviton exchange is attractive again: the sign of a static force alternates with the spin of the exchanged quantum.

</details>

**Exercise 1.17.** For `m = 0.25`, compute `m̂`, the factor `e^{−m̂}` by which the static interaction falls per site, and the range `1/m̂`. Check the ratio on a `32×128` lattice.

<details><summary>Answer</summary>

`m̂ = 2 arcsinh(m/2) = 0.24935349`, so `e^{−m̂} = 0.77930445` and the range is `4.010` sites. Equivalently `cosh m̂ = 1 + m²/2`. The program finds the same ratio `G̃(4)/G̃(3)` on the `32×128` lattice to `10⁻⁶`.

</details>

**Exercise 1.18.** Three unit sources sit at `(0, 0)`, `(3, 0)` and `(3, 3)` on the `8×8` lattice of Example 1.15. Write `W` in terms of `G`, and evaluate it.

<details><summary>Answer</summary>

`W = ½Σ_{ij}G(x_i − x_j) = (3/2)G(0) + G(3, 0) + G(0, 3) + G(3, 3)`: three self-energies and one exchange per pair. The program gives `W = 0.70984549` both ways. The energy of many static sources is a sum of pair potentials, with no three-body term, because `W` is exactly bilinear in a free theory.

</details>

### 1.3.3 Where It Fails: The Minkowski Integral Oscillates

The formulas of this sub chapter treat the Minkowski exponent as if it were a convergent Gaussian. It is not, and seeing exactly how it fails explains why every later chapter works in Euclidean signature.

#### One Mode, Truncated

Each mode of the free field contributes an integral `∫dx e^{iax²/2}`; take `a = 1`. The integrand has modulus 1 everywhere, so the integral is not absolutely convergent. It converges only conditionally, because the phase turns ever faster and neighbouring half-periods cancel. Truncated at `±L`,

    I(L) = ∫_{−L}^{L} e^{ix²/2} dx → √(2π) e^{iπ/4}     (L → ∞),

the Fresnel integral of the advanced quantum mechanics book, §8.1.1. The module's `fresnel_truncated(L, eps)` evaluates `I(L)` through the complex error function, `√(2π/α) erf(L√(α/2))` with `α = ε − i`.

**Example 1.17** (One Minkowski mode, truncated). The program evaluates `I(L)` for `L = 5, 10, 20`, checks each value against SciPy's Fresnel integrals `2√π(C + iS)` at `L/√π`, and compares the distance from the limit with `2/L`:

```text
--- Example 1.17: One Minkowski mode, truncated
I(L) = int_{-L}^{L} exp(i x^2/2) dx;  I(inf) = sqrt(2 pi) e^(i pi/4) = 1.772454 + 1.772454i
     L    I(L)                    |I - I(inf)|   2/L       int |integrand|
     5    1.730432 + 1.376194i    0.39848      0.40000   10
    10    1.718068 + 1.580042i    0.19995      0.20000   20
    20    1.685004 + 1.723954i    0.10000      0.10000   40
```

Doubling `L` halves the error and doubles the integral of the modulus. In the complex plane, `I(L)` spirals around its limit, the Cornu spiral of optics, and the spiral closes only as `2/L`. Compare Example 1.6, where the Euclidean integral was exact to `10⁻¹⁶` once the grid covered the Gaussian. Here the value is the limit of a cancellation between ever larger contributions, and a product of infinitely many such modes defines nothing (Exercise 1.20). With every route weighted by a pure phase, the sum over routes is a delicate interference pattern that cannot be summed by brute force.

#### Damping the Mode, or Rotating the Contour

There are two rescues, and they are the same rescue. The first is the Feynman `iε`: give each mode a damping, `e^{(i − ε)x²/2}`, and the integral converges absolutely to `√(2π/(ε − i))`. The price is that the value depends on `ε`, so the limit `ε → 0` must be taken at the end of the calculation, as in every Feynman integral.

The second is to rotate the contour. The integrand `e^{ix²/2}` is analytic, so by Cauchy's theorem the integral along the real axis equals the integral along the ray `x = e^{iπ/4}y`, provided the arcs at infinity that join them contribute nothing (they do not, in the sector between the two rays, because there `Re(ix²) < 0`). On the ray, `ix²/2 = i·i·y²/2 = −y²/2`, and

    ∫dx e^{ix²/2} = e^{iπ/4} ∫dy e^{−y²/2} = √(2π) e^{iπ/4}.

The oscillating Gaussian has become a decaying one. Done to the time coordinate of the field, `t = e^{−iθ}τ` with `θ` turned from 0 to `π/2`, the same rotation turns `iS` into `−S_E` for every mode at once. That is the Wick rotation, and it is the passage to Euclidean field theory of [§2.1.1](02-euclidean-lattice.md#211-rotating-the-time-contour). The `iε` is the first infinitesimal step of the same rotation: `e^{(i − ε)x²/2}` is `e^{iax²/2}` with `a` turned slightly off the real axis.

**Example 1.18** (Damping the mode, or rotating the contour). The program evaluates the damped integral with `ε = 0.01` at `L = 1000`, measures how far its limit lies from the undamped value, and evaluates the rotated contour by the trapezoid rule:

```text
--- Example 1.18: Damping the mode, or rotating the contour
epsilon = 0.01: I(1000) = 1.781249 + 1.763526i;  sqrt(2 pi/(epsilon - i)) = 1.781249 + 1.763526i
  |I_eps(inf) - I(inf)| = 0.012533;  first order (eps/2) sqrt(2 pi) = 0.012533
  rotated contour x = e^(i pi/4) y: e^(i pi/4) int exp(-y^2/2) dy = 1.772454 + 1.772454i
```

With damping, `L = 1000` reaches the limit `√(2π/(ε − i))` to `10⁻¹²`; the tail is suppressed by `e^{−εL²/2}`. The limit is off from the true value by `(ε/2)√(2π)` to first order, since `(ε − i)^{−1/2} = e^{iπ/4}(1 + iε)^{−1/2} ≈ e^{iπ/4}(1 − iε/2)`. The rotated contour gives the exact value from an ordinary, rapidly convergent Gaussian. After the Wick rotation of [Chapter 2](02-euclidean-lattice.md), every integral in this book is a real, damped one.

#### Exercises

**Exercise 1.19.** Integrate the tail `∫_L^∞ e^{ix²/2}dx` by parts to show that `|I(L) − I(∞)| ≈ 2/L`, and compare with the program at `L = 20`.

<details><summary>Answer</summary>

Write `e^{ix²/2} = (1/(ix)) d/dx e^{ix²/2}`. Then `∫_L^∞ e^{ix²/2}dx = [e^{ix²/2}/(ix)]_L^∞ + ∫_L^∞ e^{ix²/2}/(ix²)dx = i e^{iL²/2}/L + O(L⁻³)`, whose modulus is `1/L`. The integrand is even, so there are two equal tails, and `|I(L) − I(∞)| ≈ 2/L`. The program gives `(L/2)|I(L) − I(∞)| = 0.99998` at `L = 20`.

</details>

**Exercise 1.20.** A field with 100 modes, each truncated at `L = 20`, gives a product of 100 factors `I(L)`. Estimate the relative error of the product, and compare with the program.

<details><summary>Answer</summary>

Each factor has a relative error of size `0.1/√(2π) = 0.04`, with a phase that turns with `L²/2`. A hundred such errors compound to a relative error of order 1: the program finds `|Π I(L)/I(∞) − 1| = 0.99`. A real field has infinitely many modes, so truncation is hopeless; only a damping or a rotation, applied to every mode, makes sense of the product.

</details>

**Exercise 1.21.** Why is the contour rotated to `x = e^{+iπ/4}y` and not to `x = e^{−iπ/4}y`? What would the second choice give?

<details><summary>Answer</summary>

On `x = e^{iθ}y` the exponent is `ie^{2iθ}y²/2`, whose real part is `−sin(2θ)y²/2`. It decays for `0 < θ < π/2`, so the rotation from the real axis to `θ = π/4` passes only through sectors where the arcs at infinity vanish. For `θ = −π/4` the exponent is `+y²/2`, and the sector swept, `−π/4 < θ < 0`, is one where the integrand grows; the rotation is not allowed. The direction of the allowed rotation is fixed by the sign of `i` in `e^{iS}`, and it is the same direction as the Feynman `+iε`.

</details>


## 1.4 Grassmann Integration for Fermions

Electrons are fermions. Their field operators anticommute, `{ψ(x), ψ†(y)} = δ³(x − y)` at equal times, and the quantum field theory book, §7.4.1, showed that commutators would give the Dirac field an energy unbounded below. A path integral for fermions needs integration variables that anticommute: Grassmann numbers, with the integration rules of Berezin (1966). This sub chapter builds the algebra with the module's `Grassmann` class and shows that the fermionic Gaussian gives `det A` where the bosonic one gave `(det A)^{−1/2}`.

### 1.4.1 Anticommuting Numbers

A Grassmann algebra with generators `θ₁, …, θ_n` is the set of polynomials in the `θ_i` with ordinary (real or complex) coefficients, multiplied with the rule

    θ_i θ_j = −θ_j θ_i.

#### The Algebra

Setting `i = j` gives `θ_i² = −θ_i²`, so `θ_i² = 0`. Every monomial therefore contains each generator at most once, and the algebra is finite: with `n` generators it has `2ⁿ` basis monomials, one for each subset of the generators. Every function of a single `θ` is linear, `f(θ) = a + bθ`, and the exponential of an even element (a sum of products of two generators) is a finite polynomial; for one pair, `exp(−aθ̄θ) = 1 − aθ̄θ` exactly.

The module's `Grassmann` class stores an element as a dictionary from sorted tuples of generator indices to coefficients. Multiplication concatenates the index tuples of two monomials, drops the product if an index repeats, and otherwise sorts the indices, with a sign `(−1)^{inversions}` for the permutation that sorts them:

```python
seq = list(k1 + k2)
# sign of the permutation that sorts seq (count inversions)
inv = sum(1 for p in range(len(seq)) for q in range(p + 1, len(seq)) if seq[p] > seq[q])
key = tuple(sorted(seq))
out[key] = out.get(key, 0) + (-1) ** inv * v1 * v2
```

Each inversion is one swap of neighbouring generators, and each swap costs a sign. The bookkeeping of signs, the main source of error with fermions by hand, is reduced to counting.

**Example 1.19** (Anticommuting numbers in code). The program multiplies generators and evaluates an exponential:

```text
--- Example 1.19: Anticommuting numbers in code
  theta_0 theta_1 -> {(0, 1): 1.0}
  theta_1 theta_0 -> {(0, 1): -1.0}
  theta_0 theta_0 -> {}
  (theta_0 + theta_1)(theta_0 - theta_1) -> {(0, 1): -2.0}
  exp(theta_0 theta_1 + theta_2 theta_3) -> {(): 1.0, (0, 1): 1.0, (2, 3): 1.0, (0, 1, 2, 3): 1.0}
```

The empty dictionary is zero: `θ₀² = 0`. The product `(θ₀ + θ₁)(θ₀ − θ₁)` would be `θ₀² − θ₁²` for ordinary numbers; here the squares vanish and the cross terms add, `−θ₀θ₁ + θ₁θ₀ = −2θ₀θ₁`. The exponential of `X = θ₀θ₁ + θ₂θ₃` stops at `X²/2! = θ₀θ₁θ₂θ₃`, because `X³ = 0`. A Grassmann number has no size; only the coefficients carry numbers, and an integral is the operation that extracts one.

#### Berezin's Integral

What should `∫dθ f(θ)` mean? Only two integrals need defining, `∫dθ 1` and `∫dθ θ`. Berezin's choice follows from translation invariance, `∫dθ f(θ + η) = ∫dθ f(θ)` for a constant Grassmann `η`, which is what allows squares to be completed. With `f = a + bθ`, the shift adds `bη` to the integrand, and its integral must vanish, so `∫dθ 1 = 0`. The remaining integral sets the normalization, `∫dθ θ = 1`. So

    ∫dθ (a + bθ) = b.

Integration picks out the coefficient of `θ`, which is what differentiation does: `∂/∂θ (a + bθ) = b`. For several variables, `∫dθ_i` acts from the left after `θ_i` has been moved to the front of each monomial, with the corresponding sign. The rule that makes fermions different from bosons follows. Under a rescaling `θ = cθ′`,

    ∫dθ f(θ) = b,  ∫dθ′ (a + bcθ′) = bc,  so  dθ = (1/c) dθ′,

the measure transforms with the *inverse* of the Jacobian, the opposite of an ordinary integral, where `dx = c dx′`. That inversion is why a Grassmann Gaussian will produce `det A` instead of `1/det A`.

**Example 1.20** (Berezin's integral). The module's `integrate(i)` implements `∫dθ_i`. The program checks the basic rule, translation invariance, rescaling, and the one-pair Gaussian `∫dθ̄dθ exp(−θ̄aθ)`:

```text
--- Example 1.20: Berezin's integral
  int dtheta (a + b theta) with a = 0.7, b = 2.3: 2.300000
  shifted, int dtheta_0 f(theta_0 + theta_1) -> {(): 2.3}
  scaled, int dtheta f(c theta) with c = 3.0: 6.900000 = c b
  one pair, a = 1.7: int dtheta-bar dtheta exp(-theta-bar a theta) = 1.700000 (by hand 1.700000)
```

The shift by `θ₁` drops out completely. Rescaling the argument by `c = 3` multiplies the integral by `c`, not `1/c`. And the pair integral gives `a`, by hand in two lines: `exp(−aθ̄θ) = 1 − aθ̄θ`, and `∫dθ̄ dθ (−aθ̄θ) = ∫dθ̄ (aθ̄) = a`, since moving `θ` to the front of `θ̄θ` costs a sign. The bosonic analogue, a complex `z` with `∫d²z/π e^{−a z̄z}`, gives `1/a`.

#### Exercises

**Exercise 1.22.** Show by hand that `(θ̄θ)² = 0` and that `θ̄θ` commutes with every generator. Why does this make `exp(−θ̄aθ)` well defined?

<details><summary>Answer</summary>

`(θ̄θ)(θ̄θ)` contains `θ̄` twice, so it vanishes. Moving any `θ_k` past `θ̄θ` costs two signs, so even elements commute with everything. So the series `Σ Xⁿ/n!` for an even, nilpotent `X` stops after finitely many terms, and the order of the factors in each term does not matter.

</details>

**Exercise 1.23.** Use the rule `∫dθ θ = 1` to show that a Grassmann delta function is `δ(θ − η) = θ − η`. Compare with the bosonic delta function.

<details><summary>Answer</summary>

Expand, using `θ² = 0`: `(θ − η)(a + bθ) = aθ − aη − bηθ = aθ − aη + bθη`. The integral `∫dθ` keeps the terms with `θ` in front: `a + bη`, which is `f(η)`. So `θ − η` acts as `δ(θ − η)`. A bosonic delta function is a distribution of infinite height; the Grassmann one is a polynomial of degree one.

</details>

**Exercise 1.24.** With `n` generators, how many basis monomials does the algebra have? How does this limit the module's explicit approach?

<details><summary>Answer</summary>

`2ⁿ`, one per subset. A Gaussian over `N` complex pairs has `2N` generators and `4^N` monomials, so the explicit algebra is limited to a handful of pairs (the examples use at most 6 generators); real calculations use the result `det A` directly.

</details>

### 1.4.2 Determinants, Propagators and Pfaffians

The fermionic Gaussian differs from the bosonic one in exactly the two ways that matter for physics.

#### The Fermionic Gaussian Is det A

Take `N` pairs of independent generators `θ_i` and `θ̄_i`, and an `N × N` matrix `A`, not necessarily symmetric. Then

    ∫ Π_i dθ̄_i dθ_i exp(−θ̄ᵀAθ) = det A.

The proof is the observation that the exponential series stops at order `N`. The integral picks out the top monomial, in which every `θ_i` and every `θ̄_i` appears exactly once. That term comes from `(−θ̄ᵀAθ)^N/N!`, and it is a sum over the ways of assigning to each `θ̄_i` one partner `θ_{σ(i)}`, with coefficient `Π_i a_{iσ(i)}`. Bringing each `θ_{σ(i)}` next to its `θ̄_i` in the order of the measure is a permutation, and it costs the sign of `σ`. The result is `Σ_σ sgn(σ) Π_i a_{iσ(i)}`, the Leibniz formula for the determinant. The `N!` orderings of the `N` even factors give equal terms and cancel the `1/N!`, and with the measure ordered as `Π_i dθ̄_i dθ_i` the remaining signs combine to `+1`, as the one-pair case `∫dθ̄dθ(−aθ̄θ) = a` shows.

Compare with bosons. The fermionic Gaussian gives `det A`, the first power; a complex bosonic Gaussian gives `1/det A`, and a real one `(det A)^{−1/2}`. And the fermionic integral sees *all* of `A`, because `θ̄_iθ_j` and `θ̄_jθ_i` are independent monomials; there is no antisymmetric part that drops out, unlike Example 1.8.

**Example 1.21** (The fermionic Gaussian is det A). The module's `grassmann_gaussian(A)` builds `exp(−θ̄ᵀAθ)` with the `Grassmann` class and integrates it. The program evaluates it for a `2×2` and a `3×3` non-symmetric matrix and compares with the determinants by cofactors:

```text
--- Example 1.21: The fermionic Gaussian is det A
  two pairs, A = [[2, 1], [0.5, 3]]: 5.500000   det A = 5.500000
  three pairs, A = [[3, 1, 0.5], [0.2, 2, 1], [0.3, -0.4, 1.5]]: 9.860000   det A = 9.860000
  det of the symmetric part of the 2x2 A = 5.437500 (what a bosonic integral would see)
```

The `2×2` integral is `2·3 − 1·0.5 = 5.5`, the full determinant. A bosonic integral with the same matrix would see only the symmetric part `[[2, 0.75], [0.75, 3]]` and its determinant `5.4375`. For the Dirac operator, which is far from symmetric, this difference is essential: the fermion path integral gives `det(i∂̸ − m)`, the determinant of the whole operator.

#### The Propagator and the Sign of a Fermion Loop

Inserting a pair into the integral gives the fermion propagator,

    ⟨θ_i θ̄_j⟩ = (1/det A) ∫ Π dθ̄ dθ θ_i θ̄_j exp(−θ̄ᵀAθ) = (A⁻¹)_ij.

The derivation by sources mirrors the bosonic one: add `η̄ᵀθ + θ̄ᵀη` with Grassmann sources, complete the square by the shifts `θ → θ + A⁻¹η` and `θ̄ → θ̄ + η̄A⁻¹` (allowed by translation invariance), and differentiate. The propagator is again the inverse of the kinetic operator. Only the determinant changes its power.

That change of power is the origin of the famous minus sign. Write the determinants as exponentials, `det A = exp(Tr ln A)`. A complex boson contributes `−Tr ln A` to `ln Z`, a real boson `−½Tr ln A`, and a complex fermion `+Tr ln A`. Expanding `Tr ln A` in powers of the interaction produces closed loops of propagators, so every closed fermion loop carries a factor `−1` relative to the same loop of bosons. This is the rule `(−1)` per fermion loop of the quantum field theory book's QED Feynman rules, derived rather than imposed.

**Example 1.22** (The fermion propagator and the sign of a loop). The program evaluates `grassmann_gaussian(A, insert=(i, j))`, which inserts `θ_iθ̄_j`, divides by `det A`, and compares with the entries of `A⁻¹`. It then integrates one complex boson and one complex fermion with the same symmetric matrix `S`:

```text
--- Example 1.22: The fermion propagator and the sign of a loop
  <theta_1 theta-bar_2> = -0.18181818   (A^-1)_12 = -a12/det A = -0.18181818
  <theta_2 theta-bar_1> = -0.09090909   (A^-1)_21 = -a21/det A = -0.09090909
  S = [[2, 0.5], [0.5, 1.5]]: complex boson Z_B = 0.36363636 = 1/det S = 0.36363636
  complex fermion Z_F = 2.75000000 = det S;  ln Z_B = -1.01160091, ln Z_F = 1.01160091
  Z_B Z_F = 1.000000000000
```

The propagator is not symmetric, `⟨θ₁θ̄₂⟩ ≠ ⟨θ₂θ̄₁⟩`, because `A` is not. The logarithms of the bosonic and fermionic integrals are equal and opposite, and their product is exactly 1. A theory with as many bosonic as fermionic degrees of freedom, with the same kinetic operator, has its vacuum loops cancel. This is the simplest of the cancellations of supersymmetry. It reappears in [Chapter 9](09-gauge-theories.md), where Faddeev–Popov ghosts are Grassmann fields whose loops cancel the unphysical polarizations of the gauge field.

#### Real Generators and the Pfaffian

A real fermion, such as a Majorana field, has no separate `θ̄`. With `N` real generators and an antisymmetric matrix `A`, the Gaussian integral is

    ∫dθ_N … dθ₁ exp(½θᵀAθ) = Pf A,

the *Pfaffian* of `A`. For `N = 2`, `½θᵀAθ = a₁₂θ₁θ₂` and `Pf A = a₁₂`. For `N = 4`,

    Pf A = a₁₂a₃₄ − a₁₃a₂₄ + a₁₄a₂₃,

a sum over the pairings of four indices with the sign of each pairing as a permutation; it is Wick's theorem for anticommuting numbers. The Pfaffian is a square root of the determinant, `(Pf A)² = det A`, which is the fermionic analogue of a real boson giving `(det A)^{−1/2}` where a complex one gives `(det A)^{−1}`: half the degrees of freedom, a square root of the determinant.

**Example 1.23** (Real generators: the Pfaffian). The module's `grassmann_pfaffian` evaluates the integral explicitly. The program checks a `2×2` case and the `4×4` matrix with entries `1, …, 6` above the diagonal:

```text
--- Example 1.23: Real generators: the Pfaffian
  2x2, a12 = 2.5: Pf = 2.500000
  four real generators: 8.000000   Pf = a12 a34 - a13 a24 + a14 a23 = 8.000000
  Pf^2 = 64.000000   det A = 64.000000
```

The Pfaffian is `1·6 − 2·5 + 3·4 = 8`, and its square is `det A = 64`. The Pfaffian carries a sign that the determinant loses. Witten's global SU(2) anomaly, which [Chapter 11](11-anomalies-instantons.md#1122-gauge-anomalies-must-cancel) meets as the requirement that the number of fermion doublets be even, is an ambiguity in exactly such a sign.

#### Exercises

**Exercise 1.25.** Show that one complex boson, `∫d²z/π e^{−a z̄z}`, and one complex fermion pair with the same `a` together give `Z = 1`, for any `a > 0`. Evaluate each factor for `a = 1.7`.

<details><summary>Answer</summary>

With `z = x + iy`, `z̄z = x² + y²` and `∫dx dy e^{−a(x² + y²)}/π = (π/a)/π = 1/a`, which is `0.588235` for `a = 1.7`. The fermion pair gives `a = 1.7`. The product is 1: the bosonic and fermionic loops cancel exactly.

</details>

**Exercise 1.26.** Evaluate `∫dθ̄₁dθ₁dθ̄₂dθ₂ exp(−θ̄ᵀAθ)` for a `2×2` matrix by hand, keeping track of every sign, and confirm that the result is `a₁₁a₂₂ − a₁₂a₂₁`.

<details><summary>Answer</summary>

Only the second-order term `½(θ̄ᵀAθ)²` contains all four generators. Its top monomial collects `a₁₁a₂₂θ̄₁θ₁θ̄₂θ₂` twice (from the two orders of the even factors, which commute) and `a₁₂a₂₁θ̄₁θ₂θ̄₂θ₁` twice. Reordering `θ̄₁θ₂θ̄₂θ₁` into `θ̄₁θ₁θ̄₂θ₂` takes three swaps of neighbours (move `θ₁` left past `θ̄₂` and `θ₂`, then exchange `θ₂` and `θ̄₂`), an odd number, so it costs `−1`. The `½` cancels against the two orders, and the top coefficient is `a₁₁a₂₂ − a₁₂a₂₁`. Integrating `θ̄₁θ₁θ̄₂θ₂` with the rightmost differential first gives `+1`. For `A = [[2, 1], [0.5, 3]]` the result is `5.5`, as in Example 1.21.

</details>

**Exercise 1.27.** Show that `(Pf A)² = det A` for a general `4×4` antisymmetric matrix by comparing the integral over 4 real generators squared with the integral over 4 complex pairs. Check it numerically for a random `6×6` antisymmetric matrix.

<details><summary>Answer</summary>

Take two independent sets of real generators `θ` and `χ`, and form the complex pairs `ψ = (θ + iχ)/√2`, `ψ̄ = (θ − iχ)/√2`. For antisymmetric `A` the cross terms `θᵀAχ` and `χᵀAθ` are equal (one anticommutation and the antisymmetry of `A`), so they cancel, and `ψ̄ᵀAψ = ½θᵀAθ + ½χᵀAχ`. The product of the two Pfaffian integrals is therefore one determinant integral, up to a constant from the change of variables and the sign in the exponent; the `2×2` case, `a₁₂² = det A`, fixes the constant to 1. For the random antisymmetric `6×6` matrix with seed 3, the program finds `(Pf A)² = det A = 22.924407`.

</details>


## Further reading

- R. P. Feynman, *Space-Time Approach to Non-Relativistic Quantum Mechanics*, Reviews of Modern Physics, 1948.
- R. P. Feynman and A. R. Hibbs, *Quantum Mechanics and Path Integrals*, McGraw-Hill, 1965.
- F. A. Berezin, *The Method of Second Quantization*, Academic Press, 1966.
- H. Yukawa, *On the Interaction of Elementary Particles. I*, Proceedings of the Physico-Mathematical Society of Japan, 1935.
- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed., Oxford University Press, 2002.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton University Press, 2010.
- I. Montvay and G. Münster, *Quantum Fields on a Lattice*, Cambridge University Press, 1994.
