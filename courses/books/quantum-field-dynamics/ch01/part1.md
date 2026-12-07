# Chapter 1 — Path Integrals for Fields

A first course in quantum field theory builds everything from operators: the Dyson series, time ordering, Wick's theorem, contractions, and only at the end a set of Feynman rules. This book takes a different road to the same rules, the one Feynman (1948) opened for a single particle. The amplitude is a sum over every history of the field, each weighted by the phase `e^{iS}`, where `S` is the classical action of that history. Operators disappear. What remains is an enormous integral, and every exact statement about it reduces to one formula: the Gaussian integral in `N` dimensions.

This chapter builds that integral and reads it three ways. For bosons it gives `(det A)^{−1/2}` and a propagator `A⁻¹`, the inverse of the kinetic operator. Differentiated with respect to a source, it gives Wick's theorem with no operators in sight. For fermions it needs anticommuting Grassmann numbers, and it gives `det A` to the power `+1`, which is where the minus sign of a closed fermion loop comes from. The story ends with a warning: in Minkowski signature every mode contributes an oscillating integral that does not converge absolutely, and the construction exists only because of the Feynman `iε`, or equivalently because the time contour can be rotated. That rotation to Euclidean field theory is the subject of Chapter 2.

After this chapter you will be able to derive the generating functional `Z[J]` of a free field and its propagator, compute Gaussian integrals and their moments, count Wick pairings, invert the kinetic operator of a lattice field and read the result as the exchange of a quantum between sources, perform Berezin integrals, and explain why the Minkowski path integral needs a damping to exist. The rest of the book is built on these pieces: perturbation theory is the Gaussian integral with an interaction expanded out of it, renormalization is what happens when its determinants and propagators are taken seriously at short distances, and lattice field theory is the same integral on a computer.

The continuum formulas of this chapter use natural units `ħ = c = 1` and the Minkowski metric `(+, −, −, −)` of the quantum field theory book, so `p² = p₀² − |p|²` and the Feynman propagator is `i/(p² − m² + iε)`. Every lattice in this chapter is Euclidean (no `i` in the weight, metric `δ_μν`), periodic, and in lattice units with spacing `a = 1` unless a spacing is given. The lattice serves as a laboratory whose integrals converge and can be checked exactly; Chapter 2 explains why it is the same theory. The course module `qfd.py` provides the Gaussian integrals, the lattice kernel, the Grassmann algebra and the one-mode Fresnel integral. The book's program `book/examples/ch01.py` checks every number quoted below, and the notebook `notebooks/ch01-path-integrals.ipynb` draws the figures described here in words.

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

The oscillating `e^{i…}` makes each of these integrals converge only conditionally, a problem Section 1.3.3 faces head on. To see the algebra cleanly first, rotate time, `t = −iτ`, so that `iS` becomes `−S_E` with the Euclidean action `S_E = ∫dτ [½(dq/dτ)² + V]`. The free kernel becomes the heat kernel `(2πτ)^{−1/2} e^{−(q_f − q_i)²/(2τ)}`, and every integral is real and damped. Waves have been traded for diffusion: the Schrödinger equation in imaginary time is the diffusion equation, and a quantum amplitude becomes the probability density of a random walker.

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

The integrand of the Gaussian formula (Section 1.2.1) peaks at `q* = A⁻¹J`, where the exponent is stationary. For the sliced path integral a stationary exponent is a stationary action, so `A⁻¹J` must be the classical path, sampled at the slice times.

**Example 1.2** (The mean path is the classical path). With `N = 10` slices the program solves `Aq = J` and compares with the straight line from `q_i` to `q_f`, the classical path of a free particle. It also evaluates the sliced action of that path:

```text
--- Example 1.2: The mean path is the classical path
N = 10 slices: <x_k> = A^-1 J for k = 1..9
  0.38 0.46 0.54 0.62 0.70 0.78 0.86 0.94 1.02
  straight line x_a + (x_b - x_a) k/N:
  0.38 0.46 0.54 0.62 0.70 0.78 0.86 0.94 1.02
  action of the mean path 0.160000   (x_b - x_a)^2/(2T) = 0.160000
```

The centre of the Gaussian is the straight line, and its action is `(q_f − q_i)²/(2T) = 0.16`, the exponent of Example 1.1. The integral factorizes as `e^{−S_cl}` times a fluctuation factor independent of the end points. This split, classical action times determinant, is the semiclassical expansion of the advanced quantum mechanics book, §8.2.1, and it returns in Chapter 8 as the one-loop effective potential. Read statistically, `A⁻¹J` is the *mean* path of a Brownian bridge pinned at both ends, and the contributing paths scatter around it with covariance `A⁻¹`: the classical path is the average history, and quantum mechanics is the spread.

#### Exercises

**Exercise 1.1.** Let `D_n` be the determinant of the `n × n` matrix `tridiag(−1, 2, −1)`. Expand along the first row to show `D_n = 2D_{n−1} − D_{n−2}`, and solve the recursion.

<details><summary>Answer</summary>

Expanding along the first row gives `2D_{n−1}` from the diagonal entry and `−(−1)·(−1)D_{n−2} = −D_{n−2}` from the off-diagonal one. With `D₀ = 1` and `D₁ = 2` the recursion gives `D_n = n + 1`; the program prints `1, 2, …, 12` for `n = 0, …, 11`. With `n = N − 1` intermediate points the determinant is `N`.

</details>

**Exercise 1.2.** Redo Example 1.1 for the Minkowski kernel by replacing `ε` with `iε` in the quadratic form. Which step of the Gaussian formula now needs justification?

<details><summary>Answer</summary>

The matrix becomes `A = (1/(iε))tridiag(−1, 2, −1)`, purely imaginary, so its eigenvalues have zero real part and the Gaussian integral does not converge absolutely. Formally the same algebra gives `(2πiT)^{−1/2} e^{i(q_f − q_i)²/(2T)}`, the free kernel. The step that needs justification is `(det A)^{−1/2}` for a matrix whose quadratic form is not positive: the integral must be defined by a damping `e^{−δq²}` with `δ → 0⁺`, which also fixes the branch of the square root (Section 1.3.3).

</details>

**Exercise 1.3.** Predict the composed kernel of Example 1.1 for `N = 50` slices before running the program.

<details><summary>Answer</summary>

The same value, `0.2403853247`, because the free slicing is exact for every `N`; the program confirms it. Only a potential makes the result depend on `N`, with an error of order `ε²` for the symmetric split.

</details>

### 1.1.2 Fields as Many Degrees of Freedom

A field is the same construction with more labels. The particle had one coordinate `q(t)`; a system of many particles has `q_i(t)`, `i = 1, …, n`; a field has one coordinate at every point of space, `φ(x, t)`. The label `i` has become the position `x`.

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

These are the time-ordered correlators that the quantum field theory book built with Wick's theorem (its §5.2). The derivatives of `ln Z[J]` give the *connected* correlators instead; Chapter 3 builds perturbation theory on this.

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

**Example 1.5** (Time ordering comes for free). A field in zero space dimensions is one oscillator, and its lattice is a chain in Euclidean time. The program builds `free_field_kernel((400,), 1.0, 0.05)`, a periodic time lattice of spacing `a = 0.05` and length `T = 20`, inverts it, and compares one row with the closed-form lattice propagator `a cosh(m̂(N/2 − n))/(2 sinh m̂ sinh(Nm̂/2))` (derived in Chapter 2), where `cosh m̂ = 1 + m²a²/2`, and with the continuum `e^{−ω|τ|}/(2ω)`:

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

The columns `G(τ)` and `G(−τ)` agree to every digit: the integral knows only `|τ|`. The lattice values match the closed form to rounding, and the continuum to within `1.6×10⁻⁴`, an artefact of relative order `(ma)² = 0.0025`: the lattice frequency `m̂/a` falls short of `ω` by `(ma)²ω/24 ≈ 10⁻⁴`. At `τ = 0` the correlator is `⟨x²⟩ = 1/(2ω)`, the ground-state spread of an oscillator; the long `T = 20` makes the wrap-around `e^{−ωT}` negligible, which is how a long Euclidean time selects the ground state (Chapter 2).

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
