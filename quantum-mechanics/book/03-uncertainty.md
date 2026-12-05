# Chapter 3 — Observables, Operators and Uncertainty

[Chapter 2](02-schrodinger-equation.md) gave the state of a particle as a complex wave function `ψ(x, t)` and told us how to read one number out of it: `|ψ(x)|² dx` is the probability of finding the particle near `x`. Physics also wants momentum, energy and angular momentum, and what a measurement of each will show. This chapter answers that question in general. Every measurable quantity, an *observable*, is represented by a linear operator acting on wave functions. A measurement returns one of the operator's eigenvalues, with probabilities that come from expanding `ψ` in its eigenfunctions. The rule is the same for every observable.

Once observables are operators, a new possibility appears that has no classical counterpart: two operators need not commute. The order in which you apply position and momentum matters, `xp − px = iħ`, and from that one line follows the uncertainty principle `Δx Δp ≥ ħ/2`. The proof needs nothing more than the Cauchy–Schwarz inequality. We will find exactly which states reach the bound (the Gaussians) and measure how far others stay above it: a spreading packet, the ground state of a box, a random vector on a grid. With time and frequency in place of position and momentum, the same inequality limits every spectrum analyser.

After this chapter you will be able to check whether an operator is Hermitian, compute expectation values and spreads in position and momentum space, transform a state to momentum space with the FFT and interpret the result, manipulate commutators, prove and apply Robertson's inequality, and explain why two numerical estimates of the same `Δp` converge at different rates. You will also be able to say what the uncertainty principle does *not* say.

The chapter builds on the wave packets of [§2.3](02-schrodinger-equation.md#23-the-free-gaussian-wave-packet) and uses the infinite square well, whose eigenfunctions `√(2/L) sin(nπx/L)` are derived in [§4.1](04-square-wells.md#41-the-infinite-square-well), as its main non-Gaussian example. Units are `ħ = m = 1` in the grid calculations, as in the course module `qm.py`, with momenta in `ħ` per unit length. The program `book/examples/ch03.py` produces and checks every number below, and the notebook `notebooks/ch03-uncertainty.ipynb` draws the figures described here in words. The computational-physics book, §12.3, meets the FFT and the free Gaussian from the numerical side.

## 3.1 Observables Are Hermitian Operators

A thermometer reads a temperature; in quantum mechanics a measuring device reads an *eigenvalue*. This sub chapter makes that precise: which operators qualify as observables, and the measurement postulate that connects them to experiment.

### 3.1.1 Operators and Expectation Values

An operator is a rule that turns one function into another. Quantum mechanics singles out the Hermitian operators, whose properties guarantee real measured values.

#### Operators Act on Wave Functions

A *linear operator* `A` takes a function `ψ` to a new function `Aψ` and respects superposition: `A(αψ + βχ) = αAψ + βAχ` for any complex numbers `α`, `β`. Three operators carry most of this chapter:

- **position**, `x`, which multiplies: `(xψ)(x) = x ψ(x)`;
- **momentum**, `p = −iħ d/dx`, which differentiates and multiplies by `−iħ`;
- **the Hamiltonian**, `H = p²/(2m) + V(x) = −(ħ²/2m) d²/dx² + V(x)`, the operator on the right of the Schrödinger equation of [Chapter 2](02-schrodinger-equation.md).

Why momentum should be a derivative is the subject of [§3.2.1](#321-the-momentum-operator); for now take it as given. An operator is not a number, and `Aψ` is not in general a multiple of `ψ`. When it is, `Aφ = aφ`, the function `φ` is an *eigenfunction* of `A` with *eigenvalue* `a`, exactly as for matrices.

The bridge between operators and numbers is the *inner product* of two wave functions,

    ⟨f|g⟩ = ∫ f*(x) g(x) dx,

the continuous version of `f†g = Σ f_j* g_j` for complex column vectors. With it, the *expectation value* of `A` in the normalized state `ψ` is

    ⟨A⟩ = ⟨ψ|Aψ⟩ = ∫ ψ*(x) (Aψ)(x) dx.

For position this is `∫ x |ψ|² dx`, the familiar mean of the probability density. For momentum it is `−iħ ∫ ψ* ψ′ dx`, which depends on the *phase* of `ψ` through the derivative. [§3.1.2](#312-the-measurement-postulate) shows that `⟨A⟩` is the average of many measurements.

**Example 3.1** (Operators acting on the Gaussian of [Chapter 2](02-schrodinger-equation.md)). Take the Gaussian packet of [Chapter 2](02-schrodinger-equation.md) with `σ₀ = 1` and `k₀ = 2`, built by `gaussian_packet` on the periodic grid of `fft_periodic_grid(4096, 200)`. The program computes the norm, `⟨x⟩` and `Δx` with `position_moments`, and `⟨p⟩ = ∫ψ*(−iħψ′)dx` with an exact FFT derivative:

```text
--- Example 3.1: Operators acting on the Gaussian of Chapter 2
sigma0 = 1, k0 = 2 on 4096 points, L = 200 (hbar = 1)
norm = 1.0000000000   <x> = 0.0000000000   Delta x = 1.0000000000
<p> = integral psi* (-i hbar psi') dx = 2.0000000000 + < 1e-12 i
```

The momentum is `ħk₀ = 2`, as de Broglie's relation `p = ħk` of [§1.3.1](01-planck-and-photons.md#131-the-de-broglie-hypothesis) predicts. The integral is complex in principle, yet its imaginary part vanishes; the next topic explains why.

#### Hermitian Operators

An operator `A` is *Hermitian* if it can be moved from one side of the inner product to the other:

    ⟨f|Ag⟩ = ⟨Af|g⟩   for all admissible f, g.

"Admissible" means square-integrable and smooth enough for `A` to act, and it can include boundary conditions; [§3.2.1](#321-the-momentum-operator) shows why that fine print matters. For a matrix the definition says `f†Ag = (Af)†g = f†A†g` for all vectors, that is `A = A†`: the matrix equals its own conjugate transpose. Hermitian operators are the operator version of real numbers, in the same sense that `A = A†` is the matrix version of `z = z*`.

Take `f = g = ψ`: `⟨ψ|Aψ⟩ = ⟨Aψ|ψ⟩ = ⟨ψ|Aψ⟩*`, so every expectation value of a Hermitian operator is real, the minimum we must demand of anything a meter displays.

Position is Hermitian because multiplication by a real function can be moved freely: `∫ f* x g dx = ∫ (xf)* g dx`. The derivative `d/dx` alone is not. One integration by parts gives `⟨f|g′⟩ = −⟨f′|g⟩` when the boundary terms vanish, so `d/dx` changes sign when it moves across: it is *anti-Hermitian*. Multiplying by `−i` repairs this, because `(−i)* = +i` contributes a second sign change. This is why the momentum operator carries a factor `i`.

On a grid, `fd_momentum_matrix` builds the central-difference momentum matrix,

```python
def fd_momentum_matrix(n, h, hbar=1.0):
    return -1j * hbar * (np.eye(n, k=1) - np.eye(n, k=-1)) / (2 * h)
```

The difference matrix `D = (S − S†)/(2h)`, where `S` has ones just above the diagonal, is real and antisymmetric, `Dᵀ = −D`. The factor `−iħ` turns it into a Hermitian matrix.

**Example 3.2** (The momentum matrix is Hermitian; d/dx alone is not). The program builds `P` and `D` on `n = 199` points with `h = 0.1` and tests both identities on two seeded random complex vectors:

```text
--- Example 3.2: The momentum matrix is Hermitian; d/dx alone is not
n = 199, h = 0.1, two seeded random complex vectors f, g
max |P - P^dagger| = 0.0
|<f|P g> - <P f|g>| < 1e-12     |<f|D g> + <D f|g>| < 1e-12
<f|P|f> = +0.169225 + < 1e-12 i   (real)
<f|D|f> = < 1e-12 + 0.169225 i   (imaginary)
```

`P` equals its conjugate transpose exactly. Its expectation value in a random state is real, while that of `D` is purely imaginary: `⟨D⟩ = i⟨P⟩/ħ`.

#### Real Eigenvalues and Orthogonal Eigenvectors

Two short theorems make Hermitian operators the natural home for observables.

*The eigenvalues are real.* Let `Aφ = aφ` with `φ ≠ 0`. Then `⟨φ|Aφ⟩ = a⟨φ|φ⟩` and `⟨Aφ|φ⟩ = a*⟨φ|φ⟩`, because the inner product conjugates its left slot. Hermiticity says the two are equal, and `⟨φ|φ⟩ > 0`, so `a = a*`.

*Eigenfunctions of distinct eigenvalues are orthogonal.* Let `Aφ₁ = a₁φ₁` and `Aφ₂ = a₂φ₂`. Then `⟨φ₁|Aφ₂⟩ = a₂⟨φ₁|φ₂⟩` and `⟨Aφ₁|φ₂⟩ = a₁⟨φ₁|φ₂⟩` (using that `a₁` is real). Subtracting gives `(a₂ − a₁)⟨φ₁|φ₂⟩ = 0`, so `⟨φ₁|φ₂⟩ = 0` whenever `a₁ ≠ a₂`.

For matrices the *spectral theorem* adds that a Hermitian `n × n` matrix has `n` orthonormal eigenvectors, a basis in which every state can be expanded. The operators of this course allow the same expansion (a sum for discrete eigenvalues, an integral for continuous ones); [§2.2.3](02-schrodinger-equation.md#223-stationary-states) already expanded states in the eigenfunctions of `H`.

A comparison makes the theorem vivid. A rotation of the plane by 90° is a perfectly good real matrix, but no real vector keeps its direction under it, and its eigenvalues are `±i`. Hermiticity rules out such behaviour: a Hermitian matrix only stretches, along a set of perpendicular axes, by real factors.

**Example 3.3** (Eigenvalues of a Hermitian matrix are real). `random_hermitian(6, seed=1)` returns a reproducible random Hermitian matrix. The program finds its eigenvalues with `np.linalg.eig`, the general solver that does not assume Hermiticity and is free to return complex numbers, and compares with a random non-Hermitian matrix:

```text
--- Example 3.3: Eigenvalues of a Hermitian matrix are real
random_hermitian(6, seed=1), eigenvalues by the general solver np.linalg.eig:
  -3.5164  -1.5456  +0.6330  +0.9843  +2.0270  +2.4634
  max |Im lambda| < 1e-12   max |<v_i|v_j>| (i != j) < 1e-12
a non-Hermitian random matrix: max |Im lambda| = 3.0378
```

The general solver, which imposes nothing, finds real eigenvalues and orthogonal eigenvectors; the non-Hermitian matrix has eigenvalues with imaginary parts of order 3.

#### Exercises

**Exercise 3.1.** Show that multiplication by any real function `V(x)` is Hermitian. Is multiplication by `e^{ix}` Hermitian? What about `V(x) + V(x)*` for a complex `V`?

<details><summary>Answer</summary>

`⟨f|Vg⟩ = ∫ f* V g dx = ∫ (V f)* g dx = ⟨Vf|g⟩` because `V* = V`. For `e^{ix}`, moving it across the inner product turns it into `e^{−ix}`, so it is not Hermitian (it is *unitary* instead). `V + V*` is real, hence Hermitian.

</details>

**Exercise 3.2.** Let `A` and `B` be Hermitian. Show that `(AB)† = BA`, so that `AB` is Hermitian only if `A` and `B` commute. Show that the symmetrized product `(AB + BA)/2` and the operator `i(AB − BA)` are always Hermitian.

<details><summary>Answer</summary>

`⟨f|ABg⟩ = ⟨Af|Bg⟩ = ⟨BAf|g⟩`, so the adjoint of `AB` is `BA`. Then `(AB + BA)† = BA + AB` and `(i(AB − BA))† = −i(BA − AB) = i(AB − BA)`. The second result is used in [§3.3.1](#331-commutators).

</details>

**Exercise 3.3.** Show that `⟨p⟩ = 0` for every real normalizable `ψ`. Then show that multiplying `ψ` by `e^{ik₀x}` shifts `⟨p⟩` by exactly `ħk₀` and leaves `|ψ|²` unchanged.

<details><summary>Answer</summary>

For real `ψ`, `⟨p⟩ = −iħ∫ψψ′dx = −iħ[ψ²/2]` evaluated at `±∞`, which is 0. With `ψ_k = e^{ik₀x}ψ`, `ψ_k′ = e^{ik₀x}(ψ′ + ik₀ψ)`, so `⟨p⟩_k = ⟨p⟩ + ħk₀∫|ψ|²dx = ⟨p⟩ + ħk₀`. This is why [Chapter 2](02-schrodinger-equation.md)'s real packets spread in place.

</details>

### 3.1.2 The Measurement Postulate

The measurement postulate says which real numbers a measurement gives, how often, and what it does to the state:

1. A measurement of the observable `A` yields one of the eigenvalues `a_n` of `A`.
2. It yields `a_n` with probability `|⟨φ_n|ψ⟩|²`, where `φ_n` is the normalized eigenfunction of `a_n` (for a non-degenerate eigenvalue).
3. Immediately afterwards the state is `φ_n`.

The second part is the Born rule of [§2.1.1](02-schrodinger-equation.md#211-probability-from-the-wave-function), generalized from position to any observable. This section works through all three with one state.

#### Outcomes and Their Probabilities

Expand the state in the eigenfunctions of `A`: `ψ = Σ c_n φ_n` with `c_n = ⟨φ_n|ψ⟩`. Because the `φ_n` are orthonormal, `⟨ψ|ψ⟩ = Σ|c_n|²`, so a normalized `ψ` has `Σ|c_n|² = 1`. The squared amplitudes are therefore a probability distribution over the eigenvalues, and the postulate says that this is the distribution a measurement samples.

A chord on a piano is a good picture: a superposition of notes, each with its own loudness. Imagine a listener who hears only one note at a time, each with probability proportional to its loudness. The notes are the eigenvalues, the loudnesses `|c_n|²`, the chord `ψ`, and no note off the keyboard is ever heard.

Our test state lives in the infinite well on `[0, L]` with `L = 1`. Its energy eigenfunctions are `φ_n = √2 sin(nπx)` with `E_n = n²π²/2` (units `ħ = m = 1`). Instead of an eigenfunction we prepare the parabola `ψ = √30 x(1 − x)`. It vanishes at both walls and is normalized, since `30∫x²(1 − x)²dx = 30/30 = 1`. Its overlaps are elementary integrals,

    c_n = √60 ∫₀¹ x(1 − x) sin(nπx) dx = √60 · 2(1 − (−1)ⁿ)/(nπ)³,

so `c_n = 0` for even `n`, and for odd `n`

    |c_n|² = 960/(n⁶π⁶).

**Example 3.4** (Energy probabilities of the parabola state). The program builds the box on `n = 399` grid points with `fd_hamiltonian`, takes its eigenvectors from `eigenstates`, and projects the sampled parabola onto them:

```text
--- Example 3.4: Energy probabilities of the parabola state
psi = sqrt(30) x (1 - x) in the box [0, 1]; grid n = 399 (hbar = m = 1)
  n   |c_n|^2 (grid)   960/(n^6 pi^6) or 0   E_n (grid)   n^2 pi^2/2
  1   0.99855501       0.99855501            4.93478      4.93480
  2   0.00000000       0.00000000           19.73880     19.73921
  3   0.00136976       0.00136976           44.41117     44.41322
  4   0.00000000       0.00000000           78.95034     78.95684
  5   0.00006391       0.00006391          123.35420    123.37006
sum of all 399 |c_n|^2 = 1.00000000
```

An energy measurement on this state returns `E₁` with probability 99.856%, `E₃` with probability 0.137%, and never `E₂`: the parabola looks almost exactly like the ground-state half-sine, and the statistics say so quantitatively. The grid eigenvectors are exact samples of the sines (the computational-physics book, §11.2), so only the projection integral is approximated, and the agreement is to all printed digits.

#### The Mean Value Two Ways

If each outcome `a_n` occurs with probability `|c_n|²`, the average over many measurements is `Σ a_n |c_n|²`. Substituting the expansion of `ψ` shows that this is the expectation value of the previous section:

    ⟨ψ|Aψ⟩ = ⟨Σ_m c_m φ_m | Σ_n c_n a_n φ_n⟩ = Σ_{m,n} c_m* c_n a_n ⟨φ_m|φ_n⟩ = Σ_n a_n |c_n|².

Orthogonality kills every cross term. So there are two routes to the same number: expand and average the eigenvalues, or apply the operator and integrate, which needs no eigenfunctions at all.

The *spread* of the outcomes is their standard deviation, `ΔA = √(⟨A²⟩ − ⟨A⟩²)`, where `⟨A²⟩ = Σ a_n²|c_n|² = ⟨Aψ|Aψ⟩`. A state has `ΔA = 0` exactly when it is an eigenfunction of `A`, for then only one outcome has nonzero probability.

For the parabola, `Hψ = −½ψ″ = √30`, a constant. Hence `⟨H⟩ = √30 ∫ψ dx = 30∫x(1 − x)dx = 5` and `⟨H²⟩ = ⟨Hψ|Hψ⟩ = ∫30 dx = 30`, so `ΔH = √5 = 2.236`.

**Example 3.5** (The mean energy two ways). The program evaluates the spectral sum `Σ E_n|c_n|²` and the direct `⟨ψ|Hψ⟩` on the grid, and then the series for `⟨H²⟩` with the closed-form `c_n`:

```text
--- Example 3.5: The mean energy two ways
sum E_n |c_n|^2 = 4.99996875   <psi|H psi> = 4.99996875   exact 5 (grid: 5 - 5h^2 = 4.99996875)
E_1 = pi^2/2 = 4.93480220, below <H>
<H^2> = sum E_n^2 |c_n|^2 from the closed-form c_n, odd n <= N:
  N = 1: 24.3171   N = 3: 27.0190   N = 11: 28.9891   N = 101: 29.8808   N = 1001: 29.9879
exact <H^2> = (1/4) integral |psi''|^2 dx = 30,  Delta H = sqrt(30 - 25) = 2.23606798
```

The two routes agree to round-off; the offset from 5 is the trapezoid sum of `30x(1 − x)`, `5 − 5h²`. The mean lies above `E₁ = 4.935`, as it must, since an average of numbers that are all at least `E₁` cannot fall below `E₁`. That observation is the variational principle of [§11.4.1](11-approximation-methods.md#1141-an-upper-bound-from-any-trial-state).

The series for `⟨H²⟩` converges slowly. Its terms are `(960/(n⁶π⁶))(n⁴π⁴/4) = 240/(π²n²)`, which fall only as `n⁻²`, and the partial sums approach 30 like `30 − 120/(π²N)`. Rare high-energy outcomes matter for the spread. The amplitudes fall only as `n⁻³` because a sine series sees the odd periodic continuation of `ψ`, whose curvature jumps from `−2√30` to `+2√30` at every wall. [§3.2.3](#323-a-state-with-corners-the-box-ground-state) meets the same mechanism in momentum space.

#### Collapse and Repeated Measurements

The third part of the postulate, the *collapse* of the wave function, makes a measurement repeatable: measure the same observable again at once and the probability of the same result is `|⟨φ_n|φ_n⟩|² = 1`. A thermometer that read 20 °C and a moment later 35 °C would be useless.

The probabilities `|c_n|²` are statements about *many* identically prepared systems, an *ensemble*. A single measurement gives one eigenvalue; only the histogram over many copies reveals `|c_n|²`, `⟨A⟩` and `ΔA`. The program simulates such a histogram.

**Example 3.6** (Simulated energy measurements). One hundred thousand copies of the parabola state are measured once each (seeded random numbers). For every outcome that occurred, the program then computes the probabilities of a second, immediate measurement on the collapsed state:

```text
--- Example 3.6: Simulated energy measurements
100000 copies, seed 2026: outcome counts E_1: 99859, E_3: 133, E_5: 7, E_7: 1
fraction E_1 = 0.99859 (prediction 0.99856)
sample mean = 4.9979 (prediction 5)   sample spread = 1.9003 (prediction 2.2361)
second measurement right after the first: P(same E_n) = 1.0000000000 for every outcome seen
```

Only odd levels occur, the ground-state fraction matches 99.856% within its statistical error, and the sample mean is within one standard error (0.007) of 5. The sample spread, 1.90, is well below `√5`, a lesson in heavy tails: about 30% of the variance comes from levels `n ≥ 9`, whose combined probability is about three parts per million, so a run of 10⁵ copies usually contains none of them. The mean converges at the usual rate, the spread painfully slowly. The last line is the collapse.

#### Exercises

**Exercise 3.4.** Without computing any integral, explain why `c_2 = c_4 = 0` for the parabola state.

<details><summary>Answer</summary>

The parabola is symmetric about the centre `x = 1/2`, while `sin(nπx)` for even `n` is antisymmetric about it. The integrand of `c_n` is then antisymmetric about the centre and integrates to zero.

</details>

**Exercise 3.5.** Check that the probabilities of Example 3.4 add up to one, using `Σ_{n=1}^∞ n⁻⁶ = π⁶/945`.

<details><summary>Answer</summary>

The odd terms are the full sum minus the even ones, `(1 − 2⁻⁶)π⁶/945 = (63/64)π⁶/945`. Then `Σ_odd 960/(n⁶π⁶) = 960·63/(64·945) = 1`. The program confirms the sum to 10⁻¹².

</details>

**Exercise 3.6.** A box state is prepared as `ψ = (φ₁ + φ₂)/√2` (`L = 1`, `ħ = m = 1`). Which energies can a measurement give, with what probabilities, and what are `⟨H⟩` and `ΔH`? What does a second energy measurement give?

<details><summary>Answer</summary>

`E₁ = π²/2` and `E₂ = 2π²`, each with probability 1/2. `⟨H⟩ = (E₁ + E₂)/2 = 5π²/4 = 12.337` and `ΔH = (E₂ − E₁)/2 = 3π²/4 = 7.4022`. `⟨H⟩` itself is never the outcome of a single measurement. A second measurement repeats the first result.

</details>

## 3.2 Momentum and Momentum Space

Position is the easy observable: `|ψ(x)|²` is already its probability density. Momentum is where the operator formalism earns its keep. This sub chapter derives the momentum operator, shows that its density is the squared Fourier transform of `ψ`, and studies the box ground state, whose momentum density has a surprisingly heavy tail.

### 3.2.1 The Momentum Operator

The momentum operator is de Broglie's relation `p = ħk` written so that it acts on any wave, not just on a single plane wave.

#### From de Broglie's Relation to −iħ d/dx

A plane wave `e^{ikx}` has a single wave number `k`, so by [Chapter 1](01-planck-and-photons.md) it describes a particle of definite momentum `ħk`. Differentiation pulls out exactly that number:

    −iħ (d/dx) e^{ikx} = ħk e^{ikx}.

So the plane waves are the eigenfunctions of `p = −iħ d/dx`, and the eigenvalues are the de Broglie momenta. Any other state is a superposition of plane waves, and `p` multiplies each component by its own `ħk`, like a radio dial that reports how fast each component of the signal oscillates in space.

A grid cannot differentiate exactly. The central difference `(ψ_{j+1} − ψ_{j−1})/(2h)` applied to samples of `e^{ikx}` gives `e^{ikx_j}(e^{ikh} − e^{−ikh})/(2h) = i sin(kh)/h · e^{ikx_j}`. On the lattice, the plane wave is still an eigenvector (away from the walls), but with eigenvalue `ħ sin(kh)/h` instead of `ħk`. That is the same lattice dispersion that made the finite-difference packet of [§2.4.2](02-schrodinger-equation.md#242-exact-and-naive-propagation) lag behind the exact one.

**Example 3.7** (Momentum of a plane wave, continuum and lattice). The program applies `fd_momentum_matrix` to `e^{2ix}` on two grids and reads the ratio `(Pψ)_j/ψ_j` at the interior points; it also applies the exact FFT derivative to a plane wave that fits the periodic box:

```text
--- Example 3.7: Momentum of a plane wave, continuum and lattice
h = 0.1  : (P psi)_j/psi_j = 1.98669331 (all interior j), sin(kh)/h = 1.98669331, 1 - ratio/k = 6.65e-03
h = 0.01 : (P psi)_j/psi_j = 1.99986667 (all interior j), sin(kh)/h = 1.99986667, 1 - ratio/k = 6.67e-05
continuum (FFT derivative), k = 2 pi 64/200 = 2.01061930: -i psi'/psi = 2.01061930
```

The lattice momentum is low by the relative amount `1 − sin(kh)/(kh) ≈ (kh)²/6`, which falls a hundredfold when `h` falls tenfold. The spectral derivative is exact for any wave the periodic grid can represent.

#### Why the Boundary Term Must Vanish

Is `p` Hermitian? Integrate by parts on an interval `[a, b]`:

    ⟨f|pg⟩ − ⟨pf|g⟩ = −iħ ∫ f* g′ dx − iħ ∫ f*′ g dx = −iħ [f* g]_a^b.

The difference is a pure boundary term. It vanishes for normalizable states on the whole line, which decay at `±∞`, and for states in a box with infinite walls; then `p` is Hermitian. Where the functions need not vanish at the ends it is not, and a "momentum" there could have complex expectation values. Hermiticity is a property of the operator *together with* its admissible functions.

**Example 3.8** (The boundary term in ⟨f|p g⟩ − ⟨p f|g⟩). On `[0, 1]` the program integrates both sides by quadrature for a pair that does not vanish at `x = 1` and for a pair that vanishes at both ends:

```text
--- Example 3.8: The boundary term in <f|p g> - <p f|g>
f = x, g = x^2:         <f|p g> = -0.666667 i   <p f|g> = +0.333333 i   difference = -1.000000 i   (-i hbar [f* g]_0^1 = -1 i)
f = x(1-x), g = x^2(1-x): <f|p g> = -0.016667 i   <p f|g> = -0.016667 i   difference = 0.000000 i
```

The first difference is the boundary term `−iħ f(1)g(1)`; the second is zero.

#### Kinetic Energy and the Hamiltonian

With `p` in hand, the kinetic energy is `T = p²/(2m) = −(ħ²/2m) d²/dx²`, and the Hamiltonian of [Chapter 2](02-schrodinger-equation.md) is `H = T + V`. One integration by parts, with vanishing boundary terms, gives a form that is easier to evaluate and obviously non-negative:

    ⟨p²⟩ = −ħ² ∫ ψ* ψ″ dx = ħ² ∫ |ψ′|² dx.

Kinetic energy measures how steeply `ψ` changes. For the Gaussian of Example 3.1, `⟨p²⟩ = ⟨p⟩² + Δp²` splits into a part from the motion of the packet, `(ħk₀)²`, and a part from its confinement, `Δp² = ħ²/(4σ₀²)`. Squeezing a packet into a smaller `σ₀` raises its kinetic energy even if it does not move. This confinement energy becomes the zero-point energy of the box in [Chapter 4](04-square-wells.md) and of the oscillator in [Chapter 5](05-harmonic-oscillator.md).

**Example 3.9** (Kinetic energy of the Gaussian three ways). The program computes `⟨p²⟩` from `momentum_spread_fft`, from `ħ²∫|ψ′|²dx` with the FFT derivative, and from the closed form:

```text
--- Example 3.9: Kinetic energy of the Gaussian three ways
<p^2> from momentum_spread_fft: <p>^2 + Delta p^2 = 4.2500000000
<p^2> = hbar^2 integral |psi'|^2 dx:               4.2500000000
closed form hbar^2 (k0^2 + 1/(4 sigma0^2)):         4.2500000000
<T> = <p^2>/(2m) = 2.1250: 2.0000 from the motion, 0.1250 from the confinement
```

#### Exercises

**Exercise 3.7.** Show that a plane wave `e^{ikx}` cannot be normalized on the whole line. What, then, does it mean to say that a particle "has momentum `ħk`"?

<details><summary>Answer</summary>

`∫|e^{ikx}|²dx = ∫1 dx` diverges. A real particle is a packet with a narrow but nonzero range of `k`, and a momentum measurement returns a value from that range. Plane waves are normalized "to a delta function", `⟨e^{ik′x}|e^{ikx}⟩ = 2πδ(k − k′)`, which makes them usable as a basis.

</details>

**Exercise 3.8.** Prove `⟨p²⟩ = ħ²∫|ψ′|²dx` and conclude that no normalizable state has zero kinetic energy.

<details><summary>Answer</summary>

`⟨p²⟩ = ⟨pψ|pψ⟩` by Hermiticity, and `pψ = −iħψ′`. It vanishes only if `ψ′ = 0` everywhere, so `ψ` is constant, and a nonzero constant cannot be normalized on the line or vanish at box walls. Every bound state therefore has positive kinetic energy, the "zero-point" energy of [Chapters 4](04-square-wells.md) and [5](05-harmonic-oscillator.md).

</details>

**Exercise 3.9.** For the box ground state `√2 sin(πx)` (`L = 1`) show that `⟨p⟩ = 0` but `⟨p²⟩ = π²ħ²`, and so `⟨T⟩ = E₁`. Why must `⟨T⟩ = E₁` here?

<details><summary>Answer</summary>

`ψ` is real, so `⟨p⟩ = 0` (Exercise 3.3). `ħ²∫|ψ′|² = 2π²∫cos²(πx)dx = π²`. Inside the box `V = 0`, so `H = T` and an eigenstate of `H` has `⟨T⟩ = E₁ = π²/2 = 4.934802`. Classically the particle bounces between the walls with momentum `±πħ/L`: its momentum averages to zero, but its square does not.

</details>

### 3.2.2 Momentum Space

The answer to "how fast?" is hidden in the oscillations of `ψ`. The Fourier transform extracts it.

#### The Fourier Transform as a Change of Basis

The eigenfunctions of `p` with eigenvalue `p` are `u_p(x) = e^{ipx/ħ}/√(2πħ)`, normalized so that `⟨u_{p′}|u_p⟩ = δ(p − p′)`. By the measurement postulate the amplitude for momentum `p` is the overlap `⟨u_p|ψ⟩`:

    φ(p) = (2πħ)^{−1/2} ∫ e^{−ipx/ħ} ψ(x) dx.

This is the Fourier transform. *Plancherel's theorem* says it preserves the inner product, `∫|φ(p)|²dp = ∫|ψ(x)|²dx = 1`, so `|φ(p)|²` is a probability density, the *momentum density*. The function `φ` is the same state written in a different basis, as a vector can be written in two coordinate systems. In momentum space the roles swap: `p` acts by multiplication and `x` acts as `iħ d/dp`.

For the Gaussian `ψ(x) = (2πσ₀²)^{−1/4} exp(−x²/(4σ₀²) + ik₀x)`, completing the square in the exponent (Exercise 3.10) gives another Gaussian,

    |φ(p)| = (2πσ_p²)^{−1/4} exp(−(p − ħk₀)²/(4σ_p²)),   σ_p = ħ/(2σ₀).

A narrow packet in `x` is broad in `p`, and vice versa. A drum hit and a pure tone are the everyday version of this trade-off: the short, sharp hit contains a wide band of frequencies, while a tone that rings for seconds has a single, sharp pitch.

**Example 3.10** (The Gaussian in momentum space). `momentum_distribution` computes `φ(p)` by FFT; the program compares it with the closed form:

```text
--- Example 3.10: The Gaussian in momentum space
|phi(p)| by FFT vs (2 pi sigma_p^2)^(-1/4) exp(-(p - k0)^2/(4 sigma_p^2)): max error < 1e-12
sum |phi|^2 Delta p = 1.0000000000
<p> = 2.00000000   Delta p = 0.50000000   hbar/(2 sigma0) = 0.50000000
Delta x Delta p = 0.50000000
```

The product `Δx Δp = ħ/2` for this state. [§3.3.2](#332-robertsons-inequality) proves that nothing can do better.

#### Momentum Space on a Grid

On a grid of `N` points with spacing `dx`, the discrete Fourier transform returns `N` momenta spaced by `2πħ/(N dx) = 2πħ/L`, from `−πħ/dx` up to just below `+πħ/dx`. The largest, `πħ/dx`, is the *Nyquist momentum*: a wave that alternates sign from one grid point to the next. Faster waves cannot be told apart from slower ones on that grid (Exercise 3.11). The core of `momentum_distribution` reads

```python
padded[: len(psi)] = psi
k = 2 * np.pi * np.fft.fftfreq(n, dx)
phi = np.fft.fft(padded) * dx * np.exp(-1j * k * x[0]) / np.sqrt(2 * np.pi * hbar)
```

The factor `dx/√(2πħ)` turns the FFT's sum into the Fourier integral, the *zero padding* to `pad·N` points refines the momentum grid without changing its range, and the phase `e^{−ikx₀}` accounts for the grid starting at `x[0]` rather than at 0, which the next topic shows is not cosmetic.

**Example 3.11** (The momentum grid of the FFT). The program prints the momentum grid of the Gaussian's grid (`N = 4096`, `L = 200`) with and without padding:

```text
--- Example 3.11: The momentum grid of the FFT
pad = 1: 4096 momenta, spacing 0.0314159265 = 2 pi hbar/(1 x 200), from -64.339818 to 64.308402;  Delta p = 0.5000000000
pad = 8: 32768 momenta, spacing 0.0039269908 = 2 pi hbar/(8 x 200), from -64.339818 to 64.335891;  Delta p = 0.5000000000
dx = 0.048828125, Nyquist momentum pi hbar/dx = 64.339818; |phi| there is exp(-(p_max - k0)^2) ~ 1e-1688 of its peak
```

The Gaussian's tail at the zone edge is beyond any floating-point number, and padding refines the grid eightfold without changing `Δp`, which is already exact. [§3.4.1](#341-two-estimates-of-the-momentum-spread) shows a heavy-tailed state behaving very differently.

#### Position in Momentum Space

Shifting a state in space, `ψ(x) → ψ(x − a)`, multiplies its transform by a phase, `φ(p) → e^{−ipa/ħ}φ(p)`. The momentum density does not change, but the *slope of the phase* records the position. In momentum space `x = iħ d/dp`, so

    ⟨x⟩ = iħ ∫ φ* (dφ/dp) dp = −ħ ∫ |φ|² (dθ/dp) dp,

where `θ(p)` is the phase of `φ`. A raw FFT treats the first sample as the origin. Without the factor `e^{−ikx₀}` the phase slope would measure position from the left end of the grid.

**Example 3.12** (Position from momentum space, and the grid-origin phase). A Gaussian centred at `x₀ = 3` is transformed with and without the origin phase, and `⟨x⟩` is read off the phase slope:

```text
--- Example 3.12: Position from momentum space, and the grid-origin phase
Gaussian centred at x0 = 3 on the grid [-100, 100), pad = 8
<x> = i hbar integral phi* dphi/dp dp: with the origin phase 3.000000; without it 103.000000 (3 minus the first grid point, -100)
```

The momentum density is the same in both cases, which is why the error is easy to miss.

#### Exercises

**Exercise 3.10.** Derive the Fourier transform of the Gaussian by completing the square, and show that `σ_p = ħ/(2σ₀)`.

<details><summary>Answer</summary>

The exponent of the integrand is `−x²/(4σ₀²) + i(k₀ − p/ħ)x = −(x − 2iσ₀²(k₀ − p/ħ))²/(4σ₀²) − σ₀²(k₀ − p/ħ)²`. The shifted Gaussian integral is `2σ₀√π`, so `|φ| ∝ exp(−σ₀²(p − ħk₀)²/ħ²)`. Matching to `exp(−(p − ħk₀)²/(4σ_p²))` gives `σ_p = ħ/(2σ₀)`.

</details>

**Exercise 3.11.** On a grid with `h = 0.1` (`ħ = 1`), what is the Nyquist momentum? A packet is prepared with `k₀ = 40`. Where does its momentum density appear?

<details><summary>Answer</summary>

`π/h = 31.4159`. The samples of `e^{40ix}` are identical to those of `e^{i(40 − 2π/h)x}`, so the packet appears at `k = −22.8319`: on the grid it moves to the left. The program finds the FFT peak at −22.8256, within one momentum spacing.

</details>

**Exercise 3.12.** Show that `x` acts as `iħ d/dp` on `φ(p)`, and that `ψ(x − a)` has the transform `e^{−ipa/ħ}φ(p)`.

<details><summary>Answer</summary>

Differentiate the Fourier integral under the sign: `iħ dφ/dp = (2πħ)^{−1/2}∫ x e^{−ipx/ħ} ψ dx`, the transform of `xψ`. For the shift, substitute `x′ = x − a` in the integral: `e^{−ip(x′ + a)/ħ}` brings out `e^{−ipa/ħ}`.

</details>

### 3.2.3 A State with Corners: the Box Ground State

The ground state of the infinite well, `φ₁ = √(2/L) sin(πx/L)` on `[0, L]`, is smooth inside but has corners at the walls. They leave a mark in momentum space that matters for the numerics of [§3.4.1](#341-two-estimates-of-the-momentum-spread).

#### Position Spread

By symmetry `⟨x⟩ = L/2`. The second moment needs `∫x² sin²(πx/L)dx`, done by writing `sin² = (1 − cos)/2` and integrating by parts twice:

    ⟨x²⟩ = L² (1/3 − 1/(2π²)),     Δx = L √(1/12 − 1/(2π²)) = 0.18076 L.

A uniform density on `[0, L]` would have `Δx = L/√12 = 0.2887 L`. The sine piles probability up in the middle and away from the walls, so the ground state is about 37% narrower.

**Example 3.13** (Position spread of the box ground state). The ground-state eigenvector of `fd_hamiltonian` on 399 points, through `position_moments`:

```text
--- Example 3.13: Position spread of the box ground state
closed form: <x> = 0.5 L, <x^2> = L^2 (1/3 - 1/(2 pi^2)) = 0.28267274 L^2, Delta x = 0.18075603 L
grid n = 399: <x> = 0.50000000, <x^2> = 0.28267274, Delta x = 0.18075603
uniform density on [0, L] for comparison: Delta x = L/sqrt(12) = 0.28867513 L
```

#### The Momentum Density and Its Heavy Tail

The Fourier integral of `√2 sin(πx)` over `[0, 1]` (`ħ = L = 1`) is elementary (Exercise 3.14):

    φ₁(p) = √π (1 + e^{−ip}) / (π² − p²),     |φ₁(p)|² = 4π cos²(p/2) / (π² − p²)².

The density is largest at `p = 0`, where it equals `4/π³ = 0.1290`. It stays finite at `p = ±π`, where numerator and denominator vanish together, and has zeros at `p = ±3π, ±5π, …`. A classical particle would bounce with momentum `±πħ/L`, but the density has no sharp spikes there: a wave confined to a length `L` cannot have a sharper momentum than about `ħ/L`.

The striking feature is the tail. For large `|p|` the density falls only as `4π cos²(p/2)/p⁴`, that is as `p⁻⁴`, compared with the Gaussian's `e^{−p²}`. The tail comes from the corners at the walls. Integrating the Fourier integral by parts twice, a function whose first derivative jumps (a *kink*) leaves a boundary term `∝ p⁻²` in `φ`, hence `p⁻⁴` in `|φ|²`; a smooth function's transform falls faster than any power. In general, a jump in the `m`-th derivative costs a tail `|φ|² ∝ p^{−2m−2}`.

The consequences follow by counting powers. `⟨p²⟩ = ∫p²|φ|²dp` has an integrand falling as `p⁻²`, which converges: `⟨p²⟩ = π²ħ²/L²`, as Exercise 3.9 found directly. But `⟨p⁴⟩ = ∫p⁴|φ|²dp` has an integrand that does not fall at all, and it diverges. A measurement of `p⁴`, or equivalently of the square of the kinetic energy, has no finite mean in the box ground state.

**Example 3.14** (The momentum density of the box ground state). The program compares `momentum_distribution` of the 399-point eigenvector (padded 16-fold) with the closed form, integrates `p²|φ|²` by quadrature, and shows how `∫p⁴|φ|²dp` grows with the cut-off `P`:

```text
--- Example 3.14: The momentum density of the box ground state
   p       |phi|^2 (FFT, n = 399, pad 16)   4 pi cos^2(p/2)/(pi^2 - p^2)^2
   0.0000     1.290048e-01                   1.290061e-01
   3.1495     7.937800e-02                   7.937799e-02
   6.2989     1.414365e-02                   1.414321e-02
   9.4484     2.780303e-07                   2.780073e-07
  20.0778     5.429705e-05                   5.427482e-05
  59.8399     5.523976e-09                   5.503462e-09
<p^2> = integral p^2 |phi|^2 dp = 9.869604   (pi hbar/L)^2 = 9.869604
partial <p^4>: integral_{-P}^{P} p^4 |phi|^2 dp / P
  P = 100: 13.4519   P = 400: 12.7816   P = 1600: 12.6209   -> 4 pi = 12.5664: grows without bound
```

The FFT density follows the closed form, with a discrepancy that grows slowly with `p` (0.37% at `p = 60`). That growth is the first sign of the aliasing analysed in [§3.4.1](#341-two-estimates-of-the-momentum-spread). The partial integral of `p⁴|φ|²` grows in proportion to `P`, with slope `4π` (the integrand `4π cos²(p/2)` averages `2π`, over both signs of `p`), so `⟨p⁴⟩` is infinite.

#### Exercises

**Exercise 3.13.** Show that the `n`-th box state has `⟨x²⟩ = L²(1/3 − 1/(2n²π²))`. What does `Δx` approach for large `n`, and why?

<details><summary>Answer</summary>

`(2/L)∫x² sin²(nπx/L)dx = L²/3 − (1/L)∫x² cos(2nπx/L)dx`, and two integrations by parts give the second term as `L²/(2n²π²)`. So `Δx² = L²(1/12 − 1/(2n²π²)) → L²/12`, the uniform value: the rapid oscillations of `sin²` average out, as the classical particle bouncing at constant speed spends equal time everywhere.

</details>

**Exercise 3.14.** Derive `φ₁(p)` for `√2 sin(πx)` on `[0, 1]`.

<details><summary>Answer</summary>

Write `sin(πx) = (e^{iπx} − e^{−iπx})/(2i)`. Then `∫₀¹ sin(πx)e^{−ipx}dx = π(1 + e^{−ip})/(π² − p²)`, and multiplying by `√2/√(2π)` gives `φ₁ = √π(1 + e^{−ip})/(π² − p²)`. Since `|1 + e^{−ip}|² = 4cos²(p/2)`, the density follows.

</details>

**Exercise 3.15.** A rectangular state `ψ = 1/√L` on `[0, L]` and zero elsewhere jumps at the walls. How does its momentum density fall, and is `⟨p²⟩` finite? Is it an admissible state in the box?

<details><summary>Answer</summary>

A jump (in the zeroth derivative) gives `|φ|² ∝ p⁻²`, so `∫p²|φ|²dp` diverges: infinite kinetic energy. It is a state, but not one in the domain of `H`. [§3.4.3](#343-what-the-uncertainty-principle-says) meets the same tail in a rectangular audio window.

</details>

## 3.3 Commutators and the Uncertainty Principle

Classical observables are numbers, and numbers commute. Quantum observables are operators, and `AB − BA` need not vanish. This sub chapter computes `[x, p] = iħ`, turns it into Robertson's inequality, and tests the inequality on the states met so far.

### 3.3.1 Commutators

The *commutator* `[A, B] = AB − BA` measures how much the order of two operations matters. Socks then shoes is not shoes then socks; rotating a book 90° about one axis and then another gives a different result from the reverse order.

#### The Canonical Commutator

Apply `xp − px` to a test function `f` and use the product rule:

    (xp − px) f = −iħ x f′ + iħ (x f)′ = −iħ x f′ + iħ f + iħ x f′ = iħ f.

The terms with `f′` cancel and only `iħ f` survives, whatever `f` is. As an operator identity,

    [x, p] = iħ,

the *canonical commutation relation*. Its right side is a constant times the identity: the order of `x` and `p` always matters by the same amount, in every state.

**Example 3.15** ([x, p] applied to a test function). On the periodic grid with the exact FFT derivative, the program applies `xp − px` to a real Gaussian:

```text
--- Example 3.15: [x, p] applied to a test function
f = real Gaussian, sigma = 1; spectral derivative on 4096 points, L = 200
max |(x p - p x) f - i hbar f| < 1e-12   (max |f| = 0.631619)
x p f alone: max 0.464718;  p x f alone: max 0.631619
```

Each product alone is of order 1; their difference is `iħ f` to round-off.

#### Commutator Algebra

Commutators obey a product rule that saves most of the work: `[A, BC] = [A, B]C + B[A, C]`, which you can check by expanding both sides. With it,

    [x, p²] = p[x, p] + [x, p]p = 2iħ p,

and applying `[p, V(x)]` to a test function gives `−iħ(Vf)′ + iħVf′ = −iħV′f`, so

    [p, V(x)] = −iħ V′(x).

Commuting with `x` acts like `iħ d/dp`, and commuting with `p` like `−iħ d/dx` (Exercise 3.17).

**Example 3.16** (Commutator algebra: [x, p²] and [p, V]). The same grid tests both identities, with `V = x²/2` and `V = cos x`:

```text
--- Example 3.16: Commutator algebra: [x, p^2] and [p, V]
max |[x, p^2] f - 2 i hbar p f|        < 1e-10
max |[p, x^2/2] f - (-i hbar x) f|     < 1e-11
max |[p, cos x] f - (i hbar sin x) f|   < 1e-12
```

#### Commutators Drive Time Evolution

Commutators also tell expectation values how to move. Differentiate `⟨A⟩ = ⟨ψ|Aψ⟩` in time, using the Schrödinger equation `∂ψ/∂t = Hψ/(iħ)` and the Hermiticity of `H`:

    d⟨A⟩/dt = ⟨Hψ/(iħ)|Aψ⟩ + ⟨ψ|AHψ/(iħ)⟩ = ⟨[A, H]⟩/(iħ).

With `H = p²/(2m) + V`, the two commutators just computed give *Ehrenfest's theorem*:

    d⟨x⟩/dt = ⟨p⟩/m,     d⟨p⟩/dt = −⟨V′(x)⟩.

These are Newton's equations for the averages. They are not quite classical mechanics, because `⟨V′(x)⟩` is not `V′(⟨x⟩)` unless `V′` is linear; for the oscillator it is, which is why [§5.3.2](05-harmonic-oscillator.md#532-motion-without-spreading) finds packets whose centre moves exactly like a classical mass on a spring.

**Example 3.17** (Ehrenfest's theorem on a grid). In the oscillator `V = x²/2` on 399 points (`h = 0.05`), a packet with `x₀ = 1` and `k₀ = 0.5` is evolved for `±10⁻³` with `evolve`, and the time derivatives are compared with the commutators of the matrices:

```text
--- Example 3.17: Ehrenfest's theorem on a grid
V = x^2/2 on 399 points, L = 20; packet x0 = 1, k0 = 0.5 (hbar = m = 1)
d<x>/dt (from evolve, dt = 1e-3) = 0.499792   <[x, H]>/(i hbar) = 0.499792   <p> = 0.499792
d<p>/dt (from evolve)            = -0.999375   <[p, V]>/(i hbar) = -0.999375   -<V'> = -<x> = -1.000000
```

The first line holds exactly on the lattice, because `[X, T_fd] = iħP/m` with the central-difference `P`. In the second, the matrix commutator `[P, V]` gives `−⟨x⟩` times `cos(k₀h) e^{−h²/8} = 0.999375`, the average of `cos kh` that reappears in [§3.4.2](#342-the-commutator-on-a-grid). The grid obeys Ehrenfest's theorem for *its own* operators.

#### Compatible and Incompatible Observables

If `[A, B] = 0`, the two observables are *compatible*: Hermitian matrices that commute can be diagonalized by the same orthonormal basis, so there are states in which both have sharp values. (If `Aφ = aφ` with `a` non-degenerate, then `A(Bφ) = B(Aφ) = a(Bφ)`, so `Bφ` is also an eigenvector of `A` with eigenvalue `a`, hence a multiple of `φ`.) If `[A, B] ≠ 0`, no complete common eigenbasis exists. For `x` and `p` the commutator is a nonzero multiple of the identity, so not a single state can be an eigenstate of both: the expectation of `[x, p]` in such a state would be `(ab − ba) = 0`, not `iħ`.

**Example 3.18** (Commuting and non-commuting observables). The program builds `B = A² − 2A` from a random Hermitian `A`, which commutes with it, and then looks at `X` and `P` on the 199-point grid:

```text
--- Example 3.18: Commuting and non-commuting observables
A = random_hermitian(5, seed=2), B = A^2 - 2A: ||[A, B]|| < 1e-12
B in the eigenbasis of A: off-diagonal norm < 1e-12 (diagonal)
X, P on the n = 199 grid: ||[X, P]|| = 9.949874; diagonal of P in the X basis = 0.0
share of ||X||^2 on the diagonal in the eigenbasis of P: 0.000000
```

The eigenvectors of `A` diagonalize `B`. Position and momentum are the opposite extreme: each position eigenvector (one grid point) has its momentum spread over the whole band, and each momentum eigenvector has its position spread over the whole box.

#### Exercises

**Exercise 3.16.** Prove `[x, p²] = 2iħp` and `[p, V(x)] = −iħV′(x)`, and use them to derive Ehrenfest's theorem.

<details><summary>Answer</summary>

`[x, p²] = p[x, p] + [x, p]p = 2iħp`. For `[p, V]` apply it to `f` as in the text. Then `[x, H] = [x, p²]/(2m) = iħp/m` and `[p, H] = [p, V] = −iħV′`, and `d⟨A⟩/dt = ⟨[A, H]⟩/(iħ)` gives `d⟨x⟩/dt = ⟨p⟩/m` and `d⟨p⟩/dt = −⟨V′⟩`.

</details>

**Exercise 3.17.** Show by induction that `[x, pⁿ] = iħ n pⁿ⁻¹`, and hence `[x, f(p)] = iħ f′(p)` for any power series `f`.

<details><summary>Answer</summary>

`[x, pⁿ⁺¹] = [x, pⁿ]p + pⁿ[x, p] = iħ n pⁿ + iħ pⁿ = iħ(n + 1)pⁿ`. Summing the series term by term gives `iħ f′(p)`.

</details>

**Exercise 3.18.** Show that for Hermitian `A` and `B` the expectation `⟨[A, B]⟩` is purely imaginary in every state.

<details><summary>Answer</summary>

By Exercise 3.2, `i[A, B]` is Hermitian, so `⟨i[A, B]⟩` is real and `⟨[A, B]⟩` is `−i` times a real number. Example 3.20 shows a case: its real part is zero to round-off.

</details>

### 3.3.2 Robertson's Inequality

The general uncertainty relation needs only two inequalities: one for any two vectors, and one for any complex number.

#### A Variance Is a Squared Length

Fix a normalized state `ψ` and a Hermitian `A`, and define the vector `f = (A − ⟨A⟩)ψ`, the part of `Aψ` that deviates from the mean. Then

    ⟨f|f⟩ = ⟨ψ|(A − ⟨A⟩)²ψ⟩ = ⟨A²⟩ − ⟨A⟩² = ΔA².

The spread of an observable is the *length* of a vector. It is zero exactly when `f = 0`, that is when `Aψ = ⟨A⟩ψ` and `ψ` is an eigenvector. Similarly `g = (B − ⟨B⟩)ψ` has length `ΔB`. The course function `operator_spread` computes `ΔA` from `⟨A²⟩ − ⟨A⟩²`.

**Example 3.19** (A variance is a squared length). For a random Hermitian `A` and a random state the two definitions agree, and an eigenvector has no spread:

```text
--- Example 3.19: A variance is a squared length
A = random_hermitian(8, seed=4), state seeded 5
operator_spread(A) = 2.47871349   ||(A - <A>) psi|| = 2.47871349
<A> = -0.05300043; an eigenvector of A has spread < 1e-12
```

#### The Proof in Two Inequalities

The *Cauchy–Schwarz inequality* says that the inner product of two vectors is at most the product of their lengths, `|⟨f|g⟩| ≤ ‖f‖ ‖g‖`. (The shadow of one stick on another is never longer than the stick.) Squaring it, and then using the fact that a complex number is at least as large in modulus as its imaginary part, gives

    ΔA² ΔB² = ⟨f|f⟩⟨g|g⟩ ≥ |⟨f|g⟩|² ≥ (Im⟨f|g⟩)².

The imaginary part is `(⟨f|g⟩ − ⟨g|f⟩)/(2i)`. Because `A − ⟨A⟩` is Hermitian it can be moved to the right in `⟨f|g⟩`, so `⟨f|g⟩ = ⟨ψ|(A − ⟨A⟩)(B − ⟨B⟩)ψ⟩ = ⟨AB⟩ − ⟨A⟩⟨B⟩`. In the difference `⟨f|g⟩ − ⟨g|f⟩` the products of means cancel and `⟨AB⟩ − ⟨BA⟩ = ⟨[A, B]⟩` remains. Taking square roots,

    ΔA ΔB ≥ ½ |⟨[A, B]⟩|,

*Robertson's inequality* (Robertson 1929). For position and momentum the commutator is `iħ` in every state, and the inequality becomes

    Δx Δp ≥ ħ/2,

proved in this form by Kennard (1927). The function `robertson_bound` returns the right-hand side `½|⟨[A, B]⟩|` for matrices.

**Example 3.20** (Robertson's chain of inequalities, number by number). For two random Hermitian matrices and a random state, the program prints each link of the chain:

```text
--- Example 3.20: Robertson's chain of inequalities, number by number
Delta A^2 Delta B^2 = 36.99399557
|<f|g>|^2           = 1.23944220   (Cauchy-Schwarz)
(Im <f|g>)^2        = 0.00056432   (drop the real part)
|<[A, B]>|^2/4      = 0.00056432   (equal to the line above)
<[A, B]> = (< 1e-12) + 0.04751092 i;  Delta A Delta B = 6.08226895 >= 0.02375546
```

For random matrices the bound is weak, because `⟨[A, B]⟩` depends on the state; for `x` and `p` it is `iħ` in every state.

#### When the Bound Is Reached

Equality needs both inequalities to be tight. Cauchy–Schwarz is tight only when `g` is a multiple of `f`; dropping the real part costs nothing only when `⟨f|g⟩` is purely imaginary. Together: `g = iλf` with `λ` real. For position and momentum,

    (p − ⟨p⟩)ψ = iλ (x − ⟨x⟩)ψ,

a first-order differential equation, `ψ′ = (i⟨p⟩ − λ(x − ⟨x⟩))ψ/ħ`, whose solution is

    ψ ∝ exp(i⟨p⟩x/ħ − λ(x − ⟨x⟩)²/(2ħ)).

For `λ > 0` this is a normalizable Gaussian, with `λ = ħ/(2σ₀²)`. *Gaussians, and only Gaussians, saturate the bound.* Every other state pays a premium above `ħ/2`.

**Example 3.21** (Who reaches the bound: Gaussian, sech and box). The program checks that the Gaussian satisfies `g = iλf` point by point, and compares the products of three states:

```text
--- Example 3.21: Who reaches the bound: Gaussian, sech and box
Gaussian: (p - <p>)psi / ((x - <x>)psi) = 0.50000000 i at every x; i hbar/(2 sigma0^2) = 0.5 i
   state              Delta x      Delta p      product    closed form
   Gaussian            1.00000000   0.50000000   0.50000000   1/2
   sech(x)/sqrt(2)     0.90689968   0.57735027   0.52359878   pi/6 = 0.52359878
   box ground state    0.18075603   3.14158458   0.56786035   sqrt(pi^2/12 - 1/2) = 0.56786181
```

The `sech` state, which looks like a Gaussian but decays only exponentially, pays 4.7% above the bound (`Δx = π/√12`, `Δp = 1/√3`); the box ground state, with its corners, pays 13.6%.

#### Exercises

**Exercise 3.19.** Prove the Cauchy–Schwarz inequality by minimizing `‖f − μg‖²` over the complex number `μ`.

<details><summary>Answer</summary>

`‖f − μg‖² = ‖f‖² − μ⟨f|g⟩ − μ*⟨g|f⟩ + |μ|²‖g‖² ≥ 0`. Choose `μ = ⟨g|f⟩/‖g‖²`: the inequality becomes `‖f‖² − |⟨f|g⟩|²/‖g‖² ≥ 0`. Equality holds only if `f = μg`.

</details>

**Exercise 3.20.** An eigenstate of `A` has `ΔA = 0`. What does Robertson's inequality then say about `⟨[A, B]⟩`? Apply this to `x` and `p` to show again that no normalizable state has a sharp position.

<details><summary>Answer</summary>

`0 ≥ ½|⟨[A, B]⟩|`, so `⟨[A, B]⟩ = 0` in every eigenstate of `A` with finite `ΔB`. For `x` and `p` the expectation is `iħ ≠ 0`, so a state with `Δx = 0` would need `Δp = ∞`: a position eigenstate is a spike containing all momenta equally and cannot be normalized.

</details>

**Exercise 3.21.** Compute `Δx Δp` for `ψ = e^{−|x|}`, which has a kink at the origin.

<details><summary>Answer</summary>

It is normalized, since `∫e^{−2|x|}dx = 1`. `⟨x²⟩ = ∫x²e^{−2|x|}dx = 1/2` and `⟨p²⟩ = ħ²∫|ψ′|²dx = ħ²`, so `Δx Δp = ħ/√2 = 0.7071 ħ`. The kink makes `|φ|² ∝ p⁻⁴`, so `⟨p²⟩` is finite but `⟨p⁴⟩` is not, exactly as for the box.

</details>

### 3.3.3 The Uncertainty Product in Motion and in a Box

Robertson's bound is a floor. This section asks how high above it real states sit, and why.

#### The Spreading Gaussian and Its Chirp

A free Gaussian starts at the bound. Free evolution multiplies each momentum component by the phase `e^{−ip²t/(2mħ)}`, so `|φ(p)|²` and with it `Δp = ħ/(2σ₀)` never change. Meanwhile, as [§2.3.2](02-schrodinger-equation.md#232-spreading-chirp-and-the-classical-limit) showed, `Δx = σ(t) = σ₀√(1 + (ħt/(2mσ₀²))²)` grows. Hence

    Δx Δp = (ħ/2) √(1 + (ħt/(2mσ₀²))²),

which rises above `ħ/2` for every `t ≠ 0`, even though the packet is still Gaussian. The proof of [§3.3.2](#332-robertsons-inequality) shows where the extra goes. The packet becomes *chirped*: fast components run ahead, slow ones lag, so position and momentum become correlated. That correlation is the real part of `⟨f|g⟩`, the *covariance*

    cov(x, p) = Re ⟨(x − ⟨x⟩)(p − ⟨p⟩)⟩,

which Robertson's proof throws away. Keeping it gives a sharper inequality, Schrödinger's form `Δx²Δp² ≥ cov² + ħ²/4` (Schrödinger 1930). For the free Gaussian the covariance grows linearly, `cov = tΔp²/m = ħ²t/(4mσ₀²)`, and the sharper inequality stays an equality for all `t`.

**Example 3.22** (The spreading Gaussian and its chirp). The program evolves the [Chapter 2](02-schrodinger-equation.md) packet with `free_evolve_fft` and measures everything at three times (`σ₀ = 1`, `ħ = m = 1`):

```text
--- Example 3.22: The spreading Gaussian and its chirp
   t     Delta x      Delta p      product      sqrt(1+(t/2)^2)/2   cov(x,p)     Dx^2 Dp^2 - cov^2
    0   1.00000000   0.50000000   0.50000000   0.50000000          +0.000000     0.25000000
    2   1.41421356   0.50000000   0.70710678   0.70710678          +0.500000     0.25000000
    5   2.69258240   0.50000000   1.34629120   1.34629120          +1.250000     0.25000000
```

The product rises from 0.5 to 1.346 at `t = 5`, but `Δx²Δp² − cov²` stays exactly `ħ²/4`. Picture the state as an ellipse in the `x`–`p` plane. Free motion shears it: fast momenta move further, so the ellipse stretches along `x` and tilts, but its area, set by `Δx²Δp² − cov²`, never changes. Robertson's bound looks only at the widths along the axes.

#### The Box Ground State Is Not Minimal

For the infinite-well ground state, [§3.2.3](#323-a-state-with-corners-the-box-ground-state) gave `Δx = L√(1/12 − 1/(2π²))`, and Exercise 3.9 gave `⟨p⟩ = 0`, `⟨p²⟩ = (πħ/L)²`, so `Δp = πħ/L`. The product is independent of `L`:

    Δx Δp = ħ √(π²/12 − 1/2) = 0.568 ħ,

13.6% above `ħ/2`. The state is real, so its covariance vanishes and the premium is not a tilt: the sine simply is not Gaussian.

**Example 3.23** (The box ground state is not a minimum-uncertainty state). The 399-point eigenvector, with `Δp` from `momentum_spread_fd`:

```text
--- Example 3.23: The box ground state is not a minimum-uncertainty state
closed form: Delta x = 0.18075603 L, Delta p = pi hbar/L = 3.14159265 hbar/L
product = hbar sqrt(pi^2/12 - 1/2) = 0.56786181 hbar, 13.6% above hbar/2
grid n = 399 (momentum_spread_fd): Delta p = 3.14158458, product = 0.56786035
```

#### Excited States of the Box

For the `n`-th state the same integrals give `Δx = L√(1/12 − 1/(2n²π²))` (Exercise 3.13) and `Δp = nπħ/L`, so

    Δx Δp = ħ √(n²π²/12 − 1/2).

The product grows roughly linearly in `n`: `Δx` saturates at the uniform value `L/√12` while `Δp` keeps growing. More nodes mean more momentum without less spread.

**Example 3.24** (Uncertainty products of the excited box states). The lowest five eigenvectors on the 399-point grid:

```text
--- Example 3.24: Uncertainty products of the excited box states
  n   Delta x (grid)   Delta x closed   Delta p (grid)   product (grid)   hbar sqrt(n^2 pi^2/12 - 1/2)
  1   0.18075603       0.18075603       3.141585         0.567860         0.567862
  2   0.26583488       0.26583488       6.283121         1.670273         1.670290
  3   0.27875505       0.27875505       9.424560         2.627144         2.627204
  4   0.28313786       0.28313786       12.565854         3.557869         3.558015
  5   0.28514366       0.28514366       15.706954         4.478738         4.479026
```

`Δx` is exact on the grid; the small deficit of the product comes from `Δp` and grows with `n`, as each state has fewer points per wavelength.

#### Exercises

**Exercise 3.22.** Derive `Δx Δp = ħ√(n²π²/12 − 1/2)` for the `n`-th box state and evaluate it for `n = 2`.

<details><summary>Answer</summary>

`⟨x²⟩ = L²(1/3 − 1/(2n²π²))` and `⟨x⟩ = L/2`, so `Δx² = L²(1/12 − 1/(2n²π²))`. With `Δp = nπħ/L` the product is `ħ√(n²π²/12 − 1/2)`. For `n = 2` it is `1.67029 ħ`; the finite-difference grid with `h = 1/400` gives `1.67027 ħ`.

</details>

**Exercise 3.23.** At what time does the product of the free Gaussian (`σ₀ = 1`, `ħ = m = 1`) reach `ħ`? How wide is the packet then?

<details><summary>Answer</summary>

`√(1 + (t/2)²)/2 = 1` gives `t = 2√3 = 3.4641`. Then `Δx = 2σ₀ = 2`: the product doubles exactly when the width does, because `Δp` is constant.

</details>

**Exercise 3.24.** A Gaussian is prepared with the opposite chirp, so that slow components lead and fast ones trail. Describe `Δx Δp` as it evolves freely.

<details><summary>Answer</summary>

Its covariance starts negative and grows linearly as `cov(0) + tΔp²/m`. The fast components catch up, the packet narrows to its minimum width when `cov = 0`, where the product is `ħ/2`, and then it spreads again. This is focusing, the time-reversed spreading of Example 3.22.

</details>

## 3.4 Uncertainty on a Computer, and What It Means

On the grid, two honest estimates of the same `Δp` converge at different rates, and the canonical commutator cannot hold for any finite matrix, yet Robertson's inequality survives. The sub chapter closes with what the uncertainty principle means physically, and its twin in signal processing.

### 3.4.1 Two Estimates of the Momentum Spread

The box ground state has `Δp = πħ/L` exactly. The course offers two ways to compute it from a grid state, and they behave very differently.

#### The Finite-Difference Estimate

`momentum_spread_fd` uses `⟨p²⟩ = ħ²∫|ψ′|²dx` with a forward difference, `ħ²Σ|ψ_{j+1} − ψ_j|²/h`, taking `ψ = 0` just outside the grid. Expanding the square shows that this is `2m` times the kinetic energy of `fd_hamiltonian`, `ψ†(2mT_fd)ψ h`. For a grid eigenvector it is therefore `2m` times the lattice eigenvalue, known in closed form from [§4.4.1](04-square-wells.md#441-the-grid-hamiltonian-in-a-box) and the computational-physics book, §11.2:

    ⟨p²⟩_FD = (4ħ²/h²) sin²(πh/2) = (πħ)² (1 − (πh)²/12 + …)   (L = 1).

The error is second order in `h`, and negative.

**Example 3.25** (The finite-difference ⟨p²⟩ is the lattice kinetic energy). For the 399-point ground state:

```text
--- Example 3.25: The finite-difference <p^2> is the lattice kinetic energy
n = 399, h = 1/400: <p^2>_FD = 9.86955367   2m psi^T T_fd psi h = 9.86955367
2 E_1(h) = (4/h^2) sin^2(pi h/2) = 9.86955367   pi^2 = 9.86960440
relative error -5.1404e-06   leading term -(pi h)^2/12 = -5.1404e-06
```

#### The Fourier Estimate

`momentum_spread_fft` instead sums `p²|φ(p)|²` over the FFT of the zero-padded state. For the Gaussian this was exact. For the box it is not.

**Example 3.26** (Two estimates of Delta p, two orders of convergence). The product `Δx Δp` with both estimates on three grids (`pad = 8` for the FFT):

```text
--- Example 3.26: Two estimates of Delta p, two orders of convergence
     n      h        Delta x      product (FD p)   error     product (FFT p)  error
    99  0.01000  0.18075602   0.56783843   -2.34e-05   0.56953708   +1.68e-03
   199  0.00500  0.18075603   0.56785597   -5.84e-06   0.56870003   +8.38e-04
   399  0.00250  0.18075603   0.56786035   -1.46e-06   0.56828107   +4.19e-04
  error ratio when h halves: FD 4.001 (second order), FFT 1.999 (first order)
```

The finite-difference error falls fourfold when `h` halves; its size is `−(πh)²/24` relative, from the square root of the previous example. The Fourier error falls only twofold, is nearly 300 times larger at `h = 1/400`, and is *positive*. A method famous for "spectral accuracy" loses to a three-point difference.

#### Why a Corner Costs an Order

Spectral accuracy needs a smooth function, and the box state has corners. The FFT sees only the samples `ψ_j`, and the transform of samples is the continuous transform plus all its copies shifted by multiples of `2πħ/h`, folded into the zone `|p| < πħ/h` (*aliasing*):

    Φ(p) = Σ_m φ(p + 2πħm/h).

For a Gaussian the copies are negligible. For the box ground state each copy has the `p⁻²` amplitude tail of [§3.2.3](#323-a-state-with-corners-the-box-ground-state), proportional to `(1 + e^{−ip})`. Because `1/h = n + 1` is an integer, every copy carries the same phase factor, so the copies add *coherently*: amplitudes, not probabilities, add. Summing `Σ_m (p + 2πm/h)⁻² = (h/2)²/sin²(ph/2)` gives `|Φ|² ≈ 4π cos²(p/2)(h/2)⁴/sin⁴(ph/2)`, which at the zone edge is `π⁴/16 = 6.09` times the continuum density. The FFT therefore puts too much weight just where `p²` is largest. Integrating the difference over the zone and subtracting the true tail beyond it gives (with `ħ = L = 1`)

    ⟨p²⟩_FFT − π² = (π²/3)(4 ln 2 − 1) h + O(h²) = 5.83 h.

The error is first order and positive, as observed. An equivalent view: the FFT estimate is the exact kinetic energy of the smooth band-limited curve through the samples, and that curve rings near the corners (the Gibbs phenomenon), adding energy in proportion to `h`. A three-point difference, by contrast, never pretends the function is smooth.

**Example 3.27** (Why the corner costs an order: coherent aliasing). The program measures the coefficient of `h` and the zone-edge enhancement:

```text
--- Example 3.27: Why the corner costs an order: coherent aliasing
prediction: <p^2>_FFT - pi^2 = (pi^2/3)(4 ln 2 - 1) h = 5.8315832 h
     n       h          (<p^2>_FFT - pi^2)/h    |Phi|^2/|phi|^2 at p = pi hbar/h
     99   0.010000     5.8320258              6.0879
    399   0.002500     5.8316108              6.0881
   1599   0.000625     5.8315849              6.0881
pi^4/16 = 6.0881;  check of the integral: pi I - 4 = 5.8315832
```

The measured coefficient converges to the prediction to six digits. The relative product error is `5.83h/(2π²) = 0.295h`, which with `Δx Δp = 0.568` is the `0.168h` of the previous table.

#### Exercises

**Exercise 3.25.** Predict the finite-difference product error at `n = 799` from Example 3.26, then check it.

<details><summary>Answer</summary>

Second order: one quarter of `−1.46×10⁻⁶`, i.e. `−3.649×10⁻⁷`; the program measures `−3.649×10⁻⁷`.

</details>

**Exercise 3.26.** Remove the first-order error of the FFT estimate by Richardson extrapolation from `n = 199` and `n = 399`.

<details><summary>Answer</summary>

`2P(h/2) − P(h) = 2(0.56828107) − 0.56870003 = 0.56786211`, an error of `3×10⁻⁷`, five times better than the finite-difference value on the finer grid.

</details>

**Exercise 3.27.** Why is the FFT estimate exact to round-off for the Gaussian, but not for the box?

<details><summary>Answer</summary>

The Gaussian is smooth, and its transform at the Nyquist momentum is of order `10⁻¹⁶⁸⁸` of its peak (Example 3.11), so the aliased copies are invisible. The box state's kinks give a `p⁻²` amplitude tail that no grid can cut off.

</details>

### 3.4.2 The Commutator on a Grid

The defining relation `[x, p] = iħ` cannot be represented by finite matrices at all.

#### No Finite Matrices Obey [X, P] = iħ

The trace of a product does not depend on the order of the factors, `Tr(AB) = Tr(BA)`, so every commutator of finite matrices has trace zero. The identity has trace `n`. No pair of `n × n` matrices can satisfy `[X, P] = iħ·1`, however they are built.

**Example 3.28** (The trace of a commutator vanishes).

```text
--- Example 3.28: The trace of a commutator vanishes
n = 199, L = 20, h = 0.1: Tr[X, P] = 0.0 (an identity i hbar 1 would give 199i)
two random complex 50 x 50 matrices: |Tr[A, B]| < 1e-12, while |Tr AB| = 94.7738
```

#### What the Lattice Commutator Is

With `X = diag(x_j)` and the central-difference `P`, one finds `[X, S] = −hS` for the shift `S` (ones above the diagonal), and therefore

    [X, P] = (iħ/2)(S + S†).

On a plane wave `e^{ikx_j}`, `(S + S†)/2` multiplies by `cos kh`. So `⟨[X, P]⟩ = iħ⟨cos kh⟩`, an average over the state's wave numbers. For smooth states `kh ≪ 1` and this is close to `iħ`. For a Gaussian with mean `k₀` and spread `1/(2σ₀)` it is `iħ cos(k₀h) e^{−h²/(8σ₀²)}`. For the sine modes `sin(mπj/(n + 1))` it is exactly `iħ cos(mπ/(n + 1))` (Exercise 3.28), which *changes sign* for the zigzag modes in the upper half of the spectrum. Those modes alternate from point to point and have nothing to do with continuum momentum.

**Example 3.29** (What [X, P] is on the lattice).

```text
--- Example 3.29: What [X, P] is on the lattice
max |[X, P] - (i hbar/2)(S + S^dagger)| < 1e-12
Gaussian, k0 = 2: <[X, P]>/(i hbar) = 0.97884226  (<cos kh> = cos(k0 h) exp(-h^2/8) = 0.97884226)
highest lattice mode: <[X, P]>/(i hbar) = -0.99987663  (cos(199 pi/200) = -0.99987663)
all 199 sine modes: max |<[X, P]>/(i hbar) - cos(m pi/200)| < 1e-12
```

#### Robertson's Inequality Survives

The proof of [§3.3.2](#332-robertsons-inequality) used only Cauchy–Schwarz. It never assumed `[X, P] = iħ`; it uses whatever `⟨[X, P]⟩` is. So on the grid, `ΔX ΔP ≥ ½|⟨[X, P]⟩|` holds for every state, with a state-dependent right side.

**Example 3.30** (Robertson's inequality holds on the grid anyway). Five hundred seeded random states and the lattice Gaussian:

```text
--- Example 3.30: Robertson's inequality holds on the grid anyway
Delta X Delta P / (|<[X, P]>|/2): min over 500 random states 453.0; median 2617; lattice Gaussian 1.000026
lattice Gaussian: Delta X = 1.00000000, Delta P = 0.48943395, bound = 0.48942113
```

Random vectors spread over the whole box and band, and their `⟨cos kh⟩` nearly cancels, so they sit hundreds of times above their small bound; the lattice Gaussian sits within `3×10⁻⁵` of it. Its `ΔP` is 2% below the continuum's 0.5, because lattice momenta are `sin(kh)/h`, but the bound has shrunk by almost the same factor, `⟨cos kh⟩ = 0.979`.

#### Exercises

**Exercise 3.28.** Show that `⟨[X, P]⟩ = iħ cos(mπ/(n + 1))` exactly for the `m`-th grid sine mode, and explain why this does not contradict Robertson's inequality.

<details><summary>Answer</summary>

The modes satisfy `ψ_{j+1} + ψ_{j−1} = 2cos θ ψ_j` with `θ = mπ/(n + 1)`, also at the ends, where `ψ_0 = ψ_{n+1} = 0`. Then `⟨(S + S†)/2⟩ = cos θ`. Robertson's bound uses whatever `⟨[X, P]⟩` is; it never assumes `[X, P] = iħ`. For `n = 3` the three modes give `cos(π/4) = 0.707107`, 0 and `−0.707107`.

</details>

**Exercise 3.29.** [§5.2.3](05-harmonic-oscillator.md#523-truncation-and-the-commutator) truncates the oscillator's ladder operators `a`, `a†` (with `[a, a†] = 1`) to `N` levels. Using the trace argument, predict what `[a, a†]` must look like, and check with `ladder_operators(6)`.

<details><summary>Answer</summary>

The trace must vanish, so `[a, a†]` cannot be the identity. It is `diag(1, …, 1, −(N − 1))`: correct in every level but the last, which absorbs the whole deficit. For `N = 6` the last entry is `−5`.

</details>

**Exercise 3.30.** Infinite matrices, such as the oscillator's `a` and `a†` without truncation, do satisfy `[a, a†] = 1`. Where does the trace argument fail?

<details><summary>Answer</summary>

The trace of the identity is infinite, and `Tr(AB)` need not exist for unbounded operators, so `Tr(AB) = Tr(BA)` cannot be used. Position and momentum are unbounded (any value is possible), which is why `[x, p] = iħ` needs an infinite-dimensional space.

</details>

### 3.4.3 What the Uncertainty Principle Says

The principle is quoted more often than it is understood, so its meaning deserves the same care as its proof.

#### Spreads over an Ensemble

`Δx` and `Δp` are standard deviations over an *ensemble* of identically prepared systems. Prepare many copies, measure position on half of them and momentum on the other half, and the two histograms have standard deviations whose product is at least `ħ/2`. No copy is measured twice. The inequality is a property of the state, like the width of a lens's focus, not an account of a measurement kicking the particle. ([§8.3.2](08-spin.md#832-measuring-along-an-arbitrary-axis) and [§12.3.3](12-entanglement-and-bell.md#1233-density-matrices-and-the-partial-trace) describe ensembles by density matrices.)

**Example 3.31** (Measuring x on half the copies and p on the other half). The program draws 20,000 positions from `|ψ|²` and 20,000 momenta from `|φ|²` (seeded), at `t = 0` and `t = 5`:

```text
--- Example 3.31: Measuring x on half the copies and p on the other half
   t   position half: std      momentum half: std     product    sqrt(1+(t/2)^2)/2
    0   1.0029 (exact 1.0000)   0.4995 (exact 0.5000)       0.5009     0.5000
    5   2.7066 (exact 2.6926)   0.4977 (exact 0.5000)       1.3470     1.3463
```

The sampled products match the theory within the statistical error of about 0.5% per spread. Nothing in the simulation disturbs anything.

#### Heisenberg's Microscope

Heisenberg (1927) argued differently. To locate an electron with light of wavelength `λ` through a lens of half-angle `ε`, the resolution is about `λ/(2 sin ε)`. The photon that does it recoils into the lens with an unknown direction, giving the electron a momentum kick spread over about `2(h/λ) sin ε`. The product is about `h`, whatever `λ` and `ε` are.

**Example 3.32** (Heisenberg's microscope, in numbers). For a 1 pm gamma ray and a 30° half-angle:

```text
--- Example 3.32: Heisenberg's microscope, in numbers
gamma-ray photon lambda = 1 pm, half-angle 30 deg: resolution Delta x ~ lambda/(2 sin eps) = 1.000e-12 m
recoil spread Delta p ~ 2 (h/lambda) sin eps = 6.6261e-22 kg m/s
product = 6.6261e-34 J s = h = 12.5664 x (hbar/2), for any lambda and eps
```

The microscope is a heuristic about measurement error and disturbance, and gives `h`, not `ħ/2`. It is a different, separately formulated statement from Robertson's inequality, which concerns the state alone. Reading Robertson's bound as "measurement error" is a category mistake: Example 3.31 contains no disturbance at all.

#### Gabor's Limit

Replace position by time and `p/h` by frequency `f`. A signal `w(t)` and its spectrum are a Fourier pair just like `ψ` and `φ`, and the same inequality reads

    Δt Δf ≥ 1/(4π),

where `Δt` and `Δf` are the standard deviations of `|w(t)|²` and of its normalized power spectrum (Gabor 1946). This is the drum hit and the pure tone made exact. A short audio frame cannot also resolve two close frequencies; the python-audio course derives the same bound from the same commutator.

**Example 3.33** (Gabor's limit: a Gaussian click and a rectangular window). A Gaussian click with `σ_t = 2 ms` meets the bound exactly. A rectangular 20 ms window, whose jumps make `|W(f)|² ∝ f⁻²`, has a `Δf` that depends on how much bandwidth the computation includes:

```text
--- Example 3.33: Gabor's limit: a Gaussian click and a rectangular window
Gaussian click, sigma_t = 2 ms: Delta f = 39.788736 Hz = 1/(4 pi sigma_t); Delta t Delta f = 0.0795775 = 1/(4 pi)
rectangular window |t| < 10 ms: Delta f grows with the sample rate fs (T = samples inside / fs):
  fs =   8000 Hz: Delta t = 5.7373 ms, Delta f =  168.13 Hz,  sqrt(ln 2 fs/(pi^2 T)) =  168.13 Hz
  fs =  32000 Hz: Delta t = 5.7645 ms, Delta f =  335.48 Hz,  sqrt(ln 2 fs/(pi^2 T)) =  335.48 Hz
  fs = 128000 Hz: Delta t = 5.7712 ms, Delta f =  670.56 Hz,  sqrt(ln 2 fs/(pi^2 T)) =  670.56 Hz
```

The rectangle's `Δf` doubles each time the sample rate quadruples: it grows as `√f_s` without limit, just as `⟨p²⟩` of the rectangular state of Exercise 3.15 diverges. The `ln 2` in the formula comes from the same coherent sum over aliases as in [§3.4.1](#341-two-estimates-of-the-momentum-spread), now applied to a jump instead of a kink. Smooth windows are not a matter of taste.

#### Exercises

**Exercise 3.31.** A Gaussian audio window has `σ_t = 10 ms` (standard deviation of `|w(t)|²`). What is its frequency spread `Δf`?

<details><summary>Answer</summary>

`Δf = 1/(4πσ_t) = 7.9577 Hz`, the Gabor minimum. The program confirms it with `momentum_spread_fft` on the window.

</details>

**Exercise 3.32.** A colleague proposes beating `Δx Δp ≥ ħ/2` with a gentler detector that disturbs the particle less. What is wrong with the proposal?

<details><summary>Answer</summary>

The bound concerns the spreads of the state over an ensemble, with position and momentum measured on different copies. A better detector can reduce measurement *error* and *disturbance*, but cannot change `|ψ|²` and `|φ|²`, which are Fourier partners. Example 3.31 has no disturbance and still obeys the bound.

</details>

**Exercise 3.33.** A laser pulse has a Gaussian envelope with `σ_t = 10 fs` and a carrier wavelength of 800 nm. What is the smallest possible spectral width, as a fraction of the carrier frequency?

<details><summary>Answer</summary>

`Δf ≥ 1/(4π·10⁻¹⁴ s) = 7.9577×10¹² Hz`. The carrier is `c/800 nm = 3.7474×10¹⁴ Hz`, so the ratio is at least 0.0212: an ultrashort pulse cannot be monochromatic.

</details>

## Further reading

- D. J. Griffiths and D. F. Schroeter, *Introduction to Quantum Mechanics*, 3rd ed., Cambridge University Press, 2018.
- J. J. Sakurai and J. Napolitano, *Modern Quantum Mechanics*, 3rd ed., Cambridge University Press, 2020.
- R. Shankar, *Principles of Quantum Mechanics*, 2nd ed., Springer, 1994.
- C. Cohen-Tannoudji, B. Diu and F. Laloë, *Quantum Mechanics*, Wiley, 1977.
- W. Heisenberg, *Über den anschaulichen Inhalt der quantentheoretischen Kinematik und Mechanik*, Zeitschrift für Physik, 1927.
- E. H. Kennard, *Zur Quantenmechanik einfacher Bewegungstypen*, Zeitschrift für Physik, 1927.
- H. P. Robertson, *The uncertainty principle*, Physical Review, 1929.
- E. Schrödinger, *Zum Heisenbergschen Unschärfeprinzip*, Sitzungsberichte der Preussischen Akademie der Wissenschaften, Physikalisch-mathematische Klasse, 1930.
- D. Gabor, *Theory of communication*, Journal of the Institution of Electrical Engineers, 1946.
