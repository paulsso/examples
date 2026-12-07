## 2.4 Transfer Matrices and Reflection Positivity

The Euclidean path integral contains an action, not a Hamiltonian, yet its correlators decay at rates that look like energy gaps. The **transfer matrix**, the operator that advances the system by one lattice step in imaginary time, makes the connection: its logarithm is the Hamiltonian. This sub chapter builds it for the free field and the Ising chain, then asks when a Euclidean theory has a Hamiltonian at all.

### 2.4.1 The Transfer Matrix of the Free Field

#### The Transfer Matrix and Mehler's Formula

The lattice action couples only neighbours, so `e^{−S}` factorizes. In **lattice-field units**, `φ_lat = φ/√a`, the action is `S = Σ_n[½(φ_{n+1} − φ_n)² + ½M²φ_n²]` with `M = ma`. Splitting each mass term evenly between the two bonds at that site gives

    e^{−S} = Π_n T(φ_n, φ_{n+1}),     T(φ, φ′) = exp(−¼M²φ² − ½(φ − φ′)² − ¼M²φ′²).

Read `T(φ, φ′)` as a matrix element between "position" states; the integral over each site's field is a matrix product, and periodicity closes it into a trace:

    Z = ∫ Π_n dφ_n Π_n T(φ_n, φ_{n+1}) = Tr T^N.

This is the construction the computational-physics book, Exercise 10.5, used for the Ising model: rows of spins there, time slices of a field here. `T` is symmetric, so `Z = Σ_k λ_k^N` over its real eigenvalues. The module's `gaussian_transfer_matrix(mass, spacing)` samples it on 201 field values in `[−10, 10]`, with the grid spacing as integration weight. Mehler's formula gives the imaginary-time kernel of a harmonic oscillator with mass `μ` and frequency `ω`:

    ⟨φ|e^{−τH}|φ′⟩ = √(μω/(2π sinh ωτ)) exp(−μω[(φ² + φ′²) cosh ωτ − 2φφ′]/(2 sinh ωτ)).

This has the form of `T`. Match the coefficients at `τ = a`. The cross term `φφ′` gives `μω/sinh(ωa) = 1`. The `φ²` term gives `μω cosh(ωa)/(2 sinh ωa) = ½ + M²/4`, so `cosh(ωa) = 1 + M²/2`, which is the defining equation of the lattice mass: `ωa = m̂`. The prefactor is then `√(1/2π)`. Therefore

    T = √(2π) e^{−aH},   H = oscillator of frequency ω = m̂/a,   λ_k = √(2π) e^{−m̂(k + ½)}.

The transfer matrix *is* the one-step imaginary-time evolution operator of an oscillator with the lattice frequency `m̂/a`, not the bare `m`; the advanced quantum mechanics book, §8.3.2, made the same match.

**Example 2.17** (The transfer-matrix spectrum). The program diagonalizes the grid matrix for `m = 1`, `a = 0.5` and compares the four largest eigenvalues with Mehler's prediction:

<<OUT 2.17>>

The eigenvalues match to ten digits, and `ω = m̂/a = 0.98986585` is the decay rate of Example 2.11 and the effective mass of Example 2.12. The advanced quantum mechanics book, Example 8.16, reports the same `0.98986585` at `Δτ = 0.5`: the imaginary-time oscillator and the 1D lattice field are one object.

#### Correlators as Sums over States

Inserting `φ` at two sites `n` apart into the trace,

    G(n) = Tr(T^{N−n} φ T^n φ) / Tr T^N  →  Σ_k |⟨0|φ|k⟩|² (λ_k/λ₀)^n   as N → ∞,

where `|0⟩` is the eigenvector of the largest eigenvalue and `φ` acts as multiplication by the field value. This is Example 2.4's spectral formula on the lattice. The decay rate is the gap `m̂ = ln(λ₀/λ₁)`: a correlation length is an energy gap measured in imaginary time. For the oscillator `φ` connects the ground state only to the first excited state, with `|⟨0|φ|1⟩|² = 1/(2μω) = 1/(2 sinh m̂)`.

**Example 2.18** (One state in the phi channel). The program computes the matrix elements `⟨0|φ|k⟩` from the grid eigenvectors of `T`:

<<OUT 2.18>>

Only `k = 1` is reached, with weight `1/(2 sinh m̂)`, which in physical units is `G(0)` of Example 2.11. That is why Example 2.12's effective mass was flat; in an interacting theory `φ` also reaches `k = 3, 5, …` (Example 2.4).

#### Exercises

**Exercise 2.18.** Carry out the matching of Mehler's kernel to `T` and show that the prefactor `√(μω/(2π sinh ωa))` is exactly `1/√(2π)`. What is the "mass" `μ` of the oscillator, in lattice units?

<details><summary>Answer</summary>

From the cross term, `μω = sinh(ωa)`, so `μω/(2π sinh ωa) = 1/(2π)` and the prefactor is `1/√(2π)`. With `ωa = m̂` and time measured in lattice steps (`a = 1`), `μ = sinh(m̂)/m̂`, which is `1.04133` for `m̂ = 0.49493` and tends to 1 as `m̂ → 0`.

</details>

**Exercise 2.19.** Show that on a ring of `N` sites, the finite-`N` formula `G(n) = Tr(T^{N−n}φT^nφ)/Tr T^N` contains terms `(λ_k/λ₀)^{N−n}` as well as `(λ_k/λ₀)^n`. Which feature of §2.3.2 do they produce?

<details><summary>Answer</summary>

`Tr(T^{N−n}φT^nφ) = Σ_{j,k} λ_j^{N−n} λ_k^n |⟨j|φ|k⟩|²`. The `(j, k) = (0, 1)` term decays with `n`; the `(1, 0)` term, `λ₁^{N−n}λ₀^n`, decays with `N − n`. These are the images of §2.3.2, which produce the cosh form and the drop of the effective mass near `N/2`.

</details>

### 2.4.2 Partition Functions and the Ising Chain

#### One Partition Function, Three Ways

With the measure `Π_n dφ_n/√(2π)` the lattice path integral can be evaluated three ways: as `det(−Δ + M²)^{−1/2} = 1/(2 sinh(Nm̂/2))` (§2.2.1), as `Σ_k e^{−Nm̂(k + ½)}` from the trace, and as the thermal `1/(2 sinh(βω/2))` of an oscillator with `ω = m̂/a` at `β = Na`.

**Example 2.19** (One partition function, three ways). For `N = 16`, `m = 1`, `a = 0.5`, the program computes `ln Z` from `lattice_log_partition_1d` (a determinant), from the trace of `T^N` with the grid eigenvalues, and from the thermal formula:

<<OUT 2.19>>

The three agree *exactly*, not just as `a → 0`: the lattice field is an exact thermal oscillator of frequency `0.98987`, which is why its `ln Z` differs from the continuum `−3.99966`. A discretization is less an approximation than an exact theory with slightly different parameters, which the continuum limit tunes back.

#### Long Imaginary Time Projects onto the Ground State

As imaginary time grows, the largest term dominates, `Z = e^{−βE₀}(1 + e^{−β(E₁ − E₀)} + …)`, and the free energy approaches the ground-state energy:

    F = −ln Z/β = E₀ − (1/β) ln(1 + e^{−βΔ} + …)  →  E₀,   Δ = E₁ − E₀.

For the oscillator exactly, `F = ω/2 + ln(1 − e^{−βω})/β`. An infinitely long imaginary time selects the vacuum; the quantum field theory book, §4.3.3, obtained the same projection from the `iε`.

**Example 2.20** (Long imaginary time projects onto the ground state). The program evaluates the free energy from the determinant for ring lengths `N = 2` to `64` at `m = 1`, `a = 0.5`:

<<OUT 2.20>>

By `β = 8` the free energy is within `5 × 10⁻⁵` of `ω/2`, and by `β = 32` at rounding level: the approach is `F − ω/2 ≈ −e^{−βω}/β`, at the rate of the gap. The vacuum energy obtained this way is what the effective potential of [Chapter 8](08-effective-potential.md) generalizes to a field held at a fixed value.

#### The Ising Chain

The field need not be continuous. Replace `φ_n` by an Ising spin `s_n = ±1` with energy `−J Σ s_n s_{n+1}` at temperature `T`, and write `K = J/(k_BT)`. The Boltzmann weight factorizes into `Π_n T(s_n, s_{n+1})` with the 2 × 2 transfer matrix

    T = [[e^K, e^{−K}], [e^{−K}, e^K]],   eigenvalues 2 cosh K and 2 sinh K,

with eigenvectors `(1, ±1)/√2`. A ring has `Z = (2 cosh K)^N + (2 sinh K)^N` (`ising_ring_partition`), and since the spin maps one eigenvector to the other, the infinite chain has `⟨s₀s_r⟩ = (λ₁/λ₀)^r = tanh^r K`, and the correlation length is

    ξ = 1/ln(λ₀/λ₁) = 1/ln coth K.

**Example 2.21** (The Ising chain: the same construction with a spin). At `K = 1` the program diagonalizes `T`, compares `Z` for a ring of 10 spins with the sum over all `2¹⁰` configurations (`ising_ring_partition_brute`), checks the ring correlator `⟨s₀s₃⟩` against the formula with images, and evaluates `ξ` with `ising_chain_correlation_length`:

<<OUT 2.21>>

The trace reproduces the brute-force sum, and the ring correlator shows the same images as the free field's cosh form. The correlation length, `3.67` sites at `K = 1`, is finite at every `K` because `2 sinh K < 2 cosh K`: the gap never closes, and the one-dimensional Ising model has **no phase transition**. In two dimensions the row-to-row transfer matrix that Onsager (1944) diagonalized has a gap that closes at a finite `K_c`; [§7.3.1](07-critical-phenomena.md#731-exact-decimation-of-the-ising-chain) decimates this chain, and Chapters 7 and 12 follow the two-dimensional story from the computational-physics book, §10.3.2.

#### Exercises

**Exercise 2.20.** For the 1D Ising chain with `T = [[e^K, e^{−K}], [e^{−K}, e^K]]`, show that `ξ = 1/ln coth K`, and evaluate it at `K = 0.5`.

<details><summary>Answer</summary>

The eigenvalues are `2 cosh K` (eigenvector `(1, 1)`) and `2 sinh K` (eigenvector `(1, −1)`), so `ξ = 1/ln(λ₀/λ₁) = 1/ln(coth K) = 1.2954428` sites at `K = 0.5`. `ising_chain_correlation_length(0.5)` gives the same value.

</details>

**Exercise 2.21.** Show that `ξ ≈ e^{2K}/2` at large `K`, and compare with Example 2.21 at `K = 1`.

<details><summary>Answer</summary>

`coth K = (1 + e^{−2K})/(1 − e^{−2K})`, so `ln coth K = 2e^{−2K} + O(e^{−6K})` and `ξ ≈ e^{2K}/2`. At `K = 1` this gives `e²/2 = 3.6945`, against the exact `3.6718609`; the difference is the `e^{−6K}` term.

</details>

**Exercise 2.22.** Example 2.20 gives `F − ω/2 = −4.548 × 10⁻⁵` at `β = 8`. Assuming you know `E₀ = ω/2` but not the gap, extract the gap from this number.

<details><summary>Answer</summary>

`F − E₀ = ln(1 − e^{−βΔ})/β` for the oscillator, so `e^{−βΔ} = 1 − e^{β(F − E₀)}` and `Δ = −ln(1 − e^{β(F − E₀)})/β`. With `β(F − E₀) = −3.6384 × 10⁻⁴`, `1 − e^{−3.6384×10⁻⁴} = 3.6377 × 10⁻⁴` and `Δ = 7.919/8 = 0.98987`, the lattice frequency.

</details>

### 2.4.3 Reflection Positivity

A Euclidean theory obtained by Wick rotation inherits a positivity property from the norms of Hilbert space, and whether a given Euclidean action defines a quantum theory turns on that property.

#### The Reflection and the Positivity Condition

Let `Θ` reflect imaginary time, `τ → −τ`, and let it act on an observable `F` (a function of the fields) by reflecting the fields' arguments and taking the complex conjugate. **Reflection positivity** is the requirement that

    ⟨Θ(F) F⟩ ≥ 0   for every F supported at τ > 0.

In a theory with a Hilbert space this is a norm. If `F` creates the state `F|0⟩` by acting at positive times, `Θ(F)` is its Hermitian conjugate acting at negative times, and `⟨Θ(F)F⟩ = ‖F|0⟩‖² ≥ 0`. For `F = Σ_i c_i x(τ_i)` it reads `Σ_ij c_i c_j G(τ_i + τ_j) ≥ 0`, true when the spectral weights of Example 2.4 are non-negative.

On a lattice the plane can pass through a row of sites (**site reflection**) or midway between rows (**link reflection**). For link reflection between sites 0 and 1, the integral over the fields at sites `1, 2, …`, weighted by `F` and the transfer matrices, defines a function `Ψ_F(φ₁)`; by symmetry the other half gives `Ψ_F(φ₀)*`, and the single bond crossing the plane gives `T(φ₀, φ₁)`:

    Z ⟨Θ(F)F⟩ = ∫ dφ₀ dφ₁ Ψ_F(φ₀)* T(φ₀, φ₁) Ψ_F(φ₁) = ⟨Ψ_F|T|Ψ_F⟩.

Since `Ψ_F` can be essentially any function, link reflection positivity holds exactly when `T` is a **positive operator**, all its eigenvalues non-negative. Then `H = −(1/a) ln(T/λ_norm)` exists, is Hermitian and is bounded below, which is what a Euclidean theory needs to be the continuation of a unitary one. The Gaussian kernel is positive: `T = DKD` with `D` multiplication by `e^{−M²φ²/4}` and `K(φ, φ′) = e^{−(φ − φ′)²/2}`, a convolution whose Fourier transform `√(2π)e^{−p²/2}` is positive, so `⟨f|T|f⟩ = ⟨Df|K|Df⟩ ≥ 0`. The ladder of Example 2.17 is that Hermitian `H`. For site reflection no bond crosses the plane, and `Z⟨Θ(F)F⟩ = ∫dφ₀ |Ψ_F(φ₀)|² ≥ 0` for any real symmetric `T`.

**Example 2.22** (An antiferromagnet has no positive transfer matrix). Take the Ising chain with `K = −0.5`, an antiferromagnet. Its transfer matrix has eigenvalues `2 cosh K > 0` and `2 sinh K < 0`. The program evaluates both kinds of reflection for `F = s₁` on a 12-spin ring by enumeration:

<<OUT 2.22>>

Under link reflection `s₁` maps to `s₀`, and `⟨s₀s₁⟩ = −0.462 < 0`: link reflection positivity fails, as it must with a negative eigenvalue. Under site reflection `s₁` maps to `s₋₁`, and `⟨s₋₁s₁⟩ = +0.214 > 0`. The antiferromagnet is a good statistical system; it lacks only a Hamiltonian for a *single* step, since `−ln T` would need the logarithm of a negative number. `T²` is positive, so a Hamiltonian exists for steps of `2a`, the period of the staggered order.

#### Improved Actions and Their Ghosts

A tempting remedy for the `O(a²)` errors of §2.3.3 is the five-point derivative

    −Δ_imp φ_n = (φ_{n+2} − 16φ_{n+1} + 30φ_n − 16φ_{n−1} + φ_{n−2})/12

approximates `−∂²` with an `O(a⁴)` error instead of `O(a²)`. Its symbol is `(1 − cos k)(7 − cos k)/3`, which agrees with `k²` to order `k⁴`. But the action now couples next-nearest neighbours. In terms of `c = cos k` the propagator is `3/((c − c₁)(c − c₂))` with `c₁,₂ = 4 ∓ √(9 − 3M²)`. Partial fractions and the integral `∫dk/2π e^{ikn}/(cosh E − cos k) = e^{−E|n|}/sinh E` give

    G(n) = w₁ e^{−E₁|n|} + w₂ e^{−E₂|n|},   cosh E_i = c_i,   w₁ = 3/((c₂ − c₁) sinh E₁) > 0,   w₂ = −3/((c₂ − c₁) sinh E₂) < 0.

A second state `E₂` at the cutoff scale accompanies the physical one, with a *negative* weight: a "ghost" that no Hilbert space contains.

**Example 2.23** (An improved action and its ghost). For `M = ma = 1`, the program inverts the improved kernel on a 64-site ring, compares with the two-exponential formula, and evaluates the reflection-positivity Gram matrix `⟨Θ(φ_i)φ_j⟩ = G(i + j)` for `F = c₁φ₁ + c₂φ₂`:

<<OUT 2.23>>

The physical mass improves, `E₁ = 1.0063` against the standard `0.9624`, but the ghost at `E₂ = 2.55` has weight `w₂ = −0.096`, and the Gram matrix has a negative determinant and a negative eigenvalue: some `F` has `⟨Θ(F)F⟩ < 0`. (For the standard action the determinant is zero, its propagator being one exponential.) The ghost decouples as `a → 0`, so improved actions are widely used; but at finite spacing they define no quantum Hamiltonian, and their effective mass approaches its plateau from below.

#### Exercises

**Exercise 2.23.** For the improved action of Example 2.23, find the ghost's energy `E₂` in the limit `M → 0`. Does the ghost approach the physical state as the lattice becomes finer?

<details><summary>Answer</summary>

At `M = 0`, `c₂ = 4 + √9 = 7` and `E₂ = arccosh 7 = 2.6339` in lattice units, so the ghost sits at `2.63/a` in physical units. As `a → 0` at fixed physical mass, `M = ma → 0` and the ghost's energy grows like `1/a` while the physical `E₁/a → m`. Its contribution at fixed `x = na` falls like `e^{−2.63x/a}`.

</details>

**Exercise 2.24.** A Monte Carlo simulation samples `e^{−S_E}` and does not care whether the action is reflection positive. Why should a lattice practitioner care?

<details><summary>Answer</summary>

Sampling needs only a positive weight, but reading results as masses and matrix elements needs a Hilbert space: with `w_k ≥ 0` the effective mass decreases monotonically to the lowest energy. With negative weights it can rise towards its plateau, plateaus can be mimicked or hidden, and variational methods built on positive-definite correlator matrices can fail.

</details>

## Further reading

- G. C. Wick, *Properties of Bethe–Salpeter wave functions*, Physical Review, 1954.
- K. Osterwalder and R. Schrader, *Axioms for Euclidean Green's functions*, Communications in Mathematical Physics, 1973.
- M. Kac, *On distributions of certain Wiener functionals*, Transactions of the American Mathematical Society, 1949.
- S. Coleman, *There are no Goldstone bosons in two dimensions*, Communications in Mathematical Physics, 1973.
- L. Onsager, *Crystal statistics. I. A two-dimensional model with an order-disorder transition*, Physical Review, 1944.
- J. Glimm and A. Jaffe, *Quantum Physics: A Functional Integral Point of View*, 2nd ed., Springer, 1987.
- I. Montvay and G. Münster, *Quantum Fields on a Lattice*, Cambridge University Press, 1994.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed., Oxford University Press, 2002.
