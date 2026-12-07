## 2.4 Transfer Matrices and Reflection Positivity

The Euclidean path integral has no Hamiltonian in it, only an action. Yet the correlators of §2.3 decay at rates that look like energy gaps, and the partition functions of §2.2 look like thermal traces. The **transfer matrix** makes the connection explicit: it is the operator that advances the system by one lattice step in imaginary time, and its logarithm is the Hamiltonian. This sub chapter builds it for the free field, recovers the oscillator, does the same for the Ising chain, and then asks the question the Osterwalder–Schrader theorem answers: when does a Euclidean theory have a Hamiltonian at all?

### 2.4.1 The Transfer Matrix of the Free Field

#### Factorizing the Weight

The lattice action couples only neighbouring sites, so `e^{−S}` is a product of factors, each depending on two neighbours. It is convenient to work in **lattice-field units**, `φ_lat = φ/√a`, in which the 1D action becomes `S = Σ_n[½(φ_{n+1} − φ_n)² + ½M²φ_n²]` with `M = ma` (the factor `a` disappears). Split each site's mass term evenly between the two bonds that touch it, `½M²φ_n² = ¼M²φ_n² + ¼M²φ_n²`. Then

    e^{−S} = Π_n T(φ_n, φ_{n+1}),     T(φ, φ′) = exp(−¼M²φ² − ½(φ − φ′)² − ¼M²φ′²).

Read `T(φ, φ′)` as the matrix element of an operator between "position" states `|φ⟩` and `|φ′⟩`. The integral over the field at each site is then a matrix product, and the periodic boundary condition closes it into a trace:

    Z = ∫ Π_n dφ_n Π_n T(φ_n, φ_{n+1}) = Tr T^N.

This is the same construction as the Ising transfer matrix, which the computational-physics book, Exercise 10.5, used to reduce the cost of a two-dimensional partition function to that of a matrix power: rows of spins there, time slices of a field here. The symmetric split of the mass term makes `T` a symmetric kernel. The module's `gaussian_transfer_matrix(mass, spacing)` samples it on a uniform grid of 201 field values in `[−10, 10]`, with the grid spacing `h` as the integration weight, so that matrix products approximate the integrals over intermediate fields.

**Example 2.20** (e^(−S) is a product of transfer-matrix elements). The program draws five random field values (seeded), evaluates the product of the exact kernel `T` around the ring, and compares with the action computed from the module's kernel, `½φᵀ(−Δ + M²)φ`:

<<OUT 2.20>>

The two agree to ten digits. The factorization is exact, not an approximation: it is the action rewritten. The grid version of `T` is symmetric to rounding, as a real symmetric kernel must be.

#### The Spectrum, from Mehler's Formula

A real symmetric operator has real eigenvalues `λ₀ ≥ λ₁ ≥ …` and orthonormal eigenvectors. In terms of them,

    Z = Tr T^N = Σ_k λ_k^N.

For the Gaussian `T` the spectrum is known in closed form. Mehler's formula gives the imaginary-time kernel of a harmonic oscillator with mass `μ` and frequency `ω`:

    ⟨φ|e^{−τH}|φ′⟩ = √(μω/(2π sinh ωτ)) exp(−μω[(φ² + φ′²) cosh ωτ − 2φφ′]/(2 sinh ωτ)).

This has exactly the form of `T`: a Gaussian in `φ` and `φ′` with a cross term. Match the coefficients at `τ = a`. The cross term `φφ′` gives `μω/sinh(ωa) = 1`. The `φ²` term gives `μω cosh(ωa)/(2 sinh ωa) = ½ + M²/4`, so `cosh(ωa) = 1 + M²/2`, which is the defining equation of the lattice mass: `ωa = m̂`. The prefactor is then `√(1/2π)`. Therefore

    T = √(2π) e^{−aH},   H = oscillator of frequency ω = m̂/a,   λ_k = √(2π) e^{−m̂(k + ½)}.

The transfer matrix *is* the imaginary-time evolution operator for one lattice step, and the Hamiltonian it defines is a harmonic oscillator, but with the lattice frequency `m̂/a`, not the bare `m`. The advanced quantum mechanics book, §8.3.2, made the same match for a quantum particle on a time lattice and found the same lowered frequency.

**Example 2.21** (The transfer-matrix spectrum). The program diagonalizes the grid matrix for `m = 1`, `a = 0.5` and compares the four largest eigenvalues with Mehler's prediction:

<<OUT 2.21>>

The eigenvalues match `√(2π)e^{−m̂(k+½)}` to ten digits, and the ratio of the two largest gives the lattice mass, `ln(λ₀/λ₁) = m̂ = 0.49493292`. The frequency `ω = m̂/a = 0.98986585` is the decay rate per unit length that Example 2.13 found in the propagator and Example 2.15 read off as an effective mass. The advanced quantum mechanics book, Example 8.16, reports the same `0.98986585` for its time step `Δτ = 0.5`: the oscillator in imaginary time and the 1D free field on a lattice are one and the same object. A grid of 201 points with spacing 0.1 is ample, because the kernel varies on scales of order 1 and the eigenfunctions are smooth Gaussians times polynomials.

#### Correlators as Sums over States

Correlators follow the same way. Inserting `φ` at two sites `n` apart into the trace,

    G(n) = Tr(T^{N−n} φ T^n φ) / Tr T^N  →  Σ_k |⟨0|φ|k⟩|² (λ_k/λ₀)^n   as N → ∞,

where `|0⟩` is the eigenvector of the largest eigenvalue and `φ` acts as multiplication by the field value. This is Example 2.5's spectral formula on the lattice: a sum of decaying exponentials `e^{−(E_k − E₀)na}` with non-negative weights. The decay rate of correlations is the gap of `−ln T`: `m̂ = ln(λ₀/λ₁)`, provided `⟨0|φ|1⟩ ≠ 0`. A correlation length is an energy gap, measured in imaginary time.

For the oscillator, `φ` is the position operator, which connects the ground state only to the first excited state, with `|⟨0|φ|1⟩|² = 1/(2μω) = 1/(2 sinh m̂)`.

**Example 2.22** (One state in the phi channel). The program computes the matrix elements `⟨0|φ|k⟩` from the grid eigenvectors of `T`:

<<OUT 2.22>>

Only `k = 1` is reached. The others vanish to `10⁻³¹`, far below rounding of the weight itself. The single weight equals `1/(2 sinh m̂) = 0.97014250`, and converted back to physical units it is `G(0) = 0.48507125` of Example 2.13. This is why the effective mass of Example 2.15 had no approach to a plateau: there was only one state to see. In an interacting theory `φ` reaches `k = 3, 5, …` as well (Example 2.5), and the effective mass settles only at large `n`.

#### Exercises

**Exercise 2.22.** Carry out the matching of Mehler's kernel to `T` and show that the prefactor `√(μω/(2π sinh ωa))` is exactly `1/√(2π)`. What is the "mass" `μ` of the oscillator, in lattice units?

<details><summary>Answer</summary>

From the cross term, `μω = sinh(ωa)`, so `μω/(2π sinh ωa) = 1/(2π)` and the prefactor is `1/√(2π)`. With `ωa = m̂` and time measured in lattice steps (`a = 1`), `μ = sinh(m̂)/m̂`, which is `1.04133` for `m̂ = 0.49493` and tends to 1 as `m̂ → 0`. The lattice oscillator has both a slightly wrong frequency and a slightly wrong mass, as the advanced quantum mechanics book, §8.3.2, also found.

</details>

**Exercise 2.23.** Show that on a ring of `N` sites, the finite-`N` formula `G(n) = Tr(T^{N−n}φT^nφ)/Tr T^N` contains terms `(λ_k/λ₀)^{N−n}` as well as `(λ_k/λ₀)^n`. Which feature of §2.3.2 do they produce?

<details><summary>Answer</summary>

Inserting eigenvectors, `Tr(T^{N−n}φT^nφ) = Σ_{j,k} λ_j^{N−n} λ_k^n |⟨j|φ|k⟩|²`. The terms with `j = 0`, `k = 1` give `λ₀^{N−n}λ₁^n`, decaying with `n`; those with `j = 1`, `k = 0` give `λ₁^{N−n}λ₀^n`, growing with `n` and decaying with `N − n`. These are the images of §2.3.2, the backward route around the ring, and they produce the cosh form and the drop of the effective mass near `N/2`. In thermal language they are contributions from the thermally excited state `j = 1` at temperature `1/(Na)`.

</details>

**Exercise 2.24.** The grid in Example 2.21 has spacing `h = 0.1`. Estimate how small `h` must be for the grid transfer matrix to stay accurate if the action were `S = Σ[(φ_{n+1} − φ_n)²/(2ε) + …]` with a small time step `ε`.

<details><summary>Answer</summary>

The kinetic factor `e^{−(φ − φ′)²/(2ε)}` has width `√ε` in `φ − φ′`, and the equal-weight rule integrates it accurately only if `h` is well below `√ε`. As `ε → 0` the field grid must be refined as `√ε`, which the advanced quantum mechanics book, Exercise 8.19, demonstrates by failure. In lattice-field units with `ε = 1` the width is 1 and `h = 0.1` is ample.

</details>

### 2.4.2 Partition Functions and the Ising Chain

#### One Partition Function, Three Ways

Combine the results. With the measure `Π_n dφ_n/√(2π)`, the lattice path integral can be evaluated in three independent ways. As a Gaussian integral it is `det(−Δ + M²)^{−1/2}`, which the determinant identity of §2.2.1 turns into `1/(2 sinh(Nm̂/2))`. As a trace it is `Σ_k (λ_k/√(2π))^N = Σ_k e^{−Nm̂(k + ½)}`, the same geometric series summed. And as a thermal partition function it is `Tr e^{−βH}` for an oscillator of frequency `ω = m̂/a` at `β = Na`, which is `1/(2 sinh(βω/2))`, the same number again.

**Example 2.23** (One partition function, three ways). For `N = 16`, `m = 1`, `a = 0.5`, the program computes `ln Z` from `lattice_log_partition_1d` (a determinant), from the trace of `T^N` with the grid eigenvalues, and from the thermal formula:

<<OUT 2.23>>

The three agree to eight decimals, and they agree *exactly*, not just as `a → 0`. The lattice field at spacing `0.5` is an exact thermal oscillator; it is merely an oscillator of frequency `0.98987` instead of 1, so its `ln Z` differs from the continuum oscillator's `−3.99966` by the frequency shift. This is a recurring pattern on the lattice. A discretization is not an approximation to the continuum theory so much as an exact theory with slightly different parameters, and the job of the continuum limit is to tune those parameters back.

#### Long Imaginary Time Projects onto the Ground State

As the length of imaginary time grows, the partition function is dominated by its largest term, `Z = e^{−βE₀}(1 + e^{−β(E₁ − E₀)} + …)`, and the free energy approaches the ground-state energy:

    F = −ln Z/β = E₀ − (1/β) ln(1 + e^{−βΔ} + …)  →  E₀,   Δ = E₁ − E₀.

For the oscillator exactly, `F = ω/2 + ln(1 − e^{−βω})/β`. In field theory this is how the vacuum is selected: an infinitely long imaginary time is an infinitely low temperature, and only the ground state survives. The quantum field theory book, §4.3.3, obtained the same projection from the `iε`; here it is a Boltzmann factor.

**Example 2.24** (Long imaginary time projects onto the ground state). The program evaluates the free energy from the determinant for ring lengths `N = 2` to `64` at `m = 1`, `a = 0.5`:

<<OUT 2.24>>

At `β = 1` the free energy is far from `ω/2`; by `β = 8` (`N = 16`) it is within `5 × 10⁻⁵`, and by `β = 32` the difference is at the level of rounding. The approach is exponential, `F − ω/2 ≈ −e^{−βω}/β`, at the rate of the gap. In the language of the dictionary, `−F` is the logarithm of the partition function per unit imaginary time, and the vacuum energy density of a field theory is its zero-temperature limit. This is the quantity that the effective potential of Chapter 8 generalizes to a field held at a fixed value.

#### The Ising Chain

Nothing in the construction required the field to be continuous. Replace `φ_n` by an Ising spin `s_n = ±1` with energy `−J Σ s_n s_{n+1}` at temperature `T`, and write `K = J/(k_BT)`. The Boltzmann weight factorizes into `Π_n T(s_n, s_{n+1})` with the 2 × 2 transfer matrix

    T = [[e^K, e^{−K}], [e^{−K}, e^K]],   eigenvalues 2 cosh K and 2 sinh K,

with eigenvectors `(1, 1)/√2` and `(1, −1)/√2`. The partition function of a ring is `Z = (2 cosh K)^N + (2 sinh K)^N`, which the module computes as `ising_ring_partition`. The spin `s` maps the first eigenvector to the second, so the spin-spin correlator on an infinite chain is a single exponential, `⟨s₀s_r⟩ = (λ₁/λ₀)^r = tanh^r K`, and the correlation length is

    ξ = 1/ln(λ₀/λ₁) = 1/ln coth K.

**Example 2.25** (The Ising chain: the same construction with a spin). At `K = 1` the program diagonalizes `T`, compares `Z` for a ring of 10 spins with the sum over all `2¹⁰` configurations (`ising_ring_partition_brute`), checks the ring correlator `⟨s₀s₃⟩` against the formula with images, and evaluates `ξ` with `ising_chain_correlation_length`:

<<OUT 2.25>>

The trace of `T¹⁰` reproduces the brute-force sum, and the correlator on the ring is `(t^r + t^{N−r})/(1 + t^N)` with `t = tanh K`: the same images as the free field's cosh form, now with a spin. The correlation length is `3.67` sites at `K = 1`. It is finite at every `K`, because `2 sinh K < 2 cosh K` strictly. It grows as the temperature drops, like `e^{2K}/2`, but it diverges only at `T = 0`. In the dictionary, the chain is a quantum system with a nonzero gap at every temperature: the one-dimensional Ising model has **no phase transition**. Two dimensions are different. The two-dimensional model's row-to-row transfer matrix, which Onsager (1944) diagonalized, has a gap that closes at a finite `K_c`, and Chapter 7 and Chapter 12 follow that story from the computational-physics book, §10.3.2, onward. The decimation that Chapter 7 applies to this same chain turns the transfer matrix into a renormalization-group map.

#### Exercises

**Exercise 2.25.** For the 1D Ising chain with `T = [[e^K, e^{−K}], [e^{−K}, e^K]]`, show that `ξ = 1/ln coth K`, and evaluate it at `K = 0.5`.

<details><summary>Answer</summary>

The eigenvalues are `2 cosh K` (eigenvector `(1, 1)`) and `2 sinh K` (eigenvector `(1, −1)`), so `ξ = 1/ln(λ₀/λ₁) = 1/ln(coth K) = 1.2954428` sites at `K = 0.5`. Diagonalizing `T` numerically with `ising_chain_correlation_length(0.5)` gives the same value. `ξ` is finite at every `T > 0`, so there is no phase transition in one dimension.

</details>

**Exercise 2.26.** Show that `ξ ≈ e^{2K}/2` at large `K`, and compare with Example 2.25 at `K = 1`.

<details><summary>Answer</summary>

`coth K = (1 + e^{−2K})/(1 − e^{−2K})`, so `ln coth K = 2e^{−2K} + O(e^{−6K})` and `ξ ≈ e^{2K}/2`. At `K = 1` this gives `e²/2 = 3.6945`, against the exact `3.6718609`; the difference is the `e^{−6K}` term. The correlation length grows exponentially as `T → 0`, but never becomes infinite at a nonzero temperature.

</details>

**Exercise 2.27.** Example 2.24 gives `F − ω/2 = −4.548 × 10⁻⁵` at `β = 8`. Assuming you know `E₀ = ω/2` but not the gap, extract the gap from this number.

<details><summary>Answer</summary>

`F − E₀ = ln(1 − e^{−βΔ})/β` for the oscillator, so `e^{−βΔ} = 1 − e^{β(F − E₀)}` and `Δ = −ln(1 − e^{β(F − E₀)})/β`. With `β(F − E₀) = −3.6384 × 10⁻⁴`, `1 − e^{−3.6384×10⁻⁴} = 3.6377 × 10⁻⁴` and `Δ = 7.919/8 = 0.98987`, the lattice frequency. Path-integral Monte Carlo codes extract gaps from the temperature dependence of thermodynamic quantities in exactly this way.

</details>

### 2.4.3 Reflection Positivity

Every Euclidean theory derived from a quantum one by Wick rotation inherits a positivity property from the positivity of norms in Hilbert space. The converse question, whether a given Euclidean action defines a quantum theory, turns on that property. This section states it, shows it failing for two lattice systems, and connects it to the existence of a Hermitian Hamiltonian.

#### The Reflection and the Positivity Condition

Let `Θ` reflect imaginary time, `τ → −τ`, and let it act on an observable `F` (a function of the fields) by reflecting the fields' arguments and taking the complex conjugate. **Reflection positivity** is the requirement that

    ⟨Θ(F) F⟩ ≥ 0   for every F supported at τ > 0.

In a theory with a Hilbert space this is a norm. If `F` creates the state `F|0⟩` by acting at positive times, `Θ(F)` is its Hermitian conjugate acting at negative times, and `⟨Θ(F)F⟩ = ‖F|0⟩‖² ≥ 0`. Example 2.5 was a special case: there `F = Σ_i c_i x(τ_i)` and the condition reads `Σ_ij c_i c_j G(τ_i + τ_j) ≥ 0`, which holds because every weight `|⟨0|x|n⟩|²` is non-negative.

On a lattice there are two natural reflection planes: through a row of sites (**site reflection**) or midway between two rows (**link reflection**). For a nearest-neighbour action the two lead to different conditions on `T`. For link reflection between sites 0 and 1, split the path integral at the plane. The integral over the fields at sites `1, 2, …`, weighted by `F` and the transfer matrices, defines a function `Ψ_F(φ₁)`; by symmetry the other half gives `Ψ_F(φ₀)*`, and the single bond crossing the plane gives `T(φ₀, φ₁)`:

    Z ⟨Θ(F)F⟩ = ∫ dφ₀ dφ₁ Ψ_F(φ₀)* T(φ₀, φ₁) Ψ_F(φ₁) = ⟨Ψ_F|T|Ψ_F⟩.

Since `Ψ_F` can be essentially any function, link reflection positivity holds exactly when `T` is a **positive operator**, all its eigenvalues non-negative. For site reflection no bond crosses the plane, and `Z⟨Θ(F)F⟩ = ∫dφ₀ |Ψ_F(φ₀)|² ≥ 0` for any real symmetric `T`.

**Example 2.26** (An antiferromagnet has no positive transfer matrix). Take the Ising chain with `K = −0.5`, an antiferromagnet. Its transfer matrix has eigenvalues `2 cosh K > 0` and `2 sinh K < 0`. The program evaluates both kinds of reflection for `F = s₁` on a 12-spin ring by enumeration:

<<OUT 2.26>>

Under link reflection `s₁` maps to `s₀`, and `⟨s₀s₁⟩ = −0.462 < 0`: link reflection positivity fails, as it must with a negative eigenvalue. Under site reflection `s₁` maps to `s₋₁`, and `⟨s₋₁s₁⟩ = +0.214 > 0`. (The small differences from `tanh K` and `tanh² K` are the ring's images.) The antiferromagnet is a perfectly good statistical system; what it lacks is a Hamiltonian for a *single* step, since `−ln T` would require the logarithm of a negative number. Its two-step transfer matrix `T²` is positive, and a Hamiltonian exists for steps of `2a`: the staggered order of an antiferromagnet repeats every two sites, and so does its quantum description.

#### Positive Transfer Matrices and a Hermitian Hamiltonian

When `T` is a positive operator with a largest eigenvalue, one can define

    H = −(1/a) ln(T/λ_norm),

and `H` is Hermitian (because `T` is symmetric) and bounded below (because `T` is bounded). This is what a Euclidean theory needs to be the continuation of a unitary one: a Hermitian generator of time translations whose spectrum starts somewhere. For the Gaussian kernel, positivity is easy to see. Write `T = D K D` with `D` multiplication by `e^{−M²φ²/4}` and `K(φ, φ′) = e^{−(φ − φ′)²/2}`. `K` is a convolution with a Gaussian, whose Fourier transform `√(2π)e^{−p²/2}` is positive, so `K` is a positive operator, and then `⟨f|DKD|f⟩ = ⟨Df|K|Df⟩ ≥ 0` for every `f`.

**Example 2.27** (The Hamiltonian behind the transfer matrix). The program takes the logarithms of the six largest grid eigenvalues of `T` at `m = 1`, `a = 0.5`, and compares the levels with the oscillator ladder `ω(k + ½)`:

<<OUT 2.27>>

The reconstructed Hamiltonian has the evenly spaced ladder of an oscillator with `ω = 0.98986585`, starting at the zero-point energy `0.49493292`. The leading eigenvalues are all positive. The smallest ones on the 201-point grid, below about `10⁻¹⁶` of the largest, are rounding noise and come with either sign, which is why the program checks positivity only where the eigenvalues are resolved. The free lattice field is reflection positive, and the Hamiltonian it defines is exactly the one Mehler's formula promised.

#### Improved Actions and Their Ghosts

Section 2.3.3 found that the standard lattice action has `O(a²)` errors. A tempting remedy is a better derivative. The five-point formula

    −Δ_imp φ_n = (φ_{n+2} − 16φ_{n+1} + 30φ_n − 16φ_{n−1} + φ_{n−2})/12

approximates `−∂²` with an `O(a⁴)` error instead of `O(a²)`. Its symbol is `(1 − cos k)(7 − cos k)/3`, which agrees with `k²` to order `k⁴`. But the action now couples next-nearest neighbours, and that changes the spectral structure. In terms of `c = cos k` the propagator is `3/((c − c₁)(c − c₂))` with `c₁,₂ = 4 ∓ √(9 − 3M²)`. Partial fractions and the integral `∫dk/2π e^{ikn}/(cosh E − cos k) = e^{−E|n|}/sinh E` give

    G(n) = w₁ e^{−E₁|n|} + w₂ e^{−E₂|n|},   cosh E_i = c_i,   w₁ = 3/((c₂ − c₁) sinh E₁) > 0,   w₂ = −3/((c₂ − c₁) sinh E₂) < 0.

The physical state `E₁` is accompanied by a second state `E₂` at the scale of the cutoff, and its weight is *negative*. No Hilbert space has a state of negative norm, so this "ghost" signals that reflection positivity has failed.

**Example 2.28** (An improved action and its ghost). For `M = ma = 1`, the program inverts the improved kernel on a 64-site ring, compares with the two-exponential formula, and evaluates the reflection-positivity Gram matrix `⟨Θ(φ_i)φ_j⟩ = G(i + j)` for `F = c₁φ₁ + c₂φ₂`:

<<OUT 2.28>>

The improvement works for the physical mass: `E₁ = 1.0063` is much closer to the continuum value 1 than the standard action's `m̂ = 0.9624`. But the propagator now contains a second exponential with `E₂ = 2.55` and the negative weight `w₂ = −0.096`. The Gram matrix has a negative determinant, `−3.34 × 10⁻⁶`, equal to the closed form `w₁w₂ e^{−2E₁−2E₂}(e^{−E₁} − e^{−E₂})²`, and so a negative eigenvalue: there is an `F` with `⟨Θ(F)F⟩ < 0`. For the standard action the same determinant is exactly zero, because its infinite-lattice propagator is a single exponential. The ghost lives at the cutoff scale and decouples from long-distance physics as `a → 0`, so improved actions are widely and successfully used. But at finite spacing they do not define a quantum Hamiltonian, and an effective mass computed from them can approach its plateau from the wrong side.

#### Exercises

**Exercise 2.28.** Show that site reflection positivity holds for the Ising antiferromagnet for every observable `F(s₁)`, not just `F = s₁`.

<details><summary>Answer</summary>

Any function of one spin is `F = α + γs₁`. Under site reflection, `⟨Θ(F)F⟩ = |α|² + (α*γ + γ*α)⟨s₁⟩ + |γ|²⟨s₋₁s₁⟩`. On the infinite chain `⟨s₁⟩ = 0` and `⟨s₋₁s₁⟩ = tanh²K ≥ 0`, so the result is `|α|² + |γ|² tanh²K ≥ 0`. More generally, site reflection gives `∫dφ₀|Ψ_F(φ₀)|²` for any real symmetric `T`, whatever the sign of its eigenvalues.

</details>

**Exercise 2.29.** For the improved action of Example 2.28, find the ghost's energy `E₂` in the limit `M → 0`. Does the ghost approach the physical state as the lattice becomes finer?

<details><summary>Answer</summary>

At `M = 0`, `c₂ = 4 + √9 = 7` and `E₂ = arccosh 7 = 2.6339` in lattice units, so the ghost sits at `2.63/a` in physical units. As `a → 0` at fixed physical mass, `M = ma → 0` and the ghost's energy grows like `1/a` while the physical `E₁/a → m`. The ghost runs away to the cutoff and its contribution to `G(n)` at fixed physical distance `x = na` falls like `e^{−2.63x/a}`.

</details>

**Exercise 2.30.** A Monte Carlo simulation samples `e^{−S_E}` and does not care whether the action is reflection positive. Why should a lattice practitioner care?

<details><summary>Answer</summary>

Sampling requires only a positive weight. But interpreting the results as particle masses and matrix elements requires a Hilbert space: the effective mass is meaningful because `G(n) = Σ w_k e^{−E_k n}` with `w_k ≥ 0`, so it decreases monotonically to the lowest energy. With negative weights the effective mass can rise towards its plateau, plateaus can be mimicked or hidden, and variational methods that diagonalize matrices of correlators, which rely on positive-definite Gram matrices, can fail. Reflection positivity is what makes Euclidean numbers into Minkowski physics.

</details>

## Further reading

- G. C. Wick, *Properties of Bethe–Salpeter wave functions*, Physical Review, 1954.
- K. Osterwalder and R. Schrader, *Axioms for Euclidean Green's functions*, Communications in Mathematical Physics, 1973.
- M. Kac, *On distributions of certain Wiener functionals*, Transactions of the American Mathematical Society, 1949.
- S. Coleman, *There are no Goldstone bosons in two dimensions*, Communications in Mathematical Physics, 1973.
- N. D. Mermin and H. Wagner, *Absence of ferromagnetism or antiferromagnetism in one- or two-dimensional isotropic Heisenberg models*, Physical Review Letters, 1966.
- L. Onsager, *Crystal statistics. I. A two-dimensional model with an order-disorder transition*, Physical Review, 1944.
- J. Glimm and A. Jaffe, *Quantum Physics: A Functional Integral Point of View*, 2nd ed., Springer, 1987.
- M. Creutz, *Quarks, Gluons and Lattices*, Cambridge University Press, 1983.
- I. Montvay and G. Münster, *Quantum Fields on a Lattice*, Cambridge University Press, 1994.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed., Oxford University Press, 2002.
