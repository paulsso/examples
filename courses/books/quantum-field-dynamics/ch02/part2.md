## 2.2 Quantum Theory as Statistical Mechanics

The rotated path integral looks like a partition function, and this sub chapter shows that it *is* one. The bridge is the trace `Tr e^{−βH}`: the partition function of a quantum system at temperature `T = 1/β`, and a Euclidean path integral over fields periodic in imaginary time.

### 2.2.1 Partition Functions as Periodic Paths

#### Slicing the Trace

[§1.1.1](01-path-integrals.md#111-the-sum-over-histories-revisited) derived the path integral by slicing the evolution operator `e^{−iHT}` into `N` factors and inserting complete sets of states between them. Run the same argument with `e^{−εH}` in place of `e^{−iεH}`. For one degree of freedom with `H = p²/2 + V(q)`, a single slice is, to first order in `ε`,

    ⟨q′|e^{−εH}|q⟩ ≈ ∫ dp/2π e^{ip(q′ − q)} e^{−ε[p²/2 + V(q)]} = (2πε)^{−1/2} exp(−ε[½((q′ − q)/ε)² + V(q)]).

The momentum integral is now a real Gaussian and produces the Euclidean kinetic term with a plus sign. The trace sets the last position equal to the first:

    Tr e^{−βH} = ∫ dq₀ ⟨q₀|e^{−εH}⋯e^{−εH}|q₀⟩ = lim_{N→∞} ∫ Π_{k=0}^{N−1} dq_k/√(2πε) e^{−S_E[q]},   Nε = β,

with `S_E = Σ_k ε[½((q_{k+1} − q_k)/ε)² + V(q_k)]` and `q_N = q₀`. For a field, `q_k` becomes `φ(𝐱, τ_k)`, and the result is

    Tr e^{−βH} = ∫_{φ(β) = φ(0)} Dφ e^{−S_E[φ]}.

The trace closes imaginary time into a circle of circumference `β`; for one particle, the advanced quantum mechanics book, §8.3.1, called the closed path a "ring polymer", beads tied by springs.

**Example 2.5** (The oscillator's partition function from N time slices). The oscillator with `ω = 1` at `β = 2` has `Z = Σ_n e^{−β(n+½)} = 1/(2 sinh(β/2)) = 0.42545906`. Slice `β` into `N` steps of length `a = β/N`. The sliced path integral is a Gaussian integral of the periodic `N`-site lattice field with mass `m = ω`, equal to `1/(2 sinh(Nm̂/2))` with `cosh m̂ = 1 + a²/2` (derived below and again in [§2.4.2](#242-partition-functions-and-the-ising-chain)). The module's `lattice_log_partition_1d` computes it as a determinant:

<<OUT 2.5>>

The determinant matches the lattice closed form, and both approach `Z` with an error that falls by 4 per halving of `a`. The lattice replaces `βω/2` by `Nm̂/2 = (β/2)(m̂/a)`, and §2.3.3 shows that `m̂/a = ω(1 − ω²a²/24 + …)`. Differentiating `Z(x) = 1/(2 sinh x)` gives `Z_N − Z = βa² cosh(β/2)/(96 sinh²(β/2))` at leading order, which is `2.2731 × 10⁻⁵` at `N = 64` against the measured `2.2730 × 10⁻⁵`.

#### Bosons Periodic, Fermions Antiperiodic

For fermions the analogue of `|q⟩` is the Grassmann coherent state `|θ⟩`, `c|θ⟩ = θ|θ⟩`, and the trace in this basis carries a sign:

    Tr O = ∫ dθ̄ dθ e^{−θ̄θ} ⟨−θ|O|θ⟩.

The minus sign comes from moving one Grassmann variable past another to close the trace, and it makes the last Grassmann field equal *minus* the first: fermions obey **antiperiodic** boundary conditions in imaginary time, `ψ(β) = −ψ(0)`.

Take `H = ωc†c`, with states `|0⟩` and `|1⟩` and `Tr e^{−βH} = 1 + e^{−βω}`. Slicing with step `a = β/N` and the Euclidean action `Σ_k ψ̄_k[ψ_k − (1 − aω)ψ_{k−1}]` gives a Grassmann Gaussian `∫Πdψ̄dψ e^{−ψ̄ᵀMψ} = det M` ([§1.4.2](01-path-integrals.md#142-determinants-propagators-and-pfaffians)), where `M` has 1 on the diagonal and `−r = −(1 − aω)` just below it. The boundary condition decides the corner entry. Antiperiodic, `ψ_{−1} = −ψ_{N−1}`, puts `+r` in the top-right corner; periodic puts `−r`. Expanding the determinant of this cyclic matrix along its first row gives

    det M = 1 + r^N  (antiperiodic),     det M = 1 − r^N  (periodic),

and `r^N = (1 − βω/N)^N → e^{−βω}` as `N → ∞`.

**Example 2.6** (A fermionic mode needs antiperiodic time). The program first checks, with the module's explicit Grassmann algebra `grassmann_gaussian`, that the Berezin integral of the antiperiodic action equals `det M = 1 + r^N` for two and three time slices. It then follows both determinants as `N` grows, at `ω = 1`, `β = 2`:

<<OUT 2.6>>

The antiperiodic determinant converges to `1 + e^{−2} = 1.13533528`, the partition function of the two-state system. The periodic one converges to `1 − e^{−2}`, which is not a partition function at all but the *twisted* trace `Tr (−1)^F e^{−βH}`, in which the occupied state counts with a minus sign. The error falls like `1/N`, not `1/N²`, because this simple discretization of a first-order time derivative is only first-order accurate. (Fermions on a lattice also bring the doubling of species that [§12.4.2](12-lattice-field-theory.md#1242-fermions-and-the-doubling-problem) confronts.)

#### Finite Temperature Is a Circle in Time

Periodicity in imaginary time quantizes the frequencies. A boson periodic with period `β` has Fourier modes `e^{iω_nτ}` with the **Matsubara frequencies** `ω_n = 2πn/β`; an antiperiodic fermion has `ω_n = (2n + 1)π/β`. On the lattice of `N` sites the bosonic frequencies are `2πk/(Na)`, and the kernel of a free field is diagonal in them, with eigenvalues `M² + 4 sin²(πk/N)` in lattice units (`M = ma`). With the measure `Π_n dφ_n/√(2π)` it is `det(−Δ + M²)^{−1/2}`, and the determinant has a closed form. Write `M² + 4 sin²(θ/2) = 2 cosh m̂ − 2 cos θ` with `cosh m̂ = 1 + M²/2`, and factor:

    2 cosh m̂ − 2 cos θ_k = e^{−m̂}(e^{m̂} − e^{iθ_k})(e^{m̂} − e^{−iθ_k}),   θ_k = 2πk/N.

The `N` numbers `e^{iθ_k}` are the `N`-th roots of unity, so `Π_k (x − e^{iθ_k}) = x^N − 1`. The product over `k` is therefore

    Π_k (M² + 4 sin²(πk/N)) = e^{−Nm̂}(e^{Nm̂} − 1)² = 4 sinh²(Nm̂/2) = 2 cosh(Nm̂) − 2,

and `Z = 1/(2 sinh(Nm̂/2))`. In the continuum the same product over `n ≠ 0` of `(1 + β²ω²/(2πn)²)` is Euler's product for `(sinh(βω/2)/(βω/2))²`.

**Example 2.7** (Matsubara modes and the determinant identity). For `N = 8` and `M = 0.5`, the program diagonalizes the kernel, compares its eigenvalues with the Matsubara formula, and checks the product identity. It then checks Euler's product in the continuum at `βω = 4` with the first `10⁶` factors:

<<OUT 2.7>>

The eigenvalues come in pairs, `±k`, except the constant and alternating modes; their product is `4 sinh²(4m̂)`. A partition function at temperature `T` is a field theory on a circle of circumference `1/T`, and the temperature enters only through which frequencies fit around it.

#### Exercises

**Exercise 2.6.** Use the slicing formula to show that the measure factor `(2πε)^{−1/2}` per slice is what makes the free particle's partition function in a box of length `L` equal to `L/√(2πβ)` (with `m = ħ = 1`), the classical result.

<details><summary>Answer</summary>

For `V = 0` the sliced integral is a chain of Gaussians. Each normalized slice `(2πε)^{−1/2}e^{−(q′−q)²/2ε}` is a probability density in `q′`, and composing `N` of them gives the heat kernel `(2πβ)^{−1/2}e^{−(q_N − q₀)²/2β}`. Closing the trace sets `q_N = q₀`, which leaves `(2πβ)^{−1/2}`, and the final `∫dq₀` over the box gives `L/√(2πβ)`. This equals `∫dq dp/(2π) e^{−βp²/2}`, the classical phase-space integral.

</details>

**Exercise 2.7.** Verify the two determinants `1 ± r^N` of the cyclic bidiagonal matrix by expanding along the first row, and check Example 2.6's `N = 3` value by hand.

<details><summary>Answer</summary>

Along the first row of `M` (corner entry `c`), the diagonal entry contributes the determinant of a unit lower bidiagonal matrix, 1; the corner entry `c` in position `(1, N)` contributes `(−1)^{1+N} c` times the determinant of an upper triangular matrix with `−r` on its diagonal, `(−r)^{N−1}`. Together `det M = 1 + (−1)^{N+1}(−1)^{N−1} c r^{N−1} = 1 + c r^{N−1}`, which is `1 + r^N` for `c = r` and `1 − r^N` for `c = −r`. At `N = 3`, `β = 2`: `r = 1/3`, so `1 + 1/27 = 1.03703704`, as printed.

</details>

### 2.2.2 Reading the Dictionary

#### Weights, Free Energies and Correlation Lengths

Both subjects sum over configurations with a positive weight, normalized by a partition function, and every entry of one has a partner in the other:

| Euclidean field theory | Statistical mechanics |
|---|---|
| weight `e^{−S_E/ħ}` | Boltzmann weight `e^{−H/k_BT}` (`ħ ↔ k_BT`) |
| `Z[J]`, `W = ln Z` | partition function in a field, `−F/k_BT` |
| source `J(x)` | external (magnetic) field `h(x)` |
| `⟨φ(x)φ(0)⟩` | spin-spin correlation function |
| mass gap `m` | inverse correlation length `1/ξ` |
| extent of imaginary time | `1/T` |
| ground-state energy `E₀` | free energy density as `β → ∞` |

Planck's constant sets the size of quantum fluctuations as temperature sets thermal ones, so the classical limit `ħ → 0` is the zero-temperature limit, where only the configuration of least action survives.

[Chapter 7](07-critical-phenomena.md) lives on the row "mass gap ↔ inverse correlation length": near a continuous transition the correlation length diverges, so a critical point is a massless field theory, and the renormalization group of [Chapter 6](06-renormalization-group.md) serves both.

**Example 2.8** (The dictionary in physical units). Restoring `ħ` and `c` turns these statements into lengths. A particle of mass `m` gives a correlation length `ξ = ħ/(mc)`, its reduced Compton wavelength, and a temperature `T` gives an imaginary-time circle of length `ħc/(k_BT)` (or `ħ/(k_BT)` as a time). The program uses the module's CODATA constants `HBARC_MEV_FM`, `EV`, `K_B` and `HBAR`:

<<OUT 2.8>>

The pion's correlation length, `1.41 fm`, is the range of the nuclear force, a Yukawa potential `e^{−r/ξ}/r` (the quantum field theory book, §6.4.1, derives it from one-particle exchange). At `k_BT = 150 MeV`, `1.74 × 10¹² K`, the imaginary-time circle is `1.32 fm`, shorter than that range. At room temperature the circle is `25 fs` long, enormous compared with electronic times of order `ħ/(1 eV) ≈ 0.66 fs`: electrons in a solid at room temperature are very nearly in their ground state.

#### Diffusion and the Markov Property

The free Euclidean slice `(2πε)^{−1/2}e^{−(q′−q)²/2ε}` is the transition density of a random walk with step variance `ε`. The free imaginary-time Schrödinger equation, `∂_τψ = ½∂²ψ`, is the diffusion equation. The python-fluids course states it as "diffusion is imaginary-time Schrödinger", and Kac (1949) made it a theorem: with a potential, the solution is an average over Brownian paths weighted by `e^{−∫V dτ}`. Wick rotation trades waves for diffusion.

A mass term pulls the walk back towards zero. Because the action couples only neighbouring sites, the distribution of `φ_{n+1}` given all the earlier values depends only on `φ_n`: the field is a **Markov chain** in imaginary time. For a Gaussian field the chain is the simplest one there is, an autoregressive process,

    φ_{n+1} = ρ φ_n + η_n,     ρ = e^{−m̂},     η_n Gaussian with variance σ²(1 − ρ²),

whose covariance is `⟨φ_jφ_{j+n}⟩ = σ²ρ^{|n|}`. Matching to the lattice propagator of §2.3.1, `a e^{−m̂|n|}/(2 sinh m̂)`, fixes `σ² = a/(2 sinh m̂)`. In the continuum limit this is the Ornstein–Uhlenbeck process: the Euclidean free field in one dimension has the statistics of the velocity of a pollen grain in water.

**Example 2.9** (Sampling the lattice field as a Markov chain). The program generates 100 seeded chains of 20 000 steps (`m = 1`, `a = 0.5`), each started from the stationary distribution, and averages `φ_jφ_{j+n}` along each chain; the error bar is the spread of the chain averages over `√100`:

<<OUT 2.9>>

Every sampled correlator agrees with the closed form within its error bar. A Euclidean field theory is a probability distribution over functions, and here the Markov property gives exact samples site by site. In more dimensions, or with interactions, [§12.3.1](12-lattice-field-theory.md#1231-metropolis-for-link-variables) instead builds a Markov chain in *computer* time whose stationary distribution is `e^{−S_E}`: the Monte Carlo method of the computational-physics book, §10.2.1, applied to fields.

#### Exercises

**Exercise 2.8.** Show that the autoregressive process with `ρ = e^{−m̂}` and stationary variance `σ²` has `⟨φ_0φ_n⟩ = σ²ρ^n`, and that the innovation variance must be `σ²(1 − ρ²)` for the variance to stay constant.

<details><summary>Answer</summary>

`⟨φ_{n+1}²⟩ = ρ²⟨φ_n²⟩ + ⟨η_n²⟩` because `η_n` is independent of `φ_n`. Stationarity `⟨φ_{n+1}²⟩ = ⟨φ_n²⟩ = σ²` requires `⟨η²⟩ = σ²(1 − ρ²)`. Multiplying `φ_{n+1} = ρφ_n + η_n` by `φ_0` and averaging gives `⟨φ_0φ_{n+1}⟩ = ρ⟨φ_0φ_n⟩`, so `⟨φ_0φ_n⟩ = σ²ρ^n`.

</details>

**Exercise 2.9.** The QCD crossover is often quoted near `k_BT ≈ 155 MeV`. Using Example 2.8, estimate the length of the imaginary-time circle and compare it with the pion's correlation length.

<details><summary>Answer</summary>

`ħc/(k_BT) = 197.327/155 = 1.273 fm`, against `ξ_π = 1.414 fm`. The circle is about 10% shorter than the pion's correlation length.

</details>

**Exercise 2.10.** In Example 2.9 the error bar is the same, about `0.0006`, for `n = 0` and `n = 8`, although the correlator itself falls by a factor of 50. Explain why, and what this means for measuring masses from long-distance correlators.

<details><summary>Answer</summary>

Once `G(n) ≪ G(0)`, the fluctuation of `φ_jφ_{j+n}` is about `G(0)`, independent of `n`. The *absolute* error stays fixed while the signal decays like `e^{−m̂n}`, so the *relative* error grows exponentially with distance. Masses must therefore be read at moderate distances, where excited states have died but noise has not yet won.

</details>

