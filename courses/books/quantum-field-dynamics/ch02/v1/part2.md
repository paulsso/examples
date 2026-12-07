## 2.2 Quantum Theory as Statistical Mechanics

The rotated path integral looks like a partition function. This sub chapter shows that it *is* one, term by term. The bridge is the trace `Tr e^{−βH}`, which is both the partition function of a quantum system at temperature `T = 1/β` and, as we now derive, a Euclidean path integral over fields periodic in imaginary time. Fermions add a sign that turns periodic into antiperiodic. The dictionary that results translates every quantity of one subject into a quantity of the other.

### 2.2.1 Partition Functions as Periodic Paths

#### Slicing the Trace

Chapter 1 derived the path integral by slicing the evolution operator `e^{−iHT}` into `N` factors and inserting complete sets of states between them. Run the same argument with `e^{−εH}` in place of `e^{−iεH}`. For one degree of freedom with `H = p²/2 + V(q)`, a single slice is, to first order in `ε`,

    ⟨q′|e^{−εH}|q⟩ ≈ ∫ dp/2π e^{ip(q′ − q)} e^{−ε[p²/2 + V(q)]} = (2πε)^{−1/2} exp(−ε[½((q′ − q)/ε)² + V(q)]).

The momentum integral is now a real Gaussian (the oscillating `e^{−iεp²/2}` of the Minkowski slice has become a damped `e^{−εp²/2}`), and it produces the Euclidean kinetic term with a plus sign. The partition function is a trace, so the last position must equal the first:

    Tr e^{−βH} = ∫ dq₀ ⟨q₀|e^{−εH}⋯e^{−εH}|q₀⟩ = lim_{N→∞} ∫ Π_{k=0}^{N−1} dq_k/√(2πε) e^{−S_E[q]},   Nε = β,

with `S_E = Σ_k ε[½((q_{k+1} − q_k)/ε)² + V(q_k)]` and `q_N = q₀`. For a field, `q_k` becomes `φ(𝐱, τ_k)`, and the result is

    Tr e^{−βH} = ∫_{φ(β) = φ(0)} Dφ e^{−S_E[φ]}.

The trace closes the imaginary-time direction into a circle of circumference `β`. Each configuration in the integral is a closed loop in field space; the advanced quantum mechanics book, §8.3.1, called the corresponding object for one particle a "ring polymer", a necklace of beads tied by springs.

**Example 2.6** (The oscillator's partition function from N time slices). The oscillator with `ω = 1` at `β = 2` has `Z = Σ_n e^{−β(n+½)} = 1/(2 sinh(β/2)) = 0.42545906`. Slice `β` into `N` steps of length `a = β/N`. The sliced path integral is a Gaussian integral of the periodic `N`-site lattice field with mass `m = ω`, which the next topics evaluate as `1/(2 sinh(Nm̂/2))` with `cosh m̂ = 1 + a²/2` (the derivation is in "Finite Temperature Is a Circle in Time" below, and [§2.4.2](#242-partition-functions-and-the-ising-chain) obtains it a third way). The module's `lattice_log_partition_1d` computes it as a determinant:

<<OUT 2.6>>

The determinant agrees with the lattice closed form to every digit at every `N`, and both approach the exact `Z` with an error that falls by a factor of 4 each time `a` is halved. The error is `O(a²)` and has a closed form. The lattice replaces `βω/2` by `Nm̂/2 = (β/2)(m̂/a)`, and §2.3.3 shows that `m̂/a = ω(1 − ω²a²/24 + …)`. Differentiating `Z(x) = 1/(2 sinh x)` gives `Z_N − Z = βa² cosh(β/2)/(96 sinh²(β/2))` at leading order, which is `2.2731 × 10⁻⁵` at `N = 64` against the measured `2.2730 × 10⁻⁵`. The slicing error is the error of approximating `e^{−a(T + V)}` by a product of simpler exponentials, the same `O(ε²)` error the advanced quantum mechanics book found for the oscillator in real time.

#### Bosons Periodic, Fermions Antiperiodic

The derivation used position eigenstates `|q⟩` to write the trace as `∫dq ⟨q|…|q⟩`. For fermions there are no position eigenstates; the analogue is the Grassmann coherent state `|θ⟩` with `c|θ⟩ = θ|θ⟩`, built from the Grassmann numbers of Chapter 1. The trace in this basis carries a sign:

    Tr O = ∫ dθ̄ dθ e^{−θ̄θ} ⟨−θ|O|θ⟩.

The minus sign comes from moving one Grassmann variable past another to close the trace, and it makes the last Grassmann field equal *minus* the first: fermions obey **antiperiodic** boundary conditions in imaginary time, `ψ(β) = −ψ(0)`.

A single fermionic mode shows the effect in a few lines. Take `H = ωc†c`, with states `|0⟩` and `|1⟩` and `Tr e^{−βH} = 1 + e^{−βω}`. Slicing with step `a = β/N` and the Euclidean action `Σ_k ψ̄_k[ψ_k − (1 − aω)ψ_{k−1}]` gives a Grassmann Gaussian `∫Πdψ̄dψ e^{−ψ̄ᵀMψ} = det M` (Chapter 1's Berezin result), where `M` has 1 on the diagonal and `−r = −(1 − aω)` just below it. The boundary condition decides the corner entry. Antiperiodic, `ψ_{−1} = −ψ_{N−1}`, puts `+r` in the top-right corner; periodic puts `−r`. Expanding the determinant of this cyclic matrix along its first row gives

    det M = 1 + r^N  (antiperiodic),     det M = 1 − r^N  (periodic),

and `r^N = (1 − βω/N)^N → e^{−βω}` as `N → ∞`.

**Example 2.7** (A fermionic mode needs antiperiodic time). The program first checks, with the module's explicit Grassmann algebra `grassmann_gaussian`, that the Berezin integral of the antiperiodic action equals `det M = 1 + r^N` for two and three time slices. It then follows both determinants as `N` grows, at `ω = 1`, `β = 2`:

<<OUT 2.7>>

The antiperiodic determinant converges to `1 + e^{−2} = 1.13533528`, the partition function of the two-state system. The periodic one converges to `1 − e^{−2}`, which is not a partition function at all but the *twisted* trace `Tr (−1)^F e^{−βH}`, in which the occupied state counts with a minus sign. The error falls like `1/N`, not `1/N²`, because this simple discretization of a first-order time derivative is only first-order accurate. Fermions also bring a lattice problem of their own, the doubling of species that Chapter 12 confronts; the one-sided difference used here avoids it in one dimension.

The twisted trace is not useless: in supersymmetric theories it is the Witten index, which counts ground states with signs. But a thermal partition function of fermions requires the antiperiodic boundary condition.

#### Finite Temperature Is a Circle in Time

Periodicity in imaginary time quantizes the frequencies. A boson periodic with period `β` has Fourier modes `e^{iω_nτ}` with the **Matsubara frequencies** `ω_n = 2πn/β`; an antiperiodic fermion has `ω_n = (2n + 1)π/β`. On the lattice of `N` sites the bosonic frequencies are `2πk/(Na)`, and the kernel of a free field is diagonal in them, with eigenvalues `M² + 4 sin²(πk/N)` in lattice units (`M = ma`). The Gaussian integral is then a product over Matsubara modes. With the measure `Π_n dφ_n/√(2π)` it is `det(−Δ + M²)^{−1/2}`, and the determinant has a closed form. Write `M² + 4 sin²(θ/2) = 2 cosh m̂ − 2 cos θ` with `cosh m̂ = 1 + M²/2`, and factor:

    2 cosh m̂ − 2 cos θ_k = e^{−m̂}(e^{m̂} − e^{iθ_k})(e^{m̂} − e^{−iθ_k}),   θ_k = 2πk/N.

The `N` numbers `e^{iθ_k}` are the `N`-th roots of unity, so `Π_k (x − e^{iθ_k}) = x^N − 1`. The product over `k` is therefore

    Π_k (M² + 4 sin²(πk/N)) = e^{−Nm̂}(e^{Nm̂} − 1)² = 4 sinh²(Nm̂/2) = 2 cosh(Nm̂) − 2,

and `Z = 1/(2 sinh(Nm̂/2))`. In the continuum the same product over `n ≠ 0` of `(1 + β²ω²/(2πn)²)` is Euler's product for `(sinh(βω/2)/(βω/2))²`.

**Example 2.8** (Matsubara modes and the determinant identity). For `N = 8` and `M = 0.5`, the program diagonalizes the kernel, compares its eigenvalues with the Matsubara formula, and checks the product identity. It then checks Euler's product in the continuum at `βω = 4` with the first `10⁶` factors:

<<OUT 2.8>>

The eigenvalues come in pairs, `k` and `N − k`, because a wave running forward and one running backward in imaginary time have the same frequency; `k = 0` (the constant mode) and `k = 4` (the alternating mode) are single. The product of all eight is `50.44825745 = 4 sinh²(4m̂)`. Euler's product with `10⁶` factors agrees with `sinh 2/2` to five decimals. A partition function at temperature `T` is literally a field theory on a circle of circumference `1/T`, and the temperature enters only through which frequencies fit around the circle.

#### Exercises

**Exercise 2.7.** Use the slicing formula to show that the measure factor `(2πε)^{−1/2}` per slice is what makes the free particle's partition function in a box of length `L` equal to `L/√(2πβ)` (with `m = ħ = 1`), the classical result.

<details><summary>Answer</summary>

For `V = 0` the sliced integral is a chain of Gaussians. Each normalized slice `(2πε)^{−1/2}e^{−(q′−q)²/2ε}` is a probability density in `q′`, and composing `N` of them gives the heat kernel `(2πβ)^{−1/2}e^{−(q_N − q₀)²/2β}`. Closing the trace sets `q_N = q₀`, which leaves `(2πβ)^{−1/2}`, and the final `∫dq₀` over the box gives `L/√(2πβ)`. This equals `∫dq dp/(2π) e^{−βp²/2}`, the classical phase-space integral. Without the normalization factor each slice would contribute an extra `√(2πε)`, and `Z` would vanish as `N → ∞`.

</details>

**Exercise 2.8.** Verify the two determinants `1 ± r^N` of the cyclic bidiagonal matrix by expanding along the first row, and check Example 2.7's `N = 3` value by hand.

<details><summary>Answer</summary>

Expanding `M` (diagonal 1, sub-diagonal `−r`, corner `c`) along its first row: the diagonal entry contributes the determinant of a lower bidiagonal matrix, which is 1; the corner entry `c` in position `(1, N)` contributes `(−1)^{1+N} c` times the determinant of an upper triangular matrix with `−r` on its diagonal, `(−r)^{N−1}`. Together `det M = 1 + (−1)^{N+1}(−1)^{N−1} c r^{N−1} = 1 + c r^{N−1}`, which is `1 + r^N` for `c = r` and `1 − r^N` for `c = −r`. At `N = 3`, `β = 2`: `r = 1/3`, so `1 + 1/27 = 1.03703704`, as printed.

</details>

**Exercise 2.9.** Show that for fermions the antiperiodic Matsubara frequencies `(2n + 1)π/β` never vanish, and explain in one sentence why this means that a fermion has no "classical" zero mode at high temperature.

<details><summary>Answer</summary>

`(2n + 1)π/β` is an odd multiple of `π/β`, so its smallest magnitude is `πT`. At high temperature every fermionic mode has a frequency of at least `πT`, which acts like a mass of order `T`, so fermions drop out of the long-distance physics, while the bosonic `n = 0` mode, which is static in imaginary time, survives as a classical field in one dimension fewer. This is dimensional reduction at high temperature.

</details>

### 2.2.2 Reading the Dictionary

#### Weights, Free Energies and Correlation Lengths

Put the results so far side by side. The Euclidean path integral of a field theory is a sum over configurations with a positive weight, normalized by a partition function. Statistical mechanics is a sum over configurations with the Boltzmann weight, normalized by a partition function. Every entry of one subject has a partner in the other:

| Euclidean field theory | Statistical mechanics |
|---|---|
| weight `e^{−S_E/ħ}` | Boltzmann weight `e^{−H/k_BT}` (`ħ ↔ k_BT`) |
| `Z[J]`, `W = ln Z` | partition function in a field, `−F/k_BT` |
| source `J(x)` | external (magnetic) field `h(x)` |
| `⟨φ(x)φ(0)⟩` | spin-spin correlation function |
| mass gap `m` | inverse correlation length `1/ξ` |
| extent of imaginary time | `1/T` |
| ground-state energy `E₀` | free energy density as `β → ∞` |

The row `ħ ↔ k_BT` deserves a moment. Planck's constant controls the size of quantum fluctuations in the path integral the way temperature controls thermal fluctuations in a Boltzmann sum. The classical limit `ħ → 0` of a field theory is the zero-temperature limit of the statistical system, where only the configuration of least action (least energy) survives. A *quantum* field theory in `d` dimensions is a *classical* statistical system in `d` dimensions; a *thermal* quantum field theory has, in addition, a finite circle.

The row "mass gap ↔ inverse correlation length" is the one Chapter 7 lives on. Near a continuous phase transition, the correlation length of a magnet grows without bound; in the dictionary, the mass of the corresponding field theory goes to zero. A critical point is a massless field theory, and the renormalization group of [Chapter 6](06-renormalization-group.md) is the tool for both.

**Example 2.9** (The dictionary in physical units). Restoring `ħ` and `c` turns these statements into lengths. A particle of mass `m` gives a correlation length `ξ = ħ/(mc)`, its reduced Compton wavelength, and a temperature `T` gives an imaginary-time circle of length `ħc/(k_BT)` (or `ħ/(k_BT)` as a time). The program evaluates both with CODATA constants from `scipy.constants`, through the module's `HBARC_MEV_FM`, `EV`, `K_B` and `HBAR`:

<<OUT 2.9>>

The pion, the lightest hadron, has a correlation length of `1.41 fm`, about the size of a proton: this is the range of the nuclear force, which is a Yukawa potential `e^{−r/ξ}/r` (the quantum field theory book, §6.4.1, derives it from the exchange of one particle). At `k_BT = 150 MeV`, a temperature of `1.74 × 10¹² K` near where hadronic matter turns into a quark–gluon plasma, the imaginary-time circle is `1.32 fm`, shorter than the pion's correlation length: the thermal circle is then too short for a pion to fit around it, which is one way of seeing why hadrons dissolve. At room temperature the circle is `25 fs` long in time, enormous compared with electronic time scales of order `ħ/(1 eV) ≈ 0.66 fs`, which is why an electron in a solid at room temperature is very nearly in its ground state.

#### Diffusion and the Markov Property

The free Euclidean slice `(2πε)^{−1/2}e^{−(q′−q)²/2ε}` is the transition density of a random walk with step variance `ε`. The free imaginary-time Schrödinger equation, `∂_τψ = ½∂²ψ`, is the diffusion equation. The python-fluids course makes this the slogan "diffusion is imaginary-time Schrödinger" and uses it in reverse to study timestep limits of diffusion solvers. Kac (1949) turned it into a theorem, the Feynman–Kac formula: the solution of the imaginary-time Schrödinger equation with a potential is an average over Brownian paths, each weighted by `e^{−∫V dτ}`. Wick rotation trades waves for diffusion: the wave equation's oscillations become the heat equation's spreading.

A mass term adds a restoring force. The 1D lattice field with mass `m` is then a random walk that is pulled back towards zero at each step. Because the action couples only neighbouring sites, the distribution of `φ_{n+1}` given all the earlier values depends only on `φ_n`: the field is a **Markov chain** in imaginary time. For a Gaussian field the chain is the simplest one there is, an autoregressive process,

    φ_{n+1} = ρ φ_n + η_n,     ρ = e^{−m̂},     η_n Gaussian with variance σ²(1 − ρ²),

whose covariance is `⟨φ_jφ_{j+n}⟩ = σ²ρ^{|n|}`. Matching to the lattice propagator of §2.3.1, `a e^{−m̂|n|}/(2 sinh m̂)`, fixes `σ² = a/(2 sinh m̂)`. In the continuum limit this is the Ornstein–Uhlenbeck process, the velocity of a Brownian particle in a viscous fluid, whose correlations decay as `e^{−m|τ|}`. The Euclidean free field in one dimension and the velocity of a pollen grain obey the same statistics.

**Example 2.10** (Sampling the lattice field as a Markov chain). The program generates 100 independent chains of 20 000 steps from a seeded random number generator, with `m = 1`, `a = 0.5`, starts each from the stationary distribution, and averages `φ_jφ_{j+n}` over position within each chain. The error bar is the spread of the 100 chain averages divided by `√100`:

<<OUT 2.10>>

Every sampled correlator agrees with the closed form within its error bar of about `0.0006`. A Euclidean field theory is a probability distribution over functions, and one can draw samples from it. Here the Markov property lets us draw exact samples one site at a time. In more than one dimension, or with interactions, no such shortcut exists, and Chapter 12 instead builds a Markov chain in *computer* time whose stationary distribution is `e^{−S_E}`: the Monte Carlo method of the computational-physics book, §10.2.1, applied to fields.

#### Exercises

**Exercise 2.10.** Show that the autoregressive process with `ρ = e^{−m̂}` and stationary variance `σ²` has `⟨φ_0φ_n⟩ = σ²ρ^n`, and that the innovation variance must be `σ²(1 − ρ²)` for the variance to stay constant.

<details><summary>Answer</summary>

`⟨φ_{n+1}²⟩ = ρ²⟨φ_n²⟩ + ⟨η_n²⟩` because `η_n` is independent of `φ_n`. Stationarity `⟨φ_{n+1}²⟩ = ⟨φ_n²⟩ = σ²` requires `⟨η²⟩ = σ²(1 − ρ²)`. Multiplying `φ_{n+1} = ρφ_n + η_n` by `φ_0` and averaging gives `⟨φ_0φ_{n+1}⟩ = ρ⟨φ_0φ_n⟩`, so `⟨φ_0φ_n⟩ = σ²ρ^n`.

</details>

**Exercise 2.11.** The QCD crossover is often quoted near `k_BT ≈ 155 MeV`. Using Example 2.9, estimate the length of the imaginary-time circle and compare it with the pion's correlation length.

<details><summary>Answer</summary>

`ħc/(k_BT) = 197.327/155 = 1.273 fm`, against `ξ_π = 1.414 fm`. The circle is about 10% shorter than the pion's correlation length. The statement is qualitative: the crossover is not sharp, and its location comes from lattice simulations of the kind Chapter 12 introduces.

</details>

**Exercise 2.12.** In Example 2.10 the error bar is the same, about `0.0006`, for `n = 0` and `n = 8`, although the correlator itself falls by a factor of 50. Explain why, and what this means for measuring masses from long-distance correlators.

<details><summary>Answer</summary>

The fluctuation of a product `φ_jφ_{j+n}` is dominated by `⟨φ²⟩² ≈ G(0)²` once `G(n) ≪ G(0)`, which is independent of `n`. The *absolute* error stays fixed while the signal decays like `e^{−m̂n}`, so the *relative* error grows exponentially with distance. This signal-to-noise problem is why lattice practitioners read masses from the effective mass at moderate distances, where the excited states have died but the noise has not yet won (§2.3.2).

</details>

