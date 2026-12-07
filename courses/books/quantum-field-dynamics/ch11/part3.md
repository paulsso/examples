
## 11.3 Instantons

Tunnelling is the textbook effect that perturbation theory cannot see, yet in the path integral it has a classical description, as motion in imaginary time. This sub chapter builds it for the double well `V = λ(x² − a²)²` (`ħ = m = 1`), computes the prefactor from a fluctuation determinant, and tests the result against exact diagonalization. The advanced quantum mechanics book treats the splitting with WKB (§7.4.3) and the imaginary-time path (§8.3.3); here the emphasis is on what carries over to field theory: the zero mode, the determinant and the dilute gas.

### 11.3.1 Tunnelling in Imaginary Time

#### The Inverted Potential

In Euclidean time `τ = it` ([§2.1.1](02-euclidean-lattice.md#211-rotating-the-time-contour)) a path is weighted by `e^{−S_E}` with `S_E = ∫(½ẋ² + V)dτ`. The potential enters with a plus sign, so the stationary paths obey `ẍ = +V′(x)`: Newton's law in the *inverted* potential `−V`. The two minima of `V` at `±a` become hilltops. A ball balanced on the hill at `−a` with exactly zero energy rolls off, crosses the valley and comes to rest on the hill at `+a`; leaving and arriving take forever, but the crossing takes a time of order `1/ω`. The zero-energy condition `½ẋ² = V` is a first integral, `ẋ = √(2λ)(a² − x²)`, and one quadrature gives the *instanton*

    x(τ) = a tanh(ωτ/2),     ω = √(V″(a)) = √(8λ) a.

It is an event localized at an "instant" `τ₀` (here 0; any shift is also a solution) lasting about `2/ω`. `double_well_parameters(S₀)` returns the `λ` and `ω` for a chosen action with `a = 1`, and `double_well_instanton(tau, lam)` evaluates the solution.

**Example 11.15** (The instanton solves the inverted-potential equation). For `S₀ = 4` the program checks the equation of motion by finite differences and the zero-energy condition with the exact derivative `ẋ = (ω/2)sech²(ωτ/2)`:

@@OUT 11.15@@

#### The Instanton's Action

On the instanton `½ẋ² = V`, so the two terms of the action are equal and

    S₀ = ∫ẋ² dτ = ∫_{−a}^{a} √(2V) dx = √(2λ) ∫_{−a}^{a}(a² − x²)dx = (4√2/3) √λ a³.

The middle form is the WKB barrier integral `∫|p|dx` at zero energy, so the exponent agrees with WKB. Eliminating `a` gives `S₀ = ω³/(12λ) = ωd²/6`, with `d = 2a`: at fixed well frequency a weak coupling means a large action, and `1/λ` plays the part of `1/ħ`. For `a = 1`, `ω = 3S₀/2`.

**Example 11.16** (The instanton's action three ways). The program integrates `ẋ²` over `τ` and `√(2V)` over `x`, and evaluates the closed forms and `double_well_instanton_action`:

@@OUT 11.16@@

The advanced quantum mechanics book's well `V = (x² − a²)²/(8a²)` is the member `λ = 1/(8a²)`, `ω = 1`, of this family, and `ωd²/6 = 2a²/3` is the action it quotes.

#### Fluctuations Around the Instanton

Expanding `S_E` to second order about `x_cl` gives the fluctuation operator `M = −∂²_τ + V″(x_cl(τ))`. For the double well `V″ = λ(12x² − 4a²)`, and on the instanton

    M = −∂²_τ + ω² [1 − (3/2) sech²(ωτ/2)].

With `s = ωτ/2` this is `(ω²/4)[−∂_s² + 4 − 6 sech² s]`, a Pöschl–Teller well `ℓ(ℓ + 1)sech² s` with `ℓ = 2`, whose bound states sit at `−4` and `−1`. So `M` has eigenvalues `0` and `3ω²/4`, then a continuum from `ω²`. The zero has a reason: differentiating `ẍ_cl = V′(x_cl)` with respect to `τ` gives `Mẋ_cl = 0`. Shifting the instanton in time costs no action; `ẋ_cl` is this *zero mode*, with norm `∫ẋ_cl² = S₀`. Every other direction raises the action, so the instanton is a minimum up to translations. (The "bounce" of a metastable state has one negative mode instead, which turns its contribution into a decay rate.)

**Example 11.17** (The fluctuation operator around the instanton). The program builds `M` with `fd_hamiltonian` and diagonalizes it with a tridiagonal solver:

@@OUT 11.17@@

The lowest eigenvector is `ẋ_cl` to eight digits; the eigenvalues just above `ω²` are the continuum, discretized by the box.

#### Exercises

**Exercise 11.15.** Repeat the action integral for general `a` and evaluate `S₀` for `λ = 2`, `a = 1.5`.

<details><summary>Answer</summary>

`√(2V) = √(2λ)(a² − x²)` between the minima, so `S₀ = √(2λ)(2a³ − 2a³/3) = (4√2/3)√λ a³`. For `λ = 2`, `a = 1.5`: `(4√2/3)·√2·3.375 = 9.000000`.

</details>

**Exercise 11.16.** Integrate `ẋ = √(2λ)(a² − x²)` to obtain `x(τ) = a tanh(ωτ/2)`, and confirm that the instanton is localized: how far is `x` from `a` at `τ = 5/ω`?

<details><summary>Answer</summary>

`∫dx/(a² − x²) = (1/a) artanh(x/a)`, so `artanh(x/a) = √(2λ)aτ = ωτ/2`. At `τ = 5/ω`, `1 − tanh(2.5) = 0.0134`: the approach to the minimum is exponential, `x → a(1 − 2e^{−ωτ})`, at the rate `ω` of small oscillations in the well.

</details>

### 11.3.2 The Dilute Instanton Gas

One instanton connects the wells. The splitting comes from summing all paths built from many of them.

#### Odd and Even Chains

Consider the Euclidean amplitude `⟨+a|e^{−βH}|−a⟩` for a long time `β`. Besides the single instanton, any alternating chain of `n` instantons and anti-instantons (the reverse kinks `+a → −a`), with `n` odd, also starts at `−a` and ends at `+a`. If the events are far apart compared with their width, they do not interact. Each contributes a factor `K e^{−S₀}dτ_i`, where `K` collects the fluctuations, and between events the particle sits in a well, contributing the harmonic factor `e^{−βω/2}`. Integrating over ordered positions gives `β^n/n!`, so

    ⟨±a|e^{−βH}|−a⟩ ∝ e^{−βω/2} Σ_{n odd/even} (βKe^{−S₀})^n/n! = e^{−βω/2} {sinh, cosh}(βKe^{−S₀}).

Comparing with the spectral sum `Σ e^{−βE_n}ψ_n(±a)ψ_n(−a)` reads off two levels `E_{0,1} = ω/2 ∓ Ke^{−S₀}`, split by

    E₁ − E₀ = 2Ke^{−S₀}.

It is a Poisson process in imaginary time: tunnelling events occur independently at a rate `Ke^{−S₀}`, like radioactive decays, and the parity of their number decides the final well. It is self-consistent if the mean spacing `2/(E₁ − E₀)` is much larger than the width `2/ω`.

**Example 11.18** (How dilute is the instanton gas?). The program measures the diluteness with the exact splitting:

@@OUT 11.18@@

Even at `S₀ = 4` the events are 14 widths apart, at `S₀ = 12` nearly 19,000.

#### The Determinant and the Zero Mode

The prefactor is a Gaussian integral over fluctuations, normalized by the same integral in one well:

    K = √(S₀/2π) · [det(−∂² + ω²) / det′(−∂² + V″(x_cl))]^{1/2}.

The prime means that the zero eigenvalue is left out. The zero mode is not Gaussian: it moves the instanton along `τ`, and its integral is the `∫dτ₀` already used in the chain sum. The Jacobian from the zero-mode coordinate `c₀` to the position, `dc₀ = |ẋ_cl| dτ₀ = √S₀ dτ₀`, together with the `1/√(2π)` normalization of each Gaussian mode, gives the factor `√(S₀/2π)`. This collective-coordinate method recurs wherever a solution breaks a symmetry: the BPST instanton of [§11.4.1](#1141-winding-numbers) has eight such modes (position, size, orientation).

The determinant ratio is computed by regulating the zero mode with a mass, `M → M + μ²`. For the reflectionless Pöschl–Teller operator the ratio on the infinite line is known in closed form,

    det(M + μ²) / det(M₀ + μ²) = (k − 1)(k − 2) / ((k + 1)(k + 2)),     k = 2√(1 + μ²/ω²),

with `M₀ = −∂² + ω²`. As `μ → 0`, `k − 2 ≈ μ²/ω²`, so the ratio tends to `μ²/(12ω²)`: one factor `μ²` from the zero mode, and `det′/det₀ = 1/(12ω²)`. Then `K = √(S₀/2π)·√12 ω = ω√(6S₀/π)` and

    E₁ − E₀ = 2ω √(6S₀/π) e^{−S₀},

the dilute-gas formula of `double_well_splitting_instanton` (Coleman 1985; Zinn-Justin 2002).

**Example 11.19** (The determinant ratio and the 12). The program evaluates the determinants of the tridiagonal lattice operators by their three-term recursion, a discrete form of the Gel'fand–Yaglom method:

@@OUT 11.19@@

The lattice agrees with the closed form at every `μ`, and `12ω² × ratio/μ²` tends to 1: the 12 in `√(6S₀/π) = √(S₀/2π)·√12` is a property of the instanton's shape.

#### Exact Against Semiclassical

`double_well_splitting_exact(lam)` diagonalizes the finite-difference Hamiltonian with `fd_hamiltonian` on `[−3, 3]` (1600 points) and makes one Richardson step from 800 points. The dilute-gas formula has corrections in powers of `1/S₀`, from the interactions between fluctuations (two-loop diagrams around the instanton); the first is the factor `1 − 71/(72S₀)` (Zinn-Justin 2002).

**Example 11.20** (Exact splitting against the dilute gas).

@@OUT 11.20@@

`(ratio − 1)S₀` approaches `−71/72 = −0.986` slowly. With the two-loop factor the error is below 1% from `S₀ = 10` on. The row `S₀ = 6` reproduces the advanced quantum mechanics book's Example 7.24 at `a = 3`, ratio 0.8072: with `ħ = m = 1`, `(E₁ − E₀)/ω` depends on `S₀` alone, and `0.1219138/9 = 0.0135460` is that book's splitting.

#### Exercises

**Exercise 11.17.** For what `S₀` is the dilute-gas splitting `10⁻⁶ ω`?

<details><summary>Answer</summary>

Solve `2√(6S₀/π)e^{−S₀} = 10⁻⁶`: `S₀ = 16.2255`. The prefactor `2√(6S₀/π) = 11.1` costs about 2.4 units of action relative to `e^{−S₀} = 10⁻⁶` alone.

</details>

**Exercise 11.18.** At `S₀ = 6`, how large is the two-loop factor, and what error remains? Compare with Example 11.20.

<details><summary>Answer</summary>

`1 − 71/432 = 0.835648`. The table gives exact/corrected `= 0.9659`: the corrected formula is 3.5% high, an error of order `1/S₀² ≈ 0.03`, the same as the advanced quantum mechanics book's Example 7.26.

</details>

**Exercise 11.19.** What does the Pöschl–Teller ratio tend to for `μ ≫ ω`, and why?

<details><summary>Answer</summary>

For large `k` the ratio `(k − 1)(k − 2)/((k + 1)(k + 2)) → 1 − 6/k`; at `μ = 100ω` it is 0.970. Large `μ²` swamps the localized potential `−(3/2)ω²sech²`, so the two operators become indistinguishable, and the ratio of their determinants tends to 1.

</details>

### 11.3.3 Beyond Every Order

#### A Function with a Vanishing Taylor Series

At a fixed well frequency `ω`, `e^{−S₀} = e^{−ω³/(12λ)}`. Every derivative of `e^{−c/λ}` with respect to `λ` is `e^{−c/λ}` times a polynomial in `1/λ`, and `e^{−c/λ}` beats any power as `λ → 0⁺`. The Taylor series of the splitting in `λ` is identically zero. Perturbation theory expands about one minimum and sees an anharmonic oscillator; about the other minimum it gives the same series. To every order the two lowest levels are degenerate.

**Example 11.21** (A function with a vanishing Taylor series). With `ω = 1`, the program tabulates `e^{−S₀}` divided by powers of `λ`:

@@OUT 11.21@@

Each column eventually falls to zero, even `e^{−S₀}/λ²⁰`, which first rises by a factor of 50. A perturbative coefficient of order `λ^k` would make the corresponding column tend to a constant. The two kinds of physics are related in a subtler way: the perturbation series for `E₀` diverges factorially (Bender and Wu 1969 found the same for the quartic oscillator), and the ambiguity in resumming it is of order `e^{−2S₀}`, the size of an instanton–anti-instanton pair. Perturbative and nonperturbative contributions are two halves of one function, as the zero-dimensional model of [§3.4.3](03-generating-functional.md#343-instantons-and-large-orders) showed exactly.

#### Trusting the Exact Number

Testing a 1% correction needs an "exact" splitting far better than 1%, although at `S₀ = 12` it is a difference of two levels near 9.

**Example 11.22** (Trusting the exact number).

@@OUT 11.22@@

The grid error is a relative `1.8 × 10⁻⁴`; one Richardson step removes it, and a larger grid in a wider box changes the result by less than `10⁻⁶`. A dense solver agrees with the tridiagonal one to eight digits.

#### Exercises

**Exercise 11.20.** Show that all derivatives of `f(λ) = e^{−1/λ}` vanish as `λ → 0⁺`.

<details><summary>Answer</summary>

By induction `f^{(n)}(λ) = P_n(1/λ)e^{−1/λ}` with a polynomial `P_n`, since differentiating gives `(−P_n′(1/λ)/λ² + P_n(1/λ)/λ²)e^{−1/λ}`. With `u = 1/λ → ∞`, `u^m e^{−u} → 0` for every `m`, so each derivative tends to 0.

</details>

**Exercise 11.21.** Why does `double_well_splitting_exact` add `(fine − coarse)/3`?

<details><summary>Answer</summary>

The finite-difference error is `c h² + O(h⁴)`. Halving `h` quarters it, so `fine − coarse = −(3/4)c h²_coarse = −3 c h²_fine`, and `fine + (fine − coarse)/3` removes the `h²` term. This is Richardson extrapolation, as in the computational-physics book, §1.3.2.

</details>
