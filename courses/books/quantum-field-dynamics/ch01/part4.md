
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

Each inversion is one swap of neighbouring generators, and each swap costs a sign. The bookkeeping of signs, which by hand is the main source of error with fermions, is reduced to counting.

**Example 1.21** (Anticommuting numbers in code). The program multiplies generators and evaluates an exponential:

```text
--- Example 1.21: Anticommuting numbers in code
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

    ∫dθ f(θ) = ∫dθ (a + bcθ′) → bc,  so  dθ = (1/c) dθ′,

the measure transforms with the *inverse* of the Jacobian, the opposite of an ordinary integral, where `dx = c dx′`. That inversion is why a Grassmann Gaussian will produce `det A` instead of `1/det A`.

**Example 1.22** (Berezin's integral). The module's `integrate(i)` implements `∫dθ_i`. The program checks the basic rule, translation invariance, rescaling, and the one-pair Gaussian `∫dθ̄dθ exp(−θ̄aθ)`:

```text
--- Example 1.22: Berezin's integral
  int dtheta (a + b theta) with a = 0.7, b = 2.3: 2.300000
  shifted, int dtheta_0 f(theta_0 + theta_1) -> {(): 2.3}
  scaled, int dtheta f(c theta) with c = 3.0: 6.900000 = c b
  one pair, a = 1.7: int dtheta-bar dtheta exp(-theta-bar a theta) = 1.700000 (by hand 1.700000)
```

The shift by `θ₁` drops out completely. Rescaling the argument by `c = 3` multiplies the integral by `c`, not `1/c`. And the pair integral gives `a`, by hand in two lines: `exp(−aθ̄θ) = 1 − aθ̄θ`, and `∫dθ̄ dθ (−aθ̄θ) = ∫dθ̄ (aθ̄) = a`, since moving `θ` to the front of `θ̄θ` costs a sign. The bosonic analogue, a complex `z` with `∫d²z/π e^{−a z̄z}`, gives `1/a`.

#### Exercises

**Exercise 1.24.** Show by hand that `(θ̄θ)² = 0` and that `θ̄θ` commutes with every generator. Why does this make `exp(−θ̄aθ)` well defined?

<details><summary>Answer</summary>

`(θ̄θ)(θ̄θ)` contains `θ̄` twice, so it vanishes. Moving any `θ_k` past `θ̄θ` costs two signs, so even elements commute with everything. So the series `Σ Xⁿ/n!` for an even, nilpotent `X` stops after finitely many terms, and the order of the factors in each term does not matter.

</details>

**Exercise 1.25.** Use the rule `∫dθ θ = 1` to show that a Grassmann delta function is `δ(θ − η) = θ − η`. Compare with the bosonic delta function.

<details><summary>Answer</summary>

Expand, using `θ² = 0`: `(θ − η)(a + bθ) = aθ − aη − bηθ = aθ − aη + bθη`. The integral `∫dθ` keeps the terms with `θ` in front: `a + bη`, which is `f(η)`. So `θ − η` acts as `δ(θ − η)`. A bosonic delta function is a distribution of infinite height; the Grassmann one is a polynomial of degree one.

</details>

**Exercise 1.26.** With `n` generators, how many basis monomials does the algebra have? How does this limit the module's explicit approach?

<details><summary>Answer</summary>

`2ⁿ`, one per subset. A Gaussian over `N` complex pairs has `2N` generators, and the exponential has `N!`-many nonzero terms in its top component, the terms of the Leibniz expansion of `det A`. The explicit algebra is limited to a handful of pairs (the examples use at most 6 generators); real fermion calculations use the result `det A` directly.

</details>

### 1.4.2 Determinants, Propagators and Pfaffians

With the algebra in hand, the fermionic Gaussian integral is a short calculation, and it differs from the bosonic one in exactly the two ways that matter for physics.

#### The Fermionic Gaussian Is det A

Take `N` pairs of independent generators `θ_i` and `θ̄_i`, and an `N × N` matrix `A`, not necessarily symmetric. Then

    ∫ Π_i dθ̄_i dθ_i exp(−θ̄ᵀAθ) = det A.

The proof is the observation that the exponential series stops at order `N`. The integral picks out the top monomial, in which every `θ_i` and every `θ̄_i` appears exactly once. That term comes from `(−θ̄ᵀAθ)^N/N!`, and it is a sum over the ways of assigning to each `θ̄_i` one partner `θ_{σ(i)}`, with coefficient `Π_i a_{iσ(i)}`. Bringing each `θ_{σ(i)}` next to its `θ̄_i` in the order of the measure is a permutation, and it costs the sign of `σ`. The result is `Σ_σ sgn(σ) Π_i a_{iσ(i)}`, the Leibniz formula for the determinant. The `N!` orderings of the `N` even factors give equal terms and cancel the `1/N!`, and with the measure ordered as `Π_i dθ̄_i dθ_i` the remaining signs combine to `+1`, as the one-pair case `∫dθ̄dθ(−aθ̄θ) = a` shows.

Compare with bosons. The fermionic Gaussian gives `det A`, the first power; a complex bosonic Gaussian gives `1/det A`, and a real one `(det A)^{−1/2}`. And the fermionic integral sees *all* of `A`, because `θ̄_iθ_j` and `θ̄_jθ_i` are independent monomials; there is no antisymmetric part that drops out, unlike Example 1.8.

**Example 1.23** (The fermionic Gaussian is det A). The module's `grassmann_gaussian(A)` builds `exp(−θ̄ᵀAθ)` with the `Grassmann` class and integrates it. The program evaluates it for a `2×2` and a `3×3` non-symmetric matrix and compares with the determinants by cofactors:

```text
--- Example 1.23: The fermionic Gaussian is det A
  two pairs, A = [[2, 1], [0.5, 3]]: 5.500000   det A = 5.500000
  three pairs, A = [[3, 1, 0.5], [0.2, 2, 1], [0.3, -0.4, 1.5]]: 9.860000   det A = 9.860000
  det of the symmetric part of the 2x2 A = 5.437500 (what a bosonic integral would see)
```

The `2×2` integral is `2·3 − 1·0.5 = 5.5`, the full determinant. A bosonic integral with the same matrix would see only the symmetric part `[[2, 0.75], [0.75, 3]]` and its determinant `5.4375`. For the Dirac operator, which is far from symmetric, this difference is essential: the fermion path integral gives `det(i∂̸ − m)`, the determinant of the whole operator.

#### The Propagator and the Sign of a Fermion Loop

Inserting a pair into the integral gives the fermion propagator,

    ⟨θ_i θ̄_j⟩ = (1/det A) ∫ Π dθ̄ dθ θ_i θ̄_j exp(−θ̄ᵀAθ) = (A⁻¹)_ij.

The derivation by sources mirrors the bosonic one: add `η̄ᵀθ + θ̄ᵀη` with Grassmann sources, complete the square by the shift `θ → θ + A⁻¹η` (allowed by translation invariance), and differentiate. The propagator is again the inverse of the kinetic operator. Only the determinant changes its power.

That change of power is the origin of the famous minus sign. Write the determinants as exponentials, `det A = exp(Tr ln A)`. A complex boson contributes `−Tr ln A` to `ln Z`, a real boson `−½Tr ln A`, and a complex fermion `+Tr ln A`. Expanding `Tr ln A` in powers of the interaction produces closed loops of propagators, so every closed fermion loop carries a factor `−1` relative to the same loop of bosons. This is the rule `(−1)` per fermion loop of the quantum field theory book's QED Feynman rules, derived rather than imposed.

**Example 1.24** (The fermion propagator and the sign of a loop). The program evaluates `grassmann_gaussian(A, insert=(i, j))`, which inserts `θ_iθ̄_j`, divides by `det A`, and compares with the entries of `A⁻¹`. It then integrates one complex boson and one complex fermion with the same symmetric matrix `S`:

```text
--- Example 1.24: The fermion propagator and the sign of a loop
  <theta_1 theta-bar_2> = -0.18181818   (A^-1)_12 = -a12/det A = -0.18181818
  <theta_2 theta-bar_1> = -0.09090909   (A^-1)_21 = -a21/det A = -0.09090909
  S = [[2, 0.5], [0.5, 1.5]]: complex boson Z_B = 0.36363636 = 1/det S = 0.36363636
  complex fermion Z_F = 2.75000000 = det S;  ln Z_B = -1.01160091, ln Z_F = 1.01160091
  Z_B Z_F = 1.000000000000
```

The propagator is not symmetric, `⟨θ₁θ̄₂⟩ ≠ ⟨θ₂θ̄₁⟩`, because `A` is not. The logarithms of the bosonic and fermionic integrals are equal and opposite, and their product is exactly 1. A theory with as many bosonic as fermionic degrees of freedom, with the same kinetic operator, has its vacuum loops cancel. This is the simplest of the cancellations of supersymmetry. It reappears in Chapter 9, where Faddeev–Popov ghosts are Grassmann fields whose loops cancel the unphysical polarizations of the gauge field.

#### Real Generators and the Pfaffian

A real fermion, such as a Majorana field, has no separate `θ̄`. With `N` real generators and an antisymmetric matrix `A`, the Gaussian integral is

    ∫dθ_N … dθ₁ exp(½θᵀAθ) = Pf A,

the *Pfaffian* of `A`. For `N = 2`, `½θᵀAθ = a₁₂θ₁θ₂` and `Pf A = a₁₂`. For `N = 4`,

    Pf A = a₁₂a₃₄ − a₁₃a₂₄ + a₁₄a₂₃,

a sum over the pairings of four indices with the sign of each pairing as a permutation; it is Wick's theorem for anticommuting numbers. The Pfaffian is a square root of the determinant, `(Pf A)² = det A`, which is the fermionic analogue of a real boson giving `(det A)^{−1/2}` where a complex one gives `(det A)^{−1}`: half the degrees of freedom, a square root of the determinant.

**Example 1.25** (Real generators: the Pfaffian). The module's `grassmann_pfaffian` evaluates the integral explicitly. The program checks a `2×2` case and the `4×4` matrix with entries `1, …, 6` above the diagonal:

```text
--- Example 1.25: Real generators: the Pfaffian
  2x2, a12 = 2.5: Pf = 2.500000
  four real generators: 8.000000   Pf = a12 a34 - a13 a24 + a14 a23 = 8.000000
  Pf^2 = 64.000000   det A = 64.000000
```

The Pfaffian is `1·6 − 2·5 + 3·4 = 8`, and its square is `det A = 64`. The Pfaffian carries a sign that the determinant loses. Witten's global SU(2) anomaly, which Chapter 11 meets as the requirement that the number of fermion doublets be even, is an ambiguity in exactly such a sign.

#### Exercises

**Exercise 1.27.** Show that one complex boson, `∫d²z/π e^{−a z̄z}`, and one complex fermion pair with the same `a` together give `Z = 1`, for any `a > 0`. Evaluate each factor for `a = 1.7`.

<details><summary>Answer</summary>

With `z = x + iy`, `z̄z = x² + y²` and `∫dx dy e^{−a(x² + y²)}/π = (π/a)/π = 1/a`, which is `0.588235` for `a = 1.7`. The fermion pair gives `a = 1.7`. The product is 1: the bosonic and fermionic loops cancel exactly.

</details>

**Exercise 1.28.** Evaluate `∫dθ̄₁dθ₁dθ̄₂dθ₂ exp(−θ̄ᵀAθ)` for a `2×2` matrix by hand, keeping track of every sign, and confirm that the result is `a₁₁a₂₂ − a₁₂a₂₁`.

<details><summary>Answer</summary>

Only the second-order term `½(θ̄ᵀAθ)²` contains all four generators. Its top monomial collects `a₁₁a₂₂θ̄₁θ₁θ̄₂θ₂` twice (from the two orders of the even factors, which commute) and `a₁₂a₂₁θ̄₁θ₂θ̄₂θ₁` twice. Reordering `θ̄₁θ₂θ̄₂θ₁` into `θ̄₁θ₁θ̄₂θ₂` takes three swaps of neighbours (move `θ₁` left past `θ̄₂` and `θ₂`, then exchange `θ₂` and `θ̄₂`), an odd number, so it costs `−1`. The `½` cancels against the two orders, and the top coefficient is `a₁₁a₂₂ − a₁₂a₂₁`. Integrating `θ̄₁θ₁θ̄₂θ₂` with the rightmost differential first gives `+1`. For `A = [[2, 1], [0.5, 3]]` the result is `5.5`, as in Example 1.23.

</details>

**Exercise 1.29.** Show that `(Pf A)² = det A` for a general `4×4` antisymmetric matrix by comparing the integral over 4 real generators squared with the integral over 4 complex pairs. Check it numerically for a random `6×6` antisymmetric matrix.

<details><summary>Answer</summary>

Take two independent sets of real generators `θ` and `χ`, and form the complex pairs `ψ = (θ + iχ)/√2`, `ψ̄ = (θ − iχ)/√2`. For antisymmetric `A` the cross terms `θᵀAχ` and `χᵀAθ` are equal (one anticommutation and the antisymmetry of `A`), so they cancel, and `ψ̄ᵀAψ = ½θᵀAθ + ½χᵀAχ`. The product of the two Pfaffian integrals is therefore one determinant integral, up to a constant from the change of variables and the sign in the exponent; the `2×2` case, `a₁₂² = det A`, fixes the constant to 1. For the random antisymmetric `6×6` matrix with seed 3, the program finds `(Pf A)² = det A = 22.924407`.

</details>
