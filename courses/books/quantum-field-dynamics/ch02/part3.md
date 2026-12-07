## 2.3 The Free Field on a Lattice

A lattice replaces spacetime by a crystal of points with spacing `a`, and the path integral by an ordinary integral over finitely many variables. In one Euclidean dimension the free lattice field is quantum mechanics in imaginary time, with `φ` as the coordinate, and everything can be computed in closed form: how the propagator follows from the action, how a mass is read off a correlator, and why the mass in the action is not the mass that comes out.

### 2.3.1 The Lattice Action and Its Propagator

#### The Lattice Action and the Brillouin Zone

Put the field on the sites `τ_n = na` of a periodic lattice of `N` sites, `φ_{n+N} = φ_n`, and replace the derivative by a forward difference:

    S = Σ_n a [½((φ_{n+1} − φ_n)/a)² + ½m²φ_n²] = ½ φᵀAφ,   A = (1/a)(−Δ_lat + m²a²),

with `(Δ_latφ)_n = φ_{n+1} − 2φ_n + φ_{n−1}`. Expanding the square, `Σ_n(φ_{n+1} − φ_n)² = Σ_n(2φ_n² − 2φ_nφ_{n+1})`, so `A` has `(2 + m²a²)/a` on the diagonal and `−1/a` for each neighbour pair, including the corner entries that close the ring. The module's `free_field_kernel(shape, mass, spacing)` builds it in any dimension as `a^{d−2}(−Δ_lat + m²a²)`. By the Gaussian integral of [§1.2.1](01-path-integrals.md#121-one-variable-then-many) its inverse is the propagator, `⟨φ_iφ_j⟩ = (A⁻¹)_ij`.

A translation-invariant matrix is diagonalized by plane waves. Try `φ_n = e^{ipna}`. Then `(−Δ_latφ)_n = (2 − e^{ipa} − e^{−ipa})φ_n = 4 sin²(pa/2)φ_n`, so the eigenvalues of `A` are

    a(m² + p̂²),   p̂ = (2/a) sin(pa/2),   p = 2πk/(Na),  k = 0, …, N − 1.

`p` and `p + 2π/a` give the same wave on the sites, so momenta live in the **Brillouin zone** `−π/a < p ≤ π/a`: the cutoff is built in. And `p̂² = p² − p⁴a²/12 + …` agrees with `p²` only for `pa ≪ 1`; short waves are softer on the lattice.

The propagator is the inverse Fourier transform of `1/(a(m² + p̂²))`. On an infinite lattice the sum over `k` becomes an integral over the zone, and with `k = pa`,

    G(n) = a ∫_{−π}^{π} dk/2π e^{ikn} / (m²a² + 2 − 2 cos k).

This integral can be done by residues. Put `z = e^{ik}`, so that `dk = dz/(iz)`, `2 cos k = z + 1/z`, and the zone becomes the unit circle. The denominator is `M² + 2 − z − 1/z = −(z² − (2 + M²)z + 1)/z` with `M = ma`, whose roots are `z = e^{±m̂}` with

    cosh m̂ = 1 + M²/2 = 1 + m²a²/2.

For `n ≥ 0` only the root `e^{−m̂}` lies inside the unit circle, and its residue gives

    G(n) = a e^{−m̂|n|} / (2 sinh m̂).

The correlator decays at the rate `m̂` per site, the **dimensionless lattice mass**, which `lattice_mass(mass, spacing)` returns as `2 arcsinh(ma/2)` (Exercise 2.11).

**Example 2.10** (Lattice momenta and the Brillouin-zone integral). For `N = 8`, `m = 1`, `a = 0.5`, the program compares the eigenvalues of the kernel with `a(m² + p̂²)` (each `k` from 1 to 3 appears twice, as `±p`), then evaluates the zone integral by quadrature and compares it with the residue formula:

<<OUT 2.10>>

The eigenvalues match; at the zone edge `p̂² = 16` while `p² = 39.5`. The quadrature agrees with the residue formula to ten digits. The last column is Example 2.7's list of Matsubara eigenvalues, rescaled: a momentum in a Euclidean time direction *is* a Matsubara frequency.

#### The Propagator Against the Continuum

The continuum 1D correlator is `e^{−m|x|}/(2m)`, the imaginary-time correlator of an oscillator of frequency `m`, which the quantum field theory book, §4.3.3, obtained by rotating `e^{−iω|t|}/(2ω)`.

**Example 2.11** (The 64-site propagator against the continuum). The program inverts the `64 × 64` kernel for `m = 1`, `a = 0.5` (so `β = Na = 32`) and compares one row with the closed form and the continuum:

<<OUT 2.11>>

The inverse and the closed form agree to `10⁻¹²` at all 64 separations. The decay rate per unit length is `m̂/a = 0.98986585`, slightly *less* than `m = 1`, so the lattice value lies below the continuum at `x = 0` (`0.48507` against `0.5`) and above it by `x = 4`. At zero separation `G(0) = a/(2 sinh m̂) = 1/√(m²(4 + m²a²))`, which tends to `1/(2m)`.

#### Exercises

**Exercise 2.11.** Show that `2 arcsinh(ma/2)` and `arccosh(1 + m²a²/2)` are the same number, and evaluate both for `m = 1`, `a = 0.5`.

<details><summary>Answer</summary>

Let `u = arcsinh(ma/2)`. Then `cosh 2u = 1 + 2 sinh²u = 1 + m²a²/2`, so `2u = arccosh(1 + m²a²/2)`. For `ma = 0.5`: `2 arcsinh(0.25) = 2 × 0.24746646 = 0.49493292 = arccosh(1.125)`.

</details>

**Exercise 2.12.** Expand `p̂² = (4/a²) sin²(pa/2)` to order `a²` and use it to show that the lattice propagator in momentum space is `1/(p² + m²) + (a²p⁴/12)/(p² + m²)² + O(a⁴)`. Which momenta are most affected?

<details><summary>Answer</summary>

`sin²(u) = u² − u⁴/3 + …`, so `p̂² = p² − a²p⁴/12 + …`. Then `1/(p̂² + m²) = 1/(p² + m² − a²p⁴/12) ≈ 1/(p² + m²) + (a²p⁴/12)/(p² + m²)²`. The relative correction grows like `a²p²/12`: momenta near the cutoff are the most distorted.

</details>

### 2.3.2 Correlation Length and the Continuum Limit

#### Reading the Mass off a Correlator

On an infinite lattice neighbouring correlator values have the ratio `e^{−m̂}`. This suggests the **effective mass**

    m_eff(n) = ln(G(n)/G(n+1)) / a,

the module's `effective_mass(correlator, spacing)`. For a single exponential it is constant; for a sum, as in Example 2.4, it decreases towards the lowest. A *plateau* signals that only the lightest state is left. On a ring the correlator also reaches the origin the long way round, and summing these **images** over all windings gives the cosh form that `lattice_propagator_1d(n, mass, spacing, sites=N)` returns:

    G_N(n) = Σ_j a e^{−m̂|n + jN|}/(2 sinh m̂) = a cosh(m̂(N/2 − n)) / (2 sinh m̂ sinh(Nm̂/2)),   0 ≤ n ≤ N.

**Example 2.12** (Reading the mass off the correlator). The program applies `effective_mass` to the 64-site correlator of Example 2.11, at short distance and near the middle of the ring, and compares the latter with the prediction from the cosh form:

<<OUT 2.12>>

At `n = 0` to `4` the effective mass is `0.98986585` at every `n`: a free field has a single state in the `φ` channel, so there is only the plateau. Near `n = N/2` it falls, to `2 ln 1.125 = 0.2356` at `n = 31`: the images, the other route around the ring, catching up, an artefact of finite `β`. The **correlation length** is `ξ = a/m̂ = 1.010238`, against the continuum `1/m = 1`.

#### The Continuum Limit and ξ = 1/m

The continuum limit is `a → 0` at fixed *physical* distance `x = na`. Expanding the closed form with `m̂ = ma(1 − m²a²/24 + …)` and `sinh m̂ = ma(1 + m²a²/8 + …)` gives

    G(x) = (e^{−m|x|}/2m) [1 + a²(m³|x|/24 − m²/8) + O(a⁴)].

The smaller prefactor lowers the correlator by `m²a²/8`; the slower decay raises it by `m³a²|x|/24`. They cancel at `|x| = 3/m`, the crossing seen in Example 2.11.

**Example 2.13** (The continuum limit at fixed distance). The program evaluates the infinite-lattice propagator at `x = 1` and `x = 3` for spacings from `0.5` to `0.0625`, and prints the relative deviation divided by `a²`:

<<OUT 2.13>>

At `x = 1` the scaled deviation approaches the predicted `−1/12`; at `x = 3` it vanishes like `a²`. In any dimension `G(x) ∝ e^{−|x|/ξ}` at large `|x|`, and as `a → 0`, `ξ = 1/m`: **the correlation length is the inverse of the mass gap**. A continuum limit is the same thing as `ξ/a ≫ 1`, correlations extending over many sites.

#### Exercises

**Exercise 2.13.** Show that on the periodic lattice `⟨φ²⟩ = a coth(Nm̂/2)/(2 sinh m̂)`, the lattice version of the thermal oscillator's `⟨x²⟩ = coth(βω/2)/(2ω)`. Evaluate it for `m = 1`, `a = 0.5`, `N = 16`, and compare with the continuum.

<details><summary>Answer</summary>

Set `n = 0` in the cosh form: `cosh(m̂N/2)/sinh(Nm̂/2) = coth(Nm̂/2)`. With `m̂ → ma`, `Nm̂/2 → βm/2` and `a/(2 sinh m̂) → 1/(2m)`, which gives the thermal formula. The program gives `0.48542431` for `N = 16` (`β = 8`), against the continuum `coth(4)/2 = 0.50033558`. The thermal enhancement `coth 4 − 1 ≈ 7 × 10⁻⁴` is small; the 3% deficit is the `m²a²/8` correction.

</details>

**Exercise 2.14.** Derive the effective mass at the last step before the middle of the ring, `n = N/2 − 1`, from the cosh form, and check it against the `n = 31` entry of Example 2.12.

<details><summary>Answer</summary>

`G(N/2 − 1)/G(N/2) = cosh(m̂)/cosh(0) = cosh m̂ = 1 + m²a²/2`. So `m_eff(N/2 − 1) = ln(1 + m²a²/2)/a = 2 ln(1.125) = 0.23556607` for `a = 0.5`, as printed, independent of `N`.

</details>

### 2.3.3 Where It Fails: The Lattice Mass Is Not the Bare Mass

The **bare mass** `m` is what we type into the program; the correlator measures `m̂/a`. For a free field the difference is small and finite; with interactions it becomes infinite as `a → 0`.

#### The O(a²) Shift

Expand `m̂ = 2 arcsinh(ma/2)` with `arcsinh z = z − z³/6 + 3z⁵/40 − …`:

    m̂/a = (2/a) arcsinh(ma/2) = m − m³a²/24 + 3m⁵a⁴/640 − …

The measured mass is smaller than the bare mass. Nothing is wrong with the lattice; it answers a different question, the decay rate of *this* action at *this* spacing.

**Example 2.14** (The lattice mass is not the bare mass). The program computes the shift `m̂/a − m` at three spacings and compares it with the two-term series:

<<OUT 2.14>>

The shift is `−1.0%` at `a = 0.5` and falls by 4 per halving of `a`. The remainder after two terms is the next term, `−5m⁷a⁶/7168` (to within 5%), falling by 64 per halving. One can remove the `a²` term by adding next-nearest-neighbour couplings to the action, an "improved" action; [§2.4.3](#243-reflection-positivity) shows what that costs.

#### Tuning the Bare Mass

To hold the physical mass fixed at every spacing, the bare mass must depend on `a`. Inverting `m_phys = (2/a) arcsinh(m a/2)` gives

    m(a) = (2/a) sinh(m_phys a/2) = m_phys + m_phys³a²/24 + …

This is renormalization in miniature: the dial setting `m` has no fixed meaning; the meter reading `m̂/a` is fixed, and the dial is recalibrated whenever the instrument (the spacing) changes.

**Example 2.15** (Tuning the bare mass to hold the physics fixed). The program computes `m(a)` for four spacings, including a coarse `a = 2`, and checks that the measured mass is 1 in each case:

<<OUT 2.15>>

The tuned action gives `m̂/a = 1` at every spacing. The shift follows `a²/24` at small `a` and reaches 18% at `a = 2`, a lattice coarser than the correlation length. It is finite and vanishes as `a → 0`.

#### Why the Tuning Diverges Once Fields Interact

Now add an interaction `λφ⁴/4!`. At first order in `λ` the mass is shifted by a closed loop of one propagator, the **tadpole**: `δm² = (λ/2) G(0)`, with `G(0) = ⟨φ(x)²⟩`. [Chapter 3](03-generating-functional.md) finds this diagram in zero dimensions, and [Chapter 5](05-phi4-renormalization.md) cancels it with a mass counterterm. In lattice units `G(0)` is the zone integral `∫d^dk/(2π)^d 1/(M² + k̂²)`, and in physical units it carries a factor `a^{2−d}`. A compact way to evaluate it in any dimension is Schwinger's proper time again: `1/(M² + k̂²) = ∫ds e^{−s(M² + k̂²)}`, and the zone integral of `e^{−4s sin²(k/2)}` in each direction is `e^{−2s}I₀(2s)`, so

    G(0) = ∫_0^∞ ds e^{−sM²} [e^{−2s} I₀(2s)]^d   (lattice units).

**Example 2.16** (Why the tuning diverges once fields interact). The program evaluates this integral at fixed physical `m = 1` for decreasing `a`, in one, two and four dimensions, and checks the two- and four-dimensional values against the module's momentum sum `lattice_propagator_fourier`:

<<OUT 2.16>>

In one dimension `G(0)` converges to `1/(2m) = 0.5`. In two dimensions it grows like `(1/4π) ln(32/(ma)²)`, without bound as `a → 0`. In four dimensions `a²G(0)` approaches the constant `0.1549`, so `G(0) ≈ 0.1549/a²` diverges quadratically. So the tadpole shift `(λ/2)G(0)` is finite in `d = 1`, logarithmic in `d = 2` and quadratic in `d = 4`. To hold the physical mass fixed as `a → 0`, the bare mass must be tuned by an amount that *diverges*: `m²(a) ≈ m_phys² − (λ/2)(0.1549/a²)` in four dimensions. That divergent tuning is renormalization, and [Chapter 4](04-loops-regularization.md) and [Chapter 5](05-phi4-renormalization.md) develop it with dimensional regularization instead of a lattice. The free field's finite `O(a²)` shift is its harmless ancestor.

#### Exercises

**Exercise 2.15.** What bare mass makes the measured mass `m̂/a` equal to 1 at `a = 1`?

<details><summary>Answer</summary>

`m = (2/a) sinh(a/2) = 2 sinh(1/2) = 1.0421906`. Check: `2 arcsinh(1.0421906/2) = 2 arcsinh(0.5210953) = 1.0000000`.

</details>

**Exercise 2.16.** In two dimensions, show that `G(0) = ∫d²k/(2π)² 1/(k̂² + m²)` grows like `(1/4π) ln(1/m²)` as `m → 0` (lattice units, `a = 1`), and test this on a `1024²` lattice with `lattice_propagator_fourier` by comparing `m = 0.1` with `m = 0.05`. What does the result imply for a massless scalar in two dimensions?

<details><summary>Answer</summary>

Near `k = 0` the integrand is `1/(k² + m²)`, whose integral up to `|k| = Λ` is `(1/4π) ln(1 + Λ²/m²)`; the rest of the zone adds a constant. Halving `m` therefore adds `(1/4π) ln 4 = 0.11032`. On the `1024²` lattice the program finds `G(0) = 0.64156` and `0.75237`, a difference of `0.11081`; the small excess is the `O(m² ln m)` correction. `⟨φ²⟩` diverges in the infrared as `m → 0`: a massless scalar has no sharp vacuum value in two dimensions, so there are no Goldstone bosons there (Coleman 1973).

</details>

**Exercise 2.17.** Using Example 2.16, estimate the bare `m²` needed at `a = 0.1` in four dimensions to get `m_phys = 1` with `λ = 1`, at first order in `λ`. Is the bare `m²` positive?

<details><summary>Answer</summary>

`a²G(0) = 0.15434` at `a = 0.1`, so `G(0) = 15.43` and `(λ/2)G(0) = 7.72`. The bare `m² ≈ 1 − 7.72 = −6.72`: negative. Near the continuum the bare mass-squared is large and negative, tuned against the cutoff.

</details>

