## 2.3 The Free Field on a Lattice

A lattice replaces spacetime by a grid of points, a crystal of spacetime with spacing `a`, and the path integral by an ordinary integral over finitely many variables. In one Euclidean dimension the free field on a lattice is quantum mechanics in imaginary time, with `φ` playing the role of the coordinate, and everything can be computed in closed form. That makes it the ideal place to see three things clearly: how the propagator follows from the action, how a mass is read off a correlator, and why the mass in the action is not the mass that comes out.

### 2.3.1 The Lattice Action and Its Propagator

#### Discretizing the Action

Put the field on the sites `τ_n = na` of a periodic lattice of `N` sites, so that `φ_{n+N} = φ_n`, and replace the derivative by a forward difference. The one-dimensional Euclidean action becomes

    S = Σ_n a [½((φ_{n+1} − φ_n)/a)² + ½m²φ_n²] = ½ φᵀAφ,   A = (1/a)(−Δ_lat + m²a²),

where `(Δ_latφ)_n = φ_{n+1} − 2φ_n + φ_{n−1}` is the lattice Laplacian in lattice units. To see where `A` comes from, expand the square: `Σ_n(φ_{n+1} − φ_n)² = Σ_n(2φ_n² − 2φ_nφ_{n+1})`, using periodicity to shift the sum. So the diagonal of `A` collects `2/a` from the kinetic term and `m²a` from the mass, and each neighbour pair contributes `−1/a` off the diagonal. The module's `free_field_kernel(shape, mass, spacing)` builds this matrix in any dimension as `a^{d−2}(−Δ_lat + m²a²)`; in one dimension the prefactor is `1/a`.

**Example 2.11** (The kernel of a six-site ring). For `m = 1`, `a = 0.5` the diagonal is `(2 + m²a²)/a = 4.5` and the off-diagonal entries are `−1/a = −2`:

<<OUT 2.11>>

The corner entries `A₀₅ = A₅₀ = −2` are the bond between the last and the first site: the ring is closed. Each row sums to `m²a = 0.5`, the mass term alone, because the Laplacian annihilates a constant. A is a sparse matrix (three nonzero entries per row), symmetric, and positive definite for `m > 0`. Its inverse is the propagator, `⟨φ_iφ_j⟩ = (A⁻¹)_ij`, by Chapter 1's Gaussian integral: the propagator is the inverse of the kinetic operator, now as a finite matrix.

#### The Brillouin Zone and the Lattice Momentum

A translation-invariant matrix is diagonalized by plane waves. Try `φ_n = e^{ipna}`. Then `(−Δ_latφ)_n = (2 − e^{ipa} − e^{−ipa})φ_n = 4 sin²(pa/2)φ_n`, so the eigenvalues of `A` are

    a(m² + p̂²),   p̂ = (2/a) sin(pa/2),   p = 2πk/(Na),  k = 0, …, N − 1.

Two features distinguish the lattice momentum from the continuum one. First, `p̂` is periodic: `p` and `p + 2π/a` give the same wave on the sites, so the momenta live in the **Brillouin zone** `−π/a < p ≤ π/a`, a word borrowed from crystals. A lattice cannot carry a wavelength shorter than two spacings; the cutoff is built in. Second, `p̂² = p² − p⁴a²/12 + …` agrees with `p²` only for `pa ≪ 1`. At the edge of the zone `p̂² = 4/a²` instead of `π²/a²`: short waves are softer on the lattice than in the continuum.

The propagator is the inverse Fourier transform of `1/(a(m² + p̂²))`. On an infinite lattice the sum over `k` becomes an integral over the zone, and with `k = pa`,

    G(n) = a ∫_{−π}^{π} dk/2π e^{ikn} / (m²a² + 2 − 2 cos k).

This integral can be done by residues. Put `z = e^{ik}`, so that `dk = dz/(iz)`, `2 cos k = z + 1/z`, and the zone becomes the unit circle. The denominator is `M² + 2 − z − 1/z = −(z² − (2 + M²)z + 1)/z` with `M = ma`, whose roots are `z = e^{±m̂}` with

    cosh m̂ = 1 + M²/2 = 1 + m²a²/2.

For `n ≥ 0` only the root `e^{−m̂}` lies inside the unit circle, and its residue gives

    G(n) = a e^{−m̂|n|} / (2 sinh m̂).

The correlator decays exponentially, at the rate `m̂` per site. The number `m̂` is the **dimensionless lattice mass**, and the module's `lattice_mass(mass, spacing)` returns it as `2 arcsinh(ma/2)`, the same thing written differently (`cosh 2u = 1 + 2 sinh²u`).

**Example 2.12** (Lattice momenta and the Brillouin-zone integral). For `N = 8`, `m = 1`, `a = 0.5`, the program compares the eigenvalues of the kernel with `a(m² + p̂²)` (each `k` from 1 to 3 appears twice, as `±p`), then evaluates the zone integral by quadrature and compares it with the residue formula:

<<OUT 2.12>>

The eigenvalues match, and the table shows the softening of short waves: at `k = 4` (`p = π/a`, the zone edge) `p̂² = 16` while `p² = 39.5`. The quadrature agrees with the residue formula to ten digits for `n = 0, 1, 3`. The table's last column is also the list of Matsubara eigenvalues of Example 2.8, rescaled: a momentum in a Euclidean time direction *is* a Matsubara frequency.

#### The Propagator Against the Continuum

How close is the lattice propagator to the continuum one? The continuum 1D correlator is `e^{−m|x|}/(2m)`: it is the imaginary-time correlator `⟨x(τ)x(0)⟩` of an oscillator of unit mass and frequency `m`, which the quantum field theory book, §4.3.3, obtained by rotating `e^{−iω|t|}/(2ω)`. The lattice version at separation `x = na` is `a e^{−m̂n}/(2 sinh m̂)`.

**Example 2.13** (The 64-site propagator against the continuum). The program inverts the `64 × 64` kernel for `m = 1`, `a = 0.5` (so `β = Na = 32`) and compares one row with the closed form and the continuum:

<<OUT 2.13>>

The inverted matrix and the closed form agree to `10⁻¹²` at all 64 separations. On this lattice `m̂ = 0.49493292`, so the decay rate per unit length is `m̂/a = 0.98986585`, slightly *less* than `m = 1`. The consequence is visible in the table: at `x = 0` the lattice value `0.48507` lies below the continuum `0.5`, and by `x = 4` it lies above (`0.00925` against `0.00916`), because it decays more slowly. The value at zero separation has a simple closed form, `G(0) = a/(2 sinh m̂) = 1/√(m²(4 + m²a²)) = 1/√4.25`, which tends to `1/(2m)` as `a → 0`.

#### Exercises

**Exercise 2.13.** Show that `2 arcsinh(ma/2)` and `arccosh(1 + m²a²/2)` are the same number, and evaluate both for `m = 1`, `a = 0.5`.

<details><summary>Answer</summary>

Let `u = arcsinh(ma/2)`. Then `cosh 2u = 1 + 2 sinh²u = 1 + m²a²/2`, so `2u = arccosh(1 + m²a²/2)`. For `ma = 0.5`: `2 arcsinh(0.25) = 2 × 0.24746646 = 0.49493292 = arccosh(1.125)`.

</details>

**Exercise 2.14.** Expand `p̂² = (4/a²) sin²(pa/2)` to order `a²` and use it to show that the lattice propagator in momentum space is `1/(p² + m²) + (a²p⁴/12)/(p² + m²)² + O(a⁴)`. Which momenta are most affected?

<details><summary>Answer</summary>

`sin²(u) = u² − u⁴/3 + …`, so `p̂² = p² − a²p⁴/12 + …`. Then `1/(p̂² + m²) = 1/(p² + m² − a²p⁴/12) ≈ 1/(p² + m²) + (a²p⁴/12)/(p² + m²)²`. The relative correction is `a²p⁴/(12(p² + m²))`, which grows like `a²p²` at large momentum: short wavelengths, close to the cutoff, are the most distorted, and long ones are nearly exact.

</details>

**Exercise 2.15.** Redo the residue calculation for `n < 0` and show that the result is `a e^{−m̂|n|}/(2 sinh m̂)`, with `|n|`.

<details><summary>Answer</summary>

For `n < 0` the factor `z^n` has a pole at `z = 0` as well. It is simpler to substitute `z → 1/z`, which maps the unit circle to itself, reverses its orientation and changes `n` to `−n`; the integrand's other factor is symmetric under `z → 1/z`. The integral for `n` therefore equals the integral for `−n = |n| > 0`. Equivalently, `G(n)` is even because the kernel is symmetric under reflection `n → −n`.

</details>

### 2.3.2 Correlation Length and the Continuum Limit

#### Images on a Periodic Lattice

On a ring of `N` sites, the field at site `n` is correlated with the origin along two routes, going forward `n` steps or backward `N − n` steps, and around the ring any number of extra times. The periodic propagator is the infinite-lattice one summed over all these **images**:

    G_N(n) = Σ_j a e^{−m̂|n + jN|}/(2 sinh m̂) = a cosh(m̂(N/2 − n)) / (2 sinh m̂ sinh(Nm̂/2)),   0 ≤ n ≤ N.

The second form follows by summing the two geometric series, `j ≥ 0` and `j < 0`. It is symmetric about `n = N/2`, as it must be on a ring, and for `N m̂ ≫ 1` it reduces to the infinite-lattice form plus a wrap-around correction of relative size `e^{−m̂(N − 2n)}`. The module's `lattice_propagator_1d(n, mass, spacing, sites=N)` returns the cosh form.

**Example 2.14** (Images on a short ring). On a ring of only 8 sites (`Na = 4`, four correlation lengths), the images matter. The program compares the inverse kernel, the image sum and the cosh form, and lists the infinite-lattice value alongside:

<<OUT 2.14>>

The three periodic columns agree to all digits. At `n = 4`, halfway round, the ring correlator `0.1366` is twice the infinite-lattice value `0.0670`, since both routes are equally long and contribute equally. In thermal language (with `Na = β`), this is the statement that the imaginary-time correlator at finite temperature is the zero-temperature one plus contributions from thermally excited states, which are the images.

#### Reading the Mass off a Correlator

On an infinite lattice the ratio of neighbouring correlator values is exactly `e^{−m̂}`. This suggests a practical definition, the **effective mass**

    m_eff(n) = ln(G(n)/G(n+1)) / a,

which the module implements as `effective_mass(correlator, spacing)`. For a correlator that is a single exponential it is constant and equals the decay rate. For a sum of exponentials, as in Example 2.5, it decreases towards the lowest one. Lattice practitioners compute correlators by Monte Carlo and plot the effective mass against `n`; a *plateau* signals that only the lightest state is left, and its height is that state's mass in lattice units.

**Example 2.15** (Reading the mass off the correlator). The program applies `effective_mass` to the 64-site correlator of Example 2.13, at short distance and near the middle of the ring, and compares the latter with the prediction from the cosh form:

<<OUT 2.15>>

At `n = 0` to `4` the effective mass is `0.98986585` at every `n`: a free field has a single state in the `φ` channel, so there are no excited-state contamination and no approach to a plateau, only the plateau. Near `n = N/2 = 32` the effective mass falls, because the correlator stops decaying and turns around: at `n = 31` it is `ln(cosh m̂)/a = 2 ln 1.125 = 0.2356`. This is the wrap-around, the other route around the ring catching up, and it is an artefact of finite `β`. The **correlation length** is `ξ = a/m̂ = 1.010238`, against the continuum `1/m = 1`.

#### The Continuum Limit and ξ = 1/m

The continuum limit is `a → 0` at fixed *physical* distance `x = na`. Expanding the closed form with `m̂ = ma(1 − m²a²/24 + …)` and `sinh m̂ = ma(1 + m²a²/8 + …)` gives

    G(x) = (e^{−m|x|}/2m) [1 + a²(m³|x|/24 − m²/8) + O(a⁴)].

Two corrections compete. The prefactor `a/(2 sinh m̂)` is smaller than `1/(2m)`, which lowers the correlator everywhere by `m²a²/8`; the slower decay raises it by `m³a²|x|/24`, a correction that grows with distance. They cancel at `|x| = 3/m`. Below that distance the lattice correlator lies under the continuum one, and above it over, which is exactly the crossing seen in Example 2.13.

**Example 2.16** (The continuum limit at fixed distance). The program evaluates the infinite-lattice propagator at `x = 1` and `x = 3` for spacings from `0.5` to `0.0625`, and prints the relative deviation divided by `a²`:

<<OUT 2.16>>

At `x = 1` the scaled deviation approaches `−1/12 = −0.0833`, the predicted coefficient `m³x/24 − m²/8`. At `x = 3` it goes to zero like `a²`, because the `a²` term vanishes there and only the `a⁴` term remains. The lattice propagator converges to `e^{−m|x|}/(2m)` with an `O(a²)` error whose coefficient we can predict. The general statement is that in any dimension `G(x) ∝ e^{−|x|/ξ}` at large `|x|`, and as `a → 0` the correlation length becomes `ξ = 1/m`: **the correlation length is the inverse of the mass gap**. A long correlation length in lattice units, `ξ/a ≫ 1`, is the same thing as a continuum limit; a lattice simulation is near the continuum exactly when its correlations extend over many sites.

#### Exercises

**Exercise 2.16.** Show that on the periodic lattice `⟨φ²⟩ = a coth(Nm̂/2)/(2 sinh m̂)`, the lattice version of the thermal oscillator's `⟨x²⟩ = coth(βω/2)/(2ω)`. Evaluate it for `m = 1`, `a = 0.5`, `N = 16`, and compare with the continuum.

<details><summary>Answer</summary>

Set `n = 0` in the cosh form: `cosh(m̂N/2)/sinh(Nm̂/2) = coth(Nm̂/2)`. With `m̂ → ma`, `Nm̂/2 → βm/2` and `a/(2 sinh m̂) → 1/(2m)`, which gives the thermal formula. The program gives `0.48542431` for `N = 16` (`β = 8`), against the continuum `coth(4)/2 = 0.50033558`. The thermal enhancement `coth 4 − 1 ≈ 7 × 10⁻⁴` is small at this temperature; the lattice deficit of 3% is the `m²a²/8` correction.

</details>

**Exercise 2.17.** Derive the effective mass at the last step before the middle of the ring, `n = N/2 − 1`, from the cosh form, and check it against the `n = 31` entry of Example 2.15.

<details><summary>Answer</summary>

`G(N/2 − 1)/G(N/2) = cosh(m̂)/cosh(0) = cosh m̂ = 1 + m²a²/2`. So `m_eff(N/2 − 1) = ln(1 + m²a²/2)/a = 2 ln(1.125) = 0.23556607` for `a = 0.5`, as printed, independent of `N`.

</details>

**Exercise 2.18.** Using the expansion of `G(x)`, at what separation is the lattice correlator at `a = 0.5` most accurate? Why is the answer independent of `a` at leading order?

<details><summary>Answer</summary>

At `|x| = 3/m`, where the `a²` coefficient `m³|x|/24 − m²/8` vanishes. Both competing corrections are proportional to `a²`, so their balance point does not depend on `a`. Example 2.16 shows the residual deviation at `x = 3` falling like `a⁴`: `3.6 × 10⁻⁴ a²` at `a = 0.5`, i.e. about `9 × 10⁻⁵` relative.

</details>

### 2.3.3 Where It Fails: The Lattice Mass Is Not the Bare Mass

The parameter `m` in the lattice action is called the **bare mass**. It is what we type into the program. The mass that the correlator measures, `m̂/a`, is a different number. For a free field the difference is small and finite; for an interacting field the same difference becomes infinite as `a → 0`. This section looks at both.

#### The O(a²) Shift

Expand `m̂ = 2 arcsinh(ma/2)` with `arcsinh z = z − z³/6 + 3z⁵/40 − …`:

    m̂/a = (2/a) arcsinh(ma/2) = m − m³a²/24 + 3m⁵a⁴/640 − …

At finite spacing the measured mass is smaller than the bare mass, and the correlation length `ξ = a/m̂` is larger than `1/m`. Nothing is wrong with the lattice. It simply answers a slightly different question: what is the decay rate of a theory with *this* action at *this* spacing.

**Example 2.17** (The lattice mass is not the bare mass). The program computes the shift `m̂/a − m` at three spacings and compares it with the two-term series:

<<OUT 2.17>>

The shift is `−1.0%` at `a = 0.5` and falls by 4 per halving of `a`, the signature of `O(a²)`. The two-term series accounts for all but the last column, and that remainder is the next term of the series, `−5m⁷a⁶/7168` (to within 5%), which falls by 64 per halving: `−1.05 × 10⁻⁵`, `−1.7 × 10⁻⁷`, `−2.6 × 10⁻⁹`. The lattice is a perfectly well-defined theory whose low-energy physics differs from the continuum by powers of `a`. One can remove the `a²` term by adding next-nearest-neighbour couplings to the action, an "improved" action; [§2.4.3](#243-reflection-positivity) shows what that costs.

#### Tuning the Bare Mass

Suppose we want a lattice theory whose particle has a fixed physical mass, `m_phys = 1` say, at every spacing. Then the bare mass must depend on `a`. Inverting `m_phys = (2/a) arcsinh(m a/2)` gives

    m(a) = (2/a) sinh(m_phys a/2) = m_phys + m_phys³a²/24 + …

The bare parameter is tuned as a function of the cutoff so that the measured quantity stays fixed. This is the logic of renormalization in miniature, with an instrument analogy that Chapter 5 develops: the dial setting (`m`) has no fixed meaning by itself; what is fixed is the reading on the meter (`m̂/a`), and the dial is recalibrated whenever the instrument (the lattice spacing) changes.

**Example 2.18** (Tuning the bare mass to hold the physics fixed). The program computes `m(a)` for four spacings, including a coarse `a = 2`, and checks that the measured mass is 1 in each case:

<<OUT 2.18>>

At every spacing the tuned action produces `m̂/a = 1` exactly. The required shift of the bare mass follows `a²/24` closely at small `a`, and at `a = 2`, where the lattice is coarser than the correlation length, it is 18%, beyond the reach of the leading term. The shift is finite at every `a` and vanishes as `a → 0`. For the free field, `m(a) → m_phys`: the bare and physical masses coincide in the continuum.

#### Why the Tuning Diverges Once Fields Interact

Now add an interaction `λφ⁴/4!`. At first order in `λ` the mass is shifted by a closed loop of one propagator, the **tadpole**: `δm² = (λ/2) G(0)`, with `G(0) = ⟨φ(x)²⟩`. Chapter 3 finds this diagram in zero dimensions, and Chapter 5 cancels it with a mass counterterm. In one dimension `G(0) = a/(2 sinh m̂) → 1/(2m)` is finite, and the shift is harmless. In higher dimensions it is not. In lattice units `G(0)` is the zone integral `∫d^dk/(2π)^d 1/(M² + k̂²)`, and in physical units it carries a factor `a^{2−d}`. A compact way to evaluate it in any dimension is Schwinger's proper time again: `1/(M² + k̂²) = ∫ds e^{−s(M² + k̂²)}`, and the zone integral of `e^{−4s sin²(k/2)}` in each direction is `e^{−2s}I₀(2s)`, so

    G(0) = ∫_0^∞ ds e^{−sM²} [e^{−2s} I₀(2s)]^d   (lattice units).

**Example 2.19** (Why the tuning diverges once fields interact). The program evaluates this integral at fixed physical `m = 1` for decreasing `a`, in one, two and four dimensions, and checks the two- and four-dimensional values against the module's momentum sum `lattice_propagator_fourier`:

<<OUT 2.19>>

In one dimension `G(0)` converges to `1/(2m) = 0.5`. In two dimensions it grows like `(1/4π) ln(32/(ma)²)`, without bound as `a → 0`. In four dimensions `a²G(0)` approaches the constant `0.1549`, so `G(0) ≈ 0.1549/a²` diverges quadratically. The proper-time integral and the explicit momentum sum agree in both checks. So the tadpole mass shift `(λ/2)G(0)` is finite in `d = 1`, grows logarithmically in `d = 2` and quadratically in `d = 4`. To hold the physical mass fixed as `a → 0`, the bare mass must be tuned by an amount that *diverges*: `m²(a) ≈ m_phys² − (λ/2)(0.1549/a²)` in four dimensions. That divergent tuning is renormalization, and [Chapter 4](04-loops-regularization.md) and Chapter 5 develop it with dimensional regularization instead of a lattice. The free field's finite `O(a²)` shift is its harmless ancestor.

#### Exercises

**Exercise 2.19.** What bare mass makes the measured mass `m̂/a` equal to 1 at `a = 1`?

<details><summary>Answer</summary>

`m = (2/a) sinh(a/2) = 2 sinh(1/2) = 1.0421906`. Check: `2 arcsinh(1.0421906/2) = 2 arcsinh(0.5210953) = 1.0000000`.

</details>

**Exercise 2.20.** In two dimensions, show that `G(0) = ∫d²k/(2π)² 1/(k̂² + m²)` grows like `(1/4π) ln(1/m²)` as `m → 0` (lattice units, `a = 1`), and test this on a `1024²` lattice with `lattice_propagator_fourier` by comparing `m = 0.1` with `m = 0.05`. What does the result imply for a massless scalar in two dimensions?

<details><summary>Answer</summary>

Near `k = 0` the integrand is `1/(k² + m²)`, and `∫d²k/(2π)² 1/(k² + m²)` up to a cutoff `Λ` is `(1/4π) ln(1 + Λ²/m²) ≈ (1/4π) ln(Λ²/m²)`; the rest of the zone contributes a constant. Halving `m` therefore adds `(1/4π) ln 4 = 0.11032`. On the `1024²` lattice the program finds `G(0) = 0.64156` and `0.75237`, a difference of `0.11081`; the small excess is the `O(m² ln m)` correction. Fluctuations `⟨φ²⟩` diverge in the infrared as `m → 0`: a massless scalar cannot have a sharp vacuum value in two dimensions, so a continuous symmetry cannot break spontaneously there and there are no Goldstone bosons (Coleman 1973; Mermin and Wagner 1966 for magnets). The quantum field theory book, §12.1.3, discussed why an infinite system can stay in one vacuum; in two dimensions, for a continuous symmetry, it cannot.

</details>

**Exercise 2.21.** Using Example 2.19, estimate the bare `m²` needed at `a = 0.1` in four dimensions to get `m_phys = 1` with `λ = 1`, at first order in `λ`. Is the bare `m²` positive?

<details><summary>Answer</summary>

`a²G(0) = 0.15434` at `a = 0.1`, so `G(0) = 15.43` and `(λ/2)G(0) = 7.72`. The bare `m² ≈ 1 − 7.72 = −6.72`: negative. The bare mass-squared of an interacting lattice theory near the continuum is large and negative, and it must be tuned against the cutoff to leave a small positive physical mass. This fine tuning is the hierarchy problem in miniature.

</details>

