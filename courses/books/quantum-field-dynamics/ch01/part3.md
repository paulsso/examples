
## 1.3 The Free Field

The Gaussian integral of Sub chapter 1.2, read with `x_i → φ(x)` and sums turned into integrals, is the path integral of a free field. The inverse of its quadratic form is the Feynman propagator, and its source term describes the exchange of a quantum. The sub chapter ends where the translation breaks, at the oscillating Minkowski integral.

### 1.3.1 The Propagator Is the Inverse of the Kinetic Operator

For the free real scalar field the Lagrangian density is `ℒ = ½∂_μφ∂^μφ − ½m²φ²`. The task is to bring `iS = i∫d⁴x ℒ` into the form `−½φAφ`.

#### Integrating by Parts

Integrate the kinetic term by parts, dropping the boundary term for fields that vanish at infinity:

    ∫d⁴x ½∂_μφ∂^μφ = −∫d⁴x ½φ ∂²φ,     ∂² = ∂_μ∂^μ = ∂_t² − ∇².

So `iS = −½∫d⁴x φ [i(∂² + m²)] φ`, a quadratic form with the operator `A = i(∂² + m²)` playing the part of the matrix. The source term `i∫Jφ` is the linear term, with `J → iJ`. On a lattice the same step is summation by parts: `Σ(φ_{x+1} − φ_x)² = φᵀ(−Δ_lat)φ`, exact and without boundary terms on a periodic lattice.

**Example 1.14** (The lattice action is a quadratic form). The program draws a random field (seed 1) and evaluates the Euclidean action as the sum over links and sites of Section 1.1.2 and as `½φᵀAφ` with the module's matrix, on an `8×8` lattice and on a `4×4×4` lattice with spacing `a = 0.5`:

```text
--- Example 1.14: The lattice action is a quadratic form
random field (seed 1), S = 1/2 phi.A.phi against the sum over links and sites:
  8x8, m = 0.5, a = 1:       quadratic form 95.51927591   link sum 95.51927591
  4x4x4, m = 1, a = 0.5:     quadratic form 84.63812565   link sum 84.63812565
```

The two agree to rounding. The factor `a^{d−2}` is the measure `a^d` of the sum over sites times `1/a²` from each squared difference quotient; Chapter 12 keeps track of such powers of `a` in the continuum limit.

#### The Feynman iε Makes the Gaussian Converge

In momentum space the operator `A = i(∂² + m²)` is diagonal. A plane wave `e^{−ip·x}` has `∂² → −p²`, so each mode `φ̃(p)` sees the number

    A(p) = i(m² − p²) = −i(p² − m²).

This is purely imaginary, so the Gaussian of each mode does not decay. The cure is the Feynman prescription of the quantum field theory book, §4.3.2: replace `m² → m² − iε`. Then

    A(p) = −i(p² − m² + iε) = ε − i(p² − m²),

whose real part `ε` is positive: the Feynman `iε` is precisely what makes `Re A > 0`. Inverting gives the propagator,

    D_F(x − y) = A⁻¹ = ∫ d⁴p/(2π)⁴ i e^{−ip·(x−y)}/(p² − m² + iε),

and the `N`-dimensional formula with `J → iJ` gives the generating functional of the free field,

    Z₀[J] = Z₀[0] exp(−½ ∫d⁴x d⁴y J(x) D_F(x − y) J(y)).

Two derivatives `(−iδ/δJ)` give `⟨0|Tφ(x)φ(y)|0⟩ = D_F(x − y)`, obtained here without a mode expansion or a contour argument. The `iε` that the operator formalism needed to select time ordering is the `ε` the path integral needs to exist.

**Example 1.15** (One Minkowski mode: the propagator i/(a + i eps)). One mode with weight `exp(iax²/2 − εx²/2)`, `a = p² − m²`, has variance `1/(ε − ia) = i/(a + iε)`, the integrand of `D_F`. The program computes it by the trapezoid rule on `[−60, 60]` with `ε = 0.1`, off shell on either side and on shell:

```text
--- Example 1.15: One Minkowski mode: the propagator i/(a + i eps)
weight exp(i a x^2/2 - eps x^2/2), eps = 0.1; <x^2> by the trapezoid rule on [-60, 60]
     a     <x^2> quadrature          i/(a + i eps)
  +1.25   0.063593 + 0.794913i    0.063593 + 0.794913i
  -1.25   0.063593 - 0.794913i    0.063593 - 0.794913i
  +0.00   10.000000 + 0.000000i    10.000000 + 0.000000i
```

Off shell, the variance is close to `i/a`. On shell, `a = 0`, the mode's weight is `e^{−εx²/2}` alone, and its variance is `1/ε = 10`, which grows without bound as `ε → 0`. That is the pole of the propagator. A particle that can propagate freely is a mode with no restoring force in the Minkowski weight, a flat direction of the integral, and only the `iε` keeps its fluctuation finite.

#### The Lattice Propagator

On the Euclidean lattice nothing needs rescuing: `A = −Δ_lat + m²` is real and positive definite for `m > 0`. Its inverse is the Euclidean propagator, and because `A` is diagonal in momentum space, the inverse is a momentum sum,

    G(x) = ⟨φ_x φ_0⟩ = (1/V) Σ_p e^{ip·x}/(m² + p̂²),     p̂² = Σ_μ 4 sin²(p_μ/2),

with `V` the number of sites and `p_μ = 2πk_μ/L_μ`. This is the continuum `∫d^dp/(2π)^d e^{ip·x}/(p² + m²)` with two changes. The momentum is restricted to the Brillouin zone `−π < p_μ ≤ π`, an ultraviolet cutoff at `π/a`, and `p²` is replaced by `p̂² = p² − p⁴/12 + …`, which differs from it at the zone edge (`4` instead of `π²`). The module's `lattice_propagator_fourier` evaluates the sum with an inverse FFT.

**Example 1.16** (The lattice propagator: A^-1 equals the momentum sum). On the `8×8` lattice with `m = 0.5` the program inverts the `64×64` matrix and compares a row with the momentum sum, written out explicitly as a double sum over the 64 momenta:

```text
--- Example 1.16: The lattice propagator: A^-1 equals the momentum sum
free scalar field, 8x8 periodic lattice, m = 0.5 (lattice units, a = 1):
  G(0,0): A^-1 0.38550119   momentum sum 0.38550119
  G(1,0): A^-1 0.15959501   momentum sum 0.15959501
  G(1,1): A^-1 0.10617628   momentum sum 0.10617628
  G(4,4): A^-1 0.02737348   momentum sum 0.02737348
  sum over all sites of G(x) = 4.00000000 = 1/m^2
```

The inverse of the kinetic operator and the momentum sum agree on every site to `10⁻¹²`, and with `lattice_propagator_fourier` too. The correlation falls from `0.386` at the origin to `0.027` at `(4, 4)`, the farthest point of the torus. The last line is a sum rule: summing `G(x)` over all sites projects onto `p = 0`, where the propagator is `1/m² = 4`, a useful check of any propagator code.

#### Exercises

**Exercise 1.15.** Show by completing the square in the functional integral that `Z₀[J] = Z₀[0] exp(−½∫JD_FJ)`, starting from `iS + i∫Jφ = −½φAφ + i∫Jφ` with `A = i(∂² + m² − iε)`. Verify that `(∂² + m²)D_F(x) = −iδ⁴(x)`.

<details><summary>Answer</summary>

The `N`-dimensional formula with `J → iJ` gives `exp(½(iJ)A⁻¹(iJ)) = exp(−½JA⁻¹J)`, so `D_F = A⁻¹`. Then `A D_F = δ⁴` reads `i(∂² + m² − iε)D_F = δ⁴`, that is `(∂² + m²)D_F = −iδ⁴` as `ε → 0`, the equation of the quantum field theory book, Exercise 4.19. In momentum space, `∂² → −p²` gives `D̃_F = i/(p² − m² + iε)`.

</details>

**Exercise 1.16.** Expand `p̂² = 4 sin²(p/2)` in powers of `p`, and evaluate it at `p = π/4`. How large is the lattice artefact for a mode with eight sites per wavelength?

<details><summary>Answer</summary>

`4 sin²(p/2) = 2(1 − cos p) = p² − p⁴/12 + p⁶/360 − …`. At `p = π/4`, `p̂² = 0.5857864` against `p² = 0.6168503`, a 5% deficit; the two-term series gives `0.5851416`. Eight sites per wavelength is already coarse. Chapter 12 measures and removes these `O(a²)` errors.

</details>

**Exercise 1.17.** Predict `Σ_x G(x)` for a `16×16` lattice with `m = 0.25`, then check it with `lattice_propagator_fourier`.

<details><summary>Answer</summary>

The sum over sites picks out `p = 0`, so `Σ_x G(x) = 1/m² = 16` exactly, on any lattice size; the program prints `16.000000`. The sum rule holds whatever the shape of `G`, because it is the statement `A·(constant) = m²·(constant)`.

</details>

### 1.3.2 Sources and the Exchange of a Quantum

The exponent of `Z₀[J]` is bilinear in the source. That simple fact contains the origin of forces in field theory.

#### W[J] Is Bilinear

Define `W[J] = ln Z[J]/Z[0]`. In the Euclidean lattice theory, with weight `e^{−½φᵀAφ + Jᵀφ}`, the Gaussian formula gives exactly

    W[J] = ½ JᵀGJ = ½ Σ_{x,y} J_x G(x − y) J_y.

For two point sources of unit strength at `x₁` and `x₂`, the double sum has four terms:

    W = ½[G(0) + G(0)] + G(x₁ − x₂) = G(0) + G(x₁ − x₂).

The diagonal terms are each source interacting with its own field, a self-energy independent of where the sources are. The cross term `G(x₁ − x₂)` is a Feynman diagram with one line, a quantum emitted by one source and absorbed by the other. In `e^{W}` it appears to every power, `Σ_n G(x₁ − x₂)ⁿ/n!`: the exchange of `n` identical quanta.

**Example 1.17** (Two sources exchange a quantum). The program places unit sources at `(0, 0)` and `(3, 0)` on the `8×8` lattice and computes `W` three ways: from the ratio of two 64-dimensional Gaussian integrals with `gaussian_integral_closed`, from `½JᵀA⁻¹J`, and from the propagator values:

```text
--- Example 1.17: Two sources exchange a quantum
two unit sources at (0,0) and (3,0) on the 8x8 lattice, m = 0.5:
  W = ln Z[J]/Z[0] from the 64-dimensional closed form = 0.43565355
  1/2 J.A^-1.J = 0.43565355
  G(0,0) + G(3,0) = 0.38550119 + 0.05015236 = 0.43565355
```

The self-energy `G(0) = 0.386` dominates. The exchange term `G(3, 0) = 0.050` is what changes when the sources move, and it is the only part with physical consequences, as the next example shows.

#### A Static Force of Range 1/m

Let the two sources sit still for a long time `T`: `J(t, x) = δ_{x,0} + δ_{x,r}` for every time slice. In Euclidean signature a state of energy `E` evolves by `e^{−ET}`, so the energy of the pair is `E(r) = −W/T`. Summing the propagator over the time separation projects it onto `p₀ = 0`:

    E(r) = −G̃(0) − G̃(r),     G̃(r) = Σ_t G(t, r).

The interaction energy is `E_int(r) = −G̃(r)`. On an infinite lattice with one space dimension, `G̃(r) = e^{−m̂r}/(2 sinh m̂)` with `cosh m̂ = 1 + m²/2`; in the continuum and in three space dimensions the same construction gives `−e^{−mr}/(4πr)`. That is Yukawa's potential (1935), the original model of the nuclear force: a massive quantum exchanged between two sources gives an attraction of range `1/m`.

**Example 1.18** (A static force of range 1/m). The program takes a `32×64` lattice, time by space, with `m = 0.5`, sums `G(t, r)` over `t`, and compares the interaction energy with the closed-form periodic propagator of a 64-site chain:

```text
--- Example 1.18: A static force of range 1/m
two static sources on a 32x64 lattice (time x space), m = 0.5, m-hat = 0.49493292
   r   E_int = -sum_t G(t, r)    closed form -cosh(m-hat(L/2 - r))/(...)   ratio E(r+1)/E(r)
   1   -0.59141031              -0.59141031                            0.60961180
   2   -0.36053070              -0.36053070                            0.60961180
   3   -0.21978377              -0.21978377                            0.60961180
   4   -0.13398278              -0.13398278                            0.60961180
   5   -0.08167748              -0.08167748                            0.60961180
  e^(-m-hat) = 0.60961180; infinite-lattice form -e^(-m-hat r)/(2 sinh m-hat) at r = 1: -0.59141031
```

The interaction energy is negative and rises towards zero as the sources separate, so the force pulls them together: scalar exchange between like sources is *attractive*. Each step in `r` multiplies it by `e^{−m̂} = 0.6096`, a pure exponential with decay rate `m̂ = 0.4949`, slightly less than `m = 0.5` because of the lattice. The wrap-around of the 64-site chain is below `10⁻¹¹`, so the infinite-lattice form agrees to all digits shown. The heavier the exchanged quantum, the shorter the range: massless photons give the long-range Coulomb force, and pions, with `1/m ≈ 1.4 fm`, give the nuclear force its range.

#### Exercises

**Exercise 1.18.** For a source and an "antisource", `J = δ_{x,0} − δ_{x,r}`, what is the sign of the interaction energy? Why does electromagnetism, where like charges repel, not contradict the result that like scalar sources attract?

<details><summary>Answer</summary>

The cross term of `½JᵀGJ` changes sign, so `E_int(r) = +G̃(r)`, positive and falling with distance: opposite scalar charges repel. In electromagnetism the exchanged field is a vector, and the time component of its propagator, `−g₀₀/k²`, has the opposite sign, so like charges repel. Spin-2 graviton exchange is attractive again: the sign of a static force alternates with the spin of the exchanged quantum.

</details>

**Exercise 1.19.** For `m = 0.25`, compute `m̂`, the factor `e^{−m̂}` by which the static interaction falls per site, and the range `1/m̂`. Check the ratio on a `32×128` lattice.

<details><summary>Answer</summary>

`m̂ = 2 arcsinh(m/2) = 0.24935349`, so `e^{−m̂} = 0.77930445` and the range is `4.010` sites. Equivalently `cosh m̂ = 1 + m²/2`. The program finds the same ratio `G̃(4)/G̃(3)` on the `32×128` lattice to `10⁻⁶`.

</details>

**Exercise 1.20.** Three unit sources sit at `(0, 0)`, `(3, 0)` and `(3, 3)` on the `8×8` lattice of Example 1.17. Write `W` in terms of `G`, and evaluate it.

<details><summary>Answer</summary>

`W = ½Σ_{ij}G(x_i − x_j) = (3/2)G(0) + G(3, 0) + G(0, 3) + G(3, 3)`: three self-energies and one exchange per pair. The program gives `W = 0.70984549` both ways. The energy of many static sources is a sum of pair potentials, with no three-body term, because `W` is exactly bilinear in a free theory.

</details>

### 1.3.3 Where It Fails: The Minkowski Integral Oscillates

The formulas of this sub chapter treat the Minkowski exponent as if it were a convergent Gaussian. It is not, and seeing exactly how it fails explains why every later chapter works in Euclidean signature.

#### One Mode, Truncated

Each mode of the free field contributes an integral `∫dx e^{iax²/2}`; take `a = 1`. The integrand has modulus 1 everywhere, so the integral is not absolutely convergent. It converges only conditionally, because the phase turns ever faster and neighbouring half-periods cancel. Truncated at `±L`,

    I(L) = ∫_{−L}^{L} e^{ix²/2} dx → √(2π) e^{iπ/4}     (L → ∞),

the Fresnel integral of the advanced quantum mechanics book, §8.1.1. The module's `fresnel_truncated(L, eps)` evaluates `I(L)` through the complex error function, `√(2π/α) erf(L√(α/2))` with `α = ε − i`.

**Example 1.19** (One Minkowski mode, truncated). The program evaluates `I(L)` for `L = 5, 10, 20`, checks each value against SciPy's Fresnel integrals `2√π(C + iS)` at `L/√π`, and compares the distance from the limit with `2/L`:

```text
--- Example 1.19: One Minkowski mode, truncated
I(L) = int_{-L}^{L} exp(i x^2/2) dx;  I(inf) = sqrt(2 pi) e^(i pi/4) = 1.772454 + 1.772454i
     L    I(L)                    |I - I(inf)|   2/L       int |integrand|
     5    1.730432 + 1.376194i    0.39848      0.40000   10
    10    1.718068 + 1.580042i    0.19995      0.20000   20
    20    1.685004 + 1.723954i    0.10000      0.10000   40
```

Doubling `L` halves the error and doubles the integral of the modulus. In the complex plane, `I(L)` spirals around its limit, the Cornu spiral of optics, and the spiral closes only as `2/L`. Compare Example 1.6, where the Euclidean integral was exact to `10⁻¹⁶` once the grid covered the Gaussian. Here the value is the limit of a cancellation between ever larger contributions, and a product of infinitely many such modes defines nothing (Exercise 1.22). With every route weighted by a pure phase, the sum over routes is a delicate interference pattern that cannot be summed by brute force.

#### Damping the Mode, or Rotating the Contour

There are two rescues, and they are the same rescue. The first is the Feynman `iε`: give each mode a damping, `e^{(i − ε)x²/2}`, and the integral converges absolutely to `√(2π/(ε − i))`. The price is that the value depends on `ε`, so the limit `ε → 0` must be taken at the end of the calculation, as in every Feynman integral.

The second is to rotate the contour. The integrand `e^{ix²/2}` is analytic, so by Cauchy's theorem the integral along the real axis equals the integral along the ray `x = e^{iπ/4}y`, provided the arcs at infinity that join them contribute nothing (they do not, in the sector between the two rays, because there `Re(ix²) < 0`). On the ray, `ix²/2 = i·i·y²/2 = −y²/2`, and

    ∫dx e^{ix²/2} = e^{iπ/4} ∫dy e^{−y²/2} = √(2π) e^{iπ/4}.

The oscillating Gaussian has become a decaying one. Done to the time coordinate of the field, `t = e^{−iθ}τ` with `θ` turned from 0 to `π/2`, the same rotation turns `iS` into `−S_E` for every mode at once. That is the Wick rotation, and it is the passage to Euclidean field theory of Chapter 2. The `iε` is the first infinitesimal step of the same rotation: `e^{(i − ε)x²/2}` is `e^{iax²/2}` with `a` turned slightly off the real axis.

**Example 1.20** (Damping the mode, or rotating the contour). The program evaluates the damped integral with `ε = 0.01` at `L = 1000`, measures how far its limit lies from the undamped value, and evaluates the rotated contour by the trapezoid rule:

```text
--- Example 1.20: Damping the mode, or rotating the contour
epsilon = 0.01: I(1000) = 1.781249 + 1.763526i;  sqrt(2 pi/(epsilon - i)) = 1.781249 + 1.763526i
  |I_eps(inf) - I(inf)| = 0.012533;  first order (eps/2) sqrt(2 pi) = 0.012533
  rotated contour x = e^(i pi/4) y: e^(i pi/4) int exp(-y^2/2) dy = 1.772454 + 1.772454i
```

With damping, `L = 1000` reaches the limit `√(2π/(ε − i))` to `10⁻¹²`; the tail is suppressed by `e^{−εL²/2}`. The limit is off from the true value by `(ε/2)√(2π)` to first order, since `(ε − i)^{−1/2} = e^{iπ/4}(1 + iε)^{−1/2} ≈ e^{iπ/4}(1 − iε/2)`. The rotated contour gives the exact value from an ordinary, rapidly convergent Gaussian. After the Wick rotation of Chapter 2, every integral in this book is a real, damped one.

#### Exercises

**Exercise 1.21.** Integrate the tail `∫_L^∞ e^{ix²/2}dx` by parts to show that `|I(L) − I(∞)| ≈ 2/L`, and compare with the program at `L = 20`.

<details><summary>Answer</summary>

Write `e^{ix²/2} = (1/(ix)) d/dx e^{ix²/2}`. Then `∫_L^∞ e^{ix²/2}dx = [e^{ix²/2}/(ix)]_L^∞ + ∫_L^∞ e^{ix²/2}/(ix²)dx = i e^{iL²/2}/L + O(L⁻³)`, whose modulus is `1/L`. The integrand is even, so there are two equal tails, and `|I(L) − I(∞)| ≈ 2/L`. The program gives `(L/2)|I(L) − I(∞)| = 0.99998` at `L = 20`.

</details>

**Exercise 1.22.** A field with 100 modes, each truncated at `L = 20`, gives a product of 100 factors `I(L)`. Estimate the relative error of the product, and compare with the program.

<details><summary>Answer</summary>

Each factor has a relative error of size `0.1/√(2π) = 0.04`, with a phase that turns with `L²/2`. A hundred such errors compound to a relative error of order 1: the program finds `|Π I(L)/I(∞) − 1| = 0.99`. A real field has infinitely many modes, so truncation is hopeless; only a damping or a rotation, applied to every mode, makes sense of the product.

</details>

**Exercise 1.23.** Why is the contour rotated to `x = e^{+iπ/4}y` and not to `x = e^{−iπ/4}y`? What would the second choice give?

<details><summary>Answer</summary>

On `x = e^{iθ}y` the exponent is `ie^{2iθ}y²/2`, whose real part is `−sin(2θ)y²/2`. It decays for `0 < θ < π/2`, so the rotation from the real axis to `θ = π/4` passes only through sectors where the arcs at infinity vanish. For `θ = −π/4` the exponent is `+y²/2`, and the sector swept, `−π/4 < θ < 0`, is one where the integrand grows; the rotation is not allowed. The direction of the allowed rotation is fixed by the sign of `i` in `e^{iS}`, and it is the same direction as the Feynman `+iε`.

</details>
