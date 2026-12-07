
## 1.2 Gaussian Integrals in N Dimensions

Every exact result of this chapter, and every Feynman rule of Chapter 3, is one integral:

    ∫ dᴺx exp(−½ xᵀAx + Jᵀx) = (2π)^{N/2} (det A)^{−1/2} exp(½ JᵀA⁻¹J),

for a real symmetric, positive definite `N × N` matrix `A` and a real vector `J`. This sub chapter proves it and extracts its moments. The `x_i` stand for the values of a field at the sites of a lattice, `A` for the kinetic operator and `J` for the source, but nothing in the mathematics depends on that reading.

### 1.2.1 One Variable, Then Many

The proof has three steps: complete the square, rotate to the eigenbasis of `A`, and multiply one-dimensional integrals.

#### Completing the Square

For one variable and `a > 0`, write the exponent as a perfect square plus a remainder,

    −½ax² + Jx = −½a(x − J/a)² + J²/(2a).

Shift the integration variable to `y = x − J/a`; the range is still the whole real line, so

    ∫ dx e^{−½ax² + Jx} = e^{J²/(2a)} ∫ dy e^{−½ay²} = √(2π/a) e^{J²/(2a)}.

The last integral is the square root of `∫∫dy dy′ e^{−½a(y² + y′²)}`, which in polar coordinates is `2π/a`. Two features carry over to `N` dimensions unchanged. The source only *shifts* the Gaussian, to centre `J/a`, and multiplies it by `e^{J²/(2a)}`. And the width of the Gaussian, `1/√a`, appears as the prefactor: a stiff variable (large `a`) fluctuates little and contributes a small factor.

**Example 1.6** (One variable: completing the square). The module's `gaussian_integral_grid` evaluates the integral by brute force, summing the integrand at equally spaced points of `[−10, 10]` with weight `h`. For `a = 2` and `J = 0.6` the program compares it with the closed form, and then coarsens the grid:

```text
--- Example 1.6: One variable: completing the square
a = 2.0, J = 0.6: sqrt(2 pi/a) e^(J^2/2a) = 1.93937342, grid of 61 points = 1.93937342
  points   h       relative error   aliasing estimate 2 e^(-2 pi^2/(a h^2)) cos(2 pi (J/a)/h)
    11   2.000   +9.966e-02       +9.966e-02
    21   1.000   -3.197e-05       -3.197e-05
    31   0.667   -4.315e-10       -4.315e-10
```

With 61 points the sum is exact to all digits shown, and the table explains why. For a smooth function that decays at both ends, the error of the equal-weight sum is pure *aliasing*: by the Poisson summation formula, the sum equals the integral plus the Fourier transform of the integrand at the frequencies `2πk/h`, `k = ±1, ±2, …`. For a Gaussian that transform is a Gaussian, `e^{−2π²k²/(ah²)}`, with a phase set by the centre `J/a`. The prediction matches the measured error to all four digits, and it falls faster than any power of `h`.

#### Rotating to the Eigenbasis

For `N` variables the square is completed in the same way. Let `x* = A⁻¹J`. Then

    −½xᵀAx + Jᵀx = −½(x − x*)ᵀA(x − x*) + ½JᵀA⁻¹J,

which you can check by expanding the right side and using `Aᵀ = A`. Shift to `y = x − x*`. The remaining integral `∫dᴺy e^{−½yᵀAy}` decouples in the eigenbasis of `A`. A real symmetric matrix has real eigenvalues `λ_i` and an orthogonal matrix of eigenvectors `O`, with `A = OᵀΛO`. In the rotated variables `z = Oy` the quadratic form is `Σ_i λ_i z_i²`, and a rotation has Jacobian 1. So

    ∫dᴺy e^{−½yᵀAy} = Π_i ∫dz_i e^{−½λ_i z_i²} = Π_i √(2π/λ_i) = (2π)^{N/2} (det A)^{−1/2}.

Positive definiteness, `λ_i > 0` for all `i`, is exactly what makes each factor converge. A negative eigenvalue, such as a mass term with the wrong sign produces, makes the integral diverge, and Chapter 8 expands around the true minima instead. A zero eigenvalue, such as the constant mode of a massless field on a periodic lattice, makes it infinite and leaves `A` without an inverse; gauge fields (Chapter 9) and instantons (Chapter 11) have such zero modes, and they must be separated out before the Gaussian formula applies. The picture is a ball shaken in an `N`-dimensional valley: along each principal axis the valley has its own stiffness `λ_i`, the fluctuation along that axis has variance `1/λ_i`, and `(det A)^{−1/2}` is the product of the widths, the volume the fluctuations explore.

**Example 1.7** (Three variables: the course's worked example). For

    A = [[2, 0.5, 0], [0.5, 1.5, 0.3], [0, 0.3, 1]],     J = (0.3, −0.2, 0.5),

the program evaluates the integral three ways: the product of the one-dimensional factors `√(2π/λ_i)` over the eigenvalues, the module's closed form `gaussian_integral_closed`, and the grid sum `gaussian_integral_grid` on `61³` points:

```text
--- Example 1.7: Three variables: the course's worked example
A = [[2, 0.5, 0], [0.5, 1.5, 0.3], [0, 0.3, 1]], J = (0.3, -0.2, 0.5)
  eigenvalues of A: 0.81168781, 1.35972886, 2.32858333
  det A = 2.570000, J.A^-1.J = 0.43556420
  product of sqrt(2 pi/lambda_i) times exp(J.A^-1.J/2) = 12.21475627
  closed form (2 pi)^(3/2) det(A)^(-1/2) exp(J.A^-1.J/2) = 12.21475627
  equal-weight sum, 61^3 points on [-10, 10]^3          = 12.21475627
```

The determinant by cofactors is `2(1.5 − 0.09) − 0.5(0.5) = 2.57`, the product of the three eigenvalues. All three methods give `Z = 12.21475627`. The grid sum knows nothing about eigenvalues or determinants; it adds up 226 981 numbers. That it agrees to ten digits is the whole proof of the formula, done by a computer.

#### Only the Symmetric Part Counts

A quadratic form `xᵀBx` with a non-symmetric `B` is the same function as `xᵀSx` with the symmetric part `S = (B + Bᵀ)/2`, because the antisymmetric part `(B − Bᵀ)/2` gives `Σ_ij x_i x_j (b_ij − b_ji)/2 = 0`: each term cancels against its transpose. Ordinary numbers commute, so `x_i x_j = x_j x_i`, and an antisymmetric matrix is invisible to them. This technicality becomes the first visible difference between bosons and fermions in Section 1.4.2, where the variables anticommute and the antisymmetric part is no longer invisible.

**Example 1.8** (Only the symmetric part of A counts). For the non-symmetric `B = [[2, 1], [0, 1.5]]` the grid sum is compared with the closed form for its symmetric part:

```text
--- Example 1.8: Only the symmetric part of A counts
B = [[2, 1], [0, 1.5]] (not symmetric), J = (0.3, -0.2)
  grid sum with B                         = 3.98316453
  closed form with (B + B^T)/2 = [[2, 0.5], [0.5, 1.5]] = 3.98316453
  det B = 3.0000, det (B + B^T)/2 = 2.7500
```

The integral is `(2π)(det S)^{−1/2}e^{…}` with `det S = 2.75`, not `det B = 3`. A formula written with `det B` would be off by a factor `√(2.75/3) = 0.957`, about 4%. The module's `gaussian_integral_closed` refuses a non-symmetric matrix for this reason, with a `ValueError`; the grid sum accepts any matrix and silently symmetrizes it.

#### Exercises

**Exercise 1.7.** Evaluate `Z = ∫d²x exp(−½xᵀAx + Jᵀx)` for `A = [[2, 1], [1, 2]]` and `J = (1, 0)` in closed form, and check it with `gaussian_integral_grid`.

<details><summary>Answer</summary>

`A⁻¹ = (1/3)[[2, −1], [−1, 2]]`, so `JᵀA⁻¹J = 2/3`, and `det A = 3`. Then `Z = (2π/√3) e^{1/3} = 5.062722`. The grid on `[−12, 12]²` with 201 points per axis gives the same value.

</details>

**Exercise 1.8.** Without a computer, give `∫d³x exp(−½xᵀAx)` for `A = diag(1, 4, 9)`.

<details><summary>Answer</summary>

The variables decouple: `√(2π)·√(2π/4)·√(2π/9) = (2π)^{3/2}/6 = 2.62493499`. The determinant is `36`, and its square root `6` is the product of the widths `1, 1/2, 1/3` inverted.

</details>

**Exercise 1.9.** Show that `ln Z(J) = const + ½JᵀA⁻¹J` implies that the mean of `x` under the normalized weight is `A⁻¹J` and that the covariance does not depend on `J`.

<details><summary>Answer</summary>

`∂ ln Z/∂J_i = (A⁻¹J)_i = ⟨x_i⟩_J`, and `∂² ln Z/∂J_i∂J_j = (A⁻¹)_ij`, which is the covariance and has no `J` left in it. The source moves the Gaussian without changing its shape, as in one dimension.

</details>

### 1.2.2 Moments and Wick's Theorem

The value of `Z` is one number. The physics is in its moments, the averages `⟨x_i x_j …⟩` under the normalized weight `e^{−½xᵀAx}/Z(0)`, which on a lattice are the correlation functions of the field.

#### The Source as a Knob

Differentiating `Z(J)` with respect to `J_i` brings down a factor `x_i`, so

    ⟨x_{i₁} … x_{i_n}⟩ = (1/Z(0)) ∂ⁿZ/∂J_{i₁}…∂J_{i_n} |_{J=0}.

The source is a knob. Turn it at site `i` and the response of `Z` tells you about `x_i`; turn it at two sites and the joint response tells you how they move together. Since `Z(J)/Z(0) = exp(½JᵀA⁻¹J)` exactly, the two-point moment is

    ⟨x_i x_j⟩ = (A⁻¹)_ij ≡ G_ij.

The covariance of the Gaussian is the inverse of its matrix. A stiff direction, with a large eigenvalue of `A`, has a small variance; a soft one has a large variance. In field language: *the propagator is the inverse of the kinetic operator.* This one sentence is the free-field content of the path integral.

**Example 1.9** (The source is a knob: mean and covariance). The grid sum of Example 1.7, with the source switched on, also returns the mean `⟨x_i⟩` and the second moments `⟨x_i x_j⟩` of the normalized weight. The program compares the mean with `A⁻¹J` and the covariance with `A⁻¹`:

```text
--- Example 1.9: The source is a knob: mean and covariance
  <x_i> on the grid:  0.23268482  -0.33073930  0.59922179
  A^-1 J:             0.23268482  -0.33073930  0.59922179
  covariance <x_i x_j> - <x_i><x_j> on the grid, row by row:
    0.54863813  -0.19455253  0.05836576
    -0.19455253  0.77821012  -0.23346304
    0.05836576  -0.23346304  1.07003891
  A^-1, row by row:
    0.54863813  -0.19455253  0.05836576
    -0.19455253  0.77821012  -0.23346304
    0.05836576  -0.23346304  1.07003891
```

The agreement is better than `10⁻¹⁰` in every entry. The signs tell a story: `A₁₂ = 0.5 > 0` penalizes `x₁` and `x₂` having the same sign, so they are anticorrelated, `G₁₂ < 0`. Variables 1 and 3 are not coupled directly (`A₁₃ = 0`), yet `G₁₃ ≠ 0`. They are correlated *through* variable 2, as distant sites of a lattice field are correlated through the sites between them: the inverse of a sparse matrix is dense, and a local action produces correlations at a distance.

#### Pairings

Higher moments follow from differentiating `exp(½JᵀGJ)` more times. Each derivative either brings down a factor `(GJ)_i` from the exponent or differentiates a factor brought down earlier, producing a `G_ij`. At `J = 0` only terms in which every `J` has been differentiated away survive, which means every index has been paired with another by a `G`. So

    ⟨x_i x_j x_k x_l⟩ = G_ij G_kl + G_ik G_jl + G_il G_jk,

and in general a `2n`-point moment is the sum over all ways of splitting the indices into pairs, with a factor `G` for each pair. Odd moments vanish. This is Wick's theorem, with no operators, no normal ordering and no contractions; the quantum field theory book, §5.2.3, showed the one-variable version. Each pairing is a Feynman diagram of the free theory: a set of lines, each line a propagator.

**Example 1.10** (Four-point moments are sums over pairings). The module's `gaussian_moment_grid` computes `⟨Π x_i^{p_i}⟩` on the grid, and `wick_pairings(4)` lists the pairings of four labels. The program checks two moments of the matrix of Example 1.7:

```text
--- Example 1.10: Four-point moments are sums over pairings
  <x1^2 x2^2>   grid 0.50265712   G11 G22 + 2 G12^2     = 0.50265712
  <x1 x2 x3^2>  grid -0.23543127   G12 G33 + 2 G13 G23   = -0.23543127
  the pairings of four labels: [[(0, 1), (2, 3)], [(0, 2), (1, 3)], [(0, 3), (1, 2)]]
```

For `⟨x₁x₁x₂x₂⟩` the three pairings are `(11)(22)`, `(12)(12)` and `(12)(12)`, which gives `G₁₁G₂₂ + 2G₁₂²`. Repeated labels make some pairings equal, and the count of equal terms is the first appearance of the symmetry factors of Feynman diagrams.

#### Counting and the Connected Part

How many pairings are there? Field 1 can pair with any of the other `2n − 1`; then the first unpaired field can pair with any of the remaining `2n − 3`; and so on. The number is `(2n − 1)!! = (2n − 1)(2n − 3)⋯1`. The module's `wick_pairings(n)` enumerates them by exactly this recursion.

There is a second way to say Wick's theorem, through `ln Z`. Because `ln Z(J) = const + ½JᵀGJ` is exactly quadratic, all of its derivatives beyond the second vanish. These derivatives are the *cumulants*, or connected correlators, so a Gaussian has no connected correlations beyond the covariance. An interaction is precisely what produces a nonzero connected four-point function, the scattering of two particles.

**Example 1.11** (Counting pairings, and the connected part). The program counts the pairings for up to 12 fields and computes the moments of one variable with `a = 2`:

```text
--- Example 1.11: Counting pairings, and the connected part
  n    len(wick_pairings(n))   (n - 1)!!
   2                      1           1
   4                      3           3
   6                     15          15
   8                    105         105
  10                    945         945
  12                  10395       10395
  one variable, a = 2: <x^2> = 0.50000000, <x^4> = 0.75000000, <x^6> = 1.87500000
  connected four-point part <x^4> - 3<x^2>^2 = 0.00000000
```

For one variable every pairing gives the same `G = 1/a`, so `⟨x^{2n}⟩ = (2n − 1)!!/aⁿ`: `1/2`, `3/4` and `15/8`. The connected four-point function `⟨x⁴⟩ − 3⟨x²⟩²` vanishes, as it must. The factorial growth is a warning: in Chapter 3 the `n`-th order of perturbation theory brings `4n` fields from `n` vertices, of order `(4n − 1)!!` pairings, and the series in the coupling diverges.

#### Exercises

**Exercise 1.10.** Prove that a `2n`-point Gaussian moment has `(2n − 1)!!` Wick pairings, and count them for 8 fields.

<details><summary>Answer</summary>

Field 1 pairs with one of the `2n − 1` others, and the remaining `2n − 2` fields pair recursively: `P(2n) = (2n − 1)P(2n − 2)` with `P(2) = 1`, so `P(2n) = (2n − 1)(2n − 3)⋯1`. For 8 fields this is `7·5·3·1 = 105`, the number of lists `wick_pairings(8)` returns.

</details>

**Exercise 1.11.** For the matrix of Example 1.7, predict `⟨x₁⁴⟩` from Wick's theorem and check it with `gaussian_moment_grid(A, (4, 0, 0))`.

<details><summary>Answer</summary>

All three pairings of `x₁x₁x₁x₁` give `G₁₁²`, so `⟨x₁⁴⟩ = 3G₁₁² = 3(0.54863813)² = 0.90301140`, as the grid confirms. A single component of a multivariate Gaussian is a one-dimensional Gaussian with variance `G₁₁`.

</details>

**Exercise 1.12.** Write `⟨x₁²x₂²x₃²⟩` as a sum over the 15 pairings of the labels `(1, 2, 3, 1, 2, 3)`, group equal terms, and evaluate it for the matrix of Example 1.7.

<details><summary>Answer</summary>

Grouping gives `G₁₁G₂₂G₃₃ + 2G₁₁G₂₃² + 2G₂₂G₁₃² + 2G₃₃G₁₂² + 8G₁₂G₂₃G₁₃`, which has `1 + 2 + 2 + 2 + 8 = 15` terms. The program sums the 15 pairings directly and gets `0.62417991`, equal to the grid moment. The term with coefficient 8 is a closed triangle of propagators `1 → 2 → 3 → 1`; the others are a propagator loop at one site times a line between the other two, or three loops.

</details>
