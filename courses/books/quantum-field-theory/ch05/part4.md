
## 5.4 Zero-Dimensional Field Theory and the Asymptotic Series

Everything so far has been about computing the terms of a series. This sub chapter asks whether the series converges. In four dimensions the question is hard, because every term needs integrals and renormalization. Shrinking spacetime to a single point removes all of that and keeps the combinatorics, which is where the answer lies. The exact answer is then one ordinary integral, and the perturbation series can be compared with it to any order.

### 5.4.1 A Field Theory on a Point

This section defines the zero-dimensional φ⁴ theory, computes its series exactly, and shows that the coefficients are sums over Feynman diagrams.

#### The Integral and Its Series

With no space and no time, the field is one real number `x`, the action is `x²/2 + λx⁴/4!`, and the "path integral" is an ordinary integral, normalized to 1 at `λ = 0`:

    Z(λ) = ∫dx e^{−x²/2 − λx⁴/4!} / √(2π).

It plays the role of the denominator `⟨0|T exp(−i∫ℋ_I)|0⟩`: the sum of all vacuum diagrams. The free theory is the Gaussian, with propagator `⟨x²⟩₀ = 1`. Expand the interaction and integrate term by term with the Gaussian moments of [§5.2.3](#523-counting-contractions):

    Z = Σ_n (1/n!)(−λ/4!)ⁿ ⟨x^{4n}⟩₀ = Σ_n c_nλⁿ,     c_n = (−1)ⁿ (4n − 1)!! / (4!ⁿ n!).

The module's `phi4_zero_dim_coefficient(n)` returns `c_n` as an exact fraction:

```python
def phi4_zero_dim_coefficient(n):
    n = int(n)
    double_fact = 1
    for k in range(4 * n - 1, 0, -2):
        double_fact *= k
    return Fraction((-1) ** n * double_fact, 24**n * math.factorial(n))
```

Look at the step "integrate term by term" with suspicion. The exponential series `e^{−u} = Σ(−u)ⁿ/n!` converges for every `u`, so for each fixed `x` the expansion is fine. But the `n`-th moment `⟨x^{4n}⟩₀` is dominated by `x` near `2√n`, which moves out as `n` grows, into the region where `λx⁴/4!` is not small and the truncated exponential is a poor approximation. Exchanging the sum and the integral is not allowed, and this is where the trouble of Section 5.4.2 enters.

**Example 5.23** (The coefficients from Gaussian moments). The program computes the moments `⟨x^{4n}⟩₀` by quadrature and compares `(−1)ⁿ⟨x^{4n}⟩₀/(4!ⁿn!)` with the exact fractions:

```text
--- Example 5.23: The coefficients from Gaussian moments
zero-dimensional phi^4: Z(lam) = int dx exp(-x^2/2 - lam x^4/4!)/sqrt(2 pi) = sum c_n lam^n
  c_0..c_3 = 1, -1/8, 35/384, -385/3072
  c_1 = -0.1250000000;  (-1)^n <x^4>/(4!^n n!) with the moment by quadrature: -0.1250000000
  c_2 = +0.0911458333;  (-1)^n <x^8>/(4!^n n!) with the moment by quadrature: +0.0911458333
  c_3 = -0.1253255208;  (-1)^n <x^12>/(4!^n n!) with the moment by quadrature: -0.1253255208
```

Already `|c₃| > |c₂|`. The coefficients shrink at first, because of the `4!ⁿn!` in the denominator, but the double factorial in the numerator grows faster.

#### The Coefficients Count Diagrams

In zero dimensions the Feynman rules are as simple as they can be. There are no positions to integrate over, every propagator is 1, and every vertex contributes `−λ` (the imaginary-time vertex, since the weight `e^{−λx⁴/4!}` is real). A diagram at order `n` is worth `(−λ)ⁿ/S`, and so

    c_n = (−1)ⁿ Σ_{n-vertex vacuum diagrams} 1/S.

The coefficient of `λⁿ` *is* the number of vacuum diagrams at order `n`, each weighted by its inverse symmetry factor. The zero-dimensional theory is a machine for counting Feynman diagrams.

**Example 5.24** (The coefficients count diagrams). For `n = 1, 2, 3` the program sums the weights of all vacuum diagrams found by `phi4_wick_diagrams(n, 0)` and compares with `|c_n|`, then lists the seven diagrams at third order:

```text
--- Example 5.24: The coefficients count diagrams
  n = 1: 1 vacuum diagrams (1 connected), sum of 1/S = 1/8, |c_1| = 1/8
  n = 2: 3 vacuum diagrams (2 connected), sum of 1/S = 35/384, |c_2| = 35/384
  n = 3: 7 vacuum diagrams (4 connected), sum of 1/S = 385/3072, |c_3| = 385/3072
  the n = 3 diagrams:
    1/S =  1/24  connected     v0-v0 v0-v1 v0-v2 v1-v2 v1-v2 v1-v2
    1/S =  1/32  connected     v0-v0 v0-v1 v0-v1 v1-v2 v1-v2 v2-v2
    1/S =  1/48  connected     v0-v0 v0-v1 v0-v2 v1-v1 v1-v2 v2-v2
    1/S =  1/48  connected     v0-v1 v0-v1 v0-v2 v0-v2 v1-v2 v1-v2
    1/S = 1/128  disconnected  v0-v0 v0-v0 v1-v1 v1-v2 v1-v2 v2-v2
    1/S = 1/384  disconnected  v0-v0 v0-v0 v1-v2 v1-v2 v1-v2 v1-v2
    1/S = 1/3072  disconnected  v0-v0 v0-v0 v1-v1 v1-v1 v2-v2 v2-v2
```

The sums match exactly. The third-order list contains the four connected bubbles of Exercise 5.24 and three disconnected collections built from smaller bubbles. The notebook draws them all.

#### The Exact Integral

The integral has a closed form. With `u = x²` it becomes `∫₀^∞ u^{−1/2}e^{−au² − bu}du` with `a = λ/24` and `b = ½`. Complete the square, `au² + bu = a(u + b/2a)² − b²/4a`, and substitute `u + b/2a = (b/2a)cosh t`. The exponent becomes `−(b²/8a)(cosh 2t − 1)`, the measure collapses to a multiple of `cosh(t/2)dt`, and the integral representation `K_ν(z) = ∫₀^∞ e^{−z cosh s}cosh(νs)ds` of the modified Bessel function appears with `ν = ¼` and `z = b²/(8a) = 3/(4λ)`:

    Z(λ) = ½ √(12/λ) e^{3/(4λ)} K_{1/4}(3/(4λ)) / √(2π).

The module evaluates `Z` both ways: `phi4_zero_dim_partition` by adaptive quadrature and `phi4_zero_dim_partition_bessel` with the closed form, using SciPy's exponentially scaled `kve` so that `e^{3/(4λ)}K_{1/4}(3/(4λ))` is computed without overflow at small `λ`.

**Example 5.25** (The exact integral). The program compares the two at a weak and a strong coupling, and checks the closed form once more with the unscaled Bessel function:

```text
--- Example 5.25: The exact integral
Z(0.1) = 0.9883063981 (quadrature), 0.9883063981 (Bessel K_1/4)
Z(1.0) = 0.9189189059 (quadrature), 0.9189189059 (Bessel K_1/4)
```

Both agree to `10⁻¹²`. Nothing about `Z` is strange: it is a smooth, positive, slowly decreasing function, `0.988` at `λ = 0.1` and `0.919` at `λ = 1`. Whatever goes wrong with the series will not be the fault of the function it tries to represent, at least not for `λ > 0`.

#### Exercises

**Exercise 5.27.** Compute `c₄` as an exact fraction.

<details><summary>Answer</summary>

`c₄ = 15!!/(24⁴·4!) = 2027025/7962624 = 25025/98304 ≈ 0.254567`. It is larger than `|c₃| = 0.1253`, and it equals the sum of `1/S` over all four-vertex vacuum diagrams.

</details>

**Exercise 5.28.** Carry out the substitution of the last topic in detail and derive the closed form of `Z(λ)`.

<details><summary>Answer</summary>

With `u = (b/a)sinh²(t/2)`, `du = (b/2a)sinh t dt` and `u^{−1/2} = √(a/b)/sinh(t/2)`, so `u^{−1/2}du = √(b/a)cosh(t/2)dt`, and `au² + bu = (b²/4a)sinh²t = (b²/8a)(cosh 2t − 1)`. Then `∫₀^∞e^{−ax⁴−bx²}dx = ½∫₀^∞u^{−1/2}e^{−au²−bu}du = ½√(b/a)e^{z}∫₀^∞cosh(t/2)e^{−z cosh 2t}dt` with `z = b²/8a`, and `s = 2t` turns the last integral into `½K_{1/4}(z)`. So `∫₀^∞ = ¼√(b/a)e^zK_{1/4}(z)`. Doubling for the whole line, with `b/a = 12/λ` and `z = 3/(4λ)`, and dividing by `√(2π)` gives the formula.

</details>

### 5.4.2 Factorial Growth and Dyson's Argument

This section measures how fast the coefficients grow, concludes that the series converges for no `λ ≠ 0`, and gives Dyson's physical reason why it could not have converged.

#### Stirling and the Ratio Test

Write the double factorial as `(4n − 1)!! = (4n)!/(2^{2n}(2n)!)` and apply Stirling's formula `k! ≈ √(2πk)kᵏe^{−k}` to `(4n)!` and `(2n)!`:

    (4n)!/(2n)! ≈ √2 · 2^{6n} n^{2n} e^{−2n},   so   (4n − 1)!! ≈ √2 · 2^{4n} n^{2n} e^{−2n}.

Dividing by `24ⁿn!` and using Stirling once more for one factor of `nⁿe^{−n}`,

    |c_n| ≈ (2/3)ⁿ n! / (√2 π n).

The ratio of successive coefficients is exact and simple: `|c_n/c_{n−1}| = (4n − 1)(4n − 3)/(24n)`, which grows like `2n/3`. In a convergent power series this ratio tends to a constant, the inverse of the radius of convergence. Here it grows without bound, so for any `λ ≠ 0` the terms eventually grow: the radius of convergence is zero.

**Example 5.26** (Factorial growth). The program compares `|c_n|` with the Stirling estimate and prints the ratios:

```text
--- Example 5.26: Factorial growth
   n   |c_n|            (2/3)^n n!/(sqrt2 pi n)   ratio   |c_n/c_(n-1)|   2n/3
   5   6.852108e-01     7.113610e-01              0.9632     2.6917        3.333
  10   1.390097e+03     1.416399e+03              0.9814     6.0125        6.667
  20   8.157055e+12     8.233881e+12              0.9907    12.6729       13.333
  30   1.031388e+25     1.037854e+25              0.9938    19.3375       20.000
```

By `n = 30` the coefficient is `10²⁵`. The estimate approaches the exact values like `1 − 3/(16n)`, the first correction to Stirling's formula, and the successive ratios, `2n/3 − 2/3 + 1/(8n)` exactly, run just below `2n/3`. The anharmonic oscillator of the quantum mechanics book, §11.2.2, showed the same disease with ratios near `3k`: Bender and Wu (1969) found the factorial growth there, and the zero-dimensional integral is its caricature with all dynamics removed. What grows is the *number of diagrams*. Each diagram in zero dimensions is worth about 1, so the coefficients count them, and the count grows like `n!`. In real field theories the diagrams are also roughly factorial in number, and nothing in a generic theory makes them cancel.

#### Dyson's Argument

Why must the series diverge? Dyson (1952) gave the reason, originally for quantum electrodynamics, without computing anything. If `Σc_nλⁿ` converged in a disc `|λ| < R`, then `Z` would be analytic there, including at small *negative* `λ`. But at `λ < 0` the integrand `e^{−x²/2 + |λ|x⁴/4!}` grows without bound at large `x`, and the integral does not exist. The theory with negative coupling has no ground state: its potential is a well with a lip, and beyond the lip it falls forever. Since `Z` cannot be continued to `λ < 0`, it cannot be analytic at `λ = 0`, and no disc of convergence exists. In QED the same holds with `e² → −e²`: if like charges attracted, the vacuum would lower its energy without limit by creating ever more pairs of particles and antiparticles and separating them into clusters of like charge.

**Example 5.27** (Negative coupling: the integral runs away). At `λ = −0.1` the potential `x²/2 − |λ|x⁴/24` has the top of its barrier, and the integrand its minimum, at `x = √(6/|λ|)`. The program integrates out to growing limits, and compares the integral inside the barrier with the series at `λ = −0.1` summed to its smallest term:

```text
--- Example 5.27: Negative coupling: the integral runs away
lam = -0.1: exponent -x^2/2 + |lam| x^4/24 has its minimum at x = sqrt(6/|lam|) = 7.7460
  integrand there = 3.0590e-07 = exp(-3/(2|lam|)) = 3.0590e-07
  int from -6.000 to 6.000, / sqrt(2 pi) = 1.0135720676e+00
  int from -7.746 to 7.746, / sqrt(2 pi) = 1.0135733939e+00
  int from -10.000 to 10.000, / sqrt(2 pi) = 1.0136058556e+00
  int from -12.000 to 12.000, / sqrt(2 pi) = 8.7190966262e+04
  int from -14.000 to 14.000, / sqrt(2 pi) = 2.2882134585e+25
  series at lam = -0.1 summed to its smallest term, S_14 = 1.0135733800e+00; difference from the inner integral +1.4e-08
```

Inside the barrier the integral settles near 1.01357, as if nothing were wrong; past it, it explodes, to `10²⁵` by `x = 14`. The perturbation series knows only the inside: summed to its smallest term it agrees with the integral up to the barrier to `1.4×10⁻⁸`, within the smallest term `4.4×10⁻⁸`. The height of the barrier sets the scale of what the series cannot see. At the top of the barrier the integrand is `e^{−3/(2|λ|)}`, the factor that suppresses tunnelling through the lip. The same factor, at `λ = +0.1`, is the size of the smallest term of the series in Section 5.4.3. Analogy: a ball resting in a cup with a low lip seems stable to anyone who looks only at small oscillations, which is all perturbation theory does; the lip, and the fall beyond it, are invisible to every finite order.

#### Exercises

**Exercise 5.29.** Use the large-order estimate to predict `|c₁₀|`, and compare it with the exact value.

<details><summary>Answer</summary>

`(2/3)¹⁰·10!/(√2·π·10) = 1416`, against the exact `|c₁₀| = 1390`. The 2 % gap is the `O(1/n)` correction to Stirling, `3/(16·10) = 1.9 %`.

</details>

**Exercise 5.30.** Derive the exact ratio `c_n/c_{n−1} = −(4n − 1)(4n − 3)/(24n)` from the formula for `c_n`.

<details><summary>Answer</summary>

`(4n − 1)!!/(4n − 5)!! = (4n − 1)(4n − 3)`, `24ⁿ/24^{n−1} = 24`, `n!/(n − 1)! = n`, and the sign alternates. At large `n` the ratio is `16n²/(24n) = 2n/3`.

</details>

**Exercise 5.31.** Apply Dyson's argument to the convergent series `√(1 + λ) = Σ binom(½, n)λⁿ`. What is its radius of convergence, and what "physics" sets it?

<details><summary>Answer</summary>

Radius 1. The function is analytic for `|λ| < 1` and has a branch point at `λ = −1`, where the argument of the square root vanishes. As in the stiffened-spring example of the quantum mechanics book, §11.2.2, the function changes character only at a finite negative `λ`, so the series converges up to there. For `Z(λ)` the change of character happens at `λ = 0⁻`.

</details>

### 5.4.3 Optimal Truncation and What Perturbation Theory Cannot See

A divergent series can still be useful. Its partial sums approach the exact answer for a while before they run away. This section measures how close they get, explains the limit, and shows where the series stops being useful at all.

#### Better, Then Worse

The series is *asymptotic*: at fixed order `N`, the error of the partial sum `S_N = Σ_{n≤N}c_nλⁿ` vanishes faster than `λ^N` as `λ → 0`. That is a different promise from convergence, which says that at fixed `λ` the error vanishes as `N → ∞`. An asymptotic series keeps the first promise and breaks the second. The module's `phi4_zero_dim_partial_sums(lam, n_max)` returns all the `S_N`.

**Example 5.28** (Better, then worse). At `λ = 0.1` the program compares the partial sums with the exact `Z`:

```text
--- Example 5.28: Better, then worse
partial sums at lam = 0.1: |S_N - Z|
  N =  1: 8.06e-04
  N =  2: 1.05e-04
  N =  5: 1.66e-06
  N = 10: 5.44e-08
  N = 15: 2.18e-08
  N = 20: 4.61e-08
  N = 25: 3.40e-07
  N = 30: 6.83e-06
```

The error falls for 15 orders to `2×10⁻⁸`, and then climbs; by `N = 30` it is back to `7×10⁻⁶`, and it grows without limit after that. The notebook plots these errors on a logarithmic scale for several couplings: each curve is a V whose bottom lies deeper and further right for smaller `λ`, and never at zero. A navigator correcting a dead-reckoning fix for wind, current and compass error improves it with each correction at first, but piles of ever smaller and less certain corrections eventually make it worse. Knowing when to stop is the skill.

#### The Smallest Term

The terms `|c_n|λⁿ ≈ (2λ/3)ⁿn!/(√2πn)` shrink as long as the ratio of successive terms, `2nλ/3`, is below 1, and grow once it is above. The smallest term is near

    n* ≈ 3/(2λ).

At `n*`, `(2λ/3)^{n*} = n*^{−n*}`, and Stirling gives `n*^{−n*}n*! ≈ √(2πn*)e^{−n*}`, so the smallest term is

    |c_{n*}|λ^{n*} ≈ e^{−n*}/√(πn*) = e^{−3/(2λ)}/√(πn*).

*Optimal truncation* stops the sum near the smallest term, and its error is of that size. The module's `phi4_optimal_truncation(lam)` finds `n*` by searching the terms, and returns it with the smallest term and the partial sum `S_{n*−1}` that stops just before it.

**Example 5.29** (The smallest term). At `λ = 0.1`, `3/(2λ) = 15`:

```text
--- Example 5.29: The smallest term
smallest term at n* = 15: 4.425e-08; large-order estimate e^(-3/(2 lam))/sqrt(pi n*) = 4.456e-08
  ratio 0.9931;  neighbours: n = 14: 4.737e-08, n = 16: 4.429e-08
best partial sum S_(n*-1) = S_14: error 2.25e-08;  S_15: error 2.18e-08
```

The search finds `n* = 15`, and the smallest term is within 0.7 % of the large-order estimate. The bottom of the V is flat: the terms at 14, 15 and 16 differ by less than 10 %, and the partial sums on either side of the smallest term are both good to `2.2×10⁻⁸`, about half of it. That is no accident. Taylor's theorem with remainder shows that the partial sums of `e^{−u}` for `u ≥ 0` lie alternately above and below `e^{−u}`, and integrating against the positive Gaussian weight carries this over to `Z`: the partial sums bracket the exact value, so each error is smaller than the next term (Exercise 5.34).

The limit is not a numerical problem. The coefficients are exact fractions and the arithmetic could be carried to any precision; the error would still bottom out at `e^{−3/(2λ)}`. That factor is the barrier factor of Example 5.27. Quantities of the form `e^{−c/λ}` have a Taylor series at `λ = 0` whose every coefficient is zero, so no finite order of perturbation theory can see them. They are *non-perturbative*, and in field theory they come from tunnelling and from field configurations, instantons, that are invisible near `φ = 0`. A second course in quantum field theory meets them. In zero dimensions the series can even be resummed, by Borel's method, into the exact `Z` for `λ > 0`; in realistic theories that is rarely possible.

#### Strong Coupling

The best accuracy, `e^{−3/(2λ)}`, is spectacular at weak coupling and worthless at strong coupling.

**Example 5.30** (Strong coupling). The program finds the optimal order, the smallest term and the best partial sum for five couplings:

```text
--- Example 5.30: Strong coupling
  lam    Z(lam)        n*   smallest term   best |S_N - Z|   at N   relative
  0.05   0.99396361   30   9.606e-15       4.441e-15        29    4.5e-15
  0.10   0.98830640   15   4.425e-08       2.177e-08        15    2.2e-08
  0.20   0.97791537    8   1.107e-04       5.521e-05         7    5.6e-05
  0.50   0.95192637    3   1.567e-02       7.306e-03         3    7.7e-03
  1.00   0.91891891    2   9.115e-02       4.392e-02         1    4.8e-02
at lam = 1: S_1 = 1 - 1/8 = 0.875, Z = 0.9189, error 0.0439 = 4.8% of Z
```

Halving `λ` from 0.1 to 0.05 doubles `n*` and improves the best accuracy from `10⁻⁸` to `10⁻¹⁴`, at the level of double-precision rounding. At `λ = 1`, where `Z = 0.919` is a perfectly ordinary number, the smallest term is already the second, and the best the series can do is its first-order term, off by 0.044, or 4.8 %. No amount of work at higher orders helps. The lesson for field theory is the one Dyson drew: perturbation theory in QED, with its tiny `α ≈ 1/137`, is good to an accuracy far beyond any experiment, because the trouble begins only at orders of roughly `1/α`; in a theory with a coupling of order one, such as the strong interaction at low energy, the same series is a qualitative guide at best. The diagrams of this chapter are the right tool exactly as long as the coupling is weak.

#### Exercises

**Exercise 5.32.** Predict `n*`, the smallest term and the best accuracy of the series at `λ = 0.2`, and check with `phi4_optimal_truncation(0.2)`.

<details><summary>Answer</summary>

`n* ≈ 3/(2·0.2) = 7.5`, so 7 or 8; the estimate of the smallest term is `e^{−7.5}/√(8π) = 1.10×10⁻⁴`, and the best partial sum should be good to about half of it. The module finds `n* = 8`, a smallest term of `1.107×10⁻⁴`, and an error of `5.5×10⁻⁵` for `S₇`.

</details>

**Exercise 5.33.** What does optimal truncation give at `λ = 2`?

<details><summary>Answer</summary>

`3/(2λ) = 0.75`: the first correction term, `λ/8 = 0.25`, is already the smallest, so `n* = 1` and the best partial sum is `S₀ = 1`. With `Z(2) = 0.8722` its error is `0.128`, or 15 %. Perturbation theory says only that `Z` is "about 1".

</details>

**Exercise 5.34.** Show that for `λ > 0` the partial sums alternate around `Z`, `S_N ≥ Z` for even `N` and `S_N ≤ Z` for odd `N`, and conclude that `|S_N − Z| ≤ |c_{N+1}|λ^{N+1}`.

<details><summary>Answer</summary>

For `u ≥ 0`, Taylor's theorem with the Lagrange remainder gives `e^{−u} − Σ_{k≤N}(−u)ᵏ/k! = (−1)^{N+1}e^{−ξ}u^{N+1}/(N + 1)!` for some `0 ≤ ξ ≤ u`, whose sign is `(−1)^{N+1}` and whose size is at most `u^{N+1}/(N + 1)!`. Set `u = λx⁴/4!` and integrate against `e^{−x²/2}/√(2π) > 0`: `Z − S_N` has the sign `(−1)^{N+1}` and size at most the integral of `u^{N+1}/(N + 1)!`, which is `|c_{N+1}|λ^{N+1}`. The program confirms the alternation for `N ≤ 30` at `λ = 0.1`.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. D. Schwartz, *Quantum Field Theory and the Standard Model*, Cambridge University Press, 2014.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton University Press, 2010.
- S. Weinberg, *The Quantum Theory of Fields*, Vol. I, Cambridge University Press, 1995.
- G. C. Wick, *The evaluation of the collision matrix*, Physical Review, 1950.
- M. Gell-Mann and F. Low, *Bound states in quantum field theory*, Physical Review, 1951.
- F. J. Dyson, *Divergence of perturbation theory in quantum electrodynamics*, Physical Review, 1952.
- C. M. Bender and T. T. Wu, *Anharmonic oscillator*, Physical Review, 1969.
