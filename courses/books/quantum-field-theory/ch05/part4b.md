
## 5.4 Zero-Dimensional Field Theory and the Asymptotic Series

So far we have computed terms of a series. Does the series converge? In four dimensions every term needs integrals and renormalization; shrinking spacetime to a point removes all that and keeps the combinatorics, which is where the answer lies. The exact answer is then one ordinary integral, against which the series can be compared to any order.

### 5.4.1 A Field Theory on a Point

This section defines the zero-dimensional φ⁴ theory, computes its series and its exact value, and shows that the coefficients are sums over Feynman diagrams.

#### The Integral, Its Series and Its Exact Value

With no space and no time, the field is one real number `x`, the action is `x²/2 + λx⁴/4!`, and the "path integral", normalized to 1 at `λ = 0`, is

    Z(λ) = ∫dx e^{−x²/2 − λx⁴/4!} / √(2π).

It plays the role of the denominator `⟨0|T exp(−i∫ℋ_I)|0⟩`, the sum of all vacuum diagrams. Expanding the interaction and integrating term by term with the Gaussian moments of [§5.2.3](#523-counting-contractions),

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

Treat "integrate term by term" with suspicion. The series of `e^{−u}` converges for every `u`, but the moment `⟨x^{4n}⟩₀` is dominated by `x ≈ 2√n`, which moves out as `n` grows into the region where `λx⁴/4!` is not small. Exchanging sum and integral is not allowed, and that is where the trouble of [§5.4.2](#542-factorial-growth-and-dysons-argument) enters.

The integral itself has a closed form. With `u = x²` it becomes `∫₀^∞u^{−1/2}e^{−au² − bu}du` with `a = λ/24` and `b = ½`. Completing the square and substituting `u + b/2a = (b/2a)cosh t` turns it into the integral representation `K_ν(z) = ∫₀^∞e^{−z cosh s}cosh(νs)ds` of a modified Bessel function, with `ν = ¼` and `z = b²/8a = 3/(4λ)` (Exercise 5.20):

    Z(λ) = ½ √(12/λ) e^{3/(4λ)} K_{1/4}(3/(4λ)) / √(2π).

The module evaluates `Z` both ways, by adaptive quadrature in `phi4_zero_dim_partition` and from the closed form in `phi4_zero_dim_partition_bessel`, which uses SciPy's exponentially scaled `kve` to avoid overflow at small `λ`.

**Example 5.22** (The coefficients and the exact integral). The program computes `⟨x^{4n}⟩₀` by quadrature, compares `(−1)ⁿ⟨x^{4n}⟩₀/(4!ⁿn!)` with the exact fractions, and compares the two evaluations of `Z` at a weak and a strong coupling:

```text
--- Example 5.22: The coefficients and the exact integral
```

Already `|c₃| > |c₂|`: the `4!ⁿn!` in the denominator wins at first, but the double factorial grows faster. The two evaluations of `Z` agree to `10⁻¹²`. `Z` itself is smooth and slowly decreasing.

#### The Coefficients Count Diagrams

In zero dimensions the Feynman rules are as simple as they can be: no positions to integrate, every propagator 1, every vertex `−λ` (the imaginary-time vertex, since the weight `e^{−λx⁴/4!}` is real). A diagram at order `n` is worth `(−λ)ⁿ/S`, so

    c_n = (−1)ⁿ Σ_{n-vertex vacuum diagrams} 1/S.

The coefficient of `λⁿ` *is* the number of vacuum diagrams at order `n`, each weighted by its inverse symmetry factor. The zero-dimensional theory is a machine for counting Feynman diagrams.

**Example 5.23** (The coefficients count diagrams). For `n = 1, 2, 3` the program sums the weights of all vacuum diagrams from `phi4_wick_diagrams(n, 0)`, compares with `|c_n|`, and lists the third-order diagrams:

```text
--- Example 5.23: The coefficients count diagrams
```

The sums match. The third-order list holds the four connected bubbles of Exercise 5.17 and three disconnected collections of smaller ones: `1/128 = (1/8)(1/16)`, `1/384 = (1/8)(1/48)`, and three figure-eights, `(1/8)³/3!`, the terms of `exp(ΣV_i)` at this order.

#### Exercises

**Exercise 5.19.** Compute `c₄` as an exact fraction.

<details><summary>Answer</summary>

`c₄ = 15!!/(24⁴·4!) = 2027025/7962624 = 25025/98304 ≈ 0.254567`, larger than `|c₃| = 0.1253`. It is the sum of `1/S` over all four-vertex vacuum diagrams.

</details>

**Exercise 5.20.** Carry out the substitution and derive the closed form of `Z(λ)`.

<details><summary>Answer</summary>

With `u = (b/a)sinh²(t/2)`, `u^{−1/2}du = √(b/a)cosh(t/2)dt` and `au² + bu = (b²/8a)(cosh 2t − 1)`. Then `∫₀^∞e^{−ax⁴−bx²}dx = ½∫₀^∞u^{−1/2}e^{−au²−bu}du = ½√(b/a)e^{z}∫₀^∞cosh(t/2)e^{−z cosh 2t}dt` with `z = b²/8a`, and `s = 2t` turns the last integral into `½K_{1/4}(z)`. Doubling for the whole line, with `b/a = 12/λ` and `z = 3/(4λ)`, and dividing by `√(2π)` gives the formula.

</details>

### 5.4.2 Factorial Growth and Dyson's Argument

This section measures how fast the coefficients grow, concludes that the series converges for no `λ ≠ 0`, and gives Dyson's physical reason.

#### Stirling and the Ratio Test

Write `(4n − 1)!! = (4n)!/(2^{2n}(2n)!)` and apply Stirling's formula `k! ≈ √(2πk)kᵏe^{−k}`: `(4n − 1)!! ≈ √2·2^{4n}n^{2n}e^{−2n}`. Dividing by `24ⁿn!` and trading one `nⁿe^{−n}` for `n!/√(2πn)`,

    |c_n| ≈ (2/3)ⁿ n! / (√2 π n).

The ratio of successive coefficients is exactly `|c_n/c_{n−1}| = (4n − 1)(4n − 3)/(24n)`, which grows like `2n/3`. In a convergent power series the ratio tends to a constant, the inverse radius of convergence; here it grows without bound, so for any `λ ≠ 0` the terms eventually grow. The radius of convergence is zero.

**Example 5.24** (Factorial growth). The program compares `|c_n|` with the Stirling estimate and prints the ratios:

```text
--- Example 5.24: Factorial growth
```

By `n = 30` the coefficient is `10²⁵`. The estimate approaches the exact values like `1 − 3/(16n)`, the first correction to Stirling, and the ratios, exactly `2n/3 − 2/3 + 1/(8n)`, run just below `2n/3`. The anharmonic oscillator of the quantum mechanics book, §11.2.2, showed the same disease with ratios near `3k` (Bender and Wu 1969); the zero-dimensional integral is its caricature with the dynamics removed. What grows is the *number of diagrams*: each is worth about 1 here, so the coefficients count them, and the count grows like `n!`.

#### Dyson's Argument

Why must the series diverge? Dyson (1952) answered, for quantum electrodynamics, without computing anything. If `Σc_nλⁿ` converged in a disc `|λ| < R`, `Z` would be analytic there, also at small *negative* `λ`. But at `λ < 0` the integrand `e^{−x²/2 + |λ|x⁴/4!}` grows without bound and the integral does not exist: the potential is a well with a lip, beyond which it falls forever, and there is no ground state. So `Z` cannot be analytic at `λ = 0`. In QED the same holds with `e² → −e²`: if like charges attracted, the vacuum could lower its energy without limit by creating pairs and separating them into clusters of like charge.

**Example 5.25** (Negative coupling: the integral runs away). At `λ = −0.1` the potential `x²/2 − |λ|x⁴/24` has the top of its barrier, and the integrand its minimum, at `x = √(6/|λ|)`. The program integrates out to growing limits and compares the integral inside the barrier with the series at `λ = −0.1` summed to its smallest term:

```text
--- Example 5.25: Negative coupling: the integral runs away
```

Inside the barrier the integral settles near 1.01357 as if nothing were wrong; past it, it explodes, to `10²⁵` by `x = 14`. The series knows only the inside: summed to its smallest term it matches the integral up to the barrier to `1.4×10⁻⁸`, within the smallest term `4.4×10⁻⁸`. At the barrier top the integrand is `e^{−3/(2|λ|)}`, the factor that suppresses tunnelling through the lip, and [§5.4.3](#543-optimal-truncation-and-what-perturbation-theory-cannot-see) finds the same factor in the smallest term at `λ = +0.1`. A ball in a cup with a low lip looks stable to anyone who studies only small oscillations, as perturbation theory does.

#### Exercises

**Exercise 5.21.** Use the large-order estimate to predict `|c₁₀|`, and compare it with the exact value.

<details><summary>Answer</summary>

`(2/3)¹⁰·10!/(√2·π·10) = 1416`, against the exact `|c₁₀| = 1390`. The 2 % gap is the `O(1/n)` correction to Stirling, `3/(16·10) = 1.9 %`.

</details>

**Exercise 5.22.** Derive the exact ratio `c_n/c_{n−1} = −(4n − 1)(4n − 3)/(24n)`.

<details><summary>Answer</summary>

`(4n − 1)!!/(4n − 5)!! = (4n − 1)(4n − 3)`, `24ⁿ/24^{n−1} = 24`, `n!/(n − 1)! = n`, and the sign alternates. Expanding, `(16n² − 16n + 3)/(24n) = 2n/3 − 2/3 + 1/(8n)`.

</details>

### 5.4.3 Optimal Truncation and What Perturbation Theory Cannot See

A divergent series can still be useful: its partial sums approach the answer for a while before they run away. This section measures how close they get and where the series stops being useful.

#### Better, Then Worse

The series is *asymptotic*: at fixed order `N`, the error of `S_N = Σ_{n≤N}c_nλⁿ` vanishes faster than `λ^N` as `λ → 0`. Convergence would promise that at fixed `λ` the error vanishes as `N → ∞`. An asymptotic series keeps the first promise and breaks the second. The module's `phi4_zero_dim_partial_sums(lam, n_max)` returns the `S_N`.

**Example 5.26** (Better, then worse). At `λ = 0.1`:

```text
--- Example 5.26: Better, then worse
```

The error falls for 15 orders to `2×10⁻⁸` and then climbs without limit. The notebook plots the errors for several couplings: each curve is a V whose bottom lies deeper and further right for smaller `λ`, and never at zero. A navigator's corrections to a dead-reckoning fix help at first, but piling on ever less certain ones makes it worse.

#### The Smallest Term

The terms `|c_n|λⁿ ≈ (2λ/3)ⁿn!/(√2πn)` shrink while their ratio `2nλ/3` is below 1, so the smallest is near `n* ≈ 3/(2λ)`. There `(2λ/3)^{n*} = n*^{−n*}`, and Stirling gives

    |c_{n*}|λ^{n*} ≈ e^{−n*}/√(πn*) = e^{−3/(2λ)}/√(πn*).

*Optimal truncation* stops near the smallest term, with an error of that size. The module's `phi4_optimal_truncation(lam)` finds `n*` and returns it with the smallest term and the partial sum `S_{n*−1}` just before it.

**Example 5.27** (The smallest term). At `λ = 0.1`, `3/(2λ) = 15`:

```text
--- Example 5.27: The smallest term
```

The smallest term is within 0.7 % of the estimate. The bottom of the V is flat, and the partial sums on both sides of the smallest term are good to about half of it. That is guaranteed: the partial sums of `e^{−u}` for `u ≥ 0` lie alternately above and below it, and integrating against the positive Gaussian weight carries this over to `Z`, so each error is smaller than the next term (Exercise 5.24).

The limit is not numerical. The coefficients are exact, and at any precision the error would still bottom out at `e^{−3/(2λ)}`, the barrier factor of Example 5.25. A function like `e^{−c/λ}` has a Taylor series at `λ = 0` whose every coefficient vanishes, so no finite order can see it. Such *non-perturbative* effects come in field theory from tunnelling and from field configurations, instantons, far from `φ = 0`, which a second course in quantum field theory meets.

#### Strong Coupling

The best accuracy, about `e^{−3/(2λ)}`, is spectacular at weak coupling and worthless at strong coupling.

**Example 5.28** (Strong coupling). The program finds the optimal order, the smallest term and the best partial sum for five couplings:

```text
--- Example 5.28: Strong coupling
```

Halving `λ` from 0.1 to 0.05 doubles `n*` and takes the best accuracy to the level of double-precision rounding. At `λ = 1`, where `Z = 0.919` is an ordinary number, the smallest term is the second, and the best the series can do is its first-order term, off by 0.044 (4.8 %); no work at higher orders helps. Perturbative QED, with `α ≈ 1/137`, meets the trouble only at orders of roughly `1/α`, far beyond any experiment; with a coupling of order one the same series is a qualitative guide at best. The diagrams of this chapter are the right tool exactly as long as the coupling is weak.

#### Exercises

**Exercise 5.23.** Predict `n*`, the smallest term and the best accuracy at `λ = 0.2`, and check with `phi4_optimal_truncation(0.2)`.

<details><summary>Answer</summary>

`n* ≈ 7.5`, so 7 or 8. The estimate of the smallest term is `e^{−7.5}/√(8π) = 1.10×10⁻⁴`, and the best sum should be good to about half of it. The module finds `n* = 8`, a smallest term of `1.107×10⁻⁴`, and an error of `5.5×10⁻⁵` for `S₇`.

</details>

**Exercise 5.24.** Show that for `λ > 0` the partial sums alternate around `Z`, `S_N ≥ Z` for even `N` and `S_N ≤ Z` for odd `N`, and that `|S_N − Z| ≤ |c_{N+1}|λ^{N+1}`.

<details><summary>Answer</summary>

For `u ≥ 0`, Taylor's theorem with the Lagrange remainder gives `e^{−u} − Σ_{k≤N}(−u)ᵏ/k! = (−1)^{N+1}e^{−ξ}u^{N+1}/(N + 1)!` with `0 ≤ ξ ≤ u`: sign `(−1)^{N+1}`, size at most `u^{N+1}/(N + 1)!`. Set `u = λx⁴/4!` and integrate against the positive weight `e^{−x²/2}/√(2π)`: `Z − S_N` has sign `(−1)^{N+1}` and size at most `|c_{N+1}|λ^{N+1}`. The program confirms both for `N ≤ 30` at `λ = 0.1`.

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
