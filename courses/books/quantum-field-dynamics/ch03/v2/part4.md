
## 3.4 The Loop Expansion and the Limits of Perturbation Theory

Sorting diagrams by their number of loops instead of their power of the coupling turns out to be more physical: it is an expansion in `ħ` about classical physics, and at each order it gives a closed function of the background field. Neither sorting gives a convergent series. This sub chapter derives the loop expansion, shows why the coupling series diverges, and traces the divergence to a saddle point at negative coupling, the zero-dimensional ancestor of an instanton.

### 3.4.1 Loops Count Powers of ħ

Restoring `ħ` costs nothing in zero dimensions and makes the classical limit visible.

#### Restoring ħ

With `ħ` the weight is `e^{−(S − Jx)/ħ}`:

    Z(J) = ∫ dx/√(2πħ) e^{−(S(x) − Jx)/ħ},     W(J) = ħ ln Z(J).

The quadratic exponent `x²/(2ħ)` makes the propagator `ħ`; each vertex carries `−λ/ħ` and each source `J/ħ`. A connected diagram of `ln Z` with `I` internal lines, `V` vertices and `E` external lines has `I + E` propagators and `V + E` inverse powers, so it carries

    ħ^{I − V} = ħ^{L − 1},     L = I − V + 1,

where `L` is the number of independent loops: a connected graph on `V` vertices needs `V − 1` lines to form a tree, and every further line closes a loop. With the `ħ` of `W = ħ ln Z`, an `L`-loop diagram contributes `ħ^L` to `W`. Trees survive as `ħ → 0`; they are classical physics, the solution of the field equation with a source ([§3.3.2](#332-one-particle-irreducibility)). Each loop is a quantum fluctuation costing one `ħ`. The classical limit is the Euclidean form of the stationary-phase limit of the advanced quantum mechanics book, §8.4.1: the integral is dominated by the classical path, with Gaussian fluctuations of width `√ħ`.

**Example 3.17** (Loops count powers of ħ). The program lists lines, vertices and loops for the diagrams of Example 3.3, and tests `W(0) = −λħ²/8 + …`, the two-loop figure-eight, with `zero_dim_w(lam, 0.0, hbar)`:

@@3.19@@

The cross is a tree, the tadpole and the bubbles one-loop, the sunset, double scoop and cactus two-loop. Loops and powers of the coupling differ in general: `4V = 2I + E` for `φ⁴` gives `L = V − E/2 + 1`, so the six-point tree of Example 3.15 has two vertices and no loop. At `J = 0` the substitution `x = √ħ y` makes `ħ` and `λ` enter only through `λħ`, which the program confirms as `W(λ, ħ)/ħ = W(λħ, 1)`. `W/ħ²` approaches `−1/8 + ħ/12`, the figure-eight plus the three-loop dumbbell and basketball.

#### The Saddle-Point Expansion of Γ

Expand `W(J)` about the classical solution `S′(x_c) = J`. To second order, `S − Jx ≈ S(x_c) − Jx_c + ½S″(x_c)(x − x_c)²`, and the Gaussian integral divided by `√(2πħ)` gives `S″^{−1/2}`:

    W(J) = J x_c − S(x_c) − (ħ/2) ln S″(x_c) + O(ħ²).

The tree term is the Legendre transform of `S`. Transforming back, `Γ(φ) = max_J [Jφ − W(J)]`; the bracket is stationary at the maximum, so a change `ħW₁` of `W` changes `Γ` by `−ħW₁` at the classical source, where `x_c = φ`. Hence

    Γ(φ) = S(φ) + (ħ/2) ln S″(φ) + ħ² [S⁗/(8S″²) − S‴²/(12S″³)] + O(ħ³).

In field theory `S″` is the operator `−∂² + V″(φ)` and the one-loop term is `(ħ/2) Tr ln(−∂² + V″(φ))`, the Coleman–Weinberg potential of [Chapter 8](08-effective-potential.md). For the two-loop term, expand about `φ`: the fluctuation has propagator `ħ/S″(φ)` and vertices `−S‴(φ)y³/3!` and `−S⁗(φ)y⁴/4!`. The two-loop vacuum diagrams of `W` are the figure-eight with a quartic vertex (`S = 8`), the sunset of two cubic vertices joined by three lines (`S = 12`), and the *barbell*, two cubic vertices each with a self-loop joined by one line (`S = 8`). The barbell is reducible, and the Legendre transform removes it as it removed the cactus; the two 1PI diagrams make the bracket.

**Example 3.18** (The loop expansion of Γ by numerical Legendre transform). At `φ = λ = 1`, `S″ = 3/2` and `S‴ = S⁗ = 1`, so the two-loop coefficient is `1/18 − 1/40.5 = 5/162`. The program runs `zero_dim_effective_action(1.0, 1.0, hbar)` at four `ħ` and peels off the orders:

@@3.20@@

`(Γ − S)/ħ` approaches `½ ln S″ = 0.2027`, the deviation halving with `ħ`. The next ratio approaches `5/162` linearly, and one Richardson step, `2c(ħ) − c(2ħ)` (the computational-physics book, §1.3.2), gives `0.030867`, within `3 × 10⁻⁶`. A root finder and an integral, knowing nothing of diagrams, reproduce a two-loop coefficient.

#### One Loop Is a Sum of Rings

Expand the one-loop term in the field. With `S″ = 1 + λφ²/2`,

    ½ ln(1 + λφ²/2) = ½ Σ_{k ≥ 1} ((−1)^{k+1}/k) (λφ²/2)^k.

Each term is a *ring*: a loop of `k` vertices, each with two external legs. Counting rings directly, `(2k)!/(2^k k!)` ways to pair the legs times `(k − 1)!/2` cyclic arrangements gives `Γ⁽²ᵏ⁾ = (−1)^{k+1} λ^k (2k)!/(2^{k+1}k)` at one loop. For `k = 1, 2` there is one arrangement, but the symmetry factor 2 (the tadpole's loop, the bubble's double line) supplies the same `1/2`.

**Example 3.19** (One loop is a sum of rings; two loops at φ = 0). The program compares the Taylor coefficients of `½ ln S″` with the ring count and with earlier values, then expands the two-loop bracket to order `φ²`:

@@3.21@@

The tadpole (`λ/2`), the three bubbles (`−3λ²/2`) and the triangle (`15λ³`) are one term of one function. The `λ²` term of `Γ⁽²⁾` is two-loop: the bracket's `φ²` coefficient `−(1/8 + 1/12)λ²` times `2!` is `−5/12`, the double scoop and the sunset, and its `φ⁰` term `λ/8` is the figure-eight. Each loop order sums infinitely many orders of the coupling into a closed function of the background.

#### Exercises

**Exercise 3.18.** Prove `L = I − V + 1` for a connected graph and derive `L = V − E/2 + 1` for `φ⁴`.

<details><summary>Answer</summary>

Start from `V` isolated vertices. A line joining two components reduces their number by one; a line inside a component closes a loop. Connecting all takes `V − 1` lines, so `I − V + 1` close loops. Four legs per vertex: `4V = 2I + E`, so `I = 2V − E/2` and `L = V − E/2 + 1`.

</details>

**Exercise 3.19.** At `λ = 1`, `Γ(0) = −ln Z(1) = 0.084557`. Compare with the loop expansion at `φ = 0`: two loops `λ/8`, three loops `λ/8 − λ²/12`.

<details><summary>Answer</summary>

At `φ = 0` the one-loop term vanishes. Two loops give `0.125`, three `0.0417`: the orders overshoot alternately and do not settle, an asymptotic series used far outside its useful range.

</details>

### 3.4.2 The Series Is Asymptotic

The partial sums of every series in this chapter first approach the exact value and then run away.

#### Factorial Growth

From `(4n + 3)!!/(4n − 1)!! = (4n + 3)(4n + 1)`,

    |c_{n+1}/c_n| = (4n + 3)(4n + 1) / (24(n + 1)) → 2n/3.

In a convergent series this ratio tends to the inverse radius of convergence. Here it grows without bound, so the terms `c_nλⁿ` eventually grow for any `λ ≠ 0`: the radius of convergence is zero. Stirling gives `|c_n| ≈ (2/3)ⁿ n!/(√2 π n)` (the quantum field theory book, §5.4.2); the quantum mechanics book met the same disease in the anharmonic oscillator, §11.2.2 (Bender and Wu 1969). What grows is the number of diagrams, `(4n − 1)!!` pairings, each worth about 1.

**Example 3.20** (Factorial growth of the coefficients).

@@3.22@@

At `n = 100` the coefficient is `5 × 10¹³⁷` and the ratio `66.6679` differs from `2n/3` by `0.0012`. The estimate approaches the exact values like `1 − 3/(16n)`; [§3.4.3](#343-instantons-and-large-orders) shows that this correction is the first-order coefficient `c₁ = −1/8` reappearing in the large orders.

#### Optimal Truncation

A series is *asymptotic* if at fixed order `N` the error of `S_N = Σ_{n≤N} c_nλⁿ` vanishes faster than `λ^N` as `λ → 0`. Convergence would promise instead that at fixed `λ` the error vanishes as `N → ∞`; an asymptotic series keeps the first promise and breaks the second. The terms shrink while `2nλ/3 < 1`, so the smallest sits near

    N* ≈ 3/(2λ),

and *optimal truncation* there leaves an error of about that term, `e^{−N*}/√(πN*)` by Stirling: `e^{−3/(2λ)}` up to a power of `λ`. The module sums the series in `zero_dim_partial_sums`:

```python
def zero_dim_partial_sums(lam, nmax):
    vals, acc = [], 0.0
    for n in range(nmax + 1):
        dfact = float(np.prod(np.arange(4 * n - 1, 0, -2, dtype=float)))
        acc += (-lam / 24.0) ** n * dfact / math.factorial(n)
        vals.append(acc)
    return np.array(vals)
```

**Example 3.21** (Optimal truncation).

@@3.23@@

At `λ = 0.1` optimal truncation at `N = 15` leaves `2 × 10⁻⁸`, yet the 60th partial sum is off by `7 × 10⁸`. At `λ = 0.2` the best is `S₇ = 0.97786016` against `0.97791537`. At `λ = 1` the best is the first-order `0.8750`, 4.8% low, and no partial sum is good to better than 4%. The printed `e^{−3/(2λ)}` sit ten to fourteen times above the errors: the factor `1/√(πN*)` accounts for 5 to 7, and the error is about half the next term. A navigator correcting a dead-reckoning fix with ever less reliable bearings improves it at first and then spoils it.

#### Why the Error Is Below the First Omitted Term

That is not true of every alternating asymptotic series; here it follows from positivity. Substitute `t = x⁴/24`, with `dx = 24^{1/4}t^{−3/4}dt/4` and both signs of `x`:

    Z(λ) = ∫₀^∞ dt ρ(t) e^{−λt},     ρ(t) = (24^{1/4}/(2√(2π))) t^{−3/4} e^{−√(6t)} ≥ 0.

`Z` is the Laplace transform of a positive density, a *completely monotone* function. Taylor's theorem with the Lagrange remainder gives, for `u = λt ≥ 0`,

    e^{−u} − Σ_{k ≤ N} (−u)^k/k! = (−1)^{N+1} e^{−ξ} u^{N+1}/(N + 1)!,     0 ≤ ξ ≤ u:

the sign `(−1)^{N+1}`, and a size below the first omitted term. Integrating against `ρ ≥ 0` keeps both. So the partial sums alternate around `Z` and `|Z − S_N| < |c_{N+1}|λ^{N+1}`. (Since `ρ` is itself completely monotone, `Z` is even a Stieltjes function, but the bound needs only `ρ ≥ 0`.)

**Example 3.22** (Why the error is below the first omitted term). The program checks the Laplace form at `λ = 1` and the alternation and bound for every `N ≤ 20` at `λ = 0.2`:

@@3.24@@

The error is 0.80 of the next term at `N = 1`, 0.50 at the optimum `N = 7`, and 0.33 at `N = 15`. Near the optimum successive terms are nearly equal and opposite, so `Z` sits halfway between successive partial sums.

#### Exercises

**Exercise 3.20.** At `λ = 0.2`, which partial sum of `Z` is closest to the exact value?

<details><summary>Answer</summary>

`N = 7`: `0.97786016` against `Z(0.2) = 0.97791537`, consistent with `N* ≈ 3/(2λ) = 7.5`.

</details>

**Exercise 3.21.** Show that `|c_{n+1}/c_n| = (4n + 3)(4n + 1)/(24(n + 1))`, and compare with `2n/3` at `n = 100`.

<details><summary>Answer</summary>

`(4n + 3)!!/(4n − 1)!! = (4n + 3)(4n + 1)`, `24^{n+1}/24ⁿ = 24`, `(n + 1)!/n! = n + 1`. At `n = 100`, `403·401/2424 = 66.6679` against `66.6667`.

</details>

**Exercise 3.22.** Estimate the smallest term at `λ = 0.1` from `e^{−N*}/√(πN*)` and compare with the exact one.

<details><summary>Answer</summary>

`e^{−15}/√(15π) = 4.456 × 10⁻⁸` against `|c₁₅|(0.1)¹⁵ = 4.425 × 10⁻⁸`, within 0.7%. The optimal error of Example 3.21, `2.18 × 10⁻⁸`, is half of it.

</details>

### 3.4.3 Instantons and Large Orders

The growth `(2/3)ⁿ n!` and the floor `e^{−3/(2λ)}` both come from a saddle point that exists only at negative coupling.

#### Dyson's Argument and the Negative-Coupling Saddle

Dyson (1952) explained the divergence without computing a coefficient. If the series converged in a disc, `Z` would be analytic at small negative `λ`. But there the integrand `e^{−x²/2 + |λ|x⁴/24}` grows without bound: the potential is a well with a rim beyond which it falls forever. So `Z` cannot be analytic at `λ = 0`. In quantum electrodynamics, with `e² → −e²`, like charges would attract and the vacuum could lower its energy without limit by creating pairs.

Write `λ = −g`. The action `S = x²/2 − gx⁴/24` has saddles on the rim:

    x_s² = 6/g,     S(x_s) = 3/(2g),     S″(x_s) = −2.

Continuing `Z` from positive `λ` through the upper half plane rotates the integration contour, which then passes over the saddles along their steepest-descent direction and picks up only half of each Gaussian. The two saddles give

    Im Z(−g + i0) ≈ −2 · ½ · (1/√(2π)) √(2π/|S″|) e^{−S(x_s)} = −e^{−3/(2g)}/√2.

In quantum mechanics the imaginary part of a metastable energy is half the tunnelling decay rate, and the saddle is the *bounce* or *instanton* (the advanced quantum mechanics book treated the double-well instanton in §7.4.3). The Bessel form makes the continuation exact. With `λ = −g + i0`, `z = 3/(4λ) = we^{−iπ}`, `w = 3/(4g)`, and the continuation formula `K_ν(we^{−iπ}) = e^{iπν}K_ν(w) + iπI_ν(w)` (NIST Digital Library of Mathematical Functions, §10.34), together with `λ^{−1/2} = −ig^{−1/2}`, gives

    Im Z(−g + i0) = −(1/√2) √(3/(2πg)) e^{−3/(4g)} K_{1/4}(3/(4g)) = −Z(g) e^{−3/(2g)} / √2.

The imaginary part at negative coupling is the function at positive coupling times the instanton factor.

**Example 3.23** (Negative coupling: the saddle and the imaginary part). The program evaluates the Bessel formula just above the negative axis, `λ = g e^{i(π − 10⁻¹³)}`, and compares with the identity and the saddle estimate:

@@3.25@@

The continued function and the identity agree to eight digits. The saddle estimate lacks the factor `Z(g) → 1`: it is 1.2% high at `g = 0.1` and 8.8% at `g = 1`. The imaginary part, `2 × 10⁻⁷` at `g = 0.1`, is invisible at every order of perturbation theory, because `e^{−3/(2g)}` has a Taylor series of zeros.

#### A Dispersion Relation for the Coefficients

`Z` is analytic in the plane cut along `λ < 0`, vanishes like `λ^{−1/4}` at infinity, and its asymptotic expansion holds up to the cut. Cauchy's formula for `Z/λ^{n+1}` on a keyhole contour then has three parts: the large circle contributes nothing, the small circle around the origin gives `c_n`, and the banks of the cut give the discontinuity `2i Im Z(−g + i0)`. Exactly,

    c_n = ((−1)ⁿ / (π√2)) ∫₀^∞ dg Z(g) e^{−3/(2g)} g^{−n−1}.

At large `n` the integrand peaks at `g ≈ 3/(2n)`, where `Z ≈ 1`, and `∫₀^∞ g^{−n−1}e^{−3/(2g)}dg = (2/3)ⁿ(n − 1)!`:

    c_n ≈ (−1)ⁿ (2/3)ⁿ (n − 1)! / (π√2),

the estimate of [§3.4.2](#342-the-series-is-asymptotic). The `(2/3)ⁿ` is `1/S(x_s)` per order at `g = 1`; the `n!` is the Gamma function of the integral. Expanding `Z(g) = Σ_k c_k g^k` inside gives the corrections, `c_n/c_n^{lead} ≈ Σ_k c_k(3/2)^k(n − 1 − k)!/(n − 1)!`: the low orders reappear in the high ones, a first glimpse of what is called *resurgence*.

**Example 3.24** (The coefficients from the discontinuity). The program evaluates the dispersion integral by quadrature, with `kve` to avoid overflow:

@@3.26@@

The integral reproduces the exact fractions to every printed digit, from `c₁` to `c₂₀ = 8.2 × 10¹²`. The leading term is 20% high at `n = 1` and 1% high at `n = 20`; the first correction is the figure-eight `c₁ = −1/8` at work, and `c₁` through `c₄` reproduce the ratio `0.990670` to `2 × 10⁻⁶`. Dyson's argument is now quantitative: the tunnelling rate `∝ e^{−3/(2|λ|)}` at negative coupling gives a branch cut, and the dispersion relation turns it into coefficients growing like `(2/3)ⁿ n!`. In field theory the same reasoning (Lipatov for fields, Bender and Wu for the anharmonic oscillator) ties large orders to classical Euclidean solutions at negative coupling; Zinn-Justin's book develops it, and [Chapter 11](11-anomalies-instantons.md) meets the instantons of gauge theories.

#### What Perturbation Theory Cannot See

The best accuracy of the coupling series, about `e^{−3/(2λ)}`, is limited by exactly the effect it cannot represent, and no precision of arithmetic lowers that floor. At strong coupling there is no useful truncation at all: at `λ = 1` no partial sum of `Z` is good to better than 4%, and `Γ` is not "`S` plus small corrections". It must be computed another way: by an exact Legendre transform, which keeps it convex ([Chapter 8](08-effective-potential.md)), or by Monte Carlo on a lattice ([Chapter 12](12-lattice-field-theory.md)).

The loop expansion fails more gracefully. In a background `φ` the fluctuations feel the coupling `S⁗/S″² = λ/(1 + λφ²/2)²`, the combination in the two-loop bracket: a large background stiffens them and weakens their interaction.

**Example 3.25** (Strong coupling: the loop expansion against the exact Γ). At `λ = ħ = 1` the program compares the exact `Γ(φ)` with the classical, one-loop and two-loop approximations:

@@3.27@@

At `φ = 0`, where the effective coupling is 1, two loops give `0.125` against `0.0846`. At `φ = 1` they are within `0.002`, at `φ = 2` within `0.001`, and at `φ = 4`, where `λ/S″² = 0.012`, within `6 × 10⁻⁶`. The same theory at the same coupling is strongly coupled near the origin and weakly coupled far from it, which is why [Chapter 8](08-effective-potential.md) can trust the one-loop potential away from the origin and must distrust it near the origin, where it would make `Γ` non-convex.

#### Exercises

**Exercise 3.23.** Continue to `λ < 0`. Show that `S = x²/2 − |λ|x⁴/24` has saddles at `x² = 6/|λ|` with `S = 3/(2|λ|)`, and explain why this fixes the large-order growth.

<details><summary>Answer</summary>

`S′ = x − |λ|x³/6 = 0` gives `x² = 6/|λ|` and `S = 3/|λ| − 3/(2|λ|) = 3/(2|λ|)`. Tunnelling out of the false vacuum at `x = 0` has rate `∝ e^{−3/(2|λ|)}`, so `Z` has a cut along `λ < 0` with that discontinuity, and the dispersion relation turns it into `c_n ∝ (−1)ⁿ(2/3)ⁿ n!`: the growth is fixed by the instanton action.

</details>

**Exercise 3.24.** Compute `Im Z(−0.05 + i0)` from the identity and compare with the optimal-truncation error at `λ = 0.05`.

<details><summary>Answer</summary>

`−Z(0.05)e^{−30}/√2 = −0.99396 × 9.36 × 10⁻¹⁴/1.414 = −6.58 × 10⁻¹⁴`. Optimal truncation stops near `N* = 30` with an error of order `e^{−30}/√(30π) ≈ 10⁻¹⁴`: the ambiguity of the series and the non-perturbative imaginary part are of the same size.

</details>

**Exercise 3.25.** Why does the loop expansion of Example 3.25 improve at large `φ`, while no truncation of the coupling series of `Z` helps at `λ = 1`?

<details><summary>Answer</summary>

Each loop order resums all orders of `λ`, and the fluctuations about `φ` feel `λ/(1 + λφ²/2)²`, which falls like `φ⁻⁴`. The series of `Z` has the fixed parameter `λ = 1`; its smallest term, about `e^{−3/2}/√π ≈ 0.13`, sets a floor of order 10%.

</details>

## Further reading

- M. E. Peskin and D. V. Schroeder, *An Introduction to Quantum Field Theory*, Addison-Wesley, 1995.
- M. Srednicki, *Quantum Field Theory*, Cambridge University Press, 2007.
- A. Zee, *Quantum Field Theory in a Nutshell*, 2nd ed., Princeton University Press, 2010.
- J. Zinn-Justin, *Quantum Field Theory and Critical Phenomena*, 4th ed., Oxford University Press, 2002.
- S. Coleman, *Aspects of Symmetry*, Cambridge University Press, 1985.
- G. Jona-Lasinio, *Relativistic field theories with symmetry-breaking solutions*, Il Nuovo Cimento, 1964.
- F. J. Dyson, *Divergence of perturbation theory in quantum electrodynamics*, Physical Review, 1952.
- C. M. Bender and T. T. Wu, *Anharmonic oscillator*, Physical Review, 1969.
- F. W. J. Olver, D. W. Lozier, R. F. Boisvert and C. W. Clark (eds.), *NIST Handbook of Mathematical Functions*, Cambridge University Press, 2010.
