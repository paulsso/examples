# Chapter 6 — Point Estimation and Maximum Likelihood

The first five chapters treated the laws of the data as known: receiver
noise of power 1, the running qubit at `(sin 60°, 0, cos 60°)`, Weibull
clutter of shape 1.5. A real experiment runs the other way. The receiver
hands over a few hundred samples and the noise level is unknown; a patch
of sea hands over five hundred cells and its shape is unknown; a
tomography run hands over three counts and the state is unknown.
*Estimation* turns data into numbers for the unknown parameters, and
*point* estimation produces one number (or vector) per parameter.
[Chapter 9](09-confidence-intervals.md) adds intervals around those numbers.

An estimate computed from random data is itself random, and this chapter
starts from that fact. It measures an estimator by its bias, variance and
mean squared error, and shows that the unbiased estimator is often not the
best. It asks which part of the data an estimator needs (a *sufficient
statistic*) and shows that conditioning on that part never hurts (the
Rao–Blackwell theorem). It then sets two general recipes side by side: the
*method of moments*, which matches sample averages to their expectations,
and *maximum likelihood*, which picks the parameter under which the
observed data were most probable. The last part runs both on the course's
data. For Rayleigh noise the choice hardly matters. For spiky K clutter
the moment estimator needs twelve times as many cells and sometimes
returns nonsense, and for the qubit the textbook unbiased estimator returns
an unphysical state about half the time.

After the chapter you can compute an estimator's bias, variance and MSE,
find sufficient statistics, derive moment and maximum-likelihood
estimators with their variances, and compare estimators by efficiency.

Every number is printed and checked by the chapter's
program `book/examples/ch06.py` through the course module `statkit.py`,
and the notebook `notebooks/ch06-maximum-likelihood.ipynb` draws the
figures described here in words. The width of the likelihood's peak, the
Fisher information, appears here as a number; [Chapter 7](07-cramer-rao.md) turns it into the
Cramér–Rao bound.

## 6.1 Estimators Are Random Variables

An estimator is a rule applied to random data, so its value is random.
This sub chapter measures how far that value falls from the truth, and
shows that "right on average" is a weaker property than it sounds.

### 6.1.1 Bias, Variance and Mean Squared Error

The simplest question about receiver noise is how loud it is. One
quadrature `I` of the noise is Gaussian with mean 0 and variance `σ² = ½`
(total power 1, half per quadrature: the course's convention). We pretend
not to know `σ²` and estimate it from `n = 16` samples.

#### An Estimate Is One Draw

A *statistic* is any function `t(X₁, …, X_n)` of the data. An *estimator*
of a parameter `θ` is a statistic used to guess `θ`, written `θ̂`. The hat
is a reminder that `θ̂` is not `θ`: it is a random variable with a law of
its own, the *sampling distribution*. Its value on one data set is an
*estimate*.

Variance estimators divide the sum of squared deviations from the sample
mean `x̄`,

    SS = Σᵢ (xᵢ − x̄)²,

by a number `d`: `d = n − 1` gives the *sample variance* `s²` of
[§5.1.1](05-order-statistics.md#511-the-sample-mean-and-the-sample-variance), and `d = n` gives the maximum-likelihood estimator
([§6.3.2](#632-maximum-likelihood)). For Gaussian data `SS/σ²` is
chi-square with `n − 1` degrees of freedom: an orthogonal rotation of the
`n` samples puts `√n x̄` in one coordinate and leaves `n − 1` independent
`N(0, σ²)` coordinates whose squares sum to `SS`. A `χ²_k` variable has
mean `k` and variance `2k`, so

    E SS = (n − 1)σ²,     Var SS = 2(n − 1)σ⁴.

**Example 6.1** (Three estimates from the same sixteen samples). The
program draws `10⁵` data sets of 16 quadrature samples (seed 601) and
divides `SS` by 15, 16 and 17:

```text
--- Example 6.1: Three estimates from the same sixteen samples
data set   x_bar      SS/15      SS/16      SS/17     (true sigma^2 = 0.5)
   1     +0.14459   0.38112    0.35730    0.33629
   2     -0.30653   0.28349    0.26578    0.25014
   3     +0.46666   0.45067    0.42250    0.39765
   4     +0.06127   0.92675    0.86883    0.81772
spread of SS/15 over the 100000 data sets: sd 0.1831 (exact sigma^2 sqrt(2/(n-1)) = 0.1826)
```

The three divisors disagree by about 6 % on each data set, but the data
sets disagree far more: data set 2 says 0.28, data set 4 says 0.93. The
standard deviation of `s²` is `σ²√(2/(n − 1)) = 0.1826`, 37 % of the truth.
The divisor must be judged against that spread, not on one data set.

#### Splitting the Error

The *mean squared error* `MSE = E(θ̂ − θ)²` measures how far the estimator
falls from the truth on average. Add and subtract `E θ̂` inside the square;
the cross term `2(E θ̂ − θ)E(θ̂ − E θ̂)` vanishes, and

    MSE = Var θ̂ + b²,     b = E θ̂ − θ.

The *bias* `b` says where the centre of the sampling distribution sits;
an estimator with `b = 0` for every `θ` is *unbiased*. The variance says
how widely the estimates scatter about that centre. On a rifle range, bias
is a misaligned sight and variance is the size of the group: a tight group
slightly off the bull's-eye can score better than a wide one centred on
it. For `SS/d` the chi-square moments give

    b = σ²((n − 1)/d − 1),     Var(SS/d) = 2(n − 1)σ⁴/d².

**Example 6.2** (Mean squared error = variance + bias squared, divisor 16).
The sample variance and bias of `SS/16` over the `10⁵` data sets, against
their chi-square values:

```text
--- Example 6.2: Mean squared error = variance + bias squared, divisor 16
Monte Carlo (1e5 data sets): variance 0.029478  bias -0.031034  bias^2 0.000963  MSE 0.030441
exact (chi^2_15):            variance 0.029297  bias -0.031250  bias^2 0.000977  MSE 0.030273
```

The divisor-16 estimator is low on average by `σ²/n = 0.03125`, but its
squared bias is only 3 % of its MSE; the rest is variance. Each part
agrees with its exact value within the Monte Carlo error.

#### The Best Divisor Is n + 1

As a function of the divisor,

    MSE(d) = σ⁴ [2(n − 1)/d² + ((n − 1)/d − 1)²].

With `u = (n − 1)/d`, `MSE = σ⁴[2u²/(n − 1) + (u − 1)²]`, whose derivative
`σ⁴[4u/(n − 1) + 2(u − 1)]` vanishes at `u = (n − 1)/(n + 1)`, that is at
`d = n + 1`, where

    MSE(n + 1) = σ⁴ [2(n − 1) + 4]/(n + 1)² = 2σ⁴/(n + 1).

The unbiased `d = n − 1` has `MSE = 2σ⁴/(n − 1)`, and `d = n` lies between.

**Example 6.3** (Which divisor? The MSE of SS/d for d = n − 1, n, n + 1).
The closed form against the `10⁵` data sets, and the minimum of `MSE(d)` on
a fine grid:

```text
--- Example 6.3: Which divisor? The MSE of SS/d for d = n - 1, n, n + 1
divisor   bias (exact)   MSE (exact)   MSE (Monte Carlo, 1e5 data sets)
  15       +0.00000      0.033333      0.033540
  16       -0.03125      0.030273      0.030441
  17       -0.05882      0.029412      0.029549
minimum of MSE(d) on a fine grid: d = 17.000
```

The ranking is the reverse of "unbiased is best": the unbiased divisor has
the largest error and the most biased one the smallest. Shrinking every
estimate by `15/17` pulls the large estimates (data set 4) toward the
truth by more than it pushes the small ones away. The gain, 12 %, shrinks
like `1/n`; the point is that unbiasedness is a property one may choose to
want, not a law of good estimation. The notebook's first figure draws `MSE(d)` split into its two parts.

#### Exercises

**Exercise 6.1.** Show by differentiating with respect to `d` directly
that `MSE(d)` is smallest at `d = n + 1`.

<details><summary>Answer</summary>

`dMSE/dd = −σ⁴(n − 1)/d² [4/d + 2((n − 1)/d − 1)]`, which vanishes when
`2 + (n − 1) − d = 0`, so `d = n + 1`, with `MSE = 2σ⁴/(n + 1) = 0.029412`
for `σ² = ½`, `n = 16` (Example 6.3).

</details>

**Exercise 6.2.** A radar averages the noise-variance estimates of 100
independent 16-sample windows. Compare the MSE of the average for the
divisors 15 and 17. Which divisor should the windows use now?

<details><summary>Answer</summary>

Averaging `K = 100` estimates divides the variance by `K` and leaves the
bias alone. Divisor 15: `0.033333/100 = 0.000333`. Divisor 17: the variance
part is `0.000260`, but the squared bias `(2σ²/17)² = 0.003460` survives,
so `MSE = 0.003720`, 11.16 times worse. When estimates are pooled, bias is
the error that does not average away, and the unbiased divisor wins.

</details>

**Exercise 6.3.** Find `MSE(n − 1)/MSE(n + 1)` for general `n` and
evaluate it at `n = 16`.

<details><summary>Answer</summary>

`(n + 1)/(n − 1)`: `17/15 = 1.1333` at `n = 16`, tending to 1 as `n`
grows. The divisor matters only for small samples.

</details>

### 6.1.2 Consistency, and Why Unbiased Is Not Enough

Bias and variance describe one sample size. A physicist first wants more
data to give a better answer, and in the end the right one.

#### Consistency

An estimator `θ̂_n` from `n` observations is *consistent* if
`P(|θ̂_n − θ| > ε) → 0` as `n → ∞`, for every `ε > 0`. This is the law of
large numbers of [§3.1.1](03-limit-theorems.md#311-averages-and-their-spread) applied to an estimator, and Chebyshev's
inequality proves it in the same way: `P(|θ̂ − θ| > ε) ≤ MSE/ε²`, so an
estimator whose MSE tends to zero is consistent. Its bias and variance
must both vanish in the limit, though neither need be zero at any finite
`n`. The divisor-`n` estimator has bias `−σ²/n` and variance
`2(n − 1)σ⁴/n²`: biased at every `n`, and consistent. In the polling picture of [Chapter 3](03-limit-theorems.md), it is a pollster who leans slightly on small samples
and stops leaning as the sample grows.

The converse fails too: an estimator can be unbiased and never converge.
The lazy estimator `(x₁ − x₂)²/2` has mean exactly `σ²` and the law
`σ²χ²₁` at every `n`, because it ignores all but two samples. Being right
on average is no help with an estimator that does not learn.

**Example 6.4** (The divisor-n estimator is consistent). Bias, standard
deviation and the probability of an error above 0.1 (20 % of `σ²`), exactly
from the chi-square law and from 2000 simulated data sets per `n`
(seed 610):

```text
--- Example 6.4: The divisor-n estimator is consistent
   n     bias      sd       P(|err| > 0.1): exact   Monte Carlo (2000 data sets)
   16   -0.03125   0.17116        0.5871             0.5800
   64   -0.00781   0.08770        0.2570             0.2540
  256   -0.00195   0.04411        0.0231             0.0280
 1024   -0.00049   0.02209        0.0000             0.0000
```

The chance of a 20 % error falls from more than half at `n = 16` to 2 %
at `n = 256` and to zero at four decimals at `n = 1024`. The standard
deviation falls like `1/√n` and the bias like `1/n`: the bias that worried
[§6.1.1](#611-bias-variance-and-mean-squared-error) dies first.

#### An Unbiased Estimator Nobody Should Use

Photon counting supplies an estimator that is unbiased, the only unbiased
one, and absurd. A detector counts `X` photons in a gate; for a laser `X` is
Poisson with mean `λ`
([§2.2.1](02-counting-noise.md#221-coherent-light-and-the-fano-factor)). We want `θ = e^{−2λ}`, the probability
that the next *two* gates are empty, from the one count. An unbiased
`T(X)` must satisfy `Σₓ T(x) e^{−λ}λˣ/x! = e^{−2λ}` for every `λ`, that is
`Σ T(x)λˣ/x! = e^{−λ} = Σ(−1)ˣλˣ/x!`. Power series that agree for all `λ`
have equal coefficients, so `T(x) = (−1)ˣ`: the estimate of a probability
is `+1` for an even count and `−1` for an odd one. The natural estimator
`e^{−2X}` (the maximum-likelihood one, by the invariance of
[§6.3.2](#632-maximum-likelihood)) is biased but always a probability.

**Example 6.5** (An unbiased estimator nobody should use). Both estimators
summed against the Poisson law at `λ = 1`, with the means and MSEs checked
against the generating function `E s^X = e^{λ(s − 1)}`:

```text
--- Example 6.5: An unbiased estimator nobody should use: (-1)^X for exp(-2 lambda)
lambda = 1: target exp(-2) = 0.135335
(-1)^X : mean 0.135335  MSE 0.981684  values only +1 and -1
exp(-2X): mean 0.421193  MSE 0.278991  values in (0, 1]
ratio of MSEs: 3.52
```

The unbiased estimator's MSE, `1 − e^{−4} = 0.98`, is worse than any
estimator confined to `[0, 1]` could achieve (at most
`(1 − e^{−2})² = 0.748`); the biased one's is 3.5 times smaller although
its mean is three times the target. Unbiasedness is one
desirable property among several, and it can conflict with the others.

#### Exercises

**Exercise 6.4.** Verify that `E(−1)^X = e^{−2λ}` and
`Var(−1)^X = 1 − e^{−4λ}` for `X ~ Poisson(λ)`.

<details><summary>Answer</summary>

`E(−1)^X = e^{−λ}Σ(−λ)ˣ/x! = e^{−2λ}`, and since `((−1)^X)² = 1` the
variance is `1 − e^{−4λ}`: 0.981684 at `λ = 1` (Example 6.5).

</details>

**Exercise 6.5.** Bound the probability of Example 6.4 at `n = 256` with
Chebyshev's inequality and compare with the exact value.

<details><summary>Answer</summary>

`MSE = σ⁴(2n − 1)/n² = 0.0019493`, so the bound is `MSE/0.1² = 0.1949`;
the exact probability is 0.0231, eight times smaller. Chebyshev holds for
every law and is loose for each one ([§3.1.1](03-limit-theorems.md#311-averages-and-their-spread)).

</details>

**Exercise 6.6.** Is the sample standard deviation `s` unbiased for `σ`?
Compute `E s` for Gaussian data with `n = 16`.

<details><summary>Answer</summary>

No: the square root is concave, so `E s ≤ √(E s²) = σ` (Jensen). From the
chi law, `E s = c₄σ` with `c₄ = √(2/(n − 1)) Γ(n/2)/Γ((n − 1)/2) = 0.98348`
at `n = 16`; the program's `10⁵` data sets give 0.98361. Unbiasedness does
not survive a nonlinear change of parameter.

</details>

## 6.2 Sufficiency and the Rao–Blackwell Theorem

A thousand noise samples are a thousand numbers, but an estimator of the
noise power needs far fewer. This sub chapter makes "what the estimator
needs" precise, and shows that discarding the rest never hurts.

### 6.2.1 Sufficient Statistics

A statistic compresses the data. Some compressions lose information about
the parameter and some lose none; Fisher (1922) called the second kind
*sufficient*.

#### What the Data Can Forget

A statistic `T(X)` is *sufficient* for `θ` if the conditional law of the
data given `T` does not depend on `θ`. Once `T` is known, the rest of the
data is noise from a law that is the same for every `θ`, and such noise
says nothing about `θ`. A referee who knows the final score does not need
the order of the goals to say who won.

The qubit gives the cleanest case. Record `N` shots along one axis as 1
(up) or 0 (down), each up with probability `p = (1 + r·n)/2` by Born's rule
([§1.4.1](01-probability-born-rule.md#141-borns-rule-as-a-probability-law)). A particular sequence with `k` ups has probability
`pᵏ(1 − p)^{N−k}`, and the count has probability `C(N, k)pᵏ(1 − p)^{N−k}`.
Their ratio,

    P(sequence | k) = 1/C(N, k),

contains no `p`: given the count, every arrangement is equally likely
whatever the state. The count is sufficient.

**Example 6.6** (Given the count, the order of the shots carries no
information). One sequence of ten shots with seven ups, at three values of
`p`:

```text
--- Example 6.6: Given the count, the order of the shots carries no information
sequence 1101110101  (k = 7 up out of 10)
  p = 0.75: P(sequence) = 2.085686e-03  P(k = 7) = 0.250282  P(sequence | k) = 0.008333
  p = 0.50: P(sequence) = 9.765625e-04  P(k = 7) = 0.117187  P(sequence | k) = 0.008333
  p = 0.90: P(sequence) = 4.782969e-04  P(k = 7) = 0.057396  P(sequence | k) = 0.008333
1/C(10, 7) = 1/120 = 0.008333
```

The probabilities differ from state to state; their ratio is `1/120`
every time. A lab notebook that keeps
only the three up-counts of a tomography run (Example 6.24) has lost
nothing.

#### The Factorization Theorem

The definition needs the conditional law, which is usually awkward. The
*factorization theorem* gives a test that can be read off the density:
`T` is sufficient if and only if

    p(x | θ) = g(T(x), θ) h(x),

with `g` depending on the data only through `T` and `h` free of `θ`. For
discrete data the proof is two lines. If the factorization holds, then for
`T(x) = t`, `P(X = x | T = t) = g(t, θ)h(x)/Σ_{y: T(y)=t} g(t, θ)h(y)`, and
`g(t, θ)` cancels. Conversely, `p(x | θ) = P(T = t | θ)P(X = x | T = t)` is a
factorization when the second factor is `θ`-free.

In logarithms, `ln p(x | θ) = ln g(T(x), θ) + ln h(x)`. Two data sets with
the same `T` therefore have log-likelihoods that differ by a constant at
every `θ`: they rank every parameter value alike, and every
likelihood-based conclusion from them is the same. For Rayleigh envelopes,

    p(a | σ) = Πᵢ (aᵢ/σ²) e^{−aᵢ²/(2σ²)} = σ^{−2n} e^{−Σaᵢ²/(2σ²)} · Πᵢ aᵢ,

so `T = Σaᵢ²`, with `h(a) = Π aᵢ`.

**Example 6.7** (Two Rayleigh data sets with the same sum of squares). Two
sets of 100 envelopes (seed 612), the second rescaled to the first's
`Σa²`, and their log-likelihoods from `statkit.Rayleigh(s).logpdf`:

```text
--- Example 6.7: Two Rayleigh data sets with the same sum of squares
sum a^2: 78.781031 and 78.781031;  sum ln a: -40.2298 and -33.3408
sigma      l1(sigma)     l2(sigma)     l1 - l2
0.5500     -50.8789     -43.9900   -6.888956
0.6500     -47.3052     -40.4162   -6.888956
0.7071     -49.6957     -42.8067   -6.888956
0.7500     -52.7209     -45.8320   -6.888956
0.8500     -62.2457     -55.3568   -6.888956
MLE of sigma: 0.627619 and 0.627619
```

The data sets differ (their `Σ ln a` differ by 6.9), but the difference
of their log-likelihoods is the same at every `σ` and equals
`Σ ln a₁ − Σ ln a₂`, the `ln h` term. Their maximum is the same,
`σ̂ = 0.627619` from `statkit.RayleighMLE`.

The factorization picks out a sufficient statistic for each of the
course's laws:

| data | law | parameter | sufficient statistic |
|---|---|---|---|
| qubit shots along `x`, `y`, `z` | Bernoulli | Bloch vector `r` | up-counts `(k_x, k_y, k_z)` |
| photon counts | Poisson | mean `λ` | `Σxᵢ` |
| noise power | Exponential | mean `μ` | `Σxᵢ` |
| noise envelope | Rayleigh | scale `σ` | `Σaᵢ²` |
| one quadrature | Gaussian | `(μ, σ²)` | `(Σxᵢ, Σxᵢ²)` |
| clutter amplitude | Weibull, `c` known | scale `b` | `Σxᵢᶜ` |
| clutter amplitude | Weibull | `(c, b)` | the whole sorted sample |
| clutter intensity | K | `(ν, μ)` | the whole sorted sample |

The first six belong to the *exponential family*, densities of the form
`h(x) exp(η(θ)·T(x) − A(θ))`, for which a sum of a fixed function of each
observation is sufficient and its size does not grow with `n`. The Weibull
law with unknown shape and the K law are not in the family; their minimal
sufficient statistic is the sample up to order (the order statistics of
[§5.3](05-order-statistics.md#53-order-statistics)). That is why their fits in
[§6.4](#64-clutter-and-qubits-when-the-choice-matters) need numerical
optimization while the Rayleigh fit is one line.

#### Exercises

**Exercise 6.7.** Show by factorization that `Σxᵢ` is sufficient for the
mean of exponential noise power and of Poisson counts. What is `h(x)`?

<details><summary>Answer</summary>

Exponential: `μ^{−n}e^{−Σxᵢ/μ} · 1`, so `h = 1`. Poisson:
`e^{−nλ}λ^{Σxᵢ} · (Π xᵢ!)^{−1}`, so `h = 1/Π xᵢ!`.

</details>

**Exercise 6.8.** Show that `(Σxᵢ, Σxᵢ²)` is sufficient for `(μ, σ²)` of
Gaussian data, and that `(x̄, SS)` is too.

<details><summary>Answer</summary>

The joint density is `(2πσ²)^{−n/2} exp(−[Σxᵢ² − 2μΣxᵢ + nμ²]/(2σ²))`,
a function of `(Σxᵢ, Σxᵢ²)` only. The map to `(x̄, SS = Σx² − (Σx)²/n)` is
one-to-one, and a one-to-one function of a sufficient statistic is
sufficient.

</details>

**Exercise 6.9.** Why does the Weibull law with unknown shape have no
sufficient statistic of fixed size, and what does that mean for its MLE?

<details><summary>Answer</summary>

The log-density `ln c − c ln b + (c − 1) ln x − (x/b)ᶜ` couples `x` and `c`
through `xᶜ`. The likelihood needs `Σxᵢᶜ` for every trial `c`, which only
the whole sample provides, so each evaluation is a sum over all cells and
the MLE needs an iterative solve (Example 6.18).

</details>

### 6.2.2 Rao–Blackwell and Lehmann–Scheffé

The Rao–Blackwell theorem turns sufficiency into a recipe: average any
estimator over the data given the sufficient statistic, and the result is
never worse.

#### Conditioning Never Hurts

Let `θ̂` be any estimator, `T` sufficient, and `θ̃ = E[θ̂ | T]`. Because the
conditional law given `T` is free of `θ`, `θ̃` can be computed without
knowing `θ`. By the law of total expectation it has the same mean as `θ̂`,
and by the law of total variance
([§2.2.1](02-counting-noise.md#221-coherent-light-and-the-fano-factor)),

    Var θ̂ = Var E[θ̂ | T] + E Var[θ̂ | T] = Var θ̃ + E Var[θ̂ | T],

its variance is smaller by a nonnegative amount. Hence
`MSE(θ̃) ≤ MSE(θ̂)`, with equality only if `θ̂` was already a function of
`T` (Rao 1945; Blackwell 1947). The variance removed came from features of
the data, such as the order of the shots, that say nothing about `θ`. A
teacher who grades an exam by one randomly chosen question is unbiased but
noisy; averaging over the choice of question, given the full answer sheet,
removes the luck of the draw.

**Example 6.8** (Rao–Blackwellizing one shot). The first shot `X₁` is an
unbiased estimator of the up probability `p`, with variance `p(1 − p)`.
Given the count `k`, each shot is equally likely to be one of the `k` ups,
so `E[X₁ | k] = k/N`. Twenty thousand experiments of 1000 shots at
`p = 0.75`, the running qubit's `z` probability (seed 614):

```text
--- Example 6.8: Rao-Blackwellizing one shot
p = 0.75, N = 1000, 20000 experiments
first shot X1:      mean 0.7469  variance 0.189075  (exact p(1-p) = 0.187500)
E[X1 | k] = k/N:    mean 0.7498  variance 0.00018719  (exact p(1-p)/N = 0.00018750)
experiments with k = 750: 579, fraction with X1 = 1: 0.7651
```

Conditioning turns one shot into the sample proportion and divides the
variance by `N = 1000`. In the 579 experiments with exactly 750 ups, the
first shot was up in a fraction 0.765, within one standard error of
`750/1000`, as the symmetry argument says.

#### Completeness and the Best Unbiased Estimator

Rao–Blackwell improves; it does not promise the best. That needs
*completeness*: `T` is complete if the only `g` with `E_θ g(T) = 0` for all
`θ` is `g = 0`. Example 6.5 was a completeness argument: a power series in
`λ` that vanishes identically has zero coefficients. For full-rank
exponential families, the natural sufficient statistic is complete. The
theorem of Lehmann and Scheffé (1950) says that an unbiased function of a
complete sufficient statistic is the unique *uniformly minimum-variance
unbiased estimator* (UMVUE). Rao–Blackwellizing any unbiased estimator
gives an unbiased function of `T` no worse than it, and completeness
forces any two unbiased functions of `T` to coincide.

The recipe is therefore: start from any unbiased estimator, however crude,
and condition it on a complete sufficient statistic. The radar case is a
tail probability `p = P(X > 3)` of the noise power, wanted from `n = 16`
exponential cells of unknown mean. The *fraction of cells above 3* is
unbiased. Conditioning the indicator `1{X₁ > 3}` on `S = Σxᵢ`, and using
that `X₁/S` given `S` is Beta(1, n − 1) (Exercise 6.10), gives

    E[1{X₁ > t} | S] = (1 − t/S)₊^{n−1},

with `(·)₊ = max(·, 0)`: the UMVUE of `e^{−t/μ}`. A third candidate is the
*plug-in* `e^{−t/x̄}`, the MLE of `p` by invariance
([§6.3.2](#632-maximum-likelihood)).

**Example 6.9** (Three estimators of a tail probability from 16 exponential
cells). Means and variances by quadrature over `S ~ Gamma(16)` (exactly,
for the fraction), against 200,000 simulated data sets (seed 615):

```text
--- Example 6.9: Three estimators of a tail probability from 16 exponential cells
p = P(X > 3) = e^-3 = 0.049787
estimator                   mean (exact)   variance (exact)   Monte Carlo mean   variance   (2e5 data sets)
fraction above 3            0.049787       0.002957           0.049821       0.002952
Rao-Blackwell (1 - 3/S)^15  0.049787       0.001442           0.049870       0.001441
plug-in MLE exp(-3/x_bar)   0.054097       0.001357           0.054179       0.001356
variance ratio fraction/Rao-Blackwell: 2.05
```

Both unbiased estimators hit `p`, and conditioning halves the variance:
the fraction uses only whether each cell crossed 3, while the
Rao–Blackwell estimator learns about the tail from the bulk of the data
through `S`. The plug-in is biased upward by 8.7 %.

#### A Biased Estimator Can Still Win

**Example 6.10** (The biased plug-in has the smaller mean squared error).
The plug-in's MSE by quadrature, and a paired Monte Carlo comparison on
the same data sets:

```text
--- Example 6.10: The biased plug-in has the smaller mean squared error
MSE: fraction 0.002957, Rao-Blackwell 0.001442, plug-in 0.001376 (bias^2 1.86e-05)
Monte Carlo MSE: Rao-Blackwell 0.001441, plug-in 0.001376
```

The plug-in's squared bias, `1.9 × 10⁻⁵`, is smaller than its variance
advantage, so it beats the UMVUE by 5 % in MSE. The UMVUE pays for exact
unbiasedness: `(1 − 3/S)^{15}` is a steep function of `S` and amplifies its
scatter. As in Exercise 6.2, the use decides: pooled over many windows,
the unbiased estimator is safer.

#### Exercises

**Exercise 6.10.** Show that, given `S = s`, `X₁/s` has the Beta(1, n − 1)
density, and deduce that `(1 − t/S)₊^{n−1}` is unbiased for `e^{−t}`.

<details><summary>Answer</summary>

The joint density of `X₁` and `S − X₁ ~ Gamma(n − 1)` is
`e^{−x₁}(s − x₁)^{n−2}e^{−(s−x₁)}/(n − 2)!`; dividing by the Gamma(`n`)
density `s^{n−1}e^{−s}/(n − 1)!` gives `(n − 1)(s − x₁)^{n−2}/s^{n−1}`, which
in `u = x₁/s` is `(n − 1)(1 − u)^{n−2}`. Integrating from `t/s` to 1 gives
`(1 − t/s)^{n−1}`, and the tower property gives mean `P(X₁ > t) = e^{−t}`:
0.049787 at `t = 3`. The fraction above 3 has variance
`p(1 − p)/16 = 0.002957`, the Rao–Blackwell estimator 0.001442.

</details>

**Exercise 6.11.** In Example 6.8, compute `Var X₁ − Var(k/N)` exactly
with the law of total variance.

<details><summary>Answer</summary>

It is `E Var[X₁ | k] = E[(k/N)(1 − k/N)] = p(1 − p)(1 − 1/N) = 0.1873125`
at `p = 0.75`, `N = 1000`: all but a thousandth of the single shot's
variance is noise about the arrangement of the shots.

</details>

**Exercise 6.12.** For Gaussian data `s²` is the UMVUE of `σ²`, yet
`SS/(n + 1)` has a smaller MSE (Example 6.3). Is this a contradiction?

<details><summary>Answer</summary>

No. Lehmann–Scheffé ranks unbiased estimators only; `SS/(n + 1)` is biased
and outside the competition. Minimum variance among unbiased estimators
and minimum MSE among all estimators are different criteria, and Examples
6.3 and 6.10 show them choosing different winners.

</details>

## 6.3 Moments and Likelihood

So far each estimator was invented for its problem. This sub chapter gives
two general recipes, the method of moments and maximum likelihood, and
compares them on Rayleigh noise.

### 6.3.1 The Method of Moments and the Delta Method

The oldest recipe is Pearson's (1894): make the sample match the model in
its first few moments.

#### Matching Moments

A law with `m` unknown parameters has moments `m_k(θ) = E Xᵏ`, and the data
have sample moments `m̂_k = (1/n)Σxᵢᵏ`, which converge to them by the law of
large numbers. The *method of moments* (MoM) solves `m_k(θ̂) = m̂_k` for
`k = 1, …, m`. If `θ = h(m₁, …, m_m)` with `h` continuous, `θ̂ = h(m̂)` is
consistent. It is a tailor fitting a suit by chest and length: quick and
usually close, blind to everything else.

The moments to match are a choice. The Rayleigh law has `E a = σ√(π/2)`
and `E a² = 2σ²`, so either `σ̂₁ = ā√(2/π)` or `σ̂₂ = √(m̂₂/2)`. The module
has both, one line each, fitting along the last axis so that an array of
data sets is fitted in one call:

```python
class RayleighMLE(Estimator):
    def fit(self, a):
        return np.sqrt(np.mean(np.asarray(a, float) ** 2, axis=-1) / 2)

class RayleighMoM(Estimator):
    def fit(self, a):
        return np.mean(np.asarray(a, float), axis=-1) * math.sqrt(2 / math.pi)
```

The second-moment estimator is the class named `RayleighMLE`, because it
is also the maximum-likelihood estimator.

**Example 6.11** (Matching the first and the second moment of one envelope
data set). The first of 20,000 data sets of 100 noise envelopes (seed 602),
fitted by both moments and by numerical maximization of the
log-likelihood:

```text
--- Example 6.11: Matching the first and the second moment of one envelope data set
100 envelopes: mean a = 0.91816, mean a^2 = 0.99524
first moment  E a = sigma sqrt(pi/2):  sigma_hat = 0.73258   (RayleighMoM 0.73258)
second moment E a^2 = 2 sigma^2:       sigma_hat = 0.70542   (RayleighMLE 0.70542)
numerical maximum of the log-likelihood: sigma = 0.70542
```

The two moment estimates differ by 0.027, less than the standard deviation
of either (about 0.035 at `n = 100`); here the first moment happened to
land further from the truth. The numerical maximum of the likelihood
coincides with the second-moment estimate, as it must: the likelihood
depends on the data only through `Σa²`.

#### The Delta Method

The variance of a moment estimator comes from the variance of the sample
moments by the *delta method* of
[§5.1.2](05-order-statistics.md#512-the-delta-method-and-the-fano-factor). By the central limit theorem,
`√n(m̂ − m)` is approximately Gaussian with covariance `Σ_m`, the
covariance of `(X, X², …)` for one observation. Expanding `θ̂ = h(m̂)` to
first order, `θ̂ − θ ≈ ∇hᵀ(m̂ − m)`, so

    n Var θ̂ → ∇hᵀ Σ_m ∇h.

Since `Cov(Xʲ, Xᵏ) = m_{j+k} − m_j m_k`, an estimator built on moments up
to order `k` needs moments up to `2k` for its variance: a heavy tail that
inflates `E X⁴` makes anything built on `m̂₂` noisy, the story of
[§6.4.2](#642-k-distributed-clutter). The expansion gives only the leading
`1/n` term.

For `σ̂₁` the function is linear and the result exact:
`n Var σ̂₁ = (2/π)Var a = σ²(4/π − 1)`. For `σ̂₂ = h(m̂₂)` with
`h(m) = √(m/2)`, `h′ = 1/(4σ)` at `m = 2σ²`, and `a² = I² + Q²` is
exponential with mean `2σ²`, so `Var a² = 4σ⁴` and

    n Var σ̂₂ → (1/(4σ))² · 4σ⁴ = σ²/4.

**Example 6.12** (The delta method for √(m₂/2), against the exact
chi-square law). The exact finite-`n` variance is derived in
[§6.3.3](#633-rayleigh-envelopes-moments-against-likelihood):

```text
--- Example 6.12: The delta method for sqrt(m2/2), against the exact chi-square law
delta method: n Var = (1/(4 sigma))^2 x 4 sigma^4 = sigma^2/4 = 0.12500
exact at n = 100 (chi^2 with 200 d.o.f.): n Var = 0.12484
Monte Carlo, 20000 data sets: n Var = 0.12423
```

The delta method's 0.125 and the exact 0.12484 differ by an `O(1/n)`
correction of 0.1 %, and the Monte Carlo agrees with the exact value. The
value `σ²/4` is no accident: it is the inverse Fisher information of one
envelope (Example 6.15).

#### Exercises

**Exercise 6.13.** The Weibull moment estimator solves
`m̂₂/m̂₁² = R(c) = Γ(1 + 2/c)/Γ(1 + 1/c)²`. Write down the delta-method
variance of `ĉ`.

<details><summary>Answer</summary>

`R̂ = m̂₂/m̂₁²` has gradient `(−2m₂/m₁³, 1/m₁²)`, so `n Var R̂ → ∇ᵀΣ_m∇`,
with `Σ_m` built from `m_k = bᵏΓ(1 + k/c)` up to `k = 4`. Then
`n Var ĉ → n Var R̂/R′(c)²`, with
`R′(c) = −(2/c²)R(c)[ψ(1 + 2/c) − ψ(1 + 1/c)]` (`ψ` the digamma function).
At `c = 1.5`, `n Var ĉ = 1.53845` (Example 6.19).

</details>

**Exercise 6.14.** Why does an estimator built on `m̂_k` need `m_{2k}`?
Which moment does the K-clutter moment estimator lean on, and what is it at
`ν = 1`?

<details><summary>Answer</summary>

`Var m̂_k = (m_{2k} − m_k²)/n`. The K estimator uses `m̂₂`, so its variance
contains `E I⁴ = 576` at `ν = μ = 1`, against 24 for exponential noise of
the same mean.

</details>

**Exercise 6.15.** Estimate the mean `μ` of exponential noise power by
`μ̂ = √(m̂₂/2)`. Find its delta-method variance and compare with `x̄`.

<details><summary>Answer</summary>

`Var X² = 24μ⁴ − 4μ⁴ = 20μ⁴` and `h′ = 1/(4μ)`, so
`n Var μ̂ → 20μ⁴/16μ² = 1.25μ²` against `μ²` for `x̄`: efficiency 0.80.
Here, unlike the Rayleigh case, the second moment is the wrong one to
match, because `x̄` is the function of the sufficient statistic.

</details>

### 6.3.2 Maximum Likelihood

Fisher (1922) proposed a different principle: choose the parameter under
which the data actually observed were most probable.

#### The Likelihood Function

For independent observations with density `p(x | θ)`, the *likelihood* is
the joint density read as a function of `θ` with the data fixed:

    L(θ) = Πᵢ p(xᵢ | θ),       ℓ(θ) = ln L(θ) = Σᵢ ln p(xᵢ | θ).

The *maximum-likelihood estimator* (MLE) maximizes `ℓ`. At a smooth
interior maximum it solves the *likelihood equation* `∂ℓ/∂θ = 0`; the
derivative of one observation's log-density is the *score*.

Picture `ℓ(θ)` as a landscape over parameter space, shaped by the data,
with the MLE at its summit. A sharp peak means the data pin `θ` down; a
broad plateau means many values explain them about equally well. The
sharpness is the curvature at the summit, `−ℓ″(θ̂)`, the *observed
information*; its expectation per observation, `I(θ)`, is the *Fisher
information*. This book writes `I(θ)` per observation and `I_n = nI(θ)`
for `n` observations, the notation of
[§7.1](07-cramer-rao.md#71-score-and-fisher-information).

`L(θ)` is not a probability density in `θ`: it is a density in `x`
evaluated at the data, and it need not integrate to one over `θ`
(Exercise 6.19). [Chapter 10](10-bayesian-inference.md) adds a prior and turns it into one.

For the qubit's `z` shots, `ℓ(p) = k ln p + (N − k) ln(1 − p) + const`, the
likelihood equation `k/p = (N − k)/(1 − p)` gives `p̂ = k/N`, and

    −ℓ″(p̂) = k/p̂² + (N − k)/(1 − p̂)² = N/(p̂(1 − p̂)).

Its inverse square root is the binomial standard error `√(p̂(1 − p̂)/N)`:
the width of the peak *is* the error bar.

**Example 6.13** (The likelihood of the z-axis shots). The tomography run
of Example 6.24 (seed 607) counted 769 ups in 1000 shots along `z`. The
log-likelihood against the parabola its curvature predicts:

```text
--- Example 6.13: The likelihood of the z-axis shots
k = 769 up out of N = 1000 along z; MLE p_hat = k/N = 0.769
   p      l(p) - l(p_hat)   quadratic -(p - p_hat)^2 N/(2 p_hat(1 - p_hat))
  0.700     -11.9189          -13.4008
  0.730      -3.9867           -4.2812
  0.750      -0.9797           -1.0161
  0.769       0.0000            0.0000
  0.790      -1.2983           -1.2413
  0.820      -8.2454           -7.3210
curvature -l''(p_hat) = N/(p_hat(1 - p_hat)) = 5629.4; width 1/sqrt(curvature) = 0.01333
```

Near the summit the log-likelihood is a parabola: at the true `p = 0.75`,
1.4 widths away, the parabola is 4 % off. Further out it is lopsided,
falling faster than the parabola toward `p = 1` (8.25 against 7.32 at
0.82) and slower toward `p = 0` (11.92 against 13.40 at 0.70). The truth
sits 0.98 below the summit, an ordinary distance:
[§9.3.1](09-confidence-intervals.md#931-the-likelihood-ratio-interval) shows that a drop of 1.92 marks the edge of a 95 % interval.

#### Invariance

If `θ̂` maximizes `L` and `g` is one-to-one, then `g(θ̂)` maximizes the
likelihood written in `η = g(θ)`, which takes the same values relabelled.
The MLE of a function is the function of the MLE (for a `g` that is not
one-to-one, with the induced likelihood). This *invariance* makes
`e^{−3/x̄}` the MLE of the tail probability of Example 6.9, and `e^{−2X}`
that of `e^{−2λ}` in Example 6.5.

Unbiasedness has no such property: if `σ̂²` is unbiased for `σ²`, then
`√σ̂²` is biased for `σ` (Exercise 6.6). An estimator unbiased for the noise
power is biased for its amplitude and its level in dB. Maximum likelihood
gives one consistent model however the engineer chooses to describe it.

**Example 6.14** (Invariance: one envelope data set, three
parametrizations). The Rayleigh log-likelihood of Example 6.11's data,
maximized numerically over `σ`, over `σ²`, and over the power `P = 2σ²`:

```text
--- Example 6.14: Invariance: one envelope data set, three parametrizations
maximize over sigma:            sigma_hat   = 0.705421
maximize over sigma^2:          sigma^2_hat = 0.497618   (sigma_hat^2 = 0.497618)
maximize over power 2 sigma^2:  P_hat       = 0.995237   (2 sigma_hat^2 = 0.995237)
```

Three optimizers, each in its own variable, find the same model:
`0.497618 = 0.705421²` and `0.995237 = 2 × 0.705421²`.

#### Why the Summit Is Near the Truth

Two asymptotic results make maximum likelihood the default. Both need
*regularity*: the support of `p(x | θ)` does not depend on `θ`, the true
`θ₀` is interior, `ln p` is smooth in `θ`, and different `θ` give
different laws.

*Consistency.* By the law of large numbers `ℓ(θ)/n → E_{θ₀} ln p(X | θ)`,
and

    E_{θ₀} ln p(X | θ) − E_{θ₀} ln p(X | θ₀) = −D(p_{θ₀} ‖ p_θ),

minus the relative entropy (Kullback–Leibler divergence) of the model from
the truth. Gibbs' inequality (the computational-physics book, §9.2.1) says
`D ≥ 0`, with equality only at `θ₀`, so the limit of `ℓ/n` peaks at `θ₀`
and the MLE is drawn there. Maximum likelihood chooses the model closest
to the data in relative entropy; if the family misses the truth, the MLE
converges to its closest member.

*Asymptotic normality.* Expanding the likelihood equation about `θ₀`,
`0 = ℓ′(θ̂) ≈ ℓ′(θ₀) + (θ̂ − θ₀)ℓ″(θ₀)`. The score sum `ℓ′(θ₀)` has mean zero
and variance `nI(θ₀)` and is Gaussian by the central limit theorem;
`−ℓ″(θ₀)/n → I(θ₀)` by the information identity
`E[score²] = −E[∂² ln p]`. Dividing,

    θ̂ − θ₀ ≈ ℓ′(θ₀)/(−ℓ″(θ₀)) ~ N(0, 1/(n I(θ₀))).

[§7.2](07-cramer-rao.md#72-the-cramérrao-bound) shows that no unbiased estimator beats `1/I_n` (the Cramér–Rao
bound), so the MLE attains the bound asymptotically. At finite `n` it
attains it exactly only when an *efficient* estimator, unbiased with
variance `1/I_n`, exists; then that estimator is the MLE.

**Example 6.15** (The score of the Rayleigh law: mean zero, variance
4/σ²). For one envelope `ln p = ln a − 2 ln σ − a²/(2σ²)`, with score
`−2/σ + a²/σ³` and second derivative `2/σ² − 3a²/σ⁴`. Both integrated
against the Rayleigh density, and the expected log-likelihood at five
trial scales:

```text
--- Example 6.15: The score of the Rayleigh law: mean zero, variance 4/sigma^2
sigma = 1/sqrt(2): |E score| < 1e-12: True, E score^2 = 8.000000, -E d2 ln p = 8.000000, 4/sigma^2 = 8.000000
expected log-likelihood per envelope E ln p(a | s):
  s = 0.6000: -0.655845   (minus the K-L divergence from the truth: -0.060385)
  s = 0.6500: -0.610474   (minus the K-L divergence from the truth: -0.015013)
  s = 0.7071: -0.595461   (minus the K-L divergence from the truth: +0.000000)
  s = 0.7500: -0.602133   (minus the K-L divergence from the truth: -0.006672)
  s = 0.8000: -0.623571   (minus the K-L divergence from the truth: -0.028110)
```

The score averages to zero, its mean square and the mean negative
curvature agree with `RayleighMLE().fisher(σ, 1) = 4/σ² = 8`, and the
expected log-likelihood peaks at the true `σ`, falling by the
Kullback–Leibler divergence `2 ln(s/σ) + σ²/s² − 1` (Exercise 6.18). The
asymptotic variance `1/(8n) = σ²/(4n)` is the delta-method result of
Example 6.12.

#### Exercises

**Exercise 6.16.** Derive the MLE of `r_z` from `k` ups in `N` shots along
`z`, with `p = (1 + r_z)/2`, and the curvature at the maximum.

<details><summary>Answer</summary>

`ℓ = k ln(1 + r) + (N − k) ln(1 − r) + const` gives `r̂ = 2k/N − 1` (that is
`2p̂ − 1`, by invariance) and curvature `N/(1 − r̂²)`. For `k = 769` the width
is `√((1 − 0.538²)/1000) = 0.0267`, twice that of `p̂` in Example 6.13.

</details>

**Exercise 6.17.** What is the MLE of `P(X > 3)` from 16 exponential cells,
and is it unbiased?

<details><summary>Answer</summary>

`e^{−3/x̄}` by invariance. The mean `x̄` is unbiased, but `e^{−3/x̄}` is not:
its mean is 0.054097 against 0.049787 (Example 6.9).

</details>

**Exercise 6.18.** Prove `E_{θ₀} ln p(X | θ) ≤ E_{θ₀} ln p(X | θ₀)` with
Jensen's inequality, and find the Kullback–Leibler divergence between
Rayleigh laws of scales `σ` and `s`.

<details><summary>Answer</summary>

`E_{θ₀} ln[p_θ/p_{θ₀}] ≤ ln E_{θ₀}[p_θ/p_{θ₀}] = ln ∫p_θ dx = 0`. For
Rayleigh laws, `ln p_σ − ln p_s = 2 ln(s/σ) − a²/(2σ²) + a²/(2s²)`, and with
`E a² = 2σ²`, `D = 2 ln(s/σ) + σ²/s² − 1`: 0.060385 at `σ = 1/√2`, `s = 0.6`
(Example 6.15).

</details>

**Exercise 6.19.** Show that `L(p) = C(N, k)pᵏ(1 − p)^{N−k}` integrates over
`p ∈ [0, 1]` to `1/(N + 1)`. What does that say about `L` as a density?

<details><summary>Answer</summary>

The Beta integral gives `C(N, k) k!(N − k)!/(N + 1)! = 1/(N + 1)`, 1/1001
for Example 6.13, as the program's quadrature confirms. `L` is not a
density for `p`; normalized, it is the posterior for a uniform prior
([Chapter 10](10-bayesian-inference.md)), a different object.

</details>

### 6.3.3 Rayleigh Envelopes: Moments Against Likelihood

For the noise envelope the likelihood can be handled exactly at every `n`,
which makes it the cleanest test of the two recipes.

#### The Exact Finite-n Law

The log-likelihood `Σ ln aᵢ − 2n ln σ − Σaᵢ²/(2σ²)` has derivative
`−2n/σ + Σaᵢ²/σ³`, which vanishes at

    σ̂ = √(Σaᵢ²/(2n)),

the second-moment estimator. Each `aᵢ²/σ² = (Iᵢ² + Qᵢ²)/σ²` is `χ²₂` (the
random walk of two Gaussian steps of
[§1.3.1](01-probability-born-rule.md#131-complex-noise-and-the-rayleigh-envelope)), so `Σaᵢ²/σ² ~ χ²_{2n}`,
and the mean of the square root of a `χ²_k` variable,
`√2 Γ((k + 1)/2)/Γ(k/2)`, gives

    E σ̂ = σ Γ(n + ½)/(Γ(n)√n),       Var σ̂ = σ² − (E σ̂)².

The gamma ratio is about `1 − 1/(8n)`: the MLE is low by `σ/(8n)`. The
moment estimator `ā√(2/π)` is exactly unbiased, with variance
`σ²(4/π − 1)/n`.

**Example 6.16** (Rayleigh envelopes: method of moments against maximum
likelihood, n = 100). All 20,000 data sets of 100 envelopes (seed 602),
each estimator applied in one call to the 20,000 × 100 array:

```text
--- Example 6.16: Rayleigh envelopes: method of moments against maximum likelihood, n = 100
20000 data sets of 100 envelopes (seed 602)
n Var: MLE 0.12423 (exact 0.12484, CRB sigma^2/4 = 0.12500), MoM 0.13563 (exact 0.13662)
bias:  MLE -0.00091 (exact -0.00088), MoM -0.00018 (exact 0)
asymptotic efficiency of MoM: 1/(4(4/pi - 1)) = 0.9149
correlation of the two estimates over the data sets: 0.9561 (asymptotic sqrt(efficiency) = 0.9565)
```

Every number agrees with its exact value within the Monte Carlo error. The
MLE's exact variance, `0.12484/n`, lies just *below* the Cramér–Rao value
`σ²/(4n) = 0.125/n`. That is allowed: the bound is for unbiased
estimators, and the MLE is biased by `−0.00088` (Exercise 6.21 applies the
bound for a biased estimator). The moment estimator is unbiased and has
9 % more variance. Across data sets the two estimates are correlated by
0.956, the square root of the efficiency defined next, as it must be when
one estimator is efficient (Exercise 6.22). The notebook overlays the two
histograms on their normal limits.

#### Efficiency

The *efficiency* of an (asymptotically) unbiased estimator is the ratio of
the smallest achievable variance `1/I_n` to its own. For the Rayleigh
moment estimator

    e = (σ²/4)/(σ²(4/π − 1)) = 1/(4(4/π − 1)) = 0.9149.

Efficiency is an exchange rate between estimators and data: since variance
scales as `1/n`, an estimator of efficiency `e` needs `1/e` times as many
observations to match an efficient one.

**Example 6.17** (What the moment estimator's lost 8.5 % costs in
envelopes). How many envelopes the moment estimator needs to match the
MLE's exact variance at `n = 100`:

```text
--- Example 6.17: What the moment estimator's lost 8.5 % costs in envelopes
MLE at n = 100: Var = 0.0012484; MoM at n = 109: 0.0012534, at n = 110: 0.0012420
MoM needs 110 envelopes to match the MLE's 100 (n/efficiency = 109.3)
```

Ten more envelopes, as `100/0.915 = 109.3` predicts. For Rayleigh noise
the moment estimator is almost free, and its exact unbiasedness, or its
lower sensitivity to an occasional strong interferer (the mean of `a`
reacts less than the mean of `a²`,
[§5.2](05-order-statistics.md#52-robust-statistics)), may well be worth 10 %. The
next sub chapter shows that this comfort does not survive a heavier tail.

#### Exercises

**Exercise 6.20.** Derive the efficiency 0.9149 from `Var a = (2 − π/2)σ²`
and `I(σ) = 4/σ²`.

<details><summary>Answer</summary>

`n Var(ā√(2/π)) = (2/π)(2 − π/2)σ² = σ²(4/π − 1)`, against `1/I = σ²/4`:
`e = 1/(4(4/π − 1)) = 0.9149`.

</details>

**Exercise 6.21.** For an estimator with `E σ̂ = kσ`, the Cramér–Rao bound
of [Chapter 7](07-cramer-rao.md) becomes `Var σ̂ ≥ k²/I_n`. Check that the Rayleigh MLE at
`n = 100` respects it, and that the unbiased `σ̂/k` has a variance above
`σ²/(4n)`.

<details><summary>Answer</summary>

`k = Γ(100.5)/(10 Γ(100)) = 0.9987508 ≈ 1 − 1/800`. The bound gives
`n Var ≥ k²σ²/4 = 0.124688`, below the exact 0.124843. The unbiased `σ̂/k`
has `n Var = 0.124843/k² = 0.125156 > 0.125`.

</details>

**Exercise 6.22.** Let `T` be efficient and `U` any other unbiased
estimator. Show that `Cov(T, U) = Var T`, hence `corr(T, U) = √e(U)`.
Compare with Example 6.16.

<details><summary>Answer</summary>

`T + λ(U − T)` is unbiased for every `λ`, and its variance
`Var T + 2λ Cov(T, U − T) + λ²Var(U − T)` cannot fall below `Var T`; for
small `λ` of either sign that requires `Cov(T, U − T) = 0`. Then
`corr = Var T/√(Var T Var U) = √e`. For the Rayleigh pair `√0.9149 = 0.9565`,
against 0.9561 from the 20,000 data sets.

</details>

## 6.4 Clutter and Qubits: When the Choice Matters

The Rayleigh comparison ended in a near tie. This sub chapter repeats it on
three harder problems: Weibull clutter, with two parameters and no
closed-form MLE; K clutter, whose heavy tail ruins the moment estimator;
and the qubit, whose parameter space has an edge that the unbiased
estimator ignores.

### 6.4.1 Weibull Clutter

At fine resolution, sea and land clutter is spikier than Rayleigh noise.
The Weibull amplitude law `P(A > a) = exp(−(a/b)ᶜ)` adds a shape `c` to the
scale `b` (the radar engineering book, §9.4.2); `c = 2` is Rayleigh. The
course's running clutter has `c = 1.5` and unit mean power,
`b = 1/√Γ(1 + 2/c) = 0.9165`
([§2.4.2](02-counting-noise.md#242-weibull-clutter)), and density
`p(x | c, b) = (c/b)(x/b)^{c−1}e^{−(x/b)ᶜ}`.

#### The Profile Equation

The log-likelihood of `n` cells is

    ℓ(c, b) = n ln c − nc ln b + (c − 1) Σ ln xᵢ − Σ (xᵢ/b)ᶜ.

The equation for the scale, `∂ℓ/∂b = −nc/b + (c/b)Σ(xᵢ/b)ᶜ = 0`, gives
`b̂ᶜ = mean(xᶜ)` for any trial `c`. Substituting `b̂(c)` back gives the
*profile log-likelihood*, a function of `c` alone: the ridge line of the
two-dimensional landscape. Its stationarity condition (Exercise 6.24) is

    g(c) = Σ xᵢᶜ ln xᵢ / Σ xᵢᶜ − 1/c − mean(ln x) = 0.

The first term is the mean of `ln x` weighted by `xᶜ`; its derivative in `c`
is the weighted variance of `ln x`, so it increases toward `ln max x`, and
`−1/c` increases too. So `g` rises from `−∞` to a positive value and has
exactly one root, which `statkit.WeibullMLE` brackets on `[0.05, 50]` and
finds with Brent's method:

```python
def fit(self, x):
    x = np.asarray(x, float)
    lx = np.log(x)

    def g(c):
        xc = x**c
        return (xc @ lx) / xc.sum() - 1 / c - lx.mean()
    c = optimize.brentq(g, 0.05, 50, xtol=1e-12)
    return c, float(np.mean(x**c) ** (1 / c))
```

The moment estimator `statkit.WeibullMoM` solves
`weibull_moment_ratio(c) = m̂₂/m̂₁²`, where the ratio
`Γ(1 + 2/c)/Γ(1 + 1/c)²` falls monotonically toward 1, and then sets
`b̂ = x̄/Γ(1 + 1/ĉ)`.

**Example 6.18** (Fitting one Weibull data set of 500 cells). The first of
400 data sets of the running clutter (seed 603), fitted by both statkit
estimators and, as an independent maximizer, by SciPy's
`weibull_min.fit(x, floc=0)`:

```text
--- Example 6.18: Fitting one Weibull data set of 500 cells
true (c, b) = (1.5, 0.9165)
MLE (WeibullMLE):            c = 1.5043, b = 0.8868
MLE (scipy weibull_min.fit): c = 1.5042, b = 0.8868
MoM (WeibullMoM):            c = 1.4998, b = 0.8861
profile equation g(c) = sum x^c ln x/sum x^c - 1/c - mean ln x:
  g(1.0) = -0.4982  g(1.3) = -0.1658  g(1.6) = +0.0666  g(2.0) = +0.2923
```

The two maximum-likelihood fits agree within 10⁻⁴, and the
profile function changes sign between 1.3 and 1.6, rising throughout. On
this data set the moment estimate is the closer one (1.4998 against
1.5043): with an efficiency near 0.9 the two trade places often, and only
many data sets rank them.

#### The Fisher Matrix

With two parameters, the Fisher information is a matrix
`I_{jk} = −E ∂² ln p/∂θⱼ∂θₖ`, and the MLE's asymptotic covariance is its
inverse over `n`. Substitute `z = (x/b)ᶜ`, a unit exponential when `x` is
Weibull, with `ln(x/b) = (ln z)/c`. The second derivatives of `ln p` are

    ∂²/∂b² = −(c/b²)(z − 1) − (c²/b²) z,
    ∂²/∂c² = −1/c² − z (ln z)²/c²,
    ∂²/∂c∂b = (z − 1)/b + z ln z/b.

Differentiating `E zˢ = Γ(1 + s)` at `s = 1` gives `E z ln z = 1 − γ` and
`E z(ln z)² = (1 − γ)² + π²/6 − 1`, with `γ = 0.5772…` Euler's constant, so

    I_cc = [(1 − γ)² + π²/6]/c²,     I_cb = −(1 − γ)/b,     I_bb = (c/b)².

`WeibullMLE().fisher((c, b), n)` returns `n` times this matrix. In the
inverse the `(1 − γ)²` terms cancel:

    [I⁻¹]_cc = I_bb/(I_cc I_bb − I_cb²) = (c/b)²/(π²/(6b²)) = 6c²/π².

**Example 6.19** (Weibull clutter, c = 1.5: 400 data sets of 500 cells).
The closed-form Fisher matrix against a quadrature of `E[score scoreᵀ]`,
the moment estimator's delta-method variance (Exercise 6.13), and both
estimators on all 400 data sets:

```text
--- Example 6.19: Weibull clutter, c = 1.5: 400 data sets of 500 cells
Fisher matrix per cell (closed form):  I_cc = 0.81052  I_cb = -0.46133  I_bb = 2.67894
Fisher matrix per cell (quadrature):   I_cc = 0.81052  I_cb = -0.46133  I_bb = 2.67894
n Var c_hat: inverse Fisher 1.36784 = 6c^2/pi^2 = 1.36784; MoM (delta method) 1.53845
sd of c_hat: MLE 0.0536 (asymptotic 0.0523), MoM 0.0554 (delta method 0.0555)
mean c_hat: MLE 1.5058, MoM 1.5073; asymptotic efficiency of MoM 0.889
```

Closed form and quadrature agree to every printed digit. The simulated
standard deviations agree with the asymptotic ones within their sampling
error (400 data sets fix a standard deviation to about 3.5 %), and both
means sit above 1.5, by 2.2 and 2.6 standard errors: the shape estimators
carry a small upward bias of order `1/n`, a few thousandths at `n = 500`,
as large as the sampling error here. For a moderately spiky Weibull the
moment estimator keeps 89 % efficiency. The notebook plots the 400 pairs
of estimates.

#### The Price of a Nuisance Parameter

The shape sets a detector's threshold multiplier; the scale is a *nuisance
parameter*, needed to describe the data but not wanted for itself. Not
knowing it costs precision. With `b` known, `n Var ĉ = 1/I_cc`; with `b`
estimated,

    [I⁻¹]_cc = 1/(I_cc (1 − ρ²)),     ρ = −I_cb/√(I_cc I_bb).

The likelihood landscape is a ridge running diagonally across the
`(c, b)` plane. Knowing `b` cuts across the ridge, where it is narrow; not
knowing it means walking along it, which is longer by `1/(1 − ρ²)`.

**Example 6.20** (What the unknown scale costs the shape estimate). The two
variances, the correlation of the estimates predicted by the inverse
Fisher matrix, and the correlation seen in the 400 fits:

```text
--- Example 6.20: What the unknown scale costs the shape estimate
n Var c_hat: scale known 1/I_cc = c^2/((1 - gamma)^2 + pi^2/6) = 1.23377; scale unknown [I^-1]_cc = 1.36784
ratio 1.1087: not knowing b costs 10.9 % in variance; asymptotic correlation of (c_hat, b_hat) +0.3131
sample correlation of (c_hat, b_hat) over the 400 MLE fits: +0.303
```

Estimating the scale costs 10.9 % in variance, and Exercise 6.25 shows the
figure is the same for every Weibull law. The estimates of `c` and `b` are
positively correlated: a data set whose largest cells came out small looks
less spiky (larger `c`), and at that larger `c` the factor `Γ(1 + 1/c)`
is smaller, so the same mean needs a larger scale. The sample correlation
0.303 matches the predicted 0.313.

#### Exercises

**Exercise 6.23.** How many cells fix a Weibull shape near 1.5 to ±0.05 at
one standard error with the MLE? With the moment estimator?

<details><summary>Answer</summary>

`n = ⌈6c²/(π² · 0.05²)⌉ = ⌈1.36784/0.0025⌉ = 548` for the MLE and
`⌈1.53845/0.0025⌉ = 616` for the moment estimator.

</details>

**Exercise 6.24.** Derive `g(c) = 0` from `∂ℓ/∂c = 0` and
`b̂ᶜ = mean(xᶜ)`.

<details><summary>Answer</summary>

`∂ℓ/∂c = n/c + Σ ln(xᵢ/b) − Σ(xᵢ/b)ᶜ ln(xᵢ/b)`. With
`(xᵢ/b)ᶜ = n xᵢᶜ/Σxⱼᶜ`, the last sum is `n Σxᵢᶜ ln xᵢ/Σxⱼᶜ − n ln b`, and its
`n ln b` cancels that of the middle sum. Dividing by `−n` leaves `g(c) = 0`.

</details>

**Exercise 6.25.** Show that `ρ² = (1 − γ)²/((1 − γ)² + π²/6)` for every
Weibull law, and evaluate `1/(1 − ρ²)`.

<details><summary>Answer</summary>

In `I_cb²/(I_cc I_bb)` the factors `b` and `c` cancel. Numerically
`ρ² = 0.09801` and `1/(1 − ρ²) = 1.10866`, the 10.9 % of Example 6.20 at
any shape and scale.

</details>

### 6.4.2 K-Distributed Clutter

The K distribution describes sea clutter as a product of two random
processes on different time scales (the radar engineering book, §9.4.2).
Its tail is heavier than Weibull's, and this is where the method of
moments fails.

#### Speckle Times Texture

The interference of many small scatterers in a cell changes within
milliseconds and makes the intensity exponential about its local mean:
the *speckle*, the law of receiver noise power. The local mean changes
over seconds as swells bunch and tilt the small waves: the *texture*, a
gamma variable of shape `ν` and mean `μ`. The intensity is

    I = τ s,     τ ~ Gamma(ν, μ/ν),     s ~ Exp(1),

with density

    p(I) = (2/Γ(ν)) (ν/μ)^{(ν+1)/2} I^{(ν−1)/2} K_{ν−1}(2√(νI/μ)),

`K` being the modified Bessel function of the second kind. Small `ν` is
spiky; `ν → ∞` freezes the texture and leaves exponential clutter.
`statkit.KClutter(nu, mean)` evaluates `logpdf` and `sf` through the scaled
Bessel function `kve`, accurate far into the tail. Independence of the
factors gives the moments:

    E Iᵏ = E τᵏ E sᵏ = μᵏ k! Γ(ν + k)/(Γ(ν) νᵏ).

**Example 6.21** (The K law at ν = 1: density and moments). At `ν = μ = 1`
the moments are `(k!)²`: 1, 4, 36, 576. They are checked by quadrature and
by two million samples (seed 616), and the tail at ten times the mean is
compared with exponential noise:

```text
--- Example 6.21: The K law at nu = 1: density and moments
k   E I^k formula   quadrature     sample mean (2e6 draws)
1          1.0        1.00000          1.002
2          4.0        4.00000          4.023
3         36.0       36.00000         36.511
4        576.0      576.00000        597.061
standard error of the sample fourth moment: sqrt(((8!)^2 - 576^2)/2e6) = 28.5
integral of the density: 1.0000000000; P(I > 10) = 0.005968 (exponential: 0.000045)
```

The quadrature matches the formula exactly. The sample fourth moment is
597, 3.7 % high, yet only 0.7 of its standard error of 28.5, because that
error is set by `E I⁸ = (8!)² ≈ 1.6 × 10⁹`. Two million cells pin down
`E I⁴` only to 5 %, and the moment estimator below leans on it. The tail
shows why: at ten times the mean, K clutter exceeds the level 0.6 % of
the time, about 130 times as often as exponential noise.

#### Sixty Against Five

Matching `m₁ = μ` and `m₂ = 2μ²(1 + 1/ν)` gives `statkit.KMoM`:

    ν̂ = 1/(m̂₂/(2m̂₁²) − 1),     μ̂ = m̂₁.

At `ν = μ = 1`, `(m₁, m₂) = (1, 4)` and `q = m₂/(2m₁²) = 2`, so
`∂ν/∂m₁ = m₂/(m₁³(q − 1)²) = 4` and `∂ν/∂m₂ = −1/(2m₁²(q − 1)²) = −½`. From
the moments 1, 4, 36, 576: `Var I = 3`, `Cov(I, I²) = 32`,
`Var I² = 560`. The delta method gives

    n Var ν̂ = 4² · 3 + 2 · 4 · (−½) · 32 + (½)² · 560 = 48 − 128 + 140 = 60.

The MLE has no closed form. `statkit.KMLE` maximizes the summed
`KClutter.logpdf` by the Nelder–Mead simplex method in `(ln ν, ln μ)`
(logarithms keep both positive), starting from the moment estimate. Its
Fisher matrix needs quadrature; the program computes it both as
`E[score scoreᵀ]` and as `−E[Hessian]`, with derivatives by finite
differences.

**Example 6.22** (K clutter, ν = 1: sixty against five). The two Fisher
matrices, the asymptotic variances, and both estimators on one data set of
1000 cells (seed 604):

```text
--- Example 6.22: K clutter, nu = 1: sixty against five
Fisher per cell, E[score score^T]: I_nn = 0.22510  I_nm = 0.09738  I_mm = 0.40260
Fisher per cell, -E[Hessian]:      I_nn = 0.22512  I_nm = 0.09735  I_mm = 0.40264
n Var nu_hat: MLE 4.962 (inverse Fisher); MoM 60.000 = 16(3) - 4(32) + 560/4 = 48 - 128 + 140
efficiency of MoM 0.083 = 1/12.1
one data set of 1000 cells (seed 604): MoM (nu, mu) = (1.371, 0.952), MLE (nu, mu) = (1.146, 0.957)
asymptotic sd at n = 1000: MLE 0.0704, MoM 0.2449; errors in those sd: MLE +2.07, MoM +1.51
log-likelihood: at the MLE -804.315, at the MoM estimate -806.863, at the truth -805.993
```

The two forms of the information agree within 10⁻⁴. The MLE's
`n Var ν̂` is 4.962, the moment estimator's 60: an efficiency of 0.083.
For the same precision the moment estimator needs 12.1 times the cells,
which is twelve times the time on target or a sea patch twelve times
larger assumed to share one shape. On this data set the MLE is 2.07 of its
standard deviations (0.070) high and the moment estimate 1.51 of its much
larger ones (0.245). The likelihood ranks the candidates as it should: the
MLE best, the truth 1.7 units lower (an ordinary gap for two parameters),
the moment estimate worst. The notebook draws the contours.

#### When the Moment Estimator Breaks

The moment formula can also fail outright. Whenever a window happens to be
no spikier than exponential noise, `m̂₂ ≤ 2m̂₁²` and `ν̂` comes out negative
or infinite, describing no K law. In long data sets this is rare; in a
32-cell CFAR reference window it is not.

**Example 6.23** (Short windows: where the moment estimator breaks).
Failures in 20,000 windows of 32 cells (seed 605) and 200,000 more (seed
606); then, for the first failing window, the *profile likelihood* in `ν`
(the likelihood maximized over `μ` at each fixed `ν`):

```text
--- Example 6.23: Short windows: where the moment estimator breaks
32-cell windows with m2 <= 2 m1^2 (nu_hat < 0 or infinite): 0.0242 of 20000 (seed 605), 0.0255 of 200000 (seed 606)
first failing window: m1 = 1.0431, m2/(2 m1^2) = 0.9184, nu_hat = -12.26
profile log-likelihood max over mu of l(nu, mu):
  nu = 0.5: -41.574  nu = 1: -36.490  nu = 2: -34.496  nu = 5: -33.787  nu = 10: -33.584  nu = 20: -33.472  nu = 50: -33.400
  exponential limit (nu -> infinity): -33.349
```

One window in forty gives a moment estimate that is not a K law, and the
two runs agree. In the failing window the moment ratio is 0.918, below
the exponential value 1, and the formula returns `ν̂ = −12.3`. The
likelihood answers sensibly: its profile rises toward the exponential
limit and approaches it from below, so the MLE says "`ν = ∞`, no texture
detected", the honest conclusion from 32 cells that look like noise. (In
some failing windows the shape of the whole sample still favours a finite
`ν`, and the profile has an interior maximum.) A numerical maximizer must
handle this boundary. `KMLE` has no upper limit on `ν` and wanders toward
large values; beyond `ν` of a few hundred the scaled Bessel function in
`KClutter.logpdf` overflows and small intensities get log-density `+∞`,
which the search then chases. A production estimator should cap `ν` or
test the exponential model first.

#### Exercises

**Exercise 6.26.** Derive the K moments from `I = τs`, and check 576 at
`ν = μ = 1`, `k = 4`.

<details><summary>Answer</summary>

`E sᵏ = k!`, and for `τ ~ Gamma(ν, μ/ν)`, `E τᵏ = (μ/ν)ᵏΓ(ν + k)/Γ(ν)`; by
independence `E Iᵏ` is the product. At `ν = μ = 1`,
`E I⁴ = 4! · Γ(5) = 24 · 24 = 576`.

</details>

**Exercise 6.27.** How many cells does each estimator need to fix `ν = 1`
to ±0.1 at one standard deviation?

<details><summary>Answer</summary>

`4.962/0.01 → 497` cells for the MLE, `60/0.01 = 6000` for the moment
estimator. A 32-cell window gives `ν` to no better than
`√(4.962/32) ≈ 0.39` even by maximum likelihood: shape estimation needs
many windows or scans.

</details>

**Exercise 6.28.** A detector sets its threshold from the `ν̂` of its
reference window. What should it do where the moment estimator fails, and
why is dropping those windows a biased choice?

<details><summary>Answer</summary>

Use the likelihood, which points either to the exponential limit (use the
exponential multiplier) or to a finite `ν`. Dropping the windows with
`m̂₂ ≤ 2m̂₁²` keeps only the spikier-looking ones, so the surviving `ν̂` are
biased toward spiky clutter and the thresholds too high, costing
detections. Discarding estimates by their value changes the sampling
distribution of the rest.

</details>

### 6.4.3 The Spin Direction and the Qubit State

The last problem is quantum. A qubit's state is its Bloch vector `r`, with
`|r| ≤ 1`: pure states on the sphere, mixed states inside (the quantum
mechanics book, §8.3.2). Tomography estimates `r` from shots along three
axes; the running state `(sin 60°, 0, cos 60°)` is pure.

#### Linear Inversion

With `N` shots along each of `x`, `y`, `z`, the up-counts `kᵢ` are
independent binomials with `P(up) = (1 + rᵢ)/2`, and they are sufficient.
The log-likelihood is a sum of three one-axis terms (Exercise 6.16),

    ℓ(r) = Σᵢ [kᵢ ln(1 + rᵢ) + (N − kᵢ) ln(1 − rᵢ)] + const,

and its unconstrained maximum is *linear inversion*,
`r̂ᵢ = 2kᵢ/N − 1` (`statkit.linear_inversion_bloch`). It is unbiased, and its
mean squared error is a sum of binomial variances,

    N · E|r̂ − r|² = Σᵢ (1 − rᵢ²) = 3 − |r|²,

which is 2 for a pure state. The estimated density matrix
`ρ̂ = (1 + r̂·σ)/2` (`statkit.density_matrix`) has eigenvalues
`(1 ± |r̂|)/2`. A physical state needs them nonnegative, `|r̂| ≤ 1`, and
nothing in linear inversion enforces it.

**Example 6.24** (One tomography experiment: linear inversion). One run of
1000 shots per axis (seed 607):

```text
--- Example 6.24: One tomography experiment: linear inversion
true Bloch vector (sin 60, 0, cos 60) = (0.8660, 0.0000, 0.5000)
up counts (x, y, z) = (930, 524, 769) of 1000 each
linear inversion r = (0.860, 0.048, 0.538), |r| = 1.0156
errors in standard deviations sqrt((1 - r_i^2)/N): (-0.38, +1.52, +1.39)
density matrix eigenvalues: -0.0078, +1.0078
```

Every count is within 1.52 standard deviations of its expectation, yet the
Bloch vector has length 1.0156 and the "density matrix" an eigenvalue of
−0.0078: a negative probability. The truth is on the sphere, the estimate
scatters around it in a small cloud, and any outward scatter leaves the
ball.

#### The Maximum on the Sphere

The *maximum-likelihood state* maximizes `ℓ(r)` over the ball only (Hradil
1997; James et al. 2001). If `r̂_LI` lies inside, it is the answer. If not,
the concave log-likelihood increases along every straight line toward `r̂_LI`, so
the constrained maximum lies on the sphere. `statkit.bloch_mle` then
searches the sphere in polar angles with Nelder–Mead, starting from the
radial projection `r̂/|r̂|`. The result is a pure state, whose direction is
the maximum-likelihood spin direction.

It is not the radial projection. Near its peak,

    ℓ(r) ≈ ℓ(r̂) − ½ Σᵢ wᵢ (rᵢ − r̂ᵢ)²,     wᵢ = N/(1 − r̂ᵢ²),

so the MLE is close to the point of the sphere nearest `r̂` in this
*weighted* distance. An axis with a large weight was measured precisely
(`r̂ᵢ` near ±1, small binomial variance), and the likelihood moves the
estimate least along it. Picture least squares as springs: the estimate is
pulled back to the sphere by three springs of different stiffness, and it
gives most along the softest. The radial projection treats all three
alike.

**Example 6.25** (The maximum on the sphere is not the radial projection).
`bloch_mle`, the radial projection and the weighted-nearest point (a
separate minimization) for the counts of Example 6.24; `bloch_mle` is also
checked against a fine grid of `statkit.bloch_log_likelihood` on the
sphere:

```text
--- Example 6.25: The maximum on the sphere is not the radial projection
MLE (bloch_mle)              r = (0.8509, 0.0462, 0.5233), |r| = 1.0000, l - l_MLE = +0.00000
radial projection r/|r|      r = (0.8468, 0.0473, 0.5298), l - l_MLE = -0.05812
weighted nearest point       r = (0.8511, 0.0461, 0.5230), l - l_MLE = -0.00010
curvature weights N/(1 - r_i^2): (3840, 1002, 1407)
moves from linear inversion: MLE (-0.0091, -0.0018, -0.0147), projection (-0.0132, -0.0007, -0.0082)
```

The `x` axis, with the stiffest spring (3840), moves by −0.0091 under the
MLE against −0.0132 under projection; the softer `z` axis takes up the
difference. The weighted-nearest point agrees with the MLE to
`3 × 10⁻⁴`, so the quadratic picture explains the difference, and the
projection gives up 0.058 in log-likelihood: part of what the counts say
about which axes are known well.

#### Unbiased, Unphysical and Worse

**Example 6.26** (Five hundred experiments: unbiased, unphysical and
worse). The exact probability that linear inversion leaves the ball sums,
over every pair `(k_x, k_z)`, the binomial probability that `k_y` falls
outside the range that keeps `|r̂| ≤ 1`. Then 500 repeated experiments
(seed 608), and 200,000 more (seed 617) to check the exact sum:

```text
--- Example 6.26: Five hundred experiments: unbiased, unphysical and worse
P(|r_LI| > 1): exact 0.5189, Monte Carlo 0.498 (500 experiments, seed 608)
N x mean squared error: linear inversion 1.973 (exact sum(1 - r_i^2) = 2), MLE 1.727
mean of the 500 MLEs: (0.8614, -0.0010, 0.4920), length 0.9920; mean of linear inversion: length 0.9998
check: 200000 simulated experiments (seed 617) give 0.5194
```

Linear inversion is unphysical in 51.89 % of experiments: the scatter
cloud around a point on the sphere has half its mass outside to first
order, and the sphere's curvature tips the balance outward (Exercise 6.30).
Its mean squared error matches the exact `2/N`. The constrained MLE has
`1.727/N`, 12 % less, on the same data, and it is biased: the mean of the
500 MLEs has length 0.992, inside the sphere on which the truth sits, while
linear inversion's mean is on it within its error.

This is the chapter's lesson in its sharpest form. The unbiased estimator
is the worse one, and on half the data sets it is not even a state. The
constrained MLE is biased toward the centre of the ball because it can
never leave the ball: with the truth on the surface, its errors can point
inward but not outward. Its bias buys a smaller error and a physical answer
every time. The K-clutter moment estimator that returned negative shapes
failed the same way. For any parameter with a boundary, respecting the
boundary costs bias and gains accuracy.

#### Exercises

**Exercise 6.29.** A qubit is prepared in `|↑⟩` (`r = ẑ`) and measured 1000
times along each axis. How often is linear inversion unphysical?

<details><summary>Answer</summary>

`k_z = N` always, so `r̂_z = 1` and `|r̂|² = 1 + r̂_x² + r̂_y²`: physical only
if `k_x = k_y = 500`. So `P = 1 − P(k = 500)² = 0.99936`, with
`P(k = 500) = 0.02523 ≈ √(2/(πN))` (Stirling). For a pure state along a
measured axis, linear inversion is almost always unphysical.

</details>

**Exercise 6.30.** Approximate the 0.5189 of Example 6.26 with a Gaussian
model of the error `δ = r̂ − r`.

<details><summary>Answer</summary>

For `|r| = 1`, `|r̂|² = 1 + 2r·δ + |δ|²`, so `|r̂| > 1` when
`r·δ > −|δ|²/2`. Replace `|δ|²` by its mean `Σ(1 − rᵢ²)/N = 0.002`, and take
`r·δ` Gaussian with standard deviation `√(Σrᵢ²(1 − rᵢ²)/N) = 0.01936`. Then
`P ≈ Φ(0.001/0.01936) = Φ(0.0516) = 0.5206`, within 0.002 of the exact
value. The excess over ½ is the curvature term `|δ|²`.

</details>

**Exercise 6.31.** Why is the constrained MLE's mean strictly inside the
sphere for a pure state, and why is the same estimator nearly unbiased for
a state near the centre of the ball?

<details><summary>Answer</summary>

Every estimate lies in the ball, so `r·r̂_ML ≤ 1` for every data set, with
strict inequality whenever the estimate misses the truth; the average is
below 1. Near the centre the scatter cloud (radius about `√(3/N)`) lies
inside the ball, the constraint never acts, the MLE equals linear
inversion, and that is unbiased. The bias appears only where the boundary
cuts into the scatter.

</details>

## Further reading

- R. A. Fisher, *On the mathematical foundations of theoretical statistics*, Philosophical Transactions of the Royal Society A, 1922.
- K. Pearson, *Contributions to the mathematical theory of evolution*, Philosophical Transactions of the Royal Society A, 1894.
- C. R. Rao, *Information and the accuracy attainable in the estimation of statistical parameters*, Bulletin of the Calcutta Mathematical Society, 1945.
- D. Blackwell, *Conditional expectation and unbiased sequential estimation*, Annals of Mathematical Statistics, 1947.
- E. L. Lehmann and H. Scheffé, *Completeness, similar regions, and unbiased estimation: Part I*, Sankhyā, 1950.
- Z. Hradil, *Quantum-state estimation*, Physical Review A, 1997.
- D. F. V. James, P. G. Kwiat, W. J. Munro and A. G. White, *Measurement of qubits*, Physical Review A, 2001.
- G. Casella and R. L. Berger, *Statistical Inference*, 2nd ed., Duxbury, 2002.
- E. L. Lehmann and G. Casella, *Theory of Point Estimation*, 2nd ed., Springer, 1998.
- S. M. Kay, *Fundamentals of Statistical Signal Processing, Volume I: Estimation Theory*, Prentice Hall, 1993.
