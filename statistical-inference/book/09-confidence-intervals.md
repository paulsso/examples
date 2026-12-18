# Chapter 9 — Confidence Intervals and Resampling

A point estimate is never the whole answer. The maximum-likelihood
estimates of [Chapter 6](06-maximum-likelihood.md) gave the noise power behind a CFAR window, the
spin-up fraction of the running qubit and the photon rate of a weak
source, and the Cramér–Rao bound of [Chapter 7](07-cramer-rao.md) said how close any unbiased
estimate can come on average. Neither says what to report after one
experiment. An engineer who writes "the noise power is 1.09" is asked:
give or take how much? A physicist who writes "the spin-up fraction is
0.940" is asked whether 0.933, the value quantum mechanics predicts, is
consistent with it. The answer to both is an *interval*, and this chapter
builds intervals that keep their promise.

The promise is called *coverage*. A 95 % confidence interval is a recipe
that, applied again and again, captures the true parameter in 95 % of the
experiments. That is a statement about the recipe, and it can be checked:
often exactly, by summing over every possible data set, otherwise by
simulation. The chapter builds exact intervals from *pivots* and from inverted tests
(the tests of [Chapter 8](08-detection.md) turned inside out), compares the
three intervals for a proportion and finds that the most popular one can
lose fifteen points of coverage with one more shot, removes the photon
counter's dark counts with the *profile likelihood*, and ends with the
bootstrap, which resamples the data in hand, and the two places where it
misleads: small skewed samples and the sample maximum.

Afterwards you can compute an exact interval for a noise power or a
photon rate, defend a binomial interval for a measured probability (zero
events included), build a likelihood interval with a nuisance parameter,
and know when to trust a bootstrap. Every number is printed and checked by
`book/examples/ch09.py` through `statkit.py`; the notebook
`notebooks/ch09-confidence-intervals.ipynb` draws the plots described here
in words. [Chapter 10](10-bayesian-inference.md) then
asks the other question, the probability of the parameter given the data,
and its credible intervals will be compared with the intervals built here.

## 9.1 Coverage, Pivots and Inverted Tests

This sub chapter defines a confidence interval, shows how to check the
definition, and gives two exact constructions: pivots and inverted tests.

### 9.1.1 What a Confidence Interval Promises

The definition is short but easy to read the wrong way round.

#### A Net Thrown Many Times

Let `X` be the data, drawn from a distribution that depends on an unknown
parameter `θ`. A *confidence interval* at level `1 − α` is a pair of
functions of the data, `L(X)` and `U(X)`, such that

    P_θ(L(X) ≤ θ ≤ U(X)) ≥ 1 − α     for every θ

(Neyman 1937). The probability is over the data with `θ` held fixed. The
left-hand side is the *coverage* `C(θ)`; the method is *exact* if
`C(θ) = 1 − α` for every `θ`, *conservative* if `C(θ) ≥ 1 − α`, and
*liberal* where `C(θ) < 1 − α`. As in `statkit`, a level is a two-sided
coverage: 0.95 means a 95 % interval with, ideally, 2.5 % of the misses on
each side.

*The interval is random and the parameter is not.* Picture a fisherman
throwing a net at a fish that does not move. Each throw lands somewhere
else, and the net is good if 95 throws in 100 land over the fish. After any
one throw the fish is either under the net or not. "There is a 95 %
probability that `θ` is in `[0.92, 0.95]`" describes the fish, not the net;
that is a Bayesian credible interval, and it needs a prior ([§10.3.2](10-bayesian-inference.md#1032-credible-is-not-confidence)).

Take the in-phase (I) channel of the radar receiver. Its noise is
Gaussian with variance `σ² = ½` (the course convention: complex noise of
total power 1, as in the radar engineering book, §4.2.1). A small DC offset
`μ` has crept into the converter, and we measure it from `n = 16` samples.
The sample mean `x̄` is Gaussian with mean `μ` and standard deviation
`σ/√n`, so

    P(|x̄ − μ| ≤ z σ/√n) = P(|Z| ≤ z) = 0.95   for z = 1.959964,

where `Z` is a standard Gaussian. Read the other way round, the event says
`μ ∈ [x̄ − zσ/√n, x̄ + zσ/√n]`, so this interval covers `μ` with
probability exactly 0.95, for every `μ`.

**Example 9.1** (A net thrown 1000 times). The program draws 1000 data sets
of 16 samples each with a true offset `μ = 0.1`, builds the interval for
each, and counts how many contain 0.1:

```text
--- Example 9.1: A net thrown 1000 times
I channel: sigma = 1/sqrt(2), n = 16, true offset mu = 0.1; half-width 1.96 sigma/4 = 0.3465
  data set 1: xbar = -0.0221  interval [-0.3686, +0.3244]  covers
  data set 2: xbar = -0.0028  interval [-0.3493, +0.3437]  covers
  data set 3: xbar = +0.2678  interval [-0.0786, +0.6143]  covers
  data set 4: xbar = -0.0511  interval [-0.3975, +0.2954]  covers
  data set 5: xbar = -0.2510  interval [-0.5975, +0.0954]  misses
coverage over 1000 data sets (seed 905): 0.955  (s.e. 0.0069)
```

The fifth interval misses: its mean fell 0.35 below the truth. Such misses
are part of the design, and over 1000 throws they happen 45 times. The
coverage, 0.955, is within one standard error of 0.95. That standard error,
`√(0.95 × 0.05/1000) = 0.0069`, the binomial spread of [Chapter 2](02-counting-noise.md#211-the-binomial-law-of-spin-shots), is the
yardstick for every simulated coverage in this chapter.

#### Coverage Is a Function of the Parameter

For the Gaussian mean the coverage is 0.95 whatever `μ` is. Most intervals
are not so lucky: their coverage is a curve in `θ`, and the honest
description of a method is that curve, or at least its minimum. For
discrete data it can be computed exactly. If `k` takes values with
probabilities `P_θ(k)`, then

    C(θ) = Σ_k P_θ(k) · 1[L(k) ≤ θ ≤ U(k)],

where the indicator `1[·]` is 1 when its condition holds and 0 otherwise:
list every outcome, decide whether its interval catches `θ`, and add up the
probabilities of those that do.

Consider the photon counter of the running quantum experiment (the quantum
mechanics book, §1.2.2). A window collects `k` photons, Poisson with mean
and variance `μ`. The naive interval estimates the variance by the count:
`k ± 1.96√k`. This is the *Wald* construction, estimate plus or minus `z`
times an estimated standard error.

**Example 9.2** (The naive photon-count interval). The program sums the
probabilities of the covered counts for four mean rates, and checks each
sum as a difference of Poisson cumulative distribution functions:

```text
--- Example 9.2: The naive photon-count interval k +- 1.96 sqrt(k)
   mu    exact coverage   covered k
      1      0.6315        1 .. 5
      4      0.9056        2 .. 10
     10      0.9257        6 .. 18
    100      0.9450        83 .. 121
```

At one photon per window the "95 %" interval covers 63 % of the time. A
count of zero gives `[0, 0]`, which cannot contain `μ = 1`, and zero has
probability `e^{−1} = 0.368`; the covered counts carry
`e^{−1}(1 + 1/2 + 1/6 + 1/24 + 1/120) = 0.6315`. As `μ` grows the Poisson
law becomes Gaussian ([§3.2.1](03-limit-theorems.md#321-sums-forget-their-parts)) and the coverage creeps up to 94.5 % at
`μ = 100`. The interval is right asymptotically and wrong where photon
counting is hard.

#### Exercises

**Exercise 9.1.** A colleague says: "I computed a 95 % confidence interval
`[0.92, 0.95]` for the spin-up fraction, so there is a 95 % chance the true
fraction lies in it." What is wrong with the sentence, and how should it be
rephrased?

<details><summary>Answer</summary>

The true fraction is fixed; it is either in `[0.92, 0.95]` or not. The
95 % belongs to the procedure: over many repetitions, 95 % of its intervals
contain the true fraction. Correctly: "`[0.92, 0.95]` is the realized value
of a procedure with 95 % coverage." A probability for the parameter itself
needs a prior ([Chapter 10](10-bayesian-inference.md)).

</details>

**Exercise 9.2.** For the I-channel offset of Example 9.1, what is the
half-width of the 95 % interval with `n = 25` samples? How many samples are
needed for a half-width of 0.1?

<details><summary>Answer</summary>

The half-width is `1.96 × 0.7071/√25 = 0.2772`. Setting
`1.96 × 0.7071/√n ≤ 0.1` gives `n ≥ 192.1`, so `n = 193`. The half-width
falls as `1/√n`: halving it costs four times the samples.

</details>

**Exercise 9.3.** In Example 9.2 at `μ = 1`, which counts make the interval
miss, and with what probabilities? Why can no interval of the form
`k ± c√k` reach 95 % coverage at `μ = 1`, however large `c` is?

<details><summary>Answer</summary>

The misses are `k = 0` (probability `e^{−1} = 0.3679`) and `k ≥ 6`
(0.0006); with the covered 0.6315 they sum to 1. A larger `c` recovers
large counts, but `k = 0` always gives `[0, 0]`, so the coverage cannot
exceed `1 − e^{−1} = 0.632`. The estimated standard error `√k` vanishes
exactly when the data are least informative.

</details>

### 9.1.2 Pivots

A *pivot* is a function of the data and the parameter whose distribution
is the same for every value of the parameter. Its quantiles, computed once,
give an exact interval.

#### The Gaussian Pivot and Student's t

The interval of Example 9.1 rests on the fact that

    Q = (x̄ − μ)/(σ/√n)

is standard Gaussian whatever `μ` is. `Q` involves `μ`, so it is not a
statistic, but its law is known: it is a pivot. Find `q₁`, `q₂` with
`P(q₁ ≤ Q ≤ q₂) = 1 − α` and solve the inequalities for the parameter.

When `σ` is unknown too, replace it with the sample standard deviation
`s = √(Σ(x_i − x̄)²/(n − 1))`. The ratio

    T = (x̄ − μ)/(s/√n)

is again a pivot. For Gaussian data it has Student's `t` distribution with
`n − 1` degrees of freedom (found by W. S. Gosset, who published as "Student"), a
bell curve with heavier tails, because a small `s` inflates the ratio. The
interval `x̄ ± t_{n−1} s/√n` is exact. Using 1.96 with an estimated `s` is a
common mistake, with coverage `P(|T_{n−1}| ≤ 1.96)`.

**Example 9.3** (Five samples: z against Student's t). For `n = 5` the
program computes the `t₄` quantile, the exact coverage of the mistaken
`z` interval, and checks both against 100000 simulated data sets:

```text
--- Example 9.3: Five samples: z against Student's t
n = 5: t_4 quantile 2.7764 (z = 1.9600)
coverage of xbar +- 1.96 s/sqrt(5): exact P(|T_4| <= 1.96) = 0.8784, Monte Carlo 0.8790
coverage of xbar +- 2.776 s/sqrt(5): exact 0.95, Monte Carlo 0.9503  (100000 data sets, seed 906)
```

With five samples the `z` interval covers 87.8 %; the `t` interval is 42 %
wider to pay for not knowing `σ`. The simulations agree to within their
error of 0.001. An estimated scale makes an interval too short unless the
pivot accounts for it, an effect that returns in the bootstrap ([§9.4.2](#942-coverage-for-skewed-data)).

#### The Chi-Square Pivot for Noise Power

The square-law power of a noise cell is exponential with mean `μ`, the
noise power (the radar engineering book, §9.1.1). A cell-averaging CFAR
estimates `μ` by the mean `x̄` of `n = 16` reference cells ([§8.3.2](08-detection.md#832-ca-cfar-as-the-glrt)). How
well does it know `μ`?

An exponential divided by its mean is a unit exponential, and twice a unit
exponential is `χ²₂`, whose density is `½e^{−x/2}` ([§2.3.1](02-counting-noise.md#231-gaussian-chi-square-and-gamma-laws)). A sum of
`n` independent `χ²₂` variables is `χ²_{2n}`. Therefore

    2 Σ x_i / μ = 2n x̄/μ ~ χ²_{2n}

whatever `μ` is. Let `χ²_{2n}(p)` denote the quantile with lower-tail
probability `p`. Then

    P(χ²_{2n}(α/2) ≤ 2n x̄/μ ≤ χ²_{2n}(1 − α/2)) = 1 − α,

and solving for `μ`, which turns each inequality round,

    μ ∈ [2n x̄/χ²_{2n}(1 − α/2),  2n x̄/χ²_{2n}(α/2)].

The interval is `x̄` times two fixed factors that depend only on `n` and
`α`, the hallmark of a *scale* pivot: the noise power sets the scale of the
data, and the interval scales with it. The module's
`ExponentialMeanInterval` is this formula, vectorized over the last axis so
that a stack of data sets gives a stack of intervals.

**Example 9.4** (The chi-square pivot for 16 reference cells). The program
computes the factors from the `χ²₃₂` quantiles and checks them two ways:
the lower factor against the `χ²₃₂` tail, and the upper factor through the
gamma law of `x̄` (the mean of 16 unit exponentials is gamma with shape 16
and scale 1/16, [§2.3.1](02-counting-noise.md#231-gaussian-chi-square-and-gamma-laws)):

```text
--- Example 9.4: The chi-square pivot for 16 reference cells
chi2_32 quantiles: 18.2908 and 49.4804
95% interval = xbar x [0.6467, 1.7495] = xbar -1.89 dB to +2.43 dB
ExponentialMeanInterval on 16 cells of power 1: [0.6467, 1.7495]
```

Sixteen cells pin the noise power only to between 65 % and 175 % of their
mean. That spread is the root of the *CFAR loss* (the radar engineering
book, §9.3.1): a CFAR must survive windows that underestimate the noise,
so a target must climb a margin above the known-noise threshold.
The interval is longer upwards because `χ²` is skewed: a sum of 16
exponentials falls well short of its mean (all cells quiet) more easily
than it overshoots by the same factor.

**Example 9.5** (Pivot against Wald over 1000 data sets). The program draws
1000 windows of 16 unit-power cells (THEORY.md's seed 901) and counts the
intervals containing `μ = 1`, beside the Wald interval `x̄(1 ± 1.96/4)`
with the standard error `x̄/√16` estimated from the data. Both are `x̄`
times fixed factors, so their exact coverages follow from the gamma law of
`x̄`: `1 ∈ x̄[f₁, f₂]` exactly when `1/f₂ ≤ x̄ ≤ 1/f₁`.

```text
--- Example 9.5: Pivot against Wald over 1000 data sets
seed 901, true mu = 1:     simulated   exact (gamma law of xbar)
  pivot                       0.954      0.9500
  Wald xbar(1 +- 1.96/4)      0.925      0.9198
misses below / above: pivot 0.021 / 0.025, Wald 0.001 / 0.074
```

The pivot covers 95.4 %, within one standard error of 0.95, with misses
split evenly. Wald covers 92.5 % (91.98 % exactly), and in 74 of its 75
misses the upper end fell below the true power. A low `x̄` gives a small
estimated standard error, so the interval is narrowest exactly when it
must reach furthest up. A symmetric interval around a skewed estimate
cannot be right on both sides.

#### The Spread Against the Number of Cells

How many reference cells does a radar need? The pivot answers in
decibels.

**Example 9.6** (The noise-power interval against the number of cells).
The factors are `2N/χ²_{2N}(0.975)` and `2N/χ²_{2N}(0.025)`. The last
column is the Gaussian approximation: `x̄` has relative standard deviation
`1/√N` and `10 log₁₀(1 + ε) ≈ 4.343ε`:

```text
--- Example 9.6: The noise-power interval against the number of cells
     N    lower      upper     lower dB  upper dB   +-4.34 z/sqrt(N) dB
     4   0.4562    3.6702     -3.41     +5.65       4.26
     8   0.5547    2.3163     -2.56     +3.65       3.01
    16   0.6467    1.7495     -1.89     +2.43       2.13
    32   0.7272    1.4620     -1.38     +1.65       1.50
    64   0.7940    1.2985     -1.00     +1.13       1.06
   256   0.8880    1.1348     -0.52     +0.55       0.53
```

The spread in dB shrinks as `1/√N`: from 16 to 64 cells the width falls
from 4.32 dB to 2.13 dB, about half. The upper side is always longer, and
grossly so for small windows: four cells leave the noise uncertain from
−3.4 dB to +5.7 dB. The Gaussian approximation gets the width nearly right
at `N = 16` (4.26 dB against 4.32 dB) but cannot see the asymmetry. The
CFAR loss of the radar engineering book, §9.3.1, falls faster, as `1/N`,
because it comes from averaging a convex function of the noise estimate
and so follows the estimate's variance rather than its standard
deviation.

#### Exercises

**Exercise 9.4.** How many CFAR reference cells bring the upper 95 % factor
of the noise-power pivot within +1 dB? What is the lower factor then?

<details><summary>Answer</summary>

Search `N` for the first with `2N/χ²_{2N}(0.025) ≤ 10^{0.1} = 1.2589`. The
program finds `N = 82` (81 is not enough), with a lower factor of
−0.89 dB: five times the cells, a width 2.3 times narrower (`√5`).

</details>

**Exercise 9.5.** Derive `2n x̄/μ ~ χ²_{2n}` from moment generating
functions. Use `E[e^{tX}] = 1/(1 − μt)` for an exponential of mean `μ`
and `(1 − 2t)^{−k/2}` for `χ²_k`.

<details><summary>Answer</summary>

For one cell, `E[e^{t·2X/μ}] = 1/(1 − 2t)`, the MGF of `χ²₂`. The cells
are independent, so the MGF of `2Σx_i/μ` is the product,
`(1 − 2t)^{−2n/2}`, that of `χ²_{2n}`. It does not involve `μ`, so the
ratio is a pivot.

</details>

**Exercise 9.6.** Repeat Example 9.3 for `n = 10`. What is the coverage of
`x̄ ± 1.96 s/√n`, and what multiplier should replace 1.96?

<details><summary>Answer</summary>

`P(|T₉| ≤ 1.96) = 0.9184`, and the `t₉` quantile is 2.2622. Ten samples
cost three points of coverage instead of seven; at `n = 30` the mistake
still costs one point (94.0 %).

</details>

### 9.1.3 Intervals by Inverting Tests

Not every problem has a pivot. Neyman's more general construction builds
an interval from a family of tests: every test gives an interval, and every
interval a test.

#### Acceptance Regions and Their Inversion

For each candidate `θ₀`, take a test of `H₀: θ = θ₀` with size `α` (the
false-alarm probability of [§8.1.1](08-detection.md#811-hypotheses-size-and-power)). Its *acceptance region* `A(θ₀)` is
the set of data that do not reject. For the observed data, collect every
`θ₀` that would be accepted:

    C(x) = {θ₀ : x ∈ A(θ₀)}.

Then `θ ∈ C(X)` exactly when `X ∈ A(θ)`, which has probability at least
`1 − α` when `θ` is the truth. Picture a table with a row for each `θ₀`, a
column for each possible data set, and a mark where the test accepts. A
test reads along a row (which data suit this parameter?); a confidence
interval reads down a column (which parameters suit these data?). The
marked region is Neyman's *confidence belt*.

For a Poisson count `k`, the two-sided test rejects `μ₀` when `k` is too
far into either tail, with at most 2.5 % in each. Reading down column `k`
gives ends that solve

    P(N ≥ k | μ_lo) = 0.025,     P(N ≤ k | μ_hi) = 0.025.

The lower end is the smallest mean that still makes a count as large as
`k` plausible, the upper end the largest that makes one as small
plausible. The Poisson–gamma identity (the waiting time to the `k`-th event
of a Poisson process) turns the tails into `χ²` quantiles, the Garwood
interval:

    μ_lo = ½ χ²_{2k}(0.025),     μ_hi = ½ χ²_{2k+2}(0.975).

**Example 9.7** (Inverting the Poisson test: six photons). A window records 6
photons. The program computes both ends from the `χ²` quantiles and checks
each against a root of the Poisson tail found by Brent's method:

```text
--- Example 9.7: Inverting the Poisson test: six photons
k = 6: 95% interval for the mean count [2.2019, 13.0595]
  P(N >= 6 | mu = 2.2019) = 0.0250,  P(N <= 6 | mu = 13.0595) = 0.0250
```

The interval is asymmetric, 3.8 below the count and 7.1 above, because
the Poisson law is skewed at small means. Its coverage is at least 95 %
for every `μ`; with a discrete count the tests usually have size *less*
than 5 %, so it over-covers a little. That conservatism is the price of
exactness with discrete data ([§9.2.2](#922-clopperpearson-and-exact-coverage)).

#### One-Sided Limits

A search that sees nothing wants an *upper limit*; a safety case wants a
false-alarm rate shown to be *below* something. Inverting a one-sided test,
with all of `α` in one tail, gives `[0, U]`. For zero counts the test of
`μ₀` rejects when `e^{−μ₀} ≤ α`, so the accepted means are `μ₀ ≤ −ln α`.

**Example 9.8** (No photons at all). A window records nothing. The
program computes the one-sided 95 % limit and the two-sided upper end, and
checks each against the Garwood formula with `k = 0`:

```text
--- Example 9.8: No photons at all
k = 0: one-sided 95% upper limit -ln 0.05 = 2.9957; two-sided 95% upper end -ln 0.025 = 3.6889
```

An empty window says the mean is below about three photons, no tighter.
In [§9.2.3](#923-zero-events-and-the-rule-of-three) the three returns as the *rule of three*, the same calculation
with `μ = np`. The two-sided end, 3.69, puts only 2.5 % in the upper tail,
reserving 2.5 % for a lower tail that a zero count can never use.

#### Exercises

**Exercise 9.7.** Compute the two-sided 95 % Garwood intervals for `k = 0`
and `k = 1`. Check that the lower end for `k = 1` is `−ln(0.975)`.

<details><summary>Answer</summary>

For `k = 0`: `[0, ½χ²₂(0.975)] = [0, 3.6889]`. For `k = 1`:
`[0.0253, 5.5716]`. The lower end solves `1 − e^{−μ} = 0.025`, so
`μ = −ln 0.975`; the upper end solves `e^{−μ}(1 + μ) = 0.025`.

</details>

**Exercise 9.8.** Explain why inverting a family of size-`α` tests gives a
set with coverage at least `1 − α`, even when the tests are discrete and
their actual sizes vary with `θ₀`.

<details><summary>Answer</summary>

`θ ∈ C(X)` if and only if `X ∈ A(θ)`, so
`P_θ(θ ∈ C(X)) = 1 − size(θ) ≥ 1 − α`. Where the size is below `α`, as for
a discrete count, the coverage exceeds `1 − α`.

</details>

## 9.2 Intervals for a Proportion

The commonest measurement in the course is `k` successes in `n` trials: a
spin up `k` times in `n` shots, a simulated detector crossing its threshold
`k` times. `k` is binomial with probability `p`. Three intervals are in
use, and they differ more than most people expect.

### 9.2.1 The Wald and Wilson Intervals

Wald's interval is in most textbooks; Wilson's is the one statisticians
recommend. Both come from the Gaussian approximation to the binomial and
differ only in where the variance is evaluated.

#### The Wald Interval

The estimate `p̂ = k/n` has mean `p` and variance `p(1 − p)/n`, and for
large `n` it is nearly Gaussian (the de Moivre–Laplace theorem), so

    P(|p̂ − p| ≤ z √(p(1 − p)/n)) ≈ 0.95.

The Wald interval puts the estimate under the square root,

    p̂ ± z √(p̂(1 − p̂)/n),

inverting the Gaussian test with the variance at `p̂`. It is the
proportion's `k ± 1.96√k` (Example 9.2), with the same flaw. `WaldInterval`
computes it elementwise in `k`.

The running qubit has Bloch vector `r = (sin 60°, 0, cos 60°)`. By Born's
rule ([§1.4.1](01-probability-born-rule.md#141-borns-rule-as-a-probability-law); the quantum mechanics book, §8.3.2) the probability of
"up" along `x` is `p_x = (1 + √3/2)/2 = 0.9330127`, a heavily loaded coin.

**Example 9.9** (The Wald interval for the spin-up fraction along x). The program measures the qubit 1000 times along `x` (THEORY.md's seed
902):

```text
--- Example 9.9: The Wald interval for the spin-up fraction along x
p_x = 0.9330127; k = 940 of 1000 (seed 902), p_hat = 0.940
Wald  0.940 +- 1.9600 x 0.007510 = [0.9253, 0.9547]
```

The interval covers 0.9330, and the estimated standard error, 0.0075, is
close to the true `√(0.933 × 0.067/1000) = 0.0079`. Trouble starts when
`n` is small or `p` is near 0 or 1, where `p̂(1 − p̂)` can be far from
`p(1 − p)`; at `p̂ = 0` or 1 the interval collapses to a point.

#### Wilson: Inverting the Score Test

Wilson (1927) kept the variance at the hypothesized value: his interval is
the set of `p` the Gaussian test accepts,

    {p : |p̂ − p| ≤ z √(p(1 − p)/n)}.

Each candidate `p` is judged by its own spread. This is the *score test*:
`(p̂ − p)/√(p(1 − p)/n)` is the score divided by the square
root of the Fisher information ([§7.1.1](07-cramer-rao.md#711-the-score-and-its-variance)). Squaring gives a quadratic,

    (1 + z²/n) p² − (2p̂ + z²/n) p + p̂² ≤ 0,

whose roots are the ends (Exercise 9.9):

    p = [p̂ + z²/(2n) ± z √(p̂(1 − p̂)/n + z²/(4n²))] / (1 + z²/n).

The centre `(p̂ + z²/2n)/(1 + z²/n)` is a weighted mean of `p̂` and ½ with
weights `n` and `z²`, as if two successes and two failures (`z² ≈ 4`) had
been added to the data. It never collapses: at `k = 0` its upper end is
`z²/(n + z²)`.

**Example 9.10** (The Wilson interval for the same shots). The program
computes `WilsonInterval` for `k = 940` and checks the score equation at
each end:

```text
--- Example 9.10: The Wilson interval for the same shots
Wilson [0.9235, 0.9531], centre 0.93832 (p_hat 0.940, pulled towards 1/2)
  lower end 0.923529: |p_hat - p| = 0.016471, z sqrt(p(1-p)/n) = 0.016471
  upper end 0.953104: |p_hat - p| = 0.013104, z sqrt(p(1-p)/n) = 0.013104
```

The interval is shifted towards ½ by 0.0017 and extends 0.0165 down and
0.0131 up. The binomial spread shrinks as `p → 1`, so candidates above
`p̂` are judged by a smaller standard deviation and rejected sooner. At
`n = 1000` the shift is small; at `n = 20` it matters ([§9.2.2](#922-clopperpearson-and-exact-coverage)).

#### Exercises

**Exercise 9.9.** Derive the Wilson interval by solving
`|p̂ − p| = z√(p(1 − p)/n)` for `p`, and show that its centre lies between
`p̂` and ½.

<details><summary>Answer</summary>

Squaring gives `(1 + z²/n)p² − (2p̂ + z²/n)p + p̂² = 0`. The roots average
to `(p̂ + z²/2n)/(1 + z²/n) = (n·p̂ + z²·½)/(n + z²)`, a weighted mean of
`p̂` and ½, which lies between them.

</details>

**Exercise 9.10.** Show that the Wilson upper end for `k = 0` is
`z²/(n + z²)`, and evaluate it for `n = 50`. Wilson's minimum coverage over
the grid `p = 0.001, …, 0.999` at `n = 50` is 86.1 %; on a fine grid near
the edge it dips lower. How low?

<details><summary>Answer</summary>

With `p̂ = 0` the quadratic is `(1 + z²/n)p² − (z²/n)p = 0`, roots 0 and
`z²/(n + z²) = 0.0713` for `n = 50`. On 10000 points in `(0, 0.01]` the
coverage falls to 0.8376 at `p = 0.00354`. There only `k = 0`
(probability 0.8376) covers: the interval for `k = 1` starts at 0.00354,
just above `p`. The dips are narrow spikes that a coarse grid misses.

</details>

### 9.2.2 Clopper–Pearson and Exact Coverage

The third interval inverts the exact binomial tails. With all three in
hand, this section computes their coverage exactly.

#### Inverting the Exact Binomial Tails

Clopper and Pearson (1934) applied the test inversion of [§9.1.3](#913-intervals-by-inverting-tests) to the
binomial:

    P(K ≥ k | p_lo) = 0.025,     P(K ≤ k | p_hi) = 0.025.

The binomial tails are incomplete beta functions, so the ends are Beta
quantiles,

    p_lo = B(α/2; k, n − k + 1),     p_hi = B(1 − α/2; k + 1, n − k),

with `p_lo = 0` for `k = 0` and `p_hi = 1` for `k = n`; `B(q; a, b)` is the
`q` quantile of Beta(a, b). Behind this is an order-statistic fact
([§5.3.1](05-order-statistics.md#531-the-distribution-of-the-k-th-smallest)): the `k`-th smallest of `n` uniforms is below `p` exactly when
at least `k` of them are. `ClopperPearsonInterval` evaluates the quantiles
with `stats.beta.ppf`.

**Example 9.11** (Clopper–Pearson from the exact binomial tails). The
program confirms each end's tail probability for `k = 940`, and checks the
upper end against a root of the binomial cdf:

```text
--- Example 9.11: Clopper-Pearson from the exact binomial tails
Clopper-Pearson [0.9234, 0.9539]
  P(Bin(1000, 0.9539) <= 940) = 0.0250
  P(Bin(1000, 0.9234) >= 940) = 0.0250
widths: Wald 0.0294, Wilson 0.0296, Clopper-Pearson 0.0305
```

At 1000 shots the three agree to within 0.002 and differ in width by
4 %. Clopper–Pearson is the widest: a guarantee against the worst case
costs width in the typical case.

#### Exact Coverage as a Finite Sum

The coverage of a binomial interval is a finite sum over `k = 0, …, n`
([§9.1.1](#911-what-a-confidence-interval-promises)). `statkit` computes it for any `IntervalMethod` in one vectorized
pass:

```python
def binomial_coverage(method, n, p, level=0.95) -> np.ndarray:
    k = np.arange(n + 1)
    lo, hi = method.interval((k, n), level)
    p = np.atleast_1d(p)[:, None]
    pmf = stats.binom.pmf(k[None, :], n, p)
    return np.sum(pmf * ((lo <= p) & (p <= hi)), axis=1)
```

The result has no sampling error at all.

**Example 9.12** (Exact coverage at p_x as a finite sum). The program
evaluates the three at `p_x` for five numbers of shots, and checks the
Wald value at `n = 20` by an explicit loop over `k`:

```text
--- Example 9.12: Exact coverage at p_x as a finite sum
    n     Wald    Wilson   Clopper-Pearson
    20   0.7486   0.9589   0.9911
    43   0.9422   0.9768   0.9768
    44   0.7950   0.9740   0.9918
    50   0.8512   0.9520   0.9826
  1000   0.9438   0.9505   0.9572
```

At `n = 1000` all three are within a point of 95 %. At small `n` the
choice matters: twenty shots give Wald 74.9 %, a quarter of its intervals
missing instead of a twentieth. Wilson stays within three points of 95 %
here (at other `p` it can fall below, Example 9.13). Clopper–Pearson is
always above, often by four points: wider than it needs to be.

Think of three weather forecasters. Wald extrapolates today's weather
and is badly wrong at the turn of the season; Wilson hedges towards the
climate average and is right on average; Clopper–Pearson carries an
umbrella on many dry days.

#### The Sawtooth

Wald covers 94.2 % at `n = 43` and 79.5 % at `n = 44`: one more shot
costs almost fifteen points. As `n` changes the values `k/n` move, and
when the end of a likely outcome's interval slides past `p_x`, that
outcome's whole probability leaves the sum (or joins it). Coverage is a
sawtooth in `n` and in `p` (Brown, Cai and DasGupta 2001).

**Example 9.13** (The sawtooth: one more shot). The program lists
the covering outcomes for 43 and 44 shots, then scans `p` at `n = 50` for
each method's minimum coverage:

```text
--- Example 9.13: The sawtooth: one more shot
n = 43: Wald covers p_x for k = 36 .. 42, coverage 0.9422
n = 44: Wald covers p_x for k = 37 .. 42, coverage 0.7950
n = 44, k = 43 (probability 0.149): Wald [0.93324, 1.02131] just misses p_x = 0.93301
n = 50, minimum coverage over p = 0.001 .. 0.999: Wald 0.0488, Wilson 0.8605, Clopper-Pearson 0.9527
```

At `n = 44` the outcome `k = 43` (14.9 %, the fourth most probable) has a
Wald interval starting 0.0002 above `p_x`; restoring its probability brings
`n = 44` back to the level of `n = 43`, which the program checks. Over
`p = 0.001, 0.002, …, 0.999` at `n = 50`, Wald falls to 4.9 % (at
`p = 0.001`, where `k = 0` is almost certain and gives `[0, 0]`; it tends to
0 as `p → 0`), Wilson to 86.1 % (lower between grid points, Exercise 9.10),
and Clopper–Pearson never below 95 %.

The advice follows: use Wilson when an interval should be 95 % on average,
Clopper–Pearson when it must be 95 % everywhere, as in a safety case, and
Wald never below a few hundred trials or near 0 and 1. `statsmodels`
offers both as `proportion_confint(method="wilson")` and
`method="beta"`.

#### Exercises

**Exercise 9.11.** Show that the Clopper–Pearson interval has coverage at
least `1 − α` for every `p`.

<details><summary>Answer</summary>

`p` is excluded only if `P(K ≥ k | p) < α/2` or `P(K ≤ k | p) < α/2`. For
fixed `p`, the `k` with `P(K ≥ k | p) < α/2` form an upper tail of total
probability below `α/2`, and likewise below. The excluded outcomes carry
less than `α`, so the coverage exceeds `1 − α`.

</details>

**Exercise 9.12.** Compute by hand the Wald coverage at `p = 0.001` for
`n = 50`. Which outcomes cover?

<details><summary>Answer</summary>

`k = 0` gives `[0, 0]`, a miss, with probability `0.999^{50} = 0.951`.
`k = 1` gives `[−0.019, 0.059]`, `k = 2` gives `[−0.014, 0.094]` and
`k = 3` gives `[−0.006, 0.126]`, all covering; for `k ≥ 4` the lower end
exceeds 0.001. The coverage is `P(1 ≤ K ≤ 3) = 0.0488`.

</details>

**Exercise 9.13.** Rerun the sawtooth of Example 9.13 at the 99 % level
(`binomial_coverage(wald, n, p_x, 0.99)`). Is `n = 44` still the bad case?

<details><summary>Answer</summary>

At 99 % Wald covers 0.9492 at `n = 43` and 0.9526 at `n = 44`: the
interval for `k = 43`, `[0.9194, 1.0351]`, now catches `p_x`. The big drop
has moved to between 53 shots (0.9745) and 54 (0.8844). The teeth move,
and all these values fall well short of 99 %.

</details>

### 9.2.3 Zero Events and the Rule of Three

At `k = 0` intervals differ most and the stakes are often highest: it is
where a false-alarm rate is verified and a rare failure is bounded.

#### Verifying a False-Alarm Probability

A threshold set for `P_fa = 10⁻⁶` ([Chapter 8](08-detection.md)) is run on a million noise
cells and raises no false alarm. What can be said?

**Example 9.14** (A million noise cells without a false alarm). The program
checks the Clopper–Pearson end against `1 − 0.025^{1/n}` and the Wilson
end against `z²/(n + z²)`:

```text
--- Example 9.14: A million noise cells without a false alarm
0 alarms in 1000000 cells: Wald [0, 0], Wilson upper 3.841e-06, Clopper-Pearson upper 3.689e-06
ln(40)/n = 3.689e-06; z^2/(n + z^2) = 3.841e-06
```

Wald claims `P_fa` is exactly zero, its collapse at `p̂ = 0` in purest
form. Clopper–Pearson's upper end solves `(1 − p)^n = 0.025`, so

    p_hi = 1 − 0.025^{1/n} = 1 − e^{ln(0.025)/n} ≈ ln(40)/n = 3.689/n.

A million alarm-free cells do *not* show `P_fa ≤ 10⁻⁶`; they show
`P_fa ≤ 3.7 × 10⁻⁶`. To demonstrate a rate of one in a million takes
several million trials. Wilson's `3.84/n` is a little looser here.

#### The Rule of Three

For an upper limit only, put all 5 % in one tail. The one-sided 95 % upper
limit for `k = 0` solves `(1 − p)^n = 0.05`:

    p_up = 1 − 0.05^{1/n} ≈ −ln(0.05)/n = 2.996/n ≈ 3/n.

This is the *rule of three*, the Poisson limit of Example 9.8 with
`μ = np`.

**Example 9.15** (The rule of three). The program tabulates the exact
limit against `3/n` and `−ln(0.05)/n`, then asks: a qubit prepared along
`+z` and measured along `z` should never give "down"; if 300 shots give
none, how large can the error probability be?

```text
--- Example 9.15: The rule of three
        n    exact 1 - 0.05^(1/n)     3/n        -ln(0.05)/n
       10      2.588656e-01       3.0000e-01    2.995732e-01
      100      2.951305e-02       3.0000e-02    2.995732e-02
     1000      2.991250e-03       3.0000e-03    2.995732e-03
  1000000      2.995728e-06       3.0000e-06    2.995732e-06
qubit prepared along +z, measured along z: 0 'down' in 300 shots -> P(down) < 0.00994 (95%, one-sided)
```

At `n = 100` the rule is within 2 % of the exact value, at `n = 1000`
within 0.3 %; it rests on `ln(1 − p) ≈ −p` and fails only when `3/n` is not
small (0.259, not 0.3, at `n = 10`). Three hundred clean shots bound the
error below 1 %; 0.1 % takes 3000. In everyday terms: something tried `n`
times without failure has a failure rate probably below `3/n`, not zero.

#### Exercises

**Exercise 9.14.** How many noise cells, all free of false alarms, show at
95 % confidence (one-sided) that `P_fa < 10⁻⁶`?

<details><summary>Answer</summary>

Solve `(1 − 10⁻⁶)^n ≤ 0.05`: `n ≥ ln(0.05)/ln(1 − 10⁻⁶) = 2995730.8`, so
`n = 2,995,731`, the rule of three's `3 × 10⁶`.

</details>

**Exercise 9.15.** What is the one-sided 99 % zero-event upper limit? Show
that the binomial and Poisson calculations agree for large `n`.

<details><summary>Answer</summary>

`(1 − p)^n = 0.01` gives `p ≈ −ln(0.01)/n = 4.6052/n`. The Poisson
`e^{−np} = 0.01` gives the same, because
`(1 − p)^n = e^{n ln(1 − p)}` and `ln(1 − p) = −p + O(p²)`.

</details>

## 9.3 Likelihood Intervals and Nuisance Parameters

Pivots are rare, and exact test inversion is easy only with one
parameter. The likelihood of [§6.3.2](06-maximum-likelihood.md#632-maximum-likelihood) gives a construction that works in
almost any model, handles nuisance parameters and respects boundaries,
with approximate but usually very good coverage.

### 9.3.1 The Likelihood-Ratio Interval

[Chapter 6](06-maximum-likelihood.md#632-maximum-likelihood) pictured the log-likelihood `ℓ(θ)` as a landscape with the MLE
at its summit. A likelihood interval is a contour line: the parameters
within a fixed drop of the summit.

#### Wilks's Theorem

How far down should the contour be? Near its peak a smooth log-likelihood
is approximately a parabola, `ℓ(θ) ≈ ℓ(θ̂) − ½ I_n (θ − θ̂)²`, with curvature
the observed Fisher information `I_n` ([§7.1.1](07-cramer-rao.md#711-the-score-and-its-variance)). Since `θ̂` is
approximately Gaussian with variance `1/I_n`, twice the drop,

    2[ℓ(θ̂) − ℓ(θ)] ≈ I_n (θ̂ − θ)²,

is the square of a standard Gaussian when `θ` is the truth, that is, `χ²₁`.
Wilks (1938) proved this for the likelihood ratio in general: under
regularity conditions (the true value an interior point of the parameter
space, a smooth likelihood, i.i.d. data), `2[ℓ(θ̂) − ℓ(θ)]` tends to `χ²₁`
for one parameter. [§8.3.1](08-detection.md#831-nuisance-parameters-and-the-generalized-likelihood-ratio)
checked the law on the qubit test of `p = ½` and showed where it fails:
for the CFAR's generalized likelihood ratio, with the true `S = 0` on the
boundary, the exact size of `2 ln Λ > 3.84` is 0.0139, not 0.05.
Inverting the likelihood-ratio test, the 95 % likelihood-ratio interval is

    C = {θ : 2[ℓ(θ̂) − ℓ(θ)] ≤ χ²₁(0.95) = 3.841},

the `θ` within 1.92 log-likelihood units of the top. On a perfect
parabola this is the Wald interval `θ̂ ± 1.96/√I_n`; elsewhere the contour
follows the true shape.

For a Poisson count `k` with mean `μ`, `ℓ(μ) = k ln μ − μ` up to a
constant, `μ̂ = k`, and

    2[ℓ(k) − ℓ(μ)] = 2[k ln(k/μ) − (k − μ)].

**Example 9.16** (A likelihood-ratio interval for six photons). The
program solves `2Δℓ = 3.841` for `k = 6` by Brent's method, and again with
`OnOffProfileInterval` of [§9.3.2](#932-profile-likelihood-for-a-signal-over-background), its background pinned to zero by an
empty off measurement a billion windows long. It then computes the exact
coverage for three means, beside Example 9.2's:

```text
--- Example 9.16: A likelihood-ratio interval for six photons
k = 6, Poisson mean: likelihood ratio [2.385, 12.158]  (6 - 3.615, 6 + 6.158)
  exact (Example 9.7) [2.202, 13.059];  Wald 6 +- 1.96 sqrt(6) = [1.199, 10.801]
  exact coverage, likelihood ratio against Wald (Example 9.2):  mu = 1: 0.9810 / 0.6315,  mu = 4: 0.9603 / 0.9056,  mu = 10: 0.9437 / 0.9257
```

The likelihood interval is asymmetric like the Garwood interval, a little
narrower, and far closer to it than Wald's `6 ± 4.8`. Its coverage, 98.1 %,
96.0 % and 94.4 %, stays near 95 % where Wald manages 63 %. At `k = 0` it
is `[0, 1.92]` (Exercise 9.17), short but not empty.

#### Invariance Under Reparametrization

A radar engineer quotes noise power in decibels, a statistician in watts.
The likelihood interval does not care: the likelihood belongs to the
*distribution*, not its label, so for monotone `ψ = g(θ)`,
`ℓ_ψ(g(θ)) = ℓ_θ(θ)`. The landscape is only stretched along its axis, and
the contour's ends map through `g`. Wald assumes a parabola, and a parabola
in watts is not one in decibels.

**Example 9.17** (Three parametrizations of the noise power). For 16
exponential reference cells the log-likelihood is
`ℓ(μ) = −16 ln μ − 16x̄/μ`, so with `r = x̄/μ`,
`2Δℓ = 32(r − 1 − ln r)`. The program solves in `μ`, then in
decibels, and checks that the ends map. Each exact coverage follows from
the gamma law of `x̄`, as in Example 9.5:

```text
--- Example 9.17: Three parametrizations of the noise power
16 exponential cells:   interval / xbar      in dB             exact coverage
  exact pivot        [0.6467, 1.7495]   -1.89 / +2.43    0.9500
  likelihood ratio   [0.6357, 1.7049]   -1.97 / +2.32    0.9488
  Wald in mu         [0.5100, 1.4900]   -2.92 / +1.73    0.9198
  Wald in ln mu      [0.6126, 1.6323]   -2.13 / +2.13    0.9444
likelihood ratio solved in dB directly: -1.9675 / +2.3169 dB
```

The likelihood-ratio interval nearly matches the pivot, covering 94.88 %,
with the same ends in dB either way. Wald covers 92.0 % in `μ` but 94.4 %
in `ln μ`, where the log-likelihood is closer to a parabola. One may hunt
for the parametrization that suits Wald; the likelihood ratio does the
hunting automatically.

#### Exercises

**Exercise 9.16.** Show that for the Gaussian mean with known `σ` the
likelihood-ratio interval is exactly `x̄ ± 1.96σ/√n`.

<details><summary>Answer</summary>

`ℓ(μ) = −Σ(x_i − μ)²/(2σ²) + const = −n(x̄ − μ)²/(2σ²) + const`, a perfect
parabola with its top at `x̄`. So `2Δℓ = n(x̄ − μ)²/σ²`, and
`2Δℓ ≤ 3.841 = 1.96²` is `|x̄ − μ| ≤ 1.96σ/√n`. For this model Wilks's
theorem is exact at every `n`.

</details>

**Exercise 9.17.** Find the 95 % likelihood-ratio interval for a Poisson
mean when `k = 0`.

<details><summary>Answer</summary>

With `k = 0`, `ℓ(μ) = −μ`, maximized at `μ̂ = 0`, so `2Δℓ = 2μ`. The
interval is `2μ ≤ 3.841`, that is `[0, 1.9207]`. Compare the one-sided
exact limit 2.996 of Example 9.8: at the boundary the likelihood interval
is short, a first sign of the boundary effects of [§9.3.3](#933-boundaries).

</details>

### 9.3.2 Profile Likelihood for a Signal over Background

Most measurements have parameters we must estimate but do not care
about. The profile likelihood removes them.

#### The On/Off Measurement

The photon counter watches a weak source: signal photons with mean `s`
per window over dark counts with mean `b`. A window on the source
records

    n_on ~ Poisson(s + b),

and a separate shuttered measurement, `τ = 5` windows long, records
dark counts only:

    n_off ~ Poisson(τ b).

`s` is the parameter of interest; `b` is a *nuisance parameter*, as the
noise level is for a CFAR's cell under test. The joint log-likelihood
is

    ℓ(s, b) = n_on ln(s + b) − (s + b) + n_off ln(τb) − τb.

Setting both partial derivatives to zero gives the joint MLE:
`b̂ = n_off/τ` (the background rate measured with the shutter closed) and
`ŝ = n_on − n_off/τ` (on-counts minus the expected background). For a
*fixed* `s`, the best background `b̂(s)` solves `∂ℓ/∂b = 0`:

    n_on/(s + b) + n_off/b = 1 + τ.

Multiplying by `b(s + b)` turns this into a quadratic in `b`,

    (1 + τ) b² + [(1 + τ)s − n_on − n_off] b − n_off s = 0,

whose positive root is `b̂(s)` in closed form (Rolke, López and Conrad
2005). `statkit`'s `OnOffProfileInterval.b_hat` evaluates it:

```python
def b_hat(self, s, n_on, n_off):
    t1 = 1 + self.tau
    bq = t1 * s - n_on - n_off
    return (-bq + np.sqrt(bq * bq + 4 * t1 * n_off * s)) / (2 * t1)
```

**Example 9.18** (On and off counts for the photon counter). With `s = 4`,
`b = 1` and THEORY.md's seed 903, the program draws one pair of counts,
evaluates `b̂(s)` at four values of `s`, and checks each against the score
equation and one against a numerical maximization:

```text
--- Example 9.18: On and off counts for the photon counter
s = 4, b = 1, tau = 5 (seed 903): n_on = 6, n_off = 6
joint MLE: b_hat = n_off/tau = 1.2, s_hat = n_on - n_off/tau = 4.8
  s =  0.0: b_hat(s) = 2.0000   n_on/(s + b) + n_off/b = 6.000000
  s =  2.5: b_hat(s) = 1.3508   n_on/(s + b) + n_off/b = 6.000000
  s =  4.8: b_hat(s) = 1.2000   n_on/(s + b) + n_off/b = 6.000000
  s = 11.0: b_hat(s) = 1.0902   n_on/(s + b) + n_off/b = 6.000000
```

The best background depends on the signal assumed. With no signal, all
12 counts are background over six windows, and `b̂ = 2`. As `s` grows,
`b̂(s)` falls towards the off measurement's value, and at `ŝ = 4.8` it is
the joint MLE, 1.2.

#### Profiling Out the Background

The *profile log-likelihood* is the landscape seen from the `s` axis,
with `b` always set to its best value:

    ℓ_p(s) = max_b ℓ(s, b) = ℓ(s, b̂(s)).

Picture `ℓ(s, b)` as a mountain range: for each `s`, walk across in the
`b` direction and record the highest point. The profile is the ridge line
so traced, and Wilks's theorem applies to it (`χ²₁` for one parameter of
interest, whatever the number of nuisance parameters), so

    C = {s : 2[ℓ_p(ŝ) − ℓ_p(s)] ≤ 3.841}.

Maximizing over `b` at every `s` gives each `s` its best chance, so the
interval widens to include the background's uncertainty.
`OnOffProfileInterval.interval` finds the ends by 60 steps of vectorized
bisection, with the lower end 0 when `s = 0` is inside.

**Example 9.19** (The profile interval for the signal). The program
computes the interval for the counts of Example 9.18, checks that
`2Δℓ_p = 3.841` at both ends, and finds both ends again with Brent's
method:

```text
--- Example 9.19: The profile interval for the signal
profile likelihood [0.977, 11.015]  = 4.8 - 3.8 + 6.2
Wald 4.8 +- 1.96 x 2.4980 = [-0.096, 9.696]
```

Wald, with the variance `n_on + n_off/τ²` of `ŝ`, reaches below zero, to
a negative photon rate. The profile interval follows the skewed
likelihood, 3.8 below `ŝ` and 6.2 above, and stays positive.

#### Exact Coverage on a Grid

The counts are discrete, so coverage is again a finite sum, now over pairs
`(n_on, n_off)`:

    C(s) = Σ P(n_on | s + b) P(n_off | τb) · 1[s ∈ C(n_on, n_off)].

With `b = 1` and `s ≤ 10`, counts of 80 or more have negligible
probability, so an 80 × 80 grid suffices.

**Example 9.20** (Exact coverage of the photon-counter intervals). The
program evaluates both intervals for all 6400 count pairs at once and sums
their probabilities at three signal strengths. It checks that the grid
holds all but `10⁻¹²` of the probability, and checks the `s = 4` profile
coverage against 20000 simulated measurements:

```text
--- Example 9.20: Exact coverage of the photon-counter intervals
   s     profile   Wald      (b = 1; sum over n_on, n_off < 80)
   1.0   0.9781    0.8613
   4.0   0.9413    0.9072
  10.0   0.9451    0.9307
```

The profile interval stays within 1.5 points of 95 % for `s = 4` and 10,
and over-covers (97.8 %) at `s = 1`, where clipping at 0 adds coverage.
Wald falls to 86.1 % at `s = 1` and is nearly 2 points short at `s = 10`.
Below about ten counts, trust the profile, not Wald.

#### Exercises

**Exercise 9.18.** Derive the joint MLE `ŝ = n_on − n_off/τ`,
`b̂ = n_off/τ`. What does the joint MLE become when `n_on < n_off/τ`, if
`s` must be nonnegative?

<details><summary>Answer</summary>

`∂ℓ/∂s = n_on/(s + b) − 1 = 0` gives `s + b = n_on`. Then
`∂ℓ/∂b = n_on/(s + b) − 1 + n_off/b − τ = n_off/b − τ = 0` gives
`b = n_off/τ`, hence `ŝ = n_on − n_off/τ`. If that is negative, the maximum
over `s ≥ 0` lies on the boundary `ŝ = 0`, with
`b̂ = (n_on + n_off)/(1 + τ)`, the root of the quadratic at `s = 0`. The
module clips `ŝ` at 0 in this way.

</details>

**Exercise 9.19.** Why does the variance of `ŝ` contain `n_off/τ²` and not
`n_off/τ`? What happens to the Wald interval as `τ → ∞`?

<details><summary>Answer</summary>

`ŝ = n_on − n_off/τ`, and `Var(n_off/τ) = Var(n_off)/τ² = τb/τ² = b/τ`,
estimated by `n_off/τ²`. As `τ → ∞` the background is known exactly, the
variance tends to `n_on`, and the problem becomes a single Poisson count
with known background, as in Example 9.16.

</details>

### 9.3.3 Boundaries

A photon rate cannot be negative, a probability lies in `[0, 1]`, a Bloch
vector in the unit ball. Intervals must respect such edges, and the
asymptotic theory changes there.

#### Intervals That Respect the Edge

When the on-window records *fewer* counts than the background predicts,
the raw estimate is negative and a symmetric interval reaches into the
impossible. The profile interval lives on `s ≥ 0`, where the likelihood
is defined.

**Example 9.21** (Intervals at the edge). The program computes both
intervals for three count pairs with little or no apparent signal:

```text
--- Example 9.21: Intervals at the edge: fewer on-counts than expected background
  n_on  n_off   s_hat (raw)   profile            Wald
    0      5      -1.0       [0.000, 1.921]     [-1.877, -0.123]
    1     10      -1.0       [0.000, 2.883]     [-3.319, +1.319]
    3     10      +1.0       [0.000, 5.892]     [-2.614, +4.614]
```

For `n_on = 0`, `n_off = 5`, the whole Wald interval is negative: a claim,
at 95 % confidence, of a negative photon rate. The profile interval is the
upper limit `[0, 1.921]`, exactly `3.841/2`: with `n_on = 0`,
`b̂ = n_off/(1 + τ)` whatever `s` is, so `ℓ_p(s) = −s + const`. The
interval turns smoothly from two-sided into an upper limit as the evidence
weakens, the property that the "unified approach" of Feldman and Cousins (1998),
widely used in particle physics, builds on.

#### Chernoff's Mixture at s = 0

Wilks's theorem assumed the truth lies inside the parameter space. At
`s = 0` it fails in a way that can be worked out. Half the time the raw
estimate `n_on − n_off/τ`, nearly Gaussian around 0 for large counts, is
negative; then `ŝ = 0` and `2Δℓ_p(0) = 0` exactly. The other half, the
usual parabola gives `χ²₁`. The limit is the 50:50 mixture

    2Δℓ_p(0) → ½ χ²₀ + ½ χ²₁,

where `χ²₀` is a point mass at zero (Chernoff 1954). The 95 % cut for a
test of `s = 0` is therefore not 3.841 but the value `c` with
`½ P(χ²₁ > c) = 0.05`, which is `χ²₁(0.90) = 2.706` (Exercise 9.20).

**Example 9.22** (Chernoff's mixture at the boundary s = 0). With no
signal, the program computes the exact distribution of `2Δℓ_p(0)` by
summing over all count pairs, for backgrounds from 1 to 100 dark counts per
window:

```text
--- Example 9.22: Chernoff's mixture at the boundary s = 0
  b (true s = 0)   P(2 dl = 0)   P(2 dl > 2.706)   P(2 dl > 3.841)
          1          0.5796        0.0414            0.0189
          5          0.5381        0.0465            0.0238
         20          0.5190        0.0480            0.0250
        100          0.5085        0.0489            0.0243
  mixture (chi2_0 + chi2_1)/2:  0.5000        0.0500            0.0250
```

The mixture appears as the background grows: the atom at zero falls from
58 % to 51 %, and the tail beyond 2.706 rises to 4.9 %. With the naive cut
3.841 a "95 %" test of `s = 0` would have size 2.5 %, twice too reluctant
to claim a signal. At small backgrounds only the exact sums are reliable.
For an interval, clipping at 0 instead adds coverage, the over-coverage of
Example 9.20.

#### Exercises

**Exercise 9.20.** At the boundary `s = 0`, `2Δℓ` follows `½χ²₀ + ½χ²₁`.
Where should the 95 % cut be?

<details><summary>Answer</summary>

Half the probability sits at zero, so `P(2Δℓ > c) = ½P(χ²₁ > c) = 0.05`
gives `P(χ²₁ > c) = 0.10` and `c = χ²₁(0.90) = 2.706`. Equivalently, the
one-sided Gaussian quantile `1.645² = 2.706`: a test of `s = 0` against
`s > 0` is one-sided.

</details>

**Exercise 9.21.** A Bloch vector estimated by maximum likelihood is
constrained to the unit ball ([§6.4.3](06-maximum-likelihood.md#643-the-spin-direction-and-the-qubit-state)). Explain qualitatively why a
likelihood interval for the length `|r|` of a pure state behaves
like the photon counter at `s = 0`.

<details><summary>Answer</summary>

The true `|r| = 1` lies on the boundary. Often the unconstrained estimate
exceeds 1; the constrained MLE then sits on the boundary, and the drop to
`|r| = 1` is zero. Wilks's `χ²₁` again becomes a mixture with a point mass at zero,
and an interval for `|r|` is one-sided, `[r_lo, 1]`. This is also why the
constrained estimate is biased towards the centre of the ball: it can
err inwards but never outwards.

</details>

## 9.4 The Bootstrap

Every interval so far needed a model: a pivot, a test, a likelihood.
Efron (1979) asked what the data alone can do. His *bootstrap* estimates
the sampling distribution of almost any statistic by resampling the data
in hand. It is everywhere in applied statistics, and its failures are
worth knowing precisely.

### 9.4.1 Resampling the Empirical Distribution

The name comes from "pulling oneself up by one's bootstraps": the method
seems to get something from nothing. It does not.

#### The Plug-In Principle

The sampling distribution of a statistic `θ̂ = t(X₁, …, X_n)` depends on the
unknown distribution `F` of the data. If we knew `F`, we could simulate:
draw many data sets from `F`, compute `θ̂` on each, and look at the spread.
We do not know `F`, but we have an estimate of it, the *empirical
distribution* `F̂_n` of [§5.4.1](05-order-statistics.md#541-the-empirical-distribution-function), which puts probability `1/n` on each
observed value. The bootstrap *plugs in* `F̂_n` for `F` and simulates:

1. draw `n` values from the data *with replacement* (a *resample*);
2. compute the statistic on the resample, `θ̂*`;
3. repeat `B` times, and use the spread of the `θ̂*` as the spread of `θ̂`.

Drawing from `F̂_n` is exactly drawing with replacement from the data. A
resample is the data set the experiment might have produced if the world
were made of copies of our observations. Some observations appear twice
or three times, others not at all: on average a resample contains
`n[1 − (1 − 1/n)^n]` distinct values, about 63 % of them for large `n`.

For the sample mean the ideal bootstrap (`B → ∞`) can be done by hand.
Each resampled value has mean `x̄` and variance `σ̂² = Σ(x_i − x̄)²/n`
under `F̂_n`, so the resampled mean has variance `σ̂²/n`. The bootstrap
standard error of a mean is the plug-in formula `σ̂/√n`, with divisor `n`
rather than `n − 1`.

**Example 9.23** (The bootstrap standard error of a mean). The program
takes the first data set of Example 9.5, 16 exponential noise cells, and
resamples it 20000 times:

```text
--- Example 9.23: The bootstrap standard error of a mean
first seed-901 data set: 16 cells, xbar = 1.0877
bootstrap s.e. (20000 resamples, seed 908) 0.3013; plug-in sigma_hat/sqrt(n) 0.3039; s/sqrt(n) 0.3138
distinct cells per resample: mean 10.31; 16(1 - (15/16)^16) = 10.30
```

The bootstrap reproduces the plug-in standard error to within 1 %, its
Monte Carlo error, 3 % below `s/√n` (the factor `√(15/16)`), and a resample
uses 10.3 of the 16 cells, as predicted. For the mean it only rediscovers a
formula, but the same steps work for a median, a ratio of two powers or a
tracking filter's output, where no formula is at hand.

#### The Percentile Interval

The simplest bootstrap interval takes the quantiles of the resampled
statistic directly: the `α/2` and `1 − α/2` quantiles of the `θ̂*`, the
*percentile interval*. `statkit`'s `BootstrapInterval` does this for any
statistic `stat` that accepts an `axis` argument, vectorized over many data
sets at once. It draws all resample indices in one call:

```python
def interval(self, data, level=0.95):
    x = np.asarray(data)
    idx = self.rng.integers(0, x.shape[-1], x.shape[:-1] + (self.n_boot, x.shape[-1]))
    reps = self.stat(np.take_along_axis(x[..., None, :], idx, axis=-1), axis=-1)
    a = (1 - level) / 2
    return _scalar(np.quantile(reps, a, axis=-1)), _scalar(np.quantile(reps, 1 - a, axis=-1))
```

The percentile interval is right if some monotone transformation `g`
makes `g(θ̂) − g(θ)` symmetric with a law free of `θ`; like the likelihood
interval, it does not depend on the parametrization. For smooth statistics
its one-sided coverage errors are of order `1/√n`, "first-order"
accuracy.

**Example 9.24** (One percentile interval against the pivot). For the first
seed-901 data set, the program compares the percentile bootstrap (1000
resamples) with the exact pivot of Example 9.4:

```text
--- Example 9.24: One percentile interval against the pivot
data set 1 (seed 901): xbar = 1.0877
  percentile bootstrap [0.5946, 1.7345]  = xbar x [0.5467, 1.5946]
  exact pivot          [0.7034, 1.9030]  = xbar x [0.6467, 1.7495]
  quantiles of xbar/mu ~ chi2_32/32: r = [0.5716, 1.5463], product 0.8838; the pivot uses 1/r = [0.6467, 1.7495]
```

The bootstrap interval sits lower than the exact one at both ends and is
5 % narrower. The difference is not random noise, and the last line shows
where it comes from. The resampled means spread around `x̄` roughly as `x̄`
itself spreads around `μ`, so the percentile interval is close to
`x̄ × [r_lo, r_hi]`, with `r` the quantiles of `x̄/μ` (here 0.5467 and 1.5946
against 0.5716 and 1.5463). The exact interval solves `x̄/μ = r` for `μ`,
which gives `x̄ × [1/r_hi, 1/r_lo]`: the *reciprocals*. The two agree only if
`r_lo r_hi = 1`, that is, if `ln(x̄/μ)` is symmetric. It is not; the
logarithm of a gamma variable is skewed to the left, `r_lo r_hi = 0.88`,
and even an ideal percentile interval would sit 12 % too low at both
ends. That is
why the next section finds it undercovering, and on the high side.

#### Exercises

**Exercise 9.22.** Show that, for the mean, the variance of the ideal
bootstrap distribution is `σ̂²/n` with `σ̂² = Σ(x_i − x̄)²/n`.

<details><summary>Answer</summary>

A resampled value `X*` takes each `x_i` with probability `1/n`, so
`E*[X*] = x̄` and `Var*[X*] = Σ(x_i − x̄)²/n = σ̂²`. The `n` resampled values
are independent given the data, so the resampled mean has variance
`σ̂²/n`. It is smaller than the unbiased `s²/n` by the factor `(n − 1)/n`,
which is why bootstrap standard errors run slightly small for small `n`.

</details>

**Exercise 9.23.** How many distinct values does a resample of `n`
distinct observations contain on average? Evaluate it for `n = 16` and in
the limit.

<details><summary>Answer</summary>

Observation `i` is missed by all `n` draws with probability
`(1 − 1/n)^n`, so it appears with probability `1 − (1 − 1/n)^n`. Summing
over the `n` observations, the expected number of distinct values is
`n[1 − (1 − 1/n)^n]`: 10.303 for `n = 16`, and `n(1 − 1/e) = 0.6321n` as
`n → ∞`.

</details>

### 9.4.2 Coverage for Skewed Data

The percentile bootstrap is right to first order. For small skewed samples
the second-order terms are large, and its coverage shows it. This section
measures the shortfall and two standard corrections.

#### Short on the Long Side

**Example 9.25** (Coverage of the percentile bootstrap for skewed data).
The program applies `BootstrapInterval` with 1000 resamples to all 1000
seed-901 windows of Example 9.5 (THEORY.md's run) and counts misses on
each side:

```text
--- Example 9.25: Coverage of the percentile bootstrap for skewed data
1000 data sets (seed 901; s.e. 0.0069):  pivot 0.954, Wald 0.925, percentile bootstrap 0.909
bootstrap misses: mu below the interval 0.013, above it 0.078
median width, bootstrap / pivot: 0.792
```

The bootstrap covers only 90.9 %, more than five standard errors short,
and worse than the crude Wald interval. It misses on the high side six
times as often as on the low side. Two effects add up. First, a skewed
sample of 16 exponentials is usually short of the rare large values that
make up the distribution's long tail; resampling cannot invent values the
data do not contain, so the resampled means do not stretch upwards enough.
Second, as Example 9.24 showed, the percentile interval uses the
quantiles `r` of `x̄/μ` where a scale parameter needs `1/r`, which pulls the
whole interval low. The result is an interval that is a
fifth narrower than the exact one in the median and too low.

The method's name fits: pulling yourself up by your own bootstraps works
only as far as your boots reach. Sixteen cells
are short boots for an exponential tail.

#### Bootstrap-t and BCa

Two refinements reach "second-order" accuracy, with one-sided coverage
errors of order `1/n` rather than `1/√n` (Efron and Tibshirani 1993).

The *bootstrap-t* interval bootstraps a pivot instead of the estimate. For
each resample it computes the studentized statistic

    t* = (x̄* − x̄)/(s*/√n),

the resample's own `t` statistic, centred on the data's mean, which plays
the role of the truth in the bootstrap world. The quantiles of `t*` replace
the Student quantiles: the interval is `[x̄ − t*_{0.975} s/√n, x̄ −
t*_{0.025} s/√n]`. Note the reversal: the *upper* quantile of `t*` sets the
*lower* end. Because each resample's spread is estimated from that
resample, the method learns that a small `x̄` comes with a small `s`, which
is exactly the coupling that made Wald fail.

The *BCa* (bias-corrected and accelerated) interval keeps the percentile
idea but shifts the quantiles it reads off. A *bias correction*
`z₀ = Φ⁻¹(fraction of θ̂* below θ̂)` measures how far the bootstrap
distribution is off-centre, and an *acceleration* `a` measures how the
standard error changes with the parameter. It is computed from the
jackknife values `θ̂_(i)` (the statistic with observation `i` left out) as
`a = Σd_i³/(6(Σd_i²)^{3/2})`, with `d_i` the jackknife mean minus
`θ̂_(i)`. The adjusted quantile levels are

    α_j = Φ(z₀ + (z₀ + z_j)/(1 − a(z₀ + z_j))),   z_j = Φ⁻¹(0.025), Φ⁻¹(0.975).

For the mean, `d_i = (x_i − x̄)/(n − 1)` and `a` is exactly the sample
skewness `g₁` divided by `6√n`, which the program checks.

**Example 9.26** (Bootstrap-t and BCa on the same data). The program
draws fresh resamples (seed 909) for the same 1000 windows and computes
the percentile, BCa and bootstrap-t intervals from the same resampled
means:

```text
--- Example 9.26: Bootstrap-t and BCa on the same data
1000 seed-901 data sets, 1000 resamples each (seed 909)
                 coverage   miss low   miss high
  percentile       0.906      0.014      0.080
  BCa              0.913      0.025      0.062
  bootstrap-t      0.948      0.011      0.041
  exact pivot      0.954      0.021      0.025
BCa acceleration a = g1/(6 sqrt n): median a = 0.0482, median sample skewness g1 = 1.156; population g1 = 2 gives 0.0833
```

With new resamples the percentile interval covers 90.6 %, consistent with
the 90.9 % of Example 9.25. The bootstrap-t interval covers 94.8 %, within
a standard error of 95 %, although its misses are still lopsided. BCa
moves the misses towards balance (2.5 % low and 6.2 % high, against 1.4 %
and 8.0 %) but barely raises the coverage, 91.3 %. The reason is in the
last line: BCa estimates its corrections from the sample's skewness, and
16 exponentials show a median skewness of 1.16 where the truth is 2. A
correction estimated from short boots is itself short. BCa shifts the
interval; only the studentized method also widens it. As the window
grows, all three approach 95 %. With a model, as here, the exact
pivot remains the best answer: the bootstrap is for problems that have no
pivot.

#### Exercises

**Exercise 9.24.** Show that for the mean the jackknife acceleration
`a = Σd_i³/(6(Σd_i²)^{3/2})` equals `g₁/(6√n)`, with
`g₁ = m₃/m₂^{3/2}` the sample skewness and `m_k = Σ(x_i − x̄)^k/n`.

<details><summary>Answer</summary>

`θ̂_(i) = (n x̄ − x_i)/(n − 1)`, whose average over `i` is `x̄`, so
`d_i = x̄ − θ̂_(i) = (x_i − x̄)/(n − 1)`. The factor `1/(n − 1)` cancels
between numerator and denominator (powers 3 and `2 × 3/2`), leaving
`Σ(x_i − x̄)³/(6(Σ(x_i − x̄)²)^{3/2}) = n m₃/(6 n^{3/2} m₂^{3/2}) = g₁/(6√n)`.

</details>

**Exercise 9.25.** In bootstrap-t, why is `t*` centred on `x̄` and not on the
true `μ`? Why does the upper quantile of `t*` set the lower end of the
interval?

<details><summary>Answer</summary>

In the bootstrap world the data's distribution `F̂_n` plays the role of the
truth, and its mean is `x̄`; centring on `x̄` is what makes `t*` mimic
`(x̄ − μ)/(s/√n)`. Then `P(t ≤ t*_{0.975}) ≈ 0.975`, that is
`x̄ − t*_{0.975} s/√n ≤ μ` with probability 0.975: solving the pivot
inequality for `μ` turns the upper quantile into the lower end, exactly as
for the `χ²` pivot in [§9.1.2](#912-pivots).

</details>

### 9.4.3 When the Bootstrap Fails

The bootstrap needs the statistic to depend smoothly on the empirical
distribution. The sample maximum does not, and the failure is total.

#### The Atom at the Sample Maximum

Draw `n` values uniformly from `[0, θ]`; the natural estimate of `θ` is the
sample maximum `M`. Its true distribution is continuous:
`P(M ≤ x) = (x/θ)^n`, so `M/θ` has the Beta(n, 1) density `n u^{n−1}`.
The chance that `M` falls within 0.001θ of `θ` is `1 − 0.999^n`.

Now bootstrap it. A resample's maximum equals the sample maximum unless all
`n` draws miss the largest observation, which happens with probability
`(1 − 1/n)^n`. So

    P(M* = M) = 1 − (1 − 1/n)^n → 1 − 1/e = 0.632.

The bootstrap distribution has an *atom*, a single value carrying 63 % of
the probability, where the true distribution has none (Bickel and Freedman
1981).

**Example 9.27** (The bootstrap atom at the sample maximum). The program
draws 50 uniforms (THEORY.md's seed 904), resamples them 20000 times, and
counts the resampled maxima equal to the sample maximum:

```text
--- Example 9.27: The bootstrap atom at the sample maximum
50 Uniform(0, 1) draws (seed 904), sample max 0.9739
P(bootstrap max = sample max): 0.6386 over 20000 resamples; 1 - (1 - 1/n)^n = 0.6358; 1 - 1/e = 0.6321
true law: P(max of 50 within 0.001 of the top) = 1 - 0.999^50 = 0.0488
```

The bootstrap puts 63.9 % of its resampled maxima at one point, against a
predicted 63.6 %. The true sampling distribution puts only 4.9 % even in a
window of width 0.001 at the top. The bootstrap has not estimated the
distribution of the maximum at all; it has reproduced the one maximum it
was given. Picture the order statistics of [§5.3](05-order-statistics.md#53-order-statistics) as a race's finishing order:
rerun the race with runners resampled from the field, and most of the time
the same runner wins.

#### Zero Coverage, and the Exact Pivot

The consequence for intervals is stark. Every resampled maximum is one of
the data, so it is at most `M`, and `M < θ` with probability one. The
percentile interval for `θ` lies entirely below `θ`: its coverage is exactly
zero, whatever the level.

The model offers a pivot instead. `M/θ ~ Beta(n, 1)`, whose quantiles are
`q^{1/n}`, so `P(0.025^{1/n} ≤ M/θ ≤ 0.975^{1/n}) = 0.95` and

    θ ∈ [M/0.975^{1/n},  M/0.025^{1/n}].

**Example 9.28** (Zero coverage, and the exact pivot). The program draws
2000 data sets of 50 uniforms with `θ = 1`, applies `BootstrapInterval`
with `stat=np.max` and 500 resamples to all of them, and compares the
pivot:

```text
--- Example 9.28: Zero coverage, and the exact pivot
2000 data sets of 50, theta = 1: percentile bootstrap coverage 0.000; pivot [M/0.975^(1/n), M/0.025^(1/n)] 0.946
pivot factors for n = 50: [1.00051, 1.07657]
```

Not one of 2000 bootstrap intervals contains `θ`; the program also checks
that every upper end is at most the sample maximum. The pivot covers
94.6 %, within one standard error of 95 %. Its factors show what the
bootstrap could not: the truth lies *above* the maximum, by between 0.05 %
and 7.7 %. A resampling method can never put an interval there, because it
never sees a value larger than the largest it was given.

The general lesson: the bootstrap works when the statistic is a smooth
function of the empirical distribution (means, smooth functions of means,
quantiles in the bulk) and fails for extremes, for parameters on a
boundary, and for statistics whose distribution has jumps. In radar the
extremes are exactly what matters (the largest return, the tail beyond a
threshold), so the bootstrap is a tool for the bulk, and the tails need the
exact laws of [Chapters 2](02-counting-noise.md) and [5](05-order-statistics.md).

#### Exercises

**Exercise 9.26.** Show that `P(max* = max) = 1 − (1 − 1/n)^n` for a
bootstrap resample of `n` distinct values, and find its limit.

<details><summary>Answer</summary>

The maximum is missed only if all `n` independent draws avoid it, each
with probability `1 − 1/n`, so the probability of missing it is
`(1 − 1/n)^n → 1/e`. The atom is `1 − (1 − 1/n)^n`: 0.6513 for `n = 10`,
0.6358 for `n = 50`, and `1 − 1/e = 0.6321` in the limit.

</details>

**Exercise 9.27.** Derive the pivot interval for `θ` from `M/θ ~ Beta(n, 1)`,
and compute its factors for `n = 50`. Why is it always above `M`?

<details><summary>Answer</summary>

`P(M/θ ≤ u) = u^n`, so the `q` quantile is `q^{1/n}`. From
`0.025^{1/n} ≤ M/θ ≤ 0.975^{1/n}` we get
`M/0.975^{1/n} ≤ θ ≤ M/0.025^{1/n}`, factors 1.00051 and 1.07657 for
`n = 50`. Both factors exceed 1 because every quantile of `M/θ` is below 1:
the maximum always underestimates the end point.

</details>

**Exercise 9.28.** Bootstrap the *median* of the same uniform samples
instead of the maximum. Does the percentile interval cover `θ/2`?

<details><summary>Answer</summary>

Yes, approximately. With 2000 data sets of 50 (seed 910) and 500 resamples
each, the percentile interval for the median covers `θ/2 = 0.5` in 94.3 % of
data sets. The median is a quantile in the bulk of a smooth density, so the
bootstrap distribution approximates its sampling distribution well. The
contrast with the maximum is the whole point: smooth in the middle, broken
at the edge.

</details>

## Further reading

- J. Neyman, *Outline of a Theory of Statistical Estimation Based on the
  Classical Theory of Probability*, Philosophical Transactions of the Royal
  Society A, 1937.
- E. B. Wilson, *Probable Inference, the Law of Succession, and Statistical
  Inference*, Journal of the American Statistical Association, 1927.
- C. J. Clopper and E. S. Pearson, *The Use of Confidence or Fiducial
  Limits Illustrated in the Case of the Binomial*, Biometrika, 1934.
- L. D. Brown, T. T. Cai and A. DasGupta, *Interval Estimation for a
  Binomial Proportion*, Statistical Science, 2001.
- S. S. Wilks, *The Large-Sample Distribution of the Likelihood Ratio for
  Testing Composite Hypotheses*, Annals of Mathematical Statistics, 1938.
- H. Chernoff, *On the Distribution of the Likelihood Ratio*, Annals of
  Mathematical Statistics, 1954.
- W. A. Rolke, A. M. López and J. Conrad, *Limits and Confidence Intervals
  in the Presence of Nuisance Parameters*, Nuclear Instruments and Methods
  in Physics Research A, 2005.
- G. J. Feldman and R. D. Cousins, *Unified Approach to the Classical
  Statistical Analysis of Small Signals*, Physical Review D, 1998.
- P. J. Bickel and D. A. Freedman, *Some Asymptotic Theory for the
  Bootstrap*, Annals of Statistics, 1981.
- B. Efron, *Bootstrap Methods: Another Look at the Jackknife*, Annals of
  Statistics, 1979.
- B. Efron and R. J. Tibshirani, *An Introduction to the Bootstrap*,
  Chapman & Hall, 1993.
