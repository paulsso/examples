# Chapter 5 — Descriptive Statistics, Order Statistics and the Empirical Distribution

The first four chapters built probability laws and learned to simulate
them. This chapter starts from the other end, from data, and asks what can
be said about the law that produced them before any model is fitted. The
radar hands us 1000 noise powers and needs the noise level to set a
threshold; the photon counter hands us 1000 counts and we want to know
whether the light is a laser or a lamp. The first tools are summaries: the
mean, the variance, the median. Each is computed from the data, so each is
itself random, and the central question is not "what is the mean?" but
"how far from the truth is the mean I computed, and what can drag it
away?"

Three answers run through the chapter. Moments are efficient but fragile:
one wild value moves the mean without limit, and higher moments cost more
data. Ranks are robust: the median and the other *order statistics*, the
sorted values, ignore how far out the extremes lie, which is what the
radar's order-statistic CFAR exploits. And the *empirical distribution
function* estimates the whole distribution with a band valid for every
continuous law, but it measures the bulk, not the far tail where a
detection threshold lives.

After the chapter you can compute a standard error, by formula and by
replicate simulation, and carry it through a function; put a number on the
choice between a mean and a median; derive the law of any order statistic
and the false-alarm probability of OS-CFAR; draw a distribution-free band
around a distribution function; and estimate a density without being
fooled at a boundary. Every number is printed and
checked by the chapter's program, `book/examples/ch05.py`, through the
course module `statkit.py`; the notebook `notebooks/ch05-order-statistics.ipynb`
draws the histograms, bands and densities described here in words. The
statistics of this chapter are the raw material of the estimators of
[Chapter 6](06-maximum-likelihood.md), and the empirical distribution is the
population from which the bootstrap of [Chapter 9](09-confidence-intervals.md) resamples.

## 5.1 Moments and Their Errors

The simplest summaries of a sample are its moments. This sub chapter
derives how much each fluctuates from sample to sample, and carries that
fluctuation through functions of the moments: the noise level in decibels
and the Fano factor of photon counts.

### 5.1.1 The Sample Mean and the Sample Variance

A *sample* is a list `X₁, …, X_n` of independent draws from one
distribution, with mean `μ` and variance `σ²`. A *statistic* is any number
computed from the sample. It is a random variable, and its distribution
over imaginary repetitions of the experiment is its *sampling
distribution*.

#### Summaries of a Sample

The *sample mean* and the *sample variance* are

    x̄ = (1/n) Σ Xᵢ,     s² = Σ (Xᵢ − x̄)²/(n − 1).

The sample mean is a *location* statistic, saying where the data sit; the
sample variance and its root `s`, the sample standard deviation, are
*scale* statistics, saying how widely they spread. The mean of `x̄` is
`μ`, because expectation is linear, so `x̄` is *unbiased*: on average over
repetitions it is right. Its variance follows from independence, since the
variances of independent terms add:

    Var x̄ = (1/n²) Σ Var Xᵢ = σ²/n.

The standard deviation of a statistic is called its *standard error*
(s.e.). For the mean it is `σ/√n`, the `1/√n` law of [§3.1.1](03-limit-theorems.md#311-averages-and-their-spread): to halve
the error, take four times the data. In practice `σ` is unknown and `s`
stands in for it.

The running radar data set is receiver noise, circular complex Gaussian
with total power 1 (`σ² = ½` per quadrature), so the noise power `|z|²` in
each range cell is a unit exponential, `Exp(1)`, with mean 1 and variance 1
([§1.3.1](01-probability-born-rule.md#131-complex-noise-and-the-rayleigh-envelope)).
A CFAR detector must estimate this power cell by cell, so "how well can `n`
cells estimate the noise level?" comes back in every sub chapter.

**Example 5.1** (Summaries of the noise sample). The chapter's sample is
1000 noise powers drawn with seed 501. The program computes the mean and the
variance, both directly with NumPy and by the explicit sums:

```text
--- Example 5.1: Summaries of the noise sample
n = 1000 noise powers (seed 501), Exp(1): mean 1, variance 1
sample mean 0.9948, sample variance 0.8893, sample sd 0.9430
smallest 0.00083, largest 5.7687
standard error of the mean: s/sqrt(n) = 0.0298, sigma/sqrt(n) = 0.0316
```

The mean is 0.17 standard errors below the truth. The variance is 0.11
low, which looks worse, but the variance is much noisier than the mean
(Example 5.3) and 0.11 is 1.2 of its standard errors. The extremes, 0.00083
and 5.77, are explained in [§5.3](#53-order-statistics).

#### Why n − 1

The divisor `n − 1` in `s²` looks arbitrary. It is there because the
deviations are measured from `x̄`, not from `μ`, and `x̄` is closer to the
data than `μ` is: it is the number that minimizes `Σ(Xᵢ − c)²` over `c`.
Write `Xᵢ − x̄ = (Xᵢ − μ) − (x̄ − μ)`, square and sum. The cross term is
`−2(x̄ − μ) Σ(Xᵢ − μ) = −2n(x̄ − μ)²`, so

    Σ (Xᵢ − x̄)² = Σ (Xᵢ − μ)² − n (x̄ − μ)².

Take expectations: the first sum has mean `nσ²` and the second term has
mean `n Var x̄ = σ²`. The sum of squares therefore has mean `(n − 1)σ²`, and
dividing by `n − 1` makes `s²` unbiased. One way to say it: estimating the
mean from the same data uses up one *degree of freedom*, one of the `n`
independent directions in which the data can vary. Dividing by `n` gives a
variance that is too small by the factor `(n − 1)/n`, invisible for 1000
cells and 6 % for a CFAR window of 16.

**Example 5.2** (Why the divisor is n − 1). A CFAR reference window has 16
cells. The program draws `10⁵` windows of 16 noise powers (seed 503, the
windows used throughout the chapter) and averages the two versions of the
variance over them:

```text
--- Example 5.2: Why the divisor is n - 1
1e5 windows of 16 noise cells (seed 503):
  average of s^2 with divisor n - 1: 1.0005  (exact 1)
  average with divisor n:            0.9380  (exact (n - 1)/n = 0.9375)
  sd of s^2 over the windows: 0.7116  (exact sqrt(mu4/n - (n-3)/(n(n-1))) = 0.7130)
```

The divisor `n` is 6.25 % low, as predicted. The last line is a warning:
a 16-cell variance is uncertain by 71 % of what it measures (the formula is
the next topic's).

#### The Error of the Variance

How noisy is `s²` itself? The *central moments* of a distribution are
`μ_k = E(X − μ)^k`; `μ₂ = σ²`. A calculation like the one above, but with
fourth powers, gives the exact result

    Var s² = μ₄/n − σ⁴ (n − 3)/(n(n − 1)),

and to leading order in `1/n`

    Var s² ≈ (μ₄ − σ⁴)/n.

The reason: `s²` is nearly an average of the squared deviations
`(Xᵢ − μ)²`, whose own variance is `μ₄ − σ⁴`, so the error of the variance
is set by the fourth moment. For a Gaussian `μ₄ = 3σ⁴`, so
`Var s² ≈ 2σ⁴/n`. For the unit exponential `μ₄ = 9` (Exercise 5.2), so

    s.e.(s²) = √(8/n),     s.e.(x̄) = √(1/n):

the variance of the noise power is `√8 = 2.83` times harder to estimate than
its mean. The general lesson is that each higher moment costs more data,
because it gives more weight to the rare large values. A sixth moment would
need `μ₁₂`, and for the exponential `μ₁₂` is in the hundreds of millions.

**Example 5.3** (The standard errors of the mean and the variance). The
program draws 2000 replicate samples of 1000 cells (seed 502), computes
`x̄` and `s²` of each, and measures how much each statistic scatters over
the replicates. A replicate simulation of this kind is the most direct
meaning of "standard error":

```text
--- Example 5.3: The standard errors of the mean and the variance
2000 replicate samples of n = 1000 (seed 502)
  sd of the sample mean:     0.0319   theory 1/sqrt(n) = 0.0316
  sd of the sample variance: 0.0896   theory sqrt((mu4 - sigma^4)/n) = sqrt(8/n) = 0.0894 (exact 0.0895)
  ratio 2.810   theory sqrt(8) = 2.828
```

Both agree with theory within the replicates' own sampling error, about
1.6 % on a standard deviation from 2000 replicates. In the radar's terms,
1000 cells fix the noise power to ±3 %, but its fluctuation only to ±9 %.

#### Exercises

**Exercise 5.1.** Show that `E Σ(Xᵢ − x̄)² = (n − 1)σ²` using only the
identity of the topic "Why n − 1" and `Var x̄ = σ²/n`. Where does the
independence of the `Xᵢ` enter?

<details><summary>Answer</summary>

`E Σ(Xᵢ − μ)² = nσ²` needs only identical distribution; `Var x̄ = σ²/n`
needs independence, since covariances would add to it. Subtracting, `nσ² − σ² = (n − 1)σ²`. With
correlated data, such as the Markov chains of [§4.4.1](04-monte-carlo.md#441-the-variance-of-a-correlated-mean), `s²` is biased.
The program checks the identity on the seed-501 sample.

</details>

**Exercise 5.2.** The raw moments of `Exp(1)` are `E X^k = k!`. Expand
`(X − 1)⁴` and show `μ₄ = 9`. What is the standard error of `s²` for 1000
cells?

<details><summary>Answer</summary>

`E(X − 1)⁴ = E X⁴ − 4E X³ + 6E X² − 4E X + 1 = 24 − 24 + 12 − 4 + 1 = 9`.
Then `√((9 − 1)/1000) = 0.0894`, as in Example 5.3.

</details>

**Exercise 5.3.** The radar wants its noise power to 1 % (one standard
error). How many cells does it need if it uses (a) the mean of the powers,
(b) the sample variance of the powers, (c) the sample variance of the
in-phase samples `I`, which are Gaussian with variance `½` (the noise power
is then `2s²`)?

<details><summary>Answer</summary>

(a) `1/√n = 0.01`, so `n = 10000`. (b) `√(8/n) = 0.01`, so `n = 80000`:
the variance of the powers is a poor estimate of their mean, although both
equal 1. (c) For Gaussian data `Var s² = 2σ⁴/(n − 1)`, so `√(2/(n − 1)) = 0.01`
and `n = 20001` samples: as many Gaussian numbers as the `I` and `Q` of
(a)'s 10000 cells, the same information.

</details>

### 5.1.2 The Delta Method and the Fano Factor

Often the quantity of interest is a function of moments, such as a level
in decibels or a ratio of variance to mean. The *delta method* carries a
standard error through such a function.

#### Linearizing a Function of the Mean

If `x̄` is close to `μ`, a smooth function `g(x̄)` is close to its tangent
line:

    g(x̄) ≈ g(μ) + g′(μ)(x̄ − μ),

so `g(x̄)` fluctuates like `x̄`, stretched by the slope:

    Var g(x̄) ≈ g′(μ)² σ²/n.

This is the error propagation of a physics laboratory, with the standard
error as `δx`: the slope magnifies or shrinks the fluctuations of `x̄`,
linearly only while they are small enough that the curvature of `g` is
invisible. The second-order term gives
the leading *bias*, `E g(x̄) − g(μ) ≈ ½ g″(μ) σ²/n`, which is smaller than
the standard error by a further factor `1/√n`.

**Example 5.4** (The noise level in decibels). A radar engineer quotes the
noise level as `L = 10 log₁₀ x̄` dB. Here `g′(μ) = 10/(μ ln 10)`, so with
`μ = σ = 1` the standard error is `10/(ln 10 √n) = 4.343/√n` dB, and the
second-order bias is `−(10/ln 10)/(2n)`. The program compares both with the
2000 replicates of Example 5.3:

```text
--- Example 5.4: The noise level in decibels
L = 10 log10(xbar), n = 1000: delta method s.e. = 10/(ln 10 sqrt(n)) = 0.1373 dB
  2000 replicates (seed 502): mean of L -0.0075 dB, sd 0.1386 dB
  second-order bias -(10/ln 10)/(2n) = -0.0022 dB
```

The replicate scatter matches the delta method within its own 1.6 %
uncertainty; the 0.002 dB bias is lost in the replicate mean's standard
error of 0.003 dB. A noise estimate from `n` cells is uncertain by
`4.3/√n` dB, so 16 cells give ±1.1 dB, which is why a CFAR's threshold multiplier must be
larger than the known-noise value (the radar engineering book, §9.3.1).

#### Ratios of Moments: the Fano Factor

For a function of two statistics, linearize in both. If `T = g(A, B)`, with
`A` and `B` close to `a` and `b`, then

    Var T ≈ g_A² Var A + 2 g_A g_B Cov(A, B) + g_B² Var B,

where `g_A`, `g_B` are the partial derivatives at `(a, b)`. The covariance
term matters whenever the two statistics come from the same data.

The *Fano factor* of a count is its variance over its mean, `F = σ²/μ`.
[§2.2](02-counting-noise.md#22-photon-counting) showed what it measures in the photon-counting experiment: a
coherent state (a laser) gives Poisson counts, with `F = 1`; single-mode
thermal light gives Bose–Einstein counts, with `F = 1 + μ`; and nonclassical
light can give `F < 1`. The Bose–Einstein law is the geometric distribution
`P(k) = μᵏ/(1 + μ)^{k+1}`, the photon-number distribution of one mode whose
mean occupation `μ` the quantum mechanics book, §1.1.2, derives from
Planck's oscillator. The estimate is `F̂ = s²/x̄`, the module's
`fano_factor`:

```python
def fano_factor(counts) -> float:
    counts = np.asarray(counts, float)
    return float(counts.var(ddof=1) / counts.mean())
```

To find its error, take `A = s²`, `B = x̄` and `g = A/B`, so
`g_A = 1/μ` and `g_B = −σ²/μ²`. The three ingredients are `n Var s² ≈
μ₄ − σ⁴`, `n Var x̄ = σ²` and the covariance `n Cov(s², x̄) ≈ μ₃`, the third
central moment (the replicate experiments of Example 5.6 test the
result). Assembling them,

    n Var F̂ ≈ [μ₄ − σ⁴ − 2(σ²/μ)μ₃ + (σ²/μ)² σ²] / μ².

For Poisson counts every cumulant equals `μ`, so `σ² = μ₃ = μ` and
`μ₄ = μ + 3μ²`. The bracket is `μ + 3μ² − μ² − 2μ + μ = 2μ²`, and

    n Var F̂ = 2     (Poisson, any mean).

A laser's Fano factor is measured to `√(2/n)` whatever its brightness: with
1000 windows, to ±0.045.

**Example 5.5** (The Fano factor of coherent and thermal light). The
running photon data set: 1000 counting windows of mean 4 photons each, for
coherent and for thermal light (seed 504; thermal counts are drawn as the
module's `BoseEinstein.sample` draws them, a geometric variable minus one).
The standard errors are the delta method's, with the thermal moments of the
next topic:

```text
--- Example 5.5: The Fano factor of coherent and thermal light
1000 counting windows of mean 4 photons (seed 504)
  coherent: mean 4.078, var 3.990, Fano 0.978 +- 0.0447 (exact 1)
  thermal:  mean 4.049, var 21.094, Fano 5.210 +- 0.3464 (exact 1 + mu = 5)
  n Var F: coherent 2, thermal 120; s.e. ratio sqrt(60) = 7.746
```

Both measurements are within one standard error of the truth, but the
error bars differ by a factor 7.746: a noisy source is noisy to measure. To
tell a laser (`F = 1`) from a mixture with
a little thermal light (`F = 1.1`, say) at three standard errors needs
`3√(2/n) < 0.1`, or 1800 windows; to measure the thermal factor itself to
±0.1 needs 12000 (Exercise 5.5).

#### Cumulants of Thermal Light

The thermal error needs `μ₃` and `μ₄` of the Bose–Einstein law, and
*cumulants* are the quick route. The cumulants `κ_r` are the Taylor
coefficients of the logarithm of the moment generating function,
`ln E e^{tX} = Σ κ_r t^r/r!`; they add for independent sums, and

    κ₂ = σ²,     κ₃ = μ₃,     κ₄ = μ₄ − 3σ⁴.

A Gaussian has all cumulants beyond the second equal to zero. For the
geometric law with mean `μ` the cumulants are

    κ₂ = μ(1 + μ),     κ₃ = κ₂(1 + 2μ),     κ₄ = κ₂(1 + 6μ + 6μ²).

At `μ = 4`: `κ₂ = 20`, `κ₃ = 180`, `κ₄ = 20 × 121 = 2420`, and
`μ₄ = κ₄ + 3κ₂² = 2420 + 1200 = 3620`. With `σ²/μ = 5` the bracket of the
delta-method formula is

    3620 − 400 − 2 · 5 · 180 + 25 · 20 = 1920,     n Var F̂ = 1920/16 = 120,

so the thermal standard error is `√(120/n)`, and the ratio to the coherent
error is `√(120/2) = √60 = 7.746`.

**Example 5.6** (Thermal light: cumulants and replicate experiments). The
program checks `μ₃` and `μ₄` by summing `(k − 4)³ P(k)` and `(k − 4)⁴ P(k)`
over the module's `BoseEinstein(4).pdf`, and then repeats the experiment of
Example 5.5 2000 times (seed 509) to see whether the delta method's
standard errors are the real ones:

```text
--- Example 5.6: Thermal light: cumulants and replicate experiments
Bose-Einstein, mean 4: k2 = 20, k3 = 180, k4 = 2420
  mu3 = k3 = 180 (direct sum over the pmf 180.000000)
  mu4 = k4 + 3 k2^2 = 3620 (direct sum 3620.000000)
2000 experiments of 1000 windows each (seed 509):
  coherent: mean Fano 0.9992, sd 0.0446 (sqrt(2/n) = 0.0447)
  thermal:  mean Fano 4.9920, sd 0.3545 (sqrt(120/n) = 0.3464)
```

The coherent scatter matches within 0.3 %. The thermal scatter is 2 %
above the delta method's value, within the replicates' uncertainty, which
is larger here than for a Gaussian statistic because `F̂` of thermal light
is itself skewed; the program measures that uncertainty from the kurtosis
of the 2000 values. The delta method is a first-order theory, and its
accuracy depends on how small the higher terms are. For a laser at 1000
windows they are negligible; for a heavy-tailed count they are not quite.

#### Exercises

**Exercise 5.4.** How many noise cells make the noise level in decibels
uncertain by 0.1 dB (one standard error)?

<details><summary>Answer</summary>

`4.343/√n = 0.1`, so `n = (43.429)² = 1886.1`, rounded up to 1887 cells.

</details>

**Exercise 5.5.** How many counting windows measure the thermal Fano factor
(`μ = 4`) to ±0.1 at one standard error? How many for a laser?

<details><summary>Answer</summary>

`n = 120/0.1² = 12000` thermal windows; `2/0.1² = 200` coherent windows.

</details>

**Exercise 5.6.** A number state `|8⟩` detected with efficiency ½ gives
Binomial(8, ½) counts: mean 4, variance 2, `F = ½`, sub-Poissonian
([§2.2.3](02-counting-noise.md#223-sub-poissonian-light-and-loss)). Its central moments are `μ₃ = 0` and `μ₄ = 11`. Find
`n Var F̂`, and say how many standard errors below 1 the measured Fano
factor of 1000 windows lies.

<details><summary>Answer</summary>

The bracket is `11 − 4 − 0 + (½)² · 2 = 7.5`, so `n Var F̂ = 7.5/16 = 15/32 =
0.46875` and the standard error at `n = 1000` is 0.0217. `F = ½` lies 23
standard errors below the classical limit 1: sub-Poissonian light is easy to
certify, because its counts fluctuate little. The program confirms the
standard error with 2000 simulated experiments (seed 511).

</details>

## 5.2 Robust Statistics

The mean and the variance use every value at full weight: efficient when
the model is right, defenceless when it is not. A radar's reference window
may contain a second target; a photon counter may log a burst of
afterpulses. This sub chapter measures the damage a few bad values do,
introduces the median and the median absolute deviation, which resist it,
and prices the resistance.

### 5.2.1 The Median and the Breakdown Point

The *median* of a sample is its middle value once sorted: for odd `n` the
value with as many below it as above, for even `n` the average of the two
middle values. The *population median* `m` solves `F(m) = ½`; for the unit
exponential `1 − e^{−m} = ½` gives `m = ln 2 = 0.6931`, below the mean 1
because the long right tail pulls the mean up and not the median.

#### The Breakdown Point

The *breakdown point* of an estimator is the smallest fraction of the data
that, moved arbitrarily far, can carry the estimate arbitrarily far. For the
mean it is `1/n`, tending to 0: one value moved to `10⁶` moves the average
by `10⁶/n`. The median ignores where the values beyond its middle lie. To
drag it away you must move enough values to occupy the middle position
itself, half of them: its breakdown point is ½, the largest possible
(beyond ½ the bad data are the majority).

Judged sports are the familiar picture. A panel of judges scores a dive; if
the score is the average, one bribed judge can buy any result. If it is the
median, the briber must buy half the panel. The radar engineering book,
§9.3.3, uses the same picture for the order-statistic CFAR.

**Example 5.7** (Breakdown: moving cells to `10⁶`). The program sorts the
seed-501 noise sample and replaces its largest `m` values by `10⁶`, a crude
model of `m` strong interferers among 1000 cells:

```text
--- Example 5.7: Breakdown: moving cells to 1e6
 cells moved     mean          median
     0          0.9948         0.7157
     1       1000.9890         0.7157
    10      10000.9446         0.7157
   100     100000.6819         0.7157
   499     499000.1608         0.7157
   500     500000.1601    500000.3567
   501     501000.1594   1000000.0000
```

One cell in a thousand multiplies the mean by a thousand. The median does
not move until 500 cells are corrupted, when a moved value becomes
`x_(501)`, one of its two middle values. Its indifference has a second
side: it does not notice 499 interferers either.

#### The Sampling Distribution of the Median

A robust estimator that is very noisy would be a poor bargain, so we need
its standard error. A counting argument gives it. The sample median `m̂` is
at most `m + t` exactly when at least half of the `n` values are at most
`m + t`. The number of values below `m + t` is binomial, `Bin(n, F(m + t))`,
and for small `t`, `F(m + t) ≈ ½ + f(m)t`, with `f` the density. The
binomial count has mean `n(½ + f(m)t)` and standard deviation close to
`√n/2`, and by the central limit theorem ([§3.2.1](03-limit-theorems.md#321-sums-forget-their-parts)) it is nearly normal.
So

    P(m̂ ≤ m + t) = P(count ≥ n/2) ≈ Φ((n f(m) t)/(√n/2)) = Φ(2√n f(m) t),

which is the distribution function of a normal variable with mean 0 and
standard deviation `1/(2√n f(m))`. Hence

    Var m̂ ≈ 1/(4n f(m)²).

The median is precise where the density is high: many values crowd near
`m`, and a small shift of `m̂` changes the count a lot. For the noise power
`f(ln 2) = ½`, and the standard error is exactly `1/√n`, the same as the
mean's; but the median estimates `ln 2`, not the noise power, and the next
section shows what that costs.

The same counting argument gives every sample quantile: the sample
`p`-quantile has `n Var ≈ p(1 − p)/f(q_p)²` at the population quantile `q_p`
(Exercise 5.9). [§3.4.1](03-limit-theorems.md#341-a-ratio-with-no-mean) met the extreme case, Cauchy data, where the mean
does not exist and the median, with `f(0) = 1/π`, is still consistent with
standard error `π/(2√n)`.

**Example 5.8** (The standard error of the median). The program computes
the median of the seed-501 sample and of each of the 2000 replicates of
seed 502:

```text
--- Example 5.8: The standard error of the median
seed 501 sample: median 0.7157, population median ln 2 = 0.6931
s.e. 1/(2 f(m) sqrt(n)) with f(ln 2) = 1/2: 0.0316
2000 replicates (seed 502): mean of the median 0.6939, sd 0.0309
```

The seed-501 median is 0.71 standard errors high, and the replicate scatter
is 2 % below the asymptotic value, within two standard errors. The
asymptotic formula holds well at `n = 1000`; for the 16-cell windows of a
CFAR the exact small-sample law of [§5.3](#53-order-statistics) replaces it.

#### Exercises

**Exercise 5.7.** Give the finite-sample breakdown points of (a) the mean
of `n` values, (b) the median of 1000, (c) `x_(12)`, the 12th smallest of
16 reference cells, for values moved upward, and (d) the 10 % trimmed mean,
which drops the largest and smallest 10 % before averaging.

<details><summary>Answer</summary>

(a) `1/n`. (b) `500/1000 = ½`, as Example 5.7 shows. (c) Four values can sit
above `x_(12)` without touching it; the fifth moved value becomes `x_(12)`,
so `5/16 = 0.31`. The program checks both cases on a seed-503 window. (d)
About 0.1: once more than 10 % are moved, a moved value survives the
trimming and enters the average.

</details>

**Exercise 5.8.** For Gaussian data, what is the variance of the median
relative to that of the mean (its *efficiency*, defined in the next
section)? For Cauchy data, what is the standard error of the median of 1000
values, and why is there no efficiency to quote?

<details><summary>Answer</summary>

`f(m) = 1/(σ√(2π))`, so `Var m̂ = πσ²/(2n)` against `σ²/n`: an efficiency of
`2/π = 0.637`. For Cauchy data `f(0) = 1/π`, and the standard error is
`π/(2√1000) = 0.0497`; the mean has no finite variance (its average of `n`
is as spread as one value), so there is nothing to compare with.

</details>

**Exercise 5.9.** Repeat the counting argument for the sample
`p`-quantile, and evaluate the standard error of the 0.9-quantile of 1000
noise powers.

<details><summary>Answer</summary>

The count below `q_p + t` has mean `n(p + f t)` and standard deviation
`√(np(1 − p))`, so `n Var q̂_p ≈ p(1 − p)/f(q_p)²`. For `Exp(1)`,
`q_{0.9} = ln 10 = 2.3026` and `f = 0.1`, so `n Var = 0.09/0.01 = 9` and the
standard error is `3/√1000 = 0.0949`. The 2000 replicates of seed 502 give
0.0954. The tail quantiles are noisy because the density there is low.

</details>

### 5.2.2 Robust Scale and the Price of Robustness

The median locates the data robustly. A robust measure of spread, and a
fair comparison between robust and classical estimates of the radar's noise
power, complete the toolkit.

#### The Median Absolute Deviation

The *median absolute deviation* is the median of the distances from the
median:

    MAD = med |Xᵢ − med X|.

It has breakdown point ½, like the median. The module's `mad` returns it
unscaled:

```python
def mad(x) -> float:
    x = np.asarray(x, float)
    return float(np.median(np.abs(x - np.median(x))))
```

To use the MAD as an estimate of a standard deviation it must be scaled by
a *consistency factor* that depends on the distribution. For a Gaussian of
standard deviation `σ`, half the probability lies within `±d` of the median
when `Φ(d/σ) − Φ(−d/σ) = ½`, that is `Φ(d/σ) = ¾`, so the population MAD
is `Φ⁻¹(¾)σ = 0.6745σ` and

    σ ≈ 1.4826 MAD,     1.4826 = 1/Φ⁻¹(¾).

**Example 5.9** (The MAD of Gaussian noise). The in-phase part of the
radar's complex noise is Gaussian with `σ = 1/√2`. The program draws 1000
noise cells with the module's `complex_noise` (seed 507), compares the
sample standard deviation of the in-phase samples with `1.4826 MAD`, and
then replaces ten samples by 30, a spike train from an interfering pulse:

```text
--- Example 5.9: The MAD of Gaussian noise
Gaussian consistency factor 1/Phi^-1(3/4) = 1.4826 (root of Phi(d) - Phi(-d) = 1/2: d = 0.6745)
in-phase samples of 1000 noise cells (seed 507), sigma = 1/sqrt 2 = 0.7071:
  sample sd 0.6923; 1.4826 MAD 0.6955
  with 10 samples replaced by 30: sd 3.0637; 1.4826 MAD 0.6991
```

Clean, both estimates are within their standard errors of 0.7071. With 1 %
of the samples corrupted the standard deviation more than quadruples, while
the scaled MAD moves by 0.5 %. The factor 1.4826 is right only for Gaussian
data, as the next topic shows.

#### The MAD of the Noise Power

For the exponential noise power the median is `ln 2`, and the MAD `d` is
the half-width of the interval around `ln 2` that holds probability ½:

    F(ln 2 + d) − F(ln 2 − d) = e^{−(ln 2 − d)} − e^{−(ln 2 + d)} = ½(e^d − e^{−d}) = sinh d = ½,

valid while `d < ln 2`. So `d = asinh(½) = ln((1 + √5)/2) = 0.4812`: the
logarithm of the golden ratio `φ = (1 + √5)/2` (Exercise 5.10). The MAD of
the noise power is `0.4812 σ²` for noise power `σ²`, and `MAD/0.4812` is a
robust noise-power estimate.

Its standard error follows from the counting argument extended to two
equations. Write the sample distribution function as `F + Δ`, where `Δ(x)`
is the small random error at `x`; the next sub chapter's empirical
distribution function makes this precise, with `Var Δ(x) = F(1 − F)/n`.
The sample median and MAD satisfy `F(m̂) + Δ(m̂) = ½` and
`[F + Δ](m̂ + d̂) − [F + Δ](m̂ − d̂) = ½`. Linearize both about `(m, d)`.
The first gives `δm = −Δ(m)/f(m) = −2Δ(m)`. In the second, the densities at
`m ± d` are `f₊ = ½e^{−d}` and `f₋ = ½e^{d}`, with sum `cosh d` and
difference `−sinh d = −½`, so

    cosh d · δd = −[Δ(m + d) − Δ(m − d) + Δ(m)].

For one observation `X`, the bracket is the indicator of
`m − d < X ≤ m + d` plus the indicator of `X ≤ m`, less their means. The
variance of that sum is `2P(m − d < X ≤ m) = 2(½e^{d} − ½) = e^d − 1 =
φ − 1 = 0.618`, and `cosh² d = 1 + sinh² d = 5/4`. Therefore

    n Var MAD ≈ (e^d − 1)/cosh² d = 2(√5 − 1)/5 = 0.4944.

**Example 5.10** (The MAD of the noise power). The program finds `d` by
root-finding on the defining equation, computes the MAD of the seed-501
sample and of the 2000 replicates, and compares their scatter with the
linearized formula:

```text
--- Example 5.10: The MAD of the noise power
MAD of Exp(1): sinh d = 1/2, d = asinh(1/2) = ln((1 + sqrt 5)/2) = 0.4812
seed 501 sample: MAD 0.4798
asymptotic s.e. sqrt(2(sqrt 5 - 1)/(5n)) = 0.0222; 2000 replicates (seed 502): sd 0.0219
```

The sample MAD is 0.06 standard errors from `asinh(½)`, and the replicate
scatter is 1.7 % below the formula, about one of the replicates' own
standard errors (1.6 %).

#### Efficiency: What Robustness Costs

Three estimates of the noise power are now available: the mean `x̄`, the
median over `ln 2`, and the MAD over `asinh(½)`. All three are consistent
(they tend to the truth as `n` grows). The *relative efficiency* of one
estimator against another is the inverse ratio of their variances: the
ratio of the sample sizes they need for the same precision. Against the mean, with `n Var x̄ = 1`:

    median/ln 2:        n Var = 1/(ln 2)² = 2.081,     efficiency (ln 2)² = 0.480,
    MAD/asinh(½):       n Var = 0.4944/0.4812² = 2.135,  efficiency 0.468.

A robust estimate of the noise power needs about twice the cells for the
same precision. That is an insurance premium: paid every day in clean
noise, it buys immunity from the interferers of Example 5.7. For Gaussian
data the median is cheaper insurance, at efficiency `2/π = 0.637`
(Exercise 5.8). The radar engineering book, §9.3.3, measures the same trade in decibels of CFAR
loss, and [§5.3.3](#533-order-statistic-cfar) derives it.

**Example 5.11** (Three estimates of the noise power). Each estimator on
the seed-501 sample, and its scatter over the 2000 replicates:

```text
--- Example 5.11: Three estimates of the noise power
estimator          on seed 501   replicate sd   theory sd   efficiency
mean                 0.9948       0.0319        0.0316     1.000
median / ln 2        1.0326       0.0446        0.0456     0.480
MAD / asinh(1/2)     0.9971       0.0454        0.0462     0.468
```

The three estimates of 1 differ by up to 0.038, which is about one robust
standard error, and each replicate scatter matches its theory to within
3 %. The two robust estimates are about 1.4 times as scattered as the
mean (theory `1/√0.480 = 1.44`).

#### Exercises

**Exercise 5.10.** Show that the MAD of `Exp(1)` is
`asinh(½) = ln((1 + √5)/2)`, and write the noise-power estimator built from
it.

<details><summary>Answer</summary>

`sinh d = ½` gives `e^d − e^{−d} = 1`, a quadratic in `e^d` with positive
root `e^d = (1 + √5)/2`. So `d = ln((1 + √5)/2) = 0.4812118251`, and
`σ̂² = MAD/0.4812`.

</details>

**Exercise 5.11.** For a symmetric density the two densities at `m ± d`
are equal. Show that then `n Var MAD ≈ 1/(16 f(m + d)²)`, and evaluate the
efficiency of `1.4826 MAD` against the sample standard deviation `s` for
Gaussian data, using `n Var s ≈ σ²/2`.

<details><summary>Answer</summary>

With `f₊ = f₋` the `δm` term drops out, and `2f(m + d) δd = −[Δ(m + d) −
Δ(m − d)]`, whose variance is that of an indicator of probability ½, `¼`
(per observation). So `n Var d̂ = 1/(16 f(m + d)²)`. For `N(0, 1)`,
`d = 0.6745` and `f(d) = 0.3178`, so `n Var(1.4826 MAD) = 1.3605` and the
efficiency is `0.5/1.3605 = 0.3675`. The program confirms 1.3605 with 2000
simulated Gaussian samples (seed 512).

</details>

**Exercise 5.12.** A fraction `ε` of a large window holds interferers far
above the noise. Show that the median of the window tends to
`ln(2(1 − ε)/(1 − 2ε))` in units of the noise power, and evaluate the
error of `median/ln 2` for `ε = 0.1`.

<details><summary>Answer</summary>

The clean fraction `1 − ε` must supply half the window below the median:
`(1 − ε)(1 − e^{−m′}) = ½`, so `e^{−m′} = (1 − 2ε)/(2(1 − ε))`. For
`ε = 0.1`, `m′ = ln 2.25 = 0.8109` and `m′/ln 2 = 1.1699`: 17 % high, or
0.68 dB, where the mean would be ruined.

</details>

## 5.3 Order Statistics

The median is one rank of a sorted sample. This sub chapter treats every
rank at once. Sort the sample, `X_(1) ≤ X_(2) ≤ … ≤ X_(n)`; the `k`-th
entry `X_(k)` is the `k`-th *order statistic*. `X_(1)` is the minimum,
`X_(n)` the maximum. Think of `n` runners in a race: the order statistics
are the finishing times of first place, second place, and so on. For the
radar the runners are reference cells racing in power; for the photon
counter, atoms waiting to emit.

### 5.3.1 The Distribution of the k-th Smallest

Order statistics are dependent and differently distributed, yet one
counting argument gives their law.

#### The Race and Its Finishing Order

`X_(k) ≤ x` exactly when at least `k` of the `n` values are at most `x`.
The number of values at most `x` is `Bin(n, F(x))`, so

    P(X_(k) ≤ x) = Σ_{j=k}^{n} C(n, j) F(x)^j (1 − F(x))^{n−j}.

For the density, `X_(k)` falls in `[x, x + dx]` when one value lands there
(probability `f(x)dx`), `k − 1` below and `n − k` above; the multinomial
coefficient `n!/((k − 1)! 1! (n − k)!)` counts the ways to assign the
roles, so

    f_(k)(x) = n!/((k − 1)!(n − k)!) F(x)^{k−1} (1 − F(x))^{n−k} f(x).

The module's `order_stat_pdf` evaluates it, with the factorials through
`gammaln` to avoid overflow:

```python
def order_stat_pdf(x, k, n, pdf, cdf):
    f, big_f = pdf(x), cdf(x)
    return (math.exp(special.gammaln(n + 1) - special.gammaln(k) - special.gammaln(n - k + 1))
            * big_f ** (k - 1) * (1 - big_f) ** (n - k) * f)
```

**Example 5.12** (Order-statistic densities of 16 noise cells). The
program integrates `order_stat_pdf` for unit exponentials and compares the
mean with `exp_order_stat_mean`
([§5.3.2](#532-rényis-representation)) and the sorted seed-503 windows:

```text
--- Example 5.12: Order-statistic densities of 16 noise cells
  k   integral of f_(k)   E x_(k): quadrature   Renyi sum   Monte Carlo (seed 503)
  1      1.0000000000        0.062500        0.062500    0.0625
  4      1.0000000000        0.277518        0.277518    0.2769
  8      1.0000000000        0.662872        0.662872    0.6608
 12      1.0000000000        1.297396        1.297396    1.2948
 16      1.0000000000        3.380729        3.380729    3.3816
```

The minimum of 16 noise cells averages `1/16`, the maximum 3.38 times the
noise power: the exponential's long tail spreads the top finishers out. The
notebook draws the densities, sharp spikes near zero for the low ranks,
broad and skewed for the high ones.

#### A Distribution-Free Law: Beta

Apply the distribution function to the sample. If `F` is continuous, the
variables `Uᵢ = F(Xᵢ)` are uniform on `[0, 1]`: `P(F(X) ≤ u) = P(X ≤
F⁻¹(u)) = u`. This is the inverse transform of [§4.2.1](04-monte-carlo.md#421-the-inverse-transform) run
backwards. Since `F` is increasing it preserves order, so `F(X_(k)) =
U_(k)`, and the uniform's order statistics have the density above with
`F(u) = u`:

    f_(k)(u) = n!/((k − 1)!(n − k)!) u^{k−1} (1 − u)^{n−k},

the Beta(`k`, `n − k + 1`) density. Its mean is `k/(n + 1)`: the `n` uniform
values cut `[0, 1]` into `n + 1` pieces of equal expected length. The
remarkable part is that `F(X_(k))` has this law *for every continuous `F`*:
ranks know nothing about the shape of the distribution, the root of every
distribution-free method in this chapter.

**Example 5.13** (`F(x_(k))` is Beta(`k`, `n − k + 1`)). The program maps
the 4th and 12th order statistics of the seed-503 windows through
`F(x) = 1 − e^{−x}` and compares with the Beta law:

```text
--- Example 5.13: F(x_(k)) is Beta(k, n - k + 1)
  k   mean of F(x_(k))   k/(n+1)   var of F(x_(k))   Beta variance
  4      0.2349          0.2353      0.00992          0.01000
 12      0.7051          0.7059      0.01159          0.01153
KS test of F(x_(12)) against Beta(12, 5), first 20000 windows: p = 0.25
```

Means and variances agree, and a Kolmogorov–Smirnov test
([§5.4.1](#541-the-empirical-distribution-function)) finds no departure
from Beta(12, 5).

#### The Extremes

The minimum exceeds `x` only if every value does:
`P(X_(1) > x) = (1 − F(x))^n = e^{−nx}` for unit exponentials, so the
minimum is exponential with mean `1/n`. If `n` excited atoms each decay
after an exponential time of mean `τ`, the first photon arrives after an
exponential time of mean `τ/n` (Exercise 5.14).

The maximum is below `x` only if every value is: `P(X_(n) ≤ x) = F(x)^n`,
the radar's false-alarm question. If each of `n` noise cells exceeds the
threshold with probability `p`, at least one does with probability
`1 − (1 − p)^n ≈ np`. For exponentials the mean of the maximum is the
harmonic number `H_n ≈ ln n + 0.5772`: the loudest of a million noise cells
is typically only about 14 times the mean. (The python-audio course,
Chapter 12, uses the minimum of repeated benchmark timings, because
interference only adds time.)

**Example 5.14** (The extremes: first click and loudest cell). The minimum
and maximum of the 2000 replicate samples of 1000 cells (seed 502):

```text
--- Example 5.14: The extremes: first click and loudest cell
minimum of n = 1000 unit exponentials: Exp with mean 1/n = 0.0010; replicates (seed 502) 0.00100
maximum: E = H_1000 = 7.4855 (ln n + 0.5772 = 7.4850); replicates 7.4558
P(max of 1000 cells > ln 1e6) = 1 - (1 - 1e-6)^1000 = 9.995007e-04
```

The seed-501 sample's smallest value, 0.00083, and largest, 5.77, from
Example 5.1 are typical draws from these laws. The maximum has standard
deviation `√(Σ 1/j²) ≈ π/√6 = 1.28` however large `n` is, so 5.77 is 1.3
standard deviations below its mean of 7.49.

#### Exercises

**Exercise 5.13.** Show from the Beta law that `E U_(k) = k/(n + 1)`, and
evaluate it for `k = 12`, `n = 16`. Why is this called a "plotting
position"?

<details><summary>Answer</summary>

`∫ u · u^{k−1}(1 − u)^{n−k} du` is a Beta integral, `B(k + 1, n − k + 1)`;
dividing by `B(k, n − k + 1)` gives `k/(n + 1)`, here `12/17 = 0.7059`. A
plot of the sorted data against `F⁻¹(k/(n + 1))` (a quantile–quantile plot)
should fall on a straight line if `F` is the right shape, because each
`F(X_(k))` scatters about `k/(n + 1)`.

</details>

**Exercise 5.14.** Twenty excited atoms each decay after an exponential
time of mean `τ`. What is the law of the time of the first photon, and the
probability that none arrives before `τ/10`?

<details><summary>Answer</summary>

The minimum of 20 exponentials of rate `1/τ` is exponential with rate
`20/τ`, mean `τ/20`. `P(none before τ/10) = (e^{−1/10})^{20} = e^{−2} =
0.1353`.

</details>

**Exercise 5.15.** A radar scan has `10⁶` noise cells, each with
`P_fa = 10⁻⁶`. What is the expected number of false alarms per scan, and
the probability of at least one?

<details><summary>Answer</summary>

One on average; `1 − (1 − 10⁻⁶)^{10⁶} = 0.6321 ≈ 1 − 1/e`. The `np` rule
fails here because `np` is not small; the count is Poisson(1), as in
[§2.1.2](02-counting-noise.md#212-the-poisson-limit).

</details>

### 5.3.2 Rényi's Representation

For exponential data the order statistics have an exact and simple
structure, due to Rényi (1953). It turns every question about them into a
question about sums of independent exponentials.

#### Memoryless Spacings

The minimum of `n` unit exponentials has mean `1/n`. Condition on it. The
exponential is *memoryless*, `P(X > a + t | X > a) = e^{−t}`, so the excess
of each of the other `n − 1` values over `X_(1)` is again a unit
exponential, independent of the rest, and the next gap is the minimum of
`n − 1` fresh exponentials, with mean `1/(n − 1)`. In the race picture,
after the first runner finishes the race starts afresh for the others, who
have lost nothing by waiting. Writing `E₁, …, E_n` for independent unit
exponentials, the *spacings* are

    X_(k) − X_(k−1) = E_k/(n − k + 1),     X_(0) = 0,

and they are independent. The *normalized spacings* `(n − k + 1)(X_(k) −
X_(k−1))` are independent unit exponentials.

**Example 5.15** (Normalized spacings are independent unit exponentials).
The program computes the normalized spacings of all `10⁵` seed-503 windows:

```text
--- Example 5.15: Normalized spacings are independent unit exponentials
normalized spacings (n - k + 1)(x_(k) - x_(k-1)) of the seed-503 windows:
  k      mean     variance
  1    0.9994    0.9981
  2    1.0034    0.9941
  8    1.0013    1.0011
 12    0.9990    1.0015
 16    1.0003    0.9999
correlation of neighbouring spacings: average -0.0001, largest |r| 0.0056 (s.e. 1/sqrt(1e5) = 0.0032)
KS test of the 12th spacing against Exp(1): p = 0.77
```

Each has mean and variance 1, the neighbours are uncorrelated (the largest
of 15 correlations is 1.8 standard errors), and the 12th passes a test
against `Exp(1)`. The sorted cells are strongly dependent, but their
normalized gaps are not.

#### Means and Variances of Order Statistics

Summing the spacings gives Rényi's representation:

    X_(k) = Σ_{i=1}^{k} E_i/(n − i + 1).

Means and variances of independent terms add, so

    E X_(k) = Σ_{i=0}^{k−1} 1/(n − i),     Var X_(k) = Σ_{i=0}^{k−1} 1/(n − i)²,

and `E X_(k) = H_n − H_{n−k}`, a difference of harmonic numbers. The module's
`exp_order_stat_mean` is the first sum:

```python
def exp_order_stat_mean(k, n) -> float:
    return float(sum(1 / (n - i) for i in range(k)))
```

For large `n` with `k/n → p`, the sum tends to `∫₀^p du/(1 − u) =
−ln(1 − p)`, the population `p`-quantile: the median `k = n/2` tends to
`ln 2` (Exercise 5.18). For 16 cells it is not there yet.

**Example 5.16** (Mean and variance of `x_(12)` of 16). Three routes: the
Rényi sums, quadrature of `order_stat_pdf`, and the seed-503 windows:

```text
--- Example 5.16: Mean and variance of x_(12) of 16
E x_(12) = H_16 - H_4 = 3.380729 - 2.083333 = 1.297396; quadrature 1.297396; Monte Carlo 1.2948
Var x_(12) = sum 1/(16 - i)^2 = 0.160735; quadrature 0.160735; Monte Carlo 0.1610
relative spread sd/mean: x_(12) 0.3090, cell average 1/sqrt(16) = 0.2500
```

The 12th of 16 cells is on average 1.30 times the noise power, and it
fluctuates by 31 % of its mean, against 25 % for the average of the 16
cells. A rank is a noisier estimate of the scale than the average, the
small-window version of the efficiency loss of
[§5.2.2](#522-robust-scale-and-the-price-of-robustness).

#### Exercises

**Exercise 5.16.** Use the Rényi representation to find the exact mean and
variance of the 16-cell sample median `(X_(8) + X_(9))/2` of unit
exponentials. What is its efficiency, after rescaling to be unbiased,
against the mean? Compare the large-`n` value.

<details><summary>Answer</summary>

`X_(9) = X_(8) + E₉/8`, so the median is `X_(8) + E₉/16`. Its mean is
`Σ_{j=9}^{16} 1/j + 1/16 = 0.7254`, and its variance
`Σ_{j=9}^{16} 1/j² + 1/256 = 0.06083`. The unbiased version, median/0.7254,
has variance `0.06083/0.7254²`, so the efficiency against the mean
(`1/16`) is 0.541, better than the large-`n` value `(ln 2)² = 0.480`. The
program checks both moments on the `10⁵` windows.

</details>

**Exercise 5.17.** Find the mean and variance of the maximum of 16 unit
exponentials.

<details><summary>Answer</summary>

`E X_(16) = H_16 = 3.3807`, `Var X_(16) = Σ_{j=1}^{16} 1/j² = 1.5843`. The
seed-503 windows give 3.3816 and 1.5807.

</details>

**Exercise 5.18.** Show that `E X_(k) → −ln(1 − p)` as `n → ∞` with
`k/n = p`. Evaluate for `p = ¾` and compare with `k = 12`, `n = 16`.

<details><summary>Answer</summary>

`Σ_{i=0}^{k−1} 1/(n − i) = (1/n) Σ 1/(1 − i/n)` is a Riemann sum for
`∫₀^p du/(1 − u) = −ln(1 − p)`. For `p = ¾`, `ln 4 = 1.3863`, against
1.2974 for 16 cells; for `n = 1600`, `k = 1200` the sum is 1.3854.

</details>

### 5.3.3 Order-Statistic CFAR

A CFAR (constant false-alarm rate) detector compares the cell under test
`x_CUT` with `α` times a noise estimate from `N` reference cells (the radar
engineering book, §9.2). Cell-averaging CFAR uses the mean; Rohling's (1983) order-statistic CFAR
uses `x_(k)`. CA-CFAR judges a voice against the average loudness of the
room, OS-CFAR against the `k`-th loudest person in it, so a few shouting
neighbours do not drown the speaker.

#### The False-Alarm Probability in One Line

With noise power `σ²` in every cell, `x_CUT` is exponential and
independent of the reference cells, so given `x_(k)` the false-alarm
probability is `P(x_CUT > α x_(k) | x_(k)) = e^{−α x_(k)/σ²}`. Averaging
over `x_(k)` makes it the moment generating function of `x_(k)/σ²` at
`−α`, and Rényi's representation factorizes it, because a sum of
independent terms has a product of generating functions and
`E e^{−s E/m} = m/(m + s)` for a unit exponential `E`:

    P_fa = E e^{−α X_(k)} = Π_{i=0}^{k−1} (N − i)/(N − i + α).

The noise power has cancelled: the false-alarm rate is constant whatever
`σ²` is, which is what CFAR means. For CA-CFAR the same steps with the
Gamma-distributed mean give `P_fa = (1 + α/N)^{−N}` (the radar engineering
book, §9.2.2), so `α = N(P_fa^{−1/N} − 1) = 21.94` for `N = 16` at `10⁻⁶`.

**Example 5.17** (The OS-CFAR multiplier for `k = 12` of 16). `OSCFAR(16,
12).threshold(1e-6)` solves the product formula for `α`. The program
checks it by integrating `e^{−αx}` against `order_stat_pdf`, and by
conditional Monte Carlo: averaging the exact conditional probability
`e^{−α x_(12)}` over the seed-503 windows, which estimates `10⁻⁶` from
`10⁵` windows where counting false alarms could not:

```text
--- Example 5.17: The OS-CFAR multiplier for k = 12 of 16
alpha(P_fa = 1e-6) = 20.9542 = 13.21 dB (CA-CFAR: 21.9420 = 13.41 dB)
  product formula at alpha: 1.000000e-06
  integral of e^(-alpha x) f_(12)(x) dx: 1.000000e-06
  conditional Monte Carlo, mean of e^(-alpha x_(12)) over 1e5 windows: 1.0067e-06 +- 1.1e-07
mean threshold alpha E x_(12) = 27.19; CA-CFAR alpha E mean = 21.94
```

The multiplier matches the radar engineering book, §9.3.3: 20.9542.
It is slightly below CA's, but it multiplies `x_(12)`, which averages 1.30
times the noise; the mean threshold is 27.19 against 21.94, 0.93 dB higher.

#### OS-CFAR as a Test

`OSCFAR` is a `Test` of the module's shared interface: `statistic(data)` is
`x_CUT/x_(k)` for `data = (cut, ref)`, vectorized over the leading axes of
`ref`; `threshold(p_fa)` is `α`; `decide(data, p_fa)` returns one decision
for one window.

```python
class OSCFAR(Test):
    def pfa(self, alpha) -> float:
        return float(np.prod([(self.n - i) / (self.n - i + alpha) for i in range(self.k)]))

    def statistic(self, data):
        cut, ref = data
        return np.asarray(cut, float) / np.sort(np.asarray(ref, float), axis=-1)[..., self.k - 1]

    def threshold(self, p_fa):
        return optimize.brentq(lambda a: math.log(self.pfa(a)) - math.log(p_fa), 1e-9, 1e9, xtol=1e-13)
```

**Example 5.18** (OS-CFAR and CA-CFAR as tests, simulated). Cells under
test of pure noise (seed 510) against the seed-503 windows, at multipliers
small enough for false alarms to be counted, and one window by hand:

```text
--- Example 5.18: OS-CFAR and CA-CFAR as tests, simulated
alpha    OS: formula   simulated     CA: formula   simulated   (1e5 windows, seeds 503, 510)
  2.0     9.8039e-02    9.5690e-02      1.5190e-01    1.4893e-01
  5.0     6.1920e-03    6.2400e-03      1.2895e-02    1.2370e-02
 10.0     1.8845e-04    2.3000e-04      4.2301e-04    4.5000e-04
one window (seed 503, first row): x_(12) = 1.2515; threshold alpha x_(12) = 26.225
  cell under test  20.0: statistic 15.981, decide False
  cell under test  40.0: statistic 31.961, decide True
```

Every simulated rate is within three standard errors of its formula (the
two at `α = 2` are both about 2.5 low because they share the cells under
test). At equal `α`, OS-CFAR false-alarms less: its divisor is larger.

#### One Interferer in the Window

Now put a second target in one reference cell: a Swerling 1 echo of mean
SNR 25 dB, so that cell's power is exponential with mean `1 + 10^{2.5} =
317.2`. The cell average rises by `10^{2.5}/16`. The median and `x_(12)`
move only because the interferer takes a top rank, so that `x_(k)` becomes
nearly the `k`-th of 15 clean cells instead of 16. Their
exact expectations come from `E X = ∫₀^∞ P(X > t) dt`: `X_(k) > t` when
fewer than `k` cells lie below `t`, which is a binomial count over the 15
clean cells, shifted by one when the interferer itself lies below `t`:

    P(X_(k) > t) = (1 − G(t)) P(Bin(15, F(t)) ≤ k − 1) + G(t) P(Bin(15, F(t)) ≤ k − 2),

with `F(t) = 1 − e^{−t}` and `G(t) = 1 − e^{−t/317.2}`.

**Example 5.19** (One 25 dB interferer in a 16-cell window). The exact
expectations, and the seed-503 windows with the first cell scaled by
317.2:

```text
--- Example 5.19: One 25 dB interferer in a 16-cell window
estimator   E[clean]  E[with interferer]  ratio   Monte Carlo (1e5 windows, seed 503)
mean         1.0000       20.7642       20.764   0.9989 / 20.6813
median       0.7254        0.7965        1.098   0.7233 / 0.7946
x_(12)       1.2974        1.4837        1.144   1.2948 / 1.4817
a CA-CFAR threshold (alpha x mean) rises by 13.17 dB
```

One cell in sixteen multiplies the mean by 20.8, which raises a CA-CFAR
threshold by 13.17 dB and masks a target beside the interferer; the median
moves by 10 % and `x_(12)` by 14 %. The robustness is visible in the
ratios; its cost was visible in Example 5.17.

**Example 5.20** (Exact expectations and the strong-interferer limit). As
the interferer grows it sits at the top of the ranking with certainty, and
the order statistics become those of the 15 clean cells:

```text
--- Example 5.20: Exact expectations and the strong-interferer limit
 interferer SNR   E median   E x_(12)
      0 dB       0.7535     1.3570
     10 dB       0.7874     1.4535
     20 dB       0.7957     1.4812
     25 dB       0.7965     1.4837
     30 dB       0.7967     1.4845
     40 dB       0.7968     1.4849
   limit           0.7968     1.4849   (order statistics of the 15 clean cells)
```

Unlike the mean, which grows without bound, the ranks saturate: past about
20 dB the interferer's strength no longer matters, only its presence.

#### Robustness and Its Price

With the interferer in the window, both detectors' false-alarm rates
fall, because their noise estimates rise. For
CA-CFAR the interferer contributes its own generating-function factor,
`P_fa = (1 + α/16)^{−15}(1 + α · 317.2/16)^{−1}`. For OS-CFAR the strong
limit is the product formula over 15 cells, and the exact value is
`1 − α∫e^{−αt} P(X_(12) > t) dt`. The program checks OS-CFAR by
conditional Monte Carlo and CA-CFAR by quadrature; for CA-CFAR the Monte
Carlo error would be as large as the value, set by rare weak-interferer windows
([§4.3.3](04-monte-carlo.md#433-importance-sampling-at-work-and-where-it-fails)):

**Example 5.21** (Robustness and its price, in false alarms).

```text
--- Example 5.21: Robustness and its price, in false alarms
noise-only cell under test, one 25 dB interferer in the 16-cell window, design P_fa = 1e-6:
  OS-CFAR: exact 3.727e-07; strong-interferer limit 3.702e-07 (the 12th of 15 clean cells); conditional Monte Carlo 3.528e-07 +- 6.9e-08
  CA-CFAR: (1 + a/16)^-15 (1 + a(1 + I)/16)^-1 = 5.438e-09; quadrature over the 15 clean cells 5.438e-09
  OS tolerates N - k = 4 interferers; a 5th becomes x_(12)
```

CA-CFAR's false-alarm rate collapses by a factor 184, a sign that its
threshold is far too high and that a real target next to the interferer
would be missed. OS-CFAR's falls by a factor 2.7 and stays usable. The
price is paid in clean noise: a threshold 0.93 dB higher on average
(Example 5.17), which the radar engineering book, §9.3.3, converts into
0.9 dB of extra CFAR loss. A larger `k` costs less in clean noise but
tolerates fewer interferers; `k ≈ 3N/4` is the usual compromise.

#### Exercises

**Exercise 5.19.** For `N = 16` and `P_fa = 10⁻⁶`, find `α` and the mean
threshold `α E x_(k)` for `k = 8` and `k = 14`, and compare with `k = 12`.

<details><summary>Answer</summary>

`k = 8`: `α = 56.624`, mean threshold `56.624 × 0.6629 = 37.53`. `k = 14`:
`α = 13.689`, mean threshold 25.75. Against 27.19 for `k = 12` and 21.94
for CA-CFAR: higher ranks are cheaper in clean noise, but `k = 14`
tolerates only two interferers.

</details>

**Exercise 5.20.** The python-audio course, Chapter 9, keeps a spectrogram
bin when `|X| > 4 × median|X|`. Show that over 16 bins this is an OS-CFAR
with `k = 8`, `α = 16`, and compute its `P_fa`.

<details><summary>Answer</summary>

Squaring is monotonic, so the gate is `|X|² > 16 × x_(8)`, with the lower
middle value as the median. The product formula
gives `1.2236 × 10⁻³`, against `2^{−16} = 1.5259 × 10⁻⁵` for a median over
very many bins: 80 times more (the radar engineering book, Example 9.22).

</details>

**Exercise 5.21.** Two 25 dB interferers enter the window. By how much does
a CA-CFAR threshold rise, and what does `E x_(12)` become in the strong
limit?

<details><summary>Answer</summary>

`10 log₁₀(1 + 2 × 10^{2.5}/16) = 16.08` dB. With both interferers at the
top, `x_(12)` is the 12th of 14 clean cells: `H_14 − H_2 = 1.7516`, 1.35
times its clean value. The program checks it on the seed-503 windows.

</details>

**Exercise 5.22.** OS-CFAR's false-alarm rate does not depend on the noise
power, but it does depend on the noise shape. A fully distribution-free
test declares a detection when the cell under test is the largest of the
17 cells. What is its `P_fa`, and why is it useless as a radar detector?

<details><summary>Answer</summary>

For any continuous i.i.d. law each of the 17 cells is equally likely to be
the largest, so `P_fa = 1/17 = 0.0588` (the program confirms it on the
seed-503 and seed-510 cells). Using only ranks makes it distribution-free,
and also means it can never go below 1/17, let alone reach `10⁻⁶`.

</details>

## 5.4 The Empirical Distribution and Density Estimation

The empirical distribution function keeps the whole sample, as a
staircase that estimates the distribution function with an error band
valid for every continuous law; a kernel density estimate smooths it into
a density. Both describe the bulk well, and both fail somewhere.

### 5.4.1 The Empirical Distribution Function

The *empirical distribution function* (ECDF) of a sample is the fraction of
values at or below `x`:

    F_n(x) = #{i : Xᵢ ≤ x}/n.

It is a staircase that climbs by `1/n` at each data value; the module's
`ecdf` returns the sorted sample and the step heights `i/n`.

#### Counting Below x

At a fixed `x`, each `Xᵢ ≤ x` is a Bernoulli trial with probability
`F(x)`, so `nF_n(x) ~ Bin(n, F(x))`: `F_n(x)` is unbiased with standard
error `√(F(1 − F)/n)`, largest (`1/(2√n)`) at the median. The ECDF is a
poll at every `x`: each data value votes "below" or "above", and the
fraction voting "below" estimates `F(x)`. The Glivenko–Cantelli theorem
strengthens this from each `x` to all at once: `sup_x |F_n(x) − F(x)| → 0`
with probability 1.

**Example 5.22** (The empirical distribution at four points). The
seed-501 ECDF at four points, with the binomial standard errors:

```text
--- Example 5.22: The empirical distribution at four points
   x       F_n(x)    F(x)     binomial s.e. sqrt(F(1-F)/n)
 0.1000   0.0790    0.0952    0.0093
 0.6931   0.4920    0.5000    0.0158
 1.0000   0.6280    0.6321    0.0152
 3.0000   0.9550    0.9502    0.0069
```

The largest miss, at `x = 0.1`, is 1.7 standard errors; none is alarming.
Four points are four separate polls, though. The next two topics ask about
the whole curve.

#### The Kolmogorov–Smirnov Distance

The *Kolmogorov–Smirnov statistic* is the largest vertical distance between
the staircase and a hypothesized continuous `F`:

    D_n = sup_x |F_n(x) − F(x)|.

The supremum is reached at a data value, on one side of a jump or the
other, so `ks_statistic` checks both: `i/n − F(X_(i))` just after the jump
and `F(X_(i)) − (i − 1)/n` just before it. The key fact (Kolmogorov 1933)
is that the null distribution of `D_n` does not depend on `F`: substitute
`Uᵢ = F(Xᵢ)` as in [§5.3.1](#531-the-distribution-of-the-k-th-smallest),
and `D_n` becomes the same statistic for uniform data. One table serves
every continuous law. For discrete data, such as photon counts, the
substitution fails and the test is conservative.

**Example 5.23** (The Kolmogorov–Smirnov distance of the noise sample).

```text
--- Example 5.23: The Kolmogorov-Smirnov distance of the noise sample
D_n = 0.0213; D+ = 0.0112 at x = 2.4859, D- = 0.0213 at x = 0.1453
scipy.stats.kstest: D = 0.0213, p-value 0.75
```

The staircase falls furthest below `Exp(1)` near `x = 0.15`, where
Example 5.22 found `F_n` low. SciPy's `kstest` agrees, and its p-value of
0.75 says that such a distance is common for exponential data.

#### A Band for the Whole Curve

The Dvoretzky–Kiefer–Wolfowitz inequality, with the tight constant of
Massart (1990), bounds the whole curve's error:

    P(sup_x |F_n(x) − F(x)| > ε) ≤ 2 e^{−2nε²}.

Setting the right side to `a` gives a band `F_n ± ε` that contains the true
`F` everywhere with probability at least `1 − a`:

    ε = √(ln(2/a)/(2n)),

the module's `dkw_epsilon(n, level)`. This is Hoeffding's bound ([§3.1.2](03-limit-theorems.md#312-exponential-bounds-and-the-exact-tail))
for a single proportion, now holding for the whole curve at the same price.
It needs no assumption about `F` beyond continuity.

**Example 5.24** (The DKW band and its coverage). The band at `n = 1000`
and 95 %, its exact coverage from SciPy's finite-`n` Kolmogorov
distribution (`kstwo`), and a Monte Carlo check with 2000 samples (seed
505):

```text
--- Example 5.24: The DKW band and its coverage
n = 1000: eps = sqrt(ln(2/0.05)/(2n)) = 0.042947; noise sample D = 0.0213 < eps
coverage of the band: exact (finite-n Kolmogorov) 0.9514, asymptotic 0.9500, Monte Carlo 0.9570 (2000 samples, seed 505)
pointwise 95 % half-width at F = 1/2: 1.96 x 0.5/sqrt(n) = 0.0310
```

The band is conservative by only 0.0014 in coverage. It is 1.39 times wider
than the pointwise interval at the median: that is the cost of a guarantee
for every `x` at once. The bootstrap ([§9.4.1](09-confidence-intervals.md#941-resampling-the-empirical-distribution)) samples from `F_n` itself,
and this band is why that can work.

#### The Bulk and the Tail

Contaminate the background: 1 % of cells carry clutter 10 dB above the
noise, so the power has the mixture law `F_mix(x) = 1 − 0.99e^{−x} −
0.01e^{−x/10}`. The distance from the clean law is
`0.01(e^{−x/10} − e^{−x})`, largest where its derivative vanishes,
`e^{−0.9x} = 0.1`, at `x = ln 10/0.9 = 2.5584`, where it is 0.0070. A
1000-cell band is six times wider than that.

**Example 5.25** (A contaminated background passes the test).

```text
--- Example 5.25: A contaminated background passes the test
background: 99 % noise, 1 % clutter 10 dB up (mean power 10)
sup |F_mix - F_exp| = 0.01 (e^(-x/10) - e^(-x)) at x = ln 10/0.9 = 2.5584: 0.006968
1000 cells (seed 506), 7 of them clutter: KS distance D = 0.0189 < eps = 0.0429; p-value 0.86
```

**Example 5.26** (The tail where the threshold lives). The threshold
`T = ln 10⁶` gives `P_fa = 10⁻⁶` for clean noise. In the mixture,
`P(X > T) = 0.99 × 10⁻⁶ + 0.01e^{−T/10}`:

```text
--- Example 5.26: The tail where the threshold lives
threshold T = ln 1e6 = 13.8155, set for clean noise
P(X > T): clean 1.0000e-06, contaminated 2.5129e-03 = 2513 times the design
cells of the seed-506 sample above T: 3 (expected 2.51)
a 95 % DKW band of half-width 1e-7 needs n = ln 40/(2 x 1e-14) = 1.84e+14 cells
```

The contaminated sample passes the KS test with `p = 0.86`, yet a threshold
set for clean noise false-alarms 2513 times too often. The ECDF measures
probabilities of order `1/√n`; a detection threshold lives at `10⁻⁶`, where
the band would need `10¹⁴` cells. A goodness-of-fit test in the bulk cannot
certify a detection threshold: the tail must be checked where it is used,
with the importance sampling of [§4.3](04-monte-carlo.md#43-importance-sampling) and the detection theory of
[Chapter 8](08-detection.md). [§3.3](03-limit-theorems.md#33-large-deviations-where-the-sum-remembers) drew the same lesson for the central limit theorem:
the bulk forgets the shape of its parts, the tail remembers.

#### Exercises

**Exercise 5.23.** How many samples make the 95 % DKW band 0.01 wide on
each side?

<details><summary>Answer</summary>

`n = ⌈ln 40/(2 × 0.01²)⌉ = 18445`.

</details>

**Exercise 5.24.** Explain why `D_n` has the same distribution for all
continuous `F`, and what goes wrong for Poisson photon counts.

<details><summary>Answer</summary>

`F(Xᵢ)` are uniform and `F` preserves order, so `sup_x |F_n − F|` equals the
same supremum for the uniform sample `F(Xᵢ)`. For a discrete law `F(X)` is
not uniform; its values sit on a lattice, the staircase can only miss `F`
at the lattice points, and the statistic is stochastically smaller, so the
continuous table gives a conservative test.

</details>

**Exercise 5.25.** What fraction `c` of 10 dB clutter would make the
population distance reach the 1000-cell band, `0.042947`?

<details><summary>Answer</summary>

The distance is `c × 0.6968` (the maximum of `e^{−x/10} − e^{−x}`,
`0.9 × 10^{−1/9}`), so `c = 0.0616`: 6 % of the cells, at which point the
tail is ruined many times over.

</details>

**Exercise 5.26.** In the 1 % mixture, what threshold restores
`P_fa = 10⁻⁶`, and how many decibels above `ln 10⁶` is it?

<details><summary>Answer</summary>

The clutter term dominates: `0.01 e^{−T/10} ≈ 10⁻⁶` gives
`T = 10 ln 10⁴ = 92.10` (root-finding on the full mixture agrees), which is
`10 log₁₀(92.10/13.82) = 8.24` dB higher.

</details>

### 5.4.2 Kernel Density Estimates

A density is the derivative of the distribution function, and the
staircase has no useful derivative. A *kernel density estimate* (Rosenblatt
1956; Parzen 1962) places a small bump on each data value and adds them.

#### From Histogram to Kernel

With a kernel `K`, a symmetric probability density, and a bandwidth `h`,

    f̂_h(x) = (1/(nh)) Σ K((x − Xᵢ)/h).

Each data value spreads unit mass over a width of about `h`, like a drop
of ink spreading on paper, so `f̂_h` is itself a probability density. A
histogram does the same with box-shaped bumps tied to a fixed grid; the
kernel estimate is smooth and has no arbitrary bin edges. The module's
`kde` uses the Gaussian kernel `K = φ`:

```python
def kde(x, grid, h) -> np.ndarray:
    u = (np.asarray(grid, float)[:, None] - np.asarray(x, float)[None, :]) / h
    return np.exp(-0.5 * u * u).sum(axis=1) / (len(x) * h * math.sqrt(2 * math.pi))
```

**Example 5.27** (A kernel density estimate integrates to one). 1000
standard normals (seed 508), with Silverman's bandwidth of the next topic:

```text
--- Example 5.27: A kernel density estimate integrates to one
1000 standard normals (seed 508): Silverman h = 0.2653
  integral of the KDE over [-6, 6]: 1.00000000
  KDE at 0: 0.4045; histogram (bin 0.5) at [0, 0.5): 0.3700; phi(0) = 0.3989
```

For Gaussian data the expected estimate at 0 is the `N(0, 1 + h²)` density,
0.3856, and the estimate is 0.9 standard errors above it.

#### Bias, Variance and the Bandwidth

Substituting `x − hu` in the expectation and expanding `f` to second order,

    E f̂_h(x) = ∫ K(u) f(x − hu) du ≈ f(x) + (h²/2) μ₂(K) f″(x),

with `μ₂(K) = ∫u²K = 1` for the Gaussian kernel (the first-order term
vanishes because `K` is symmetric). The variance is that of an average of
`n` bumps of height about `1/h`, `Var f̂_h(x) ≈ f(x)R(K)/(nh)` with `R(K) =
∫K² = 1/(2√π)`. A wide kernel blurs the shape (bias `∝ h²`), a narrow one is
noisy (variance `∝ 1/(nh)`), the same trade as the averaging length of a
smoothing filter. Integrating the squared bias plus variance over `x` and
minimizing over `h` gives

    h* = [R(K) / (μ₂(K)² R(f″) n)]^{1/5}.

The optimum depends on `R(f″) = ∫f″²`, the roughness of the unknown
density. For a Gaussian `f` of standard deviation `σ`, `R(f″) =
3/(8√π σ⁵)`, and `h* = (4/3)^{1/5} σ n^{−1/5} = 1.06 σ n^{−1/5}`:
Silverman's (1986) rule, the module's `silverman_bandwidth` with `σ`
replaced by `s`. It is optimal only for Gaussian data.

**Example 5.28** (The bandwidth: Silverman's rule and the noise power). The
program minimizes the integrated error numerically, then applies the rule
to the noise sample and compares the estimate at `x = 1` with its exact
expectation `e^{h²/2−x} Φ(x/h − h)` (the Gaussian kernel integrated against
`e^{−t}`, `t ≥ 0`):

```text
--- Example 5.28: The bandwidth: Silverman's rule and the noise power
Gaussian reference: R(K) = 1/(2 sqrt pi) = 0.282095, R(phi'') = 3/(8 sqrt pi) = 0.211571
  AMISE optimum h = c sigma n^(-1/5): numerical c = 1.0592, (4/3)^(1/5) = 1.0592
noise sample (seed 501): Silverman h = 1.06 s n^(-1/5) = 0.2511
at x = 1: f = 0.3679, E f_hat = 0.3796 (f(1)(1 + h^2/2) = 0.3795), KDE 0.3938
  s.e. sqrt(f R(K)/(n h)) = 0.0203
```

Inside the support the expectation is 3 % above `f(1)`, as the bias
`h²f″/2` predicts (`f″ = f` here), and the estimate is 0.7 standard errors
above its expectation.

#### The Boundary

The noise power lives on `x ≥ 0`, and a kernel centred near zero spills
part of its mass below zero, where there are no data to balance it. At
`x = 0` the expectation is `e^{h²/2}Q(h)`, with `Q = 1 − Φ`, which tends to
`½` as `h → 0`: the bias is `O(1)`, not `O(h²)`. Reflecting the data about
zero (adding `f̂(−x)` to `f̂(x)`) returns the lost mass, but leaves an `O(h)`
bias because `f′(0) = −1 ≠ 0`: to first order `E 2f̂(0) ≈ 1 − h√(2/π)`
(Exercise 5.28).

**Example 5.29** (The boundary at zero).

```text
--- Example 5.29: The boundary at zero
f(0) = 1; E f_hat(0) = e^(h^2/2) Q(h) = 0.4137 (quadrature 0.4137); KDE 0.3993 +- 0.0179
reflected about 0: 2 f_hat(0) = 0.7986; its expectation 0.8274; 1 - h sqrt(2/pi) = 0.7997
  h = 0.0500: E f_hat(0) = 0.4807, reflected 0.9613
  h = 0.1000: E f_hat(0) = 0.4625, reflected 0.9250
  h = 0.2511: E f_hat(0) = 0.4137, reflected 0.8274
  h = 0.5000: E f_hat(0) = 0.3496, reflected 0.6992
```

At the boundary the estimate is 0.40 for a density of 1, and reflection
recovers only 0.80. No bandwidth fixes it: a narrower kernel moves the
plain estimate only toward ½, and the reflected one toward 1 only linearly
in `h`. For the radar this matters because the density near zero is what a
fit of the noise shape sees first.

#### Exercises

**Exercise 5.27.** Compute the leading bias `h²f″(1)/2` of the noise-power
estimate at `x = 1` and compare it with the exact bias and the standard
error.

<details><summary>Answer</summary>

`f″ = f = e^{−1}`, so `0.2511² × 0.3679/2 = 0.0116`; the exact bias is
`0.3796 − 0.3679 = 0.0117`. The standard error is 0.0203, so at
Silverman's `h` the bias is about half the noise, a reasonable balance.

</details>

**Exercise 5.28.** Derive `E 2f̂_h(0) ≈ f(0) + h f′(0) √(2/π)` for the
reflected estimate, and evaluate it for the noise power.

<details><summary>Answer</summary>

`E 2f̂(0) = 2∫₀^∞ K(t/h) f(t) dt/h ≈ 2∫₀^∞ K(u)(f(0) + hu f′(0)) du = f(0) +
2h f′(0)∫₀^∞ uφ(u) du`, and `∫₀^∞ uφ = 1/√(2π)`. With `f(0) = 1`,
`f′(0) = −1`: `1 − 0.7979h`, 0.7997 at Silverman's `h`.

</details>

**Exercise 5.29.** Ignore the boundary and use `R(f″) = ∫₀^∞ e^{−2x} dx = ½`
for `Exp(1)`. What bandwidth minimizes the integrated error at
`n = 1000`?

<details><summary>Answer</summary>

`h = (0.2821/(0.5 × 1000))^{1/5} = 0.2240`, a little below Silverman's
0.2511: the exponential is rougher than a Gaussian of the same `σ`. Near
the boundary no bandwidth is right (Example 5.29).

</details>

## Further reading

- A. Rényi, *On the theory of order statistics*, Acta Mathematica Academiae Scientiarum Hungaricae, 1953.
- H. Rohling, *Radar CFAR thresholding in clutter and multiple target situations*, IEEE Transactions on Aerospace and Electronic Systems, 1983.
- A. N. Kolmogorov, *Sulla determinazione empirica di una legge di distribuzione*, Giornale dell'Istituto Italiano degli Attuari, 1933.
- A. Dvoretzky, J. Kiefer and J. Wolfowitz, *Asymptotic minimax character of the sample distribution function and of the classical multinomial estimator*, Annals of Mathematical Statistics, 1956.
- P. Massart, *The tight constant in the Dvoretzky–Kiefer–Wolfowitz inequality*, Annals of Probability, 1990.
- M. Rosenblatt, *Remarks on some nonparametric estimates of a density function*, Annals of Mathematical Statistics, 1956.
- E. Parzen, *On estimation of a probability density function and mode*, Annals of Mathematical Statistics, 1962.
- B. W. Silverman, *Density Estimation for Statistics and Data Analysis*, Chapman and Hall, 1986.
- H. A. David and H. N. Nagaraja, *Order Statistics*, 3rd ed., Wiley, 2003.
- P. J. Huber and E. M. Ronchetti, *Robust Statistics*, 2nd ed., Wiley, 2009.
