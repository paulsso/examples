# Chapter 10 — Bayesian Inference

Every chapter so far has treated a parameter as a fixed number that nature
chose and keeps hidden. The data are random, the parameter is not, and every
statement of [Chapters 6](06-maximum-likelihood.md) to [9](09-confidence-intervals.md) is about what the data would do if the
experiment were repeated: an estimator's variance, a test's false-alarm
probability, an interval's coverage. This chapter takes the other road. It
gives the unknown parameter a probability distribution that describes what
we believe about it, and updates that distribution with Bayes' theorem when
data arrive. The result, the *posterior distribution*, answers the question
an experimenter actually asks: given *these* shots, *these* counts, *these*
radar returns, where is the parameter likely to be?

The idea is old (Bayes and Laplace), but it was long limited by
arithmetic: the posterior has a normalizing integral that can rarely be
done by hand. For a few important models, *conjugate priors* turn the
update into addition of counts; for everything else, *Markov chain Monte
Carlo* samples the posterior without computing the integral. The qubit
gives the Beta–binomial pair and the question of what "knowing nothing"
about a quantum state means. The photon counter gives the Gamma–Poisson
pair and the photon statistics of thermal light. The radar receiver gives a
Bayesian reading of the CA-CFAR detector. The Rabi scan gives a posterior
that needs a sampler, and an alias that defeats it.

After the chapter you can write down a posterior for a binomial, Poisson or
exponential model and summarize it by a mean, a median, a mode and a
credible interval; compute a Bayes factor; choose a Jeffreys prior and say
what it is uniform in; explain when a credible interval and a confidence
interval agree and when they do not; and run a Metropolis–Hastings sampler
with honest error bars from `τ_int`, the effective sample size and `R̂`.
Every number is printed and checked by the chapter's program,
`book/examples/ch10.py`, through the course module `statkit.py`; the
notebook `notebooks/ch10-bayesian-inference.ipynb` plots the posteriors,
coverage curves and chain traces described here in words. The likelihood of
[Chapter 6](06-maximum-likelihood.md) and the Fisher information of
[Chapter 7](07-cramer-rao.md) are the raw material, the confidence
intervals of [Chapter 9](09-confidence-intervals.md) the comparison, and
[Chapter 12](12-kalman-sequential.md) turns the sequential update of this
chapter into the Kalman filter.

## 10.1 Bayes' Theorem for Parameters

Bayes' theorem was a rule about events in
[§1.1.2](01-probability-born-rule.md#112-conditioning-independence-and-bayes-theorem).
Here it becomes a rule about parameters, computed by brute force on a grid
and summarized by a few numbers.

### 10.1.1 From Events to Parameters

The step is small in the algebra and large in the interpretation. We take
it first with three candidate values, then with a continuum.

#### The Prior, the Likelihood and the Posterior

[§1.4.3](01-probability-born-rule.md#143-bayes-in-the-radar-what-an-alarm-means)
applied Bayes' theorem to a radar alarm. With a prior probability
`P(T)` that a target is present, a detection probability `p_d = P(alarm | T)`
and a false-alarm probability `p_fa = P(alarm | no T)`, the probability of a
target given an alarm is

    P(T | alarm) = p_d P(T) / (p_d P(T) + p_fa (1 − P(T))),

which `statkit.bayes_posterior(prior, p_d, p_fa)` evaluates. Read it as a
recipe: weigh each hypothesis by how probable it was before (the prior),
multiply by how well it predicted what was seen (the likelihood), and divide
by the total so that the weights sum to one.

The hypotheses can just as well be values of a parameter `θ`. Suppose the
running qubit was prepared by one of three pulses, which tilt its Bloch
vector to the polar angle `θ = π/3`, `π/2` or `2π/3`. By Born's rule a `z`
measurement gives "up" with probability `p_z = cos²(θ/2)`: 0.75, 0.5 or
0.25 (the quantum mechanics book, §8.3.1). A shot is a loaded coin whose
bias is set by geometry. With no reason to prefer a pulse, each gets prior
probability 1/3, and after `k` ups in `n` shots

    P(θ_i | k) = p_iᵏ (1 − p_i)ⁿ⁻ᵏ P(θ_i) / Σ_j p_jᵏ (1 − p_j)ⁿ⁻ᵏ P(θ_j).

The binomial coefficient `C(n, k)`, like any factor that does not depend on
`θ`, cancels: the posterior depends on the data only through the shape of
the likelihood in `θ`.

**Example 10.1** (Three candidate preparations). The program takes the
first ten `z`-basis shots of the running data set (seed 1001), forms the
three likelihoods and the posterior, and checks it two ways: against ten
one-shot updates (each shot's posterior is the next shot's prior), and,
for the pair `π/3` against `π/2` alone, against the event form
`bayes_posterior`:

```text
--- Example 10.1: Three candidate preparations
first 10 z-basis shots (seed 1001): k = 9 up
theta      p_z    prior   likelihood    posterior
pi/3     0.75   0.3333   1.8771e-02   0.950410
pi/2     0.50   0.3333   9.7656e-04   0.049445
2pi/3    0.25   0.3333   2.8610e-06   0.000145
pi/3 against pi/2 alone (bayes_posterior, prior 1/2): 0.950548
```

Nine ups in ten shots make `π/3` the favourite at 95 %. The likelihoods
are small (any particular sequence is improbable), but only their ratios
matter: `π/3` explains the data 19 times better than `π/2` and 6561 times
better than `2π/3`, which is why dropping `2π/3` changes only the fourth
digit.

#### The Posterior Density

In reality `p_z` can be anywhere in `[0, 1]`: the sum becomes an integral
and the probabilities densities. Write `π(θ)` for the **prior density** and
`L(θ; x) = f(x | θ)` for the likelihood of
[§6.3.2](06-maximum-likelihood.md#632-maximum-likelihood) (the probability
or density of the data `x` as a function of `θ`). Then

    π(θ | x) = L(θ; x) π(θ) / m(x),      m(x) = ∫ L(θ; x) π(θ) dθ.

`π(θ | x)` is the **posterior density**. The denominator `m(x)` is the
**marginal likelihood** or **evidence**: the probability of the data
averaged over the prior. It does not depend on `θ`, so
`π(θ | x) ∝ L(θ; x) π(θ)`.

The posterior is the whole answer: the probability that `p_z > ½` is its
mass above ½, a best guess is a summary of it
([§10.1.2](#1012-summaries-of-the-posterior)), an uncertainty is its width.
Think of the prior as a starting bet spread over the possible values, and
the likelihood as the evidence that moves the stakes: values that predicted
the data well gain, the others lose, and the total stake stays one. When
nothing simpler is available, lay a grid over the parameter, evaluate
likelihood × prior at each point, and normalize by the sum; in one or two
dimensions this is often the most reliable method there is.

**Example 10.2** (A grid posterior for `p_z`). With the same ten shots and
a **uniform prior** `π(p) = 1` on `[0, 1]`, the program evaluates
`p⁹(1 − p)` at the midpoints of 2000 cells, normalizes, and reads off the
mean, standard deviation, mode and the mass above ½:

```text
--- Example 10.2: A grid posterior for p_z
uniform prior, k = 9 of 10, grid of 2000 midpoints:
  posterior mean 0.833334  sd 0.103362  mode 0.8998
  closed forms: mean (k + 1)/(n + 2) = 0.833333, mode k/n = 0.9000
  posterior P(p_z > 1/2) = 0.994141
```

With a uniform prior the posterior is proportional to the likelihood, so
its peak (the **mode**) is the maximum-likelihood estimate `k/n = 0.9` of
[Chapter 6](06-maximum-likelihood.md#632-maximum-likelihood). The mean is pulled toward the centre, to `(k + 1)/(n + 2)`,
Laplace's "rule of succession" ([§10.2.1](#1021-the-betabinomial-pair)).
Ten shots locate `p_z` only to about ±0.1, and the probability that the
coin favours "up" is `1 − 12/2048 = 0.994141` (Exercise 10.2 shows where
such fractions come from). "`P(p_z > ½) = 0.994`" is a probability for the
parameter, which the methods of [Chapters 8](08-detection.md) and [9](09-confidence-intervals.md) never give.

#### The Evidence and the Bayes Factor

The marginal likelihood drops out of the posterior, but it scores the
*model*. Let `M₀` say the coin is fair, `p = ½`, and `M₁` say only that `p`
is uniform on `[0, 1]`. Each predicts the data with a probability,

    m(k | M₀) = C(n, k) 2⁻ⁿ,      m(k | M₁) = ∫₀¹ C(n, k) pᵏ(1 − p)ⁿ⁻ᵏ dp = 1/(n + 1),

because `∫₀¹ pᵏ(1 − p)ⁿ⁻ᵏ dp` is the Beta function
`B(k + 1, n − k + 1) = k!(n − k)!/(n + 1)!`: under a uniform prior every
count from 0 to `n` is equally likely. The ratio

    B₀₁ = m(k | M₀) / m(k | M₁)

is the **Bayes factor**; times the prior odds of the models it gives their
posterior odds. One of 20 or 1/20 is conventionally "strong" evidence. It
contains an automatic Ockham's razor: a vague model spreads its predictions
thinly over many outcomes, a sharp model bets everything on a few, and wins
big or loses big accordingly.

**Example 10.3** (Is the `z`-basis coin fair? A Bayes factor). The program
evaluates both marginal likelihoods for the first 10 shots and for all
1000, in base-10 logarithms, and checks `m(k | M₁) = 1/(n + 1)` by
quadrature of the likelihood:

```text
--- Example 10.3: Is the z-basis coin fair? A Bayes factor
  n      k    log10 m(k | p = 1/2)   log10 m(k | uniform)   log10 B01
   10      9                -2.0103                -1.0414     -0.9689
 1000    751               -58.8244                -3.0004    -55.8240
B01 at n = 10: 0.1074
```

After ten shots the evidence against a fair coin is a factor of 9
(`B₀₁ = 0.107`): suggestive, not conclusive. After a thousand it is
`10⁻⁵⁵·⁸`, which means "never". Evidence accumulates linearly in the
logarithm, shot by shot, as the sequential tests of
[§12.4.1](12-kalman-sequential.md#1241-walds-sequential-probability-ratio-test)
exploit.

#### Exercises

**Exercise 10.1.** Repeat Example 10.1 with all 1000 shots (`k = 751`).
Compute the base-10 logarithm of the posterior odds of `π/3` against `π/2`.
What happens to the posterior if the true `p_z` is 0.7, which is not on the
list?

<details><summary>Answer</summary>

With equal priors the odds are the likelihood ratio,
`log₁₀[(0.75/0.5)^751 (0.25/0.5)^249] = 751 log₁₀ 1.5 − 249 log₁₀ 2 = 57.29`.
If the truth is not a candidate, the posterior still concentrates, on the
candidate closest to it in relative entropy (the computational-physics
book, §9.2.1): here `p = 0.75`. A posterior chooses confidently among the
models it was given, whether or not the right one is there.

</details>

**Exercise 10.2.** With a uniform prior, `k = 8` ups in 10 shots give the
posterior `Beta(9, 3)`, density `∝ p⁸(1 − p)²`. Show that
`P(p ≤ x) = P(K ≥ 9)` for `K ~ Binomial(11, x)`, and hence that
`P(p > ½ | k = 8) = 1 − 67/2048`.

<details><summary>Answer</summary>

Imagine 11 independent uniform numbers. The 9th smallest is below `x` if
and only if at least 9 of them are below `x`, which is `P(K ≥ 9)`. The 9th
smallest of 11 uniforms has the density `∝ u⁸(1 − u)²` (the order
statistics of [§5.3.1](05-order-statistics.md#531-the-distribution-of-the-k-th-smallest)), which is `Beta(9, 3)`. At `x = ½`,
`P(K ≥ 9) = (C(11, 9) + C(11, 10) + C(11, 11))/2¹¹ = (55 + 11 + 1)/2048`, so
`P(p > ½) = 1 − 67/2048 = 0.967285`. The same argument gives the
`1 − 12/2048` of Example 10.2.

</details>

**Exercise 10.3.** A `y`-basis run of 1000 shots (seed 1008) gives
`k = 511` ups. Compute the Bayes factor `B₀₁ = m(k | p = ½)/m(k | p ~ U(0, 1))`.
Then use the normal approximation to the binomial to show
`B₀₁ ≈ √(2n/π) e^{−z²/2}` with `z = (k − n/2)/√(n/4)`, and explain why a
sharp hypothesis that is true gains evidence like `√n`.

<details><summary>Answer</summary>

`B₀₁ = (n + 1) C(n, k) 2⁻ⁿ = 19.83`: the data favour `p = ½` about 20 to 1
over the vague alternative. The approximation gives
`C(n, k)2⁻ⁿ ≈ e^{−z²/2}/√(2π n/4)`, so `B₀₁ ≈ (n + 1)·2e^{−z²/2}/√(2πn) ≈
√(2n/π) e^{−z²/2}`; with `z = 0.696` it gives 19.81. When `p = ½` is true,
`z` stays of order one and `B₀₁` grows like `√n`. With `z` held near 2 as
`n` grows, a test rejects at 5 % while `B₀₁` grows in favour of the null:
Lindley's paradox (Lindley 1957).

</details>

### 10.1.2 Summaries of the Posterior

A report needs a number and an error bar. Which ones depends on what the
answer will be used for.

#### Point Estimates as Decisions

A point estimate `a` is a decision, judged by a **loss function**
`ℓ(θ, a)`, the cost of reporting `a` when the truth is `θ`. The Bayesian
choice minimizes the *posterior expected loss* `E[ℓ(θ, a) | x]`:

- **Squared error**, `ℓ = (θ − a)²`. Since
  `E[(θ − a)²] = Var(θ | x) + (E[θ | x] − a)²`, the minimum is at the
  **posterior mean**, and the minimum value is the posterior variance.
- **Absolute error**, `ℓ = |θ − a|`. Its derivative in `a` is
  `P(θ < a) − P(θ > a)`, zero at the **posterior median**.
- **All-or-nothing**, `ℓ = 0` within a tiny distance `ε` of `θ` and 1
  otherwise. Its expected value is one minus the posterior mass near `a`,
  smallest at the **posterior mode**, also called the MAP (maximum a
  posteriori) estimate.

A forecaster fined by the square of her error quotes the average of her
forecast distribution; fined by the absolute error, its median; paid only
for an exact hit, its most probable value. For a symmetric, single-peaked
posterior the three coincide; for a skewed one they do not.

**Example 10.4** (Mean, median and mode of a skewed posterior). After ten
ups in ten shots, the Jeffreys prior of [§10.3.1](#1031-jeffreys-priors)
gives the posterior `Beta(10.5, 0.5)`, whose density `∝ p⁹·⁵(1 − p)^{−½}`
rises without bound toward `p = 1`. The program minimizes both expected
losses numerically, by quadrature over the posterior:

```text
--- Example 10.4: Mean, median and mode of a skewed posterior
k = n = 10 with the Jeffreys prior: posterior Beta(10.5, 0.5)
  mean 0.954545   median 0.978060   mode 1 (the density diverges at p = 1)
  argmin E[(p - a)^2] = 0.954545   argmin E|p - a| = 0.978060
  expected squared loss at the mean 3.615702e-03, at the median 4.168628e-03
```

The mode, 1, says the qubit is certainly up, which no finite number of
shots can justify. The mean, 0.955, is pulled down by the long left tail,
and the median, 0.978, sits between. The minimum expected squared loss is
the posterior variance, `0.0036 = 0.060²`. The mode has a second defect: it
depends on the parametrization, because a density in `θ` and a density in
`p` differ by the Jacobian `|dp/dθ|` and peak at different places.

#### Credible Intervals: Equal-Tailed and Highest Density

A **credible interval** at level `1 − α` is an interval `[l, u]` that holds
posterior probability `1 − α`:

    ∫_l^u π(θ | x) dθ = 1 − α.

The **equal-tailed** choice puts `α/2` of the mass in each tail, so its
ends are posterior quantiles; it is the one `statkit` computes, and it is
unchanged if `θ` is replaced by any increasing function of `θ`. The
**highest-posterior-density** (HPD) interval collects the points of highest
density until it holds `1 − α`: it is the shortest credible interval, and
its ends have equal density. Lower a horizontal line across the graph of
the posterior until the stretch of `θ` where the curve lies above the line
holds 95 % of the mass: that stretch is the HPD region. It is not invariant under
reparametrization, and for a multimodal posterior it can be several pieces
(Exercise 10.5).

**Example 10.5** (Equal-tailed and highest-density intervals). The density
of `Beta(10.5, 0.5)` increases all the way to 1, so its HPD interval is
`[q₀.₀₅, 1]`, with `q₀.₀₅` the 5 % quantile. For the near-Gaussian
`Beta(751.5, 249.5)` of the 1000 shots, the program finds the HPD interval
by root-finding on equal end densities and checks its mass by quadrature:

```text
--- Example 10.5: Equal-tailed and highest-density intervals
Beta(10.5, 0.5): equal-tailed [0.7828, 0.999952] length 0.2171
                 highest density [0.8292, 1] length 0.1708
Beta(751.5, 249.5): equal-tailed [0.72350, 0.77705], highest density [0.72384, 0.77738]
                    lengths 0.053551 and 0.053535
```

The equal-tailed interval of the skewed posterior leaves out the mass
between 0.999952 and 1, where the density is *highest*; the HPD interval
includes it and is a fifth shorter. For the 1000-shot posterior the two
differ in the fourth decimal: for a nearly Gaussian posterior the choice is
immaterial.

#### Exercises

**Exercise 10.4.** For `Beta(a, b)` with `a, b > 1` the mode is
`(a − 1)/(a + b − 2)` and the median is close to `(a − ⅓)/(a + b − ⅔)`.
Evaluate the mode, median and mean of `Beta(751.5, 249.5)`. In which order
do they lie, and why?

<details><summary>Answer</summary>

Mode 0.751251, median 0.750916, mean 0.750749. A Beta law with `a > b` is
skewed to the left (its longer tail points toward 0), so
mean < median < mode. The differences are a few per cent of the posterior
standard deviation 0.0137: irrelevant, unlike Example 10.4.

</details>

**Exercise 10.5.** The prior `Beta(½, ½)` has the U-shaped density
`1/(π√(p(1 − p)))`. Show that its 95 % HPD region is not an interval but
two pieces, one at each end, and find the central 5 % of mass that it
excludes.

<details><summary>Answer</summary>

The density is smallest at `p = ½` and rises toward both ends, so the HPD
region is the complement of the central 5 % of mass, between the quantiles
0.475 and 0.525. The cdf is `(2/π) arcsin √p`, so the quantile
`q` is `sin²(πq/2)`, which gives `[0.4608, 0.5392]`. The HPD region is
`[0, 0.4608] ∪ [0.5392, 1]`, while the equal-tailed interval is the
central `[0.0015, 0.9985]`.

</details>

## 10.2 Conjugate Families

For the models that matter most in this book the posterior has a closed
form, and the update is arithmetic on a pair of numbers: Beta–binomial for
shots, Gamma–Poisson for counts, and a third pair for the radar receiver's
noise power.

### 10.2.1 The Beta–Binomial Pair

A family of priors is **conjugate** to a likelihood if the posterior stays
in the family: a family closed under updating. The prototype is the Beta
family for a probability.

#### Pseudo-Counts

The **Beta distribution** `Beta(a, b)` has the density

    π(p) = p^{a−1} (1 − p)^{b−1} / B(a, b),     0 ≤ p ≤ 1,  a, b > 0,

with `B(a, b) = Γ(a)Γ(b)/Γ(a + b)` the Beta function that normalizes it.
Its mean is `a/(a + b)` and its variance `ab/((a + b)²(a + b + 1))`. `a = b = 1`
is the uniform density, `a = b = ½` the U-shaped Jeffreys prior of
[§10.3.1](#1031-jeffreys-priors). In the module it is `statkit.Beta(a, b)`,
a `Distribution` with `pdf`, `cdf`, `ppf` (the quantile), `mean` and `var`.

Multiply a `Beta(a, b)` prior by the binomial likelihood of `k` ups in `n`
shots:

    pᵏ(1 − p)ⁿ⁻ᵏ · p^{a−1}(1 − p)^{b−1} = p^{a+k−1} (1 − p)^{b+n−k−1}.

The product is again a Beta kernel, so without computing any integral,

    Beta(a, b)  →  Beta(a + k, b + n − k),      E[p | k] = (a + k)/(a + b + n).

The prior's parameters behave like counts, `a` "ups" and `b` "downs" seen
before the experiment. They are **pseudo-counts**, and the update adds the
real counts to them. `JeffreysInterval()` gives the equal-tailed credible
interval of the posterior that starts from `a = b = ½`, and the update
itself is one line:

```python
def beta_binomial_update(a, b, k, n) -> tuple[float, float]:
    """Beta(a, b) prior, k successes in n Bernoulli trials -> Beta(a + k, b + n − k)."""
    return a + k, b + n - k
```

The uniform prior gives the mean `(k + 1)/(n + 2)` of Example 10.2,
Laplace's rule of succession: after the sun has risen `n` days in a row,
the probability that it rises tomorrow is `(n + 1)/(n + 2)`, never 1.

**Example 10.6** (The running qubit: 1000 shots). The 1000 `z`-basis shots
of the running qubit (`p_z = 0.75`, seed 1001) are updated from the
Jeffreys prior `Beta(½, ½)`, and the result is checked against a
quadrature of likelihood × prior that never uses the Beta formulas:

```text
--- Example 10.6: The running qubit: 1000 shots
k = 751 up of n = 1000; Jeffreys prior Beta(1/2, 1/2) -> Beta(751.5, 249.5)
posterior mean 0.750749, sd 0.013666, 95 % credible interval [0.7235, 0.7771]
quadrature of likelihood x prior: mean 0.750749, sd 0.013666, mass below 0.7235: 0.0250
```

The posterior mean is `(751 + ½)/(1000 + 1)`, and the credible interval
contains the true 0.75. The quadrature agrees to ten digits: the arithmetic
of pseudo-counts is exact. The width, 0.0137, is the `√(p(1 − p)/n)` of
[Chapter 6](06-maximum-likelihood.md#632-maximum-likelihood) in a new role: there the spread of an estimator over repeated
experiments, here the spread of belief about `p` given this experiment.

#### Updating Shot by Shot

Because the update adds counts, it does not matter whether they arrive at
once or one at a time, nor in which order. In general, for independent data
`x₁, x₂`,

    π(θ | x₁, x₂) ∝ f(x₂ | θ) f(x₁ | θ) π(θ) ∝ f(x₂ | θ) π(θ | x₁),

so yesterday's posterior is today's prior. Bayesian inference is sequential
by construction;
[§12.1.1](12-kalman-sequential.md#1211-yesterdays-posterior-is-todays-prior)
builds the Kalman filter on this property, with a Gaussian in place of the
Beta.

**Example 10.7** (One shot at a time). The program starts from the Jeffreys
density on a grid of 20,000 midpoints and multiplies by `p` or `1 − p` after
each shot, renormalizing as it goes, and compares with the conjugate
posterior after 10, 100 and 1000 shots:

```text
--- Example 10.7: One shot at a time
  n     k    posterior            mean      sd        95 % credible interval
  10     9   Beta(   9.5,    1.5)   0.8636   0.0991   [0.6187, 0.9890]
 100    80   Beta(  80.5,   20.5)   0.7970   0.0398   [0.7137, 0.8692]
1000   751   Beta( 751.5,  249.5)   0.7507   0.0137   [0.7235, 0.7771]
grid after 1000 one-shot updates: mean 0.7507492507; conjugate (k + 1/2)/(n + 1) = 0.7507492507
```

After ten shots the posterior is broad, `[0.62, 0.99]`. It narrows by a
factor of 2.5 by 100 shots and by about three more by 1000, as `1/√n`
requires. The grid, which knows nothing about Beta functions, reaches the
conjugate mean to ten digits after a thousand separate multiplications.

#### When the Data Outweigh the Prior

The posterior mean can be rearranged into a weighted average of the prior
mean `a/(a + b)` and the observed fraction `k/n`:

    E[p | k] = (a + k)/(a + b + n) = w · a/(a + b) + (1 − w) · k/n,     w = (a + b)/(a + b + n).

The prior's weight `w` is its share of the total count. A prior worth one
pseudo-shot (Jeffreys) is outweighed after a few real shots; one worth 100
needs a hundred real shots to be matched. "The data swamp the prior" once
`n ≫ a + b`, not before. It is an opinion poll that begins with some
interviews already in the notebook: one old interview is soon overwritten,
a hundred are only nudged.

**Example 10.8** (Three priors, three sample sizes). Three analysts start
from different priors: uniform `Beta(1, 1)`, Jeffreys `Beta(½, ½)`, and a
confident `Beta(50, 50)`, which says "I am quite sure the qubit is near the
equator". The program updates each with the first 10, 100 and 1000 shots
and checks each posterior mean against the weighted average:

```text
--- Example 10.8: Three priors, three sample sizes
prior                      n = 10    n = 100   n = 1000   prior weight at n = 10, 100, 1000
uniform Beta(1, 1)        0.8333    0.7941    0.7505     0.1667  0.0196  0.0020
Jeffreys Beta(1/2, 1/2)   0.8636    0.7970    0.7507     0.0909  0.0099  0.0010
confident Beta(50, 50)    0.5364    0.6500    0.7282     0.9091  0.5000  0.0909
k/n (the MLE)             0.9000    0.8000    0.7510
spread of the three posterior means: 0.3273, 0.1470, 0.0226
```

At ten shots the confident analyst still says 0.54 while the data say 0.9;
at a hundred her prior still holds half the weight; at a thousand the three
means agree to 0.02, and the two weak priors to `3 × 10⁻⁴`. A strong prior
is not wrong in itself (had the qubit been near the equator, it would have
helped), but when mistaken it is information the data must overcome.

#### Exercises

**Exercise 10.6.** For `k = 0` ups in `n = 5` shots, find the posterior
mean under the uniform and the Jeffreys priors. Which gives the larger
estimate, and why does the difference matter for a rare event?

<details><summary>Answer</summary>

Uniform: `(0 + 1)/(5 + 2) = 1/7 = 0.1429`. Jeffreys: `(0 + ½)/(5 + 1) = 1/12 =
0.0833`. The uniform prior holds a whole pseudo-"up", Jeffreys only half
of one. For rare events (false alarms, dark counts) the pseudo-counts can
outnumber the real ones, and the prior decides the result (Exercise 10.14).

</details>

**Exercise 10.7.** For the confident prior `Beta(50, 50)`, at what `n` does
the data's weight `1 − w` equal the prior's? Give the general answer for
`Beta(a, b)`.

<details><summary>Answer</summary>

`w = (a + b)/(a + b + n) = ½` at `n = a + b`: here `n = 100`, as in the
middle column of Example 10.8. A prior is worth exactly as many
observations as its pseudo-counts add up to.

</details>

### 10.2.2 The Gamma–Poisson Pair

The photon counter counts clicks in fixed windows. Coherent light gives
Poisson counts ([§2.2.1](02-counting-noise.md#221-coherent-light-and-the-fano-factor)) with an unknown mean `λ` per window, whose
conjugate prior is the Gamma family.

#### Photon Counts

The **Gamma distribution** with shape `α` and rate `β` has the density

    π(λ) = β^α λ^{α−1} e^{−βλ} / Γ(α),     λ > 0,

with mean `α/β` and variance `α/β²`. For counts `x₁, …, x_n` from a Poisson
law of mean `λ`, the likelihood is
`Π λ^{x_i} e^{−λ}/x_i! ∝ λ^S e^{−nλ}`, where `S = Σx_i` is the total count.
Multiplying,

    λ^S e^{−nλ} · λ^{α−1} e^{−βλ} = λ^{α+S−1} e^{−(β+n)λ},

again a Gamma kernel, so

    Gamma(α, β)  →  Gamma(α + S, β + n).

The shape collects counts and the rate collects windows: the prior is worth
`β` windows that together saw `α` photons (Exercise 10.8). Only `S` and `n`
enter; `S` is a *sufficient statistic*
([§6.2.1](06-maximum-likelihood.md#621-sufficient-statistics)). The module's `gamma_poisson_update(alpha, beta, counts)` returns
`(α + S, β + n)`. Note the convention: `statkit.Gamma(shape, scale)` takes a
*scale*, the reciprocal of the rate, so the posterior is
`statkit.Gamma(α + S, 1/(β + n))`. Mixing up rate and scale raises no
error; it just centres the posterior in the wrong place.

**Example 10.9** (Photon counts and the Gamma posterior). Fifty windows of
coherent light with mean 4.0 photons per window (seed 1002) are updated
from the Jeffreys prior for a Poisson mean, `λ^{−½}`, which is the improper
`Gamma(½, 0)` of [§10.3.1](#1031-jeffreys-priors). The program checks the
mean and the lower limit by quadrature of likelihood × prior:

```text
--- Example 10.9: Photon counts and the Gamma posterior
seed 1002: S = 184 counts in n = 50 windows
Jeffreys prior Gamma(1/2, rate 0) -> Gamma(184.5, rate 50) = statkit.Gamma(184.5, scale 1/50)
posterior mean 3.6900, sd 0.2717, 95 % interval [3.1767, 4.2411]
```

The posterior mean `(S + ½)/n = 3.69` lies about one posterior standard
deviation below the true 4.0, an ordinary fluctuation, and the interval
contains the truth. The width `√(S + ½)/n ≈ √(λ/n)` is the familiar Poisson
error, now as a statement of belief.

#### The Posterior Predictive

What will the *next* window count? With `λ` known, `Poisson(λ)`. It is not
known, so the honest prediction averages over the posterior:

    p(x_new | data) = ∫ Poisson(x_new; λ) π(λ | data) dλ.

This is the **posterior predictive distribution**. For a Gamma posterior
`Gamma(α′, β′)` the integral can be done:

    ∫ λˣ e^{−λ}/x! · β′^{α′} λ^{α′−1} e^{−β′λ}/Γ(α′) dλ
      = Γ(α′ + x)/(x! Γ(α′)) · (β′/(β′ + 1))^{α′} · (1/(β′ + 1))ˣ,

which is the **negative binomial** law with parameters `α′` and
`q = β′/(β′ + 1)`. Its mean is the posterior mean `α′/β′`, and its variance
follows from the law of total variance:

    Var(x_new) = E[Var(x_new | λ)] + Var(E[x_new | λ]) = E[λ] + Var[λ].

The Poisson noise of the next window and our uncertainty about `λ` add. A
plug-in prediction, `Poisson(λ̂)`, forgets the second and is overconfident,
most visibly in the tails.

**Example 10.10** (The predictive law of the next window). The program
compares the negative binomial with the plug-in `Poisson(3.69)` and the
observed fractions, and checks it against a numerical integral of the
mixture at every count from 0 to 15:

```text
--- Example 10.10: The predictive law of the next window
count   predictive NegBin   Poisson(3.69)   observed fraction
    0             0.02590         0.02497                0.04
    2             0.17039         0.17001                0.20
    4             0.19090         0.19291                0.16
    6             0.08739         0.08755                0.06
    8             0.02189         0.02129                0.02
   10             0.00348         0.00322                0.00
predictive mean 3.6900, variance 3.7638 = Poisson 3.6900 + posterior 0.0738
P(next count >= 10): predictive 5.233e-03, plug-in Poisson 4.760e-03, ratio 1.10
```

With 50 windows `Var[λ] = 0.0738` is small against 3.69, and the predictive
variance is only 2 % larger than the plug-in's, but a count of 10 or more is
10 % more probable. With five windows the posterior variance would be ten
times larger. A radar threshold set from an estimated noise level meets the
same effect ([§10.2.3](#1023-conjugate-priors-for-radar-noise)).

#### Thermal Light as a Poisson Mixture

The same mixture has a physical meaning. The field of a thermal source is a
sum of many random phasors, so its amplitude is circular Gaussian and its
intensity exponential, as the power of radar noise is (the radar
engineering book, §4.2.1). Given the intensity the counts are Poisson, and
averaging over an exponential intensity of mean `μ` is the Gamma mixture
with shape 1:

    ∫₀^∞ λⁿ e^{−λ}/n! · e^{−λ/μ}/μ dλ = μⁿ/(1 + μ)ⁿ⁺¹,

the geometric **Bose–Einstein** law of one thermal mode (Mandel 1959), the
distribution of quanta of Planck's oscillator (the quantum mechanics book,
§1.1.2). Its variance `μ + μ²` is the bunching of
[§2.2.2](02-counting-noise.md#222-thermal-light). The extra `μ²`
is the "uncertainty about `λ`" term of the predictive law, except that here
the intensity really varies from window to window.

**Example 10.11** (Thermal light as a Poisson mixture). The program
integrates the mixture numerically for `μ = 4` and compares it with
`statkit.BoseEinstein(4)` at every `n` from 0 to 30:

```text
--- Example 10.11: Thermal light as a Poisson mixture
n    mixture integral   Bose-Einstein 4^n/5^(n+1)
 0   0.2000000000       0.2000000000
 1   0.1600000000       0.1600000000
 4   0.0819200000       0.0819200000
10   0.0214748365       0.0214748365
20   0.0023058430       0.0023058430
mean 4.0, variance 20.0 = mu + mu^2; coherent light of the same mean: variance 4.0
```

The variance, 20, is five times that of coherent light. "A Poisson rate
that is uncertain" and "a Poisson rate that fluctuates" give the same count
law; but more windows shrink a posterior, and they do not calm a thermal
source.

#### Exercises

**Exercise 10.8.** Show that the Gamma–Poisson posterior mean is
`w·α/β + (1 − w)·S/n` with `w = β/(β + n)`, and interpret `β` as a number of
prior counting windows. Evaluate it for a prior `Gamma(8, rate 2)` ("two
earlier windows saw 8 photons") and the 50 windows of Example 10.9.

<details><summary>Answer</summary>

`(α + S)/(β + n) = [β·(α/β) + n·(S/n)]/(β + n)`. The prior weighs as much as
`β` windows that together counted `α` photons. With `Gamma(8, 2)` the
posterior is `Gamma(192, rate 52)` with mean
`3.6923 = 0.0385 × 4 + 0.9615 × 3.68`: two prior windows against fifty real
ones.

</details>

**Exercise 10.9.** Find the predictive law of the count in a window *twice*
as long, given the posterior `Gamma(184.5, rate 50)`. Give its mean and
variance.

<details><summary>Answer</summary>

Given `λ`, the count is `Poisson(2λ)`. Mixing over the posterior gives a
negative binomial with shape `α′ = 184.5` and `q = β′/(β′ + 2)`. Its mean is
`2E[λ] = 7.38` and its variance `2E[λ] + 4Var[λ] = 7.6752`: the parameter
term grows as the square of the window length, the Poisson term linearly.

</details>

### 10.2.3 Conjugate Priors for Radar Noise

A radar detector needs the noise power to set its threshold, and the noise
power drifts with temperature, gain and interference. CA-CFAR estimates it
from reference cells around the cell under test
([§8.3.2](08-detection.md#832-ca-cfar-as-the-glrt); the radar
engineering book, §9.2.2). The Bayesian treatment reaches the same detector
by a different road.

#### The Noise Power of Reference Cells

In the book's convention the noise is circular complex Gaussian with total
power `μ` (`μ/2` per quadrature), so the power `x = |z|²` of each cell is
exponential with mean `μ`. For `N` reference cells with total power
`S = Σx_i`, the likelihood is `μ^{−N} e^{−S/μ}`. Take the prior
`π(μ) ∝ 1/μ`, uniform in `ln μ`, that is, in decibels: the noise is as
likely to be between 1 and 2 units as between 10 and 20, the right
ignorance for a *scale*. It is Jeffreys's prior for the exponential mean
(Exercise 10.12). The posterior is

    π(μ | S) ∝ μ^{−N−1} e^{−S/μ}.

In the rate `1/μ` this is `Gamma(N, rate S)`; in `μ` it is an
**inverse-Gamma** law, with mean `S/(N − 1)` and quantiles `S/G_{1−q}`,
where `G_q` are the quantiles of `Gamma(N, 1)`. The frequentist analysis of
[§9.1.2](09-confidence-intervals.md#912-pivots) uses the pivot `2S/μ ~ χ²(2N)`, and since `χ²(2N)/2` is
`Gamma(N, 1)`, the exact confidence interval
(`statkit.ExponentialMeanInterval`) is *the same interval*.

**Example 10.12** (The noise power of 16 reference cells). Sixteen cells of
unit-power noise (`statkit.complex_noise`, seed 1010); the credible interval
is checked by quadrature of likelihood × `1/μ`:

```text
--- Example 10.12: The noise power of 16 reference cells
seed 1010: sum of 16 noise powers S = 19.3826, sample mean 1.2114 (true 1)
Jeffreys prior 1/mu -> 1/mu ~ Gamma(16, rate S): posterior mean of mu S/(N - 1) = 1.2922
95 % credible interval for mu [0.7834, 2.1194]
exact confidence interval (2S/mu ~ chi2(32), ExponentialMeanInterval) [0.7834, 2.1194]
```

The sample mean, 1.21, is an ordinary 0.85σ fluctuation; the posterior
mean `S/15` is larger, pulled up by the long right tail. The two intervals
agree to every digit, for any `S`: with the prior `1/μ`, credibility and
coverage are both statements about the same pivot `S/μ`. The two schools
differ in language here, not in numbers.

#### The Predictive Tail Is the CA-CFAR False-Alarm Rate

The detector asks a predictive question: given the reference cells, how
probable is it that a noise-only cell under test exceeds `t`? Average the
tail `e^{−t/μ}` over the posterior, with `u = 1/μ ~ Gamma(N, rate S)`:

    P(x > t | S) = ∫ e^{−tu} Sᴺ u^{N−1} e^{−Su}/Γ(N) du = (S/(S + t))ᴺ = (1 + t/S)^{−N}.

Set the threshold at a multiple of the average reference power,
`t = α·S/N`, as CA-CFAR does. Then

    P(x > α S/N | S) = (1 + α/N)^{−N},

independent of `S`: exactly the CA-CFAR false-alarm probability, which the
radar engineering book, §9.2.2 derives by averaging over the *reference
cells* at fixed `μ`. The frequentist averages over data at a fixed
parameter, the Bayesian over the parameter at fixed data, and with the
scale-invariant prior they agree; `α = N(P_fa^{−1/N} − 1)`
(`statkit.ca_cfar_alpha`) serves both.

**Example 10.13** (The predictive tail is the CA-CFAR false-alarm rate).
The program integrates the predictive tail over the posterior of
Example 10.12 at the multiplier for `P_fa = 10⁻⁶` (and for three other
values of `S`), and runs `statkit.CACFAR(16)` on 400,000 noise-only windows
(seed 1011) at `P_fa = 10⁻²`, where Monte Carlo is precise:

```text
--- Example 10.13: The predictive tail is the CA-CFAR false-alarm rate
alpha = ca_cfar_alpha(16, 1e-6) = 21.9420; threshold alpha S/N = 26.5808
predictive P(cell under test > threshold | S) = 1.000000e-06   (1 + alpha/N)^-N = 1.000000e-06
CA-CFAR at P_fa = 1e-2 over 400000 noise-only windows (seed 1011): false-alarm rate 0.01012 +- 0.00016
```

The predictive tail is `10⁻⁶` to eight digits, also for `S = 8`, 16 and 40,
and the Monte Carlo rate matches its design 0.01. The predictive view
explains *why* CA-CFAR needs `α = 21.94` rather than the `ln 10⁶ = 13.8` of
a detector that knows `μ`: the predictive tail is heavier, as the negative
binomial is wider than the Poisson. The ratio of the thresholds, 2.0 dB, is
the source of the CFAR loss, the price of not knowing the noise.

#### Exercises

**Exercise 10.10.** For `N = 8` reference cells and `P_fa = 10⁻⁴`, compute
the CA-CFAR multiplier and verify that the predictive tail is `10⁻⁴`.
Compare with the threshold `ln 10⁴` of a detector that knows the noise power.

<details><summary>Answer</summary>

`α = 8(10^{4/8} − 1) = 17.2982`, and `(1 + α/8)^{−8} = 10⁻⁴`. A detector with
known `μ = 1` would use `t = ln 10⁴ = 9.2103`. With only 8 cells the
uncertain noise costs a factor `17.30/9.21`, 2.7 dB of threshold.

</details>

**Exercise 10.11.** Show directly that the predictive tail
`(1 + t/S)^{−N}` tends to `e^{−t/μ}` when `N → ∞` with `S/N → μ`. What does
this say about the CFAR loss as the number of reference cells grows?

<details><summary>Answer</summary>

`N ln(1 + t/S) = N(t/S − t²/(2S²) + …) → t/μ`, since `N/S → 1/μ` and
`N/S² → 0`. The posterior collapses on the true `μ`, the predictive law
becomes the exponential, and `α → ln(1/P_fa)`: the CFAR loss vanishes,
slowly, as more cells are averaged.

</details>

## 10.3 Priors and What They Mean

The prior is what critics of Bayesian inference attack first. What can an
"uninformative" prior mean, and how do its credible intervals compare with
the confidence intervals of [Chapter 9](09-confidence-intervals.md)?

### 10.3.1 Jeffreys Priors

"I know nothing about `p`, so I take it uniform" sounds harmless. But
ignorance about `p` is also ignorance about `√p` and about the Bloch angle
`θ`, and a density cannot be uniform in all of them.

#### Uniform in What?

A density changes by the Jacobian: if `p = g(θ)`, then
`π_θ(θ) = π_p(g(θ)) |dp/dθ|`. For a qubit measured along `z`,
`p = cos²(θ/2)` and `dp/dθ = −½ sin θ`, so a uniform prior on `p` is the
density `½ sin θ` in the Bloch angle: the *rotation-invariant* (Haar)
measure, which spreads Bloch vectors evenly over the sphere, since the band
between `θ` and `θ + dθ` has area `2π sin θ dθ`. A uniform prior on `θ`
instead gives the small polar caps as much mass as the wide equatorial
bands, so in `p` it piles up near 0 and 1. Both describe "a random qubit",
as an equal-area map and an equal-angle map both describe the globe, and
they disagree.

**Example 10.14** (Uniform in what?). The prior probability of three events
in `p`, the last column by mapping each event to angles with
`θ = 2 arccos √p`:

```text
--- Example 10.14: Uniform in what?
event            uniform in p   Jeffreys Beta(1/2,1/2)   uniform theta on [0, pi]
p > 0.9                0.1000                   0.2048                     0.2048
p < 0.1                0.1000                   0.2048                     0.2048
0.4 < p < 0.6          0.2000                   0.1282                     0.1282
```

The last two columns agree exactly: a uniform Bloch angle *is* the
`Beta(½, ½)` law in `p`. It gives twice the uniform prior's probability to
`p > 0.9` and a third less to the band around ½: the two "ignorant" priors
make different bets.

#### Invariance from the Fisher Information

Jeffreys (1946) asked for a rule that gives the same answer in every
parametrization, and built it from the Fisher information
`I(θ) = E[(∂ log f/∂θ)²]` of [§7.1.1](07-cramer-rao.md#711-the-score-and-its-variance), the sharpness with which one
observation distinguishes `θ` from its neighbours:

    π_J(θ) ∝ √I(θ).

Under a change of variable `p = g(θ)` the score `∂ log f/∂θ` picks up a
factor `dp/dθ`, so `I_θ(θ) = I_p(p) (dp/dθ)²`, and therefore
`√I_θ dθ = √I_p dp`: the rule commutes with reparametrization. It spreads
the prior evenly in units of *distinguishability*, equal mass on intervals
the experiment resolves equally well.

For one Bernoulli shot, `log f = x ln p + (1 − x) ln(1 − p)`, the score is
`x/p − (1 − x)/(1 − p)`, and `I(p) = 1/(p(1 − p))`. Jeffreys's prior is
`Beta(½, ½)`. In the Bloch angle, `I(θ) = I(p)(dp/dθ)² =
(¼ sin² θ)/(cos²(θ/2) sin²(θ/2)) = 1`, as the Born-angle estimator of
[§7.1.2](07-cramer-rao.md#712-adding-and-transforming-information) found: the Jeffreys prior for a qubit is uniform in the angle,
the variable in which a `z` measurement is equally informative everywhere.

**Example 10.15** (The Bloch sphere's two natural priors). The program tests
`cos²(θ/2)` of 100,000 uniform angles (seed 1005) against `Beta(½, ½)`
with the Kolmogorov–Smirnov distance of
[§5.4.1](05-order-statistics.md#541-the-empirical-distribution-function), and `(1 + z)/2` of
100,000 Bloch vectors uniform on the sphere (seed 1012) against the
uniform law:

```text
--- Example 10.15: The Bloch sphere's two natural priors
theta uniform on [0, pi] (seed 1005): KS distance of cos^2(theta/2) to Beta(1/2, 1/2) 0.00123
Bloch vectors uniform on the sphere (seed 1012): KS distance of (1 + z)/2 to Uniform(0, 1) 0.00209
99 % critical value for 100000 draws: 0.00515
for contrast, sphere-uniform p against Beta(1/2, 1/2): KS distance 0.1067
exact largest gap between the two cdfs: 0.1053
```

Both distances are well below the 99 % critical value, and the two laws
differ by 0.105 in their distribution functions. For one axis measured on
one qubit, Jeffreys is the natural "no information" prior; for a qubit whose
every direction is equally likely, the Haar measure is.

#### Improper Priors and the Poisson Mean

For a Poisson count `log f = x ln λ − λ − ln x!`, the score is `x/λ − 1`,
and `I(λ) = 1/λ`. Jeffreys's prior `λ^{−½}` cannot be normalized; it is
**improper**. Multiplied by a likelihood it can still give a proper
posterior, and must be checked to. As `Gamma(½, 0)`, one window with count
`x` gives `Gamma(½ + x, 1)`, proper even when `x = 0`.

**Example 10.16** (No counts in one window). The Jeffreys posterior after
one empty window, its one-sided 95 % upper limit, and the flat prior
`Gamma(1, 0)` against the classical limit for zero counts (Garwood's):

```text
--- Example 10.16: No counts in one window
one window, zero counts: Jeffreys Gamma(1/2, rate 0) -> Gamma(0.5, rate 1)
posterior mean 0.5000, sd 0.7071, 95 % upper limit 1.9207 = chi2_1(0.95)/2
flat prior Gamma(1, rate 0) -> Gamma(1, rate 1): 95 % upper limit 2.9957 = -ln 0.05; classical (Garwood) upper limit 2.9957
```

"No photons" is evidence that the rate is small, not proof that it is
zero: the posterior has mean ½. The Jeffreys upper limit is 1.92; the flat
prior gives 3.00, equal to the classical `−ln 0.05`, so "fewer than 3.0 at
95 %" for zero counts is both a confidence and a flat-prior credible limit.
A single empty window carries so little information that the prior moves
the answer by a factor of 1.6.

#### Exercises

**Exercise 10.12.** Find the Jeffreys prior for the mean `μ` of the
exponential noise power of the radar engineering book, §4.2.1. What is it
uniform in?

<details><summary>Answer</summary>

`log f = −ln μ − x/μ` gives the score `−1/μ + x/μ²` and
`I(μ) = Var(x)/μ⁴ = 1/μ²`, so `π(μ) ∝ 1/μ`: uniform in `ln μ`, that is, in
decibels ([§10.2.3](#1023-conjugate-priors-for-radar-noise)). The program
checks `I = 0.25` at `μ = 2` by the Monte Carlo mean squared score, 0.2521
(seed 1040).

</details>

**Exercise 10.13.** Three windows count 3, 5 and 4 photons. Give the
Jeffreys posterior in shape–rate form and as a `statkit.Gamma` object.

<details><summary>Answer</summary>

`gamma_poisson_update(0.5, 0.0, [3, 5, 4])` returns `(12.5, 3)`: shape
12.5, rate 3, mean 4.17. As a module object it is
`statkit.Gamma(12.5, 1/3)`, because the class takes a scale.

</details>

### 10.3.2 Credible Is Not Confidence

A 95 % credible interval and a 95 % confidence interval answer different
questions, and at small `n` they give different numbers.

#### Two Different Questions

A **95 % credible interval** contains `θ` with posterior probability 0.95,
given *these* data. A **95 % confidence interval**
([§9.1.1](09-confidence-intervals.md#911-what-a-confidence-interval-promises))
comes from a
procedure that covers the fixed `θ` in 95 % of repeated experiments: a
statement about the procedure, averaged over data never observed. Coverage
is a property of a net thrown many times; credibility, of where you believe
the fish is after one throw. The sharpest test is an extreme outcome.

**Example 10.17** (Ten ups in ten shots). The Jeffreys credible interval
and three confidence intervals of
[§9.2](09-confidence-intervals.md#92-intervals-for-a-proportion) for
`k = n = 10`:

```text
--- Example 10.17: Ten ups in ten shots
k = n = 10, 95 % two-sided intervals for p:
  Jeffreys credible   [0.7828, 1]
  Clopper-Pearson     [0.6915, 1]   lower limit 0.025^(1/10)
  Wilson              [0.7225, 1]
  Wald                [1.0000, 1.0000]
```

The Jeffreys posterior puts 97.5 % of its mass above 0.783. Clopper–Pearson
reaches down to 0.692, because it must cover *every* `p` in at least 95 %
of experiments; Wilson lies between. Wald collapses to the point 1, its
estimated variance being zero, the failure [§9.2.1](09-confidence-intervals.md#921-the-wald-and-wilson-intervals) diagnosed.

#### The Coverage of a Credible Interval

We can still ask the frequentist question of a Bayesian interval: if
`p = 0.75`, how often does the Jeffreys interval of a ten-shot experiment
contain it? `statkit.binomial_coverage` sums the binomial law over the `k`
whose interval does.

**Example 10.18** (The coverage of a credible interval). At `p = 0.75`, and
over a grid of 199 values of `p`:

```text
--- Example 10.18: The coverage of a credible interval
n = 10, p = 0.75: Jeffreys covers 0.9240 (misses k = [0, 1, 2, 3, 4, 10]), Clopper-Pearson 0.9803
P(k = 10 | p = 0.75) = 0.75^10 = 0.0563
over p = 0.005 ... 0.995 (199 points): Jeffreys mean 0.9535, min 0.8688; Clopper-Pearson mean 0.9837, min 0.9615
```

The Jeffreys interval covers only 92.4 % of experiments at `p = 0.75`; the
miss at `k = 10` alone costs `0.75¹⁰ = 0.056`. Clopper–Pearson never falls
below 96 % on the grid, and pays with longer intervals. Averaged over `p`
the Jeffreys coverage is 0.9535, but it dips to 0.87 (Brown, Cai and
DasGupta 2001). A credible interval promises the right probability *given
the data*, not for every fixed `θ`.

#### Bernstein–von Mises: the Two Schools Converge

For regular models (a smooth likelihood, the true `θ` inside the parameter
space, a prior positive and continuous there) the posterior becomes
Gaussian as `n` grows:

    π(θ | x) ≈ N(θ̂, I_n(θ̂)^{−1}),     I_n = n I(θ),

centred on the maximum-likelihood estimate with the variance of the
Cramér–Rao bound of [§7.2.1](07-cramer-rao.md#721-deriving-the-bound): the **Bernstein–von Mises theorem**. The
prior's pseudo-counts become a vanishing share, and the log-likelihood near
its peak becomes a parabola whose curvature is the Fisher information. The
confidence intervals of [Chapter 9](09-confidence-intervals.md) rest on the same Gaussian, so the two
kinds of interval coincide to `O(1/n)`.

**Example 10.19** (Bernstein–von Mises: the two schools converge). Jeffreys
and Wilson intervals after the first 10, 100 and 1000 shots, and the
posterior standard deviation beside `√(p̂(1 − p̂)/n)`:

```text
--- Example 10.19: Bernstein-von Mises: the two schools converge
   n     k    Jeffreys credible     Wilson confidence    largest gap   post. sd   sqrt(p(1-p)/n)
   10     9   [0.6187, 0.9890]    [0.5958, 0.9821]     2.3e-02     0.09907    0.09487
  100    80   [0.7137, 0.8692]    [0.7112, 0.8666]     2.6e-03     0.03982    0.04000
 1000   751   [0.7235, 0.7771]    [0.7233, 0.7768]     2.4e-04     0.01367    0.01367
```

The gap falls about tenfold for each tenfold increase in `n`
(Exercise 10.15), to `2.4 × 10⁻⁴` at `n = 1000`, a sixtieth of the
posterior standard deviation. With a thousand shots the Bayesian and the
frequentist report the same numbers, whatever question they think they
answer.

#### Exercises

**Exercise 10.14.** A radar test fires 3000 noise-only cells and sees no
false alarm. Give one-sided 95 % upper limits on `P_fa` from
Clopper–Pearson, the "rule of three" `3/n`, and the Jeffreys posterior.

<details><summary>Answer</summary>

Clopper–Pearson: `1 − 0.05^{1/n} = 9.98 × 10⁻⁴`. Rule of three:
`1.00 × 10⁻³` (since `−ln 0.05 ≈ 3`;
[§9.2.3](09-confidence-intervals.md#923-zero-events-and-the-rule-of-three)). The Jeffreys posterior `Beta(½, n + ½)`
gives `6.40 × 10⁻⁴`, close to `χ²₁(0.95)/(2n + 1)`. Its half pseudo-count
of a false alarm, against a whole one, lowers the limit by a third: with
zero events the prior decides.

</details>

**Exercise 10.15.** Multiply the Jeffreys–Wilson gaps of Example 10.19 by
`n`. What does the result show?

<details><summary>Answer</summary>

`0.228`, `0.258`, `0.243`: roughly constant, so the gap is `≈ 0.24/n`,
while the intervals shrink as `1/√n`; the relative disagreement falls as
`1/√n`.

</details>

## 10.4 Markov Chain Monte Carlo

The Rabi scan, `P(t) = A sin²(πft) + B`, has a likelihood that no prior
makes conjugate, and with several parameters a grid becomes impossibly
large. The general method is to *sample* the posterior, drawing values of
`θ` whose histogram is `π(θ | x)` and averaging over them. Markov chain
Monte Carlo (MCMC) does this without computing `m(x)`.

### 10.4.1 The Metropolis–Hastings Algorithm

The sampler is a random walk whose equilibrium is the posterior, as the
Metropolis algorithm of the computational-physics book, §10.2.1 has the
Boltzmann distribution as its equilibrium.

#### A Chain with the Posterior as Its Equilibrium

A **Markov chain** moves from `θ` to a state drawn from a law that depends
only on `θ`. Metropolis et al. (1953) and Hastings (1970) *propose* a
candidate `θ′` from a density `q(θ′ | θ)` and *accept* it with probability

    A(θ → θ′) = min(1, π(θ′|x) q(θ | θ′) / (π(θ|x) q(θ′ | θ))),

and otherwise stay at `θ` (and count it again). Only a *ratio* of posterior
densities appears, so `m(x)` cancels. The chain satisfies **detailed
balance**,
`π(θ) q(θ′|θ) A(θ → θ′) = π(θ′) q(θ|θ′) A(θ′ → θ)`. Suppose the ratio `r`
inside the `min` is below 1. Then `A(θ → θ′) = r`, the reverse move has
ratio `1/r > 1` and `A(θ′ → θ) = 1`, and both sides equal
`π(θ′) q(θ|θ′)`. The flow of probability from `θ` to `θ′` equals the flow
back, so a population distributed as `π` stays so. If the chain can reach
every region of positive posterior and is not periodic, it converges to `π`
from any start. For a symmetric proposal the `q` factors cancel: always
accept an uphill move, accept a downhill one with probability
`π(θ′)/π(θ)`. The course's sampler is the random walk `θ′ = θ + s ε`,
`ε ~ N(0, 1)`, in log densities so that tiny probabilities never underflow:

```python
def metropolis_hastings(logpost, x0, step, n, rng):
    chain = np.empty(n)
    x, lp = float(x0), logpost(x0)
    acc = 0
    for i in range(n):
        y = x + step * rng.standard_normal()
        lq = logpost(y)
        if math.log(rng.random()) < lq - lp:
            x, lp = y, lq
            acc += 1
        chain[i] = x
    return chain, acc / n
```

`ln U < ln π(y) − ln π(x)`, `U` uniform, accepts with probability
`min(1, π(y)/π(x))`, and a `logpost` that returns `−inf` outside the prior's
support imposes a bounded prior. The walker is a hiker in fog on the
posterior landscape: she feels only the slope underfoot, always steps
uphill when offered, sometimes downhill, and in the long run spends time at
each altitude in proportion to the posterior.

**Example 10.20** (Metropolis on a Gaussian target). A target with known
answers, `N(0, 1)`: 20,000 steps with `s = 2.4` (seed 1), with the
integrated autocorrelation time `τ_int` of [§10.4.2](#1042-error-bars-from-correlated-draws):

```text
--- Example 10.20: Metropolis on a Gaussian target
target N(0, 1), step s = 2.4, 20000 steps (seed 1): acceptance 0.4439; (2/pi) arctan(2/2.4) = 0.4423
mean -0.0188, variance 0.9902; tau_int 2.19, ESS 4576
Monte Carlo s.e. of the mean: naive 1/sqrt(N) = 0.0071, honest 1/sqrt(ESS) = 0.0148
```

The chain reproduces the mean and variance within two honest standard
errors; the naive error is too small. Successive draws are correlated (a
rejection repeats the previous value), so 20,000 draws carry the information of about 4,600
independent ones, and the honest error of the mean is twice `1/√N`. The
mean, −0.019, is 1.3 honest errors from zero; the naive error bar would
call it a 2.6σ anomaly.

#### Tuning the Step

Too small a step, and almost every proposal is accepted but the chain
creeps; too large, and proposals land in the tails, are rejected, and the
chain sits still. On a Gaussian target of width `σ` the mean acceptance
rate is (Exercise 10.16)

    ā = (2/π) arctan(2σ/s).

It is 0.44 at `s = 2.4σ`, the optimal step in one dimension (Gelman,
Roberts and Gilks 1996); in many dimensions the optimal acceptance falls
toward 0.23. An acceptance near 1 or 0 is a warning sign.

**Example 10.21** (Tuning the step). Five chains of 20,000 steps on
`N(0, 1)`:

```text
--- Example 10.21: Tuning the step
step s/sigma   acceptance   (2/pi) arctan(2 sigma/s)   tau_int    ESS of 20000
      0.25       0.9208                     0.9208      35.74        266
      1.00       0.7036                     0.7048       4.04       2350
      2.40       0.4334                     0.4423       1.97       4823
      6.00       0.2016                     0.2048       3.94       2413
     20.00       0.0621                     0.0635      12.98        732
seeds 1020 ... 1024; the first 1000 steps of each chain discarded
```

The acceptance follows the arctangent formula at every step. `τ_int` is
smallest, 1.97, at `s = 2.4σ`, and grows to 36 when the timid chain creeps
and to 13 when the bold chain stalls: a factor of 18 in effective sample
size for the same computing time.

#### Exercises

**Exercise 10.16.** Derive `ā = (2/π) arctan(2σ/s)` and evaluate it at
`s = σ`. At what step is the acceptance exactly ½?

<details><summary>Answer</summary>

In equilibrium, detailed balance makes the accepted flows toward higher
and toward lower density equal, and every move toward higher density
(smaller `|x|`) is accepted, so `ā = 2P(|x + sε| < |x|)` with
`x ~ N(0, σ²)`. For `x > 0` this needs
`−2x < sε < 0`. In the standardized variables `a = x/σ`, `b = ε`, the
condition is the wedge between the rays `b = 0` and `b = −(2σ/s)a`, of
opening angle `arctan(2σ/s)`; the case `x < 0` gives a mirror wedge. A
standard bivariate normal is rotation invariant, so a wedge of angle `φ`
has probability `φ/(2π)`, and
`ā = 2 · 2 arctan(2σ/s)/(2π) = (2/π) arctan(2σ/s)`. At `s = σ`,
`ā = (2/π) arctan 2 = 0.7048` (checked by quadrature). `ā = ½` needs
`arctan(2σ/s) = π/4`, so `s = 2σ`.

</details>

**Exercise 10.17.** A positive parameter such as a photon rate is often
sampled with a multiplicative walk, `λ′ = λ e^{sε}`. Show that the
Hastings ratio needs the factor `q(λ|λ′)/q(λ′|λ) = λ′/λ`, and predict what a
chain without it samples instead of the posterior `Gamma(12.5, rate 3)` of
Exercise 10.13.

<details><summary>Answer</summary>

`ln λ′` is normal around `ln λ`, so `q(λ′|λ) = φ((ln λ′ − ln λ)/s)/(s λ′)`;
the normal factor is symmetric and the ratio is `λ′/λ`. Without it the
chain's equilibrium is `π(λ)/λ`, here `Gamma(11.5, rate 3)`, with mean
3.8333 instead of 4.1667. The program (seed 1051, 60,000 steps) gets
`4.165 ± 0.010` with the factor and `3.833 ± 0.010` without: a forgotten
Jacobian is a bias of more than 30 standard errors, and no diagnostic flags it.

</details>

### 10.4.2 Error Bars from Correlated Draws

MCMC output is a correlated time series: its error bars need the tools of
[§4.4](04-monte-carlo.md#44-correlated-samples), and its convergence a separate check.

#### τ_int and the Effective Sample Size

For a stationary series with variance `σ²` and autocorrelation `ρ(t)`, the
variance of the mean of `N` draws is, for large `N`,

    Var(x̄) ≈ 2τ_int σ²/N,      τ_int = ½ + Σ_{t≥1} ρ(t),

with `τ_int = ½` for independent draws. The **effective sample size** is
`ESS = N/(2τ_int)` and the **Monte Carlo standard error** (MCSE) `σ/√ESS`.
A chain is a pundit repeating yesterday's opinion: many quotes, few
independent views. The estimated `ρ(t)` at large lags is noise, so
`statkit.autocorr_time_window` sums only to the first window
`W ≥ 6τ_int(W)` (Madras and Sokal 1988), as in the quantum field dynamics
book, §12.3.2. For the AR(1) process `x_{t+1} = ρ x_t + ε_t`,
`ρ(t) = ρᵗ` and `τ_int = ½ + ρ/(1 − ρ)`, and the windowed estimate has the
standard error `τ_int √(2(2W + 1)/N)`.

**Example 10.22** (`τ_int` of an AR(1) series). `ρ = 0.9`, 200,000 steps
(seed 1006):

```text
--- Example 10.22: tau_int of an AR(1) series
AR(1), rho = 0.9, N = 200000 (seed 1006): tau_int = 9.05, window W = 55
exact 1/2 + rho/(1 - rho) = 9.5; Madras-Sokal s.e. 0.32; ESS = 11045
```

The estimate is 1.4 standard errors below the exact 9.5, an ordinary
fluctuation, and the 200,000 draws are worth 11,000 independent ones.

#### Many Chains and R̂

`τ_int` assumes the chain is in equilibrium, which one chain cannot show.
Gelman and Rubin (1992) run `m` chains from **overdispersed** starts and
compare the variance *between* chains with that *within* them. With `n`
draws per chain, `W` the mean within-chain variance and `B/n` the variance
of the chain means,

    R̂ = √(((n − 1)/n · W + B/n) / W).

The numerator overestimates the posterior variance while the chains
remember their starts; `W` underestimates it while each has explored only
its neighbourhood. Both converge, and `R̂ → 1`; a common rule requires
`R̂ < 1.01`. `statkit.gelman_rubin(chains)` takes the chains as rows;
applied to the two halves of one chain it is the *split* `R̂`.

**Example 10.23** (`R̂` from dispersed starts). Four chains on `N(0, 1)`
start up to twenty standard deviations out, with a well-tuned and a timid
step:

```text
--- Example 10.23: R-hat from dispersed starts
four chains on N(0, 1) started at -20, -8, 8, 20 (seed 1030 for each step size)
steps used       R-hat, step 2.4   R-hat, step 0.5
    0 ...   10            2.9698           20.9171
    0 ...   50            1.1442            4.5044
    0 ...  200            1.0266            1.3156
 1000 ... 4000            1.0001            1.0031
```

Over the first 200 steps the well-tuned chains give 1.027, since only
their first few dozen steps remember the start; the timid ones give 1.32,
since they need about a hundred steps to walk in from `±20`. The early
steps, which reflect the start rather than the posterior, are the
**burn-in** and are discarded; after 1000 of them both sets pass.

#### Exercises

**Exercise 10.18.** Give `τ_int` for AR(1) chains with `ρ = 0.5` and
`ρ = 0.99`, and the effective size of 100,000 draws of each.

<details><summary>Answer</summary>

`½ + ρ/(1 − ρ) = (1 + ρ)/(2(1 − ρ))` gives 1.5 and 99.5, and
`ESS = 10⁵/(2τ_int)` gives 33,333 and 502.5: at `ρ = 0.99`, 200 steps per
independent draw.

</details>

**Exercise 10.19.** Two very long chains sit in two modes, with unit
within-chain variance and means 2 apart. What is `R̂`?

<details><summary>Answer</summary>

With two chains the variance of the means (with `ddof = 1`) is `D²/2 = 2`,
and `(n − 1)/n → 1`, so `R̂ → √(1 + D²/2) = √3 = 1.7321`; the program
simulates 1.7298 (seed 1052, `n = 100,000`). `R̂` grows with the mode
separation in units of their width, which is why the alias of
[§10.4.3](#1043-the-rabi-frequency-and-its-alias), thousands of widths
away, gives thousands.

</details>

### 10.4.3 The Rabi Frequency and Its Alias

A qubit driven on resonance oscillates at the Rabi frequency (the quantum
mechanics book, §7.4.1); with contrast `A` and offset `B`,
`P_up(t) = A sin²(πft) + B` (`statkit.rabi_probability`). This chapter's scan
takes 200 shots at each of 41 times `t = 0.1k μs`, with `A = 0.95`,
`B = 0.02` known and the true `f = 0.5 MHz` (seed 1003; [Chapter 11](11-least-squares-spectra.md) fits
another, seed 1104). The log-likelihood
of `f` is a sum of binomial terms, one per time.

#### A Grid Posterior and the Laplace Approximation

The likelihood of a sampled sinusoid has many local maxima, the false peaks
behind the threshold effect of
[§7.4.1](07-cramer-rao.md#741-the-threshold-effect), so the safe first step is a grid over
the whole prior range. The **Laplace approximation** then replaces the
posterior near its peak by a Gaussian whose variance is the inverse of the
*observed* information `−d² log L/df²` at the MAP; by Bernstein–von Mises it
should be close to the Cramér–Rao bound of [Chapter 7](07-cramer-rao.md#721-deriving-the-bound).

**Example 10.24** (The Rabi frequency on a grid). A uniform prior on
`[0, 5] MHz`, 50,001 grid frequencies, then a fine grid around the highest
peak:

```text
--- Example 10.24: The Rabi frequency on a grid
scan (seed 1003): 41 times t = 0.1k us, 200 shots each; A = 0.95, B = 0.02 known; prior f uniform on [0, 5] MHz
coarse grid, step 0.1 kHz: 63 local maxima; highest at f = 0.4986 MHz, next highest 4474 nats lower
fine grid (4001 points, +-10 kHz): posterior mean 0.498607 MHz, sd 0.9197 kHz, MAP 0.498605 MHz
Laplace sd (observed information) 0.9197 kHz; Cramer-Rao bound at f = 0.5 MHz 0.9306 kHz
```

Every local maximum but one lies at least 4474 nats down, a likelihood
ratio of `e^{−4474}`: no posterior mass. The posterior is a Gaussian
0.92 kHz wide, 1.5 standard deviations from the truth. The grid and
Laplace widths agree to four digits and lie within 1.2 % of the Cramér–Rao
bound, which uses the expected information at the true `f`.

#### Four Chains on the Rabi Posterior

The sampler must reproduce the grid. Following
[§10.4.1](#1041-the-metropolishastings-algorithm), the step is 2.4 Laplace
widths.

**Example 10.25** (Four Metropolis chains on the Rabi posterior). Four
chains of 5000 steps, started on both sides of the peak:

```text
--- Example 10.25: Four Metropolis chains on the Rabi posterior
seed 1004; starts at MAP -5, -2, +2, +5 Laplace sd; step 2.4 x Laplace sd = 2.2073 kHz
4 chains x 5000 steps, first 1000 of each discarded: acceptance 0.440 (Gaussian target: 0.442)
tau_int = 2.06 (mean of 4), ESS = 3903 of 16000, R-hat = 1.0020
MCMC mean 0.498603 MHz, MCSE 0.0145 kHz (naive sd/sqrt(N) 0.0072 kHz)
MCMC sd 0.9084 kHz; grid: mean 0.498607 MHz, sd 0.9197 kHz
```

The acceptance matches the Gaussian prediction, because the posterior is
nearly Gaussian. `τ_int = 2.06` makes 16,000 draws worth 3903, so the MCSE
is twice the naive `sd/√N`. The MCMC mean agrees with the grid within a
third of its MCSE, and the standard deviation lies about one standard
error, `sd/√(2·ESS) ≈ 0.010 kHz`, from the grid's. Every diagnostic is
green, and rightly so.

#### The Alias No Chain Sees

Now widen the prior to `[0, 10] MHz`. At the sample times `t = 0.1k μs`,

    sin(π(10 − f)·0.1k) = sin(πk − 0.1πkf) = (−1)^{k+1} sin(0.1πkf),

so `f` and `10 MHz − f` give identical likelihoods. A sinusoid sampled at
10 MHz knows its frequency only modulo the sampling rate: the alias of the
radar engineering book, §8.1.3, where a pulse-Doppler radar cannot tell a
Doppler shift `f` from `f + PRF`, and of the film wagon wheel that turns
backwards. The posterior has two identical modes, at 0.4986 and
9.5014 MHz, separated by a valley thousands of nats deep. Only the prior
can choose; here the drive-power calibration says `f < 5 MHz`.

**Example 10.26** (The alias no chain sees). The symmetry on a grid, then
one chain started at the physical mode and one at the alias:

```text
--- Example 10.26: The alias no chain sees
prior f uniform on [0, 10] MHz: posterior mass above 5 MHz (grid) = 0.500000
largest |log L(10 MHz - f) - log L(f)| on the grid < 1e-6 nats
chain started at 0.4995 MHz (seed 1007): fraction above 5 MHz 0.000, split R-hat 1.0000, ESS 926
with a second chain started at 9.5005 MHz: R-hat 7029.8
posterior mean from the single chain 0.4986 MHz; true posterior mean (grid) 5.0000 MHz
```

Half the mass lies above 5 MHz, and the true posterior mean, 5.0000 MHz,
lies between the modes, where there is no probability at all. The single
chain, taking 2 kHz steps, never crosses the 9 MHz valley, and its own
diagnostics are perfect: split `R̂ = 1.0000`, an effective size of 926. Its
answer is wrong by half the posterior mass. Only a second chain started in
the other mode exposes the problem, with `R̂ ≈ 7000`.

A chain cannot see what it never visits. Convergence diagnostics can prove
*non*-convergence, never convergence, because they compare chains with each
other, not with the posterior. With a multimodal likelihood, locate the
modes first (a grid in one or two dimensions, many starts or tempering in
more), design moves between known modes (Exercise 10.21), and state the
prior that removes aliases on physical grounds.

#### Exercises

**Exercise 10.20.** The scan is repeated with samples every 0.05 μs. Which
frequency is now the alias of 0.5 MHz? Is 9.5 MHz still one?

<details><summary>Answer</summary>

The sampling rate is now 20 MHz, so `f` and `20 MHz − f` alias: 19.5 MHz.
`sin²(9.5π · 0.05k)` differs from `sin²(0.5π · 0.05k)` by more than 0.5 at
some samples, so 9.5 MHz is no longer an alias. Halving the sampling
interval doubles the unambiguous range, as raising the PRF does in radar.

</details>

**Exercise 10.21.** Add to the random walk a second move: with probability
0.1, propose `f′ = 10 MHz − f`. Show that this proposal is symmetric and is
always accepted on the aliased posterior, and run the chain from the
physical mode.

<details><summary>Answer</summary>

The map `f → 10 − f` is its own inverse, so the proposal is symmetric and
the Metropolis ratio is `π(f′)/π(f) = 1`. The program (seed 1050, 5000
steps) accepts 504 jumps and finds a fraction 0.470 of the last 4000 draws
above 5 MHz, within two standard errors of ½ (the mode flips with probability
0.1 per step, so `2τ_int = 9` and the standard error is
`√(0.25 · 9/4000) = 0.024`). The jump works because the symmetry is known;
in general, finding the right move is the hard part.

</details>

## Further reading

- H. Jeffreys, *An invariant form for the prior probability in estimation problems*, Proceedings of the Royal Society of London A, 1946.
- N. Metropolis, A. W. Rosenbluth, M. N. Rosenbluth, A. H. Teller and E. Teller, *Equation of state calculations by fast computing machines*, Journal of Chemical Physics, 1953.
- W. K. Hastings, *Monte Carlo sampling methods using Markov chains and their applications*, Biometrika, 1970.
- A. Gelman and D. B. Rubin, *Inference from iterative simulation using multiple sequences*, Statistical Science, 1992.
- A. Gelman, G. O. Roberts and W. R. Gilks, *Efficient Metropolis jumping rules*, Bayesian Statistics 5, Oxford University Press, 1996.
- N. Madras and A. D. Sokal, *The pivot algorithm: a highly efficient Monte Carlo method for the self-avoiding walk*, Journal of Statistical Physics, 1988.
- D. V. Lindley, *A statistical paradox*, Biometrika, 1957.
- L. D. Brown, T. T. Cai and A. DasGupta, *Interval estimation for a binomial proportion*, Statistical Science, 2001.
- L. Mandel, *Fluctuations of photon beams: the distribution of the photo-electrons*, Proceedings of the Physical Society, 1959.
- A. Gelman, J. B. Carlin, H. S. Stern, D. B. Dunson, A. Vehtari and D. B. Rubin, *Bayesian Data Analysis*, 3rd ed., CRC Press, 2013.
