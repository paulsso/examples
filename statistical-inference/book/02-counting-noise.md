# Chapter 2 — The Distributions of Counting and Noise

[Chapter 1](01-probability-born-rule.md) built probability from its axioms and met three laws on the
way: the two-point law of one qubit shot, and the Rayleigh envelope and
exponential power of receiver noise. This chapter completes the catalogue
the course needs. Every measurement in the two running data sets is a
*count* or a *level*. The qubit experiment counts up outcomes in 1000
shots and photons in a counting window; the radar measures the power in
a range cell, the envelope of an echo, the clutter from the sea. A
handful of laws describe them all (binomial, Poisson, Bose–Einstein,
Gaussian, χ², Gamma, Rice, Weibull), and a few operations connect them:
summing, taking limits, squaring, and mixing one law over the parameter
of another.

Each law is asked one quantum and one radar question. How widely does the
up count scatter, and how many false alarms does a million-cell scan
raise? Why is laser light Poisson and lamp light not, and why does a
fading aircraft need 8 dB more signal than a steady one? The answers are
computations with the course module `statkit.py`: its classes `Binomial`,
`Poisson`, `BoseEinstein`, `Rice`, `Swerling` and `Weibull`, and its
functions `marcum_q`, `required_snr_db` and `m_of_n_probability`. After
the chapter you can write down the law of any count or noise level in the
course, compute its mean, variance and tail, set a threshold from it, and
say when one law may stand in for another.

The chapter has one moral: *the mean is not the distribution*. Thermal
and laser light of the same mean differ elevenfold in how often a window
is empty; clutter of the same mean power as noise passes 284 times the
false alarms through the same threshold. Laws agree in their middles and
disagree in their tails, and detection lives in the tail. [Chapter 3](03-limit-theorems.md) turns
this into the limit theorems. Every number below is printed and checked
by the chapter's program, `book/examples/ch02.py`; the notebook
`notebooks/ch02-counting-noise.ipynb` draws the laws described here in
words.

## 2.1 Counting: The Binomial and Poisson Laws

The simplest repeated experiment is a coin toss, and the simplest
question about many tosses is how many came up heads. This sub chapter
answers it for the qubit's shots, takes the limit of many rare events,
and measures how good that limit is.

### 2.1.1 The Binomial Law of Spin Shots

A qubit prepared and measured the same way gives `+1` with the
probability Born's rule assigns, independently from shot to shot.
Counting the `+1` outcomes is the first statistical act of the
experiment.

#### Bernoulli Trials and Their Sum

A *Bernoulli trial* has two outcomes, success with probability `p` and
failure with probability `q = 1 − p`. Its *indicator* `Xᵢ` is 1 for
success and 0 for failure, so `E Xᵢ = p` and, since `Xᵢ² = Xᵢ`,
`Var Xᵢ = p − p² = pq`. A qubit shot is a Bernoulli trial: [Chapter 1](01-probability-born-rule.md#141-borns-rule-as-a-probability-law)'s
`BornOutcomes` gives `+1` with `p = (1 + r·n)/2`. For the running qubit,
`r = (0.8660254, 0, 0.5)`, the `z` axis gives `p_z = 0.75`.

The count `K = X₁ + … + X_N` of successes in `N` independent trials has
the *binomial law*. Any one sequence with `k` successes has probability
`pᵏ q^{N−k}` by independence, and there are `C(N, k) = N!/(k!(N − k)!)`
such sequences, one per choice of the positions of the successes:

    P(K = k) = C(N, k) pᵏ q^{N−k},     k = 0, 1, …, N.

The moments need no sums over this formula. Expectation is linear, so
`E K = Np`; variances of independent variables add (Exercise 2.2), so
`Var K = Npq`. For 1000 shots along `z`, `E K = 750`, `Var K = 187.5` and
the standard deviation `sd K = √187.5 = 13.69`, the natural yardstick of
scatter in the units of the count. A poll is the right picture: asking
1000 voters a question that 75 % answer yes gives a count near 750 with a
"margin of error" of two standard deviations, about 27 votes. The qubit
is a voter whose opinion is loaded by geometry, the angle between its
Bloch vector and the axis.

**Example 2.1** (The z-shot count of the running qubit). The program sums
the moments of `statkit.Binomial(1000, 0.75)` from its mass function,
compares the mass function with `scipy.stats.binom`, regenerates
[Chapter 1](01-probability-born-rule.md#141-borns-rule-as-a-probability-law)'s 1000 `z` shots (`BornOutcomes`, seed 101), and computes the
probability of landing within two standard deviations of the mean:

```text
--- Example 2.1: The z-shot count of the running qubit
K ~ Binomial(1000, 0.75): mean 750, variance 187.5, sd 13.693064
from the pmf: sum k P(k) = 750.000000, sd = 13.693064
Chapter 1's 1000 z-shots (seed 101): 756 up, +0.44 sd from the mean
P(723 <= K <= 777) = P(|K - 750| <= 2 sd) = 0.955480
```

[Chapter 1](01-probability-born-rule.md#141-borns-rule-as-a-probability-law)'s 756 ups lie 0.44 standard deviations above the mean, an
ordinary outcome and no evidence against `p_z = 0.75`. About 95.5 % of
experiments land within ±27 of 750; the bell shape behind that number is
the central limit theorem of [Chapter 3](03-limit-theorems.md#321-sums-forget-their-parts).

#### The Probability Generating Function

Sums of independent counts are handled best by a transform, as sums of
signals are by the Fourier transform. The *probability generating
function* (pgf) of a count is

    G(s) = E sᴷ = Σₖ P(K = k) sᵏ.

It packs the mass function into one power series, with
`P(K = k) = G⁽ᵏ⁾(0)/k!`, and has three useful properties. `G(1) = 1`.
Derivatives at 1 give the *factorial moments* `G′(1) = E K` and
`G″(1) = E K(K − 1)`, so `Var K = G″(1) + G′(1) − G′(1)²`. And the pgf of
a sum of independent counts is the product of their pgfs, the
convolution theorem in a new setting. One indicator has `G(s) = q + ps`,
so

    G_K(s) = (q + ps)^N,

whose binomial expansion gives back `C(N, k)pᵏq^{N−k}`, the origin of
the law's name. From `G′(1) = Np` and `G″(1) = N(N − 1)p²`,
`Var K = Np(1 − p)` once more.

**Example 2.2** (Moments from the generating function). The program
compares `Σ P(k) sᵏ`, summed with the module's mass function, with
`(q + ps)^N`, and sums the first two factorial moments:

```text
--- Example 2.2: Moments from the generating function
   s      sum_k P(k) s^k     (q + p s)^N
  0.50   7.58607870e-205   7.58607870e-205
  0.90   1.38590269e-34   1.38590269e-34
  0.99   5.37669542e-04   5.37669542e-04
  1.00   1.00000000e+00   1.00000000e+00
G'(1) = E K = 750.000000   G''(1) = E K(K - 1) = 561937.5000   N(N - 1)p^2 = 561937.5000
Var K = G''(1) + G'(1) - G'(1)^2 = 187.500000  (Npq = 187.5)
```

Series and closed form agree even at `s = 0.5`, where the pgf is
`0.625^{1000} ≈ 10⁻²⁰⁴`, and the factorial moments give `Npq = 187.5`
exactly. The pgf pays for itself in
[§2.2.3](#223-sub-poissonian-light-and-loss), where it reduces a lossy
photon detector to one substitution.

#### Computing the Mass Function Without Losing Digits

The formula hides a numerical trap. A radar testing `N = 10⁶` cells at
`p = 10⁻⁶` raises no alarm with probability `(1 − p)^N`. In floating
point `1 − 10⁻⁶` is rounded before it is raised to the millionth power,
and a relative rounding error `δ ≈ 10⁻¹⁶` becomes `Nδ` after the power.
The cure is never to form `1 − p`: `log1p(x)` computes `ln(1 + x)`
accurately for small `x`, and

    q^{N−k} = exp((N − k) log1p(−p))

keeps its digits. The module's `Binomial.pdf` is written this way, and
falls back to logarithms (`gammaln` for the coefficient) when the direct
product overflows. A harmless rounding becomes harmful when a later step amplifies it (the computational-physics book, §1.2.1).

**Example 2.3** (Rounding 1 − p before the power). The program evaluates
`(1 − 1/N)^N` directly, through `log1p`, and through the series
`N ln(1 − 1/N) = −Σⱼ N^{1−j}/j`, which never rounds `1 − p`. The last line
looks deep into the tail of the spin count:

```text
--- Example 2.3: Rounding 1 - p before the power
               N  p = 1/N  (1 - p)**N direct  exp(N log1p(-p))  exact (series)    rel. err direct  rel. err log1p
            1000  1e-03    0.367695424771    0.367695424771    0.367695424771    < 1e-14          < 4e-15
         1000000  1e-06    0.367879257221    0.367879257232    0.367879257232    2.9e-11          < 4e-15
      1000000000  1e-09    0.367879451392    0.367879440988    0.367879440988    2.8e-08          < 4e-15
   1000000000000  1e-12    0.367887579387    0.367879441171    0.367879441171    2.2e-05          < 4e-15
statkit.Binomial(10**6, 1e-6).pdf(0) = 0.36787926
Binomial(1000, 0.75) at k = 462: 0.25**538 = 0.0e+00; statkit pdf = 0.0e+00; in logs: exp(-192.1561) = 3.5291e-84
```

The direct power loses three digits per factor of 1000 in `N`, reaching a
relative error of `2.2 × 10⁻⁵` at `10¹²`, while `log1p` stays at rounding
level; all tend to `e⁻¹`, the Poisson limit of the next section. The last
line shows a second trap that the module does *not* avoid. At `k = 462`
the factor `0.25^{538}` underflows to zero, so `Binomial.pdf` returns 0
for a probability of `3.5 × 10⁻⁸⁴`: the fallback is triggered by
overflow, not underflow. For probabilities that zero is harmless; for a
log-likelihood it is fatal, since `ln 0 = −∞`, and [Chapter 6](06-maximum-likelihood.md#632-maximum-likelihood) therefore
works in logarithms throughout.

#### Exercises

**Exercise 2.1.** [Chapter 1](01-probability-born-rule.md#141-borns-rule-as-a-probability-law)'s experiment also counted 942 ups in 1000 `x`
shots (`p_x = 0.9330127`) and 490 in 1000 `y` shots (`p_y = ½`). How many
standard deviations from its mean is each count?

<details><summary>Answer</summary>

Along `x` the mean is 933.0127 and the standard deviation
`√(1000 × 0.9330127 × 0.0669873) = 7.9057`, so 942 is `+1.14` sd; along
`y` it is `√250 = 15.8114`, and 490 is `−0.63` sd. Neither is surprising.
The `x` count scatters half as much as the `y` count, because `pq` is
largest at `p = ½`: a loaded coin is more predictable than a fair one.

</details>

**Exercise 2.2.** Show that the variance of a sum of independent
variables is the sum of their variances, and derive `Var K = Npq` without
the pgf.

<details><summary>Answer</summary>

`Var(ΣXᵢ) = Σᵢ E(Xᵢ − p)² + Σ_{i≠j} E(Xᵢ − p)(Xⱼ − p)`. For independent
variables each cross term factorizes into `E(Xᵢ − p)E(Xⱼ − p) = 0`, so
`Var K = Σ Var Xᵢ = Npq`. Only the vanishing covariances are used, so
uncorrelated trials would do.

</details>

**Exercise 2.3.** Use pgfs to show that independent `Binomial(N₁, p)` and
`Binomial(N₂, p)` counts sum to `Binomial(N₁ + N₂, p)`. Why does this fail
if the two `p` differ? Check by convolving the mass functions for
`N₁ = 300`, `N₂ = 700`, `p = 0.75`.

<details><summary>Answer</summary>

`(q + ps)^{N₁}(q + ps)^{N₂} = (q + ps)^{N₁+N₂}`. With different `p₁, p₂`
the product is not of binomial form; the sum is a *Poisson-binomial*
count, the subject of Le Cam's bound in
[§2.1.2](#212-the-poisson-limit). The program's `np.convolve` of the two
mass functions recovers `Binomial(1000, 0.75)` to `10⁻⁹` relative:
splitting a run into two changes nothing if the state is the same.

</details>

### 2.1.2 The Poisson Limit

When the trials are many and success is rare, only the product `Np`
matters, and the binomial law simplifies to a law with one parameter.

#### Rare Events

Let `N → ∞` with `λ = Np` fixed. For fixed `k`,

    C(N, k) pᵏ = (λᵏ/k!) ∏_{j<k} (1 − j/N) → λᵏ/k!,     q^{N−k} = (1 − λ/N)^{N−k} → e^{−λ},

and the limit is the *Poisson law*

    P(K = k) = λᵏ e^{−λ}/k!,     k = 0, 1, 2, …,

with pgf `e^{λ(s−1)}`, the limit of `(1 + λ(s − 1)/N)^N`. From
`G′(1) = λ` and `G″(1) = λ²`, mean and variance are both `λ`. It is the
law of *counts of rare independent events*: decays of a sample in a
second, raindrops on a tile in a minute, false alarms in a radar scan.
Only the expected number survives. A scan of `10⁶` cells at `P_fa = 10⁻⁶` expects one false
alarm, and whether it is `10⁶` cells at `10⁻⁶` or `10⁷` at `10⁻⁷` makes no
visible difference.

**Example 2.4** (False alarms in a million cells). The program compares
`statkit.Binomial(10**6, 1e-6)` with `statkit.Poisson(1.0)`; the last
column is the first-order correction derived in the next topic:

```text
--- Example 2.4: False alarms in a million cells
  k    Binomial(1e6, 1e-6)   Poisson(1) = e^-1/k!   ratio - 1      (p/2)(k - (k - 1)^2)
  0    0.367879257           0.367879441          -5.0000e-07    -5.0000e-07
  1    0.367879625           0.367879441          +5.0000e-07    +5.0000e-07
  2    0.183939813           0.183939721          +5.0000e-07    +5.0000e-07
  3    0.061313210           0.061313240          -5.0000e-07    -5.0000e-07
  4    0.015328272           0.015328310          -2.5000e-06    -2.5000e-06
```

In a third of scans the radar is silent, in a third it raises one false
alarm, and in about a quarter more than one. The two laws differ in the
seventh decimal, by a relative amount the last column predicts exactly.
An expected one false alarm per scan is why [Chapter 1](01-probability-born-rule.md#143-bayes-in-the-radar-what-an-alarm-means)'s Bayes example
found that a single alarm means a target only 47 % of the time.

#### Total Variation and Le Cam's Bound

One number that grades an approximation for every question at once is
the *total-variation distance*

    d_TV(P, Q) = sup_A |P(A) − Q(A)| = ½ Σₖ |P(k) − Q(k)|.

The first form is the meaning: no event whatsoever, "no alarm" or "an even number of alarms", has probabilities differing by more than `d_TV`. The second is the computation: the supremum is reached on the set where `P(k) > Q(k)`.

Le Cam (1960) proved that a sum `K` of independent Bernoulli variables
with possibly *different* probabilities `pᵢ` satisfies

    d_TV(K, Poisson(Σ pᵢ)) ≤ Σ pᵢ².

For identical cells this is `Np² = λp`: the mean count times the
single-cell probability. The bound does not need identical cells, which
matters for a radar whose cells differ in noise level. The leading term
of the exact distance follows from the logarithm of the ratio:
`ln(N!/((N − k)! Nᵏ)) ≈ −k(k − 1)/(2N)` and
`(N − k) ln(1 − p) ≈ −λ + kp − λp/2`; adding the Poisson's `+λ` and writing
`N = λ/p`,

    b(k)/π(k) − 1 ≈ (p/2λ)(k − (k − λ)²),     d_TV ≈ (p/4λ) E|K − (K − λ)²|,

with `K ~ Poisson(λ)` in the expectation.

**Example 2.5** (Total-variation distance and Le Cam's bound). The
program sums `½Σ|b(k) − π(k)|` for the million cells, then for
`Binomial(N, 1/N)` against Poisson(1) with `N` from 10 to `10⁶`:

```text
--- Example 2.5: Total-variation distance and Le Cam's bound
TV(Binomial(1e6, 1e-6), Poisson(1)) = 2.7591e-07
Le Cam bound sum p_i^2 = N p^2      = 1e-06
first-order term (p/4) E|K - (K - 1)^2| = 2.7591e-07
  N        p = 1/N   TV(Binomial(N, 1/N), Poisson(1))   bound 1/N    TV x N
  10       1e-01   2.9312e-02                         1e-01      0.2931
  100      1e-02   2.7753e-03                         1e-02      0.2775
  1000     1e-03   2.7607e-04                         1e-03      0.2761
  1000000  1e-06   2.7591e-07                         1e-06      0.2759
```

The radar scan's distance, `2.759 × 10⁻⁷`, equals the first-order term to four digits. Each factor of ten in `N` divides the distance by ten, and `d_TV × N` settles at 0.2759: Le Cam's bound is pessimistic by a factor 3.6 but has the right rate. No event
about a million-cell scan's false-alarm count is misjudged by the Poisson
model by more than three parts in ten million.

#### When Poisson Is Wrong

The limit needs `p` small. The spin count has `p = 0.75`, and a Poisson
law with mean 750 has variance 750 instead of 187.5: the ratio is `1/q`,
and the standard deviations differ by `1/√q = 2`. Le Cam's bound,
`Np² = 562.5` for a distance that cannot exceed 1, agrees that nothing
can be said. A voter who is very likely to say yes contributes little
uncertainty, so the binomial count is *under-dispersed* relative to
Poisson by the factor `q`.

**Example 2.6** (The spin count is not Poisson). The program compares
`Binomial(1000, 0.75)` with `Poisson(750)` in spread, in the lower tail
`P(K ≤ 720)`, and in total variation:

```text
--- Example 2.6: The spin count is not Poisson
Binomial(1000, 0.75): sd 13.693064    Poisson(750): sd 27.386128    ratio 2.0000 = 1/sqrt(q)
P(K <= 720): binomial 0.016437, Poisson 0.140463
TV distance 0.3227; Le Cam bound N p^2 = 562.5
```

The Poisson model puts 14 % of experiments at 720 or below, against 1.6 %
for the true law, so a count 2.2 binomial standard deviations low would
look normal under the wrong model; the two laws disagree about a third of
the probability. A Poisson error bar, `√750 = 27.4`, on a spin count doubles the error and hides real effects.

#### Exercises

**Exercise 2.4.** Compute the total-variation distance between
`Binomial(1000, 10⁻³)` and Poisson(1), and compare it with Le Cam's bound
and the first-order term.

<details><summary>Answer</summary>

The program finds `2.7607 × 10⁻⁴`, against the bound `10⁻³` and the
first-order term `0.2759/N = 2.759 × 10⁻⁴`, within 0.06 %. It is the
`N = 1000` row of Example 2.5.

</details>

**Exercise 2.5.** Half of `10⁶` cells have `P_fa = 1.5 × 10⁻⁶` and half
`0.5 × 10⁻⁶`. What is the law of the false-alarm count, and how good is
it? Compute the exact distance by convolving two binomial laws.

<details><summary>Answer</summary>

The mean is `Σpᵢ = 1`, so the count is close to Poisson(1). Le Cam's bound
is `Σpᵢ² = 5 × 10⁵ × 2.5 × 10⁻¹² = 1.25 × 10⁻⁶`. Convolving the two
binomial laws gives an exact distance of `3.4489 × 10⁻⁷`, 1.25 times the
uniform case: the first-order term scales with `Σpᵢ²` too.

</details>

**Exercise 2.6.** A qubit with `p_z = 10⁻³` is measured 1000 times. Is the
up count Poisson? What changes in practice compared with `p = 0.75`?

<details><summary>Answer</summary>

Yes: `Binomial(1000, 10⁻³)` is within `2.76 × 10⁻⁴` of Poisson(1)
(Exercise 2.4), and `Npq = 0.999` is essentially the mean, so `√count` is
a fair error bar. Rare outcomes are Poisson whatever produces them. The
practical change is a large *relative* error, about 100 % for a mean of
1, which is why [Chapter 9](09-confidence-intervals.md#923-zero-events-and-the-rule-of-three) needs special intervals for small counts.

</details>

## 2.2 Photon Counting

The qubit experiment reads out with light, counting photons in a window
of fixed length. The count is random even for perfectly steady light,
and *how* it is random says what kind of light it is. This sub chapter
derives the counting laws of laser light, lamp light and single-photon
sources, and the effect of an imperfect detector on each.

### 2.2.1 Coherent Light and the Fano Factor

Laser light is the quantum state closest to a classical wave, and its
photon count is the Poisson law. Any departure from Poisson has a
physical meaning, measured by one number.

#### Poisson Photon Counts

The quantum mechanics book, §5.3.1, shows that a coherent state `|α⟩`
has photon-number probabilities `P(n) = e^{−|α|²}|α|^{2n}/n!`, a Poisson
law with mean `μ = |α|²`. The rare-events argument of
[§2.1.2](#212-the-poisson-limit) explains why without quantum mechanics:
slice the window into many tiny intervals, each detecting a photon with
a tiny probability independently of the others. A steady beam makes the
slices alike, and the count is Poisson. Laser photons arrive like
raindrops: at a steady average rate, with no memory of the last one.

The ratio `P(n)/P(n − 1) = μ/n` shows the shape: the probabilities rise
while `n < μ`, are equal at `n = μ − 1` and `n = μ` when `μ` is an integer,
and then fall ever faster. The spread is measured against the mean by
the *Fano factor*

    F = Var n / E n,

which is exactly 1 for every Poisson law. The course compares its light
sources at the same mean, `μ = 4` photons per window, so that only the
shape of the law differs; `statkit.Poisson(4.0)` is the laser.

**Example 2.7** (Coherent light of mean 4). The program prints the two
probabilities the chapter returns to, an empty window and ten or more
photons, sums the moments from the mass function, and lists the ratio
`P(n)/P(n − 1)`:

```text
--- Example 2.7: Coherent light of mean 4
Poisson(4): P(0) = 0.0183156   P(n >= 10) = sf(9) = 0.0081322
sum k P(k) = 4.000000000   sum (k - 4)^2 P(k) = 4.000000000   Fano = 1.000000
  n    P(n)        P(n)/P(n-1) = mu/n
  1    0.0732626   4.000000
  2    0.1465251   2.000000
  3    0.1953668   1.333333
  4    0.1953668   1.000000
  5    0.1562935   0.800000
```

An empty window has probability `e⁻⁴ = 1.83 %`, ten or more photons
0.81 %. The ratios fall as `4/n`, so 3 and 4 photons are equally likely
and the peak is flat there. Mean and variance are both 4. The module's `pdf` works in logarithms (`gammaln`), so it neither overflows nor loses the tail.

#### Mixed Intensities and the Law of Total Variance

A classical source need not be steady. Its intensity `I`, in expected
photons per window, can flicker or drift. Given `I` the count is Poisson,
but `I` is itself random, so the count's law is a *mixture*, the Poisson
law averaged over the law of `I`:

    P(n) = E[ e^{−ηI} (ηI)ⁿ/n! ],

with `η` the detector's *quantum efficiency*, the probability that an
arriving photon is counted. The scatter the flicker adds follows from
the *law of total variance*: for any `X` and `Y`,

    Var X = E(Var(X | Y)) + Var(E(X | Y)).

The total scatter is the average scatter within each value of `Y` plus the
scatter of the averages between values. It is the split of an analysis of
variance between and within groups, or the parallel-axis theorem: a
body's moment of inertia is its moment about the centre of mass plus that
of its mass concentrated at the centre (proof in Exercise 2.7).

For photons, given `I` the count has mean and variance `ηI`, so
`E(Var(n | I)) = E n` and `Var(E(n | I)) = η² Var I`:

    Var n = E n + η² Var I ≥ E n.

This is *Mandel's formula* (Mandel 1959). Every classical source has
`F ≥ 1`: Poisson scatter is a floor, and intensity fluctuations only add.
The excess `Q = F − 1` is *Mandel's Q parameter* (Mandel 1979); `Q < 0`,
light more regular than Poisson, is a signature no fluctuating classical
wave can produce.

**Example 2.8** (A blinking source and the law of total variance). A
source spends half the windows at intensity 2 and half at 6, so `E I = 4`
and `Var I = 4`. The program sums the mixture's mass function for `η = 1`
and `η = ½`, compares with Mandel's formula, and simulates 200,000 windows
(seed 208):

```text
--- Example 2.8: A blinking source and the law of total variance
eta = 1.0: E n = 4.000000  Var n = 8.000000  (E n + eta^2 Var I = 8.000000)  Fano 2.0000
eta = 0.5: E n = 2.000000  Var n = 3.000000  (E n + eta^2 Var I = 3.000000)  Fano 1.5000
200000 simulated windows (seed 208): mean 3.9992, variance 8.0147
```

With perfect detection the variance is `4 + 4 = 8`, half shot noise and
half blinking, and `F = 2`. Halving the efficiency halves the shot-noise
term but quarters the intensity term, so `F` falls to 1.5: a lossy detector
hides intensity fluctuations, as [§2.2.3](#223-sub-poissonian-light-and-loss)
makes exact. The simulated variance, 8.015, is within three standard
errors of 8.

#### Exercises

**Exercise 2.7.** Prove the law of total variance. Then show that a random
sum `X` of `N` independent terms of mean `m` and variance `v` has
`Var X = v E N + m² Var N`.

<details><summary>Answer</summary>

Take expectations of `Var(X | Y) = E(X² | Y) − (E(X | Y))²` to get
`E Var(X | Y) = E X² − E((E(X | Y))²)`. Since `E(E(X | Y)) = E X`,
`Var(E(X | Y)) = E((E(X | Y))²) − (E X)²`. The sum is `Var X`. For the
random sum, `E(X | N) = mN` and `Var(X | N) = vN`, so
`Var X = v E N + m² Var N`. With Bernoulli terms this is the thinning
result of [§2.2.3](#223-sub-poissonian-light-and-loss).

</details>

**Exercise 2.8.** A source's intensity is uniform on `[0, 8]` photons per
window, with `η = 1`. Find the mean, variance and Fano factor of the count.

<details><summary>Answer</summary>

`E I = 4` and `Var I = 64/12 = 16/3`, so `Var n = 28/3 = 9.3333` and
`F = 7/3 = 2.3333`, as the program's numerical mixture confirms.

</details>

**Exercise 2.9.** The `z` count of 1000 qubit shots has Fano factor
`q = 0.25`. Is that evidence of nonclassical light?

<details><summary>Answer</summary>

No. Any binomial count with a fixed number of trials has `F = q < 1`; a
coin tossed 1000 times is under-dispersed too. Mandel's formula concerns
photon counts of a field whose count, given its intensity, is Poisson. A
sub-Poissonian *photon* count is nonclassical because no intensity law
can produce it; a sub-Poissonian count of anything else proves nothing.

</details>

### 2.2.2 Thermal Light

A lamp, a star or a hot gas emits *thermal* light, the light of
blackbody radiation (the quantum mechanics book, §1.1). Filtered to a
single mode, its count is very different from the laser's, for the same
reason that receiver noise is Rayleigh.

#### An Exponential Intensity

Thermal light is the sum of the fields of an enormous number of
independent atoms with random phases. As for receiver noise, a sum of
many small random phasors is circular complex Gaussian, and [Chapter 1](01-probability-born-rule.md#131-complex-noise-and-the-rayleigh-envelope)
showed that its power is exponential. For light, power in one mode is
intensity, so a single thermal mode has `p(I) = e^{−I/μ}/μ`. *Thermal
light is to photon counting what receiver noise is to radar*: in both the
field is a random walk of many phasors and the power is exponential.

The count is the Poisson law mixed over this intensity, and the integral
is a Gamma integral, `∫₀^∞ xⁿ e^{−ax} dx = n!/a^{n+1}`:

    P(n) = ∫₀^∞ (e^{−x} xⁿ/n!) (e^{−x/μ}/μ) dx
         = (1/(μ n!)) · n!/(1 + 1/μ)^{n+1} = μⁿ/(1 + μ)^{n+1}.

This geometric law is the *Bose–Einstein* law, also the occupation law of
one mode of a Bose gas behind Planck's formula. Each extra photon costs
the same factor `μ/(1 + μ)`, so the most probable count is always zero.
Mandel's formula gives `Var n = μ + Var I = μ + μ²`, since an exponential
has variance equal to its squared mean: at `μ = 4`, variance 20 and
`F = 5`. Its pgf is the geometric series `1/(1 + μ − μs)`
(Exercise 2.10). Several independent modes, `M` of them, average out the
intensity: the count becomes negative binomial with `F = 1 + μ/M`, tending
to Poisson (Exercise 2.12).

**Example 2.9** (Thermal light from an exponential intensity). The
program integrates the Poisson law against the exponential intensity with
`scipy.integrate.quad` and compares with `statkit.BoseEinstein(4.0).pdf`:

```text
--- Example 2.9: Thermal light from an exponential intensity
  n    integral of Poisson x exponential    mu^n/(1 + mu)^(n+1)
  0    0.2000000000                         0.2000000000
  1    0.1600000000                         0.1600000000
  5    0.0655360000                         0.0655360000
  10   0.0214748365                         0.0214748365
  20   0.0023058430                         0.0023058430
sum k P(k) = 4.000000000   variance = 20.000000000   Fano = 5.000000   (mu + mu^2 = 20)
```

The quadrature reproduces `μⁿ/(1 + μ)^{n+1}` from 0.2 at `n = 0` to 0.0023
at `n = 20`. The factor 0.8 per photon falls slowly compared with the
Poisson law's `4/n`: the heavy tail that thermal light is known for.

#### Same Mean, Different Light

Three sources of mean 4 now stand side by side: coherent light,
`Poisson(4)`, with `F = 1`; thermal light, `BoseEinstein(4)`, with `F = 5`;
and the *number state* `|8⟩`, a pulse of exactly eight photons, seen with
efficiency ½, which is `Binomial(8, ½)`
([§2.2.3](#223-sub-poissonian-light-and-loss)) with `F = ½`. They are
*Poissonian*, *super-Poissonian* and *sub-Poissonian*.

**Example 2.10** (Same mean, different light). The program draws 100,000
windows of each (seed 201), checks each law against `scipy.stats`, and
checks each sample mean and variance within three standard errors; the
standard error of a sample variance is `√((μ₄ − σ⁴)/n)`, with the fourth
central moment `μ₄` summed from the mass function:

```text
--- Example 2.10: Same mean, different light
  light                            var   Fano  P(0)       P(n >= 10)   sample mean  sample var
  coherent (Poisson)                4.0  1.00  0.0183156  0.0081322      3.998       4.001
  thermal (Bose-Einstein)          20.0  5.00  0.2000000  0.1073742      4.001      19.978
  Fock |8>, eta = 1/2 (binomial)    2.0  0.50  0.0039063  0.0000000      4.001       2.024
  thermal/coherent: empty windows 10.92, windows with n >= 10: 13.2
```

All three samples have mean 4.00, and their variances, 4.0, 20.0 and 2.0,
make the Fano factors visible. The tails tell the lights apart far better
than the means. Thermal light leaves 20 % of windows empty, `e⁴/5 = 10.92`
times as many as coherent light, and puts 10.7 % at ten photons or more,
13.2 times as many. The number state never gives ten, having only eight,
and leaves `2⁻⁸ = 0.4 %` of windows empty. If a counting record is a photograph of the light, the mean is its average grey level and the tails are the picture.

#### Exercises

**Exercise 2.10.** Derive the Bose–Einstein pgf `G(s) = 1/(1 + μ − μs)`,
and from it the mean `μ` and variance `μ + μ²`.

<details><summary>Answer</summary>

`G(s) = Σₙ μⁿsⁿ/(1 + μ)^{n+1} = (1/(1 + μ))/(1 − μs/(1 + μ)) = 1/(1 + μ − μs)`.
Then `G′(1) = μ` and `G″(s) = 2μ²/(1 + μ − μs)³`, so `G″(1) = 2μ²` and the
variance is `2μ² + μ − μ² = μ + μ²`.

</details>

**Exercise 2.11.** Without the program, compute `P(n ≥ 10)` for thermal
and coherent light of mean 4, and their ratio.

<details><summary>Answer</summary>

For the geometric law `P(n ≥ 10) = (μ/(1 + μ))^{10} = 0.8^{10} = 0.1073742`:
ten photons in a row each cost a factor 0.8. For Poisson,
`1 − Σ_{j<10} e⁻⁴4ʲ/j! = 0.0081322`. The ratio is 13.20.

</details>

**Exercise 2.12.** A detector sees two independent thermal modes of mean 2
each. Find the probability of an empty window and the variance, and show
that `M` modes of total mean `μ` give `F = 1 + μ/M`.

<details><summary>Answer</summary>

Each mode is empty with probability `1/(1 + 2) = 1/3`, so
`P(0) = 1/9 = 0.111111`. The pgf is the product `(1/(3 − 2s))²`, the
negative binomial law `nbinom(2, 1/3)`, with variance
`2 × (2 + 4) = 12`. In general the total intensity of `M` modes of mean
`μ/M` is `Gamma(M, μ/M)` with `Var I = μ²/M`, so Mandel's formula gives
`Var n = μ + μ²/M` and `F = 1 + μ/M`: many modes make a steady beam.

</details>

### 2.2.3 Sub-Poissonian Light and Loss

Light more regular than Poisson cannot come from a classical wave; it is
a quantum resource, and a fragile one. Binomial thinning shows both.

#### Number States and Binomial Detection

A *number state* `|N⟩` holds exactly `N` photons; a perfect detector
counts `N` every time, with `F = 0`. A real detector registers each
photon independently with efficiency `η`, so given `n` arriving photons
the count is `Binomial(n, η)`. This random deletion of events is *binomial
thinning*. For `|8⟩` and `η = ½` the count is `Binomial(8, ½)`: mean 4,
variance 2, `F = ½`, Mandel `Q = −½`.

On pgfs thinning is a substitution. Each photon becomes an indicator with
pgf `1 − η + ηs`, so

    G_out(s) = E (1 − η + ηs)ⁿ = G_in(1 − η + ηs).

| input light | input pgf `G_in(s)` | detected pgf | detected law |
|---|---|---|---|
| coherent, mean `μ` | `e^{μ(s−1)}` | `e^{ημ(s−1)}` | Poisson(`ημ`) |
| thermal, mean `μ` | `1/(1 + μ − μs)` | `1/(1 + ημ − ημs)` | Bose–Einstein(`ημ`) |
| number state `|N⟩` | `s^N` | `(1 − η + ηs)^N` | Binomial(`N`, `η`) |

Laser light stays laser light and lamp light stays lamp light, only
weaker; the number state alone changes character.

**Example 2.11** (A number state through a lossy detector). The program
applies the thinning sum `Σₙ P(n) C(n, m) ηᵐ(1 − η)^{n−m}` to the point
mass at `n = 8`:

```text
--- Example 2.11: A number state through a lossy detector
  m      thinned |8>     Binomial(8, 1/2)
  0      0.00390625      0.00390625
  1      0.03125000      0.03125000
  2      0.10937500      0.10937500
  3      0.21875000      0.21875000
  4      0.27343750      0.27343750
  5      0.21875000      0.21875000
  6      0.10937500      0.10937500
  7      0.03125000      0.03125000
  8      0.00390625      0.00390625
mean 4.0, variance 2.0, Fano 0.50, Mandel Q = -0.50
```

The thinned state is the symmetric binomial law `C(8, m)/256`, peaked at
4 with probability 0.273 and with variance half its mean: the photons of
a number state are more evenly spaced than raindrops, and no Poisson
count is this narrow.

#### Loss Pulls Every Light Toward Poisson

The law of total variance gives the Fano factor after thinning. Given
`n`, the count has mean `ηn` and variance `η(1 − η)n`, so
`E m = η E n` and `Var m = η(1 − η)E n + η² Var n`. Dividing,

    F′ = (1 − η) + ηF = 1 + η(F − 1).

Loss shrinks the distance of `F` from 1 in proportion to the efficiency:
Poisson is a fixed point and every other count is pulled toward it, and
Mandel's `Q` is multiplied by `η`. A random sieve that keeps each photon
with probability `η` erases whatever pattern the photons arrived in,
bunched or evenly spaced, and leaves the independent arrivals of a
Poisson stream.

**Example 2.12** (Loss pulls every light toward Poisson). For the three
lights of mean 4 the program thins the mass function at four efficiencies
and checks `F′ = 1 + η(F − 1)`:

```text
--- Example 2.12: Loss pulls every light toward Poisson
  source              F       eta = 1      eta = 0.5    eta = 0.25   eta = 0.1
  coherent, mu = 4    1.00        1.0000       1.0000       1.0000       1.0000
  thermal, mu = 4     5.00        5.0000       3.0000       2.0000       1.4000
  Fock |8>            0.00        0.0000       0.5000       0.7500       0.9000
```

Coherent light keeps `F = 1`; thermal light falls as `1 + 4η`, to 1.4 at
10 %; the number state, perfectly regular before detection, gives
`F′ = 1 − η`. An experiment that sets out to show sub-Poissonian light
needs efficient detection: at 10 % the signature `Q = −0.1` is a 10 %
effect on the variance, and the standard error of a measured Fano factor
(`fano_factor` in [Chapter 5](05-order-statistics.md#512-the-delta-method-and-the-fano-factor)) decides how many windows are needed to see
it.

#### Exercises

**Exercise 2.13.** Thermal light of mean 4 is detected with `η = 0.25`.
Show that binomial thinning maps Bose–Einstein(`μ`) to
Bose–Einstein(`ημ`), and give the detected Fano factor.

<details><summary>Answer</summary>

Replacing `s` by `1 − η + ηs` in `1/(1 + μ − μs)` gives
`1/(1 + ημ − ημs)`, the pgf of Bose–Einstein(`ημ`). The detected mean is 1
and `F = 1 + ημ = 2`: losses reduce the excess noise but never remove
it. The program's numerical thinning finds Bose–Einstein(1) to `10⁻¹²`.

</details>

**Exercise 2.14.** An experiment wants `Q < −0.4` from `|8⟩`. What
detector efficiency does it need?

<details><summary>Answer</summary>

Before detection `Q = −1`, so `Q′ = −η` and `η` must exceed 0.4; the
program finds `Q = −0.4000` at `η = 0.4` and `−0.5000` at `0.5`. Every
number state has `Q = −1`, so the answer does not depend on `N`.

</details>

**Exercise 2.15.** Explain why a negative `Q` is evidence of
nonclassical light, and why it is hard to observe.

<details><summary>Answer</summary>

For a classical field `Q = η² Var I/E n ≥ 0` for every intensity law, so a
negative `Q` excludes every classical description at once. It is hard to
observe because every loss in the optics and detector multiplies `Q` by
the transmission, and a small `Q` must be told apart from the scatter of
a sample variance.

</details>

## 2.3 Noise and Echo: Chi-Square, Gamma and Rice

The radar measures levels, not counts, and their laws descend from the
Gaussian by squaring and adding. This sub chapter follows that family
tree to the χ² and Gamma laws of noise power, then adds a steady echo,
which turns the Rayleigh envelope into the Rice envelope and the
detection probability into the Marcum function.

### 2.3.1 Gaussian, Chi-Square and Gamma Laws

Receiver noise is Gaussian because it sums the agitation of an enormous
number of electrons, each contributing a little; [Chapter 3](03-limit-theorems.md#32-the-central-limit-theorem) makes that the
central limit theorem. Here the Gaussian is given, and squared.

#### Squares of Gaussians

A *Gaussian* (*normal*) variable `N(m, σ²)` has density
`p(x) = e^{−(x − m)²/(2σ²)}/√(2πσ²)`; `N(0, 1)` is the standard normal.
Squaring maps both `x = ±√y` to `y`, and [Chapter 1](01-probability-born-rule.md#123-change-of-variables)'s change of variables
on each branch, with `|dx/dy| = 1/(2√y)`, gives

    p(y) = 2 · (e^{−y/2}/√(2π)) · 1/(2√y) = y^{−1/2} e^{−y/2}/√(2π),     y > 0,

the *χ² law with one degree of freedom*. It belongs to the *Gamma family*:
shape `k > 0`, scale `s > 0`, density
`p(x) = x^{k−1} e^{−x/s}/(Γ(k) sᵏ)`, mean `ks`, variance `ks²`. With
`k = ½`, `s = 2` and `Γ(½) = √π` it is the density above.

At fixed scale the family is closed under addition. The *moment
generating function* `E e^{tX}` of Gamma(`k`, `s`) is `(1 − st)^{−k}`, and
that of an independent sum is the product, as for pgfs, so shapes add.
The sum of `k` squared standard normals is therefore

    χ²_k = X₁² + … + X_k² ~ Gamma(k/2, 2),

with mean `k` and variance `2k`; the *degrees of freedom* count the
Gaussians that went in.

**Example 2.13** (Squares of Gaussians). The program draws 200,000 sums
of `k = 1, 2, 4` squared standard normals (seed 214), and checks
`scipy.stats.chi2` against the Gamma densities and the change of
variables:

```text
--- Example 2.13: Squares of Gaussians
  k    law of sum of k squared N(0,1)   sample mean   sample var    (k, 2k)
  1    chi-square(1) = Gamma(0.5, 2)    1.0009        1.9849       (1, 2)
  2    chi-square(2) = Gamma(1, 2)      2.0053        4.0413       (2, 4)
  4    chi-square(4) = Gamma(2, 2)      3.9928        7.9726       (4, 8)
```

The sample moments match `k` and `2k` within three standard errors. The variance of `χ²₁` is twice its squared mean: squaring a Gaussian gives mostly small values with occasional large ones.

#### The Noise-Power Threshold

The course's receiver noise is `z = I + iQ` with independent
`I, Q ~ N(0, σ²)`, `σ² = ½`, so the noise power `E|z|² = 1`. With noise power 1, as everywhere in the book, an SNR is simply a signal power. In units of `σ`,
`(I/σ)² + (Q/σ)²` is `χ²₂`, so

    |z|² = χ²₂/2 ~ Gamma(1, 1) = Exponential(1),

the unit exponential that [Chapter 1](01-probability-born-rule.md#131-complex-noise-and-the-rayleigh-envelope) found by changing to polar
coordinates; geometry and the χ² family agree. The power exceeds `T`
with probability `e^{−T}`, so the threshold for `P_fa` is

    T = ln(1/P_fa),

13.8155 for `10⁻⁶`. An envelope detector compares `|z|` with `√T`, which
is the same test, since squaring is monotone on `r ≥ 0` (Exercise 2.21).
The radar engineering book, §4.3.2, sets the same threshold from the
Rayleigh envelope.

**Example 2.14** (The noise-power threshold). The program computes `T`
as `ln 10⁶`, as `statkit.Exponential(1).isf(1e-6)` and from the `χ²₂`
survival function, then counts exceedances in two million samples of
`statkit.complex_noise` (seed 215):

```text
--- Example 2.14: The noise-power threshold
T = ln(1/P_fa) = 13.8155; chi-square(2) sf at 2T = 1.000e-06; Exponential(1).isf(1e-6) = 13.8155
envelope threshold sqrt(T) = 3.716922 = 5.2565 sigma; Rayleigh sf there = 1.000e-06
2000000 noise samples (seed 215): mean power 1.0000; above ln 1e3: 0.001010; above T: 1
```

The envelope threshold, 3.716922, is 5.2565 times the per-quadrature
standard deviation, the "5.26σ" of radar folklore. The `10⁻³` threshold
is exceeded by 0.101 % of the cells, within the Monte Carlo scatter. At
`10⁻⁶` the expected number of exceedances is 2 and the simulation found 1.
That count is Poisson(2), the law of [§2.1.2](#212-the-poisson-limit),
and 1 is one of its two most probable values: checking a `10⁻⁶` threshold
by simulation needs far more than `10⁶` samples, the problem importance
sampling solves in [Chapter 4](04-monte-carlo.md#43-importance-sampling).

#### Noncoherent Integration and the Gamma Threshold

Summing the powers of `N` pulses before thresholding averages down the
noise; the radar engineering book, §4.4.2, calls this *noncoherent
integration*. The sum of `N` unit exponential powers is `Gamma(N, 1)`,
because shapes add, and twice the sum is `χ²_{2N}`. Its survival function
is the *regularized upper incomplete gamma function*

    P(Gamma(N, 1) > t) = Q(N, t) = (1/Γ(N)) ∫_t^∞ x^{N−1} e^{−x} dx,

whose inverse in `t` (`scipy.special.gammainccinv`) gives the threshold;
the module's `statkit.Gamma(N, 1.0).isf(p_fa)` calls it. (`Gamma(shape,
scale)` belongs to [Chapter 3](03-limit-theorems.md)'s part of the module, and its second argument
is a scale, not a rate.)

For integer `N` the tail links back to counting. Integrating by parts
`N − 1` times,

    Q(N, t) = e^{−t} Σ_{j=0}^{N−1} tʲ/j! = P(Poisson(t) ≤ N − 1).

The Poisson process explains it: if events occur at unit rate, the
waiting time to the `N`-th is a sum of `N` exponential gaps,
`Gamma(N, 1)`, and it exceeds `t` exactly when fewer than `N` events have
occurred by `t`, a Poisson(`t`) count. Noise power and photon counts are
two views of one random process. The same averaging appears in light: a
detector that sees `M` thermal modes receives a Gamma intensity and a
count closer to Poisson (Exercise 2.12).

**Example 2.15** (Thresholds for N integrated pulses). The program
computes the threshold for `N = 1, 2, 4, 8` with `statkit.Gamma(N).isf`,
checks it with the Poisson sum and with half the `χ²_{2N}` quantile, and
expresses it per pulse:

```text
--- Example 2.15: Thresholds for N integrated pulses
  N    threshold T_N    T_N/N    in dB per pulse   Poisson check P(Poisson(T_N) <= N-1)   chi2(2N).isf/2
  1     13.815511      13.8155   11.404           1.000000e-06                         13.815511
  2     16.688421       8.3442    9.214           1.000000e-06                         16.688421
  4     21.350457       5.3376    7.273           1.000000e-06                         21.350457
  8     29.162195       3.6453    5.617           1.000000e-06                         29.162195
```

The threshold grows more slowly than `N`: per pulse it falls from 13.8 to
3.65, from 11.40 dB to 5.62 dB above the mean noise power. Averaging
narrows the noise law, so a lower per-pulse threshold keeps the same
`P_fa` and a weaker target can cross it. This narrowing is the law of
large numbers of [Chapter 3](03-limit-theorems.md#31-the-law-of-large-numbers), which also shows how badly a Gaussian
approximation does here (Exercise 2.18).

#### Exercises

**Exercise 2.16.** Ten pulses are integrated noncoherently. Find the
power threshold for `P_fa = 10⁻⁶` on their sum, relate it to `χ²₂₀`, and
give the threshold per pulse in dB.

<details><summary>Answer</summary>

The sum is `Gamma(10, 1)`, so `T₁₀ = Q⁻¹(10, 10⁻⁶) = 32.710341`, with `Q`
the regularized upper incomplete gamma function. Twice the sum is `χ²₂₀`,
so `T₁₀` is half the `χ²₂₀` quantile; the program confirms the `χ²₂₀`
survival function at `2T₁₀` is `10⁻⁶`. Per pulse, `3.2710 = 5.15 dB`,
against 11.40 dB for one pulse.

</details>

**Exercise 2.17.** Prove `Q(N, t) = e^{−t} Σ_{j<N} tʲ/j!` for integer `N`
by integration by parts.

<details><summary>Answer</summary>

`∫_t^∞ x^{N−1}e^{−x} dx = t^{N−1}e^{−t} + (N − 1)∫_t^∞ x^{N−2}e^{−x} dx`, so
`Q(N, t) = e^{−t}t^{N−1}/(N − 1)! + Q(N − 1, t)` with `Q(1, t) = e^{−t}`.
Unrolling the recursion gives the sum.

</details>

**Exercise 2.18.** A designer replaces `Gamma(10, 1)` by a Gaussian with
the same mean and variance, 10 and 10, and sets the threshold `10 + z√10`
with `z = 4.7534`, the Gaussian `10⁻⁶` point. What is the true `P_fa`?

<details><summary>Answer</summary>

The threshold is `25.0316`, well below 32.7103, and the true `P_fa` there
is `Q(10, 25.0316) = 2.169 × 10⁻⁴`, 217 times the design. The Gaussian has
the right mean and variance but too light a right tail; [Chapter 3](03-limit-theorems.md#33-large-deviations-where-the-sum-remembers)
quantifies this with the Berry–Esseen bound and large deviations.

</details>

### 2.3.2 The Rice Envelope and the Marcum Function

Noise alone sets the threshold. A target adds a steady phasor, and the
law of the sum decides whether the threshold is crossed.

#### A Steady Phasor in Noise

A steady target adds a phasor `ν e^{iθ}` to the noise, so with noise
power 1 the SNR is `S = ν²`. Circular noise is unchanged by rotation, so
set `θ = 0`: `I ~ N(ν, σ²)` and `Q ~ N(0, σ²)`, independent. In polar
coordinates, with `dI dQ = r dr dφ`,

    p(r, φ) = (r/(2πσ²)) e^{−(r² + ν²)/(2σ²)} e^{(rν/σ²) cos φ}.

Unlike noise alone, this does not factorize: the phase prefers to point
along the signal. The integral `I₀(x) = (1/2π)∫₀^{2π} e^{x cos φ} dφ`,
the modified Bessel function, removes the phase and leaves the *Rice
density* (Rice 1945):

    p(r) = (r/σ²) e^{−(r² + ν²)/(2σ²)} I₀(rν/σ²),     r ≥ 0.

At `ν = 0` it is Rayleigh. The Rayleigh envelope is the length of a
two-step random walk, one step in I and one in Q; the Rice envelope is the
same walk started from the tip of the signal phasor. At high SNR the
envelope is nearly Gaussian about `ν` with variance `σ²`: the in-phase
noise dominates and the quadrature noise only adds `Q²/(2ν)` on average
(Exercise 2.19).

`statkit.Rice(nu, sigma)` evaluates the density with the scaled Bessel
function `i0e(x) = e^{−x}I₀(x)`, which cannot overflow at high SNR. Its
mean is the Laguerre form

    E r = σ √(π/2) L_{1/2}(−ν²/(2σ²)),     L_{1/2}(x) = e^{x/2} [(1 − x) I₀(−x/2) − x I₁(−x/2)],

and its variance follows from `E r² = 2σ² + ν²`.

**Example 2.16** (The Rice envelope of a steady echo). At `S = 20.8137`
(13.18 dB), the SNR the next example finds for `P_d = 0.9`, the program
checks the density against the phase integral and `scipy.stats.rice`, and
the moments against numerical integrals:

```text
--- Example 2.16: The Rice envelope of a steady echo
SNR 20.8137 (nu = 4.562202, sigma = 1/sqrt(2))
mean: Laguerre closed form 4.617341994, integral of r p(r) 4.617341994, nu + sigma^2/(2 nu) = 4.617000
variance: 2 sigma^2 + nu^2 - mean^2 = 0.493839, integral 0.493839, high-SNR limit sigma^2 = 0.5
peak of p(r) on a fine grid at r = 4.60
```

The Laguerre mean matches the integral to nine digits, and `ν + σ²/(2ν)`
is already within `3.4 × 10⁻⁴`. The variance, 0.4938, is close to
`σ² = ½`: a strong echo's envelope scatters like the in-phase noise alone.

#### The Marcum Q Function

The detection probability is the Rice survival function at `√T`. In
units of `σ`, with `a = ν/σ` and `b = √T/σ`, this is the *first-order
Marcum Q function* (Marcum 1960),

    Q₁(a, b) = ∫_b^∞ x e^{−(x² + a²)/2} I₀(ax) dx,     P_d = Q₁(√(2S), √(2T)).

In the χ² view, `2|z|² = (I/σ)² + (Q/σ)²` is a sum of two unit-variance
squared Gaussians, one with mean `ν/σ`: the *noncentral χ² law* with 2
degrees of freedom and *noncentrality* `2S`. `statkit.marcum_q(a, b)`
evaluates it so, as `scipy.stats.ncx2.sf(b**2, 2, a**2)`. A third route,
the classical Bessel series

    Q₁(a, b) = e^{−(a² + b²)/2} Σ_{k=0}^∞ (a/b)ᵏ I_k(ab),

serves the program as an independent check. `statkit.required_snr_db(p_d, p_fa)`
inverts `P_d` for the SNR in dB with Brent's method, a bracketing root
finder, on −10 to 40 dB.

**Example 2.17** (The steady target and the Marcum function). The program
finds the SNR for `P_d = 0.9` at `P_fa = 10⁻⁶` and evaluates `P_d` with
`marcum_q`, with the integral of `Rice.pdf` above `√T`, and with the
Bessel series (using the scaled `ive`):

```text
--- Example 2.17: The steady target and the Marcum function
steady target needs 13.1835 dB = 20.8137 for P_d = 0.9 at P_fa = 1e-6
Q1(sqrt(2 S), sqrt(2 T)) = Q1(6.4519, 5.2565) = 0.9000000000
integral of the Rice pdf above sqrt(T)   = 0.9000000000
Bessel series exp(-(a^2+b^2)/2) sum (a/b)^k I_k(ab) = 0.9000000000
```

The steady target needs 13.18349 dB, the value the radar engineering book
derives in §4.3.3 and uses in every radar equation; the three evaluations
agree to ten digits. The steady target is Swerling case 0, the reference
for the fluctuating targets of
[§2.4.1](#241-swerling-targets-as-chi-square-snrs).

#### The Detection Curve

`P_d` against SNR at fixed `P_fa` is the *detection curve*. Its shape
matters more than any one point: it says how much margin buys how much
reliability.

**Example 2.18** (The steady-target detection curve). The program
evaluates `P_d` at `P_fa = 10⁻⁶` from 6 to 17 dB by both routes, and the
SNR for `P_d = 0.5`:

```text
--- Example 2.18: The steady-target detection curve
  SNR (dB)   P_d (Marcum)    P_d (Bessel series)
    6.0      0.010564        0.010564
    9.0      0.122825        0.122825
   11.0      0.444041        0.444041
   13.0      0.874441        0.874441
   15.0      0.997225        0.997225
   17.0      0.999999        0.999999
P_d = 0.5 at 11.24 dB; P_d = 0.9 at 13.18 dB: 1.94 dB from a coin toss to 90 %
```

The curve is a cliff. From 6 to 15 dB, `P_d` climbs from 1 % to 99.7 %,
and 1.94 dB, a factor 1.56 in power, takes a target from a coin toss to
90 %. It is a road that is solid above a certain SNR and gone below it:
the radar does not see a target "a little" at 6 dB. The steepness comes
from the Rice law's fixed width `σ`: once its centre `ν` passes `√T`,
almost all its mass follows.

#### Exercises

**Exercise 2.19.** Show that at large `ν` the Rice envelope has mean
`≈ ν + σ²/(2ν)` and variance `≈ σ²`, and check with
`statkit.Rice(30.0, 1/√2)`.

<details><summary>Answer</summary>

`r = √((ν + n_I)² + n_Q²) ≈ ν + n_I + n_Q²/(2ν)`, so `E r ≈ ν + σ²/(2ν)` and
`Var r ≈ Var n_I = σ²`. For `ν = 30`, `E r − ν = 0.008334` against
`σ²/(2ν) = 0.008333`, and `Var r = 0.499861`. (At `ν = 0` the program
checks `Rice(0, σ).pdf = Rayleigh(σ).pdf`.)

</details>

**Exercise 2.20.** What is `P_d` for a steady target of 10 dB at
`P_fa = 10⁻⁶`?

<details><summary>Answer</summary>

`Q₁(√20, √(2 ln 10⁶)) = 0.2480`, confirmed by the Bessel series: 3.18 dB
short of the 90 % point, the target is seen one scan in four.

</details>

**Exercise 2.21.** A colleague argues that envelope and square-law
detectors must have different `P_d`, since the Rayleigh and exponential
laws differ in shape. Answer the argument.

<details><summary>Answer</summary>

With one sample they are the same test: `r → r²` is increasing on
`r ≥ 0`, so `{|z| > √T} = {|z|² > T}` as events. A change of variables
changes densities, not the probabilities of corresponding events. They
differ only when several samples are combined, the "linear versus
square-law" question of the radar engineering book, §4.4.2.

</details>

## 2.4 Fluctuating Targets, Clutter and Confirmation

Real targets fade and glint, real clutter is spikier than noise, and a
real radar does not trust one detection. Each fact replaces a law of the
previous sub chapter by one with the same mean and a different tail, and
each changes the answer by a large factor.

### 2.4.1 Swerling Targets as Chi-Square SNRs

An aircraft's echo is the sum of reflections from engines, wing edges
and tail, each with its own phase, and a fraction of a degree of aspect
change reshuffles them. From scan to scan the SNR is random. Swerling
(1960) modelled it by χ² laws; the detection probability follows by
averaging the Marcum function over them.

#### Swerling 1: A Target That Looks Like Noise

Many comparable scatterers make a sum of many random phasors, so the
echo is circular Gaussian (the radar engineering book, §3.4.1) and its
power, the SNR `S`, is exponential with mean `S̄`: χ² with 2 degrees of
freedom. This is *Swerling case 1* when the SNR is redrawn each scan and
*case 2* when it changes each pulse; for one pulse they coincide.
`statkit.Swerling(case, mean_snr)` is the law of the per-scan SNR: a
point mass for case 0 (steady), exponential for cases 1 and 2,
`Gamma(2, S̄/2)` for cases 3 and 4. Its `detection_probability(p_fa)` is the
single-pulse square-law `P_d` with noise power 1.

Case 1 averages in one line. An exponential power with a uniform phase
*is* a circular Gaussian phasor of power `S̄`; adding independent circular
noise of power 1 gives a circular Gaussian of power `1 + S̄`, whose power
is exponential with that mean. Hence, with `e^{−T} = P_fa`,

    P_d = e^{−T/(1 + S̄)} = P_fa^{1/(1 + S̄)},     S̄ = ln P_fa / ln P_d − 1.

The fading target makes the noise look louder.

A transform gives the same result and will be needed for case 3. The
*Laplace transform* `E e^{−sY}` of a nonnegative variable, like the pgf,
turns mixtures into averages and independent sums into products. Given
`S`, the power `y` of signal plus unit noise has transform
`e^{−sS/(1+s)}/(1 + s)` (Exercise 2.24). Averaging over an exponential `S`,
with `E e^{−uS} = 1/(1 + S̄u)` at `u = s/(1 + s)`,

    E e^{−sy} = (1/(1 + s)) · 1/(1 + S̄s/(1 + s)) = 1/(1 + (1 + S̄)s),

the transform of an exponential of mean `1 + S̄`.

**Example 2.19** (Swerling 1 in closed form). At 13.18 dB, which gives a
steady target `P_d = 0.9`, the program evaluates the closed form, averages
`marcum_q` over `Swerling(1, S̄).pdf`, and solves for the SNR a Swerling 1
target needs for 0.9:

```text
--- Example 2.19: Swerling 1 in closed form
mean SNR 13.18 dB: P_fa^(1/(1 + S)) = 0.530815; Marcum averaged over the exponential = 0.530815
for P_d = 0.9: S = ln P_fa/ln P_d - 1 = 130.126 = 21.14 dB (root: 21.14 dB), loss 7.96 dB
```

At the steady target's SNR the fluctuating target is detected only 53 %
of the time, and for 90 % it needs 21.14 dB, 7.96 dB more: the
*fluctuation loss*. A mean SNR of 130 is needed so that the rare deep
fades still leave enough signal. The radar engineering book reaches the
same 21.14 dB in §3.4.2.

#### Swerling 3 by the Laplace Transform

One dominant scatterer among many small ones fluctuates less. Swerling
modelled it by the χ² law with 4 degrees of freedom of the same mean,
`p(S) = (4S/S̄²) e^{−2S/S̄}`, that is `Gamma(2, S̄/2)`, the average power of
two independent Gaussian phasors, with variance `S̄²/2`, half of case 1's.

With `θ = S̄/2`, `E e^{−uS} = (1 + θu)^{−2}`, and at `u = s/(1 + s)`,

    E e^{−sy} = (1 + s)/(1 + as)²,     a = 1 + S̄/2.

Splitting `1 + s = (1 + as)/a + (1 − 1/a)`,

    E e^{−sy} = (1/a) · 1/(1 + as) + (1 − 1/a) · 1/(1 + as)².

Both pieces are known transforms: Exponential(`a`) and `Gamma(2, a)`. So
`y` is a *mixture*, Exponential(`a`) with probability `1/a` and
`Gamma(2, a)` otherwise, and its tail at `T` mixes `e^{−T/a}` and
`e^{−T/a}(1 + T/a)`:

    P_d = e^{−T/a} [1 + (1 − 1/a) T/a] = e^{−T/(1 + S̄/2)} [1 + T (S̄/2)/(1 + S̄/2)²],

the case 3 formula of `Swerling.detection_probability`, now derived.

**Example 2.20** (Swerling 3 by the Laplace transform). The program
evaluates the closed form, the mixture's tail and the averaged Marcum
function at 13.18 dB, then simulates 400,000 echoes (seed 221) and
compares the sample mean of `e^{−0.05y}` with `(1 + s)/(1 + as)²`:

```text
--- Example 2.20: Swerling 3 by the Laplace transform
a = 1 + S/2 = 11.4068: mixture 0.0877 Exp(a) + 0.9123 Gamma(2, a)
P_d: closed form 0.626972, mixture tail 0.626972, Marcum averaged over chi-square(4) 0.626972
for P_d = 0.9: 17.30 dB, loss 4.11 dB
E exp(-0.05 y): simulated 0.42576, (1 + s)/(1 + a s)^2 = 0.42580
```

All three routes give 0.626972, and the simulated transform agrees within
three standard errors. At this SNR the power is a Gamma(2) law 91 % of the time; the exponential share `1/a` shrinks as the SNR grows. Case 3 needs 17.30 dB for 0.9, a fluctuation loss of 4.11 dB,
because its fades are shallower.

#### Simulating the Three Targets

A simulation that builds the echo from its parts checks the models
independently. Each trial draws a per-scan SNR (`Swerling.sample`), a
uniform phase and unit circular noise, and thresholds the power at
`T = ln 10⁶`. The fraction that cross is a binomial count over the
trials, with standard error `√(P_d(1 − P_d)/n)`: the law of
[§2.1.1](#211-the-binomial-law-of-spin-shots) again.

**Example 2.21** (Simulating the three targets). With 200,000 trials per
case (seed 202) at 13.18 dB:

```text
--- Example 2.21: Simulating the three targets
  mean SNR 13.18 dB, 200000 trials per case (seed 202)
    case  SNR law            P_d closed form   Monte Carlo   3 s.e.
    0     constant           0.900000          0.8996        0.0020
    1     chi-square(2)      0.530815          0.5303        0.0033
    3     chi-square(4)      0.626972          0.6281        0.0032
```

Each estimate is within three standard errors of its closed form. At one mean SNR the steady, Swerling 3 and Swerling 1 targets are detected 90 %, 63 % and 53 % of the time; only the law of the SNR differs.

#### Exercises

**Exercise 2.22.** What mean SNR does a Swerling 1 target need for
`P_d = 0.5` at `P_fa = 10⁻⁶`? Compare the fluctuation loss with that at
0.9.

<details><summary>Answer</summary>

`S̄ = ln P_fa/ln 0.5 − 1 = 18.9316`, or 12.77 dB. A steady target needs
11.24 dB (Example 2.18), so the loss is 1.53 dB, against 7.96 dB at 0.9:
fades cost most when a high `P_d` must survive the deep fades too.

</details>

**Exercise 2.23.** Compare the SNRs a steady and a Swerling 1 target need
for `P_d = 0.1` at `P_fa = 10⁻⁶`.

<details><summary>Answer</summary>

Steady 8.73 dB, Swerling 1 6.99 dB (`S̄ = ln 10⁻⁶/ln 0.1 − 1 = 5`):
fluctuation *helps* by 1.74 dB, because a weak target that sometimes
glints above its mean crosses more often than one that never does. The
loss changes sign between 0.1 and 0.5 (the radar engineering book,
§3.4.3).

</details>

**Exercise 2.24.** (a) Show that the power of a steady phasor of power `S`
in unit circular noise has Laplace transform `e^{−sS/(1+s)}/(1 + s)`.
(b) Give the Swerling 3 mixture weights at 13.18 dB.

<details><summary>Answer</summary>

(a) For one Gaussian `x ~ N(m, ½)`, completing the square gives
`E e^{−sx²} = e^{−sm²/(1+s)}/√(1 + s)`; the product over the two
quadratures, with `m² = S` and 0, is the result. (b) `a = 11.4068`, so
the weights are `1/a = 0.0877` and `0.9123`; the exponential component,
which carries the deep fades, has weight `1/a`, about `2/S̄` at high
SNR.

</details>

### 2.4.2 Weibull Clutter

Sea and land clutter at low grazing angles is spiky: a few cells hold strong echoes from wave crests or rocks.

#### A Stretched-Exponential Tail

The *Weibull law* of the clutter amplitude is
`P(A > a) = e^{−(a/b)^c}`, with *shape* `c` and *scale* `b`; `c = 2` is
Rayleigh, and the course's spiky clutter has `c = 1.5` (the radar
engineering book, §9.4.2, introduces the law with `c = 1`). The power has

    P(A² > t) = e^{−(t/b²)^{c/2}},

a *stretched exponential*: for `c < 2` the exponent grows more slowly than
`t`, and the tail decays more slowly than noise power's. The power moments
are `E A^{2j} = b^{2j} Γ(1 + 2j/c)`. A fair comparison fixes the mean power
at 1, so `b² Γ(1 + 2/c) = 1` and `b = 0.916452` for `c = 1.5`. The
threshold for `P_fa` is then

    t = b² (ln 1/P_fa)^{2/c},

which reduces to `ln(1/P_fa)` for `c = 2`. `statkit.Weibull(shape, scale)`
is the amplitude law; the square of its `isf` is the power threshold.

**Example 2.22** (Weibull clutter of unit mean power). The program checks
the unit mean power, computes the `10⁻⁶` threshold, and tabulates the
power tails of Rayleigh and Weibull clutter:

```text
--- Example 2.22: Weibull clutter of unit mean power
shape c = 1.5, scale b = 1/sqrt(Gamma(1 + 2/c)) = 0.916452; E A^2 = 1.000000000
power threshold for P_fa = 1e-6: b^2 (ln 1e6)^(2/c) = 27.8426 = 14.45 dB
Rayleigh (c = 2) threshold: 13.8155 = 11.40 dB; Weibull is +3.04 dB
   power x   P(power > x): Rayleigh   Weibull c = 1.5   ratio
    1.0000   3.6788e-01               3.1988e-01           0.8695
   10.0000   4.5400e-05               1.6456e-03            36.25
   13.8155   1.0000e-06               2.8361e-04            283.6
   27.8426   8.0935e-13               1.0000e-06        1.236e+06
```

The Weibull threshold, 27.8426, is 3.04 dB above the Rayleigh one. At `x = 1` the laws nearly agree (the Weibull law even has *fewer* values above the mean), but its tail is 36 times heavier at 10, 284 times at the Rayleigh threshold and over a million times at its own. Two crowds of the same average height, one with
a few basketball players: a doorway built for the first crowd's tallest
is too low for the second.

#### A Rayleigh Threshold in Spiky Clutter

A detector designed for noise sets `T = 13.8155`. In this clutter its
actual false-alarm probability is `e^{−(T/b²)^{0.75}} = 2.84 × 10⁻⁴`.

**Example 2.23** (A Rayleigh threshold in spiky clutter). The program
computes the leak and checks it with a million simulated clutter cells
(seed 203):

```text
--- Example 2.23: A Rayleigh threshold in spiky clutter
Rayleigh threshold T = 13.8155 in Weibull clutter: P_fa = 2.8361e-04 (284 times the design)
1000000 samples (seed 203): mean power 1.0007; P(> 1e-3 threshold) = 0.000975; P(> T) = 0.000266
```

The threshold lets through 284 times its design `P_fa`, and the simulation
confirms the mean power, the `10⁻³` exceedance and the leak within three
standard errors. A million-cell radar would see 284 false alarms per scan instead of one. The remedies come later:
estimating the clutter law (the Weibull estimators of [Chapter 6](06-maximum-likelihood.md#641-weibull-clutter)) and
setting the threshold from the data (the order-statistic CFAR of
[Chapter 5](05-order-statistics.md#533-order-statistic-cfar)).

#### Exercises

**Exercise 2.25.** Repeat the threshold computation for `c = 1`. How much
higher than Rayleigh is it, and what does a Rayleigh threshold leak?

<details><summary>Answer</summary>

`b² = 1/Γ(3) = ½`, so the threshold is `½(ln 10⁶)² = 95.4342`, 8.39 dB
above Rayleigh, as the radar engineering book, §9.4.2, states. The
Rayleigh threshold leaks `e^{−√(2T)} = 5.2134 × 10⁻³`, over five thousand
times the design value.

</details>

**Exercise 2.26.** For `c = 1.5` at unit mean power, compute the mean
amplitude and the standard deviation of the power, and compare with
Rayleigh noise.

<details><summary>Answer</summary>

`E A = bΓ(1 + 1/c) = 0.827323`, below the Rayleigh `σ√(π/2) = 0.886227`;
the power's standard deviation is `√(b⁴Γ(1 + 4/c) − 1) = 1.3529`, against
1. More mass near zero and more in the far tail at the same mean: a
heavier tail is paid for by a lighter middle.

</details>

**Exercise 2.27.** Two clutter models share the mean and variance of
power. Must a threshold set from one give the same `P_fa` in the other?

<details><summary>Answer</summary>

No. Low moments carry almost no weight at `10⁻⁶`, where the shape of the
far tail decides; two laws can agree in several moments and differ in
their `10⁻⁶` points by decibels. It is the failure of the Gaussian
approximation in Exercise 2.18.

</details>

### 2.4.3 M-of-N Confirmation

[Chapter 1](01-probability-born-rule.md#143-bayes-in-the-radar-what-an-alarm-means)'s Bayes computation found that one alarm in a million-cell
scan means a target only 47 % of the time. Trackers therefore confirm a
track only after repeated detections, and their number is a binomial
count.

#### A Binomial Tail as a Filter

An *M-of-N* rule confirms when at least `M` of `N` independent scans
detect. With per-scan probability `p`,

    P(confirm) = Σ_{j=M}^{N} C(N, j) pʲ q^{N−j},

which `statkit.m_of_n_probability(p, m, n)` sums; for 2-of-3,
`3p²q + p³ = 3p² − 2p³`. The rule is a filter with a sharp knee. For small
`p`, `P ≈ C(N, M)p^M`: the false-alarm probability is raised to the
`M`-th power. Near `p = 1` the miss probability is raised to a power
instead. Between, the curve crosses `P = p`; for 2-of-3,
`3p² − 2p³ − p = −p(2p − 1)(p − 1)` is positive exactly for `½ < p < 1`, so
confirmation helps a target with per-scan `P_d` above ½ and hurts one
below. The radar engineering book, §11.4.3, uses the rule to start
tracks.

**Example 2.24** (M-of-N confirmation is a binomial tail). The program
applies 2-of-3 and 3-of-5 to a steady target with `P_d = 0.9`, a Swerling
1 target at 13.18 dB (per-scan 0.531, scans independent) and noise at
`10⁻³` per scan:

```text
--- Example 2.24: M-of-N confirmation is a binomial tail
    per-scan p                  2-of-3      3-of-5
    target, P_d = 0.9            0.972      0.9914
    Swerling 1 at 13.18 dB      0.5462      0.5576
    noise, P_fa = 1e-3       2.998e-06   9.985e-09
    small-p approximations: C(3,2) p^2 = 3e-06, C(5,3) p^3 = 1e-08
```

The steady target rises from 0.9 to 0.972 and 0.991; noise falls from
`10⁻³` to `3.0 × 10⁻⁶` and `1.0 × 10⁻⁸`, near `3p²` and `10p³`. The
fluctuating target gains almost nothing, 0.531 to 0.546, being barely
above ½. A jury that must reach a majority over several hearings convicts
the clearly guilty more surely and the clearly innocent almost never,
but adds little in an ambiguous case.

#### The Mean Is Not the Distribution

The chapter has met one lesson four times: two laws given the same mean
disagreed by a large factor in the quantity that mattered, which lay in a
tail.

**Example 2.25** (The mean is not the distribution). The program collects
the four comparisons:

```text
--- Example 2.25: The mean is not the distribution
  matched mean                            quantity              ratio or value
  thermal vs coherent light, mean 4       P(n = 0)              10.9x
  thermal vs coherent light, mean 4       P(n >= 10)            13.2x
  Weibull vs Rayleigh clutter, power 1    P(power > ln 1e6)     284x
  Swerling 1 vs steady target, 13.18 dB  P_d                   0.53 vs 0.90
```

Thermal and coherent light differ by 10.9 in empty windows and 13.2 in
windows of ten or more; Weibull clutter passes 284 times the false alarms;
a Swerling 1 target is detected 53 % of the time instead of 90 %, because
of the lower tail of its SNR, its deep fades. Matching the mean and
missing the shape is not slightly wrong but wrong by an order of
magnitude, because a probability far from the centre is exponentially
sensitive to the shape. [Chapter 3](03-limit-theorems.md#33-large-deviations-where-the-sum-remembers) asks when a sum forgets the shape of
its parts, so that a Gaussian suffices, and finds that the tail is where
it remembers.

#### Exercises

**Exercise 2.28.** With `N = 5` scans and `P_fa = 10⁻³` per scan, what is
the smallest `M` that keeps the false-track probability below `10⁻⁹`?
What does a target with `P_d = 0.9` get?

<details><summary>Answer</summary>

3-of-5 passes noise with `C(5, 3)p³ ≈ 9.985 × 10⁻⁹`, ten times too much; 4-of-5
gives `4.996 × 10⁻¹²`. The target passes 4-of-5 with
`5p⁴q + p⁵ = 0.91854`: another factor 2000 against false tracks costs the
target 7 % against 3-of-5.

</details>

**Exercise 2.29.** Show that 3-of-5 confirms with probability exactly ½
at `p = ½`, and compute it at `p = 0.6`.

<details><summary>Answer</summary>

At `p = ½` the count is symmetric about 2.5, so "at least 3" and "at most
2" are complementary and equally likely. At 0.6,
`10 × 0.216 × 0.16 + 5 × 0.1296 × 0.4 + 0.07776 = 0.68256`. Every majority
rule with odd `N` has its fixed point at ½.

</details>

**Exercise 2.30.** In [Chapter 1](01-probability-born-rule.md#143-bayes-in-the-radar-what-an-alarm-means)'s base-rate problem (one target in `10⁶`
cells, `P_d = 0.9`, `P_fa = 10⁻⁶`), one alarm means a target with
probability 0.4737. What does a 2-of-3 confirmation with independent
scans give? Use `statkit.bayes_posterior`.

<details><summary>Answer</summary>

The confirmation probabilities are 0.972 for the target and
`3p² − 2p³ ≈ 3.0 × 10⁻¹²` for an empty cell, and Bayes' theorem gives
0.99999691. The likelihood ratio has grown from `9 × 10⁵` to
`3.2 × 10¹¹`, and a coin toss has become a near certainty. [Chapter 12](12-kalman-sequential.md#1241-walds-sequential-probability-ratio-test)'s
sequential test makes this accumulation of evidence its organizing idea.

</details>

## Further reading

- W. Feller, *An Introduction to Probability Theory and Its Applications*, Vol. I, 3rd ed., Wiley, 1968.
- G. Casella and R. L. Berger, *Statistical Inference*, 2nd ed., Duxbury, 2002.
- L. Le Cam, *An approximation theorem for the Poisson binomial distribution*, Pacific Journal of Mathematics, 1960.
- L. Mandel, *Fluctuations of photon beams: the distribution of the photo-electrons*, Proceedings of the Physical Society, 1959.
- L. Mandel, *Sub-Poissonian photon statistics in resonance fluorescence*, Optics Letters, 1979.
- R. Loudon, *The Quantum Theory of Light*, 3rd ed., Oxford University Press, 2000.
- S. O. Rice, *Mathematical analysis of random noise*, Bell System Technical Journal, 1945.
- J. I. Marcum, *A statistical theory of target detection by pulsed radar*, IRE Transactions on Information Theory, 1960.
- P. Swerling, *Probability of detection for fluctuating targets*, IRE Transactions on Information Theory, 1960.
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., McGraw-Hill, 2014.
