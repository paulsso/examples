# Chapter 4 — Monte Carlo and Sampling

The first three chapters answered their questions with formulas: the
false-alarm probability of square-law noise is `e^{−T}`, the probability of
"up" along an axis is `(1 + r·n)/2`, and the limit theorems say how fast an
average settles. Most questions in the rest of the book have no formula.
The false-alarm probability of a CFAR detector in clutter, the spread of an
estimator on fifty qubit shots, the coverage of an interval: these come
from simulation. One draws random numbers with the right law, computes the
quantity of interest on each draw, and averages. That is the *Monte Carlo
method*, named after the casino by its inventors at Los Alamos (Metropolis
and Ulam 1949). Every later chapter leans on it, so this chapter studies it
as a measurement in its own right, with its own error bars and its own ways
of going wrong.

The first part finds the error of a Monte Carlo average, `σ_f/√N` in any
dimension, and shows why rare events are expensive. The second makes
random numbers with a prescribed law from uniform ones, by inverse
transform, Box–Muller and rejection. The third measures a false-alarm
probability of `10⁻⁶`: brute force fails, and importance sampling succeeds
with `5 × 10⁴` times fewer samples, though it can also fail silently. The
fourth defines the integrated autocorrelation time and effective sample
size of correlated samples, from Markov chains and from radar clutter.

Every number below is printed and checked by the chapter's program,
`book/examples/ch04.py`, through the course module `statkit.py`; the notebook `notebooks/ch04-monte-carlo.ipynb` draws the
histograms and curves described here in words. The chapter rests on [Chapter 1](01-probability-born-rule.md) (the exponential noise power and the Born rule) and [Chapter 3](03-limit-theorems.md) (the limit theorems and the Chernoff bound). [Chapter 5](05-order-statistics.md#541-the-empirical-distribution-function) supplies the Kolmogorov–Smirnov test used here to check samplers, and [Chapter 10](10-bayesian-inference.md#1041-the-metropolishastings-algorithm) builds the Metropolis–Hastings sampler whose output [§4.4](#44-correlated-samples) teaches you to read.

## 4.1 The Monte Carlo Estimator

A Monte Carlo calculation is an experiment performed inside a computer, and
like any experiment it returns a number with an error bar. This sub chapter
finds that error bar and what controls it.

### 4.1.1 Averages as Integrals

The method rests on one identity: an expectation is an integral, so an
integral can be estimated by an average.

#### Expectations Are Integrals

Suppose we want

    I = E_p[f(X)] = ∫ f(x) p(x) dx,

the expectation of a function `f` of a random variable `X` with density `p`.
Draw `X₁, …, X_N` independently from `p` and form the sample mean

    Î = (1/N) Σᵢ f(Xᵢ).

By the law of large numbers of [Chapter 3](03-limit-theorems.md#311-averages-and-their-spread), `Î → I`. The estimate is
*unbiased*: each `f(Xᵢ)` has expectation `I`, so `E Î = I` for every `N`. The
`f(Xᵢ)` are independent with common variance `σ_f² = E_p[f²] − I²`, so

    Var Î = σ_f²/N,     standard error σ_f/√N,

and by the central limit theorem `Î ± 1.96 σ̂_f/√N`, with `σ̂_f` the sample
standard deviation of the `f(Xᵢ)`, is an approximate 95 % interval. A Monte
Carlo result is an estimate with a standard error, like a measured voltage.

[Chapter 1](01-probability-born-rule.md#11-probability-as-bookkeeping) described probability as bookkeeping of a mass spread over a
sample space; an expectation is the centre of mass of `f` under that
spread. Monte Carlo replaces the continuous mass by `N` equal point masses
dropped at random according to `p`. Or, as in [Chapter 3](03-limit-theorems.md#311-averages-and-their-spread), it is an opinion
poll: a poll of a thousand people has the same error whether the country
holds ten million or a billion. That indifference to the size of the
population returns below as indifference to dimension.

Both running experiments are Monte Carlo machines already. A quantum
experimenter who measures a qubit along `z` a thousand times and averages
the ±1 outcomes estimates `⟨σ_z⟩ = r_z` by Monte Carlo, with Nature supplying
the random numbers. A radar engineer who simulates noise and counts
threshold crossings estimates `∫_T^∞ e^{−x} dx` the same way.

**Example 4.1** (The mean envelope as a Monte Carlo average). The envelope
`A = |z|` of the course's receiver noise, circular complex Gaussian with
total power 1 (`σ² = ½` per quadrature), is Rayleigh with mean
`σ√(π/2) = √π/2` and variance `(2 − π/2)σ² = 1 − π/4`. Pretend we did not
know the mean. The program draws `10⁴` envelopes (seed 410) with the
sampler of [§4.2.1](#421-the-inverse-transform), averages them and attaches the standard error:

```text
--- Example 4.1: The mean envelope as a Monte Carlo average
N = 10000 envelopes: I_hat = 0.89417, sample sd 0.47124, standard error 0.00471
exact I = sqrt(pi)/2 = 0.88623, sigma_f = sqrt(1 - pi/4) = 0.46325
95 % interval: [0.88494, 0.90341]; error in standard errors +1.69
```

The truth lies 1.69 standard errors below the estimate, inside the 95 %
interval, and the sample standard deviation is within 2 % of the exact
`σ_f`, so the error bar itself is accurate. An error of one and a half
standard errors is not a failure; it is what a single run looks like.

#### The N^{−1/2} Law

The standard error `σ_f/√N` has two factors. `σ_f` belongs to the problem:
how much `f(X)` varies from draw to draw. `1/√N` belongs to the method: to
halve the error you need four times the draws, and each extra digit costs
a factor of 100. That is slow, but the error can be estimated from the
same samples, whatever the smoothness of `f`.

**Example 4.2** (The error falls as `N^{−1/2}`). The program repeats Example
4.1 400 times at each of four sample sizes (seed 411), measures the
root-mean-square error of the 400 estimates, and counts how many of the 400
intervals `Î ± 1.96 σ̂_f/√N` contain the true mean:

```text
--- Example 4.2: The error falls as N^(-1/2)
400 independent runs at each N; sigma_f/sqrt(N) with sigma_f = 0.46325
      N     rms error   sigma_f/sqrt(N)   ratio   runs whose 95 % interval covers I
    100    0.045861     0.046325       0.990   376 of 400
   1000    0.014694     0.014649       1.003   380 of 400
  10000    0.004560     0.004633       0.984   385 of 400
 100000    0.001500     0.001465       1.024   377 of 400
```

The ratio of observed to predicted error is 1 within the 3.5 % statistical
uncertainty of a root-mean-square over 400 runs, at every `N`, and each
factor of 10 in `N` divides the error by `√10`. The coverages, 376 to 385,
scatter around the promised 380 with the binomial spread
`√(400 × 0.95 × 0.05) = 4.4`. [Chapter 9](09-confidence-intervals.md#911-what-a-confidence-interval-promises) makes this idea of *coverage* precise.

#### Why the Dimension Does Not Matter

Nothing in `Var Î = σ_f²/N` refers to the dimension of `X`. If `X` is 32
pulses of radar noise, the error still falls as `N^{−1/2}`. A midpoint rule
with `n` points per axis has an error of order `n^{−2}`, but in `d`
dimensions it needs `N = n^d` points, so its error is of order `N^{−2/d}`.
In one dimension that beats Monte Carlo easily; at `d = 4` the rates are
equal; beyond, the grid loses. This *curse of dimensionality* is why
simulations of many-pulse detection, of qubit registers, of lattice fields
(the quantum field dynamics book, §12.3.1) and of Ising magnets (the
computational-physics book, §10.2.1) all sample at random.

**Example 4.3** (Monte Carlo against the midpoint rule as the dimension
grows). The integrand `∏ᵢ (π/2) sin(πxᵢ)` on `[0,1]^d` integrates to 1 in
every dimension. The midpoint rule with `n` points per axis gives exactly
`[(π/(2n))/sin(π/(2n))]^d`, because `Σᵢ sin(π(i + ½)/n) = 1/sin(π/(2n))`, and
Monte Carlo has `σ_f² = (π²/8)^d − 1`, since each factor has second moment
`π²/8`. Both methods get `N = 4096` evaluations:

```text
--- Example 4.3: Monte Carlo against the midpoint rule as the dimension grows
integral over [0,1]^d of prod (pi/2) sin(pi x_i) = 1, with N = 4096 points either way
  d   grid n^d    midpoint error   MC error (one run)   MC sigma_f/sqrt(N)
  1   4096^1           2.451e-08     +0.0024             0.0076
  2    64^2           2.008e-04     -0.0025             0.0113
  3    16^3           4.832e-03     -0.0068             0.0146
  4     8^4           2.607e-02     -0.0356             0.0179
  6     4^6           1.677e-01     -0.0147             0.0248
 12     2^12          2.526e+00     +0.0123             0.0528
first dimension where the midpoint error exceeds the MC standard error: d = 4
```

In one dimension the grid is five orders of magnitude more
accurate, in three only 3 times. At `d = 4`, with 8
points per axis, the grid is already worse than Monte Carlo, as the
`N^{−2/d}` argument predicts, and at `d = 12` it returns 3.5 instead of 1.
Monte Carlo's error grows only through `σ_f`; it is 5 % at `d = 12`.

#### Exercises

**Exercise 4.1.** Prove that `Î` is unbiased and that `Var Î = σ_f²/N`.
Which step needs independence, and which only identical distribution?

<details><summary>Answer</summary>

Linearity gives `E Î = (1/N) Σ E f(Xᵢ) = I`, which needs only that each
`Xᵢ` has law `p`. For the variance,
`Var Î = (1/N²) Σᵢ Σⱼ Cov(f(Xᵢ), f(Xⱼ))`; independence kills the terms with
`i ≠ j`, leaving `σ_f²/N`. With correlated draws they survive ([§4.4.1](#441-the-variance-of-a-correlated-mean)).

</details>

**Exercise 4.2.** Show that the midpoint rule in `d` dimensions has an error
of order `N^{−2/d}`, and find where it matches the Monte Carlo rate. Does
Example 4.3 agree?

<details><summary>Answer</summary>

The one-dimensional error is `c n^{−2}`, and the errors of the `d` axes add
to about `d c n^{−2} = d c N^{−2/d}`. Setting `2/d = 1/2` gives `d = 4`, and in
the table the grid first loses at `d = 4` (0.026 against 0.018).

</details>

**Exercise 4.3.** How many samples does Example 4.1 need for a standard
error of `5 × 10⁻⁴`, three decimal places?

<details><summary>Answer</summary>

`N = (1 − π/4)/(5 × 10⁻⁴)² = 858,407`: a hundred times the samples for one
more digit.

</details>

### 4.1.2 Probabilities and Rare Events

A probability is an expectation too, and its Monte Carlo estimate is a
count. The error of a count makes small probabilities expensive.

#### The Indicator Integrand

The probability of an event `A` is the expectation of its *indicator*
`1_A(x)`, 1 when `x ∈ A` and 0 otherwise: `p = E[1_A(X)]`. The estimate is the
fraction of hits, `p̂ = K/N`. Since `1_A² = 1_A`,

    σ_f² = p − p² = p(1 − p),

the binomial variance of [Chapter 2](02-counting-noise.md#211-the-binomial-law-of-spin-shots). For the radar, `A` is a threshold
crossing; for the qubit, the outcome "up", and a run of shots is a Monte
Carlo estimate of the Born probability. What matters for a small
probability is the *relative* error:

    δ = √(p(1 − p)/N)/p = √((1 − p)/(N p)).

An error of `10⁻⁴` is excellent for a probability of one half and useless for
one of `10⁻⁶`.

**Example 4.4** (A false-alarm probability of 1 % by counting). Square-law
noise power is `Exp(1)` ([Chapter 1](01-probability-born-rule.md#132-moments-power-and-thresholds)), so `P(X > T) = e^{−T}`, and `T = ln 100`
gives 1 %. The program draws `10⁴` noise powers (seed 413) and counts:

```text
--- Example 4.4: A false-alarm probability of 1 % by counting
T = ln 100 = 4.6052, N = 10000: 112 crossings, P_hat = 0.0112 +- 0.0011
exact P = e^-T = 0.0100; relative error delta = sqrt((1 - p)/(N p)) = 0.0995
```

The estimate is 1.2 standard errors above 0.01, and the relative error is
10 %, as `δ` predicts: about a hundred hits give the precision of a hundred
events. *The precision of a probability estimate is set by the number of
hits*: for small `p`, `δ ≈ 1/√(Np)`.

#### The Cost of Rarity

Solving for `N` gives the trials needed for relative error `δ`:

    N = (1 − p)/(p δ²) ≈ 1/(p δ²),

about a hundred hits for 10 %. The cost is set by the rarity of the event,
and radar false-alarm probabilities are rare by design: a radar that tests
a million cells per second and tolerates one false alarm per second runs at
`P_fa = 10⁻⁶` (the radar engineering book, §9.1.1). A qubit readout error of
`10⁻⁶` poses the same problem.

**Example 4.5** (The cost of a rare event). The program tabulates `N` for
10 % and 1 % precision and checks each entry against the binomial standard
error at that `N`:

```text
--- Example 4.5: The cost of a rare event
     p      N for 10 % (exact)   N for 1 % (exact)   1/(p delta^2) at 10 %
  1e-02                9900              990000       1e+04
  1e-04              999900            99990000       1e+06
  1e-06            99999900          9999990000       1e+08
  1e-09         99999999900       9999999990000       1e+11
```

Each factor of 100 in rarity, and each factor of 10 in precision, costs a
factor of 100 in trials. At `p = 10⁻⁹`, 1 % needs `10¹³` samples. [§4.3](#43-importance-sampling)
removes this cost almost entirely.

#### Exercises

**Exercise 4.4.** The running qubit, measured 1000 times along `z`, has
`p_up = 0.75`. What is the relative error of `p̂_up`? Of `p̂_down`? Why do
they differ when both come from one count?

<details><summary>Answer</summary>

`δ_up = √(0.25/750) = 0.01826` and `δ_down = √(0.75/250) = 0.05477`. The
absolute errors are equal, `0.0137`, since `p̂_down = 1 − p̂_up`; the rarer
outcome divides the same error by a smaller number.

</details>

**Exercise 4.5.** How many trials does a plain simulation need to measure
`P_fa = 10⁻⁴` to 1 %?

<details><summary>Answer</summary>

`N = (1 − 10⁻⁴)/(10⁻⁴ × 10⁻⁴) = 9.999 × 10⁷`: ten thousand hits.

</details>

**Exercise 4.6.** Why is 10 % precision on `P_fa = 10⁻⁶` enough for most
radar work? Compute how far a 10 % error in `P_fa` moves the threshold.

<details><summary>Answer</summary>

`T = −ln P_fa`, so a factor 1.1 moves `T` by `ln 1.1 = 0.0953`, which at
`T = 13.8155` is `10 log₁₀((T + 0.0953)/T) = 0.0299 dB`. The steep exponential
tail fixes the threshold to three hundredths of a decibel, below any
receiver calibration error.

</details>

## 4.2 Making Random Numbers with a Given Law

A computer produces one kind of randomness: numbers that behave as
independent draws, uniform on `[0, 1)`. NumPy's `np.random.default_rng(seed)`
produces them, and every random function of `statkit` takes such a
generator, so every run is reproducible. This sub chapter turns uniforms
into the laws the course needs.

### 4.2.1 The Inverse Transform

The most direct method feeds a uniform through the inverse of the target's
distribution function.

#### Uniforms In, Any Law Out

Let `F(x) = P(X ≤ x)` and define the *generalized inverse*
`F⁻¹(u) = inf{x : F(x) ≥ u}`, which also covers flat stretches and jumps. If
`U` is uniform on `(0, 1)`, then `F⁻¹(u) ≤ x` exactly when `u ≤ F(x)`, so

    P(F⁻¹(U) ≤ x) = P(U ≤ F(x)) = F(x):

`X = F⁻¹(U)` has distribution `F`. Picture the graph of `F`: pick a height `U`
uniformly, run across to the curve, drop down to the `x` axis. Where `F` is
steep, many heights map onto a narrow band of `x`, so samples crowd there:
steepness of `F` is density. The method is exact, needs one uniform per draw
and preserves order, which [Chapter 5](05-order-statistics.md#53-order-statistics) exploits for order statistics.

For the noise power, `F(x) = 1 − e^{−x}` gives `X = −ln(1 − U)`. The envelope
is the square root of the power, so the same uniform gives
`A = σ√(−2 ln(1 − U))` with `σ² = ½`, the Rayleigh inverse transform. In
`statkit`, `inverse_transform(ppf, rng, n)` returns `ppf(rng.random(n))`,
and the continuous laws `Rayleigh`, `Exponential`, `Weibull`, `Gamma` and
`Beta` each have a `ppf` (percent-point function, the statisticians' name
for `F⁻¹`).

**Example 4.6** (Noise power and envelope from one set of uniforms). The
program draws `10⁵` uniforms (seed 401) and passes the same array through
`Exponential(1).ppf` and `Rayleigh(1/√2).ppf`:

```text
--- Example 4.6: Noise power and envelope from one set of uniforms
100000 uniforms (seed 401) -> power -ln(1-U): mean 1.0052, var 1.0078
                          envelope sqrt(-ln(1-U)): mean 0.8884 (exact sqrt(pi)/2 = 0.8862)
max |envelope - sqrt(power)| < 1e-14
```

The mean and variance of the power lie within three standard errors of 1
(for the variance the standard error is `√(8/N)`), and the envelope's mean
matches `√π/2`. The
envelope equals the square root of the power to rounding: the two samples
are the *same* noise, seen through a square-law and a linear detector.

#### Why 1 − U and Not U

Since `1 − U` is uniform, `−ln U` is also exponential, and many texts write
it so. NumPy's `random()` returns multiples of `2⁻⁵³` in `[0, 1)`, and zero is
a possible value. `−ln 0 = ∞`: one draw in `9 × 10¹⁵` would put an infinite
noise power into a simulation. With `1 − U ∈ (0, 1]` the logarithm never
sees zero. `statkit` writes `−log1p(−U)`, the stable form of `ln(1 − u)`
recommended in the computational-physics book, §1.2.2; for NumPy's
uniforms the subtraction `1 − U` is in fact exact. The same arithmetic sets
a limit: the largest uniform is `1 − 2⁻⁵³`, so the inverse transform cannot
produce a power beyond `53 ln 2`.

**Example 4.7** (Why `−ln(1 − U)` and not `−ln U`). The program evaluates
both forms at the two extreme uniforms:

```text
--- Example 4.7: Why -ln(1 - U) and not -ln U
NumPy uniforms are k/2^53, k = 0 ... 2^53 - 1: smallest U = 0, largest U = 1 - 2^-53
U = 0:           -ln(1 - U) = 0.0000      -ln U = inf
U = 1 - 2^-53:   -ln(1 - U) = 36.7368 = 53 ln 2;  P(X > 36.7368) = 1.110e-16 = 2^-53
largest envelope sqrt(36.7368) = 6.0611, i.e. 15.65 dB above the mean power
```

The cut-off at 36.74, 15.65 dB above the mean power, has probability
`2⁻⁵³`. It is irrelevant at `P_fa = 10⁻⁶` but would distort a brute-force
simulation of probabilities near `10⁻¹⁶`, which belong to importance
sampling ([§4.3](#43-importance-sampling)) anyway.

#### Weibull Clutter and Discrete Laws

Any law with a computable `F⁻¹` is one line. Sea and land clutter is
spikier than noise (the radar engineering book, §9.4.2), and a common model
is the *Weibull* amplitude,

    P(A > a) = exp(−(a/b)^c),     A = b(−ln(1 − U))^{1/c}.

Shape `c = 2`, `b = 1` is the Rayleigh envelope of unit-power noise; the
course's spiky clutter has `c = 1.5`. Laws without a closed-form inverse,
such as the gamma law of [§2.3.1](02-counting-noise.md#231-gaussian-chi-square-and-gamma-laws), have numerical `ppf`s.

For a discrete law `F` is a staircase and the inverse searches it: the
sample is the first `k` whose cumulative probability exceeds `U`. For a
qubit this is one comparison, "up" when `U < p_up`. Born's rule is a loaded
coin whose bias is set by geometry, `p_up = (1 + r·n)/2` (the quantum
mechanics book, §8.3.2), and `statkit.BornOutcomes.sample` is
`np.where(rng.random(n) < self.p, 1, -1)`.

**Example 4.8** (Weibull clutter by inverse transform). The program draws
`10⁵` amplitudes with `c = 1.5`, `b = 1` (seed 414), and pushes the same
uniforms through the shape-2 law:

```text
--- Example 4.8: Weibull clutter by inverse transform
Weibull shape c = 1.5, scale b = 1: A = b(-ln(1 - U))^(1/c), N = 100000 (seed 414)
mean 0.9014 (exact b Gamma(1 + 1/c) = 0.9027); P(A > 3): 0.00578 (exact e^(-3^1.5) = 0.00554)
Rayleigh envelope with the same uniforms (shape 2): mean difference < 1e-14
KS distance from the Weibull cdf 0.0024 (DKW 99.9 % radius 0.0062)
```

Mean and tail lie within three standard errors of `bΓ(1 + 1/c)` and
`e^{−3^{1.5}}`, and the shape-2 Weibull equals the Rayleigh envelope draw by
draw: one law under two names. The tail shows why radar engineers fear
spiky clutter: for noise `P(A > 3) = e^{−9} = 1.2 × 10⁻⁴`, for this clutter
45 times more (its mean power is 1.19; at equal mean power, 22 times
more), and a threshold set for noise drowns in clutter false
alarms.

**Example 4.9** (Born outcomes by discrete inverse transform). The running
qubit has Bloch vector `r = (sin 60°, 0, cos 60°)`. The program measures it
1000 times along each axis (seed 402):

```text
--- Example 4.9: Born outcomes by discrete inverse transform
Bloch vector r = (sin 60 deg, 0, cos 60 deg); 1000 shots per axis (seed 402); up when U < p_up
  z: p_up = 0.7500000, 748 up, fraction 0.748 +- 0.0137
  x: p_up = 0.9330127, 938 up, fraction 0.938 +- 0.0079
  y: p_up = 0.5000000, 521 up, fraction 0.521 +- 0.0158
```

The probabilities are `(1 + cos 60°)/2 = 0.75`, `(1 + sin 60°)/2 = 0.9330`
and ½, and each observed fraction lies within two binomial standard errors
of its probability. From such fractions [Chapter 6](06-maximum-likelihood.md#643-the-spin-direction-and-the-qubit-state) reconstructs the Bloch
vector.

#### Exercises

**Exercise 4.7.** Derive the Rayleigh inverse transform from
`F(a) = 1 − e^{−a²/(2σ²)}` and show that for `σ² = ½` it is the square root of
`−ln(1 − U)`.

<details><summary>Answer</summary>

`u = F(a)` gives `a² = −2σ² ln(1 − u)`, so `a = σ√(−2 ln(1 − u))`. With
`2σ² = 1` this is `√(−ln(1 − u))`.

</details>

**Exercise 4.8.** The standard Cauchy law has `F(x) = ½ + arctan(x)/π`.
Derive its inverse transform and show that `P(|X| ≤ 1) = ½`.

<details><summary>Answer</summary>

`X = tan(π(U − ½))`, and `|X| ≤ 1` when `|U − ½| ≤ ¼`, probability ½. The
program (seed 430) finds 0.4984 from `10⁵` draws.

</details>

**Exercise 4.9.** Photon counts are Poisson with mean `μ` ([Chapter 2](02-counting-noise.md#221-coherent-light-and-the-fano-factor)). Show
that the discrete inverse transform, searching `F(0), F(1), …` in turn,
makes `μ + 1` comparisons on average.

<details><summary>Answer</summary>

A draw `K = k` needs `k + 1` comparisons, so the mean is `μ + 1`; the
program (seed 431) counts 5.0048 for `μ = 4`. For large `μ` start the search
near the mode.

</details>

### 4.2.2 Box–Muller

The Gaussian has no closed-form inverse distribution function. Box and
Muller (1958) went around it, and their trick is the radar receiver read
backwards.

#### Polar Coordinates for a Gaussian Pair

Two independent `N(0, σ²)` variables have the joint density
`(2πσ²)^{−1} e^{−(I² + Q²)/(2σ²)}`, which depends only on the radius. In
polar coordinates, `dI dQ = r dr dθ` and

    p(r, θ) dr dθ = (1/(2π)) dθ · (r/σ²) e^{−r²/(2σ²)} dr.

The density factors: the angle is uniform, the radius is Rayleigh and
independent of it, and `R²/(2σ²)` is `Exp(1)`. Both have closed-form inverse
transforms, so two uniforms give two Gaussians:

    I = σ√(−2 ln(1 − U₁)) cos 2πU₂,     Q = σ√(−2 ln(1 − U₁)) sin 2πU₂.

The radar engineering book, §4.2.1, took a complex noise sample apart into
a Rayleigh envelope and a uniform phase; Box–Muller assembles one from
those parts. `statkit.box_muller(rng, n, sigma)` draws `n` uniforms
`U₁` for the radii, then `n` uniforms `U₂` for the angles.

**Example 4.10** (Receiver noise by Box–Muller). With `σ = 1/√2`, the
program draws `10⁵` pairs (seed 403):

```text
--- Example 4.10: Receiver noise by Box-Muller
N = 100000 (seed 403), sigma^2 = 1/2 per quadrature
var I 0.5030, var Q 0.5029, corr(I, Q) +0.0014, mean |z|^2 1.0059
KS distance of |z|^2 from Exp(1): 0.0034 (DKW radius at 99.9 %: 0.0062)
KS distance of I from N(0, 1/2): 0.0017
```

The quadrature variances lie within three standard errors
(`3√(2σ⁴/N) = 0.0067`) of ½ and the correlation is consistent with zero.
The Kolmogorov–Smirnov distances of the power from `Exp(1)` and of `I` from
`N(0, ½)` are inside the radius that a correct sampler exceeds only one time
in a thousand (the Dvoretzky–Kiefer–Wolfowitz bound of [Chapter 5](05-order-statistics.md#541-the-empirical-distribution-function)).

#### The Radius Is the Envelope

Box–Muller's radius `σ√(−2 ln(1 − U₁))` is `Rayleigh(σ).ppf(U₁)`, and with
`σ² = ½` its square is `−ln(1 − U₁)`, the inverse-transform power of [§4.2.1](#421-the-inverse-transform).
Two simulations seeded alike, one by Box–Muller and one by inverse
transform, see the same noise powers.

**Example 4.11** (The Box–Muller radius is the envelope). The program
re-creates `U₁` and `U₂` from seed 403 and compares:

```text
--- Example 4.11: The Box-Muller radius is the envelope
max relative difference |z|^2 vs -ln(1 - U1):   < 1e-13
max relative difference |z| vs Rayleigh ppf(U1): < 1e-13
phase quadrant counts: 25149 24919 25041 24891 (expected 25000 +- 137)
|mean of e^(i phase)| = 0.0009 (s.e. 0.0022)
```

`|z|²` equals `−ln(1 − U₁)` to the rounding of a sine and a cosine. The phase
falls evenly into the four quadrants (the largest deviation, 149, is 1.1
standard errors), and the mean phasor `E e^{iΘ}` is zero within its
standard error: circularity in one number. NumPy's `rng.standard_normal`
uses a faster method and is what `statkit.complex_noise` uses; Box–Muller
is the method that explains itself.

#### Exercises

**Exercise 4.10.** Verify Box–Muller by computing the Jacobian of
`(U₁, U₂) → (I, Q)`.

<details><summary>Answer</summary>

Invert: `U₁ = 1 − e^{−r²/(2σ²)}`, `U₂ = atan2(Q, I)/(2π)`, `r² = I² + Q²`. Then
`∂U₁/∂I = (I/σ²)e^{−r²/(2σ²)}`, `∂U₁/∂Q = (Q/σ²)e^{−r²/(2σ²)}`,
`∂U₂/∂I = −Q/(2πr²)`, `∂U₂/∂Q = I/(2πr²)`, and the determinant is
`(1/(2πσ²)) e^{−(I² + Q²)/(2σ²)}`, the product of two Gaussian densities.

</details>

**Exercise 4.11.** Marsaglia's polar method (Marsaglia and Bray 1964) draws
`(V₁, V₂)` uniform on `[−1, 1]²`, keeps the pair if `S = V₁² + V₂² < 1`, and
returns `Vᵢ √(−2 ln S/S)`. What fraction is kept, and why is `S` uniform?

<details><summary>Answer</summary>

The disc covers `π/4 = 0.7854` of the square (the program, seed 432, keeps
0.7841). Given acceptance the point is uniform on the disc, so
`P(S ≤ s) = s`: `S` plays the role of `1 − U₁`, and `Vᵢ/√S` are the cosine
and sine of a uniform angle.

</details>

### 4.2.3 Rejection Sampling

When `F⁻¹` is out of reach, or the density is known only up to a constant,
one can still sample by proposing and discarding.

#### The Envelope and the Acceptance Rate

Let `f` be the target density and `g` one we can sample, with `f ≤ M g`
everywhere; `M g` is the *envelope*. Von Neumann's (1951) recipe: draw
`Y ~ g` and `U ~ U(0, 1)`, and keep `Y` if `U M g(Y) < f(Y)`. Then

    P(Y ≤ x, accepted) = ∫_{−∞}^{x} g(y) f(y)/(M g(y)) dy = F(x)/M,

so the acceptance rate is `1/M` and the accepted values have distribution
`F`. The pair `(Y, U M g(Y))` is a point uniform under the envelope; keeping
the points under `f` leaves points uniform under `f`. On average `M` proposals buy one sample, so a good envelope hugs
the target.

Rejection is exact, and it needs `f` only up to its normalization: with
`f̃ ≤ m g` the acceptance becomes `∫f̃/m` and the accepted samples still
have density `f̃/∫f̃`. Bayesian posteriors ([Chapter 10](10-bayesian-inference.md#1041-the-metropolishastings-algorithm)) are known only that
way, which is why Metropolis shares this property.
`statkit.rejection_sample(pdf, propose, proposal_pdf, m, rng, n_proposals)`
draws all proposals, then all uniforms:

```python
y = propose(rng, n_proposals)
keep = rng.random(n_proposals) * m * proposal_pdf(y) < pdf(y)
return y[keep], float(np.mean(keep))
```

**Example 4.12** (Positions in the infinite well by rejection). The ground
state of the infinite well of width `L = 1` (the quantum mechanics book,
§4.1.1) has position density `|ψ₁(x)|² = 2 sin²(πx)`, at most 2, so a
uniform proposal works with `M = 2`. The program makes `2 × 10⁵` proposals
(seed 404) and treats the accepted ones as position measurements:

```text
--- Example 4.12: Positions in the infinite well by rejection
200000 uniform proposals (seed 404), envelope M = 2: accepted 99929, acceptance 0.4996
<x> = 0.4995, <x^2> = 0.28225 (exact 0.28267)
Delta x = 0.1810 (exact sqrt(1/12 - 1/(2 pi^2)) = 0.1808; uniform 1/sqrt(12) = 0.2887)
```

Half the proposals are kept. `⟨x²⟩` lies 0.7 standard errors from
`1/3 − 1/(2π²)`, and the spread `Δx = 0.1810` is the position uncertainty
of the quantum mechanics book, §3.2.3, `√(1/12 − 1/(2π²)) = 0.1808`,
measured here from `10⁵` simulated measurements; a uniform density would
give `1/√12 = 0.2887`. The program also tests the positions against
`F(x) = x − sin(2πx)/(2π)`.

#### A Tighter Envelope and an Unnormalized Density

The uniform envelope wastes half its proposals near the walls, where the
density vanishes. The triangular density `g(x) = 4 min(x, 1 − x)` is shaped
more like the target and is easy to sample as `(U₁ + U₂)/2`.

**Example 4.13** (A tighter envelope and an unnormalized density). The
program finds `M = max f/g`, samples with it (seed 415), and repeats with
the unnormalized `f̃ = sin²(πx)` and `m = M/2`:

```text
--- Example 4.13: A tighter envelope and an unnormalized density
triangular proposal (U1 + U2)/2, density 4 min(x, 1 - x): M = max f/g = 1.138217 at x = 0.37101
100000 proposals (seed 415): acceptance 0.8786 (1/M = 0.8786; uniform envelope 0.5)
Delta x of accepted = 0.1803 (exact 0.1808)
unnormalized f = sin^2(pi x) with m = M/2: acceptance 0.8786, same samples: True
```

The constant falls from 2 to 1.1382 and the acceptance rises from 0.5 to
0.8786. Halving both target and constant keeps exactly the same proposals,
since the test `U m g < f̃` is unchanged, and the acceptance is
`∫f̃/m = ½/(M/2)`: the normalization never mattered.

#### Exercises

**Exercise 4.12.** Sample `N(0, 1)` by rejection from a standard Cauchy
proposal. Find the smallest `M` and the acceptance rate. Why must the
proposal's tail be at least as heavy as the target's?

<details><summary>Answer</summary>

`φ(x)/c(x) = √(π/2)(1 + x²)e^{−x²/2}` has its maxima at `x = ±1`, so
`M = √(2π/e) = 1.5203` and the acceptance is `0.6577` (the program, seed 409,
keeps 0.6554). If `g` had a lighter tail than `f`, `f/g` would be unbounded
and no `M` would exist: a Gaussian cannot envelope a Cauchy. The same tail
condition returns for importance sampling in [§4.3.3](#433-importance-sampling-at-work-and-where-it-fails).

</details>

**Exercise 4.13.** Show that the number of proposals per accepted sample is
geometric with mean `M` and variance `(1 − a)/a²`, `a = 1/M`.

<details><summary>Answer</summary>

Each proposal is accepted independently with probability `a`, so
`P(K = k) = (1 − a)^{k−1}a`, with mean `1/a` and variance `(1 − a)/a²`. For
the well both are 2; the program (seed 433) counts a mean of 2.0042 over
20,000 samples.

</details>

## 4.3 Importance Sampling

The radar's working point is `P_fa = 10⁻⁶`, and [§4.1.2](#412-probabilities-and-rare-events) priced its direct
simulation at `10⁸` trials for 10 % precision. This sub chapter first
watches brute force fail there, then removes the cost by drawing samples
from a different law and correcting with weights.

### 4.3.1 Brute Force at P_fa = 10⁻⁶

A single plain run at a rare event does not merely give a noisy answer: it
can give a confidently wrong one.

#### Twenty Runs of a Million

Set the threshold at `T = ln 10⁶ = 13.8155`, so that `P_fa = e^{−T} = 10⁻⁶`, and
simulate `N = 10⁶` noise samples. The expected number of crossings is
`Np = 1`, and the count is Poisson(1) to excellent accuracy ([Chapter 2](02-counting-noise.md#212-the-poisson-limit)): no
crossing with probability `(1 − 10⁻⁶)^{10⁶} ≈ e^{−1} = 36.79 %`, exactly one
also `e^{−1}`, two `e^{−1}/2`.

**Example 4.14** (Twenty runs of a million at `P_fa = 10⁻⁶`). The program
draws twenty independent runs of `10⁶` noise powers by inverse transform
(seed 405) and counts the crossings in each:

```text
--- Example 4.14: Twenty runs of a million at P_fa = 1e-6
T = ln 1e6 = 13.8155; 20 runs of 1000000 noise samples (seed 405)
threshold crossings: 2 2 1 2 2 2 2 2 0 2 1 0 2 0 1 0 0 0 2 0
runs with no crossing: 7 of 20 (P = (1 - 1e-6)^1e6 = 0.3679; expected 7.36)
total 23 crossings in 2e+07 trials (expected 20); pooled estimate 1.15e-06
```

Seven runs out of twenty see no crossing, as the Poisson law predicts, and
estimate `P̂_fa = 0`. The others report `10⁻⁶` or `2 × 10⁻⁶`. One run of `10⁶`
trials gives no usable estimate: its answer is a count of order one, with
a relative error of order 100 %. Pooling all twenty gives 23 crossings,
`1.15 × 10⁻⁶`, a 21 % estimate, which is what twenty-odd hits are worth.

#### Zero Hits and the Rule of Three

The plug-in standard error `√(p̂(1 − p̂)/N)` uses the estimate in place of
the unknown `p`. For a run with no hits it is zero, and the run reports
`P̂_fa = 0 ± 0`: impossible, with no uncertainty. That is confidently wrong,
the first of the chapter's three places where intuition fails. The error
bar cannot warn you, because it is computed from the same empty data.

What zero hits in `N` trials does tell us is that `p` is unlikely to be
large. The largest `p` for which zero hits still has probability 5 % solves
`(1 − p)^N = 0.05`:

    p_up = 1 − 0.05^{1/N} ≈ −ln(0.05)/N ≈ 3/N.

This is the *rule of three* (Exercise 4.14): zero events in `N` trials bound
the probability by `3/N` at 95 % confidence, a one-sided interval of the
kind [Chapter 9](09-confidence-intervals.md#923-zero-events-and-the-rule-of-three) builds systematically. The honest report of an empty run is
"below `3 × 10⁻⁶`", not "zero".

**Example 4.15** (How honest are the plug-in error bars?). For each run the
program asks whether `p̂ ± 1.96 √(p̂(1 − p̂)/N)` covers `10⁻⁶`, and computes
the exact coverage: with `k` hits the interval is `(k ± 1.96√k) × 10⁻⁶`, which
misses when `k = 0` or when `k − 1.96√k > 1`:

```text
--- Example 4.15: How honest are the plug-in error bars?
plug-in 95 % intervals P_hat +- 1.96 sqrt(P_hat(1 - P_hat)/N): 13 of 20 cover 1e-6
exact coverage 1 - P(K = 0) - P(K >= 6) = 1 - 0.3679 - 0.000594 = 0.6315
the 7 zero-hit runs report 0 +- 0; the rule of three bounds them by 3/N = 3e-06 instead
```

Every run with a hit covers the truth and every empty run misses. The
nominal 95 % interval has an exact coverage of 63 %, almost all of the
shortfall from the empty runs, and 13 of 20 is what that coverage gives. The rule of
three repairs them, but it only says that the probability is small. To
*measure* it we need many hits.

#### Exercises

**Exercise 4.14.** A simulation of `N = 10⁶` trials sees no crossing. What
upper bound on `p` does that support at 95 %? Why is `3/N` a good mnemonic?

<details><summary>Answer</summary>

`(1 − p)^N ≥ 0.05` gives `p ≤ 1 − 0.05^{1/N}`. For large `N`,
`0.05^{1/N} = e^{ln(0.05)/N} ≈ 1 + ln(0.05)/N`, so
`p ≤ −ln(0.05)/N = 2.9957 × 10⁻⁶`, in agreement with the exact form to five
digits. And `−ln 0.05 = 2.996 ≈ 3`.

</details>

**Exercise 4.15.** How many trials does a plain simulation of a `10⁻⁶` event
need for the chance of seeing no hit at all to fall below 1 %?

<details><summary>Answer</summary>

`e^{−Np} < 0.01` needs `N > ln(100)/p = 4.605 × 10⁶`, and even then the run
sees only about 4.6 hits and measures `p` to about 47 %.

</details>

### 4.3.2 Changing the Measure

The cure is to draw the samples where the hits are, and to correct for
having done so.

#### Weights Correct for the Bait

For any density `q` that is positive wherever `f(x) p(x) ≠ 0`,

    I = ∫ f p dx = ∫ f (p/q) q dx = E_q[f(X) w(X)],     w = p/q.

So draw from the *proposal* `q` and average `f(Xᵢ)w(Xᵢ)`: *importance
sampling* (Kahn and Marshall 1953). The *weight* `w = p/q`, a likelihood
ratio, corrects for drawing from the wrong law: points that `q`
over-produces count for less, points it under-produces count for more. It
is fishing where the fish are and correcting for the bait. The estimator is
unbiased for every valid `q`, and

    Var Î_q = (E_q[f² w²] − I²)/N = (∫ f² p²/q dx − I²)/N.

The variance vanishes for `q* = f p/I` (for `f ≥ 0`), because then `f w = I` on
every draw. The catch is the denominator: the perfect proposal needs the
answer. A good proposal *imitates* `q*`. For a probability, `f = 1_A` and `q*`
is the conditional law of `X` given `A`: draw only inside the event, in
proportion to `p`.

**Example 4.16** (The zero-variance proposal). For `P(X > T)` with
`X ~ Exp(1)`, the conditional law of `X` given `X > T` is `T + Exp(1)`, by the
memorylessness of the exponential ([§1.3.2](01-probability-born-rule.md#132-moments-power-and-thresholds)). The program draws ten
samples from it (seed 416) and weights them by `p(x)/q(x) = e^{−x}/e^{−(x − T)}`:

```text
--- Example 4.16: The zero-variance proposal
proposal: the conditional law of X given X > T, i.e. T + Exp(1); 10 draws (seed 416)
draws: 13.818 14.486 14.105 14.714 13.950 15.290 14.422 15.326 14.121 14.250
weights p(x)/q(x): min 1.0000000000e-06, max 1.0000000000e-06
estimate 1.0000000000e-06 with sample sd < 1e-18; exact P = e^-T = 1.0000000000e-06
```

Every weight equals `e^{−T}`: one sample gives the answer, because we wrote
the answer into the proposal. In real problems the conditional law is
unknown, and we look for a proposal that is cheap to sample, puts most of
its mass in the event, and has weights that vary little there.

#### Variance Scaling as an Exponential Tilt

A natural radar proposal is a noisier receiver: draw the noise power from
an exponential of mean `s`. Crossings become common, and each carries the
weight

    w(x) = e^{−x}/((1/s) e^{−x/s}) = s e^{−x(1 − 1/s)}.

This is *variance scaling* (Shanmugan and Balaban 1980). It is an
*exponential tilt* `q_θ(x) = e^{θx} p(x)/M(θ)`, with `M(θ) = 1/(1 − θ)` the
moment generating function of `Exp(1)`: with `θ = 1 − 1/s` the tilted density
is `(1/s)e^{−x/s}`. [Chapter 3](03-limit-theorems.md#333-exponential-tilting-and-the-bahadurrao-prefactor) used the same tilt to derive the Chernoff
bound, choosing `θ` to make the bound tightest; here `θ` will make the
variance smallest. For `θ > 0` (`s > 1`) the weight falls with `x`, so the
largest weight belongs to a hit just at the threshold and no single hit
can dominate. For `s < 1` the weight grows without bound with `x`.

Only hits contribute to the second moment, and on a hit `w² q = p²/q`:

    m₂(s) = E_q[w² 1{X > T}] = ∫_T^∞ s e^{−x(2 − 1/s)} dx = s e^{−(2 − 1/s)T}/(2 − 1/s),     s > ½.

For `s ≤ ½` the integral diverges (Exercise 4.16). The *relative variance
per sample* is `m₂/p² − 1`, and the relative standard error with `N` samples
is its square root over `√N`. Plain sampling (`s = 1`) has `m₂ = p` and a
relative variance `(1 − p)/p ≈ 10⁶`. `statkit.importance_weight_moment(k,
scale, threshold)` computes `E_q[(w 1{X > T})^k]`, finite for `s > (k − 1)/k`.

**Example 4.17** (The second moment of variance scaling). The program
evaluates `m₂(s)` in closed form and by quadrature, and checks that the
scaled exponential is the tilted one:

```text
--- Example 4.17: The second moment of variance scaling
     s      m2(s) closed form    m2(s) by quadrature   relative variance m2/p^2 - 1
    1.0    1.000000e-06         1.000000e-06          999999
    2.0    1.333333e-09         1.333333e-09          1332.33
    5.0    4.402481e-11         4.402481e-11          43.0248
   14.0    1.947438e-11         1.947438e-11          18.4744
   50.0    3.328931e-11         3.328931e-11          32.2893
```

Doubling the noise (`s = 2`) cuts the relative variance from about `10⁶` to
1332, because one sample in a thousand now crosses. At `s = 5` it is 43, at
`s = 14` it is 18.5, and at `s = 50` it rises again to 32: there is a minimum.

#### The Optimal Scale

In the variable `λ = 1/s`, `ln m₂ = −ln λ − (2 − λ)T − ln(2 − λ)`, and
`d ln m₂/dλ = −1/λ + T + 1/(2 − λ)`. Multiplying the zero condition by
`λ(2 − λ)` gives

    T λ² − 2(T + 1) λ + 2 = 0,     λ = [(T + 1) − √(T² + 1)]/T,

the root with `λ < 2`. `statkit.optimal_is_scale(T)` returns
`s* = 1/λ`. For large `T`, `√(T² + 1) ≈ T + 1/(2T)` and `s* ≈ T + ½`: the best
noisy receiver has a mean power just above the threshold, so a typical
sample lands at the edge of the event, where `q*` has most of its mass. The Chernoff tilt of [Chapter 3](03-limit-theorems.md#332-chernoffs-bound-and-the-rate-function), `θ = 1 − 1/T`, is `s = T`: large-deviation theory,
which knows nothing of variances, should do almost as well.

**Example 4.18** (The optimal scale and the Chernoff tilt). The program
finds `s*` three ways and compares the relative variances:

```text
--- Example 4.18: The optimal scale and the Chernoff tilt
T = 13.815511: s* = 1/lambda, T lambda^2 - 2(T + 1) lambda + 2 = 0: s* = 14.3336
root of d ln m2/d lambda = 0 by bisection: s* = 14.3336; direct minimization of m2: 14.3336
relative variance per sample: s* 18.469; Chernoff tilt s = T 18.482; plain s = 1 999999
variance reduction factor p(1 - p)/(m2 - p^2) at s*: 5.414e+04
```

The three routes agree on `s* = 14.3336`, half a unit above `T`. The relative
variance there is 18.469, and the Chernoff tilt gives 18.482, worse by less
than 0.1 %. The *variance reduction factor* is `5.414 × 10⁴`: one importance
sample is worth fifty-four thousand plain ones, and `10⁴` samples measure
`10⁻⁶` to `√(18.469/10⁴) = 4.3 %`.

#### Exercises

**Exercise 4.16.** Derive `m₂(s)` and show that it is infinite for `s ≤ ½`.
What causes the divergence?

<details><summary>Answer</summary>

`m₂ = ∫_T^∞ p²/q dx = ∫_T^∞ e^{−2x} s e^{x/s} dx = s ∫_T^∞ e^{−x(2 − 1/s)} dx`,
which equals `s e^{−(2 − 1/s)T}/(2 − 1/s)` for `2 − 1/s > 0` and diverges
otherwise. The proposal's tail `e^{−x/s}` is lighter than `p² = e^{−2x}`, so
`p²/q` is not integrable.

</details>

**Exercise 4.17.** Show that the relative variance at the Chernoff tilt
`s = T` is `eT²/(2T − 1) − 1`, which grows only linearly in `T = ln(1/p)`.
Evaluate it for `p = 10⁻⁶` and `p = 10⁻⁹`.

<details><summary>Answer</summary>

At `s = T`, `2 − 1/s = (2T − 1)/T` and `e^{−(2 − 1/T)T} = e · e^{−2T}`, so
`m₂/p² = eT²/(2T − 1)`. For `p = 10⁻⁶` (`T = 13.8155`) the relative variance
is 18.482; for `p = 10⁻⁹` (`T = 20.7233`) it is 27.862, against `10⁶` and `10⁹`
for plain sampling. The cost grows with the logarithm of the rarity, not
with the rarity: the estimator is *logarithmically efficient*.

</details>

### 4.3.3 Importance Sampling at Work, and Where It Fails

The closed forms predict how good each proposal is. Now run them, and then
break them.

#### Scanning the Proposal Scale

`statkit.importance_sampling_pfa(threshold, n_samples, rng, scale)` draws
noise powers from `Exp(scale)` by inverse transform, weights the hits, and
returns the estimate and its standard error from the sample standard
deviation of the weights:

```python
x = inverse_transform(Exponential(scale).ppf, rng, n_samples)
w = np.where(x > threshold, scale * np.exp(-x * (1 - 1 / scale)), 0.0)   # p(x)/q(x) on hits
return float(w.mean()), float(w.std(ddof=1) / math.sqrt(n_samples))
```

**Example 4.19** (Scanning the proposal scale). One run of `N = 10⁴` samples
at each of seven scales (seed 406), with `s = 1` plain sampling, beside the
closed-form relative standard error `√((m₂ − p²)/N)/p`:

```text
--- Example 4.19: Scanning the proposal scale
N = 10000 samples per run (seed 406), one run per scale
     s    rel. s.e. (closed form)    estimate +- s.e. (one run)    hits
     1.00      9.99999                0.000e+00 +- 0.0e+00              0.0
     2.00      0.36501                1.248e-06 +- 3.9e-07             10.0
     5.00      0.06559                1.030e-06 +- 6.5e-08            631.0
    13.82      0.04299                9.563e-07 +- 4.1e-08           3678.8
    14.33      0.04298                1.023e-06 +- 4.3e-08           3814.2
    50.00      0.05682                9.801e-07 +- 5.6e-08           7585.8
   200.00      0.10316                9.752e-07 +- 9.9e-08           9332.5
(last column: expected number of hits N e^(-T/s))
```

Plain sampling sees no hit and reports `0 ± 0` again. At `s = 2` about ten
hits give 37 %. From `s = 5` to `s = 50` the runs measure `10⁻⁶` to between
4 % and 7 %, each within about one standard error of the truth, and at `s*`
the standard error the run reports from its own weights agrees with the
closed form. Where plain sampling needs `10⁸` samples, `10⁴` suffice.

The minimum is *broad*: at `s = 5` and `s = 50` the relative error is still
6.6 % and 5.7 %, so the proposal need not be tuned finely. And it is
*asymmetric*: at `s = 200`, fourteen times the optimum, the error has grown
only 2.4 times, while at `s = 2`, one seventh of the optimum, it is 8.5 times
larger. Overshooting wastes samples on hits far beyond the threshold;
undershooting starves the event of hits, and as `s → ½` the variance
diverges. When unsure, err towards the noisier receiver. (Another route
around a rare event is *conditional Monte Carlo*: the radar engineering
book, §9.2.2, averaged the exact conditional crossing probability
`exp(−αZ/N)` of a CA-CFAR over simulated noise estimates `Z`.)

#### A Proposal with Too Light a Tail

When `p²/q` is not integrable over the event, here `s ≤ ½`, the estimator has
infinite variance. It is still unbiased, since `E_q[w 1_A] = p` for every
`s > 0`, and every run returns finite numbers, including a finite sample
standard error. But that standard error estimates a quantity that does not
exist. The rare draws deep in the tail carry enormous weights, and most
runs never see one: they underestimate, and their error bars, computed
without the missing giants, are too small. This is the second place where
intuition fails: *the error bar cannot reveal the problem*. Only the closed
form, or the tail of the weights, can. At `T = ln 10⁶` a proposal with
`s ≤ ½` almost never crosses at all, so the failure is easier to watch at
`T = ln 10`, `p = 0.1`.

**Example 4.20** (A proposal with too light a tail). The program makes 500
runs of `10⁴` samples at each of five scales (seed 417) and records the
median and mean estimate and how often `estimate ± 1.96 s.e.` covers 0.1:

```text
--- Example 4.20: A proposal with too light a tail
P(X > ln 10) = 0.1, N = 10000, 500 runs per scale (seed 417)
     s    m2 finite?   median estimate   mean estimate   runs whose +-1.96 s.e. covers 0.1   one run
   0.3      no         0.0663          0.0903            0.672                        0.1043 +- 0.0533
   0.4      no         0.0905          0.0970            0.828                        0.0753 +- 0.0147
   0.6      yes        0.0992          0.0998            0.948                        0.1005 +- 0.0074
   1.0      yes        0.1001          0.1001            0.948                        0.1011 +- 0.0030
   3.0      yes        0.1001          0.1001            0.950                        0.1009 +- 0.0017
```

Where `m₂` is finite the estimates centre on 0.1 and the intervals cover
95 % of the time, within the ±1 % binomial spread of 500 runs. At `s = 0.4`
and `s = 0.3` the median estimate is low and the nominal 95 % intervals
cover only 83 % and 67 % of the time. Even the mean of 500 runs is low at
`s = 0.3`, although the estimator is unbiased: its expectation is carried
by weights so rare that 500 runs have not met their share. The single run
in the last column, `0.1043 ± 0.0533`, looks perfectly respectable. At
`s = 0.6` the variance is finite but the fourth moment is not (that needs
`s > ¾`), so the reported standard error is itself noisy; it still covers.

#### Reading the Weights

Without the closed form, look at the weights. If one dominates the sum, the
estimate rests on one sample. Kish's *effective sample size* of a weighted
sample (Kish 1965),

    ESS = (Σ wᵢ)²/Σ wᵢ²,

equals `N` when all weights are equal and the number of hits in plain
sampling. For large `N` it tends to `N p²/m₂ = N/(1 + relative variance)`
(divide numerator and denominator by `N²` and apply the law of large
numbers), so a good proposal keeps it a large fraction of `N`, and an
infinite-variance one drives that fraction to zero. The name returns in
[§4.4](#44-correlated-samples) with the same meaning: the number of independent, equally weighted
draws the sample is worth.

**Example 4.21** (Reading the weights: Kish's effective sample size). One
run of `10⁴` at several scales for both thresholds (seed 418), with the
number of hits, the largest weight's share of the sum, and the ESS beside
`N p²/m₂`:

```text
--- Example 4.21: Reading the weights: Kish's effective sample size
one run of N = 10000 per scale (seed 418); ESS = (sum w)^2 / sum w^2, expected N p^2/m2
  threshold     s      hits   largest weight / sum   ESS     expected ESS
  ln 10       0.30        3     0.8159               1.5    0 (m2 infinite)
  ln 10       1.00      967     0.0010             967.0    1000.0
  ln 10       2.91     4522     0.0006            2596.4    2580.0
  ln 1e6      1.00        0       -                  0.0       0.0
  ln 1e6      5.00      623     0.0075             227.7     227.1
  ln 1e6     14.33     3823     0.0038             501.4     513.6
  ln 1e6    200.00     9100     0.0201             106.2      93.1
```

For the good proposals the ESS is close to `N p²/m₂` and no weight carries
more than about 2 % of the sum. At `s*` the run is worth about 500 equally
weighted samples; at `s = 200` only about 100, since the weights spread
widely although nearly every sample is a hit. The light-tailed run at
`s = 0.3` has three hits, one holding 82 % of the weight, and an ESS of 1.5:
the alarm the error bar did not ring. Report the ESS and the largest weight
share with every importance-sampling result.

#### Exercises

**Exercise 4.18.** How many samples do importance sampling at `s*` and plain
sampling need for 10 % relative error at `P_fa = 10⁻⁶`? Show that their
ratio is the variance reduction factor.

<details><summary>Answer</summary>

`18.469/0.01 = 1847` against `(1 − p)/(p · 0.01) ≈ 10⁸`, a ratio of
`5.414 × 10⁴`. Both are (variance per sample)/`(δ p)²`, so their ratio is
`p(1 − p)/(m₂ − p²)`, the variance reduction factor of Example 4.18.

</details>

**Exercise 4.19.** Show that for `½ < s < 1` importance sampling is worse than
plain sampling, and compute `m₂(0.75)/m₂(1)` at `T = ln 10⁶`.

<details><summary>Answer</summary>

For `s < 1` the proposal is a quieter receiver, and crossings are rarer
than under `p`. `m₂(0.75)/m₂(1) = 0.75 e^{−(2/3)T}/((2/3) e^{−T}) = 1.125 e^{T/3}`,
and `e^{T/3} = (10⁶)^{1/3} = 100`, so the ratio is 112.5.

</details>

## 4.4 Correlated Samples

Everything so far assumed independent draws. Two important sources of
samples are not independent: a Markov chain, such as the
Metropolis–Hastings sampler of [Chapter 10](10-bayesian-inference.md#1041-the-metropolishastings-algorithm), makes each draw from the
previous one, and a radar looking at the same clutter on successive pulses
sees a scene that has barely changed. This sub chapter measures what
correlation costs and how to quote an honest error bar anyway.

### 4.4.1 The Variance of a Correlated Mean

The formula `σ_f²/N` came from discarding the covariances between draws.
For a correlated series they must be kept.

#### Many Quotes, Few Independent Views

Let `f₁, …, f_N` be *stationary*: every `fₜ` has the same mean and variance
`σ_f²`, and the covariance of `fₜ` and `f_{t+k}` is `σ_f² ρ(k)`, where the
*autocorrelation* `ρ(k)` depends only on the lag, with `ρ(0) = 1`. The
variance of the mean is the sum of all `N²` covariances over `N²`; there are
`N − k` pairs at each lag `±k`, so

    Var(f̄) = (σ_f²/N) [1 + 2 Σ_{k=1}^{N−1} (1 − k/N) ρ(k)].

When the correlations die out within a few lags and `N` is large,

    Var(f̄) → 2τ_int σ_f²/N,     τ_int = ½ + Σ_{k≥1} ρ(k),     ESS = N/(2τ_int).

The *integrated autocorrelation time* `τ_int` measures, in steps, how long
the series remembers; the *effective sample size* ESS is the number of
independent draws that would give the same error bar. The course's
convention, shared with the computational-physics book, §10.4.1, and the
quantum field dynamics book, §12.3.2, puts the ½ inside `τ_int`, so that
independent draws have `τ_int = ½` and `ESS = N`. Other software uses
`τ = 1 + 2Σρ(k)`, twice ours, with `ESS = N/τ`: the same ESS under another name.

Correlation is a pundit repeating yesterday's opinion with small changes. A
week of columns is seven quotes but far fewer independent views, and a poll
that counted each column as a voter would claim a precision it does not
have. The naive error bar `σ_f/√N` is too small by the factor `√(2τ_int)`.

**Example 4.22** (The variance of a correlated mean, exactly). For
`ρ(k) = ρ^k` the bracket has the closed form
`1 + 2[ρ/(1 − ρ) − ρ(1 − ρ^N)/(N(1 − ρ)²)]`, with limit
`(1 + ρ)/(1 − ρ) = 2τ_int`. The program checks it against the direct sum and
tabulates `τ_int` for several `ρ`:

```text
--- Example 4.22: The variance of a correlated mean, exactly
AR(1), rho = 0.9: n Var(mean)/sigma^2 = 1 + 2 sum_(t<n) (1 - t/n) rho^t
      n     direct sum   closed form   limit 2 tau_int
      10       7.2762        7.2762     19.0000
     100      17.2000       17.2000     19.0000
    1000      18.8200       18.8200     19.0000
   10000      18.9820       18.9820     19.0000
tau_int = (1 + rho)/(2(1 - rho)) for several rho:
  rho = -0.50: tau_int =   0.1667, ESS/N = 1/(2 tau_int) = 3.0000
  rho =  0.00: tau_int =   0.5000, ESS/N = 1/(2 tau_int) = 1.0000
  rho =  0.50: tau_int =   1.5000, ESS/N = 1/(2 tau_int) = 0.3333
  rho =  0.90: tau_int =   9.5000, ESS/N = 1/(2 tau_int) = 0.0526
  rho =  0.99: tau_int =  99.5000, ESS/N = 1/(2 tau_int) = 0.0050
```

For `ρ = 0.9` the factor is 7.3 for ten samples and 18.82 for a thousand,
approaching 19; the correction term reflects the missing partners of the
first and last few draws. At `ρ = 0.9` one draw in 19 counts, at `ρ = 0.99`
one in 199. At `ρ = −0.5` the series alternates, errors cancel in the mean,
and the ESS is *three times* `N`. Negative correlation is a resource, used
deliberately by *antithetic* sampling, which pairs each uniform `U` with
`1 − U`.

#### The AR(1) Chain

The exactly solvable case is the *first-order autoregressive* chain,

    x_{t+1} = ρ x_t + √(1 − ρ²) ε_t,     ε_t ~ N(0, 1) independent.

If `x_t ~ N(0, 1)`, then `x_{t+1}` has variance `ρ² + (1 − ρ²) = 1`: the standard
normal is stationary. Multiplying by `x_{t−k}` and averaging gives
`ρ(k + 1) = ρ ρ(k)` (Exercise 4.20), so `ρ(k) = ρ^k` and
`τ_int = (1 + ρ)/(2(1 − ρ))`, which is 9.5 at `ρ = 0.9`.
`statkit.ar1_chain(rho, n, rng, n_chains)` starts it in its stationary law,
so no burn-in is needed, and filters all the `ε` at once with
`scipy.signal.lfilter`.

The AR(1) chain is not a toy: it *is* a Metropolis–Hastings chain. That algorithm ([Chapter 10](10-bayesian-inference.md#1041-the-metropolishastings-algorithm)) proposes a move from `x` to `y` with density `q(y | x)`
and accepts it with probability `min(1, π(y)q(x | y)/(π(x)q(y | x)))` for the
target `π`. With the proposal `y = ρx + √(1 − ρ²)ξ`, called *preconditioned
Crank–Nicolson* (Cotter et al. 2013), and the target `N(0, 1)`, the ratio is
identically 1, so every move is accepted and the chain is AR(1). Its
correlation is then purely the price of proposing small moves, which makes
it a useful model of a well-tuned sampler.

**Example 4.23** (AR(1) is a Metropolis–Hastings chain that never rejects).
The program evaluates the log Metropolis–Hastings ratio on `10⁵` pairs
`(x, y)` (seed 419) and checks a chain from `ar1_chain`:

```text
--- Example 4.23: AR(1) is a Metropolis-Hastings chain that never rejects
proposal y = rho x + sqrt(1 - rho^2) xi, target N(0, 1); 100000 pairs (seed 419)
max |log of the Metropolis-Hastings ratio| < 1e-12: every move accepted
ar1_chain(0.9, 1e5): mean -0.0215, variance 0.9913, lag-1 correlation 0.8983
```

The log ratio is zero to rounding: `π(y)q(x | y) = π(x)q(y | x)`, the
*detailed balance* of the computational-physics book, §10.2.1. Look at the
mean, `−0.0215`. Against the naive standard error `1/√10⁵ = 0.0032` it is
6.8 standard errors off, and one would hunt for a bug. With `τ_int = 9.5`
the true standard error is `√(19/10⁵) = 0.0138`, and the mean is 1.6 of
those from zero: nothing is wrong.

#### Exercises

**Exercise 4.20.** Derive `ρ(k) = ρ^k` for the AR(1) chain and sum the series
for `τ_int`.

<details><summary>Answer</summary>

`E[x_{t+1} x_{t−k}] = ρ E[x_t x_{t−k}] + √(1 − ρ²) E[ε_t x_{t−k}]`, and `ε_t` is
independent of the past, so `ρ(k + 1) = ρ ρ(k)` and `ρ(k) = ρ^k`. Then
`τ_int = ½ + ρ/(1 − ρ) = (1 + ρ)/(2(1 − ρ))`.

</details>

**Exercise 4.21.** An AR(1) chain has `ρ = 0.99`. Find `τ_int` and the chain
length needed for a standard error of 0.01 on the mean of a unit-variance
observable.

<details><summary>Answer</summary>

`τ_int = 1.99/0.02 = 99.5`, and `Var(x̄) = 2τ_int/n` gives
`n = 2τ_int/0.01² = 1.99 × 10⁶`, against `10⁴` for independent draws.

</details>

**Exercise 4.22.** For `ρ = −0.5`, show that `τ_int = 1/6`. Then apply the
windowed estimator of [§4.4.2](#442-estimating-τ_int-from-one-chain) to such a chain. What goes wrong?

<details><summary>Answer</summary>

`τ_int = 0.5/3 = 1/6`, so `Var(x̄) = 1/(3n)`; 2000 chains of 2000 (seed 435)
give `n Var(x̄) = 0.3241` against `⅓`. The window rule stops at the first
`W ≥ 6τ_int(W)`, and `τ_int(1) = ½ + ρ̂(1) ≈ 0`, so it stops at `W = 1`: on a
chain of `2 × 10⁵` (seed 434) it reports `τ_int = 0.0017`, an ESS of 294
times `N`, which is absurd. Summing to `W = 20` gives 0.1677. The
self-consistent window assumes a positive, decaying autocorrelation; for
alternating chains sum the autocorrelations in adjacent pairs, or check
with batch means.

</details>

### 4.4.2 Estimating τ_int from One Chain

In practice `ρ(k)` must be estimated from the very series whose error bar we
want.

#### The Empirical Autocorrelation

The natural estimate is

    ρ̂(k) = Σ_{t=1}^{N−k} (x_t − x̄)(x_{t+k} − x̄) / Σ_{t=1}^{N} (x_t − x̄)².

All lags at once cost `N²` operations as written, but by the Wiener–Khinchin
theorem the autocorrelation is the inverse Fourier transform of the power
spectrum, so two FFTs give every lag. Zero-padding to length `2N` stops the
FFT's circular wrap-around. `statkit.autocorrelation(x)` does exactly
that. Each `ρ̂(k)` is itself noisy; for AR(1), Bartlett's formula gives

    Var ρ̂(k) ≈ (1/N) [(1 + ρ²)(1 − ρ^{2k})/(1 − ρ²) − 2kρ^{2k}],

which grows from `(1 − ρ²)/N` at lag 1 to `(1 + ρ²)/((1 − ρ²)N)` at large lags:
a standard error near 0.0098 for `ρ = 0.9`, `N = 10⁵`, however small `ρ(k)`
has become.

**Example 4.24** (The empirical autocorrelation of one chain). One AR(1)
chain of `10⁵` with `ρ = 0.9` (seed 407), `ρ̂(k)` by FFT, against `0.9^k` and
against the direct sum:

```text
--- Example 4.24: The empirical autocorrelation of one chain
one chain of 100000 (seed 407); Bartlett s.e. of rho_hat(t) for AR(1)
   t    rho_hat(t)   0.9^t      Bartlett s.e.   direct sum (no FFT)
    1    0.90082     0.90000    0.00138         0.90082
    2    0.81173     0.81000    0.00255         0.81173
    5    0.59528     0.59049    0.00521         0.59528
   10    0.35875     0.34868    0.00770         0.35875
   20    0.12574     0.12158    0.00938         0.12574
   40    0.02282     0.01478    0.00975         0.02282
   80    -0.01405     0.00022    0.00976         -0.01405
```

The FFT and the direct sum agree to every digit. Each `ρ̂(k)` lies within
about 1.5 Bartlett standard errors of `0.9^k`, but from lag 1 to 40 every
estimate is *above* the truth: errors at neighbouring lags are strongly
correlated and do not average out when summed. At lag 80 the truth is
`2 × 10⁻⁴` and the estimate is pure noise.

#### The Self-Consistent Window

The sum for `τ_int` must therefore be cut at a window `W`,
`τ̂_int(W) = ½ + Σ_{k=1}^{W} ρ̂(k)`. A small `W` leaves out tail, a bias of
order `e^{−W/τ}`; a large `W` adds noise, a standard error near
`τ_int √(2(2W + 1)/N)` (Madras and Sokal 1988). The trade-off is that of the
optimal finite-difference step, truncation against rounding (the
computational-physics book, §1.4.1). Madras and Sokal take the smallest `W`
with

    W ≥ c τ̂_int(W),     c = 6,

which loses `e^{−6} = 0.25 %` of an exponential tail while keeping the noise
to a few per cent. `statkit.autocorr_time_window(x, c=6.0)` returns
`(τ_int, W)`, `integrated_autocorr_time(x)` the `τ_int` alone, and
`effective_sample_size(x)` the ratio `N/(2τ_int)`.

**Example 4.25** (The self-consistent window). The partial sums on the chain
of Example 4.24, beside the exact truncated sum `½ + ρ(1 − ρ^W)/(1 − ρ)`, and
the rule's choice:

```text
--- Example 4.25: The self-consistent window
     W    tau_int(W) estimated   exact 1/2 + rho(1 - rho^W)/(1 - rho)
      5          4.199                4.186
     10          6.417                6.362
     20          8.528                8.406
     40          9.694                9.367
     60          9.908                9.484
    200          8.974                9.500
   1000         10.542                9.500
  10000          9.638                9.500
smallest W >= 6 tau_int(W): W = 60, tau_int = 9.91 +- 0.49 (exact 9.50)
effective sample size N/(2 tau_int) = 5046 of 100000 (exact N/19 = 5263)
```

For small `W` both columns climb towards 9.5, and the gap to 9.5 is the
truncation bias: 3.1 at `W = 10`, 0.1 at `W = 40`. For large `W` the estimate
wanders, 8.97 at `W = 200` and 10.54 at `W = 1000`: noise with nothing left to
gain. The rule stops at `W = 60` with `τ_int = 9.91 ± 0.49`, within one
standard error of 9.5. The chain of `10⁵` is worth 5046 independent draws.

#### Two Checks: Many Chains and Binning

An estimate deserves an independent check. The most direct is to run many
independent chains and measure the spread of their means, which involves
no autocorrelation. A cheaper one from a single chain is *binning* (batch
means): cut the chain into blocks of length `B`, average each block, and
treat the block means as independent. For `B ≫ τ_int` they nearly are, and
`B Var(block mean)/σ_f²` tends to `2τ_int`; for finite `B` the exact value is
the bracket of Example 4.22 with `N = B`.

**Example 4.26** (Two checks of the error bar: many chains and binning).
After the long chain, the generator of seed 407 draws 400 chains of 1000;
then the program bins the long chain:

```text
--- Example 4.26: Two checks of the error bar: many chains and binning
400 chains of 1000 (seed 407, continued): sd of the chain means 0.1429
exact sd 0.1372; naive 1/sqrt(n) 0.0316 (ratio exact/naive 4.338; sqrt(2 tau_int) = 4.359)
binning the long chain: B Var(block mean)/Var(x) -> 2 tau_int
      B   blocks   estimate   exact for this B
     10    10000      7.299       7.276
    100     1000     17.623      17.200
   1000      100     15.298      18.820
```

The spread of the chain means, 0.1429, agrees with the exact 0.1372 (the
variances differ by 1.2 times the 7 % uncertainty of a variance from 400
values), and both are more than four times the naive `1/√1000`. Binning recovers `2τ_int` as the blocks grow: 7.3 for blocks of
10 (as predicted for so short a block), 17.6 for 100, and 15.3 for
1000, which is 1.3 of its own standard errors low, since a variance from
100 blocks is uncertain by 14 %. Long blocks remove the bias but leave few
blocks.

#### Exercises

**Exercise 4.23.** Evaluate the Madras–Sokal standard error of `τ̂_int` for
Example 4.25 (`τ_int = 9.5`, `W = 60`, `N = 10⁵`). How long a chain would give
`τ_int` to 1 %?

<details><summary>Answer</summary>

`9.5 √(2 × 121/10⁵) = 0.467`. For 1 %, `√(242/N) = 0.01`, so `N = 2.42 × 10⁶`.
Error bars on error bars are expensive.

</details>

**Exercise 4.24.** The `emcee` package defines `τ = 1 + 2Σρ(k)` and takes the
smallest window `M ≥ c′τ(M)`. Express its `τ` for Example 4.25 and find the
`c′` that reproduces our `c = 6`.

<details><summary>Answer</summary>

`τ_emcee = 2τ_int = 19.82`. Our rule `W ≥ 6τ_int(W) = 3τ_emcee(W)` is theirs
with `c′ = 3` (their default is 5). The ESS is the same in both conventions.

</details>

### 4.4.3 Correlated Clutter in One Dwell

The same arithmetic decides how well a radar can measure its clutter
background from one dwell, and it is the third place where intuition
fails.

#### Gaussian-Spectrum Clutter

Ground clutter moves a little, as trees sway and the platform vibrates, so
the complex samples of one range cell change slowly from pulse to pulse. A
common model gives the clutter a Gaussian Doppler spectrum of standard
deviation `σ_f` (the radar engineering book, §8.2.2), and the
Wiener–Khinchin theorem turns it into the pulse-to-pulse correlation. At
lag `k`, time `t = k/PRF`,

    ρ(k) = exp(−2π²σ_f² k²/PRF²) = exp(−t²/(2τ_c²)),     τ_c = 1/(2πσ_f).

The narrower the spectrum, the longer the memory: `τ_c σ_f = 1/(2π)`, the
reciprocity behind Gabor's time–frequency limit (the quantum mechanics
book, §3.4.3).

**Example 4.27** (The pulse-to-pulse correlation of clutter). For
`σ_f = 10 Hz` at a PRF of 1 kHz the program tabulates `ρ(k)` and the power
correlation `|ρ(k)|²`, and checks `ρ` against a numerical Fourier transform of
the spectrum:

```text
--- Example 4.27: The pulse-to-pulse correlation of clutter
Gaussian Doppler spectrum sigma_f = 10 Hz, PRF = 1000 Hz: rho(k) = exp(-2 pi^2 sigma_f^2 k^2/PRF^2)
   k    t (ms)   rho(k)    |rho(k)|^2 (power)
    1       1    0.9980    0.9961
    2       2    0.9921    0.9843
    4       4    0.9689    0.9388
    8       8    0.8813    0.7767
   16      16    0.6033    0.3640
   31      31    0.1500    0.0225
correlation time tau_c = 1/(2 pi sigma_f) = 15.9 ms; dwell 32 ms = 2.01 tau_c
```

Successive pulses are correlated at 0.998, pulses 16 ms apart still at
0.60. The 32-pulse dwell lasts only two correlation times.

#### The Effective Number of Pulses

CFAR and clutter-map estimators (the radar engineering book, §9.2) average
the *power* `|z|²`. For a circular complex Gaussian pair with correlation
`ρ_ij` and unit power, Isserlis' theorem gives
`E|z_i|²|z_j|² = 1 + |ρ_ij|² + |E z_i z_j|²`, and circularity makes the last term
zero, so the powers have correlation `|ρ_ij|²`. The variance formula of
[§4.4.1](#441-the-variance-of-a-correlated-mean) with `|ρ(k)|²` gives the effective number of pulses,

    ESS = N/(1 + 2 Σ_{k=1}^{N−1} (1 − k/N) |ρ(k)|²) = N²/Σ_{i,j} |ρ_ij|²,

the second form being the same sum as a quadratic form over the
correlation matrix.

**Example 4.28** (How many independent samples is a dwell worth?). The
program evaluates the ESS both ways, then simulates 20,000 dwells of
correlated clutter (seed 408) by colouring white noise with a square root
of the correlation matrix:

```text
--- Example 4.28: How many independent samples is a dwell worth?
ESS of the mean power = N/(1 + 2 sum (1 - k/N) |rho(k)|^2) = 1.58; N^2/sum_ij |rho_ij|^2 = 1.58
Monte Carlo, 20000 dwells (seed 408): var of the dwell's mean power 0.6333, 1/var = 1.58
power covariance at lag 4: E|z0|^2|z4|^2 - 1 = 0.9442 (|rho(4)|^2 = 0.9388)
relative s.e. of one dwell's clutter power: 0.797 (independent pulses: 0.177)
```

The dwell's mean power has the variance of 1.58 independent samples, and
the simulation agrees; the lag-4 covariance confirms `|ρ|²`. The 32 pulses
are worth fewer than two, and one dwell estimates the clutter power to
80 %, not the 18 % that "32 samples" suggests. Average over
what *is* independent: range cells, which see different scatterers, or
dwells separated by several correlation times, not pulses within a dwell.
A quantum experiment can fall into the same trap: photon counts taken
while a laser's intensity drifts are correlated from bin to bin, and their
naive error bar is too small for the same reason.

#### Exercises

**Exercise 4.25.** Repeat Example 4.28 for faster clutter, `σ_f = 50 Hz`.

<details><summary>Answer</summary>

`ρ(1) = exp(−2π² × 2500/10⁶) = 0.9518`, `τ_c = 3.2 ms`, and the dwell spans
ten correlation times. The ESS is 6.00: better, but still far from 32.

</details>

**Exercise 4.26.** How many independent dwells must be averaged to measure
the clutter power to 10 % with `σ_f = 10 Hz`? How many with independent
pulses?

<details><summary>Answer</summary>

Each dwell is worth 1.5754 samples of relative variance 1 (an exponential
power), so `D` dwells give relative variance `1/(1.5754 D) = 0.01` at
`D = 63.5`: 64 dwells. Independent pulses would need `100/32`, so 4.

</details>

## Further reading

- N. Metropolis and S. Ulam, *The Monte Carlo method*, Journal of the American Statistical Association, 1949.
- J. von Neumann, *Various techniques used in connection with random digits*, National Bureau of Standards Applied Mathematics Series, 1951.
- H. Kahn and A. W. Marshall, *Methods of reducing sample size in Monte Carlo computations*, Journal of the Operations Research Society of America, 1953.
- G. E. P. Box and M. E. Muller, *A note on the generation of random normal deviates*, Annals of Mathematical Statistics, 1958.
- G. Marsaglia and T. A. Bray, *A convenient method for generating normal variables*, SIAM Review, 1964.
- L. Kish, *Survey Sampling*, Wiley, 1965.
- K. S. Shanmugan and P. Balaban, *A modified Monte-Carlo simulation technique for the evaluation of error rate in digital communication systems*, IEEE Transactions on Communications, 1980.
- N. Madras and A. D. Sokal, *The pivot algorithm: a highly efficient Monte Carlo method for the self-avoiding walk*, Journal of Statistical Physics, 1988.
- C. P. Robert and G. Casella, *Monte Carlo Statistical Methods*, 2nd ed., Springer, 2004.
- S. L. Cotter, G. O. Roberts, A. M. Stuart and D. White, *MCMC methods for functions: modifying old algorithms to make them faster*, Statistical Science, 2013.
