# Statistical Inference for Physics and Signals — Theory Companion

[DOCUMENTATION.md](DOCUMENTATION.md) explains what each chapter's notebook
explores and what every function of [`statkit.py`](statkit.py) computes. This
companion explains **why**: the derivations behind each result, the closed
forms and second methods the numerics are checked against, and the places
where a naive estimator, interval or test misleads. Each chapter has four
parts: *Theory*, *Worked example*, *Exercises* (with answers) and *Test
sketch*.

The reader knows calculus, linear algebra and Python with NumPy, and has met
(or is meeting) the [quantum-mechanics](../quantum-mechanics/THEORY.md) and
[radar-engineering](../radar-engineering/THEORY.md) courses. No statistics is
assumed. Two data sets run through the course, regenerated from fixed seeds
in every chapter: a spin-½ experiment (shots in chosen bases, photon counts,
a Rabi scan) and a pulse-Doppler radar's returns (receiver noise, Swerling
targets, clutter, a tracked aircraft). Each chapter asks a new question of
the same data.

Every number below is printed and checked by
[`theory_examples.py`](theory_examples.py), which uses the same module the
notebooks in [`notebooks/`](notebooks/) import:

```bash
make theory     # runs theory_examples.py: NumPy and SciPy only, no Jupyter
```

```text
=============================================
 theory scorecard: 575 / 575 checks passed
=============================================
```

Platform for every number: x86-64 Linux, Python 3.13, NumPy 2.x, SciPy 1.15+.
Every random number comes from a seeded `numpy.random.default_rng`. Monte
Carlo results are asserted against their closed forms within a stated
number of standard errors, never to their last digit, and results are
printed to at most about eight significant digits so they do not depend on
the linear-algebra library.

`statkit.py` is built on four abstract base classes that the chapters
share:

| Class | Interface | Used for |
|---|---|---|
| `Distribution` | `pdf`, `logpdf`, `cdf`, `sf`, `sample(rng, n)`, `mean`, `var` | noise and target laws, Born-rule outcomes, sampling distributions |
| `Estimator` | `fit(data)`, `fisher(theta, n)` | moments, maximum likelihood, posterior means |
| `Test` | `statistic(data)`, `threshold(p_fa)`, `decide(data, p_fa)` | Neyman–Pearson detectors, CFAR, Bell tests, sequential tests |
| `IntervalMethod` | `interval(data, level)` | Wald, Wilson, Clopper–Pearson, profile likelihood, bootstrap, credible intervals |

Each chapter's *Test sketch* is a set of assertions that runs as written,
from this directory, after

```python
import math
import numpy as np
from scipy import special, stats, optimize
import statkit as sk
```

## Table of Contents

1. [Probability, Random Variables and Born's Rule](#chapter-1--probability-random-variables-and-borns-rule)
2. [The Distributions of Counting and Noise](#chapter-2--the-distributions-of-counting-and-noise)
3. [Limit Theorems](#chapter-3--limit-theorems)
4. [Monte Carlo and Sampling](#chapter-4--monte-carlo-and-sampling)
5. [Descriptive Statistics, Order Statistics and the Empirical Distribution](#chapter-5--descriptive-statistics-order-statistics-and-the-empirical-distribution)
6. [Point Estimation and Maximum Likelihood](#chapter-6--point-estimation-and-maximum-likelihood)
7. [Fisher Information and the Cramér–Rao Bound](#chapter-7--fisher-information-and-the-cramérrao-bound)
8. [Hypothesis Testing and Detection](#chapter-8--hypothesis-testing-and-detection)
9. [Confidence Intervals and Resampling](#chapter-9--confidence-intervals-and-resampling)
10. [Bayesian Inference](#chapter-10--bayesian-inference)
11. [Least Squares, Model Fitting and Spectral Estimation](#chapter-11--least-squares-model-fitting-and-spectral-estimation)
12. [Sequential Inference: The Kalman Filter and Sequential Tests](#chapter-12--sequential-inference-the-kalman-filter-and-sequential-tests)
13. [Further reading](#further-reading)

---

## Chapter 1 — Probability, Random Variables and Born's Rule

### Theory

**Kolmogorov's axioms.** A probability space is a triple `(Ω, 𝓕, P)`: a
sample space `Ω`, a σ-algebra `𝓕` of events (containing `Ω`, closed under complement and
countable union), and a measure `P` with `P(A) ≥ 0`, `P(Ω) = 1` and
`P(∪Aᵢ) = Σ P(Aᵢ)` for disjoint events (Kolmogorov 1933). Everything else
is derived: `P(Aᶜ) = 1 − P(A)`, inclusion–exclusion, and continuity along
monotone sequences of events. For `P(B) > 0` the conditional probability is
`P(A | B) = P(A ∩ B)/P(B)`. If the events `Hᵢ` partition `Ω`, the law of total
probability and Bayes' theorem follow in two lines:

    P(D) = Σᵢ P(D | Hᵢ) P(Hᵢ),     P(H | D) = P(D | H) P(H) / P(D).

For two hypotheses the odds form is the one to remember:

    P(H₁ | D)/P(H₀ | D) = Λ(D) · P(H₁)/P(H₀),     Λ(D) = P(D | H₁)/P(D | H₀).

The likelihood ratio `Λ` carries everything the data say. It becomes the
optimal detector in [§8](#chapter-8--hypothesis-testing-and-detection), and
the prior becomes a modelling choice in
[§10](#chapter-10--bayesian-inference).

**Random variables and change of variables.** A random variable is a
measurable map `X: Ω → ℝ`, described by its distribution function
`F(x) = P(X ≤ x)` and, when it exists, a density `p = F′`. For a monotone
map `Y = g(X)`, probability is conserved interval by interval, so

    p_Y(y) = p_X(x) |dx/dy|,     x = g⁻¹(y).

In `n` dimensions the factor is the absolute Jacobian determinant. The mean
is `E X = ∫ x p(x) dx` and the variance `Var X = E(X − E X)²`.

**From I/Q noise to the Rayleigh envelope.** The radar course's receiver
noise ([radar-engineering, Chapter 4](../radar-engineering/THEORY.md#chapter-4--noise-and-detection))
is `z = I + iQ` with independent `I, Q ~ N(0, σ²)` and `σ² = 1/2`, so that
`E|z|² = 1`. In polar coordinates `dI dQ = r dr dφ`, and the joint density
becomes

    p(r, φ) = (r/(2πσ²)) e^{−r²/(2σ²)},     r ≥ 0,  0 ≤ φ < 2π.

It factorizes. The phase is uniform and independent of the envelope, and
the envelope is Rayleigh, `p(r) = (r/σ²) e^{−r²/(2σ²)}`, with mean
`σ√(π/2)` and variance `(2 − π/2)σ²`. The power `P = r²` has
`|dr/dP| = 1/(2√P)`, so

    p(P) = (1/(2σ²)) e^{−P/(2σ²)},     P(P > T) = e^{−T}   (2σ² = 1):

an exponential law of unit mean. A square-law detector with false-alarm
probability `P_fa` therefore thresholds the power at `T = ln(1/P_fa)`,
13.8155 for `10⁻⁶`, or the envelope at `√T = 3.716922`, which is the
radar course's `5.2565σ`.

**Born's rule as a probability law.** A qubit's state is
`ρ = (1 + r·σ)/2` with Bloch vector `|r| ≤ 1`. Measuring the spin along a
unit vector `n` has the two outcomes `±1` with projectors
`Π_± = (1 ± n·σ)/2`, and Born's rule (Born 1926;
[quantum-mechanics, Chapter 8](../quantum-mechanics/THEORY.md#chapter-8--spin-one-half))
gives

    P(±1) = tr(ρ Π_±) = (1 ± r·n)/2.

For a fixed axis this is an ordinary Kolmogorov space with two points:
`BornOutcomes(r, n)` is the law with mean `r·n` and variance
`1 − (r·n)²`. The course's qubit has `θ = π/3`, `φ = 0`, so
`r = (0.8660254, 0, 0.5)` and `p_z = 0.75`, `p_x = 0.9330127`, `p_y = 0.5`.
Repeated preparations give independent shots, and the number of `+1`
outcomes in `N` shots is binomial
([§2](#chapter-2--the-distributions-of-counting-and-noise)).

**Where intuition fails: outcomes that were not measured.** The law of total
probability needs one sample space in which "the `x` outcome was `+`" is an
event. Suppose it were, even when only `z` is measured. Each `x` eigenstate
gives `z = +1` with probability ½, so

    Σ_s P(x = s) P(z = + | x = s) = ½,

whatever the state. Born's rule says `(1 + r_z)/2 = 0.75`. When the `x`
measurement is actually made, and its result discarded, the state becomes
`Σ_s Π_s ρ Π_s` (the projection postulate, von Neumann 1932), the
off-diagonal elements in the `x` basis vanish, and `P(z = +)` is indeed ½.
The difference, `r_z/2 = 0.25`, is interference. Each measurement context is
its own probability space, and quantum mechanics is a family of Kolmogorov
models, one per context, not one joint model. For one qubit a joint model
with the right marginals can still be built by hand. For entangled pairs
none can, and the CHSH test of
[§8](#chapter-8--hypothesis-testing-and-detection) is the statistical form
of that statement
([quantum-mechanics, Chapter 12](../quantum-mechanics/THEORY.md#chapter-12--identical-particles-entanglement-and-bells-theorem)).

**Where the naive code fails: the missing Jacobian.** Substituting `r = √P`
into the Rayleigh density without the factor `|dr/dP|` gives a function of
`P` whose integral is `Γ(3/2)(2σ²)^{3/2}/σ² = √π`, not 1. Code that
transforms a histogram's bin centres and keeps the bin heights has the same
bug.

**Bayes and the base rate.** A search radar tests `10⁶` cells per scan at
`P_fa = 10⁻⁶`, and one of them holds a target detected with `P_d = 0.9`.
The likelihood ratio of an alarm is `0.9/10⁻⁶ = 9 × 10⁵`, and the prior
odds are `10⁻⁶/(1 − 10⁻⁶)`. The posterior odds are 0.900001, so an alarm
means a target with probability 0.47. The detector is excellent and the
alarm is still a coin toss, because one false alarm per scan is expected
and so is one target. This is why trackers confirm detections over several
scans (M-of-N, [§2](#chapter-2--the-distributions-of-counting-and-noise);
[radar-engineering, Chapter 11](../radar-engineering/THEORY.md#chapter-11--tracking)),
and why radar engineers specify a false-alarm *rate* rather than a
probability.

### Worked example

The program measures the running qubit 1000 times in each of the `z`, `x`
and `y` bases (seed 101) with `BornOutcomes`. It checks each Born
probability against `tr(ρΠ₊)` and each count against `Np ± 3√(Np(1 − p))`.
It then estimates the Bloch vector by inverting `p = (1 + r_i)/2`:

```text
--- 1.1 Born's rule for the running qubit (theta = pi/3, phi = 0)
  Bloch vector r = (0.8660254, 0.0000000, 0.5000000)
  [PASS] p_z = (1 + r.n)/2 vs tr(rho P_+): got 0.75, expected 0.75 (tol 1e-15)
  [PASS] p_x = (1 + r.n)/2 vs tr(rho P_+): got 0.9330127, expected 0.9330127 (tol 1e-15)
  [PASS] p_y = (1 + r.n)/2 vs tr(rho P_+): got 0.5, expected 0.5 (tol 1e-15)
  p_z = 0.7500000, p_x = 0.9330127, p_y = 0.5000000
  [PASS] p_x = (1 + sin(pi/3))/2: got 0.9330127, expected 0.9330127 (tol 1e-15)
  1000 shots per basis, seed 101:
    basis   p        up    N p     sd     z-score   r_est = 2 k/N - 1
    z     0.7500    756   750.0  13.69   +0.44     +0.512
  [PASS] z: count within 3 sd of N p
    x     0.9330    942   933.0   7.91   +1.14     +0.884
  [PASS] x: count within 3 sd of N p
    y     0.5000    490   500.0  15.81   -0.63     -0.020
  [PASS] y: count within 3 sd of N p
  estimated Bloch vector (0.884, -0.020, 0.512), length 1.022
  [PASS] BornOutcomes: mean 2p - 1 and variance 1 - (2p - 1)^2 = 4 p (1 - p)
```

Every count is within about one standard deviation of its mean, yet the
estimated Bloch vector has length 1.022, and no state has `|r| > 1`. The
plain inversion of three noisy frequencies can leave the Bloch ball. Here
most of the excess comes from the `x` count, 1.14 standard deviations high.
[§6](#chapter-6--point-estimation-and-maximum-likelihood) replaces the
inversion with a maximum-likelihood estimate that stays physical.

Next, `z` is measured directly, and after an unread `x` measurement, both
with `measure_unread` and with 100,000 simulated shots (seed 102):

```text
--- 1.2 Measuring x in between: no law of total probability over unmeasured outcomes
  P(z+) measured directly: 0.750000; after an unread x measurement: 0.500000
  sum over x outcomes of P(x) P(z+ | x) = 0.500000; interference term r_z/2 = 0.250000
  [PASS] P(z+) direct = (1 + r_z)/2: got 0.75, expected 0.75 (tol 1e-15)
  [PASS] P(z+) after x (projection postulate: sum_s P_s rho P_s) = 1/2: got 0.5, expected 0.5 (tol 1e-15)
  [PASS] difference = r_z/2: got 0.25, expected 0.25 (tol 1e-15)
  Monte Carlo, 100000 shots each (seed 102): direct 0.7524, via x 0.5028 (3 s.e. = 0.0041, 0.0047)
  [PASS] Monte Carlo direct P(z+) within 3 s.e.: got 0.75237, expected 0.75 (tol 0.0041)
  [PASS] Monte Carlo P(z+) via x within 3 s.e.: got 0.5028, expected 0.5 (tol 0.0047)
```

Then 10⁶ samples of `complex_noise` (seed 103) against the Rayleigh and
exponential laws. The standard error of the sample variance uses the
fourth central moment, computed by quadrature:

```text
--- 1.3 Receiver noise: I/Q Gaussians -> Rayleigh envelope -> exponential power
  [PASS] Rayleigh pdf (Jacobian r/(2 pi sigma^2), integrated over phase) = scipy.stats.rayleigh
  [PASS] power pdf p_R(sqrt P)/(2 sqrt P) = Exponential(1) pdf
  total mass of p_R(sqrt P) without the Jacobian: 1.7724539 (sqrt(pi) = 1.7724539); with it: 1.0000000
  [PASS] naive mass = Gamma(3/2) (2 sigma^2)^(3/2)/sigma^2 = sqrt(pi): got 1.772453851, expected 1.772453851 (tol 1e-09)
  [PASS] mass with |dr/dP| = 1/(2 sqrt P): got 1, expected 1 (tol 1e-09)
  1000000 complex samples (seed 103), sigma^2 = 1/2 per quadrature:
    mean |z|   = 0.8857   (sigma sqrt(pi/2) = 0.886227)
    var |z|    = 0.2144   ((2 - pi/2) sigma^2 = 0.214602)
    mean |z|^2 = 0.9989   (1)
    P(|z|^2 > ln 100) = 0.00987   (0.01)
  [PASS] mean envelope within 3 s.e.: got 0.885744, expected 0.886227 (tol 0.0014)
  [PASS] envelope variance within 3 s.e. (from the 4th central moment): got 0.214383, expected 0.214602 (tol 0.00096)
  [PASS] mean power within 3 s.e.: got 0.998926, expected 1 (tol 0.003)
  [PASS] P(power > ln 100) within 3 s.e.: got 0.009871, expected 0.01 (tol 0.0003)
  P_fa = 1e-6: power threshold T = ln 1e6 = 13.815511; envelope threshold sqrt(T) = 3.716922 = 5.2565 sigma
  samples above T among the 1000000: 2 (expected 1)
  [PASS] Exponential(1).sf(T) = 1e-6: got 1e-06, expected 1e-06 (tol 1e-18)
  [PASS] Rayleigh.sf(sqrt T) = Exponential.sf(T): got 1e-06, expected 1e-06 (tol 1e-18)
  [PASS] count above T is plausible for Poisson(1) (<= 6, P(> 6) = 8e-5)
```

The naive "density" has mass 1.7724539, which is `√π`. The two samples
above `T` among 10⁶ are the expected one, give or take Poisson noise. A
million samples cannot measure a probability of `10⁻⁶`
([§4](#chapter-4--monte-carlo-and-sampling) shows how importance sampling
can).

Last, the alarm posterior from `bayes_posterior`, by the odds form, and by
20,000 simulated scans (seed 104), each with one target cell and
`10⁶ − 1` noise cells, drawn as binomial counts. The tolerance is three
standard errors of the ratio by the delta method:

```text
--- 1.4 Bayes: what an alarm means (one target in 10^6 cells)
  prior 1e-6, P_d = 0.9, P_fa = 1e-6: P(target | alarm) = 0.4736845
  likelihood ratio P_d/P_fa = 900000; posterior odds = 0.900001
  [PASS] Bayes formula vs odds form LR x prior odds: got 0.47368446, expected 0.47368446 (tol 1e-15)
  20000 simulated scans (seed 104): 17985 target alarms, 19921 false alarms; fraction real 0.4745 (3 s.e. = 0.0056)
  [PASS] simulated fraction of real alarms within 3 s.e. (delta method): got 0.474463, expected 0.473684 (tol 0.0056)
```

The simulation agrees with Bayes' theorem: of all the alarms, a little
under half came from the target.

### Exercises

1. For the running qubit, what is the probability of `+1` along
   `n = (1, 1, 0)/√2`? Along which axis is `+1` certain?
2. Show from `p(r, φ)` that the phase of receiver noise is uniform and
   independent of the envelope. With unit noise power, what is
   `P(|z| > 1)`?
3. The radar of the last example alarms in the same cell on two scans, and
   the scans are independent under both hypotheses. What is the probability
   of a target now?
4. Find the median of the Rayleigh envelope for unit noise power, and
   compare it with the mean.

<details><summary>Answers</summary>

1. `r·n = sin(π/3)/√2`, so `P = (1 + 0.6123724)/2 = 0.8061862`. Along
   `n = r/|r|` (here `r` itself, a pure state) the probability is 1.
2. `p(r, φ)` is a product of a function of `r` and the constant `1/(2π)`,
   so the two are independent and `φ` is uniform. With `σ² = 1/2`,
   `P(|z| > a) = e^{−a²}`, and `P(|z| > 1) = e⁻¹ = 0.3678794`.
3. The likelihood ratio squares, `(0.9/10⁻⁶)² = 8.1 × 10¹¹`, and the
   posterior is 0.99999877. Two looks turn a coin toss into near certainty,
   which is the case for M-of-N confirmation.
4. Solve `1 − e^{−m²/(2σ²)} = ½`: `m = σ√(2 ln 2) = √(ln 2) = 0.8325546`,
   below the mean 0.886227 because the density is skewed right.

```text
  --- exercise answers
  ex1: r.n = 0.6123724, P(+) along (1, 1, 0)/sqrt 2 = 0.8061862; along r/|r|: 1.0000000
  [PASS] ex1: (1 + sin(pi/3)/sqrt 2)/2 vs tr(rho P_n): got 0.80618622, expected 0.80618622 (tol 1e-15)
  ex2: P(|z| > 1) = exp(-1) = 0.3678794
  [PASS] ex2: Rayleigh.sf(1) vs scipy.stats.rayleigh: got 0.36787944, expected 0.36787944 (tol 1e-15)
  ex3: two independent alarms: likelihood ratio 8.10e+11, P(target | 2 alarms) = 0.99999877
  [PASS] ex3: posterior = odds/(1 + odds), odds = LR^2 x prior odds: got 0.999998765, expected 0.999998765 (tol 1e-15)
  ex4: median envelope sigma sqrt(2 ln 2) = sqrt(ln 2) = 0.8325546
  [PASS] ex4: median vs scipy.stats.rayleigh.median: got 0.83255461, expected 0.83255461 (tol 1e-15)
```
</details>

### Test sketch

```python
r = np.array([np.sin(np.pi / 3), 0.0, 0.5])
assert abs(sk.born_probability(r, [0, 0, 1]) - 0.75) < 1e-15
assert abs(sk.born_probability(r, [1, 0, 0]) - (1 + np.sqrt(3) / 2) / 2) < 1e-15
b = sk.BornOutcomes(r, [0, 1, 0])
assert abs(b.mean()) < 1e-15 and abs(b.var() - 1) < 1e-15
rho = sk.measure_unread(sk.density_matrix(r), [1, 0, 0])
assert abs(np.trace(rho @ sk.projector([0, 0, 1])).real - 0.5) < 1e-15
ray, ex = sk.Rayleigh(1 / np.sqrt(2)), sk.Exponential(1.0)
x = np.linspace(0, 5, 51)
assert np.allclose(ray.pdf(x), stats.rayleigh(scale=1 / np.sqrt(2)).pdf(x), rtol=1e-13)
assert abs(ex.sf(np.log(1e6)) - 1e-6) < 1e-18 and abs(ray.sf(np.sqrt(np.log(1e6))) - 1e-6) < 1e-18
z = sk.complex_noise(np.random.default_rng(103), 1_000_000)
assert abs(np.mean(np.abs(z) ** 2) - 1) < 3e-3
assert abs(np.mean(np.abs(z)) - ray.mean()) < 3 * np.sqrt(ray.var() / 1e6)
assert abs(sk.bayes_posterior(1e-6, 0.9, 1e-6) - 0.9 / 1.899999) < 1e-12
```

---

## Chapter 2 — The Distributions of Counting and Noise

### Theory

**Binomial.** The number `K` of `+1` outcomes in `N` independent shots of
probability `p` is a sum of Bernoulli variables, so

    P(K = k) = C(N, k) pᵏ q^{N−k},     E K = Np,     Var K = Npq,     q = 1 − p.

For the qubit's `z` basis, `N = 1000` and `p = 0.75` give `750 ± 13.69`.
In code, `q^{N−k}` should be `exp((N − k) log1p(−p))`: rounding `1 − p`
before raising it to a large power loses digits when `p` is small.

**Poisson.** Let `N → ∞` with `Np = λ` fixed. Then `C(N, k)pᵏ → λᵏ/k!` and
`q^N → e^{−λ}`, so `P(k) = λᵏ e^{−λ}/k!`, with mean and variance `λ`.
Le Cam (1960) bounds the error: a sum of independent Bernoulli(`pᵢ`)
variables is within total-variation distance `Σ pᵢ²` of Poisson(`Σ pᵢ`).
The false alarms of `10⁶` radar cells at `10⁻⁶` are Poisson(1) to within
`10⁻⁶`. The spin count is not Poisson at all: a Poisson model with mean 750
would double its standard deviation, because `p` is not small.

**Photon counts.** A coherent state `|α⟩` gives a Poisson photon number
with `λ = |α|²`
([quantum-mechanics, Chapter 5](../quantum-mechanics/THEORY.md#chapter-5--the-harmonic-oscillator)).
Any classical field gives a Poisson count *conditional on* its intensity
`I`, so by the law of total variance

    Var n = E(Var(n | I)) + Var(E(n | I)) = E n + η² Var I ≥ E n,

for detection efficiency `η` (Mandel's formula; Mandel 1959). The Fano factor
`F = Var n/E n` is at least 1 for every classical source, and Mandel's
`Q = F − 1` (Mandel 1979) is negative only for nonclassical light. A
single thermal mode is a circular Gaussian field, the same law as receiver
noise in [§1](#chapter-1--probability-random-variables-and-borns-rule), so
its intensity is exponential. A Poisson count mixed over an exponential
intensity of mean `μ` is geometric (Bose–Einstein):

    P(n) = ∫₀^∞ (e^{−x} xⁿ/n!) (e^{−x/μ}/μ) dx = μⁿ/(1 + μ)^{n+1},     Var n = μ + μ².

At the course's mean of 4 photons, thermal light has variance 20 and
`F = 5`. A number state `|8⟩` detected with efficiency ½ gives
Binomial(8, ½): mean 4, variance 2, `F = ½`, sub-Poissonian. Loss pushes
`F` toward 1: binomial thinning with efficiency `η` gives
`F′ = 1 + η(F − 1)`, so a Poisson count stays Poisson and every other
count moves toward it.

**Gaussian, χ² and Gamma.** A sum of `k` squared standard normals is
χ²_k, which is Gamma with shape `k/2` and scale 2. The radar noise power
`|z|² = (I² + Q²)` with `σ² = 1/2` is `χ²₂/2`, the unit exponential, and
the noncoherent sum of `N` such powers is Gamma(`N`, 1). Its threshold
comes from the inverse regularized incomplete gamma function;
[§3](#chapter-3--limit-theorems) shows what goes wrong when it is replaced
by a Gaussian.

**Rice and Marcum.** A steady echo of amplitude `ν` in the same noise has
the Rice envelope
`p(r) = (r/σ²) e^{−(r² + ν²)/(2σ²)} I₀(rν/σ²)` (Rice 1944–45), and
`2|z|²` is noncentral χ²₂ with noncentrality `2ν²`. With noise power 1 and
`SNR = ν²`, the square-law detector's detection probability is the Marcum
function:

    P_d = Q₁(√(2 SNR), √(2T)),     T = ln(1/P_fa).

`marcum_q` evaluates it as the noncentral χ² survival function, and the
program checks it against the integral of the Rice density.

**Swerling targets as χ² SNRs.** A target made of many comparable
scatterers has a circular Gaussian echo, so its SNR is exponential, χ² with
2 degrees of freedom (Swerling 1). One dominant scatterer among many small
ones is fitted by χ² with 4 degrees of freedom (Swerling 3) (Swerling 1960;
[radar-engineering, Chapter 3](../radar-engineering/THEORY.md#chapter-3--targets-and-radar-cross-section)).
Averaging `Q₁` over these laws gives closed forms. In case 1, signal plus
noise is itself circular Gaussian with power `1 + S̄`, so

    P_d = e^{−T/(1 + S̄)} = P_fa^{1/(1 + S̄)},
    P_d = e^{−T/(1 + S̄/2)} [1 + T (S̄/2)/(1 + S̄/2)²]   (case 3).

`Swerling(case, mean_snr)` is the distribution of the per-scan SNR, a point
mass for case 0, and its `detection_probability(p_fa)` method gives these.

**Weibull clutter.** Spiky sea and land clutter has amplitude
`P(A > a) = e^{−(a/b)^c}`. Here `c = 2` is the Rayleigh case and the course
uses `c = 1.5`
([radar-engineering, Chapter 9](../radar-engineering/THEORY.md#chapter-9--cfar-detection-and-clutter)).
Unit mean power fixes `b² Γ(1 + 2/c) = 1`, and the power threshold for
`P_fa` is `t = b² (ln 1/P_fa)^{2/c}`.

**M-of-N.** A track is confirmed if `M` of `N` independent scans detect,
which happens with probability `Σ_{j≥M} C(N, j) pʲ q^{N−j}`. For 2-of-3 it
is `3p² − 2p³`. This raises `p = 0.9` to 0.972 and crushes a per-scan false
alarm of `10⁻³` to `3 × 10⁻⁶`. A binomial tail is steep: a high `p` is
lifted and a small one is suppressed as `C(N, M)p^M`.

**Where intuition fails: the mean is not the distribution.** Coherent and
thermal light with the same mean of 4 photons differ by a factor 10.9 in
empty windows and 13.2 in windows of 10 or more. A Rayleigh threshold
applied to Weibull clutter of the same mean power lets through 284 times
the designed false alarms. A Swerling 1 target with the mean SNR that gives
a steady target `P_d = 0.9` is detected only 53 % of the time. In each case
only the mean is matched, and the tail decides.

### Worked example

The program draws 100,000 counting windows of each kind of light (seed 201)
and checks each reference law against `scipy.stats`. The tolerance on the
sample variance is three standard errors, `√((μ₄ − σ⁴)/n)`, with the fourth
central moment `μ₄` summed from the probability mass function:

```text
--- 2.1 Photon counts in a window of mean 4 (100000 windows each, seed 201)
    light                            var   Fano  P(0)       P(n >= 10)   sample mean  sample var
    coherent (Poisson)                4.0  1.00  0.0183156  0.0081322      3.998       4.001
  [PASS] coherent (Poisson): pmf and sf = scipy.stats
  [PASS] coherent (Poisson): sum k P(k) = mean: got 4, expected 4 (tol 1e-12)
  [PASS] coherent (Poisson): sample mean within 3 s.e.: got 3.99756, expected 4 (tol 0.019)
  [PASS] coherent (Poisson): sample variance within 3 s.e. (mu4 = 52): got 4.00063, expected 4 (tol 0.057)
    thermal (Bose-Einstein)          20.0  5.00  0.2000000  0.1073742      4.001      19.978
  [PASS] thermal (Bose-Einstein): pmf and sf = scipy.stats
  [PASS] thermal (Bose-Einstein): sum k P(k) = mean: got 4, expected 4 (tol 1e-12)
  [PASS] thermal (Bose-Einstein): sample mean within 3 s.e.: got 4.00114, expected 4 (tol 0.042)
  [PASS] thermal (Bose-Einstein): sample variance within 3 s.e. (mu4 = 3620): got 19.9783, expected 20 (tol 0.54)
    Fock |8>, eta = 1/2 (binomial)    2.0  0.50  0.0039063  0.0000000      4.001       2.024
  [PASS] Fock |8>, eta = 1/2 (binomial): pmf and sf = scipy.stats
  [PASS] Fock |8>, eta = 1/2 (binomial): sum k P(k) = mean: got 4, expected 4 (tol 1e-12)
  [PASS] Fock |8>, eta = 1/2 (binomial): sample mean within 3 s.e.: got 4.00073, expected 4 (tol 0.013)
  [PASS] Fock |8>, eta = 1/2 (binomial): sample variance within 3 s.e. (mu4 = 11): got 2.02429, expected 2 (tol 0.025)
  [PASS] thermal P(0)/coherent P(0) = (1/5)/e^-4: got 10.91963, expected 10.91963 (tol 1e-12)
  empty windows: thermal/coherent = 10.92; n >= 10: thermal/coherent = 13.2
  [PASS] thermal P(n >= 10) = (4/5)^10: got 0.10737418, expected 0.10737418 (tol 1e-15)
```

The Fano factors 1, 5 and ½ are visible in the sample variances. Thermal
light leaves 20 % of windows empty, against 1.8 % for coherent light.

Binomial against Poisson for the spin counts and for the false alarms:

```text
--- 2.2 Binomial counts: spin shots and false alarms
  1000 z-shots: K ~ Binomial(1000, 0.75): mean 750, sd 13.693064; a Poisson model would say sd 27.386128
  [PASS] binomial sd = sqrt(N p q) from the pmf: got 13.693064, expected 13.693064 (tol 1e-08)
  false alarms in 10^6 cells at 1e-6: P(none) = 0.36787926 (Poisson(1): 0.36787944)
  total-variation distance to Poisson(1): 2.759e-07 (Le Cam bound N p^2 = 1e-06)
  (1 - p)**N evaluated directly: 0.36787926, relative error 3e-11 (1 - 1e-6 is rounded once, then raised to the 10^6)
  [PASS] P(no false alarm) = exp(N log1p(-p)): got 0.36787926, expected 0.36787926 (tol 1e-15)
  [PASS] P(k) = scipy.stats.binom.pmf for k <= 15 (relative 1e-12)
  [PASS] TV distance <= Le Cam bound N p^2
  first-order expansion (p/4 lambda) E|K - (K - lambda)^2| = 2.759e-07
  [PASS] TV distance vs its first-order term (1 %): got 1, expected 1 (tol 0.01)
```

The total-variation distance is 2.76 × 10⁻⁷, well inside Le Cam's bound and
equal to the first-order term of the expansion
`b(k)/π(k) − 1 ≈ (p/2λ)(k − (k − λ)²)`.

Detection at `P_fa = 10⁻⁶`. The steady-target SNR for `P_d = 0.9` is the
root of `marcum_q`. At that mean SNR, 200,000 trials per Swerling case
(seed 202) draw the SNR from the χ² law and a random phase, add
`complex_noise`, and threshold the power at `T`:

```text
--- 2.3 Square-law detection, P_fa = 1e-6 (T = ln 1e6 = 13.8155)
  steady target (Swerling 0) needs 13.1835 dB = 20.8137 for P_d = 0.9
  [PASS] Marcum Q1(sqrt(2 S), sqrt(2 T)) = integral of the Rice pdf above sqrt(T): got 0.9, expected 0.9 (tol 1e-10)
  [PASS] Rice pdf = scipy.stats.rice
  [PASS] Rice mean (Laguerre closed form) = integral of r p(r): got 4.617341994, expected 4.617341994 (tol 1e-09)
  [PASS] steady SNR vs radar course required_snr_db(0.9, 1e-6) = 13.18349 dB: got 13.18349006, expected 13.18349006 (tol 1e-07)
  at that mean SNR, 200000 trials per case (seed 202):
    case  SNR law            P_d closed form   Monte Carlo   3 s.e.
    0     constant           0.900000          0.8996        0.0020
  [PASS] Swerling 0: Monte Carlo P_d within 3 s.e.: got 0.899555, expected 0.9 (tol 0.002)
    1     chi-square(2)      0.530815          0.5303        0.0033
  [PASS] Swerling 1: Monte Carlo P_d within 3 s.e.: got 0.530325, expected 0.530815 (tol 0.0033)
    3     chi-square(4)      0.626972          0.6281        0.0032
  [PASS] Swerling 3: Monte Carlo P_d within 3 s.e.: got 0.62808, expected 0.626972 (tol 0.0032)
  [PASS] Swerling 1 = P_fa^(1/(1 + S)) = Marcum averaged over the chi-square(2) law: got 0.5308151709, expected 0.5308151709 (tol 1e-09)
  [PASS] Swerling 3 closed form = Marcum averaged over the chi-square(4) law: got 0.6269721366, expected 0.6269721366 (tol 1e-09)
  for P_d = 0.9: Swerling 1 21.14 dB (+7.96), Swerling 3 17.30 dB (+4.11)
  [PASS] Swerling 1: SNR = ln P_fa/ln P_d - 1 (dB): got 21.1436432, expected 21.1436432 (tol 1e-09)
  [PASS] Swerling 3 required SNR vs the radar course (17.30 dB): got 17.296, expected 17.3 (tol 0.005)
```

The required SNRs, 21.14 dB and 17.30 dB, and the fluctuation losses of
7.96 dB and 4.11 dB are those of the radar course. Weibull clutter with
`c = 1.5`, unit mean power, 10⁶ samples (seed 203):

```text
--- 2.4 Weibull clutter, shape 1.5, unit mean power
  scale b = 0.916452; power threshold for P_fa = 1e-6: 27.8426 = 14.45 dB (Rayleigh 13.8155 = 11.40 dB, +3.04 dB)
  Rayleigh threshold in this clutter: P_fa = 2.8361e-04 (284 times too many)
  [PASS] E[A^2] = b^2 Gamma(1 + 2/c) = 1: got 1, expected 1 (tol 1e-14)
  [PASS] Weibull sf at its own threshold = 1e-6: got 1e-06, expected 1e-06 (tol 1e-18)
  [PASS] Weibull pdf/sf = scipy.stats.weibull_min
  1000000 samples (seed 203): mean power 1.0007; P(> 1e-3 threshold) = 0.000975; P(> Rayleigh 1e-6 threshold) = 0.000266
  [PASS] mean power within 3 s.e.: got 1.00067, expected 1 (tol 0.0041)
  [PASS] exceedance of the 1e-3 threshold within 3 s.e.: got 0.000975, expected 0.001 (tol 9.5e-05)
  [PASS] exceedance of the Rayleigh threshold within 3 s.e.: got 0.000266, expected 0.000283613 (tol 5.1e-05)
```

The Weibull threshold sits 3.04 dB above the Rayleigh one. A detector
designed for Rayleigh noise in this clutter raises an alarm in 2.8 × 10⁻⁴
of its cells. Last, M-of-N logic on three per-scan probabilities:

```text
--- 2.5 M-of-N confirmation is a binomial tail
    per-scan p             2-of-3        3-of-5
    target, P_d = 0.9       0.972    0.99144
  [PASS] target, P_d = 0.9: 2-of-3 = 3p^2 - 2p^3: got 0.972, expected 0.972 (tol 1e-15)
  [PASS] target, P_d = 0.9: 3-of-5 = scipy.stats.binom.sf(2, 5, p): got 0.99144, expected 0.99144 (tol 1e-15)
    Swerling 1 at 13.18 dB  0.546164    0.557632
  [PASS] Swerling 1 at 13.18 dB: 2-of-3 = 3p^2 - 2p^3: got 0.54616423, expected 0.54616423 (tol 1e-15)
  [PASS] Swerling 1 at 13.18 dB: 3-of-5 = scipy.stats.binom.sf(2, 5, p): got 0.55763231, expected 0.55763231 (tol 1e-15)
    noise, P_fa = 1e-3      2.998e-06    9.98501e-09
  [PASS] noise, P_fa = 1e-3: 2-of-3 = 3p^2 - 2p^3: got 2.998e-06, expected 2.998e-06 (tol 1e-15)
  [PASS] noise, P_fa = 1e-3: 3-of-5 = scipy.stats.binom.sf(2, 5, p): got 9.985006e-09, expected 9.985006e-09 (tol 1e-15)
```

Confirmation helps the steady target much more than the fluctuating one.
With a per-scan `P_d` of 0.53, 2-of-3 raises it only to 0.546, since
`3p² − 2p³ > p` exactly when `p > ½`.

### Exercises

1. Thermal light of mean 4 photons is detected with efficiency
   `η = 0.25`. Show that binomial thinning maps Bose–Einstein(`μ`) to
   Bose–Einstein(`ημ`), and give the detected Fano factor.
2. What mean SNR does a Swerling 1 target need for `P_d = 0.5` at
   `P_fa = 10⁻⁶`?
3. Ten pulses are integrated noncoherently. Find the power threshold for
   `P_fa = 10⁻⁶` on their sum, and relate it to χ²₂₀.
4. With `N = 5` scans and `P_fa = 10⁻³` per scan, what is the smallest `M`
   that keeps the false-track probability below `10⁻⁹`? What does a target
   with `P_d = 0.9` get?

<details><summary>Answers</summary>

1. The generating function of Bose–Einstein(`μ`) is `1/(1 + μ − μs)`, and
   thinning replaces `s` by `1 − η + ηs`, which gives `1/(1 + ημ − ημs)`.
   The detected mean is 1 and the Fano factor is `1 + ημ = 2`: losses
   reduce the excess noise but never remove it.
2. `S̄ = ln P_fa/ln P_d − 1 = 18.9316`, or 12.77 dB. A steady target
   needs 11.24 dB for `P_d = 0.5`, so the fluctuation loss is 1.53 dB
   there, against 7.96 dB at `P_d = 0.9`: fades cost most when a high
   `P_d` is demanded.
3. The sum is Gamma(10, 1), so `T₁₀ = Q⁻¹(10, 10⁻⁶) = 32.710341`, where
   `Q` is the regularized upper incomplete gamma function. Twice the sum
   is χ²₂₀, so `T₁₀` is half the χ²₂₀ quantile.
4. 3-of-5 passes noise with `C(5, 3)p³ ≈ 9.985 × 10⁻⁹`, just too much;
   4-of-5 gives `4.996 × 10⁻¹²`. The target then passes with
   `5p⁴q + p⁵ = 0.91854`.

```text
  --- exercise answers
  ex1: thermal light (mean 4) detected with eta = 0.25: mean 1.000000, Fano 2.000000
  [PASS] ex1: thinned Bose-Einstein = Bose-Einstein(eta mu)
  [PASS] ex1: Fano factor 1 + eta mu = 2: got 2, expected 2 (tol 1e-10)
  ex2: Swerling 1, P_d = 0.5: S = ln P_fa/ln 0.5 - 1 = 18.9316 = 12.77 dB
  [PASS] ex2: root of the Swerling 1 P_d (dB): got 12.77186599, expected 12.77186599 (tol 1e-09)
       steady target at P_d = 0.5: 11.24 dB, so the fluctuation loss is 1.53 dB at P_d = 0.5 against 7.96 dB at 0.9
  [PASS] ex2: Marcum P_d = 0.5 at the steady root: got 0.5, expected 0.5 (tol 1e-10)
  ex3: 10 pulses, sum of powers ~ Gamma(10, 1): threshold for 1e-6 = 32.710341
  [PASS] ex3: regularized upper incomplete gamma Q(10, T) = 1e-6: got 1e-06, expected 1e-06 (tol 1e-18)
  [PASS] ex3: chi-square(20) sf at 2T = 1e-6: got 1e-06, expected 1e-06 (tol 1e-18)
  ex4: noise passes 3-of-5 with 9.9850e-09, 4-of-5 with 4.9960e-12; target (0.9) passes 4-of-5 with 0.91854
  [PASS] ex4: 4-of-5 at 0.9 = 5 p^4 q + p^5: got 0.91854, expected 0.91854 (tol 1e-15)
  [PASS] ex4: 3-of-5 noise > 1e-9 > 4-of-5 noise
```
</details>

### Test sketch

```python
assert np.allclose(sk.Poisson(4.0).pdf(np.arange(30)), stats.poisson.pmf(np.arange(30), 4.0), rtol=1e-12)
be = sk.BoseEinstein(4.0)
assert abs(be.var() - 20) < 1e-12 and abs(be.pdf(0) - 0.2) < 1e-15 and abs(be.sf(9) - 0.8**10) < 1e-15
fock = sk.Binomial(8, 0.5)
assert abs(fock.var() / fock.mean() - 0.5) < 1e-15
assert abs(sk.Binomial(10**6, 1e-6).pdf(0) - np.exp(1e6 * np.log1p(-1e-6))) < 1e-15
s0 = sk.required_snr_db(0.9, 1e-6)
assert abs(s0 - 13.18349006) < 1e-7
assert abs(sk.marcum_q(np.sqrt(2 * 10 ** (s0 / 10)), np.sqrt(2 * np.log(1e6))) - 0.9) < 1e-10
sbar = 10 ** (s0 / 10)
assert abs(sk.Swerling(1, sbar).detection_probability(1e-6) - 1e-6 ** (1 / (1 + sbar))) < 1e-15
assert abs(sk.required_snr_db(0.9, 1e-6, case=1) - 21.1436432) < 1e-6
rice, g = sk.Rice(3.0, 1 / np.sqrt(2)), np.linspace(0, 8, 81)
assert np.allclose(rice.pdf(g), stats.rice(3 * np.sqrt(2), scale=1 / np.sqrt(2)).pdf(g), rtol=1e-12)
w = sk.Weibull(1.5, 1 / np.sqrt(special.gamma(1 + 2 / 1.5)))
assert abs(w.var() + w.mean() ** 2 - 1) < 1e-14
assert abs(sk.m_of_n_probability(0.9, 2, 3) - 0.972) < 1e-15
```

---

## Chapter 3 — Limit Theorems

### Theory

**Laws of large numbers.** Let `X₁, X₂, …` be independent and identically distributed with mean `μ`
and variance `σ²`, and `X̄_N` their average. Chebyshev's inequality gives
the weak law in one line:

    P(|X̄_N − μ| ≥ ε) ≤ σ²/(Nε²) → 0.

The strong law (Kolmogorov) needs only `E|X| < ∞`: `X̄_N → μ` with
probability 1. Chebyshev's bound holds for every distribution, which makes
it loose for any particular one. For variables confined to `[0, 1]`,
Hoeffding's inequality (Hoeffding 1963) is exponential:

    P(|X̄_N − μ| ≥ ε) ≤ 2 e^{−2Nε²}.

**The central limit theorem.** If `σ² < ∞`, then
`√N (X̄_N − μ)/σ` converges in distribution to `N(0, 1)` (Lindeberg–Lévy).
The theorem says nothing about how fast. Berry (1941) and Esseen (1942)
bounded the Kolmogorov distance:

    sup_x |F_N(x) − Φ(x)| ≤ C ρ/(σ³ √N),     ρ = E|X − μ|³,

with `0.4097 ≤ C ≤ 0.4748` (the lower bound is Esseen's 1956 example, the
upper is Shevtsova 2011). For a continuous law the Edgeworth expansion
gives the leading term exactly:

    F_N(x) = Φ(x) − (γ/(6√N)) (x² − 1) φ(x) + O(1/N),

with skewness `γ`. Its largest value is at `x = 0`, so
`sup |F_N − Φ| ≈ |γ| φ(0)/(6√N)`. For the radar's unit exponential power,
`γ = 2` and `ρ = 12/e − 2`. The noncoherent sum of `N` pulses is
Gamma(`N`, 1), so the distance can be computed exactly and compared with
both. A lattice law such as the binomial adds a further `O(1/√N)` error,
the jumps of its distribution function.

**Where the CLT fails (1): the tail.** Berry–Esseen bounds an *absolute*
error. Near a detection threshold the probability is `10⁻⁶`, and an
absolute error of `10⁻²` says nothing. The Gamma(`N`, 1) sum has a right
tail like `x^{N−1}e^{−x}`, much heavier than the Gaussian `e^{−x²/2}`, so a
threshold `N + z₁₀₋₆ √N` taken from the normal approximation is too low,
and it stays too low for any `N` we would integrate.

**Large deviations.** The right scale for rare events is exponential in
`N`. For any `θ > 0`, Markov's inequality applied to `e^{θS_N}` gives
`P(S_N ≥ Na) ≤ e^{−Nθa} M(θ)^N`, with `M` the moment generating function.
Minimizing over `θ` gives Chernoff's bound (Chernoff 1952) and the rate
function of Cramér's theorem:

    P(S_N ≥ Na) ≤ e^{−N I(a)},     I(a) = sup_θ [θa − ln M(θ)].

For the unit exponential `M(θ) = 1/(1 − θ)`, the optimum is
`θ* = 1 − 1/a`, and `I(a) = a − 1 − ln a`. The bound has the right exponent
but no prefactor. Bahadur and Ranga Rao (1960) supply it: under the
exponentially tilted law the sum is again nearly Gaussian, with standard
deviation `σ_θ = a` per sample here, and

    P(S_N ≥ Na) ≈ e^{−N I(a)} / (θ* σ_θ √(2πN)) = e^{−N I(a)} / ((a − 1)√(2πN)).

A threshold chosen from the Chernoff bound is safe, never too low, and
costs about 1 dB for a single pulse and a fraction of a dB once ten or
more pulses are integrated. The Bahadur–Rao form is accurate to 17 % for a
single pulse and to 7 % or better from ten pulses on.

**Where the CLT fails (2): no mean.** The ratio of two independent
zero-mean Gaussians is Cauchy. In particular `Q/I = tan φ` for receiver
noise, whose phase is uniform
([§1](#chapter-1--probability-random-variables-and-borns-rule)), is
standard Cauchy, with density `1/(π(1 + x²))`. Its mean does not exist, and
its characteristic function `e^{−|t|}` gives `(e^{−|t|/N})^N = e^{−|t|}` for
the average. The average of `N` Cauchy variables is exactly as spread as
one of them, so averaging a ratio of noisy quantities gains nothing. The
sample median is still consistent, with standard error
`1/(2f(0)√N) = π/(2√N)`. Robust statistics of this kind are the subject of
[§5](#chapter-5--descriptive-statistics-order-statistics-and-the-empirical-distribution).

### Worked example

The `z`-up fraction of 1000 shots of the qubit (`p = 0.75`), and the
probability that it misses `p` by 0.05 or more, by Chebyshev, Hoeffding,
the exact binomial and the normal approximation. 400,000 simulated
experiments (seed 301) check the exact value:

```text
--- 3.1 Law of large numbers: the z-up fraction of 1000 shots (p = 0.75)
  P(|K/N - p| >= 0.05): Chebyshev <= 0.0750, Hoeffding <= 0.013476, exact 3.026e-04, normal (continuity-corrected) 3.004e-04
  50 counts = 3.65 sd; Chebyshev/exact = 248, Hoeffding/exact = 44.5, normal/exact = 0.9928
  [PASS] continuity-corrected normal tail within 1 % of the exact tail: got 0.992773, expected 1 (tol 0.01)
  [PASS] exact tail = 1 - sum_{700 < k < 800} C(N,k) p^k q^(N-k): got 0.0003025705208, expected 0.0003025705208 (tol 1e-14)
  [PASS] Chebyshev >= Hoeffding >= exact
  Monte Carlo, 400000 repetitions (seed 301): 3.250e-04 (3 s.e. = 8.2e-05)
  [PASS] Monte Carlo tail within 3 s.e.: got 0.000325, expected 0.0003026 (tol 8.2e-05)
```

Chebyshev overstates the probability 248-fold and Hoeffding 44.5-fold.
Fifty counts is 3.65 standard deviations from the mean, the CLT's home
ground, and the continuity-corrected normal approximation is within 1 % of
the exact tail.

The CLT for noncoherent integration. `kolmogorov_distance` evaluates
`sup |F_N − Φ|` for the standardized Gamma(`N`, 1) sum on a grid of 160,001
points, and `berry_esseen_bound` gives the bound. At `N = 10` a Monte Carlo
of 200,000 sums (seed 302) confirms that `P(S ≤ N)` exceeds ½ by 0.042:

```text
--- 3.2 Central limit theorem for noncoherent integration (sum of N unit exponentials)
  E|X - 1|^3 = 2.4145533 (12/e - 2 = 2.4145533); skewness 2
  [PASS] third absolute central moment = 12/e - 2: got 2.414553294, expected 2.414553294 (tol 1e-12)
       N    sup|F_N - Phi|   sqrt(N) x sup   Berry-Esseen bound
       1    0.158655         0.158655        1.146430
  [PASS] N = 1: distance below the Berry-Esseen bound
      10    0.042114         0.133176        0.362533
  [PASS] N = 10: distance below the Berry-Esseen bound
     100    0.013300         0.133002        0.114643
  [PASS] N = 100: distance below the Berry-Esseen bound
    1000    0.004205         0.132983        0.036253
  [PASS] N = 1000: distance below the Berry-Esseen bound
  Edgeworth limit sqrt(N) sup = gamma phi(0)/6 = 0.132981
  C = 0.4748 (Shevtsova 2011); Esseen's lower limit (sqrt(10) + 3)/(6 sqrt(2 pi)) = 0.40973; bound/Edgeworth = C rho/(gamma phi(0)/6) = 8.62
  [PASS] Esseen's lower bound on C: got 0.409732, expected 0.40973 (tol 1e-05)
  [PASS] bound/actual -> C rho/(gamma phi(0)/6) at N = 1000 (to 0.01)
  [PASS] sqrt(1000) D_1000 vs the Edgeworth limit skewness phi(0)/6: got 0.132983, expected 0.132981 (tol 0.0001)
  [PASS] D_10 is attained near the centre: F_10(mean) - 1/2: got 0.0421138, expected 0.0420703 (tol 0.0001)
  [PASS] D_1 = Phi(-1) (F_1 = 0 below the mean minus one sd): got 0.158655, expected 0.158655 (tol 1e-06)
  N = 10: P(sum <= mean) = 0.5420703 (normal 0.5); Monte Carlo 0.5399 (200000 sums, seed 302)
  [PASS] Monte Carlo P(S_10 <= 10) within 3 s.e. of the Gamma cdf: got 0.53992, expected 0.54207 (tol 0.0034)
  [PASS] Gamma(10).cdf(10) = 1 - e^-10 sum_{j<10} 10^j/j!: got 0.5420702855, expected 0.5420702855 (tol 1e-14)
```

From `N = 10` on, the distance follows the Edgeworth term
`γφ(0)/(6√N) = 0.132981/√N` to three digits, and the Berry–Esseen bound
overstates it by a factor that tends to `Cρ/(γφ(0)/6) = 8.62`. At `N = 1` the distance is `Φ(−1)`,
since the unit exponential has no mass below its mean minus one standard
deviation.

The tail. For `P_fa = 10⁻⁶` the exact threshold on the sum of `N` pulse
powers is the inverse regularized incomplete gamma function. The normal
approximation, Chernoff's bound and Bahadur–Rao (`chernoff_pfa`,
`bahadur_rao_pfa`) are compared with it:

```text
--- 3.3 The tail: a threshold for P_fa = 1e-6 on the sum of N pulses
     N   exact T    normal T   P_fa(normal T)   Chernoff T   P_fa(Chernoff T)   Bahadur-Rao/exact
      1   13.8155    5.7534    3.172e-03        17.6884     2.080e-08          1.1691
  [PASS] N = 1: exact threshold vs root of the regularized gamma Q(N, T) = 1e-6: got 13.81551056, expected 13.81551056 (tol 1e-09)
  [PASS] N = 1: Chernoff bound >= exact tail at the exact threshold
     10   32.7103   25.0316    2.169e-04        36.8613     4.443e-08          1.0680
  [PASS] N = 10: exact threshold vs root of the regularized gamma Q(N, T) = 1e-6: got 32.71034052, expected 32.71034052 (tol 1e-09)
  [PASS] N = 10: Chernoff bound >= exact tail at the exact threshold
    100  154.9190  147.5342    1.393e-05       162.1518     6.170e-08          1.0486
  [PASS] N = 100: exact threshold vs root of the regularized gamma Q(N, T) = 1e-6: got 154.919046, expected 154.919046 (tol 1e-09)
  [PASS] N = 100: Chernoff bound >= exact tail at the exact threshold
  [PASS] N = 1: exact threshold = ln 1e6: got 13.81551056, expected 13.81551056 (tol 1e-12)
  [PASS] N = 10: exact threshold vs chi-square(20) isf / 2: got 32.71034052, expected 32.71034052 (tol 1e-09)
  the normal threshold lets through 217 times the design P_fa at N = 10, 13.9 times at N = 100
  the Chernoff threshold sits 0.52 dB high at N = 10, 0.20 dB at N = 100
  [PASS] normal threshold too low for every N (P_fa > 1e-6)
  [PASS] Chernoff threshold conservative for every N (P_fa < 1e-6)
  [PASS] Bahadur-Rao within 7 % of the exact tail for N = 10 and 100
```

At `N = 10` the Gaussian threshold admits 217 times the designed false
alarms, and at `N = 100` still 13.9 times, while the CLT's distance has
fallen to 0.013. The Chernoff threshold is 0.52 dB too high at `N = 10`
and 0.20 dB at `N = 100`, a cost a radar can carry, and it is never too
low. Bahadur–Rao is within 7 % of the
exact tail for `N = 10` and `N = 100` (17 % for a single pulse). Its error shrinks slowly here because a fixed `P_fa` pulls
`a = T/N` toward 1 as `N` grows.

Last, 2000 averages of 1000 values of `Q/I` from simulated noise
(seed 303). The interquartile range of a single standard Cauchy variable is
2. For the medians, the prediction uses the normal limit with standard
deviation `π/(2√N)`:

```text
--- 3.4 No law of large numbers: averaging tan(phase) of receiver noise
  2000 averages of 1000 values of Q/I (seed 303):
    IQR of the sample means   2.009   (one Cauchy variable: 2; 3 s.e. = 0.211)
    IQR of the sample medians 0.0647  (normal, sd pi/(2 sqrt N): 0.0670; 3 s.e. = 0.0052)
  [PASS] IQR of means of 1000 Cauchy values = IQR of one (2) within 3 s.e.: got 2.00906, expected 2 (tol 0.21)
  [PASS] IQR of medians within 3 s.e. of 2 z_0.75 pi/(2 sqrt N): got 0.0646969, expected 0.0670078 (tol 0.0052)
  [PASS] Q/I of circular noise is standard Cauchy: P(|Q/I| < 1) = 1/2 within 3 s.e.: got 0.499426, expected 0.5 (tol 0.0011)
```

A thousand-fold average of `Q/I` is as uncertain as a single value. The
median of the same thousand values pins the centre to ±0.05.

### Exercises

1. How many shots measure `p_y = 0.5` to ±0.01 with 95 % confidence by
   the normal approximation? How many does Hoeffding's inequality
   guarantee?
2. Evaluate the Berry–Esseen bound for the count of `z`-up results in
   `N = 1000` shots (`p = 0.75`), and compare it with the actual Kolmogorov
   distance. Why can the distance not be smaller than half the largest
   probability `P(K = k)`?
3. Apply Chernoff's bound to a single exponential power at
   `T = ln 10⁶`. By what factor does it overstate `P_fa`?
4. What is the standard error of the median of 1000 values of `Q/I`?

<details><summary>Answers</summary>

1. `N = z₀.₉₇₅² p(1 − p)/ε² = 1.959964² × 0.25/10⁻⁴`, rounded up to 9604.
   Hoeffding needs `2e^{−2Nε²} ≤ 0.05`, `N ≥ ln 40/(2 × 10⁻⁴)`, or 18445,
   roughly twice as many, but valid for every `N`.
2. `ρ/σ³ = (p² + q²)/√(pq) = 1.443376`, so the bound is
   `0.4748 × 1.443376/√1000 = 0.02167`. The actual distance is 0.01699.
   `F_N` jumps by `P(K = k)` at each integer while `Φ` is continuous, so
   one side of the jump misses `Φ` by at least half of it: 0.01456 at
   `k = 750`.
3. `I(T) = T − 1 − ln T`, so the bound is `e^{−T} · eT`, which overstates
   `P_fa` by `e ln 10⁶ = 37.55`. Without the Bahadur–Rao prefactor, a
   Chernoff bound is right in the exponent only.
4. `π/(2√1000) = 0.04967`, matching the spread of the simulated medians.

```text
  --- exercise answers
  ex1: +-0.01 at 95 %, p = 1/2: normal approximation N = 9604, Hoeffding guarantee N = 18445
  [PASS] ex1: N = ceil(1.959964^2 / (4 x 1e-4)) = 9604
  [PASS] ex1: Hoeffding 2 exp(-2 N eps^2) <= 0.05 first at N = 18445
  ex2: Bernoulli(0.75), N = 1000: Berry-Esseen bound 0.02167; actual sup distance 0.01699; half the largest jump 0.01456
  [PASS] ex2: rho/sigma^3 = (p^2 + q^2)/sqrt(pq): got 1.443375673, expected 1.443375673 (tol 1e-14)
  [PASS] ex2: actual distance below the bound and above half the largest atom
  ex3: N = 1, T = ln 1e6: Chernoff bound 3.7554e-05, 37.55 times the exact 1e-6 (= e ln 1e6)
  [PASS] ex3: Chernoff / exact = e T: got 37.5544513, expected 37.5544513 (tol 1e-08)
  ex4: s.e. of the sample median of 1000 Cauchy values: pi/(2 sqrt 1000) = 0.04967
  [PASS] ex4: 1/(2 f(0) sqrt N) with f(0) = 1/pi: got 0.04967294133, expected 0.04967294133 (tol 1e-15)
```
</details>

### Test sketch

```python
g = sk.Gamma(10)
t = g.isf(1e-6)
assert abs(t - stats.chi2.isf(1e-6, 20) / 2) < 1e-9 and abs(g.sf(t) / 1e-6 - 1) < 1e-10
assert abs(g.cdf(10.0) - 0.5420702855) < 1e-10
x = np.linspace(-8, 8, 160_001)
d = sk.kolmogorov_distance(lambda u: sk.Gamma(1000).cdf(1000 + u * np.sqrt(1000)), stats.norm.cdf, x)
assert abs(d * np.sqrt(1000) - 2 * stats.norm.pdf(0) / 6) < 1e-4
assert d < sk.berry_esseen_bound(12 / np.e - 2, 1.0, 1000)
assert sk.chernoff_pfa(t, 10) >= 1e-6
assert abs(sk.chernoff_pfa(np.log(1e6), 1) / 1e-6 - np.e * np.log(1e6)) < 1e-8
assert abs(sk.bahadur_rao_pfa(t, 10) / 1e-6 - 1) < 0.07
assert g.sf(10 + stats.norm.isf(1e-6) * np.sqrt(10)) > 2e-4
```

---

## Chapter 4 — Monte Carlo and Sampling

### Theory

**The Monte Carlo estimator.** To compute `I = E_p[f(X)]`, draw
`X₁, …, X_N` from `p` and average: `Î = (1/N) Σ f(Xᵢ)`. The estimator is
unbiased, its variance is `σ_f²/N`, and by the central limit theorem of
[§3](#chapter-3--limit-theorems) `Î ± 1.96 σ̂_f/√N` is an approximate 95 %
interval. The error falls as `N^{−1/2}` whatever the dimension of `X`. That
is why Monte Carlo wins in many dimensions and loses to quadrature in one.
For a probability `p = P(A)` the integrand is the indicator `1_A`,
`σ_f² = p(1 − p)`, and the *relative* error is

    δ = √((1 − p)/(N p)),     so     N ≈ 1/(p δ²).

A false-alarm probability of `10⁻⁶` measured to 10 % needs `N = 10⁸` trials.
The cost is set by the rarity of the event, not by the precision alone.

**Inverse transform.** If `U ~ U(0, 1)` and `F⁻¹` is the generalized inverse
of a CDF, then `P(F⁻¹(U) ≤ x) = P(U ≤ F(x)) = F(x)`. For the square-law noise
power of [§1](#chapter-1--probability-random-variables-and-borns-rule),
`F(x) = 1 − e^{−x}` gives `X = −ln(1 − U)`. NumPy's `random()` returns
`U ∈ [0, 1)`, so `1 − U ∈ (0, 1]` and the logarithm never sees zero; `−ln U`
would fail once in 2⁵³ draws. The same uniforms give the Rayleigh envelope
`A = σ√(−2 ln(1 − U)) = √X` (`σ² = ½`) and the Weibull clutter amplitude
`b(−ln(1 − U))^{1/c}`. A discrete law is inverted by search: Born outcome `k`
is the first index whose cumulative probability exceeds `U`, which for a
qubit means "up" when `U < p_up`.

**Rejection.** Let `f ≤ M g` for a density `g` we can sample (von Neumann
1951). Draw `Y ~ g` and `U ~ U(0, 1)`, and keep `Y` if `U M g(Y) < f(Y)`. Then

    P(Y ≤ x, accepted) = ∫_{−∞}^{x} g(y) f(y)/(M g(y)) dy = F(x)/M,

so accepted values have density `f` and the acceptance rate is `1/M`. The
method needs `f` only up to its normalization, as Metropolis
([§10](#chapter-10--bayesian-inference)) does. Positions drawn from the
Born density `|ψ₁(x)|² = 2 sin²(πx)` of the infinite well
([quantum-mechanics, Chapter 4](../quantum-mechanics/THEORY.md#chapter-4--square-wells-and-bound-states),
`L = 1`) under a uniform envelope have `M = 2`, so half the proposals are
wasted.

**Box–Muller.** Two independent `N(0, σ²)` variables are the Cartesian
coordinates of a point with uniform angle and with `R²/2σ²` exponential: the
density `(2πσ²)^{−1} e^{−r²/2σ²} r dr dθ` factors. Inverting both (Box and
Muller 1958) gives

    I = σ√(−2 ln(1 − U₁)) cos 2πU₂,     Q = σ√(−2 ln(1 − U₁)) sin 2πU₂.

With `σ² = ½` this is the radar receiver's noise
([radar-engineering, Chapter 4](../radar-engineering/THEORY.md#chapter-4--noise-and-detection))
read backwards: the Box–Muller radius *is* the Rayleigh envelope, and
`|z|² = −ln(1 − U₁)` is the inverse-transform exponential power, to
rounding.

**Importance sampling.** For any density `q` that is positive where `f p` is
non-zero, `I = E_q[f(X) w(X)]` with weight `w = p/q` (Kahn and Marshall
1953). The estimator's variance is `(E_q[f² w²] − I²)/N`. It vanishes for
`q ∝ f p`, the conditional law, which needs `I` itself, so a good `q` only
imitates it. For `P_fa = P(X > T)` with `X ~ Exp(1)`, sample from an
exponential of mean `s`, a receiver `s` times noisier. This *variance
scaling* (Shanmugan and Balaban 1980) is the exponential tilt `e^{θx}p(x)`
with `θ = 1 − 1/s`, the change of measure behind the Chernoff bound of
[§3](#chapter-3--limit-theorems). A hit carries the weight
`w = s e^{−x(1 − 1/s)}`, and

    m₂(s) = E_q[w² 1{X > T}] = s e^{−(2 − 1/s)T} / (2 − 1/s),     s > ½.

Setting `d ln m₂/ds = 0` with `λ = 1/s` gives `Tλ² − 2(T + 1)λ + 2 = 0`. At
`T = ln 10⁶` the optimum is `s* = 14.33`, and the relative variance per
sample, `m₂/p² − 1`, is 18.47 against `(1 − p)/p ≈ 10⁶` for plain sampling.
The Chernoff tilt `θ* = 1 − 1/T` of §3, which centres the proposal on the
threshold (`s = T`), gives 18.48: large-deviation theory chooses the
proposal almost as well as the exact optimization does.

**Markov chains.** A chain that samples `π` produces correlated draws. If
`ρ(t)` is the autocorrelation of `f(Xₜ)`, then

    Var(f̄) = (σ_f²/N) [1 + 2 Σ_{t=1}^{N−1} (1 − t/N) ρ(t)] → 2τ_int σ_f²/N,
    τ_int = ½ + Σ_{t≥1} ρ(t),     ESS = N/(2τ_int).

This is the convention of the whole course, the same as in
[quantum-field-dynamics, Chapter 12](../quantum-field-dynamics/THEORY.md#chapter-12--lattice-field-theory),
and [§10](#chapter-10--bayesian-inference) uses it for Metropolis–Hastings:
`integrated_autocorr_time(x)` returns `τ_int`, and
`effective_sample_size(x)` returns `N/(2τ_int)`. The estimate sums the
empirical `ρ(t)` up to the smallest window `W ≥ 6τ_int(W)` (Madras and Sokal
1988).
The exactly solvable case is the AR(1) chain `x_{t+1} = ρx_t + √(1 − ρ²) ε_t`.
It is the Metropolis–Hastings chain with the proposal of the same form
(preconditioned Crank–Nicolson), which for an `N(0, 1)` target accepts every
move. Its `ρ(t) = ρ^t` gives `τ_int = (1 + ρ)/(2(1 − ρ))`, which is 9.5 at
`ρ = 0.9`.

**Where intuition fails.** In three places. (i) A plain simulation of `10⁶`
noise samples crosses a `10⁻⁶` threshold a Poisson(1) number of times. In
`e^{−1} = 36.79 %` of runs it sees none and reports `P̂_fa = 0`, with plug-in
standard error `√(p̂(1 − p̂)/N) = 0`: confidently wrong. Zero hits bound `p`
only by `3/N` at 95 % (the rule of three). (ii) A proposal whose tail
is too light, so that `p²/q` is not integrable over the event, has infinite
variance (here `s ≤ ½`, a tail lighter than `e^{−2x}`) but still returns
finite numbers and a finite sample standard error. The error bar cannot
reveal the problem; only the closed form, or the tail of the weights, can.
(iii) Correlated samples are fewer than they look. Clutter with a Gaussian
Doppler spectrum of `σ_f = 10 Hz` seen at a PRF of 1 kHz
([radar-engineering, Chapter 8](../radar-engineering/THEORY.md#chapter-8--doppler-processing))
has pulse-to-pulse correlation
`ρ(k) = exp(−2π²σ_f²k²/PRF²)`. The power `|z|²` of a complex Gaussian has
correlation `|ρ(k)|²`, so a 32-pulse dwell estimates the clutter power
from fewer than two independent samples.

### Worked example

The running data sets, regenerated with seeds `401`–`409`. First the
inverse transform, for the noise power and envelope (one set of uniforms
for both) and for 1000 qubit shots per axis with the Bloch vector
`r = (sin 60°, 0, cos 60°)`:

```text
--- 4.1 inverse transform: noise power, envelope and Born outcomes (seeds 401, 402)
  100000 uniforms -> power -ln(1-U): mean 1.0052, var 1.0078; envelope sqrt(-ln(1-U)): mean 0.8884
  [PASS] power mean = 1 (3 standard errors 1/sqrt(n)): got 1.00525, expected 1 (tol 0.0095)
  [PASS] power variance = 1 (3 s.e., Var s^2 = (mu4 - 1)/n = 8/n): got 1.00778, expected 1 (tol 0.027)
  [PASS] envelope mean = sqrt(pi)/2 (3 s.e.): got 0.888394, expected 0.886227 (tol 0.0044)
  [PASS] envelope = sqrt(power) from the same uniforms, to 1e-12
  Born outcomes, 1000 shots per basis, Bloch vector (sin 60°, 0, cos 60°):
    z: p_up = 0.7500000, 748 up, fraction 0.748 +- 0.0137
  [PASS] z: Born p_up = (1 + r.n)/2: got 0.75, expected 0.75 (tol 1e-15)
  [PASS] z: up fraction = p_up (3 binomial s.e.): got 0.748, expected 0.75 (tol 0.041)
    x: p_up = 0.9330127, 938 up, fraction 0.938 +- 0.0079
  [PASS] x: Born p_up = (1 + r.n)/2: got 0.9330127019, expected 0.9330127019 (tol 1e-15)
  [PASS] x: up fraction = p_up (3 binomial s.e.): got 0.938, expected 0.933013 (tol 0.024)
    y: p_up = 0.5000000, 521 up, fraction 0.521 +- 0.0158
  [PASS] y: Born p_up = (1 + r.n)/2: got 0.5, expected 0.5 (tol 1e-15)
  [PASS] y: up fraction = p_up (3 binomial s.e.): got 0.521, expected 0.5 (tol 0.047)
```

Box–Muller noise has the right second moments, and its power passes a
Kolmogorov–Smirnov test (§5) inside the 99.9 % DKW radius. Re-drawing `U₁`
from the same seed reproduces `|z|²` to rounding:

```text
--- 4.2 Box-Muller: complex receiver noise, sigma^2 = 1/2 per quadrature (seed 403)
  var I 0.5030, var Q 0.5029, corr(I, Q) +0.0014, mean |z|^2 1.0059
  KS distance of |z|^2 from Exp(1): 0.0034 (DKW radius at 99.9 %: 0.0062)
  [PASS] var I = 1/2 (3 s.e. = 3 sqrt(2 sigma^4/n)): got 0.502956, expected 0.5 (tol 0.0067)
  [PASS] var Q = 1/2 (3 s.e.): got 0.502948, expected 0.5 (tol 0.0067)
  [PASS] corr(I, Q) = 0 (3 s.e. = 3/sqrt(n)): got 0.00135015, expected 0 (tol 0.0095)
  [PASS] KS distance of |z|^2 from Exp(1) inside the DKW 99.9 % radius
  [PASS] |z|^2 = -ln(1 - U1) exactly: Box-Muller's radius is the inverse-transform power
```

Rejection sampling of the well's Born density keeps half the proposals.
`Δx` is the uncertainty-principle width of
[quantum-mechanics, Chapter 3](../quantum-mechanics/THEORY.md#chapter-3--observables-operators-and-uncertainty),
here measured from about `10⁵` simulated position measurements:

```text
--- 4.3 rejection sampling of |psi_1|^2 = 2 sin^2(pi x) in the infinite well, L = 1 (seed 404)
  200000 uniform proposals, envelope M = 2: accepted 99929, acceptance 0.4996
  <x> = 0.4995, <x^2> = 0.28225 (exact 0.28267), Delta x = 0.1810 (exact 0.1808)
  [PASS] acceptance = 1/M = 1/2 (3 s.e.): got 0.499645, expected 0.5 (tol 0.0034)
  [PASS] <x> = 1/2 (3 s.e.): got 0.499504, expected 0.5 (tol 0.0017)
  [PASS] <x^2> = 1/3 - 1/(2 pi^2) (3 s.e. from the exact 4th moment): got 0.282252, expected 0.282673 (tol 0.0018)
  [PASS] closed form <x^2> vs quadrature of x^2 |psi|^2: got 0.28267274, expected 0.28267274 (tol 1e-13)
  [PASS] (Delta x)^2 = 1/12 - 1/(2 pi^2) (3 s.e. from the exact central 4th moment): got 0.0327478, expected 0.0326727 (tol 0.00037)
```

Now the false-alarm probability at the running data set's threshold,
`T = ln 10⁶`. Twenty
independent runs of `10⁶` trials each:

```text
--- 4.4 naive Monte Carlo of P_fa = 1e-6 at T = ln 1e6 (seed 405)
  T = 13.8155; 20 runs of 1000000 noise samples, threshold crossings: 2 2 1 2 2 2 2 2 0 2 1 0 2 0 1 0 0 0 2 0
  runs with no crossing: 7 of 20 (P = (1 - 1e-6)^1e6 = 0.3679); estimates range 0e+00 .. 2e-06
  trials for 10 % relative error: (1 - p)/(p 0.1^2) = 1e+08
  [PASS] total crossings in 2e7 trials = 20 (3 Poisson s.e.): got 23, expected 20 (tol 13)
  [PASS] P(no crossing in 1e6) = (1 - p)^N vs e^-1: got 0.3678792572, expected 0.3678794412 (tol 1e-06)
  [PASS] zero-crossing runs: 20 e^-1 = 7.4 (3 binomial s.e.): got 7, expected 7.35759 (tol 6.5)
  [PASS] N for 10 % relative error = 1e8 (1 - p): got 99999900, expected 99999900 (tol 1e-06)
```

Seven runs out of twenty estimate zero, as the Poisson law predicts. The
others report `10⁻⁶` or `2 × 10⁻⁶`: one run of `10⁶` trials gives no
usable estimate. Importance sampling with `N = 10⁴` samples for each scale
`s`, where `s = 1` is plain sampling:

```text
--- 4.5 importance sampling by variance scaling: Exp(mean s) proposals (seed 406)
  optimal scale s* = 14.3336 (root of d log m2/ds = 0: 14.3336); relative variance per sample 18.469; variance reduction vs naive 5.414e+04
  [PASS] s* from the quadratic vs root of the derivative of log m2: got 14.33358252, expected 14.33358252 (tol 1e-09)
  [PASS] second moment by quadrature at s*: got 1.9468936e-11, expected 1.9468936e-11 (tol 1e-21)
     s    rel. s.e. (closed form, N = 10000)    estimate +- s.e. (one run)
     1.00      9.99999                         0.000e+00 +- 0.0e+00
  [PASS] s = 1.00: estimate = 1e-6 (3 closed-form s.e.): got 0, expected 1e-06 (tol 3e-05)
     2.00      0.36501                         1.226e-06 +- 4.1e-07
  [PASS] s = 2.00: estimate = 1e-6 (3 closed-form s.e.): got 1.22638e-06, expected 1e-06 (tol 1.1e-06)
     5.00      0.06559                         1.101e-06 +- 6.9e-08
  [PASS] s = 5.00: estimate = 1e-6 (3 closed-form s.e.): got 1.10053e-06, expected 1e-06 (tol 2e-07)
    13.82      0.04299                         1.008e-06 +- 4.4e-08
  [PASS] s = 13.82: estimate = 1e-6 (3 closed-form s.e.): got 1.00766e-06, expected 1e-06 (tol 1.3e-07)
    14.33      0.04298                         9.854e-07 +- 4.3e-08
  [PASS] s = 14.33: estimate = 1e-6 (3 closed-form s.e.): got 9.85431e-07, expected 1e-06 (tol 1.3e-07)
  [PASS] s*: sample second moment of the weights (3 s.e. from the 4th moment): got 1.9327e-11, expected 1.94689e-11 (tol 3.5e-12)
  [PASS] s*: relative s.e. = sqrt(rel. var / N): got 0.04297549988, expected 0.04297549988 (tol 1e-06)
    50.00      0.05682                         1.027e-06 +- 5.9e-08
  [PASS] s = 50.00: estimate = 1e-6 (3 closed-form s.e.): got 1.02664e-06, expected 1e-06 (tol 1.7e-07)
   200.00      0.10316                         8.968e-07 +- 9.7e-08
  [PASS] s = 200.00: estimate = 1e-6 (3 closed-form s.e.): got 8.96808e-07, expected 1e-06 (tol 3.1e-07)
  Chernoff tilt of Chapter 3 (theta = 1 - 1/T, i.e. s = T): relative variance 18.482 vs 18.469 at s*
  [PASS] s = T: relative variance by quadrature: got 18.482314, expected 18.482314 (tol 1e-06)
  [PASS] s* beats the Chernoff tilt, by less than 1 %
  [PASS] trials at s* for 10 % relative error = rel. var / 0.01: got 1846.89359, expected 1846.9 (tol 0.1)
```

At `s*`, `10⁴` samples give 4.3 % precision where plain sampling would need
`5.4 × 10⁴` times as many. The minimum is broad: at `s = 5` and `s = 50` the
relative error is still 6.6 % and 5.7 %. Undershooting is worse than
overshooting, because `m₂` blows up as `s → ½`. Radar-engineering Chapter 9
avoided the rare event another way, by averaging the conditional
probability `exp(−αZ/N)` over simulated noise estimates
([radar-engineering, Chapter 9](../radar-engineering/THEORY.md#chapter-9--cfar-detection-and-clutter)).

Finally the correlated chain, and the clutter dwell:

```text
--- 4.6 Markov-chain correlation: AR(1) chain, rho = 0.9 (seeds 407, 408)
  [PASS] integrated_autocorr_time(x) returns the windowed tau_int: got 9.907989048, expected 9.907989048 (tol 0)
  one chain of 100000: tau_int = 9.91 +- 0.47 (window W = 60; exact (1+rho)/(2(1-rho)) = 9.50), ESS = 5046
  [PASS] tau_int (3 s.e., Sokal: tau sqrt(2(2W+1)/n)): got 9.90799, expected 9.5 (tol 1.4)
  [PASS] ESS = n/(2 tau_int) vs exact n/19 (3 s.e., propagated from tau_int): got 5046.43, expected 5263.16 (tol 7.8e+02)
  400 chains of 1000: sd of the chain means 0.1429; exact 0.1372; naive 1/sqrt(n) 0.0316 (ratio 4.338)
  [PASS] variance of chain means vs exact finite-n sum (3 s.e. = 3 sqrt(2/(R-1)) var): got 0.0204187, expected 0.01882 (tol 0.004)
  [PASS] n var(mean) = 2 tau_int - 2 rho (1 - rho^n)/(n (1 - rho)^2), summed in closed form: got 18.82, expected 18.82 (tol 1e-11)
  [PASS] sd ratio vs its n -> infinity limit sqrt(2 tau_int) = sqrt(19) (1/n correction): got 4.338202393, expected 4.358898944 (tol 0.03)
  clutter, 32 pulses: pulse-to-pulse correlation 0.9980; ESS of the mean power 1.58; Monte Carlo 1/var 1.58 (20000 dwells)
  dwell length 32 ms; correlation time 1/(2 pi sigma_f) = 15.9 ms (rho(t) = exp(-t^2/(2 tau_c^2)))
  [PASS] rho(1 PRI) = exp(-(1 ms)^2/(2 tau_c^2)): got 0.998028026, expected 0.998028026 (tol 1e-15)
  [PASS] var of the dwell's mean power = 1/ESS: Monte Carlo (3 s.e.): got 0.633295, expected 0.634748 (tol 0.036)
  [PASS] ESS = N^2 / sum_ij |rho_ij|^2 (quadratic form): got 1.575429444, expected 1.575429444 (tol 1e-10)
```

The windowed estimate `τ̂_int = 9.91` lies within one standard error of 9.5,
and the chain is worth 5046 independent draws, not `10⁵`. The 400
independent chains confirm the variance formula directly. For `n = 1000` the
exact standard deviation of a chain mean is 4.34 times the naive `1/√n`
(`√19 = 4.36` as `n → ∞`), and the chains' observed spread agrees. The clutter
lines are the lesson for the radar. A 32-pulse dwell lasts 32 ms, only twice
the correlation time `τ_c = 1/(2πσ_f) = 15.9 ms`, and the dwell's mean power
has the variance of 1.6 independent samples. A CFAR or a clutter-map
estimate built from one dwell is far noisier than "32 samples" suggests.
Averaging must run over range cells or over dwells, not over pulses.

### Exercises

1. A simulation of `N = 10⁶` trials sees no threshold crossing. What upper
   bound on `p` does that support at 95 %? Why is "3/N" a good mnemonic?
2. Sample `N(0, 1)` by rejection from a standard Cauchy proposal. Find the
   smallest `M` and the acceptance rate.
3. How many samples do importance sampling at `s*` and plain sampling need
   for 10 % relative error at `P_fa = 10⁻⁶`? Show that their ratio is the
   variance-reduction factor.
4. An AR(1) chain has `ρ = 0.99`. Find `τ_int` and the chain length needed
   for a standard error of 0.01 on the mean of a unit-variance observable.

<details><summary>Answers and hints</summary>

1. `P(0 hits) = (1 − p)^N ≥ 0.05` gives `p ≤ 1 − 0.05^{1/N} ≈ −ln(0.05)/N
   = 2.9957 × 10⁻⁶`, and `−ln 0.05 = 2.996 ≈ 3`.
2. `φ(x)/c(x) = √(π/2)(1 + x²)e^{−x²/2}` peaks at `x = ±1`, so
   `M = √(2π/e) = 1.5203` and the acceptance is `0.6577`.
3. `rel. var/0.01 = 1847` against `(1 − p)/(p · 0.01) ≈ 10⁸`, a ratio of
   `5.41 × 10⁴`, which is `p(1 − p)/(m₂ − p²)`.
4. `τ_int = 99.5`, and `n = 2τ_int/0.01² = 1.99 × 10⁶`.

```text
  --- exercise answers
  1. no crossing in 1e6 trials: 95 % upper limit -ln(0.05)/N = 2.9957e-06
  [PASS] 1. (1 - p)^N = 0.05 solved exactly: got 2.995732274e-06, expected 2.995727786e-06 (tol 1e-11)
  2. normal from Cauchy proposals: M = sqrt(2 pi/e) = 1.5203, acceptance 0.6577
  [PASS] 2. M vs numerical max of phi/Cauchy (attained at x = 1): got 1.5203469, expected 1.5203469 (tol 1e-09)
  [PASS] 2. Monte Carlo acceptance (3 s.e.): got 0.6554, expected 0.657745 (tol 0.0045)
  3. 10 % error at P_fa = 1e-6: s* needs 1847 samples, naive 1e+08; ratio 5.41e+04
  [PASS] 3. ratio of sample sizes = variance reduction factor: got 54144.91694, expected 54144.91694 (tol 0.054)
  4. rho = 0.99: tau_int = 99.5; s.e. 0.01 on the mean needs n = 2 tau / 1e-4 = 1.99e+06
  [PASS] 4. tau_int(0.99) vs 1/2 + sum rho^t: got 99.5, expected 99.5 (tol 1e-09)
```
</details>

### Test sketch

```python
rng = np.random.default_rng(1)
x = sk.Exponential(1.0).sample(rng, 100_000)
assert abs(x.mean() - 1) < 0.015 and np.all(x >= 0)
i, q = sk.box_muller(np.random.default_rng(2), 100_000, sigma=math.sqrt(0.5))
assert abs(np.mean(i**2 + q**2) - 1) < 0.02 and abs(np.mean(i * q)) < 0.01
y, acc = sk.rejection_sample(lambda t: 2 * np.sin(np.pi * t)**2, lambda r, m: r.random(m),
                             lambda t: np.ones_like(t), 2.0, np.random.default_rng(3), 100_000)
assert abs(acc - 0.5) < 0.01 and abs(y.var() - (1/12 - 1/(2 * math.pi**2))) < 0.002
T = math.log(1e6)
assert abs(sk.optimal_is_scale(T) - 14.3336) < 1e-4
p, se = sk.importance_sampling_pfa(T, 10_000, np.random.default_rng(4), scale=sk.optimal_is_scale(T))
assert abs(p - 1e-6) < 0.2e-6 and 0.03e-6 < se < 0.06e-6
x = sk.ar1_chain(0.9, 100_000, np.random.default_rng(5))
tau = sk.integrated_autocorr_time(x)
assert abs(tau - 9.5) < 1.5 and abs(sk.effective_sample_size(x) - len(x) / (2 * tau)) < 1e-9
```

---

## Chapter 5 — Descriptive Statistics, Order Statistics and the Empirical Distribution

### Theory

**Moments and their errors.** The sample mean `x̄` and the sample variance
`s² = Σ(xᵢ − x̄)²/(n − 1)` are unbiased. `Var x̄ = σ²/n`, and to leading order
`Var s² = (μ₄ − σ⁴)/n`, where `μ₄` is the fourth central moment. Each higher
moment costs more data. For the exponential noise power, `μ₄ = 9`, so `s²`
has standard error `√(8/n)`, `√8` times that of the mean. A ratio of moments
is handled by the delta method. The Fano factor `F = s²/x̄` of photon counts
([§2](#chapter-2--the-distributions-of-counting-and-noise)) has

    n Var F̂ ≈ [μ₄ − σ⁴ − 2(σ²/μ)μ₃ + (σ²/μ)² σ²] / μ²,

which is exactly `2` for Poisson light. For single-mode thermal light of mean
`μ = 4` the cumulants `κ₂ = μ(1 + μ)`, `κ₃ = κ₂(1 + 2μ)` and
`κ₄ = κ₂(1 + 6μ + 6μ²)` give `μ₄ = κ₄ + 3κ₂² = 3620` and `n Var F̂ = 120`.
Bunched light's Fano factor is `√60 = 7.746` times noisier to measure than a
laser's.

**Robust statistics.** The *breakdown point* of an estimator is the fraction
of the data that can be moved arbitrarily far before the estimate follows.
It is 0 for the mean (one cell suffices) and ½ for the median. The median has
asymptotic variance `1/(4n f(m)²)` at the population median `m`. The median
absolute deviation `MAD = med|xᵢ − med x|` is the robust scale. For Gaussian
data `σ ≈ 1.4826 MAD`, with `1.4826 = 1/Φ⁻¹(¾)`. For the exponential noise
power, `m = ln 2` and `MAD = d` solves `e^{−(ln 2 − d)} − e^{−(ln 2 + d)} = ½`,
that is `sinh d = ½`, so `MAD = asinh(½) σ² = 0.4812 σ²`. The robust
noise-power estimate `med/ln 2` has variance `1/(n (ln 2)²)` against `1/n`
for the mean: an asymptotic efficiency of `(ln 2)² = 0.480`, paid for
resistance to interferers. That is the trade of OS-CFAR against CA-CFAR.

**Order statistics.** Sort the sample: `X_(1) ≤ … ≤ X_(n)`. `X_(k) ≤ x`
when at least `k` of the `n` fall below `x`, so

    f_(k)(x) = n!/((k − 1)!(n − k)!) F(x)^{k−1} (1 − F(x))^{n−k} f(x),

and `F(X_(k)) ~ Beta(k, n − k + 1)` for any continuous `F`. Exponentials have
an exact representation (Rényi 1953). The spacings
`X_(k) − X_(k−1) = E_k/(n − k + 1)` are independent, by memorylessness, so

    X_(k) = Σ_{i=1}^{k} E_i/(n − i + 1),     E X_(k) = Σ_{i=0}^{k−1} 1/(n − i),     Var X_(k) = Σ_{i=0}^{k−1} 1/(n − i)²,

and the moment generating function factorizes. The OS-CFAR false-alarm
probability of
[radar-engineering, Chapter 9](../radar-engineering/THEORY.md#chapter-9--cfar-detection-and-clutter)
follows in one line (Rohling 1983):

    P_fa = E[e^{−α X_(k)}] = Π_{i=0}^{k−1} (n − i)/(n − i + α).

For `k = 12` of `n = 16`, `α = 20.9542` gives `10⁻⁶`. In CFAR form the
detector is the ratio test of statkit's `Test` interface:
`statistic = x_CUT/X_(k)`, `threshold(p_fa) = α`.

**The empirical distribution function.** `F_n(x) = #{Xᵢ ≤ x}/n` has
`nF_n(x) ~ Bin(n, F(x))` at each `x`, and it converges uniformly to `F`
(Glivenko–Cantelli). The Dvoretzky–Kiefer–Wolfowitz inequality, with
Massart's (1990) tight constant, bounds the whole curve:

    P(sup_x |F_n(x) − F(x)| > ε) ≤ 2 e^{−2nε²}     ⇒     ε = √(ln(2/a)/(2n))

is a distribution-free simultaneous band at level `1 − a`. Its half-width at 95 %
(`a = 0.05`) is 0.0429 for `n = 1000`. The Kolmogorov–Smirnov statistic
`D_n = sup|F_n − F|` has a null distribution that does not depend on `F`, provided `F` is
continuous (Kolmogorov 1933). The bootstrap of
[§9](#chapter-9--confidence-intervals-and-resampling) samples from `F_n`.

**Kernel density estimates.** `f̂_h(x) = (nh)^{−1} Σ K((x − Xᵢ)/h)`
(Rosenblatt 1956; Parzen 1962) has bias `(h²/2) μ₂(K) f″(x)` and variance
`f(x) R(K)/(nh)`, with `R(K) = ∫K²`. Minimizing the integrated sum gives

    h* = [R(K) / (μ₂(K)² R(f″) n)]^{1/5}.

For a Gaussian kernel and Gaussian data, `h* = (4/3)^{1/5} σ n^{−1/5}`: this
is Silverman's (1986) rule `1.06 σ n^{−1/5}`. It is optimal only for Gaussian
data.

**Where intuition fails.** (i) A density estimate at a boundary. The noise
power lives on `x ≥ 0`, and a Gaussian kernel there spills half its mass
below zero. Exactly, for `Exp(1)` data,

    E f̂_h(x) = e^{h²/2 − x} Φ(x/h − h),     E f̂_h(0) = e^{h²/2} Q(h) → ½ f(0).

The bias is `O(1)`, not `O(h²)`. Reflecting the data about zero restores the
factor two but leaves an `O(h)` bias, because `f′(0) ≠ 0`. (ii) The ECDF
measures the bulk. Mix 1 % of clutter 10 dB above the noise into the
background. The CDF moves by at most `0.01 max(e^{−x/10} − e^{−x}) = 0.0070`,
at `x = ln 10/0.9`, which is invisible to a KS test on 1000 cells. Yet
`P(X > ln 10⁶)` rises from `10⁻⁶` to `2.5 × 10⁻³`. A goodness-of-fit test in
the bulk cannot certify a detection threshold. The tail must be checked
where it is used ([§4](#chapter-4--monte-carlo-and-sampling),
[§8](#chapter-8--hypothesis-testing-and-detection)).

### Worked example

Receiver noise power, `n = 1000` cells (seed `501`). The MAD's standard error
comes from 2000 replicate samples (seed `502`):

```text
--- 5.1 location and scale of the noise power, n = 1000 (seeds 501, 502)
  mean 0.9948, variance 0.8893, median 0.7157 (ln 2 = 0.6931), MAD 0.4798 (asinh(1/2) = 0.4812)
  s.e.: mean 1/sqrt(n) = 0.0316; median 1/(2 f(ln 2) sqrt(n)) = 0.0316; MAD 0.0219 (2000 replicate samples)
  [PASS] mean = 1 (3 s.e.): got 0.994755, expected 1 (tol 0.095)
  [PASS] variance = 1 (3 s.e., sqrt((mu4 - 1)/n) = sqrt(8/n)): got 0.889278, expected 1 (tol 0.27)
  [PASS] median = ln 2 (3 s.e., 1/(2 f(m) sqrt n) with f(ln 2) = 1/2): got 0.715746, expected 0.693147 (tol 0.095)
  Gaussian MAD consistency factor 1/Phi^-1(3/4) = 1.4826
  [PASS] 1/Phi^-1(3/4): MAD of N(0,1) by root of Phi(d) - Phi(-d) = 1/2: got 1.482602219, expected 1.482602219 (tol 1e-12)
  [PASS] MAD = asinh(1/2) (3 replicate s.e.): got 0.479811, expected 0.481212 (tol 0.066)
  [PASS] asinh(1/2) solves F(ln2 + d) - F(ln2 - d) = 1/2: got 0.4812118251, expected 0.4812118251 (tol 1e-12)
```

A 16-cell CFAR reference window, clean and with one 25 dB Swerling 1
interferer (mean power `1 + 10^{2.5}`) in it, simulated over `10⁵` windows
(seed `503`). The exact expectations with the interferer integrate
`P(X_(k) > t)`. That probability is binomial in the clean cells, weighted by
whether the interferer lies below `t`:

```text
--- 5.2 one 25 dB interferer in a 16-cell reference window (seed 503)
  estimator   E[clean]  E[with interferer]  ratio   Monte Carlo (1e5 windows)
  mean         1.0000       20.7642       20.764   0.9989 / 20.6813
  [PASS] mean: clean window, Monte Carlo vs exact (3 s.e.): got 0.998856, expected 1 (tol 0.0024)
  [PASS] mean: with interferer, Monte Carlo vs exact (3 s.e.): got 20.6813, expected 20.7642 (tol 0.19)
  median       0.7254        0.7965        1.098   0.7233 / 0.7946
  [PASS] median: clean window, Monte Carlo vs exact (3 s.e.): got 0.723341, expected 0.725372 (tol 0.0023)
  [PASS] median: with interferer, Monte Carlo vs exact (3 s.e.): got 0.794619, expected 0.796462 (tol 0.0026)
  x_(12)       1.2974        1.4837        1.144   1.2948 / 1.4817
  [PASS] x_(12): clean window, Monte Carlo vs exact (3 s.e.): got 1.29476, expected 1.2974 (tol 0.0038)
  [PASS] x_(12): with interferer, Monte Carlo vs exact (3 s.e.): got 1.48174, expected 1.48373 (tol 0.0045)
  CA-CFAR threshold (alpha x mean) rises by 13.17 dB with the interferer
  [PASS] rise = 10 log10(1 + 10^2.5/16): got 13.17315943, expected 13.17315943 (tol 1e-12)
  [PASS] median, exact with interferer vs strong-interferer limit (order stats of 15 cells): got 0.7964625, expected 0.79680042 (tol 0.002)
```

One cell in sixteen multiplies the mean by 20.8, which raises a CA-CFAR
threshold by 13.17 dB and masks the target beside the interferer. The median
moves by 10 % and `x_(12)` by 14 %. Next the photon counts of the running
data set, 1000 counting windows of mean 4 (seed `504`):

```text
--- 5.3 photon counts: Fano factor of coherent and thermal light, mean 4, 1000 windows (seed 504)
  coherent: mean 4.078, var 3.990, Fano 0.978 +- 0.0447 (exact 1)
  thermal:  mean 4.049, var 21.094, Fano 5.210 +- 0.3464 (exact 1 + mu = 5); mu4 = 3620
  thermal/coherent s.e. ratio sqrt(120/2) = 7.746
  [PASS] s.e. ratio = sqrt(60): got 7.745966692, expected 7.745966692 (tol 1e-12)
  [PASS] coherent Fano = 1 (3 s.e.): got 0.978398, expected 1 (tol 0.13)
  [PASS] thermal Fano = 5 (3 s.e.): got 5.20961, expected 5 (tol 1)
  [PASS] Poisson: delta-method s.e. of the Fano factor = sqrt(2/n): got 0.04472135955, expected 0.04472135955 (tol 1e-12)
  [PASS] thermal mu4 from cumulants vs direct sum over the pmf: got 3620, expected 3620 (tol 1e-06)
  [PASS] thermal: n Var(F) = 120: got 120, expected 120 (tol 1e-09)
```

The coherent and thermal Fano factors are each within their standard
errors, but the thermal error bar is 7.746 times wider. The empirical
distribution and its band, with the band's exact coverage from the
finite-`n` Kolmogorov distribution (`scipy.stats.kstwo`) and the
contaminated background (seeds `505`, `506`):

```text
--- 5.4 the empirical distribution function and the DKW band (seeds 501, 505, 506)
  n = 1000: DKW 95 % half-width eps = 0.042947; noise sample KS distance D = 0.0213
  coverage of the band: exact (Kolmogorov, finite n) 0.9514, Monte Carlo 0.9570 (2000 samples)
  [PASS] D_n vs scipy.stats.kstest: got 0.02127415748, expected 0.02127415748 (tol 1e-12)
  [PASS] noise sample: D_n < eps (Exp(1) inside the band)
  [PASS] DKW band is conservative: exact coverage >= 0.95
  [PASS] Monte Carlo coverage vs exact (3 binomial s.e.): got 0.957, expected 0.951446 (tol 0.014)
  1 % clutter 10 dB up: sup |F_mix - F_exp| = 0.006968 at x = 2.5584; sample D = 0.0189 < eps; KS p-value 0.86
  but P(X > ln 1e6) = 2.5129e-03, 2513 times the design 1e-6; a band of half-width 1e-7 needs n = 1.84e+14
  [PASS] sup distance: closed form vs grid search: got 0.006968373144, expected 0.006968373144 (tol 1e-09)
  [PASS] contaminated sample passes the KS test at 5 % (D < eps)
  [PASS] contaminated P_fa = 0.99e-6 + 0.01 e^{-T/10} vs 1 - F_mix(T): got 0.002512876432, expected 0.002512876432 (tol 1e-15)
```

The DKW band is conservative by 0.0014 in coverage. The contaminated sample
passes the KS test with `p = 0.86`, although a threshold set for clean noise
would false-alarm 2513 times too often. Order statistics and OS-CFAR, on the
seed-`503` windows:

```text
--- 5.5 order statistics and OS-CFAR, k = 12 of N = 16 (seed 503 windows)
  E x_(12) = H_16 - H_4 = 1.297396; alpha(P_fa = 1e-6) = 20.9542 = 13.21 dB; mean threshold alpha E x_(12) = 27.19 (CA-CFAR: 21.94)
  F(x_(12)) ~ Beta(12, 5): mean 0.7051 (12/17 = 0.7059)
  [PASS] CA-CFAR alpha = N(P_fa^(-1/N) - 1) gives (1 + alpha/N)^(-N) = 1e-6: got 1e-06, expected 1e-06 (tol 1e-18)
  [PASS] CA-CFAR alpha = 21.94 (radar-engineering Ch 9): got 21.94197929, expected 21.942 (tol 0.0005)
  [PASS] E x_(12): Renyi sum vs integral of the order-statistic density: got 1.2973957, expected 1.2973957 (tol 1e-10)
  [PASS] P_fa = E exp(-alpha x_(12)): product formula vs integral: got 1e-06, expected 1e-06 (tol 1e-15)
  [PASS] alpha agrees with radar-engineering Ch 9 (20.9542): got 20.95415996, expected 20.9542 (tol 5e-05)
  [PASS] F(x_(12)) Beta(12, 5) mean (3 s.e.): got 0.705086, expected 0.705882 (tol 0.001)
```

Three routes give the same `α`: the product formula, the integral of
`e^{−αx}` against the order-statistic density, and the radar course's
value. The OS threshold is higher on average than CA's, which is the
homogeneous-noise price of robustness. Finally the kernel density estimate
of the noise power:

```text
--- 5.6 kernel density estimate of the noise power (seed 501 sample)
  Silverman h = 1.06 s n^(-1/5) = 0.2511; AMISE optimum for Gaussian data c n^(-1/5), c = 1.0592 ((4/3)^(1/5) = 1.0592)
  f(0) = 1: KDE 0.3993, expected e^(h^2/2) Q(h) = 0.4137; reflected 2 f_hat(0) = 0.7986
  f(1) = 0.3679: KDE 0.3938, expected 0.3796
  [PASS] Gaussian-reference AMISE constant (4/3)^(1/5) vs numerical minimum: got 1.0592238, expected 1.0592238 (tol 1e-06)
  [PASS] E f_hat(0) closed form vs quadrature of the kernel against e^-x: got 0.4137111, expected 0.4137111 (tol 1e-10)
  [PASS] KDE at the boundary x = 0 vs its expectation (3 s.e.): got 0.399295, expected 0.413711 (tol 0.054)
  [PASS] KDE at x = 1 vs its expectation (3 s.e., var ~ f R(K)/(n h)): got 0.393787, expected 0.379624 (tol 0.061)
```

Inside the support the estimate's expectation is 0.3796 against
`f(1) = 0.3679`, 3 % high, as the bias `h²f″/2` predicts (`f″ = f` here).
At the boundary the estimate is 0.40 for a density of 1, and reflection
recovers only 0.80 of it.

### Exercises

1. Show that the MAD of `Exp(1)` is `asinh(½) = ln((1 + √5)/2)` and write a
   noise-power estimator from it.
2. Use the Rényi representation to find the exact mean and variance of the
   16-cell sample median `(X_(8) + X_(9))/2` of unit exponentials. What is
   its efficiency, after rescaling to be unbiased, against the mean? Compare
   the large-`n` value.
3. How many samples make the 95 % DKW band 0.01 wide on each side?
4. How many counting windows measure the thermal Fano factor (`μ = 4`) to
   ±0.1 at one standard error?

<details><summary>Answers and hints</summary>

1. `sinh d = ½` gives `d = ln(½ + √(5/4))`. Then `σ̂² = MAD/0.4812`.
2. `X_(8) + X_(9) = 2X_(8) + E₉/8`, so `E = Σ_{j=9}^{16} 1/j + 1/16 = 0.7254`
   and `Var = Σ_{j=9}^{16} 1/j² + 1/256 = 0.06083`. The efficiency is
   `(1/16)/(Var/E²) = 0.541`, against `(ln 2)² = 0.480` for large `n`.
3. `n = ⌈ln 40/(2 · 0.01²)⌉ = 18445`.
4. `n = 120/0.1² = 12000`.

```text
  --- exercise answers
  1. robust noise power: sigma^2 = median/ln 2 = MAD/asinh(1/2) = MAD/0.4812
  [PASS] 1. asinh(1/2) = ln((1 + sqrt 5)/2): got 0.4812118251, expected 0.4812118251 (tol 1e-15)
  2. 16-cell median: E = 0.7254, Var = 0.06083; efficiency vs the mean 0.541 (large n: (ln 2)^2 = 0.480)
  [PASS] 2. E median (Renyi) vs Monte Carlo over 1e5 windows (3 s.e.): got 0.723341, expected 0.725372 (tol 0.0023)
  [PASS] 2. Var median (Renyi) vs Monte Carlo (3 s.e., from the sample 4th moment): got 0.0603293, expected 0.0608307 (tol 0.00095)
  3. DKW half-width 0.01 at 95 %: n = 18445
  [PASS] 3. eps(n) <= 0.01 < eps(n - 1)
  4. thermal Fano factor to +-0.1 (one s.e.): n = 120/0.01 = 12000 windows
  [PASS] 4. 120/0.1^2: got 12000, expected 12000 (tol 1e-09)
```
</details>

### Test sketch

```python
x = np.random.default_rng(1).exponential(size=1000)
xs, F = sk.ecdf(x)
assert np.all(np.diff(xs) >= 0) and F[0] == 1e-3 and F[-1] == 1.0
assert abs(sk.dkw_epsilon(1000, 0.95) - 0.042947) < 1e-6
assert sk.ks_statistic(x, lambda t: -np.expm1(-t)) < sk.dkw_epsilon(1000, 0.999)
assert abs(sk.exp_order_stat_mean(12, 16) - 1.297396) < 1e-6
assert abs(sk.OSCFAR(16, 12).threshold(1e-6) - 20.9542) < 1e-4
assert sk.OSCFAR(16, 12).decide((100.0, np.ones(16)), 1e-6) and not sk.OSCFAR(16, 12).decide((20.0, np.ones(16)), 1e-6)
assert abs(sk.mad(np.random.default_rng(2).exponential(size=200_000)) - math.asinh(0.5)) < 0.01
z = np.random.default_rng(3).standard_normal(1000)
assert abs(sk.silverman_bandwidth(z) - 1.06 * z.std(ddof=1) * 1000**-0.2) < 1e-12
assert abs(np.trapezoid(sk.kde(z, np.linspace(-6, 6, 2001), 0.3), dx=0.006) - 1) < 1e-6
assert abs(sk.fano_factor(np.random.default_rng(4).poisson(4.0, 100_000)) - 1) < 0.02
```

---

## Chapter 6 — Point Estimation and Maximum Likelihood

### Theory

**Bias, variance and mean squared error.** An estimator `θ̂ = t(X₁, …, X_n)`
is a random variable. Its bias is `b = E θ̂ − θ`, and its mean squared error
splits as

    MSE = E(θ̂ − θ)² = Var θ̂ + b².

It is *consistent* if `θ̂ → θ` in probability as `n → ∞`. Unbiasedness is
neither necessary nor sufficient for a good estimator. For Gaussian data,
`Σ(xᵢ − x̄)² ~ σ²χ²_{n−1}`, so the estimator `Σ(xᵢ − x̄)²/d` has

    MSE(d) = σ⁴ [2(n − 1)/d² + ((n − 1)/d − 1)²],

which is smallest at `d = n + 1`, with `2σ⁴/(n + 1)`. It is not smallest at
`d = n − 1` (unbiased) or at `d = n` (maximum likelihood).

**Sufficiency.** A statistic `T(X)` is sufficient for `θ` when the
likelihood factorizes as `p(x | θ) = g(T(x), θ) h(x)`. Then the conditional
law of the data given `T` does not involve `θ` (Fisher 1922). The sum `Σxᵢ`
is sufficient for exponential noise power, `Σaᵢ²` for a Rayleigh envelope,
and the up-counts `kᵢ` for qubit shots. Conditioning any estimator on a
sufficient statistic never increases its MSE (Rao 1945; Blackwell 1947). If
`T` is also complete, the result is the unique minimum-variance unbiased
estimator (Lehmann and Scheffé 1950). Exercise 1 does this for a tail
probability.

**Moments against likelihood.** The method of moments (Pearson 1894)
solves `m_k(θ) = (1/n) Σ xᵢ^k` for as many `k` as there are parameters. If
`θ = h(m)`, the delta method gives `n Var θ̂ → ∇hᵀ Σ_m ∇h`, where `Σ_m` is
the covariance of `(x, x², …)` and needs moments up to twice the highest
used. Maximum likelihood (Fisher 1922) maximizes `ℓ(θ) = Σ ln p(xᵢ | θ)`. It
is invariant under reparametrization, and under regularity conditions it is
consistent and asymptotically `N(θ, I(θ)⁻¹/n)`, with `I` the Fisher
information per observation. It attains the Cramér–Rao bound of
[§7](#chapter-7--fisher-information-and-the-cramérrao-bound)
asymptotically. Three clutter laws show how much that can matter.

- *Rayleigh* (`σ` per quadrature). The MLE `σ̂ = √(Σaᵢ²/2n)` uses the
  sufficient statistic, and `Σaᵢ²/σ² ~ χ²_{2n}` gives exact finite-`n`
  moments, with `E σ̂ = σ Γ(n + ½)/(Γ(n)√n)`. The moment estimator
  `σ̂ = ā √(2/π)` has `n Var = σ²(4/π − 1)`. Its efficiency is
  `1/(4(4/π − 1)) = 0.915`: almost free.
- *Weibull* (shape `c`, scale `b`). `∂ℓ/∂b = 0` gives `b̂ᶜ = mean(xᶜ)`.
  Substituting leaves one monotone equation in `c`:

      Σ xᵢᶜ ln xᵢ / Σ xᵢᶜ − 1/c − mean(ln x) = 0.

  The Fisher matrix, with `γ` Euler's constant, is
  `I_cc = [(1 − γ)² + π²/6]/c²`, `I_cb = −(1 − γ)/b` and `I_bb = (c/b)²`,
  so `n Var ĉ → 6c²/π²`. The moment estimator inverts
  `E x²/(E x)² = Γ(1 + 2/c)/Γ(1 + 1/c)²`.
- *K* (intensity, shape `ν`, mean `μ`; speckle times a gamma texture, as
  in radar-engineering Chapter 9). The density
  `p(I) = (2/Γ(ν)) (ν/μ)^{(ν+1)/2} I^{(ν−1)/2} K_{ν−1}(2√(νI/μ))` has no
  closed-form MLE. The moments `E Iᵏ = μᵏ k! Γ(ν + k)/(Γ(ν) νᵏ)` give the
  moment estimator `ν̂ = 1/(m₂/(2m₁²) − 1)`. At `ν = 1` it leans on
  `E I⁴ = 576`, and the delta method gives `n Var ν̂ = 60` exactly, against
  `4.96` for the MLE.

**The MLE of a spin direction and of a qubit.** With `N` shots along each
of `x`, `y`, `z` and up-counts `kᵢ ~ Bin(N, (1 + rᵢ)/2)`,

    ℓ(r) = Σᵢ [kᵢ ln(1 + rᵢ) + (N − kᵢ) ln(1 − rᵢ)] + const.

The unconstrained maximum is *linear inversion*, `r̂ᵢ = 2kᵢ/N − 1`, which is
unbiased with `N · MSE = Σ(1 − rᵢ²)`. A state, however, must have `|r| ≤ 1`:
`ρ = (1 + r·σ)/2` has eigenvalues `(1 ± |r|)/2`
([quantum-mechanics, Chapter 8](../quantum-mechanics/THEORY.md#chapter-8--spin-one-half)).
The maximum-likelihood state maximizes `ℓ` over the Bloch ball (Hradil
1997; James et al. 2001). When `r̂_LI` lies outside, the maximum is on the
sphere, and its direction is the MLE of the spin direction. That point is
not the radial projection `r̂/|r̂|`. The curvature `N/(1 − rᵢ²)` differs from
axis to axis, so the likelihood moves the estimate least along the axes it
measures best.

**Where intuition fails.** "Unbiased" sounds like "correct", and both
examples here contradict it. Linear inversion is unbiased, and for the
running state (`|r| = 1`) it returns an unphysical density matrix, with a
negative "probability", about half the time: exactly 0.5189 at
`N = 1000`. For a pure state along a measured axis it does so almost
always. The constrained MLE is biased inward (it never leaves the ball,
so on average it lies inside the sphere on which the true state sits), and
it has the smaller MSE. Among clutter estimators, the method of moments looks
harmless for Rayleigh (efficiency 0.915). In spiky K clutter its efficiency is 0.083, and in short windows its moment ratio falls below one, so
that `ν̂` comes out negative or infinite.

### Worked example

The variance of one quadrature of the receiver noise (`σ² = ½`) from
`n = 16` samples, with three divisors, over `10⁵` data sets (seed `601`):

```text
--- 6.1 bias, variance and MSE: the quadrature variance from n = 16 samples, sigma^2 = 1/2 (seed 601)
  divisor   bias (exact)   MSE (exact)   MSE (Monte Carlo, 1e5 samples)
  n -1     +0.00000      0.033333      0.033540
  [PASS] divisor 15: Monte Carlo MSE vs (sigma^4)(2(n-1)/d^2 + ((n-1)/d - 1)^2) (3 s.e.): got 0.0335398, expected 0.0333333 (tol 0.00054)
  n +0     -0.03125      0.030273      0.030441
  [PASS] divisor 16: Monte Carlo MSE vs (sigma^4)(2(n-1)/d^2 + ((n-1)/d - 1)^2) (3 s.e.): got 0.0304414, expected 0.0302734 (tol 0.00044)
  n +1     -0.05882      0.029412      0.029549
  [PASS] divisor 17: Monte Carlo MSE vs (sigma^4)(2(n-1)/d^2 + ((n-1)/d - 1)^2) (3 s.e.): got 0.0295486, expected 0.0294118 (tol 0.00038)
  [PASS] divisor n + 1 MSE = 2 sigma^4/(n + 1): got 0.02941176471, expected 0.02941176471 (tol 1e-15)
```

The biased divisors win, as the closed form says. The unbiased estimator
has the largest error. Rayleigh envelopes, `n = 100`, 20,000 data sets
(seed `602`):

```text
--- 6.2 Rayleigh envelope: method of moments vs maximum likelihood, n = 100 (seed 602)
  n Var: MLE 0.12423 (exact 0.12484, CRB sigma^2/4 = 0.12500), MoM 0.13563 (exact sigma^2 (4/pi - 1) = 0.13662)
  bias: MLE -0.00091 (exact -0.00088), MoM -0.00018 (exact 0); asymptotic efficiency of MoM 1/(4(4/pi - 1)) = 0.9149
  [PASS] MLE variance, Monte Carlo vs exact chi^2 result (3 s.e.): got 0.124228, expected 0.124843 (tol 0.0037)
  [PASS] MoM variance, Monte Carlo vs sigma^2 (4/pi - 1)/n (3 s.e.): got 0.135625, expected 0.13662 (tol 0.004)
  [PASS] MLE bias, Monte Carlo vs exact (3 s.e.): got -0.000913296, expected -0.000883328 (tol 0.00075)
  [PASS] MoM bias = 0 (3 s.e.): got -0.000178624, expected 0 (tol 0.00078)
  [PASS] exact MLE variance -> CRB sigma^2/(4n) (within 1/n): got 0.1248433606, expected 0.125 (tol 0.0012)
```

The MLE's exact finite-`n` variance, `0.12484/n`, lies just below the
Cramér–Rao value `σ²/4n = 0.125/n`. That is allowed, because the MLE is
slightly biased (`−0.00088`). Weibull clutter of the running data set,
shape 1.5 at unit mean power as in
[§2](#chapter-2--the-distributions-of-counting-and-noise), is fitted with
both methods to 400 data sets of 500 cells (seed `603`). The
asymptotic variance comes from the closed-form Fisher matrix and is checked
against a quadrature of the score's outer product:

```text
--- 6.3 Weibull clutter amplitude, shape c = 1.5, unit mean power (b = 0.9165): n = 500 cells, 400 data sets (seed 603)
  sd of c_hat: MLE 0.0536 (asymptotic sqrt(6/pi^2) c/sqrt(n) = 0.0523), MoM 0.0554 (delta method 0.0555)
  mean c_hat: MLE 1.5058, MoM 1.5073; asymptotic efficiency of MoM 0.889
  [PASS] Var c_hat x n: inverse Fisher (closed form) vs 6 c^2/pi^2: got 1.367835979, expected 1.367835979 (tol 1e-12)
  [PASS] Fisher matrix: closed form vs quadrature of the score outer product, all entries to 1e-7
  [PASS] MLE sd of c_hat vs asymptotic (3 s.e.): got 0.0535763, expected 0.0523037 (tol 0.0051)
  [PASS] MoM sd of c_hat vs delta method (3 s.e.): got 0.0553732, expected 0.0554699 (tol 0.0055)
  [PASS] MLE mean c_hat = 1.5 (3 s.e.): got 1.50577, expected 1.5 (tol 0.008)
  [PASS] MoM mean c_hat = 1.5 (3 s.e.): got 1.50734, expected 1.5 (tol 0.0083)
```

For a moderately spiky Weibull the moment estimator keeps 89 % efficiency.
K clutter with `ν = 1` is a different story. The Fisher information is
computed by quadrature twice, as `E[score scoreᵀ]` and as `−E[∂² ln p]`.
One data set of 1000 cells is fitted (seed `604`), and 32-cell windows are
counted where the moment estimator breaks (seeds `605`, `606`):

```text
--- 6.4 K-distributed clutter intensity, nu = 1, mean 1 (seeds 604, 605, 606)
  one data set of 1000 cells: MoM nu = 1.371, MLE nu = 1.146, MLE mean = 0.957
  asymptotic sd of nu_hat at n = 1000: MLE 0.0704, MoM (delta method) 0.2449; MoM efficiency 0.083 (1/12.1)
  errors in standard errors: MLE +2.07, MoM +1.51
  [PASS] K pdf integrates to 1 (quadrature): got 1, expected 1 (tol 1e-09)
  [PASS] E[I^2] = 2 mu^2 (1 + 1/nu) = 4 vs quadrature: got 4, expected 4 (tol 1e-08)
  [PASS] Fisher info (nu, nu): E[score^2] vs -E[d^2 log p]: got 0.225098, expected 0.225123 (tol 0.0001)
  [PASS] Fisher info (nu, mu): E[score score] vs -E[d^2 log p]: got 0.0973816, expected 0.0973505 (tol 0.0001)
  [PASS] MLE nu on the data set = 1 (3 asymptotic s.e.): got 1.14571, expected 1 (tol 0.21)
  [PASS] MLE mean on the data set = 1 (3 asymptotic s.e.): got 0.957327, expected 1 (tol 0.16)
  [PASS] MoM nu on the data set = 1 (3 asymptotic s.e.): got 1.37093, expected 1 (tol 0.73)
  n Var(nu_hat): MLE 4.962 (inverse Fisher), MoM 60.000 (16 Var I - 4 Cov(I, I^2) + Var(I^2)/4 = 48 - 128 + 140)
  [PASS] MoM n Var = 60 from the moments 1, 4, 36, 576: got 60, expected 60 (tol 1e-09)
  [PASS] MoM delta-method variance: analytic vs numerical gradient: got 60, expected 60 (tol 1e-06)
  32-cell windows: MoM nu_hat < 0 or infinite in 0.024 of 20000 windows (0.0255 of 200000)
  [PASS] MoM failure rate: two independent runs agree (3 combined s.e.): got 0.0242, expected 0.02546 (tol 0.0035)
```

The MLE needs 12.1 times fewer cells for the same precision. On the one
data set it lands at 1.146, 2.07 of its standard errors from the truth. The
moment estimate (1.371) sits 1.51 of its own, much larger, standard errors
away. Finally the qubit: one experiment of 1000 shots per axis
(seed `607`), and 500 repeated experiments (seed `608`). The exact
probability of an unphysical estimate sums the binomial law of `k_y` over
every pair `(k_x, k_z)`:

```text
--- 6.5 qubit tomography: linear inversion vs maximum likelihood, 1000 shots per axis (seeds 607, 608)
  counts up (x, y, z) = (930, 524, 769); linear inversion r = (0.860, 0.048, 0.538), |r| = 1.0156
  rho eigenvalues -0.0078, +1.0078; MLE r = (0.851, 0.046, 0.523), |r| = 1.0000
  radial projection r/|r| = (0.847, 0.047, 0.530): log-likelihood -0.058 relative to the MLE
  [PASS] MLE log-likelihood exceeds the radial projection's (both on the sphere)
  count errors in standard deviations (x, y, z): (-0.38, +1.52, +1.39)
  [PASS] linear inversion within 3 s.e. of the true Bloch vector, each axis
  [PASS] rho eigenvalues = (1 -+ |r|)/2: smallest: got -0.007776525649, expected -0.007776525649 (tol 1e-14)
  [PASS] MLE lies on the Bloch sphere when |r_LI| > 1: got 1, expected 1 (tol 1e-12)
  P(|r_LI| > 1): exact 0.5189, Monte Carlo 0.498 (500 experiments)
  mean squared error x N: linear inversion 1.973 (exact sum(1 - r_i^2) = 2), MLE 1.727
  [PASS] P(unphysical): Monte Carlo vs exact sum (3 s.e.): got 0.498, expected 0.518868 (tol 0.067)
  [PASS] LI MSE x N = 2 (3 s.e.): got 1.97312, expected 2 (tol 0.24)
  [PASS] MLE MSE below linear inversion on the same data (paired, 3 s.e. of the difference)
```

The counts are each within 1.52 standard deviations of their means, yet
`ρ̂_LI` has the eigenvalue −0.0078. The constrained MLE lies on the sphere
and fits the counts better than the radial projection does. Over repeated
experiments its mean squared error is `1.727/N` against `1.973/N` for linear
inversion on the same data (the exact value for linear inversion is `2/N`).

### Exercises

1. Sixteen exponential cells of unit mean are given, and `p = P(X > 3)` is
   wanted. Compare the fraction of cells above 3, the plug-in MLE
   `e^{−3/x̄}`, and the Rao–Blackwell estimator `(1 − 3/S)₊^{15}` with
   `S = Σxᵢ`. Show that the last is unbiased.
2. Derive the asymptotic efficiency of the Rayleigh moment estimator.
3. How many cells fix a Weibull shape near 1.5 to ±0.05 at one standard
   error, with the MLE?
4. A qubit is prepared in `|↑⟩` (`r = ẑ`) and measured 1000 times along
   each axis. How often is linear inversion unphysical?

<details><summary>Answers and hints</summary>

1. Given `S = s`, `X₁/s ~ Beta(1, 15)`, so `P(X₁ > 3 | S) = (1 − 3/S)₊^{15}`.
   The fraction of cells above 3 has variance `p(1 − p)/16 = 0.002957`; the
   Rao–Blackwell estimator, `0.001442`. The plug-in MLE is biased upward,
   with mean `0.054097` against `p = 0.049787`.
2. `n Var(ā√(2/π)) = (2/π)σ²(2 − π/2) = σ²(4/π − 1)` against the bound
   `σ²/4`: efficiency `0.9149`.
3. `n = ⌈6c²/(π² · 0.05²)⌉ = 548`.
4. `k_z = N` always, so `r̂_z = 1`, and the estimate is physical only if
   `k_x = k_y = 500`: `1 − P(k = 500)² = 0.99936`, with
   `P(k = 500) ≈ √(2/(πN)) = 0.02523`.

```text
  --- exercise answers
  1. P(X > 3) = e^-3 = 0.049787 from 16 cells: fraction above, var 0.002957; UMVUE (1 - t/S)^15, mean 0.049787, var 0.001442; plug-in e^(-t/xbar), mean 0.054097
  [PASS] 1. UMVUE is unbiased (quadrature over S ~ Gamma(16)): got 0.049787068, expected 0.049787068 (tol 1e-10)
  [PASS] 1. UMVUE variance: quadrature vs Monte Carlo (3 s.e.): got 0.00144091, expected 0.00144232 (tol 1.8e-05)
  [PASS] 1. plug-in e^(-t/xbar) mean: quadrature vs Monte Carlo (3 s.e.): got 0.0540353, expected 0.0540973 (tol 0.00025)
  [PASS] 1. UMVUE variance below the indicator average's p(1 - p)/n
  2. Rayleigh MoM efficiency 1/(4(4/pi - 1)) = 0.9149
  [PASS] 2. efficiency = (CRB sigma^2/4)/(sigma^2 (4/pi - 1)): got 0.9149480916, expected 0.9149480916 (tol 1e-15)
  3. Weibull shape to +-0.05 (one s.e.): n = 6 c^2/(pi^2 0.05^2) -> 548 cells
  [PASS] 3. sd(n) <= 0.05 < sd(n - 1)
  4. pure state along z: P(|r_LI| > 1) = 1 - P(k_x = 500)^2 = 0.99936 (P(k = 500) = 0.02523)
  [PASS] 4. P(k = 500) vs Stirling sqrt(2/(pi N)): got 0.02522501818, expected 0.02523132522 (tol 2e-05)
```
</details>

### Test sketch

```python
a = np.random.default_rng(1).rayleigh(1 / math.sqrt(2), 10_000)
assert abs(sk.RayleighMLE().fit(a) - math.sqrt(np.mean(a**2) / 2)) < 1e-15
assert abs(sk.RayleighMLE().fisher(1 / math.sqrt(2), 100) - 800) < 1e-9
c, b = sk.WeibullMLE().fit(np.random.default_rng(2).weibull(1.5, 5000))
assert abs(c - 1.5) < 0.1 and abs(b - 1) < 0.05
assert abs(np.linalg.inv(sk.WeibullMLE().fisher((1.5, 1.0), 1))[0, 0] - 6 * 1.5**2 / math.pi**2) < 1e-12
k = sk.KClutter(1.0, 1.0)
t = math.log(1e6)
assert abs(k.var() - 3) < 1e-12 and abs(k.sf(t) - 2 * math.sqrt(t) * special.k1(2 * math.sqrt(t))) < 1e-12
nu, mu = sk.KMLE().fit(k.sample(np.random.default_rng(3), 2000))
assert abs(nu - 1) < 0.25 and abs(mu - 1) < 0.15
r = sk.linear_inversion_bloch([930, 524, 769], 1000)
assert np.linalg.norm(r) > 1 and np.linalg.eigvalsh(sk.density_matrix(r))[0] < 0
assert abs(np.linalg.norm(sk.bloch_mle([930, 524, 769], 1000)) - 1) < 1e-9
```

---

## Chapter 7 — Fisher Information and the Cramér–Rao Bound

### Theory

**Score and information.** For a family of densities `p(x; θ)` the
*score* `u = ∂ ln p/∂θ` has mean zero (differentiate `∫p dx = 1` under the
integral), and its variance is the Fisher information (Fisher 1925)

    I(θ) = E[u²] = −E[∂² ln p/∂θ²].

Information adds over independent observations, `I_n = n I₁`, and it
transforms like a squared derivative under a change of parameter:
`I_η = I_θ (dθ/dη)²`. For a Bernoulli outcome with `P(1) = p(θ)` it is
`p′²/(p(1 − p))`.

**The bound.** Let `T` be any estimator with `E T = ψ(θ)`. Differentiating
`E T` under the integral gives `cov(T, u) = ψ′(θ)`, and the
Cauchy–Schwarz inequality gives

    var T ≥ ψ′(θ)² / I_n(θ),     and for an unbiased T:   var T ≥ 1/(n I₁(θ)),

the Cramér–Rao bound (Rao 1945; Cramér 1946). Equality needs
`u ∝ T − ψ(θ)`, which holds only when `T` is the natural statistic of an
exponential family. An estimator that attains the bound is *efficient*.
The maximum-likelihood estimator of
[§6](#chapter-6--point-estimation-and-maximum-likelihood) attains it
exactly when an efficient estimator exists (it then is that estimator, as
`k/N` is for `p`), and otherwise only as `n → ∞`. For a vector parameter, `Cov T ⪰ I⁻¹` in the matrix sense, and
the bound on one component is `[I⁻¹]₁₁ ≥ 1/I₁₁`: an unknown nuisance
parameter can only cost information, never add it.

**The qubit.** The running state has Bloch vector at `θ = π/3`, and a
`z`-basis shot gives "up" with probability `p = cos²(θ/2)`
([quantum-mechanics, Chapter 8](../quantum-mechanics/THEORY.md#chapter-8--spin-one-half)).
Then `p′ = −sin θ/2` and `p(1 − p) = sin²θ/4`, so

    I(θ) = 1   per shot, for every θ in (0, π).

Each shot is worth one unit of information about the angle, and
`δθ ≥ 1/√N`. With `N = 1000` this is 0.0316 rad.

**Delay and Doppler.** At complex baseband the echo is
`x_k = a s(t_k − τ) + n_k`, with circular noise of power `σ²`. For real
parameters the Fisher matrix of a Gaussian mean `μ(θ)` is
`(2/σ²) Re Σ ∂μ*/∂θ_i ∂μ/∂θ_j`. The amplitude decouples from the delay.
The unknown phase couples to it through the spectral centroid `f̄`, and
eliminating it (a Schur complement of the 3 × 3 matrix) leaves

    var τ̂ ≥ 1/(8π² β² SNR),     β² = ∫(f − f̄)²|S(f)|² df / ∫|S(f)|² df,

where `SNR = |a|²E/σ²` is the matched-filter output SNR of
[radar-engineering, Chapter 5](../radar-engineering/THEORY.md#chapter-5--the-matched-filter)
and `β` the rms bandwidth about `f̄`. Written as `σ_τ ≥ 1/(2πβ√(2 SNR))`,
it is the classical radar formula with `SNR = E/N₀` (Skolnik 2001). The
roles of time and frequency swap for Doppler: `var f̂ ≥ 1/(8π² T_rms² SNR)` with `T_rms` the rms
duration. For `N` equally spaced samples of a tone, `T_rms² = T²(N² − 1)/12`
and `SNR = N·SNR₁`, which gives the bound of Rife and Boorstyn (1974):

    var f̂ ≥ 3 / (2π² T² SNR₁ N(N² − 1)).

Accuracy is not resolution. The chirp resolves two targets
`c/(2B) = 150 m` apart, but it locates one to a few metres. Resolution is a
property of the waveform; accuracy improves as `1/√SNR`.

**Where intuition fails: infinite bandwidth, and the threshold.** The
spectrum of an ideal rectangular pulse is a `sinc`, and `∫f² sinc²(fτ) df`
diverges, so its `β` is infinite and its bound is zero. A real receiver is
band-limited. For the pulse sampled at `f_s` and interpolated by `sinc`, the
derivative energy sits in the two edges, and summing `−R″(m)` of the
interpolation kernel gives `β² ≈ f_s ln 2/(π²τ)`. The bound now improves
with the sample rate, through edges that carry almost none of the pulse's
energy. A linear FM chirp adds `B²/12` from its frequency sweep, which is
energy-bearing.

The second failure is that the bound is *local*. It is the curvature of the
log-likelihood at the true value. The maximum-likelihood estimate is a
*global* search over the whole delay window or Doppler band. When a noise
peak somewhere else beats the true peak, the error is of the order of the
search width, not of `1/√I`. Below a threshold SNR such outliers dominate,
and the mean-squared error leaves the bound by orders of magnitude (Rife
and Boorstyn 1974). Global bounds such as Ziv and Zakai's (1969) follow it
there; the Cramér–Rao bound does not.

**Phase estimation and the quantum limits.** Let each of `N` qubits pick up
a phase, `(|0⟩ + e^{iφ}|1⟩)/√2`, and measure it in a basis rotated so that
`p = (1 − sin φ)/2`. Each qubit gives `I = 1`. With `ν` repetitions,
`δφ ≥ 1/√(νN)`: the *standard quantum limit*, the `1/√N` of shot noise. A
GHZ state `(|0…0⟩ + e^{iNφ}|1…1⟩)/√2` accumulates the phase `N` times
faster. A parity measurement gives `p = (1 − sin Nφ)/2`, so `I = N²` per
repetition and `δφ ≥ 1/(N√ν)`: the *Heisenberg limit*. The quantum
Cramér–Rao bound (Helstrom 1976; Braunstein and Caves 1994) explains the
scaling. For a pure state and the generator `G = Σσ_z/2`, the quantum
Fisher information is `4 Var G`: `N` for the product state and `N²` for
GHZ. No measurement does better. The gain is local too. The GHZ phase is
only defined modulo `2π/N`, and the parity readout `(1 − sin Nφ)/2`
cannot tell `Nφ` from `π − Nφ`, so `φ` must already be known to within
`±π/(2N)`.

### Worked example

First the qubit. `BornAngleMLE` estimates `θ̂ = 2 arccos √(k/N)`. Its exact
distribution is a sum over the binomial, so no Monte Carlo is needed:

```text
--- 7.1 qubit polar angle from z-basis shots (theta = pi/3, N = 1000)
  Fisher information per shot: closed form 1, central difference 1.00000000
  [PASS] I(theta) per shot = 1 (numerical (dp/dθ)²/(p(1−p))): got 1, expected 1 (tol 1e-07)
  [PASS] BornAngleMLE.fisher(θ, N) = N
  CRB sd = 1/sqrt(N) = 0.03162 rad; exact sd of the MLE (sum over the binomial) = 0.03165 rad, bias = -2.9e-04 rad, MSE/CRB = 1.0016
  [PASS] exact MSE of θ̂ within 1% of the CRB 1/N
  [PASS] p̂ = k/N is efficient: Var = p(1−p)/N exactly: got 0.0001875, expected 0.0001875 (tol 1e-15)
```

The bias is `−0.0003` rad and the mean-squared error 0.16 % above `1/N`. The
estimator is efficient to the accuracy anyone would care about. Then the
two pulses of the running delay example, sampled at 4 MHz on a 255-point
grid. `rms_bandwidth` computes `β` from the FFT. A second method sums the
`sinc` kernel in the time domain. The global delay MLE (`time_delay_mle`:
correlate, take the peak on a ×4 grid, refine by Newton's method) is run on
2000 noisy echoes of unknown phase per cell, and its mean-squared error is
compared with `crb_time_delay`:

```text
--- 7.2 time delay: rectangular pulse vs LFM chirp (tau = 10 us, B = 1 MHz, fs = 4 MHz, 255-point grid)
  beta_rms: rectangular 167.59 kHz (sqrt(fs ln2/(pi^2 tau)) = 167.61 kHz); at fs = 8 MHz 237.03 kHz
  beta_rms: chirp 328.87 kHz; sqrt(beta_chirp^2 - beta_rect^2) = 282.97 kHz vs B/sqrt(12) = 288.68 kHz
  [PASS] rect β (FFT grid) = β of the sinc interpolant (time domain), relative: got 1, expected 1 (tol 1e-05)
  [PASS] chirp β (FFT grid) = β of the sinc interpolant (time domain), relative: got 1, expected 1 (tol 1e-05)
  [PASS] rect β within 0.1% of the edge formula sqrt(fs ln2/(π²τ))
  [PASS] rect β grows as sqrt(fs): ratio at 8 and 4 MHz within 0.1% of sqrt 2
  [PASS] chirp: β² − β_rect² within 3% of the FM term B²/12
  global delay MLE, 2000 trials per cell (seed 701), true delay 0.3 samples; CRB sd and MSE/CRB (3 s.e. of MSE/CRB = 0.095):
    SNR (dB)    rect: CRB sd    MSE/CRB     chirp: CRB sd    MSE/CRB
      13.18        147.3 ns      35.68            75.0 ns      39.04
      20.00         67.2 ns       3.20            34.2 ns       1.09
      30.00         21.2 ns       1.08            10.8 ns       1.02
  [PASS] 13.18 dB: both global MLEs have outliers, MSE > 10 × CRB
  [PASS] 20 dB: the rectangular pulse is still above its bound (MSE > 1.5 × CRB)
  [PASS] 20 dB: chirp MSE/CRB = 1 (3 s.e.): got 1.09, expected 1 (tol 0.095)
  [PASS] 30 dB: rect MSE/CRB = 1 (3 s.e.): got 1.08, expected 1 (tol 0.095)
  [PASS] 30 dB: chirp MSE/CRB = 1 (3 s.e.): got 1.02, expected 1 (tol 0.095)
  chirp at 20 dB: range accuracy c sigma_tau/2 = 5.13 m (range resolution c/2B = 150 m)
  [PASS] range sd = (c/2)/(2π β sqrt(2 SNR)): got 5.132935797, expected 5.132935797 (tol 1e-09)
```

The rectangular pulse's 167.6 kHz agrees with `√(f_s ln 2/(π²τ))` and grows
by `√2` at 8 MHz. The chirp's sweep adds 283 kHz in quadrature, 2 % short
of `B/√12` because its spectrum is not quite flat. At the detection SNR of
[§8](#chapter-8--hypothesis-testing-and-detection), 13.18 dB, both
estimators are below threshold, with mean-squared errors 36 and 39 times the
bound. The chirp reaches its bound by 20 dB. The rectangular pulse's
mean-squared error is still 3.2 times its bound there, and it comes within
10 % of the bound only by about 26 dB (Exercise 2): its edge information
needs high SNR. At 20 dB the
chirp locates the target to 5.13 m within a 150 m resolution cell.

Doppler is single-tone frequency estimation over the 32 pulses of a dwell
(PRF 1 kHz). `tone_frequency_mle` finds the periodogram peak and refines it.
The table runs 3000 trials per row, from below to above threshold:

```text
--- 7.3 Doppler: tone frequency from 32 pulses at PRF 1 kHz (f_d = 230 Hz), seed 702
    SNR/pulse  total SNR   CRB sd     rms error   MSE/CRB   errors > 1 bin (31.25 Hz)
     -20.0 dB    -4.9 dB   21.55 Hz    280.2 Hz     169.1    90.4 %
     -15.0 dB     0.1 dB   12.12 Hz    274.7 Hz     513.9    83.7 %
     -10.0 dB     5.1 dB    6.81 Hz    215.4 Hz     999.3    54.0 %
      -5.0 dB    10.1 dB    3.83 Hz     72.6 Hz     359.1     6.5 %
      -2.5 dB    12.6 dB    2.87 Hz      8.7 Hz       9.2     0.1 %
       0.0 dB    15.1 dB    2.15 Hz      2.2 Hz       1.0     0.0 %
       5.0 dB    20.1 dB    1.21 Hz      1.2 Hz       1.0     0.0 %
  a uniform guess over the PRF band has rms error PRF/sqrt(12) = 288.7 Hz
  [PASS] −20 dB/pulse: rms error within 5% of PRF/√12
  [PASS] Rife–Boorstyn CRB = 1/(8π² T_rms² N SNR), T_rms² = T²(N²−1)/12: got 4.642649544, expected 4.642649544 (tol 1e-12)
  [PASS] 0 dB/pulse: MSE/CRB = 1 (3 s.e.): got 1.05, expected 1 (tol 0.077)
  [PASS] 5 dB/pulse: MSE/CRB = 1 (3 s.e.): got 1, expected 1 (tol 0.077)
  [PASS] below threshold (≤ −10 dB/pulse): MSE > 100 × CRB, > 50% outliers
  [PASS] no outliers at 0 and 5 dB/pulse
  [PASS] ToneFrequencyMLE.fit on one noiseless record returns 230 Hz to 1e-9
```

Between −5 and 0 dB per pulse (10 and 15 dB in total), the outlier rate
falls from 6.5 % to zero, and `MSE/CRB` falls from 359 to 1.0. Below
threshold the rms error approaches `PRF/√12 = 288.7 Hz`, the error of a
uniform guess. Last, phase estimation with `N = 10` qubits and `ν = 100`
repetitions, again by exact sums:

```text
--- 7.4 phase estimation with N = 10 qubits, nu = 100 repetitions (exact binomial sums)
  product state: CRB 1/sqrt(N nu) = 0.03162 rad, MLE rms error 0.03164 rad
  GHZ state:     CRB 1/(N sqrt nu) = 0.01000 rad, MLE rms error 0.01008 rad; gain 3.139 (sqrt N = 3.162)
  [PASS] GHZ: Fisher information per repetition = N² (numerical): got 100, expected 100 (tol 1e-05)
  [PASS] product: Fisher information per qubit = 1 (numerical): got 1, expected 1 (tol 1e-07)
  [PASS] product MLE within 2% of its CRB
  [PASS] GHZ MLE within 2% of its CRB
  GHZ ambiguity: true phi = 0.2 (N phi = 2.0 > pi/2); the noiseless estimate is 0.1142 rad = (pi - N phi)/N
  [PASS] GHZ estimate folds to (π − Nφ)/N: got 0.1141592654, expected 0.1141592654 (tol 1e-12)
```

The GHZ state reaches its bound to 1 %, a gain of 3.14 against `√10 = 3.16`.
Outside `|Nφ| < π/2` it returns a confident wrong answer, 0.114 rad for a
true 0.2 rad, without any warning in the data.

### Exercises

1. Show that a shot along any axis in the `xz` plane carries exactly one
   unit of information about `θ`, and that a `y`-basis shot carries none.
2. How much more SNR does the rectangular pulse need to match the chirp's
   delay bound at 20 dB? Would its MLE attain that bound there?
3. What velocity accuracy does a dwell of 32 pulses at 0 dB per pulse give
   at `λ = 0.1 m`?
4. A 100-qubit GHZ state is worth how many repetitions of 100 independent
   qubits?
5. A CFAR estimates the noise power from 16 exponential reference cells
   ([§8](#chapter-8--hypothesis-testing-and-detection)). Find the Fisher
   information for the mean `μ`, the bound on the relative error, and an
   estimator that attains it.

<details><summary>Answers and hints</summary>

1. Along an axis at angle `α` in the `xz` plane, `p = (1 + cos(θ − α))/2`,
   and the same algebra as for `z` gives `I = 1`. Along `y`, `p = 1/2` for
   every `θ`, so `I = 0`. To learn `θ`, measure in the plane in which it
   turns.
2. `20 log₁₀(β_chirp/β_rect) = 5.86 dB`, so 25.86 dB. Nearly: a Monte
   Carlo run there gives `MSE/CRB = 1.09`. Between 20 dB (3.2) and 30 dB
   (1.08) the rectangular pulse crosses its threshold, so the 5.86 dB is
   only just enough.
3. `σ_f = 2.155 Hz`, so `σ_v = λσ_f/2 = 0.108 m/s`.
4. `N²/N = N = 100` repetitions, if decoherence acts on neither.
5. `ln p = −ln μ − x/μ`, so `I₁ = 1/μ²` and `δμ/μ ≥ 1/√16 = 0.25`. The
   sample mean is the natural statistic of the exponential family: it is
   efficient, with `Var x̄ = μ²/16` exactly.

```text
  --- exercise answers
  1. per-shot Fisher information about theta: x axis 1.000000, y axis 0.0
  [PASS] 1. any axis in the xz plane gives I = 1: got 1, expected 1 (tol 1e-07)
  2. rect pulse needs 20 log10(beta_chirp/beta_rect) = 5.86 dB more SNR: 25.86 dB
  [PASS] 2. SNR gap from the CRB ratio (dB): got 25.85572881, expected 25.85572881 (tol 1e-09)
     rect MLE at 25.86 dB, 3000 trials (seed 704): MSE/CRB = 1.09
  [PASS] 2. the rect MLE is nearly efficient there: 1 ≤ MSE/CRB < 1.2
  3. 32 pulses at 0 dB/pulse: sigma_f = 2.155 Hz, sigma_v = lambda sigma_f/2 = 0.1077 m/s
  [PASS] 3. σ_v from the Rife–Boorstyn bound: got 0.1077340422, expected 0.1077340422 (tol 1e-12)
  4. a 100-qubit GHZ state is worth 100 product-state repetitions of 100 qubits
  [PASS] 4. N²/N = N for N = 100: got 100, expected 100 (tol 0)
  5. noise power from 16 cells: CRB relative sd 1/sqrt(16) = 0.25; sd of the sample mean (Gamma(16, 1/16)) = 0.25
  [PASS] 5. the 16-cell mean attains the CRB μ²/n: got 0.0625, expected 0.0625 (tol 1e-15)
```
</details>

### Test sketch

```python
est = sk.BornAngleMLE()
assert est.fisher(np.pi / 3, 1000) == 1000
assert abs(est.fit((750, 1000)) - np.pi / 3) < 1e-12
rect, chirp = sk.rect_pulse(10e-6, 4e6), sk.lfm_chirp(1e6, 10e-6, 4e6)
b_r, b_c = sk.rms_bandwidth(rect, 4e6, 255), sk.rms_bandwidth(chirp, 4e6, 255)
assert abs(b_r / np.sqrt(4e6 * np.log(2) / (np.pi**2 * 10e-6)) - 1) < 1e-3
assert abs(np.sqrt(b_c**2 - b_r**2) / (1e6 / np.sqrt(12)) - 1) < 0.03
assert abs(sk.crb_time_delay(b_c, 100.0) - 1 / (8 * np.pi**2 * b_c**2 * 100)) < 1e-30
assert abs(sk.crb_frequency(32, 1.0, 1e-3) - 4.642649544) < 1e-8
tone = np.exp(2j * np.pi * 230.0 * np.arange(32) * 1e-3)
assert abs(sk.tone_frequency_mle(tone[None, :], 1e-3)[0] - 230.0) < 1e-9
s_pad = np.zeros(255, complex); s_pad[:40] = chirp
assert abs(sk.time_delay_mle(s_pad[None, :], s_pad, 4e6)[0]) < 1e-12
assert sk.phase_fisher(10, "ghz") == 100 and sk.phase_fisher(10, "product") == 10
```

---

## Chapter 8 — Hypothesis Testing and Detection

### Theory

**Tests, size and power.** A test decides between a null hypothesis `H₀`
(noise only; local realism) and an alternative `H₁` (a target; quantum
correlations) by a rule `φ(x) ∈ {0, 1}`. Its *size*
`α = P₀(φ = 1)` is the radar's false-alarm probability `P_fa`, and its
*power* `P₁(φ = 1)` is the detection probability `P_d`. The two error types
trade against each other. The *receiver operating characteristic* (ROC) is
the curve of `P_d` against `P_fa` as the threshold moves.

**The Neyman–Pearson lemma.** For simple hypotheses with densities `p₀` and
`p₁`, the likelihood-ratio test `Λ(x) = p₁(x)/p₀(x) > η`, with `η` set so
that its size is `α`, is the most powerful test of size `α` (Neyman and
Pearson 1933). The proof takes one line. For any test `φ` of size at most
`α`, the integrand of `∫(φ_NP − φ)(p₁ − ηp₀) dx` is non-negative
everywhere, so `P_d(φ_NP) − P_d(φ) ≥ η(α − α_φ) ≥ 0`. Any increasing
function of `Λ` gives the same test, which is why detectors threshold a
sufficient statistic rather than `Λ` itself. For discrete data, `Λ` jumps,
and an exact size `α` needs a randomized decision at the boundary.

**Radar detection.** The running receiver sees `z = A e^{iϑ} + n`, with
unit noise power and an unknown, uniform phase `ϑ`. Averaging the density
over `ϑ` gives `Λ = e^{−SNR} I₀(2√SNR |z|)`, increasing in `|z|`
([radar-engineering, Chapter 4](../radar-engineering/THEORY.md#chapter-4--noise-and-detection)).
The best test thresholds the power `|z|²`, which is Exponential(1) under
`H₀`
([§2](#chapter-2--the-distributions-of-counting-and-noise)):

    T = −ln P_fa = 13.8155 for P_fa = 10⁻⁶,      P_d = Q₁(√(2 SNR), √(2T)),

with `Q₁` the Marcum Q function. The threshold does not depend on the SNR.
The test is therefore *uniformly* most powerful over all SNRs, which is why
a radar can set it before it knows what is out there. A Swerling 1 target
([radar-engineering, Chapter 3](../radar-engineering/THEORY.md#chapter-3--targets-and-radar-cross-section))
makes `|z|²` exponential with mean `1 + SNR`, and `P_d = P_fa^{1/(1+SNR)}`.

**p-values, ROC area and base rates.** The *p-value* of an observed
statistic `t` is `P₀(T ≥ t)`. Under `H₀` it is uniform on `(0, 1)` for a
continuous statistic, and "reject when `p ≤ α`" is the size-`α` test. It is
not the probability that `H₀` is true. With a prior probability `π` of a
target in a cell, Bayes' rule
([§10](#chapter-10--bayesian-inference)) gives

    P(target | alarm) = P_d π / (P_d π + P_fa (1 − π)).

The area under the ROC curve equals `P(X₁ > X₀)` for independent draws
under the two hypotheses (the Mann–Whitney statistic). For the square-law
detector both cases have closed forms, `1 − ½e^{−SNR/2}` for a steady
target and `(1 + SNR)/(2 + SNR)` for Swerling 1.

**Composite hypotheses: the GLRT and CFAR.** When `H₀` leaves a parameter
free, such as the noise power `σ²`, there is in general no uniformly most
powerful test. The generalized likelihood ratio (GLR) replaces each
unknown by its maximum-likelihood estimate under each hypothesis. Take a
cell under test `x` and `N` reference cells `y_i`, all exponential, with
`x` having mean `σ²(1 + S)`. The GLR is `(1 + r)^{N+1}/r` with
`r = x/Σy_i`, increasing for `x > Σy_i/N`. The GLRT is therefore exactly
cell-averaging CFAR, `x > α Σy_i/N`, with
`α = N(P_fa^{−1/N} − 1) = 21.94` for `N = 16`
([radar-engineering, Chapter 9](../radar-engineering/THEORY.md#chapter-9--cfar-detection-and-clutter)).
The statistic is scale-invariant, so its size does not depend on `σ²`.
Wilks's theorem ([§9](#chapter-9--confidence-intervals-and-resampling))
gives the GLR's large-sample `χ²` law when no such exact result exists.

**The significance of a Bell violation.** Local realism bounds the CHSH
combination by `|S| ≤ 2`, and the singlet reaches `2√2`
([quantum-mechanics, Chapter 12](../quantum-mechanics/THEORY.md#chapter-12--identical-particles-entanglement-and-bells-theorem)).
`H₀` is composite: it contains every local model. The naive analysis
estimates the four correlations, propagates `Var Ê = (1 − E²)/n_ij`, and
quotes `z = (Ŝ − 2)/SE`. That analysis assumes independent, identically
distributed trials, and it trusts the Gaussian tail at five standard
deviations, where [§3](#chapter-3--limit-theorems) showed the central limit
theorem is weakest. A local model may use the history of earlier settings
and outcomes. The robust analysis draws the setting pair afresh and at
random on every trial and scores `X_k = 4c_{ij}A_kB_k`, with
`c = (+1, −1, +1, +1)`. Under any local model, memory included,
`E[X_k | past] ≤ 2`, and `X_k ∈ [−4, 4]`. The Azuma–Hoeffding inequality
(Hoeffding 1963) then bounds the p-value with no distributional assumption:

    P(X̄ ≥ 2 + t) ≤ exp(−n t²/32).

Loophole-free experiments analyse their data in this spirit (Hensen et al.
2015).

**Where intuition fails: looking elsewhere.** A threshold chosen for one
test is applied to many. The most significant of `m` independent tests has
global p-value `1 − (1 − p)^m ≤ m p` (Bonferroni). Radar engineers have
always faced this. They specify `P_fa` per cell, but what the operator sees
is the false-alarm *rate*, `P_fa` times the cells tested per second. A
particle physicist who quotes a "local" significance after scanning a mass
range must apply the same trials factor (Gross and Vitells 2010).

### Worked example

The threshold, the Marcum Q function (checked against a quadrature of the
Rice density), the SNR required for `P_d = 0.9` (solved with `marcum_q`,
and compared with `albersheim_snr_db`), and Monte Carlo detection of steady
and Swerling 1 targets with `SquareLawDetector`:

```text
--- 8.1 square-law detection in unit-power complex noise, P_fa = 1e-6
  threshold T = ln(1e6) = 13.8155 (noise power 1)
  [PASS] P_fa = exp(−T): got 1e-06, expected 1e-06 (tol 1e-20)
  [PASS] Marcum Q₁(3, 4) = ∫ Rice pdf above the threshold: got 0.1965121894, expected 0.1965121894 (tol 1e-10)
  P_d = 0.9 needs SNR = 13.183 dB (Marcum); Albersheim 13.115 dB
  [PASS] P_d = Q₁(√(2 SNR), √(2T)) = 0.9 at that SNR: got 0.9, expected 0.9 (tol 1e-10)
  [PASS] required SNR = radar course's required_snr_db(0.9, 1e-6) = 13.183 dB: got 13.18349006, expected 13.183 (tol 0.001)
  [PASS] Albersheim within its stated 0.2 dB
  Monte Carlo, 20000 trials at 13.18 dB (seed 801): steady P_d = 0.9001; Swerling 1 P_d = 0.5348 (closed form P_fa^(1/(1+SNR)) = 0.5308)
  [PASS] steady target: Monte Carlo P_d = 0.9 (3 s.e.): got 0.9001, expected 0.9 (tol 0.0064)
  [PASS] Swerling 1: Monte Carlo P_d = P_fa^(1/(1+SNR)) (3 s.e.): got 0.5348, expected 0.5308 (tol 0.011)
  Swerling 1 needs 21.14 dB for P_d = 0.9: fluctuation loss 7.96 dB
  [PASS] Swerling 1 at that SNR: Marcum P_d averaged over the exponential SNR = 0.9: got 0.9, expected 0.9 (tol 1e-08)
```

The required SNR is 13.183 dB, as in the radar course, and Albersheim's fit
is 0.07 dB low. At that SNR a fluctuating target is found only 53 % of the
time. Reaching 0.9 against Swerling 1 needs 21.14 dB, a fluctuation loss of
7.96 dB. The ROC area at 13.18 dB:

```text
--- 8.2 area under the ROC curve at SNR = 13.18 dB
  steady:     AUC = 1 - exp(-SNR/2)/2 = 0.999985   P_d at 1e-6 = 0.9000
  Swerling 1: AUC = (1+SNR)/(2+SNR)   = 0.9562     P_d at 1e-6 = 0.5308
  Mann-Whitney P(X1 > X0), 200000 pairs (seed 802): steady 0.99999, Swerling 1 0.9553
  [PASS] steady AUC: ∫ P_d dP_fa (quadrature) = closed form: got 0.9999848875, expected 0.9999848875 (tol 1e-09)
  [PASS] Swerling 1 AUC: Mann–Whitney (3 s.e.): got 0.9553, expected 0.9562 (tol 0.0014)
  [PASS] steady AUC: Mann–Whitney (3 s.e.): got 0.999985, expected 0.999985 (tol 2.7e-05)
```

Both areas are close to 1, and an AUC of 0.956 sounds excellent. But the
area weights every `P_fa` in `(0, 1)` equally, so it is decided by
false-alarm probabilities that no radar uses. At `P_fa = 10⁻⁶` the two targets differ by `P_d = 0.90` against
0.53. The base rate makes a related point:

```text
--- 8.3 P(target | alarm) with P_d = 0.9, P_fa = 1e-6 and a prior of 1e-06 per cell: 0.4737
  [PASS] Bayes: 0.9/(0.9 + (1 − π)) with π = P_fa: got 0.4736844598, expected 0.4736844598 (tol 1e-12)
```

If targets are as rare per cell as false alarms, fewer than half of the
alarms are targets, even with a detector of `P_d = 0.9`. Then the
GLRT for unknown noise power. `CACFAR`'s false-alarm rate is checked
directly at `10⁻³`, on cells whose noise power ranges over 40 dB, and at
`10⁻⁶` by conditional Monte Carlo
([§4](#chapter-4--monte-carlo-and-sampling)):

```text
--- 8.4 CA-CFAR, N = 16 reference cells (the GLRT for unknown noise power)
  alpha(1e-6) = 16 (P_fa^(-1/16) - 1) = 21.9420  (known noise: ln 1e6 = 13.8155)
  [PASS] (1 + α/N)^(−N) = 1e-6: got 1e-06, expected 1e-06 (tol 1e-18)
  direct Monte Carlo, 200000 cells with noise power spread over 40 dB (seed 803): P_fa = 0.00097 (design 1e-3)
  conditional Monte Carlo E[exp(-alpha Z/N)], 1e5 gamma draws: P_fa = 1.054e-06 (design 1e-6)
  [PASS] CA-CFAR P_fa = 1e-3 whatever the noise power (3 s.e.): got 0.000975, expected 0.001 (tol 0.00021)
  [PASS] conditional MC P_fa = 1e-6 (3 s.e.): got 1.054e-06, expected 1e-06 (tol 2.3e-07)
  Swerling 1, P_d = 0.9: CA-CFAR needs 23.15 dB, known noise 21.14 dB: CFAR loss 2.01 dB
  [PASS] CA-CFAR P_d = (1 + α/(N(1+S)))^(−N) = 0.9 at that SNR: got 0.9, expected 0.9 (tol 1e-12)
```

Not knowing the noise level costs 2.01 dB for a Swerling 1 target at
`P_d = 0.9`. Last, the Bell test, with a singlet of visibility `V = 0.9`
(`S = 2√2V = 2.546`) and 1000 trials, analysed both ways with `CHSHTest`,
and the look-elsewhere factor of a range–Doppler map:

```text
--- 8.5 CHSH test: singlet with visibility V = 0.9, 1000 trials, settings drawn at random (seed 804)
  S_hat = 2.481 +- 0.099 (2 sqrt2 V = 2.546); naive z = 4.86, Gaussian p = 5.8e-07
  memory-robust statistic X_bar = 2.472; Hoeffding p <= 9.5e-04; threshold at p = 1e-3: 2.470, at 5 sigma (2.87e-7): 2.694
  2000 repeated experiments: mean S_hat = 2.545, sd = 0.0981 (sqrt(16 (1 - V^2/2)/n) = 0.0976)
  [PASS] mean Ŝ = 2√2 V (3 s.e.): got 2.545, expected 2.546 (tol 0.0065)
  [PASS] sd of Ŝ = √(16(1 − V²/2)/n) (3 s.e. of an sd, plus 1% for random n_ij): got 0.09808, expected 0.09757 (tol 0.0056)
  [PASS] same data: the Hoeffding p-value is over 1000 times the Gaussian one
  [PASS] decide(p_fa = 1e-3) rejects local realism; decide(p_fa = 2.87e-7) does not
  local strategy A = B = +1 (S = 2): exact P(X_bar > 2.470) = 5.6e-06 <= 1e-3
  [PASS] Hoeffding threshold is valid for a local model at the bound (exact binomial)
--- 8.6 look-elsewhere: a 32 Doppler x 1000 range-cell map (32000 tests)
  P(at least one false alarm per dwell) at P_fa = 1e-6: 0.0315
  a local 5-sigma excess (p = 2.867e-07) has global p = 0.0091 = 2.36 sigma
  [PASS] 1 − (1 − p)^m vs Poisson 1 − e^(−mp) (to O(p)): got 0.03149343342, expected 0.03149341792 (tol 1e-06)
  [PASS] Bonferroni m·p bounds the global p from above
```

The run gives `Ŝ = 2.481 ± 0.099`. The naive analysis calls this
4.86 standard deviations, `p = 5.8 × 10⁻⁷`. The memory-robust test, on the
same trials, can claim only `p ≤ 9.5 × 10⁻⁴`, three orders of magnitude
weaker, and it would need `X̄ > 2.694` for a five-sigma claim. For any one
local model the bound is conservative: the deterministic strategy
`A = B = +1`, which sits exactly at `S = 2`, crosses the `10⁻³` threshold
with probability only `5.6 × 10⁻⁶`. But the bound holds for every local
model at once, memory included, and the naive p-value is a guarantee for
none of them. The 2000 repeated
experiments confirm the naive standard error, 0.0976. That error is right;
the Gaussian tail and the independence assumption are what fail. A 32 × 1000
range–Doppler map at `P_fa = 10⁻⁶` raises a false alarm in 3.15 % of
dwells. A "five-sigma" cell found by scanning it is a 2.36-sigma result.

### Exercises

1. Derive the GLR for a cell under test and `N` reference cells, all
   exponential, with unknown noise power and unknown `S ≥ 0`. Show that the
   GLRT is CA-CFAR.
2. If the target's phase were known, the optimal test would threshold
   `Re(z e^{−iϑ})`. What SNR gives `P_d = 0.9` at `P_fa = 10⁻⁶`, and what
   does not knowing the phase cost?
3. How many trials does the Hoeffding test need to reach
   `p ≤ 2.87 × 10⁻⁷` (five sigma) if `S = 2√2 × 0.9` exactly?
4. Repeat the base-rate calculation with a prior of `10⁻⁵` per cell.
5. What `P_fa` per cell keeps the chance of any false alarm in a
   32,000-cell dwell at 1 %? How much does the threshold rise?

<details><summary>Answers and hints</summary>

1. Under `H₀`, `σ̂² = (x + Z)/(N + 1)` with `Z = Σy_i`. Under `H₁`,
   `σ̂² = Z/N` and `σ̂²(1 + Ŝ) = x` when `x > Z/N`. The ratio of maximized
   likelihoods is a constant times `(1 + r)^{N+1}/r` with `r = x/Z`. Its
   logarithmic derivative `(N + 1)/(1 + r) − 1/r` is positive exactly when
   `Nr > 1`, so the GLRT thresholds `r`.
2. `Re(z e^{−iϑ}) ~ N(A, ½)`, so `d = √(2 SNR)` must equal
   `Q⁻¹(10⁻⁶) + Q⁻¹(0.1) = 6.035`: SNR = 12.60 dB. The unknown phase costs
   0.58 dB.
3. `n ≥ 32 ln(1/p)/(S − 2)² = 1620` trials. The naive analysis would claim
   five sigma after about 800.
4. `P(target | alarm) = 0.9000`. The answer depends on the prior as much
   as on the detector.
5. `P_fa = 1 − 0.99^{1/32000} = 3.141 × 10⁻⁷`. The threshold rises from
   13.82 to 14.97, by 0.35 dB.

```text
  --- exercise answers
  2. known phase: d = Q^-1(1e-6) + Q^-1(0.1) = 6.0350, SNR = d^2/2 = 12.60 dB; unknown phase costs 0.58 dB
  [PASS] 2. P_d of the coherent test at that SNR: got 0.9, expected 0.9 (tol 1e-12)
  3. trials for a Hoeffding p <= 2.87e-7 at S = 2.546: n >= 1620
  [PASS] 3. exp(−n t²/32) crosses 2.87e-7 between n − 1 and n
     the naive z = (S - 2)/sqrt(16 (1 - V^2/2)/n) reaches 5 at n = 800
  [PASS] 3. naive z crosses 5 between n − 1 and n
  4. prior 1e-5 per cell: P(target | alarm) = 0.9000
  [PASS] 4. Bayes: got 0.9000009, expected 0.9000009 (tol 1e-12)
  5. P(any false alarm per dwell) = 0.01 over 32000 cells: P_fa = 3.141e-07, threshold 14.97 (+0.35 dB over ln 1e6)
  [PASS] 5. look-elsewhere inverted: got 0.01, expected 0.01 (tol 1e-12)
```
</details>

### Test sketch

```python
t = sk.SquareLawDetector().threshold(1e-6)
assert abs(t - np.log(1e6)) < 1e-12
s = sk.required_snr_db(0.9, 1e-6)
assert abs(s - 13.183) < 1e-3 and abs(sk.albersheim_snr_db(0.9, 1e-6) - s) < 0.2
assert abs(sk.marcum_q(np.sqrt(2 * 10 ** (s / 10)), np.sqrt(2 * t)) - 0.9) < 1e-10
assert abs(sk.ca_cfar_alpha(16, 1e-6) - 21.942) < 1e-3
cfar = sk.CACFAR(16)
assert cfar.decide((30.0, np.ones(16)), 1e-6) and not cfar.decide((20.0, np.ones(16)), 1e-6)
rng = np.random.default_rng(5)
y = rng.exponential(1.0, (100_000, 17)) * 10 ** rng.uniform(-2, 2, (100_000, 1))
pfa = np.mean(cfar.statistic((y[:, 0], y[:, 1:])) > cfar.threshold(1e-2))
assert abs(pfa - 1e-2) < 3 * np.sqrt(1e-2 / 100_000)
chsh = sk.CHSHTest(1000)
assert abs(chsh.threshold(1e-3) - (2 + np.sqrt(32 * np.log(1e3) / 1000))) < 1e-12
assert chsh.statistic((np.array([0, 1, 2, 3]), np.array([1.0, -1.0, 1.0, 1.0]))) == 4.0
assert abs(sk.look_elsewhere(1e-6, 32000) - 0.0314934) < 1e-6
```

---

## Chapter 9 — Confidence Intervals and Resampling

### Theory

**Coverage.** A confidence interval `C(X)` at level `1 − α` is a random
interval with

    P_θ(θ ∈ C(X)) ≥ 1 − α     for every θ

(Neyman 1937). The interval is random and `θ` is fixed. A statement about
the probability of `θ` given the data is a credible interval
([§10](#chapter-10--bayesian-inference)). Coverage is a property of the
*method*, a function of the unknown `θ`, and it can be computed exactly
whenever the data's distribution can be summed or integrated.

**Pivots.** A pivot is a function of data and parameter whose distribution
is known whatever the parameter. For Gaussian data it is
`(x̄ − μ)/(σ/√n)`, or Student's `t` when `σ` is estimated. For the
exponential noise power of the running radar, `2Σx_i/μ` is `χ²` with `2n`
degrees of freedom
([§2](#chapter-2--the-distributions-of-counting-and-noise)). Hence an exact
interval:

    μ ∈ [2n x̄/χ²_{2n}(1 − α/2),  2n x̄/χ²_{2n}(α/2)].

A CA-CFAR's 16 reference cells
([§8](#chapter-8--hypothesis-testing-and-detection)) pin the noise level
only to `x̄ × [0.647, 1.750]`, from −1.89 dB to +2.43 dB. That spread is the
CFAR loss seen from the estimation side.

**Proportions.** A spin-up fraction, or a `P_d` estimated by Monte Carlo,
is a binomial `k` out of `n`. Three intervals are in use:

- *Wald*: `p̂ ± z√(p̂(1 − p̂)/n)`. It inverts the Gaussian test with the
  variance evaluated at `p̂`.
- *Wilson* (1927): it inverts the score test `|p̂ − p| ≤ z√(p(1 − p)/n)`
  with the variance at the hypothesized `p`. Solving the quadratic gives
  the centre `(p̂ + z²/2n)/(1 + z²/n)`, pulled towards ½.
- *Clopper–Pearson* (1934): it inverts the exact binomial tails. Its ends
  are Beta quantiles, `B(α/2; k, n − k + 1)` and `B(1 − α/2; k + 1, n − k)`,
  and its coverage is at least `1 − α` for every `p`.

The exact coverage is a finite sum,
`C(p) = Σ_k b(k; n, p) 1[p ∈ C(k)]`, so no Monte Carlo is needed. Because
`k` is discrete, `C(p)` is a sawtooth in both `p` and `n` (Brown, Cai and
DasGupta 2001). For `k = 0` the Wald interval is `[0, 0]`. Clopper–Pearson
gives the upper end `1 − (α/2)^{1/n} ≈ ln(2/α)/n = 3.69/n`. The one-sided
95 % version gives `3/n`, the "rule of three".

**Profile likelihood.** Let a parameter of interest `ψ` come with a
nuisance `λ`. The profile log-likelihood `ℓ_p(ψ) = max_λ ℓ(ψ, λ)` is treated
as a likelihood for `ψ` alone. By Wilks's theorem (Wilks 1938),
`2[ℓ_p(ψ̂) − ℓ_p(ψ)]` tends to `χ²₁` when `ψ` is the true value, so

    C = {ψ : 2[ℓ_p(ψ̂) − ℓ_p(ψ)] ≤ χ²₁(1 − α) = 3.841}.

Unlike the Wald interval `ψ̂ ± z·se`, it follows the likelihood's
asymmetry, does not change under reparametrization, and respects
boundaries. The running photon counter makes the case. Signal photons
`s` (mean 4.0 per window) arrive over dark counts `b`, so
`n_on ~ Poisson(s + b)`, and a shuttered measurement five windows long gives
`n_off ~ Poisson(5b)`. For fixed `s`, `∂ℓ/∂b = 0` is a quadratic in `b`, so
the profile is in closed form (Rolke, López and Conrad 2005). At the
boundary `s = 0`, Wilks's `χ²₁` becomes the mixture `½χ²₀ + ½χ²₁`
(Chernoff 1954).

**The bootstrap.** Efron's (1979) bootstrap estimates the sampling
distribution of a statistic `θ̂ = t(F̂_n)` by resampling `n` points with
replacement from the data. This replaces the unknown `F` by the empirical
distribution of [§5](#chapter-5--descriptive-statistics-order-statistics-and-the-empirical-distribution).
The *percentile interval* is the `α/2` and `1 − α/2` quantiles of the
resampled `θ̂*`. It is right to first order for smooth statistics. The
bias-corrected (BCa) and bootstrap-`t` intervals are right to second order
(Efron and Tibshirani 1993).

**Where intuition fails.** Three ways. First, the Wald interval's
coverage is not monotone in `n`: one more shot can lose almost fifteen
points of coverage. Second, the bootstrap fails for the sample maximum.
Resampling reproduces the observed maximum with probability
`1 − (1 − 1/n)^n`, which tends to `1 − 1/e = 0.632`. That atom has no counterpart in the true
sampling distribution, whose limit is continuous (Bickel and Freedman
1981). The percentile interval for the end point `θ` of a uniform
distribution lies entirely below the sample maximum, which lies below `θ`,
so its coverage is exactly zero. Third, for small skewed samples, such as
16 exponential cells, the percentile interval is too short on the long
side.

### Worked example

The pivot for the noise power of 16 reference cells, with its exact
factors checked two ways. Then the coverage of three intervals over 1000
seeded data sets: the pivot (`ExponentialMeanInterval`), Wald, and a
percentile bootstrap with 1000 resamples (`BootstrapInterval`):

```text
--- 9.1 exact pivot: noise power from 16 exponential reference cells, 2 n xbar / mu ~ chi2(32)
  95% interval = xbar x [0.6467, 1.7495] = xbar -1.89 dB to +2.43 dB
  [PASS] lower factor: P(χ²₃₂ > 32/f_lo) = 0.025: got 0.025, expected 0.025 (tol 1e-12)
  [PASS] upper factor via the gamma law of x̄: P(x̄ < 1/f_hi) = 0.025: got 0.025, expected 0.025 (tol 1e-12)
  coverage over 1000 data sets (seed 901; s.e. 0.0069): pivot 0.954, Wald xbar(1 +- 1.96/4) 0.925, percentile bootstrap (1000 resamples) 0.909
  bootstrap misses: mu below the interval 0.013, above it 0.078
  [PASS] pivot coverage = 0.95 (3 s.e.): got 0.954, expected 0.95 (tol 0.021)
  [PASS] percentile bootstrap undercovers: coverage < 0.95 − 3 s.e.
  [PASS] bootstrap misses mostly on the high side (skewed data)
```

The pivot covers 95.4 %, within one standard error of 0.95. Wald covers
92.5 % and the bootstrap only 90.9 %. The bootstrap misses on the high
side six times as often as on the low side. A skewed sample is short of
the large values that would stretch the resampled means upwards. Then the
spin-up fraction along `x` of the running qubit, `p_x = 0.9330`, with
`WaldInterval`, `WilsonInterval` and `ClopperPearsonInterval`, and their
exact coverage from `binomial_coverage`:

```text
--- 9.2 binomial intervals for the spin-up fraction along x, p_x = 0.9330127
  k = 940 of 1000 (seed 902), Wald             [0.9253, 0.9547]
  k = 940 of 1000 (seed 902), Wilson           [0.9235, 0.9531]
  k = 940 of 1000 (seed 902), Clopper-Pearson  [0.9234, 0.9539]
  [PASS] Wilson ends solve |k/n − p| = z √(p(1−p)/n) (score-test inversion)
  [PASS] Clopper–Pearson upper end: P(Bin(n, p_hi) ≤ k) = 0.025: got 0.025, expected 0.025 (tol 1e-10)
  [PASS] Clopper–Pearson lower end: P(Bin(n, p_lo) ≥ k) = 0.025: got 0.025, expected 0.025 (tol 1e-10)
  exact coverage at p_x:      n     Wald    Wilson   Clopper-Pearson
                             20   0.7486   0.9589   0.9911
                             43   0.9422   0.9768   0.9768
                             44   0.7950   0.9740   0.9918
                             50   0.8512   0.9520   0.9826
                           1000   0.9438   0.9505   0.9572
  n = 44, k = 43 (probability 0.149): Wald [0.93324, 1.02131] just misses p_x = 0.93301
  [PASS] k = 43 of 44 is excluded by Wald and holds the lost coverage (> 0.14)
  n = 50, minimum coverage over p in [0.001, 0.999]: Wald 0.0488, Wilson 0.8605, Clopper-Pearson 0.9527
  [PASS] coverage by a second method (loop over k), Wald n = 20: got 0.7485669978, expected 0.7485669978 (tol 1e-14)
  [PASS] Wald: one more shot (43 → 44) drops its coverage by more than 10 points
  [PASS] Clopper–Pearson never below 0.95 (n = 50, 999 values of p)
  [PASS] n = 1000: all three within 1 point of 0.95
```

At `n = 1000` the three intervals differ in the third decimal and all
cover within a point of 0.95. At `n = 44` Wald covers 79.5 %, against
94.2 % at `n = 43`. The likely outcome `k = 43` (probability 0.149) now
has an interval whose lower end, 0.93324, lies just above
`p_x = 0.93301`. Over the grid `p = 0.001, 0.002, …, 0.999` at `n = 50`,
Wald's coverage falls to 4.9 % (and it tends to 0 as `p → 0`), Wilson's to
86.1 % (it dips lower between grid points near the edges), and
Clopper–Pearson never falls below 95 %. The edge of the sample
space is also where a false-alarm rate is verified:

```text
--- 9.3 no false alarm in 1000000 noise cells: Wald [0, 0], Wilson upper 3.841e-06, Clopper-Pearson upper 3.689e-06
  [PASS] Clopper–Pearson upper for k = 0 is 1 − 0.025^(1/n): got 3.68887265e-06, expected 3.68887265e-06 (tol 1e-16)
  [PASS] ... ≈ ln(40)/n (to O(1/n)): got 3.68887, expected 3.68888 (tol 2e-05)
```

A million alarm-free cells do not show `P_fa ≤ 10⁻⁶`. The 95 % upper limit
is `3.69 × 10⁻⁶`. Then the photon counter, with `OnOffProfileInterval`.
Its coverage is summed exactly over all `(n_on, n_off)` below 80:

```text
--- 9.4 signal photons s over dark counts b: n_on ~ Poisson(s + b), n_off ~ Poisson(5 b); s = 4, b = 1
  data (seed 903): n_on = 6, n_off = 6; s_hat = 4.8; profile [0.977, 11.015]; Wald [-0.096, 9.696]
  [PASS] profile end: 2(ℓ_p(ŝ) − ℓ_p(s_hi)) = χ²₁(0.95): got 3.841458821, expected 3.841458821 (tol 1e-09)
  [PASS] b̂(s) solves ∂ℓ/∂b = 0: got 6, expected 6 (tol 1e-12)
  exact coverage (sum over n_on, n_off < 80):   s     profile   Wald
                                              1.0    0.9781    0.8613
                                              4.0    0.9413    0.9072
                                             10.0    0.9451    0.9307
  [PASS] grid holds all but 1e-12 of the probability
  [PASS] profile within 1.5 points of 0.95 for s = 4 and 10
  [PASS] Wald undercovers by more than 2 points at s = 1 and 4
```

On this draw the Wald interval reaches below zero, where no rate can be.
The profile interval is asymmetric, `4.8` minus 3.8 plus 6.2. Its coverage
stays within 1.5 points of 0.95 for `s = 4` and 10. For a weak signal,
`s = 1`, it over-covers (97.8 %), while Wald falls to 86.1 %. Last, the
bootstrap's failure for a maximum:

```text
--- 9.5 bootstrap of the maximum of 50 Uniform(0, theta) draws (seed 904)
  P(bootstrap max = sample max): 0.6386 over 20000 resamples; 1 - (1 - 1/n)^n = 0.6358
  [PASS] bootstrap atom at the sample maximum (3 s.e.): got 0.6386, expected 0.6358 (tol 0.01)
  coverage of theta = 1 over 2000 data sets: percentile bootstrap 0.000; pivot [M/0.975^(1/n), M/0.025^(1/n)] 0.946
  [PASS] percentile bootstrap interval never contains θ (both ends ≤ the sample max < θ)
  [PASS] pivot coverage = 0.95 (3 s.e.): got 0.946, expected 0.95 (tol 0.015)
```

The bootstrap reproduces the sample maximum in 63.9 % of resamples,
against 63.6 % predicted. Its percentile interval for `θ` never covers
the truth. The exact pivot, `max/θ ~ Beta(n, 1)`, covers 94.6 %.

### Exercises

1. How many noise cells, all free of false alarms, show at 95 %
   confidence (one-sided) that `P_fa < 10⁻⁶`?
2. Derive the Wilson interval by solving `|p̂ − p| = z√(p(1 − p)/n)` for
   `p`, and show that its centre lies between `p̂` and ½.
3. How many CFAR reference cells bring the upper 95 % factor of the
   noise-power pivot within +1 dB?
4. Show that `P(max* = max) = 1 − (1 − 1/n)^n` for a bootstrap resample of
   `n` distinct values, and find its limit.
5. At the boundary `s = 0`, `2Δℓ` follows `½χ²₀ + ½χ²₁`. Where should the
   95 % cut be?

<details><summary>Answers and hints</summary>

1. Solve `(1 − 10⁻⁶)^n ≤ 0.05`: `n = 2,995,731`, the rule of three's
   `3 × 10⁶`.
2. Squaring gives `(1 + z²/n)p² − (2p̂ + z²/n)p + p̂² = 0`. The centre
   `(p̂ + z²/2n)/(1 + z²/n)` is a weighted mean of `p̂` and ½, with weights
   `n` and `z²`.
3. `N = 82`. The lower factor is then −0.89 dB. The spread in dB
   shrinks as `1/√N`: 2.3 times narrower for five times the cells.
4. The maximum is missed only if all `n` draws avoid it, with probability
   `(1 − 1/n)^n → 1/e`. The limit is `1 − 1/e = 0.6321`.
5. Half the probability sits at zero, so `P(2Δℓ > c) = ½P(χ²₁ > c) = 0.05`
   gives `c = χ²₁(0.90) = 2.706`.

```text
  --- exercise answers
  1. alarm-free cells to show P_fa < 1e-6 at 95% (one-sided): 2995731 (rule of three: 3/1e-6)
  [PASS] 1. (1 − 1e-6)^n ≤ 0.05 first at that n
  3. reference cells for an upper 95% factor within +1 dB: N = 82; lower factor then -0.89 dB
  [PASS] 3. N − 1 cells are not enough
  4. P(bootstrap max = max) -> 1 - 1/e = 0.6321; at n = 50 it is 0.6358
  [PASS] 4. limit of 1 − (1 − 1/n)^n at n = 10⁶: got 0.6321207428, expected 0.6321205588 (tol 1e-06)
  5. boundary at s = 0: 2 delta l ~ (chi2_0 + chi2_1)/2, 95% cut chi2_1(0.90) = 2.706 (not 3.841)
  [PASS] 5. P(½χ²₀ + ½χ²₁ > c) = 0.05 at c = χ²₁(0.90): got 0.05, expected 0.05 (tol 1e-12)
```
</details>

### Test sketch

```python
w, s, c = sk.WaldInterval(), sk.WilsonInterval(), sk.ClopperPearsonInterval()
p_x = (1 + np.sqrt(3) / 2) / 2
assert abs(sk.binomial_coverage(w, 44, p_x)[0] - 0.7950) < 1e-4
assert sk.binomial_coverage(c, 50, np.linspace(0.001, 0.999, 999)).min() >= 0.95
lo, hi = s.interval((940, 1000))
assert all(abs(abs(0.94 - p) - 1.959964 * np.sqrt(p * (1 - p) / 1000)) < 1e-6 for p in (lo, hi))
assert abs(c.interval((0, 10**6))[1] - (1 - 0.025 ** 1e-6)) < 1e-15
lo, hi = sk.ExponentialMeanInterval().interval(np.ones(16))
assert abs(lo - 0.6467) < 1e-4 and abs(hi - 1.7495) < 1e-4
on_off = sk.OnOffProfileInterval(5.0)
lo, hi = on_off.interval((6, 6))
assert abs(lo - 0.977) < 1e-3 and abs(hi - 11.015) < 1e-3
rng = np.random.default_rng(9)
u = rng.uniform(0, 1, 50)
lo, hi = sk.BootstrapInterval(rng, 2000, np.max).interval(u)
assert hi <= u.max() < 1.0
```

---

## Chapter 10 — Bayesian Inference

### Theory

**Bayes' theorem for parameters.** [Chapter 1](#chapter-1--probability-random-variables-and-borns-rule)
applied Bayes' theorem to events. Applied to a parameter `θ` treated as a
random variable, it turns a prior density `π(θ)` and the likelihood
`L(θ; x)` of [Chapter 6](#chapter-6--point-estimation-and-maximum-likelihood)
into the posterior

    π(θ | x) = L(θ; x) π(θ) / m(x),      m(x) = ∫ L(θ; x) π(θ) dθ.

The posterior is the whole answer. Point estimates are summaries of it: the
posterior mean minimizes the expected squared error and the median the
expected absolute error. A **credible interval** `[l, u]` holds posterior
probability `1 − α`. The equal-tailed choice puts `α/2` in each tail. The
marginal likelihood `m(x)` drops out of the posterior, but it is the
evidence for the model: the ratio of two models' `m(x)` is the Bayes factor
(Exercise 2).

**Conjugate families.** A prior family is conjugate to a likelihood if the
posterior stays in the family; the update is then arithmetic on its
parameters. For `k` "up" results in `n` shots and a `Beta(a, b)` prior,
`pᵏ(1 − p)ⁿ⁻ᵏ · pᵃ⁻¹(1 − p)ᵇ⁻¹` is again a Beta kernel:

    Beta(a, b)  →  Beta(a + k, b + n − k),      E[p | k] = (a + k)/(a + b + n).

`a` and `b` act as prior pseudo-counts, and the posterior mean is a weighted
average of the prior mean and `k/n`. Updating shot by shot gives the same
posterior as one batch update: Bayesian inference is sequential by
construction, which [Chapter 12](#chapter-12--sequential-inference-the-kalman-filter-and-sequential-tests)
exploits. For Poisson counts `x₁…x_n` with sum `S` and a `Gamma(α, β)`
prior (shape, rate) on the mean,

    Gamma(α, β)  →  Gamma(α + S, β + n).

The posterior predictive distribution of a new count mixes the Poisson law
over the posterior and is negative binomial, with variance
`E[λ] + Var[λ]`: Poisson noise plus parameter uncertainty. The same mixture
with an exponentially distributed intensity of mean `μ` is the
Bose–Einstein law `μⁿ/(1 + μ)ⁿ⁺¹` of single-mode thermal light, whose
variance `μ + μ²` [Chapter 2](#chapter-2--the-distributions-of-counting-and-noise)
derived as super-Poissonian bunching (Mandel 1959).

**Jeffreys priors.** "No information" has no parametrization-free
meaning: a uniform prior on `p` is not uniform on `√p` or on an angle.
Jeffreys (1946) proposed `π(θ) ∝ √I(θ)`, with `I` the Fisher information
of [Chapter 7](#chapter-7--fisher-information-and-the-cramérrao-bound).
Since `I` transforms as the square of a derivative, `√I dθ` is invariant,
and every parametrization gives the same prior. For a Bernoulli shot
`I(p) = 1/(p(1 − p))`, so the prior is `Beta(½, ½)`. For a qubit measured
along `z`, `p = cos²(θ/2)` with Bloch polar angle `θ`, and
`dp = −½ sin θ dθ` turns `Beta(½, ½)` into the *uniform* density in `θ`. A
uniform prior on `p`, by contrast, is uniform in `cos θ`: it is the
rotation-invariant (Haar) measure on the Bloch sphere. For a Poisson mean,
`I = 1/λ` and the prior is `λ^(−1/2)`, an improper `Gamma(½, 0)` whose
posterior `Gamma(½ + S, n)` is proper after a single counting window, even
one with no counts.

**Credible is not confidence.** A 95% credible interval contains `θ` with
posterior probability 0.95 given *these* data. A 95% confidence interval
([Chapter 9](#chapter-9--confidence-intervals-and-resampling)) is produced
by a procedure that covers the fixed `θ` in 95% of repeated experiments. By
the Bernstein–von Mises theorem the posterior approaches
`N(θ̂, I_n(θ̂)⁻¹)` for regular models, with `I_n = n I(θ)` the information
of the whole sample, so at large `n` the two intervals
coincide to `O(1/n)`. At small `n` they differ, and the frequentist
coverage of a credible interval can fall below its nominal level for
particular `θ` (Brown, Cai & DasGupta 2001).

**Metropolis–Hastings.** Beyond conjugate pairs and one or two parameters,
the posterior is explored by sampling. Metropolis et al. (1953) and Hastings
(1970) build a Markov chain whose stationary law is `π(θ | x)`, which only
needs to be known up to the constant `m(x)`: from `θ`, propose
`θ′ ~ q(θ′ | θ)` and accept with probability

    A = min(1, π(θ′|x) q(θ | θ′) / (π(θ|x) q(θ′ | θ))),

otherwise stay at `θ`. This makes the chain satisfy detailed balance. For
a random walk `θ′ = θ + s ε` with `ε ~ N(0, 1)` on a Gaussian target of
width `σ`, the mean acceptance is

    ā = (2/π) arctan(2σ/s),

which is 0.44 at the step `s = 2.4σ` that is optimal in one dimension
(Gelman, Roberts & Gilks 1996). The draws are correlated. As in
[Chapter 4](#chapter-4--monte-carlo-and-sampling) and the
[lattice chapter of quantum-field-dynamics](../quantum-field-dynamics/THEORY.md#chapter-12--lattice-field-theory),
the integrated autocorrelation time `τ_int = ½ + Σ_{t≥1} ρ(t)` (summed to
the first window `W ≥ 6τ_int`) gives the effective sample size
`ESS = N/(2τ_int)` and the Monte Carlo standard error `σ/√ESS`. Several
chains started from overdispersed points give the potential scale reduction
of Gelman & Rubin (1992),

    R̂ = √(((n − 1)/n · W + B/n) / W),

with `W` the mean within-chain variance and `B/n` the variance of the chain
means. `R̂ → 1` as the chains agree.

**Where intuition fails: a chain cannot see what it never visits.** The
Rabi scan samples `P(t) = A sin²(πft) + B`, Rabi's formula of
[quantum-mechanics, Chapter 7](../quantum-mechanics/THEORY.md#chapter-7--dirac-notation-and-two-level-systems)
with contrast and offset, at `t = 0.1k μs`. Since
`sin²(π(10 MHz − f)t) = sin²(πft)` at those times, the frequencies `f` and
`10 MHz − f` give *identical* likelihoods: the alias of
[radar Doppler processing](../radar-engineering/THEORY.md#chapter-8--doppler-processing),
in the frequency of a qubit. Only the prior can separate them. Here it
expresses the drive-power calibration, `f < 5 MHz`. With a prior on
`[0, 10] MHz` the posterior has two modes of equal mass, separated by
thousands of nats of likelihood. A random-walk chain stays in the mode it
starts in, and its own diagnostics (split-`R̂`, ESS) report convergence to
a posterior that is wrong by half its mass.

### Worked example

The qubit of the running data set (`p_z = 0.75`) gives 1000 `z`-basis shots
(seed 1001). With the Jeffreys prior, the conjugate posterior is checked by
quadrature of likelihood × prior and by 1000 one-shot updates of a
20,000-point grid. At `n = 1000` the credible interval agrees with the
Wilson confidence interval to `2.4 × 10⁻⁴`. At `n = 10` the two schools
part. After 10 "up" results in 10 shots the Jeffreys lower limit is 0.783,
against 0.692 for Clopper–Pearson. Summed over the binomial law at
`p = 0.75`, the Jeffreys interval covers 92.4% of experiments, not 95%:

```text
  z basis, seed 1001: k = 751 up of n = 1000; Jeffreys prior Beta(1/2, 1/2) -> Beta(751.5, 249.5)
  posterior mean 0.750749, sd 0.013666, 95 % equal-tailed credible interval [0.7235, 0.7771]
  [PASS] posterior mean (k + 1/2)/(n + 1) vs quadrature of likelihood x prior: got 0.7507492507, expected 0.7507492507 (tol 1e-10)
  [PASS] posterior sd vs quadrature: got 0.01366569832, expected 0.01366569832 (tol 1e-09)
  [PASS] posterior mass below the lower limit (quadrature) = 0.025: got 0.025, expected 0.025 (tol 1e-09)
  [PASS] the true p_z = 0.75 lies inside the credible interval
  [PASS] 1000 one-shot Bayes updates on a 20000-point grid = conjugate Beta mean: got 0.7507492507, expected 0.7507492507 (tol 1e-08)
  Wilson 95 % interval [0.7233, 0.7768]; largest endpoint difference 2.4e-04
  [PASS] n = 1000: Jeffreys credible and Wilson confidence endpoints agree within 1e-3
  k = n = 10: Jeffreys lower limit 0.7828; Clopper-Pearson lower limit 0.025^(1/10) = 0.6915
  [PASS] Jeffreys: posterior mass above the lower limit (quadrature): got 0.975, expected 0.975 (tol 1e-09)
  [PASS] Clopper-Pearson lower limit = Beta(10, 1) quantile: got 0.6915028922, expected 0.6915028922 (tol 1e-12)
  exact coverage at p = 0.75, n = 10: Jeffreys 0.9240 (misses k = [0, 1, 2, 3, 4, 10]), Clopper-Pearson 0.9803
  [PASS] Jeffreys coverage = 1 - P(k in missed set): got 0.9239587784, expected 0.9239587784 (tol 1e-12)
  [PASS] Clopper-Pearson covers at least 95 %; Jeffreys covers less here
```

The Jeffreys prior's angle form, and the photon-counting data (50 windows
of coherent light with mean 4.0, seed 1002). The predictive law is checked
against the Poisson–Gamma mixture integral, and the thermal-light law
against the Poisson–exponential mixture:

```text
  theta uniform on [0, pi] -> p = cos^2(theta/2): KS distance to Beta(1/2, 1/2) 0.00123 (99 % critical value 0.00515)
  [PASS] p = cos^2(theta/2) of a uniform theta is Beta(1/2, 1/2) (KS, 99 %)
  photon counts, seed 1002: S = 184 in n = 50 windows; Jeffreys prior lambda^(-1/2) -> Gamma(184.5, rate 50)
  posterior mean 3.6900, sd 0.2717, 95 % interval [3.1767, 4.2411]
  [PASS] Gamma posterior mean (S + 1/2)/n vs quadrature: got 3.69, expected 3.69 (tol 1e-10)
  [PASS] the true rate 4.0 lies inside the credible interval
  [PASS] posterior predictive = NegBin(S + 1/2, n/(n + 1)) for 0..15 counts (quadrature, 1e-10)
  predictive mean 3.6900, variance 3.7638 = E[lambda] + Var[lambda] (Poisson 3.6900 + posterior 0.0738)
  [PASS] predictive variance = E[lambda] + Var[lambda]: got 3.7638, expected 3.7638 (tol 1e-10)
  [PASS] Poisson mixed over an Exponential(mean 4) intensity = Bose-Einstein 4^n/5^(n+1), n = 0..30
```

The Rabi frequency, from the 41-point, 200-shot scan (seed 1003) with
`A = 0.95` and `B = 0.02` known. The likelihood in `f` has many local maxima
(sidelobes of the sampled sinusoid), but on `[0, 5] MHz` all except one
lie at least 4474 nats down, so a grid fixes the posterior exactly. Its
width, 0.920 kHz, matches the Laplace approximation and the Cramér–Rao
bound 0.931 kHz of [Chapter 7](#chapter-7--fisher-information-and-the-cramérrao-bound).
Four Metropolis chains (seed 1004) then reproduce the grid. The checks use
the MCSE, which is twice the naive `sd/√N` because `τ_int = 2.06`. The
`τ_int` estimator is itself checked on an AR(1) series, whose
`τ_int = ½ + ρ/(1 − ρ)` is known (Madras & Sokal 1988 give its standard
error, `τ√(2(2W + 1)/N)`):

```text
  Rabi scan, seed 1003: 41 times x 200 shots; prior f uniform on [0, 5] MHz
  global grid (step 0.1 kHz): maximum at f = 0.4986 MHz; next local maximum is 4474 nats lower
  [PASS] the likelihood is multimodal, but every other mode is > 100 nats down
  grid posterior: mean 0.498607 MHz, sd 0.9197 kHz; Laplace sd 0.9197 kHz; CRB at the true f 0.9306 kHz
  [PASS] grid posterior sd vs Laplace (observed information) sd, kHz: got 0.919661, expected 0.919716 (tol 0.0092)
  [PASS] grid posterior sd vs 1/sqrt(Fisher) at the true f (10 %), kHz: got 0.919661, expected 0.930592 (tol 0.093)
  [PASS] |posterior mean - 0.5 MHz| < 3 posterior sd
  Metropolis, 4 chains x 5000 (1000 burn-in), step 2.4 x Laplace sd: acceptance 0.440 (Gaussian target: (2/pi) arctan(2/2.4) = 0.442)
  tau_int = 2.06, ESS = 3903 of 16000, R-hat = 1.0020
  MCMC mean 0.498603 MHz +- 0.0145 kHz (MCSE); naive sd/sqrt(N) = 0.0072 kHz; sd 0.9084 kHz
  [PASS] MCMC acceptance vs (2/pi) arctan(2 sigma/s) (4 binomial s.e. x sqrt(2 tau)): got 0.44, expected 0.4423 (tol 0.032)
  [PASS] R-hat < 1.01
  [PASS] MCMC posterior mean vs grid (4 MCSE), MHz: got 0.49860349, expected 0.4986071 (tol 5.8e-05)
  [PASS] MCMC posterior sd vs grid (4 s.e. = 4 sd/sqrt(2 ESS)), kHz: got 0.908441, expected 0.919661 (tol 0.042)
  [PASS] autocorrelation: ESS < N, so sd/sqrt(N) understates the error
  AR(1), rho = 0.9, N = 200000 (seed 1006): tau_int = 9.05 (exact 1/2 + rho/(1 - rho) = 9.5), window W = 55, s.e. 0.32
  [PASS] tau_int of AR(1) (3 s.e., Sokal's variance): got 9.05381, expected 9.5 (tol 0.95)
```

Finally, the alias. Widen the prior to `[0, 10] MHz` and the grid puts
exactly half the posterior mass near 9.5 MHz. A chain started in the
physical mode (seed 1007) never leaves it, and splitting it in two gives
`R̂ = 1.0000`. Only a second chain started in the other mode reveals the
problem, with `R̂ ≈ 7000`:

```text
  prior f on [0, 10] MHz: posterior mass above 5 MHz (grid) = 0.500000; L(10 MHz - f) = L(f) at t = 0.1 k us
  [PASS] likelihood symmetric under f -> 10 MHz - f (1e-6 nats)
  [PASS] posterior mass of the alias mode = 1/2: got 0.5, expected 0.5 (tol 1e-06)
  chain started at 0.4995 MHz: fraction above 5 MHz 0.000, split R-hat 1.0000; with a second chain started at 9.5005 MHz: R-hat 7029.8
  [PASS] one chain never visits the alias; its own split R-hat looks converged
  [PASS] two dispersed chains expose the second mode: R-hat > 100
```

Convergence diagnostics can prove non-convergence, never convergence. With
a multimodal likelihood, the defence is to locate the modes first (a grid
in one or two dimensions, many starts or tempering in more) and to state
the prior that removes the aliases.

### Exercises

1. Show that the Gamma–Poisson posterior mean is
   `w·α/β + (1 − w)·S/n` with `w = β/(β + n)`, and interpret `β` as a
   number of prior counting windows.
2. A `y`-basis run of 1000 shots (seed 1008) gives `k = 511`. Compute the
   Bayes factor `B₀₁ = m(k | p = ½)/m(k | p ~ U(0, 1))`.
3. Find the Jeffreys prior for the mean `μ` of the exponential noise power
   of [radar Chapter 4](../radar-engineering/THEORY.md#chapter-4--noise-and-detection).
   What is it uniform in?
4. A radar test fires 3000 noise-only cells and sees no false alarm. Give
   one-sided 95% upper limits on `P_fa` from Clopper–Pearson, the "rule of
   three" `3/n` and the Jeffreys posterior.
5. Derive `ā = (2/π) arctan(2σ/s)` and evaluate it at `s = σ`.

<details><summary>Answers and hints</summary>

1. `(α + S)/(β + n) = [β·(α/β) + n·(S/n)]/(β + n)`. The prior weighs as
   much as `β` windows that together counted `α` photons.
2. `m(k | ½) = C(n, k)2⁻ⁿ` and `m(k | U) = ∫C(n, k)pᵏ(1 − p)ⁿ⁻ᵏ dp = 1/(n + 1)`,
   so `B₀₁ = (n + 1)C(n, k)2⁻ⁿ = 19.83`: the data favour `p = ½` about 20 to
   1 over a vague alternative. A sharp hypothesis gains as `√n` when
   it holds (Lindley's paradox).
3. `log f = −ln μ − x/μ` gives `I(μ) = 1/μ²`, so `π(μ) ∝ 1/μ`: uniform in
   `ln μ`, that is, in decibels.
4. Clopper–Pearson `1 − 0.05^(1/n) = 9.98 × 10⁻⁴`; rule of three
   `1.00 × 10⁻³`; the Jeffreys posterior `Beta(½, n + ½)` gives
   `6.40 × 10⁻⁴`, close to `χ²₁(0.95)/(2n + 1)`.
5. By symmetry of the proposal, `ā = 2P(|x + sε| < |x|)` with `x ~ N(0, σ²)`.
   For `x > 0` this needs `−2x < sε < 0`, and the integral of the bivariate
   normal over that wedge gives the arctangent. At `s = σ`,
   `ā = (2/π) arctan 2 = 0.7048`.

```text
  --- exercise answers
  2. y basis, seed 1008: k = 511; Bayes factor B01 = C(n,k) 2^-n (n + 1) = 19.83
  [PASS] 2. B01 vs quadrature of the marginal likelihood: got 19.82726795, expected 19.82726795 (tol 2e-07)
  4. 0 of 3000: Clopper-Pearson 9.9808e-04, rule of three 1.0000e-03, Jeffreys 6.3998e-04
  [PASS] 4. Clopper-Pearson = Beta(1, n) 95 % quantile: got 0.000998079012, expected 0.000998079012 (tol 1e-15)
  [PASS] 4. Jeffreys ~ chi2_1(0.95)/(2n + 1) (large n, 0.1 %): got 0.000639985, expected 0.000640136 (tol 6.4e-07)
  5. Gaussian target, s = sigma: acceptance (2/pi) arctan 2 = 0.7048
  [PASS] 5. (2/pi) arctan(2) vs 2 P(|x + e| < |x|) by quadrature: got 0.7048327647, expected 0.7048327647 (tol 1e-10)
```
</details>

### Test sketch

```python
post = sk.Beta(*sk.beta_binomial_update(0.5, 0.5, 751, 1000))
assert abs(post.mean() - 751.5 / 1001) < 1e-15
lo, hi = sk.JeffreysInterval().interval((751, 1000), 0.95)
assert abs(stats.beta.cdf(lo, 751.5, 249.5) - 0.025) < 1e-12 and lo < 0.75 < hi
assert sk.gamma_poisson_update(0.5, 0.0, [3, 5, 4]) == (12.5, 3)
chain, acc = sk.metropolis_hastings(lambda x: -0.5 * x * x, 0.0, 2.4, 20000, np.random.default_rng(1))
assert abs(acc - 2 / np.pi * np.arctan(2 / 2.4)) < 0.02
assert abs(chain.mean()) < 4 / np.sqrt(sk.effective_sample_size(chain))
assert sk.gelman_rubin(np.array([chain[:10000], chain[10000:]])) < 1.01
```

---

## Chapter 11 — Least Squares, Model Fitting and Spectral Estimation

### Theory

**The linear model.** Write the data as `y = Xβ + ε`, with an `n × p`
design `X` of full rank, `E[ε] = 0` and `Cov ε = σ²V`. For `V = 1` the
ordinary least-squares estimate

    β̂ = (XᵀX)⁻¹Xᵀy,      Cov β̂ = σ²(XᵀX)⁻¹,

is unbiased. The **Gauss–Markov theorem** (Gauss 1823) says it has the
smallest covariance, in the positive-semidefinite order, of all *linear*
unbiased estimators. For `V ≠ 1`, whiten first: with `W = V⁻¹` the best
linear unbiased estimator is weighted (generalized) least squares (Aitken
1935),

    β̂_W = (XᵀWX)⁻¹XᵀWy,      Cov β̂_W = σ²(XᵀWX)⁻¹.

Ordinary least squares on such data is still unbiased, but its covariance
is the sandwich `(XᵀX)⁻¹XᵀVX(XᵀX)⁻¹σ²`, which exceeds `σ²(XᵀWX)⁻¹`. With
Gaussian errors, least squares is also the MLE of
[Chapter 6](#chapter-6--point-estimation-and-maximum-likelihood). `linear_fit`
solves the whitened problem by QR, because the normal equations square the
condition number
([computational-physics, Chapter 2](../computational-physics/THEORY.md#chapter-2--linear-algebra-axb-and-eigenvalues)).

**χ² and its degrees of freedom.** The hat matrix `H = X(XᵀX)⁻¹Xᵀ`
projects onto the `p`-dimensional column space, so the residuals
`(1 − H)y` live in `n − p` dimensions. If the model is right and the
errors are Gaussian with known `σ`, then

    χ²_min = ‖(1 − H)y‖²/σ² ~ χ²(n − p),

and `E[RSS] = σ²(n − p)`, so `RSS/(n − p)` estimates `σ²`
without bias. Fitting `p` parameters removes `p` degrees of freedom; Fisher
(1922) corrected Pearson's (1900) count on exactly this point. If the
model is *wrong*, with true means `μ` outside the column space, the misfit
enters as a noncentrality, `χ²_min ~ χ²(n − p, λ)` with
`λ = ‖(1 − H)μ‖²/σ²`. Since `λ ∝ 1/σ²`, a systematic model error can hide
in the noise while it biases the parameters. For `m` binomial
counts `k_i` of `n` shots each, Pearson's
`X² = Σᵢ(k_i − n p̂_i)²/(n p̂_i(1 − p̂_i))` at the MLE is asymptotically
`χ²(m − p)` in the same way.

**Nonlinear fits are reweighted linear ones.** The binomial likelihood of a
Rabi scan, `k_i ~ Bin(n, p_i(θ))`, has the score equations

    Σ_i [n / (p_i(1 − p_i))] (k_i/n − p_i) ∂p_i/∂θ = 0.

These are the normal equations of weighted least squares with weights
`n/(p_i(1 − p_i))` taken **from the model**. Gauss–Newton steps with the
weights recomputed at each iterate (iteratively reweighted least squares,
the Fisher scoring of generalized linear models, Nelder & Wedderburn 1972)
therefore have the MLE as their fixed point; started near it (or with step
halving), they converge to it. At convergence `(JᵀWJ)⁻¹` is the inverse
Fisher information of [Chapter 7](#chapter-7--fisher-information-and-the-cramérrao-bound).
`fit_rabi` does this.

**Where the naive fit fails: weights from the data.** A script that sets
`σ_i² = k_i` (Neyman's χ²) gives the points that fluctuated *down* the
most weight, and a point with `k = 0` infinite weight. Setting
`σ_i² = μ` (Pearson's χ²) and minimizing over `μ` rewards a larger `μ`,
which shrinks every term. For a constant fitted to Poisson counts the
estimates are explicit. Pearson's is `√(mean k²) → √(μ² + μ)`, biased up
by about ½. Neyman's, with `σ² = max(k, 1)`, is biased down by about one
count. The likelihood gives the sample mean, which is unbiased (Baker &
Cousins 1984). Near the nodes of the Rabi scan, `P ≈ 0.02` and `n = 200`,
so `k ≈ 4`: that is exactly this regime.

**The periodogram does not converge.** For `N` samples of a stationary
process at rate `f_s`, with a window `w`, the periodogram is

    I(f) = |Σ_n w_n x_n e^{−i2πfn/f_s}|² / (f_s Σ_n w_n²).

For complex Gaussian white noise each ordinate at a Fourier frequency is
exactly `S·Exp(1)`, with standard deviation equal to its mean, *whatever*
`N` is. More data buys more ordinates, not better ones (Schuster 1898
introduced the periodogram; its inconsistency is the reason for what
follows). Its expectation is the true spectrum convolved with
`|W(f)|²/Σw²`, which is the Fejér kernel for the rectangular window. The
sidelobes of that kernel move power from strong spectral lines to weak ones:
this is leakage
([python-audio, Chapter 8](../python-audio/THEORY.md#8-the-fft-derivation-eigenstructure-windows)).

**Bartlett and Welch.** Average the periodograms of `K` segments of
length `L`. Bartlett (1948) used disjoint rectangular segments, for a
variance `S²/K` at resolution `f_s/L`. Welch (1967) tapers and overlaps
them. Segments `j` apart are then correlated, with
`ρ(j) = (Σ_n w_n w_{n+jD} / Σ_n w_n²)²` for hop `D`, and

    Var Î / S² = (1/K) [1 + 2 Σ_{j≥1} (1 − j/K) ρ(j)].

For the Hann window `sin²(πn/L)` at 50% overlap,
`Σ w_n w_{n+L/2} = L/16` and `Σ w² = 3L/8`, so `ρ(1) = (1/6)² = 1/36`. The
"overlap correlation" of 16.7% tabulated by Harris (1978) is the amplitude
form `1/6`, and the variance correlation is its square. Overlap therefore
nearly doubles `K` at almost no cost in independence. The taper
costs resolution: Hann's equivalent noise bandwidth is 1.5 bins.

**The clutter Doppler spectrum.** In the radar data set, ground clutter has
a Gaussian Doppler spectrum with `σ_f = 10 Hz`, so its pulse-to-pulse
correlation is `ρ(τ) = exp(−2π²σ_f²τ²)`
([radar-engineering, Chapter 8](../radar-engineering/THEORY.md#chapter-8--doppler-processing)).
A 32-pulse dwell at 1 kHz has bins of 31.25 Hz, so the clutter is narrower
than one bin and the shape seen is the window's. With a clutter-to-noise
ratio of 40 dB, the Fejér sidelobes of a rectangular window put clutter in
the 250 Hz bin (a 12.5 m/s target at `λ = 0.1 m`) far above the noise. A
single dwell's spectrum is exponentially distributed in every bin, so
averaging across range gates plays the role of Bartlett's segments.

### Worked example

An antenna pattern: the uniform aperture of
[radar-engineering, Chapter 2](../radar-engineering/THEORY.md#chapter-2--antennas-and-propagation),
`sinc²(u − 0.05)` in dB, with a pointing offset of 0.05 in `u`. It is
measured at 25 points with 0.2 dB noise and fitted with the Gaussian-beam
model, a parabola in dB. The fit passes its χ² test (`p = 0.324`).
Over 4000 replicas the coefficient covariance is `σ²(XᵀX)⁻¹`, the mean
`χ²_min` is `22 + λ` with misfit noncentrality `λ = 6.23`, and the test
detects the wrong model in only 22% of experiments. Meanwhile the
beamwidth estimate converges to 0.857, not 0.886, a bias of 3.2 standard
deviations:

```text
  antenna pattern: uniform aperture sinc^2(u - 0.05) in dB, 25 points u = -0.6..0.6, noise 0.2 dB (seed 1101)
  quadratic fit: c = [0.0144, 1.6761, -16.4943] +- [0.0601, 0.1109, 0.3448]
  chi2_min = 24.46 on 25 - 3 = 22 dof, p = 0.324; boresight 0.0508, 3 dB beamwidth 0.8544 (true 0.05, 0.8859)
  [PASS] QR solution = normal equations (1e-9)
  [PASS] true half-power half-width of sinc^2 (root) = 0.442946: got 0.4429464707, expected 0.442946 (tol 1e-06)
  noise-free fit (the estimator's limit): boresight 0.0529, beamwidth 0.8567; misfit noncentrality lambda = 6.232
  4000 noisy replicas (seed 1102): var(c1) = 0.013195 (Gauss-Markov 0.012308), var(c2) = 0.11953 (0.11891); mean chi2 = 28.022 (22 + lambda = 28.232)
  beamwidth: mean 0.8569, sd 0.0090; bias vs truth = -3.2 sd; chi2 test rejects at 5 % in 0.224 of replicas (noncentral chi2: 0.230)
  [PASS] var(c0) vs sigma^2 (X^T X)^-1 [0,0] (-0.6 s.e.; tol 4 s.e. = 4 sqrt(2/reps)): got 0.0035605, expected 0.00360966 (tol 0.00032)
  [PASS] var(c1) vs sigma^2 (X^T X)^-1 [1,1] (+3.2 s.e.; tol 4 s.e. = 4 sqrt(2/reps)): got 0.0131947, expected 0.0123077 (tol 0.0011)
  [PASS] var(c2) vs sigma^2 (X^T X)^-1 [2,2] (+0.2 s.e.; tol 4 s.e. = 4 sqrt(2/reps)): got 0.119527, expected 0.118915 (tol 0.011)
  [PASS] mean chi2_min vs (n - p) + lambda (3 s.e. = 3 sqrt(2(22 + 2 lambda)/reps)): got 28.0222, expected 28.2319 (tol 0.39)
  [PASS] chi2 test power vs the noncentral chi2 (3 binomial s.e.): got 0.224, expected 0.2301 (tol 0.02)
  [PASS] the beamwidth is biased by more than 3 sd, yet the chi2 test passes in most replicas
```

The `var(c1)` line sits 3.2 standard errors high. The formula is exact
for a linear model, and other seeds scatter around zero: this is the kind
of fluctuation a 4-s.e. tolerance on many checks is there to absorb.

Three ways to fit one constant to 20,000 photon counts of the coherent beam
(mean 4.0), each against its closed-form limit:

```text
  constant fitted to 20000 Poisson(4) counts (seed 1103):
    Poisson MLE (mean)            3.9931   limit 4
    Pearson chi2 (sigma^2 = mu)    4.4730   limit sqrt(mu^2 + mu) = 4.4721
    Neyman chi2 (sigma^2 = max(k,1)) 2.8413   limit 2.8712
  [PASS] MLE vs 4 (3 s.e.): got 3.99305, expected 4 (tol 0.042)
  [PASS] Pearson estimate vs sqrt(mu^2 + mu) (3 s.e., delta method): got 4.47305, expected 4.47214 (tol 0.045)
  [PASS] Neyman estimate vs its series limit (3 s.e., delta method): got 2.84134, expected 2.87122 (tol 0.046)
```

The Rabi scan (seed 1104), fitted for `(f, A, B)` by IRLS and checked
against a direct maximization of the likelihood. An unweighted fit keeps
only 82% of the information on `f` and 39% on the offset `B`, because the
points near the nodes have binomial variances an order of magnitude
smaller than those at mid-swing. This scan's `X² = 55.2` gives `p = 0.035`, so a correct model
fails a 5% test. Four hundred simulated scans show that this happens in
5% of scans, as it should:

```text
  Rabi scan (seed 1104), binomial MLE by IRLS: f = 0.50053 +- 0.00093 MHz, A = 0.9547 +- 0.0065, B = 0.0123 +- 0.0035
  Pearson chi2 = 55.19 on 41 - 3 = 38 dof, p = 0.035
  [PASS] IRLS fixed point = direct maximization of the binomial likelihood (Nelder-Mead, 1e-6)
  unweighted least squares (sandwich covariance): sd(f) = 0.00103 MHz, efficiency of f 0.817, of B 0.394
  [PASS] Gauss-Markov: Cov(OLS) - Cov(weighted) is positive semidefinite
  400 simulated scans (seed 1105): sd(f) = 0.00095 MHz (Fisher 0.00094); mean Pearson chi2 = 37.73 (dof 38); p < 0.05 in 0.048 of scans
  [PASS] var(f) over replicas vs Fisher (3 s.e. = 3 sqrt(2/reps)): got 8.9558e-07, expected 8.90011e-07 (tol 1.9e-07)
  [PASS] mean Pearson chi2 vs n - p = 38 (3 s.e. = 3 sqrt(2 x 38/reps)): got 37.732, expected 38 (tol 1.3)
  [PASS] a correct model fails the 5 % test in 5 % of scans (3 binomial s.e.): got 0.0475, expected 0.05 (tol 0.033)
```

Spectra. The periodogram of unit complex noise has variance 1 at `N = 32`
and at `N = 1024`. Bartlett and Welch reach their predicted variances, and
`welch_psd` agrees with SciPy's implementation:

```text
  complex unit noise, N =   32: periodogram mean 0.9990, variance 0.9943 (64000 ordinates; Exp(1): 1, 1)
  [PASS] N = 32: periodogram variance = mean^2 = 1 (3 s.e. = 3 sqrt(8/M)): got 0.994262, expected 1 (tol 0.034)
  complex unit noise, N = 1024: periodogram mean 0.9967, variance 0.9908 (65536 ordinates; Exp(1): 1, 1)
  [PASS] N = 1024: periodogram variance = mean^2 = 1 (3 s.e. = 3 sqrt(8/M)): got 0.990754, expected 1 (tol 0.033)
  8192-sample records, 256-sample segments: Bartlett (32 segments) variance 0.03155 (1/32 = 0.03125); Welch Hann 50 % (63 segments) 0.01670 (theory 0.01674, rho1 = 0.0278)
  [PASS] Hann, 50 % overlap: rho1 = (sum w_n w_n+L/2 / sum w^2)^2 = (1/6)^2: got 0.02777777778, expected 0.02777777778 (tol 1e-12)
  [PASS] Bartlett variance vs 1/K (3 s.e.): got 0.031547, expected 0.03125 (tol 0.00087)
  [PASS] Welch variance vs (1 + 2(1 - 1/K) rho1)/K (3 s.e., every 4th bin): got 0.0167021, expected 0.0167409 (tol 0.00091)
  [PASS] welch_psd = scipy.signal.welch (Hann, 50 %, two-sided) to 1e-12
```

The clutter dwell, 4000 range gates (seed 1107). One gate's 250 Hz bin is a
single exponential draw. The gate average converges to the expected
periodogram, `Σ_jl w_j w_l R_jl e^{−i2πf(j−l)/PRF}/Σw²`, in all 32 bins. With
the rectangular window, 250 Hz is clutter-limited at 24.4 dB above the
noise. With Hann the leakage falls to −14.3 dB, below the noise, at a cost
of 1.1 dB in the peak bin:

```text
  clutter: Gaussian spectrum sigma_f = 10 Hz, CNR 40 dB, 32 pulses at 1 kHz (bins of 31.25 Hz), 4000 range gates; bin 8 = 250 Hz = 12.5 m/s at lambda = 0.1 m
    rectangular: one gate at 250 Hz:   29.0 dB; average of 4000 gates   24.4 dB; expected   24.4 dB re noise; peak  53.9 dB
  [PASS] rectangular: gate-averaged periodogram = expected periodogram in all 32 bins (within 4.5 s.e.)
    Hann       : one gate at 250 Hz:   -3.5 dB; average of 4000 gates    0.2 dB; expected    0.2 dB re noise; peak  52.8 dB
  [PASS] Hann: gate-averaged periodogram = expected periodogram in all 32 bins (within 4.5 s.e.)
    clutter leakage alone at 250 Hz, re noise: rectangular 24.4 dB, Hann -14.3 dB
  [PASS] rectangular: 250 Hz is clutter-limited (leakage > 20 dB above the noise)
  [PASS] Hann: 250 Hz is noise-limited (leakage > 10 dB below the noise)
```

### Exercises

1. Prove the Gauss–Markov theorem: write any linear unbiased estimator as
   `β̃ = (A + C)y` with `A = (XᵀX)⁻¹Xᵀ`, and show that `CX = 0` makes
   `Cov β̃ − Cov β̂ = σ²CCᵀ`.
2. Show that the Pearson-χ² estimate of a Poisson mean tends to
   `√(μ² + μ)`. Find its bias at `μ = 4` and `μ = 100`, and its limit as
   `μ → ∞`.
3. Show that the IRLS fixed point satisfies the binomial score equations,
   and that the Gauss–Newton matrix `JᵀWJ` at the MLE equals the expected
   Fisher information.
4. Compute the Hann window's equivalent noise bandwidth
   `L Σw²/(Σw)²`. What resolution does Welch's variance gain cost?
5. Show that `E[RSS] = σ² tr(1 − H) = σ²(n − p)` for a correct linear
   model, without assuming Gaussian errors.

<details><summary>Answers and hints</summary>

1. Unbiasedness for every `β` forces `(A + C)X = 1`, hence `CX = 0`. Then
   `Cov β̃ = σ²(A + C)(A + C)ᵀ = σ²(AAᵀ + CCᵀ)`, because `ACᵀ = (XᵀX)⁻¹(CX)ᵀ = 0`.
2. `∂/∂μ Σ(k − μ)²/μ = 0` gives `μ̂² = mean(k²) → μ + μ²`. The bias is
   0.4721 at `μ = 4` and 0.4988 at `μ = 100`, and `√(μ² + μ) − μ → ½ − 1/(8μ)`.
3. At a fixed point the Gauss–Newton step `(JᵀWJ)⁻¹JᵀW(y − p)` is zero,
   which is the score equation. `E[(k/n − p)²] = p(1 − p)/n` makes `JᵀWJ`
   the expected information.
4. `Σ sin⁴ = 3L/8` and `Σ sin² = L/2` give `1.5` bins: Welch trades
   resolution 1.5 times coarser per segment for leakage and variance.
5. `RSS = εᵀ(1 − H)ε`, so `E[RSS] = σ² tr(1 − H) = σ²(n − p)`, because a
   projection's trace is its rank.

```text
  --- exercise answers
  2. mu =   4.0: Pearson limit - mu = 0.4721
  2. mu = 100.0: Pearson limit - mu = 0.4988
  [PASS] 2. sqrt(mu^2 + mu) - mu at mu = 100 vs 1/2 - 1/(8 mu): got 0.4987562112, expected 0.49875 (tol 1e-05)
  4. Hann 256: equivalent noise bandwidth 1.5000 bins
  [PASS] 4. Hann ENBW = 1.5 bins: got 1.5, expected 1.5 (tol 1e-12)
  5. 25 points, quadratic, sigma estimated: E[RSS/sigma^2] = 22, so sigma_hat^2 = RSS/22
  [PASS] 5. mean RSS/sigma^2 of the misfit-free part: n - p (trace of I - H): got 22, expected 22 (tol 1e-10)
```
</details>

### Test sketch

```python
u = np.arange(-12, 13) * 0.05; X = np.column_stack([u**0, u, u * u])
beta, cov, chi2 = sk.linear_fit(X, X @ [1.0, 2.0, -3.0], 0.2)
assert np.allclose(beta, [1, 2, -3], atol=1e-12) and chi2 < 1e-20
assert np.allclose(cov, 0.04 * np.linalg.inv(X.T @ X), rtol=1e-12)
t = np.arange(41) * 0.1; p = 0.95 * np.sin(np.pi * 0.5 * t) ** 2 + 0.02
theta, cf = sk.fit_rabi(t, 200 * p, 200, [0.49, 0.9, 0.05])
assert np.allclose(theta, [0.5, 0.95, 0.02], atol=1e-10)
x = np.random.default_rng(2).standard_normal(4096) + 0j
f, s = sk.welch_psd(x, 256, fs=1.0, window=None, overlap=0.0)       # Bartlett
assert np.allclose(s, np.mean([sk.periodogram(x[i:i + 256])[1] for i in range(0, 4096, 256)], axis=0))
assert abs(np.mean(sk.welch_psd(x, 256)[1]) - 1) < 0.05              # Hann, 50 %: unit noise level
```

---

## Chapter 12 — Sequential Inference: The Kalman Filter and Sequential Tests

### Theory

**Recursive Bayes.** Data that arrive one at a time can be absorbed one at
a time: yesterday's posterior is today's prior
([Chapter 10](#chapter-10--bayesian-inference)). For a state `x_k` that
evolves as a Markov chain and is observed through `p(z_k | x_k)`, the
posterior obeys a predict–update recursion:

    predict:  p(x_k | z_{1:k−1}) = ∫ p(x_k | x_{k−1}) p(x_{k−1} | z_{1:k−1}) dx_{k−1},
    update:   p(x_k | z_{1:k}) ∝ p(z_k | x_k) p(x_k | z_{1:k−1}).

For a linear-Gaussian model, `x_k = F x_{k−1} + w_k` with `w_k ~ N(0, Q)`
and `z_k = H x_k + v_k` with `v_k ~ N(0, R)`, every density in the
recursion is Gaussian, and the recursion is the **Kalman filter** (Kalman
1960). The prediction is `x̂⁻ = F x̂`, `P⁻ = F P Fᵀ + Q`. For the update,
condition the joint Gaussian of `(x_k, z_k)`, whose cross-covariance is
`P⁻Hᵀ` and whose innovation `ν = z − Hx̂⁻` has covariance
`S = HP⁻Hᵀ + R`:

    K = P⁻HᵀS⁻¹,    x̂ = x̂⁻ + Kν,    P = (1 − KH)P⁻(1 − KH)ᵀ + KRKᵀ.

The last expression is Joseph's form. It equals `(1 − KH)P⁻` for the
optimal `K`, stays symmetric and positive definite in floating point, and
holds for *any* gain, which is used below. In information form the update
reads `P⁻¹ = (P⁻)⁻¹ + HᵀR⁻¹H`: precisions add (Exercise 1). Since every
step is exact conditioning, the filter at scan `k` returns the same mean
and covariance as conditioning the whole joint Gaussian of states and
measurements at once. That is the check below.

**The tracking model.** The radar data set tracks range and range rate,
with continuous white-noise acceleration of spectral density `q`:

    F = [[1, T], [0, 1]],   Q = q [[T³/3, T²/2], [T²/2, T]],   H = [1, 0],   R = σ_r².

This is the integral of `q δ(t − t′)` acceleration over one interval
(Bar-Shalom, Li & Kirubarajan 2001). [Radar-engineering, Chapter 11](../radar-engineering/THEORY.md#chapter-11--tracking)
uses the piecewise-constant (discrete) white-acceleration model instead.
Both are legitimate, but their `q` mean different things. Because `P` never
depends on the data, it converges to the solution of the discrete
algebraic Riccati equation (DARE). The steady filter is an α–β filter with
`α = K₁`, `β = T K₂`, and the filtered position variance is `α σ_r²`.

**Consistency: NEES and NIS.** If the model is right, the estimation error
`e = x − x̂` is `N(0, P)` and the innovations are white `N(0, S_k)`. Hence

    NEES = eᵀP⁻¹e ~ χ²(n_x),      NIS = νᵀS⁻¹ν ~ χ²(n_z).

`M` independent simulated runs give `M·NEES‾ ~ χ²(M n_x)`. In the field,
where the truth is unknown, one run's `K` innovations give
`K·NIS‾ ~ χ²(K n_z)`. Two-sided 95% bands on these averages are the
standard consistency tests (Bar-Shalom, Li & Kirubarajan 2001).

**Where intuition fails: `P` is not an error bar.** `P` is computed from
`F, H, Q, R` alone. A filter with the wrong `Q` reports a covariance just
as confidently as a filter with the right one. Its actual error
covariance obeys the same Joseph recursion, with the filter's gain but the
*true* `Q`, so for Gaussian errors

    E[NEES] = tr(P_f⁻¹ P_true).

Tuned with `q` a hundred times too small, the tracker below claims 12 m
and delivers 61 m. Only statistics that involve the data can tell, and
they are not equally sensitive: the single-run NIS test catches the
overconfident filter in most runs but the underconfident one in few.

**Wald's sequential probability ratio test.** To decide between simple
hypotheses `H₀: f₀` and `H₁: f₁` with as few samples as possible, Wald
(1945) accumulates the log-likelihood ratio `S_n = Σ ln(f₁(x_i)/f₀(x_i))`.
It stops at `S_n ≥ a = ln((1 − β)/α)` (accept `H₁`) or at
`S_n ≤ b = ln(β/(1 − α))` (accept `H₀`). The thresholds come from Wald's
inequalities: the achieved errors satisfy `α′ ≤ α/(1 − β)` and
`α′ + β′ ≤ α + β`. Because `S_n` overshoots the boundary, the
achieved errors are usually below nominal (here 0.0082 and 0.0077), though
only the two inequalities are guaranteed. Wald's identity `E[S_N] = E[N]·E[z]` gives the
average sample number when overshoot is neglected,

    E₀[N] ≈ [(1 − α) b + α a]/E₀[z],      E₁[N] ≈ [β b + (1 − β) a]/E₁[z],

an underestimate. Wald & Wolfowitz (1948) proved the SPRT optimal: no test
with error rates at most the SPRT's achieved `(α′, β′)` has a smaller expected sample size under
`H₀` or under `H₁`. Between the hypotheses it can be slow, because `E[z]`
there is near zero. For the qubit, `H₁` is the prepared state (`p_z = 0.75`)
and `H₀` a failed preparation (`p = ½`). Each "up" adds `ln 1.5` to `S_n`
and each "down" adds `ln 0.5`. The exact `α′`, `β′` and `E[N]` follow from
propagating the law of the up-count until every path has stopped.

**Where intuition fails: peeking.** Running a fixed-`n` test after every
shot and stopping at the first rejection is a sequential test with the
wrong thresholds. By the law of the iterated logarithm, the standardized
count eventually crosses any fixed level. With unlimited peeking the false-alarm
probability tends to 1, and it grows steadily with the horizon (Armitage,
McPherson & Rowe 1969). The SPRT's thresholds are built for continuous
monitoring. The fixed-`n` z-test's are not.

**Sequential Bayes on a qubit.** For a pure state with Bloch angles
`(θ, φ)`, a shot along axis `n̂` multiplies the posterior by the Born
probability `(1 ± r·n̂)/2` of
[quantum-mechanics, Chapter 8](../quantum-mechanics/THEORY.md#chapter-8--spin-one-half). Updating a grid on the sphere shot by shot is
the recursion above with a static state. The likelihood depends on the
data only through the up-counts per axis, which are sufficient statistics,
so the order of the shots is irrelevant. The posterior mean of `r` is an
average of points on the sphere and lies in the Bloch ball, so it is a
physical (generally mixed) state by construction (Blume-Kohout 2010).
Linear inversion `r_i = 2k_i/n − 1` of
[Chapter 6](#chapter-6--point-estimation-and-maximum-likelihood) has no such
guarantee. For a pure state, `E|r̂|² = 1 + Σ(1 − r_i²)/n > 1`.

### Worked example

The aircraft of the running data set (seed 1201), tracked for 100 scans.
The filter starts from a cue, a prior with standard deviations of 500 m and
50 m/s whose mean is itself drawn from that prior around the truth, so
the consistency tests hold from the first scan.
The filter's estimate at scan 100 matches the conditioning of the
102-dimensional joint Gaussian of the final state and the 100 measurements
to `10⁻⁶ m`, and its `P` has reached the
DARE solution. The steady gains are `α = 0.181` and `β = 0.018`, so the
filter turns 50 m measurements into a 21.3 m track:

```text
  aircraft: x0 = (50 km, -150 m/s), T = 1 s, sigma_r = 50 m, q = 1 m^2/s^3, 100 scans (seed 1201)
  prior mean (50579.6 m, -182.26 m/s), sd (500 m, 50 m/s); after scan 100: estimate (35673.4 m, -143.45 m/s), truth (35717.0 m, -139.84 m/s)
  batch conditioning of the 102-dimensional joint Gaussian (x_100, z_1..z_100): (35673.4 m, -143.45 m/s)
  [PASS] Kalman position at scan 100 = batch posterior mean (1e-6 m): got 35673.4073748, expected 35673.4073748 (tol 1e-06)
  [PASS] Kalman velocity at scan 100 = batch posterior mean (1e-8 m/s): got -143.454038973, expected -143.454038973 (tol 1e-08)
  [PASS] Kalman P at scan 100 = batch posterior covariance (1e-9 relative)
  steady state (DARE): gains alpha = 0.1813, beta = T K2 = 0.0181; filtered sd 21.29 m, 3.085 m/s (measurement 50 m)
  [PASS] P after 100 scans = DARE steady state (1e-6 relative)
  [PASS] steady filtered position variance = alpha sigma_r^2: got 453.1730602, expected 453.1730602 (tol 0.00045)
```

Five hundred Monte Carlo runs for each of three filters, whose `q` is right,
100 times too small and 100 times too large. The mean NEES at scan 100
matches `tr(P_f⁻¹P_true)` from the Joseph recursion in each case. The
matched filter passes, and its single-run NIS test rejects 6% of runs
against the nominal 5%. Both mismatched filters fail the NEES test. The
overconfident one reports 12.4 m and is wrong by 60.6 m, and the single-run
NIS test flags 61% of its runs. The underconfident one is flagged in only
18%:

```text
  500 runs: 95 % band for the run-averaged NEES (2 dof) [1.829, 2.179]; for one run's time-averaged NIS (100 scans) [0.742, 1.296]
    filter q   mean NEES  expected  verdict   NIS rejected  filter sd(pos)  true sd(pos)
        1.00      2.021     2.000   pass            0.060         21.29 m       21.29 m
  [PASS] q_f = 1.0: mean NEES vs tr(P_f^-1 P_true) (3 s.e.): got 2.02074, expected 2 (tol 0.26)
        0.01     98.188    97.972   FAIL            0.612         12.40 m       60.58 m
  [PASS] q_f = 0.01: mean NEES vs tr(P_f^-1 P_true) (3 s.e.): got 98.1878, expected 97.9717 (tol 16)
      100.00      1.154     1.080   FAIL            0.182         34.23 m       31.05 m
  [PASS] q_f = 100.0: mean NEES vs tr(P_f^-1 P_true) (3 s.e.): got 1.15387, expected 1.07974 (tol 0.18)
  [PASS] matched filter: E[NEES] = 2 exactly, and the NEES test passes
  [PASS] matched filter: NIS test rejects 5 % of runs (3 binomial s.e.): got 0.06, expected 0.05 (tol 0.029)
  [PASS] q_f = 0.01 (overconfident) and q_f = 100 (underconfident) both fail the NEES test
```

The SPRT on the qubit, exact and simulated. Overshoot brings the achieved
error rates to 0.0082 and 0.0077, below the nominal 0.01. The expected
sample sizes, 33.4 and 36.1 shots, are about 2 shots above Wald's approximation
and less than half the 80 shots of the best fixed-`n` test. At `p = 0.625`,
midway between the hypotheses, the SPRT needs 82.6 shots on average, more
than the fixed test. Ten thousand runs under each hypothesis (seed 1205)
reproduce the exact values. Then come the peeking z-test and the
sequential Bayesian update of the qubit (seed 1208):

```text
  SPRT H0: p = 0.5, H1: p = 0.75, nominal alpha = beta = 0.01: log thresholds [-4.5951, 4.5951], steps +0.4055 / -0.6931
  exact: alpha = 0.00821, beta = 0.00767; E0[N] = 33.38 (Wald 31.31), E1[N] = 36.14 (Wald 34.43); E[N] at p = 0.625: 82.60
  smallest fixed-n test with alpha, beta <= 0.01: n = 80
  [PASS] exact error rates are below Wald's nominal 0.01 (overshoot)
  [PASS] Wald's inequalities: alpha' <= alpha/(1 - beta) and alpha' + beta' <= alpha + beta
  [PASS] truncation at n = 3000 leaves < 1e-15 undecided
  [PASS] E[N] is largest between the hypotheses
  10000 runs at p = 0.75: mean N = 36.23 +- 0.21 (exact 36.14), P(accept H1) = 0.9924 (exact 0.9923), max N 220
  [PASS] p = 0.75: every run stopped within 400 shots
  [PASS] p = 0.75: mean N vs exact (3 s.e.): got 36.2344, expected 36.1368 (tol 0.63)
  [PASS] p = 0.75: P(accept H1) vs exact (3 binomial s.e.): got 0.9924, expected 0.9923 (tol 0.0026)
  10000 runs at p = 0.5: mean N = 33.41 +- 0.21 (exact 33.38), P(accept H1) = 0.0076 (exact 0.0082), max N 200
  [PASS] p = 0.5: every run stopped within 400 shots
  [PASS] p = 0.5: mean N vs exact (3 s.e.): got 33.4098, expected 33.384 (tol 0.64)
  [PASS] p = 0.5: P(accept H1) vs exact (3 binomial s.e.): got 0.0076, expected 0.008215 (tol 0.0027)
  the qubit stream (seed 1206): decision H1 (p = 0.75) after 55 shots
  [PASS] the qubit run decides H1 before the fixed-n test would
  one-sided z test at alpha = 0.01, H0 true (p = 0.5), checked after every shot up to 1000: P(reject) = 0.1339 exact, 0.1345 Monte Carlo (4000 runs, seed 1207)
  [PASS] optional stopping: Monte Carlo vs exact (3 binomial s.e.): got 0.1345, expected 0.1339 (tol 0.016)
  [PASS] peeking multiplies the false-alarm rate by more than 5
  [PASS] 900 one-shot updates on a 60 x 120 grid = one batch update from (k_x, k_y, k_z) (1e-12)
  qubit, seed 1208: k = (x 280, y 141, z 223) of 300 each
  posterior mean Bloch vector (0.8672, -0.0602, 0.4893), |r| = 0.9975; linear inversion |r| = 0.9958
  posterior sd: theta 0.0411 rad (Fisher 1/sqrt(600) = 0.0408), phi 0.0659 rad (1/sqrt(300 sin^2 theta) = 0.0667)
  [PASS] the posterior mean is a physical state: |r| <= 1
  over all experiments, linear inversion is unphysical (|r| > 1) with probability 0.5334 (Gaussian approximation 0.5376)
  [PASS] P(|r_LI| > 1) exact vs Gaussian approximation (0.02): got 0.5334, expected 0.5376 (tol 0.02)
  [PASS] linear inversion is unphysical in more than half of all experiments
  [PASS] posterior sd(theta) vs Fisher (10 %): got 0.04113, expected 0.04082 (tol 0.0041)
  [PASS] posterior sd(phi) vs Fisher (10 %): got 0.06592, expected 0.06667 (tol 0.0067)
  [PASS] the true Bloch vector is within 3 posterior sd in both angles
```

Checked after every shot, a 1% test rejects a true null 13.4% of the time
within 1000 shots. The qubit's posterior widths match the Fisher
information of [Chapter 7](#chapter-7--fisher-information-and-the-cramérrao-bound):
at `φ = 0` the `x` and `z` shots carry one unit of information each about
`θ`, and the `y` shots carry `sin²θ = 0.75` each about `φ`. This run's linear
inversion happens to stay inside the ball, but over all experiments it
leaves it 53% of the time.

### Exercises

1. Derive the scalar Kalman update from Bayes' theorem by completing the
   square. A prior of standard deviation 500 m meets one 50 m measurement:
   what is the posterior standard deviation?
2. Use Wald's approximation to find `E₀[N]` and `E₁[N]` for the qubit SPRT
   with `α = β = 0.001`. How does `E[N]` scale with `ln(1/α)`?
3. Show that the error covariance of a linear filter with an arbitrary gain
   sequence obeys the Joseph recursion with the true `Q`, and hence that
   `E[NEES] = tr(P_f⁻¹P_true)`.
4. Give the 95% band for one run's time-averaged NIS over 100 scans, and
   compare it with the normal approximation `1 ± 1.96√(2/100)`.
5. What is the false-alarm probability of the 1% one-sided z-test if it is
   checked after every shot up to 100 shots?

<details><summary>Answers and hints</summary>

1. `−(x − m)²/2P⁻ − (z − x)²/2R` is quadratic in `x` with curvature
   `1/P⁻ + 1/R`, so `P = (1/500² + 1/50²)⁻¹` and the standard deviation is
   49.752 m. The measurement dominates, and the prior still sharpens it by
   0.5%.
2. `E₀[z] = ½ ln 1.5 + ½ ln 0.5 = −0.1438` and `a = −b = ln 999 = 6.907`
   give `E₀[N] ≈ 47.92` and `E₁[N] ≈ 52.69`, against 31.31 and 34.43 at
   `α = β = 0.01`. Error rates ten times smaller cost only about 50% more
   shots: `E[N] ∝ ln(1/α)`.
3. `e⁺ = (1 − KH)(Fe + w) − Kv`. The three terms are independent, so
   `P_true⁺ = (1 − KH)(F P_true Fᵀ + Q)(1 − KH)ᵀ + KRKᵀ`. Then
   `E[eᵀP_f⁻¹e] = tr(P_f⁻¹ E[eeᵀ])`.
4. `[χ²₁₀₀(0.025), χ²₁₀₀(0.975)]/100 = [0.742, 1.296]`. The normal
   approximation `[0.723, 1.277]` ignores the χ² skew.
5. 0.0796, already eight times the nominal rate, and 0.1339 at 1000 shots.

```text
  --- exercise answers
  1. prior sd 500 m, one 50 m measurement: posterior sd 49.752 m
  [PASS] 1. Kalman update = 1/(1/500^2 + 1/50^2): got 2475.247525, expected 2475.247525 (tol 1e-06)
  2. alpha = beta = 0.001: E0[z] = -0.1438, a = -b = ln 999 = 6.907; Wald E0[N] = 47.92, E1[N] = 52.69 (alpha = beta = 0.01: 31.31, 34.43)
  [PASS] 2. E0[N] = ((1 - alpha) ln(beta/(1 - alpha)) + alpha ln((1 - beta)/alpha))/E0[z]: got 47.92054792, expected 47.92054792 (tol 1e-10)
  4. 95 % band for the 100-scan time-averaged NIS: [0.7422, 1.2956]; normal approximation 1 -+ 1.96 sqrt(2/100) = [0.7228, 1.2772]
  [PASS] 4. upper edge vs the normal approximation (0.02): got 1.296, expected 1.277 (tol 0.02)
  5. checked after every shot up to 100: P(reject) = 0.0796
  [PASS] 5. P(reject) grows with the horizon: 0.01 < P(100) < P(1000)
```
</details>

### Test sketch

```python
F, H, Q, R = sk.cv_model(1.0, 1.0, 50.0)
assert np.allclose(Q, [[1 / 3, 1 / 2], [1 / 2, 1]]) and R[0, 0] == 2500
kf = sk.KalmanFilter1D(np.eye(2), H, np.zeros((2, 2)), R, [0.0, 0.0], np.diag([500.0**2, 50.0**2]))
kf.update(0.0)
assert abs(kf.P[0, 0] - 1 / (1 / 500**2 + 1 / 50**2)) < 1e-9
lo, hi = sk.chi2_band(2, 500, 0.95)
assert abs(lo - stats.chi2.ppf(0.025, 1000) / 500) < 1e-12
sprt = sk.SPRT(0.5, 0.75, 0.01, 0.01)
assert abs(sprt.upper - np.log(99)) < 1e-12 and abs(sprt.lower + np.log(99)) < 1e-12
p_h1, en, left = sprt.exact(0.75)
assert p_h1 > 0.99 and abs(en - 36.1368) < 1e-3 and left < 1e-15
assert sprt.run([1] * 12) == (1, 12)       # 12 ups: 12 ln 1.5 = 4.866 > ln 99
```

---

## Further reading

- A. C. Aitken, "On least squares and linear combination of observations", *Proc. R. Soc. Edinburgh* 55, 42–48 (1935).
- P. Armitage, C. K. McPherson and B. C. Rowe, "Repeated significance tests on accumulating data", *J. R. Stat. Soc. A* 132, 235–244 (1969).
- R. R. Bahadur and R. Ranga Rao, "On deviations of the sample mean", *Annals of Mathematical Statistics* 31, 1015–1027 (1960).
- S. Baker and R. D. Cousins, "Clarification of the use of chi-square and likelihood functions in fits to histograms", *Nucl. Instrum. Methods Phys. Res.* 221, 437–442 (1984).
- Y. Bar-Shalom, X. R. Li and T. Kirubarajan, *Estimation with Applications to Tracking and Navigation*, Wiley, 2001.
- M. S. Bartlett, "Smoothing periodograms from time-series with continuous spectra", *Nature* 161, 686–687 (1948).
- A. C. Berry, "The accuracy of the Gaussian approximation to the sum of independent variates", *Transactions of the American Mathematical Society* 49, 122–136 (1941).
- P. J. Bickel and D. A. Freedman, "Some asymptotic theory for the bootstrap", *Annals of Statistics* 9, 1196–1217 (1981).
- D. Blackwell, "Conditional expectation and unbiased sequential estimation", *Annals of Mathematical Statistics* 18, 105–110 (1947).
- R. Blume-Kohout, "Optimal, reliable estimation of quantum states", *New J. Phys.* 12, 043034 (2010).
- M. Born, "Zur Quantenmechanik der Stoßvorgänge", *Zeitschrift für Physik* 37, 863–867 (1926).
- G. E. P. Box and M. E. Muller, "A note on the generation of random normal deviates", *Annals of Mathematical Statistics* 29, 610–611 (1958).
- S. L. Braunstein and C. M. Caves, "Statistical distance and the geometry of quantum states", *Phys. Rev. Lett.* 72, 3439–3443 (1994).
- L. D. Brown, T. T. Cai and A. DasGupta, "Interval estimation for a binomial proportion", *Statistical Science* 16, 101–133 (2001).
- H. Chernoff, "A measure of asymptotic efficiency for tests of a hypothesis based on the sum of observations", *Annals of Mathematical Statistics* 23, 493–507 (1952).
- H. Chernoff, "On the distribution of the likelihood ratio", *Annals of Mathematical Statistics* 25, 573–578 (1954).
- C. J. Clopper and E. S. Pearson, "The use of confidence or fiducial limits illustrated in the case of the binomial", *Biometrika* 26, 404–413 (1934).
- H. Cramér, *Mathematical Methods of Statistics*, Princeton University Press, 1946.
- H. A. David and H. N. Nagaraja, *Order Statistics*, 3rd ed., Wiley, 2003.
- A. Dembo and O. Zeitouni, *Large Deviations Techniques and Applications*, 2nd ed., Springer, 1998.
- L. Devroye, *Non-Uniform Random Variate Generation*, Springer, 1986.
- A. Dvoretzky, J. Kiefer and J. Wolfowitz, "Asymptotic minimax character of the sample distribution function and of the classical multinomial estimator", *Annals of Mathematical Statistics* 27, 642–669 (1956).
- B. Efron, "Bootstrap methods: another look at the jackknife", *Annals of Statistics* 7, 1–26 (1979).
- B. Efron and R. J. Tibshirani, *An Introduction to the Bootstrap*, Chapman & Hall, 1993.
- C.-G. Esseen, "On the Liapounoff limit of error in the theory of probability", *Arkiv för Matematik, Astronomi och Fysik* 28A, 1–19 (1942).
- C.-G. Esseen, "A moment inequality with an application to the central limit theorem", *Skandinavisk Aktuarietidskrift* 39, 160–170 (1956).
- W. Feller, *An Introduction to Probability Theory and Its Applications*, Vol. 1, 3rd ed., Wiley, 1968; Vol. 2, 2nd ed., Wiley, 1971.
- R. A. Fisher, "On the interpretation of χ² from contingency tables, and the calculation of P", *J. R. Stat. Soc.* 85, 87–94 (1922).
- R. A. Fisher, "On the mathematical foundations of theoretical statistics", *Philosophical Transactions of the Royal Society A* 222, 309–368 (1922).
- R. A. Fisher, "Theory of statistical estimation", *Proceedings of the Cambridge Philosophical Society* 22, 700–725 (1925).
- C. F. Gauss, *Theoria combinationis observationum erroribus minimis obnoxiae*, Dieterich, 1823.
- A. Gelman and D. B. Rubin, "Inference from iterative simulation using multiple sequences", *Statistical Science* 7, 457–472 (1992).
- A. Gelman, G. O. Roberts and W. R. Gilks, "Efficient Metropolis jumping rules", in *Bayesian Statistics 5*, Oxford University Press, 599–607 (1996).
- A. Gelman, J. B. Carlin, H. S. Stern, D. B. Dunson, A. Vehtari and D. B. Rubin, *Bayesian Data Analysis*, 3rd ed., CRC Press, 2013.
- E. Gross and O. Vitells, "Trial factors for the look elsewhere effect in high energy physics", *European Physical Journal C* 70, 525–530 (2010).
- F. J. Harris, "On the use of windows for harmonic analysis with the discrete Fourier transform", *Proc. IEEE* 66, 51–83 (1978).
- W. K. Hastings, "Monte Carlo sampling methods using Markov chains and their applications", *Biometrika* 57, 97–109 (1970).
- C. W. Helstrom, *Quantum Detection and Estimation Theory*, Academic Press, 1976.
- B. Hensen et al., "Loophole-free Bell inequality violation using electron spins separated by 1.3 kilometres", *Nature* 526, 682–686 (2015).
- W. Hoeffding, "Probability inequalities for sums of bounded random variables", *Journal of the American Statistical Association* 58, 13–30 (1963).
- Z. Hradil, "Quantum-state estimation", *Physical Review A* 55, R1561–R1564 (1997).
- P. J. Huber and E. M. Ronchetti, *Robust Statistics*, 2nd ed., Wiley, 2009.
- D. F. V. James, P. G. Kwiat, W. J. Munro and A. G. White, "Measurement of qubits", *Physical Review A* 64, 052312 (2001).
- H. Jeffreys, "An invariant form for the prior probability in estimation problems", *Proc. R. Soc. Lond. A* 186, 453–461 (1946).
- H. Kahn and A. W. Marshall, "Methods of reducing sample size in Monte Carlo computations", *Journal of the Operations Research Society of America* 1, 263–278 (1953).
- R. E. Kalman, "A new approach to linear filtering and prediction problems", *J. Basic Eng.* 82, 35–45 (1960).
- S. M. Kay, *Fundamentals of Statistical Signal Processing, Volume I: Estimation Theory*, Prentice Hall, 1993.
- S. M. Kay, *Fundamentals of Statistical Signal Processing, Volume II: Detection Theory*, Prentice Hall, 1998.
- A. N. Kolmogorov, "Sulla determinazione empirica di una legge di distribuzione", *Giornale dell'Istituto Italiano degli Attuari* 4, 83–91 (1933).
- A. N. Kolmogorov, *Grundbegriffe der Wahrscheinlichkeitsrechnung*, Springer, 1933. English translation: *Foundations of the Theory of Probability*, 2nd ed., Chelsea, 1956.
- L. Le Cam, "An approximation theorem for the Poisson binomial distribution", *Pacific Journal of Mathematics* 10, 1181–1197 (1960).
- E. L. Lehmann and H. Scheffé, "Completeness, similar regions, and unbiased estimation: Part I", *Sankhyā* 10, 305–340 (1950).
- E. L. Lehmann and G. Casella, *Theory of Point Estimation*, 2nd ed., Springer, 1998.
- E. L. Lehmann and J. P. Romano, *Testing Statistical Hypotheses*, 3rd ed., Springer, 2005.
- D. V. Lindley, "A statistical paradox", *Biometrika* 44, 187–192 (1957).
- R. Loudon, *The Quantum Theory of Light*, 3rd ed., Oxford University Press, 2000.
- N. Madras and A. D. Sokal, "The pivot algorithm: a highly efficient Monte Carlo method for the self-avoiding walk", *Journal of Statistical Physics* 50, 109–186 (1988).
- L. Mandel, "Fluctuations of photon beams: the distribution of the photo-electrons", *Proc. Phys. Soc.* 74, 233–243 (1959).
- L. Mandel, "Sub-Poissonian photon statistics in resonance fluorescence", *Optics Letters* 4, 205–207 (1979).
- L. Mandel and E. Wolf, *Optical Coherence and Quantum Optics*, Cambridge University Press, 1995.
- P. Massart, "The tight constant in the Dvoretzky–Kiefer–Wolfowitz inequality", *Annals of Probability* 18, 1269–1283 (1990).
- N. Metropolis, A. W. Rosenbluth, M. N. Rosenbluth, A. H. Teller and E. Teller, "Equation of state calculations by fast computing machines", *J. Chem. Phys.* 21, 1087–1092 (1953).
- J. A. Nelder and R. W. M. Wedderburn, "Generalized linear models", *J. R. Stat. Soc. A* 135, 370–384 (1972).
- J. Neyman and E. S. Pearson, "On the problem of the most efficient tests of statistical hypotheses", *Philosophical Transactions of the Royal Society A* 231, 289–337 (1933).
- J. Neyman, "Outline of a theory of statistical estimation based on the classical theory of probability", *Philosophical Transactions of the Royal Society A* 236, 333–380 (1937).
- E. Parzen, "On estimation of a probability density function and mode", *Annals of Mathematical Statistics* 33, 1065–1076 (1962).
- K. Pearson, "Contributions to the mathematical theory of evolution", *Philosophical Transactions of the Royal Society A* 185, 71–110 (1894).
- K. Pearson, "On the criterion that a given system of deviations from the probable in the case of a correlated system of variables is such that it can be reasonably supposed to have arisen from random sampling", *Philosophical Magazine* 50, 157–175 (1900).
- C. R. Rao, "Information and the accuracy attainable in the estimation of statistical parameters", *Bulletin of the Calcutta Mathematical Society* 37, 81–91 (1945).
- A. Rényi, "On the theory of order statistics", *Acta Mathematica Academiae Scientiarum Hungaricae* 4, 191–231 (1953).
- S. O. Rice, "Mathematical analysis of random noise", *Bell System Technical Journal* 23, 282–332 (1944); 24, 46–156 (1945).
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., McGraw-Hill, 2014.
- D. C. Rife and R. R. Boorstyn, "Single-tone parameter estimation from discrete-time observations", *IEEE Transactions on Information Theory* 20, 591–598 (1974).
- C. P. Robert and G. Casella, *Monte Carlo Statistical Methods*, 2nd ed., Springer, 2004.
- H. Rohling, "Radar CFAR thresholding in clutter and multiple target situations", *IEEE Transactions on Aerospace and Electronic Systems* 19, 608–621 (1983).
- W. A. Rolke, A. M. López and J. Conrad, "Limits and confidence intervals in the presence of nuisance parameters", *Nuclear Instruments and Methods in Physics Research A* 551, 493–503 (2005).
- M. Rosenblatt, "Remarks on some nonparametric estimates of a density function", *Annals of Mathematical Statistics* 27, 832–837 (1956).
- A. Schuster, "On the investigation of hidden periodicities with application to a supposed 26 day period of meteorological phenomena", *Terrestrial Magnetism* 3, 13–41 (1898).
- K. S. Shanmugan and P. Balaban, "A modified Monte-Carlo simulation technique for the evaluation of error rate in digital communication systems", *IEEE Transactions on Communications* 28, 1916–1924 (1980).
- I. G. Shevtsova, "On the absolute constants in the Berry–Esseen type inequalities for identically distributed summands", arXiv:1111.6554 (2011).
- B. W. Silverman, *Density Estimation for Statistics and Data Analysis*, Chapman and Hall, 1986.
- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill, 2001.
- P. Swerling, "Probability of detection for fluctuating targets", *IRE Transactions on Information Theory* 6, 269–308 (1960).
- J. von Neumann, *Mathematical Foundations of Quantum Mechanics*, Princeton University Press, 1955 (German original, Springer, 1932).
- J. von Neumann, "Various techniques used in connection with random digits", *National Bureau of Standards Applied Mathematics Series* 12, 36–38 (1951).
- A. Wald, "Sequential tests of statistical hypotheses", *Ann. Math. Statist.* 16, 117–186 (1945).
- A. Wald and J. Wolfowitz, "Optimum character of the sequential probability ratio test", *Ann. Math. Statist.* 19, 326–339 (1948).
- K. D. Ward, R. J. A. Tough and S. Watts, *Sea Clutter: Scattering, the K Distribution and Radar Performance*, 2nd ed., IET, 2013.
- P. D. Welch, "The use of fast Fourier transform for the estimation of power spectra: a method based on time averaging over short, modified periodograms", *IEEE Trans. Audio Electroacoust.* 15, 70–73 (1967).
- S. S. Wilks, "The large-sample distribution of the likelihood ratio for testing composite hypotheses", *Annals of Mathematical Statistics* 9, 60–62 (1938).
- E. B. Wilson, "Probable inference, the law of succession, and statistical inference", *Journal of the American Statistical Association* 22, 209–212 (1927).
- J. Ziv and M. Zakai, "Some lower bounds on signal parameter estimation", *IEEE Transactions on Information Theory* 15, 386–391 (1969).
