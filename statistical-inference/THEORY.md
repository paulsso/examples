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

<!-- SCORECARD -->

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
sample space `Ω`, a σ-algebra `𝓕` of events (closed under complement and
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

for detection efficiency `η` (Mandel's formula). The Fano factor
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
the first two moments are matched or nearly so, and the tail decides.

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

**Laws of large numbers.** Let `X₁, X₂, …` be independent with mean `μ`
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
costs only a fraction of a dB. The Bahadur–Rao form is accurate to a few
per cent.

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
exact tail. Its error shrinks slowly here because a fixed `P_fa` pulls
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

<!-- chapter 4 -->

---

## Chapter 5 — Descriptive Statistics, Order Statistics and the Empirical Distribution

<!-- chapter 5 -->

---

## Chapter 6 — Point Estimation and Maximum Likelihood

<!-- chapter 6 -->

---

## Chapter 7 — Fisher Information and the Cramér–Rao Bound

<!-- chapter 7 -->

---

## Chapter 8 — Hypothesis Testing and Detection

<!-- chapter 8 -->

---

## Chapter 9 — Confidence Intervals and Resampling

<!-- chapter 9 -->

---

## Chapter 10 — Bayesian Inference

<!-- chapter 10 -->

---

## Chapter 11 — Least Squares, Model Fitting and Spectral Estimation

<!-- chapter 11 -->

---

## Chapter 12 — Sequential Inference: The Kalman Filter and Sequential Tests

<!-- chapter 12 -->

---

## Further reading

- A. C. Berry, "The accuracy of the Gaussian approximation to the sum of independent variates", *Transactions of the American Mathematical Society* 49, 122–136 (1941).
- M. Born, "Zur Quantenmechanik der Stoßvorgänge", *Zeitschrift für Physik* 37, 863–867 (1926).
- L. Le Cam, "An approximation theorem for the Poisson binomial distribution", *Pacific Journal of Mathematics* 10, 1181–1197 (1960).
- H. Chernoff, "A measure of asymptotic efficiency for tests of a hypothesis based on the sum of observations", *Annals of Mathematical Statistics* 23, 493–507 (1952).
- C.-G. Esseen, "On the Liapounoff limit of error in the theory of probability", *Arkiv för Matematik, Astronomi och Fysik* 28A, 1–19 (1942).
- C.-G. Esseen, "A moment inequality with an application to the central limit theorem", *Skandinavisk Aktuarietidskrift* 39, 160–170 (1956).
- W. Feller, *An Introduction to Probability Theory and Its Applications*, Vol. 1, 3rd ed., Wiley, 1968; Vol. 2, 2nd ed., Wiley, 1971.
- W. Hoeffding, "Probability inequalities for sums of bounded random variables", *Journal of the American Statistical Association* 58, 13–30 (1963).
- A. N. Kolmogorov, *Grundbegriffe der Wahrscheinlichkeitsrechnung*, Springer, 1933. English translation: *Foundations of the Theory of Probability*, 2nd ed., Chelsea, 1956.
- R. Loudon, *The Quantum Theory of Light*, 3rd ed., Oxford University Press, 2000.
- L. Mandel, "Sub-Poissonian photon statistics in resonance fluorescence", *Optics Letters* 4, 205–207 (1979).
- J. von Neumann, *Mathematical Foundations of Quantum Mechanics*, Princeton University Press, 1955 (German original, Springer, 1932).
- R. R. Bahadur and R. Ranga Rao, "On deviations of the sample mean", *Annals of Mathematical Statistics* 31, 1015–1027 (1960).
- S. O. Rice, "Mathematical analysis of random noise", *Bell System Technical Journal* 23, 282–332 (1944); 24, 46–156 (1945).
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., McGraw-Hill, 2014.
- I. G. Shevtsova, "On the absolute constants in the Berry–Esseen type inequalities for identically distributed summands", arXiv:1111.6554 (2011).
- P. Swerling, "Probability of detection for fluctuating targets", *IRE Transactions on Information Theory* 6, 269–308 (1960).
- L. Mandel and E. Wolf, *Optical Coherence and Quantum Optics*, Cambridge University Press, 1995.
- A. Dembo and O. Zeitouni, *Large Deviations Techniques and Applications*, 2nd ed., Springer, 1998.
