# Statistical Inference for Physics and Signals — Documentation

> Companion text: [THEORY.md](THEORY.md) — the derivations behind each
> method, the closed forms and second methods the numerics are checked
> against, worked examples and exercises whose answers are checked by a
> program (`make theory`).

This course teaches probability and statistical inference through the
measurements of two sister courses,
[quantum-mechanics](../quantum-mechanics/README.md) and
[radar-engineering](../radar-engineering/README.md). Two data sets run
through it, regenerated from fixed seeds in every chapter: a spin-½
experiment (shots in chosen bases, photon counts, a Rabi scan) and a
pulse-Doppler radar's returns (receiver noise, Swerling targets, clutter, a
tracked aircraft). Each chapter asks a new question of the same data.

The course has two layers. [`statkit.py`](statkit.py) is one module, grouped
by chapter: probability laws, samplers, estimators, Fisher information and
Cramér–Rao bounds, detectors and tests, interval methods, Bayesian updates
and a Metropolis sampler, least-squares and spectral estimators, a Kalman
filter and a sequential test. It is built on four abstract base classes,
described at the end of this file under
[The shared core](#the-shared-core), so that a Rayleigh law, a CFAR
detector or a Wilson interval each has one definition that every chapter
reuses. [`theory_examples.py`](theory_examples.py) imports the module and
checks every number THEORY.md quotes against closed forms, second methods
or Monte Carlo, and compares each statkit function with the reference code
its chapter was first written with. On top of the module sit twelve Jupyter notebooks in
[`notebooks/`](notebooks/), one per chapter. They import the same functions
and turn them into plots, parameter sweeps and small simulations you can
change. Any number a notebook states in its text is one THEORY.md quotes and
the theory program checks.

```bash
make deps     # python3 -m pip install -r requirements.txt (numpy, scipy, matplotlib, jupyter)
make run      # execute all twelve notebooks into out/
make theory   # THEORY.md's worked examples and exercise answers, self-checking (no Jupyter)
```

Conventions. Radar noise is circular complex Gaussian with total power 1
(`σ² = ½` per quadrature), so its envelope is `Rayleigh(1/√2)` and its
power `Exponential(1)`. SNRs are linear power ratios unless a name ends in
`_db`. A false-alarm probability is `p_fa`, a detection probability `p_d`.
A qubit is given by its Bloch vector `r` (`|r| ≤ 1`); the probability of
"up" (+1) along the unit vector `n` is `(1 + r·n)/2`. Interval levels are
two-sided coverages (0.95 for a 95 % interval). Every random function takes
a seeded `np.random.Generator` (`rng`) and its docstring states the order
in which it draws, so a rerun gives the same numbers.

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
13. [The shared core](#the-shared-core)

---

## Chapter 1 — Probability, Random Variables and Born's Rule

The notebook [notebooks/ch01-probability-born-rule.ipynb](notebooks/ch01-probability-born-rule.ipynb)
measures the course's qubit (`θ = π/3`, `φ = 0`) along a sweep of axes in
the `x`–`z` plane and compares the shot frequencies with Born's rule, then
repeats the worked example's 1000 shots in each of the `z`, `x` and `y`
bases, whose inverted Bloch vector has length 1.022. It sweeps an
intermediate measurement whose result is discarded and shows, analytically
and shot by shot, that `P(z = +)` falls from 0.75 to 0.5 when the
intermediate axis is `x`. It turns 10⁶ samples of receiver noise into a
uniform phase, a Rayleigh envelope and an exponential power, next to the
"density" obtained without the Jacobian (mass `√π`). The last section plots
`P(target | alarm)` against the number of cells searched per target, for one
and two alarms, with the worked example's simulated scans.

### `PAULI`

The tuple `(σx, σy, σz)` of 2 × 2 complex Pauli matrices used by
`density_matrix` and `projector`.

### `born_probability(bloch, axis)`

`P(+1) = (1 + r·n)/2` for a spin-½ with Bloch vector `bloch` measured along
`axis` (any non-zero 3-vector; it is normalized). For the running qubit,
`r = (0.8660254, 0, 0.5)`, it gives `p_z = 0.75`, `p_x = 0.9330127`,
`p_y = 0.5`, and 0.8061862 along `(1, 1, 0)/√2`. Returns a Python float.

### `density_matrix(bloch)`

The 2 × 2 density matrix `ρ = (1 + r·σ)/2`. Its eigenvalues are
`(1 ± |r|)/2`, so a Bloch vector outside the ball (an unphysical estimate,
Chapter 6) gives a negative eigenvalue: −0.0078 for the worked example's
linear-inversion estimate of length 1.0156.

### `projector(axis, sign=+1)`

`Π± = (1 ± n·σ)/2` for the unit vector along `axis`. `tr(ρ Π₊)` is the Born
probability, which the worked example checks against `born_probability` to
`10⁻¹⁵`.

### `measure_unread(rho, axis)`

The state after a measurement along `axis` whose result is not read
(projection postulate): `Σ_s Π_s ρ Π_s`. For the running qubit and the `x`
axis, `P(z = +)` drops from 0.75 to 0.5; the difference, `r_z/2 = 0.25`, is
the interference term the law of total probability misses. For general
quantum operations and channels, QuTiP's `Qobj` and superoperators are the
production tools.

### `BornOutcomes(bloch, axis)`

A `Distribution` of the ±1 outcome of one shot: `pdf(x)` (= `pmf`) is `p`
at `+1`, `1 − p` at `−1` and zero elsewhere, with `p` the attribute
`born_probability(bloch, axis)`; `cdf`, `mean() = 2p − 1` and
`var() = 1 − (2p − 1)²`. `sample(rng, n)` is the discrete inverse transform
of Chapter 4, one uniform per shot, "up" when `U < p`; it returns an integer
array of ±1. With `default_rng(101)` and 1000 shots in the `z`, `x`, `y`
bases (in that order) the up-counts are 756, 942 and 490.

### `Rayleigh(sigma)`

The envelope `|z|` of circular complex Gaussian noise with variance
`sigma²` per quadrature: `p(r) = (r/σ²) e^{−r²/(2σ²)}`. The course's
receiver noise has `sigma = 1/√2`, with mean `σ√(π/2) = 0.886227`, variance
`(2 − π/2)σ² = 0.214602` and median `√(ln 2) = 0.8325546`. Besides `pdf`,
`cdf`, `sf`, `mean`, `var`, it has `ppf(u) = σ√(−2 ln(1 − u))` and
`isf(q) = σ√(−2 ln q)`: `isf(1e-6)` is the envelope threshold 3.716922
(5.2565σ). `sample(rng, n)` is `ppf(rng.random(n))`, so it shares its
uniforms with `Exponential.ppf`. Equivalent to `scipy.stats.rayleigh(scale=sigma)`.

### `Exponential(mean=1.0)`

The square-law noise power, `P(X > x) = e^{−x/mean}`, with `pdf`, `cdf`,
`sf`, `mean`, `var`, `ppf(u) = −mean · ln(1 − u)` and
`isf(q) = −mean · ln q`. For unit noise power, `isf(1e-6)` is the power
threshold `ln 10⁶ = 13.8155`. `sample` uses `rng.exponential`; Chapter 4
draws by explicit inverse transform instead. Equivalent to
`scipy.stats.expon(scale=mean)`.

### `complex_noise(rng, n, power=1.0)`

`n` samples of circular complex Gaussian noise with `E|z|² = power`
(`power/2` per quadrature). It draws the `n` real parts, then the `n`
imaginary parts, as the radar course's `complex_noise` does. With
`default_rng(103)` and `n = 10⁶`, the mean envelope is 0.8857 and two
samples exceed `ln 10⁶` (the expected number is 1).

### `bayes_posterior(prior, p_d, p_fa)`

`P(target | alarm) = p_d·prior/(p_d·prior + p_fa·(1 − prior))`, Bayes'
theorem for a detector with detection probability `p_d` and false-alarm
probability `p_fa`. One target among 10⁶ cells at `P_fa = 10⁻⁶` and
`P_d = 0.9` gives 0.4736845; two independent alarms in the same cell
(`p_d²`, `p_fa²`) give 0.99999877. Vectorized in its arguments.

Theory: [THEORY.md, Chapter 1](THEORY.md#chapter-1--probability-random-variables-and-borns-rule).

---

## Chapter 2 — The Distributions of Counting and Noise

The notebook [notebooks/ch02-counting-noise.ipynb](notebooks/ch02-counting-noise.ipynb)
draws the photon-number laws of coherent, thermal and number-state light of
mean 4 on a logarithmic axis, over 100,000 simulated windows of each, with a
table of variances, Fano factors and tail probabilities. It compares the
binomial spin count of 1000 shots with a Poisson law of the same mean, and
computes the total-variation distance between `Binomial(N, 1/N)` and
`Poisson(1)` against Le Cam's bound. It shows the Rayleigh and Rice envelope
densities on either side of the `P_fa = 10⁻⁶` threshold and the detection
curves of Swerling 0, 1 and 3 targets with Monte Carlo points, the power
tails of Rayleigh and Weibull clutter of equal mean power, and the
probability of M-of-N confirmation for targets and for noise.

### `Poisson(mu)`

The Poisson law, `P(k) = μᵏe^{−μ}/k!`: photon counts of coherent light and
false-alarm counts. `pdf` (= `pmf`) is zero off the non-negative integers;
`cdf` and `sf` use `scipy.special.pdtr` and `pdtrc`. At `μ = 4`,
`P(0) = 0.0183156` and `P(n ≥ 10) = sf(9) = 0.0081322`. Equivalent to
`scipy.stats.poisson(mu)`.

### `BoseEinstein(mu)`

The photon number of single-mode thermal light, a geometric law
`P(k) = μᵏ/(1 + μ)^{k+1}` with variance `μ + μ²`. At `μ = 4` the variance is
20, the Fano factor 5, `P(0) = 0.2` and `P(n ≥ 10) = (4/5)^{10} = 0.1073742`.
`sf(k) = (μ/(1 + μ))^{k+1}` is exact. `sample` draws
`rng.geometric(1/(1 + μ), n) − 1`. Equivalent to
`scipy.stats.geom(1/(1 + mu), loc=-1)` or `scipy.stats.nbinom(1, 1/(1 + mu))`.

### `Binomial(n, p)`

Spin-up counts in `n` shots and false alarms in `n` cells. The mass function
evaluates `(1 − p)^{n−k}` as `exp((n − k) log1p(−p))`, because rounding
`1 − p` first loses digits when `p` is small, and falls back to logarithms
where the direct product overflows. `cdf` and `sf` use `scipy.special.bdtr`
and `bdtrc`. `Binomial(1000, 0.75)` has standard deviation 13.693064;
`Binomial(10⁶, 10⁻⁶).pmf(0)` is 0.36787926, within total-variation distance
`2.759 × 10⁻⁷` of `Poisson(1)`. The number state `|8⟩` detected with
efficiency ½ is `Binomial(8, 0.5)`, Fano factor ½. Equivalent to
`scipy.stats.binom(n, p)`.

### `Weibull(shape, scale)`

Weibull clutter amplitude, `P(A > a) = e^{−(a/b)^c}`; shape 2 is the
Rayleigh case and the course's spiky clutter has shape 1.5. Methods `pdf`,
`cdf`, `sf`, `ppf`, `isf`, `mean`, `var`; `sample` is
`scale · rng.weibull(shape, n)`. At unit mean power (`b² Γ(1 + 2/c) = 1`,
so `b = 0.916452` for `c = 1.5`), `isf(1e-6)²` is the power threshold
27.8426, 3.04 dB above the Rayleigh threshold, and `sf(√(ln 10⁶))` is
`2.8361 × 10⁻⁴`: a Rayleigh threshold lets through 284 times the design
`P_fa`. Equivalent to `scipy.stats.weibull_min(c, scale=b)`.

### `Rice(nu, sigma)`

The envelope of a steady phasor of amplitude `nu` in circular noise of
`sigma²` per quadrature,
`p(r) = (r/σ²) e^{−(r² + ν²)/(2σ²)} I₀(rν/σ²)`, evaluated with the scaled
Bessel function `i0e`. `sf` is the Marcum function `Q₁(ν/σ, r/σ)`, `mean`
the Laguerre closed form (4.617341994 at the 13.18 dB steady-target SNR with
`σ = 1/√2`), `var = 2σ² + ν² − mean²`. `sample` draws the `n` real, then the
`n` imaginary noise parts. Equivalent to
`scipy.stats.rice(nu/sigma, scale=sigma)`.

### `Swerling(case, mean_snr)`

The `Distribution` of a target's per-scan SNR (linear), one pulse: case 0
is a point mass (steady target), cases 1 and 2 are χ² with 2 degrees of
freedom (exponential), cases 3 and 4 χ² with 4 (Gamma(2, `S̄/2`)); for one
pulse case 2 has the law of case 1 and case 4 that of case 3. Methods `pdf`,
`cdf`, `sample`, `mean`, `var`, and `detection_probability(p_fa)`: the
square-law `P_d` with noise power 1 and threshold `T = −ln p_fa`, that is
`Q₁(√(2S), √(2T))` for case 0, `p_fa^{1/(1 + S̄)}` for cases 1 and 2, and
`e^{−T/(1 + S̄/2)}(1 + T(S̄/2)/(1 + S̄/2)²)` for cases 3 and 4. At the
13.18349 dB that gives a steady target `P_d = 0.9` at `P_fa = 10⁻⁶`, a
Swerling 1 target is detected with 0.530815 and a Swerling 3 target with
0.626972.

### `marcum_q(a, b)`

The first-order Marcum function `Q₁(a, b)`: the probability that a Rice
envelope over `σ` exceeds `b` when the signal amplitude over `σ` is `a`.
Evaluated as the noncentral χ²₂(`a²`) survival function at `b²`
(`scipy.stats.ncx2.sf`), vectorized. `Q₁(√(2 SNR), √(2T))` is the
single-pulse detection probability of a steady target; it is 0.9 at
`SNR = 20.8137` and `T = ln 10⁶`.

### `required_snr_db(p_d, p_fa, case=0)`

The single-pulse SNR in dB a Swerling `case` target needs for `p_d` at
`p_fa` with a square-law detector (noise power 1), the root of
`Swerling(case, S).detection_probability(p_fa) = p_d` by Brent's method on
−10 to 40 dB. For `P_d = 0.9` at `10⁻⁶`: 13.18349 dB (case 0, the radar
course's value), 21.14 dB (case 1) and 17.30 dB (case 3). For `P_d = 0.5`:
11.24 dB steady and 12.77 dB for Swerling 1.

### `m_of_n_probability(p, m, n)`

`P(at least m of n independent trials succeed)`, the binomial tail
`Σ_{j≥m} C(n, j) pʲ(1 − p)^{n−j}` of M-of-N confirmation. 2-of-3 raises a
per-scan `P_d` of 0.9 to 0.972 and lowers a per-scan false-alarm
probability of `10⁻³` to `2.998 × 10⁻⁶`; 3-of-5 passes noise with
`9.985 × 10⁻⁹` and 4-of-5 with `4.996 × 10⁻¹²`, while a 0.9 target passes
4-of-5 with 0.91854. Scalar `p`; `scipy.stats.binom.sf(m − 1, n, p)` is the
vectorized equivalent.

Theory: [THEORY.md, Chapter 2](THEORY.md#chapter-2--the-distributions-of-counting-and-noise).

---

## Chapter 3 — Limit Theorems

The notebook [notebooks/ch03-limit-theorems.ipynb](notebooks/ch03-limit-theorems.ipynb)
plots Chebyshev's and Hoeffding's bounds, the exact binomial tail and the
continuity-corrected normal approximation for the `z`-up fraction of 1000
shots against the deviation `ε`, with 400,000 simulated experiments. It
plots the CLT error `√N (F_N − Φ)` of the sum of `N` unit-exponential pulse
powers, which collapses onto the Edgeworth term, and the Kolmogorov distance
against the Berry–Esseen bound for `N` from 1 to 1000. It then compares the
false-alarm probability that the normal and Chernoff thresholds really let
through at `P_fa = 10⁻⁶`, and the exact, normal, Chernoff and Bahadur–Rao
tails for ten pulses. The last section follows the running average and the
running median of `Q/I` of receiver noise, a Cauchy variable, and the
spread of 2000 averages and 2000 medians.

### `BERRY_ESSEEN_C`

The constant `C = 0.4748` of the Berry–Esseen inequality for i.i.d.
summands (Shevtsova 2011); Esseen's 1956 example shows `C ≥ 0.4097`.

### `Gamma(shape, scale=1.0)`

The Gamma law. With `scale = 1` and integer `shape = N` it is the sum of
`N` unit-exponential pulse powers (noncoherent integration), and
`Gamma(N, 1)` at `x` is `χ²(2N)` at `2x`. `cdf` and `sf` are the regularized
incomplete gamma functions and `ppf`, `isf` their inverses
(`scipy.special.gammaincinv`, `gammainccinv`), so the tails keep their
digits at `10⁻⁶` and below: `Gamma(10).isf(1e-6) = 32.710341` (half the χ²₂₀
quantile), `Gamma(100).isf(1e-6) = 154.919046`, and
`Gamma(10).cdf(10) = 0.5420703`. `sample` uses `rng.gamma`. Equivalent to
`scipy.stats.gamma(shape, scale=scale)`.

### `kolmogorov_distance(cdf_a, cdf_b, x)`

`max |F_a(x) − F_b(x)|` over the grid `x`: the Kolmogorov distance between
two distribution functions, given as callables, on a grid. On 160,001
points from −8 to 8, the standardized `Gamma(N)` sum is at distance
0.158655 from `Φ` for `N = 1`, 0.042114 for `N = 10` and 0.004205 for
`N = 1000`, where `√N` times the distance is the Edgeworth limit
`γφ(0)/6 = 0.132981`. For a sample against a law, use `ks_statistic`
(Chapter 5) or `scipy.stats.kstest`.

### `berry_esseen_bound(rho, sigma, n, c=BERRY_ESSEEN_C)`

The Berry–Esseen bound `c ρ/(σ³ √n)` on `sup |F_n − Φ|` for the
standardized sum of `n` i.i.d. terms with standard deviation `sigma` and
third absolute central moment `rho`. For unit exponentials
(`ρ = 12/e − 2 = 2.4145533`, `σ = 1`) it is 0.362533 at `N = 10` and
0.036253 at `N = 1000`, a factor tending to 8.62 above the actual distance.
For the Bernoulli(0.75) count of 1000 shots it is 0.02167 against an actual
0.01699.

### `chernoff_pfa(threshold, n_pulses)`

Chernoff's bound on `P(sum of n_pulses Exp(1) > threshold)`:
`exp(−N I(a))` with the rate function `I(a) = a − 1 − ln a` and
`a = threshold/N` (it requires `a > 1`). The bound is never below the exact
tail. Thresholds chosen from it are 0.52 dB above the exact one at `N = 10`
and 0.20 dB at `N = 100`. For one pulse at `ln 10⁶` it overstates the tail
by `e ln 10⁶ = 37.55`.

### `bahadur_rao_pfa(threshold, n_pulses)`

The Bahadur–Ranga Rao exact asymptotic for the same tail: the Chernoff
bound divided by `θ* σ_θ √(2πN) = (a − 1)√(2πN)`. At the exact `10⁻⁶`
thresholds it is 1.0680 times the true tail for `N = 10` and 1.0486 for
`N = 100`, within 7 %.

Theory: [THEORY.md, Chapter 3](THEORY.md#chapter-3--limit-theorems).

---

## Chapter 4 — Monte Carlo and Sampling

The notebook [notebooks/ch04-monte-carlo.ipynb](notebooks/ch04-monte-carlo.ipynb)
plots the inverse transforms that turn one set of uniforms into the noise
power and the envelope, compares their histograms with those of Box–Muller
noise, and shows the Box–Muller I/Q plane. It draws positions in the
infinite well from the Born density `2 sin²(πx)` by rejection, with the
accepted and rejected proposals. It repeats the worked example's twenty
brute-force runs of 10⁶ samples at `P_fa = 10⁻⁶` against the Poisson(1) law,
plots the relative error of plain Monte Carlo, and scans the scale of an
importance-sampling proposal, with the closed-form relative standard error
and the spread of repeated runs. The last section plots an AR(1) chain, its
autocorrelation and windowed `τ_int`, `τ_int` against `ρ`, and the effective
sample size of a 32-pulse clutter dwell.

### `inverse_transform(ppf, rng, n)`

`n` draws `ppf(U)` from `n` uniforms `U = rng.random(n)` in [0, 1). With
`Exponential(1).ppf` it gives the noise power `−ln(1 − U)`; `1 − U` lies in
(0, 1], so the logarithm never sees zero. Any `ppf` works, including the
`ppf` methods of `Rayleigh`, `Weibull` and `Gamma`.
`scipy.stats.sampling.NumericalInversePolynomial` builds a fast `ppf` for a
density without a closed-form inverse.

### `box_muller(rng, n, sigma=1.0)`

Two independent `N(0, σ²)` arrays `(I, Q)` from `n` uniforms `U₁` (the
radius `σ√(−2 ln(1 − U₁))`) followed by `n` uniforms `U₂` (the angle
`2πU₂`). With `sigma = 1/√2` this is the course's receiver noise: the
radius is the Rayleigh envelope, and `I² + Q² = −ln(1 − U₁)` to rounding.
For `n = 10⁵` from `default_rng(403)` the Kolmogorov–Smirnov distance of
`|z|²` from `Exp(1)` is 0.0034, inside the 99.9 % DKW radius 0.0062.
NumPy's `rng.standard_normal` is the faster production route.

### `rejection_sample(pdf, propose, proposal_pdf, m, rng, n_proposals)`

Von Neumann rejection with envelope `m · proposal_pdf ≥ pdf`: it draws
`propose(rng, n_proposals)`, then `n_proposals` uniforms, keeps each
proposal `Y` with `U m g(Y) < f(Y)`, and returns the accepted samples and
the acceptance rate (about `1/m`, or `∫pdf/m` when `pdf` is not
normalized). For the well's ground state `2 sin²(πx)` under a uniform
envelope, `m = 2` and half the proposals are kept; for `N(0, 1)` from
Cauchy proposals, `m = √(2π/e) = 1.5203` and the acceptance is 0.6577.
`scipy.stats.sampling.TransformedDensityRejection` builds the envelope
automatically.

### `importance_weight_moment(k, scale, threshold)`

`E_q[(w 1{X > T})^k]` for estimating `P(Exp(1) > T)` with samples from an
exponential of mean `s = scale`, weight `w = s e^{−x(1 − 1/s)}`: the closed
form `s^{k−1} e^{−(k − (k−1)/s) T}/(k − (k−1)/s)`, finite for
`s > (k − 1)/k`. `k = 2` gives the estimator's second moment `m₂(s)`, and
`m₂/p² − 1` is the relative variance per sample: 18.469 at the optimum,
18.482 at the Chernoff tilt `s = T`, about 10⁶ for plain sampling.

### `optimal_is_scale(threshold)`

The proposal mean `s*` that minimizes `m₂(s)`, the root of
`Tλ² − 2(T + 1)λ + 2 = 0` with `λ = 1/s`: 14.3336 at `T = ln 10⁶`.

### `importance_sampling_pfa(threshold, n_samples, rng, scale=None)`

The importance-sampling estimate of `P(Exp(1) > threshold)` from
`n_samples` inverse-transform draws of an exponential of mean `scale` (a
receiver `scale` times noisier; the default is `optimal_is_scale`), and its
standard error from the sample standard deviation of the weights. Returns
`(estimate, standard error)`. At `s*`, `10⁴` samples measure `10⁻⁶` to
4.3 %, where plain sampling would need `5.4 × 10⁴` times as many. Below
`s = ½` the variance is infinite, but the function still returns finite
numbers: only the closed form reveals the problem.

### `ar1_chain(rho, n, rng, n_chains=None)`

The AR(1) chain `x_{t+1} = ρx_t + √(1 − ρ²) ε_t`, started in its stationary
law `N(0, 1)`: one chain of `n`, or an `n_chains × n` array. All `ε` are
drawn in one call and filtered with `scipy.signal.lfilter`. Its exact
autocorrelation is `ρ^t` and `τ_int = (1 + ρ)/(2(1 − ρ))`, 9.5 at `ρ = 0.9`
and 99.5 at `ρ = 0.99`.

### `autocorrelation(x)`

The empirical autocorrelation `ρ(t)`, `t = 0 … n − 1`, of a series, by FFT
(zero-padded to `2n`) and normalized by `Σ(x − x̄)²`, so `ρ(0) = 1`.

### `autocorr_time_window(x, c=6.0)`

`(τ_int, W)`: `τ_int(W) = ½ + Σ_{t=1}^{W} ρ(t)` summed to the smallest window
`W ≥ c τ_int(W)` (Madras and Sokal 1988), or to `n − 1` if no window
qualifies. For the `ρ = 0.9` chain of 10⁵ from `default_rng(407)` it gives
`τ_int = 9.91` with `W = 60`. In this convention independent draws have
`τ_int = ½`. `emcee.autocorr.integrated_time` uses the same kind of
window, `M ≥ c τ(M)`, but on its own `τ = 1 + 2Σρ(t)`, twice this
`τ_int`, with default `c = 5`, so `c = 3` there reproduces `c = 6` here; ArviZ's `ess` estimates the
effective sample size directly.

### `integrated_autocorr_time(x, c=6.0)`

`τ_int` alone (a float), from `autocorr_time_window`; `Var(x̄) ≈ 2τ_int σ²/N`.

### `effective_sample_size(x)`

`ESS = N/(2τ_int)`: 5046 for the seed-407 chain of 10⁵. Chapter 10 uses it
for Metropolis–Hastings chains.

Theory: [THEORY.md, Chapter 4](THEORY.md#chapter-4--monte-carlo-and-sampling).

---

## Chapter 5 — Descriptive Statistics, Order Statistics and the Empirical Distribution

The notebook [notebooks/ch05-order-statistics.ipynb](notebooks/ch05-order-statistics.ipynb)
compares the spread of three noise-power estimates (the mean, the median
over `ln 2` and the MAD over `asinh ½`) over replicate samples of 1000
cells, and shows how the mean, the median and `x_(12)` of a 16-cell
reference window move when one 25 dB interferer enters it. It plots the
Fano factors of replicate photon-count experiments for coherent and thermal
light against their delta-method normal laws. It draws the empirical
distribution function of the noise sample inside its 95 % DKW band, next to
a background with 1 % of clutter 10 dB up that passes the band while its
tail at `ln 10⁶` is thousands of times too heavy. It plots the
order-statistic densities of 16 exponentials, the false-alarm curves of
OS-CFAR and CA-CFAR with simulated points, and kernel density estimates of
the noise power at three bandwidths, with the bias at the boundary and the
reflected estimate.

### `ecdf(x)`

The empirical distribution function at its jumps: the sorted sample and the
heights `i/n`, `i = 1 … n` (draw it with `plt.step(..., where="post")`).
`statsmodels.distributions.ECDF` returns a callable instead.

### `ks_statistic(x, cdf)`

The Kolmogorov–Smirnov distance `sup |F_n − F|` of the sample `x` from a
continuous distribution function `cdf`, checking both sides of every jump.
The seed-501 noise sample of 1000 cells is at 0.0213 from `Exp(1)`.
`scipy.stats.kstest` gives the same statistic with a p-value.

### `dkw_epsilon(n, level=0.95)`

The half-width `√(ln(2/(1 − level))/(2n))` of the Dvoretzky–Kiefer–Wolfowitz
band with Massart's constant, a distribution-free simultaneous confidence
band for the whole distribution function: 0.042947 at `n = 1000` and 95 %.
Halving it to 0.01 needs `n = 18445`. The band's exact coverage at
`n = 1000` is 0.9514 (`scipy.stats.kstwo`), so it is slightly conservative.

### `mad(x)`

The median absolute deviation from the median, unscaled. Multiply by
`1/Φ⁻¹(¾) = 1.4826` for the standard deviation of Gaussian data; for the
unit exponential it is `asinh(½) = 0.4812`, so `MAD/0.4812` is a robust
noise-power estimate. `scipy.stats.median_abs_deviation(x, scale="normal")`
applies the Gaussian factor.

### `fano_factor(counts)`

The sample variance (divisor `n − 1`) over the sample mean: 1 for Poisson
light, `1 + μ` for single-mode thermal light, below 1 for sub-Poissonian
light. Its delta-method standard error from 1000 windows of mean 4 is
`√(2/n) = 0.0447` for coherent light and `√(120/n) = 0.3464` for thermal
light, 7.746 times larger.

### `exp_order_stat_mean(k, n)`

`E X_(k)`, the mean of the `k`-th smallest of `n` unit exponentials, by
Rényi's representation: `Σ_{i=0}^{k−1} 1/(n − i)`. `E X_(12)` of 16 is
1.297396.

### `order_stat_pdf(x, k, n, pdf, cdf)`

The density of the `k`-th smallest of `n` i.i.d. draws with the given
`pdf` and `cdf` (callables):
`n!/((k − 1)!(n − k)!) F^{k−1}(1 − F)^{n−k} f`, with the factorials through
`gammaln`. Vectorized in `x`. Its integral against `x` reproduces
`exp_order_stat_mean`, and against `e^{−αx}` the OS-CFAR false-alarm
probability.

### `OSCFAR(n_ref=16, k=12)`

Ordered-statistic CFAR (Rohling 1983) as a `Test` on `data = (cut, ref)`:
`statistic(data)` is `x_CUT/x_(k)` of the `n_ref` reference cells,
vectorized over the leading axes of `ref` (and `cut`); `pfa(alpha)` is
`Π_{i=0}^{k−1} (n − i)/(n − i + α)` for exponential noise; `threshold(p_fa)`
solves it for `α`, 20.9542 (13.21 dB) at `10⁻⁶` for `k = 12` of 16, against
21.94 for a 16-cell CA-CFAR. `decide(data, p_fa)` returns one bool, for a
single window; for many windows compare `statistic` with `threshold`. One
25 dB interferer in the window moves `x_(12)` by 14 %, against a factor
20.8 for the cell average.

### `silverman_bandwidth(x)`

Silverman's rule of thumb for a Gaussian kernel, `1.06 s n^{−1/5}` with the
sample standard deviation `s` (divisor `n − 1`): 0.2511 for the seed-501
noise sample. It is the AMISE-optimal bandwidth only for Gaussian data.

### `kde(x, grid, h)`

The Gaussian kernel density estimate of the sample `x` at the points
`grid` with bandwidth `h`, with no boundary correction. For exponential
noise power its expectation at the boundary is `e^{h²/2} Q(h)`, 0.4137 at
`h = 0.2511` against a true density of 1; reflecting the data about zero
recovers about 0.80. Memory grows as `len(grid) × len(x)`.
`scipy.stats.gaussian_kde` and `statsmodels`' `KDEUnivariate` are the
production tools (the latter with other kernels and bandwidth rules).

Theory: [THEORY.md, Chapter 5](THEORY.md#chapter-5--descriptive-statistics-order-statistics-and-the-empirical-distribution).

---

## Chapter 6 — Point Estimation and Maximum Likelihood

The notebook [notebooks/ch06-maximum-likelihood.ipynb](notebooks/ch06-maximum-likelihood.ipynb)
splits the mean squared error of the variance estimator `Σ(xᵢ − x̄)²/d` into
variance and squared bias as the divisor `d` varies, with Monte Carlo
points, and finds the minimum at `d = n + 1`. It compares the
maximum-likelihood and moment estimators of the Rayleigh scale over 20,000
data sets with their normal limits, plots the two equations for the
Weibull shape on one data set and the two estimates of 400 data sets
against each other, and shows the log-likelihood surface of K clutter with
both estimates, the spread of repeated fits, and the moment ratio of
32-cell windows, where the moment estimator fails. The last section maps
the qubit's log-likelihood on the Bloch sphere around the
maximum-likelihood state and the radial projection, and the length of the
linear-inversion estimate over 500 repeated experiments.

### `RayleighMLE()`

An `Estimator` of the Rayleigh scale: `fit(a)` is
`σ̂ = √(Σaᵢ²/(2n))` over the last axis, so a 2-D array of data sets is
fitted in one call; `fisher(sigma, n)` is `4n/σ²`, giving the Cramér–Rao
variance `σ²/(4n)`. Its exact finite-`n` variance at `n = 100`,
`0.12484/n`, lies just below that bound because the estimator is slightly
biased (`−0.00088` at `σ = 1/√2`).

### `RayleighMoM()`

The moment estimator `σ̂ = ā√(2/π)` over the last axis: unbiased, with
`n Var = σ²(4/π − 1)` and asymptotic efficiency `1/(4(4/π − 1)) = 0.9149`.
No `fisher` (the base class raises `NotImplementedError`).

### `WeibullMLE()`

The maximum-likelihood `(shape c, scale b)` of a Weibull amplitude sample
(one 1-D data set): `fit(x)` solves the profile equation
`Σxᶜ ln x/Σxᶜ − 1/c − mean(ln x) = 0` by Brent's method on [0.05, 50],
then sets `b = (mean xᶜ)^{1/c}`. `fisher((c, b), n)` is the closed-form
2 × 2 Fisher matrix
`n [[((1 − γ)² + π²/6)/c², −(1 − γ)/b], [−(1 − γ)/b, (c/b)²]]`, whose inverse
gives `n Var ĉ → 6c²/π²`. Fixing a shape near 1.5 to ±0.05 takes 548 cells.
`scipy.stats.weibull_min.fit(x, floc=0)` is the general-purpose equivalent.

### `weibull_moment_ratio(c)`

`E[A²]/E[A]² = Γ(1 + 2/c)/Γ(1 + 1/c)²` for a Weibull law of shape `c`,
computed through `gammaln`. It decreases with `c`, which makes the moment
equation for the shape monotone.

### `WeibullMoM()`

The moment estimator of `(c, b)`: `fit(x)` solves
`mean(x²)/mean(x)² = weibull_moment_ratio(c)` for the shape, then sets
`b = x̄/Γ(1 + 1/c)`. For the course's clutter (shape 1.5, unit mean power,
500 cells) its asymptotic efficiency for `c` is 0.889.

### `KClutter(nu, mean=1.0)`

A `Distribution` of K-distributed clutter intensity: exponential speckle
times a Gamma(`ν`, `μ/ν`) texture, with density
`p(I) = (2/Γ(ν)) (ν/μ)^{(ν+1)/2} I^{(ν−1)/2} K_{ν−1}(2√(νI/μ))`. Small `ν` is
spiky and `ν → ∞` is exponential. `logpdf` and `sf` (`(2/Γ(ν))(z/2)^ν K_ν(z)`,
`z = 2√(νI/μ)`) use the scaled Bessel function `kve`, so they stay accurate
far in the tail; `cdf = 1 − sf`; `moment(k)` is
`μᵏ k! Γ(ν + k)/(Γ(ν) νᵏ)`, which at `ν = μ = 1` gives 1, 4, 36 and 576;
`var` is 3 there. `sample` draws the `n` texture values, then the `n`
speckle values.

### `KMoM()`

The moment estimator of K clutter: `fit(i)` returns
`(ν̂, μ̂) = (1/(m₂/(2m₁²) − 1), m₁)` over the last axis. It is negative or
infinite whenever `m₂ ≤ 2m₁²`, which happens in a fraction 0.024 of 32-cell
windows at `ν = 1`. Its delta-method variance there is `n Var ν̂ = 60`,
against 4.962 for the MLE: an efficiency of 0.083.

### `KMLE()`

The maximum-likelihood `(ν, μ)` of K clutter for one 1-D data set:
Nelder–Mead on `(ln ν, ln μ)` of the summed `KClutter.logpdf`, started from
the moment estimate, or from `ν = 1` when that lies outside (0.05, 50). On
the worked example's 1000 cells (`default_rng(604)`) it returns
`ν̂ = 1.146`, `μ̂ = 0.957`, where the moment estimator gives 1.371.

### `linear_inversion_bloch(k_up, shots)`

Linear-inversion tomography: `rᵢ = 2kᵢ/N − 1` from the up-counts along `x`,
`y`, `z` (`shots` each; leading axes allowed). It is unbiased with
`N · MSE = Σ(1 − rᵢ²)`, but it can leave the Bloch ball: for the running
state at 1000 shots per axis it does so with probability 0.5189, and the
worked example's counts (930, 524, 769) give `|r| = 1.0156`, a density
matrix with eigenvalue −0.0078. Use `bloch_mle` instead.

### `bloch_mle(k_up, shots)`

The maximum-likelihood Bloch vector in the ball `|r| ≤ 1` from up-counts
along `x`, `y`, `z` (one experiment). It equals linear inversion inside the
ball; otherwise it is the maximum on the sphere, by Nelder–Mead in
`(θ, φ)` started at the radial projection, and it is not the radial
projection itself. For the counts (930, 524, 769) it returns
`(0.851, 0.046, 0.523)`; over 500 repeated experiments its `N · MSE` is
1.727 against 1.973 for linear inversion. Qiskit Experiments' state
tomography fitters and QuTiP handle multi-qubit states.

Theory: [THEORY.md, Chapter 6](THEORY.md#chapter-6--point-estimation-and-maximum-likelihood).

---

## Chapter 7 — Fisher Information and the Cramér–Rao Bound

The notebook [notebooks/ch07-cramer-rao.ipynb](notebooks/ch07-cramer-rao.ipynb)
computes the Fisher information of one shot of the running qubit along
`z`, `x` and `y`, and sums the exact error of the polar-angle estimator
over the binomial law to show it within 0.16 % of `1/N` at `θ = π/3`. It
draws the spectra of the 10 μs rectangular pulse and the 1 MHz chirp, plots
their rms bandwidths against the sample rate with the edge formula
`√(f_s ln 2/(π²τ))`, and sweeps the SNR of the global delay and Doppler
estimators to show the threshold below which they leave the bound by
orders of magnitude. The last section compares product and GHZ states for
phase estimation, `1/√N` against `1/N`, and draws the folding of the GHZ
estimate outside `|Nφ| < π/2`.

### `BornAngleMLE()`

An `Estimator` for the Bloch polar angle from `z`-basis shots, with
`p = cos²(θ/2)`. `fit((k, n))` returns `θ̂ = 2 arccos √(k/n)` (elementwise
in `k`); `fisher(theta, n)` returns `n`, since one shot carries one unit of
information about `θ` for every `θ` in `(0, π)`. At `θ = π/3` and
`N = 1000` the bound's standard deviation is 0.03162 rad, and the exact
estimator has rms error 0.03165 rad and bias −0.0003 rad.

### `rect_pulse(duration, fs)`

A rectangular pulse of `round(duration·fs)` unit complex samples (duration
in s, `fs` in Hz): 40 samples for 10 μs at 4 MHz.

### `lfm_chirp(bandwidth, duration, fs)`

A linear FM chirp sweeping `bandwidth` (Hz) over `duration` (s), sampled at
`fs` and centred in time, so its instantaneous frequency is 0 at mid-pulse.
The radar course's `lfm_chirp` builds the same waveform.

### `rms_bandwidth(s, fs, nfft=None)`

The rms bandwidth `β` (Hz) of the band-limited pulse `s` about its spectral
centroid, from an `nfft`-point FFT (default `len(s)`; the course pads to
255 points at 4 MHz). The rectangular pulse gives 167.59 kHz, which matches
`√(f_s ln 2/(π²τ))` and grows by `√2` at 8 MHz: its bandwidth lives in the
edges. The 1 MHz chirp gives 328.87 kHz, its sweep adding 283 kHz in
quadrature, 2 % short of `B/√12`.

### `crb_time_delay(beta_rms, snr)`

The Cramér–Rao bound (s²) on a delay with unknown amplitude and phase,
`1/(8π² β² SNR)`, with `SNR = E/σ²` the matched-filter output SNR (linear).
For the chirp at 20 dB it is a range accuracy of 5.13 m, inside a 150 m
resolution cell.

### `crb_frequency(n, snr, dt)`

The Rife–Boorstyn bound (Hz²) on the frequency of a complex tone of unknown
amplitude and phase from `n` samples at spacing `dt`, per-sample SNR
`A²/σ²`: `3/(2π² dt² SNR n(n² − 1))`. For 32 pulses at 1 kHz and 0 dB per
pulse it is 4.642649544 Hz², a standard deviation of 2.155 Hz.

### `time_delay_mle(x, s, fs, upsample=4)`

The global maximum-likelihood delay (s) of the replica `s` in each row of
`x`, on a circular FFT grid of `x.shape[1]` points with `s` at lag 0:
correlate, take the peak on a ×`upsample` grid, refine by Newton's method
on the band-limited correlation. Below threshold its error is set by
outliers: at 13.18 dB the mean-squared error is 36 (rectangular pulse) and
39 (chirp) times the bound. The chirp reaches its bound by 20 dB, the
rectangular pulse only near 30 dB.

### `tone_frequency_mle(x, dt, upsample=16)`

The maximum-likelihood frequency (Hz) of a complex tone in each row of `x`:
the peak of a ×`upsample` zero-padded periodogram, refined by Newton's
method, unambiguous over one band `1/dt`. Over 32 pulses at 1 kHz it meets
the bound at 0 dB per pulse and above; at −20 dB per pulse its rms error
approaches that of a uniform guess, `PRF/√12 = 288.7 Hz`.
`scipy.signal.periodogram` and `scipy.optimize` give a production version.

### `ToneFrequencyMLE(dt, snr)`

`tone_frequency_mle` as an `Estimator` for one record: `fit(record)` returns
the frequency (Hz), `fisher(theta, n)` the inverse of
`crb_frequency(n, snr, dt)`. A noiseless 230 Hz record returns 230 Hz to
`10⁻⁹`.

### `phase_fisher(n_qubits, state="product")`

The classical Fisher information about a phase per repetition at the
optimal working point: `N` for `N` unentangled qubits (`"product"`, the
standard quantum limit) and `N²` for a GHZ state (`"ghz"`, the Heisenberg
limit); any other `state` raises `ValueError`. With `N = 10` and 100
repetitions the bounds are 0.03162 and 0.01000 rad. The GHZ gain is local:
the phase is defined only modulo `2π/N`.

Theory: [THEORY.md, Chapter 7](THEORY.md#chapter-7--fisher-information-and-the-cramérrao-bound).

---

## Chapter 8 — Hypothesis Testing and Detection

The notebook [notebooks/ch08-detection.ipynb](notebooks/ch08-detection.ipynb)
draws the power of a radar cell under noise alone, a steady target and a
Swerling 1 target at 13.18 dB, with the Neyman–Pearson threshold 13.8155
and Monte Carlo detection rates of 0.90 and 0.53. It plots ROC curves with
their areas, detection curves with the 7.96 dB fluctuation loss, and the
probability that an alarm is a target against the prior. It checks that
CA-CFAR holds `P_fa = 10⁻³` over a 40 dB spread of noise power while a fixed
threshold does not, and plots the 2.01 dB CFAR loss. It analyses a Bell
experiment with visibility 0.9 naively and with the Hoeffding test, and
ends with the look-elsewhere effect of a 32 × 1000 range–Doppler map.

### `albersheim_snr_db(p_d, p_fa, n=1)`

Albersheim's empirical single-pulse SNR (dB per pulse) for a steady target
with `n` noncoherently integrated pulses, within its stated 0.2 dB of the
exact result. For `P_d = 0.9`,
`P_fa = 10⁻⁶` it gives 13.115 dB against the exact 13.183 dB of
`required_snr_db`. The same formula is the radar course's
`albersheim_snr_db`.

### `SquareLawDetector(noise=1.0)`

The Neyman–Pearson test for a target of unknown phase in complex noise of
power `noise`, as a `Test`: `statistic(z)` is `|z|²` (vectorized),
`threshold(p_fa)` is `−noise · ln p_fa` (13.8155 for `10⁻⁶` and unit
noise), and `decide(z, p_fa)` compares them. The threshold does not depend
on the SNR, so the test is uniformly most powerful. A steady target needs
13.183 dB for `P_d = 0.9`, a Swerling 1 target 21.14 dB.

### `ca_cfar_alpha(n_ref, p_fa)`

The cell-averaging CFAR multiplier `α = N(P_fa^{−1/N} − 1)`: 21.94 for
`N = 16` at `10⁻⁶`, against `ln 10⁶ = 13.8155` when the noise power is
known.

### `CACFAR(n_ref)`

Cell-averaging CFAR, the generalized likelihood-ratio test for an
exponential cell under test with unknown noise power, as a `Test` on
`data = (cut, ref)`: `statistic` is `cut/mean(ref)` (vectorized over
leading axes, reference cells on the last axis), `threshold(p_fa)` is
`ca_cfar_alpha(n_ref, p_fa)`. Its false-alarm rate does not depend on the
noise power (0.00097 measured against a design `10⁻³` over 200000 cells
spread over 40 dB). For a Swerling 1 target at `P_d = 0.9`, `N = 16` costs
2.01 dB against known noise.

### `CHSHTest(n_trials)`

A Bell (CHSH) test valid for every local model, memory included, as a
`Test` on `data = (pair, product)`: per trial, the index 0–3 of the setting
pair, drawn uniformly at random, and the product `AB = ±1`. `statistic` is
`X̄ = mean(4 c·AB)` with the signs `SIGNS = (+1, −1, +1, +1)`;
`threshold(p_fa)` is `2 + √(32 ln(1/p_fa)/n)` from Hoeffding's inequality
(2.470 at `10⁻³` and 2.694 at five sigma for 1000 trials); `p_value(data)`
is the bound `exp(−n t²/32)` with `t = X̄ − 2`. For the running singlet
with `V = 0.9` and 1000 trials it gives `p ≤ 9.5 × 10⁻⁴`.

### `chsh_estimate(data)`

The naive CHSH analysis: `Ŝ = Σ c_ij Ê_ij` from the four per-setting mean
products, and its Gaussian standard error `√(Σ(1 − Ê²)/n_ij)`, returned as
`(Ŝ, se)`. On the run above it gives `Ŝ = 2.481 ± 0.099`, a z-score of 4.86
and a Gaussian p-value of `5.8 × 10⁻⁷`. The standard error is right; the
Gaussian tail and the independence of trials are what a local model need
not respect, so `CHSHTest` is the valid test.

### `look_elsewhere(p_local, m)`

The global p-value `1 − (1 − p)^m` of the most significant of `m`
independent tests, evaluated with `log1p`/`expm1` so that tiny `p` keep
their digits. A 32000-cell map at `P_fa = 10⁻⁶` raises a false alarm in
3.15 % of dwells; a local five-sigma excess found by scanning it is a
2.36-sigma result. For multiple-testing corrections in general,
`statsmodels.stats.multitest.multipletests` implements Bonferroni and its
refinements.

Theory: [THEORY.md, Chapter 8](THEORY.md#chapter-8--hypothesis-testing-and-detection).

---

## Chapter 9 — Confidence Intervals and Resampling

The notebook [notebooks/ch09-confidence-intervals.ipynb](notebooks/ch09-confidence-intervals.ipynb)
draws seeded intervals for the noise power of 16 CFAR reference cells from
the exact `χ²(32)` pivot and from the percentile bootstrap, and counts their
misses: 95.4 % coverage against 90.9 %, with the bootstrap missing mostly
on the high side. It plots the exact coverage of the Wald, Wilson and
Clopper–Pearson intervals for the qubit's spin-up fraction along `x`
against `n` (the drop from 94.2 % to 79.5 % between 43 and 44 shots) and
against `p`, and the upper limits after a million alarm-free cells. It
draws the profile likelihood of a photon signal over a dark-count
background with its Wald approximation and their exact coverage, and ends
with the bootstrap of a sample maximum, which never covers the truth.

### `WaldInterval()`

The naive binomial interval `p̂ ± z√(p̂(1 − p̂)/n)` as an `IntervalMethod`:
`interval((k, n), level=0.95)` returns `(lo, hi)`, NumPy scalars for a
scalar `k` and arrays elementwise in `k`. Its coverage collapses near
`p = 0` or 1 and oscillates with `n`: at `p_x = 0.9330` it covers 94.2 % at
`n = 43` and 79.5 % at `n = 44`, its lowest coverage for `p` in `[0.001, 0.999]` at `n = 50` is 4.9 % (and it tends to 0 as `p → 0`), and
for `k = 0` it returns `[0, 0]`. Kept as the cautionary example; the fixes
are `WilsonInterval` and `ClopperPearsonInterval`.

### `WilsonInterval()`

Wilson's score interval, the `p` with `|k/n − p| ≤ z√(p(1 − p)/n)`, centred
at `(p̂ + z²/2n)/(1 + z²/n)`; `data = (k, n)`, elementwise in `k`. For
`k = 940` of 1000 it is `[0.9235, 0.9531]`; its lowest coverage for `p` in
`[0.001, 0.999]` (steps of 0.001) at `n = 50` is 86.1 %; between those grid points,
near the edges, it dips lower. For `k = 0` of `10⁶` its upper end is `3.841 × 10⁻⁶`.
`statsmodels.stats.proportion.proportion_confint(method="wilson")` is the
production equivalent.

### `ClopperPearsonInterval()`

The exact binomial interval from Beta quantiles,
`[B(α/2; k, n − k + 1), B(1 − α/2; k + 1, n − k)]`, with ends 0 and 1 for
`k = 0` and `k = n`; `data = (k, n)`, elementwise in `k`. Its coverage is
at least the nominal level for every `p` (never below 0.95 at `n = 50`).
After a million alarm-free cells its upper limit is `3.69 × 10⁻⁶`, close
to `ln(40)/n`. `proportion_confint(method="beta")` in statsmodels computes
the same interval.

### `binomial_coverage(method, n, p, level=0.95)`

The exact coverage of any binomial `IntervalMethod` at each `p` (an array):
the binomial probability of the `k` whose interval contains `p`. No Monte
Carlo is needed; at `p_x` and `n = 1000` Wald, Wilson and Clopper–Pearson
cover 0.9438, 0.9505 and 0.9572.

### `ExponentialMeanInterval()`

The exact pivot interval for the mean `μ` of exponential data, from
`2n x̄/μ ~ χ²(2n)`; `interval(sample, level)` works over the last axis, so
a stack of samples gives arrays. For 16 reference cells the interval is
`x̄ × [0.6467, 1.7495]`, −1.89 dB to +2.43 dB, and it covers 95.4 % of
1000 seeded data sets.

### `OnOffProfileInterval(tau)`

The profile-likelihood interval for a signal rate `s ≥ 0` over a background
`b`, with `n_on ~ Poisson(s + b)` and `n_off ~ Poisson(τ b)`;
`data = (n_on, n_off)`, elementwise. `b_hat(s, n_on, n_off)` is the
background that maximizes the likelihood at fixed `s` (a quadratic root),
`profile(s, n_on, n_off)` the profile log-likelihood up to constants, and
`interval` solves `2(ℓ_p(ŝ) − ℓ_p(s)) = χ²₁(level)` (3.841 at 95 %) by
bisection, with lower end 0 when `s = 0` is inside; the upper bracket starts
ten standard errors above `ŝ` and doubles until it holds the end, so large
counts are handled too. For `τ = 5`,
`n_on = n_off = 6` it returns `[0.977, 11.015]`, where the Wald interval is
`[−0.096, 9.696]`; its coverage stays within 1.5 points of 0.95 for `s = 4`
and 10. At the boundary `s = 0` the asymptotic law is the mixture
`½χ²₀ + ½χ²₁` (Exercise 5).

### `BootstrapInterval(rng, n_boot=1000, stat=np.mean)`

The percentile bootstrap of `stat` over the last axis, vectorized over
leading axes; it draws all resample indices in one `rng.integers` call of
shape `data.shape[:-1] + (n_boot, n)`. It is right to first order for
smooth statistics, undercovers for small skewed samples (90.9 % for the
mean of 16 exponential cells) and fails outright for the sample maximum,
whose percentile interval never contains `θ`. `scipy.stats.bootstrap`
offers the bias-corrected (BCa) interval.

Theory: [THEORY.md, Chapter 9](THEORY.md#chapter-9--confidence-intervals-and-resampling).

---

## Chapter 10 — Bayesian Inference

The notebook [notebooks/ch10-bayesian-inference.ipynb](notebooks/ch10-bayesian-inference.ipynb)
updates a Beta posterior on the qubit's `p_z` after 10, 100 and 1000 shots,
and compares the credible interval with the Wilson interval at
`n = 1000` and with Clopper–Pearson at `n = 10`, where the Jeffreys interval
covers only 92.4 % of experiments. It shows that a uniform Bloch angle is the
Jeffreys prior `Beta(½, ½)`, updates a Gamma posterior on 50 windows of
photon counts and draws the negative-binomial predictive law. It infers the
Rabi frequency on a grid and with four Metropolis–Hastings chains, with
their traces, `τ_int`, effective sample size and `R̂`, and ends with the
10 MHz alias, which a single chain never sees.

### `Beta(a, b)`

The Beta law, the conjugate prior and posterior of a Bernoulli probability,
as a `Distribution`: `pdf`, `cdf` and `sf` (regularized incomplete beta),
`ppf` and `isf`, `sample(rng, n)` (`rng.beta`), `mean` `a/(a + b)` and
`var`. `scipy.stats.beta` is the general implementation.

### `beta_binomial_update(a, b, k, n)`

The conjugate update `Beta(a, b) → Beta(a + k, b + n − k)`, returned as the
pair of new parameters. The running qubit's 751 ups in 1000 shots turn the
Jeffreys prior into `Beta(751.5, 249.5)`, with mean 0.750749; one batch
update equals 1000 one-shot updates.

### `gamma_poisson_update(alpha, beta, counts)`

The conjugate update of a `Gamma(shape α, rate β)` prior on a Poisson mean:
`Gamma(α + S, β + n)` for `n` counts with sum `S`. `Gamma(½, 0)` is the
improper Jeffreys prior. Note the convention: the course's `Gamma` class
takes a scale, so the posterior is `Gamma(α + S, 1/(β + n))`. The photon
counts of the running data set, `S = 184` in 50 windows, give
`Gamma(184.5, rate 50)` with mean 3.69 and 95 % interval `[3.1767, 4.2411]`.

### `JeffreysInterval()`

The equal-tailed credible interval of the Jeffreys posterior
`Beta(k + ½, n − k + ½)`, as an `IntervalMethod` on `data = (k, n)`,
elementwise in `k`, so `binomial_coverage` can evaluate its frequentist
coverage. For `k = 751` of 1000 it is `[0.7235, 0.7771]`, within
`2.4 × 10⁻⁴` of the Wilson interval; for `k = n = 10` its lower limit is
0.783, against 0.692 for Clopper–Pearson. `proportion_confint(method="jeffreys")`
in statsmodels is the same interval.

### `rabi_probability(t, f, a=0.95, b=0.02)`

The Rabi oscillation of the running scan, `P_up(t) = a sin²(πft) + b`,
with `t` in μs and `f = Ω/2π` in MHz. At the scan's times `t = 0.1k μs`,
`f` and `10 MHz − f` give identical probabilities: the alias of the
chapter's last example.

### `metropolis_hastings(logpost, x0, step, n, rng)`

Random-walk Metropolis on a scalar: proposals `x + step·ε` with
`ε ~ N(0, 1)`, accepted when `ln U < ln π(y) − ln π(x)`; per step it draws
one normal, then one uniform. `logpost` may return `−inf` outside the
prior's support. Returns `(chain of n states, acceptance rate)`. On a
Gaussian target the acceptance is `(2/π) arctan(2σ/s)`, 0.44 at the
optimal one-dimensional step `2.4σ`. On the Rabi posterior four chains of
5000 steps, after 1000 steps of burn-in each, have a mean `τ_int` of 2.06
and a summed effective sample size of 3903 of the 16000 kept
draws. For multidimensional work, `emcee` and PyMC are the usual tools,
and ArviZ computes the diagnostics.

### `gelman_rubin(chains)`

The potential scale reduction `R̂ = √(((n − 1)/n · W + B/n)/W)` of `m`
chains of equal length (rows): `W` the mean within-chain variance, `B/n` the
variance of the chain means. The four Rabi chains give 1.0020. A single
chain trapped in one mode of the aliased posterior, split in two, gives
1.0000; a second chain started in the other mode exposes the problem with
`R̂ ≈ 7000`. It can prove non-convergence, never convergence.
`arviz.rhat` implements the rank-normalized split version.

Theory: [THEORY.md, Chapter 10](THEORY.md#chapter-10--bayesian-inference).

---

## Chapter 11 — Least Squares, Model Fitting and Spectral Estimation

The notebook [notebooks/ch11-least-squares-spectra.ipynb](notebooks/ch11-least-squares-spectra.ipynb)
fits a parabola in dB to a measured `sinc²` antenna pattern and shows, over
4000 replicas, the noncentral `χ²` of the misfit, a test that catches the
wrong model in only 22 % of experiments, and a beamwidth biased by 3.2
standard deviations. It fits a constant to Poisson counts by maximum
likelihood and by Pearson's and Neyman's `χ²` across a range of means,
with their closed-form limits. It fits the Rabi scan by iteratively
reweighted least squares, plots the model's weights and the Pearson `X²` of
400 simulated scans against `χ²(38)`. The spectral half shows periodogram
ordinates of white noise that stay exponential at any length, the Bartlett
and Welch averages of one record, and the leakage of 40 dB clutter into the
250 Hz Doppler bin with a rectangular and a Hann window.

### `linear_fit(X, y, sigma)`

Weighted least squares by QR of the whitened design (`sigma`: a scalar or
one value per point), avoiding the squared condition number of the normal
equations. Returns `(beta, cov, chi2_min)` with `cov = (XᵀWX)⁻¹` and
`chi2_min` the sum of squared whitened residuals. The antenna-pattern fit
gives `χ²_min = 24.46` on 22 degrees of freedom, `p = 0.324`, although the
model is wrong (noncentrality `λ = 6.23`). `numpy.linalg.lstsq`,
`scipy.optimize.curve_fit` and statsmodels' `WLS` are the general tools.

### `rabi_model(t, theta)`

`rabi_probability` with the parameters as one vector `θ = (f, A, B)` (MHz,
contrast, offset).

### `rabi_jacobian(t, theta)`

The derivatives `∂P/∂(f, A, B)` of `rabi_model`, one row per time: the
Jacobian of the Gauss–Newton steps in `fit_rabi`.

### `fit_rabi(t, k, n, theta0, iters=50)`

The binomial maximum-likelihood estimate of `(f, A, B)` from up-counts `k`
of `n` shots at times `t`, by iteratively reweighted least squares:
Gauss–Newton with the model's weights `n/(p(1 − p))` recomputed at each
iterate (Fisher scoring), until the steps vanish.
Returns `(θ̂, inverse Fisher information at θ̂)`. On the running scan,
`f = 0.50053 ± 0.00093 MHz`; an unweighted fit keeps only 82 % of the
information on `f` and 39 % on `B`. With `iters=0` it returns the inverse
Fisher information at `theta0`. statsmodels' `GLM` with a binomial family does the same
for generalized linear models.

### `pearson_chi2(k, n, p)`

Pearson's `X² = Σ(k − np)²/(np(1 − p))` of binomial counts against model
probabilities, asymptotically `χ²(n_points − n_params)` at the maximum
likelihood. The running scan gives 55.2 on 38 degrees of freedom,
`p = 0.035`; over 400 simulated scans 5 % fail the 5 % test, as they should.

### `periodogram(x, fs=1.0, window=None)`

The two-sided periodogram of a complex record over the last axis,
`|Σ w x e^{−i2πfn}|²/(fs Σw²)`, a density whose mean is the noise power
over `fs`. Returns `(frequencies, values)` in FFT order. For complex white
noise each ordinate is `S·Exp(1)` whatever the length: variance 1 at
`N = 32` and at `N = 1024`. `scipy.signal.periodogram` is the general
version.

### `hann(nn)`

The periodic Hann window `sin²(πn/N)`, the one `scipy.signal.welch` uses.
Its equivalent noise bandwidth is 1.5 bins, and at 50 % overlap adjacent
segments are correlated by `ρ(1) = (1/6)² = 1/36`.

### `welch_psd(x, nperseg, fs=1.0, window="hann", overlap=0.5)`

Welch's estimate: the average of windowed periodograms of segments of
length `nperseg` starting every `nperseg(1 − overlap)` samples; `window`
is `"hann"`, `None` (rectangular) or an array. `window=None, overlap=0`
is Bartlett's method, with variance `1/32` for 32 segments; Hann at 50 %
overlap gives 0.01674 with 63 segments of an 8192-sample record. It equals
`scipy.signal.welch` (Hann, 50 %, two-sided, no detrending) to `10⁻¹²`.

### `gaussian_clutter_cov(n_pulses, prf, sigma_f, cnr)`

The pulse-to-pulse covariance of clutter with a Gaussian Doppler spectrum
of standard deviation `sigma_f` (Hz) and power `cnr` relative to the noise,
`cnr·exp(−2π²σ_f²τ²)`, plus unit white noise. The running dwell has 32
pulses at 1 kHz, `σ_f = 10 Hz` and a clutter-to-noise ratio of 40 dB.

### `expected_periodogram(cov, window=None)`

The exact expected periodogram (`fs = 1`, FFT bin order) of a zero-mean
complex Gaussian record with covariance `cov`: the true spectrum smoothed
by the window's kernel, leakage included. For the clutter dwell the 250 Hz
bin is 24.4 dB above the noise with a rectangular window and 0.2 dB with
Hann, whose clutter leakage falls to −14.3 dB at a cost of 1.1 dB in the
peak bin. The average of 4000 range gates matches it in all 32 bins.

Theory: [THEORY.md, Chapter 11](THEORY.md#chapter-11--least-squares-model-fitting-and-spectral-estimation).

---

## Chapter 12 — Sequential Inference: The Kalman Filter and Sequential Tests

The notebook [notebooks/ch12-kalman-sequential.ipynb](notebooks/ch12-kalman-sequential.ipynb)
tracks the running aircraft for 100 scans, plots the filter's errors
against its own `±2σ`, and shows its covariance settling to the DARE
solution, an α–β filter with `α = 0.181` that turns 50 m measurements into a
21.3 m track. It runs 500 Monte Carlo runs each of filters whose `q` is
right, 100 times too small and 100 times too large, plots their
run-averaged NEES against the 95 % band, and tabulates the single-run NIS
test. It draws SPRT sample paths for the qubit and the exact operating
characteristic and expected sample size against `p`, plots the false-alarm
probability of a z-test checked after every shot against the horizon, and
ends with the posterior on the Bloch sphere after 30, 90 and 900 shots.

### `cv_model(T, q, sigma_r)`

The one-dimensional constant-velocity model, state (range in m, range rate
in m/s), with continuous white-noise acceleration of spectral density `q`
(m²/s³) and range measurements of standard deviation `sigma_r` (m) every
`T` (s). Returns `(F, H, Q, R)` with `F = [[1, T], [0, 1]]`,
`Q = q[[T³/3, T²/2], [T²/2, T]]`, `H = [1, 0]`, `R = σ_r²`. The radar
course's tracking chapter uses the discrete white-acceleration model
instead, whose `q` means something different.

### `KalmanFilter1D(F, H, Q, R, x0, P0)`

A linear Kalman filter, recursive Bayes for `x_k = F x_{k−1} + w`,
`z_k = H x_k + v`, as an `Estimator` with state mean `x` and covariance
`P`. `predict()` propagates them; `update(z)` absorbs a measurement with
the Joseph-form covariance update, which keeps `P` symmetric and positive
semidefinite for any gain, and returns the innovation and its covariance
`(ν, S)`; `fit(zs)` predicts and updates for each measurement and returns
`(states, covariances, NIS)`, one per measurement. On the aircraft it
matches the conditioning of the 102-dimensional joint Gaussian of the
final state and the 100 measurements to `10⁻⁶ m`, and its `P` reaches the steady state (`scipy.linalg.solve_discrete_are`):
gains `α = 0.1813`, `β = 0.0181`, filtered standard deviation 21.29 m.
A prior of 500 m meeting one 50 m measurement leaves 49.752 m. FilterPy's
`KalmanFilter` is the usual production class.

### `chi2_band(dof, runs, level=0.95)`

The two-sided acceptance band for the average of `runs` independent
`χ²(dof)` values, the NEES and NIS consistency tests: `[1.829, 2.179]` for
the 500-run average NEES with 2 degrees of freedom. `chi2_band(100, 1)`
divided by 100 gives the band for one run's time-averaged NIS over 100
scans, `[0.742, 1.296]`.

### `SPRT(p0, p1, alpha, beta)`

Wald's sequential probability ratio test for a Bernoulli probability,
`H₀: p = p0` against `H₁: p = p1 > p0`, with nominal error rates `alpha`
and `beta`, as a `Test`. Attributes: the log-likelihood-ratio steps `up`
(`ln(p1/p0)`) and `down` (`ln((1 − p1)/(1 − p0))`) and the thresholds
`lower = ln(β/(1 − α))` and `upper = ln((1 − β)/α)`. `statistic(data)` is
the log-likelihood ratio of 0/1 outcomes, `threshold(p_fa)` the upper
threshold for that size; `run(data)` returns `(decision, n)` with 1 for
`H₁`, 0 for `H₀` and `None` if the data end first; `wald_asn(p)` is Wald's
approximate expected sample size at `p0` or `p1`; `exact(p, nmax=3000)`
propagates the law of the up-count and returns
`(P(accept H₁), E[N], P(N > nmax))`. `decide(data, p_fa=None)` overrides
the base class's fixed-sample rule with the sequential decision: true when
`run` stops by accepting `H₁` (with `p_fa` setting the upper threshold,
`alpha` by default). For the qubit, `SPRT(0.5, 0.75, 0.01,
0.01)` has exact error rates 0.0082 and 0.0077 and expected sample sizes
33.4 and 36.1 shots (Wald 31.31 and 34.43), against 80 shots for the best
fixed-`n` test, and 82.6 shots at `p = 0.625`.

### `repeated_test_size(n_max, z_crit)`

The exact false-alarm probability of a one-sided z-test on fair coin flips
checked after every flip up to `n_max` (optional stopping), by propagating
the law of the up-count with the rejected paths removed. At the 1 % level
it is 0.0796 for 100 flips and 0.1339 for 1000.

### `bloch_log_likelihood(theta, phi, counts, shots)`

The log-likelihood of pure states at polar angle `theta` and azimuth `phi`
(arrays, broadcast) given up-counts along `x`, `y`, `z` out of `shots`
(three numbers each). The counts are sufficient, so a grid posterior from
it equals the shot-by-shot sequential update. For THEORY's 300 shots per
axis, the posterior widths are 0.0411 rad in `θ` and 0.0659 rad in `φ`,
matching the Fisher information, and the posterior mean Bloch vector has
`|r| = 0.9975`, inside the ball.

Theory: [THEORY.md, Chapter 12](THEORY.md#chapter-12--sequential-inference-the-kalman-filter-and-sequential-tests).

---

## The shared core

The top of [`statkit.py`](statkit.py) defines four abstract base classes.
Every law, estimator, test and interval in the chapters above subclasses
one of them, so code written against the interface (a coverage simulation,
a ROC curve, a Monte Carlo of an estimator's variance) works with any of
them. THEORY.md's preamble lists what each is used for.

### `Distribution`

A univariate probability law. Subclasses implement `pdf(x)` (the density,
or the mass function for discrete laws), `cdf(x)`, `sample(rng, n)`,
`mean()` and `var()`. The base class supplies `pmf(k)` (the same as
`pdf`), `logpdf(x)` (the log of `pdf`, −∞ where it is zero, without a
warning), `sf(x) = 1 − cdf(x)` and `std()`. Every concrete law except
`BornOutcomes` and `Swerling` overrides `sf` with a form that keeps its
digits at `P_fa = 10⁻⁶` and below, where `1 − cdf` would lose them;
`Rayleigh`, `Exponential`, `Weibull`, `Gamma` and `Beta` also offer the
quantile functions `ppf(q)` and `isf(q)`. The same
interface plays the role `scipy.stats`'s frozen distributions play in
production code, and the chapters check against them.

### `Estimator`

`fit(data)` returns the estimate (a scalar or an array); `fisher(theta, n)`
returns the Fisher information of `n` observations at `theta` where it has
a closed form, and raises `NotImplementedError` otherwise. A Monte Carlo of
`fit` over seeded data sets, compared with `1/fisher(theta, n)`, is the
efficiency check that Chapters 6 and 7 run for every estimator.

### `Test`

A binary test: `statistic(data)`, `threshold(p_fa)` (the threshold whose
false-alarm, or type I error, probability is `p_fa`) and
`decide(data, p_fa)`, which declares H₁ when the statistic exceeds the
threshold. The Neyman–Pearson square-law detector, CA- and OS-CFAR and the
CHSH test share it; the SPRT shares `statistic` and `threshold` and
overrides `decide` with its sequential rule. `decide` takes one data set
(one window, for CFAR) at a time.

### `IntervalMethod`

`interval(data, level=0.95)` returns `(lo, hi)` with nominal two-sided
coverage `level`. The Wald, Wilson, Clopper–Pearson, Jeffreys,
exponential-mean, profile-likelihood and bootstrap intervals implement it.
The four binomial ones (Wald, Wilson, Clopper–Pearson, Jeffreys) take
`data = (k, n)`, which is what lets `binomial_coverage` compare their exact
coverage with one loop.
