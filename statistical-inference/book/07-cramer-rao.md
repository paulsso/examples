# Chapter 7 — Fisher Information and the Cramér–Rao Bound

[Chapter 6](06-maximum-likelihood.md) built estimators: the mean of a noise power, the
maximum-likelihood scale of a Rayleigh envelope, the Bloch vector of a
qubit from its up-counts. Comparing them leaves the question every
experimenter eventually asks: is there a better estimator still, or have
I squeezed the data dry? A radar engineer asks it of a range: is 5 m the
best this pulse can do at this signal-to-noise ratio? A quantum
experimenter asks it of a phase: does a thousand shots buy 0.03 rad
because of my analysis or because of nature?

This chapter answers with a number computed from the model alone, before
any estimator is chosen. The *Fisher information* `I(θ)` measures how
sharply the probability of the data responds to the parameter, and its
inverse bounds the variance of every unbiased estimator: the
*Cramér–Rao bound*. If the likelihood is a landscape and the
maximum-likelihood estimate its summit, the Fisher information is the
sharpness of the peak, and the bound is a speed limit set by the data that
no processor can break.

After the chapter you can compute the Fisher information of a
measurement, state the bound for one parameter or several and say what an
unknown nuisance parameter costs, derive the radar formulas for delay and
Doppler accuracy, recognize the *threshold* below which real estimators
leave the bound by orders of magnitude, and explain the standard quantum
limit `1/√N` and the Heisenberg limit `1/N`. Every number is printed and
checked by `book/examples/ch07.py` through the course module
`statkit.py`; the notebook `notebooks/ch07-cramer-rao.ipynb` plots the
spectra, threshold curves and phase-estimation scalings described here.
The bound returns later: [Chapter 9](09-confidence-intervals.md) turns `1/√(nI)` into the Wald interval,
[Chapter 11](11-least-squares-spectra.md) finds the Fisher matrix of a linear model in its normal
equations, and the Kalman filter of [Chapter 12](12-kalman-sequential.md) carries an inverse Fisher
matrix as its covariance.

## 7.1 Score and Fisher Information

Before bounding anything we need to say how much a measurement tells us
about a parameter. This sub chapter defines the score and its variance,
the Fisher information, and how it adds and transforms.

### 7.1.1 The Score and Its Variance

The Fisher information is built from one random variable, the slope of
the log-likelihood.

#### The Score and the Information

A model is a family of densities `p(x; θ)`. For a fixed observation `x`,
the same expression read as a function of `θ` is the *likelihood*, and
`ℓ(θ) = ln p(x; θ)` the *log-likelihood* ([Chapter 6](06-maximum-likelihood.md)). The *score* is its
slope,

    u(θ; x) = ∂ ln p(x; θ)/∂θ = (∂p/∂θ)/p.

It depends on the data, so it is a random variable, and at the true
parameter its mean is zero. Differentiate the normalization
`∫ p dx = 1` under the integral:

    0 = ∫ ∂p/∂θ dx = ∫ (∂p/∂θ / p) p dx = E[u].

Data generated at `θ` tilt the landscape at `θ` uphill as often as
downhill; if they favoured one side, the model would contradict itself.
The step under the integral is a *regularity condition*: the set of
possible `x` must not depend on `θ`. It holds for every model in this
book, and fails for a uniform density on `(0, θ)`, which can be estimated
faster than the bound below allows.

The *Fisher information* (Fisher 1925) is the variance of the score,

    I(θ) = E[u²] = −E[∂² ln p/∂θ²].

The second form follows by differentiating `E u = 0` again, with
`u p = ∂p/∂θ`:

    0 = ∂/∂θ ∫ u p dx = ∫ (∂u/∂θ) p dx + ∫ u (∂p/∂θ) dx = E[∂u/∂θ] + E[u²].

The two forms say one thing from two sides. As a variance, `I` measures
how violently one observation tilts the landscape. As a curvature, it
measures how sharply the expected log-likelihood peaks at the truth, and a
narrow summit is easy to locate. The information is also the curvature of
the relative entropy, `D(p_θ ‖ p_{θ+δ}) ≈ ½ I δ²`. Relative entropy is
never negative (the computational-physics book, §9.2.1) and vanishes at
`δ = 0`, so its leading term is this quadratic, a local squared distance
whose metric is the Fisher information.

**Example 7.1** (The score of the noise power has mean zero). The power
`x = |z|²` of one sample of circular Gaussian noise is exponential with
mean `μ` ([Chapter 2](02-counting-noise.md); the course's noise has `μ = 1`). Then
`ln p = −ln μ − x/μ`, so

    u = −1/μ + x/μ²,   E u = 0,   I = Var u = Var x/μ⁴ = 1/μ².

The program checks the moments by quadrature and by 400,000 draws from
`statkit.Exponential`:

```text
--- Example 7.1: The score of the noise power has mean zero
exponential power x with mean mu: score u = -1/mu + x/mu^2
  mu = 1: quadrature |E u| < 1e-10, E u^2 = 1.000000 (1/mu^2 = 1.000000); Monte Carlo (400000 draws) mean -0.00289, var 0.99329
  mu = 2: quadrature |E u| < 1e-10, E u^2 = 0.250000 (1/mu^2 = 0.250000); Monte Carlo (400000 draws) mean -0.00060, var 0.24980
```

The quadrature is exact to rounding, and the Monte Carlo moments lie
within two standard errors. Doubling the noise power quarters the
information: the exponential law responds to *relative* changes of `μ`,
and a fixed change is half as large relative to a doubled floor.

#### The Likelihood Landscape

For `N` independent `z`-basis shots of the running qubit with `k` ups,
the probability of "up" is `p = cos²(θ/2)` (Born's rule; the quantum
mechanics book, §8.3.2), and

    ℓ(θ) = k ln cos²(θ/2) + (N − k) ln sin²(θ/2).

Its maximum is `θ̂ = 2 arccos √(k/N)`, the estimate of
`statkit.BornAngleMLE`, [Chapter 6](06-maximum-likelihood.md)'s `k/N` carried to
the angle. Near the summit a Taylor expansion
gives a parabola,

    ℓ(θ) ≈ ℓ(θ̂) − ½ J (θ − θ̂)²,    J = −ℓ″(θ̂),

whose curvature `J` for this particular data set is the *observed
information*; its expectation at the truth is the Fisher information. At
a distance `1/√J` from the summit the parabola has dropped by ½, and this
width will turn out to be the standard deviation of a good estimator. For
the qubit, `−ℓ″ = k/(2cos²(θ/2)) + (N − k)/(2 sin²(θ/2))`, and at `θ̂`,
where `cos²(θ̂/2) = k/N`, this is `N/2 + N/2 = N` whatever the data.

**Example 7.2** (The likelihood landscape of 1000 shots). The running
qubit has `θ = π/3`, so `p = 0.75`. The program draws one data set of `N = 1000` shots (seed 712)
and measures the landscape by finite differences:

```text
--- Example 7.2: The likelihood landscape of 1000 shots
seed 712: k = 738 ups in N = 1000 shots; theta_hat = 1.07470 rad (true 1.04720)
  |slope of l at theta_hat| < 1e-5
  curvature -l''(theta_hat) = 1000.000   (N I = 1000)
  l(theta_hat -+ 1/sqrt(N)) - l(theta_hat) = -0.5030, -0.4973
```

The estimate misses by 0.0275 rad, 0.87 of the width
`1/√1000 = 0.0316` rad, an ordinary miss. The curvature is exactly 1000,
and one width away the log-likelihood has fallen by 0.503 and 0.497; the
small asymmetry is the cubic term of the expansion.

#### Exercises

**Exercise 7.1.** For one Gaussian observation `x ~ N(μ, σ²)`, show that
the information about `μ` (with `σ` known) is `1/σ²`, and that about
`v = σ²` (with `μ` known) is `1/(2v²)`. Evaluate both for one quadrature
of the receiver noise, `σ² = ½`.

<details><summary>Answer</summary>

`ln p = −½ ln(2πv) − (x − μ)²/(2v)`. Then `∂/∂μ = (x − μ)/v`, with
variance `1/v`, and `∂/∂v = −1/(2v) + (x − μ)²/(2v²)`, with variance
`Var((x − μ)²)/(4v⁴) = 2v²/(4v⁴) = 1/(2v²)`. At `v = ½` both are 2; the
program confirms them by quadrature.

</details>

**Exercise 7.2.** The noise envelope is Rayleigh,
`p(a) = (a/σ²) e^{−a²/(2σ²)}`. Show that `I(σ) = 4/σ²`, and check that
`statkit.RayleighMLE().fisher(sigma, 1)` returns it for `σ = 1/√2`.

<details><summary>Answer</summary>

`u = −2/σ + a²/σ³` and `∂u/∂σ = 2/σ² − 3a²/σ⁴`. With `E a² = 2σ²`,
`−E ∂u/∂σ = 4/σ²`, which is 8 at `σ = 1/√2`, as the quadrature and the
module both return.

</details>

### 7.1.2 Adding and Transforming Information

Two rules make Fisher information practical: it adds over independent
observations, and it transforms simply when the parameter is renamed.
Together they give the information of the running qubit in one line.

#### Information Adds, and Transforms

For `n` independent observations the log-likelihood is a sum, so the
score is a sum of independent zero-mean terms, and variances add:

    I_n(θ) = n I(θ),

with `I(θ)` the information per observation. Each independent witness
adds the same weight to a case. The rule needs independence: for the
autocorrelated data of [Chapter 4](04-monte-carlo.md), a pundit repeating yesterday's opinion,
the information grows only as the effective sample size.

A parameter can be named in many ways: a power or its value in decibels,
a probability or an angle. If `θ = θ(η)`, the chain rule gives
`u_η = u_θ dθ/dη`, and

    I_η = I_θ (dθ/dη)².

Information belongs to the experiment *and* to the coordinate in which
the answer is written. It transforms like an inverse squared length:
stretch the axis by 10 and the information falls by 100, while the bound
on the standard deviation, `1/√I`, grows by 10, as a standard deviation
must when its units change. This is the delta method of [Chapter 6](06-maximum-likelihood.md) run
backwards. In decibels, for example, `L = 10 log₁₀ μ` turns the
exponential's `1/μ²` into `(ln 10/10)²` per cell, the same at every noise
level: sixteen CFAR reference cells cannot fix a noise floor to better
than `10/(√16 ln 10) = 1.09` dB.

**Example 7.3** (Information adds over shots). The number of ups in `N`
shots is binomial, with score `k/p − (N − k)/(1 − p)` about `p` and
`−k tan(θ/2) + (N − k) cot(θ/2)` about `θ`. The program averages the
squares over the exact binomial law, and repeats the decibel calculation
by quadrature:

```text
--- Example 7.3: Information adds over shots
  N =    1: E[u_p^2] =     5.3333 (N/(p(1-p)) =     5.3333);  E[u_theta^2] =    1.0000
  N =   10: E[u_p^2] =    53.3333 (N/(p(1-p)) =    53.3333);  E[u_theta^2] =   10.0000
  N = 1000: E[u_p^2] =  5333.3333 (N/(p(1-p)) =  5333.3333);  E[u_theta^2] = 1000.0000
noise power in decibels, L = 10 log10 mu (exponential power, one cell)
  I_L = I_mu (dmu/dL)^2 = (ln 10/10)^2 = 0.05301898 per cell, for every mu
  mu =     1.0 ( 0.0 dB): quadrature E[(d ln p/dL)^2] = 0.05301898
  mu =    10.0 (10.0 dB): quadrature E[(d ln p/dL)^2] = 0.05301898
  mu =  1000.0 (30.0 dB): quadrature E[(d ln p/dL)^2] = 0.05301898
  16 reference cells: sd of any unbiased dB estimate >= 1.086 dB (= 10/(ln 10 sqrt 16))
```

The information about `p` is `N/(p(1 − p)) = 5.333 N`; about `θ` it is
exactly `N`, the first number times `(dp/dθ)² = 0.1875`.

#### One Shot, One Unit

For a binary outcome with `P(1) = p(θ)`, the score is `p′/p` after a 1
and `−p′/(1 − p)` after a 0, and

    I(θ) = p · (p′/p)² + (1 − p) · (p′/(1 − p))² = p′²/(p(1 − p)):

the squared sensitivity of the probability, divided by the variance of
the coin. For the qubit, `p = (1 + cos θ)/2`, so `p′ = −sin θ/2` and
`p(1 − p) = sin²θ/4`, and

    I(θ) = 1   per shot, for every θ in (0, π).

At `θ = π/3` an "up", the likely outcome, has score `−tan(θ/2) = −0.577`;
a "down", three times rarer, has `cot(θ/2) = +1.732`. The mean is
`0.75 × (−0.577) + 0.25 × 1.732 = 0`, the mean square
`0.75/3 + 0.25 × 3 = 1`. Each shot is worth one unit of information about
the angle, so `δθ ≥ 1/√N`, 0.0316 rad for 1000 shots.

The cancellation is geometric. Born's rule makes each shot a loaded coin
whose bias is set by the angle on the Bloch sphere. Near the equator the
bias changes fastest, but the coin is nearly fair and as noisy as a coin
can be. Near a pole the bias hardly changes, but the outcome is almost
certain, so the rare contrary outcome is very informative. The two
effects cancel at every angle.

**Example 7.4** (One shot, one unit of information). The program computes
`p` with `statkit.born_probability`, differentiates numerically, and forms
`p′²/(p(1 − p))` at six angles:

```text
--- Example 7.4: One shot, one unit of information
theta       p = cos^2(theta/2)   I_p = 1/(p(1-p))   (dp/dtheta)^2   I_theta (numerical)
   0.2618     0.982963             59.7128        0.016747     1.00000000
   0.5236     0.933013             16.0000        0.062500     1.00000000
   1.0472     0.750000              5.3333        0.187500     1.00000000
   1.5708     0.500000              4.0000        0.250000     1.00000000
   2.0944     0.250000              5.3333        0.187500     1.00000000
   2.8798     0.017037             59.7128        0.016747     1.00000000
BornAngleMLE().fisher(pi/3, 1000) = 1000
at theta = pi/3: score of up -0.577350, of down +1.732051; mean 0.000000
  E[u^2] = 1.00000000, -E[d^2 ln p/dtheta^2] = 1.00000001
```

The information about `p` ranges from 4 at the equator to 60 near the
poles, `(dp/dθ)²` from 0.25 to 0.017, and their product is 1 to eight
digits. Asking "how much information" always needs "about which
parameter". `BornAngleMLE.fisher(theta, n)` simply returns `n`.

#### Exercises

**Exercise 7.3.** Show that a shot along any axis in the `xz` plane
carries one unit of information about `θ`, and a `y`-basis shot none.

<details><summary>Answer</summary>

Along an axis at angle `α` from `z` in the `xz` plane,
`p = (1 + cos(θ − α))/2`, and the algebra for `z` gives `I = 1`. Along
`y`, `r·ŷ = 0`, so `p = 1/2` for every `θ` and `I = 0`. To learn an angle,
measure in the plane in which it turns. The program finds 1 for the `x`
axis and the axis at 45°, and `p′ = 0` along `y`.

</details>

**Exercise 7.4.** A photon count `k` is Poisson with mean `μ`. Find
`I(μ)`, and show that the information about `√μ` is 4 whatever `μ`.

<details><summary>Answer</summary>

`ln p = k ln μ − μ − ln k!`, so `u = k/μ − 1` and `I = Var k/μ² = 1/μ`.
Then `I_{√μ} = (1/μ)(2√μ)² = 4`, as the program confirms at `μ = 0.5`, 5
and 50. An unbiased estimate of `√μ` scatters by at least ½ whatever the
brightness: the square root is the variance-stabilizing transform of a
count.

</details>

## 7.2 The Cramér–Rao Bound

The bound takes three lines: a covariance, an inequality and a
division. This sub chapter derives it, finds the
estimators attaining it, and extends it to several parameters.

### 7.2.1 Deriving the Bound

The bound comes from one identity, that every estimator correlates with
the score by a fixed amount, and one inequality, Cauchy–Schwarz.

#### Covariance with the Score, and Cauchy–Schwarz

Let `T(x)` be any estimator with mean `ψ(θ) = E_θ T`; `ψ(θ) = θ` if it is
unbiased. Differentiating under the integral,

    ψ′(θ) = ∫ T (∂p/∂θ) dx = ∫ T u p dx = E[T u] = cov(T, u),

because `E u = 0`. However `T` is built, its covariance with the score is
fixed by how fast its mean moves; for the qubit's fraction of ups it is
`−sin θ/2`, and for an unbiased estimator it is 1. The Cauchy–Schwarz
inequality, `cov(T, u)² ≤ Var T · Var u`, then gives

    Var T ≥ ψ′(θ)²/I_n(θ),    and for an unbiased T:   Var T ≥ 1/(n I(θ)),

the Cramér–Rao bound (Rao 1945; Cramér 1946). It depends only on the
model and holds for every unbiased estimator, linear or not.

A geometric picture makes it transparent. Treat zero-mean random
variables as vectors, with covariance as the dot product. The score is a
fixed vector of length `√I_n`, and an unbiased estimator's error `T − θ`
must have projection 1 on it. The shortest vector with a given projection
lies along the score and has length `1/√I_n`; any component perpendicular
to the score, any response to features of the data that do not depend on
`θ`, adds variance and buys nothing. The same Cauchy–Schwarz step gives
the matched filter's SNR (the radar engineering book, §5.1.2) and
Robertson's uncertainty relation (the quantum mechanics book, §3.3.2).

**Example 7.5** (Four estimators of the noise power from 16 cells). A
radar estimates its noise power from `n = 16` exponential reference cells
(`μ = 1`), and the bound for any unbiased estimator is `μ²/16 = 0.0625`.
The program compares four estimators, each divided by its mean. Exact
variances come from Rényi's representation ([Chapter 5](05-order-statistics.md)): the `k`-th
smallest of `n` unit exponentials is `Σ_{j=0}^{k−1} E_j/(n − j)` with
independent unit exponentials `E_j`, so its mean is `statkit.exp_order_stat_mean(k, n)`.
A Monte Carlo run of 200,000 windows (seed 713) confirms each:

```text
--- Example 7.5: Four estimators of the noise power from 16 cells
unit noise power, n = 16 cells; each estimator divided by its mean to make it unbiased
estimator                 variance   CRB 1/n    efficiency   Monte Carlo variance (seed 713)
  sample mean              0.06250   0.06250     1.0000       0.06254
  median (8th, 9th)        0.11561   0.06250     0.5406       0.11609
  12th of 16 (OS-CFAR)     0.09549   0.06250     0.6545       0.09580
  largest (16th)           0.13862   0.06250     0.4509       0.13889
```

Only the sample mean reaches the bound. The median wastes 46 % of the
information, the 12th order statistic of an OS-CFAR 35 % and the largest
cell 55 %. OS-CFAR pays on purpose: an interfering target in one cell
drags the mean up but barely moves the 12th of 16 values, like judging a
voice against the 12th loudest person in the room rather than the
average, which one shouting neighbour can spoil. The bound prices the
robustness: a variance 1.53 times larger, as if the window had 10.5
cells instead of 16.

#### Biased Estimators

For a biased estimator the bound is `ψ′²/I_n`. An estimator that shrinks
toward a fixed value has `ψ′ < 1` and may have less variance than
`1/I_n`; its mean-squared error, `Var T + b²` ([Chapter 6](06-maximum-likelihood.md)), may then fall
below `1/I_n` too. The unbiased bound limits estimators that follow the
parameter faithfully; it is not a floor under every procedure's error.

**Example 7.6** (A biased estimator can beat the unbiased bound). Take
`T = c x̄` from 16 cells: bias `(c − 1)μ`, variance `c²μ²/16`, and biased
bound `ψ′²/I_n = c²μ²/16`, met exactly. The program uses the exact Gamma
law of the sum ([Chapter 2](02-counting-noise.md)):

```text
--- Example 7.6: A biased estimator can beat the unbiased bound
T = c x_bar from n = 16 cells, mu = 1: bias (c - 1), variance c^2/16, biased bound psi'^2/(n I) = c^2/16
    c        variance   bound psi'^2/(nI)   MSE        1/(nI)
  1.0000     0.06250     0.06250        0.06250    0.06250
  0.9412     0.05536     0.05536        0.05882    0.06250
  0.9000     0.05063     0.05063        0.06062    0.06250
  0.8000     0.04000     0.04000        0.08000    0.06250
minimum MSE at c = n/(n+1): 0.05882 = mu^2/(n+1), 5.9 % below the unbiased bound
```

The mean-squared error `c²/16 + (c − 1)²` is smallest at `c = 16/17`,
where it is `μ²/(n + 1)`, 5.9 % below the unbiased bound: the same `n + 1`
that made [Chapter 6](06-maximum-likelihood.md)'s best Gaussian variance estimator divide by `n + 1`.
Shrinking to `c = 0.8` overshoots; the bias then costs more than the
variance saves.

#### Exercises

**Exercise 7.5.** Use the representation of Example 7.5 to find the
efficiency `(μ²/16)/Var` of a single order statistic `x_(k)/E x_(k)` of
16 cells for `k = 1`, 8, 12 and 16. Which `k` is best?

<details><summary>Answer</summary>

The variance of `x_(k)/m_k` is `Σ_{j=0}^{k−1}(n − j)⁻²/m_k²`. The efficiencies
are 0.0625 (the minimum is exponential with mean `μ/16`, as noisy as one
cell), 0.4824, 0.6545 and 0.4509. The best single order statistic is the
13th, with 0.6704; the OS-CFAR's usual 12th is within 2.5 % of it.

</details>

**Exercise 7.6.** A colleague claims that the estimator "always answer
1 W" beats the bound because its variance is zero. Is the bound violated?

<details><summary>Answer</summary>

No. The constant has `ψ′ = 0`, so its bound is `0`. The bound limits the
variance *for a given sensitivity* `ψ′` of the mean to the parameter; an
estimator that ignores the parameter can have any variance, including
zero, and is useless except when the power happens to be 1 W.

</details>

### 7.2.2 Efficiency and the Exponential Family

An estimator whose variance equals the bound is *efficient*. This section
finds when one exists, shows that maximum likelihood finds it, and
measures how close the qubit's angle estimator comes when none exists.

#### When the Bound Is Attained

Cauchy–Schwarz is an equality only for parallel vectors. An unbiased
estimator attains the bound exactly when, for every data set,
`T(x) − ψ(θ) = a(θ) u(θ; x)`: its error is the score, rescaled. Writing
`∂ ln p/∂θ = (T − ψ)/a` and integrating over `θ`,

    ln p(x; θ) = A(θ) T(x) − B(θ) + h(x),    A′ = 1/a,  B′ = ψ/a.

This is an *exponential family* with `T` as its natural sufficient
statistic ([Chapter 6](06-maximum-likelihood.md) met sufficiency). An exactly efficient estimator
exists only in such a family, and then only for one quantity, the mean
`ψ = E T` of the natural statistic. Bernoulli, binomial, Poisson,
exponential and Gaussian models are exponential families, so the fraction
of ups, the photon count and the mean power are efficient for their own
means. A different function of the same parameter, such as the angle `θ`
instead of `p`, has no exactly efficient estimator.

**Example 7.7** (k/N attains the bound; θ̂ cannot). For `N = 1000` shots
of the running qubit the program sums the variance of `k/N` over the
binomial law, and fits a straight line to the score as a function of
each estimator:

```text
--- Example 7.7: k/N attains the bound; theta_hat cannot
Var(k/N) = 0.0001875000   1/(N I_p) = p(1-p)/N = 0.0001875000
score u_p as a straight line in k/N: slope 5333.3333 = N/(p(1-p)), largest residual < 1e-9
score u_theta as a straight line in theta_hat: largest residual 10.46 (over k with pmf > 1e-12)
```

The variance of `k/N` is `p(1 − p)/N` exactly, and the score `u_p` is a
straight line in `k/N` with slope `N/(p(1 − p))`, as equality demands. The
score in `θ` is a curved function of `θ̂`, missing the best line by up to
10 units, a third of its standard deviation `√1000 = 31.6`.

#### The Polar-Angle Estimator

If an efficient unbiased `T` exists, `u = (T − θ)/a(θ)`, so the likelihood
equation `u(θ̂) = 0` has the solution `θ̂ = T`: maximum likelihood finds
the efficient estimator whenever there is one, as `k/N` is for `p`. When
there is none, the maximum-likelihood estimator still attains the bound
as `n → ∞`, where it is approximately normal with variance `1/(nI)`
([Chapter 6](06-maximum-likelihood.md)). For the angle, `θ̂ = g(k/N)` with `g(p) = 2 arccos √p`, and
the delta method gives the variance `g′(p)² p(1 − p)/N`. With
`g′(p) = −1/√(p(1 − p))` this is exactly `1/N`: the transformation rule of
[§7.1.2](#712-adding-and-transforming-information) and the delta method
are one calculation.

**Example 7.8** (The polar-angle estimator against its bound). The exact
distribution of `BornAngleMLE`'s estimate is a sum over the 1001 values of
`k`, so no Monte Carlo is needed:

```text
--- Example 7.8: The polar-angle estimator against its bound
theta = pi/3, N = 1000: CRB sd 1/sqrt(N) = 0.03162 rad
  exact rms error 0.03165 rad, bias -2.9e-04 rad, MSE/CRB = 1.0016
  exact sd 0.03165 rad; bias^2 is 0.01 % of the MSE
  second-order delta method: bias = g''(p) p(1-p)/(2N) = -2.9e-04 rad
```

The bias, `−2.9 × 10⁻⁴` rad, is a hundredth of the standard deviation, and
the second-order delta method `½ g″(p) p(1 − p)/N` predicts it. The
mean-squared error is 0.16 % above `1/N`, and the bias contributes 0.01 %
of it. The estimator is efficient to an accuracy no experiment will
notice: 1000 shots locate the angle to 0.0316 rad, and nothing does
better.

#### Efficient Only in the Limit

How fast does "asymptotically" arrive? The excess over the bound comes
from the curvature of `g`: the bound uses only its local slope, which is
accurate when the binomial is narrow enough for `g` to look straight
across it.

**Example 7.9** (Efficient only as N grows). The program repeats the exact
sum at seven sample sizes:

```text
--- Example 7.9: Efficient only as N grows
    N      MSE/CRB    bias (rad)     bias^2 / MSE
      10     1.4253    -4.77e-02      1.60e-02
      30     1.0649    -1.05e-02      3.11e-03
     100     1.0166    -2.95e-03      8.58e-04
     300     1.0054    -9.69e-04      2.80e-04
    1000     1.0016    -2.89e-04      8.36e-05
    3000     1.0005    -9.63e-05      2.78e-05
   10000     1.0002    -2.89e-05      8.34e-06
```

The excess falls roughly as `1/N`: 43 % at `N = 10`, 6.5 % at 30, 1.7 %
at 100, 0.16 % at 1000. It is a variance excess, not a bias; the squared
bias is never more than 1.6 % of the error. At `N = 10` the estimator
takes only 11 values, and the arccosine stretches the binomial's spread
unevenly, much more near the pole than near the middle.

#### Exercises

**Exercise 7.7.** A CFAR estimates the noise power from 16 exponential
reference cells ([Chapter 8](08-detection.md)). Find the Fisher information about the mean
`μ`, the bound on the relative error, and an estimator that attains it.

<details><summary>Answer</summary>

`I₁ = 1/μ²` (Example 7.1), so `δμ/μ ≥ 1/√16 = 0.25`. The exponential law
is an exponential family with natural statistic `x`, so the sample mean
is efficient: `x̄/μ` is `Gamma(16, 1/16)`, with variance `1/16` exactly. A
noise estimate from 16 cells is uncertain by 25 %, about 1.1 dB.

</details>

**Exercise 7.8.** The moment estimator of a Rayleigh scale is
`σ̂ = ā √(2/π)` ([Chapter 6](06-maximum-likelihood.md)). Show that its efficiency is
`1/(4(4/π − 1)) = 0.915`.

<details><summary>Answer</summary>

`Var a = (2 − π/2)σ²`, so `n Var σ̂ = (2/π)(2 − π/2)σ² = (4/π − 1)σ² =
0.2732σ²`. The bound is `σ²/4` (Exercise 7.2), so the efficiency is
`(1/4)/(4/π − 1) = 0.915`. Matching the first moment wastes under 9 % of
the information in Rayleigh noise, though [Chapter 6](06-maximum-likelihood.md) shows the idea
collapsing in spiky K clutter.

</details>

### 7.2.3 Many Parameters and Nuisance Parameters

Real models have several unknowns: a clutter law has a shape and a scale,
an echo a delay, an amplitude and a phase. The bound becomes a matrix
inequality, and the unknowns we do not care about cost information about
the ones we do.

#### The Fisher Matrix

For `θ = (θ₁, …, θ_m)` each component has a score `u_i = ∂ ln p/∂θ_i`,
and the *Fisher matrix* collects their covariances,

    I_ij = E[u_i u_j] = −E[∂² ln p/∂θ_i ∂θ_j].

It is symmetric, positive semidefinite and additive over independent
observations. An unbiased vector estimator satisfies `Cov T ⪰ I_n⁻¹`:
`Cov T − I_n⁻¹` is positive semidefinite, so `Var(aᵀT) ≥ aᵀI_n⁻¹a` for
every vector `a`. The proof repeats the scalar one. Unbiasedness gives
`cov(T_i, u_j) = δ_ij`, so `cov(aᵀT, bᵀu) = aᵀb`; Cauchy–Schwarz gives
`(aᵀb)² ≤ Var(aᵀT) · bᵀI_n b`, and the choice `b = I_n⁻¹a` finishes it.

**Example 7.10** (The Fisher matrix of Weibull clutter). [Chapter 6](06-maximum-likelihood.md) fitted
a Weibull law of shape `c` and scale `b` to clutter and quoted
`I_cc = [(1 − γ)² + π²/6]/c²`, `I_cb = −(1 − γ)/b`, `I_bb = (c/b)²`, with
`γ` Euler's constant. The program integrates the products of the scores
against the density at `c = 1.5`, `b = 1`:

```text
--- Example 7.10: The Fisher matrix of Weibull clutter
shape c = 1.5, scale b = 1.0: per-observation Fisher matrix (c, b)
  quadrature  [[0.810525, -0.422784], [-0.422784, 2.250000]]
  closed form [[0.810525, -0.422784], [-0.422784, 2.250000]]
```

`statkit.WeibullMLE().fisher` agrees with the quadrature in every printed
digit. The off-diagonal element is negative, so the inverse has a
positive one: errors in `ĉ` and `b̂` tend to share a sign, because part of
what a change of shape does to the data a change of scale can imitate.

#### Nuisance Parameters Cost Information

Suppose only `θ₁` matters and `θ₂` is a *nuisance parameter*, unknown but
of no interest, like the phase of a radar echo. For two parameters,

    [I⁻¹]₁₁ = I₂₂/(I₁₁I₂₂ − I₁₂²) = 1/(I₁₁ − I₁₂²/I₂₂) ≥ 1/I₁₁.

The denominator, the *Schur complement* of `I₂₂`, is the variance of the
part of `u₁` uncorrelated with `u₂`: the only part of the data's reaction
to `θ₁` that a change of `θ₂` cannot mimic. A nuisance parameter can only
cost information, never add it, and it costs nothing when `I₁₂ = 0`, when
the parameters are *orthogonal*. A bathroom scale with an unknown zero is
the everyday case: some data, a reading of the empty scale, must be spent
on the offset before the weight means anything. For more parameters the
formula holds with `I₂₂` a matrix, and
[§7.3.1](#731-a-signal-in-complex-gaussian-noise) uses it to remove an
echo's unknown phase.

**Example 7.11** (What an unknown scale costs). From the matrix of
Example 7.10 the program computes the bound on `ĉ` with the scale known
and unknown, and runs `WeibullMLE` on 2000 samples of 500 amplitudes
(seed 714):

```text
--- Example 7.11: What an unknown scale costs
  scale known:   n Var c_hat >= 1/I_cc     = 1.23377
  scale unknown: n Var c_hat >= [I^-1]_cc  = 1.36784  (6c^2/pi^2 = 1.36784)
  ratio 1.10866 = 6((1-gamma)^2 + pi^2/6)/pi^2, the same for every c
  WeibullMLE on 2000 samples of n = 500 (seed 714): n Var c_hat = 1.3784, mean c_hat = 1.5041
```

With `b` unknown, `n Var ĉ ≥ 6c²/π²`, 10.9 % above the known-scale bound
at every `c`. The maximum-likelihood estimator, which must estimate both,
has `n Var ĉ = 1.378`, within its 3 % Monte Carlo error of 1.368 and
clearly above the known-scale 1.234.

#### Exercises

**Exercise 7.9.** For Gaussian data with `μ` and `v = σ²` both unknown,
find the Fisher matrix. Does not knowing `σ²` cost anything for `μ`?

<details><summary>Answer</summary>

`I_μμ = 1/v` and `I_vv = 1/(2v²)` (Exercise 7.1). The cross term is a
combination of the odd moments `E(x − μ)` and `E(x − μ)³`, both zero. The
matrix is diagonal, the parameters are orthogonal, and the bound on the
mean stays `σ²/n`.

</details>

**Exercise 7.10.** In the tomography of [Chapter 6](06-maximum-likelihood.md), `N` shots along each
of `x`, `y`, `z` give `kᵢ ~ Bin(N, (1 + rᵢ)/2)`. Show that the Fisher
matrix for `r` is diagonal with entries `N/(1 − rᵢ²)`, evaluate it per
shot at the running state `r = (sin π/3, 0, cos π/3)`, and compare
`N tr I⁻¹` with the `N · MSE` of linear inversion there.

<details><summary>Answer</summary>

Each axis is a binomial in its own `rᵢ`, so the matrix is diagonal, and
the Bernoulli formula with `p = (1 + rᵢ)/2`, `p′ = ½` gives `1/(1 − rᵢ²)`
per shot: 4, 1 and 1.333 at the running state. Then
`N tr I⁻¹ = Σ(1 − rᵢ²) = 2`, exactly that `N · MSE`: linear
inversion is unbiased and efficient. Yet it leaves the Bloch ball about
half the time, and the constrained estimator beats its error
only by being biased toward the centre of the ball, as Example 7.6
allows.

</details>

## 7.3 Delay and Doppler

A radar measures range through the delay of an echo and radial velocity
through its Doppler shift. Both are parameters of a signal in complex
Gaussian noise. The Fisher matrix of such a signal gives, for a delay,
the rms-bandwidth formula of radar textbooks and, for a frequency, the
bound of Rife and Boorstyn (1974).

### 7.3.1 A Signal in Complex Gaussian Noise

This section derives the Fisher matrix of any signal in circular complex
noise and specializes it to an echo of unknown delay, phase and
amplitude.

#### Delay, Phase and Amplitude

At complex baseband the receiver delivers `x_k = μ_k(θ) + n_k`, with
`μ_k(θ)` the noiseless echo and `n_k` circular complex Gaussian noise of
power `E|n_k|² = σ²`, split equally between the quadratures (`σ²/2` each;
the course uses `σ² = 1`, [Chapter 2](02-counting-noise.md)). Up to a constant,
`ℓ(θ) = −Σ_k |x_k − μ_k|²/σ²`, and the score is

    u_i = (2/σ²) Re Σ_k n_k* ∂μ_k/∂θ_i.

Write `n = n_R + i n_I`. For complex `a` and `b`,
`Re(n* a) = n_R a_R + n_I a_I`, so `E[Re(n* a) Re(n* b)] = (σ²/2) Re(a* b)`,
and summing over independent samples,

    I_ij = (2/σ²) Re Σ_k (∂μ_k/∂θ_i)* (∂μ_k/∂θ_j).

The information about a parameter is the energy of the signal's
derivative with respect to it, divided by the noise; two parameters whose
derivative waveforms are orthogonal do not interfere.

Now let `μ(t) = a e^{iφ} s(t − τ)`, with delay `τ`, phase `φ` and amplitude
`a`. The derivatives are `−a e^{iφ} s′(t − τ)`, `iμ` and `e^{iφ}s(t − τ)`.
Energies of derivatives are easiest in the frequency domain, where
`s′` has spectrum `i2πf S(f)`. Read `|S(f)|²/E` as a probability density in
frequency and define its mean, the *spectral centroid* `f̄`, and its
standard deviation, the *rms bandwidth* `β`:

    f̄ = ∫ f |S|² df / ∫ |S|² df,     β² = ∫ (f − f̄)² |S|² df / ∫ |S|² df.

Then `∫|s′|² dt = 4π²(β² + f̄²)E` and `∫ s* s′ dt = i2πf̄E`. (For a
band-limited pulse, sums over samples are `f_s` times these integrals, and
the factor cancels in every ratio below.) With `SNR = |a|²E/σ²` the
3 × 3 matrix is

    I_ττ = 8π²(β² + f̄²) SNR,   I_τφ = −4π f̄ SNR,   I_φφ = 2 SNR,
    I_τa = I_φa = 0,           I_aa = 2E/σ².

The amplitude decouples (Exercise 7.11), but delay and phase are coupled
through the centroid: delaying a pulse whose spectrum sits at `f̄` turns
its phase by `2πf̄τ`, and an unknown phase can imitate that turn. The
Schur complement of [§7.2.3](#723-many-parameters-and-nuisance-parameters)
removes the phase,

    I_ττ − I_τφ²/I_φφ = 8π²(β² + f̄²)SNR − 16π²f̄²SNR²/(2 SNR) = 8π²β² SNR,

and leaves the delay bound

    var τ̂ ≥ 1/(8π² β² SNR),    σ_τ ≥ 1/(2πβ √(2 SNR)).

With the phase known, `f̄²` would stay in the bound. At radio frequency
`f̄` is the carrier, gigahertz instead of megahertz, and a known carrier
phase would locate a target to a fraction of a wavelength. A radar never
knows it: the phase turns through a cycle for every half wavelength of
range (the radar engineering book, §5.1.2). [§7.4.3](#743-the-gain-is-local) returns to this:
a phase is precise only modulo a cycle.

**Example 7.12** (The 3 × 3 matrix of delay, phase and amplitude). The
program delays the running 1 MHz chirp (10 μs, 40 samples at 4 MHz,
padded to 255 points) on the FFT grid at 20 dB, differentiates the echo
numerically in all three parameters, forms `(2/σ²) Re Σ ∂μ*∂μ` and
inverts it; then it repeats this for the chirp shifted up by 500 kHz:

```text
--- Example 7.12: The 3 x 3 matrix of delay, phase and amplitude
chirp: centroid +0.00 kHz, beta 328.87 kHz, SNR 20 dB
  I_tau,tau = 8.5399e+14 s^-2   I_phi,phi = 200.00   I_tau,phi / sqrt(I_tau,tau I_phi,phi) = +0.0000
  I_tau,a / sqrt(I_tau,tau I_a,a) < 1e-10   I_phi,a / sqrt(I_phi,phi I_a,a) < 1e-10
  delay sd, phase unknown: 34.22 ns  (crb_time_delay: 34.22 ns)
  delay sd, phase known:   34.22 ns  (1/(2 pi sqrt(2 SNR (beta^2 + fbar^2))): 34.22 ns)
chirp shifted +500 kHz: centroid +492.05 kHz, beta 335.01 kHz, SNR 20 dB
  I_tau,tau = 2.7978e+15 s^-2   I_phi,phi = 200.00   I_tau,phi / sqrt(I_tau,tau I_phi,phi) = -0.8266
  I_tau,a / sqrt(I_tau,tau I_a,a) < 1e-10   I_phi,a / sqrt(I_phi,phi I_a,a) < 1e-10
  delay sd, phase unknown: 33.59 ns  (crb_time_delay: 33.59 ns)
  delay sd, phase known:   18.91 ns  (1/(2 pi sqrt(2 SNR (beta^2 + fbar^2))): 18.91 ns)
```

For the centred chirp the matrix is diagonal to rounding error,
`I_φφ = 2 SNR = 200`, and the delay bound, 34.22 ns, is the same with or
without the phase. For the shifted chirp, delay and phase are correlated
(−0.83), and knowing the phase is worth a factor 1.8: 18.91 against
33.59 ns. Without the phase only `β` matters, and it barely changed (the
shifted spectrum's sidelobes wrap around the band edge at ±2 MHz, which
also pulls the centroid to 492 kHz). `crb_time_delay(beta, snr)`
reproduces the numerical inverse in both cases.

#### The rms Bandwidth

The module computes `β` from the FFT of the sampled pulse:

```python
def rms_bandwidth(s, fs, nfft=None) -> float:
    nfft = len(s) if nfft is None else nfft
    w = np.abs(np.fft.fft(s, nfft)) ** 2
    f = np.fft.fftfreq(nfft, 1 / fs)
    fbar = np.sum(f * w) / np.sum(w)
    return float(np.sqrt(np.sum((f - fbar) ** 2 * w) / np.sum(w)))
```

The weights `w` are the energy spectrum on the grid, `f` the bin
frequencies from `−f_s/2` to `f_s/2`. A second method, in the time domain,
interpolates the samples with `sinc` functions and integrates the
squared derivative of the interpolant.

The SNR in the bound is `|a|²E/σ²`, the matched filter's output SNR at
complex baseband. In the convention of the radar engineering book,
§5.1.2, it is `E/N₀`, the ratio its detection curves use, so 13.18 dB is
the SNR for 90 % detection at a false-alarm probability of 10⁻⁶ (the
radar engineering book, §4.3.3). Written as `σ_τ ≥ 1/(2πβ√(2E/N₀))`, the
bound is the classical radar formula for delay accuracy (Skolnik 2001).

**Example 7.13** (The rms bandwidths of the two pulses). The running
pulses are 10 μs long at `f_s = 4 MHz` on a 255-point grid: a rectangular
pulse, and a chirp sweeping `B = 1 MHz`. The program computes `β` both
ways:

```text
--- Example 7.13: The rms bandwidths of the two pulses
tau = 10 us, fs = 4 MHz, 255-point FFT; B = 1 MHz for the chirp
  rectangular: beta = 167.59 kHz (sinc interpolant 167.59 kHz; edge formula sqrt(fs ln2/(pi^2 tau)) = 167.61 kHz)
  rectangular at fs = 8 MHz: beta = 237.03 kHz, ratio 1.4143 (sqrt 2 = 1.4142)
  chirp:       beta = 328.87 kHz (sinc interpolant 328.87 kHz)
  sqrt(beta_chirp^2 - beta_rect^2) = 282.97 kHz;  B/sqrt(12) = 288.68 kHz
```

The two methods agree to five digits. The rectangular pulse has
167.6 kHz, which matches `√(f_s ln 2/(π²τ))` and grows by `√2` when the
sample rate doubles, a warning sign that
[§7.3.2](#732-bandwidth-edges-and-accuracy) explains. The chirp has
328.9 kHz, about twice as much, so its delay bound is about four times
smaller in variance.

#### Exercises

**Exercise 7.11.** Show that the amplitude decouples from the delay for
any pulse that starts and ends at zero.

<details><summary>Answer</summary>

`I_τa = −(2a/σ²) Re ∫ s′* s dt`, and `2 Re(s* s′) = d|s|²/dt`, whose
integral is `|s|²` at the end minus at the start: zero. Scaling an echo
and sliding it are orthogonal changes. Example 7.12 finds
`|I_τa|/√(I_ττ I_aa) < 10⁻¹⁰`.

</details>

**Exercise 7.12.** A Gaussian pulse `s(t) = e^{−t²/(2T²)}` has
`|S(f)|² ∝ e^{−4π²T²f²}`. Show that `β = 1/(2√2 πT)` and `σ_τ = T/√SNR`,
and check with `rms_bandwidth` for `T = 2 μs` at 4 MHz.

<details><summary>Answer</summary>

`|S|²` is a Gaussian in `f` with variance `1/(8π²T²)`, so
`β = 1/(2√2 πT) = 56.270` kHz for `T = 2 μs`, which the module reproduces.
Then `8π²β² SNR = SNR/T²` and `σ_τ = T/√SNR`, 200 ns at 20 dB: the pulse's
own width divided by the square root of the SNR.

</details>

### 7.3.2 Bandwidth, Edges and Accuracy

The rms bandwidth of a rectangular pulse is infinite in theory and grows
with the sample rate in practice. This section finds where it lives,
separates it from a chirp's energy-bearing bandwidth, and distinguishes
accuracy from resolution.

#### The Rectangular Pulse and Its Edges

The ideal rectangular pulse has spectrum `τ sinc(fτ)`, and since `sinc²`
falls only as `1/f²`, `∫ f² sinc²(fτ) df` diverges: `β = ∞` and the bound
is zero. A vertical edge moved by an infinitesimal delay changes the
waveform by a finite amount, which no noise can hide.

A real receiver is band-limited. For samples `s_m` at rate `f_s`,
interpolated by `sinc`, the derivative energy is a quadratic form in the
samples, and

    β² = (f_s/2π)² sᴴ K s / sᴴ s,    K_mn = −R″(m − n),

where `R(x) = sinc(x)` is the interpolation kernel (and its own
autocorrelation): `−R″(0) = π²/3` and `−R″(m) = 2(−1)^m/m²`. For `M` unit
samples, a sample deep inside the pulse contributes its row sum
`π²/3 + 4Σ_{d≥1}(−1)^d/d² = π²/3 − π²/3 = 0`: a flat run interpolates to a
flat line. The first sample, with neighbours on one side only,
contributes `π²/3 − π²/6 = π²/6`. Summed from an edge inward, the
alternating contributions converge to `2 ln 2`, so `sᴴKs → 4 ln 2`, and
with `M = f_s τ`,

    β² = f_s ln 2/(π² τ).

**Example 7.14** (The edges set the rectangular pulse's bandwidth). The
program computes `β` at four sample rates, and each sample's
contribution `s_m (Ks)_m` at 4 MHz:

```text
--- Example 7.14: The edges set the rectangular pulse's bandwidth
  fs (MHz)   samples   beta (kHz)   edge formula (kHz)   ratio
       2        20       118.46         118.52          0.99955
       4        40       167.59         167.61          0.99989
       8        80       237.03         237.03          0.99997
      16       160       335.21         335.21          0.99999
  4 MHz, share of s^H K s by sample, from the first sample inward: +1.6443, -0.3544, +0.1442, -0.0765, +0.0469, ...; centre -0.0002
  sum over the first half 1.38598 (2 ln 2 = 1.38629); s^H K s = 2.77196 (4 ln 2 = 2.77259)
```

The edge formula holds to 0.05 % at 2 MHz and 10⁻⁵ at 16 MHz. The first
sample contributes 1.644 (`π²/6 = 1.645`), the next ones alternate and
shrink, and a central sample contributes nothing. The delay information
of the rectangular pulse sits at its ends: the first and last samples
alone contribute `2 × 1.644`, more than the total 2.772 (their neighbours'
negative terms pull it back), while carrying 2 of the 40 units of energy. That information is real for the ideal band-limited
pulse but fragile. A filter that rounds the edges or a multipath echo
that smears them removes it, and [§7.4.1](#741-the-threshold-effect)
shows that it is reachable only at high SNR.

#### The Chirp's Sweep

Write any pulse as `s(t) = A(t) e^{iΦ(t)}`. Then `|s′|² = A′² + A²Φ′²`: the
derivative energy splits into an amplitude part and a phase part. For a
chirp, `A′²` is the rectangle's edge term, and `Φ′/(2π)`, the
instantaneous frequency, runs linearly from `−B/2` to `B/2`; its mean
square is that of a uniform distribution of width `B`, `B²/12`. So

    β_chirp² = β_rect² + B²/12,

with the second term carried by every sample, an *energy-bearing*
bandwidth. The chirp's nearly flat spectrum over `B` (the radar
engineering book, §6.1.3) says the same in the frequency domain.

**Example 7.15** (A chirp's sweep adds energy-bearing bandwidth). The
program subtracts `β_rect²` from `β_chirp²` for three sweeps, and repeats
the 1 MHz case at higher sample rates:

```text
--- Example 7.15: A chirp's sweep adds energy-bearing bandwidth
  B (MHz)   beta_chirp (kHz)   sqrt(beta_c^2 - beta_r^2) (kHz)   B/sqrt(12) (kHz)   ratio
    0.5        219.36              141.54                      144.34       0.9806
    1.0        328.87              282.97                      288.68       0.9802
    2.0        589.21              564.88                      577.35       0.9784
  B = 1 MHz at higher sample rates:
    fs =    4 MHz: sqrt(beta_c^2 - beta_r^2)/(B/sqrt 12) = 0.9802
    fs =    8 MHz: sqrt(beta_c^2 - beta_r^2)/(B/sqrt 12) = 0.9904
    fs =   16 MHz: sqrt(beta_c^2 - beta_r^2)/(B/sqrt 12) = 0.9953
    fs =   32 MHz: sqrt(beta_c^2 - beta_r^2)/(B/sqrt 12) = 0.9976
```

The sweep adds 283 kHz in quadrature for `B = 1 MHz`, 2 % short of
`B/√12 = 288.7 kHz`. The shortfall halves each time the sample rate
doubles, so it is a sampling effect at the two edges, where the amplitude
and phase terms of the band-limited chirp interact; for the continuous
pulse the split is exact.

#### Accuracy Is Not Resolution

*Resolution* separates two targets: echoes whose delays differ by less
than the compressed pulse's width, about `1/B`, merge, which for the
chirp is `c/(2B) = 150 m` (the radar engineering book, §5.2.2).
*Accuracy* locates one isolated target and improves as `1/√SNR` without
limit. A star's image is a blur many pixels wide, yet the centroid of a
bright star is found to a small fraction of a pixel; two stars closer
than the blur are a different, harder problem.

**Example 7.16** (Accuracy is not resolution). The program converts the
two delay bounds to range, `σ_R = cσ_τ/2`, at the detection SNR of
[Chapter 8](08-detection.md) and at 20 and 30 dB:

```text
--- Example 7.16: Accuracy is not resolution
  SNR (dB)   rect: sigma_tau   range sd     chirp: sigma_tau   range sd
   13.18         147.3 ns      22.09 m          75.0 ns         11.26 m
   20.00          67.2 ns      10.07 m          34.2 ns          5.13 m
   30.00          21.2 ns       3.19 m          10.8 ns          1.62 m
  resolution: rect c tau/2 = 1500 m, chirp c/(2B) = 150 m
```

At 20 dB the chirp locates a target to 5.13 m in a 150 m resolution
cell; even at the bare detection SNR, 13.18 dB, the bound is 11 m. The
rectangular pulse, whose resolution is `cτ/2 = 1500 m`, has a bound only
twice as large, thanks to its edges, and the bound does not know that the
edges are fragile.

#### Exercises

**Exercise 7.13.** Predict the rectangular pulse's rms bandwidth at
16 MHz. By what factor does its delay standard deviation improve from 4
to 16 MHz, and what must be true of the receiver for this to be real?

<details><summary>Answer</summary>

`√(16 × 10⁶ ln 2/(π² × 10⁻⁵)) = 335.2 kHz`, as Example 7.14 computes, a
factor 2 over 4 MHz, so the standard deviation halves. The receiver needs
a passband flat to 8 MHz, transmitted edges as sharp as the samples
imply, no multipath, and an SNR high enough for the edges to dominate
(Exercise 7.17).

</details>

**Exercise 7.14.** Two pulses have the same energy and rms bandwidth, one
from steep edges, one from a sweep. Give two reasons to prefer the sweep.

<details><summary>Answer</summary>

Robustness: the sweep's bandwidth is spread over the whole pulse and
survives filtering and rounded edges. Resolution: the sweep also narrows
the compressed pulse to about `1/B`, which separates nearby targets and
lowers the SNR at which the estimator reaches its bound; the edges only
sharpen the apex of a broad correlation peak.

</details>

### 7.3.3 Doppler: The Frequency of a Tone

A target's Doppler shift advances the echo's phase by the same amount
from pulse to pulse (the radar engineering book, §8.1.2). Estimating it is
estimating the frequency of a complex tone: the delay problem with time
and frequency exchanged.

#### Time and Frequency Swap Roles

Over `N` pulses at interval `T`, one range cell gives
`x_k = a e^{i(2πf kT + φ)} + n_k`, `k = 0, …, N − 1`, with per-pulse
`SNR₁ = a²/σ²`. Now `∂μ_k/∂f = i2πkT μ_k`, and the Fisher formula gives

    I_ff = 2 SNR₁ (2πT)² Σk²,   I_fφ = 2 SNR₁ 2πT Σk,   I_φφ = 2 N SNR₁,

with the amplitude decoupled again. Removing the phase,

    I_ff − I_fφ²/I_φφ = 8π²T² SNR₁ [Σk² − (Σk)²/N] = 8π²T² SNR₁ N(N² − 1)/12,

so

    var f̂ ≥ 3/(2π² T² SNR₁ N(N² − 1)),

the bound of Rife and Boorstyn (1974). With `T_rms² = T²(N² − 1)/12`, the
rms duration of the dwell about its centre, and total `SNR = N SNR₁`, it is
`1/(8π² T_rms² SNR)`: the delay bound with bandwidth replaced by
duration. The unknown phase plays the centroid's role, removing the time
origin so that only the spread of the sample times counts.

**Example 7.17** (The Rife–Boorstyn bound for 32 pulses). For the running
dwell, 32 pulses at a PRF of 1 kHz and 0 dB per pulse, the program
compares `crb_frequency` with a direct sum for `T_rms²`, the inverse of a
numerical 3 × 3 Fisher matrix and `ToneFrequencyMLE.fisher`, and fits a
noiseless 230 Hz record:

```text
--- Example 7.17: The Rife-Boorstyn bound for 32 pulses
N = 32 pulses, T = 1 ms, SNR 0 dB per pulse (total 15.1 dB)
  T_rms^2 = 8.525000e-05 s^2 by direct sum; T^2 (N^2 - 1)/12 = 8.525000e-05 s^2
  crb_frequency = 4.642649544 Hz^2, sd 2.155 Hz
  [I^-1]_ff of the 3 x 3 (f, phase, amplitude) matrix = 4.642649544 Hz^2
  ToneFrequencyMLE(1e-3, 1).fisher(230, 32) = 0.21539425 Hz^-2
  noiseless record: fit returns 230.000000000 Hz
```

All routes give 4.642649544 Hz², a standard deviation of 2.155 Hz.

#### Longer Dwells

At fixed per-pulse SNR the bound falls as `N⁻³` in variance: `N` from the
energy and `N²` from the rms duration. The Doppler resolution, the bin
width `1/(NT)` of the filter bank (the radar engineering book, §8.3.1),
falls only as `1/N`. A frequency is a phase slope, and a slope is
measured best from points far apart: a longer dwell lengthens the lever
arm as well as adding energy.

**Example 7.18** (Longer dwells: N to the power −3/2). At 0 dB per pulse
the program tabulates the bound, the bin width and their ratio:

```text
--- Example 7.18: Longer dwells: N to the power -3/2
     N    CRB sd (Hz)   bin 1/(NT) (Hz)   bin / sd    sd N^1.5
      8      17.3652       125.000          7.20       392.93
     16       6.1033        62.500         10.24       390.61
     32       2.1547        31.250         14.50       390.04
     64       0.7615        15.625         20.52       389.90
    128       0.2692         7.812         29.02       389.86
  large-N limit of sd N^1.5: sqrt(3/(2 pi^2 T^2 SNR1)) = 389.85 Hz
```

`σ_f N^{3/2}` settles at `√(3/(2π²T² SNR₁)) = 389.85 Hz`. With 32 pulses
the bound is 2.155 Hz in a 31.25 Hz bin, 14.5 times finer than the
resolution, and the ratio grows as `√N`.

#### Exercises

**Exercise 7.15.** What velocity accuracy does a dwell of 32 pulses at
0 dB per pulse give at `λ = 0.1 m`?

<details><summary>Answer</summary>

The Doppler shift is `2v/λ`, so `σ_v = λσ_f/2 = 0.1 × 2.155/2 =
0.108 m/s`, about 0.39 km/h.

</details>

**Exercise 7.16.** With a fixed energy per dwell, is it better to send 32
pulses at 0 dB each or 64 pulses at half that per-pulse SNR (−3 dB)?

<details><summary>Answer</summary>

The bound is proportional to `1/(SNR₁ N(N² − 1))`. Halving `SNR₁` and
doubling `N` keeps `SNR₁ N` and multiplies `N² − 1` by about 4, so the
standard deviation falls by `√(32 × 1023/(64 × 0.5 × 4095)) = 0.4998`. The
longer dwell wins, provided the target stays in its cell, its Doppler
stays constant, and the total SNR stays above the threshold of
[§7.4.1](#741-the-threshold-effect).

</details>

## 7.4 Where the Bound Fails, and Where Quantum Mechanics Moves It

The bound is the curvature of the log-likelihood at the true
value and knows nothing about the rest of the landscape. Two consequences
follow: estimators that search a wide window fall off the bound below a
threshold SNR, and entangled states that beat the quantum shot-noise
limit do so only near a known working point.

### 7.4.1 The Threshold Effect

The bound promises an error that shrinks smoothly as `1/√SNR`. Real
estimators follow it down to a certain SNR and then fail abruptly. This
section measures the failure for delay and Doppler and explains it with
two populations of errors.

#### A Local Bound and a Global Search

The bound uses only the shape of the landscape near its true summit. The
maximum-likelihood estimate is the highest point of the *whole*
landscape: the delay where the correlation with the replica is largest
anywhere in the window, or the frequency where the periodogram peaks
anywhere in the band. At high SNR the true peak towers over the noise,
the estimate wanders only by the width set by the curvature, and the
bound describes it. As the SNR falls, the noise raises hills elsewhere,
and sooner or later one of them is taller than the true peak. The
estimate jumps there. Such an *outlier* is wrong by an amount of the
order of the search width, not of `1/√I`, and a few of them dominate the
mean-squared error. The road is sound down to a certain SNR, and below it
collapses.

`statkit.time_delay_mle` is the global search for a delay. It correlates
the echo with the replica by FFT, takes the highest point on a grid four
times finer than the samples, and refines it by Newton's method:

```python
g = np.fft.fft(x, axis=1) * np.conj(np.fft.fft(s, nfft)) / nfft
...
j = np.argmax(np.abs(np.fft.ifft(padded, axis=1)), axis=1)
lag = (j / big + 0.5) % 1.0 - 0.5                    # in units of the window
return _newton_peak(g, 2j * np.pi * np.fft.fftfreq(nfft, 1 / fs), lag * nfft / fs)
```

**Example 7.19** (The delay estimator below and above threshold). The
program sends 2000 echoes per cell (seed 701), with a true delay of 0.3
samples and a random phase, through the estimator, and divides the
mean-squared error by the bound:

```text
--- Example 7.19: The delay estimator below and above threshold
global delay MLE, 2000 echoes per cell (seed 701), unknown phase, true delay 0.3 samples
    SNR (dB)    rect: CRB sd    MSE/CRB     chirp: CRB sd    MSE/CRB
      13.18        147.3 ns      35.68            75.0 ns      39.04
      20.00         67.2 ns       3.20            34.2 ns       1.09
      30.00         21.2 ns       1.08            10.8 ns       1.02
  3 standard errors of MSE/CRB: 0.095
```

At the detection SNR of [Chapter 8](08-detection.md), 13.18 dB, both pulses are below
threshold, with mean-squared errors 36 and 39 times the bound: a target
that is just detected is not yet located to the Cramér–Rao accuracy. The
chirp reaches its bound by 20 dB (1.09, inside the 0.095 tolerance). The
rectangular pulse is still 3.2 times above it at 20 dB and comes within
10 % only by about 26 dB (Exercise 7.17). Its information lives in the
edges of [§7.3.2](#732-bandwidth-edges-and-accuracy). The correlation of a
rectangle is a triangle `2τ` wide whose sharp apex is the only feature
that knows the delay finely, and noise easily blunts and shifts it. The
chirp's compressed peak is narrow, `1/B` wide, so its main failure is a
noise peak elsewhere beating it, which stops sooner.

#### Doppler Outliers

Doppler shows the threshold in its cleanest form, because the search
band is the whole PRF interval and an outlier lands anywhere in it.
`statkit.tone_frequency_mle` finds the highest point of a 16-times
zero-padded periodogram and refines it by Newton's method.

**Example 7.20** (Doppler outliers). The program runs 3000 dwells of 32
pulses per row (seed 702) and counts errors larger than one Doppler bin,
`1/(NT) = 31.25 Hz`:

```text
--- Example 7.20: Doppler outliers
32 pulses, PRF 1 kHz, f_d = 230 Hz, 3000 records per row (seed 702)
    SNR/pulse  total SNR   CRB sd     rms error   MSE/CRB   errors > 1 bin (31.25 Hz)
     -20.0 dB    -4.9 dB   21.55 Hz    280.2 Hz     169.1    90.4 %
     -15.0 dB     0.1 dB   12.12 Hz    274.7 Hz     513.9    83.7 %
     -10.0 dB     5.1 dB    6.81 Hz    215.4 Hz     999.3    54.0 %
      -5.0 dB    10.1 dB    3.83 Hz     72.6 Hz     359.1     6.5 %
      -2.5 dB    12.6 dB    2.87 Hz      8.7 Hz       9.2     0.1 %
       0.0 dB    15.1 dB    2.15 Hz      2.2 Hz       1.0     0.0 %
       5.0 dB    20.1 dB    1.21 Hz      1.2 Hz       1.0     0.0 %
  a uniform guess over the 1 kHz band: rms error PRF/sqrt(12) = 288.7 Hz
```

At 0 and 5 dB per pulse there are no outliers and the mean-squared error
equals the bound. Between −5 and 0 dB per pulse (10 and 15 dB in total)
the outlier rate falls from 6.5 % to zero, and the ratio to the bound
from 359 to 1.0. At −20 dB per pulse 90 % of the estimates are outliers,
and the rms error, 280 Hz, approaches `PRF/√12 = 288.7 Hz`, the error of a
guess drawn uniformly from the band; the bound there says 21.55 Hz. Note
that `MSE/CRB` *rises* from 169 to 999 between −20 and −10 dB per pulse:
the bound shrinks faster than the outlier rate falls.

#### Two Populations of Errors

Below threshold the errors are a mixture: a fraction `1 − q` of inliers
near the truth, with variance near the bound, and a fraction `q` of
outliers spread over the band `W = PRF`, with mean square about `W²/12`.
Then

    MSE ≈ (1 − q) CRB + q W²/12.

The second term wins once `q` exceeds `12 CRB/W²`. Because the outlier
probability falls roughly exponentially with SNR, the mean-squared error
drops from `W²/12` to the bound within a few decibels: a cliff, not a
slope.

**Example 7.21** (Two populations of errors). The program splits the
errors of Example 7.20 at one bin and measures each population:

```text
--- Example 7.21: Two populations of errors
  SNR/pulse   outliers   inlier MSE/CRB   inlier rms   outlier rms   (1-q) CRB + q PRF^2/12 vs MSE
    -20.0 dB     90.4 %         0.50          15.3 Hz      294.6 Hz        0.960
    -15.0 dB     83.7 %         1.05          12.4 Hz      300.2 Hz        0.925
    -10.0 dB     54.0 %         1.18           7.4 Hz      293.0 Hz        0.970
     -5.0 dB      6.5 %         1.19           4.2 Hz      283.6 Hz        1.035
  at 0 dB/pulse an outlier rate of 12 CRB/PRF^2 = 5.57e-05 (1 in 17950) doubles the MSE
```

At 0 dB per pulse one outlier in 17,950 estimates would already double
the error. The outliers' rms, 284–300 Hz, is close to the 298 Hz of a
uniform error outside the central bin (Exercise 7.18). The inliers sit at
1.05–1.19 times the bound, except at −20 dB per pulse, where many of the
few "inliers" are lucky guesses that landed within a bin. The
two-population formula reproduces the mean-squared error to within 8 %.
Global bounds, such as that of Ziv and Zakai (1969), build in this
picture and follow the true error through the threshold; the Cramér–Rao
bound, a local curvature, cannot.

#### Exercises

**Exercise 7.17.** How much more SNR does the rectangular pulse need to
match the chirp's delay bound at 20 dB? Would its estimator attain that
bound there?

<details><summary>Answer</summary>

The bound is proportional to `1/(β² SNR)`, so it needs
`20 log₁₀(β_chirp/β_rect) = 5.86 dB` more: 25.86 dB. Nearly: 3000 echoes
there (seed 704) give `MSE/CRB = 1.09`. Between 20 dB (3.2) and 30 dB
(1.08) the rectangular pulse crosses its threshold, so the 5.86 dB is only
just enough.

</details>

**Exercise 7.18.** Show that a uniform error over a band of width `W` has
rms `W/√12`, 288.7 Hz for `W = 1 kHz`, and find the rms of an error
uniform over the band outside the central bin `|e| < b`, `b = 31.25 Hz`.

<details><summary>Answer</summary>

`E e² = (1/W)∫ e² de = W²/12` over `|e| < W/2`. Outside the bin,
`E e² = ∫_b^{W/2} e² de/(W/2 − b) = ((W/2)² + (W/2)b + b²)/3`, which gives
298.1 Hz: removing the central bin removes the smallest errors.

</details>

### 7.4.2 The Standard Quantum Limit and the Heisenberg Limit

Atomic clocks, magnetometers and interferometers all estimate a phase.
Qubits that acquire it independently obey a `1/√N` law, the shot noise
of [Chapter 3](03-limit-theorems.md)'s polling; entangled qubits can reach `1/N`. Fisher
information explains both, and its quantum version shows that no
measurement does better.

#### Product States

Prepare each of `N` qubits on the equator of the Bloch sphere and let it
precess in a field for a fixed time (the quantum mechanics book, §8.4.1),
acquiring a phase: `(|0⟩ + e^{iφ}|1⟩)/√2`, the Bloch vector
`(cos φ, sin φ, 0)`. Measured along a suitable equatorial axis it gives
"up" with `p = (1 − sin φ)/2`. With `p′ = −cos φ/2` and
`p(1 − p) = cos²φ/4`, each qubit carries `I = 1` at every `|φ| < π/2`, the
qubit-angle result of Example 7.4 in another coordinate. With `ν`
repetitions,

    δφ ≥ 1/√(νN),

the *standard quantum limit*: independent qubits are independent coins,
and their errors average down as the square root of their number.

**Example 7.22** (Product states: the standard quantum limit). With
`N = 10`, `ν = 100` and a true phase of 0.05 rad, the maximum-likelihood
estimate is `arcsin(1 − 2k/(νN))` from the total `k` of ups in 1000
shots. The program sums its exact error over the binomial law:

```text
--- Example 7.22: Product states: the standard quantum limit
N = 10 qubits, nu = 100 repetitions, phi = 0.05 rad, p = (1 - sin phi)/2 per qubit
  Fisher information per qubit (numerical): 1.00000000
  CRB 1/sqrt(N nu) = 0.03162 rad; exact rms error of the MLE 0.03164 rad
```

A thousand independent qubits, a thousand units of information: the rms
error is the bound to 0.1 %.

#### GHZ States

Now entangle the `N` qubits into a GHZ state (after Greenberger, Horne
and Zeilinger), `(|0…0⟩ + |1…1⟩)/√2`. Each qubit in `|1⟩` multiplies the
second branch by `e^{iφ}`, so the state becomes
`(|0…0⟩ + e^{iNφ}|1…1⟩)/√2`: the relative phase grows `N` times faster. A
parity measurement gives a binary outcome with `p = (1 − sin Nφ)/2`, so
`p′ = −N cos Nφ/2` and

    I = N²   per repetition,    δφ ≥ 1/(N√ν),

the *Heisenberg limit*. The GHZ experiment makes only `ν` binary
measurements, against `νN` for the product state, but each is worth `N²`
units because its probability moves `N` times faster.

**Example 7.23** (GHZ states: the Heisenberg limit). The program computes
the parity outcome's information numerically and sums the exact error of
`arcsin(1 − 2k/ν)/N` over the binomial law of 100 outcomes:

```text
--- Example 7.23: GHZ states: the Heisenberg limit
GHZ state of N = 10, nu = 100 parity measurements, p = (1 - sin N phi)/2
  Fisher information per repetition (numerical): 100.000000 (N^2 = 100)
  CRB 1/(N sqrt nu) = 0.01000 rad; exact rms error of the MLE 0.01008 rad
  gain over the product state: 3.139 (sqrt N = 3.162)
```

The GHZ estimate meets its bound of 0.01 rad to within 1 %, and its
advantage over the product state is 3.139, against `√10 = 3.162`.

#### The Quantum Cramér–Rao Bound

Could another measurement or another state do better? The *quantum Fisher
information* answers (Helstrom 1976; Braunstein and Caves 1994). For a
pure state that acquires the phase through a generator `G`,
`|ψ(φ)⟩ = e^{−iφG}|ψ⟩`,

    F_Q = 4 Var G = 4(⟨G²⟩ − ⟨G⟩²),

and the Fisher information of *any* measurement on the state is at most
`F_Q`: the quantum Cramér–Rao bound `δφ ≥ 1/√(ν F_Q)`. `F_Q` also says how
fast the state moves: the fidelity `|⟨ψ(φ)|ψ(φ + dφ)⟩|²` falls as
`1 − F_Q dφ²/4`. For `N` qubits `G = Σσ_z/2`. In the product state the `N`
variances of ¼ add, so `F_Q = N`; in the GHZ state `G` is `±N/2` with
probability ½ each, so `F_Q = N²`. The measurements above reach these
values, and no state of `N` qubits beats the GHZ state, since `G` cannot
spread beyond its range `[−N/2, N/2]`.

This is the delay bound in disguise. There the information was
`8π²β² SNR`, with `β²` the variance about its centroid of frequency, the
generator of time shifts; here it is four times the variance of the
generator of phase shifts. In both the mean drops out because a global
phase is unobservable, to the radar and to quantum mechanics alike. A
wide spread of the generator makes a state that changes fast under the
shift, and such a state is easy to locate.

**Example 7.24** (The quantum Fisher information 4 Var G). The program
builds the product and GHZ state vectors, computes `4 Var G` and the
fidelity curvature for a step of 10⁻⁴, and compares with
`statkit.phase_fisher`:

```text
--- Example 7.24: The quantum Fisher information 4 Var G
  N    product: 4 Var G   fidelity   GHZ: 4 Var G   fidelity   phase_fisher (product, ghz)
   1        1.0000         1.0000       1.0000       1.0000         1,     1
   2        2.0000         2.0000       4.0000       4.0000         2,     4
   5        5.0000         5.0000      25.0000      25.0000         5,    25
  10       10.0000        10.0000     100.0000     100.0000        10,   100
```

Both routes give `N` and `N²` at every size, the classical information of
the measurements of Examples 7.22 and 7.23.

#### Exercises

**Exercise 7.19.** A 100-qubit GHZ state is worth how many repetitions of
100 independent qubits? With `ν = 100`, what are the two bounds?

<details><summary>Answer</summary>

`N²/N = N = 100` repetitions, if decoherence acts on neither. With
`ν = 100` the bounds are `1/√(100 × 100) = 0.01` rad and
`1/(100 × 10) = 0.001` rad.

</details>

**Exercise 7.20.** Each qubit dephases, its coherence decaying as
`e^{−γt}`; the GHZ coherence decays as `e^{−Nγt}`. Estimating a frequency
`ω` with `φ = ωt` in a fixed total time, by repeated accumulations of
length `t`, compare the best information per unit time of the two states.

<details><summary>Answer</summary>

Dephasing multiplies the readout's contrast by `C`, and the information
at the working point by `C²`. Per unit time the information about `ω` is
`N t e^{−2γt}` for the product state and `N² t e^{−2Nγt}` for GHZ. The
first peaks at `t = 1/(2γ)`, the second at `t = 1/(2Nγ)`, both at
`N/(2eγ)`. With the accumulation time optimized, independent dephasing
erases the GHZ advantage entirely, which is why entanglement-enhanced
sensors fight decoherence first.

</details>

### 7.4.3 The Gain Is Local

The Heisenberg limit is a curvature at the working point, like every
Cramér–Rao bound. The GHZ likelihood repeats with period `2π/N` in `φ`,
and its readout cannot tell `Nφ` from `π − Nφ`.

#### A Confident Wrong Answer

The parity probability `(1 − sin Nφ)/2` takes the same value at `Nφ` and
`π − Nφ` and repeats every `2π` in `Nφ`. The estimator `arcsin(1 − 2p̂)/N`
returns the value with `|Nφ| ≤ π/2`. If the true phase lies outside
`|φ| ≤ π/(2N)`, the estimate is a different point on the same likelihood
ridge, and nothing in the data says so.

**Example 7.25** (A confident wrong answer). With `N = 10` and a true
phase of 0.2 rad, `Nφ = 2.0 > π/2`:

```text
--- Example 7.25: A confident wrong answer
GHZ, N = 10: true phi = 0.2 rad, N phi = 2.0 rad > pi/2
  noiseless parity probability p = 0.045351; estimate arcsin(1 - 2p)/N = 0.1142 rad
  (pi - N phi)/N = 0.1142 rad; the CRB sd is 0.0100 rad
  error 0.0858 rad = 8.6 CRB standard deviations
```

The estimate is `(π − Nφ)/N = 0.1142` rad, 8.6 bound standard deviations
from the truth, with a predicted uncertainty as small as ever. This is
the threshold effect in quantum dress, and the known-phase delay of
[§7.3.1](#731-a-signal-in-complex-gaussian-noise) again: a phase is
exquisitely precise and ambiguous by whole cycles.

#### How Much Must Be Known Beforehand

The GHZ gain is available only to an experimenter who already knows the
phase within `±π/(2N)`; the product state's window is `±π/2`, `N` times
wider.

**Example 7.26** (How well the phase must be known beforehand). The
program tabulates the noiseless estimates of both schemes:

```text
--- Example 7.26: How well the phase must be known beforehand
noiseless estimates, N = 10; GHZ is unambiguous only for |phi| <= pi/(2N) = 0.1571 rad
  true phi    product estimate    GHZ estimate
    0.05          0.0500             0.0500
    0.10          0.1000             0.1000
    0.15          0.1500             0.1500
    0.20          0.2000             0.1142
    0.25          0.2500             0.0642
    0.30          0.3000             0.0142
    0.40          0.4000            -0.0858
```

The product estimate is right throughout. The GHZ estimate is right up
to `π/20 = 0.157` rad and then folds back, to −0.086 rad for a true
0.4 rad. In practice a coarser measurement comes first and narrows the
phase into the GHZ window, as a radar resolves Doppler ambiguities by
combining measurements with different ambiguity intervals (the radar
engineering book, §8.4.1). In Bayesian terms ([Chapter 10](10-bayesian-inference.md)), the GHZ
measurement is optimal only with a prior narrower than its period; the
Cramér–Rao bound, which has no prior, cannot see the requirement.

#### Exercises

**Exercise 7.21.** For a 100-qubit GHZ state with `ν = 100`, how wide is
the unambiguous window, and what would a preliminary product-state
measurement need to keep the phase inside it?

<details><summary>Answer</summary>

`|φ| < π/200 = 0.0157` rad, against a bound of 0.001 rad. To stay inside
with three-standard-deviation confidence, a product-state measurement
needs a standard deviation of `π/600 = 0.0052` rad, about 36,500 qubit
shots, more than the 10,000 qubit uses of the GHZ measurement itself.
Practical schemes therefore climb a ladder of GHZ sizes, each narrowing
the phase into the window of the next.

</details>

**Exercise 7.22.** In Example 7.25 the bound at the true phase is
0.01 rad, yet the error is 0.086 rad with no noise at all. Does this
contradict the Cramér–Rao bound?

<details><summary>Answer</summary>

No. The bound limits the variance of *unbiased* estimators, a local
property. The folded estimator is badly biased near `φ = 0.2`: its mean
is near `(π − Nφ)/N` and moves opposite to `φ` (`ψ′ ≈ −1`). Its variance
is still about `1/(N²ν)`; its error is a bias, which the bound does not
limit. Only a global criterion, a prior or a bound such as Ziv and
Zakai's, accounts for it.

</details>

## Further reading

- R. A. Fisher, *Theory of statistical estimation*, Proceedings of the Cambridge Philosophical Society, 1925.
- C. R. Rao, *Information and the accuracy attainable in the estimation of statistical parameters*, Bulletin of the Calcutta Mathematical Society, 1945.
- H. Cramér, *Mathematical Methods of Statistics*, Princeton University Press, 1946.
- E. L. Lehmann and G. Casella, *Theory of Point Estimation*, 2nd ed., Springer, 1998.
- S. M. Kay, *Fundamentals of Statistical Signal Processing, Volume I: Estimation Theory*, Prentice Hall, 1993.
- D. C. Rife and R. R. Boorstyn, *Single-tone parameter estimation from discrete-time observations*, IEEE Transactions on Information Theory, 1974.
- J. Ziv and M. Zakai, *Some lower bounds on signal parameter estimation*, IEEE Transactions on Information Theory, 1969.
- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill, 2001.
- C. W. Helstrom, *Quantum Detection and Estimation Theory*, Academic Press, 1976.
- S. L. Braunstein and C. M. Caves, *Statistical distance and the geometry of quantum states*, Physical Review Letters, 1994.
