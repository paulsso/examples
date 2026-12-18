# Chapter 11 — Least Squares, Model Fitting and Spectral Estimation

Most measurements in physics end in a fit. A Rabi scan is a list of
up-counts at forty-one pulse lengths, and the experimenter wants one number,
the Rabi frequency, with an error bar. An antenna range samples a pattern at
two dozen angles, and the radar engineer wants a beamwidth. A radar dwell
gives thirty-two complex samples per range gate, and the signal processor
wants the Doppler spectrum. In each case a model is matched to many noisy
numbers, and the questions of the whole book return in practical form:
what is the best estimate, how uncertain is it, and how would we know if
the model itself were wrong?

The workhorse is *least squares*: choose the parameters that make the sum
of squared misfits smallest. This chapter shows when that rule is the best
possible (the Gauss–Markov theorem, and maximum likelihood for Gaussian
errors) and when it quietly fails: with wrong weights, with weights taken
from the data, and with a wrong model that the noise hides. The minimum χ²
is the check, and we derive its distribution and its blind spot. The last
part turns from parameters to a whole function, the power spectrum. The
periodogram, its obvious estimate, never converges however long the
record; Bartlett's and Welch's averages repair it, and windows decide
whether a slow target can be seen next to 40 dB of ground clutter.

After the chapter you can solve a linear model stably, quote honest
covariances, read a χ² value for what it can and cannot say, fit binomial
counts by iteratively reweighted least squares (the maximum-likelihood
estimate of [Chapter 6](06-maximum-likelihood.md#632-maximum-likelihood), with the Fisher-information errors of [Chapter 7](07-cramer-rao.md)),
and estimate a spectrum with a known variance and resolution. The tools are
`statkit`'s `linear_fit`, `fit_rabi`, `pearson_chi2`, `periodogram`,
`welch_psd` and their helpers. Every number is printed
and checked by `book/examples/ch11.py`, and the notebook
`notebooks/ch11-least-squares-spectra.ipynb` draws the figures described
here in words. The Kalman filter of [Chapter 12](12-kalman-sequential.md) is least squares done one
measurement at a time.

## 11.1 The Linear Model and Least Squares

A model is *linear* when the predictions are a linear combination of the
parameters, however nonlinear they are in the independent variable. A
parabola `c₀ + c₁u + c₂u²` is linear in `(c₀, c₁, c₂)`; the Rabi curve
`A sin²(πft) + B` is linear in `A` and `B` but not in `f`. Everything
about linear models follows from one picture: projection onto a subspace.

### 11.1.1 Least Squares as a Projection

This section sets up the notation, derives the normal equations, and shows
why the course code solves them by QR.

#### The Model and the Normal Equations

Collect `n` measurements in a vector `y` and `p` parameters in `β`. A
linear model says

    y = Xβ + ε,

where the *design matrix* `X` (`n × p`) is known and `ε` is the noise.
Column `j` of `X` is the derivative of the prediction with respect to
`β_j` at every data point. We assume `X` has full rank `p`, `E[ε] = 0`
and, for now, `Cov ε = σ²1` (equal, uncorrelated errors; `1` is the
identity). Nothing is assumed yet about the *shape* of the noise
distribution. The least-squares estimate minimizes
`S(β) = ‖y − Xβ‖²`. Setting the gradient `−2Xᵀ(y − Xβ)` to zero gives the
*normal equations*

    XᵀX β̂ = Xᵀy,      β̂ = (XᵀX)⁻¹Xᵀy.

The name is geometric: the residual `r = y − Xβ̂` is *normal* to every
column of `X`. The fitted values `ŷ = Xβ̂` are the orthogonal projection of
`y` onto the `p`-dimensional space of all predictions the model can make,
and the projector is the *hat matrix*

    H = X(XᵀX)⁻¹Xᵀ,      ŷ = Hy,      r = (1 − H)y.

A projection is symmetric and idempotent (`H² = H`: projecting twice
changes nothing), so its eigenvalues are `p` ones and `n − p` zeros, and
`tr H = p`. That count returns as the degrees of freedom of
[§11.2.1](#1121-chi-square-and-its-degrees-of-freedom).

Two pictures help. Gauss's: tie each data point to the curve with a spring
of equal stiffness; the stored energy is proportional to `S(β)`, and the
curve settles where the pulls balance. A far point pulls hard, which is why
one outlier drags a fit. And a shadow: the data vector lives in `n`
dimensions, the model reaches only a `p`-dimensional floor, and least
squares takes the shadow cast by a light straight overhead. The residual is
the vertical stick from the floor to the data, at right angles to the
floor.

The running radar example is an antenna pattern. A uniformly illuminated
line aperture radiates `sinc²u`, with `u = (D/λ) sin(angle)` and
`sinc u = sin(πu)/(πu)`, and its half-power beamwidth is `0.8859 λ/D` (the
radar engineering book, §2.2.1). Engineers often model the main lobe as a
Gaussian beam, a parabola in decibels, `G_dB ≈ c₀ + c₁u + c₂u²`, with
boresight `−c₁/(2c₂)` and 3 dB beamwidth `2√(3.0103/(−c₂))`. We measure at
25 points `u = −0.60, −0.55, …, 0.60`, so `X` is `25 × 3`, with columns
`1`, `u` and `u²`.

**Example 11.1** (An exact fit recovers the coefficients). The program fits
noise-free data `y = 1 + 2u − 3u²` with `linear_fit(X, y, sigma)`, which
returns the estimate, the covariance `σ²(XᵀX)⁻¹` and the minimum χ², then
checks the hat matrix and the normal equations on noisy data:

```text
--- Example 11.1: An exact fit recovers the coefficients
design X: 25 x 3, columns 1, u, u^2 at u = -0.60, -0.55, ..., 0.60
noise-free y = 1 + 2u - 3u^2: beta = [1.000000000000, 2.000000000000, -3.000000000000], chi2_min < 1e-20
sigma = 0.2: sd(beta) = [0.06008, 0.11094, 0.34484]
sum u^2 = 3.2500, so sd(slope) = sigma/sqrt(sum u^2) = 0.11094
hat matrix H: max |H^2 - H| < 1e-13, trace 3.000000, eigenvalues 3 x 1 and 22 x 0
noisy data (seed 1101): max |X^T r| < 1e-11, the residual is normal to the columns
```

The coefficients return to twelve digits. The covariance does not depend on
`y` at all: it is fixed by the design and the noise level, so error bars can
be computed before going to the antenna range, which is what makes
experiment design possible. The slope's error is exactly `σ/√(Σu²)` because
the design is symmetric: `Σu = Σu³ = 0` decouples the slope column from
the other two. The residual of the noisy fit is orthogonal to the columns
to rounding. That holds for any data, right model or wrong; it is a
property of the method, not a sign of a good fit.

#### QR Instead of the Normal Equations

Forming `XᵀX` is a numerical mistake. The *condition number* `κ(X)`, the
ratio of the largest to the smallest singular value, bounds how much
relative errors can be amplified (the computational-physics book, §2.2.1),
and `κ(XᵀX) = κ(X)²`. In double precision a solution loses about `log₁₀ κ`
digits; through the normal equations it loses twice as many. The cure is to
factor `X = QR`, with orthonormal columns in `Q` and `R` upper triangular.
Then `XᵀX = RᵀR`, the normal equations reduce to `Rβ̂ = Qᵀy`, and the
covariance is `R⁻¹R⁻ᵀ`. `linear_fit` does this after dividing each row by
its `σᵢ`:

```python
Xw, yw = X / s[:, None], np.asarray(y, float) / s
q, r = np.linalg.qr(Xw)
beta = np.linalg.solve(r, q.T @ yw)
rinv = np.linalg.inv(r)
return beta, rinv @ rinv.T, float(np.sum((yw - Xw @ beta) ** 2))
```

**Example 11.2** (The normal equations square the condition number). The
program fits exact data in the centred quadratic design and in a quintic
`1, u, …, u⁵` on the narrow interval `u ∈ [0.4, 0.6]`, where the columns
are nearly parallel:

```text
--- Example 11.2: The normal equations square the condition number
design                      kappa(X)     kappa(X^T X)   error, normal eqs   error, QR
quadratic, u in [-0.6, 0.6]  8.77e+00     7.69e+01        < 1e-13          < 1e-13
quintic, u in [0.4, 0.6]     1.00e+07     1.00e+14        > 1e-6           < 1e-8
```

For the quadratic, `κ = 8.8` and both methods are exact to rounding. The
quintic has `κ(X) = 10⁷` and `κ(XᵀX) = 10¹⁴`: the normal equations keep
fewer than six digits, QR more than eight, within the `κε` the theory
predicts. The errors themselves are rounding, and their digits depend on
the linear-algebra library, so the program prints and checks bounds that
hold on any machine. The lesson does not depend on the library: the normal
equations lose about `log₁₀ κ ≈ 7` more digits than QR.

#### Exercises

**Exercise 11.1.** Derive the normal equations by differentiating
`S(β) = (y − Xβ)ᵀ(y − Xβ)`, and show that `H` is symmetric, idempotent and
of trace `p`.

<details><summary>Answer</summary>

`S = yᵀy − 2βᵀXᵀy + βᵀXᵀXβ`, so `∇S = −2Xᵀy + 2XᵀXβ = 0` at
`XᵀXβ̂ = Xᵀy`; the Hessian `2XᵀX` is positive definite, so this is a
minimum. `Hᵀ = H` because `(XᵀX)⁻¹` is symmetric;
`H² = X(XᵀX)⁻¹(XᵀX)(XᵀX)⁻¹Xᵀ = H`; and by the cyclic property
`tr H = tr((XᵀX)⁻¹XᵀX) = tr 1_p = p`.

</details>

**Exercise 11.2.** Compute `κ` of the quadratic design at the 25 antenna
points when `u` runs from 0 to 1.2 instead of −0.6 to 0.6, and from 1.4 to
2.6. The set of parabolas is the same; why does the origin matter?

<details><summary>Answer</summary>

The program gives 8.77 centred, 18.2 on `[0, 1.2]` and 241 on
`[1.4, 2.6]`. Far from the origin the columns `1`, `u`, `u²` rise
together and are nearly parallel, so the data barely distinguish the
coefficients, which then move a lot in compensating directions. The fitted
curve is as well determined as before; the individual coefficients are
not. Centring the variable is the cheapest cure.

</details>

### 11.1.2 The Gauss–Markov Theorem

Least squares is easy; is it good? This section shows it is unbiased,
computes its covariance, proves that no linear unbiased rival does better,
and identifies it with maximum likelihood for Gaussian noise.

#### Unbiasedness and the Covariance

Substituting the model, `β̂ = β + (XᵀX)⁻¹Xᵀε`: the truth plus a linear
transformation `A = (XᵀX)⁻¹Xᵀ` of the noise. Since `E[ε] = 0`, `β̂` is
*unbiased* ([Chapter 6](06-maximum-likelihood.md)) for every `β`, and by `Cov(Aε) = A Cov(ε) Aᵀ`,

    Cov β̂ = σ²(XᵀX)⁻¹XᵀX(XᵀX)⁻¹ = σ²(XᵀX)⁻¹.

Only the first two moments of `ε` were used. The model must be right: if
`E[y]` is outside the column space, "truth plus noise" fails, and
[§11.2.2](#1122-a-wrong-model-that-passes) shows what happens then.

**Example 11.3** (Unbiased, with covariance σ²(XᵀX)⁻¹). The program fits
4000 replicas of a correct quadratic model, `c = (0, 1.7, −16.5)` dB with
0.2 dB noise (seed 1111):

```text
--- Example 11.3: Unbiased, with covariance sigma^2 (X^T X)^-1
4000 replicas of a correct quadratic model (seed 1111), true c = [0, 1.7, -16.5], sigma = 0.2 dB
mean c = [0.0001, 1.6968, -16.4989]
        var over replicas   sigma^2 (X^T X)^-1
  c0     0.003540            0.003610
  c1     0.012545            0.012308
  c2     0.115569            0.118915
corr(c0, c2): replicas -0.745, formula -0.746
```

The means sit on the truth, and the variances on `σ²(XᵀX)⁻¹`, within two
standard errors (2.2 % for a variance from 4000 draws). The intercept and the curvature are
anticorrelated at −0.75, the closed form `−Σu²/√(nΣu⁴)`: raising the
curvature can be compensated by raising the peak. Quoting their errors as
independent would misstate the error of anything that combines them, such
as the beamwidth.

#### Best Among Linear Unbiased Estimators

An estimator is *linear* if it is a fixed matrix times the data,
`β̃ = By`. The **Gauss–Markov theorem** (Gauss 1823) states that among all
linear unbiased estimators least squares has the smallest covariance:
`Cov β̃ − Cov β̂` is positive semidefinite, so every linear combination
`aᵀβ` has its smallest variance in least squares. It is BLUE, the *best
linear unbiased estimator*. The proof (Exercise 11.3) writes `B = A + C`;
unbiasedness for every `β` forces `CX = 0`, the cross terms
`ACᵀ = (XᵀX)⁻¹(CX)ᵀ` vanish, and `Cov β̃ = Cov β̂ + σ²CCᵀ`. Any departure
from least squares adds variance and buys nothing. In the spring picture,
every linear unbiased rule is a way of letting the data pull the curve;
least squares lets each point pull in proportion to the information it
carries.

**Example 11.4** (A rival linear unbiased estimator). A quick engineer takes
the parabola through three points, `u = −0.6, 0, 0.6`. It is linear and
unbiased, but it ignores 22 points:

```text
--- Example 11.4: A rival linear unbiased estimator
three-point estimator: the parabola through u = -0.6, 0, 0.6 (unbiased: B X = 1)
max |B X - 1| < 1e-12, max |C X| < 1e-12
        var, three-point   var, least squares   ratio
  c0     0.040000           0.003610          11.08
  c1     0.055556           0.012308          4.51
  c2     0.462963           0.118915          3.89
Cov(rival) - Cov(LS) = sigma^2 C C^T (max deviation < 1e-14); its eigenvalues 0.00908, 0.04325, 0.37136
```

The three-point slope has variance `2σ²/1.2² = 0.0556`, 4.5 times the
least-squares value, and the intercept is 11 times worse, one point against
twenty-five. The covariance difference equals `σ²CCᵀ` and its eigenvalues
are positive: the theorem, checked.

#### Least Squares as Maximum Likelihood

If the noise is Gaussian, `ε ~ N(0, σ²1)`, the log-likelihood ([Chapter 6](06-maximum-likelihood.md))
is `ℓ = −n ln σ − ‖y − Xβ‖²/(2σ²) + const`. Its maximum over `β` is the
least-squares estimate for any `σ`, and the MLE of the variance is
`RSS/n`, with `RSS = ‖y − Xβ̂‖²`. The Fisher information for `β`
([Chapter 7](07-cramer-rao.md)) is `XᵀX/σ²`, whose inverse is exactly the least-squares
covariance: with Gaussian errors least squares attains the Cramér–Rao
bound at every `n`, one of the cases where an efficient estimator exists.
The likelihood landscape of a linear Gaussian model is an exact
paraboloid, with the same curvature everywhere.

**Example 11.5** (Least squares is the Gaussian maximum likelihood). The
program maximizes the Gaussian likelihood of the noisy antenna data
numerically (BFGS over `c` and `ln σ`) and compares:

```text
--- Example 11.5: Least squares is the Gaussian maximum likelihood
antenna data (seed 1101), sigma treated as unknown:
  maximum likelihood (BFGS): c = [0.0144, 1.6761, -16.4943], sigma_ML = 0.1978
  least squares (QR):        c = [0.0144, 1.6761, -16.4943], sqrt(RSS/n) = 0.1978, sqrt(RSS/(n - p)) = 0.2109
Fisher information X^T X / sigma^2 inverted: equals cov of linear_fit (max deviation < 1e-14)
```

The fits agree, and `σ̂_ML = √(RSS/n)` is below the unbiased
`√(RSS/(n − p))` of [§11.2.1](#1121-chi-square-and-its-degrees-of-freedom).
Without Gaussian noise, least squares is still BLUE, but a nonlinear
estimator may beat it (Exercise 11.4). Efficiency belongs to an estimator
*and* a noise law together.

#### Exercises

**Exercise 11.3.** Prove the Gauss–Markov theorem: write any linear
unbiased estimator as `β̃ = (A + C)y` with `A = (XᵀX)⁻¹Xᵀ`, and show that
`CX = 0` makes `Cov β̃ − Cov β̂ = σ²CCᵀ`. Then compute the slope variance for
the 25-point design and for 100 points over the same span.

<details><summary>Answer</summary>

Unbiasedness for every `β` forces `(A + C)X = 1`, hence `CX = 0`. Then
`Cov β̃ = σ²(A + C)(A + C)ᵀ = σ²(AAᵀ + CCᵀ)`, because
`ACᵀ = (XᵀX)⁻¹(CX)ᵀ = 0`, and `σ²AAᵀ = σ²(XᵀX)⁻¹`. The slope variance is
`σ²/Σu² = 0.04/3.25 = 0.012308`; with 100 points it is 0.003267, 3.77
times smaller for four times the points (the span is fixed).

</details>

**Exercise 11.4.** For Laplace noise of scale `b`, the sample mean of `n`
values has variance `2b²/n` and the median asymptotically
`1/(4f(0)²n)` with `f(0) = 1/(2b)`. Find the efficiency of least squares
relative to the median, and check it by simulation.

<details><summary>Answer</summary>

The median's variance is `b²/n`, half the mean's: least squares has
efficiency 0.5. The program draws 4000 samples of `n = 201` (seed 1119)
and finds `var(mean)/var(median) = 1.753`; the factor 2 is approached
slowly because the Laplace density has a cusp. Heavy tails are where the
springs are most easily dragged.

</details>

### 11.1.3 Weighted and Generalized Least Squares

Real errors are rarely equal: antenna measurements off boresight are
noisier, photon counts have variance equal to their mean, radar samples are
correlated. This section handles `Cov ε = σ²V` for any positive definite
`V`.

#### Whitening

Factor `V = LLᵀ` (Cholesky, or `L = diag(σᵢ)` for independent errors) and
multiply the model by `L⁻¹`. The transformed noise has covariance
`σ²L⁻¹VL⁻ᵀ = σ²1`: it is white. Ordinary least squares on the whitened
problem is BLUE, and expanding it gives *generalized least squares*
(Aitken 1935), with `W = V⁻¹`,

    β̂_W = (XᵀWX)⁻¹XᵀWy,      Cov β̂_W = σ²(XᵀWX)⁻¹.

For independent errors `W = diag(1/σᵢ²)`: the springs get stiffnesses
`1/σᵢ²`, so a precise point holds the curve tightly and a vague one barely
tugs. `linear_fit` takes `sigma` as a scalar or one value per point and
whitens by dividing each row. Whitening is a strategy worth remembering:
undo the noise's correlations and unequal scales first, then use the method
built for white noise.

**Example 11.6** (Whitening unequal errors). The antenna errors now grow
toward the edges, `σᵢ = 0.2(1 + |uᵢ|)` dB, and the data come from the
correct quadratic (seed 1112):

```text
--- Example 11.6: Whitening unequal errors
sigma_i = 0.2 (1 + |u_i|): 0.20 dB at boresight, 0.32 dB at the edges (seed 1112)
linear_fit with sigma per point: c = [0.0115, 1.6051, -15.8205] +- [0.0697, 0.1610, 0.4743]
explicit (X^T W X)^-1 X^T W y, W = diag(1/sigma_i^2): max difference < 1e-10
chi2_min = 14.63 on 22 dof, p = 0.878
```

`linear_fit` agrees with the explicit weighted normal equations to
rounding, and a correct model passes its χ² test, as it should most of the
time.

#### The Price of Ignoring the Weights

Ordinary least squares on such data is still unbiased, but its covariance
is the *sandwich*

    Cov β̂_OLS = σ²(XᵀX)⁻¹XᵀVX(XᵀX)⁻¹,

bread on both sides, meat in the middle, which is never smaller than
`σ²(XᵀWX)⁻¹`. Two mistakes are possible: losing precision by using the
wrong weights, and, worse, *reporting* the naive `σ̄²(XᵀX)⁻¹` as if the
errors were equal.

**Example 11.7** (The price of ignoring the weights). For the same errors,
4000 replicas (seed 1113) are fitted both ways:

```text
--- Example 11.7: The price of ignoring the weights
4000 replicas (seed 1113); variances of the curvature c2:
  weighted (GLS):   formula 0.22496   replicas 0.22652
  unweighted (OLS): sandwich 0.23530  replicas 0.23657  (naive mean(sigma^2) (X^T X)^-1: 0.20858)
efficiency of OLS: c0 0.949, c1 0.971, c2 0.956; min eigenvalue of sandwich - GLS 1.1e-06
```

With errors varying by only a factor of 1.6, OLS keeps 95–97 % of the
information: weighting wrongly costs little. But the naive error formula
gives 0.209 for the curvature's variance, 11 % below its true 0.235, which
the sandwich and the replicas agree on. Reporting wrongly misleads.
[§11.3.3](#1133-what-the-weights-are-worth) meets weights that vary by a
factor of 13, and a much larger loss.

#### Exercises

**Exercise 11.5.** Show that ordinary least squares on `L⁻¹y, L⁻¹X` gives
`(XᵀWX)⁻¹XᵀWy` with `W = V⁻¹`, and that its minimum is
`(y − Xβ̂)ᵀW(y − Xβ̂)`.

<details><summary>Answer</summary>

With `X̃ = L⁻¹X`, `X̃ᵀX̃ = Xᵀ(LLᵀ)⁻¹X = XᵀWX` and `X̃ᵀL⁻¹y = XᵀWy`, so the
normal equations become the weighted ones. The whitened residual
`L⁻¹(y − Xβ̂)` has squared norm `(y − Xβ̂)ᵀW(y − Xβ̂)`.

</details>

**Exercise 11.6.** `n` measurements of one constant have variance `σ²` and
pairwise correlation `ρ` (a shared systematic offset). Show that the plain
average is the GLS estimate and that its variance is
`σ²(1 + (n − 1)ρ)/n`. What does more data buy as `n → ∞`?

<details><summary>Answer</summary>

`V = (1 − ρ)1 + ρ11ᵀ` has `V1 = (1 + (n − 1)ρ)1`, so `V⁻¹1 ∝ 1` and the GLS
weights are equal. The variance is `σ²1ᵀV1/n² = σ²(1 + (n − 1)ρ)/n → σ²ρ`.
The common offset never averages away, the pundit of [Chapter 4](04-monte-carlo.md#441-the-variance-of-a-correlated-mean) again: many
quotes, one opinion. A correlated error must be modelled or calibrated.

</details>

## 11.2 Chi-Square and Checking the Model

A fit always returns numbers; whether they mean anything depends on the
model. The standard check is the minimum χ². This sub chapter derives its
distribution, shows a wrong model that passes it while biasing the answer,
and gives Pearson's form for counts.

### 11.2.1 Chi-Square and Its Degrees of Freedom

With known `σᵢ`, the minimum of the whitened sum of squares,
`χ²_min = Σᵢ(yᵢ − (Xβ̂)ᵢ)²/σᵢ²`, is the third value `linear_fit` returns.

#### Residuals Live in n − p Dimensions

In whitened units, if the model is right the residual is

    r = (1 − H)(Xβ + ε) = (1 − H)ε,

because `(1 − H)X = 0`: the projection removes the true signal with the
rest of the column space. The residual is the noise projected onto `n − p`
dimensions. For Gaussian noise, rotate coordinates so that the first `p`
axes span the column space; the noise is still independent standard
Gaussian, and `1 − H` keeps the last `n − p` components. So

    χ²_min = ‖(1 − H)ε‖²/σ² ~ χ²(n − p),

with mean `n − p` and variance `2(n − p)` ([Chapter 2](02-counting-noise.md#231-gaussian-chi-square-and-gamma-laws)). Each fitted
parameter is a little hand that pushes the curve toward the points and
hides one dimension of scatter. The mean, `E[RSS] = σ²(n − p)`, needs no
Gaussian assumption (Exercise 11.7). Pearson (1900) introduced the χ² test
of fit counting `n` degrees of freedom even after fitting; Fisher (1922)
showed that each fitted parameter removes one.

**Example 11.8** (χ²_min of a correct model is χ²(n − p)). The 4000
correct-model replicas of Example 11.3 give 4000 values of `χ²_min`:

```text
--- Example 11.8: chi2_min of a correct model is chi2(n - p)
the 4000 correct-model replicas of Example 11.3: chi2_min mean 22.004, variance 44.98
chi2(22): mean 22, variance 44; 95 % point 33.924, exceeded in 0.0558 of replicas
trace(1 - H) = 22.000000
```

Mean 22.0 and variance 45 against 22 and 44 (the variance's standard error
is about 1.1), and the 5 % test rejects 5.6 % of correct fits, 1.7
standard errors from 5 %. A correct model fails a 5 % test one time in
twenty by construction: that is the size of the test ([Chapter 8](08-detection.md#811-hypotheses-size-and-power)).

#### Estimating σ from the Residuals

If `σ` is unknown, `σ̂² = RSS/(n − p)` is unbiased, while the maximum
likelihood `RSS/n` is low by `(n − p)/n`, 12 % here. Once `σ` is estimated
from the residuals the χ² test is spent, and a standardized coefficient
`(β̂_j − β_j)/sd̂` follows Student's `t(n − p)` rather than a Gaussian,
because its denominator fluctuates too.

**Example 11.9** (Estimating σ from the residuals). Over the same replicas
the program averages both estimates and measures the coverage of the slope
interval `ĉ₁ ± q·sd̂` built from `RSS/22`:

```text
--- Example 11.9: Estimating sigma from the residuals
true sigma^2 = 0.04; over the 4000 replicas: mean RSS/(n - p) = 0.04001, mean RSS/n = 0.03521
RSS/n is low by the factor (n - p)/n = 0.88
slope interval c1 +- q sd_hat with sigma estimated: coverage 0.9467 with Student t(22) q = 2.0739, 0.9357 with q = 1.96
```

`RSS/22` averages to the true 0.0400 and `RSS/25` to 0.0352. With `σ`
estimated, the Gaussian 1.96 covers 93.6 % and Student's 2.074 restores
94.7 %, within Monte Carlo error of 95 %. Coverage, the net thrown many
times of [Chapter 9](09-confidence-intervals.md#911-what-a-confidence-interval-promises), is the yardstick. At five degrees of freedom the gap is
large: the `t` quantile is 2.57.

#### Exercises

**Exercise 11.7.** Show that `E[RSS] = σ² tr(1 − H) = σ²(n − p)` for a
correct linear model, without assuming Gaussian errors.

<details><summary>Answer</summary>

`RSS = εᵀ(1 − H)ε`, because `1 − H` is a symmetric projection, and
`E[εᵀMε] = tr(M E[εεᵀ]) = σ² tr M`. A projection's trace is its rank,
`n − p`. For the antenna design `tr(1 − H) = 22`.

</details>

**Exercise 11.8.** A Stern–Gerlach magnet is calibrated by a straight-line
fit of the spot deflection at 12 field gradients with unknown, equal
errors; `RSS = 0.33 mm²`. Estimate `σ`, and give the quantile for a 95 %
interval on the slope.

<details><summary>Answer</summary>

Two parameters leave 10 degrees of freedom: `σ̂² = 0.033 mm²`,
`σ̂ = 0.18 mm`. The interval uses the `t(10)` quantile 2.228; the Gaussian
1.96 would cover only 92 %.

</details>

### 11.2.2 A Wrong Model That Passes

The χ² test is meant to catch wrong models. Here is one that is wrong, fits
beautifully, passes its test, and biases the quantity we care about by
three standard deviations.

#### The Gaussian-Beam Fit

The truth is a uniform aperture with a small pointing error,
`G = sinc²(u − 0.05)` in dB, whose half-power points lie where
`sinc² = ½`, at `|u − 0.05| = 0.442946`: true beamwidth 0.8859. The model
is the Gaussian-beam parabola. Near the peak the two agree, because
`20 log₁₀|sinc u|` starts with a `u²` term, but a ±0.6 scan reaches past
the half-power points, where the fourth-order term matters.

**Example 11.10** (The Gaussian-beam fit to a sinc² pattern). The pattern is
measured at the 25 points with 0.2 dB noise (seed 1101) and fitted:

```text
--- Example 11.10: The Gaussian-beam fit to a sinc^2 pattern
antenna pattern: uniform aperture sinc^2(u - 0.05) in dB, 25 points u = -0.6..0.6, noise 0.2 dB (seed 1101)
quadratic fit: c = [0.0144, 1.6761, -16.4943] +- [0.0601, 0.1109, 0.3448]
chi2_min = 24.46 on 25 - 3 = 22 dof, p = 0.324
boresight -c1/(2 c2) = 0.0508, 3 dB beamwidth 2 sqrt(3.0103/-c2) = 0.8544
truth: boresight 0.05, beamwidth 2 x 0.442946 = 0.8859
```

By every routine check this is a good fit: `χ²_min = 24.46` on 22 degrees
of freedom, `p = 0.324`, and the boresight 0.0508 on the true 0.05. The
beamwidth is 0.854 against 0.886, 3.6 % low. Noise, or the model? One
experiment cannot say.

#### Misfit as a Noncentrality

Let the true means be `μ`, not necessarily in the column space. Then
`r = (1 − H)μ + (1 − H)ε`: projected noise plus a fixed vector, the part of
the truth the model cannot reach. `χ²_min` becomes a *noncentral*
`χ²(n − p, λ)` with

    λ = ‖(1 − H)μ‖²/σ²,

mean `n − p + λ` and variance `2(n − p) + 4λ`. The estimator converges to
`β* = (XᵀX)⁻¹Xᵀμ`, the best approximation *within the model*: the shadow
of `μ`, with the stick from shadow to `μ` adding `λ` to every χ². The key is
the scaling. The misfit vector is fixed, so `λ ∝ 1/σ²`, while the bias
`β* − β_physical` does not depend on `σ` at all. Noise hides a model error
while the parameters stay exactly as biased as with perfect data.

**Example 11.11** (The misfit is a noncentrality). The program fits the
noise-free pattern to find `β*` and `λ`, then fits 4000 noisy replicas
(seed 1102):

```text
--- Example 11.11: The misfit is a noncentrality
noise-free fit (the estimator's limit): c = [0.0502, 1.7366, -16.4081], boresight 0.0529, beamwidth 0.8567
misfit noncentrality lambda = |(1 - H) g|^2 / sigma^2 = 6.232
noise-free residual (dB) at u = -0.6, -0.4, 0.05, 0.4, 0.6: -0.305, +0.155, -0.096, +0.054, -0.043
4000 noisy replicas (seed 1102):
  mean c = [0.0503, 1.7350, -16.4057]
  var(c1) = 0.013195 (Gauss-Markov 0.012308), var(c2) = 0.11953 (0.11891)
  mean chi2_min = 28.022 (22 + lambda = 28.232)
```

The replicas centre on the noise-free fit; there are no "true"
coefficients, since the truth is not a parabola. Their covariance is still
`σ²(XᵀX)⁻¹`, since the covariance argument never used the mean. (The
`var(c₁)` line sits 3.2 standard errors high; other seeds scatter around
the exact formula, and a 4-standard-error tolerance absorbs such
fluctuations.) The mean `χ²_min` is `22 + λ` within two standard errors. The misfit
residual is a smooth M: negative at boresight, positive on the shoulders,
negative at the edges. Even infinitely many measurements of this kind
converge to a beamwidth of 0.8567, not 0.8859.

#### Power of the Test and Bias of the Beamwidth

The test rejects when `χ²_min` exceeds 33.92, the 95 % point of `χ²(22)`.
Its *power* against this wrong model ([Chapter 8](08-detection.md)) is
`P(χ²(22, 6.23) > 33.92)`.

**Example 11.12** (A test with little power and a biased beamwidth). The
program measures the rejection rate and the beamwidth over the replicas,
and tabulates power and bias (in units of the beamwidth's own standard
deviation) against the noise level:

```text
--- Example 11.12: A test with little power and a biased beamwidth
beamwidth over replicas: mean 0.8569, sd 0.0090; bias vs truth -0.0290 = -3.2 sd
chi2 test rejects at 5 % in 0.224 of replicas (noncentral chi2(22, lambda): 0.230)
noise sigma (dB)   lambda    power of the 5 % test   bias / sd(beamwidth)
      0.40            1.56         0.083                  -1.6
      0.20            6.23         0.230                  -3.2
      0.10           24.93         0.866                  -6.5
      0.05           99.71         1.000                 -12.9
```

At 0.2 dB the test catches the wrong model in 22 % of experiments (23 %
predicted), while the beamwidth is biased by 3.2 standard deviations in
*every* experiment. More than three experiments in four report
`0.857 ± 0.009` with a clean χ², wrong by three error bars. At 0.4 dB the
test is nearly blind and the bias is hidden in the noise; at 0.05 dB the
test always rejects and the bias is 13 standard deviations. The absolute
bias, 0.029, is the same in every row; only our ability to see it changes.
Passing a χ² test means "not detectably wrong at this noise level", never
"right". The defences are physical (fit the right shape, Exercise 11.10)
or a look at the *pattern* of residuals: twenty-five residuals tracing an M
are a signature even when their sum of squares is unremarkable.

#### Exercises

**Exercise 11.9.** Using `λ = 6.23(0.2/σ)²`, find the noise level at which
the test detects the wrong model with probability 0.9.

<details><summary>Answer</summary>

`P(χ²(22, λ) > 33.92) = 0.9` at `λ = 27.06`, so
`σ = 0.2√(6.232/27.06) = 0.0960 dB`. By then the beamwidth bias is 6.7
standard deviations.

</details>

**Exercise 11.10.** Add `u³` and `u⁴` to the design and repeat. What happens
to `λ`, the beamwidth bias and its standard deviation? (Find the
half-power points numerically.)

<details><summary>Answer</summary>

`λ = 0.052`: the quartic captures the `sinc²` shape over this scan. The
noise-free beamwidth is 0.8870 against 0.8859, but the standard deviation
over 400 replicas rises from 0.0090 to 0.0148. The mean squared error,
bias² plus variance, settles the trade: 0.00092 for the parabola, 0.00022
for the quartic.

</details>

### 11.2.3 Pearson's Chi-Square for Counts

Quantum experiments produce counts. For counts the χ² takes Pearson's
form, and the degrees-of-freedom argument holds asymptotically.

#### Pearson's X² for Binomial Counts

Let `m` settings give `kᵢ` "up" outcomes in `n` shots, with model
probabilities `pᵢ(θ)` depending on `q` parameters. Pearson's statistic is

    X² = Σᵢ (kᵢ − npᵢ)²/(npᵢ(1 − pᵢ)),

each term a squared deviation in units of the binomial standard deviation,
nearly Gaussian when `npᵢ(1 − pᵢ)` is not small ([Chapter 3](03-limit-theorems.md#32-the-central-limit-theorem)). At the
maximum-likelihood `θ̂`, `X²` is asymptotically `χ²(m − q)`.
`pearson_chi2(k, n, p)` computes it. The variances come from the *model*,
not the data; [§11.3.1](#1131-weights-from-the-data) shows why. The quantum
question is the simplest a lab asks: are ten batches of shots consistent
with one state? By Born's rule ([Chapter 1](01-probability-born-rule.md)) a qubit measured along `z` gives
"up" with probability `(1 + r_z)/2`; a drifting preparation inflates `X²`.

**Example 11.13** (Pearson's X² for batches of shots). A qubit with
`r_z = 0.6`, `P(up) = 0.8`, is measured in 10 batches of 200 shots (seed
1115); the pooled fraction is the MLE of the common `p`:

```text
--- Example 11.13: Pearson's X^2 for batches of shots
qubit with r_z = 0.6, so P(up along z) = 0.8; 10 batches of 200 shots (seed 1115)
up-counts: 161 153 150 164 149 153 164 167 159 153
pooled p_hat = 0.7865; Pearson X^2 = 11.26 on 10 - 1 = 9 dof, p = 0.258
4000 further experiments: mean X^2 = 9.002 (chi2(9): 9), variance 17.84 (18); 5 % test rejects 0.0498
```

`X² = 11.26` on 9 degrees of freedom, `p = 0.26`: nothing suspicious, as it
should be. Over 4000 experiments the mean and variance of `X²` match
`χ²(9)`, and the 5 % test rejects 5.0 %.

#### Fisher's Correction of the Degrees of Freedom

Using `m` degrees of freedom instead of `m − q`, Pearson's original count,
makes the test *conservative*: the fit has already shrunk the statistic, so
judging it against a wider law rejects too rarely and wastes power.

**Example 11.14** (Fisher's correction of the degrees of freedom). The
program applies `χ²(10)` to the qubit batches and `χ²(25)` to the antenna
replicas of Example 11.3:

```text
--- Example 11.14: Fisher's correction of the degrees of freedom
Pearson's count (dof = m = 10): critical value 18.307 instead of 16.919
  rejection rate of a correct model: 0.0335 over the 4000 experiments; exact P(chi2(9) > 18.307) = 0.0318
antenna fit with dof 25 instead of 22: critical value 37.652, true size 0.0200; replicas of Example 11.3: 0.0245
```

The nominal 5 % test has true size 3.2 % for the batches and 2.0 % for
the antenna (measured 3.4 % and 2.5 %, 0.6 and 2.0 standard errors high).
Miscounting one degree of freedom costs a third of the size; miscounting
three, more than half. For the Rabi fit, with 3 parameters and 41 points,
the count is 38.

#### Exercises

**Exercise 11.11.** At what `X²` would the batches of Example 11.13 be
rejected at 1 %? If one batch had `r_z = 0.5`, about how much would it add
to `X²`?

<details><summary>Answer</summary>

At the 99 % point of `χ²(9)`, 21.67. A batch with `p = 0.75` expects 150
ups; against a pooled `p̂ ≈ 0.795` its deviation is
`−9/√(200·0.795·0.205) = −1.58` standard deviations, a contribution of
2.49 (2.76 with the nine others' one-count shifts): far from enough. One drifted batch of 200 shots is beyond this test.

</details>

**Exercise 11.12.** A CFAR detector (the radar engineering book, §9.2) runs
on noise in 8 range windows of `10⁵` cells each. How would Pearson's `X²`
test a common false-alarm probability, with how many degrees of freedom,
and why must the variances come from the pooled estimate?

<details><summary>Answer</summary>

Pool the counts for `p̂_fa`, form `X² = Σ(kᵢ − np̂)²/(np̂(1 − p̂))`, and
compare with `χ²(7)`. Variances from each window's own count would give
windows with few alarms the most weight and a window with none infinite
weight, Neyman's mistake of [§11.3.1](#1131-weights-from-the-data). At
`p_fa = 10⁻⁶` the expected count is 0.1 per window, far too small for the
χ² approximation; pool more cells or use exact binomial probabilities.

</details>

## 11.3 Nonlinear Fits and the Right Weights

The quantum data are counts, and the Rabi model is nonlinear in its
frequency. Both push experimenters toward recipes ("use `√k` as the error
bar", "fit with equal weights") that look like least squares and are not
the right least squares. This sub chapter prices the recipes and derives
the correct procedure: weights from the model, recomputed as the fit
proceeds, which turns out to be maximum likelihood.

### 11.3.1 Weights from the Data

The weights of a χ² fit are inverse variances, and for counts the variance
depends on the mean being fitted. Taking it from the data, or letting it
float with the fit, biases the result by amounts that never shrink.

#### Three Ways to Fit a Constant

Fit one constant `μ` to `m` Poisson counts `kᵢ`, say photon counts of the
coherent beam in equal time bins ([Chapter 2](02-counting-noise.md#221-coherent-light-and-the-fano-factor)). Three recipes suggest
themselves.

- **Pearson's χ²**, with the model's variance `σ² = μ`: minimize
  `Σ(kᵢ − μ)²/μ`. The derivative `Σ[−2(kᵢ − μ)/μ − (kᵢ − μ)²/μ²]`,
  multiplied by `−μ²`, is `Σ(kᵢ² − μ²)`, so `μ̂ = √(mean k²)`.
- **Neyman's χ²**, with the data's variance `σᵢ² = max(kᵢ, 1)`: fixed
  weights `wᵢ = 1/max(kᵢ, 1)`, so `μ̂ = Σwᵢkᵢ/Σwᵢ`.
- **Maximum likelihood**: maximize `Σ(kᵢ ln μ − μ)`, giving `μ̂ = k̄`.

Only the last is right. Pearson's tends to `√(E k²) = √(μ² + μ)`: raising
`μ` raises the assumed variance and lowers every term, so the fit inflates
its own error bars to look better. Neyman's weights reward the counts that
fluctuated *down* with the largest weights, and a zero count would get
infinite weight without the `max(k, 1)` patch. In a crowd reporting
heights with uncertainties, Neyman trusts most those reporting small
uncertainties, here the short ones; Pearson gives everybody one large
uncertainty, so that nobody's height looks surprising.

**Example 11.15** (Three ways to fit a constant to photon counts). For
20,000 Poisson(4) counts (seed 1103), the program computes the three
estimates in closed form, confirms each by minimizing its criterion
numerically, and compares with the limits:

```text
--- Example 11.15: Three ways to fit a constant to photon counts
constant fitted to 20000 Poisson(4) counts (seed 1103):
  Poisson MLE (mean)               3.9931   limit 4
  Pearson chi2 (sigma^2 = mu)       4.4730   limit sqrt(mu^2 + mu) = 4.4721
  Neyman chi2 (sigma^2 = max(k,1))  2.8413   limit 2.8712
direct minimization of each criterion agrees (max difference < 1e-6)
```

The mean sits within its standard error, 0.014, of 4. Pearson's 4.473
sits on `√20 = 4.472`, biased by +0.47; Neyman's 2.841 sits near its limit
2.871, biased by −1.16. These are some 30 and 80 standard errors of the
mean, and more data would only make them more significant: they are
biases of the method, not fluctuations.

#### The Limits of the Three Fits

The binomial series `√(1 + x) = 1 + x/2 − x²/8 + …` gives Pearson's bias

    √(μ² + μ) − μ = ½ − 1/(8μ) + O(1/μ²),

which tends to half a count. Neyman's estimate tends to
`P(k ≥ 1)/E[1/max(k, 1)]`; expanding `1/k` about `μ` gives
`E[1/k] ≈ 1/μ + 1/μ² + 2/μ³` for large `μ`, so the limit is about
`μ − 1 − 1/μ`: minus one count.

**Example 11.16** (The limits of the three fits). The program tabulates the
limits against `μ`:

```text
--- Example 11.16: The limits of the three fits
  mu    Pearson limit - mu   1/2 - 1/(8 mu)   Neyman limit - mu
    1      0.4142              0.3750          -0.2587
    2      0.4495              0.4375          -0.6359
    4      0.4721              0.4688          -1.1288
   10      0.4881              0.4875          -1.1557
   30      0.4959              0.4958          -1.0373
  100      0.4988              0.4988          -1.0103
 1000      0.4999              0.4999          -1.0010
```

Pearson's bias climbs to ½, and the series is accurate to three decimals by
`μ = 30`. Neyman's reaches about −1.16 near `μ = 10` and tends to −1 as
`−1 − 1/μ`. Both are of order one count: negligible in a bin of 10⁴, fatal
in a bin of 4. Baker and Cousins (1984) made the point for histogram fits:
use the Poisson or binomial likelihood, or the likelihood-ratio χ² of
Exercise 11.14, whose minimum is the MLE. The Rabi scan is this regime:
near its nodes `P ≈ 0.02` and `n = 200`, so `k ≈ 4`, and a `√k` error bar
there is Neyman's χ² in the most informative part of the scan.

#### Exercises

**Exercise 11.13.** Show that Pearson's estimate of a Poisson mean tends to
`√(μ² + μ)`. Find its bias at `μ = 4` and `μ = 100`, and its limit as
`μ → ∞`.

<details><summary>Answer</summary>

`∂/∂μ Σ(k − μ)²/μ = 0` gives `μ̂² = mean(k²) → μ + μ²`. The bias is
0.4721 at `μ = 4` and 0.4988 at `μ = 100`, and
`√(μ² + μ) − μ → ½ − 1/(8μ) → ½`.

</details>

**Exercise 11.14.** The Poisson likelihood-ratio χ² is
`χ²_λ = 2Σ[μ − kᵢ + kᵢ ln(kᵢ/μ)]` (with `0 ln 0 = 0`). Show that its minimum
over a constant `μ` is the sample mean, and that it is minus twice a
log-likelihood ratio.

<details><summary>Answer</summary>

`∂χ²_λ/∂μ = 2Σ(1 − kᵢ/μ) = 0` at `μ = k̄`. Each term is
`−2 ln[P(kᵢ; μ)/P(kᵢ; kᵢ)]`, the likelihood at `μ` relative to the
saturated model that fits every bin exactly. The program minimizes it on
the 20,000 counts and finds 3.993050, the sample mean to every printed
digit.

</details>

### 11.3.2 Iteratively Reweighted Least Squares

Now the Rabi scan. The model is nonlinear, the data binomial, the right
weights depend on the parameters; one algorithm handles all three.

#### The Binomial Score Is a Weighted Normal Equation

On resonance a qubit driven for a time `t` is found "up" with probability
`sin²(Ωt/2)`, Rabi's formula (the quantum mechanics book, §7.4.1). With
`f = Ω/2π` and imperfect readout this is the course's model,
`P(t) = A sin²(πft) + B`, evaluated by `rabi_model`. The scan has 41 pulse
lengths `t = 0, 0.1, …, 4 μs`, 200 shots each, and true
`(f, A, B) = (0.5 MHz, 0.95, 0.02)`.

A nonlinear model is fitted by linearizing about the current guess,
`P(θ + δ) ≈ P(θ) + Jδ`, where the *Jacobian* `J` holds the derivatives
`∂Pᵢ/∂θ_j`: here `Aπt sin(2πft)`, `sin²(πft)` and `1`, returned by
`rabi_jacobian`. The step `δ` solves a linear least-squares problem with `J`
as design matrix; repeating this is the Gauss–Newton method. Which weights?
With `yᵢ = kᵢ/n`, the binomial log-likelihood
`ℓ = Σ[kᵢ ln pᵢ + (n − kᵢ) ln(1 − pᵢ)]` has the score

    ∂ℓ/∂θ = Σᵢ [kᵢ/pᵢ − (n − kᵢ)/(1 − pᵢ)] ∂pᵢ/∂θ
          = Σᵢ [n/(pᵢ(1 − pᵢ))] (yᵢ − pᵢ) ∂pᵢ/∂θ,

which is `JᵀW(y − p)` with `W = diag(n/(pᵢ(1 − pᵢ)))`. These are the
normal equations of weighted least squares with the inverse binomial
variances as weights, taken **from the model**. So take the Gauss–Newton
step with the current weights,

    δ = (JᵀWJ)⁻¹JᵀW(y − p),

recompute the weights, and repeat: *iteratively reweighted least squares*
(IRLS). Since `E[(yᵢ − pᵢ)²] = pᵢ(1 − pᵢ)/n`, the matrix `JᵀWJ` is the
expected Fisher information (Exercise 11.15), and each step is Fisher's
scoring step `θ ← θ + I(θ)⁻¹∂ℓ/∂θ`; Nelder and Wedderburn (1972) built
generalized linear models on this identity. Two consequences follow. A
fixed point (`δ = 0`) solves the score equation, so IRLS converges to the
MLE of [Chapter 6](06-maximum-likelihood.md). And `(JᵀWJ)⁻¹` there is the inverse Fisher information,
the Cramér–Rao covariance of [Chapter 7](07-cramer-rao.md). `fit_rabi` is a short loop:

```python
for _ in range(iters):
    p = rabi_model(t, th)
    j = rabi_jacobian(t, th)
    w = n / (p * (1 - p))
    step = np.linalg.solve(j.T @ (w[:, None] * j), j.T @ (w * (y - p)))
    th = th + step
    if np.max(np.abs(step)) < 1e-13:
        break
```

**Example 11.17** (IRLS converges to the binomial MLE). The program checks
the Jacobian against finite differences, evaluates the weights, fits
noise-free counts `k = nP(t)`, and then traces the iterations on a second scan,
seed 1104 ([Chapter 10](10-bayesian-inference.md) used seed 1003):

```text
--- Example 11.17: IRLS converges to the binomial MLE
rabi_jacobian vs central differences: max |difference| < 1e-8
weights n/(p(1 - p)) at the truth: 800.1 at mid-swing, 10204.1 at the nodes, ratio 12.75
noise-free counts k = n P(t): fit_rabi returns (0.5000000000, 0.9500000000, 0.0200000000)
scan of seed 1104, IRLS from (0.49, 0.9, 0.05):
 iter    f (MHz)      A         B        largest step
  1    0.5005319   0.94511   0.01736     4.5e-02
  2    0.5004641   0.95540   0.01193     1.0e-02
  3    0.5005324   0.95463   0.01236     7.7e-04
  4    0.5005295   0.95472   0.01230     8.9e-05
  5    0.5005302   0.95471   0.01230     9.4e-06
step ratios, iterations 4 to 8: 0.106, 0.118, 0.114, 0.119 (linear convergence)
the 1e-13 stopping rule of fit_rabi is met at iteration 14
```

The weights differ by a factor of 12.75 between the nodes, where the
binomial variance is tiny, and mid-swing, where it is largest: a node
pins the curve thirteen times as tightly. The noise-free fit returns the
truth to ten digits. On the real scan the first step brings `f` within
2·10⁻⁶ MHz of the answer and `A`, `B` within 0.01, and then the steps
shrink by about 0.12 each: *linear* convergence. Newton's method would double the correct digits each step,
but scoring replaces the observed Hessian by its expectation, and the two
differ by terms proportional to the residuals `yᵢ − pᵢ`. Without noise
those vanish and scoring becomes Newton. Fourteen iterations meet the
10⁻¹³ stopping rule.

#### The Rabi Scan Fit

**Example 11.18** (The Rabi scan fitted by maximum likelihood). The program
fits the scan, maximizes the same likelihood with the derivative-free
Nelder–Mead simplex, computes Pearson's `X²`, and also estimates errors from
the *observed* information, a numerical Hessian of `−ℓ`:

```text
--- Example 11.18: The Rabi scan fitted by maximum likelihood
Rabi scan (seed 1104), binomial MLE by IRLS: f = 0.50053 +- 0.00093 MHz, A = 0.9547 +- 0.0065, B = 0.0123 +- 0.0035
Nelder-Mead on the log-likelihood: f = 0.50053, A = 0.9547, B = 0.0123 (max difference < 1e-6)
Pearson X^2 = 55.19 on 41 - 3 = 38 dof, p = 0.035
observed-information errors (numerical Hessian): 0.00095, 0.0062, 0.0033
```

`f = 0.50053 ± 0.00093 MHz`, `A = 0.9547 ± 0.0065`, `B = 0.0123 ± 0.0035`,
all within 2.2 standard errors of the truth. IRLS and Nelder–Mead agree to
better than 10⁻⁶, the fixed-point theorem checked by an independent method; expected
and observed informations agree within 10 %, as they should asymptotically.
`X² = 55.19` on 38 degrees of freedom gives `p = 0.035`: at 5 %, this scan
*rejects a correct model*. A 5 % test does that to one correct experiment
in twenty, and [§11.3.3](#1133-what-the-weights-are-worth) checks that it
does no more.

#### Exercises

**Exercise 11.15.** Show that the IRLS fixed point satisfies the binomial
score equations, and that `JᵀWJ` at the MLE equals the expected Fisher
information.

<details><summary>Answer</summary>

At a fixed point the step is zero, so `JᵀW(y − p) = 0`, the score
equation. The expected information is
`E[(∂ℓ/∂θ)(∂ℓ/∂θ)ᵀ] = Σᵢ wᵢ² E[(yᵢ − pᵢ)²] JᵢJᵢᵀ` for independent points,
with `Jᵢ` the `i`-th row of `J`; `E[(yᵢ − pᵢ)²] = pᵢ(1 − pᵢ)/n = 1/wᵢ`
makes it `Σ wᵢJᵢJᵢᵀ = JᵀWJ`.

</details>

**Exercise 11.16.** Start `fit_rabi` from `(f₀, 0.9, 0.05)` for
`f₀ = 0.30, 0.31, …, 0.70`. Which starts reach `f = 0.50053`? Two others
reach a different `f` with identical `A` and `B`; why are those fits
equally good?

<details><summary>Answer</summary>

The program finds the capture range `f₀ = 0.41…0.60`. The other two reach
`f = −0.50053` and `f = 40.50053`. `sin²(πft)` is even in `f`, and the
times are multiples of 0.1 μs, so `sin²(π(f + 10m)t)` is unchanged for
integer `m`: frequencies 10 MHz apart alias, as Doppler frequencies alias
at the PRF (the radar engineering book, §8.1.3). The remaining starts
wander to poor local optima of low contrast. The likelihood landscape in `f`
has many hills, and IRLS climbs the one it starts on.

</details>

### 11.3.3 What the Weights Are Worth

An unweighted nonlinear fitter also converges and also gives sensible
numbers. This section prices the difference and confirms the procedure on
simulated scans.

#### What the Unweighted Fit Throws Away

Minimizing `Σ(yᵢ − pᵢ)²` is still consistent, but by the Gauss–Markov
argument of [§11.1.3](#1113-weighted-and-generalized-least-squares),
applied to the linearized model, its covariance is the sandwich
`(JᵀJ)⁻¹JᵀVJ(JᵀJ)⁻¹` with `V = diag(pᵢ(1 − pᵢ)/n)`, larger than the
inverse Fisher information.

**Example 11.19** (What the unweighted fit throws away). The program fits
the scan by unweighted Gauss–Newton (each step a `linear_fit` of the
residual on the Jacobian, `sigma = 1`) and computes the *efficiency*,
Fisher variance over unweighted variance:

```text
--- Example 11.19: What the unweighted fit throws away
unweighted least squares on the same scan: f = 0.50007, A = 0.9496, B = 0.0171
sandwich covariance: sd(f) = 0.00103 MHz, sd(A) = 0.0085, sd(B) = 0.0055
efficiency (Fisher variance / OLS variance): f 0.817, A 0.573, B 0.394
min eigenvalue of Cov(OLS) - Cov(MLE): 1.7e-07
```

The unweighted fit keeps 82 % of the information on `f`, 57 % on `A` and
39 % on `B`: on the offset it wastes as much as throwing away 61 % of the
shots; Exercise 11.17 explains the ordering. A radar engineer knows the
moral: combining receiver channels of unequal noise with equal weights,
instead of by inverse noise power, wastes signal-to-noise ratio the same
way.

#### Four Hundred Simulated Scans

The Fisher errors and the χ² law are asymptotic. The honest check is to
simulate the experiment, fit each simulated scan exactly as the real one
was fitted, and compare.

**Example 11.20** (Four hundred simulated scans). The program draws 400
scans from the true model (seed 1105) and fits each with `fit_rabi`:

```text
--- Example 11.20: Four hundred simulated scans
400 simulated scans (seed 1105): sd(f) = 0.00095 MHz (Fisher 0.00094); mean f = 0.50013
mean Pearson X^2 = 37.73 (dof 38); p < 0.05 in 0.0475 of scans
this scan's X^2 = 55.19 is exceeded by 0.0375 of the simulated scans
```

The spread of `f̂`, 0.00095 MHz, matches the Fisher 0.00094 within the
3.5 % error of a standard deviation from 400 draws. The mean `f̂` sits
0.00013 MHz above the truth, a seventh of one fit's error.
The mean `X²` is 37.7 against 38, and a correct model fails the 5 % test
in 4.75 % of scans. Our scan's 55.19 is exceeded by 3.75 % of them, in line
with `p = 0.035`: the real scan is in the upper tail. This replica
check, a parametric version of the bootstrap of [Chapter 9](09-confidence-intervals.md#94-the-bootstrap), costs seconds and catches
errors in weights, degrees of freedom and error formulas that one fit cannot
reveal.

#### Exercises

**Exercise 11.17.** Using the weight ratio of Example 11.17, explain why
the unweighted fit loses most on `B` and least on `f`, and which extra shots
would improve `B` most cheaply.

<details><summary>Answer</summary>

`∂P/∂B = 1`, so every point informs `B` in proportion to its weight, and
the weights are 12.75 times larger at the nodes. The MLE leans on the
nodes; equal weights let mid-swing noise dilute them. `∂P/∂f = Aπt sin(2πft)`
vanishes at nodes and antinodes and peaks between them, where weights are
moderate, so equal weights cost `f` little. Extra shots at the nodes,
`t = 0, 2, 4 μs`, improve `B` most cheaply.

</details>

**Exercise 11.18.** A student sees `p = 0.035` and concludes that the Rabi
model needs a decay term. Reply using Example 11.20, and say what evidence
would support a decay term.

<details><summary>Answer</summary>

3.75 % of scans simulated *without* decay have a larger `X²`, so a value
this large is expected in about one scan in twenty-seven; one p-value of
0.035 is weak evidence. A decay rate fitted as a fourth parameter and found
several standard errors from zero, a likelihood-ratio test between the
nested models ([Chapter 8](08-detection.md)), referred to Chernoff's mixture of 0 and
`χ²₁` (the rate cannot be negative), or contrast that shrinks with `t` in repeated
scans would be evidence.

</details>

## 11.4 Spectral Estimation

The last sub chapter estimates a whole function, the *power spectral
density* `S(f)` of a stationary process: how its power is spread over
frequency. In a radar range gate the spectrum of the slow-time samples is
the Doppler spectrum, and a moving target is a bump at its Doppler
frequency. In a quantum optics lab the spectrum of a photocurrent separates
shot noise from technical noise. The natural estimate is the squared
Fourier transform of the data, and its statistics are surprising.

### 11.4.1 The Periodogram

This section defines the periodogram, shows that its scatter never shrinks,
and computes its expectation: the true spectrum seen through the window.

#### The Periodogram and Its Scatter

For `N` samples `xₙ` at rate `f_s` and a window (taper) `wₙ`, the
periodogram is

    I(f) = |Σₙ wₙxₙ e^{−i2πfn/f_s}|² / (f_s Σₙ wₙ²).

`periodogram(x, fs, window)` evaluates it at the Fourier frequencies
`k f_s/N` by FFT, in FFT order. The normalization makes `I` a density:
white noise of power `P` per sample has the flat spectrum `S = P/f_s`, and
`E[I] = S` whatever the window. With `f_s = 1` and unit complex noise,
`S = 1`, which is what "dB re noise" means below. A tone `A e^{i2πf₀n/f_s}`
on a Fourier frequency gives `I = N|A|²/f_s` in its bin: the peak grows with
`N` while the noise stays at `S`, coherent integration (the radar
engineering book, §8.3.1) seen from the frequency side.

Now the surprise. For circular complex Gaussian white noise each DFT
coefficient `X_k = Σ xₙe^{−i2πkn/N}` is a linear combination of Gaussians,
hence circular complex Gaussian with `E|X_k|² = NP`; and different `k` are
uncorrelated, because the DFT matrix over `√N` is unitary, hence
independent. Each ordinate is the power of one complex Gaussian, which is
exponential ([Chapter 2](02-counting-noise.md)):

    I(f_k) ~ S · Exp(1),   independently for each k,

with standard deviation equal to its mean *whatever* `N` is. More data buys
more ordinates, not better ones: the periodogram is not *consistent*
([Chapter 6](06-maximum-likelihood.md)). Schuster (1898), who introduced it to hunt hidden
periodicities, was in effect looking for tall peaks among exponential
draws, which have long tails. Asking one random person to rate each of 1024
films gives 1024 ratings, each still one person's whim; to know a film you
must ask many people about the same film.

**Example 11.21** (The periodogram does not converge). Periodograms of unit
complex noise at `N = 32` (2000 records) and `N = 1024` (64 records), from
THEORY's seed 1106:

```text
--- Example 11.21: The periodogram does not converge
complex unit noise, N =   32: periodogram mean 0.9990, variance 0.9943 (64000 ordinates); P(I > 3) = 0.0499
complex unit noise, N = 1024: periodogram mean 0.9967, variance 0.9908 (65536 ordinates); P(I > 3) = 0.0493
Exp(1): mean 1, variance 1, P(I > 3) = e^-3 = 0.0498
```

At both lengths the mean and the variance are 1, and an ordinate exceeds
three times the true level `e⁻³ = 5 %` of the time. Thirty-two times more
data changed nothing. A noise-only Doppler bin is the square-law detector's
exponential variable of [Chapter 8](08-detection.md): a one-bin threshold for `p_fa = 10⁻⁶`
sits at `S ln 10⁶ = 13.8 S`, 11.4 dB above the average level.

#### Leakage: the Fejér Kernel and the Hann Window

Taking the expectation of `I` gives the true spectrum convolved with the
*spectral window* `|W(f)|²/Σw²`, where `W` is the transform of the taper.
For the rectangular window it is the Fejér kernel; at `δ` bins from its
centre, normalized to `N` at `δ = 0`,

    F(δ) = sin²(πδ) / (N sin²(πδ/N)).

It vanishes at nonzero integers, its main lobe is two bins wide, and its
sidelobes fall only as `1/δ²` in power, starting at −13.26 dB, the same
function as the uniform aperture's pattern. A strong line therefore spills
power into distant bins: *leakage*, light spilling from a bright neighbour
through a door left ajar. The Hann window `wₙ = sin²(πn/N)` goes smoothly
to zero at the ends and closes the door: sidelobes from −31.5 dB, falling
as `1/δ⁶` (the python-audio course, Chapter 8, tabulates these windows).
The price is a main lobe twice as wide and a lower peak.
`expected_periodogram(cov, window)` computes `E[I_k] = e_kᴴ cov e_k/Σw²`,
with `e_k = (wₙe^{−i2πkn/N})ₙ`, for any zero-mean complex Gaussian record;
a random-phase tone has the rank-one covariance `aaᴴ`, a probe of the
kernel.

**Example 11.22** (Leakage: the Fejér kernel and the Hann window). A unit
tone halfway between bins 8 and 9 of a 32-point record, the worst case,
each window relative to its own on-bin peak:

```text
--- Example 11.22: Leakage: the Fejer kernel and the Hann window
N = 32, unit tone on bin 8: peak of the expected periodogram 32.0000 = N (rectangular), 21.3333 = 2N/3 (Hann, 1.76 dB lower)
tone between bins 8 and 9 (8.5 cycles per record), dB re the same window's on-bin peak:
  bin    rectangular   Fejer closed form   Hann
    8       -3.92          -3.92           -1.42
   12      -20.65         -20.65          -41.86
   24      -30.09         -30.09          -96.52
scalloping at half a bin: rectangular -3.92 dB (1/(N sin(pi/2N)) squared; 2/pi gives -3.92 dB), Hann -1.42 dB
white noise S = 1 through either window: expected periodogram 1 in every bin (max deviation < 1e-12)
```

`expected_periodogram` reproduces the Fejér closed form. The rectangular
window loses 3.92 dB at the half-bin point (*scalloping*, tending to
`(2/π)²`) and still leaks −20.7 dB three and a half bins away and −30.1 dB
at fifteen and a half. Hann scallops 1.42 dB and its leakage plunges to
−41.9 and −96.5 dB, 66 dB below the rectangular window. Its on-bin peak is
1.76 dB lower, because `(Σw)²/Σw² = 2N/3` instead of `N`, while white noise
gives exactly `S` in every bin through either window.

#### Exercises

**Exercise 11.19.** Prove that the DFT coefficients of `N` independent
circular complex Gaussian samples of power `P` are independent circular
complex Gaussians of power `NP`. What changes for real white noise?

<details><summary>Answer</summary>

`X = Fx` with `F_{kn} = e^{−i2πkn/N}` and `FFᴴ = N·1`, so `E[XXᴴ] = NP·1`,
and `E[XXᵀ] = F E[xxᵀ]Fᵀ = 0` for circular noise: a circular Gaussian
vector with independent components. For real noise `X_{N−k} = X_k*`, so
only half the ordinates are independent, and at `k = 0` and `N/2` the
coefficient is real, so `I` is `S·χ²(1)` with variance `2S²`.

</details>

**Exercise 11.20.** A photon counter records 1024 consecutive bins of a
coherent beam with mean 4 counts per bin, then of a thermal beam of the
same mean. What level does the periodogram of the mean-subtracted counts
show, and how is this a measurement of the Fano factor ([Chapter 5](05-order-statistics.md))?

<details><summary>Answer</summary>

Independent counts are white noise with power equal to their variance, so
the level is `μ = 4` for Poisson light and `μ + μ² = 20` for Bose–Einstein
light ([Chapter 2](02-counting-noise.md#222-thermal-light)); the program (seed 1121) finds 3.997 and 20.02. Level
over mean is the Fano factor, 1 for shot noise and `1 + μ` for thermal
light, and the spectrum also shows whether excess noise is white or
concentrated at low frequencies.

</details>

### 11.4.2 Bartlett and Welch

The cure for inconsistency is to average. This section averages segment
periodograms, computes the variance, and shows why overlapping tapered
segments nearly double the benefit and overlapping further does not.

#### Averaging Tapered, Overlapping Segments

Bartlett (1948) cut the record into `K` disjoint segments of length `L` and
averaged their periodograms: for white noise, `K` independent `S·Exp(1)`
values, so the variance is `S²/K`, at resolution `f_s/L`. At fixed record
length `KL`, variance and resolution trade against each other: the law of large
numbers, the opinion poll of [Chapter 3](03-limit-theorems.md#311-averages-and-their-spread), applied bin by bin. Welch (1967)
tapered each segment, which suppresses leakage but discounts the samples
near the segment ends, and overlapped the segments so the next one uses
what this one discards. Segments `j` hops of `D` apart are then correlated,

    ρ(j) = (Σₙ wₙwₙ₊ⱼD / Σₙ wₙ²)²,

the square of the windows' overlap, because for circular Gaussians
`Cov(|U|², |V|²) = |E[UV*]|²`, and averaging gives

    Var Î / S² = (1/K) [1 + 2 Σ_{j≥1} (1 − j/K) ρ(j)],

the variance of a mean of autocorrelated samples from [Chapter 4](04-monte-carlo.md): Welch's
segments are pundits who repeat a little of yesterday's opinion. For Hann
at 50 % overlap the second window over the shared half is
`sin²(π(n + L/2)/L) = cos²(πn/L)`, so

    Σ wₙwₙ₊L/2 = Σ_{n<L/2} sin²(2πn/L)/4 = L/16,      Σ wₙ² = Σ sin⁴(πn/L) = 3L/8.

The amplitude overlap is `1/6`, the 16.7 % "overlap correlation"
tabulated by Harris (1978), and `ρ(1) = 1/36`. Segments two hops apart do
not overlap. `welch_psd(x, nperseg, fs, window, overlap)` implements both
methods; `window=None, overlap=0` is Bartlett's.

**Example 11.23** (Welch: tapered, overlapping segments). On 100 records of
8192 samples (seed 1106, continued), 256-sample segments:

```text
--- Example 11.23: Welch: tapered, overlapping segments
Hann 256: sum w_n w_(n+128) = 16.0000 = L/16, sum w^2 = 96.0000 = 3L/8; rho(1) = 0.027778 = 1/36
100 records of 8192 samples (seed 1106), 256-sample segments:
  Bartlett, 32 segments:          variance 0.03155 (1/32 = 0.03125)
  Welch, Hann 50 %, 63 segments: variance 0.01670 (theory 0.01674)
welch_psd vs scipy.signal.welch (Hann, 50 %, two-sided): max difference < 1e-12; Bartlett = mean of 16 disjoint periodograms (max difference < 1e-12)
```

The window sums are exactly `L/16` and `3L/8`. Bartlett reaches `1/32`;
Welch, with 63 segments, reaches 0.0167, within 0.3 % of its formula and
little more than half of Bartlett's variance. `welch_psd` matches
`scipy.signal.welch` and, for Bartlett, an explicit average of 16
periodograms (THEORY's test sketch, seed 2).

#### Resolution, Overlap and Diminishing Returns

A tapered segment does not resolve `f_s/L`. Its *equivalent noise
bandwidth* `LΣw²/(Σw)²`, the width in bins of the rectangle passing the
same white-noise power, is `L(3L/8)/(L/2)² = 1.5` bins for Hann: Welch at
segment length `L` resolves like a rectangular estimate at `L/1.5`. More
overlap buys more segments, but they grow more alike.

**Example 11.24** (Resolution, overlap and diminishing returns). For Hann
segments at 0, 50, 75 and 87.5 % overlap, the correlation formula against
100 more records:

```text
--- Example 11.24: Resolution, overlap and diminishing returns
equivalent noise bandwidth L sum w^2/(sum w)^2: rectangular 1.0000 bins, Hann 1.5000 bins
Hann segments of 256 in 8192 samples:
 overlap   hop    K     variance (theory)   variance (100 records)   K x variance
   0.0 %   256    32      0.03125              0.03145              1.000
  50.0 %   128    63      0.01674              0.01674              1.055
  75.0 %    64   125      0.01533              0.01531              1.917
  87.5 %    32   249      0.01538              0.01537              3.831
```

Without overlap Hann segments are independent, with variance `1/32` like
Bartlett's but 1.5 times coarser resolution: tapering without overlap is a
pure loss. At 50 % the variance falls to 0.0167; at 75 % only another 8 %
although `K` doubles, and at 87.5 % not at all. The last column, `K` times
the variance, shows each extra segment is mostly a copy of its neighbours.
Theory and measurement agree within 1 % in every row. For Hann, 50 % is the
standard choice for good reason.

#### Exercises

**Exercise 11.21.** Compute the Hann window's equivalent noise bandwidth.
What resolution does Welch's variance gain cost?

<details><summary>Answer</summary>

`Σ sin⁴ = 3L/8` and `Σ sin² = L/2` give 1.5 bins. Welch trades resolution
1.5 times coarser per segment for leakage protection and, at 50 % overlap,
a variance of 0.0167 instead of 0.0313. Bartlett at equal resolution
(segments of `L/1.5`, 48 of them) would have variance about `1/48 = 0.021`,
still above Welch's.

</details>

**Exercise 11.22.** For Hann at 75 % overlap, compute `ρ(1)`, `ρ(2)` and
`ρ(3)`. Replacing the sum by an integral gives the amplitude overlap at
shift `s` as `[(1 − s/L)(2 + cos(2πs/L)) + 3 sin(2πs/L)/(2π)]/3`; check it at
`s = L/2`.

<details><summary>Answer</summary>

At `s = L/2` the formula gives `(½·1 + 0)/3 = 1/6`. At `s = L/4` it gives
`(1.5 + 3/(2π))/3 = 0.6592`, so `ρ(1) = 0.4345`; `ρ(2) = 1/36 = 0.0278`;
at `s = 3L/4`, `(0.5 − 3/(2π))/3 = 0.0075`, so `ρ(3) = 0.00006`. The program
confirms the integral form to 10⁻⁹. Adjacent segments are 43 % correlated
in power, which is why 75 % overlap gains so little.

</details>

### 11.4.3 The Clutter Doppler Spectrum

The radar dwell puts these ideas to work. Ground clutter is enormous and
nearly stationary, and a slow target sits a few Doppler bins away. Whether
the target competes with noise or with clutter leakage is decided by the
window.

#### Clutter Leakage into the 250 Hz Bin

The radar sends 32 pulses at 1 kHz, and each range gate's 32 complex
samples form a slow-time record. The clutter, 40 dB above the noise, has a
Gaussian Doppler spectrum with `σ_f = 10 Hz`. By the Wiener–Khinchin
theorem the correlation is the Fourier transform of the spectrum, here
`ρ(τ) = exp(−2π²σ_f²τ²)` (the radar engineering book, §8.2.2), and
`gaussian_clutter_cov(n_pulses, prf, sigma_f, cnr)` builds `cnr·ρ` plus the
unit noise. The bins are `1000/32 = 31.25 Hz` wide, so the clutter is a
third of a bin wide and the periodogram shows only the window's kernel.
Bin 8 is 250 Hz, `fλ/2 = 12.5 m/s` at `λ = 0.1 m`. The true clutter
spectrum there, 25 standard deviations out, is zero: any clutter power in that bin has leaked.

**Example 11.25** (Clutter leakage into the 250 Hz bin). The program draws
4000 gates of clutter plus noise (seed 1107) through the Cholesky factor of
the covariance and compares one gate, the average of all gates and
`expected_periodogram`, in dB re the noise:

```text
--- Example 11.25: Clutter leakage into the 250 Hz bin
sigma_f = 10 Hz, CNR 40 dB, 32 pulses at 1 kHz: bins of 31.25 Hz; bin 8 = 250 Hz = 12.5 m/s at lambda = 0.1 m
gaussian_clutter_cov: correlation 0.998028 at 1 ms, 0.3847 at 22 ms; mean expected clutter periodogram 10000.0 = CNR
4000 range gates (seed 1107); dB re the noise level:
  rectangular: one gate   29.0; average of 4000 gates   24.4; expected   24.4; peak bin  53.9
  Hann       : one gate   -3.5; average of 4000 gates    0.2; expected    0.2; peak bin  52.8
  clutter leakage alone at 250 Hz: rectangular 24.4 dB, Hann -14.3 dB
  Hann costs 1.1 dB in the peak bin
  Fejer envelope 8 bins out, averaged over a sidelobe, 1/(2 N^2 sin^2(8 pi/N)): -30.1 dB re the peak; peak 53.9 dB -30.1 dB = 23.8 dB
```

The covariance matches the formula, and its expected periodogram averages
to the clutter power over the 32 bins (Parseval). With the rectangular
window the 250 Hz bin holds 24.4 dB of leakage, so a 12.5 m/s target must
beat the clutter's sidelobe skirt, not the noise, and loses some 24 dB of
sensitivity. In the last line, the 53.9 dB peak seen
through the Fejér envelope eight bins out, −30.1 dB, lands within a dB of
the exact value. With Hann the leakage falls to −14.3 dB, below the noise,
and the bin reads 0.2 dB, for a cost of 1.1 dB in the peak bin. The gate
average matches `expected_periodogram` in all 32 bins for both windows.
The radar engineering book, §8.3.2, shows the same skirt on a
range–Doppler map.

#### One Range Gate Is One Exponential Draw

The single-gate values, 29.0 dB where 24.4 is expected and −3.5 where 0.2
is, are the periodogram's inconsistency in the radar's own data. Averaging
gates that see the same clutter plays the role of Bartlett's segments
without shortening the record, so it costs no Doppler resolution, only the
assumption that the clutter is the same across the gates.

**Example 11.26** (One range gate is one exponential draw). Each gate's
250 Hz value, divided by its expectation:

```text
--- Example 11.26: One range gate is one exponential draw
250 Hz bin, rectangular window, each gate divided by the expected value:
  mean 0.9998, sd 1.0103; fraction above 2: 0.1365 (e^-2 = 0.1353); below 0.1: 0.0882 (1 - e^-0.1 = 0.0952)
  10 % to 90 % range of one gate: -9.5 dB to +3.7 dB (Exp(1): -9.8 to +3.6 dB)
  averaging K gates: sd of the mean in dB about 4.34/sqrt(K): 1.08 dB for K = 16, 0.069 dB for K = 4000
```

Mean 1, standard deviation 1, above twice the mean 13.7 % of the time
(`e⁻² = 13.5 %`), below a tenth 8.8 % (9.5 % expected, 1.5 standard errors
off). The law is exactly exponential: a bin's DFT coefficient is a linear
combination of the gate's Gaussian samples, hence one complex Gaussian,
whatever the clutter's correlation. The middle 80 % of single gates spans
13 dB. A relative standard deviation of one is `10 log₁₀ e ≈ 4.34 dB` for
small fluctuations, so `K` gates fluctuate by about `4.34/√K` dB: a dB for
16 gates, 0.07 dB for 4000. One gate's spectrum is a poor measurement; a
clutter map of many gates is a good one.

#### Exercises

**Exercise 11.23.** Convert the bin width and the clutter's `σ_f` to radial
speeds at `λ = 0.1 m`. How many pulses would make one bin as narrow as
`σ_f`?

<details><summary>Answer</summary>

`v = fλ/2`: 31.25 Hz is 1.5625 m/s and 10 Hz is 0.50 m/s. A 10 Hz bin at
1 kHz needs 100 pulses, a 0.1 s dwell, during which the target may change
range gate. Doppler resolution is bought with time on target.

</details>

**Exercise 11.24.** How many range gates must be averaged for a clutter
estimate with a 0.5 dB standard deviation in one bin?

<details><summary>Answer</summary>

`4.34/√K = 0.5` gives `K = (4.343/0.5)² ≈ 75` gates, provided the clutter
is the same across them.

</details>

## Further reading

- C. F. Gauss, *Theoria combinationis observationum erroribus minimis obnoxiae*, Dieterich, 1823.
- A. C. Aitken, *On least squares and linear combination of observations*, Proceedings of the Royal Society of Edinburgh, 1935.
- K. Pearson, *On the criterion that a given system of deviations from the probable in the case of a correlated system of variables is such that it can be reasonably supposed to have arisen from random sampling*, Philosophical Magazine, 1900.
- R. A. Fisher, *On the interpretation of χ² from contingency tables, and the calculation of P*, Journal of the Royal Statistical Society, 1922.
- J. A. Nelder and R. W. M. Wedderburn, *Generalized linear models*, Journal of the Royal Statistical Society A, 1972.
- S. Baker and R. D. Cousins, *Clarification of the use of chi-square and likelihood functions in fits to histograms*, Nuclear Instruments and Methods in Physics Research, 1984.
- A. Schuster, *On the investigation of hidden periodicities with application to a supposed 26 day period of meteorological phenomena*, Terrestrial Magnetism, 1898.
- M. S. Bartlett, *Smoothing periodograms from time-series with continuous spectra*, Nature, 1948.
- P. D. Welch, *The use of fast Fourier transform for the estimation of power spectra: a method based on time averaging over short, modified periodograms*, IEEE Transactions on Audio and Electroacoustics, 1967.
- F. J. Harris, *On the use of windows for harmonic analysis with the discrete Fourier transform*, Proceedings of the IEEE, 1978.
