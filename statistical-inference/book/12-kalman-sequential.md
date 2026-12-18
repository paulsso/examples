# Chapter 12 — Sequential Inference: The Kalman Filter and Sequential Tests

Every chapter so far has treated the data as a finished batch. Many
experiments do not work that way. A tracking radar receives one range
per scan and must say where the aircraft is *now*, not after it has
landed. A qubit experiment fires shots one at a time and pays for each,
so "may I stop yet?" is asked after every one. Inference updated as each
datum arrives is *sequential inference*, and this chapter develops its
two main tools on the book's two data sets.

The first is the Kalman filter (Kalman 1960): Bayes' theorem of
[Chapter 10](10-bayesian-inference.md) applied once per measurement, with
yesterday's posterior as today's prior, for a state that moves between
measurements. For linear motion and Gaussian noise the posterior is
carried by a mean and a covariance. The chapter derives the update,
shows that a hundred one-step updates equal one large batch calculation,
finds the filter's steady state, and asks whether the covariance the
filter reports is an honest error bar. Often it is not, and χ² tests on
the data find out.

The second is Wald's sequential probability ratio test (Wald 1945), which
decides between two hypotheses with as few samples as possible: on the
qubit, less than half the shots of the best fixed-sample test of
[Chapter 8](08-detection.md). The chapter also shows the opposite danger,
*peeking*: running a fixed-sample test after every shot turns a 1 % test
into a 13 % one.

After the chapter you can derive and run a Kalman filter, compute its
steady gains, test its consistency with NEES and NIS, design an SPRT and
compute its exact error rates and expected sample size, and explain why
optional stopping inflates a test's size. Every number is printed and
checked by `book/examples/ch12.py` through `statkit.py`; the notebook
`notebooks/ch12-kalman-sequential.ipynb` draws the tracks, consistency
curves, SPRT paths and Bloch-sphere posteriors described here in words.
The likelihood of [Chapter 6](06-maximum-likelihood.md), the Fisher
information of [Chapter 7](07-cramer-rao.md) and the Neyman–Pearson lemma
of [Chapter 8](08-detection.md) are all used.

## 12.1 Recursive Bayes

Bayes' theorem does not care whether the data arrive together or one at
a time. This sub chapter turns that remark into a predict–update
recursion, derives its Gaussian case, the Kalman update, and runs it on
the Bloch sphere.

### 12.1.1 Yesterday's Posterior Is Today's Prior

The posterior after `n` data contains everything they say about the
unknown, so it can serve as the prior for datum `n + 1`.

#### Updating One Datum at a Time

For data `x₁, x₂, …` conditionally independent given a parameter `θ`,

    p(θ | x_{1:n+1}) ∝ p(x_{n+1} | θ) p(x_{1:n} | θ) p(θ) ∝ p(x_{n+1} | θ) p(θ | x_{1:n}),

where `x_{1:n}` means `x₁, …, x_n`. The second step only regroups the
factors: old prior times old likelihood is the old posterior. The
procedure is a ledger kept in ink: each entry updates the running
balance, and nobody rereads the old pages. Two consequences follow. The
order of the data is irrelevant, because multiplication commutes. And if
the likelihood depends on the data only through a sufficient statistic,
as the binomial depends only on the count `k`
([§6.2.1](06-maximum-likelihood.md#621-sufficient-statistics)), so does
the posterior. For the conjugate Beta prior of
[§10.2.1](10-bayesian-inference.md#1021-the-betabinomial-pair) the update
is bookkeeping: `beta_binomial_update(a, b, k, n)` returns
`(a + k, b + n − k)`, and with `n = 1` it absorbs one shot.

**Example 12.1** (Shot-by-shot Beta updates). The qubit stream that the
SPRT of [§12.4.1](#1241-walds-sequential-probability-ratio-test) will
judge is drawn from seed 1206 with `P(up) = 0.75`. From the uniform prior
`Beta(1, 1)` the program updates the posterior on `p_z` shot by shot,
then again with the shots reversed:

```text
--- Example 12.1: Shot-by-shot Beta updates
uniform prior Beta(1, 1) on p_z; shots of the seed-1206 stream, one at a time
  shots  ups   posterior          mean     sd
      1    1   Beta(  2,   1)   0.6667   0.2357
     10    6   Beta(  7,   5)   0.5833   0.1367
     30   21   Beta( 22,  10)   0.6875   0.0807
     55   39   Beta( 40,  17)   0.7018   0.0601
     60   43   Beta( 44,  18)   0.7097   0.0572
same 60 shots in reverse order: Beta(44, 18)
```

After 60 shots with 43 ups the posterior is `Beta(44, 18)` in either
order, with mean `(1 + k)/(n + 2) = 44/62`. Its standard deviation falls
roughly as `1/√n`, from 0.137 at ten shots to 0.057 at sixty. The
sequential view shows what the batch view hides: after ten shots the
estimate, 0.58, is nearer ½ than the true 0.75. Early posteriors wander
before they settle.

#### The Predict–Update Recursion

The radar's unknown is the aircraft's state `x_k`, which changes between
scans. Assume the state is a *Markov chain*, with *transition density*
`p(x_k | x_{k−1})` independent of the earlier past, and that each
measurement `z_k` depends only on the current state, through
`p(z_k | x_k)`. Then

    predict:  p(x_k | z_{1:k−1}) = ∫ p(x_k | x_{k−1}) p(x_{k−1} | z_{1:k−1}) dx_{k−1},
    update:   p(x_k | z_{1:k}) ∝ p(z_k | x_k) p(x_k | z_{1:k−1}).

The predict step is the law of total probability: average the motion over
where the target was. It spreads the density. The update is Bayes'
theorem with the prediction as prior, and it sharpens the density again:
the filter breathes out at every prediction and in at every measurement.
For a fixed parameter the transition is the identity, which recovers
Example 12.1. On a grid of state values the predict step is a
convolution and the update a pointwise product, which a computer can do
by brute force in one or two dimensions. A six-component target state
with 100 points per axis would need `10¹²` points; the Gaussian case of
[§12.1.2](#1212-conditioning-a-gaussian-the-kalman-update) needs a mean
and a covariance.

**Example 12.2** (A grid filter for a wandering state). A scalar random
walk `x_k = x_{k−1} + w_k`, `w_k ~ N(0, 4)`, is measured as
`z_k = x_k + v_k`, `v_k ~ N(0, 25)`, from the prior `N(0, 10²)`. The
program draws 20 steps (seed 1220), runs the recursion on a 3001-point
grid, and runs `KalmanFilter1D` with one-by-one matrices on the same
data:

```text
--- Example 12.2: A grid filter for a wandering state
random walk q = 4, measurement variance r = 25, prior N(0, 10^2), 20 steps (seed 1220)
grid: 3001 points of 0.1 on [-150, 150]
  step   grid mean   Kalman mean    grid var   Kalman var
     1     -0.2536       -0.2536     20.1550      20.1550
     2      1.0823        1.0823     12.2851      12.2851
     5     -3.3682       -3.3682      8.5167       8.5167
    20     -5.6143       -5.6143      8.1980       8.1980
steady state: predicted variance 12.1980, filtered 8.1980
```

The grid filter, which knows nothing about Gaussians, reproduces the
Kalman mean and variance to every printed digit. The variance falls from
the prior's 100 and settles at 8.198, the fixed point where each
prediction's spreading (+4) is undone by each measurement
(Exercise 12.2).

#### Exercises

**Exercise 12.1.** The SPRT of [§12.4.1](#1241-walds-sequential-probability-ratio-test)
stops the seed-1206 stream after 55 shots, 39 of them up. With a uniform
prior, what is the posterior probability that `p_z > 0.625`, the
midpoint between the SPRT's hypotheses?

<details><summary>Answer</summary>

The posterior is `Beta(40, 17)` (the row at 55 shots in Example 12.1),
and its survival function at 0.625 is 0.8943. The SPRT's decision rests
on a different calculation, a likelihood ratio between two point
hypotheses with controlled error rates, so the numbers answer different
questions.

</details>

**Exercise 12.2.** For the random walk of Example 12.2, write the steady
state as `P⁻ = P + q`, `P = P⁻r/(P⁻ + r)`. Show that
`(P⁻)² − qP⁻ − qr = 0` and evaluate both variances for `q = 4`, `r = 25`.

<details><summary>Answer</summary>

Substituting, `P⁻ = P⁻r/(P⁻ + r) + q`; multiplying by `P⁻ + r` gives
`(P⁻)² − qP⁻ − qr = 0`, so `P⁻ = [q + √(q² + 4qr)]/2 = (4 + √416)/2 = 12.198`
and `P = 12.198 · 25/37.198 = 8.198`, the value Example 12.2 settles to.

</details>

### 12.1.2 Conditioning a Gaussian: The Kalman Update

With a Gaussian prior and a linear measurement in Gaussian noise, the
posterior is Gaussian and the update has a closed form.

#### Completing the Square

Take a scalar prior `N(m, P⁻)` and a measurement `z = x + v`,
`v ~ N(0, R)`. The log posterior is

    −(x − m)²/(2P⁻) − (z − x)²/(2R) + const,

a quadratic in `x`, so the posterior is Gaussian. Its curvature is the
posterior precision (inverse variance): `1/P = 1/P⁻ + 1/R`. *Precisions
add.* The mean is the precision-weighted average, which rearranges to

    x̂ = m + K(z − m),     K = P⁻/(P⁻ + R),     P = (1 − K)P⁻.

The *gain* `K` is the fraction of the surprise `z − m` the filter
believes: small when the forecast is trusted, near one when the
measurement is. This is the forecaster's rule of the radar engineering
book, §11.2.1, and the weighted least squares of
[§11.1.3](11-least-squares-spectra.md#1113-weighted-and-generalized-least-squares), with weights `1/σ²`, applied
to two data points, one of which is the prior.

**Example 12.3** (A 500 m cue meets a 50 m measurement). A search radar
cues the tracker with a position known to 500 m; the first measurement
has a 50 m error. The program builds a filter that does not move
(`F = 1`, `Q = 0`) and calls `update` once:

```text
--- Example 12.3: A 500 m cue meets a 50 m measurement
prior sd 500 m, measurement sd 50 m, prior mean 0, measurement z = 10 m
S = 252500 m^2, gain K = 0.990099; posterior mean 9.9010 m, sd 49.752 m
posterior sd / measurement sd = 0.99504
```

The gain, 0.990, puts the posterior 99 % of the way to the measurement,
and the posterior standard deviation, 49.752 m, is only 0.5 % below the
measurement's. A vague prior barely helps, but it never hurts: precisions
add and never cancel.

#### The Vector Update

For a state with several components, write the prior as
`x ~ N(x̂⁻, P⁻)` and the measurement as `z = Hx + v`, `v ~ N(0, R)`,
where the *measurement matrix* `H` picks out what is measured. The pair
`(x, z)` is jointly Gaussian with `Cov(x, z) = P⁻Hᵀ`, and the
*innovation* `ν = z − Hx̂⁻`, the part of `z` the forecast did not
predict, has covariance `S = HP⁻Hᵀ + R`. Completing the square in matrix
form gives the conditional-Gaussian identity
`E[x | z] = x̂⁻ + Cov(x, z)Cov(z)⁻¹(z − E[z])`, and with the *Kalman gain*
`K = P⁻HᵀS⁻¹`,

    x̂ = x̂⁻ + Kν,     P = (1 − KH)P⁻,

with `1` the identity matrix. In *information form* the covariance update
reads `P⁻¹ = (P⁻)⁻¹ + HᵀR⁻¹H`: information adds, as in one dimension. The
gain moves every component in proportion to its covariance with the
measured one, which is how a radar that measures only range learns the
velocity.

**Example 12.4** (One range measurement of a two-component state). The
state is (range, range rate) with prior standard deviations 500 m and
50 m/s. One prediction over `T = 1 s` (with the `F` and `Q` of
[§12.2.1](#1221-the-constant-velocity-model)) correlates them, and a
range of 49,700 m is measured against a forecast of 49,850 m:

```text
--- Example 12.4: One range measurement of a two-component state
predicted covariance P- = F P0 F^T + Q:
  [[252500.33, 2500.50], [2500.50, 2501.00]]  correlation 0.0995
gain K = (0.990196, 0.009806 /s); innovation -150.0 m
posterior mean (49701.47 m, -151.471 m/s); sd (49.754 m, 49.764 m/s)
Joseph form vs (1 - KH)P- and vs information form ((P-)^-1 + H^T R^-1 H)^-1: max relative difference below 1e-12
```

The prediction correlates position and velocity (0.0995), because a speed
error becomes, one second later, a position error of the same sign. The
innovation of −150 m corrects the range by `0.990 × (−150) = −148.5 m`
and, through the cross-covariance, the range rate by
`0.0098 × (−150) = −1.47 m/s`, although velocity was never measured. The
three covariance forms agree to rounding error.

#### Joseph's Form

When the measurement is good, `(1 − KH)P⁻` subtracts two nearly equal
matrices and can lose symmetry and positive definiteness in floating
point. `statkit` uses *Joseph's form*,

    P = (1 − KH)P⁻(1 − KH)ᵀ + KRKᵀ,

a sum of positive semidefinite terms. It also holds for *any* gain. The
posterior error is `e = e⁻ − K(He⁻ + v) = (1 − KH)e⁻ − Kv`, with `e⁻`
the prior error; the two terms are independent, so their covariances
add, whatever `K` is. The short form needs the optimal gain
(Exercise 12.4), and the generality matters in
[§12.3.2](#1232-p-is-not-an-error-bar), where the gain is wrong by
construction. The module's update:

```python
nu = np.atleast_1d(z) - H @ self.x
S = H @ self.P @ H.T + R
K = self.P @ H.T @ np.linalg.inv(S)
self.x = self.x + K @ nu
ikh = np.eye(self.P.shape[0]) - K @ H
self.P = ikh @ self.P @ ikh.T + K @ R @ K.T
```

**Example 12.5** (A deliberately wrong gain). The program halves the gain
of Example 12.4 and compares both formulas with a Monte Carlo of 200,000
prior errors and measurement noises (seed 1221):

```text
--- Example 12.5: A deliberately wrong gain
gain halved: K' = (0.495098, 0.004903 /s)
  Joseph form        P[0,0] =  64981.70 m^2   (sd 254.92 m)
  short form (1-K'H)P- [0,0] = 127487.91 m^2   (sd 357.05 m)
  Monte Carlo, 200000 draws (seed 1221):  65037.90 m^2   (sd 255.03 m)
```

Joseph's form predicts 254.9 m and the simulation measures 255.0 m; the
short form's 357 m is simply wrong for this gain. Both far exceed the
49.75 m of the optimal gain: believing the measurement half as much as
one should keeps half of the prior's ignorance.

#### Exercises

**Exercise 12.3.** Derive the scalar Kalman update by completing the
square, and find the posterior standard deviation when a 500 m prior
meets one 50 m measurement.

<details><summary>Answer</summary>

The exponent has curvature `1/P⁻ + 1/R` and stationary point
`x̂ = P(m/P⁻ + z/R)`. So `P = (1/500² + 1/50²)⁻¹ = 2475.2 m²`, a standard
deviation of 49.752 m: the prior sharpens the measurement by 0.5 %.
Ten such measurements of a static position would give
`(1/500² + 10/50²)^{−1/2} = 15.803 m`, just below the `50/√10 = 15.811 m`
of the Cramér–Rao bound of [§7.2.1](07-cramer-rao.md#721-deriving-the-bound).

</details>

**Exercise 12.4.** Show that Joseph's form reduces to `(1 − KH)P⁻` at
`K = P⁻HᵀS⁻¹`, and that this `K` minimizes the trace of Joseph's form.

<details><summary>Answer</summary>

Expanding, Joseph's form is `(1 − KH)P⁻ − P⁻HᵀKᵀ + KSKᵀ`. At the Kalman
gain `KSKᵀ = P⁻HᵀS⁻¹HP⁻ = P⁻HᵀKᵀ`, and the last two terms cancel. The
trace is `tr P⁻ − 2 tr(KHP⁻) + tr(KSKᵀ)`, whose derivative with respect
to `K`, `−2P⁻Hᵀ + 2KS`, vanishes at the Kalman gain.

</details>

### 12.1.3 Sequential Bayes on the Bloch Sphere

The qubit's state does not move between shots, so the predict step is
the identity. What is new is a non-Gaussian likelihood: Born's rule.

#### The Born Likelihood on a Grid

A pure state has Bloch vector `r = (sin θ cos φ, sin θ sin φ, cos θ)`. A
shot along `n̂` gives up with probability `(1 + r·n̂)/2` (the quantum
mechanics book, §8.3.2), so each shot multiplies the posterior by
`(1 ± r·n̂)/2`. After `n_i` shots along axis `i` with `k_i` ups,

    L(θ, φ) = Π_{i = x, y, z} [(1 + r_i)/2]^{k_i} [(1 − r_i)/2]^{n_i − k_i},

which `bloch_log_likelihood(theta, phi, counts, shots)` returns in
logarithms. The up-counts are sufficient, as `k` was in Example 12.1. The
uniform prior on the sphere has density proportional to `sin θ` on a
grid in `(θ, φ)`.

**Example 12.6** (Nine hundred shots, one at a time and all at once). The
true state is `θ = π/3`, `φ = 0`. Seed 1208 draws 300 shots along each of
`x`, `y`, `z` in cyclic order. The program multiplies a 60 × 120 grid
posterior by each shot's Born factor in turn and compares the result
with one update from the final counts:

```text
--- Example 12.6: Nine hundred shots, one at a time and all at once
true state theta = pi/3, phi = 0: P(up) along x, y, z = 0.9330, 0.5000, 0.7500
seed 1208, 300 shots each along x, y, z in turn: k = (x 280, y 141, z 223)
60 x 120 grid: 900 one-shot updates vs one update from the counts: max difference below 1e-12
```

The 900 small updates and the one large update are the same calculation
in a different order, as the ledger argument promised.

#### The Posterior Mean Is a Physical State

The posterior mean `r̂ = E[r | data]` is an average of unit vectors, so it
lies inside the Bloch ball: a physical, generally slightly mixed, state by
construction (Blume-Kohout 2010). *Linear inversion*,
`r̂_i = 2k_i/n − 1` of [§6.4.3](06-maximum-likelihood.md#643-the-spin-direction-and-the-qubit-state), is unbiased
but unconstrained. Each component has variance `(1 − r_i²)/n`, so for a
pure state

    E|r̂|² = 1 + Σ_i (1 − r_i²)/n = 1 + 2/n > 1

(Exercise 12.5): on average the linear-inversion vector is longer than
any physical Bloch vector.

**Example 12.7** (Posterior mean against linear inversion). On a fine
900 × 1800 grid the program computes the posterior mean from the counts
of Example 12.6 and the linear-inversion vector, and, from the three
binomial laws, the exact probability that linear inversion leaves the
ball:

```text
--- Example 12.7: Posterior mean against linear inversion
posterior mean Bloch vector (0.8672, -0.0602, 0.4893), |r| = 0.9975
linear inversion r_i = 2k_i/n - 1: (0.8667, -0.0600, 0.4867), |r| = 0.9958
true (0.8660, 0.0000, 0.5000)
over all experiments: E|r_LI|^2 = 1.006667 (1 + 2/300 = 1.006667); P(|r_LI| > 1) = 0.5334 exact, 0.5376 Gaussian
```

This run is lucky: both estimates lie inside the ball. Over all
experiments linear inversion leaves it 53.3 % of the time; the Gaussian
approximation 0.5376 comes from `|r̂|² − 1 ≈ 2r·δ + |δ|²`, whose mean
`2/300` is positive and whose spread is `2√(0.375/300)`. The Bayesian
estimate respects the physics automatically, while the frequentist one
must be constrained, as the maximum-likelihood fit over the ball of
[Chapter 6](06-maximum-likelihood.md) does.

#### Posterior Widths and the Fisher Information

With many shots the posterior is nearly Gaussian with variance equal to
the inverse Fisher information (the Bernstein–von Mises theorem of
[§10.3.2](10-bayesian-inference.md#1032-credible-is-not-confidence)). A shot with success probability
`p(θ)` carries `(∂p/∂θ)²/[p(1 − p)]` units about `θ`
([Chapter 7](07-cramer-rao.md)). At `φ = 0` an `x` shot has
`p = (1 + sin θ)/2`, so `I = (cos θ/2)²/[(1 − sin²θ)/4] = 1`; a `z` shot
also gives 1; a `y` shot gives nothing about `θ` and `sin²θ = 0.75` about
`φ` (Exercise 12.6).

**Example 12.8** (Posterior widths against the Fisher information). The
program computes the posterior standard deviations on the fine grid and
the Fisher information:

```text
--- Example 12.8: Posterior widths against the Fisher information
posterior mean angles theta 1.0591 rad (true 1.0472), phi -0.0692 rad (true 0)
total Fisher information: I_n(theta) = 600.0 (x and z shots, 1 each), I_n(phi) = 225.0 (y shots, sin^2 theta = 0.75 each)
posterior sd: theta 0.0411 rad (1/sqrt(I_theta) = 0.0408), phi 0.0659 rad (1/sqrt(I_phi) = 0.0667)
```

The widths, 0.0411 and 0.0659 rad, are within 1.5 % of `1/√600` and
`1/√225`. The `φ` posterior is wider because only a third of the shots
speak to it, at three quarters strength. Both posterior means lie within
two standard deviations of the truth.

#### Exercises

**Exercise 12.5.** Show that linear inversion of a pure state with `n`
shots per axis has `E|r̂|² = 1 + Σ(1 − r_i²)/n`, and evaluate it for
`n = 300`.

<details><summary>Answer</summary>

`k_i` is binomial with `p_i = (1 + r_i)/2`, so `r̂_i` has mean `r_i` and
variance `4p_i(1 − p_i)/n = (1 − r_i²)/n`. Summing
`E r̂_i² = r_i² + (1 − r_i²)/n` over axes with `Σ r_i² = 1` gives
`1 + 2/n = 1.006667` (Example 12.7 checks it against the binomial sums).

</details>

**Exercise 12.6.** Show that a `y` shot carries `sin²θ` units about `φ`
at `φ = 0`. At `θ = π/3`, `φ = π/4`, how much does one `x` shot carry,
and an `x` shot plus a `y` shot? What if all shots are along `z`?

<details><summary>Answer</summary>

For a `y` shot `∂p/∂φ = sin θ cos φ/2` and `p(1 − p) = (1 − sin²θ sin²φ)/4`,
so `I = sin²θ cos²φ/(1 − sin²θ sin²φ)`, which is `sin²θ` at `φ = 0`. For
an `x` shot `I = sin²θ sin²φ/(1 − sin²θ cos²φ)`. At `φ = π/4` both are
`0.375/0.625 = 0.6`, and the pair gives 1.2. Which axes inform depends on
where the state is. With `z` shots only, the likelihood does not depend
on `φ` at all, and the posterior in `φ` stays uniform.

</details>

## 12.2 Tracking the Aircraft

The running radar data set follows an aircraft in range. This sub chapter
writes its motion as a linear-Gaussian model, runs the filter for a
hundred scans, proves on the data that the recursion equals one batch
conditioning, and finds the steady state, a fixed-gain α–β filter.

### 12.2.1 The Constant-Velocity Model

A filter needs a forecast: straight-line motion plus a random push.

#### Continuous White-Noise Acceleration

The state is `x = (r, ṙ)`, range (m) and range rate (m/s), sampled every
`T` seconds. Between scans the aircraft flies at constant velocity except
for a random acceleration `a(t)`, modelled as *white noise* of spectral
density `q`: `E[a(t)a(t′)] = q δ(t − t′)`, the idealization of buffeting
and small corrections. Over one interval

    x_k = F x_{k−1} + w_k,   F = [[1, T], [0, 1]],   w_k = ∫₀^T (s, 1)ᵀ a(t_k − s) ds,

since a kick received a time `s` before the scan has moved the position
by `s` times itself. Because `a` is white, the double integral for the
covariance of `w_k` collapses to a single one:

    Q = q ∫₀^T [[s², s], [s, 1]] ds = q [[T³/3, T²/2], [T²/2, T]].

The measurement is range alone, `H = [1, 0]`, `R = σ_r²`. The units of
`q` are m²/s³: the velocity diffuses by `qT` per interval, a random walk,
and the position, its integral, by `qT³/3`. `cv_model(T, q, sigma_r)`
returns `(F, H, Q, R)`.

**Example 12.9** (Building Q by integration). The program calls
`cv_model(1, 1, 50)`, evaluates the integral by quadrature, and checks
the determinant:

```text
--- Example 12.9: Building Q by integration
cv_model(T = 1 s, q = 1 m^2/s^3, sigma_r = 50 m):
  F = [[1.0, 1.0], [0.0, 1.0]], H = [[1.0, 0.0]], R = [[2500.0]]
  Q = [[0.333333, 0.500000], [0.500000, 1.000000]]
  quadrature of q Phi(s) G G^T Phi(s)^T over [0, T]: [[0.333333, 0.500000], [0.500000, 1.000000]]
  det Q = 0.083333 (q^2 T^4/12 = 0.083333)
  T = 5 s: Q = [[41.6667, 12.5000], [12.5000, 5.0000]]
```

The determinant, `q²T⁴/12`, is positive: an acceleration that varies
within the interval can change position and velocity in any ratio. At
`T = 5 s` the position entry is 125 times larger: a radar that looks less
often must expect more surprise per look.

#### Two Meanings of q

The radar engineering book, §11.1.2, uses the *discrete white-noise
acceleration* model instead: the acceleration is constant over each
interval with standard deviation `σ_w`, giving the singular
`Q_d = σ_w²[[T⁴/4, T³/2], [T³/2, T²]]`. Both are legitimate, but `q` is a
spectral density (m²/s³) and `σ_w²` a variance (m²/s⁴). Matching the
velocity variance per interval needs `σ_w² = q/T`, and even then the
position entries differ, `qT³/4` against `qT³/3`. Copying a tuned `q`
from one model into the other is a units error.

**Example 12.10** (The discrete and continuous models side by side). The
program sets `σ_w² = q/T`, solves both steady states (the Riccati
equation of [§12.2.3](#1223-the-steady-state-and-the-αβ-filter)), and
checks the discrete one against Kalata's closed form, the radar
engineering book, §11.3.1:

```text
--- Example 12.10: The discrete and continuous models side by side
same velocity variance per scan: sigma_w^2 T^2 = q T
  model                       Q_11      Q_12     Q_22     alpha    beta   filtered sd
  continuous, q = 1            0.3333    0.5000   1.0000   0.1813  0.0181    21.29 m
  discrete, sigma_w^2 = q/T    0.2500    0.5000   1.0000   0.1812  0.0181    21.28 m
Kalata's closed form for the discrete model, Lambda = sigma_w T^2/sigma_r = 0.0200: alpha = 0.1812, beta = 0.0181
```

With matched velocity variances the gains differ by less than one part
in two thousand. For this aircraft the random acceleration moves it only
about half a metre per scan (`σ_wT²/2 = 0.5 m`) against a 50 m
measurement error (Kalata's index `Λ = σ_wT²/σ_r = 0.02`), so the extra
twelfth of a square metre in `Q₁₁` (0.333 against 0.250) is
irrelevant; it matters more as `Λ` grows (Exercise 12.8).

#### Exercises

**Exercise 12.7.** Derive `Q` for the continuous white-noise model and
show that `det Q = q²T⁴/12`. How far does the aircraft (`q = 1`) wander
from a straight line in 100 s?

<details><summary>Answer</summary>

`E[w wᵀ] = ∫∫ (s, 1)ᵀ(s′, 1) q δ(s − s′) ds ds′ = q∫₀^T [[s², s], [s, 1]] ds`,
which gives `Q`, and `det Q = q²(T⁴/3 − T⁴/4) = q²T⁴/12`. Over
`t = 100 s` the position variance is `qt³/3`, a standard deviation of
577.4 m, and the velocity's is 10 m/s. One scan's drift, 0.58 m, is far
below the 50 m measurement error; a hundred scans' drift is more than
ten times it. The model is the better source over short times, the measurements
over long ones.

</details>

**Exercise 12.8.** The radar engineering book's running tracker has
`σ_w = 1 m/s²`, `T = 1 s` and `σ_v = 10 m`, for which Kalata's formula
gives `α = 0.36`, `β = 0.08`. Find the steady gains of `cv_model(1, 1, 10)`.
Why do the models now differ more than in Example 12.10?

<details><summary>Answer</summary>

The DARE gives `α = 0.3606`, `β = 0.0800`. The tracking index is now
`Λ = 0.1`, five times larger, so the process noise matters more against
the measurement noise, and the different position noise (`1/3` against
`1/4`) now shifts `α` by 0.0006 rather than the 0.00007 of
Example 12.10.

</details>

### 12.2.2 The Filter Is Batch Conditioning

The Kalman filter is a recursion, but what it computes is a single
conditional distribution.

#### The Predict–Update Cycle on the Aircraft

Pushing a Gaussian posterior through the linear map `F` and adding the
independent noise `w` gives the prediction

    x̂⁻ = F x̂,     P⁻ = F P Fᵀ + Q.

The update is that of [§12.1.2](#1212-conditioning-a-gaussian-the-kalman-update).
`KalmanFilter1D.fit` alternates the two and records the normalized
innovation squared of [§12.3.1](#1231-nees-and-nis):

```python
for z in data:
    self.predict()
    nu, S = self.update(z)
    xs.append(self.x.copy())
    ps.append(self.P.copy())
    nis.append(float(nu @ np.linalg.solve(S, nu)))
```

The filter starts from a *cue*, the rough state a search radar hands
over. The data set draws the cue from the prior around the truth
(standard deviations 500 m and 50 m/s), so the filter's assumptions are
true from the first scan.

**Example 12.11** (One hundred scans of the aircraft). The aircraft
starts at 50 km, closing at 150 m/s; `T = 1 s`, `σ_r = 50 m`,
`q = 1 m²/s³`; seed 1201 draws the cue, trajectory and measurements. The
program runs `fit` over the 100 measurements:

```text
--- Example 12.11: One hundred scans of the aircraft
aircraft: x0 = (50 km, -150 m/s), T = 1 s, sigma_r = 50 m, q = 1 m^2/s^3, 100 scans (seed 1201)
cue (prior mean) (50579.6 m, -182.26 m/s), sd (500 m, 50 m/s)
  scan   measurement   estimate     truth       error   filter sd
     1      49837.5     49843.0     49850.0      -7.0    49.75 m
     2      49628.9     49637.7     49700.7     -63.1    40.83 m
     5      49182.7     49225.2     49258.2     -33.0    37.51 m
    10      48548.9     48539.1     48523.3      15.8    29.34 m
    50      42795.1     42819.7     42840.8     -21.0    21.29 m
   100      35691.8     35673.4     35717.0     -43.6    21.29 m
velocity at scan 100: estimate -143.45 m/s, truth -139.84 m/s, filter sd 3.085 m/s
cue's forecast for scan 1: 50397.3 m; first innovation -559.8 m; errors in filter sd at scans 2 and 100: -1.54, -2.05
```

The first measurement is 560 m short of the cue's forecast, and the
filter jumps almost all the way to it (Example 12.3). Within ten scans it
is down to 29 m, better than one measurement, because it now knows the
velocity and can average along the line; from scan 50 on it reports
21.29 m. The errors at scans 2 and 100 are 1.5 and 2.1 standard
deviations, individually unremarkable. Whether they are collectively
consistent with `P` is the question of [§12.3](#123-is-the-filter-honest).

#### One Solve Against One Hundred Updates

Every quantity in the model is linear in the Gaussian inputs (the cue
error and the process and measurement noises), so `x₁₀₀` and
`z₁, …, z₁₀₀` are jointly Gaussian, a vector of 102 components. With
`P_i⁻` the no-data covariance of `x_i` after `i` predictions from the cue,
and `j ≥ i`,

    Cov(z_j, z_i) = H F^{j−i} P_i⁻ Hᵀ + σ_r² δ_ij,     Cov(x₁₀₀, z_i) = F^{100−i} P_i⁻ Hᵀ.

One application of the conditioning formula then gives
`E[x₁₀₀ | z_{1:100}]` from a single 100 × 100 solve: the *batch* estimate,
which is also the generalized least squares of
[Chapter 11](11-least-squares-spectra.md) with the cue as a datum. If the
filter is exact recursive Bayes, the two must agree.

**Example 12.12** (Kalman filter against batch conditioning). The program
builds the covariances from the formulas above and conditions:

```text
--- Example 12.12: Kalman filter against batch conditioning
joint Gaussian of (x_100, z_1..z_100): dimension 102
  prior sd of z_1 505.0 m, of z_100 5058.2 m; correlation of z_1 and z_100 0.1958
  batch: E[x_100 | z_1..z_100] = (35673.4074 m, -143.45404 m/s)
  Kalman filter at scan 100      (35673.4074 m, -143.45404 m/s)
  largest difference below 1e-6
  posterior sd: batch (21.2879 m, 3.08491 m/s), Kalman (21.2879 m, 3.08491 m/s)
```

The answers agree to better than a micrometre, and the covariances to
nine digits. The output also shows why nobody tracks this way: the prior
spread of `z₁₀₀` is 5 km, and `z₁` and `z₁₀₀` are correlated through the
cue, so the batch is a dense system that grows with the track. The filter
does constant work per scan, because `x̂` and `P` are a *sufficient
summary* of the past for predicting the future, as a navigator's
dead-reckoning position summarizes the log.

#### Exercises

**Exercise 12.9.** A dense `K × K` Cholesky solve costs about `K³/3`
multiply-adds. Compare the batch cost at `K = 100` and `K = 10⁴` scans
with the filter's fixed few dozen operations per scan.

<details><summary>Answer</summary>

`3.3 × 10⁵` and `3.3 × 10¹¹`, repeated at every scan for a current
estimate, against a few thousand operations in total for the filter on
the long track. The recursion is the batch answer computed in the order
the data arrive.

</details>

**Exercise 12.10.** Conditioning `x₅₀` on all of `z₁, …, z₁₀₀` is called
*smoothing*; the filter's `x̂₅₀` uses only `z₁, …, z₅₀`. Predict which is
better, then compute both position standard deviations (the program uses
the batch and, as a second method, the backward recursion of Rauch, Tung
and Striebel (1965)).

<details><summary>Answer</summary>

The smoothed estimate uses fifty more measurements, so it cannot be
worse: 11.18 m against 21.29 m. It beats the 15.8 m of combining the filtered 21.29 m with
the backward prediction's 23.53 m as if they were scalars, because the
forward and backward errors in position are tied to velocity errors of
opposite sign and partly cancel.
A tracker that must act now filters; a post-flight analysis smooths.

</details>

### 12.2.3 The Steady State and the α–β Filter

`P` depends on `F`, `H`, `Q`, `R` and the cue's `P₀`, never on the
measurements. It can be computed before the aircraft is seen, and it
converges.

#### The Riccati Recursion Forgets the Cue

Combining predict and update gives a recursion for `P⁻` alone,

    P⁻_{k+1} = F [P⁻_k − P⁻_k Hᵀ (H P⁻_k Hᵀ + R)⁻¹ H P⁻_k] Fᵀ + Q,

a *matrix Riccati equation*. The update shrinks the covariance, the
prediction grows it by `Q`, and like a leaky bucket under a tap it
settles where the two balance. For a range-only measurement the gains
have a direct reading: since `P₁₁ = P⁻₁₁R/S`, the position gain
`K₁ = P⁻₁₁/S` equals `P₁₁/σ_r²`, and likewise `K₂ = P₂₁/σ_r²`.

**Example 12.13** (The covariance forgets the cue). The program tabulates
the covariance and gains of the run of Example 12.11 and reruns the
recursion from a cue ten times vaguer:

```text
--- Example 12.13: The covariance forgets the cue
  scan   pos sd (m)   vel sd (m/s)   gain alpha_k   beta_k = T K2
     1       49.75        49.764         0.9902         0.0098
     2       40.83        40.538         0.6667         0.3335
     3       40.79        28.696         0.6657         0.3313
     5       37.51        15.065         0.5627         0.1812
    10       29.34         5.752         0.3443         0.0552
    20       22.70         3.206         0.2062         0.0206
    30       21.36         3.091         0.1826         0.0181
    50       21.29         3.085         0.1813         0.0181
   100       21.29         3.085         0.1813         0.0181
P_k within 0.1 % of the steady state from scan 45
a cue ten times vaguer: P at scan 100 within 1e-6 (relative) of the same steady state
```

At scan 1 the gain is 0.99 and the velocity is still unknown to 50 m/s;
two ranges a second apart bring it to 40 m/s, and ten to under 6 m/s.
The gains fall as the filter's trust in its forecast grows, and from
scan 45 the covariance is within 0.1 % of its limit, which a vaguer cue
reaches too: the steady state belongs to the model, not to the cue.

#### The Algebraic Riccati Equation and the α–β Filter

At the fixed point `P⁻_{k+1} = P⁻_k = P∞` the recursion becomes the
*discrete algebraic Riccati equation* (DARE), which
`scipy.linalg.solve_discrete_are(F.T, H.T, Q, R)` solves (the transposes
adapt SciPy's control-theory convention). The recursion converges to it
from any cue when every state component is eventually visible in the
measurements and driven by noise, both true here. The steady filter has
constant gains `α = K₁` and `β = TK₂`, and with them it needs no matrices:

    x⁻ = x + T v,     ρ = z − x⁻,     x ← x⁻ + α ρ,     v ← v + (β/T) ρ.

This is the *α–β filter* of early track-while-scan radars (the radar
engineering book, §11.3.1). It is the steady Kalman filter exactly, but
it uses the small steady gains from the first scan and so recovers
slowly from a poor cue. Since `K₁ = P₁₁/σ_r²` at every scan, the steady
filtered position variance is exactly `ασ_r²` (Exercise 12.11).

**Example 12.14** (The steady gains). The program solves the DARE with
SciPy and, as a second method, iterates the Riccati map 5000 times from
`P = 0`:

```text
--- Example 12.14: The steady gains
DARE (scipy.linalg.solve_discrete_are): predicted P- = [[553.507, 55.259], [55.259, 10.517]]
gains alpha = K1 = 0.1813, beta = T K2 = 0.0181
filtered sd 21.29 m, 3.085 m/s; predicted sd 23.53 m; innovation sd sqrt(S) = 55.26 m
alpha sigma_r^2 = 453.1731 m^2 = filtered position variance 453.1731 m^2
iterating the Riccati map 5000 times from P = 0: alpha = 0.1813
track worth (50/21.29)^2 = 1/alpha = 5.52 independent measurements
```

The steady gains are `α = 0.1813` and `β = 0.0181`. The filter turns
50 m measurements into a 21.29 m track and an unmeasured velocity known
to 3.085 m/s. The forecast spreads to 23.53 m between scans, and the
innovation, forecast error plus measurement error, has standard
deviation `√(553.5 + 2500) = 55.26 m`. The track is worth
`(50/21.29)² = 1/α = 5.52` independent measurements: in effect the
filter averages about five recent scans, moved forward along the
estimated velocity.

#### Exercises

**Exercise 12.11.** Show that for a range-only measurement `P₁₁ = K₁σ_r²`
at every scan, and hence that the steady filtered position variance is
`ασ_r²`.

<details><summary>Answer</summary>

The (1, 1) entry of `(1 − KH)P⁻` is
`(1 − K₁)P⁻₁₁ = P⁻₁₁(1 − P⁻₁₁/S) = P⁻₁₁σ_r²/S = K₁σ_r²`. In the steady
state `K₁ = α`, so `P₁₁ = 0.1813 × 2500 = 453.17 m²`, a standard
deviation of 21.29 m.

</details>

**Exercise 12.12.** Find the steady gains and filtered position standard
deviation for `q = 100 m²/s³`. Is a larger `q` a better or a worse filter
for this aircraft?

<details><summary>Answer</summary>

`α = 0.4687`, `β = 0.1458`, and `√(0.4687 × 2500) = 34.23 m`. A filter
expecting more manoeuvres trusts its forecast less and averages over
fewer scans. For an aircraft that really has `q = 1` it is worse: its
actual error is 31.05 m ([§12.3.2](#1232-p-is-not-an-error-bar)) against
the matched filter's 21.29 m. For a manoeuvring aircraft it would be
better.

</details>

## 12.3 Is the Filter Honest?

The covariance `P` is a claim, "my position error is 21 m", computed
before a single measurement is seen, and true only if the model is true.
This sub chapter builds the statistical tests of that claim and shows how
badly a plausible filter can misreport its own accuracy.

### 12.3.1 NEES and NIS

If the model is right, two normalized quantities have known χ² laws. One
needs the truth, the other only the data.

#### Normalized Errors Are Chi-Square

When the model holds, the error `e = x − x̂` is Gaussian with covariance
`P`. Whiten it: with the Cholesky factorization `P = LLᵀ`, `u = L⁻¹e` has
identity covariance, so

    NEES = eᵀP⁻¹e = uᵀu ~ χ²(n_x),

the *normalized estimation error squared*. A χ² variable with `d`
degrees of freedom, a sum of `d` squared standard normals
([§2.3.1](02-counting-noise.md#231-gaussian-chi-square-and-gamma-laws)), has mean `d` and variance `2d`. The
NEES measures the error in units of the filter's own ellipse: a value
near 2 for a two-component state says "the error is as large as I said".
Likewise the innovation is Gaussian with covariance `S_k`, so

    NIS = ν_kᵀS_k⁻¹ν_k ~ χ²(n_z),

the *normalized innovation squared*, with one degree of freedom for a
range. Moreover a correct filter's innovations are *white*: `ν_k` is the
part of `z_k` the past could not predict, and a conditional-mean residual
is uncorrelated with everything it was conditioned on, including all
earlier innovations. The NEES needs the true state, which only a
simulation knows; the NIS needs only the measurement and the forecast,
so a filter can check itself in the field.

**Example 12.15** (NEES and NIS on the aircraft run). For the seed-1201
track, the program computes the NEES at scan 100, the first NIS values,
and the averages over all 100 scans:

```text
--- Example 12.15: NEES and NIS on the aircraft run
scan 100: error (43.6 m, 3.61 m/s); NEES = e^T P^-1 e = 4.308 (chi2(2): P(NEES > this) = 0.116)
NIS: first five 1.229, 0.093, 1.457, 1.719, 1.653
time-averaged NIS over 100 scans 1.0212; 95 % band [0.742, 1.296]: pass
time-averaged NEES over 100 scans 2.086 (the truth is known only in simulation)
```

The NEES at scan 100, 4.31, is twice its mean, yet a χ²(2) variable (an
exponential of mean 2) exceeds it with probability 0.116: one NEES is one
draw from a long-tailed law. Averaged over the run it is 2.09, and the
average NIS is 1.021 against its expected 1. The first NIS is the
innovation of −559.8 m of Example 12.11, squared and divided by
`S₁ = P⁻₁₁ + σ_r²`.

#### Acceptance Bands

To test, average the statistic and compare it with a band that holds it
with probability 0.95 under the model. A sum of `N` independent `χ²(d)`
values is `χ²(Nd)`, so the band for the average is
`[χ²_{Nd}(0.025), χ²_{Nd}(0.975)]/N`, with `χ²_m(p)` the `p`-quantile;
`chi2_band(dof, runs, level)` returns it. The two standard tests
(Bar-Shalom, Li and Kirubarajan 2001) average the NEES over `M`
independent simulated runs, `M·NEES‾ ~ χ²(Mn_x)`, and the NIS of one run
over its `K` white innovations, `K·NIS‾ ~ χ²(Kn_z)`.

**Example 12.16** (Acceptance bands). The program evaluates the bands for
one NEES, for the 500-run average NEES used in
[§12.3.2](#1232-p-is-not-an-error-bar), and for one run's 100-scan NIS,
next to the normal approximation `d ± 1.96√(2d/N)`:

```text
--- Example 12.16: Acceptance bands
  statistic                              95 % band            normal approximation
  one NEES (2 dof)                      [ 0.051,  7.378]     [-1.920,  5.920]
  500-run average NEES (2 dof)          [ 1.829,  2.179]     [ 1.825,  2.175]
  100-scan average NIS (1 dof)          [ 0.742,  1.296]     [ 0.723,  1.277]
```

A single NEES may lie anywhere from 0.05 to 7.4 and still be consistent,
so only gross errors show in one draw. Averaging 500 runs narrows the
band to `[1.829, 2.179]`, about ±9 %. One run's NIS band is
`[0.742, 1.296]`, and the seed-1201 track's 1.021 lies well inside. The
normal approximation fails for one NEES (its lower edge is negative) and
is slightly off for the NIS, whose χ² law is skewed to the right; with
1000 degrees of freedom the two nearly agree, the central limit theorem
of [§3.2.1](03-limit-theorems.md#321-sums-forget-their-parts) at work.

#### Exercises

**Exercise 12.13.** Give the 95 % band for one run's 100-scan average
NIS and compare it with `1 ± 1.96√(2/100)`. Why is the exact band not
symmetric about 1?

<details><summary>Answer</summary>

`[χ²₁₀₀(0.025), χ²₁₀₀(0.975)]/100 = [0.7422, 1.2956]` against the
normal `[0.7228, 1.2772]`. A χ² law is bounded below by zero with a long
right tail; its skewness `√(8/m)` is 0.28 at `m = 100`, which shifts
both edges up by about 0.02.

</details>

**Exercise 12.14.** Why can the NEES test not be run on a real aircraft,
while the NIS test can? What does the NIS lose by not seeing the truth?

<details><summary>Answer</summary>

The NEES needs the true state; the NIS needs only `ν` and `S`, which the
filter computes. The price is indirectness: the NIS sees the state error
only through `HP⁻Hᵀ`, diluted by `R`. When `R` dominates `S`, as here
(2500 of 3053.5 m²), the NIS is a blunt instrument, as
[§12.3.2](#1232-p-is-not-an-error-bar) quantifies.

</details>

### 12.3.2 P Is Not an Error Bar

A filter with the wrong `Q` reports its covariance as confidently as the
right one. This section computes what it actually delivers and how well
the tests detect the difference.

#### The Error Covariance of a Mistuned Filter

Let the filter use process noise `Q_f` while the aircraft has the true
`Q`. The filter's `P_f` follows the Riccati recursion with `Q_f`, and its
gains `K_k` come from `P_f`. Its actual error obeys Joseph's algebra
([§12.1.2](#1212-conditioning-a-gaussian-the-kalman-update)) with the
filter's gains but the true noise (Exercise 12.15):

    P_true⁻ = F P_true Fᵀ + Q,     P_true = (1 − K_kH) P_true⁻ (1 − K_kH)ᵀ + K_kRK_kᵀ.

Here Joseph's form earns its keep, being valid for any gain. The NEES the
filter computes then has expectation

    E[eᵀP_f⁻¹e] = E[tr(P_f⁻¹eeᵀ)] = tr(P_f⁻¹P_true),

by the cyclic property of the trace, which is exactly 2 for the matched
filter.

**Example 12.17** (Claimed and true accuracy of three filters). Filters
tuned with `q_f = 1`, `0.01` and `100` track the same `q = 1` aircraft.
The program runs both covariance recursions for 100 scans:

```text
--- Example 12.17: Claimed and true accuracy of three filters
truth q = 1; Joseph recursion with each filter's gains and the true Q, 100 scans
  filter q   claimed sd(pos)   true sd(pos)   claimed sd(vel)   true sd(vel)   tr(P_f^-1 P_true)
      1.00          21.29 m        21.29 m         3.085 m/s       3.085 m/s          2.000
      0.01          12.40 m        60.58 m         0.559 m/s       4.836 m/s         97.972
    100.00          34.23 m        31.05 m        16.478 m/s       8.925 m/s          1.080
```

The `q_f = 0.01` filter believes the aircraft flies almost straight, so it
keeps a long memory and reports 12.40 m. The real aircraft wanders, the
memory drags stale positions along, and the actual error is 60.58 m, five
times the claim and worse than one raw measurement; its expected NEES is
98. The `q_f = 100` filter makes the opposite mistake: it keeps a short
memory, passes more measurement noise, reports 34.23 m and achieves
31.05 m, pessimistic but not by much. Both are less accurate than the
matched 21.29 m, since the Kalman gain minimizes the error. The costs are
lopsided, as the radar engineering book, §11.2.3, also found:

| filter | claim | truth | harm |
|---|---|---|---|
| `q_f` too small (overconfident) | 12.4 m | 60.6 m | rejects the target's own detections; loses the track |
| matched | 21.3 m | 21.3 m | none |
| `q_f` too large (underconfident) | 34.2 m | 31.1 m | admits more clutter into its gates |

When in doubt, err toward too much process noise, and lower it while the
NIS test keeps passing.

#### Five Hundred Runs

For each filter, 500 runs with independent cues, trajectories and
measurements (seeds 1202, 1203, 1204) are tracked for 100 scans. The
program runs the same Joseph recursion as `KalmanFilter1D` on all runs at
once, as arrays, and checks run 0 against the class.

**Example 12.18** (Five hundred runs of three filters). The table gives
the run-averaged NEES at scan 100 against `tr(P_f⁻¹P_true)` and its
verdict, the fraction of runs whose own NIS falls outside
`[0.742, 1.296]`, and the mean NIS:

```text
--- Example 12.18: Five hundred runs of three filters
500 runs per filter; truth q = 1; 95 % band for the run-averaged NEES [1.829, 2.179], for one run's NIS [0.742, 1.296]
  filter q  seed   mean NEES  expected  verdict   NIS rejected   mean NIS
      1.00  1202      2.021     2.000   pass           0.060     1.0034
      0.01  1203     98.188    97.972   FAIL           0.612     1.6209
    100.00  1204      1.154     1.080   FAIL           0.182     0.8564
```

The mean NEES matches the exact expectation in each case. The NEES test,
with the truth in hand, passes the matched filter and fails both others,
the overconfident one spectacularly (98 against a band ending at 2.18),
the underconfident one narrowly (1.15 against a band starting at 1.83).
The field test is far weaker. The single-run NIS rejects 6.0 % of the
matched filter's runs (nominal 5 %, Monte Carlo error ±1 %), flags the
overconfident filter in 61 % of runs, a good chance but no certainty, and
the underconfident one in only 18 %.

#### Why the NIS Is a Blunt Instrument

For a mistuned filter the normalized innovations `u_k = ν_k/√S_{f,k}` are
still Gaussian with mean zero, but neither of unit variance nor white.
Each `u_k` is linear in the 302 Gaussian inputs (cue error, process and
measurement noises), so `u` has an exactly computable covariance `C`,
and `K·NIS‾ = uᵀu` is a sum of independent `λ_jχ²(1)` terms, `λ_j` the
eigenvalues of `C`. Its tail probabilities follow from the
characteristic function `Π_j(1 − 2iλ_jt)^{−1/2}` by numerical inversion
(the Gil-Pelaez formula).

**Example 12.19** (The exact law of the time-averaged NIS). The program
builds `C` for each filter by carrying the linear map through the
filter's equations, and inverts the characteristic function:

```text
--- Example 12.19: The exact law of the time-averaged NIS
u = nu/sqrt(S_f) is Gaussian with covariance C; K NIS-bar = u^T u = sum of lambda_j chi2(1)
  filter q   E[NIS-bar]   sd[NIS-bar]   P(outside band) exact   Monte Carlo (500 runs)
      1.00       1.0000        0.1414                   0.050        0.060
      0.01       1.5808        0.6704                   0.592        0.612
    100.00       0.8525        0.1274                   0.197        0.182
```

For the matched filter `C` is the identity, the whiteness of
[§12.3.1](#1231-nees-and-nis) confirmed, and the rejection rate is 0.050
exactly. For the overconfident filter the mean NIS is 1.58 but its
standard deviation is 0.67, nearly five times the matched 0.141: its
stale forecast errs in the same direction for many scans, the
innovations are strongly correlated, and a correlated average is little
better than a few independent draws, so 41 % of runs land inside the
band by chance. The underconfident filter's mean NIS, 0.85, is only 0.87
of its standard deviation above the lower edge at 0.742, so only 20 % of
runs fall outside. The exact 0.592 and 0.197 agree with the Monte Carlo's
0.612 and 0.182 within its binomial error. `P` is not an error bar until
the data have been allowed to check it.

#### Exercises

**Exercise 12.15.** Show that a linear filter with any gain sequence
`K_k` has an error covariance obeying the Joseph recursion with the true
`Q`, and hence that `E[NEES] = tr(P_f⁻¹P_true)`.

<details><summary>Answer</summary>

With `x_k = Fx_{k−1} + w_k` and `x̂_k = Fx̂_{k−1} + K_k(z_k − HFx̂_{k−1})`,
the error is `e_k = (1 − K_kH)(Fe_{k−1} + w_k) − K_kv_k`. The three terms
are independent with covariances `FP_trueFᵀ`, `Q` and `R`, which gives
the recursion; then `E[eᵀP_f⁻¹e] = tr(P_f⁻¹E[eeᵀ]) = tr(P_f⁻¹P_true)`.

</details>

**Exercise 12.16.** The underconfident filter's average NIS has mean
0.8525 and standard deviation 0.1274, the overconfident filter's 1.5808
and 0.6704 (Example 12.19). Estimate each rejection probability with a
normal approximation, compare with the exact 0.197 and 0.592, and
explain the difference.

<details><summary>Answer</summary>

For `q_f = 100`, `Φ((0.742 − 0.8525)/0.1274) + 1 − Φ((1.296 − 0.8525)/0.1274) = 0.194`,
close to 0.197: its innovations are nearly independent and the CLT holds.
For `q_f = 0.01` the same formula gives 0.770, far above 0.592. Its
strongly correlated innovations make the average behave like a χ² with
few effective degrees of freedom, heavily skewed, and the normal
approximation needs many effectively independent terms.

</details>

## 12.4 Sequential Tests

A sequential test decides as data arrive, and its question is when to
stop. This sub chapter builds Wald's test on the qubit, computes its
error rates and sample sizes exactly, compares it with the best
fixed-sample test, and shows what goes wrong when a fixed-sample test is
used sequentially.

### 12.4.1 Wald's Sequential Probability Ratio Test

A qubit preparation either worked, `P(up along z) = 0.75`, or failed and
left `P(up) = ½`. Every shot costs time. How few shots decide which,
with both error rates near 1 %?

#### A Jury That Can Stop Early

By the Neyman–Pearson lemma of [§8.1.2](08-detection.md#812-the-neymanpearson-lemma), the best
fixed-`n` test thresholds the log-likelihood ratio, here a running sum

    S_n = Σ_{i=1}^n z_i,     z_i = ln[f₁(x_i)/f₀(x_i)],

with `f₀`, `f₁` the outcome laws under `H₀` (`p = ½`) and `H₁`
(`p = 0.75`). Each up adds `ln 1.5`, each down `ln 0.5`: `S_n` is a
random walk drifting up under `H₁` and down under `H₀`. Wald (1945)
proposed looking after every shot, with thresholds `b < 0 < a`: stop and
accept `H₁` if `S_n ≥ a`, stop and accept `H₀` if `S_n ≤ b`, otherwise
take another shot. This *sequential probability ratio test* (SPRT) is a
jury that may deliberate as long as it needs but must return its verdict
as soon as the case is clear. `SPRT(p0, p1, alpha, beta)` stores the
steps and thresholds, and `run(data)` walks the outcomes:

```python
upper = self.upper if upper is None else upper
s = 0.0
for i, x in enumerate(data, 1):
    s += self.up if x else self.down
    if s >= upper:
        return 1, i
    if s <= self.lower:
        return 0, i
return None, len(data)
```

**Example 12.20** (The qubit SPRT and its random walk). With nominal
`α = β = 0.01`, Wald's thresholds (next topic) are `±ln 99`. The program
shows the steps, the shortest runs, and the seed-1206 stream of
Example 12.1:

```text
--- Example 12.20: The qubit SPRT and its random walk
H0: p = 0.5 (failed preparation), H1: p = 0.75 (prepared state), nominal alpha = beta = 0.01
steps: up +0.4055 = ln 1.5, down -0.6931 = ln 0.5; thresholds b = -4.5951, a = 4.5951 (ln 99 = 4.5951)
12 ups: S = 4.8656, run -> (1, 12); 11 ups: S = 4.4601, run -> (None, 11)
7 downs: S = -4.8520, run -> (0, 7)
seed-1206 stream: decision H1 after 55 shots (39 ups); S at shots 10, 30, 50, 55: -0.340, 2.276, 2.695, 4.723
```

Twelve straight ups (`12 ln 1.5 = 4.866`) are the fastest acceptance of
`H₁`, seven downs the fastest of `H₀`: a down is strong evidence against
the prepared state, whose downs are rare, an up only moderate evidence
for it. The real stream wanders (slightly negative after ten shots, with
six ups) and crosses `a` at shot 55, where the best fixed-sample test
needs 80 ([§12.4.2](#1242-sample-size-and-optimality)).

#### Wald's Thresholds and Inequalities

Let `N` be the stopping shot and `Λ_N = e^{S_N}`. For any event `E`
decided by the data up to `N`, `P₁(E) = E₀[Λ_N; E]`: weighting by the
likelihood ratio converts `H₀` probabilities into `H₁` probabilities.
On "accept `H₁`", `Λ_N ≥ e^a`, so

    1 − β′ = E₀[Λ_N; accept H₁] ≥ e^a α′,

with `α′`, `β′` the *achieved* error rates; likewise `β′ ≤ e^b(1 − α′)`.
Wald's choice treats these as equalities with the nominal rates,

    a = ln[(1 − β)/α],     b = ln[β/(1 − α)],

which then guarantee `α′ ≤ α/(1 − β)` and, adding the cross-multiplied
inequalities, `α′ + β′ ≤ α + β`. They do not guarantee `α′ ≤ α` and
`β′ ≤ β` separately, though both usually hold because `S_N` *overshoots*
the boundary by part of a step. `SPRT.exact(p)` computes the achieved
rates exactly: `S_n` depends only on the up-count `k`, so it propagates
the law of `k` shot by shot, removing paths as they cross:

```python
new = np.zeros(n + 1)
new[:-1] += prob * (1 - p)
new[1:] += prob * p
k = np.arange(n + 1)
s = k * self.up + (n - k) * self.down
hi, lo = s >= self.upper, s <= self.lower
p_h1 += new[hi].sum()
en += n * (new[hi].sum() + new[lo].sum())
new[hi | lo] = 0.0
```

**Example 12.21** (Exact error rates). The program runs `SPRT.exact` to
3000 shots, checks Wald's inequalities, measures the overshoot with a
second propagation that records `S_N`, and verifies the identity behind
the change of measure, `E₀[e^{S_N}] = 1`:

```text
--- Example 12.21: Exact error rates
exact (SPRT.exact, nmax = 3000): alpha' = P0(accept H1) = 0.00821, beta' = P1(accept H0) = 0.00767
undecided after 3000 shots: below 1e-15
Wald's bounds: alpha/(1 - beta) = 0.01010, alpha + beta = 0.02; alpha' + beta' = 0.01588
overshoot: E[S_N | accept H1] = 4.8011 under H1 (a = 4.5951), E[S_N | accept H0] = -4.8814 under H0 (b = -4.5951)
martingale check: E0[exp(S_N)] = 1.0000000000
```

The achieved rates, 0.00821 and 0.00767, are below the nominal 0.01. A
test that stops at `S_N = 4.80` on average rather than 4.595 has a
likelihood ratio 23 % above `e^a`, and proportionally fewer false
acceptances. Fewer than `10⁻¹⁵` of paths are undecided after 3000 shots.

#### Wald's Identity and the Expected Sample Size

The steps are independent with mean `E[z]`, and `N` is a *stopping
time*: whether to stop at shot `n` depends only on the first `n` shots.
*Wald's identity* then states `E[S_N] = E[N]·E[z]`, the mean of a sum of
a random number of terms. Neglecting the overshoot, `S_N` is `a` or `b`,
which gives

    E₀[N] ≈ [(1 − α)b + αa]/E₀[z],     E₁[N] ≈ [βb + (1 − β)a]/E₁[z],

an underestimate. The drifts are Kullback–Leibler divergences (the
computational-physics book, §9.2.1): `E₁[z] = D(f₁‖f₀)` and
`E₀[z] = −D(f₀‖f₁)`. The test stops after gathering about `a` nats of
evidence at `D` nats per shot.

**Example 12.22** (Expected sample sizes, exact and Wald). The program
compares the exact `E[N]` with `wald_asn`, checks Wald's identity against
the propagated `E[S_N]`, and evaluates `E[N]` midway between the
hypotheses:

```text
--- Example 12.22: Expected sample sizes, exact and Wald
E0[z] = -0.1438 (= -KL(f0||f1)), E1[z] = 0.1308 (= KL(f1||f0))
E0[N] = 33.38 exact, 31.31 Wald; E1[N] = 36.14 exact, 34.43 Wald
Wald's identity E[S_N] = E[N] E[z]: H0 -4.8020 = -4.8020; H1 4.7271 = 4.7271
E[N] at p = 0.625: 82.60
```

Wald's identity holds to all printed digits. The SPRT needs 33.4 shots
when the preparation failed and 36.1 when it worked, about two more than
Wald's 31.31 and 34.43; a failed preparation reveals itself faster
because its drift (0.1438 nats per shot) is steeper than the good one's
(0.1308). At `p = 0.625`, which neither hypothesis describes, it needs
82.6 shots.

#### Exercises

**Exercise 12.17.** Use Wald's approximation to find `E₀[N]` and `E₁[N]`
for `α = β = 0.001`. How does `E[N]` scale with `ln(1/α)`?

<details><summary>Answer</summary>

`E₀[z] = ½ ln 1.5 + ½ ln 0.5 = −0.1438` and `a = −b = ln 999 = 6.907`
give `E₀[N] ≈ [0.999(−6.907) + 0.001(6.907)]/(−0.1438) = 47.92` and
`E₁[N] ≈ 52.69`, against 31.31 and 34.43 at 0.01. Error rates ten times
smaller cost only about 50 % more shots: the thresholds, and `E[N]`,
grow as `ln(1/α)`.

</details>

**Exercise 12.18.** Evaluate the bound `α′ ≤ (1 − β′)e^{−a}` with the
exact `β′ = 0.00767`, and compare with `α/(1 − β)`. At which `p` does the
drift `E_p[z]` vanish?

<details><summary>Answer</summary>

`(1 − 0.00767)/99 = 0.010024`, slightly tighter than
`α/(1 − β) = 0.010101`; both exceed the actual 0.00821, the gap being
the overshoot. `E_p[z] = p ln 1.5 + (1 − p) ln 0.5` vanishes where
`p ln 3 = ln 2`, at `p* = ln 2/ln 3 = 0.6309`.

</details>

### 12.4.2 Sample Size and Optimality

The SPRT's promise is economy. This section measures it against the best
fixed-sample test, checks it by simulation, and finds where it fails.

#### Against the Best Fixed-Sample Test

The best fixed-`n` test accepts `H₁` if the up-count reaches `c`, with
binomial error rates `α = P₀(k ≥ c)`, `β = P₁(k < c)`. The smallest `c`
with `α ≤ 0.01` fixes `β`, and `n` grows until `β ≤ 0.01` too. A normal
approximation gives the classical sample size
`n ≈ [z_α√(p₀q₀) + z_β√(p₁q₁)]²/(p₁ − p₀)²`, with `q = 1 − p` and `z_α`
the upper `α` point of the standard normal.

**Example 12.23** (The best fixed-sample test). The program searches for
the smallest `n` with both rates at most 0.01:

```text
--- Example 12.23: The best fixed-sample test
reject H0 when the up-count k >= c, with P0(k >= c) <= 0.01; need P1(k < c) <= 0.01
    n    c    alpha     beta
   40   28  0.00829  0.17913
   60   40  0.00674  0.05414
   70   46  0.00576  0.02995
   78   50  0.00843  0.01144
   79   51  0.00641  0.01384
   80   51  0.00916  0.00894
smallest n: 80; normal approximation (z_a sqrt(p0 q0) + z_b sqrt(p1 q1))^2/(p1 - p0)^2 = 75.4
SPRT: E0[N]/n = 0.417, E1[N]/n = 0.452
```

The answer is 80 shots with `c = 51`; the table shows the lattice
effects of a discrete statistic, `α` and `β` jumping as `c` steps. The
normal approximation, 75, is optimistic. The SPRT needs 42 % of the fixed
sample under `H₀` and 45 % under `H₁`, the classic saving of about half.

#### Ten Thousand Runs per Hypothesis

**Example 12.24** (Ten thousand SPRT runs per hypothesis). The program
simulates 10,000 runs under each hypothesis (seed 1205), up to 400 shots
each:

```text
--- Example 12.24: Ten thousand SPRT runs per hypothesis
p = 0.75: mean N = 36.23 +- 0.21 (exact 36.14), median 31, 90th percentile 63, max 220; P(accept H1) = 0.9924 (exact 0.9923)
p = 0.5: mean N = 33.41 +- 0.21 (exact 33.38), median 28, 90th percentile 61, max 200; P(accept H1) = 0.0076 (exact 0.0082)
fraction of runs at p = 0.75 that need more than 80 shots: 0.0450
```

The simulation agrees with the exact values within its standard errors.
The stopping time has a long right tail: under `H₁` its median is 31, its
mean 36, its 90th percentile 63 and its longest run 220 shots, and 4.5 %
of runs need more than the fixed test's 80. The saving is on average,
paid for by occasional long runs; a hard budget forces truncation
(Exercise 12.20).

#### Between the Hypotheses

The *operating characteristic* `P_p(accept H₁)` and `E_p[N]` describe the
test at every `p`. Wald's approximations extend to any `p` through the
nonzero `h` with `E_p[e^{hz}] = 1`, which makes `e^{hS_n}` a mean-one
martingale; the change-of-measure argument then gives
`P_p(accept H₀) ≈ (e^{ha} − 1)/(e^{ha} − e^{hb})`.

**Example 12.25** (Between the hypotheses). The program computes the
exact operating characteristic and `E[N]` with `SPRT.exact`, next to
Wald's approximations:

```text
--- Example 12.25: Between the hypotheses
E[z] = 0 at p* = ln 2/ln 3 = 0.6309
     p     P(accept H1)   Wald      E[N]     Wald
  0.4000       0.0002    0.0003     19.23    18.10
  0.5000       0.0082    0.0100     33.38    31.31
  0.5500       0.0490    0.0547     49.57    46.03
  0.6000       0.2430    0.2497     74.43    67.69
  0.6250       0.4489    0.4471     82.60    74.69
  0.6309       0.5045    0.5000     83.06    75.13
  0.6500       0.6780    0.6661     80.04    72.84
  0.7000       0.9385    0.9288     55.33    51.93
  0.7500       0.9923    0.9900     36.14    34.43
  0.8000       0.9993    0.9990     25.87    24.69
```

The operating characteristic passes close to ½ at `p* = 0.6309`, where
the drift vanishes, and there `E[N]` peaks at 83 shots: with no drift the
walk reaches a boundary only by diffusion, which takes about
`a²/E[z²]` steps (75 by Wald's formula). Wald's operating characteristic
is good to about a hundredth; his `E[N]` is low by 4 to 10 %.

The SPRT is optimal in a precise sense (Wald and Wolfowitz 1948): among
all tests, sequential or not, with error rates at most the SPRT's
*achieved* `(α′, β′)`, none has a smaller expected sample size under `H₀`
or under `H₁`. The achieved rates matter: a test allowed the full nominal
0.01 could use fewer shots simply by making more errors. And the theorem
says nothing about other `p`: at `p = 0.625` the SPRT needs 82.6 shots,
more than the fixed test's 80.

#### Exercises

**Exercise 12.19.** Run `SPRT(0.5, 0.75, 0.001, 0.001).exact` at
`p = 0.5` and `p = 0.75`, and compare with the nominal rates and with
Wald's approximations of Exercise 12.17.

<details><summary>Answer</summary>

`α′ = 0.000826`, `β′ = 0.000754`, `E₀[N] = 50.03`, `E₁[N] = 54.23`. The
rates are below nominal in about the same proportion as at 0.01, and
the exact `E[N]` exceed Wald's 47.92 and 52.69 by 2.1 and 1.5 shots,
about the same absolute cost as at 0.01: the overshoot is a fraction of
one step, whatever the thresholds.

</details>

**Exercise 12.20.** A laboratory can afford at most 80 shots per
preparation. What is the probability that the SPRT is undecided after
80 shots, at `p = 0.75` and at `p = 0.625`? Compare the first with
Example 12.24.

<details><summary>Answer</summary>

`SPRT.exact(p, nmax=80)` gives `P(N > 80) = 0.0422` at `p = 0.75`
(the simulation's 0.0450 is 1.4 of its standard errors away) and 0.3808
at `p = 0.625`. A truncated SPRT must decide the undecided runs by a fixed
rule, such as the sign of `S₈₀`, and some of those forced decisions are
wrong. For an ambiguous state it is no better than a fixed test.

</details>

### 12.4.3 Peeking: Optional Stopping

The SPRT's thresholds are designed for continuous monitoring. A
fixed-sample test's are not, and using them as if they were is one of the
commonest errors in applied statistics.

#### A Fixed-n Test Checked After Every Shot

An experimenter tests `H₀: p = ½` with a one-sided 1 % z-test, the
normal approximation to the binomial test of
[§8.1.3](08-detection.md#813-uniformly-most-powerful-tests),
`z = (k − n/2)/√(n/4) > 2.326`, checks it
after every shot, and stops at the first rejection. Each check has size
0.01, but the experimenter rejects if *any* check does. The checks share
most of their data, so the size does not add like independent 1 %
chances, but it grows (Armitage, McPherson and Rowe 1969). It is the
Texas sharpshooter of the look-elsewhere effect
([§8.4.3](08-detection.md#843-looking-elsewhere)) moved from many places to many times.
`repeated_test_size(n_max, z_crit)` computes it exactly by the
propagation of `SPRT.exact`, removing each path when its `z` first
crosses.

**Example 12.26** (A 1 % test checked after every shot). The program
tabulates the exact false-alarm probability against the horizon, the
last shot checked, and simulates 4000 runs of 1000 shots (seed 1207):

```text
--- Example 12.26: A 1 % test checked after every shot
one-sided z test, z = (k - n/2)/sqrt(n/4) > 2.3263, fair-coin shots (H0 true)
  checked after every shot up to   P(false alarm), exact   ratio to 0.01
                             1                 0.0000            0.0
                             2                 0.0000            0.0
                             5                 0.0000            0.0
                            10                 0.0273            2.7
                            20                 0.0396            4.0
                            50                 0.0627            6.3
                           100                 0.0796            8.0
                           200                 0.0963            9.6
                           500                 0.1178           11.8
                          1000                 0.1339           13.4
                         10000                 0.1855           18.6
Monte Carlo, 4000 runs of 1000 shots (seed 1207): 0.1345
single test at one fixed n = 1000: 0.0105; first n at which rejection is possible: 6
```

No rejection is possible before shot 6 (six ups give `z = 2.449`). Then
the size climbs: 0.0796 within 100 shots, eight times nominal, 0.1339
within 1000 and 0.1855 within 10,000, with the simulation agreeing at
1000. A single test at the fixed `n = 1000` has size 0.0105; the rest of
the 0.1339 is the act of looking repeatedly.

#### The Iterated Logarithm and Ville's Inequality

The size keeps growing toward 1. By the *law of the iterated logarithm*
(Feller 1968), the standardized count of fair-coin shots satisfies, with
probability one,

    limsup_{n→∞} z_n/√(2 ln ln n) = 1,

so its excursions reach an envelope that grows without bound, and any
fixed level is crossed eventually. Unlimited peeking rejects a true null
with certainty; the growth is slow, which is why the error is easy to
make. The SPRT is immune. Under `H₀` the likelihood ratio `e^{S_n}` is a
mean-one martingale, and *Ville's inequality* bounds the chance that
such a martingale *ever* reaches a level `A`:
`P₀(sup_n e^{S_n} ≥ A) ≤ 1/A`. With `A = e^a = 99`, a false acceptance
has probability at most `1/99` however long the test runs. A fixed-`n`
test bounds `P(z_n > c)` at each `n`; the SPRT bounds the whole path.

**Example 12.27** (The iterated logarithm and the SPRT's protection).
The program evaluates the envelope, the `n` at which it reaches the
critical value, and the SPRT's exact false-alarm probability against
Ville's bound:

```text
--- Example 12.27: The iterated logarithm and the SPRT's protection
LIL envelope sqrt(2 ln ln n) against the fixed critical value 2.3263:
  n = 10^ 3: sqrt(2 ln ln n) = 1.9660
  n = 10^ 6: sqrt(2 ln ln n) = 2.2916
  n = 10^ 9: sqrt(2 ln ln n) = 2.4622
  n = 10^12: sqrt(2 ln ln n) = 2.5764
the envelope passes 2.3263 at n = exp(exp(z^2/2)) = 3.168e+06
SPRT under H0: P(accept H1) = 0.00821 <= 1/99 = 0.01010 for any amount of monitoring
```

The envelope crosses 2.326 only near `3.2 × 10⁶` shots, yet by shot
10,000 the peeking test has already rejected in 18.6 % of runs: the
envelope describes the eventual largest excursions, not the first
crossings. The SPRT,
monitored without limit, accepts `H₁` under `H₀` with probability 0.0082,
below Ville's 0.0101. The cure for peeking is not to stop looking but to
use a test whose error rate is computed for the way the data are looked
at.

#### Exercises

**Exercise 12.21.** What is the false-alarm probability of the 1 %
one-sided z-test checked after every shot up to 100 shots?

<details><summary>Answer</summary>

`repeated_test_size(100, 2.3263)` gives 0.0796, already eight times the
nominal rate; it is 0.1339 at 1000 shots (Example 12.26).

</details>

**Exercise 12.22.** An experimenter peeking after every shot up to 100
tests each look at level `0.01/100` (the Bonferroni correction). What is
the exact overall size, and why is it so far below 0.01?

<details><summary>Answer</summary>

With `z` the upper `10⁻⁴` point of the normal (3.719),
`repeated_test_size(100, z)` gives 0.0008. Bonferroni's
`Σ P(reject at n) ≤ 0.01` treats the looks as if their rejections never
overlapped, but consecutive `z` values are strongly correlated, so the
union is far smaller than the sum. Bonferroni is safe but wasteful; a
sequential test spends the error budget more efficiently.

</details>

## Further reading

- R. E. Kalman, *A new approach to linear filtering and prediction problems*, Journal of Basic Engineering, 1960.
- H. E. Rauch, F. Tung and C. T. Striebel, *Maximum likelihood estimates of linear dynamic systems*, AIAA Journal, 1965.
- Y. Bar-Shalom, X. R. Li and T. Kirubarajan, *Estimation with Applications to Tracking and Navigation*, Wiley, 2001.
- S. M. Kay, *Fundamentals of Statistical Signal Processing, Volume I: Estimation Theory*, Prentice Hall, 1993.
- A. Wald, *Sequential tests of statistical hypotheses*, Annals of Mathematical Statistics, 1945.
- A. Wald, *Sequential Analysis*, Wiley, 1947.
- A. Wald and J. Wolfowitz, *Optimum character of the sequential probability ratio test*, Annals of Mathematical Statistics, 1948.
- P. Armitage, C. K. McPherson and B. C. Rowe, *Repeated significance tests on accumulating data*, Journal of the Royal Statistical Society A, 1969.
- W. Feller, *An Introduction to Probability Theory and Its Applications*, Vol. I, 3rd ed., Wiley, 1968.
- R. Blume-Kohout, *Optimal, reliable estimation of quantum states*, New Journal of Physics, 2010.
