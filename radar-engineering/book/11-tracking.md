# Chapter 11 — Tracking

Every chapter so far has ended with a detection: a range cell, a Doppler bin and a beam position where the CFAR of [Chapter 9](09-cfar-clutter.md) declared "something is here". A detection is a snapshot. It says nothing about where the target was or will be, and some detections are false alarms. An air-traffic controller, or a car's emergency-braking system, wants a *track* instead: a labelled object with a position, a velocity and an honest statement of how well both are known, updated scan after scan. Turning detections into tracks is the last stage of the radar chain and the subject of this chapter.

A tracker does three jobs. It *filters*: each detection carries errors of a fraction of a resolution cell, and a motion model averages them down. It *associates*: when several detections arrive, it decides which belongs to which track. And it *manages* tracks: it starts new ones, confirms them, and deletes those whose targets have gone. The central tool for the first job is the Kalman filter (Kalman 1960). It blends a forecast from the motion model with each new measurement, in the proportions their uncertainties deserve, and carries a covariance matrix that says how good the result is. Association uses the same matrix to judge whether a detection is close enough to a track to belong to it.

After this chapter you will be able to write a constant-velocity motion model; run the Kalman filter by hand and with `radar.kalman_predict` and `radar.kalman_update`; derive its steady-state gain and show that it is an α–β filter fixed by one number, Kalata's tracking index `Λ`; test a filter's honesty; predict its lag behind a manoeuvre and tune it; and gate, associate, confirm and delete tracks. [Chapter 12](12-fmcw-sar.md) then turns from tracks to images.

The running example is the one of the course: one coordinate sampled every `T = 1 s`, a random acceleration of standard deviation `σ_w = 1 m/s²`, and position measurements with error `σ_v = 10 m`. The book's program `book/examples/ch11.py` prints and checks every number below, and the notebook `notebooks/ch11-tracking.ipynb` plots the gain converging, the Monte Carlo errors and a target flying through a turn.

## 11.1 From Detections to Tracks

Before any filtering, two things must be pinned down: what the radar delivers to the tracker (measured positions with known error statistics), and what the tracker assumes about how targets move (a motion model). This sub chapter sets up both.

### 11.1.1 What a Tracker Does

Between two looks the target moves, and the tracker must recognize it again.

#### Plots, Scans and Tracks

A *plot* (radar operators' word for a detection report) is what the signal processor hands the tracker: a range, an azimuth, perhaps an elevation and a Doppler velocity, and a time stamp. A *scan* is one sweep of the beam over its coverage. The time between two looks at the same target, the *revisit time* `T`, is the scan time of a rotating antenna or the revisit interval a phased array's scheduler allots to a track ([Chapter 10](10-phased-arrays.md)). A *track* is the tracker's running estimate of one target's state, with an identity number that persists from scan to scan.

The shouting-in-a-canyon picture of [§1.1.1](01-radar-equation.md#111-timing-an-echo) still applies, but now several people walk about in the canyon and you shout only every few seconds. Each echo says where *somebody* is. To follow each person you must remember where they were, guess where they have walked to, and match each echo to the right guess. If targets move a small fraction of a cell per scan, the old position is a good guess. If they move many cells, the guess must use the velocity, and the tracker needs a motion model.

**Example 11.1** (Scan geometry of a surveillance radar). Take an S-band airport surveillance radar whose antenna turns at 12 rpm, with a 1 µs uncoded pulse and a 1.4° azimuth beamwidth. The revisit time is `T = 60/12 = 5 s`. The range cell is `cτ/2` ([Chapter 1](01-radar-equation.md)), and the azimuth cell at range `R` is the arc `Rθ_B` with `θ_B` in radians. The program evaluates them at 60 km for an airliner at 250 m/s:

```text
--- Example 11.1: Scan geometry of a surveillance radar
antenna at 12 rpm: revisit time T = 5.0 s
range cell c tau/2 = 149.9 m (tau = 1 us)
azimuth cell at 60 km: R theta_B = 1466 m (theta_B = 1.4 deg)
a 250 m/s airliner moves 1250 m between looks = 8.3 range cells or 0.85 azimuth cells
```

The airliner moves more than eight range cells between looks if it flies radially. "Look where it was last time" fails: the tracker must extrapolate with a velocity that it has to estimate from the sequence of positions. The cells are also very unequal, 150 m in range against 1.5 km in cross-range.

#### Measurement Errors in Range and Angle

A plot's position is not exact. A radar estimates range from the peak of the matched-filter output ([Chapter 5](05-matched-filter.md)) and angle by monopulse ([§10.3.2](10-phased-arrays.md#1032-monopulse)), with errors that are a fraction of a cell and shrink as the SNR grows. Call the standard deviations `σ_r` (range, in metres) and `σ_θ` (azimuth, in radians). At range `R` the azimuth error moves the plot sideways by `Rσ_θ` metres. A milliradian at 60 km is 60 m, four times a 15 m range error, so the error region of a plot is a long thin ellipse lying across the line of sight.

Trackers usually work in Cartesian coordinates `(x, y)`, in which straight-line motion is linear. The measured `(R, θ)` must therefore be converted, and the error statistics with it. With `x = R cos θ` and `y = R sin θ` (azimuth `θ` measured from the `x` axis), a small error `(δR, δθ)` maps to

    [δx]   [cos θ   −R sin θ] [δR]
    [δy] = [sin θ    R cos θ] [δθ]  =  J [δR, δθ]ᵀ,

where `J` is the Jacobian of the conversion. If the range and angle errors are independent, the Cartesian covariance is

    R_xy = J diag(σ_r², σ_θ²) Jᵀ.

Geometrically `J` stretches the angle axis by `R` and then rotates through `θ`, so `R_xy` is `diag(σ_r², R²σ_θ²)` turned through `θ`: its eigenvalues are the range and cross-range variances. In the filter below this matrix is the measurement-noise covariance, which the literature also calls `R`; the clash with the range `R` is confined to this topic.

**Example 11.2** (From range and azimuth errors to an x–y covariance). Take `σ_r = 15 m`, `σ_θ = 1 mrad`, and a plot at 60 km and 30° azimuth. The program forms `R_xy`, finds its eigenvalues, and checks the linearization with 200,000 exact polar-to-Cartesian conversions of randomly perturbed plots:

```text
--- Example 11.2: From range and azimuth errors to an x-y covariance
sigma_r = 15 m, sigma_theta = 1 mrad, R = 60 km, azimuth 30 deg
R_xy = [[1068.75, -1461.42], [-1461.42, 2756.25]] m^2
principal std: 15.00 m (range), 60.00 m (cross-range); correlation -0.8515
Monte Carlo (200000 exact polar-to-Cartesian conversions): var x 1072.4, var y 2755.6, cov -1465.3 m^2
```

The entries follow by hand: `R_xx = σ_r² cos²θ + R²σ_θ² sin²θ = 225 × 0.75 + 3600 × 0.25 = 1068.75 m²`, and the off-diagonal entry is `(σ_r² − R²σ_θ²) cos θ sin θ = −1461.42 m²`. The `x` and `y` errors are strongly correlated (−0.85) although the range and angle errors are independent, because the ellipse lies diagonally in the `x–y` frame. The trace, 3825 m², is unchanged by the rotation, and the Monte Carlo agrees with the linearized covariance within its sampling error. With coarser angles at longer range the true error region bends into a "banana", and trackers then correct the converted measurements or filter in polar coordinates (Bar-Shalom et al. 2001).

A radar that also measures Doppler, `f_D = 2v_r/λ` with `v_r` positive for a closing target ([§8.1.1](08-doppler-processing.md#811-the-doppler-shift-of-a-moving-target)), adds a range-rate measurement `dR/dt = −v_r`. This chapter's filters use positions only.

#### Exercises

**Exercise 11.1.** A radar turns at 15 rpm. How far does a 300 m/s target move between looks?

<details><summary>Answer</summary>

The revisit time is `60/15 = 4 s`, so the target moves `300 × 4 = 1200 m`, eight range cells of a 1 µs pulse.

</details>

**Exercise 11.2.** With `σ_θ = 1 mrad` and `σ_r = 15 m`, at what range is the error region of a plot circular?

<details><summary>Answer</summary>

When `Rσ_θ = σ_r`, that is at `R = 15/10⁻³ m = 15 km`. Closer in, the range error dominates; farther out, the cross-range error does, and the ellipse grows in proportion to `R`.

</details>

**Exercise 11.3.** In Example 11.2, `R_xy` has large off-diagonal terms. For which azimuths, and for which ratio of `σ_r` to `Rσ_θ`, is it diagonal? Why does the tracker care?

<details><summary>Answer</summary>

The off-diagonal entry `(σ_r² − R²σ_θ²) cos θ sin θ` vanishes when `θ` is a multiple of 90°, so that the line of sight lies along an axis, or when `σ_r = Rσ_θ`, so that the ellipse is a circle. Otherwise the `x` and `y` errors are correlated, and a tracker that ignored the correlation (filtering `x` and `y` independently with diagonal `R`) would misjudge which detections are plausible. The gates of [§11.4](#114-association-and-track-management) depend on the full matrix.

</details>

### 11.1.2 The Constant-Velocity Model

The filter needs a forecast: given the state now, where will the target be at the next look? The simplest useful answer is "where straight-line motion at the current velocity takes it, give or take a random push".

#### State, Transition and Measurement

Take one Cartesian coordinate; a two-dimensional tracker runs one such filter per axis, or one with a four-component state. The *state* is the vector

    x = [position, velocity]ᵀ      (metres, metres per second).

If the velocity were constant, the state one revisit time `T` later would be

    x_{k+1} = F x_k,   F = [[1, T], [0, 1]]:

the new position is the old position plus `T` times the velocity, and the velocity is unchanged. `F` is the *state-transition matrix*. The radar measures the position only, so the measurement is

    z_k = H x_k + v_k,   H = [1, 0],

where `v_k` is the measurement error, zero-mean Gaussian with variance `R = σ_v²`. `H` is the *measurement matrix*: it picks the measured components out of the state.

Real targets are not exactly constant-velocity, and the model admits this with a random acceleration. In the *discrete white-noise acceleration* (DWNA) model the acceleration `w_k` is constant over each interval and independent from one interval to the next, with standard deviation `σ_w`. Over one interval, a constant acceleration `w` adds `wT²/2` to the position and `wT` to the velocity, so

    x_{k+1} = F x_k + Γ w_k,   Γ = [T²/2, T]ᵀ.

The covariance of the random term `Γw_k` is the *process-noise covariance*

    Q = σ_w² Γ Γᵀ = σ_w² [[T⁴/4, T³/2], [T³/2, T²]].

The course builds all four matrices with one call:

```python
def cv_model(period, accel_std, meas_std):
    t = float(period)
    f = np.array([[1.0, t], [0.0, 1.0]])
    g = np.array([[t * t / 2.0], [t]])
    return f, np.array([[1.0, 0.0]]), accel_std ** 2 * (g @ g.T), np.array([[meas_std ** 2]])
```

**Example 11.3** (The course's constant-velocity model). For the running example and for a 5 s revisit time:

```text
--- Example 11.3: The course's constant-velocity model
cv_model(T = 1 s, sigma_w = 1 m/s^2, sigma_v = 10 m):
  F = [[1.0, 1.0], [0.0, 1.0]],  H = [[1.0, 0.0]]
  Q = [[0.25, 0.5], [0.5, 1.0]] ,  R = [[100.0]]
cv_model(T = 5 s, ...): Q = [[156.25, 62.5], [62.5, 25.0]]
```

Two features matter later. `Q` grows steeply with `T`: its position entry goes as `T⁴`, so a radar that looks five times less often must allow 625 times more position wander per look. And `Q` is singular, the outer product of one vector with itself: a single scalar `w` pushes position and velocity in the fixed ratio `T/2 : 1`.

#### Discrete White-Noise Acceleration

What does `σ_w = 1 m/s²` mean for a target? Its velocity performs a random walk: after `k` intervals it has received `k` independent kicks of standard deviation `σ_wT`, so its standard deviation is `√k σ_wT`. The position, which integrates the velocity, wanders faster still. Write the position after `k` steps from rest as a sum of the kicks. The kick of interval `j` (counting `j = 0, …, k − 1`) contributes `T²/2` directly and `T` times its velocity change for each of the `k − 1 − j` later intervals:

    x_k = Σ_{j=0}^{k−1} [T²/2 + (k − 1 − j)T²] w_j = T² Σ_{m=0}^{k−1} (m + ½) w_{k−1−m}.

The kicks are independent, so the variances add:

    Var x_k = σ_w² T⁴ Σ_{m=0}^{k−1} (m + ½)² = σ_w² T⁴ (k³/3 − k/12).

The `k³` is the signature of a doubly integrated random walk.

**Example 11.4** (How far a randomly accelerating target wanders). The program simulates 20,000 targets for 50 steps with the DWNA model and compares the spread with the formulas:

```text
--- Example 11.4: How far a randomly accelerating target wanders
20000 seeded runs of 50 steps, T = 1 s, sigma_w = 1 m/s^2, starting from rest at 0:
  velocity std   7.07 m/s  (theory sqrt(k) sigma_w T = 7.07)
  position std  203.7 m    (theory sigma_w T^2 sqrt(k^3/3 - k/12) = 204.1)
```

In 50 s the target drifts about 200 m off the straight line, twenty measurement standard deviations: over long times the model is poor and the filter must keep listening to the measurements. Over one second the drift is only `σ_w T²/2 = 0.5 m`, far below the 10 m measurement error: over short times the model is the better source. The Kalman filter balances these two time scales, and the ratio `σ_wT²/σ_v` comparing them turns out to set its whole behaviour ([§11.3.1](#1131-from-kalman-gain-to-α-and-β)). A real aircraft does not jiggle randomly each second, though: it flies straight and then turns. The DWNA model states how much the tracker is prepared to be surprised, a point [§11.3.3](#1133-manoeuvres-where-tuning-bites) develops.

#### Exercises

**Exercise 11.4.** Derive `Q` for `T = 5 s` and `σ_w = 1 m/s²` by hand and compare with Example 11.3.

<details><summary>Answer</summary>

`Γ = [12.5, 5]ᵀ`, so `ΓΓᵀ = [[156.25, 62.5], [62.5, 25]]`, as the program prints.

</details>

**Exercise 11.5.** Show that `det Q = 0`. If the acceleration in the model were instead a continuous white noise, the covariance would be `q[[T³/3, T²/2], [T²/2, T]]`. Is that matrix singular?

<details><summary>Answer</summary>

`det Q = σ_w⁴(T⁴/4 · T² − T⁶/4) = 0`. The continuous-white-noise matrix has determinant `q²(T⁴/3 − T⁴/4) = q²T⁴/12 > 0`, so it is not singular: an acceleration that varies within the interval can change position and velocity in different ratios. Both models are in use; this course uses the discrete one, for which Kalata's closed form of [§11.3.1](#1131-from-kalman-gain-to-α-and-β) holds.

</details>

**Exercise 11.6.** How far does a target with `σ_w = 1 m/s²` wander in 10 s?

<details><summary>Answer</summary>

`σ_w T² √(k³/3 − k/12)` with `k = 10`: `√(333.33 − 0.83) = 18.23 m`.

</details>

## 11.2 The Kalman Filter

The Kalman filter repeatedly answers one question: given a forecast and a measurement, each with a known uncertainty, what is the best estimate, and how uncertain is it?

### 11.2.1 Blending a Forecast with a Measurement

A weather forecast says 20 °C give or take 2 °C; a thermometer then reads 21.5 °C give or take 1 °C. Neither is ignored, and the better one counts for more.

#### The Scalar Blend

Let a forecast `x_f` have error variance `σ_f²` and a measurement `z` of the same quantity have independent error variance `σ_m²`. Try an estimate that starts from the forecast and moves a fraction `K` of the way toward the measurement:

    x̂ = x_f + K (z − x_f) = (1 − K) x_f + K z.

The quantity `z − x_f` is the *innovation*: the part of the measurement the forecast did not predict. The error of `x̂` is `(1 − K)` times the forecast error plus `K` times the measurement error, and since these are independent its variance is

    σ² = (1 − K)² σ_f² + K² σ_m².

Setting `dσ²/dK = −2(1 − K)σ_f² + 2Kσ_m² = 0` gives the optimal *gain*

    K = σ_f² / (σ_f² + σ_m²),

and the minimum variance `σ² = σ_f² σ_m²/(σ_f² + σ_m²)`, or equivalently

    1/σ² = 1/σ_f² + 1/σ_m².

Read it three ways. As a gain, `K` runs from 0 (perfect forecast) to 1 (perfect measurement). As a weighted average, `x̂` weights `x_f` and `z` by their inverse variances, their *precisions*. As information, precisions add, so the blend beats either source. Mechanically, each source pulls the estimate toward itself with a spring whose stiffness is its precision, and the estimate rests where the forces balance. For Gaussian errors `x̂` is also the mean of the Bayesian posterior.

**Example 11.5** (Blending a forecast with a measurement). The forecast puts a target at 1000 m ± 20 m; the radar measures 1030 m ± 10 m. The course's `kalman_update` with a one-component state does the blend:

```text
--- Example 11.5: Blending a forecast with a measurement
forecast 1000 +- 20 m, measurement 1030 +- 10 m
gain K = 0.800, innovation 30 m, estimate 1024.0 m, std 8.944 m
```

`K = 400/(400 + 100) = 0.8`: the four times more precise measurement gets four fifths of the say. The estimate is `1000 + 0.8 × 30 = 1024 m`, with standard deviation `√80 = 8.944 m`, better than the measurement's 10 m.

#### Predict and Update in Matrix Form

For the state vector the same blend happens in two steps per measurement. The *predict* step carries the previous estimate `x̂` and its covariance `P` forward one interval through the model:

    x̂⁻ = F x̂,      P⁻ = F P Fᵀ + Q.

The minus sign marks a prediction. `FPFᵀ` propagates the old uncertainty (velocity uncertainty times `T` adds to the position's, and correlates the two), and `Q` adds the random acceleration's. The *update* step then blends in the measurement `z`:

    ν = z − H x̂⁻                 innovation,
    S = H P⁻ Hᵀ + R              innovation covariance,
    K = P⁻ Hᵀ S⁻¹                gain,
    x̂ = x̂⁻ + K ν,   P = (I − KH) P⁻.

For a position measurement `S` is the scalar `P⁻₁₁ + σ_v²`, the matrix version of `σ_f² + σ_m²`. The gain is a column of two numbers: the scalar blend's `K` for the position, and `P⁻₁₂/S` for the velocity. A position measurement improves the velocity only through the correlation of the predicted velocity and position errors.

The gain can be derived as in the scalar case. For any gain `K` the updated error is `(I − KH)` times the predicted error minus `K` times the measurement error, so its covariance is

    P = (I − KH) P⁻ (I − KH)ᵀ + K R Kᵀ.

Minimizing the trace of `P` (the sum of the error variances) over `K` gives `K = P⁻HᵀS⁻¹`, and substituting that gain collapses the expression to `P = (I − KH)P⁻`. The longer *Joseph form* holds for every gain, which [§11.2.3](#1123-is-the-filter-honest) uses. The course implements both steps in a few lines, accepting many runs at once as rows of `x`:

```python
def kalman_predict(x, p, f, q):
    return np.asarray(x) @ f.T, f @ p @ f.T + q

def kalman_update(x, p, z, h, r):
    nu = np.asarray(z) - np.asarray(x) @ h.T
    s = h @ p @ h.T + r
    k = linalg.solve(s, h @ p, assume_a="pos").T
    return x + nu @ k.T, (np.eye(len(p)) - k @ h) @ p, nu, s, k
```

The gain comes from solving `S Kᵀ = H P⁻` rather than forming `S⁻¹`, the factor-and-solve habit of the computational-physics book, §2.1.1.

**Example 11.6** (One predict–update cycle by hand). A track holds `x̂ = [1000 m, 50 m/s]` with `P = diag(100 m², 25 m²/s²)`. One second later the radar measures 1062 m. With the running model (`σ_w = 1`, `σ_v = 10`):

```text
--- Example 11.6: One predict-update cycle by hand
x = [1000 m, 50 m/s], P = diag(100, 25), z = 1062 m
predict: x- = [1050.0, 50.0], P- = [[125.25, 25.50], [25.50, 26.00]]
update:  nu = 12.0 m, S = 225.25 m^2, K = [0.55605, 0.11321 1/s]
         x = [1056.6726 m, 51.3585 m/s], P = [[55.6049, 11.3208], [11.3208, 23.1132]]
```

Every entry checks with a pocket calculator. `P⁻₁₁ = P₁₁ + 2TP₁₂ + T²P₂₂ + σ_w²T⁴/4 = 100 + 0 + 25 + 0.25 = 125.25`, the 25 being 5 m/s of velocity uncertainty carried over one second; `P⁻₁₂ = TP₂₂ + σ_w²T³/2 = 25.5`. The innovation is 12 m and `S = 225.25 m²`. The gain moves the position 6.67 m toward the measurement and raises the velocity by 1.36 m/s: the target was further on than predicted, so it is probably faster. Afterwards `P₁₁ = (1 − K₁)P⁻₁₁ = K₁σ_v² = 55.6 m²`: 7.5 m, better than the 10 m measurement and the 11.2 m prediction.

#### The Innovation and Its Covariance

If the model is right, the innovation is pure surprise: zero mean, variance `S`, and uncorrelated from step to step, since anything predictable would have been predicted. Such a sequence is *white*. The gates of [§11.4](#114-association-and-track-management) rely on this, and it is the best everyday diagnostic of a filter: if `ν/√S` has variance well above 1, or successive values are correlated, the model is wrong.

**Example 11.7** (The innovations of a correct and a wrong model). The program tracks one long simulated DWNA trajectory (`σ_w = 1 m/s²`) twice, once with the correct model and once with a filter that assumes a much smoother target, `σ_w = 0.1 m/s²`, and examines 19,800 steady-state normalized innovations:

```text
--- Example 11.7: The innovations of a correct and a wrong model
truth sigma_w = 1 m/s^2; 19800 steady-state innovations, normalized by sqrt(S):
  filter sigma_w = 1.0: variance 0.990, lag-1 correlation -0.007
  filter sigma_w = 0.1: variance 4.377, lag-1 correlation +0.769
```

The correct filter's normalized innovations have variance 0.99 and a lag-1 correlation of −0.007, both within sampling error of the ideal 1 and 0 (the standard error of a correlation from 19,800 samples is `1/√19800 = 0.007`). The over-smooth filter's innovations are four times too large in variance and strongly correlated: slow to follow the drifting target, it is surprised in the same direction step after step, the fingerprint of a filter that lags.

#### Exercises

**Exercise 11.7.** Show that the scalar blend `x̂` equals the inverse-variance weighted mean `(x_f/σ_f² + z/σ_m²)/(1/σ_f² + 1/σ_m²)`.

<details><summary>Answer</summary>

Multiply numerator and denominator of the weighted mean by `σ_f²σ_m²`: it becomes `(σ_m² x_f + σ_f² z)/(σ_f² + σ_m²) = (1 − K)x_f + Kz` with `K = σ_f²/(σ_f² + σ_m²)`. In Example 11.5, `(2.5 + 10.3)/0.0125 = 1024 m`.

</details>

**Exercise 11.8.** A forecast and a measurement both have a 10 m standard deviation. What are the gain and the standard deviation of the blend?

<details><summary>Answer</summary>

`K = 0.5`, an equal average, and `σ = 10/√2 = 7.071 m`. Averaging two equally good independent estimates reduces the error by `√2`, the familiar `1/√n` rule for `n = 2`.

</details>

**Exercise 11.9.** Show that the Joseph form `(I − KH)P⁻(I − KH)ᵀ + KRKᵀ` reduces to `(I − KH)P⁻` when `K = P⁻HᵀS⁻¹`. Why is the Joseph form preferred in long-running software even with the optimal gain?

<details><summary>Answer</summary>

Expand: `(I − KH)P⁻ − (I − KH)P⁻HᵀKᵀ + KRKᵀ`. The middle term is `P⁻HᵀKᵀ − K(HP⁻Hᵀ)Kᵀ`, and with `P⁻Hᵀ = KS` it becomes `KSKᵀ − KHP⁻HᵀKᵀ = KRKᵀ`, which cancels the last term. The Joseph form is a sum of two symmetric positive semi-definite matrices, so it stays symmetric and positive semi-definite under rounding far more reliably than `(I − KH)P⁻`, a difference that can drift toward an indefinite matrix after many steps in floating point.

</details>

### 11.2.2 Convergence to the Steady State

The covariance recursion `P → P⁻ → P` never touches the measurements: the covariances and gains could be computed before the radar is switched on. For a time-invariant model they settle to constants.

#### The Riccati Recursion

Combining the predict and update steps gives one recursion for the predicted covariance,

    P⁻_{k+1} = F [P⁻_k − P⁻_k Hᵀ (H P⁻_k Hᵀ + R)⁻¹ H P⁻_k] Fᵀ + Q,

a matrix *Riccati equation*. The bracket (the update) shrinks the covariance; the prediction grows it again. Like a leaky bucket under a tap, it settles where the two balance.

**Example 11.8** (The gain settles). A new track is started with a deliberately vague covariance, `P₀ = diag(10⁶ m², 10⁴ m²/s²)`: position uncertain by a kilometre and speed by 100 m/s. The program runs the recursion and prints the gains `α_k = K₁` and `β_k = TK₂` (the reason for this scaling of the second gain appears in [§11.3.1](#1131-from-kalman-gain-to-α-and-β)):

```text
--- Example 11.8: The gain settles
from P0 = diag(1e6, 1e4):  step   alpha_k    beta_k
                             1  0.999900  0.000000
                             2  0.990196  0.980418
                             3  0.830990  0.498360
                             5  0.602584  0.205312
                            10  0.389601  0.085437
                            20  0.360205  0.080083
                            51  0.360000  0.080000
P- reaches the Riccati solution to 1e-9 in 51 steps
```

At step 1 the filter takes the measurement almost entirely (`α₁ = 10⁶/(10⁶ + 100) = 0.9999`) and learns nothing about velocity (`β₁ = 0`): one position says nothing about speed. At step 2 it sets the velocity to nearly the two-point difference (`β₂ ≈ 0.98`). Then the gains fall as history accumulates, and after about 20 steps they sit at `α = 0.36`, `β = 0.08`; the covariance reaches the fixed point to 10⁻⁹ in 51 steps. A new track follows its first measurements closely and grows steadily more conservative, as one would design by hand.

#### The Steady State in Closed Form

At the fixed point the Riccati recursion becomes the *discrete algebraic Riccati equation* (DARE),

    P⁻ = F [P⁻ − P⁻Hᵀ(HP⁻Hᵀ + R)⁻¹HP⁻] Fᵀ + Q.

`radar.steady_state_kalman` solves it with SciPy's `solve_discrete_are`. For the constant-velocity model it can also be solved by hand, and every result of [§11.3](#113-the-αβ-filter-and-its-tuning) follows from that solution.

Write the steady gain as `K = [α, β/T]ᵀ` and the innovation variance as `S = P⁻₁₁ + σ_v²`. The gain formula `K = P⁻Hᵀ/S` gives

    P⁻₁₁ = αS,   P⁻₁₂ = βS/T,   σ_v² = (1 − α)S.

The update `P = (I − KH)P⁻` gives the updated entries `P₁₁ = (1 − α)αS`, `P₁₂ = (1 − α)βS/T` and `P₂₂ = P⁻₂₂ − β²S/T²`. The prediction `P⁻ = FPFᵀ + Q` gives three more equations, one per entry:

    P⁻₁₁ = P₁₁ + 2TP₁₂ + T²P₂₂ + σ_w²T⁴/4,
    P⁻₁₂ = P₁₂ + TP₂₂ + σ_w²T³/2,
    P⁻₂₂ = P₂₂ + σ_w²T².

The third, combined with `P₂₂ = P⁻₂₂ − β²S/T²`, gives at once `β²S = σ_w²T⁴`. The second gives `P₂₂ = αβS/T² − σ_w²T²/2`. Substituting both into the first and dividing by `S` leaves

    α² − 2β + αβ = −β²/4,   that is   (α + β/2)² = 2β.

Finally `σ_v² = (1 − α)S` and `S = σ_w²T⁴/β²` combine into

    β²/(1 − α) = σ_w²T⁴/σ_v².

These two relations fix `α` and `β`. The right side of the second is the square of a dimensionless number, the *tracking index* `Λ = σ_wT²/σ_v` of [§11.3.1](#1131-from-kalman-gain-to-α-and-β). The full steady covariance is then

    P = σ_v² [[α, β/T], [β/T, β(α − β/2)/((1 − α)T²)]],   S = σ_v²/(1 − α).

In particular the filtered position variance is `α σ_v²`: `α = 0.36` cuts the standard deviation to 60 % of the measurement's.

**Example 11.9** (The steady state in closed form). For the running example `Λ = 0.1`, and the program compares SciPy's DARE solution with the closed form:

```text
--- Example 11.9: The steady state in closed form
DARE (scipy):   P- = [[56.2500, 12.5000], [12.5000, 5.0000]]
                P  = [[36.0000, 8.0000], [8.0000, 4.0000]]
closed form:    P  = [[36.0000, 8.0000], [8.0000, 4.0000]]
S = 156.2500 m^2 = sigma_v^2/(1 - alpha) = 156.2500; (alpha + beta/2)^2 = 0.1600 = 2 beta
std: position 6.000 m, velocity 2.000 m/s, innovation 12.50 m
```

The filter knows the position to 6 m from 10 m measurements, and the never-measured velocity to 2 m/s. The prediction is good to `√56.25 = 7.5 m`, and the innovation's 12.5 m is that 7.5 m and the measurement's 10 m in quadrature: the yardstick for judging new detections in [§11.4](#114-association-and-track-management).

#### How Fast the Filter Forgets

The steady filter is a linear system whose memory is set by its poles. The estimation error `e = x − x̂` obeys

    e_{k+1} = (I − KH)F e_k + (noise terms),

so the deterministic part of the error is multiplied at each step by the *closed-loop matrix* `A = (I − KH)F = [[1 − α, (1 − α)T], [−β/T, 1 − β]]`. Its trace is `2 − α − β` and its determinant is `(1 − α)(1 − β) + β(1 − α) = 1 − α`, so its eigenvalues are the roots of

    z² − (2 − α − β) z + (1 − α) = 0.

Complex roots, as for all small `Λ`, have modulus `√(1 − α)`. A state error dies as `(√(1 − α))^k`, with a slight oscillation, and the covariance error, quadratic in it, as `(1 − α)^k`. The memory length is `−1/ln √(1 − α)` steps: large `α` forgets quickly, small `α` smooths over a long memory.

**Example 11.10** (How fast the filter forgets). For `α = 0.36`, `β = 0.08`:

```text
--- Example 11.10: How fast the filter forgets
closed-loop error matrix (I - KH)F: poles 0.7800 +- 0.1778j, |z| = 0.8000, angle 12.84 deg
z^2 - (2 - alpha - beta) z + (1 - alpha) = z^2 - 1.56 z + 0.64: roots 0.7800 +- 0.1778j
time constant -1/ln|z| = 4.48 steps
||P-_k - P-|| at steps 10, 24, 38, 52: 2.2e+00, 4.2e-03, 8.1e-06, 1.6e-08  (0.64^14 = 1.9e-03)
least-squares rate of ln ||P-_k - P-|| over steps 10-55: 0.6434 per step; |z|^2 = 1 - alpha = 0.64
the error oscillates with period 360/(2 x 12.84) = 14.0 steps
```

The poles have modulus exactly 0.8, and a state error falls by `e` in 4.5 scans. The covariance error of Example 11.8 shrinks by `0.64^14 = 1.9 × 10⁻³` every 14 steps, and a fit of its logarithm gives 0.643 per step. The 14-step rhythm is the oscillation: the covariance error contains the squares of the poles at ±12.84°, which turn 25.7° per step. Within a period the error falls unevenly, so only a fit over several periods measures the rate. This also explains the 51 steps of Example 11.8: from about 100 m² to 10⁻⁹ of 56 m² takes `ln(5.6 × 10⁻¹⁰)/ln 0.64 ≈ 48` steps, plus the first few that shed the vague start.

#### Exercises

**Exercise 11.10.** Show from the gain formula alone that in the steady state `P₁₁ = α σ_v²`. What position accuracy does the `Λ = 0.1` filter reach?

<details><summary>Answer</summary>

`α = P⁻₁₁/(P⁻₁₁ + σ_v²)`, and `P₁₁ = (1 − α)P⁻₁₁ = P⁻₁₁σ_v²/(P⁻₁₁ + σ_v²) = ασ_v²`. This gives `√0.36 × 10 m = 6.0 m`, as Example 11.9 prints. The result holds at every step, not only in the steady state: `P₁₁ = K₁σ_v²` whenever the measurement is a position.

</details>

**Exercise 11.11.** For `Λ = 1` the steady gains are `α = 0.75`, `β = 0.5` (Exercise 11.15). With `T = 1 s` and `σ_v = 10 m`, find `S`, the position standard deviation and the velocity standard deviation.

<details><summary>Answer</summary>

`S = σ_v²/(1 − α) = 400 m²` (20 m), `P₁₁ = 0.75 × 100 = 75 m²` (8.660 m), and `P₂₂ = 100 × 0.5 × (0.75 − 0.25)/0.25 = 100 m²/s²` (10.000 m/s). A filter that expects ten times more manoeuvre (`σ_w = 10 m/s²`) follows the measurements more closely and knows the velocity much less well.

</details>

**Exercise 11.12.** How many steps does the `Λ = 0.1` filter need for an error in its initial covariance to shrink by a factor 1000?

<details><summary>Answer</summary>

`0.64ⁿ = 10⁻³` gives `n = ln 10⁻³/ln 0.64 = 15.5` steps, about one oscillation period. A state-estimate error, which decays as `0.8ⁿ`, needs twice as many.

</details>

### 11.2.3 Is the Filter Honest?

The covariance `P` is a claim, "my position error is 6 m", computed without looking at a single measurement. It is true only if the model is true, and checking it is the most important test a tracker designer runs.

#### Monte Carlo Error Covariance

The direct test is a Monte Carlo experiment: simulate many targets, track each, and compare the spread of the errors with `P`. A variance from `n` Gaussian samples has relative standard error `√(2/n)`, so 4000 runs check it to `3√(2/4000) = 6.7 %` at three standard errors.

**Example 11.11** (Does the filter's P describe its errors?). The program runs the course's worked example: 4000 seeded trajectories from the DWNA model with `σ_w = 1 m/s²`, measured with `σ_v = 10 m`, tracked for 100 steps from `P₀ = diag(10⁶, 10⁴)`:

```text
--- Example 11.11: Does the filter's P describe its errors?
4000 seeded runs x 100 steps, error covariance at the last step:
  position var   36.653 m^2     (filter P: 36.000)
  velocity var   4.1958 m^2/s^2 (filter P: 4.0000)
  covariance     8.3975 m^2/s   (filter P: 8.0000)
  3 standard errors of a variance: 3 sqrt(2/4000) = 0.0671 (relative)
```

The empirical position variance is 1.8 % above the claimed 36 m², the velocity variance 4.9 % above the claimed 4 m²/s², and the cross-covariance 5 % above 8 m²/s. All three are inside three standard errors. The filter's claim and its performance agree.

#### NEES and Consistency

A single scalar, which also accounts for correlations, does better: the *normalized estimation error squared*

    ε = eᵀ P⁻¹ e,   e = x − x̂.

If the error `e` is Gaussian with covariance `P`, then `ε` is a sum of `n` squared independent standard normal variables (whiten `e` with `P^{−1/2}`), which is a chi-square variable with `n` degrees of freedom, mean `n` and variance `2n`. A filter whose mean NEES is 2 (for two state components) is *consistent*: its `P` describes its errors. Well above 2 it is *over-confident*; well below, over-cautious.

When the filter's model differs from the truth, its actual error covariance `C` can be computed exactly by running the Joseph form of [§11.2.1](#1121-blending-a-forecast-with-a-measurement) with the filter's gains but the true `Q`:

    C⁻ = F C Fᵀ + Q_true,   C = (I − KH) C⁻ (I − KH)ᵀ + K R Kᵀ,

and the expected NEES is then `tr(P⁻¹C)`. This gives an exact prediction to compare the Monte Carlo against.

**Example 11.12** (NEES of honest and dishonest filters). The program computes the mean NEES of the honest filter of Example 11.11, then repeats the experiment with two mistuned filters, one that assumes a ten times smoother target and one that assumes a ten times more agile one:

```text
--- Example 11.12: NEES of honest and dishonest filters
honest filter (sigma_w = 1, as the truth): mean NEES 2.0412, expected 2; 3 s.e. = 0.095
filter sigma_w =  0.1: mean NEES  98.427 (exact  99.249); claims position std  3.63 m, actual 17.80 m
filter sigma_w = 10.0: mean NEES   1.232 (exact   1.175); claims position std  8.66 m, actual  8.17 m
```

The honest filter's 2.041 lies within the band `3√(4/4000) = 0.095` of 2. The over-smooth filter claims 3.6 m while erring by 17.8 m, and its NEES is near 100: it will reject the true target's detections as implausible ([§11.4.1](#1141-gating)). The over-agile filter claims 8.7 m and achieves 8.2 m, worse than 6 m because it follows the noise, but nearly honest. Hence the practical rule: when in doubt, err toward too much process noise. The Monte Carlo agrees with the exact `tr(P⁻¹C)` in both cases.

#### Exercises

**Exercise 11.13.** How many Monte Carlo runs are needed to check a variance to 1 % at three standard errors?

<details><summary>Answer</summary>

`3√(2/n) = 0.01` gives `n = 2 × 300² = 180,000` runs. Accuracy grows only as `√n`; this is why the course's checks use 4000 runs and a 6.7 % band.

</details>

**Exercise 11.14.** An over-cautious filter has mean NEES below 2. Explain why this is less harmful than an over-confident one, and name one harm it still does.

<details><summary>Answer</summary>

Its `P` is larger than its real errors, so its gates are too wide rather than too narrow: the true detection is still accepted, but more false detections fall inside the gate too ([§11.4.1](#1141-gating)). Its gains are also larger than optimal, so it passes more measurement noise into the estimate (8.2 m instead of 6 m in Example 11.12). An over-confident filter, in contrast, rejects the true detections and loses the track.

</details>

## 11.3 The α–β Filter and Its Tuning

Radar engineers have long tracked with a fixed-gain recipe: predict with the current velocity, then correct the position by a fraction `α` of the residual and the velocity by `β/T` of it. This sub chapter shows that the steady-state Kalman filter is that recipe, finds the optimal `(α, β)` in closed form, and confronts the filter with a target that does not follow the model.

### 11.3.1 From Kalman Gain to α and β

Once the gain has converged, the matrices can be dropped and the filter written in two lines.

#### The Steady-State Filter as Fixed Gains

With the constant gain `K = [α, β/T]ᵀ`, the predict and update steps for position `x` and velocity `v` read

    x⁻ = x + T v,        r = z − x⁻,
    x ← x⁻ + α r,        v ← v + (β/T) r.

This is the *α–β filter*, also called the g–h filter. The factor `1/T` in the velocity correction makes `β` dimensionless: a residual of `r` metres, spread over one interval, suggests a velocity error of `r/T`, of which the filter accepts the fraction `β`. The course's implementation is the recipe line by line:

```python
for i, zi in enumerate(z):
    xp = x + period * v
    res = zi - xp
    x, v = xp + alpha * res, v + beta / period * res
    xs[i], vs[i] = x, v
```

It costs a handful of operations per measurement, which made it practical on the small computers of early track-while-scan radars. What is lost is the transient: the α–β filter uses the steady gains from the first measurement.

**Example 11.13** (The steady-state Kalman filter is an alpha-beta filter). The program feeds 200 simulated measurements to `alpha_beta_filter` with `α = 0.36`, `β = 0.08`, to a Kalman filter started at the steady covariance, and to a Kalman filter started from the vague `P₀`:

```text
--- Example 11.13: The steady-state Kalman filter is an alpha-beta filter
200 seeded measurements, alpha = 0.36, beta = 0.08:
  Kalman started at the steady P vs alpha_beta_filter: max |dx| = 5.8e-15 m
  Kalman started from P0 = diag(1e6, 1e4): |dx| at step 1: 3.7 m, step 20: 2.15e-02 m, step 60: 5.3e-07 m
```

Started at the steady covariance, the two agree to rounding error. Started vague, the Kalman filter differs at first and the difference then decays with the memory of [§11.2.2](#1122-convergence-to-the-steady-state), to 2 cm by step 20 and half a micrometre by step 60.

#### Kalata's Tracking Index

The DARE solution of [§11.2.2](#1122-convergence-to-the-steady-state) left two relations between the gains,

    (α + β/2)² = 2β,      β²/(1 − α) = Λ²,      Λ = σ_wT²/σ_v.

The tracking index `Λ` (Kalata 1984) is the ratio of two lengths: `σ_wT²`, how far the random acceleration moves the target in one interval, and `σ_v`, the measurement error. The optimal gains depend on the model only through this one dimensionless number.

Substitute `u = √(1 − α)`, the modulus of the closed-loop poles. The first relation, `β²/4 + (α − 2)β + α² = 0`, gives `β = 2(2 − α) − 4√(1 − α)` (the root small for small `α`), that is

    β = 2(1 − u)².

The second relation says `β = Λu`. Equating the two gives a quadratic for `u`,

    2u² − (4 + Λ)u + 2 = 0,   u = [(4 + Λ) − √(Λ² + 8Λ)]/4,

where the smaller root keeps `α` between 0 and 1. Then `α = 1 − u²` and `β = Λu`. Expanding `1 − u²` recovers Kalata's form,

    α = (−Λ² − 8Λ + (Λ + 4)√(Λ² + 8Λ))/8,   β = (Λ² + 4Λ − Λ√(Λ² + 8Λ))/4,

which is what `radar.kalata_gains` evaluates.

**Example 11.14** (Kalata's closed form). For `Λ = 0.1`, `√(0.01 + 0.8) = 0.9`, so `u = (4.1 − 0.9)/4 = 0.8`, `α = 0.36`, `β = 0.08`. For `Λ = 1`, `√9 = 3`, `u = 0.5`, `α = 0.75`, `β = 0.5`. The program compares Kalata's formulas with SciPy's DARE solution:

```text
--- Example 11.14: Kalata's closed form
Lambda = 0.1: Riccati alpha = 0.360000, beta = 0.080000;  Kalata 0.360000, 0.080000;  u = sqrt(1 - alpha) = 0.8000
Lambda = 1.0: Riccati alpha = 0.750000, beta = 0.500000;  Kalata 0.750000, 0.500000;  u = sqrt(1 - alpha) = 0.5000
```

The agreement is to 10⁻¹⁰; `Λ² + 8Λ` is a perfect square for both indices, hence the round numbers.

#### Same Index, Different Radars

Because only `Λ` matters, filters for radars that look nothing alike can be identical. Positions then scale with `σ_v` and velocities with `σ_v/T`: from the closed form of [§11.2.2](#1122-convergence-to-the-steady-state), the position standard deviation is `√α σ_v` and the velocity standard deviation is `√(β(α − β/2)/(1 − α)) σ_v/T`, which for `Λ = 0.1` is `0.2 σ_v/T`.

**Example 11.15** (Same index, different radars). An S-band airport surveillance radar revisits every 4 s with 80 m position errors and tracks aircraft with `σ_w = 0.5 m/s²`. A 77 GHz automotive radar updates every 50 ms with 10 cm errors and tracks cars with `σ_w = 4 m/s²`. Both have `Λ = 0.1`:

```text
--- Example 11.15: Same index, different radars
S-band airport radar     T =  4.00 s, sigma_w = 0.5 m/s^2, sigma_v =  80.0 m: Lambda = 0.10
                         alpha = 0.3600, beta = 0.0800, position std 48 m, velocity std 4 m/s
77 GHz automotive radar  T =  0.05 s, sigma_w = 4.0 m/s^2, sigma_v =   0.1 m: Lambda = 0.10
                         alpha = 0.3600, beta = 0.0800, position std 0.06 m, velocity std 0.4 m/s
```

Same gains, same memory of 4.5 updates: one filter knows an airliner to 48 m and 4 m/s, the other a car to 6 cm and 0.4 m/s. The tracking index plays the part of the Reynolds number in fluid flow: same number, same behaviour, whatever the size.

#### Exercises

**Exercise 11.15.** Find `α` and `β` for `Λ = 1` from Kalata's formulas.

<details><summary>Answer</summary>

`√(1 + 8) = 3`, so `α = (−1 − 8 + 5 × 3)/8 = 0.75` and `β = (1 + 4 − 3)/4 = 0.5`.

</details>

**Exercise 11.16.** Find the limits of `α` and `β` as `Λ → 0` and `Λ → ∞`, and interpret them.

<details><summary>Answer</summary>

For small `Λ`, `β = 2(1 − u)² = Λu ≈ Λ` gives `1 − u ≈ √(Λ/2)` and `α = 1 − u² ≈ 2(1 − u) = √(2Λ)`, with `β ≈ Λ`. At `Λ = 10⁻⁴` the program finds `α = 0.01404` against `√(2Λ) = 0.01414` and `β = 9.93 × 10⁻⁵`. The filter averages over a very long memory. For large `Λ`, `u ≈ 2/Λ → 0`, so `α → 1` and `β = Λu → 2`: at `Λ = 10⁴`, `α = 1.000000` and `β = 1.9992`. The filter takes each measurement as the position, and its velocity update tends to `v_k = 2(z_k − z_{k−1})/T − v_{k−1}`, with a pole at −1 on the edge of the stability triangle of [§11.3.2](#1132-gain-rules-and-filter-dynamics): with no faith in the model, the velocity estimate rings.

</details>

**Exercise 11.17.** The automotive radar of Example 11.15 halves its frame time to 25 ms. Find `Λ`, the gains and the position accuracy per update.

<details><summary>Answer</summary>

`Λ = 4 × 0.025²/0.1 = 0.025`, which gives `α = 0.2003`, `β = 0.02236`, and a position standard deviation of `√0.2003 × 10 cm = 4.48 cm`, down from 6 cm. Since `Λ ∝ T²`, looking more often lets the model predict better between looks, and the filter averages more measurements.

</details>

### 11.3.2 Gain Rules and Filter Dynamics

Kalata's pair is optimal for the DWNA model. Other rules exist, and any pair can be analysed as a fixed linear filter.

#### The Benedict–Bordner Relation

Benedict and Bordner (1962) chose the α–β pair that minimizes a weighted sum of the noise variance and the transient error after a step in velocity, and obtained

    β = α²/(2 − α).

`radar.benedict_bordner_beta` evaluates it. Compare it with the Kalman relation `β = 2(2 − α) − 4√(1 − α)` by expanding both in powers of `α`. With `√(1 − α) = 1 − α/2 − α²/8 − α³/16 − 5α⁴/128 − …`, the Kalman relation becomes `α²/2 + α³/4 + 5α⁴/32 + …`. The geometric series gives `α²/(2 − α) = α²/2 + α³/4 + α⁴/8 + …`. The two agree through `α³`, and differ by `(5/32 − 4/32)α⁴ = α⁴/32` at small `α`.

**Example 11.16** (Benedict–Bordner against Kalman). The program tabulates both rules:

```text
--- Example 11.16: Benedict-Bordner against Kalman
 alpha    beta Kalman     beta B-B     difference   alpha^4/32
 0.02   2.020254e-04  2.020202e-04  5.1533e-09  5.0000e-09
 0.10   5.266808e-03  5.263158e-03  3.6499e-06  3.1250e-06
 0.36   8.000000e-02  7.902439e-02  9.7561e-04  5.2488e-04
 0.75   5.000000e-01  4.500000e-01  5.0000e-02  9.8877e-03
```

At `α = 0.02` the difference is `α⁴/32` to 3 %; at larger `α` higher orders take over. At `α = 0.36` Benedict–Bordner gives 0.079024 against Kalman's 0.08, 1.2 % lower. For the small gains of surveillance trackers the rules are interchangeable; they part company only for agile filters.

#### Poles and the Stability Triangle

The closed-loop polynomial of [§11.2.2](#1122-convergence-to-the-steady-state) is `z² + a₁z + a₂` with `a₁ = −(2 − α − β)` and `a₂ = 1 − α`. The python-audio course, Chapter 7, gives the stability conditions of such a second-order recursion, the Jury conditions: `|a₂| < 1` and `|a₁| < 1 + a₂`. Here they read `0 < α < 2` and `0 < β < 4 − 2α`, a triangle in the `(α, β)` plane. An α–β filter is a two-pole recursive (IIR) filter.

**Example 11.17** (Poles and the stability triangle). The program finds the poles of five pairs:

```text
--- Example 11.17: Poles and the stability triangle
 alpha  beta   poles of z^2 - (2 - alpha - beta) z + (1 - alpha)   max |z|  inside triangle?
 0.36  0.08   +0.7800-0.1778j, +0.7800+0.1778j                    0.8000   yes
 0.75  0.50   +0.3750-0.3307j, +0.3750+0.3307j                    0.5000   yes
 1.00  1.00   +0.0000+0.0000j, +0.0000+0.0000j                    0.0000   yes
 1.50  0.90   -0.9348+0.0000j, +0.5348+0.0000j                    0.9348   yes
 1.00  2.50   -1.5000+0.0000j, +0.0000+0.0000j                    1.5000   no
```

The Kalman pairs have complex poles of modulus `u = √(1 − α)`. `α = β = 1` puts both poles at the origin: a *deadbeat* filter, two-point differencing, that forgets everything after two steps. `(1.5, 0.9)` is stable but has a pole at −0.93, so its error flips sign every step and decays slowly. `(1, 2.5)` lies outside the triangle and diverges. Kalman pairs always lie inside, with complex poles for `Λ < 8` (Exercise 11.19).

#### How Much Noise Gets Through

The steady variance `ασ_v²` has two independent sources, leaked measurement noise and unpredicted manoeuvres. Their variances add, and each solves a discrete Lyapunov equation `C = ACAᵀ + B`, with `B = KRKᵀ` for the noise and `B = (I − KH)Q(I − KH)ᵀ` for the manoeuvres. The noise part divided by `σ_v²` is the filter's *variance reduction ratio* (VRR), which has the closed form

    VRR_x = (2α² + 2β − 3αβ)/(α(4 − 2α − β)),   VRR_v = 2β²/(T²α(4 − 2α − β)).

It applies to any α–β pair.

**Example 11.18** (How much measurement noise gets through). The program solves both Lyapunov equations with SciPy for the running example:

```text
--- Example 11.18: How much measurement noise gets through
alpha = 0.36, beta = 0.08: filtered-position variance 36 m^2 splits into
  measurement noise: 28.8889 m^2 (std 5.375 m), VRR = 0.28889; closed form 0.28889
  random manoeuvres: 7.1111 m^2
filtered-velocity variance 4 m^2/s^2: noise 1.1111, manoeuvres 2.8889; closed form noise 1.1111
```

Of the 36 m², 28.9 m² is measurement noise and 7.1 m² the cost of unknown accelerations; for the velocity, manoeuvres dominate. The parts add to `P` exactly. On a target that truly flies straight only the noise part remains, 5.4 m instead of 6 m, which Example 11.21 uses.

#### Exercises

**Exercise 11.18.** Verify that Benedict–Bordner and the Kalman relation agree through third order in `α`, and that at `α = 0.02` their difference is close to `α⁴/32 = 5 × 10⁻⁹`.

<details><summary>Answer</summary>

The expansions above give `α²/2 + α³/4` for both, and difference `α⁴/32`. The table of Example 11.16 shows `5.15 × 10⁻⁹` against `5.0 × 10⁻⁹`; the remaining 3 % is the `α⁵` term.

</details>

**Exercise 11.19.** Show that the poles of a Kalman α–β filter are complex exactly when `Λ < 8`.

<details><summary>Answer</summary>

With `α = 1 − u²` and `β = 2(1 − u)²`, the polynomial's middle coefficient is `2 − α − β = 4u − 1 − u²`, and the roots are complex when `(4u − 1 − u²)² < 4u²`. For `0 < u < 1` the condition `4u − 1 − u² < 2u` is `(1 − u)² > 0`, always true, and `4u − 1 − u² > −2u` is `u² − 6u + 1 < 0`, true for `u > 3 − 2√2 = 0.1716`. At `u = 3 − 2√2`, `(1 − u)² = 4u`, so `Λ = β/u = 2(1 − u)²/u = 8`: a double real pole. Larger `Λ` gives smaller `u` and real poles.

</details>

**Exercise 11.20.** Compute the position VRR of the `Λ = 1` filter (`α = 0.75`, `β = 0.5`).

<details><summary>Answer</summary>

`(2 × 0.5625 + 1 − 1.125)/(0.75 × 2) = 1/1.5 = 0.6667`: two thirds of the measurement variance passes through, a noise standard deviation of `0.816σ_v`, against `0.537σ_v` for `Λ = 0.1`.

</details>

### 11.3.3 Manoeuvres: Where Tuning Bites

Real targets fly straight and then turn at a steady rate. Against such a sustained acceleration the process noise `Q` turns out to be not a property of the target but a statement of how much the model is allowed to be wrong.

#### Lag Behind a Constant Acceleration

Feed an α–β filter noiseless measurements of a target with constant acceleration `a`. The filter's velocity estimate must grow by `aT` per step to keep up, and the only way it grows is through the correction `(β/T)r`. In the steady state therefore `(β/T)r = aT`, and the residual settles at

    r = aT²/β.

The filtered position keeps the fraction `1 − α` of the residual, so it lags the target by

    b = (1 − α) r = aT²(1 − α)/β = aT² β/Λ²,

the last form by `Λ² = β²/(1 − α)`. The lag is constant, not growing: the α–β filter is a "type 2" loop that tracks a ramp in position (constant velocity) without error and a parabola (constant acceleration) with a constant error. The velocity also lags, by `aT(α/β − 1/2)` (Exercise 11.22). `radar.alpha_beta_lag` returns `b`.

**Example 11.19** (Lag behind a constant acceleration). A 5 m/s² manoeuvre, half a g, is tracked by the running filter and by one tuned ten times smoother (`σ_w = 0.1 m/s²`, `Λ = 0.01`):

```text
--- Example 11.19: Lag behind a constant acceleration
target accelerating at 5.0 m/s^2, noiseless measurements, steady alpha-beta filter:
  Lambda = 0.10: alpha = 0.3600, beta = 0.08000, residual   62.50 m, lag   40.00 m, velocity lag  20.00 m/s
  Lambda = 0.01: alpha = 0.1319, beta = 0.00932, residual  536.63 m, lag  465.87 m, velocity lag  68.25 m/s
```

The simulation matches `aT²/β` and `aT²(1 − α)/β` exactly. The running filter trails by 40 m, four measurement standard deviations; the smooth filter, better on noise (3.2 m against 5.4 m, Example 11.22), trails by 466 m. The smoothness that averages noise is the inertia that refuses to turn.

#### The Normalized Residual Is a/σ_w

How surprised is the filter by the manoeuvre? Divide the steady residual by the innovation standard deviation `√S = σ_v/u` and use `β = Λu`:

    r/√S = (aT²/(Λu)) · (u/σ_v) = aT²/(Λσ_v) = a/σ_w.

A constant acceleration produces a normalized innovation of exactly `a/σ_w`, whatever `T` and `σ_v`: the process noise is the filter's built-in expectation of acceleration.

**Example 11.20** (The normalized residual is a/σ_w). The program checks the result for four very different radars:

```text
--- Example 11.20: The normalized residual is a/sigma_w
a = 5 m/s^2; steady residual r over the innovation std sqrt(S):
  T = 1 s,    sigma_v = 10 m , sigma_w = 1.0: Lambda = 0.1000, r =    62.500 m, sqrt(S) =  12.500 m, r/sqrt(S) =  5.000
  T = 1 s,    sigma_v = 10 m , sigma_w = 0.1: Lambda = 0.0100, r =   536.627 m, sqrt(S) =  10.733 m, r/sqrt(S) = 50.000
  T = 0.05 s, sigma_v = 0.1 m, sigma_w = 1.0: Lambda = 0.0250, r =     0.559 m, sqrt(S) =   0.112 m, r/sqrt(S) =  5.000
  T = 4 s,    sigma_v = 80 m , sigma_w = 2.5: Lambda = 0.5000, r =   262.462 m, sqrt(S) = 131.231 m, r/sqrt(S) =  2.000
1-D 99 % gate: |nu| <= 2.5758 sqrt(S), so the true echo stays inside only if sigma_w >= a/2.5758 = 1.941 m/s^2
```

The residuals range from 56 cm to 537 m, but the ratio is always `a/σ_w`. The running filter sees the half-g manoeuvre as a 5σ surprise: its gate, `2.576 × 12.5 ≈ 32 m` wide on each side, excludes the real echo 62 m away. A tracker that trusts its gate loses the target in every turn harder than about `2.58σ_w`.

#### A Turn in Two Dimensions

A real manoeuvre is a turn: the acceleration has constant magnitude and rotates with the velocity. Each axis is filtered with its own constant-velocity model, and the innovation of the two axes together is tested against the two-dimensional gate.

**Example 11.21** (A two-dimensional turn). The notebook's scenario: a target at 200 m/s turns at 5 m/s² for 40 s, measured every second with 10 m errors on each axis, and tracked by the `σ_w = 1` and `σ_w = 0.1` filters started from two-point differencing:

```text
--- Example 11.21: A two-dimensional turn
200 m/s target, 5 m/s^2 turn from t = 50 s to 90 s, sigma_v = 10 m per axis, one seeded run
 sigma_w  Lambda   mean error: before    in turn   last 30 s   gate exits (of 158)  max d^2
   1.0    0.10               6.2       40.2         6.3                   38       54.9
   0.1    0.01               4.2      370.5        14.6                   70     2817.2
straight-line flight, noise only: expected mean error sqrt(pi/2) sqrt(VRR) sigma_v = 6.74 m (sigma_w = 1), 3.99 m (sigma_w = 0.1)
```

Before the turn only noise matters, and the mean error is the Rayleigh mean `σ√(π/2)` with `σ = √VRR σ_v` ([§11.3.2](#1132-gain-rules-and-filter-dynamics)): 6.7 m and 4.0 m expected, 6.2 m and 4.2 m measured over 40 correlated steps. The smooth filter wins. In the turn the running filter's 40.2 m is the lag of Example 11.19, pointing to the inside of the turn; the smooth filter falls 370 m behind and is still catching up 30 s after the turn. Both filters' innovations leave the 99 % gate (`d² > 9.21`): the running filter's `d²` peaks at 54.9, near the steady `(a/σ_w)² = 25` plus noise, the smooth filter's at 300 times the threshold. A real tracker would drop both tracks, or capture a false detection.

#### Choosing the Process Noise

Small `σ_w` averages noise and lags manoeuvres; large `σ_w` follows manoeuvres and passes noise. For a target known to pull a steady `a`, minimize the root-mean-square error `√(VRR σ_v² + b²)` over `Λ`.

**Example 11.22** (Choosing the process noise for a known manoeuvre). For `a = 5 m/s²`, `T = 1 s`, `σ_v = 10 m`:

```text
--- Example 11.22: Choosing the process noise for a known manoeuvre
 Lambda   alpha    beta    noise std   lag (5 m/s^2)   rms
  0.01   0.1319  0.00932     3.18 m      465.87 m     465.88 m
  0.03   0.2171  0.02654     4.11 m      147.47 m     147.52 m
  0.10   0.3600  0.08000     5.37 m       40.00 m      40.36 m
  0.30   0.5369  0.20415     6.70 m       11.34 m      13.17 m
  1.00   0.7500  0.50000     8.16 m        2.50 m       8.54 m
  3.00   0.9015  0.94158     9.22 m        0.52 m       9.23 m
best Lambda = 0.959 (alpha = 0.743, beta = 0.486): noise std 8.12 m, lag 2.64 m, rms 8.54 m; sigma_w = 9.59 m/s^2
```

The lag falls steeply with `Λ` while the noise grows slowly; the optimum is `Λ = 0.96`, `σ_w = 9.6 m/s²`, about twice the actual acceleration. But that filter is noisy on straight legs (8.1 m against 5.4 m): no single constant-velocity filter is good at both. Interacting multiple-model (IMM) filters escape the trade (Blom and Bar-Shalom 1988; Bar-Shalom et al. 2001) by running a quiet and a manoeuvring filter side by side, weighting each by how well its innovations fit. A simpler remedy is manoeuvre detection: raise `Q` when the normalized innovations stay large.

#### Exercises

**Exercise 11.21.** What process noise keeps the lag behind a 5 m/s² target within 20 m (`T = 1 s`, `σ_v = 10 m`)?

<details><summary>Answer</summary>

Solve `aT²β(Λ)/Λ² = 20 m` numerically (the lag decreases monotonically with `Λ`). This gives `Λ = 0.1847` (`α = 0.4542`, `β = 0.1365`), so `σ_w = Λσ_v/T² ≥ 1.847 m/s²`.

</details>

**Exercise 11.22.** Derive the steady velocity lag `aT(α/β − 1/2)` and evaluate it for `Λ = 0.1`.

<details><summary>Answer</summary>

Let the position and velocity errors be the constants `b` and `e_v`. The residual is the true position at the next step minus the prediction: `r = b + Te_v + aT²/2`. With `b = (1 − α)r`, `Te_v = αr − aT²/2`, and `r = aT²/β` gives `e_v = aT(α/β − 1/2)`. For `α/β = 4.5`, `e_v = 5 × 4 = 20 m/s`, as Example 11.19 prints.

</details>

**Exercise 11.23.** A fighter can pull 3 g (`g = 9.80665 m/s²`). What `σ_w` keeps its echo inside a 1-D 99 % gate in a sustained turn?

<details><summary>Answer</summary>

`a = 29.42 m/s²`, and `a/σ_w ≤ 2.576` gives `σ_w ≥ 11.42 m/s²`. Such a filter is very noisy on straight legs, which is why trackers for agile targets use IMM or manoeuvre detection rather than one large `Q`.

</details>

## 11.4 Association and Track Management

With several targets, false alarms and missed detections, the tracker must decide which detection updates which track, and when a track is born or dies. The innovation covariance `S` is the tool for all of it.

### 11.4.1 Gating

A gate is a region around a track's predicted measurement; detections outside it are ignored by that track.

#### The Chi-Square Gate

For a correct model the innovation is Gaussian with covariance `S`, so the squared *Mahalanobis distance*

    d² = νᵀ S⁻¹ ν

is chi-square with `m` degrees of freedom, `m` being the measurement dimension (the same whitening argument as the NEES of [§11.2.3](#1123-is-the-filter-honest)). A gate `d² ≤ γ` keeps the true detection with probability `P_G = F_χ²(γ; m)`. In two dimensions the chi-square distribution function is `1 − e^{−γ/2}`, so a 99 % gate is `γ = −2 ln 0.01 = 9.21`. `d²` measures distance in units of the expected scatter along each direction, so the gate is an ellipse shaped like `S`. `radar.chi2_gate` returns `γ` and `radar.mahalanobis2` computes `d²`.

**Example 11.23** (The 99 % chi-square gate). The program prints the gates for one to three dimensions and tests the two-dimensional one on the Monte Carlo of Example 11.11: summing the squared normalized innovations of two different steps of a run, which are independent because the innovations are white, gives chi-square(2) samples.

```text
--- Example 11.23: The 99 % chi-square gate
  1 dof: gamma = chi2_gate(0.99, 1) = 6.6349
  2 dof: gamma = chi2_gate(0.99, 2) = 9.2103
  3 dof: gamma = chi2_gate(0.99, 3) = 11.3449
Monte Carlo: sums of two squared normalized innovations inside 9.2103: 0.99002 (100000 samples, 3 s.e. = 0.00094)
```

The one-dimensional gate is `2.5758²`, the familiar ±2.58σ; each added dimension enlarges `γ`. The innovations fall inside 99.002 % of the time, because the filter is consistent; Example 11.20 showed a mistuned filter's leaving it.

#### Gate Size and False Detections

The gate ellipse has semi-axes `√(γλ_i)`, where `λ_i` are the eigenvalues of `S`, so its area is

    V = π γ √(det S).

If false detections are scattered at a density `ρ` per unit area, the expected number inside the gate is `ρV`, and their count is Poisson. This is where CFAR ([Chapter 9](09-cfar-clutter.md)) and tracking meet: the false-alarm probability per cell sets `ρ`, and the gate sets how many of those alarms compete with the true echo.

**Example 11.24** (Gate area and false detections). For `S = diag(100, 4) m²`:

```text
--- Example 11.24: Gate area and false detections
S = diag(100, 4) m^2, gamma = 9.2103: gate area pi gamma sqrt(det S) = 578.7 m^2 (Monte Carlo 578.7)
false-detection density 1e-4 per m^2: mean 0.0579 in the gate, P(at least one) = 0.0562
99.9 % gate: gamma = 13.8155, area x 1.500
```

There is a 5.6 % chance of a competitor per scan. A 99.9 % gate multiplies the area, and the false detections, by `ln 1000/ln 100 = 1.5` to cut the chance of losing the true echo from 1 % to 0.1 %.

#### Exercises

**Exercise 11.24.** Find the 99.9 % gate in two dimensions and the factor by which its area exceeds the 99 % gate's.

<details><summary>Answer</summary>

`γ = −2 ln 0.001 = 13.82`, and the area ratio is `13.82/9.21 = 1.50`.

</details>

**Exercise 11.25.** A designer gates each axis separately at ±2.576σ. What fraction of true detections passes?

<details><summary>Answer</summary>

For independent components `0.99² = 0.9801`: the box loses twice as many true detections as the 99 % ellipse, and with correlated components (Example 11.2) it also admits corners where no true detection is likely.

</details>

### 11.4.2 Associating Detections with Tracks

Several detections may fall in one gate, and one detection in several gates.

#### Nearest Neighbour in Mahalanobis Distance

The simplest rule, *nearest neighbour*, updates the track with the detection of smallest `d²` inside its gate. "Nearest" must be measured in `d²`, not in metres: what matters is how surprising a detection is, not how far away.

**Example 11.25** (Nearest neighbour in Mahalanobis distance). The innovation covariance is `diag(100, 4) m²`, ten metres of scatter along one axis and two along the other. Two detections lie 12 m along the first axis and 5 m along the second:

```text
--- Example 11.25: Nearest neighbour in Mahalanobis distance
S = diag(100, 4) m^2; candidates (12, 0) m and (0, 5) m
  Euclidean distance: 12 m and 5 m
  d^2 = nu^T S^-1 nu: 1.44 and 6.25 -> nearest_neighbour picks #0
  candidates (40, 0) and (0, 7): d^2 = 16.00 and 12.25, both outside the gate -> -1
```

The detection 12 m away is 1.2σ off along the loose axis, the one 5 m away 2.5σ off along the tight one, so `nearest_neighbour` correctly picks the farther. With both outside the gate it returns −1, a miss.

#### Global Nearest Neighbour

When tracks compete for detections, letting each track take its nearest in turn (*greedy* association) depends on the order and can be poor. *Global nearest neighbour* (GNN) chooses the one-to-one assignment that minimizes the total `d²`. This is the linear assignment problem, solved exactly in polynomial time by the Hungarian method (Kuhn 1955); SciPy's `linear_sum_assignment` solves it.

**Example 11.26** (Greedy against global nearest neighbour). Two tracks predicted at 0 and 10 m, two detections at 6 m and −9 m, and `S = 100 I m²`:

```text
--- Example 11.26: Greedy against global nearest neighbour
tracks A at (0, 0), B at (10, 0); detections 1 at (6, 0), 2 at (-9, 0); S = 100 I m^2
  d^2 table: A: 0.36, 0.81;  B: 0.16, 3.61
  greedy, A first: A-1, B-2, total d^2 = 3.97
  greedy, B first: B-1, A-2, total d^2 = 0.97
  global nearest neighbour (linear_sum_assignment): A-2, B-1, total d^2 = 0.97
```

Both tracks prefer detection 1, so greedy association depends on who is served first. GNN finds the better pairing whatever the order, as a brute-force search confirms.

Hard decisions are fragile in dense clutter. *Probabilistic data association* (Bar-Shalom and Tse 1975) updates the track with all detections in the gate, weighted by their likelihood of being the true one, and inflates `P` for the doubt. *Multiple-hypothesis tracking* (Reid 1979) carries several association histories forward until later scans resolve them.

#### Exercises

**Exercise 11.26.** For `S = diag(100, 4) m²`, at what distance along each axis does a detection reach the 99 % gate boundary?

<details><summary>Answer</summary>

`d² = x²/100 = 9.21` at `x = 30.35 m`, and `y²/4 = 9.21` at `y = 6.07 m`. The gate is five times longer than it is wide.

</details>

**Exercise 11.27.** Why does nearest-neighbour association get worse, not just noisier, as the false-detection density grows?

<details><summary>Answer</summary>

Each wrong assignment pulls the estimate toward the false detection and centres the next gate there, so errors compound and the track wanders off with the clutter. PDA and MHT avoid this; keeping `ρV` small with an honest, tight `S` (Example 11.24) is the first defence.

</details>

### 11.4.3 Starting and Ending Tracks

A detection that matches no track may be a new target or a false alarm; a track without detections may have a faded target or a vanished one. Both are decided by counting.

#### M-of-N Confirmation

A detection outside every gate starts a *tentative* track. It is *confirmed* if `M` of the next `N` scans put a detection in its gate. If each scan detects with probability `p` independently (for a real target, the `P_d` of [§4.3.2](04-noise-detection.md#432-the-threshold-and-the-marcum-q-function), after the dwell's integration), the number of hits is binomial and the confirmation probability is

    P_confirm = Σ_{j=M}^{N} C(N, j) pʲ (1 − p)^{N−j},

which `radar.m_of_n_probability` evaluates. For 2-of-3, `P = 3p²(1 − p) + p³`. The same formula with `p` equal to the probability of a false detection in a gate gives the rate at which noise confirms false tracks. The point of M-of-N logic is that it separates a high `p` from a low one enormously, since the false probability goes as `p^M`.

**Example 11.27** (M-of-N confirmation). The program tabulates four rules:

```text
--- Example 11.27: M-of-N confirmation
 rule    target P_d = 0.9   target P_d = 0.8   noise p = 1e-3
 2-of-3   0.972000           0.896000           2.9980e-06
 3-of-4   0.947700           0.819200           3.9970e-09
 3-of-5   0.991440           0.942080           9.9850e-09
 4-of-5   0.918540           0.737280           4.9960e-12
```

2-of-3 confirms a `P_d = 0.9` target with probability 0.972 and a noise gate with `P_fa = 10⁻³` per scan with `3 × 10⁻⁶`. Longer windows separate better but confirm later: 3-of-5 needs up to five scans, 25 s for the radar of Example 11.1.

#### Deleting Tracks

A confirmed track is deleted after `K` consecutive missed scans. For a real target, misses happen with probability `q = 1 − P_d`, so even a live track is eventually dropped. The mean number of scans until `K` misses in a row follows from a Markov chain whose state is the current run of misses: each detection returns it to 0, each miss moves it up one, and `K` absorbs. Solving for the mean absorption time gives

    N̄ = (1 − q^K)/(p q^K).

**Example 11.28** (How long until a real track is dropped?). The program solves the Markov chain numerically and compares with the closed form:

```text
--- Example 11.28: How long until a real track is dropped?
 P_d   delete after K misses   mean scans (Markov chain)   closed form (1 - q^K)/(p q^K)
 0.9            3                   1110.00                  1110.00
 0.8            3                    155.00                   155.00
 0.9            2                    110.00                   110.00
 0.5            3                     14.00                    14.00
at T = 5 s, 1110 scans = 1.54 h
```

With `P_d = 0.9` and three misses, a real track lives 1110 scans on average, an hour and a half for the airport radar; with two misses only 110. A false track, fed only by `10⁻³` false detections, dies after `K` scans almost surely.

#### Exercises

**Exercise 11.28.** What is the probability that 3-of-5 logic confirms a target with `P_d = 0.8`?

<details><summary>Answer</summary>

`C(5,3)·0.8³·0.2² + C(5,4)·0.8⁴·0.2 + 0.8⁵ = 0.2048 + 0.4096 + 0.32768 = 0.94208`.

</details>

**Exercise 11.29.** How long does a track of a `P_d = 0.8` target survive a three-miss deletion rule?

<details><summary>Answer</summary>

`q = 0.2`, `q³ = 0.008`, and `(1 − 0.008)/(0.8 × 0.008) = 155` scans.

</details>

**Exercise 11.30.** A radar maintains 1000 tentative gates per scan, each with a `10⁻³` chance of a false detection. How often does 2-of-3 logic confirm a false track?

<details><summary>Answer</summary>

`1000 × 2.998 × 10⁻⁶ = 2.998 × 10⁻³` false tracks per scan, one every 334 scans. Moving to 3-of-5 lowers this by a factor of 300 at the price of slower confirmation.

</details>

## Further reading

- R. E. Kalman, "A new approach to linear filtering and prediction problems", *Journal of Basic Engineering* 82, 35–45 (1960).
- T. R. Benedict and G. W. Bordner, "Synthesis of an optimal set of radar track-while-scan smoothing equations", *IRE Transactions on Automatic Control* AC-7, 27–32 (1962).
- P. R. Kalata, "The tracking index: a generalized parameter for α-β and α-β-γ target trackers", *IEEE Transactions on Aerospace and Electronic Systems* AES-20, 174–182 (1984).
- Y. Bar-Shalom, X. R. Li and T. Kirubarajan, *Estimation with Applications to Tracking and Navigation*, Wiley, 2001.
- Y. Bar-Shalom and E. Tse, "Tracking in a cluttered environment with probabilistic data association", *Automatica* 11, 451–460 (1975).
- H. A. P. Blom and Y. Bar-Shalom, "The interacting multiple model algorithm for systems with Markovian switching coefficients", *IEEE Transactions on Automatic Control* 33, 780–783 (1988).
- D. B. Reid, "An algorithm for tracking multiple targets", *IEEE Transactions on Automatic Control* AC-24, 843–854 (1979).
- H. W. Kuhn, "The Hungarian method for the assignment problem", *Naval Research Logistics Quarterly* 2, 83–97 (1955).
- S. S. Blackman and R. Popoli, *Design and Analysis of Modern Tracking Systems*, Artech House, 1999.
- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill, 2001.
