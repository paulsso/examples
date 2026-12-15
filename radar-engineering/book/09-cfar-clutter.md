# Chapter 9 — CFAR Detection and Clutter

Every chapter so far has ended at a threshold. [Chapter 4](04-noise-detection.md) compares a detected sample with a threshold set for a chosen false-alarm probability, and [Chapter 5](05-matched-filter.md) to [Chapter 8](08-doppler-processing.md) raise the signal-to-noise ratio that the comparison works with. All of that assumed one quiet fact: that the radar knows the noise power `σ²` the threshold is set against. It does not. The receiver warms up, a jammer switches on, rain drifts into the beam, and the ground returns echoes thousands of times stronger than the thermal noise in one range cell and absent in the next. A threshold fixed at the factory is wrong almost everywhere.

The cure is to measure the background where the threshold is used. A constant false-alarm rate (CFAR) detector estimates the local noise-plus-clutter power from the cells around the one being tested and scales its threshold with that estimate. It is how you judge whether someone is shouting: a raised voice stands out in a library and is lost at a rock concert, so you compare the voice with the loudness of the room, not with a fixed level.

This chapter derives the cell-averaging CFAR from the statistics of square-law noise, shows why its false-alarm probability does not depend on the noise power, and computes its price, the CFAR loss. It shows where cell averaging fails, at clutter edges and next to other targets, and how the order-statistic CFAR repairs most of the damage. The last part turns to clutter itself: echoes from the ground, the sea and rain, which obey the radar equation like a target and so cannot be beaten with transmitter power, and whose statistics at high resolution have tails far heavier than Rayleigh. The chapter sits between Doppler processing ([Chapter 8](08-doppler-processing.md)), which makes targets stand out, and tracking ([Chapter 11](11-tracking.md)), which needs a steady, predictable trickle of false alarms. The module `radar.py` supplies every detector and clutter model used below, the notebook `notebooks/ch09-cfar-clutter.ipynb` plots them, and `book/examples/ch09.py` prints and checks every number quoted here.

Two conventions hold throughout. The detector works on the *square-law* output `x = |r|²` of a complex baseband sample `r`, and `σ²` is the mean of `x` in noise: the total noise power `E|n|²` per complex sample, the convention of [Chapter 5](05-matched-filter.md) and of the module's `complex_noise(shape, power)`. [Chapter 4](04-noise-detection.md) used `σ²` differently, for the variance of each quadrature, so its noise power was `2σ²`; a [Chapter 4](04-noise-detection.md) formula carries over here with its `2σ²` replaced by this chapter's `σ²`. The SNR `S` is the *mean* SNR of the tested sample: a power ratio (dB is `10 log₁₀` of it), averaged over the target's fluctuation, measured after whatever coherent processing precedes the detector, with no noncoherent integration.

## 9.1 Why a Fixed Threshold Fails

A fixed threshold fails for a mathematical reason and a physical one. The false-alarm probability depends *exponentially* on the ratio of threshold to noise power, so small errors in the assumed noise power become large errors in the false-alarm rate; and the background is not one number but changes by tens of decibels across a scene.

### 9.1.1 The Exponential Tail of Square-Law Noise

This section works out the distribution of the square-law output in noise and shows how sensitive its tail is.

#### Square-Law Noise Is Exponential

Complex baseband noise is `n = n_I + i n_Q`, with independent zero-mean Gaussian quadratures of variance `σ²/2` each, so that `E|n|² = σ²`. Their joint density, `(1/(πσ²)) exp(−(n_I² + n_Q²)/σ²)`, depends only on `r = |n|`. Collecting the probability in a ring of area `2πr dr` gives the Rayleigh density `p(r) = (2r/σ²) e^{−r²/σ²}` of [§4.2.1](04-noise-detection.md#421-complex-noise-and-the-rayleigh-envelope) (with that section's `2σ²` written here as `σ²`), and changing variable to `x = r²`, with `dx = 2r dr`, cancels the factor `2r`:

    p(x) = (1/σ²) exp(−x/σ²),    x ≥ 0.

Square-law noise is *exponential*, with mean `σ²` and, unusually, standard deviation `σ²` as well. Its tail is

    P_fa = P(x > T) = exp(−T/σ²),    T = σ² ln(1/P_fa).

Since `x = r²` increases with `r`, a threshold on the power is the same test as the envelope threshold of [§4.3.2](04-noise-detection.md#432-the-threshold-and-the-marcum-q-function). The square law is simply the more convenient form here: its tail is a pure exponential with no prefactor, so every average this chapter needs reduces to an exponential integral.

**Example 9.1** (The square-law threshold for P_fa = 1e-6). For `P_fa = 10⁻⁶`, `T = 6 ln 10 · σ² = 13.8155σ²`, 11.40 dB above the mean noise power. The program also draws a million samples with `radar.complex_noise` and counts how many exceed `ln 10³ σ²`:

```text
--- Example 9.1: The square-law threshold for P_fa = 1e-6
threshold for P_fa = 1e-6: T = ln(1e6) sigma^2 = 13.8155 sigma^2 = 11.40 dB above the mean
10^6 complex noise samples: mean |n|^2 = 1.0011, fraction above ln(1e3) = 6.9078: 1.010e-03 (theory 1.000e-03)
```

The exceedance is a third of a standard error (`3.2 × 10⁻⁵`) from 10⁻³. The program also checks that [Chapter 4](04-noise-detection.md)'s envelope threshold `5.257σ`, with per-quadrature `σ² = 1/2`, squares to the same 13.8155. One number to remember: a threshold 11.4 dB above the mean noise passes one noise sample in a million.

#### One Decibel Is Seventeen Times

Suppose the threshold was set for noise power `σ²` but the true power is `σ'²`. Then

    P_fa' = exp(−T/σ'²) = [exp(−T/σ²)]^{σ²/σ'²} = P_fa^{σ²/σ'²}.

The design value is raised to a power close to 1, but the base is tiny. If the noise rises by 1 dB, `σ'²/σ² = 1.259` and `P_fa' = (10⁻⁶)^{0.794} = 1.714 × 10⁻⁵`, seventeen times the design value. In logarithms, `log₁₀ P_fa'` goes from −6 to −6/1.259 = −4.77: a 1 dB error in the noise power divides the *exponent*, which counts decades, by 1.26. Picture the tail as a ski slope plotted on a logarithmic scale: it falls one decade for every `2.3σ²` of `x`, so the threshold at `13.8σ²` sits six decades down. Stretch the slope by 26% and the same threshold sits only 4.77 decades down, more than a full decade back uphill.

**Example 9.2** (A fixed threshold when the noise power drifts). With `T = 13.8155` fixed, each row is checked against `P_fa^{σ²/σ'²}`:

```text
--- Example 9.2: A fixed threshold when the noise power drifts
 noise change   P_fa       times the design value
   -1.0 dB     2.795e-08        0.028
   +0.5 dB     4.493e-06         4.49
   +1.0 dB     1.714e-05         17.1
   +2.0 dB     1.638e-04          164
   +3.0 dB     9.837e-04          984
```

Half a decibel multiplies the false alarms by 4.5, three decibels by almost a thousand. A drop in the noise is no safer: the threshold then sits too high and every weak target pays for the difference in detection probability. There is no conservative setting. The same logarithm appeared in [Chapter 4](04-noise-detection.md) read the other way (Example 4.22): lowering `P_fa` from 10⁻⁶ to 10⁻¹² costs only 2.55 dB of SNR, so a small change in the effective noise level must move `P_fa` by orders of magnitude.

#### Counting False Alarms per Second

What the operator and the tracker see is the false-alarm *rate*: `P_fa` times the number of tests per second.

**Example 9.3** (False alarms per second for a surveillance radar). The S-band surveillance radar of [Chapter 1](01-radar-equation.md) has 150 m range cells (1 μs pulse) and a PRF of 1 kHz (150 km unambiguous range): 1000 gates per pulse, 10⁶ tests per second.

```text
--- Example 9.3: False alarms per second for a surveillance radar
1000 range gates x PRF 1000 Hz = 1e+06 threshold tests per second
  design, P_fa = 1e-6 :   1.00 false alarms per second,     3600 per hour
  noise 1 dB high     :  17.14 false alarms per second,    61707 per hour
```

One false plot per second is something a tracker absorbs: each starts a tentative track that dies without a confirming plot, under the M-of-N confirmation rules of [§11.4.3](11-tracking.md#1143-starting-and-ending-tracks). A 1 dB rise, a 26% increase in system noise temperature that a warm receiver, a gain drift or the sun near the beam can easily cause, gives 17 per second, more than 60,000 per hour, and the tracker spends its time on noise. The quantity to control is operational, a *rate*, and it must stay fixed whatever the noise does.

#### Exercises

**Exercise 9.1.** Show that [Chapter 4](04-noise-detection.md)'s envelope threshold `T_env = σ_q √(−2 ln P_fa)`, with `σ_q²` the variance per quadrature, is the same test as `T = σ² ln(1/P_fa)` with `σ² = 2σ_q²`, and evaluate `T_env/σ_q` for `P_fa = 10⁻⁶`.

<details><summary>Answer</summary>

`T_env² = 2σ_q² ln(1/P_fa) = T`, and `r > T_env` exactly when `x = r² > T`. For `10⁻⁶`, `T_env/σ_q = √(2 × 13.8155) = 5.2565`, [Chapter 4](04-noise-detection.md)'s `5.257σ`.

</details>

**Exercise 9.2.** The noise power falls 1 dB below the design value of a fixed threshold. What is the new `P_fa`, and what has been lost?

<details><summary>Answer</summary>

`P_fa' = (10⁻⁶)^{1.259} = 2.795 × 10⁻⁸`. The threshold is now 1 dB higher than needed, so a target needs about 1 dB more SNR for the same `P_d`, about 6% of the detection range by the `R⁴` law (`10^{−1/40} = 0.944`).

</details>

**Exercise 9.3.** A 77 GHz automotive radar forms a map of 256 range bins by 128 Doppler bins 20 times per second. What `P_fa` gives one false alarm per second, and where must the square-law threshold sit?

<details><summary>Answer</summary>

`256 × 128 × 20 = 655,360` tests per second, so `P_fa = 1.526 × 10⁻⁶` and `T = ln(655,360) σ² = 13.393σ²`, 11.27 dB above the noise.

</details>

### 9.1.2 A Background That Changes from Cell to Cell

This section shows how far the background moves in practice, and states the idea that fixes it.

#### Noise, Jamming, Weather and Clutter

Receiver noise drifts by a fraction of a decibel to a few decibels; the sun or a hot sky adds a few more; a noise jammer adds tens of decibels in its direction. Echoes from the environment, *clutter*, add the most: rain fills kilometres of range cells with an echo that grows as the fourth power of frequency, and ground clutter seen by a surveillance radar at low elevation can be 80 or 90 dB above the noise (Example 9.25). The ground echo changes abruptly at a coastline, a forest edge or behind a ridge. A boundary across which the background jumps is a *clutter edge*. Within a homogeneous patch, clutter from many independent scatterers is, like noise, a circular complex Gaussian by the central limit theorem, so its square-law output is exponential too, with a different mean.

The notebook's scene, which this chapter returns to several times, has these difficulties in miniature. A line of 2000 range cells holds unit-power noise up to cell 1199 and Gaussian clutter 13 dB stronger (`10^{1.3} = 19.95`) from cell 1200. Steady targets of 20 dB sit at cells 300, 600 and 606 (two neighbours) and 1194 (just before the edge), and a 30 dB target at 1500 in the clutter, all SNRs relative to the noise.

**Example 9.4** (A fixed threshold over a 13 dB clutter region). The threshold `ln 10⁶ = 13.8155` is right in the noise. In the clutter, `P_fa = exp(−13.8155/19.953)`:

```text
--- Example 9.4: A fixed threshold over a 13 dB clutter region
clutter 13 dB = 19.953 x noise; threshold ln(1e6) = 13.8155: P_fa in clutter = exp(-13.8155/19.953) = 0.5004
scene of 2000 cells, edge at 1200: 0 false alarms in the 1196 clear noise cells, 418 in the 799 clutter cells (expected 399.8 +- 14.1)
all five targets cross: [300, 600, 606, 1194, 1500]
```

Half the clutter cells cross; the count of 418 is 1.3 binomial standard errors above expectation. All five targets are found, in a solid bar of false ones. Measured in units of the local background, the threshold has fallen from 13.8 to 0.69, and 13 dB is a modest clutter level.

#### Estimating the Background Where It Is Used

Since the threshold must be proportional to the local background, estimate the background from the data near the *cell under test* (CUT). The cells used are its *reference cells*: on either side of it in a range line, a window around it in a range–Doppler map. If the background there is the same as in the CUT (*homogeneous*), their mean

    σ̂² = (1/N) Σᵢ yᵢ

estimates the CUT's noise power without bias. Each `yᵢ` has standard deviation `σ²`, so the mean of `N` independent cells has standard deviation `σ²/√N`: 25%, about 1 dB, for 16 cells. A 1 dB error is a factor of 17 in `P_fa`, so the estimate cannot simply replace `σ²` in `T = σ² ln(1/P_fa)`. Back to the room: your sense of its loudness comes from a few seconds of listening, which may fall in a lull. The cure is to demand a larger margin than you would if you knew the true loudness, just enough to cover the lulls. Notice what the margin is *not*: it is not a safety factor added on top of a correct threshold, as an engineer adds 20% to a beam's load. It is part of the correct threshold, computed exactly, because the estimate's fluctuations are themselves a known distribution. That margin is the CFAR multiplier of [§9.2](09-cfar-clutter.md#92-cell-averaging-cfar), and its cost is the CFAR loss of [§9.3.1](09-cfar-clutter.md#931-cfar-loss).

**Example 9.5** (How well N cells estimate the noise power). The sum of `N` unit exponentials is gamma distributed ([§9.2.2](09-cfar-clutter.md#922-the-false-alarm-probability-of-ca-cfar)), so the estimate's quantiles are gamma quantiles; the program compares them with 10⁵ simulated estimates:

```text
--- Example 9.5: How well N cells estimate the noise power
   N   rel. std 1/sqrt(N)   5 % and 95 % points (dB re true)   Monte Carlo (10^5)
   4        0.500             -4.67   +2.87                   -4.68   +2.89
  16        0.250             -2.03   +1.59                   -2.02   +1.60
  64        0.125             -0.95   +0.84                   -0.95   +0.85
```

With 4 cells, one estimate in twenty is more than 4.7 dB too low; with 16 the 90% range is −2.0 to +1.6 dB; even 64 cells leave almost ±1 dB. The range is lopsided because the gamma density is skewed, more often a little low than a lot high, the worse direction for false alarms. A 64-cell window of 150 m cells spans almost 10 km, rarely homogeneous, so a CFAR must work with a noisy estimate and get `P_fa` exactly right *on average over its fluctuations*.

#### Exercises

**Exercise 9.4.** How many reference cells make the estimate's standard deviation equal to 0.5 dB, read as the upper deviation `10^{0.05} − 1`?

<details><summary>Answer</summary>

`1/√N = 0.1220`, so `N = 67.2`: 68 cells, 10 km of 150 m cells, far more than a homogeneous patch usually spans.

</details>

**Exercise 9.5.** An airport approach radar scans every 4 s. It could average the same cell over many scans (a *clutter map*) instead of averaging neighbouring cells. When is this better, and when does it fail?

<details><summary>Answer</summary>

It suits a background that is stationary in time but varies in space, such as fixed ground clutter behind buildings and hills: it estimates exactly the right cell and is immune to clutter edges. It fails for backgrounds that move, such as rain and sea, and for slow targets that stay in one cell for many scans and become their own background. Approach radars use a clutter map for the ground and a range-averaging CFAR for weather.

</details>

**Exercise 9.6.** At what clutter-to-noise ratio does the fixed `10⁻⁶` threshold of Example 9.4 give `P_fa = 10⁻³` in the clutter?

<details><summary>Answer</summary>

`exp(−ln 10⁶/C) = 10⁻³` gives `C = ln 10⁶/ln 10³ = 2`, only 3.01 dB.

</details>

## 9.2 Cell-Averaging CFAR

The cell-averaging CFAR (CA-CFAR) of Finn and Johnson (1968) multiplies the mean of the reference cells by a constant `α` and compares the CUT with the product. This sub chapter builds the window, derives `α`, and runs the detector on noise and on the clutter-edge scene.

### 9.2.1 The Sliding Window

A CFAR detector slides a window along the range line. This section describes the window, as the course's `cfar_threshold` implements it, and the role of its guard cells.

#### Cell Under Test, Guard Cells and Reference Cells

Next to the CUT on each side are `G` *guard cells*, which are skipped; beyond them are `N/2` reference cells on each side, the *leading* (shorter range) and *lagging* (longer range) windows. With the course's `N = 16`, `G = 2` the window spans `8 + 2 + 1 + 2 + 8 = 21` cells, and the detector declares a target when

    x_CUT > α Z/N,    Z = Σ_{i=1}^{N} yᵢ.

The module computes all the window means of a line with one convolution:

```python
def cfar_threshold(power, n_ref, n_guard, alpha, k=None):
    p = np.asarray(power, dtype=float)
    half = n_ref // 2
    edge = half + n_guard
    if k is None:
        kernel = np.r_[np.ones(half), np.zeros(2 * n_guard + 1), np.ones(half)] / (2 * half)
        est = np.convolve(p, kernel, mode="valid")
    else:
        win = sliding_window_view(p, 2 * edge + 1)
        ref = np.concatenate([win[:, :half], win[:, -half:]], axis=1)
        est = np.partition(ref, k - 1, axis=1)[:, k - 1]
    out = np.full(p.shape, np.nan)
    out[edge: len(p) - edge] = alpha * est
    return out
```

The kernel is the window: ones over the reference cells, zeros over the guard cells and the CUT, divided by `N`. It is symmetric, so convolution equals correlation, and `mode="valid"` keeps only positions where the whole window fits; the first and last `N/2 + G` cells get `NaN` and are never tested. The `k` branch is the order-statistic CFAR of [§9.3.3](09-cfar-clutter.md#933-order-statistic-cfar).

**Example 9.6** (One cell under test, by hand). In a line of exactly 21 cells only the centre cell, number 10, has a full window. Put 2 in the eight leading reference cells, 1 in the eight lagging ones, 30 in the guard cells and 50 in the CUT. The guard values must not matter; the reference mean is `(8 × 2 + 8 × 1)/16 = 1.5`:

```text
--- Example 9.6: One cell under test, by hand
cells 0-7 (leading reference): 2.0 each; 8-9 guard: 30; 10 CUT: 50; 11-12 guard: 30; 13-20 (lagging): 1.0 each
reference mean (8 x 2 + 8 x 1)/16 = 1.5000; alpha = 21.9420; threshold = 32.9130
cfar_threshold at the CUT: 32.9130; the other 20 cells: 20 NaN
CUT 50 > 32.91: detection = True
```

The module matches the hand computation. The multiplier `α = 21.942` (for `N = 16`, `P_fa = 10⁻⁶`, derived next) is larger than `ln 10⁶ = 13.8`: that is the margin for the estimate's lulls.

#### Why Guard Cells

A target's echo does not fill exactly one cell. A rectangular pulse of width `τ` through its matched filter ([§5.4.1](05-matched-filter.md#541-sampling-the-triangle)) becomes a triangle `2τ` wide at the base. Radars commonly sample twice per pulse width, at spacing `τ/2`, to limit straddle loss, and then the target also appears, weaker, in its neighbours; after pulse compression ([§6.3.1](06-pulse-compression.md#631-sidelobes-and-tapers)) the main lobe spans a few cells and the sidelobes spread a little energy further. Energy that enters the reference window raises the target's own threshold. Guard cells keep it out.

**Example 9.7** (A straddled target raises its own threshold). Sampled at spacing `τ/2`, the triangle has amplitude 1 at the peak and ½ in the two neighbours: a quarter of the power, −6.02 dB. Put such a 20 dB target on a line where every other cell holds exactly the mean noise power 1, so that only the window arithmetic shows:

```text
--- Example 9.7: A straddled target raises its own threshold
noise-free line at the mean noise level 1, target 100 (20 dB) with neighbours 25 (-6.02 dB)
  guard cells 0 per side: reference mean 4.0000, threshold  87.768 = 19.43 dB, margin +0.57 dB
  guard cells 1 per side: reference mean 1.0000, threshold  21.942 = 13.41 dB, margin +6.59 dB
  guard cells 2 per side: reference mean 1.0000, threshold  21.942 = 13.41 dB, margin +6.59 dB
```

Without guard cells the two neighbours enter the mean, `(14 + 2 × 25)/16 = 4`: the target has quadrupled its own background estimate, and its margin shrinks from 6.59 to 0.57 dB, easily lost once real noise is added. One guard cell per side suffices here; the course uses two to allow for compressed main lobes and straddled targets. More is not better: every guard cell pushes the reference cells further from the CUT, and further cells are less likely to share its background.

#### Exercises

**Exercise 9.7.** For `N = 16`, `G = 2`, how many cells at each end of a line get no threshold, and how many of the scene's 2000 cells are tested?

<details><summary>Answer</summary>

`N/2 + G = 10` at each end, so 1980 cells are tested. Radars extend the line or switch to a one-sided window at the ends.

</details>

**Exercise 9.8.** Repeat Example 9.7 with `N = 8` reference cells, no guard cells and `α = 36.987` (the `N = 8` value for `10⁻⁶`). Is the target detected?

<details><summary>Answer</summary>

The mean is `(6 + 2 × 25)/8 = 7` and the threshold `36.987 × 7 = 258.9` (24.13 dB), far above the target's 100. A short window makes each neighbour a larger share of the estimate and needs a larger `α` besides.

</details>

### 9.2.2 The False-Alarm Probability of CA-CFAR

The threshold `αZ/N` is random, so the false-alarm probability is an average over `Z`. This section computes it exactly and finds that the noise power drops out.

#### The Gamma Distribution of the Reference Sum

In homogeneous noise the reference cells are independent exponentials of mean `σ²`. For one of them and `s > −1/σ²`,

    E[e^{−sy}] = ∫₀^∞ e^{−sy} (1/σ²) e^{−y/σ²} dy = 1/(1 + sσ²),

and the moment generating function (MGF) of a sum of independent variables is the product of theirs:

    E[e^{−sZ}] = (1 + sσ²)^{−N}.

This is the MGF of the *gamma distribution* with shape `N` and scale `σ²`, density `Z^{N−1} e^{−Z/σ²}/(Γ(N) σ^{2N})`, mean `Nσ²` and variance `Nσ⁴`. (For integer `N` it is the Erlang distribution, the waiting time for the `N`-th event of a Poisson process.)

**Example 9.8** (The reference sum is gamma distributed). The program sums 16 unit square-law noise samples 10⁵ times, and integrates the gamma density times `e^{−sZ}` numerically at the `s = α/N` the next topic needs:

```text
--- Example 9.8: The reference sum is gamma distributed
Z = sum of 16 unit exponentials, 10^5 samples: mean 15.9953 (N = 16), variance 15.886 (N = 16)
E[exp(-sZ)] at s = alpha/N = 1.371374: quadrature 1.000000e-06, (1 + s)^-N = 1.000000e-06
```

Mean and variance are both 16 to sampling accuracy, and the quadrature equals the closed form. That both equal 10⁻⁶ is no coincidence.

#### Averaging the Conditional Tail

Fix `Z`. The CUT holds noise only, so it crosses `αZ/N` with the exponential tail probability

    P(x > αZ/N | Z) = exp(−αZ/(Nσ²)),

small when the estimate is high and large when it is low. Averaging over `Z` is evaluating the MGF at `s = α/(Nσ²)`:

    P_fa = E[exp(−αZ/(Nσ²))] = (1 + α/N)^{−N},    α = N (P_fa^{−1/N} − 1).

The noise power has cancelled: it set the scale of the CUT in the tail and of the reference cells in the MGF, and both share the same `σ²`. The false-alarm probability depends only on `α` and `N`, at any noise level, exactly and not only for large `N`. The same follows from units: the test `x > αZ/N` compares two powers, so multiplying the whole scene by a constant changes no decision, and a scale-invariant test cannot have a `P_fa` that depends on the scale. A fixed threshold `x > T` lacks the invariance because `T` is an absolute power. The module's `ca_cfar_alpha` is one line:

```python
def ca_cfar_alpha(n_ref, pfa):
    n = np.asarray(n_ref, dtype=float)
    return n * (np.asarray(pfa, dtype=float) ** (-1.0 / n) - 1.0)
```

**Example 9.9** (The CA-CFAR multiplier for N = 16). The program checks `α` by *conditional Monte Carlo*: it averages the exact conditional tail `exp(−αZ/N)` over 10⁶ simulated estimates, which measures 10⁻⁶ without 10⁸ trials. It then counts crossings of the full detector at `P_fa = 10⁻³` at two noise powers 20 dB apart, beside a fixed threshold set for unit noise:

```text
--- Example 9.9: The CA-CFAR multiplier for N = 16
alpha = N(P_fa^(-1/N) - 1) = 21.9420 = 13.41 dB; known noise: ln(1/P_fa) = 13.8155 = 11.40 dB
ca_cfar_pfa(alpha, 16) = 1.000000e-06
conditional Monte Carlo, 10^6 noise estimates: P_fa = 9.920e-07 +- 2.2e-08
direct count, 400000 trials, alpha = 8.6388 (P_fa = 1e-3), versus a fixed threshold ln(1e3) set for unit noise:
  noise power   1.0 ( 0 dB): CA-CFAR P_fa = 1.017e-03, fixed threshold P_fa = 1.050e-03
  noise power 100.0 (20 dB): CA-CFAR P_fa = 1.060e-03, fixed threshold P_fa = 9.334e-01
```

The multiplier is 13.41 dB, 2.01 dB above the 11.40 dB a radar that knew `σ²` would use. The conditional estimate is within half a standard error of 10⁻⁶. In the direct count the CA-CFAR holds 10⁻³ to within about one standard error (`5 × 10⁻⁵`) at both noise levels, while the fixed threshold goes from 10⁻³ to 0.93. That last line is the case for CFAR in one row.

#### The Limit of Many Reference Cells

With `η = ln(1/P_fa)`, the known-noise threshold, `P_fa^{−1/N} = e^{η/N}` and

    α = N(e^{η/N} − 1) = η (1 + η/(2N) + η²/(6N²) + …).

As `N → ∞`, `α → η` and `(1 + α/N)^{−N} → e^{−α}`: infinitely many cells give an exact estimate. For large `N` the excess `α/η ≈ 1 + η/(2N)` halves in dB each time `N` doubles.

**Example 9.10** (The multiplier approaches ln(1/P_fa) as N grows). For `P_fa = 10⁻⁶`:

```text
--- Example 9.10: The multiplier approaches ln(1/P_fa) as N grows
        N     alpha      dB     excess over ln(1e6) (dB)
         4  122.4911   20.88         9.48
         8   36.9873   15.68         4.28
        16   21.9420   13.41         2.01
        64   15.4200   11.88         0.48
       256   14.1951   11.52         0.12
  10000000   13.8155   11.40         0.00
```

Four cells need a threshold 9.5 dB above known noise, 16 cells 2 dB, 256 cells 0.12 dB. [§9.3.1](09-cfar-clutter.md#931-cfar-loss) shows that this excess is, almost exactly, the SNR a fluctuating target loses to the CFAR.

#### Exercises

**Exercise 9.9.** Derive `P_fa = (1 + α/N)^{−N}` directly from the gamma density of `Z`, and show that it tends to `e^{−α}`.

<details><summary>Answer</summary>

`P_fa = ∫₀^∞ e^{−αZ/(Nσ²)} Z^{N−1} e^{−Z/σ²}/(Γ(N)σ^{2N}) dZ`. Substitute `u = Z(1 + α/N)/σ²`: the integral becomes `(1 + α/N)^{−N} ∫₀^∞ u^{N−1} e^{−u} du/Γ(N) = (1 + α/N)^{−N}`. Then `ln(1 + α/N)^{−N} = −N(α/N − α²/(2N²) + …) → −α`.

</details>

**Exercise 9.10.** Compute `α` for `N = 32` at `P_fa = 10⁻⁶`, in linear units and dB, and its large-`N` limit.

<details><summary>Answer</summary>

`α = 32(10^{6/32} − 1) = 17.278` (12.37 dB); the limit is `ln 10⁶ = 13.816` (11.40 dB). The excess, 0.97 dB, is half that of `N = 16`.

</details>

**Exercise 9.11.** At the end of a line only 8 cells are averaged, but the `N = 16` multiplier `α = 21.942` is kept by mistake. What is `P_fa`?

<details><summary>Answer</summary>

`(1 + 21.942/8)^{−8} = 2.597 × 10⁻⁵`, 26 times the design value. The multiplier must match the number of cells averaged (36.987 for 8).

</details>

### 9.2.3 A CA-CFAR on a Range Line

A sliding detector reuses each cell many times, as a reference for some CUTs and as the CUT once. This section checks the formula on a long noise line and then runs the detector on the clutter-edge scene.

#### Measuring the False-Alarm Rate

Neighbouring decisions share most of their reference cells, so they are correlated. That does not change the probability of any single decision, which involves one CUT and its own window, so the expected count is still `P_fa` times the number of cells tested; the count only fluctuates a little more than a Poisson count, negligibly at `10⁻³`.

**Example 9.11** (A sliding CA-CFAR on two million noise cells). `2²¹` cells of unit noise, square-law detected, through `cfar_threshold` with 8 + 8 reference and 2 + 2 guard cells at `α = 8.6388` (`N = 16`, `P_fa = 10⁻³`):

```text
--- Example 9.11: A sliding CA-CFAR on two million noise cells
2097152 cells, 8 + 8 reference and 2 + 2 guard cells: 2097132 cells tested (20 at the ends)
alpha = 8.6388 for P_fa = 1e-3: 2154 false alarms, P_fa = 1.0271e-03 (expected 2097 +- 46)
```

The measured rate is 1.24 Poisson standard errors above the design value. Nothing told the detector what the noise power was.

#### A Scene with a Clutter Edge

**Example 9.12** (Fixed threshold and CA-CFAR on the clutter-edge scene). The scene of [§9.1.2](09-cfar-clutter.md#912-a-background-that-changes-from-cell-to-cell) with `N = 16`, `G = 2`, `α = 21.942`; powers and thresholds in dB relative to the noise:

```text
--- Example 9.12: Fixed threshold and CA-CFAR on the clutter-edge scene
 cell  target   |x|^2 (dB)   fixed (dB)   CA-CFAR (dB)
  300    20 dB     19.44        11.40         13.39
  600    20 dB     20.12        11.40         21.79
  606    20 dB     19.77        11.40         22.13
 1194    20 dB     19.98        11.40         20.23
 1500    30 dB     28.42        11.40         27.33
fixed   : 423 crossings, targets found [300, 600, 606, 1194, 1500], false alarms 418
CA-CFAR :   2 crossings, targets found [300, 1500], false alarms 0
```

The CA-CFAR removes all 418 false alarms, its threshold rising with the clutter, and finds the isolated target at 300 and the 30 dB target in the clutter. But it loses three targets the fixed threshold found. Cells 600 and 606 are six cells apart, so with two guard cells each lies in the other's reference window (606 in 600's lagging cells 603–610, 600 in 606's leading cells 596–603). Each target's power lifts the other's threshold above 21 dB: they *mask* each other. The target at 1194 has five of its eight lagging reference cells in the clutter, which pulls its threshold to 20.23 dB, just above it. The program recomputes both thresholds by hand from these reference cells. The CA-CFAR has traded a flood of false alarms for three missed targets; the next sub chapter measures that trade and reduces it.

#### Exercises

**Exercise 9.12.** In Example 9.11, what are the expected number of false alarms and its Poisson standard error, and how far is 2154 from it?

<details><summary>Answer</summary>

`10⁻³ × 2,097,132 = 2097.1`, standard error `√2097.1 = 45.8`; 2154 is 1.24 standard errors high, an ordinary fluctuation.

</details>

**Exercise 9.13.** Estimate the CA threshold at cell 600 of Example 9.12, assuming 15 reference cells hold exactly the mean noise and one holds the 606 target, whose detected power is 19.77 dB (94.8). Compare with the actual 21.79 dB.

<details><summary>Answer</summary>

`(15 + 94.8)/16 = 6.863`, and `21.942 × 6.863 = 150.6`, 21.78 dB. One 20 dB interferer in a 16-cell window raises the threshold by about `10 log₁₀ 6.9 = 8.4` dB.

</details>

## 9.3 The Price of Adaptivity: CFAR Loss, Masking and Order Statistics

A CFAR detector pays for its constant rate in two currencies: a few decibels of SNR in a homogeneous background, because its threshold must cover the estimate's fluctuations, and possibly far more where other targets or clutter edges corrupt the estimate. This sub chapter computes both for the Swerling 1 target, then introduces the order-statistic CFAR, which pays a little more of the first to pay much less of the second.

### 9.3.1 CFAR Loss

The CFAR loss is the extra mean SNR a target needs behind a CFAR to reach the same `P_d` as with a known noise level. For the Swerling 1 target it has a closed form.

#### A Swerling 1 Target with Known Noise

A Swerling 1 target ([§3.4.2](03-radar-cross-section.md#342-detecting-a-fluctuating-target)) has an exponentially distributed RCS, so its echo is itself a circular Gaussian, a sum of many random scatterer phasors. Signal plus noise then has power `σ²(1 + S)`, its square-law output is exponential, and

    P_d = exp(−T/(σ²(1 + S))) = P_fa^{1/(1+S)},    1 + S = ln P_fa / ln P_d.

**Example 9.13** (A Swerling 1 target with a known noise level). For `P_d = 0.9`, `P_fa = 10⁻⁶`, beside the steady (Swerling 0) target of [§4.3.3](04-noise-detection.md#433-the-required-snr), found by root-finding on the Rice tail:

```text
--- Example 9.13: A Swerling 1 target with a known noise level
P_d = 0.9, P_fa = 1e-6: 1 + S = ln P_fa / ln P_d = 131.1261, S = 130.1261 = 21.14 dB
steady (Swerling 0) target: 13.18 dB; fluctuation costs 7.96 dB
```

The fluctuating target needs almost 8 dB more: an exponential RCS spends 9.5% of the time below a tenth of its mean (`1 − e^{−0.1}`), when it is essentially invisible, so to be seen 90% of the time its mean must sit far above the threshold. Every CFAR loss below is measured against 21.14 dB.

#### Swerling 1 behind a CA-CFAR

Behind a CA-CFAR the CUT is exponential with mean `σ²(1 + S)` and the reference cells still hold noise. The same averaging gives the false-alarm formula with `α` replaced by `α/(1 + S)`:

    P_d = (1 + α/(N(1 + S)))^{−N},    1 + S = (P_fa^{−1/N} − 1)/(P_d^{−1/N} − 1).

The module's `cfar_swerling1_required_snr` evaluates both forms of the required SNR, and `ca_cfar_loss_db` returns their ratio in dB.

**Example 9.14** (CFAR loss against the number of reference cells). Each SNR is checked against a numerical root of the `P_d` formula, and the `N = 16` value against 2 × 10⁵ simulated targets and windows:

```text
--- Example 9.14: CFAR loss against the number of reference cells
     N   required SNR (dB)   CFAR loss (dB)
     4         30.59             9.45
     8         25.41             4.27
    16         23.15             2.01
    32         22.11             0.97
    64         21.62             0.48
Monte Carlo, 200000 trials at 23.15 dB (N = 16): P_d = 0.9013
```

Sixteen cells cost 2.01 dB, and doubling `N` roughly halves the loss. The simulated 0.9013 is within two standard errors (`6.7 × 10⁻⁴`) of 0.9. By the `R⁴` law of [§1.4.1](01-radar-equation.md#141-the-fourth-power-law-of-range), 2 dB is 11% of the detection range (`10^{−2.01/40} = 0.891`), or a 37% cut in transmitter power.

#### The Loss Is the Threshold Excess

The losses (9.45, 4.27, 2.01 dB) look very like the threshold excesses of Example 9.10 (9.48, 4.28, 2.01 dB). For a high `P_d`, `ζ = ln(1/P_d)` is small (0.105 at 0.9), so `P_d^{−1/N} − 1 ≈ ζ/N` and

    1 + S_CA ≈ (N/ζ)(e^{η/N} − 1) = α/ζ,    1 + S_known = η/ζ.

For `S ≫ 1` the ratio is

    CFAR loss ≈ α/η = (e^{η/N} − 1)/(η/N):

the CFAR raises its threshold by `α/η` and the target must rise by the same factor. For large `N`, `α/η ≈ 1 + η/(2N)`, or `4.343 η/(2N)` dB, which for `P_fa = 10⁻⁶` is `30/N` dB: the "doubling halves" rule in closed form. Since `ζ` cancelled, the loss hardly depends on `P_d`. The two derivations, threshold and loss, are therefore one statement seen twice: a CFAR detector behaves like a known-noise detector whose noise is `α/η` times stronger than it really is.

**Example 9.15** (The CFAR loss is almost the threshold excess).

```text
--- Example 9.15: The CFAR loss is almost the threshold excess
     N   exact loss   alpha/ln(1/P_fa)   30/N   (dB)
     4      9.45          9.48           7.50
     8      4.27          4.28           3.75
    16      2.01          2.01           1.88
    32      0.97          0.97           0.94
    64      0.48          0.48           0.47
   256      0.12          0.12           0.12
```

The threshold excess matches the exact loss to 0.03 dB at every `N`; the `30/N` rule is good from about 32 cells and too optimistic for short windows, where `η/N` is not small.

#### Exercises

**Exercise 9.14.** What is the smallest `N` that keeps the CA-CFAR loss for a Swerling 1 target below 1 dB at `P_d = 0.9`, `P_fa = 10⁻⁶`?

<details><summary>Answer</summary>

`N = 32` (0.971 dB); `N = 31` gives 1.003 dB. The `30/N` rule predicts 30, slightly optimistic.

</details>

**Exercise 9.15.** Compute the loss for `N = 16`, `P_fa = 10⁻⁶` at `P_d = 0.5`, and explain why it is so close to the value at `P_d = 0.9`.

<details><summary>Answer</summary>

2.00 dB (2.01 dB at 0.9). With `ζ = ln 2`, `e^{ζ/N} − 1 = 0.0443` is still close to `ζ/N = 0.0433`, so the loss is still close to `α/η`, which does not involve `P_d`.

</details>

### 9.3.2 Masking: Few Cells, Interferers and Clutter Edges

The loss above is the best case. This section examines three departures from it: too few cells, another target in the window, and a clutter edge.

#### Few Reference Cells

A 4-cell window costs 9.45 dB because its estimate is often badly low, and `α` must be large enough to keep the *average* `P_fa` right even so.

**Example 9.16** (Few reference cells: the estimate's bad draws). From the gamma distribution and by simulation:

```text
--- Example 9.16: Few reference cells: the estimate's bad draws
   N   P(estimate < half the noise)   P(estimate > twice)   alpha (dB)   Monte Carlo P(< half)
   4           1.429e-01                4.238e-02         20.88         1.424e-01
  16           8.231e-03                6.599e-04         13.41         8.385e-03
  64           4.144e-07                1.431e-10         11.88         0.000e+00
```

With 4 cells one estimate in seven is below half the noise power, and `α` must be 122 (20.88 dB) to keep the average at 10⁻⁶. With 16 cells such draws are 17 times rarer; with 64 they essentially never happen (2 × 10⁵ draws, expecting 0.08 cases, saw none). The program checks the `N = 4` entry against the closed form `1 − e^{−2}(1 + 2 + 2 + 4/3)`. A 9.4 dB loss exceeds the gain of most noncoherent integration, so short windows are used only where the background changes faster than anything longer could follow.

#### A Second Target in the Window

Long windows fail differently: they are more likely to contain another target. If one reference cell holds a Swerling 1 interferer of mean SNR `I` (exponential with mean `σ²(1 + I)`), its MGF factor replaces one noise factor:

    P_d = (1 + α/(N(1 + S)))^{−(N−1)} · (1 + α(1 + I)/(N(1 + S)))^{−1}.

For a strong interferer the last factor is far from 1. The module's `ca_cfar_pd_swerling1` takes `interferer_snr` as an option.

**Example 9.17** (Two Swerling 1 targets in one window). Two 25 dB targets, each in the other's window; the formula is checked by integrating over the interferer cell's power and by 2 × 10⁵ trials:

```text
--- Example 9.17: Two Swerling 1 targets in one window
both targets 25 dB (mean SNR 316.2), N = 16, P_fa = 1e-6:
  CA-CFAR P_d alone 0.9333, with the other in its window 0.3953 (Monte Carlo 0.3945)
```

Alone, each target is detected 93% of the time; together, 40%. The arithmetic of Exercise 9.13 shows why: the interferer lifts the reference mean to about `(15 + 317)/16 ≈ 21` times the noise, so the target, 316 times the noise, is only 15 times the raised background. Aircraft in formation, a ship and its wake, and cars in adjacent lanes are everyday cases.

#### Clutter Edges

A clutter edge is many interferers at once. If half the window (`N/2` cells) lies in clutter of power `C` while the CUT is on the clear side,

    P_d = (1 + α/(N(1 + S)))^{−N/2} · (1 + αC/(N(1 + S)))^{−N/2}.

If the CUT is a clutter cell with half its window clear,

    P_fa = (1 + α/(NC))^{−N/2} · (1 + α/N)^{−N/2},

and the clear cells drag the estimate down under the CUT's clutter. An edge does damage on both sides.

**Example 9.18** (A target beside a clutter edge). With `C` = 13 dB as in the scene and a 20 dB Swerling 1 target:

```text
--- Example 9.18: A target beside a clutter edge
Swerling 1 target of 20 dB, clutter 13 dB above noise in half the window:
  P_d in homogeneous noise 0.8059; beside the edge 0.1319 (Monte Carlo 0.1310)
  clutter cell whose window is half clear: P_fa = 5.876e-04 (conditional Monte Carlo 5.842e-04), 588 times the design value
```

The target's `P_d` falls from 0.81 to 0.13, and the clutter cell at the edge has 588 times the design false-alarm rate. A radar scanning a coastline sees a line of false alarms along the shore and misses boats just offshore. The *greatest-of* CFAR (GO-CFAR) averages the two halves separately and uses the larger, which stops the false alarms at an edge; the *smallest-of* CFAR (SO-CFAR) uses the smaller, which resists an interferer in one half. Each fixes one failure and worsens the other.

The failure modes met so far fit in one table, with the order-statistic CFAR of the next section added for comparison:

| Background | Fixed threshold | CA-CFAR | OS-CFAR (`k = 3N/4`) |
|---|---|---|---|
| Noise level drifts | `P_fa` off by orders of magnitude | constant `P_fa` | constant `P_fa` |
| Homogeneous, `N = 16` | no loss (if `σ²` is right) | 2.01 dB loss | 2.93 dB loss |
| Target in the window | no effect | masking (0.93 → 0.40) | little effect (0.92 → 0.91) |
| Clutter edge, CUT clear | no effect | target masked | robust up to `N − k` clutter cells |
| Clutter edge, CUT in clutter | false alarms flood | false alarms leak | safe once `N − k + 1` or more cells are clutter |

#### Exercises

**Exercise 9.16.** Generalize the interferer formula to `m` interferers of mean SNR `I`, and evaluate it for two 25 dB interferers in the window of a 25 dB target.

<details><summary>Answer</summary>

`P_d = (1 + α/(N(1 + S)))^{−(N−m)} (1 + α(1 + I)/(N(1 + S)))^{−m}`. With `m = 2`, `I = S = 316.2`: `P_d = 0.1674` (Monte Carlo 0.1678). Three targets in a cluster are each seen one time in six.

</details>

**Exercise 9.17.** Why does the greatest-of CFAR reduce false alarms at a clutter edge but leave the masking of Example 9.17 no better?

<details><summary>Answer</summary>

At the edge the clutter half has the larger mean and GO-CFAR uses it, so a clutter CUT is compared with a clutter estimate. An interferer also raises the mean of its half, and GO-CFAR picks exactly that half, averaged over only `N/2` cells, so the masking is at least as bad.

</details>

**Exercise 9.18.** Repeat Example 9.17 with a 10 dB interferer. How much masking remains?

<details><summary>Answer</summary>

`P_d = 0.8948` against 0.9333 alone. A 10 dB interferer adds about `10/16` of the noise to the estimate; masking matters only when the interferer is strong compared with `N` times the noise.

</details>

### 9.3.3 Order-Statistic CFAR

Rohling (1983) proposed ranking the reference cells instead of averaging them. This section derives the order-statistic CFAR's false-alarm probability, measures its robustness and its price, and connects it with a gate used in audio processing.

#### Ranking the Reference Cells

Sort the reference cells, `x_(1) ≤ … ≤ x_(N)`; `x_(k)` is the *k-th order statistic*. The OS-CFAR declares a detection when `x_CUT > α x_(k)`. It is scale invariant, so its `P_fa = E[exp(−α x_(k)/σ²)]` cannot depend on `σ²`. Exponentials make `x_(k)` easy through a representation due to Rényi. The smallest of `N` unit exponentials is exponential with mean `1/N`: the minimum of `N` independent exponential waiting times has `N` times the rate. Because the exponential is memoryless, the remaining `N − 1` cells, measured from the minimum, are again independent unit exponentials, so the next gap has mean `1/(N − 1)`, and so on:

    x_(k) = σ² Σ_{i=0}^{k−1} Eᵢ/(N − i),    Eᵢ independent unit exponentials.

Each independent term contributes an MGF factor `(1 + α/(N − i))^{−1}`:

    P_fa = Π_{i=0}^{k−1} (N − i)/(N − i + α).

The module's `os_cfar_pfa` is this product, and `os_cfar_alpha` inverts it by root-finding.

**Example 9.19** (The order-statistic multiplier for k = 12 of 16). The program checks `α` by conditional Monte Carlo over simulated `x_(12)`, and Rényi's representation by comparing means from sorted samples, gap sums and `Σ 1/(N − i)` (and by a Kolmogorov–Smirnov test of the two simulated distributions):

```text
--- Example 9.19: The order-statistic multiplier for k = 12 of 16
alpha = 20.9542 = 13.21 dB (CA-CFAR: 21.9420 = 13.41 dB)
product formula: P_fa = 1.000000e-06
conditional Monte Carlo over x_(12): P_fa = 1.0421e-06 +- 7.1e-08
mean of x_(12): sum 1/(N - i) = 1.2974; Renyi sums 1.2968, sorted samples 1.2975
```

The multiplier, 13.21 dB, is slightly below the CA value because the 12th of 16 cells averages 1.30 times the noise power. The Monte Carlo estimate is within one standard error of 10⁻⁶.

#### Robustness and Its Price

Since `x_(k)` is the `k`-th smallest value, up to `N − k` interferers can sit in the window without touching it: they rise to the top of the ranking. With `k = 12` of 16 that is four. One very strong interferer makes `x_(k)` the `k`-th of the `N − 1` noise cells, so

    P_d → Π_{i=0}^{k−1} (N − 1 − i)/(N − 1 − i + α/(1 + S)).

A larger `k` uses more information and costs less in homogeneous noise, but tolerates fewer interferers.

**Example 9.20** (OS-CFAR against an interferer, and its price). The targets of Example 9.17 behind the OS-CFAR, and both detectors' homogeneous losses at `P_d = 0.9`:

```text
--- Example 9.20: OS-CFAR against an interferer, and its price
25 dB Swerling 1 targets, N = 16, k = 12:
  OS-CFAR P_d alone 0.9182 (Monte Carlo 0.9180), with interferer 0.9058 (Monte Carlo; strong-interferer limit 0.9070)
  CA-CFAR P_d alone 0.9333, with interferer 0.3953
homogeneous CFAR loss at P_d = 0.9: OS 2.93 dB, CA 2.01 dB
```

With the interferer the OS-CFAR keeps 0.906, close to the limit 0.907, while the CA-CFAR falls to 0.395. The price is 0.9 dB of extra loss everywhere (2.93 against 2.01 dB). Judged sports work the same way: the highest and lowest scores are often dropped so that one biased judge cannot move the result. The OS-CFAR keeps a single ranked score, high enough to be stable, low enough that a few outliers sit above it.

#### The Scene Again, and the Median Gate

**Example 9.21** (OS-CFAR on the clutter-edge scene). The scene with the OS-CFAR added, `k = 12`, `α = 20.954`:

```text
--- Example 9.21: OS-CFAR on the clutter-edge scene
 cell   |x|^2 (dB)   CA-CFAR (dB)   OS-CFAR (dB)
  300     19.44         13.39          14.75
  600     20.12         21.79          15.50
  606     19.77         22.13          14.98
 1194     19.98         20.23          17.19
 1500     28.42         27.33          28.26
fixed   : targets found [300, 600, 606, 1194, 1500], false alarms 418
CA-CFAR : targets found [300, 1500], false alarms 0
OS-CFAR : targets found [300, 600, 606, 1194, 1500], false alarms 0
```

The OS-CFAR finds all five with no false alarm. At 600 and 606 the neighbour sits at the top of the ranking and is ignored. At 1194 five reference cells are clutter, one more than can be ignored, so the threshold rises to 17.19 dB, still below the target. Where no neighbour disturbs the window, the OS threshold is the higher one: by 1.36 dB at 300 and 0.93 dB at 1500, where the 30 dB target clears it by only 0.16 dB. That is the homogeneous price of Example 9.20 seen in single cells (0.9 dB on average, more or less in any one window). Automotive radars, which must separate cars in adjacent lanes, commonly use OS-CFAR or its variants.

The python-audio course, Chapter 9, gates a spectrogram with "keep a bin if `|X| > 4 × median|X|`". Squaring is monotonic, so this is `|X|² > 16 × median(|X|²)`: an OS-CFAR with `k = N/2` and `α = 16`. Over very many bins the median of unit exponentials tends to `ln 2` (where `e^{−x} = ½`), and `P_fa` tends to `e^{−16 ln 2} = 2^{−16}`, that course's figure.

**Example 9.22** (The 4 x median gate as an OS-CFAR). The product formula for a finite number of bins:

```text
--- Example 9.22: The 4 x median gate as an OS-CFAR
gate |X| > 4 median|X|  <=>  |X|^2 > 16 x (median of |X|^2): OS-CFAR, k = N/2, alpha = 16
       N     P_fa
      16   1.2236e-03
      64   8.3642e-05
     256   2.5142e-05
    1024   1.7390e-05
    4096   1.5772e-05
  N -> inf: exp(-16 ln 2) = 2^-16 = 1.5259e-05
```

The audio gate takes its median over hundreds of thousands of bins, where the limit holds. As a local CFAR over 16 bins it would leak 80 times more: a 16-cell median is noisier than a 16-cell mean (relative spread 0.36 against 0.25), and the multiplier must grow to compensate (Exercise 9.20).

#### Exercises

**Exercise 9.19.** For `N = 16`, `P_fa = 10⁻⁶`, compute the OS multiplier for `k = 1` and `k = 16`. Why is neither used?

<details><summary>Answer</summary>

For `k = 1`, `P_fa = N/(N + α)`, so `α = N(1/P_fa − 1) = 1.6 × 10⁷` (72.0 dB): the minimum is itself exponential with mean `σ²/16`, far too variable. For `k = 16`, `α = 8.293` (9.19 dB) with a homogeneous loss of 3.06 dB, but any single interferer becomes the maximum and sets the threshold. The useful range is around `k ≈ 3N/4`.

</details>

**Exercise 9.20.** With a 64-cell median (`N = 64`, `k = 32`), what multiplier gives the audio gate's `2^{−16}`, and what factor on `median|X|` is that?

<details><summary>Answer</summary>

`α = 19.45`, so the gate is `|X| > √19.45 × median|X| = 4.410 × median|X|`. The factor 4 is right only for a median over very many bins.

</details>

## 9.4 Clutter

Clutter has so far been a level the CFAR must follow. This sub chapter looks at the echo itself: how strong it is, why power does not help against it, and why its statistics at high resolution break the exponential assumption behind every formula above.

### 9.4.1 Clutter Is an Echo

Clutter is the echo of the radar's own pulse from the ground, sea, rain, birds or chaff. It obeys the radar equation like a target, but it is spread over an area or a volume, and the radar sees all of it that falls into one resolution cell.

#### Surface Clutter and σ⁰

A surface is described by its *normalized radar cross section* `σ⁰`, RCS per unit ground area (m²/m², quoted in dB). Typical values run from below −40 dB for a calm sea at low grazing angle to around −10 dB and above for wooded hills and cities, and depend on frequency, polarization and above all the *grazing angle* `ψ`. At low grazing angle the cell is `R θ_az` wide across range (`θ_az` the azimuth beamwidth in radians) and, along range, the slant depth `cτ/2` stretched by `sec ψ` on the ground:

    σ_c = σ⁰ R θ_az (cτ/2) sec ψ.

This is the *pulse-limited* case; at steep grazing the elevation beam can be shorter than the pulse footprint and sets the cell instead. The module's `area_clutter_rcs` implements this form.

**Example 9.23** (Surface clutter in one resolution cell). `σ⁰ = −20` dB, `R = 10` km, a 1.5° beam, a 1 μs pulse, `ψ ≈ 0`; the rectangle is compared with the annular sector `(θ_az/2)((R + cτ/2)² − R²)` it approximates:

```text
--- Example 9.23: Surface clutter in one resolution cell
sigma0 = -20 dB, R = 10 km, 1.5 deg beam, 1 us pulse (c tau/2 = 149.896 m)
cell area R theta c tau/2 = 39243 m^2 (annular sector 39537 m^2)
sigma_c = 392.4 m^2 = 25.94 dBsm; SCR of a 1 m^2 target = -25.94 dB
```

The cell is 262 m by 150 m, almost 4 hectares (the rectangle is 0.75%, `cτ/(4R)`, smaller than the sector). Ground returning 1% of what a perfect reflector would gives it 392 m², the RCS of a large ship, and a 1 m² target in it has a signal-to-clutter ratio (SCR) of −26 dB. No threshold finds that target; it must first be separated from the clutter, mainly by Doppler, with the cancellers and filter banks of [Chapter 8](08-doppler-processing.md).

#### Volume Clutter: Rain

Rain, snow, chaff and swarms are described by a *volume reflectivity* `η` (m²/m³) and `σ_c = η V_c`. Approximating the beam's cross section by an ellipse with axes `R θ_az` and `R θ_el`,

    V_c ≈ (π/4) R² θ_az θ_el (cτ/2)

(a further factor of about `1/(2 ln 2)` is often included for a Gaussian beam's tapered edges). Raindrops are small compared with the wavelength, so they scatter in the Rayleigh region of [§3.2.2](03-radar-cross-section.md#322-the-three-regions), with RCS `∝ D⁶/λ⁴`. Summed over the drops,

    η = (π⁵/λ⁴) |K|² Z,

with `|K|² ≈ 0.93` for water and `Z = Σ D⁶` per cubic metre, the *radar reflectivity factor*, measured in mm⁶/m³ or dBZ. Marshall and Palmer (1948) tied it to the rain rate `r` in mm/h: `Z ≈ 200 r^{1.6}`.

**Example 9.24** (Rain at S band and at X band). A 1.5° × 1.5° beam, a 1 μs pulse, 20 km range, three rain rates:

```text
--- Example 9.24: Rain at S band and at X band
beam 1.5 x 1.5 deg, 1 us pulse, R = 20 km: V_c = (pi/4) R^2 theta_az theta_el (c tau/2) = 3.2276e+07 m^3
 rain (mm/h)   Z (dBZ)    eta at 3 GHz    sigma_c (dBsm)   eta at 10 GHz   sigma_c (dBsm)
     1.0       23.01     5.708e-10        -17.35       7.047e-08         3.57
     4.0       32.64     5.245e-09         -7.71       6.476e-07        13.20
    16.0       42.28     4.820e-08          1.92       5.951e-06        22.83
```

At S band moderate rain (4 mm/h) gives −7.7 dBsm, below a 1 m² target; at X band the same rain gives +13.2 dBsm, 20.9 dB more, the factor `(10/3)⁴ = 123` of the `λ⁻⁴` law. Long-range surveillance radars therefore use S or L band; weather radars, which must see rain yet cross storms with little attenuation, use S band or C band. X band suits a SAR satellite or a marine radar, which accept the rain penalty for a small antenna and fine resolution. Rain moves with the wind, so unlike ground clutter it has a nonzero mean Doppler and a canceller with its null at zero does not remove it.

#### More Power Does Not Help

A point target's echo falls as `σ/R⁴`. Surface clutter has `σ_c ∝ R`, so its echo falls as `R⁻³`, and

    SCR = σ/σ_c ∝ 1/R.

Transmitter power, antenna gain, wavelength, losses and receiver noise are common to target and clutter and cancel. More power raises both together. The levers against clutter change `σ_c` relative to `σ`: finer range resolution (what pulse compression buys), a narrower beam, and Doppler processing. The comparison with noise is instructive. Against noise the radar fights a fixed floor, and every decibel of transmitted energy is a decibel gained. Against clutter it fights its own echo, like a driver in fog whose headlights light up the fog as brightly as the road: full beam does not help, and the cure is to aim the light better.

**Example 9.25** (Signal-to-clutter ratio does not depend on power). The S-band radar of [Chapter 1](01-radar-equation.md) (1 MW, 40 dBi, 3 GHz, 1 MHz, noise figure 3 dB, losses 6 dB), a 1 m² target over ground with `σ⁰ = −20` dB; SNR and clutter-to-noise ratio (CNR) from `radar_equation_snr`:

```text
--- Example 9.25: Signal-to-clutter ratio does not depend on power
S-band radar of Chapter 1: 1 MW, 40 dBi, 3 GHz, 1 MHz, F = 3 dB, L = 6 dB; sigma0 = -20 dB, 1.5 deg, 1 us
  R (km)   SNR 1 m^2 (dB)   CNR (dB)   SCR (dB)
      5        74.03         96.96    -22.93
     10        61.99         87.93    -25.94
     20        49.95         78.90    -28.95
     40        37.91         69.87    -31.96
     80        25.87         60.84    -34.97
10 MW at 10 km: SNR 71.99 dB, SCR -25.94 dB (unchanged)
```

Per doubling of range the SNR falls 12.04 dB, the CNR 9.03 dB and the SCR 3.01 dB. The target is far above the noise at every range and below the clutter at every range, and ten times the power changes only the SNR. The CNR of 88 dB at 10 km is what clutter suppression must remove, far beyond the cancellers of [§8.2.2](08-doppler-processing.md#822-moving-clutter-and-the-improvement-factor) (at this radar's 3 GHz, a 0.15 m/s spread is `σ_f = 3.0` Hz, for which the two- and three-pulse cancellers give about 37.5 and 72 dB, Exercise 8.11). Real surveillance radars combine Doppler filtering, clutter maps, sensitivity–time control (lower gain at short range) and an upward-tilted beam, and run the CFAR on what is left. The model is simplified: the horizon and multipath ([§2.4.1](02-antennas-propagation.md#241-the-radar-horizon), [§2.4.2](02-antennas-propagation.md#242-multipath-lobing)) cut clutter off at long range, and `σ⁰` falls steeply at very low grazing angles.

#### Exercises

**Exercise 9.21.** For the clutter of Example 9.23, at what range does a 1 m² target's SCR reach −20 dB?

<details><summary>Answer</summary>

`SCR ∝ 1/R`, so `R = 10 km × 10^{(−25.94 + 20)/10} = 2.55` km, though closer in the grazing angle and `σ⁰` grow, so the law is optimistic there.

</details>

**Exercise 9.22.** By how much does the SCR improve if pulse compression refines the range resolution from 150 m to 15 m? In rain, how does the SCR change when the range doubles?

<details><summary>Answer</summary>

Both surface and volume clutter scale with `cτ/2`, so the SCR improves by 10.00 dB against both. In rain `σ_c ∝ R²`, so the SCR falls 6.02 dB per doubling, twice as fast as over ground.

</details>

### 9.4.2 Heavy-Tailed Clutter

Every CFAR formula so far assumed an exponential square-law background, Rayleigh in amplitude. That holds when many comparable scatterers share a cell. At high resolution, and over the sea at low grazing angle, it fails, and the tails become much heavier.

#### Weibull Clutter

Shrink the resolution cell, as pulse compression does, and fewer scatterers share it; over the sea a few are breaking crests whose echoes are briefly very strong, the *sea spikes* radar operators know. The Rayleigh tail, falling as `e^{−a²}`, underestimates them by orders of magnitude. An empirical model is the *Weibull* distribution, with amplitude tail

    P(A > a) = exp(−(a/b)^c),

shape `c` and scale `b`: `c = 2` is Rayleigh, `c < 2` heavier. On the square-law output the tail is `exp(−(t/b²)^{c/2})` with mean power `μ = b² Γ(1 + 2/c)`, so in units of the mean

    P(|x|² > μu) = exp(−(u Γ(1 + 2/c))^{c/2}),    T/μ = (ln 1/P_fa)^{2/c} / Γ(1 + 2/c),

the module's `weibull_exceedance` and `weibull_threshold_ratio`. For `c = 1` the threshold grows as the *square* of `ln(1/P_fa)`.

**Example 9.26** (Weibull clutter needs a higher threshold). The `10⁻⁶` thresholds, and a check of the `c = 1` model with a million samples of `radar.weibull_clutter`:

```text
--- Example 9.26: Weibull clutter needs a higher threshold
threshold / mean power for P_fa = 1e-6 on |x|^2:
  Rayleigh (Weibull c = 2)     13.816 = 11.40 dB
  Weibull c = 1                95.434 = 19.80 dB   (+8.39 dB)
10^6 samples of weibull_clutter(c = 1): mean power 1.0026, exceedance of the 1e-3 threshold 23.859: 0.001001
```

At the same mean power and `P_fa`, Weibull `c = 1` clutter needs a threshold 8.39 dB higher than Rayleigh clutter, and a target needs roughly that much more signal. The samples confirm the model's mean and tail.

#### K-Distributed Clutter

The *K distribution* (Jakeman and Pusey 1976) explains the heavy tail with a picture of two time scales. The interference of many small scatterers in a cell changes within milliseconds: that is *speckle*, Gaussian like noise. Its local mean power changes over seconds and tens of metres as long swells tilt and bunch the small waves: that is the *texture*. The model is speckle with a gamma-distributed texture,

    x = √τ · g,    g circular Gaussian of unit power,    τ ~ Gamma(shape ν, mean μ),

like spray thrown up by rain on a lake under a rolling swell: the spray is random, but how much a patch throws depends on whether a crest or a trough is passing. Given `τ` the output is exponential, so the tail is a mixture of exponential tails:

    P(|x|² > t) = ∫₀^∞ e^{−t/τ} p(τ) dτ = (2/Γ(ν)) (νt/μ)^{ν/2} K_ν(2√(νt/μ)),

with `K_ν` the modified Bessel function of the second kind. As `ν → ∞` the texture becomes constant and the clutter Rayleigh; small `ν` is spiky, and measured values for high-resolution sea clutter at low grazing angles commonly fall between about 0.1 and 10. The module draws samples by exactly this recipe:

```python
def k_clutter(nu, size, rng=None, mean_power=1.0):
    rng = np.random.default_rng(0) if rng is None else rng
    texture = rng.gamma(nu, mean_power / nu, size)
    return np.sqrt(texture) * complex_noise(size, 1.0, rng)
```

and `k_clutter_threshold_ratio` finds thresholds by root-finding on the logarithm of the Bessel tail.

**Example 9.27** (K-distributed clutter). The `ν = 1` threshold, checked by integrating the compound form numerically and with a million samples, and the threshold against `ν`:

```text
--- Example 9.27: K-distributed clutter
K, nu = 1: threshold 59.545 = 17.75 dB (+6.34 dB over Rayleigh)
  compound integral of exp(-t/u) over the Exp(1) texture at that t: 1.000000e-06
  10^6 samples of k_clutter(1): exceedance of the 1e-3 threshold 16.935: 0.000959
  nu      threshold (dB re mean)   compound quadrature
    0.5          19.80                1.0000e-06
    1.0          17.75                1.0000e-06
    2.0          15.96                1.0000e-06
    5.0          14.10                1.0000e-06
   20.0          12.40                1.0000e-06
  100.0          11.64                1.0000e-06
```

For `ν = 1` the threshold is 6.34 dB above Rayleigh; the excess shrinks to 2.7 dB at `ν = 5`, 1.0 dB at 20 and 0.24 dB at 100. The sample exceedance is 1.3 standard errors below `10⁻³`. The `ν = 0.5` threshold equals the Weibull `c = 1` one: Exercise 9.23 shows the two tails are identical.

#### What a Rayleigh Design Does in Spiky Clutter

A fixed Rayleigh threshold leaks false alarms in K clutter by orders of magnitude. A CA-CFAR adapts to the mean but assumes the exponential *shape*. If the texture is constant across the window (the swell long compared with the window), CUT and reference share one `τ`, the clutter is locally Gaussian, and scale invariance gives exactly the design `P_fa` for every `τ`. If the texture is independent from cell to cell, conditioning on all the textures gives `Π_i (1 + ατᵢ/(Nτ₀))^{−1}`, and averaging over them

    P_fa = ∫ p(τ₀) [∫ p(τ) (1 + ατ/(Nτ₀))^{−1} dτ]^N dτ₀.

For `ν = 1` the inner integral is `(1/a) e^{1/a} E₁(1/a)`, with `a = α/(Nτ₀)` and `E₁` the exponential integral, which checks the program's quadrature. Real sea clutter lies between the two cases. The same separation of scales appears in the array processing of [§10.4.3](10-phased-arrays.md#1043-estimating-the-covariance), where training cells around the cell under test estimate an interference covariance and must share its statistics for the estimate to be useful.

**Example 9.28** (Rayleigh designs in spiky clutter). For K clutter with `ν = 1`:

```text
--- Example 9.28: Rayleigh designs in spiky clutter
fixed Rayleigh 1e-6 threshold in K (nu = 1) clutter: P_fa = 2.117e-03 (Monte Carlo 2.084e-03), 2117 times too many
CA-CFAR (N = 16, alpha = 21.9420) in K clutter, texture independent from cell to cell: P_fa = 1.494e-03 (Monte Carlo 1.487e-03)
CA-CFAR in K clutter, texture constant over the window: P_fa = 1.0e-06
```

The Rayleigh threshold at the correct mean passes 2,117 times too many false alarms, and the CA-CFAR with independent texture hardly does better, 1,494 times. Following the mean is not enough when the shape is wrong. The cures are to design the multiplier for the actual distribution (Exercise 9.25), to estimate the shape parameter from the data as well as the scale, or to integrate over several scans so that the spikes, which decorrelate in seconds, average out while the target does not. Ship detection in X-band SAR images ([Chapter 12](12-fmcw-sar.md)), where fine resolution makes sea clutter strongly non-Rayleigh, is a standard application of K-distribution thresholds.

#### Exercises

**Exercise 9.23.** Show that K clutter with `ν = 1/2` has the same intensity tail as Weibull clutter with `c = 1`, and give the threshold for `P_fa = 10⁻⁶`.

<details><summary>Answer</summary>

With `ν = 1/2`, `z = 2√(t/(2μ)) = √(2t/μ)` and `(νt/μ)^{1/4} = √(z/2)`. Since `K_{1/2}(z) = √(π/(2z)) e^{−z}` and `Γ(1/2) = √π`, the tail is `(2/√π) √(z/2) √(π/(2z)) e^{−z} = exp(−√(2t/μ))`. Weibull `c = 1` has `μ = 2b²` and intensity tail `exp(−√(t/b²)) = exp(−√(2t/μ))`, the same. The threshold solves `√(2T/μ) = ln 10⁶`: `T = (ln 10⁶)²/2 · μ = 95.43μ` (19.80 dB).

</details>

**Exercise 9.24.** A fixed threshold set for `10⁻⁶` in Rayleigh clutter at the correct mean is used in Weibull `c = 1` clutter. What is `P_fa`?

<details><summary>Answer</summary>

`exp(−(13.8155 × Γ(3))^{1/2}) = exp(−√(2 ln 10⁶)) = 5.213 × 10⁻³`, over 5,000 times the design value: `c = 1` matches the spikier `ν = 1/2`.

</details>

**Exercise 9.25.** Find the CA-CFAR multiplier (`N = 16`) that restores `10⁻⁶` in K clutter with `ν = 1` and texture independent from cell to cell.

<details><summary>Answer</summary>

Solving the double integral of Example 9.28 gives `α = 120.0` (20.79 dB), 7.38 dB above the Gaussian design. The rate is then held, but every target pays for the higher threshold, roughly those 7 dB on top of the 2 dB CFAR loss: spiky clutter can be budgeted for, not designed away.

</details>

## Further reading

- H. M. Finn and R. S. Johnson, *Adaptive detection mode with threshold control as a function of spatially sampled clutter-level estimates*, RCA Review, 1968.
- H. Rohling, *Radar CFAR thresholding in clutter and multiple target situations*, IEEE Transactions on Aerospace and Electronic Systems, 1983.
- E. Jakeman and P. N. Pusey, *A model for non-Rayleigh sea echo*, IEEE Transactions on Antennas and Propagation, 1976.
- J. S. Marshall and W. McK. Palmer, *The distribution of raindrops with size*, Journal of Meteorology, 1948.
- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill, 2001.
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., McGraw-Hill, 2014.
- M. A. Richards, J. A. Scheer and W. A. Holm (eds.), *Principles of Modern Radar: Basic Principles*, SciTech, 2010.
- F. E. Nathanson, *Radar Design Principles: Signal Processing and the Environment*, 2nd ed., McGraw-Hill, 1991.
- K. D. Ward, R. J. A. Tough and S. Watts, *Sea Clutter: Scattering, the K Distribution and Radar Performance*, IET, 2006.
