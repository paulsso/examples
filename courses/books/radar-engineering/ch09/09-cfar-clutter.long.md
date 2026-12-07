# Chapter 9 — CFAR Detection and Clutter

Every chapter so far has ended at a threshold. The radar equation of Chapter 1 delivers a signal-to-noise ratio, Chapter 4 turns that ratio into a probability of detection by comparing a detected sample with a threshold set for a chosen false-alarm probability, and Chapters 5 to 8 raise the ratio with matched filtering, pulse compression and Doppler processing. All of that work assumed one quiet fact: that the radar knows the noise power `σ²` it is setting the threshold against. In a real radar it does not. The receiver warms up, a jammer switches on, rain drifts into the beam, and the ground and the sea return echoes that are thousands of times stronger than the thermal noise in one range cell and absent in the next. A threshold fixed at the factory is wrong almost everywhere.

The cure is to measure the background where the threshold is used. A constant false-alarm rate (CFAR) detector estimates the local noise-plus-clutter power from the cells around the one being tested and scales its threshold with that estimate. Think of judging whether someone in a room is shouting. In a library a raised voice stands out; at a rock concert the same voice is lost. You don't compare the voice with a fixed loudness: you compare it with the loudness of the room. A CFAR detector does the same, cell by cell, thousands of times per pulse.

This chapter derives the cell-averaging CFAR from the exponential statistics of square-law noise, shows why its false-alarm probability does not depend on the noise power, and computes what it costs: the CFAR loss, a few decibels of signal-to-noise ratio paid for not knowing `σ²`. It then shows where cell averaging fails, at clutter edges and next to other targets, and how the order-statistic CFAR repairs most of that damage. The last part turns to clutter itself: echoes from the ground, the sea and rain, which obey the radar equation like a target and so cannot be beaten with transmitter power, and whose statistics in high-resolution radars have tails far heavier than Rayleigh. After this chapter you will be able to design a CA-CFAR or OS-CFAR detector for a given false-alarm probability, predict its loss and its behaviour at an edge or next to an interferer, compute the clutter RCS of a resolution cell, and choose a threshold for Weibull or K-distributed clutter.

The chapter sits between the processing that makes a target stand out (Doppler processing, Chapter 8) and the processing that turns detections into tracks (Chapter 11). The tracker needs a steady, predictable trickle of false alarms; a CFAR detector is what guarantees it. The course module `radar.py` supplies every detector and clutter model used below (`ca_cfar_alpha`, `cfar_threshold`, `os_cfar_alpha`, `area_clutter_rcs`, `k_clutter` and others), the notebook `notebooks/ch09-cfar-clutter.ipynb` plots them, and the program `book/examples/ch09.py` prints and checks every number quoted here.

Two conventions hold throughout. First, the detector works on the *square-law* output `x = |r|²` of a complex baseband sample `r`, and `σ²` denotes the mean of `x` in noise, that is, the total noise power `E|n|²`. Chapter 4 used `σ²` for the variance of each quadrature, so its noise power was `2σ²`; here the factor of 2 is absorbed. Second, the signal-to-noise ratio `S` is the *mean* SNR of the sample being tested: a power ratio (dB is `10 log₁₀` of it), averaged over the target's fluctuation, and measured after whatever coherent processing precedes the detector (matched filtering, pulse compression, a Doppler FFT). It is not a peak value and it includes no noncoherent integration.

## 9.1 Why a Fixed Threshold Fails

A fixed threshold fails for two reasons, one mathematical and one physical. The mathematical reason is that the false-alarm probability depends *exponentially* on the ratio of threshold to noise power, so small errors in the assumed noise power become large errors in the false-alarm rate. The physical reason is that the background is not one number: it changes by tens of decibels across a scene. This sub chapter makes both precise.

### 9.1.1 The Exponential Tail of Square-Law Noise

The square-law detector is the natural partner of a complex receiver: it measures the energy of a sample and discards its phase. This section works out the distribution of its output in noise and shows how sensitive the tail of that distribution is.

#### Square-Law Noise Is Exponential

Complex baseband noise is `n = n_I + i n_Q`, with independent Gaussian quadratures of zero mean. To make the total power `E|n|² = σ²`, each quadrature has variance `σ²/2`. The joint density of the two quadratures is

    p(n_I, n_Q) = (1/(πσ²)) exp(−(n_I² + n_Q²)/σ²).

It depends only on the distance `r = |n|` from the origin, so the density is a circular hill. To get the density of `r`, collect the probability in a thin ring of radius `r` and width `dr`; its area is `2πr dr`, so

    p(r) = (2r/σ²) exp(−r²/σ²),

the Rayleigh density of Chapter 4 (with that chapter's `2σ²` written here as `σ²`). Now change variable to the detected power `x = r²`. Since `dx = 2r dr`, the factor `2r` cancels and

    p(x) = (1/σ²) exp(−x/σ²),    x ≥ 0.

Square-law noise is *exponential*. Its mean is `σ²` and, a special property of the exponential, its standard deviation is also `σ²`. The probability that it exceeds a threshold `T` is the integral of the density from `T` to infinity:

    P_fa = P(x > T) = exp(−T/σ²),    T = σ² ln(1/P_fa).

The tail is a pure exponential with no prefactor, which makes the square law the easiest detector to analyse. It is also, by the Neyman–Pearson argument of Chapter 4, the same test as a threshold on the envelope `r`: since `x = r²`, crossing `T` on the power is crossing `√T` on the envelope. The two detectors differ only in how the outputs of several pulses are added, which does not concern us here.

**Example 9.1** (The square-law threshold for P_fa = 1e-6). For `P_fa = 10⁻⁶` the threshold is `T = σ² ln 10⁶ = 6 ln 10 · σ² = 13.8155 σ²`, or 11.40 dB above the mean noise power. The program checks this, then draws a million complex noise samples with `radar.complex_noise` and counts how many exceed `ln 10³ σ²`, which should be one in a thousand:

```text
--- Example 9.1: The square-law threshold for P_fa = 1e-6
threshold for P_fa = 1e-6: T = ln(1e6) sigma^2 = 13.8155 sigma^2 = 11.40 dB above the mean
10^6 complex noise samples: mean |n|^2 = 1.0011, fraction above ln(1e3) = 6.9078: 1.010e-03 (theory 1.000e-03)
```

The sample mean is 1 to within its standard error of 0.001, and the exceedance is within a third of a standard error (`√(10⁻³/10⁶) = 3.2 × 10⁻⁵`) of 10⁻³. The program also checks that Chapter 4's envelope threshold `5.257σ`, with that chapter's per-quadrature `σ² = 1/2`, squares to the same 13.8155. One number is worth remembering: a threshold 11.4 dB above the mean noise power passes one noise sample in a million.

#### One Decibel Is Seventeen Times

Suppose the threshold has been set for noise power `σ²`, but the true power is `σ'²`. The false-alarm probability becomes

    P_fa' = exp(−T/σ'²) = [exp(−T/σ²)]^{σ²/σ'²} = P_fa^{σ²/σ'²}.

The design value is raised to a power. That power is close to 1 for a small drift, but the base is tiny, so the result moves by orders of magnitude. If the noise rises by 1 dB, `σ'²/σ² = 10^{0.1} = 1.259`, and `P_fa' = (10⁻⁶)^{0.794} = 1.714 × 10⁻⁵`, seventeen times the design value. Written in logarithms the effect is plainer still: `log₁₀ P_fa' = −6/1.259 = −4.77`. A 1 dB error in the noise power is a 26% error in the *exponent*, and the exponent is the number of decades.

A good picture is a ski slope seen on a logarithmic scale. The tail `e^{−x/σ²}` falls by a factor of `e` every `σ²` along the `x` axis, and at `x = 13.8σ²` the skier is far down the slope where each step is a factor of ten. Rescaling the slope by 26% moves the threshold four steps back up the hill.

**Example 9.2** (A fixed threshold when the noise power drifts). The program evaluates `exp(−T/σ'²)` for several drifts, with `T = 13.8155` fixed, and checks each against `P_fa^{σ²/σ'²}`:

```text
--- Example 9.2: A fixed threshold when the noise power drifts
 noise change   P_fa       times the design value
   -1.0 dB     2.795e-08        0.028
   +0.5 dB     4.493e-06         4.49
   +1.0 dB     1.714e-05         17.1
   +2.0 dB     1.638e-04          164
   +3.0 dB     9.837e-04          984
```

Half a decibel multiplies the false alarms by 4.5, three decibels by almost a thousand. The error is not symmetric in its consequences either. A drop of 1 dB cuts the false alarms thirty-fold, which sounds harmless, but it means the threshold now sits 1 dB too high for the real noise, and every weak target pays for that decibel in detection probability. A fixed threshold therefore cannot be "set conservatively" without losing targets. There is no safe side.

The same exponential appeared in Chapter 4 from the other direction: lowering the design `P_fa` by six orders of magnitude, from 10⁻⁶ to 10⁻¹², costs only 2.55 dB of SNR for a steady target. A large change in `P_fa` costs little SNR, and therefore a small change in the effective SNR, here the noise level, changes `P_fa` a great deal. Both statements are the same logarithm read in two directions.

#### Counting False Alarms per Second

A probability of 10⁻⁶ sounds small until it is multiplied by the number of tests. A radar tests every range cell after every pulse (or every range–Doppler cell after every coherent processing interval), so what the operator and the tracker see is the false-alarm *rate*: `P_fa` times the number of tests per second.

**Example 9.3** (False alarms per second for a surveillance radar). Take the S-band surveillance radar of Chapter 1: a 1 μs pulse, so range cells `cτ/2 = 150` m deep, and a PRF of 1 kHz, so an unambiguous range of 150 km. That is 1000 range gates per pulse and 10⁶ tests per second:

```text
--- Example 9.3: False alarms per second for a surveillance radar
1000 range gates x PRF 1000 Hz = 1e+06 threshold tests per second
  design, P_fa = 1e-6 :   1.00 false alarms per second,     3600 per hour
  noise 1 dB high     :  17.14 false alarms per second,    61707 per hour
```

At the design point the display shows one false plot per second, which a tracker (Chapter 11) can absorb: each false plot starts a tentative track that dies when no confirming plot follows. A 1 dB rise in the noise, a 26% increase in the system noise temperature that a warm receiver, a gain drift or the sun near the beam can easily cause, produces 17 per second and more than 60,000 per hour. The tracker spends its time confirming and deleting tracks on noise, and real targets wait. This is why radar designers speak of a constant false-alarm *rate*: the quantity that has to be controlled is operational, and it must be held fixed whatever the noise does.

#### Exercises

**Exercise 9.1.** Chapter 4 set the threshold on the envelope, `T_env = σ_q √(−2 ln P_fa)`, with `σ_q²` the variance of each quadrature. Show that this is the same test as the square-law threshold `T = σ² ln(1/P_fa)` with `σ² = 2σ_q²`, and evaluate `T_env/σ_q` for `P_fa = 10⁻⁶`.

<details><summary>Answer</summary>

Square both sides: `T_env² = 2σ_q² ln(1/P_fa) = σ² ln(1/P_fa) = T`. Since `x = r²` is increasing in `r`, `r > T_env` exactly when `x > T`. For `P_fa = 10⁻⁶`, `T_env/σ_q = √(2 × 13.8155) = 5.2565`, Chapter 4's `5.257σ`, and `T_env²/(2σ_q²) = 13.8155`.

</details>

**Exercise 9.2.** The noise power falls 1 dB below the value the fixed threshold was designed for. Compute the new false-alarm probability, and explain what has been lost.

<details><summary>Answer</summary>

`P_fa' = P_fa^{σ²/σ'²} = (10⁻⁶)^{1.259} = 2.795 × 10⁻⁸`. Nothing is lost in false alarms, but the threshold is now 1 dB higher than it needs to be relative to the noise. A target needs about 1 dB more SNR to reach the same `P_d`, which at a fixed SNR budget costs about 6% of the detection range (the `R⁴` law: `10^{−1/40} = 0.944`).

</details>

**Exercise 9.3.** A 77 GHz automotive radar forms a range–Doppler map of 256 range bins by 128 Doppler bins, 20 times per second. What `P_fa` gives one false alarm per second, and how far above the mean noise power must the square-law threshold sit?

<details><summary>Answer</summary>

The radar tests `256 × 128 × 20 = 655,360` cells per second, so `P_fa = 1/655,360 = 1.526 × 10⁻⁶`. The threshold is `ln(655,360) = 13.393` times the noise power, 11.27 dB. Automotive radars usually accept a higher rate and let the tracker filter, but the arithmetic is the same.

</details>

### 9.1.2 A Background That Changes from Cell to Cell

The first section showed that the threshold must track the noise power closely. This one shows how far the background moves in practice, and states the idea that fixes it.

#### Noise, Jamming, Weather and Clutter

Four things move the background under a radar's threshold. The receiver's own noise drifts with temperature and gain, by a fraction of a decibel to a few decibels. The sun or a hot sky in the beam adds a few decibels more. A noise jammer adds tens of decibels in the directions it covers. And echoes from the environment, called *clutter*, add the most: rain fills range cells for many kilometres with an echo that grows as the fourth power of the radar frequency, and the ground or the sea returns an echo that, for a surveillance radar looking at low elevation, can be 80 or 90 dB above the thermal noise (Example 9.25 computes such a case). The ground echo changes abruptly at a coastline, at the edge of a forest, or behind a ridge that shadows the ground. A boundary of this kind, across which the background power jumps, is a *clutter edge*.

Clutter is the subject of Sub chapter 9.4. For now, one property matters: within a homogeneous patch, clutter from many independent scatterers is, like noise, a sum of many random phasors, and so (by the central limit theorem) a circular complex Gaussian. Its square-law output is exponential, with a mean power that can be very different from the noise power.

The notebook builds a scene that has all the difficulties in miniature, and this chapter returns to it several times. A line of 2000 range cells holds thermal noise of unit power up to cell 1199 and Gaussian clutter 13 dB stronger (a factor of `10^{1.3} = 19.95`) from cell 1200 on. Five steady targets sit in it: 20 dB targets at cells 300, 600 and 606 (two close neighbours), and 1194 (just before the edge), and a 30 dB target at cell 1500 inside the clutter. All SNRs are relative to the thermal noise.

**Example 9.4** (A fixed threshold over a 13 dB clutter region). Set the fixed threshold for `P_fa = 10⁻⁶` in the noise, `T = ln 10⁶ = 13.8155`. In the clutter the background is 19.95 times stronger, so the false-alarm probability there is `exp(−13.8155/19.953)`:

```text
--- Example 9.4: A fixed threshold over a 13 dB clutter region
clutter 13 dB = 19.953 x noise; threshold ln(1e6) = 13.8155: P_fa in clutter = exp(-13.8155/19.953) = 0.5004
scene of 2000 cells, edge at 1200: 0 false alarms in the 1196 clear noise cells, 418 in the 799 clutter cells (expected 399.8 +- 14.1)
all five targets cross: [300, 600, 606, 1194, 1500]
```

Half the clutter cells cross the threshold. The count of 418 is 1.3 binomial standard errors above the expected 399.8, as a random count should be. The fixed threshold does find all five targets, but in a sea of 418 false ones; on a display the clutter region is a solid bar. Note how extreme this is: a 13 dB clutter level is modest (ground clutter is often 40 dB or more above noise), and it already raises the false-alarm probability from 10⁻⁶ to one half. The result is again the exponent: the threshold, measured in units of the local background, has fallen from 13.8 to 0.69.

#### Estimating the Background Where It Is Used

The idea of CFAR follows directly. Since the threshold has to be proportional to the local background power, estimate that power from the data, near the cell being tested, and set the threshold as a multiple of the estimate. The cell being tested is the *cell under test* (CUT). The cells used to estimate the background are its *reference cells*; in a range line they are the cells on either side of it, in a range–Doppler map they form a window around it. If the background is the same in the reference cells as in the CUT (the background is *homogeneous* there), their average estimates the CUT's noise power.

The simplest estimate is the sample mean of `N` reference cells,

    σ̂² = (1/N) Σᵢ yᵢ,

where each `yᵢ` is exponential with mean `σ²`. It is unbiased, and since each `yᵢ` has standard deviation `σ²`, the mean of `N` independent cells has standard deviation `σ²/√N`. Sixteen cells give an estimate with a 25% standard deviation, about 1 dB. The previous section showed that 1 dB is a factor of 17 in `P_fa`, so the estimate is far from good enough to substitute for `σ²` in `T = σ² ln(1/P_fa)`.

The return to the room analogy helps. Your judgement of the room's loudness comes from a few seconds of listening, and a few seconds may happen to be a lull. If you then decide "anyone louder than ten times the room is shouting", you will be fooled in every lull. The cure is to demand more: set the multiplier higher than you would if you knew the true loudness, by just enough to cover the lulls. That is the CA-CFAR of Sub chapter 9.2, and the extra margin is the CFAR loss of Section 9.3.1.

**Example 9.5** (How well N cells estimate the noise power). The sum of `N` unit exponentials is gamma distributed with shape `N` (Section 9.2.2 derives this), so the quantiles of the estimate are gamma quantiles. The program compares them with the 5% and 95% points of 10⁵ simulated estimates made from `radar.complex_noise`:

```text
--- Example 9.5: How well N cells estimate the noise power
   N   rel. std 1/sqrt(N)   5 % and 95 % points (dB re true)   Monte Carlo (10^5)
   4        0.500             -4.67   +2.87                   -4.68   +2.89
  16        0.250             -2.03   +1.59                   -2.02   +1.60
  64        0.125             -0.95   +0.84                   -0.95   +0.85
```

With 4 cells, one estimate in twenty is more than 4.7 dB too low. With 16 cells the 90% range is −2.0 to +1.6 dB, and even 64 cells leave almost ±1 dB. The interval is lopsided because the gamma density is skewed: the sum of a few exponentials is more often a little low than a lot high, which is the worse direction for false alarms. A homogeneous background of a hundred or more cells is rare in practice (a 64-cell window of 150 m cells spans almost 10 km of range), so an adaptive threshold always works with a noisy estimate. The design question is how to set the multiplier so that the false-alarm probability is exactly right *on average over the estimate's fluctuations*.

#### Exercises

**Exercise 9.4.** How many reference cells does a sample-mean estimate need for its standard deviation to equal 0.5 dB, read as the upper deviation `10^{0.05} − 1` of the power?

<details><summary>Answer</summary>

`1/√N = 10^{0.05} − 1 = 0.1220`, so `N = 67.2`: 68 cells. That is 10 km of range at 150 m resolution, far more than a homogeneous patch usually spans, which is why CFAR is designed around a noisy estimate instead of a precise one.

</details>

**Exercise 9.5.** An airport approach radar scans the same airspace every 4 seconds. Instead of averaging neighbouring range cells, it could average the same cell over many scans (a *clutter map*). When is this better than averaging neighbours, and when does it fail?

<details><summary>Answer</summary>

A clutter map works where the background is stationary in time but varies in space: fixed ground clutter behind buildings and hills, whose level changes from cell to cell but not from scan to scan. Averaging over scans then estimates exactly the right cell's background, and clutter edges do no harm. It fails where the background moves, as rain and sea clutter do, and where a slow target stays in one cell for many scans and becomes part of its own background. Approach radars use both: a clutter map for the ground and a range-averaging CFAR for weather.

</details>

**Exercise 9.6.** At what clutter-to-noise ratio does the fixed `10⁻⁶` threshold of Example 9.4 give a false-alarm probability of `10⁻³` in the clutter?

<details><summary>Answer</summary>

Solve `exp(−ln 10⁶/C) = 10⁻³`: `C = ln 10⁶/ln 10³ = 2`, only 3.01 dB. A background twice the design noise turns one false alarm in a million into one in a thousand.

</details>

## 9.2 Cell-Averaging CFAR

The cell-averaging CFAR (CA-CFAR) of Finn and Johnson (1968) multiplies the mean of the reference cells by a constant `α` and compares the CUT with the product. This sub chapter builds the window, derives `α` exactly, and runs the detector on a long noise line and on the clutter-edge scene.

### 9.2.1 The Sliding Window

A CFAR detector is a sliding window: for every cell of a range line it gathers a set of reference cells around the CUT, averages them, and compares. This section describes the window and the role of its guard cells, in the form the course's `cfar_threshold` implements.

#### Cell Under Test, Guard Cells and Reference Cells

Around the CUT the window has three parts. Immediately next to the CUT on each side are `G` *guard cells*, which are skipped. Beyond them are `N/2` reference cells on each side, the *leading* window (earlier, shorter range) and the *lagging* window (later, longer range). The window covers `2(N/2 + G) + 1` cells. With the course's standard choice, `N = 16` and `G = 2`, that is `8 + 2 + 1 + 2 + 8 = 21` cells, and the detector declares a target when

    x_CUT > α Z/N,    Z = Σ_{i=1}^{N} yᵢ.

The course implements this with a convolution, which computes all the window means of a line in one call:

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

The kernel is the window itself: ones over the reference cells, zeros over the guard cells and the CUT, divided by `N`. Because the kernel is symmetric, convolution and correlation coincide, and `mode="valid"` keeps only positions where the whole window fits inside the line. The first and last `N/2 + G` cells have no full window and get `NaN`, so they are never tested; Exercise 9.7 counts them. The `k` branch is the order-statistic CFAR of Section 9.3.3, which sorts the reference cells instead of averaging them.

**Example 9.6** (One cell under test, by hand). Make a line of exactly 21 cells so that only the centre cell, number 10, has a full window. Put the value 2 in the eight leading reference cells, 1 in the eight lagging ones, 30 in the four guard cells and 50 in the CUT. The guard values must not matter; the reference mean is `(8 × 2 + 8 × 1)/16 = 1.5`:

```text
--- Example 9.6: One cell under test, by hand
cells 0-7 (leading reference): 2.0 each; 8-9 guard: 30; 10 CUT: 50; 11-12 guard: 30; 13-20 (lagging): 1.0 each
reference mean (8 x 2 + 8 x 1)/16 = 1.5000; alpha = 21.9420; threshold = 32.9130
cfar_threshold at the CUT: 32.9130; the other 20 cells: 20 NaN
CUT 50 > 32.91: detection = True
```

The module reproduces the hand computation exactly and leaves the other twenty cells untested. The multiplier `α = 21.942` for `N = 16`, `P_fa = 10⁻⁶` is derived in the next section. Note that it is larger than `ln 10⁶ = 13.8`: this is the margin for the estimate's lulls that Section 9.1.2 called for.

#### Why Guard Cells

A target's echo does not fill exactly one range cell. A rectangular pulse of width `τ` passed through its matched filter (Chapter 5) produces a triangle `2τ` wide at the base. Radars commonly sample twice per pulse width, at spacing `τ/2`, to limit the straddle loss, and then a target appears in its own cell and, at reduced power, in its neighbours. A target that falls between two samples splits its energy between them (the straddle loss of Chapter 5). After pulse compression (Chapter 6) the main lobe spans a few cells and range sidelobes spread a little energy further. If any of that energy enters the reference window, the target raises its own threshold. Guard cells keep it out.

**Example 9.7** (A straddled target raises its own threshold). Sample the matched filter's triangle at spacing `τ/2`: the peak cell has amplitude 1 and its two neighbours amplitude ½, a quarter of the power, −6.02 dB. Place such a target, 100 times the mean noise power (20 dB), on a line where every other cell holds exactly the mean noise power 1, so that only the window arithmetic is visible:

```text
--- Example 9.7: A straddled target raises its own threshold
noise-free line at the mean noise level 1, target 100 (20 dB) with neighbours 25 (-6.02 dB)
  guard cells 0 per side: reference mean 4.0000, threshold  87.768 = 19.43 dB, margin +0.57 dB
  guard cells 1 per side: reference mean 1.0000, threshold  21.942 = 13.41 dB, margin +6.59 dB
  guard cells 2 per side: reference mean 1.0000, threshold  21.942 = 13.41 dB, margin +6.59 dB
```

Without guard cells the two neighbours are reference cells, and the mean becomes `(14 × 1 + 2 × 25)/16 = 4`: the target has quadrupled its own background estimate. The threshold climbs 6 dB, from 13.41 to 19.43 dB, and leaves the 20 dB target a margin of 0.57 dB instead of 6.59 dB. With real noise in the CUT and in the reference cells, so thin a margin is easily lost. One guard cell on each side is enough for this target; the course uses two to leave room for compressed-pulse main lobes and for a target that straddles two cells.

Guard cells have a cost. Every guard cell pushes the reference cells further from the CUT, and the further away they are, the less likely they are to share its background. The design is a compromise: as many guard cells as the target's own spread requires, and no more.

#### Exercises

**Exercise 9.7.** For `N = 16` and `G = 2`, how many cells at each end of a line get no threshold? How many of the 2000 cells of the notebook's scene are tested?

<details><summary>Answer</summary>

`N/2 + G = 10` cells at each end, so `2000 − 20 = 1980` cells are tested. The radar handles the ends by extending the line (using cells from beyond the instrumented range) or by switching to a one-sided window there.

</details>

**Exercise 9.8.** Repeat Example 9.7 for a shorter window, `N = 8` reference cells and no guard cells, with `α = 36.987` (the `N = 8` value for `10⁻⁶`). Is the 20 dB target detected?

<details><summary>Answer</summary>

The mean is `(6 × 1 + 2 × 25)/8 = 7`, and the threshold `36.987 × 7 = 258.9` (24.13 dB) is far above the target's 100. The target is lost even without noise. A short window makes each neighbour a larger fraction of the estimate, and needs a larger `α` besides.

</details>

**Exercise 9.9.** Why not simply use many guard cells, say ten on each side, to be safe?

<details><summary>Answer</summary>

The reference cells would then be 11 to 18 cells (1.6 to 2.7 km at 150 m) from the CUT. The CFAR rests on the assumption that the reference cells share the CUT's background, and that assumption weakens with distance: a clutter edge or a rain boundary between them and the CUT makes the estimate wrong. Guard cells should cover the target's spread (main lobe plus straddle), not more.

</details>

### 9.2.2 The False-Alarm Probability of CA-CFAR

The threshold `αZ/N` is itself random, so the false-alarm probability is an average over the possible values of `Z`. This section computes that average exactly and finds that the noise power drops out of it.

#### The Gamma Distribution of the Reference Sum

In homogeneous noise the `N` reference cells are independent exponentials of mean `σ²`. Their sum `Z` has a density we could find by convolving `N` exponentials, but the *moment generating function* (MGF) gets there faster, and it is also the quantity the false-alarm calculation needs. For one exponential `y` of mean `σ²` and any `s > −1/σ²`,

    E[e^{−sy}] = ∫₀^∞ e^{−sy} (1/σ²) e^{−y/σ²} dy = 1/(1 + sσ²).

The MGF of a sum of independent variables is the product of their MGFs, so

    E[e^{−sZ}] = (1 + sσ²)^{−N}.

This is the MGF of the *gamma distribution* with shape `N` and scale `σ²`, whose density is

    p(Z) = Z^{N−1} e^{−Z/σ²} / (Γ(N) σ^{2N}),

with mean `Nσ²` and variance `Nσ⁴`. (For integer `N` this is also called the Erlang distribution; it is the waiting time for the `N`-th event of a Poisson process.) The sample mean `Z/N` therefore has mean `σ²` and standard deviation `σ²/√N`, as used in Example 9.5.

**Example 9.8** (The reference sum is gamma distributed). The program sums 16 unit-power square-law noise samples 10⁵ times and checks the mean and variance, then integrates the gamma density times `e^{−sZ}` numerically at the value `s = α/N` the next topic needs, and compares with `(1 + s)^{−N}`:

```text
--- Example 9.8: The reference sum is gamma distributed
Z = sum of 16 unit exponentials, 10^5 samples: mean 15.9953 (N = 16), variance 15.886 (N = 16)
E[exp(-sZ)] at s = alpha/N = 1.371374: quadrature 1.000000e-06, (1 + s)^-N = 1.000000e-06
```

Mean and variance are both 16 to sampling accuracy. The quadrature and the closed form agree, and both equal 10⁻⁶: that is not a coincidence, as the next topic shows.

#### Averaging the Conditional Tail

Fix the reference sum at some value `Z`. The CUT holds noise only (that is what "false alarm" means), so it is exponential with mean `σ²`, and its probability of crossing the threshold `αZ/N` is the exponential tail of Section 9.1.1:

    P(x > αZ/N | Z) = exp(−αZ/(Nσ²)).

This is the false-alarm probability *conditional* on the estimate: small when the estimate happens to be high, large when it is low. The unconditional probability averages it over the gamma distribution of `Z`. That average is the MGF at `s = α/(Nσ²)`:

    P_fa = E[exp(−αZ/(Nσ²))] = (1 + (α/(Nσ²))σ²)^{−N} = (1 + α/N)^{−N}.

The noise power has cancelled. It appeared once in the conditional tail (the CUT's scale) and once in the MGF (the reference cells' scale), and because both share the same `σ²` the two cancel. The false-alarm probability depends only on `α` and `N`, so it is the same at any noise level: the detector has a constant false-alarm rate. That is the property Finn and Johnson (1968) built their detector around, and it is exact, not an approximation for large `N`. Inverting the formula gives the multiplier for a desired `P_fa`:

    α = N (P_fa^{−1/N} − 1).

The course's `ca_cfar_alpha` is this one line:

```python
def ca_cfar_alpha(n_ref, pfa):
    n = np.asarray(n_ref, dtype=float)
    return n * (np.asarray(pfa, dtype=float) ** (-1.0 / n) - 1.0)
```

A second way to see the cancellation is by units. The test `x > αZ/N` compares two powers. If the whole scene is multiplied by any constant (a gain change, a jammer that raises everything uniformly), both sides scale by that constant and every decision stays the same. A test that is invariant to a scale change cannot have a false-alarm probability that depends on the scale. The fixed threshold `x > T` lacks this invariance because `T` is an absolute power.

**Example 9.9** (The CA-CFAR multiplier for N = 16). The program computes `α` for `N = 16` and `P_fa = 10⁻⁶`, and checks it twice by simulation. The first check draws 10⁶ gamma-distributed noise estimates and averages the conditional tail `exp(−αZ/N)` over them, which measures a probability of 10⁻⁶ without needing 10⁸ trials (this trick, averaging an exact conditional probability instead of counting rare events, is called *conditional Monte Carlo*). The second runs the full detector at `P_fa = 10⁻³`, where direct counting is cheap, at two noise powers 20 dB apart, and compares it with a fixed threshold set for unit noise:

```text
--- Example 9.9: The CA-CFAR multiplier for N = 16
alpha = N(P_fa^(-1/N) - 1) = 21.9420 = 13.41 dB; known noise: ln(1/P_fa) = 13.8155 = 11.40 dB
ca_cfar_pfa(alpha, 16) = 1.000000e-06
conditional Monte Carlo, 10^6 noise estimates: P_fa = 9.920e-07 +- 2.2e-08
direct count, 400000 trials, alpha = 8.6388 (P_fa = 1e-3), versus a fixed threshold ln(1e3) set for unit noise:
  noise power   1.0 ( 0 dB): CA-CFAR P_fa = 1.017e-03, fixed threshold P_fa = 1.050e-03
  noise power 100.0 (20 dB): CA-CFAR P_fa = 1.060e-03, fixed threshold P_fa = 9.334e-01
```

The multiplier is 13.41 dB, 2.01 dB above the 11.40 dB a radar that knew `σ²` would use. The conditional Monte Carlo estimate is within half a standard error of 10⁻⁶. In the direct count the CA-CFAR gives 10⁻³ to within about one standard error (`5 × 10⁻⁵`) at both noise levels, while the fixed threshold goes from 10⁻³ to 0.93 when the noise rises 20 dB. That last line is the whole case for CFAR in one row.

#### The Limit of Many Reference Cells

How does `α` depend on `N`? Write `η = ln(1/P_fa)` for the known-noise threshold. Then `P_fa^{−1/N} = e^{η/N}`, and

    α = N(e^{η/N} − 1) = η (1 + η/(2N) + η²/(6N²) + …).

As `N → ∞` the multiplier falls to `η`, and the formula `(1 + α/N)^{−N}` tends to `e^{−α}`, the false-alarm probability of a known noise level. This is the familiar limit `(1 + a/N)^N → e^a`, and it makes sense: with infinitely many reference cells the estimate is exact. For finite `N` the excess `α/η = (e^{η/N} − 1)/(η/N)` is greater than 1, and for large `N` it is about `1 + η/(2N)`: the excess in dB halves when `N` doubles.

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

Four reference cells need a threshold 9.5 dB higher than known noise would; 16 cells need 2 dB; 256 cells need 0.12 dB. From 16 cells on, each doubling of `N` roughly halves the excess, as the expansion predicted. The excess is not just a property of the threshold: Section 9.3.1 shows that it is, almost exactly, the SNR a fluctuating target loses to the CFAR.

#### Exercises

**Exercise 9.10.** Derive `P_fa = (1 + α/N)^{−N}` directly from the gamma density of `Z`, without the MGF shortcut, and show that it tends to `e^{−α}` as `N → ∞`.

<details><summary>Answer</summary>

`P_fa = ∫₀^∞ e^{−αZ/(Nσ²)} Z^{N−1} e^{−Z/σ²}/(Γ(N)σ^{2N}) dZ`. Combine the exponentials into `e^{−Z(1 + α/N)/σ²}` and substitute `u = Z(1 + α/N)/σ²`: the integral becomes `(1 + α/N)^{−N} ∫₀^∞ u^{N−1} e^{−u} du/Γ(N) = (1 + α/N)^{−N}`. For the limit, `ln(1 + α/N)^{−N} = −N(α/N − α²/(2N²) + …) = −α + α²/(2N) − … → −α`.

</details>

**Exercise 9.11.** Compute `α` for `N = 32` at `P_fa = 10⁻⁶`, in linear units and in dB, and give its limit for large `N`.

<details><summary>Answer</summary>

`α = 32(10^{6/32} − 1) = 17.278`, which is 12.37 dB. The limit is `ln 10⁶ = 13.816` (11.40 dB). The excess, 0.97 dB, is half of the 2.01 dB for `N = 16`.

</details>

**Exercise 9.12.** Near the end of a line only one side of the window is available, so the detector averages 8 cells but, by mistake, keeps the `N = 16` multiplier `α = 21.942`. What false-alarm probability results?

<details><summary>Answer</summary>

`P_fa = (1 + 21.942/8)^{−8} = 2.597 × 10⁻⁵`, 26 times the design value. The multiplier must match the number of cells actually averaged: `α = 36.987` for 8 cells.

</details>

### 9.2.3 A CA-CFAR on a Range Line

The formula for `P_fa` assumed independent reference cells and a CUT that is not one of them. A sliding detector reuses each cell many times, as a reference for some CUTs and as the CUT itself once. This section checks that the formula still holds for the sliding detector, then runs it on the clutter-edge scene.

#### Measuring the False-Alarm Rate

In a sliding window, neighbouring decisions share most of their reference cells, so they are correlated: if a run of cells happens to be low, several neighbouring CUTs all see a low estimate. Correlation does not change the probability of each individual decision, which only involves one CUT and its own window, so the *expected* number of false alarms is still `P_fa` times the number of cells tested. It only makes the count fluctuate slightly more than a Poisson count would, and at `P_fa = 10⁻³` the effect is small.

**Example 9.11** (A sliding CA-CFAR on two million noise cells). The program generates `2²¹ = 2,097,152` cells of unit complex noise, square-law detects them, runs `cfar_threshold` with 8 + 8 reference and 2 + 2 guard cells at `α = 8.6388` (the `N = 16` value for `P_fa = 10⁻³`), and counts crossings:

```text
--- Example 9.11: A sliding CA-CFAR on two million noise cells
2097152 cells, 8 + 8 reference and 2 + 2 guard cells: 2097132 cells tested (20 at the ends)
alpha = 8.6388 for P_fa = 1e-3: 2154 false alarms, P_fa = 1.0271e-03 (expected 2097 +- 46)
```

The measured `1.0271 × 10⁻³` is 1.24 Poisson standard errors above the design value, well within the three-standard-error tolerance the program checks. The module, the formula and the sliding geometry agree. Notice that nothing in the program told the detector what the noise power was.

#### A Scene with a Clutter Edge

Now run the detector on the scene of Section 9.1.2 and compare it with the fixed threshold. The table lists, for each target cell, the detected power and the two thresholds, all in dB relative to the thermal noise:

**Example 9.12** (Fixed threshold and CA-CFAR on the clutter-edge scene). With `N = 16`, `G = 2` and `α = 21.942`:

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

The CA-CFAR removes all 418 false alarms: in the clutter its threshold rose with the clutter, as designed. It finds the isolated target at 300, whose threshold (13.39 dB) is just where `α = 13.41 dB` above unit noise puts it, and the 30 dB target in the clutter, whose threshold has risen to 27.33 dB, 13 dB above the noise-region value. But it loses three targets that the fixed threshold found.

The two neighbours at 600 and 606 are six cells apart. With two guard cells, cell 606 sits in the lagging reference window of 600 (cells 603 to 610), and cell 600 sits in the leading window of 606. Each target's 20 dB of power enters the other's average and lifts its threshold above 21 dB; each masks the other. The target at 1194 is six cells from the clutter edge, so five of its eight lagging reference cells lie in the 13 dB clutter; its estimate is pulled up by the clutter, and its threshold (20.23 dB) sits just above it. The program checks both explanations by recomputing the two thresholds by hand from the listed reference cells.

The CA-CFAR has traded a flood of false alarms for three missed targets. That trade is the subject of the next sub chapter, which measures it and then reduces it.

#### Exercises

**Exercise 9.13.** In Example 9.11, what is the expected number of false alarms and its Poisson standard error? How many standard errors from the expectation is the observed 2154?

<details><summary>Answer</summary>

The expectation is `10⁻³ × 2,097,132 = 2097.1`, with standard error `√2097.1 = 45.8`. The observed 2154 is `(2154 − 2097.1)/45.8 = 1.24` standard errors high, an ordinary fluctuation.

</details>

**Exercise 9.14.** Estimate the CA-CFAR threshold at cell 600 of Example 9.12 by assuming that 15 of its reference cells hold exactly the mean noise power and one holds the target at 606, whose detected power is 19.77 dB (94.8). Compare with the actual 21.79 dB.

<details><summary>Answer</summary>

The mean is `(15 + 94.8)/16 = 6.863`, and the threshold `21.942 × 6.863 = 150.6`, or 21.78 dB, within 0.01 dB of the actual value (the noise cells' fluctuations happen nearly to cancel here). The target at 600 (20.12 dB) is below it. One 20 dB interferer in a 16-cell window raises the threshold by about `10 log₁₀ 6.9 = 8.4` dB.

</details>

## 9.3 The Price of Adaptivity: CFAR Loss, Masking and Order Statistics

A CFAR detector buys its constant false-alarm rate with two currencies. In a homogeneous background it pays a few decibels of SNR, because its threshold must cover the estimate's fluctuations. In a non-homogeneous background it can pay far more, because other targets and clutter edges corrupt the estimate. This sub chapter computes both costs for the Swerling 1 target and then introduces the order-statistic CFAR, which pays a little more in the first currency to pay much less in the second.

### 9.3.1 CFAR Loss

The CFAR loss is the extra mean SNR a target needs behind a CFAR detector to reach the same detection probability as with a known noise level. For the Swerling 1 target of Chapter 3 it has a closed form.

#### A Swerling 1 Target with Known Noise

A Swerling 1 target (Chapter 3) has a radar cross section that fluctuates from scan to scan with an exponential density. Its echo is then itself a circular complex Gaussian: a sum of many random scatterer phasors, like the noise. Signal plus noise is therefore a circular Gaussian with power `σ²(1 + S)`, where `S` is the target's mean SNR, and its square-law output is exponential with mean `σ²(1 + S)`. The detection probability is the same exponential tail as the false-alarm probability, with a larger mean:

    P_d = exp(−T/(σ²(1 + S))) = [exp(−T/σ²)]^{1/(1+S)} = P_fa^{1/(1+S)}.

Taking logarithms, `ln P_d = ln P_fa/(1 + S)`, so the SNR needed for a given pair `(P_d, P_fa)` is

    1 + S = ln P_fa / ln P_d.

**Example 9.13** (A Swerling 1 target with a known noise level). For `P_d = 0.9` and `P_fa = 10⁻⁶`, `1 + S = (−13.8155)/(−0.10536) = 131.13`. The program checks the result against an exponential tail and the module's `swerling_detection_probability`, and against the steady (Swerling 0) target of Chapter 4, found by root-finding on the Rice-distribution tail:

```text
--- Example 9.13: A Swerling 1 target with a known noise level
P_d = 0.9, P_fa = 1e-6: 1 + S = ln P_fa / ln P_d = 131.1261, S = 130.1261 = 21.14 dB
steady (Swerling 0) target: 13.18 dB; fluctuation costs 7.96 dB
```

A Swerling 1 target needs 21.14 dB for 90% detection, almost 8 dB more than a steady one. The reason is that an exponential RCS spends much of its time well below its mean: the probability that it is below a tenth of its mean is `1 − e^{−0.1} = 9.5%`, and in those scans the target is essentially invisible. To be seen 90% of the time it needs a mean far above the threshold. This is the baseline. Every CFAR loss below is measured against 21.14 dB.

#### Swerling 1 behind a CA-CFAR

Behind a CA-CFAR the CUT holds the target, so it is exponential with mean `σ²(1 + S)`, while the reference cells still hold noise only. Conditional on `Z` the detection probability is `exp(−αZ/(Nσ²(1 + S)))`, and averaging over `Z` with the MGF gives the false-alarm formula with `α` replaced by `α/(1 + S)`:

    P_d = (1 + α/(N(1 + S)))^{−N}.

Setting `P_d` to the required value and solving, using `α/N = P_fa^{−1/N} − 1`:

    1 + S = (P_fa^{−1/N} − 1)/(P_d^{−1/N} − 1).

The CFAR loss is the ratio of this `S` to the known-noise `S`, in dB. The module's `cfar_swerling1_required_snr` evaluates both forms, and `ca_cfar_loss_db` returns their ratio.

**Example 9.14** (CFAR loss against the number of reference cells). For `P_d = 0.9`, `P_fa = 10⁻⁶`. The program checks each closed-form SNR against a numerical root of the `P_d` formula, and the `N = 16` value with 2 × 10⁵ simulated Swerling 1 targets and noise windows:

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

Sixteen reference cells cost 2.01 dB, and doubling `N` roughly halves the loss: 4.27, 2.01, 0.97, 0.48 dB. The Monte Carlo detection probability at 23.15 dB is 0.9013, within two standard errors (`√(0.09/(2 × 10⁵)) = 6.7 × 10⁻⁴`) of 0.9. Two decibels is a real price. By the `R⁴` law of Chapter 1 it is 11% of the detection range, `10^{−2.01/40} = 0.891`, or the same as cutting the transmitter power by 37%.

#### The Loss Is the Threshold Excess

The table of CFAR losses looks very like the table of threshold excesses in Example 9.10: 9.45 against 9.48, 2.01 against 2.01. That is no accident. For a high detection probability, `ζ = ln(1/P_d)` is small (0.105 for `P_d = 0.9`), so `P_d^{−1/N} − 1 = e^{ζ/N} − 1 ≈ ζ/N`. Then

    1 + S_CA ≈ (N/ζ)(e^{η/N} − 1) = α/ζ,    1 + S_known = η/ζ,

and for `S ≫ 1` the ratio of the two SNRs is

    CFAR loss ≈ α/η = (e^{η/N} − 1)/(η/N).

The CFAR loss is approximately the factor by which the CFAR threshold exceeds the known-noise threshold. This gives a useful way to think about it: the CFAR raises its threshold by `α/η`, and the target must rise by the same factor to keep its detection probability. For large `N`, `α/η ≈ 1 + η/(2N)`, and in dB

    CFAR loss ≈ 10 log₁₀(e) · η/(2N) = 4.343 η/(2N) dB,

which for `P_fa = 10⁻⁶` (`η = 13.8`) is `30/N` dB. That is the "doubling `N` halves the loss" rule in closed form.

**Example 9.15** (The CFAR loss is almost the threshold excess). The program compares the exact loss, the threshold excess `α/η` and the `30/N` rule:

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

The threshold excess matches the exact loss to 0.03 dB for every `N`. The `30/N` rule is good from about 32 cells on and underestimates for short windows, where `η/N` is not small. The approximation `α/η` also shows why the loss hardly depends on `P_d`: `P_d` entered only through `ζ`, which cancelled. Exercise 9.16 confirms that the loss at `P_d = 0.5` is almost the same.

#### Exercises

**Exercise 9.15.** What is the smallest `N` that keeps the CA-CFAR loss for a Swerling 1 target below 1 dB at `P_d = 0.9`, `P_fa = 10⁻⁶`?

<details><summary>Answer</summary>

`N = 32`, with a loss of 0.971 dB; `N = 31` gives 1.003 dB. The `30/N` rule predicts `N = 30`, close but slightly optimistic, as Example 9.15 showed for short windows.

</details>

**Exercise 9.16.** Compute the CFAR loss for `N = 16`, `P_fa = 10⁻⁶` at `P_d = 0.5`, and explain why it is so close to the value at `P_d = 0.9`.

<details><summary>Answer</summary>

The loss is 2.00 dB (2.01 dB at `P_d = 0.9`). With `ζ = ln 2 = 0.693`, `e^{ζ/N} − 1 = 0.0443`, still close to `ζ/N = 0.0433`, so the loss is still close to `α/η`, which does not involve `P_d`.

</details>

**Exercise 9.17.** Derive the large-`N` rule for `P_fa = 10⁻⁸`, and compare it with the exact loss at `N = 64` and `P_d = 0.9`.

<details><summary>Answer</summary>

`10 log₁₀(e) · ln(10⁸)/2 = 4.343 × 18.42/2 = 40.0`, so the loss is about `40/N` dB: 0.63 dB at `N = 64`. The exact value is 0.64 dB. A lower false-alarm probability raises the loss because the threshold sits further out on the tail, where the estimate's fluctuations matter more.

</details>

### 9.3.2 Masking: Few Cells, Interferers and Clutter Edges

The loss of the previous section is the price of the CFAR in the best case: a homogeneous background. This section examines three ways the background departs from that ideal: too few cells, another target in the window, and a clutter edge.

#### Few Reference Cells

Why does a 4-cell window cost 9.45 dB? Because its estimate is often badly low, and the multiplier must be large enough that even those draws give the right false-alarm probability on average. The whole cost of a short window is in the left tail of the gamma distribution.

**Example 9.16** (Few reference cells: the estimate's bad draws). The program computes, from the gamma distribution and by simulation, the probability that the `N`-cell estimate is below half the true noise power or above twice it:

```text
--- Example 9.16: Few reference cells: the estimate's bad draws
   N   P(estimate < half the noise)   P(estimate > twice)   alpha (dB)   Monte Carlo P(< half)
   4           1.429e-01                4.238e-02         20.88         1.424e-01
  16           8.231e-03                6.599e-04         13.41         8.385e-03
  64           4.144e-07                1.431e-10         11.88         0.000e+00
```

With 4 cells, one estimate in seven is less than half the noise power. With such an estimate the conditional false-alarm probability at `α = 1` would be enormous, so `α` must be 122 (20.88 dB), 9.5 dB above the known-noise threshold, to keep the average at 10⁻⁶. With 16 cells the bad draws are 17 times rarer and the multiplier is 13.41 dB; with 64 cells they essentially never happen (the simulation's 2 × 10⁵ draws, expecting 0.08 cases, saw none). The program also checks the `N = 4` value against the closed form `1 − e^{−2}(1 + 2 + 2 + 4/3)` for the probability that a sum of four unit exponentials is below 2. A 9.4 dB loss is more than most noncoherent integration schemes gain, so short windows are used only where the background changes too fast for anything longer.

#### A Second Target in the Window

Long windows fail differently. The more cells a window has, the more likely one of them contains another target. Suppose one reference cell holds a Swerling 1 interferer of mean SNR `I`, so that cell is exponential with mean `σ²(1 + I)`, while the other `N − 1` hold noise. The MGF of the reference sum is now a product of `N − 1` noise factors and one interferer factor, and the same averaging gives

    P_d = (1 + α/(N(1 + S)))^{−(N−1)} · (1 + α(1 + I)/(N(1 + S)))^{−1}.

The second factor is the damage: for a strong interferer `α(1 + I)/(N(1 + S))` is of order `α/N` times the ratio of the two targets' powers, which is not small. The module's `ca_cfar_pd_swerling1` takes the interferer as an optional argument.

**Example 9.17** (Two Swerling 1 targets in one window). Two targets of equal mean SNR, 25 dB, close enough that each is in the other's reference window. The program evaluates the formula, checks it by integrating over the interferer cell's exponential power numerically, and simulates 2 × 10⁵ trials:

```text
--- Example 9.17: Two Swerling 1 targets in one window
both targets 25 dB (mean SNR 316.2), N = 16, P_fa = 1e-6:
  CA-CFAR P_d alone 0.9333, with the other in its window 0.3953 (Monte Carlo 0.3945)
```

Alone, each target is detected 93% of the time. Together, each is detected only 40% of the time: the two targets mask each other. The intuition is in the arithmetic of Exercise 9.14. One equal-power interferer adds about `S/N` to the mean of the reference cells, which for `S = 316` and `N = 16` is 20 times the noise; the threshold rises by a factor of about 20, and the target, which was 316 times the noise, is now only 16 times the raised background on average. That is the clutter-edge scene's 600 and 606 again, in closed form. Two aircraft in formation, a ship and its wake, or a car and the car next to it on a motorway are everyday cases.

#### Clutter Edges

A clutter edge is a set of interferers all at once. Suppose half of the CUT's reference window (`N/2` cells) lies in clutter of power `C` times the noise, while the CUT itself is on the clear side. Each clutter cell multiplies the MGF by `(1 + αC/(N(1 + S)))^{−1}`, so

    P_d = (1 + α/(N(1 + S)))^{−N/2} · (1 + αC/(N(1 + S)))^{−N/2}.

Now put the CUT on the clutter side, with half of its window clear. The CUT holds clutter of power `C`, the reference holds `N/2` cells of power 1 and `N/2` of power `C`, and

    P_fa = (1 + α/(NC))^{−N/2} · (1 + α/N)^{−N/2}.

The first factor is the trouble: the clear cells drag the estimate down, and the clutter in the CUT crosses the lowered threshold. An edge does damage on both sides: targets on the clear side are masked, and the first clutter cells beyond the edge leak false alarms.

**Example 9.18** (A target beside a clutter edge). With `C` = 13 dB as in the scene and a 20 dB Swerling 1 target:

```text
--- Example 9.18: A target beside a clutter edge
Swerling 1 target of 20 dB, clutter 13 dB above noise in half the window:
  P_d in homogeneous noise 0.8059; beside the edge 0.1319 (Monte Carlo 0.1310)
  clutter cell whose window is half clear: P_fa = 5.876e-04 (conditional Monte Carlo 5.842e-04), 588 times the design value
```

Beside the edge the target's detection probability falls from 0.81 to 0.13, and a clutter cell next to the edge has a false-alarm probability 588 times the design value. Both closed forms agree with simulation. A radar scanning a coastline therefore sees a line of false alarms along the shore and misses boats just offshore, which is exactly the behaviour CA-CFAR is known for.

Variants of the CA-CFAR address one side or the other. The *greatest-of* CFAR (GO-CFAR) averages the leading and lagging halves separately and uses the larger, which keeps the false alarms down at an edge; the *smallest-of* CFAR (SO-CFAR) uses the smaller, which resists an interferer in one half. Each fixes one failure and worsens the other. The next section takes a different approach.

#### Exercises

**Exercise 9.18.** Generalize the interferer formula to `m` interferers of mean SNR `I`, and evaluate it for two 25 dB interferers in the window of a 25 dB target.

<details><summary>Answer</summary>

Each interferer contributes one factor `(1 + α(1 + I)/(N(1 + S)))^{−1}` and each noise cell one factor `(1 + α/(N(1 + S)))^{−1}`, so `P_d = (1 + α/(N(1 + S)))^{−(N−m)} (1 + α(1 + I)/(N(1 + S)))^{−m}`. With `m = 2`, `I = S = 316.2`: `P_d = 0.1674` (the program's Monte Carlo gives 0.1678). Three targets in a cluster are each detected one time in six.

</details>

**Exercise 9.19.** Explain why the greatest-of CFAR reduces the false alarms at a clutter edge, and why it makes the masking of Example 9.17 no better.

<details><summary>Answer</summary>

At the edge, the half window in clutter has the larger mean, and GO-CFAR uses it, so a clutter CUT is compared with a clutter estimate and the false-alarm leak of Example 9.18 disappears. An interferer, though, also raises the mean of the half it sits in, and GO-CFAR picks precisely that half, so the target is masked at least as badly as with CA-CFAR. GO-CFAR also has a somewhat larger loss in homogeneous noise, because it uses only `N/2` cells at a time.

</details>

**Exercise 9.20.** Repeat Example 9.17 with a weaker interferer, 10 dB, in the window of the 25 dB target. How much of the masking remains?

<details><summary>Answer</summary>

`P_d = 0.8948`, against 0.9333 alone. A 10 dB interferer adds about `10/16` of the noise to the estimate (0.4 dB at the threshold), so masking matters only when the interferer is strong compared with `N` times the noise.

</details>

### 9.3.3 Order-Statistic CFAR

Rohling (1983) proposed a detector that does not average the reference cells but ranks them, and sets the threshold from one of the ranked values. This section derives its false-alarm probability, measures its robustness and its price, and connects it with a gate used in audio processing.

#### Ranking the Reference Cells

Sort the `N` reference cells from smallest to largest, `x_(1) ≤ x_(2) ≤ … ≤ x_(N)`. The `k`-th value, `x_(k)`, is the *k-th order statistic*; `k = N/2` is (close to) the median. The order-statistic CFAR (OS-CFAR) declares a detection when `x_CUT > α x_(k)`. Like the CA-CFAR it is scale invariant: multiplying every cell by a constant multiplies `x_(k)` by the same constant. So it too has a constant false-alarm rate, and its `P_fa` is again an average of the conditional tail:

    P_fa = E[exp(−α x_(k)/σ²)].

To evaluate this we need the distribution of `x_(k)`, and exponentials make it easy through a result of Rényi. Take `N` independent unit exponentials. The smallest of them is exponential with mean `1/N`: each of the `N` cells is "racing" to be smallest, and the minimum of `N` exponential waiting times is exponential with `N` times the rate. By the memoryless property of the exponential, once the smallest is known, the remaining `N − 1` cells, measured from it, are again independent unit exponentials, so the gap to the second smallest is exponential with mean `1/(N − 1)`, and so on. The order statistics are partial sums of independent gaps:

    x_(k) = σ² Σ_{i=0}^{k−1} Eᵢ/(N − i),    Eᵢ independent unit exponentials.

The MGF of a sum of independent terms is again a product, and each term contributes `(1 + α/(N − i))^{−1}`:

    P_fa = Π_{i=0}^{k−1} (N − i)/(N − i + α).

The noise power has dropped out, as it must. The module's `os_cfar_pfa` is this product, and `os_cfar_alpha` inverts it with a root-finder.

**Example 9.19** (The order-statistic multiplier for k = 12 of 16). The program finds `α` for `k = 12`, `N = 16`, `P_fa = 10⁻⁶`, checks it by conditional Monte Carlo over simulated `x_(12)`, and checks Rényi's representation by comparing the mean of `x_(12)` from sorted samples, from the gap sums, and from the formula `Σ 1/(N − i)`:

```text
--- Example 9.19: The order-statistic multiplier for k = 12 of 16
alpha = 20.9542 = 13.21 dB (CA-CFAR: 21.9420 = 13.41 dB)
product formula: P_fa = 1.000000e-06
conditional Monte Carlo over x_(12): P_fa = 1.0421e-06 +- 7.1e-08
mean of x_(12): sum 1/(N - i) = 1.2974; Renyi sums 1.2968, sorted samples 1.2975
```

The multiplier is 20.95 (13.21 dB), slightly smaller than the CA-CFAR's, because the 12th of 16 cells is on average 1.30 times the noise power: it is above the median, so a smaller multiplier reaches the same threshold. The conditional Monte Carlo estimate is within one standard error of 10⁻⁶. The program also runs a Kolmogorov–Smirnov test on the two simulated distributions of `x_(12)`, which agree.

#### Robustness and Its Price

Why choose `k = 12` rather than the median? The value of `x_(k)` is set by the `k`-th smallest cell, so up to `N − k` cells can contain interferers without touching it: they move to the top of the ranking and the `k`-th value is still a noise cell. With `k = 12` of 16, up to 4 interferers (or a clutter edge covering up to 4 cells) leave the threshold nearly unchanged. One interferer does shift it slightly: with one cell pushed to the top, the `k`-th of the `N` cells is the `k`-th of the `N − 1` noise cells, so for a very strong interferer

    P_d → Π_{i=0}^{k−1} (N − 1 − i)/(N − 1 − i + α/(1 + S)),

the product formula with `N − 1` cells and `α/(1 + S)`. A larger `k` is cheaper in homogeneous noise (higher-ranked cells carry more information about `σ²`) but tolerates fewer interferers.

**Example 9.20** (OS-CFAR against an interferer, and its price). The two 25 dB targets of Example 9.17, now behind the OS-CFAR, and the homogeneous CFAR losses of both detectors at `P_d = 0.9`:

```text
--- Example 9.20: OS-CFAR against an interferer, and its price
25 dB Swerling 1 targets, N = 16, k = 12:
  OS-CFAR P_d alone 0.9182 (Monte Carlo 0.9180), with interferer 0.9058 (Monte Carlo; strong-interferer limit 0.9070)
  CA-CFAR P_d alone 0.9333, with interferer 0.3953
homogeneous CFAR loss at P_d = 0.9: OS 2.93 dB, CA 2.01 dB
```

With the interferer, the OS-CFAR keeps a detection probability of 0.906, close to its interferer-free 0.918 and to the strong-interferer limit 0.907. The CA-CFAR falls from 0.933 to 0.395. The price is in the first column: in clean noise the OS-CFAR's detection probability is slightly lower than the CA-CFAR's, and its homogeneous loss is 2.93 dB against 2.01 dB. It pays 0.9 dB everywhere to avoid losing half its targets in clusters and at edges.

An everyday analogy is the scoring of judged sports. When several judges score a performance, the highest and lowest scores are often discarded before averaging, so that one biased or mistaken judge cannot move the result. The OS-CFAR goes further and keeps only one ranked score, chosen high enough to be stable but low enough that a few outliers sit above it.

#### The Scene Again, and the Median Gate

**Example 9.21** (OS-CFAR on the clutter-edge scene). The scene of Example 9.12 with the OS-CFAR added, `k = 12`, `α = 20.954`:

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

The OS-CFAR finds all five targets with no false alarm. At 600 and 606 its thresholds (15.50 and 14.98 dB) ignore the neighbouring target, which sits at the top of the ranking. At 1194 the threshold rises to 17.19 dB, because 5 of the 16 reference cells are clutter and only 4 can be ignored for free, but the target clears it. The one place where the OS-CFAR is worse is the 30 dB target in the clutter, whose threshold (28.26 dB) is 0.9 dB above the CA-CFAR's; the target still clears it by 0.16 dB. That is the 0.9 dB homogeneous price of Example 9.20, visible in a single cell. Automotive radars, which must separate cars in adjacent lanes, commonly use OS-CFAR or variants of it for this reason.

The python-audio course, Chapter 9, gates a spectrogram with the rule "keep a bin if `|X| > 4 × median|X|`". Since squaring is monotonic, the median of `|X|²` is the square of the median of `|X|`, so the gate is `|X|² > 16 × median(|X|²)`: an OS-CFAR with `k = N/2` and `α = 16`. For a very large number of bins the median of unit exponentials tends to `ln 2`, the point where `e^{−x} = ½`, so the false-alarm probability tends to `e^{−16 ln 2} = 2^{−16}`, which is the figure that course derives.

**Example 9.22** (The 4 x median gate as an OS-CFAR). The product formula gives the gate's false-alarm probability for a finite number of bins:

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

The audio gate takes the median over a whole spectrogram, hundreds of thousands of bins, where the limit `2^{−16}` holds. Used as a local CFAR with a short window it would be much leakier: with 16 bins its false-alarm probability is `1.2 × 10⁻³`, eighty times the limit. The median of 16 cells is a noisy estimate, just as the mean of 16 cells was, and the multiplier must grow to compensate (Exercise 9.23).

#### Exercises

**Exercise 9.21.** For `N = 16`, compute the OS-CFAR multiplier at `P_fa = 10⁻⁶` for the two extremes `k = 1` (the minimum) and `k = 16` (the maximum). Why is neither used?

<details><summary>Answer</summary>

For `k = 1`, `P_fa = N/(N + α)`, so `α = N(1/P_fa − 1) = 1.6 × 10⁷` (72.0 dB): the minimum of 16 exponentials is so variable (it is exponential itself, with mean `σ²/16`) that the threshold must be enormous to cover it. For `k = 16`, `α = 8.293` (9.19 dB) and the homogeneous loss is 3.06 dB, not far from `k = 12`'s 2.93 dB, but a single interferer anywhere in the window becomes the maximum and sets the threshold: no robustness at all. The useful range is roughly `k ≈ 3N/4`.

</details>

**Exercise 9.22.** How many interferers can an OS-CFAR with `N = 16`, `k = 12` absorb before its threshold is set by an interferer, and how does the answer relate to the scene's cell 1194?

<details><summary>Answer</summary>

`N − k = 4`. With 4 strong interferers they occupy ranks 13 to 16 and `x_(12)` is the largest of the 12 noise cells. With 5, the 12th value is an interferer. At 1194, 5 of the reference cells are clutter (13 dB), so `x_(12)` is a clutter cell, which is why its threshold rose to 17.19 dB instead of staying near 15 dB.

</details>

**Exercise 9.23.** With a 64-cell median (`N = 64`, `k = 32`), what multiplier gives the `2^{−16}` false-alarm probability of the audio gate, and what factor on the median of the magnitude `|X|` does it correspond to?

<details><summary>Answer</summary>

Solving the product formula, `α = 19.45`, so the gate is `|X| > √19.45 × median|X| = 4.410 × median|X|`, not 4. The factor 4 is right only for a median over very many bins.

</details>

## 9.4 Clutter

Clutter has so far been a background level that the CFAR must follow. This sub chapter looks at the echo itself: how big it is, why more transmitter power does not help against it, and why its statistics in high-resolution radars break the exponential assumption on which every formula above was built.

### 9.4.1 Clutter Is an Echo

Clutter is not noise. It is the echo of the radar's own pulse from the ground, the sea, rain, birds, or chaff, and it obeys the radar equation exactly as a target does. The difference is that clutter is spread over an area or a volume, and the radar sees all of it that falls into one resolution cell.

#### Surface Clutter and σ⁰

A rough surface is described by its *normalized radar cross section* `σ⁰`, the RCS per unit of illuminated ground area. It is dimensionless (m²/m²) and is quoted in dB: typical values run from below −40 dB for a calm sea at low grazing angle to around −10 dB and above for wooded hills and cities. It depends on the surface, the frequency, the polarization and, strongly, on the *grazing angle* `ψ`, the elevation angle of the radar as seen from the ground.

The clutter RCS of one cell is `σ_c = σ⁰ A_c`, with `A_c` the area of ground in one resolution cell. At low grazing angle the cell is bounded across range by the azimuth beam, which at range `R` is `R θ_az` wide (`θ_az` the azimuth beamwidth in radians), and along range by the range resolution, which on the ground is the slant-range depth `cτ/2` stretched by `sec ψ` because the pulse meets the ground obliquely. So

    σ_c = σ⁰ R θ_az (cτ/2) sec ψ.

This is the *pulse-limited* case, where the beam footprint along range is longer than a range cell; at steep grazing angles the beam can be shorter than the pulse, and the elevation beamwidth sets the cell instead. The course's `area_clutter_rcs` implements the low-grazing form.

**Example 9.23** (Surface clutter in one resolution cell). Take `σ⁰ = −20` dB (0.01), `R = 10` km, a 1.5° azimuth beam, a 1 μs pulse and `ψ ≈ 0`. The program compares the rectangle `R θ_az cτ/2` with the exact area of the annular sector it approximates, `(θ_az/2)((R + cτ/2)² − R²)`:

```text
--- Example 9.23: Surface clutter in one resolution cell
sigma0 = -20 dB, R = 10 km, 1.5 deg beam, 1 us pulse (c tau/2 = 149.896 m)
cell area R theta c tau/2 = 39243 m^2 (annular sector 39537 m^2)
sigma_c = 392.4 m^2 = 25.94 dBsm; SCR of a 1 m^2 target = -25.94 dB
```

The cell is 262 m wide and 150 m deep, almost 4 hectares; the rectangle differs from the sector by 0.75%, the ratio `cτ/(4R)`. With a ground that returns 1% of the power a perfect reflector of the same area would, the cell has an RCS of 392 m², 26 dBsm, the RCS of a large ship. A 1 m² target in it, a small aircraft or a person, has a signal-to-clutter ratio (SCR) of −26 dB: the clutter is 400 times stronger. No threshold can find that target. The radar must first separate it from the clutter by other means, and Doppler is the main one: the moving-target indication (MTI) cancellers and Doppler filter banks of Chapter 8 exploit the fact that ground clutter has nearly zero Doppler.

#### Volume Clutter: Rain

Rain, snow, chaff and swarms of insects or birds fill a volume. They are described by a *volume reflectivity* `η`, the RCS per unit volume (m²/m³, that is m⁻¹), and the clutter RCS of a cell is `σ_c = η V_c`. The resolution volume is the beam's cross section at range `R` times the range depth. Approximating the cross section by an ellipse with axes `R θ_az` and `R θ_el`,

    V_c ≈ (π/4) R² θ_az θ_el (cτ/2).

(For a Gaussian beam a further factor of about `1/(2 ln 2)` is often included to account for the beam's tapered edges; we keep the simple ellipse.)

Raindrops are small compared with the wavelength at microwave frequencies, so they scatter in the Rayleigh region of Chapter 3, where the RCS of a sphere grows as `D⁶/λ⁴`. Summing over the drops in a cubic metre gives

    η = (π⁵/λ⁴) |K|² Z,

where `|K|² ≈ 0.93` for liquid water and `Z = Σ D⁶` (the sum over drops per cubic metre of the sixth power of their diameters) is the *radar reflectivity factor*. Meteorologists measure `Z` in mm⁶/m³, or in dBZ, `10 log₁₀` of that. An empirical relation of Marshall and Palmer (1948) ties it to the rain rate `r` in mm/h: `Z ≈ 200 r^{1.6}`.

**Example 9.24** (Rain at S band and at X band). For a 1.5° × 1.5° beam, a 1 μs pulse and a range of 20 km, the program computes the resolution volume and the rain RCS at 3 GHz and 10 GHz for three rain rates:

```text
--- Example 9.24: Rain at S band and at X band
beam 1.5 x 1.5 deg, 1 us pulse, R = 20 km: V_c = (pi/4) R^2 theta_az theta_el (c tau/2) = 3.2276e+07 m^3
 rain (mm/h)   Z (dBZ)    eta at 3 GHz    sigma_c (dBsm)   eta at 10 GHz   sigma_c (dBsm)
     1.0       23.01     5.708e-10        -17.35       7.047e-08         3.57
     4.0       32.64     5.245e-09         -7.71       6.476e-07        13.20
    16.0       42.28     4.820e-08          1.92       5.951e-06        22.83
```

The volume is 32 million cubic metres. At S band, moderate rain (4 mm/h) gives a cell RCS of −7.7 dBsm, below a 1 m² target. At X band the same rain gives +13.2 dBsm, 20.9 dB more, the factor `(10/3)⁴ = 123` of the `λ⁻⁴` law. This is why long-range surveillance radars use S band or L band, and why weather radars use S band for a related reason: rain attenuates an S-band beam little, so a weather radar can measure storms hundreds of kilometres away. X band suits a SAR satellite or a marine radar, which can accept a rain penalty in exchange for a small antenna and fine resolution. Rain also moves with the wind, so unlike ground clutter it has a nonzero mean Doppler; a canceller with its null at zero Doppler does not remove it.

#### More Power Does Not Help

The radar equation (Chapter 1) gives the received power of a point target as `∝ σ/R⁴`. Surface clutter has `σ_c ∝ R` (the cell widens with range), so its echo falls only as `R⁻³`, and

    SCR = σ/σ_c ∝ 1/R.

Every other factor of the radar equation, transmitter power, antenna gain, wavelength, losses and receiver noise, is common to target and clutter and cancels in the ratio. A more powerful transmitter raises the target and the clutter together. Against clutter, the levers are those that change `σ_c` relative to `σ`: finer range resolution (a smaller `cτ/2`, which is what pulse compression buys), a narrower beam, and Doppler processing, which separates echoes that occupy the same cell.

**Example 9.25** (Signal-to-clutter ratio does not depend on power). The S-band surveillance radar of Chapter 1 (1 MW, 40 dBi, 3 GHz, 1 MHz, noise figure 3 dB, losses 6 dB) looks at a 1 m² target over ground with `σ⁰ = −20` dB. The program computes the target's SNR and the clutter-to-noise ratio (CNR) with `radar_equation_snr`, and their ratio, at five ranges, then repeats one range with ten times the power:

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

The SNR falls 12.04 dB per doubling of range, the clutter 9.03 dB, and the SCR 3.01 dB. The target is far above the noise at every range (26 dB even at 80 km) and below the clutter at every range. Ten times the power adds 10 dB to the SNR and nothing to the SCR. The CNR of 88 dB at 10 km also says what a canceller must achieve: the clutter must be suppressed by more than 88 dB to bring it down to the noise, which is far beyond the improvement factors of the simple MTI cancellers of Chapter 8 (27 dB for the two-pulse and 51 dB for the three-pulse canceller against clutter with a 0.15 m/s velocity spread). A real surveillance radar combines several measures: Doppler filtering, a clutter map, sensitivity–time control (a gain that rises with range), and a beam tilted upward at short range. And the CFAR runs on what is left. The model is also simplified: at long range the radar horizon and multipath (Chapter 2) cut the clutter off, and `σ⁰` itself falls steeply at very low grazing angles.

#### Exercises

**Exercise 9.24.** For the clutter of Example 9.23, at what range does the SCR of a 1 m² target reach −20 dB?

<details><summary>Answer</summary>

`SCR ∝ 1/R`, so `R = 10 km × 10^{(−25.94 + 20)/10} = 2.55` km. Closer in, the cell is narrower and the SCR better; but at short range the grazing angle grows and `σ⁰` with it, so the simple law is optimistic there.

</details>

**Exercise 9.25.** By how many dB does the SCR improve against surface clutter if pulse compression reduces the range resolution from 150 m (1 μs) to 15 m? Against rain, how does the SCR change when the range doubles?

<details><summary>Answer</summary>

Both surface and volume clutter are proportional to the range depth `cτ/2`, so a ten-fold finer resolution improves the SCR by 10.00 dB against both. In rain, `V_c ∝ R²`, so `σ_c ∝ R²` and the SCR falls as `R⁻²`: 6.02 dB per doubling of range, twice as fast as against surface clutter.

</details>

**Exercise 9.26.** An airport approach radar sees a target at 30° grazing angle over the same ground. By the formula `σ_c ∝ sec ψ`, by how much does the clutter RCS change from `ψ = 0`? Why is the real change probably larger?

<details><summary>Answer</summary>

`sec 30° = 1.155`, an increase of only 0.62 dB in the cell area. But `σ⁰` itself grows with grazing angle: for most land surfaces it rises by several dB between a few degrees and 30°, as more of the surface faces the radar. The `sec ψ` factor is geometry only; the physics of the surface is in `σ⁰(ψ)`.

</details>

### 9.4.2 Heavy-Tailed Clutter

All the CFAR formulas so far assumed that the background is exponential on the square-law output: Rayleigh in amplitude. That holds when many comparable scatterers share a cell. At high resolution, and at low grazing angle over the sea, it fails, and the tails of the distribution become much heavier.

#### Weibull Clutter

The Rayleigh model follows from the central limit theorem: many independent scatterers of comparable strength add to a Gaussian. Shrink the resolution cell (Chapter 6's pulse compression does exactly that) and fewer scatterers share it. Over the sea, a few of them are breaking wave crests whose echoes are briefly very strong: radar operators call them *sea spikes*. The amplitude distribution then has a long tail of occasional large values. The Rayleigh model, whose tail falls as `e^{−a²}`, underestimates those values by orders of magnitude.

One empirical model is the *Weibull* distribution, whose amplitude `A` has the tail

    P(A > a) = exp(−(a/b)^c),

with a *shape* parameter `c` and scale `b`. For `c = 2` it is the Rayleigh distribution; for `c < 2` the tail is heavier. On the square-law output `t = A²` the tail is `exp(−(t/b²)^{c/2})`, and the mean power is `μ = b² Γ(1 + 2/c)`. Measured in units of the mean, `t = μ u`,

    P(|x|² > μu) = exp(−(u Γ(1 + 2/c))^{c/2}),

which is the module's `weibull_exceedance`. Inverting it gives the threshold for a given `P_fa`,

    T/μ = (ln 1/P_fa)^{2/c} / Γ(1 + 2/c),

the module's `weibull_threshold_ratio`. For `c = 2`, `Γ(2) = 1` and `T/μ = ln(1/P_fa)`, the Rayleigh threshold. For `c = 1`, `Γ(3) = 2` and `T/μ = (ln 1/P_fa)²/2`: the threshold grows as the *square* of the logarithm.

**Example 9.26** (Weibull clutter needs a higher threshold). The program computes the `10⁻⁶` thresholds and checks the `c = 1` model with a million samples of `radar.weibull_clutter` against its `10⁻³` threshold:

```text
--- Example 9.26: Weibull clutter needs a higher threshold
threshold / mean power for P_fa = 1e-6 on |x|^2:
  Rayleigh (Weibull c = 2)     13.816 = 11.40 dB
  Weibull c = 1                95.434 = 19.80 dB   (+8.39 dB)
10^6 samples of weibull_clutter(c = 1): mean power 1.0026, exceedance of the 1e-3 threshold 23.859: 0.001001
```

For the same false-alarm probability and the same mean power, Weibull clutter with `c = 1` needs a threshold 8.39 dB higher than Rayleigh clutter. Put differently, a target in such clutter needs roughly 8 dB more signal to be detected at the same `P_fa` (more precisely, the loss depends on the target model, but the threshold sets the scale). The samples confirm the model: mean power 1 and exceedance `1.001 × 10⁻³` of the `10⁻³` threshold.

#### K-Distributed Clutter

The Weibull model fits measured histograms but says nothing about why the tail is heavy. The *K distribution* (Jakeman and Pusey 1976) has a physical picture behind it. Over the sea, two things vary on two time scales. The fine-scale interference of the many small scatterers in a cell changes within milliseconds as the scatterers move: that is *speckle*, a circular Gaussian like noise. The local mean power of the speckle changes more slowly, over seconds and over tens of metres, as long swells tilt and bunch the small waves: that is the *texture*. The K model is speckle with a gamma-distributed texture:

    x = √τ · g,    g circular Gaussian of unit power,    τ ~ Gamma(shape ν, mean μ).

Think of rain falling on a lake under a rolling swell. The spray from each raindrop is random, but how much spray a patch of water throws up depends on whether a swell crest or a trough is passing beneath it. The texture is the swell, the speckle is the spray.

Given the texture, the square-law output is exponential with mean `τ`, so the tail is a mixture of exponential tails:

    P(|x|² > t) = ∫₀^∞ e^{−t/τ} p(τ) dτ = (2/Γ(ν)) (νt/μ)^{ν/2} K_ν(2√(νt/μ)),

where `K_ν` is the modified Bessel function of the second kind, which gives the distribution its name. The shape `ν` measures how spiky the clutter is. As `ν → ∞` the gamma texture concentrates at its mean, every patch has the same power, and the clutter becomes Rayleigh. Small `ν`, below about 1, means very spiky clutter: measured values for high-resolution sea clutter at low grazing angles commonly fall between about 0.1 and 10, the smaller values at the finest resolutions. The module's `k_clutter` draws samples exactly by this recipe:

```python
def k_clutter(nu, size, rng=None, mean_power=1.0):
    rng = np.random.default_rng(0) if rng is None else rng
    texture = rng.gamma(nu, mean_power / nu, size)
    return np.sqrt(texture) * complex_noise(size, 1.0, rng)
```

and `k_clutter_threshold_ratio` finds the threshold by root-finding on the logarithm of the Bessel-function tail.

**Example 9.27** (K-distributed clutter). The program finds the `10⁻⁶` threshold for `ν = 1`, checks it by integrating the compound form `∫ e^{−t/τ} p(τ) dτ` numerically, checks the `10⁻³` threshold with a million samples from `k_clutter`, and tabulates the threshold against `ν`:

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

For `ν = 1` the threshold is 17.75 dB above the mean, 6.34 dB above Rayleigh. The table shows the approach to Rayleigh: 2.7 dB of excess at `ν = 5`, 1.0 dB at `ν = 20`, 0.24 dB at `ν = 100`. The sample exceedance `9.59 × 10⁻⁴` is 1.3 standard errors below `10⁻³`. Note that the `ν = 0.5` threshold, 19.80 dB, is the same as the Weibull `c = 1` threshold of Example 9.26; Exercise 9.27 shows that the two distributions have identical intensity tails.

#### What a Rayleigh Design Does in Spiky Clutter

A detector designed for Rayleigh clutter fails in two ways in K clutter. A fixed threshold set at the Rayleigh value leaks false alarms by orders of magnitude. And a CA-CFAR, which adapts to the mean power but assumes the exponential shape, fails as well if the texture changes from cell to cell. If instead the texture is constant across the window (the swell is long compared with the window), then the CUT and the reference cells share one `τ`, the clutter is locally Gaussian with power `τ`, and the CA-CFAR's scale invariance makes its false-alarm probability exactly the design value for every `τ`, hence on average too. Real sea clutter lies between the two cases.

For the case of independent texture, the CA-CFAR false-alarm probability follows from conditioning on all the textures. Given the CUT's texture `τ₀` and the reference textures `τᵢ`, the exponential averaging of Section 9.2.2 gives `Π_i (1 + ατᵢ/(Nτ₀))^{−1}`. Averaging over the independent `τᵢ` turns the product into a power of one integral, and a last integral averages over `τ₀`:

    P_fa = ∫ p(τ₀) [∫ p(τ) (1 + ατ/(Nτ₀))^{−1} dτ]^N dτ₀.

For `ν = 1` the inner integral has the closed form `(1/a) e^{1/a} E₁(1/a)` with `a = α/(Nτ₀)` and `E₁` the exponential integral, which the program uses as a check on its quadrature.

**Example 9.28** (Rayleigh designs in spiky clutter). For K clutter with `ν = 1`:

```text
--- Example 9.28: Rayleigh designs in spiky clutter
fixed Rayleigh 1e-6 threshold in K (nu = 1) clutter: P_fa = 2.117e-03 (Monte Carlo 2.084e-03), 2117 times too many
CA-CFAR (N = 16, alpha = 21.9420) in K clutter, texture independent from cell to cell: P_fa = 1.494e-03 (Monte Carlo 1.487e-03)
CA-CFAR in K clutter, texture constant over the window: P_fa = 1.0e-06
```

The Rayleigh threshold, placed at the correct mean power, passes 2,117 times too many false alarms. The CA-CFAR does hardly better when the texture is independent from cell to cell: `1.5 × 10⁻³`, 1,494 times the design value. Following the mean is not enough when the *shape* of the distribution is wrong: the CFAR's multiplier was computed for an exponential tail, and the K tail is far heavier. With a texture that is constant over the window, the same detector gives exactly `10⁻⁶`. The cure for spiky clutter is to design the multiplier for the clutter's actual distribution (Exercise 9.29 finds it), to estimate the shape parameter from the data as well as the scale, or to integrate over several scans so that the spikes, which decorrelate in seconds, average out while the target does not. SAR ship detection over the sea, where the X-band SAR satellite's fine resolution makes the clutter strongly non-Rayleigh, is a standard application of K-distribution CFAR thresholds.

#### Exercises

**Exercise 9.27.** Show that K-distributed clutter with `ν = 1/2` has the same intensity tail as Weibull clutter with `c = 1`, and give the threshold for `P_fa = 10⁻⁶`.

<details><summary>Answer</summary>

With `ν = 1/2`, `z = 2√(t/(2μ)) = √(2t/μ)` and `(νt/μ)^{ν/2} = (t/(2μ))^{1/4} = √(z/2)`. The half-order Bessel function is elementary, `K_{1/2}(z) = √(π/(2z)) e^{−z}`, and `Γ(1/2) = √π`, so the tail is `(2/√π) √(z/2) √(π/(2z)) e^{−z} = e^{−z} = exp(−√(2t/μ))`. For Weibull with `c = 1` and `μ = b²Γ(3) = 2b²`, the intensity tail is `exp(−√(t/b²)) = exp(−√(2t/μ))`, the same. The threshold solves `√(2T/μ) = ln 10⁶`: `T = (ln 10⁶)²/2 · μ = 95.43μ` (19.80 dB).

</details>

**Exercise 9.28.** A fixed threshold set for `P_fa = 10⁻⁶` in Rayleigh clutter, at the correct mean power, is used in Weibull clutter with `c = 1`. What is the false-alarm probability?

<details><summary>Answer</summary>

`exp(−(13.8155 × Γ(3))^{1/2}) = exp(−√(2 ln 10⁶)) = exp(−5.2565) = 5.213 × 10⁻³`, more than 5,000 times the design value, worse than the 2,117 of K clutter with `ν = 1` because `c = 1` corresponds to the spikier `ν = 1/2`.

</details>

**Exercise 9.29.** Find the CA-CFAR multiplier (`N = 16`) that restores `P_fa = 10⁻⁶` in K clutter with `ν = 1` and texture independent from cell to cell. How much higher than the Gaussian design is it?

<details><summary>Answer</summary>

Solving the double integral of Example 9.28 for `P_fa = 10⁻⁶` gives `α = 120.0` (20.79 dB), 7.38 dB above the Gaussian design value 21.94. The CFAR then holds its rate in this clutter, but every target pays for the higher threshold, roughly those 7 dB on top of the 2 dB CFAR loss: the price of spiky clutter cannot be designed away, only budgeted for.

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
