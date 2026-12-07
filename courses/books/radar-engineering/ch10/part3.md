
## 10.3 Sidelobes, Tapers and Monopulse

The main beam decides where the radar looks; the sidelobes decide what else it hears. Amplitude tapers lower them, at a price [§6.3.2](06-pulse-compression.md#632-the-price-of-a-taper) has taught us to expect, and the two halves of the array measure an echo's angle within the beam from one pulse.

### 10.3.1 Sidelobes and Tapers

The Dirichlet kernel's sidelobes are too high for a radar: a large target in a sidelobe can outshine a small one in the main beam. The cure is the one used for range sidelobes and spectral leakage, weights that fall smoothly toward the ends of the array.

#### The Uniform Array's Sidelobes

Between the nulls at `ψ = 2πq/N` lie sidelobes of alternating sign; the first and highest sits roughly midway between the first and second nulls. For a long array it tends to the sinc's first sidelobe, where `d(sin x/x)/dx = 0`, that is `tan x = x`, at `x = 4.4934`. There `|sin x/x| = 0.2172`, or −13.26 dB. A finite array is slightly worse, since its sidelobes are higher than the aperture's (Example 10.5). For a radar the figure that matters is the *two-way* sidelobe: a target in a sidelobe is illuminated at the sidelobe level and heard at it again, so its echo power scales as `|AF|⁴`, twice the one-way level in dB.

**Example 10.17** (Sidelobes of the uniform array). The program measures the peak sidelobe of 16 and 1,024 uniform elements with `array_peak_sidelobe_db`, checks the first against a direct maximization of the Dirichlet kernel between its first two nulls and the second against the `tan x = x` limit, and asks how bright a 1,000 m² ship (30 dBsm) in that sidelobe appears:

```text
--- Example 10.17: Sidelobes of the uniform array
peak sidelobe: N = 16 -13.15 dB, N = 1024 -13.26 dB, sinc limit -13.26 dB
  N = 16: first sidelobe at N psi/2 = 4.4993 (continuous: tan x = x at 4.4934)
  two-way (transmit and receive) sidelobe: -26.30 dB
  a 1000 m^2 ship in that sidelobe echoes like 2.35 m^2 in the main beam
```

The −13.26 dB is a large-`N` limit; sixteen elements give −13.15 dB. Two ways the sidelobe is −26.30 dB, and the ship echoes like a 2.35 m² target, a small aircraft, in the main beam. That is why every surveillance array is tapered.

#### The Taylor Taper

A smoother window has lower sidelobes; the question is which one. Taylor (1955) answered it for line sources. He moved the first few nulls of the uniform pattern outward so that the near sidelobes sit at a prescribed level, and left the far nulls in place so that the far sidelobes keep decaying like the sinc's. Two parameters define the taper: the design sidelobe level and `n̄`, the number of sidelobes held near it. The Dolph–Chebyshev array, which holds *all* sidelobes equal, has the narrowest beam for a given peak sidelobe, but its weights rise at the very edge of the array and are sensitive to errors; Taylor gives up a little beamwidth for smooth weights. The module's `taylor_weights(n, sll_db, nbar)` samples SciPy's Taylor window with `norm=False`, which has unit mean.

**Example 10.18** (A Taylor taper on 16 elements). The −30 dB, `n̄ = 5` taper, its peak sidelobe, its beamwidth by `array_beamwidth`, and its efficiency (defined next):

```text
--- Example 10.18: A Taylor taper on 16 elements
weights (elements 0-7; 8-15 mirror them):
  0.401 0.504 0.690 0.918 1.141 1.330 1.469 1.545
  mean 1.000, peak 1.545, edge/peak 0.260
peak sidelobe -30.01 dB, HPBW 8.049 deg (1.266 x uniform), efficiency 0.8553, taper loss 0.68 dB
```

The edge elements carry a quarter of the centre amplitude. The sidelobes are down to −30.01 dB, 17 dB below uniform, so the two-way sidelobe is −60 dB. The price is a beam 26.6 % wider (8.049° against 6.359°) and 0.68 dB of SNR. The beam widens because the weak outer elements make the array behave like a shorter one.

#### Taper Efficiency as an SNR

Apply real weights `w_m` after steering. The signal, of amplitude `s` on every element, adds to `s Σw`; independent noise of power `σ²` adds in power to `σ² Σw²`. So

    SNR = |Σw|² |s|² / (σ² Σw²) = η · N|s|²/σ²,     η = |Σw|² / (N Σw²).

The *taper efficiency* `η` is the fraction of the uniform array gain the taper keeps. Cauchy–Schwarz gives `η ≤ 1`, with equality only for equal weights: uniform weights are the matched filter for a plane wave in white noise, and any taper deliberately mismatches. This is the bound of [§5.1.2](05-matched-filter.md#512-the-cauchyschwarz-bound) and the window loss of [§6.3.2](06-pulse-compression.md#632-the-price-of-a-taper), now in space. It depends only on the shape of the weights, not their scale. The module computes it in `array_taper_efficiency(weights)`.

**Example 10.19** (Taper efficiency is an SNR). Four tapers on 16 elements; for each, `η` is checked against the output SNR of the tapered beam in unit white noise from `output_sinr`, divided by `N`:

```text
--- Example 10.19: Taper efficiency is an SNR
  taper            peak sidelobe   HPBW        efficiency   loss     SNR of beam / N
  uniform           -13.15 dB     6.359 deg  1.0000       0.00 dB   1.0000
  Taylor -30, 5     -30.01 dB     8.049 deg  0.8553       0.68 dB   0.8553
  Taylor -40, 5     -38.86 dB     8.937 deg  0.7689       1.14 dB   0.7689
  Hamming           -39.37 dB     9.739 deg  0.7008       1.54 dB   0.7008
  Taylor -40 dB, nbar = 5: peak sidelobe -38.86 dB on 16 elements, -40.05 dB on 32
```

Lower sidelobes cost beamwidth and SNR together, the three-way trade [Chapter 6](06-pulse-compression.md#63-weighting-no-free-lunch) found for range sidelobes. Two further lessons hide in the table. The −40 dB Taylor design reaches only −38.86 dB on 16 elements: it is designed for a continuous aperture, and 16 samples change its transform most where the design asks for very low sidelobes; on 32 elements it meets its target. And Hamming, at a similar sidelobe level, is wider and loses 0.4 dB more than the Taylor taper designed for this trade.

On transmit, identical power amplifiers usually run at full power, because tapering the transmit power wastes amplifier capacity. The taper is then applied on receive only, where it is free in a digital beamformer, and the two-way pattern is the uniform transmit pattern times the tapered receive pattern (Exercise 10.14).

#### Exercises

**Exercise 10.14.** With the −30 dB Taylor taper on transmit and receive, what is the two-way peak sidelobe, and how large does the ship of Example 10.17 appear? What if the taper is used on receive only?

<details><summary>Answer</summary>

Two ways, `2 × (−30.01) = −60.01 dB`, and the ship's 30 dBsm becomes `0.00100 m²`. Receive-only tapering is much worse than the naive sum `−13.15 − 30.01 = −43.16 dB` suggests, because the two patterns' lobes do not line up: just past the uniform beam's first null, at `sin θ = 0.1465`, the uniform pattern is near its first sidelobe while the wider Taylor beam is still on its main lobe. The program finds the two-way peak sidelobe there, at −33.16 dB, and the ship appears as 0.48 m².

</details>

**Exercise 10.15.** The continuous Hamming taper `0.54 + 0.46 cos(2πx)` on `|x| ≤ 1/2` has efficiency `0.54²/(0.54² + 0.46²/2)`. Evaluate it and compare with Chapter 6. Why does `np.hamming(16)` give 0.7008?

<details><summary>Answer</summary>

`0.2916/0.3974 = 0.7338`, a loss of 1.34 dB, as [§6.3.2](06-pulse-compression.md#632-the-price-of-a-taper) found for the chirp's Hamming weighting. `np.hamming(N)` samples the window on points that *include* both ends, where the weight is only 0.08; with 16 samples the two low end samples lower `Σw` more than `Σw²`. As `N` grows the efficiency approaches 0.7338, as the program checks at 4,001 points.

</details>

### 10.3.2 Monopulse

The beam says a target is somewhere within a few degrees; a tracking radar needs a small fraction of that. Scanning the beam from side to side and comparing echoes is fooled by a target whose echo fluctuates from pulse to pulse (the Swerling targets of [§3.4](03-radar-cross-section.md#34-fluctuating-targets-and-the-swerling-models)). *Monopulse* compares two simultaneous beams on the same pulse, so the fluctuation cancels.

#### Sum and Difference Beams

Split the array into its left half (elements `0 … N/2 − 1`) and right half, steer both to `θ₀`, and form

    Σ = R + L,     Δ = R − L.

`Σ` is the ordinary beam. `Δ` is zero on boresight, where the halves cancel, and grows with opposite signs on either side. Each half is a uniform `N/2`-element array with the same factor `A(ψ)` about its own centre, and the half-centres sit at `±Nd/4`, so `R = A e^{iNψ/4}` and `L = A e^{−iNψ/4}`. Then `Σ = 2A cos(Nψ/4)`, `Δ = 2iA sin(Nψ/4)`, and

    Δ/Σ = i tan(Nψ/4).

The ratio is purely imaginary (a real part flags a corrupted measurement), zero on boresight, odd in the offset, and independent of the echo's amplitude and phase, which cancel. One pulse is enough. The module's `monopulse_ratio(theta, n, d_over_lambda, theta0)` sums the halves explicitly, so the closed form is a check, not an assumption.

**Example 10.20** (Sum and difference beams). A target 0.5° off broadside, the same echo scaled by `0.3 e^{1.1i}`, and the mirror target at −0.5°:

```text
--- Example 10.20: Sum and difference beams
target 0.5 deg off broadside: Delta/Sigma = +0.0e+00 +0.110103 i
  i tan(N psi/4) = 0.110103 i
  echo scaled by 0.3 e^(1.1 i): Delta/Sigma = +2.6e-17 +0.110103 i
  target at -0.5 deg: Im Delta/Sigma = -0.110103
```

The weaker, phase-shifted echo gives the same ratio to rounding, and the mirror target its negative. A ratio of two beams formed at the same instant reads the geometry and ignores the echo strength.

#### Inverting the Ratio

The angle follows by inverting the tangent, `ψ = (4/N) arctan(Im Δ/Σ)` and `sin θ = sin θ₀ + ψ/(2πd/λ)`, as in `monopulse_angle(ratio, n, d_over_lambda, theta0)`. The inversion is unique while `|Nψ/4| < π/2`, between the sum beam's first nulls. Near boresight (`θ₀ = 0`), `Im Δ/Σ ≈ (N/4)(2πd/λ) θ`, with the *monopulse slope* `(N/4)(2πd/λ)` per radian.

**Example 10.21** (Inverting the monopulse ratio). The slope, the inversion for thirteen offsets from −3° to 3°, the edge of the unambiguous region, and the linear rule at 3°:

```text
--- Example 10.21: Inverting the monopulse ratio
slope at boresight: d(Im Delta/Sigma)/d(theta) = 12.5664 per rad = 0.2193 per deg
max |recovered - true| over -3..3 deg: 1.4e-17 rad
the ratio is monotonic out to the sum-beam null, 7.181 deg (1.129 HPBW)
linear rule at 3 deg: Im = 0.6580, exact 0.7724
```

The slope is `4π` per radian, confirmed by a central difference, and the inversion is exact to rounding. The ratio is unambiguous out to ±7.18°, a little beyond a full beamwidth on either side. At 3° the linear rule is already 15 % low, so a tracker should use the arctangent, as `monopulse_angle` does, or a calibrated curve.

#### Angle Accuracy in Noise

Let each element add independent noise of power `σ²`. The `Σ` and `Δ` channels each collect noise of power `Nσ²`, and the two noises are uncorrelated: `E[(n_R + n_L)(n_R − n_L)*] = E|n_R|² − E|n_L|² = 0`. For a target on boresight the signal part of `Δ` vanishes and `Σ ≈ Ns`, so `Im Δ/Σ ≈ Im(n_Δ)/(Ns)`. The imaginary part of circular noise of power `Nσ²` has variance `Nσ²/2`, so the ratio has variance `1/(2 SNR_Σ)`, with `SNR_Σ = N|s|²/σ²` the sum-channel SNR. Dividing by the slope,

    σ_θ = 4 / (N k d √(2 SNR_Σ)) = θ_3dB / (1.392 √(2 SNR_Σ)),

the second form using `θ_3dB ≈ 0.886λ/(Nd)`; the 1.392 is the sinc root of Example 10.9. The error shrinks like `1/√SNR`, with the beamwidth setting the scale.

**Example 10.22** (Monopulse angle noise). 20,000 single-pulse measurements of a boresight target at a 20 dB sum-channel SNR, each inverted by `monopulse_angle`:

```text
--- Example 10.22: Monopulse angle noise
target on boresight, sum-channel SNR 20 dB, 20000 trials:
  rms angle error 0.3195 deg, predicted 4/(N k d sqrt(2 SNR)) = 0.3224 deg
  = 0.0502 of the 6.359 deg beamwidth; mean -0.0002 deg
  correlation of the sum and difference noises: 0.0033
```

The spread matches the first-order formula within 1 %, the remainder coming from the arctangent and the neglected noise on `Σ`. At 20 dB one pulse measures the angle to a twentieth of a beamwidth, without bias.

#### Exercises

**Exercise 10.16.** Show that `Δ/Σ = i tan(Nψ/4)` for a uniform array split into halves. Evaluate it for `N = 16`, `d = λ/2`, a target 1° off broadside, and invert it.

<details><summary>Answer</summary>

Each half is a uniform `N/2` array `A(ψ)` with phase centre at `±Nd/4`, so `Σ = 2A cos(Nψ/4)` and `Δ = 2iA sin(Nψ/4)`. At 1°, `ψ = π sin 1°` and `Im Δ/Σ = tan(4π sin 1°) = 0.2229`. Then `ψ = (4/N) arctan(0.2229)` and `sin θ = ψ/π` recover 1.000000°.

</details>

**Exercise 10.17.** What sum-channel SNR gives a single-pulse rms error of 0.1° for the 16-element half-wavelength array at boresight?

<details><summary>Answer</summary>

`SNR = (4/(N kd σ_θ))²/2`. With `kd = π` and `σ_θ = 1.745 mrad`, `SNR = 1039.4`, or 30.17 dB: ten dB more than Example 10.22 buys a factor `√10` in accuracy.

</details>

**Exercise 10.18.** A sequential-lobing tracker compares the echo in a beam squinted left on one pulse with the echo in a beam squinted right on the next. Why does it fail against a Swerling 2 target, where monopulse works?

<details><summary>Answer</summary>

A Swerling 2 echo changes independently from pulse to pulse, so a 3 dB drop in RCS between the two pulses looks exactly like an angle offset. Monopulse forms `Σ` and `Δ` from the same pulse; the echo amplitude is common to both and cancels in the ratio, leaving only the noise error of Example 10.22.

</details>
