## 1.3 The Radar Equation

Timing tells the radar *where* an echo is; power decides whether there is
an echo to time. This sub chapter follows the transmitted power to the
target and back (Skolnik 2001, ch. 2), compares what arrives with the
receiver's noise, and writes the result as a decibel link budget. The
worked radar is the S-band radar of Example 1.3: 1 MW peak, 40 dBi gain,
3 GHz, a 1 μs pulse with a 1 MHz receiver, 3 dB noise figure and 6 dB of
losses, looking at a 1 m² target at 100 km.

### 1.3.1 Following the Power

Three steps: the way out, the way back, and the catch at the end.

#### Spreading on the Way Out

An **isotropic** antenna spreads its power `P_t` over a sphere of area
`4πR²`, so the **power density** at range `R` is `P_t/(4πR²)` W/m². This is
the inverse-square law that makes a torch dimmer from far away. A radar
antenna concentrates its power into a beam; its **gain** `G` is the factor
by which the density on the beam's axis exceeds the isotropic one,

    S_target = P_t G/(4πR²),

quoted in **dBi**, decibels relative to isotropic (40 dBi is `G = 10⁴`).
[Chapter 2](02-antennas-propagation.md) relates the gain to the antenna's
size in wavelengths; 40 dBi at 3 GHz is a dish about 4 m across
(Example 1.26).

**Example 1.15** (Power density at the target). For `P_t = 1 MW` at
100 km, compute the isotropic density and the density on the beam's axis:

```text
--- Example 1.15: Power density at the target
  P_t = 1 MW, R = 100 km: isotropic density P_t/(4 pi R^2) = 7.9577 uW/m^2
  with G = 40 dBi on the axis: 79.5775 mW/m^2 (-10.99 dBW/m^2); sunlight is about 1361 W/m^2
```

After 100 km a megawatt has thinned to 80 mW per square metre on the
axis, about seventeen thousand times less than sunlight above the
atmosphere; without the antenna's gain it would be 8 μW/m².

#### The Target as a Reradiator: Radar Cross Section

The target scatters the incident power unevenly in all directions, and
only the part scattered back matters. The **radar cross section** `σ`
packages this into one area: the area that, intercepting the incident
density and reradiating all of it *isotropically*, would produce the
observed density back at the radar. The reradiated power `σS_target`
spreads over a second sphere on the way home:

    S_back = σ S_target/(4πR²) = P_t G σ/((4π)² R⁴).

The fourth power of range has appeared, one `R²` each way.

`σ` is not the target's physical size. A flat plate facing the radar acts
as a mirror and returns a concentrated beam, so its RCS far exceeds its
area; tilted a few degrees, its RCS collapses. A stealth aircraft is
shaped so that little returns towards a radar. Think of a mirror ball: a
torch beam is scattered everywhere, and an observer beside the torch sees
one small glint, whose brightness is what `σ` measures. Only for a large
conducting sphere, which scatters evenly, does `σ` equal the geometric
cross-section `πa²` (Exercise 1.18). RCS is quoted in m² or **dBsm**
(decibels relative to 1 m²); [Chapter 3](03-radar-cross-section.md) computes it for real shapes.

**Example 1.16** (The echo's power density back at the radar). With
`σ = 1 m²` at 100 km:

```text
--- Example 1.16: The echo's power density back at the radar
  sigma = 1 m^2 intercepts and reradiates 79.5775 mW
  back at 100 km: 6.3326e-13 W/m^2 = P_t G sigma/((4 pi)^2 R^4)
```

The target acts as an 80 mW isotropic transmitter, thinned to
`6.3 × 10⁻¹³ W/m²` after 100 km.

#### Collecting the Echo: Effective Aperture

The receiving antenna collects power over its **effective aperture**,
which antenna theory relates to the gain ([Chapter 2](02-antennas-propagation.md)):

    A_e = G λ²/(4π),

typically 0.5 to 0.7 of a dish's physical area. The received power is

    S = S_back A_e = P_t G² λ² σ / ((4π)³ R⁴).

The gain enters squared, once to concentrate the outgoing power and once
to collect the echo; `λ²` enters because, at fixed gain, a longer
wavelength means a bigger antenna.

**Example 1.17** (Collecting the echo: effective aperture and received
power). Compute `A_e` with `effective_aperture(40, 3e9)`, multiply by the
density of Example 1.16, and express the result in dBm (decibels relative
to 1 mW):

```text
--- Example 1.17: Collecting the echo: effective aperture and received power
  A_e = G lambda^2/(4 pi) = 7.9467 m^2 (lambda = 9.9931 cm)
  received power S = 5.0323e-12 W = -82.98 dBm
  transmitted 90.00 dBm: the echo is 172.98 dB weaker
```

The dish collects 5 picowatts, 173 dB or a factor of `2 × 10¹⁷` below
the transmitted megawatt; a part in 10¹⁷ of it leaking into the receiver
would swamp the echo.

#### Exercises

**Exercise 1.18.** A large conducting sphere of radius `a` has RCS `πa²`.
What radius gives 1 m²? Check with the module's exact Mie-series
`sphere_rcs(a, 3e9)`.

<details><summary>Answer</summary>

`a = √(1/π) = 0.5642 m`. At 3 GHz `ka = 35.5`, in the optical region, and
`sphere_rcs` gives 0.9884 m², within 1.2 % of `πa²`. The difference is the
creeping wave around the shadow side interfering with the specular return
([Chapter 3](03-radar-cross-section.md)).

</details>

**Exercise 1.19.** Derive the received power of a *bistatic* radar with
antenna gains `G_t` and `G_r`, distances `R_t` and `R_r` to the target, and
bistatic RCS `σ_b`.

<details><summary>Answer</summary>

`S = [P_t G_t/(4πR_t²)] σ_b /(4πR_r²) · G_r λ²/(4π)
= P_t G_t G_r λ² σ_b/((4π)³ R_t² R_r²)`, which reduces to the monostatic
form when `G_t = G_r`, `R_t = R_r` and `σ_b = σ`.

</details>

**Exercise 1.20.** Find the received power from the same target at
160 km without recomputing the whole equation.

<details><summary>Answer</summary>

Only `R⁻⁴` changes: `−82.98 − 40 log₁₀ 1.6 = −82.98 − 8.16 = −91.15 dBm`.

</details>

### 1.3.2 Noise and the Signal-to-Noise Ratio

Five picowatts would be easy to detect if nothing else arrived, but every
receiver makes its own noise.

#### Thermal Noise

The electrons in a resistor at temperature `T` move randomly, producing a
fluctuating voltage. Johnson (1928) measured it and Nyquist (1928) derived
it: the noise power delivered to a matched load in bandwidth `B` is

    N = k T B,     k = 1.380649 × 10⁻²³ J/K.

The noise is **white**, with power spectral density `kT` W/Hz one-sided
(positive frequencies only), or `N₀/2 = kT/2` two-sided, the convention of
[Chapter 5](05-matched-filter.md). The reference temperature is `T₀ = 290 K`, and the number to
remember is

    k T₀ = 4.00 × 10⁻²¹ W/Hz = −204 dBW/Hz = −174 dBm/Hz.

Noise grows with bandwidth, so a receiver should admit only the band the
signal needs. The echo is a whisper under hiss: the hiss is always there,
and a wider receiver lets in more of it.

**Example 1.18** (Thermal noise `kT₀B`). Compute `kT₀` with
`thermal_noise_power(1.0)`, the noise in 1 MHz, the same with a 3 dB noise
figure (defined next), and the rms voltage of 1 MHz of noise across a
matched 50 Ω load, `√(kT₀B · 50 Ω)`:

```text
--- Example 1.18: Thermal noise kT0 B
  k T0 = 4.0039e-21 W/Hz = -203.98 dBW/Hz = -173.98 dBm/Hz
  B = 1 MHz:            k T0 B   = 4.0039e-15 W = -113.98 dBm
  with F = 3 dB:        k T0 B F = 7.9888e-15 W = -110.98 dBm
  rms noise voltage across 50 ohm in 1 MHz: 0.447 uV
```

In 1 MHz the noise is `4 × 10⁻¹⁵ W`, half a microvolt across 50 Ω, and the
echo of Example 1.17 is 31 dB above it. A 1 GHz SAR or car-radar receiver
starts 30 dB noisier.

#### Noise Figure, Losses and the SNR

Amplifiers and mixers add noise of their own. A receiver's **noise
figure** `F` is the factor by which it degrades the SNR of a source at
`T₀`; equivalently its input noise is `kT₀BF`. A 3 dB noise figure
(`F = 2`) doubles the noise, as if a source at the **effective noise
temperature** `T_e = T₀(F − 1) = 288.6 K` were added. [Chapter 4](04-noise-detection.md) derives
the noise figure of a cascade (Friis 1944). Everything else that weakens
the signal relative to the noise, the radome, the waveguide, the straddle
loss of Example 1.10, an imperfect filter, is lumped into a **loss
factor** `L ≥ 1`. Together:

    SNR = S/(kT₀BFL) = P_t G² λ² σ / ((4π)³ R⁴ k T₀ B F L).

This is the **radar equation**, and two conventions must be explicit.
It is a **single-pulse** SNR: one echo against the noise in one pulse's
bandwidth, not the larger SNR after integrating many pulses ([Chapter 4](04-noise-detection.md)).
And `P_t` is the **peak** power, the power during the pulse; `S` is the
echo's power averaged over carrier cycles (which `|s|²` at complex
baseband gives automatically) and `kT₀BF` the average noise power. With
`B = 1/τ` it equals `Sτ/(kT₀FL)`, received echo energy over one-sided
noise density;
[Chapter 5](05-matched-filter.md) derives it as the matched filter's output and explains why the
real-signal convention writes `2E/N₀`.

The module's `radar_equation_snr` evaluates the formula:

```python
    lam = wavelength(frequency)
    g = from_db10(gain_db)
    signal = (np.asarray(peak_power, dtype=float) * g**2 * lam**2 * np.asarray(rcs, dtype=float)
              / ((4.0 * np.pi) ** 3 * np.asarray(target_range, dtype=float) ** 4))
    noise = thermal_noise_power(bandwidth, noise_figure_db, temperature) * from_db10(losses_db)
    return signal / noise
```

Gain, noise figure and losses go in in dB, as datasheets quote them; the
result is a linear power ratio. Every argument may be an array.

**Example 1.19** (The single-pulse SNR from its pieces). Divide the
received power of Example 1.17 by the noise with `F = 3 dB` and by
`L = 6 dB`, and compare with `radar_equation_snr`:

```text
--- Example 1.19: The single-pulse SNR from its pieces
  S = -82.98 dBm, N = -110.98 dBm, L = 6 dB
  SNR = S/(N L) = 158.230 = 21.99 dB;  radar_equation_snr: 21.99 dB
```

The echo is 27.99 dB above the receiver noise, and the losses leave
21.99 dB, a power ratio of 158. The program checks the module against the
formula written out with the exact SI constants. [Chapter 4](04-noise-detection.md) shows that
about 13 dB suffices to detect a steady target reliably.

#### Exercises

**Exercise 1.21.** Find the effective noise temperature for a 3 dB noise
figure, and the noise in 100 kHz with that noise figure.

<details><summary>Answer</summary>

`T_e = 290 K × (10^{0.3} − 1) = 288.63 K` (the module's
`noise_temperature(3.0)`), and `kT₀BF = −173.98 + 50 + 3 = −120.98 dBm`.

</details>

**Exercise 1.22.** Why not make the receiver bandwidth `0.01/τ` and enjoy
20 dB less noise?

<details><summary>Answer</summary>

The signal is lost too: a filter much narrower than the pulse's spectrum
never lets its output rise to the pulse's full height before the pulse
ends, and the signal falls faster than the noise. The optimum is the
matched filter, with bandwidth of order `1/τ`; [Chapter 5](05-matched-filter.md) computes what
simple filters with `Bτ ≈ 0.4` to `1.4` lose against it.

</details>

### 1.3.3 The Link Budget in Decibels

The radar equation multiplies numbers from `10⁻²³` to `10²⁰`. Engineers
write it as a sum of logarithms, the **link budget**, a column of
additions that can be checked by eye and changed one line at a time.

#### Decibels

A **decibel** is `10 log₁₀` of a power ratio: 10 dB is a factor 10,
3.01 dB a factor 2. An amplitude ratio `a` (voltage, field) is squared
first, giving `20 log₁₀ a` dB, so a factor 2 in voltage is 6.02 dB, the
python-audio course's "six decibels per bit" (its Chapter 1). Every dB in
this book is a power ratio, and the text says so where an amplitude is
converted; the module has `db10`/`from_db10` for powers and
`db20`/`from_db20` for amplitudes. Absolute quantities carry a reference:
**dBW** (1 W), **dBm** (1 mW), **dBi** (isotropic gain), **dBsm** (1 m²),
**dB Hz** (1 Hz), **dB m²** (1 m²). Logarithms turn the equation's
products into sums and its fourth root into a division by 40.

The decibel form is for people, not for the computer: a double spans
more than 600 decades with uniform relative precision (the
computational-physics book, §1.1.1), so the linear formula, with
intermediate values near `10²⁰` and `10⁻²¹`, loses nothing.

**Example 1.20** (Decibel conversions). Convert some budget terms and
ratios with `db10`, `db20` and `watts_to_dbm`, and convert back the
received power and the SNR:

```text
--- Example 1.20: Decibel conversions
  1 MW in dBW                         +60.00
  1 MW in dBm                         +90.00
  lambda^2 at 3 GHz in dB m^2         -20.01
  (4 pi)^3 in dB                      +32.98
  power ratio 2                        +3.01
  voltage ratio 2 (power ratio 4)      +6.02
  and back: -82.98 dBm = 5.035e-12 W, 21.99 dB = a power ratio of 158.1
```

`λ²` is −20.01 dB m², not −20, because `c/3 GHz = 9.993 cm`; and
`(4π)³ = 1984` is 32.98 dB, a number radar engineers know by heart.

#### The Budget Column

Taking `10 log₁₀` of the radar equation turns each numerator factor into a
positive line and each denominator factor into a negative one:

    SNR (dB) = P_t (dBW) + 2G (dBi) + λ² (dB m²) + σ (dBsm)
               − (4π)³ − R⁴ (dB m⁴) − kT₀ (dBW/Hz) − B (dB Hz) − F − L.

The units cancel: dBW plus two dB m² minus dB m⁴ minus dBW/Hz minus dB Hz
is a pure ratio. The module's `radar_link_budget` returns these rows as
`(term, dB)` pairs.

**Example 1.21** (The link budget column). Print the S-band budget at
100 km and its sum, checked against `10 log₁₀` of the linear equation:

```text
--- Example 1.21: The link budget column
    P_t   (dBW)         +60.00
    G^2   (dB)          +80.00
    lam^2 (dB m^2)      -20.01
    sigma (dBsm)         +0.00
    -(4 pi)^3           -32.98
    -R^4  (dB m^4)     -200.00
    -kT   (dBW/Hz)     +203.98
    -B    (dB Hz)       -60.00
    -F    (dB)           -3.00
    -L    (dB)           -6.00
    SNR (dB)            +21.99
```

The column adds to 21.99 dB, agreeing with the linear formula to nine
digits. Two giants dominate, the range term at −200 dB and the noise
density at +203.98 dB; the rest are corrections of tens of decibels (the
notebook draws the column as a waterfall). A new target or range changes
one line, and the SNR by that many decibels. A 0.01 m² target (−20 dBsm) gives 1.99 dB at 100 km.

#### The Energy Form and Long Waveforms

With `B = 1/τ`, the factor `P_t/B` is `P_t τ = E`, and

    SNR = E G² λ² σ / ((4π)³ R⁴ k T₀ F L).

Peak power and duration have merged into energy. This **energy form**
applies to any waveform whose whole energy a matched filter collects,
including waveforms that are not pulses. An FMCW (frequency-modulated
continuous-wave) radar, like the automotive sensor, transmits
continuously at low power in frequency sweeps called chirps; an
observation of duration `T` acts like a pulse of energy `P_t T`, and
adding `n` chirps coherently multiplies the SNR by `n`.

**Example 1.22** (The energy form for an automotive FMCW sensor). Take an
illustrative 77 GHz sensor: 10 mW, 20 dBi antennas, a 10 m² car at 150 m,
12 dB noise figure and 3 dB losses, 50 μs chirps, 128 per frame. Use
`radar_equation_snr` with `B = 1/T`, checked against the energy form:

```text
--- Example 1.22: The energy form for an automotive FMCW sensor
  77 GHz (lambda = 3.893 mm), R = 150 m; one 50 us chirp carries E = 500 nJ
    one chirp   (B = 1/T = 20 kHz): SNR = 7.75 dB
    128 chirps  (E x 128, +21.07 dB): SNR = 28.82 dB
```

A hundred-millionth of the S-band radar's peak power detects a car at
150 m, because the range is almost seven hundred times shorter, a factor
of `2 × 10¹¹` in `R⁴`. One chirp gives a marginal 7.75 dB, the frame a
comfortable 28.82 dB. [Chapter 12](12-fmcw-sar.md) returns to FMCW radar.

#### Exercises

**Exercise 1.23.** Write the S-band budget at 150 km. Which line changes,
and what is the SNR?

<details><summary>Answer</summary>

Only `−R⁴`, which becomes `−40 log₁₀(1.5 × 10⁵) = −207.04 dB`, 7.04 dB
lower, so the SNR is 14.95 dB.

</details>

**Exercise 1.24.** Rewrite the radar equation with the pulse energy
`E = P_t τ` and `Bτ = 1`, and explain why a long low-power pulse and a
short high-power pulse of equal energy have the same detection range.
Check with 1 MW × 1 μs and 100 kW × 10 μs.

<details><summary>Answer</summary>

`SNR = E G² λ² σ/((4π)³ R⁴ k T₀ F L)`: only energy on target counts, so a
long low-power pulse (or many pulses integrated, [Chapter 4](04-noise-detection.md)) is as good as
a short powerful one. Both pulses carry 1 J and give 21.99 dB at 100 km.
This is how solid-state radars reach long ranges; the long pulse pays in
resolution unless compressed
([§1.2.3](01-radar-equation.md#123-energy-against-resolution)).

</details>

**Exercise 1.25.** Is a receiver sensitivity of "−110 dBm" meaningful
without a bandwidth? What is the noise floor of an ideal (`F = 1`)
receiver in 1 kHz?

<details><summary>Answer</summary>

No: the noise floor scales with bandwidth, so a sensitivity means
something only with the bandwidth (and SNR) at which it holds. An ideal
receiver in 1 kHz has `−173.98 + 30 = −143.98 dBm`.

</details>

