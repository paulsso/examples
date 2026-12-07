# Chapter 1 — Radar Fundamentals: Echoes, Range and the Radar Equation

Shout into a canyon and time the echo. If it takes two seconds and sound
travels at 343 m/s, the far wall is 343 m away: the sound went there and
back, so the distance is half of what it covered. A radar does the same
with radio waves. It sends a short burst of electromagnetic energy,
listens, and turns the time of the echo into a distance; the name says so,
*RAdio Detection And Ranging*. Everything a radar does, from guiding an
airliner to a runway to imaging the ground from orbit, rests on that
measurement, and on a second question the canyon hides: is the echo loud
enough to hear above the hiss of the receiver?

This chapter answers both questions for the simplest radar, one that
sends plain rectangular pulses. The first half is about *time*: turning a
delay into a range, the limit on range set by how often the radar pulses,
and the blurring of nearby targets unless the pulse's bandwidth is wide.
The second half is about *power*: following the transmitted power to the
target and back, adding the receiver's noise, and arriving at the **radar
equation**, the signal-to-noise budget that decides how far a radar can
see. Its fourth power of range makes long range expensive in a way that
surprises everyone the first time.

Afterwards you can convert between delay and range, choose a pulse
repetition frequency, predict range resolution from bandwidth, and write
and solve the radar equation as a decibel link budget. You will also have
seen where the simple picture breaks: folded echoes that masquerade as
close, weak targets, and the trade between pulse energy and resolution
that only pulse compression escapes. Every number below is printed and checked by
`book/examples/ch01.py`, which calls the course module `radar.py`; the
notebook `notebooks/ch01-radar-equation.ipynb` draws the figures described
here in words. The radar equation's antenna gain is the subject of
[Chapter 2](02-antennas-propagation.md), its cross section of [Chapter 3](03-radar-cross-section.md) and its required SNR of
[Chapter 4](04-noise-detection.md); bandwidth returns in [Chapters 5](05-matched-filter.md) to
[7](07-ambiguity-function.md), and the pulse rate in
[Chapter 8](08-doppler-processing.md).

## 1.1 Echoes and Range

A radar measures distance with a clock. This sub chapter turns the
round-trip time of an echo into a range, introduces the pulse train and
the way a digital receiver stores its samples, and finds the first
fundamental limit: a radar that pulses repeatedly cannot always tell
which pulse an echo belongs to.

### 1.1.1 Timing an Echo

The relation between delay and range is the simplest formula in the book,
and the factor of two in it is the most often forgotten.

#### Shouting in a Canyon

A pulse leaves the radar at `t = 0`, travels at the speed of light `c` to
a target at range `R`, and part of it is scattered back over the same
distance. The echo arrives after the **round-trip delay**

    τ = 2R/c,     and inversely     R = cτ/2.

The speed of light is exact by definition, `c = 299 792 458 m/s`. One
microsecond of delay is `c × 10⁻⁶/2 = 149.896 m` of range: "150 m per
microsecond" is the radar engineer's first rule of thumb. The module's
`delay_from_range` and `range_from_delay` compute `2R/c` and `cτ/2` with
`C_LIGHT = scipy.constants.c`, and accept NumPy arrays.

The canyon analogy is close: both measurements are stopwatch readings
of a wave of fixed speed. Only the scale differs. Light is nearly a
million times faster, so a radar's stopwatch must resolve nanoseconds, and its
"shout" must be extraordinarily loud, because, as
[§1.3](01-radar-equation.md#13-the-radar-equation) shows, the echo returns
some 17 orders of magnitude weaker than it left.

Four radars recur throughout the book: an **S-band surveillance radar**
(3 GHz carrier, 10 cm wavelength, the long-range workhorse of air traffic
control), an **airport approach radar** watching about 60 nautical miles
around a runway, a **77 GHz automotive sensor** in a car's bumper, and an
**X-band SAR satellite** (near 10 GHz) imaging the ground from orbit.

**Example 1.1** (Echo delays of four radars). Compute `τ = 2R/c` with
`delay_from_range` for a target at 100 km, an aircraft at 60 nautical
miles (111.12 km; a nautical mile is exactly 1852 m), a car 150 m ahead,
and ground at a slant range of 700 km. The program checks each against
`2R/c` with the exact `c`:

```text
--- Example 1.1: Echo delays of four radars
  S-band surveillance, target at 100 km      R =   100.000 km   delay 2R/c =  667.1282 us
  airport approach radar, 60 nmi             R =   111.120 km   delay 2R/c =  741.3128 us
  77 GHz automotive sensor, car at 150 m     R =     0.150 km   delay 2R/c =    1.0007 us
  X-band SAR satellite, slant range 700 km   R =   700.000 km   delay 2R/c =    4.6699 ms
```

The car radar's microsecond means that centimetres need sub-nanosecond
timing; the satellite's 5 ms means, as Exercise 1.11 shows, that it has
sent many more pulses before the echo returns.

#### The Factor of Two and the Speed of Light

The factor of two is the round trip, and it reappears in the range
resolution `cτ/2` ([§1.2](01-radar-equation.md#12-range-resolution-and-bandwidth)),
the range bin `c/(2f_s)`, the unambiguous range `c/(2·PRF)` and, with a
different meaning, the Doppler shift `2v/λ` of [Chapter 8](08-doppler-processing.md). Forgetting it
halves or doubles every range. Air traffic control works in nautical
miles, and the delay of one nautical mile of range is called a **radar
mile**.

The formula uses the speed of light in vacuum. Air has a refractive index
`n` of about `1 + 3×10⁻⁴` at sea level, so radio waves are slower by the
factor `n`, and a radar that converts time with the vacuum `c` reads
ranges too long by the same factor.

**Example 1.2** (From delay to range: the radar mile and the air).
Convert 1 μs to range and 1 km and 1 nautical mile to delay, check that
`range_from_delay` undoes `delay_from_range`, and find the error at
100 km if the whole path had `n = 1.0003`, so that the true delay is
`2Rn/c`:

```text
--- Example 1.2: From delay to range: the radar mile and the air
  1 us of delay       -> 149.896 m of range
  1 km of range       -> 6.6713 us of delay
  1 nautical mile     -> 12.3552 us of delay (the 'radar mile')
  round trip R -> tau -> R for 123456.789 m: 123456.789 m
  air with n = 1.0003: a target at 100 km reads 100.030 km (error 30.0 m)
```

The rules of thumb are 150 m per microsecond, 6.67 μs per kilometre and
12.36 μs per nautical mile. The atmospheric error `(n − 1)R = 30 m` is an
upper bound, since a real ray climbs into thinner air; precision ranging
corrects for it with an atmospheric model, and [Chapter 2](02-antennas-propagation.md) meets the same
refractive index bending rays over the horizon.

#### Exercises

**Exercise 1.1.** Taking the Earth–Moon distance as 384 400 km, how long
does a Moon radar's echo take? Why can such a radar not wait for each
echo before sending the next pulse?

<details><summary>Answer</summary>

`τ = 2 × 384 400 km/c = 2.5644 s`. Waiting for every echo would allow
less than one pulse every 2.5 s; a Moon radar keeps several pulses in
flight, which is harmless because the Moon's range is known in advance
(compare Exercise 1.11).

</details>

**Exercise 1.2.** To what accuracy must the delay be measured for a range
accuracy of 1 m? Of 10 cm?

<details><summary>Answer</summary>

`Δτ = 2ΔR/c`: 6.671 ns for 1 m and 0.6671 ns for 10 cm. Radars reach such
accuracies by interpolating the smooth matched-filter output ([Chapter 5](05-matched-filter.md)),
not by counting with a faster clock.

</details>

**Exercise 1.3.** In a *bistatic* radar the transmitter and receiver are
apart. What set of target positions is consistent with a measured delay
`τ`, and what does it become when they coincide?

<details><summary>Answer</summary>

The delay measures the total path: `R_t + R_r = cτ`. The points with a
constant sum of distances to two foci form an ellipsoid with the
transmitter and receiver at its foci. When the foci merge it becomes the
sphere `R = cτ/2`.

</details>

### 1.1.2 Pulses, Fast Time and Slow Time

A radar sends a regular train of pulses, and its receiver stores each
listening interval as a row of a matrix. This vocabulary is used in every
later chapter.

#### The Pulse Train

A pulsed radar transmits a pulse of width `τ` every **pulse repetition
interval** (PRI) `T_r`; the **pulse repetition frequency** is
`PRF = 1/T_r`. During the pulse the transmitter delivers its **peak
power** `P_t`; between pulses it is silent and the receiver listens. The
**duty cycle** is

    d = τ/T_r = τ·PRF,

the **average power** is `P_avg = P_t d`, and the pulse energy is
`E = P_t τ = P_avg T_r`. A lighthouse is the picture: the brightness of a
flash is the peak power, how often it flashes the PRF, and its electricity
bill the average power. Two lighthouses with the same bill can make short,
blinding flashes or long, dim ones.

A single antenna usually transmits and receives, so the receiver is
protected while the pulse goes out, and echoes returning in that time are
lost. The first `cτ/2` of range is a **blind zone**, lengthened in practice
by the receiver's recovery time (Exercise 1.5).

**Example 1.3** (Duty cycle, average power and the blind zone). Compare
the S-band radar of this chapter (`P_t = 1 MW`, `τ = 1 μs`,
`PRF = 1 kHz`) with a solid-state radar of the same PRF that can produce
only 10 kW but hold it for 100 μs:

```text
--- Example 1.3: Duty cycle, average power and the blind zone
  S-band surveillance      P_t =    1000 kW  tau =     1 us  PRF = 1000 Hz: duty 0.001, P_avg = 1.0 kW, E = 1.00 J, blind zone 0.150 km
  long-pulse solid state   P_t =      10 kW  tau =   100 us  PRF = 1000 Hz: duty 0.100, P_avg = 1.0 kW, E = 1.00 J, blind zone 14.990 km
```

Both average 1 kW and put 1 J into every pulse. The vacuum tube of the
first concentrates that joule into a megawatt microsecond; the
transistors of the second cannot survive megawatts and spread it a
hundred times longer. [§1.3.3](01-radar-equation.md#133-the-link-budget-in-decibels)
shows the two detect equally well. But the long pulse leaves a 15 km
blind zone and, as [§1.2](01-radar-equation.md#12-range-resolution-and-bandwidth)
shows, blurs targets over 15 km of range unless it is modulated.

#### Sampling the Echo: Range Bins

A digital receiver samples the echo at a rate `f_s`. Samples `1/f_s`
apart are `c/(2f_s)` apart in range, one **range bin**. Each PRI yields
`f_s/PRF` samples, stored as one row of a matrix starting when the pulse
leaves; successive PRIs fill successive rows. The index along a row is
**fast time** (microseconds per step) and down a column **slow time**
(one PRI per step). A column is the history of one range bin, from which
[Chapter 8](08-doppler-processing.md) extracts Doppler; this chapter reads along the rows.

The module's `simulate_pulse_echoes` builds such a matrix. It writes one
long receive record in which pulse `k` leaves at sample `k·f_s/PRF`, adds
each target's complex amplitude `a` to the `τf_s` samples that start at
its delay rounded to the nearest sample, and only then cuts the record
into rows of `f_s/PRF` samples. Because of that last step, an echo that
arrives after the next pulse has left lands automatically in the next
row, the subject of
[§1.1.3](01-radar-equation.md#113-unambiguous-range-and-second-time-around-echoes).

**Example 1.4** (Range bins: where one echo lands in the data). Simulate
two PRIs of a 1 μs pulse at 1 kHz, sampled at 10 MHz, with one target at
60 km, whose exact delay is `2Rf_s/c = 4002.769` samples:

```text
--- Example 1.4: Range bins: where one echo lands in the data
  fs = 10 MHz: 10000 fast-time samples per PRI, range bin c/(2 fs) = 14.990 m
  target at 60 km: delay x fs = 4002.769 samples -> echo occupies samples 4003..4012 (10 samples = tau fs)
  first echo sample sits at 60.0035 km; quantization error +3.46 m (at most half a bin, 7.49 m)
  row 1 (the next PRI) holds the same echo at the same samples: True
```

The echo starts at the rounded delay and lasts `τf_s = 10` samples; the
3.46 m error is the rounding to the sample grid, at most half a bin. A
stationary target makes a vertical stripe down the matrix, a moving one a
slanted stripe, where [Chapter 8](08-doppler-processing.md) begins.

#### Complex Baseband and the Echo's Phase

The samples are complex, and why matters for every later chapter. The
transmitted signal is a carrier at `f_c` shaped by a slowly varying
**complex envelope** `s(t)`:

    x(t) = Re{ s(t) e^{i2πf_c t} }.

For the plain pulse `s(t)` is 1 during the pulse and 0 otherwise. The
receiver multiplies the incoming signal by `2e^{−i2πf_c t}` and low-pass
filters it, which removes the carrier and keeps the envelope. This is
**complex baseband**, the representation of every signal in this book and
in `radar.py`: complex samples at a rate set by the bandwidth of `s`, not
by the carrier. For the echo from range `R`, delayed by `τ = 2R/c`,

    x(t − τ) = Re{ s(t − τ) e^{−i2πf_c τ} e^{i2πf_c t} },

so its baseband version is

    s(t − τ) e^{−i4πR/λ},     λ = c/f_c.

This fixes the book's sign convention: **carriers are written
`e^{+i2πf_c t}`, and an echo from range `R` carries the phase `−4πR/λ`.**
The phase turns through a full cycle for every half wavelength of range,
5 cm at 3 GHz. A closing target shortens `R`, so its phase *increases*
with time, at the positive Doppler frequency `f_D = 2v_r/λ` of a target
closing at speed `v_r`. `simulate_pulse_echoes` leaves this phase to the
amplitude `a` you pass; [Chapter 8](08-doppler-processing.md)'s `slow_time_samples` computes it pulse
by pulse.

**Example 1.5** (Complex baseband: the echo's phase is `−4πR/λ`). Check
the convention with a real passband simulation: sample a 1 μs echo
`cos(2πf_c(t − 2R/c))` at 64 samples per carrier cycle, multiply by
`2e^{−i2πf_c t}`, and average over the pulse's 3000 whole cycles, which
removes the `2f_c` term as the low-pass filter would. Then move the
target out by `λ/8` and `λ/4`:

```text
--- Example 1.5: Complex baseband: the echo's phase is -4 pi R / lambda
  carrier 3 GHz, lambda = 9.9931 cm; z = mean of 2 cos(2 pi f_c (t - 2R/c)) exp(-i 2 pi f_c t):
    R = 60 km + 0.0000 cm: |z| = 1.000000, arg z = +1.6166, -4 pi R/lambda = +1.6166 (mod 2 pi)
    R = 60 km + 1.2491 cm: |z| = 1.000000, arg z = +0.0458, -4 pi R/lambda = +0.0458 (mod 2 pi)
    R = 60 km + 2.4983 cm: |z| = 1.000000, arg z = -1.5250, -4 pi R/lambda = -1.5250 (mod 2 pi)
  lambda/8 farther: phase -1.5708 rad; lambda/4 farther: 3.1416 rad (pi)
```

The demodulated phase is `−4πR/λ` reduced to `(−π, π]`, with the pulse's
amplitude 1. Moving out by `λ/8` lengthens the round trip by `λ/4` and
turns the phase by `−π/2`; `λ/4` turns it by `π` and flips the echo's
sign. Two echoes a quarter wavelength apart in range can therefore
cancel, the origin of the RCS fluctuations of [Chapter 3](03-radar-cross-section.md) and of
Exercise 1.13.

#### Exercises

**Exercise 1.4.** A radar transmits 25 kW pulses of 20 μs at a PRF of
2 kHz. Find its duty cycle, average power and pulse energy, and compare
with the S-band radar.

<details><summary>Answer</summary>

`d = 0.04`, `P_avg = 1.0 kW` and `E = 0.50 J`. The average power is the
same, but each pulse carries half the energy, so single-pulse detection
is 3 dB worse; integrating the twice as many pulses wins it back
([Chapter 4](04-noise-detection.md)).

</details>

**Exercise 1.5.** A radar uses 10 μs pulses, and its receiver needs 2 μs
after transmission to recover. What is its minimum range?

<details><summary>Answer</summary>

No echo arriving within 12 μs can be received, so
`R_min = c × 12 μs/2 = 1798.8 m`.

</details>

**Exercise 1.6.** What sample rate gives 5 m range bins, and how many
samples does a 1 ms PRI then hold?

<details><summary>Answer</summary>

`f_s = c/(2 × 5 m) = 29.98 MHz`, and 29 979 samples. Fine sampling does
not by itself give fine resolution
([§1.2.1](01-radar-equation.md#121-resolving-two-targets)).

</details>

**Exercise 1.7.** A target at 3 GHz moves 1 cm closer between two pulses.
How does its baseband phase change?

<details><summary>Answer</summary>

`ΔR = −1 cm` changes `−4πR/λ` by `+4π × 0.01/0.099931 = +1.2575 rad
= +72.05°`. The phase advances because the path shortens: that is the
positive Doppler shift of a closing target.

</details>

### 1.1.3 Unambiguous Range and Second-Time-Around Echoes

An echo that arrives some time after a pulse might be that pulse's echo
from a near target, or an earlier pulse's echo from a far one.

#### Which Pulse Was That?

An echo arriving a time `t` after the latest pulse is naturally assigned
the range `ct/2`. But it might equally be the echo of the previous pulse,
from `ct/2 + cT_r/2`, or of the one before. Identical pulses give the
receiver no way to tell, so ranges are **unambiguous** only up to

    R_u = c T_r/2 = c/(2·PRF),

and a target at true range `R` appears at the **apparent range**
`R_app = R mod R_u`. This is the strobe-lit wagon wheel of old films: a
camera sampling 24 times a second cannot tell whether a spoke advanced a
little or a little plus one spoke spacing, and a radar sampling once per
PRI cannot tell whether an echo took a little time or a little time plus
one PRI. An echo that arrives after the next pulse has left is a
**second-time-around echo**.

The module's `unambiguous_range(prf)` returns `c/(2·PRF)` and
`apparent_range(target_range, prf)` returns `R mod R_u`. A long `R_u`
needs a low PRF, but [Chapter 8](08-doppler-processing.md) shows that a low PRF folds the Doppler
shifts of fast targets in the same way; that tension fixes the PRF of
every pulsed radar.

**Example 1.6** (Unambiguous range and apparent ranges). Where do targets
at 60, 160 and 250 km appear at PRFs of 1 kHz and 1.1 kHz?

```text
--- Example 1.6: Unambiguous range and apparent ranges
  PRF   1000 Hz: R_u =  149.896 km;  60 km ->  60.000 km, 160 km ->  10.104 km, 250 km -> 100.104 km
  PRF   1100 Hz: R_u =  136.269 km;  60 km ->  60.000 km, 160 km ->  23.731 km, 250 km -> 113.731 km
```

The 160 and 250 km targets fold once. A ten per cent change of PRF moves
folded targets by kilometres and leaves true ones in place, the key to
resolving the ambiguity.

#### Watching the Fold in Simulated Data

A radar processor passes each row through a **matched filter**, which
correlates the samples with a copy of the transmitted pulse. [Chapter 5](05-matched-filter.md)
shows it is the best linear filter for a known pulse in white noise; here
it is enough that its output peaks where the echo starts, with height
proportional to the echo's amplitude times the pulse length. The module's
`fft_correlate(x, h)` computes `y[n] = Σ_k x[k + n] h*[k]` by FFT,
zero-padding to at least `len(x) + len(h) − 1` points so that the FFT's
circular correlation equals the linear one (the python-audio course,
Chapter 8, derives the FFT and the padding). Discarding the first
`len(h) − 1` outputs makes index `n` mean "the pulse starts at sample
`n`", so the output index is a range bin.

**Example 1.7** (A second-time-around echo in simulated data). Simulate
three PRIs at 1 kHz with targets at 60 km and 160 km. Echo power falls as
`R⁻⁴` ([§1.4.1](01-radar-equation.md#141-the-fourth-power-law-of-range)),
so amplitude falls as `R⁻²`: amplitude 1 for the near target and
`(60/160)² = 0.1406` for the far one. Matched-filter each row and list the
peaks:

```text
--- Example 1.7: A second-time-around echo in simulated data
  amplitudes 1 (60 km) and (60/160)^2 = 0.1406 (160 km); range bin 14.99 m:
    PRI 0: peaks at 60.003 km (|y| = 10.000)
    PRI 1: peaks at 10.103 km (|y| = 1.406), 60.003 km (|y| = 10.000)
    PRI 2: peaks at 10.103 km (|y| = 1.406), 60.003 km (|y| = 10.000)
  folded echo / near echo: -17.04 dB = 40 log10(60/160)
```

In PRI 0 only the 60 km target answers: pulse 0's echo from 160 km takes
1067 μs, longer than the 1000 μs PRI. It lands 67.4 μs into PRI 1, which
the processor, measuring from the latest pulse, reads as 10.103 km,
within half a bin of the predicted 10.104 km. Its peak, 1.406 against 10,
is the amplitude ratio times the 10-sample pulse; in power it is
`−17.04 dB = 40 log₁₀(60/160)`, the `R⁻⁴` law. The far target is *missing* from the first PRI, as in a real radar just
switched on; unlike a real radar, the simulation does not lose echoes that
return while a later pulse is being sent (**eclipsing**).

#### Unfolding with Staggered PRFs

Two PRFs can do what one cannot. Each says the true range is on a ladder
of candidates `R_app + kR_u`, `k = 0, 1, 2, …`, and the ladders have
different spacings; the true range is the rung they share. This is the
Chinese remainder theorem: a number known modulo two coprime moduli is
known modulo their product. The ladders eventually coincide again. Ten
PRIs at 1000 Hz last exactly as long as eleven at 1100 Hz (10 ms), so the
pair behaves like a single PRF of 100 Hz, the greatest common divisor:

    R_u,pair = c/(2 · gcd(PRF₁, PRF₂)).

**Example 1.8** (Unfolding a range with two PRFs). List four candidates at
each PRF for the 160 km target, find the pair that agrees, and compute
the combined unambiguous range:

```text
--- Example 1.8: Unfolding a range with two PRFs
  PRF   1000 Hz candidates (km):   10.104,  160.000,  309.896,  459.792
  PRF   1100 Hz candidates (km):   23.731,  160.000,  296.269,  432.539
  the only candidates that agree: 160.000 km and 160.000 km
  the pair repeats only after c/(2 x 100 Hz) = 1498.96 km (= 10 R_u(1 kHz) = 11 R_u(1.1 kHz))
```

The ladders share one rung, 160 km. The program also checks that every
whole-kilometre range below 1498.96 km gives a distinct pair of apparent
ranges, and that 160 + 1498.96 km would mimic 160 km. Real radars use
three or more PRFs, because noise blurs each apparent range by a bin and
two ladders can agree by accident, and several targets must be matched to
the right rungs. [Chapter 8](08-doppler-processing.md) applies the same residue arithmetic to Doppler.

#### Exercises

**Exercise 1.8.** What PRF gives an unambiguous range of 300 km?

<details><summary>Answer</summary>

`PRF = c/(2R_u) = 499.65 Hz`, or any lower PRF.

</details>

**Exercise 1.9.** An airport approach radar must range aircraft out to
60 nautical miles without ambiguity. What is its highest PRF? Why do such
radars nevertheless stagger the PRF?

<details><summary>Answer</summary>

`PRF ≤ c/(2 × 111.12 km) = 1349.0 Hz`. Echoes from beyond 60 nmi (large
aircraft, mountains, weather) still fold in; staggering makes them jump
from pulse to pulse so they can be rejected. It also moves the blind
speeds of the moving-target filters of [Chapter 8](08-doppler-processing.md).

</details>

**Exercise 1.10.** An aircraft closes on the S-band radar at 300 m/s, so
its Doppler shift is `f_D = 2v_r/λ`. What PRF samples that shift without
ambiguity, and what is that PRF's unambiguous range?

<details><summary>Answer</summary>

`f_D = 2 × 300/0.099931 = 6004.2 Hz`. Complex samples are unambiguous over
a band of width PRF, so `±6.0 kHz` needs `PRF ≥ 12.01 kHz`, whose `R_u` is
only 12.48 km. [Chapter 8](08-doppler-processing.md) develops this trade.

</details>

**Exercise 1.11.** A SAR satellite at a slant range of 700 km pulses at
5 kHz. How many pulses are in flight when an echo returns, and at what
apparent range does the ground appear? Why is this acceptable?

<details><summary>Answer</summary>

The delay is 4.6699 ms, 23.35 PRIs, so 23 pulses are in flight and the
apparent range is `700 − 23 × 29.979 = 10.477 km`. The geometry is known:
the beam illuminates a swath a few tens of kilometres wide at a known
slant range, so the integer number of PRIs is known in advance. The PRF
need only keep the swath's echoes between transmissions.

</details>

