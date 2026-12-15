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

    x(t) = √2 Re{ s(t) e^{i2πf_c t} },

where the `√2` makes `|s|²` the power averaged over a carrier cycle. For
the plain pulse `s(t)` is 1 during the pulse and 0 otherwise. The
receiver multiplies the incoming signal by `√2 e^{−i2πf_c t}` and low-pass
filters it, which removes the carrier and keeps the envelope. This is
**complex baseband**, the representation of every signal in this book and
in `radar.py`: complex samples at a rate set by the bandwidth of `s`, not
by the carrier. For the echo from range `R`, delayed by `τ = 2R/c`,

    x(t − τ) = √2 Re{ s(t − τ) e^{−i2πf_c τ} e^{i2πf_c t} },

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
`√2 cos(2πf_c(t − 2R/c))` at 64 samples per carrier cycle, multiply by
`√2 e^{−i2πf_c t}`, and average over the pulse's 3000 whole cycles, which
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

## 1.2 Range Resolution and Bandwidth

A radar must also *separate* targets that are close together: an airliner
and the aircraft following it, two cars in adjacent lanes. This sub
chapter finds how close two targets can be and still appear as two, first
in terms of pulse length and then, more fundamentally, of bandwidth, and
ends with the dilemma that follows: the long pulses that carry the most
energy are the ones that blur.

### 1.2.1 Resolving Two Targets

Two targets at nearly the same range return two echoes at nearly the same
time. Whether the radar sees two depends on how much they overlap.

#### When Echoes Overlap

Two point targets `ΔR` apart return echoes `2ΔR/c` apart in time. A
rectangular pulse of width `τ` returns an echo lasting `τ`, so the echoes
overlap while `2ΔR/c < τ` and just stop overlapping at the **range
resolution** of an uncoded pulse,

    ΔR = cτ/2,

149.9 m for 1 μs, which the module's `pulse_range_resolution` returns.
In the canyon, a clap returns two distinct claps from two cliff faces a
few metres apart in depth; a long held note returns one long note with a
ragged ending. A short sound resolves, a long one blurs.

The matched filter makes the overlap more interesting. Correlating a
rectangular pulse of `N = τf_s` samples with itself gives a **triangle**,
`N − |k|` at lag `k` (Exercise 1.12). Two equal, in-phase echoes `d`
samples apart give the sum of two triangles. Between the peaks one falls
with slope −1 while the other rises with slope +1, so the sum is **flat**
at height `2N − d` wherever both are nonzero. For `d < N` that flat stretch
joins the peaks into one plateau with no dip; for `d > N` each triangle has
fallen to `N − d/2` at the midpoint, the sum `2N − d` is below the peaks,
and a dip separates two maxima.

**Example 1.9** (Two equal echoes through the matched filter). Simulate
two equal, in-phase targets near 30 km, `d` samples apart, with
`simulate_pulse_echoes` at 10 MHz (`N = 10`), matched-filter with
`fft_correlate`, and count the maxima, a flat run counting as one point:

```text
--- Example 1.9: Two equal echoes through the matched filter
     d   spacing    peaks   output between them (re a single echo's peak)
     5     74.9 m     1      max 1.50, min 1.50  (flat top)
    10    149.9 m     1      max 1.00, min 1.00  (flat top)
    15    224.8 m     2      max 1.00, min 0.50  (dip to -6.02 dB)
    20    299.8 m     2      max 1.00, min 0.00  (zero midway)
```

At 75 m the targets give one flat top of height 1.5. At exactly
`cτ/2 = 149.9 m` the top is still flat, at one echo's height. At 225 m two
peaks emerge with a dip to half height, −6.02 dB, and at 300 m the
triangles no longer overlap. So `cτ/2` is the boundary between one maximum
and two. Other criteria, such as the half-power width of one target's
response, differ by factors near one ([Chapter 5](05-matched-filter.md)). The example assumed
equal, in-phase echoes; anti-phase echoes cancel between the peaks and
can look resolved when closer (Exercise 1.13), and a weak echo can hide in
a strong one's triangle.

#### Sampling Is Not Resolution

The range bin `c/(2f_s)` is not the resolution. Resolution is set by the
*signal*: two targets 50 m apart blur into one with a 1 μs pulse however
finely the output is sampled, because the blur is already in the analogue
echo. Sampling too slowly costs something else. The triangle's peak lies
at the target's exact delay, generally between samples; a peak a fraction
`u/τ` of the half-width from the nearest sample is down by
`20 log₁₀(1 − |u|/τ)` dB (an amplitude ratio, hence 20 log₁₀). The worst
case, `u = Δt/2`, is the **straddle loss**, a loss of SNR, not of
resolution.

**Example 1.10** (Sampling is not resolution: the straddle). Compute the
worst-case straddle loss `20 log₁₀(1 − Δt/(2τ))` for a 1 μs pulse sampled at
10, 2 and 1 MHz, checked against a finely tabulated triangle:

```text
--- Example 1.10: Sampling is not resolution: the straddle
  worst-case straddle loss 20 log10(1 - dt/(2 tau)), tau = 1 us:
    fs =   10 MHz: bin   14.99 m, worst-case loss -0.45 dB
    fs =    2 MHz: bin   74.95 m, worst-case loss -2.50 dB
    fs =    1 MHz: bin  149.90 m, worst-case loss -6.02 dB
```

At ten samples per pulse the loss is under half a decibel. At one sample
per pulse a target halfway between samples loses 6.02 dB, which costs
29 % of the detection range of
[§1.4](01-radar-equation.md#14-detection-range-and-its-limits). [Chapter 5](05-matched-filter.md)
computes the average straddle loss.

#### Exercises

**Exercise 1.12.** Show that the matched-filter output of `N` unit
samples, `y[k] = Σ_n x[n + k] x[n]`, is `N − |k|` for `|k| < N` and 0
otherwise, and find its half-power width.

<details><summary>Answer</summary>

`x[n + k]x[n]` is 1 where the pulse and its copy shifted by `k` are both
on, for `N − |k|` values of `n`. The output falls to `1/√2` of its peak at
`|k| = N(1 − 1/√2) = 0.293N`, a half-power width of `0.586N` samples, or
`0.586τ`.

</details>

**Exercise 1.13.** Repeat Example 1.9 for two echoes 75 m apart (`d = 5`)
with amplitudes `+1` and `−1`. What is the largest output, and what is the
output midway?

<details><summary>Answer</summary>

Between the peaks the falling triangle and the negated rising one now have
the same slope, −1, so the sum falls linearly from `+d` to `−d` and is
zero midway; around each
peak it is `±d`. The largest output is `d = 5`, half a single echo's 10.
The pair looks resolved although closer than `cτ/2`, with each echo 6 dB
weaker than alone. The in-phase case defines resolution.

</details>

### 1.2.2 Bandwidth Sets Resolution

`ΔR = cτ/2` is stated in terms of duration, but that is a coincidence of
the rectangular pulse. What really sets resolution is bandwidth.

#### The Spectrum of a Pulse

The Fourier transform of a unit rectangular pulse of width `τ` centred on
`t = 0` is

    S(f) = ∫_{−τ/2}^{τ/2} e^{−i2πft} dt = τ sinc(fτ),     sinc x = sin(πx)/(πx),

a main lobe with nulls at `±1/τ, ±2/τ, …` and decaying side lobes. Halve
the pulse and the spectrum doubles in width. Its **bandwidth** is
`B ≈ 1/τ` by any reasonable definition, so

    ΔR = cτ/2 = c/(2B).

This is the general form. [Chapter 5](05-matched-filter.md) proves it: the matched filter's
output is the pulse's autocorrelation, whose Fourier transform is
`|S(f)|²`, so its width is about `1/B` whatever the duration. For a plain
pulse "short" and "wideband" are the same; for other waveforms they are
not, and bandwidth is what counts. Diffraction is the analogy: a narrow
slit gives a wide pattern, because the pattern is the slit's Fourier
transform ([Chapter 2](02-antennas-propagation.md) makes this exact for antennas). It is also the
time–frequency uncertainty principle; the quantum mechanics book, §3.3.2,
proves the corresponding inequality with the same Cauchy–Schwarz argument
[Chapter 5](05-matched-filter.md) uses for the matched filter.

**Example 1.11** (The spectrum of a rectangular pulse). Sample a 1 μs
pulse every nanosecond, take a 2²²-point zero-padded FFT, and measure the
first null and the two-sided half-power width, checked against the root of
`sinc(fτ) = 1/√2` by bisection:

```text
--- Example 1.11: The spectrum of a rectangular pulse
  tau = 1 us sampled every 1 ns, FFT of 4194304 points:
    first spectral null at 0.9999 MHz (1/tau = 1 MHz)
    3-dB (half-power) bandwidth, two-sided: 0.8860 MHz (0.886/tau)
    from sinc(f tau) = 1/sqrt 2 by bisection: two-sided 0.8859/tau
```

The null is at `1/τ` to within the FFT's 238 Hz bin, and the half-power
width is `0.886/τ`. The padding only interpolates the spectrum (the
python-audio course, Chapter 8). Null to null (`2/τ`), half power
(`0.886/τ`) or the matched filter's noise bandwidth (exactly `1/τ`,
[Chapter 5](05-matched-filter.md)): all are `1/τ` up to a factor of order one, and the radar
convention is `B = 1/τ`.

#### Resolution across Four Radars

With `ΔR = c/(2B)` every radar's resolution follows from its bandwidth.

**Example 1.12** (Resolution set by bandwidth, for four radars). Compute
`c/(2B)` with `pulse_range_resolution(1/B)` for the S-band radar's 1 μs
pulse, an approach radar with a similar pulse, a SAR satellite with a
300 MHz chirp, and a 77 GHz car radar sweeping 1 GHz or 4 GHz (the
77–81 GHz band allows 4 GHz):

```text
--- Example 1.12: Resolution set by bandwidth, for four radars
  S-band surveillance, 1 us pulse    B =      1 MHz   c/(2B) =  149.8962 m
  airport approach radar, 1 MHz      B =      1 MHz   c/(2B) =  149.8962 m
  X-band SAR, 300 MHz chirp          B =    300 MHz   c/(2B) =    0.4997 m
  77 GHz automotive, 1 GHz sweep     B =   1000 MHz   c/(2B) =    0.1499 m
  77 GHz automotive, 4 GHz sweep     B =   4000 MHz   c/(2B) =    0.0375 m
```

150 m suffices for air traffic, where aircraft are kept much further
apart. Half-metre SAR cells show individual cars, and 15 cm or 4 cm lets
a car radar separate a pedestrian from a parked car. None of the last
three uses a short pulse: a 0.25 ns pulse would have to carry its whole
energy in a quarter of a nanosecond. They spread the bandwidth over a long
waveform instead, which resolves the next section's dilemma.

#### Exercises

**Exercise 1.14.** What bandwidth gives 15 cm range resolution, and how
long would an uncoded pulse with that bandwidth be?

<details><summary>Answer</summary>

`B = c/(2 × 0.15 m) = 999.3 MHz`, about 1 GHz, and `τ = 1/B ≈ 1.0 ns`.

</details>

**Exercise 1.15.** Derive `S(f) = τ sinc(fτ)` and show that the half-power
points satisfy `sinc(x) = 1/√2` with `x = fτ`. Why does an amplitude ratio
of `1/√2` mean half power?

<details><summary>Answer</summary>

`∫_{−τ/2}^{τ/2} e^{−i2πft} dt = (e^{iπfτ} − e^{−iπfτ})/(i2πf) = τ sinc(fτ)`.
The energy spectrum `|S|²` halves where `|sinc(fτ)| = 1/√2`, at
`x = 0.443`. Power goes as amplitude squared, so an amplitude ratio `a` is
`20 log₁₀ a` dB, and `1/√2` is `−3.01 dB`.

</details>

### 1.2.3 Energy against Resolution

Detection depends on a pulse's energy
([§1.3](01-radar-equation.md#13-the-radar-equation)), resolution on its
bandwidth. A plain pulse ties the two together.

#### Energy on Target

A pulse carries `E = P_t τ`. With a matched receiver bandwidth
`B = 1/τ`, the radar equation's SNR is proportional to `P_t/B = E`
([§1.3.3](01-radar-equation.md#133-the-link-budget-in-decibels)), so pulses
of equal energy detect equally well. Peak power is limited by hardware: a
vacuum tube gives megawatts, a transistor hundreds of watts. A
transistor radar must make long pulses to put enough energy on the
target, and a long plain pulse has narrow bandwidth and coarse resolution.

**Example 1.13** (Same energy, different pulses). Give the S-band radar's
1 J as 1 MW for 1 μs and as 10 kW for 100 μs, each with `B = 1/τ`, and
compute the SNR at 100 km with `radar_equation_snr` and the resolution:

```text
--- Example 1.13: Same energy, different pulses
  P_t =   1000 kW, tau =     1 us (B = 1/tau): E = 1.00 J, SNR at 100 km 21.99 dB, resolution    149.9 m
  P_t =     10 kW, tau =   100 us (B = 1/tau): E = 1.00 J, SNR at 100 km 21.99 dB, resolution  14989.6 m
```

The SNR is the same: 20 dB less peak power is repaid exactly by 20 dB less
noise in the narrower band. The resolution is a hundred times worse; an
approach radar using this pulse could not separate an aircraft on final
approach from the one behind it.

#### A Chirping Bird: Pulse Compression in Preview

The way out is to break the tie between duration and bandwidth. Sweep the
long pulse's frequency across a band `B`, as a bird's chirp sweeps in
pitch. Such a **linear FM** or **chirp** pulse lasts `T` but has bandwidth
`B`, with `BT ≫ 1` possible. Its matched filter delays the early
frequencies and advances the late ones so that all emerge together,
squeezing the chirp into a click about `1/B` wide. This **pulse
compression** ([Chapter 6](06-pulse-compression.md)) gives the energy of a long pulse and the
resolution `c/(2B)` of a short one; the **time–bandwidth product** `BT`
is the compression ratio.

**Example 1.14** (A chirp squeezed into a click). Generate a chirp of
`B = 1 MHz` and `T = 100 μs` with `lfm_chirp`, measure its frequency with
`instantaneous_frequency`, compress it with `pulse_compress` and measure
the result with `compressed_pulse_metrics`:

```text
--- Example 1.14: A chirp squeezed into a click
  linear FM pulse: B = 1 MHz, T = 100 us, time-bandwidth product BT = 100
  instantaneous frequency sweeps -499.0 kHz -> +499.0 kHz
  compressed: peak |y| = 1000.0 (= number of samples), 3-dB width 0.885 us, i.e. 132.6 m
```

The frequency sweeps the 1 MHz band (measured between samples, hence
499 kHz at the ends). The peak,
1000, is the number of unit samples: the filter gathered the whole energy
of the 100 μs pulse. The half-power width, 0.885 μs, is `0.886/B`, the
plain 1 μs pulse's spectral width turned into time, or 132.6 m, against
15 km for the uncompressed pulse. In the language of the uncertainty
principle the chirp sits far above the minimum, as does the chirped,
spreading Gaussian of the quantum mechanics book, §3.3.3; a radar
engineer welcomes that excess.

#### Exercises

**Exercise 1.16.** A solid-state radar sends a 100 μs chirp sweeping
1 MHz. What is its compression ratio and its blind zone? Why does
compression not shrink the blind zone?

<details><summary>Answer</summary>

`BT = 100`. The blind zone is set by the time the transmitter is on,
`cT/2 = 14.99 km`: the receiver still cannot listen while the pulse goes
out. Such radars add a short "fill" pulse to cover near ranges.

</details>

**Exercise 1.17.** Why not simply make the pulse shorter and its peak
power higher until the energy is enough and the resolution fine?

<details><summary>Hint</summary>

Consider what limits peak power: the voltage a tube or transistor can
stand, arcing in the waveguide at high fields, the power supply, and
detectability by others. Average power is the same either way. Compare
Example 1.14, which reaches 1 MHz of bandwidth at a hundredth of the peak
power.

</details>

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

Gain, noise figure and losses are passed in dB, as datasheets quote them; the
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
density at +203.98 dB; the rest are corrections of tens of decibels. A
new target or range changes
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

## 1.4 Detection Range and Its Limits

Turned around, the radar equation gives the range at which the SNR falls
to the minimum a detector needs: the **maximum detection range**, the
number most often quoted for a radar. This sub chapter derives it, shows
how little more power buys, and ends where the simple picture misleads.

### 1.4.1 The Fourth-Power Law of Range

The SNR falls as `R⁻⁴`, and everything distinctive about radar range
follows from that exponent.

#### Two Inverse Squares

A one-way radio link suffers one inverse-square spreading, so its
received power falls as `R⁻²`. A radar suffers two, because the target is
not a mirror returning the beam intact but a scatterer that becomes a new,
weak source ([§1.3.1](01-radar-equation.md#131-following-the-power)). In
decibels,

    SNR(R) = SNR(R₀) − 40 log₁₀(R/R₀),

a line of slope −40 dB per decade on a logarithmic range axis. Doubling
the range costs `40 log₁₀ 2 = 12.04 dB`, a factor of 16, where a one-way
link pays 6.02 dB. With a torch and a mirror ball: at twice the distance
the ball receives four times less light, and its glint, spreading back,
arrives four times weaker again.

**Example 1.23** (SNR against range: 40 dB per decade). Evaluate
`radar_equation_snr` for the S-band radar from 10 to 1000 km in one
vectorized call, checking each value against
`SNR(100 km) − 40 log₁₀(R/100 km)`:

```text
--- Example 1.23: SNR against range: 40 dB per decade
  R =     10 km   SNR =  +61.99 dB
  R =     50 km   SNR =  +34.03 dB
  R =    100 km   SNR =  +21.99 dB
  R =    150 km   SNR =  +14.95 dB
  R =    200 km   SNR =   +9.95 dB
  R =    300 km   SNR =   +2.91 dB
  R =   1000 km   SNR =  -18.01 dB
  doubling the range (100 -> 200 km) costs 12.04 dB; one decade costs 40.00 dB
  a one-way (R^-2) link would pay 6.02 dB per doubling
```

Between 10 and 1000 km the SNR spans 80 dB, a factor of `10⁸`.

#### The Maximum Detection Range

A detector declares a target when the SNR exceeds `SNR_min`. Setting
`SNR(R) = SNR_min`,

    R_max = [ P_t G² λ² σ / ((4π)³ k T₀ B F L SNR_min) ]^{1/4}.

The module's `max_detection_range` evaluates the bracket as the SNR at
1 m over `SNR_min`:

```python
    snr_at_1m = radar_equation_snr(peak_power, gain_db, frequency, rcs, 1.0, bandwidth,
                                   noise_figure_db, losses_db, temperature)
    return (snr_at_1m / from_db10(snr_required_db)) ** 0.25
```

From any range `R₀` with known SNR, the ratio of SNRs is the fourth power
of the ratio of ranges, so

    R_max = R₀ · 10^{(SNR(R₀) − SNR_min)/40}     (SNRs in dB).

Every 40 dB of surplus is a factor of ten in range. `SNR_min` comes from
detection theory ([Chapter 4](04-noise-detection.md)): noise alone sometimes crosses a threshold (a
**false alarm**) and a weak echo sometimes stays below it (a **missed
detection**). Fixing the false-alarm probability `P_fa` sets the
threshold, and the SNR then sets the detection probability `P_d`. A common
specification, `P_d = 0.9` at `P_fa = 10⁻⁶` for a steady target, needs
about 13.2 dB, from the statistics of a sine wave in noise (Rice 1945;
Marcum 1960).

**Example 1.24** (The maximum detection range). Compute `R_max` for
13.2 dB with `max_detection_range`, from the 100 km SNR, and by bisection
on `SNR(R) = 13.2 dB`, and ask the module's detection theory for the
exact requirement:

```text
--- Example 1.24: The maximum detection range
  steady target, P_d = 0.9 at P_fa = 1e-6 needs 13.18 dB (Chapter 4); the course uses 13.2 dB
  closed form   R_max = 165.89 km
  R0 10^((SNR(R0) - 13.2)/40) with R0 = 100 km: 165.89 km
  bisection on SNR(R) = 13.2 dB: 165.89 km
  unambiguous range at PRF 1 kHz: 149.90 km
  at exactly 13.2 dB the module's detection_probability gives P_d = 0.9021
```

All three give 165.89 km. `required_snr_db(0.9, 1e-6)` is 13.18 dB; the
course's rounded 13.2 dB gives `P_d = 0.902`. The line before last is a
warning taken up in
[§1.4.3](01-radar-equation.md#143-where-intuition-fails): the radar
detects targets beyond the range it can measure unambiguously.

#### Exercises

**Exercise 1.26.** At what range does the SNR on 1 m² fall to 0 dB? What
is the range for `P_d = 0.5` at `P_fa = 10⁻⁶`, which needs 11.24 dB
(`required_snr_db(0.5, 1e-6)`)?

<details><summary>Answer</summary>

`100 km × 10^{21.99/40} = 354.7 km` for 0 dB, and
`100 km × 10^{(21.99 − 11.24)/40} = 185.68 km` for `P_d = 0.5`. A coin-toss
detection buys only 12 % more range than 90 %: the requirement changes by
2 dB, the range by its fortieth.

</details>

**Exercise 1.27.** Derive `R_max = R₀ 10^{(SNR(R₀) − SNR_min)/40}`, and
explain the slope of −40 dB per decade.

<details><summary>Answer</summary>

All factors but `R⁻⁴` are equal at `R₀` and `R_max`, so
`SNR(R₀)/SNR_min = (R_max/R₀)⁴`; take `10 log₁₀`. A decade of range is
`10⁴` in `R⁴`, which is 40 dB.

</details>

### 1.4.2 Trading the Parameters

Every factor in the bracket enters the range only as its fourth root.

#### The Tyranny of the Fourth Root

Doubling the transmitter power adds `2^{1/4} = 1.19`, 19 % more range;
sixteen times the power doubles it. The antenna does better because its
gain enters squared, `R_max ∝ G^{1/2}`: doubling the dish's area adds 41 %,
doubling its diameter doubles the range. Lowering the noise figure by
2 dB is worth 58 % more transmitter power, and a target ten times smaller
is seen at 56 % of the range. A factor of ten in any parameter that
enters the equation once changes the range by only 1.78.

**Example 1.25** (What each change buys). Recompute `R_max` for 13.2 dB
with one parameter changed at a time, checking each ratio against the
fourth root:

```text
--- Example 1.25: What each change buys
  baseline                             R_max =  165.89 km  (x 1.0000)
  peak power x 2 (+3.01 dB)            R_max =  197.28 km  (x 1.1892)
  peak power x 16 (+12.04 dB)          R_max =  331.78 km  (x 2.0000)
  gain +3.01 dB (dish area x 2)        R_max =  234.60 km  (x 1.4142)
  gain +6.02 dB (dish diameter x 2)    R_max =  331.78 km  (x 2.0000)
  noise figure 3 dB -> 1 dB            R_max =  186.13 km  (x 1.1220)
  target 0.1 m^2 (-10 dBsm)            R_max =   93.29 km  (x 0.5623)
  bandwidth / 10 (tau = 10 us)         R_max =  295.00 km  (x 1.7783)
```

The last line, a 10 μs pulse at
the same peak power, has ten times the energy and reaches 295 km, but
with ten times coarser resolution unless compressed (Exercise 1.29).

#### Frequency, Aperture and Gain

Frequency enters through `λ²`, and its effect depends on what is held
fixed. A dish of diameter `D` and aperture efficiency `η` has gain
`G = η(πD/λ)²` ([Chapter 2](02-antennas-propagation.md)). With the *dish* fixed, `G²λ² ∝ λ⁻²` and
`R_max ∝ f^{1/2}`: a given antenna reaches further at higher frequency.
With the *gain* fixed, `G²λ² ∝ λ²` and `R_max ∝ f^{−1/2}`: the smaller
antenna that gives the same beam at higher frequency catches less echo.
Both are true; they answer different questions. The equation omits that
atmospheric and rain attenuation grow steeply with frequency ([Chapter 2](02-antennas-propagation.md)),
one reason long-range surveillance stays at L- and S-band.

**Example 1.26** (Frequency at fixed dish and at fixed gain). Find the
diameter of a dish with `η = 0.6` giving 40 dBi at 3 GHz, checked with
`gain_from_aperture`, and recompute `R_max` at 1 and 10 GHz with the same
dish and with the same gain:

```text
--- Example 1.26: Frequency at fixed dish and at fixed gain
  40 dBi at 3 GHz with aperture efficiency 0.6 needs a dish of D = 4.107 m (gain_from_aperture: 40.00 dBi)
     1 GHz: same dish (G = 30.46 dBi) R_max =   95.78 km;  same gain R_max =  287.33 km
    10 GHz: same dish (G = 50.46 dBi) R_max =  302.87 km;  same gain R_max =   90.86 km
```

At 10 GHz the 4.1 m dish has 50.46 dBi and reaches `√(10/3) = 1.83` times
further in free space; a 40 dBi antenna at 10 GHz, only 1.2 m across,
reaches `√(3/10) = 0.55` times as far. At 1 GHz the roles reverse.

#### Exercises

**Exercise 1.28.** Show that `R_max ∝ D` for a dish of diameter `D` at
fixed aperture efficiency, and check with the budget.

<details><summary>Answer</summary>

`G = η(πD/λ)²`, so `G² ∝ D⁴` and `R_max ∝ (G²)^{1/4} ∝ D`. Adding 6.02 dB
of gain doubles `R_max` exactly, from 165.89 km to 331.78 km.

</details>

**Exercise 1.29.** Keep the peak power and lengthen the pulse to 10 μs
with a matched 100 kHz receiver. Find `R_max` and the range resolution.
What would pulse compression to 1 MHz bandwidth give?

<details><summary>Answer</summary>

The bandwidth falls by 10 dB, so the SNR rises by 10 dB and `R_max` by
`10^{10/40}`, to 295.00 km; the resolution coarsens to 1499.0 m. With
compression to 1 MHz the matched filter still collects the whole energy,
so the range stays 295.00 km while the resolution returns to 149.9 m
([Chapter 6](06-pulse-compression.md)).

</details>

**Exercise 1.30.** Which buys more range: twice the transmitter power, or
an amplifier that lowers the noise figure from 3 dB to 1 dB? What else
matters?

<details><summary>Answer</summary>

`×1.189` against `×1.122`, so the transmitter wins on range, but it
doubles prime power and heat and may cost far more. Cost, weight, power
and reliability usually decide.

</details>

### 1.4.3 Where Intuition Fails

Two intuitions remain to be corrected: that a radar can range everything
it detects, and that the single-pulse equation is the whole story.

#### Detecting What You Cannot Range

The maximum detection range depends on power, antenna, noise and target;
the unambiguous range on the PRF alone. Nothing ties them together. The
S-band radar detects 1 m² out to 165.89 km but ranges unambiguously only
to 149.90 km at 1 kHz, so targets in between are detected and folded.
Worse, a processor that believes the apparent range `R_app` will infer an
RCS from the radar equation at that range, `σ_app = σ(R_app/R)⁴`, far too
small.

**Example 1.27** (Detected but misplaced: the apparent RCS). Use the folded
peak of Example 1.7, at 10.103 km and 17.04 dB below the 60 km echo, to
infer the RCS a naive processor would assign, and check that this RCS at
the apparent range gives the SNR of 1 m² at 160 km:

```text
--- Example 1.27: Detected but misplaced: the apparent RCS
  a 1 m^2 target at 160 km appears at 10.103 km; read there, its echo implies
  sigma_app = sigma (R_app/R)^4 = 1.590e-05 m^2 = -47.99 dBsm
  the PRF whose R_u equals R_max: 903.6 Hz
```

A 1 m² aircraft is reported as −47.99 dBsm, smaller than an insect, and
would likely be discarded as clutter, or reported as a phantom close in.
Lowering the PRF to 903.6 Hz so that `R_u = R_max` helps only for 1 m²: a
100 m² aircraft is detected out to `165.89 × 100^{1/4} = 524.59 km` and
folds anyway. Real radars therefore rely on the staggered PRFs of
[§1.1.3](01-radar-equation.md#113-unambiguous-range-and-second-time-around-echoes).

#### What the Single-Pulse Equation Leaves Out

The equation describes one pulse, in free space, on a steady target, with
losses lumped into `L`. Later chapters relax each assumption:

- **Many pulses.** Adding `n` echoes coherently multiplies signal power by
  `n²` and noise power by `n`, so the SNR grows by `n` and the range by
  `n^{1/4}`. Non-coherent integration gains less ([Chapter 4](04-noise-detection.md)); Doppler
  processing is coherent ([Chapter 8](08-doppler-processing.md)).
- **Atmosphere and earth.** Absorption grows with range, so it cannot be
  a constant in `L`; the earth's curvature hides low targets, and ground
  reflection makes the echo oscillate with range ([Chapter 2](02-antennas-propagation.md)).
- **Fluctuating targets.** RCS changes with aspect, and a fluctuating
  target needs more average SNR for the same `P_d` ([Chapter 3](03-radar-cross-section.md)).
- **Clutter.** Echoes from ground, sea and rain often exceed the noise;
  the remedies are Doppler filtering and adaptive thresholds ([Chapters 8](08-doppler-processing.md)
  and [9](09-cfar-clutter.md)).

**Example 1.28** (What the single-pulse equation leaves out). Compute
`R_max` with 10 and 100 pulses integrated coherently, and with a one-way
attenuation of 0.01 dB/km, which the module's
`max_detection_range_attenuated` solves by root finding (for constant
attenuation [Chapter 2](02-antennas-propagation.md#243-atmospheric-attenuation) also gives a closed form); the program
checks it by bisection:

```text
--- Example 1.28: What the single-pulse equation leaves out
    1 pulses added coherently (+ 0.00 dB): R_max =  165.89 km
   10 pulses added coherently (+10.00 dB): R_max =  295.00 km
  100 pulses added coherently (+20.00 dB): R_max =  524.59 km
  atmosphere 0.01 dB/km one way (Chapter 2): R_max = 141.03 km (two-way loss 2.82 dB)
```

Ten coherent pulses reach the 295.00 km of the ten times longer pulse of
Example 1.25 without coarsening the resolution. A seemingly negligible
0.01 dB/km costs 2.82 dB at the new maximum range and cuts it by 15 %:
loss that grows with range bites hardest where the SNR is already
marginal.

#### Exercises

**Exercise 1.31.** How many pulses must the S-band radar integrate
coherently to detect 1 m² at 300 km with 13.2 dB?

<details><summary>Answer</summary>

`n ≥ (300/165.89)⁴ = 10.70`, so 11 pulses, an 11 ms dwell at 1 kHz.

</details>

**Exercise 1.32.** A jammer on an aircraft transmits noise towards the
radar. How does the ratio of echo power to jamming power vary with range,
and what does that imply?

<details><summary>Answer</summary>

Echo `∝ R⁻⁴`, jamming `∝ R⁻²` (one-way), so their ratio `∝ R⁻²`, improving
by 6 dB per halving of range. Far away the jammer wins; inside a
**burn-through range** the echo emerges. The asymmetry of
[§1.4.1](01-radar-equation.md#141-the-fourth-power-law-of-range) is why
even a weak jammer is effective at long range.

</details>

## Further reading

- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill,
  2001.
- M. A. Richards, J. A. Scheer and W. A. Holm (eds.), *Principles of
  Modern Radar: Basic Principles*, SciTech, 2010.
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed.,
  McGraw-Hill, 2014.
- B. R. Mahafza, *Radar Systems Analysis and Design Using MATLAB*, 3rd
  ed., CRC Press, 2013.
- J. B. Johnson, *Thermal agitation of electricity in conductors*,
  Physical Review, 1928.
- H. Nyquist, *Thermal agitation of electric charge in conductors*,
  Physical Review, 1928.
- H. T. Friis, *Noise figures of radio receivers*, Proceedings of the IRE,
  1944.
