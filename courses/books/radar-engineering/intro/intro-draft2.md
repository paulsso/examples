# Introduction

Stand at the mouth of a canyon, shout, and time the echo. Sound covers a
few hundred metres a second, so an echo after a second or two means a wall
a few hundred metres away. A radar does the same with radio waves. It
sends a short burst of electromagnetic energy, listens, and converts the
delay of each echo into a distance. Radio waves travel at
`c = 299 792 458 m/s`, so the delays are microseconds: an echo that
arrives 1 μs after the pulse left came from 149.9 m away, and a target at
100 km answers after 667.13 μs. Everything else in radar engineering
refines that measurement, or decides whether an echo is there at all.

This book teaches radar engineering from the radar equation to synthetic
aperture radar, in twelve chapters, with every number checked by a
program. It is written for a third-year undergraduate in electrical
engineering or physics who knows signals and systems, probability and
basic electromagnetics, and has not met radar. By the end you will be
able to write a radar's signal-to-noise budget in decibels and find its
detection range; to turn a required detection probability into a
required signal-to-noise ratio; to design the matched filter and the
chirped pulse and read a waveform's ambiguity function; to measure
velocity from pulse-to-pulse phase and suppress clutter; to keep the
false-alarm rate constant; to steer a phased array and null a jammer; to
track a target with a Kalman filter; and to form a range–Doppler map with
an automotive FMCW radar and an image with a synthetic aperture. You will
also be able to simulate each stage in a few lines of NumPy, and to say
how far to trust the numbers that come out.

This Introduction says what radar is and why it matters, how the book is
built and in what orders it can be read, what it assumes, how its code is
used, where intuition fails, and the conventions it follows. The
conventions matter more in radar than in most subjects. A factor of 2 in
a noise density, a sign in a Doppler shift or a field ratio taken for a
power ratio each give an answer that looks reasonable and is wrong, so
the last part of this Introduction fixes them once for the whole book.

## What radar is

The word began as an acronym, *ra*dio *d*etection *a*nd *r*anging, and
the two halves name the two jobs. *Ranging* is the measurement of delay,
`τ = 2R/c`, where the factor 2 is the round trip. *Detection* is the
decision, made against noise, that an echo is there at all. Modern radars
measure two more things. The direction of the echo comes from the
antenna, which collects energy from a narrow beam, and the radial velocity
of the target comes from the Doppler effect, which advances the echo's
phase from one pulse to the next. Range, angle and velocity, measured
again and again, become a track; measured along a flight path and
combined coherently, they become an image.

The book follows one transmitted waveform from the antenna to the track,
and the chapters come in the order of the stages it passes through.

| Stage | The question it answers | Chapter |
|---|---|---|
| Transmitter, antenna, path, target, receiver | How much echo power arrives, against how much noise? | 1, 2, 3, 4 |
| Detector | How much signal-to-noise ratio does a reliable decision need? | 4 |
| Matched filter, pulse compression | How can a pulse carry both energy and resolution? | 5, 6 |
| Waveform design | What can a waveform resolve in delay and Doppler at once? | 7 |
| Slow-time processing | How fast is the target moving, and how is clutter removed? | 8 |
| Adaptive threshold | How is the false-alarm rate kept constant in unknown noise and clutter? | 9 |
| Array | How is the beam steered, shaped and kept away from jammers? | 10 |
| Tracker | How do noisy detections become a trajectory? | 11 |
| FMCW and SAR | How do the same ideas give centimetre ranging and an image? | 12 |

### The radars in this book

The theory is general, but the book keeps returning to a few concrete
radars, so that every formula is tied to a number you could measure.

- **An S-band surveillance radar**, the kind that watches the airspace
  around an airport. Chapter 1 builds its budget: 1 MW of peak power at
  3 GHz, a 40 dBi antenna, a 1 μs pulse, a 1 MHz receiver with a 3 dB noise
  figure and 6 dB of losses. A 1 m² target at 100 km gives a single-pulse
  signal-to-noise ratio of 21.99 dB, and its antenna, a uniformly lit dish
  3.181 m across, has a beam 1.852° wide (Chapter 2).
- **X-band radars at 10 GHz**, with a wavelength of 2.9979 cm: the radar
  on a 20 m mast watching for sea skimmers in Chapter 2, and the
  pulse-Doppler radar of Chapter 8, for which a car at 30 m/s shifts the
  echo by 2001.38 Hz. An L-band surveillance radar at 1.3 GHz joins them in
  Chapter 8.
- **A 77 GHz automotive FMCW sensor** that sweeps 4 GHz in 51.2 μs and
  resolves ranges 3.75 cm apart with a converter sampling at only 10 MHz
  (Chapter 12).
- **Synthetic aperture radars.** An airborne L-band radar with a 2 m
  antenna would see a 360 m blur at 3 km with its real beam; synthesizing
  an aperture 359.8 m long, it resolves 0.886 m. A C-band satellite with a
  10 m antenna at 850 km synthesizes 4.81 km and resolves 5 m along track
  (Chapter 12). X-band imaging satellites work the same way at a shorter
  wavelength.

## Why it matters

Radar works through darkness, cloud, rain and smoke, at ranges from
centimetres to thousands of kilometres, wherever something must be found,
measured or watched without being touched. Surveillance radars watch the
airspace around airports and along air routes, and every one of them
faces the budget of Chapter 1 to Chapter 4, the range–velocity trade of
Chapter 8 and the clutter of Chapter 9. Phased arrays (Chapter 10) steer
their beams electronically from one pulse to the next, and trackers
(Chapter 11) turn detections into the trajectories a controller sees. The
77 GHz sensor in a car's bumper is an FMCW radar that measures the range
and range rate of every vehicle ahead in one frame of chirps. Synthetic
aperture radar images sea ice, floods, crops and ships day and night
through cloud, with a resolution that comes from signal processing rather
than a large antenna, and its images are calibrated with the corner
reflectors of Chapter 3. Weather radars measure rain by its echo; the
`λ⁻⁴` law of small scatterers in Chapter 3 is why rain is nearly invisible
to long-wavelength radars.

Radar's ideas also travel. The matched filter (North 1963, a reprint of a
1943 report) is the optimum receiver of every digital link. The
ambiguity function (Woodward 1953) is the time–frequency uncertainty
relation in the form a waveform designer uses. The Kalman filter (Kalman
1960) guides spacecraft and phones, adaptive beamforming (Capon 1969)
works in sonar and wireless base stations, and detection theory, with its
probabilities of detection and false alarm, is the language of medical
tests and classifiers. Learning these ideas where they were born, with the
physics that motivated them, is a good way to learn them for every field
that borrowed them.

## How this book teaches radar

The book grows out of a course, *Radar Engineering: From the Radar
Equation to Synthetic Aperture Radar*, built around one Python module,
`radar.py`, and twelve notebooks. The course's theory companion states
each chapter's results tersely, for a reader who already knows the
subject. This book keeps every result, derivation and number, and teaches
them at the pace of a student meeting them for the first time. Three
choices shape it.

**Every stage is simulated at complex baseband and checked against a
closed form.** A radar is a chain of linear operations (filters,
correlations, Fourier transforms, weighted sums) followed by decisions
(thresholds, associations). Each link can be written in closed form for
simple cases and simulated for any case, and the book does both. The
far-field pattern of an aperture is integrated numerically and compared
with `sin(πu)/(πu)`; a detection probability comes from the Marcum `Q`
function and from a seeded Monte Carlo; the volume of four ambiguity
functions is compared with `E²` to twelve digits; a SAR image is focused
from simulated echoes and its resolution compared with `0.886 D/2`.
Agreement tests the code; disagreement, where it is predicted, teaches the
physics.

**Every numerical answer is checked against an independent one**, by a
program that comes with each chapter (see "How to use the code").

**Every chapter has a place where intuition fails**: the fourth-power
law, the cost of low sidelobes, the fixed volume of the ambiguity
function, the target that vanishes at a blind speed, the antenna that
gives a sharper image by being smaller. Each chapter names a natural
expectation, shows that it is wrong, and shows why. A section below
collects them.

### Analogies, comparisons and callbacks

The mathematics of radar is compact, so the book explains each idea more
than one way. It draws on pictures such as these:

- shouting in a canyon and timing the echo, for ranging, and for the
  second-time-around echo that answers a shout made before the last one;
- a torch shining on a mirror ball, for the `R⁻⁴` law: the light spreads
  on the way out, and what the ball scatters spreads again on the way
  back;
- light through a slit, whose diffraction pattern is the Fourier
  transform of the opening, for an antenna pattern;
- a whisper under a hiss, for a signal in receiver noise;
- a key fitting a lock, for the matched filter, the one filter shaped
  exactly like the echo it looks for;
- a chirping bird whose long song is squeezed into a click, for pulse
  compression;
- a bump of sand of fixed volume that can be pushed around but not
  removed, for the ambiguity function;
- the pitch of a passing siren, for the Doppler shift;
- a wagon wheel in a film that seems to stand still or turn backwards,
  for blind speeds and velocity folding;
- judging a voice against the loudness of the room, for a
  constant-false-alarm-rate threshold;
- a stadium wave steered by the timing of each spectator, for a phased
  array;
- blending a weather forecast with a noisy thermometer, trusting each by
  its record, for the Kalman filter;
- a long lens synthesized by walking past a scene with a short one, for
  synthetic aperture radar.

It also compares: a one-way link against the two-way radar, a uniform
aperture against a tapered one, a steady target against a fluctuating
one, coherent against noncoherent integration, an unmodulated pulse
against a chirp of the same energy, a fixed threshold against an adaptive
one, uniform array weights against adaptive ones, a real beam against a
synthetic aperture. And it calls back, because radar reuses its few ideas
relentlessly. The sinc pattern of a uniform aperture in Chapter 2, with
its −13.26 dB sidelobe and its half-power width of `0.886` in natural
units, returns as the compressed chirp of Chapter 6, the uniform array of
Chapter 10 and the SAR impulse response of Chapter 12. The Hamming taper
that costs an antenna 1.344 dB of gain in Chapter 2 costs a pulse
compressor exactly the same 1.344 dB of SNR in Chapter 6.

## The thread through the twelve chapters

Read in order, the chapters tell one story in four parts. **Part I, the
budget** (Chapter 1 to Chapter 4), asks how much echo power reaches the
receiver and how far it must exceed the noise: the radar equation, then
each of its factors in turn (antenna and path, target, receiver noise),
ending with the detection theory that turns a signal-to-noise ratio into
probabilities. **Part II, the waveform** (Chapter 5 to Chapter 7), asks
what the receiver should do with the echo: the matched filter, pulse
compression, and the ambiguity function that shows what no waveform can
do. **Part III, separating targets** (Chapter 8 to Chapter 10), sorts
echoes by velocity, by local background and by angle. **Part IV, from
detections to products** (Chapter 11 and Chapter 12), builds tracks, then
applies the whole toolkit to the FMCW radar and to synthetic aperture
imaging.

Five ideas run under all four parts.

- **The Fourier transform.** An antenna pattern is the transform of the
  aperture illumination (Chapter 2); a matched filter's output is the
  inverse transform of `|S(f)|²` (Chapter 5); slow-time samples are
  transformed into Doppler filters (Chapter 8), array weights into a beam
  (Chapter 10), and slow time into azimuth in SAR (Chapter 12). The same
  sinc, 0.886 and −13.26 dB recur because the same transform recurs.
- **Cauchy–Schwarz.** One inequality shows that uniform illumination gives
  the most gain (Chapter 2), that the matched filter is optimum
  (Chapter 5), that weighting costs SNR (Chapter 6 and Chapter 10), and
  that the ambiguity function peaks at the origin (Chapter 7).
- **Sampling and aliasing.** A pulse train samples range and Doppler, an
  array samples space, a SAR samples its flight path, and each is
  ambiguous at its sampling rate: second-time-around echoes (Chapter 1),
  blind speeds (Chapter 8), grating lobes (Chapter 10), the PRF limit of
  SAR (Chapter 12).
- **Energy and bandwidth, not power and duration.** Detection depends on
  the energy on target (Chapter 1 and Chapter 5); resolution depends on
  bandwidth (Chapter 5, Chapter 6 and Chapter 12).
- **Thresholds on random quantities.** Every decision is a threshold, and
  its error rates follow from a density: Rayleigh and Rice (Chapter 4),
  exponential and chi-square (Chapter 3), gamma, order statistics, Weibull
  and K (Chapter 9), chi-square again for the tracking gate (Chapter 11).

## A roadmap

One paragraph per chapter follows, with the result each builds to. The
numbers are printed and checked by the course's programs, and the
chapter named derives each one.

**Chapter 1, Radar Fundamentals: Echoes, Range and the Radar Equation.**
A radar that repeats its pulse at a pulse repetition frequency (PRF) of
1 kHz cannot tell an echo of the last pulse from one of the pulse before,
so its ranges are unambiguous only to `c/(2·PRF) = 149.9 km`, and a 1 μs
pulse resolves 150 m. Following the power out to the target and back
gives the radar equation, which the chapter writes as a column of
decibel terms for the S-band radar: it adds to 21.99 dB for a 1 m² target
at 100 km. Doubling the range costs 12.04 dB, and a 13.2 dB requirement is
met out to 165.89 km, beyond the unambiguous range. A simulation shows
the cost: a target at 160 km appears at 10.103 km, where it would be
credited with −47.99 dBsm.

**Chapter 2, Antennas and Propagation.** Gain and effective aperture are
tied by `A_e = Gλ²/(4π)`: Chapter 1's 40 dBi needs 7.947 m². The far
field is the Fourier transform of the illumination. A uniform line gives
a beam `0.886 λ/D` wide with a −13.26 dB sidelobe, a uniform circle the
Airy pattern with its first null at `1.22 λ/D` and a −17.57 dB sidelobe,
and tapers lower the sidelobes (−23.00 dB for the cosine, about −42.7 dB
for Hamming) at a price in width and gain. Refraction extends the horizon
to `4.12 √h` km; over a smooth sea a low target flies through multipath
nulls and lobes 12.04 dB above free space, then fades as `R⁻⁸`; and
0.01 dB/km of attenuation cuts Chapter 1's 165.89 km to 141.03 km.

**Chapter 3, Targets and Radar Cross Section.** Radar cross section is
the area that would return the observed echo if it reradiated
isotropically, and it has little to do with physical size. The Mie series
solves the conducting sphere exactly (Mie 1908): it follows the Rayleigh
law `9(ka)⁴ πa²` when small, peaks at 3.6550 times `πa²` at `ka = 1.028`,
and settles towards `πa²` when large. A 1 m² flat plate at 10 GHz flashes
at 41.46 dBsm head-on and has a null 0.859° off normal, while a trihedral
with 1 m edges keeps 36.68 dBsm over a wide cone. Real targets fluctuate,
and Swerling's models (Swerling 1960) price it: for `P_d = 0.9` and
`P_fa = 10⁻⁶` one pulse needs 13.18 dB for a steady target, 21.14 dB for
Swerling 1 and 17.30 dB for Swerling 3.

**Chapter 4, Noise and Detection.** At `T₀ = 290 K` thermal noise is
`kT₀ = −173.98 dBm/Hz`. Friis's formula (Friis 1944) shows why the
low-noise amplifier comes first: the same three stages give a 2.185 dB
noise figure in one order and 9.591 dB in the other. Noise has a Rayleigh
envelope and signal plus noise a Rice envelope (Rice 1945), and the
Neyman–Pearson lemma makes the optimum detector a threshold on the
envelope. The Marcum `Q` function then gives the 13.18 dB a steady target
needs for `P_d = 0.9` at `P_fa = 10⁻⁶`, which Albersheim's formula
approximates as 13.115 dB. Six orders of magnitude fewer false alarms
cost only 2.55 dB. Ten pulses integrated coherently gain exactly 10 dB,
noncoherently 7.92 dB.

**Chapter 5, The Matched Filter.** The filter matched to the pulse
maximizes the output SNR at `2E/N₀` (North 1963), and the Cauchy–Schwarz
proof shows that only the energy `E` matters: four pulses of energy 64,
of different peak powers and modulations, all reach 18.06 dB. The output
is the pulse's autocorrelation, about `1/B` wide, so range resolution is
`c/(2B)`, set by bandwidth. Real receivers lose a little: an RC filter at
best 0.89 dB, at `Bτ = 0.400`, and sampling the output up to 6.02 dB of
straddle loss at one sample per pulse width.

**Chapter 6, Pulse Compression with Linear FM.** A chirp sweeps its
bandwidth during a long pulse, and its matched filter compresses it to
`1/B`. A chirp of 10 MHz in 100 μs has a compression ratio of 1000,
resolves 14.99 m, and has a −13.27 dB sidelobe. Hamming weighting lowers
the sidelobes to about −42.7 dB for 1.34 dB of SNR and a 1.47 times wider
peak. A 50 kHz Doppler shift slides the compressed peak by 0.5 μs, 75 m in
range, and stretch processing recovers the full resolution from a
converter running at 250 kHz.

**Chapter 7, The Ambiguity Function.** The matched filter's response to
an echo displaced in delay and Doppler is the ambiguity function
(Woodward 1953). Its peak is at the origin, its zero-delay cut depends
only on the envelope, a chirp shears it, and the volume under its square
is `E²` for every waveform. A simple pulse, a chirp, the 13-chip Barker
code and a train of eight pulses look nothing alike, yet each volume is
`E²` to twelve digits. The Barker code's −22.28 dB sidelobes rise to
within 3 dB of the peak at half a cycle of Doppler, and the pulse train
is a bed of nails of range and Doppler ambiguities.

**Chapter 8, Doppler Processing.** A closing target shifts the echo by
`f_D = 2v/λ`, which a pulsed radar measures from the phase advance from
pulse to pulse, sampled at the PRF. At 1 kHz the blind speeds of a 10 GHz
radar are multiples of 14.99 m/s, and a 30 m/s car is suppressed by 41 dB
along with the clutter. Two- and three-pulse cancellers improve the
signal-to-clutter ratio by 27.05 dB and 51.10 dB against clutter spread
by 10 Hz. A range–Doppler map from 64 pulses at 10 kHz has 2.342 m/s bins,
and in it a 120 m/s target appears at −29.90 m/s. Staggered PRFs of 7 and
8 kHz unfold the ambiguity with the Chinese remainder theorem out to
839.4 m/s.

**Chapter 9, CFAR Detection and Clutter.** With a fixed threshold, a 1 dB
rise in noise multiplies the false alarms by 17.1. A cell-averaging CFAR
estimates the noise from neighbouring cells, so its false-alarm
probability no longer depends on the noise level (Finn and Johnson 1968);
the estimate costs 2.01 dB with 16 reference cells and 9.45 dB with 4. A
second target in the window cuts the detection probability from 0.93 to
0.40, while order-statistic CFAR (Rohling 1983) keeps 0.91. Clutter is
signal, not noise: a −20 dB surface fills a cell at 10 km with 25.94 dBsm,
and since the signal-to-clutter ratio goes as `1/R` no transmitter power
improves it. A Rayleigh threshold in K-distributed sea clutter passes 2117
times too many false alarms.

**Chapter 10, Phased Arrays and Beamforming.** An array is steered by
phase shifts, and its pattern `sin(Nψ/2)/(N sin(ψ/2))` is the discrete
form of Chapter 2's aperture transform. A 16-element, half-wavelength
array has a 6.359° beam at broadside and 12.993° at 60° of scan. At 0.7λ
spacing a beam steered to 45° has a full copy, a grating lobe, at
−46.18°. A Taylor taper holds the sidelobes at −30 dB for 0.68 dB, and the
adaptive MVDR beamformer (Capon 1969) nulls a 40 dB jammer to −124.9 dB
while keeping 12.006 dB of SINR; from only 32 snapshots it keeps 0.546 of
the optimum, as Reed, Mallett and Brennan (1974) predict.

**Chapter 11, Tracking.** The Kalman filter (Kalman 1960) for a
constant-velocity target converges to a fixed-gain α–β filter, and
Kalata's tracking index `Λ` (Kalata 1984) fixes both gains: `Λ = 0.1`
gives `α = 0.36`, `β = 0.08`, and a filtered position good to 6 m from
10 m measurements. A 99 % gate in two dimensions is 9.21, a 2-of-3 rule
confirms a real target with probability 0.972 and a noise track with
`3 × 10⁻⁶`, and tuning is the hard part: a filter ten times smoother lags
a half-g turn by 466 m instead of 40 m.

**Chapter 12, FMCW Radar and Synthetic Aperture Radar.** An FMCW radar
mixes its echo with the chirp it is transmitting, so range becomes a beat
frequency: the 77 GHz sensor sees a target at 5 m as a 2.6060 MHz tone and
resolves 3.75 cm, and 128 chirps add a Doppler axis of ±16.223 m/s. A SAR
keeps the phase of every echo along its flight path; a point's echoes
form a chirp in slow time with Doppler bandwidth `2v/D`, and compressing
it resolves `D/2` along track, whatever the range or wavelength. A
simulated L-band pass images three points at three ranges with the same
0.886 m width. Their echoes migrate through 4.3 range cells, and the
range–Doppler algorithm (Cumming and Wong 2005) straightens them;
skipping that step costs 8.24 dB.

## Where intuition fails

Each chapter has a result that contradicts a natural expectation. Each is
a mistake made in real designs, and worth knowing in advance.

- **Chapter 1: power is a weak lever.** The echo falls as `R⁻⁴`, so
  doubling the range costs 12.04 dB where a one-way link would pay
  6.02 dB, and every factor of the radar equation enters the range as its
  fourth root. A longer pulse detects better but resolves worse. And
  detection range and unambiguous range are set by different parameters:
  the S-band radar detects a target at 160 km and reports it at
  10.103 km.
- **Chapter 2: near the surface the free-space equation errs both ways.**
  A low target flies through nulls where no power helps and lobes
  12.04 dB above free space, and beyond the last lobe it fades as `R⁻⁸`.
  Range is expensive to buy and cheap to lose: 2.82 dB of two-way
  attenuation cuts it by a factor 0.850.
- **Chapter 3: cross section is not size, and fluctuation cuts both
  ways.** A sphere near `ka = 1` is 3.65 times brighter than its optical
  value, and a small one vanishes as `λ⁻⁴`. A fluctuating target costs
  7.96 dB at `P_d = 0.9`, where a fade on the one pulse that matters is a
  miss, but at `P_d = 0.3` it needs less than a steady one (10.20 dB
  against 10.30 dB), because an occasional glint is a detection.
- **Chapter 4: rare false alarms are cheap.** The threshold grows only as
  `√(ln 1/P_fa)`, so going from `10⁻⁶` to `10⁻¹²` costs 2.55 dB. What
  matters in operation is the false-alarm *rate*: `P_fa` times the number
  of cells tested per second. And a lossy mixer ahead of the amplifier
  makes the receiver worse than the mixer alone.
- **Chapter 5: joules, not watts.** Two pulses of equal energy, one long
  and weak, one short and strong, are equally detectable; they differ only
  in resolution. Peak power is fixed by hardware, so the way to more
  energy is a longer pulse.
- **Chapter 6: low sidelobes are never free.** Every taper trades SNR and
  resolution for dynamic range. And a chirp tolerates Doppler only in
  part: the pulse still compresses, but at the wrong range.
- **Chapter 7: there is no thumbtack.** No waveform has one sharp spike in
  delay and Doppler with nothing elsewhere. The volume theorem forbids
  it, and the designer only chooses where the volume goes: a low pedestal
  (noise-like codes), a ridge (the chirp) or a bed of spikes (the pulse
  train).
- **Chapter 8: a fast target need not look fast.** At 10 GHz and a 1 kHz
  PRF a 30 m/s car sits 0.021 m/s from a blind speed and is cancelled with
  the clutter. At 10 kHz a 120 m/s aircraft folds to −29.9 m/s and seems
  to recede. The product of the unambiguous range and velocity, `cλ/8`,
  does not depend on the PRF, so no single PRF escapes.
- **Chapter 9: the local average is not always the right reference.** A
  short window costs SNR; a long one lets a neighbouring target or a
  clutter edge lift the threshold over the target it should detect. More
  transmitter power does not help against clutter at all.
- **Chapter 10: nothing looks wrong at a grating lobe.** The beam is
  simply aliased, because the array samples its aperture. The beam also
  widens with scan, and the familiar `0.886 λ/(Nd cos θ₀)` rule is 2.4 %
  narrow at 60°, where the beam has become asymmetric.
- **Chapter 11: the process noise is a choice, not a fact.** `Q` states
  how wrong the motion model may be. Too small, and the filter smooths
  beautifully, lags a manoeuvre by hundreds of metres, and claims an
  accuracy it lacks, so its gate shrinks around the wrong place. The
  statistically nearest detection is not always the nearest in metres.
- **Chapter 12: a smaller antenna gives a sharper image.** Range and
  wavelength cancel from the SAR resolution `D/2`: a distant point stays
  in the beam longer, which exactly makes up for the coarser angle. The
  bill comes in the PRF and the swath. In FMCW the velocity span is set
  by the wavelength and the chirp period, not by the sweep.

## Dependencies between chapters

The chapters are written to be read in order, but they do not all depend
on one another. The table lists what each chapter uses; parentheses mark
a light dependence, one section or one comparison.

| Chapter | Uses | Used by |
|---|---|---|
| 1 Radar equation | (none) | 2, 3, 4, 5, 8, 12, (7) |
| 2 Antennas and propagation | 1 | 10, (3), (6), (12) |
| 3 Radar cross section | 1, (2), (4) | 9 |
| 4 Noise and detection | 1 | 5, 8, 9, 11, (3) |
| 5 Matched filter | 1, 4 | 6, 7, 12 |
| 6 Pulse compression | 5, (2) | 7, 8, 12, (9), (10) |
| 7 Ambiguity function | 5, 6, (1) | (8) |
| 8 Doppler processing | 1, 4, 6, (7) | 12, (9) |
| 9 CFAR and clutter | 3, 4, (6), (8) | 11 |
| 10 Phased arrays | 2, (6) | (none) |
| 11 Tracking | 4, 9 | (none) |
| 12 FMCW and SAR | 1, 5, 6, 8, (2) | (none) |

Chapter 1 and Chapter 4 are the foundation: the radar equation and
detection theory are used everywhere. Chapter 5 and Chapter 6 are the
signal-processing core on which the waveform, Doppler and imaging
chapters build. Chapter 10 is a branch that needs only the aperture
transform of Chapter 2 and the taper trade of Chapter 6, and Chapter 7
can be skimmed in a hurry, since later chapters use it only for
comparison. One dependence runs forward: the Swerling models of Chapter 3
average the steady-target detection probability that Chapter 4 derives.
Chapter 3 uses only the result; a reader who wants the derivation first
can read Chapter 4 before it.

Some reading paths follow.

- **The core**: 1, 4, 5, 6, the minimum every radar engineer needs.
- **Surveillance radar**: 1, 2, 3, 4, then 8, 9 and 11: the classical
  chain of an air-traffic radar, from budget to track.
- **Signal processing**: 4, 5, 6, 7, 8, read as applied Fourier analysis
  by a reader from communications or audio.
- **Automotive radar**: 1, 4, 5, 6, 8 and the FMCW half of Chapter 12,
  with Chapter 9 for detection and Chapter 10 for the arrays such sensors
  use to measure angle.
- **Imaging**: 1, 2, 5, 6, 8, 12.
- **Arrays**: 2, 6, 10, with Chapter 4 for the SNR the array changes.

A fourteen-week semester can take one chapter a week and leave two weeks
for a project; simulating a radar from target to track with `radar.py`
makes a good one. A shorter course can stop after Chapter 9 with a
complete pulse-Doppler surveillance radar.

## What you need to know beforehand

The book assumes the first two years of an electrical engineering or
physics degree, and no radar.

- **Signals and systems**: the Fourier transform, convolution and
  correlation, Parseval's theorem, the sinc as the transform of a
  rectangle, linear filters, and sampling with its aliasing. The FFT is
  used from Chapter 1 on.
- **Complex numbers and phasors**: `e^{iθ} = cos θ + i sin θ`, modulus
  and phase. Every radar signal in the book is a complex phasor, and most
  physical quantities are its modulus squared.
- **Probability**: densities, mean and variance, independence, the
  Gaussian and Rayleigh densities, and the idea of a standard error. The
  exponential, chi-square, Rice, gamma, Weibull, K and binomial
  distributions are introduced where they are needed.
- **Electromagnetics**: plane waves, wavelength, power density, and an
  antenna as something that radiates a pattern.
- **Linear algebra**, for Chapter 10 and Chapter 11: inverses, Hermitian
  and covariance matrices, quadratic forms.
- **Python**: functions, loops, and enough NumPy to slice arrays, take an
  FFT and multiply matrices with `@`.

The book develops the rest: decibels and link budgets (Chapter 1), Bessel
functions (Chapter 2 to Chapter 4), noise temperature, the Neyman–Pearson
lemma and the Marcum `Q` function (Chapter 4), stationary phase
(Chapter 6), the Chinese remainder theorem (Chapter 8), order statistics
(Chapter 9), Lagrange multipliers and the Sherman–Morrison formula
(Chapter 10), and the Kalman filter with its Riccati equation
(Chapter 11).

The same signal processing at audio rates is the subject of a sister
course, which has no book: the FFT, windows and leakage are in the
python-audio course, Chapter 8; filters and the Z-transform in its
Chapter 7; the short-time Fourier transform, its uncertainty relation and
a median-based detector in its Chapter 9; and phase as the integral of
frequency, the idea behind every chirp, in its Chapter 6. The numerical
methods underneath are in the computational-physics book: floating point
in §1.1, conditioning in §2.2, eigenvalues in §2.3, and the error bars of
Monte Carlo estimates in §10.4.

## How the book is organised

Each chapter has the same four levels. It opens with a few paragraphs on
the problem, why it matters and where it sits in the book. It has three
or four **sub chapters**, numbered `N.k`, each covering one major idea;
each sub chapter has two or three **sections**, numbered `N.k.m`, ending
with **exercises**; and each section is made of a few unnumbered
**topics**, every one with at least one **worked example**.

Worked examples are numbered through the chapter as **Example N.j**. Each
shows the output of the chapter's program in a shaded block that starts
with a header line such as `--- Example 4.3: title`, a verbatim copy of
what the program prints, checked whenever the book is built. Exercises
are numbered **Exercise N.j.** and mix derivations (show that the cosine
taper has efficiency `8/π²`), computations with the module, design
estimates in SI units (what PRF gives an unambiguous range of 300 km?),
and conceptual questions (why does a long, low-power pulse detect as well
as a short, powerful one?). Every exercise has an answer or a hint,
collapsible on the web and printed in full in the PDF, and numerical
answers are checked by the same programs as the examples.

Each chapter ends with **Further reading**. Works are cited in the text by
author and year, such as Marcum (1960), and the lists are merged into one
numbered **Bibliography** at the end of the book. Two appendices precede
it: **Appendix A, Running the course**, and **Appendix B, Code
reference**, which documents every function of `radar.py` with its
arguments, units and the numbers to expect.

## How to use the code

The book teaches through the course's own code, all in Python with NumPy
and SciPy, and all deterministic: random numbers come from seeded
generators, so every run reproduces the same digits.

### The module `radar.py`

All of the course's code is one module, `radar.py`. Its first block, the
**shared core**, holds the constants `C_LIGHT`, `K_B` and `T0`, the
decibel helpers `db10`, `db20`, `from_db10` and `from_db20`, and
`wavelength`, `thermal_noise_power`, `complex_noise`, `energy` and
`fft_correlate`. One block of functions per chapter follows, from
`radar_equation_snr` in Chapter 1 to `sar_range_doppler_image` in
Chapter 12. The radar equation shows the style (docstring omitted):

```python
def radar_equation_snr(peak_power, gain_db, frequency, rcs, target_range, bandwidth,
                       noise_figure_db=0.0, losses_db=0.0, temperature=T0):
    lam = wavelength(frequency)
    g = from_db10(gain_db)
    signal = (np.asarray(peak_power, dtype=float) * g**2 * lam**2 * np.asarray(rcs, dtype=float)
              / ((4.0 * np.pi) ** 3 * np.asarray(target_range, dtype=float) ** 4))
    noise = thermal_noise_power(bandwidth, noise_figure_db, temperature) * from_db10(losses_db)
    return signal / noise
```

Each argument is in SI units or in dB, as its name says, and the result
is a linear power ratio. The numerator is the echo power, the denominator
the noise `k T₀ B F` times the losses, and the arrays let one call
evaluate a whole vector of ranges. The other function worth reading
first is `fft_correlate`, the matched filter of the whole course, which
computes `y[n] = Σ_k x[k + n] h*[k]` with FFTs and finds the echoes of
Chapter 1, compresses the chirps of Chapter 6 and the SAR echoes of
Chapter 12.

### The notebooks

Each chapter has a Jupyter notebook in `notebooks/`, from
`ch01-radar-equation.ipynb` to `ch12-fmcw-sar.ipynb`. They draw the
figures this book can only describe in words: SNR against range,
aperture patterns, multipath lobes, the Mie series, Rayleigh and Rice
densities over histograms, compressed chirps, ambiguity surfaces,
range–Doppler maps, a CFAR threshold riding over a clutter edge, nulled
array patterns, a track through a turn, a focused SAR image. Each ends
with things to try, and it is worth having the chapter's notebook open
while reading. From the course directory:

```bash
make deps    # python3 -m pip install -r requirements.txt
make run     # execute all 12 notebooks into out/
```

or `jupyter lab notebooks/` to work interactively.

### The theory checks and the chapter programs

The course's theory companion quotes a few hundred numbers, and one
program, `theory_examples.py`, computes and checks all of them through
`radar.py` in a few seconds (`make theory`). It ends with its scorecard:

```text
=============================================
 theory scorecard: 295 / 295 checks passed
=============================================
```

Each chapter of this book has its own program, `book/examples/chNN.py`,
which computes every worked example of the chapter and checks every
number the chapter states, exercise answers included. The programs start
the same way:

```python
import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import radar
```

`example("4.3", "…")` prints the example's header line; the program then
prints the numbers the example quotes and asserts each one.
`CHECK(condition, message)` asserts a fact, and `CHECK_CLOSE(got, want,
tol, message)` compares two numbers, with an absolute tolerance when the
expected value is at most one and a relative one above. A failure goes to
standard error, so it never disturbs the quoted output, and it makes the
program exit with a nonzero status. The value checked against is always
**independent** of the computation: a closed form derived in the text, a
second method, an exact constant, or a Monte Carlo estimate within three
of its standard errors. To run the programs and check the book:

```bash
make book-check          # every chapter
make book-check CH=4     # one chapter
```

This runs each program, confirms that every output block in the chapter
appears verbatim in its output, and checks the chapter's structure.
**The principle:** *every number in this book comes from a program that
asserts it.* If the module changes and a number moves, the build fails
before the text can go out of date. The numbers were produced on x86-64
Linux with Python 3.11, NumPy 2.4 and SciPy 1.17, and are printed to at
most about eight significant digits, so that they do not depend on the
linear-algebra library underneath.

## Why every number is checked

A wrong calculation rarely announces itself. A missing factor of 2, a
sign error in a phase or a field ratio taken for a power ratio still
prints plausible numbers, with as many digits as a right answer. Radar
makes this worse, because its quantities span enormous ranges: the
S-band budget multiplies 1 MW by `R⁻⁴ = 10⁻²⁰ m⁻⁴` and divides by
`kT₀ ≈ 4 × 10⁻²¹ W/Hz`, so a 3 dB slip is easy to make and hard to see.
The book practises three habits against it.

**Check against something independent.** The decibel column of Chapter 1
is compared with the linear formula; the Mie series of Chapter 3 is
computed twice, with SciPy's Bessel functions and with recurrences; the
Kalman gain of Chapter 11 comes from a Riccati solver and from Kalata's
closed form. Monte Carlo results are accepted within three standard
errors, and the standard error is printed beside them.

**Check the scaling, not only the value.** One number can agree by luck;
a scaling law cannot. Halving the range must add exactly 12.04 dB. When
`ka` halves in the Rayleigh region, the deviation from `9(ka)⁴` must fall
by about 4, and it falls by 3.995. Doubling a SAR antenna must double the
azimuth width, and it goes from 0.886 m to 1.773 m.

**Explain every discrepancy.** Each gap between a computed and an exact
value is traced to its cause.

- Albersheim's formula gives 13.115 dB where the Marcum `Q` function gives
  13.183 dB (Chapter 4): it is a fit, stated to 0.2 dB, and made for the
  envelope detector, not the square-law one.
- A Monte Carlo of a million noise samples at `P_fa = 10⁻³` finds 0.00093
  (Chapter 4): three standard errors are 0.00009.
- The chirp's sidelobe is −13.27 dB, not the sinc's −13.26 dB
  (Chapter 6): a time–bandwidth product of 1000 is large but finite, and
  the exact finite-`BT` formula predicts the difference.
- The pulse train's first Doppler spike is 0.9365 of the peak, not
  `sinc(1/5) = 0.9355` (Chapter 7): the pulse is sampled, and the sampled
  pulse's spectrum predicts 0.9365 exactly.
- A 16-element array's sidelobe is −13.15 dB (Chapter 10): −13.26 dB is a
  limit for many elements, which 1024 elements reach.

## Notation and conventions

### Units and decibels

The book uses **SI units** throughout, with ranges often in kilometres
and times in microseconds, always with the unit written. The constants
`c = 299 792 458 m/s` and `k = 1.380649 × 10⁻²³ J/K` are exact, and the
mean Earth radius is 6371 km.

Engineering quantities are quoted in **decibels**, by one rule without
exception: *a decibel value is 10 log₁₀ of a power ratio.* The suffix
names the reference.

| Unit | Meaning | Example |
|---|---|---|
| dB | a ratio of two powers | an SNR of 21.99 dB; 6 dB of losses |
| dBi | antenna gain relative to an isotropic radiator | 40 dBi |
| dBsm | radar cross section relative to 1 m² | a 1 m² target is 0 dBsm |
| dBW, dBm | power relative to 1 W or 1 mW | 1 MW is 60 dBW; dBm = dBW + 30 |
| dB Hz | bandwidth relative to 1 Hz | 1 MHz is 60 dB Hz |
| dB m² | an area such as `λ²` relative to 1 m² | `λ²` at 3 GHz is −20.01 dB m² |
| dBW/Hz, dBm/Hz | a power spectral density | `kT₀` is −203.98 dBW/Hz, −173.98 dBm/Hz |
| dB/decade | slope of a power in dB against `log₁₀ R` | −40 in free space, −80 beyond the last multipath lobe |

When the ratio is of **fields, voltages or amplitudes**, the decibel
value is `20 log₁₀` of the amplitude ratio, which is `10 log₁₀` of the
power ratio, since power goes as the square of amplitude. The number is
the same; only the formula changes, and the book says so wherever an
amplitude appears. Antenna patterns `E(u)`, array factors, compressed
pulses and ambiguity functions `|χ|` are amplitudes, so a sidelobe "at
−13.26 dB" means `20 log₁₀|E| = −13.26`: the power in that direction is
13.26 dB below the peak's. The Barker code's sidelobe of 1 against a peak
of 13 is `20 log₁₀(1/13) = −22.28 dB`. The module keeps the two apart by
name: `db10` for powers, `db20` for amplitudes.

Three habits keep budgets honest.

- **Products add, sums do not.** Decibels turn the radar equation's
  products into a column of sums, but the powers of two signals, or of
  two noise sources, must be added in linear units: two equal noise
  powers together are 3.01 dB above either, not twice its decibel value.
- **Losses are positive, changes are signed.** A loss `L ≥ 1` divides the
  SNR; "a loss of 2.50 dB" and "a change of −2.50 dB" mean the same.
- **One way or two way.** A gain, a propagation factor or an attenuation
  acts once on transmit and once on receive, and the book says which is
  meant. An attenuation of `α` dB/km one way costs `2αR` dB in the budget;
  the multipath factor `F` enters the echo power as `F⁴`; a scan loss of
  3.01 dB one way at 60° counts twice in a two-way budget.

Worth knowing by heart: 3.01 dB is a factor of 2 in power, 6.02 dB a
factor of 4 (2 in amplitude), 10 dB a factor of 10, and 12.04 dB a factor
of 16, the price of doubling a radar's range.

### Noise, the reference temperature and SNR

**The reference temperature is `T₀ = 290 K`**, close to room
temperature, by the IEEE convention. Thermal noise in a bandwidth `B`
has the available power `kTB`, and at `T₀`

    k T₀ = 4.00388 × 10⁻²¹ W/Hz = −173.98 dBm/Hz.

A receiver's **noise figure** `F` is defined with its input at `T₀`: it
is then the ratio of input to output SNR, and the receiver adds noise as
if its input were at `T₀ + T_e`, with the effective noise temperature
`T_e = T₀(F − 1)`. The book writes `F` for the linear ratio and quotes it
in dB, as in "a 3 dB noise figure". The radar equation's noise term
`k T₀ B F` therefore assumes the antenna delivers noise at `T₀`. An
antenna looking at a cold sky delivers less, and a fuller treatment
replaces `T₀` by the antenna's own noise temperature plus `T_e`; the book
keeps `T₀`, as the course does.

**White noise** has a flat spectrum. For real signals the book writes its
two-sided power spectral density as `N₀/2`, so the noise power in a band
`B` of positive frequencies is `N₀B`, and `N₀ = k T₀ F` referred to the
receiver input. At **complex baseband**, noise is a circular complex
Gaussian sequence `n = n_I + i n_Q` with independent quadratures, and the
meaning of `σ²` needs care. In the detection theory of Chapter 4, `σ²` is
the variance of *each quadrature*: the noise power is `E|n|² = 2σ²`, the
SNR of a phasor of amplitude `A` is `A²/(2σ²)`, and the threshold for
`P_fa = 10⁻⁶` is 5.257σ. Everywhere else, including the module's
`complex_noise(shape, power)`, the quantity given is the *total* noise
power per complex sample, `E|n|²`.

**Every SNR is a signal power over the mean noise power**, and the book
always says two more things about it.

- **Per pulse or integrated.** The radar equation gives the
  **single-pulse** SNR: the echo power during one pulse over the noise in
  the bandwidth `B`. With `B ≈ 1/τ` it is the received pulse energy over
  `N₀`, so detection depends on energy. When `N` pulses are combined, the
  book separates the **SNR per pulse** from the **integrated** SNR.
  Coherent integration multiplies the SNR by exactly `N`; noncoherent
  integration gains less. For `P_d = 0.9` at `P_fa = 10⁻⁶`, a steady
  target needs 13.18 dB in a single pulse; over ten pulses it needs
  3.18 dB per pulse integrated coherently (13.18 dB after integration) or
  5.27 dB per pulse integrated noncoherently. The 165.89 km of Chapter 1
  is a single-pulse range, which integration extends. A figure quoted in
  "dB/pulse" is always per pulse.
- **Peak or average.** The signal power in an SNR is the **peak**: the
  echo's power during the pulse, or the filter output's at the instant it
  is sampled, the peak of the matched filter's response. The radar
  equation uses the **peak transmitted power** `P_t`; the average
  transmitted power, `P_t` times the duty cycle `τ·PRF`, does not enter a
  single-pulse SNR. The word **mean** is kept for an average over target
  fluctuations: the Swerling targets of Chapter 3 and Chapter 9 are
  specified by the mean SNR `S̄`, the SNR of the average cross section.

One factor of 2 needs care. North's bound for a real signal in noise of
two-sided density `N₀/2` is `2E/N₀`, where the signal power is the
instantaneous peak of a real, carrier-borne waveform, twice its power
averaged over a carrier cycle. At complex baseband, with noise power `σ²`
per sample and `E = Σ|s|²`, the same argument gives `E/σ²`, the form the
simulations check. Both describe the same receiver; the factor 2
(3.01 dB) belongs to the real-signal convention, and the book never mixes
the two in one calculation.

Related ratios appear later: the **signal-to-clutter ratio** of Chapter 8
and Chapter 9, against echoes of the ground, sea or rain, and the
**signal-to-interference-plus-noise ratio** (SINR) of Chapter 10, against
a jammer whose power per element is a jammer-to-noise ratio (JNR).
Probabilities `P_d` and `P_fa` are per test: per range cell, per
range–Doppler cell, or per gate.

### Signals, phase and the Doppler sign

**Complex baseband.** A real radar signal at carrier frequency `f_c` is
`Re{s(t) e^{i2πf_c t}}`, and the book and the module work with the
complex envelope `s(t)`. An echo delayed by `τ` carries the phase factor
`e^{−i2πf_c τ}`, which for a target at range `R` is `e^{−i4πR/λ}`.

**The Doppler sign is positive for a closing target.** A radial velocity
`v` is positive when the target approaches, and the Doppler shift is

    f_D = 2v/λ,

positive for a closing target, like the rising pitch of an approaching
siren. It follows from the phase convention: with `R(t) = R₀ − vt`, the
echo phase `−4πR(t)/λ` grows at the rate `4πv/λ`, a frequency of `2v/λ`.
The module generates slow-time samples in exactly this way, so the
Doppler shift appears without being put in by hand:

```python
def slow_time_samples(range_m, radial_velocity, frequency, prf, n_pulses, amplitude=1.0):
    m = np.arange(n_pulses)
    r = range_m - radial_velocity * m / prf
    return amplitude * np.exp(-4j * np.pi * r / wavelength(frequency))
```

A Doppler-shifted echo is therefore `s(t) e^{+i2πf_D t}`, and the
ambiguity function matches it: `χ(τ, f) = ∫ s(t) s*(t − τ) e^{i2πft} dt`.
Some texts use `s*(t + τ)` (Levanon and Mozeson 2004), which flips the
sign of the chirp's shear. With the book's convention, an up-chirp
`e^{iπkt²}` puts a closing target's compressed peak *early*, by `f_D/k`,
at a shorter range; and the SAR slow-time Doppler `−2v²η/(λR₀)`, with `v`
the platform speed and `η` the slow time, is positive before closest
approach, while the range is closing.

**One exception, stated where it occurs.** The FMCW radar of Chapter 12
forms its beat signal as `tx·rx*`, the transmitted signal times the
conjugate of the received one, and labels targets by **range rate**
`dR/dt`, positive when the target *recedes*. A target at 12.3 m
approaching at 4.5 m/s is listed at −4.5 m/s. The physics is the same;
the sign of the label is opposite.

**Transforms and sincs.** A spectrum is `S(f) = ∫ s(t) e^{−i2πft} dt`, as
`numpy.fft.fft` computes it. The aperture pattern of Chapter 2 and the
ambiguity function's Doppler axis use `e^{+i…}` by definition, which for
the pattern only mirrors it in angle. The sinc is the normalized one,
`sinc x = sin(πx)/(πx)`, as in `np.sinc`, with its first zero at `x = 1`;
where the unnormalized `sin x/x` appears, it is written out. Array angles
`θ` are measured from broadside, patterns are often written in
`u = sin θ`, and angles are quoted in degrees but passed to the module in
radians.

### Notation

Inline formulas sit in the running text, as in `R_u = c/(2·PRF)`, and
displayed equations stand on their own, indented:

    SNR = P_t G² λ² σ / ((4π)³ R⁴ k T₀ B F L).

Radar uses a small alphabet for a large subject, and some letters carry
several meanings. The book follows standard usage and keeps the meanings
apart by context; the table lists the overloaded ones.

| Symbol | Meanings (chapters) |
|---|---|
| `k` | Boltzmann's constant (1, 4); wavenumber `2π/λ` (2, 3, 10); chirp rate `B/T` in Hz/s (6, 7, 12); the rank of an order-statistic CFAR (9); a time index (11) |
| `τ` | two-way delay; pulse width (1, 5); a lag |
| `T` | temperature and a detection threshold (4, 9); pulse or chirp duration (6, 7, 12); a tracker's update period (11); `T_r` is the pulse repetition interval `1/PRF` |
| `σ` | radar cross section (1, 3); a noise standard deviation (4); spreads `σ_f`, `σ_w`, `σ_v` (8, 11) |
| `η` | aperture, taper or filter efficiency (2, 5); a threshold (3); volume reflectivity (9); SAR slow time (12) |
| `α` | attenuation in dB/km (2); the CFAR multiplier (9); the α–β position gain (11) |
| `F` | noise figure (1, 4); multipath propagation factor (2); the Kalman transition matrix (11) |
| `v` | target radial velocity (8); range rate (12, FMCW); platform speed (12, SAR) |
| `L`, `D` | loss factor (1) and synthetic aperture length (12); antenna size (2, 12) and the migration factor `D(f_η)` (12) |
| `R` | range; a covariance matrix (10, 11) |
| `N` | the number of pulses, chips, samples, reference cells or elements |

Other symbols keep one meaning: `λ` the wavelength, `f_c` the carrier, `B`
the bandwidth, `G` the gain, `A_e` the effective aperture, `E` a signal
energy, `P_t` the peak transmitted power, `P_d` and `P_fa` the
probabilities of detection and false alarm, `χ` the ambiguity function,
`Λ` the tracking index, `f_D` a Doppler shift. `ln` is the natural
logarithm, `x*` the complex conjugate and `ᴴ` the conjugate transpose.
Swerling's cases are numbered 1 to 4 as Swerling (1960) numbered them,
with 0 (sometimes 5) for a steady target.

### Code conventions

The excerpts in the book are short, real extracts of `radar.py` or of a
chapter program, never pseudocode.

- **Signals are complex NumPy arrays** at baseband; `|s|²` is power in
  watts at a 1 Ω reference, and `energy(s, dt)` is `Σ|s|² dt`.
- **Arguments are SI or dB, as named.** `gain_db` and `noise_figure_db`
  are in dB, `frequency` and `bandwidth` in Hz, `target_range` in metres.
  SNRs and gains are returned as linear power ratios unless the function's
  name ends in `_db`.
- **Randomness is seeded.** Every random function takes an `rng`, a
  `np.random.Generator`. The default `rng=None` makes a fresh generator
  seeded with 0 on every call, so two calls without `rng` return the same
  noise; pass one shared generator for independent draws.
- **Python counts from 0.** Pulses, samples and elements are indexed from
  0 in code, and range–Doppler maps put zero Doppler in the middle
  (`np.fft.fftshift`).

### References

References inside this book are links, to a chapter or to a numbered
section (written with the sign §), and they become page references in the
PDF. Worked examples and exercises are referred to by number in plain
text, as in Example 4.3 or Exercise 8.2. The literature is cited by
author and year and collected in the Bibliography. Sister books and
courses in the same series are cited in plain text: the python-audio
course by chapter, the computational-physics book and the quantum
mechanics book by section. The last appears where an analogy helps, as
when the ambiguity function's volume theorem meets the uncertainty
relation of the quantum mechanics book, §3.3.

The book starts where every radar starts: with a pulse, a delay, and the
question of how much of the transmitted power comes back.

## Further reading

- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill,
  2001.
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed.,
  McGraw-Hill, 2014.
- M. A. Richards, J. A. Scheer and W. A. Holm (eds.), *Principles of Modern
  Radar: Basic Principles*, SciTech Publishing, 2010.
- N. Levanon and E. Mozeson, *Radar Signals*, Wiley, 2004.
- C. A. Balanis, *Antenna Theory: Analysis and Design*, 4th ed., Wiley,
  2016.
- Y. Bar-Shalom, X. R. Li and T. Kirubarajan, *Estimation with
  Applications to Tracking and Navigation*, Wiley, 2001.
- I. G. Cumming and F. H. Wong, *Digital Processing of Synthetic Aperture
  Radar Data: Algorithms and Implementation*, Artech House, 2005.
- P. M. Woodward, *Probability and Information Theory, with Applications to
  Radar*, Pergamon Press, 1953.
