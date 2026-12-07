# Introduction

Stand at the mouth of a canyon, shout, and count the seconds until the
echo comes back. Sound travels about a third of a kilometre per second, so
a two-second echo puts the far wall about 340 m away. A radar does the same
thing with radio waves. It sends a short burst of electromagnetic energy,
listens, and converts the delay of each echo into a distance. Radio waves
travel at `c = 299 792 458 m/s`, so the delays are microseconds rather than
seconds: an echo that arrives 1 μs after the pulse left came from 149.9 m
away, and a target at 100 km answers after 667.13 μs. Everything else in
radar engineering refines that measurement, or decides whether an echo is
there at all.

This book teaches radar engineering from the radar equation to synthetic
aperture radar, in twelve chapters, with every number checked by a
program. It is written for a third-year undergraduate in electrical
engineering or physics who knows signals and systems, probability and
basic electromagnetics, and has never met radar. By the end you will be
able to write a radar's signal-to-noise budget in decibels and find its
detection range; to say how antennas, propagation, targets and receiver
noise each change that budget; to turn a required detection probability
into a required signal-to-noise ratio; to design and analyse the matched
filter, the chirped pulse and the waveform's ambiguity function; to
measure velocity from pulse-to-pulse phase and suppress clutter; to set a
threshold that keeps the false-alarm rate constant; to steer and shape the
beam of a phased array and null a jammer; to track a target with a Kalman
filter; and to form a range–Doppler map with an automotive FMCW radar and
an image with a synthetic aperture. You will also be able to simulate each
of these stages in a few lines of NumPy, and to say how far to trust the
numbers that come out.

This Introduction says what radar is and why it matters, how the book is
built and in what orders it can be read, what it assumes, how its code is
used, where intuition fails in each chapter, and the conventions it
follows. The conventions matter more in radar than in most subjects: a
factor of 2 in a noise density, a sign in a Doppler shift or a confusion
between a field ratio and a power ratio in decibels each produce answers
that look reasonable and are wrong. The last part of this Introduction
fixes them once for the whole book.

## What radar is

The word began as an acronym, *ra*dio *d*etection *a*nd *r*anging, and the
two halves name the two jobs. *Ranging* is the measurement of delay,
`τ = 2R/c`, where the factor 2 is the round trip. *Detection* is the
decision, made in the presence of noise, that an echo is there at all.
Modern radars add two more measurements to range. The direction of the
echo comes from the antenna, which collects energy from a narrow beam, and
the radial velocity of the target comes from the Doppler effect, which
advances the echo's phase from one pulse to the next. Range, angle and
velocity, measured over and over, become a track; measured across a long
flight path and combined coherently, they become an image.

The book follows one transmitted waveform from the antenna to the track,
and the order of the chapters is the order of the stages it passes
through.

| Stage | The question it answers | Chapter |
|---|---|---|
| Transmitter, antenna, path, target, receiver | How much echo power arrives, against how much noise? | 1, 2, 3, 4 |
| Detector | How much signal-to-noise ratio does a reliable decision need? | 4 |
| Matched filter, pulse compression | How can a pulse carry both energy and resolution? | 5, 6 |
| Waveform design | What can any waveform resolve, in delay and Doppler at once? | 7 |
| Slow-time processing | How fast is the target moving, and how is clutter removed? | 8 |
| Adaptive threshold | How is a constant false-alarm rate kept in unknown noise and clutter? | 9 |
| Array | How is the beam steered, shaped, and kept away from jammers? | 10 |
| Tracker | How do noisy detections become a trajectory? | 11 |
| FMCW and SAR | How do the same ideas give centimetre ranging and an image? | 12 |

### Four radars to keep in mind

The theory is general, but the book keeps returning to a few concrete
radars, so that every formula is tied to a number you could measure.

- **An S-band surveillance radar.** Chapter 1 builds its budget: 1 MW of
  peak power at 3 GHz, a 40 dBi antenna, a 1 μs pulse and a 1 MHz
  receiver with a 3 dB noise figure and 6 dB of losses. A 1 m² target at
  100 km returns a single-pulse signal-to-noise ratio of 21.99 dB, and a
  13.2 dB requirement is met out to 165.89 km. Its antenna, a uniformly lit
  dish 3.181 m across (Chapter 2), has a beam 1.852° wide.
- **X-band radars at 10 GHz.** The wavelength is 2.9979 cm. They appear as
  the sea-watching radar on a 20 m mast in Chapter 2, the radar that sees
  a flat plate as a 41.46 dBsm flash in Chapter 3, and the pulse-Doppler
  radar of Chapter 8, for which a car at 30 m/s shifts the echo by
  2001.38 Hz. An L-band surveillance radar at 1.3 GHz, the kind that
  watches the airspace around an airport, joins them in an exercise of
  Chapter 8.
- **A 77 GHz automotive FMCW sensor.** It sweeps 4 GHz in 51.2 μs and
  resolves ranges 3.75 cm apart with an analogue-to-digital converter
  running at only 10 MHz (Chapter 12).
- **Synthetic aperture radars.** An airborne L-band radar with a 2 m
  antenna, flying at 100 m/s, would see only a 360 m blur at 3 km with its
  real beam; synthesizing an aperture 359.8 m long, it images points to
  0.886 m (Chapter 12). A C-band satellite with a 10 m antenna at 850 km
  synthesizes an aperture of 4.81 km and resolves 5 m along track. X-band
  imaging satellites work on the same principle at a shorter wavelength.

### What the book finds

Radar rewards careful reasoning and punishes habits carried over from
other fields. A comparison shows how often the first answer is wrong.
Each row is a result derived and checked in the chapter named.

| Question | First guess | What the book finds | Chapter |
|---|---|---|---|
| What does doubling the range cost? | 6.02 dB, as for a one-way link | 12.04 dB: the echo falls as `R⁻⁴` | 1 |
| Can a radar detect a target it cannot range? | no | yes: 165.89 km of detection range, 149.90 km of unambiguous range | 1 |
| How does a low target fade with range? | as `R⁻⁴` | through nulls and lobes 12.04 dB above free space, then as `R⁻⁸` | 2 |
| Is a bigger sphere at the same frequency always brighter? | yes, `σ = πa²` | no: near `ka = 1` it reaches 3.65 times `πa²` | 3 |
| Does a fluctuating target need more SNR? | always | at `P_d = 0.9` yes, 7.96 dB more; at `P_d = 0.3` slightly less | 3 |
| What do a million times fewer false alarms cost? | a large margin | 2.55 dB, from `10⁻⁶` to `10⁻¹²` | 4 |
| Does peak power set detection? | yes | no: only the pulse energy appears in the matched filter's SNR | 5 |
| Are low range sidelobes free? | with a good window | no: Hamming's −42.68 dB costs 1.34 dB of SNR and a 47 % wider peak | 6 |
| Can a clever waveform give one sharp spike in delay and Doppler? | yes | no: the volume under `|χ|²` is fixed at `E²` | 7 |
| Does a fast target look fast? | yes | a 120 m/s target can appear at −29.90 m/s; a 30 m/s one can be cancelled as clutter | 8 |
| What does a 1 dB rise in noise do to a fixed threshold? | little | 17.1 times as many false alarms | 9 |
| Can a half-wavelength array be spread out to save elements? | freely | no: at 0.7λ a beam steered to 45° has a full copy at −46.18° | 10 |
| Does a smoother tracker track better? | yes | it can fall 466 m behind a half-g turn | 11 |
| Does a bigger antenna give a sharper SAR image? | yes | no: the azimuth resolution is `D/2`, so smaller is sharper | 12 |

## Why it matters

Radar is one of the few technologies that work through darkness, cloud,
rain and smoke, at ranges from centimetres to thousands of kilometres. It
is used wherever something has to be found, measured or watched without
being touched.

**Air traffic and defence.** Surveillance radars like the S-band radar of
Chapter 1 watch the airspace around airports and along air routes; their
budget, beam and detection theory are Chapter 1 to Chapter 4. Every such
radar faces the trade-off of Chapter 8 between unambiguous range and
unambiguous velocity, and the clutter of Chapter 9: echoes from ground,
sea and rain that are tens of decibels stronger than an aircraft. Phased
arrays (Chapter 10) steer their beams electronically in microseconds and
can null a jammer, and trackers (Chapter 11) turn their detections into
the trajectories a controller sees.

**Cars.** The 77 GHz sensor in a car's bumper is a frequency-modulated
continuous-wave radar. It measures the range and range rate of every
vehicle ahead from one frame of chirps, and Chapter 12 shows how a cheap
converter can deliver centimetre resolution.

**Earth observation.** Synthetic aperture radar images the Earth's surface
day and night through cloud: sea ice, floods, crops, ground subsidence and
ships. Its resolution comes not from a large antenna but from signal
processing, and Chapter 12 forms such an image from simulated raw data.
The corner reflectors that calibrate those images are the trihedrals of
Chapter 3.

**Weather and science.** Weather radars measure rain by its echo; the
`λ⁻⁴` law of small scatterers in Chapter 3 is why rain is nearly invisible
to long-wavelength radars and bright at short wavelengths. Radar
altimeters, planetary radars and ground-penetrating radars use the same
equation and the same matched filter.

**Ideas that travel.** Much of what radar engineers invented is now
everywhere. The matched filter (North 1963, from a 1943 report) is the
optimum receiver of every digital communication link. The ambiguity
function (Woodward 1953) is the time–frequency uncertainty relation of
signal processing, in the form a waveform designer uses. The Kalman filter
(Kalman 1960) guides spacecraft and phones. Adaptive beamforming
(Capon 1969) is used in sonar, seismology and wireless base stations.
Detection theory, with its probabilities of detection and false alarm, is
the language of medical tests and machine-learning classifiers. Learning
these ideas where they were born, with the physics that motivated them,
is a good way to learn them for every field that borrowed them.

## How this book teaches radar

The book grows out of a course, *Radar Engineering: From the Radar
Equation to Synthetic Aperture Radar*, built around one Python module,
`radar.py`, and twelve notebooks. The course's theory companion states
each chapter's results tersely, for a reader who already knows the
subject. This book takes the same material, keeps every result, derivation
and number, and teaches it at the pace of a student meeting it for the
first time. Three choices shape it.

**Every stage is simulated at complex baseband and checked against a
closed form.** A radar is a chain of linear operations (filters,
correlations, Fourier transforms, weighted sums) followed by nonlinear
decisions (thresholds, associations). Each link of the chain can be
written in closed form for simple cases, and each can be simulated on a
computer for any case. The book does both, every time. The far-field
pattern of an aperture is computed by quadrature and compared with
`sin(πu)/(πu)`; the detection probability is computed by the Marcum `Q`
function and by a seeded Monte Carlo; the ambiguity function of four
waveforms is computed on a grid and its volume compared with `E²` to
twelve digits; a SAR image is focused from simulated echoes and its
resolution compared with `0.886 D/2`. Agreement tests the code;
disagreement, where it is predicted, teaches the physics.

**Every numerical answer is checked against an independent one.** Each
chapter has a program that prints the numbers the chapter quotes and
asserts each one against a value computed another way. The details are
below, in "How to use the code".

**Every chapter has a place where intuition fails.** Radar is full of
results that surprise a careful newcomer: the fourth-power law, the cost
of low sidelobes, the fixed volume of the ambiguity function, the target
that vanishes at a blind speed, the antenna that gives a sharper image by
being smaller. Each chapter names a natural expectation, shows that it
is wrong, and shows why. A section below collects them.

### Analogies, comparisons and callbacks

The mathematics of radar is compact, and the same few formulas carry a
great deal of meaning, so the book explains each idea more than one way.
It draws on pictures such as these:

- shouting in a canyon and timing the echo, for ranging, and for the
  second-time-around echo that answers a shout made before the last one;
- a torch shining on a mirror ball, for the `R⁻⁴` law: the light spreads
  on the way out, and what the ball scatters spreads again on the way back;
- light through a slit, whose diffraction pattern is the Fourier transform
  of the opening, for an antenna's pattern as the transform of its
  aperture;
- a whisper under a hiss, for a signal in receiver noise;
- a key fitting a lock, or a template laid over a page, for the matched
  filter, which is the one filter shaped exactly like the echo it is
  looking for;
- a chirping bird whose long song is squeezed into a click, for pulse
  compression;
- a bump of sand of fixed volume that can be pushed around but not
  removed, for the ambiguity function;
- the pitch of a passing siren, for the Doppler shift;
- a wagon wheel in a film that seems to turn backwards or stand still,
  for blind speeds and velocity folding;
- judging whether a voice is loud against the noise of the room it is in,
  for a constant-false-alarm-rate threshold;
- a stadium wave, steered by the timing of each spectator, for a phased
  array;
- blending a weather forecast with a noisy thermometer reading, trusting
  each according to its record, for the Kalman filter;
- a long lens synthesized by walking past a scene with a short one, for
  synthetic aperture radar.

It also compares: a one-way link against the two-way radar, a uniform
aperture against a tapered one, a steady target against a fluctuating one,
coherent against noncoherent integration, an unmodulated pulse against a
chirp of the same energy, a fixed threshold against an adaptive one,
cell-averaging against order-statistic CFAR, uniform weights against
adaptive ones, a real beam against a synthetic aperture. And it calls
back, because radar reuses its few ideas relentlessly. The sinc pattern of
a uniform aperture in Chapter 2, with its first sidelobe at −13.26 dB and
its half-power width of `0.886` in natural units, returns as the
compressed chirp of Chapter 6, the uniform array of Chapter 10 and the SAR
impulse response of Chapter 12. The Hamming taper that costs an antenna
1.344 dB of gain in Chapter 2 costs a pulse compressor exactly the same
1.344 dB of SNR in Chapter 6, because it is the same Cauchy–Schwarz
inequality. The unambiguous range of Chapter 1, the blind speeds of
Chapter 8, the grating lobes of Chapter 10 and the PRF limit of SAR in
Chapter 12 are four faces of one fact: a signal sampled too slowly is
aliased.

## The thread through the twelve chapters

Read in order, the chapters tell one story in four parts.

**Part I, the budget** (Chapter 1 to Chapter 4), asks how much echo power
reaches the receiver and how much it must exceed the noise. It starts with
timing and the radar equation, then refines each factor in the equation:
the antenna's gain and the propagation path (Chapter 2), the target's
radar cross section (Chapter 3), and the receiver noise together with the
detection theory that converts a signal-to-noise ratio into probabilities
of detection and false alarm (Chapter 4).

**Part II, the waveform** (Chapter 5 to Chapter 7), asks what the receiver
should do with the echo. The matched filter maximizes the signal-to-noise
ratio, and its output is the waveform's autocorrelation, so the waveform's
bandwidth sets the resolution. Pulse compression with a chirp gets the
energy of a long pulse and the resolution of a short one. The ambiguity
function describes every waveform's response in delay and Doppler at once,
and proves that no waveform can be perfect in both.

**Part III, separating targets** (Chapter 8 to Chapter 10), sorts echoes
by velocity, by local background and by angle. Doppler processing works
across pulses in slow time; CFAR detection sets the threshold from the
neighbouring cells, against noise and clutter whose level is unknown; the
phased array forms, steers and shapes beams electronically, and moves its
nulls onto jammers.

**Part IV, from detections to products** (Chapter 11 and Chapter 12),
turns detections into trajectories with the Kalman filter, then applies
the whole toolkit twice more: to the FMCW radar, where range becomes a
beat frequency, and to synthetic aperture radar, where a moving antenna
becomes a long one and the echoes become an image.

Five ideas run under all four parts.

- **The Fourier transform.** An antenna pattern is the transform of the
  aperture illumination (Chapter 2). A matched filter's output has the
  transform `|S(f)|²` (Chapter 5). A chirp's spectrum follows from
  stationary phase (Chapter 6). The ambiguity function is a transform for
  each delay (Chapter 7). Slow-time samples are transformed into Doppler
  filters (Chapter 8), array weights into a beam (Chapter 10), and slow
  time into azimuth in SAR (Chapter 12). The same sinc, the same 0.886 and
  the same −13.26 dB recur because the same transform recurs.
- **Cauchy–Schwarz.** One inequality proves that a uniformly lit aperture
  has the most gain (Chapter 2), that the matched filter is optimum
  (Chapter 5), that weighting costs SNR (Chapter 6 and Chapter 10) and
  that the ambiguity function peaks at the origin (Chapter 7).
- **Sampling and aliasing.** A pulse train samples range and Doppler, an
  array samples space, a SAR samples its flight path. Each has an
  ambiguity at its sampling rate: second-time-around echoes (Chapter 1),
  blind speeds (Chapter 8), grating lobes (Chapter 10) and the PRF limit
  of SAR (Chapter 12).
- **Energy and bandwidth, not power and duration.** Detection depends on
  the energy on target (Chapter 1 and Chapter 5); resolution depends on
  the bandwidth (Chapter 5, Chapter 6 and Chapter 12). Separating the two
  is the key idea of modern radar waveforms.
- **Statistics of thresholds.** Every decision is a threshold on a random
  quantity, and its error rates follow from a density: Rayleigh and Rice
  (Chapter 4), exponential and chi-square with four degrees of freedom
  (Chapter 3), gamma and order statistics (Chapter 9), Weibull and K
  (Chapter 9), chi-square for the tracking gate (Chapter 11).

## A roadmap

One paragraph per chapter follows, with the result each builds to. The
numbers are printed and checked by the course's programs, and the chapter
named derives each one.

**Chapter 1, Radar Fundamentals: Echoes, Range and the Radar Equation.**
The delay `τ = 2R/c` makes 1 μs of delay 149.9 m of range. A radar that
repeats its pulse at a pulse repetition frequency (PRF) of 1 kHz cannot
tell an echo from the last pulse from one of the pulse before, so its
ranges are unambiguous only to `c/(2·PRF) = 149.9 km`. An unmodulated
pulse of 1 μs resolves targets 150 m apart. Following the power from
transmitter to target and back gives the radar equation,
`SNR = P_t G² λ² σ / ((4π)³ R⁴ k T₀ B F L)`, which the chapter writes as a
column of decibel terms for the S-band surveillance radar: the column adds
to 21.99 dB for a 1 m² target at 100 km. Doubling the range costs
12.04 dB, and the range at which the SNR falls to 13.2 dB is 165.89 km,
beyond the unambiguous range. A simulation of three pulse intervals shows
what that costs: a target at 160 km appears at 10.103 km, 17.04 dB below
a target at 60 km, and a processor that believed the apparent range would
credit the 1 m² target with −47.99 dBsm.

**Chapter 2, Antennas and Propagation.** An antenna's gain and its
effective aperture are tied by `A_e = Gλ²/(4π)`; the 40 dBi antenna of
Chapter 1 needs 7.947 m², a dish 3.181 m across. The far-field pattern is
the Fourier transform of the aperture illumination: a uniform line gives
`sin(πu)/(πu)`, a beam `0.886 λ/D` wide and a first sidelobe at
−13.26 dB; a uniform circle gives the Airy pattern, `1.029 λ/D` wide with
its first null at `1.22 λ/D` and its sidelobe at −17.57 dB. Tapers lower
the sidelobes at the price of width and gain: the cosine taper has
efficiency `8/π²` and sidelobes at −23.00 dB, the Hamming taper sidelobes
near −42.68 dB for 1.344 dB of gain. The chapter then leaves the antenna
for the path. Refraction extends the horizon to `d ≈ 4.12 √h` km; over a
smooth sea a target flies through multipath nulls and lobes 12.04 dB
above free space, then fades as `R⁻⁸`; and 0.01 dB/km of atmospheric
attenuation cuts Chapter 1's 165.89 km to 141.03 km.

**Chapter 3, Targets and Radar Cross Section.** Radar cross section, the
`σ` of the radar equation, is the area that would return the observed
echo if it reradiated isotropically; it has little to do with physical
size. The conducting sphere is solved exactly by the Mie series (Mie
1908). It follows the Rayleigh law `9(ka)⁴ πa²` when small, peaks at 3.6550
times `πa²` at `ka = 1.028`, and settles towards `πa²` when large, while
its total scattering tends to twice its shadow. A 10 cm sphere is
−32.67 dBsm at 100 MHz, −9.42 dBsm at 477 MHz and −15.19 dBsm at 10 GHz. A
1 m² flat plate at 10 GHz is a 41.46 dBsm flash with a null 0.859° off
normal, while a trihedral corner reflector of 1 m edges keeps 36.68 dBsm
over a wide cone. Real targets fluctuate, and Swerling's models (Swerling
1960) put a price on it: for `P_d = 0.9` and `P_fa = 10⁻⁶`, one pulse needs
13.18 dB for a steady target, 21.14 dB for Swerling 1 and 17.30 dB for
Swerling 3.

**Chapter 4, Noise and Detection.** Thermal noise is `kTB`; at the
reference temperature `T₀ = 290 K`, `kT₀ = −173.98 dBm/Hz`. A receiver's
noise figure measures what it adds, and Friis's cascade formula (Friis
1944) explains why the low-noise amplifier comes first: a receiver with
the amplifier ahead of the mixer has a 2.185 dB noise figure, the same
parts in the other order 9.591 dB. The envelope of noise is Rayleigh
distributed, of signal plus noise Rice distributed (Rice 1945), and the
Neyman–Pearson lemma turns the detection problem into a threshold on the
envelope: 5.257 noise standard deviations for `P_fa = 10⁻⁶`. The Marcum
`Q` function then gives the 13.18 dB that a steady target needs for
`P_d = 0.9`, and Albersheim's formula approximates it as 13.115 dB.
Lowering the false-alarm probability by six orders of magnitude costs only
2.55 dB. Integrating ten pulses coherently gains exactly 10 dB;
integrating them noncoherently gains 7.92 dB, an integration loss of
2.08 dB.

**Chapter 5, The Matched Filter.** Among all linear filters, the one
whose impulse response is the time-reversed conjugate of the pulse
maximizes the output SNR, at `2E/N₀` (North 1963). The proof is the
Cauchy–Schwarz inequality, and the bound contains only the pulse energy
`E`: four pulses of energy 64, from a 16-sample pulse of four times the
peak power to a random-phase code, all land on 18.06 dB. The filter's
output is the pulse's autocorrelation, whose width is about `1/B`, so the
range resolution is `c/(2B)`, set by bandwidth. Practical receivers lose
a little against the ideal: an RC filter is at best 0.89 dB worse, at
`Bτ = 0.400`, and a brick-wall filter 0.84 dB, at `Bτ = 1.371`. Sampling
the output adds a straddle loss of up to 2.50 dB at two samples per pulse
width and 6.02 dB at one.

**Chapter 6, Pulse Compression with Linear FM.** A linear-FM pulse, or
chirp, sweeps its bandwidth during a long pulse, and its matched filter
compresses it to a width of `1/B`. A chirp of 10 MHz in 100 μs has a
compression ratio of 1000 and resolves 14.99 m, with a compressed width of
`0.886/B` and a first sidelobe at −13.27 dB, within 0.02 dB of the sinc
limit. A Hamming weighting brings the sidelobes down to −42.66 dB at the
price of 1.34 dB of SNR and a mainlobe 1.47 times wider. A Doppler shift
slides the compressed peak in delay: 50 kHz moves it by 0.5 μs, 75 m in
range, while the peak loses only 0.044 dB. Stretch processing mixes the
echo with a replica of the chirp, turns range into a beat frequency, and
recovers the full 14.99 m resolution from a converter running at 250 kHz
instead of more than 10 MHz.

**Chapter 7, The Ambiguity Function.** The response of a matched filter
to an echo displaced in delay and Doppler is the ambiguity function
(Woodward 1953). Four properties follow from Cauchy–Schwarz, Parseval and
a change of variables: its peak is at the origin; the volume under its
square is `E²` for every waveform; its zero-delay cut depends only on the
envelope; and a chirp shears it. The simple pulse, the chirp, the 13-chip
Barker code and a train of eight pulses look nothing alike, yet each
volume comes out `E²` to twelve digits. The Barker code's −22.28 dB
sidelobes rise to within 3 dB of the peak at half a cycle of Doppler
across the code, and the pulse train's surface is a bed of nails, with
spikes at multiples of the pulse interval in delay and of the PRF in
Doppler.

**Chapter 8, Doppler Processing.** A target closing at `v` shifts the
echo by `f_D = 2v/λ`, which is 2001.38 Hz for 30 m/s at 10 GHz, and a
pulsed radar measures it from the phase advance from pulse to pulse. That
phase is sampled at the PRF, so it aliases: at a 1 kHz PRF the blind
speeds are multiples of 14.99 m/s, and a 30 m/s car is suppressed by 41 dB
by the canceller meant for ground clutter. The two- and three-pulse
cancellers are comb filters, and against clutter spread by 10 Hz they
improve the signal-to-clutter ratio by 27.05 dB and 51.10 dB. A fast
Fourier transform over 64 pulses at a 10 kHz PRF forms a range–Doppler map
with bins 2.342 m/s wide, in which a 120 m/s target appears at −29.90 m/s.
Staggered PRFs of 7 and 8 kHz unfold the ambiguity with the Chinese
remainder theorem, out to 56 kHz or 839.4 m/s.

**Chapter 9, CFAR Detection and Clutter.** A fixed threshold is fragile:
a 1 dB rise in the noise multiplies the false-alarm rate by 17.1. A
cell-averaging CFAR detector estimates the noise from neighbouring cells,
and its false-alarm probability no longer depends on the noise level (Finn
and Johnson 1968). It pays for the estimate with a CFAR loss, 2.01 dB with
16 reference cells and 9.45 dB with 4. A second target in the reference
window masks the first, cutting its detection probability from 0.93 to
0.40; an order-statistic CFAR (Rohling 1983) keeps 0.91, for a slightly
larger loss of 2.93 dB in clean noise. Clutter is signal, not noise: a
−20 dB ground surface fills a cell at 10 km with 25.94 dBsm, and since the
signal-to-clutter ratio varies as `1/R` no amount of transmitter power
improves it. Heavy-tailed sea clutter, Weibull or K distributed, needs a
threshold 6 to 8 dB higher than Rayleigh noise, and a Rayleigh threshold
in K clutter lets through 2117 times too many false alarms.

**Chapter 10, Phased Arrays and Beamforming.** An array of `N` elements
is steered by phase shifts, and its pattern is the geometric series
`sin(Nψ/2)/(N sin(ψ/2))`, the discrete version of Chapter 2's aperture
transform. A 16-element, half-wavelength array has a 6.359° beam at
broadside, 7.349° at 30° and 12.993° at 60° of scan. Spacing the elements
more than the scan allows aliases the beam into grating lobes: at 0.7λ,
a beam steered to 45° has a full copy at −46.18°, and the grating-free
scan stops at 25.38°. A Taylor taper holds the sidelobes at −30 dB for
0.68 dB of SNR. Monopulse measures angle from a single pulse, and the
adaptive MVDR beamformer (Capon 1969) puts a −124.9 dB null on a 40 dB
jammer while keeping 12.006 dB of SINR, within 0.04 dB of the jammer-free
value; estimated from only 32 snapshots, it keeps 0.546 of the optimum, as
Reed, Mallett and Brennan (1974) predict.

**Chapter 11, Tracking.** A tracker associates detections with tracks,
filters their errors with a motion model, and starts and ends tracks. The
Kalman filter (Kalman 1960) for a constant-velocity target converges to a
fixed gain, the α–β filter, and Kalata's tracking index `Λ` (Kalata 1984)
fixes both gains: `Λ = 0.1` gives `α = 0.36`, `β = 0.08` and a filtered
position good to 6 m from 10 m measurements. A Monte Carlo of 4,000
trajectories confirms that the filter's covariance describes its real
errors. A 99 % gate in two dimensions is the chi-square value 9.21, and
nearest-neighbour association can prefer a detection 12 m away to one at
5 m. A 2-of-3 confirmation rule passes a real target with probability
0.972 and a noise track with `3 × 10⁻⁶`. Tuning is the hard part: the
`Λ = 0.1` filter lags a half-g turn by 40 m, and a filter tuned ten times
smoother lags it by 466 m.

**Chapter 12, FMCW Radar and Synthetic Aperture Radar.** A
frequency-modulated continuous-wave radar mixes its echo with the chirp
it is transmitting, so range becomes a beat frequency: the 77 GHz sensor
sweeping 4 GHz resolves 3.75 cm and sees a target at 5 m as a 2.6060 MHz
tone. A sequence of 128 chirps adds a Doppler axis, measuring range rate
to 0.2535 m/s within ±16.223 m/s. Synthetic aperture radar keeps the phase
of every echo along a flight path. A point stays in the beam over an
aperture `L = λR₀/D`, its echoes form a chirp in slow time with Doppler
bandwidth `2v/D`, and compressing that chirp resolves `D/2` along track,
whatever the range or the wavelength. A simulated L-band pass images three
points at three ranges with the same 0.886 m width, and a 4 m antenna
blurs them to 1.773 m. The echoes migrate through 4.3 range cells across
the aperture, and the range–Doppler algorithm (Cumming and Wong 2005)
straightens them; skipping that step costs 8.24 dB of peak.

## Where intuition fails

Each chapter has one or two results that contradict a natural
expectation. They are worth knowing in advance, because each is a
mistake that experienced engineers have made in real designs.

- **Chapter 1: power is a poor lever, and range is not one number.** The
  echo falls as `R⁻⁴`, so every factor in the radar equation enters the
  maximum range as its fourth root, and intuition from one-way links,
  where doubling the range costs 6.02 dB, overestimates what more power
  buys. A longer pulse detects better but resolves worse. Detection range
  and unambiguous range are set by different parameters, so the S-band
  radar detects a target at 160 km and reports it at 10.103 km.
- **Chapter 2: near the surface, the free-space equation errs both ways.**
  A low target does not fade smoothly. It flies through nulls where no
  power helps and lobes 12.04 dB above free space, and beyond the last
  lobe it fades as `R⁻⁸`. Range is expensive to buy and cheap to lose: a
  two-way attenuation of 2.82 dB costs 15 % of the range.
- **Chapter 3: cross section is not size, and fluctuation cuts both
  ways.** A sphere near `ka = 1` is 3.65 times brighter than its optical
  value, and below that it vanishes as `λ⁻⁴`. A fluctuating target costs
  7.96 dB at `P_d = 0.9`, where a fade on the one pulse that matters is a
  miss, but at `P_d = 0.3` it needs less SNR than a steady one (10.20 dB
  against 10.30 dB), because an occasional strong glint is a detection.
- **Chapter 4: false alarms are cheap to suppress.** The Rayleigh tail is
  Gaussian in the threshold, so the threshold grows only as
  `√(ln 1/P_fa)`. Six orders of magnitude of `P_fa` cost 2.55 dB. What
  matters in operation is the false-alarm *rate*, `P_fa` times the number
  of cells tested per second. And a lossy mixer placed before the
  amplifier makes the receiver worse than the mixer alone.
- **Chapter 5: joules, not watts.** The matched filter's SNR depends on the
  pulse energy alone. Two pulses of the same energy, one long and weak, one
  short and strong, are equally detectable; they differ only in
  resolution. A transmitter's peak power is fixed by hardware, so the way
  to more energy is a longer pulse.
- **Chapter 6: there is no free lunch in sidelobes.** Every taper trades
  SNR and resolution for dynamic range. And the chirp's tolerance of
  Doppler has a hidden cost: the pulse still compresses, but at the wrong
  range.
- **Chapter 7: there is no thumbtack.** No waveform has a single sharp
  spike in delay and Doppler with nothing elsewhere. The volume theorem
  forbids it, so the designer only chooses where the unavoidable volume
  goes: a low pedestal (noise-like codes), a ridge (the chirp) or a bed of
  spikes (the pulse train). It is the radar form of the time–frequency
  uncertainty relation.
- **Chapter 8: a fast target is not guaranteed to look fast.** At 10 GHz
  and a 1 kHz PRF a car at 30 m/s is within 0.021 m/s of a blind speed
  and is cancelled with the clutter. At a 10 kHz PRF a 120 m/s aircraft
  folds to −29.9 m/s and appears to recede. The product of the
  unambiguous range and the unambiguous velocity, `cλ/8`, does not depend
  on the PRF, so no single PRF escapes the trade.
- **Chapter 9: an average is not always the right estimate.** A short
  reference window costs SNR, and a long one lets a neighbouring target or
  a clutter edge raise the threshold over the target it should detect.
  More transmitter power does not help against clutter at all, and a
  threshold designed for Rayleigh clutter leaks false alarms by orders of
  magnitude in heavy-tailed sea clutter.
- **Chapter 10: nothing looks wrong at a grating lobe.** The beam is simply
  aliased, because the array samples its aperture. The beam also widens
  with scan, and the familiar `0.886 λ/(Nd cos θ₀)` rule is 2.4 % narrow at
  60°, where the beam has become asymmetric.
- **Chapter 11: the process noise is a choice, not a fact.** `Q` states how
  wrong the motion model is allowed to be. Too small, and the filter
  averages the noise beautifully, lags a manoeuvre by hundreds of metres,
  and claims an accuracy it lacks, so its gate shrinks around the wrong
  place. Too large, and it passes the noise through. The nearest
  neighbour in the statistical sense is not the nearest in metres.
- **Chapter 12: a smaller antenna gives a sharper image.** In SAR the
  range and the wavelength cancel from the azimuth resolution `D/2`: a
  distant point stays in the beam longer, which exactly makes up for the
  coarser angle. The bill comes elsewhere, in the PRF the Doppler band
  needs and the swath it allows. In FMCW the velocity span is set by the
  wavelength and the chirp period, not by the sweep bandwidth.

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

Read down the "Uses" column and the structure is clear. Chapter 1 and
Chapter 4 are the foundation: the radar equation and detection theory are
used everywhere. Chapter 5 and Chapter 6 are the signal-processing core
on which the waveform, Doppler and imaging chapters build. Chapter 10 is
a branch that needs only the aperture transform of Chapter 2 and the
taper trade of Chapter 6, and Chapter 7 can be skimmed by a reader in a
hurry, since later chapters use it only for comparison. One dependence
runs forward: the Swerling models of Chapter 3 average the steady-target
detection probability that Chapter 4 derives in full. Chapter 3 states
what it needs, and a reader who wants the derivation first can read
Chapter 4 before it.

Some reading paths follow.

- **The core**: 1, 4, 5, 6. The radar equation, detection theory, the
  matched filter and pulse compression are the minimum every radar
  engineer needs, and every other chapter assumes them.
- **Surveillance radar**: 1, 2, 3, 4, then 8, 9 and 11. This is the
  classical chain of an air-traffic or air-defence radar, from the link
  budget through Doppler filtering and CFAR to the track.
- **Signal processing**: 4, 5, 6, 7, 8. A reader who knows the radar
  equation, or who comes from communications or audio, can start at
  Chapter 4 and read the waveform and Doppler chapters as applied Fourier
  analysis.
- **Automotive radar**: 1, 4, 5, 6, 8, then the FMCW half of Chapter 12,
  with Chapter 9 for detection and Chapter 10 for the antenna arrays such
  sensors use to measure angle.
- **Imaging**: 1, 2, 5, 6, 8, 12. SAR needs the aperture's beamwidth, the
  matched filter, the chirp and slow-time processing, and little else.
- **Arrays**: 2, 6, 10, with Chapter 4 for the SNR that the array's gain
  and taper change.

A fourteen-week semester can take one chapter a week and leave two weeks
for a project; simulating a complete radar from target to track with
`radar.py` makes a good one. A shorter course can stop after Chapter 9,
with a complete account of a pulse-Doppler surveillance radar, or replace
Chapter 7 and Chapter 11 by Chapter 12.

## What you need to know beforehand

The book assumes the mathematics and physics of the first two years of an
electrical engineering or physics degree, and no radar.

- **Signals and systems**: the Fourier transform and its inverse,
  convolution and correlation, Parseval's theorem, the transform of a
  rectangle (a sinc) and of a Gaussian (a Gaussian), linear filters and
  their frequency response, and sampling with its aliasing. The discrete
  Fourier transform and the FFT are used from Chapter 1 on. The Fourier
  transform is the main tool of the book: Chapter 2, Chapter 5, Chapter 6,
  Chapter 7, Chapter 8, Chapter 10 and Chapter 12 are each, in part, a
  study of one transform.
- **Complex numbers and phasors**: `e^{iθ} = cos θ + i sin θ`, the
  modulus and the phase, and a sinusoid as the real part of a rotating
  phasor. Every radar signal in the book is a complex phasor, and most
  physical quantities are its modulus squared.
- **Probability**: densities and distributions, mean and variance,
  independence, the Gaussian and Rayleigh densities, and the idea of a
  standard error. The exponential, chi-square, Rice, gamma, Weibull and K
  densities are introduced where they are needed, as is the binomial
  distribution of track confirmation.
- **Electromagnetics**: plane waves, wavelength and frequency, power
  density, and an antenna as something that radiates a pattern. Chapter 2
  develops antennas and propagation, and Chapter 3 scattering, from there.
- **Linear algebra**, for Chapter 10 and Chapter 11: matrix products,
  inverses, Hermitian and covariance matrices, and the idea of a quadratic
  form.
- **Python**: functions, loops, and enough NumPy to make and slice arrays,
  take an FFT and multiply matrices with `@`. New NumPy and SciPy calls
  are explained where they first appear.

The book develops the rest: decibels and link budgets (Chapter 1),
Bessel functions (Chapter 2, Chapter 3 and Chapter 4), noise figures and
noise temperatures (Chapter 4), the Neyman–Pearson lemma and the Marcum
`Q` function (Chapter 4), the method of stationary phase (Chapter 6),
order statistics (Chapter 9), the Chinese remainder theorem (Chapter 8),
Lagrange multipliers and the Sherman–Morrison formula (Chapter 10), and
the Kalman filter with its Riccati equation (Chapter 11).

The same signal processing at audio rates is the subject of a sister
course in the same repository, which has no book of its own. Readers who
want more on the FFT, windows and leakage will find it in the python-audio
course, Chapter 8; filters and the Z-transform in its Chapter 7; the
short-time Fourier transform, its uncertainty relation and a median-based
detector in its Chapter 9; and phase as the integral of frequency, the
idea behind every chirp, in its Chapter 6. The numerical methods
underneath (floating point, conditioning, eigenvalues and Monte Carlo
error bars) are in the computational-physics book, §1.1, §2.2 and §10.4.

## How the book is organised

Each chapter has the same four levels.

- A **chapter** opens with a few paragraphs: the problem, why it matters,
  what you will be able to do at the end, and where it sits in the book.
- It has three or four **sub chapters**, numbered `N.k`, each covering one
  major idea, such as the matched filter's optimality or the range–Doppler
  map.
- Each sub chapter has two or three **sections**, numbered `N.k.m`, and
  each section ends with its own **exercises**.
- Each section is made of a few unnumbered **topics**, one idea each, and
  every topic contains at least one **worked example**.

Worked examples are numbered through the chapter as **Example N.j**. An
example works a concrete question and shows the output of the chapter's
example program in a shaded block that starts with a header line such as
`--- Example 4.3: title`. The block is a verbatim copy of what the program
prints, checked whenever the book is built.

Exercises are numbered as **Exercise N.j.** They mix derivations (show
that the cosine taper has efficiency `8/π²`), computations with the
module (change a parameter, predict the result, then run it), design
estimates in SI units (what PRF gives an unambiguous range of 300 km? what
dish diameter gives 40 dBi at 3 GHz with an aperture efficiency of 0.6?),
and conceptual questions (why does a long, low-power pulse detect as well
as a short, powerful one?). Every exercise has an answer or a hint,
collapsible on the web and printed in full in the PDF. Numerical answers
are checked by the same programs as the examples.

Each chapter ends with **Further reading**: the textbooks and original
papers for its subject. Works are cited in the text by author and year,
such as Marcum (1960) or Woodward (1953), and the reading lists are merged
into one numbered **Bibliography** at the end of the book. Two appendices
precede it:

- **Appendix A, Running the course**: installing the dependencies and
  running the notebooks and the checks.
- **Appendix B, Code reference**: every function of `radar.py`, chapter by
  chapter, with its arguments, its units and the numbers to expect.

## How to use the code

The book teaches through the course's own code. Three kinds of program
accompany it, all in Python with NumPy and SciPy, and all deterministic:
random numbers come from seeded generators, so every run reproduces the
same digits.

### The module `radar.py`

All of the course's code is one module, `radar.py`. Its first block is a
**shared core** used by every chapter: the constants `C_LIGHT`, `K_B` and
`T0` (exact SI values from `scipy.constants`, CODATA 2022, and the
reference temperature 290 K), the decibel helpers `db10`, `db20`,
`from_db10` and `from_db20`, `wavelength`, `thermal_noise_power`,
`complex_noise`, `energy` and `fft_correlate`. One block of functions per
chapter follows, from `radar_equation_snr` and `radar_link_budget` in
Chapter 1 to `sar_range_doppler_image` in Chapter 12. The book refers to
the functions by name and quotes them where the code teaches something.

The radar equation itself shows the style. Each argument is in SI units
or in dB, as its name says, and the function returns a linear power ratio:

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

(The docstring is omitted here.) The numerator is the echo power, the
denominator the noise `k T₀ B F` times the losses, and the arrays make the
function work for a whole vector of ranges at once. The companion
`radar_link_budget` returns the same equation as rows of decibels that add
up to the SNR, and Chapter 1 checks that the two agree to nine digits.

The other function worth reading at the start is `fft_correlate`, the
matched filter of the whole course. It computes the cross-correlation
`y[n] = Σ_k x[k + n] h*[k]` with FFTs, and it is used to find echoes in
Chapter 1, to measure matched-filter SNR in Chapter 5, to compress chirps
in Chapter 6, to cut the ambiguity function in Chapter 7 and to compress
SAR echoes in range in Chapter 12.

### The notebooks

Each chapter has a Jupyter notebook in `notebooks/`, from
`ch01-radar-equation.ipynb` to `ch12-fmcw-sar.ipynb`. The notebooks draw
the figures that this book can only describe in words: the radar
equation's SNR against range with its detection and unambiguous ranges,
aperture patterns beside their illuminations, the multipath lobes of a
target over the sea, the Mie series of a sphere, Rayleigh and Rice
densities over histograms of simulated samples, compressed chirps with
and without a taper, ambiguity surfaces, range–Doppler maps, a CFAR
threshold riding over a clutter edge, steered and nulled array patterns,
a track through a turn, and a focused SAR image. Each ends with a cell of
things to change. The book points to the notebook wherever a plot would
help, and it is worth having the chapter's notebook open while reading.
From the course directory:

```bash
make deps    # python3 -m pip install -r requirements.txt
make run     # execute all 12 notebooks into out/
```

or `jupyter lab notebooks/` to work interactively. The notebooks are kept
without outputs; `make run` writes executed copies to `out/`.

### The theory checks

The course's theory companion quotes a few hundred numbers, and a single
program, `theory_examples.py`, computes and checks all of them through
`radar.py`. It needs only NumPy and SciPy and runs in a few seconds:

```bash
make theory
```

It ends with its scorecard:

```text
=============================================
 theory scorecard: 295 / 295 checks passed
=============================================
```

### The chapter programs

Each chapter of this book has its own program, `book/examples/chNN.py`,
which computes every worked example of the chapter and checks every number
the chapter states, including the numerical answers to its exercises. The
programs start the same way:

```python
import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import radar
```

Each worked example begins with a call such as `example("4.3", "…")`,
which prints the `--- Example 4.3: …` header line, then prints the numbers
the example quotes and asserts each one. `CHECK(condition, message)`
asserts a fact, such as which of two candidates a tracker picks.
`CHECK_CLOSE(got, want, tol, message)` compares two numbers, with an
absolute tolerance when the expected value is at most one and a relative
tolerance above. A failure is reported on standard error, so it never
disturbs the quoted output, and it makes the program exit with a nonzero
status. The last line reports the count, in the form
`Chapter 4 examples: … checks passed, 0 failed`.

The value a program checks against is always **independent** of the
computation: a closed form derived in the text, a second method, an exact
constant, or a Monte Carlo estimate with its error bar. A function is
never checked against itself. To run the programs and check the book:

```bash
make book-check          # every chapter
make book-check CH=4     # one chapter
```

This runs each program, confirms that every output block in the chapter
appears verbatim in its output, and checks the chapter's structure. A
chapter passes only with zero failed checks.

**The principle.** *Every number in this book comes from a program that
asserts it.* If the module changes and a number moves, the build fails
before the text can go out of date.

The numbers were produced on x86-64 Linux with Python 3.11, NumPy 2.4 and
SciPy 1.17. They are printed to at most about eight significant digits,
the precision their checks support, so that they do not depend on the
linear-algebra library underneath.

## Why every number is checked

In a laboratory a wrong setup often announces itself. In a calculation it
does not: a missing factor of 2, a sign error in a phase or a field ratio
taken for a power ratio still prints plausible numbers, in the same format
and with the same number of digits as a right answer. Radar adds a hazard
of its own. Its quantities span enormous ranges (the S-band budget
multiplies 1 MW by `R⁻⁴ = 10⁻²⁰ m⁻⁴` and divides by `kT₀ ≈ 4 × 10⁻²¹ W/Hz`),
so an error of 3 dB is easy to make and hard to see. The book practises
three habits against it.

**Check against something independent.** Every computed result is
compared with a quantity the computation did not use. The decibel column
of Chapter 1 is compared with the linear formula written out; the
aperture patterns of Chapter 2 are integrated numerically and compared
with sincs and Bessel functions; the Mie series of Chapter 3 is computed
twice, once with SciPy's Bessel functions and once with recurrences; the
detection probabilities of Chapter 4 come from the Marcum `Q` function and
from integrating the Rice density; the steady-state Kalman gain of
Chapter 11 comes from a Riccati solver and from Kalata's closed form.
Monte Carlo results are accepted within three standard errors, and the
standard error is printed beside them.

**Check the scaling, not only the value.** One number can agree by luck;
a scaling law cannot. Halving the range must add exactly 12.04 dB. When
`ka` halves in the Rayleigh region, the deviation from `9(ka)⁴` must fall
by a factor near 4, and it falls by 3.995. Doubling the width of a
clutter spectrum must cost the two-pulse canceller 6 dB and the
three-pulse canceller 12 dB. Doubling a SAR antenna must double the
azimuth width, and it goes from 0.886 m to 1.773 m.

**Explain every discrepancy.** A tolerance is only as good as its reason,
so each gap between a computed and an exact value is traced to its cause.

- Albersheim's formula gives 13.115 dB where the Marcum `Q` function gives
  13.183 dB (Chapter 4). The formula is a fit, stated to 0.2 dB, and to
  the linear (envelope) detector, not the square-law one.
- A Monte Carlo of a million noise samples at `P_fa = 10⁻³` finds 0.00093
  (Chapter 4). That is not a bug: three standard errors are 0.00009.
- The chirp's first sidelobe is −13.27 dB, not the sinc's −13.26 dB
  (Chapter 6). A time–bandwidth product of 1000 is large but finite, and
  the exact finite-`BT` cut predicts the difference.
- The pulse train's first Doppler spike is 0.9365 of the peak, not
  `sinc(1/5) = 0.9355` (Chapter 7). The pulse is sampled, and the sampled
  pulse's Dirichlet kernel predicts 0.9365 exactly.
- A 16-element array's first sidelobe is −13.15 dB, not −13.26 dB
  (Chapter 10). The −13.26 dB is a limit for many elements; 1024 elements
  reach it.
- The range peaks of the FMCW map sit within a bin of the target's range
  at the *middle* of the frame (Chapter 12), because the target moves
  during the frame; the simulation includes that motion on purpose.

The checks make sure that each such explanation is tested by a number
rather than accepted because it sounds right.

## Notation and conventions

### Units and decibels

The book uses **SI units** throughout: metres, seconds, hertz, watts,
kelvin. Ranges are often given in kilometres and times in microseconds,
always with the unit written. The constants `c` and `k` are exact
(`c = 299 792 458 m/s`, `k = 1.380649 × 10⁻²³ J/K`), and the mean Earth
radius is 6371 km.

Engineering quantities are quoted in **decibels**, and the book follows
one rule without exception: *a decibel value is 10 log₁₀ of a power
ratio.* The suffix names the reference.

| Unit | Meaning | Example |
|---|---|---|
| dB | a ratio of two powers | SNR 21.99 dB; a loss of 6 dB |
| dBi | antenna gain relative to an isotropic radiator | 40 dBi |
| dBsm | radar cross section relative to 1 m² | a 1 m² target is 0 dBsm |
| dBW, dBm | power relative to 1 W, to 1 mW | 1 MW is 60 dBW; dBm = dBW + 30 |
| dB Hz | bandwidth relative to 1 Hz | 1 MHz is 60 dB Hz |
| dB m² | an area such as `λ²`, relative to 1 m² | `λ²` at 3 GHz is −20.01 dB m² |
| dBW/Hz, dBm/Hz | a noise density | `kT₀` is −203.98 dBW/Hz = −173.98 dBm/Hz |
| dB/decade | the slope of a power in dB against `log₁₀ R` | free space −40, beyond the last multipath lobe −80 |

When the ratio is of **fields, voltages or amplitudes**, the decibel value
is `20 log₁₀` of the amplitude ratio, which is `10 log₁₀` of the
corresponding power ratio. The number is the same either way; the formula
changes because power goes as the square of amplitude. The book says so
wherever an amplitude appears. Antenna patterns `E(u)`, ambiguity
functions `|χ|`, compressed pulses and array factors are amplitudes, so a
first sidelobe "at −13.26 dB" means `20 log₁₀ |E| = −13.26`, a sidelobe
with 4.7 % of the peak's power. The Barker code's sidelobe of 1 against a
peak of 13 is `20 log₁₀(1/13) = −22.28 dB`, and a straddle loss computed
from the amplitude `1 − |u|/τ` is `20 log₁₀(1 − |u|/τ)`. The module keeps
the two apart in its names: `db10` for powers, `db20` for amplitudes.

Three more habits keep budgets honest.

- **Products add, sums do not.** Decibels turn products into sums, which
  is why a radar equation is written as a column of dB terms. But the
  powers of two signals, or of signal and noise, must be added in linear
  units: 10 dB plus 10 dB of noise from two sources is 13.01 dB, not
  20 dB.
- **Losses are positive, changes are signed.** A loss `L ≥ 1` divides the
  SNR, and "a loss of 2.50 dB" means the same as "a change of −2.50 dB".
  The text uses whichever reads more naturally and keeps the sign
  meaning clear.
- **One way or two way.** An antenna gain, a propagation factor or an
  attenuation acts once on transmit and once on receive. The book says
  which: an attenuation of `α` dB/km one way costs `2αR` dB in the
  budget; a scan loss of 3.01 dB one way at 60° is 6.02 dB two way; the
  multipath factor `F` enters the echo power as `F⁴`.

A few figures are worth knowing by heart: 3.01 dB is a factor of 2 in
power, 6.02 dB a factor of 4 (or 2 in amplitude), 10 dB a factor of 10,
and 12.04 dB a factor of 16, the price of doubling a radar's range.

### Noise, the reference temperature and SNR

**The reference temperature is `T₀ = 290 K`**, close to room temperature,
by the IEEE convention. Thermal noise in a bandwidth `B` has the available
power `kTB`, and at `T₀`

    k T₀ = 4.00388 × 10⁻²¹ W/Hz = −173.98 dBm/Hz.

A receiver's **noise figure** `F` is defined with its input at `T₀`: it is
the ratio of input to output SNR in that case, and the receiver adds noise
as if its input were at `T₀ + T_e`, with the effective noise temperature
`T_e = T₀(F − 1)`. The book writes `F` for the linear ratio and quotes it
in dB, as in "a 3 dB noise figure". The radar equation's noise term
`k T₀ B F` therefore assumes that the antenna delivers noise at `T₀`. A
radar looking at a cold sky receives less, and a fuller treatment
replaces `T₀` by the antenna's own noise temperature plus `T_e`; the book
keeps `T₀`, as the course does, and says where that matters.

**White noise** has a flat spectrum. For a real signal the book writes its
two-sided power spectral density as `N₀/2`, so that the noise power in a
bandwidth `B` of positive frequencies is `N₀B`, and `N₀ = k T₀ F` when the
noise is referred to the receiver input. At **complex baseband**, noise is
a circular complex Gaussian sequence `n = n_I + i n_Q` with independent
quadratures. Watch the meaning of `σ²` here. In the detection theory of
Chapter 4, `σ²` is the variance of *each quadrature*, so the noise power
is `E|n|² = 2σ²` and the single-sample SNR of a phasor of amplitude `A` is
`A²/(2σ²)`. Everywhere else, and in the module's `complex_noise(shape,
power)`, the quantity given is the *total* noise power per complex sample,
`E|n|²`. The text says which at each use.

**Every SNR in the book is a ratio of a signal power to the mean noise
power**, and the text always says two more things about it.

- **Per pulse or integrated.** The radar equation of Chapter 1 gives the
  **single-pulse** SNR: the echo power during one pulse over the noise in
  the receiver bandwidth `B`. With `B ≈ 1/τ` that is the pulse energy over
  the noise density, `E/N₀`, which is what a matched filter delivers. When
  `N` pulses are combined the book distinguishes the **SNR per pulse**
  from the **integrated** SNR. Coherent integration multiplies the SNR by
  exactly `N`; noncoherent integration gains less. For `P_d = 0.9` and
  `P_fa = 10⁻⁶`, a steady target needs 13.18 dB in one pulse, or
  3.18 dB per pulse over ten pulses integrated coherently (13.18 dB after
  integration), or 5.27 dB per pulse integrated noncoherently. The
  165.89 km of Chapter 1 is a single-pulse range; integration extends it.
  Requirements quoted as "dB/pulse" are always per pulse.
- **Peak or average.** The signal power in an SNR is the **peak**: the
  power of the echo during the pulse, or of the filter output at the
  instant it is sampled, which the matched filter makes the peak of its
  response. The radar equation uses the **peak transmitted power** `P_t`.
  The average transmitted power, `P_t` times the duty cycle `τ·PRF`, does
  not enter the single-pulse SNR. The word **mean** is kept for an average
  over target fluctuations: the Swerling targets of Chapter 3 and Chapter 9
  are specified by their mean SNR `S̄`, the SNR of the average RCS.

One factor of 2 needs care. North's bound for a real signal in white noise
of two-sided density `N₀/2` is `2E/N₀`, where the signal power is the
instantaneous peak of a real waveform, which for a carrier-borne pulse is
twice its power averaged over a carrier cycle. At complex baseband, with
noise power `σ²` per sample and `E = Σ|s|²`, the same argument gives
`E/σ²`, the form the module's simulations check. The two describe the same
receiver; the factor 2 (3.01 dB) belongs to the real-signal convention,
and the text never mixes the two in one calculation.

Two related ratios appear later: the **signal-to-clutter ratio** of
Chapter 8 and Chapter 9, in which the "noise" is the echo of the ground,
sea or rain, and the **signal-to-interference-plus-noise ratio** (SINR) of
an array in Chapter 10, against a jammer whose power per element is given
as a jammer-to-noise ratio (JNR). Detection probabilities `P_d` and
false-alarm probabilities `P_fa` are per test: per range cell, per
range–Doppler cell, or per gate.

### Signals, phase and the Doppler sign

**Complex baseband.** A real radar signal at carrier frequency `f_c` is
written as the real part of a complex envelope times the carrier,
`Re{s(t) e^{i2πf_c t}}`, and the book and the module work with `s(t)`
alone. An echo delayed by `τ` arrives with the carrier phase factor
`e^{−i2πf_c τ}`, which for a target at range `R` is `e^{−i4πR/λ}`.

**The Doppler sign: positive for a closing target.** Throughout the book,
a radial velocity `v` is positive when the target approaches, and the
Doppler shift is

    f_D = 2v/λ,

positive for a closing target, like the rising pitch of an approaching
siren. It follows from the phase convention: with `R(t) = R₀ − vt`, the
echo phase `−4πR(t)/λ` increases at the rate `4πv/λ`, a frequency of
`2v/λ`. The module generates slow-time samples in exactly this way, so the
Doppler shift appears without being put in by hand:

```python
def slow_time_samples(range_m, radial_velocity, frequency, prf, n_pulses, amplitude=1.0):
    m = np.arange(n_pulses)
    r = range_m - radial_velocity * m / prf
    return amplitude * np.exp(-4j * np.pi * r / wavelength(frequency))
```

A Doppler-shifted echo is therefore `s(t) e^{+i2πf_D t}`, and the
ambiguity function is defined to match:
`χ(τ, f) = ∫ s(t) s*(t − τ) e^{i2πft} dt`. Some texts define it with
`s*(t + τ)` (Levanon and Mozeson 2004), which flips the sign of the
chirp's shear; the book states its convention where it matters. With it, an
up-chirp `e^{iπkt²}` puts a closing target's compressed peak *early*, by
`f_D/k`, that is, at a shorter range; the synthetic aperture's slow-time
Doppler `−2v²η/(λR₀)` is positive before the point of closest approach,
when the target is closing.

**One exception, stated where it occurs.** The FMCW radar of Chapter 12
forms its beat signal as the product of the transmitted and the conjugated
received signal, `tx·rx*`, and labels its targets by **range rate**,
`dR/dt`, positive when the target *recedes*. In that convention a target
at 12.3 m approaching at 4.5 m/s is listed at −4.5 m/s. The physics is the
same; the sign of the label is opposite, and Chapter 12 states it.

**Fourier transforms.** The forward transform is
`S(f) = ∫ s(t) e^{−i2πft} dt`, as computed by `numpy.fft.fft`; the
ambiguity function's Doppler axis uses the opposite sign, as its
definition shows. The normalized sinc is `sinc x = sin(πx)/(πx)`, as in
NumPy's `np.sinc`, so its first zero is at `x = 1`; where the unnormalized
`sin x/x` appears, it is written out.

**Angles.** Array angles `θ` are measured from broadside, and patterns are
often written in `u = sin θ`, in which a steered beam only translates. The
text quotes angles in degrees; the module takes radians.

### Notation

The book writes mathematics as the course text does. Inline formulas sit
in the running text, as in `R_u = c/(2·PRF)`, and displayed equations
stand on their own, indented:

    SNR = P_t G² λ² σ / ((4π)³ R⁴ k T₀ B F L).

The radar literature uses a small alphabet for a large subject, and some
letters carry several meanings. The book follows the standard usage and
keeps the meanings apart by context; the table lists the overloaded ones.

| Symbol | Meanings | Chapters |
|---|---|---|
| `k` | Boltzmann's constant (`kT₀`); wavenumber `2π/λ`; chirp rate `B/T` in Hz/s; the rank of an order-statistic CFAR; a time step | 1, 4; 2, 3, 10; 6, 7, 12; 9; 11 |
| `τ` | two-way delay; pulse width; also a lag in a correlation | 1, 5, 6, 7 |
| `T`, `T_r` | pulse or chirp duration, and the pulse repetition interval `1/PRF`; also the sampling period of a tracker | 6, 7, 8, 12; 11 |
| `σ` | radar cross section; a noise standard deviation; with subscripts, spreads `σ_f`, `σ_w`, `σ_v` | 1, 3; 4; 8, 11 |
| `σ⁰` | clutter cross section per unit area | 9 |
| `η` | aperture or taper efficiency; filter efficiency; volume reflectivity; a detection threshold; SAR slow time | 2; 5; 9; 3; 12 |
| `α` | attenuation (dB/km); the CFAR threshold multiplier; the α–β position gain | 2; 9; 11 |
| `F` | noise figure; multipath propagation factor; Kalman state transition matrix | 1, 4; 2; 11 |
| `L` | loss factor; synthetic aperture length | 1; 12 |
| `R` | range; a covariance matrix (interference in arrays, measurement noise in tracking) | all; 10, 11 |
| `D` | antenna length or diameter; the range-migration factor `D(f_η)` | 2, 12; 12 |
| `N` | number of pulses, chips, samples, reference cells or array elements | all |

Other symbols keep one meaning: `λ` is the wavelength, `f_c` the carrier
frequency, `B` the bandwidth, `G` the antenna gain, `A_e` the effective
aperture, `E` a signal energy, `P_t` the peak transmitted power, `P_d` and
`P_fa` the probabilities of detection and false alarm, `χ` the ambiguity
function, `Λ` the tracking index, `θ₀` a steering angle, `v` a speed and
`f_D` a Doppler shift. `ln` is the natural logarithm and `log₁₀` the
common one; `x*` is the complex conjugate and `ᴴ` the conjugate transpose.

**Counting.** Pulses, samples and array elements are counted from 0 in
the code, as Python arrays are, and from 1 or 0 in the text as the
formula requires; the text says so where it matters. Range–Doppler maps
and ambiguity surfaces are returned with zero Doppler in the middle (the
FFT output shifted by `np.fft.fftshift`). The Swerling cases are numbered
0 (steady) to 4, as Swerling (1960) numbered them.

### Code conventions

The excerpts in the book are short, real extracts of `radar.py` or of a
chapter program, never pseudocode.

- **Signals are complex NumPy arrays** at baseband, one sample per entry;
  `|s|²` is power in watts at a 1 Ω reference, and `energy(s, dt)` is
  `Σ|s|² dt`.
- **Arguments are SI or dB, as named.** A parameter called `gain_db` or
  `noise_figure_db` is in dB; one called `frequency`, `bandwidth` or
  `target_range` is in Hz or metres. Functions return linear power ratios
  unless their name says otherwise (`required_snr_db`, `albersheim_snr_db`).
- **Randomness is seeded.** Every random function takes an `rng` argument,
  a `np.random.Generator`. With the default `rng=None` each call makes a
  fresh generator seeded with 0, so two calls without `rng` return the same
  noise; pass one shared generator for independent draws.
- **Vectorized where it is natural.** Most functions accept arrays of
  ranges, frequencies or angles and return arrays of the same shape.

### References

References inside this book are links, to a chapter or to a numbered
section (written with the sign §), and they become page references in the
PDF. Worked examples and exercises are referred to by number in plain
text, as in Example 4.3 or Exercise 8.2. The literature is cited by author
and year and collected in the Bibliography. Sister books and courses in
the same series are cited in plain text: the python-audio course by
chapter, the computational-physics book and the quantum mechanics book by
section. The last is cited where an analogy helps, as when the ambiguity
function's volume theorem meets the uncertainty relation of the quantum
mechanics book, §3.3. Topics the book names but does not develop
(nonlinear FM, interacting multiple-model trackers, the system noise
temperature of a cold-sky antenna) are said to belong to "a second
course".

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
