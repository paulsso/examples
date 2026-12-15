# Chapter 7 — The Ambiguity Function

The matched filter of [Chapter 5](05-matched-filter.md) and the pulse compressor of [Chapter 6](06-pulse-compression.md) were
each built for one echo: a delayed copy of the transmitted pulse. Real
targets move. An aircraft closing on an S-band radar at 300 m/s shifts
its echo by 6 kHz. How does the filter respond to an echo displaced in
delay and in Doppler at once? Woodward (1953) answered with one function
of two variables, the **ambiguity function** `χ(τ, f)`. Its magnitude is
a surface over the delay–Doppler plane, and almost every resolution and
ambiguity question about a waveform is a question about its shape.

The chapter derives four properties that govern every waveform: the
peak sits at the origin, the zero-delay cut depends only on the envelope,
a linear FM shears the surface, and the volume under `|χ|²` is fixed.
With them it works through the standard catalogue (simple pulse, chirp,
Barker codes, pulse train), checked against the course's
`ambiguity_function`. After it you can read an ambiguity surface, predict
where a waveform puts a moving target and how much signal it loses, say
why no binary Barker code beats 13 chips, and explain why no waveform can
be sharp in delay and Doppler with nothing anywhere else.

The last point is the heart of the chapter. Think of `|χ|²` as a heap of
sand of fixed size. A designer with a spade can pat it into a spike, a
ridge, a low plateau or a row of mounds, but sand pushed out of one
place goes somewhere else. The **volume theorem** fixes the amount of
sand; the catalogue shows where each waveform puts it.

The chapter joins range resolution, which came from bandwidth ([Chapters
1](01-radar-equation.md), [5](05-matched-filter.md) and [6](06-pulse-compression.md)), to velocity, which [Chapter 8](08-doppler-processing.md) measures over many pulses; the
pulse train's "bed of nails" in [§7.3.3](#733-pulse-trains-the-bed-of-nails) shows both kinds of
ambiguity on one surface. The chapter's program `book/examples/ch07.py` prints and checks every number
below, and the notebook `notebooks/ch07-ambiguity-function.ipynb` draws
the surfaces in colour.

## 7.1 Definition and General Properties

This sub chapter defines the ambiguity function from the matched filter,
fixes the conventions, and proves the properties that hold for every
waveform. The catalogue of particular waveforms follows in [§7.2](#72-the-simple-pulse-and-the-chirp)
and [§7.3](#73-phase-codes-and-pulse-trains).

### 7.1.1 The Matched Filter Meets a Moving Target

A matched filter answers the question "is my pulse here?" The ambiguity
function asks what it answers when a slightly different pulse arrives.

#### A Filter Built for One Echo, Fed Another

Work at complex baseband, as the whole course does. The transmitted
signal is the real passband waveform `√2 Re{s(t) e^{i2πf₀t}}`, where `f₀` is
the carrier and `s(t)` the complex envelope. A target at range `R(t)`
returns the envelope delayed by `2R/c` and multiplied by the carrier phase
`e^{−i4πR(t)/λ}`. If the target closes at radial speed `v` (so
`R(t) = R₀ − vt`), that phase advances at the rate

    f_D = 2v/λ,

the Doppler shift, positive for a closing target. This is the sign
convention used throughout the book and in `radar.py`: positive
frequencies rotate as `e^{+i2πft}`, and a closing target multiplies the
baseband echo by `e^{+i2πf_D t}`.

[§5.2.1](05-matched-filter.md#521-the-output-is-the-autocorrelation) built the filter matched to `s`, with impulse response
`h(t) = s*(−t)`. Its output for an input `x(t)` is the correlation

    y(τ) = ∫ x(t) s*(t − τ) dt,

and for a stationary target at zero delay, `x = s`, this is the
autocorrelation of `s`, which peaks at `y(0) = E = ∫|s|² dt`. Now feed the
same filter the echo of a moving target at zero delay, `x(t) = s(t) e^{i2πft}`:

    χ(τ, f) = ∫ s(t) s*(t − τ) e^{i2πft} dt.

This is Woodward's **ambiguity function**: the matched filter's output at
time `τ` when the echo carries Doppler `f`. Equivalently, `|χ(τ, f)|` is
the response of a filter tuned to the point `(0, 0)` of the delay–Doppler
plane to a target displaced from it by `τ` in delay and `f` in Doppler.
Exercise 7.1 shows that the origin is no special place.

Think of shouting into a canyon from a moving car: the echo comes back
late, and also at a slightly higher pitch, like a passing siren. A
listener who expects the exact shout still recognizes part of the shifted
echo; `|χ|` measures how much.

A Doppler shift matters within one pulse once the phase `2πft` it adds
has turned by a sizeable fraction of a cycle across the pulse, so that
the pieces no longer add in phase. The measure is `f_D T`.

**Example 7.1** (How much Doppler a pulse sees). Four radars that recur in
the book, with `f_D` from `radar.doppler_shift` and the product `f_D T`
for each one's pulse length `T`:

```text
--- Example 7.1: How much Doppler a pulse sees
radar                                    f0  v (m/s)   f_D (Hz)  T (us)    f_D T
airport approach, 1 us pulse          2.8 GHz      100     1868.0       1   0.0019
S-band surveillance, 13 us code       3.0 GHz      300     6004.2      13   0.0781
77 GHz automotive, 50 us chirp       77.0 GHz       30    15410.7      50   0.7705
X-band fire control, 100 us chirp    10.0 GHz      680    45364.7     100   4.5365
```

The airport radar's short pulse sees a five-hundredth of a cycle, so
Doppler is irrelevant within its pulse and is measured from pulse to
pulse ([§8.1.2](08-doppler-processing.md#812-fast-time-and-slow-time)). The 13 μs code sees 8 % of a cycle, the automotive
chirp three quarters and the fire-control chirp four and a half. For
these long pulses the Doppler term inside `χ` matters.

#### Reading the Surface: Grid, Units and Conventions

`χ(τ, f)` is complex; its magnitude is what a detector sees. Some facts
about reading it:

- **Units.** At a 1 Ω reference, `χ(0, 0) = ∫|s|² dt = E` is the pulse
  energy in joules. Tables use `|χ|/E`, which is 1 at the origin.
- **Decibels.** `|χ|` is an amplitude, like a voltage, so the loss in dB is
  `20 log₁₀(|χ|/E) = 10 log₁₀(|χ|²/E²)`, ten times the logarithm of a
  power ratio. The output noise does not depend on the signal, so
  `|χ(τ, f)|²/E²` is also the fraction of the matched filter's peak SNR (`E/N₀` at complex baseband, [§5.1.2](05-matched-filter.md#512-the-cauchyschwarz-bound)) that survives the mismatch: it is an SNR
  loss for a single pulse, at the output peak.
- **The `sinc`.** `sinc x = sin(πx)/(πx)`, as NumPy's `np.sinc`.
- **Conventions differ.** Levanon and Mozeson (2004), among others, write
  `s*(t + τ)` where this book writes `s*(t − τ)`. That replaces `τ` by
  `−τ`, which flips the direction of the chirp's shear in [§7.2.2](#722-the-chirps-sheared-ridge)
  and changes nothing else (Exercise 7.3).

The module evaluates `χ` on a grid. For a signal of `N` samples at rate
`f_s`, `ambiguity_function` uses every lag `τ = m/f_s`, `|m| < N`, forms
the product `s[n] s*[n − m]`, and Fourier transforms it over `n`:

```python
for row, m in enumerate(lags):
    if m >= 0:
        prod[row, m:] = s[m:] * np.conj(s[:n - m])
    else:
        prod[row, :n + m] = s[:n + m] * np.conj(s[-m:])
# e^{+i2πft}: an inverse DFT times its length
chi = np.fft.fftshift(np.fft.ifft(prod, n_doppler, axis=1) * n_doppler, axes=1) / sample_rate
```

For a fixed lag, `χ(τ, ·)` is the Fourier transform, with the
`e^{+i2πft}` kernel, of `p_τ(t) = s(t) s*(t − τ)`; hence the *inverse*
DFT times its length. Dividing by `f_s` supplies the `dt`. The Doppler
grid has `n_doppler` points spaced `f_s/n_doppler`, running from `−f_s/2`
to just below `f_s/2`. The companion `ambiguity_delay_cut(signal,
sample_rate, doppler)` computes one row of constant Doppler at any
frequency, not only a grid frequency, by correlating the Doppler-shifted
pulse with the original (a matched filter mismatched in Doppler).

**Example 7.2** (The module against the definition). Six random complex
samples, eight Doppler bins: small enough to compare every grid point with
a plain double sum over the definition, with no FFT:

```text
--- Example 7.2: The module against the definition
6 random complex samples at fs = 1 MHz, 8 Doppler bins: grid of 11 lags x 8 Dopplers
  lags -5 ... +5 us, Dopplers -500 ... +375 kHz in steps of 125 kHz
  E = sum |s|^2 dt = 7.898261 uJ, |chi(0,0)| = 7.898261 uJ
  max |module - direct double sum| / E < 1e-12: True
```

The grid has `2N − 1 = 11` lags and one Doppler period; the sampled `χ`
is periodic in `f` with period `f_s`, so one period holds everything.

#### Exercises

**Exercise 7.1.** The echo of a target at delay `τ₀` with Doppler `f` is
`x(t) = s(t − τ₀) e^{i2πft}`. Show that the matched filter's output at time
`t` is `e^{i2πfτ₀} χ(t − τ₀, f)`, so that the output magnitude is the
surface `|χ|` moved to `τ₀`.

<details><summary>Answer</summary>

`y(t) = ∫ s(u − τ₀) e^{i2πfu} s*(u − t) du`. Substitute `u = u′ + τ₀`:
`y(t) = e^{i2πfτ₀} ∫ s(u′) s*(u′ − (t − τ₀)) e^{i2πfu′} du′
= e^{i2πfτ₀} χ(t − τ₀, f)`. A range change only moves the surface along
the delay axis.

</details>

**Exercise 7.2.** Prove that `|χ(−τ, −f)| = |χ(τ, f)|` for every signal,
and check it on the module's grid for the Barker 13 code. How must the
Doppler columns be indexed?

<details><summary>Answer</summary>

`χ(−τ, −f) = ∫ s(t) s*(t + τ) e^{−i2πft} dt`. Put `t = t′ − τ`:
`= e^{i2πfτ} ∫ s(t′ − τ) s*(t′) e^{−i2πft′} dt′ = e^{i2πfτ} χ*(τ, f)`,
a half-turn symmetry. On the grid, row `i` maps to row `2N − 2 − i`, and with an even `n_doppler` the
fftshifted column `j` (frequency `(j − n_d/2) f_s/n_d`) maps to column
`(n_d − j) mod n_d`. The program finds the two surfaces equal to better
than `10⁻¹²E`.

</details>

**Exercise 7.3.** Define Levanon's form `χ_L(τ, f) = ∫ s(t) s*(t + τ)
e^{i2πft} dt`. Express it in terms of this book's `χ`, and find the line
along which the chirp's ridge lies in the `χ_L` convention.

<details><summary>Answer</summary>

`χ_L(τ, f) = χ(−τ, f)`. The book's chirp ridge `f = −kτ` becomes
`f = +kτ`; volume, peak and cuts are unchanged.

</details>

### 7.1.2 The Peak and the Two Cuts

Three facts hold for every waveform, each from one line of algebra.

#### The Peak and Its Ceiling

Apply the Cauchy–Schwarz inequality `|∫ a b*|² ≤ ∫|a|² ∫|b|²` ([§5.1.2](05-matched-filter.md#512-the-cauchyschwarz-bound)
used it to derive the matched filter) to `a(t) = s(t) e^{i2πft}` and
`b(t) = s(t − τ)`. Both have energy `E`, so

    |χ(τ, f)| ≤ E = χ(0, 0).

The surface is highest at the origin. Equality needs `a ∝ b`,
which for a pulse of finite length happens only at `τ = 0, f = 0`.

A sharper bound is more useful. Take magnitudes inside the integral
first:

    |χ(τ, f)| ≤ ∫ |s(t)| |s(t − τ)| dt.

The right side depends only on the envelope `|s|`, not on the phase. For a
constant-envelope pulse of length `T` and amplitude `A` (every chirp and
every phase code in this chapter), `|s(t)||s(t − τ)| = A²` on the overlap
of the pulse and its shifted copy, which has length `T − |τ|`. So

    |χ(τ, f)| ≤ (T − |τ|) A² = (1 − |τ|/T) E.

A triangle is a ceiling over every surface of a constant-envelope pulse.
Phase modulation can only lower the surface under it, never raise it. The
plain pulse touches the ceiling along its zero-Doppler cut; the next
example shows that a chirp touches it along its ridge.

**Example 7.3** (The triangle is a ceiling). The program computes the
surfaces of a `BT = 32` chirp, the Barker 13 code and a random-phase
13-chip code, checks that no grid point rises above the ceiling and that
the value `E` occurs only at the origin, and reports the highest point
of each surface at `τ = T/4`, where the ceiling is 0.75:

```text
--- Example 7.3: The triangle is a ceiling
ceiling |chi(tau, f)| <= (T - |tau|) E/T for constant-envelope pulses; values re E
  linear FM, BT = 32         max over the grid of |chi| - ceiling: +3.3e-16; at tau = T/4: max_f |chi|/E = 0.7500 (ceiling 0.75) at f = -2.5000 MHz
  Barker 13                  max over the grid of |chi| - ceiling: +1.0e-16; at tau = T/4: max_f |chi|/E = 0.2922 (ceiling 0.75) at f = -0.1683 MHz
  random-phase 13-chip code  max over the grid of |chi| - ceiling: +1.1e-16; at tau = T/4: max_f |chi|/E = 0.3313 (ceiling 0.75) at f = -0.5337 MHz
```

The excesses are rounding errors. The chirp reaches the ceiling exactly,
at the Doppler `−2.5 MHz` that [§7.2.2](#722-the-chirps-sheared-ridge) will call `−kτ`. The two
phase codes stay far below it: they keep their surface low away from the
origin, which is what a code is for.

#### The Zero-Delay Cut Sees Only the Envelope

Set `τ = 0` in the definition:

    χ(0, f) = ∫ |s(t)|² e^{i2πft} dt.

The phase of `s` has cancelled. The **zero-delay cut**, the filter's
response to a target at the right range but with Doppler `f`, is the
Fourier transform of the power envelope `|s(t)|²` and nothing else. Every
constant-amplitude pulse of length `T`, whether plain, chirped or
phase-coded, has the same zero-delay cut as the plain pulse of that
length:

    |χ(0, f)| = E |sinc(fT)|,

with nulls at `f = n/T`. A coded pulse cannot be made more or less
sensitive to Doppler at its own range by changing its code. The phase
modulation decides only how the response behaves *off* zero delay.

At zero delay the only difference between echo and reference is the
Doppler phase ramp `2πft`; once it turns through a whole cycle across the
pulse (`fT = 1`) the energy cancels exactly, whatever the code.

**Example 7.4** (The zero-delay cut sees only the envelope). Four pulses
of `T = 13 μs` sampled at 8 MHz: a plain pulse, the Barker 13 code with
1 μs chips, a chirp of `B = 1 MHz` and a random-phase code. The program
evaluates `|χ(0, f)|/E` at three frequencies with `ambiguity_delay_cut`:

```text
--- Example 7.4: The zero-delay cut sees only the envelope
|chi(0, f)|/E for four pulses of T = 13 us (fs = 8 MHz, 104 samples):
  pulse                      20.00 kHz       38.46 kHz       76.92 kHz
  plain 13 us pulse           0.892463        0.636644        0.000000
  Barker 13                   0.892463        0.636644        0.000000
  chirp, B = 1 MHz            0.892463        0.636644        0.000000
  random-phase code           0.892463        0.636644        0.000000
  sinc(f T)                   0.892454        0.636620        0.000000
```

The four rows agree to `10⁻¹²` with the sampled pulse's kernel
([§7.2.1](#721-the-simple-pulse)). At `f = 1/(2T) = 38.46 kHz` all four
have lost 3.92 dB (`20 log₁₀(2/π)`), the same number as the worst-case straddle
loss of a compressed pulse in [§5.4.2](05-matched-filter.md#542-compressed-pulses-and-the-loss-budget) and the scalloping loss of a
rectangular window in the python-audio course, Chapter 8: in each case a
rectangle's transform, a sinc, is evaluated half a null-spacing off its
peak.

#### The Zero-Doppler Cut Sees Only the Spectrum

The dual statement holds in frequency. Write `S(ν)` for the spectrum of
`s`. The Doppler-shifted signal `s(t)e^{i2πft}` has spectrum `S(ν − f)`,
and the delayed reference `s(t − τ)` has spectrum `S(ν)e^{−i2πντ}`.
Parseval's relation `∫ a b* dt = ∫ A B* dν` then gives

    χ(τ, f) = ∫ S(ν − f) S*(ν) e^{i2πντ} dν.

This **frequency-domain form** is the time-domain definition with the
roles of time and frequency exchanged. At `f = 0`,

    χ(τ, 0) = ∫ |S(ν)|² e^{i2πντ} dν:

the **zero-Doppler cut** is the inverse transform of the energy spectrum
`|S|²`, that is, the autocorrelation of [§5.2.1](05-matched-filter.md#521-the-output-is-the-autocorrelation). It depends on the
spectrum's magnitude only. A wide, flat `|S|²` gives a narrow cut, which
is the whole argument of pulse compression in [§6.2.1](06-pulse-compression.md#621-the-compressed-pulse): the chirp's
`|S|²` is nearly flat over `B`, so its zero-Doppler cut is about `1/B`
wide.

Two waveforms with the same envelope and the same `|S|²` therefore have
identical cuts along both axes, yet their surfaces can differ completely
off the axes.

**Example 7.5** (Up- and down-chirps: same zero-Doppler cut, opposite
ridges). A down-chirp `e^{−iπkt²}` is the complex conjugate of the
up-chirp. Its spectrum is the up-chirp's reflected in frequency, so
`|S|²` is the same up to that reflection, and its envelope is identical.
The program compares the zero-Doppler cuts, computes the cut a second way
from the inverse FFT of `|S(ν)|²`, and locates the ridge of each at
`τ = T/4`:

```text
--- Example 7.5: Up- and down-chirps: same zero-Doppler cut, opposite ridges
B = 10 MHz, T = 3.2 us: zero-Doppler cuts of the up- and down-chirp differ by < 1e-12 E: True
  zero-Doppler cut = inverse transform of |S(nu)|^2 (FFT of length 512) to < 1e-12 E: True
  at tau = T/4 the ridge is at -2.5000 MHz (up) and +2.5000 MHz (down)
```

The cuts along both axes are identical, and the surfaces are mirror
images: one ridge runs down to the right, the other up. A radar that
transmits an up-chirp and then a down-chirp exploits exactly this
([§7.2.2](#722-the-chirps-sheared-ridge)). Exercise 7.6 shows the general rule: reversing a
waveform in time (and conjugating it) reflects its surface in the delay
axis.

#### Exercises

**Exercise 7.4.** Show from the zero-delay cut that a 13-chip Barker code
of 1 μs chips has its first Doppler null at the same frequency as an
unmodulated 13 μs pulse. What is that frequency?

<details><summary>Answer</summary>

`χ(0, f)` sees only `|s|²`, which is the same constant over 13 μs for
both pulses, so both cuts are `E sinc(fT)` with the first null at
`1/T = 76.92 kHz`. The program finds `|χ(0, 1/T)| < 10⁻¹²E` for the code
on the module's grid, and equal values for the code and the plain pulse
at `1/(2T)` (Example 7.4).

</details>

**Exercise 7.5.** Use the ceiling `|χ(τ, f)| ≤ (1 − |τ|/T)E` to predict
the largest value the chirp of Example 7.3 can take at `τ = T/2`, and the
Doppler where it takes it.

<details><summary>Answer</summary>

The ceiling at `T/2` is `0.5E`. The chirp reaches its ceiling on the ridge
`f = −kτ = −(B/T)(T/2) = −B/2 = −5 MHz`. The program agrees.

</details>

**Exercise 7.6.** Let `u(t) = s*(−t)`. Show that
`|χ_u(τ, f)| = |χ_s(τ, −f)|`. What does this say about the up-chirp and
the down-chirp, and about a real phase code played backwards?

<details><summary>Answer</summary>

`χ_u(τ, f) = ∫ s*(−t) s(τ − t) e^{i2πft} dt`. Put `t = τ − t′`:
`= e^{i2πfτ} ∫ s(t′) s*(t′ − τ) e^{−i2πft′} dt′ = e^{i2πfτ} χ_s(τ, −f)`.
The chirp `e^{iπkt²}` is even in `t`, so `s*(−t)` is the down-chirp, and
its surface is the up-chirp's with `f → −f`: the ridge flips. A real
code played backwards is reflected in Doppler. The program checks the
identity on a random complex signal.

</details>

### 7.1.3 The Volume Theorem

The ceiling limits the height; this theorem fixes the amount.

#### Two Applications of Parseval

Fix the delay `τ`. Then `χ(τ, ·)` is the Fourier transform of the single
function `p_τ(t) = s(t) s*(t − τ)`. Parseval's relation for that transform
says that the energy is the same in both domains:

    ∫ |χ(τ, f)|² df = ∫ |p_τ(t)|² dt = ∫ |s(t)|² |s(t − τ)|² dt.

The left side is the **delay marginal**, the volume of `|χ|²` in the thin
strip at delay `τ`. The right side involves only the envelope `|s|²`, not
the phase modulation. Now integrate over `τ` and swap the order on the
right:

    ∫∫ |χ(τ, f)|² dτ df = ∫ |s(t)|² [∫ |s(t − τ)|² dτ] dt = ∫ |s(t)|² E dt = E².

That is the **volume theorem** (Woodward 1953):

    ∫∫ |χ(τ, f)|² dτ df = E².

Since the peak is also `E²`, the normalized surface `|χ|²/E²` has peak 1
and volume 1 for every waveform there is. The volume's unit, that of
`τ·f`, is dimensionless: a cell of 1 μs by 1 MHz, or 1 ms by 1 kHz.

This is the heap of sand of the introduction, now with its exact mass. A
designer cannot remove ambiguity, only move it.

**Example 7.6** (The delay marginal and the volume of a random code).
A code of 31 chips of 1 μs with random amplitudes and phases, four samples
per chip, 256 Doppler bins. The random amplitudes make the envelope
uneven, so the delay marginal is not trivial:

```text
--- Example 7.6: The delay marginal and the volume of a random code
31 chips of 1 us with random amplitudes and phases, fs = 4 MHz, 256 Doppler bins:
  delay marginal int |chi(tau,f)|^2 df, in units of E^2/T: lag 0: 1.286220, 1 chip: 0.932666, 10 chips: 0.797110
  equals int |s(t)|^2 |s(t - tau)|^2 dt at every lag to < 1e-12 (relative): True
  volume / E^2 = 1.000000000000
```

Each strip volume equals the envelope's overlap integral, and together
they add up to `E²` to twelve digits. For a constant envelope the strip
volume is `(T − |τ|)A⁴`, a triangle again.

#### The Sampled Theorem, and Where the Simple Pulse Keeps Its Volume

The sampled theorem is exact. The DFT of each lag's product obeys the
discrete Parseval relation provided `n_doppler ≥ N`, so that no samples
are cut off, and the rectangle rule of `ambiguity_volume` gives
`Σ_m Σ_n |s[n]|²|s[n − m]|² dt² = (Σ|s|² dt)² = E²` with no
discretization error.

How the volume spreads is a separate question. The simple pulse's sinc
sidelobes decay only as `1/f`, so a surprising share lies far out in
Doppler.

**Example 7.7** (The sampled volume, and where the simple pulse keeps it).
A 1 μs pulse at 64 MHz (64 samples) on Doppler grids from exactly `N` to
`16N` bins, and then the share of its volume within `|f| ≤ 1/T` and
`|f| ≤ 3/T`, over all delays, on a finer surface. The shares are checked
against a quadrature of the closed form of [§7.2.1](#721-the-simple-pulse), using
`∫₀ˣ sinc² u du = [Si(2πx) − sin²(πx)/(πx)]/π`:

```text
--- Example 7.7: The sampled volume, and where the simple pulse keeps it
simple pulse, T = 1 us, fs = 64 MHz (64 samples): volume / E^2 on Doppler grids of
     64 bins: 1.000000000000
    127 bins: 1.000000000000
    256 bins: 1.000000000000
   1024 bins: 1.000000000000
share of the volume within |f| <= F (all delays), fs = 128 MHz, 2048 bins:
  F = 1/T: 0.8013 (quadrature of the closed form: 0.8015)
  F = 3/T: 0.9328 (quadrature of the closed form: 0.9326)
```

Any grid with at least `N` Doppler bins gives exactly 1. Only 80 % of the
simple pulse's volume lies within its first Doppler nulls, and 7 % lies
beyond three times that: a sinc's sidelobes are low but many.

#### Exercises

**Exercise 7.7.** A transmitter doubles its pulse amplitude. By what
factor do the peak `|χ(0, 0)|`, the volume, and the normalized volume
change?

<details><summary>Answer</summary>

`E` grows by 4, so the peak grows by 4 and the volume `E²` by 16. The
normalized surface `|χ|²/E²` is unchanged, with peak 1 and volume 1.
Scaling a waveform changes the SNR, not its ambiguity.

</details>

**Exercise 7.8.** Use the frequency-domain form to show that the volume of
`|χ|²` at a fixed Doppler `f`, summed over delay, is
`∫ |S(ν)|² |S(ν − f)|² dν`. Evaluate it at `f = 0` for the simple pulse
in two ways and deduce `∫ sinc⁴ x dx`.

<details><summary>Answer</summary>

For fixed `f`, `χ(·, f)` is the inverse transform of `S(ν − f)S*(ν)`;
Parseval gives `∫|χ(τ, f)|² dτ = ∫|S(ν)|²|S(ν − f)|² dν`. At `f = 0` in the
time domain, `∫ (T − |τ|)² dτ = 2T³/3` (unit amplitude). In frequency,
`S(ν) = T sinc(νT)`, so `∫ T⁴ sinc⁴(νT) dν = T³ ∫ sinc⁴ x dx`. Hence
`∫ sinc⁴ x dx = 2/3`. The program's quadrature gives 0.66667.

</details>

**Exercise 7.9.** What share of the volume of any constant-envelope pulse
lies in the strip `|τ| ≤ T/2`? Check it on the simple pulse's grid.

<details><summary>Answer</summary>

The strip volume at delay `τ` is `(T − |τ|)A⁴`, so the share in
`|τ| ≤ δ` is `∫_{−δ}^{δ}(T − |τ|)dτ / T² = 1 − (1 − δ/T)²`, which is
`3/4` at `δ = T/2`. The program's trapezoid sum over the strip gives
0.750000. The answer is the same for every code of that envelope.

</details>

## 7.2 The Simple Pulse and the Chirp

The two oldest radar waveforms have closed-form surfaces, and between them
they show the two basic shapes: a mound and a ridge.

### 7.2.1 The Simple Pulse

The unmodulated pulse is the reference for every other waveform.

#### The Triangle and the Sinc

Take `s(t) = 1` for `0 ≤ t < T` and zero elsewhere, so `E = T`. For
`0 ≤ τ < T`, the product `s(t) s*(t − τ)` is 1 on the overlap
`τ ≤ t < T`, of length `T − τ`, and zero elsewhere. Its Fourier transform
with the `e^{+i2πft}` kernel is a phase factor times
`(T − τ) sinc(f(T − τ))`, since the transform of a rectangle of length
`a` is `a sinc(fa)` up to a phase that depends on where the rectangle
sits. Negative `τ` gives the same with `|τ|` (Exercise 7.10). So

    |χ(τ, f)| = (T − |τ|) |sinc(f(T − |τ|))|,   |τ| < T,

and zero for `|τ| ≥ T`. Along `f = 0` it is the triangle `T − |τ|`, the
autocorrelation of a rectangle ([§5.2.1](05-matched-filter.md#521-the-output-is-the-autocorrelation)). Along `τ = 0` it is
`T sinc(fT)`, the zero-delay cut every pulse of length `T` shares. In
between, each delay row is a sinc that grows *wider* as `|τ|` grows,
because the overlap that is being transformed grows shorter. The surface
is a single smooth mound, `2T` wide at its base in delay, with its first
Doppler nulls at `±1/T` on the zero-delay cut and low sinc ripples
running out along the Doppler axis.

The mound states the simple pulse's dilemma: it resolves about `T` in
delay (`cT/2` in range, as in [§1.2.1](01-radar-equation.md#121-resolving-two-targets)) and `1/T` in Doppler, and the two
cannot be fine at once.

**Example 7.8** (The simple pulse against its closed form). A 1 μs pulse
at 128 MHz on 2048 Doppler bins (62.5 kHz apart), compared with the closed
form over `|f| ≤ 3/T`:

```text
--- Example 7.8: The simple pulse against its closed form
simple pulse, T = 1 us, fs = 128 MHz: |chi(0,0)| = 1.000000 us = E; Doppler grid 6.25e+04 Hz
  max | |chi| - (T - |tau|)|sinc(f (T - |tau|))| | / T over |f| <= 3/T: 9.6e-05
  zero-Doppler cut = triangle T - |tau| to < 1e-12 T: True
```

The zero-Doppler cut is the triangle to rounding. Away from it the grid
and the closed form differ by up to `10⁻⁴T`, which the next topic
explains.

#### What Sampling Changes

The module works with `N` samples spaced `dt`, not with a continuous
rectangle. The sampled pulse's zero-delay cut is a geometric sum,

    Σ_{n=0}^{N−1} e^{i2πf n dt} dt,   |·| = dt |sin(πfN dt)/sin(πf dt)|,

a **Dirichlet kernel**, instead of `T |sinc(fT)|`. With `N dt = T` and
both divided by `E = T`, they share a numerator, and their ratio is

    D(f)/sinc(fT) = πf dt / sin(πf dt) = 1 + (πf dt)²/6 + …,

since `sin x = x − x³/6 + …`. The sampled cut is larger by a relative
`(πf dt)²/6`. The kernel is periodic with period `f_s = 1/dt`, as every
sampled spectrum is; the same kernel returns in [§7.3.3](#733-pulse-trains-the-bed-of-nails) for a pulse
train, with `dt` replaced by the pulse repetition interval.

**Example 7.9** (What sampling changes: the Dirichlet kernel). The
zero-delay cut of a 1 μs pulse at two sample rates and three Doppler
frequencies:

```text
--- Example 7.9: What sampling changes: the Dirichlet kernel
zero-delay cut of a 1 us pulse: sampled kernel D(f) vs sinc(fT); relative excess vs (pi f dt)^2/6
  fs =   128 MHz, f = 0.5/T: D = 0.636636, sinc = 0.636620, D/sinc - 1 = 2.510e-05, (pi f dt)^2/6 = 2.510e-05
  fs =   128 MHz, f = 1.5/T: D = 0.212255, sinc = 0.212207, D/sinc - 1 = 2.259e-04, (pi f dt)^2/6 = 2.259e-04
  fs =   128 MHz, f = 2.5/T: D = 0.127404, sinc = 0.127324, D/sinc - 1 = 6.278e-04, (pi f dt)^2/6 = 6.275e-04
  fs =    32 MHz, f = 0.5/T: D = 0.636876, sinc = 0.636620, D/sinc - 1 = 4.017e-04, (pi f dt)^2/6 = 4.016e-04
  fs =    32 MHz, f = 1.5/T: D = 0.212976, sinc = 0.212207, D/sinc - 1 = 3.624e-03, (pi f dt)^2/6 = 3.614e-03
  fs =    32 MHz, f = 2.5/T: D = 0.128611, sinc = 0.127324, D/sinc - 1 = 1.011e-02, (pi f dt)^2/6 = 1.004e-02
```

The program checks `D/sinc − 1` against the exact `x/sin x − 1`; the
leading term `(πf dt)²/6` misses only the next term, `7x⁴/360`.
Quartering the sample rate multiplies the excess by 16. At 128 MHz the excess at `2.5/T` is `6.3×10⁻⁴` of a
sidelobe of height 0.127, about `8×10⁻⁵`. Example 7.8's `9.6×10⁻⁵T` has the same origin, in the row `τ = T/2`, whose wider sinc puts `f = 3/T` on a sidelobe.

#### Resolution Constants

How wide is a mound? Woodward (1953) defined two widths that the volume
theorem makes natural. The **time resolution constant** and the **frequency
resolution constant** are

    T_res = ∫ |χ(τ, 0)|² dτ / E²,     F_res = ∫ |χ(0, f)|² df / E².

Each is the area under the squared, normalized cut, which is the width of
a rectangle of height 1 with the same area. By the two Parseval
relations of [§7.1.3](#713-the-volume-theorem), `T_res = ∫|S|⁴ dν / E²` and
`F_res = ∫|s|⁴ dt / E²`. For the simple pulse, `∫(T − |τ|)² dτ = 2T³/3`
gives `T_res = 2T/3`, and `∫|s|⁴ dt = T` gives `F_res = 1/T`. For any
constant-envelope pulse `F_res = 1/T`; for a flat spectrum of width `B`,
`T_res = 1/B`.

**Example 7.10** (Woodward's resolution constants). The simple pulse of
Example 7.8 and the `BT = 32` chirp of Example 7.3, with the chirp's
`T_res` also computed from `∫|S|⁴` by FFT:

```text
--- Example 7.10: Woodward's resolution constants
simple pulse T = 1 us: time constant 0.666687 us (2T/3 = 0.666667 us), frequency constant 1.000000 MHz (1/T)
chirp B = 10 MHz, T = 3.2 us: time constant 99.39 ns = 0.9939/B (int |S|^4 / E^2 = 99.39 ns), frequency constant 312.50 kHz (1/T = 312.50 kHz)
products: simple pulse 0.6667, chirp 0.0311 (1/BT = 0.0312)
airport approach radar, 1 us at 2.8 GHz: c T_res/2 = 99.93 m, Doppler 1/T = 1 MHz = 53.53 km/s of radial velocity
```

The airport radar's 1 μs pulse resolves about 100 m in range but only
53.5 km/s in velocity: a single short pulse says nothing useful about how
fast an aircraft moves, which is why such radars measure velocity over
many pulses ([§7.3.3](#733-pulse-trains-the-bed-of-nails) and [Chapter 8](08-doppler-processing.md)).

The product line is a warning. The chirp's constants multiply to about
`1/(BT)`, 21 times below the simple pulse's `2/3`, as if it had beaten
the trade-off. It has not: its cuts are narrow because its volume has
moved *off* both axes, onto a diagonal ridge neither cut sees. Cuts alone
can flatter a waveform.

#### Exercises

**Exercise 7.10.** Derive the simple pulse's `|χ(τ, f)|` for
`−T < τ < 0`.

<details><summary>Answer</summary>

For `τ < 0`, `s(t − τ) = s(t + |τ|)` is 1 for `−|τ| ≤ t < T − |τ|`, so the
product is 1 on `0 ≤ t < T − |τ|`, of length `T − |τ|`. Its transform
has magnitude `(T − |τ|)|sinc(f(T − |τ|))|`. The surface is even in `τ`
and in `f`, consistent with Exercise 7.2.

</details>

**Exercise 7.11.** The airport radar of Example 7.1 (2.8 GHz, 1 μs) sees an
aircraft closing at 100 m/s. How many dB does the Doppler mismatch cost
the matched filter at the right range?

<details><summary>Answer</summary>

`f_D = 1868.0 Hz`, `f_D T = 0.00187`, and the loss is
`20 log₁₀ sinc(0.00187) ≈ 20 log₁₀(1 − (πf_DT)²/6) = −5.0×10⁻⁵ dB`. It is
negligible: a short pulse is Doppler tolerant because it cannot tell
Doppler at all (a velocity resolution of 53.5 km/s).

</details>

**Exercise 7.12.** For a 1 μs pulse, what sample rate keeps the relative
error of the sampled zero-delay cut below `10⁻⁶` out to `f = 2.5/T`?

<details><summary>Answer</summary>

Need `(πf dt)²/6 < 10⁻⁶` with `f dt = 2.5/N`, so
`N > 2.5π/√(6×10⁻⁶) = 3206`: a sample rate of at least 3.21 GHz. The
error falls only as `f_s⁻²`, so a high-accuracy check costs many samples.

</details>

### 7.2.2 The Chirp's Sheared Ridge

The linear-FM chirp of [Chapter 6](06-pulse-compression.md) compresses a long pulse into a short
one. Its surface shows the price.

#### The Shear Property

Multiply any pulse `s` by a quadratic phase, `s_k(t) = s(t) e^{iπkt²}`, as
[Chapter 6](06-pulse-compression.md) does to make a chirp of rate `k = B/T`. The lag product picks up
the factor

    e^{iπk(t² − (t − τ)²)} = e^{iπk(2tτ − τ²)} = e^{−iπkτ²} e^{i2π(kτ)t},

a constant phase times a tone at frequency `kτ`. A tone multiplying the
function being Fourier transformed shifts the transform by that frequency,
so

    χ_k(τ, f) = e^{−iπkτ²} χ(τ, f + kτ),   |χ_k(τ, f)| = |χ(τ, f + kτ)|.

At each delay `τ`, the chirp's Doppler row is the original row slid by
`−kτ`. Rows near `τ = 0` hardly move; rows far out move far. The surface
is **sheared**, like a deck of cards pushed sideways so that each card
slides in proportion to its height, and each row's volume is unchanged.

**Example 7.11** (The shear property, exactly on the grid). For the
`BT = 32` chirp (`B = 10 MHz`, `T = 3.2 μs`, 40 MHz, 1024 bins), the
slide `kτ` per lag of 25 ns is exactly two Doppler bins, so the identity
can be checked point by point against the rectangular pulse of the same
length with no interpolation:

```text
--- Example 7.11: The shear property, exactly on the grid
chirp k = B/T = 3.125e+12 Hz/s; Doppler bin 39062.5 Hz, lag 25 ns: k tau moves 2 bins per lag
  max over the grid of | |chi_chirp(tau, f)| - |chi_rect(tau, f + k tau)| | / E < 1e-12: True
```

The identity is exact for the sampled chirp, whose lag product is a
sampled tone; the shift is cyclic, since the surface is periodic in
Doppler.

#### The Closed Form and Its Ridge

Apply the shear to the simple pulse's surface:

    |χ(τ, f)| = (T − |τ|) |sinc((f + kτ)(T − |τ|))|,   |τ| < T.

The mound has been sheared into a **ridge** along the line `f = −kτ`. On
the ridge the sinc is 1 and the height is `T − |τ|`, the ceiling of
[§7.1.2](#712-the-peak-and-the-two-cuts): the chirp spends all of its allowed height on the ridge.
Off the ridge it falls as a sinc in `f + kτ`.

The two cuts follow at once. At zero Doppler,
`|χ(τ, 0)| = (T − |τ|)|sinc(kτ(T − |τ|))|`, whose first null is near
`kτT = 1`, that is `τ = 1/B`: the compressed pulse of [§6.2.1](06-pulse-compression.md#621-the-compressed-pulse), with its
−13.26 dB sidelobes for large `BT`. At zero delay the cut is the simple
pulse's `T sinc(fT)`, as for every pulse of length `T`.

**Example 7.12** (The chirp's closed form and its ridge). The grid of
Example 7.11 against the closed form, and the Doppler peak at `τ = T/4`:

```text
--- Example 7.12: The chirp's closed form and its ridge
linear FM, B = 10 MHz, T = 3.2 us (BT = 32): max error vs (T - |tau|)|sinc((f + k tau)(T - |tau|))| over |f| <= 2 MHz: 1.3e-03 T
  at tau = T/4 = 0.80 us the Doppler peak is at -2.5000 MHz (ridge -k tau = -2.5000 MHz), height 0.7500 T (1 - |tau|/T = 0.75)
```

The residual `1.3×10⁻³T` is sampling again ([§7.2.1](#721-the-simple-pulse)), at only four
samples per `1/B`. The ridge sits at
`−kτ` with height `T − |τ|`, as derived.

#### Range–Doppler Coupling

Now read the ridge the other way. A target with Doppler `f_d` is a
horizontal line `f = f_d` across the surface; the filter's output along
that line peaks where the line crosses the ridge, at

    Δτ = −f_d/k,

with height `T − |f_d|/k = T(1 − |f_d|/B)`. The chirp still compresses a
Doppler-shifted echo (it is **Doppler tolerant**), but at the wrong
delay: a closing target (`f_d > 0`) on an up-chirp appears nearer. [§6.4.1](06-pulse-compression.md#641-rangedoppler-coupling) derived the same shift from the instantaneous
frequency, `kt + f_d = k(t + f_d/k)`; the ridge is that argument drawn on
the whole plane. In range the error is

    ΔR = c f_d/(2k) = v T f₀/B,

after substituting `f_d = 2vf₀/c` and `k = B/T`: the distance the target
travels during the pulse, magnified by `f₀/B`. This is **range–Doppler
coupling**, and the chirping bird of [Chapter 6](06-pulse-compression.md) explains it: the
filter recognizes the song by its pitch at each moment, and a song sung
slightly sharp sounds like the same song started slightly earlier.

A radar can undo the coupling by transmitting an up-chirp and then a
down-chirp. Their ridges have opposite slopes (Example 7.5), so their
shifts are equal and opposite: the mean of the two apparent delays is the
true delay, and half their difference times `k` is the Doppler.

**Example 7.13** (Range–Doppler coupling of a surveillance chirp). An
S-band radar (3 GHz) transmits a 50 μs chirp of 2 MHz (`k = 4×10¹⁰ Hz/s`).
A target closes at 300 m/s. The program correlates the Doppler-shifted
echo with each chirp at 20 MHz and refines the peak with a parabola:

```text
--- Example 7.13: Range-Doppler coupling of a surveillance chirp
S band 3 GHz, B = 2 MHz, T = 50 us (k = 4e+10 Hz/s); target closing at 300 m/s: f_D = 6004.2 Hz
  predicted shift -f_D/k = -0.1501 us = -22.50 m of range; resolution c/(2B) = 74.95 m
  measured: up-chirp peak at -0.1486 us, down-chirp at +0.1486 us; mean +0.0000 us
  closed-form maximum at -0.1486 us: the triangle pulls the peak 1.53 ns toward zero delay (3/(pi^2 B^2 T) = 1.52 ns)
  peak height -0.0260 dB re E (20 log10(1 - f_D/B) = -0.0261 dB)
```

The target appears 22.5 m nearer on the up-chirp and as far beyond on
the down-chirp; the pair's mean is exact. The bias is 30 % of a
resolution cell, worth correcting in a tracker but not enough to lose the
target. The peak loses only 0.026 dB.

The gap between −0.1501 and −0.1486 μs is real. Along the line
`f = f_d` the output is the sinc across the ridge times `T − |τ|`, which
rises toward `τ = 0`, so the product peaks slightly inside the crossing.
Expanding `sinc x ≈ 1 − π²x²/6` gives an offset of `3/(π²B²T) = 1.52 ns`,
a fraction `3/(π²BT)` of the resolution `1/B`; `−f_d/k` is the rule to
remember.

#### Exercises

**Exercise 7.13.** A chirp sweeps 1 MHz in 100 μs. Where does the ridge
put an echo with a 10 kHz Doppler shift, in delay and in range?

<details><summary>Answer</summary>

`k = 10¹⁰ Hz/s`, so `Δτ = −f_d/k = −1 μs`, or 149.9 m nearer for a
closing target. The program's delay cut at 10 kHz peaks at −1.00 μs.

</details>

**Exercise 7.14.** At what Doppler shift has a chirp's peak lost 3 dB?
Compare the prediction with the `BT = 32` chirp.

<details><summary>Answer</summary>

`1 − |f_d|/B = 1/√2` gives `f_d = (1 − 1/√2)B = 0.2929B`, or 2.93 MHz for
`B = 10 MHz`. The program's delay cut there peaks at `0.7021E` against
`0.7071E`; the small shortfall comes from the coarse sampling and from
the offset of the peak inside the ridge found in Example 7.13, which is
largest at small `BT`.

</details>

**Exercise 7.15.** In Example 7.13 the up- and down-chirp peaks are at
`∓0.1486 μs`. Estimate the target's Doppler from the pair. Why is it 1 %
low, and how would you correct it?

<details><summary>Answer</summary>

`f_d = k(τ_down − τ_up)/2 = 4×10¹⁰ × 0.1486×10⁻⁶ ≈ 5945 Hz` against the
true 6004 Hz. Both peaks are pulled toward zero delay by
`3/(π²B²T)`, so the difference is short by twice that, and the estimate
by `k·3/(π²B²T) = 3/(π²BT²) = 60.8 Hz`. Adding it gives 6006 Hz, within
0.04 % (the expansion's next term accounts for the rest).

</details>

## 7.3 Phase Codes and Pulse Trains

A chirp moves its volume onto a ridge. Phase codes and pulse trains move
it elsewhere: into a low pedestal, or into a lattice of separate spikes.

### 7.3.1 Binary Phase Codes and the Barker Family

A phase code flips the phase in steps instead of sweeping the frequency.

#### Chips and Codes

Cut a pulse of length `T` into `N` **chips** of length `t_c = T/N`, and
give chip `n` the phase `φ_n`. A **binary** code uses only `0` and `π`,
that is, multipliers `c_n = ±1`. The module's `phase_coded_pulse(code,
samples_per_chip)` builds such a pulse by holding each element for a
fixed number of samples:

```python
return np.repeat(np.asarray(code, dtype=complex), samples_per_chip)
```

Its bandwidth is about `1/t_c` and its energy is set by the full length
`T`, so the compression ratio is `T/t_c = N`. At chip-spaced lags the zero-Doppler cut is the
code's **aperiodic autocorrelation**

    r_m = Σ_n c_n c*_{n+m},   m = 0, 1, …, N − 1,

times `t_c`. Between chip lags the cut is linear, because each chip
overlaps its neighbours by an amount that changes linearly with the lag.
The peak is `r₀ = N`. The designer wants every other `|r_m|` small.

For a binary code the smallest conceivable sidelobe is 1. The sum `r_m`
has `N − m` terms of `±1`, so `r_m` has the parity of `N − m`; when
`N − m` is odd, `r_m` cannot be 0. A code whose sidelobes all have
`|r_m| ≤ 1` is a **Barker code**. Its peak sidelobe level is
`20 log₁₀(1/N)`, the best any binary code of that length can do.

**Example 7.14** (The Barker 13 code and its autocorrelation). The code,
its autocorrelation by a direct loop, and the zero-Doppler cut of the
sampled pulse (8 samples per 1 μs chip) at one, one and a half and two
chips:

```text
--- Example 7.14: The Barker 13 code and its autocorrelation
code: + + + + + - - + + - + - +
autocorrelation r_m, m = 0 ... 12: 13 0 1 0 1 0 1 0 1 0 1 0 1
zero-Doppler cut re E: 1 chip 0.000000, 1.5 chips 0.038462, 2 chips 0.076923 (1/13 = 0.076923)
Barker 13 (1 us chips, 8 samples/chip): zero-Doppler peak sidelobe -22.28 dB (20 log10(1/13) = -22.28 dB)
```

The odd lags vanish and the even lags are 1, the best the parity rule
allows, and the sampled cut is linear between chip lags. The peak
sidelobe, −22.28 dB, beats the chirp's untapered −13.26 dB, which
[§6.3.2](06-pulse-compression.md#632-the-price-of-a-taper) could lower only with a taper that costs SNR. Near zero
Doppler the surface is a spike one chip wide on a low, flat pedestal.

#### The Barker Family, and Why It Stops at 13

The module's `BARKER_CODES` holds every known binary Barker code: lengths
2, 3, 4, 5, 7, 11 and 13. A useful second figure of merit is Golay's
**merit factor** `F = N²/(2Σ_{m≥1}|r_m|²)`, the ratio of the peak's energy
to the total sidelobe energy; it rewards codes whose sidelobes are not
only low but few.

No binary Barker code longer than 13 is known: for odd lengths none
exists, and even lengths have been excluded by computer far beyond any
length a radar would use. For small `N` a computer can simply try every
code.

**Example 7.15** (The Barker family, and why it stops at 13). The
sidelobes, peak sidelobe and merit factor of each Barker code (merit
factors checked against hand counts of the sidelobes), and an exhaustive
search over every binary code of length 2 to 18, with the first chip
fixed to `+1` since negating a code changes nothing:

```text
--- Example 7.15: The Barker family, and why it stops at 13
    N max |r_m|  PSL (dB)  merit factor
    2         1     -6.02        2.0000
    3         1     -9.54        4.5000
    4         1    -12.04        4.0000
    5         1    -13.98        6.2500
    7         1    -16.90        8.1667
   11         1    -20.83       12.1000
   13         1    -22.28       14.0833
exhaustive search of all binary codes, N = 2 ... 18 (262142 codes):
  smallest possible peak sidelobe is 1 for N = [2, 3, 4, 5, 7, 11, 13]; 2 for every other N
```

The search finds a peak sidelobe of 1 at exactly the Barker lengths and
nowhere else up to 18. Longer binary codes with sidelobes of 2, 3 and
more are used in practice, and polyphase codes do better still (Levanon
and Mozeson 2004). For longer binary codes the best attainable sidelobe grows,
but more slowly than `N`, so the *relative* level `PSL/N` still falls as
the code lengthens; what no longer code reaches is a sidelobe of 1.

#### Exercises

**Exercise 7.16.** Find the peak sidelobe level of the 11-chip Barker
code.

<details><summary>Answer</summary>

`20 log₁₀(1/11) = −20.83 dB`, confirmed by the program from the code's
autocorrelation by `fft_correlate`.

</details>

**Exercise 7.17.** Compute the autocorrelation of Barker 7,
`+ + + − − + −`, by hand. What are its peak sidelobe and merit factor?

<details><summary>Answer</summary>

`r = 7, 0, −1, 0, −1, 0, −1`. The peak sidelobe is
`20 log₁₀(1/7) = −16.90 dB`, and `F = 49/(2·3) = 8.17`. The program's loop
gives the same sequence.

</details>

**Exercise 7.18.** Show that reversing a binary code, negating it, or
multiplying it by the alternating sequence `(−1)ⁿ` leaves every `|r_m|`
unchanged. Why does the exhaustive search fix the first chip?

<details><summary>Answer</summary>

Reversal maps `r_m` to itself (the same products in reverse order).
Negation multiplies each product `c_n c_{n+m}` by `(−1)² = 1`. Alternation
multiplies it by `(−1)^{2n+m} = (−1)^m`, which changes only the sign of
`r_m`. Negation maps any code to one with `c₀ = +1` with the same
sidelobes, so fixing `c₀` halves the search without losing any answer.
The program checks all three on Barker 13.

</details>

### 7.3.2 Doppler Intolerance of Phase Codes

The Barker code's low pedestal is a zero-Doppler achievement.

#### Half a Cycle of Doppler

A Doppler shift `f` adds the phase `2πfT·(n/N)` to chip `n`; at
`f = 1/(2T)` the last chip has turned half a cycle relative to the first.
For a chirp such a ramp only slides the output along the ridge. For a
phase code it scrambles the balanced chip phases on which the sidelobe
cancellation depends.

**Example 7.16** (Barker 13 at half a cycle of Doppler). The delay cut at
`f_d = 1/(2T)`, computed by `ambiguity_delay_cut` and checked against the
matching column of the grid:

```text
--- Example 7.16: Barker 13 at half a cycle of Doppler
at f_d = 1/(2T) = 38.46 kHz: |chi(0, f_d)|/E = 0.6366 (sinc(1/2) = 2/pi = 0.6366, -3.92 dB); highest sidelobe -6.92 dB re E, -2.99 dB re the peak
  the grid column at f_d = 1/(2T) equals the Doppler-shifted correlation to < 1e-12: True
```

The peak drops by 3.92 dB, as the zero-delay cut predicts for any pulse
of this envelope. The sidelobes jump from −22.3 dB to −6.9 dB re `E`,
only 3 dB below the shrunken peak: a weak target 2 chips from a strong
one is swamped. Only 38 kHz of Doppler does this to a 13 μs code.

#### Chirp Against Code

Put the two compression waveforms side by side with the same length and
about the same bandwidth: Barker 13 with 1 μs chips, and a 1 MHz chirp of
13 μs (`BT = 13`).

**Example 7.17** (Chirp against code: Doppler tolerance). For each Doppler
the program finds the largest response over delay, where it occurs, and
the highest sidelobe more than 1 μs from it:

```text
--- Example 7.17: Chirp against code: Doppler tolerance
T = 13 us, B ~ 1 MHz: Barker 13 (1 us chips) vs linear FM (BT = 13), fs = 8 MHz
  f_d T f_d (kHz) | Barker: peak  at (us)     PSL | chirp: peak  at (us)     PSL
   0.00      0.00 |       1.0000    +0.00  -22.28 |      1.0000    +0.00  -14.42
   0.25     19.23 |       0.9003    +0.00  -10.63 |      0.9808    -0.25  -14.08
   0.50     38.46 |       0.6366    +0.00   -2.99 |      0.9615    -0.50  -13.70
   1.00     76.92 |       0.4474    -2.00    0.00 |      0.9231    -1.00  -12.91
  f_d = 1/(2T) is a radial velocity lambda/(4T) of 1922 m/s at 3 GHz and 577 m/s at 10 GHz
```

The chirp degrades gracefully. Its peak falls as `1 − f_d/B` (the
program checks 0.9808, 0.9615 and 0.9231 against `1 − (f_dT)/13`), its
peak moves by `−f_d/k`, and its sidelobes stay near −14 dB. The Barker
code starts better and collapses. At a quarter cycle its sidelobes are
already at −10.6 dB; at one full cycle its zero-delay response is zero
(the first null of the sinc) and its largest outputs are a symmetric
pair of ghosts at ±2 μs, as high as each other, with no mainlobe at all.

| Property | Barker 13 | Linear FM, `BT = 13` |
|---|---|---|
| zero-Doppler sidelobes | −22.3 dB, untapered | −14.4 dB, taper costs SNR |
| effect of Doppler on peak | `E sinc(f_dT)` at the right delay | `E(1 − f_d/B)`, shifted by `−f_d/k` |
| sidelobes at `f_d = 1/(2T)` | −3.0 dB re peak | −13.7 dB re peak |
| where the volume goes | low pedestal over the plane | a diagonal ridge |

Half a cycle across 13 μs is a radial speed `λ/(4T)`: 1922 m/s at S band,
faster than any aircraft, but 577 m/s at X band, within a fighter's
reach, and far less with longer chips (Exercise 7.20). A radar that must
use long codes on fast targets adds a bank of Doppler-shifted filters
(Exercise 7.21) or chooses a chirp.

#### Exercises

**Exercise 7.19.** At what radial velocity does an X-band (10 GHz) radar
with a Barker 13 code of 1 μs chips see `f_d = 1/(2T)`? And an S-band
(3 GHz) radar?

<details><summary>Answer</summary>

`f_d = 2v/λ = 1/(2T)` gives `v = λ/(4T)`: 576.5 m/s at 10 GHz
(`λ = 2.998 cm`) and 1921.7 m/s at 3 GHz.

</details>

**Exercise 7.20.** A designer wants a 130 μs pulse from a Barker
13 code at 10 GHz and uses 10 μs chips. What range resolution does the
code give, and at what radial velocity do its sidelobes rise to within
3 dB of the peak?

<details><summary>Answer</summary>

The resolution is `c t_c/2 = 1499 m`. Half a cycle across 130 μs happens
at `v = λ/(4T) = 57.65 m/s`, the speed of a car on a motorway. A long code
must be either short-chipped (wide band) or Doppler-compensated.

</details>

**Exercise 7.21.** A receiver follows the Barker filter with copies
matched to Doppler shifts `0, ±Δ, ±2Δ, …`. What spacing `Δ` keeps the
zero-delay loss of the best filter at most 3.92 dB, and why is that the
natural choice?

<details><summary>Answer</summary>

A target is at most `Δ/2` from the nearest filter, a loss of
`20 log₁₀ sinc(ΔT/2)`; `Δ = 1/T` gives the worst case `−3.92 dB`, with the
filters at each other's zero-delay nulls. The sidelobes are then no worse
than in Example 7.16.

</details>

### 7.3.3 Pulse Trains: the Bed of Nails

A train of `N` pulses is one long waveform, and its surface holds the
range ambiguities of [Chapter 1](01-radar-equation.md) and the Doppler ambiguities of [Chapter 8](08-doppler-processing.md).

#### The Train's Surface

Let `s(t) = Σ_{n=0}^{N−1} p(t − nT_r)`, `N` copies of a pulse `p` of length
`τ_p` and energy `E_p`, every `T_r` (the pulse repetition interval, PRI;
the PRF is `1/T_r`). The module's `pulse_train(pulse, n_pulses,
pri_samples)` builds it. Insert the sum into the definition: each pair of
pulses `n` and `l` contributes, after substituting `u = t − nT_r`,

    e^{i2πfnT_r} χ_p(τ − (n − l)T_r, f).

Group the pairs by their separation `m = n − l`. If the duty cycle is
below one half (`τ_p < T_r/2`), the shifted single-pulse surfaces
`χ_p(τ − mT_r, f)` for different `m` do not overlap, and near `τ = mT_r`
only the `N − |m|` pairs with that separation contribute. Their phase
factors form a geometric series in `e^{i2πfT_r}`, whose magnitude is a
Dirichlet kernel:

    |χ(τ, f)| = |χ_p(τ − mT_r, f)| · |sin(πf(N − |m|)T_r) / sin(πfT_r)|.

The surface is a lattice of spikes, a **bed of nails**:

- **Along delay** (`f = 0`), the kernel equals `N − |m|`, so there are
  spikes at `τ = mT_r` of height `(N − |m|)E_p = ((N − |m|)/N)E`. These are
  the range ambiguities: an echo from a target `cT_r/2` farther away, the
  unambiguous range of [§1.1.3](01-radar-equation.md#113-unambiguous-range-and-second-time-around-echoes), fits the filter almost as well as the
  right one.
- **Along Doppler** (`τ = 0`), the kernel peaks at `N` whenever `fT_r` is
  an integer, so there are spikes at `f = n/T_r`, weighted by the single
  pulse's zero-delay cut `sinc(nτ_p/T_r)`. These are the Doppler
  ambiguities, the blind speeds of [§8.1.3](08-doppler-processing.md#813-slow-time-aliasing-and-blind-speeds) seen from the filter.
- **Each spike** is narrow: the central one's first Doppler null is at
  `1/(NT_r)`, the Doppler resolution the train buys; side spikes, made of
  fewer pulse pairs, are wider.

It is the strobe-lit wagon wheel: a strobe at the PRF cannot tell a
wheel at rest from one turning one spoke per flash.

**Example 7.18** (The pulse train's bed of nails). Eight 1 μs pulses every
5 μs (PRF 200 kHz) at 8 MHz, with 640 Doppler bins so that multiples of the
PRF fall on the grid (12.5 kHz spacing):

```text
--- Example 7.18: The pulse train's bed of nails
pulse train: 8 pulses of 1 us, PRI 5 us (PRF 200 kHz)
  range ambiguities |chi(m PRI, 0)|/E: m=0: 1.0000, m=1: 0.8750, m=2: 0.7500, m=3: 0.6250
  Doppler ambiguities |chi(0, n PRF)|/E: n=0: 1.0000, n=1: 0.9365, n=2: 0.7599; continuous sinc(n/5): 0.9355, 0.7568
  first Doppler null at 1/(N PRI) = 25 kHz: |chi|/E < 1e-12: True
```

The range spikes follow `(N − m)/N` exactly; the Doppler spikes follow the
sampled pulse's Dirichlet kernel to `10⁻¹²` and the continuous
`sinc(n/5)` to 0.5 %. The grid matters: the default `n_doppler` (1024)
puts bins every 7.8 kHz, which miss 200 kHz.

**Example 7.19** (The train's surface from one pulse). The derived formula
assembles the whole surface from the single pulse's surface and the
Dirichlet kernel, and the program compares it with the module at every
grid point. It also probes the first side spike's wider Doppler null with
`ambiguity_delay_cut`:

```text
--- Example 7.19: The train's surface from one pulse
|chi_train(tau, f)| = |chi_pulse(tau - m T_r, f)| |sin(pi f (N - |m|) T_r) / sin(pi f T_r)|, checked on all 408960 grid points:
  max difference / E < 1e-12: True
  the m = 1 spike's first Doppler null is at 1/((N - 1) T_r) = 28.57 kHz: |chi(T_r, f)|/E < 1e-12: True
```

#### Ambiguities of a Real Radar

The central spike's strip `|τ| ≤ τ_p` holds only `1/N` of the volume
([§7.4.1](#741-four-waveforms-one-volume)). Choosing the PRF chooses where the other nails stand:
a low PRF spreads the range nails far apart and packs the Doppler nails
close together, a high PRF the reverse, and their spacings multiply to
`T_r · (1/T_r) = 1`. This is the PRF dilemma of [Chapters 1](01-radar-equation.md) and [8](08-doppler-processing.md) in its
most compact form.

**Example 7.20** (An airport approach radar's ambiguities). A 2.8 GHz
approach radar with 1 μs pulses at a PRF of 1 kHz, integrating 10 pulses.
The program builds the train at 2 MHz (20,000 samples) and probes it with
`ambiguity_delay_cut`; `unambiguous_range` and `blind_speed` give the
spacings:

```text
--- Example 7.20: An airport approach radar's ambiguities
2.8 GHz, PRF 1 kHz, 1 us pulses, 10 pulses per dwell:
  range spikes every c/(2 PRF) = 149.896 km; the first has height 0.9000 = (N - 1)/N
  Doppler spikes every PRF = 1 kHz = blind speed 53.53 m/s; |chi(0, PRF)|/E = 0.999999
  Doppler spike width 1/(N T_r) = 100 Hz = 5.353 m/s; |chi(0, 100 Hz)|/E < 1e-12: True
```

At a 0.1 % duty cycle the Doppler spikes are as tall as the central one:
an aircraft at 53.5 m/s looks exactly like the stationary ground, the
first blind speed, which staggered PRFs cure ([§8.4.1](08-doppler-processing.md#841-residues-and-the-chinese-remainder-theorem)). The range
nails, 150 km apart, lie beyond an approach radar's coverage. The dwell
resolves velocity to 5.35 m/s, ten thousand times finer than the single
pulse of Example 7.10.

#### Exercises

**Exercise 7.22.** A train of 32 pulses at PRF 1 kHz has 0.2 ms pulses.
Find its first Doppler null, the relative height of the first Doppler
ambiguity, and the spacing of its range ambiguities.

<details><summary>Answer</summary>

The first null is at `1/(NT_r) = 31.25 Hz`. The first Doppler ambiguity,
at 1 kHz, has relative height `sinc(0.2) = 0.9355` (the sampled train in
the program gives 0.9365). The range ambiguities are spaced
`c/(2 PRF) = 149.9 km`.

</details>

**Exercise 7.23.** Where is the first Doppler null of the `m = 1` range
spike of Example 7.18? Why is that spike wider in Doppler than the
central one?

<details><summary>Answer</summary>

At `1/((N − 1)T_r) = 1/(7 × 5 μs) = 28.57 kHz`, against 25 kHz for the
central spike. At delay `T_r` only 7 pulse pairs overlap, so the
coherent sum spans a time `7T_r` instead of `8T_r`; a shorter
observation resolves frequency more coarsely.

</details>

## 7.4 The Volume Theorem as a Design Rule

This sub chapter puts the catalogue side by side and turns the volume
theorem into a design rule.

### 7.4.1 Four Waveforms, One Volume

Every surface in [§7.2](#72-the-simple-pulse-and-the-chirp) and [§7.3](#73-phase-codes-and-pulse-trains) looked different. The theorem says
they all hold the same amount.

#### Every Volume Is E²

**Example 7.21** (Four waveforms, one volume). `ambiguity_volume` on the
surfaces of Examples 7.8, 7.12, 7.14 and 7.18:

```text
--- Example 7.21: Four waveforms, one volume
volume theorem: integral of |chi|^2 over delay and Doppler / E^2
  simple pulse             1.000000000000
  linear FM, BT = 32       1.000000000000
  Barker 13                1.000000000000
  pulse train, 8 pulses    1.000000000000
```

A mound, a ridge, a spike on a pedestal and a bed of nails, each with
volume `E²` to twelve digits.

#### Where Each Waveform Puts Its Volume

The useful question is where the volume is. The **delay strip** `|τ| ≤ δ`, with `δ` the
waveform's delay resolution, holds the volume that competes with the
target in range; by [§7.1.3](#713-the-volume-theorem) its share depends only on the
envelope, and is `1 − (1 − δ/T)²` for a constant-envelope pulse. The
**central cell**, the strip further limited to the first Doppler nulls of
the zero-delay cut, holds the volume that is genuinely "the target".

**Example 7.22** (Where each waveform puts its volume). The two shares for
each catalogue waveform. The strip shares are checked against the
envelope formula (and `1/N` for the train); the cell shares against a
quadrature of the closed form for the pulse and the chirp, and against
the frequency-domain form of `χ` ([§7.1.2](#712-the-peak-and-the-two-cuts)), an independent route to
the same surface, for the code and the train:

```text
--- Example 7.22: Where each waveform puts its volume
  waveform                  cell |tau| <=     |f| <=  delay strip     cell
  simple pulse                          T        1/T       1.0000   0.8013
  linear FM, BT = 32                  1/B        1/T       0.0615   0.0483
  Barker 13                           t_c        1/T       0.1479   0.0631
  pulse train, 8 pulses             tau_p  1/(N T_r)       0.1250   0.0153
```

The simple pulse keeps 80 % of its volume in its central cell, which is
large (`T` by `1/T`). The chirp's cell is 32 times smaller and holds 5 %;
the rest lies on the ridge. The Barker code keeps 6 % and spreads 94 % as
a pedestal. The train keeps 1/8 in its central strip and 1.5 % in its
central nail; the other nails hold the rest.

#### Noise-Like Codes and the Pedestal

A code with random phases is the extreme of spreading. For independent,
uniformly random chip phases, the products `c_n c*_{n−m}` at a nonzero
chip lag `m` are themselves random phasors, so their sum of `N − |m|`
terms has expected squared magnitude `N − |m|`, at every Doppler. Against
`|χ(0, 0)|² = N²` (one sample per chip, unit chips), the mean pedestal is

    E|χ(m, f)|²/E² = (N − |m|)/N² ≈ 1/N   near the origin,

flat in Doppler and sloping gently to zero at `|m| = N`. Summed over
the whole plane, it holds almost all of the volume.

**Example 7.23** (Noise-like codes and the pedestal). 400 seeded random
codes of 64 chips, averaged at zero Doppler and over the whole Doppler
period:

```text
--- Example 7.23: Noise-like codes and the pedestal
400 random-phase codes of N = 64 chips (seeded), one sample per chip; mean |chi|^2/E^2:
   lag m      f = 0      all f  (N - m)/N^2
       1   0.014561   0.015381     0.015381
       2   0.014469   0.015137     0.015137
       4   0.014936   0.014648     0.014648
       8   0.013928   0.013672     0.013672
      16   0.010991   0.011719     0.011719
      32   0.007923   0.007812     0.007812
  pedestal near the origin ~ 1/N = -18.06 dB; Barker 13's sidelobes: -22.28 dB, a random 13-chip code's mean: -11.49 dB
```

The zero-Doppler column scatters by about 5 % (400 draws); the Doppler
average agrees with `(N − m)/N²` to the fourth digit. The pedestal sits
at `1/N`, −18.06 dB for 64 chips, and falls only as `10 log₁₀ N`. Barker
13's sidelobes, 1/169 in power, are twelve times below a random 13-chip
code's average: a Barker code sweeps the pedestal out of the zero-Doppler
strip, and [§7.3.2](#732-doppler-intolerance-of-phase-codes) showed the sand coming back with Doppler.

#### Exercises

**Exercise 7.24.** A designer promises a waveform with `|χ|/E ≤ 0.01`
everywhere outside a central cell of 0.1 μs by 10 kHz. Use the volume
theorem to find a lower bound on its time–bandwidth product `TB`.

<details><summary>Answer</summary>

The cell holds at most `10⁻⁷ s × 10⁴ Hz × E² = 10⁻³E²`. The remaining
`0.999E²` must lie where `|χ|²/E² ≤ 10⁻⁴`, which needs an area of at
least `0.999/10⁻⁴ ≈ 10⁴`. A pulse of length `T` and bandwidth `B` has its
surface in roughly `|τ| < T`, `|f| < B`, an area `4TB`, so `TB ≥ 2500`:
only long, wideband, noise-like waveforms qualify.

</details>

**Exercise 7.25.** What pedestal level does a random-phase code of 1000
chips have near the origin? Why can a random code never have a "clean"
surface?

<details><summary>Answer</summary>

`1/N = −30 dB`. The pedestal is the volume theorem at work: the central
spike holds only about `1/N` of the volume, and a random code spreads the
rest evenly.

</details>

### 7.4.2 No Thumbtack: Uncertainty and Design

Every radar engineer has wished for a **thumbtack**: a single spike,
narrow in delay and Doppler, with nothing anywhere else. The volume
theorem forbids it.

#### Gabor, Heisenberg and Woodward

The Gaussian pulse shows the trade with nothing else in the way. Take
`s(t) = e^{−t²/(4σ²)}`, so that `|s|²` is a Gaussian of standard deviation
`σ`. The lag product is

    s(t) s(t − τ) = e^{−τ²/(8σ²)} e^{−(t − τ/2)²/(2σ²)},

after completing the square, and its Fourier transform is again a
Gaussian. With `E = √(2π) σ`,

    |χ(τ, f)|/E = exp(−τ²/(8σ²) − 2π²σ²f²).

The contours are ellipses. The `−6 dB` ellipse (`|χ| = E/2`) has
semi-axes `√(8 ln 2) σ` in delay and `√(ln 2/(2π²))/σ` in Doppler, so its
area, `π` times their product, is `2 ln 2` for every `σ`. A longer pulse
stretches the ellipse in delay and squeezes it in Doppler by the same
factor. Chirping it (`k ≠ 0`) shears the ellipse by [§7.2.2](#722-the-chirps-sheared-ridge)'s rule:
the zero-Doppler cut narrows by `√(1 + 16π²σ⁴k²)`, but the area does not
change.

This is the time–frequency uncertainty principle of Gabor (1946),
`Δt Δf ≥ 1/(4π)` for the spreads in time and frequency, with equality for
the Gaussian. The quantum mechanics book, §3.4.3, derives it
as the same inequality as Heisenberg's `Δx Δp ≥ ħ/2`, and the python-audio
course, Chapter 9, meets it as the limit of the short-time Fourier
transform. The ambiguity function's version is an exact *equality*, a
fixed volume rather than a bound, but it constrains only the total: the
volume can be split up and scattered, which a single spread cannot.

**Example 7.24** (The Gaussian pulse: an ellipse of fixed area). `σ = 1 μs`
at 32 MHz, plain and chirped at `k = 10¹² Hz/s`, against the closed form
(with `f + kτ` in place of `f` for the chirp):

```text
--- Example 7.24: The Gaussian pulse: an ellipse of fixed area
Gaussian |s|^2 with standard deviation sigma = 1 us, fs = 32 MHz, +-8 sigma; |chi|/E vs exp(-tau^2/(8 sigma^2) - 2 pi^2 sigma^2 (f + k tau)^2):
  k = 0e+00 Hz/s: max error 2.7e-10; volume / E^2 = 1.000000000; area of |chi| >= E/2: 1.384 (2 ln 2 = 1.386); zero-Doppler -6 dB width 4.710 us
  k = 1e+12 Hz/s: max error 2.7e-10; volume / E^2 = 1.000000000; area of |chi| >= E/2: 1.384 (2 ln 2 = 1.386); zero-Doppler -6 dB width 0.374 us
  chirping narrows the zero-Doppler cut by sqrt(1 + 16 pi^2 sigma^4 k^2) = 12.606; Gaussian Delta t Delta f = sigma x 1/(4 pi sigma) = 0.079577
```

The chirp compresses the zero-Doppler width 12.6 times, while the −6 dB
area stays at `2 ln 2` (the grid gives 1.384) and the volume at `E²`. The
ellipse has not shrunk; it has turned.

#### Choosing Where the Ambiguity Goes

A designer chooses where ambiguity lands, so that it falls where no
targets or clutter are expected. The coupling formula `ΔR = vTf₀/B` of [§7.2.2](#722-the-chirps-sheared-ridge) is a quick test of whether a
chirp's ridge is harmless.

**Example 7.25** (Range–Doppler coupling across four radars). The range
shift of the ridge against the range resolution `c/(2B)`. The SAR's
Doppler is the edge of its beam, `±v/D = ±1.5 kHz` for a `D = 5 m` antenna on a
satellite at 7.5 km/s ([§12.3.2](12-fmcw-sar.md#1232-azimuth-compression)):

```text
--- Example 7.25: Range-Doppler coupling across four radars
  radar                     f_D (kHz)  shift (m)  c/(2B) (m)   ratio
  S-band surveillance           6.004    22.5000     74.9481   0.300
  77 GHz automotive FMCW       15.411     0.1155      0.1499   0.771
  X-band SAR, beam edge         1.500     0.0899      1.4990   0.060
  X-band fire control          45.365    68.0000     14.9896   4.536
```

- **S-band surveillance.** The ridge shifts sparse targets by 30 % of
  a cell; a Doppler-tolerant chirp is right, its bias corrected by an
  up–down pair or the tracker.
- **77 GHz automotive.** Three quarters of a range bin; FMCW processing
  ([§12.2.2](12-fmcw-sar.md#1222-coupling-and-migration)) measures Doppler over many chirps and removes it.
- **X-band SAR.** 6 % of a cell, with the Doppler known from the
  geometry, so the image processor corrects it.
- **Fire control.** 4.5 cells: the ridge is dangerous, and such radars
  turn to Doppler-compensated codes or to pulse trains, whose nails the
  PRF places.

The airport radar of Example 7.20 has no ridge at all, only nails whose
Doppler spikes stagger moves. Each radar puts its volume where its scene
is empty.

#### Exercises

**Exercise 7.26.** Show that the Gaussian pulse `s(t) = e^{−t²/(4σ²)}` has
`Δt Δf = 1/(4π)` and that its `−6 dB` ambiguity ellipse has area `2 ln 2`.

<details><summary>Answer</summary>

`|s|²` has standard deviation `Δt = σ`. Its spectrum is proportional to
`e^{−4π²σ²f²}`, so `|S|² ∝ e^{−8π²σ²f²}` has standard deviation
`Δf = 1/(4πσ)` (the program finds 79,577.472 Hz for `σ = 1 μs`), and the
product is `1/(4π)`. Setting the exponent of `|χ|/E` to `−ln 2` gives
semi-axes `a = √(8 ln 2) σ` and `b = √(ln 2/(2π²))/σ`; the area is
`πab = π √(4 ln² 2/π²) = 2 ln 2`.

</details>

**Exercise 7.27.** For each of the four radars of Example 7.25 and the
airport approach radar, say in one sentence where its waveform puts the
ambiguity volume and why that region is empty in its scene.

<details><summary>Hint</summary>

Surveillance: a diagonal ridge, where a 30 % range bias costs little.
Automotive and SAR: a ridge that later processing removes using the
known Doppler. Fire control: off the diagonal, into a pedestal or nails.
Airport: nails 150 km apart in range, beyond coverage, and at multiples
of the PRF in Doppler, moved by stagger.

</details>

## Further reading

- P. M. Woodward, *Probability and Information Theory, with Applications
  to Radar*, Pergamon Press, 1953.
- N. Levanon and E. Mozeson, *Radar Signals*, Wiley, 2004.
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed.,
  McGraw-Hill, 2014.
- M. A. Richards, J. A. Scheer and W. A. Holm (eds.), *Principles of
  Modern Radar: Basic Principles*, SciTech, 2010.
- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill,
  2001.
- D. Gabor, *Theory of communication*, Journal of the Institution of
  Electrical Engineers, 1946.
- R. H. Barker, *Group synchronizing of binary digital systems*, in
  *Communication Theory*, Butterworths, 1953.
