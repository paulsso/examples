# Chapter 4 — Noise and Detection

Every radar ends in a decision. The receiver hands the signal processor a
stream of complex numbers, one per range cell and pulse, and for each the
processor must say *target* or *no target*. A silent receiver would make
this trivial, but no receiver is silent. The electrons in every resistor,
amplifier and mixer jiggle with thermal energy, and their motion is a
random voltage, *noise*, in every sample. An echo from an aircraft at
150 km is a whisper under that hiss. A large sample may be an unlucky
burst of noise, and a small one may be a target that happened to fade.
Detection is therefore a matter of probabilities, and this chapter
computes them.

[Chapter 1](01-radar-equation.md) used two results without proof. The noise in the denominator of
the radar equation was `k T₀ B F`, and a steady target was said to need
about 13.2 dB of signal-to-noise ratio (SNR) for a 90 % chance of
detection at a false-alarm probability of 10⁻⁶. This chapter derives both.
The first half follows the noise from a warm resistor through a receiver
chain to a *noise figure*. The second half turns noise into statistics:
the Rayleigh density of the noise envelope, the Rice density of an echo
plus noise, the proof that a threshold on the envelope is the best test,
and the required SNR, exactly (the Marcum Q function) and approximately
(Albersheim's formula). It ends with the integration of several pulses
and what the probabilities mean for a radar's range.

After the chapter you can compute a receiver's noise floor and the noise
figure of a cascade, set a detection threshold for a given false-alarm
probability, find the SNR a target needs, and say what integrating `N`
pulses buys. Every number is printed and checked by the chapter's program,
`book/examples/ch04.py`, through the course module `radar.py`; the
notebook `notebooks/ch04-noise-detection.ipynb` plots the densities and
detection curves described here in words. The matched filter of [Chapter 5](05-matched-filter.md)
produces the samples tested here, the CFAR detectors of [Chapter 9](09-cfar-clutter.md) replace
the known noise level assumed here with an estimate, and the fluctuating
targets of [Chapter 3](03-radar-cross-section.md) return in [§4.4.3](#443-detection-in-the-radar-budget).

## 4.1 Thermal Noise and the Noise Figure

Before a radar can detect anything it must know how loud its own noise
is. This sub chapter derives the thermal noise power `kTB`, defines the
noise figure and noise temperature of a real receiver, and combines a
receiver's stages with Friis's formula.

### 4.1.1 Thermal Noise

Every conductor at a temperature above absolute zero is a noise source.
The noise it can deliver depends on only two numbers, the temperature and
the bandwidth.

#### Johnson–Nyquist Noise

In 1928 J. B. Johnson measured a fluctuating voltage across every
resistor he tried, proportional to the temperature and the resistance and
independent of the material. In the same issue of *Physical Review*,
H. Nyquist explained it with a thought experiment that shows why the
answer cannot depend on the details.

Connect two equal resistors `R` at temperature `T` by a lossless
transmission line of length `ℓ` and characteristic impedance `R`. Each
resistor absorbs all the power the other sends, and in equilibrium each
sends as much as it receives. Now short both ends at once. The energy on
the line is trapped in its standing-wave modes, at frequencies
`f_n = n v/(2ℓ)` with `v` the wave speed, so a band `B` holds `2ℓB/v`
modes. Each mode is a harmonic oscillator, which by equipartition holds a
mean energy `kT` (`k = 1.380649 × 10⁻²³ J/K` is Boltzmann's constant). The
trapped energy, `2ℓBkT/v`, was travelling half each way, each half put on
the line by one resistor in the crossing time `ℓ/v`. Each resistor
therefore delivers into a matched load the power

    P = (ℓBkT/v)/(ℓ/v) = kTB.

This is the *available noise power* of a resistor. It does not depend on
`R`, the material or the frequency; noise with the same power per hertz
at all frequencies is called *white*, like white light. The open-circuit
mean-square voltage is `⟨v²⟩ = 4kTRB` (Exercise 4.3).

The argument is the cavity-mode argument of blackbody radiation in one
dimension (the quantum mechanics book, §1.1.1). That book also shows
where it stops working: a mode of frequency `f` holds not `kT` but
`hf/(e^{hf/kT} − 1)` (its §1.1.2). Thermal noise is the low-frequency
tail of Planck's law, and at radar frequencies `hf ≪ kT`.

The reference temperature is `T₀ = 290 K`, close to room temperature and
the IEEE standard. At `T₀` the noise power per hertz is

    k T₀ = 4.00388 × 10⁻²¹ W/Hz = −203.98 dBW/Hz = −173.98 dBm/Hz.

Here `dBW` and `dBm` are decibels relative to 1 W and 1 mW, and every
decibel is `10 log₁₀` of a power ratio.

**Example 4.1** (kT₀ and the quantum correction). The program computes
`kT₀` from the module's constants `K_B` and `T0`, checks it against the
exact SI value of `k`, and evaluates the Planck factor `x/(eˣ − 1)`,
`x = hf/(kT₀)`, against its series `1 − x/2 + x²/12`:

```text
--- Example 4.1: kT0 and the quantum correction
k = 1.380649e-23 J/K, T0 = 290 K
kT0 = 4.00388e-21 W/Hz = -203.98 dBW/Hz = -173.98 dBm/Hz
Planck factor x/(e^x - 1), x = hf/(kT0):
  S band     f =    3 GHz   x = 0.00050   factor 0.99975 (-0.0011 dB)
  X band     f =   10 GHz   x = 0.00165   factor 0.99917 (-0.0036 dB)
  automotive f =   77 GHz   x = 0.01274   factor 0.99364 (-0.0277 dB)
```

Even at 77 GHz the quantum correction is 0.03 dB, far below any other
uncertainty in a radar budget. The number −173.98 dBm/Hz is worth
memorizing: it is the floor under every receiver on Earth.

#### The Noise Floor in a Bandwidth

A receiver's filters pass a band of width `B`, its *noise bandwidth*,
and it collects `kT₀B` from a source at `T₀`. In decibels the product
becomes a sum,

    N (dBm) = −173.98 + 10 log₁₀(B/1 Hz) + F (dB),

where the noise figure `F` is the receiver's own contribution
([§4.1.2](#412-noise-figure-and-noise-temperature)). This `kT₀BF` is the
noise term of the radar equation ([§1.3.2](01-radar-equation.md#132-noise-and-the-signal-to-noise-ratio)), and the module's
`thermal_noise_power(bandwidth, noise_figure_db)` returns it in watts.
Bandwidth is the receiver's window: a wider window lets in more noise, as
a wider funnel catches more rain. A pulse of duration `τ` needs about
`B ≈ 1/τ`, and [Chapter 5](05-matched-filter.md) shows that the matched filter has exactly the
right bandwidth for its pulse.

**Example 4.2** (Noise floors of four radars). The S-band surveillance
radar of [Chapter 1](01-radar-equation.md) has a 1 μs pulse and a 1 MHz receiver; an airport
approach radar a 0.5 μs pulse; an X-band SAR satellite a 150 MHz chirp
for 1 m resolution. A 77 GHz automotive FMCW sensor sees only the 20 kHz
width of one Fourier bin of a 50 μs chirp ([Chapter 12](12-fmcw-sar.md)), with a noisier
receiver. With the noise figures assumed in the table, the program sums
the decibels and checks them against `thermal_noise_power`:

```text
--- Example 4.2: Noise floors of four radars
radar                 B         F (dB)   kT0BF (dBm)   kT0BF (W)
S-band surveillance   1 MHz       3.0     -110.98     7.989e-15
airport approach      2 MHz       2.0     -108.96     1.269e-14
X-band SAR            150 MHz     3.5      -88.71     1.345e-12
77 GHz automotive     20 kHz     12.0     -118.96     1.269e-15
kT0B in 1 MHz across 50 ohm: rms voltage 0.4474 uV
```

The SAR's floor is 30 dB above the automotive sensor's: 38.75 dB more
bandwidth, less 8.5 dB of noise figure. These are tiny powers: the S-band
radar's floor is 8 femtowatts, and the bare `kT₀B` of a 1 MHz band is
less than half a microvolt rms across 50 Ω. That is why every tenth of a
decibel of receiver noise is fought over.

#### Exercises

**Exercise 4.1.** What is the noise power, in dBm, of a receiver with a
1 MHz bandwidth and a 3 dB noise figure? Where did this number appear in
[Chapter 1](01-radar-equation.md)?

<details><summary>Answer</summary>

`−173.98 + 60 + 3 = −110.98 dBm`, the first row of Example 4.2. [Chapter 1](01-radar-equation.md)'s
dB budget ([§1.3.3](01-radar-equation.md#133-the-link-budget-in-decibels)) splits it into the lines `−kT` (+203.98 dB, from dBW/Hz), `−B`
and `−F`.

</details>

**Exercise 4.2.** At what frequency does the Planck factor `x/(eˣ − 1)`
reduce the thermal noise at `T₀` by 1 %? Use the series of Example 4.1
first, then solve exactly.

<details><summary>Answer</summary>

The series gives `1 − x/2 = 0.99`, so `x = 0.02` and
`f = 0.02 kT₀/h ≈ 121 GHz`. Solving `x/(eˣ − 1) = 0.99` exactly gives
121.3 GHz. The radars of this book stay below this, so the white `kTB`
law holds throughout.

</details>

**Exercise 4.3.** A 50 Ω resistor at `T₀` is modelled as a noise voltage
source `v` in series with a noiseless 50 Ω. Show that if the available
power is `kTB`, the open-circuit mean-square voltage is `4kTRB`, and
compute the rms voltage for `B = 1 MHz`. Why is it twice the voltage of
Example 4.2?

<details><summary>Answer</summary>

Into a matched load `R` the source drives a current `v/(2R)`, and the
load's power is `⟨v²⟩/(4R)`. Setting this equal to `kTB` gives
`⟨v²⟩ = 4kTRB`, an rms voltage of 0.8949 μV for 50 Ω and 1 MHz. The
matched load sees half of it, 0.4474 μV, which is the voltage of `kTB`
across 50 Ω in Example 4.2.

</details>

### 4.1.2 Noise Figure and Noise Temperature

A real receiver adds noise of its own. Two equivalent numbers measure how
much: the noise figure, a ratio, and the effective noise temperature, a
temperature.

#### Defining the Noise Figure

An amplifier of power gain `G` multiplies signal and noise alike, so a
perfect one would leave the SNR unchanged. A real one adds noise from its
own transistors and resistors. The *noise factor* `F` measures the damage
(IEEE definition):

    F = (S_in/N_in)/(S_out/N_out),   with the input noise N_in = kT₀B.

In decibels, `10 log₁₀ F` is the *noise figure*; like the course, this
book calls both `F` and quotes it in dB. The input noise is fixed at
`kT₀B` because the degradation depends on it: a fixed added noise hurts a
quiet input more than a noisy one.

Equivalently, move all the internal noise to the input, as a source of
power `kT_eB` in front of a noiseless amplifier. This defines the
*effective input noise temperature* `T_e`. Then `N_out = G k(T₀ + T_e)B`,
`S_out = G S_in`, and

    F = (S_in/kT₀B) · N_out/(G S_in) = (T₀ + T_e)/T₀ = 1 + T_e/T₀,
    T_e = T₀(F − 1).

A noiseless device has `F = 1` (0 dB) and `T_e = 0`; at 3 dB, `F ≈ 2` and
the amplifier doubles the noise of a `T₀` source. The module's
`noise_temperature` converts a noise figure in dB to `T_e` in kelvin. The
two numbers are two pictures of one fact: the noise figure is the SNR a
device costs when it listens to a room-temperature world, and the noise
temperature is how hot a resistor at its input would have to be to make
the same noise.

**Example 4.3** (Noise figure and noise temperature). The program
tabulates `T_e = T₀(F − 1)` for four noise figures and shows that, with
the input noise at `T₀`, the SNR loses exactly the noise figure in dB:

```text
--- Example 4.3: Noise figure and noise temperature
F (dB)   F (linear)   T_e = T0(F - 1) (K)
  0.5      1.1220         35.4
  1.5      1.4125        119.6
  3.0      1.9953        288.6
  8.0      6.3096       1539.8
input SNR 20.0 dB with source noise at T0, F = 3.0 dB: output SNR 17.00 dB
```

A good low-noise amplifier at 1.5 dB adds 119.6 K, less than half of
`T₀`; a mixer at 8 dB adds 1539.8 K, more than five times `T₀`. Between
0.5 and 1.5 dB the temperature more than triples, so temperature is the
more sensitive measure for quiet devices.

#### Antenna Temperature and System Temperature

A radar's input noise comes from its antenna, which sees whatever it
points at: ground near 290 K, or clear sky, mostly cold space, a few tens
of kelvin at microwave frequencies. The *antenna temperature* `T_a` is the
temperature of a resistor delivering the same noise. Referred to the
antenna terminals, the noise is `k(T_a + T_e)B = kT_sB`, with the *system
noise temperature* `T_s = T_a + T_e`. Since `T₀F = T₀ + T_e`, the radar
equation's `kT₀BF` assumes a warm antenna, `T_a = T₀`: right for a radar
looking at the horizon, conservative for one looking up.

**Example 4.4** (A receiver looking at cold sky). A receiver with a 1.5 dB
noise figure (`T_e` = 119.6 K) is connected to an antenna at `T₀` and to
one looking at sky at 50 K:

```text
--- Example 4.4: A receiver looking at cold sky
antenna at T0   : T_sys = T_a + T_e =  409.6 K   kT_sys =  -172.48 dBm/Hz
antenna at 50 K : T_sys = T_a + T_e =  169.6 K   kT_sys =  -176.30 dBm/Hz
noise floor lower by 3.83 dB than the kT0F of the radar equation
```

The cold sky is worth 3.83 dB, as much as 2.4 times the transmitter power.
For a space-surveillance radar the `kT₀BF` budget is pessimistic by this
margin; for the airport approach radar, whose beam grazes the ground,
`T₀` is the honest choice.

#### Exercises

**Exercise 4.4.** What is the effective noise temperature of an
amplifier with a 2 dB noise figure? What noise figure corresponds to
`T_e = 50 K`?

<details><summary>Answer</summary>

`T_e = 290(10^{0.2} − 1) = 169.6 K`. For 50 K,
`F = 1 + 50/290 = 1.172`, which is 0.691 dB.

</details>

**Exercise 4.5.** Derive `F = 1 + T_e/T₀` directly from the definition
`F = (S_in/N_in)/(S_out/N_out)`, and explain why `F` would come out
differently if the input noise were at 50 K rather than `T₀`.

<details><summary>Answer</summary>

`S_out = G S_in` and `N_out = Gk(T_in + T_e)B`, so the SNR ratio is
`(T_in + T_e)/T_in = 1 + T_e/T_in`. Only with `T_in = T₀` is this the
noise figure. With a 50 K input the same amplifier degrades the SNR by
`1 + T_e/50`, much more. `T_e` is the property of the device; `F` is
defined at the reference temperature so that devices can be compared.

</details>

**Exercise 4.6.** The receiver of Example 4.4 looks at 50 K sky through a
1 MHz filter. What is its noise power in dBm, and what would the radar
equation's `kT₀BF` give?

<details><summary>Answer</summary>

`k · 169.6 K · 10⁶ Hz` is −116.30 dBm, while `kT₀BF` gives
`−173.98 + 60 + 1.5 = −112.48 dBm`. The difference is the 3.83 dB of
Example 4.4.

</details>

### 4.1.3 Cascades and Friis's Formula

A radar receiver is a chain: a low-noise amplifier (LNA), a mixer that
shifts the echo to an intermediate frequency (IF), IF amplifiers and
filters, and an analog-to-digital converter. Each stage adds noise.

#### Referring Noise to the Input

Take stages with gains `G₁, G₂, G₃` and effective temperatures
`T₁, T₂, T₃`. The source noise `kT₀B` and the first stage's `kT₁B` pass
through all three gains; the second stage's `kT₂B` only through `G₂G₃`;
the third's only through `G₃`. At the output,

    N_out = kB [ (T₀ + T₁) G₁G₂G₃ + T₂ G₂G₃ + T₃ G₃ ].

Dividing by the total gain refers this to the input, as `kB(T₀ + T_e)`
with a single equivalent temperature

    T_e = T₁ + T₂/G₁ + T₃/(G₁G₂) + … .

Each stage's noise counts at the input divided by the gain *before* it.
Substituting `T_i = T₀(F_i − 1)` and `F = 1 + T_e/T₀` gives Friis's
formula (Friis 1944):

    F = F₁ + (F₂ − 1)/G₁ + (F₃ − 1)/(G₁G₂) + … .

The gains are *available* power gains (into a matched load); a mixer's is
below one, and its *conversion loss* is quoted as a positive number of dB.
Picture a relay of messengers down a noisy corridor. The chatter at the
first one matters in full. If she shouts the message on, the chatter near
the second barely matters; if she mumbles, every later bit of chatter
matters more. The module computes the gain before each stage with a
cumulative product:

```python
def friis_noise_figure(noise_figures_db, gains_db):
    f = from_db10(noise_figures_db)
    g = from_db10(gains_db)
    g_before = np.concatenate([[1.0], np.cumprod(g)[:-1]])
    return float(db10(f[0] + np.sum((f[1:] - 1.0) / g_before[1:])))
```

**Example 4.5** (Friis's formula, stage by stage). The course's receiver
has an LNA (1.5 dB noise figure, 20 dB gain), a mixer (8 dB noise
figure, 8 dB conversion loss) and an IF amplifier (6 dB, 30 dB). The
program computes each stage's noise temperature, divides it by the gain
before the stage, adds, and compares with `friis_noise_figure`:

```text
--- Example 4.5: Friis's formula, stage by stage
stage     F (dB)  G (dB)   T_i (K)    gain before   T_i/(gain before) (K)
LNA         1.5    20.0     119.6        1.000        119.64
mixer       8.0    -8.0    1539.8      100.000         15.40
IF amp      6.0    30.0     864.5       15.849         54.55
sum T_e = 189.6 K;  F = 1 + T_e/T0 = 2.185 dB;  friis_noise_figure: 2.185 dB
```

The cascade has 2.185 dB (`T_e` = 189.6 K), only 0.685 dB worse than the
LNA alone. The mixer's 1539.8 K shrinks to 15.4 K behind the LNA's factor
of 100. The IF amplifier sits behind only 12 dB (a factor 15.8), so its
864.5 K still contributes 54.5 K, more than the mixer; more LNA gain would
help (Exercise 4.9).

#### Why the Low-Noise Amplifier Comes First

Friis's formula is not symmetric in the stages.

**Example 4.6** (Order matters: the mixer first). The program swaps the
first two stages, and also puts a 1 dB lossy cable in front of the LNA,
as when the receiver sits at the foot of an antenna mast:

```text
--- Example 4.6: Order matters: the mixer first
LNA, mixer, IF amp               F =  2.185 dB   T_e =   189.6 K
mixer, LNA, IF amp               F =  9.591 dB   T_e =  2349.2 K
1 dB cable, LNA, mixer, IF amp   F =  3.185 dB   T_e =   313.8 K
```

With the mixer first the cascade has 9.591 dB, worse than the mixer's own
8 dB, because the mixer's loss makes the later stages' noise count
`1/G₁ = 6.3` times *more* at the input. Moving one component costs 7.4 dB,
by the `R⁴` law of [Chapter 1](01-radar-equation.md) a factor `10^{7.4/40} = 1.53` in range. A
matched lossy component at `T₀` has noise figure equal to its loss
(Exercise 4.8), so first in line its loss adds straight onto `F` in dB:
the 1 dB cable turns 2.185 dB into 3.185 dB. This is why the LNA sits as
close to the antenna as possible; in phased arrays ([Chapter 10](10-phased-arrays.md)), behind
every element. In short:

| Placement | Effect on the cascade |
|---|---|
| high-gain, low-noise stage first | later stages divided by its gain; `F ≈ F₁` |
| lossy stage first (cable, mixer, filter) | its loss adds to `F` in dB, and later stages count more |
| a stage after a large total gain | almost irrelevant to `F` |

#### A Monte Carlo Receiver

A simulation shows that Friis's formula describes what the stages do to a
signal. `simulate_receiver_cascade` sends complex noise of unit power
(standing for `kT₀B`) through the stages; each adds independent noise of
power `F_i − 1` and multiplies the power by `G_i`:

```python
x = complex_noise(n_samples, 1.0, rng)
for nf, g in zip(np.atleast_1d(noise_figures_db), np.atleast_1d(gains_db)):
    x = (x + complex_noise(n_samples, float(from_db10(nf)) - 1.0, rng)) * np.sqrt(from_db10(g))
return float(np.mean(np.abs(x) ** 2) / from_db10(np.sum(gains_db)))
```

A power gain `G` is a voltage gain `√G`. The output power over the total
gain is `F`, estimated from `n` independent exponential powers
([§4.2.1](#421-complex-noise-and-the-rayleigh-envelope)) with relative
standard error `1/√n`.

**Example 4.7** (A Monte Carlo receiver). With 400,000 seeded samples, the
simulation must lie within three standard errors, 0.47 %, of Friis:

```text
--- Example 4.7: A Monte Carlo receiver
each stage adds noise kT0B(F_i - 1), then multiplies by G_i; 400000 complex samples
LNA, mixer, IF amp   Friis 2.185 dB   simulated 2.186 dB   (3 s.e. = 0.47 %)
mixer, LNA, IF amp   Friis 9.591 dB   simulated 9.596 dB   (3 s.e. = 0.47 %)
```

Both orders agree. Every Monte Carlo check in this book has this shape: a
closed form, a seeded simulation, and a band of three standard errors,
which fails by chance 3 times in 1000, so a failure signals a bug. The
naive standard error is honest here because the samples are independent
(the computational-physics book, §10.4.1, treats correlated samples).

#### Exercises

**Exercise 4.7.** What is the effective noise temperature of the
cascade with the LNA first? Compute it in two ways.

<details><summary>Answer</summary>

`T₀(F − 1)` with `F = 10^{0.2185}` gives 189.6 K, and
`T₁ + T₂/G₁ + T₃/(G₁G₂) = 119.6 + 15.4 + 54.5 = 189.6 K`. The two agree
because Friis's formula is the temperature sum rewritten.

</details>

**Exercise 4.8.** A matched attenuator of loss `L` (gain `1/L`) is at
the physical temperature `T₀`. Show that its noise figure is `L`. Hint:
connect a source at `T₀` and use thermal equilibrium.

<details><summary>Answer</summary>

Source and attenuator are a network of resistors at `T₀`, so the output
must be a matched source at `T₀`, delivering `kT₀B`. Referring the
attenuator's own noise to its input, the output is also
`(1/L) k(T₀ + T_e)B`. Equating gives `T_e = (L − 1)T₀`, so
`F = 1 + T_e/T₀ = L`. A 1 dB cable has a 1 dB noise figure, as Example 4.6
assumed.

</details>

**Exercise 4.9.** How much LNA gain does the cascade of Example 4.5 need
for its noise figure to be within 0.1 dB of the LNA's own 1.5 dB? Use
`friis_noise_figure` with a root finder.

<details><summary>Answer</summary>

Solving `friis_noise_figure([1.5, 8, 6], [G, −8, 30]) = 1.6` gives
`G = 28.65 dB`. The IF amplifier dominates the remainder, so a little
more LNA gain buys a lot; the price is a stronger signal at the mixer,
which may then saturate on large echoes.

</details>

## 4.2 The Statistics of the Envelope

Knowing the noise power is not enough to decide. Deciding needs the full
probability distribution of a sample, with and without a target, and this
sub chapter derives both.

### 4.2.1 Complex Noise and the Rayleigh Envelope

A coherent radar measures amplitude and phase, so its samples, and its
noise, are complex.

#### Complex Baseband

The signal at the antenna oscillates near the carrier frequency `f_c`,
but its information is in its slowly varying amplitude and phase. Write
the real bandpass signal as

    x(t) = √2 Re{ z(t) e^{i2πf_c t} } = √2 [I(t) cos(2πf_c t) − Q(t) sin(2πf_c t)],

with the *complex envelope* `z = I + iQ`, recovered by mixing `x(t)` with
`√2 cos(2πf_c t)` and `−√2 sin(2πf_c t)` and low-pass filtering: the
*in-phase* and *quadrature* channels. The sign convention, that of
`radar.py`, is the carrier `e^{+i2πf_c t}`: an echo from range `R` has
phase `−4πR/λ`, so a closing target's phase increases with time and its
Doppler shift `f_D = 2v_r/λ` is positive. Detection depends only on
`|z|`, so the sign matters only from [Chapter 6](06-pulse-compression.md) on.

White Gaussian noise in the band gives `I` and `Q` independent, zero-mean
Gaussians of equal variance `σ²`. The complex noise `n = n_I + i n_Q` is
*circular*: multiplying it by `e^{iθ}` leaves its distribution unchanged,
because noise has no preferred phase. Its power is

    E|n|² = E n_I² + E n_Q² = 2σ².

**In this chapter `σ²` is the variance of each quadrature**, as in the
module's detection functions: the noise power is `2σ²` and thresholds
such as 5.257σ are in units of the per-quadrature `σ`. [Chapter 5](05-matched-filter.md#511-signal-noise-and-a-linear-filter)
and [Chapter 9](09-cfar-clutter.md), like many texts, write `σ²` for the *total* power of a complex sample,
twice ours. The module's `complex_noise(shape, power, rng)` also takes
the total power, so our `σ² = 1` is `power=2`.

**Example 4.8** (Complex Gaussian noise). The program draws 200,000
seeded samples with `σ² = 1` and measures the quadrature variances, their
correlation, the power, and `E[n²] = E n_I² − E n_Q² + 2iE[n_I n_Q]`,
which is zero for circular noise:

```text
--- Example 4.8: Complex Gaussian noise
200000 samples, sigma^2 = 1 per quadrature
var(I) = 1.0011  var(Q) = 0.9978  E[IQ] = +0.0035  E|n|^2 = 1.9990  |E[n^2]| = 0.0077
```

Every number is within three standard errors of its expected value. A
receiver with an amplitude or phase imbalance between its I and Q
channels would fail the last test; this is how such imbalance is found.

#### The Rayleigh Density

The detector looks at the *envelope* `r = |n|`, the length of the noise
phasor. The joint density of the quadratures is

    p(n_I, n_Q) = (1/(2πσ²)) e^{−(n_I² + n_Q²)/(2σ²)}.

In polar coordinates, `n_I = r cos θ`, `n_Q = r sin θ`, the area element is
`dn_I dn_Q = r dr dθ` and the exponent is `−r²/(2σ²)`. Nothing depends on
`θ`: the phase is uniform. Integrating `θ` from 0 to 2π leaves the
*Rayleigh density*

    p₀(r) = (r/σ²) e^{−r²/(2σ²)},   r ≥ 0.

The factor `r`, the circumference of a ring, pulls the density to zero at
`r = 0` although the joint density is largest there: there are many ways
to be at distance `r` from the origin and only one way to be at it. The
mode is `r = σ`, and the probability that the envelope exceeds `T` is

    P(r > T) = ∫_T^∞ p₀ dr = e^{−T²/(2σ²)},

a formula that will set every threshold in this chapter. The median
solves `e^{−r²/(2σ²)} = 1/2`, so it is `σ√(2 ln 2)`. The mean is
`σ√(π/2)` (Exercise 4.10) and `E r² = 2σ²`, the noise power.

**Example 4.9** (Moments of the Rayleigh envelope). The program
integrates `rician_pdf(r, 0)`, the Rayleigh density, and measures the
moments on the samples of Example 4.8:

```text
--- Example 4.9: Moments of the Rayleigh envelope
                 closed form   quadrature   simulated
integral of p0    1             1.000000
mean  E r         1.253314      1.253314     1.2531
median            1.177410                   1.1767
rms   sqrt(E r^2) 1.414214                   1.4139
```

Mode, median and mean (1, 1.18 and 1.25 `σ`) are close together. What
matters for detection is the tail, which falls as `e^{−r²/2σ²}`, like a
Gaussian. Its speed will explain why rare false alarms are cheap
([§4.3.3](#433-the-required-snr)).

#### Noise Power Is Exponential

The square-law detector looks at `|n|²`. Since
`P(|n|² > x) = P(r > √x) = e^{−x/(2σ²)}`, the power is *exponential* with
mean `2σ²`; `|n|²/σ²`, a sum of two squared standard Gaussians, is
chi-square with 2 degrees of freedom. It is the same exponential as a
classical oscillator's energy in the quantum mechanics book, Example 1.2,
for the same reason: a noise sample and a thermal mode are both two
squared Gaussian coordinates.

**Example 4.10** (Noise power is exponential). The program draws two
million complex noise samples and counts how often the power exceeds its
mean by 0, 5 and 10 dB:

```text
--- Example 4.10: Noise power is exponential
2000000 samples
level above mean noise power   P(|n|^2 > level) simulated   e^(-level)
    0.0 dB ( 1.0000)            3.674e-01                3.679e-01
    5.0 dB ( 3.1623)            4.229e-02                4.233e-02
   10.0 dB (10.0000)            4.800e-05                4.540e-05
P(r > 4 x median) = 2^(-16) = 1.526e-05
```

Over a third of noise samples exceed the mean power; 4 % exceed it by
5 dB; and one in 22,000 exceeds it by 10 dB. A threshold at 10 dB would
therefore still let tens of noise samples per second through a radar
that tests a million cells per second. The last line is a rule from audio
processing. The python-audio course, Chapter 9, gates the bins of a
short-time Fourier transform at 4 times their median magnitude, and since
noise bins are Rayleigh, `P(r > c · median) = e^{−c² ln 2} = 2^{−c²}`,
which for `c = 4` passes one noise bin in 65,536. That gate is a
detector of exactly the kind this chapter builds, at audio rates.

#### Exercises

**Exercise 4.10.** Show that the mean of the Rayleigh density is
`σ√(π/2)`.

<details><summary>Answer</summary>

`E r = ∫₀^∞ (r²/σ²) e^{−r²/(2σ²)} dr`. The integrand is even, so this is
half of `(1/σ²)∫_{−∞}^{∞} r² e^{−r²/(2σ²)} dr = (1/σ²) σ² √(2π) σ`,
the second moment of an unnormalized Gaussian. Half of `√(2π) σ` is
`σ√(π/2) = 1.2533σ`.

</details>

**Exercise 4.11.** Derive the python-audio gate's false-alarm probability
`2^{−c²}` for a threshold at `c` times the Rayleigh median.

<details><summary>Answer</summary>

The median is `σ√(2 ln 2)`. Then
`P(r > cσ√(2 ln 2)) = e^{−c² · 2 ln 2/2} = e^{−c² ln 2} = 2^{−c²}`, which is
`1.53 × 10⁻⁵` for `c = 4`.

</details>

**Exercise 4.12.** What fraction of noise samples exceeds the mean noise
power by 10 dB? By 20 dB?

<details><summary>Answer</summary>

`e^{−10} = 4.540 × 10⁻⁵` and `e^{−100} ≈ 3.7 × 10⁻⁴⁴`. In power, the
tail of the exponential is short, which is what makes thresholds work.

</details>

**Exercise 4.13.** Compute the ratio of the median to the mean of the
Rayleigh density. The python-audio course quotes 0.9394. Why would an
estimator of the noise level built on the median be preferred when some
cells contain targets?

<details><summary>Answer</summary>

`√(2 ln 2)/√(π/2) = 0.9394`. The median is unaffected by a minority of
large values, so a few target cells do not raise it, while they pull
the mean up. [Chapter 9](09-cfar-clutter.md) builds on this idea with order-statistic CFAR.

</details>

### 4.2.2 Signal Plus Noise: the Rice Density

Now add an echo: over one sample, a fixed phasor of amplitude `A` and
phase `φ`.

#### Adding a Steady Phasor

The sample is `z = Ae^{iφ} + n`. The phase `−4πR/λ` changes completely
with a few centimetres of range, so it is unknown and uniform. Because
the noise is circular, we may rotate the picture so that the echo lies on
the real axis; then the joint density is a Gaussian centred at `(A, 0)`,

    p(z_I, z_Q) = (1/(2πσ²)) e^{−[(z_I − A)² + z_Q²]/(2σ²)}.

In polar coordinates the exponent is `−(r² − 2Ar cos θ + A²)/(2σ²)`, and
integrating around the circle needs

    (1/2π) ∫₀^{2π} e^{x cos θ} dθ = I₀(x),

which defines the *modified Bessel function of the first kind and order
zero*. It equals 1 at `x = 0` and grows like `eˣ/√(2πx)` for large `x`.
The result is the *Rice density* (Rice 1945):

    p₁(r) = (r/σ²) e^{−(r² + A²)/(2σ²)} I₀(rA/σ²).

The single-sample SNR is the signal power `A²` over the noise power `2σ²`:

    SNR = A²/(2σ²).

This is the SNR of this chapter: *per pulse*, of one complex sample at
the matched filter's output in the target's range cell. For a steady
target peak and average SNR coincide; for the fluctuating targets of
[Chapter 3](03-radar-cross-section.md), SNR means the *mean*. [Chapter 5](05-matched-filter.md) shows that the matched
filter's output SNR is the radar equation's SNR, so [Chapter 1](01-radar-equation.md)'s budget
plugs in directly. The module's `rician_pdf` computes `p₁` with a
numerical twist:

```python
z = r * amplitude / sigma**2
return r / sigma**2 * np.exp(-((r - amplitude) ** 2) / (2.0 * sigma**2)) * special.i0e(z)
```

For a strong echo `I₀(rA/σ²)` overflows a double (SciPy's `i0` returns
infinity above an argument of about 710) while the exponential
underflows, though their product is ordinary. The scaled Bessel function
`i0e(x) = e^{−x}I₀(x)` moves `e^{rA/σ²}` into the exponent, turning
`r² + A²` into `(r − A)²`, and every factor stays of order one (the range
of doubles is in the computational-physics book, §1.1.1).

**Example 4.11** (The Rice density against a histogram). With `A = 3σ`
(SNR 6.53 dB) the program bins 200,000 samples of `|A + n|` and compares
each bin with the integral of `p₁` over it:

```text
--- Example 4.11: The Rice density against a histogram
A = 3 sigma, 200000 samples
bin          simulated   integral of p1
[0, 1)       0.01095     0.01083
[1, 2)       0.10386     0.10245
[2, 3)       0.31963     0.31924
[3, 4)       0.36900     0.37097
[4, 5)       0.16680     0.16583
[5, 6)       0.02789     0.02871
[6, 7)       0.00180     0.00192
[7, 8)       0.00007     0.00005
integral of p1 = 1.000000;  E r^2 = 11.0000 = A^2 + 2 sigma^2 = 11;  simulated 10.9730
```

Every bin agrees within four standard errors, and the mean power is
signal plus noise power (Exercise 4.15). The density peaks near `r = A`,
but about 1 % of samples fall below `σ`, where the noise nearly cancels
the echo.

#### From Rayleigh to Gaussian

The Rice density interpolates between two familiar shapes. At `A = 0`,
`I₀(0) = 1` and `p₁` is the Rayleigh density. For a strong signal,
`I₀(x) ≈ eˣ/√(2πx)` turns it into

    p₁(r) ≈ √(r/A) · (1/√(2πσ²)) e^{−(r − A)²/(2σ²)},

a Gaussian of mean `A` and variance `σ²`, tilted by the slowly varying
factor `√(r/A)`. The length of a big phasor plus a small noise phasor
changes mainly through the noise component *along* it, a Gaussian of
variance `σ²`; the component across it only rotates the sum.

**Example 4.12** (From Rice to Gaussian at high SNR). At `A = 6σ`
(SNR 12.55 dB) the program computes the mean and standard deviation of
`r` by quadrature and compares `p₁` with the Gaussian `N(A, σ²)`:

```text
--- Example 4.12: From Rice to Gaussian at high SNR
A = 6 sigma: E r = 6.0839 (A + sigma^2/(2A) = 6.0833), std r = 0.9928 sigma
r/sigma   Rice p1(r)   Gaussian N(A, sigma^2)
  4       0.04432      0.05399
  5       0.22183      0.24197
  6       0.40035      0.39894
  7       0.26215      0.24197
  8       0.06251      0.05399
```

The mean exceeds `A` by `σ²/(2A)`, because the across component always
lengthens the phasor, `√(A² + y²) ≈ A + y²/(2A)`. The density is lower
than the Gaussian below `A` and higher above it by the factor `√(r/A)`,
which the program checks at four points: at `r = 8σ`,
`√(8/6) × 0.05399 = 0.0623`. Thresholds sit in the tails, where the tilt
matters, so detection probabilities use the exact density.

#### The Chi-Square View

`r²/σ²` is a sum of two squared unit-variance Gaussians with means `A/σ`
and 0: a *noncentral chi-square* variable with 2 degrees of freedom and
noncentrality `λ = A²/σ² = 2 SNR`, with mean `k + λ` and variance
`2(k + 2λ)` for `k` degrees of freedom. Without signal it is the central
chi-square of [§4.2.1](#421-complex-noise-and-the-rayleigh-envelope).
SciPy speaks this language (`scipy.stats.ncx2`), and it extends at once
to sums of pulses ([§4.4.2](#442-noncoherent-integration)).

**Example 4.13** (The chi-square view). For `A = 3σ` the program checks the
moments of `r²/σ²` on 200,000 samples and compares `ncx2` tails with
integrals of the Rice density:

```text
--- Example 4.13: The chi-square view
r^2/sigma^2 with A = 3 sigma: noncentral chi-square, 2 dof, noncentrality A^2/sigma^2 = 9
mean     simulated 11.002   theory 2 + lambda = 11
variance simulated 40.056   theory 4 + 4 lambda = 40
x        P(r^2 > x) ncx2     integral of the Rice density above sqrt(x)
   5     0.831901             0.831901
  10     0.501217             0.501217
  20     0.090959             0.090959
```

The two descriptions agree to six digits. The variance, 40 against 4 for
noise alone, comes mostly from the signal-times-noise cross term
`2A n_I`, which returns in the integration loss of
[§4.4.2](#442-noncoherent-integration).

#### Exercises

**Exercise 4.14.** Show that the Rice density reduces to the Rayleigh
density at `A = 0`, and that `rician_pdf(r, 0)` computes it correctly
despite the scaled Bessel function.

<details><summary>Answer</summary>

At `A = 0`, `I₀(0) = 1`, and `p₁ = (r/σ²)e^{−r²/(2σ²)}`. In the module,
`z = 0`, `i0e(0) = 1` and `(r − A)² = r²`, so the same expression results.

</details>

**Exercise 4.15.** Show that `E r² = A² + 2σ²` without integrating the
Rice density.

<details><summary>Answer</summary>

`r² = |A + n|² = A² + 2A Re n + |n|²` (with the echo along the real
axis). The middle term has zero mean and `E|n|² = 2σ²`. Signal and noise
powers add because they are uncorrelated.

</details>

**Exercise 4.16.** Use `I₀(x) ≈ eˣ/√(2πx)` to derive the large-`A` form
of the Rice density quoted above.

<details><summary>Answer</summary>

With `x = rA/σ²`, `e^{−(r² + A²)/(2σ²)} e^{rA/σ²} = e^{−(r − A)²/(2σ²)}` and
`(r/σ²)/√(2πrA/σ²) = √(r/A)/√(2πσ²)`. The product is the tilted Gaussian.

</details>

## 4.3 The Neyman–Pearson Threshold

With the two densities in hand, the decision can be designed: the best
test, its threshold, and the SNR a target needs.

### 4.3.1 Detection as a Hypothesis Test

Deciding between two explanations of a measurement is a *hypothesis
test*, and radar detection is the textbook case.

#### Two Hypotheses, Two Errors

Each sample is explained by one of two hypotheses:

- `H₀`, noise only: `r` has the Rayleigh density `p₀(r)`;
- `H₁`, echo plus noise: `r` has the Rice density `p₁(r)`.

A *false alarm* announces a target under `H₀`, with probability `P_fa`. A
*miss* stays silent under `H₁`, with probability `1 − P_d`, where `P_d` is
the *probability of detection*. A smoke detector makes the same two
errors, sounding for burnt toast or staying silent in a fire, and a more
sensitive setting trades one for the other. With a threshold `T` on `r`,

    P_fa = ∫_T^∞ p₀ dr,    P_d = ∫_T^∞ p₁ dr.

Lowering `T` raises both; only well-separated densities, a large SNR,
make both errors small.

**Example 4.14** (Moving the threshold trades the two errors). With an
echo of `A = 3σ` (SNR 6.53 dB), the program computes both probabilities
for four thresholds, and checks `P_d` against a quadrature of `p₁`:

```text
--- Example 4.14: Moving the threshold trades the two errors
A = 3 sigma (single-sample SNR 6.53 dB)
T/sigma    P_fa = e^(-T^2/2)     P_d = Q1(A, T)    P_miss
  2         1.3534e-01            0.88672          0.11328
  3         1.1109e-02            0.56748          0.43252
  4         3.3546e-04            0.19651          0.80349
  5         3.7267e-06            0.03068          0.96932
```

At `T = 2σ` the target is found 89 % of the time, but 14 % of noise
samples also cross; at `5σ` false alarms are rare and the target is
nearly always missed. `P_fa` falls by more than four decades, `P_d` by a
factor of 29. A 6.53 dB echo is too weak;
[§4.3.3](#433-the-required-snr) finds how strong it must be.

#### The Neyman–Pearson Lemma

Could some cleverer region beat a threshold on `r`? A Bayesian would
assign prior probabilities to `H₀` and `H₁` and costs to the errors. A
radar cannot: the prior probability of an aircraft in a given cell is
unknown and tiny, and the cost of a miss (a collision) is not commensurable
with that of a false alarm (a track on nothing). It fixes the `P_fa` it
can tolerate and asks for the largest `P_d`: the *Neyman–Pearson
criterion*.

The Neyman–Pearson lemma (Neyman and Pearson 1933) answers it: the best
detection region is the set where the *likelihood ratio*

    Λ(r) = p₁(r)/p₀(r)

exceeds a threshold `η`, chosen so that the region has probability `P_fa`
under `H₀`. The proof is short. Let `D` be the likelihood-ratio region and
`D′` any other region with the same `P_fa`. On the part of `D` outside
`D′`, `p₁ > ηp₀`; on the part of `D′` outside `D`, `p₁ ≤ ηp₀`. So

    P_d(D) − P_d(D′) = ∫_{D∖D′} p₁ − ∫_{D′∖D} p₁ ≥ η[∫_{D∖D′} p₀ − ∫_{D′∖D} p₀] = 0,

the last bracket vanishing because both regions have the same `P_fa`. The
lemma is a shopping rule: with a fixed budget of false-alarm probability,
buy first the values of `r` with the most detection per unit of false
alarm, the largest `Λ`.

For our densities the ratio is

    Λ(r) = e^{−A²/(2σ²)} I₀(rA/σ²).

Since `I₀` increases, `Λ` increases with `r`, and "`Λ > η`" is "`r > T`":
the envelope threshold is optimal at every SNR. Thresholding `r²` (the
square-law detector) is the same test for one pulse.

**Example 4.15** (The likelihood ratio grows with r). For `A = 3σ` the
program evaluates `Λ(r)` and checks it against the ratio of
`rician_pdf(r, A)` to `rician_pdf(r, 0)`:

```text
--- Example 4.15: The likelihood ratio grows with r
A = 3 sigma: Lambda(r) = p1/p0 = e^(-A^2/2) I0(A r)
  r = 0.0000   Lambda = 0.011109
  r = 1.0000   Lambda = 0.054221
  r = 1.5000   Lambda = 0.1942
  r = 2.0000   Lambda = 0.74691
  r = 3.0000   Lambda = 12.149
  r = 4.0000   Lambda = 210.5
  r = 5.2565   Lambda = 7940.9
Lambda = 1 at r = 2.1063 sigma
```

The ratio rises over six orders of magnitude. At the `10⁻⁶` threshold of
[§4.3.2](#432-the-threshold-and-the-marcum-q-function), 5.2565σ, an
observation is 7941 times likelier under `H₁`; the radar demands this
much evidence because targets are rare. At `Λ = 1`, 2.1063σ, the
densities cross (Exercise 4.18).

#### The Unknown Phase

The receiver measures `z`, not just `|z|`. Could its phase help? Not
without knowing the echo's phase `φ`, so the likelihood of `z` under `H₁`
is the average over `φ`,

    p₁(z) = (1/2π) ∫₀^{2π} (1/(2πσ²)) e^{−|z − Ae^{iφ}|²/(2σ²)} dφ.

Expanding `|z − Ae^{iφ}|² = |z|² + A² − 2A|z| cos(φ − arg z)` and
substituting `θ = φ − arg z` shows that `arg z` disappears from the
integral (Exercise 4.17): `p₁(z)/p₀(z)` depends on `|z|` alone. The phase
of one sample is useless for detection, though its pulse-to-pulse
*changes* carry the Doppler shift of [Chapter 8](08-doppler-processing.md).

**Example 4.16** (Averaging over the unknown phase). For `A = 3σ` and
`|z| = 2.5σ`, the program averages `p₁(z | φ)/p₀(z)` over 4096 equally
spaced phases, for three different values of `arg z`, and compares the
result with `e^{−A²/(2σ²)} I₀(A|z|/σ²)`:

```text
--- Example 4.16: Averaging over the unknown phase
A = 3 sigma, |z| = 2.5 sigma: phase-averaged likelihood ratio for several arg z
  arg z = 0.0 rad   (1/2pi) int p1(z|phi)/p0(z) dphi = 2.97900308
  arg z = 1.0 rad   (1/2pi) int p1(z|phi)/p0(z) dphi = 2.97900308
  arg z = 2.5 rad   (1/2pi) int p1(z|phi)/p0(z) dphi = 2.97900308
  e^(-A^2/2) I0(A|z|) = 2.97900308
```

All eight digits agree for every `arg z`; an equally spaced average of a
smooth periodic function converges faster than any power of the number
of points.

#### Exercises

**Exercise 4.17.** Show that, for a signal of unknown, uniformly
distributed phase, the likelihood ratio of the complex sample `z` depends
only on `|z|` and is the `I₀` expression above.

<details><summary>Answer</summary>

`p₁(z | φ) ∝ exp(−|z − Ae^{iφ}|²/(2σ²))`. Expanding the square and
averaging over `φ` leaves
`e^{−(|z|² + A²)/(2σ²)} (1/2π)∫ e^{A|z| cos(φ − arg z)/σ²} dφ`. The
integrand is periodic, so the shift by `arg z` does not change the
integral, which is `I₀(A|z|/σ²)`. Dividing by
`p₀(z) ∝ e^{−|z|²/(2σ²)}` gives `e^{−A²/(2σ²)} I₀(A|z|/σ²)`.

</details>

**Exercise 4.18.** Suppose a target were present in half of all cells, so
that the priors were equal. The test minimizing the total probability of
error then announces a target where `Λ > 1`. For `A = 3σ`, what are its
threshold, `P_fa` and `P_d`? Why would no surveillance radar use it?

<details><summary>Answer</summary>

`Λ = 1` at `T = 2.1063σ` (Example 4.15), so `P_fa = e^{−T²/2} = 0.1088`
and `P_d = 0.8638`. One cell in nine would raise a false alarm. Real
targets are far rarer than one cell in two, and the false alarms would
bury them.

</details>

### 4.3.2 The Threshold and the Marcum Q Function

Two numbers remain: the threshold for a chosen `P_fa`, and the `P_d` a
given SNR then achieves.

#### Setting the Threshold

The Rayleigh tail of [§4.2.1](#421-complex-noise-and-the-rayleigh-envelope)
inverts in closed form:

    P_fa = e^{−T²/(2σ²)},     T = σ √(−2 ln P_fa).

In units of the mean noise power the squared-envelope threshold is
`−ln P_fa`. The module's `envelope_threshold(pfa, sigma)` returns `T`. It
needs the noise level `σ`, assumed known here and estimated in [Chapter 9](09-cfar-clutter.md).

**Example 4.17** (The threshold for P_fa = 10⁻⁶). The program computes
`T`, integrates the Rayleigh density above it, and measures a `10⁻³`
threshold on a million noise samples with
`monte_carlo_detection_probability(0.0, 1e-3, ...)` (zero SNR measures
`P_fa`):

```text
--- Example 4.17: The threshold for P_fa = 1e-6
T = sigma sqrt(-2 ln P_fa) = 5.2565 sigma;  integral of p0 above T = 1.000000e-06
in power: T^2/(2 sigma^2) = -ln P_fa = 13.8155, i.e. 11.40 dB above the mean noise power
Monte Carlo at P_fa = 1e-3: 1000000 noise samples, measured 0.000929 (3 s.e. = 0.00009)
```

The threshold sits 11.40 dB above the mean noise power. The Monte Carlo
runs at `10⁻³` because at `10⁻⁶` a million samples would give one expected
crossing; rare events need closed forms. The measured 0.000929 is within
3 standard errors of 0.001.

#### The Marcum Q Function

The detection probability is the Rice tail above `T`. In units of `σ` it
is a function of two numbers, `a = A/σ` and `b = T/σ`:

    P_d = ∫_b^∞ x e^{−(x² + a²)/2} I₀(ax) dx = Q₁(a, b).

This is the *Marcum Q function* (Marcum 1960). In the chi-square language
of [§4.2.2](#422-signal-plus-noise-the-rice-density) it is the probability
that a noncentral chi-square with 2 degrees of freedom and noncentrality
`a²` exceeds `b²`, which is how the module computes it:

```python
def marcum_q(a, b):
    a, b = np.broadcast_arrays(np.asarray(a, dtype=float), np.asarray(b, dtype=float))
    return np.where(a == 0, np.exp(-b**2 / 2.0), stats.ncx2.sf(b**2, 2, np.where(a == 0, 1.0, a**2)))
```

The special case `a = 0` is `Q₁(0, b) = e^{−b²/2} = P_fa`, the Rayleigh
tail (Exercise 4.20). With `a = √(2 SNR)` and `b = √(−2 ln P_fa)`,

    P_d = Q₁(√(2 SNR), √(−2 ln P_fa)),

which `detection_probability(snr, pfa)` evaluates for one pulse.

**Example 4.18** (The Marcum Q function). The program evaluates `Q₁` at
the `10⁻⁶` threshold for three echo amplitudes and checks each against a
quadrature of `rician_pdf`:

```text
--- Example 4.18: The Marcum Q function
A = 3 sigma, T = 5.2565 sigma: marcum_q = 0.016545, integral of the Rice density = 0.016545
A = 5 sigma: P_d = 0.437081
A = 7 sigma: P_d = 0.966076
```

From `A = 3σ` to `7σ`, 7.4 dB in power, `P_d` rises from 1.7 % to 96.6 %.
Detection is steep in SNR because the Rice density is nearly a Gaussian
of width `σ` around `A`: `P_d` is about one half when `A ≈ T` and moves
from 0.1 to 0.9 as `A` moves through `T ± 1.28σ`.

#### Receiver Operating Characteristics

A detector's performance at one SNR is a curve, `P_d` against `P_fa` as
the threshold varies: the *receiver operating characteristic* (ROC), a
term from 1940s radar that medicine and machine learning later adopted.
The notebook plots a family of them.

**Example 4.19** (Receiver operating characteristics). The program
tabulates `detection_probability` for four SNRs and four false-alarm
probabilities, and checks every entry by quadrature:

```text
--- Example 4.19: Receiver operating characteristics
SNR (dB)   P_d at P_fa = 1e-02      1e-04      1e-06      1e-08
    6             0.4845       0.0925       0.0106       0.0009
    9             0.8635       0.4270       0.1228       0.0237
   12             0.9967       0.9251       0.6794       0.3618
   15             1.0000       0.9999       0.9972       0.9747
```

Read along a row for one SNR: each factor of 100 in `P_fa` costs
detection probability, and at 6 dB it is ruinous. Read down a column: at
`P_fa = 10⁻⁶`, 3 dB steps of SNR take `P_d` from 1 % to 12 %, 68 % and
99.7 %. The useful operating region of a surveillance radar, `P_d` near
0.9 at `P_fa` between 10⁻⁴ and 10⁻⁸, needs an SNR between 12 and 15 dB.

#### Exercises

**Exercise 4.19.** Compute the envelope threshold, in units of `σ`, for
`P_fa = 10⁻³` and `10⁻⁹`.

<details><summary>Answer</summary>

`√(2 · 3 ln 10) = 3.717` and `√(2 · 9 ln 10) = 6.438`. A millionfold
reduction of `P_fa` raises the threshold by a factor of only 1.73, or
4.8 dB in power.

</details>

**Exercise 4.20.** Show from its integral that `Q₁(0, b) = e^{−b²/2}`.

<details><summary>Answer</summary>

With `a = 0`, `I₀(0) = 1` and `Q₁(0, b) = ∫_b^∞ x e^{−x²/2} dx = e^{−b²/2}`.
With no signal, "detection" is a false alarm.

</details>

**Exercise 4.21.** A target with the SNR of 13.18 dB that gives
`P_d = 0.9` at `P_fa = 10⁻⁶` is observed with the threshold lowered to
`P_fa = 10⁻³`. Predict roughly, then compute, the new `P_d`.

<details><summary>Answer</summary>

`A = 6.452σ` and the threshold falls from 5.257σ to 3.717σ, 2.7σ below
`A`; the Gaussian picture predicts `P_d` above 0.99.
`detection_probability(10**1.3183, 1e-3)` gives 0.9977.

</details>

### 4.3.3 The Required SNR

A radar designer turns the question around: given the `P_d` and `P_fa`
the mission needs, what SNR must the radar equation deliver?

#### Solving for the SNR

`required_snr_db(pd, pfa)` solves `detection_probability(snr, pfa) = pd`
for the SNR in dB with Brent's root finder, which needs only a bracket in
which the function changes sign; `P_d` increases monotonically with SNR,
so the root is unique.

**Example 4.20** (The SNR for P_d = 0.9 at P_fa = 10⁻⁶). The program
solves for the SNR, checks that the Marcum Q function returns 0.9 there,
measures `P_d` with 100,000 Monte Carlo trials, and puts the result into
the S-band radar of [Chapter 1](01-radar-equation.md):

```text
--- Example 4.20: The SNR for P_d = 0.9 at P_fa = 1e-6
required_snr_db(0.9, 1e-6) = 13.183 dB (A = 6.4519 sigma); Q1 there = 0.9000000000
Monte Carlo, 100000 trials: P_d = 0.9004 (3 s.e. = 0.0028)
Chapter 1 S-band radar, 1 m^2: R_max = 166.05 km at 13.18 dB
```

This is [Chapter 1](01-radar-equation.md)'s "about 13.2 dB", now exact: 13.183 dB. The echo,
6.45σ, sits 1.20σ above the 5.26σ threshold: the Gaussian picture's
1.28σ, less the `σ²/(2A) = 0.08σ` by which the Rice mean exceeds `A`.
[Chapter 1](01-radar-equation.md)'s radar reaches 166.05 km, not the 165.89 km of the rounded
13.2 dB.

#### Albersheim's Formula

Before computers, engineers read the required SNR off Robertson's
published curves. Albersheim (1981) fitted them with a closed form for a
steady target and `N` pulses integrated noncoherently with a linear
(envelope) detector:

    SNR_dB = −5 log₁₀ N + (6.2 + 4.54/√(N + 0.44)) log₁₀(A + 0.12AB + 1.7B),
    A = ln(0.62/P_fa),   B = ln(P_d/(1 − P_d)).

He states an accuracy of 0.2 dB for `10⁻⁷ ≤ P_fa ≤ 10⁻³`,
`0.1 ≤ P_d ≤ 0.9` and `1 ≤ N ≤ 8096`. Here `A` is no amplitude but grows
with the threshold, `B` is the log-odds of detection, and
`A + 0.12AB + 1.7B` is the argument of the logarithm, not the SNR. The
module's `albersheim_snr_db` evaluates the formula.

**Example 4.21** (Albersheim's formula). The program evaluates it by hand
for one pulse:

```text
--- Example 4.21: Albersheim's formula
A = ln(0.62/P_fa) = 13.3375   B = ln(P_d/(1 - P_d)) = 2.1972
A + 0.12AB + 1.7B = 20.5894;  (6.2 + 4.54/sqrt(1.44)) log10 of it = 13.115 dB
exact 13.183 dB; Albersheim - exact = -0.069 dB
```

The formula is 0.069 dB low, well within its 0.2 dB: as good as exact
for a link budget, and it needs only a pocket calculator.

#### Rare False Alarms Are Cheap

Intuition says that rarer false alarms need much more SNR.

**Example 4.22** (Rare false alarms are cheap). The program finds the
exact and approximate SNR for `P_d = 0.9` over nine decades of `P_fa`:

```text
--- Example 4.22: Rare false alarms are cheap
  P_fa     T/sigma   exact (dB)   Albersheim (dB)   step from previous row (dB)
  1e-3      3.717      10.76         10.72
  1e-4      4.292      11.75         11.67           +0.99
  1e-6      5.257      13.18         13.11           +1.43
  1e-8      6.070      14.23         14.19           +1.04
  1e-10     6.786      15.05         15.06           +0.82
  1e-12     7.434      15.73         15.78           +0.68
1e-6 -> 1e-12: +2.55 dB; Albersheim within 0.075 dB of exact in every row
```

Six decades of `P_fa`, from 10⁻⁶ to 10⁻¹², cost only 2.55 dB, and each
further factor of 100 costs less than the one before (0.99 dB per decade
at first, 0.34 at the end). The Rayleigh tail is Gaussian in `T`, so the
threshold grows only as `√(ln 1/P_fa)`: squaring `P_fa` multiplies `T` by
`√2`. And the Rice density near the threshold is only about `σ` wide, so
the echo need move up only as far as the threshold does. Albersheim's
formula stays within 0.075 dB everywhere, even at `10⁻¹²`, far outside
its stated range.

#### The False-Alarm Rate

What an operator experiences is not a probability but a *rate*: `P_fa`
times the number of threshold tests per second, one per range cell (and
per Doppler cell, [Chapter 8](08-doppler-processing.md)) per pulse or dwell.

**Example 4.23** (False alarms per hour at an approach radar). An airport
approach radar with 75 m range cells (its 0.5 μs pulse) out to 100 km and
a 1 kHz PRF makes 1.33 million tests per second:

```text
--- Example 4.23: False alarms per hour at an approach radar
1333 range cells x PRF 1000 Hz = 1.33e+06 threshold tests per second
P_fa = 1e-6: 1.333 false alarms per second, one every 0.75 s
one per hour needs P_fa = 2.084e-10 (T = 6.677 sigma), costing +1.75 dB
```

A "one in a million" false-alarm probability means more than one false
target per second on the display, which no controller would accept. One
per hour needs `P_fa ≈ 2 × 10⁻¹⁰` and costs only 1.75 dB more SNR. This is
why the meaningful specification is the false-alarm rate, and why radars
with many cells run at very small `P_fa`.

#### Exercises

**Exercise 4.22.** A radar tests 10⁶ range cells per second. How often
does it raise a false alarm at `P_fa = 10⁻⁶`? What does one false alarm per
100 s cost in SNR at `P_d = 0.9`?

<details><summary>Answer</summary>

Once a second at `10⁻⁶`. One per 100 s needs `10⁻⁸`, which costs 1.04 dB
(the table of Example 4.22; Albersheim's estimate is within 0.1 dB of it).

</details>

**Exercise 4.23.** Find the exact and Albersheim SNRs for `P_d = 0.5` and
`P_d = 0.99` at `P_fa = 10⁻⁶`. Which of them lies outside Albersheim's
stated range, and how well does the formula do there?

<details><summary>Answer</summary>

`P_d = 0.5`: exact 11.24 dB, Albersheim 11.23 dB. `P_d = 0.99`: exact
14.49 dB, Albersheim 14.52 dB, outside the stated `P_d ≤ 0.9`, and still
within 0.03 dB.

</details>

**Exercise 4.24.** Using the Gaussian picture of the Rice density, explain
why the SNR for `P_d = 0.5` is close to `T²/(2σ²)` in dB, and why it is
slightly smaller.

<details><summary>Answer</summary>

`P_d ≈ 1/2` when the Rice density is centred on the threshold, `A ≈ T`,
so `SNR = A²/(2σ²) ≈ T²/(2σ²) = −ln P_fa = 13.8155`, or 11.40 dB. The
Rice mean is `A + σ²/(2A)`, above `A` (Example 4.12), so a slightly
smaller `A` already centres it on `T`: the exact value is 11.24 dB.

</details>

## 4.4 Integrating Several Pulses

A scanning radar's beam dwells on a target for several pulses: a 1.5°
beam turning at 15 rpm with a 1 kHz PRF dwells 17 ms, about 17 pulses.
This sub chapter compares the two ways to combine them and puts the
results into the radar budget.

### 4.4.1 Coherent Integration

The best combination adds the complex samples, phases and all.

#### Adding Phasors

Let the `N` samples of one range cell be `z_m = A e^{iφ} + n_m`, with the
same echo phase in each and independent noise. Their sum is

    Σ z_m = N A e^{iφ} + Σ n_m.

The signal power grows by `N²`; independent noise powers add, growing by
`N`; the SNR grows by `N` exactly, so each pulse needs `10 log₁₀ N` dB
less. A crowd pushing a car in one direction adds its forces, while
random shoves add like a random walk, as `√N`.

**Example 4.24** (Coherent integration gains N). The program sums 10
pulses of an `A = σ` echo in 100,000 trials and measures the SNR of the
sum; then it takes the per-pulse SNR 10 dB below 13.18 dB and checks
that the sum meets `P_d = 0.9`, both with the Marcum Q function and by
simulating the detector:

```text
--- Example 4.24: Coherent integration gains N
N = 10, A = 1 sigma: per-pulse SNR -3.01 dB; after the sum: signal 100, noise 20.051, SNR 6.98 dB
gain 9.99 dB (10 log10 N = 10.00 dB)
for P_d = 0.9 at 1e-6: 3.18 dB per pulse; Marcum P_d of the sum = 0.900000
simulated coherent detector, 100000 trials: P_d = 0.8992
```

The measured noise power of the sum, 20.05, is `2Nσ² = 20` within its
standard error, and the gain is 10 dB. After the sum the detection
problem is exactly the single-pulse problem, with the threshold scaled by
`√N` because the noise is; everything in
[§4.3](#43-the-neymanpearson-threshold) applies unchanged.

#### What Coherence Requires

Coherent integration needs the echo phase `φ` to be the same in every
pulse, or at least known. A target moving radially changes its range by
`v_r T` between pulses `T` apart, and its phase `−4πR/λ` by
`4πv_rT/λ = 2πf_D T`: the Doppler shift `f_D = 2v_r/λ`, positive for a
closing target, rotates the phasor from pulse to pulse, like a siren whose
pitch reveals its speed. Added without correction, rotating phasors
partly cancel. For a frequency offset `f`, the loss is

    |Σ_{m=0}^{N−1} e^{i2πfmT}|²/N² = [sin(πNfT)/(N sin(πfT))]²,

a Dirichlet kernel, the frequency response of the summation.

**Example 4.25** (A phase drift spoils the sum). The program evaluates
the loss for `N = 10` against the frequency offset, in fractions of the
Doppler bin `1/(NT)`, and checks it against the closed form:

```text
--- Example 4.25: A phase drift spoils the sum
N = 10: loss |sum e^(i 2 pi f m T)|^2 / N^2 for a frequency offset f
  f T = 0.000 (offset 0.00 bin)   loss    0.00 dB
  f T = 0.025 (offset 0.25 bin)   loss   -0.90 dB
  f T = 0.050 (offset 0.50 bin)   loss   -3.89 dB
  f T = 0.075 (offset 0.75 bin)   loss  -10.37 dB
  f T = 0.100 (offset 1.00 bin)   loss    null (exact zero)
S band, PRF 1 kHz: half a bin (f T = 0.05) is a radial speed of 2.50 m/s
```

At the S-band radar's 1 kHz PRF a radial speed of only 2.5 m/s costs
3.89 dB, and at one full bin the echo vanishes. Coherent integration
therefore needs the Doppler shift compensated, which a bank of sums with
different phase ramps does: that bank is the discrete Fourier transform,
and its use is the subject of [Chapter 8](08-doppler-processing.md). Without it, or when the phase
is scrambled by a fluctuating target, the radar falls back on
noncoherent integration.

#### Exercises

**Exercise 4.25.** Show that the SNR of the coherent sum is `N` times
the per-pulse SNR, using `E|Σn_m|² = Σ E|n_m|²` for independent noise.

<details><summary>Answer</summary>

Signal power `|NA|² = N²A²`; noise power `E|Σn_m|² = N · 2σ²`, because the
cross terms `E[n_m n_k*]` vanish. The ratio is `N · A²/(2σ²)`.

</details>

**Exercise 4.26.** If the echo phases were independent and uniformly
random from pulse to pulse, what would the coherent sum gain?

<details><summary>Answer</summary>

Nothing. `E|Σ Ae^{iφ_m}|² = NA²`, so the signal power grows only as `N`,
like the noise, and the SNR stays at its single-pulse value. Random
phasors add like noise.

</details>

### 4.4.2 Noncoherent Integration

When the phase cannot be aligned, the detector can still add the
detected powers `|z_m|²`, throwing the phase away. This is *noncoherent*
or *postdetection* integration.

#### The Threshold of a Sum

In units of the mean noise power, each `|z_m|²` under `H₀` is a unit-mean
exponential, so the sum `Σ|z_m|²` of `N` of them has the gamma density
with shape `N`. Its tail is

    P(Σ > η) = e^{−η} Σ_{k=0}^{N−1} ηᵏ/k!,

the probability that a Poisson process of unit rate has fewer than `N`
events in time `η` (Exercise 4.28). Setting it to `P_fa` gives the
threshold, `η = gammainccinv(N, P_fa)` in SciPy, the inverse of the
regularized upper incomplete gamma function. Under `H₁`, twice the sum is
a noncentral chi-square with `2N` degrees of freedom and noncentrality
`2N·SNR`, the `N`-pulse generalization of
[§4.2.2](#422-signal-plus-noise-the-rice-density). The module's
`detection_probability` is exactly these two lines:

```python
eta = special.gammainccinv(n_pulses, pfa)
return stats.ncx2.sf(2.0 * eta, 2 * n_pulses, 2.0 * n_pulses * s)
```

**Example 4.26** (The threshold of a sum of ten square-law samples). The
program computes `η` for `N = 10`, checks it with the Poisson sum, and
measures the false-alarm probability of a `10⁻³` threshold by Monte
Carlo:

```text
--- Example 4.26: The threshold of a sum of ten square-law samples
N = 10, P_fa = 1e-6: threshold eta = 32.7103 (mean noise power per pulse = 1)
P(sum > eta) = e^-eta sum_k<N eta^k/k! = 1.000000e-06;  eta/N = 3.2710 (5.15 dB) against 13.8155 (11.40 dB) for one pulse
check at P_fa = 1e-3 (eta = 22.6574): Monte Carlo of 400000 sums gives 0.00090
```

Per pulse, the threshold falls from 11.40 dB to 5.15 dB above the mean
noise. Averaging ten noise powers makes their mean far less variable (a
relative standard deviation of `1/√10`), so a much lower threshold gives
the same `P_fa`.

#### Integration Gain and Integration Loss

**Example 4.27** (Integration gain and integration loss). The program
solves for the per-pulse SNR with `required_snr_db(0.9, 1e-6, n_pulses)`
for several `N`, compares the gain with the coherent `10 log₁₀ N`, and
checks the `N = 10` value with a Monte Carlo of 40,000 dwells:

```text
--- Example 4.27: Integration gain and integration loss
  N    exact (dB/pulse)   gain (dB)   10 log10 N   loss (dB)   Albersheim (dB/pulse)
   1       13.18           0.00        0.00       0.00           13.11
   2       10.65           2.53        3.01       0.48           10.46
   4        8.25           4.94        6.02       1.08            7.96
  10        5.27           7.92       10.00       2.08            4.99
  30        2.00          11.18       14.77       3.59            1.84
 100       -1.26          14.44       20.00       5.56           -1.26
N = 10 at 5.27 dB/pulse: Monte Carlo of 40000 dwells gives P_d = 0.9005 (3 s.e. = 0.0045)
```

Ten pulses integrated noncoherently gain 7.92 dB, not 10: the *integration
loss* is 2.08 dB. The loss grows with `N`, to 5.56 dB at `N = 100`, but the
gain always lies between `√N` (5 log₁₀ N dB) and `N`, which the program
checks for every row. The loss comes from the squaring. With
`|A + n|² = A² + 2A Re n + |n|²`, the detected power contains a
signal-times-noise term and a noise-times-noise term. When the per-pulse
SNR is high, the cross term dominates the fluctuation and the sum behaves
almost like a coherent one. When it is low, as it must be when many
pulses share the work, the `|n|²` term dominates, and the detector is
adding noise powers whose fluctuation shrinks only as `√N`. Low per-pulse
SNR is exactly where noncoherent integration is used, so the loss is
unavoidable there.

#### Linear and Square-Law Detectors

For one pulse, a threshold on `r` and on `r²` are the same test. For a
sum they differ: `Σ r_m` and `Σ r_m²` weight strong and weak pulses
differently. Albersheim fitted the *linear* detector `Σ r_m`, while the
module computes the square-law detector `Σ r_m²`, which has the closed
forms above. The linear detector's sum has no closed-form density, but
its density is the `N`-fold convolution of the Rice density, which the
program computes by FFT on a fine grid, a direct numerical method.

**Example 4.28** (Linear against square-law detection). The program
compares the two detectors and Albersheim's formula at `N = 1` and
`N = 10`:

```text
--- Example 4.28: Linear against square-law detection
N = 1:  square law 13.18  linear (convolution) 13.18 dB
N = 10: square law 5.27  linear (convolution) 5.09  Albersheim 4.99 dB/pulse
Albersheim - square law = -0.28 dB;  Albersheim - linear = -0.10 dB
```

At `N = 1` the convolution method reproduces the Marcum value, a check
of the method. At `N = 10` the linear detector needs 5.09 dB, 0.18 dB less
than the square law. Albersheim's 4.99 dB is 0.28 dB below the square-law
value, more than its stated accuracy, but only 0.10 dB below the linear
detector it was fitted to. Approximations are accurate for what they
were fitted to; using one for a different detector adds an error that
has nothing to do with its stated accuracy.

#### Exercises

**Exercise 4.27.** Use the module to find the noncoherent gain and loss
for `N = 100` at `P_d = 0.9`, `P_fa = 10⁻⁶`. Compare with coherent
integration.

<details><summary>Answer</summary>

`13.18 − required_snr_db(0.9, 1e-6, 100) = 14.44 dB` of gain against
20 dB coherently, a loss of 5.56 dB (Example 4.27).

</details>

**Exercise 4.28.** Show that the tail of the sum of `N` independent
unit-mean exponentials is `e^{−η} Σ_{k<N} ηᵏ/k!`.

<details><summary>Answer</summary>

The exponentials are the waiting times between events of a unit-rate
Poisson process, so the sum is the time of the `N`th event. It exceeds
`η` exactly when fewer than `N` events occur in `[0, η]`, and the number of
events there is Poisson with mean `η`.

</details>

**Exercise 4.29.** Argue why noncoherent gain can never exceed `N` (in
SNR) and why it is at least about `√N`.

<details><summary>Answer</summary>

Coherent integration is the optimum for a known phase, and noncoherent
integration discards information, so it cannot do better. In the
low-SNR limit the detector's statistic is a sum whose mean grows with the
signal power as `N·SNR` while its noise standard deviation grows as `√N`,
so the effective SNR improves as `√N`; at higher per-pulse SNR it does
better.

</details>

### 4.4.3 Detection in the Radar Budget

The probabilities now go back into the radar equation.

#### Detection Range

The required SNR is the `SNR_min` of the maximum range of [§1.4.1](01-radar-equation.md#141-the-fourth-power-law-of-range),
`R_max ∝ SNR_min^{−1/4}`, so every 12.04 dB saved doubles the range.

**Example 4.29** (Detection range with one and ten pulses). The program
computes [Chapter 1](01-radar-equation.md)'s S-band radar's range on a 1 m² steady target with
`max_detection_range`:

```text
--- Example 4.29: Detection range with one and ten pulses
S-band radar of Chapter 1, 1 m^2, P_d = 0.9, P_fa = 1e-6
  one pulse             13.18 dB   R_max =  166.0 km
  10 pulses coherent     3.18 dB   R_max =  295.3 km  (x 1.778)
  10 pulses noncoh.      5.27 dB   R_max =  261.9 km  (x 1.577)
```

Ten pulses extend the range by 78 % coherently and 58 % noncoherently.
The same gain from the transmitter would need 10 times the power.

#### Fluctuating Targets

[§3.4.1](03-radar-cross-section.md#341-many-scatterers-random-phasors) showed that an aircraft's RCS fluctuates. In Swerling 1 it is
constant over a dwell and exponentially distributed from scan to scan;
in Swerling 2 it changes from pulse to pulse.

**Example 4.30** (Fluctuating targets and ten pulses). At the mean
per-pulse SNR that gives a steady target `P_d = 0.9` with ten pulses, the
program computes `P_d` for Swerling 1 (averaging `detection_probability`
over the exponential SNR) and Swerling 2 (a gamma closed form, since each
pulse of signal plus noise is then complex Gaussian), and checks both by
Monte Carlo:

```text
--- Example 4.30: Fluctuating targets and ten pulses
N = 10, mean SNR 5.27 dB per pulse, P_fa = 1e-6
case                          closed form / quadrature    Monte Carlo (40000)
steady (Swerling 0)            0.9000                      0.9001
Swerling 1 (scan to scan)      0.5062                      0.5056
Swerling 2 (pulse to pulse)    0.7768                      0.7756
```

A target that fades for the whole dwell is detected only half the time.
When the fades are independent from pulse to pulse, the ten pulses
average them out and recover most of the loss. Frequency agility, which
changes the carrier from pulse to pulse, turns a Swerling 1 target into a
Swerling 2 target for this reason.

#### When the Noise Level Is Unknown

Every threshold in this chapter assumed the radar knows `σ`. If the
noise power is `g` times the value assumed, the square-law threshold
`η = −ln P_fa` is crossed with probability `e^{−η/g} = P_fa^{1/g}`.

**Example 4.31** (A wrong noise estimate). The program computes the
actual `P_fa` of a `10⁻⁶` threshold for four errors in the noise
estimate, and checks the 1 dB case by Monte Carlo at `10⁻⁴`:

```text
--- Example 4.31: A wrong noise estimate
threshold set for P_fa = 1e-6 with an assumed noise power; true noise power differs by:
  -1.0 dB   actual P_fa = 2.795e-08  (  0.02795 x)
  +0.5 dB   actual P_fa = 4.493e-06  (    4.493 x)
  +1.0 dB   actual P_fa = 1.714e-05  (    17.14 x)
  +3.0 dB   actual P_fa = 9.837e-04  (    983.7 x)
Monte Carlo: threshold for 1e-4, noise 1 dB high, 2000000 samples: 6.650e-04 (predicted 6.648e-04)
```

The same Gaussian tail that made rare false alarms cheap makes the
false-alarm probability exquisitely sensitive to the noise level: 1 dB
of extra noise, from rain, jamming or a warm receiver, multiplies the
false alarms by 17, and 3 dB by almost a thousand. A radar must therefore
measure its noise and clutter level continuously, cell by cell, and set
its threshold from the measurement. Doing that while keeping `P_fa`
constant is CFAR detection, the subject of [Chapter 9](09-cfar-clutter.md).

#### Exercises

**Exercise 4.30.** By what factor does coherent integration of 10 pulses
extend the detection range? How many pulses double it?

<details><summary>Answer</summary>

`10^{10/40} = 1.778`. Doubling needs a 12.04 dB gain, `N = 16`
(`16^{1/4} = 2.000`).

</details>

**Exercise 4.31.** A radar sets its `10⁻⁶` threshold with a noise
estimate that is 0.5 dB too low. What is its actual `P_fa`?

<details><summary>Answer</summary>

`P_fa^{1/g}` with `g = 10^{0.05}`: `4.493 × 10⁻⁶`, 4.5 times the design
value.

</details>

**Exercise 4.32.** The noise estimate is instead 1 dB too high, so the
threshold is 1 dB too high. What `P_d` does a 13.18 dB target now have?

<details><summary>Answer</summary>

The threshold becomes `5.2565 × 10^{0.05} σ` and
`Q₁(√(2 · 10^{1.3183}), 5.2565 × 10^{0.05}) = 0.7374`: a high threshold
costs detections as a low one costs false alarms.

</details>

## Further reading

- M. I. Skolnik, *Introduction to Radar Systems*, 3rd ed., McGraw-Hill, 2001.
- M. A. Richards, *Fundamentals of Radar Signal Processing*, 2nd ed., McGraw-Hill, 2014.
- J. B. Johnson, *Thermal agitation of electricity in conductors*, Physical Review, 1928.
- H. Nyquist, *Thermal agitation of electric charge in conductors*, Physical Review, 1928.
- H. T. Friis, *Noise figures of radio receivers*, Proceedings of the IRE, 1944.
- S. O. Rice, *Mathematical analysis of random noise*, Bell System Technical Journal, 1945.
- J. Neyman and E. S. Pearson, *On the problem of the most efficient tests of statistical hypotheses*, Philosophical Transactions of the Royal Society A, 1933.
- J. I. Marcum, *A statistical theory of target detection by pulsed radar*, IRE Transactions on Information Theory, 1960.
- W. J. Albersheim, *A closed-form approximation to Robertson's detection characteristics*, Proceedings of the IEEE, 1981.
- P. Swerling, *Probability of detection for fluctuating targets*, IRE Transactions on Information Theory, 1960.
