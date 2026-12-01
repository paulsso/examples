# Analog Electronics for Modular Synthesis — Documentation

> **Companion text:** [THEORY.md](THEORY.md) goes deeper on every chapter (derivations, worked examples with real output, exercises, test sketches); run its examples with `make theory`.

This course builds the four modules of a classic subtractive voice (an
oscillator, a filter, an amplifier and a modulation source) the way a
Eurorack designer does: first as op-amp and transistor topologies on
paper, then as SPICE netlists for Qucs-S, and finally as a voice you can
listen to. Every runnable chapter has a **Python reference model** in
`simulate.py` that always runs offline and checks itself. The netlists in
`circuits/` hold the same topologies for schematic work in Qucs-S or
ngspice.

The signal path the course assembles:

```
pitch CV → expo converter → VCO ──audio──→ VCF ──audio──→ VCA ──→ out
                                        ↑ cutoff CV        ↑ level CV
                                                         LFO
```

```bash
make deps    # python3 -m pip install -r requirements.txt (numpy only)
make run     # chapters 1–8 → 27-check scorecard, out/*.dat, out/voice.wav
make theory  # THEORY.md worked examples (self-checking)
make clean   # remove generated data
```

The Python models are **teaching models**. They capture the transfer law
that each circuit is designed to obey (2^CV, −1/RC, Q, gain ∝ CV) and leave
out the second-order physics (temperature, finite bandwidth, tanh, noise).
THEORY.md puts those effects back in, one at a time, with measured numbers.

---

## Table of Contents

1. [Qucs-S workflow & Eurorack conventions](#chapter-1--qucs-s-workflow--eurorack-conventions)
2. [Op-amp building blocks](#chapter-2--op-amp-building-blocks)
3. [Exponential converter](#chapter-3--exponential-converter)
4. [VCO](#chapter-4--vco)
5. [VCF](#chapter-5--vcf)
6. [VCA](#chapter-6--vca)
7. [LFO](#chapter-7--lfo)
8. [Patching the voice](#chapter-8--patching-the-voice)
9. [Music-scene electronics](#chapter-9--music-scene-electronics)
10. [From simulation to bench](#chapter-10--from-simulation-to-bench)
- [Code map](#code-map)
- [Suggested course progression](#suggested-course-progression)

---

## Chapter 1 — Qucs-S Workflow & Eurorack Conventions

### The workflow

Each chapter follows the same three steps:

1. **Read the netlist** in `circuits/chNN-*.cir`. The header comment has
   an ASCII schematic, the component values and the property the
   simulation should show.
2. **Rebuild it as a Qucs-S schematic** (`.sch`) with the same topology
   and values. Qucs-S drives ngspice, Xyce or SpiceOpus as its backend.
   Run the analysis named in the header (DC sweep, AC sweep or transient).
3. **Compare against the reference**: `make run` writes `out/chNN-*.dat`
   (tab-separated, `#` header lines) that Qucs-S or any plotting tool can
   overlay on the SPICE result.

Several netlists use **behavioral stand-ins**: B-sources, or fixed
PULSE/SIN sources at one CV setting. They exist so that the deck parses
and shows the target waveform; they are not the transistor-level circuit.
The header of each one says which parts you replace on the schematic.

### Eurorack signal conventions

| Quantity | Convention | Notes |
|---|---|---|
| Rails | ±12 V (some systems add +5 V) | Op-amps swing to about ±10.5 V |
| Audio | ~10 Vpp (±5 V) | ≈ +13.2 dBu: about 9 dB hotter than pro line level |
| CV | 0–10 V unipolar or ±5 V bipolar | DC-coupled, same jacks as audio |
| Pitch | 1 V/octave | 1 mV ≈ 1.2 cents |
| Gates/triggers | 0 V / +5…10 V | Usually threshold-detected at 1–2.5 V |

Everything is **DC-coupled**: the same 3.5 mm jack carries audio, a slow
envelope or a held pitch voltage. A module output has a small series
resistor (≈1 kΩ, for short-circuit protection) and an input is ≈100 kΩ,
so connections are *bridging* (voltage transfer, not power matching).

### `chapter_1()`

Writes the AC response of an **ideal unity-gain buffer** (flat 0 dB, 0°
from 10 Hz to 100 kHz, 81 log-spaced points) to `out/ch01-buffer.dat`.
It then checks the midband gain (|gain| < 0.01 dB between 100 Hz and
10 kHz) and encodes the conventions above as three assertions. A real
TL072 buffer has a closed-loop −3 dB point at its gain-bandwidth product
(≈3 MHz), so the ideal flat response is accurate across the audio band.
THEORY.md §1 derives this and quantifies the 20 kHz error (−0.38°).

### `circuits/ch01-buffer.cir`

A high-gain VCVS (`EOP`, A = 10⁶) with its non-inverting input on `vin`
and its inverting input on `vout`, a 10 Ω output resistor and a 100 kΩ
load. The closed-loop gain is A/(1+A), 1 − 10⁻⁶ (−8.7 µdB). The `.AC DEC 20
10 100k` sweep shows a flat line. The ±12 V sources are present so that
a later macromodel (TL072 from the Qucs-S library) has rails to connect
to.

### `check(name, ok, detail)` / `Check` / `write_dat()` / `write_wav()`

The scaffolding shared by every chapter:

- **`Check`** is a dataclass (`name`, `ok`, `detail`). **`check()`**
  appends one to the global `CHECKS` list and prints `[PASS]`/`[FAIL]`
  with the measured detail, so a failing check always says *what* it
  measured.
- **`write_dat(path, header, cols)`** writes equal-length NumPy columns as
  a tab-separated text file with two `#` header lines (title, column
  names), using `%.8g`. It is plain enough for Qucs-S, gnuplot or
  `np.loadtxt`.
- **`write_wav(path, signal, sr=44100)`** clips to [−1, 1], scales to
  int16 and writes a mono WAV with the stdlib `wave` module.

---

## Chapter 2 — Op-Amp Building Blocks

Every module in the course is made of four op-amp circuits. All of them
follow from the ideal-op-amp rules (no input current, and a negative
feedback loop drives V₊ − V₋ → 0), which are the A → ∞ limit of a feedback
loop (THEORY.md §2).

### `chapter_2()`

| Block | Law | Model in code | Check |
|---|---|---|---|
| Inverting summer (mixer) | Vout = −Rf·ΣVᵢ/Rᵢ | `-(vin1 + vin2)` with equal R | 1 V + 2 V → −3.000 V |
| Integrator | Vout = −(1/RC)∫Vin dt | `cumsum` of a 1 V step, R = 10 kΩ, C = 10 nF | −10.0 V at 1 ms (slope −10⁴ V/s) |
| Schmitt trigger | thresholds ±Vsat·R1/Rf | state machine sweeping −12 → +12 V | rising threshold 5.000 V |
| Precision rectifier | Vout = max(Vin, 0) | `np.maximum` | negative → 0, +5 V → +5 V |

- **Summer.** The virtual-ground node sums *currents*, so inputs do not
  interact. This is the CV mixer in every VCO (pitch + FM + fine tune)
  and the audio mixer at a VCF input.
- **Integrator.** A current into a capacitor at a virtual ground. With
  constant input the output is a ramp; the VCO and LFO are this ramp with
  its direction reversed by a Schmitt trigger. The simulated 1 ms ramp
  stays inside the rails, but a real one saturates near ±10.5 V, so an
  integrator always needs a reset or a reversal.
- **Schmitt trigger.** A comparator with positive feedback. The
  non-inverting form (Vin through R1 into V₊, Rf from the output back to
  V₊, V₋ grounded) switches when V₊ crosses 0, at Vin = ±Vsat·R1/Rf.
  With Vsat = ±10 V and R1 = 10 kΩ, Rf = 20 kΩ that is ±5 V. Hysteresis
  makes the output immune to noise on a slow input (on a noisy ramp,
  THEORY.md §2 counts 53 output transitions without it and 1 with it).
- **Precision (super-diode) rectifier.** The diode sits inside the
  feedback loop, so its ~0.6 V drop is divided by the open-loop gain.
  Envelope followers and full-wave "abs" utilities use it.

The integrator ramp, the Schmitt transfer curve (including the hysteresis
loop) and the rectifier curve are written to `out/ch02-*.dat`.

### `circuits/ch02-blocks.cir`

The header shows all four blocks as ASCII schematics. The deck itself
simulates the **integrator**: a 1 V, 2 ms-wide pulse (period 4 ms) into
R = 10 kΩ, C = 10 nF around an inverting VCVS (`EINT`, gain 10⁶), with
`.TRAN 1u 1m`. During the 1 ms window V(vout_int) ramps to −10 V,
matching `out/ch02-integrator.dat`. Build the summer, Schmitt and
rectifier as separate Qucs-S sheets from the header: R1 = R2 = Rf = 10 kΩ
for the summer, and R1 = 10 kΩ, Rf = 20 kΩ for ±5 V Schmitt thresholds.

---

## Chapter 3 — Exponential Converter

### Why pitch needs `2^CV`

Pitch perception is logarithmic: each octave is a doubling of frequency.
For 1 V/oct, a linear control voltage must produce an exponential
frequency, `f = f₀·2^CV`. A bipolar transistor supplies the exponential
for free. In forward-active operation its collector current is
`Ic = Is·exp(Vbe/VT)`, with `VT = kT/q ≈ 25.9 mV` at 300 K. The *matched
pair* takes the ratio of two such currents, so the strongly
temperature-dependent `Is` cancels:

```
Iout / Iref = exp(ΔVbe / VT)    →    ΔVbe = VT·ln2 ≈ 18 mV per octave
```

A scaling network attenuates the 1 V/oct jack voltage to 18 mV/oct at the
base. One of its legs is a **+3300 ppm/K tempco resistor**, so that the
gain of the network rises with T at the same rate as VT. Without it the
octave scale drifts by about 0.33 %/K, which is about 194 cents at 5
octaves for a 10 K warm-up (THEORY.md §3).

### `expo_current(cv, i0=10e-6, v_scale=1.0)`

The ideal law `Iout = I0·2^(CV / V_scale)` with `V_scale = 1 V/oct`. The
equivalent natural-exponential form is `I0·exp(CV·ln2 / V_scale)`. Don't
mix the two: `2^(CV·ln2)` gives a ratio of 1.617 per volt instead of 2.

### `chapter_3()`

Evaluates `expo_current` at CV = 0…5 V and writes `out/ch03-expo.dat`.
Checks that every +1 V step doubles the current (ratios 2.0000) and that
`Iout(0) = I0 = 10 µA`.

### `circuits/ch03-expo.cir`

The header shows the transistor-level converter. Q1 is the reference
transistor: its collector carries Iref, held by an op-amp servo, and its
base receives −CV·18 mV/V from an inverting summer plus tempco divider.
Q2 has its base grounded and its collector sinks Iout from the VCO core.
The emitters share a node that the servo moves. The deck replaces all of
this with a behavioral current source `BIout` (`I = 10u·2^V(cv)`) into a
1 kΩ sense resistor, swept by `.DC VCV 0 5 0.25`. The source pulls current
*out* of node `iout`, so `V(iout) = −1 kΩ·Iout`: −10 mV at CV = 0 down to
−320 mV at CV = 5 V. The deck prints that node voltage, because a
current-type B-source has no branch current to print.

---

## Chapter 4 — VCO

### Topology: integrator + Schmitt

The expo current charges the integrator capacitor. The ramp rises until
it reaches the Schmitt trigger's upper threshold, the Schmitt flips, the
current reverses (via a switch or an op-amp current inverter), and the
ramp falls to the lower threshold. The integrator output is a
**triangle** and the Schmitt output is a **square**, both ±5 V. With
current `I`, capacitor `C` and thresholds `±Vth` each half-period is
`2·C·Vth/I`, so

```
f = I / (4·C·Vth)        (linear in I → exponential in CV)
```

and 1 V/oct tracking reduces to the expo converter's accuracy, plus the
time the comparator takes to switch (THEORY.md §4: a 1.5 µs switching
delay costs −144 cents at 14 kHz unless it is compensated).

### `simulate_triangle_vco(f0_hz, duration_s, sr, amp=5.0)`

The ideal oscillator: phase `= (t·f0) mod 1`. The triangle is
`4·phase − 1` on the first half and `3 − 4·phase` on the second (scaled to
±amp, starting at −amp), and the square is `+amp` while the triangle
rises. Returns `(t, tri, sq)`. The frequency is set from outside, as the
expo converter's output would set it.

### `measure_freq(t, x)`

Frequency from rising zero crossings: remove the mean, find the samples
where the signal goes from negative to non-negative, and return
1/mean(period). Each crossing time is quantized to one sample, so the
relative error is bounded by `1/(sr·span)`, where *span* is the time
between the first and last crossing. Averaging many periods is what makes
it accurate (THEORY.md §7).

### `chapter_4()`

Runs the VCO at CV = 0, 1, 2 V (`f = 100·2^CV` Hz, sampled at 200 kHz for
50 ms). The checks are the tracking ratios 100.0 → 200.0 → 400.0 Hz
(2.0000 and 2.0000) and a 50.0 % square duty cycle at 400 Hz. Writes
`out/ch04-vco-cv{0,1,2}.dat`, decimated ×10.

### `circuits/ch04-vco.cir`

Design targets in the header: f(CV = 0) ≈ 100 Hz, 1 V/oct to at least
5 kHz, ±5 V triangle and square, TL074 buffers, a 2N3904 pair or a
behavioral source. The deck shows the waveforms at one setting (CV = 1 V →
200 Hz). `VTRI` is a true triangle (PULSE with 2.4995 ms rise, 1 µs top
and 2.4995 ms fall, period 5 ms), `VSQ` is the matching square, and
`BFREQ` writes the expo law `100·2^V(cv)` onto node `fhz` as a readout.
Run `.TRAN 1u 20m` and measure the triangle period. On the schematic,
replace the fixed sources with integrator + Schmitt + expo (chapters 2
and 3).

---

## Chapter 5 — VCF

### Why a state-variable filter

The SVF is two integrators in a loop with two feedback paths: −LP for the
restoring force and −BP/Q for the damping.

```
HP = In − LP − BP/Q,    BP = (ωc/s)·HP,    LP = (ωc/s)·BP

H_LP = ωc² / (s² + s·ωc/Q + ωc²)     H_BP = s·ωc / (…)     H_HP = s² / (…)
```

It gives low-pass, band-pass and high-pass at once, Q is set by a single
gain, and with OTA integrators (`ωc = gm/C`, `gm ∝ Iabc`) the cutoff is
driven by the same expo converter as the VCO. At s = jωc, |H_LP| = |H_BP|
= Q. Q = 0.707 is therefore Butterworth (LP −3 dB exactly at fc), and the
band-pass peak gain equals Q. With no input the loop is a **harmonic
oscillator** with damping 1/Q, and as 1/Q → 0 the filter self-oscillates
(a sine VCO). The Moog transistor ladder sounds different and is the
famous alternative. It is harder to bias and to get converging in SPICE,
so it is left as a later project.

### `svf_process(x, sr, f_c, q)`

The Chamberlin digital SVF, a sample-by-sample stand-in for the two OTA
integrators:

```python
f = 2·sin(π·min(f_c, sr/4)/sr);  q_inv = 1/max(q, 0.5)
hp = x − lp − q_inv·bp;  bp += f·hp;  lp += f·bp
```

It returns `(lp, bp, hp)` arrays. The cutoff is clamped to sr/4 and Q to
≥ 0.5, because the explicit loop is only stable for small `f`. The update
order (bp first, then lp from the *new* bp) is a semi-implicit
(symplectic) Euler step. Because of it, with `f = 2 sin(πfc/sr)` the
undamped loop resonates at exactly fc and conserves a quadratic "energy"
(THEORY.md §5 proves both).

### `measure_ac_gain(f_sig, f_c, q, sr=48000)`

Drives the LP output with a 0.1 s sine at `f_sig` and returns the ratio
of output to input standard deviation over the second half (the first
half lets the transient decay). This is a "bench" measurement of |H(f)|.

### `chapter_5()`

- **Cutoff.** Sweeps 40 log-spaced frequencies (≈32 Hz–6.3 kHz) through a
  1 kHz, Q = 0.707 low-pass and picks the grid point nearest −3 dB: 943 Hz.
  The exact −3 dB point of this discrete filter is 999.8 Hz (THEORY.md §5).
  943 Hz is simply the nearest of the grid's 942.7 and 1079.8 Hz points.
- **Resonance.** Band-pass gain at fc with Q = 8 is 8.00, which is |H_BP(jωc)| = Q.
- **CV tracking.** The cutoff doubled to 2 kHz reads 2129 Hz, a ratio of
  2.26. The true ratio is 2.000; the check's loose window (1.5–2.8)
  allows for the grid.

The fixed-cutoff AC response is written to `out/ch05-vcf-ac.dat`.

### `circuits/ch05-vcf.cir`

The header has the SVF block diagram and the transfer equations. The deck
checks the target response with an **RLC analog** of the second-order
low-pass, H = 1/(s²LC + sRC + 1). With R = 14.142 kΩ (series),
L = 1.5915 H (series) and C = 15.915 nF (shunt) it gives fn = 1 kHz and
Q = √(L/C)/R = 0.7071, so the `.AC DEC 40 20 20k` sweep crosses −3 dB at
1 kHz from a 0 dB passband. For the real module, build two LM13700
integrators and a TL074 summer from the Qucs-S library.

---

## Chapter 6 — VCA

### The OTA gain cell

An operational transconductance amplifier (LM13700/LM3080) outputs a
*current* proportional to its input voltage difference, with a
transconductance set by the bias current `Iabc`:

```
Iout = Iabc·tanh(Vd / 2VT)  ≈  gm·Vd,    gm = Iabc / (2VT)
```

Since gain ∝ Iabc, a CV-controlled current source on the Iabc pin makes a
VCA. The tanh limits the linear input range to a few tens of millivolts,
so the audio is attenuated (≈ ÷200) at the input and made up afterwards.
The LM13700's **linearizing diodes** predistort the input with an artanh,
which cancels the tanh and allows much larger signals. Its Darlington
buffers convert the output current back to a low-impedance voltage.

### `ota_vca_gain(cv, cv_max=5.0, g_max=1.0)`

The linear-CV law `gain = g_max·clamp(CV, 0, cv_max)/cv_max`, standing in
for an LM13700 with linearizing diodes and `Iabc ∝ CV`. It has no tanh,
no noise and no CV feedthrough. Those are THEORY.md §6.

### `chapter_6()`

Sweeps CV 0–5 V in 0.5 V steps and writes linear and dB gain to
`out/ch06-vca.dat`. Checks:

- gain rises monotonically (0.00, 0.10, …, 1.00)
- CV = 0 mutes and CV = 5 V is unity
- "dynamic range ≥ 60 dB". The reported 120.0 dB is the −120 dB clamp
  (`max(g, 1e-6)`) applied before taking the log of g = 0, so it is a
  *simulation floor*, not a property of the circuit. A real OTA VCA's
  range is set by noise at the top and CV feedthrough at the bottom;
  THEORY.md §6 budgets it.

### Headroom

Keep audio at or below ±5 V on ±12 V rails. That leaves ≈6.4 dB to the
op-amp swing limit. Soft clipping near the rails (the OTA's tanh,
diode clippers) is musical; hard transistor saturation and op-amp
rail-sticking usually are not.

### `circuits/ch06-vca.cir`

A behavioral VCA `BGAIN: V(out) = V(in)·V(cv)/5` with a 10 kΩ load. The
transient analysis (`.TRAN 1u 5m`) plays a 1 kHz, 1 V sine at CV = 2.5 V
and gives a 0.5 V output. The DC sweep (`.DC VCV 0 5 0.25`) uses VIN's DC
value of 1 V, so `V(out)` traces the gain law directly. For the
schematic, use the LM13700 macromodel with linearizing diodes biased and
a resistor from CV to the Iabc pin.

---

## Chapter 7 — LFO

### Same core, different scale

An LFO is the chapter 4 core with a larger timing capacitor or a smaller
charge current, covering about 0.05–30 Hz (9.2 octaves). Outputs are a
bipolar ±5 V triangle and square. At sub-audio rates new error terms
appear. A 20 s period at 1 µF needs only 1 µA of charge current, so
capacitor leakage and op-amp bias current, negligible in a VCO, skew the
duty cycle (THEORY.md §7). Use film capacitors, not electrolytics. The
natural extension is a sample-and-hold clocked by the square and fed with
noise, which gives stepped random CV.

### `chapter_7()`

Reuses `simulate_triangle_vco` at 0.1, 1, 10 and 20 Hz with a 1 kHz sample
rate (ample for sub-audio) and a duration of at least 5 cycles, then
measures with `measure_freq`. All four read back exactly (0.0 % error).
Writes `out/ch07-lfo-*.dat`, decimated to ≈2000 points.

### `circuits/ch07-lfo.cir`

A 1 Hz true triangle (`PULSE(-5 5 0 0.4999 0.4999 0.2m 1)`) and square,
with the same phase as chapter 4 (the triangle rises while the square is
high). `.TRAN 1m 5` shows five cycles. On the schematic, rebuild it as
integrator + Schmitt with a rate pot setting the charge current, and
verify that T = 1/f matches the I/C (or RC) design at both ends of the
pot.

---

## Chapter 8 — Patching the Voice

### `chapter_8()`

The full subtractive voice, 1 s at 44.1 kHz:

1. **VCO:** 220 Hz triangle (A3), ±1 V, from `simulate_triangle_vco`.
2. **VCF:** `svf_process` low-pass, fc = 800 Hz, Q = 1.2. The triangle's
   odd harmonics (1/n²) are cut further above 800 Hz.
3. **LFO → VCA:** a 4 Hz sine mapped to CV = 1…5 V, so
   `ota_vca_gain` swings 0.2…1.0 (tremolo).

Writes `out/ch08-voice.dat` (VCO, VCF, LFO and output, decimated ×10) and
**`out/voice.wav`**, normalized to full scale. Checks:

| Check | Measured |
|---|---|
| Output RMS > 0.05 | 0.402 |
| Envelope depth (10 ms block means) > 0.3 | 0.81 (ideal (1 − 0.2)/1 = 0.80) |
| Spectral peak within 30 Hz of 220 Hz | 215.3 Hz |

The 215.3 Hz is not a tuning error. A 4096-point FFT at 44.1 kHz has
10.77 Hz bins, and 220 Hz falls between bins 20 (215.3 Hz) and 21.
Parabolic interpolation of the log-magnitude around the peak recovers
220.07 Hz (THEORY.md §8). In the frequency domain the tremolo is
amplitude modulation: sidebands at 220 ± 4 Hz at m/2 = −9.54 dB relative
to the carrier.

### `circuits/ch08-voice.cir`

The patch as one behavioral deck: a 220 Hz ±1 V triangle (`VVCO`, PULSE),
a first-order RC low-pass (2 kΩ, 100 nF → 796 Hz) standing in for the
VCF, a 4 Hz ±1 V LFO, and a behavioral VCA with gain `(3 + 2·V(lfo))/5`,
the same 0.2…1.0 swing as `simulate.py`. Run `.TRAN 10u 1` (at least
0.5 s, so several LFO cycles show) and export V(out). In Qucs-S, either
put each module in a hierarchical subcircuit or use four sheets joined by
labelled nets. Natural next modules: an ADSR into the VCA and VCF CV, PWM
on the VCO, CV over resonance, and linear FM.

---

## Chapter 9 — Music-Scene Electronics

The same op-amps, transistors and filters turn up across music
electronics, but each scene has optimized for something different. Many
practical surprises come from moving signals *between* these worlds, so
knowing the conventions is engineering knowledge, not trivia.

### Four worlds, compared

| | Guitar amp / pedals | Eurorack | DJ mixer | Studio rack |
|---|---|---|---|---|
| Source | passive magnetic pickup (inductive, high-Z) | low-Z op-amp outputs | turntable cartridge (mV) and line players | line-level gear |
| Nominal level | ~0.1–1 V peak, varies widely | 10 Vpp (+13.2 dBu) | phono ≈ 5 mV; line −10 dBV / +4 dBu | +4 dBu (1.228 V rms), balanced |
| Input impedance | 1 MΩ (pedal/amp) | ≈100 kΩ | 47 kΩ phono; ~10 kΩ+ line | ≥10 kΩ bridging |
| Coupling | AC | **DC** (CV and audio share jacks) | AC | AC, balanced (XLR/TRS) |
| Power | 9 V pedals; high-voltage tube supplies in amps | ±12 V ribbon, red stripe = −12 V | internal ±15 V class | ±15…18 V internal; +24 dBu-class outputs |
| Distortion | a design goal (preamp, power stage, speaker) | per module: wavefolders, clipping | to be avoided; limiter on master | to be avoided, except "colour" units |
| Signature circuit | tube/diode clipping, tone stack | expo converter, OTA, SVF | RIAA phono preamp, crossfader, isolator EQ | balanced I/O, VCA compressors |

**Guitar amps and pedals.** The pickup is a coil of several henries with
kilohms of winding resistance. With the cable capacitance it forms a
resonant low-pass whose peak (typically 2–6 kHz) is part of the
instrument's voice. The 1 MΩ input exists to *not* damp that resonance.
Distortion is the product, and its character comes from the transfer
curve. Symmetric clipping (a diode pair, an overdriven differential
stage) produces odd harmonics only. Asymmetric clipping (a single-ended
triode stage biased off-centre) adds even harmonics, heard as "warmer".
Speaker and cabinet are a steep acoustic low-pass above ~5 kHz, which is
why direct-recorded distortion needs a cab simulator.

**Eurorack.** A module system built from the Doepfer A-100 format: 3U
panels (128.5 mm tall), widths in HP (5.08 mm), ±12 V on a 10- or 16-pin
ribbon. The defining choice is DC coupling with high levels. Any jack can
carry audio, an LFO or a pitch, so modules can patch into each other's
modulation inputs. The cost is headroom (≈6.4 dB to the rails, against
≈20 dB in studio gear) and the need for DC-offset care whenever you leave
the system.

**DJ mixers.** Two jobs dominate. The first is the **phono stage**: a
moving-magnet cartridge gives ~5 mV and the record is cut with the RIAA
pre-emphasis, so the preamp has ~40 dB of gain and the inverse RIAA curve
(time constants 3180/318/75 µs: +19.3 dB at 20 Hz, −19.6 dB at 20 kHz
relative to 1 kHz). The second is the **crossfader**: a *constant-power*
law (cos/sin) keeps two uncorrelated tracks at constant loudness through
the blend, while a sharp-cut curve is used for scratching. Many modern
mixers drive the audio through VCAs (or read the fader contactlessly), so
no audio passes through a worn wiper. That is a chapter 6 circuit in
another setting.

**Studio rack.** 19-inch rack, 1U = 44.45 mm. Signals are balanced
(differential drive and differential receive), which rejects hum picked
up on long cables by the receiver's common-mode rejection. Nominal level
is +4 dBu with clipping at +20…+28 dBu, so headroom is large. Classic
units (compressors, EQs, channel strips) contain the same blocks as this
course: a VCA compressor is a chapter 6 VCA whose CV comes from a
chapter 2 precision rectifier through an RC smoother.

### Moving signals between worlds

| From → to | Problem | Fix |
|---|---|---|
| Guitar → Eurorack | 100 kΩ input damps the pickup resonance; level ~20 dB low | 1 MΩ-input buffer + gain (an "instrument interface" module) |
| Eurorack → studio / DJ | +13 dBu nominal and DC offsets | ≈ −9…−21 dB pad, AC coupling, balanced driver |
| Line → Eurorack | level ~9–21 dB low; AC-coupled source | gain stage (an "input/preamp" module) |
| Eurorack → guitar pedal | pedals expect ~1 V and AC | −20 dB pad, AC coupling; mind the 9 V pedal's headroom |
| Turntable → anything | needs RIAA EQ and ~40 dB gain | a phono preamp; never a plain line input |

THEORY.md §9 computes the pickup-loading curves, crossfader laws, the
RIAA curve and the odd/even-harmonic distinction.

`chapter_9_10_markers()` writes `out/ch09-music-scene.txt` and
`out/ch10-bench.txt`, short pointers to this document, and records two
checks so that the scorecard covers all ten chapters. These checks are
always true: what they track is that the prose exists here.

---

## Chapter 10 — From Simulation to Bench

A clean simulation is necessary but not sufficient. This chapter lists
what changes between the models above and a module on a breadboard or
stripboard.

### Bill of materials for the voice (indicative)

| Function | Parts | Why these |
|---|---|---|
| Buffers, summers, integrators, Schmitt | TL072/TL074 (JFET input) | pA bias current (matters in integrators and the LFO), ≈3 MHz GBW, 13 V/µs |
| Expo converter | a monolithic matched NPN pair or array, 1 kΩ +3300…3500 ppm/K tempco resistor | Is matching sets offset; the shared die keeps both transistors at one temperature |
| VCF / VCA | LM13700 dual OTA | gm ∝ Iabc, linearizing diodes, on-chip buffers |
| Timing capacitors | film (polystyrene, polypropylene, C0G) | low drift and low dielectric absorption: pitch stability |
| Resistors | 1 % metal film | tolerance and tempco; the scale network in 0.1 % if possible |
| Trimmers | multiturn: tune (offset), scale (V/oct), HF track | Monte Carlo in THEORY.md §10 shows why each is needed |
| Power | 10-/16-pin shrouded header, series Schottky or polyfuse, 10 µF bulk + 100 nF per IC | reverse-polarity insurance; local decoupling |

### Macromodel and simulator pitfalls

- **Behavioral sources hide physics.** The B-sources in `circuits/` are
  exact functions: no temperature, no tanh, no bandwidth. Swap them for
  library macromodels (TL072, LM13700, BJT pair) before believing any
  tracking or distortion number.
- **Ill-posed netlists produce singular matrices.** A voltage source
  between a node and itself (an earlier version of `ch04-vco.cir` had
  `BFREQ 0 0`), a node connected only through capacitors (no DC path to
  ground), or two ideal voltage sources in parallel all make the MNA
  matrix singular. ngspice reports "singular matrix" or "timestep too
  small". THEORY.md §10 shows the rank deficiency directly.
- **Integration method.** SPICE's default trapezoidal rule does not damp
  stiff modes: with a step much larger than a fast time constant it
  produces sign-alternating "trap ringing". `.option method=gear`
  (backward-difference) damps it at the cost of some numerical damping
  of oscillators.
- **Oscillators must be kicked.** A perfectly symmetric relaxation or
  self-oscillating filter circuit can sit at its unstable equilibrium
  forever in simulation. Use `.ic` or a startup pulse; real circuits start
  from noise.
- **Timestep vs edges.** Comparator and Schmitt edges are fast. Limit the
  max step (`.tran` fourth argument) to well below the period, or the
  measured frequency jitters with the step.
- **Macromodel limits.** Op-amp macromodels model GBW, slew and output
  swing, but often not input-stage behaviour outside the common-mode
  range. TL07x parts can *phase-reverse* when an input nears V−, a classic
  comparator surprise. Check what a model includes before using it as a
  comparator.

### Bench procedure

1. **Power first.** Current-limited supply, check the rails at every IC
   pin, then insert ICs.
2. **Blocks before modules.** Build the chapter 2 blocks one at a time and
   check them with a scope against `out/ch02-*.dat`.
3. **Expo converter alone.** Measure Iout (via a transimpedance op-amp)
   over 5 octaves before connecting the core. Thermally couple the pair
   and the tempco resistor, and let it warm up before trimming.
4. **Trim in order.** Scale (V/oct) at two CVs, then offset (tune), then
   HF tracking at the top octave. Repeat, because the trims interact. The
   two-point solve in THEORY.md §10 is the bench procedure in
   closed form.
5. **Compare with the models.** Record frequency vs CV with a counter or
   tuner and plot cents error. The curve's shape tells you the cause: a
   constant offset is Is mismatch, a slope is scale or temperature, and a
   droop at the top is bulk resistance or comparator delay.

### Next steps

- [`python-audio/`](../python-audio/) implements the same oscillators,
  filters and LFOs digitally. Compare its aliasing-aware oscillators with
  the analog cores here.
- [`rust-embedded/`](../rust-embedded/) covers firmware patterns for
  driving these modules from a microcontroller: DAC-generated CVs,
  auto-tuning loops that measure frequency and correct the scale, and
  MIDI-to-CV.

---

## Code Map

| Function | Chapter | Purpose |
|---|---|---|
| `Check`, `check()` | all | scorecard record + PASS/FAIL print |
| `write_dat()` | all | columnar `.dat` export for Qucs-S comparison |
| `write_wav()` | 8 | int16 mono WAV export |
| `chapter_1()` | 1 | ideal buffer AC, Eurorack conventions |
| `chapter_2()` | 2 | summer, integrator, Schmitt, rectifier |
| `expo_current()` | 3 | `I0·2^(CV/V_scale)` |
| `chapter_3()` | 3 | doubling per volt, I0 |
| `simulate_triangle_vco()` | 4, 7, 8 | ideal triangle/square oscillator |
| `measure_freq()` | 4, 7 | zero-crossing frequency estimate |
| `chapter_4()` | 4 | 1 V/oct tracking, duty cycle |
| `svf_process()` | 5, 8 | Chamberlin SVF (LP, BP, HP) |
| `measure_ac_gain()` | 5 | steady-state LP gain at one frequency |
| `chapter_5()` | 5 | −3 dB, resonance, cutoff tracking |
| `ota_vca_gain()` | 6, 8 | linear-CV VCA law |
| `chapter_6()` | 6 | monotonic, mute/unity, DR |
| `chapter_7()` | 7 | LFO rates 0.1–20 Hz |
| `chapter_8()` | 8 | full voice, `out/voice.wav` |
| `chapter_9_10_markers()` | 9, 10 | prose markers |
| `main()` | — | runs all, prints scorecard, returns 0/1 |

`verify.py` calls `simulate.main()`. `run.sh` checks for NumPy, runs the
scorecard and, if `ngspice` or `qucsator` is on `PATH`, makes a best-effort
batch pass over `circuits/*.cir` (logs in `out/*-spice.*`). The Python
scorecard alone sets the exit status.

---

## Suggested Course Progression

| Stage | Chapters | Exercises to assign |
|---|---|---|
| Foundations | 1–2 | Add the TL072 GBW pole to `chapter_1` and check the 20 kHz phase; build the Schmitt on a breadboard and measure its thresholds |
| Pitch | 3–4 | Make `expo_current` temperature-dependent and plot cents error vs CV; add comparator delay to the VCO and fit the HF droop |
| Timbre | 5–6 | Sweep Q to self-oscillation; replace `ota_vca_gain` with the tanh OTA and measure HD3 vs input level |
| Voice | 7–8 | Add an ADSR into VCA and VCF CV; add linear FM from the LFO to the VCO |
| Context | 9–10 | Design an instrument-input module (1 MΩ, +20 dB); run a tolerance Monte Carlo and size the trimmers |
