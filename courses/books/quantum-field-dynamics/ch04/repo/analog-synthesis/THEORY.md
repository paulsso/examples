# Analog Electronics for Modular Synthesis — Theory

[DOCUMENTATION.md](DOCUMENTATION.md) is the course text. It covers what
each module does, how `simulate.py` models it, and what the netlists in
`circuits/` contain. This file is the **companion**. For each chapter it
gives the physics and mathematics under the teaching models: why the
laws hold, which invariants make them work, the second-order effects the
scorecard leaves out, and how production designs handle them.

Every worked example is in [`theory_examples.py`](theory_examples.py)
and every number below is copied from a real run of it. The numbers in
the exercise answers are computed and checked by its final example
(`chX`). Each example
asserts its own results, and `make theory` exits nonzero if any of them
fails. The file reuses `simulate.py` directly (`expo_current`,
`simulate_triangle_vco`, `measure_freq`, `svf_process`, `ota_vca_gain`)
and adds five abstractions, each an ABC with several implementations:

| Abstraction | Implementations | Used in |
|---|---|---|
| `Circuit`: complex-MNA AC solver that parses the R/L/C/V/E subset of `circuits/*.cir` | — (one solver; op-amp macromodel via `opamp()`) | §1, §2, §9, §10 |
| `LinearStepper`: one-step method for x′ = Ax + Bu | `ForwardEuler`, `BackwardEuler`, `Trapezoidal`, `SemiImplicitEuler`, `RK4`, `ExactExponential` | §5, §8, §10 |
| `Oscillator` | `PhaseVCO` (wraps the scorecard VCO), `RelaxationVCO` (event-driven integrator + Schmitt) | §4, §7 |
| `ExpoConverter` | `IdealExpo` (wraps `expo_current`), `BJTPairExpo` (Ebers–Moll, temperature, tempco, bulk R) | §3, §4 |
| `Transfer`: memoryless gain cell | `IdealVCA`, `OTA`, `LinearizedOTA`, `SymmetricClip`, `AsymmetricClip` | §6, §9 |

Constants: T₀ = 300 K, V_T = kT/q = 25.852 mV.

## Table of Contents

1. [Qucs-S workflow & Eurorack conventions](#1-qucs-s-workflow--eurorack-conventions)
2. [Op-amp building blocks](#2-op-amp-building-blocks)
3. [Exponential converter](#3-exponential-converter)
4. [VCO](#4-vco)
5. [VCF](#5-vcf)
6. [VCA](#6-vca)
7. [LFO](#7-lfo)
8. [Patching the voice](#8-patching-the-voice)
9. [Music-scene electronics](#9-music-scene-electronics)
10. [From simulation to bench](#10-from-simulation-to-bench)
- [Further reading](#further-reading)

---

## 1. Qucs-S Workflow & Eurorack Conventions

### Theory

**What a SPICE AC analysis is.** Linearize every device about the DC
operating point and replace d/dt by s = jω. Kirchhoff's current law at
each node, plus one constitutive equation for every element defined by a
voltage (sources, VCVS, and inductors in some formulations), gives
**modified nodal analysis** (MNA):

```
[ G + sC   B ] [ v ]   [ i_s ]
[   Bᵀ     D ] [ i ] = [ v_s ]
```

G holds conductance stamps (±1/R at the four (a,b) entries), C holds
capacitance stamps, and the B columns attach branch currents for voltage
sources. Solving the complex system at each frequency gives the transfer
function. An AC sweep is therefore a parametrized family of sparse
linear solves. Sparse LU on circuit matrices costs empirically about
O(n^1.2–1.5) per point, against O(n³) dense. `theory_examples.Circuit` is a 100-line
dense version of exactly this. It reads the R/L/C/V/E lines of the
course netlists, so the netlists can be checked without ngspice.

**Ideal vs finite-GBW op-amp.** A non-inverting amplifier with feedback
fraction β and open-loop gain A(s) has closed-loop gain

```
G(s) = A / (1 + Aβ) = (1/β) · 1/(1 + 1/(Aβ))
```

This is the standard negative-feedback result. The loop gain T = Aβ is
large, and the sensitivity of G to A is S = 1/(1+T). The ideal-op-amp
"golden rules" are the T → ∞ limit. Internally compensated op-amps are
dominant-pole, A(s) ≈ A₀/(1 + s/ω_p) with A₀ω_p = ω_t = 2π·GBW. For
A₀β ≫ 1,

```
G(s) ≈ (1/β) / (1 + s/(β ω_t))      →  f₋₃dB = β·GBW
phase(f) = −atan(f/(β·GBW))           →  gain-bandwidth is conserved
```

For a TL072 buffer (β = 1, GBW ≈ 3 MHz) the audio band is the far
low-frequency tail of a single-pole response. The 20 kHz phase lag is
−0.38°, which is why chapter 1 models the buffer as exactly flat. The
trade-off that matters in design is GBW/β: a ×10 stage keeps only 300 kHz
of bandwidth, and slew rate sets the **full-power bandwidth**
SR/(2πV_peak) = 13 V/µs / (2π·5 V) ≈ 414 kHz for Eurorack levels.

**Levels.** dBu is referenced to 0.7746 V rms (1 mW into 600 Ω) and dBV
to 1 V rms. A 10 Vpp sine is +13.19 dBu. Headroom is
20·log₁₀(V_swing/V_peak), and dynamic range is headroom plus SNR. With an
op-amp swing of about ±10.5 V on ±12 V rails, Eurorack has 6.4 dB of
headroom, far less than studio gear (see §9).

### Worked examples

```python
# ex 1.2 — the course netlist through the MNA solver
c = Circuit.from_netlist((CIRCUITS / "ch01-buffer.cir").read_text())
g = c.h("vout", 1000.0, ref="vin")

# ex 1.3 — single-pole op-amp macromodel, A0 = 2e5, GBW = 3 MHz
buf = Circuit().V("VIN", "in", "0", 1).opamp("U1", "in", "out", "out", a0, gbw).R("RL", "out", "0", 10e3)
f_buf = f_minus3db(lambda f: buf.h("out", f), 10.0, 1e8)
```

```
== ch1.1 Eurorack levels in dBu/dBV and rail headroom ==
  10 Vpp sine: 3.536 V rms = +13.19 dBu = +10.97 dBV
  pro line +4 dBu = 1.228 V rms → Eurorack is 9.19 dB hotter
  consumer −10 dBV = 0.316 V rms → Eurorack is 20.97 dB hotter
  headroom to ±10.5 V swing: 6.44 dB (clip at +19.63 dBu)
== ch1.2 ch01-buffer.cir through the MNA solver ==
  elements: ['VDD', 'VSS', 'VIN', 'EOP', 'ROUT', 'RLOAD']  skipped: []
  |Vout/Vin| = 1 − 1.000e-06  (-8.69e-06 dB), phase 0.0e+00°
== ch1.3 finite-GBW op-amp: buffer and ×10 bandwidth ==
  buffer:  f−3dB = 3.0000 MHz (β·GBW = 3.0 MHz)
  ×10 amp: f−3dB = 300.02 kHz (β·GBW = 300 kHz)
  buffer @ 20 kHz: -2.36e-04 dB, phase -0.382°
```

The ×10 result is 300.02 kHz rather than 300.00 because the exact
bandwidth is ω_p(1 + A₀β), not β·ω_t.

### Exercises

1. Derive the full-power bandwidth from slew rate and show that, for a
   5 V-peak sine, a TL072 is slew-limited before it is GBW-limited only
   above ≈414 kHz.
2. Add a second pole at 10 MHz to `opamp()` and find the β at which the
   buffer's phase margin drops below 45°.
3. Show that dBu and dBV differ by a constant and compute it.

<details><summary>Hints / answers</summary>

1. dV/dt of V_p·sin ωt peaks at ωV_p. Setting ωV_p = SR gives
   f = SR/(2πV_p) = 413.8 kHz. That is far above audio, but a 100 kHz
   square-wave sync edge will slew.
2. Phase margin = 180° − 90° − atan(f_c/10 MHz) at the crossover
   f_c ≈ β·GBW. For 45° you need f_c = 10 MHz, which is out of reach for
   β ≤ 1. The buffer (the worst case) has 73.3° of margin.
3. 20·log₁₀(1/0.7746) = 2.22 dB, so dBV = dBu − 2.22.

</details>

### Test sketch

```python
def test_buffer_netlist_is_unity():
    c = Circuit.from_netlist(read("circuits/ch01-buffer.cir"))
    assert abs(abs(c.h("vout", 1e3, ref="vin")) - 1) < 1e-5

def test_bandwidth_is_beta_gbw():
    for beta in (1, 0.1):
        amp = noninverting(beta, a0=2e5, gbw=3e6)
        assert f_minus3db(amp) == approx(beta * 3e6, rel=2e-3)
```

---

## 2. Op-Amp Building Blocks

### Theory

**Noise gain.** For an inverting summer with N equal inputs and Rf = R,
the op-amp sees a feedback fraction β = R_par/(R_par + Rf), where R_par
is all the input resistors in parallel. So 1/β = 1 + N, called the
*noise gain*, while the signal gain per input stays −1. Every
loop-gain-limited error (gain error, bandwidth, offset amplification)
scales with 1 + N, not with the signal gain:

```
Vout = −ΣVᵢ · 1/(1 + (1+N)/A₀)
```

An eight-input mixer has three times the gain error and a third of the
bandwidth of a two-input one.

**Integrator.** Ideally H = −1/(sRC). With a finite-gain single-pole
op-amp,

```
H(s) = −(1/sRC) · 1 / (1 + (1 + 1/sRC)/A(s))
```

There are two regimes. **(a) Low frequency.** A(s) → A₀, so the DC gain
is A₀ instead of ∞, and the integrator is *leaky* with a pole at
1/(2πA₀RC) = 7.96 mHz for R = 10 kΩ, C = 10 nF, A₀ = 2·10⁵. Above about
10× that frequency it is a good integrator. **(b) High frequency.** The
noise gain 1 + 1/(sRC) → 1, so the loop gain is just A(s) ≈ ω_t/s, which
gives a near-constant magnitude error 1/(1 + ω_u/ω_t) (ω_u = 1/RC, the
integrator's unity-gain frequency) and an excess phase lag of about
−atan(f/GBW). In a VCO the excess phase delays the reversal, an effect
of the same kind as the comparator delay in §4.

**Schmitt trigger as a bistable system.** With positive feedback the
circuit has two stable states (±Vsat) and an unstable one at V₊ = 0. The
input moves the switching point to ±Vsat·R1/Rf. It is a
hysteresis-loop comparator, the electrical counterpart of a ferromagnet's
B–H loop or a first-order phase transition with a metastable region.
Noise of rms σ on a slowly rising input crosses a plain comparator's
threshold many times (the number of crossings follows Rice's formula),
but a hysteresis band wider than a few σ allows exactly one transition.

**Precision rectifier.** The diode drop sits inside the loop, so the
static error is V_d/A₀. The dynamic error is the slew time 2V_d/SR when
the op-amp output jumps across the dead band at each zero crossing.

### Worked examples

```python
# ex 2.2 — integrator with A0 = 2e5, GBW = 3 MHz
c = Circuit().V("VIN","in","0",1).R("R","in","n",R).C("C","n","out",C).opamp("U1","0","n","out",a0,gbw)
hreal = c.h("out", f);  hid = -1/(2j*math.pi*f*R*C)
```

```
== ch2.1 inverting summer: noise gain with finite A0 ==
  2 inputs: Vout = -1.9999700 V (ideal −2), noise gain 3, error -15.0 ppm (predicted -15.0)
  8 inputs: Vout = -1.9999100 V (ideal −2), noise gain 9, error -45.0 ppm (predicted -45.0)
== ch2.2 integrator: leaky pole at 1/(A0·RC), excess phase near GBW ==
  f (Hz)      |H|/|ideal| (dB)   phase err (°)
  0.001             -18.0839       +82.8337
  0.008              -2.9897       +44.8330
  1                  -0.0049        +0.4557
  1591.55            -0.0047        -0.0301
  20000              -0.0048        -0.3817
  300000             -0.0478        -5.7076
  leak corner 1/(2π·A0·RC) = 7.96 mHz; unity-gain f = 1/(2πRC) = 1591.55 Hz
== ch2.3 Schmitt hysteresis vs comparator chatter on a noisy ramp ==
  plain comparator: 53 output transitions; Schmitt ±100 mV: 1
== ch2.4 precision rectifier: dead zone and slew recovery ==
  dead zone Vd/A0 = 3.0 µV (plain diode: 600 mV)
  slew recovery 2Vd/SR = 92 ns → 0.37% of a 20 kHz period is glitch
```

The midband magnitude error (−0.0047 dB) is 20·log₁₀(1/(1 + f_u/GBW))
with f_u/GBW = 1591.55/3·10⁶. The phase error at 300 kHz matches
−atan(0.1) = −5.71°.

### Exercises

1. A 4-input CV mixer uses a TL072 with an input offset of 3 mV. What
   output offset results, and in cents if it feeds a 1 V/oct input?
2. Find the frequency at which the integrator's phase error from leak
   (+) and from GBW (−) cancel.
3. Prove that a Schmitt trigger driven by a triangle of amplitude V_A
   switches only if V_A > Vsat·R1/Rf, and find the output duty cycle
   when the triangle has a DC offset.

<details><summary>Hints / answers</summary>

1. Offset × noise gain = 3 mV × 5 = 15 mV, which is 18 cents. This is
   why precision VCO CV mixers use low-offset op-amps or an offset trim.
2. atan(f_leak/f) = atan(f/GBW) gives f = √(f_leak·GBW) = 154.5 Hz, the
   geometric mean.
3. A switch requires crossing both thresholds. With offset V_o the time
   spent above the upper threshold rises, and the duty cycle is
   ½ + V_o/(2V_A) for |V_o| < V_A − V_th.

</details>

### Test sketch

```python
def test_summer_error_scales_with_noise_gain():
    for n in (2, 8):
        assert summer(n, a0=2e5) == approx(-2 / (1 + (1 + n) / 2e5), abs=1e-6)

def test_integrator_leak_corner():
    h = integrator_tf(R=10e3, C=10e-9, a0=2e5)
    assert db(abs(h(7.96e-3) / ideal(7.96e-3))) == approx(-3.0, abs=0.1)

def test_schmitt_kills_chatter():
    assert transitions(noisy_ramp(seed=1), hysteresis=0.1) == 1
```

---

## 3. Exponential Converter

### Theory

**Ebers–Moll.** In forward-active operation (V_BC < 0), the transport
model reduces to I_C = I_S(e^{V_BE/V_T} − 1) ≈ I_S e^{V_BE/V_T}. The
exponential is the Boltzmann factor: carriers injected over the
emitter–base barrier follow a Maxwell–Boltzmann distribution, so the
fraction with enough energy to cross a barrier lowered by qV_BE scales as
exp(qV_BE/kT). The converter is a thermometer whose readout happens to be
musically useful.

**The pair cancels I_S, not V_T.** For two transistors with a shared
emitter node,

```
I₂/I₁ = (I_S2/I_S1) · exp((V_BE2 − V_BE1)/V_T)
```

I_S ∝ T^{3+γ}·exp(−E_g/kT) roughly doubles every 5 K. It cancels in the
ratio, and a mismatch m = I_S2/I_S1 becomes a *constant* offset of
1200·log₂(m) cents, removed by the tune knob. V_T does not cancel. If the
base drive is ΔV = k·CV with k fixed, the octaves-per-volt are
k/(V_T ln2) ∝ 1/T, and at n octaves from the reference the error is

```
ε(n, T) = 1200 · n · (T₀/T − 1)  cents      (≈ −0.333 %/K, i.e. −4 cents/K at 1 octave)
```

**Tempco compensation.** Make k ∝ T. A resistor with temperature
coefficient α = 1/T₀ (3333 ppm/K at 300 K, 3354 ppm/K at 25 °C) in the
gain-setting position cancels exactly, because both R(T) and V_T(T) are
linear in T. In a real divider Ra : Rt, where only Rt is tempco, the
sensitivity is diluted: d ln k/dT = α·Ra/(Ra + Rt). The first-order
condition becomes

```
α_opt = (1 + Ra/Rt) / (Ra/Rt · T₀)
```

which is 3457 ppm/K for Ra/Rt = 27. This is why commercial expo designs
use 3500 ppm/K parts as well as 3300.

**Bulk resistance.** Ohmic emitter and base resistance r adds I·r to each
V_BE. The converter then solves V_T·ln(I/I_ref) + r(I − I_ref) = k·CV,
an implicit equation (`BJTPairExpo` uses Newton on x = ln(I/I_ref), which
converges monotonically because the residual is convex). The first-order
error is −1200·r·ΔI/(V_T ln2) cents. It grows *linearly in current*, so
the top octaves go flat. The classic fix feeds a voltage proportional to
I_out back into the CV summer (a "high-frequency track" trim). That is
the same remedy as for the comparator delay in §4.

### Worked examples

```python
ideal = BJTPairExpo();  mism = BJTPairExpo(is_ratio=1.05)
BJTPairExpo(alpha=3500e-6, ra_over_rt=27).error_cents(5.0, T0 + 10)
BJTPairExpo(i_ref=1e-6, r_bulk=1.0).error_cents(cv)
```

```
== ch3.1 matched pair: Is cancels; Is mismatch is a pure pitch offset ==
  ideal pair error @ CV 0..5: [0.0, 0.0, 0.0, 0.0, -0.0, 0.0] cents
  Is2/Is1 = 1.05 → offset 84.47 cents at every CV (1200·log2 1.05 = 84.47)
== ch3.2 temperature: VT = kT/q and tempco compensation ==
  VT(300 K) = 25.852 mV; VT·ln2 = 17.919 mV/oct; dVT/VT/dT = 3333 ppm/K
  error at CV = 5 V (5 octaves up), ΔT = +10 K:
    fixed resistors               -193.548 cents
    ideal 1/T0 leg (Rt ≪ Ra)        +0.000 cents
    3300 ppm/K, Ra/Rt = 27          -8.996 cents
    3500 ppm/K, Ra/Rt = 27          +2.175 cents
    3457 ppm/K, Ra/Rt = 27          -0.239 cents
== ch3.3 bulk resistance flattens the top octaves ==
  CV   Iout        error (Newton)   first-order −1200·r(I−Iref)/(VT ln2)
  5       31.96 µA       -2.07 cents        -2.08 cents
  8      253.51 µA      -16.91 cents       -17.08 cents
  10     985.73 µA      -65.94 cents       -68.51 cents
```

The −0.239 cent residual at the "optimal" α is second order. The divider
is a rational function of T and V_T is linear, so only the slope can be
matched.

### Exercises

1. The two transistors of the pair differ in temperature by 0.1 K, with
   the die at 300 K. What offset results, in cents? (Hint: the I_S ratio
   changes.)
2. Show that 1 Ω of bulk resistance at 1 mA corresponds to ≈ 67 cents
   and that the error doubles per octave of current.
3. Why does the error of the uncompensated converter grow with n, the
   distance from the reference CV, rather than being a constant offset?

<details><summary>Hints / answers</summary>

1. d ln I_S/dT ≈ (3 + E_g/(kT))/T = 0.1544 /K for silicon (E_g = 1.12 eV),
   so a 0.1 K gradient shifts the I_S ratio by 1.56 %, which is 26.7 cents. This is
   why monolithic pairs (one die) and thermal coupling matter more than
   the tempco resistor.
2. r·I/(V_T ln2) = 1 mV/17.92 mV = 0.0558 octave = 66.97 cents. The error
   is linear in I, which doubles per octave.
3. V_T only scales the exponent, so the error is proportional to the
   exponent ΔV/V_T, which is zero at the reference point.

</details>

### Test sketch

```python
def test_is_mismatch_is_pure_offset():
    e = BJTPairExpo(is_ratio=1.05)
    offs = [e.error_cents(cv) for cv in range(6)]
    assert max(offs) - min(offs) < 1e-9

@pytest.mark.parametrize("dT", [-10, 5, 20])
def test_uncompensated_drift_law(dT):
    assert BJTPairExpo().error_cents(5, T0 + dT) == approx(6000 * (T0 / (T0 + dT) - 1))

def test_simulate_expo_doubles_per_volt():   # regression test for the v_scale bug
    assert sim.expo_current(1.0) / sim.expo_current(0.0) == approx(2.0, rel=1e-12)
```

---

## 4. VCO

### Theory

**Period of the integrator + Schmitt relaxation oscillator.** In voltage
mode, the integrator is fed ±Vsat through R, so the ramp slope is
s = Vsat/(RC). The Schmitt thresholds are ±V_th = ±Vsat·R1/Rf. Each half
cycle sweeps 2V_th:

```
T = 2 · (2 V_th / s) = 4 R C · R1/Rf          (Vsat cancels)
```

The cancellation is the design's key invariant. Rail and saturation
voltage drift (temperature, load) do not move the pitch, because the
same Vsat sets both slope and threshold. In current mode (expo current I
into C) the frequency is f = I/(4C·V_th). That is linear in I, so it is
exponential in CV.

**Comparator delay.** If the Schmitt (and the current-steering switch)
reverse the ramp τ after the threshold crossing, the ramp overshoots by
s·τ at each turn. Then

```
T = 4V_th/s + 4τ      →   f = f_i / (1 + 4τ f_i),   error = −1200·log₂(1 + 4τf) cents
```

This is a fixed *time* cost per cycle. It is negligible at low pitch and
dominant at high pitch. Expanding, the needed correction is
ΔCV ≈ 4τf/ln2 = κ·I with κ = τ/(ln2·C·V_th). It is **linear in the expo
current**, the same functional form as the bulk-resistance error in §3,
so one resistor feeding a voltage ∝ I_out back into the CV summer trims
both. The fixed point I = I₀·2^{CV + κI} is a contraction while
κ·I·ln2 < 1. The residual is second order: x/ln2 − log₂(1 + x) with
x = 4τf.

**Spectra.** The continuous triangle has odd harmonics with amplitude
8/(π²n²) (−12 dB/octave), and the square 4/(πn) (−6 dB/octave). The
scorecard renders them by sampling a *periodic* function. The DFT of a
sampled periodic signal is the continuous Fourier series **folded**
(aliased) about multiples of the sample rate. With P samples per period,
the exact DFT ratios are [sin(π/P)/sin(3π/P)]^p (p = 2 for the triangle,
1 for the square), not 1/3^p. The difference is the aliased energy. It
is small for the triangle and audible for a naive square at high pitch,
which is why the digital course (`python-audio`) uses band-limited
oscillators.

### Worked examples

```python
osc = RelaxationVCO.from_opamp(R=100e3, C=10e-9, R1=10e3, Rf=20e3, vsat=vsat)
t, tri, _ = osc.render(0.1, 1e6);  f_meas = sim.measure_freq(t, tri)

tau = 20.0 / 13e6                           # ±10 V swing at 13 V/µs
f_raw = 1 / RelaxationVCO.from_current(expo.current(cv), C, vth, tau).period()
```

```
== ch4.1 relaxation period T = 4RC·R1/Rf, independent of Vsat ==
  Vsat = 10.0 V: event period 2.000000 ms, sampled f = 500.000 Hz (predicted 500.000)
  Vsat = 11.0 V: event period 2.000000 ms, sampled f = 500.000 Hz (predicted 500.000)
== ch4.2 comparator delay → HF tracking error; current feedforward trims it ==
  τd = 1.54 µs, I(CV=0) = 5.50 µA, κ = 44.4 V/A
  CV  target Hz   error (cents)   with feedforward ΔCV = κ·I
  0        27.5        -0.29        +0.000
  3       220.0        -2.34        +0.002
  6      1760.0       -18.65        +0.103
  9     14080.0      -143.86        +7.397
== ch4.3 triangle and square spectra of the sampled scorecard VCO ==
  triangle: h3/h1 = 0.11129 (continuous 1/9 = 0.11111, sampled-periodic 0.11129); h5/h1 = 0.04019
  square  : h3/h1 = 0.33360 (continuous 1/3 = 0.33333, sampled-periodic 0.33360); h5/h1 = 0.20048
```

`RelaxationVCO` is event-driven: it walks breakpoints exactly (ramp to
threshold, then τ more) and interpolates onto the sample grid. The
period it measures is therefore independent of the closed-form
`nominal_hz()`, and the assertion compares the two.

### Exercises

1. Derive T for unequal up/down slopes s_u, s_d with delay τ. Check it
   against `RelaxationVCO.nominal_hz`.
2. A sawtooth core resets in a fixed time t_r instead of ramping down.
   What tracking error does that give, and how does it compare with a
   triangle core with τ = t_r/4?
3. Why does an integrator's finite-GBW excess phase (§2) act like a
   comparator delay? Estimate its equivalent τ.

<details><summary>Hints / answers</summary>

1. Rising: from −(V_th + s_dτ) to V_th + s_uτ takes (2V_th + s_dτ)/s_u + τ.
   Falling is symmetric. Sum both.
2. T = T_ramp + t_r gives an error of −1200·log₂(1 + t_r·f). This equals
   the triangle with 4τ = t_r, so the same feedforward trim applies.
3. A phase lag φ at the fundamental is a time delay φ/ω. With
   φ ≈ f/GBW, τ_eq ≈ 1/(2π·GBW) ≈ 53 ns for a TL072. That is small next
   to slew-limited switching.

</details>

### Test sketch

```python
@given(vsat=floats(5, 13))
def test_period_independent_of_vsat(vsat):
    assert RelaxationVCO.from_opamp(100e3, 10e-9, 10e3, 20e3, vsat).period() == approx(2e-3)

def test_delay_error_law():
    for f in (27.5, 14080):
        assert tracking_error(f, tau=1.54e-6) == approx(-1200 * log2(1 + 4 * 1.54e-6 * f))

def test_event_sim_matches_closed_form():
    o = RelaxationVCO(s_up=3e3, s_down=5e3, vth=5, delay=2e-6)
    assert o.period() == approx(1 / o.nominal_hz(), rel=1e-12)
```

---

## 5. VCF

### Theory

**Transfer functions.** From HP = In − LP − BP/Q, BP = (ω_c/s)HP and
LP = (ω_c/s)BP:

```
H_LP = ω_c²/D,   H_BP = s ω_c/D,   H_HP = s²/D,   D = s² + s ω_c/Q + ω_c²
H_LP + H_BP/Q + H_HP = 1            (the summer's identity: a free notch = LP + HP)
```

At s = jω_c, |H_LP| = |H_BP| = |H_HP| = Q. So Q = 1/√2 puts the LP −3 dB
point exactly at f_c (Butterworth), and the band-pass peak gain equals Q.
The scorecard's 8.00 at Q = 8 is that identity.

**The loop is a damped harmonic oscillator.** With no input,
q = LP and p = BP/ω_c satisfy

```
q̈ + (ω_c/Q) q̇ + ω_c² q = 0     ⇔     H = ½(p² + ω_c² q²) with friction γ = ω_c/Q
```

Energy decays as e^{−γt}, and the amplitude decays with τ = 2Q/ω_c. The
ringing frequency is ω_c√(1 − 1/4Q²). Q is ω_c times stored energy over
power lost: the same definition used for an LC tank, a cavity or a
mechanical resonator. In quantum optics a damped mode with Lindblad decay
rate γ has ⟨â⟩ obeying exactly this first-moment equation, with amplitude
decay γ/2. "Q" in a filter and "Q" in a cavity are the same number. As
1/Q → 0 the poles reach the jω axis and the filter self-oscillates. Real
SVFs set the amplitude with the OTA's tanh, which makes the resonance a
Van der Pol-like limit cycle. Pushing 1/Q negative gives growth until
that nonlinearity clamps it.

**Chamberlin = symplectic Euler.** `svf_process` updates bp first and
then lp from the *new* bp. That is a Gauss–Seidel split of
x′ = Ax: (I − hL)x⁺ = (I + h(D+U))x + hBu, where L is the strictly lower
part of A. For the undamped loop (state (bp, lp), ωh = f):

```
M = [[1, −f], [f, 1 − f²]],   det M = 1   (area-preserving ⇒ |λ| = 1 for f < 2)
tr M = 2 − f² = 2 cos θ   ⇒   θ = 2·asin(f/2)
```

So the tuning formula f = 2 sin(πf_c/sr) gives θ = 2πf_c/sr *exactly*.
The Chamberlin tuning law is the inverse of the method's own frequency
warping. The map also conserves a modified ("shadow") Hamiltonian, which
you can verify by expanding MᵀQM = Q:

```
I(lp, bp) = lp² + bp² − f·lp·bp
```

That is why the filter can ring forever at Q → ∞ without numerical gain
or loss, while forward Euler (|λ| = √(1+f²) > 1) diverges and backward
Euler damps. With damping, det M = 1 − f/Q, so the discrete decay is
τ = −2/(sr·ln(1 − f/Q)), slightly shorter than 2Q/ω_c. Production DSP
filters often use the trapezoidal ("zero-delay feedback", TPT) form
instead. It is also energy-neutral, has no f < 2 stability limit, and
pre-warps with tan instead of sin.

**kT/C noise.** The resistor that sets an RC integrator's time constant
has Johnson noise 4kTR. Integrated through |H|² = 1/(1 + (ωRC)²) it
gives ⟨v²⟩ = kT/C, *independent of R*. This is equipartition, ½C⟨v²⟩ =
½kT, for the capacitor's one quadratic degree of freedom. It is the
fluctuation–dissipation theorem in its simplest form. An OTA-C filter's
capacitors set a floor that no choice of resistor can lower.

**OTA-C cutoff.** With integrator capacitor C and input attenuation a,
ω_c = a·g_m/C = a·I_abc/(2V_T C). The cutoff is ∝ I_abc, so the expo
converter of §3 gives 1 V/oct cutoff tracking. It also inherits a 1/T
drift through g_m, which the expo's tempco compensation partly offsets.

### Worked examples

```python
A, B, f = svf_state_space(1000.0, q, 48_000)        # A = f·[[-1/Q, -1], [1, 0]]
st = SemiImplicitEuler().run(A, B, 1.0, x)          # == sim.svf_process(x, ...)
for st in STEPPERS: M, _ = st.discretize(A, B, 1.0) # spectral radius + tuning
```

```
== ch5.1 simulate.svf_process is semi-implicit Euler on the 2-integrator loop ==
  Q = 0.707: max |stepper − svf_process| = 6.11e-16
  Q = 8.000: max |stepper − svf_process| = 9.21e-15
== ch5.2 undamped loop under six integrators: |λ| and tuning at 1 kHz / 48 kHz ==
  f = 2·sin(π·fc/sr) = 0.130806
  method                      |λ|          freq (Hz)    energy change over 1 s
  forward Euler               1.008518853    993.6447    +3536.660 dB
  backward Euler              0.991553105    993.6447    -3536.660 dB
  trapezoidal                 1.000000000    997.8650       +0.000 dB
  semi-implicit (Chamberlin)  1.000000000   1000.0000       +0.000 dB
  RK4                         0.999999965    999.2838       -0.014 dB
  exact exp(hA)               1.000000000    999.2862       -0.000 dB
== ch5.3 Chamberlin's conserved quadratic form lp² + bp² − f·lp·bp ==
  invariant after 10⁶ steps: 1.000000000065 (start 1.000000000000)
  naive energy lp²+bp² over one cycle: 0.938752 … 1.069839 (± f/2 = ±0.065403)
== ch5.4 exact discrete response vs the scorecard's coarse sweep ==
  fc = 1000: exact LP −3 dB at 999.8 Hz; |LP(fc)| = 0.7070; |BP(fc)| = 0.7070
  fc = 2000: exact LP −3 dB at 1999.6 Hz; |LP(fc)| = 0.7070; |BP(fc)| = 0.7070
  scorecard grid neighbours of 1 kHz: 942.7, 1079.8 Hz → it reports 943
  exact cutoff ratio 2k/1k: 2.0000 (scorecard: 2.26, grid-limited)
  Q = 8: |BP(fc)| = 8.0000  (continuous theory: Q)
== ch5.5 damped oscillator: ringing decays with τ = 2Q/ω0 ==
  τ continuous 2Q/ω0 = 2.5465 ms; from eig(M) = 2.5274 ms; fit to impulse peaks = 2.5275 ms
  energy decay rate γ = ω0/Q = 785.4 s⁻¹; ringing at 998.04 Hz (ω0·√(1−1/4Q²))
== ch5.6 kT/C: integrated Johnson noise across C is independent of R ==
  R =     1 kΩ: ∫4kTR|H|² df → 2.0352 µV rms
  R =    10 kΩ: ∫4kTR|H|² df → 2.0352 µV rms
  R =   100 kΩ: ∫4kTR|H|² df → 2.0352 µV rms
  √(kT/C) at 1 nF = 2.0352 µV; ½C⟨v²⟩ = ½kT (equipartition)
== ch5.7 OTA-C integrator: Iabc for a 1 kHz cutoff and its 1/T drift ==
  ωc = att·gm/C, gm = Iabc/2VT → Iabc = 32.49 µA (C = 1 nF, input ÷100)
  at fixed Iabc, +10 K moves fc by -56.77 cents (gm ∝ 1/T)
```

The exact discrete response uses H(z) = z(zI − M)⁻¹N, because the
filter outputs the *updated* state. It shows the Chamberlin filter's
−3 dB point at 999.8 Hz. The scorecard's 943 Hz and its 2.26 tracking
ratio come entirely from its 40-point measurement grid.

### Exercises

1. Prove that the Chamberlin map with damping has det M = 1 − f/Q and
   derive its stability limit in (f, Q).
2. Combine the three outputs into an all-pass and write its phase
   response.
3. A 100 pF integrator capacitor in an OTA-C filter: compute √(kT/C) and
   compare with a 10 Vpp signal after ÷100 attenuation.
4. With trapezoidal integration, what pre-warp makes the undamped loop
   ring at exactly f_c?

<details><summary>Hints / answers</summary>

1. det(P) = 1 and det(I + hR) = 1 − f/Q. The characteristic polynomial
   is λ² − (2 − f/Q − f²)λ + (1 − f/Q). Jury's conditions give
   f² + 2f/Q < 4. The clamps in `svf_process` (f_c ≤ sr/4, Q ≥ 0.5)
   are necessary but not sufficient: at Q = 0.5 the limit is
   f_c < 0.1359·sr, and at f_c = sr/4 (f = √2) the filter needs Q > √2.
2. H_AP = LP − BP/Q + HP = (s² − sω_c/Q + ω_c²)/D = 1 − 2H_BP/Q. The
   numerator is the conjugate of D on the jω axis, so |H_AP| = 1 and the
   phase is −2·atan2((ω_c/Q)ω, ω_c² − ω²).
3. √(kT/C) = 6.436 µV against 35.4 mV rms, which is 74.8 dB. The
   capacitor alone caps SNR well below 16-bit audio.
4. θ = 2·atan(f/2) = 2πf_c/sr ⇒ f = 2·tan(πf_c/sr): the bilinear pre-warp.

</details>

### Test sketch

```python
def test_chamberlin_is_semi_implicit_euler():
    x = rng.normal(size=4000)
    lp, bp, _ = sim.svf_process(x, 48e3, 1e3, 8)
    st = SemiImplicitEuler().run(*svf_state_space(1e3, 8, 48e3)[:2], 1.0, x)
    assert np.allclose(st[:, 1], lp, atol=1e-9) and np.allclose(st[:, 0], bp, atol=1e-9)

def test_shadow_energy_conserved():
    M = undamped_chamberlin(f=0.13)
    assert invariant(np.linalg.matrix_power(M, 10**6) @ x0) == approx(invariant(x0), abs=1e-8)

def test_bp_peak_equals_q():
    for q in (0.707, 2, 8):
        assert abs(svf_response(1e3, q, 48e3, [1e3], tap=0)[0]) == approx(q, rel=1e-3)
```

---

## 6. VCA

### Theory

**OTA transconductance.** A BJT differential pair with tail current
I_abc splits it as I₁,₂ = I_abc/(1 + e^{∓V_d/V_T}). The current mirrors
output the difference:

```
I_out = I_abc · tanh(V_d / 2V_T),     g_m = ∂I_out/∂V_d|₀ = I_abc / (2V_T)
```

Gain is linear in I_abc, which makes the OTA a two-quadrant multiplier
and hence a VCA. The tanh is the same Fermi-like function that appears
in a two-level system's thermal polarization. It is odd, so it produces
only odd harmonics. With x = V̂/(2V_T) and sin³θ = (3 sin θ − sin 3θ)/4:

```
HD3 ≈ x²/12       (0.31 % at 10 mV peak, 1.2 % at 20 mV)
```

**Linearizing diodes.** Drive the input as a *current* i into a diode
pair biased at I_D. The diode voltage is V_d = 2V_T·artanh(2i/I_D),
and tanh∘artanh = id, so I_out = (2I_abc/I_D)·i exactly, for |2i| < I_D.
This is Gilbert's translinear principle. The cancellation requires equal
V_T, which means equal temperature: a 3 K difference between the diodes
and the pair leaves a residual distortion.

**Noise and the SINAD optimum.** Two physical floors apply. Johnson noise
of a resistor is v_n² = 4kTRB. Shot noise of a DC current is
i_n² = 2qIB. Referred to the OTA input, the pair's shot noise is
2V_T√(2qB/I_abc). With an input-referred noise N (rms) and HD3 amplitude
c·A³ (c = 1/(12(2V_T)²)), the signal-to-noise-and-distortion ratio is

```
SINAD(A) = (A/√2) / √(N² + (cA³)²/2)
dSINAD/dA = 0  ⇒  A* = (N/c)^{1/3},  D_rms* = N/√2,  SINAD* = A*/(√3·N)
```

At the optimum, distortion equals noise over √2. Above it, the cube law
wins. The OTA's input node is therefore where the module's dynamic range
is decided, not the ±5 V audio path. The same structure (a polynomial
distortion against a constant floor) sets the optimum drive level of RF
mixers and the intercept-point arithmetic of receivers.

**What the scorecard's 120 dB means.** `chapter_6` computes
20·log₁₀(max(g, 10⁻⁶)) and g(0) = 0, so the "dynamic range" is the clamp.
A real VCA's floor is CV feedthrough (I_abc mismatch makes the output
move with CV even with no audio) plus the noise above.

### Worked examples

```python
ota = OTA(i_abc=1e-3);  hs = harmonics(ota, a)            # FFT on exact bins
lin = LinearizedOTA(i_abc=1e-3, i_d=1e-3, r_in=10e3)      # tanh(artanh(.)) = id
n_shot = shot_irms(i_abc, bw) / OTA(i_abc).gm()
```

```
== ch6.1 OTA gm = Iabc/2VT and tanh third harmonic; diode linearization ==
  gm numeric 19.3409 mS vs Iabc/2VT 19.3409 mS
  input peak   HD3 (FFT)    x²/12 (small-signal)
      5 mV     0.0777 %     0.0779 %
     10 mV     0.3088 %     0.3117 %
     20 mV     1.2020 %     1.2469 %
     50 mV     6.3305 %     7.7931 %
  scorecard IdealVCA(CV=2.5 V): gain 0.500, HD3 8.5e-17 (no physics, no distortion)
  linearized, 4 V into 10 kΩ: HD3 = 7.03e-15 %; diodes 3 K cooler than the pair: HD3 = 0.1302 %
== ch6.2 VCA SINAD optimum: distortion = noise/√2 at the best input level ==
  fundamental (Johnson 220 Ω + ideal shot): N = 0.300 µV rms → A* = 2.13 mV peak, SINAD* = 72.2 dB (grid max 72.2 dB @ 2.13 mV)
  with 30 nV/√Hz excess (assumed real part): N = 4.253 µV rms → A* = 5.15 mV peak, SINAD* = 56.9 dB (grid max 56.9 dB @ 5.15 mV)
== ch6.3 chain SNR budget: the OTA input node is the bottleneck ==
  input buffer: 3.54 V rms over 2.55 µV → 122.9 dB
  OTA input at 30 mV peak over 4.25 µV → 74.0 dB (HD3 2.81 %)
  scorecard 'DR' = 20·log10(1/1e-06) = 120 dB: a clamp, not a noise floor
```

The "fundamental" row is a lower bound: ideal shot noise plus the 220 Ω
attenuator leg. Real OTAs add base-spreading resistance, mirror noise and
1/f noise, so the second row uses an *assumed* 30 nV/√Hz excess (check
your part's datasheet). In both rows the brute-force grid search agrees
with the closed form. The 122.9 dB of the buffer stage against 74 dB at
the OTA is the budget's lesson.

### Exercises

1. Derive HD3 for tanh to the next order (x⁴ term) and compare with the
   50 mV row.
2. CV feedthrough: if the two halves of the pair carry I_abc(1 ± δ)/2
   with δ = 1 %, what output step appears when the CV jumps from 0 to 5 V
   with no audio?
3. Why does an exponential-response VCA (I_abc ∝ 2^{CV}) have a constant
   *relative* noise floor in dB, while a linear one does not?

<details><summary>Hints / answers</summary>

1. tanh x = x − x³/3 + 2x⁵/15 and sin⁵θ = (10 sin θ − 5 sin 3θ + sin 5θ)/16.
   The third harmonic is X³/12 − X⁵/24 and the fundamental
   X − X³/4 + X⁵/12, so HD3 ≈ (X²/12)(1 − X²/4). At 50 mV this gives
   5.971 % against 6.33 % by FFT, compared with 7.79 % from X²/12 alone.
2. With V_d = 0 the output current is I₁ − I₂ = δ·I_abc, so the output
   steps by 1 % of full-scale current. It is ∝ I_abc, so it follows the CV
   envelope. That is the "thump" heard on fast envelopes, and a small
   offset voltage trimmed into V_d cancels it.
3. Shot noise ∝ √I_abc while gain ∝ I_abc, so output SNR ∝ √I_abc. On
   an exponential law, equal CV steps change it by equal dB.

</details>

### Test sketch

```python
def test_gm_formula():
    o = OTA(i_abc=1e-3)
    assert numeric_derivative(o, 0.0) == approx(o.gm(), rel=1e-6)

@pytest.mark.parametrize("a", [5e-3, 10e-3, 20e-3])
def test_hd3_small_signal(a):
    h = harmonics(OTA(), a); x = a / (2 * vt())
    assert h[2] / h[0] == approx(x * x / 12, rel=0.05)

def test_sinad_optimum_closed_form():
    assert argmax_sinad_grid(N, c) == approx((N / c) ** (1 / 3), rel=2e-3)
```

---

## 7. LFO

### Theory

**Same core, new error terms.** Covering 0.05–30 Hz (9.23 octaves) with
C = 1 µF and V_th = 5 V needs I = 4CV_th·f = 1 µA … 600 µA. At the bottom
of the range, any parasitic current comparable to I matters. A leakage
or bias current ℓ adds to one ramp and subtracts from the other:

```
T = 2CV_th [1/(I − ℓ) + 1/(I + ℓ)] = (1/f)·I²/(I² − ℓ²)
duty = (I + ℓ)/(2I)             (the slower ramp is the high half)
```

The period error is second order in ℓ/I, but the **duty error is first
order**. That is why LFO triangles turn into ramps at slow rates when an
electrolytic (µA leakage) is used as the timing capacitor. TL07x JFET
inputs (tens of pA) are harmless here, and a bipolar op-amp's 100 nA
bias is not.

**Measuring slow frequencies.** `measure_freq` averages zero-crossing
intervals. Quantizing each crossing to one sample bounds the relative
error by 1/(sr·span), where span is the time from first to last crossing.
Only the two end crossings matter, because the intermediate ones cancel
in the mean. Linear interpolation of the crossing is exact on a linear
ramp, so for triangles it removes the error completely. This is a small
example of how knowing the signal model beats brute-force sampling.

**Vibrato through an exponential input.** An LFO of amplitude a volts
into a 1 V/oct input gives frequency f₀·2^{a sin ωt}. That is not
symmetric: the upward excursion exceeds the downward one. The mean
frequency is f₀·I₀(a ln2) (modified Bessel function, from the generating
function e^{z sin θ}), so deep vibrato raises the perceived pitch
slightly. *Linear* FM (into the expo's output current) has no such drift,
which is why "linear through-zero FM" inputs exist.

### Worked examples

```python
osc = RelaxationVCO.from_current(i, C, vth, leak=leak)     # su = (I−ℓ)/C, sd = (I+ℓ)/C
tc = t[k] + (-y[k]) / (y[k + 1] - y[k]) / sr               # interpolated crossings
mean = np.mean(2 ** (a * np.sin(th)))                       # vs I0(a ln 2) by series
```

```
== ch7.1 LFO range, charge current, and capacitor leakage asymmetry ==
  0.05–30.0 Hz = 9.23 octaves; I = 4·C·Vth·f = 1.0 µA … 600 µA (C = 1 µF, Vth = 5 V)
  leak     0.1 nA: duty  50.01 % (pred  50.01 %), period 20.0000 s (pred 20.0000)
  leak   100.0 nA: duty  55.00 % (pred  55.00 %), period 20.2020 s (pred 20.2020)
== ch7.2 zero-crossing frequency estimator: quantization bound and interpolation ==
  raw  7.300010 Hz, rel err 1.39e-06 (bound 1/(sr·span) = 1.01e-04)
  interpolated 7.300000000 Hz, rel err 2.22e-16
== ch7.3 vibrato through 1 V/oct: exponential FM shifts the mean pitch ==
  depth ±60 cents; at 440 Hz: +15.52 / −14.99 Hz
  ⟨2^(a·sin)⟩ = 1.00030031 = I0(a·ln2) = 1.00030031 → mean pitch +0.520 cents
```

### Exercises

1. Design the rate control: a single pot must cover 0.05–30 Hz. Why must
   it drive an exponential converter (or be a reverse-log pot) rather
   than a linear current?
2. Find the leakage that makes the 0.05 Hz LFO's duty cycle 60 %.
3. Show that the raw zero-crossing estimator's error is bounded by the
   two end crossings only.

<details><summary>Hints / answers</summary>

1. 9.2 octaves on a linear pot puts 0.05–1 Hz in the first 3.17 % of the
   rotation. An exponential law gives equal rotation per octave.
2. (I + ℓ)/2I = 0.6 ⇒ ℓ = 0.2I = 200 nA.
3. The mean of the diffs telescopes to (t_last − t_first)/(N − 1), so
   only the two endpoints' quantization survives.

</details>

### Test sketch

```python
def test_leak_duty_first_order_period_second_order():
    o = RelaxationVCO.from_current(1e-6, 1e-6, 5.0, leak=1e-7)
    assert duty(o) == approx(0.55, abs=1e-3)
    assert o.period() == approx(20 / (1 - 0.01), rel=1e-9)

def test_lfo_rates_match_scorecard():
    for f in (0.1, 1, 10, 20):
        t, tri, _ = PhaseVCO(f).render(max(5 / f, 1), 1000)
        assert sim.measure_freq(t, tri) == approx(f, rel=0.05)
```

---

## 8. Patching the Voice

### Theory

**The voice is a linear system and a multiplication.** VCO → VCF is LTI:
every triangle harmonic n (amplitude 8/(π²n²), odd n) is scaled by
|H_LP(f_n)|, so the output spectrum is predictable to the last decimal
from the exact discrete H(z) of §5. The VCA multiplies by
g(t) = 0.6·(1 + m sin ω_m t), with m = 0.4/0.6 = 2/3. Multiplication in
time is convolution in frequency, so every line splits into a carrier and
two **sidebands** at ±4 Hz, each m/2 = −9.54 dB relative. The order of
the modules matters. Because the VCA comes after the VCF, the sidebands
are *not* filtered. Put the VCA first and the filter would tilt them by
|H(216)|/|H(224)|.

**Reading an FFT.** A 4096-point window at 44.1 kHz has 10.77 Hz bins.
The scorecard's 215.3 Hz is bin 20. For a Hann-windowed sinusoid the log
magnitude near the peak is close to a parabola. Fitting the three bins
around the maximum gives the sub-bin offset
δ = ½(a − c)/(a − 2b + c), which recovers 220 Hz to within a fraction
of a hertz. When the window holds an exact integer number of periods of
everything (1 s here: 220 VCO cycles, 4 LFO cycles), a rectangular
window makes every component fall on a bin with no leakage. That is the
measurement setup used for the harmonic and sideband checks.

### Worked examples

```python
pred = 8 / (math.pi**2 * n * n) * abs(svf_response(800.0, 1.2, sr, [220 * n])[0])
a, b, c = np.log(spec[k - 1: k + 2]);  delta = 0.5 * (a - c) / (a - 2 * b + c)
```

```
== ch8.1 spectral peak: bin quantization and parabolic interpolation ==
  bin width 10.77 Hz; argmax bin → 215.3 Hz; parabolic → 220.07 Hz
== ch8.2 harmonic levels after the VCF = triangle series × exact H(z) ==
  n   f (Hz)  measured dB   predicted dB  (8/π²n² · |H_LP|)
  1     220      -1.431       -1.431
  3     660     -18.656      -18.656
  5    1100     -32.666      -32.666
  7    1540     -45.113      -45.113
== ch8.3 LFO → VCA is AM: sidebands at 220 ± 4 Hz, level m/2 (VCA is after the VCF) ==
  sideband 216 Hz: -9.5424 dB re carrier (m/2 = -9.5424; if the VCF came after the VCA: -9.5564)
  sideband 224 Hz: -9.5424 dB re carrier (m/2 = -9.5424; if the VCF came after the VCA: -9.5283)
```

### Exercises

1. Replace the VCA's linear law with the OTA tanh at 20 mV peak. Which
   new spectral lines appear, and at what level?
2. Swap the order to VCO → VCA → VCF and predict the sideband asymmetry
   from H(z) before measuring it.
3. The envelope-depth check uses 10 ms block means of |out|. Why does it
   read 0.81 rather than the ideal 0.80?

<details><summary>Hints / answers</summary>

1. Odd harmonics of each component (≈ x²/12 ≈ 1.2 % at 20 mV), plus
   third-order intermodulation at 2f_a − f_b between the carrier and its
   sidebands (new lines at 220 ± 8 Hz).
2. Exactly the "if the VCF came after the VCA" column: −9.556 / −9.528 dB.
3. Block means of a rectified 220 Hz wave in 10 ms windows (2.2 periods)
   carry ripple, and the max/min statistics pick up its extremes.

</details>

### Test sketch

```python
def test_voice_harmonics_follow_filter():
    lp = steady_state(voice(with_vca=False))
    for n in (1, 3, 5, 7):
        assert db(line(lp, 220 * n)) == approx(db(8 / (pi * n) ** 2 * abs(H_lp(220 * n))), abs=0.05)

def test_am_sidebands():
    y = steady_state(voice())
    assert db(line(y, 216) / line(y, 220)) == approx(db(1 / 3), abs=0.01)
```

---

## 9. Music-Scene Electronics

### Theory

**Source impedance meets load impedance.** A passive pickup is a voltage
source behind a winding resistance R_c and inductance L. With cable
capacitance C and load R_L it is a second-order low-pass:

```
H(s) = 1 / (s²LC + s(L/R_L + R_cC) + 1 + R_c/R_L)
ω_n ≈ 1/√(LC),   Q ≈ 1 / (ω_n(L/R_L + R_c C))
```

The load enters through L/R_L, which is a *damping* term. A 1 MΩ input
barely touches the resonance, a 100 kΩ Eurorack input damps it heavily,
and 10 kΩ removes it and the treble with it. The "dull guitar into a
synth" complaint is a Q calculation, and the fix is a 1 MΩ buffer (§1:
a unity-gain op-amp with a large bias resistor).

**Constant-power crossfading.** For uncorrelated sources powers add,
so the fade law must keep g_A² + g_B² = 1: g = (cos θ, sin θ),
θ = xπ/2. A linear law dips by 3.01 dB at the centre. For *identical*
(fully correlated) sources amplitudes add, and the constant-power law
bumps by +3.01 dB instead. No fixed law is right for both, which is why
DJ mixers offer curve switches.

**RIAA.** Records are cut with treble boost and bass cut to fit the
groove's amplitude and velocity limits and to push surface noise down on
playback. The playback (de-emphasis) network is
(1 + sτ₂)/((1 + sτ₁)(1 + sτ₃)) with τ = 3180, 318, 75 µs (corners 50.05,
500.5 and 2122 Hz). It is a pre-emphasis/de-emphasis pair, the same
noise-shaping idea as FM broadcast emphasis.

**Why amps "sound warm".** An odd transfer function f(−x) = −f(x), such
as tanh, a diode pair or a balanced differential stage, has only odd
harmonics, by the symmetry of the Fourier coefficients under
θ → θ + π. A bias point (a single-ended triode, an off-centre transistor)
breaks the symmetry and adds even harmonics. The second harmonic is an
octave and is consonant, so it is heard as warmth rather than grit.

**Levels across worlds** (from §1): pro +4 dBu sits 9.19 dB below
Eurorack and consumer −10 dBV sits 20.97 dB below. Studio clipping at
+24 dBu leaves about 20 dB of headroom. Eurorack's ±10.5 V swing clips
at +19.63 dBu, 6.44 dB above its nominal level.

### Worked examples

```python
c = (Circuit().V("VP","a","0",1).R("RC","a","b",7e3).L("LP","b","out",2.5)
     .C("CC","out","0",600e-12).R("RL","out","0",rl))         # assumed pickup + cable
for tf in (SymmetricClip(), AsymmetricClip()): hs = harmonics(tf, 0.5)
```

```
== ch9.1 guitar pickup into 1 MΩ vs Eurorack 100 kΩ vs 10 kΩ ==
  LC resonance 1/(2π√LC) = 4109 Hz
  load   1000 kΩ: peak +15.30 dB at   4093 Hz; @5 kHz  +5.77 dB
  load    100 kΩ: peak  +3.36 dB at   3648 Hz; @5 kHz  +0.54 dB
  load     10 kΩ: peak  +0.00 dB at    100 Hz; @5 kHz -13.41 dB
== ch9.2 DJ crossfader laws: linear vs constant-power ==
  linear          centre: uncorrelated -3.01 dB, identical tracks +0.00 dB
  constant-power  centre: uncorrelated +0.00 dB, identical tracks +3.01 dB
== ch9.3 RIAA playback curve from its three time constants ==
  re 1 kHz: 20 Hz +19.27 dB, 20 kHz -19.62 dB; corners 50.05, 500.5, 2122 Hz
== ch9.4 symmetric clipping → odd harmonics; asymmetric → even too ==
  SymmetricClip   h2/h1 =   0.0000 %, h3/h1 =  12.089 %
  AsymmetricClip  h2/h1 =  14.9918 %, h3/h1 =   9.548 %
```

The pickup values (2.5 H, 7 kΩ, 600 pF) are assumptions typical of a
single-coil pickup and a few metres of cable, not measurements of a
particular instrument.

### Exercises

1. Compute the Q of the pickup network for each load from the formula
   above and compare it with the simulated peaks.
2. Design a balanced-to-Eurorack input: what gain and what common-mode
   rejection do you need to bring +4 dBu to 10 Vpp with hum 80 dB down,
   given 1 V of common-mode hum?
3. Show that any odd function produces no even harmonics for a pure sine
   input.

<details><summary>Hints / answers</summary>

1. With R_L = 1 MΩ, L/R_L = 2.5 µs and R_cC = 4.2 µs, so Q ≈ 1/(ω_n·6.7 µs)
   = 5.78 (+15.2 dB against the simulated +15.30). At 100 kΩ, L/R_L = 25 µs
   and Q = 1.33. The peak also shifts down because of the R_c/R_L term.
2. Gain +9.19 dB. Hum must end up ≤ 3.54 V·10⁻⁴ = 354 µV, so
   CMRR ≥ 20·log₁₀(1/354 µV) + 9.19 = 78.2 dB. That needs 0.01 % resistors
   or a laser-trimmed difference-amp IC.
3. f(A sin(θ + π)) = −f(A sin θ), so the waveform has half-wave symmetry,
   and the even Fourier coefficients vanish.

</details>

### Test sketch

```python
def test_pickup_resonance_damped_by_load():
    p = {rl: peak_db(pickup(rl)) for rl in (1e6, 100e3, 10e3)}
    assert p[1e6] > 6 and p[100e3] < p[1e6] - 6 and p[10e3] < 0.1

def test_constant_power_law():
    x = np.linspace(0, 1, 101)
    assert np.allclose(np.cos(x * pi / 2) ** 2 + np.sin(x * pi / 2) ** 2, 1)

def test_odd_transfer_no_even_harmonics():
    assert harmonics(SymmetricClip(), 0.5)[1] < 1e-12
```

---

## 10. From Simulation to Bench

### Theory

**Tolerance propagation.** For a product law f = Rf/(4RC·R1), the
log-sensitivities are ±1, so in cents
σ_f ≈ (1200/ln2)·√(Σ σᵢ²). For uniform tolerances ±tᵢ, σᵢ = tᵢ/√3. With
5 % capacitors and 1 % resistors that is 52.9 cents of spread, dominated
by the capacitor. Two different errors need two different trims:

- **Offset** (f at CV = 0): tolerances, I_S mismatch. Fixed by the tune
  trim.
- **Scale** (octaves per volt): the scaling resistor, temperature. A 1 %
  error is 12 cents per octave, 60 cents at 5 octaves. Fixed by the scale
  trim.

The model f = f_ref·2^{s·CV + o} is linear in log₂f, so two measurements
determine s and o exactly. The bench "trim scale at two notes, then tune"
procedure is that 2×2 solve done by hand, and it is iterative because a
real trimmer couples s and o. A third measurement at the top octave
estimates the nonlinear HF term (§3, §4).

**Why SPICE rings: integration methods as amplification factors.** For
the test equation x′ = λx with hλ = z, a one-step method is
x⁺ = R(z)x. Forward Euler has R = 1 + z, backward Euler 1/(1 − z),
trapezoidal (1 + z/2)/(1 − z/2), and RK4 a fourth-order Taylor
polynomial. When a timestep is much larger than a fast RC (stiffness,
z → −∞), the trapezoidal R → −1. It stays stable (A-stable) but
**alternates sign** every step, the "trap ringing" visible on
switched-circuit waveforms. Backward Euler and Gear (BDF) are L-stable
(R → 0) and damp it, which is why ngspice offers `.option method=gear`.
The price is artificial damping of high-Q oscillators: §5 showed backward
Euler costing 3536 dB per second on an undamped loop. No single method is
right for both stiff switching and resonant ringing, and production
simulators change order and step adaptively from local truncation-error
estimates.

**Singular MNA matrices are netlist bugs.** A voltage source from node 0
to node 0 (the old `BFREQ 0 0` in ch04) writes the row 0 = V, which is
rank-deficient. A node joined only through capacitors has no DC
conductance path, so its row is zero at s = 0. The DC operating point
fails before the transient starts. The ch05 RLC values as shipped
(10 kΩ series + 1.414 kΩ shunt) were also wrong. They do not give
the stated "f_n = 1 kHz, Q = 0.707": the shunt resistor forms a divider
(−18 dB) and moves ω_n to √(1 + R_in/R₁)/√(LC).

### Worked examples

```python
c = 1200 * np.log2((Rf / (4 * R * C * R1)) / 500.0)          # 200 000 Monte Carlo draws
for st in STEPPERS: M, _ = st.discretize(np.array([[-1.0]]), B, h=100.0)
bad = Circuit().V("BFREQ", "0", "0", 1.0)...;  np.linalg.matrix_rank(bad.system(1.0)[0])
```

```
== ch10.1 Monte Carlo: what tolerance does to f(CV=0) and the octave scale ==
  f(CV=0) spread: σ = 52.9 cents, 99.9th pct |err| = 122 cents
  1 % scale resistor: worst error at 5 octaves = 60 cents → a scale trimmer is mandatory
  first-order RSS prediction σ = (1200/ln2)·√(Σ tolᵢ²/3) = 52.9 cents
== ch10.2 two-point scale/offset trim recovers the octave law ==
  measured at CV 1 and 4 V → scale 0.987000 oct/V, offset 0.310000 oct
  untrimmed error at 5 V: +294.0 cents; trim = ×1.01317, −0.3100 oct
== ch10.3 stiff RC under SPICE's integrators: trap rings, BE/Gear damps ==
  method                      amplification per step (exact e^(−100) ≈ 0)
  forward Euler               -99
  backward Euler              +0.009901
  trapezoidal                 -0.9608
  semi-implicit (Chamberlin)  -99
  RK4                         +4.005e+06
  exact exp(hA)               +3.72e-44
== ch10.4 netlist pitfalls the MNA view explains ==
  source from node 0 to node 0 (old ch04 BFREQ): matrix (3, 3), rank 2
  node between two caps at DC (no DC path): rank 2 of 3
  shipped values: fn = 2841 Hz, Q = 0.352, DC gain -18.14 dB
  shipped ch05 (10k + 1.414k shunt) : DC -18.14 dB, −3 dB at  1138.1 Hz
  fixed ch05 (14.142k series)       : DC  +0.00 dB, −3 dB at  1000.0 Hz
```

On a 1×1 system the semi-implicit split has no strictly-lower part, so
it reduces to forward Euler (both −99). Its advantage in §5 comes
entirely from the *ordering* of a coupled pair.

### Exercises

1. Which trimmer would you adjust first if the error curve (cents vs CV)
   is a straight line through zero at CV = 2 V? And if it is a constant?
2. Show that the trapezoidal amplification factor approaches −1 as
   z → −∞, and compute how many steps the ringing takes to decay to 1 %
   for z = −100.
3. Extend the Monte Carlo with a ±0.5 K temperature gradient across the
   expo pair (§3 exercise 1). Does it dominate the offset budget?

<details><summary>Hints / answers</summary>

1. A line through zero away from CV = 0 is a pure scale error with an
   offset that cancels at 2 V: trim scale, then re-tune. A constant is
   offset only: trim tune.
2. R = (1 − 50)/(1 + 50) = −0.9608 and |R|ⁿ = 0.01 ⇒ n = 115.1 steps.
   The trapezoidal rule really does ring for that long in SPICE.
3. exp(0.5 K × 0.1544/K) is an 8.0 % I_S ratio, 133.7 cents of offset. That is
   larger than the passive tolerances, and the reason for monolithic
   pairs.

</details>

### Test sketch

```python
def test_rss_predicts_monte_carlo():
    assert mc_sigma_cents(n=200_000, seed=10) == approx(rss_cents([.05, .01, .01, .01]), abs=1.5)

def test_two_point_trim_exact():
    s, o = two_point_trim(meas=lambda cv: 100 * 2 ** (0.987 * cv + 0.31), cvs=(1, 4))
    assert (s, o) == approx((0.987, 0.31), abs=1e-12)

def test_trap_rings_be_damps():
    assert Trapezoidal().discretize(-1, 1, 100)[0] < -0.95
    assert 0 < BackwardEuler().discretize(-1, 1, 100)[0] < 0.01

def test_every_course_netlist_is_nonsingular():
    for cir in glob("circuits/*.cir"):
        c = Circuit.from_netlist(read(cir))
        Y, _, _ = c.system(1e3)
        assert np.linalg.matrix_rank(Y) == Y.shape[0]
```

---

## Further reading

- Paul Horowitz and Winfield Hill, *The Art of Electronics*, 3rd ed. (2015): op-amps, BJT physics, noise, practical design.
- Sergio Franco, *Design with Operational Amplifiers and Analog Integrated Circuits*, 4th ed. (2015): feedback, GBW, integrators, relaxation oscillators.
- Ray Wilson, *Make: Analog Synthesizers* (2013): Eurorack/MFOS-style VCO, VCF, VCA builds.
- Barrie Gilbert, "A precise four-quadrant multiplier with subnanosecond response", *IEEE Journal of Solid-State Circuits* (1968): the translinear principle behind linearizing diodes and expo pairs.
- Robert A. Moog, "A voltage-controlled low-pass high-pass filter for audio signal processing", AES Convention paper (1965): the transistor ladder.
- W. J. Kerwin, L. P. Huelsman and R. W. Newcomb, "State-variable synthesis for insensitive integrated circuit transfer functions", *IEEE Journal of Solid-State Circuits* (1967): the SVF.
- Hal Chamberlin, *Musical Applications of Microprocessors*, 2nd ed. (1985): the digital SVF used in `svf_process`.
- Vadim Zavalishin, *The Art of VA Filter Design* (2012; rev. 2018): trapezoidal/TPT virtual-analog filters.
- J. B. Johnson, "Thermal agitation of electricity in conductors", *Physical Review* (1928), and H. Nyquist, "Thermal agitation of electric charge in conductors", *Physical Review* (1928): Johnson–Nyquist noise.
- J. J. Ebers and J. L. Moll, "Large-signal behavior of junction transistors", *Proceedings of the IRE* (1954).
- Lawrence W. Nagel, *SPICE2: A Computer Program to Simulate Semiconductor Circuits*, UC Berkeley ERL Memo M520 (1975): MNA, trapezoidal/Gear integration.
- Ernst Hairer, Christian Lubich and Gerhard Wanner, *Geometric Numerical Integration*, 2nd ed. (2006): symplectic Euler and modified Hamiltonians (§5).
- Julius O. Smith III, *Introduction to Digital Filters with Audio Applications* (2007): state-space and frequency-response analysis of the filters here.
- Jon Dattorro, "Effect design, part 1: reverberator and other filters", *Journal of the Audio Engineering Society* (1997): Chamberlin SVF analysis.
