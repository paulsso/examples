# High Performance Python for Audio Processing — Theory

[DOCUMENTATION.md](DOCUMENTATION.md) explains *what* each chapter does and
which numbers to expect. This companion explains *why*. It covers the
signal theory (sampling, quantization, Z-transforms, the FFT, time-frequency
uncertainty, estimation) and the performance theory (roofline, allocation,
overhead models, deadlines, Amdahl) behind each chapter. It also shows where
the course's simple choices stop being adequate.

Every worked example lives in [`theory_examples.py`](theory_examples.py).
Each example asserts its own results, and the program exits nonzero on any
failure:

```bash
make theory     # 118 checks, ~5 s
```

**About the numbers.** Every number below is copied from one run of
`make theory` on a 4-vCPU x86-64 VM with Python 3.13 and NumPy 2.5.3. Exact
numerical results (spectra, Bessel values, SNRs of seeded noise) are
deterministic. Timings are not: they move by tens of percent between runs on
this VM, and some (BLAS throughput) by more than 2×. The timing checks only
assert orderings and loose ratios. As in the course, **the ratios are the
lesson**.

## Two interfaces

Most examples are built on two small abstract base classes:

| Interface | Contract | Implementations |
|---|---|---|
| `Oscillator` | `render(n)` returns the next `n` samples; consecutive calls continue the waveform with no seam | `SineOsc`, `NaiveSaw`, `PolyBLEPSaw`, `AdditiveSaw` (all via `PhaseOscillator`), `FMOsc` |
| `Processor` | `process(block)` returns `len(block)` samples; state carries across calls; output **must not depend on how the input is cut into blocks** | `OnePoleLoop`, `OnePoleScan`, `Biquad`, `MovingAverage`, `CourseEcho` (adapter around `main.StreamingEcho`), `RingEcho`, `FeedbackComb`, `Waveshaper`, `Tremolo`, `Chain` |

Block invariance is the property a real-time host depends on: the host picks
the buffer size, not the plugin. In operator language, a `Processor` is a
causal map that commutes with re-chunking the time axis, and the tests check
it for every implementation at block sizes 1, 7, 64 and 513. `PhaseOscillator`
does the same for oscillators. It accumulates phase in cycles and wraps once
per block, and subclasses only supply the waveshape `phase -> sample`.

## Table of Contents

1. [Digital audio: sampling, aliasing, quantization, dither](#1-digital-audio-sampling-aliasing-quantization-dither)
2. [The cost of pure Python: a cost model and the roofline](#2-the-cost-of-pure-python-a-cost-model-and-the-roofline)
3. [Vectorization: overhead plus slope](#3-vectorization-overhead-plus-slope)
   - [Foundations project: the Lorenz attractor as a dynamical system](#foundations-project-the-lorenz-attractor-as-a-dynamical-system)
4. [dtypes & memory: bytes, pages, precision, promotion](#4-dtypes--memory-bytes-pages-precision-promotion)
5. [Views, copies, in-place: stride algebra and traffic](#5-views-copies-in-place-stride-algebra-and-traffic)
6. [A synthesis toolbox: phase is the integral of frequency](#6-a-synthesis-toolbox-phase-is-the-integral-of-frequency)
7. [Filters: Z-transform, poles, stability, phase](#7-filters-z-transform-poles-stability-phase)
8. [The FFT: derivation, eigenstructure, windows](#8-the-fft-derivation-eigenstructure-windows)
9. [The STFT: COLA, uncertainty, detection, Wiener](#9-the-stft-cola-uncertainty-detection-wiener)
10. [Effects: combs, waveshaping, modulation](#10-effects-combs-waveshaping-modulation)
11. [Streaming: latency and deadline math](#11-streaming-latency-and-deadline-math)
12. [Profiling: observer effects, Amdahl, statistics](#12-profiling-observer-effects-amdahl-statistics)
13. [FM synthesis: Bessel sidebands and Carson's rule](#13-fm-synthesis-bessel-sidebands-and-carsons-rule)
- [Further reading](#further-reading)

---

## 1. Digital audio: sampling, aliasing, quantization, dither

### Theory

**Sampling is periodization of the spectrum.** Sampling `x(t)` at rate
`fs = 1/T` multiplies it by a Dirac comb. By Poisson summation the spectrum of
the samples is

```
X_s(f) = fs · Σ_k X(f − k·fs)
```

so the baseband `|f| < fs/2` contains every replica's contribution. If
`X(f) = 0` for `|f| ≥ fs/2`, the replicas do not overlap, and an ideal
low-pass (sinc interpolation, `x(t) = Σ x[n] sinc(fs·t − n)`) recovers `x`
exactly. That is the Whittaker–Shannon theorem. The inequality is strict:
samples of `sin(π fs t + φ)` are `(−1)^n sin φ`, so at exactly `fs/2` the
amplitude and phase cannot be separated (φ = 0 gives all zeros). If the
replicas do overlap, a component at `f` lands at
`f_a = |f − fs·round(f/fs)|`. That is aliasing, and no later processing can
undo it.

**Why a naive sawtooth aliases, quantitatively.** The saw
`2φ − 1 = −(2/π) Σ sin(2πkφ)/k` has harmonic amplitudes `2/(πk)`, so its
power falls as `1/k²`. It has a jump, and therefore infinite bandwidth.
Sampling the naive formula samples the unbandlimited signal: every harmonic
above Nyquist folds back. Folding a component moves it but preserves its
power (it is a relabelling of frequencies). With `K = ⌊(fs/2)/f0⌋` harmonics
in band, the alias-to-harmonic power ratio is exactly

```
R_naive = Σ_{k>K} k⁻² / Σ_{k≤K} k⁻²  ≈  (1/K) / (π²/6)     (K ≫ 1)
```

So aliasing grows like `f0`: about 3 dB per octave of pitch, and it never
becomes negligible. The aliases land on frequencies unrelated to the pitch
(`|k f0 − m fs|`), and in a rising sweep they are heard as tones *falling*.

**PolyBLEP is a triangle filter.** PolyBLEP subtracts a two-sample quadratic
polynomial at each wrap. Here is an exact way to see what it does. Write the
saw as a ramp plus a train of steps of height −2, and convolve with the
unit-area triangle `Λ` of half-width one sample. The ramp is unchanged (a
symmetric kernel preserves linear functions). Each step becomes `∫Λ`, a C¹
piecewise quadratic on `(−T, T)` whose samples are exactly the PolyBLEP
polynomial. So the PolyBLEP saw is the samples of `saw ∗ Λ`. Since
`Λ̂(f) = sinc²(f/fs)`, harmonic `k` has amplitude
`(2/πk)·sinc²(k f0/fs)`, and the aliased tail is weighted by `sinc⁴`. The
worked example checks both statements to the fourth decimal. The trade-off is
also visible: PolyBLEP droops in-band, by −7.5 dB at the 13th harmonic of
1661 Hz (21.6 kHz), and buys about 16 dB of alias rejection. Production
oscillators use longer BLEP/BLAMP residuals (windowed-sinc steps), minBLEP, or
oversampling, which trade CPU for more rejection.

**Quantization noise: the 6.02N + 1.76 dB rule.** Model the rounding error of
an `N`-bit quantizer with step `Δ` as uniform on `(−Δ/2, Δ/2)`, so its
variance is `Δ²/12`. A full-scale sine has amplitude `2^(N−1)Δ` and power
`2^(2N−2)Δ²/2`, so

```
SNR = 10·log10( (2^(2N−2)Δ²/2) / (Δ²/12) ) = 10·log10(1.5) + 20N·log10(2)
    = 1.76 + 6.02·N  dB
```

The model is valid when the signal is "busy" relative to `Δ` (Widrow's
condition: the input's characteristic function is band-limited relative to
`1/Δ`). It fails for low-level or periodic signals. There the error becomes
deterministic and correlated with the signal, which means harmonic distortion
rather than noise.

**`write_wav` truncates.** `(x·32767).astype(np.int16)` rounds **toward
zero**. The error then has magnitude uniform on `[0, 1)` LSB with the sign of
`x`, so `E[e²] = Δ²/3` instead of `Δ²/12`. That is 4× the noise power, a loss
of 6.02 dB or exactly one bit. The error also has a signal-correlated
component (a half-LSB square wave in phase with the signal), which is
distortion. The fix is `np.rint` before the cast, or dither (below).

**dBFS conventions.** The course reports RMS relative to 1.0, so a full-scale
sine reads −3.01 dBFS. The AES17 convention instead defines a full-scale sine
as 0 dBFS. Both are in common use, so know which one a meter implements.

**Dither linearizes the quantizer in distribution.** Add a random `d` before
rounding. The total error `ε = Q(x + d) − x` has moments that are independent
of `x` up to order `n` if and only if the dither's characteristic function
has zeros of order `n` at every nonzero multiple of `1/Δ` (Schuchman;
Wannamaker, Lipshitz and Vanderkooy).

- *RPDF* dither (uniform, ±½ LSB) has characteristic function `sinc` with
  simple zeros. It makes the mean error zero for every input. The variance,
  however, is `u(1−u)` LSB², where `u` is the input's position within an LSB:
  the noise power is modulated by the signal.
- *TPDF* dither (the sum of two uniforms) has characteristic function `sinc²`
  with double zeros. Its total error variance is a constant `Δ²/4`, so the
  noise is 4.77 dB louder than ideal rounding, but it is signal-independent:
  no distortion, no noise modulation, and sub-LSB signals survive as signals
  in noise.

Noise shaping adds a feedback loop around the quantizer that high-passes the
error. It is a control loop whose open-loop gain is the error filter, and
sigma-delta converters push the idea to one bit.

### Worked example

```python
class PolyBLEPSaw(PhaseOscillator):
    def _shape(self, phase, inc):
        return 2.0 * phase - 1.0 - polyblep(phase, np.asarray(inc))

r = alias_ratio_db(PolyBLEPSaw(1661).render(SR), 1661)   # 1 s, 1 Hz bins
p_naive = 1.0 / kk**2                                     # folded-tail model
p_blep  = p_naive * np.sinc(kk * f0 / SR)**4              # triangle filter
```

```
--- 1.1 aliasing: f folds to |f - SR·round(f/SR)|
  sine at    30000 Hz sampled at 44100 -> FFT peak  14100 Hz (predicted 14100)
  sine at    44540 Hz sampled at 44100 -> FFT peak    440 Hz (predicted 440)
  sine at    22150 Hz sampled at 44100 -> FFT peak  21950 Hz (predicted 21950)

--- 1.2 band-limited saw: naive vs PolyBLEP vs additive (1 s, 1 Hz bins)
  alias/harmonic power (dB); 'pred' = folded Fourier tail, see THEORY.md
   f0 (Hz)    naive    pred  PolyBLEP    pred  additive
       220   -22.12  -22.16    -38.29  -38.29    -173.3
      1661   -13.27  -13.27    -29.56  -29.56    -165.6
      4000    -9.07   -9.07    -24.66  -24.66    -170.4
  1661 Hz harmonic  1: ideal 0.6366  naive 0.6366  PolyBLEP 0.6337  (2/πk)·sinc²(kf0/SR) 0.6337
  1661 Hz harmonic  5: ideal 0.1273  naive 0.1273  PolyBLEP 0.1131  (2/πk)·sinc²(kf0/SR) 0.1131
  1661 Hz harmonic 13: ideal 0.0490  naive 0.0490  PolyBLEP 0.0207  (2/πk)·sinc²(kf0/SR) 0.0207

--- 1.3 quantization noise: SNR = 6.02·N + 1.76 dB (full-scale sine)
   8 bits: measured  49.95 dB   theory  49.92 dB
  12 bits: measured  74.03 dB   theory  74.00 dB
  16 bits: measured  98.08 dB   theory  98.08 dB
  24 bits: measured 146.29 dB   theory 146.24 dB

--- 1.4 main.write_wav truncates toward zero (astype), not round
  0.9-amplitude sine through write_wav: SNR 91.21 dB; rounding instead: 97.22 dB (Δ = 6.02 dB)

--- 1.5 dither: TPDF makes the error independent of the signal
  0.40-LSB sine, 16 bit: undithered amplitude 0.000 LSB, TPDF-dithered 0.396 LSB
  3.3-LSB sine, dither none: 3rd harmonic  -31.5 dBc, 5th  -29.9 dBc
  3.3-LSB sine, dither TPDF: 3rd harmonic  -52.7 dBc, 5th  -50.2 dBc
  RPDF: error variance across the LSB ranges 0.046..0.247 LSB² (mean 0.167)
  TPDF: error variance across the LSB ranges 0.247..0.252 LSB² (mean 0.250)
```

Reading it:

- The folded-tail formula predicts the naive aliasing to 0.04 dB, and the
  `sinc⁴`-weighted tail predicts PolyBLEP to 0.01 dB. The additive saw is
  alias-free down to a −165 dB floor set by phase-accumulator rounding.
- RPDF's mean error variance is `∫u(1−u)du = 1/6 = 0.167`, swinging from
  0.046 to 0.247 across the LSB. TPDF holds 0.25 everywhere.
- In the 3.3-LSB case, the undithered quantizer makes harmonics at
  −30 dBc. With TPDF those bins hold only noise.
- `out/saw_naive.wav` and `out/saw_polyblep.wav` (written by Ch 6's example)
  are the audible version: a 200 → 8000 Hz sweep.

### Exercises

1. Predict the naive-saw alias ratio for the foundations project's highest
   note, F5 detuned up by 0.35 octave (891 Hz), using `R ≈ (1/K)/(π²/6)`.
2. `write_wav` with `np.rint` instead of truncation: what SNR do you expect
   for the 0.9-amplitude sine? And with TPDF dither added?
3. A 30 kHz tone is recorded at 48 kHz without an anti-alias filter. Where
   does it land? Where would it land at 96 kHz?
4. Why can't dither remove the distortion of a quantizer that *clips*?

<details><summary>Answers</summary>

1. `K = ⌊22050/891⌋ = 24`, so `R ≈ (1/24.5)/1.645`, which is about −16 dB.
   That is clearly audible on bright saws, so swap in `PolyBLEPSaw`.
2. Rounding gives 97.22 dB (measured above). TPDF adds `Δ²/6` to `Δ²/12`,
   giving `Δ²/4`, a 4.77 dB increase in noise power: about 92.4 dB, but with
   no signal-correlated error.
3. `|30000 − 48000| = 18000 Hz`. At 96 kHz it is below Nyquist and stays at
   30 kHz.
4. Dither works on the *granular* error inside the quantizer's range.
   Clipping is a memoryless nonlinearity on the signal itself. Its harmonics
   are deterministic, and no zero-mean addition makes them independent of the
   input.

</details>

### Test sketch

```python
def test_alias_frequency():
    for f, expected in [(30000, 14100), (SR + 440, 440)]:
        assert fft_peak(sine(f, 1.0)) == expected

def test_quantizer_snr_matches_6_02N():
    for bits in (8, 12, 16, 24):
        assert abs(snr(quantize(full_scale_sine, bits)) - (6.02*bits + 1.76)) < 0.3

def test_polyblep_is_triangle_filtered_saw():
    a = amp_spectrum(PolyBLEPSaw(1661).render(SR))
    assert abs(a[1661*13] - 2/(13*pi) * sinc(13*1661/SR)**2) < 1e-4

def test_tpdf_noise_is_signal_independent():
    var_by_bin = conditional_error_variance(quantize(ramp_within_lsb, 16, "tpdf"))
    assert ptp(var_by_bin) < 0.02 and abs(mean(var_by_bin) - 0.25) < 0.01
```

---

## 2. The cost of pure Python: a cost model and the roofline

### Theory

**Where the ~40 ns per sample goes.** `out[i] = signal[i] * 0.5` executes
roughly ten bytecodes. Each one does a dispatch, reference-count traffic and
a type check. The multiply allocates a new 24-byte `float` object (from a
freelist) and decrements the old one. CPython 3.11+ specializes `BINARY_OP`
for two floats (PEP 659), which removes the generic dispatch but not the
boxing. A Python list of a million floats is 8 MB of pointers plus 24 MB of
separately allocated objects. The loop is pointer chasing over 32 MB, while
NumPy streams 8 MB of contiguous doubles.

**The roofline model** (Williams, Waterman & Patterson) bounds a kernel's
throughput by

```
attainable FLOP/s = min( peak FLOP/s,  AI × bandwidth ),   AI = FLOPs / bytes moved
```

Gain in float64 does 1 FLOP per 16 bytes (8 read, 8 written), so
`AI = 1/16`. The *ridge point* `peak/BW` (several FLOP/byte on any modern
machine) separates memory-bound kernels on its left from compute-bound ones
on its right. Every elementwise kernel in Chapters 2–5 is far to the left,
which is why Chapter 4's "half the bytes, half the time" works at all. The
FFT (`AI ~ log n`), convolution with long kernels and matrix multiply are the
only things in this course that approach the ridge.

**Two roofs, not one.** NumPy ufuncs run on **one core**. BLAS calls
(`np.dot`, `@`) use **all** cores. A single core's bandwidth is limited by
how many cache-line misses it can keep in flight, not by DRAM. By Little's
law, `BW = (lines in flight × 64 B) / latency`. With an assumed ~90 ns
memory latency, the measured 16.7 GB/s corresponds to about two dozen
outstanding lines per core. The socket's bandwidth is higher because several
cores each contribute their own in-flight misses. The practical consequence:
a "memory-bound" ufunc on a multi-core machine is really bound by
single-core concurrency. That is the headroom libraries like numexpr or a
threaded numba loop exploit.

**Reading the interpreter on the roofline.** The Python loop reaches 2.4%
of the bandwidth roof. It is neither memory- nor FLOP-bound but
*bytecode-bound*, a ceiling the roofline does not draw. Vectorizing moves the
kernel from that hidden ceiling up to the real one.

### Worked example

```python
copy_ms, _ = bench(lambda: np.copyto(dst, src))        # 256 MiB, one core
dot_ms,  _ = bench(lambda: np.dot(huge, huge))         # 512 MiB, BLAS threads
mm_ms,   _ = bench(lambda: A @ A)                      # 1024² dgemm
```

```
--- 2.1 cost per element
  list comprehension gain :  39.43 ns/sample
  numpy gain (out=)       :   0.63 ns/sample

--- 2.2 the roofline: one core vs the whole socket
  one core, copy (ufunc)    :    16.7 GB/s   (np.copyto, 256 MiB)
  all cores, read (BLAS dot):    30.2 GB/s   (np.dot, 512 MiB)
  all cores, dgemm          :   260.4 GFLOP/s (1024² matmul)
  ridge point peak/BW       :     8.6 FLOP/byte (socket)

--- 2.3 kernels on the roofline (float64)
  kernel                AI F/B  roof GF/s  achieved  % roof
  python gain (list)     0.062       1.05      0.03    2.4%
  numpy gain  float64    0.062       1.05      0.67   64.4%
  numpy gain  float32    0.125       2.09      1.52   72.9%
```

Halving the bytes doubles the arithmetic intensity, and the achieved FLOP/s
rises by 2.3×: the float32 row is Chapter 4 seen from the roofline. The BLAS
numbers are the noisiest on this VM. Across development runs the dgemm figure
ranged from 77 to 260 GFLOP/s and the dot bandwidth from 24 to 47 GB/s.
That is a reminder that shared machines are poor benchmark hosts.

### Exercises

1. Compute the AI of the course's `0.5*a + 0.5*b` mix: (a) ideally, (b)
   counting the two temporaries NumPy allocates.
2. Why is `sum(signal)` (~7 ms) so much faster than the gain loop, when it
   also touches every boxed float?
3. Estimate the time of a float64 gain over 10⁹ samples on this machine.

<details><summary>Answers</summary>

1. (a) 3 FLOPs over 24 bytes (two reads, one write) gives 0.125. (b) `a*0.5`
   writes a temporary (16 B), `b*0.5` another (16 B), and the add reads both
   and writes the result (24 B, or 16 B if NumPy elides a temporary): about
   56 B per 3 FLOPs, so AI ≈ 0.054. Fusing with `out=` or numexpr is worth
   ~2×.
2. `sum` runs its loop in C. Per element it only unboxes and adds, with no
   bytecode dispatch and no allocation of result objects.
3. 16 GB / 16.7 GB/s ≈ 1 s, if done in place or with `out=`. Allocating the
   8 GB result adds page-fault time (Chapter 4).

</details>

### Test sketch

```python
@pytest.mark.perf          # run on a quiet runner, never as a hard gate on shared CI
def test_vectorized_gain_is_memory_bound():
    bw = measure_copy_bandwidth(nbytes=256 * MiB)
    achieved = time_gain_out(nbytes=256 * MiB)
    assert achieved > 0.3 * bw * (1/16)            # >30% of its roof
    assert python_gain_gflops() < 0.1 * bw * (1/16)
```

---

## 3. Vectorization: overhead plus slope

### Theory

Model a call on `n` samples as `t(n) = t₀ + c·n`. For the pure-Python saw,
`t₀ ≈ 0` and `c` is the bytecode cost per sample. For the NumPy saw, `t₀` is
the fixed cost of about five ufunc calls (argument parsing, dtype resolution,
output allocation, iterator setup; ~1 µs each), and `c` is the C loop's
per-sample cost. The break-even size is

```
n* = (t₀_np − t₀_py) / (c_py − c_np)
```

and the fraction of a block-processing budget spent on overhead is
`n*/(B + n*)`. This one formula explains why Chapter 11 chooses block sizes
the way it does.

Two refinements matter in practice:

- **`c_np` is not always bandwidth.** The NumPy saw costs 16 ns/sample. That
  is far above the ~5 ns that five streaming passes (80 B/sample at
  16.7 GB/s) would take even from DRAM, and the fitted sizes (≤ 4096 samples)
  sit in cache anyway. The excess comes from floating-point `%`
  (`np.remainder`, built on `fmod`), which is expensive per element.
  Transcendental-heavy kernels behave the same way. In FM (Chapter 13),
  both the Python loop and NumPy spend most of their time in `sin`, so
  vectorizing buys only ~8–9× there, not ~50×.
- **Temporaries.** `a*0.5 + b*0.5` allocates intermediates. NumPy can reuse
  ("elide") a temporary in place when it holds the only reference to a large
  array, but chained expressions still cost extra passes over memory. Chapter
  5's `out=` and fused tools (numexpr, numba) remove them.

### Worked example

The example times `saw_python` and `saw_numpy` from the foundations solution
at nine sizes from 16 to 4096 (min of 200 runs each) and fits a straight line
to each:

```
--- 3.1 fit fixed overhead and per-sample cost; predict break-even
  python saw : t0 =  -0.37 µs, c =   62.7 ns/sample
  numpy  saw : t0 =   4.37 µs, c =   16.1 ns/sample
  predicted break-even n* = t0_np / (c_py - c_np) = 102
  first measured size where numpy wins: 128
  block efficiency B/(B+n*): B=64: 39%, B=512: 83%, B=4096: 98%
```

The model predicts the crossover between the measured sizes 64 and 128. It
also extrapolates: at `n = 10⁶` it predicts 4.37 µs + 16.1 ms ≈ 16.1 ms, and
`make solve` measured 17.06 ms for that size. The slightly negative Python
intercept is fit noise (it is smaller than the timer's resolution).

### Exercises

1. Above which block size does NumPy's fixed overhead fall below 10% of the
   per-block cost?
2. The DOCUMENTATION's break-even sweep starts at `n = 10³`. Why does it
   always report the first size?
3. Why is the FM speedup (~8×) so much smaller than the gain speedup (~60×)?

<details><summary>Answers</summary>

1. `n*/(B+n*) < 0.1` gives `B > 9n* ≈ 920`. At 512 the overhead is 17%.
2. `n* ≈ 100 < 1000`: the true crossover lies below the sweep's first point.
3. Both versions pay for two `sin` evaluations per sample. That cost is the
   same order in C whether called from `math.sin` or from NumPy's loop, so
   only the interpreter overhead disappears.

</details>

### Test sketch

```python
def test_overhead_model_predicts_crossover():
    (t0_py, c_py), (t0_np, c_np) = fit_linear(time_saw_python), fit_linear(time_saw_numpy)
    n_star = (t0_np - t0_py) / (c_py - c_np)
    assert 10 < n_star < 1000                       # loose: machine-dependent
    assert first_size_where(numpy_wins) <= 4 * n_star
```

---

## Foundations project: the Lorenz attractor as a dynamical system

### Theory

`ẋ = σ(y−x)`, `ẏ = x(ρ−z) − y`, `ż = xy − βz`, with `σ=10, ρ=28, β=8/3`.

- **Fixed points.** The origin, and `C± = (±√(β(ρ−1)), ±√(β(ρ−1)), ρ−1) =
  (±8.49, ±8.49, 27)`. The two "wings" orbit these unstable spirals. The
  solution maps `z` around 25, close to the true centre of 27.
- **Dissipation (Liouville).** The divergence of the vector field is the
  constant `−(σ+1+β) = −13.667`, so every phase-space volume contracts as
  `V(t) = V(0)·e^{−13.667 t}`. Unlike a Hamiltonian flow, which preserves
  volume, the attractor therefore has zero volume. It is a fractal of
  Kaplan–Yorke dimension `2 + λ₁/|λ₃|`.
- **Chaos.** The largest Lyapunov exponent is `λ₁ ≈ 0.906`. The spectrum is
  `(λ₁, 0, λ₃)` with `λ₁ + λ₃ = −13.667`, because the exponents sum to the
  divergence.
- **What the ear hears.** At 2 Lorenz seconds per audio second, an error
  e-folds every `1/(2λ₁) ≈ 0.55` audio seconds. A one-ulp difference
  (1e-16) grows to O(1) after `ln(10¹⁶)/(2λ₁) ≈ 20` audio seconds. Two
  implementations that differ only in rounding, such as list vs NumPy
  arithmetic or a different summation order, **will** produce different
  chords after ~20 s. Comparing them sample by sample is only meaningful over
  short clips; the solution's 0.75 s Python-vs-NumPy check is well inside
  that horizon.
- **Where vectorization lives in an ODE.** The time axis is sequential. The
  *ensemble* axis is not: many trajectories, perturbation vectors or
  parameter values advance together in one `(3, M)` array. Benettin's
  algorithm below runs 64 trajectories for 10⁴ steps in under half a second
  this way. (Parallel-in-time methods such as Parareal exist, but they trade
  redundant work for parallelism.)
- **RK4 order.** The global error is `C(T)·dt⁴ + D(T)·dt⁵ + …`. The vector
  coefficient `C(T)` depends on the endpoint. When it happens to be small,
  the observed order looks like 5 until `dt` is small enough for the `dt⁴`
  term to dominate. A convergence test should use several endpoints, or the
  sup-norm over the trajectory.

### Worked example

```python
def rk4_ens(s, dt):                  # s has shape (3, M): M trajectories at once
    k1 = lorenz_f(s); k2 = lorenz_f(s + 0.5*dt*k1)
    k3 = lorenz_f(s + 0.5*dt*k2); k4 = lorenz_f(s + dt*k3)
    return s + dt/6 * (k1 + 2*k2 + 2*k3 + k4)
```

```
--- F.1 phase-space volume contracts at exp(div f · t)
  div f = -(σ+1+β) = -13.6667;  V(T)/V(0) at T=0.2: measured 0.065002, exp(div·T) = 0.065002

--- F.2 largest Lyapunov exponent (Benettin, 32 trajectories at once)
  λ1 = 0.902 ± 0.004 (spread 0.86..0.95) over T=100, 64 trajectories in 394 ms
  at 2 Lorenz-s per audio-s: e-folding 0.55 audio s; a 1-ulp (1e-16) difference reaches O(1) after 20 audio s

--- F.3 RK4 is 4th order (solution's lorenz_rk4_step)
  T=0.5: errors 6.50e-03, 3.55e-04, 2.10e-05, 1.29e-06  -> orders 4.20, 4.08, 4.03
  T=1.0: errors 3.67e-03, 9.45e-05, 2.53e-06, 1.72e-07  -> orders 5.28, 5.22, 3.88
```

The 32 base trajectories plus their 32 perturbed partners count as 64. With
the measured `λ₁ = 0.902`, `λ₃ = −13.667 − 0.902 = −14.569` and the
Kaplan–Yorke dimension is `2 + 0.902/14.569 = 2.062`. The `T = 1.0` row is
the pre-asymptotic effect described above: apparent order 5.2, returning to
3.9 at the smallest `dt`.

### Exercises

1. The solution uses `dt = 0.001` Lorenz units. Estimate RK4's local error
   per step and compare it with double-precision rounding.
2. Make the solution's saws band-limited. Which single class from
   `theory_examples.py` would you swap in?
3. The solution checks `saw_python` (wraps the phase every sample) against
   `saw_numpy` (unwrapped `cumsum`, then `% 1`) with `atol=1e-10`. Why does
   that pass, and how could it fail spuriously?

<details><summary>Answers</summary>

1. Local error `~ dt⁵ · |f⁽⁵⁾|`. With `dt⁵ = 10⁻¹⁵` and derivatives of order
   10–100, it is near the 10⁻¹⁶ relative rounding floor: the step is about
   as small as is useful. (RK4's stability limit, `|λ·dt| ≲ 2.8`, is far
   away.)
2. `PolyBLEPSaw(0.0).render(n, freq=fx_n)` takes the per-sample frequency
   array directly, so it is a drop-in replacement. It costs two extra masked
   passes over the signal and gives ~16 dB less aliasing (Chapter 1).
3. Over 0.75 s the unwrapped phase reaches only a few hundred cycles, where
   the float64 ulp is ~10⁻¹³, so the two phases agree to far better than
   10⁻¹⁰. The check is *not* chaos-sensitive: both saws read the same
   frequency array, and Lorenz is integrated once. It could fail spuriously
   if a sample's phase landed within ~10⁻¹³ of an integer. One path would
   then wrap to ~0 (saw −1) and the other to ~1 (saw +1), a difference of 2.
   With ~3·10⁴ samples that is improbable, but not impossible for other
   frequencies.

</details>

### Test sketch

```python
def test_liouville_volume_contraction():
    ratio = evolve_tetrahedron(eps=1e-7, T=0.2, dt=1e-3)
    assert abs(ratio / exp(-(SIG + 1 + BET) * 0.2) - 1) < 1e-4

def test_lyapunov_exponent_in_range():
    assert 0.8 < benettin(M=32, T=100, dt=0.01) < 1.0     # literature 0.9056

def test_rk4_order_is_four():
    orders = convergence_orders(lorenz_rk4_step, T=0.5, dts=[.02, .01, .005, .0025])
    assert all(3.7 < p < 4.3 for p in orders)
```

---

## 4. dtypes & memory: bytes, pages, precision, promotion

### Theory

**Bytes are time, and so are pages.** For a memory-bound kernel, time is
proportional to the bytes moved. Halving the element size halves the time
*if nothing else changes*. Allocation changes something. A fresh array's pages
are not backed by memory until first touched. Each first touch takes a page
fault, in which the kernel zero-fills a page. That costs about 600 ns per
4 KiB page here, roughly four times the cost of streaming the same bytes.

Whether a NumPy temporary gets fresh pages depends on glibc's allocator.
Requests above the dynamic mmap threshold are served by `mmap` and returned
by `munmap` on free, so every such allocation faults again. The threshold
adapts upward when large blocks are freed, but it is capped at **32 MiB** on
64-bit glibc. Below the cap, a repeatedly allocated block of the same size
is recycled from the heap and its pages stay warm. Above it, every call pays
the faults.

This explains the course's Ch 4 numbers, where the float64 version is
~3× slower rather than 2×. A 5M-sample float64 result is 40 MB, above the
cap, so it faults on every call. The float32 result is 20 MB and gets
recycled. Whether a given sub-32 MiB block is recycled also depends on the
heap's history (the trim threshold), which is why the example runs its size
sweep in a fresh interpreter.

**Precision.** float32 has a 24-bit significand, so the relative rounding
error is `≤ 2⁻²⁴`. Its noise floor is *relative*: it is about 150 dB below
the signal at any level. int16's floor is *absolute* (Δ²/12), so its SNR
drops 6 dB per halving of level. This is why mixing engines work in float:
there is no headroom management inside the graph, and quiet tracks are not
degraded.

**Phase accumulators are the exception.** A phase that grows without bound
(`cumsum` of `f/SR`, as in the solution's `saw_numpy`) eventually has a large
exponent, and every addition rounds the increment to the current ulp. Once
the running phase passes 2¹² cycles (9.3 s at 440 Hz), float32's spacing is
2⁻¹¹ cycles. The 440 Hz increment of 0.009977 cycles is then 20.4 ulps and
rounds to 20: a −2.1% (−37 cents) pitch error. It stays there at 2¹³ (10.2
ulps → 10) and 2¹⁴ (5.1 → 5). Wrapping the phase each block keeps it below a
few cycles, where the ulp is ~2⁻²¹. float64 has 29 more bits and is fine for
hours.

**Promotion (NEP 50, NumPy ≥ 2).** Python scalars are *weak*: they take the
array's dtype. NumPy scalars are *strong*.

- `x32 * 0.5` stays float32.
- `x32 * np.float64(0.5)` becomes float64. So does `x32 * gains[i]` when
  `gains` is a float64 array, because indexing returns an `np.float64`.

That second case is the real trap. Under NumPy 1.x, value-based casting kept
both cases float32.

### Worked example

```
--- 4.1 float64 vs float32: allocation vs pure bandwidth
  as in main.py (allocating): f64  14.63 ms, f32   3.16 ms  ratio 4.63
  preallocated out=        : f64   5.02 ms, f32   2.33 ms  ratio 2.16

--- 4.2 first-touch page faults
  fill a fresh 40 MB array:   7.51 ms; refill a warm one:   1.63 ms -> ~602 ns per 4 KiB page
  allocating b = a*0.5 vs preallocated out=, fresh interpreter:
     16 MiB: alloc  1.32 ms, out=  1.29 ms, ratio 1.02
     24 MiB: alloc  1.93 ms, out=  1.90 ms, ratio 1.01
     31 MiB: alloc  2.41 ms, out=  2.68 ms, ratio 0.90
     33 MiB: alloc  5.94 ms, out=  3.00 ms, ratio 1.98
     40 MiB: alloc  5.35 ms, out=  3.19 ms, ratio 1.68

--- 4.3 NEP 50 promotion (NumPy 2.5.3)
  x32 * 0.5 (Python float)       -> float32
  x32 * np.float32(0.5)          -> float32
  x32 * np.float64(0.5)          -> float64
  x32 * f64_array[0]             -> float64
  x32 * np.ones(4) (f64 array)   -> float64
  x32 * 2 (Python int)           -> float32

--- 4.4 float32 phase accumulators: unwrapped cumsum drifts
  440 Hz for 60 s: float32 unwrapped cumsum  -30.756 cents
                    float32 wrapped per 512-block  +0.0024 cents
                    float64 unwrapped cumsum -4.93e-08 cents

--- 4.5 int16 vs float32: fixed vs relative quantization noise
  amplitude  0.999: int16 SNR   98.1 dB, float32 SNR  153.8 dB
  amplitude  0.001: int16 SNR   38.0 dB, float32 SNR  152.0 dB
```

The cliff sits exactly between 31 and 33 MiB. With allocation removed, the
float64/float32 ratio is close to the byte ratio of 2 (1.96–2.6 across
development runs). The −30.8 cents is a time average: the first 9.3 s sit
at smaller exponents with different (mostly positive) rounding, and the rest
sits at the −37-cent plateau derived above.

### Exercises

1. Predict the allocating-vs-`out=` ratio for a float32 array of 10M samples
   (40 MB).
2. At what time does a float32 unwrapped accumulator at 440 Hz first reach
   2¹² cycles, and what does that predict about the −30.8 cent average?
3. Which of these promote float32 to float64 under NumPy 2:
   `x32 + math.pi`, `x32 * x32.mean()`, `x32 * np.float64(2)`,
   `x32 + np.pi`?

<details><summary>Answers</summary>

1. 40 MB is above the 32 MiB cap, so it faults every time: expect ~1.7–2×,
   like the 40 MiB float64 row. The cliff is about bytes, not dtype.
2. `4096 / 440 ≈ 9.3 s`. From there on the error is −37.1 cents, giving
   −37.1 × 50.7/60 ≈ −31.3 cents on average. The two preceding octaves of
   phase (2.3–9.3 s) round the other way: 40.9 → 41 and 81.7 → 82 ulps, both
   about +5.7 cents. They pull the average to about −30.7 cents, matching the
   measured −30.76.
3. Only `x32 * np.float64(2)`. `math.pi` and `np.pi` are Python floats
   (weak), and `x32.mean()` returns an `np.float32`.

</details>

### Test sketch

```python
def test_python_float_is_weak_numpy_float64_is_strong():
    x = np.ones(4, np.float32)
    assert (x * 0.5).dtype == np.float32
    assert (x * np.float64(0.5)).dtype == np.float64

def test_wrapped_float32_accumulator_holds_pitch():
    assert abs(cents_error(wrapped_f32_phase(440, seconds=60))) < 0.01

@pytest.mark.perf
def test_allocation_cliff_above_32_mib():          # glibc-specific; run in a subprocess
    r = alloc_vs_out_ratios(sizes_mib=[24, 31, 33, 40])
    assert min(r[33], r[40]) > 1.25 and min(r[24], r[31]) < 0.8 * min(r[33], r[40])
```

---

## 5. Views, copies, in-place: stride algebra and traffic

### Theory

**A view is an affine map from indices to bytes.** An ndarray is
`(buffer, offset, shape, strides)`, and element `(i, j)` lives at
`offset + i·s₀ + j·s₁`. Slicing with a step multiplies a stride.
`sliding_window_view(x, N)` is the map `(i, j) → (i + j)·8`, giving shape
`(n−N+1, N)` with strides `(8, 8)`: overlapping rows, zero bytes copied.
Taking every `H`-th row multiplies the first stride by `H`. The *logical*
size of a view can far exceed its buffer: the STFT frame view is twice the
signal's bytes. Any arithmetic on it materializes that logical size.

**Aliasing semantics.** When input and output overlap, NumPy (since 1.13)
guarantees the result *as if the inputs had been copied first*, buffering
when necessary. So `a[1:] += a[:-1]` is a pairwise sum, not a running sum.
That is safe, but it means "in-place" can silently allocate a buffer, and a
recurrence cannot be written this way. Recurrences need `np.add.accumulate`,
`cumsum`, or the scans of Chapter 7.

**Traffic model.** A copy moves 8 bytes read plus 8 written, plus 8 more for
the write-allocate read of the destination line on most x86 parts: about 24
bytes of real traffic for 16 "useful" bytes. An in-place update reads and
writes the *same* line, so there is no separate write-allocate: about 16
bytes. `out=buf` has a copy's pattern. Allocation adds the page-fault cost
of Chapter 4.

### Worked example

```
--- 5.1 sliding_window_view is pure stride arithmetic
  base (88200,) strides (8,), 705,600 B
  windows (87177, 1024) strides (8, 8); [::512] -> (171, 1024) strides (4096, 8)
  logical bytes of the frames 1,400,832 B, shares memory: True; after * window: False

--- 5.2 overlapping in-place ops: NumPy guarantees copy semantics
  a[1:] += a[:-1]  -> [0.0, 1.0, 3.0, 5.0, 7.0, 9.0]
  np.cumsum        -> [0.0, 1.0, 3.0, 6.0, 10.0, 15.0]

--- 5.3 gain on 5M float64, timed against a copy of the same size
  np.copyto (reference)      3.18 ms   1.00x copy
  b = a * 0.5 (allocates)    8.74 ms   2.75x copy
  a *= g (in place)          1.71 ms   0.54x copy
  multiply(a, g, out=buf)    3.22 ms   1.01x copy
```

`out=buf` costs exactly one copy, which matches the model. In place is
cheaper than a copy. The model predicts 16/24 = 0.67; the measured 0.54
suggests the 40 MB array partly stays resident in this VM's large last-level
cache between repetitions. The 2.75× of the allocating version is Chapter 4's
page-fault cliff (40 MB > 32 MiB).

### Exercises

1. Find the hidden copy in `x = x[::2] * 2` (from the course's suggested
   exercises), and rewrite it with one allocation fewer.
2. Using `as_strided`, build a view of a 1-D signal whose rows are frames of
   length `N` with hop `H`, *without* `sliding_window_view`. Which invariant
   must you check by hand?
3. Why doesn't `a[1:] += a[:-1]` compute a cumulative sum, even though it
   looks like it should?

<details><summary>Answers</summary>

1. `x[::2]` is a view, and `* 2` allocates a new contiguous array, which is
   the only copy. In-place `x[::2] *= 2` avoids it but modifies the original.
   `np.multiply(x[::2], 2, out=buf)` reuses a scratch buffer.
2. `as_strided(x, shape=((n−N)//H + 1, N), strides=(H·8, 8))`. You must
   check that the last element, `((n−N)//H)·H + N − 1`, is below `n`.
   `as_strided` does not, and an off-by-one reads foreign memory.
3. NumPy detects the overlap and evaluates the right-hand side as if it had
   been copied first, which turns a recurrence into an elementwise op.

</details>

### Test sketch

```python
def test_frames_are_views_with_hop_stride():
    f = sliding_window_view(x, 1024)[::512]
    assert f.strides == (512 * x.itemsize, x.itemsize) and np.shares_memory(f, x)

def test_overlapping_inplace_has_copy_semantics():
    a = np.arange(6.0); a[1:] += a[:-1]
    assert a.tolist() == [0, 1, 3, 5, 7, 9]
```

---

## 6. A synthesis toolbox: phase is the integral of frequency

### Theory

**Instantaneous frequency is a derivative.** For `y = sin(φ(t))`, the
frequency is `φ′(t)/2π`. The course's oscillators compute `sin(2π f t)`,
which is correct only for constant `f`. For a time-varying `f(t)`, the
expression `sin(2π f(t)·t)` has instantaneous frequency `f(t) + t·f′(t)`. A
linear glide from 220 to 880 Hz over 1 s therefore *ends at 1540 Hz*. The
correct oscillator integrates: `φ[n] = 2π Σ_{m<n} f[m]/SR`, a phase
accumulator. (This is the same distinction as between a Hamiltonian's
instantaneous frequency and the accumulated dynamical phase of a driven
oscillator.)

**Accumulator vs closed form, numerically.** A running sum of `f/SR` in
float64 picks up a rounding error of order `n·ε·|φ|`. Over one second at
800 Hz that is about 10⁻⁹ radians: harmless. In float32 it is not (Chapter
4). `PhaseOscillator` wraps the phase once per block, which bounds the
magnitude and therefore the error, and makes every oscillator restartable at
any sample.

**Fourier series of the classic shapes.** The saw has `2/(πk)` at every
harmonic (−6 dB/octave). The square (`sign(sin)`) has `4/(πk)` at odd `k`
only, because it is half-wave symmetric: `x(t + T/2) = −x(t)` kills the even
harmonics. Both have jumps, so both alias (Chapter 1). The triangle is the
integral of the square, with `1/k²` amplitudes and much less aliasing.

**Envelopes are filters in time.** Multiplying by an envelope convolves the
spectrum with the envelope's spectrum. `adsr` uses linear ramps: continuous,
but with a derivative jump at every corner, so its spectrum falls as `1/f²`.
A 10 ms attack spreads energy over about 100 Hz, which is audible as a
click on a pure sine. Analog envelopes are RC charge curves (one-pole
filters, Chapter 7), which is why exponential segments sound "natural".

### Worked example

```python
class PhaseOscillator(Oscillator):
    def render(self, n, freq=None):
        inc = np.broadcast_to(np.asarray(f, dtype=np.float64) / self.sr, (n,))
        acc = np.cumsum(inc)
        phase = (self._phase + (acc - inc)) % 1.0
        self._phase = (self._phase + acc[-1]) % 1.0      # wrap once per block
        return self.amp * self._shape(phase, inc)
```

```
--- 6.1 block-continuity invariant for every Oscillator
  SineOsc      render(3000) vs render(1000)+render(1)+render(1999): max diff 1.1e-11
  NaiveSaw     render(3000) vs render(1000)+render(1)+render(1999): max diff 3.6e-12
  PolyBLEPSaw  render(3000) vs render(1000)+render(1)+render(1999): max diff 3.4e-10
  AdditiveSaw  render(3000) vs render(1000)+render(1)+render(1999): max diff 3.5e-10
  FMOsc        render(3000) vs render(1000)+render(1)+render(1999): max diff 1.5e-11
  FMOsc (accumulated phase) vs main.fm_osc (2π f t), 1 s: max diff 1.6e-09

--- 6.2 instantaneous frequency is dφ/dt: sin(2π f(t) t) is wrong
  glide 220->880 Hz; last 50 ms measured by zero crossings:
    sin(2π f(t) t) :  1500.0 Hz (theory f + t f' avg = 1507.0)
    phase accum.   :   860.0 Hz (theory f avg = 863.5)

--- 6.3 Fourier series of main.saw_osc and main.square_osc (100 Hz)
  k=1: saw 0.6366 (2/πk = 0.6366)   square 1.2732 (4/πk = 1.2732)
  k=2: saw 0.3183 (2/πk = 0.3183)   square 0.0008 (even: 0)
  k=3: saw 0.2122 (2/πk = 0.2122)   square 0.4244 (4/πk = 0.4244)
  k=5: saw 0.1273 (2/πk = 0.1273)   square 0.2546 (4/πk = 0.2546)
```

A few details in this output:

- Zero-crossing counting over 50 ms resolves frequency only in 10 Hz steps,
  which accounts for the 7 Hz and 3.5 Hz gaps to theory.
- The 0.0008 at the square's second harmonic comes from samples that land
  exactly on a jump. There `sin(2πj)` evaluates to about ±10⁻¹³ and
  `np.sign` picks a side, slightly breaking half-wave symmetry. A
  band-limited square puts 0 at the jump.
- The block-continuity diffs (≤ 3.5·10⁻¹⁰) are rounding from wrapping at
  different points. They are larger for PolyBLEP and additive shapes, which
  amplify phase error through steep slopes and high harmonics.

### Exercises

1. Build a band-limited `TriangleOsc` as a leaky integral of a PolyBLEP
   square (a PolyBLEP saw at `φ` minus one at `φ + ½`). What gain and what
   leak does the integrator need?
2. Derive the instantaneous frequency of `main.fm_osc` and show it is
   `fc + I·fm·cos(2π fm t)`.
3. Why does the zero-crossing estimate of the naive glide read *below* the
   1507 Hz average rather than above?

<details><summary>Answers</summary>

1. A unit triangle has slope `±4f`, so the integrator is
   `y ← (1−ε)·y + (4f/SR)·sq`: the gain scales with `f`. The leak puts a pole
   at `1−ε`. It must sit well below the fundamental (`ε ≪ 2πf/SR`), or low
   notes lose amplitude and gain phase shift. It must also be nonzero, so
   that rounding-induced DC does not accumulate. The usual choice is `ε` ∝ `f`.
2. `φ = 2π fc t + I sin(2π fm t)`, so `φ′/2π = fc + I·fm cos(2π fm t)`. The
   peak deviation is `Δf = I·fm`, which is why `I` is called the modulation
   index `β = Δf/fm`.
3. The count is quantized to whole crossings in a 50 ms window (10 Hz bins)
   and truncates the partial cycle at the window's end.

</details>

### Test sketch

```python
@pytest.mark.parametrize("osc", [SineOsc, NaiveSaw, PolyBLEPSaw, AdditiveSaw])
def test_render_is_seamless(osc):
    whole = osc(441.3).render(3000)
    o = osc(441.3); parts = concat(o.render(1000), o.render(1), o.render(1999))
    assert max_abs(whole - parts) < 1e-9

def test_glide_tracks_instantaneous_frequency():
    y = SineOsc(0).render(SR, freq=linspace_glide(220, 880))
    assert abs(zero_cross_freq(y[-SR//20:]) - 863.5) < 10
```

---

## 7. Filters: Z-transform, poles, stability, phase

### Theory

**Z-transform.** A causal LTI filter is fully described by its impulse
response `h[n]`, or equivalently `H(z) = Σ h[n] z⁻ⁿ`. A difference equation
`Σ a_k y[n−k] = Σ b_k x[n−k]` gives the rational transfer function
`H(z) = B(z⁻¹)/A(z⁻¹)`. Its frequency response is `H` on the unit circle,
`z = e^{jω}`. The roots of `B` are the *zeros*, which pull `|H|` down; the
roots of `A` are the *poles*, which push it up.

**Stability.** A causal rational filter is BIBO-stable iff `Σ|h[n]| < ∞`,
iff every pole lies strictly inside the unit circle. For the biquad
denominator `z² + a₁z + a₂`, the Jury conditions give the **stability
triangle**: `|a₂| < 1` and `|a₁| < 1 + a₂`. For complex poles, the pole
radius is `√a₂` and the decay time constant is `−1/ln √a₂` samples.

**Biquad practice.** The RBJ cookbook designs map analog prototypes through
the bilinear transform `s = 2·SR·(1−z⁻¹)/(1+z⁻¹)` with pre-warping, so the
cutoff lands exactly where requested, at the price of compressing
frequencies near Nyquist. The low-pass therefore has a double zero at
`z = −1`. Two common realizations:

- *DF2T* (Direct Form II Transposed): two state variables, good behaviour in
  floating point. It is the default in most libraries.
- *DF1*: keeps input and output histories separately, which is preferred in
  fixed point.

At very low `fc/SR`, both poles crowd toward `z = 1` (`a₁ → −2`, `a₂ → 1`).
Coefficient rounding then moves the poles a lot. State-variable or coupled
forms are the robust choice there.

**The moving average is a CIC filter.** For a moving average of length `k`,
`H(z) = (1/k)(1 − z⁻ᵏ)/(1 − z⁻¹)`: a comb with `k` zeros at the multiples of
`SR/k`, divided by an integrator whose pole at `z = 1` cancels the comb's
zero at DC. Chapter 7's cumsum trick *is* this factorization (Hogenauer's
cascaded integrator-comb). The integrator is only marginally stable, so its
rounding errors random-walk without bound, and any DC offset makes the
running sum grow linearly. Hogenauer's insight was to use two's-complement
integers: wraparound is harmless, because the comb's difference is computed
modulo `2^b` and is exact as long as the *output* fits.

**FIR vs IIR phase.**

- A symmetric FIR (`h[n] = h[k−1−n]`) has exactly linear phase: a constant
  group delay `(k−1)/2` at every frequency, so it is shape-preserving.
- A causal, stable IIR cannot have linear phase. Its group delay
  `τ(ω) = −dφ/dω` varies, peaking near the cutoff.
- Offline, forward–backward filtering (`filtfilt`) gives zero phase with
  magnitude `|H|²`.
- In real time you choose: FIR for phase fidelity at the cost of latency and
  many taps, or IIR for cheap sharp responses with dispersion.

**The "sequential exception" is a scan.** `y[n] = p·y[n−1] + α·x[n]` is the
composition of affine maps `y ↦ p·y + αx`. Composition of affine maps is
associative, so the recurrence is a *prefix scan* (Blelloch), which is
parallelizable. In blocks of `B` samples:

```
y[i] = p^{i+1}·y_prev + Σ_{j≤i} α p^{i−j} x[j]      (i = 0..B−1 within a block)
```

The sum is one `(n/B × B) @ (B × B)` matrix product for *all* blocks at
once. Only the `n/B` block carries remain sequential. The cost is `O(n·B)`
FLOPs in BLAS plus `n/B` interpreter steps, so `B` trades one against the
other. This is the transfer-matrix method of statistical mechanics in
miniature: the partition function of a 1-D chain is a product of local
matrices, and associativity lets you group them however is convenient. GPU
`lfilter` implementations and modern state-space models use the same
algebra.

### Worked example

```
--- 7.1 the moving average is a CIC: comb over integrator
  |H| from FFT of impulse response vs sin(πfk/SR)/(k sin(πf/SR)): max diff 3.3e-16
  first null at SR/k = 436.6 Hz; -3 dB at 193.4 Hz (= 0.443·SR/k)

--- 7.2 the integrator's pole at z=1: cumsum drift and the integer cure
  n=   10,000: max |cumsum trick - convolve| = 1.6e-13
  n=  100,000: max |cumsum trick - convolve| = 1.6e-12
  n=1,000,000: max |cumsum trick - convolve| = 1.4e-11

--- 7.3 RBJ biquad low-pass, fc = 1 kHz, Q = 1/√2
  b = [0.004604, 0.009208, 0.004604]
  a = [1.000000, -1.799096, 0.817512]
  poles [0.89955+0.09124j 0.89955-0.09124j]  |p| = 0.90416 (= √a2 = 0.90416);  zeros [-1. -1.]
  stability triangle: |a2| = 0.8175 < 1, |a1| = 1.7991 < 1 + a2 = 1.8175
  |H(      0 Hz)| =   -0.00 dB
  |H(   1000 Hz)| =   -3.01 dB
  |H(   2000 Hz)| =  -12.39 dB
  |H(  10000 Hz)| =  -43.32 dB
  a2 = 1.01 (outside the triangle): max |h| over n=3900..4000 = 9.7e+08

--- 7.4 FIR vs IIR phase: group delay
  f (Hz)             50      200     1000     3000
  MA k=101        50.00    50.00    50.00    50.00   samples
  biquad LP        9.93    10.29     9.96     1.23   samples

--- 7.5 the 'sequential' one-pole, vectorized as a blocked scan
  pole p = 0.99; τ = -1/ln p = 99.5 samples (2.26 ms); fc ≈ α·SR/2π = 70 Hz
  pure Python loop :   23.83 ms
  blocked scan     :    1.63 ms  (~15x), max diff 3.3e-16

--- 7.6 block-size invariance of every filter Processor
  OnePoleLoop   blocks 1/7/64/513 vs whole: max diff 0.0e+00
  OnePoleScan   blocks 1/7/64/513 vs whole: max diff 2.2e-16
  Biquad        blocks 1/7/64/513 vs whole: max diff 0.0e+00
  MovingAverage blocks 1/7/64/513 vs whole: max diff 2.0e-15
```

Reading it:

- In 7.2 the input has a DC offset of 1, so the running sum grows ∝ `n`, its
  ulp grows ∝ `n`, and the window error grows tenfold per decade. The same
  windows computed with int64 `cumsum` (the hardware CIC approach) are
  bit-exact at `n = 10⁶`.
- The `a₂ = 1.01` filter has pole radius `√1.01`, so `|h|` grows as
  `1.005ⁿ ≈ e^{19.9}` by `n = 4000`, consistent with the 9.7·10⁸ printed.
- The scan matches the loop to 3.3·10⁻¹⁶ (one ulp) at 15× the speed. That
  is the DOCUMENTATION's "NumPy cannot vectorize this", refined: NumPy cannot
  vectorize it *elementwise*.

### Exercises

1. Derive the stability triangle from the requirement that both roots of
   `z² + a₁z + a₂` lie inside `|z| < 1`.
2. The moving average's −3 dB point is `0.443·SR/k`. Derive the constant
   from `|sin(kω/2)/(k sin(ω/2))| = 1/√2` for large `k`.
3. Choose the scan block size `B` that minimizes
   `c_flop·n·B + c_py·n/B`, and evaluate it for `c_flop = 0.1 ns`,
   `c_py = 1 µs`.
4. Why is `MovingAverage`'s block-invariance error (2·10⁻¹⁵) nonzero while
   `Biquad`'s is exactly zero?

<details><summary>Answers</summary>

1. With real roots, require `A(1) = 1 + a₁ + a₂ > 0` and
   `A(−1) = 1 − a₁ + a₂ > 0`, which gives `|a₁| < 1 + a₂`. The product of
   the roots is `a₂`, so `|a₂| < 1`. For complex roots `|z|² = a₂ < 1`,
   which already implies the first condition.
2. For large `k`, `sin(ω/2) ≈ ω/2`, giving `|sinc|` of `x = kω/2π`:
   `sin(πx)/(πx) = 1/√2` at `x ≈ 0.443`.
3. `B* = √(c_py/c_flop) = √(10⁴) = 100`. The implementation uses 64.
4. The cumsum restarts at each block from a different running total, so its
   rounding differs. The biquad performs the identical sequence of floating
   operations regardless of where the blocks split.

</details>

### Test sketch

```python
@pytest.mark.parametrize("make", [OnePoleLoop, OnePoleScan, Biquad, MovingAverage])
def test_block_invariance(make):
    ref = make().run(x, len(x))
    for bs in (1, 7, 64, 513):
        assert max_abs(make().run(x, bs) - ref) < 1e-12

def test_rbj_lowpass_is_butterworth_at_fc():
    b, a = rbj_lowpass(1000, 1/sqrt(2))
    assert all(abs(np.roots(a)) < 1)
    assert abs(db(abs(freqz(b, a, 1000))) + 3.0103) < 1e-3

def test_scan_equals_loop():
    assert np.allclose(OnePoleScan(0.01).run(x, len(x)), OnePoleLoop(0.01).run(x, len(x)), atol=1e-12)
```

---

## 8. The FFT: derivation, eigenstructure, windows

### Theory

**Radix-2 in four lines.** With `w = e^{−2πi/N}`,
`X_k = Σ_n x_n w^{nk}`. Split even and odd `n`:

```
X_k       = E_k + w^k O_k
X_{k+N/2} = E_k − w^k O_k        (w^{N/2} = −1;  E, O are N/2-periodic)
```

where `E`, `O` are the length-`N/2` DFTs of `x[0::2]` and `x[1::2]` (the
Danielson–Lanczos lemma). So `T(N) = 2T(N/2) + O(N)`, which solves to
`O(N log N)`, using `(N/2)·log₂N` butterflies.

`fft_radix2` implements it bottom-up. It keeps an `(m, cols)` array whose
column `c` holds the length-`m` DFT of `x[c::cols]`, and merges column pairs
once per stage. That makes `log₂N` Python iterations of `O(N)` NumPy work.
Production FFTs (pocketfft in NumPy, FFTW) add mixed radices, real-input
packing, cache-blocked orderings and precomputed twiddles. Numerically, the
FFT's rounding error grows like `O(ε log N)`, against `O(ε N)` for the naive
sum: it is both faster and more accurate.

**Eigenstructure.**

- The unitary DFT `F` satisfies `F² = P` (index reversal `n → −n`), so
  `F⁴ = I`, and its eigenvalues lie in `{1, −i, −1, i}`.
- In the continuum, the Fourier transform is `exp(−iπ/2 · N̂)`, where `N̂` is
  the number operator of the quantum harmonic oscillator `H = ½(p² + x²)`.
  The Hermite functions are its eigenfunctions, and the FT is a
  quarter-period of free oscillator evolution: a 90° rotation of phase space.
- The DFT diagonalizes every circulant matrix, because its columns are the
  eigenvectors of the cyclic shift. This is the convolution theorem, and it
  is the same reason plane waves (Bloch states) diagonalize
  translation-invariant Hamiltonians.

**Windowing and leakage.** Observing `N` samples multiplies the signal by a
window, which convolves the spectrum with the window's transform `W(f)`. A
tone off a bin centre spreads into every bin according to `W`'s sidelobes.
That is *leakage*. The trade-offs:

- *Resolution*: mainlobe width, 2 bins null-to-null for rectangular and 4
  for Hann.
- *Dynamic range*: highest sidelobe and its decay rate. A window whose first
  `m` derivatives are continuous at its ends has sidelobes decaying at
  `6(m+1)` dB/octave: 6 for rectangular, 18 for Hann.
- *Scalloping loss*: the amplitude lost when a tone falls midway between
  bins.
- *ENBW*: the equivalent noise bandwidth in bins, which sets how much noise
  each bin collects.

`main.py`'s peak finder uses a rectangular window and suppresses ±5 bins
around each peak. That works because the three tones are equal in level and
far apart. A −40 dB partial next to a loud one would vanish into the
rectangular window's sidelobes.

**Sub-bin estimation.** The nearest bin quantizes frequency to `±SR/(2N)`.
Fitting a parabola to the log-magnitudes of the three bins around a peak
estimates the true centre. The fit is exact for a Gaussian window, whose log
is a parabola, and nearly so for Hann.

### Worked example

```python
def fft_radix2(x):
    X = x.reshape(1, n)
    while X.shape[0] < n:
        half = X.shape[1] // 2
        even, odd = X[:, :half], X[:, half:]
        tw = np.exp(-2j * np.pi * np.arange(X.shape[0]) / (2 * X.shape[0]))[:, None]
        X = np.vstack((even + tw * odd, even - tw * odd))
    return X.ravel()
```

```
--- 8.1 a radix-2 FFT in log2(n) vectorized stages
  n=     8: max |radix2 - np.fft| / √n = 2.0e-17  (12 butterflies)
  n=  1024: max |radix2 - np.fft| / √n = 2.2e-15  (5,120 butterflies)
  n= 65536: max |radix2 - np.fft| / √n = 4.4e-15  (524,288 butterflies)
  naive DFT n=256 11.9 ms (x16 for n=1024); radix-2 n=1024 0.166 ms; np.fft n=1024 0.0129 ms

--- 8.2 the unitary DFT: F^4 = I, eigenvalues in {1, -i, -1, i}
  n=64: ||F^4 - I|| = 2.2e-15; multiplicities {'+1': 17, '-i': 16, '-1': 16, '+i': 15}

--- 8.3 windows: leakage, resolution, scalloping, ENBW
  window        1st null  max sidelobe  scallop   ENBW
  rectangular     1.00 b     -13.26 dB   3.92 dB  1.000
  Hann            2.00 b     -31.47 dB   1.42 dB  1.500
  Hamming         2.00 b     -42.45 dB   1.75 dB  1.363
  Blackman        3.00 b     -58.11 dB   1.10 dB  1.727

--- 8.4 sub-bin frequency: Hann + log-parabolic interpolation
  true  440.00 Hz: nearest bin  440.085 (err +0.085); interpolated  439.993 (err -0.0069)
  true  554.37 Hz: nearest bin  554.480 (err +0.110); interpolated  554.361 (err -0.0088)
  true  659.25 Hz: nearest bin  659.454 (err +0.204); interpolated  659.235 (err -0.0153)
```

Reading it:

- The multiplicities `(N/4+1, N/4, N/4, N/4−1)` for `N ≡ 0 (mod 4)` are the
  classical result of McClellan and Parks.
- The nearest-bin errors (0.085–0.204 Hz) are the quantization to a 1.35 Hz
  grid, always within half a bin (0.67 Hz). Interpolation reduces them
  10–20×.
- Even this didactic radix-2 is roughly 1000× faster than the naive DFT
  at `n = 1024` (11.9 ms × 16 extrapolated, against 0.166 ms), before any
  constant-factor work. `np.fft` is another 13× beyond that.

### Exercises

1. Count real FLOPs for a radix-2 FFT (the conventional figure is
   `5N log₂N`) and place `np.fft` at `n = 1024` on Chapter 2's roofline.
2. Why does the Hann window's sidelobe decay at 18 dB/octave but Hamming's
   at only 6, even though Hamming's *first* sidelobe is lower?
3. Two tones 3 Hz apart, the second 40 dB weaker, analysed with
   `N = 32768` at 44.1 kHz: which window would you choose, and why?

<details><summary>Answers</summary>

1. `5·1024·10 = 51,200` FLOPs in 12.9 µs gives about 4 GFLOP/s. That is
   above the elementwise kernels, because the FFT's AI grows with `log N`
   and the 16 KiB working set stays in L1/L2.
2. Hann goes to zero with zero slope at its ends (continuous `w` and `w′`).
   Hamming is designed to cancel the first sidelobe but keeps a small step at
   its ends (0.08), so its far sidelobes decay like the rectangle's.
3. The bin spacing is 1.35 Hz, so 3 Hz is about 2.2 bins. Hann's mainlobe is
   ±2 bins and its sidelobes at −31 dB would mask the weak tone. Blackman's
   mainlobe (±3 bins) would merge the two. The real answer is a longer `N`,
   or Blackman–Harris with `N` doubled. Resolution and dynamic range cannot
   both be bought from the window alone (Chapter 9's uncertainty relation).

</details>

### Test sketch

```python
@pytest.mark.parametrize("n", [8, 1024, 65536])
def test_radix2_matches_reference(n):
    x = rng.standard_normal(n) + 1j * rng.standard_normal(n)
    assert max_abs(fft_radix2(x) - np.fft.fft(x)) / sqrt(n) < 1e-12

def test_dft_is_quarter_turn():
    F = np.fft.fft(np.eye(64)) / 8
    assert norm(matrix_power(F, 4) - eye(64)) < 1e-12

def test_hann_metrics():
    m = window_metrics(np.hanning(65)[:-1])
    assert abs(m.sidelobe_db + 31.47) < 0.2 and abs(m.enbw - 1.5) < 1e-12
```

---

## 9. The STFT: COLA, uncertainty, detection, Wiener

### Theory

**STFT and overlap-add.** The STFT is
`X[m, k] = Σ_n x[n]·w[n − mH]·e^{−2πikn/N}`. If the frames are left
unmodified, inverse-FFTing and summing them gives `x[n]·Σ_m w[n − mH]`.
Perfect reconstruction therefore needs the **COLA** condition:

```
Σ_m w[n − mH] = C   for all n
```

**COLA in the frequency domain.** By Poisson summation,

```
Σ_m w[n − mH] = (1/H) Σ_j W(j/H) e^{2πi j n/H}
```

so COLA holds iff `W` vanishes at every nonzero multiple of the frame rate
`1/H`. Periodic Hann's transform is zero at all bins except 0 and ±1, so any
hop `N/R` with `R ≥ 2` works. Blackman's transform extends to ±2, so it needs
`R ≥ 3`. Hamming is COLA at `N/2` with `C = 1.08`.

**Weighted overlap-add.** When the spectrum is *modified*, a synthesis window
tapers the edges of each output frame and avoids discontinuities. The
condition then becomes `Σ w_a·w_s = C`, and `√Hann` for both windows is the
standard choice. `main.py` windows only at analysis. That is exact for
identity processing, but after gating the irfft frames are not tapered, so a
WOLA version is a cleaner design. A modified STFT is also generally not the
STFT of *any* signal (it is not "consistent"). Griffin–Lim finds the nearest
signal in the least-squares sense.

**Gabor's uncertainty principle is Heisenberg's.** Normalize a window
`ψ = w/‖w‖`. Its time spread `Δt` (the standard deviation of `|ψ|²`) and
frequency spread `Δf` (that of `|ψ̂|²`) satisfy

```
Δt · Δf ≥ 1/(4π)
```

*Proof sketch.* The operators `t̂` and `f̂ = −(i/2π) d/dt` obey
`[t̂, f̂] = i/(2π)`. The Robertson inequality gives
`Δt·Δf ≥ ½|⟨[t̂, f̂]⟩| = 1/(4π)`. This is `Δx·Δp ≥ ħ/2` with `p = h·f`.
Equality holds only for Gaussians, the coherent states of the harmonic
oscillator.

For the STFT this means a frame cannot be both short (sharp transients) and
narrow (resolve close partials). A rectangular window is the worst case: its
jumps make `|W|² ~ 1/f²`, so `Δf` grows without bound as the band widens.
Wavelets and constant-Q transforms simply choose a different tiling of the
same uncertainty budget.

**Why `4 × median` works: noise statistics.** For Gaussian white noise with
variance `σ²`, each interior STFT bin is a circular complex Gaussian with
`E|X|² = σ²·Σw²`. So `|X|²` is exponential (χ² with 2 degrees of freedom)
and `|X|` is Rayleigh. The Rayleigh median is `σ_R√(2 ln 2)`, and

```
P(|X| > c · median) = exp(−c² ln 2) = 2^{−c²}     →    c = 4:  2⁻¹⁶ = 1.53·10⁻⁵
```

The course's gate is a constant-false-alarm-rate (CFAR) detector, as in
radar: it passes one noise bin in 65,536. The median is the right noise
estimator because its breakdown point is 50%. It stays valid as long as
fewer than half the bins contain signal, and here 1.76% do.

**Wiener filtering.** The linear MMSE estimate of a bin's clean value `S`
from `X = S + N` is `G·X` with `G = P_S/(P_S + P_N)`. It comes from
minimizing `E|G X − S|²`, which gives `G = E[S X*]/E|X|²`. With `P_N = λ`
estimated and `P_S` estimated per bin as `max(|X|² − λ, 0)`,

```
G = max(0, 1 − λ/|X|²)          (power spectral subtraction / ML Wiener)
```

This is MMSE-optimal *given the true PSDs*. With a single noisy observation
per bin, a noise-only bin passes whenever `|X|² > λ`. Since `|X|²/λ` is
Exp(1), that happens with probability `e⁻¹ = 36.8%`. The result is a sky of
isolated surviving bins: *musical noise*. The hard gate's threshold
`(4·median)² = 16 ln2 · λ ≈ 11.1 λ` instead passes noise with probability
`e^{−11.1}`. For a sparse tonal signal the gate wins.

Production denoisers combine both ideas. They use a *decision-directed*
a-priori SNR, smoothing over time, from Ephraim–Malah; noise tracking by
minimum statistics; and gain smoothing across time and frequency. The
oracle Wiener gain, using the true clean spectrum, bounds them all.

### Worked example

```
--- 9.1 the COLA condition Σ_m w[n - mH] = const
  Hann periodic      hop N/2: sum 1.0000, ripple 3.3e-16
  Hann periodic      hop N/4: sum 2.0000, ripple 3.3e-16
  Hann symmetric     hop N/2: sum 0.9990, ripple 1.5e-03
  Hamming periodic   hop N/2: sum 1.0800, ripple 2.1e-16
  √Hann (WOLA: w²)   hop N/2: sum 1.0000, ripple 4.4e-16
  Blackman periodic  hop N/2: sum 0.8400, ripple 3.8e-01
  Blackman periodic  hop N/3: sum 1.2612, ripple 7.0e-05

--- 9.2 identity STFT round trip (main.py's scheme, no gate)
  max interior reconstruction error 5.6e-16

--- 9.3 Gabor: Δt·Δf ≥ 1/(4π) (same inequality as Δx·Δp ≥ ħ/2)
  bound 1/4π = 0.07958
  Gaussian σ=L/10      Δt    72.41 samp  Δf 1.10e-03 cyc/samp  product 0.07958 =  1.000 × bound
  Hann                 Δt   144.70 samp  Δf 5.64e-04 cyc/samp  product 0.08167 =  1.026 × bound
  Blackman             Δt   121.53 samp  Δf 6.57e-04 cyc/samp  product 0.07990 =  1.004 × bound
  rectangular L=1024   Δt   295.60 samp  Δf 8.28e-03 cyc/samp  product 2.44806 = 30.763 × bound
  rectangular L=64     Δt    18.47 samp  Δf 3.31e-02 cyc/samp  product 0.61191 =  7.690 × bound

--- 9.4 why 4×median: Rayleigh statistics of a noise-only STFT
  4,400,732 interior bins; E|X|² / (σ²Σw²) = 0.9998
  median/mean = 0.9393 (Rayleigh: √(2ln2)/√(π/2) = 0.9394)
  P(|X| > 4·median) = 1.45e-05  (theory 2^-16 = 1.53e-05; 64 of 4,400,732 bins)

--- 9.5 spectral gate vs Wiener (same signal, noise and seed as main.py)
  noisy input                    :  17.29 dB
  spectral gate (main.py)        :  32.78 dB  (bins passed  1.76%)
  Wiener, estimated PSD          :  24.15 dB  (bins passed 37.10%)
  Wiener x gate                  :  32.84 dB  (bins passed  1.76%)
  oracle Wiener |S|²/(|S|²+λ)    :  34.38 dB  (bins passed 100.00%)
```

Reading it:

- Blackman at `N/3` shows a 7·10⁻⁵ ripple because 1024 is not divisible by
  3 (hop 341 ≠ 341.33). The theory needs an integer hop that divides `N`.
- The Rayleigh prediction of 67 exceedances (`2⁻¹⁶ × 4.4·10⁶`) against the
  64 observed is well within Poisson scatter (±8).
- Plain Wiener passes 37.10% of bins, close to the `e⁻¹ = 36.8%` derived
  above (plus the 1.8% of genuine signal bins, minus a slightly inflated λ
  estimated from the mixture).
- Multiplying Wiener's soft gain into the gate's support buys only
  0.06 dB. The remaining 1.5 dB to the oracle is the cost of not knowing the
  clean spectrum inside the passed bins.

### Exercises

1. Show that periodic Hann at hop `N/2` sums to exactly 1, using
   `w[n] = sin²(πn/N)`.
2. Convert the Hann window's `Δt` and `Δf` (1024-point frame) to
   milliseconds and hertz. Can this STFT separate two partials 20 Hz apart?
3. Choose `c` so that the gate passes one noise bin per second of audio for
   the course's STFT (171 frames per 2 s, 511 interior bins).
4. Why does the oracle Wiener pass "100%" of bins yet beat the gate?

<details><summary>Answers</summary>

1. `w[n] + w[n + N/2] = sin²(πn/N) + sin²(πn/N + π/2) = sin² + cos² = 1`.
2. `Δt = 144.7/44100 ≈ 3.3 ms` and `Δf = 5.64·10⁻⁴ × 44100 ≈ 24.9 Hz`. A
   20 Hz separation is below `Δf` and also below the 43 Hz bin spacing, so
   no: use a longer frame.
3. There are 85.5 frames/s × 511 bins ≈ 43,700 bins/s. Set
   `2^{−c²} = 1/43,700`, so `c² = log₂ 43,700 ≈ 15.4` and `c ≈ 3.93`. The
   course's `c = 4` is almost exactly "one false bin per second".
4. Its gain is a continuous weight: near 0 for noise bins and near 1 for
   strong signal bins. "Passed" counts `G > 0`, not the energy passed.

</details>

### Test sketch

```python
def test_cola_periodic_hann_half_overlap():
    s = overlap_sum(np.hanning(1025)[:-1], hop=512)
    assert ptp(s[interior]) < 1e-12 and abs(mean(s[interior]) - 1) < 1e-12

def test_gaussian_attains_gabor_bound():
    dt, df = spread(gaussian(L=1024, sigma=102.4))
    assert abs(dt * df * 4 * pi - 1) < 1e-3

def test_gate_false_alarm_rate():
    frac = exceed_fraction(stft(white_noise(100 * SR)), c=4)
    assert 0.5 < frac / 2**-16 < 2

def test_gate_reproduces_main():
    assert abs(snr(gate_denoise(noisy_seed42)) - 32.8) < 0.05
```

---

## 10. Effects: combs, waveshaping, modulation

### Theory

**Two echoes.** `main.echo` computes `y[n] = x[n] + g·x[n−d]`: a single
feed-forward tap, an **FIR comb** `H(z) = 1 + g z⁻ᵈ`. Its parameter is named
`feedback`, but there is no feedback. A true feedback delay is the **IIR
comb** `y[n] = x[n] + g·y[n−d]`, `H(z) = 1/(1 − g z⁻ᵈ)`, which produces an
infinite train of decaying repeats. Its `d` poles sit at radius `g^{1/d}`,
so it is stable iff `|g| < 1`.

Both have teeth every `SR/d` Hz, with extremes `1 ± g` (FIR) and
`1/(1 ∓ g)` (IIR). Their energy gains are `1 + g²` and `1/(1 − g²)` (the
latter by Parseval on the geometric impulse response). Short delays (1–20
ms) make these teeth audible as flanging and chorus. Long delays make them
inaudible, and you hear echoes.

**Lag-`d` recurrences have parallelism `d`.** `y[n]` depends on `y[n−d]`,
never on `y[n−1]`. Any span of at most `d` samples therefore depends only on
the past, and one vectorized operation computes it. The IIR comb runs as
`n/d` NumPy calls instead of `n` Python steps, and is bit-identical to the
loop because it performs the same floating-point operations in the same
order. This is a general principle: the dependency distance of a recurrence
is its available vector width.

**Waveshaping makes harmonics, and harmonics alias.** A memoryless
nonlinearity `g(x)` maps `cos θ` to `Σ c_k cos kθ`.

- If `g` is a polynomial of degree `p`, the expansion stops at `k = p`
  (Chebyshev: `T_k(cos θ) = cos kθ`). Oversampling by `(p+1)/2` is then
  enough to make the waveshaper alias-free.
- `tanh` is not a polynomial. Its harmonics decay but never stop, and they
  fold back exactly as in Chapter 1.
- `tanh` is odd, so a symmetric input produces **only odd harmonics**.
  Even-harmonic "warmth" requires asymmetry, such as a DC bias before the
  shaper.

The cures are oversampling (upsample, shape, low-pass, decimate) or
antiderivative anti-aliasing (ADAA), which replaces `g(x[n])` by the
divided difference of `∫g`.

**Tremolo is AM.** `x·(1 − d/2 + (d/2) sin 2π f_lfo t)` puts sidebands at
`f ± f_lfo`, each with amplitude `d/4` against a carrier of `1 − d/2`. For
`d = 0.5` the ratio is `1/6`, or −15.56 dBc.

### Worked example

```python
class FeedbackComb(RingEcho):                 # y[n] = x[n] + g·y[n−d], vectorized per span ≤ d
    def _store(self, out_seg, src, seg):
        seg[...] = out_seg                    # remember y (RingEcho remembers x)

chain = Chain(RingEcho(d, g), Waveshaper(3.0), Tremolo(5.0, 0.5))
```

```
--- 10.1 main.echo is an FIR comb; a feedback echo is an IIR comb
  d = 6615 samples -> teeth every SR/d = 6.667 Hz
  FIR 1 + g z^-d      : peaks +2.92 dB, notches -4.44 dB, energy gain 1+g² = 1.160
  IIR 1/(1 - g z^-d)  : peaks +4.44 dB, notches -2.92 dB, energy gain 1/(1-g²) = 1.190
  feedback echo, 5 s: Python loop 24.3 ms, chunks of d 0.47 ms (~51x), max diff 0.0e+00

--- 10.2 tanh is odd: only odd harmonics (main.distortion, 1 kHz, 0.8)
  harmonic 1:      0.0 dBc
  harmonic 2:   -310.5 dBc
  harmonic 3:    -14.0 dBc
  harmonic 4:   -308.6 dBc
  harmonic 5:    -25.1 dBc
  harmonic 7:    -35.8 dBc

--- 10.3 waveshaping aliases; 4x oversampling fixes it (5 kHz, drive 3)
  alias/harmonic power: 1x  -24.9 dB   4x oversampled -163.8 dB

--- 10.4 tremolo is AM: sidebands at ±rate (main.tremolo, depth 0.5)
  carrier 0.7500 (1-d/2 = 0.75), sidebands 0.1250/0.1250 (d/4 = 0.125): -15.56 dBc (theory -15.56)

--- 10.5 the whole chain as a Processor, block-invariant
  Chain(echo, tanh, tremolo) at blocks 64/512/4096 vs main.py offline: max diff 3.5e-13
```

The 4× oversampling result uses ideal brick-wall FFT filters on a periodic
signal, so −163.8 dB is the *algorithmic* limit. A real polyphase resampler
would land at its stopband attenuation, typically 80–120 dB. Both
`CourseEcho` and `RingEcho` reproduce `main.echo` bit-for-bit at block sizes
64, 512 and 7000 (larger than the delay, which exercises the ring's wrap
logic).

### Exercises

1. Add a `FeedbackComb` with `g = −0.4`. Where do the peaks move to?
2. A polynomial waveshaper `g(x) = 1.5x − 0.5x³` (soft clip) at 5 kHz:
   which oversampling factor makes it alias-free at 44.1 kHz?
3. Turn the tremolo into a ring modulator (`d = 2`, no offset). What
   happens to the carrier line?

<details><summary>Answers</summary>

1. With `g < 0` the peaks are at `1/(1 − g e^{−jωd})` maxima, where
   `e^{−jωd} = −1`: the odd multiples of `SR/(2d)`, half a tooth over from
   the `g > 0` case.
2. Degree 3 gives harmonics up to 15 kHz. At the base rate, 15 kHz is below
   22.05 kHz, so it is already alias-free with no oversampling. Under
   oversampling by `L` the condition is `p·f0 < L·SR − SR/2`.
3. The carrier term `1 − d/2` vanishes. Only the two sidebands at
   `f ± f_lfo` remain, the classic inharmonic ring-mod sound.

</details>

### Test sketch

```python
def test_ring_echo_bit_exact_with_offline():
    for bs in (64, 512, 7000):
        assert np.array_equal(RingEcho(6615, 0.4).run(dry, bs), course.echo(dry))

def test_feedback_comb_vectorized_equals_loop():
    assert max_abs(FeedbackComb(d, g, len(x)).run(x, len(x)) - python_iir_comb(x, d, g)) == 0

def test_tanh_has_no_even_harmonics():
    a = amp_spectrum(course.distortion(0.8 * sine(1000)))
    assert max(a[2000], a[4000]) < 1e-12 * a[1000]
```

---

## 11. Streaming: latency and deadline math

### Theory

**Latency budget.** A block of `B` samples lasts `B/SR`. The audio driver
double-buffers: the hardware plays block `m` while the callback computes
`m+1` and the input fills `m+2`. The minimum round trip is therefore about
`2B/SR`. Converter filters add their own delay (the decimation and
interpolation filters of sigma-delta converters, typically around a
millisecond), and so does any **algorithmic** latency inside the plugin. An
STFT processor cannot output a sample before its frame is complete, so
`N/SR = 23.2 ms` for the course's denoiser. Lookahead limiters and
linear-phase FIRs have the same property, which they report to the host for
delay compensation.

**The deadline as an inequality.** Each callback must satisfy

```
t₀ + c·B + (jitter) < B/SR      ⟺      utilization U = SR·(t₀ + c·B)/B < 1
```

Python adds a large `t₀` per call (Chapter 3), and its share of the budget is
`n*/(B + n*)`. That is the quantitative reason Python audio callbacks use
large blocks.

**Averages do not matter; tails do.** One missed deadline is one audible
glitch. At `B = 512` there are 310,078 callbacks per hour, so "fewer than one
glitch per hour" means `P(miss) < 3.2·10⁻⁶` per block. That is a
99.9997th-percentile requirement, and no p99 measurement says anything about
it. The engineering consequence is to remove every source of *unbounded*
latency:

- *Allocation.* `malloc` may take locks or fault pages, and every Python
  object allocation advances the GC counters.
- *Garbage collection.* A full collection is stop-the-world and proportional
  to the number of live container objects.
- *Locks.* They invite priority inversion with lower-priority threads.
- *I/O and syscalls.*

Python mitigations are `gc.freeze()` after setup, `gc.disable()` around the
stream, preallocated `out=` buffers, and no Python object churn per block.

**A control-loop view.** When latency sits inside a feedback loop
(monitoring through effects, active noise cancellation, a musician playing
along), it is a pure delay `e^{−iωτ}`. With `τ = 23.2 ms` the phase lag
reaches 180° at `1/(2τ) ≈ 21.5 Hz`, so any loop needing phase margin above a
few Hz is impossible at that block size. This is why ANC runs on dedicated
hardware with latencies of tens of microseconds.

### Worked example

`RingEcho` is `main.StreamingEcho` rebuilt around a preallocated ring buffer
and output buffer. `tracemalloc` measures the bytes allocated per callback.

```
--- 11.1 block size -> period, I/O latency, Python overhead share
  overhead share = n*/(B+n*) with the measured n* = 102 (Ch 3)
   block  period ms  in+out ms  blocks/hour  overhead share
      64       1.45       2.90    2,480,625            61%
     128       2.90       5.80    1,240,312            44%
     256       5.80      11.61      620,156            28%
     512      11.61      23.22      310,078            17%
    1024      23.22      46.44      155,039             9%
    2048      46.44      92.88       77,520             5%
  STFT denoiser (N=1024, hop 512): algorithmic latency N/SR = 23.2 ms before any buffering

--- 11.2 allocation per block: main.StreamingEcho vs RingEcho
  CourseEcho  peak traced alloc  87,728 B; block µs p50   4.1  p99  29.2  max  224.2
  RingEcho    peak traced alloc     820 B; block µs p50   2.8  p99  17.4  max   43.0

--- 11.3 a stop-the-world GC pause vs the deadline
  gc.collect() with 1,000,000 live tuples: 15.1 ms = 1.3 blocks of 512
  < 1 glitch/hour at B=512 needs P(miss per block) < 3.2e-06
```

The allocation numbers are structural and repeat exactly. `StreamingEcho`
concatenates `(4410 + 512)` doubles (39 kB) plus temporaries every block,
while `RingEcho`'s 820 B are the Python view objects for its slices. The
timing tails are not structural and move between runs: in one development
run the allocating version's worst block was 8.8 ms, 76% of the deadline,
while the ring buffer's stayed below 0.1 ms. The GC line is the important
one. With a million live objects (a modest application), one full collection
exceeds an entire 11.6 ms block.

### Exercises

1. Derive the minimum round-trip latency for `B = 128` at 48 kHz with
   double buffering and a 0.5 ms converter delay.
2. A callback's times are exponential with mean 2 ms at `B = 512`. What is
   the expected number of glitches per hour?
3. Make the STFT denoiser streaming. What is its total latency at `B = 512`,
   and which part can you not remove?

<details><summary>Answers</summary>

1. `2 × 128/48000 = 5.33 ms`, plus 0.5 ms, gives about 5.8 ms.
2. `P(T > 11.61 ms) = e^{−11.61/2} = 3.0·10⁻³`. Times 310,078 blocks/h,
   that is about 930 glitches per hour. Exponential tails are fatal: the mean
   is irrelevant.
3. The frame of 1024 samples (23.2 ms) plus I/O buffering (23.2 ms) gives
   about 46 ms. The frame latency is inherent to the time-frequency trade-off
   (Chapter 9); only a shorter `N` reduces it.

</details>

### Test sketch

```python
def test_ring_echo_does_not_allocate_per_block():
    fx = RingEcho(4410, 0.4); fx.process(warmup_block)
    with tracemalloc_peak() as peak:
        for blk in blocks(sig, 512): fx.process(blk)
    assert peak.bytes < 4096            # only transient Python view objects

def test_streaming_matches_offline_for_any_block_size():
    for bs in (1, 64, 512, 7000):
        assert np.array_equal(RingEcho(d, g).run(x, bs), course.echo(x))
```

---

## 12. Profiling: observer effects, Amdahl, statistics

### Theory

**Deterministic profilers perturb what they measure.** `cProfile` installs a
hook that fires on every function call and return. Its overhead is per
*call*, so it inflates call-heavy code far more than loop-heavy code, and
that distorts the *distribution* of time across functions, not just the
total. Sampling profilers (py-spy, perf, Scalene) interrupt at a fixed rate
instead. Their overhead is roughly constant and unbiased across functions,
at the price of statistical error ∝ `1/√samples`.

**Amdahl's law.** If a fraction `p` of the runtime is sped up by `s`,

```
S = 1 / ((1 − p) + p/s)  ≤  1/(1 − p)
```

The ceiling `1/(1−p)` matters more than `s`: after a 94× local win, the
untouched 36% dominates. Re-profile after every fix, because the hotspot has
moved.

**Benchmark statistics.** Interference only ever *adds* time:
`t = t_true + X` with `X ≥ 0`. The minimum of `N` runs is then a consistent
estimator of `t_true` whenever small `X` has nonzero probability, and it is
robust to outliers. The mean is pulled by every outlier. This is why the
course's `bench` and `timeit` report the minimum, and why comparing minima
across batches is stable. For real-time work, flip the logic: the tail (max,
p99.9) is the quantity of interest (Chapter 11), and the minimum is
meaningless.

### Worked example

```
--- 12.1 cProfile's overhead is per CALL, so it distorts call-heavy code
  call-heavy:    9.4 ms plain,   96.4 ms under cProfile (x10.3)
  loop-heavy:    3.9 ms plain,    4.1 ms under cProfile (x1.0)

--- 12.2 Amdahl: predict the pipeline speedup from the hotspot fraction
  hotspot fraction p = 0.639, local speedup s = 94x
  Amdahl 1/((1-p)+p/s) = 2.7x;  measured 2.7x;  ceiling 1/(1-p) = 2.8x

--- 12.3 benchmark statistics: min vs median vs mean
  60 runs of np.sort(200k): min 1.321  median 1.372  mean 1.386  p90 1.432  max 1.646 ms
  batch-to-batch change: min 0.1%, mean 0.2%
```

This run of 12.3 was quiet. In a noisier development run the same
measurement gave `min 0.8%` against `mean 21.2%` batch-to-batch change,
which is the general pattern. The Amdahl pipeline is echo → tanh → tremolo
followed by Chapter 12's pure-Python loudness curve. Vectorizing the
loudness curve (a 94× local win) speeds up the whole pipeline by only 2.7×,
exactly as predicted.

### Exercises

1. In 12.1 the same 200,000 squares are computed both ways. Estimate
   cProfile's overhead per call.
2. A pipeline is 90% FFT and 10% Python glue. You make the FFT 1000× faster.
   What is the overall speedup, and what should you profile next?
3. When is the *median* a better benchmark statistic than the minimum?

<details><summary>Answers</summary>

1. `(96.4 − 9.4) ms / 200,000 ≈ 0.44 µs` per element. Each element costs
   two profiled call/return pairs (the generator resuming, then `sq`), so
   that is about 0.22 µs per profiled call.
2. `1/(0.1 + 0.9/1000) ≈ 9.9×`. Profile the glue, which is now 99% of the
   runtime.
3. When the code's own runtime is genuinely variable (data-dependent
   branches, caches warmed differently per input, GC that the code itself
   causes). Then the minimum measures a best case that users never see.

</details>

### Test sketch

```python
def test_amdahl_predicts_pipeline_speedup():
    p, s = hotspot_fraction(), local_speedup()
    predicted = 1 / ((1 - p) + p / s)
    assert 0.67 < predicted / measured_pipeline_speedup() < 1.5

def test_bench_returns_minimum():
    times = iter([3.0, 1.0, 2.0])
    assert bench_with_clock(fake_clock(times), repeat=3) == 1.0
```

---

## 13. FM synthesis: Bessel sidebands and Carson's rule

### Theory

**Jacobi–Anger.** The generating function of the Bessel functions is

```
e^{iβ sin θ} = Σ_{n=−∞}^{∞} J_n(β) e^{inθ}
```

Taking the imaginary part of `e^{iω_c t} · e^{iβ sin ω_m t}`:

```
sin(ω_c t + β sin ω_m t) = Σ_n J_n(β) sin((ω_c + n ω_m) t)
```

The FM tone is exactly a line spectrum at `fc + n·fm` with amplitudes
`J_n(β)`, where `β = I` is the modulation index. Two identities follow:

- `J_{−n} = (−1)ⁿ J_n`.
- `Σ_n J_n(β)² = 1`, because `|e^{iβ sin θ}| = 1`. This is Parseval:
  modulation redistributes power among the lines but conserves it.

**Bessel functions by quadrature.** `J_n(x) = (1/π)∫_0^π cos(nτ − x sin τ) dτ`.
The integrand is analytic and periodic, and for such integrands the
trapezoid rule converges *geometrically* (Trefethen & Weideman). It is
literally the DFT of `e^{ix sin τ}`, so evaluating Bessel functions and
computing the FM spectrum are the same computation. No SciPy needed.

**Reflected sidebands.** When `fc + n·fm < 0`, the line folds to the
positive axis with a sign flip (`sin(−x) = −sin x`) and interferes with
whatever is already there. With `fc/fm = 4`, the line at 200 Hz holds
`J₋₃ − J₋₅`. This, together with the rectangular-window scalloping of a
32768-point FFT whose bins don't align with 200 Hz multiples, explains why
`main.py` prints asymmetric `k = ±3` magnitudes (2475 vs 3176).

**Carson's rule as stationary phase.** The instantaneous frequency sweeps
`fc ± β·fm`. For `|n| > β`, `J_n(β)` decays super-exponentially beyond an
Airy-type turning point of width `~β^{1/3}`. So the spectrum occupies about
`±(β + 1)·fm`, which is Carson's `BW ≈ 2(β+1)fm` and in practice holds
98–99.9% of the power.

**Carrier nulls.** The carrier vanishes at the zeros of `J₀`. The first,
`j₀,₁ = 2.4048`, is used in broadcasting to *calibrate* the deviation of FM
transmitters (the Bessel-null method).

**The same mathematics elsewhere in physics.**

- An electro-optic phase modulator puts sidebands of amplitude `J_n(β)` on a
  laser line.
- In photon-assisted tunnelling (Tien–Gordon), the probability of absorbing
  `n` photons is `J_n(eV/ħω)²`.
- More generally, these are the Floquet sidebands of any periodically
  phase-driven system.

**Why FM is cheap.** A spectrum of `~2(β+1)+1` lines costs two `sin` calls
per sample regardless of `β`. Additive synthesis of the same spectrum costs
one `sin` per line: 23 at `β = 10`.

### Worked example

```python
def bessel_j(n, x, m=256):          # trapezoid rule, exponentially convergent
    tau = np.linspace(0.0, np.pi, m + 1)
    w = np.full(m + 1, 1.0); w[0] = w[-1] = 0.5
    return (np.cos(n[..., None] * tau - x[..., None] * np.sin(tau)) * w).sum(-1) / m
```

```
--- 13.1 J_n by the trapezoid rule (exponential convergence)
  J0(2.5) = -0.048383776468198  (table -0.048383776468198, diff 5.6e-17)
  J1(2.5) = +0.497094102464274  (table +0.497094102464274, diff 5.6e-17)
  J2(2.5) = +0.446059058439617  (table +0.446059058439617, diff 1.7e-16)
  trapezoid with  4 panels: |J1(2.5) error| = 7.6e-04
  trapezoid with  8 panels: |J1(2.5) error| = 2.0e-11
  trapezoid with 16 panels: |J1(2.5) error| = 0.0e+00

--- 13.2 the FM spectrum IS {J_k(β)}, including reflected sidebands
  k=-3   200 Hz: |X| 0.19710   |J_k| 0.21660   with reflection 0.19710
  k=-2   400 Hz: |X| 0.44183   |J_k| 0.44606   with reflection 0.44183
  k=-1   600 Hz: |X| 0.49632   |J_k| 0.49709   with reflection 0.49632
  k=+0   800 Hz: |X| 0.04851   |J_k| 0.04838   with reflection 0.04851
  k=+1  1000 Hz: |X| 0.49711   |J_k| 0.49709   with reflection 0.49711
  k=+2  1200 Hz: |X| 0.44606   |J_k| 0.44606   with reflection 0.44606
  k=+3  1400 Hz: |X| 0.21660   |J_k| 0.21660   with reflection 0.21660
  max deviation over all sidebands: 1.0e-12

--- 13.3 Carson's rule: power inside fc ± (β+1)fm
      β  K=⌊β+1⌋  power within ±K
    0.5        1           0.9981
    1.0        2           0.9992
    2.5        3           0.9883
    5.0        6           0.9936
   10.0       11           0.9900

--- 13.4 the carrier null: first zero of J0
  j0,1 = 2.404825557696;  FM at β = j0,1: carrier 2.6e-12, first sidebands 0.5191/0.5191 (J1 = 0.5191)
```

Reading it:

- The error drops from 7.6·10⁻⁴ to 2·10⁻¹¹ by doubling the panels once:
  geometric convergence, as promised. The `Σ J_n² = 1` checks hold to 10⁻¹³
  for `β = 1, 2.5, 10`.
- With a 1-second, 1 Hz-bin FFT every line is bin-centred, so the measured
  spectrum equals the reflected-Bessel prediction to 10⁻¹². Even the
  carrier's 0.04851 against `|J₀| = 0.04838` is explained: `J₈(2.5)`
  reflects onto 800 Hz.
- The 13.4 tone uses `fc = 2000`, `fm = 200`, so that no reflected line can
  reach the carrier.

### Exercises

1. For the course's FM brass (`fc = fm = 440`, `I` up to 4), which
   sidebands reflect, and onto what?
2. Derive Carson's rule for `β ≪ 1` from the first-order expansion
   `J₁(β) ≈ β/2`.
3. Using `bessel_j`, find the smallest `β` at which the *first* sidebands
   vanish.

<details><summary>Answers</summary>

1. With a 1:1 ratio, line `n` sits at `(1+n)·440`. `n = −1` is DC. `n ≤ −2`
   reflects onto `|1+n|·440`, so `n = −2` lands on the carrier line at
   440 Hz with a sign flip, `n = −3` on 880 Hz, and so on. A 1:1 FM spectrum
   is therefore harmonic, but its line amplitudes are sums like
   `J₀ − J₋₂`, not single Bessel values.
2. For small `β`, `sin(ωc t + β sin ωm t) ≈ sin ωc t + (β/2)[sin(ωc+ωm)t −
   sin(ωc−ωm)t]`, which is narrowband FM. The bandwidth is `2fm`, matching
   `2(β+1)fm → 2fm`.
3. The first zero of `J₁`, `j₁,₁ ≈ 3.8317`. Bisect on `bessel_j(1, β)` as in
   13.4.

</details>

### Test sketch

```python
def test_bessel_against_table():
    assert abs(bessel_j(1, 2.5) - 0.4970941024642741) < 1e-14

@pytest.mark.parametrize("beta", [1.0, 2.5, 10.0])
def test_sideband_power_is_conserved(beta):
    assert abs(sum(bessel_j(arange(-40, 41), beta)**2) - 1) < 1e-13

def test_fm_spectrum_equals_reflected_bessel():
    a = amp_spectrum(FMOsc(800, 200, 2.5).render(SR))
    for f, amp in reflected_bessel_lines(800, 200, 2.5).items():
        assert abs(a[f] - abs(amp)) < 1e-9
```

---

## Further reading

**Sampling, quantization, dither**
- C. E. Shannon, "Communication in the Presence of Noise", *Proc. IRE*, 1949.
- B. Widrow and I. Kollár, *Quantization Noise*, Cambridge University Press, 2008.
- S. P. Lipshitz, R. A. Wannamaker and J. Vanderkooy, "Quantization and Dither: A Theoretical Survey", *J. Audio Eng. Soc.*, 1992.
- T. Stilson and J. O. Smith, "Alias-Free Digital Synthesis of Classic Analog Waveforms", *Proc. ICMC*, 1996.
- V. Välimäki and A. Huovilainen, "Antialiasing Oscillators in Subtractive Synthesis", *IEEE Signal Processing Magazine*, 2007.

**DSP, filters, the FFT**
- A. V. Oppenheim and R. W. Schafer, *Discrete-Time Signal Processing*, 3rd ed., Pearson, 2010.
- J. O. Smith III, *Introduction to Digital Filters with Audio Applications*, W3K Publishing, 2007.
- J. W. Cooley and J. W. Tukey, "An Algorithm for the Machine Calculation of Complex Fourier Series", *Math. Comp.*, 1965.
- F. J. Harris, "On the Use of Windows for Harmonic Analysis with the Discrete Fourier Transform", *Proc. IEEE*, 1978.
- J. H. McClellan and T. W. Parks, "Eigenvalue and Eigenvector Decomposition of the Discrete Fourier Transform", *IEEE Trans. Audio Electroacoust.*, 1972.
- E. B. Hogenauer, "An Economical Class of Digital Filters for Decimation and Interpolation", *IEEE Trans. ASSP*, 1981.
- R. Bristow-Johnson, "Cookbook Formulae for Audio EQ Biquad Filter Coefficients" (the Audio EQ Cookbook), informal technical note.
- G. E. Blelloch, "Prefix Sums and Their Applications", Carnegie Mellon technical report CMU-CS-90-190, 1990.

**Time-frequency analysis and enhancement**
- D. Gabor, "Theory of Communication", *J. IEE*, 1946.
- L. Cohen, *Time-Frequency Analysis*, Prentice Hall, 1995.
- J. B. Allen, "Short Term Spectral Analysis, Synthesis, and Modification by Discrete Fourier Transform", *IEEE Trans. ASSP*, 1977.
- D. W. Griffin and J. S. Lim, "Signal Estimation from Modified Short-Time Fourier Transform", *IEEE Trans. ASSP*, 1984.
- N. Wiener, *Extrapolation, Interpolation, and Smoothing of Stationary Time Series*, MIT Press, 1949.
- S. F. Boll, "Suppression of Acoustic Noise in Speech Using Spectral Subtraction", *IEEE Trans. ASSP*, 1979.
- Y. Ephraim and D. Malah, "Speech Enhancement Using a Minimum Mean-Square Error Short-Time Spectral Amplitude Estimator", *IEEE Trans. ASSP*, 1984.
- R. Martin, "Noise Power Spectral Density Estimation Based on Optimal Smoothing and Minimum Statistics", *IEEE Trans. Speech Audio Process.*, 2001.

**Audio effects and synthesis**
- U. Zölzer (ed.), *DAFX: Digital Audio Effects*, 2nd ed., Wiley, 2011.
- J. M. Chowning, "The Synthesis of Complex Audio Spectra by Means of Frequency Modulation", *J. Audio Eng. Soc.*, 1973.
- J. R. Carson, "Notes on the Theory of Modulation", *Proc. IRE*, 1922.
- G. N. Watson, *A Treatise on the Theory of Bessel Functions*, 2nd ed., Cambridge University Press, 1944.
- L. N. Trefethen and J. A. C. Weideman, "The Exponentially Convergent Trapezoidal Rule", *SIAM Review*, 2014.

**Performance**
- S. Williams, A. Waterman and D. Patterson, "Roofline: An Insightful Visual Performance Model for Multicore Architectures", *Commun. ACM*, 2009.
- J. D. McCalpin, "Memory Bandwidth and Machine Balance in Current High Performance Computers", *IEEE TCCA Newsletter*, 1995.
- U. Drepper, "What Every Programmer Should Know About Memory", 2007.
- J. D. C. Little, "A Proof for the Queuing Formula: L = λW", *Operations Research*, 1961.
- G. M. Amdahl, "Validity of the Single Processor Approach to Achieving Large Scale Computing Capabilities", *AFIPS Conf. Proc.*, 1967.
- M. Gorelick and I. Ozsvald, *High Performance Python*, 2nd ed., O'Reilly, 2020.
- C. R. Harris et al., "Array Programming with NumPy", *Nature*, 2020.
- NumPy Enhancement Proposal 50, "Promotion Rules for Python Scalars", 2021–2023.

**Dynamical systems**
- E. N. Lorenz, "Deterministic Nonperiodic Flow", *J. Atmos. Sci.*, 1963.
- G. Benettin, L. Galgani, A. Giorgilli and J.-M. Strelcyn, "Lyapunov Characteristic Exponents for Smooth Dynamical Systems and for Hamiltonian Systems", *Meccanica*, 1980.
- S. H. Strogatz, *Nonlinear Dynamics and Chaos*, Addison-Wesley, 1994.
- E. Hairer, S. P. Nørsett and G. Wanner, *Solving Ordinary Differential Equations I*, 2nd ed., Springer, 1993.
