#!/usr/bin/env python3
# ============================================================================
#  theory_examples.py — self-checking worked examples for THEORY.md
# ============================================================================
#
#  Every worked example quoted in THEORY.md lives here. Each one prints what
#  it measured and then CHECKS it; the program exits nonzero if any check
#  fails, so `make theory` can sit in CI next to `make run`.
#
#  Two small interfaces carry most of the code:
#
#    Oscillator  — a stateful source: render(n) continues exactly where the
#                  previous call stopped (sine, naive saw, PolyBLEP saw,
#                  additive band-limited saw, FM).
#    Processor   — a stateful block effect: process(block) -> block, with
#                  state carried across calls (one-pole loop, one-pole scan,
#                  biquad, moving average, echoes, feedback comb, waveshaper,
#                  tremolo, and a Chain of any of them).
#
#  The invariant both interfaces promise, and that this file tests for every
#  implementation: the output must NOT depend on how the timeline is cut into
#  blocks. That is the property a real-time host relies on.
#
#  Timing numbers vary per machine; timing checks are deliberately loose
#  (ratios and orderings, never absolute times). Numerical checks are tight.
#
#  Run from python-audio/:  python3 theory_examples.py   (or: make theory)
# ============================================================================

import abc
import cProfile
import gc
import math
import os
import subprocess
import sys
import tempfile
import tracemalloc
import wave
from time import perf_counter

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "solutions"))
import main as course                       # noqa: E402  (the 13 chapters)
import strange_attractor_saw as lorenz      # noqa: E402  (foundations project)

SR = course.SR
OUT_DIR = os.path.join(HERE, "out")
MACHINE = {}                                # roofline numbers measured in Ch 2

_failures = []
_n_checks = 0


# ===========================================================================
# Harness
# ===========================================================================

def check(cond, what):
    """Record one assertion. Never raises: every example runs, then main()
    exits nonzero if anything failed."""
    global _n_checks
    _n_checks += 1
    print(f"  [{'ok' if cond else 'FAIL'}] {what}")
    if not cond:
        _failures.append(what)


def section(title):
    print("\n" + "=" * 72 + f"\n {title}\n" + "=" * 72)


def example(title):
    print(f"\n--- {title}")


def bench(fn, repeat=5):
    """min-of-N milliseconds (same estimator as main.bench)."""
    return course.bench(fn, repeat=repeat)


def db_pow(ratio):
    return 10.0 * math.log10(ratio)


def db_amp(ratio):
    return 20.0 * math.log10(ratio)


def snr_db(reference, x):
    err = reference - x
    return db_pow(float(np.sum(reference ** 2)) / float(np.sum(err ** 2)))


def amp_spectrum(x):
    """One-sided amplitude spectrum: a sine of amplitude A sitting exactly on
    a bin reads A. With len(x) == SR, bin k is exactly k Hz."""
    a = np.abs(np.fft.rfft(x)) * (2.0 / len(x))
    a[0] *= 0.5
    if len(x) % 2 == 0:
        a[-1] *= 0.5
    return a


def alias_ratio_db(x, f0, sr=SR):
    """Power off the harmonic grid / power on it, for a 1-second periodic
    signal with integer f0 (so every harmonic and every alias is on a bin)."""
    assert len(x) == sr and float(f0).is_integer()
    p = np.abs(np.fft.rfft(x)) ** 2
    p[0] = 0.0
    harmonics = np.arange(int(f0), sr // 2 + 1, int(f0))
    on = p[harmonics].sum()
    p[harmonics] = 0.0
    return db_pow(max(p.sum(), 1e-300) / on)


# ===========================================================================
# Interface 1: Oscillator
# ===========================================================================

class Oscillator(abc.ABC):
    """A stateful signal source. render(n) returns the next n samples;
    consecutive calls continue the waveform without a seam."""

    def __init__(self, sr=SR):
        self.sr = sr

    @abc.abstractmethod
    def render(self, n):
        """Next n samples as float64."""

    @abc.abstractmethod
    def reset(self):
        """Return to phase zero."""


class PhaseOscillator(Oscillator):
    """Phase accumulator in CYCLES, phase in [0, 1). The instantaneous
    frequency is the derivative of phase, so phase = running sum of f/sr —
    never f(t)*t (see Ch 6). Subclasses supply only the waveshape."""

    def __init__(self, freq, sr=SR, amp=1.0):
        super().__init__(sr)
        self.freq = freq
        self.amp = amp
        self.reset()

    def reset(self):
        self._phase = 0.0

    def render(self, n, freq=None):
        f = self.freq if freq is None else freq
        inc = np.broadcast_to(np.asarray(f, dtype=np.float64) / self.sr, (n,))
        acc = np.cumsum(inc)
        phase = (self._phase + (acc - inc)) % 1.0      # phase at sample start
        if n:
            self._phase = (self._phase + acc[-1]) % 1.0  # wrap per block
        return self.amp * self._shape(phase, inc)

    @abc.abstractmethod
    def _shape(self, phase, inc):
        """Map phase (cycles, [0,1)) and increment (cycles/sample) to samples."""


class SineOsc(PhaseOscillator):
    def _shape(self, phase, inc):
        return np.sin(2.0 * np.pi * phase)


class NaiveSaw(PhaseOscillator):
    """2*phase - 1: the course's saw. Its jump has an infinite spectrum, so
    everything above Nyquist folds back as aliasing."""

    def _shape(self, phase, inc):
        return 2.0 * phase - 1.0


def polyblep(t, dt):
    """Two-sample polynomial band-limited step residual (Valimaki 2007).
    t: phase in [0,1), dt: phase increment per sample."""
    out = np.zeros_like(t)
    m = t < dt
    x = t[m] / dt[m]
    out[m] = x + x - x * x - 1.0
    m = t > 1.0 - dt
    x = (t[m] - 1.0) / dt[m]
    out[m] = x * x + x + x + 1.0
    return out


class PolyBLEPSaw(PhaseOscillator):
    """Naive saw minus a polynomial correction on the two samples around
    each wrap: the discontinuity is smoothed at the cost of 2 samples."""

    def _shape(self, phase, inc):
        return 2.0 * phase - 1.0 - polyblep(phase, np.asarray(inc))


class AdditiveSaw(PhaseOscillator):
    """Band-limited reference: the saw's Fourier series truncated below
    Nyquist. 2φ-1 = -(2/π) Σ sin(2πkφ)/k. Exact, alias-free, O(n·K)."""

    def _shape(self, phase, inc):
        k_max = int(0.5 / float(inc[0]))
        if k_max * float(inc[0]) >= 0.5:
            k_max -= 1
        out = np.zeros(len(phase))
        for k in range(1, k_max + 1):
            out += np.sin(2.0 * np.pi * k * phase) / k
        return -(2.0 / np.pi) * out


class FMOsc(Oscillator):
    """Chowning FM with two phase accumulators:
    y = sin(2π φc + I · sin(2π φm)). `index` may be per-sample."""

    def __init__(self, carrier, modulator, index, sr=SR, amp=1.0):
        super().__init__(sr)
        self.fc, self.fm, self.index, self.amp = carrier, modulator, index, amp
        self.reset()

    def reset(self):
        self._pc = 0.0
        self._pm = 0.0

    def _advance(self, phase0, f, n):
        inc = np.full(n, f / self.sr)
        acc = np.cumsum(inc)
        return (phase0 + acc - inc) % 1.0, (phase0 + acc[-1]) % 1.0

    def render(self, n, index=None):
        idx = self.index if index is None else index
        pc, self._pc = self._advance(self._pc, self.fc, n)
        pm, self._pm = self._advance(self._pm, self.fm, n)
        return self.amp * np.sin(2.0 * np.pi * pc
                                 + idx * np.sin(2.0 * np.pi * pm))


# ===========================================================================
# Interface 2: Processor
# ===========================================================================

class Processor(abc.ABC):
    """A stateful block effect. process(block) returns len(block) samples;
    state carries across calls, so the output must not depend on the block
    size. The returned array may be a view of an internal buffer (like a real
    audio callback's output buffer): valid until the next call."""

    @abc.abstractmethod
    def process(self, block):
        """Process one block, updating internal state."""

    @abc.abstractmethod
    def reset(self):
        """Clear all state (silence in the delay lines, zero filter memory)."""

    def run(self, x, block_size):
        """Feed x through in blocks; return the concatenated output."""
        self.reset()
        out = np.empty(len(x))
        for s in range(0, len(x), block_size):
            out[s:s + block_size] = self.process(x[s:s + block_size])
        return out


class OnePoleLoop(Processor):
    """y[i] = y[i-1] + α(x[i] - y[i-1]); H(z) = α / (1 - (1-α) z^-1).
    The course's pure-Python loop, with its state carried across blocks."""

    def __init__(self, alpha):
        self.alpha = alpha
        self.reset()

    def reset(self):
        self.y = 0.0

    def process(self, block):
        a, y = self.alpha, self.y
        out = [0.0] * len(block)
        for i, x in enumerate(block.tolist()):
            y += a * (x - y)
            out[i] = y
        self.y = y
        return np.array(out)


class OnePoleScan(Processor):
    """The SAME recurrence, vectorized as a blocked linear scan.

    Within a chunk of B samples, y[i] = p^(i+1)·y_prev + Σ_j α p^(i-j) x[j]
    with p = 1-α. The sum is one (n/B × B) @ (B × B) matmul for ALL chunks;
    only the chunk-to-chunk carry (n/B scalars) stays sequential. A linear
    recurrence is an associative scan — 'sequential' is not 'unvectorizable'.
    """

    def __init__(self, alpha, chunk=64):
        self.alpha, self.B = alpha, chunk
        p = 1.0 - alpha
        i = np.arange(chunk)
        lag = i[:, None] - i[None, :]
        self.L = np.where(lag >= 0, alpha * p ** np.maximum(lag, 0), 0.0)
        self.decay = p ** (i + 1)               # carry -> position i
        self.pB = p ** chunk
        self.reset()

    def reset(self):
        self.y = 0.0

    def process(self, block):
        n, B = len(block), self.B
        m = -(-n // B)
        X = np.zeros(m * B)
        X[:n] = block
        Z = X.reshape(m, B) @ self.L.T          # zero-state response per chunk
        prev = np.empty(m)
        c = self.y
        last = Z[:, -1]
        for j in range(m):                      # n/B sequential steps, not n
            prev[j] = c
            c = self.pB * c + last[j]
        Y = (Z + prev[:, None] * self.decay).ravel()[:n]
        self.y = float(Y[-1])
        return Y


class Biquad(Processor):
    """Direct Form II Transposed biquad, per-sample Python loop.
    H(z) = (b0 + b1 z^-1 + b2 z^-2) / (1 + a1 z^-1 + a2 z^-2)."""

    def __init__(self, b, a):
        self.b = [float(v) / a[0] for v in b]
        self.a = [1.0] + [float(v) / a[0] for v in a[1:]]
        self.reset()

    def reset(self):
        self.z1 = self.z2 = 0.0

    def process(self, block):
        b0, b1, b2 = self.b
        _, a1, a2 = self.a
        z1, z2 = self.z1, self.z2
        out = [0.0] * len(block)
        for i, x in enumerate(block.tolist()):
            y = b0 * x + z1
            z1 = b1 * x - a1 * y + z2
            z2 = b2 * x - a2 * y
            out[i] = y
        self.z1, self.z2 = z1, z2
        return np.array(out)


class MovingAverage(Processor):
    """Course Ch 7's cumsum trick, streaming: state is the last k-1 inputs.
    H(z) = (1/k)(1 - z^-k)/(1 - z^-1): a comb (zeros) over an integrator."""

    def __init__(self, k):
        self.k = k
        self.reset()

    def reset(self):
        self.hist = np.zeros(self.k - 1)

    def process(self, block):
        x = np.concatenate((self.hist, block))
        c = np.concatenate(([0.0], np.cumsum(x)))
        self.hist = x[len(x) - (self.k - 1):]
        return (c[self.k:] - c[:-self.k]) / self.k


class CourseEcho(Processor):
    """Adapter: main.StreamingEcho behind the Processor interface."""

    def __init__(self, delay, gain):
        self.delay, self.gain = delay, gain
        self.reset()

    def reset(self):
        self.fx = course.StreamingEcho(self.delay, self.gain)

    def process(self, block):
        return self.fx.process(block)


class RingEcho(Processor):
    """The same single-tap echo with ZERO per-block array allocation: a ring
    buffer of the last `delay` inputs and a preallocated output buffer.
    Spans are contiguous until the ring wraps, so the work is vectorized."""

    def __init__(self, delay, gain, max_block=8192):
        self.d, self.g = delay, gain
        self.buf = np.zeros(delay)
        self.out = np.empty(max_block)
        self.w = 0

    def reset(self):
        self.buf[:] = 0.0
        self.w = 0

    def _store(self, out_seg, src, seg):
        seg[...] = src                          # feed-forward: remember x

    def process(self, block):
        n = len(block)
        out = self.out[:n]
        done = 0
        while done < n:
            m = min(n - done, self.d - self.w)
            src = block[done:done + m]
            seg = self.buf[self.w:self.w + m]   # samples from `delay` ago
            o = out[done:done + m]
            np.multiply(seg, self.g, out=o)
            np.add(o, src, out=o)
            self._store(o, src, seg)
            self.w = (self.w + m) % self.d
            done += m
        return out


class FeedbackComb(RingEcho):
    """A TRUE feedback echo y[n] = x[n] + g·y[n-d] (IIR comb). y[n] needs
    y[n-d], never y[n-1], so any span of <= d samples is independent of
    itself: vectorize in chunks of d. Only the stored value changes."""

    def _store(self, out_seg, src, seg):
        seg[...] = out_seg                      # feedback: remember y


class Waveshaper(Processor):
    """Stateless tanh soft clip (main.distortion)."""

    def __init__(self, drive=3.0):
        self.drive = drive

    def reset(self):
        pass

    def process(self, block):
        return course.distortion(block, self.drive)


class Tremolo(Processor):
    """main.tremolo as a stateful processor: its LFO is an Oscillator, so
    the modulation phase survives block boundaries."""

    def __init__(self, rate_hz=5.0, depth=0.5):
        self.depth = depth
        self.lfo = SineOsc(rate_hz)

    def reset(self):
        self.lfo.reset()

    def process(self, block):
        d = self.depth
        return block * (1.0 - d / 2.0 + (d / 2.0) * self.lfo.render(len(block)))


class Chain(Processor):
    """Composite: processors in series."""

    def __init__(self, *stages):
        self.stages = stages

    def reset(self):
        for s in self.stages:
            s.reset()

    def process(self, block):
        for s in self.stages:
            block = s.process(block)
        return block


# ===========================================================================
# Small DSP helpers
# ===========================================================================

def freqz(b, a, f, sr=SR):
    """H(e^{jω}) of b(z^-1)/a(z^-1) at frequencies f (Hz)."""
    z = np.exp(-2j * np.pi * np.asarray(f, dtype=np.float64) / sr)
    num = sum(bk * z ** k for k, bk in enumerate(b))
    den = sum(ak * z ** k for k, ak in enumerate(a))
    return num / den


def group_delay(b, a, f, sr=SR):
    """Exact group delay (samples): τ = Re(Σ k c_k z^k / Σ c_k z^k) for the
    numerator minus the same for the denominator, z = e^{-jω}."""
    z = np.exp(-2j * np.pi * np.asarray(f, dtype=np.float64) / sr)

    def tau(c):
        p = sum(ck * z ** k for k, ck in enumerate(c))
        dp = sum(k * ck * z ** k for k, ck in enumerate(c))
        return np.real(dp / p)
    return tau(b) - tau(a)


def rbj_lowpass(f0, q, sr=SR):
    """Audio-EQ-Cookbook (Bristow-Johnson) second-order low-pass."""
    w0 = 2.0 * np.pi * f0 / sr
    al = np.sin(w0) / (2.0 * q)
    c = np.cos(w0)
    b = [(1 - c) / 2, 1 - c, (1 - c) / 2]
    a = [1 + al, -2 * c, 1 - al]
    return [v / a[0] for v in b], [v / a[0] for v in a]


def quantize(x, bits, dither=None, rng=None):
    """Mid-tread rounding quantizer, full scale [-1, 1), step 2/2^bits.
    dither: None, 'rpdf' (uniform ±½ LSB) or 'tpdf' (sum of two)."""
    step = 2.0 / 2 ** bits
    v = x / step
    if dither == "rpdf":
        v = v + rng.uniform(-0.5, 0.5, len(x))
    elif dither == "tpdf":
        v = v + rng.uniform(-0.5, 0.5, len(x)) + rng.uniform(-0.5, 0.5, len(x))
    return np.round(v) * step


def sine_fit_amp(x, f, sr=SR):
    """Least-squares amplitude of a sine at f (exact for 1 s, integer f)."""
    t = np.arange(len(x)) / sr
    s, c = np.sin(2 * np.pi * f * t), np.cos(2 * np.pi * f * t)
    return 2.0 / len(x) * math.hypot(float(x @ s), float(x @ c))


def bessel_j(n, x, m=256):
    """J_n(x) = (1/π)∫_0^π cos(nτ - x sin τ) dτ by the trapezoid rule. The
    integrand is smooth and periodic, so the rule converges exponentially
    (it is literally the DFT of e^{i x sin τ}: Jacobi-Anger)."""
    tau = np.linspace(0.0, np.pi, m + 1)
    w = np.full(m + 1, 1.0)
    w[0] = w[-1] = 0.5
    n = np.asarray(n, dtype=np.float64)[..., None]
    x = np.asarray(x, dtype=np.float64)[..., None]
    f = np.cos(n * tau - x * np.sin(tau))
    return (f * w).sum(axis=-1) / m


def fft_radix2(x):
    """Iterative radix-2 decimation-in-time FFT, vectorized per stage.

    X has shape (m, cols) with m·cols = n; column c holds the length-m DFT
    of the decimated samples x[c::cols]. Start at m = 1 (the samples are
    their own DFTs). Merging column c (even part) with column c + cols/2
    (odd part) is the Danielson-Lanczos step
        X_k = E_k + w^k O_k,   X_{k+m} = E_k - w^k O_k,   w = e^{-2πi/2m}.
    log2(n) Python iterations, each O(n) of NumPy work: O(n log n)."""
    x = np.asarray(x, dtype=np.complex128)
    n = len(x)
    if n & (n - 1):
        raise ValueError("length must be a power of two")
    X = x.reshape(1, n)          # row = frequency within sub-DFT, col = which
    while X.shape[0] < n:
        half = X.shape[1] // 2
        even, odd = X[:, :half], X[:, half:]
        size = 2 * X.shape[0]
        tw = np.exp(-2j * np.pi * np.arange(X.shape[0]) / size)[:, None]
        X = np.vstack((even + tw * odd, even - tw * odd))
    return X.ravel()


def stft_frames(x, frame, hop, window):
    return sliding_window_view(x, frame)[::hop] * window


def overlap_add(frames, hop, n):
    y = np.zeros(n)
    for i, fr in enumerate(frames):
        y[i * hop:i * hop + len(fr)] += fr
    return y


def lorenz_f(s):
    """Lorenz vector field on a (3, M) ensemble — vectorized ACROSS
    trajectories, the one axis that is not sequential."""
    x, y, z = s
    return np.array((lorenz.LORENZ_SIG * (y - x),
                     x * (lorenz.LORENZ_RHO - z) - y,
                     x * y - lorenz.LORENZ_BET * z))


def rk4_ens(s, dt):
    k1 = lorenz_f(s)
    k2 = lorenz_f(s + 0.5 * dt * k1)
    k3 = lorenz_f(s + 0.5 * dt * k2)
    k4 = lorenz_f(s + dt * k3)
    return s + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)


# ===========================================================================
# Chapter 1 — sampling, aliasing, quantization, dither
# ===========================================================================

def ch1():
    section("Chapter 1 — sampling, aliasing, quantization, dither")

    example("1.1 aliasing: f folds to |f - SR·round(f/SR)|")
    n = SR
    t = np.arange(n) / SR
    for f in (30000.0, SR + 440.0, 22150.0):
        x = np.sin(2 * np.pi * f * t)
        peak = int(np.argmax(np.abs(np.fft.rfft(x))))
        pred = abs(f - SR * round(f / SR))
        print(f"  sine at {f:8.0f} Hz sampled at {SR} -> FFT peak "
              f"{peak:6d} Hz (predicted {pred:.0f})")
        check(peak == pred, f"{f:.0f} Hz aliases to {pred:.0f} Hz")

    example("1.2 band-limited saw: naive vs PolyBLEP vs additive (1 s, 1 Hz bins)")
    print("  alias/harmonic power (dB); 'pred' = folded Fourier tail, see THEORY.md")
    print(f"  {'f0 (Hz)':>8} {'naive':>8} {'pred':>7} {'PolyBLEP':>9} {'pred':>7}"
          f" {'additive':>9}")
    results = {}
    kk = np.arange(1, 2_000_001, dtype=np.float64)
    for f0 in (220, 1661, 4000):
        r = [alias_ratio_db(cls(f0).render(SR), f0)
             for cls in (NaiveSaw, PolyBLEPSaw, AdditiveSaw)]
        K = (SR // 2) // f0
        p_naive = 1.0 / kk ** 2                       # (2/πk)² up to a constant
        p_blep = p_naive * np.sinc(kk * f0 / SR) ** 4  # triangle kernel: sinc²
        pred = [db_pow(p[K:].sum() / p[:K].sum()) for p in (p_naive, p_blep)]
        results[f0] = r + pred
        print(f"  {f0:8d} {r[0]:8.2f} {pred[0]:7.2f} {r[1]:9.2f} {pred[1]:7.2f}"
              f" {r[2]:9.1f}")
    check(all(abs(results[f][0] - results[f][3]) < 0.1 for f in results),
          "naive alias power = the folded 1/k² tail (to 0.1 dB)")
    check(all(abs(results[f][1] - results[f][4]) < 0.5 for f in results),
          "PolyBLEP alias power = the sinc²-weighted tail (to 0.5 dB)")
    check(all(results[f][1] < results[f][0] - 10 for f in results),
          "PolyBLEP cuts aliasing by >10 dB at every f0")
    check(all(results[f][2] < -150 for f in results),
          "additive saw: only a phase-rounding floor (< -150 dB) remains")
    check(results[4000][0] > results[220][0],
          "naive aliasing grows with f0 (fewer harmonics fit below Nyquist)")
    a_naive = amp_spectrum(NaiveSaw(1661).render(SR))
    a_blep = amp_spectrum(PolyBLEPSaw(1661).render(SR))
    worst = 0.0
    for k in (1, 5, 13):
        ideal = 2.0 / (np.pi * k)
        tri = ideal * np.sinc(k * 1661 / SR) ** 2
        worst = max(worst, abs(a_blep[1661 * k] - tri))
        print(f"  1661 Hz harmonic {k:2d}: ideal {ideal:.4f}  naive "
              f"{a_naive[1661 * k]:.4f}  PolyBLEP {a_blep[1661 * k]:.4f}"
              f"  (2/πk)·sinc²(kf0/SR) {tri:.4f}")
    check(worst < 1e-4, "PolyBLEP == saw convolved with a 2-sample triangle")
    check(abs(a_blep[1661] - 2 / np.pi) < 0.01,
          "PolyBLEP keeps the fundamental within 1% of 2/π")

    example("1.3 quantization noise: SNR = 6.02·N + 1.76 dB (full-scale sine)")
    x = np.sin(2 * np.pi * 997.0 * t)
    for bits in (8, 12, 16, 24):
        xs = x * (1.0 - 2.0 / 2 ** bits)       # just under full scale
        snr = snr_db(xs, quantize(xs, bits))
        pred = 6.02 * bits + 1.76
        print(f"  {bits:2d} bits: measured {snr:6.2f} dB   theory {pred:6.2f} dB")
        check(abs(snr - pred) < 0.3, f"{bits}-bit SNR within 0.3 dB of theory")

    example("1.4 main.write_wav truncates toward zero (astype), not round")
    xs = 0.9 * x
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "t.wav")
        course.write_wav(path, xs)
        with wave.open(path, "rb") as w:
            pcm = np.frombuffer(w.readframes(w.getnframes()), dtype=np.int16)
    trunc = snr_db(xs, pcm / 32767.0)
    rounded = snr_db(xs, np.round(xs * 32767.0) / 32767.0)
    print(f"  0.9-amplitude sine through write_wav: SNR {trunc:.2f} dB; "
          f"rounding instead: {rounded:.2f} dB (Δ = {rounded - trunc:.2f} dB)")
    check(abs((rounded - trunc) - 6.02) < 0.3,
          "truncation costs 6 dB (error variance Δ²/3 vs Δ²/12)")

    example("1.5 dither: TPDF makes the error independent of the signal")
    rng = np.random.default_rng(3)
    lsb = 2.0 / 2 ** 16
    quiet = 0.4 * lsb * np.sin(2 * np.pi * 1000.0 * t)
    amp_plain = sine_fit_amp(quantize(quiet, 16), 1000.0) / lsb
    amp_tpdf = sine_fit_amp(quantize(quiet, 16, "tpdf", rng), 1000.0) / lsb
    print(f"  0.40-LSB sine, 16 bit: undithered amplitude {amp_plain:.3f} LSB, "
          f"TPDF-dithered {amp_tpdf:.3f} LSB")
    check(amp_plain == 0.0, "undithered: a sub-LSB sine vanishes entirely")
    check(abs(amp_tpdf - 0.4) < 0.02, "TPDF: the sine survives, unbiased")

    low = 3.3 * lsb * np.sin(2 * np.pi * 1000.0 * t)
    for name, q in (("none", quantize(low, 16)),
                    ("TPDF", quantize(low, 16, "tpdf", rng))):
        a = amp_spectrum(q)
        print(f"  3.3-LSB sine, dither {name:4s}: 3rd harmonic "
              f"{db_amp(a[3000] / a[1000]):6.1f} dBc, 5th "
              f"{db_amp(max(a[5000], 1e-30) / a[1000]):6.1f} dBc")
    a_plain = amp_spectrum(quantize(low, 16))
    a_tp = amp_spectrum(quantize(low, 16, "tpdf", rng))
    check(a_plain[3000] / a_plain[1000] > 10 * a_tp[3000] / a_tp[1000],
          "dither turns harmonic distortion into benign noise")

    u = rng.uniform(0, 1, 400_000)               # input position within an LSB
    xin = u * lsb
    for name in ("rpdf", "tpdf"):
        e = (quantize(xin, 16, name, rng) - xin) / lsb
        bins = np.minimum((u * 10).astype(int), 9)
        var = np.array([e[bins == b].var() for b in range(10)])
        print(f"  {name.upper()}: error variance across the LSB ranges "
              f"{var.min():.3f}..{var.max():.3f} LSB² (mean {e.var():.3f})")
        if name == "tpdf":
            check(var.max() - var.min() < 0.02 and abs(e.var() - 0.25) < 0.01,
                  "TPDF error variance is flat at Δ²/4 (no noise modulation)")
        else:
            check(var.max() - var.min() > 0.15,
                  "RPDF error variance swings with the signal (u(1-u))")


# ===========================================================================
# Chapter 2 — the interpreter tax and the roofline
# ===========================================================================

def ch2():
    section("Chapter 2 — the interpreter tax and the roofline")

    example("2.1 cost per element")
    n = 1_000_000
    lst = [math.sin(0.001 * i) for i in range(n)]
    arr = np.array(lst)
    out = np.empty_like(arr)
    loop_ms, _ = bench(lambda: [s * 0.5 for s in lst], repeat=3)
    np_ms, _ = bench(lambda: np.multiply(arr, 0.5, out=out), repeat=10)
    print(f"  list comprehension gain : {loop_ms * 1e6 / n:6.2f} ns/sample")
    print(f"  numpy gain (out=)       : {np_ms * 1e6 / n:6.2f} ns/sample")
    check(loop_ms > 5 * np_ms, "interpreted gain is >5x the vectorized cost")

    example("2.2 the roofline: one core vs the whole socket")
    big = 1 << 25                               # 32 Mi doubles = 256 MiB
    src = np.ones(big)
    dst = np.empty(big)
    copy_ms, _ = bench(lambda: np.copyto(dst, src), repeat=3)
    bw1 = 16.0 * big / (copy_ms * 1e-3) / 1e9   # STREAM convention: 8 R + 8 W
    huge = np.ones(1 << 26)                     # 512 MiB: beyond the LLC
    dot_ms, _ = bench(lambda: np.dot(huge, huge), repeat=3)
    bw_all = 8.0 * huge.size / (dot_ms * 1e-3) / 1e9
    m = 1024
    A = np.random.default_rng(0).standard_normal((m, m))
    mm_ms, _ = bench(lambda: A @ A, repeat=3)
    peak = 2.0 * m ** 3 / (mm_ms * 1e-3) / 1e9
    MACHINE.update(bw=bw1, peak=peak)
    print(f"  one core, copy (ufunc)    : {bw1:7.1f} GB/s   (np.copyto, 256 MiB)")
    print(f"  all cores, read (BLAS dot): {bw_all:7.1f} GB/s   (np.dot, 512 MiB)")
    print(f"  all cores, dgemm          : {peak:7.1f} GFLOP/s (1024² matmul)")
    print(f"  ridge point peak/BW       : {peak / bw_all:7.1f} FLOP/byte (socket)")

    example("2.3 kernels on the roofline (float64)")
    gain_ms, _ = bench(lambda: np.multiply(src, 0.5, out=dst), repeat=3)
    s32, d32 = src.astype(np.float32), np.empty(big, np.float32)
    g32_ms, _ = bench(lambda: np.multiply(s32, np.float32(0.5), out=d32), repeat=3)
    py_gflops = n / (loop_ms * 1e-3) / 1e9
    rows = [
        ("python gain (list)", 1 / 16, bw1, py_gflops),
        ("numpy gain  float64", 1 / 16, bw1, big / (gain_ms * 1e-3) / 1e9),
        ("numpy gain  float32", 1 / 8, bw1, big / (g32_ms * 1e-3) / 1e9),
    ]
    print(f"  {'kernel':20s} {'AI F/B':>7} {'roof GF/s':>10} {'achieved':>9} {'% roof':>7}")
    for name, ai, bw, got in rows:
        roof = min(peak, ai * bw)
        print(f"  {name:20s} {ai:7.3f} {roof:10.2f} {got:9.2f} {100 * got / roof:6.1f}%")
    check(rows[1][3] > 0.3 * rows[1][1] * bw1,
          "numpy gain reaches >30% of the one-core bandwidth roof")
    check(rows[0][3] < 0.1 * rows[0][1] * bw1,
          "the Python loop is <10% of the same roof: bound by bytecode, not memory")
    check(bw_all > bw1, "the socket out-streams one core (Little's law)")
    check(rows[2][3] > 1.4 * rows[1][3], "float32 doubles AI and ~doubles FLOP/s")
    del src, dst, huge, s32, d32


# ===========================================================================
# Chapter 3 — vectorization: overhead + slope
# ===========================================================================

def ch3():
    section("Chapter 3 — vectorization: t(n) = t0 + c·n")

    example("3.1 fit fixed overhead and per-sample cost; predict break-even")
    sizes = np.array([16, 32, 64, 128, 256, 512, 1024, 2048, 4096])
    py_t, np_t = [], []
    for n in sizes:
        fl = [lorenz.NOTE_ASH4] * int(n)
        fa = np.full(int(n), lorenz.NOTE_ASH4)
        py_t.append(bench(lambda: lorenz.saw_python(fl), repeat=200)[0] * 1e3)
        np_t.append(bench(lambda: lorenz.saw_numpy(fa), repeat=200)[0] * 1e3)
    py_c, py_0 = np.polyfit(sizes, py_t, 1)
    np_c, np_0 = np.polyfit(sizes, np_t, 1)
    n_star = (np_0 - py_0) / (py_c - np_c)
    first_win = next(int(n) for n, a, b in zip(sizes, py_t, np_t) if b < a)
    MACHINE["n_star"] = n_star
    print(f"  python saw : t0 = {py_0:6.2f} µs, c = {py_c * 1e3:6.1f} ns/sample")
    print(f"  numpy  saw : t0 = {np_0:6.2f} µs, c = {np_c * 1e3:6.1f} ns/sample")
    print(f"  predicted break-even n* = t0_np / (c_py - c_np) = {n_star:.0f}")
    print(f"  first measured size where numpy wins: {first_win}")
    check(10 < n_star < 1000, "break-even is O(100) samples, not thousands")
    check(np_0 > py_0, "numpy pays a larger fixed overhead per call")
    eff = [b / (b + n_star) for b in (64, 512, 4096)]
    print("  block efficiency B/(B+n*): " + ", ".join(
        f"B={b}: {e:.0%}" for b, e in zip((64, 512, 4096), eff)))


# ===========================================================================
# Foundations project — the Lorenz attractor
# ===========================================================================

def foundations():
    section("Foundations — Lorenz: dissipation, chaos, integrator order")
    sig, rho, bet = lorenz.LORENZ_SIG, lorenz.LORENZ_RHO, lorenz.LORENZ_BET
    div = -(sig + 1.0 + bet)

    s = np.array([[1.0], [1.0], [1.0]])
    for _ in range(2000):
        s = rk4_ens(s, 0.01)                    # land on the attractor

    example("F.1 phase-space volume contracts at exp(div f · t)")
    eps = 1e-7
    pts = np.hstack([s, s + eps * np.eye(3)])  # base + 3 edge vectors
    T, dt = 0.2, 0.001
    for _ in range(int(round(T / dt))):
        pts = rk4_ens(pts, dt)
    vol = abs(np.linalg.det(pts[:, 1:] - pts[:, :1])) / eps ** 3
    pred = math.exp(div * T)
    print(f"  div f = -(σ+1+β) = {div:.4f};  V(T)/V(0) at T={T}: "
          f"measured {vol:.6f}, exp(div·T) = {pred:.6f}")
    check(abs(vol / pred - 1) < 1e-4, "Liouville: volume ratio matches to 1e-4")

    example("F.2 largest Lyapunov exponent (Benettin, 32 trajectories at once)")
    rng = np.random.default_rng(5)
    M, dt, d0 = 32, 0.01, 1e-8
    base = s + rng.normal(0, 1.0, (3, M))
    for _ in range(1000):
        base = rk4_ens(base, dt)
    v = rng.normal(0, 1, (3, M))
    pert = base + d0 * v / np.linalg.norm(v, axis=0)
    log_sum = np.zeros(M)
    steps, renorm = 10_000, 10
    t0 = perf_counter()
    for i in range(1, steps + 1):
        both = rk4_ens(np.hstack([base, pert]), dt)
        base, pert = both[:, :M], both[:, M:]
        if i % renorm == 0:
            d = np.linalg.norm(pert - base, axis=0)
            log_sum += np.log(d / d0)
            pert = base + (pert - base) * (d0 / d)
    lam = log_sum / (steps * dt)
    el = (perf_counter() - t0) * 1e3
    print(f"  λ1 = {lam.mean():.3f} ± {lam.std() / math.sqrt(M):.3f} "
          f"(spread {lam.min():.2f}..{lam.max():.2f}) over T={steps * dt:.0f}, "
          f"{2 * M} trajectories in {el:.0f} ms")
    check(0.8 < lam.mean() < 1.0, "λ1 ≈ 0.9 (literature: 0.9056)")
    speed = lorenz.LORENZ_SPEED
    print(f"  at {speed:g} Lorenz-s per audio-s: e-folding {1 / (lam.mean() * speed):.2f} "
          f"audio s; a 1-ulp (1e-16) difference reaches O(1) after "
          f"{math.log(1e16) / (lam.mean() * speed):.0f} audio s")

    example("F.3 RK4 is 4th order (solution's lorenz_rk4_step)")
    def integrate(dt, T=1.0):
        x, y, z = 1.0, 1.0, 1.0
        for _ in range(int(round(T / dt))):
            x, y, z = lorenz.lorenz_rk4_step(x, y, z, dt)
        return np.array((x, y, z))
    for T in (0.5, 1.0):
        ref = integrate(0.0001, T)
        errs = [float(np.linalg.norm(integrate(dt, T) - ref))
                for dt in (0.02, 0.01, 0.005, 0.0025)]
        orders = [math.log2(a / b) for a, b in zip(errs, errs[1:])]
        print(f"  T={T}: errors " + ", ".join(f"{e:.2e}" for e in errs)
              + "  -> orders " + ", ".join(f"{o:.2f}" for o in orders))
        if T == 0.5:
            check(all(3.7 < o < 4.3 for o in orders), "observed order ≈ 4 at T=0.5")


# ===========================================================================
# Chapter 4 — dtypes & memory
# ===========================================================================

def ch4():
    section("Chapter 4 — dtypes, bandwidth, precision")

    example("4.1 float64 vs float32: allocation vs pure bandwidth")
    n = 5_000_000
    a64 = np.random.default_rng(42).standard_normal(n)
    a32 = a64.astype(np.float32)
    o64, o32 = np.empty_like(a64), np.empty_like(a32)
    alloc64, _ = bench(lambda: a64 * 0.5 + 0.1)
    alloc32, _ = bench(lambda: a32 * np.float32(0.5) + np.float32(0.1))

    def pre64():
        np.multiply(a64, 0.5, out=o64)
        np.add(o64, 0.1, out=o64)

    def pre32():
        np.multiply(a32, np.float32(0.5), out=o32)
        np.add(o32, np.float32(0.1), out=o32)
    pre64_ms, _ = bench(pre64)
    pre32_ms, _ = bench(pre32)
    print(f"  as in main.py (allocating): f64 {alloc64:6.2f} ms, f32 {alloc32:6.2f} ms"
          f"  ratio {alloc64 / alloc32:.2f}")
    print(f"  preallocated out=        : f64 {pre64_ms:6.2f} ms, f32 {pre32_ms:6.2f} ms"
          f"  ratio {pre64_ms / pre32_ms:.2f}")
    check(1.4 < pre64_ms / pre32_ms < 2.8,
          "with allocation removed, time tracks bytes (ratio ≈ 2)")

    example("4.2 first-touch page faults")
    nb = 40_000_000

    def fresh():
        buf = np.empty(nb // 8)
        buf.fill(1.0)
        return buf
    warm = np.empty(nb // 8)
    warm.fill(0.0)
    fresh_ms, _ = bench(fresh)
    warm_ms, _ = bench(lambda: warm.fill(1.0))
    pages = nb / 4096
    print(f"  fill a fresh 40 MB array: {fresh_ms:6.2f} ms; refill a warm one: "
          f"{warm_ms:6.2f} ms -> ~{(fresh_ms - warm_ms) * 1e6 / pages:.0f} ns per 4 KiB page")
    check(fresh_ms > warm_ms, "first touch costs more than reuse")
    # Run the size sweep in a FRESH interpreter: whether glibc recycles a
    # sub-32 MiB block depends on the heap's history (its dynamic mmap and
    # trim thresholds), so a long-running process gives muddier numbers.
    print("  allocating b = a*0.5 vs preallocated out=, fresh interpreter:")
    probe = (
        "import numpy as np, time\n"
        "def b(f):\n"
        "    t = []\n"
        "    for _ in range(7):\n"
        "        s = time.perf_counter(); f(); t.append(time.perf_counter() - s)\n"
        "    return min(t) * 1e3\n"
        "for mib in (16, 24, 31, 33, 40):\n"
        "    a = np.ones(mib * 2**20 // 8); o = np.empty_like(a)\n"
        "    print(mib, b(lambda: a * 0.5), b(lambda: np.multiply(a, 0.5, out=o)))\n")
    res = subprocess.run([sys.executable, "-c", probe], capture_output=True,
                         text=True, check=True).stdout.split("\n")
    ratios = {}
    for line in filter(None, res):
        mib, t_alloc, t_pre = line.split()
        ratios[int(mib)] = float(t_alloc) / float(t_pre)
        print(f"    {int(mib):3d} MiB: alloc {float(t_alloc):5.2f} ms, out= "
              f"{float(t_pre):5.2f} ms, ratio {ratios[int(mib)]:.2f}")
    check(ratios[40] > 1.25 and ratios[33] > 1.25,
          "above 32 MiB every allocation is a fresh mmap: always page-faults")
    check(min(ratios[24], ratios[31]) < 0.8 * min(ratios[33], ratios[40]),
          "below 32 MiB glibc recycles the block: no faults (the cliff)")

    example("4.3 NEP 50 promotion (NumPy " + np.__version__ + ")")
    x32 = np.ones(4, np.float32)
    cases = [("x32 * 0.5 (Python float)", x32 * 0.5),
             ("x32 * np.float32(0.5)", x32 * np.float32(0.5)),
             ("x32 * np.float64(0.5)", x32 * np.float64(0.5)),
             ("x32 * f64_array[0]", x32 * np.arange(3.0)[1]),
             ("x32 * np.ones(4) (f64 array)", x32 * np.ones(4)),
             ("x32 * 2 (Python int)", x32 * 2)]
    for name, r in cases:
        print(f"  {name:30s} -> {r.dtype}")
    check(cases[0][1].dtype == np.float32,
          "a bare Python float is 'weak': float32 stays float32")
    check(cases[2][1].dtype == np.float64 and cases[3][1].dtype == np.float64,
          "a NumPy float64 scalar (incl. one indexed out of an array) promotes")

    example("4.4 float32 phase accumulators: unwrapped cumsum drifts")
    f, T = 440.0, 60.0
    n = int(SR * T)
    inc32 = np.float32(f / SR)

    def cents(total_cycles, samples):
        return 1200.0 * math.log2(total_cycles / (samples * f / SR))
    ph32 = np.cumsum(np.full(n, inc32, dtype=np.float32), dtype=np.float32)
    c_unwrapped = cents(float(ph32[-1]), n)
    B = 512
    blk = np.cumsum(np.full(B, inc32, dtype=np.float32), dtype=np.float32)
    c_block = cents(float(blk[-1]) * (n // B), (n // B) * B)
    ph64 = np.cumsum(np.full(n, f / SR))
    c64 = cents(float(ph64[-1]), n)
    print(f"  440 Hz for {T:.0f} s: float32 unwrapped cumsum {c_unwrapped:+8.3f} cents")
    print(f"                    float32 wrapped per {B}-block {c_block:+8.4f} cents")
    print(f"                    float64 unwrapped cumsum {c64:+.2e} cents")
    check(abs(c_unwrapped) > 100 * abs(c_block),
          "wrapping per block removes the float32 drift")
    check(abs(c64) < 1e-6, "float64 cumsum is exact enough for hours")

    example("4.5 int16 vs float32: fixed vs relative quantization noise")
    t = np.arange(SR) / SR
    for A in (0.999, 1e-3):
        x = A * np.sin(2 * np.pi * 997.0 * t)
        s16 = snr_db(x, np.round(x * 32767.0) / 32767.0)
        s32 = snr_db(x, x.astype(np.float32).astype(np.float64))
        print(f"  amplitude {A:6.3f}: int16 SNR {s16:6.1f} dB, float32 SNR {s32:6.1f} dB")
    check(s32 > 140, "float32 SNR stays ~150 dB at -60 dBFS (scale-invariant)")


# ===========================================================================
# Chapter 5 — views, copies, in-place
# ===========================================================================

def ch5():
    section("Chapter 5 — strides, aliasing, bytes moved")

    example("5.1 sliding_window_view is pure stride arithmetic")
    noisy = np.zeros(88_200)
    v = sliding_window_view(noisy, 1024)
    f = v[::512]
    print(f"  base {noisy.shape} strides {noisy.strides}, {noisy.nbytes:,} B")
    print(f"  windows {v.shape} strides {v.strides}; [::512] -> {f.shape} "
          f"strides {f.strides}")
    print(f"  logical bytes of the frames {f.size * 8:,} B, shares memory: "
          f"{np.shares_memory(f, noisy)}; after * window: "
          f"{np.shares_memory(f * np.ones(1024), noisy)}")
    check(f.strides == (512 * 8, 8) and np.shares_memory(f, noisy),
          "frames[::hop] has strides (hop·8, 8) over the same buffer")

    example("5.2 overlapping in-place ops: NumPy guarantees copy semantics")
    a = np.arange(6.0)
    a[1:] += a[:-1]
    print(f"  a[1:] += a[:-1]  -> {a.tolist()}")
    print(f"  np.cumsum        -> {np.cumsum(np.arange(6.0)).tolist()}")
    check(a.tolist() == [0, 1, 3, 5, 7, 9],
          "overlap is resolved as if the RHS were copied (not a scan)")

    example("5.3 gain on 5M float64, timed against a copy of the same size")
    n = 5_000_000
    big = np.random.default_rng(1).standard_normal(n)
    buf = np.empty_like(big)
    copy_ms, _ = bench(lambda: np.copyto(buf, big))
    alloc_ms, _ = bench(lambda: big * 0.5)

    def inplace():
        np.multiply(big, 1.0, out=big)
    inplace_ms, _ = bench(inplace)
    out_ms, _ = bench(lambda: np.multiply(big, 0.5, out=buf))
    print(f"  {'np.copyto (reference)':24s} {copy_ms:6.2f} ms   1.00x copy")
    for name, ms in (("b = a * 0.5 (allocates)", alloc_ms),
                     ("a *= g (in place)", inplace_ms),
                     ("multiply(a, g, out=buf)", out_ms)):
        print(f"  {name:24s} {ms:6.2f} ms   {ms / copy_ms:4.2f}x copy")
    check(alloc_ms > 1.5 * out_ms, "the allocation, not the multiply, dominates b = a*0.5")
    check(out_ms < 2.0 * copy_ms, "a preallocated gain costs about one copy")


# ===========================================================================
# Chapter 6 — oscillators
# ===========================================================================

def ch6():
    section("Chapter 6 — the Oscillator interface")

    example("6.1 block-continuity invariant for every Oscillator")
    makers = [lambda: SineOsc(441.3), lambda: NaiveSaw(441.3),
              lambda: PolyBLEPSaw(441.3), lambda: AdditiveSaw(441.3),
              lambda: FMOsc(441.3, 220.7, 2.0)]
    for mk in makers:
        whole = mk().render(3000)
        o = mk()
        parts = np.concatenate([o.render(1000), o.render(1), o.render(1999)])
        err = float(np.max(np.abs(whole - parts)))
        name = type(mk()).__name__
        print(f"  {name:12s} render(3000) vs render(1000)+render(1)+render(1999): "
              f"max diff {err:.1e}")
        check(err < 1e-9, f"{name} is seamless across blocks")
    fm_ref = course.fm_osc(800.0, 200.0, 2.5, 1.0)
    fm_new = FMOsc(800.0, 200.0, 2.5).render(SR)
    fm_err = float(np.max(np.abs(fm_ref - fm_new)))
    print(f"  FMOsc (accumulated phase) vs main.fm_osc (2π f t), 1 s: "
          f"max diff {fm_err:.1e}")
    check(fm_err < 1e-7, "accumulator and closed form agree to 1e-7 over 1 s")

    example("6.2 instantaneous frequency is dφ/dt: sin(2π f(t) t) is wrong")
    T = 1.0
    t = np.arange(int(SR * T)) / SR
    f_t = 220.0 + 660.0 * t / T                  # linear glide 220 -> 880 Hz
    wrong = np.sin(2 * np.pi * f_t * t)
    right = SineOsc(0.0).render(len(t), freq=f_t)

    def zc_freq(x, lo):
        seg = x[int(lo * SR):]
        crossings = np.count_nonzero(np.diff(np.signbit(seg)))
        return crossings / 2.0 / (len(seg) / SR)
    f_wrong, f_right = zc_freq(wrong, 0.95), zc_freq(right, 0.95)
    print(f"  glide 220->880 Hz; last 50 ms measured by zero crossings:")
    print(f"    sin(2π f(t) t) : {f_wrong:7.1f} Hz (theory f + t f' avg = "
          f"{220 + 1320 * 0.975:.1f})")
    print(f"    phase accum.   : {f_right:7.1f} Hz (theory f avg = "
          f"{220 + 660 * 0.975:.1f})")
    check(abs(f_wrong - 1507.0) < 15 and abs(f_right - 863.5) < 10,
          "naive glide overshoots to ~1.75x; the accumulator tracks f(t)")

    example("6.3 Fourier series of main.saw_osc and main.square_osc (100 Hz)")
    a_saw = amp_spectrum(course.saw_osc(100.0, 1.0))
    a_sq = amp_spectrum(course.square_osc(100.0, 1.0))
    for k in (1, 2, 3, 5):
        print(f"  k={k}: saw {a_saw[100 * k]:.4f} (2/πk = {2 / (np.pi * k):.4f})"
              f"   square {a_sq[100 * k]:.4f} "
              f"({'4/πk = %.4f' % (4 / (np.pi * k)) if k % 2 else 'even: 0'})")
    check(all(abs(a_saw[100 * k] - 2 / (np.pi * k)) < 0.002 for k in (1, 2, 3, 5)),
          "saw harmonics fall as 1/k (-6 dB/octave)")
    check(a_sq[200] < 1e-3 and abs(a_sq[300] - 4 / (3 * np.pi)) < 0.003,
          "square: odd harmonics only, 4/(πk)")

    os.makedirs(OUT_DIR, exist_ok=True)
    sweep = np.geomspace(200.0, 8000.0, 3 * SR)
    for cls, name in ((NaiveSaw, "saw_naive.wav"), (PolyBLEPSaw, "saw_polyblep.wav")):
        course.write_wav(os.path.join(OUT_DIR, name),
                         0.5 * cls(0.0).render(len(sweep), freq=sweep))
    print("  wrote out/saw_naive.wav and out/saw_polyblep.wav (200 -> 8000 Hz "
          "sweep: listen for falling alias tones in the naive one)")


# ===========================================================================
# Chapter 7 — filters
# ===========================================================================

def ch7():
    section("Chapter 7 — Z-transform, poles, stability, phase")

    example("7.1 the moving average is a CIC: comb over integrator")
    k = 101
    imp = np.zeros(4096)
    imp[0] = 1.0
    h = MovingAverage(k).run(imp, 4096)
    f = np.fft.rfftfreq(4096, 1 / SR)
    H_fft = np.abs(np.fft.rfft(h))
    w = np.pi * f / SR
    with np.errstate(invalid="ignore", divide="ignore"):
        H_th = np.abs(np.sin(k * w) / (k * np.sin(w)))
    H_th[0] = 1.0
    print(f"  |H| from FFT of impulse response vs sin(πfk/SR)/(k sin(πf/SR)): "
          f"max diff {np.max(np.abs(H_fft - H_th)):.1e}")
    fine = np.linspace(1.0, SR / k, 20001)
    Hf = np.abs(np.sin(k * np.pi * fine / SR) / (k * np.sin(np.pi * fine / SR)))
    f3 = fine[np.argmin(np.abs(Hf - 1 / math.sqrt(2)))]
    print(f"  first null at SR/k = {SR / k:.1f} Hz; -3 dB at {f3:.1f} Hz "
          f"(= {f3 * k / SR:.3f}·SR/k)")
    check(np.max(np.abs(H_fft - H_th)) < 1e-12, "CIC response formula holds")

    example("7.2 the integrator's pole at z=1: cumsum drift and the integer cure")
    rng = np.random.default_rng(7)
    for n in (10_000, 100_000, 1_000_000):
        x = 1.0 + rng.standard_normal(n)        # DC makes the running sum grow
        c = np.concatenate(([0.0], np.cumsum(x)))
        fast = (c[k:] - c[:-k]) / k
        exact = np.convolve(x, np.ones(k) / k, mode="valid")
        print(f"  n={n:>9,}: max |cumsum trick - convolve| = "
              f"{np.max(np.abs(fast - exact)):.1e}")
        if n == 10_000:
            e_small = np.max(np.abs(fast - exact))
    e_big = np.max(np.abs(fast - exact))
    check(e_big > 10 * e_small, "error grows with n: rounding random-walks at z=1")
    xi = np.round(x * 2 ** 20).astype(np.int64)
    ci = np.concatenate(([0], np.cumsum(xi)))
    check(np.array_equal(ci[k:] - ci[:-k], np.convolve(xi, np.ones(k, np.int64),
                                                       mode="valid")),
          "integer (wraparound) integrator: window sums exact at n=1e6")

    example("7.3 RBJ biquad low-pass, fc = 1 kHz, Q = 1/√2")
    b, a = rbj_lowpass(1000.0, 1 / math.sqrt(2))
    poles = np.roots(a)
    zeros = np.roots(b)
    print(f"  b = [{', '.join(f'{v:.6f}' for v in b)}]")
    print(f"  a = [{', '.join(f'{v:.6f}' for v in a)}]")
    print(f"  poles {np.round(poles, 5)}  |p| = {abs(poles[0]):.5f} (= √a2 = "
          f"{math.sqrt(a[2]):.5f});  zeros {np.round(zeros.real, 5)}")
    print(f"  stability triangle: |a2| = {abs(a[2]):.4f} < 1, |a1| = {abs(a[1]):.4f}"
          f" < 1 + a2 = {1 + a[2]:.4f}")
    for fq in (0.0, 1000.0, 2000.0, 10000.0):
        print(f"  |H({fq:7.0f} Hz)| = {db_amp(abs(freqz(b, a, fq))):7.2f} dB")
    check(np.all(np.abs(poles) < 1), "poles inside the unit circle")
    check(abs(db_amp(abs(freqz(b, a, 1000.0))) + 3.0103) < 1e-3,
          "Butterworth Q: exactly -3.01 dB at fc")
    bq = Biquad(b, a)
    imp = np.zeros(8192)
    imp[0] = 1.0
    hb = bq.run(imp, 8192)
    Hb = np.fft.rfft(hb)
    check(np.max(np.abs(Hb - freqz(b, a, np.fft.rfftfreq(8192, 1 / SR)))) < 1e-9,
          "DF2T impulse response reproduces H(e^jω)")
    bad = Biquad([1.0, 0.0, 0.0], [1.0, a[1], 1.01])
    hbad = bad.run(imp[:4000], 4000)
    grown = float(np.max(np.abs(hbad[-100:])))
    print(f"  a2 = 1.01 (outside the triangle): max |h| over n=3900..4000 = {grown:.1e}")
    check(grown > 1e3, "a pole outside |z|=1 diverges")

    example("7.4 FIR vs IIR phase: group delay")
    ma_b, ma_a = list(np.ones(k) / k), [1.0]
    fs = (50.0, 200.0, 1000.0, 3000.0)
    gd_ma = group_delay(ma_b, ma_a, fs)
    gd_bq = group_delay(b, a, fs)
    print("  f (Hz)      " + "".join(f"{x:>9.0f}" for x in fs))
    print("  MA k=101    " + "".join(f"{x:9.2f}" for x in gd_ma) + "   samples")
    print("  biquad LP   " + "".join(f"{x:9.2f}" for x in gd_bq) + "   samples")
    check(np.allclose(gd_ma, (k - 1) / 2), "symmetric FIR: constant (k-1)/2 delay")
    check(gd_bq.max() - gd_bq.min() > 3, "IIR: delay varies with frequency")

    example("7.5 the 'sequential' one-pole, vectorized as a blocked scan")
    alpha = 0.01
    tau = -1.0 / math.log(1 - alpha)
    print(f"  pole p = {1 - alpha}; τ = -1/ln p = {tau:.1f} samples "
          f"({1e3 * tau / SR:.2f} ms); fc ≈ α·SR/2π = {alpha * SR / (2 * np.pi):.0f} Hz")
    x = np.random.default_rng(7).standard_normal(200_000)
    loop_ms, y_loop = bench(lambda: OnePoleLoop(alpha).run(x, len(x)), repeat=1)
    scan_ms, y_scan = bench(lambda: OnePoleScan(alpha).run(x, len(x)))
    print(f"  pure Python loop : {loop_ms:7.2f} ms")
    print(f"  blocked scan     : {scan_ms:7.2f} ms  (~{loop_ms / scan_ms:.0f}x), "
          f"max diff {np.max(np.abs(y_loop - y_scan)):.1e}")
    check(np.allclose(y_loop, y_scan, atol=1e-12), "scan == loop to 1e-12")
    check(scan_ms < loop_ms, "the scan beats the interpreted loop")

    example("7.6 block-size invariance of every filter Processor")
    x = np.random.default_rng(8).standard_normal(5000)
    for mk in (lambda: OnePoleLoop(0.05), lambda: OnePoleScan(0.05, 16),
               lambda: Biquad(b, a), lambda: MovingAverage(31)):
        p = mk()
        ref = p.run(x, len(x))
        worst = max(np.max(np.abs(p.run(x, bs) - ref)) for bs in (1, 7, 64, 513))
        print(f"  {type(p).__name__:13s} blocks 1/7/64/513 vs whole: max diff {worst:.1e}")
        check(worst < 1e-12, f"{type(p).__name__} block-invariant")


# ===========================================================================
# Chapter 8 — the FFT
# ===========================================================================

def ch8():
    section("Chapter 8 — radix-2 derivation, eigenstructure, windows")

    example("8.1 a radix-2 FFT in log2(n) vectorized stages")
    rng = np.random.default_rng(0)
    for n in (8, 1024, 65536):
        x = rng.standard_normal(n) + 1j * rng.standard_normal(n)
        err = np.max(np.abs(fft_radix2(x) - np.fft.fft(x))) / np.sqrt(n)
        print(f"  n={n:6d}: max |radix2 - np.fft| / √n = {err:.1e}  "
              f"({n // 2 * int(math.log2(n)):,} butterflies)")
        check(err < 1e-12, f"radix-2 matches np.fft at n={n}")
    x256 = rng.standard_normal(256)
    dft_ms, _ = bench(lambda: course.naive_dft(x256.tolist()), repeat=1)
    x = rng.standard_normal(1024)
    r2_ms, _ = bench(lambda: fft_radix2(x), repeat=20)
    np_ms, _ = bench(lambda: np.fft.fft(x), repeat=20)
    print(f"  naive DFT n=256 {dft_ms:.1f} ms (x16 for n=1024); radix-2 n=1024 "
          f"{r2_ms:.3f} ms; np.fft n=1024 {np_ms:.4f} ms")

    example("8.2 the unitary DFT: F^4 = I, eigenvalues in {1, -i, -1, i}")
    n = 64
    F = np.fft.fft(np.eye(n)) / math.sqrt(n)
    F4 = np.linalg.matrix_power(F, 4)
    ev = np.linalg.eigvals(F)
    counts = {lab: int(np.sum(np.abs(ev - val) < 1e-8))
              for lab, val in (("+1", 1), ("-i", -1j), ("-1", -1), ("+i", 1j))}
    print(f"  n={n}: ||F^4 - I|| = {np.linalg.norm(F4 - np.eye(n)):.1e}; "
          f"multiplicities {counts}")
    check(np.linalg.norm(F4 - np.eye(n)) < 1e-12 and sum(counts.values()) == n,
          "F is a unitary quarter-turn: F^4 = I")
    v = rng.standard_normal(n)
    check(abs(np.linalg.norm(F @ v) - np.linalg.norm(v)) < 1e-12, "Parseval")

    example("8.3 windows: leakage, resolution, scalloping, ENBW")
    N, pad = 64, 64
    wins = {"rectangular": np.ones(N),
            "Hann": np.hanning(N + 1)[:-1],
            "Hamming": np.hamming(N + 1)[:-1],
            "Blackman": np.blackman(N + 1)[:-1]}
    print(f"  {'window':12s} {'1st null':>9} {'max sidelobe':>13} {'scallop':>8} {'ENBW':>6}")
    stats = {}
    for name, w in wins.items():
        W = np.abs(np.fft.rfft(w, N * pad))
        W /= W[0]
        i = 1
        while W[i + 1] < W[i]:
            i += 1
        side = db_amp(W[i:].max())
        scal = -db_amp(W[pad // 2])
        enbw = N * np.sum(w ** 2) / np.sum(w) ** 2
        stats[name] = (i / pad, side, scal, enbw)
        print(f"  {name:12s} {i / pad:7.2f} b {side:10.2f} dB {scal:6.2f} dB {enbw:6.3f}")
    check(abs(stats["rectangular"][1] + 13.26) < 0.2 and abs(stats["Hann"][1] + 31.47) < 0.2,
          "sidelobes: rect -13.3 dB, Hann -31.5 dB")
    check(abs(stats["Hann"][3] - 1.5) < 1e-9, "Hann ENBW is exactly 1.5 bins")

    example("8.4 sub-bin frequency: Hann + log-parabolic interpolation")
    big_n = 32768
    seg = course.make_chord(1.0)[:big_n]
    w = np.hanning(big_n + 1)[:-1]
    mag = np.abs(np.fft.rfft(seg * w))
    rect = np.abs(np.fft.rfft(seg))
    binw = SR / big_n
    for true in (course.A4, course.CS5, course.E5):
        k0 = int(round(true / binw))
        k = k0 - 3 + int(np.argmax(mag[k0 - 3:k0 + 4]))
        al, be, ga = np.log(mag[k - 1:k + 2])
        delta = 0.5 * (al - ga) / (al - 2 * be + ga)
        est = (k + delta) * binw
        kr = k0 - 3 + int(np.argmax(rect[k0 - 3:k0 + 4]))
        print(f"  true {true:7.2f} Hz: nearest bin {kr * binw:8.3f} "
              f"(err {kr * binw - true:+.3f}); interpolated {est:8.3f} "
              f"(err {est - true:+.4f})")
        check(abs(est - true) < 0.05 and abs(kr * binw - true) <= binw / 2,
              f"{true} Hz: interpolation beats half-bin quantization")


# ===========================================================================
# Chapter 9 — STFT, COLA, uncertainty, Wiener
# ===========================================================================

def ch9():
    section("Chapter 9 — STFT, COLA, Gabor, Wiener vs gate")
    N = 1024

    example("9.1 the COLA condition Σ_m w[n - mH] = const")
    cases = [("Hann periodic", np.hanning(N + 1)[:-1], N // 2, 1),
             ("Hann periodic", np.hanning(N + 1)[:-1], N // 4, 1),
             ("Hann symmetric", np.hanning(N), N // 2, 1),
             ("Hamming periodic", np.hamming(N + 1)[:-1], N // 2, 1),
             ("√Hann (WOLA: w²)", np.sqrt(np.hanning(N + 1)[:-1]), N // 2, 2),
             ("Blackman periodic", np.blackman(N + 1)[:-1], N // 2, 1),
             ("Blackman periodic", np.blackman(N + 1)[:-1], N // 3, 1)]
    for name, w, hop, power in cases:
        s = np.zeros(16 * N)
        for start in range(0, len(s) - N + 1, hop):
            s[start:start + N] += w ** power
        mid = s[N:-N]
        ripple = (mid.max() - mid.min()) / mid.mean()
        print(f"  {name:18s} hop N/{N // hop}: sum {mid.mean():.4f}, ripple {ripple:.1e}")
        if name == "Hann periodic" and hop == N // 2:
            check(ripple < 1e-12 and abs(mid.mean() - 1) < 1e-12,
                  "periodic Hann at 50% sums to exactly 1 (main.py's choice)")
        if name.startswith("Hann sym"):
            check(ripple > 1e-4, "symmetric Hann is NOT exactly COLA")

    example("9.2 identity STFT round trip (main.py's scheme, no gate)")
    clean = course.make_chord(2.0)
    w = np.hanning(N + 1)[:-1]
    frames = stft_frames(clean, N, N // 2, w)
    rebuilt = overlap_add(np.fft.irfft(np.fft.rfft(frames, axis=1), axis=1),
                          N // 2, len(clean))
    err = np.max(np.abs(rebuilt[N:-N] - clean[N:-N]))
    print(f"  max interior reconstruction error {err:.1e}")
    check(err < 1e-12, "analysis-window COLA => perfect reconstruction")

    example("9.3 Gabor: Δt·Δf ≥ 1/(4π) (same inequality as Δx·Δp ≥ ħ/2)")
    bound = 1 / (4 * np.pi)

    def spread(w, pad=64):
        L = len(w)
        p = w ** 2 / np.sum(w ** 2)
        n = np.arange(L)
        dt = math.sqrt(np.sum(p * (n - np.sum(p * n)) ** 2))
        W = np.abs(np.fft.fft(w, L * pad)) ** 2
        q = W / W.sum()
        fr = np.fft.fftfreq(L * pad)
        df = math.sqrt(np.sum(q * fr ** 2))
        return dt, df
    L = 1024
    g = np.exp(-0.5 * ((np.arange(L) - (L - 1) / 2) / (L / 10)) ** 2)
    rows = [("Gaussian σ=L/10", g), ("Hann", np.hanning(L)),
            ("Blackman", np.blackman(L)),
            ("rectangular L=1024", np.ones(L)), ("rectangular L=64", np.ones(64))]
    print(f"  bound 1/4π = {bound:.5f}")
    for name, win in rows:
        dt, df = spread(win)
        print(f"  {name:20s} Δt {dt:8.2f} samp  Δf {df:.2e} cyc/samp  "
              f"product {dt * df:.5f} = {dt * df / bound:6.3f} × bound")
        check(dt * df >= bound * (1 - 1e-6), f"{name} respects the bound")
        if name.startswith("Gauss"):
            check(abs(dt * df / bound - 1) < 1e-3, "Gaussian attains it (coherent state)")

    example("9.4 why 4×median: Rayleigh statistics of a noise-only STFT")
    rng = np.random.default_rng(11)
    sigma = 0.05
    noise = rng.normal(0, sigma, 100 * SR)
    X = np.fft.rfft(stft_frames(noise, N, N // 2, w), axis=1)[:, 1:-1]
    mag = np.abs(X)
    med = np.median(mag)
    frac = np.mean(mag > 4 * med)
    print(f"  {mag.size:,} interior bins; E|X|² / (σ²Σw²) = "
          f"{np.mean(mag ** 2) / (sigma ** 2 * np.sum(w ** 2)):.4f}")
    print(f"  median/mean = {med / mag.mean():.4f} (Rayleigh: √(2ln2)/√(π/2) = "
          f"{math.sqrt(2 * math.log(2)) / math.sqrt(math.pi / 2):.4f})")
    print(f"  P(|X| > 4·median) = {frac:.2e}  (theory 2^-16 = {2 ** -16:.2e}; "
          f"{int(frac * mag.size)} of {mag.size:,} bins)")
    check(0.5 < frac / 2 ** -16 < 2.0, "false-alarm rate ≈ 2^-16")
    check(abs(np.mean(mag ** 2) / (sigma ** 2 * np.sum(w ** 2)) - 1) < 0.01,
          "noise power per bin = σ²Σw²")

    example("9.5 spectral gate vs Wiener (same signal, noise and seed as main.py)")
    rng = np.random.default_rng(42)
    noisy = clean + rng.normal(0.0, 0.05, len(clean))
    Xn = np.fft.rfft(stft_frames(noisy, N, N // 2, w), axis=1)
    Xc = np.fft.rfft(stft_frames(clean, N, N // 2, w), axis=1)
    P = np.abs(Xn) ** 2
    lam = np.median(P) / math.log(2)            # exponential: median = λ ln 2

    def recon(gain):
        y = np.fft.irfft(Xn * gain, axis=1)
        return overlap_add(y, N // 2, len(noisy))
    gains = {
        "spectral gate (main.py)": (np.abs(Xn) >= 4 * np.median(np.abs(Xn))).astype(float),
        "Wiener, estimated PSD": np.maximum(0.0, 1.0 - lam / P),
        "Wiener x gate": np.maximum(0.0, 1.0 - lam / P)
        * (np.abs(Xn) >= 4 * np.median(np.abs(Xn))),
        "oracle Wiener |S|²/(|S|²+λ)": np.abs(Xc) ** 2 / (np.abs(Xc) ** 2 + lam),
    }
    lo, hi = N, len(clean) - N
    base = snr_db(clean[lo:hi], noisy[lo:hi])
    print(f"  noisy input                    : {base:6.2f} dB")
    res = {}
    for name, G in gains.items():
        res[name] = snr_db(clean[lo:hi], recon(G)[lo:hi])
        kept = np.mean(G > 0)
        print(f"  {name:31s}: {res[name]:6.2f} dB  (bins passed {kept:6.2%})")
    check(abs(res["spectral gate (main.py)"] - 32.8) < 0.05,
          "gate reproduces main.py's 32.8 dB")
    check(res["oracle Wiener |S|²/(|S|²+λ)"] >= max(v for k2, v in res.items()
                                                     if not k2.startswith("oracle")),
          "the oracle Wiener gain bounds every estimate")
    check(res["Wiener, estimated PSD"] < res["spectral gate (main.py)"],
          "with a sparse tonal signal, the hard gate beats plain Wiener")


# ===========================================================================
# Chapter 10 — effects
# ===========================================================================

def ch10():
    section("Chapter 10 — combs, waveshaping, AM")

    example("10.1 main.echo is an FIR comb; a feedback echo is an IIR comb")
    d, g = int(SR * 0.15), 0.4
    print(f"  d = {d} samples -> teeth every SR/d = {SR / d:.3f} Hz")
    print(f"  FIR 1 + g z^-d      : peaks {db_amp(1 + g):+.2f} dB, notches "
          f"{db_amp(1 - g):+.2f} dB, energy gain 1+g² = {1 + g * g:.3f}")
    print(f"  IIR 1/(1 - g z^-d)  : peaks {db_amp(1 / (1 - g)):+.2f} dB, notches "
          f"{db_amp(1 / (1 + g)):+.2f} dB, energy gain 1/(1-g²) = {1 / (1 - g * g):.3f}")
    dry = course.make_arpeggio()
    offline = course.echo(dry)
    for p in (CourseEcho(d, g), RingEcho(d, g)):
        same = all(np.array_equal(p.run(dry, bs), offline) for bs in (64, 512, 7000))
        check(same, f"{type(p).__name__} == main.echo bit-for-bit at blocks 64/512/7000")
    x = np.random.default_rng(1).standard_normal(5 * SR)

    def fb_loop():
        y = x.tolist()
        for i in range(d, len(y)):
            y[i] += g * y[i - d]
        return np.array(y)
    loop_ms, y_ref = bench(fb_loop, repeat=1)
    fb_ms, y_fb = bench(lambda: FeedbackComb(d, g, max_block=len(x)).run(x, len(x)))
    print(f"  feedback echo, 5 s: Python loop {loop_ms:.1f} ms, chunks of d "
          f"{fb_ms:.2f} ms (~{loop_ms / fb_ms:.0f}x), max diff "
          f"{np.max(np.abs(y_ref - y_fb)):.1e}")
    check(np.allclose(y_ref, y_fb, rtol=0, atol=1e-12),
          "IIR comb vectorized in chunks of d is exact")

    example("10.2 tanh is odd: only odd harmonics (main.distortion, 1 kHz, 0.8)")
    t = np.arange(SR) / SR
    a = amp_spectrum(course.distortion(0.8 * np.sin(2 * np.pi * 1000.0 * t)))
    for k in (1, 2, 3, 4, 5, 7):
        print(f"  harmonic {k}: {db_amp(max(a[1000 * k], 1e-300) / a[1000]):8.1f} dBc")
    check(max(a[2000], a[4000]) / a[1000] < 1e-12, "even harmonics vanish")

    example("10.3 waveshaping aliases; 4x oversampling fixes it (5 kHz, drive 3)")
    f0 = 5000
    y1 = course.distortion(0.8 * np.sin(2 * np.pi * f0 * t))
    r1 = alias_ratio_db(y1, f0)
    t4 = np.arange(4 * SR) / (4 * SR)
    y4 = course.distortion(0.8 * np.sin(2 * np.pi * f0 * t4))
    Y4 = np.fft.rfft(y4)
    y4d = np.fft.irfft(Y4[:SR // 2 + 1], n=SR) / 4.0   # ideal LPF + decimate
    r4 = alias_ratio_db(y4d, f0)
    print(f"  alias/harmonic power: 1x {r1:6.1f} dB   4x oversampled {r4:6.1f} dB")
    check(r4 < r1 - 30, "oversampling buys >30 dB of alias rejection")

    example("10.4 tremolo is AM: sidebands at ±rate (main.tremolo, depth 0.5)")
    a = amp_spectrum(course.tremolo(np.sin(2 * np.pi * 1000.0 * t)))
    rel = db_amp(a[1005] / a[1000])
    print(f"  carrier {a[1000]:.4f} (1-d/2 = 0.75), sidebands {a[995]:.4f}/"
          f"{a[1005]:.4f} (d/4 = 0.125): {rel:.2f} dBc (theory {db_amp(1 / 6):.2f})")
    check(abs(rel - db_amp(1 / 6)) < 0.01, "AM sideband level d/4 ÷ (1-d/2)")

    example("10.5 the whole chain as a Processor, block-invariant")
    chain = Chain(RingEcho(d, g), Waveshaper(3.0), Tremolo(5.0, 0.5))
    ref = course.tremolo(course.distortion(course.echo(dry)))
    worst = max(np.max(np.abs(chain.run(dry, bs) - ref)) for bs in (64, 512, 4096))
    print(f"  Chain(echo, tanh, tremolo) at blocks 64/512/4096 vs main.py offline: "
          f"max diff {worst:.1e}")
    check(worst < 1e-9, "streaming chain == offline chain")


# ===========================================================================
# Chapter 11 — latency, deadlines, allocation
# ===========================================================================

def ch11():
    section("Chapter 11 — latency and deadline math")

    example("11.1 block size -> period, I/O latency, Python overhead share")
    n_star = MACHINE["n_star"]                  # measured break-even, Ch 3
    print(f"  overhead share = n*/(B+n*) with the measured n* = {n_star:.0f} (Ch 3)")
    print(f"  {'block':>6} {'period ms':>10} {'in+out ms':>10} {'blocks/hour':>12} "
          f"{'overhead share':>15}")
    for B in (64, 128, 256, 512, 1024, 2048):
        per = 1e3 * B / SR
        print(f"  {B:6d} {per:10.2f} {2 * per:10.2f} {SR * 3600 / B:12,.0f} "
              f"{n_star / (B + n_star):14.0%}")
    print(f"  STFT denoiser (N=1024, hop 512): algorithmic latency N/SR = "
          f"{1e3 * 1024 / SR:.1f} ms before any buffering")

    example("11.2 allocation per block: main.StreamingEcho vs RingEcho")
    d, g, B = 4410, 0.4, 512
    sig = np.tile(course.make_arpeggio(), 4)
    nblk = len(sig) // B
    results = {}
    for p in (CourseEcho(d, g), RingEcho(d, g)):
        p.reset()
        p.process(sig[:B])
        gc.collect()
        tracemalloc.start()
        cur0 = tracemalloc.get_traced_memory()[0]
        for b in range(1, 200):
            p.process(sig[b * B:(b + 1) * B])
        peak = tracemalloc.get_traced_memory()[1] - cur0
        tracemalloc.stop()
        p.reset()
        times = np.empty(nblk)
        for b in range(nblk):
            t0 = perf_counter()
            p.process(sig[b * B:(b + 1) * B])
            times[b] = perf_counter() - t0
        times *= 1e6
        results[type(p).__name__] = (peak, times)
        print(f"  {type(p).__name__:11s} peak traced alloc {peak:7,d} B; block µs "
              f"p50 {np.percentile(times, 50):5.1f}  p99 {np.percentile(times, 99):5.1f}"
              f"  max {times.max():6.1f}")
    check(results["RingEcho"][0] < results["CourseEcho"][0] / 10,
          "ring buffer allocates >10x less per block")
    budget_us = 1e6 * B / SR
    check(np.percentile(results["RingEcho"][1], 99) < budget_us,
          "p99 block time far inside the 11.6 ms deadline")

    example("11.3 a stop-the-world GC pause vs the deadline")
    live = [(i, float(i)) for i in range(1_000_000)]
    gc_ms, _ = bench(gc.collect, repeat=3)
    print(f"  gc.collect() with {len(live):,} live tuples: {gc_ms:.1f} ms "
          f"= {gc_ms / (1e3 * B / SR):.1f} blocks of 512")
    del live
    p_glitch = 1.0 / (SR * 3600 / B)
    print(f"  < 1 glitch/hour at B=512 needs P(miss per block) < {p_glitch:.1e}")
    check(gc_ms > 0, "measured a full collection")


# ===========================================================================
# Chapter 12 — profiling
# ===========================================================================

def ch12():
    section("Chapter 12 — profiler bias, Amdahl, benchmark statistics")

    example("12.1 cProfile's overhead is per CALL, so it distorts call-heavy code")
    xs = [math.sin(0.001 * i) for i in range(200_000)]

    def sq(v):
        return v * v

    def call_heavy():
        return sum(sq(v) for v in xs)

    def loop_heavy():
        acc = 0.0
        for v in xs:
            acc += v * v
        return acc
    for name, fn in (("call-heavy", call_heavy), ("loop-heavy", loop_heavy)):
        plain, _ = bench(fn, repeat=3)
        prof = cProfile.Profile()
        t0 = perf_counter()
        prof.runcall(fn)
        profd = (perf_counter() - t0) * 1e3
        print(f"  {name}: {plain:6.1f} ms plain, {profd:6.1f} ms under cProfile "
              f"(x{profd / plain:.1f})")
        if name == "call-heavy":
            ch_ratio = profd / plain
        else:
            lh_ratio = profd / plain
    check(ch_ratio > lh_ratio, "per-call instrumentation inflates call-heavy code more")

    example("12.2 Amdahl: predict the pipeline speedup from the hotspot fraction")
    sig = np.tile(course.make_arpeggio(), 4)
    frame, hop = 1024, 512

    def rms_slow(s):
        out = []
        for start in range(0, len(s) - frame + 1, hop):
            acc = 0.0
            for i in range(start, start + frame):
                acc += s[i] * s[i]
            out.append(math.sqrt(acc / frame))
        return out

    def rms_fast(s):
        win = sliding_window_view(s, frame)[::hop]
        return np.sqrt(np.einsum("ij,ij->i", win, win) / frame)

    def stage_a():
        return course.tremolo(course.distortion(course.echo(sig))).tolist()
    a_ms, lst = bench(stage_a, repeat=3)
    arr = np.array(lst)
    s_ms, _ = bench(lambda: rms_slow(lst), repeat=3)
    f_ms, _ = bench(lambda: rms_fast(arr), repeat=10)
    p = s_ms / (a_ms + s_ms)
    s = s_ms / f_ms
    pred = 1.0 / ((1 - p) + p / s)
    meas = (a_ms + s_ms) / (a_ms + f_ms)
    print(f"  hotspot fraction p = {p:.3f}, local speedup s = {s:.0f}x")
    print(f"  Amdahl 1/((1-p)+p/s) = {pred:.1f}x;  measured {meas:.1f}x;  "
          f"ceiling 1/(1-p) = {1 / (1 - p):.1f}x")
    check(0.67 < pred / meas < 1.5, "Amdahl's prediction within 1.5x of measurement")

    example("12.3 benchmark statistics: min vs median vs mean")
    v = np.random.default_rng(2).standard_normal(200_000)
    samples = []
    for _ in range(60):
        t0 = perf_counter()
        np.sort(v)
        samples.append((perf_counter() - t0) * 1e3)
    s = np.array(samples)
    half = [s[:30], s[30:]]
    print(f"  60 runs of np.sort(200k): min {s.min():.3f}  median {np.median(s):.3f}"
          f"  mean {s.mean():.3f}  p90 {np.percentile(s, 90):.3f}  max {s.max():.3f} ms")
    print(f"  batch-to-batch change: min {abs(half[0].min() / half[1].min() - 1):.1%}, "
          f"mean {abs(half[0].mean() / half[1].mean() - 1):.1%}")
    check(s.min() <= np.median(s) <= np.percentile(s, 90), "order statistics sane")


# ===========================================================================
# Chapter 13 — FM and Bessel functions
# ===========================================================================

def ch13():
    section("Chapter 13 — Jacobi-Anger, Bessel sidebands, Carson")

    example("13.1 J_n by the trapezoid rule (exponential convergence)")
    ref = {0: -0.048383776468197996, 1: 0.4970941024642741, 2: 0.44605905843961735}
    for n, val in ref.items():
        got = float(bessel_j(n, 2.5))
        print(f"  J{n}(2.5) = {got:+.15f}  (table {val:+.15f}, diff {abs(got - val):.1e})")
        check(abs(got - val) < 1e-14, f"J{n}(2.5) to 1e-14")
    for m in (4, 8, 16):
        print(f"  trapezoid with {m:2d} panels: |J1(2.5) error| = "
              f"{abs(float(bessel_j(1, 2.5, m)) - ref[1]):.1e}")
    ns = np.arange(-40, 41)
    for beta in (1.0, 2.5, 10.0):
        tot = float(np.sum(bessel_j(ns, beta) ** 2))
        check(abs(tot - 1) < 1e-13, f"Σ J_n²({beta}) = 1 (power conservation)")

    example("13.2 the FM spectrum IS {J_k(β)}, including reflected sidebands")
    def predicted(fc, fm, beta, kmax=60):
        """Amplitude per positive frequency: sin of a negative frequency
        reflects with a sign flip."""
        amps = {}
        for k in range(-kmax, kmax + 1):
            f = fc + k * fm
            jk = float(bessel_j(k, beta))
            if f > 0:
                amps[f] = amps.get(f, 0.0) + jk
            elif f < 0:
                amps[-f] = amps.get(-f, 0.0) - jk
        return amps
    fc, fm, beta = 800, 200, 2.5
    a = amp_spectrum(FMOsc(fc, fm, beta).render(SR))
    amps = predicted(fc, fm, beta)
    for k in range(-3, 4):
        f = fc + k * fm
        print(f"  k={k:+d} {f:5d} Hz: |X| {a[f]:.5f}   |J_k| {abs(float(bessel_j(k, beta))):.5f}"
              f"   with reflection {abs(amps[f]):.5f}")
    worst = max(abs(a[int(f)] - abs(v)) for f, v in amps.items() if f < SR // 2)
    print(f"  max deviation over all sidebands: {worst:.1e}")
    check(worst < 1e-9, "FFT of the FM tone == reflected Bessel prediction")

    example("13.3 Carson's rule: power inside fc ± (β+1)fm")
    print(f"  {'β':>5} {'K=⌊β+1⌋':>8} {'power within ±K':>16}")
    for beta in (0.5, 1.0, 2.5, 5.0, 10.0):
        K = int(math.floor(beta + 1))
        jn = bessel_j(np.arange(0, K + 1), beta)
        frac = float(jn[0] ** 2 + 2 * np.sum(jn[1:] ** 2))
        print(f"  {beta:5.1f} {K:8d} {frac:16.4f}")
        check(frac > 0.95, f"Carson captures >95% of power at β={beta}")

    example("13.4 the carrier null: first zero of J0")
    lo, hi = 2.0, 3.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if float(bessel_j(0, lo)) * float(bessel_j(0, mid)) <= 0:
            hi = mid
        else:
            lo = mid
    j01 = 0.5 * (lo + hi)
    a = amp_spectrum(FMOsc(2000, 200, j01).render(SR))
    print(f"  j0,1 = {j01:.12f};  FM at β = j0,1: carrier {a[2000]:.1e}, "
          f"first sidebands {a[1800]:.4f}/{a[2200]:.4f} (J1 = {float(bessel_j(1, j01)):.4f})")
    check(abs(j01 - 2.404825557695773) < 1e-12, "j0,1 = 2.404825557695773")
    check(a[2000] < 1e-9, "the carrier disappears at β = j0,1")


# ===========================================================================

def main():
    print("theory examples: High Performance Python for Audio Processing")
    print(f"numpy {np.__version__}, python {sys.version.split()[0]}; "
          "timings vary per machine, checks on timing are loose")
    t0 = perf_counter()
    for fn in (ch1, ch2, ch3, foundations, ch4, ch5, ch6, ch7, ch8, ch9,
               ch10, ch11, ch12, ch13):
        with np.errstate(all="ignore"):
            fn()
    print("\n" + "=" * 72)
    print(f" {_n_checks - len(_failures)}/{_n_checks} checks passed in "
          f"{perf_counter() - t0:.1f} s")
    if _failures:
        print(" FAILED:")
        for f in _failures:
            print("   - " + f)
        sys.exit(1)
    print(" all theory examples verified")


if __name__ == "__main__":
    main()
