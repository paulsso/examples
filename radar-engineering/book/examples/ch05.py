"""ch05.py - worked examples of Chapter 5, "The Matched Filter".

Every number quoted in book/05-matched-filter.md is printed here and checked
against an independent value: a closed form derived in the chapter, a second
method (a direct sum against an FFT, a numerical integral against a series),
or a seeded Monte Carlo average within a stated number of standard errors.

Conventions: complex baseband, the RF signal is sqrt(2) Re{s(t) e^{+i 2 pi f_c t}},
so |s|^2 is power and sum |s|^2 dt is energy. Noise is circular complex
Gaussian with power sigma^2 per sample (sigma^2/2 per quadrature).
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import radar

from scipy import integrate, optimize, special


def r8(x):
    """Round to 8 significant digits so printed values are platform-independent."""
    return float(f"{float(x):.8g}")


def mc_snr(peak_power, noise_out):
    """Output SNR peak_power / mean(|noise_out|^2) and its standard error."""
    p = np.abs(noise_out) ** 2
    m = p.mean()
    snr = peak_power / m
    return float(snr), float(snr * p.std(ddof=1) / m / math.sqrt(len(p)))


def rice_pd(snr, pfa):
    """P_d of one envelope sample by integrating the Rice density numerically
    (noise power 1, sigma^2 = 1/2 per quadrature, amplitude A = sqrt(snr))."""
    sig2 = 0.5
    a = math.sqrt(snr)
    t = math.sqrt(-2.0 * sig2 * math.log(pfa))

    def p1(r):
        z = r * a / sig2
        return r / sig2 * math.exp(-(r - a) ** 2 / (2 * sig2)) * special.i0e(z)

    val, _ = integrate.quad(p1, t, t + 40.0, limit=200, epsabs=1e-14)
    return val


def count_peaks(y, frac=0.5):
    """Number of local maxima of |y| above frac * max|y|; a flat top (a run of
    equal values, to 1e-9 relative) counts as one peak."""
    a = np.round(np.abs(y) / np.abs(y).max(), 9)
    runs = [a[0]]
    for v in a[1:]:
        if v != runs[-1]:
            runs.append(v)
    return sum(1 for i in range(1, len(runs) - 1)
               if runs[i] > runs[i - 1] and runs[i] > runs[i + 1] and runs[i] >= frac)


C = radar.C_LIGHT

# ---------------------------------------------------------------------------
# 5.1 The optimum linear filter
# ---------------------------------------------------------------------------
example("5.1", "Complex noise, one sample at a time")
rng = np.random.default_rng(1)
n_s = 200_000
n = radar.complex_noise(n_s, 1.0, rng)
pw = np.abs(n) ** 2
mp, vr, vi, cri = pw.mean(), n.real.var(), n.imag.var(), np.mean(n.real * n.imag)
tail = np.mean(pw > 3.0)
print(f"{n_s} samples of complex_noise with power sigma^2 = 1:")
print(f"  mean |n|^2 = {mp:.4f}   var(Re n) = {vr:.4f}   var(Im n) = {vi:.4f}   "
      f"mean(Re n Im n) = {cri:+.4f}")
print(f"  fraction with |n|^2 > 3: {tail:.4f}   exponential law e^-3 = {math.exp(-3):.4f}")
se = 1 / math.sqrt(n_s)
CHECK(abs(mp - 1) < 4 * se, "mean power 1 within 4 SE: %g", mp)
CHECK(abs(vr - 0.5) < 4 * se and abs(vi - 0.5) < 4 * se, "half the power per quadrature")
CHECK(abs(cri) < 4 * 0.5 * se, "quadratures uncorrelated")
se_t = math.sqrt(math.exp(-3) * (1 - math.exp(-3)) / n_s)
CHECK(abs(tail - math.exp(-3)) < 4 * se_t, "tail of |n|^2 is exponential: %g", tail)
snr_ps = radar.db10(1.0 / 4.0)
print(f"  echo of amplitude 1 in noise of power 4: per-sample SNR {snr_ps:.2f} dB")
CHECK_CLOSE(snr_ps, -20 * math.log10(2), 1e-12, "per-sample SNR 1/4 = -6.02 dB")

example("5.2", "A boxcar of the wrong length")
N = 16
s = radar.rect_pulse(N, 1.0)
print(f"rectangular pulse of N = {N} samples, amplitude 1, noise power 1 per sample")
print("  boxcar L   peak signal   noise power   output SNR   closed form min(L,N)^2/L")
for L in (4, 8, 16, 32, 64):
    hb = np.ones(L)
    yy = np.convolve(s, hb)
    peak = np.max(np.abs(yy))
    noise = 1.0 * np.sum(np.abs(hb) ** 2)
    snr = peak ** 2 / noise
    cf = min(L, N) ** 2 / L
    print(f"  {L:7d}   {peak:9.0f}   {noise:11.0f}   {snr:6.2f} ({radar.db10(snr):5.2f} dB)   {cf:6.2f}")
    CHECK_CLOSE(snr, cf, 1e-12, f"boxcar L = {L}: SNR = min(L,N)^2/L")

example("5.3", "The angle between a filter and a signal")
rng = np.random.default_rng(4)
f = radar.complex_noise(8, 1.0, rng)
g = radar.complex_noise(8, 1.0, rng)
lhs = abs(np.vdot(g, f)) ** 2
rhs = np.vdot(f, f).real * np.vdot(g, g).real
print("two random vectors f, g in C^8:")
print(f"  |<f, g>|^2 = {lhs:.4f}   |f|^2 |g|^2 = {rhs:.4f}   cos^2 = {lhs / rhs:.4f}")
CHECK(lhs <= rhs, "Cauchy-Schwarz holds")
g2 = (2 - 1j) * f
lhs2 = abs(np.vdot(g2, f)) ** 2
rhs2 = np.vdot(f, f).real * np.vdot(g2, g2).real
print(f"  g = (2 - i) f:  cos^2 = {lhs2 / rhs2:.12f}")
CHECK_CLOSE(lhs2 / rhs2, 1.0, 1e-12, "equality for parallel vectors")
n_pairs, dim = 20_000, 64
F = radar.complex_noise((n_pairs, dim), 1.0, rng)
G = radar.complex_noise((n_pairs, dim), 1.0, rng)
cos2 = np.abs(np.sum(np.conj(G) * F, axis=1)) ** 2 / (
    np.sum(np.abs(F) ** 2, axis=1) * np.sum(np.abs(G) ** 2, axis=1))
mc, mse = cos2.mean(), cos2.std(ddof=1) / math.sqrt(n_pairs)
print(f"  {n_pairs} random pairs in C^{dim}: mean cos^2 = {mc:.5f}   1/{dim} = {1 / dim:.5f}")
CHECK(abs(mc - 1 / dim) < 4 * mse, "mean cos^2 = 1/N within 4 SE (%g)", mc)

example("5.4", "Keys for the chirp's lock")
_, chirp = radar.lfm_chirp(0.25, 64.0, 1.0)                 # B T = 16
mf = np.conj(chirp[::-1])
filters = [
    ("matched, s*(-t)", mf, 1.0),
    ("matched times (3 - 2i)", (3 - 2j) * mf, 1.0),
    ("matched, delayed 50 samples", np.concatenate([np.zeros(50), mf]), 1.0),
    ("unconjugated s(-t)", chirp[::-1], None),
    ("boxcar of 64 samples", np.ones(64), None),
]
print("64-sample linear-FM pulse (B T = 16) through five filters:")
print("  filter                          efficiency   loss")
for name, hh, cf in filters:
    eta = radar.filter_efficiency(chirp, hh)
    direct = np.max(np.abs(np.convolve(chirp, hh))) ** 2 / (
        np.sum(np.abs(chirp) ** 2) * np.sum(np.abs(hh) ** 2))
    print(f"  {name:<30} {eta:10.4f}   {(max(-radar.db10(eta), 0.0) + 0.0):5.2f} dB")
    CHECK_CLOSE(eta, direct, 1e-10, f"{name}: FFT convolution vs direct sum")
    if cf is not None:
        CHECK_CLOSE(eta, cf, 1e-12, f"{name}: efficiency 1")
    else:
        CHECK(eta < 0.5, "%s: far below 1", name)

example("5.5", "Real signals, complex baseband and the factor 2")
rng = np.random.default_rng(6)
N, trials = 64, 20_000
k = np.arange(N)
r_sig = math.sqrt(2) * np.cos(np.pi * k / 2)                 # RF power 1, carrier fs/4
E_rf = np.sum(r_sig ** 2)                                    # = N in units of dt
nr = rng.standard_normal((trials, N))                        # real noise, variance 1 = (N0/2) fs
snr_real, se_real = mc_snr(E_rf ** 2, nr @ r_sig)
lo = np.exp(-1j * np.pi * k / 2)
z_noise = math.sqrt(2) * nr * lo                             # I/Q demodulation of the noise
z_sig = np.sum(math.sqrt(2) * r_sig * lo)                    # matched to the envelope s = 1
snr_cplx, se_cplx = mc_snr(abs(z_sig) ** 2, z_noise.sum(axis=1))
phi = 2 * np.pi * rng.random(trials)
sig_phase = np.array([np.sum(math.sqrt(2) * np.cos(np.pi * k / 2 + p) * r_sig) for p in phi])
snr_rand = np.mean(sig_phase ** 2) / np.mean((nr @ r_sig) ** 2)
print(f"real echo sqrt(2) cos(pi k/2), {N} samples (E/N0 = {N // 2}, 2E/N0 = {N}), {trials} noise draws:")
print(f"  real matched filter, known carrier phase:  SNR {snr_real:6.2f} +/- {se_real:.2f}  (2E/N0 = {N})")
print(f"  complex baseband matched filter, |y|^2:    SNR {snr_cplx:6.2f} +/- {se_cplx:.2f}  (E/N0 = {N // 2})")
print(f"  real matched filter, random carrier phase: SNR {snr_rand:6.2f}  (mean of cos^2 = 1/2)")
CHECK(abs(snr_real - N) < 4 * se_real, "real SNR = 2E/N0 (%g)", snr_real)
CHECK(abs(snr_cplx - N / 2) < 4 * se_cplx, "complex SNR = E/N0 (%g)", snr_cplx)
CHECK(abs(snr_rand - N / 2) < 0.03 * N / 2, "random-phase real SNR = E/N0 (%g)", snr_rand)

example("5.6", "Four pulses, one energy")
rng5 = np.random.default_rng(5)                              # the THEORY.md sequence
pulses = [
    ("rectangular, 64 samples, amplitude 1", radar.rect_pulse(64, 1.0)),
    ("rectangular, 16 samples, amplitude 2", radar.rect_pulse(16, 1.0, 2.0)),
    ("linear FM, 64 samples, BT = 16", chirp),
    ("random-phase code, 64 chips", np.exp(2j * np.pi * rng5.random(64))),
]
print("matched filter, noise power 1 per sample, 4000 noise draws per pulse:")
print("  pulse                                   E    peak |s|^2   output SNR (MC)")
for name, sp in pulses:
    e = radar.energy(sp)
    snr, se = radar.matched_filter_output_snr(sp, 1.0, 4000, rng5)
    print(f"  {name:<38} {e:4.0f}   {np.max(np.abs(sp))**2:5.2f}       "
          f"{radar.db10(snr):6.2f} dB (+/- {radar.db10(1 + se / snr):.2f})")
    CHECK_CLOSE(e, 64.0, 1e-12, f"{name}: energy 64")
    CHECK(abs(snr - 64) <= 3 * se, "%s: SNR %g within 3 SE of 64", name, snr)
print(f"  E/sigma^2 = 64 -> {radar.db10(64):.2f} dB")
CHECK_CLOSE(radar.db10(64), 10 * math.log10(64), 1e-12, "10 log10 64")

example("5.7", "Joules on target")
common = dict(gain_db=40.0, frequency=3e9, rcs=1.0, target_range=100e3,
              noise_figure_db=3.0, losses_db=6.0)
cases = [(1e6, 1e-6), (100e3, 10e-6), (1e6, 10e-6)]
print("S-band radar, G = 40 dBi, 3 GHz, 1 m^2 at 100 km, F = 3 dB, L = 6 dB, B = 1/tau:")
print("  P_t        tau     energy   SNR        R_max (13.2 dB)   c tau/2")
snrs = []
for pt, tau in cases:
    snr = radar.radar_equation_snr(pt, bandwidth=1 / tau, **common)
    rmax = radar.max_detection_range(13.2, pt, common["gain_db"], 3e9, 1.0, 1 / tau, 3.0, 6.0)
    lam = C / 3e9
    pr = pt * 1e8 * lam ** 2 / ((4 * math.pi) ** 3 * 1e20)    # received power, written out
    e_over_n0 = pr * tau / (radar.K_B * 290 * 10 ** 0.3 * 10 ** 0.6)
    snrs.append(snr)
    print(f"  {pt / 1e3:6.0f} kW  {tau * 1e6:4.0f} us  {pt * tau:5.1f} J   {radar.db10(snr):5.2f} dB   "
          f"{rmax / 1e3:7.2f} km        {radar.pulse_range_resolution(tau):7.1f} m")
    CHECK_CLOSE(snr, e_over_n0, 1e-10, "radar-equation SNR with B = 1/tau is E_r/(k T0 F L)")
CHECK_CLOSE(snrs[0], snrs[1], 1e-12, "1 MW x 1 us and 100 kW x 10 us give the same SNR")
CHECK_CLOSE(radar.db10(snrs[0]), 21.99288024, 1e-8, "Chapter 1 budget, 21.99 dB")
CHECK_CLOSE(radar.db10(snrs[2] / snrs[0]), 10.0, 1e-10, "ten times the energy, +10 dB")

example("5.8", "Pulling an echo out of noise")
rng = np.random.default_rng(9)
s = radar.rect_pulse(64, 1.0)
x = radar.complex_noise(500, 4.0, rng)
x[200:264] += s
yy = radar.fft_correlate(x, s)[len(s) - 1:]                  # lag 0 ... 499
peak_i = int(np.argmax(np.abs(yy)))
norm = np.abs(yy) ** 2 / (4.0 * radar.energy(s))             # units of the output noise power
away = np.concatenate([norm[:200 - 64], norm[264 + 64:]])
print(f"rectangular echo of 64 samples at sample 200, noise power 4 per sample:")
print(f"  per-sample SNR {radar.db10(0.25):.2f} dB;  matched-filter SNR E/sigma^2 = 64/4 = 16 = "
      f"{radar.db10(16):.2f} dB")
print(f"  largest raw sample |x|^2/sigma^2 = {np.max(np.abs(x)**2) / 4:.2f} at sample {int(np.argmax(np.abs(x)))}")
print(f"  output peak at sample {peak_i}, |y|^2 = {norm[peak_i]:.1f} x output noise power;"
      f" largest noise-only output {away.max():.1f}")
CHECK(abs(peak_i - 200) <= 16, "matched-filter peak within tau/4 of the echo (%d)", peak_i)
CHECK(norm[peak_i] > 2 * away.max(), "peak stands well above the noise-only outputs")
pfa = 1e-6
for snr in (0.25, 16.0, radar.from_db10(13.18)):
    pd = float(radar.detection_probability(snr, pfa))
    print(f"  P_fa = 1e-6, SNR {radar.db10(snr):6.2f} dB: P_d = {pd:.4f}")
    CHECK_CLOSE(pd, rice_pd(snr, pfa), 1e-6, f"P_d at SNR {snr:.3g} vs Rice integral")

# ---------------------------------------------------------------------------
# 5.2 The matched filter as a correlator
# ---------------------------------------------------------------------------
example("5.9", "Correlation by FFT and by hand")
rng = np.random.default_rng(10)
x = radar.complex_noise(10, 1.0, rng)
hh = radar.complex_noise(4, 1.0, rng)
y_fft = radar.fft_correlate(x, hh)
y_np = np.correlate(x, hh, "full")
y_loop = np.array([sum(x[kk + lag] * np.conj(hh[kk]) for kk in range(4) if 0 <= kk + lag < 10)
                   for lag in range(-3, 10)])
print(f"x: 10 samples, h: 4 samples -> {len(y_fft)} lags, -3 ... 9, zero lag at index {len(hh) - 1}")
print(f"  max |fft_correlate - np.correlate| < 1e-12: {np.max(np.abs(y_fft - y_np)) < 1e-12}")
print(f"  max |fft_correlate - direct sum|   < 1e-12: {np.max(np.abs(y_fft - y_loop)) < 1e-12}")
z0 = np.sum(x[:4] * np.conj(hh))
print(f"  zero lag: y[3] = {y_fft[3].real:+.4f}{y_fft[3].imag:+.4f}i = sum x[k] h*[k]")
CHECK(np.max(np.abs(y_fft - y_np)) < 1e-12, "FFT correlation = np.correlate")
CHECK(np.max(np.abs(y_fft - y_loop)) < 1e-12, "FFT correlation = direct sum")
CHECK(abs(y_fft[3] - z0) < 1e-12, "zero lag at index len(h) - 1")

example("5.10", "Autocorrelations: one peak height, many shapes")
b13 = radar.barker_code(13).astype(complex)
pulses_b = pulses + [("Barker code, 13 chips", b13)]
print("  pulse                                  R(0)   |R(1)|   largest |R| at |lag| >= 4")
for name, sp in pulses_b:
    R = radar.fft_correlate(sp, sp)
    z = len(sp) - 1
    a = np.abs(R)
    far = np.concatenate([a[:z - 3], a[z + 4:]])
    print(f"  {name:<38} {R[z].real:5.1f}   {a[z + 1]:6.2f}   {radar.db20(far.max() / a[z]):7.2f} dB")
    CHECK_CLOSE(R[z].real, radar.energy(sp), 1e-10, f"{name}: R(0) = E")
    CHECK(np.max(np.abs(R - np.conj(R[::-1]))) < 1e-10, "R(-n) = R*(n)")
    CHECK(np.max(a) <= a[z] + 1e-9, "|R(n)| <= R(0)")
    if name.startswith("rectangular, 64"):
        CHECK_CLOSE(a[z + 1], 63, 1e-10, "triangle 64 - |n|")
        CHECK_CLOSE(far.max(), 60, 1e-10, "triangle at lag 4")
    if name.startswith("rectangular, 16"):
        CHECK_CLOSE(a[z + 1], 60, 1e-10, "triangle 4(16 - |n|)")
        CHECK_CLOSE(far.max(), 48, 1e-10, "triangle 4(16 - 4)")
    if name.startswith("Barker"):
        CHECK_CLOSE(radar.db20(far.max() / a[z]), -20 * math.log10(13), 1e-10, "Barker sidelobes 1/13")
        CHECK(np.max(np.concatenate([a[:z], a[z + 1:]])) <= 1 + 1e-12, "Barker sidelobes at most 1")

example("5.11", "The spectrum of the autocorrelation")
R = radar.fft_correlate(chirp, chirp)                        # 127 lags
nf = 128
Rc = np.zeros(nf, dtype=complex)
Rc[:64] = R[63:]                                             # lags 0 ... 63
Rc[nf - 63:] = R[:63]                                        # lags -63 ... -1
lhs = np.fft.fft(Rc)
rhs = np.abs(np.fft.fft(chirp, nf)) ** 2
print(f"64-sample chirp, 128-point DFTs:")
print(f"  max |DFT(R) - |S|^2| / max |S|^2 < 1e-12: {np.max(np.abs(lhs - rhs)) / rhs.max() < 1e-12}")
print(f"  max |Im DFT(R)| / max |S|^2 < 1e-12: {np.max(np.abs(lhs.imag)) / rhs.max() < 1e-12}")
print(f"  R(0) = {R[63].real:.6f}   (1/128) sum |S_k|^2 = {rhs.sum() / nf:.6f}")
CHECK(np.max(np.abs(lhs - rhs)) / rhs.max() < 1e-12, "DFT of autocorrelation = |S|^2")
CHECK_CLOSE(rhs.sum() / nf, 64.0, 1e-10, "Parseval: R(0) = mean |S_k|^2 = E")

example("5.12", "The width of the main lobe")
w_rect = 2 * 64 * (1 - 1 / math.sqrt(2))
sinc3 = optimize.brentq(lambda u: np.sinc(u) - 1 / math.sqrt(2), 0.1, 0.9)
_, w_chirp, psl = radar.compressed_pulse_metrics(R, 1.0, upsample=64)
print("3-dB width of the matched-filter output |y| (samples; fs = 1):")
print(f"  rectangular, 64 samples (B ~ 1/64):  {w_rect:.2f}   = 2 tau (1 - 1/sqrt 2) = {2 * (1 - 1 / math.sqrt(2)):.4f} tau")
print(f"  linear FM, B = 0.25, T = 64:         {w_chirp:.2f}   sinc estimate {2 * sinc3:.4f}/B = {2 * sinc3 / 0.25:.2f}")
print(f"  first nulls: rectangular +/-64 samples (= tau), chirp ~ +/-4 samples (= 1/B); ratio 16 = BT")
CHECK_CLOSE(2 * sinc3, 0.88589, 1e-4, "sinc 3-dB width 0.886")
CHECK(abs(w_chirp - 2 * sinc3 / 0.25) < 0.05 * 2 * sinc3 / 0.25, "chirp width within 5%% of 0.886/B (%g)", w_chirp)
a = np.abs(R)
nulls_rect = 64
first_min = next(i for i in range(64, 127) if a[i + 1] > a[i])
CHECK(abs((first_min - 63) - 4) <= 1, "chirp first minimum near lag 1/B = 4 (%d)", first_min - 63)
CHECK_CLOSE(nulls_rect / 4, 16, 1e-12, "null ratio = BT")

example("5.13", "One peak or two")
print("two equal, in-phase echoes; matched-filter output peaks above half the maximum:")
for name, sp, seps in (("rectangular, 64 samples", radar.rect_pulse(64, 1.0), (32, 64, 96)),
                       ("linear FM, B T = 16", chirp, (2, 4, 8))):
    for d in seps:
        xx = np.zeros(400, dtype=complex)
        xx[100:100 + len(sp)] += sp
        xx[100 + d:100 + d + len(sp)] += sp
        out = radar.fft_correlate(xx, sp)
        npk = count_peaks(out)
        print(f"  {name:<24} separation {d:3d} samples: {npk} peak{'s' if npk > 1 else ''}")
        if name.startswith("rect"):
            CHECK(npk == (2 if d > 64 else 1), "rect: resolved only beyond tau (%d)", d)
        else:
            CHECK(npk == (2 if d >= 8 else 1), "chirp: resolved at 2/B (%d)", d)
for label, bw in (("S-band, 1 us pulse (B = 1 MHz)", 1e6), ("X-band SAR, B = 300 MHz", 300e6),
                  ("77 GHz automotive, B = 1 GHz", 1e9)):
    dr = C / (2 * bw)
    print(f"  {label:<34} c/(2B) = {dr:.4g} m")
    CHECK_CLOSE(dr, float(radar.pulse_range_resolution(1 / bw)), 1e-12, "c/(2B) = c tau/2 at tau = 1/B")

# ---------------------------------------------------------------------------
# 5.3 Mismatch loss
# ---------------------------------------------------------------------------
example("5.14", "The efficiency of a boxcar")
s16 = radar.rect_pulse(16, 1.0)
print("rectangular pulse of 16 samples through a boxcar of L samples:")
for L in (4, 8, 16, 32, 64):
    eta = radar.filter_efficiency(s16, np.ones(L))
    cf = min(L, 16) ** 2 / (16 * L)
    print(f"  L = {L:2d}: efficiency {eta:.4f}   mismatch loss {(max(-radar.db10(eta), 0.0) + 0.0):5.2f} dB")
    CHECK_CLOSE(eta, cf, 1e-12, f"boxcar efficiency min(L,N)^2/(N L), L = {L}")

example("5.15", "A Gaussian pulse through a Gaussian filter")
t = np.arange(-400, 401, dtype=float)
a0 = 20.0
print("Gaussian pulse exp(-t^2/2a^2), filter exp(-t^2/2b^2), a = 20 samples:")
for ratio in (1.0, 1.5, 2.0, 4.0):
    b = ratio * a0
    eta = radar.filter_efficiency(np.exp(-t ** 2 / (2 * a0 ** 2)), np.exp(-t ** 2 / (2 * b ** 2)))
    cf = 2 * a0 * b / (a0 ** 2 + b ** 2)
    print(f"  b/a = {ratio:3.1f}: efficiency {eta:.4f}   2ab/(a^2+b^2) = {cf:.4f}   loss {(max(-radar.db10(eta), 0.0) + 0.0):.2f} dB")
    CHECK_CLOSE(eta, cf, 1e-9, f"Gaussian efficiency at b/a = {ratio}")

example("5.16", "The RC filter, closed form against convolution")
print("rectangular pulse through an RC low-pass (B = two-sided 3-dB bandwidth, x = pi B tau):")
print("  B tau    RC loss    formula   2(1 - e^-x)^2/x")
for bt in (0.05, 0.2, 0.4, 1.0, 2.0, 5.0):
    xx_ = math.pi * bt
    exact = 2 * (1 - math.exp(-xx_)) ** 2 / xx_
    loss = -float(radar.db10(radar.rect_mismatch_efficiency(bt, "rc")))
    print(f"  {bt:5.2f}   {loss:6.3f} dB  {-10 * math.log10(exact):6.3f} dB   {exact:.4f}")
    CHECK_CLOSE(r8(loss), r8(-10 * math.log10(exact)), 2e-3, f"RC loss at B tau = {bt}")

example("5.17", "The best RC bandwidth")
bt_rc, loss_rc = radar.optimum_mismatch("rc")
g_fun = lambda x_: 2 * x_ * math.exp(-x_) - (1 - math.exp(-x_))
x_star = optimize.brentq(g_fun, 0.5, 3.0)
xn = 1.0
newton = []
for _ in range(4):
    gp = 2 * math.exp(-xn) - 2 * xn * math.exp(-xn) - math.exp(-xn)
    xn = xn - g_fun(xn) / gp
    newton.append(xn)
eta_star = 2 * (1 - math.exp(-x_star)) ** 2 / x_star
print("root of 2x e^-x = 1 - e^-x by Newton from x = 1: " + ", ".join(f"{v:.6f}" for v in newton))
print(f"  x* = {x_star:.4f}, B tau = x*/pi = {x_star / math.pi:.4f}, efficiency {eta_star:.4f}, "
      f"loss {-10 * math.log10(eta_star):.3f} dB")
print(f"  optimum_mismatch('rc'): B tau = {bt_rc:.4f}, loss {loss_rc:.3f} dB")
tau = 1e-6
bw = x_star / math.pi / tau
print(f"  1 us pulse: B = {bw / 1e3:.0f} kHz, baseband cutoff {bw / 2e3:.0f} kHz, RC = {1e6 / (math.pi * bw):.3f} us")
CHECK_CLOSE(newton[-1], x_star, 1e-12, "Newton converges to the brentq root")
CHECK_CLOSE(x_star, 1.2564, 1e-4, "x* = 1.2564")
CHECK_CLOSE(r8(bt_rc), r8(x_star / math.pi), 1e-3, "module optimum B tau")
CHECK_CLOSE(r8(loss_rc), r8(-10 * math.log10(eta_star)), 2e-3, "module optimum loss")
CHECK_CLOSE(1e6 / (math.pi * bw), tau * 1e6 / x_star, 1e-12, "RC = tau / x*")

example("5.18", "The ideal low-pass and the sine integral")


def ideal_eff(b):
    return (2 / math.pi * special.sici(math.pi * b / 2)[0]) ** 2 / b


def ideal_eff_peak(b):
    """Efficiency at the true maximum of y(t) = [Si(pi b (t + 1/2)) - Si(pi b (t - 1/2))]/(pi b), tau = 1."""
    tg = np.linspace(-1.0, 1.0, 20001)
    yv = (special.sici(np.pi * b * (tg + 0.5))[0] - special.sici(np.pi * b * (tg - 0.5))[0]) / (np.pi * b)
    return float(np.max(yv ** 2) * b), float(tg[np.argmax(np.abs(yv))])


print("rectangular pulse through a brick-wall low-pass of cutoff B/2:")
print("  B tau    module loss   Si formula (centre)   Si, true peak   peak at t/tau")
for bt in (0.5, 1.0, 2.0, 3.0):
    loss = -float(radar.db10(radar.rect_mismatch_efficiency(bt, "ideal")))
    want = -10 * math.log10(ideal_eff(bt))
    eta_pk, t_pk = ideal_eff_peak(bt)
    print(f"  {bt:5.1f}    {loss:6.3f} dB    {want:6.3f} dB             {-10 * math.log10(eta_pk):6.3f} dB       {abs(t_pk):+.3f}")
    CHECK_CLOSE(r8(loss), r8(-10 * math.log10(eta_pk)), 2e-3, f"ideal low-pass loss at B tau = {bt}, true peak")
    if bt < 2.86:
        CHECK_CLOSE(r8(loss), r8(want), 2e-3, f"ideal low-pass loss at B tau = {bt}, centre formula")
        CHECK(abs(t_pk) < 1e-9, "peak at the centre for B tau = %g", bt)
    else:
        CHECK(want - loss > 0.1, "centre formula overstates the loss at B tau = %g", bt)
u_min = optimize.brentq(lambda u: math.cos(math.pi * u) - np.sinc(u), 1.2, 1.6)
print(f"  centre is a maximum while B tau/2 < first minimum of sinc, u = {u_min:.4f}: B tau < {2 * u_min:.2f}")
CHECK_CLOSE(u_min, 1.4303, 1e-4, "first minimum of sinc at u = 1.4303 (tan x = x)")
si_inf = special.sici(1e6)[0]
print(f"  Si(inf) = pi/2: Si(1e6) = {si_inf:.6f}")
CHECK_CLOSE(si_inf, math.pi / 2, 1e-5, "Si(inf) = pi/2")

example("5.19", "The best brick wall, and the three filters side by side")
res = optimize.minimize_scalar(lambda b: -ideal_eff(b), bounds=(0.5, 3.0), method="bounded",
                               options={"xatol": 1e-8})
bt_id, loss_id = radar.optimum_mismatch("ideal")
# stationarity: d/db [Si(pi b/2)^2 / b] = 0  <=>  pi b sin(pi b/2)/(pi b/2) = Si(pi b/2)
stat = optimize.brentq(lambda b: 2 * math.sin(math.pi * b / 2) - special.sici(math.pi * b / 2)[0],
                       0.5, 1.9)
print(f"  module: B tau = {bt_id:.3f}, loss {loss_id:.2f} dB;  Si formula: B tau = {res.x:.3f}, "
      f"loss {-10 * math.log10(-res.fun):.2f} dB")
print(f"  stationarity 2 sin(pi B tau/2) = Si(pi B tau/2): B tau = {stat:.4f}")
print("  filter on a rectangular pulse     best B tau   loss")
print(f"  matched (integrate and dump)        -        0.00 dB")
print(f"  RC low-pass                       {bt_rc:6.3f}     {loss_rc:.2f} dB")
print(f"  brick-wall low-pass               {bt_id:6.3f}     {loss_id:.2f} dB")
CHECK_CLOSE(r8(bt_id), r8(res.x), 2e-3, "module ideal optimum vs Si formula")
CHECK_CLOSE(r8(loss_id), r8(-10 * math.log10(-res.fun)), 1e-3, "ideal optimum loss")
CHECK_CLOSE(res.x, stat, 1e-6, "minimize_scalar agrees with the stationarity root")

# ---------------------------------------------------------------------------
# 5.4 Straddle loss
# ---------------------------------------------------------------------------
spp = 1000
tri = radar.fft_correlate(np.ones(spp), np.ones(spp))


def mean_closed(a_):
    return 20 / math.log(10) * (-a_ - (1 - a_) * math.log(1 - a_)) / a_


example("5.20", "A peak between samples")
print("matched output of a rectangular pulse (a triangle), sampled every Delta:")
for frac in (0.5, 1.0):
    worst, _ = radar.straddle_loss_db(tri, int(frac * spp))
    want = 20 * math.log10(1 - frac / 2)
    print(f"  Delta = {frac:.1f} tau: worst {worst:.2f} dB   20 log10(1 - Delta/(2 tau)) = {want:.2f} dB")
    CHECK_CLOSE(r8(worst), r8(want), 1e-6, f"worst straddle at Delta = {frac} tau")
print(f"  as a power ratio: {10 ** (-6.0206 / 10):.3f} at Delta = tau, {10 ** (-2.4988 / 10):.3f} at Delta = tau/2")
CHECK_CLOSE(10 ** (20 * math.log10(0.5) / 10), 0.25, 1e-12, "-6.02 dB is a power ratio 1/4")

example("5.21", "Averaging over the offset")
for frac in (0.5, 1.0):
    _, mean = radar.straddle_loss_db(tri, int(frac * spp))
    a_ = frac / 2
    quad_mean = integrate.quad(lambda u: 20 * math.log10(1 - u), 0, a_)[0] / a_
    print(f"  Delta = {frac:.1f} tau: mean over offsets {mean:.2f} dB   closed form {mean_closed(a_):.2f} dB"
          f"   quadrature {quad_mean:.2f} dB")
    CHECK_CLOSE(r8(mean), r8(mean_closed(a_)), 5e-3, f"mean straddle at Delta = {frac} tau")
    CHECK_CLOSE(quad_mean, mean_closed(a_), 1e-9, "closed form = quadrature")

tri2 = radar.fft_correlate(np.ones(2000), np.ones(2000))     # 2000 fine samples per tau
example("5.22", "How finely to sample")
print("S-band radar, tau = 1 us (c tau/2 = 149.9 m):")
print("  Delta/tau   rate     range bin   worst     mean")
for frac in (1.0, 0.5, 0.25, 0.125):
    worst, mean = radar.straddle_loss_db(tri2, int(frac * 2000))
    print(f"  {frac:6.3f}   {1 / frac:4.0f} MHz   {C * frac * 1e-6 / 2:6.1f} m   {worst:6.2f} dB  {mean:6.2f} dB")
    CHECK_CLOSE(r8(worst), r8(20 * math.log10(1 - frac / 2)), 1e-6, f"worst at {frac}")
    CHECK_CLOSE(r8(mean), r8(mean_closed(frac / 2)), 5e-3, f"mean at {frac}")

example("5.23", "Sampling a sinc")
tt = np.arange(-8000, 8001) / 1000.0                         # units of 1/B
for frac in (1.0, 0.5):
    worst, mean = radar.straddle_loss_db(np.sinc(tt), int(frac * 1000))
    want = 20 * math.log10(np.sinc(frac / 2))
    qm = integrate.quad(lambda u: 20 * math.log10(np.sinc(u)), 0, frac / 2)[0] / (frac / 2)
    print(f"  compressed pulse sampled every {frac:.1f}/B: worst {worst:.2f} dB "
          f"(20 log10 sinc({frac / 2:g}) = {want:.2f} dB), mean {mean:.2f} dB (quadrature {qm:.2f} dB)")
    CHECK_CLOSE(r8(worst), r8(want), 1e-6, f"sinc worst at {frac}/B")
    CHECK_CLOSE(r8(mean), r8(qm), 5e-3, f"sinc mean at {frac}/B")
CHECK_CLOSE(20 * math.log10(np.sinc(0.5)), 20 * math.log10(2 / math.pi), 1e-12, "sinc(1/2) = 2/pi")

example("5.24", "The same loss in the frequency domain")
Nd = 64
kk = np.arange(Nd)
tone = np.exp(2j * np.pi * 10.5 * kk / Nd)                    # halfway between bins 10 and 11
spec = np.abs(np.fft.fft(tone))
on = np.abs(np.fft.fft(np.exp(2j * np.pi * 10 * kk / Nd)))
scal = radar.db20(spec.max() / on.max())
want = 20 * math.log10(1 / (Nd * math.sin(math.pi / (2 * Nd))))
print(f"64-point DFT, rectangular window, tone at bin 10.5:")
print(f"  largest bin {spec.max():.4f} against {on.max():.0f} on a bin centre: scalloping {scal:.3f} dB")
print(f"  Dirichlet kernel 1/(N sin(pi/2N)) -> {want:.3f} dB;  N -> inf: 20 log10(2/pi) = "
      f"{20 * math.log10(2 / math.pi):.3f} dB")
CHECK_CLOSE(scal, want, 1e-10, "scalloping = Dirichlet kernel at half a bin")
CHECK(abs(scal - 20 * math.log10(2 / math.pi)) < 0.002, "within 0.002 dB of 2/pi")

example("5.25", "A loss budget for the S-band radar")
base = radar.max_detection_range(13.2, 1e6, 40.0, 3e9, 1.0, 1e6, 3.0, 6.0)
rc_fine = spp / x_star                                        # RC in fine samples (tau = 1000)
y_rc = np.convolve(np.ones(spp), np.exp(-(np.arange(int(40 * rc_fine)) + 0.5) / rc_fine))
st_rc = radar.straddle_loss_db(y_rc, 500)
st_tri = radar.straddle_loss_db(tri, 500)
print(f"RC output (B tau = 0.4) sampled every tau/2: worst {st_rc[0]:.2f} dB, mean {st_rc[1]:.2f} dB"
      f" (triangle: {st_tri[0]:.2f}, {st_tri[1]:.2f})")
CHECK(st_rc[1] > st_tri[1], "the RC output's broader peak straddles less than the triangle")
rows = [("matched filter, sampled every tau/4 (mean straddle)", -radar.straddle_loss_db(tri, 250)[1]),
        ("RC filter at B tau = 0.4, sampled every tau/2", loss_rc - st_rc[1]),
        ("matched filter, sampled every tau (worst case)", -radar.straddle_loss_db(tri, 1000)[0])]
print(f"R_max at 13.2 dB with no processing loss: {base / 1e3:.2f} km")
for name, extra in rows:
    rm = radar.max_detection_range(13.2, 1e6, 40.0, 3e9, 1.0, 1e6, 3.0, 6.0 + extra)
    print(f"  {name:<52} {extra:4.2f} dB -> R_max {rm / 1e3:6.2f} km ({100 * (rm / base - 1):+.1f} %)")
    CHECK_CLOSE(rm, base * 10 ** (-extra / 40), 1e-10, f"R_max scales as 10^(-L/40): {name}")
CHECK_CLOSE(base, 165890.6871, 1e-9, "Chapter 1's 165.89 km")

# ---------------------------------------------------------------------------
# Exercise answers (checked, not quoted in the chapter)
# ---------------------------------------------------------------------------
print("\n--- Exercise answers")
# 5.1: P(|n|^2 > 10 sigma^2) = e^-10
rng = np.random.default_rng(101)
pw = np.abs(radar.complex_noise(4_000_000, 1.0, rng)) ** 2
frac10 = np.mean(pw > 10.0)
print(f"  ex 5.1: P(|n|^2 > 10 sigma^2) = e^-10 = {math.exp(-10):.3e}; Monte Carlo {frac10:.3e}")
CHECK(abs(frac10 - math.exp(-10)) < 4 * math.sqrt(math.exp(-10) / 4e6), "ex 5.1 exponential tail")
# 5.2: 12-sample integration of a 16-sample pulse
eta12 = radar.filter_efficiency(radar.rect_pulse(16, 1.0), np.ones(12))
print(f"  ex 5.2: 12 of 16 samples: efficiency {eta12:.4f}, loss {-radar.db10(eta12):.2f} dB")
CHECK_CLOSE(eta12, 0.75, 1e-12, "ex 5.2 eta = 12/16")
CHECK_CLOSE(-radar.db10(eta12), 1.2493873660829993, 1e-9, "ex 5.2 loss 1.25 dB")
# 5.3: mean cos^2 = 1/N
print(f"  ex 5.3: random filter, N = 13: mean efficiency 1/13 = {1 / 13:.4f}; N = 1000: {10 * math.log10(1000):.0f} dB")
CHECK_CLOSE(10 * math.log10(1000), 30.0, 1e-12, "ex 5.3 30 dB")
# 5.4: the factor 2 in dB
print(f"  ex 5.4: 10 log10 2 = {10 * math.log10(2):.2f} dB")
# 5.5: 13-chip code (continues the Example 5.6 generator, as THEORY.md does)
snr13, se13 = radar.matched_filter_output_snr(radar.barker_code(13), 1.0, 4000, rng5)
print(f"  ex 5.5: 13-chip code: MC SNR gain {radar.db10(snr13):.2f} dB; 10 log10 13 = {10 * math.log10(13):.2f} dB")
CHECK(abs(snr13 - 13) <= 3 * se13, "ex 5.5 13-chip gain within 3 SE")
CHECK_CLOSE(10 * math.log10(13), 11.139433523068368, 1e-12, "ex 5.5 11.14 dB")
# 5.6: equal energies
e_long = radar.energy(radar.rect_pulse(10e-6, 10e6, math.sqrt(1e3)), 1 / 10e6)
e_short = radar.energy(radar.rect_pulse(1e-6, 10e6, math.sqrt(10e3)), 1 / 10e6)
r_long, r_short = float(radar.pulse_range_resolution(10e-6)), float(radar.pulse_range_resolution(1e-6))
print(f"  ex 5.6: energies {e_long * 1e3:.1f} mJ and {e_short * 1e3:.1f} mJ; resolutions {r_long:.0f} m and {r_short:.1f} m")
CHECK_CLOSE(e_long, 0.01, 1e-12, "ex 5.6 10 mJ (long)")
CHECK_CLOSE(e_short, 0.01, 1e-12, "ex 5.6 10 mJ (short)")
CHECK_CLOSE(r_long, 1498.96229, 1e-8, "ex 5.6 c tau/2 for 10 us")
# 5.8: triangle falls to half amplitude at lag N/2
R16 = np.abs(radar.fft_correlate(radar.rect_pulse(16, 1.0, 2.0), radar.rect_pulse(16, 1.0, 2.0)))
print(f"  ex 5.8: |R(8)| / R(0) = {R16[15 + 8] / R16[15]:.2f}")
CHECK_CLOSE(R16[15 + 8] / R16[15], 0.5, 1e-12, "ex 5.8 half amplitude at lag 8")
# 5.10: bandwidths for given resolutions
print(f"  ex 5.10: 15 m needs B = {C / 30 / 1e6:.3f} MHz; 0.1 m needs B = {C / 0.2 / 1e9:.3f} GHz")
CHECK_CLOSE(C / 0.2, 1.49896229e9, 1e-9, "ex 5.10 1.499 GHz")
# 5.11: b/a for 1 dB loss
rr = optimize.brentq(lambda r_: 2 * r_ / (1 + r_ ** 2) - 10 ** (-0.1), 1.0, 10.0)
eta_r = radar.filter_efficiency(np.exp(-t ** 2 / (2 * a0 ** 2)), np.exp(-t ** 2 / (2 * (rr * a0) ** 2)))
print(f"  ex 5.11: 1 dB loss at b/a = {rr:.3f} (or {1 / rr:.3f}); filter_efficiency there {-radar.db10(eta_r):.3f} dB")
CHECK_CLOSE(rr, (10 ** 0.1) + math.sqrt(10 ** 0.2 - 1), 1e-10, "ex 5.11 root of r^2 - 2 r 10^0.1 + 1")
CHECK_CLOSE(-radar.db10(eta_r), 1.0, 1e-6, "ex 5.11 module confirms 1 dB")
# 5.14: asymptotes
for bt, form, name in ((0.05, lambda x_: 2 * x_, "2x"), (5.0, lambda x_: 2 / x_, "2/x")):
    x_ = math.pi * bt
    exact = 2 * (1 - math.exp(-x_)) ** 2 / x_
    print(f"  ex 5.14: B tau = {bt}: {name} gives {-10 * math.log10(form(x_)):.2f} dB, exact {-10 * math.log10(exact):.2f} dB")
CHECK_CLOSE(-10 * math.log10(2 * math.pi * 0.05), 5.0285, 1e-3, "ex 5.14 small-x asymptote")
# 5.16: centre stays the peak for B tau < 2.86
print(f"  ex 5.16: B tau < 2 u_min = {2 * u_min:.3f}")
# 5.17: sample spacing for 1 dB worst-case straddle
delta = 2 * (1 - 10 ** (-1 / 20))
tri_fine = radar.fft_correlate(np.ones(10000), np.ones(10000))
worst1, _ = radar.straddle_loss_db(tri_fine, int(round(delta * 10000)))
print(f"  ex 5.17: Delta = {delta:.4f} tau (fs = {1 / delta:.3f} MHz for tau = 1 us): worst {worst1:.3f} dB")
CHECK_CLOSE(r8(worst1), -1.0, 2e-3, "ex 5.17 worst straddle -1 dB")
CHECK_CLOSE(delta, 0.2175, 1e-4, "ex 5.17 0.2175 tau")
# 5.18: small-a expansion of the mean straddle loss
a_ = 1 / 8
approx = -20 / math.log(10) * a_ / 2
print(f"  ex 5.18: a = 1/8: -(10/ln 10) a = {approx:.3f} dB; closed form {mean_closed(a_):.3f} dB")
CHECK(abs(approx - mean_closed(a_)) < 0.04, "ex 5.18 expansion within 0.04 dB")
# 5.19: sinc sampled every 1/(4B)
w4 = radar.straddle_loss_db(np.sinc(tt), 250)[0]
print(f"  ex 5.19: sinc sampled every 1/(4B): worst {w4:.3f} dB = 20 log10 sinc(1/8) = {20 * math.log10(np.sinc(1 / 8)):.3f} dB")
CHECK_CLOSE(r8(w4), r8(20 * math.log10(np.sinc(1 / 8))), 1e-6, "ex 5.19")
# 5.20: power to buy back the RC receiver loss
lb = loss_rc - st_rc[1]
print(f"  ex 5.20: {lb:.2f} dB -> peak power x {10 ** (lb / 10):.3f} (or pulse {10 ** (lb / 10):.3f}x longer)")
CHECK_CLOSE(radar.max_detection_range(13.2, 1e6 * 10 ** (lb / 10), 40.0, 3e9, 1.0, 1e6, 3.0, 6.0 + lb),
            radar.max_detection_range(13.2, 1e6, 40.0, 3e9, 1.0, 1e6, 3.0, 6.0), 1e-10, "ex 5.20 range restored")

sys.exit(book_finish(5))
