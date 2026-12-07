"""ch06.py - worked examples of Chapter 6, "Pulse Compression with Linear FM".

Every number quoted in book/06-pulse-compression.md is printed here and
checked against an independent value: a closed form (the sinc, the exact
zero-Doppler cut, Fresnel integrals, the continuous Hamming transform), a
second method (a Monte Carlo average, a hand-written radar equation, a
root of an equation) or a known constant.

Conventions: complex baseband with the carrier exp(+i2 pi f_c t), so a
closing target (positive Doppler f_D = 2 v_r / lambda) multiplies the echo
by exp(+i2 pi f_D t). The chirp is s(t) = exp(i pi k t^2), k = B/T.
"""
import math, sys
import numpy as np
from scipy import optimize, special
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import radar

C = radar.C_LIGHT


def r8(x):
    """Round to 8 significant digits, so printed values do not depend on the platform."""
    return float(f"{x:.8g}")


def hand_radar_snr(p, g_db, f, rcs, r, bw, nf_db, loss_db):
    """The radar equation written out by hand (independent of radar.py)."""
    lam = 299792458.0 / f
    g = 10 ** (g_db / 10)
    k_b = 1.380649e-23
    return p * g * g * lam * lam * rcs / ((4 * math.pi) ** 3 * r ** 4 * k_b * 290.0 * bw
                                           * 10 ** (nf_db / 10) * 10 ** (loss_db / 10))


def fft_interp(y, up=16):
    """Band-limited interpolation of a sampled output by zero-padding its spectrum
    (the same method as radar.compressed_pulse_metrics). Returns complex samples."""
    y = np.asarray(y, dtype=complex)
    n = len(y)
    spec = np.fft.fft(y)
    m = n * up
    pad = np.zeros(m, dtype=complex)
    h = (n + 1) // 2
    pad[:h] = spec[:h]
    pad[m - (n - h):] = spec[h:]
    return np.fft.ifft(pad) * up


def exact_cut(tau, T, k):
    """|chi(tau, 0)| / T of a continuous chirp: (1 - |tau|/T) |sinc(k tau (T - |tau|))|."""
    a = np.abs(tau)
    return (1 - a / T) * np.abs(np.sinc(k * tau * (T - a)))


def delayed_chirp(tt, tau, bw, dur, fd=0.0, down=False):
    """A chirp echo delayed by tau (any real number) and shifted by fd, sampled at times tt."""
    k = (-1 if down else 1) * bw / dur
    u = tt - tau
    return np.where(np.abs(u) <= dur / 2, np.exp(1j * np.pi * k * u ** 2), 0) * np.exp(2j * np.pi * fd * tt)


def nlfm_pulse(bw, dur, fs):
    """A nonlinear-FM pulse whose power spectrum follows a Hamming weight
    0.54 + 0.46 cos(2 pi f/B), by stationary phase: the time spent near f is
    proportional to the weight W(f). Returns (t, s)."""
    n = int(round(dur * fs))
    t = (np.arange(n) - (n - 1) / 2.0) / fs
    f = np.linspace(-bw / 2, bw / 2, 200001)
    w = 0.54 + 0.46 * np.cos(2 * np.pi * f / bw)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(f))])
    t_of_f = cum / cum[-1] * dur - dur / 2
    f_inst = np.interp(t, t_of_f, f)
    return t, np.exp(2j * np.pi * np.cumsum(f_inst) / fs)


# The worked example's chirp, used throughout.
B, T, FS = 10e6, 100e-6, 40e6
K = B / T
t, s = radar.lfm_chirp(B, T, FS)
N = len(s)
ZERO = N - 1
sinc_w = 2 * optimize.brentq(lambda x: np.sinc(x) - 2 ** -0.5, 0.1, 0.9)    # 0.8859
xs = np.linspace(1.0, 2.0, 1_000_001)
sinc_psl = 20 * math.log10(np.abs(np.sinc(xs)).max())                        # -13.26 dB
x_sl = xs[np.argmax(np.abs(np.sinc(xs)))]                                     # 1.4303

# ---------------------------------------------------------------------------
example("6.1", "The energy-resolution dilemma")
g_db, f0, rcs, rng_m, nf, loss = 33.0, 3e9, 1.0, 100e3, 3.0, 4.0
need_db = 13.2
print(f"S-band radar: 3 GHz, G = 33 dBi, sigma = 1 m^2, R = 100 km, F = 3 dB, L = 4 dB, "
      f"SNR needed {need_db} dB")
p_need = {}
for tau in (1e-6, 100e-6):
    per_watt = float(radar.radar_equation_snr(1.0, g_db, f0, rcs, rng_m, 1 / tau, nf, loss))
    p = 10 ** (need_db / 10) / per_watt
    p_need[tau] = p
    res = float(radar.pulse_range_resolution(tau))
    print(f"  tau = {tau * 1e6:5.0f} us: SNR per watt {10 * math.log10(per_watt):.2f} dB, "
          f"peak power needed {p / 1e3:9.1f} kW, energy {p * tau:.4f} J, resolution c tau/2 = {res:8.1f} m")
    CHECK_CLOSE(per_watt, hand_radar_snr(1.0, g_db, f0, rcs, rng_m, 1 / tau, nf, loss), 1e-9,
                "radar equation SNR per watt vs hand formula")
    CHECK_CLOSE(res, 299792458.0 * tau / 2, 1e-12, "c tau / 2")
print(f"  chirp of B = 1 MHz on the 100 us pulse: resolution c/(2B) = {C / 2e6:.1f} m")
CHECK_CLOSE(p_need[1e-6] / p_need[100e-6], 100.0, 1e-9, "100x longer pulse needs 100x less peak power")
CHECK_CLOSE(p_need[1e-6] * 1e-6, p_need[100e-6] * 100e-6, 1e-9, "both pulses need the same energy")
CHECK_CLOSE(C / 2e6, 149.896229, 1e-8, "c/(2B) at 1 MHz")

# ---------------------------------------------------------------------------
example("6.2", "Same length, different bandwidth")
rect = radar.rect_pulse(T, FS)
yr = np.abs(radar.pulse_compress(rect, rect))
half = yr.max() / math.sqrt(2)
above = np.nonzero(yr >= half)[0]
# the triangle is exactly linear between samples, so linear interpolation is exact
lo, hi = above[0], above[-1]
left = lo - (yr[lo] - half) / (yr[lo] - yr[lo - 1])
right = hi + (yr[hi] - half) / (yr[hi] - yr[hi + 1])
w_rect = (right - left) / FS
_, w_chirp, _ = radar.compressed_pulse_metrics(radar.pulse_compress(s, s), FS)
print(f"100 us unmodulated pulse: 3-dB width of its matched output {w_rect * 1e6:.2f} us "
      f"= {w_rect / T:.4f} T (triangle: 2(1 - 1/sqrt 2) T = {2 * (1 - 2 ** -0.5):.4f} T)")
print(f"100 us chirp, B = 10 MHz: 3-dB width {w_chirp * 1e9:.2f} ns = {w_chirp * B:.4f}/B")
print(f"  ratio of widths {w_rect / w_chirp:.1f}; in range {C * w_rect / 2:.1f} m against {C * w_chirp / 2:.2f} m")
CHECK_CLOSE(w_rect / T, 2 * (1 - 2 ** -0.5), 1e-3, "triangle 3-dB width")
CHECK_CLOSE(w_chirp * B, sinc_w, 2e-3, "chirp 3-dB width = sinc's 0.8859/B")
CHECK_CLOSE(w_rect / w_chirp, 2 * (1 - 2 ** -0.5) * B * T / sinc_w, 3e-3, "width ratio = 0.5858 BT / 0.8859")

# ---------------------------------------------------------------------------
example("6.3", "The chirp's instantaneous frequency")
fi = radar.instantaneous_frequency(s, FS)
tm = 0.5 * (t[1:] + t[:-1])
slope = np.polyfit(tm, fi, 1)[0]
print(f"B = 10 MHz, T = 100 us, k = B/T = {K:.3g} Hz/s, fs = 40 MHz, {N} samples")
print(f"  first and last midpoints t = {tm[0] * 1e6:+.5f} us, {tm[-1] * 1e6:+.5f} us")
print(f"  instantaneous frequency {fi[0] / 1e6:+.4f} ... {fi[-1] / 1e6:+.4f} MHz, "
      f"slope {r8(slope):.6g} Hz/s, max |f - k t| = {np.abs(fi - K * tm).max():.2g} Hz")
print(f"  largest phase step per sample {np.abs(np.diff(np.unwrap(np.angle(s)))).max() / math.pi:.4f} pi rad")
CHECK_CLOSE(slope, K, 1e-6, "slope of the instantaneous frequency = k")
CHECK_CLOSE(fi[0], K * tm[0], 1e-6, "first frequency = k t at the first midpoint")
CHECK_CLOSE(fi[0], -4.9975e6, 1e-9, "first frequency = -k (N - 2)/(2 fs)")
CHECK(np.abs(fi - K * tm).max() < 1e-3, "instantaneous frequency is exactly k t at the midpoints")
CHECK_CLOSE(np.abs(np.diff(np.unwrap(np.angle(s)))).max() / math.pi, 0.249875, 1e-9,
            "edge phase step = pi B (1 - 1/N)/fs = 0.249875 pi")

# ---------------------------------------------------------------------------
example("6.4", "Sampling a chirp too slowly")
for fs2 in (40e6, 12e6, 8e6):
    t2, s2 = radar.lfm_chirp(B, T, fs2)
    f2 = radar.instantaneous_frequency(s2, fs2)
    tm2 = 0.5 * (t2[1:] + t2[:-1])
    true = K * tm2
    wrong = np.mean(np.abs(f2 - true) > 1.0)
    print(f"fs = {fs2 / 1e6:4.0f} MHz ({len(s2):4d} samples): measured {f2[0] / 1e6:+.4f} ... "
          f"{f2[-1] / 1e6:+.4f} MHz, true {true[0] / 1e6:+.4f} ... {true[-1] / 1e6:+.4f} MHz, "
          f"aliased fraction {wrong:.3f}")
    dif = np.abs(f2 - true) % fs2
    CHECK(np.minimum(dif, fs2 - dif).max() < 1e-3 * fs2, "measured frequency = true frequency folded by fs")
    if fs2 == 8e6:
        CHECK_CLOSE(wrong, 1 - (fs2 / 2) / (K * tm2[-1]), 2.0 / len(s2), "aliased fraction = 1 - (fs/2)/(k t_max)")
        CHECK_CLOSE(f2[0], K * tm2[0] + fs2, 1e-6, "lowest frequencies fold up by fs")
    else:
        CHECK(wrong == 0.0, "fs >= B: no aliasing")

# ---------------------------------------------------------------------------
example("6.5", "A flat spectrum by stationary phase")
nfft = 1 << 20
f = np.fft.fftshift(np.fft.fftfreq(nfft, 1 / FS))
df = f[1] - f[0]
S = np.fft.fftshift(np.fft.fft(s, nfft)) / FS
norm = np.abs(S) ** 2 / (T / B)
inner = np.abs(f) <= 0.4 * B
band = np.abs(f) <= 0.5 * B
e_total = np.sum(np.abs(S) ** 2) * df
e_band = np.sum(np.abs(S[band]) ** 2) * df
print(f"BT = 1000 chirp, FFT of {nfft} points; T/B = {T / B:.0e} s^2")
print(f"  mean |S(f)|^2 / (T/B) over |f| < 0.4 B: {norm[inner].mean():.4f}")
print(f"  energy: integral |S|^2 df = {e_total * 1e6:.6f} us (E = T = 100 us); "
      f"inside |f| < B/2: {e_band / e_total * 100:.2f} %")
CHECK_CLOSE(norm[inner].mean(), 1.0, 2e-3, "stationary phase: |S|^2 = T/B across the band")
CHECK_CLOSE(e_total, T, 1e-9, "Parseval: energy = T")
CHECK(e_band / e_total > 0.99, "over 99 % of the energy inside the band")

# ---------------------------------------------------------------------------
example("6.6", "Fresnel ripples")


def fresnel_spectrum(fr, dur, k):
    """|S(f)|^2 of exp(i pi k t^2), |t| < dur/2, from the Fresnel integrals."""
    x1 = np.sqrt(2 * k) * (-dur / 2 - fr / k)
    x2 = np.sqrt(2 * k) * (dur / 2 - fr / k)
    s1, c1 = special.fresnel(x1)
    s2, c2 = special.fresnel(x2)
    return ((c2 - c1) ** 2 + (s2 - s1) ** 2) / (2 * k)


print("  BT    ripple over |f| < 0.4B (FFT)   (Fresnel integrals)    energy in |f| < B/2")
ripple = {}
for bt in (20, 100, 1000):
    tb = bt / B
    kb = B / tb
    _, sb = radar.lfm_chirp(B, tb, FS)
    Sb = np.fft.fftshift(np.fft.fft(sb, nfft)) / FS
    pn = np.abs(Sb) ** 2 / (tb / B)
    pf = fresnel_spectrum(f, tb, kb) / (tb / B)
    lo_fft, hi_fft = 10 * math.log10(pn[inner].min()), 10 * math.log10(pn[inner].max())
    lo_fr, hi_fr = 10 * math.log10(pf[inner].min()), 10 * math.log10(pf[inner].max())
    frac = np.sum(np.abs(Sb[band]) ** 2) * df / tb
    frac_fr = np.sum(pf[band]) * (tb / B) * df / tb
    ripple[bt] = (lo_fr, hi_fr, frac)
    print(f"  {bt:4d}  {lo_fft:+.2f} ... {hi_fft:+.2f} dB             {lo_fr:+.2f} ... {hi_fr:+.2f} dB"
          f"          {frac * 100:.1f} %")
    CHECK(abs(lo_fft - lo_fr) < 0.05 and abs(hi_fft - hi_fr) < 0.05, "FFT ripple within 0.05 dB of Fresnel")
    CHECK_CLOSE(frac, frac_fr, 5e-3, "energy in band: FFT vs Fresnel")
CHECK(ripple[20][1] - ripple[20][0] > ripple[100][1] - ripple[100][0] > ripple[1000][1] - ripple[1000][0],
      "ripple shrinks as BT grows")

# ---------------------------------------------------------------------------
example("6.7", "Compressing the BT = 1000 chirp")
y = radar.pulse_compress(s, s)
pk_t, width, psl = radar.compressed_pulse_metrics(y, FS)
tau_g = np.linspace(1e-6 * T, 0.999 * T, 2_000_001)
ex = exact_cut(tau_g, T, K)
first_null = (T - math.sqrt(T * T - 4 / K)) / 2
exact_psl = 20 * math.log10(ex[tau_g > first_null].max())
print(f"peak |y| = {abs(y[ZERO]):.1f} = N, i.e. {abs(y[ZERO]) / N:.6f} x T; peak at lag "
      f"{(pk_t - ZERO / FS) * 1e9:+.3f} ns")
print(f"3-dB width {width * 1e9:.2f} ns = {width * B:.4f}/B (sinc {sinc_w:.4f}/B); "
      f"Rayleigh resolution c/(2B) = {C / (2 * B):.2f} m")
print(f"compression ratio T/(1/B) = BT = {B * T:.0f}; peak sidelobe {psl:.2f} dB "
      f"(exact cut {exact_psl:.2f} dB, sinc limit {sinc_psl:.2f} dB)")
CHECK_CLOSE(abs(y[ZERO]), N, 1e-9, "peak = energy = N")
CHECK(abs(pk_t - ZERO / FS) < 1e-12, "peak at zero lag")
CHECK_CLOSE(width * B, sinc_w, 2e-3, "3-dB width 0.8859/B")
CHECK_CLOSE(psl, exact_psl, 0.01, "PSL vs exact finite-BT cut")
CHECK_CLOSE(exact_psl, sinc_psl, 0.02, "BT = 1000 within 0.02 dB of the sinc")
CHECK_CLOSE(C / (2 * B), 14.9896229, 1e-8, "c/(2B) at 10 MHz")

# ---------------------------------------------------------------------------
example("6.8", "The exact zero-Doppler cut")
print("  lag tau     |y|/N (sampled)   exact (1-|tau|/T)|sinc(k tau (T-|tau|))|   sinc(B tau)")
for m in (0, 2, 4, 6, 40, 42, 402):
    tau = m / FS
    got = abs(y[ZERO + m]) / N
    want = float(exact_cut(tau, T, K))
    print(f"  {tau * 1e9:7.1f} ns   {got:.6f}          {want:.6f}                                  "
          f"{abs(np.sinc(B * tau)):.6f}")
    # the sampled sum is a Dirichlet kernel; it matches the continuous cut to O(1/N) near the peak
    CHECK(abs(got - want) < 2e-3, "sampled cut vs exact formula")
print(f"first null at tau = {first_null * 1e9:.3f} ns (1/B = 100 ns); first sidelobe near "
      f"{x_sl:.4f}/B = {x_sl / B * 1e9:.1f} ns")
CHECK_CLOSE(first_null * B, 1 + 1 / (B * T), 1e-5, "first null ~ (1 + 1/BT)/B")
CHECK_CLOSE(x_sl, 1.4303, 1e-4, "sinc's first sidelobe at 1.4303")

# ---------------------------------------------------------------------------
example("6.9", "Two targets one resolution cell apart")
pad = 200
tt = (np.arange(N + 2 * pad) - pad - (N - 1) / 2) / FS
print("  spacing  phase    |y| at each target   |y| midway   midway re targets")
two = {}
for sep in (1.0, 2.0):
    for ph in (0, 90, 180):
        rx = delayed_chirp(tt, 0.0, B, T) + np.exp(1j * math.radians(ph)) * delayed_chirp(tt, sep / B, B, T)
        yi = np.abs(fft_interp(radar.pulse_compress(rx, s), 16))
        z = (ZERO + pad) * 16
        step = int(round(sep / B * FS * 16))
        a, b, mid = yi[z] / N, yi[z + step] / N, yi[z + step // 2] / N
        rel = 20 * math.log10(max(mid, 1e-12) / max(a, b))
        two[(sep, ph)] = (a, mid, rel)
        rel_s = f"{rel:+.2f} dB" if mid > 1e-6 else "null"
        print(f"  {sep:.0f}/B     {ph:3d} deg  {a:.3f}  {b:.3f}         {mid:.3f}        {rel_s}")
        z_c = np.exp(1j * math.radians(ph))
        CHECK_CLOSE(a, abs(1 + z_c * np.sinc(sep)), 3e-3, "target response vs sinc sum")
        CHECK_CLOSE(mid, abs(np.sinc(sep / 2) * (1 + z_c)), 3e-3, "midway response vs sinc sum")
CHECK_CLOSE(two[(1.0, 0)][2], 20 * math.log10(2 * np.sinc(0.5)), 0.01, "in phase at 1/B: midway 2.09 dB above")
CHECK_CLOSE(two[(1.0, 90)][2], 20 * math.log10(math.sqrt(2) * np.sinc(0.5)), 0.01, "quadrature at 1/B: -0.91 dB dip")

# ---------------------------------------------------------------------------
example("6.10", "Equal energy, equal SNR")
rng = np.random.default_rng(6)
_, s25 = radar.lfm_chirp(10e6, 25e-6, 40e6)
short = radar.rect_pulse(6.25e-6, 40e6, 2.0)
rows = [("chirp 25 us, B = 10 MHz, amplitude 1", s25, C / (2 * 10e6)),
        ("unmodulated 6.25 us, amplitude 2", short, float(radar.pulse_range_resolution(6.25e-6)))]
print("noise power 1 per sample, 4000 noise draws; E/sigma^2 = 1000 = 30.00 dB")
for name, pulse, res in rows:
    snr, se = radar.matched_filter_output_snr(pulse, 1.0, 4000, rng)
    print(f"  {name:38s} E = {radar.energy(pulse):6.0f}, peak power {abs(pulse[0]) ** 2:.0f}: "
          f"SNR {10 * math.log10(snr):.2f} dB (+/- {10 * math.log10(1 + se / snr):.2f}), resolution {res:6.1f} m")
    CHECK_CLOSE(radar.energy(pulse), 1000.0, 1e-12, "energy 1000")
    CHECK(abs(snr - 1000) < 3 * se, "SNR within 3 standard errors of E/sigma^2")

# ---------------------------------------------------------------------------
example("6.11", "A target below the noise")
rng = np.random.default_rng(11)
_, s_b = radar.lfm_chirp(10e6, 100e-6, 10e6)       # fs = B: one sample per 1/B, N = BT
amp = 0.1
in_snr = amp ** 2 / 1.0
snr, se = radar.matched_filter_output_snr(amp * s_b, 1.0, 4000, rng)
print(f"BT = 1000 chirp sampled at fs = B: N = {len(s_b)} samples, amplitude {amp}, noise power 1")
print(f"  SNR per sample {10 * math.log10(in_snr):+.2f} dB; after compression {10 * math.log10(snr):+.2f} dB "
      f"(+/- {10 * math.log10(1 + se / snr):.2f}); expected N |a|^2 = {len(s_b) * in_snr:.0f} = "
      f"{10 * math.log10(len(s_b) * in_snr):+.2f} dB")
print(f"  compression gain {10 * math.log10(snr / in_snr):.2f} dB; 10 log10 BT = {10 * math.log10(B * T):.2f} dB")
CHECK(len(s_b) == 1000, "N = BT at fs = B")
CHECK(abs(snr - 10.0) < 3 * se, "output SNR within 3 standard errors of 10")
CHECK_CLOSE(10 * math.log10(B * T), 30.0, 1e-12, "10 log10 1000 = 30 dB")

# ---------------------------------------------------------------------------
example("6.12", "The radar equation for a compressed pulse")
p_t = 20.9e3
for label, bw in (("noise bandwidth B = 1 MHz (wrong)", 1e6), ("noise bandwidth 1/T = 10 kHz", 1e4)):
    snr_db = 10 * math.log10(float(radar.radar_equation_snr(p_t, g_db, f0, rcs, rng_m, bw, nf, loss)))
    print(f"  P_t = 20.9 kW, T = 100 us, {label:34s}: SNR {snr_db:+.2f} dB")
    if bw == 1e6:
        wrong_db = snr_db
    else:
        right_db = snr_db
print(f"  difference {right_db - wrong_db:.2f} dB = 10 log10(BT) with BT = {1e6 * 100e-6:.0f}")
CHECK_CLOSE(right_db - wrong_db, 20.0, 1e-9, "compression gain 10 log10 BT = 20 dB")
CHECK_CLOSE(right_db, 10 * math.log10(hand_radar_snr(p_t, g_db, f0, rcs, rng_m, 1e4, nf, loss)), 1e-9,
            "radar equation vs hand formula")
CHECK_CLOSE(right_db, need_db, 2e-3, "20.9 kW for 100 us meets 13.2 dB")

# ---------------------------------------------------------------------------
example("6.13", "A weak target in the sidelobes")
d = int(round(1.5e-6 * FS))
weak = radar.from_db20(-35.0)
rx_s = np.zeros(3 * N, dtype=complex)
rx_s[N:2 * N] = s
rx_w = np.zeros(3 * N, dtype=complex)
rx_w[N + d:2 * N + d] = weak * s
z = ZERO + N
mask = {}
for wname in (None, "hamming"):
    ys = np.abs(fft_interp(radar.pulse_compress(rx_s, s, wname), 16))
    yw = np.abs(fft_interp(radar.pulse_compress(rx_w, s, wname), 16))
    pk = ys[z * 16]
    win = ys[(z + 40) * 16:(z + 80) * 16 + 1]
    side = 20 * math.log10(win.max() / pk)
    wk = 20 * math.log10(yw[(z + d) * 16] / pk)
    mask[wname] = (side, wk)
    print(f"  {(wname or 'no taper'):9s}: strong target's sidelobes 1.0-2.0 us away peak at {side:6.2f} dB; "
          f"weak target at 1.5 us: {wk:6.2f} dB; margin {wk - side:+.2f} dB")
    CHECK_CLOSE(wk, -35.0, 1e-6, "weak target's own peak at -35 dB")
CHECK(mask[None][0] > -35.0, "untapered sidelobes above the weak target")
CHECK(mask["hamming"][1] - mask["hamming"][0] > 10.0, "Hamming: weak target clear by more than 10 dB")
CHECK_CLOSE(mask[None][0], 20 * math.log10(1 / (math.pi * 10.5)), 0.6,
            "untapered sidelobe envelope ~ 1/(pi B tau) at the window's near edge")

# ---------------------------------------------------------------------------
example("6.14", "The Hamming taper on the BT = 1000 chirp")
w_h = radar.compression_taper("hamming", N)
yw = radar.pulse_compress(s, s, "hamming")
_, width_h, psl_h = radar.compressed_pulse_metrics(yw, FS)


def ham_ft(x):
    return (0.54 * np.sinc(x) + 0.23 * (np.sinc(x - 1) + np.sinc(x + 1))) / 0.54


fgrid = np.linspace(2.0, 20.0, 1_800_001)
ham_psl = 20 * math.log10(np.abs(ham_ft(fgrid)).max())
ham_w = 2 * optimize.brentq(lambda x: ham_ft(x) - 2 ** -0.5, 0.1, 1.5)
print(f"taper ends {w_h[0]:.4f}, centre {w_h[(N - 1) // 2]:.4f}; peak |y| = {abs(yw[ZERO]):.1f} = sum w")
print(f"3-dB width {width_h * 1e9:.1f} ns = {width_h * B:.4f}/B (x{width_h / width:.2f}); "
      f"peak sidelobe {psl_h:.2f} dB (continuous Hamming {ham_psl:.2f} dB)")
CHECK_CLOSE(abs(yw[ZERO]), w_h.sum(), 1e-9, "tapered peak = sum of weights")
CHECK_CLOSE(psl_h, ham_psl, 0.05, "Hamming PSL vs continuous transform")
CHECK_CLOSE(width_h / width, ham_w / sinc_w, 3e-3, "mainlobe widening vs continuous")
CHECK_CLOSE(w_h[0], 0.08, 1e-4, "Hamming pedestal 0.08 at the ends")

# ---------------------------------------------------------------------------
example("6.15", "The continuous Hamming transform")
null_h = optimize.brentq(ham_ft, 1.5, 2.5)
print(f"W(nu)/W(0) = [0.54 sinc nu + 0.23 (sinc(nu-1) + sinc(nu+1))]/0.54")
print(f"  W(1)/W(0) = {ham_ft(1.0):.6f}; first null at nu = {null_h:.4f} (uniform: 1)")
print(f"  3-dB width {ham_w:.4f} (uniform {sinc_w:.4f}), ratio {ham_w / sinc_w:.4f}; "
      f"highest sidelobe {ham_psl:.2f} dB at nu = {fgrid[np.argmax(np.abs(ham_ft(fgrid)))]:.3f}")
CHECK_CLOSE(ham_ft(1.0), 0.23 / 0.54, 1e-12, "W(1) = 0.23/0.54 (only one sinc survives)")
CHECK_CLOSE(null_h, 2.0, 1e-9, "Hamming's first null at nu = 2")
CHECK_CLOSE(ham_w, 1.3030, 2e-4, "Hamming 3-dB width 1.303")
CHECK_CLOSE(ham_psl, -42.675, 0.002, "Hamming PSL -42.68 dB")
CHECK_CLOSE(ham_w / sinc_w, 1.4708, 2e-4, "widening 1.47")

# ---------------------------------------------------------------------------
example("6.16", "The SNR loss three ways")
loss_h = radar.window_snr_loss_db(w_h)
loss_formula = 10 * math.log10((0.54 ** 2 + 2 * 0.23 ** 2) / 0.54 ** 2)
noise_gain = np.sum(np.abs(w_h * s) ** 2)
loss_filter = -10 * math.log10((abs(yw[ZERO]) ** 2 / noise_gain) / radar.energy(s))
rng = np.random.default_rng(16)
n_tr = 2000
noise = radar.complex_noise((n_tr, N), 1.0, rng)
out_mf = np.abs(noise @ np.conj(s)) ** 2
out_h = np.abs(noise @ np.conj(w_h * s)) ** 2
snr_mf = N ** 2 / out_mf.mean()
snr_h = w_h.sum() ** 2 / out_h.mean()
loss_mc = 10 * math.log10(snr_mf / snr_h)
print(f"  N sum w^2 / (sum w)^2:                {loss_h:.4f} dB")
print(f"  continuous 1 + 2 (0.23/0.54)^2 = {1 + 2 * (0.23 / 0.54) ** 2:.4f}: {loss_formula:.4f} dB")
print(f"  filter's peak^2 / (noise gain x E):   {loss_filter:.4f} dB")
print(f"  Monte Carlo, {n_tr} noise draws:         {loss_mc:.2f} dB")
CHECK_CLOSE(loss_h, loss_formula, 1e-3, "taper loss vs continuous formula")
CHECK_CLOSE(loss_h, loss_filter, 1e-9, "taper loss vs filter peak and noise gain")
CHECK_CLOSE(loss_mc, loss_formula, 0.05, "Monte Carlo loss vs formula")

# ---------------------------------------------------------------------------
example("6.17", "A menu of tapers")
print("  taper              3-dB width   peak sidelobe   SNR loss")
menu = {}
for name, wv in (("uniform", np.ones(N)), ("Hamming", radar.compression_taper("hamming", N)),
                 ("Hann", radar.compression_taper("hann", N)),
                 ("Taylor 35 dB, nbar 5", radar.taylor_weights(N, 35.0, 5)),
                 ("Taylor 40 dB, nbar 5", radar.taylor_weights(N, 40.0, 5))):
    _, wd, ps = radar.compressed_pulse_metrics(radar.pulse_compress(s, s, wv), FS)
    ls = radar.window_snr_loss_db(wv)
    menu[name] = (wd * B, ps, ls)
    print(f"  {name:20s} {wd * B:.3f}/B      {ps:7.2f} dB      {ls:.2f} dB")
CHECK_CLOSE(menu["Hann"][2], 10 * math.log10(1.5), 1e-4, "Hann loss 10 log10 1.5")
CHECK_CLOSE(menu["Hann"][1], -31.47, 0.02, "Hann PSL -31.47 dB")
CHECK_CLOSE(menu["Taylor 35 dB, nbar 5"][1], -35.0, 0.1, "Taylor 35 dB design level")
CHECK_CLOSE(menu["Taylor 40 dB, nbar 5"][1], -40.0, 0.25, "Taylor 40 dB design level")
CHECK(menu["Taylor 35 dB, nbar 5"][2] < menu["Hamming"][2] < menu["Hann"][2], "loss ordering")

# ---------------------------------------------------------------------------
example("6.18", "Tapers at small BT")
print("  BT     uniform: width   sidelobe     Hamming: width   sidelobe")
small = {}
for bt in (20, 50, 100, 200, 1000):
    _, sc = radar.lfm_chirp(B, bt / B, FS)
    _, w0, p0 = radar.compressed_pulse_metrics(radar.pulse_compress(sc, sc), FS)
    _, w1, p1 = radar.compressed_pulse_metrics(radar.pulse_compress(sc, sc, "hamming"), FS)
    small[bt] = (p0, p1)
    print(f"  {bt:5d}  {w0 * B:.4f}/B   {p0:7.2f} dB          {w1 * B:.4f}/B   {p1:7.2f} dB")
    if bt == 1000:
        CHECK_CLOSE(p1, psl_h, 1e-9, "BT = 1000 row = Example 6.14")
    tau_b = np.linspace(1e-7 / B, 0.9999 * bt / B, 400001)
    tb = bt / B
    exb = exact_cut(tau_b, tb, B / tb)
    fn = (tb - math.sqrt(tb * tb - 4 / (B / tb))) / 2
    CHECK_CLOSE(p0, 20 * math.log10(exb[tau_b > fn].max()), 0.02, "uniform PSL vs exact finite-BT cut")
CHECK(small[20][1] > small[50][1] > small[100][1] > small[200][1] > small[1000][1],
      "Hamming sidelobes deepen with BT")
CHECK(small[20][1] > -30.0 and small[1000][1] < -42.0, "BT = 20 misses the Hamming design by > 12 dB")

# ---------------------------------------------------------------------------
example("6.19", "A nonlinear-FM pulse")
tn, sn = nlfm_pulse(B, T, FS)
fin = radar.instantaneous_frequency(sn, FS)
rate_c = (fin[N // 2] - fin[N // 2 - 1]) * FS
rate_e = (fin[1] - fin[0]) * FS
yn = radar.pulse_compress(sn, sn)
_, wn, pn = radar.compressed_pulse_metrics(yn, FS)
print(f"Hamming-shaped spectrum by the sweep rate: rate at the centre {rate_c:.3g} Hz/s, "
      f"at the edges {rate_e:.3g} Hz/s (ratio {rate_e / rate_c:.1f})")
print(f"matched filter, no taper: 3-dB width {wn * B:.4f}/B, peak sidelobe {pn:.2f} dB, SNR loss 0 dB")
print("  Doppler    LFM: peak     sidelobe       NLFM: peak    sidelobe")
nl = {}
for fd in (0.0, 5e3, 10e3, 50e3):
    rows_ = []
    for x, y0_ in ((s, y), (sn, yn)):
        yd = radar.pulse_compress(x * np.exp(2j * np.pi * fd * t), x)
        _, _, ps = radar.compressed_pulse_metrics(yd, FS)
        rows_.append((20 * math.log10(np.abs(yd).max() / np.abs(y0_).max()), ps))
    nl[fd] = rows_
    print(f"  {fd / 1e3:4.0f} kHz   {rows_[0][0]:+7.3f} dB   {rows_[0][1]:7.2f} dB      "
          f"{rows_[1][0]:+7.3f} dB   {rows_[1][1]:7.2f} dB")
CHECK_CLOSE(rate_c, K * 0.54, 2e-3, "centre sweep rate = k x 0.54 (mean weight / W(0))")
CHECK_CLOSE(rate_e / rate_c, 1 / 0.08, 0.01, "edge rate / centre rate = 1/0.08")
CHECK_CLOSE(wn * B, ham_w, 0.01, "NLFM width close to the Hamming 1.303/B")
CHECK(pn < -40.0, "NLFM sidelobes below -40 dB with no taper")
CHECK(nl[5e3][1][1] > -25.0 and nl[50e3][0][1] < -13.0, "NLFM sidelobes rise with Doppler, LFM's do not")

# ---------------------------------------------------------------------------
example("6.20", "A 50 kHz Doppler shift")
fd = 50e3
lam_x = float(radar.wavelength(10e9))
yd = radar.pulse_compress(s * np.exp(2j * np.pi * fd * t), s)
t_peak, wd_, pd_ = radar.compressed_pulse_metrics(yd, FS)
shift = t_peak - ZERO / FS
drop = 20 * math.log10(np.abs(yd).max() / np.abs(y).max())
print(f"f_D = 50 kHz is a closing speed of f_D lambda/2 = {fd * lam_x / 2:.1f} m/s at 10 GHz")
print(f"  peak moves {shift * 1e6:+.4f} us ({C * shift / 2:+.2f} m); -f_D/k = {-fd / K * 1e6:+.4f} us")
print(f"  peak height {drop:+.3f} dB; 20 log10(1 - f_D/B) = {20 * math.log10(1 - fd / B):+.3f} dB")
print(f"  3-dB width {wd_ * B:.4f}/B (0.8859/(1 - f_D/B) = {sinc_w / (1 - fd / B):.4f}/B), sidelobe {pd_:.2f} dB")
CHECK_CLOSE(shift * 1e6, -fd / K * 1e6, 1e-4, "shift = -f_D/k")
CHECK_CLOSE(drop, 20 * math.log10(1 - fd / B), 2e-3, "height 1 - f_D/B")
CHECK_CLOSE(wd_ * B, sinc_w / (1 - fd / B), 3e-3, "width grows as 1/(1 - f_D/B)")
CHECK_CLOSE(fd * lam_x / 2, 749.48, 1e-4, "v = f_D lambda / 2")

# ---------------------------------------------------------------------------
example("6.21", "Doppler tolerance")
print("  f_D        f_D T   chirp: peak   at        unmodulated: best peak   1/(pi f_D T)")
for fd in (5e3, 10e3, 50e3, 500e3, 2e6):
    yd = radar.pulse_compress(s * np.exp(2j * np.pi * fd * t), s)
    pt_, _, _ = radar.compressed_pulse_metrics(yd, FS)
    yrd = radar.pulse_compress(rect * np.exp(2j * np.pi * fd * t), rect)
    h_c = 20 * math.log10(np.abs(yd).max() / N)
    h_r = 20 * math.log10(np.abs(yrd).max() / N)
    bound = 20 * math.log10(1 / (math.pi * fd * T)) if fd * T >= 0.5 else float("nan")
    bound_s = f"{bound:+7.2f} dB" if fd * T >= 0.5 else "   --"
    print(f"  {fd / 1e3:6.0f} kHz {fd * T:6.1f}  {h_c:+7.3f} dB  {(pt_ - ZERO / FS) * 1e6:+8.3f} us"
          f"   {h_r:+7.2f} dB               {bound_s}")
    CHECK_CLOSE(h_c, 20 * math.log10(1 - fd / B), 3e-3, "chirp ridge height 1 - f_D/B")
    if fd * T >= 0.5:
        CHECK_CLOSE(h_r, bound, 0.05, "unmodulated best response 1/(pi f_D T)")
    else:
        CHECK_CLOSE(h_r, 20 * math.log10(abs(np.sinc(fd * T))), 0.05, "unmodulated at zero lag: sinc(f_D T)")

# ---------------------------------------------------------------------------
example("6.22", "Correcting the range from the measured Doppler")
b2, t2_, fs2 = 1e6, 100e-6, 4e6
k2 = b2 / t2_
v = 250.0
lam_s = float(radar.wavelength(3e9))
fd2 = float(radar.doppler_shift(v, 3e9))
true_r = 60e3
tau0 = float(radar.delay_from_range(true_r))
pad2 = 1000
tt2 = (np.arange(400 + 2 * pad2) - pad2 - (400 - 1) / 2) / fs2      # receive window, t = 0 at the pulse centre
rx2 = delayed_chirp(tt2, 3e-6, b2, t2_, fd2)
_, ref2 = radar.lfm_chirp(b2, t2_, fs2)
y2 = radar.pulse_compress(rx2, ref2)
p2, _, _ = radar.compressed_pulse_metrics(y2, fs2)
meas = p2 - (len(ref2) - 1 + pad2) / fs2 - 3e-6        # lag of the peak relative to the true delay
r_meas = true_r + C * meas / 2
r_corr = r_meas + C * fd2 / (2 * k2)
bias = 3 / (math.pi ** 2 * b2 ** 2 * t2_)             # tilt of the ridge's (T - |tau|) factor
print(f"S-band 3 GHz, B = 1 MHz in 100 us (k = {k2:.0e} Hz/s, BT = {b2 * t2_:.0f}), aircraft closing at {v:.0f} m/s")
print(f"  f_D = 2v/lambda = {fd2:.1f} Hz; predicted shift -f_D/k = {-fd2 / k2 * 1e6:.4f} us = "
      f"{-C * fd2 / (2 * k2):.2f} m (resolution c/(2B) = {C / (2 * b2):.1f} m)")
print(f"  simulated shift {meas * 1e6:.4f} us; -f_D/k + 3/(pi^2 B^2 T) = {(-fd2 / k2 + bias) * 1e6:.4f} us")
print(f"  true range {true_r:.2f} m; measured {r_meas:.2f} m; corrected by +c f_D/(2k): {r_corr:.2f} m "
      f"(residual {r_corr - true_r:+.2f} m)")
CHECK_CLOSE(fd2, 2 * v * 3e9 / 299792458.0, 1e-9, "f_D = 2 v f / c")
CHECK_CLOSE(meas, -fd2 / k2 + bias, 3e-10, "simulated shift = -f_D/k plus the ridge-tilt bias")
CHECK_CLOSE(r_corr - true_r, C * bias / 2, 0.03, "residual after correction = c x bias / 2")

# ---------------------------------------------------------------------------
example("6.23", "Up and down chirps")
tau_true, fd3 = 3.0e-6, 50e3
tt3 = (np.arange(N + 2 * pad) - pad - (N - 1) / 2) / FS
up_rx = delayed_chirp(tt3, tau_true, B, T, fd3)
dn_rx = delayed_chirp(tt3, tau_true, B, T, fd3, down=True)
s_dn = np.conj(s)
pu, _, _ = radar.compressed_pulse_metrics(radar.pulse_compress(up_rx, s), FS)
pdn, _, _ = radar.compressed_pulse_metrics(radar.pulse_compress(dn_rx, s_dn), FS)
t_up = pu - (ZERO + pad) / FS
t_dn = pdn - (ZERO + pad) / FS
tau_est = (t_up + t_dn) / 2
fd_est = K * (t_dn - t_up) / 2
print(f"echo at delay {tau_true * 1e6:.3f} us ({C * tau_true / 2:.2f} m) with f_D = {fd3 / 1e3:.0f} kHz")
print(f"  up-chirp peak   {t_up * 1e6:.4f} us (tau - f_D/k = {(tau_true - fd3 / K) * 1e6:.4f})")
print(f"  down-chirp peak {t_dn * 1e6:.4f} us (tau + f_D/k = {(tau_true + fd3 / K) * 1e6:.4f})")
print(f"  mean {tau_est * 1e6:.4f} us -> range {C * tau_est / 2:.2f} m; k x half-difference = "
      f"{fd_est / 1e3:.2f} kHz")
CHECK_CLOSE(t_up, tau_true - fd3 / K, 1e-9, "up-chirp peak at tau - f_D/k")
CHECK_CLOSE(t_dn, tau_true + fd3 / K, 1e-9, "down-chirp peak at tau + f_D/k")
CHECK_CLOSE(tau_est, tau_true, 1e-10, "mean recovers the delay")
CHECK_CLOSE(fd_est, fd3, 1e-3, "half-difference recovers the Doppler")

# ---------------------------------------------------------------------------
example("6.24", "Stretch processing of two echoes")
adc = 250e3
delays = np.array([200e-9, 600e-9])
tb_, beat = radar.stretch_beat_signal(delays, [1.0, 0.5], B, T, adc)
ranges, prof = radar.stretch_range_profile(beat, adc, K)
peaks = sorted(ranges[np.argsort(prof)[-2:]])
print(f"echoes at 200 and 600 ns: beats -k tau = {-K * delays[0] / 1e3:.0f} and {-K * delays[1] / 1e3:.0f} kHz; "
      f"ADC {adc / 1e3:.0f} kHz, {len(beat)} samples")
print(f"  range peaks {peaks[0]:.3f} m and {peaks[1]:.3f} m; c tau/2 = {C * delays[0] / 2:.3f} and "
      f"{C * delays[1] / 2:.3f} m")
print(f"  bin spacing {ranges[1] - ranges[0]:.3f} m = c/(2kT) = c/(2B) = {C / (2 * B):.3f} m; "
      f"peak heights {np.sort(prof)[-1]:.1f} and {np.sort(prof)[-2]:.1f}")
for got, want in zip(peaks, C * delays / 2):
    CHECK_CLOSE(got, want, 1e-9, "stretch peak at c tau / 2")
CHECK_CLOSE(ranges[1] - ranges[0], C / (2 * B), 1e-9, "bin spacing = c/(2B)")
CHECK(abs(np.sort(prof)[-1] - 25.0) < 0.01 and abs(np.sort(prof)[-2] - 12.5) < 0.01,
      "peak heights = amplitude x samples (25 and 12.5)")

# ---------------------------------------------------------------------------
example("6.25", "A 1 GHz sweep through a 12.5 MHz ADC")
b4, t4 = 1e9, 100e-6
k4 = b4 / t4
half_w = 75.0                                   # window R_c - 75 m ... R_c + 75 m, reference timed to R_c
b_if = k4 * 2 * (2 * half_w) / C
adc4 = 12.5e6
_, beat4 = radar.stretch_beat_signal([2 * half_w / C], [1.0], b4, t4, adc4)
f4 = radar.instantaneous_frequency(beat4[beat4 != 0], adc4).mean()
bin_r = C / (2 * b4)
r_a, r_b = 200 * bin_r, 202 * bin_r
_, beat5 = radar.stretch_beat_signal(2 * np.array([r_a, r_b]) / C, [1.0, 1.0], b4, t4, adc4)
rg5, pr5 = radar.stretch_range_profile(beat5, adc4, k4)
pk5 = sorted(rg5[np.argsort(pr5)[-2:]])
i_mid = np.argmin(np.abs(rg5 - (r_a + r_b) / 2))
print(f"B = 1 GHz in 100 us (k = {k4:.0e} Hz/s), 150 m window, reference timed to its centre R_c")
print(f"  beats span +-k 2 (75 m)/c = +-{b_if / 2e6:.4f} MHz, a band of {b_if / 1e6:.4f} MHz; "
      f"ADC {adc4 / 1e6:.1f} MHz complex, {len(beat4)} samples")
print(f"  echo at R_c + 75 m: measured beat {f4 / 1e6:+.4f} MHz")
print(f"  bins c/(2B) = {bin_r * 100:.2f} cm; echoes at R_c + {r_a:.3f} and R_c + {r_b:.3f} m -> peaks at "
      f"{pk5[0]:.3f} and {pk5[1]:.3f} m; bin midway {20 * math.log10(pr5[i_mid] / pr5.max()):.0f} dB")
CHECK_CLOSE(f4, -k4 * 2 * half_w / C, 1e-6, "beat at the window edge = -k 2 (75 m)/c")
CHECK_CLOSE(b_if, 10.006922e6, 1e-6, "beat band 10.007 MHz")
CHECK_CLOSE(pk5[0], r_a, 1e-9, "first echo on its bin")
CHECK_CLOSE(pk5[1], r_b, 1e-9, "second echo on its bin")
CHECK(pr5[i_mid] / pr5.max() < 1e-2, "midway bin 40 dB down: the echoes are resolved")

# ---------------------------------------------------------------------------
example("6.26", "Residual video phase and the shortened tone")
print("  delay     RVP = pi k tau^2   (mod 2 pi)   measured phase   tone length T - tau   3-dB width")
adc6 = 5e6
wid = {}
for tau in (0.6e-6, 15e-6):
    tb6, beat6 = radar.stretch_beat_signal([tau], [1.0], B, T, adc6)
    rvp = math.pi * K * tau ** 2
    rvp_w = (rvp + math.pi) % (2 * math.pi) - math.pi
    meas_ph = float(np.angle(np.sum(beat6 * np.exp(2j * np.pi * K * tau * tb6))))
    rg6, pr6 = radar.stretch_range_profile(beat6, adc6, K, n_fft=1 << 16)
    i6 = int(np.argmax(pr6))
    hm = pr6[i6] / math.sqrt(2)
    j = i6
    while pr6[j] >= hm:
        j -= 1
    lft = rg6[j] + (hm - pr6[j]) / (pr6[j + 1] - pr6[j]) * (rg6[j + 1] - rg6[j])
    j = i6
    while pr6[j] >= hm:
        j += 1
    rgt = rg6[j] - (hm - pr6[j]) / (pr6[j - 1] - pr6[j]) * (rg6[j] - rg6[j - 1])
    wid[tau] = rgt - lft
    print(f"  {tau * 1e6:4.1f} us   {rvp:8.4f} rad       {rvp_w:+.4f}      {meas_ph:+.4f} rad      "
          f"{(T - tau) * 1e6:5.1f} us              {wid[tau]:.2f} m")
    CHECK_CLOSE(meas_ph, rvp_w, 1e-6, "phase of the dechirped tone = pi k tau^2")
    CHECK_CLOSE(wid[tau], sinc_w * C / (2 * K * (T - tau)), 0.01, "width = 0.886 c / (2 k (T - tau))")
print(f"  width ratio {wid[15e-6] / wid[0.6e-6]:.3f}; (T - 0.6 us)/(T - 15 us) = {(T - 0.6e-6) / (T - 15e-6):.3f}")
CHECK_CLOSE(wid[15e-6] / wid[0.6e-6], (T - 0.6e-6) / (T - 15e-6), 5e-3, "resolution degrades as T/(T - tau)")

# ---------------------------------------------------------------------------
print("\n--- Exercise answers")
# 6.1: THEORY exercise 1
_, s1 = radar.lfm_chirp(50e6, 100e-6, 100e6)
_, w1, _ = radar.compressed_pulse_metrics(radar.pulse_compress(s1, s1), 100e6)
print(f"  ex 6.1: BT = {50e6 * 100e-6:.0f}, c/(2B) = {C / 1e8:.3f} m, c T/2 = {C * 100e-6 / 2 / 1e3:.2f} km, "
      f"width {w1 * 50e6:.4f}/B")
CHECK_CLOSE(w1 * 50e6, sinc_w, 2e-3, "ex 6.1 width")
CHECK_CLOSE(C / 1e8, 2.99792458, 1e-9, "ex 6.1 resolution")
CHECK_CLOSE(C * 100e-6 / 2, 14989.6229, 1e-9, "ex 6.1 uncompressed")
# 6.2: automotive resolution
print(f"  ex 6.2: B for 7.5 cm: {C / (2 * 0.075) / 1e9:.4f} GHz; 4 GHz gives {C / 8e9 * 100:.2f} cm")
CHECK_CLOSE(C / (2 * 0.075), 1.99861639e9, 1e-8, "ex 6.2 bandwidth")
# 6.4: phase step per sample
print(f"  ex 6.4: edge phase step pi B/fs: fs = 4B {math.pi / 4:.4f} rad, fs = B {math.pi:.4f} rad")
# 6.6: energy outside the band at BT = 20
print(f"  ex 6.6: energy outside |f| < B/2 at BT = 20: {(1 - ripple[20][2]) * 100:.1f} %")
CHECK_CLOSE((1 - ripple[20][2]) * 100, 5.3, 0.06, "ex 6.6")
# 6.8: straddle loss at fs = 4B and fs = B
st4 = 20 * math.log10(np.sinc(1 / 8))
st1 = 20 * math.log10(np.sinc(1 / 2))
print(f"  ex 6.8: worst straddle loss 20 log10 sinc(1/8) = {st4:.3f} dB at fs = 4B; sinc(1/2): {st1:.2f} dB")
yfine = np.abs(fft_interp(y, 16))[ZERO * 16 - 400:ZERO * 16 + 401]
CHECK_CLOSE(radar.straddle_loss_db(yfine, 16)[0], st4, 0.01, "ex 6.8 straddle at 1/(4B) on the compressed pulse")
CHECK_CLOSE(radar.straddle_loss_db(yfine, 64)[0], st1, 0.01, "ex 6.8 straddle at 1/B on the compressed pulse")
CHECK_CLOSE(st1, -3.9224, 1e-4, "ex 6.8 sinc(1/2)")
# 6.9: 1 kW 10 us vs 10 kW 1 us
print(f"  ex 6.9: both 10 mJ; resolutions c tau/2 = {C * 10e-6 / 2:.1f} m and {C * 1e-6 / 2:.1f} m; "
      f"chirp B = 1 MHz on the long pulse: {C / 2e6:.1f} m")
# 6.10: SNR per sample -25 dB, BT = 2000
print(f"  ex 6.10: -25 dB + 10 log10 2000 = {-25 + 10 * math.log10(2000):+.2f} dB")
CHECK_CLOSE(-25 + 10 * math.log10(2000), 8.0103, 1e-4, "ex 6.10")
# 6.11: first sidelobe position at B = 10 MHz
print(f"  ex 6.11: first sidelobe at {x_sl:.4f}/B = {x_sl / B * 1e9:.1f} ns = {C * x_sl / (2 * B):.1f} m")
CHECK_CLOSE(C * x_sl / (2 * B), 21.44, 1e-3, "ex 6.11")
# 6.13: THEORY exercise 4
loss_hann = radar.window_snr_loss_db(radar.compression_taper("hann", 4000))
print(f"  ex 6.13: SNR loss Hann {loss_hann:.2f} dB, Hamming {loss_h:.2f} dB")
CHECK_CLOSE(loss_hann, 10 * math.log10(1.5), 1e-4, "ex 6.13 Hann")
# 6.14: a + b cos taper loss 1 + b^2/(2a^2)
for a_, b_ in ((0.54, 0.46), (0.5, 0.5)):
    xg = (np.arange(200000) + 0.5) / 200000 - 0.5
    wg = a_ + b_ * np.cos(2 * np.pi * xg)
    num = np.mean(wg ** 2) / np.mean(wg) ** 2
    CHECK_CLOSE(num, 1 + b_ ** 2 / (2 * a_ ** 2), 1e-9, "ex 6.14 a + b cos loss")
print(f"  ex 6.14: 1 + b^2/(2a^2): Hamming {1 + 0.46 ** 2 / (2 * 0.54 ** 2):.4f}, Hann {1 + 0.25 / 0.5:.4f}")
# 6.15: range cost of the taper loss
r_h = 10 ** (-loss_h / 40)
r_t = 10 ** (-menu["Taylor 35 dB, nbar 5"][2] / 40)
print(f"  ex 6.15: range factor 10^(-L/40): Hamming {r_h:.4f} ({(1 - r_h) * 100:.1f} % shorter), "
      f"Taylor 35 dB {r_t:.4f} ({(1 - r_t) * 100:.1f} % shorter)")
CHECK_CLOSE(r_h, 0.92556, 1e-4, "ex 6.15 Hamming")
CHECK_CLOSE(r_t, 0.94810, 2e-4, "ex 6.15 Taylor")
# 6.17: NLFM rate ratio 12.5
print(f"  ex 6.17: edge/centre sweep-rate ratio W(0)/W(B/2) = 1/0.08 = {1 / 0.08:.1f}")
# 6.18: THEORY exercise 2
fd_e = float(radar.doppler_shift(600.0, 10e9))
t2e, s2e = radar.lfm_chirp(10e6, 20e-6, 40e6)
y2e = radar.pulse_compress(s2e * np.exp(2j * np.pi * fd_e * t2e), s2e)
tp2e, _, _ = radar.compressed_pulse_metrics(y2e, 40e6)
dt2e = (len(s2e) - 1) / 40e6 - tp2e
print(f"  ex 6.18: f_D = {fd_e / 1e3:.2f} kHz, f_D/k = {fd_e / 5e11 * 1e9:.2f} ns = {C * fd_e / 5e11 / 2:.2f} m; "
      f"simulated {dt2e * 1e9:.2f} ns = {C * dt2e / 2:.2f} m")
CHECK_CLOSE(fd_e, 2 * 600 * 10e9 / 299792458.0, 1e-9, "ex 6.18 Doppler")
CHECK_CLOSE(dt2e * 1e9, fd_e / 5e11 * 1e9, 0.5, "ex 6.18 simulated shift")
CHECK_CLOSE(dt2e * 1e9, 79.92, 0.01, "ex 6.18 simulated 79.92 ns")
# 6.19: speed for 50 kHz at 77 GHz
lam77 = float(radar.wavelength(77e9))
print(f"  ex 6.19: at 77 GHz, 50 kHz is {50e3 * lam77 / 2:.3f} m/s = {50e3 * lam77 / 2 * 3.6:.1f} km/h")
CHECK_CLOSE(50e3 * lam77 / 2, 97.3352, 1e-5, "ex 6.19")
# 6.22: THEORY exercise 3
b_if3 = 5e11 * 2 * 300 / C
_, beat3 = radar.stretch_beat_signal([2 * 300 / C], [1.0], 10e6, 20e-6, 4e6)
f3 = radar.instantaneous_frequency(beat3[beat3 != 0], 4e6).mean()
print(f"  ex 6.22: beat from 300 m: {abs(f3) / 1e6:.4f} MHz (k 2R/c = {b_if3 / 1e6:.4f} MHz)")
CHECK_CLOSE(abs(f3), b_if3, 1e-6, "ex 6.22")
# 6.23: RVP at the 75 m edge of Example 6.25 (reference at the window centre)
tau_e = 2 * 75 / C
rvp_e = math.pi * 1e13 * tau_e ** 2
print(f"  ex 6.23: RVP at R_c + 75 m with k = 1e13: {rvp_e:.4f} rad = {math.degrees(rvp_e):.1f} deg; "
      f"at 7.5 m: {math.degrees(math.pi * 1e13 * (2 * 7.5 / C) ** 2):.2f} deg")
CHECK_CLOSE(rvp_e, math.pi * 1e13 * (150 / 299792458.0) ** 2, 1e-12, "ex 6.23 RVP")
CHECK_CLOSE(math.degrees(rvp_e), 450.6, 1e-3, "ex 6.23 RVP 450.6 deg")

# checks of statements made in the text (not printed)
CHECK_CLOSE(10 * math.log10(0.54 ** 2 + 0.46 ** 2 / 2), -4.008, 1e-3, "ex 6.12 transmit Hamming energy -4.0 dB")
xg = (np.arange(200000) + 0.5) / 200000 - 0.5
CHECK_CLOSE(np.mean((0.54 + 0.46 * np.cos(2 * np.pi * xg)) ** 2), 0.3974, 1e-4, "ex 6.12 mean w^2")
CHECK_CLOSE(menu["Taylor 35 dB, nbar 5"][0] / menu["uniform"][0], 1.34, 0.005, "Taylor 35 mainlobe 34 % wider")
CHECK_CLOSE(3 / (math.pi ** 2 * B ** 2 * T), 30.4e-12, 0.01e-12, "ridge-tilt bias 30 ps for the worked example")
CHECK_CLOSE(3 / (math.pi ** 2 * 1e12 * 100e-6) * 1e9, 3.04, 0.01, "ridge-tilt bias 3.0 ns at 1 MHz, 100 us")
CHECK_CLOSE(3 / (math.pi ** 2 * 1e14 * 20e-6) * 1e9, 0.152, 0.001, "ex 6.18 ridge-tilt 0.15 ns")
CHECK_CLOSE(K * 3 / (math.pi ** 2 * B ** 2 * T), 3.04, 0.01, "Doppler bias k delta = 3 Hz")
CHECK_CLOSE(50e3 / 2e13 * C / 2, 0.3747, 1e-4, "ex 6.19 coupling 0.37 m")
CHECK_CLOSE(2 * np.sinc(0.5) ** 2, 0.81, 0.001, "incoherent Rayleigh dip 19 %")
CHECK_CLOSE(abs(np.sinc(x_sl)), 0.2172, 1e-4, "first sidelobe height 0.2172")
CHECK_CLOSE(20 * math.log10(1 / (math.pi * 10.5)), -30.37, 0.01, "sinc envelope at 10.5 cells")
CHECK_CLOSE(10 ** (-1.344 / 40), 0.9255, 1e-4, "7 % range loss")
CHECK_CLOSE(1 - 4 / 4.9875, 0.198, 1e-3, "19.8 % aliased")
CHECK_CLOSE(math.sqrt(500), 22.36, 0.01, "Fresnel argument at BT = 1000")
CHECK_CLOSE(math.sqrt(10), 3.16, 0.01, "Fresnel argument at BT = 20")

sys.exit(book_finish(6))
