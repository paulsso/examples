"""ch07.py - worked examples of Chapter 7, "The Ambiguity Function".

Every number quoted in book/07-ambiguity-function.md is printed here and
checked against an independent value: a closed form (the rectangular pulse,
the chirp, the Gaussian pulse, the Dirichlet kernel of a sampled pulse), a
direct sum over the definition, a second method (the frequency-domain form
of the ambiguity function, the delay marginal from the envelope), a
quadrature of the closed form, or a hand count. Units: SI (s, Hz, m),
energies in J at a 1 ohm reference, ratios in dB as 20 log10 of |chi|.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import radar

from scipy import integrate, special

C = radar.C_LIGHT


# ---------------------------------------------------------------------------
# Helpers the module does not have
# ---------------------------------------------------------------------------
def sig(x, n=8):
    """x rounded to n significant digits (what the chapter quotes)."""
    return float(f"{x:.{n}g}")


def rect_af(tau, f, dur):
    """|chi(tau, f)| of a unit-amplitude rectangular pulse of length dur:
    (T - |tau|)|sinc(f (T - |tau|))| for |tau| < T (the chapter's closed form)."""
    tau = np.abs(np.asarray(tau, dtype=float))[:, None]
    f = np.asarray(f, dtype=float)[None, :]
    return np.where(tau < dur, (dur - tau) * np.abs(np.sinc(f * (dur - tau))), 0.0)


def af_direct(s, fs, n_doppler):
    """chi on the module's grid by the definition: a plain double sum over
    samples for every lag and every Doppler frequency (no FFT)."""
    s = np.asarray(s, dtype=complex)
    n = len(s)
    dop = (np.arange(n_doppler) - n_doppler // 2) * fs / n_doppler
    out = np.zeros((2 * n - 1, n_doppler), dtype=complex)
    for row, m in enumerate(range(-(n - 1), n)):
        for j, f in enumerate(dop):
            acc = 0j
            for k in range(n):
                if 0 <= k - m < n:
                    acc += s[k] * np.conj(s[k - m]) * np.exp(2j * np.pi * f * k / fs)
            out[row, j] = acc / fs
    return out


def af_freq_domain(s, fs, n_fft):
    """chi on the module's grid (n_doppler = n_fft) by the frequency-domain
    form chi(tau, f) = int S(nu - f) S*(nu) e^{i 2 pi nu tau} dnu: shift the
    zero-padded spectrum by j bins (multiplying s by e^{i 2 pi j n / n_fft}),
    multiply by S*, inverse FFT. A second, independent route to the surface."""
    s = np.asarray(s, dtype=complex)
    n = len(s)
    spec = np.fft.fft(s, n_fft)
    js = np.arange(n_fft) - n_fft // 2
    out = np.zeros((2 * n - 1, n_fft), dtype=complex)
    for col, j in enumerate(js):
        shifted = np.roll(spec, j)                    # S(nu - f), f = j fs/n_fft
        corr = np.fft.ifft(shifted * np.conj(spec))   # sum_n s[n]e^{..} s*[n - m]
        lags = np.concatenate([corr[n_fft - (n - 1):], corr[:n]])
        out[:, col] = lags / fs
    return out


def dirichlet(f, n, fs):
    """|sin(pi f n/fs)/(n sin(pi f/fs))|: the zero-delay cut, re E, of an
    n-sample rectangular pulse (the sampled pulse's Doppler kernel)."""
    x = math.pi * f / fs
    return 1.0 if abs(math.sin(x)) < 1e-300 else abs(math.sin(n * x) / (n * math.sin(x)))


def sinc2_integral(x):
    """int_0^x sinc^2(u) du = (Si(2 pi x) - sin^2(pi x)/(pi x)) / pi."""
    if x == 0:
        return 0.0
    return (special.sici(2 * math.pi * x)[0] - math.sin(math.pi * x) ** 2 / (math.pi * x)) / math.pi


def rect_cell_fraction(dur, tau_max, f_max, k=0.0):
    """Share of the volume of the (k-sheared) rectangular pulse's |chi|^2
    inside |tau| <= tau_max, |f| <= f_max, by quadrature of the closed form."""
    def inner(tau):
        a = dur - abs(tau)
        if a <= 0:
            return 0.0
        lo, hi = (-f_max + k * tau) * a, (f_max + k * tau) * a      # (f + k tau) a over the band
        g = lambda x: math.copysign(sinc2_integral(abs(x)), x)
        return a * (g(hi) - g(lo))                                # a^2 * (1/a) int sinc^2
    val, _ = integrate.quad(inner, -tau_max, tau_max, limit=400, points=[0.0])
    return val / dur ** 2


def trapz_weights(mask_axis):
    """1 inside a closed interval of grid points, 1/2 at its two ends (only
    where the interval ends inside the grid; a full axis keeps weight 1)."""
    w = mask_axis.astype(float)
    idx = np.flatnonzero(mask_axis)
    if idx[0] > 0:
        w[idx[0]] = 0.5
    if idx[-1] < len(w) - 1:
        w[idx[-1]] = 0.5
    return w


def cell_share(d, f, chi, e, tau_max, f_max):
    """Share of the grid volume sum |chi|^2 dtau df / E^2 in the closed cell
    |tau| <= tau_max, |f| <= f_max (trapezoid weights at the cell edges)."""
    wt = trapz_weights(np.abs(d) <= tau_max * (1 + 1e-9))
    wf = trapz_weights(np.abs(f) <= f_max * (1 + 1e-9))
    a2 = np.abs(chi) ** 2
    return float(wt @ a2 @ wf * (d[1] - d[0]) * (f[1] - f[0]) / e ** 2)


def level_width(y, x, level):
    """Length of the interval around the maximum where y >= level, with the
    two crossings found by linear interpolation (y unimodal on the grid x)."""
    i = int(np.argmax(y))
    if y[i] < level:
        return 0.0
    lo = i
    while lo > 0 and y[lo - 1] >= level:
        lo -= 1
    hi = i
    while hi < len(y) - 1 and y[hi + 1] >= level:
        hi += 1
    dx = x[1] - x[0]
    left = x[lo] - (dx * (y[lo] - level) / (y[lo] - y[lo - 1]) if lo > 0 else 0.0)
    right = x[hi] + (dx * (y[hi] - level) / (y[hi] - y[hi + 1]) if hi < len(y) - 1 else 0.0)
    return right - left


def peak_parabola(y, x):
    """Location of the maximum of |y| on the grid x, refined by a parabola."""
    a = np.abs(y)
    i = int(np.argmax(a))
    p, q, r = a[i - 1], a[i], a[i + 1]
    off = 0.5 * (p - r) / (p - 2 * q + r)
    return x[i] + off * (x[1] - x[0]), q - 0.25 * (p - r) * off


def acf(code):
    """Aperiodic autocorrelation r_m = sum_n c_n c*_{n+m}, m = 0 ... N-1, by a loop."""
    c = np.asarray(code)
    n = len(c)
    return np.array([sum(c[i] * np.conj(c[i + m]) for i in range(n - m)) for m in range(n)])


# ===========================================================================
# 7.1  Definition and general properties
# ===========================================================================
example("7.1", "How much Doppler a pulse sees")
radars = [("airport approach, 1 us pulse", 2.8e9, 100.0, 1e-6),
          ("S-band surveillance, 13 us code", 3.0e9, 300.0, 13e-6),
          ("77 GHz automotive, 50 us chirp", 77e9, 30.0, 50e-6),
          ("X-band fire control, 100 us chirp", 10e9, 680.0, 100e-6)]
print(f"{'radar':34s} {'f0':>8s} {'v (m/s)':>8s} {'f_D (Hz)':>10s} {'T (us)':>7s} {'f_D T':>8s}")
for name, f0, v, dur in radars:
    fd = float(radar.doppler_shift(v, f0))
    print(f"{name:34s} {f0 / 1e9:6.1f} GHz {v:8.0f} {fd:10.1f} {dur * 1e6:7.0f} {fd * dur:8.4f}")
    CHECK_CLOSE(fd, 2 * v * f0 / C, 1e-12, f"{name}: f_D = 2 v f0 / c")
CHECK_CLOSE(radar.doppler_shift(100.0, 2.8e9) * 1e-6, 0.0018679, 1e-6, "airport: f_D T")
CHECK_CLOSE(radar.doppler_shift(30.0, 77e9) * 50e-6, 0.77052, 1e-4, "automotive: f_D T")

example("7.2", "The module against the definition")
rng = np.random.default_rng(7)
s_small = (0.5 + rng.random(6)) * np.exp(2j * np.pi * rng.random(6))
fs_small = 1e6
d_s, f_s, chi_s = radar.ambiguity_function(s_small, fs_small, 8)
direct = af_direct(s_small, fs_small, 8)
e_s = radar.energy(s_small, 1 / fs_small)
diff = np.max(np.abs(chi_s - direct)) / e_s
print(f"6 random complex samples at fs = 1 MHz, 8 Doppler bins: grid of {len(d_s)} lags x {len(f_s)} Dopplers")
print(f"  lags {d_s[0] * 1e6:+.0f} ... {d_s[-1] * 1e6:+.0f} us, Dopplers {f_s[0] / 1e3:+.0f} ... {f_s[-1] / 1e3:+.0f} kHz "
      f"in steps of {(f_s[1] - f_s[0]) / 1e3:.0f} kHz")
print(f"  E = sum |s|^2 dt = {e_s * 1e6:.6f} uJ, |chi(0,0)| = {abs(chi_s[5, 4]) * 1e6:.6f} uJ")
print(f"  max |module - direct double sum| / E < 1e-12: {diff < 1e-12}")
CHECK(diff < 1e-12, "ambiguity_function equals the direct sum (%.2e)", diff)
CHECK_CLOSE(abs(chi_s[5, 4]), e_s, 1e-12, "|chi(0,0)| = E")
CHECK(len(d_s) == 11 and len(f_s) == 8 and abs(f_s[0] + 500e3) < 1e-6, "grid shape and Doppler range")

example("7.3", "The triangle is a ceiling")
fs_b, spc = 8e6, 8
barker13 = radar.phase_coded_pulse(radar.barker_code(13), spc)
rand13 = radar.phase_coded_pulse(np.exp(2j * np.pi * np.random.default_rng(3).random(13)), spc)
_, chirp32 = radar.lfm_chirp(10e6, 3.2e-6, 40e6)
cases = [("linear FM, BT = 32", chirp32, 40e6, 1024, 3.2e-6),
         ("Barker 13", barker13, fs_b, 1664, 13e-6),
         ("random-phase 13-chip code", rand13, fs_b, 1664, 13e-6)]
print("ceiling |chi(tau, f)| <= (T - |tau|) E/T for constant-envelope pulses; values re E")
for name, s, fs, nd, dur in cases:
    d, f, chi = radar.ambiguity_function(s, fs, nd)
    e = radar.energy(s, 1 / fs)
    a = np.abs(chi) / e
    ceiling = (dur - np.abs(d)) / dur
    excess = np.max(a.max(axis=1) - ceiling)
    row = int(np.argmin(np.abs(d - dur / 4)))
    best = a[row].max()
    fbest = f[int(np.argmax(a[row]))]
    print(f"  {name:26s} max over the grid of |chi| - ceiling: {excess:+.1e}; at tau = T/4: "
          f"max_f |chi|/E = {best:.4f} (ceiling 0.75) at f = {fbest / 1e6:+.4f} MHz")
    CHECK(excess < 1e-12, "%s: under the ceiling everywhere", name)
    CHECK(np.sum(a > 1 - 1e-12) == 1 and a[len(d) // 2, len(f) // 2] > 1 - 1e-12, "%s: the peak E only at the origin", name)
    if name.startswith("linear"):
        CHECK_CLOSE(best, 0.75, 1e-12, "chirp touches the ceiling at tau = T/4")
        CHECK_CLOSE(fbest, -(10e6 / 3.2e-6) * dur / 4, 1.0, "on the ridge f = -k tau")
    else:
        CHECK(best < 0.75 - 0.3, "%s stays well below the ceiling at T/4", name)

example("7.4", "The zero-delay cut sees only the envelope")
dur = 13e-6
n13 = len(barker13)
_, chirp13 = radar.lfm_chirp(1e6, dur, fs_b)
waves13 = [("plain 13 us pulse", radar.rect_pulse(dur, fs_b)), ("Barker 13", barker13),
           ("chirp, B = 1 MHz", chirp13), ("random-phase code", rand13)]
freqs = [20e3, 1 / (2 * dur), 1 / dur]
print(f"|chi(0, f)|/E for four pulses of T = 13 us (fs = 8 MHz, {n13} samples):")
print(f"  {'pulse':20s}" + "".join(f"{x / 1e3:>12.2f} kHz" for x in freqs))
values = {}
for name, s in waves13:
    e = radar.energy(s, 1 / fs_b)
    vals = [abs(radar.ambiguity_delay_cut(s, fs_b, fq)[1][n13 - 1]) / e for fq in freqs]
    values[name] = vals
    print(f"  {name:20s}" + "".join(f"{v:16.6f}" for v in vals))
print(f"  {'sinc(f T)':20s}" + "".join(f"{abs(np.sinc(fq * dur)):16.6f}" for fq in freqs))
for name, vals in values.items():
    for fq, v in zip(freqs, vals):
        CHECK_CLOSE(v, dirichlet(fq, n13, fs_b), 1e-12, f"{name}: zero-delay cut = sampled pulse's kernel")
        CHECK_CLOSE(v, abs(np.sinc(fq * dur)), 1e-4, f"{name}: zero-delay cut ~ sinc(fT)")

example("7.5", "Up- and down-chirps: same zero-Doppler cut, opposite ridges")
bw, dur2, fs2 = 10e6, 3.2e-6, 40e6
k2 = bw / dur2
up = chirp32
down = np.conj(up)
d2, f2, chi_up = radar.ambiguity_function(up, fs2, 1024)
_, _, chi_dn = radar.ambiguity_function(down, fs2, 1024)
e2 = radar.energy(up, 1 / fs2)
j0 = len(f2) // 2
nfft = 512
spec = np.fft.fft(up, nfft)
r = np.fft.ifft(np.abs(spec) ** 2) / fs2                  # inverse transform of |S|^2
n32 = len(up)
cut_spec = np.concatenate([r[nfft - (n32 - 1):], r[:n32]])
diff_ud = np.max(np.abs(np.abs(chi_up[:, j0]) - np.abs(chi_dn[:, j0]))) / e2
diff_sp = np.max(np.abs(chi_up[:, j0] - cut_spec)) / e2
row = int(np.argmin(np.abs(d2 - dur2 / 4)))
f_up = f2[int(np.argmax(np.abs(chi_up[row])))]
f_dn = f2[int(np.argmax(np.abs(chi_dn[row])))]
print(f"B = 10 MHz, T = 3.2 us: zero-Doppler cuts of the up- and down-chirp differ by < 1e-12 E: {diff_ud < 1e-12}")
print(f"  zero-Doppler cut = inverse transform of |S(nu)|^2 (FFT of length {nfft}) to < 1e-12 E: {diff_sp < 1e-12}")
print(f"  at tau = T/4 the ridge is at {f_up / 1e6:+.4f} MHz (up) and {f_dn / 1e6:+.4f} MHz (down)")
CHECK(diff_ud < 1e-12, "same zero-Doppler cut")
CHECK(diff_sp < 1e-12, "zero-Doppler cut from |S|^2")
CHECK_CLOSE(f_up, -k2 * dur2 / 4, 1.0, "up-chirp ridge at -k tau")
CHECK_CLOSE(f_dn, +k2 * dur2 / 4, 1.0, "down-chirp ridge at +k tau")

example("7.6", "The delay marginal and the volume of a random code")
rng = np.random.default_rng(11)
code31 = (0.5 + rng.random(31)) * np.exp(2j * np.pi * rng.random(31))
s31 = radar.phase_coded_pulse(code31, 4)
fs31 = 4e6
d31, f31, chi31 = radar.ambiguity_function(s31, fs31, 256)
e31 = radar.energy(s31, 1 / fs31)
dur31 = len(s31) / fs31
marg = np.sum(np.abs(chi31) ** 2, axis=1) * (f31[1] - f31[0])
p = np.abs(s31) ** 2
env = np.array([np.sum(p[max(m, 0):len(p) + min(m, 0)] * p[max(-m, 0):len(p) - max(m, 0)]) / fs31
                for m in range(-(len(p) - 1), len(p))])
rel = np.max(np.abs(marg - env)) / np.max(env)
vol31 = radar.ambiguity_volume(d31, f31, chi31) / e31 ** 2
i31 = len(d31) // 2
print(f"31 chips of 1 us with random amplitudes and phases, fs = 4 MHz, 256 Doppler bins:")
print(f"  delay marginal int |chi(tau,f)|^2 df, in units of E^2/T: lag 0: {marg[i31] / (e31 ** 2 / dur31):.6f}, "
      f"1 chip: {marg[i31 + 4] / (e31 ** 2 / dur31):.6f}, 10 chips: {marg[i31 + 40] / (e31 ** 2 / dur31):.6f}")
print(f"  equals int |s(t)|^2 |s(t - tau)|^2 dt at every lag to < 1e-12 (relative): {rel < 1e-12}")
print(f"  volume / E^2 = {vol31:.12f}")
CHECK(rel < 1e-12, "delay marginal from the envelope")
CHECK_CLOSE(vol31, 1.0, 1e-12, "volume theorem, random code")

example("7.7", "The sampled volume, and where the simple pulse keeps it")
s64 = radar.rect_pulse(1e-6, 64e6)
e64 = radar.energy(s64, 1 / 64e6)
print("simple pulse, T = 1 us, fs = 64 MHz (64 samples): volume / E^2 on Doppler grids of")
for nd in (64, 127, 256, 1024):
    dd, ff, cc = radar.ambiguity_function(s64, 64e6, nd)
    v = radar.ambiguity_volume(dd, ff, cc) / e64 ** 2
    print(f"  {nd:5d} bins: {v:.12f}")
    CHECK_CLOSE(v, 1.0, 1e-12, f"volume with {nd} Doppler bins")
fs8, dur8 = 128e6, 1e-6
s8 = radar.rect_pulse(dur8, fs8)
d8, f8, chi8 = radar.ambiguity_function(s8, fs8, 2048)
e8 = radar.energy(s8, 1 / fs8)
print("share of the volume within |f| <= F (all delays), fs = 128 MHz, 2048 bins:")
for mult in (1, 3):
    share = cell_share(d8, f8, chi8, e8, 2e-6, mult / 1e-6)
    quad = rect_cell_fraction(1e-6, 1e-6, mult / 1e-6)
    print(f"  F = {mult}/T: {share:.4f} (quadrature of the closed form: {quad:.4f})")
    CHECK_CLOSE(share, quad, 2e-3, f"share within {mult}/T")


# ===========================================================================
# 7.2  The simple pulse and the chirp
# ===========================================================================
example("7.8", "The simple pulse against its closed form")
a8 = np.abs(chi8)
i8, j8 = len(d8) // 2, len(f8) // 2
band = np.abs(f8) <= 3 / dur8
err8 = np.max(np.abs(a8[:, band] - rect_af(d8, f8[band], dur8))) / dur8
print(f"simple pulse, T = 1 us, fs = 128 MHz: |chi(0,0)| = {a8[i8, j8] * 1e6:.6f} us = E; "
      f"Doppler grid {f8[1] - f8[0]:.4g} Hz")
print(f"  max | |chi| - (T - |tau|)|sinc(f (T - |tau|))| | / T over |f| <= 3/T: {err8:.1e}")
tri = np.max(np.abs(a8[:, j8] - (dur8 - np.abs(d8))))
print(f"  zero-Doppler cut = triangle T - |tau| to < 1e-12 T: {tri < 1e-12 * dur8}")
CHECK_CLOSE(a8[i8, j8], e8, 1e-15, "|chi(0,0)| = E")
CHECK(tri < 1e-12 * dur8, "zero-Doppler cut is the triangle")
CHECK(err8 < 1e-3 and sig(err8, 2) == 9.6e-05, "surface within 9.6e-5 T of the closed form (%.2e)", err8)
diff8 = np.abs(a8[:, band] - rect_af(d8, f8[band], dur8))
i8m, j8m = np.unravel_index(np.argmax(diff8), diff8.shape)
CHECK_CLOSE(abs(d8[i8m]), dur8 / 2, 1e-9, "largest Example 7.8 difference sits at |tau| = T/2")
CHECK_CLOSE(abs(f8[band][j8m]), 3 / dur8, 1e-9, "largest Example 7.8 difference sits at |f| = 3/T")
x8 = 3 * math.pi / 128
CHECK_CLOSE(err8 / (0.5 * abs(np.sinc(1.5)) * (x8 / math.sin(x8) - 1)), 1.0, 2e-2,
            "largest difference = (1/2)|sinc(1.5)| (x/sin x - 1), x = 3 pi/128")

example("7.9", "What sampling changes: the Dirichlet kernel")
print("zero-delay cut of a 1 us pulse: sampled kernel D(f) vs sinc(fT); relative excess vs (pi f dt)^2/6")
for fsx in (128e6, 32e6):
    nx = int(round(1e-6 * fsx))
    sx = radar.rect_pulse(1e-6, fsx)
    ex = radar.energy(sx, 1 / fsx)
    for mult in (0.5, 1.5, 2.5):
        fq = mult / 1e-6
        got = abs(radar.ambiguity_delay_cut(sx, fsx, fq)[1][nx - 1]) / ex
        sc_ = abs(np.sinc(mult))
        pred = (math.pi * fq / fsx) ** 2 / 6
        print(f"  fs = {fsx / 1e6:5.0f} MHz, f = {mult}/T: D = {got:.6f}, sinc = {sc_:.6f}, "
              f"D/sinc - 1 = {got / sc_ - 1:.3e}, (pi f dt)^2/6 = {pred:.3e}")
        CHECK_CLOSE(got, dirichlet(fq, nx, fsx), 1e-12, "module = Dirichlet kernel")
        xq = math.pi * fq / fsx
        CHECK_CLOSE(got / sc_ - 1, xq / math.sin(xq) - 1, 1e-9, "excess = x/sin x - 1")
        CHECK_CLOSE((got / sc_ - 1) / pred, 1.0, 1e-2, "excess ~ (pi f dt)^2/6")

example("7.10", "Woodward's resolution constants")
t_const = np.sum(a8[:, j8] ** 2) * (d8[1] - d8[0]) / e8 ** 2
f_const = np.sum(a8[i8] ** 2) * (f8[1] - f8[0]) / e8 ** 2
a2 = np.abs(chi_up)
t_const2 = np.sum(a2[:, j0] ** 2) * (d2[1] - d2[0]) / e2 ** 2
f_const2 = np.sum(a2[len(d2) // 2] ** 2) * (f2[1] - f2[0]) / e2 ** 2
spec2 = np.fft.fft(up, 4096) / fs2                       # S(nu) on a 4096-point grid
s4 = np.sum(np.abs(spec2) ** 4) * fs2 / 4096 / e2 ** 2   # int |S|^4 dnu / E^2
print(f"simple pulse T = 1 us: time constant {t_const * 1e6:.6f} us (2T/3 = 0.666667 us), "
      f"frequency constant {f_const / 1e6:.6f} MHz (1/T)")
print(f"chirp B = 10 MHz, T = 3.2 us: time constant {t_const2 * 1e9:.2f} ns = {t_const2 * bw:.4f}/B "
      f"(int |S|^4 / E^2 = {s4 * 1e9:.2f} ns), frequency constant {f_const2 / 1e3:.2f} kHz (1/T = 312.50 kHz)")
print(f"products: simple pulse {t_const * f_const:.4f}, chirp {t_const2 * f_const2:.4f} (1/BT = {1 / 32:.4f})")
lam = C / 2.8e9
print(f"airport approach radar, 1 us at 2.8 GHz: c T_res/2 = {C * t_const / 2:.2f} m, "
      f"Doppler 1/T = 1 MHz = {lam * f_const / 2 / 1e3:.2f} km/s of radial velocity")
CHECK_CLOSE(t_const, dur8 * (2 / 3 + 1 / (3 * 128 ** 2)), 1e-12, "sampled time constant T(2/3 + 1/(3N^2))")
CHECK_CLOSE(t_const * 1e6, 2 / 3, 1e-4, "time constant 2T/3")
CHECK_CLOSE(f_const, 1 / dur8, 1e-12, "frequency constant 1/T")
CHECK_CLOSE(t_const2, s4, 1e-12, "chirp time constant = int |S|^4 / E^2")
CHECK_CLOSE(f_const2, 1 / dur2, 1e-12, "chirp frequency constant 1/T")
CHECK_CLOSE(t_const2 * bw, 1.0, 0.1, "chirp time constant ~ 1/B")
CHECK_CLOSE(C * (2e-6 / 3) / 2, 99.930819, 1e-7, "airport T_res in range")
CHECK_CLOSE(lam * 1e6 / 2, 53534.37, 1e-6, "airport Doppler resolution in velocity")

example("7.11", "The shear property, exactly on the grid")
r32 = radar.rect_pulse(dur2, fs2)
_, _, chi_r = radar.ambiguity_function(r32, fs2, 1024)
ar32 = np.abs(chi_r)
df2 = f2[1] - f2[0]
shift_bins = k2 / fs2 / df2
worst = 0.0
for i, m in enumerate(range(-(n32 - 1), n32)):
    worst = max(worst, np.max(np.abs(a2[i] - np.roll(ar32[i], -int(round(shift_bins * m))))))
print(f"chirp k = B/T = {k2:.4g} Hz/s; Doppler bin {df2:.1f} Hz, lag {1 / fs2 * 1e9:.0f} ns: "
      f"k tau moves {shift_bins:.0f} bins per lag")
print(f"  max over the grid of | |chi_chirp(tau, f)| - |chi_rect(tau, f + k tau)| | / E < 1e-12: {worst / e2 < 1e-12}")
CHECK_CLOSE(shift_bins, 2.0, 1e-12, "two bins per lag")
CHECK(worst / e2 < 1e-12, "shear identity on the grid (%.2e)", worst / e2)

example("7.12", "The chirp's closed form and its ridge")
tau2 = np.abs(d2)[:, None]
lfm = np.where(tau2 < dur2, (dur2 - tau2) * np.abs(np.sinc((f2[None, :] + k2 * d2[:, None]) * (dur2 - tau2))), 0.0)
near = np.abs(f2) <= 2e6
err2 = np.max(np.abs(a2[:, near] - lfm[:, near])) / dur2
row = int(np.argmin(np.abs(d2 - dur2 / 4)))
f_ridge = f2[int(np.argmax(a2[row]))]
print(f"linear FM, B = 10 MHz, T = 3.2 us (BT = 32): max error vs (T - |tau|)|sinc((f + k tau)(T - |tau|))| "
      f"over |f| <= 2 MHz: {err2:.1e} T")
print(f"  at tau = T/4 = {d2[row] * 1e6:.2f} us the Doppler peak is at {f_ridge / 1e6:+.4f} MHz "
      f"(ridge -k tau = {-k2 * d2[row] / 1e6:+.4f} MHz), height {a2[row].max() / dur2:.4f} T (1 - |tau|/T = 0.75)")
CHECK(err2 < 2e-3 and sig(err2, 2) == 1.3e-3, "LFM surface within 1.3e-3 T (%.2e)", err2)
CHECK_CLOSE(f_ridge, -k2 * d2[row], df2 / 2, "ridge position")
CHECK_CLOSE(a2[row].max() / dur2, 0.75, 2e-3, "ridge height")

example("7.13", "Range-Doppler coupling of a surveillance chirp")
bw3, dur3, fs3 = 2e6, 50e-6, 20e6
k3 = bw3 / dur3
fd3 = float(radar.doppler_shift(300.0, 3e9))
_, up3 = radar.lfm_chirp(bw3, dur3, fs3)
e3 = radar.energy(up3, 1 / fs3)
res = {}
for name, s in (("up", up3), ("down", np.conj(up3))):
    dd, yy = radar.ambiguity_delay_cut(s, fs3, fd3)
    res[name] = peak_parabola(yy, dd)
pred = -fd3 / k3
tt = np.linspace(-0.3e-6, 0.0, 300001)
cf = (dur3 - np.abs(tt)) * np.abs(np.sinc((fd3 + k3 * tt) * (dur3 - np.abs(tt))))
cf_peak = tt[int(np.argmax(cf))]
bias = 3 / (math.pi ** 2 * bw3 ** 2 * dur3)
print(f"S band 3 GHz, B = 2 MHz, T = 50 us (k = {k3:.0e} Hz/s); target closing at 300 m/s: f_D = {fd3:.1f} Hz")
print(f"  predicted shift -f_D/k = {pred * 1e6:+.4f} us = {C * pred / 2:+.2f} m of range; "
      f"resolution c/(2B) = {C / (2 * bw3):.2f} m")
print(f"  measured: up-chirp peak at {res['up'][0] * 1e6:+.4f} us, down-chirp at {res['down'][0] * 1e6:+.4f} us; "
      f"mean {round((res['up'][0] + res['down'][0]) / 2 * 1e6, 4) + 0.0:+.4f} us")
print(f"  closed-form maximum at {cf_peak * 1e6:+.4f} us: the triangle pulls the peak {(cf_peak - pred) * 1e9:.2f} ns "
      f"toward zero delay (3/(pi^2 B^2 T) = {bias * 1e9:.2f} ns)")
print(f"  peak height {20 * math.log10(res['up'][1] / e3):.4f} dB re E (20 log10(1 - f_D/B) = "
      f"{20 * math.log10(1 - fd3 / bw3):.4f} dB)")
CHECK_CLOSE(res["up"][0], cf_peak, 0.2e-9, "up-chirp shift = closed-form peak")
CHECK_CLOSE(res["down"][0], -cf_peak, 0.2e-9, "down-chirp shift = -(closed-form peak)")
CHECK_CLOSE(res["up"][0], pred, 0.02 * abs(pred), "up-chirp shift = -f_D/k to 2 %")
CHECK_CLOSE(cf_peak - pred, bias, 0.02 * bias, "bias 3/(pi^2 B^2 T)")
CHECK(abs(res["up"][0] + res["down"][0]) < 1e-9, "the pair's mean is the true delay")
CHECK_CLOSE(20 * math.log10(res["up"][1] / e3), 20 * math.log10(1 - fd3 / bw3), 2e-3, "peak loss 1 - f_D/B")
CHECK_CLOSE(C * pred / 2, -300.0 * dur3 * 3e9 / bw3, 1e-9, "range shift = v T f0 / B")

# ===========================================================================
# 7.3  Phase codes and pulse trains
# ===========================================================================
example("7.14", "The Barker 13 code and its autocorrelation")
b13 = radar.barker_code(13)
r13 = acf(b13).real
ac_np = np.correlate(b13, b13, "full")[12:]
print("code: " + " ".join("+" if c > 0 else "-" for c in b13))
print("autocorrelation r_m, m = 0 ... 12: " + " ".join(f"{int(round(x))}" for x in r13))
d13, f13, chi13 = radar.ambiguity_function(barker13, fs_b, 1664)
a13 = np.abs(chi13)
e13 = radar.energy(barker13, 1 / fs_b)
i13, j13 = len(d13) // 2, len(f13) // 2
cut13 = a13[:, j13] / e13
psl = 20 * math.log10(np.max(np.delete(cut13, np.s_[i13 - spc + 1:i13 + spc])))
print(f"zero-Doppler cut re E: 1 chip {cut13[i13 + 8]:.6f}, 1.5 chips {cut13[i13 + 12]:.6f}, "
      f"2 chips {cut13[i13 + 16]:.6f} (1/13 = {1 / 13:.6f})")
print(f"Barker 13 (1 us chips, 8 samples/chip): zero-Doppler peak sidelobe {psl:.2f} dB "
      f"(20 log10(1/13) = {20 * math.log10(1 / 13):.2f} dB)")
CHECK(np.allclose(r13, ac_np) and np.allclose(r13, [13] + [0, 1] * 6), "Barker 13 autocorrelation 13 0 1 0 1 ...")
CHECK(cut13[i13 + 8] < 1e-12, "odd chip lags vanish")
CHECK_CLOSE(cut13[i13 + 16], 1 / 13, 1e-12, "two chips: 1/13")
CHECK_CLOSE(cut13[i13 + 12], 0.5 / 13, 1e-12, "1.5 chips: linear between chip lags")
CHECK_CLOSE(psl, 20 * math.log10(1 / 13), 1e-9, "PSL = 20 log10(1/13)")

example("7.15", "The Barker family, and why it stops at 13")
hand_merit = {2: 2.0, 3: 4.5, 4: 4.0, 5: 6.25, 7: 49 / 6, 11: 12.1, 13: 169 / 12}
print(f"  {'N':>3s} {'max |r_m|':>9s} {'PSL (dB)':>9s} {'merit factor':>13s}")
for n in sorted(radar.BARKER_CODES):
    rr = acf(radar.barker_code(n)).real
    side = np.abs(rr[1:])
    merit = n ** 2 / (2 * np.sum(side ** 2))
    print(f"  {n:3d} {side.max():9.0f} {20 * math.log10(side.max() / n):9.2f} {merit:13.4f}")
    CHECK(side.max() == 1, "Barker %d sidelobes at most 1", n)
    CHECK_CLOSE(merit, hand_merit[n], 1e-12, f"merit factor of Barker {n}")
best = {}
for n in range(2, 19):
    idx = np.arange(2 ** (n - 1))
    bits = (idx[:, None] >> np.arange(n - 1)) & 1
    codes = np.concatenate([np.ones((len(idx), 1), np.int16), (1 - 2 * bits).astype(np.int16)], axis=1)
    peak = np.zeros(len(idx), np.int16)
    for m in range(1, n):
        peak = np.maximum(peak, np.abs(np.sum(codes[:, :n - m] * codes[:, m:], axis=1)))
    best[n] = int(peak.min())
ones = [n for n in best if best[n] == 1]
print(f"exhaustive search of all binary codes, N = 2 ... 18 ({sum(2 ** (n - 1) for n in best)} codes):")
print(f"  smallest possible peak sidelobe is 1 for N = {ones}; 2 for every other N")
CHECK(ones == sorted(radar.BARKER_CODES), "PSL 1 exactly at the Barker lengths")
CHECK(all(best[n] == 2 for n in best if n not in ones), "PSL 2 elsewhere up to 18")

example("7.16", "Barker 13 at half a cycle of Doppler")
fd16 = 1 / (2 * dur)
col = int(np.argmin(np.abs(f13 - fd16)))
_, cut = radar.ambiguity_delay_cut(barker13, fs_b, fd16)
cut = np.abs(cut) / e13
side = np.max(np.delete(cut, np.s_[i13 - spc + 1:i13 + spc]))
print(f"at f_d = 1/(2T) = {fd16 / 1e3:.2f} kHz: |chi(0, f_d)|/E = {cut[i13]:.4f} "
      f"(sinc(1/2) = 2/pi = {2 / math.pi:.4f}, {20 * math.log10(cut[i13]):.2f} dB); "
      f"highest sidelobe {20 * math.log10(side):.2f} dB re E, {20 * math.log10(side / cut[i13]):.2f} dB re the peak")
print(f"  the grid column at f_d = 1/(2T) equals the Doppler-shifted correlation to < 1e-12: "
      f"{abs(f13[col] - fd16) < 1e-6 and np.max(np.abs(a13[:, col] / e13 - cut)) < 1e-12}")
CHECK(abs(f13[col] - fd16) < 1e-6 and np.max(np.abs(a13[:, col] / e13 - cut)) < 1e-12, "grid column = delay cut")
CHECK_CLOSE(cut[i13], 2 / math.pi, 2e-3, "peak 2/pi")
CHECK_CLOSE(cut[i13], dirichlet(fd16, n13, fs_b), 1e-12, "peak = sampled kernel")
CHECK_CLOSE(sig(20 * math.log10(side), 3), -6.92, 1e-9, "sidelobe -6.92 dB re E")
CHECK_CLOSE(sig(20 * math.log10(side / cut[i13]), 3), -2.99, 1e-9, "sidelobe -2.99 dB re peak")

example("7.17", "Chirp against code: Doppler tolerance")
print("T = 13 us, B ~ 1 MHz: Barker 13 (1 us chips) vs linear FM (BT = 13), fs = 8 MHz")
print(f"  {'f_d T':>5s} {'f_d (kHz)':>9s} | {'Barker: peak':>12s} {'at (us)':>8s} {'PSL':>7s} | "
      f"{'chirp: peak':>11s} {'at (us)':>8s} {'PSL':>7s}")
tol = {}
for ft in (0.0, 0.25, 0.5, 1.0):
    fq = ft / dur
    line = f"  {ft:5.2f} {fq / 1e3:9.2f} |"
    for name, s in (("barker", barker13), ("chirp", chirp13)):
        dd, yy = radar.ambiguity_delay_cut(s, fs_b, fq)
        a = np.abs(yy) / radar.energy(s, 1 / fs_b)
        i = int(np.argmax(a))
        main = np.abs(dd - dd[i]) < 1e-6
        pk, at, ps = a[i], dd[i], 20 * math.log10(a[~main].max() / a[i])
        tol[(name, ft)] = (pk, at, ps)
        line += f" {pk:12.4f} {at * 1e6:+8.2f} {ps:7.2f} |" if name == "barker" else f" {pk:11.4f} {at * 1e6:+8.2f} {ps:7.2f}"
    print(line)
for ft in (0.25, 0.5, 1.0):
    CHECK_CLOSE(tol[("chirp", ft)][0], 1 - ft / 13, 2e-3, f"chirp peak 1 - f/B at f T = {ft}")
    CHECK_CLOSE(tol[("chirp", ft)][1], -ft / 13 * dur, 0.5 / fs_b, f"chirp peak at -f/k, f T = {ft}")
CHECK_CLOSE(tol[("barker", 0.25)][0], dirichlet(0.25 / dur, n13, fs_b), 1e-12, "Barker peak at fT = 1/4 = kernel")
CHECK(abs(abs(tol[("barker", 1.0)][1]) - 2e-6) < 1e-12 and abs(tol[("barker", 1.0)][2]) < 1e-9,
      "at fT = 1 the Barker code's largest responses are a symmetric pair of ghosts at +-2 chips")
print(f"  f_d = 1/(2T) is a radial velocity lambda/(4T) of {C / 3e9 / (4 * dur):.0f} m/s at 3 GHz "
      f"and {C / 10e9 / (4 * dur):.0f} m/s at 10 GHz")
CHECK_CLOSE(C / 3e9 / (4 * dur), 1921.7, 1e-4, "S-band velocity for 1/(2T)")
CHECK_CLOSE(C / 10e9 / (4 * dur), 576.5, 1e-4, "X-band velocity for 1/(2T)")

example("7.18", "The pulse train's bed of nails")
n_p, pri, fs4 = 8, 40, 8e6
s4t = radar.pulse_train(radar.rect_pulse(1e-6, fs4), n_p, pri)
d4, f4, chi4 = radar.ambiguity_function(s4t, fs4, 640)
a4 = np.abs(chi4)
e4 = radar.energy(s4t, 1 / fs4)
i4, j4 = len(d4) // 2, len(f4) // 2
prf = fs4 / pri
print(f"pulse train: {n_p} pulses of 1 us, PRI 5 us (PRF {prf / 1e3:.0f} kHz)")
print("  range ambiguities |chi(m PRI, 0)|/E: "
      + ", ".join(f"m={m}: {a4[i4 + m * pri, j4] / e4:.4f}" for m in range(4)))
for m in range(1, 4):
    CHECK_CLOSE(a4[i4 + m * pri, j4] / e4, (n_p - m) / n_p, 1e-12, f"(N - m)/N at m = {m}")
dop = [a4[i4, j4 + n * 640 // pri] / e4 for n in range(3)]
print("  Doppler ambiguities |chi(0, n PRF)|/E: "
      + ", ".join(f"n={n}: {dop[n]:.4f}" for n in range(3))
      + f"; continuous sinc(n/5): {np.sinc(1 / 5):.4f}, {np.sinc(2 / 5):.4f}")
for n in (1, 2):
    CHECK_CLOSE(dop[n], dirichlet(n * prf, 8, fs4), 1e-12, f"n = {n}: sampled kernel")
    CHECK_CLOSE(dop[n], np.sinc(n / 5), 5e-3, f"n = {n}: continuous sinc")
null = a4[i4, j4 + 640 // (pri * n_p)] / e4
print(f"  first Doppler null at 1/(N PRI) = {prf / n_p / 1e3:.0f} kHz: |chi|/E < 1e-12: {null < 1e-12}")
CHECK(null < 1e-12, "Doppler null at 1/(N PRI)")

example("7.19", "The train's surface from one pulse")
dp, fp, chip_ = radar.ambiguity_function(radar.rect_pulse(1e-6, fs4), fs4, 640)
ap = np.abs(chip_) / e4                      # single pulse, normalized by the TRAIN's energy
model = np.zeros_like(a4)
t_r = pri / fs4
for row, lag in enumerate(range(-(len(s4t) - 1), len(s4t))):
    m = int(round(lag / pri))
    rr = lag - m * pri
    if abs(rr) <= 7 and abs(m) < n_p:
        x = math.pi * f4 * t_r
        with np.errstate(invalid="ignore", divide="ignore"):
            comb = np.where(np.abs(np.sin(x)) < 1e-12, n_p - abs(m),
                            np.abs(np.sin((n_p - abs(m)) * x) / np.sin(x)))
        model[row] = ap[rr + 7] * comb
err19 = np.max(np.abs(a4 / e4 - model))
print(f"|chi_train(tau, f)| = |chi_pulse(tau - m T_r, f)| |sin(pi f (N - |m|) T_r) / sin(pi f T_r)|, "
      f"checked on all {a4.size} grid points:")
print(f"  max difference / E < 1e-12: {err19 < 1e-12}")
w_m1 = 1 / ((n_p - 1) * t_r)
_, ycut = radar.ambiguity_delay_cut(s4t, fs4, w_m1)
print(f"  the m = 1 spike's first Doppler null is at 1/((N - 1) T_r) = {w_m1 / 1e3:.2f} kHz: "
      f"|chi(T_r, f)|/E < 1e-12: {abs(ycut[len(s4t) - 1 + pri]) / e4 < 1e-12}")
CHECK(err19 < 1e-12, "train formula (%.2e)", err19)
CHECK(abs(ycut[len(s4t) - 1 + pri]) / e4 < 1e-12, "m = 1 null at 1/((N-1) T_r)")

example("7.20", "An airport approach radar's ambiguities")
f0a, prfa, npa, fsa = 2.8e9, 1e3, 10, 2e6
ru = float(radar.unambiguous_range(prfa))
vb = float(radar.blind_speed(f0a, prfa))
sa = radar.pulse_train(radar.rect_pulse(1e-6, fsa), npa, int(fsa / prfa))
ea = radar.energy(sa, 1 / fsa)
za = len(sa) - 1
amb = {fq: abs(radar.ambiguity_delay_cut(sa, fsa, fq)[1][za]) / ea for fq in (100.0, 1e3)}
rng_amb = abs(radar.ambiguity_delay_cut(sa, fsa, 0.0)[1][za + int(fsa / prfa)]) / ea
lam_a = C / f0a
print(f"2.8 GHz, PRF 1 kHz, 1 us pulses, {npa} pulses per dwell:")
print(f"  range spikes every c/(2 PRF) = {ru / 1e3:.3f} km; the first has height {rng_amb:.4f} = (N - 1)/N")
print(f"  Doppler spikes every PRF = 1 kHz = blind speed {vb:.2f} m/s; |chi(0, PRF)|/E = {amb[1e3]:.6f}")
print(f"  Doppler spike width 1/(N T_r) = {prfa / npa:.0f} Hz = {lam_a * prfa / npa / 2:.3f} m/s; "
      f"|chi(0, 100 Hz)|/E < 1e-12: {amb[100.0] < 1e-12}")
CHECK_CLOSE(ru, C / (2 * prfa), 1e-12, "unambiguous range")
CHECK_CLOSE(vb, lam_a * prfa / 2, 1e-12, "blind speed")
CHECK_CLOSE(rng_amb, 0.9, 1e-12, "first range spike (N-1)/N")
CHECK_CLOSE(amb[1e3], dirichlet(1e3, 2, fsa), 1e-12, "Doppler spike = sampled 2-sample kernel")
CHECK_CLOSE(amb[1e3], np.sinc(1e-3), 2e-6, "Doppler spike ~ sinc(tau_p/T_r)")
CHECK(amb[100.0] < 1e-12, "null at 1/(N T_r)")

# ===========================================================================
# 7.4  The volume theorem as a design rule
# ===========================================================================
example("7.21", "Four waveforms, one volume")
catalogue = [("simple pulse", d8, f8, chi8, e8), ("linear FM, BT = 32", d2, f2, chi_up, e2),
             ("Barker 13", d13, f13, chi13, e13), ("pulse train, 8 pulses", d4, f4, chi4, e4)]
print("volume theorem: integral of |chi|^2 over delay and Doppler / E^2")
for name, dd, ff, cc, ee in catalogue:
    v = radar.ambiguity_volume(dd, ff, cc) / ee ** 2
    print(f"  {name:<24} {v:.12f}")
    CHECK_CLOSE(v, 1.0, 1e-9, f"{name}: volume / E^2")

example("7.22", "Where each waveform puts its volume")
cells = [("simple pulse", d8, f8, chi8, e8, 1e-6, 1e-6, "T", "1/T"),
         ("linear FM, BT = 32", d2, f2, chi_up, e2, 1 / bw, dur2, "1/B", "1/T"),
         ("Barker 13", d13, f13, chi13, e13, 1e-6, dur, "t_c", "1/T"),
         ("pulse train, 8 pulses", d4, f4, chi4, e4, 1e-6, n_p * t_r, "tau_p", "1/(N T_r)")]
second = {"Barker 13": (barker13, fs_b, 1664), "pulse train, 8 pulses": (s4t, fs4, 640)}
print(f"  {'waveform':24s} {'cell |tau| <=':>14s} {'|f| <=':>10s} {'delay strip':>12s} {'cell':>8s}")
shares = {}
for name, dd, ff, cc, ee, tmax, tden, tl, fl in cells:
    strip = cell_share(dd, ff, cc, ee, tmax, abs(ff[0]) * 2)
    cell = cell_share(dd, ff, cc, ee, tmax, 1 / tden)
    shares[name] = (strip, cell)
    print(f"  {name:24s} {tl:>14s} {fl:>10s} {strip:12.4f} {cell:8.4f}")
    if name == "pulse train, 8 pulses":
        CHECK_CLOSE(strip, 1 / n_p, 1e-12, "train strip = 1/N")
    else:
        tdur = 1e-6 if name == "simple pulse" else (dur2 if name.startswith("linear") else dur)
        CHECK_CLOSE(strip, 1 - (1 - tmax / tdur) ** 2, 1e-12, f"{name}: strip = 1 - (1 - delta/T)^2")
    if name == "simple pulse":
        CHECK_CLOSE(cell, rect_cell_fraction(1e-6, 1e-6, 1e6), 2e-3, "rect cell by quadrature")
    elif name.startswith("linear"):
        CHECK_CLOSE(cell, rect_cell_fraction(dur2, 1 / bw, 1 / dur2, k=k2), 5e-3, "chirp cell by quadrature")
    else:
        sx, fsx, ndx = second[name]
        alt = af_freq_domain(sx, fsx, ndx)
        CHECK_CLOSE(cell, cell_share(dd, ff, alt, ee, tmax, 1 / tden), 1e-12, f"{name}: cell by the second method")
        CHECK(np.max(np.abs(alt - cc)) / ee < 1e-12, "%s: frequency-domain surface = module", name)

example("7.23", "Noise-like codes and the pedestal")
n_ch, n_codes = 64, 400
rng = np.random.default_rng(23)
lags = (1, 2, 4, 8, 16, 32)
acc0 = np.zeros(len(lags))
accf = np.zeros(len(lags))
for _ in range(n_codes):
    c = np.exp(2j * np.pi * rng.random(n_ch))
    dd, ff, cc = radar.ambiguity_function(c, 1.0, 128)
    a2c = np.abs(cc) ** 2 / n_ch ** 2
    mid = n_ch - 1
    acc0 += a2c[[mid + m for m in lags], 64]
    accf += a2c[[mid + m for m in lags], :].mean(axis=1)
acc0 /= n_codes
accf /= n_codes
print(f"{n_codes} random-phase codes of N = {n_ch} chips (seeded), one sample per chip; mean |chi|^2/E^2:")
print(f"  {'lag m':>6s} {'f = 0':>10s} {'all f':>10s} {'(N - m)/N^2':>12s}")
for i, m in enumerate(lags):
    exp_ = (n_ch - m) / n_ch ** 2
    print(f"  {m:6d} {acc0[i]:10.6f} {accf[i]:10.6f} {exp_:12.6f}")
    CHECK_CLOSE(acc0[i] / exp_, 1.0, 0.15, f"pedestal at lag {m}, f = 0")
    CHECK_CLOSE(accf[i] / exp_, 1.0, 0.03, f"pedestal at lag {m}, all f")
print(f"  pedestal near the origin ~ 1/N = {10 * math.log10(1 / n_ch):.2f} dB; Barker 13's sidelobes: "
      f"{10 * math.log10(1 / 169):.2f} dB, a random 13-chip code's mean: {10 * math.log10(12 / 169):.2f} dB")
CHECK_CLOSE(10 * math.log10(1 / 64), -18.06, 1e-3, "1/64 in dB")

example("7.24", "The Gaussian pulse: an ellipse of fixed area")
sigma, fsg = 1e-6, 32e6
tg = (np.arange(int(16 * sigma * fsg)) - (16 * sigma * fsg - 1) / 2) / fsg
print(f"Gaussian |s|^2 with standard deviation sigma = 1 us, fs = 32 MHz, +-8 sigma; |chi|/E vs "
      f"exp(-tau^2/(8 sigma^2) - 2 pi^2 sigma^2 (f + k tau)^2):")
for kg in (0.0, 1e12):
    sg = np.exp(-tg ** 2 / (4 * sigma ** 2) + 1j * math.pi * kg * tg ** 2)
    dg, fg, cg = radar.ambiguity_function(sg, fsg, 1024)
    eg = radar.energy(sg, 1 / fsg)
    ag = np.abs(cg) / eg
    win = (np.abs(dg) <= 4 * sigma)[:, None] & (np.abs(fg) <= 4e6)[None, :]
    closed = np.exp(-dg[:, None] ** 2 / (8 * sigma ** 2) - 2 * math.pi ** 2 * sigma ** 2 * (fg[None, :] + kg * dg[:, None]) ** 2)
    errg = np.max(np.abs(ag - closed)[win])
    area = sum(level_width(row, fg, 0.5) for row in ag) * (dg[1] - dg[0])
    w6 = level_width(ag[:, len(fg) // 2], dg, 0.5)
    vol = radar.ambiguity_volume(dg, fg, cg) / eg ** 2
    print(f"  k = {kg:.0e} Hz/s: max error {errg:.1e}; volume / E^2 = {vol:.9f}; area of |chi| >= E/2: "
          f"{area:.3f} (2 ln 2 = {2 * math.log(2):.3f}); zero-Doppler -6 dB width {w6 * 1e6:.3f} us")
    CHECK(errg < 1e-6, "Gaussian closed form (%.2e)", errg)
    CHECK_CLOSE(vol, 1.0, 1e-9, "Gaussian volume")
    CHECK_CLOSE(area, 2 * math.log(2), 2e-3, "-6 dB ellipse area 2 ln 2")
    wpred = 2 * math.sqrt(8 * math.log(2)) * sigma / math.sqrt(1 + 16 * math.pi ** 2 * sigma ** 4 * kg ** 2)
    CHECK_CLOSE(w6 / wpred, 1.0, 2e-3, "-6 dB width of the zero-Doppler cut")
fac = math.sqrt(1 + 16 * math.pi ** 2 * 1e-24 * 1e24)
print(f"  chirping narrows the zero-Doppler cut by sqrt(1 + 16 pi^2 sigma^4 k^2) = {fac:.3f}; "
      f"Gaussian Delta t Delta f = sigma x 1/(4 pi sigma) = {1 / (4 * math.pi):.6f}")
CHECK_CLOSE(fac, math.sqrt(1 + 16 * math.pi ** 2), 1e-12, "narrowing factor")

example("7.25", "Range-Doppler coupling across four radars")
setups = [("S-band surveillance", 3e9, 300.0, 2e6, 50e-6),
          ("77 GHz automotive FMCW", 77e9, 30.0, 1e9, 50e-6),
          ("X-band SAR, beam edge", 9.6e9, None, 100e6, 40e-6),
          ("X-band fire control", 10e9, 680.0, 10e6, 100e-6)]
print(f"  {'radar':24s} {'f_D (kHz)':>10s} {'shift (m)':>10s} {'c/(2B) (m)':>11s} {'ratio':>7s}")
for name, f0, v, bwx, durx in setups:
    fdx = 1.5e3 if v is None else float(radar.doppler_shift(v, f0))
    shift = C * fdx / (2 * bwx / durx)
    resx = C / (2 * bwx)
    print(f"  {name:24s} {fdx / 1e3:10.3f} {shift:10.4f} {resx:11.4f} {shift / resx:7.3f}")
    if v is not None:
        CHECK_CLOSE(shift, v * durx * f0 / bwx, 1e-12, f"{name}: shift = v T f0 / B")
    else:
        CHECK_CLOSE(shift, C * 1.5e3 * durx / (2 * bwx), 1e-12, f"{name}: shift = c f_D T/(2B)")
CHECK_CLOSE(0.1155, 30 * 50e-6 * 77e9 / 1e9, 1e-12, "automotive shift 0.1155 m")
CHECK_CLOSE(1.5e3, 2 * 7.5e3 / 5.0 / 2, 1e-12, "beam-edge Doppler v/L for a 5 m antenna at 7.5 km/s")

# ===========================================================================
# Exercise answers (checked, not quoted)
# ===========================================================================
print("\n--- Exercise answers")
# 7.2: symmetry |chi(-tau,-f)| = |chi(tau,f)| (Barker 13 grid; even n_doppler: f -> -f maps column j to nd - j)
flip = a13[::-1, :][:, (-np.arange(1664)) % 1664]
print(f"  7.2: max | |chi(-tau,-f)| - |chi(tau,f)| | / E (Barker 13) < 1e-12: {np.max(np.abs(flip - a13)) / e13 < 1e-12}")
CHECK(np.max(np.abs(flip - a13)) / e13 < 1e-12, "ex 7.2 symmetry")
# 7.4: Barker 13 first Doppler null at 1/T = 76.92 kHz; rect and Barker equal at 1/(2T)
col1 = int(np.argmin(np.abs(f13 - 1 / dur)))
print(f"  7.4: 1/T = {1 / dur / 1e3:.2f} kHz; |chi(0, 1/T)|/E < 1e-12: {a13[i13, col1] / e13 < 1e-12}")
CHECK(a13[i13, col1] / e13 < 1e-12 and abs(f13[col1] - 1 / dur) < 1e-6, "ex 7.4 null")
CHECK_CLOSE(values["plain 13 us pulse"][1], values["Barker 13"][1], 1e-12, "ex 7.4 equal at 1/(2T)")
# 7.5: chirp at tau = T/2 touches the ceiling 0.5 at f = -B/2
rowh = len(d2) // 2 + n32 // 2
print(f"  7.5: chirp at tau = T/2: max_f |chi|/E = {a2[rowh].max() / e2:.4f} at {f2[np.argmax(a2[rowh])] / 1e6:+.3f} MHz")
CHECK_CLOSE(a2[rowh].max() / e2, 0.5, 1e-12, "ex 7.5 ceiling at T/2")
CHECK_CLOSE(f2[np.argmax(a2[rowh])], -bw / 2, 1.0, "ex 7.5 at -B/2")
# 7.6: reversed (conjugated) waveform flips Doppler: |chi_u(tau, f)| = |chi_s(tau, -f)|
rng = np.random.default_rng(5)
cx = np.exp(2j * np.pi * rng.random(9)) * (0.5 + rng.random(9))
u = np.conj(cx[::-1])
_, _, cs_ = radar.ambiguity_function(cx, 1.0, 32)
_, _, cu_ = radar.ambiguity_function(u, 1.0, 32)
fl = np.abs(cs_)[:, (-np.arange(32)) % 32]
print(f"  7.6: |chi_u(tau, f)| = |chi_s(tau, -f)| for u(t) = s*(-t), random 9-sample s: {np.max(np.abs(np.abs(cu_) - fl)) < 1e-12}")
CHECK(np.max(np.abs(np.abs(cu_) - fl)) < 1e-12, "ex 7.6 time reversal flips Doppler")
# 7.8: int sinc^4 = 2/3
i4s, _ = integrate.quad(lambda x: np.sinc(x) ** 4, -200, 200, limit=2000)
print(f"  7.8: int sinc^4 = {i4s:.5f} (2/3)")
CHECK_CLOSE(i4s, 2 / 3, 1e-4, "ex 7.8 int sinc^4")
# 7.9: share of volume in |tau| < T/2 for a constant envelope pulse: 3/4
sh = cell_share(d8, f8, chi8, e8, 0.5e-6, 1e12)
print(f"  7.9: share of the simple pulse's volume in |tau| <= T/2: {sh:.6f}")
CHECK_CLOSE(sh, 0.75, 1e-12, "ex 7.9 3/4")
# 7.11: airport radar 1.87 kHz on a 1 us pulse: loss in dB
fa = float(radar.doppler_shift(100.0, 2.8e9))
loss = 20 * math.log10(abs(np.sinc(fa * 1e-6)))
print(f"  7.11: f_D = {fa:.1f} Hz, loss {loss:.2e} dB; velocity resolution {lam * 1e6 / 2 / 1e3:.1f} km/s")
CHECK_CLOSE(loss, 20 * math.log10(1 - (math.pi * fa * 1e-6) ** 2 / 6), 1e-6, "ex 7.11 loss")
# 7.12: fs for relative error 1e-6 at f = 2.5/T: N >= pi 2.5 / sqrt(6e-6)
nmin = math.pi * 2.5 / math.sqrt(6e-6)
print(f"  7.12: N >= {nmin:.0f} samples per microsecond, fs >= {nmin / 1e3:.2f} GHz")
xx = math.pi * 2.5 / nmin
CHECK_CLOSE((xx / math.sin(xx) - 1) / 1e-6, 1.0, 1e-5, "ex 7.12 threshold")
# 7.13: chirp 1 MHz in 100 us, f_d = 10 kHz: shift -1 us, 149.9 m
t5, s5 = radar.lfm_chirp(1e6, 100e-6, 4e6)
d5, y5 = radar.ambiguity_delay_cut(s5, 4e6, 10e3)
shift5 = d5[int(np.argmax(np.abs(y5)))]
print(f"  7.13: peak at {shift5 * 1e6:+.2f} us = {C * abs(shift5) / 2:.1f} m")
CHECK_CLOSE(shift5 * 1e6, -1.0, 0.125, "ex 7.13 shift")
CHECK_CLOSE(C * 1e-6 / 2, 149.896229, 1e-8, "ex 7.13 range")
# 7.14: chirp 3 dB Doppler: f = (1 - 1/sqrt 2) B; BT = 32 delay cut at that Doppler
f3db = (1 - 1 / math.sqrt(2)) * bw
_, y14 = radar.ambiguity_delay_cut(chirp32, fs2, f3db)
pk14 = np.abs(y14).max() / e2
print(f"  7.14: f = {f3db / 1e6:.4f} MHz; BT = 32 peak {pk14:.4f} (1/sqrt 2 = {1 / math.sqrt(2):.4f})")
CHECK_CLOSE(pk14, 1 / math.sqrt(2), 0.01, "ex 7.14 3-dB Doppler")
# 7.15: up/down pair: f_d = k (tau_down - tau_up)/2
fd_est = k3 * (res["down"][0] - res["up"][0]) / 2
corr = 3 / (math.pi ** 2 * bw3 * dur3 ** 2)
print(f"  7.15: f_D from the pair = {fd_est:.1f} Hz (true {fd3:.1f} Hz); + 3/(pi^2 B T^2) = {corr:.1f} Hz: {fd_est + corr:.1f} Hz")
CHECK_CLOSE(fd_est, fd3, 0.02, "ex 7.15 Doppler from the pair, 1 %")
CHECK_CLOSE(fd_est + corr, fd3, 1e-3, "ex 7.15 corrected")
# 7.16: Barker 11 PSL
s11 = radar.barker_code(11)
ac11 = np.abs(radar.fft_correlate(s11, s11))
psl11 = 20 * math.log10(np.max(np.delete(ac11, 10)) / ac11[10])
print(f"  7.16: Barker 11 peak sidelobe {psl11:.2f} dB")
CHECK_CLOSE(psl11, 20 * math.log10(1 / 11), 1e-9, "ex 7.16")
# 7.17: Barker 7 autocorrelation and PSL
r7 = acf(radar.barker_code(7)).real
print(f"  7.17: Barker 7 r_m = {' '.join(str(int(round(x))) for x in r7)}; PSL {20 * math.log10(1 / 7):.2f} dB")
CHECK(np.allclose(r7, [7, 0, -1, 0, -1, 0, -1]), "ex 7.17 r_m")
# 7.18: reverse, negate and alternate keep |r_m|
alt = b13 * (-1) ** np.arange(13)
ok = all(np.allclose(np.abs(acf(x)), np.abs(r13)) for x in (b13[::-1], -b13, alt))
print(f"  7.18: reversed, negated and alternated Barker 13 keep |r_m|: {ok}")
CHECK(ok, "ex 7.18")
# 7.19, 7.20: velocities lambda/(4T)
for f0, durx, want in ((10e9, 13e-6, 576.5), (3e9, 13e-6, 1921.7), (10e9, 130e-6, 57.65)):
    vv = C / f0 / (4 * durx)
    print(f"  7.19/7.20: f0 = {f0 / 1e9:.0f} GHz, T = {durx * 1e6:.0f} us: v = {vv:.2f} m/s")
    CHECK_CLOSE(vv, want, 1e-4, "ex 7.19/7.20 velocity")
print(f"  7.20: Barker 13 of 10 us chips resolves c t_c/2 = {C * 10e-6 / 2:.1f} m")
# 7.21: Doppler bank spacing 1/T; worst loss 3.92 dB at offset 1/(2T)
print(f"  7.21: worst-case loss with filters every 1/T: {20 * math.log10(2 / math.pi):.2f} dB")
CHECK_CLOSE(20 * math.log10(2 / math.pi), -3.92, 1e-3, "ex 7.21")
# 7.22: 32 pulses, PRF 1 kHz, 0.2 ms pulses
s6 = radar.pulse_train(radar.rect_pulse(8, 1.0), 32, 40)
zero6 = len(s6) - 1
e6 = radar.energy(s6, 1 / 40e3)
at = {fd6: abs(radar.ambiguity_delay_cut(s6, 40e3, fd6)[1][zero6]) / e6 for fd6 in (31.25, 1000.0)}
print(f"  7.22: |chi(0, 31.25 Hz)|/E < 1e-12: {at[31.25] < 1e-12}, |chi(0, 1 kHz)|/E = {at[1000.0]:.4f} "
      f"(sinc(0.2) = {np.sinc(0.2):.4f}); range spikes every {C / 2e3 / 1e3:.1f} km")
CHECK(at[31.25] < 1e-12, "ex 7.22 null")
CHECK_CLOSE(at[1000.0], np.sinc(0.2), 5e-3, "ex 7.22 spike")
CHECK_CLOSE(at[1000.0], dirichlet(1000.0, 8, 40e3), 1e-12, "ex 7.22 spike, sampled")
# 7.23: m = 1 spike of the 8-pulse train: null at 1/(7 T_r) = 28.57 kHz
print(f"  7.23: 1/(7 x 5 us) = {1 / (7 * 5e-6) / 1e3:.2f} kHz")
# 7.24: area needed: TB >= 2500
print(f"  7.24: required 4TB >= 0.999/1e-4 -> TB >= {0.999 / 1e-4 / 4:.0f}")
CHECK_CLOSE(0.999 / 1e-4 / 4, 2497.5, 1e-12, "ex 7.24")
# 7.25: N = 1000 random code pedestal -30 dB
print(f"  7.25: pedestal 1/N for N = 1000: {10 * math.log10(1e-3):.0f} dB")
# 7.26: Gaussian Delta t Delta f and ellipse area
sig_f = 1 / (4 * math.pi * sigma)
fgrid = np.linspace(-2e6, 2e6, 40001)
sp = np.exp(-(2 * math.pi * fgrid) ** 2 * sigma ** 2 * 2)   # |S(f)|^2 of exp(-t^2/(4 sigma^2)) up to a constant
std_f = math.sqrt(np.sum(fgrid ** 2 * sp) / np.sum(sp))
print(f"  7.26: Delta f = {std_f:.3f} Hz = 1/(4 pi sigma) = {sig_f:.3f} Hz")
CHECK_CLOSE(std_f, sig_f, 1e-6, "ex 7.26 spectral spread")

sys.exit(book_finish(7))
