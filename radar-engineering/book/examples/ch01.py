#!/usr/bin/env python3
"""ch01.py - Chapter 1, Radar Fundamentals: Echoes, Range and the Radar Equation.

Prints the output quoted in book/01-radar-equation.md and checks every
number the chapter states against an independent value: a hand
computation with the exact speed of light and Boltzmann constant, a closed
form, or a second method (bisection, a passband simulation, a count of
samples). Run: make book-check CH=1
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import radar

C = 299792458.0            # m/s, exact by the definition of the metre
KB = 1.380649e-23          # J/K, exact in the 2019 SI
T0 = 290.0                 # K, the reference temperature

# The S-band surveillance radar used throughout the chapter.
SBAND = dict(peak_power=1e6, gain_db=40.0, frequency=3e9, rcs=1.0, bandwidth=1e6,
             noise_figure_db=3.0, losses_db=6.0)
LAM_S = C / 3e9


def snr_by_hand(pt, g_db, f, sigma, r, b, f_db, l_db):
    """The radar equation written out with the exact constants (linear SNR)."""
    lam = C / f
    g = 10 ** (g_db / 10)
    return pt * g * g * lam * lam * sigma / ((4 * math.pi) ** 3 * r ** 4 * KB * T0 * b
                                             * 10 ** (f_db / 10) * 10 ** (l_db / 10))


def bisect(f, a, b, n=200):
    """Plain bisection for a sign change of f on [a, b] (independent of SciPy)."""
    fa = f(a)
    for _ in range(n):
        m = 0.5 * (a + b)
        fm = f(m)
        if (fm > 0) == (fa > 0):
            a, fa = m, fm
        else:
            b = m
    return 0.5 * (a + b)


def plateau_peaks(y, tol=1e-9):
    """Number of maxima of y, a flat run of equal values counting as one point."""
    runs = [float(y[0])]
    for v in y[1:]:
        if abs(v - runs[-1]) > tol:
            runs.append(float(v))
    return sum(1 for i in range(1, len(runs) - 1) if runs[i] > runs[i - 1] and runs[i] > runs[i + 1])


def peaks_of(y, frac=0.05):
    """Indices of local maxima of |y| above frac of the largest value."""
    return [i for i in range(1, len(y) - 1)
            if y[i] > frac * y.max() and y[i] >= y[i - 1] and y[i] > y[i + 1]]


# ============================================================================
# 1.1 Echoes and range
# ============================================================================
example("1.1", "Echo delays of four radars")
cases = [("S-band surveillance, target at 100 km", 100e3),
         ("airport approach radar, 60 nmi", 60 * 1852.0),
         ("77 GHz automotive sensor, car at 150 m", 150.0),
         ("X-band SAR satellite, slant range 700 km", 700e3)]
for name, r in cases:
    tau = float(radar.delay_from_range(r))
    unit, scale = (("us", 1e6) if tau < 1e-3 else ("ms", 1e3))
    print(f"  {name:42s} R = {r / 1e3:9.3f} km   delay 2R/c = {tau * scale:9.4f} {unit}")
    CHECK_CLOSE(tau, 2 * r / C, 1e-15, "delay 2R/c")
CHECK_CLOSE(float(radar.delay_from_range(100e3)) * 1e6, 667.1282, 1e-7, "100 km: 667.1282 us")
CHECK_CLOSE(float(radar.delay_from_range(150.0)) * 1e6, 1.0006922, 1e-7, "150 m: 1.0007 us")
CHECK_CLOSE(float(radar.delay_from_range(60 * 1852.0)) * 1e6, 741.31285, 1e-7, "60 nmi: 741.31 us")
CHECK_CLOSE(float(radar.delay_from_range(700e3)) * 1e3, 4.6698973, 1e-7, "700 km: 4.6699 ms")

example("1.2", "From delay to range: the radar mile and the air")
r_1us = float(radar.range_from_delay(1e-6))
t_km = float(radar.delay_from_range(1e3))
t_nmi = float(radar.delay_from_range(1852.0))
print(f"  1 us of delay       -> {r_1us:.3f} m of range")
print(f"  1 km of range       -> {t_km * 1e6:.4f} us of delay")
print(f"  1 nautical mile     -> {t_nmi * 1e6:.4f} us of delay (the 'radar mile')")
r_back = float(radar.range_from_delay(radar.delay_from_range(123456.789)))
print(f"  round trip R -> tau -> R for 123456.789 m: {r_back:.3f} m")
n_air = 1.0003
t_air = 2 * 100e3 * n_air / C                    # light is slower in air by the factor n
r_read = float(radar.range_from_delay(t_air))
print(f"  air with n = {n_air}: a target at 100 km reads {r_read / 1e3:.3f} km "
      f"(error {r_read - 100e3:.1f} m)")
CHECK_CLOSE(r_1us, C * 1e-6 / 2, 1e-12, "1 us -> c/2 x 1 us")
CHECK_CLOSE(r_1us, 149.896229, 1e-9, "149.896 m")
CHECK_CLOSE(t_km * 1e6, 2e3 / C * 1e6, 1e-12, "6.6713 us per km")
CHECK_CLOSE(t_nmi * 1e6, 12.355, 1e-4, "radar mile 12.355 us")
CHECK_CLOSE(r_back, 123456.789, 1e-12, "range_from_delay inverts delay_from_range")
CHECK_CLOSE(r_read - 100e3, (n_air - 1) * 100e3, 1e-6, "refraction error (n - 1) R = 30 m")

example("1.3", "Duty cycle, average power and the blind zone")
for name, pt, tau, prf in [("S-band surveillance", 1e6, 1e-6, 1e3),
                           ("long-pulse solid state", 10e3, 100e-6, 1e3)]:
    duty = tau * prf
    pavg = pt * duty
    e = pt * tau
    rmin = float(radar.pulse_range_resolution(tau))      # the receiver is off for tau: c tau/2
    print(f"  {name:24s} P_t = {pt / 1e3:7.0f} kW  tau = {tau * 1e6:5.0f} us  PRF = {prf:.0f} Hz:"
          f" duty {duty:.3f}, P_avg = {pavg / 1e3:.1f} kW, E = {e:.2f} J, blind zone {rmin / 1e3:.3f} km")
    CHECK_CLOSE(e, pavg / prf, 1e-12, "pulse energy = P_avg x PRI")
    CHECK_CLOSE(rmin, C * tau / 2, 1e-9, "blind zone c tau/2")
CHECK_CLOSE(1e6 * 1e-6 * 1e3, 1e3, 1e-12, "S-band average power 1 kW")
CHECK_CLOSE(10e3 * 100e-6 * 1e3, 1e3, 1e-12, "solid state average power 1 kW")

example("1.4", "Range bins: where one echo lands in the data")
prf, tau, fs = 1e3, 1e-6, 10e6
data1 = radar.simulate_pulse_echoes([60e3], [1.0], prf, tau, fs, n_pulses=2)
bin_m = C / (2 * fs)
row = np.abs(data1[0])
on = np.flatnonzero(row > 0)
exact = float(radar.delay_from_range(60e3)) * fs
print(f"  fs = 10 MHz: {data1.shape[1]} fast-time samples per PRI, range bin c/(2 fs) = {bin_m:.3f} m")
print(f"  target at 60 km: delay x fs = {exact:.3f} samples -> echo occupies samples "
      f"{on[0]}..{on[-1]} ({len(on)} samples = tau fs)")
print(f"  first echo sample sits at {on[0] * bin_m / 1e3:.4f} km; quantization error "
      f"{on[0] * bin_m - 60e3:+.2f} m (at most half a bin, {bin_m / 2:.2f} m)")
print(f"  row 1 (the next PRI) holds the same echo at the same samples: "
      f"{bool(np.array_equal(np.abs(data1[1]), row))}")
CHECK(data1.shape == (2, 10000), "shape (n_pulses, fs/PRF)")
CHECK(on[0] == round(exact) and len(on) == 10, "echo starts at round(2R fs/c) and lasts tau fs samples")
CHECK_CLOSE(exact, 4002.7691, 1e-7, "2R fs/c = 4002.769")
CHECK(abs(on[0] * bin_m - 60e3) <= bin_m / 2, "quantization within half a bin")
CHECK_CLOSE(on[0] * bin_m, 60003.46, 1e-6, "60.0035 km")

example("1.5", "Complex baseband: the echo's phase is -4 pi R / lambda")
fc = 3e9
fs_rf = 64 * fc                                     # a real passband simulation, 64 samples per cycle
t = np.arange(int(round(1e-6 * fs_rf))) / fs_rf     # 1 us = 3000 carrier cycles
lam = C / fc
print(f"  carrier 3 GHz, lambda = {lam * 100:.4f} cm; z = mean of 2 cos(2 pi f_c (t - 2R/c)) exp(-i 2 pi f_c t):")
phases = []
for dr in (0.0, lam / 8, lam / 4):
    r = 60e3 + dr
    td = 2 * r / C
    echo = np.cos(2 * np.pi * fc * (t - td))
    z = np.mean(2 * echo * np.exp(-2j * np.pi * fc * t))
    want = -4 * np.pi * r / lam
    phases.append(np.angle(z))
    print(f"    R = 60 km + {dr * 100:6.4f} cm: |z| = {abs(z):.6f}, arg z = {np.angle(z):+.4f},"
          f" -4 pi R/lambda = {math.remainder(want, 2 * math.pi):+.4f} (mod 2 pi)")
    CHECK_CLOSE(abs(z), 1.0, 1e-9, "baseband amplitude 1")
    CHECK_CLOSE(math.remainder(np.angle(z) - want, 2 * math.pi), 0.0, 1e-6, "phase = -4 pi R/lambda")
d1 = math.remainder(phases[1] - phases[0], 2 * math.pi)
d2 = math.remainder(phases[2] - phases[0], 2 * math.pi)
print(f"  lambda/8 farther: phase {d1:+.4f} rad; lambda/4 farther: {abs(d2):.4f} rad (pi)")
CHECK_CLOSE(d1, -math.pi / 2, 1e-6, "lambda/8 -> -pi/2")
CHECK_CLOSE(abs(d2), math.pi, 1e-6, "lambda/4 -> pi")

example("1.6", "Unambiguous range and apparent ranges")
for prf_i in (1e3, 1.1e3):
    ru_i = float(radar.unambiguous_range(prf_i))
    apps = [float(radar.apparent_range(rk * 1e3, prf_i)) for rk in (60, 160, 250)]
    print(f"  PRF {prf_i:6.0f} Hz: R_u = {ru_i / 1e3:8.3f} km;  60 km -> {apps[0] / 1e3:7.3f} km,"
          f" 160 km -> {apps[1] / 1e3:7.3f} km, 250 km -> {apps[2] / 1e3:7.3f} km")
    CHECK_CLOSE(ru_i, C / (2 * prf_i), 1e-9, "R_u = c/(2 PRF)")
    for rk, a in zip((60, 160, 250), apps):
        k = math.floor(rk * 1e3 / ru_i)
        CHECK_CLOSE(a, rk * 1e3 - k * ru_i, 1e-6, "apparent = R - k R_u")
RU = float(radar.unambiguous_range(1e3))
CHECK_CLOSE(RU, 149896.229, 1e-9, "149.896 km at 1 kHz")

example("1.7", "A second-time-around echo in simulated data")
ranges = np.array([60e3, 160e3])
amps = (ranges[0] / ranges) ** 2                     # echo amplitude ~ R^-2 (power ~ R^-4)
data = radar.simulate_pulse_echoes(ranges, amps, prf, tau, fs, n_pulses=3)
pulse = np.ones(int(round(tau * fs)))
print(f"  amplitudes 1 (60 km) and (60/160)^2 = {amps[1]:.4f} (160 km); range bin {bin_m:.2f} m:")
found = []
for m in range(3):
    y = np.abs(radar.fft_correlate(data[m], pulse)[len(pulse) - 1:])
    found.append([(i * bin_m, y[i]) for i in peaks_of(y)])
    print(f"    PRI {m}: peaks at " + ", ".join(f"{r / 1e3:.3f} km (|y| = {a:.3f})" for r, a in found[-1]))
ratio = (found[2][0][1] / found[2][1][1]) ** 2
print(f"  folded echo / near echo: {10 * math.log10(ratio):.2f} dB = 40 log10(60/160)")
CHECK(len(found[0]) == 1, "PRI 0: only the near target")
CHECK(len(found[1]) == 2 and len(found[2]) == 2, "PRIs 1 and 2: two peaks")
CHECK_CLOSE(found[2][1][0], 60e3, bin_m / 2 / 60e3, "near peak at 60 km to half a bin")
CHECK_CLOSE(found[2][0][0], 160e3 - RU, bin_m / 2 / 10e3, "folded peak at 160 km - R_u to half a bin")
CHECK_CLOSE(found[2][1][1], 10.0, 1e-9, "matched peak = tau fs = 10 samples x amplitude 1")
CHECK_CLOSE(found[2][0][1], 10 * amps[1], 1e-9, "folded matched peak = 10 x 0.1406")
CHECK_CLOSE(10 * math.log10(ratio), 40 * math.log10(60 / 160), 1e-9, "-17.04 dB")

example("1.8", "Unfolding a range with two PRFs")
prfs = (1e3, 1.1e3)
true_r = 160e3
apps = [float(radar.apparent_range(true_r, p)) for p in prfs]
rus = [float(radar.unambiguous_range(p)) for p in prfs]
cand = [[a + k * ru for k in range(4)] for a, ru in zip(apps, rus)]
for p, c_list in zip(prfs, cand):
    print(f"  PRF {p:6.0f} Hz candidates (km): " + ", ".join(f"{x / 1e3:8.3f}" for x in c_list))
best = min(((abs(x - y), x, y) for x in cand[0] for y in cand[1]))
print(f"  the only candidates that agree: {best[1] / 1e3:.3f} km and {best[2] / 1e3:.3f} km")
ru_pair = C / (2 * 100.0)
print(f"  the pair repeats only after c/(2 x 100 Hz) = {ru_pair / 1e3:.2f} km "
      f"(= {ru_pair / rus[0]:.0f} R_u(1 kHz) = {ru_pair / rus[1]:.0f} R_u(1.1 kHz))")
CHECK_CLOSE(best[1], true_r, 1e-9, "unfolded range 160 km (PRF 1)")
CHECK_CLOSE(best[2], true_r, 1e-9, "unfolded range 160 km (PRF 2)")
# The next coincidence: a target at 160 km + ru_pair gives the same apparent ranges.
CHECK_CLOSE(float(radar.apparent_range(true_r + ru_pair, 1e3)), apps[0], 1e-9, "repeat after 1498.96 km (1)")
CHECK_CLOSE(float(radar.apparent_range(true_r + ru_pair, 1.1e3)), apps[1], 1e-9, "repeat after 1498.96 km (2)")
grid = np.arange(1, 2000) * 1e3                      # every km up to 2000 km
pairs = {(round(float(radar.apparent_range(g, 1e3)) / 10), round(float(radar.apparent_range(g, 1.1e3)) / 10))
         for g in grid[grid < ru_pair]}
CHECK(len(pairs) == int((grid < ru_pair).sum()), "no two ranges below 1498.96 km share both apparent ranges")
CHECK_CLOSE(ru_pair / 1e3, 1498.96229, 1e-9, "1498.96 km")

# ============================================================================
# 1.2 Range resolution and bandwidth
# ============================================================================
example("1.9", "Two equal echoes through the matched filter")
print("     d   spacing    peaks   output between them (re a single echo's peak)")
results = {}
for d in (5, 10, 15, 20):
    r1 = 30e3
    r2 = r1 + d * bin_m
    dd = radar.simulate_pulse_echoes([r1, r2], [1.0, 1.0], prf, tau, fs, n_pulses=1)[0]
    y = np.abs(radar.fft_correlate(dd, pulse)[len(pulse) - 1:])
    i0 = int(np.argmax(y > 0.5))                      # first nonzero output: start of echo 1 - 9
    k1 = i0 + 9                                       # matched peak of echo 1
    k2 = k1 + d
    pk = plateau_peaks(np.concatenate([[0], y[k1 - 12:k2 + 13], [0]]))
    mid = y[k1 + d // 2] if d % 2 == 0 else 0.5 * (y[k1 + d // 2] + y[k1 + d // 2 + 1])
    top = y[k1:k2 + 1]
    results[d] = (pk, top.min(), top.max())
    shape = ("flat top" if np.ptp(top) < 1e-9 else "zero midway" if top.min() < 1e-9
             else f"dip to {20 * math.log10(top.min() / top.max()):+.2f} dB")
    print(f"    {d:2d}   {d * bin_m:6.1f} m   {pk:3d}      max {top.max() / 10:.2f}, "
          f"min {top.min() / 10:.2f}  ({shape})")
CHECK(results[5][0] == 1 and abs(results[5][1] - 15) < 1e-9 and abs(results[5][2] - 15) < 1e-9,
      "d = 5: one flat top of height 2N - d = 15")
CHECK(results[10][0] == 1 and abs(results[10][1] - 10) < 1e-9 and abs(results[10][2] - 10) < 1e-9, "d = 10: flat top at N = 10")
CHECK(results[15][0] == 2 and abs(results[15][1] - 5) < 1e-9, "d = 15: two peaks, dip to 2N - d = 5")
CHECK(results[20][0] == 2 and abs(results[20][1]) < 1e-9, "d = 20: two peaks, zero between")
CHECK_CLOSE(20 * math.log10(results[15][1] / 10), -20 * math.log10(2), 1e-9, "dip -6.02 dB")

example("1.10", "Sampling is not resolution: the straddle")
fs_list = [10e6, 2e6, 1e6]
print("  worst-case straddle loss 20 log10(1 - dt/(2 tau)), tau = 1 us:")
for f_s in fs_list:
    dt = 1 / f_s
    loss = 20 * math.log10(1 - dt / (2 * tau))
    print(f"    fs = {f_s / 1e6:4.0f} MHz: bin {C / (2 * f_s):7.2f} m, worst-case loss {loss:+.2f} dB")
    # the same number from a finely sampled triangle
    u = np.linspace(-tau, tau, 200001)
    tri = 1 - np.abs(u) / tau
    CHECK_CLOSE(20 * math.log10(np.interp(dt / 2, u, tri)), loss, 1e-6, "triangle sampled half a bin off")
CHECK_CLOSE(20 * math.log10(0.95), -0.4455, 1e-3, "-0.45 dB at 10 MHz")
CHECK_CLOSE(20 * math.log10(0.5), -6.0206, 1e-4, "-6.02 dB at 1 MHz")
CHECK_CLOSE(10 ** (20 * math.log10(0.5) / 40), 0.7071, 1e-4, "6.02 dB costs 29 % of R_max")

example("1.11", "The spectrum of a rectangular pulse")
nfs = 1000e6                                           # 1 ns samples
n_tau = int(round(tau * nfs))
n_fft = 1 << 22
spec = np.abs(np.fft.fft(np.ones(n_tau), n_fft))
f_axis = np.fft.fftfreq(n_fft, 1 / nfs)
pos = f_axis >= 0
fpos, spos = f_axis[pos], spec[pos] / spec[0]
first_null = fpos[np.argmax(np.diff(spos) > 0)]       # first local minimum
half = fpos[np.argmax(spos < 1 / math.sqrt(2))]
print(f"  tau = 1 us sampled every 1 ns, FFT of {n_fft} points:")
print(f"    first spectral null at {first_null / 1e6:.4f} MHz (1/tau = 1 MHz)")
print(f"    3-dB (half-power) bandwidth, two-sided: {2 * half / 1e6:.4f} MHz (0.886/tau)")
x = bisect(lambda v: math.sin(math.pi * v) / (math.pi * v) - 1 / math.sqrt(2), 0.1, 0.9)
print(f"    from sinc(f tau) = 1/sqrt 2 by bisection: two-sided {2 * x:.4f}/tau")
CHECK(abs(first_null - 1e6) <= nfs / n_fft, "first null at 1/tau to one FFT bin")
CHECK_CLOSE(nfs / n_fft, 238.4, 1e-3, "FFT bin 238 Hz")
CHECK_CLOSE(2 * half / 1e6, 2 * x, 1e-3, "3-dB width from the FFT = 0.886/tau")
CHECK_CLOSE(2 * x, 0.8859, 1e-3, "0.886")

example("1.12", "Resolution set by bandwidth, for four radars")
for name, b in [("S-band surveillance, 1 us pulse", 1e6),
                ("airport approach radar, 1 MHz", 1e6),
                ("X-band SAR, 300 MHz chirp", 300e6),
                ("77 GHz automotive, 1 GHz sweep", 1e9),
                ("77 GHz automotive, 4 GHz sweep", 4e9)]:
    dr = float(radar.pulse_range_resolution(1 / b))
    print(f"  {name:34s} B = {b / 1e6:6.0f} MHz   c/(2B) = {dr:9.4f} m")
    CHECK_CLOSE(dr, C / (2 * b), 1e-12, "c/(2B)")
CHECK_CLOSE(C / 2 / 300e6, 0.4997, 1e-3, "0.50 m")
CHECK_CLOSE(C / 2 / 4e9, 0.03747, 1e-3, "3.7 cm")

example("1.13", "Same energy, different pulses")
for pt, tau_i in [(1e6, 1e-6), (10e3, 100e-6)]:
    e = pt * tau_i
    snr = float(radar.db10(radar.radar_equation_snr(**dict(SBAND, peak_power=pt, bandwidth=1 / tau_i),
                                                     target_range=100e3)))
    res = float(radar.pulse_range_resolution(tau_i))
    print(f"  P_t = {pt / 1e3:6.0f} kW, tau = {tau_i * 1e6:5.0f} us (B = 1/tau): E = {e:.2f} J, "
          f"SNR at 100 km {snr:.2f} dB, resolution {res:8.1f} m")
    CHECK_CLOSE(snr, 10 * math.log10(snr_by_hand(pt, 40, 3e9, 1, 100e3, 1 / tau_i, 3, 6)), 1e-9,
                "SNR by hand")
    CHECK_CLOSE(snr, 21.99288, 1e-6, "same energy, same SNR")
CHECK_CLOSE(float(radar.pulse_range_resolution(100e-6)), 14989.6229, 1e-9, "15 km resolution")

example("1.14", "A chirp squeezed into a click")
B, T = 1e6, 100e-6
fs_c = 10e6
t_c, s = radar.lfm_chirp(B, T, fs_c)
fi = radar.instantaneous_frequency(s, fs_c)
yc = radar.pulse_compress(s, s)
pk_t, w3, psl = radar.compressed_pulse_metrics(yc, fs_c)
print(f"  linear FM pulse: B = 1 MHz, T = 100 us, time-bandwidth product BT = {B * T:.0f}")
print(f"  instantaneous frequency sweeps {fi[0] / 1e3:+.1f} kHz -> {fi[-1] / 1e3:+.1f} kHz")
print(f"  compressed: peak |y| = {np.abs(yc).max():.1f} (= number of samples), 3-dB width "
      f"{w3 * 1e6:.3f} us, i.e. {C * w3 / 2:.1f} m")
CHECK_CLOSE(fi[0], -B / 2, 0.01, "sweep starts at -B/2")
CHECK_CLOSE(fi[-1], B / 2, 0.01, "sweep ends at +B/2")
CHECK_CLOSE(np.abs(yc).max(), len(s), 1e-9, "peak = energy = number of samples")
CHECK_CLOSE(w3 * B, 0.886, 0.01, "3-dB width ~ 0.886/B")
CHECK_CLOSE(C * w3 / 2, 0.886 * C / (2 * B), 0.01, "132.6 m = 0.886 c/(2B)")

# ============================================================================
# 1.3 The radar equation
# ============================================================================
example("1.15", "Power density at the target")
g = 1e4
s_iso = 1e6 / (4 * math.pi * 100e3 ** 2)
s_tgt = s_iso * g
print(f"  P_t = 1 MW, R = 100 km: isotropic density P_t/(4 pi R^2) = {s_iso * 1e6:.4f} uW/m^2")
print(f"  with G = 40 dBi on the axis: {s_tgt * 1e3:.4f} mW/m^2 "
      f"({10 * math.log10(s_tgt):.2f} dBW/m^2); sunlight is about 1361 W/m^2")
CHECK_CLOSE(s_tgt, 1e10 / (4 * math.pi * 1e10), 1e-15, "density 1/(4 pi) W/m^2")
CHECK_CLOSE(s_tgt * 1e3, 79.5775, 1e-6, "79.58 mW/m^2")

example("1.16", "The echo's power density back at the radar")
sigma = 1.0
p_scat = s_tgt * sigma
s_back = p_scat / (4 * math.pi * 100e3 ** 2)
print(f"  sigma = 1 m^2 intercepts and reradiates {p_scat * 1e3:.4f} mW")
print(f"  back at 100 km: {s_back:.4e} W/m^2 = P_t G sigma/((4 pi)^2 R^4)")
CHECK_CLOSE(s_back, 1e6 * g * sigma / ((4 * math.pi) ** 2 * 100e3 ** 4), 1e-25, "two spreadings")
CHECK_CLOSE(s_back * 1e13, 6.3326, 1e-4, "6.333e-13 W/m^2")

example("1.17", "Collecting the echo: effective aperture and received power")
ae = float(radar.effective_aperture(40.0, 3e9))
p_r = s_back * ae
p_r_formula = 1e6 * g * g * LAM_S ** 2 * sigma / ((4 * math.pi) ** 3 * 100e3 ** 4)
print(f"  A_e = G lambda^2/(4 pi) = {ae:.4f} m^2 (lambda = {LAM_S * 100:.4f} cm)")
print(f"  received power S = {p_r:.4e} W = {float(radar.watts_to_dbm(p_r)):.2f} dBm")
print(f"  transmitted {float(radar.watts_to_dbm(1e6)):.2f} dBm: the echo is "
      f"{float(radar.watts_to_dbm(1e6)) - float(radar.watts_to_dbm(p_r)):.2f} dB weaker")
CHECK_CLOSE(ae, g * LAM_S ** 2 / (4 * math.pi), 1e-12, "A_e by hand")
CHECK_CLOSE(p_r, p_r_formula, 1e-24, "density x A_e = P_t G^2 lam^2 sigma/((4 pi)^3 R^4)")
CHECK_CLOSE(float(radar.watts_to_dbm(p_r)), -82.98, 0.01, "-82.98 dBm")
CHECK_CLOSE(float(radar.watts_to_dbm(1e6)), 90.0, 1e-12, "1 MW = 90 dBm")

example("1.18", "Thermal noise kT0 B")
kt = KB * T0
n1 = float(radar.thermal_noise_power(1.0))
n_rx = float(radar.thermal_noise_power(1e6, 3.0))
print(f"  k T0 = {kt:.4e} W/Hz = {10 * math.log10(kt):.2f} dBW/Hz = {float(radar.watts_to_dbm(n1)):.2f} dBm/Hz")
print(f"  B = 1 MHz:            k T0 B   = {kt * 1e6:.4e} W = {10 * math.log10(kt * 1e6) + 30:.2f} dBm")
print(f"  with F = 3 dB:        k T0 B F = {n_rx:.4e} W = {float(radar.watts_to_dbm(n_rx)):.2f} dBm")
print(f"  rms noise voltage across 50 ohm in 1 MHz: {math.sqrt(kt * 1e6 * 50) * 1e6:.3f} uV")
CHECK_CLOSE(n1, kt, 1e-30, "thermal_noise_power(1 Hz) = k T0")
CHECK_CLOSE(math.sqrt(kt * 1e6 * 50) * 1e6, math.sqrt(1.380649e-23 * 290 * 5e7) * 1e6, 1e-12, "V = sqrt(k T0 B R)")
CHECK_CLOSE(math.sqrt(kt * 1e6 * 50) * 1e6, 0.4474, 1e-3, "0.447 uV")
CHECK_CLOSE(float(radar.watts_to_dbm(n1)), -173.975, 1e-3, "-173.98 dBm/Hz")
CHECK_CLOSE(n_rx, kt * 1e6 * 10 ** 0.3, 1e-27, "k T0 B F")
CHECK_CLOSE(float(radar.watts_to_dbm(n_rx)), -110.975, 1e-3, "-110.98 dBm")

example("1.19", "The single-pulse SNR from its pieces")
snr_pieces = p_r / (n_rx * 10 ** 0.6)
snr_mod = float(radar.radar_equation_snr(target_range=100e3, **SBAND))
print(f"  S = {float(radar.watts_to_dbm(p_r)):.2f} dBm, N = {float(radar.watts_to_dbm(n_rx)):.2f} dBm, L = 6 dB")
print(f"  SNR = S/(N L) = {snr_pieces:.3f} = {10 * math.log10(snr_pieces):.2f} dB;  "
      f"radar_equation_snr: {10 * math.log10(snr_mod):.2f} dB")
CHECK_CLOSE(snr_pieces, snr_mod, 1e-12, "pieces = module")
CHECK_CLOSE(10 * math.log10(snr_mod), 10 * math.log10(snr_by_hand(1e6, 40, 3e9, 1, 100e3, 1e6, 3, 6)),
            1e-12, "module = written out")
CHECK_CLOSE(10 * math.log10(snr_mod), 21.99, 0.005, "21.99 dB")

example("1.20", "Decibel conversions")
conv = [("1 MW in dBW", 10 * math.log10(1e6), 60.0),
        ("1 MW in dBm", float(radar.watts_to_dbm(1e6)), 90.0),
        ("lambda^2 at 3 GHz in dB m^2", 10 * math.log10(LAM_S ** 2), 20 * math.log10(LAM_S)),
        ("(4 pi)^3 in dB", 10 * math.log10((4 * math.pi) ** 3), 30 * math.log10(4 * math.pi)),
        ("power ratio 2", float(radar.db10(2.0)), 3.0103),
        ("voltage ratio 2 (power ratio 4)", float(radar.db20(2.0)), 6.0206)]
CHECK_CLOSE(10 * math.log10(1e-3), -30.0, 1e-12, "1 mW = -30 dBW")
CHECK_CLOSE(10 * math.log10(0.01), -20.0, 1e-12, "0.01 m^2 = -20 dBsm")
for name, v, want in conv:
    print(f"  {name:32s} {v:+9.2f}")
    CHECK_CLOSE(v, want, 1e-4, name)
CHECK_CLOSE(float(radar.dbm_to_watts(-82.98)), 5.0350e-12, 1e-4 * 5.0350e-12, "-82.98 dBm = 5.04 pW")
print(f"  and back: -82.98 dBm = {float(radar.dbm_to_watts(-82.98)):.3e} W, "
      f"21.99 dB = a power ratio of {float(radar.from_db10(21.99)):.1f}")
CHECK_CLOSE(float(radar.from_db10(21.99)), 158.1, 1e-3, "21.99 dB = 158.1")

example("1.21", "The link budget column")
rows = radar.radar_link_budget(target_range=100e3, **SBAND)
for name, val in rows:
    print(f"    {name:16s} {val:+9.2f}")
snr_db = sum(v for _, v in rows)
print(f"    {'SNR (dB)':16s} {snr_db:+9.2f}")
want_rows = [60.0, 80.0, 20 * math.log10(LAM_S), 0.0, -30 * math.log10(4 * math.pi), -200.0,
             -10 * math.log10(KB * T0), -60.0, -3.0, -6.0]
for (name, val), w in zip(rows, want_rows):
    CHECK_CLOSE(val, w, 1e-9, "row " + name)
CHECK_CLOSE(snr_db, 10 * math.log10(snr_by_hand(1e6, 40, 3e9, 1, 100e3, 1e6, 3, 6)), 1e-9,
            "column sum = 10 log10 of the linear equation")
SNR100 = snr_db

example("1.22", "The energy form for an automotive FMCW sensor")
auto = dict(peak_power=0.01, gain_db=20.0, frequency=77e9, rcs=10.0, noise_figure_db=12.0, losses_db=3.0)
t_chirp, n_chirp = 50e-6, 128
e_chirp = auto["peak_power"] * t_chirp
snr1 = float(radar.db10(radar.radar_equation_snr(**auto, bandwidth=1 / t_chirp, target_range=150.0)))
snrn = float(radar.db10(radar.radar_equation_snr(**auto, bandwidth=1 / (n_chirp * t_chirp), target_range=150.0)))
print(f"  77 GHz (lambda = {C / 77e9 * 1e3:.3f} mm), R = 150 m; one 50 us chirp carries E = {e_chirp * 1e9:.0f} nJ")
print(f"    one chirp   (B = 1/T = {1 / t_chirp / 1e3:.0f} kHz): SNR = {snr1:.2f} dB")
print(f"    128 chirps  (E x 128, +{10 * math.log10(n_chirp):.2f} dB): SNR = {snrn:.2f} dB")
lam_a = C / 77e9
by_hand = (e_chirp * 100 ** 2 * lam_a ** 2 * 10 / ((4 * math.pi) ** 3 * 150.0 ** 4 * KB * T0
                                                    * 10 ** 1.2 * 10 ** 0.3))
CHECK_CLOSE(snr1, 10 * math.log10(by_hand), 1e-9, "energy form E G^2 lam^2 sigma/((4pi)^3 R^4 k T0 F L)")
CHECK_CLOSE(snrn - snr1, 10 * math.log10(128), 1e-9, "128 chirps: +21.07 dB")

# ============================================================================
# 1.4 Detection range and its limits
# ============================================================================
example("1.23", "SNR against range: 40 dB per decade")
rs = np.array([10e3, 50e3, 100e3, 150e3, 200e3, 300e3, 1000e3])
snrs = radar.db10(radar.radar_equation_snr(target_range=rs, **SBAND))
for r, s_db in zip(rs, snrs):
    print(f"  R = {r / 1e3:6.0f} km   SNR = {s_db:+7.2f} dB")
loss2 = float(snrs[2] - snrs[4])
print(f"  doubling the range (100 -> 200 km) costs {loss2:.2f} dB; one decade costs "
      f"{float(snrs[0] - snrs[2]):.2f} dB")
print(f"  a one-way (R^-2) link would pay {20 * math.log10(2):.2f} dB per doubling")
for r, s_db in zip(rs, snrs):
    CHECK_CLOSE(float(s_db), SNR100 - 40 * math.log10(r / 100e3), 1e-9, "SNR(R) = SNR(100 km) - 40 log10(R/100 km)")
CHECK_CLOSE(loss2, 40 * math.log10(2), 1e-9, "12.04 dB")
CHECK_CLOSE(float(snrs[0] - snrs[2]), 40.0, 1e-9, "40 dB per decade")

example("1.24", "The maximum detection range")
pd_req = float(radar.required_snr_db(0.9, 1e-6))
req = 13.2
rmax = float(radar.max_detection_range(req, **SBAND))
root = bisect(lambda r: float(radar.db10(radar.radar_equation_snr(target_range=r, **SBAND))) - req, 1e3, 1e6)
print(f"  steady target, P_d = 0.9 at P_fa = 1e-6 needs {pd_req:.2f} dB (Chapter 4); the course uses {req} dB")
print(f"  closed form   R_max = {rmax / 1e3:.2f} km")
print(f"  R0 10^((SNR(R0) - 13.2)/40) with R0 = 100 km: {100 * 10 ** ((SNR100 - req) / 40):.2f} km")
print(f"  bisection on SNR(R) = 13.2 dB: {root / 1e3:.2f} km")
print(f"  unambiguous range at PRF 1 kHz: {RU / 1e3:.2f} km")
CHECK_CLOSE(rmax, 100e3 * 10 ** ((SNR100 - req) / 40), 1e-9, "R_max from the 100 km SNR")
CHECK_CLOSE(rmax, root, 1e-8, "R_max by bisection")
CHECK_CLOSE(rmax / 1e3, 165.89, 0.0001, "165.89 km")
CHECK_CLOSE(pd_req, 13.18, 0.001, "13.18 dB")
d_snr = float(radar.detection_probability(radar.from_db10(req), 1e-6))
print(f"  at exactly 13.2 dB the module's detection_probability gives P_d = {d_snr:.4f}")
CHECK(0.9 < d_snr < 0.903, "13.2 dB gives P_d slightly above 0.9")

example("1.25", "What each change buys")
base = rmax
changes = [("baseline", {}),
           ("peak power x 2 (+3.01 dB)", dict(peak_power=2e6)),
           ("peak power x 16 (+12.04 dB)", dict(peak_power=16e6)),
           ("gain +3.01 dB (dish area x 2)", dict(gain_db=40 + 10 * math.log10(2))),
           ("gain +6.02 dB (dish diameter x 2)", dict(gain_db=40 + 20 * math.log10(2))),
           ("noise figure 3 dB -> 1 dB", dict(noise_figure_db=1.0)),
           ("target 0.1 m^2 (-10 dBsm)", dict(rcs=0.1)),
           ("bandwidth / 10 (tau = 10 us)", dict(bandwidth=1e5))]
want_ratio = [1.0, 2 ** 0.25, 2.0, 2 ** 0.5, 2.0, 10 ** (2 / 40), 10 ** -0.25, 10 ** 0.25]
for (name, ch), w in zip(changes, want_ratio):
    r = float(radar.max_detection_range(req, **dict(SBAND, **ch)))
    print(f"  {name:36s} R_max = {r / 1e3:7.2f} km  (x {r / base:.4f})")
    CHECK_CLOSE(r / base, w, 1e-12, name)

example("1.26", "Frequency at fixed dish and at fixed gain")
eta = 0.6
d_dish = LAM_S / math.pi * math.sqrt(1e4 / eta)
g_check = float(radar.gain_from_aperture(eta * math.pi * d_dish ** 2 / 4, 3e9))
print(f"  40 dBi at 3 GHz with aperture efficiency 0.6 needs a dish of D = {d_dish:.3f} m "
      f"(gain_from_aperture: {10 * math.log10(g_check):.2f} dBi)")
CHECK_CLOSE(10 * math.log10(g_check), 40.0, 1e-9, "D gives 40 dBi")
for f_new in (1e9, 10e9):
    g_fixed_dish = 40 + 20 * math.log10(f_new / 3e9)
    r_dish = float(radar.max_detection_range(req, **dict(SBAND, frequency=f_new, gain_db=g_fixed_dish)))
    r_gain = float(radar.max_detection_range(req, **dict(SBAND, frequency=f_new)))
    print(f"  {f_new / 1e9:4.0f} GHz: same dish (G = {g_fixed_dish:.2f} dBi) R_max = {r_dish / 1e3:7.2f} km;"
          f"  same gain R_max = {r_gain / 1e3:7.2f} km")
    CHECK_CLOSE(r_dish / rmax, math.sqrt(f_new / 3e9), 1e-12, "fixed dish: R ~ f^(1/2)")
    CHECK_CLOSE(r_gain / rmax, math.sqrt(3e9 / f_new), 1e-12, "fixed gain: R ~ f^(-1/2)")

example("1.27", "Detected but misplaced: the apparent RCS")
r_app = found[2][0][0]
sig_app = 1.0 * ratio * (r_app / 60e3) ** 4
print(f"  a 1 m^2 target at 160 km appears at {r_app / 1e3:.3f} km; read there, its echo implies")
print(f"  sigma_app = sigma (R_app/R)^4 = {sig_app:.3e} m^2 = {10 * math.log10(sig_app):.2f} dBsm")
prf_match = C / (2 * rmax)
print(f"  the PRF whose R_u equals R_max: {prf_match:.1f} Hz")
snr_true = float(radar.db10(radar.radar_equation_snr(**SBAND, target_range=160e3)))
snr_app = float(radar.db10(radar.radar_equation_snr(**dict(SBAND, rcs=sig_app), target_range=r_app)))
CHECK_CLOSE(snr_app, snr_true, 1e-9, "sigma_app at R_app gives the SNR of 1 m^2 at 160 km")
CHECK_CLOSE(10 * math.log10(sig_app), 40 * math.log10((160e3 - RU) / 160e3), 0.01,
            "sigma_app = (R_app/R)^4 to the bin quantization")
CHECK_CLOSE(10 * math.log10(sig_app), -47.99, 0.005, "-47.99 dBsm")
CHECK_CLOSE(float(radar.unambiguous_range(prf_match)), rmax, 1e-9, "R_u(PRF) = R_max")

example("1.28", "What the single-pulse equation leaves out")
for n in (1, 10, 100):
    r = float(radar.max_detection_range(req - 10 * math.log10(n), **SBAND))
    print(f"  {n:3d} pulses added coherently (+{10 * math.log10(n):5.2f} dB): R_max = {r / 1e3:7.2f} km")
    CHECK_CLOSE(r / rmax, n ** 0.25, 1e-12, "R_max x n^(1/4)")
r_att = radar.max_detection_range_attenuated(req, 0.01, **SBAND)
loss_att = float(radar.two_way_atmospheric_loss_db(r_att, 0.01))
print(f"  atmosphere 0.01 dB/km one way (Chapter 2): R_max = {r_att / 1e3:.2f} km "
      f"(two-way loss {loss_att:.2f} dB)")
r_att2 = bisect(lambda r: float(radar.db10(radar.radar_equation_snr(target_range=r, **SBAND)))
                - 2 * 0.01 * r / 1e3 - req, 1e3, rmax)
CHECK_CLOSE(r_att, r_att2, 1e-8, "attenuated R_max by bisection")
CHECK_CLOSE(r_att / 1e3, 141.03, 0.0001, "141.03 km")

# ============================================================================
# Exercise answers (checked, not quoted in the chapter)
# ============================================================================
print("\n--- Exercise answers")
# 1.1 Moon
t_moon = 2 * 384400e3 / C
print(f"  1.1  Moon at 384400 km: round trip {t_moon:.4f} s")
CHECK_CLOSE(float(radar.delay_from_range(384400e3)), t_moon, 1e-12, "moon delay")
CHECK_CLOSE(t_moon, 2.5644, 1e-4, "2.564 s")
# 1.2 timing for 1 m
dt1 = float(radar.delay_from_range(1.0))
print(f"  1.2  1 m of range = {dt1 * 1e9:.3f} ns of delay; 10 cm = {dt1 * 1e8:.4f} ns")
CHECK_CLOSE(dt1 * 1e9, 6.671, 1e-3, "6.671 ns")
CHECK_CLOSE(dt1 * 1e8, 0.6671, 1e-3, "0.6671 ns")
# 1.4 duty
print(f"  1.4  25 kW, 20 us, 2 kHz: duty {20e-6 * 2e3:.2f}, P_avg {25e3 * 20e-6 * 2e3 / 1e3:.1f} kW, "
      f"E {25e3 * 20e-6:.2f} J ({10 * math.log10(0.5 / 1.0):.2f} dB re 1 J)")
CHECK_CLOSE(20e-6 * 2e3, 0.04, 1e-12, "duty 0.04")
CHECK_CLOSE(25e3 * 20e-6 * 2e3, 1000.0, 1e-12, "1 kW")
CHECK_CLOSE(25e3 * 20e-6, 0.5, 1e-12, "0.5 J")
# 1.5 minimum range
rmin = float(radar.range_from_delay(10e-6 + 2e-6))
print(f"  1.5  tau = 10 us plus 2 us recovery: minimum range {rmin:.1f} m")
CHECK_CLOSE(rmin, 1798.8, 1e-4, "1798.8 m")
# 1.6 sample rate for 5 m bins
fs5 = C / (2 * 5.0)
print(f"  1.6  5 m bins need fs = {fs5 / 1e6:.2f} MHz, {math.floor(fs5 * 1e-3)} samples per 1 ms PRI")
CHECK_CLOSE(fs5 / 1e6, 29.979, 1e-4, "29.98 MHz")
CHECK(math.floor(fs5 * 1e-3) == 29979, "29979 samples")
# 1.7 phase change for 1 cm closer
dphi = 4 * math.pi * 0.01 / LAM_S
z0 = np.exp(-4j * math.pi * 60e3 / LAM_S)
z1 = np.exp(-4j * math.pi * (60e3 - 0.01) / LAM_S)
print(f"  1.7  1 cm closer at 3 GHz: phase change {np.angle(z1 / z0):+.4f} rad = {math.degrees(np.angle(z1 / z0)):+.2f} deg")
CHECK_CLOSE(np.angle(z1 / z0), dphi, 1e-9, "phase advance 4 pi dR/lambda")
CHECK_CLOSE(dphi, 1.2575, 1e-4, "1.2575 rad")
CHECK_CLOSE(math.degrees(dphi), 72.05, 1e-4, "72.05 deg")
# 1.8 PRF for 300 km
prf_300 = 1.0 / float(radar.delay_from_range(300e3))
print(f"  1.8  R_u = 300 km needs PRF <= {prf_300:.2f} Hz")
CHECK_CLOSE(prf_300, C / 600e3, 1e-9, "PRF = c/(2 R_u)")
CHECK_CLOSE(prf_300, 499.65, 1e-5, "499.65 Hz")
# 1.9 airport radar
prf_asr = C / (2 * 60 * 1852.0)
print(f"  1.9  60 nmi unambiguous needs PRF <= {prf_asr:.1f} Hz")
CHECK_CLOSE(float(radar.unambiguous_range(prf_asr)), 111120.0, 1e-12, "R_u = 60 nmi")
CHECK_CLOSE(prf_asr, 1349.0, 1e-4, "1349 Hz")
# 1.10 Doppler trade
fd = float(radar.doppler_shift(300.0, 3e9))
prf_d = 2 * fd
print(f"  1.10 300 m/s closing at 3 GHz: f_D = {fd:.1f} Hz; unambiguous Doppler needs PRF >= {prf_d / 1e3:.2f} kHz,"
      f" R_u = {float(radar.unambiguous_range(prf_d)) / 1e3:.2f} km")
CHECK_CLOSE(fd, 2 * 300 / LAM_S, 1e-9, "f_D = 2v/lambda")
CHECK_CLOSE(fd, 6004.2, 1e-5, "6004.2 Hz")
CHECK_CLOSE(float(radar.unambiguous_range(prf_d)) / 1e3, 12.48, 1e-3, "12.48 km")
# 1.11 SAR pulses in flight
td = float(radar.delay_from_range(700e3))
nflight = td * 5e3
app_sar = float(radar.apparent_range(700e3, 5e3))
print(f"  1.11 700 km at PRF 5 kHz: {nflight:.2f} PRIs -> {math.floor(nflight)} pulses in flight, "
      f"apparent range {app_sar / 1e3:.3f} km")
CHECK(math.floor(nflight) == 23, "23 pulses in flight")
CHECK_CLOSE(nflight, 23.35, 1e-3, "23.35 PRIs")
CHECK_CLOSE(app_sar, 700e3 - 23 * C / 1e4, 1e-6, "apparent = R - 23 R_u")
CHECK_CLOSE(app_sar / 1e3, 10.477, 1e-4, "10.477 km")
# 1.12 triangle half-power width
kh = 1 - 1 / math.sqrt(2)
tri = np.correlate(np.ones(1000), np.ones(1000), "full")
w_num = np.count_nonzero(tri >= tri.max() / math.sqrt(2)) / 1000
print(f"  1.12 triangle: half-power half-width {kh:.3f} N, full width {2 * kh:.3f} N (sampled, N = 1000: {w_num:.3f} N)")
CHECK_CLOSE(w_num, 2 * kh, 2e-3, "half-power width 0.586 N")
CHECK(np.allclose(tri, 1000 - np.abs(np.arange(-999, 1000))), "correlation of a rect pulse = N - |k|")
# 1.13 anti-phase echoes
dd = radar.simulate_pulse_echoes([30e3, 30e3 + 5 * bin_m], [1.0, -1.0], prf, tau, fs, n_pulses=1)[0]
yc = radar.fft_correlate(dd, pulse)[len(pulse) - 1:]
y = np.abs(yc)
k1 = int(np.argmax(y > 0.5)) + 9
mid = abs(yc[k1 + 2] + yc[k1 + 3]) / 2                # midway is k1 + 2.5: interpolate
print(f"  1.13 anti-phase echoes 75 m apart: max |y| = {y.max():.1f}, |y| midway = {mid:.1f}"
      f" (single echo 10)")
CHECK_CLOSE(y.max(), 5.0, 1e-9, "anti-phase plateau d = 5")
CHECK_CLOSE(mid, 0.0, 1e-9, "zero midway")
CHECK_CLOSE(yc[k1].real, 5.0, 1e-9, "+d at the first peak")
CHECK_CLOSE(yc[k1 + 5].real, -5.0, 1e-9, "-d at the second peak")
# 1.14 bandwidth for 15 cm
b15 = C / (2 * 0.15)
print(f"  1.14 15 cm resolution needs B = {b15 / 1e6:.1f} MHz, tau = 1/B = {1e9 / b15:.2f} ns")
CHECK_CLOSE(b15 / 1e6, 999.3, 1e-4, "999.3 MHz")
# 1.15 half-power point of sinc
print(f"  1.15 sinc(x) = 1/sqrt 2 at x = {x:.3f}; 20 log10(1/sqrt 2) = {20 * math.log10(1 / math.sqrt(2)):.2f} dB")
CHECK_CLOSE(x, 0.443, 1e-3, "x = 0.443")
CHECK_CLOSE(20 * math.log10(1 / math.sqrt(2)), -3.01, 1e-3, "-3.01 dB")
# 1.16 chirp
print(f"  1.16 tau = 100 us chirp, B = 1 MHz: compression ratio {100e-6 * 1e6:.0f}, blind zone "
      f"{float(radar.pulse_range_resolution(100e-6)) / 1e3:.2f} km")
CHECK_CLOSE(float(radar.pulse_range_resolution(100e-6)) / 1e3, 14.99, 1e-3, "14.99 km")
# 1.18 sphere
a1 = math.sqrt(1 / math.pi)
ka = 2 * math.pi * a1 / LAM_S
s_mie = float(radar.sphere_rcs(a1, 3e9))
print(f"  1.18 sphere of 1 m^2 optical RCS: radius {a1:.4f} m, ka = {ka:.1f}; exact Mie RCS at 3 GHz "
      f"{s_mie:.4f} m^2 ({100 * (1 - s_mie):.1f} % below pi a^2)")
CHECK_CLOSE(a1, 0.5642, 1e-4, "0.5642 m")
CHECK_CLOSE(ka, 35.5, 1e-3, "ka = 35.5")
CHECK_CLOSE(s_mie, 0.9884, 1e-4, "0.9884 m^2")
# 1.20 received power at 160 km
p160 = float(radar.watts_to_dbm(p_r * (100 / 160) ** 4))
print(f"  1.20 received power at 160 km: {p160:.2f} dBm (40 log10 1.6 = {40 * math.log10(1.6):.2f} dB)")
CHECK_CLOSE(p160, float(radar.watts_to_dbm(p_r)) - 40 * math.log10(1.6), 1e-9, "R^-4 scaling")
CHECK_CLOSE(p160, -91.15, 1e-4, "-91.15 dBm")
# 1.21 noise temperature
te = float(radar.noise_temperature(3.0))
print(f"  1.21 F = 3 dB: T_e = {te:.2f} K; noise in 100 kHz with F = 3 dB: "
      f"{float(radar.watts_to_dbm(radar.thermal_noise_power(1e5, 3.0))):.2f} dBm")
CHECK_CLOSE(te, 290 * (10 ** 0.3 - 1), 1e-9, "T_e")
CHECK_CLOSE(te, 288.63, 2e-5, "288.63 K")
CHECK_CLOSE(float(radar.watts_to_dbm(radar.thermal_noise_power(1e5, 3.0))), -120.975, 1e-3, "-120.98 dBm")
# 1.23 budget at 150 km
s150 = sum(v for _, v in radar.radar_link_budget(target_range=150e3, **SBAND))
print(f"  1.23 budget at 150 km: -R^4 row {-40 * math.log10(150e3):.2f}, SNR {s150:.2f} dB")
CHECK_CLOSE(s150, SNR100 - 40 * math.log10(1.5), 1e-9, "SNR(150 km)")
CHECK_CLOSE(s150, 14.95, 3e-4, "14.95 dB")
CHECK_CLOSE(-40 * math.log10(150e3), -207.04, 1e-4, "-207.04 dB")
# 1.24 energy form
s_e = float(radar.db10(radar.radar_equation_snr(**dict(SBAND, peak_power=1e5, bandwidth=1e5), target_range=100e3)))
print(f"  1.24 100 kW x 10 us (E = 1 J, B = 100 kHz): SNR at 100 km {s_e:.2f} dB")
CHECK_CLOSE(s_e, SNR100, 1e-9, "same energy, same SNR")
# 1.25 ideal receiver noise in 1 kHz
n1k = float(radar.watts_to_dbm(radar.thermal_noise_power(1e3)))
print(f"  1.25 ideal receiver in 1 kHz: {n1k:.2f} dBm")
CHECK_CLOSE(n1k, -143.98, 1e-4, "-143.98 dBm")
# 1.26 SNR = 0 dB range; P_d = 0.5
r0db = float(radar.max_detection_range(0.0, **SBAND))
req05 = radar.required_snr_db(0.5, 1e-6)
r05 = float(radar.max_detection_range(req05, **SBAND))
print(f"  1.26 SNR = 0 dB at {r0db / 1e3:.1f} km; P_d = 0.5 needs {req05:.2f} dB, "
      f"R = {r05 / 1e3:.2f} km (x {r05 / rmax:.3f})")
CHECK_CLOSE(r0db, 100e3 * 10 ** (SNR100 / 40), 1e-9, "0 dB range")
CHECK_CLOSE(r0db / 1e3, 354.7, 1e-3, "354.7 km")
CHECK_CLOSE(req05, 11.24, 1e-3, "11.24 dB")
CHECK_CLOSE(r05 / 1e3, 185.68, 0.0001, "185.68 km")
CHECK_CLOSE(r05 / rmax, 1.12, 0.01, "12 % more range")
# 1.28 / 1.29: THEORY's exercises 2 and 3
r_big = float(radar.max_detection_range(req, **dict(SBAND, gain_db=40 + 20 * math.log10(2))))
r_long = float(radar.max_detection_range(req, **dict(SBAND, bandwidth=1e5)))
print(f"  1.28 dish x 2: R_max = {r_big / 1e3:.2f} km = {r_big / rmax:.4f} x")
print(f"  1.29 tau = 10 us, B = 100 kHz: R_max = {r_long / 1e3:.2f} km, resolution "
      f"{float(radar.pulse_range_resolution(10e-6)):.1f} m")
CHECK_CLOSE(r_big / rmax, 2.0, 1e-12, "R_max ~ D")
CHECK_CLOSE(r_big / 1e3, 331.78, 0.0001, "331.78 km")
CHECK_CLOSE(r_long / 1e3, 295.00, 0.0001, "295.00 km")
CHECK_CLOSE(float(radar.pulse_range_resolution(10e-6)), 1498.96, 1e-5, "1499.0 m")
# 1.30 power x 2 against noise figure -2 dB
print(f"  1.30 power x 2: x {2 ** 0.25:.3f}; noise figure -2 dB: x {10 ** (2 / 40):.3f}")
CHECK_CLOSE(2 ** 0.25, 1.189, 1e-3, "1.189")
CHECK_CLOSE(10 ** (2 / 40), 1.122, 1e-3, "1.122")
# 1.31 integration for 300 km
n300 = (300e3 / rmax) ** 4
print(f"  1.31 to reach 300 km by coherent integration: n >= {n300:.2f} -> {math.ceil(n300)} pulses")
CHECK_CLOSE(n300, 10.70, 1e-3, "10.70")
CHECK(math.ceil(n300) == 11, "11 pulses")
CHECK(float(radar.max_detection_range(req - 10 * math.log10(11), **SBAND)) >= 300e3, "11 pulses reach 300 km")
# 1.32 jammer: echo/jamming ~ R^-2, 6 dB per halving
print(f"  1.32 echo-to-jamming ratio ~ R^-2: {20 * math.log10(2):.2f} dB per halving of range")

# ---------------------------------------------------------------------------
# Other numbers the text states
# ---------------------------------------------------------------------------
print("\n--- Other numbers in the text")
print(f"  echo/transmit {float(radar.watts_to_dbm(1e6)) - float(radar.watts_to_dbm(p_r)):.2f} dB "
      f"= factor {1e6 / p_r:.2e}; S - kT0B = {float(radar.watts_to_dbm(p_r)) - (10 * math.log10(kt * 1e6) + 30):.2f} dB, "
      f"S - kT0BF = {float(radar.watts_to_dbm(p_r)) - float(radar.watts_to_dbm(n_rx)):.2f} dB")
CHECK_CLOSE(1e6 / p_r, 1.99e17, 1e-2, "2e17")
CHECK_CLOSE(float(radar.watts_to_dbm(p_r)) - (10 * math.log10(kt * 1e6) + 30), 31.0, 1e-3, "31 dB above kT0B")
CHECK_CLOSE(float(radar.watts_to_dbm(p_r)) - float(radar.watts_to_dbm(n_rx)), 27.99, 2e-4, "27.99 dB above kT0BF")
print(f"  sunlight / beam density: {1361 / s_tgt:.0f}")
CHECK_CLOSE(1361 / s_tgt, 17100, 0.01, "about seventeen thousand")
snr_small = float(radar.db10(radar.radar_equation_snr(**dict(SBAND, rcs=0.01), target_range=100e3)))
print(f"  0.01 m^2 at 100 km: {snr_small:.2f} dB")
CHECK_CLOSE(snr_small, 1.99, 0.005, "1.99 dB")
print(f"  automotive: power ratio {1e6 / 0.01:.0e}, range ratio {100e3 / 150:.1f}, R^4 ratio {(100e3 / 150) ** 4:.2e}")
CHECK_CLOSE((100e3 / 150) ** 4, 2e11, 0.02, "2e11")
print(f"  1.58 = 10^0.2 = {10 ** 0.2:.3f}; 10^0.25 = {10 ** 0.25:.3f}; 100^0.25 R_max = {rmax * 100 ** 0.25 / 1e3:.2f} km")
CHECK_CLOSE(10 ** 0.2, 1.585, 1e-3, "58 % more power")
CHECK_CLOSE(rmax * 100 ** 0.25 / 1e3, 524.59, 1e-5, "100 m^2 seen at 524.59 km")
print(f"  10 GHz dish for 40 dBi: {d_dish * 0.3:.2f} m; sqrt(10/3) = {math.sqrt(10 / 3):.2f}, sqrt(3/10) = {math.sqrt(0.3):.2f}")
CHECK_CLOSE(d_dish * 0.3, 1.232, 1e-3, "1.2 m")
print(f"  attenuation: R_max ratio {r_att / rmax:.3f}")
CHECK_CLOSE(r_att / rmax, 0.850, 1e-3, "15 % shorter")
print(f"  folded echo: pulse 0 from 160 km arrives after {float(radar.delay_from_range(160e3)) * 1e6:.0f} us, "
      f"{(float(radar.delay_from_range(160e3)) - 1e-3) * 1e6:.1f} us into PRI 1")
CHECK_CLOSE(float(radar.delay_from_range(160e3)) * 1e6, 1067.3, 1e-4, "1067 us")
CHECK_CLOSE((float(radar.delay_from_range(160e3)) - 1e-3) * 1e6, 67.4, 2e-3, "67.4 us")
print(f"  straddle: 6.02 dB costs {100 * (1 - 10 ** (-6.0206 / 40)):.0f} % of R_max")
CHECK_CLOSE(1 - 10 ** (-6.0206 / 40), 0.293, 1e-3, "29 %")

sys.exit(book_finish(1))
