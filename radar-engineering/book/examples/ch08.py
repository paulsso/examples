#!/usr/bin/env python3
"""Chapter 8 — Doppler Processing: the book's worked examples, self-checking.

Every number the chapter states is printed here and checked against an
independent value: a hand formula, a closed form, a second method or a
seeded Monte Carlo. Run: make book-check CH=8 (from radar-engineering/).
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import radar

C = radar.C_LIGHT
F0 = 10e9                       # X band, the chapter's default carrier
LAM = C / F0                    # 2.9979 cm


def db10(x):
    return 10.0 * math.log10(x)


def first_version_mti_improvement_factor(n_pulses, sigma_f, prf):
    """The course's first version of radar.mti_improvement_factor, copied
    verbatim (module functions called through radar.): it forms wᵀRw
    directly, which cancels catastrophically for very narrow clutter
    (Exercise 8.10). radar.py now sums that case as a series."""
    w = radar.mti_weights(n_pulses)
    lag = (np.arange(n_pulses)[:, None] - np.arange(n_pulses)[None, :]) / prf
    r = radar.gaussian_clutter_correlation(lag, sigma_f)
    return float(np.sum(w ** 2) / (w @ r @ w))


def db20(x):
    return 20.0 * math.log10(abs(x))


def vel(f_hz, lam=LAM):
    """Radial velocity (m/s) of a Doppler shift (Hz): v = f λ/2."""
    return f_hz * lam / 2.0


def dirichlet(delta, n):
    """Σ_m e^{-i2π δ m/N}, m = 0 … N-1, for a frequency offset of δ bins (closed form)."""
    delta = np.asarray(delta, dtype=float)
    num = np.sin(np.pi * delta)
    den = n * np.sin(np.pi * delta / n)
    safe = np.where(np.abs(den) < 1e-300, 1.0, den)
    ratio = np.where(np.abs(den) < 1e-300, 1.0, num / safe) * n
    return np.exp(-1j * np.pi * delta * (n - 1) / n) * ratio


def window_response(delta, n, kind):
    """Closed-form DTFT of the rectangular or periodic Hann window, δ in bins."""
    if kind == "rect":
        return dirichlet(delta, n)
    return 0.5 * dirichlet(delta, n) - 0.25 * dirichlet(delta - 1, n) - 0.25 * dirichlet(delta + 1, n)


# =========================================================================
#  8.1 Doppler as a phase rate
# =========================================================================

example("8.1", "Doppler shifts of four radars")
cases = [("airport approach, S band", 2.8e9, 100.0),
         ("surveillance, S band", 3.0e9, 250.0),
         ("X band, car", 10e9, 30.0),
         ("automotive, 77 GHz", 77e9, 30.0)]
print("radar                       f (GHz)  lambda (cm)  v (m/s)   f_d (Hz)")
for name, f, v in cases:
    fd = float(radar.doppler_shift(v, f))
    print(f"{name:26s} {f / 1e9:7.1f}  {C / f * 100:10.4f}  {v:+7.1f}  {fd:+10.2f}")
    CHECK_CLOSE(fd, 2 * v * f / C, 1e-12, f"f_d = 2 v f / c for {name}")
per_mps = float(radar.doppler_shift(1.0, F0))
print(f"at 10 GHz: {per_mps:.3f} Hz per m/s; at 77 GHz: {float(radar.doppler_shift(1.0, 77e9)):.1f} Hz per m/s")
CHECK_CLOSE(per_mps, 2 / LAM, 1e-12, "Hz per m/s at 10 GHz = 2/lambda")
CHECK_CLOSE(float(radar.doppler_shift(30.0, F0)), 2001.3846, 1e-7, "30 m/s at 10 GHz: 2001.38 Hz")

example("8.2", "First-order and exact two-way Doppler")
print("v (m/s)      2v/lambda (Hz)   exact f((c+v)/(c-v) - 1) (Hz)   relative difference")
for v in (30.0, 300.0, 7500.0):
    first = float(radar.doppler_shift(v, F0))
    exact = F0 * 2 * v / (C - v)          # f((c + v)/(c - v) - 1) without the cancellation
    rel = (exact - first) / first
    print(f"{v:7.0f}   {first:15.4f}   {exact:29.4f}   {rel:.4e}")
    beta = v / C
    CHECK_CLOSE(rel / (beta / (1 - beta)), 1.0, 1e-6, f"relative difference = beta/(1 - beta) at {v} m/s")
    CHECK(rel < 3e-5, "first-order Doppler is good to 3e-5 even at orbital speed")

example("8.3", "Doppler within one pulse and from pulse to pulse")
fd30 = float(radar.doppler_shift(30.0, F0))
tau = 1e-6
cyc = fd30 * tau
mf_loss = db20(np.sinc(cyc))
print(f"f_d = {fd30:.2f} Hz; within a 1 us pulse: {cyc:.4f} cycles = {cyc * 360:.2f} degrees")
print(f"  matched-filter Doppler loss 20 log10 sinc(f_d tau) = {mf_loss:.2e} dB")
CHECK_CLOSE(cyc, 0.0020014, 1e-6, "cycles within a 1 us pulse")
CHECK_CLOSE(mf_loss, db20(1 - (math.pi * cyc) ** 2 / 6), 1e-9, "sinc loss vs series 1 - (pi x)^2/6")
for prf in (20e3, 1e3):
    x = radar.slow_time_samples(0.0, 30.0, F0, prf, 2)
    step = math.degrees(np.angle(x[1] * np.conj(x[0])))
    full = 360.0 * fd30 / prf
    print(f"  PRF {prf / 1e3:4.0f} kHz: phase advance per pulse {full:8.3f} degrees, seen as {step:7.3f} degrees")
    CHECK_CLOSE(step, (full + 180) % 360 - 180, 1e-9, f"seen phase step = 360 f_d/PRF mod 360 at {prf}")

example("8.4", "Recovering f_d from the slow-time phase")
prf = 20e3
x = radar.slow_time_samples(1000.0, 30.0, F0, prf, 64)
ph = np.degrees(np.angle(x[:4]))
print("first four echo phases (degrees): " + "  ".join(f"{p:+8.3f}" for p in ph))
steps = np.degrees(np.angle(x[1:] * np.conj(x[:-1])))
print(f"pulse-to-pulse advance: min {steps.min():.4f}, max {steps.max():.4f} degrees")
f_meas = np.angle(np.sum(x[1:] * np.conj(x[:-1]))) * prf / (2 * math.pi)
print(f"estimate PRF/(2 pi) arg sum x[m+1] x*[m] = {f_meas:.4f} Hz; 2v/lambda = {2 * 30 / LAM:.4f} Hz")
CHECK_CLOSE(f_meas, 2 * 30.0 * F0 / C, 1e-9, "phase-rate estimate equals 2 v / lambda")
CHECK_CLOSE(steps.max() - steps.min(), 0.0, 1e-6, "constant phase advance (to rounding of a 4e5 rad phase)")
CHECK_CLOSE(ph[0], math.degrees(math.remainder(-4 * math.pi * 1000.0 / LAM, 2 * math.pi)), 1e-6,
            "first phase = -4 pi R0 / lambda (wrapped)")

example("8.5", "Range walk during a CPI")
print("gate (m)   v (m/s)   CPI (ms)   motion (m)   fraction of a gate")
for gate, v, n, prf in [(15.0, 30.0, 64, 10e3), (15.0, 600.0, 64, 10e3), (0.15, 30.0, 64, 10e3)]:
    cpi = n / prf
    walk = v * cpi
    print(f"{gate:8.2f}   {v:7.0f}   {cpi * 1e3:8.1f}   {walk:10.3f}   {walk / gate:18.3f}")
    CHECK_CLOSE(walk, v * n / prf, 1e-12, "walk = v N / PRF")
x = radar.slow_time_samples(1000.0, 30.0, F0, 10e3, 64)
walk_from_phase = -(np.unwrap(np.angle(x))[-1] - np.angle(x[0])) * LAM / (4 * math.pi)
print(f"30 m/s: range change over 63 pulse intervals from the unwrapped phase: {walk_from_phase:+.4f} m")
CHECK_CLOSE(walk_from_phase, -30.0 * 63 / 10e3, 1e-9, "unwrapped phase gives -v * 63/PRF")
t_half = 7.5 / 300.0
print(f"300 m/s crosses half a 15 m gate in {t_half * 1e3:.0f} ms")
CHECK_CLOSE(t_half, 0.025, 1e-12, "half gate at 300 m/s")

example("8.6", "Velocity folding at a 10 kHz PRF")
prf = 10e3
vu = float(LAM * prf / 4)
print(f"unambiguous velocity lambda PRF/4 = +/- {vu:.2f} m/s (Doppler +/- {prf / 2:.0f} Hz)")
print("true v (m/s)   f_d (Hz)    folded (Hz)   apparent v (m/s)")
for v in (30.0, 60.0, 80.0, 120.0, 150.0, 300.0):
    fd = float(radar.doppler_shift(v, F0))
    fo = float(radar.fold_doppler(fd, prf))
    print(f"{v:12.1f}   {fd:9.2f}   {fo:10.2f}   {vel(fo):+15.2f}")
    xs = radar.slow_time_samples(0.0, v, F0, prf, 2)
    f_seen = np.angle(xs[1] * np.conj(xs[0])) * prf / (2 * math.pi)
    CHECK_CLOSE(fo, f_seen, 1e-6, f"folded Doppler = phase step of the samples at {v} m/s")
    CHECK(abs(round((fd - fo) / prf) - (fd - fo) / prf) < 1e-9, "f_d - folded is a multiple of the PRF")
CHECK_CLOSE(float(radar.doppler_shift(vu, F0)), prf / 2, 1e-9, "v_u has Doppler PRF/2")
edge = float(radar.fold_doppler(prf / 2, prf))
print(f"exactly +PRF/2 = {prf / 2:.0f} Hz folds to {edge:+.0f} Hz (the interval is [-PRF/2, PRF/2))")
CHECK_CLOSE(edge, -prf / 2, 1e-9, "edge folds to -PRF/2")

example("8.7", "Blind speeds")
prf = 1e3
vb = [float(radar.blind_speed(F0, prf, n)) for n in (1, 2, 3)]
fd = float(radar.doppler_shift(30.0, F0))
app = float(radar.fold_doppler(fd, prf))
print(f"10 GHz, PRF 1 kHz: blind speeds {vb[0]:.2f}, {vb[1]:.2f}, {vb[2]:.2f} m/s")
print(f"  car at 30 m/s: {30 - vb[1]:.3f} m/s above the second; f_d {fd:.2f} Hz folds to {app:.3f} Hz"
      f" = {vel(app):.4f} m/s")
CHECK_CLOSE(vb[0], C / F0 * prf / 2, 1e-12, "v_1 = lambda PRF / 2")
CHECK_CLOSE(app, fd - 2 * prf, 1e-9, "folded = f_d - 2 PRF")
xs = radar.slow_time_samples(0.0, vb[1], F0, prf, 5)
print(f"  a target at exactly {vb[1]:.4f} m/s: max |x_m - x_0| over 5 pulses = {np.max(np.abs(xs - xs[0])):.1e}")
CHECK(np.max(np.abs(xs - xs[0])) < 1e-9, "a blind-speed target has identical samples")
lam_s = C / 2.8e9
vb_s = [float(radar.blind_speed(2.8e9, prf, n)) for n in (1, 2)]
print(f"2.8 GHz approach radar, PRF 1 kHz: blind speeds {vb_s[0]:.2f} and {vb_s[1]:.2f} m/s")
CHECK_CLOSE(vb_s[0], lam_s * prf / 2, 1e-12, "S-band first blind speed")

example("8.8", "The range-velocity product")
print("carrier     PRF (kHz)   R_u (km)   v_u (m/s)   R_u v_u (m^2/s)   c lambda/8")
for f, prf in [(10e9, 1e3), (10e9, 10e3), (10e9, 100e3), (3e9, 750.0)]:
    ru = float(radar.unambiguous_range(prf))
    vu = C / f * prf / 4
    prod = ru * vu
    print(f"{f / 1e9:4.0f} GHz   {prf / 1e3:9.2f}   {ru / 1e3:8.2f}   {vu:9.2f}   {prod:15.5e}   {C * (C / f) / 8:.5e}")
    CHECK_CLOSE(prod, C * (C / f) / 8, 1e-12, "R_u v_u = c lambda / 8")

print("\n--- Exercise answers (8.1)")
# Ex 8.1: crossing aircraft, radial component
v_r = 250.0 * math.cos(math.radians(80.0))
fd_x = float(radar.doppler_shift(v_r, 3e9))
print(f"ex 8.1: 250 m/s at 80 degrees off the line of sight: v_r = {v_r:.2f} m/s, f_d = {fd_x:.1f} Hz at 3 GHz")
CHECK_CLOSE(fd_x, 2 * v_r * 3e9 / C, 1e-12, "ex 8.1")
# Ex 8.2: exact two-way factor; 77 GHz receding car
fd_rec = float(radar.doppler_shift(-20.0, 77e9))
print(f"ex 8.2: receding 20 m/s at 77 GHz: f_d = {fd_rec:.1f} Hz")
CHECK_CLOSE(fd_rec, -40 * 77e9 / C, 1e-12, "ex 8.2")
# Ex 8.4: frequency resolution of one pulse vs f_d
print(f"ex 8.3: 1/tau = {1 / 1e-6:.0e} Hz against f_d = {fd30:.0f} Hz: ratio {1e6 / fd30:.0f}")
CHECK_CLOSE(1e6 / fd30, 499.65, 1e-4, "ex 8.3 ratio")
# Ex 8.5: longest CPI before a 300 m/s target walks half a 1.5 m gate
print(f"ex 8.4: 1.5 m gates, 300 m/s: half a gate in {0.75 / 300 * 1e3:.1f} ms = {0.75 / 300 * 10e3:.0f} pulses at 10 kHz")
CHECK_CLOSE(0.75 / 300 * 10e3, 25.0, 1e-12, "ex 8.4")
# Ex 8.7: L-band blind speed (THEORY ex 1)
vb1 = float(radar.blind_speed(1.3e9, 400.0))
print(f"ex 8.5: 1.3 GHz (lambda = {C / 1.3e9:.4f} m), PRF 400 Hz: first blind speed {vb1:.2f} m/s")
CHECK_CLOSE(vb1, C / 1.3e9 * 400 / 2, 1e-12, "ex 8.5 blind speed")
CHECK(abs(float(radar.fold_doppler(radar.doppler_shift(vb1, 1.3e9), 400.0))) < 1e-9, "ex 8.5 folds to 0")
# Ex 8.8: 77 GHz PRF for +/- 50 m/s
prf77 = 4 * 50.0 / (C / 77e9)
print(f"ex 8.6: 77 GHz, v_u = 50 m/s needs PRF {prf77 / 1e3:.2f} kHz; R_u = {C / (2 * prf77):.0f} m")
CHECK_CLOSE(prf77, 4 * 50.0 * 77e9 / C, 1e-12, "ex 8.6 PRF")
# Ex 8.9: product at 77 GHz

# =========================================================================
#  8.2 MTI cancellers
# =========================================================================

example("8.9", "The two-pulse canceller response")
prf = 1e3
print("f/PRF      |H| (mti_response)   2|sin(pi f/PRF)|   |H|^2 (dB)")
for r in (0.0, 0.01, 0.1, 0.25, 0.5, 0.75, 1.0):
    h = float(radar.mti_response(r * prf, prf, 2))
    cf = 2 * abs(math.sin(math.pi * r))
    dbs = "    -inf" if h < 1e-12 else f"{db20(h):8.2f}"
    print(f"{r:5.2f}      {h:18.6f}   {cf:16.6f}   {dbs}")
    CHECK_CLOSE(h, cf, 1e-12, f"two-pulse |H| at f/PRF = {r}")

example("8.10", "Binomial weights and the car at the blind speed")
w = np.array([1.0])
for n in (2, 3, 4, 5):
    w = np.convolve(w, [1.0, -1.0])
    wm = radar.mti_weights(n)
    print(f"{n} pulses: weights {wm.astype(int).tolist()}")
    CHECK(np.array_equal(wm, w), "binomial weights = (n-1)-fold convolution of [1, -1]")
fd = float(radar.doppler_shift(30.0, F0))
app = float(radar.fold_doppler(fd, prf))
x1 = radar.slow_time_samples(0.0, 30.0, F0, prf, 3)
two = abs(x1[1] - x1[0])
three = abs(x1[2] - 2 * x1[1] + x1[0])
h2, h3 = (float(radar.mti_response(app, prf, n)) for n in (2, 3))
print(f"car at 30 m/s, PRF 1 kHz (folded {app:.3f} Hz):")
print(f"  two-pulse:   |H| = {db20(h2):.1f} dB, direct |x1 - x0| = {db20(two):.1f} dB")
print(f"  three-pulse: |H| = {db20(h3):.1f} dB, direct |x2 - 2x1 + x0| = {db20(three):.1f} dB")
CHECK_CLOSE(h2, 2 * abs(math.sin(math.pi * app / prf)), 1e-12, "two-pulse closed form")
CHECK_CLOSE(two, h2, 1e-9, "two-pulse direct")
CHECK_CLOSE(h3, (2 * math.sin(math.pi * app / prf)) ** 2, 1e-12, "three-pulse closed form")
CHECK_CLOSE(three, h3, 1e-9, "three-pulse direct")
CHECK_CLOSE(db20(h2), -41.2, 0.05, "-41.2 dB")
CHECK_CLOSE(db20(h3), -82.4, 0.05 / 82.4, "-82.4 dB")
v_best = float(radar.blind_speed(F0, prf, 1)) / 2
fb = float(radar.fold_doppler(radar.doppler_shift(v_best, F0), prf))
print(f"a car at {v_best:.3f} m/s (Doppler {fb:+.1f} Hz = -PRF/2): two-pulse {db20(radar.mti_response(fb, prf, 2)):+.2f} dB,"
      f" three-pulse {db20(radar.mti_response(fb, prf, 3)):+.2f} dB")
CHECK_CLOSE(float(radar.mti_response(fb, prf, 3)), 4.0, 1e-9, "three-pulse peak gain |H| = 4")

example("8.11", "Average gain, peak gain and the width of the notch")
r = (np.arange(200000) + 0.5) / 200000            # f/PRF over one period, midpoint grid
print("pulses   sum w^2   mean |H|^2   peak |H|^2 (dB)   band >10 dB below mean   closed form")
for n in (2, 3, 4):
    wn = radar.mti_weights(n)
    h2 = radar.mti_response(r * prf, prf, n) ** 2
    mean = float(np.mean(h2))
    frac = float(np.mean(h2 < 0.1 * np.sum(wn ** 2)))
    # closed form: (4 sin^2 pi x)^(n-1) < 0.1 sum w^2  ->  |x| < asin(sqrt(s)/2)/pi, twice for both sides
    s = (0.1 * np.sum(wn ** 2)) ** (1.0 / (n - 1)) / 4.0
    frac_cf = 2 * math.asin(math.sqrt(s)) / math.pi
    print(f"{n:6d}   {np.sum(wn ** 2):7.0f}   {mean:10.4f}   {db10(np.max(h2)):15.2f}   {frac:22.4f}   {frac_cf:11.4f}")
    CHECK_CLOSE(mean, np.sum(wn ** 2), 1e-9, f"mean |H|^2 = sum w^2 (Parseval), n = {n}")
    CHECK_CLOSE(np.max(h2), 4.0 ** (n - 1), 1e-6, "peak |H|^2 = 4^(n-1)")
    CHECK_CLOSE(frac, frac_cf, 1e-4, "notch width vs closed form")
    CHECK(math.comb(2 * (n - 1), n - 1) == np.sum(wn ** 2), "sum of squared binomials = C(2n-2, n-1)")

print("\n--- Exercise answers (8.2.1)")
v15 = 15.0
f15 = float(radar.fold_doppler(radar.doppler_shift(v15, F0), prf))
h15 = float(radar.mti_response(f15, prf, 2))
print(f"ex 8.7: 15 m/s at PRF 1 kHz folds to {f15:.3f} Hz; two-pulse response {db20(h15):.1f} dB")
CHECK_CLOSE(h15, 2 * abs(math.sin(math.pi * f15 / prf)), 1e-12, "ex 8.7")
# noise gain of the canceller
rng = np.random.default_rng(812)
nz = radar.complex_noise(400000, 1.0, rng)
out = nz[1:] - nz[:-1]
pn = float(np.mean(np.abs(out) ** 2))
print(f"ex 8.8: white noise through the two-pulse canceller: output power {pn:.4f} (sum w^2 = 2)")
CHECK(abs(pn - 2.0) < 3 * 2.0 * math.sqrt(1.5 / 400000) * 2, "ex 8.8 noise gain 2 within Monte Carlo error")

# =========================================================================
#  8.2.2 moving clutter and the improvement factor
# =========================================================================

example("8.12", "The correlation of Gaussian-spectrum clutter")
sigma_f = 10.0
print(f"sigma_f = {sigma_f:.0f} Hz at 10 GHz is sigma_v = sigma_f lambda/2 = {vel(sigma_f):.3f} m/s")
fgrid = np.linspace(-12 * sigma_f, 12 * sigma_f, 240001)
psd = np.exp(-fgrid ** 2 / (2 * sigma_f ** 2))
psd /= np.trapezoid(psd, fgrid)
print("lag (ms)   rho closed form   rho by integrating the spectrum")
for lag in (1e-3, 2e-3, 10e-3, 22.5e-3):
    rho = float(radar.gaussian_clutter_correlation(lag, sigma_f))
    num = float(np.trapezoid(psd * np.cos(2 * np.pi * fgrid * lag), fgrid))
    print(f"{lag * 1e3:8.1f}   {rho:15.8f}   {num:15.8f}")
    CHECK_CLOSE(rho, num, 1e-9, f"rho({lag}) closed form vs numerical Fourier transform")
tc = 1 / (math.sqrt(2) * math.pi * sigma_f)
print(f"correlation time (rho = 1/e): 1/(sqrt(2) pi sigma_f) = {tc * 1e3:.2f} ms")
CHECK_CLOSE(float(radar.gaussian_clutter_correlation(tc, sigma_f)), math.exp(-1), 1e-12, "rho(tc) = 1/e")

example("8.13", "The improvement factor three ways on paper")
a = 2 * math.pi ** 2 * sigma_f ** 2 / prf ** 2
r1, r2 = math.exp(-a), math.exp(-4 * a)
q2 = 2 * (1 - r1)
q3 = 6 - 8 * r1 + 2 * r2
print(f"a = 2 pi^2 sigma_f^2 / PRF^2 = {a:.6e}; rho_1 = {r1:.8f}, rho_2 = {r2:.8f}")
print(f"2-pulse: w'Rw = 2(1 - rho_1) = {q2:.6e}  (2a = {2 * a:.6e})")
print(f"3-pulse: w'Rw = 6 - 8 rho_1 + 2 rho_2 = {q3:.6e}  (12 a^2 = {12 * a * a:.6e})")
approx = {2: prf ** 2 / (2 * math.pi ** 2 * sigma_f ** 2), 3: prf ** 4 / (8 * math.pi ** 4 * sigma_f ** 4)}
for n, q, s in ((2, q2, 2), (3, q3, 6)):
    i_mod = radar.mti_improvement_factor(n, sigma_f, prf)
    print(f"  {n}-pulse I: module {db10(i_mod):.2f} dB, hand quadratic form {db10(s / q):.2f} dB, "
          f"small-sigma formula {db10(approx[n]):.2f} dB")
    CHECK_CLOSE(i_mod, s / q, 1e-9, f"{n}-pulse I: module vs hand quadratic form")
    CHECK_CLOSE(i_mod / approx[n], 1.0, 0.01, f"{n}-pulse I vs small-sigma formula")
CHECK_CLOSE(q2 / (2 * a), 1.0, a, "2(1 - rho_1) ~ 2a")
CHECK_CLOSE(q3 / (12 * a * a), 1.0, 3 * a, "6 - 8 rho_1 + 2 rho_2 ~ 12 a^2")

example("8.14", "The improvement factor by Monte Carlo")
rng = np.random.default_rng(8)
m = 200_000
clutter = radar.gaussian_clutter(3, m, sigma_f, prf, 1.0, rng)
p_in = float(np.mean(np.abs(clutter) ** 2))
emp = np.mean(clutter[:, 1] * np.conj(clutter[:, 0])).real / p_in
print(f"{m} seeded clutter vectors: mean power {p_in:.4f}; lag-1 correlation {emp:.5f} "
      f"(model {math.exp(-a):.5f})")
CHECK(abs(p_in - 1.0) < 3 / math.sqrt(m), "input power 1 within 3 standard errors")
for n in (2, 3):
    wn = radar.mti_weights(n)
    p_out = float(np.mean(np.abs(clutter[:, :n] @ wn) ** 2))
    i_mc = np.sum(wn ** 2) * p_in / p_out
    se = i_mc * math.sqrt(2.0 / m)
    i_ex = radar.mti_improvement_factor(n, sigma_f, prf)
    print(f"  {n}-pulse: clutter out {p_out:.4e}; I = {db10(i_mc):.2f} dB (Monte Carlo), "
          f"{db10(i_ex):.2f} dB (exact), 3 s.e. = {db10(1 + 3 * math.sqrt(2.0 / m)):.3f} dB")
    CHECK(abs(i_mc - i_ex) <= 3 * se, f"{n}-pulse Monte Carlo within 3 standard errors")

example("8.15", "Doubling the clutter width")
print("sigma_f (Hz)  sigma_v (m/s)   I2 exact  I2 formula   I3 exact  I3 formula   (dB)")
prev = None
for sf in (5.0, 10.0, 20.0, 40.0):
    i2 = db10(radar.mti_improvement_factor(2, sf, prf))
    i3 = db10(radar.mti_improvement_factor(3, sf, prf))
    a2 = db10(prf ** 2 / (2 * math.pi ** 2 * sf ** 2))
    a3 = db10(prf ** 4 / (8 * math.pi ** 4 * sf ** 4))
    print(f"{sf:12.0f}  {vel(sf):13.3f}   {i2:8.2f}  {a2:10.2f}   {i3:8.2f}  {a3:10.2f}")
    if prev is not None:
        print(f"{'':14s}cost of doubling: {prev[0] - i2:.2f} dB (2-pulse), {prev[1] - i3:.2f} dB (3-pulse)")
        CHECK_CLOSE(prev[0] - i2, db10(4), 0.05, "2-pulse: about 6 dB per doubling")
        CHECK_CLOSE(prev[1] - i3, db10(16), 0.05, "3-pulse: about 12 dB per doubling")
    prev = (i2, i3)
CHECK_CLOSE(db10(radar.mti_improvement_factor(2, 20.0, prf)), 21.04, 0.005, "I2(20 Hz) = 21.04 dB")
CHECK_CLOSE(db10(radar.mti_improvement_factor(3, 20.0, prf)), 39.10, 0.005, "I3(20 Hz) = 39.10 dB")

print("\n--- Exercise answers (8.2.2)")
for n in (2, 3):
    i20 = db10(radar.mti_improvement_factor(n, 20.0, prf))
    a20 = db10(approx[n] / (4 if n == 2 else 16))
    print(f"ex 8.9: sigma_f = 20 Hz, {n}-pulse: I = {i20:.2f} dB exact, {a20:.2f} dB formula")
    CHECK_CLOSE(i20, a20, 0.1, "ex 8.9")
with np.errstate(divide="ignore"):
    i_bad = first_version_mti_improvement_factor(3, 0.01, prf)
a_s = 2 * math.pi ** 2 * 0.01 ** 2 / prf ** 2
series = sum((-a_s) ** k * (2 * 4 ** k - 8) / math.factorial(k) for k in range(2, 12))
step = 2.0 ** -53                # spacing of the doubles just below 1: the quantum of w'Rw in the first version
q_bad = (radar.mti_weights(3) @ radar.gaussian_clutter_correlation(
    (np.arange(3)[:, None] - np.arange(3)[None, :]) / prf, 0.01) @ radar.mti_weights(3))
# Its digits are rounding noise and differ between machines, so only machine-independent facts are printed:
# w'Rw is a whole number of steps, the true value is less than half a step, so I3 is at least
# db10(12 a^2 / step) = 3.76 dB off (infinite or negative when w'Rw rounds to zero or below).
off_db = abs(db10(i_bad) - db10(6 / series)) if 0 < i_bad < math.inf else math.inf
min_off = db10(step / (12 * a_s ** 2))
print(f"ex 8.10: sigma_f = 0.01 Hz: formula {db10(prf ** 4 / (8 * math.pi ** 4 * 1e-8)):.2f} dB, "
      f"series w'Rw = {series:.3e} (12 a^2 = {12 * a_s ** 2:.3e}, a = {a_s:.2e}) -> I3 = {db10(6 / series):.2f} dB; "
      f"module now {db10(radar.mti_improvement_factor(3, 0.01, prf)):.2f} dB")
print(f"ex 8.10: first version's w'Rw a whole number of steps 2^-53 = {step:.2e}: {float(q_bad / step).is_integer()}; "
      f"true w'Rw = {12 * a_s ** 2 / step:.2f} step, so the first version is at least {min_off:.2f} dB off "
      f"(more than 3 dB: {off_db > 3})")
CHECK_CLOSE(db10(6 / series), 171.08, 0.005 / 171.08, "ex 8.10: series gives 171.08 dB")
CHECK_CLOSE(db10(radar.mti_improvement_factor(3, 0.01, prf)), 171.08, 0.005 / 171.08, "ex 8.10: module now gives 171.08 dB")
CHECK(float(q_bad / step).is_integer() and 12 * a_s ** 2 < step / 2, "ex 8.10: first version's w'Rw is quantized "
      "in steps of 2^-53, the true value is below half a step")
CHECK(off_db > 3, "ex 8.10: first version more than 3 dB from the true 171.08 dB (rounding noise)")
sf_s = 2 * 0.15 / (C / 3e9)
i2s = radar.mti_improvement_factor(2, sf_s, prf)
print(f"ex 8.11: 3 GHz, sigma_v = 0.15 m/s: sigma_f = {sf_s:.3f} Hz; I2 = {db10(i2s):.2f} dB "
      f"(formula {db10(prf ** 2 / (2 * math.pi ** 2 * sf_s ** 2)):.2f} dB)")
CHECK_CLOSE(i2s, prf ** 2 / (2 * math.pi ** 2 * sf_s ** 2), 0.001, "ex 8.11")
i2x = radar.mti_improvement_factor(2, 2 * 0.15 / LAM, prf)
print(f"ex 8.11: same sigma_v at 10 GHz: sigma_f = {2 * 0.15 / LAM:.3f} Hz, I2 = {db10(i2x):.2f} dB; "
      f"S band better by {db10(i2s / i2x):.2f} dB (20 log10(10/3) = {db20(10 / 3):.2f})")
CHECK_CLOSE(db10(i2s / i2x), db20(10 / 3), 0.01, "ex 8.11 gain from the lower carrier")

# =========================================================================
#  8.3 pulse-Doppler processing
# =========================================================================

example("8.16", "Coherent gain of the Doppler filter bank")
prf, n_p = 10e3, 64
bin_hz = prf / n_p
v_c = vel(8 * bin_hz)                               # a target exactly on bin +8
noise_p = 0.01
rng = np.random.default_rng(816)
noise = radar.complex_noise((n_p, 4096), noise_p, rng)
sig = radar.slow_time_samples(300.0, v_c, F0, prf, n_p, 1.0)
print(f"N = {n_p}, PRF 10 kHz; target {v_c:.4f} m/s on bin +8 ({8 * bin_hz:.2f} Hz); "
      f"per-pulse SNR {db10(1 / noise_p):.2f} dB")
for win, loss_cf in (("rect", 1.0), ("hann", 1.5)):
    freqs, rd_s = radar.range_doppler_map(sig[:, None], prf, window=win)
    _, rd_n = radar.range_doppler_map(noise, prf, window=win)
    k = int(np.argmax(np.abs(rd_s[:, 0])))
    peak = float(np.abs(rd_s[k, 0]) ** 2)
    pn = float(np.mean(np.abs(rd_n) ** 2))
    se = 1 / math.sqrt(noise.size)
    wv = np.ones(n_p) if win == "rect" else 0.5 - 0.5 * np.cos(2 * np.pi * np.arange(n_p) / n_p)
    snr = db10(peak / pn)
    snr_cf = db10(np.sum(wv) ** 2 / np.sum(wv ** 2) / noise_p)
    print(f"  {win:4s}: peak at {freqs[k]:7.2f} Hz, |X|^2 = {peak:7.1f}; noise per bin {pn:.4f} "
          f"(expected {noise_p * np.sum(wv ** 2):.4f}); SNR {snr:.2f} dB (closed form {snr_cf:.2f})")
    CHECK_CLOSE(peak, np.sum(wv) ** 2, 1e-9, "peak = (sum w)^2")
    CHECK(abs(pn / (noise_p * np.sum(wv ** 2)) - 1) < 3 * se * 1.5, "noise per bin = sigma^2 sum w^2")
    CHECK_CLOSE(db10(np.sum(wv) ** 2 / np.sum(wv ** 2)), db10(n_p / loss_cf), 1e-12, "gain N / loss")
print(f"  coherent gain 10 log10 N = {db10(n_p):.2f} dB; Hann SNR loss 10 log10(3/2) = {db10(1.5):.2f} dB")

example("8.17", "Bin width, CPI and the mainlobe")
print(f"PRF/N = {bin_hz:.2f} Hz = {vel(bin_hz):.3f} m/s; CPI = N/PRF = {n_p / prf * 1e3:.1f} ms; "
      f"1/CPI = {prf / n_p:.2f} Hz")
CHECK_CLOSE(float(radar.doppler_shift(vel(bin_hz), F0)), bin_hz, 1e-12, "bin velocity maps back to PRF/N")
d = np.linspace(0, 3, 300001)
for kind, w3_ref, null_ref in (("rect", 0.8859, 1.0), ("hann", 1.4382, 2.0)):
    resp = np.abs(window_response(d, n_p, kind))
    resp /= resp[0]
    half3 = d[np.argmax(resp < 1 / math.sqrt(2))]
    # first null: first local minimum of the response
    i_null = int(np.argmax((resp[1:-1] < resp[:-2]) & (resp[1:-1] < resp[2:]))) + 1
    print(f"  {kind}: 3 dB width {2 * half3:.4f} bins = {vel(2 * half3 * bin_hz):.3f} m/s; "
          f"first null at {d[i_null]:.4f} bins")
    CHECK_CLOSE(2 * half3, w3_ref, 0.003, f"{kind} 3 dB width vs Harris (1978)")
    CHECK_CLOSE(d[i_null], null_ref, 1e-4, f"{kind} first null")

example("8.18", "Sidelobes and scalloping, rectangular and Hann")
# The filter bank's response, measured through range_doppler_map: one column per target Doppler
k0 = 8
deltas = np.linspace(-20, 20, 4001)                    # target offset from bin k0, in bins
cube = np.stack([radar.slow_time_samples(0.0, vel((k0 + dd) * bin_hz), F0, prf, n_p) for dd in deltas], axis=1)
for win in ("rect", "hann"):
    freqs, rd = radar.range_doppler_map(cube, prf, window=win)
    kb = int(np.argmin(np.abs(freqs - k0 * bin_hz)))
    resp = np.abs(rd[kb, :])
    resp_db = 20 * np.log10(np.maximum(resp, 1e-300) / resp.max())
    cf = np.abs(window_response(-deltas, n_p, win))
    CHECK(np.allclose(resp, cf, atol=1e-9), f"{win}: filter response = closed-form window transform")
    out = np.abs(deltas) >= (1.0 if win == "rect" else 2.0)
    psl = float(resp_db[out].max())
    half = float(resp_db[np.argmin(np.abs(deltas - 0.5))])
    print(f"  {win}: peak sidelobe {psl:.2f} dB, scalloping loss at half a bin {-half:.2f} dB")
    if win == "rect":
        CHECK_CLOSE(psl, -13.26, 0.02, "rect peak sidelobe")
        CHECK_CLOSE(half, db20(1 / (n_p * math.sin(math.pi / (2 * n_p)))), 1e-9, "rect scalloping closed form")
    else:
        CHECK_CLOSE(psl, -31.47, 0.02, "Hann peak sidelobe")
        CHECK_CLOSE(-half, 1.42, 0.005, "Hann scalloping")
    far = float(resp_db[np.argmin(np.abs(deltas - 12.5))])
    print(f"        response 12.5 bins away: {far:.1f} dB")

example("8.19", "A clutter ridge leaking into the target bins")
n_r = 128
rng = np.random.default_rng(819)
pc = 100.0
sig_c = 20.0
reps = 8
k_t = 13                                               # bin of the +30.45 m/s target
for win in ("rect", "hann"):
    acc = np.zeros(n_p)
    rng = np.random.default_rng(819)
    for _ in range(reps):
        data = radar.complex_noise((n_p, n_r), noise_p, rng) + radar.gaussian_clutter(n_p, n_r, sig_c, prf, pc, rng).T
        freqs, rd = radar.range_doppler_map(data, prf, window=win)
        acc += np.mean(np.abs(rd) ** 2, axis=1)
    acc /= reps
    wv = np.ones(n_p) if win == "rect" else 0.5 - 0.5 * np.cos(2 * np.pi * np.arange(n_p) / n_p)
    lag = (np.arange(n_p)[:, None] - np.arange(n_p)[None, :]) / prf
    rmat = pc * radar.gaussian_clutter_correlation(lag, sig_c)
    kidx = int(np.argmin(np.abs(freqs - k_t * bin_hz)))
    av = wv * np.exp(-2j * np.pi * k_t * np.arange(n_p) / n_p)
    clut_cf = float(np.real(np.conj(av) @ rmat @ av))
    floor = noise_p * float(np.sum(wv ** 2))
    measured = float(acc[kidx])
    print(f"  {win}: bin {k_t:+d} ({vel(freqs[kidx]):+.2f} m/s), dB re the noise in a bin: clutter {db10(clut_cf / floor):+.1f}, "
          f"clutter + noise {db10((clut_cf + floor) / floor):+.1f}; measured {db10(measured / floor):+.1f}")
    CHECK(abs(measured / (clut_cf + floor) - 1) < 3 * math.sqrt(2.0 / (n_r * reps)) * 2,
          f"{win}: measured bin power = closed-form clutter + noise")
    c0 = float(acc[int(np.argmin(np.abs(freqs)))])
    print(f"        zero-Doppler bin {db10(c0 / floor):+.1f} dB re noise")

example("8.20", "The range-Doppler map of three targets")
n_r = 128
targets = [(20, 30.0, 1.0), (45, -50.0, 0.5), (70, 120.0, 1.0)]
cube = radar.complex_noise((n_p, n_r), noise_p, np.random.default_rng(80))
for gate, v, amp in targets:
    cube[:, gate] += radar.slow_time_samples(gate * 15.0, v, F0, prf, n_p, amp)
freqs, rd = radar.range_doppler_map(cube, prf)
v_res = vel(bin_hz)
print(f"PRF 10 kHz, N = 64, 128 gates, noise 0.01; bin {bin_hz:.2f} Hz = {v_res:.3f} m/s, "
      f"unambiguous +/- {LAM * prf / 4:.2f} m/s")
nbin = noise_p * 3 * n_p / 8                        # Hann: sigma^2 sum w^2 = 3N/8 sigma^2
for gate, v, amp in targets:
    k = int(np.argmax(np.abs(rd[:, gate])))
    v_meas = vel(freqs[k])
    v_fold = vel(float(radar.fold_doppler(radar.doppler_shift(v, F0), prf)))
    print(f"  gate {gate:3d}: true {v:+7.2f} m/s, folded {v_fold:+7.2f} m/s, map peak {v_meas:+7.2f} m/s, "
          f"SNR {db10(np.abs(rd[k, gate]) ** 2 / nbin):.1f} dB")
    CHECK_CLOSE(v_meas, v_fold, v_res / 2 / max(1.0, abs(v_fold)), f"gate {gate}: within half a bin")
CHECK_CLOSE(vel(freqs[int(np.argmax(np.abs(rd[:, 70])))]), -30.45, 0.01 / 30.45, "120 m/s shows at -30.45")

example("8.21", "The filter bank cannot tell f_d from f_d + PRF")
vstep = LAM * prf / 2
print(f"velocity step lambda PRF/2 = {vstep:.3f} m/s (one PRF of Doppler)")
vs = (120.0 - vstep, 120.0, 120.0 + vstep, 120.0 + 2 * vstep)
cols = []
for v in vs:
    s = radar.slow_time_samples(70 * 15.0, v, F0, prf, n_p)
    _, r_ = radar.range_doppler_map(s[:, None], prf)
    cols.append(np.abs(r_[:, 0]))
    print(f"  v = {v:+8.3f} m/s: map peak at {vel(freqs[int(np.argmax(cols[-1]))]):+.2f} m/s")
dev = max(float(np.max(np.abs(c - cols[1]))) for c in cols)
print(f"  largest difference between the four Doppler profiles: {dev:.1e} (peak {cols[1].max():.1f})")
CHECK(dev < 1e-9, "profiles identical for velocities one PRF of Doppler apart")
for n in (1, 2):
    sw = float(np.sinc(n * 1e-6 * prf))
    print(f"  pulse-envelope weight of the spike at {n} PRF, 1 us pulses: sinc({n * 0.01:.2f}) = {sw:.5f} "
          f"({db20(sw):.4f} dB)")
    xx = math.pi * n * 0.01
    CHECK_CLOSE(sw, 1 - xx ** 2 / 6 + xx ** 4 / 120, 1e-9, "sinc series")

print("\n--- Exercise answers (8.3)")
print(f"ex 8.12: PRF/N = {bin_hz:.2f} Hz = {v_res:.3f} m/s, CPI {n_p / prf * 1e3:.1f} ms")
CHECK_CLOSE(float(radar.doppler_shift(v_res, F0)), prf / n_p, 1e-12, "ex 8.12")
n_need = math.ceil(prf / (2 * 0.5 / LAM))
print(f"ex 8.13: 0.5 m/s resolution at 10 kHz needs N >= {n_need} pulses ({n_need / prf * 1e3:.1f} ms)")
CHECK(n_need == math.ceil(prf * LAM / (2 * 0.5)), "ex 8.13")
print(f"ex 8.13: bin {2 * 0.5 / LAM:.1f} Hz; 300 m/s moves {300 * n_need / prf:.1f} m in the CPI")
CHECK_CLOSE(300 * n_need / prf, 9.0, 1e-12, "ex 8.13 walk")
print(f"ex 8.14: Hann SNR loss {db10(1.5):.2f} dB; 20 dB/pulse with N = 64: rect {20 + db10(64):.2f} dB, "
      f"Hann {20 + db10(64) - db10(1.5):.2f} dB")
CHECK_CLOSE(20 + db10(64) - db10(1.5), 36.30, 0.005 / 36.30, "ex 8.14")
rect_half = db20(1 / (n_p * math.sin(math.pi / (2 * n_p))))
hann_half = db20(abs(window_response(0.5, n_p, "hann")) / abs(window_response(0.0, n_p, "hann")))
print(f"ex 8.14: half a bin off: rect {20 + db10(64) + rect_half:.2f} dB, Hann {20 + db10(64) - db10(1.5) + hann_half:.2f} dB")
CHECK_CLOSE(20 + db10(64) + rect_half, 34.14, 0.005 / 34.14, "ex 8.14 rect off-bin")
CHECK_CLOSE(20 + db10(64) - db10(1.5) + hann_half, 34.88, 0.006 / 34.88, "ex 8.14 Hann off-bin")
fd50 = float(radar.doppler_shift(-50.0, F0))
kb50 = fd50 / bin_hz
off50 = kb50 - round(kb50)
sc50 = db20(abs(window_response(off50, n_p, "hann")) / abs(window_response(0.0, n_p, "hann")))
fd30b = float(radar.doppler_shift(30.0, F0)) / bin_hz
sc30 = db20(abs(window_response(fd30b - round(fd30b), n_p, "hann")) / abs(window_response(0.0, n_p, "hann")))
print(f"ex 8.16: f_d = {fd50:.1f} Hz = {kb50:.2f} bins; bin {round(kb50)} at {round(kb50) * bin_hz:.2f} Hz = "
      f"{vel(round(kb50) * bin_hz):.2f} m/s; offset {abs(off50):.2f} bins, Hann loss {-sc50:.2f} dB "
      f"(car: {abs(fd30b - round(fd30b)):.2f} bins, {-sc30:.2f} dB); expected gap {db20(2) - sc50 + sc30:.2f} dB")
CHECK_CLOSE(round(kb50), -21, 1e-12, "ex 8.16 bin")
CHECK_CLOSE(abs(off50), 0.35, 0.005, "ex 8.16 offset")
CHECK_CLOSE(-sc50, 0.7, 0.05, "ex 8.16 scalloping")
CHECK_CLOSE(db20(2) - sc50 + sc30, 6.5, 0.05, "ex 8.16 expected gap")
fd120 = float(radar.doppler_shift(120.0, F0))
print(f"ex 8.17: 120 m/s ({fd120:.1f} Hz) folds to {float(radar.fold_doppler(fd120, 8e3)):+.1f} Hz at 8 kHz, "
      f"{float(radar.fold_doppler(fd120, 10e3)):+.1f} Hz at 10 kHz")
CHECK_CLOSE(float(radar.fold_doppler(fd120, 8e3)), fd120 - 8e3, 1e-9, "ex 8.17")

# =========================================================================
#  8.4 staggered PRFs
# =========================================================================

example("8.22", "Two PRFs see a 600 m/s target")
prfs = [7e3, 8e3]
v = 600.0
fd5 = float(radar.doppler_shift(v, F0))
apparent = [fd5 % p for p in prfs]
f_res = radar.resolve_doppler_ambiguity(apparent, prfs, 56e3)
print(f"v = {v:.0f} m/s: f_d = {fd5 / 1e3:.4f} kHz; seen at 7 kHz as {apparent[0] / 1e3:.4f} kHz, "
      f"at 8 kHz as {apparent[1] / 1e3:.4f} kHz")
print(f"  each alone: unambiguous to {vel(7e3):.1f} and {vel(8e3):.1f} m/s; "
      f"unfolded {f_res / 1e3:.4f} kHz = {vel(f_res):.2f} m/s")
CHECK_CLOSE(f_res, fd5, 1e-9, "unfolded Doppler")
frac = [(a / 1e3) % 1 for a in apparent]
print(f"  common fractional part {frac[0]:.4f} kHz; integer residues {round(apparent[0] / 1e3 - frac[0])} "
      f"and {round(apparent[1] / 1e3 - frac[1])}")
CHECK_CLOSE(frac[0], frac[1], 1e-9, "fractional parts agree")

example("8.23", "The Chinese remainder theorem step by step")


def crt_steps(residues, moduli):
    x, mm = 0, 1
    for r_, mi in zip(residues, moduli):
        inv = pow(mm, -1, mi)
        t = ((r_ - x) * inv) % mi
        print(f"  x = {x} (mod {mm}); need x + {mm} t = {r_} (mod {mi}): {mm}^-1 mod {mi} = {inv}, t = {t}"
              f" -> x = {x + mm * t} (mod {mm * mi})")
        x, mm = x + mm * t, mm * mi
    return x % mm


x_steps = crt_steps([5, 0], [7, 8])
crt = radar.chinese_remainder([5, 0], [7, 8])
brute = next(x for x in range(56) if x % 7 == 5 and x % 8 == 0)
print(f"  chinese_remainder: {crt}; brute force: {brute}; f_d = {crt} kHz + 0.0277 kHz")
CHECK(x_steps == crt == brute == 40, "CRT = 40")

example("8.24", "Staggering moves the blind speeds")
f = np.arange(1, 60001, dtype=float)
h7, h8 = radar.mti_response(f, 7e3), radar.mti_response(f, 8e3)
both = np.maximum(h7, h8)
first_blind = f[int(np.argmax(both < 1e-9))]
print(f"two-pulse canceller at 7 kHz: first null {f[int(np.argmax(h7 < 1e-9))] / 1e3:.0f} kHz "
      f"({float(radar.blind_speed(F0, 7e3)):.1f} m/s); at 8 kHz: {f[int(np.argmax(h8 < 1e-9))] / 1e3:.0f} kHz "
      f"({float(radar.blind_speed(F0, 8e3)):.1f} m/s)")
print(f"blind at both: first at {first_blind / 1e3:.0f} kHz = {vel(first_blind):.1f} m/s = lcm(7, 8) kHz")
CHECK_CLOSE(first_blind, 56e3, 1e-12, "first common blind Doppler = 56 kHz")
CHECK(math.lcm(7, 8) == 56, "lcm(7, 8) = 56")
fine = np.arange(500.0, 55500.0, 0.5)
both_f = np.maximum(radar.mti_response(fine, 7e3), radar.mti_response(fine, 8e3))
iw = int(np.argmin(both_f))
worst = float(both_f[iw])
print(f"between 0.5 and 55.5 kHz the better of the two responses is lowest, {db20(worst):.2f} dB, "
      f"at {fine[iw] / 1e3:.3f} kHz")
CHECK_CLOSE(worst, 2 * math.sin(math.pi / 15), 2e-4, "worst case 2 sin(pi/15) (0.5 Hz grid)")
CHECK_CLOSE(fine[iw], 7e3 + 7e3 / 15, 0.5 / 7466.7, "at 7 + 7/15 kHz")

example("8.25", "One residue off by one bin")
print("residues (mod 7, mod 8) -> x (kHz)   error (kHz)   error (m/s)")
for r_ in ((5, 0), (5, 1), (5, 7), (4, 0), (6, 0)):
    xr = radar.chinese_remainder(list(r_), [7, 8])
    bf = next(x for x in range(56) if x % 7 == r_[0] and x % 8 == r_[1])
    err = (xr - 40 + 28) % 56 - 28
    print(f"  {str(r_):22s} -> {xr:7d}   {err:+11d}   {vel(err * 1e3):+11.1f}")
    CHECK(xr == bf, "CRT vs brute force")
CHECK(radar.chinese_remainder([5, 1], [7, 8]) == 33 and radar.chinese_remainder([4, 0], [7, 8]) == 32,
      "off-by-one residues give 33 and 32")

example("8.26", "Best-fit unfolding with noisy measurements")
rng = np.random.default_rng(826)
trials = 4000
print("noise (Hz)   2 PRFs (7, 8 kHz) wrong   predicted 2Q(500/(sqrt2 s))   3 PRFs (7, 8, 9 kHz) wrong")
for s_n in (100.0, 200.0, 300.0):
    wrong = {2: 0, 3: 0}
    for _ in range(trials):
        f_true = rng.uniform(2e3, 54e3)
        e = rng.normal(0.0, s_n, 3)
        for npr, ps in ((2, [7e3, 8e3]), (3, [7e3, 8e3, 9e3])):
            meas = [(f_true + e[i]) % ps[i] for i in range(npr)]
            fr = radar.resolve_doppler_ambiguity(meas, ps, 56e3)
            wrong[npr] += abs(fr - f_true) > 1e3
    p2, p3 = wrong[2] / trials, wrong[3] / trials
    pred = math.erfc(500.0 / (math.sqrt(2) * s_n) / math.sqrt(2))
    print(f"{s_n:10.0f}   {p2:23.4f}   {pred:27.4f}   {p3:26.4f}")
    se = math.sqrt(max(pred * (1 - pred), 1e-12) / trials)
    CHECK(abs(p2 - pred) <= 3 * se + 1 / trials, f"two-PRF error rate vs 2Q(...) at {s_n} Hz")
    CHECK(p3 < p2, "a third PRF lowers the error rate")

print("\n--- Exercise answers (8.4)")
x4 = radar.chinese_remainder([2, 3], [9, 10])
print(f"ex 8.18: x = 2 mod 9, 3 mod 10 -> {x4} kHz = {vel(x4 * 1e3):.1f} m/s")
CHECK(x4 == next(x for x in range(90) if x % 9 == 2 and x % 10 == 3) == 83, "ex 8.18 CRT")
CHECK_CLOSE(radar.resolve_doppler_ambiguity([2e3, 3e3], [9e3, 10e3], 90e3), 83e3, 1e-12, "ex 8.18 search")
print(f"ex 8.19: 7, 8, 9 kHz: first common blind Doppler lcm = {math.lcm(7, 8, 9)} kHz = "
      f"{vel(math.lcm(7, 8, 9) * 1e3):.1f} m/s")
CHECK(math.lcm(7, 8, 9) == 504, "ex 8.19 lcm")
print(f"ex 8.19: 6 and 8 kHz share a factor: lcm = {math.lcm(6, 8)} kHz, not 48")
CHECK(math.lcm(6, 8) == 24, "ex 8.19 non-coprime")
x9 = radar.chinese_remainder([2, 4], [9, 10])
print(f"ex 8.20: residue 4 instead of 3 at 10 kHz: x = {x9} kHz, error {x9 - 83:+d} kHz = {vel((x9 - 83) * 1e3):+.1f} m/s")
CHECK(x9 == next(x for x in range(90) if x % 9 == 2 and x % 10 == 4), "ex 8.20")

sys.exit(book_finish(8))
