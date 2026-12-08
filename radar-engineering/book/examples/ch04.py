"""ch04.py - the worked examples of Chapter 4, Noise and Detection.

Prints the output quoted in book/04-noise-detection.md and checks every
number the chapter states against an independent value: a hand formula, a
quadrature, a closed form or a seeded Monte Carlo.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import radar

from scipy import integrate, optimize, special, stats

K_EXACT = 1.380649e-23        # J/K, exact since 2019
H_EXACT = 6.62607015e-34      # J s, exact since 2019
T0 = 290.0
PD, PFA = 0.9, 1e-6


def mc_tol(p, n, k=3.0):
    """k standard errors of a Monte Carlo probability p from n trials."""
    return k * math.sqrt(p * (1.0 - p) / n)


def linear_detector_snr_db(pd, pfa, n, dr=0.002, size=2**15):
    """Per-pulse SNR (dB) for P_d at P_fa when n envelopes |A + noise| (sigma = 1
    per quadrature) are summed: the density of the sum is the n-fold
    convolution of the Rice density, by FFT on a grid of step dr."""
    r = np.arange(size) * dr

    def tail(a):
        p = radar.rician_pdf(r, a) * dr
        s = np.maximum(np.fft.irfft(np.fft.rfft(p, n * size) ** n, n * size), 0.0)
        return np.cumsum(s[::-1])[::-1]

    grid = np.arange(n * size) * dr
    t0 = tail(0.0)
    thr = float(np.interp(-math.log(pfa), -np.log(np.maximum(t0, 1e-300)), grid))
    return float(optimize.brentq(
        lambda s_db: float(np.interp(thr, grid, tail(math.sqrt(2 * 10 ** (s_db / 10))))) - pd,
        -5.0, 20.0, xtol=1e-6))


# =============================================================================
# 4.1 Thermal noise and the noise figure
# =============================================================================

example("4.1", "kT0 and the quantum correction")
kt0 = radar.K_B * radar.T0
n0_dbm = float(radar.watts_to_dbm(radar.thermal_noise_power(1.0)))
print(f"k = {radar.K_B:.6e} J/K, T0 = {radar.T0:.0f} K")
print(f"kT0 = {kt0:.5e} W/Hz = {10 * math.log10(kt0):.2f} dBW/Hz = {n0_dbm:.2f} dBm/Hz")
CHECK_CLOSE(kt0, K_EXACT * T0, 1e-30, "kT0 from the exact SI value of k")
CHECK_CLOSE(n0_dbm, 10 * math.log10(K_EXACT * T0) + 30.0, 1e-9, "dBm/Hz = dBW/Hz + 30")
print("Planck factor x/(e^x - 1), x = hf/(kT0):")
for name, f in (("S band", 3e9), ("X band", 10e9), ("automotive", 77e9)):
    x = H_EXACT * f / (K_EXACT * T0)
    fac = x / math.expm1(x)
    print(f"  {name:10s} f = {f / 1e9:4.0f} GHz   x = {x:.5f}   factor {fac:.5f} ({10 * math.log10(fac):+.4f} dB)")
    CHECK_CLOSE(fac, 1 - x / 2 + x * x / 12, 1e-8, f"Planck factor series at {f:g} Hz")
CHECK(H_EXACT * 77e9 / (K_EXACT * T0) < 0.013, "hf << kT even at 77 GHz")

example("4.2", "Noise floors of four radars")
radars = (("S-band surveillance", 1e6, 3.0, "1 MHz"),
          ("airport approach", 2e6, 2.0, "2 MHz"),
          ("X-band SAR", 150e6, 3.5, "150 MHz"),
          ("77 GHz automotive", 20e3, 12.0, "20 kHz"))
print("radar                 B         F (dB)   kT0BF (dBm)   kT0BF (W)")
for name, b, f, bs in radars:
    p = float(radar.thermal_noise_power(b, f))
    p_dbm = float(radar.watts_to_dbm(p))
    print(f"{name:20s}  {bs:8s}  {f:5.1f}   {p_dbm:9.2f}     {p:.3e}")
    CHECK_CLOSE(p_dbm, n0_dbm + 10 * math.log10(b) + f, 1e-9, f"{name}: dB sum of the noise floor")
v = math.sqrt(float(radar.thermal_noise_power(1e6)) * 50.0)
print(f"kT0B in 1 MHz across 50 ohm: rms voltage {v * 1e6:.4f} uV")
CHECK_CLOSE(v, math.sqrt(K_EXACT * T0 * 1e6 * 50), 1e-15, "v_rms = sqrt(P R)")

example("4.3", "Noise figure and noise temperature")
print("F (dB)   F (linear)   T_e = T0(F - 1) (K)")
for f_db in (0.5, 1.5, 3.0, 8.0):
    te = float(radar.noise_temperature(f_db))
    print(f"{f_db:5.1f}    {10 ** (f_db / 10):8.4f}     {te:8.1f}")
    CHECK_CLOSE(te, T0 * (10 ** (f_db / 10) - 1), 1e-9, "T_e = T0(F - 1)")
snr_in, f_amp = 20.0, 3.0
snr_out = snr_in - f_amp
p_in = 10 ** (snr_in / 10)
snr_out_lin = p_in / (1 + float(radar.noise_temperature(f_amp)) / T0)
print(f"input SNR {snr_in:.1f} dB with source noise at T0, F = {f_amp:.1f} dB: output SNR {10 * math.log10(snr_out_lin):.2f} dB")
CHECK_CLOSE(10 * math.log10(snr_out_lin), snr_out, 1e-9, "SNR_out = SNR_in - F (dB) at T0")

example("4.4", "A receiver looking at cold sky")
f_lna = 1.5
te = float(radar.noise_temperature(f_lna))
for name, ta in (("antenna at T0", T0), ("antenna at 50 K", 50.0)):
    ts = ta + te
    print(f"{name:16s}: T_sys = T_a + T_e = {ts:6.1f} K   kT_sys = {10 * math.log10(K_EXACT * ts) + 30:8.2f} dBm/Hz")
gain = 10 * math.log10((T0 + te) / (50.0 + te))
print(f"noise floor lower by {gain:.2f} dB than the kT0F of the radar equation")
CHECK_CLOSE(T0 + te, T0 * 10 ** (f_lna / 10), 1e-9, "T0 + T_e = T0 F")
CHECK_CLOSE(gain, 10 * math.log10(409.62 / 169.62), 1e-4, "ratio of system temperatures (hand values)")

# --- Friis -------------------------------------------------------------------
STAGES = {"LNA": (1.5, 20.0), "mixer": (8.0, -8.0), "IF amp": (6.0, 30.0)}

example("4.5", "Friis's formula, stage by stage")
nf = [STAGES[s][0] for s in ("LNA", "mixer", "IF amp")]
g = [STAGES[s][1] for s in ("LNA", "mixer", "IF amp")]
g_before = [1.0, 10 ** (g[0] / 10), 10 ** ((g[0] + g[1]) / 10)]
print("stage     F (dB)  G (dB)   T_i (K)    gain before   T_i/(gain before) (K)")
total = 0.0
for (name, (fi, gi)), gb in zip(STAGES.items(), g_before):
    ti = T0 * (10 ** (fi / 10) - 1)
    total += ti / gb
    print(f"{name:8s} {fi:6.1f}  {gi:6.1f}  {ti:8.1f}    {gb:9.3f}      {ti / gb:8.2f}")
f_friis = radar.friis_noise_figure(nf, g)
print(f"sum T_e = {total:.1f} K;  F = 1 + T_e/T0 = {10 * math.log10(1 + total / T0):.3f} dB;"
      f"  friis_noise_figure: {f_friis:.3f} dB")
CHECK_CLOSE(f_friis, 10 * math.log10(1 + total / T0), 1e-9, "Friis F = 1 + sum T_i/G_before / T0")
CHECK_CLOSE(f_friis, 2.185, 5e-4, "2.185 dB")
CHECK_CLOSE(total, 189.6, 0.05 / 189.6, "189.6 K")

example("4.6", "Order matters: the mixer first")
rows = (("LNA, mixer, IF amp", ("LNA", "mixer", "IF amp")),
        ("mixer, LNA, IF amp", ("mixer", "LNA", "IF amp")),
        ("1 dB cable, LNA, mixer, IF amp", None))
for label, order in rows:
    if order is None:
        nfs, gs = [1.0] + nf, [-1.0] + g
    else:
        nfs = [STAGES[s][0] for s in order]
        gs = [STAGES[s][1] for s in order]
    fdb = radar.friis_noise_figure(nfs, gs)
    print(f"{label:32s} F = {fdb:6.3f} dB   T_e = {float(radar.noise_temperature(fdb)):7.1f} K")
f_mix = radar.friis_noise_figure([8.0, 1.5, 6.0], [-8.0, 20.0, 30.0])
f_hand = 10 ** 0.8 + (10 ** 0.15 - 1) / 10 ** -0.8 + (10 ** 0.6 - 1) / 10 ** 1.2
CHECK_CLOSE(f_mix, 10 * math.log10(f_hand), 1e-9, "mixer first, written out")
f_cable = radar.friis_noise_figure([1.0] + nf, [-1.0] + g)
CHECK_CLOSE(f_cable, 1.0 + f_friis, 1e-9, "a lossy line at T0 in front adds its loss in dB")
CHECK_CLOSE(f_mix - f_friis, 7.4, 0.01, "reordering costs 7.4 dB")
CHECK_CLOSE(10 ** ((f_mix - f_friis) / 40), 1.53, 0.005, "a factor 1.53 in range")

example("4.7", "A Monte Carlo receiver")
n_mc = 400_000
rng = np.random.default_rng(4)
print(f"each stage adds noise kT0B(F_i - 1), then multiplies by G_i; {n_mc} complex samples")
for label, order in rows[:2]:
    nfs = [STAGES[s][0] for s in order]
    gs = [STAGES[s][1] for s in order]
    fdb = radar.friis_noise_figure(nfs, gs)
    f_sim = radar.simulate_receiver_cascade(nfs, gs, n_mc, rng)
    tol = 3 / math.sqrt(n_mc)
    print(f"{label:20s} Friis {fdb:.3f} dB   simulated {10 * math.log10(f_sim):.3f} dB"
          f"   (3 s.e. = {100 * tol:.2f} %)")
    CHECK_CLOSE(f_sim, 10 ** (fdb / 10), tol * 10 ** (fdb / 10), f"{label}: simulation within 3 s.e.")


# =============================================================================
# 4.2 The statistics of the envelope
# =============================================================================

example("4.8", "Complex Gaussian noise")
rng = np.random.default_rng(8)
n_s = 200_000
noise = radar.complex_noise(n_s, power=2.0, rng=rng)       # sigma^2 = 1 per quadrature
vi, vq = float(np.var(noise.real)), float(np.var(noise.imag))
cov = float(np.mean(noise.real * noise.imag))
pw = float(np.mean(np.abs(noise) ** 2))
e_zz = complex(np.mean(noise ** 2))
print(f"{n_s} samples, sigma^2 = 1 per quadrature")
print(f"var(I) = {vi:.4f}  var(Q) = {vq:.4f}  E[IQ] = {cov:+.4f}  E|n|^2 = {pw:.4f}  |E[n^2]| = {abs(e_zz):.4f}")
se_var = math.sqrt(2.0 / n_s)
CHECK_CLOSE(vi, 1.0, 3 * se_var, "var(I) = sigma^2 within 3 s.e.")
CHECK_CLOSE(vq, 1.0, 3 * se_var, "var(Q) = sigma^2 within 3 s.e.")
CHECK_CLOSE(cov, 0.0, 3 / math.sqrt(n_s), "E[IQ] = 0 within 3 s.e.")
CHECK_CLOSE(pw, 2.0, 3 * 2 / math.sqrt(n_s), "E|n|^2 = 2 sigma^2 within 3 s.e.")
CHECK(abs(e_zz) < 3 * math.sqrt(2.0 / n_s), "circular: E[n^2] = 0 within 3 s.e.")

example("4.9", "Moments of the Rayleigh envelope")
r = np.abs(noise)
mean_th, med_th, rms_th = math.sqrt(math.pi / 2), math.sqrt(2 * math.log(2)), math.sqrt(2.0)
mean_q = integrate.quad(lambda x: x * float(radar.rician_pdf(x, 0.0)), 0, np.inf)[0]
norm_q = integrate.quad(lambda x: float(radar.rician_pdf(x, 0.0)), 0, np.inf)[0]
print("                 closed form   quadrature   simulated")
print(f"integral of p0    1             {norm_q:.6f}")
print(f"mean  E r         {mean_th:.6f}      {mean_q:.6f}     {float(np.mean(r)):.4f}")
print(f"median            {med_th:.6f}                   {float(np.median(r)):.4f}")
print(f"rms   sqrt(E r^2) {rms_th:.6f}                   {math.sqrt(float(np.mean(r ** 2))):.4f}")
CHECK_CLOSE(norm_q, 1.0, 1e-9, "Rayleigh density integrates to 1")
CHECK_CLOSE(mean_q, mean_th, 1e-9, "mean sigma sqrt(pi/2) by quadrature")
sd_r = math.sqrt(2 - math.pi / 2)
CHECK_CLOSE(float(np.mean(r)), mean_th, 3 * sd_r / math.sqrt(n_s), "simulated mean within 3 s.e.")
CHECK_CLOSE(float(np.median(r)), med_th, 0.01, "simulated median")
CHECK_CLOSE(float(radar.rician_pdf(1.0, 0.0)), math.exp(-0.5), 1e-12, "mode at r = sigma, p0(sigma) = e^-1/2")

example("4.10", "Noise power is exponential")
n_big = 2_000_000
p = np.abs(radar.complex_noise(n_big, 2.0, np.random.default_rng(10))) ** 2 / 2.0   # in units of 2 sigma^2
print(f"{n_big} samples")
print("level above mean noise power   P(|n|^2 > level) simulated   e^(-level)")
for lev_db in (0.0, 5.0, 10.0):
    lev = 10 ** (lev_db / 10)
    frac = float(np.mean(p > lev))
    print(f"   {lev_db:4.1f} dB ({lev:7.4f})            {frac:.3e}                {math.exp(-lev):.3e}")
    CHECK_CLOSE(frac, math.exp(-lev), mc_tol(math.exp(-lev), n_big), f"exponential tail at {lev_db} dB")
c = 4.0
print(f"P(r > {c:.0f} x median) = 2^(-{c * c:.0f}) = {2 ** (-c * c):.3e}")
CHECK_CLOSE(math.exp(-(c * med_th) ** 2 / 2), 2 ** (-c * c), 1e-15, "4 x median rule")


# --- Rice ---------------------------------------------------------------------

example("4.11", "The Rice density against a histogram")
rng = np.random.default_rng(11)
A = 3.0
env = np.abs(A + radar.complex_noise(n_s, 2.0, rng))
edges = np.arange(0.0, 8.5, 1.0)
counts = np.histogram(env, bins=edges)[0] / n_s
print(f"A = {A:.0f} sigma, {n_s} samples")
print("bin          simulated   integral of p1")
worst = 0.0
for lo, hi, cnt in zip(edges[:-1], edges[1:], counts):
    q = integrate.quad(lambda x: float(radar.rician_pdf(x, A)), lo, hi)[0]
    worst = max(worst, abs(cnt - q) / math.sqrt(max(q * (1 - q), 1e-12) / n_s))
    print(f"[{lo:.0f}, {hi:.0f})       {cnt:.5f}     {q:.5f}")
norm1 = integrate.quad(lambda x: float(radar.rician_pdf(x, A)), 0, np.inf)[0]
m2 = integrate.quad(lambda x: x * x * float(radar.rician_pdf(x, A)), 0, np.inf)[0]
print(f"integral of p1 = {norm1:.6f};  E r^2 = {m2:.4f} = A^2 + 2 sigma^2 = {A * A + 2:.0f};"
      f"  simulated {float(np.mean(env ** 2)):.4f}")
CHECK(worst < 4.0, "every bin within 4 s.e. (worst %.2f)", worst)
CHECK_CLOSE(norm1, 1.0, 1e-9, "Rice density integrates to 1")
CHECK_CLOSE(m2, A * A + 2.0, 1e-8, "E r^2 = A^2 + 2 sigma^2")
CHECK_CLOSE(float(np.mean(env ** 2)), A * A + 2, 3 * math.sqrt(4 + 4 * A * A) / math.sqrt(n_s), "simulated E r^2")

example("4.12", "From Rice to Gaussian at high SNR")
A = 6.0
mean6 = integrate.quad(lambda x: x * float(radar.rician_pdf(x, A)), 0, np.inf)[0]
var6 = A * A + 2 - mean6 ** 2
print(f"A = {A:.0f} sigma: E r = {mean6:.4f} (A + sigma^2/(2A) = {A + 1 / (2 * A):.4f}),"
      f" std r = {math.sqrt(var6):.4f} sigma")
print("r/sigma   Rice p1(r)   Gaussian N(A, sigma^2)")
for x in (4.0, 5.0, 6.0, 7.0, 8.0):
    print(f"  {x:.0f}       {float(radar.rician_pdf(x, A)):.5f}      {math.exp(-(x - A) ** 2 / 2) / math.sqrt(2 * math.pi):.5f}")
CHECK_CLOSE(mean6, A + 1 / (2 * A), 2e-3, "E r ~ A + sigma^2/(2A)")
CHECK_CLOSE(math.sqrt(var6), 1.0, 0.02, "std r ~ sigma")
for x in (4.0, 5.0, 7.0, 8.0):
    approx = math.sqrt(x / A) * math.exp(-(x - A) ** 2 / 2) / math.sqrt(2 * math.pi) * (1 + 1 / (8 * x * A))
    CHECK_CLOSE(float(radar.rician_pdf(x, A)), approx, 1e-3, f"Rice ~ sqrt(r/A) x Gaussian at r = {x}")
z = 36.0
CHECK_CLOSE(float(radar.rician_pdf(6.0, 6.0)), 6.0 * (1 + 1 / (8 * z) + 9 / (128 * z * z)) / math.sqrt(2 * math.pi * z),
            1e-6, "peak value from the I0 asymptotic series")

example("4.13", "The chi-square view")
rng = np.random.default_rng(13)
A = 3.0
x = np.abs(A + radar.complex_noise(n_s, 2.0, rng)) ** 2         # sigma = 1, so r^2/sigma^2 = r^2
lam = A * A
print(f"r^2/sigma^2 with A = {A:.0f} sigma: noncentral chi-square, 2 dof, noncentrality A^2/sigma^2 = {lam:.0f}")
print(f"mean     simulated {float(np.mean(x)):.3f}   theory 2 + lambda = {2 + lam:.0f}")
print(f"variance simulated {float(np.var(x)):.3f}   theory 4 + 4 lambda = {4 + 4 * lam:.0f}")
print("x        P(r^2 > x) ncx2     integral of the Rice density above sqrt(x)")
for xv in (5.0, 10.0, 20.0):
    sf = float(stats.ncx2.sf(xv, 2, lam))
    q = integrate.quad(lambda rr: float(radar.rician_pdf(rr, A)), math.sqrt(xv), np.inf)[0]
    print(f"{xv:4.0f}     {sf:.6f}             {q:.6f}")
    CHECK_CLOSE(sf, q, 1e-9, f"ncx2 tail = Rice tail at x = {xv}")
CHECK_CLOSE(float(np.mean(x)), 2 + lam, 3 * math.sqrt(4 + 4 * lam) / math.sqrt(n_s), "mean within 3 s.e.")
CHECK_CLOSE(float(np.var(x)), 4 + 4 * lam, 0.05, "variance within 5 %")


# =============================================================================
# 4.3 The Neyman-Pearson threshold
# =============================================================================

example("4.14", "Moving the threshold trades the two errors")
A = 3.0
print(f"A = {A:.0f} sigma (single-sample SNR {10 * math.log10(A * A / 2):.2f} dB)")
print("T/sigma    P_fa = e^(-T^2/2)     P_d = Q1(A, T)    P_miss")
for tv in (2.0, 3.0, 4.0, 5.0):
    pfa_t = math.exp(-tv * tv / 2)
    pd_t = float(radar.marcum_q(A, tv))
    print(f"  {tv:.0f}         {pfa_t:.4e}            {pd_t:.5f}          {1 - pd_t:.5f}")
    q = integrate.quad(lambda rr: float(radar.rician_pdf(rr, A)), tv, np.inf)[0]
    CHECK_CLOSE(pd_t, q, 1e-9, f"P_d by quadrature at T = {tv}")

example("4.15", "The likelihood ratio grows with r")
A = 3.0
print(f"A = {A:.0f} sigma: Lambda(r) = p1/p0 = e^(-A^2/2) I0(A r)")
lr_prev = 0.0
for rv in (0.0, 1.0, 1.5, 2.0, 3.0, 4.0, float(radar.envelope_threshold(PFA))):
    lr = math.exp(-A * A / 2) * float(special.i0(A * rv))
    ratio = float(radar.rician_pdf(rv, A) / radar.rician_pdf(rv, 0.0)) if rv > 0 else lr
    print(f"  r = {rv:6.4f}   Lambda = {lr:.5g}")
    CHECK_CLOSE(ratio, lr, 1e-9, f"Lambda = ratio of the two densities at r = {rv}")
    CHECK(lr > lr_prev, "Lambda increases with r")
    lr_prev = lr
r_one = optimize.brentq(lambda rr: math.exp(-A * A / 2) * float(special.i0(A * rr)) - 1.0, 0.1, 5.0)
print(f"Lambda = 1 at r = {r_one:.4f} sigma")
CHECK_CLOSE(math.exp(-A * A / 2) * float(special.i0(A * r_one)), 1.0, 1e-9, "root of Lambda = 1")

example("4.16", "Averaging over the unknown phase")
A, rv = 3.0, 2.5
phi = 2 * np.pi * np.arange(4096) / 4096
print(f"A = {A:.0f} sigma, |z| = {rv} sigma: phase-averaged likelihood ratio for several arg z")
for th in (0.0, 1.0, 2.5):
    zz = rv * np.exp(1j * th)
    lr_avg = float(np.mean(np.exp(-(np.abs(zz - A * np.exp(1j * phi)) ** 2 - abs(zz) ** 2) / 2)))
    print(f"  arg z = {th:3.1f} rad   (1/2pi) int p1(z|phi)/p0(z) dphi = {lr_avg:.8f}")
    CHECK_CLOSE(lr_avg, math.exp(-A * A / 2) * float(special.i0(A * rv)), 1e-12, "phase average = e^(-A^2/2) I0(A|z|)")
print(f"  e^(-A^2/2) I0(A|z|) = {math.exp(-A * A / 2) * float(special.i0(A * rv)):.8f}")


# --- the threshold and the Marcum Q function ---------------------------------

example("4.17", "The threshold for P_fa = 1e-6")
t6 = float(radar.envelope_threshold(PFA))
tail = integrate.quad(lambda rr: float(radar.rician_pdf(rr, 0.0)), t6, np.inf)[0]
print(f"T = sigma sqrt(-2 ln P_fa) = {t6:.4f} sigma;  integral of p0 above T = {tail:.6e}")
print(f"in power: T^2/(2 sigma^2) = -ln P_fa = {t6 * t6 / 2:.4f}, i.e. {10 * math.log10(t6 * t6 / 2):.2f} dB above the mean noise power")
CHECK_CLOSE(tail / PFA, 1.0, 1e-6, "Rayleigh tail above T = P_fa")
CHECK_CLOSE(t6, math.sqrt(2 * math.log(1e6)), 1e-12, "T = sqrt(2 ln 1e6)")
rng = np.random.default_rng(5)
n_fa = 1_000_000
p_mc = radar.monte_carlo_detection_probability(0.0, 1e-3, n_fa, rng=rng)
print(f"Monte Carlo at P_fa = 1e-3: {n_fa} noise samples, measured {p_mc:.6f} (3 s.e. = {mc_tol(1e-3, n_fa):.5f})")
CHECK_CLOSE(p_mc, 1e-3, mc_tol(1e-3, n_fa), "measured P_fa within 3 s.e.")

example("4.18", "The Marcum Q function")
A = 3.0
q_mod = float(radar.marcum_q(A, t6))
q_int = integrate.quad(lambda rr: float(radar.rician_pdf(rr, A)), t6, np.inf)[0]
print(f"A = 3 sigma, T = {t6:.4f} sigma: marcum_q = {q_mod:.6f}, integral of the Rice density = {q_int:.6f}")
CHECK_CLOSE(q_mod, q_int, 1e-9, "Marcum Q = integral of the Rice pdf")
CHECK_CLOSE(q_mod, 0.016545, 5e-7, "0.016545")
for a_v in (5.0, 7.0):
    print(f"A = {a_v:.0f} sigma: P_d = {float(radar.marcum_q(a_v, t6)):.6f}")
    q_int = integrate.quad(lambda rr: float(radar.rician_pdf(rr, a_v)), t6, np.inf)[0]
    CHECK_CLOSE(float(radar.marcum_q(a_v, t6)), q_int, 1e-9, f"Marcum Q at A = {a_v}")
CHECK_CLOSE(float(radar.marcum_q(0.0, t6)), PFA, 1e-15, "Q1(0, T) = P_fa")

example("4.19", "Receiver operating characteristics")
pfas = (1e-2, 1e-4, 1e-6, 1e-8)
print("SNR (dB)   P_d at P_fa = " + "      ".join(f"{p:.0e}" for p in pfas))
for s_db in (6, 9, 12, 15):
    vals = [float(radar.detection_probability(10 ** (s_db / 10), p)) for p in pfas]
    print(f"  {s_db:3d}             " + "       ".join(f"{v:.4f}" for v in vals))
    for p, val in zip(pfas, vals):
        a_v = math.sqrt(2 * 10 ** (s_db / 10))
        tq = math.sqrt(-2 * math.log(p))
        q = integrate.quad(lambda rr: float(radar.rician_pdf(rr, a_v)), tq, np.inf)[0]
        CHECK_CLOSE(val, q, 1e-8, f"ROC point SNR {s_db} dB, P_fa {p:g}")


# --- the required SNR -------------------------------------------------------------

example("4.20", "The SNR for P_d = 0.9 at P_fa = 1e-6")
s1 = radar.required_snr_db(PD, PFA)
pd_at = float(radar.marcum_q(math.sqrt(2 * 10 ** (s1 / 10)), t6))
print(f"required_snr_db(0.9, 1e-6) = {s1:.3f} dB (A = {math.sqrt(2 * 10 ** (s1 / 10)):.4f} sigma);"
      f" Q1 there = {pd_at:.10f}")
CHECK_CLOSE(pd_at, PD, 1e-10, "Q1(sqrt(2 SNR), T) = 0.9")
rng = np.random.default_rng(20)
n_d = 100_000
pd_mc = radar.monte_carlo_detection_probability(10 ** (s1 / 10), PFA, n_d, rng=rng)
print(f"Monte Carlo, {n_d} trials: P_d = {pd_mc:.4f} (3 s.e. = {mc_tol(PD, n_d):.4f})")
CHECK_CLOSE(pd_mc, PD, mc_tol(PD, n_d), "Monte Carlo P_d within 3 s.e.")
r_ch1 = radar.max_detection_range(s1, 1e6, 40.0, 3e9, 1.0, 1e6, 3.0, 6.0)
print(f"Chapter 1 S-band radar, 1 m^2: R_max = {r_ch1 / 1e3:.2f} km at {s1:.2f} dB")
snr100 = 10 * math.log10(float(radar.radar_equation_snr(1e6, 40.0, 3e9, 1.0, 100e3, 1e6, 3.0, 6.0)))
CHECK_CLOSE(r_ch1, 100e3 * 10 ** ((snr100 - s1) / 40), 1e-9, "R_max from the R^4 law")

example("4.21", "Albersheim's formula")
a_ = math.log(0.62 / PFA)
b_ = math.log(PD / (1 - PD))
arg = a_ + 0.12 * a_ * b_ + 1.7 * b_
s_alb = float(radar.albersheim_snr_db(PD, PFA))
print(f"A = ln(0.62/P_fa) = {a_:.4f}   B = ln(P_d/(1 - P_d)) = {b_:.4f}")
print(f"A + 0.12AB + 1.7B = {arg:.4f};  (6.2 + 4.54/sqrt(1.44)) log10 of it = {s_alb:.3f} dB")
print(f"exact {s1:.3f} dB; Albersheim - exact = {s_alb - s1:+.3f} dB")
CHECK_CLOSE(s_alb, (6.2 + 4.54 / 1.2) * math.log10(arg), 1e-12, "Albersheim written out")
CHECK(abs(s_alb - s1) < 0.2, "within the stated 0.2 dB")

example("4.22", "Rare false alarms are cheap")
print("  P_fa     T/sigma   exact (dB)   Albersheim (dB)   step from previous row (dB)")
worst = 0.0
prev = None
steps = []
for e in (3, 4, 6, 8, 10, 12):
    pf = 10.0 ** -e
    s = radar.required_snr_db(PD, pf)
    sa = float(radar.albersheim_snr_db(PD, pf))
    worst = max(worst, abs(sa - s))
    step = "" if prev is None else f"{s - prev:+.2f}"
    if prev is not None:
        steps.append(s - prev)
    print(f"  1e-{e:<3d}   {float(radar.envelope_threshold(pf)):6.3f}     {s:6.2f}        {sa:6.2f}           {step}")
    CHECK_CLOSE(float(radar.detection_probability(10 ** (s / 10), pf)), PD, 1e-10, f"P_d = 0.9 at 1e-{e}")
    prev = s
d612 = radar.required_snr_db(PD, 1e-12) - s1
print(f"1e-6 -> 1e-12: +{d612:.2f} dB; Albersheim within {worst:.3f} dB of exact in every row")
CHECK_CLOSE(d612, 2.55, 0.005, "six decades cost 2.55 dB")
CHECK(worst < 0.1, "Albersheim within 0.1 dB from 1e-3 to 1e-12")
CHECK(all(b < a for a, b in zip(steps[1:], steps[2:])), "each further factor 100 costs less")

example("4.23", "False alarms per hour at an approach radar")
cells = round(100e3 / 75.0)
prf = 1000.0
rate = cells * prf
print(f"{cells} range cells x PRF {prf:.0f} Hz = {rate:.3g} threshold tests per second")
print(f"P_fa = 1e-6: {rate * PFA:.3f} false alarms per second, one every {1 / (rate * PFA):.2f} s")
pfa_h = 1.0 / (3600 * rate)
d_h = radar.required_snr_db(PD, pfa_h) - s1
print(f"one per hour needs P_fa = {pfa_h:.3e} (T = {float(radar.envelope_threshold(pfa_h)):.3f} sigma), costing +{d_h:.2f} dB")
CHECK_CLOSE(rate * pfa_h * 3600, 1.0, 1e-12, "one false alarm per hour")
CHECK_CLOSE(d_h, float(radar.albersheim_snr_db(PD, pfa_h) - radar.albersheim_snr_db(PD, PFA)), 0.1,
            "Albersheim estimate of the same step")


# =============================================================================
# 4.4 Integrating several pulses
# =============================================================================

example("4.24", "Coherent integration gains N")
rng = np.random.default_rng(24)
n_p, trials = 10, 100_000
A = 1.0
z = A + radar.complex_noise((trials, n_p), 2.0, rng)          # sigma^2 = 1 per quadrature
zsum = np.sum(z, axis=1)
sig_p = abs(n_p * A) ** 2
noise_p = float(np.mean(np.abs(zsum - n_p * A) ** 2))
snr1 = A * A / 2.0
snrn = sig_p / noise_p
print(f"N = {n_p}, A = {A:.0f} sigma: per-pulse SNR {10 * math.log10(snr1):.2f} dB;"
      f" after the sum: signal {sig_p:.0f}, noise {noise_p:.3f}, SNR {10 * math.log10(snrn):.2f} dB")
print(f"gain {10 * math.log10(snrn / snr1):.2f} dB (10 log10 N = {10 * math.log10(n_p):.2f} dB)")
CHECK_CLOSE(noise_p, 2.0 * n_p, 3 * 2.0 * n_p / math.sqrt(trials), "noise power of the sum = 2 N sigma^2")
s_coh = s1 - 10 * math.log10(n_p)
pd_coh = float(radar.marcum_q(math.sqrt(2 * n_p * 10 ** (s_coh / 10)), t6))
print(f"for P_d = 0.9 at 1e-6: {s_coh:.2f} dB per pulse; Marcum P_d of the sum = {pd_coh:.6f}")
CHECK_CLOSE(pd_coh, PD, 1e-9, "coherent sum at SNR_1 - 10 dB meets P_d = 0.9")
amp = math.sqrt(2 * 10 ** (s_coh / 10))
zz = np.sum(amp + radar.complex_noise((trials, n_p), 2.0, rng), axis=1)
pd_sim = float(np.mean(np.abs(zz) > t6 * math.sqrt(n_p)))
print(f"simulated coherent detector, {trials} trials: P_d = {pd_sim:.4f}")
CHECK_CLOSE(pd_sim, PD, mc_tol(PD, trials), "coherent Monte Carlo within 3 s.e.")

example("4.25", "A phase drift spoils the sum")
n_p = 10
print(f"N = {n_p}: loss |sum e^(i 2 pi f m T)|^2 / N^2 for a frequency offset f")
for ft in (0.0, 0.025, 0.05, 0.075, 0.1):
    m = np.arange(n_p)
    loss = abs(np.sum(np.exp(2j * np.pi * ft * m))) ** 2 / n_p ** 2
    closed = 1.0 if ft == 0 else (math.sin(math.pi * n_p * ft) / (n_p * math.sin(math.pi * ft))) ** 2
    shown = f"{10 * math.log10(loss):7.2f} dB" if loss > 1e-12 else "   null (exact zero)"
    print(f"  f T = {ft:5.3f} (offset {ft * n_p:4.2f} bin)   loss {shown}")
    CHECK_CLOSE(loss, closed, 1e-12, f"Dirichlet kernel at fT = {ft}")
v_half = 0.05 * 1e3 * float(radar.wavelength(3e9)) / 2
print(f"S band, PRF 1 kHz: half a bin (f T = 0.05) is a radial speed of {v_half:.2f} m/s")
CHECK_CLOSE(float(radar.doppler_shift(v_half, 3e9)), 50.0, 1e-9, "f_D = 2v/lambda = 50 Hz")

# --- noncoherent ---------------------------------------------------------------

example("4.26", "The threshold of a sum of ten square-law samples")
n_p = 10
eta = float(special.gammainccinv(n_p, PFA))
series = math.exp(-eta) * sum(eta ** k / math.factorial(k) for k in range(n_p))
print(f"N = {n_p}, P_fa = 1e-6: threshold eta = {eta:.4f} (mean noise power per pulse = 1)")
print(f"P(sum > eta) = e^-eta sum_k<N eta^k/k! = {series:.6e};  eta/N = {eta / n_p:.4f}"
      f" ({10 * math.log10(eta / n_p):.2f} dB) against {t6 * t6 / 2:.4f} ({10 * math.log10(t6 * t6 / 2):.2f} dB) for one pulse")
CHECK_CLOSE(series / PFA, 1.0, 1e-9, "Poisson-sum form of the gamma tail")
rng = np.random.default_rng(26)
eta3 = float(special.gammainccinv(n_p, 1e-3))
pfa_mc = radar.monte_carlo_detection_probability(0.0, 1e-3, 400_000, n_pulses=n_p, rng=rng)
print(f"check at P_fa = 1e-3 (eta = {eta3:.4f}): Monte Carlo of 400000 sums gives {pfa_mc:.5f}")
CHECK_CLOSE(pfa_mc, 1e-3, mc_tol(1e-3, 400_000), "Monte Carlo P_fa of the 10-pulse sum")

example("4.27", "Integration gain and integration loss")
print("  N    exact (dB/pulse)   gain (dB)   10 log10 N   loss (dB)   Albersheim (dB/pulse)")
gains = {}
for n_p in (1, 2, 4, 10, 30, 100):
    s = radar.required_snr_db(PD, PFA, n_p)
    gains[n_p] = s1 - s
    print(f"{n_p:4d}      {s:6.2f}          {s1 - s:5.2f}       {10 * math.log10(n_p):5.2f}      "
          f"{10 * math.log10(n_p) - (s1 - s):5.2f}          {float(radar.albersheim_snr_db(PD, PFA, n_p)):6.2f}")
    CHECK(5 * math.log10(n_p) - 1e-9 <= s1 - s <= 10 * math.log10(n_p) + 1e-9, "gain between sqrt(N) and N")
s10 = radar.required_snr_db(PD, PFA, 10)
rng = np.random.default_rng(27)
pd10 = radar.monte_carlo_detection_probability(10 ** (s10 / 10), PFA, 40_000, n_pulses=10, rng=rng)
print(f"N = 10 at {s10:.2f} dB/pulse: Monte Carlo of 40000 dwells gives P_d = {pd10:.4f} (3 s.e. = {mc_tol(PD, 40000):.4f})")
CHECK_CLOSE(pd10, PD, mc_tol(PD, 40_000), "Monte Carlo P_d at the noncoherent requirement")
eta10 = float(special.gammainccinv(10, PFA))
CHECK_CLOSE(float(stats.ncx2.sf(2 * eta10, 20, 20 * 10 ** (s10 / 10))), PD, 1e-9, "noncentral chi-square 2N, 2N SNR")
CHECK_CLOSE(gains[10], 7.92, 0.005, "gain 7.92 dB at N = 10")
CHECK_CLOSE(10 - gains[10], 2.08, 0.005, "loss 2.08 dB at N = 10")

example("4.28", "Linear against square-law detection")
s_lin1 = linear_detector_snr_db(PD, PFA, 1)
s_lin10 = linear_detector_snr_db(PD, PFA, 10)
s_alb10 = float(radar.albersheim_snr_db(PD, PFA, 10))
print("N = 1:  square law {:.2f}  linear (convolution) {:.2f} dB".format(s1, s_lin1))
print("N = 10: square law {:.2f}  linear (convolution) {:.2f}  Albersheim {:.2f} dB/pulse".format(s10, s_lin10, s_alb10))
print(f"Albersheim - square law = {s_alb10 - s10:+.2f} dB;  Albersheim - linear = {s_alb10 - s_lin10:+.2f} dB")
CHECK_CLOSE(s_lin1, s1, 0.01, "one pulse: the detectors are equivalent")
CHECK(abs(s_alb10 - s_lin10) < 0.2, "Albersheim within 0.2 dB of the linear detector")
CHECK(0.0 < s10 - s_lin10 < 0.3, "linear detector slightly better than square law at N = 10")


# --- the budget ---------------------------------------------------------------

example("4.29", "Detection range with one and ten pulses")
budget = dict(peak_power=1e6, gain_db=40.0, frequency=3e9, rcs=1.0, bandwidth=1e6, noise_figure_db=3.0, losses_db=6.0)
r1 = radar.max_detection_range(s1, **budget)
rc = radar.max_detection_range(s_coh, **budget)
rn = radar.max_detection_range(s10, **budget)
print(f"S-band radar of Chapter 1, 1 m^2, P_d = 0.9, P_fa = 1e-6")
print(f"  one pulse            {s1:6.2f} dB   R_max = {r1 / 1e3:6.1f} km")
print(f"  10 pulses coherent   {s_coh:6.2f} dB   R_max = {rc / 1e3:6.1f} km  (x {rc / r1:.3f})")
print(f"  10 pulses noncoh.    {s10:6.2f} dB   R_max = {rn / 1e3:6.1f} km  (x {rn / r1:.3f})")
CHECK_CLOSE(rc / r1, 10 ** 0.25, 1e-9, "coherent: range x 10^(10/40)")
CHECK_CLOSE(rn / r1, 10 ** ((s1 - s10) / 40), 1e-9, "noncoherent: range x 10^(gain/40)")

example("4.30", "Fluctuating targets and ten pulses")
n_p = 10
s_mean = 10 ** (s10 / 10)
rng = np.random.default_rng(30)
eta = float(special.gammainccinv(n_p, PFA))
sw1 = integrate.quad(lambda s: float(radar.detection_probability(s, PFA, n_p)) * math.exp(-s / s_mean) / s_mean,
                     0, 60 * s_mean, limit=200)[0]
sw2 = float(special.gammaincc(n_p, eta / (1 + s_mean)))
print(f"N = {n_p}, mean SNR {s10:.2f} dB per pulse, P_fa = 1e-6")
print("case                          closed form / quadrature    Monte Carlo (40000)")
for case, val in ((0, float(radar.detection_probability(s_mean, PFA, n_p))), (1, sw1), (2, sw2)):
    mc = radar.monte_carlo_detection_probability(s_mean, PFA, 40_000, n_pulses=n_p, swerling=case, rng=rng)
    name = {0: "steady (Swerling 0)", 1: "Swerling 1 (scan to scan)", 2: "Swerling 2 (pulse to pulse)"}[case]
    print(f"{name:30s} {val:.4f}                      {mc:.4f}")
    CHECK_CLOSE(mc, val, mc_tol(val, 40_000), f"Swerling {case} Monte Carlo within 3 s.e.")
CHECK(sw1 < sw2 < PD + 1e-9, "Swerling 1 < Swerling 2 < steady at P_d = 0.9")

example("4.31", "A wrong noise estimate")
print("threshold set for P_fa = 1e-6 with an assumed noise power; true noise power differs by:")
for err_db in (-1.0, 0.5, 1.0, 3.0):
    gfac = 10 ** (err_db / 10)
    pf = PFA ** (1 / gfac)
    print(f"  {err_db:+4.1f} dB   actual P_fa = {pf:.3e}  ({pf / PFA:9.4g} x)")
    CHECK_CLOSE(pf, math.exp(-(t6 * t6 / 2) / gfac), 1e-18, "P_fa = exp(-eta/g)")
rng = np.random.default_rng(31)
noise_hi = radar.complex_noise(2_000_000, 2 * 10 ** 0.1, rng)
meas = float(np.mean(np.abs(noise_hi) > float(radar.envelope_threshold(1e-4))))
pred = 1e-4 ** (1 / 10 ** 0.1)
print(f"Monte Carlo: threshold for 1e-4, noise 1 dB high, 2000000 samples: {meas:.3e} (predicted {pred:.3e})")
CHECK_CLOSE(meas, pred, mc_tol(pred, 2_000_000), "1 dB noise error, Monte Carlo")


# =============================================================================
# Exercise answers
# =============================================================================
print("\n--- Exercise answers")
# 4.1
p1 = float(radar.watts_to_dbm(radar.thermal_noise_power(1e6, 3.0)))
print(f"4.1  B = 1 MHz, F = 3 dB: {p1:.2f} dBm")
CHECK_CLOSE(p1, -110.98, 0.005, "Ex 4.1")
# 4.2
fx = optimize.brentq(lambda f: (H_EXACT * f / (K_EXACT * T0)) / math.expm1(H_EXACT * f / (K_EXACT * T0)) - 0.99, 1e9, 1e13)
print(f"4.2  Planck factor 0.99 at f = {fx / 1e9:.1f} GHz")
CHECK_CLOSE(fx / 1e9, 0.02 * K_EXACT * T0 / H_EXACT / 1e9, 0.01, "Ex 4.2 approx x = 0.02")
# 4.3
voc = math.sqrt(4 * K_EXACT * T0 * 50 * 1e6)
print(f"4.3  open-circuit rms voltage of 50 ohm, 1 MHz: {voc * 1e6:.4f} uV; available power {voc ** 2 / (4 * 50):.4e} W")
CHECK_CLOSE(voc ** 2 / (4 * 50), K_EXACT * T0 * 1e6, 1e-27, "Ex 4.3 kTB")
# 4.4
print(f"4.4  F = 2 dB: T_e = {float(radar.noise_temperature(2.0)):.1f} K; T_e = 50 K: F = {10 * math.log10(1 + 50 / T0):.3f} dB")
CHECK_CLOSE(float(radar.noise_temperature(2.0)), 169.6, 0.06 / 169.6, "Ex 4.4a")
# 4.6
ts6 = 50.0 + float(radar.noise_temperature(1.5))
print(f"4.6  noise floor at 50 K sky, F = 1.5 dB, 1 MHz: {10 * math.log10(K_EXACT * ts6 * 1e6) + 30:.2f} dBm")
CHECK_CLOSE(10 * math.log10(K_EXACT * ts6 * 1e6) + 30, 10 * math.log10(K_EXACT * 169.6205 * 1e6) + 30, 1e-4, "Ex 4.6")
# 4.7
t2 = float(radar.noise_temperature(f_friis))
print(f"4.7  T_e of the LNA-first cascade = {t2:.1f} K")
CHECK_CLOSE(t2, total, 1e-9, "Ex 4.7")
# 4.9
g_need = optimize.brentq(lambda gdb: radar.friis_noise_figure([1.5, 8.0, 6.0], [gdb, -8.0, 30.0]) - 1.6, 0.0, 60.0)
print(f"4.9  LNA gain for a cascade within 0.1 dB of the LNA's 1.5 dB: {g_need:.2f} dB")
CHECK_CLOSE(radar.friis_noise_figure([1.5, 8.0, 6.0], [g_need, -8.0, 30.0]), 1.6, 1e-9, "Ex 4.9")
# 4.12
print(f"4.12 P(|n|^2 > 10 x mean) = e^-10 = {math.exp(-10):.3e}")
# 4.15 (Rayleigh median / mean)
print(f"4.13 median/mean of the Rayleigh = {med_th / mean_th:.4f}")
CHECK_CLOSE(med_th / mean_th, 0.9394, 5e-5, "Ex 4.13")
# 4.18
p_fa18 = math.exp(-r_one ** 2 / 2)
p_d18 = float(radar.marcum_q(3.0, r_one))
print(f"4.18 equal priors, A = 3 sigma: threshold {r_one:.4f} sigma, P_fa = {p_fa18:.4f}, P_d = {p_d18:.4f}")
CHECK_CLOSE(p_d18, integrate.quad(lambda rr: float(radar.rician_pdf(rr, 3.0)), r_one, np.inf)[0], 1e-9, "Ex 4.18")
# 4.19
print(f"4.19 T/sigma at 1e-3 = {float(radar.envelope_threshold(1e-3)):.3f}; at 1e-9 = {float(radar.envelope_threshold(1e-9)):.3f}")
CHECK_CLOSE(float(radar.envelope_threshold(1e-3)), math.sqrt(6 * math.log(10)), 1e-12, "Ex 4.19")
# 4.21
pd_s1_pfa3 = float(radar.detection_probability(10 ** (s1 / 10), 1e-3))
print(f"4.21 P_d at {s1:.2f} dB with P_fa = 1e-3: {pd_s1_pfa3:.4f}")
# 4.22
d8 = radar.required_snr_db(PD, 1e-8) - s1
print(f"4.22 1e6 cells/s: every {1 / (1e6 * 1e-6):.0f} s at 1e-6, every {1 / (1e6 * 1e-8):.0f} s at 1e-8; +{d8:.2f} dB")
CHECK_CLOSE(d8, 1.04, 0.005, "Ex 4.22")
CHECK_CLOSE(d8, float(radar.albersheim_snr_db(PD, 1e-8) - radar.albersheim_snr_db(PD, 1e-6)), 0.1, "Ex 4.22 Albersheim")
# 4.23
for pdv in (0.5, 0.99):
    print(f"4.23 P_d = {pdv}: exact {radar.required_snr_db(pdv, PFA):.2f} dB, Albersheim {float(radar.albersheim_snr_db(pdv, PFA)):.2f} dB")
CHECK_CLOSE(radar.required_snr_db(0.5, PFA), float(radar.albersheim_snr_db(0.5, PFA)), 0.2, "Ex 4.23 P_d 0.5")
# 4.27
print(f"4.27 noncoherent N = 100: gain {gains[100]:.2f} dB, loss {20 - gains[100]:.2f} dB")
# 4.30
print(f"4.30 coherent 10 pulses: range factor 10^(1/4) = {10 ** 0.25:.3f}; 16 pulses: {16 ** 0.25:.3f}")
CHECK_CLOSE(10 * math.log10(16), 12.04, 0.005, "Ex 4.30: 16 pulses = 12.04 dB")
# 4.31
pf05 = PFA ** (1 / 10 ** 0.05)
print(f"4.31 noise 0.5 dB high: P_fa = {pf05:.3e}")
CHECK_CLOSE(pf05, math.exp(-math.log(1e6) / 10 ** 0.05), 1e-18, "Ex 4.31")
# 4.32
pd_hi = float(radar.marcum_q(math.sqrt(2 * 10 ** (s1 / 10)), t6 * 10 ** 0.05))
print(f"4.32 estimate 1 dB high, target at {s1:.2f} dB: P_d = {pd_hi:.4f}")
CHECK_CLOSE(pd_hi, integrate.quad(lambda rr: float(radar.rician_pdf(rr, math.sqrt(2 * 10 ** (s1 / 10)))),
                                  t6 * 10 ** 0.05, np.inf)[0], 1e-9, "Ex 4.32 by quadrature")

# --- numbers stated in the prose (checked silently) -------------------------------
CHECK_CLOSE(1.5 / (15 * 360 / 60) * 1e3, 16.7, 0.05, "dwell of a 1.5 deg beam at 15 rpm, ms (= pulses at 1 kHz)")
CHECK_CLOSE(10 * math.log10(36 / 2), 12.55, 0.005, "A = 6 sigma is 12.55 dB")
CHECK_CLOSE(10 * math.log10(150e6 / 20e3), 38.75, 0.005, "SAR vs automotive bandwidth ratio")
CHECK_CLOSE(radar.watts_to_dbm(radar.thermal_noise_power(150e6, 3.5)) - radar.watts_to_dbm(radar.thermal_noise_power(20e3, 12.0)),
            30.25, 0.005, "SAR floor 30 dB above automotive")
CHECK_CLOSE(stats.norm.ppf(0.9), 1.28, 0.005, "Gaussian picture: 1.28 sigma for P_d = 0.9")
a_req = math.sqrt(2 * 10 ** (s1 / 10))
CHECK_CLOSE(a_req - t6, 1.20, 0.005, "echo 1.20 sigma above the threshold")
CHECK_CLOSE(1 / (2 * a_req), 0.08, 0.005, "Rice mean shift sigma^2/(2A)")
CHECK_CLOSE(20 * math.log10(float(radar.envelope_threshold(1e-9)) / float(radar.envelope_threshold(1e-3))), 4.8, 0.05,
            "Ex 4.19: 4.8 dB")
CHECK_CLOSE(float(radar.marcum_q(3.0, 2.0)) / float(radar.marcum_q(3.0, 5.0)), 29, 0.01, "P_d falls by 29")
CHECK_CLOSE(20 * math.log10(7 / 3), 7.4, 0.01, "3 to 7 sigma is 7.4 dB")
CHECK_CLOSE(1 / math.exp(-10), 22026, 1e-4, "one in 22,000")
CHECK_CLOSE(1 - float(radar.marcum_q(3.0, 1.0)), 0.011, 0.001, "about 1 % of Rice samples below sigma")
CHECK_CLOSE(10 * math.log10(409.6205 / 169.6205), 3.83, 0.005, "Ex 4.6 difference")
CHECK_CLOSE(10 ** 0.8, 6.3, 0.002, "1/G1 of the mixer")
CHECK_CLOSE(10 ** (gain / 10), 2.4, 0.01, "cold sky = 2.4 x transmitter power")
CHECK_CLOSE(float(radar.noise_temperature(1.5)) / float(radar.noise_temperature(0.5)), 3.38, 0.005, "more than triples")
CHECK_CLOSE(f_friis - 1.5, 0.685, 1e-3, "0.685 dB worse than the LNA")
CHECK_CLOSE(s10 - s_lin10, 0.18, 0.01, "linear detector 0.18 dB better at N = 10")
CHECK(abs(float(radar.albersheim_snr_db(0.99, PFA)) - radar.required_snr_db(0.99, PFA)) < 0.035, "Ex 4.23 within 0.03 dB")
CHECK_CLOSE(radar.required_snr_db(0.5, PFA), 11.24, 0.005, "Ex 4.24: 11.24 dB")

sys.exit(book_finish(4))
