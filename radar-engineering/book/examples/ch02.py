"""ch02.py - worked examples of Chapter 2, "Antennas and Propagation".

Every number quoted in book/02-antennas-propagation.md is printed here and
checked against an independent value: a closed form, a second method
(quadrature against a special function, a Monte Carlo average, a root
finder against Lambert's W), or a known constant. SI units throughout;
angles in the pattern variable u = (D/lambda) sin(theta), in units of
lambda/D; gains in dBi; propagation factors F are one-way amplitude ratios,
so the echo power scales as F^4.

Run: make -C radar-engineering book-check CH=2
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import radar

from scipy import optimize, special

C = 299792458.0                       # m/s, exact (SI definition)
PI = math.pi


# ---------------------------------------------------------------------------
# Helpers the module does not have: closed-form patterns, written out here so
# that the module's quadratures are checked against something independent.
# ---------------------------------------------------------------------------
def sinc_pattern(u):
    """Uniform line aperture: sin(pi u)/(pi u)."""
    return np.sinc(np.asarray(u, dtype=float))


def cosine_pattern(u):
    """Cosine-tapered line aperture, normalized: cos(pi u)/(1 - 4u^2), pi/4 at |u| = 1/2."""
    u = np.asarray(u, dtype=float)
    den = 1.0 - 4.0 * u**2
    safe = np.where(np.abs(den) < 1e-12, 1.0, den)
    return np.where(np.abs(den) < 1e-12, PI / 4, np.cos(PI * u) / safe)


def hamming_pattern(u):
    """Hamming line aperture, normalized: [0.54 sinc u + 0.23 (sinc(u-1) + sinc(u+1))]/0.54."""
    u = np.asarray(u, dtype=float)
    return (0.54 * np.sinc(u) + 0.23 * (np.sinc(u - 1) + np.sinc(u + 1))) / 0.54


def airy_pattern(u, order=1):
    """Circular aperture: 2J1(x)/x (uniform, order 1) or 8J2(x)/x^2 (1 - rho^2, order 2), x = pi u."""
    x = PI * np.asarray(u, dtype=float)
    xs = np.where(x == 0, 1.0, x)
    val = 2 * special.j1(xs) / xs if order == 1 else 8 * special.jv(2, xs) / xs**2
    return np.where(x == 0, 1.0, val)


def trapz(y, x):
    """Trapezoid rule (written out: np.trapz was renamed between NumPy versions)."""
    return float(np.sum((y[1:] + y[:-1]) * np.diff(x)) / 2)


def bound(err):
    """An error for printing: round-off-sized values as a bound, so the output
    does not depend on the platform's floating-point details."""
    return "< 1e-13" if err < 1e-13 else f"{err:.1e}"


def db4(f):
    """F^4 in dB for printing, deep nulls shown as '< -60'."""
    v = 40 * math.log10(max(float(f), 1e-300))
    return f"{v:+.2f}" if v > -60 else "< -60"


# The Chapter 1 surveillance radar
RADAR1 = dict(peak_power=1e6, gain_db=40.0, frequency=3e9, rcs=1.0, bandwidth=1e6,
              noise_figure_db=3.0, losses_db=6.0)
LAM3 = C / 3e9
LAM10 = C / 10e9
HR, HT = 20.0, 5.0                     # mast and sea-skimmer heights (m)
KRE = 4 / 3 * 6371e3                   # effective Earth radius (m)

# ===========================================================================
# 2.1 Gain and effective aperture
# ===========================================================================
example("2.1", "What 40 dBi buys")
pt, g_db, r = 1e6, 40.0, 100e3
s_iso = pt / (4 * PI * r**2)
s_dir = s_iso * radar.from_db10(g_db)
eirp_dbw = float(radar.db10(pt)) + g_db
print(f"P_t = 1 MW, R = 100 km: isotropic density P_t/(4 pi R^2) = {s_iso:.4e} W/m^2")
print(f"with G = 40 dBi on the beam axis: {s_dir:.5f} W/m^2 = {10 * math.log10(s_dir):+.2f} dBW/m^2")
print(f"EIRP = P_t G = {eirp_dbw:.0f} dBW = {pt * 1e4 / 1e9:.0f} GW")
CHECK_CLOSE(s_iso, 1e6 / (4 * PI * 1e10), 1e-12, "isotropic density")
CHECK_CLOSE(10 * math.log10(s_dir), 60 + 40 - 10 * math.log10(4 * PI) - 20 * 5, 1e-9,
            "density in dB: 60 + 40 - 10 log 4pi - 20 log R")
CHECK_CLOSE(eirp_dbw, 100.0, 1e-12, "EIRP 100 dBW")

example("2.2", "The sky in square degrees")
sky = 4 * PI * (180 / PI) ** 2
omega = 4 * PI / 1e4
omega_deg2 = omega * (180 / PI) ** 2
side = math.sqrt(omega_deg2)
print(f"whole sphere: 4 pi sr = {sky:.2f} deg^2")
print(f"G = 40 dBi: Omega_A = 4 pi/G = {omega:.4e} sr = {omega_deg2:.4f} deg^2,"
      f" a square {side:.3f} deg on a side")
CHECK_CLOSE(sky, 129600 / PI, 1e-12, "4 pi (180/pi)^2 = 129600/pi")
CHECK_CLOSE(omega_deg2, sky / 1e4, 1e-12, "Omega_A in deg^2 = sky/G")

example("2.3", "The aperture of the 40 dBi dish")
ae = float(radar.effective_aperture(40.0, 3e9))
dish = math.sqrt(4 * ae / PI)
g_back = float(radar.db10(radar.gain_from_aperture(ae, 3e9)))
print(f"f = 3 GHz, lam = {LAM3:.6f} m: A_e = G lam^2/(4 pi) = {ae:.3f} m^2")
print(f"uniformly lit circle of that area: D = {dish:.3f} m;  (pi D/lam)^2 = {g_back:.2f} dBi")
print(f"lam/D = {LAM3 / dish:.6f} = pi/100 = {PI / 100:.6f}")
CHECK_CLOSE(ae, 1e4 * LAM3**2 / (4 * PI), 1e-12, "A_e = 10^4 lam^2/(4 pi)")
CHECK_CLOSE(20 * math.log10(PI * dish / LAM3), 40.0, 1e-12, "(pi D/lam)^2 = 10^4")
CHECK_CLOSE(g_back, 40.0, 1e-12, "gain_from_aperture inverts effective_aperture")
CHECK_CLOSE(LAM3 / dish, PI / 100, 1e-12, "lam/D = pi/100 because pi D/lam = 100")

example("2.4", "The Airy beam collects lambda^2 over the sky")
x = np.linspace(1e-9, 2000 * PI, 2_000_001)
integrand = (2 * special.j1(x) / x) ** 2 * x
i_num = trapz(integrand, x) + 4 / (PI * x[-1])           # + mean tail 4/(pi X)
omega_u = 2 / PI * i_num                                   # solid angle in (lam/D)^2 units
print(f"integral of (2J1(x)/x)^2 x dx over [0, inf) = {i_num:.5f} (exact 2)")
print(f"beam solid angle Omega_A = {omega_u:.5f} (lam/D)^2 = 4/pi (lam/D)^2 = lam^2/A")
print(f"A x Omega_A / lam^2 = {omega_u * PI / 4:.5f}")
CHECK_CLOSE(i_num, 2.0, 2e-5, "int (2J1/x)^2 x dx = 4 int J1^2/x dx = 2")
CHECK_CLOSE(omega_u * PI / 4, 1.0, 1e-5, "A_e Omega_A = lam^2")

example("2.5", "One dish at two frequencies, and a 77 GHz antenna")
for f in (3e9, 10e9):
    g = float(radar.db10(radar.gain_from_aperture(ae, f)))
    print(f"  A_e = {ae:.3f} m^2 at {f / 1e9:4.1f} GHz: G = {g:.2f} dBi,"
          f" HPBW = 1.029 lam/D = {math.degrees(1.0289940 * C / f / dish):.3f} deg")
    CHECK_CLOSE(g, 40 + 20 * math.log10(f / 3e9), 1e-12, "G scales as f^2 at fixed area")
lam77 = C / 77e9
ae77 = float(radar.effective_aperture(25.0, 77e9))
print(f"  77 GHz (lam = {lam77 * 1e3:.4f} mm), G = 25 dBi: A_e = {ae77 * 1e4:.4f} cm^2,"
      f" a square {math.sqrt(ae77) * 1e3:.2f} mm on a side")
CHECK_CLOSE(ae77, 10**2.5 * lam77**2 / (4 * PI), 1e-12, "A_e at 77 GHz")

# ===========================================================================
# 2.2 The far field is a Fourier transform
# ===========================================================================
example("2.6", "Where the far field begins")
cases = [("S-band dish", 3.181, 3e9), ("X-band SAR antenna", 5.0, 9.6e9), ("77 GHz sensor", 0.05, 77e9)]
for name, d, f in cases:
    lam = C / f
    rff = 2 * d**2 / lam
    edge = math.sqrt(rff**2 + (d / 2) ** 2) - rff          # exact extra path from the edge
    print(f"  {name:19s} D = {d:5.3f} m, f = {f / 1e9:4.1f} GHz: 2D^2/lam = {rff:8.2f} m;"
          f" edge path error {edge / lam:.5f} lam ({360 * edge / lam:.2f} deg)")
    CHECK_CLOSE(edge / lam, 1 / 16, 1e-4, "edge path error at 2D^2/lam = lam/16")

example("2.7", "The pattern integral by the midpoint rule")
u = np.linspace(0, 5, 501)
errs = {}
for n in (500, 2000):
    errs[n] = float(np.max(np.abs(radar.line_aperture_pattern(u, "uniform", n_points=n) - sinc_pattern(u))))
pred = float(np.max(PI * u * np.abs(np.sin(PI * u)))) / 6
for n in (500, 2000):
    print(f"  n_points = {n:4d}: max |E - sinc u| over 0 <= u <= 5 = {errs[n]:.2e}"
          f"  (h^2 max(pi u |sin pi u|)/6 = {pred / n**2:.2e})")
print(f"  error ratio {errs[500] / errs[2000]:.2f} for 4x the points (second order: 16)")
CHECK_CLOSE(errs[2000], pred / 2000**2, 0.01 * pred / 2000**2, "midpoint error = h^2 pi u sin(pi u)/6")
CHECK_CLOSE(errs[500] / errs[2000], 16.0, 0.01, "midpoint rule is second order")
CHECK(errs[2000] < 1e-6, "2000-point pattern equals sinc to 1e-6")

example("2.8", "Beamwidth, null and sidelobe of the uniform line")
m_lu = radar.beam_metrics(lambda v: radar.line_aperture_pattern(v))
u_h = optimize.brentq(lambda v: np.sinc(v) ** 2 - 0.5, 0.1, 0.9)
u_s = optimize.brentq(lambda v: math.tan(PI * v) - PI * v, 1.2, 1.49)
print(f"beam_metrics: HPBW = {m_lu[0]:.4f} lam/D, first null {m_lu[1]:.4f}, peak sidelobe {m_lu[2]:.2f} dB")
print(f"closed form: sinc^2(u) = 1/2 at u = {u_h:.4f}; tan(pi u) = pi u at u = {u_s:.4f},"
      f" sinc = {np.sinc(u_s):.5f} ({20 * math.log10(abs(np.sinc(u_s))):.2f} dB)")
CHECK_CLOSE(m_lu[0], 2 * u_h, 1e-6, "HPBW = 2 u_half")
CHECK_CLOSE(m_lu[1], 1.0, 1e-5, "first null at u = 1")
CHECK_CLOSE(m_lu[2], 20 * math.log10(abs(np.sinc(u_s))), 2e-5, "sidelobe from tan(pi u) = pi u")
CHECK_CLOSE(u_h, 0.4429, 1e-4, "u_half = 0.4429")
CHECK_CLOSE(u_s, 1.4303, 1e-4, "u_sidelobe = 1.4303")

example("2.9", "The Hankel transform against the Airy pattern")
for taper, order in (("uniform", 1), ("parabolic", 2)):
    e = float(np.max(np.abs(radar.circular_aperture_pattern(u, taper) - airy_pattern(u, order))))
    print(f"  {taper:9s}: max |E - closed form| over 0 <= u <= 5: {bound(e)}"
          f" ({'2J1(x)/x' if order == 1 else '8J2(x)/x^2'})")
    CHECK(e < 1e-12, "Gauss-Legendre Hankel transform = closed form to 1e-12")
print("  uniform, fewer Gauss-Legendre nodes (max error over 0 <= u <= 5):")
gl_err = {}
for nq in (5, 10, 15, 20):
    gl_err[nq] = float(np.max(np.abs(radar.circular_aperture_pattern(u, "uniform", n_points=nq) - airy_pattern(u, 1))))
    print(f"    {nq:2d} nodes: {bound(gl_err[nq])}")
CHECK(gl_err[5] > 1e3 * gl_err[10] > 1e6 * gl_err[15], "Gauss-Legendre error falls geometrically with the node count")

example("2.10", "The Airy pattern's beamwidth, null and sidelobe")
m_cu = radar.beam_metrics(lambda v: radar.circular_aperture_pattern(v))
a_h = optimize.brentq(lambda v: airy_pattern(v) ** 2 - 0.5, 0.1, 0.9)
j11, j21 = special.jn_zeros(1, 1)[0], special.jn_zeros(2, 1)[0]
side_c = 2 * special.j1(j21) / j21
print(f"beam_metrics: HPBW = {m_cu[0]:.4f} lam/D, first null {m_cu[1]:.4f}, peak sidelobe {m_cu[2]:.2f} dB")
print(f"closed form: (2J1(x)/x)^2 = 1/2 at u = {a_h:.4f}; j11/pi = {j11 / PI:.4f};"
      f" sidelobe at J2(x) = 0, x = {j21:.4f}: {20 * math.log10(abs(side_c)):.2f} dB")
print(f"circle vs line: beam x {m_cu[0] / m_lu[0]:.3f}, null x {m_cu[1] / m_lu[1]:.3f},"
      f" sidelobe {m_cu[2] - m_lu[2]:+.2f} dB")
xi = (np.arange(20000) + 0.5) / 20000 - 0.5
e_proj = float(np.max(np.abs(radar.line_aperture_pattern(u, np.sqrt(1 - 4 * xi**2), n_points=20000)
                             - airy_pattern(u))))
print(f"line aperture with the projected taper sqrt(1 - 4 xi^2): max |E - 2J1(x)/x| = {e_proj:.1e}")
CHECK(e_proj < 1e-5, "the disc = a line aperture with a semicircular taper")
CHECK_CLOSE(m_cu[0], 2 * a_h, 1e-6, "Airy HPBW")
CHECK_CLOSE(m_cu[1], j11 / PI, 1e-5, "Airy first null j11/pi")
CHECK_CLOSE(m_cu[2], 20 * math.log10(abs(side_c)), 1e-6, "Airy sidelobe")

example("2.11", "The dish's beam on the sky")
bw = m_cu[0] * LAM3 / dish
foot = 2 * 100e3 * math.tan(bw / 2)
o_ratio = (4 / PI) / m_cu[0] ** 2
print(f"HPBW = 1.0290 lam/D = {bw * 1e3:.4f} mrad = {math.degrees(bw):.3f} deg")
print(f"at 100 km the half-power beam spans {foot / 1e3:.3f} km (range resolution of a 1 us pulse: 149.9 m)")
print(f"Omega_A/HPBW^2 = (4/pi)/1.0290^2 = {o_ratio:.4f}: G = {4 * PI / o_ratio:.3f}/HPBW^2"
      f" = {4 * PI / o_ratio * (180 / PI) ** 2:.0f}/HPBW_deg^2")
CHECK_CLOSE(math.degrees(bw), math.degrees(2 * a_h * PI / 100), 1e-9, "HPBW = 2 u_half pi/100 rad")
CHECK_CLOSE(foot, 100e3 * bw, 1e-4, "footprint ~ R theta")
CHECK_CLOSE(4 * PI / o_ratio / bw**2, 1e4, 1e-9, "G HPBW^2 = 4 pi/(Omega_A/HPBW^2) for the 40 dBi dish")

# ===========================================================================
# 2.3 Tapering
# ===========================================================================
metrics = {}
for name in ("uniform", "cosine", "hamming"):
    metrics[name] = radar.beam_metrics(lambda v, t=name: radar.line_aperture_pattern(v, t))

example("2.12", "The cosine taper")
e_cos = float(np.max(np.abs(radar.line_aperture_pattern(u, "cosine") - cosine_pattern(u))))
m = metrics["cosine"]
u_hc = optimize.brentq(lambda v: cosine_pattern(v) ** 2 - 0.5, 0.1, 0.9)
u_sc = optimize.minimize_scalar(lambda v: -abs(cosine_pattern(v)), bounds=(1.6, 2.4), method="bounded",
                                options={"xatol": 1e-10}).x
print(f"max |E - cos(pi u)/(1 - 4u^2)| = {e_cos:.1e}")
print(f"HPBW = {m[0]:.4f} lam/D, first null {m[1]:.4f}, peak sidelobe {m[2]:.2f} dB at u = {u_sc:.4f}")
CHECK(e_cos < 1e-6, "cosine pattern = closed form to 1e-6")
CHECK_CLOSE(m[0], 2 * u_hc, 1e-6, "cosine HPBW from closed form")
CHECK_CLOSE(m[1], 1.5, 1e-5, "cosine first null 3/2")
CHECK_CLOSE(m[2], 20 * math.log10(abs(cosine_pattern(u_sc))), 1e-5, "cosine sidelobe from closed form")

example("2.13", "The Hamming taper")
e_ham = float(np.max(np.abs(radar.line_aperture_pattern(u, "hamming") - hamming_pattern(u))))
m = metrics["hamming"]
psl_exact = radar.beam_metrics(hamming_pattern)[2]
n2 = optimize.brentq(hamming_pattern, 2.3, 2.9)
print(f"max |E - three-sinc closed form| = {e_ham:.1e}")
print(f"HPBW = {m[0]:.4f} lam/D, first null {m[1]:.4f}, second null {n2:.4f} = sqrt(6.75)")
print(f"peak sidelobe: {m[2]:.4f} dB from the 2000-point integral, {psl_exact:.4f} dB from the closed form")
CHECK(e_ham < 1e-6, "Hamming pattern = closed form to 1e-6")
CHECK_CLOSE(m[1], 2.0, 1e-5, "Hamming first null 2")
CHECK_CLOSE(n2, math.sqrt(6.75), 1e-9, "Hamming null where 0.08 u^2 = 0.54")
CHECK_CLOSE(m[2], psl_exact, 2e-4, "integral sidelobe within 2e-4 dB of the closed form")
CHECK_CLOSE(psl_exact, -42.675, 1e-4, "closed-form Hamming sidelobe -42.675 dB")

example("2.14", "Tapering a circular dish")
m_cp = radar.beam_metrics(lambda v: radar.circular_aperture_pattern(v, "parabolic"))
nodes, wts = np.polynomial.legendre.leggauss(50)
rho = 0.5 * (nodes + 1)
wq = 0.5 * wts * rho                                     # rho d rho on [0, 1]
w_par = radar.aperture_taper("parabolic", rho)
eta_c = float(np.sum(wq * w_par) ** 2 / (np.sum(wq) * np.sum(wq * w_par**2)))
print(f"parabolic 1 - rho^2: HPBW = {m_cp[0]:.4f} lam/D, first null {m_cp[1]:.4f}"
      f" (j21/pi = {j21 / PI:.4f}), peak sidelobe {m_cp[2]:.2f} dB")
print(f"aperture efficiency (int w dA)^2/(A int w^2 dA) = {eta_c:.4f} ({10 * math.log10(eta_c):.3f} dB)")
CHECK_CLOSE(m_cp[1], j21 / PI, 1e-5, "parabolic first null j21/pi")
CHECK_CLOSE(eta_c, 0.75, 1e-12, "circular parabolic efficiency (1/16)/((1/2)(1/6)) = 3/4")
CHECK_CLOSE(m_cp[2], radar.beam_metrics(lambda v: airy_pattern(v, 2))[2], 1e-6, "parabolic sidelobe from 8J2/x^2")

example("2.15", "Taper efficiency, and what Hamming costs")
eff = {name: radar.taper_efficiency(name) for name in ("uniform", "cosine", "hamming")}
print("  taper     HPBW (lam/D)  peak sidelobe   efficiency    gain")
for name in ("uniform", "cosine", "hamming"):
    mm = metrics[name]
    print(f"  {name:8s}  {mm[0]:9.4f}     {mm[2]:+8.2f} dB    {eff[name]:.4f}    {10 * math.log10(eff[name]):+.3f} dB")
mu, mh = metrics["uniform"], metrics["hamming"]
print(f"Hamming vs uniform: sidelobe {mh[2] - mu[2]:+.2f} dB, beamwidth x {mh[0] / mu[0]:.3f},"
      f" gain x {eff['hamming']:.4f} ({10 * math.log10(eff['hamming']):+.3f} dB)")
loss6 = radar.window_snr_loss_db(radar.compression_taper("hamming", 4000))
print(f"SNR loss of a 4000-sample Hamming window on a compressed pulse: {loss6:.3f} dB")
CHECK_CLOSE(eff["uniform"], 1.0, 1e-12, "uniform efficiency 1")
CHECK_CLOSE(eff["cosine"], 8 / PI**2, 1e-6, "cosine efficiency 8/pi^2")
CHECK_CLOSE(eff["hamming"], 0.54**2 / (0.54**2 + 0.46**2 / 2), 1e-6, "Hamming efficiency")
CHECK_CLOSE(-10 * math.log10(eff["hamming"]), loss6, 1e-6, "aperture loss = window SNR loss")

example("2.16", "Parseval and the beam solid angle")
uu = np.linspace(-400, 400, 160_001)
print("  taper     int |E(u)|^2 du    1/eta_t")
for name, pat, tail in (("uniform", sinc_pattern, 1 / (PI**2 * 400)), ("cosine", cosine_pattern, 0.0),
                        ("hamming", hamming_pattern, 0.0)):
    integral = trapz(pat(uu) ** 2, uu) + tail
    print(f"  {name:8s}  {integral:12.5f}     {1 / eff[name]:.5f}")
    CHECK_CLOSE(integral, 1 / eff[name], 2e-5, f"Parseval: int |E|^2 = 1/eta for {name}")

example("2.17", "A rough dish: the Ruze loss")
rng = np.random.default_rng(2)
print("  rms error   phase rms 4 pi eps/lam   Monte Carlo gain   exp(-sigma^2)   loss")
for frac in (1 / 50, 1 / 32, 1 / 16):
    sig = 4 * PI * frac
    trials = [abs(np.mean(np.exp(1j * rng.normal(0, sig, 100_000)))) ** 2 for _ in range(20)]
    mc = float(np.mean(trials))
    ruze = math.exp(-sig**2)
    print(f"  lam/{1 / frac:2.0f}      {sig:.4f} rad              {mc:.4f}           {ruze:.4f}"
          f"        {10 * math.log10(ruze):+.2f} dB")
    CHECK_CLOSE(mc, ruze, 3e-3, "Monte Carlo |<exp(i phi)>|^2 = exp(-sigma^2)")

# ===========================================================================
# 2.4 Propagation over the Earth
# ===========================================================================
example("2.18", "The four-thirds Earth horizon")
coef = float(radar.radar_horizon(1.0)) / 1e3
coef1 = float(radar.radar_horizon(1.0, k_factor=1.0)) / 1e3
print(f"k = 4/3: d = sqrt(2 k R_e h) = {coef:.4f} sqrt(h) km;  k = 1 (no refraction): {coef1:.4f} sqrt(h) km")
for h in (20.0, 5.0, 10e3):
    d_apx = float(radar.radar_horizon(h))
    d_ex = math.sqrt((KRE + h) ** 2 - KRE**2)
    print(f"  h = {h:7.0f} m: approx {d_apx / 1e3:8.3f} km, exact tangent {d_ex / 1e3:8.3f} km")
    CHECK_CLOSE(d_apx, d_ex, 1e-3, "sqrt(2kRe h) vs exact tangent")
grad43 = -1 / (4 * 6371.0)                  # dn/dh per km that gives k = 4/3
print(f"k = 1/(1 + R_e dn/dh): k = 4/3 needs dn/dh = -1/(4 R_e) = {grad43 * 1e6:.1f} x 10^-6 per km;"
      f" k -> infinity at {-1 / 6371.0 * 1e6:.0f} x 10^-6 per km")
CHECK_CLOSE(1 / (1 + 6371.0 * grad43), 4 / 3, 1e-12, "k = 1/(1 + R_e dn/dh)")
CHECK_CLOSE(coef, math.sqrt(2 * KRE) / 1e3, 1e-12, "coefficient sqrt(2 (4/3) 6371 km) per sqrt(m)")
CHECK_CLOSE(coef / coef1, math.sqrt(4 / 3), 1e-12, "refraction stretches the horizon by sqrt(4/3)")

example("2.19", "Line of sight to a sea skimmer and to an airliner")
d1 = float(radar.radar_horizon(HR) + radar.radar_horizon(HT))
d2 = float(radar.radar_horizon(HR) + radar.radar_horizon(10e3))
print(f"radar at 20 m, target at 5 m: {d1 / 1e3:.2f} km"
      f" (exact tangents {(math.sqrt(2 * KRE * HR + HR**2) + math.sqrt(2 * KRE * HT + HT**2)) / 1e3:.2f} km)")
print(f"radar at 20 m, aircraft at 10 km: {d2 / 1e3:.1f} km")
CHECK_CLOSE(d1 / 1e3, coef * (math.sqrt(20) + math.sqrt(5)), 1e-12, "4.1218 (sqrt 20 + sqrt 5)")
CHECK_CLOSE(d2 / 1e3, coef * (math.sqrt(20) + 100), 1e-12, "4.1218 (sqrt 20 + 100)")
gain40 = float(radar.radar_horizon(40.0) - radar.radar_horizon(HR))
print(f"(time to impact at 300 m/s: {d1 / 300:.0f} s; a 40 m mast adds {gain40 / 1e3:.1f} km)")
CHECK_CLOSE(gain40 / 1e3, coef * (math.sqrt(40) - math.sqrt(20)), 1e-12, "mast 20 -> 40 m")

example("2.20", "Lobes and nulls of a 10 GHz radar on a 20 m mast")
r_peak = 4 * HR * HT / LAM10
r_null = 2 * HR * HT / LAM10
print(f"lam = {LAM10 * 1e3:.4f} mm: last lobe peak 4 h_r h_t/lam = {r_peak / 1e3:.3f} km,"
      f" nulls at 2 h_r h_t/(n lam) = {r_null / 1e3:.3f} km/n")
print("     R (km)   F^4 flat earth (dB)   F^4 exact geometry (dB)")
rs = np.array([r_null / 2, r_peak / 3, r_null, r_peak, 20e3, 25e3])
f_apx = radar.flat_earth_propagation_factor(rs, HR, HT, 10e9)
f_ex = radar.two_ray_propagation_factor(rs, HR, HT, 10e9)
for rr_, a, b in zip(rs, f_apx, f_ex):
    print(f"    {rr_ / 1e3:7.3f}   {db4(a):>12s}        {db4(b):>12s}")
rr = np.linspace(3e3, 30e3, 2701)
dev = float(np.max(np.abs(radar.two_ray_propagation_factor(rr, HR, HT, 10e9)
                          - radar.flat_earth_propagation_factor(rr, HR, HT, 10e9))))
print(f"max |F_exact - F_flat| over 3-30 km: {dev:.1e}")
CHECK(float(np.max(f_apx[[0, 2]])) < 1e-9, "nulls at n = 1, 2")
CHECK_CLOSE(40 * math.log10(f_apx[3]), 40 * math.log10(2), 1e-9, "lobe peak F^4 = 16")
CHECK_CLOSE(40 * math.log10(f_apx[1]), 40 * math.log10(2), 1e-9, "second lobe peak F^4 = 16")
CHECK_CLOSE(40 * math.log10(f_apx[4]), 40 * math.log10(2 * math.sin(2 * PI * HR * HT / (LAM10 * 20e3))), 1e-9,
            "F^4 at 20 km from 2 sin x")
CHECK(dev < 1e-3, "exact two-ray geometry = flat-earth F to 1e-3")

example("2.21", "The R^-8 tail")
p_db = lambda rq: (40 * math.log10(float(radar.two_ray_propagation_factor(rq, HR, HT, 10e9)))
                   - 40 * math.log10(rq))
for rq in (r_peak, 1.5 * r_peak, d1, 100e3):
    xq = 2 * PI * HR * HT / (LAM10 * rq)
    slope = (p_db(rq * 1.001) - p_db(rq / 1.001)) / (2 * math.log10(1.001))
    print(f"  R = {rq / 1e3:6.2f} km: x = {xq:.4f}, slope {slope:7.2f} dB/decade,"
          f" -40(1 + x cot x) = {-40 * (1 + xq / math.tan(xq)):7.2f}")
    CHECK_CLOSE(slope, -40 * (1 + xq / math.tan(xq)), 0.01, "slope = -40(1 + x cot x)")
f_small = float(radar.flat_earth_propagation_factor(100e3, HR, HT, 10e9))
print(f"  at 100 km: F = {f_small:.6f}, small-angle 4 pi h_r h_t/(lam R) = {4 * PI * HR * HT / (LAM10 * 100e3):.6f}")
x100 = 2 * PI * HR * HT / (LAM10 * 100e3)
CHECK_CLOSE(f_small / (2 * x100), 1 - x100**2 / 6, 1e-4, "F/(2x) = sin(x)/x = 1 - x^2/6")

example("2.22", "The lobes in elevation")
el1 = LAM10 / (4 * HR)
print(f"lowest lobe: sin(eps) = lam/(4 h_r) = {el1 * 1e3:.4f} mrad = {math.degrees(el1):.4f} deg")
print("  at R = 10 km:")
for n in range(2):
    hp_ = optimize.minimize_scalar(lambda h: -float(radar.flat_earth_propagation_factor(10e3, HR, h, 10e9)),
                                   bounds=((2 * n) * LAM10 * 10e3 / (4 * HR) + 0.5,
                                           (2 * n + 2) * LAM10 * 10e3 / (4 * HR) - 0.5),
                                   method="bounded", options={"xatol": 1e-9}).x
    hn_ = optimize.brentq(lambda h: math.sin(2 * PI * HR * h / (LAM10 * 10e3)),
                          (n + 0.5) * LAM10 * 10e3 / (2 * HR), (n + 1.5) * LAM10 * 10e3 / (2 * HR))
    print(f"    lobe {n + 1}: peak at h_t = {hp_:.3f} m, null above it at h_t = {hn_:.3f} m")
    CHECK_CLOSE(hp_, (2 * n + 1) * LAM10 * 10e3 / (4 * HR), 1e-6, "lobe peak height (2n+1) lam R/(4 h_r)")
    CHECK_CLOSE(hn_, (n + 1) * LAM10 * 10e3 / (2 * HR), 1e-9, "null height n lam R/(2 h_r)")

example("2.23", "Two-way atmospheric losses")
scen = [("S-band, clear air", 0.01, 141.03e3), ("X-band, rain", 0.2, 20e3), ("77 GHz, short range", 0.5, 250.0)]
for name, alpha, rq in scen:
    loss = float(radar.two_way_atmospheric_loss_db(rq, alpha))
    print(f"  {name:20s} alpha = {alpha:4.2f} dB/km, R = {rq / 1e3:7.3f} km: two-way loss {loss:5.2f} dB"
          f" (power x {10 ** (-loss / 10):.3f})")
    CHECK_CLOSE(loss, 2 * alpha * rq / 1e3, 1e-12, "2 alpha R")

example("2.24", "Chapter 1's range with attenuation, and Lambert's W")
r_free = float(radar.max_detection_range(13.2, **RADAR1))
print(f"free space: R_max = {r_free / 1e3:.2f} km")
print("  alpha (dB/km)   R_max (km)   ratio   two-way loss   Lambert W (km)")
for alpha in (0.0, 0.005, 0.01, 0.02, 0.05):
    r_att = radar.max_detection_range_attenuated(13.2, alpha, **RADAR1)
    loss = float(radar.two_way_atmospheric_loss_db(r_att, alpha))
    if alpha > 0:
        c_ = alpha * math.log(10) / 20000
        r_w = float(special.lambertw(c_ * r_free).real) / c_
        CHECK_CLOSE(r_att, r_w, 1e-9, "brentq root = W(c R_free)/c")
        CHECK_CLOSE(40 * math.log10(r_free / r_att), loss, 1e-6, "40 log(R_f/R) = 2 alpha R")
    else:
        r_w = r_free
    print(f"     {alpha:5.3f}        {r_att / 1e3:7.2f}     {r_att / r_free:.3f}     {loss:5.2f} dB       {r_w / 1e3:7.2f}")
r01 = radar.max_detection_range_attenuated(13.2, 0.01, **RADAR1)
CHECK_CLOSE(r01 / 1e3, 141.03, 5e-5, "141.03 km at 0.01 dB/km")

# ===========================================================================
print("\n--- Exercise answers")
# Ex 2.1: automotive EIRP and density
eirp = 10 + 25
s100 = radar.dbm_to_watts(eirp) / (4 * PI * 100**2)
print(f"Ex 2.1: EIRP = {eirp} dBm = {radar.dbm_to_watts(eirp):.3f} W; density at 100 m {s100:.3e} W/m^2")
CHECK_CLOSE(s100, 10**0.5 / (4 * PI * 1e4), 1e-9, "Ex 2.1")
print(f"        {10 * math.log10(s_dir / s100):.1f} dB below the S-band radar's density at 100 km")
CHECK_CLOSE(10 * math.log10(s_dir / s100), 130 - 35 - 60, 1e-9, "Ex 2.1: 95 dB less EIRP, 60 dB closer")
# Ex 2.2: 30 dBi equivalent square
sq30 = math.sqrt(sky / 1e3)
print(f"Ex 2.2: 30 dBi: Omega_A = {sky / 1e3:.2f} deg^2, square {sq30:.2f} deg")
CHECK_CLOSE(sq30, 6.42, 1e-3, "Ex 2.2")
# Ex 2.3: directivity 41 dBi, 1 dB loss
print(f"Ex 2.3: D = 41 dBi with 1 dB ohmic loss: G = 40 dBi, efficiency {10 ** -0.1:.4f}")
CHECK_CLOSE(10**-0.1, 0.7943, 1e-4, "Ex 2.3")
# Ex 2.4: eta = 0.6 dish
d_need = math.sqrt(4 * ae / (0.6 * PI))
print(f"Ex 2.4: eta = 0.6: D = {d_need:.3f} m")
CHECK_CLOSE(0.6 * (PI * d_need / LAM3) ** 2, 1e4, 1e-9, "Ex 2.4")
# Ex 2.5: half-wave dipole
ae_dip = 1.64 / (4 * PI)
print(f"Ex 2.5: half-wave dipole, D = 1.64 (2.15 dBi): A_e = {ae_dip:.4f} lam^2;"
      f" at 3 GHz {ae_dip * LAM3**2 * 1e4:.2f} cm^2")
CHECK_CLOSE(10 * math.log10(1.64), 2.15, 1e-3, "Ex 2.5 dBi")
# Ex 2.6: fixed aperture, frequency doubled: +6.02 dB SNR
snr3 = radar.radar_equation_snr(1e6, 40.0, 3e9, 1.0, 100e3, 1e6, 3.0, 6.0)
snr6 = radar.radar_equation_snr(1e6, 40.0 + 20 * math.log10(2), 6e9, 1.0, 100e3, 1e6, 3.0, 6.0)
print(f"Ex 2.6: same dish at 6 GHz: SNR {float(radar.db10(snr6 / snr3)):+.2f} dB")
CHECK_CLOSE(float(radar.db10(snr6 / snr3)), 20 * math.log10(2), 1e-9, "Ex 2.6")
# Ex 2.7: approach radar antenna 5 m at 2.8 GHz
rff = 2 * 5.0**2 / (C / 2.8e9)
print(f"Ex 2.7: D = 5 m at 2.8 GHz: 2D^2/lam = {rff:.0f} m")
CHECK_CLOSE(rff, 2 * 25 * 2.8e9 / C, 1e-12, "Ex 2.7")
# Ex 2.8: Taylor estimate of half power
u_t = math.sqrt(3 / (2 * PI**2))
print(f"Ex 2.8: quadratic estimate u = sqrt(3/(2 pi^2)) = {u_t:.4f}, HPBW {2 * u_t:.4f} (exact 0.8859)")
CHECK_CLOSE(u_t, 0.3898, 1e-4, "Ex 2.8")
# Ex 2.9: beam broadening at 60 deg
print(f"Ex 2.9: steered to 60 deg the beam broadens by 1/cos 60 = {1 / math.cos(math.radians(60)):.1f}")
# Ex 2.10: 1 deg beam at 9.4 GHz
d_mar = m_cu[0] * (C / 9.4e9) / math.radians(1.0)
print(f"Ex 2.10: 1 deg beam at 9.4 GHz, uniform circle: D = {d_mar:.3f} m")
CHECK_CLOSE(d_mar * math.radians(1.0) / (C / 9.4e9), 1.0290, 1e-4, "Ex 2.10")
# Ex 2.12: angular vs range cell at 50 km
print(f"Ex 2.12: at 50 km the 1.852 deg beam spans {50e3 * bw / 1e3:.3f} km, {50e3 * bw / 149.896229:.1f} range cells")
# Ex 2.14: Hamming nulls
print(f"Ex 2.14: Hamming nulls at 2, {math.sqrt(6.75):.4f}, 3, 4, ...; with a0 = 25/46 the second null is at"
      f" {math.sqrt((25 / 46) / (2 * 25 / 46 - 1)):.4f}")
a0 = 25 / 46
ham_a0 = lambda v: a0 * np.sinc(v) + (1 - a0) / 2 * (np.sinc(v - 1) + np.sinc(v + 1))
CHECK(abs(float(ham_a0(2.5))) < 1e-15, "Ex 2.14: a0 = 25/46 puts a null at u = 2.5")
CHECK(abs(float(hamming_pattern(math.sqrt(6.75)))) < 1e-15, "Ex 2.14: 0.54 puts it at sqrt(6.75)")
print(f"Ex 2.11: Airy first sidelobe 2J1(x)/x at x = j21: {side_c:.4f}")
CHECK_CLOSE(side_c, -0.1323, 1e-4, "Ex 2.11 sidelobe amplitude")
# Ex 2.15: parabola on a line; cosine beam ratio (text of Example 2.12)
eta_line_par = radar.taper_efficiency(1 - 4 * ((np.arange(2000) + 0.5) / 2000 - 0.5) ** 2)
print(f"Ex 2.15: line taper 1 - 4 xi^2: efficiency {eta_line_par:.4f} (5/6); cosine beam / uniform beam"
      f" {metrics['cosine'][0] / metrics['uniform'][0]:.3f}")
CHECK_CLOSE(eta_line_par, 5 / 6, 1e-6, "Ex 2.15 line parabola 5/6")
CHECK_CLOSE(metrics["cosine"][0] / metrics["uniform"][0], 1.342, 1e-3, "cosine widens the beam x1.342")
# Ex 2.17: Hann (cos^2) taper efficiency
eta_hann = radar.taper_efficiency(radar.aperture_taper("cosine", (np.arange(2000) + 0.5) / 2000 - 0.5) ** 2)
print(f"Ex 2.17: cos^2 taper efficiency {eta_hann:.4f} ({10 * math.log10(eta_hann):.2f} dB)")
CHECK_CLOSE(eta_hann, 2 / 3, 1e-6, "Ex 2.17")
print(f"Ex 2.17: ENBW of Hann and Hamming (1/eta): {1 / eta_hann:.3f}, {1 / eff['hamming']:.3f} bins")
CHECK_CLOSE(1 / eff["hamming"], 1.363, 1e-3, "ENBW Hamming = 1/eta")
# Ex 2.18: Ruze 1 dB at 10 GHz
eps = math.sqrt(0.1 * math.log(10)) * LAM10 / (4 * PI)
print(f"Ex 2.18: 1 dB Ruze loss at 10 GHz: eps = {eps / LAM10:.4f} lam = {eps * 1e3:.3f} mm")
CHECK_CLOSE(10 * math.log10(math.exp(-(4 * PI * eps / LAM10) ** 2)), -1.0, 1e-12, "Ex 2.18")
# Ex 2.19: mast 25 m
d25 = float(radar.radar_horizon(25.0) + radar.radar_horizon(5.0))
print(f"Ex 2.19: mast 25 m, target 5 m: {d25 / 1e3:.2f} km")
CHECK_CLOSE(d25 / 1e3, coef * (5 + math.sqrt(5)), 1e-12, "Ex 2.19")
# Ex 2.20: mast for 40 km against a 5 m target
h_need = (40 / coef - math.sqrt(5)) ** 2
print(f"Ex 2.20: line of sight to 40 km for a 5 m target needs h_r = {h_need:.2f} m")
CHECK_CLOSE(float(radar.radar_horizon(h_need) + radar.radar_horizon(5.0)), 40e3, 1e-9, "Ex 2.20")
# Ex 2.22: lowest lobe vs last lobe range
h_pk = optimize.minimize_scalar(lambda h: -float(radar.flat_earth_propagation_factor(10e3, HR, h, 10e9)),
                                bounds=(0.0, LAM10 * 10e3 / (2 * HR)), method="bounded",
                                options={"xatol": 1e-9}).x
print(f"Ex 2.22: lowest lobe {el1 * 1e3:.4f} mrad = {math.degrees(el1):.4f} deg; 5 m / {r_peak / 1e3:.3f} km"
      f" = {HT / r_peak * 1e3:.4f} mrad")
CHECK_CLOSE(h_pk / 10e3, el1, 1e-9, "Ex 2.22 numerical lobe")
CHECK_CLOSE(HT / r_peak, el1, 1e-12, "Ex 2.22 h_t/R at the last lobe")
# Ex 2.24: rough sea Gamma = -0.5
rough = radar.two_ray_propagation_factor(np.array([r_null, r_peak]), HR, HT, 10e9, reflection=-0.5)
print(f"Ex 2.24: Gamma = -0.5: F^4 at the old null {40 * math.log10(rough[0]):+.2f} dB,"
      f" at the old peak {40 * math.log10(rough[1]):+.2f} dB")
CHECK_CLOSE(40 * math.log10(rough[0]), 40 * math.log10(0.5), 1e-6, "Ex 2.24 null fills to (1 - |G|)^4")
CHECK_CLOSE(40 * math.log10(rough[1]), 40 * math.log10(1.5), 1e-6, "Ex 2.24 peak (1 + |G|)^4")
# Ex 2.25: first-order expansion of W
c01 = 0.01 * math.log(10) / 20000
print(f"Ex 2.25: c R_f = {c01 * r_free:.5f}; first order R_f(1 - c R_f) = {r_free * (1 - c01 * r_free) / 1e3:.2f} km,"
      f" second order R_f(1 - z + 3z^2/2) = {r_free * (1 - c01 * r_free + 1.5 * (c01 * r_free) ** 2) / 1e3:.2f} km")
z = c01 * r_free
wz = float(special.lambertw(z).real)
CHECK(1 - z < wz / z < 1 - z + 1.5 * z**2, "Ex 2.25: W(z)/z between its first two partial sums")
# Ex 2.26: alpha that halves the range
a_half = 40 * math.log10(2) / (2 * r_free / 2 / 1e3)
r_h = radar.max_detection_range_attenuated(13.2, a_half, **RADAR1)
print(f"Ex 2.26: R_max halves at alpha = {a_half:.5f} dB/km (check: {r_h / 1e3:.3f} km)")
CHECK_CLOSE(r_h, r_free / 2, 1e-9, "Ex 2.26")

# Numbers stated in the prose around the examples
print(f"Text: 1/sqrt(0.6) = {1 / math.sqrt(0.6):.3f}; two-way first sidelobe {2 * m_lu[2]:.1f} dB;"
      f" j22 = {special.jn_zeros(2, 2)[1]:.4f}; Hamming sidelobe amplitude {10 ** (psl_exact / 20):.4f}")
print(f"      25/46 = {25 / 46:.4f}; cosine buys {metrics['cosine'][2] - metrics['uniform'][2]:+.2f} dB;"
      f" Hamming two-way {-20 * math.log10(eff['hamming']):.2f} dB; sqrt(4/3) = {math.sqrt(4 / 3):.3f};"
      f" 10 km horizon error {100 * (1 - float(radar.radar_horizon(10e3)) / math.sqrt(2 * KRE * 1e4 + 1e8)):.2f} %")
CHECK_CLOSE(1 / math.sqrt(0.6), 1.291, 1e-3, "1/sqrt(0.6)")
CHECK_CLOSE(2 * m_lu[2], -26.5, 2e-3, "two-way first sidelobe")
CHECK_CLOSE(special.jn_zeros(2, 2)[1], 8.4172, 1e-5, "j22")
CHECK_CLOSE(10 ** (psl_exact / 20), 0.0073, 1e-4, "Hamming sidelobe amplitude")
CHECK_CLOSE(metrics["cosine"][2] - metrics["uniform"][2], -9.74, 1e-3, "cosine sidelobe gain")
CHECK_CLOSE(-20 * math.log10(eff["hamming"]), 2.69, 2e-3, "Hamming two-way loss")
CHECK_CLOSE(100 * (1 - float(radar.radar_horizon(10e3)) / math.sqrt(2 * KRE * 1e4 + 1e8)), 0.03, 0.005,
            "10 km horizon error")

sys.exit(book_finish(2))
