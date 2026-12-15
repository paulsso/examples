#!/usr/bin/env python3
# ============================================================================
#  theory_examples.py — the worked examples of THEORY.md, self-checking
# ============================================================================
#
#  Every number quoted in THEORY.md is printed by this program, and every
#  example asserts its own result against an independent value (a closed
#  form, a second method, or a known constant); the process exits nonzero
#  on any failure. The course's functions come from radar.py, the
#  module the notebooks use, so the notebooks compute what is checked here.
#
#  Run: make theory      (Python 3.10+, NumPy, SciPy; no Jupyter needed)
# ============================================================================

from __future__ import annotations

import math
import sys

import numpy as np

import radar as course

PASSED = 0
TOTAL = 0


def check(label: str, ok: bool) -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += bool(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}")


def check_close(label: str, got: float, want: float, tol: float) -> None:
    check(f"{label}: got {got:.10g}, expected {want:.10g} (tol {tol:.2g})", abs(got - want) <= tol)


def exercise_answers() -> None:
    print("  --- exercise answers")


def chapter_1():
    c_exact = 299792458.0                              # m/s, exact by definition of the metre
    # --- timing: delay, unambiguous range, resolution --------------------------
    prf, tau = 1e3, 1e-6
    ru = float(course.unambiguous_range(prf))
    dr = float(course.pulse_range_resolution(tau))
    t100 = float(course.delay_from_range(100e3))
    print(f"  PRF = 1 kHz: unambiguous range c/(2 PRF) = {ru / 1e3:.3f} km")
    check_close("R_u = c/(2 PRF), c = 299792458 m/s exact", ru, c_exact / (2 * prf), 1e-6)
    print(f"  tau = 1 us: range resolution c tau/2 = {dr:.3f} m; R = 100 km: delay 2R/c = {t100 * 1e6:.4f} us")
    check_close("delta R = c tau/2", dr, c_exact * tau / 2, 1e-9)
    check_close("R = c tau/2 inverts tau = 2R/c", float(course.range_from_delay(t100)), 100e3, 1e-8)

    # --- the link budget ---------------------------------------------------------
    radar = dict(peak_power=1e6, gain_db=40.0, frequency=3e9, rcs=1.0, bandwidth=1e6,
                 noise_figure_db=3.0, losses_db=6.0)
    r0 = 100e3
    print("  link budget: P_t = 1 MW, G = 40 dBi, f = 3 GHz, sigma = 1 m^2, R = 100 km,")
    print("               B = 1 MHz, F = 3 dB, L = 6 dB, T0 = 290 K")
    rows = course.radar_link_budget(target_range=r0, **radar)
    for name, val in rows:
        print(f"    {name:16s} {val:+9.2f}")
    snr_db = sum(v for _, v in rows)
    print(f"    {'SNR (dB)':16s} {snr_db:+9.2f}")
    lam = c_exact / 3e9
    lin = 1e6 * 1e4**2 * lam**2 * 1.0 / ((4 * math.pi) ** 3 * r0**4 * 1.380649e-23 * 290 * 1e6
                                         * 10**0.3 * 10**0.6)
    check_close("dB budget = 10 log10 of the linear radar equation (written out)", snr_db,
                10 * math.log10(lin), 1e-9)
    check_close("module radar_equation_snr agrees (dB)",
                float(course.db10(course.radar_equation_snr(target_range=r0, **radar))), snr_db, 1e-9)

    # --- the R^4 law and the maximum range ---------------------------------------
    s1 = course.radar_equation_snr(target_range=np.array([r0, 2 * r0]), **radar)
    loss2 = float(course.db10(s1[0] / s1[1]))
    print(f"  doubling the range costs {loss2:.2f} dB (R^-4); a one-way R^-2 law would cost {20 * math.log10(2):.2f} dB")
    check_close("SNR(R)/SNR(2R) = 40 log10 2 dB", loss2, 40 * math.log10(2), 1e-9)
    req = 13.2
    rmax = float(course.max_detection_range(req, **radar))
    root = _ch01_brentq(lambda r: float(course.db10(course.radar_equation_snr(target_range=r, **radar))) - req,
                        1e3, 1e6)
    print(f"  required SNR {req} dB: R_max = {rmax / 1e3:.2f} km (> R_u = {ru / 1e3:.2f} km)")
    check_close("R_max = R0 10^((SNR(R0) - SNR_req)/40)", rmax, r0 * 10 ** ((snr_db - req) / 40), 1e-6)
    check_close("R_max = root of SNR(R) = SNR_req (bisection)", rmax, root, 1e-3)

    # --- a second-time-around echo -------------------------------------------------
    fs = 10e6
    ranges = np.array([60e3, 160e3])
    amps = (ranges[0] / ranges) ** 2                     # echo amplitude ~ R^-2 (power ~ R^-4)
    data = course.simulate_pulse_echoes(ranges, amps, prf, tau, fs, n_pulses=3)
    pulse = np.ones(int(round(tau * fs)))
    bin_m = c_exact / (2 * fs)
    print(f"  simulated echoes, fs = 10 MHz (range bin {bin_m:.2f} m), targets at 60 km and 160 km, 3 PRIs:")
    found = []
    for m in range(3):
        y = np.abs(course.fft_correlate(data[m], pulse)[len(pulse) - 1:])
        peaks = [i for i in range(1, len(y) - 1) if y[i] > 0.05 * y.max() and y[i] >= y[i - 1] and y[i] > y[i + 1]]
        found.append([(i * bin_m, y[i]) for i in peaks])
        print(f"    PRI {m}: peaks at " + ", ".join(f"{r / 1e3:.3f} km (|y| = {a:.3f})" for r, a in found[-1]))
    want_app = float(course.apparent_range(160e3, prf))
    check("PRI 0: only the 60 km target (the 160 km echo of pulse 0 arrives in PRI 1)", len(found[0]) == 1)
    check_close("PRI 2: near peak at 60 km (to half a range bin)", found[2][1][0], 60e3, bin_m / 2)
    check_close("PRI 2: folded peak at 160 km - c/(2 PRF) (to half a bin)", found[2][0][0], 160e3 - ru, bin_m / 2)
    check_close("apparent_range(160 km) = 160 km - R_u", want_app, 160e3 - c_exact / (2 * prf), 1e-6)
    ratio = (found[2][0][1] / found[2][1][1]) ** 2
    sig_app = 1.0 * ratio * (found[2][0][0] / 60e3) ** 4
    print(f"    echo power ratio {10 * math.log10(ratio):.2f} dB; read at the apparent range, a 1 m^2 target"
          f" looks like {10 * math.log10(sig_app):.2f} dBsm")
    check_close("echo power ratio = 40 log10(60/160) dB", 10 * math.log10(ratio), 40 * math.log10(60 / 160), 1e-9)
    check_close("radar equation: sigma_app at R_app gives the SNR of 1 m^2 at 160 km",
                float(course.db10(course.radar_equation_snr(**dict(radar, rcs=sig_app), target_range=found[2][0][0]))),
                float(course.db10(course.radar_equation_snr(**radar, target_range=160e3))), 1e-9)

    exercise_answers()
    prf_300 = 1.0 / float(course.delay_from_range(300e3))
    print(f"  1. R_u = 300 km needs PRF <= {prf_300:.2f} Hz")
    check_close("1. PRF = c/(2 R_u)", prf_300, c_exact / 600e3, 1e-9)
    r_big = float(course.max_detection_range(req, **{**radar, "gain_db": 40 + 20 * math.log10(2)}))
    print(f"  2. dish diameter x2 (G +{20 * math.log10(2):.2f} dB): R_max = {r_big / 1e3:.2f} km = {r_big / rmax:.4f} x")
    check_close("2. R_max scales with D (G^2 ~ D^4)", r_big / rmax, 2.0, 1e-12)
    r_long = float(course.max_detection_range(req, **{**radar, "bandwidth": 1e5}))
    print(f"  3. tau = 10 us, B = 100 kHz: SNR +10 dB, R_max = {r_long / 1e3:.2f} km,"
          f" resolution {float(course.pulse_range_resolution(10e-6)):.1f} m")
    check_close("3. R_max x 10^(10/40)", r_long, rmax * 10 ** 0.25, 1e-6)
    check_close("3. resolution c (10 us)/2", float(course.pulse_range_resolution(10e-6)), c_exact * 5e-6, 1e-9)


def _ch01_brentq(f, a, b):
    """Plain bisection (independent of scipy) for a sign change of f on [a, b]."""
    fa = f(a)
    for _ in range(200):
        m = 0.5 * (a + b)
        fm = f(m)
        if (fm > 0) == (fa > 0):
            a, fa = m, fm
        else:
            b = m
    return 0.5 * (a + b)

def chapter_2():
    from scipy import optimize, special
    c_exact = 299792458.0
    # --- gain and effective aperture --------------------------------------------
    f0 = 3e9
    lam = c_exact / f0
    ae = float(course.effective_aperture(40.0, f0))
    dish = math.sqrt(4 * ae / math.pi)
    print(f"  G = 40 dBi at 3 GHz: A_e = G lam^2/(4 pi) = {ae:.3f} m^2,"
          f" a uniformly lit dish of diameter {dish:.3f} m")
    check_close("A_e = 10^4 lam^2/(4 pi)", ae, 1e4 * lam**2 / (4 * math.pi), 1e-9)
    check_close("G = (pi D/lam)^2 for that dish (dB)", float(course.db10(course.gain_from_aperture(ae, f0))),
                20 * math.log10(math.pi * dish / lam), 1e-9)

    # --- aperture patterns: numerical Fourier/Hankel integrals vs closed forms ----
    sinc = np.sinc
    closed = {
        ("line", "uniform"): lambda u: sinc(u),
        ("line", "cosine"): lambda u: _ch02_cosine(u),
        ("line", "hamming"): lambda u: (0.54 * sinc(u) + 0.23 * (sinc(np.asarray(u) - 1) + sinc(np.asarray(u) + 1))) / 0.54,
        ("circular", "uniform"): lambda u: _ch02_airy(u, 1),
        ("circular", "parabolic"): lambda u: _ch02_airy(u, 2),
    }
    print("  aperture      taper       HPBW (lam/D)  1st null (lam/D)  peak sidelobe  taper eff.")
    metrics = {}
    for (kind, taper), exact in closed.items():
        if kind == "line":
            num = lambda u, t=taper: course.line_aperture_pattern(u, t)
            eff = course.taper_efficiency(taper)
            eff_s = f"{eff:.4f}"
        else:
            num = lambda u, t=taper: course.circular_aperture_pattern(u, t)
            eff_s = "   -"
        u_test = np.linspace(0, 5, 501)
        err = float(np.max(np.abs(num(u_test) - exact(u_test))))
        m = course.beam_metrics(num)
        metrics[(kind, taper)] = m
        print(f"  {kind:12s}  {taper:10s}  {m[0]:10.4f}    {m[1]:10.4f}       {m[2]:+8.2f} dB    {eff_s}")
        check(f"{kind} {taper}: numerical pattern = closed form to 1e-6 (max err {err:.1e})", err < 1e-6)
    # independent closed-form constants
    psl_hc = course.beam_metrics(closed[("line", "hamming")])[2]
    print(f"  Hamming line: peak sidelobe {psl_hc:.4f} dB from the closed form, "
          f"{metrics[('line', 'hamming')][2]:.4f} dB from the 2000-point integral")
    check_close("Hamming line: integral sidelobe vs closed form (dB)", metrics[("line", "hamming")][2], psl_hc, 2e-4)
    u_h = optimize.brentq(lambda u: sinc(u) ** 2 - 0.5, 0.1, 0.9)
    u_s = optimize.brentq(lambda u: math.tan(math.pi * u) - math.pi * u, 1.2, 1.49)
    print(f"  uniform line: half power at u = {u_h:.4f}, first sidelobe at u = {u_s:.4f} (tan(pi u) = pi u)")
    check_close("uniform line: HPBW = 2u, sinc^2(u) = 1/2", metrics[("line", "uniform")][0], 2 * u_h, 1e-6)
    check_close("uniform line: sidelobe at tan(pi u) = pi u, 20 log|sinc|", metrics[("line", "uniform")][2],
                20 * math.log10(abs(sinc(u_s))), 2e-5)
    check_close("uniform line: first null at u = 1", metrics[("line", "uniform")][1], 1.0, 1e-5)
    a_h = optimize.brentq(lambda u: _ch02_airy(u, 1) ** 2 - 0.5, 0.1, 0.9)
    x_s = special.jn_zeros(2, 1)[0]                     # extrema of 2J1(x)/x: (2J1/x)' = -2J2/x = 0
    check_close("uniform circle: HPBW from (2J1(x)/x)^2 = 1/2", metrics[("circular", "uniform")][0], 2 * a_h, 1e-6)
    check_close("uniform circle: sidelobe 2J1(x)/x at J2(x) = 0", metrics[("circular", "uniform")][2],
                20 * math.log10(abs(2 * special.j1(x_s) / x_s)), 1e-6)
    check_close("uniform circle: first null j_{1,1}/pi", metrics[("circular", "uniform")][1],
                special.jn_zeros(1, 1)[0] / math.pi, 1e-5)
    check_close("parabolic circle: first null j_{2,1}/pi", metrics[("circular", "parabolic")][1],
                special.jn_zeros(2, 1)[0] / math.pi, 1e-5)
    check_close("cosine line: first null at u = 3/2", metrics[("line", "cosine")][1], 1.5, 1e-5)
    check_close("cosine line: efficiency 8/pi^2", course.taper_efficiency("cosine"), 8 / math.pi**2, 1e-6)
    check_close("Hamming line: efficiency 0.54^2/(0.54^2 + 0.46^2/2)", course.taper_efficiency("hamming"),
                0.54**2 / (0.54**2 + 0.46**2 / 2), 1e-6)
    mu, mh = metrics[("line", "uniform")], metrics[("line", "hamming")]
    eff_h = course.taper_efficiency("hamming")
    print(f"  Hamming vs uniform line: sidelobe {mh[2] - mu[2]:+.2f} dB, beamwidth x {mh[0] / mu[0]:.3f},"
          f" gain x {eff_h:.4f} ({10 * math.log10(eff_h):+.3f} dB)")
    check_close("Hamming gain loss = SNR loss of a Hamming pulse-compression taper, Chapter 6 (dB)",
                -10 * math.log10(eff_h), course.window_snr_loss_db(course.compression_taper("hamming", 4000)), 1e-6)
    bw = metrics[("circular", "uniform")][0] * lam / dish
    print(f"  the 40 dBi dish: HPBW = {metrics[('circular', 'uniform')][0]:.3f} lam/D = {math.degrees(bw):.3f} deg")
    check_close("dish beamwidth (deg) from the Airy closed form", math.degrees(bw), math.degrees(2 * a_h * lam / dish), 1e-6)

    # --- the radar horizon --------------------------------------------------------
    ke = 4 / 3 * 6371e3
    coef = float(course.radar_horizon(1.0)) / 1e3
    print(f"  4/3-earth horizon: d = sqrt(2 k R_e h) = {coef:.4f} sqrt(h) km (h in m)")
    check_close("horizon coefficient sqrt(2 (4/3) 6371 km x 1 m)", coef, math.sqrt(2 * ke * 1.0) / 1e3, 1e-12)
    h_r, h_t = 20.0, 5.0
    d_tot = float(course.radar_horizon(h_r) + course.radar_horizon(h_t))
    d_exact = math.sqrt((ke + h_r) ** 2 - ke**2) + math.sqrt((ke + h_t) ** 2 - ke**2)
    print(f"  radar at {h_r:g} m, target at {h_t:g} m: line of sight to {d_tot / 1e3:.2f} km"
          f" (exact tangent geometry {d_exact / 1e3:.2f} km)")
    check_close("horizon: approximation vs exact tangent lengths (m)", d_tot, d_exact, 0.1)

    # --- multipath lobing over a flat sea -----------------------------------------
    f1 = 10e9
    lam1 = c_exact / f1
    r_peak = 4 * h_r * h_t / lam1
    r_null = 2 * h_r * h_t / lam1
    print(f"  10 GHz, h_radar = {h_r:g} m, h_target = {h_t:g} m: last lobe peak 4 h_r h_t/lam = {r_peak / 1e3:.3f} km,"
          f" nulls at {r_null / 1e3:.3f} km/n")
    print("     R (km)   F^4 flat-earth (dB)   F^4 exact geometry (dB)")
    rs = np.array([r_null / 2, r_peak / 3, r_null, r_peak, 20e3, 25e3])
    f_apx = course.flat_earth_propagation_factor(rs, h_r, h_t, f1)
    f_ex = course.two_ray_propagation_factor(rs, h_r, h_t, f1)
    for r, a, e in zip(rs, f_apx, f_ex):
        print(f"    {r / 1e3:7.3f}   {_ch02_db4(a):>12s}        {_ch02_db4(e):>12s}")
    check("nulls (n = 1, 2): flat-earth F < 1e-9", float(np.max(f_apx[[0, 2]])) < 1e-9)
    check_close("lobe peaks: F^4 = 16 (+12.04 dB)", float(40 * np.log10(f_apx[3])), 40 * math.log10(2), 1e-9)
    rr = np.linspace(3e3, 30e3, 2701)
    dev = float(np.max(np.abs(course.two_ray_propagation_factor(rr, h_r, h_t, f1)
                              - course.flat_earth_propagation_factor(rr, h_r, h_t, f1))))
    print(f"  max |F_exact - F_flat| over 3-30 km: {dev:.1e}")
    check("exact geometry agrees with the flat-earth F to 1e-3 over 3-30 km", dev < 1e-3)
    p = lambda r: 40 * math.log10(float(course.two_ray_propagation_factor(r, h_r, h_t, f1))) - 40 * math.log10(r)
    for r in (1.5 * r_peak, d_tot):
        x = 2 * math.pi * h_r * h_t / (lam1 * r)
        slope = (p(r * 1.001) - p(r / 1.001)) / (2 * math.log10(1.001))
        print(f"  echo power slope at R = {r / 1e3:.2f} km: {slope:.2f} dB/decade"
              f" (-40(1 + x cot x) = {-40 * (1 + x / math.tan(x)):.2f}; free space -40, x -> 0: -80)")
        check_close(f"slope at {r / 1e3:.2f} km vs -40(1 + x cot x), x = 2 pi h_r h_t/(lam R)", slope,
                    -40 * (1 + x / math.tan(x)), 0.01)

    # --- atmospheric attenuation in the Chapter 1 budget ---------------------------
    radar = dict(peak_power=1e6, gain_db=40.0, frequency=3e9, rcs=1.0, bandwidth=1e6,
                 noise_figure_db=3.0, losses_db=6.0)
    alpha = 0.01
    r_att = course.max_detection_range_attenuated(13.2, alpha, **radar)
    r_free = float(course.max_detection_range(13.2, **radar))
    print(f"  Chapter 1 radar, alpha = {alpha} dB/km one way: R_max {r_free / 1e3:.2f} km -> {r_att / 1e3:.2f} km"
          f" (x {r_att / r_free:.3f}; two-way loss {float(course.two_way_atmospheric_loss_db(r_att, alpha)):.2f} dB)")
    check_close("attenuated R_max solves 40 log10(R_free/R) = 2 alpha R (dB)",
                40 * math.log10(r_free / r_att), 2 * alpha * r_att / 1e3, 1e-6)

    exercise_answers()
    d_need = math.sqrt(4 * 1e4 * lam**2 / (4 * math.pi) / (0.6 * math.pi))
    print(f"  1. 40 dBi at 3 GHz with aperture efficiency 0.6: D = {d_need:.3f} m")
    check_close("1. D = sqrt(4 A_e/(0.6 pi)) from G = 0.6 (pi D/lam)^2", 0.6 * (math.pi * d_need / lam) ** 2, 1e4, 1e-6)
    d2 = float(course.radar_horizon(25.0) + course.radar_horizon(5.0))
    print(f"  2. mast at 25 m, sea skimmer at 5 m: {d2 / 1e3:.2f} km")
    check_close("2. 4.1218 (sqrt 25 + sqrt 5) km", d2 / 1e3, coef * (5 + math.sqrt(5)), 1e-9)
    el1 = lam1 / (4 * h_r)
    print(f"  3. lowest lobe at elevation lam/(4 h_r) = {el1 * 1e3:.4f} mrad = {math.degrees(el1):.4f} deg")
    h_pk = optimize.minimize_scalar(lambda h: -float(course.flat_earth_propagation_factor(10e3, h_r, h, f1)),
                                    bounds=(0.0, lam1 * 10e3 / (2 * h_r)), method="bounded",
                                    options={"xatol": 1e-9}).x
    check_close("3. lowest lobe: height of the F maximum at 10 km / 10 km (rad)", h_pk / 10e3, el1, 1e-9)


def _ch02_airy(u, order):
    """Closed-form circular-aperture patterns: order 1 is 2J1(x)/x (uniform),
    order 2 is 8J2(x)/x^2 (parabolic 1 - rho^2), x = pi u; 1 at u = 0."""
    from scipy import special
    x = np.pi * np.asarray(u, dtype=float)
    xs = np.where(x == 0, 1.0, x)
    val = 2 * special.j1(xs) / xs if order == 1 else 8 * special.jv(2, xs) / xs**2
    return np.where(x == 0, 1.0, val)


def _ch02_cosine(u):
    """Closed-form pattern of the cosine-tapered line aperture, cos(pi u)/(1 - 4u^2), = pi/4 at |u| = 1/2."""
    u = np.asarray(u, dtype=float)
    den = 1 - 4 * u**2
    return np.where(np.abs(den) < 1e-12, np.pi / 4, np.cos(np.pi * u) / np.where(den == 0, 1.0, den))


def _ch02_db4(f):
    """F^4 in dB for printing, with deep nulls shown as '< -60'."""
    v = 40 * math.log10(max(float(f), 1e-300))
    return f"{v:+.2f}" if v > -60 else "< -60"

def chapter_3():
    from scipy import integrate
    c_exact = 299792458.0
    # --- the conducting sphere: Mie series across the three regions -------------
    kas = np.array([0.05, 0.1, 0.2, 0.5, 1.0, 1.028, 2.0, 5.0, 10.0, 20.0, 50.0])
    mie = course.sphere_rcs_normalized(kas)
    ref = np.array([_ch03_mie_recurrence(x) for x in kas])
    print("  conducting sphere, sigma/(pi a^2) from the Mie series:")
    print("      ka     sigma/pi a^2    9 (ka)^4     region")
    for x, s in zip(kas, mie):
        region = "Rayleigh" if x < 0.5 else ("resonance" if x < 10 else "optical")
        print(f"    {x:6.3f}   {s:12.6g}   {9 * x**4:10.4g}    {region}")
    check("Mie series (scipy Bessel) = independent recurrence implementation to 1e-9 (relative)",
          float(np.max(np.abs(mie / ref - 1))) < 1e-9)
    dev = mie[:2] / (9 * kas[:2] ** 4) - 1
    print(f"  Rayleigh: sigma/(9 (ka)^4 pi a^2) - 1 = {dev[0]:.3e} (ka = 0.05), {dev[1]:.3e} (ka = 0.1); ratio {dev[1] / dev[0]:.3f}")
    check_close("ka = 0.05: sigma/pi a^2 -> 9 (ka)^4 (relative)", mie[0] / (9 * kas[0] ** 4), 1.0, 1e-3)
    check_close("Rayleigh correction is O((ka)^2): deviation ratio for ka x 2", dev[1] / dev[0], 4.0, 0.01)
    q = course.sphere_scattering_efficiency(np.array([0.05, 100.0]))
    print(f"  total scattering: Q(0.05)/(10/3 (ka)^4) = {q[0] / (10 / 3 * 0.05**4):.5f}; Q(100) = {q[1]:.4f} (-> 2)")
    check_close("Rayleigh total scattering (10/3)(ka)^4 (relative)", q[0] / (10 / 3 * 0.05**4), 1.0, 1e-3)
    check_close("optical: total scattering -> 2 pi a^2 (extinction paradox)", q[1], 2.0, 0.01)
    check_close("optical: ka = 50 backscatter -> pi a^2", mie[-1], 1.0, 0.01)
    xs = np.linspace(0.9, 1.2, 3001)
    pk = course.sphere_rcs_normalized(xs)
    i = int(np.argmax(pk))
    print(f"  resonance peak: sigma/pi a^2 = {pk[i]:.4f} at ka = {xs[i]:.3f} (lambda = {2 * math.pi / xs[i]:.3f} a)")
    check_close("resonance peak value, recurrence implementation", pk[i], _ch03_mie_recurrence(xs[i]), 1e-9)
    check("peak exceeds the optical value by > 5 dB", 10 * math.log10(pk[i]) > 5)

    # --- a 10 cm sphere at three frequencies ------------------------------------
    a = 0.10
    print("  sphere a = 10 cm:")
    for f in (100e6, 477e6, 10e9):
        s = float(course.sphere_rcs(a, f))
        print(f"    f = {f / 1e6:7.0f} MHz  ka = {2 * math.pi * a * f / c_exact:7.3f}  sigma = {s:.4e} m^2 = {10 * math.log10(s):+7.2f} dBsm")
    s_lo = [float(course.sphere_rcs(a, f)) for f in (50e6, 100e6)]
    print(f"    Rayleigh: sigma(100 MHz)/sigma(50 MHz) = {s_lo[1] / s_lo[0]:.3f} (lambda^-4: 16)")
    check_close("lambda^-4 law at ka ~ 0.1-0.2 (to the O((ka)^2) correction)", s_lo[1] / s_lo[0], 16.0, 0.1)
    check_close("optical: 10 GHz sphere -> pi a^2 dBsm", 10 * math.log10(float(course.sphere_rcs(a, 10e9))),
                10 * math.log10(math.pi * a**2), 0.2)

    # --- plate and trihedral ----------------------------------------------------
    f0 = 10e9
    lam = c_exact / f0
    plate = float(course.flat_plate_rcs(1.0, f0))
    tri = float(course.trihedral_rcs(1.0, f0))
    print(f"  10 GHz: 1 m x 1 m plate {10 * math.log10(plate):.2f} dBsm; trihedral, 1 m edges {10 * math.log10(tri):.2f} dBsm")
    check_close("plate 4 pi A^2/lam^2 (dBsm)", 10 * math.log10(plate), 10 * math.log10(4 * math.pi / lam**2), 1e-9)
    check_close("trihedral = plate of effective area a^2/sqrt(3)", tri, float(course.flat_plate_rcs(1 / math.sqrt(3), f0)), 1e-6)
    th = np.radians([0.0, 0.5, 1.0, 2.0])
    po = course.rect_plate_rcs(1.0, 1.0, th, f0)
    num = np.array([_ch03_po_plate(1.0, 1.0, t, lam) for t in th])
    null = math.degrees(math.asin(lam / 2))
    print("  plate tilted by theta (physical optics):  " + ", ".join(
        f"{math.degrees(t):.3f} deg: {10 * math.log10(max(p, 1e-30)):+.2f} dBsm" for t, p in zip(th, po)))
    print(f"    first null at sin(theta) = lam/(2a): {null:.3f} deg")
    check("PO closed form = numerical surface integral (midpoint rule) to 1e-5 relative",
          bool(np.all(np.abs(po - num) <= 1e-5 * num)))
    check_close("null of the closed form at theta = asin(lam/2a)",
                float(course.rect_plate_rcs(1.0, 1.0, math.asin(lam / 2), f0)), 0.0, 1e-9)

    # --- Swerling fluctuations ---------------------------------------------------
    pd, pfa = 0.9, 1e-6
    eta = -math.log(pfa)
    print(f"  single pulse, P_d = {pd}, P_fa = 1e-6: required mean SNR")
    req = {}
    for case in (0, 1, 3):
        req[case] = course.swerling_required_snr_db(pd, pfa, case)
    for case in (0, 1, 3):
        print(f"    Swerling {case}: {req[case]:6.2f} dB  (fluctuation loss {req[case] - req[0]:+.2f} dB)")
    check_close("Swerling 1 closed form: SNR = ln P_fa/ln P_d - 1 (dB)", req[1],
                10 * math.log10(math.log(pfa) / math.log(pd) - 1), 1e-8)
    for case, dof in ((1, 1), (3, 2)):
        s = 10 ** (req[case] / 10)
        avg = integrate.quad(lambda p: float(course.marcum_q(math.sqrt(2 * p), math.sqrt(2 * eta)))
                             * p ** (dof - 1) * math.exp(-p * dof / s) / math.gamma(dof) * (dof / s) ** dof,
                             0, np.inf, limit=200)[0]
        check_close(f"Swerling {case}: Marcum Q averaged over the chi-square({2 * dof}) SNR density", avg, pd, 1e-7)
    rng = np.random.default_rng(3)
    n_mc = 40000
    for case in (1, 3):
        p_mc = course.monte_carlo_detection_probability(10 ** (req[case] / 10), pfa, n_mc, swerling=case, rng=rng)
        se = math.sqrt(pd * (1 - pd) / n_mc)
        print(f"    Monte Carlo, Swerling {case}, {n_mc} trials at {req[case]:.2f} dB: P_d = {p_mc:.4f} (3 s.e. = {3 * se:.4f})")
        check_close(f"Swerling {case}: Monte Carlo P_d within 3 standard errors", p_mc, pd, 3 * se)
    lo = {case: course.swerling_required_snr_db(0.3, pfa, case) for case in (0, 1)}
    print(f"  at P_d = 0.3: Swerling 0 {lo[0]:.2f} dB, Swerling 1 {lo[1]:.2f} dB (fluctuation helps)")
    check_close("Swerling 1 at P_d = 0.3, closed form (dB)", lo[1], 10 * math.log10(math.log(pfa) / math.log(0.3) - 1), 1e-8)
    check("below some P_d the fluctuating target needs less SNR", lo[1] < lo[0])

    exercise_answers()
    s_ray = 9 * math.pi * (2 * math.pi / 0.1) ** 4 * 1e-3**6
    print(f"  1. 1 mm conducting sphere at lam = 10 cm, ka = {2 * math.pi * 1e-3 / 0.1:.4f} (Rayleigh 9 pi k^4 a^6): {s_ray:.4e} m^2"
          f" = {10 * math.log10(s_ray):.2f} dBsm")
    check_close("1. Rayleigh formula vs the Mie series (relative)", s_ray / float(course.sphere_rcs(1e-3, c_exact / 0.1)),
                1.0, 1e-3)
    s2 = 10 * math.log10(math.log(pfa) / math.log(0.5) - 1)
    print(f"  2. Swerling 1, P_d = 0.5, P_fa = 1e-6: {s2:.2f} dB")
    check_close("2. root of P_fa^(1/(1+S)) = 0.5", course.swerling_required_snr_db(0.5, pfa, 1), s2, 1e-8)
    edge = (3 * 10 ** (30 / 10) * lam**2 / (4 * math.pi)) ** 0.25
    print(f"  3. trihedral of 30 dBsm at 10 GHz: edge {edge:.4f} m")
    check_close("3. trihedral_rcs(edge) = 30 dBsm", 10 * math.log10(float(course.trihedral_rcs(edge, f0))), 30.0, 1e-9)


def _ch03_mie_recurrence(x):
    """Backscatter sigma/(pi a^2) of a conducting sphere, with the spherical Bessel
    functions from recurrences (Miller's downward recurrence for j_n, upward for
    y_n) instead of scipy: an independent implementation of the Mie series."""
    nmax = int(x + 4 * x ** (1 / 3) + 2)
    start = nmax + 20 + int(x)
    j = np.zeros(start + 2)
    j[start] = 1e-300
    for n in range(start, 0, -1):
        j[n - 1] = (2 * n + 1) / x * j[n] - j[n + 1]
        if abs(j[n - 1]) > 1e250:
            j[n - 1:] *= 1e-250
    j0, j1 = math.sin(x) / x, math.sin(x) / x**2 - math.cos(x) / x
    j *= (j0 / j[0]) if abs(j0) > abs(j1) else (j1 / j[1])
    y = np.zeros(nmax + 1)
    y[0], y[1] = -math.cos(x) / x, -math.cos(x) / x**2 - math.sin(x) / x
    for n in range(1, nmax):
        y[n + 1] = (2 * n + 1) / x * y[n] - y[n - 1]
    h = j[:nmax + 1] + 1j * y
    total = 0j
    for n in range(1, nmax + 1):
        an = j[n] / h[n]
        bn = (x * j[n - 1] - n * j[n]) / (x * h[n - 1] - n * h[n])    # [x z_n]' = x z_{n-1} - n z_n
        total += (-1) ** n * (2 * n + 1) * (an - bn)
    return abs(total) ** 2 / x**2


def _ch03_po_plate(a, b, theta, lam, n=4000):
    """Physical-optics RCS of an a x b plate tilted by theta: 4 pi/lam^2 |cos(theta) *
    integral of exp(i 2k x sin(theta)) over the plate|^2, by the midpoint rule."""
    x = (np.arange(n) + 0.5) / n * a - a / 2
    integral = np.sum(np.exp(2j * (2 * math.pi / lam) * x * math.sin(theta))) * (a / n) * b
    return 4 * math.pi / lam**2 * abs(math.cos(theta) * integral) ** 2

def chapter_4():
    from scipy import integrate
    # --- thermal noise -------------------------------------------------------------
    n0_dbm = float(course.watts_to_dbm(course.thermal_noise_power(1.0)))
    print(f"  k T0 = {course.K_B * course.T0:.5e} W/Hz = {n0_dbm:.2f} dBm/Hz (T0 = 290 K)")
    check_close("kT0 in dBm/Hz from k = 1.380649e-23 J/K (exact)", n0_dbm,
                10 * math.log10(1.380649e-23 * 290 / 1e-3), 1e-9)

    # --- Friis cascade, closed form vs Monte Carlo ------------------------------------
    chains = {"LNA, mixer, IF amp": ([1.5, 8.0, 6.0], [20.0, -8.0, 30.0]),
              "mixer, LNA, IF amp": ([8.0, 1.5, 6.0], [-8.0, 20.0, 30.0])}
    n_mc = 400000
    rng = np.random.default_rng(4)
    print(f"  receiver cascade (NF dB / gain dB): LNA 1.5/20, mixer 8/-8, IF amplifier 6/30; Monte Carlo {n_mc} samples")
    for name, (nf, g) in chains.items():
        f_db = course.friis_noise_figure(nf, g)
        f_mc = course.simulate_receiver_cascade(nf, g, n_mc, rng)
        print(f"    {name}: Friis F = {f_db:.3f} dB (T_e = {float(course.noise_temperature(f_db)):.1f} K);"
              f" Monte Carlo {10 * math.log10(f_mc):.3f} dB")
        check_close(f"{name}: Monte Carlo F = Friis F, 3 s.e. ({3 / math.sqrt(n_mc):.2%})", f_mc,
                    10 ** (f_db / 10), 3 / math.sqrt(n_mc) * 10 ** (f_db / 10))
    nf1, g1 = chains["LNA, mixer, IF amp"]
    t_stage = [course.T0 * (10 ** (x / 10) - 1) for x in nf1]
    te = t_stage[0] + t_stage[1] / 10 ** (g1[0] / 10) + t_stage[2] / 10 ** ((g1[0] + g1[1]) / 10)
    check_close("F = 1 + (T1 + T2/G1 + T3/(G1 G2))/T0 (noise temperatures)",
                course.friis_noise_figure(*chains["LNA, mixer, IF amp"]), 10 * math.log10(1 + te / course.T0), 1e-9)

    # --- the envelope: Rayleigh, Rice, threshold -------------------------------------
    pfa = 1e-6
    t = float(course.envelope_threshold(pfa))
    print(f"  P_fa = 1e-6: envelope threshold T = sigma sqrt(-2 ln P_fa) = {t:.4f} sigma")
    tail = integrate.quad(lambda r: float(course.rician_pdf(r, 0.0)), t, np.inf)[0]
    check_close("integral of the Rayleigh pdf above T = P_fa (relative)", tail / pfa, 1.0, 1e-6)
    amp = 3.0
    q_int = integrate.quad(lambda r: float(course.rician_pdf(r, amp)), t, np.inf)[0]
    print(f"  A = 3 sigma: Q1(A/sigma, T/sigma) = {float(course.marcum_q(amp, t)):.6f}")
    check_close("Marcum Q (noncentral chi-square) = integral of the Rice pdf", float(course.marcum_q(amp, t)), q_int, 1e-9)
    rng = np.random.default_rng(5)
    n_fa = 1_000_000
    p_fa_mc = course.monte_carlo_detection_probability(0.0, 1e-3, n_fa, rng=rng)
    se = math.sqrt(1e-3 * (1 - 1e-3) / n_fa)
    print(f"  Monte Carlo, noise only, {n_fa} samples, P_fa = 1e-3: measured {p_fa_mc:.5f} (3 s.e. = {3 * se:.5f})")
    check_close("Monte Carlo P_fa within 3 standard errors", p_fa_mc, 1e-3, 3 * se)

    # --- the required single-pulse SNR -------------------------------------------------
    pd = 0.9
    s_exact = course.required_snr_db(pd, pfa)
    s_alb = float(course.albersheim_snr_db(pd, pfa))
    a_ = math.log(0.62 / pfa)
    b_ = math.log(pd / (1 - pd))
    print(f"  P_d = 0.9, P_fa = 1e-6: Marcum SNR = {s_exact:.3f} dB; Albersheim {s_alb:.3f} dB"
          f" (A = {a_:.4f}, B = {b_:.4f})")
    check_close("Marcum: Q1(sqrt(2 SNR), T/sigma) = 0.9 at that SNR",
                float(course.marcum_q(math.sqrt(2 * 10 ** (s_exact / 10)), t)), pd, 1e-10)
    check_close("Albersheim written out, n = 1", s_alb, (6.2 + 4.54 / math.sqrt(1.44)) * math.log10(a_ + 0.12 * a_ * b_ + 1.7 * b_), 1e-12)
    check("Albersheim within its stated 0.2 dB", abs(s_alb - s_exact) < 0.2)
    n_d = 100000
    p_d_mc = course.monte_carlo_detection_probability(10 ** (s_exact / 10), pfa, n_d, rng=rng)
    se = math.sqrt(pd * (1 - pd) / n_d)
    print(f"  Monte Carlo, {n_d} trials at {s_exact:.3f} dB: P_d = {p_d_mc:.4f} (3 s.e. = {3 * se:.4f})")
    check_close("Monte Carlo P_d within 3 standard errors", p_d_mc, pd, 3 * se)
    print("  required SNR at P_d = 0.9 against P_fa:")
    print("      P_fa     Marcum (dB)   Albersheim (dB)   T/sigma")
    worst = 0.0
    for e in (3, 4, 6, 8, 10, 12):
        p = 10.0 ** -e
        s = course.required_snr_db(pd, p)
        worst = max(worst, abs(float(course.albersheim_snr_db(pd, p)) - s))
        print(f"     1e-{e:<3d}   {s:9.2f}     {float(course.albersheim_snr_db(pd, p)):10.2f}       {float(course.envelope_threshold(p)):7.3f}")
        check_close(f"P_fa = 1e-{e}: Marcum P_d at required SNR", float(course.detection_probability(10 ** (s / 10), p)), pd, 1e-10)
    print(f"  from 1e-6 to 1e-12 (six decades): +{course.required_snr_db(pd, 1e-12) - s_exact:.2f} dB;"
          f" Albersheim within {worst:.3f} dB of Marcum in every row")
    check("Albersheim within 0.1 dB of the exact single-pulse SNR for 1e-12 <= P_fa <= 1e-3", worst < 0.1)

    # --- integration of N = 10 pulses ----------------------------------------------------
    n = 10
    s_coh = s_exact - 10 * math.log10(n)
    s_nc = course.required_snr_db(pd, pfa, n)
    s_alb10 = float(course.albersheim_snr_db(pd, pfa, n))
    print(f"  N = {n} pulses: coherent {s_coh:.2f} dB/pulse (gain {s_exact - s_coh:.2f} dB);"
          f" noncoherent {s_nc:.2f} dB/pulse (gain {s_exact - s_nc:.2f} dB, loss {s_nc - s_coh:.2f} dB);"
          f" Albersheim {s_alb10:.2f} dB")
    check_close("coherent: SNR_1 - 10 log10 N", float(course.db10(10 ** (s_coh / 10) * n)), s_exact, 1e-12)
    check_close("noncoherent: Monte Carlo of 10 square-law pulses gives P_d = 0.9 (3 s.e.)",
                course.monte_carlo_detection_probability(10 ** (s_nc / 10), pfa, 40000, n_pulses=n, rng=rng),
                pd, 3 * math.sqrt(pd * (1 - pd) / 40000))
    s_lin = _ch04_linear_detector_snr_db(pd, pfa, n)
    check_close("convolution method, N = 1, reproduces the Marcum value (dB)", _ch04_linear_detector_snr_db(pd, pfa, 1),
                s_exact, 0.01)
    print(f"  linear (envelope) detector, N = {n}, by numerical convolution of Rice densities: {s_lin:.2f} dB/pulse")
    print(f"  Albersheim - square law = {s_alb10 - s_nc:+.2f} dB; Albersheim - linear = {s_alb10 - s_lin:+.2f} dB")
    check("Albersheim (N = 10) within its 0.2 dB of the linear detector it was fitted to", abs(s_alb10 - s_lin) < 0.2)
    check("... but 0.2-0.4 dB below the square-law detector", 0.2 < s_nc - s_alb10 < 0.4)
    check("noncoherent gain lies between sqrt(N) and N (5 and 10 dB)", 5 < s_exact - s_nc < 10)

    exercise_answers()
    p1 = float(course.watts_to_dbm(course.thermal_noise_power(1e6, 3.0)))
    print(f"  1. noise power, B = 1 MHz, F = 3 dB: {p1:.2f} dBm")
    check_close("1. -173.98 + 60 + 3 dBm", p1, n0_dbm + 60 + 3, 1e-9)
    t2 = float(course.noise_temperature(course.friis_noise_figure(*chains["LNA, mixer, IF amp"])))
    print(f"  2. cascade noise temperature T0 (F - 1) = {t2:.1f} K")
    check_close("2. T_e = T1 + T2/G1 + T3/(G1 G2)", t2, te, 1e-6)
    rate = 1e6
    print(f"  3. 1e6 cells/s: one false alarm every {1 / (rate * 1e-6):.0f} s at 1e-6,"
          f" every {1 / (rate * 1e-8):.0f} s at 1e-8, for +{course.required_snr_db(pd, 1e-8) - s_exact:.2f} dB")
    check_close("3. SNR step 1e-6 -> 1e-8 (Albersheim estimate)", course.required_snr_db(pd, 1e-8) - s_exact,
                float(course.albersheim_snr_db(pd, 1e-8) - course.albersheim_snr_db(pd, 1e-6)), 0.1)


def _ch04_linear_detector_snr_db(pd, pfa, n, dr=0.002, size=2**15):
    """Per-pulse SNR (dB) for P_d at P_fa when n envelopes |A + noise| (sigma = 1 per
    quadrature) are summed: the density of the sum is the n-fold convolution of the
    Rice density, done by FFT on a grid of step dr; thresholds by interpolation."""
    from scipy import optimize
    r = np.arange(size) * dr

    def tail(a):
        p = course.rician_pdf(r, a) * dr
        s = np.maximum(np.fft.irfft(np.fft.rfft(p, n * size) ** n, n * size), 0.0)
        return np.cumsum(s[::-1])[::-1]               # P(sum >= grid point)

    grid = np.arange(n * size) * dr
    t0 = tail(0.0)
    thr = float(np.interp(-math.log(pfa), -np.log(np.maximum(t0, 1e-300)), grid))
    return float(optimize.brentq(lambda s_db: float(np.interp(thr, grid, tail(math.sqrt(2 * 10 ** (s_db / 10))))) - pd,
                                 0.0, 20.0, xtol=1e-6))

def chapter_5():
    from scipy import optimize, special

    def cc(label, got, want, tol):
        # round to 8 significant digits so the printed line is platform-independent
        check_close(label, float(f"{got:.8g}"), float(f"{want:.8g}"), tol)

    # --- 5.1 output SNR depends only on the energy
    rng = np.random.default_rng(5)
    n_trials = 4000
    fs = 1.0
    _, chirp = course.lfm_chirp(0.25, 64.0, fs)                  # BT = 16
    pulses = [
        ("rectangular, 64 samples, amplitude 1", course.rect_pulse(64, fs)),
        ("rectangular, 16 samples, amplitude 2", course.rect_pulse(16, fs, 2.0)),
        ("linear FM, 64 samples, BT = 16", chirp),
        ("random-phase code, 64 chips", np.exp(2j * np.pi * rng.random(64))),
    ]
    print(f"matched filter, noise power 1 per sample, {n_trials} noise draws per pulse:")
    print("  pulse                                   E    peak |s|^2   output SNR (MC)")
    for name, s in pulses:
        e = course.energy(s)
        snr, se = course.matched_filter_output_snr(s, 1.0, n_trials, rng)
        print(f"  {name:<38} {e:4.0f}   {np.max(np.abs(s))**2:5.2f}       "
              f"{course.db10(snr):6.2f} dB (+/- {course.db10(1 + se / snr):.2f})")
        check(f"{name}: SNR {snr:.2f} within 3 standard errors of E/sigma^2 = 64",
              abs(snr - 64.0) <= 3 * se)
    cc("E/sigma^2 = 64 in dB", float(course.db10(64.0)), 10 * math.log10(64), 1e-9)

    # --- 5.2 mismatch loss of practical filters on a rectangular pulse
    print("rectangular pulse through a non-matched filter (B = two-sided 3-dB bandwidth):")
    print("  B tau    RC loss    formula")
    for bt in (0.2, 0.4, 1.0, 2.0):
        x = math.pi * bt                                          # tau/RC
        exact = 2 * (1 - math.exp(-x)) ** 2 / x
        loss = -float(course.db10(course.rect_mismatch_efficiency(bt, "rc")))
        print(f"  {bt:5.1f}   {loss:6.3f} dB  {-10 * math.log10(exact):6.3f} dB")
        cc(f"RC loss at B tau = {bt} vs 2(1 - e^-x)^2/x", loss, -10 * math.log10(exact), 2e-3)
    bt_rc, loss_rc = course.optimum_mismatch("rc")
    x_star = optimize.brentq(lambda x: 2 * x * math.exp(-x) - (1 - math.exp(-x)), 0.5, 3.0)
    print(f"  RC optimum:    B tau = {bt_rc:.3f}, loss {loss_rc:.2f} dB "
          f"(from 2x e^-x = 1 - e^-x: x = {x_star:.4f}, B tau = {x_star / math.pi:.3f})")
    cc("RC optimum B tau vs root of 2x e^-x = 1 - e^-x", bt_rc, x_star / math.pi, 1e-3)
    cc("RC optimum loss (dB)", loss_rc, -10 * math.log10(2 * (1 - math.exp(-x_star)) ** 2 / x_star), 2e-3)

    def ideal_eff(b):                                             # (2/pi Si(pi B tau/2))^2 / B tau
        return (2 / math.pi * special.sici(math.pi * b / 2)[0]) ** 2 / b
    res = optimize.minimize_scalar(lambda b: -ideal_eff(b), bounds=(0.5, 3.0), method="bounded",
                                   options={"xatol": 1e-8})
    bt_id, loss_id = course.optimum_mismatch("ideal")
    print(f"  ideal low-pass optimum: B tau = {bt_id:.3f}, loss {loss_id:.2f} dB "
          f"(sine-integral formula: B tau = {res.x:.3f}, loss {-10 * math.log10(-res.fun):.2f} dB)")
    cc("ideal low-pass optimum B tau vs Si formula", bt_id, res.x, 2e-3)
    cc("ideal low-pass optimum loss (dB) vs Si formula", loss_id, -10 * math.log10(-res.fun), 1e-3)

    # --- 5.3 straddle loss: sampling the matched-filter output
    spp = 1000                                                    # fine samples per pulse length
    tri = course.fft_correlate(np.ones(spp), np.ones(spp))       # the triangle
    print("straddle loss of the rectangular pulse's triangle, sampled every Delta:")
    for frac in (0.5, 1.0):
        worst, mean = course.straddle_loss_db(tri, int(frac * spp))
        a = frac / 2
        want_worst = 20 * math.log10(1 - a)
        want_mean = 20 / math.log(10) * (-a - (1 - a) * math.log(1 - a)) / a
        print(f"  Delta = {frac:.1f} tau: worst {worst:.2f} dB, mean {mean:.2f} dB")
        cc(f"Delta = {frac} tau: worst = 20 log10(1 - Delta/(2 tau))", worst, want_worst, 1e-6)
        cc(f"Delta = {frac} tau: mean over offsets (closed form)", mean, want_mean, 5e-3)
    t = np.arange(-8000, 8001) / 1000.0                           # in units of 1/B
    worst_sinc, _ = course.straddle_loss_db(np.sinc(t), 1000)
    print(f"  sinc-shaped compressed pulse sampled every 1/B: worst {worst_sinc:.2f} dB")
    cc("sinc sampled at 1/B: worst = 20 log10 sinc(1/2) = 20 log10(2/pi)",
       worst_sinc, 20 * math.log10(2 / math.pi), 1e-6)

    exercise_answers()
    # 1. SNR gain of a 13-chip code
    snr13, se13 = course.matched_filter_output_snr(course.barker_code(13), 1.0, 4000, rng)
    print(f"  ex 1: 13-chip code: MC SNR gain {course.db10(snr13):.2f} dB; 10 log10 13 = {10 * math.log10(13):.2f} dB")
    check("ex 1: 13-chip code SNR within 3 standard errors of 13", abs(snr13 - 13) <= 3 * se13)
    # 2. RC optimum x = tau/RC
    print(f"  ex 2: x = tau/RC = {x_star:.4f}, B tau = {x_star / math.pi:.3f}, loss {loss_rc:.2f} dB")
    cc("ex 2: x = pi * optimum B tau from the module", math.pi * bt_rc, x_star, 3e-3)
    # 3. sample spacing for a 1 dB worst-case straddle loss
    delta = 2 * (1 - 10 ** (-1 / 20))
    tri_fine = course.fft_correlate(np.ones(10000), np.ones(10000))
    worst1, _ = course.straddle_loss_db(tri_fine, int(round(delta * 10000)))
    print(f"  ex 3: Delta = {delta:.4f} tau (fs = {1 / delta:.3f} MHz for tau = 1 us): worst {worst1:.3f} dB")
    cc("ex 3: worst straddle loss at Delta = 0.2175 tau", worst1, -1.0, 2e-3)
    # 4. equal energies, different resolutions
    e_long = course.energy(course.rect_pulse(10e-6, 10e6, math.sqrt(1e3)), 1 / 10e6)     # 1 kW for 10 us
    e_short = course.energy(course.rect_pulse(1e-6, 10e6, math.sqrt(10e3)), 1 / 10e6)    # 10 kW for 1 us
    r_long, r_short = course.C_LIGHT * 10e-6 / 2, course.C_LIGHT * 1e-6 / 2
    print(f"  ex 4: energies {e_long * 1e3:.1f} mJ and {e_short * 1e3:.1f} mJ; "
          f"resolutions {r_long:.0f} m and {r_short:.1f} m")
    check("ex 4: equal energies 10 mJ (energy of the sampled pulses)", abs(e_long - 0.01) < 1e-12 and abs(e_short - 0.01) < 1e-12)
    cc("ex 4: c tau/2 for 10 us (m)", r_long, 1498.96229, 1e-4)

def chapter_6():
    from scipy import optimize

    def cc(label, got, want, tol):
        # round to 8 significant digits so the printed line is platform-independent
        check_close(label, float(f"{got:.8g}"), float(f"{want:.8g}"), tol)

    c = course.C_LIGHT
    bw, dur = 10e6, 100e-6
    fs = 4 * bw
    k = bw / dur
    t, s = course.lfm_chirp(bw, dur, fs)
    print(f"LFM pulse: B = {bw / 1e6:.0f} MHz, T = {dur * 1e6:.0f} us, BT = {bw * dur:.0f}, "
          f"k = {k:.3g} Hz/s, fs = {fs / 1e6:.0f} MHz ({len(s)} samples)")

    # --- 6.1 instantaneous frequency
    fi = course.instantaneous_frequency(s, fs)
    tm = 0.5 * (t[1:] + t[:-1])
    slope = np.polyfit(tm, fi, 1)[0]
    print(f"  instantaneous frequency {fi[0] / 1e6:+.3f} ... {fi[-1] / 1e6:+.3f} MHz, slope {slope:.6g} Hz/s")
    cc("slope of the instantaneous frequency = k = B/T", slope, k, 1e-3 * k)

    # --- 6.2 compression: width, sidelobes, compression ratio
    zero = len(s) - 1
    y = course.pulse_compress(s, s)
    _, width, psl = course.compressed_pulse_metrics(y, fs)
    sinc_w = 2 * optimize.brentq(lambda x: np.sinc(x) - 2 ** -0.5, 0.1, 0.9)   # 3-dB width of sinc, in 1/B
    xs = np.linspace(1.0, 2.0, 1_000_001)
    sinc_psl = 20 * math.log10(np.abs(np.sinc(xs)).max())
    tau = np.linspace(1e-6 * dur, 0.999 * dur, 2_000_001)
    exact = np.abs((dur - tau) * np.sinc(k * tau * (dur - tau))) / dur
    first_null = (dur - math.sqrt(dur * dur - 4 / k)) / 2
    exact_psl = 20 * math.log10(exact[tau > first_null].max())
    print(f"  compressed: peak {np.abs(y[zero]) / len(s):.6f} x T, 3-dB width {width * 1e9:.2f} ns "
          f"= {width * bw:.4f}/B; Rayleigh resolution c/(2B) = {c / (2 * bw):.2f} m")
    print(f"  compression ratio T/(1/B) = {dur * bw:.0f}; peak sidelobe {psl:.2f} dB "
          f"(exact |chi(tau,0)| for BT = 1000: {exact_psl:.2f} dB; sinc limit {sinc_psl:.2f} dB)")
    cc("3-dB width x B vs sinc 0.8859", width * bw, sinc_w, 2e-3)
    cc("peak sidelobe (dB) vs exact (T - |tau|) sinc(k tau (T - |tau|))", psl, exact_psl, 0.01)
    cc("BT = 1000 sidelobe is within 0.02 dB of the sinc limit", exact_psl, sinc_psl, 0.02)

    # --- 6.3 Hamming weighting: no free lunch
    w = course.compression_taper("hamming", len(s))
    yw = course.pulse_compress(s, s, "hamming")
    _, width_h, psl_h = course.compressed_pulse_metrics(yw, fs)
    loss = course.window_snr_loss_db(w)
    # second method: output SNR from the filter's peak response and its noise gain
    snr_ratio = (np.abs(yw[zero]) ** 2 / np.sum(np.abs(w * s) ** 2)) / course.energy(s)
    f = np.linspace(2.0, 20.0, 1_800_001)       # continuous Hamming transform beyond its first null
    def ham_ft(x):
        return (0.54 * np.sinc(x) + 0.23 * (np.sinc(x - 1) + np.sinc(x + 1))) / 0.54
    ham_psl = 20 * math.log10(np.abs(ham_ft(f)).max())
    ham_w = 2 * optimize.brentq(lambda x: ham_ft(x) - 2 ** -0.5, 0.1, 1.5)
    print(f"  Hamming: 3-dB width {width_h * 1e9:.1f} ns (x{width_h / width:.2f}), peak sidelobe {psl_h:.2f} dB "
          f"(continuous Hamming {ham_psl:.2f} dB), SNR loss {loss:.2f} dB")
    cc("Hamming peak sidelobe vs continuous transform", psl_h, ham_psl, 0.05)
    cc("Hamming SNR loss vs 10 log10((0.54^2 + 2 0.23^2)/0.54^2)",
       loss, 10 * math.log10((0.54 ** 2 + 2 * 0.23 ** 2) / 0.54 ** 2), 1e-3)
    cc("Hamming SNR loss vs peak^2/(noise gain E)", loss, -10 * math.log10(snr_ratio), 1e-9)
    cc(f"Hamming mainlobe widening vs continuous {ham_w:.4f}/{sinc_w:.4f}", width_h / width, ham_w / sinc_w, 3e-3)

    # --- 6.4 range-Doppler coupling
    fd = 50e3
    _, ydop = t, course.pulse_compress(s * np.exp(2j * np.pi * fd * t), s)
    t_peak, _, _ = course.compressed_pulse_metrics(ydop, fs)
    shift = t_peak - zero / fs
    drop = 20 * math.log10(np.abs(ydop).max() / np.abs(y).max())
    print(f"  Doppler {fd / 1e3:.0f} kHz: peak moves {shift * 1e6:+.4f} us ({c * shift / 2:+.2f} m), "
          f"changes {drop:+.3f} dB; f_d/k = {fd / k * 1e6:.4f} us, 20 log10(1 - f_d/B) = "
          f"{20 * math.log10(1 - fd / bw):.3f} dB")
    cc("Doppler shift of the peak = -f_d/k (us)", shift * 1e6, -fd / k * 1e6, 1e-4)
    cc("Doppler peak loss (dB) = 20 log10(1 - f_d/B)", drop, 20 * math.log10(1 - fd / bw), 2e-3)

    # --- 6.5 stretch processing
    adc = 250e3
    delays = np.array([200e-9, 600e-9])
    _, beat = course.stretch_beat_signal(delays, [1.0, 0.5], bw, dur, adc)
    ranges, prof = course.stretch_range_profile(beat, adc, k)
    peaks = sorted(ranges[np.argsort(prof)[-2:]])
    print(f"stretch processing: echoes at {delays[0] * 1e9:.0f} and {delays[1] * 1e9:.0f} ns, "
          f"beats {k * delays[0] / 1e3:.0f} and {k * delays[1] / 1e3:.0f} kHz, ADC {adc / 1e3:.0f} kHz "
          f"({len(beat)} samples)")
    print(f"  range peaks {peaks[0]:.3f} m and {peaks[1]:.3f} m; c tau/2 = "
          f"{c * delays[0] / 2:.3f} m and {c * delays[1] / 2:.3f} m; resolution c/(2B) = {c / (2 * bw):.2f} m")
    for got, want in zip(peaks, c * delays / 2):
        cc("stretch range peak = c tau/2 (m)", got, want, 1e-6)
    print(f"  beat resolution 1/T = {1 / dur / 1e3:.0f} kHz <-> c/(2kT) = {c / (2 * k * dur):.2f} m; "
          f"ADC rate {adc / 1e3:.0f} kHz instead of > {bw / 1e6:.0f} MHz")

    exercise_answers()
    # 1. BT and resolution
    print(f"  ex 1: BT = {100e-6 * 50e6:.0f}, c/(2B) = {c / (2 * 50e6):.3f} m, c T/2 = {c * 100e-6 / 2 / 1e3:.2f} km")
    _, s1 = course.lfm_chirp(50e6, 100e-6, 100e6)
    _, w1, _ = course.compressed_pulse_metrics(course.pulse_compress(s1, s1), 100e6)
    cc("ex 1: compressed 3-dB width x B for BT = 5000", w1 * 50e6, sinc_w, 2e-3)
    cc("ex 1: c/(2B) at 50 MHz (m)", c / (2 * 50e6), 2.99792458, 1e-8)
    # 2. range-Doppler coupling of a 600 m/s target at 10 GHz with k = 5e11 Hz/s
    fd2 = 2 * 600 / (c / 10e9)
    t2, s2 = course.lfm_chirp(10e6, 20e-6, 40e6)
    y2 = course.pulse_compress(s2 * np.exp(2j * np.pi * fd2 * t2), s2)
    tp2, _, _ = course.compressed_pulse_metrics(y2, 40e6)
    dt2 = (len(s2) - 1) / 40e6 - tp2
    print(f"  ex 2: f_d = {fd2 / 1e3:.2f} kHz, simulated shift {dt2 * 1e9:.2f} ns = {c * dt2 / 2:.2f} m; "
          f"f_d/k = {fd2 / 5e11 * 1e9:.2f} ns = {c * fd2 / 5e11 / 2:.2f} m")
    cc("ex 2: simulated shift (ns) vs f_d/k", dt2 * 1e9, fd2 / 5e11 * 1e9, 0.5)
    # 3. stretch IF bandwidth for a 300 m window at k = 5e11 Hz/s
    b_if = 5e11 * 2 * 300 / c
    _, beat3 = course.stretch_beat_signal([2 * 300 / c], [1.0], 10e6, 20e-6, 4e6)
    f3 = course.instantaneous_frequency(beat3[beat3 != 0], 4e6).mean()   # where the echo overlaps
    print(f"  ex 3: beat at the edge of a 300 m window: {abs(f3) / 1e6:.4f} MHz (k 2R/c = {b_if / 1e6:.4f} MHz)")
    cc("ex 3: simulated beat (MHz) vs k 2R/c", abs(f3) / 1e6, b_if / 1e6, 1e-6)
    # 4. Hann against Hamming
    loss_hann = course.window_snr_loss_db(course.compression_taper("hann", 4000))
    print(f"  ex 4: SNR loss Hann {loss_hann:.2f} dB, Hamming {loss:.2f} dB")
    cc("ex 4: Hann SNR loss vs 10 log10 1.5", loss_hann, 10 * math.log10(1.5), 1e-4)

def chapter_7():
    def cc(label, got, want, tol):
        # round to 8 significant digits so the printed line is platform-independent
        check_close(label, float(f"{got:.8g}"), float(f"{want:.8g}"), tol)

    def rect_af(tau, f, dur):                       # |chi| of a rectangular pulse of length dur
        tau = np.abs(tau)[:, None]
        return np.where(tau < dur, (dur - tau) * np.abs(np.sinc(f[None, :] * (dur - tau))), 0.0)

    volumes = []

    # --- 7.1 simple pulse: triangle in delay, sinc in Doppler
    fs, dur = 128e6, 1e-6
    s = course.rect_pulse(dur, fs)
    d, f, chi = course.ambiguity_function(s, fs, 2048)
    a = np.abs(chi)
    e = course.energy(s, 1 / fs)
    i0, j0 = len(d) // 2, len(f) // 2
    band = np.abs(f) <= 3 / dur
    err = np.max(np.abs(a[:, band] - rect_af(d, f[band], dur))) / dur
    print(f"simple pulse, T = 1 us, fs = 128 MHz: |chi(0,0)| = {a[i0, j0] * 1e6:.6f} us = E; "
          f"Doppler grid {f[1] - f[0]:.4g} Hz")
    print(f"  max | |chi| - (T - |tau|)|sinc(f (T - |tau|))| | / T over |f| <= 3/T: {err:.1e}")
    cc("|chi(0,0)| = E", a[i0, j0], e, 1e-15)
    check("zero-Doppler cut is the triangle T - |tau| (max error < 1e-12 T)",
          np.max(np.abs(a[:, j0] - (dur - np.abs(d)))) < 1e-12 * dur)
    check(f"whole surface matches the closed form to {err:.1e} T (< 1e-3: sampling, (pi f dt)^2/6)", err < 1e-3)
    volumes.append(("simple pulse", course.ambiguity_volume(d, f, chi), e))

    # --- 7.2 linear FM: the sheared ridge
    bw, dur2, fs2 = 10e6, 3.2e-6, 40e6
    k = bw / dur2
    _, s2 = course.lfm_chirp(bw, dur2, fs2)
    d2, f2, chi2 = course.ambiguity_function(s2, fs2, 1024)
    a2 = np.abs(chi2)
    tau = np.abs(d2)[:, None]
    lfm = np.where(tau < dur2, (dur2 - tau) * np.abs(np.sinc((f2[None, :] + k * d2[:, None]) * (dur2 - tau))), 0.0)
    near = np.abs(f2) <= 2e6
    err2 = np.max(np.abs(a2[:, near] - lfm[:, near])) / dur2
    row = int(np.argmin(np.abs(d2 - dur2 / 4)))
    f_ridge = f2[int(np.argmax(a2[row]))]
    print(f"linear FM, B = 10 MHz, T = 3.2 us (BT = 32): max error vs (T - |tau|)|sinc((f + k tau)(T - |tau|))| "
          f"over |f| <= 2 MHz: {err2:.1e} T")
    print(f"  at tau = T/4 = {d2[row] * 1e6:.2f} us the Doppler peak is at {f_ridge / 1e6:+.4f} MHz "
          f"(ridge -k tau = {-k * d2[row] / 1e6:+.4f} MHz), height {a2[row].max() / dur2:.4f} T (1 - |tau|/T = 0.75)")
    check(f"LFM surface matches the closed form to {err2:.1e} T (< 2e-3)", err2 < 2e-3)
    cc("ridge position at tau = T/4 (MHz) within half a Doppler bin", f_ridge / 1e6, -k * d2[row] / 1e6,
       (f2[1] - f2[0]) / 2e6)
    cc("ridge height at tau = T/4 over T", a2[row].max() / dur2, 0.75, 2e-3)
    volumes.append(("linear FM, BT = 32", course.ambiguity_volume(d2, f2, chi2), course.energy(s2, 1 / fs2)))

    # --- 7.3 Barker 13: delay sidelobes and Doppler sensitivity
    spc, chip = 8, 1e-6
    fs3 = spc / chip
    s3 = course.phase_coded_pulse(course.barker_code(13), spc)
    dur3 = 13 * chip
    d3, f3, chi3 = course.ambiguity_function(s3, fs3, 2 * len(s3) * 2)
    a3 = np.abs(chi3)
    e3 = course.energy(s3, 1 / fs3)
    i3, j3 = len(d3) // 2, len(f3) // 2
    zero_cut = a3[:, j3] / e3
    psl = 20 * math.log10(np.max(np.delete(zero_cut, np.s_[i3 - spc + 1:i3 + spc])))
    print(f"Barker 13 (1 us chips, 8 samples/chip): zero-Doppler peak sidelobe {psl:.2f} dB "
          f"(20 log10(1/13) = {20 * math.log10(1 / 13):.2f} dB)")
    cc("Barker 13 peak sidelobe (dB) = 20 log10(1/13)", psl, 20 * math.log10(1 / 13), 1e-9)
    fd = 1 / (2 * dur3)
    col = int(np.argmin(np.abs(f3 - fd)))
    _, cut = course.ambiguity_delay_cut(s3, fs3, fd)
    cut = np.abs(cut) / e3
    side = np.max(np.delete(cut, np.s_[i3 - spc + 1:i3 + spc]))
    print(f"  at f_d = 1/(2T) = {fd / 1e3:.2f} kHz: |chi(0, f_d)|/E = {cut[i3]:.4f} "
          f"(sinc(1/2) = 2/pi = {2 / math.pi:.4f}, {20 * math.log10(cut[i3]):.2f} dB); "
          f"highest sidelobe {20 * math.log10(side):.2f} dB re E, {20 * math.log10(side / cut[i3]):.2f} dB re the peak")
    check("the grid column at f_d = 1/(2T) equals the Doppler-shifted correlation (max diff < 1e-12)",
          abs(f3[col] - fd) < 1e-6 and np.max(np.abs(a3[:, col] / e3 - cut)) < 1e-12)
    cc("|chi(0, 1/(2T))|/E vs 2/pi (rectangular chips, 8 samples/chip)", cut[i3], 2 / math.pi, 2e-3)
    volumes.append(("Barker 13", course.ambiguity_volume(d3, f3, chi3), e3))

    # --- 7.4 pulse train: a bed of nails
    n_p, pri, fs4 = 8, 40, 8e6                          # 1 us pulses every 5 us: PRF 200 kHz
    s4 = course.pulse_train(course.rect_pulse(1e-6, fs4), n_p, pri)
    d4, f4, chi4 = course.ambiguity_function(s4, fs4, 640)
    a4 = np.abs(chi4)
    e4 = course.energy(s4, 1 / fs4)
    i4, j4 = len(d4) // 2, len(f4) // 2
    prf = fs4 / pri
    print(f"pulse train: {n_p} pulses of 1 us, PRI 5 us (PRF {prf / 1e3:.0f} kHz)")
    print("  range ambiguities |chi(m PRI, 0)|/E: "
          + ", ".join(f"m={m}: {a4[i4 + m * pri, j4] / e4:.4f}" for m in range(4)))
    for m in range(1, 4):
        cc(f"|chi({m} PRI, 0)|/E = (N - m)/N", a4[i4 + m * pri, j4] / e4, (n_p - m) / n_p, 1e-12)
    dop = [a4[i4, j4 + n * 640 // pri] / e4 for n in range(3)]

    def dirichlet(n):                               # the 8-sample pulse's spectrum at n PRF, re its peak
        return 1.0 if n == 0 else abs(math.sin(math.pi * n * 8 / pri) / (8 * math.sin(math.pi * n / pri)))
    print("  Doppler ambiguities |chi(0, n PRF)|/E: "
          + ", ".join(f"n={n}: {dop[n]:.4f}" for n in range(3))
          + f"; continuous sinc(n/5): {np.sinc(1 / 5):.4f}, {np.sinc(2 / 5):.4f}")
    for n in (1, 2):
        cc(f"|chi(0, {n} PRF)|/E vs the sampled pulse's Dirichlet kernel", dop[n], dirichlet(n), 1e-12)
        cc(f"|chi(0, {n} PRF)|/E vs continuous sinc(n tau_p/T_r)", dop[n], np.sinc(n / 5), 5e-3)
    null = a4[i4, j4 + 640 // (pri * n_p)] / e4
    print(f"  first Doppler null at 1/(N PRI) = {prf / n_p / 1e3:.0f} kHz: |chi|/E < 1e-12: {null < 1e-12}")
    check("Doppler null of the train at 1/(N PRI)", null < 1e-12)
    volumes.append(("pulse train, 8 pulses", course.ambiguity_volume(d4, f4, chi4), e4))

    # --- 7.5 the volume theorem
    print("volume theorem: integral of |chi|^2 over delay and Doppler / E^2")
    for name, vol, en in volumes:
        print(f"  {name:<24} {vol / en ** 2:.12f}")
        cc(f"{name}: volume / E^2", vol / en ** 2, 1.0, 1e-9)

    exercise_answers()
    # 1. Barker 13 of 1 us chips: first Doppler null at 1/T
    col1 = int(np.argmin(np.abs(f3 - 1 / dur3)))
    print(f"  ex 1: first Doppler null of the 13 us Barker code at 1/T = {1 / dur3 / 1e3:.2f} kHz: "
          f"|chi(0, 1/T)|/E < 1e-12: {a3[i3, col1] / e3 < 1e-12}; simple pulse of 13 us: same cut")
    check("ex 1: |chi(0, 1/T)| = 0 for the Barker code", a3[i3, col1] / e3 < 1e-12 and abs(f3[col1] - 1 / dur3) < 1e-6)
    s_rect = course.rect_pulse(dur3, fs3)
    _, cut_r = course.ambiguity_delay_cut(s_rect, fs3, fd)
    cc("ex 1: zero-delay value at f_d = 1/(2T) is the same for rect and Barker",
       np.abs(cut_r[len(s_rect) - 1]) / course.energy(s_rect, 1 / fs3), cut[i3], 1e-12)
    # 2. LFM range-Doppler coupling: B = 1 MHz, T = 100 us, f_d = 10 kHz
    t5, s5 = course.lfm_chirp(1e6, 100e-6, 4e6)
    d5, y5 = course.ambiguity_delay_cut(s5, 4e6, 10e3)
    shift5 = d5[int(np.argmax(np.abs(y5)))]
    print(f"  ex 2: B = 1 MHz, T = 100 us, f_d = 10 kHz: ridge at tau = {shift5 * 1e6:+.2f} us "
          f"({course.C_LIGHT * abs(shift5) / 2:.1f} m); f_d/k = {10e3 / 1e10 * 1e6:.2f} us")
    cc("ex 2: delay of the peak (us) = -f_d/k, to half a lag sample", shift5 * 1e6, -1.0, 0.125)
    # 3. Barker 11
    s11 = course.barker_code(11)
    ac = np.abs(course.fft_correlate(s11, s11))
    psl11 = 20 * math.log10(np.max(np.delete(ac, 10)) / ac[10])
    print(f"  ex 3: Barker 11 peak sidelobe {psl11:.2f} dB (20 log10(1/11) = {20 * math.log10(1 / 11):.2f} dB)")
    cc("ex 3: Barker 11 peak sidelobe (dB)", psl11, 20 * math.log10(1 / 11), 1e-9)
    # 4. PRF 1 kHz, 32 pulses: Doppler null at 31.25 Hz, Doppler peaks every 1 kHz
    s6 = course.pulse_train(course.rect_pulse(8, 1.0), 32, 40)           # fs = 40 kHz, 0.2 ms pulses
    zero6 = len(s6) - 1
    e6 = course.energy(s6, 1 / 40e3)
    at = {fd6: abs(course.ambiguity_delay_cut(s6, 40e3, fd6)[1][zero6]) / e6 for fd6 in (31.25, 1000.0)}
    print(f"  ex 4: PRF 1 kHz, 32 pulses: |chi(0, 31.25 Hz)|/E < 1e-12: {at[31.25] < 1e-12}, "
          f"|chi(0, 1 kHz)|/E = {at[1000.0]:.4f} (sinc(0.2) = {np.sinc(0.2):.4f}); range ambiguity at "
          f"c/(2 PRF) = {course.C_LIGHT / 2e3 / 1e3:.1f} km")
    check("ex 4: Doppler null at 1/(N PRI) = 31.25 Hz", at[31.25] < 1e-12)
    cc("ex 4: Doppler peak at the PRF vs sinc(tau_p/T_r)", at[1000.0], np.sinc(0.2), 5e-3)

def chapter_8():
    def cc(label, got, want, tol):
        # round to 8 significant digits so the printed line is platform-independent
        check_close(label, float(f"{got:.8g}"), float(f"{want:.8g}"), tol)

    c = course.C_LIGHT
    f0 = 10e9
    lam = c / f0

    # --- 8.1 the Doppler shift as a pulse-to-pulse phase advance
    fd = float(course.doppler_shift(30.0, f0))
    x = course.slow_time_samples(0.0, 30.0, f0, 20e3, 64)
    f_meas = np.angle(np.sum(x[1:] * np.conj(x[:-1]))) * 20e3 / (2 * math.pi)
    print(f"10 GHz (lambda = {lam * 100:.4f} cm), v = 30 m/s: f_d = 2v/lambda = {fd:.2f} Hz; "
          f"phase advance over 64 pulses at 20 kHz PRF: {f_meas:.2f} Hz")
    cc("f_d from the pulse-to-pulse phase of R(t) = R0 - v t", f_meas, 2 * 30.0 * f0 / c, 1e-6)
    print(f"  Doppler cycles within a 1 us pulse: {fd * 1e-6:.4f}")

    # --- 8.2 blind speeds and the MTI cancellers
    prf = 1e3
    vb = [float(course.blind_speed(f0, prf, n)) for n in (1, 2)]
    app = float(course.fold_doppler(fd, prf))
    x1 = course.slow_time_samples(0.0, 30.0, f0, prf, 3)
    two = abs(x1[1] - x1[0])
    three = abs(x1[2] - 2 * x1[1] + x1[0])
    h2, h3 = (float(course.mti_response(app, prf, n)) for n in (2, 3))
    print(f"PRF 1 kHz: blind speeds {vb[0]:.2f} and {vb[1]:.2f} m/s; the 30 m/s target, {30 - vb[1]:.3f} m/s "
          f"above the second, folds to {app:.3f} Hz")
    print(f"  two-pulse canceller: |H| = {20 * math.log10(h2):.1f} dB (direct |x1 - x0| = {20 * math.log10(two):.1f} dB); "
          f"three-pulse: {20 * math.log10(h3):.1f} dB (direct {20 * math.log10(three):.1f} dB)")
    cc("first blind speed lambda PRF/2 (m/s)", vb[0], c / f0 * prf / 2, 1e-9)
    cc("folded Doppler = f_d - 2 PRF (Hz)", app, fd - 2 * prf, 1e-6)
    cc("two-pulse |H| = 2|sin(pi f/PRF)|", h2, 2 * abs(math.sin(math.pi * app / prf)), 1e-9)
    cc("two-pulse |H| from the slow-time samples", two, h2, 1e-9)
    cc("three-pulse |H| = (2|sin(pi f/PRF)|)^2", h3, (2 * math.sin(math.pi * app / prf)) ** 2, 1e-9)
    cc("three-pulse |H| from the slow-time samples", three, h3, 1e-9)

    # --- 8.3 MTI improvement factor against Gaussian clutter
    sigma_f = 10.0
    rng = np.random.default_rng(8)
    m = 200_000
    clutter = course.gaussian_clutter(3, m, sigma_f, prf, 1.0, rng)
    p_in = np.mean(np.abs(clutter) ** 2)
    print(f"Gaussian clutter spectrum, sigma_f = {sigma_f:.0f} Hz (sigma_v = {sigma_f * lam / 2:.3f} m/s), "
          f"PRF 1 kHz, {m} seeded realizations:")
    approx = {2: prf ** 2 / (2 * math.pi ** 2 * sigma_f ** 2), 3: prf ** 4 / (8 * math.pi ** 4 * sigma_f ** 4)}
    for n in (2, 3):
        w = course.mti_weights(n)
        out = clutter[:, :n] @ w
        p_out = np.mean(np.abs(out) ** 2)
        i_mc = np.sum(w ** 2) * p_in / p_out
        se = i_mc * np.sqrt(2.0 / m)                 # two sample means of exponential powers
        i_exact = course.mti_improvement_factor(n, sigma_f, prf)
        print(f"  {n}-pulse: I = {10 * math.log10(i_exact):.2f} dB (exact), "
              f"{10 * math.log10(approx[n]):.2f} dB (small-sigma formula), {10 * math.log10(i_mc):.2f} dB (Monte Carlo)")
        cc(f"{n}-pulse I vs small-sigma formula (relative)", i_exact / approx[n], 1.0, 0.01)
        check(f"{n}-pulse I: Monte Carlo {i_mc:.0f} within 3 standard errors of {i_exact:.0f}",
              abs(i_mc - i_exact) <= 3 * se)

    # --- 8.4 a range-Doppler map
    prf2, n_p, n_r = 10e3, 64, 128
    targets = [(20, 30.0, 1.0), (45, -50.0, 0.5), (70, 120.0, 1.0)]
    cube = course.complex_noise((n_p, n_r), 0.01, np.random.default_rng(80))
    for gate, v, amp in targets:
        cube[:, gate] += course.slow_time_samples(gate * 15.0, v, f0, prf2, n_p, amp)
    freqs, rd = course.range_doppler_map(cube, prf2)
    v_res = prf2 / n_p * lam / 2
    v_amb = lam * prf2 / 4
    print(f"range-Doppler map: PRF 10 kHz, N = {n_p} pulses: Doppler bin {prf2 / n_p:.2f} Hz = {v_res:.3f} m/s, "
          f"unambiguous +/- {v_amb:.2f} m/s")
    for gate, v, amp in targets:
        v_meas = freqs[int(np.argmax(np.abs(rd[:, gate])))] * lam / 2
        v_fold = float(course.fold_doppler(course.doppler_shift(v, f0), prf2)) * lam / 2
        print(f"  gate {gate:3d}: true {v:+7.2f} m/s, folded {v_fold:+7.2f} m/s, map peak {v_meas:+7.2f} m/s")
        cc(f"gate {gate}: map peak within half a bin of the folded velocity", v_meas, v_fold, v_res / 2)
    cc("unambiguous velocity lambda PRF/4: its Doppler shift is PRF/2 (Hz)", float(course.doppler_shift(v_amb, f0)),
       prf2 / 2, 1e-6)

    # --- 8.5 staggered PRFs and the Chinese remainder theorem
    prfs = [7e3, 8e3]
    v = 600.0
    fd5 = float(course.doppler_shift(v, f0))
    apparent = [fd5 % p for p in prfs]
    f_res = course.resolve_doppler_ambiguity(apparent, prfs, 56e3)
    print(f"staggered PRFs 7 and 8 kHz, v = {v:.0f} m/s: f_d = {fd5 / 1e3:.4f} kHz, seen as "
          f"{apparent[0] / 1e3:.4f} and {apparent[1] / 1e3:.4f} kHz; unfolded {f_res / 1e3:.4f} kHz = {f_res * lam / 2:.2f} m/s")
    cc("unfolded Doppler (Hz)", f_res, fd5, 1e-6)
    crt = course.chinese_remainder([5, 0], [7, 8])
    brute = next(x for x in range(56) if x % 7 == 5 and x % 8 == 0)
    print(f"  in 1 kHz units: x = 5 mod 7, 0 mod 8 -> x = {crt} (brute force {brute}); "
          f"unambiguous to 56 kHz = {56e3 * lam / 2:.1f} m/s")
    check("CRT matches brute force", crt == brute == 40)
    f = np.arange(1, 60001, dtype=float)
    both = np.maximum(course.mti_response(f, prfs[0]), course.mti_response(f, prfs[1]))
    first_blind = f[int(np.argmax(both < 1e-9))]
    print(f"  first common blind Doppler {first_blind / 1e3:.0f} kHz = {first_blind * lam / 2:.1f} m/s "
          f"(single PRFs: {course.blind_speed(f0, prfs[0]):.1f} and {course.blind_speed(f0, prfs[1]):.1f} m/s)")
    cc("first common blind Doppler = lcm(7, 8) kHz", first_blind, 56e3, 0.5)

    exercise_answers()
    # 1. L-band blind speed
    vb1 = float(course.blind_speed(1.3e9, 400.0))
    print(f"  ex 1: 1.3 GHz (lambda = {c / 1.3e9:.4f} m), PRF 400 Hz: first blind speed {vb1:.2f} m/s")
    folded1 = float(course.fold_doppler(course.doppler_shift(vb1, 1.3e9), 400.0))
    check("ex 1: the blind speed folds to zero Doppler (|f| < 1e-9 Hz)", abs(folded1) < 1e-9)
    cc("ex 1: blind speed (m/s)", vb1, c / 1.3e9 * 400 / 2, 1e-9)
    # 2. doubling the clutter width
    for n in (2, 3):
        i20 = course.mti_improvement_factor(n, 20.0, prf)
        i10 = course.mti_improvement_factor(n, 10.0, prf)
        a20 = prf ** 2 / (2 * math.pi ** 2 * 400) if n == 2 else prf ** 4 / (8 * math.pi ** 4 * 20.0 ** 4)
        print(f"  ex 2: sigma_f = 20 Hz, {n}-pulse: I = {10 * math.log10(i20):.2f} dB exact, "
              f"{10 * math.log10(a20):.2f} dB formula; doubling sigma_f cost {10 * math.log10(i10 / i20):.2f} dB")
        cc(f"ex 2: {n}-pulse cost of doubling sigma_f (dB) vs 10 log10 2^(2(n-1))",
           10 * math.log10(i10 / i20), 10 * math.log10(2 ** (2 * (n - 1))), 0.1)
        cc(f"ex 2: {n}-pulse I at 20 Hz (dB) vs formula", 10 * math.log10(i20), 10 * math.log10(a20), 0.1)
    # 3. Doppler resolution of 64 pulses at 10 kHz
    print(f"  ex 3: PRF/N = {prf2 / n_p:.2f} Hz = {v_res:.3f} m/s, CPI {n_p / prf2 * 1e3:.1f} ms")
    cc("ex 3: f_d of the resolution velocity = PRF/N", float(course.doppler_shift(v_res, f0)), prf2 / n_p, 1e-9)
    # 4. CRT: 2 mod 9, 3 mod 10
    x4 = course.chinese_remainder([2, 3], [9, 10])
    print(f"  ex 4: x = 2 mod 9, 3 mod 10 -> {x4} kHz = {x4 * 1e3 * lam / 2:.1f} m/s")
    check("ex 4: CRT 83 matches brute force", x4 == next(x for x in range(90) if x % 9 == 2 and x % 10 == 3) == 83)
    cc("ex 4: unfolded from PRFs 9 and 10 kHz (Hz)", course.resolve_doppler_ambiguity([2e3, 3e3], [9e3, 10e3], 90e3),
       83e3, 1e-9)

def chapter_9():
    from scipy import integrate, optimize, stats

    rng = np.random.default_rng(9)
    n, pfa, pd = 16, 1e-6, 0.9

    # --- the CA-CFAR multiplier and two Monte Carlo checks -------------------
    alpha = float(course.ca_cfar_alpha(n, pfa))
    print(f"  CA-CFAR, N = {n}, P_fa = 1e-6: alpha = {alpha:.4f} = {course.db10(alpha):.2f} dB "
          f"(known noise: ln(1/P_fa) = {math.log(1 / pfa):.4f} = {course.db10(math.log(1 / pfa)):.2f} dB)")
    p_rise = math.exp(-math.log(1 / pfa) / 10 ** 0.1)
    print(f"  fixed threshold set for P_fa = 1e-6, noise power 1 dB higher: P_fa = {p_rise:.3e} "
          f"({p_rise / pfa:.1f} times)")
    check_close("1 dB noise rise: exponential tail exp(-T/1.259) = (1e-6)^(10^-0.1)",
                float(course.weibull_exceedance(math.log(1 / pfa) / 10 ** 0.1, 2.0)), pfa ** (10 ** -0.1), 1e-15)
    zbar = rng.gamma(n, 1.0, 1_000_000) / n            # the CA noise estimate in unit noise
    cond = np.exp(-alpha * zbar)                       # P(x > alpha zbar | zbar) for x ~ Exp(1)
    est, se = cond.mean(), cond.std() / math.sqrt(len(cond))
    print(f"  conditional Monte Carlo, 10^6 noise estimates: P_fa = {est:.3e} +- {se:.1e}")
    check_close("P_fa(alpha) by conditional Monte Carlo = 1e-6 (3 standard errors)", est, pfa, 3 * se)

    a3 = float(course.ca_cfar_alpha(n, 1e-3))
    line = np.abs(course.complex_noise(1 << 21, 1.0, rng)) ** 2
    thr = course.cfar_threshold(line, n, 2, a3)
    tested = np.isfinite(thr)
    hits = int(np.sum(line[tested] > thr[tested]))
    m = int(tested.sum())
    print(f"  sliding CA-CFAR (8 + 8 reference, 2 + 2 guard cells) on {m} noise cells, "
          f"alpha = {a3:.4f} for P_fa = 1e-3: {hits} false alarms, P_fa = {hits / m:.4e}")
    check_close("sliding-window P_fa = 1e-3 (3 Poisson standard errors)", hits / m, 1e-3, 3 * math.sqrt(1e-3 / m))

    # --- CFAR loss for a Swerling 1 target -----------------------------------
    s_ideal = course.cfar_swerling1_required_snr(pfa, pd)
    print(f"  Swerling 1, P_d = 0.9, P_fa = 1e-6, known noise: SNR = {course.db10(s_ideal):.2f} dB")
    check_close("known noise: exponential tail exp(-T/(1+S)) at T = ln(1/P_fa) gives P_d",
                float(stats.expon.sf(math.log(1 / pfa), scale=1 + s_ideal)), pd, 1e-12)
    print("     N   required SNR (dB)   CFAR loss (dB)")
    for nn in (4, 8, 16, 32, 64):
        s_n = course.cfar_swerling1_required_snr(pfa, pd, nn)
        print(f"  {nn:4d}       {course.db10(s_n):7.2f}           {course.ca_cfar_loss_db(nn, pfa, pd):6.2f}")
    s16 = float(course.cfar_swerling1_required_snr(pfa, pd, n))
    root = optimize.brentq(lambda s: course.ca_cfar_pd_swerling1(s, alpha, n) - pd, 1.0, 1e5)
    check_close("N = 16: required SNR vs root of the P_d formula", s16, root, 1e-6 * root)
    trials = 200_000
    tgt = rng.exponential(1 + s16, trials)
    ref = rng.exponential(1.0, (trials, n))
    pd_mc = np.mean(tgt > alpha * ref.mean(axis=1))
    print(f"  Monte Carlo, {trials} trials at {course.db10(s16):.2f} dB: P_d = {pd_mc:.4f}")
    check_close("N = 16: Monte Carlo P_d at the required SNR (3 standard errors)",
                pd_mc, pd, 3 * math.sqrt(pd * (1 - pd) / trials))

    # --- an interfering target in the reference window -----------------------
    k = 12
    a_os = course.os_cfar_alpha(n, k, pfa)
    s = float(course.from_db10(25.0))
    print(f"  OS-CFAR, k = {k} of N = {n}: alpha = {a_os:.4f} = {course.db10(a_os):.2f} dB, "
          f"CFAR loss = {course.db10(optimize.brentq(lambda x: course.os_cfar_pd_swerling1(x, a_os, n, k) - pd, 1, 1e6) / s_ideal):.2f} dB")
    check_close("OS-CFAR P_fa(alpha) by conditional Monte Carlo over x_(k) = 1e-6 (3 s.e.)",
                *_ch09_os_pfa_mc(rng, a_os, n, k))
    ca_alone = float(course.ca_cfar_pd_swerling1(s, alpha, n))
    ca_int = float(course.ca_cfar_pd_swerling1(s, alpha, n, interferer_snr=s))
    os_alone = float(course.os_cfar_pd_swerling1(s, a_os, n, k))
    os_limit = float(course.os_cfar_pfa(a_os / (1 + s), n - 1, k))
    tgt = rng.exponential(1 + s, trials)
    ref = rng.exponential(1.0, (trials, n))
    ref[:, 0] = rng.exponential(1 + s, trials)         # the interferer
    ca_mc = np.mean(tgt > alpha * ref.mean(axis=1))
    os_mc = np.mean(tgt > a_os * np.partition(ref, k - 1, axis=1)[:, k - 1])
    print("  two Swerling 1 targets of 25 dB, one in the other's reference window:")
    print(f"    CA-CFAR: P_d alone {ca_alone:.4f}, with interferer {ca_int:.4f} (Monte Carlo {ca_mc:.4f})")
    print(f"    OS-CFAR: P_d alone {os_alone:.4f}, with interferer {os_mc:.4f} (Monte Carlo; "
          f"strong-interferer limit {os_limit:.4f})")
    se = math.sqrt(0.25 / trials)
    ref0 = rng.exponential(1.0, (trials, n))
    os_mc0 = np.mean(rng.exponential(1 + s, trials) > a_os * np.partition(ref0, k - 1, axis=1)[:, k - 1])
    check_close(f"OS-CFAR alone: Monte Carlo P_d {os_mc0:.4f} vs closed form (3 s.e.)", os_mc0, os_alone, 3 * se)
    check_close("CA-CFAR with interferer: Monte Carlo vs closed form (3 s.e.)", ca_mc, ca_int, 3 * se)
    check_close("OS-CFAR with interferer: Monte Carlo vs k-th of N - 1 cells (3 s.e. + 0.01)",
                os_mc, os_limit, 3 * se + 0.01)

    # --- clutter -------------------------------------------------------------
    sig0, rr, th, tau = 0.01, 10e3, math.radians(1.5), 1e-6
    sc = float(course.area_clutter_rcs(sig0, rr, th, tau))
    dr = course.C_LIGHT * tau / 2
    sector = 0.5 * th * ((rr + dr) ** 2 - rr ** 2)
    print(f"  area clutter: sigma0 = -20 dB, R = 10 km, 1.5 deg beam, 1 us pulse: cell "
          f"{sc / sig0:.0f} m^2, sigma_c = {sc:.1f} m^2 = {course.db10(sc):.2f} dBsm, "
          f"SCR of a 1 m^2 target = {course.db10(1 / sc):.2f} dB")
    check_close("cell area R theta c tau/2 vs annular sector (theta/2)((R + dR)^2 - R^2) (dR/2R = 0.75 %)",
                sc / sig0, sector, 0.01 * sector)

    print("  threshold / mean power for P_fa = 1e-6 on |x|^2:")
    t_ray = float(course.weibull_threshold_ratio(pfa, 2.0))
    t_wei = float(course.weibull_threshold_ratio(pfa, 1.0))
    t_k = course.k_clutter_threshold_ratio(pfa, 1.0)
    print(f"    Rayleigh (Weibull c = 2)   {t_ray:8.3f} = {course.db10(t_ray):.2f} dB")
    print(f"    Weibull c = 1              {t_wei:8.3f} = {course.db10(t_wei):.2f} dB")
    print(f"    K, nu = 1                  {t_k:8.3f} = {course.db10(t_k):.2f} dB")
    print(f"    over Rayleigh: Weibull c = 1 {course.db10(t_wei / t_ray):+.2f} dB, K nu = 1 {course.db10(t_k / t_ray):+.2f} dB")
    check_close("Rayleigh threshold = ln 1e6 = 6 ln 10", t_ray, 6 * math.log(10), 1e-12)
    check_close("Weibull c = 1: exceedance of its own threshold = 1e-6", float(course.weibull_exceedance(t_wei, 1.0)),
                pfa, 1e-15)
    quad = integrate.quad(lambda x: math.exp(-t_k / x) * math.exp(-x), 0, np.inf)[0]
    check_close("K, nu = 1: compound integral of exp(-t/x) over Exp(1) texture = 1e-6", quad, pfa, 1e-12)
    for name, x, t3 in (("Weibull c = 1", course.weibull_clutter(1.0, 1_000_000, rng),
                         float(course.weibull_threshold_ratio(1e-3, 1.0))),
                        ("K nu = 1", course.k_clutter(1.0, 1_000_000, rng),
                         course.k_clutter_threshold_ratio(1e-3, 1.0))):
        f = np.mean(np.abs(x) ** 2 > t3)
        check_close(f"{name} samples: exceedance of the 1e-3 threshold (3 s.e.)", f, 1e-3, 3 * math.sqrt(1e-3 / 1e6))
    leak = float(course.k_clutter_exceedance(t_ray, 1.0))
    xk = np.abs(course.k_clutter(1.0, 1_000_000, rng)) ** 2
    leak_mc = np.mean(xk > t_ray)
    print(f"  Rayleigh 1e-6 threshold in K (nu = 1) clutter: P_fa = {leak:.3e} "
          f"(Monte Carlo {leak_mc:.3e}), {leak / pfa:.0f} times too many")
    check_close("K clutter over the Rayleigh threshold: Monte Carlo (3 s.e.)", leak_mc, leak,
                3 * math.sqrt(leak / 1e6))

    exercise_answers()
    a32 = float(course.ca_cfar_alpha(32, pfa))
    print(f"  2. N = 32: alpha = {a32:.3f} = {course.db10(a32):.2f} dB; N -> inf: {math.log(1 / pfa):.3f}")
    check_close("2. alpha(32) vs 32(10^(6/32) - 1)", a32, 32 * (10 ** (6 / 32) - 1), 1e-12)
    check_close("2. alpha(N) -> ln(1/P_fa) at N = 10^7", float(course.ca_cfar_alpha(10 ** 7, pfa)),
                math.log(1 / pfa), 1e-4)
    nmin = next(nn for nn in range(2, 200) if course.ca_cfar_loss_db(nn, pfa, pd) < 1.0)
    print(f"  3. smallest N with CFAR loss < 1 dB: {nmin} "
          f"(loss {course.ca_cfar_loss_db(nmin, pfa, pd):.3f} dB; N = {nmin - 1}: "
          f"{course.ca_cfar_loss_db(nmin - 1, pfa, pd):.3f} dB)")
    s32 = optimize.brentq(lambda x: course.ca_cfar_pd_swerling1(x, a32, 32) - pd, 1.0, 1e5)
    check("3. loss falls through 1 dB between N = 31 and N = 32", nmin == 32)
    check_close("3. N = 32 loss vs root of the P_d formula over ln P_fa/ln P_d - 1",
                float(course.ca_cfar_loss_db(32, pfa, pd)), 10 * math.log10(s32 / s_ideal), 1e-9)
    t_k05 = course.k_clutter_threshold_ratio(pfa, 0.5)
    print(f"  4. K, nu = 1/2: threshold {t_k05:.3f} = {course.db10(t_k05):.2f} dB, Weibull c = 1: {t_wei:.3f}")
    check_close("4. K(nu = 1/2) threshold = Weibull(c = 1) threshold = (ln 1e6)^2/2", t_k05,
                math.log(1 / pfa) ** 2 / 2, 1e-8)


def _ch09_os_pfa_mc(rng, alpha, n, k):
    """(estimate, want, tol): conditional Monte Carlo of the OS-CFAR P_fa."""
    xk = np.partition(rng.exponential(1.0, (400_000, n)), k - 1, axis=1)[:, k - 1]
    cond = np.exp(-alpha * xk)
    return cond.mean(), 1e-6, 3 * cond.std() / math.sqrt(len(cond))

def chapter_10():
    from scipy import optimize

    n, d = 16, 0.5
    uni = np.ones(n)

    # --- the array factor: summation vs closed form --------------------------
    th = np.linspace(-np.pi / 2, np.pi / 2, 2001)
    th0 = math.radians(30)
    af = course.array_factor(th, uni, d, th0)
    psi = 2 * np.pi * d * (np.sin(th) - math.sin(th0))
    err = np.max(np.abs(af - course.uniform_array_factor(psi, n)))
    print(f"  N = {n}, d = lambda/2, steered to 30 deg: max |sum - sin(N psi/2)/(N sin(psi/2))| = {err:.1e}")
    check("array factor by summation = closed form (2001 angles, 1e-12)", err < 1e-12)

    # --- beamwidth and scan broadening ---------------------------------------
    psi_h = optimize.brentq(lambda p: math.sin(n * p / 2) / (n * math.sin(p / 2)) - 1 / math.sqrt(2),
                            1e-6, 2 * math.pi / n)
    du = 2 * psi_h / (2 * math.pi * d)                 # half-power width in sin(theta)
    print("  scan   exact HPBW    0.886 lambda/(N d cos th0)")
    for deg in (0, 30, 60):
        t0 = math.radians(deg)
        bw = course.array_beamwidth(uni, d, t0)
        approx = 0.886 / (n * d * math.cos(t0))
        print(f"  {deg:3d}   {math.degrees(bw):6.3f} deg    {math.degrees(approx):6.3f} deg")
        check_close(f"HPBW at {deg} deg vs arcsin(sin th0 + du/2) - arcsin(sin th0 - du/2)", bw,
                    math.asin(math.sin(t0) + du / 2) - math.asin(math.sin(t0) - du / 2), 1e-9)
    ratio = [course.array_beamwidth(uni, d, math.radians(t)) * n * d * math.cos(math.radians(t)) / 0.886
             for t in (0, 30, 60)]
    check("0.886 lambda/(N d cos th0) within 0.5 % at 0 and 30 deg, 2.3-2.5 % low at 60 deg",
          max(abs(ratio[0] - 1), abs(ratio[1] - 1)) < 0.005 and 0.023 < ratio[2] - 1 < 0.025)
    u_half = optimize.brentq(lambda x: math.sin(x) / x - 1 / math.sqrt(2), 0.1, 2.0)
    print(f"  large-N constant: 2 x (root of sinc x = 1/sqrt2)/pi = {2 * u_half / math.pi:.4f}")
    check_close("0.886 = 2 x 1.39156/pi", 2 * u_half / math.pi, 0.8859, 1e-4)

    # --- sidelobes and the Taylor taper --------------------------------------
    x1 = optimize.brentq(lambda x: math.tan(x) - x, 4.0, 4.6)
    sl_inf = 20 * math.log10(abs(math.sin(x1) / x1))
    sl16 = course.array_peak_sidelobe_db(uni)
    sl1024 = course.array_peak_sidelobe_db(np.ones(1024), oversample=16)
    print(f"  uniform peak sidelobe: N = 16 {sl16:.2f} dB, N = 1024 {sl1024:.2f} dB, sinc limit {sl_inf:.2f} dB")
    pk = optimize.minimize_scalar(lambda p: -abs(math.sin(n * p / 2) / (n * math.sin(p / 2))),
                                  bounds=(2 * math.pi / n, 4 * math.pi / n), method="bounded",
                                  options={"xatol": 1e-10})
    check_close("N = 16 peak sidelobe vs maximum of sin(N psi/2)/(N sin(psi/2)) in (2pi/N, 4pi/N)", sl16,
                20 * math.log10(-pk.fun), 0.005)
    check_close("N = 1024 peak sidelobe vs sinc limit (tan x = x)", sl1024, sl_inf, 0.005)
    tay = course.taylor_weights(n, 30.0, 5)
    sl_t = course.array_peak_sidelobe_db(tay)
    bw_t = course.array_beamwidth(tay, d)
    bw_u = course.array_beamwidth(uni, d)
    eta = course.array_taper_efficiency(tay)
    print(f"  Taylor (-30 dB, nbar = 5): peak sidelobe {sl_t:.2f} dB, HPBW {math.degrees(bw_t):.3f} deg "
          f"({bw_t / bw_u:.3f} x uniform), taper loss {-course.db10(eta):.2f} dB")
    check_close("Taylor peak sidelobe vs design -30 dB (0.5 dB)", sl_t, -30.0, 0.5)
    a_bs = course.ula_steering_vector(n, d, 0.0)
    snr_t = course.output_sinr(tay * a_bs, a_bs, np.eye(n))
    check_close("taper efficiency = output SNR of the tapered beam / N (white noise)", eta, snr_t / n, 1e-12)
    check("tapering widens the beam and loses SNR", bw_t > bw_u and eta < 1)
    ham = np.hamming(n)
    bw_h = course.array_beamwidth(ham, d)
    print(f"  Hamming ({n} elements): HPBW {math.degrees(bw_h):.3f} deg; Taylor weights: mean {tay.mean():.3f}, "
          f"peak {tay.max():.3f}")
    check_close("Hamming: |AF|^2 at the beam edge +-HPBW/2 = 1/2",
                float(np.max(np.abs(course.array_factor(np.array([-bw_h, bw_h]) / 2, ham, d)) ** 2)), 0.5, 1e-9)
    check_close("Taylor weights (norm=False): unit mean", float(tay.mean()), 1.0, 1e-12)

    # --- grating lobes -------------------------------------------------------
    d2, t45 = 0.7, math.radians(45)
    g = course.grating_lobe_directions(d2, t45)
    print(f"  d = 0.7 lambda steered to 45 deg: grating lobe at {math.degrees(g[0]):.2f} deg, "
          f"|AF| there = {abs(course.array_factor(g[0], uni, d2, t45)):.6f}; "
          f"grating-free scan limit {math.degrees(course.max_scan_without_grating_lobes(d2)):.2f} deg")
    check_close("grating lobe sin = sin 45 - 1/0.7", math.sin(g[0]), math.sqrt(0.5) - 1 / 0.7, 1e-12)
    check_close("|AF| at the grating lobe = 1 (psi = -2 pi)", abs(course.array_factor(g[0], uni, d2, t45)), 1.0, 1e-12)
    check_close("scan limit for 0.7 lambda: arcsin(3/7)", course.max_scan_without_grating_lobes(d2),
                math.asin(3 / 7), 1e-12)
    print(f"  scan loss (cos element) at 60 deg: {float(course.scan_loss_db(math.radians(60))):.2f} dB one-way")
    check_close("cos 60 deg = 1/2 -> -10 log10 2", float(course.scan_loss_db(math.radians(60))),
                -10 * math.log10(2), 1e-12)

    # --- MVDR: nulling a jammer ----------------------------------------------
    tj, jnr = math.radians(20), 40.0
    a0 = course.ula_steering_vector(n, d, 0.0)
    aj = course.ula_steering_vector(n, d, tj)
    cov = course.interference_covariance(n, d, tj, jnr)
    w = course.mvdr_weights(cov, a0)
    jj = 10 ** (jnr / 10)
    sinr = course.output_sinr(w, a0, cov)
    sm = n - jj * abs(np.vdot(a0, aj)) ** 2 / (1 + jj * n)        # Sherman-Morrison a^H R^-1 a
    q_db = 20 * math.log10(abs(np.vdot(a0, aj)) / n)
    null_db = 20 * math.log10(abs(np.vdot(w, aj)))
    null_cf = 20 * math.log10(abs(np.vdot(a0, aj)) / ((1 + jj * n) * sm))
    sinr_conv = course.output_sinr(a0 / n, a0, cov)
    print(f"  jammer at 20 deg, JNR 40 dB per element, unit signal and noise per element:")
    print(f"    uniform weights: response at 20 deg {q_db:.2f} dB, SINR {course.db10(sinr_conv):.2f} dB")
    print(f"    MVDR weights:    response at 20 deg {null_db:.2f} dB, SINR {course.db10(sinr):.4f} dB "
          f"(no jammer: 10 log10 N = {10 * math.log10(n):.4f} dB)")
    af20 = float(course.uniform_array_factor(np.pi * math.sin(tj), n))
    check_close("uniform response at 20 deg vs sin(N psi/2)/(N sin(psi/2)) (dB)", q_db, 20 * math.log10(abs(af20)), 1e-9)
    check_close("uniform-weight SINR = 1/(1/N + J AF^2)", sinr_conv, 1 / (1 / n + jj * af20 ** 2), 1e-9)
    check_close("MVDR SINR = a^H R^-1 a by Sherman-Morrison", sinr, sm, 1e-9 * sm)
    check_close("MVDR null depth vs a^H v / ((1 + J N) a^H R^-1 a) (dB)", null_db, null_cf, 1e-6)

    # --- sample-matrix inversion: Reed-Mallett-Brennan -----------------------
    rng = np.random.default_rng(10)
    trials, k = 2000, 2 * n
    chol = np.linalg.cholesky(cov)
    x = (rng.standard_normal((trials, k, n)) + 1j * rng.standard_normal((trials, k, n))) / math.sqrt(2)
    x = x @ chol.T
    rhat = np.einsum("tki,tkj->tij", x, x.conj()) / k
    wh = np.linalg.solve(rhat, np.broadcast_to(a0, (trials, n))[..., None])[..., 0]
    num = np.abs(np.einsum("ti,i->t", wh.conj(), a0)) ** 2
    den = np.real(np.einsum("ti,ij,tj->t", wh.conj(), cov, wh))
    rho = num / den / sinr
    a_b, b_b = k + 2 - n, n - 1
    se = math.sqrt(a_b * b_b / ((a_b + b_b) ** 2 * (a_b + b_b + 1)) / trials)
    print(f"  SMI with K = 2N = {k} snapshots, {trials} trials: mean SINR ratio {rho.mean():.4f} "
          f"= {course.db10(rho.mean()):.2f} dB (RMB {course.smi_mean_sinr_loss(n, k):.4f})")
    check_close("SMI mean SINR ratio vs (K + 2 - N)/(K + 1) (3 s.e.)", rho.mean(),
                course.smi_mean_sinr_loss(n, k), 3 * se)

    exercise_answers()
    lim = course.max_scan_without_grating_lobes(0.6)
    print(f"  1. d = 0.6 lambda: scan limit {math.degrees(lim):.2f} deg")
    check_close("1. arcsin(1/0.6 - 1) = arcsin(2/3)", lim, math.asin(2 / 3), 1e-12)
    r1 = course.monopulse_ratio(math.radians(1.0), n, d)
    print(f"  2. Delta/Sigma at 1 deg: {r1.imag:.4f} i (real part {abs(r1.real):.0f}); "
          f"recovered angle {math.degrees(course.monopulse_angle(r1, n, d)):.6f} deg")
    check_close("2. Im Delta/Sigma = tan(N pi sin(1 deg)/4)", r1.imag,
                math.tan(n * math.pi * math.sin(math.radians(1)) / 4), 1e-12)
    check_close("2. monopulse inversion returns 1 deg", math.degrees(course.monopulse_angle(r1, n, d)), 1.0, 1e-9)
    kmin = next(kk for kk in range(n, 1000) if course.smi_mean_sinr_loss(n, kk) >= 10 ** -0.1)
    print(f"  3. K for a mean SMI loss of at most 1 dB with N = 16: {kmin}")
    check("3. K = 72: the smallest integer above (N - 2 + 10^-0.1)/(1 - 10^-0.1)",
          kmin == math.ceil((n - 2 + 10 ** -0.1) / (1 - 10 ** -0.1)))
    two_way = 2 * float(course.scan_loss_db(math.radians(60), 1.5))
    print(f"  4. cos^1.5 element at 60 deg: two-way scan loss {-two_way:.2f} dB")
    check_close("4. two-way loss = 3 x 10 log10 2", -two_way, 30 * math.log10(2), 1e-12)

def chapter_11():
    from scipy import optimize, stats

    t, sw, sv = 1.0, 1.0, 10.0
    f, h, q, r = course.cv_model(t, sw, sv)
    lam = course.tracking_index(t, sw, sv)

    # --- steady state: Riccati equation vs iteration vs Kalata ----------------
    k_ss, p_pred, p_upd = course.steady_state_kalman(f, h, q, r)
    alpha, beta = (float(v) for v in course.kalata_gains(lam))
    print(f"  T = 1 s, sigma_w = 1 m/s^2, sigma_v = 10 m: tracking index Lambda = {lam:.2f}")
    print(f"  steady-state Kalman gain (Riccati): alpha = {k_ss[0, 0]:.6f}, beta = T K_2 = {t * k_ss[1, 0]:.6f}")
    print(f"  Kalata closed form:                 alpha = {alpha:.6f}, beta = {beta:.6f}")
    check_close("alpha: Riccati vs Kalata", k_ss[0, 0], alpha, 1e-10)
    check_close("beta: Riccati vs Kalata", t * k_ss[1, 0], beta, 1e-10)
    check_close("Kalman pair obeys beta = 2(2 - alpha) - 4 sqrt(1 - alpha)", beta,
                2 * (2 - alpha) - 4 * math.sqrt(1 - alpha), 1e-12)
    bb = float(course.benedict_bordner_beta(alpha))
    print(f"  Benedict-Bordner beta = alpha^2/(2 - alpha) = {bb:.6f} (Kalman: {beta:.6f})")
    a_s = 0.02
    diff_s = 2 * (2 - a_s) - 4 * math.sqrt(1 - a_s) - float(course.benedict_bordner_beta(a_s))
    check_close("at alpha = 0.02 the two relations differ by alpha^4/32 (to 5 %)", diff_s,
                a_s ** 4 / 32, 0.05 * a_s ** 4 / 32)
    p = np.diag([1e6, 1e4])
    for step in range(1, 200):
        _, p, _, _, _ = course.kalman_update(np.zeros(2), p, np.zeros(1), h, r)
        _, p = course.kalman_predict(np.zeros(2), p, f, q)
        if np.max(np.abs(p - p_pred)) < 1e-9 * p_pred[0, 0]:
            break
    print(f"  Riccati recursion from P0 = diag(1e6, 1e4) reaches the DARE solution to 1e-9 in {step} steps;"
          f" filtered position std = {math.sqrt(p_upd[0, 0]):.3f} m = sqrt(alpha) sigma_v")
    check_close("steady filtered position variance = alpha sigma_v^2", p_upd[0, 0], alpha * sv ** 2, 1e-9)
    check("Riccati recursion converges to the DARE solution", step < 199)

    # --- Monte Carlo: error covariance, NEES, and the chi-square gate --------
    rng = np.random.default_rng(11)
    runs, steps = 4000, 100
    xt = np.zeros((runs, 2))
    xe = np.zeros((runs, 2))
    pk = np.diag([1e6, 1e4])
    gate = course.chi2_gate(0.99, 2)
    nis = []
    for k in range(steps):
        xt = xt @ f.T + rng.standard_normal((runs, 1)) * sw * np.array([t * t / 2, t])
        z = xt[:, :1] + sv * rng.standard_normal((runs, 1))
        if k > 0:
            xe, pk = course.kalman_predict(xe, pk, f, q)
        xe, pk, nu, s, _ = course.kalman_update(xe, pk, z, h, r)
        if k >= 50:
            nis.append(nu[:, 0] ** 2 / s[0, 0])
    err = xe - xt
    emp = err.T @ err / runs
    nees = np.mean(np.einsum("ri,ij,rj->r", err, np.linalg.inv(pk), err))
    print(f"  Monte Carlo, {runs} runs x {steps} steps (seeded): error covariance at the last step")
    print(f"    position var {emp[0, 0]:8.3f} m^2   (filter P: {pk[0, 0]:.3f})")
    print(f"    velocity var {emp[1, 1]:8.4f} m^2/s^2 (filter P: {pk[1, 1]:.4f})")
    print(f"    mean NEES {nees:.4f} (chi-square, 2 dof: 2)")
    for i, name in ((0, "position"), (1, "velocity")):
        check_close(f"{name} error variance vs P (3 s.e. = 3 sqrt(2/runs))", emp[i, i], pk[i, i],
                    3 * math.sqrt(2 / runs) * pk[i, i])
    check_close("mean NEES vs 2 (3 s.e. = 3 sqrt(4/runs))", nees, 2.0, 3 * math.sqrt(4 / runs))
    nis = np.concatenate(nis)
    nis2 = nis[: len(nis) // 2] + nis[len(nis) // 2:]   # steps k and k + 25 of one run -> chi-square(2)
    inside = np.mean(nis2 <= gate)
    print(f"  chi-square gate, 2 dof, 99 %: {gate:.4f}; fraction of summed innovation pairs inside "
          f"{inside:.5f} ({len(nis2)} samples)")
    check_close("2-dof 99 % gate = -2 ln 0.01", gate, -2 * math.log(0.01), 1e-9)
    check_close("innovations inside the gate = 0.99 (3 s.e.)", inside, 0.99, 3 * math.sqrt(0.0099 / len(nis2)))

    # --- nearest neighbour: Mahalanobis, not Euclidean ------------------------
    s2 = np.diag([100.0, 4.0])
    meas = np.array([[12.0, 0.0], [0.0, 5.0]])
    pick = course.nearest_neighbour(np.zeros(2), s2, meas, gate)
    print(f"  NN with S = diag(100, 4) m^2: candidates at (12, 0) and (0, 5) m -> picks #{pick} "
          f"(d^2 = {float(course.mahalanobis2(meas[0], s2)):.2f} vs {float(course.mahalanobis2(meas[1], s2)):.2f})")
    check("nearest neighbour picks (12, 0): 144/100 < 25/4, though it is farther in metres", pick == 0)

    # --- manoeuvre lag -------------------------------------------------------
    acc = 5.0
    zz = 0.5 * acc * (np.arange(400) * t) ** 2
    print(f"  target accelerating at {acc} m/s^2, noiseless measurements, steady-state alpha-beta filter:")
    for lam_i in (0.1, 0.01):
        a_i, b_i = (float(v) for v in course.kalata_gains(lam_i))
        xs, vs = course.alpha_beta_filter(zz, t, a_i, b_i)
        lag = zz[-1] - xs[-1]
        resid = zz[-1] - (xs[-2] + t * vs[-2])
        print(f"    Lambda = {lam_i:5.2f}: alpha = {a_i:.4f}, beta = {b_i:.5f}, residual {resid:7.2f} m, "
              f"lag {lag:7.2f} m")
        check_close(f"Lambda = {lam_i}: steady residual vs a T^2/beta", resid, acc * t * t / b_i, 1e-6)
        check_close(f"Lambda = {lam_i}: simulated lag vs a T^2 (1 - alpha)/beta", lag,
                    float(course.alpha_beta_lag(acc, t, a_i, b_i)), 1e-6)

    # --- track initiation ----------------------------------------------------
    p_true = course.m_of_n_probability(0.9, 2, 3)
    p_false = course.m_of_n_probability(1e-3, 2, 3)
    print(f"  2-of-3 confirmation: target (P_d = 0.9) {p_true:.4f}, noise (P_fa = 1e-3 per gate) {p_false:.4e}")
    check_close("2-of-3, p = 0.9: 3 p^2 (1 - p) + p^3", p_true, 3 * 0.81 * 0.1 + 0.729, 1e-12)
    check_close("2-of-3, p = 1e-3: 3 p^2 - 2 p^3", p_false, 3e-6 - 2e-9, 1e-15)

    exercise_answers()
    a1, b1 = (float(v) for v in course.kalata_gains(1.0))
    print(f"  2. Lambda = 1: alpha = {a1:.4f}, beta = {b1:.4f}")
    check_close("2. alpha(1) = 3/4", a1, 0.75, 1e-12)
    check_close("2. beta(1) = 1/2", b1, 0.5, 1e-12)
    need = optimize.brentq(lambda x: float(course.alpha_beta_lag(5.0, 1.0, *course.kalata_gains(x))) - 20.0,
                           1e-3, 10.0)
    an, bn = (float(v) for v in course.kalata_gains(need))
    print(f"  3. lag <= 20 m at 5 m/s^2: Lambda >= {need:.4f} (alpha = {an:.4f}, beta = {bn:.4f}), "
          f"sigma_w >= {need * 10:.3f} m/s^2")
    check_close("3. lag = a T^2 beta/Lambda^2 = 20 m", 5.0 * bn / need ** 2, 20.0, 1e-8)
    p35 = course.m_of_n_probability(0.8, 3, 5)
    print(f"  4. 3-of-5 at P_d = 0.8: {p35:.5f}")
    check_close("4. sum_{k>=3} C(5,k) 0.8^k 0.2^(5-k)", p35,
                sum(math.comb(5, kk) * 0.8 ** kk * 0.2 ** (5 - kk) for kk in range(3, 6)), 1e-12)

def chapter_12():
    # --- FMCW: the chirp-sequence radar --------------------------------------
    fc, bw, tc, ns, nch, tr = 77e9, 4e9, 51.2e-6, 512, 128, 60e-6
    lam = float(course.wavelength(fc))
    dr = float(course.fmcw_range_resolution(bw))
    lam_c = float(course.wavelength(fc + bw / 2))        # sweep-centre wavelength (79 GHz)
    vmax = float(course.fmcw_max_velocity(fc, bw, tr))
    dv = float(course.fmcw_velocity_resolution(fc, bw, tr, nch))
    fs = ns / tc
    print(f"  FMCW 77 GHz (lambda = {lam * 1e3:.3f} mm), B = 4 GHz in {tc * 1e6:.1f} us, {ns} complex samples "
          f"at {fs / 1e6:.0f} MHz, {nch} chirps every {tr * 1e6:.0f} us")
    fb5 = float(course.fmcw_beat_frequency(5.0, bw, tc))
    print(f"    range resolution c/(2B) = {dr * 100:.3f} cm; beat frequency at 5 m = {fb5 / 1e6:.4f} MHz")
    print(f"    max range rate lambda_c/(4 T_r) = +-{vmax:.3f} m/s, resolution lambda_c/(2 N T_r) = {dv:.4f} m/s "
          f"(sweep-centre lambda_c = c/(f_c + B/2) = {lam_c * 1e3:.3f} mm)")
    check_close("range bin from sampling, c fs/(2 k N_s), = c/(2B)", course.C_LIGHT * fs / (2 * (bw / tc) * ns),
                dr, 1e-15)
    check_close("c/(2B) at 4 GHz = 3.75 cm (to 0.01 cm)", dr, 0.0375, 1e-4)
    check_close("lambda = 299792458/77e9 m", lam, 299792458 / 77e9, 1e-15)
    one = course.fmcw_chirp_sequence([5.0], [0.0], fc, bw, tc, ns, 1, tr)[0]
    f_meas = np.angle(np.sum(one[1:] * np.conj(one[:-1]))) / (2 * math.pi) * fs
    check_close("beat frequency at 5 m vs phase slope of the simulated beat signal", fb5, f_meas, 1e-3)
    check_close("chirp-to-chirp phase at v_max: 4 pi v_max T_r/lambda_c = pi", 4 * math.pi * vmax * tr / lam_c,
                math.pi, 1e-12)
    check_close("Doppler bin of the slow-time FFT, 1/(N T_r), = 2 dv/lambda_c", 1 / (nch * tr), 2 * dv / lam_c,
                1e-9)
    print(f"    range-Doppler coupling: range bin 1/T = {1 / tc / 1e3:.2f} kHz; Doppler 2v/lambda "
          + ", ".join(f"{2 * vv / lam / 1e3:.2f} kHz = {2 * vv / lam * tc:.2f} bin" for vv in (2.0, 4.5, vmax))
          + " (v = 2, 4.5 m/s, v_max)")
    one_v = course.fmcw_chirp_sequence([5.0], [vmax], fc, bw, tc, ns, 1, tr)[0]
    f_v = np.angle(np.sum(one_v[1:] * np.conj(one_v[:-1]))) / (2 * math.pi) * fs
    want_v = 2 * vmax / lam + 2 * vmax * bw / course.C_LIGHT
    check_close("beat shift at v_max, simulated = Doppler 2v/lambda + range walk in the chirp 2vB/c (0.1 %)",
                f_v - f_meas, want_v, 1e-3 * want_v)
    truth = ((5.0, 2.0, 1.0), (12.3, -4.5, 0.5))
    beat = course.fmcw_chirp_sequence([t[0] for t in truth], [t[1] for t in truth], fc, bw, tc, ns, nch, tr,
                                      [t[2] for t in truth])
    rdm = np.abs(course.fmcw_range_doppler_map(beat)) ** 2
    found = []
    work = rdm.copy()
    for _ in truth:
        iv, ir = np.unravel_index(np.argmax(work), work.shape)
        found.append((ir * dr, (iv - nch // 2) * dv))
        work[max(iv - 4, 0): iv + 5, max(ir - 4, 0): ir + 5] = 0
    print("    range-Doppler map peaks:  range (m)   range rate (m/s)    truth (mid-frame)")
    for (rr, vv), (r0, v0, a0) in zip(found, truth):
        r_mid = r0 + v0 * nch * tr / 2                    # range at mid-frame
        print(f"                              {rr:7.3f}      {vv:+7.3f}          {r_mid:.3f} m, {v0:+.1f} m/s")
        check(f"target at {r0} m, {v0:+} m/s found within one range and one Doppler bin",
              abs(rr - r_mid) <= dr and abs(vv - v0) <= dv)

    # --- SAR: geometry --------------------------------------------------------
    fc_s, v, prf, br, tau, fs_s = 1.25e9, 100.0, 200.0, 100e6, 2e-6, 120e6
    lam_s = float(course.wavelength(fc_s))
    m_az, n_rg, r_near = 1024, 512, 2900.0
    drg = course.C_LIGHT / (2 * fs_s)
    tg = np.array([[0.0, r_near + 80 * drg, 1.0], [25.0, r_near + 64 * drg, 1.0], [-20.0, r_near + 104 * drg, 1.0]])
    print(f"  SAR, L band (lambda = {lam_s:.4f} m), v = {v:.0f} m/s, PRF = {prf:.0f} Hz, B = 100 MHz, R0 = 3 km")
    print("     D     L = lambda R/D   B_d = 2v/D   D/2     0.886 D/2   migration")
    for dd in (2.0, 4.0):
        ll = course.sar_aperture_length(lam_s, 3000.0, dd)
        mig = float(course.sar_range_migration(lam_s, 3000.0, dd))
        print(f"   {dd:3.0f} m     {ll:7.1f} m       {course.sar_doppler_bandwidth(v, dd):5.1f} Hz   "
              f"{course.sar_azimuth_resolution(dd):.1f} m   {0.886 * dd / 2:.3f} m     {mig:.3f} m")
        check_close(f"D = {dd:.0f}: migration vs L^2/(8R)", mig, ll ** 2 / (8 * 3000.0), 0.002 * mig)
        check_close(f"D = {dd:.0f}: v/B_d = D/2", v / course.sar_doppler_bandwidth(v, dd),
                    course.sar_azimuth_resolution(dd), 1e-12)
        lit = np.any(course.sar_raw_data(tg[:1], fc_s, v, prf, m_az, dd, br, tau, fs_s, r_near, 260) != 0, axis=1)
        l_flat = 2 * 3000.0 * math.tan(math.asin(lam_s / (2 * dd)))       # the simulation's flat beam, exactly
        print(f"           flat beam |sin phi| <= lambda/2D: 2R tan(phi) = {l_flat:.2f} m, "
              f"migration {math.hypot(3000.0, l_flat / 2) - 3000.0:.3f} m")
        check_close(f"D = {dd:.0f}: L vs illuminated pulses x v/PRF in the simulation (1 m)",
                    ll, lit.sum() * v / prf, 1.0)

    # --- SAR: range-Doppler image formation ---------------------------------
    res = {}
    for dd, rcmc in ((2.0, True), (4.0, True), (2.0, False)):
        raw = course.sar_raw_data(tg, fc_s, v, prf, m_az, dd, br, tau, fs_s, r_near, n_rg)
        img = course.sar_range_doppler_image(raw, fc_s, v, prf, br, tau, fs_s, r_near, rcmc, 3000.0)
        res[(dd, rcmc)] = (raw, img)
    raw2, img2 = res[(2.0, True)]
    rep = course.sar_lfm_replica(br, tau, fs_s)
    line = int(np.argmax(np.abs(raw2[:, 80])))
    rc_ref = course.fft_correlate(raw2[line], rep)[len(rep) - 1:]
    rc_mod = course.sar_range_compress(raw2[line], br, tau, fs_s)
    check_close("sar_range_compress of one line = fft_correlate (first 300 lags)",
                float(np.max(np.abs(rc_ref[:300] - rc_mod[:300]))), 0.0, 1e-9)
    print("  image (D = 2 m):  target         peak pixel (x, R)        azimuth IRW   range IRW")
    for x0, r0, _ in tg:
        ia, ir = int(round(x0 * prf / v + m_az / 2)), int(round((r0 - r_near) / drg))
        sub = np.abs(img2[ia - 3: ia + 4, ir - 3: ir + 4])
        pa, pr = np.unravel_index(np.argmax(sub), sub.shape)
        az_w = course.impulse_response_width(img2[:, ir]) * v / prf
        rg_w = course.impulse_response_width(img2[ia, :]) * drg
        print(f"    ({x0:+5.1f}, {r0:7.2f}) m   ({(ia + pa - 3 - m_az / 2) * v / prf:+5.1f}, "
              f"{r_near + (ir + pr - 3) * drg:7.2f}) m     {az_w:.3f} m      {rg_w:.3f} m")
        check(f"target ({x0:+.0f} m, {r0:.0f} m) imaged at its own pixel", pa == 3 and pr == 3)
        check_close(f"  azimuth IRW vs 0.886 D/2 = 0.886 m (2 %)", az_w, 0.886, 0.018)
        check_close(f"  range IRW vs 0.886 c/(2B) = {0.886 * course.C_LIGHT / (2 * br):.3f} m (2 %)", rg_w,
                    0.886 * course.C_LIGHT / (2 * br), 0.027)
    ia, ir = m_az // 2, 80
    _, img4 = res[(4.0, True)]
    az4 = course.impulse_response_width(img4[:, ir]) * v / prf
    print(f"  D = 4 m: azimuth IRW {az4:.3f} m (0.886 D/2 = {0.886 * 2:.3f} m): the larger antenna blurs")
    check_close("D = 4 m azimuth IRW vs 0.886 D/2 (2 %)", az4, 1.772, 0.035)
    _, img_nc = res[(2.0, False)]
    loss = 20 * math.log10(np.abs(img_nc).max() / np.abs(img2).max())
    az_nc = course.impulse_response_width(img_nc[:, int(np.argmax(np.abs(img_nc[ia])))]) * v / prf
    print(f"  without RCMC (D = 2 m, migration {course.sar_range_migration(lam_s, 3000.0, 2.0) / drg:.1f} range samples): peak {loss:.2f} dB, azimuth IRW {az_nc:.3f} m")
    check("skipping RCMC loses more than 3 dB of peak and widens the azimuth response", loss < -3 and az_nc > 1.0)

    exercise_answers()
    fold = (25.0 + vmax) % (2 * vmax) - vmax
    phase = (4 * math.pi * 25.0 * tr / lam_c + math.pi) % (2 * math.pi) - math.pi
    up = 8                                               # zero-padded map: peak to a fraction of a bin
    b25 = course.fmcw_chirp_sequence([5.0], [25.0], fc, bw, tc, ns, nch, tr)
    m25 = np.abs(np.fft.fftshift(np.fft.fft(np.fft.fft(b25, ns * up, axis=1), nch * up, axis=0), axes=0))
    v25 = (np.unravel_index(np.argmax(m25), m25.shape)[0] - nch * up // 2) / up * dv
    print(f"  1. 25 m/s with v_max = {vmax:.3f} m/s appears at {fold:+.3f} m/s; simulated map peak {v25:+.3f} m/s")
    check_close("1. folded rate from the chirp-to-chirp phase 4 pi v T_r/lambda_c (mod 2 pi)", fold,
                phase * lam_c / (4 * math.pi * tr), 1e-9)
    check_close("1. simulated map peak within one bin of the fold", v25, fold, dv)
    lc, dc, rc_ = 0.0566, 10.0, 850e3
    lsat = course.sar_aperture_length(lc, rc_, dc)
    msat = float(course.sar_range_migration(lc, rc_, dc))
    print(f"  2. lambda = 5.66 cm, D = 10 m, R = 850 km: L = {lsat / 1e3:.2f} km, "
          f"resolution {course.sar_azimuth_resolution(dc):.0f} m, migration {msat:.2f} m")
    check_close("2. migration vs L^2/(8R)", msat, lsat ** 2 / (8 * rc_), 1e-3)
    rmax = fs * course.C_LIGHT * tc / (2 * bw)
    print(f"  3. max range with {fs / 1e6:.0f} MHz complex sampling: {rmax:.3f} m")
    check_close("3. beat frequency at R_max = the sampling rate (Hz)", float(course.fmcw_beat_frequency(rmax, bw, tc)),
                fs, 1e-6)


TITLES = [
    'Radar Fundamentals: Echoes, Range and the Radar Equation',
    'Antennas and Propagation',
    'Targets and Radar Cross Section',
    'Noise and Detection',
    'The Matched Filter',
    'Pulse Compression with Linear FM',
    'The Ambiguity Function',
    'Doppler Processing',
    'CFAR Detection and Clutter',
    'Phased Arrays and Beamforming',
    'Tracking',
    'FMCW Radar and Synthetic Aperture Radar',
]


def main() -> int:
    for n, title in enumerate(TITLES, start=1):
        print(f"\n=== Chapter {n} — {title}")
        globals()[f"chapter_{n}"]()
    print("\n=============================================")
    print(f" theory scorecard: {PASSED} / {TOTAL} checks passed")
    print("=============================================")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    sys.exit(main())
