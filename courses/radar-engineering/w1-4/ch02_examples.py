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
    check_close("Hamming gain loss = 10 log10 of (sum w)^2/(N sum w^2) in closed form (dB)", 10 * math.log10(eff_h),
                10 * math.log10(0.54**2 / (0.54**2 + 0.46**2 / 2)), 1e-6)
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
    check_close("3. lobe peak elevation = h_t/R_peak", el1, h_t / r_peak, 1e-15)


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
