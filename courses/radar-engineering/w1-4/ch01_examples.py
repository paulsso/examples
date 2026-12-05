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
    check_close("apparent RCS = 40 log10(R_app/R) dBsm", 10 * math.log10(sig_app),
                40 * math.log10(found[2][0][0] / 160e3), 1e-9)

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
