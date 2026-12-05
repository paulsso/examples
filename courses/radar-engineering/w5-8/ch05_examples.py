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
    e_long, e_short = 1e3 * 10e-6, 10e3 * 1e-6
    r_long, r_short = course.C_LIGHT * 10e-6 / 2, course.C_LIGHT * 1e-6 / 2
    print(f"  ex 4: energies {e_long * 1e3:.1f} mJ and {e_short * 1e3:.1f} mJ; "
          f"resolutions {r_long:.0f} m and {r_short:.1f} m")
    check("ex 4: equal energies 10 mJ", abs(e_long - 0.01) < 1e-15 and abs(e_short - 0.01) < 1e-15)
    cc("ex 4: c tau/2 for 10 us (m)", r_long, 1498.96229, 1e-4)
