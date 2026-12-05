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
          f" Albersheim within {worst:.2f} dB of Marcum in every row")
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
