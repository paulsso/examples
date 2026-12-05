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
    check_close("1 dB noise rise: P_fa = (1e-6)^(10^-0.1)", p_rise, pfa ** (10 ** -0.1), 1e-15)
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
    check_close("Rayleigh threshold = ln 1e6 = 6 ln 10", t_ray, 6 * math.log(10), 1e-12)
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
