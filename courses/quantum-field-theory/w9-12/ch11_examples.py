def chapter_11():
    from scipy import constants as sc, integrate, special

    def r8(x):
        return float(f"{x:.8g}")

    alpha = sc.fine_structure
    m = course.LEPTON_MASSES_GEV
    me = m["e"]

    # regulators: hard cutoff vs dimensional regularization, same logarithm
    print("  Euclidean bubble int d^4k/(2pi)^4 (k^2 + m^2)^-2 with |k| < Lambda:")
    for lam in [10.0, 1000.0]:
        num = integrate.quad(lambda k: 2 * np.pi**2 * k**3 / (2 * np.pi) ** 4 / (k**2 + 1) ** 2, 0, lam,
                             epsabs=0, epsrel=1e-12, limit=200)[0]
        cf = course.euclidean_bubble_cutoff(lam, 1.0)
        print(f"    Lambda/m = {lam:6.0f}: closed form {cf:.8f}, radial quadrature {num:.8f}")
        check(f"cutoff bubble at Lambda/m = {lam:g}", abs(cf - num) < 1e-10)
    h = 1e-3
    slope_cut = (course.euclidean_bubble_cutoff(1e3 * np.exp(h / 2), 1.0)
                 - course.euclidean_bubble_cutoff(1e3 * np.exp(-h / 2), 1.0)) / (2 * h)   # ln Lambda^2 changes by 2h
    eps = 1e-6
    slope_dim = (eps / 2) * special.gamma(eps / 2) / (16 * np.pi**2)               # d/d ln mu^2 of Gamma(eps/2)(4 pi mu^2/m^2)^(eps/2)/16pi^2
    print(f"  coefficient of ln Lambda^2: {slope_cut:.6f}; of ln mu^2 in dim. reg.: {slope_dim:.6f}; 1/16pi^2 = {1 / (16 * np.pi**2):.6f}")
    check_close("cutoff log coefficient = 1/16pi^2", r8(slope_cut), 1 / (16 * np.pi**2), 1e-7)
    check_close("dim-reg log coefficient = 1/16pi^2", r8(slope_dim), 1 / (16 * np.pi**2), 1e-8)

    print("  electron-loop vacuum polarization Pi(-Q^2):")
    print("      Q [GeV]     closed form     quadrature     leading log   LL - 5/3 (alpha/3pi)")
    for q in [1e-4, 1e-3, 1.0, course.M_Z_GEV]:
        cf = course.vacuum_polarization(q, me)
        quad = 2 * alpha / np.pi * integrate.quad(lambda x: x * (1 - x) * np.log1p(x * (1 - x) * (q / me) ** 2),
                                                  0, 1, epsabs=0, epsrel=1e-13)[0]
        ll = course.vacuum_polarization_leading_log(q, me)
        print(f"    {q:9.4g}   {cf:.7e}   {quad:.7e}   {ll:+.6e}   {ll - 5 * alpha / (9 * np.pi):+.6e}")
        check(f"Pi at Q = {q:g} GeV: closed form = quadrature", abs(cf - quad) < 1e-12 * quad)

    print("  1/alpha(Q = M_Z) from lepton loops:")
    e_ll = 1 / course.alpha_running(course.M_Z_GEV, [(me, -1, 1)])
    e_1l = 1 / course.alpha_running(course.M_Z_GEV, [(me, -1, 1)], leading_log=False)
    l_ll = 1 / course.alpha_running(course.M_Z_GEV)
    l_1l = 1 / course.alpha_running(course.M_Z_GEV, leading_log=False)
    print(f"    electron only: leading log {e_ll:.3f}, full one loop {e_1l:.3f}")
    print(f"    e + mu + tau:  leading log {l_ll:.3f}, full one loop {l_1l:.3f}")
    logs = sum(np.log(course.M_Z_GEV**2 / mf**2) for mf in m.values())
    check_close("1/alpha, leptons, leading log = 1/alpha - sum ln(M_Z^2/m^2)/3pi", r8(l_ll), 1 / alpha - logs / (3 * np.pi), 1e-5)
    check_close("1/alpha, leptons, one loop = LL + 3 x 5/(9 pi)", r8(l_1l), 1 / alpha - (logs - 5) / (3 * np.pi), 2e-3)
    check_close("1/alpha, electron only, one loop", r8(e_1l), 1 / alpha - (np.log(course.M_Z_GEV**2 / me**2) - 5 / 3) / (3 * np.pi), 1e-3)
    d_lep = 1 - alpha * l_1l
    d_had = 1 - alpha * 128.9 - d_lep
    print(f"    Delta alpha_lep = {d_lep:.5f}; measured 1/alpha(M_Z) = 128.9 needs Delta alpha_had = {d_had:.4f}")
    check("hadronic Delta alpha inferred in [0.027, 0.029] (dispersion analyses of R(s))", 0.027 < d_had < 0.029)

    print("  electron g - 2:  a_e through (alpha/pi)^n   minus measured (CODATA 2022)")
    a_meas = sc.physical_constants["electron mag. mom. anomaly"][0]
    for n in range(1, 5):
        a = course.electron_anomaly_qed(n)
        print(f"    n = {n}:   {a:.13f}   {a - a_meas:+.3e}")
    check_close("Schwinger a = alpha/2pi", course.electron_anomaly_qed(1), alpha / (2 * np.pi), 1e-15)
    check_close("C2 closed form vs the literature value -0.328478965579", course.electron_anomaly_c2(), -0.328478965579, 1e-12)
    vp = course.electron_anomaly_heavy_vp(m["mu"]) + course.electron_anomaly_heavy_vp(m["tau"])
    resid = a_meas - course.electron_anomaly_qed(4) - vp
    print(f"  mu and tau vacuum polarization: {vp:.3e}; remainder {resid:.2e} = {resid / a_meas * 1e9:.1f} ppb")
    check_close("(1/45)(m_e/m_mu)^2 vs the full two-loop coefficient 5.19738676e-7",
                r8(course.electron_anomaly_heavy_vp(m["mu"]) / (alpha / np.pi) ** 2), 5.19738676e-7, 1e-10)
    check("four QED orders agree with a_e to better than 5e-12", abs(course.electron_anomaly_qed(4) - a_meas) < 5e-12)

    exercise_answers()
    # 1. alpha at Q = 10 GeV from lepton loops (full one loop)
    a10 = 1 / course.alpha_running(10.0, leading_log=False)
    print(f"  1. 1/alpha(Q = 10 GeV), leptons, one loop: {a10:.3f}")
    pis = [2 * alpha / np.pi * integrate.quad(lambda x: x * (1 - x) * np.log1p(x * (1 - x) * 100 / mf**2),
                                              0, 1, epsabs=0, epsrel=1e-13)[0] for mf in m.values()]
    check_close("ex 1: 1/alpha(10 GeV) vs quadrature of the three loops", r8(a10), (1 - sum(pis)) / alpha, 1e-5)
    # 2. Uehling limit Q << m
    ratio = course.vacuum_polarization(1e-5, me) / (alpha * (1e-5 / me) ** 2 / (15 * np.pi))
    print(f"  2. Pi / (alpha Q^2/(15 pi m^2)) at Q = 0.02 m_e: {ratio:.5f}")
    check_close("ex 2: Uehling limit", r8(ratio), 1 - 3 / 28 * (1e-5 / me) ** 2, 1e-6)
    # 3. quark loops in leading log with assumed masses
    for label, masses in [("0.3, 0.3, 0.5, 1.5, 4.5", (0.3, 0.3, 0.5, 1.5, 4.5)),
                          ("0.0022, 0.0047, 0.095, 1.27, 4.18", (0.0022, 0.0047, 0.095, 1.27, 4.18))]:
        quarks = list(zip(masses, (2 / 3, -1 / 3, -1 / 3, 2 / 3, -1 / 3), (3,) * 5))
        da = 1 - alpha / course.alpha_running(course.M_Z_GEV, quarks)
        want = alpha / (3 * np.pi) * sum(3 * qf**2 * np.log(course.M_Z_GEV**2 / mf**2) for mf, qf, _ in quarks)
        print(f"  3. quark masses ({label}) GeV: Delta alpha_had = {da:.4f}")
        check_close(f"ex 3: leading-log quark loops, masses {label}", r8(da), want, 1e-7)
    # 4. ISR radiator at the B factory
    beta = course.isr_radiator(10.58)
    print(f"  4. radiator beta at sqrt(s) = 10.58 GeV: {beta:.4f}")
    check_close("ex 4: (2 alpha/pi)(ln(s/m_e^2) - 1)", r8(beta), 2 * alpha / np.pi * (2 * np.log(10.58 / me) - 1), 1e-7)
    frac = beta * np.log(10.0)
    print(f"  4. fraction with 1% < omega/E < 10%: beta ln 10 = {frac:.3f}")
    check_close("ex 4: beta ln 10", r8(frac), 2 * alpha / np.pi * (2 * np.log(10.58 / me) - 1) * np.log(10), 1e-6)
