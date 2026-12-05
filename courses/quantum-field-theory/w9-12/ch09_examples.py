def chapter_9():
    from fractions import Fraction
    from scipy import constants as sc, integrate

    def r8(x):
        return float(f"{x:.8g}")

    m_e = sc.physical_constants["electron mass energy equivalent in MeV"][0] * 1e-3
    m_mu = sc.physical_constants["muon mass energy equivalent in MeV"][0] * 1e-3
    dot = lambda a, b: a[0] * b[0] - a[1:] @ b[1:]

    print("  e-(p1) e+(p2) -> mu-(p3) mu+(p4), spin-averaged |M|^2 / e^4 (Dirac representation)")
    print("    sqrt(s)  cos(th)   16 spinor amplitudes   numerical traces   dot-product formula")
    for sqrt_s, ct in [(0.22, -0.7), (0.5, 0.3), (20.0, 0.6)]:
        p1, p2, p3, p4 = course.qed_cm_kinematics(sqrt_s, m_e, m_mu, np.arccos(ct))
        a = course.ee_mumu_msq_spinors(p1, p2, p3, p4, m_e, m_mu)
        b = course.ee_mumu_msq_traces(p1, p2, p3, p4, m_e, m_mu)
        s = sqrt_s**2
        c = 8 / s**2 * (dot(p1, p3) * dot(p2, p4) + dot(p1, p4) * dot(p2, p3)
                        + m_e**2 * dot(p3, p4) + m_mu**2 * dot(p1, p2) + 2 * m_e**2 * m_mu**2)
        print(f"    {sqrt_s:6.2f}  {ct:6.2f}   {a:20.8f}   {b:16.8f}   {c:19.8f}")
        check(f"spinors = traces = formula at sqrt(s) = {sqrt_s} GeV",
              abs(a - c) < 1e-12 * c and abs(b - c) < 1e-12 * c)
    p1, p2, p3, p4 = course.qed_cm_kinematics(20.0, m_e, m_mu, np.arccos(0.6))
    s, t, u = 400.0, dot(p1 - p3, p1 - p3), dot(p1 - p4, p1 - p4)
    msq0 = course.ee_mumu_msq_massless(s, t, u)
    print(f"  massless 2(t^2 + u^2)/s^2 at 20 GeV, cos 0.6: {msq0:.6f}   (1 + cos^2 = 1.36)")
    check_close("massless |M|^2/e^4 vs 1 + cos^2(theta) (masses ~ m_mu^2/s)", r8(msq0), 1.36, 1e-3)

    # total cross section: integrate dsigma/dOmega numerically, convert with hbar c from SI
    gev2_nb = (sc.hbar * sc.c / (1e9 * sc.e)) ** 2 * 1e28 * 1e9
    print(f"  1 GeV^-2 = (hbar c)^2 = {course.GEV2_TO_NB * 1e-6:.6f} mb")
    check_close("GeV^-2 in mb from SI hbar c", r8(course.GEV2_TO_NB * 1e-6), gev2_nb * 1e-6, 1e-6)
    num = 2 * np.pi * integrate.quad(lambda x: course.ee_mumu_dcs(1.0, x), -1, 1)[0] * gev2_nb
    closed = course.ee_mumu_sigma(1.0) * course.GEV2_TO_NB
    print(f"  sigma * s = {closed:.4f} nb GeV^2 (4 pi alpha^2/3);  quad of 1 + cos^2: {num:.4f}")
    check_close("sigma * s [nb GeV^2], closed form vs angular integral", r8(closed), r8(num), 1e-6)
    s20 = course.ee_mumu_sigma(20.0) * course.GEV2_TO_NB
    print(f"  sigma(sqrt s = 20 GeV) = {s20:.4f} nb")
    check_close("sigma(20 GeV) [nb] = (sigma s)/400", r8(s20), r8(num / 400), 1e-6)
    thr = 0.25
    num_t = 2 * np.pi * integrate.quad(lambda x: course.ee_mumu_dcs(thr, x, m_mu), -1, 1)[0]
    ratio = course.ee_mumu_sigma(thr, m_mu) / course.ee_mumu_sigma(thr)
    print(f"  near threshold, sqrt(s) = {thr} GeV: sigma/sigma(m = 0) = {ratio:.6f}")
    check_close("massive sigma: beta(3 - beta^2)/2 vs angular integral",
                r8(course.ee_mumu_sigma(thr, m_mu)), r8(num_t), 1e-9 * num_t)

    print("  R = N_c sum Q_q^2:")
    for fl, want in [("uds", Fraction(2)), ("udsc", Fraction(10, 3)), ("udscb", Fraction(11, 3))]:
        r = course.r_ratio(fl)
        print(f"    {fl:6s} R = {str(r):5s} = {float(r):.4f}   without colour: {str(course.r_ratio(fl, 1))}")
        check(f"R({fl}) = {want}", r == want and course.r_ratio(fl, 1) * 3 == want)

    exercise_answers()
    # 1. sigma(mu mu) at the Upsilon(4S), sqrt(s) = 10.58 GeV
    s_b = course.ee_mumu_sigma(10.58) * course.GEV2_TO_NB
    print(f"  1. sigma(10.58 GeV) = {s_b:.3f} nb")
    check_close("ex 1: sigma(10.58 GeV) [nb]", r8(s_b), 86.8545 / 10.58**2, 1e-4)
    # 3. R between charm and bottom with (1 + alpha_s/pi), alpha_s = 0.2
    r_qcd = float(course.r_ratio("udsc")) * (1 + 0.2 / np.pi)
    print(f"  3. R(udsc) (1 + alpha_s/pi) at alpha_s = 0.2: {r_qcd:.3f}")
    check_close("ex 3: R with QCD correction", r8(r_qcd), 10 / 3 + 2 / (3 * np.pi), 1e-6)
    # 4. sigma/sigma(m = 0) at sqrt(s) = 1.1 * 2 m_mu
    beta = np.sqrt(1 - 1 / 1.1**2)
    rat = course.ee_mumu_sigma(2.2 * m_mu, m_mu) / course.ee_mumu_sigma(2.2 * m_mu)
    print(f"  4. beta = {beta:.4f}, sigma/sigma(m = 0) = {rat:.4f}")
    check_close("ex 4: threshold suppression", r8(rat), r8(beta * (3 - beta**2) / 2), 1e-7)
    # 5. forward-backward asymmetry vanishes at tree level in pure QED
    f = integrate.quad(lambda x: course.ee_mumu_dcs(20.0, x), 0, 1)[0]
    b = integrate.quad(lambda x: course.ee_mumu_dcs(20.0, x), -1, 0)[0]
    print(f"  5. |A_FB| < 1e-12: {abs(f - b) < 1e-12 * (f + b)}")
    check("ex 5: A_FB = 0 in tree-level QED", abs(f - b) < 1e-12 * (f + b))
