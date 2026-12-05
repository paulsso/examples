def chapter_10():
    from scipy import constants as sc, integrate, optimize

    def r8(x):
        return float(f"{x:.8g}")

    m_e = sc.physical_constants["electron mass energy equivalent in MeV"][0]   # MeV
    r_e = sc.physical_constants["classical electron radius"][0]
    sig_t = course.thomson_cross_section()
    print(f"  sigma_T = (8 pi/3) r_e^2 = {sig_t:.5f} b")
    check_close("sigma_T [b] from alpha, m_e: (8 pi/3)(alpha hbar/(m_e c))^2",
                r8(sig_t), 8 * np.pi / 3 * (sc.fine_structure * sc.hbar / (sc.m_e * sc.c)) ** 2 / 1e-28, 1e-8)
    check_close("r_e = alpha hbar/(m_e c) [fm]", r_e * 1e15, sc.fine_structure * sc.hbar / (sc.m_e * sc.c) * 1e15, 1e-8)

    # Compton kinematics: solve energy-momentum conservation for omega' by root finding
    w, th = 0.662, np.pi / 2                      # MeV photon (137-Cs line), 90 degrees
    def mass_shell(wp):
        e_out = w + m_e - wp
        px, pz = -wp * np.sin(th), w - wp * np.cos(th)
        return e_out**2 - px**2 - pz**2 - m_e**2
    wp_root = optimize.brentq(mass_shell, 1e-6, w, xtol=1e-15)
    wp_formula = w * course.compton_energy_ratio(w / m_e, th)
    hc = 2 * np.pi * sc.hbar * sc.c / (1e6 * sc.e)  # MeV m
    shift = (hc / wp_root - hc / w) * 1e12
    print(f"  662 keV photon at 90 deg: omega' = {wp_formula * 1e3:.4f} keV (root of p'^2 = m^2: {wp_root * 1e3:.4f})")
    print(f"  lambda' - lambda = {shift:.6f} pm = lambda_c = h/(m_e c) = {course.compton_shift(th) * 1e12:.6f} pm")
    check_close("omega' [keV]: formula vs root of mass-shell condition", r8(wp_formula * 1e3), r8(wp_root * 1e3), 1e-6)
    check_close("Compton shift at 90 deg [pm] vs h/(m_e c)", r8(shift), sc.h / (sc.m_e * sc.c) * 1e12, 1e-6)

    print("  gamma e -> gamma e, <|M|^2>/e^4: 16 spinor/polarization amplitudes vs Klein-Nishina")
    for k, deg in [(1e-3, 60.0), (1.957, 60.0), (50.0, 150.0)]:
        thr = np.radians(deg)
        msq = course.compton_msq_spinors(k, thr)
        p = 1 / (1 + k * (1 - np.cos(thr)))
        want = 2 * (p + 1 / p - np.sin(thr) ** 2)
        print(f"    k = {k:7.3f}  theta = {deg:5.1f}:  spinors {msq:.8f}   2(P + 1/P - sin^2) {want:.8f}")
        check(f"Compton |M|^2 from spinors = Klein-Nishina at k = {k}", abs(msq - want) < 1e-12 * want)

    print("  total Compton cross section sigma/sigma_T:   quadrature   closed form   (3/8k)(ln 2k + 1/2)")
    for k in [0.01, 0.1, 1.957, 10.0, 1000.0]:
        q = 2 * np.pi * integrate.quad(lambda c: course.klein_nishina_dcs(k, np.arccos(c)), -1, 1,
                                       epsabs=0, epsrel=1e-12)[0] / (8 * np.pi / 3)
        cf = course.klein_nishina_total(k) / (8 * np.pi / 3)
        asym = f"{3 / (8 * k) * (np.log(2 * k) + 0.5):.5f}" if k > 1 else "-"
        print(f"    k = {k:8.3f}   {q:.8f}   {cf:.8f}   {asym}")
        check(f"KN total at k = {k}: quadrature = closed form", abs(q - cf) < 1e-9 * cf)
    check_close("high-energy KN, k = 1000: closed form / asymptote",
                r8(course.klein_nishina_total(1000.0) / (np.pi / 1000 * (np.log(2000) + 0.5))), 1.0, 2e-3)

    print("  Mott factor 1/2 sum |u'bar g0 u|^2 / 4E^2 from spinors vs 1 - beta^2 sin^2(theta/2):")
    m_gev = m_e * 1e-3
    for p, deg in [(m_gev, 90.0), (1.0, 90.0), (1.0, 170.0)]:
        thr = np.radians(deg)
        f = course.mott_spin_factor_spinors(p, thr)
        beta2 = p**2 / (p**2 + m_gev**2)
        want = 1 - beta2 * np.sin(thr / 2) ** 2
        print(f"    p = {p:.6f} GeV, theta = {deg:5.1f}:  {f:.8f}  vs  {want:.8f}")
        check(f"Mott factor at p = {p:.4g} GeV, {deg} deg", abs(f - want) < 1e-10)
    ratio = course.mott_dcs(1.0, np.pi / 2, Z=79) / course.rutherford_dcs(1.0, np.pi / 2, Z=79)
    check_close("Mott/Rutherford at 90 deg, 1 GeV", r8(ratio), 0.5, 1e-6)

    print("  Bhabha at sqrt(s) = 10 GeV, cos(theta) = 0.5, <|M|^2>/e^4:")
    p1, p2, p3, p4 = course.qed_cm_kinematics(10.0, m_gev, m_gev, np.arccos(0.5))
    s, t, u = 100.0, -25.0, -75.0
    sp = course.bhabha_msq_spinors(p1, p2, p3, p4)
    wrong = course.bhabha_msq_spinors(p1, p2, p3, p4, relative_sign=+1)
    cf = course.bhabha_msq_massless(s, t, u)
    tch, sch, inter = 2 * (s**2 + u**2) / t**2, 2 * (t**2 + u**2) / s**2, 4 * u**2 / (s * t)
    print(f"    spinors (relative sign -1): {sp:.6f}    with sign +1: {wrong:.6f}")
    print(f"    t-channel {tch:.4f} + s-channel {sch:.4f} + interference {inter:.4f} = {cf:.4f}")
    check_close("Bhabha |M|^2: spinors vs massless closed form", r8(sp), cf, 1e-6)
    check_close("t-channel term = e+e- -> mu+mu- with s <-> t (crossing)",
                course.ee_mumu_msq_massless(t, s, u), tch, 1e-12)
    check("the + sign gives t + s - interference instead", abs(wrong - (tch + sch - inter)) < 1e-6)

    exercise_answers()
    # 1. Compton edge of the 662 keV line
    k = 0.662 / m_e
    t_max = 0.662 * (1 - course.compton_energy_ratio(k, np.pi))
    print(f"  1. Compton edge at 662 keV: T_max = {t_max * 1e3:.1f} keV")
    check_close("ex 1: T_max = E 2k/(1 + 2k) [keV]", r8(t_max * 1e3), 662 * 2 * k / (1 + 2 * k), 1e-4)
    # 2. Thomson limit of the differential cross section
    lim = course.klein_nishina_dcs(1e-7, np.radians(60.0))
    check_close("ex 2: KN dsigma/dOmega -> (1 + cos^2)/2 as k -> 0", r8(lim), 0.625, 1e-6)
    # 3. photon energy at which sigma = sigma_T/2
    k_half = optimize.brentq(lambda x: course.klein_nishina_total(x) / (8 * np.pi / 3) - 0.5, 0.01, 10, xtol=1e-14)
    print(f"  3. sigma = sigma_T/2 at k = {k_half:.4f} (omega = {k_half * m_e * 1e3:.1f} keV)")
    q_half = 2 * np.pi * integrate.quad(lambda c: course.klein_nishina_dcs(k_half, np.arccos(c)), -1, 1,
                                        epsabs=0, epsrel=1e-12)[0] / (8 * np.pi / 3)
    check_close("ex 3: sigma(k_half)/sigma_T by quadrature", r8(q_half), 0.5, 1e-7)
    # 4. Bhabha at 90 degrees
    b90 = course.bhabha_msq_massless(1.0, -0.5, -0.5)
    print(f"  4. Bhabha <|M|^2> at 90 deg = {b90:.4f} e^4")
    check_close("ex 4: Bhabha at 90 deg = 9 e^4", b90, 9.0, 1e-12)
    # 5. Mott backscattering at 1 GeV
    back = course.mott_spin_factor_spinors(1.0, np.pi)
    print(f"  5. Mott factor at 180 deg, 1 GeV: {back:.4e} = 1 - beta^2 = (m/E)^2")
    check_close("ex 5: backscattering factor / (m/E)^2", r8(back / (m_gev**2 / (1 + m_gev**2))), 1.0, 1e-6)
