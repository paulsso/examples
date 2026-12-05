def chapter_6():
    # --- unit conversion used for every cross section below
    print(f"1 GeV^-2 = {course.GEV2_TO_MB:.4f} mb  (hbar c = {course.HBARC_MEV_FM:.3f} MeV fm)")
    check_close("1 GeV^-2 = (hbar c)^2 = 0.3894 mb", course.GEV2_TO_MB, 0.389379, 2e-6)

    # --- two-body phase space: closed form vs Monte Carlo in two frames
    sqrt_s, m1, m2 = 10.0, 1.0, 3.0
    p_star = float(course.cm_momentum(sqrt_s, m1, m2))
    # independent |p*|: solve E1 + E2 = sqrt(s) for |p| by bisection
    lo, hi = 0.0, sqrt_s
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if math.hypot(m1, mid) + math.hypot(m2, mid) < sqrt_s:
            lo = mid
        else:
            hi = mid
    exact = float(course.two_body_phase_space(sqrt_s, m1, m2))
    print(f"two-body phase space, sqrt(s) = {sqrt_s} GeV, m1 = {m1}, m2 = {m2}:")
    print(f"  |p*| = {p_star:.6f} GeV, int dPi_2 = |p*|/(4 pi sqrt s) = {exact:.6f}")
    check_close("|p*| from the Kallen function vs bisection on E1 + E2 = sqrt(s)", p_star, lo, 1e-12)
    for eta in (0.0, 1.0):
        mc, err = course.two_body_phase_space_mc(sqrt_s, m1, m2, rapidity=eta, n=2_000_000, eps=0.01, seed=5)
        print(f"  Monte Carlo, pair rapidity {eta}: {mc:.5f} +- {err:.5f}  ({(mc - exact) / err:+.1f} sigma)")
        check(f"Monte Carlo at rapidity {eta} within 3 sigma of |p*|/(4 pi sqrt s)", abs(mc - exact) < 3 * err)

    # --- Mandelstam variables for a generic boosted 2 -> 2 configuration
    ma, mb, mc_, md = 0.5, 1.5, 1.0, 2.0
    rs = 7.0
    pa = float(course.cm_momentum(rs, ma, mb))
    pc = float(course.cm_momentum(rs, mc_, md))
    theta = 0.8
    p1 = np.array([math.hypot(ma, pa), 0, 0, pa])
    p2 = np.array([math.hypot(mb, pa), 0, 0, -pa])
    p3 = np.array([math.hypot(mc_, pc), pc * math.sin(theta), 0, pc * math.cos(theta)])
    p4 = np.array([math.hypot(md, pc), -pc * math.sin(theta), 0, -pc * math.cos(theta)])
    boost = np.eye(4)
    ch, sh = math.cosh(0.6), math.sinh(0.6)   # boost along y, rapidity 0.6
    boost[0, 0] = boost[2, 2] = ch
    boost[0, 2] = boost[2, 0] = sh
    s, t, u = course.mandelstam_invariants(*(boost @ p for p in (p1, p2, p3, p4)))
    print(f"Mandelstam (boosted frame): s = {s:.6f}, t = {t:.6f}, u = {u:.6f}, s + t + u = {s + t + u:.6f} GeV^2")
    check_close("s = (sqrt s)^2 after a boost", s, rs**2, 1e-12)
    check_close("s + t + u = sum of m^2 = 7.5", s + t + u, ma**2 + mb**2 + mc_**2 + md**2, 1e-12)

    # --- phi^4 tree level 2 -> 2: M = -lambda
    lam, rs = 1.0, 10.0
    dsdo = float(course.dsigma_domega_cm(lam**2, rs, 0.5, 0.5))
    print(f"phi^4, lambda = {lam}, sqrt(s) = {rs} GeV: dsigma/dOmega = {dsdo:.5e} GeV^-2 (lambda^2/(64 pi^2 s) = {lam**2 / (64 * math.pi**2 * rs**2):.5e})")
    check_close("dsigma/dOmega = lambda^2/(64 pi^2 s) (m = 0.5 GeV)", dsdo, lam**2 / (64 * math.pi**2 * rs**2), 1e-15)
    for m in (0.0, 0.5):
        sig = course.cross_section_2to2(lambda c: lam**2, rs, m, m, identical_final=True)
        print(f"  m = {m}: sigma (flux x numeric angular integral x 1/2) = {sig:.5e} GeV^-2 = {sig * course.GEV2_TO_MB * 1e6:.2f} nb")
        check_close(f"m = {m}: sigma = lambda^2/(32 pi s) = 9.947e-5 GeV^-2", sig, lam**2 / (32 * math.pi * rs**2), 1e-14)
    wrong = course.cross_section_2to2(lambda c: lam**2, rs, 0.0, 0.0, identical_final=False)
    print(f"  without the identical-particle 1/2: {wrong * course.GEV2_TO_MB * 1e6:.2f} nb (twice too large)")
    check_close("sigma without the 1/2 = lambda^2/(16 pi s)", wrong, lam**2 / (16 * math.pi * rs**2), 1e-14)

    exercise_answers()
    # 2. massless two-body phase space = 1/(8 pi)
    check_close("ex 2: massless int dPi_2 = 1/(8 pi) = 0.0398", float(course.two_body_phase_space(5.0, 0.0, 0.0)),
                1 / (8 * math.pi), 1e-15)
    # 3. phi -> chi chi with |M|^2 = mu^2, M = 1 GeV, mu = 0.1 GeV, massless chi
    width = float(course.two_body_decay_width(0.1**2, 1.0, 0.0, 0.0, identical=True))
    tau = course.HBAR / (1e9 * course.EV) / width
    print(f"  Gamma = {width:.4e} GeV, tau = {tau:.3e} s")
    check_close("ex 3: Gamma = mu^2/(32 pi M) = 9.947e-5 GeV", width, 0.01 / (32 * math.pi), 1e-18)
    check_close("ex 3: tau = hbar/Gamma = 6.62e-21 s", tau, 6.6170e-21, 0.0005e-21)
    # 4. sqrt(s) where the lambda = 1 cross section is 1 nb
    s_1nb = 1.0 / (32 * math.pi * 1e-6 / course.GEV2_TO_MB)
    sig = course.cross_section_2to2(lambda c: 1.0, math.sqrt(s_1nb), 0.0, 0.0, identical_final=True)
    print(f"  sigma = 1 nb at sqrt(s) = {math.sqrt(s_1nb):.1f} GeV")
    check_close("ex 4: sigma(sqrt s = 62.2 GeV) = 1 nb", sig * course.GEV2_TO_MB * 1e6, 1.0, 1e-9)
    check_close("ex 4: sqrt(s) = 62.2 GeV", math.sqrt(s_1nb), 62.2, 0.05)

