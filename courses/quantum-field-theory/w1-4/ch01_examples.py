def chapter_1():
    from scipy import constants as sc, special

    # --- natural units -------------------------------------------------------
    hbarc = course.HBARC_MEV_FM
    lam_e = float(course.compton_wavelength_fm(course.M_E_MEV))
    print(f"  hbar c = {hbarc:.8g} MeV fm;  electron hbar/(m_e c) = {lam_e:.8g} fm;"
          f"  1 GeV^-2 = {course.GEV_INV2_MB:.8g} mb")
    check_close("hbar c vs CODATA table entry (MeV fm)", hbarc,
                sc.physical_constants["reduced Planck constant times c in MeV fm"][0], 1e-9)
    check_close("reduced Compton wavelength vs CODATA (fm)", lam_e,
                sc.physical_constants["reduced Compton wavelength"][0] * 1e15, 1e-6)
    check_close("(hbar c)^2 in GeV^2 mb vs 0.3893793721", course.GEV_INV2_MB, 0.3893793721, 1e-9)

    # --- boosts and rapidity -------------------------------------------------
    eta1, eta2 = np.arctanh(0.6), np.arctanh(0.8)
    b12 = course.boost_matrix(eta1) @ course.boost_matrix(eta2)
    v = b12[0, 1] / b12[0, 0]                          # velocity of the composed boost
    print(f"  rapidities: atanh(0.6) = {eta1:.8f} = ln 2, atanh(0.8) = {eta2:.8f} = ln 3")
    print(f"  B(0.6) B(0.8) along x: v = {v:.8f} = (0.6 + 0.8)/(1 + 0.48) = 35/37")
    check_close("atanh(0.6) = ln 2", eta1, math.log(2), 1e-14)
    check_close("atanh(0.8) = ln 3", eta2, math.log(3), 1e-14)
    check("B(eta1) B(eta2) = B(eta1 + eta2) to 1e-13",
          np.max(np.abs(b12 - course.boost_matrix(math.log(6)))) < 1e-13)
    check_close("composed velocity = 35/37", v, 35 / 37, 1e-14)
    check_close("velocity_addition(0.6, 0.8) = tanh(ln 6)", course.velocity_addition(0.6, 0.8),
                math.tanh(math.log(6)), 1e-14)

    # --- invariance of the interval under a random Lorentz transformation ----
    rng = np.random.default_rng(1)
    lam = np.eye(4)
    for _ in range(3):
        lam = course.rotation_matrix(rng.uniform(0, 2 * np.pi), rng.normal(size=3)) @ lam
        lam = course.boost_matrix(rng.uniform(-2, 2), rng.normal(size=3)) @ lam
    x = np.array([1.0, 2.0, -0.5, 0.3])                # a spacelike event
    xp = lam @ x
    print(f"  random Lorentz transformation (3 boosts, 3 rotations): x = {x.tolist()}")
    print(f"    x'^0 = {xp[0]:.6f}, but x.x = {course.minkowski_dot(x, x):.8f} -> "
          f"x'.x' = {course.minkowski_dot(xp, xp):.8f}")
    check("Lambda^T g Lambda = g to 1e-12", course.is_lorentz(lam, 1e-12))
    check_close("interval invariant", course.minkowski_dot(xp, xp), course.minkowski_dot(x, x), 1e-11)

    # --- the amplitude of e^{-i t sqrt(p^2 + m^2)} outside the light cone ----
    m, t = 1.0, 1.0
    print("  U(t, r) = <x|exp(-i t sqrt(p^2 + m^2))|0>, m = 1, t = 1 (outside the light cone):")
    print("      r   numeric, eps -> 0   closed form i m^2 t K2(ms)/(2 pi^2 s^2)   e^{-m s}")
    for r in (2.0, 5.0, 10.0):
        u = [course.sqrt_hamiltonian_amplitude_numeric(t, r, m, e) for e in (0.02, 0.01, 0.005)]
        u0 = (u[0] - 6 * u[1] + 8 * u[2]) / 3           # quadratic extrapolation to eps = 0
        exact = complex(course.sqrt_hamiltonian_amplitude(t, r, m))
        s = math.sqrt(r * r - t * t)
        print(f"  {r:5.1f}    {u0.imag:.4e} i          {exact.imag:.4e} i "
              f"                       {math.exp(-m * s):.4e}")
        check(f"r = {r:g}: extrapolated numeric U = closed form to 1e-5 (relative)",
              abs(u0 - exact) < 1e-5 * abs(exact))
    reg = course.sqrt_hamiltonian_amplitude_numeric(t, 2.0, m, 0.3)
    check("regulated U(1 - 0.3i, 2): numeric = closed form at complex time to 1e-12",
          abs(reg - complex(course.sqrt_hamiltonian_amplitude(t - 0.3j, 2.0, m))) < 1e-12)

    exercise_answers()
    r_pi = float(course.compton_wavelength_fm(139.57039))
    print(f"  1. pion Compton wavelength (Yukawa range) = {r_pi:.4f} fm")
    check_close("1. hbar/(m_pi c) = 197.327/139.570 fm", r_pi, 1.41382, 2e-5)
    b, rot, angle = course.boost_rotation_decomposition(
        course.boost_matrix(np.arctanh(0.8), (0, 1, 0)) @ course.boost_matrix(np.arctanh(0.6), (1, 0, 0)))
    g1, g2 = 1.25, 5 / 3
    print(f"  2. Thomas-Wigner rotation of B_y(0.8) B_x(0.6): {math.degrees(angle):.2f} deg")
    check_close("2. cos(theta) = (g1 + g2)/(1 + g1 g2) = 35/37", math.cos(angle),
                (g1 + g2) / (1 + g1 * g2), 1e-12)
    check("2. the leftover rotation is a rotation (R^T R = 1, det 1)",
          np.allclose(rot[1:, 1:].T @ rot[1:, 1:], np.eye(3)) and abs(np.linalg.det(rot) - 1) < 1e-12)
    sigma_ub = 1.0 / 10.0**2 * course.GEV_INV2_MB * 1e3
    print(f"  3. sigma ~ 1/s at sqrt(s) = 10 GeV: {sigma_ub:.4f} microbarn")
    check_close("3. 0.01 GeV^-2 in microbarn", sigma_ub, 3.893794, 1e-5)
    dp = hbarc / 2.0
    print(f"  4. localizing to 1 fm: dp >= hbar c/(2 fm) = {dp:.2f} MeV = {dp / course.M_E_MEV:.0f} m_e c")
    check_close("4. 197.327/2 MeV", dp, 98.663490, 1e-5)
