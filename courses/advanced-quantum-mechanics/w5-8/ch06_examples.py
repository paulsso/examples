def chapter_6():
    from scipy import optimize, special

    def sig(x, n=8):
        return float(f"{x:.{n}g}")

    def square_well(k0, radius=1.0):
        """V = −K₀²/2 inside R (ħ = m = 1), the half value on the node at R."""
        def v(r):
            inside = np.where(r < radius, -0.5 * k0**2, 0.0)
            return np.where(np.abs(r - radius) < 1e-12, -0.25 * k0**2, inside)
        return v

    def yukawa(g, mu=1.0):
        return lambda r: g * np.exp(-mu * r) / np.where(r > 0, r, 1.0)

    # --- the radial solver against the square well's closed forms --------------
    d = course.radial_phase_shifts(square_well(1.0), 1.0, 3, r_max=20.0)
    kp = math.sqrt(2.0)                                   # k' = sqrt(k² + K0²), k = K0 = 1
    log_der = kp * special.spherical_jn(1, kp, True) / special.spherical_jn(1, kp)
    t1 = ((special.spherical_jn(1, 1.0, True) - log_der * special.spherical_jn(1, 1.0))
          / (special.spherical_yn(1, 1.0, True) - log_der * special.spherical_yn(1, 1.0)))
    print(f"square well K0 R = 1, kR = 1, Numerov h = 0.002: delta_0 = {d[0]:.7f}, delta_1 = {d[1]:.7f}")
    check_close("delta_0: tan(kR + delta) = (k/k') tan(k'R)", sig(d[0], 7),
                float(course.square_well_phase_shift(1.0, 1.0)), 1e-6)
    check_close("delta_1: matching j_1 inside to j_1, y_1 outside", sig(d[1], 7), math.atan(t1), 1e-6)

    # --- Yukawa: exact partial waves vs the first Born approximation ------------
    print("Yukawa V = g e^{-r}/r (hbar = m = mu = 1), k = 1, l <= 25:")
    print("     g     theta   dsigma/dOmega exact   Born     |  sigma: int|f|^2   (4pi/k)Im f(0)   Born")
    for g in (-0.1, -1.0):
        deltas = course.radial_phase_shifts(yukawa(g), 1.0, 25, r_max=30.0)
        amp = lambda th: course.partial_wave_amplitude(deltas, 1.0, th)
        s_quad = course.integrated_cross_section(amp)
        s_opt = 4 * math.pi * amp(0.0).imag
        s_born = 16 * math.pi * g**2 / (1.0 * (1.0 + 4.0))
        for th, name in ((0.0, "0"), (math.pi / 2, "90"), (math.pi, "180")):
            exact = abs(amp(th)) ** 2
            born = float(course.yukawa_born_amplitude(2 * math.sin(th / 2), g, 1.0) ** 2)
            tail = (f"  |  {s_quad:.6f}           {s_opt:.6f}         {s_born:.6f}" if name == "0" else "")
            print(f"  {g:5.1f}   {name:>4}      {exact:.6f}          {born:.6f}{tail}")
        check_close(f"g = {g}: optical theorem, int|f|^2 dOmega = (4 pi/k) Im f(0)", sig(s_quad, 8), s_opt,
                    1e-7 * s_opt)
        check_close(f"g = {g}: Born sigma by quadrature = 16 pi m^2 g^2/(mu^2(mu^2 + 4k^2))", sig(
            course.integrated_cross_section(lambda th: course.yukawa_born_amplitude(2 * np.sin(th / 2), g, 1.0)),
            8), s_born, 1e-7 * s_born)
        if g == -0.1:
            check("g = -0.1: Born within 15% of exact at 0, 90, 180 degrees", all(
                abs(abs(amp(t)) ** 2 / course.yukawa_born_amplitude(2 * math.sin(t / 2), g, 1.0) ** 2 - 1) < 0.15
                for t in (0.0, math.pi / 2, math.pi)))
        else:
            check("g = -1: Born off by more than a factor 2 at 180 degrees",
                  abs(amp(math.pi)) ** 2 / course.yukawa_born_amplitude(2.0, g, 1.0) ** 2 > 2)
    q = np.array([0.0, math.sqrt(2.0), 2.0])
    fb_num = course.born_amplitude(yukawa(-0.1), q)
    check("numerical Born integral = -2mg/(mu^2 + q^2) at q = 0, sqrt 2, 2 (1e-9)",
          np.abs(fb_num - course.yukawa_born_amplitude(q, -0.1, 1.0)).max() < 1e-9)

    # --- scattering length: exact, from the phase shift, and Born ----------------
    print("square-well scattering length a/R: closed form, -tan(delta_0)/k at kR = 0.001, Born -K0^2 R^2/3")
    for k0 in (0.1, 1.0, 1.5):
        a_exact = float(course.square_well_scattering_length(k0))
        d0 = course.radial_phase_shifts(square_well(k0), 1e-3, 0, r_max=20.0)[0]
        a_num = -math.tan(d0) / 1e-3
        print(f"  K0 R = {k0:3.1f}:  {a_exact:+.6f}   {a_num:+.6f}   {-k0**2 / 3:+.6f}")
        check_close(f"K0 R = {k0}: a from the radial solver at k = 0.001", sig(a_num, 6), a_exact,
                    2e-5 + 2e-3 * abs(a_exact))

    # --- the hard sphere: 4 pi a^2 at low energy, 2 pi a^2 at high --------------
    print("hard sphere: sigma/(pi a^2) = (4/(ka)^2) sum (2l+1) sin^2 delta_l, l <= ka + 3(ka)^(1/3) + 15")
    print("      ka      sigma/(pi a^2)   (sigma/(2 pi a^2) - 1)(ka)^(2/3)")
    excess = {}
    for ka in (0.01, 0.1, 1.0, 10.0, 100.0, 1000.0):
        l_max = int(ka + 3 * ka ** (1 / 3) + 15)
        s = course.partial_wave_cross_section(course.hard_sphere_phase_shifts(ka, l_max), ka) / math.pi
        excess[ka] = (s / 2 - 1) * ka ** (2 / 3)
        print(f"  {ka:7g}    {s:.6f}         {excess[ka]:.4f}")
        if ka == 0.01:
            check_close("ka = 0.01: sigma -> 4 pi a^2 (1 - (ka)^2/3)", sig(s, 8), 4 * (1 - ka**2 / 3), 1e-7)
        if ka == 1000.0:
            check_close("ka = 1000: sigma -> 2 pi a^2 (within 1%)", sig(s, 6), 2.0, 0.02 * 2)
    check("the excess over 2 pi a^2 falls like (ka)^(-2/3): scaled excess flat to 2% from 100 to 1000",
          abs(excess[1000.0] / excess[100.0] - 1) < 0.02)

    exercise_answers()
    # 1. Rutherford, alpha on gold at 5 MeV
    e2 = course.ALPHA * course.HBARC_MEV_FM                             # MeV fm
    ruth = float(course.rutherford_cross_section(math.pi / 2, 2 * 79 * e2, 5.0))
    m_alpha = 3727.379                                                  # MeV, alpha-particle mass
    k_fm = math.sqrt(2 * m_alpha * 5.0) / course.HBARC_MEV_FM           # 1/fm (nonrelativistic)
    mu_tiny = 1e-6                                                      # 1/fm
    born = float(course.yukawa_born_amplitude(2 * k_fm * math.sin(math.pi / 4), 2 * 79 * e2, mu_tiny,
                                              mass=m_alpha, hbar=course.HBARC_MEV_FM) ** 2)
    print(f"  1. alpha + Au, 5 MeV, 90 deg: e^2 = {e2:.6f} MeV fm, dsigma/dOmega = {ruth:.1f} fm^2/sr"
          f" = {ruth / 100:.3f} b/sr; head-on closest approach {2 * 79 * e2 / 5:.1f} fm")
    check_close("1. Yukawa Born with mu -> 0 reproduces Rutherford (fm^2/sr)", sig(born, 8), ruth, 1e-4)
    check_close("1. 517.6 fm^2/sr", ruth, 517.6, 0.05)
    check_close("1. d = Z1 Z2 e^2/E = 45.5 fm", 2 * 79 * e2 / 5, 45.5, 0.05)
    # 2. Born total cross section of the Yukawa potential (worked above for g = -0.1)
    s2 = 16 * math.pi * 0.01 / 5
    print(f"  2. g = -0.1, mu = k = 1: sigma_Born = {s2:.5f}")
    check_close("2. sigma_Born = 0.10053", s2, 0.10053, 5e-6)
    # 3. the optical theorem at second order
    ratios = []
    for g in (-0.1, -0.01):
        deltas = course.radial_phase_shifts(yukawa(g), 1.0, 20, r_max=30.0)
        im_f0 = course.partial_wave_amplitude(deltas, 1.0, 0.0).imag
        ratios.append(im_f0 / (16 * math.pi * g**2 / 5 / (4 * math.pi)))
    print(f"  3. Im f(0) / (k sigma_Born/4 pi): g = -0.1: {ratios[0]:.4f}, g = -0.01: {ratios[1]:.4f}")
    check_close("3. g = -0.01: Im f(0) = k sigma_Born/(4 pi) to O(g)", sig(ratios[1], 4), 1.0, 0.01)
    check("3. the deviation shrinks ~10x when g does", 6 < (ratios[0] - 1) / (ratios[1] - 1) < 14)
    # 4. hard sphere at ka = 0.1
    d_hs = course.hard_sphere_phase_shifts(0.1, 3)
    s_hs = course.partial_wave_cross_section(d_hs, 0.1) / math.pi
    print(f"  4. ka = 0.1: delta_0 = {d_hs[0]:.6f}, delta_1 = {d_hs[1]:.4e} (-(ka)^3/3 = {-1e-3 / 3:.4e}),"
          f" sigma/(pi a^2) = {s_hs:.5f}")
    check_close("4. delta_0 = -ka", d_hs[0], -0.1, 1e-12)
    check_close("4. delta_1 = -(ka)^3/3 to O((ka)^5)", d_hs[1], -1e-3 / 3, 3e-6)
    x = 0.1
    t1_closed = (math.sin(x) / x**2 - math.cos(x) / x) / (-math.cos(x) / x**2 - math.sin(x) / x)
    check_close("4. sigma/(pi a^2) = [4 sin^2(ka) + 12 sin^2(delta_1)]/(ka)^2, j_1, y_1 closed forms",
                sig(s_hs, 6), (4 * math.sin(x) ** 2 + 12 * math.sin(math.atan(t1_closed)) ** 2) / x**2, 2e-5)
    # 5. a shallow bound state: K0 R = 1.6
    a16 = float(course.square_well_scattering_length(1.6))
    kappa = optimize.brentq(lambda x: math.sqrt(1.6**2 - x**2) / math.tan(math.sqrt(1.6**2 - x**2)) + x,
                            1e-6, 0.5)
    print(f"  5. K0 R = 1.6: a = {a16:.3f} R; bound state kappa R = {kappa:.5f} (R/a = {1 / a16:.5f}),"
          f" E_B = {-kappa**2 / 2:.4e} vs -1/(2a^2) = {-1 / (2 * a16**2):.4e}")
    check_close("5. a(K0 R = 1.6) = 22.395 R", a16, 22.395, 5e-4)
    check_close("5. kappa ~ 1/a to 5%", kappa * a16, 1.0, 0.05)
    # 6. low-energy neutron-proton scattering
    a_s, a_t = -23.7, 5.42                                              # fm
    s_np = math.pi * (3 * a_t**2 + a_s**2) / 100                        # barn
    print(f"  6. n-p: sigma = pi(3 a_t^2 + a_s^2) = {s_np:.1f} b (triplet part {3 * math.pi * a_t**2 / 100:.2f} b)")
    check_close("6. sigma_np = 4 pi (3/4 a_t^2 + 1/4 a_s^2) = 20.4 b", s_np, 20.4, 0.05)
    # 7. Ramsauer–Townsend: an attractive well with a = 0
    root = optimize.brentq(lambda x: math.tan(x) - x, 4.0, 4.6)
    d_rt = course.radial_phase_shifts(square_well(root), 1e-3, 1, r_max=20.0)
    print(f"  7. tan(K0 R) = K0 R at K0 R = {root:.4f}: delta_0(kR = 0.001) = {d_rt[0]:+.2e} (mod pi),"
          f" sigma/(4 pi R^2) = {course.partial_wave_cross_section(d_rt, 1e-3) / (4 * math.pi):.1e}")
    check_close("7. first nonzero root of tan x = x: 4.4934", root, 4.4934, 5e-5)
    check("7. at that depth the s wave is transparent: |a| < 1e-3 R",
          abs(math.tan(d_rt[0]) / 1e-3) < 1e-3)
