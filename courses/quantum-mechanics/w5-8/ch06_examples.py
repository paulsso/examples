def chapter_6():
    from scipy import optimize

    # --- (a) potential step, E = 2V₀ (ħ = m = 1, V₀ = 1)
    r, t = course.step_amplitudes(2.0, 1.0)
    big_r, big_t = course.step_coefficients(2.0, 1.0)
    k1, k2 = 2.0, math.sqrt(2.0)
    print(f"  step, E = 2V0: r = {r.real:.6f}, t = {t.real:.6f}, |t|² = {abs(t)**2:.6f}")
    print(f"     R = {big_r:.6f}, T = (k2/k1)|t|² = {big_t:.6f}, R + T = {big_r + big_t:.12f}")
    check_close("T = 4k1k2/(k1 + k2)²", float(big_t), 4 * k1 * k2 / (k1 + k2) ** 2, 1e-14)
    check_close("R + T = 1", float(big_r + big_t), 1.0, 1e-14)
    check("|t|² > 1: dropping the flux factor breaks probability", abs(t) ** 2 > 1.3)

    # --- (b) rectangular barrier, V₀ = 1, a = 1: closed form vs transfer matrices
    print("  barrier V0 = 1, a = 1:     E      closed form    transfer matrix")
    worst, worst_sum = 0.0, 0.0
    for e in (0.2, 0.5, 0.9, 1.5, 2.0, 5.0):
        rr, tt = course.transfer_matrix_scattering(e, [0.0, 1.0], [0.0, 1.0, 0.0])
        tc = float(course.barrier_transmission(e, 1.0, 1.0))
        print(f"                         {e:5.2f}    {tc:.8f}     {tt:.8f}")
        worst, worst_sum = max(worst, abs(tt - tc)), max(worst_sum, abs(rr + tt - 1))
    check("transfer matrix = closed form to 1e-12 at all six energies", worst < 1e-12)
    check("R + T = 1 to 1e-12 at all six energies", worst_sum < 1e-12)
    print("  resonances k2·a = nπ for a = 2:   E_n = V0 + n²π²/(2a²)    T")
    for n in (1, 2, 3):
        e_n = 1.0 + (n * np.pi / 2.0) ** 2 / 2
        tt = course.transfer_matrix_scattering(e_n, [0.0, 2.0], [0.0, 1.0, 0.0])[1]
        print(f"                                    {e_n:9.6f}             {tt:.10f}")
        check_close(f"T = 1 at resonance n = {n}", tt, 1.0, 1e-12)
    rng = np.random.default_rng(1)
    edges = np.cumsum(rng.uniform(0.2, 1.0, 12))
    pots = np.r_[0.0, rng.uniform(-1.0, 2.0, 11), 0.3]
    rr, tt = course.transfer_matrix_scattering(0.8, edges, pots)
    print(f"  random 11-layer stack (seed 1), E = 0.8: R = {rr:.6f}, T = {tt:.6f}")
    check("random stack: R + T = 1 to 1e-12", abs(rr + tt - 1) < 1e-12)

    # --- (c) WKB vs exact for the rectangular barrier at E = V₀/2 (κ = 1)
    print("  WKB at E = V0/2:   a     exact T       exp(−2κa)     exact/WKB")
    for a in (0.5, 1.0, 2.0, 5.0):
        exact = float(course.barrier_transmission(0.5, 1.0, a))
        x = np.linspace(-1.0, a + 1.0, 200001)
        wkb = course.wkb_transmission(0.5, x, np.where((x > 0) & (x < a), 1.0, 0.0))
        print(f"                  {a:4.1f}   {exact:.6e}   {math.exp(-2 * a):.6e}   {exact / math.exp(-2 * a):.4f}")
        check_close(f"exact T = 1/cosh²(κa) at a = {a}", exact, 1 / math.cosh(a) ** 2, 1e-14)
        check_close(f"wkb_transmission on a grid = exp(−2κa) at a = {a}", wkb / math.exp(-2 * a), 1.0, 1e-4)
    check_close("thick-barrier limit: exact/WKB → 16E(V0 − E)/V0² = 4",
                float(course.barrier_transmission(0.5, 1.0, 5.0)) / math.exp(-10.0), 4.0, 1e-3)

    # smooth barrier V₀ sech²(αx): WKB exponent and exact T are both closed forms
    v0, al, e = 1.0, 0.5, 0.5
    k = math.sqrt(2 * e)
    s = math.sqrt(2 * v0 / al**2 - 0.25)
    t_exact = math.sinh(np.pi * k / al) ** 2 / (math.sinh(np.pi * k / al) ** 2 + math.cosh(np.pi * s) ** 2)
    t_wkb_closed = math.exp(-2 * np.pi * (math.sqrt(2 * v0) - k) / al)
    xs = np.linspace(-30.0, 30.0, 600001)
    t_wkb = course.wkb_transmission(e, xs, v0 / np.cosh(al * xs) ** 2)
    xe = np.linspace(-30.0, 30.0, 6001)
    xm = (xe[:-1] + xe[1:]) / 2
    t_stair = course.transfer_matrix_scattering(e, xe, np.r_[0.0, v0 / np.cosh(al * xm) ** 2, 0.0])[1]
    print(f"  V0 sech²(x/2), E = 0.5: exact T = {t_exact:.6e}, 6000-step staircase {t_stair:.6e}, "
          f"WKB {t_wkb:.6e} (exact/WKB {t_exact / t_wkb:.4f})")
    check_close("staircase transfer matrix / exact sech² formula", t_stair / t_exact, 1.0, 1e-5)
    check_close("wkb_transmission / closed-form WKB exponent", t_wkb / t_wkb_closed, 1.0, 1e-6)

    # --- (d) resonant tunneling through two barriers (V₀ = 1, widths 2, gap 3)
    def t_double(en):
        return course.transfer_matrix_scattering(en, [0.0, 2.0, 5.0, 7.0], [0.0, 1.0, 0.0, 1.0, 0.0])[1]
    scan = np.linspace(0.05, 0.6, 1101)
    i = int(np.argmax([t_double(en) for en in scan]))
    res = optimize.minimize_scalar(lambda en: -t_double(en), bracket=(scan[i - 1], scan[i], scan[i + 1]), tol=1e-10)
    t_single = float(course.barrier_transmission(res.x, 1.0, 2.0))
    print(f"  double barrier: first resonance E = {res.x:.6f}, T = {-res.fun:.8f}; "
          f"one barrier alone T = {t_single:.6f}")
    check_close("symmetric double barrier: T = 1 at resonance", -res.fun, 1.0, 1e-8)
    check("two barriers transmit more than one, at resonance", -res.fun > 20 * t_single)

    # --- (e) SI: an electron at 1 eV on a 2 eV, 0.5 nm barrier; the STM gap
    me, hb, ev = course.M_E, course.HBAR, course.EV
    rr, tt = course.transfer_matrix_scattering(1 * ev, [0.0, 0.5e-9], [0.0, 2 * ev, 0.0], mass=me, hbar=hb)
    kappa = math.sqrt(2 * me * ev) / hb
    print(f"  electron, E = 1 eV, V0 = 2 eV, a = 0.5 nm: κ = {kappa * 1e-9:.4f} /nm, T = {tt:.6f}")
    check_close("T = 1/cosh²(κa) in SI", tt, 1 / math.cosh(kappa * 0.5e-9) ** 2, 1e-12)
    ry_a0sq = course.HARTREE_EV / 2 * (course.A0 * 1e10) ** 2       # ħ²/(2m_e) in eV Å²
    kappa_stm = math.sqrt(2 * me * 4.5 * ev) / hb
    print(f"  STM gap, work function 4.5 eV: κ = {kappa_stm * 1e-9:.4f} /nm, "
          f"current falls by e^(2κ·1 Å) = {math.exp(2 * kappa_stm * 1e-10):.3f} per ångström")
    check_close("κ = √(φ/(Ry·a0²)) in 1/Å", kappa_stm * 1e-10, math.sqrt(4.5 / ry_a0sq), 1e-9)

    exercise_answers()
    r_drop, t_drop = course.step_coefficients(1.0, -3.0)
    print(f"  1. drop V0 = −3E: R = {r_drop:.6f}, T = {t_drop:.6f}")
    check_close("1. R = ((1 − 2)/(1 + 2))² = 1/9", float(r_drop), 1 / 9, 1e-14)
    t_top = float(course.barrier_transmission(1.0, 1.0, 1.0))
    t_near = course.transfer_matrix_scattering(1.0 + 1e-7, [0.0, 1.0], [0.0, 1.0, 0.0])[1]
    print(f"  2. E = V0 = 1, a = 1: T = {t_top:.6f} (transfer matrix at E = V0 + 1e-7: {t_near:.6f})")
    check_close("2. T(E = V0) = 1/(1 + V0a²/2) = 2/3", t_top, 2 / 3, 1e-14)
    check_close("2. transfer matrix approaches the limit", t_near, 2 / 3, 5e-8)
    half = math.exp(2 * kappa_stm * 0.5e-10)
    print(f"  3. STM: 0.5 Å closer multiplies the current by {half:.3f}")
    check_close("3. factor per 0.5 Å = √(factor per Å)", half, math.sqrt(math.exp(2 * kappa_stm * 1e-10)), 1e-12)
