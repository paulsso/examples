def chapter_4():
    from scipy import constants as _sc
    from scipy import integrate as _int
    from scipy import optimize as _opt

    # --- first order vs exact for a driven two-level system (hbar = 1)
    wfi = 1.0
    for v, detuning, t in ((0.01, 0.3, 10.0), (0.05, 0.0, math.pi / 2 / 0.05)):
        p1 = float(course.first_order_transition_probability(v, detuning, t))
        pex = float(course.two_level_exact_transition_probability(v, detuning, t))
        pnum = course.integrate_driven_two_level(v, wfi, wfi - detuning, t)
        print(f"V = {v}, Delta = {detuning}, t = {t:.4g}: first order {p1:.6f}, exact (Rabi) {pex:.6f}, "
              f"integrated TDSE {pnum:.6f}")
        check(f"Rabi formula = integrated TDSE to 1e-8 (Delta = {detuning})", abs(pex - pnum) < 1e-8)
    check_close("on resonance at Vt = pi/2 first order gives pi^2/4", p1, math.pi**2 / 4, 1e-12)

    # --- Fermi's golden rule: a level coupled to a discretized flat continuum
    n_lev, delta, vc = 801, 0.025, 0.03
    h = course.discretized_continuum_hamiltonian(n_lev, delta, vc)
    psi0 = np.zeros(n_lev + 1)
    psi0[0] = 1.0
    gamma = float(course.golden_rule_rate(vc, 1 / delta))
    t_h = 2 * math.pi / delta                                   # Heisenberg time
    t = np.linspace(0, 20, 201)
    tt = np.linspace(t_h - 5, t_h + 30, 3501)
    p_all = course.survival_probability(h, psi0, np.concatenate([t, [0.05], tt]))   # one diagonalization
    p, p_short, pr = p_all[:t.size], p_all[t.size], p_all[t.size + 1:]
    fit = t >= 2
    gamma_fit = -np.polyfit(t[fit], np.log(p[fit]), 1)[0]
    c_edge = 2 * vc**2 / (delta**2 * ((n_lev - 1) / 2 + 0.5))     # finite-band renormalization
    gamma_band = gamma / (1 - c_edge)
    print(f"ladder: {n_lev} levels, spacing {delta}, V = {vc}: golden rule 2 pi V^2 rho = {gamma:.6f}, "
          f"fitted decay rate (t in [2, 20]) {gamma_fit:.6f} ({100 * (gamma_fit / gamma - 1):+.2f}%)")
    print(f"  finite-band correction Gamma/(1 - 4V^2/(delta W)) = {gamma_band:.6f}")
    check_close("fitted rate vs golden rule (relative)", gamma_fit / gamma, 1.0, 0.01)
    check_close("fitted rate vs band-corrected golden rule (relative)", gamma_fit / gamma_band, 1.0, 2e-4)
    print(f"  t = 0.05: 1 - P = {1 - p_short:.6f}, quadratic N V^2 t^2 = {n_lev * vc**2 * 0.05**2:.6f}, "
          f"golden rule Gamma t = {gamma * 0.05:.6f}")
    check_close("short times are quadratic, not exponential", 1 - p_short, n_lev * vc**2 * 0.05**2, 3e-5)

    # --- sudden limit: tritium beta decay (Z = 1 -> 2)
    ov = course.hydrogenic_1s_overlap(1, 2)
    p11 = course.sudden_transition_probability(1, 1, 0, 2, 1)
    print(f"tritium -> 3He+: <1s,Z=2|1s,Z=1> = {ov:.6f}, P(1s) closed form {ov**2:.6f}, quadrature {p11:.6f}")
    check_close("overlap = 16 sqrt 2 / 27", ov, 16 * math.sqrt(2) / 27, 1e-15)
    check_close("P(1s) quadrature vs (16 sqrt2/27)^2", p11, ov**2, 1e-11)

    # --- spontaneous emission 2p -> 1s
    rad = course.radial_dipole_integral(1, 0, 2, 1)
    r_len = abs(rad) / math.sqrt(3) * course.A0       # |<1s|r|2p m>|, any m
    omega = 0.375 * course.HARTREE_EV * course.EV / course.HBAR
    a_rate = course.spontaneous_emission_rate(omega, r_len)
    a_closed = (2 / 3) ** 8 * course.ALPHA**5 * course.M_E * course.C_LIGHT**2 / course.HBAR
    print(f"2p -> 1s: radial integral {rad:.6f} a0 (closed 128 sqrt6/243 = {128 * math.sqrt(6) / 243:.6f}), "
          f"omega = {omega:.6e} rad/s")
    print(f"  A = {a_rate:.4e} s^-1, (2/3)^8 alpha^5 m c^2/hbar = {a_closed:.4e} s^-1, lifetime {1e9 / a_rate:.3f} ns")
    check_close("radial integral = 128 sqrt 6 / 243", abs(rad), 128 * math.sqrt(6) / 243, 1e-11)
    check_close("A vs closed form (relative)", a_rate / a_closed, 1.0, 1e-10)
    check_close("A = 6.27e8 s^-1 (units 1e8)", a_rate / 1e8, 6.27, 0.005)
    check_close("lifetime 1.60 ns", 1e9 / a_rate, 1.60, 0.005)

    exercise_answers()
    # 1. width and area of the sinc^2 line
    x_half = _opt.brentq(lambda x: math.sin(x) ** 2 / x**2 - 0.5, 0.5, 2.0)
    t1, v1 = 50.0, 0.01
    big_d = 400.0                                   # trapezoid on [-D, D] plus the tail 4V^2/D
    grid_d = np.linspace(-big_d, big_d, 2_000_001)
    area = float(np.trapezoid(course.first_order_transition_probability(v1, grid_d, t1), grid_d)) + 4 * v1**2 / big_d
    print(f"  1. sin^2 x/x^2 = 1/2 at x = {x_half:.5f}: FWHM = {4 * x_half:.4f}/t; "
          f"area at V = {v1}, t = {t1}: {area:.6f} (2 pi V^2 t = {2 * math.pi * v1**2 * t1:.6f})")
    fd = np.linspace(0, 4 * x_half / t1, 2001)
    pl = course.first_order_transition_probability(v1, fd, t1)
    check_close("ex1 half maximum at Delta = 2x/t", float(course.first_order_transition_probability(
        v1, 2 * x_half / t1, t1)) / (v1 * t1) ** 2, 0.5, 1e-12)
    check("ex1 line falls monotonically to half height", bool(np.all(np.diff(pl[fd <= 2 * x_half / t1]) <= 0)))
    check_close("ex1 FWHM constant 5.5662", 4 * x_half, 5.5662, 1e-4)
    check_close("ex1 area = 2 pi V^2 t", area, 2 * math.pi * v1**2 * t1, 1e-8)
    # 2. when first order is 10% too high on resonance
    x10 = _opt.brentq(lambda x: x**2 / math.sin(x) ** 2 - 1.1, 0.1, 1.5)
    p_ex = float(course.two_level_exact_transition_probability(1.0, 0.0, x10))
    print(f"  2. P1/P = 1.1 at Vt = {x10:.4f} (series sqrt(0.3) = {math.sqrt(0.3):.4f}); exact P there {p_ex:.4f}")
    check_close("ex2 root satisfies (Vt)^2/sin^2(Vt) = 1.1",
                float(course.first_order_transition_probability(1.0, 0.0, x10)) / p_ex, 1.1, 1e-12)
    check_close("ex2 root near the series estimate", x10, math.sqrt(0.3), 0.02)
    check_close("ex2 exact P = sin^2(Vt)", p_ex, math.sin(x10) ** 2, 1e-14)
    # 3. Heisenberg time and the revival
    k = int(np.argmax(pr))
    print(f"  3. Heisenberg time 2 pi/delta = {t_h:.2f}; revival peak P = {pr[k]:.4f} at t = {tt[k]:.2f} "
          f"(picket fence: (2/e)^2 = {(2 / math.e) ** 2:.4f} at {t_h + 2 / gamma:.2f})")
    check_close("ex3 revival time 2 pi/delta + 2/Gamma", tt[k], t_h + 2 / gamma, 0.3)
    check_close("ex3 revival height (2/e)^2", pr[k], (2 / math.e) ** 2, 0.015)
    # 4. tritium: probability of 2s
    p21 = course.sudden_transition_probability(2, 1, 0, 2, 1)
    print(f"  4. P(2s) = {p21:.6f}, P(1s) + P(2s) = {p11 + p21:.6f}")
    check_close("ex4 P(2s) = 1/4", p21, 0.25, 1e-11)
    # 5. energy given to the electron
    r10 = lambda r: course.hydrogenic_radial_wavefunction(1, 0, r, 1.0)
    inv_r = _int.quad(lambda r: r10(r) ** 2 * r, 0, np.inf)[0]
    dr = lambda r: (r10(r + 1e-5) - r10(r - 1e-5)) / 2e-5
    kin = _int.quad(lambda r: 0.5 * dr(r) ** 2 * r**2, 1e-5, np.inf)[0]      # <T> = (1/2) int |R'|^2 r^2 dr
    e_new = kin - 2 * inv_r
    print(f"  5. <T> = {kin:.6f}, <1/r> = {inv_r:.6f}, <H'> = {e_new:.6f} hartree; above the He+ ground state -2: "
          f"{e_new + 2:.6f} hartree = {(e_new + 2) * course.HARTREE_EV:.4f} eV")
    check_close("ex5 <T> = Z^2/2", kin, 0.5, 1e-8)
    check_close("ex5 <1/r> = Z = 1", inv_r, 1.0, 1e-12)
    check_close("ex5 <H'> = -3/2", e_new, -1.5, 1e-8)
    check_close("ex5 mean excitation = 1/2 hartree in eV", (e_new + 2) * course.HARTREE_EV, 13.6057, 1e-4)
    # 6. natural linewidth, wavelength, reduced mass
    mu_ratio = course.M_P / (course.M_E + course.M_P)
    lam = 2 * math.pi * course.C_LIGHT / omega
    print(f"  6. A/2pi = {a_rate / (2 * math.pi) / 1e6:.2f} MHz, lambda = {lam * 1e9:.2f} nm (infinite mass); "
          f"reduced mass: A = {a_rate * mu_ratio:.4e} s^-1, lambda = {lam / mu_ratio * 1e9:.2f} nm")
    check_close("ex6 linewidth (MHz)", a_rate / (2 * math.pi) / 1e6, a_closed / (2 * math.pi) / 1e6, 1e-6)
    check_close("ex6 wavelength = 4/(3 R_inf) (nm)", lam * 1e9, 4 / (3 * _sc.Rydberg) * 1e9, 1e-6)
    check_close("ex6 reduced-mass A (units 1e8)", a_rate * mu_ratio / 1e8, a_closed * mu_ratio / 1e8, 1e-8)
    # 7. sudden expansion of an infinite well, L = 1 -> 2
    n2 = 999
    x2, h2 = course.grid(n2, 2.0, centered=False)
    n1 = (n2 + 1) // 2 - 1                       # interior points of [0, 1]
    _, old = course.eigenstates(course.fd_hamiltonian(np.zeros(n1), h2), k=1, h=h2)
    _, new = course.eigenstates(course.fd_hamiltonian(np.zeros(n2), h2), k=2, h=h2)
    amp = [abs(np.sum(old[:, 0] * new[:n1, i]) * h2) for i in range(2)]
    print(f"  7. well 1 -> 2: P(n=1) = {amp[0] ** 2:.6f} (32/(9 pi^2) = {32 / (9 * math.pi**2):.6f}), "
          f"P(n=2) = {amp[1] ** 2:.6f}")
    check_close("ex7 P(n=1) = 32/(9 pi^2)", amp[0] ** 2, 32 / (9 * math.pi**2), 1e-5)
    check_close("ex7 P(n=2) = 1/2", amp[1] ** 2, 0.5, 1e-5)
