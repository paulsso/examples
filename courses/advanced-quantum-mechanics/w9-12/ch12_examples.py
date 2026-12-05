def chapter_12():
    alpha, g_metric = course.ALPHA, course.MINKOWSKI_METRIC
    mc2_ev = course.M_E * course.C_LIGHT**2 / course.EV

    print("  (a) Clifford algebra {g^mu, g^nu} = 2 g^{mu nu} and the free spectrum")
    for rep in ("dirac", "weyl"):
        g = course.dirac_gammas(rep)
        err = max(np.abs(course.anticommutator(g[a], g[b]) - 2 * g_metric[a, b] * np.eye(4)).max()
                  for a in range(4) for b in range(4))
        print(f"  {rep:5s} representation: 16 anticommutators, max deviation < 1e-15: {err < 1e-15}")
        check(f"{rep}: Clifford algebra holds exactly", err < 1e-15)
        check(f"{rep}: gamma^0 Hermitian, gamma^i anti-Hermitian",
              np.allclose(g[0], course.dagger(g[0])) and all(np.allclose(g[i], -course.dagger(g[i])) for i in (1, 2, 3)))
    rng = np.random.default_rng(12)
    worst = 0.0
    for _ in range(100):
        p, m = rng.normal(size=3), rng.uniform(0.1, 2.0)
        w = np.linalg.eigvalsh(course.dirac_hamiltonian(p, m))
        e = math.sqrt(p @ p + m * m)
        worst = max(worst, np.abs(w - [-e, -e, e, e]).max())
    print("  100 random (p, m): eigenvalues = -E, -E, +E, +E with E = sqrt(p^2 + m^2)")
    check("free Dirac spectrum +-sqrt(p^2 + m^2), each twice (to 1e-12)", worst < 1e-12)

    print("  (b) Dirac-Coulomb levels vs the fine-structure formula (Chapter 9)")

    def fs(n, j, z):  # binding 1 − E/mc² from the α⁴ formula
        return (z * alpha) ** 2 / (2 * n**2) * (1 + (z * alpha / n) ** 2 * (n / (j + 0.5) - 0.75))

    for name, n, j in (("1s1/2", 1, 0.5), ("2s1/2 = 2p1/2", 2, 0.5), ("2p3/2", 2, 1.5)):
        b = course.dirac_hydrogen_energy(n, j, binding=True)
        print(f"  H {name:13s}: binding {b * mc2_ev:.7f} eV, Dirac - formula = "
              f"{(fs(n, j, 1) - b) * mc2_ev * 1e9:.4f} neV")
        check_close(f"{name}: binding vs 1 - E (direct)", b, 1 - course.dirac_hydrogen_energy(n, j), 1e-14)
        check_close(f"{name}: Dirac - formula (neV) is O(alpha^6 mc^2)", (fs(n, j, 1) - b) * mc2_ev * 1e9, 0.0, 5.0)
    ratio = [(fs(1, 0.5, z) - course.dirac_hydrogen_energy(1, 0.5, z, binding=True)) / (z * alpha) ** 6 for z in (1, 10)]
    print(f"  1s: (Dirac - formula)/(Z alpha)^6 = {ratio[0]:.6f} (Z = 1), {ratio[1]:.6f} (Z = 10)")
    check_close("1s alpha^6 coefficient vs sqrt(1 - x^2) = 1 - x^2/2 - x^4/8 - x^6/16: -1/16", ratio[0], -1 / 16, 1e-5)
    e1 = course.dirac_hydrogen_energy(1, 0.5)
    b1 = course.dirac_hydrogen_energy(1, 0.5, binding=True) * mc2_ev
    check_close("1s: E = mc^2 sqrt(1 - alpha^2)", e1, math.sqrt(1 - alpha**2), 1e-15)
    split = (course.dirac_hydrogen_energy(2, 0.5, binding=True) - course.dirac_hydrogen_energy(2, 1.5, binding=True)) * mc2_ev
    print(f"  2p3/2 - 2p1/2 (Dirac): {split * course.EV / course.H_PLANCK / 1e9:.5f} GHz")
    check_close("2p splitting vs alpha^4 mc^2/32 (GHz, to O(alpha^6))", split * course.EV / course.H_PLANCK / 1e9,
                alpha**4 * mc2_ev / 32 * course.EV / course.H_PLANCK / 1e9, 1e-3)

    print("  (c) Dirac Landau levels (m = 1, qB = 0.1): sqrt(m^2 + 2 n qB) and g = 2")
    lev = course.dirac_landau_levels(1.0, 0.1, 80)[:7]
    print("  lowest positive levels:", " ".join(f"{x:.8f}" for x in lev))
    exact = [math.sqrt(1 + 0.2 * n) for n in (0, 1, 1, 2, 2, 3, 3)]
    check("levels = sqrt(1 + 0.2 n): n = 0 once, n >= 1 twice (to 1e-10)", np.allclose(lev, exact, atol=1e-10))
    print(f"  E_1 - m = {lev[1] - 1:.8f}; non-relativistic n qB/m = 0.1")
    check_close("E_1 - m vs sqrt(1.2) - 1", lev[1] - 1, math.sqrt(1.2) - 1, 1e-10)

    print("  (d) the Klein step: m = 1, E = 2, V0 = 5 (Klein zone V0 > E + m)")
    for branch in ("group", "phase"):
        r_, t_ = course.dirac_step_coefficients(2.0, 5.0, 1.0, branch)
        print(f"  {branch:5s} velocity choice: R = {r_:.6f}, T = {t_:.6f}, R + T = {r_ + t_:.6f}")
        kappa = (1 if branch == "group" else -1) * math.sqrt(6)   # r = (q/k)(E+m)/(E−V₀+m) = ∓√6
        check_close(f"{branch}: R = ((1 - r)/(1 + r))^2, r = {kappa:+.4f}", r_, ((1 - kappa) / (1 + kappa)) ** 2, 1e-12)
        check_close(f"{branch}: R + T = 1", r_ + t_, 1.0, 1e-12)

    exercise_answers()
    # 1. traces and gamma5
    g = course.dirac_gammas()
    g5 = course.dirac_gamma5(g)
    tr = np.array([[np.trace(g[a] @ g[b]).real for b in range(4)] for a in range(4)])
    check("ex1 Tr(g^mu g^nu) = 4 g^{mu nu}", np.allclose(tr, 4 * g_metric))
    check("ex1 gamma5^2 = 1, {gamma5, g^mu} = 0, Tr gamma5 = 0",
          np.allclose(g5 @ g5, np.eye(4)) and all(np.allclose(course.anticommutator(g5, g[a]), 0) for a in range(4))
          and abs(np.trace(g5)) < 1e-15)
    gw = course.dirac_gammas("weyl")
    u = np.array([[1, 0, -1, 0], [0, 1, 0, -1], [1, 0, 1, 0], [0, 1, 0, 1]]) / math.sqrt(2)
    check("ex1 Weyl = U Dirac U^dag, U = [[1, -1], [1, 1]]/sqrt2", all(np.allclose(u @ g[a] @ u.T, gw[a]) for a in range(4)))
    check("ex1 Weyl gamma5 = diag(-1, -1, 1, 1)", np.allclose(course.dirac_gamma5(gw), np.diag([-1, -1, 1, 1])))
    # 2. Klein–Gordon hydrogen
    kg = (course.klein_gordon_hydrogen_energy(2, 0, binding=True)
          - course.klein_gordon_hydrogen_energy(2, 1, binding=True)) * mc2_ev
    kg_ghz = kg * course.EV / course.H_PLANCK / 1e9
    print(f"  ex2: Klein-Gordon 2p - 2s = {kg_ghz:.3f} GHz (Dirac: 2s1/2 = 2p1/2)")
    check_close("ex2 KG 2p - 2s vs alpha^2 Ry/6 (GHz)", kg_ghz, alpha**2 * course.RYDBERG_EV / 6 * course.EV / course.H_PLANCK / 1e9, 0.01)
    # 3. a free spinor at p = (0.3, -0.4, 1.2)
    p = np.array([0.3, -0.4, 1.2])
    hp = course.dirac_hamiltonian(p, 1.0)
    w = np.linalg.eigvalsh(hp)
    sig = [np.kron(np.eye(2), s) for s in course.PAULI]                # Σ_i = diag(σ_i, σ_i)
    hel = sum(pi * s for pi, s in zip(p, sig)) / np.linalg.norm(p)
    print(f"  ex3: eigenvalues {w[0]:.6f} {w[1]:.6f} {w[2]:.6f} {w[3]:.6f}; ||[H, Sigma_z]|| = "
          f"{np.linalg.norm(course.commutator(hp, sig[2])):.6f}")
    check_close("ex3 E = sqrt(2.69)", w[3], math.sqrt(2.69), 1e-12)
    check("ex3 helicity Sigma.p/|p| commutes with H", np.allclose(course.commutator(hp, hel), 0))
    check_close("ex3 ||[H, Sigma_z]||_F = 4 |p_perp|", np.linalg.norm(course.commutator(hp, sig[2])),
                4 * math.hypot(0.3, 0.4), 1e-12)
    # 4. hydrogen 1s
    print(f"  ex4: 1s binding {b1:.6f} eV vs Ry {course.RYDBERG_EV:.6f} eV: difference {(b1 - course.RYDBERG_EV) * 1e6:.2f} micro-eV")
    check_close("ex4 difference = alpha^4 mc^2/8 + alpha^6 mc^2/16 (micro-eV)", (b1 - course.RYDBERG_EV) * 1e6,
                (alpha**4 / 8 + alpha**6 / 16) * mc2_ev * 1e6, 1e-4)
    # 5. hydrogen-like uranium
    bu = course.dirac_hydrogen_energy(1, 0.5, 92, binding=True) * mc2_ev / 1e3
    print(f"  ex5: U91+ 1s binding: Dirac {bu:.3f} keV, Bohr {92**2 * course.RYDBERG_EV / 1e3:.3f} keV, "
          f"alpha^4 formula {fs(1, 0.5, 92) * mc2_ev / 1e3:.3f} keV; critical Z = 1/alpha = {1 / alpha:.3f}")
    check_close("ex5 Dirac 1s binding = mc^2 (1 - sqrt(1 - (92 alpha)^2)) (keV)", bu,
                (1 - math.sqrt(1 - (92 * alpha) ** 2)) * mc2_ev / 1e3, 1e-9)
    with np.errstate(invalid="ignore"):
        check("ex5 Z = 138: 1s energy not real", bool(np.isnan(course.dirac_hydrogen_energy(1, 0.5, 138))))
    # 6. the step below and inside the gap
    r_low, t_low = course.dirac_step_coefficients(2.0, 0.5, 1.0)
    r_gap, _ = course.dirac_step_coefficients(2.0, 2.0, 1.0)
    k, q = math.sqrt(3), math.sqrt(1.5**2 - 1)
    rr = (q / k) * 3 / (1.5 + 1)
    print(f"  ex6: V0 = 0.5: R = {r_low:.6f}, T = {t_low:.6f}; V0 = 2 (gap): R = {r_gap:.6f}")
    check_close("ex6 V0 = 0.5 vs closed form", r_low, ((1 - rr) / (1 + rr)) ** 2, 1e-12)
    check_close("ex6 gap: total reflection", r_gap, 1.0, 0.0)
    # 7. Zitterbewegung
    pz, m = 1 / math.sqrt(2), 1.0
    e = math.sqrt(pz**2 + m**2)
    ts = np.linspace(0, 10, 101)
    v = course.zitterbewegung_velocity(pz, m, ts)
    closed = m * pz / e**2 * (1 - np.cos(2 * e * ts))
    w_si = 2 * mc2_ev * course.EV / course.HBAR
    amp_si = course.HBAR / (2 * course.M_E * course.C_LIGHT)
    print(f"  ex7: max|<v_z> - (mp/E^2)(1 - cos 2Et)| < 1e-12: {np.abs(v - closed).max() < 1e-12}; "
          f"amplitude mp/(2E^3) = {m * pz / (2 * e**3):.6f}/m")
    print(f"  ex7: electron: 2mc^2/hbar = {w_si:.4e} rad/s, hbar/(2mc) = {amp_si:.4e} m")
    check("ex7 evolved velocity = closed form", np.abs(v - closed).max() < 1e-12)
    check_close("ex7 amplitude at p = m/sqrt2 = 1/(3 sqrt 3)", m * pz / (2 * e**3), 1 / (3 * math.sqrt(3)), 1e-12)
    check_close("ex7 omega (1e21 rad/s) = 2 m c^2 / hbar", w_si / 1e21,
                2 * course.M_E * course.C_LIGHT**2 / course.HBAR / 1e21, 1e-12)
    check_close("ex7 hbar/(2mc) = reduced Compton wavelength / 2 (1e-13 m)", amp_si * 1e13,
                _ch12_const("reduced Compton wavelength") / 2 * 1e13, 1e-9)
    # 8. g - 2
    a_meas = _ch12_const("electron mag. mom. anomaly")
    print(f"  ex8: alpha/2pi = {alpha / (2 * math.pi):.8f}; with -0.328479 (alpha/pi)^2: "
          f"{alpha / (2 * math.pi) - 0.328478965 * (alpha / math.pi) ** 2:.8f}; measured {a_meas:.8f}")
    check_close("ex8 Schwinger term within 0.2% of a_e (rel)", alpha / (2 * math.pi) / a_meas, 1.0, 2e-3)
    check_close("ex8 two-loop value vs a_e", alpha / (2 * math.pi) - 0.328478965 * (alpha / math.pi) ** 2, a_meas, 5e-8)


def _ch12_const(name):
    from scipy import constants
    return constants.physical_constants[name][0]
