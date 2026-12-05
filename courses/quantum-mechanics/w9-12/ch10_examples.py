def chapter_10():
    from scipy import constants as sc
    from scipy import integrate

    def _near(label, got, want, tol, digits=7):
        check(f"{label}: got {got:.{digits}g}, expected {want:.{digits}g} (tol {tol:.2g})", abs(got - want) <= tol)

    # --- scales: Bohr radius and Rydberg energy from the SI formulas ----------
    k_e = 1 / (4 * math.pi * sc.epsilon_0)
    a0_si = course.HBAR**2 / (k_e * course.M_E * course.E_CHARGE**2)
    ry_si = k_e**2 * course.M_E * course.E_CHARGE**4 / (2 * course.HBAR**2) / course.EV
    print(f"Bohr radius a0 = hbar^2/(k_e m_e e^2) = {a0_si * 1e10:.8f} angstrom")
    print(f"Rydberg energy m_e e^4 k_e^2/(2 hbar^2) = {ry_si:.6f} eV; E_1 = {course.hydrogen_energy_ev(1):.6f} eV")
    check_close("a0 from SI constants vs CODATA (angstrom)", a0_si * 1e10, course.A0 * 1e10, 1e-8)
    check_close("R_inf hc vs hartree/2 (eV)", ry_si, course.RYDBERG_EV, 1e-6)
    check_close("R_inf hc vs scipy's Rydberg constant times hc (eV)", course.RYDBERG_EV,
                sc.Rydberg * sc.h * sc.c / sc.eV, 1e-8)
    e1_h = course.hydrogen_energy_ev(1, nuclear_mass=course.M_P)
    print(f"reduced mass: mu/m_e = {course.reduced_mass_factor(course.M_P):.9f}, "
          f"hydrogen E_1 = {e1_h:.6f} eV (shift {e1_h - course.hydrogen_energy_ev(1):+.6f} eV)")
    check_close("hydrogen E_1 = -R_inf hc m_p/(m_p + m_e) (eV)", e1_h,
                -sc.Rydberg * sc.h * sc.c / sc.eV * sc.m_p / (sc.m_p + sc.m_e), 1e-8)
    check_close("He+ (Z = 2, infinite mass) E_1 = 4 x 13.6057 eV", course.hydrogen_energy_ev(1, z=2),
                -4 * sc.Rydberg * sc.h * sc.c / sc.eV, 1e-7)

    # --- spectral lines, vacuum and air ---------------------------------------
    print("lines of hydrogen (Bohr levels with reduced mass):")
    for name, lo, up in (("Lyman alpha", 1, 2), ("Balmer H-alpha", 2, 3), ("Balmer H-beta", 2, 4)):
        lam = course.hydrogen_line_nm(lo, up)
        n_air = course.air_refractive_index(lam)
        print(f"  {name:15s} {up}->{lo}: vacuum {lam:.3f} nm, standard air {lam / n_air:.3f} nm (n - 1 = {n_air - 1:.4e})")
        r_h = sc.Rydberg / (1 + sc.m_e / sc.m_p)
        check_close(f"{name}: 1/lambda = R_H (1/{lo}^2 - 1/{up}^2) with scipy's R_inf (nm)", lam,
                    1e9 / (r_h * (1 / lo**2 - 1 / up**2)), 1e-8)
        s2 = (1e3 / lam) ** 2                                # Edlen (1966), an older fit
        n_edlen = 1 + 1e-8 * (8342.13 + 2406030 / (130 - s2) + 15997 / (38.9 - s2))
        check_close(f"{name}: air wavelength vs Edlen (1966) (nm)", lam / n_air, lam / n_edlen, 1e-4)

    # --- radial functions: normalization, <r>, nodes --------------------------
    print("radial functions R_nl (atomic units): normalization and <r> by quadrature")
    for n, l in ((1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2)):
        rr = lambda r, p: course.hydrogen_radial_function(n, l, r) ** 2 * r**p
        norm = integrate.quad(rr, 0, np.inf, args=(2,))[0]
        mean_r = integrate.quad(rr, 0, np.inf, args=(3,))[0]
        print(f"  {n}{'spd'[l]}: norm {norm:.10f}, <r> = {mean_r:.8f} a0 "
              f"(closed form {course.hydrogen_mean_radius(n, l):g})")
        check_close(f"{n}{'spd'[l]}: int R^2 r^2 dr = 1", norm, 1.0, 1e-10)
        check_close(f"{n}{'spd'[l]}: <r> = (3n^2 - l(l+1))/2", mean_r, course.hydrogen_mean_radius(n, l), 1e-8)

    # --- the numerical radial solver on a logarithmic grid --------------------
    coulomb = lambda r: -1.0 / r
    print("log-grid radial solver, r in [1e-8, 200] a0: E_nl + 1/(2n^2) (hartree)")
    sols = {}
    for l in range(4):
        e1, u1, r1, dx1 = course.radial_levels_log(coulomb, l, k=4 - l if l < 3 else 1, n=3999)
        e2, u2, r2, dx2 = course.radial_levels_log(coulomb, l, k=4 - l if l < 3 else 1, n=7999)
        sols[l] = e2
        exact = -0.5 / np.arange(l + 1, l + 1 + e1.size) ** 2
        rich = (4 * e2 - e1) / 3
        for i in range(e1.size):
            nn = l + 1 + i
            nodes = course.count_radial_nodes(u2[:, i])
            print(f"  {nn}{'spdf'[l]}: dx = {dx1:.5f}: {e1[i] - exact[i]:+.3e}   dx/2: {e2[i] - exact[i]:+.3e}"
                  f"   ratio {(e1[i] - exact[i]) / (e2[i] - exact[i]):.3f}   Richardson {rich[i] - exact[i]:+.2e}"
                  f"   nodes {nodes}")
            check(f"{nn}{'spdf'[l]}: radial nodes = n - l - 1 = {nn - l - 1}", nodes == nn - l - 1)
            _near(f"{nn}{'spdf'[l]}: Richardson E = -1/(2n^2) to 3e-8 hartree", rich[i], exact[i], 3e-8, 9)
        wall = 2e-8 / (l + 1) ** 3 if l == 0 else 0.0       # hard wall at r_min (s waves only)
        _near(f"l = {l}: error ratio for dx -> dx/2, wall shift removed (second order: 4)",
                    (e1[0] - exact[0] - wall) / (e2[0] - exact[0] - wall), 4.0, 0.01)
    # the residual after Richardson is the hard wall at r_min: (1/2) u'(0)^2 r_min = 2 r_min/n^3
    e1, _, _, _ = course.radial_levels_log(coulomb, 0, k=1, n=3999)
    e2, _, _, _ = course.radial_levels_log(coulomb, 0, k=1, n=7999)
    _near("1s residual after Richardson = wall shift 2 r_min = 2e-8 hartree",
                (4 * e2[0] - e1[0]) / 3 + 0.5, 2e-8, 2e-10)
    levels = sorted((round(e, 5), 2 * l + 1) for l, es in sols.items() for e in es)
    for n in range(1, 5):
        deg = sum(g for e, g in levels if abs(e + 0.5 / n**2) < 1e-5)
        print(f"  n = {n}: degeneracy from the computed levels (sum of 2l + 1) = {deg}")
        check(f"n = {n}: degeneracy n^2 = {n * n}", deg == n * n)

    # --- where it fails: a uniform grid from r = 0 and the cusp ---------------
    print("uniform grid from r = 0 (h = 0.02, r_max = 30): error E_h - E")
    for l, nn, coeff, label in ((0, 1, 1 / 8, "+h^2/8 (cusp term dominates)"),
                                (1, 2, -1 / 384, "-h^2/384")):
        w, _, _, h = course.radial_levels_uniform(coulomb, l, 30.0, 1499, k=1)
        err = w[0] + 0.5 / nn**2
        print(f"  {nn}{'sp'[l]}: E_h = {w[0]:.8f}, error {err:+.4e}, error/h^2 = {err / h**2:+.5f}, predicted {label}")
        check_close(f"{nn}{'sp'[l]}: uniform-grid error/h^2 vs -(1/24)[int u''^2 - 2Z u'(0)^2]",
                    err / h**2, coeff, 0.01 * abs(coeff))

    exercise_answers()
    # Ex 1: the 2 -> 1 line of He+, with the alpha-particle reduced mass
    m_alpha = sc.physical_constants["alpha particle mass"][0]
    lam_he = course.hydrogen_line_nm(1, 2, z=2, nuclear_mass=m_alpha)
    print(f"  Ex 1: He+ 2->1 line: {lam_he:.4f} nm")
    check_close("Ex 1: 1/lambda = 4 R_inf (3/4)/(1 + m_e/m_alpha) (nm)", lam_he,
                1e9 / (4 * sc.Rydberg * 0.75 / (1 + sc.m_e / m_alpha)), 1e-9)
    # Ex 2: the probability of finding the 1s electron beyond 2 a0: 13 e^-4
    p_out = integrate.quad(lambda r: course.hydrogen_radial_function(1, 0, r) ** 2 * r**2, 2, np.inf)[0]
    print(f"  Ex 2: P(r > 2 a0) in 1s = {p_out:.6f}")
    check_close("Ex 2: P(r > 2a0) = 13 e^-4", p_out, 13 * math.exp(-4), 1e-10)
    # Ex 3: fine structure (Dirac levels) moves the H-alpha components
    def _ch10_dirac(n, j):
        return -0.5 / n**2 * (1 + course.ALPHA**2 / n**2 * (n / (j + 0.5) - 0.75))
    comps = [(0.5, 0.5), (0.5, 1.5), (1.5, 0.5), (1.5, 1.5), (2.5, 1.5)]   # (j upper, j lower)
    bohr = 0.5 / 4 - 0.5 / 9
    lam = course.hydrogen_line_nm(2, 3)
    shifts = [lam * (bohr / (_ch10_dirac(3, ju) - _ch10_dirac(2, jl)) - 1) for ju, jl in comps]
    print(f"  Ex 3: fine-structure shifts of the H-alpha components: {min(shifts):+.4f} to {max(shifts):+.4f} nm")
    a2 = course.ALPHA**2 * lam * 72 / 5                # first order in alpha^2: -lam (72/5) dE_fs
    check_close("Ex 3: 3p3/2 -> 2s1/2 shift = -lam (72/5)(5/128 - 1/216) alpha^2 (nm)",
                min(shifts), -a2 * (5 / 128 - 1 / 216), 1e-6)
    check_close("Ex 3: 3s1/2 -> 2p3/2 shift = -lam (72/5)(1/128 - 1/72) alpha^2 (nm)",
                max(shifts), -a2 * (1 / 128 - 1 / 72), 1e-6)
