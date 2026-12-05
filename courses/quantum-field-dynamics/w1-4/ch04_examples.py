def _ch04_degree_from_topology(dim, external, vertices, field_power=4):
    """D = dL − 2I with I = (nV − E)/2 internal lines and L = I − V + 1 loops."""
    internal = (field_power * vertices - external) / 2
    loops = internal - vertices + 1
    return dim * loops - 2 * internal


def chapter_4():
    from scipy import special as _sp

    print("power counting for phi^4: D = d - (d-2)E/2 + (d-4)V, against D = dL - 2I from the topology:")
    for dim, ext in ((4, 2), (4, 4), (4, 6), (3, 2), (3, 4), (6, 4)):
        ds = [course.superficial_degree(dim, ext, v) for v in (1, 2, 3)]
        dt = [_ch04_degree_from_topology(dim, ext, v) for v in (1, 2, 3)]
        print(f"  d = {dim}, E = {ext}: D(V = 1, 2, 3) = " + ", ".join(f"{x:g}" for x in ds))
        check(f"d = {dim}, E = {ext}: formula = dL - 2I", ds == dt)
    dims = [(4, 3), (4, 4), (4, 6), (3, 6), (6, 3), (2, 8)]
    print("  coupling dimensions [g] = d - n(d-2)/2: "
          + ", ".join(f"phi^{n} in d = {d}: {course.coupling_mass_dimension(d, n):g}" for d, n in dims))
    check("[g] for phi^3, phi^4, phi^6 (d = 4), phi^6 (d = 3), phi^3 (d = 6), phi^8 (d = 2) = 1, 0, -2, 0, 0, 2",
          [course.coupling_mass_dimension(d, n) for d, n in dims] == [1, 0, -2, 0, 0, 2])
    gf = course.G_FERMI_GEV2
    v_ew = (math.sqrt(2) * gf) ** -0.5
    print(f"  Fermi theory: G_F = {gf:.7e} GeV^-2 has [G_F] = -2: G_F^(-1/2) = {gf ** -0.5:.2f} GeV,"
          f" v = (sqrt(2) G_F)^(-1/2) = {v_ew:.2f} GeV")
    check_close("electroweak scale v from G_F (PDG 246.22 GeV)", v_ew, 246.22, 0.01)

    print("master integral I(d, n) = int d^dk/(2 pi)^d (k^2 + Delta)^-n, Delta = 1.3: Gamma-function formula vs radial quadrature")
    for dim, n in ((2, 2), (3, 2), (3, 3), (3.5, 2), (1.5, 1)):
        f_val = float(course.loop_integral_dimreg(dim, n, 1.3))
        r_val = course.loop_integral_radial(dim, n, 1.3)
        print(f"  d = {dim:3g}, n = {n}: formula {f_val:.8g}   radial {r_val:.8g}")
        check_close(f"I(d = {dim:g}, n = {n}) formula vs radial", f_val, r_val, 1e-11)
    check_close("d = 3, n = 2 closed form 1/(8 pi sqrt(Delta))", course.loop_integral_radial(3, 2, 1.3),
                1 / (8 * math.pi * math.sqrt(1.3)), 1e-12)
    print(f"  the pole at d = 4: (4 - d) I(d, 2), Delta = 1 -> 1/(8 pi^2) = {1 / (8 * math.pi**2):.8f}")
    for dim in (3.9, 3.99, 3.999):
        val = (4 - dim) * float(course.loop_integral_dimreg(dim, 2, 1.0))
        print(f"    d = {dim}: {val:.8f}")
    check_close("residue at d = 3.999", (4 - 3.999) * float(course.loop_integral_dimreg(3.999, 2, 1.0)),
                1 / (8 * math.pi**2), 2e-5)
    eps, mu2, delta = 1e-5, 4.0, 1.0
    dimreg = mu2**eps * float(course.loop_integral_dimreg(4 - 2 * eps, 2, delta))
    subtracted = dimreg - (1 / eps - np.euler_gamma + math.log(4 * math.pi)) / (16 * math.pi**2)
    print(f"  d = 4 - 2 eps, eps = 1e-5, mu^2 = 4, Delta = 1: mu^(2 eps) I - (1/eps - gamma + ln 4 pi)/(16 pi^2)"
          f" = {subtracted:.6f}; ln(mu^2/Delta)/(16 pi^2) = {math.log(mu2 / delta) / (16 * math.pi**2):.6f}")
    check_close("MS-bar finite part of the d-dimensional bubble", subtracted, math.log(mu2 / delta) / (16 * math.pi**2), 1e-5)

    print("one-loop bubble at p = 0, m = 1: hard cutoff vs MS-bar at mu = Lambda")
    for lam in (10.0, 100.0, 1000.0):
        cut = float(course.bubble_cutoff(lam, 1.0))
        rad = course.loop_integral_radial(4, 2, 1.0, cutoff=lam)
        ms = course.bubble_msbar(0.0, 1.0, lam**2)
        print(f"  Lambda = {lam:6.0f}: cutoff {cut:.8f} (radial {rad:.8f}), MS-bar {ms:.8f}, difference {cut - ms:+.8f}")
        check_close(f"cutoff bubble closed form vs radial quadrature, Lambda = {lam:g}", cut, rad, 1e-12)
    print(f"  difference -> -1/(16 pi^2) = {-1 / (16 * math.pi**2):+.8f}: a constant, absorbed by the counterterm")
    check_close("cutoff - MS-bar at Lambda = 1000 = (-1 + ln(1 + m^2/L^2) + m^2/(L^2 + m^2))/(16 pi^2)",
                float(course.bubble_cutoff(1000.0, 1.0)) - course.bubble_msbar(0.0, 1.0, 1e6),
                (-1 + math.log1p(1e-6) + 1 / (1e6 + 1)) / (16 * math.pi**2), 1e-12)
    fp = course.feynman_parameter_integral(2.0, 5.0)
    print(f"  Feynman parameters: int_0^1 dx [2x + 5(1 - x)]^-2 = {fp:.12f} = 1/(2*5)")
    check_close("Feynman parameter identity", fp, 0.1, 1e-13)
    b1 = 16 * math.pi**2 * course.bubble_msbar(1.0, 1.0, 1.0)
    beta = math.sqrt(5)
    b1_cf = -(-2 + beta * math.log((beta + 1) / (beta - 1)))
    print(f"  MS-bar bubble at p^2 = m^2 = mu^2: 16 pi^2 B = {b1:.8f};"
          f" closed form 2 - sqrt(5) ln((sqrt(5) + 1)/(sqrt(5) - 1)) = {b1_cf:.8f}")
    check_close("MS-bar bubble at p^2 = m^2", b1, b1_cf, 1e-12)

    print("where a cutoff fails: the photon-mass integral P = int [(2/d) k^2/(k^2+m^2)^2 - 1/(k^2+m^2)], m = 1")
    small = [abs(course.vacuum_polarization_zero(dim, 1.0)) for dim in (0.8, 1.2, 1.5)]
    parts = course.loop_integral_radial(1.5, 1, 1.0)
    print(f"  d = 0.8, 1.2, 1.5 (convergent, no regulator): P = 0 to 1e-12 (each term is ~{parts:.2f})")
    check("P vanishes for d = 0.8, 1.2, 1.5", max(small) < 1e-12)
    for lam in (10.0, 100.0):
        pc = course.vacuum_polarization_zero(4, 1.0, cutoff=lam)
        cf = -lam**4 / (32 * math.pi**2 * (lam**2 + 1))
        print(f"  d = 4, cutoff Lambda = {lam:4.0f}: P = {pc:.8f}; -Lambda^4/(32 pi^2 (Lambda^2 + m^2)) = {cf:.8f}")
        check_close(f"cutoff P at Lambda = {lam:g}", pc, cf, 1e-9 * abs(cf))
    for dim in (3.7, 3.99):
        i1 = float(course.loop_integral_dimreg(dim, 1, 1.0))
        i2 = float(course.loop_integral_dimreg(dim, 2, 1.0))
        p_dr = (2 - dim) / dim * i1 - (2 / dim) * i2   # k^2/(k^2+m^2)^2 = 1/(k^2+m^2) - m^2/(k^2+m^2)^2
        check(f"dim reg, d = {dim}: P = ((2-d)/d) I(d,1) - (2/d) m^2 I(d,2) = 0 (terms ~{abs(i1):.3g})",
              abs(p_dr) < 1e-12 * max(1.0, abs(i1)))

    exercise_answers()
    d6 = [course.superficial_degree(6, ext, v, field_power=3) for ext, v in ((2, 2), (2, 4), (3, 3), (4, 2))]
    print(f"  Ex 1: phi^3 in d = 6: D(E, V) for (2,2), (2,4), (3,3), (4,2) = " + ", ".join(f"{x:g}" for x in d6) + " = 6 - 2E")
    check("Ex 1 phi^3 in d = 6: D = 6 - 2E", d6 == [2, 2, 0, -2]
          and d6 == [_ch04_degree_from_topology(6, e, v, 3) for e, v in ((2, 2), (2, 4), (3, 3), (4, 2))])
    b10 = float(course.bubble_cutoff(10.0, 1.0))
    print(f"  Ex 2: cutoff bubble at Lambda = 10 m: {b10:.8f} = (ln 101 - 100/101)/(16 pi^2)")
    check_close("Ex 2", b10, (math.log(101) - 100 / 101) / (16 * math.pi**2), 1e-15)
    b4 = 16 * math.pi**2 * course.bubble_msbar(4.0, 1.0, 1.0)
    beta4 = math.sqrt(2)
    print(f"  Ex 3: 16 pi^2 B(p^2 = 4 m^2, mu = m) = {b4:.8f}")
    check_close("Ex 3", b4, 2 - beta4 * math.log((beta4 + 1) / (beta4 - 1)), 1e-12)
    pc = course.vacuum_polarization_zero(4, 1.0, cutoff=100.0) + 100.0**2 / (32 * math.pi**2)
    print(f"  Ex 4: P + Lambda^2/(32 pi^2) at Lambda = 100: {pc:.8f}; m^2/(32 pi^2) = {1 / (32 * math.pi**2):.8f}")
    check_close("Ex 4 subleading term", pc, 1 / (32 * math.pi**2), 1e-6)
