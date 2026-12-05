def chapter_8():
    def close(label, got, want, tol):
        # like check_close, but printed to 7 significant digits so the output is platform-independent
        check(f"{label}: got {got:.7g}, expected {want:.7g} (tol {tol:.2g})", abs(got - want) <= tol)

    from scipy import integrate

    # 1. The MS-bar V1 and a cutoff differ by a quadratic polynomial in m²: the third m²-derivatives agree.
    h = 2e-3
    msbar3 = float((course.cw_one_loop(1 + 3 * h / 2) - 3 * course.cw_one_loop(1 + h / 2)
                    + 3 * course.cw_one_loop(1 - h / 2) - course.cw_one_loop(1 - 3 * h / 2)) / h**3)
    # d³/d(m²)³ of (1/16π²)∫ k³ ln(k² + m²) dk = (1/16π²)∫ 2k³/(k² + m²)³ dk; it converges, so Λ → ∞
    cut3 = integrate.quad(lambda k: 2 * k**3 / (k**2 + 1) ** 3, 0, np.inf, epsabs=1e-14)[0] / (16 * math.pi**2)
    print(f"  d^3 V1/d(m^2)^3 at m^2 = 1: MS-bar formula {msbar3:.8f}, cutoff integral {cut3:.8f}, "
          f"1/(32 pi^2) = {1 / (32 * math.pi**2):.8f}")
    close("MS-bar V1 vs cutoff V1: third derivative in m^2 (finite differences vs quadrature)",
                msbar3, cut3, 1e-8)
    im = float(np.imag(course.cw_one_loop(-1.0)))
    print(f"  m^2(phi) = -1: Im V1 = {im:.8f}")
    close("Im V1 vs m^4/(64 pi)", im, 1 / (64 * math.pi), 1e-15)

    # 2. Radiative symmetry breaking in massless scalar QED (Coleman-Weinberg).
    e = math.sqrt(4 * math.pi * course.ALPHA)
    lam = 3 * e**4 / (8 * math.pi**2)          # chosen so that m_V = mu at the minimum
    v, ms2, mv2 = course.scalar_qed_masses(e, lam, 1.0)
    ratio = ms2 / mv2
    print(f"  scalar QED, e = sqrt(4 pi alpha) = {e:.6f}, lambda = 3e^4/(8 pi^2) = {lam:.4e}, mu = 1:")
    print(f"    v = {v:.6f}, m_V^2 = {mv2:.6f}, m_S^2 = {ms2:.6e}")
    print(f"    m_S^2/m_V^2 = {ratio:.6e}, 3e^2/(8 pi^2) = 3 alpha/(2 pi) = {3 * course.ALPHA / (2 * math.pi):.6e}, "
          f"m_S/m_V = {math.sqrt(ratio):.5f}")
    close("v vs (mu/e) exp(1/6 - 4 pi^2 lambda/(9 e^4)) = 1/e", v, 1 / e, 1e-9)
    close("m_S^2/m_V^2 vs 3e^2/(8 pi^2) (relative)", ratio / (3 * e**2 / (8 * math.pi**2)), 1.0, 1e-5)
    v2, ms2b, mv2b = course.scalar_qed_masses(e, 0.3 * lam, 1.0)
    close("the ratio does not depend on lambda (lambda -> 0.3 lambda moves v, not the ratio)",
                ms2b / mv2b, ratio, 1e-5 * ratio)

    # 3. Goldstone theorem from the symmetric effective potential: Hessian at the minimum.
    V2 = lambda x: float(course.scalar_qed_potential(np.linalg.norm(x), e, lam))
    _, ev = course.potential_hessian(V2, np.array([v, 0.0]))
    print(f"  Hessian of V_eff(phi1, phi2) at (v, 0): eigenvalues {abs(ev[0]) / ms2:.0f} m_S^2 (to 1e-5) "
          f"and {ev[1] / ms2:.5f} m_S^2")
    check("one flat (Goldstone) direction: |lambda_min| < 1e-5 m_S^2", abs(ev[0]) < 1e-5 * ms2)
    close("radial eigenvalue vs m_S^2 (relative)", ev[1] / ms2, 1.0, 1e-5)

    # 4. Convexity: the exact zero-dimensional Γ vs the loop expansion.
    print("  zero dimensions, s(phi) = -phi^2/2 + phi^4/4: Gamma/N at phi_c = 0 and 0.5 (classical s: 0, -0.109375)")
    for n in (1, 10, 100):
        g0, c0 = course.double_well_effective_action_0d(0.0, n)
        g5, _ = course.double_well_effective_action_0d(0.5, n)
        print(f"    N = {n:3d}: Gamma(0)/N = {g0:.6f}, Gamma(0.5)/N = {g5:.6f}, Gamma''(0)/N = {c0:.6f}")
    laplace = lambda n: -0.25 - (math.log(2) + 0.5 * math.log(math.pi / n)) / n
    g100 = course.double_well_effective_action_0d(0.0, 100)[0]
    print(f"    Laplace (two saddles) at N = 100: {laplace(100):.6f}")
    close("Gamma(0)/N at N = 100 vs two-saddle Laplace estimate", g100, laplace(100), 3e-4)
    grid = np.linspace(-0.9, 0.9, 19)
    curv = np.array([course.double_well_effective_action_0d(p, 10)[1] for p in grid])
    print(f"    N = 10: min Gamma''/N over phi_c in [-0.9, 0.9] = {curv.min():.6f} (s'' at 0 = -1)")
    check("exact Gamma is convex: Gamma'' > 0 on the whole grid", bool(np.all(curv > 0)))
    hh = 1e-3
    gm, g0_, gp = (course.double_well_effective_action_0d(0.3 + k * hh, 10)[0] for k in (-1, 0, 1))
    close("Gamma''/N at phi_c = 0.3: second difference vs 1/(N W''(J))", (gp - 2 * g0_ + gm) / hh**2,
                course.double_well_effective_action_0d(0.3, 10)[1], 1e-4)
    one = complex(course.double_well_one_loop_action_0d(0.0, 10))
    print(f"    one-loop Gamma/N at phi = 0, N = 10: {one.real:.6f} + {one.imag:.6f}i")
    close("one-loop Im Gamma/N at phi = 0 vs pi/(2N)", one.imag, math.pi / 20, 1e-15)

    exercise_answers()
    _, ms2_1, mv2_1 = course.scalar_qed_masses(1.0, 3 / (8 * math.pi**2), 1.0)
    print(f"  ex 2: e = 1: m_S^2/m_V^2 = {ms2_1 / mv2_1:.6f}")
    close("ex 2: vs 3/(8 pi^2)", ms2_1 / mv2_1, 3 / (8 * math.pi**2), 1e-6)
    g1000 = course.double_well_effective_action_0d(0.0, 1000)[0]
    print(f"  ex 3: N = 1000: Gamma(0)/N = {g1000:.6f}, Laplace {laplace(1000):.6f}")
    close("ex 3: numeric vs Laplace at N = 1000", g1000, laplace(1000), 3e-6)
    V4 = lambda x: float(course.scalar_qed_potential(np.linalg.norm(x), e, lam))
    _, ev4 = course.potential_hessian(V4, np.array([v, 0.0, 0.0, 0.0]))
    zeros = int(np.sum(np.abs(ev4) < 1e-5 * ms2))
    print(f"  ex 4: O(4)-symmetric potential at (v, 0, 0, 0): {zeros} zero eigenvalues")
    check("ex 4: N - 1 = 3 Goldstone directions", zeros == 3)
