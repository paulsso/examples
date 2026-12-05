def chapter_5():
    def close(label, got, want, tol):
        # like check_close, but printed to 7 significant digits so the output is platform-independent
        check(f"{label}: got {got:.7g}, expected {want:.7g} (tol {tol:.2g})", abs(got - want) <= tol)

    b1 = 3 / (16 * math.pi**2)      # closed-form one-loop coefficient

    def _j_closed(p2, m):
        # ∫₀¹ dx ln(1 + x(1−x)p²/m²) in closed form (Euclidean p² > 0)
        r = math.sqrt(1 + 4 * m**2 / p2)
        return -2 + r * math.log((r + 1) / (r - 1))

    print("  Euclidean bubble, MS-bar finite part (m = 1, mu = 1):")
    for p2 in (100.0, 1e6):
        got = course.phi4_bubble_msbar(p2, 1.0, 1.0)
        want = -_j_closed(p2, 1.0) / (16 * math.pi**2)
        print(f"    p^2 = {p2:9.0f}: 16 pi^2 Bbar = {16 * math.pi**2 * got:.8f}")
        close(f"Feynman-parameter quadrature vs closed form at p^2 = {p2:g}", got, want, 1e-12)

    lam = 0.5
    print(f"  running of the MOM coupling, lambda = {lam}, m = 1, mu = 1:")
    print(f"    3/(16 pi^2) = {b1:.8f}")
    for q in (0.1, 1.0, 10.0, 1000.0):
        b = course.phi4_mom_beta(lam, q, 1.0) / lam**2
        print(f"    q = {q:7.1f}: q dGamma4/dq / lambda^2 = {b:.8f}")
    g1 = course.phi4_symmetric_vertex(1000.0, lam)
    g2 = course.phi4_symmetric_vertex(2000.0, lam)
    slope = (g2 - g1) / math.log(2.0) / lam**2
    print(f"    Gamma4(q=1000) = {g1:.8f}, Gamma4(q=2000) = {g2:.8f}")
    print(f"    [Gamma4(2000) - Gamma4(1000)] / (lambda^2 ln 2) = {slope:.8f}")
    close("two-scale difference of Gamma4 vs 3/(16 pi^2)", slope, b1, 1e-6)
    for q in (1.0, 1000.0):
        r = math.sqrt(1 + 4 / q**2)
        exact = b1 * (1 - 2 * math.log((r + 1) / (r - 1)) / (q**2 * r))   # m = 1
        close(f"q dGamma4/dq / lambda^2 at q = {q:g} vs closed form", course.phi4_mom_beta(lam, q) / lam**2,
                    exact, 1e-12)
    # decoupling: for q << m the integrand x(1−x)q²/m² integrates to q²/(6m²)
    close("q dGamma4/dq at q = 0.1 vs (3/16pi^2) q^2/(6 m^2) (decoupling)",
                course.phi4_mom_beta(lam, 0.1) / lam**2, b1 * 0.01 / 6, 2e-7)
    # derivative vs finite difference of the vertex (second method)
    h = 1e-4
    fd = (course.phi4_symmetric_vertex(10 * math.exp(h), lam)
          - course.phi4_symmetric_vertex(10 * math.exp(-h), lam)) / (2 * h)
    close("q dGamma4/dq at q = 10: integral vs finite difference", course.phi4_mom_beta(lam, 10.0), fd, 1e-8)

    print("  scheme independence: lambda_MOM given at q_ref = 10, predict Gamma4 at Q = 1000 (m = 1):")
    diffs = []
    for lm in (0.5, 0.25):
        pred_mom = lm + 1.5 * lm**2 * (course.phi4_bubble_msbar(100.0, 1.0, 10.0)
                                       - course.phi4_bubble_msbar(1e6, 1.0, 10.0))
        ls = course.phi4_msbar_from_mom(lm, 10.0, 1.0, 10.0)
        pred_ms = course.phi4_symmetric_vertex(1000.0, ls, 1.0, 10.0)
        diffs.append(pred_ms - pred_mom)
        print(f"    lambda_MOM = {lm}: lambda_MSbar(10) = {ls:.8f}, MOM {pred_mom:.8f}, MS-bar {pred_ms:.8f}, "
              f"difference {pred_ms - pred_mom:.3e}")
    ratio = diffs[0] / diffs[1]
    print(f"    difference ratio when lambda halves: {ratio:.4f}")
    back = course.phi4_symmetric_vertex(10.0, course.phi4_msbar_from_mom(0.5, 10.0, 1.0, 10.0), 1.0, 10.0)
    print(f"    Gamma4(q_ref) from lambda_MSbar(10) = {back:.8f} (input 0.5; residual is O(lambda^3))")
    a = 1.5 * course.phi4_bubble_msbar(100.0, 1.0, 10.0)
    close("Gamma4(q_ref) - 0.5 vs -2a^2 lam^3 - a^3 lam^4, a = (3/2)Bbar(q_ref^2)",
                back - 0.5, -2 * a**2 * 0.5**3 - a**3 * 0.5**4, 1e-14)
    close("scheme difference scales as lambda^3: ratio vs 8", ratio, 8.0, 0.05)

    exercise_answers()
    v = 16 * math.pi**2 * course.phi4_bubble_msbar(4.0, 1.0, 1.0)
    print(f"  ex 2: 16 pi^2 Bbar(p^2 = 4 m^2) = {v:.5f}")
    close("ex 2: -2 + sqrt(2) ln((sqrt2+1)/(sqrt2-1))", -v,
                -2 + math.sqrt(2) * math.log((math.sqrt(2) + 1) / (math.sqrt(2) - 1)), 1e-10)
    b4 = float(course.phi4_beta_one_loop(1.0, n_components=4))
    print(f"  ex 3: O(4) one-loop coefficient (N+8)/(3 16 pi^2) = {b4:.6f}")
    close("ex 3: N = 4 coefficient vs 1/(4 pi^2)", b4, 1 / (4 * math.pi**2), 1e-15)
    close("ex 3: N = 1 reduces to 3/(16 pi^2)", float(course.phi4_beta_one_loop(1.0)), b1, 1e-15)
