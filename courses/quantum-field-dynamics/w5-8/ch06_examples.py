def chapter_6():
    def close(label, got, want, tol):
        # like check_close, but printed to 7 significant digits so the output is platform-independent
        check(f"{label}: got {got:.7g}, expected {want:.7g} (tol {tol:.2g})", abs(got - want) <= tol)

    from scipy import integrate

    b1 = 3 / (16 * math.pi**2)
    tl = course.phi4_landau_pole(1.0)
    tl_quad = integrate.quad(lambda lam: 1 / (b1 * lam**2), 1.0, np.inf)[0]   # t = ∫ dλ/β(λ)
    print(f"  Landau pole for lambda0 = 1: ln(mu_L/mu0) = {tl:.6f}, mu_L/mu0 = {math.exp(tl):.4e}")
    close("ln(mu_L/mu0) vs ∫_1^∞ dλ/β(λ) by quadrature", tl, tl_quad, 1e-8)
    close("ln(mu_L/mu0) vs 16 pi^2/3", tl, 16 * math.pi**2 / 3, 1e-12)

    ts = np.array([10.0, 30.0, 50.0, 52.0])
    num = course.phi4_flow_numeric(ts, 1.0)
    closed = course.phi4_running_coupling(ts, 1.0)
    print("  one-loop flow from lambda0 = 1: RK (DOP853) vs closed form")
    for t, a, c in zip(ts, num, closed):
        print(f"    t = {t:4.0f}: lambda = {a:.7g} (closed form {c:.7g})")
    check("RK flow matches the closed form to 1e-8 relative at all four times",
          bool(np.all(np.abs(num / closed - 1) < 1e-8)))

    # Callan–Symanzik: the fixed-order vertex at fixed q is μ-independent up to O(λ³)
    lam_mu, big_t = 0.5, 20.0            # λ(μ₀) and ln(q/μ₀)
    def gamma_of_t(t):
        lam_t = float(course.phi4_running_coupling(t, lam_mu))
        return float(course.phi4_fixed_order_vertex(math.exp(big_t - t), lam_t))
    h = 1e-4
    resid = (gamma_of_t(5 + h) - gamma_of_t(5 - h)) / (2 * h)
    lam5 = float(course.phi4_running_coupling(5.0, lam_mu))
    print(f"  Callan-Symanzik at mu = e^5 mu0, q = e^20 mu0: beta = {b1 * lam5**2:.6e}, "
          f"d Gamma4/d ln mu = {resid:.6e}")
    close("d Gamma4/d ln mu vs the O(lambda^3) remainder 2 b^2 lambda^3 ln(q/mu)",
                resid, 2 * b1**2 * lam5**3 * (big_t - 5), 1e-9)

    lead = float(course.phi4_fixed_order_vertex(math.exp(40.0), 1.0))
    improved = float(course.phi4_running_coupling(40.0, 1.0))
    print(f"  q/mu = e^40, lambda(mu) = 1: fixed order Gamma4 = {lead:.6f}, RG-improved lambda(q) = {improved:.6f}")
    close("RG-improved = geometric sum of the leading logs 1/(1 - b ln)", improved,
                1 / (1 - (lead - 1)), 1e-12)

    lam2 = 9 * 16 * math.pi**2 / 17
    from scipy import optimize
    zero = optimize.brentq(lambda x: float(course.phi4_beta_two_loop(x)), 10.0, 200.0, xtol=1e-12)
    at_pole = float(course.phi4_flow_numeric([tl], 1.0, beta=course.phi4_beta_two_loop)[0])
    print(f"  two-loop beta: nontrivial zero at lambda = {zero:.4f}; two-loop lambda(t = {tl:.2f}) = {at_pole:.4f}")
    close("two-loop zero vs 9 (16 pi^2)/17", zero, lam2, 1e-8)
    l50 = float(course.phi4_running_coupling(50.0, 1.0))
    frac = 1 - float(course.phi4_beta_two_loop(l50)) / float(course.phi4_beta_one_loop(l50))
    print(f"  at t = 50 (lambda = {l50:.2f}): |two-loop term| / one-loop term = {frac:.4f}")
    close("two-loop/one-loop ratio vs lambda/(9 (16 pi^2)/17)", frac, l50 / lam2, 1e-12)
    t_back = integrate.quad(lambda x: 1 / float(course.phi4_beta_two_loop(x)), 1.0, at_pole, epsrel=1e-12)[0]
    close("two-loop lambda(t_L): ∫_1^lambda dλ/β2 by quadrature returns t_L", t_back, tl, 1e-7)

    eps = 1.0
    fp = course.phi4_wilson_fisher_point(eps)
    _, ev = course.rg_stability_matrix(lambda g: course.phi4_beta_epsilon(g, eps), fp)
    print(f"  Wilson-Fisher point, eps = 1: u*/(16 pi^2) = {fp[1] / (16 * math.pi**2):.6f}, "
          f"stability eigenvalues {ev[0]:.6f}, {ev[1]:.6f}")
    check("beta_r and beta_u vanish at (r*, u*) (|beta| < 1e-10)",
          bool(np.all(np.abs(course.phi4_beta_epsilon(fp, eps)) < 1e-10)))
    close("relevant eigenvalue vs -(2 - eps/3)", ev[0], -(2 - eps / 3), 1e-7)
    close("irrelevant eigenvalue vs +eps", ev[1], eps, 1e-7)

    print("  coupling mass dimensions [g] = d - n(d-2)/2 - k:")
    table = [(2, 0, 4, 2), (4, 0, 4, 0), (6, 0, 4, -2), (4, 2, 4, -2), (4, 0, 3, 1), (6, 0, 3, 0), (3, 0, 6, 0)]
    for n, k, d, want in table:
        g = float(course.operator_coupling_dimension(n, k, d))
        print(f"    d = {d}, n = {n}, k = {k}: [g] = {g:g} ({course.operator_relevance(n, k, d)})")
        close(f"[g] for n = {n}, k = {k}, d = {d} vs power counting", g, want, 0)

    exercise_answers()
    t01 = course.phi4_landau_pole(0.1)
    print(f"  ex 1: lambda0 = 0.1: ln(mu_L/mu0) = {t01:.3f}, log10(mu_L/mu0) = {t01 / math.log(10):.1f}")
    close("ex 1: 10 x the lambda0 = 1 value", t01, 10 * tl, 1e-9)
    for n in (3, 4, 6):
        dc = 2 * n / (n - 2)
        close(f"ex 2: phi^{n} is marginal at d_c = 2n/(n-2) = {dc:g}",
                    float(course.operator_coupling_dimension(n, 0, dc)), 0.0, 1e-12)
    beta_eps = lambda x: -1.0 * x + b1 * x**2
    lam_ir = float(course.phi4_flow_numeric([-5.0], 1.0, beta=beta_eps)[0])
    x5 = b1 + (1 - b1) * math.exp(-5.0)
    print(f"  ex 3: eps = 1, lambda0 = 1, t = -5: lambda = {lam_ir:.6f} (fixed point {1 / b1:.6f})")
    close("ex 3: RK vs 1/(b + (1/lambda0 - b) e^{eps t})", lam_ir, 1 / x5, 1e-7)
