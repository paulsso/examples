def chapter_10():
    def r8(x):  # 8 significant digits: printed values independent of platform rounding
        return float(f"{float(x):.8g}")
    from scipy import optimize

    mz, mb, mc, mtau = course.M_Z_GEV, course.M_BOTTOM_GEV, course.M_CHARM_GEV, course.M_TAU_GEV
    a_mz = course.ALPHA_S_MZ

    # --- β₀: closed form, from the Casimirs of Chapter 9, and its zero
    ca = course.quadratic_casimir(course.adjoint_generators(
        course.structure_constants(course.gell_mann_matrices() / 2)))
    tf = course.dynkin_index(course.gell_mann_matrices() / 2)
    print("beta0 = (11 C_A - 4 T_F n_f)/3 with C_A, T_F from the SU(3) matrices:")
    print("  " + ", ".join(f"n_f={nf}: {(11 * ca - 4 * tf * nf) / 3:.4f}" for nf in (3, 4, 5, 6)))
    check("course.qcd_beta0 = (11 C_A - 4 T_F n_f)/3 from the matrices, n_f = 0..6",
          all(abs(course.qcd_beta0(nf) - (11 * ca - 4 * tf * nf) / 3) < 1e-12 for nf in range(7)))
    nf_star = optimize.brentq(lambda x: float(course.qcd_beta0(x)), 0, 30)
    print(f"  beta0 = 0 at n_f = {nf_star:.6f}")
    check_close("asymptotic freedom lost at n_f = 33/2", r8(nf_star), 16.5, 1e-9)

    # --- running α_s(Q): one loop (ODE) against the closed form, piece by piece
    def one_loop_closed(q):
        inv = 1 / a_mz
        for lo, hi, nf in ((mb, mz, 5), (mc, mb, 4), (0, mc, 3)):
            top = min(hi, mz)
            bottom = max(lo, q)
            if bottom < top:
                inv -= (11 - 2 * nf / 3) / (2 * math.pi) * math.log(top / bottom)
        return 1 / inv

    def two_loop_implicit(q):
        # exact solution of the two-loop equation, segment by segment, by root finding
        a = a_mz / (4 * math.pi)
        for start, stop, nf in ((mz, max(q, mb), 5), (mb, max(q, mc), 4), (mc, q, 3)):
            if stop >= start:
                continue
            b0, b1 = 11 - 2 * nf / 3, 102 - 38 * nf / 3

            def g(x):
                return 1 / (b0 * x) + b1 / b0**2 * math.log(x / (b0 + b1 * x))
            target = g(a) + math.log(stop**2 / start**2)
            a = optimize.brentq(lambda x: g(x) - target, a, 1.0, xtol=1e-16, rtol=1e-15)
        return 4 * math.pi * a

    scales = [("M_Z", mz), ("m_b", mb), ("m_tau", mtau), ("m_c", mc), ("1 GeV", 1.0)]
    runs = {loops: [course.alpha_s_run(q, loops=loops) for _, q in scales] for loops in (1, 2, 3, 4)}
    print(f"alpha_s(Q) from alpha_s(M_Z) = {a_mz}, MS-bar, thresholds m_c = {mc}, m_b = {mb} GeV:")
    print("  Q         Q/GeV     1-loop   2-loop   3-loop   4-loop")
    for i, (name, q) in enumerate(scales):
        print(f"  {name:8s}  {q:8.4f}  " + "   ".join(f"{runs[l][i]:.4f}" for l in (1, 2, 3, 4)))
    check("1-loop ODE = closed form 1/α + (β₀/2π) ln(Q/Q') at every scale (1e-10)",
          all(abs(runs[1][i] - one_loop_closed(q)) < 1e-10 for i, (_, q) in enumerate(scales)))
    check("2-loop ODE = exact implicit 2-loop solution at every scale (1e-9)",
          all(abs(runs[2][i] - two_loop_implicit(q)) < 1e-9 for i, (_, q) in enumerate(scales)))
    a1, a4 = runs[1][2], runs[4][2]
    print(f"  at m_tau: 2-loop adds {runs[2][2] - a1:+.4f}, loops 3+4 add {a4 - runs[2][2]:+.4f}")
    check("4-loop α_s(m_τ) inside the range of τ-decay determinations, 0.31-0.33", 0.31 <= a4 <= 0.33)
    check("1-loop α_s(m_τ) is more than 10 % below the 4-loop value", a1 < 0.9 * a4)
    check("the 1-vs-4-loop gap grows toward low Q (perturbation theory degrades)",
          (runs[4][4] - runs[1][4]) > 2 * (runs[4][2] - runs[1][2]) > 0)

    # --- Λ_QCD and dimensional transmutation
    lam1 = course.lambda_qcd_one_loop(a_mz, mz, 5)
    lam2 = course.lambda_qcd_two_loop(a_mz, mz, 5)
    print(f"Lambda^(5): one loop {1e3 * lam1:.1f} MeV, two loop {1e3 * lam2:.1f} MeV")
    invariance = [course.lambda_qcd_one_loop(course.alpha_s_run(q), q, 5) for q in (10.0, 30.0, 91.1876, 150.0)]
    check("one-loop Λ⁽⁵⁾ is the same from α_s(Q) at Q = 10, 30, 91, 150 GeV (RG invariant)",
          max(invariance) - min(invariance) < 1e-12)
    check_close("one-loop Λ⁽⁵⁾ = M_Z exp(-6π/(23·0.118)) (GeV)", r8(lam1),
                r8(mz * math.exp(-2 * math.pi / ((23 / 3) * a_mz))), 1e-9)
    inv2 = [course.lambda_qcd_two_loop(course.alpha_s_run(q, loops=2), q, 5) for q in (10.0, 30.0, 150.0)]
    check("two-loop Λ⁽⁵⁾ is RG invariant under two-loop running (1e-9 GeV)",
          max(abs(x - lam2) for x in inv2) < 1e-9)
    lam3 = course.lambda_qcd_one_loop(runs[1][3], mc, 3)
    print(f"one-loop Lambda^(3) = {1e3 * lam3:.1f} MeV: the one-loop Landau pole of 3-flavour QCD")
    check_close("α_s(Q) = 4π/(β₀ ln(Q²/Λ²)) reproduces α_s(m_c) from Λ⁽³⁾",
                r8(4 * math.pi / (9 * math.log(mc**2 / lam3**2))), r8(runs[1][3]), 1e-9)

    # --- QED runs the other way
    dq = 1e-4
    slope_qed = (course.qed_inverse_alpha_leptonic(mz * math.exp(dq))
                 - course.qed_inverse_alpha_leptonic(mz * math.exp(-dq))) / (2 * dq)
    slope_qcd = (1 / course.alpha_s_one_loop(mz * math.exp(dq), a_mz, mz, 5)
                 - 1 / course.alpha_s_one_loop(mz * math.exp(-dq), a_mz, mz, 5)) / (2 * dq)
    inv_mz = float(course.qed_inverse_alpha_leptonic(mz))
    print(f"d(1/alpha)/d ln Q at M_Z: QED (3 leptons) {slope_qed:+.6f}, QCD (5 flavours) {slope_qcd:+.6f}")
    print(f"1/alpha(M_Z), leptons only, one loop = {inv_mz:.3f}  (1/alpha(0) = {1 / course.ALPHA:.6f})")
    check_close("QED slope = -(2/3π)·3 = -2/π", r8(slope_qed), r8(-2 / math.pi), 1e-6)
    check_close("QCD slope = +β₀/2π = 23/(6π)", r8(slope_qcd), r8(23 / (6 * math.pi)), 1e-6)
    want = 1 / course.ALPHA - 2 / (3 * math.pi) * sum(
        math.log(mz / (m / 1e3)) for m in (0.51099895069, 105.6583755, 1776.82))
    check_close("1/α(M_Z) leptonic, against PDG lepton masses", r8(inv_mz), r8(want), 1e-3)

    exercise_answers()
    # Ex 1: SU(N) with n_f fundamental flavours loses asymptotic freedom at n_f = 11N/2.
    for n in (2, 4):
        root = optimize.brentq(lambda x: float(course.qcd_beta0(x, n_c=n)), 0, 60)
        check_close(f"Ex1 SU({n}): β₀ = 0 at n_f = 11N/2", r8(root), 11 * n / 2, 1e-9)
    # Ex 2: Banks–Zaks: β₁ = 0 at n_f = 153/19; the IR fixed point at n_f = 16.
    b0, b1, _, _ = course.qcd_beta_coefficients(16)
    nf_b1 = optimize.brentq(lambda x: course.qcd_beta_coefficients(x)[1], 0, 16)
    a_star = 4 * math.pi * (-b0 / b1)
    print(f"  Ex2 beta1 = 0 at n_f = {nf_b1:.4f}; n_f = 16: alpha* = -4 pi beta0/beta1 = {a_star:.5f}")
    check_close("Ex2 β₁ = 0 at n_f = 153/19", r8(nf_b1), r8(153 / 19), 1e-6)
    check_close("Ex2 α* at n_f = 16 = 4π(1/3)/(302/3)", r8(a_star), r8(4 * math.pi / 302), 1e-9)
    # Ex 3: where one-loop 3-flavour α_s reaches 1: Q = Λ⁽³⁾ e^{2π/β₀}.
    q1 = optimize.brentq(lambda q: course.alpha_s_one_loop(q, runs[1][3], mc, 3) - 1.0, lam3 * 1.01, mc)
    print(f"  Ex3 one-loop alpha_s = 1 at Q = {q1:.4f} GeV")
    check_close("Ex3 Q(α_s = 1) = Λ⁽³⁾ exp(2π/9)", r8(q1), r8(lam3 * math.exp(2 * math.pi / 9)), 1e-7)
    # Ex 4: one-loop QED Landau pole with the three charged leptons:
    # ln μ = [3π/(2α) + ln(m_e m_μ m_τ)]/3.
    l10 = optimize.brentq(lambda t: float(course.qed_inverse_alpha_leptonic(10.0**t)), 1, 300, xtol=1e-12)
    want4 = (3 * math.pi / (2 * course.ALPHA)
             + math.log(course.M_E_GEV * course.M_MU_GEV * course.M_TAU_GEV)) / 3 / math.log(10)
    print(f"  Ex4 one-loop QED Landau pole (3 leptons): mu = 10^{l10:.2f} GeV")
    check_close("Ex4 log10(μ/GeV) = [3π/2α + ln(m_e m_μ m_τ)]/(3 ln 10)", r8(l10), r8(want4), 1e-5)
