def chapter_10():
    print("  (a) T1 and T2 of a qubit: L1 = sqrt(1/T1) sigma_-, L2 = sqrt(gamma_phi/2) sigma_z")
    t1, gphi = 1.0, 0.3
    h0 = np.zeros((2, 2), dtype=complex)
    jumps = [math.sqrt(1 / t1) * course.SIGMA_MINUS, math.sqrt(gphi / 2) * course.SIGMA_Z]
    plus = np.full((2, 2), 0.5, dtype=complex)                    # |+⟩⟨+|
    excited = np.diag([0, 1]).astype(complex)
    times = np.linspace(0.1, 4.0, 40)
    pop = course.lindblad_evolve(excited, h0, jumps, times)[:, 1, 1].real
    coh = np.abs(course.lindblad_evolve(plus, h0, jumps, times)[:, 0, 1])
    t1_fit = -1 / np.polyfit(times, np.log(pop), 1)[0]
    t2_fit = -1 / np.polyfit(times, np.log(coh), 1)[0]
    print(f"  fitted T1 = {t1_fit:.6f}, T2 = {t2_fit:.6f}  (1/T2 = 1/(2 T1) + gamma_phi)")
    check_close("T1 fit", t1_fit, t1, 1e-9)
    check_close("T2 fit vs 1/(1/(2T1) + gamma_phi) = 1.25", t2_fit, 1 / (0.5 / t1 + gphi), 1e-9)
    rng = np.random.default_rng(10)
    d = 4
    a = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    hr = (a + course.dagger(a)) / 2
    ls = [0.5 * (rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) for _ in range(3)]
    psi = rng.normal(size=d) + 1j * rng.normal(size=d)
    psi /= np.linalg.norm(psi)
    traj = course.lindblad_evolve(np.outer(psi, psi.conj()), hr, ls, np.arange(1, 201) * 0.05)
    tr_err = max(abs(np.trace(r) - 1) for r in traj)
    herm_err = max(np.abs(r - course.dagger(r)).max() for r in traj)
    min_eig = min(np.linalg.eigvalsh((r + course.dagger(r)) / 2).min() for r in traj)
    print(f"  random 4-level model, 200 steps: max|Tr rho - 1| < 1e-12: {tr_err < 1e-12}, "
          f"min eigenvalue = {max(min_eig, 0.0):.4f}")
    check("trace preserved to 1e-12", tr_err < 1e-12)
    check("hermiticity preserved to 1e-12", herm_err < 1e-12)
    check("rho stays positive (min eigenvalue > -1e-12)", min_eig > -1e-12)
    sup = course.lindblad_superoperator(hr, ls)
    rho = traj[17]
    check("superoperator = direct right-hand side", np.allclose((sup @ rho.reshape(-1)).reshape(d, d),
                                                                  course.lindblad_rhs(rho, hr, ls), atol=1e-12))

    print("  (b) driven two-level atom: steady-state excited population (Gamma = 1)")
    for om, de in ((1.0, 0.0), (1.0, 1.0), (10.0, 0.0), (0.1, 0.0)):
        h, j = course.driven_two_level_ops(om, de, 1.0)
        ss = course.lindblad_steady_state(h, j)[1, 1].real
        closed = (om**2 / 4) / (de**2 + om**2 / 2 + 0.25)
        print(f"  Omega = {om:4.1f}, Delta = {de:3.1f}: rho_ee = {ss:.6f}")
        check_close(f"rho_ee vs (Omega^2/4)/(Delta^2 + Omega^2/2 + Gamma^2/4)", ss, closed, 1e-12)
    h, j = course.driven_two_level_ops(1.0, 0.0, 1.0)
    late = course.lindblad_evolve(np.diag([1, 0]).astype(complex), h, j, [40.0])[0][1, 1].real
    check_close("evolution from |0> reaches the steady state by t = 40", late, 1 / 3, 1e-12)

    print("  (c) a cat state (|a> + |-a>) in a cavity with energy decay rate gamma = 1")
    n_max, t = 24, 0.1
    a_op = course.cavity_annihilation(n_max)
    prop = course.lindblad_propagator(np.zeros((n_max, n_max)), [a_op], t)
    measured = {}
    for alpha in (1.0, 1.5, 2.0):
        cat = course.cavity_coherent_state(alpha, n_max) + course.cavity_coherent_state(-alpha, n_max)
        cat /= np.linalg.norm(cat)
        rho_t = (prop @ np.outer(cat, cat.conj()).reshape(-1)).reshape(n_max, n_max)
        c = course.cat_coherence(rho_t, alpha * math.exp(-t / 2))
        exact = math.exp(-2 * alpha**2 * (1 - math.exp(-t)))
        measured[alpha] = rate = -math.log(c) / t
        print(f"  alpha = {alpha}: coherence at t = 0.1: {c:.6f}, mean rate {rate:.4f}"
              f" ({rate / (2 * alpha**2):.4f} x 2|alpha|^2)")
        check_close(f"coherence vs exp(-2 alpha^2 (1 - e^-t)), alpha = {alpha}", c, exact, 1e-9)
    check_close("measured rate ratio alpha=2 : alpha=1 (separation^2 scaling)", measured[2.0] / measured[1.0], 4.0, 1e-8)

    exercise_answers()
    # 1. Stinespring dilation of amplitude damping
    p = 0.3
    u = np.eye(4, dtype=complex)                        # basis |s e⟩: 00, 01, 10, 11
    u[np.ix_([2, 1], [2, 1])] = [[math.sqrt(1 - p), -math.sqrt(p)], [math.sqrt(p), math.sqrt(1 - p)]]
    ks = course.kraus_from_unitary(u, np.array([1, 0]), 2, 2)
    ref = [np.array([[1, 0], [0, math.sqrt(1 - p)]]), np.array([[0, math.sqrt(p)], [0, 0]])]
    print(f"  ex1: K0 = diag(1, {ks[0][1, 1].real:.6f}), K1[0,1] = {ks[1][0, 1].real:.6f}")
    check("ex1 Kraus from the unitary = closed-form amplitude damping",
          all(np.allclose(k, r) for k, r in zip(ks, ref)))
    check("ex1 completeness sum K^dag K = I", np.allclose(sum(course.dagger(k) @ k for k in ks), np.eye(2)))
    check("ex1 matches the Lindblad decay over gamma t = -ln(1 - p)",
          np.allclose(course.apply_kraus(plus, ks),
                      course.lindblad_evolve(plus, h0, [course.SIGMA_MINUS], [-math.log(1 - p)])[0]))
    # 2. Choi matrices
    ev_ad = np.sort(np.linalg.eigvalsh(course.choi_matrix(lambda r: course.apply_kraus(r, ks), 2)))
    ev_tr = np.sort(np.linalg.eigvalsh(course.choi_matrix(lambda r: r.T, 2)))
    print("  ex2: Choi eigenvalues, amplitude damping:", " ".join(f"{x:.4f}" for x in np.round(ev_ad, 4) + 0.0),
          "| transpose:", " ".join(f"{x:.4f}" for x in ev_tr))
    check("ex2 amplitude damping Choi = {0, 0, p, 2 - p}", np.allclose(ev_ad, [0, 0, p, 2 - p], atol=1e-12))
    check("ex2 transpose Choi = SWAP, eigenvalues {-1, 1, 1, 1}", np.allclose(ev_tr, [-1, 1, 1, 1]))
    bell = np.array([1, 0, 0, 1]) / math.sqrt(2)
    pt = np.outer(bell, bell).reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    check_close("ex2 (I x T) on a Bell state: lowest eigenvalue", np.linalg.eigvalsh(pt)[0], -0.5, 1e-12)
    # 3. T2 <= 2 T1
    coh0 = np.abs(course.lindblad_evolve(plus, h0, [course.SIGMA_MINUS], times)[:, 0, 1])
    t2_pure = -1 / np.polyfit(times, np.log(coh0), 1)[0]
    print(f"  ex3: gamma_phi = 0 gives T2 = {t2_pure:.6f} T1")
    check_close("ex3 T2 = 2 T1 without pure dephasing", t2_pure, 2.0, 1e-9)
    # 4. saturation and power broadening
    h, j = course.driven_two_level_ops(1e3, 0.0, 1.0)
    sat = course.lindblad_steady_state(h, j)[1, 1].real
    peak = 1 / 3

    def excess(de):
        hh, jj = course.driven_two_level_ops(1.0, de, 1.0)
        return course.lindblad_steady_state(hh, jj)[1, 1].real - peak / 2
    from scipy.optimize import brentq
    fwhm = 2 * brentq(excess, 0.1, 5.0, xtol=1e-14)
    print(f"  ex4: Omega = 1000: rho_ee = {sat:.6f}; FWHM at Omega = Gamma: {fwhm:.6f} Gamma")
    check_close("ex4 saturation rho_ee -> 1/2", sat, 0.5, 1e-6)
    check_close("ex4 FWHM = Gamma sqrt(1 + 2 Omega^2/Gamma^2) = sqrt 3", fwhm, math.sqrt(3), 1e-9)
    # 5. thermal bath
    nbar = 0.5
    hth = np.zeros((2, 2), dtype=complex)
    jth = [math.sqrt(nbar + 1) * course.SIGMA_MINUS, math.sqrt(nbar) * course.dagger(course.SIGMA_MINUS)]
    pe = course.lindblad_steady_state(hth, jth)[1, 1].real
    rates = np.sort(-np.linalg.eigvals(course.lindblad_superoperator(hth, jth)).real)
    print(f"  ex5: nbar = 0.5: rho_ee = {pe:.6f}; decay rates", " ".join(f"{x:.4f}" for x in np.round(rates, 4) + 0.0))
    check_close("ex5 rho_ee = nbar/(2 nbar + 1)", pe, nbar / (2 * nbar + 1), 1e-12)
    check("ex5 rates {0, (2nbar+1)/2 twice, 2nbar+1}", np.allclose(rates, [0, 1, 1, 2], atol=1e-12))
    # 6. 1/e time of the alpha = 2 cat
    t_e = -math.log(1 - 1 / 8)
    cat = course.cavity_coherent_state(2.0, n_max) + course.cavity_coherent_state(-2.0, n_max)
    cat /= np.linalg.norm(cat)
    rho_e = course.lindblad_evolve(np.outer(cat, cat.conj()), np.zeros((n_max, n_max)), [a_op], [t_e])[0]
    c_e = course.cat_coherence(rho_e, 2.0 * math.exp(-t_e / 2))
    n_ratio = np.trace(rho_e @ course.dagger(a_op) @ a_op).real / np.trace(np.outer(cat, cat.conj()) @ course.dagger(a_op) @ a_op).real
    print(f"  ex6: t = {t_e:.5f}/gamma: coherence {c_e:.6f}, photon number kept {n_ratio:.4f}")
    check_close("ex6 coherence = 1/e", c_e, math.exp(-1), 1e-9)
    check_close("ex6 photon number fraction = e^-gamma t = 7/8", n_ratio, 7 / 8, 1e-9)
    # 7. Zeno
    surv = {n: course.zeno_survival(n) for n in (1, 10, 100)}
    print("  ex7: survival", ", ".join(f"N={n}: {s:.6f}" for n, s in surv.items()))
    for n, s in surv.items():
        check_close(f"ex7 N={n} vs cos^(2N)(pi/(2N))", round(s, 12), round(math.cos(math.pi / (2 * n)) ** (2 * n), 12), 1e-12)
    check_close("ex7 N=100 vs 1 - pi^2/(4N)", surv[100], 1 - math.pi**2 / 400, 5e-4)
    n99 = next(n for n in range(1, 1000) if course.zeno_survival(n) >= 0.99)
    print(f"  ex7: smallest N with survival >= 0.99: {n99}")
    check("ex7 N_99 = ceil of the closed-form solution",
          n99 == next(n for n in range(1, 1000) if math.cos(math.pi / (2 * n)) ** (2 * n) >= 0.99))
    check("ex7 N_99 near pi^2/(4 x 0.01) = 246.7", abs(n99 - math.pi**2 / 0.04) < 2)
    # 8. a negative rate
    z0 = np.diag([1, 0]).astype(complex)
    bad = course.lindblad_evolve(z0, h0, [course.SIGMA_X], [0.1], rates=[-1.0])[0]
    lo = np.linalg.eigvalsh(bad)[0]
    print(f"  ex8: rate -1 on sigma_x, t = 0.1: eigenvalues {lo:.6f}, {np.linalg.eigvalsh(bad)[1]:.6f}")
    check_close("ex8 lowest eigenvalue (1 - e^0.2)/2", lo, (1 - math.exp(0.2)) / 2, 1e-12)
    check_close("ex8 trace still 1", np.trace(bad).real, 1.0, 1e-12)
