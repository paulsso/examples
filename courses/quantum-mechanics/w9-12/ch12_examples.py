def chapter_12():
    from scipy import optimize

    def _near(label, got, want, tol, digits=7):
        check(f"{label}: got {got:.{digits}g}, expected {want:.{digits}g} (tol {tol:.2g})", abs(got - want) <= tol)

    # --- the exchange "force" in a box (L = 1, states n = 1 and 2) ------------
    x, h = course.grid(1200, 1.0, centered=False)
    pi2 = math.pi**2
    d_closed = 1 / 6 - 5 / (8 * pi2)                         # <x^2>_1 + <x^2>_2 - 2 <x>_1 <x>_2
    x12 = -16 / (9 * pi2)                                    # <1|x|2>
    closed = {"distinguishable": d_closed, "boson": d_closed - 2 * x12**2, "fermion": d_closed + 2 * x12**2}
    print("two particles in a box of width L = 1, states n = 1 and n = 2: <(x1 - x2)^2> / L^2")
    for kind in ("distinguishable", "boson", "fermion"):
        psi2 = course.two_particle_box_state(1, 2, x, kind)
        norm = np.sum(psi2**2) * h * h
        sep = course.mean_square_separation(psi2, x, h)
        print(f"  {kind:15s}: {sep:.6f}   rms separation {math.sqrt(sep):.4f} L   (norm {norm:.6f})")
        check_close(f"{kind}: <(x1-x2)^2> vs closed form (grid, h = 1/1201)", sep, closed[kind], 2e-6)
    print(f"  exchange term 2|<1|x|2>|^2 = 2 (16/(9 pi^2))^2 = {2 * x12**2:.6f}")
    psi_f = course.two_particle_box_state(1, 2, x, "fermion")
    check("fermions: psi(x, x) = 0 on the whole diagonal (Pauli)", np.abs(np.diag(psi_f)).max() < 1e-12)
    check("fermions: psi(x2, x1) = -psi(x1, x2)", np.allclose(psi_f.T, -psi_f, atol=1e-13))
    phis = [lambda t, n=n: course.box_orbital(n, t) for n in (1, 2, 3)]
    pts = [0.21, 0.47, 0.83]
    v = course.slater_determinant(phis, pts)
    check("Slater determinant: swapping two particles flips the sign",
          abs(course.slater_determinant(phis, [pts[1], pts[0], pts[2]]) + v) < 1e-14)
    check("Slater determinant with a repeated orbital vanishes",
          abs(course.slater_determinant([phis[0], phis[0], phis[2]], pts)) < 1e-14)

    # --- entanglement: Schmidt decomposition and the partial trace ------------
    print("entanglement of two-qubit states:")
    t = math.pi / 8
    states = {"product |0>|+>": course.kron(np.array([[1], [0]]), np.array([[1], [1]]) / math.sqrt(2)).ravel(),
              "cos(pi/8)|00> + sin(pi/8)|11>": np.array([math.cos(t), 0, 0, math.sin(t)], dtype=complex),
              "singlet": course.singlet_state()}
    expected_s = {"product |0>|+>": 0.0, "cos(pi/8)|00> + sin(pi/8)|11>": None, "singlet": 1.0}
    for name, psi in states.items():
        s, _, _ = course.schmidt_decomposition(psi, (2, 2))
        ent = course.entanglement_entropy(psi, (2, 2))
        rho_a = course.partial_trace(np.outer(psi, psi.conj()), (2, 2), keep=[0])
        lam = np.sort(np.linalg.eigvalsh(rho_a))[::-1]
        purity = np.trace(rho_a @ rho_a).real
        print(f"  {name:30s}: Schmidt s = {s[0]:.6f}, {s[1] + 0.0:.6f}; S = {ent + 0.0:.6f} bits; "
              f"Tr rho_A^2 = {purity:.6f}")
        check(f"{name}: s_k^2 = eigenvalues of the reduced density matrix (partial trace)",
              np.allclose(s**2, lam, atol=1e-13))
        if expected_s[name] is not None:
            check_close(f"{name}: entropy", ent, expected_s[name], 1e-12)
    c2 = math.cos(t) ** 2
    check_close("cos(pi/8)|00> + sin(pi/8)|11>: S = H2(cos^2(pi/8))",
                course.entanglement_entropy(states["cos(pi/8)|00> + sin(pi/8)|11>"], (2, 2)),
                -c2 * math.log2(c2) - (1 - c2) * math.log2(1 - c2), 1e-12)
    rho_singlet = course.partial_trace(np.outer(course.singlet_state(), course.singlet_state().conj()), (2, 2), [1])
    check("singlet: each spin alone is maximally mixed, rho = 1/2", np.allclose(rho_singlet, np.eye(2) / 2, atol=1e-15))

    # --- Bell: CHSH for the singlet vs local hidden variables -----------------
    sing = course.singlet_state()
    for th in (0.0, math.pi / 3, 2 * math.pi / 3):
        check_close(f"singlet E(0, {th:.4f}) = -cos(theta)", course.spin_correlation(sing, 0.0, th), -math.cos(th), 1e-14)
    angles = (0.0, math.pi / 2, math.pi / 4, 3 * math.pi / 4)
    s_q = course.chsh_value(sing, *angles)
    rng = np.random.default_rng(12)
    best = 0.0
    for _ in range(20):
        res = optimize.minimize(lambda a: -abs(course.chsh_value(sing, *a)), rng.uniform(0, math.pi, 4),
                                method="BFGS", options={"gtol": 1e-10})
        best = max(best, -res.fun)
    strategies = course.chsh_local_strategies()
    s_local = max(abs(sv) for _, sv in strategies)
    print(f"CHSH, singlet, a = 0, a' = pi/2, b = pi/4, b' = 3pi/4: S = {s_q:.6f}   |S| = 2 sqrt 2 = {2 * math.sqrt(2):.6f}")
    print(f"  max |S| over all measurement angles (20 seeded BFGS starts): {best:.6f}")
    print(f"  local deterministic strategies: {len(strategies)}, max |S| = {s_local}, "
          f"values taken: {sorted(set(sv for _, sv in strategies))}")
    check_close("|S| at the optimal angles = 2 sqrt 2", abs(s_q), 2 * math.sqrt(2), 1e-13)
    _near("Tsirelson: no angles do better than 2 sqrt 2", best, 2 * math.sqrt(2), 1e-8)
    check("local strategies: max |S| = 2 (S = A(B - B') + A'(B + B'), one bracket is 0)", s_local == 2)
    check("quantum violation: 2 sqrt 2 > 2", abs(s_q) > s_local)

    # --- where intuition fails: no signaling ---------------------------------
    print("no signaling: Bob's state after Alice measures along theta (outcome unknown to Bob)")
    worst = 0.0
    for th in (0.0, 1.0, math.pi / 2, 2.5):
        rho_b, probs, conds = course.bob_state_after_alice_measures(sing, th)
        zb = [course.expectation(course.SIGMA_Z, c).real for c in conds]
        dev = np.abs(rho_b - np.eye(2) / 2).max()
        worst = max(worst, dev)
        print(f"  theta = {th:.4f}: P(+-) = {probs[0]:.4f}, {probs[1]:.4f}; conditional <sigma_z>_B = "
              f"{round(zb[0], 6) + 0.0:+.4f}, {round(zb[1], 6) + 0.0:+.4f}; "
              f"max |rho_B - 1/2| {'< 1e-14' if dev < 1e-14 else f'= {dev:.1e}'}")
        check(f"theta = {th:.4f}: conditional <sigma_z>_B = -cos(theta) for Alice's +1 (to 1e-13)",
              abs(zb[0] + math.cos(th)) < 1e-13)
    check("rho_B = 1/2 for every choice of Alice's axis (deviation < 1e-14)", worst < 1e-14)

    exercise_answers()
    for kind in ("distinguishable", "boson", "fermion"):
        sep = course.mean_square_separation(course.two_particle_box_state(1, 3, x, kind), x, h)
        print(f"  Ex 1: states 1 and 3, {kind:15s}: {sep:.6f}")
        check_close(f"Ex 1: {kind}: 1/6 - 5/(9 pi^2) (no exchange term: <1|x|3> = 0)", sep, 1 / 6 - 5 / (9 * pi2), 2e-6)
    # Ex 3: Bell's own local model, A = sign cos(a - lam), B = -sign cos(b - lam)
    lam = 2 * math.pi * (np.arange(7200) + 0.5) / 7200
    e_lhv = lambda a, b: float(np.mean(-np.sign(np.cos(a - lam)) * np.sign(np.cos(b - lam))))
    a, a2, b, b2 = angles
    s_lhv = e_lhv(a, b) - e_lhv(a, b2) + e_lhv(a2, b) + e_lhv(a2, b2)
    print(f"  Ex 3: local model E(pi/4) = {e_lhv(0, math.pi / 4):+.4f}, S = {s_lhv:+.4f}")
    check_close("Ex 3: E(theta) = -1 + 2 theta/pi at theta = pi/4", e_lhv(0, math.pi / 4), -0.5, 1e-12)
    check_close("Ex 3: the local model reaches |S| = 2 and no more", abs(s_lhv), 2.0, 1e-12)
    e_fermi = sum(n**2 for n in (1, 2, 3))
    print(f"  Ex 4: three spinless fermions in a box: E = {e_fermi} E_1 (bosons: 3 E_1)")
    w = np.linalg.eigvalsh(course.fd_hamiltonian(np.zeros(400), 1 / 401))[:3]
    check_close("Ex 4: sum of the three lowest FD box levels / E_1 = 14", w.sum() / w[0], 14.0, 1e-3)
