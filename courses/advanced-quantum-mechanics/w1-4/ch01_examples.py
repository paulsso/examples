def chapter_1():
    ln2 = math.log(2)

    def tiny(x):  # roundoff-level numbers depend on the BLAS: print a bound
        return "< 1e-14" if x < 1e-14 else f"{x:.1e}"

    # --- the singlet: reduced state, purity, entropy, Schmidt form
    psi = course.two_qubit_singlet()
    rho = course.pure_density_matrix(psi)
    rho_a = course.partial_trace(rho, [2, 2], keep=[0])
    s, _, _ = course.schmidt_decomposition(psi, (2, 2))
    print(f"singlet: Tr rho^2 = {course.purity(rho):.6f}, reduced state diag = "
          f"{np.real(np.diag(rho_a)).round(6).tolist()}, off-diagonal |.| {tiny(abs(rho_a[0, 1]))}")
    print(f"  reduced purity {course.purity(rho_a):.6f}, S(rho_A) = {course.von_neumann_entropy(rho_a):.6f} nats"
          f" = {course.von_neumann_entropy(rho_a, base=2):.6f} bit, Schmidt coefficients {s.round(8).tolist()}")
    check("reduced state of the singlet is I/2", np.allclose(rho_a, np.eye(2) / 2, atol=1e-15))
    check_close("S(rho_A) = ln 2", course.von_neumann_entropy(rho_a), ln2, 1e-12)
    check_close("Schmidt coefficients 1/sqrt 2", s[0], 1 / math.sqrt(2), 1e-12)

    # --- two ensembles, one density operator; mixture vs superposition
    zero, one = np.array([1, 0], complex), np.array([0, 1], complex)
    a = math.sqrt(3) / 2 * zero + 0.5 * one
    b = math.sqrt(3) / 2 * zero - 0.5 * one
    rho1 = course.ensemble_density_matrix([0.75, 0.25], [zero, one])
    rho2 = course.ensemble_density_matrix([0.5, 0.5], [a, b])
    print(f"ensembles {{|0>:3/4, |1>:1/4}} and {{|a>,|b>: 1/2 each}}: max |rho1 - rho2| "
          f"{tiny(np.max(np.abs(rho1 - rho2)))}")
    check("both ensembles give diag(3/4, 1/4)", np.allclose(rho1, rho2, atol=1e-15)
          and np.allclose(rho1, np.diag([0.75, 0.25]), atol=1e-15))
    plus = (zero + one) / math.sqrt(2)
    sx_mix = course.expectation(course.SIGMA_X, np.eye(2) / 2).real
    sx_sup = course.expectation(course.SIGMA_X, plus).real
    print(f"<sigma_x>: mixture of |0>,|1> {sx_mix:.6f}, superposition |+> {sx_sup:.6f}")
    check("mixture gives <sigma_x> = 0, superposition 1", abs(sx_mix) < 1e-15 and abs(sx_sup - 1) < 1e-15)

    # --- purification
    big = course.purify(np.diag([0.75, 0.25]))
    back = course.partial_trace(course.pure_density_matrix(big), [2, 2], keep=[0])
    check("purification traces back to diag(3/4, 1/4)", np.allclose(back, np.diag([0.75, 0.25]), atol=1e-15))

    # --- trine POVM and its Naimark dilation
    povm = course.trine_povm()
    v = course.naimark_isometry(povm)
    u = course.complete_to_unitary(v)
    p_povm = course.povm_probabilities(povm, zero)
    p_proj = np.abs(u @ np.concatenate([zero, [0]])) ** 2
    print(f"trine POVM: |sum E_k - I| {tiny(np.max(np.abs(sum(povm) - np.eye(2))))}, "
          f"V is {v.shape[0]}x{v.shape[1]}, |V^dag V - I| {tiny(np.max(np.abs(v.conj().T @ v - np.eye(2))))}, "
          f"|U^dag U - I| {tiny(np.max(np.abs(u.conj().T @ u - np.eye(3))))}")
    print(f"  input |0>: POVM probabilities {p_povm.round(6).tolist()}, "
          f"projective on U(|0>,0) {p_proj.round(6).tolist()}")
    check("trine POVM is complete", np.allclose(sum(povm), np.eye(2), atol=1e-14))
    check("Naimark V is an isometry and U unitary", np.allclose(v.conj().T @ v, np.eye(2), atol=1e-14)
          and np.allclose(u.conj().T @ u, np.eye(3), atol=1e-14))
    check("probabilities (2/3, 1/6, 1/6) both ways", np.allclose(p_povm, [2 / 3, 1 / 6, 1 / 6], atol=1e-14)
          and np.allclose(p_proj, [2 / 3, 1 / 6, 1 / 6], atol=1e-14))

    exercise_answers()
    # 1. Bloch vector (0.3, 0, 0.4)
    r = np.array([0.3, 0.0, 0.4])
    rq = course.density_from_bloch(r)
    lam = np.array([(1 + 0.5) / 2, (1 - 0.5) / 2])
    s_closed = float(-np.sum(lam * np.log(lam)))
    print(f"  1. purity {course.purity(rq):.6f}, eigenvalues {np.sort(np.linalg.eigvalsh(rq))[::-1].round(6).tolist()}, "
          f"S = {course.von_neumann_entropy(rq):.7f} nats")
    check_close("ex1 purity (1+|r|^2)/2", course.purity(rq), (1 + 0.25) / 2, 1e-14)
    check_close("ex1 entropy", course.von_neumann_entropy(rq), s_closed, 1e-13)
    check_close("ex1 entropy = 0.5623351", s_closed, 0.5623351, 5e-8)
    check("ex1 Bloch vector recovered", np.allclose(course.bloch_vector(rq), r, atol=1e-15))
    check("ex1 eigenvalues (1 +- |r|)/2", np.allclose(np.sort(np.linalg.eigvalsh(rq)), [0.25, 0.75], atol=1e-14))
    # 2. overlap of the two ensemble members
    ov = np.vdot(a, b).real
    print(f"  2. <a|b> = {ov:.6f}")
    check_close("ex2 <a|b> = 3/4 - 1/4", ov, 0.5, 1e-15)
    # 3. (|00> + |01> + |10>)/sqrt 3
    psi3 = np.array([1, 1, 1, 0], complex) / math.sqrt(3)
    s3, _, _ = course.schmidt_decomposition(psi3, (2, 2))
    phi = (1 + math.sqrt(5)) / 2
    l3 = np.array([(3 + math.sqrt(5)) / 6, (3 - math.sqrt(5)) / 6])
    e3 = course.entanglement_entropy(psi3, (2, 2))
    print(f"  3. Schmidt coefficients {s3.round(7).tolist()}, lambda = {(s3**2).round(7).tolist()}, "
          f"S = {e3:.7f} nats")
    check_close("ex3 s1 = phi/sqrt 3", s3[0], phi / math.sqrt(3), 1e-14)
    check_close("ex3 s2 = 1/(phi sqrt 3)", s3[1], 1 / (phi * math.sqrt(3)), 1e-14)
    check_close("ex3 entropy from (3 +- sqrt5)/6", e3, float(-np.sum(l3 * np.log(l3))), 1e-13)
    check_close("ex3 entropy = reduced-state entropy",
                course.von_neumann_entropy(course.partial_trace(course.pure_density_matrix(psi3), [2, 2], [0])),
                e3, 1e-13)
    # 4. two purifications related by a Hadamard on the ancilla
    p1 = np.kron(zero, zero) * math.sqrt(0.75) + np.kron(one, one) * 0.5
    p2 = (np.kron(a, zero) + np.kron(b, one)) / math.sqrt(2)
    had = np.array([[1, 1], [1, -1]]) / math.sqrt(2)
    print(f"  4. |(I x H) Psi1 - Psi2| {tiny(np.linalg.norm(course.kron(np.eye(2), had) @ p1 - p2))}")
    check("ex4 purifications related by I x H", np.allclose(course.kron(np.eye(2), had) @ p1, p2, atol=1e-15))
    # 5. trine POVM on |+>
    p5 = course.povm_probabilities(povm, plus)
    th = 2 * np.pi * np.arange(3) / 3
    print(f"  5. trine POVM on |+>: {p5.round(6).tolist()}")
    check("ex5 p_k = (1 + sin theta_k)/3", np.allclose(p5, (1 + np.sin(th)) / 3, atol=1e-14))
    # 6. accessible information of the trine ensemble
    trines = course.trine_states()
    i_trine = course.povm_mutual_information([1 / 3] * 3, trines, povm)
    i_anti = course.povm_mutual_information([1 / 3] * 3, trines, course.trine_povm(anti=True))
    rho_avg = course.ensemble_density_matrix([1 / 3] * 3, trines)
    chi = course.von_neumann_entropy(rho_avg, base=2)
    print(f"  6. I(trine POVM) = {i_trine:.7f} bit, I(anti-trine) = {i_anti:.7f} bit, Holevo chi = {chi:.7f} bit")
    check_close("ex6 trine POVM gives 1/3 bit", i_trine, 1 / 3, 1e-12)
    check_close("ex6 anti-trine gives log2(3/2)", i_anti, math.log2(1.5), 1e-12)
    check_close("ex6 Holevo chi = S(I/2) = 1 bit", chi, 1.0, 1e-12)
    # 7. Werner state
    w = course.werner_state(0.5)
    pt_min = np.min(np.linalg.eigvalsh(course.partial_transpose(w, (2, 2))))
    print(f"  7. Werner p = 1/2: purity {course.purity(w):.6f}, min eigenvalue of rho^T_B {pt_min:.6f}")
    check_close("ex7 purity (1 + 3p^2)/4", course.purity(w), (1 + 3 * 0.25) / 4, 1e-14)
    check_close("ex7 min eigenvalue (1 - 3p)/4", pt_min, (1 - 1.5) / 4, 1e-14)
    check("ex7 spectra: rho_W {(1+3p)/4, (1-p)/4 x3}, rho_W^T_B {(1-3p)/4, (1+p)/4 x3}",
          np.allclose(np.linalg.eigvalsh(w), [0.125, 0.125, 0.125, 0.625], atol=1e-14)
          and np.allclose(np.linalg.eigvalsh(course.partial_transpose(w, (2, 2))), [-0.125, 0.375, 0.375, 0.375],
                          atol=1e-14))
    edge = [np.min(np.linalg.eigvalsh(course.partial_transpose(course.werner_state(p), (2, 2))))
            for p in (1 / 3 - 1e-6, 1 / 3 + 1e-6)]
    check("ex7 partial transpose turns negative at p = 1/3", edge[0] > 0 > edge[1])
    check("ex7 Werner states are density matrices", all(course.is_density_matrix(course.werner_state(p))
                                                         for p in (0.0, 0.5, 1.0)))
