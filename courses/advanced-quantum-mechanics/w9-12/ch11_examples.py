def chapter_11():
    H, S, T = course.GATE_H, course.GATE_S, course.GATE_T
    X, Z = course.SIGMA_X, course.SIGMA_Z

    print("  (a) teleportation of 1000 random qubit states (seed 11)")
    rng = np.random.default_rng(11)
    fids, probs = [], []
    for _ in range(1000):
        psi = rng.normal(size=2) + 1j * rng.normal(size=2)
        psi /= np.linalg.norm(psi)
        for m0, m1, p, bob in course.teleport(psi):
            fids.append(abs(np.vdot(psi, bob)) ** 2)
            probs.append(p)
    print(f"  4000 outcomes: min fidelity {min(fids):.12f}, outcome probabilities in "
          f"[{min(probs):.12f}, {max(probs):.12f}]")
    check("fidelity 1 for every state and outcome (to 1e-12)", min(fids) > 1 - 1e-12)
    check("every outcome has probability 1/4 (to 1e-12)", max(abs(p - 0.25) for p in probs) < 1e-12)

    print("  (b) Grover search, N = 1024, one marked item: simulation vs sin^2((2k+1) theta)")
    n, marked = 10, 377
    theta = math.asin(1 / 32)
    k_opt = course.grover_optimal_iterations(1024)
    print(f"  optimal iterations floor(pi/(4 theta)) = {k_opt}; floor(pi sqrt(N)/4) = {math.floor(math.pi * 32 / 4)}")
    check("k_opt = 25", k_opt == 25 and math.floor(math.pi * 32 / 4) == 25)
    for k in (1, 6, 12, 25, 37, 50):
        p = course.grover_success(n, marked, k)
        print(f"  k = {k:2d}: p = {p:.6f}")
        check_close(f"k = {k} vs sin^2((2k+1) theta)", p, math.sin((2 * k + 1) * theta) ** 2, 1e-12)
    pk = [course.grover_success(n, marked, k) for k in range(0, 51)]
    check("k = 25 maximizes p over k = 0..50", int(np.argmax(pk)) == 25)

    print("  (c) the QFT circuit vs the DFT matrix")
    for nq in (1, 2, 3, 4, 5, 6):
        gates = course.qft_circuit(nq)
        u = course.circuit_unitary(gates, nq)
        dft = np.fft.ifft(np.eye(2**nq), axis=0) * math.sqrt(2**nq)   # e^{+2πi jk/N}/√N
        err = np.abs(u - dft).max()
        unit = np.abs(u.conj().T @ u - np.eye(2**nq)).max()
        print(f"  n = {nq}: {len(gates):2d} gates (H and controlled phases {nq * (nq + 1) // 2}, swaps {nq // 2})")
        check(f"n = {nq}: circuit = sqrt(N) ifft to 1e-12, unitary", err < 1e-12 and unit < 1e-12)
        check(f"n = {nq}: qft_matrix = sqrt(N) ifft", np.abs(course.qft_matrix(nq) - dft).max() < 1e-12)
        check(f"n = {nq}: gate count n(n+1)/2 + floor(n/2)", len(gates) == nq * (nq + 1) // 2 + nq // 2)

    exercise_answers()
    # 1. identities
    cnot_from_cz = np.kron(np.eye(2), H) @ course.GATE_CZ @ np.kron(np.eye(2), H)
    ids = {"HXH = Z": np.allclose(H @ X @ H, Z), "HZH = X": np.allclose(H @ Z @ H, X),
           "T^2 = S": np.allclose(T @ T, S), "S^2 = Z": np.allclose(S @ S, Z),
           "CNOT = (I x H) CZ (I x H)": np.allclose(cnot_from_cz, course.GATE_CNOT),
           "CNOT (X x I) CNOT = X x X": np.allclose(course.GATE_CNOT @ np.kron(X, np.eye(2)) @ course.GATE_CNOT,
                                                    np.kron(X, X)),
           "CNOT (I x Z) CNOT = Z x Z": np.allclose(course.GATE_CNOT @ np.kron(np.eye(2), Z) @ course.GATE_CNOT,
                                                    np.kron(Z, Z))}
    for name, ok in ids.items():
        check(f"ex1 {name}", ok)
    # 2. cloning with CNOT
    plus = np.array([1, 1], dtype=complex) / math.sqrt(2)
    out = course.GATE_CNOT @ np.kron(plus, [1, 0])
    f_plus = abs(np.vdot(np.kron(plus, plus), out)) ** 2
    zq, wq = np.polynomial.legendre.leggauss(8)
    phis = 2 * math.pi * np.arange(16) / 16
    avg = 0.0
    for z, w in zip(zq, wq):
        for ph in phis:
            th = math.acos(z)
            psi = np.array([math.cos(th / 2), np.exp(1j * ph) * math.sin(th / 2)])
            avg += w / 2 / 16 * abs(np.vdot(np.kron(psi, psi), course.GATE_CNOT @ np.kron(psi, [1, 0]))) ** 2
    print(f"  ex2: CNOT 'clone' of |+>: fidelity {f_plus:.6f}; Bloch-sphere average {avg:.6f}")
    check_close("ex2 fidelity for |+> = 1/2", f_plus, 0.5, 1e-12)
    check_close("ex2 average of c^6 + s^6 over the sphere = 1/2", avg, 0.5, 1e-12)
    # 3. universality angle
    u = T @ H @ T @ H
    u = u / np.sqrt(np.linalg.det(u))
    half = np.angle(np.linalg.eigvals(u))
    ang = 2 * abs(half[0])
    print(f"  ex3: T(HTH) is a rotation by {ang:.6f} rad = {ang / math.pi:.6f} pi")
    check_close("ex3 cos(theta/2) = cos^2(pi/8)", math.cos(ang / 2), math.cos(math.pi / 8) ** 2, 1e-12)
    # 4. teleportation without the classical bits; measure-and-prepare
    avg_nc, avg_mp = 0.0, 0.0
    for z, w in zip(zq, wq):
        for ph in phis:
            th = math.acos(z)
            psi = np.array([math.cos(th / 2), np.exp(1j * ph) * math.sin(th / 2)])
            raw = [(p, np.linalg.matrix_power(X, m1) @ np.linalg.matrix_power(Z, m0) @ b)
                   for m0, m1, p, b in course.teleport(psi)]          # undo Bob's correction
            rho_bob = sum(p * np.outer(b, b.conj()) for p, b in raw)
            avg_nc += w / 32 * np.vdot(psi, rho_bob @ psi).real
            avg_mp += w / 32 * (math.cos(th / 2) ** 4 + math.sin(th / 2) ** 4)
    print(f"  ex4: no classical bits: average fidelity {avg_nc:.6f}; Z measure-and-prepare {avg_mp:.6f}")
    check_close("ex4 uncorrected Bob state = I/2: fidelity 1/2", avg_nc, 0.5, 1e-12)
    check_close("ex4 measure-and-prepare fidelity 2/3", avg_mp, 2 / 3, 1e-12)
    # 5. superdense coding
    pmat = course.superdense_probabilities()
    check("ex5 Bob decodes each 2-bit message with certainty", np.allclose(pmat, np.eye(4), atol=1e-12))
    # 6. Deutsch–Jozsa, n = 3
    const = course.deutsch_jozsa_zero_probability([1] * 8)
    bal = [course.deutsch_jozsa_zero_probability(f) for f in
           ([0, 1, 0, 1, 0, 1, 0, 1], [0, 0, 1, 1, 1, 1, 0, 0], [1, 0, 0, 1, 0, 1, 1, 0])]
    print(f"  ex6: P(000) constant {const:.6f}, balanced {max(bal):.6f}; classical worst case {2**2 + 1} queries")
    check_close("ex6 constant f: P(000) = 1", const, 1.0, 1e-12)
    check_close("ex6 balanced f: P(000) = 0", round(max(bal), 12), 0.0, 1e-12)
    # 7. Grover variants
    p4 = course.grover_success(2, 3, 1)
    th4 = math.asin(math.sqrt(4 / 1024))
    k4 = course.grover_optimal_iterations(1024, 4)
    p_m4 = course.grover_success(10, [3, 100, 555, 1000], k4)
    print(f"  ex7: N = 4, one iteration: p = {p4:.6f}; N = 1024, M = 4: k = {k4}, p = {p_m4:.6f}")
    check_close("ex7 N = 4: p = sin^2(3 pi/6) = 1", p4, 1.0, 1e-12)
    check("ex7 M = 4: k = floor(pi/(4 asin(1/16))) = 12", k4 == math.floor(math.pi / (4 * th4)) == 12)
    check_close("ex7 M = 4: p = sin^2(25 theta)", p_m4, math.sin(25 * th4) ** 2, 1e-12)
    # 8. QFT of a periodic state
    nq, r = 4, 4
    per = np.zeros(16, dtype=complex)
    per[::r] = 0.5
    probs_q = np.abs(course.qft_matrix(nq) @ per) ** 2
    peaks = np.nonzero(probs_q > 1e-12)[0]
    print(f"  ex8: QFT of the period-4 state on 4 qubits: peaks at {[int(x) for x in peaks]}, each p = {probs_q[peaks[0]]:.6f}")
    check("ex8 peaks at multiples of N/r = 4", [int(x) for x in peaks] == [0, 4, 8, 12])
    check("ex8 each peak 1/r", np.allclose(probs_q[peaks], 0.25, atol=1e-12))
