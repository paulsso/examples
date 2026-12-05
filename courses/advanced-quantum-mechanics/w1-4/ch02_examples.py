def chapter_2():
    rng = np.random.default_rng(2)
    half = course.time_reversal_unitary(0.5)
    print(f"spin 1/2: U = -i sigma_y = {(np.real(half).round(12) + 0.0).tolist()}, "
          f"Theta^2 = U U* = {(np.real(np.diag(half @ half.conj())).round(12) + 0.0).tolist()}")
    check("Theta = -i sigma_y K for spin 1/2", np.allclose(half, -1j * course.SIGMA_Y, atol=1e-14))

    # --- Kramers: random Theta-invariant Hamiltonians
    systems = [
        ("spin 1/2 x 3 orbitals", course.kron(np.eye(3), half), -1),
        ("spin 3/2", course.time_reversal_unitary(1.5), -1),
        ("three spins 1/2", course.time_reversal_unitary(0.5, 0.5, 0.5), -1),
        ("spin 1 x 2 orbitals", course.kron(np.eye(2), course.time_reversal_unitary(1)), +1),
        ("two spins 1/2", course.time_reversal_unitary(0.5, 0.5), +1),
        ("spin 1", course.time_reversal_unitary(1), +1),
    ]
    samples = 200
    print(f"random Theta-invariant Hamiltonians, {samples} each (seed 2):")
    for name, u, sign in systems:
        theta2 = u @ u.conj()
        split, gap, inv = 0.0, np.inf, 0.0
        for _ in range(samples):
            h = course.random_time_reversal_invariant_hamiltonian(u, rng)
            inv = max(inv, np.max(np.abs(course.time_reverse_operator(u, h) - h)))
            e = np.linalg.eigvalsh(h)
            split = max(split, np.max(np.abs(course.kramers_pair_splittings(e)))) if e.size % 2 == 0 else split
            gap = min(gap, np.min(np.diff(e)))
        dim = u.shape[0]
        if sign < 0:
            print(f"  {name:22s} dim {dim}, Theta^2 = -1: largest pair splitting "
                  f"{'< 1e-12' if split < 1e-12 else f'{split:.2e}'} -> {dim // 2} Kramers doublets")
            check(f"{name}: Theta^2 = -1 and every level doubly degenerate",
                  np.allclose(theta2, -np.eye(dim), atol=1e-12) and split < 1e-12 and inv < 1e-13)
        else:
            print(f"  {name:22s} dim {dim}, Theta^2 = +1: smallest level spacing {gap:.3g} -> no degeneracy")
            check(f"{name}: Theta^2 = +1 and spectra nondegenerate",
                  np.allclose(theta2, np.eye(dim), atol=1e-12) and gap > 1e-4 and inv < 1e-13)

    # --- where it fails: Theta is not the matrix -i sigma_y
    lam = np.linalg.eigvals(half)
    vs = rng.normal(size=(1000, 2)) + 1j * rng.normal(size=(1000, 2))
    overlaps = [abs(np.vdot(v, course.apply_antiunitary(half, v))) / np.vdot(v, v).real for v in vs]
    print(f"matrix -i sigma_y has eigenvalues {sorted(np.round(lam.imag, 12).tolist())} (times i), "
          f"yet max |<v|Theta v>|/<v|v> over 1000 random v: {'< 1e-15' if max(overlaps) < 1e-15 else max(overlaps)}")
    check("eigenvalues of the matrix U are +-i", np.allclose(sorted(lam.imag), [-1, 1], atol=1e-14))
    check("Theta v is orthogonal to v for every spin-1/2 v (no eigenvectors)", max(overlaps) < 1e-15)

    exercise_answers()
    # 1. rotation by 2 pi
    r2pi = {j: np.real(np.diag(course.rotation_operator(j, (1, 2, 3), 2 * np.pi))).mean() for j in (0.5, 1, 1.5, 2)}
    print("  1. R(2 pi) = " + ", ".join(f"{v:+.6f} (j={j:g})" for j, v in r2pi.items()))
    check("ex1 R(2 pi) = (-1)^(2j)", all(np.allclose(course.rotation_operator(j, (1, 2, 3), 2 * np.pi),
                                                    (-1) ** int(2 * j) * np.eye(int(2 * j) + 1), atol=1e-12)
                                        for j in r2pi))
    # 2. Theta^2 = (-1)^(2j)
    t2 = {}
    for j in (0.5, 1, 1.5, 2):
        u = course.time_reversal_unitary(j)
        t2[j] = np.real(np.diag(u @ u.conj())).mean()
        _, jy, _ = course.angular_momentum_matrices(j)
        check(f"ex2 Theta^2 = exp(-2 pi i J_y) = (-1)^(2j) for j = {j:g}",
              np.allclose(u @ u.conj(), (-1) ** int(2 * j) * np.eye(int(2 * j) + 1), atol=1e-12)
              and np.allclose(np.imag(u), 0, atol=1e-12) and np.allclose(np.real(jy), 0))
    print("  2. Theta^2 = " + ", ".join(f"{v:+.6f} (j={j:g})" for j, v in t2.items()))
    # 3. Theta sigma Theta^-1 = -sigma; T-invariant 2x2 H is a constant
    flips = [np.allclose(course.time_reverse_operator(half, s), -s, atol=1e-14) for s in course.PAULI]
    h2 = course.random_time_reversal_invariant_hamiltonian(half, rng)
    print(f"  3. Theta sigma_k Theta^-1 = -sigma_k: {flips}; random invariant 2x2 H: "
          f"off-diagonal {'< 1e-15' if abs(h2[0, 1]) < 1e-15 else abs(h2[0, 1])}, "
          f"H11 - H22 {'< 1e-15' if abs(h2[0, 0] - h2[1, 1]) < 1e-15 else abs(h2[0, 0] - h2[1, 1])}")
    check("ex3 sigma is T-odd", all(flips))
    check("ex3 invariant spin-1/2 H is c I", abs(h2[0, 1]) < 1e-15 and abs(h2[0, 0] - h2[1, 1]) < 1e-15)
    # 4. parity selection rule on a grid (oscillator, hbar = m = omega = 1)
    x, hx = course.grid(1200, 24.0)
    _, psi = course.eigenstates(course.fd_hamiltonian(x**2 / 2, hx), k=3, h=hx)
    psi = psi * np.sign(psi[np.argmax(np.abs(psi), axis=0), range(3)])
    x01 = abs(np.sum(psi[:, 0] * x * psi[:, 1]) * hx)
    x02 = abs(np.sum(psi[:, 0] * x * psi[:, 2]) * hx)
    xx02 = abs(np.sum(psi[:, 0] * x**2 * psi[:, 2]) * hx)
    print(f"  4. grid oscillator: |<0|x|1>| = {x01:.6f}, |<0|x|2>| {'< 1e-10' if x02 < 1e-10 else x02}, "
          f"|<0|x^2|2>| = {xx02:.6f}")
    check_close("ex4 <0|x|1> = 1/sqrt 2", x01, 1 / math.sqrt(2), 1e-4)
    check("ex4 <0|x|2> = 0 by parity", x02 < 1e-10)
    check_close("ex4 <0|x^2|2> = 1/sqrt 2", xx02, 1 / math.sqrt(2), 1e-4)
    # 5. Heisenberg dimer
    hd = course.heisenberg_dimer(1.0)
    stot = [course.kron(s, np.eye(2)) / 2 + course.kron(np.eye(2), s) / 2 for s in course.PAULI]
    ed = np.linalg.eigvalsh(hd)
    print(f"  5. J S1.S2 (J = 1): eigenvalues {(np.round(ed, 6) + 0.0).tolist()}; "
          f"max |[H, S_tot]| {'< 1e-15' if max(np.max(np.abs(course.commutator(hd, s))) for s in stot) < 1e-15 else 'large'}")
    check("ex5 [H, S_tot] = 0", all(np.allclose(course.commutator(hd, s), 0, atol=1e-15) for s in stot))
    check("ex5 eigenvalues [S(S+1) - 3/2]/2: -3/4 once, 1/4 thrice",
          np.allclose(ed, [-0.75, 0.25, 0.25, 0.25], atol=1e-14))
    # 6. spin-1 zero-field splitting
    jx, jy, jz = course.angular_momentum_matrices(1)
    d_, e_ = 1.0, 0.2
    hz = d_ * jz @ jz + e_ * (jx @ jx - jy @ jy)
    u1 = course.time_reversal_unitary(1)
    ez = np.linalg.eigvalsh(hz)
    print(f"  6. D Sz^2 + E(Sx^2 - Sy^2), D = 1, E = 0.2: eigenvalues {(np.round(ez, 6) + 0.0).tolist()}")
    check("ex6 H is time-reversal invariant", np.allclose(course.time_reverse_operator(u1, hz), hz, atol=1e-14))
    check("ex6 eigenvalues 0, D - E, D + E", np.allclose(ez, [0, d_ - e_, d_ + e_], atol=1e-14))
    # 7. Theta-invariant (Cartesian) basis of spin 1
    m1, m0, mm1 = np.eye(3, dtype=complex)
    cart = [(m1 + mm1) / math.sqrt(2), 1j * m0, 1j * (m1 - mm1) / math.sqrt(2)]
    print(f"  7. spin 1: max |Theta v - v| over (|1>+|-1>)/sqrt2, i|0>, i(|1>-|-1>)/sqrt2: "
          f"{'< 1e-15' if max(np.max(np.abs(course.apply_antiunitary(u1, v) - v)) for v in cart) < 1e-15 else 'large'}")
    check("ex7 three Theta-invariant orthonormal vectors",
          all(np.allclose(course.apply_antiunitary(u1, v), v, atol=1e-15) for v in cart)
          and np.allclose(np.array(cart).conj() @ np.array(cart).T, np.eye(3), atol=1e-15))
