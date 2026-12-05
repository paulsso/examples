def chapter_7():
    import itertools

    g_lower = np.diag([1.0, -1.0, -1.0, -1.0])   # g^{mu nu} = g_{mu nu} numerically
    eye4 = np.eye(4)

    def tiny(x, floor=1e-13):
        """Print a round-off-sized deviation without platform-dependent digits."""
        return f"< {floor:.0e}" if x < floor else f"{x:.1e}"

    def levi_civita(idx):
        """epsilon^{mu nu rho sigma} with epsilon^{0123} = +1, by counting inversions."""
        if len(set(idx)) < 4:
            return 0
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if idx[i] > idx[j])
        return -1 if inv % 2 else 1

    # --- Clifford algebra in two representations
    for rep in ("dirac", "weyl"):
        g = course.dirac_gamma_matrices(rep)
        dev = max(np.abs(course.anticommutator(g[m], g[n]) - 2 * g_lower[m, n] * eye4).max()
                  for m in range(4) for n in range(4))
        g5 = course.dirac_gamma5(rep)
        dev5 = max(np.abs(course.anticommutator(g5, g[m])).max() for m in range(4))
        print(f"{rep:>5} representation: max |{{g^mu, g^nu}} - 2 g^mu nu| = {tiny(dev)}, "
              f"max |{{g5, g^mu}}| = {tiny(dev5)}, g5^2 = 1: {np.allclose(g5 @ g5, eye4)}")
        check(f"{rep}: Clifford algebra, {{g5, g^mu}} = 0, g5^2 = 1",
              dev < 1e-14 and dev5 < 1e-14 and np.allclose(g5 @ g5, eye4, atol=1e-14))

    # --- trace theorems, every index combination
    g = course.dirac_gamma_matrices()
    g5 = course.dirac_gamma5()
    t2 = max(abs(np.trace(g[m] @ g[n]) - 4 * g_lower[m, n]) for m in range(4) for n in range(4))
    t4 = max(abs(np.trace(g[a] @ g[b] @ g[c] @ g[d])
                 - 4 * (g_lower[a, b] * g_lower[c, d] - g_lower[a, c] * g_lower[b, d] + g_lower[a, d] * g_lower[b, c]))
             for a, b, c, d in itertools.product(range(4), repeat=4))
    odd = max(max(abs(np.trace(g[m])) for m in range(4)),
              max(abs(np.trace(g[a] @ g[b] @ g[c])) for a, b, c in itertools.product(range(4), repeat=3)))
    t5 = max(abs(np.trace(g[a] @ g[b] @ g[c] @ g[d] @ g5) - (-4j) * levi_civita((a, b, c, d)))
             for a, b, c, d in itertools.product(range(4), repeat=4))
    print("trace theorems (max deviation over all index combinations):")
    print(f"  Tr g^mu g^nu = 4 g^mu nu (16): {tiny(t2)};  Tr of 4 gammas (256): {tiny(t4)}")
    print(f"  Tr of 1 or 3 gammas = 0 (68): {tiny(odd)};  Tr g^mu g^nu g^rho g^sigma g5 = -4i eps^mu nu rho sigma (256): {tiny(t5)}")
    check("trace theorems hold for all 16 + 256 + 68 + 256 index combinations",
          max(t2, t4, odd, t5) < 1e-13)

    # --- plane-wave spinors and spin sums
    m = 0.8
    p3 = np.array([0.3, -0.7, 1.1])
    p = np.concatenate([[math.sqrt(m * m + p3 @ p3)], p3])
    dev_u = np.abs(course.dirac_spin_sum(p3, m, "u") - (course.feynman_slash(p) + m * eye4)).max()
    dev_v = np.abs(course.dirac_spin_sum(p3, m, "v") - (course.feynman_slash(p) - m * eye4)).max()
    norms = [complex(course.dirac_bar(course.dirac_spinor_u(p3, m, s)) @ course.dirac_spinor_u(p3, m, s)).real
             for s in (0, 1)]
    print(f"spinors at p = (0.3, -0.7, 1.1) GeV, m = {m} GeV: ubar u = {norms[0]:.6f}, {norms[1]:.6f}")
    print(f"  max |sum u ubar - (pslash + m)| = {tiny(dev_u)},  max |sum v vbar - (pslash - m)| = {tiny(dev_v)}")
    check("ubar u = 2m for both spins", all(abs(x - 2 * m) < 1e-13 for x in norms))
    check("spin sums equal pslash +- m", dev_u < 1e-13 and dev_v < 1e-13)
    vdev = max(np.abs(1j * g[2] @ np.conj(course.dirac_spinor_u(p3, m, s)) - course.dirac_spinor_v(p3, m, s)).max()
               for s in (0, 1))
    cmat = 1j * g[2] @ g[0]
    cdev = max(np.abs(cmat @ g[mu].T @ np.linalg.inv(cmat) + g[mu]).max() for mu in range(4))
    print(f"charge conjugation C = i g^2 g^0: max |C g^mu^T C^-1 + g^mu| = {tiny(cdev)}; max |i g^2 u* - v| = {tiny(vdev)}")
    check("C g^mu^T C^-1 = -g^mu and v(p, s) = i g^2 u(p, s)*", cdev < 1e-14 and vdev < 1e-14)

    # --- the spinor representation of a boost and of a 2 pi rotation
    eta = 0.7
    omega = np.zeros((4, 4))
    omega[0, 1], omega[1, 0] = eta, -eta
    s_boost = course.spinor_transformation(omega)
    lam = np.eye(4)                     # independent closed form of the x-boost
    lam[0, 0] = lam[1, 1] = math.cosh(eta)
    lam[0, 1] = lam[1, 0] = math.sinh(eta)
    s_inv = np.linalg.inv(s_boost)
    cov = max(np.abs(s_inv @ g[mu] @ s_boost - sum(lam[mu, nu] * g[nu] for nu in range(4))).max() for mu in range(4))
    p_boosted = lam @ np.array([m, 0, 0, 0])
    sdev = np.abs(s_boost @ course.dirac_spinor_u(np.zeros(3), m, 0) - course.dirac_spinor_u(p_boosted[1:], m, 0)).max()
    unit = np.abs(course.dagger(s_boost) @ s_boost - eye4).max()
    adj = np.abs(course.dagger(s_boost) @ g[0] @ s_boost - g[0]).max()
    print(f"boost eta = {eta} along x: max |S^-1 g^mu S - Lambda^mu_nu g^nu| = {tiny(cov)}; "
          f"max |S u(rest) - u(Lambda p)| = {tiny(sdev)}")
    print(f"  S is not unitary (max |S^dag S - 1| = {unit:.4f}) but S^dag g^0 S = g^0 (dev {tiny(adj)})")
    check("S(Lambda)^-1 g^mu S(Lambda) = Lambda^mu_nu g^nu with Lambda = cosh/sinh closed form", cov < 1e-14)
    check("boosting the rest spinor gives u(Lambda p)", sdev < 1e-14)
    check_close("S^dag S = S^2 = cosh(eta) + alpha_x sinh(eta): max |S^dag S - 1| = sinh(eta)",
                unit, math.sinh(eta), 1e-12)
    check("S^dag g^0 S = g^0, so psibar psi is invariant", adj < 1e-14)
    omega = np.zeros((4, 4))
    omega[1, 2], omega[2, 1] = 2 * math.pi, -2 * math.pi
    s_rot = course.spinor_transformation(omega)
    v_rot = course.vector_transformation(omega)
    print(f"rotation by 2 pi about z: S = {np.real(np.trace(s_rot)) / 4:+.6f} x 1, Lambda = {np.trace(v_rot) / 4:+.6f} x 1")
    check("2 pi rotation: S = -1 while Lambda = +1",
          np.allclose(s_rot, -eye4, atol=1e-12) and np.allclose(v_rot, eye4, atol=1e-12))

    # --- second quantization: a Dirac sea of Jordan-Wigner fermions in 1+1 D
    length, m1 = 10.0, 0.5
    momenta = 2 * np.pi * np.array([-1, 0, 1]) / length
    ham, number, eps = course.lattice_dirac_fock_hamiltonian(momenta, m1)
    w, vecs = np.linalg.eigh(ham)
    occ = np.rint(np.real(np.einsum("ij,jk,ki->i", course.dagger(vecs), number, vecs))).astype(int)
    c_ops = course.jordan_wigner_annihilators(6)
    car = max(np.abs(course.anticommutator(c_ops[i], course.dagger(c_ops[j])) - (i == j) * np.eye(64)).max()
              for i in range(6) for j in range(6))
    print(f"1+1 D Dirac field, L = {length}, m = {m1}, k = 2 pi n/L (n = -1, 0, 1): 6 modes, Fock dimension 64")
    print(f"  single-particle energies: {', '.join(f'{e:+.6f}' for e in eps)};  max |{{c_i, c_j^dag}} - delta_ij| = {tiny(car)}")
    print("  N  fermions: min E (Fock)  sum of N lowest   bosons: -N E_max")
    rows_ok = True
    for n in range(7):
        e_fock = round(float(w[occ == n].min()), 10) + 0.0   # no "-0.0000000"
        e_sum = round(float(np.sort(eps)[:n].sum()), 10) + 0.0
        print(f"  {n}  {e_fock:+18.7f}  {e_sum:+16.7f}  {-n * np.abs(eps).max():+17.7f}")
        rows_ok &= abs(e_fock - e_sum) < 1e-12
    e0 = w.min()
    print(f"  ground state: N = {occ[np.argmin(w)]}, E_0 = {e0:.7f} = -sum_k E_k = {-np.sum(np.sqrt(momenta**2 + m1**2)):.7f}; "
          f"lowest excitation {w[1] - w[0]:.6f} = m")
    check("fermionic Fock minimum in each N sector = sum of the N lowest single-particle energies", rows_ok)
    check("{c_i, c_j^dag} = delta_ij for the Jordan-Wigner operators", car < 1e-15)
    check_close("filled Dirac sea: E_0 = -sum_k sqrt(k^2 + m^2)", e0, -np.sum(np.sqrt(momenta**2 + m1**2)), 1e-12)
    check_close("gap above the sea = m (one particle or one hole)", w[1] - w[0], m1, 1e-12)

    exercise_answers()
    # 1. spin sum at rest = diag(2m, 2m, 0, 0)
    rest = course.dirac_spin_sum(np.zeros(3), 1.0, "u")
    check("ex 1: sum u ubar at rest, m = 1: diag(2, 2, 0, 0)", np.allclose(rest, np.diag([2, 2, 0, 0]), atol=1e-15))
    # 2. Tr[(pslash + m)(qslash + m)] = 4(p.q + m^2)
    q = np.array([2.0, 0.4, 0.1, -1.3])
    tr = np.trace((course.feynman_slash(p) + m * eye4) @ (course.feynman_slash(q) + m * eye4)).real
    pq = p[0] * q[0] - p[1:] @ q[1:]
    print(f"  Tr[(pslash + m)(qslash + m)] = {tr:.6f}, 4(p.q + m^2) = {4 * (pq + m * m):.6f}")
    check_close("ex 2: Tr[(pslash + m)(qslash + m)] = 4(p.q + m^2)", tr, 4 * (pq + m * m), 1e-12)
    # 3. the 16 matrices 1, g^mu, sigma^{mu nu}, g^mu g5, g5 are linearly independent
    basis = [eye4] + list(g) + [0.5j * course.commutator(g[a], g[b]) for a in range(4) for b in range(a + 1, 4)]
    basis += [gm @ g5 for gm in g] + [g5]
    rank = np.linalg.matrix_rank(np.array([b.ravel() for b in basis]))
    check(f"ex 3: the 16 Clifford basis matrices have rank {rank} = 16", rank == 16 and len(basis) == 16)
    # 4. charge-neutral (N = 3) excitation costs 2m
    neutral = np.sort(w[occ == 3])
    check_close("ex 4: lowest N = 3 excitation (particle-hole pair) = 2m", neutral[1] - neutral[0], 2 * m1, 1e-12)
