def chapter_5():
    from scipy import special, stats

    # --- (a) truncated ladder operators: [a, a†] and H in the number basis
    n_lev = 10
    a, ad = course.ladder_operators(n_lev)
    comm = course.commutator(a, ad)
    diag = np.diag(comm).real
    print(f"  truncated to N = {n_lev}: diag [a, a†] = {np.array2string(diag, precision=0, floatmode='fixed')}")
    check("[a, a†] = 1 on levels 0..N-2", np.allclose(diag[:-1], 1.0, atol=1e-14))
    check_close("[a, a†] in the top level = −(N − 1)", diag[-1], -(n_lev - 1), 1e-12)
    check("Tr [a, a†] = 0 (true of every commutator of finite matrices)", abs(np.trace(comm)) < 1e-12)
    x_m, p_m = course.oscillator_xp_matrices(n_lev)
    h_m = (x_m @ x_m + p_m @ p_m) / 2
    h_diag = np.diag(h_m).real
    print(f"  diag (x² + p²)/2 = {np.array2string(h_diag, precision=1, floatmode='fixed')}")
    check("(x² + p²)/2 is diagonal", np.max(np.abs(h_m - np.diag(np.diag(h_m)))) < 1e-14)
    check("levels 0..N-2 equal n + 1/2", np.allclose(h_diag[:-1], np.arange(n_lev - 1) + 0.5, atol=1e-13))
    check_close("top level: (N − 1)/2 instead of N − 1/2", h_diag[-1], (n_lev - 1) / 2, 1e-12)
    nodes = np.sort(np.linalg.eigvalsh(x_m))
    print(f"  eigenvalues of the truncated x: largest {nodes[-1]:.7f}")
    check("eigenvalues of truncated x = zeros of H_N (Gauss–Hermite nodes)",
          np.max(np.abs(nodes - np.sort(special.roots_hermite(n_lev)[0]))) < 1e-12)

    # --- (b) Hermite functions: orthonormal, and equal to the closed form
    x, h = course.grid(2000, 30.0)
    gram = np.array([[np.sum(course.hermite_function(i, x) * course.hermite_function(j, x)) * h
                      for j in range(6)] for i in range(6)])
    check("ψ_0..ψ_5 orthonormal by quadrature (max dev < 1e-12)", np.max(np.abs(gram - np.eye(6))) < 1e-12)
    xs = np.array([0.3, 1.2, 2.5])
    closed = special.eval_hermite(5, xs) * np.exp(-xs**2 / 2) / np.sqrt(2**5 * math.factorial(5) * np.sqrt(np.pi))
    check("recurrence ψ_5 = (2⁵5!√π)^(−1/2) H_5(x) e^(−x²/2)",
          np.max(np.abs(course.hermite_function(5, xs) - closed)) < 1e-13)

    # --- (c) coherent state α = 2: Poisson statistics, classical motion, ΔxΔp = 1/2
    alpha, n_c = 2.0, 60
    c = course.coherent_state(alpha, n_c)
    nn = np.arange(n_c)
    prob = np.abs(c) ** 2
    mean_n, var_n = prob @ nn, prob @ nn**2 - (prob @ nn) ** 2
    print(f"  coherent state α = {alpha}: ⟨n⟩ = {mean_n:.6f}, Var n = {var_n:.6f}")
    check_close("norm of the truncated coherent state", float(np.sum(prob)), 1.0, 1e-12)
    check("neglected Poisson tail P(n ≥ 60) < 1e-30", stats.poisson.sf(n_c - 1, alpha**2) < 1e-30)
    check_close("⟨n⟩ = |α|²", mean_n, alpha**2, 1e-10)
    check_close("Var n = |α|² (Poisson)", var_n, alpha**2, 1e-10)
    check("P(n) equals the Poisson pmf (scipy.stats)", np.max(np.abs(prob - stats.poisson.pmf(nn, alpha**2))) < 1e-14)
    x_c, p_c = course.oscillator_xp_matrices(n_c)
    print("     t      ⟨x⟩(t)     √2α cos t     Δx·Δp")
    worst_x, worst_u = 0.0, 0.0
    for t in (0.0, 1.0, 2.0, np.pi):
        psi = np.exp(-1j * (nn + 0.5) * t) * c
        ex = course.expectation(x_c, psi).real
        ep = course.expectation(p_c, psi).real
        dx = np.sqrt(course.expectation(x_c @ x_c, psi).real - ex**2)
        dp = np.sqrt(course.expectation(p_c @ p_c, psi).real - ep**2)
        print(f"  {t:6.4f}  {ex:+.6f}   {np.sqrt(2) * alpha * np.cos(t):+.6f}    {dx * dp:.6f}")
        worst_x = max(worst_x, abs(ex - np.sqrt(2) * alpha * np.cos(t)))
        worst_u = max(worst_u, abs(dx * dp - 0.5))
    check("⟨x⟩(t) = √2 α cos t to 1e-12", worst_x < 1e-12)
    check("Δx·Δp = 1/2 at all times to 1e-12 (minimum uncertainty)", worst_u < 1e-12)

    # the same packet on the finite-difference grid: it oscillates without spreading
    xg, hg = course.grid(399, 20.0)
    psi0 = course.coherent_wavefunction(alpha, xg)
    psi_t = course.evolve(course.fd_hamiltonian(xg**2 / 2, hg), psi0, np.pi)
    rho = np.abs(psi_t) ** 2 * hg
    xg_mean = float(rho @ xg)
    xg_width = float(np.sqrt(rho @ xg**2 - xg_mean**2))
    print(f"  grid packet (h = {hg}) after t = π: ⟨x⟩ = {xg_mean:.6f} (off by {xg_mean + 2 * np.sqrt(2):.1e}), "
          f"Δx = {xg_width:.6f} (off by {xg_width - 1 / np.sqrt(2):.1e})")
    check_close("grid ⟨x⟩(π) = −2√2 within 1e-4", xg_mean, -2 * np.sqrt(2), 1e-4)
    check_close("grid Δx(π) = 1/√2 within 1e-4 (no spreading)", xg_width, 1 / np.sqrt(2), 1e-4)

    # --- (d) finite differences reproduce n + 1/2 to O(h²)
    print("  FD levels on [−10, 10]:   h = 0.1         h = 0.05       ratio   predicted error at h = 0.1")
    e1, h1 = course.fd_oscillator_levels(199, 20.0, 4)
    e2, h2 = course.fd_oscillator_levels(399, 20.0, 4)
    for n in range(4):
        exact = n + 0.5
        pred = -h1**2 * (2 * n**2 + 2 * n + 1) / 32
        ratio = (e1[n] - exact) / (e2[n] - exact)
        print(f"    E_{n}:  {e1[n]:.8f}   {e2[n]:.8f}   {ratio:.3f}   {pred:+.6f} (actual {e1[n] - exact:+.6f})")
        check_close(f"E_{n} error ratio when h halves (→ 4)", ratio, 4.0, 0.01)
        check_close(f"E_{n}(h=0.1) − (n + 1/2) = −h²(2n² + 2n + 1)/32", e1[n] - exact, pred, 0.003 * abs(pred))

    exercise_answers()
    big = np.sort(np.linalg.eigvalsh(course.oscillator_xp_matrices(10)[0]))[-1]
    print(f"  1. largest node for N = 10: {big:.6f}")
    check_close("1. largest zero of H_10", big, float(np.max(special.roots_hermite(10)[0])), 1e-12)
    for n_lev2, want in ((5, 13.75), (6, 18.75)):
        xm = course.oscillator_xp_matrices(n_lev2)[0]
        got = np.linalg.matrix_power(xm, 4)[3, 3].real
        print(f"  2. ⟨3|x⁴|3⟩ with N = {n_lev2}: {got:.4f}")
        check_close(f"2. ⟨3|x⁴|3⟩ at N = {n_lev2}", got, want, 1e-12)
    pc = np.abs(course.coherent_state(2.0, 30)) ** 2
    print(f"  3. α = 2: P(3) = {pc[3]:.6f}, P(4) = {pc[4]:.6f}")
    check_close("3. P(3) = 32 e^(−4)/3", pc[3], 32 * math.exp(-4) / 3, 1e-14)
    check_close("3. P(4) = P(3)", pc[4], pc[3], 1e-14)
    check("3. no other n is as probable", np.all(np.delete(pc, [3, 4]) < pc[3] - 0.01))
