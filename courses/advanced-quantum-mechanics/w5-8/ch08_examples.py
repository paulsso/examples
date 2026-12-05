def chapter_8():
    def sig(x, n=8):
        return float(f"{x:.{n}g}")

    xa, xb = 0.3, -0.5
    # --- the free particle: time slicing is exact for every N -------------------
    worst = max(abs(course.time_sliced_kernel(xb, xa, 1.0, n) / course.free_propagator(xb, xa, 1.0) - 1)
                for n in (2, 10, 100, 1000))
    print(f"free particle, x_a = {xa}, x_b = {xb}, t = 1 (hbar = m = 1): N-slice kernel / exact kernel - 1, "
          f"N = 2..1000: max {'below' if worst < 1e-12 else 'ABOVE'} 1e-12")
    check("free kernels compose exactly: K_N = K for every N (1e-12)", worst < 1e-12)

    # --- the oscillator: time-sliced product vs Mehler --------------------------
    k_exact = course.mehler_kernel(xb, xa, 1.0)
    print(f"oscillator, omega = 1, t = 1: Mehler K = {k_exact.real:+.8f} {k_exact.imag:+.8f}i")
    print("     N    |K_N - K_Mehler|    ratio    |K_N - K_lattice|")
    errors = []
    for n in (10, 20, 40, 80, 160):
        k_n = course.time_sliced_kernel(xb, xa, 1.0, n, omega=1.0)
        eps = 1.0 / n
        w_lat = math.acos(1 - eps**2 / 2) / eps                     # cos(w eps) = 1 - eps^2/2
        m_lat = math.sin(w_lat * eps) / (w_lat * eps)
        k_lat = course.mehler_kernel(xb, xa, 1.0, omega=w_lat, mass=m_lat)
        errors.append(abs(k_n - k_exact))
        ratio = f"{errors[-2] / errors[-1]:.4f}" if len(errors) > 1 else "      "
        lat = abs(k_n - k_lat)
        print(f"   {n:3d}    {errors[-1]:.4e}        {ratio}   {'below 1e-12' if lat < 1e-12 else lat}")
        check(f"N = {n}: K_N = Mehler kernel of the lattice oscillator (omega~, M) to 1e-12", lat < 1e-12)
    check_close("error ratio N = 80 -> 160 (O(eps^2) => 4)", sig(errors[-2] / errors[-1], 5), 4.0, 1e-3)

    # --- imaginary time: E_0 from the transfer matrix ----------------------------
    harmonic = lambda x: 0.5 * np.asarray(x) ** 2
    print("Euclidean transfer matrix, V = x^2/2, grid 301 points on [-8, 8]:")
    print("   dtau    E_0 = -ln(lambda_0)/dtau   arccosh(1 + dtau^2/2)/(2 dtau)   E_0 - 1/2    ratio")
    errs = []
    for dtau in (0.4, 0.2, 0.1, 0.05):
        _, energies = course.transfer_matrix_spectrum(harmonic, dtau, k=2)
        lattice = math.acosh(1 + dtau**2 / 2) / (2 * dtau)
        errs.append(energies[0] - 0.5)
        ratio = f"{errs[-2] / errs[-1]:.4f}" if len(errs) > 1 else ""
        print(f"   {dtau:4.2f}   {energies[0]:.10f}               {lattice:.10f}"
              f"                   {errs[-1]:+.4e}   {ratio}".rstrip())
        check_close(f"dtau = {dtau}: E_0 = lattice-oscillator closed form", sig(energies[0], 10), lattice, 2e-10)
    check_close("dtau = 0.05: E_0 - 1/2 = -dtau^2/48 + O(dtau^4)", sig(errs[-1], 5), -0.05**2 / 48, 5e-8)
    check_close("error ratio dtau 0.1 -> 0.05 (O(dtau^2) => 4)", sig(errs[-2] / errs[-1], 4), 4.0, 0.01)

    exercise_answers()
    # 1. the classical action, by quadrature along the classical path
    tt = np.linspace(0.0, 1.0, 20001)
    path = np.sin(tt) / math.sin(1.0)                               # x(0) = 0, x(1) = 1
    lag = 0.5 * (np.cos(tt) / math.sin(1.0)) ** 2 - 0.5 * path**2
    s_quad = float(np.sum((lag[1:] + lag[:-1]) / 2) * (tt[1] - tt[0]))
    s_cl = float(course.oscillator_classical_action(1.0, 0.0, 1.0))
    print(f"  1. S_cl(x_a = 0, x_b = 1, t = 1) = cot(1)/2 = {s_cl:.5f}; trapezoid along x_cl(t): {s_quad:.5f}")
    check_close("1. S_cl = cos 1/(2 sin 1) = 0.32105", s_cl, 0.32105, 5e-6)
    check_close("1. quadrature of L along the classical path", sig(s_quad, 7), s_cl, 1e-8)
    # 2. Van Vleck
    d = 1e-4
    mixed = (course.oscillator_classical_action(xb + d, xa + d, 1.0) - course.oscillator_classical_action(xb + d, xa - d, 1.0)
             - course.oscillator_classical_action(xb - d, xa + d, 1.0) + course.oscillator_classical_action(xb - d, xa - d, 1.0)) / (4 * d * d)
    vv = abs(mixed) / (2 * math.pi)
    print(f"  2. d^2 S/dx_a dx_b = {mixed:.5f} = -1/sin 1; |K|^2 = {abs(k_exact) ** 2:.5f}, |S_ab|/(2 pi) = {vv:.5f}")
    check_close("2. -1/sin(1) by finite differences", sig(mixed, 6), -1 / math.sin(1.0), 1e-5)
    check_close("2. |K|^2 = omega/(2 pi sin omega t) = 0.18914", abs(k_exact) ** 2, 0.18914, 5e-6)
    check_close("2. Van Vleck |S_ab|/(2 pi hbar) = |K|^2", sig(vv, 6), abs(k_exact) ** 2, 1e-5)
    # 3. Maslov phase past the focal point
    k4 = course.time_sliced_kernel(xb, xa, 4.0, 400, omega=1.0)
    m4 = course.mehler_kernel(xb, xa, 4.0)
    x, h = course.grid(800, 20.0)
    ham = course.fd_hamiltonian(0.5 * x**2, h)
    psi0 = np.exp(-(x - 2.0) ** 2) * (1 + 0.3 * x)                   # an arbitrary packet
    psi0 = psi0 / math.sqrt(course.norm_on_grid(psi0, h))
    psi_pi = course.evolve(ham, psi0, math.pi)
    fidelity = abs(np.vdot(-1j * psi0[::-1], psi_pi) * h)
    phase = np.angle(np.vdot(psi0[::-1], psi_pi) * h)
    print(f"  3. t = 4 > pi: |K_N - K_Mehler(nu = 1)| = {abs(k4 - m4):.1e} (N = 400);"
          f" psi(x, pi) vs psi(-x): overlap {fidelity:.5f}, phase {phase / math.pi:+.4f} pi")
    check("3. the sliced product carries the extra e^{-i pi/2} past t = pi (1e-4)", abs(k4 - m4) < 1e-4)
    check_close("3. psi(x, pi) = -i psi(-x): phase -pi/2", sig(phase / math.pi, 4), -0.5, 1e-3)
    check_close("3. overlap |<-i psi(-x)|psi(pi)>| = 1", sig(fidelity, 5), 1.0, 1e-3)
    # 4. the partition function
    z_exact = 1 / (2 * math.sinh(1.0))
    z_levels = sum(math.exp(-2.0 * (n + 0.5)) for n in range(60))
    z_tm = course.transfer_matrix_partition_function(harmonic, 2.0, 200)
    e_mean = 0.5 / math.tanh(1.0)
    print(f"  4. beta = 2: Z = 1/(2 sinh 1) = {z_exact:.5f}, Tr T^200 = {z_tm:.5f}; <E> = coth(1)/2 = {e_mean:.5f}")
    check_close("4. Z = sum over levels", z_exact, z_levels, 1e-15)
    z_lat = 1 / (2 * math.sinh(100 * math.acosh(1 + 0.01**2 / 2)))     # (beta/2) omega~, omega~ dtau = arccosh
    check_close("4. Tr T^200 = 1/(2 sinh(beta omega~/2)), the lattice oscillator", sig(z_tm, 9), z_lat, 1e-8)
    check_close("4. ... = Z to O(dtau^2) (dtau = 0.01)", sig(z_tm, 7), z_exact, 1e-5)
    check_close("4. <E> = 0.65652", e_mean, 0.65652, 5e-6)
    # 5. the lattice oscillator at dtau = 0.5
    _, e5 = course.transfer_matrix_spectrum(harmonic, 0.5, k=1)
    lat5 = math.acosh(1.125)
    print(f"  5. dtau = 0.5: E_0 = {e5[0]:.5f}, arccosh(1.125)/1 = {lat5:.5f}, 1/2 - dtau^2/48 = {0.5 - 0.25 / 48:.6f}")
    check_close("5. transfer matrix = arccosh(1 + dtau^2/2)/(2 dtau)", sig(e5[0], 9), lat5, 1e-8)
    check_close("5. E_0(0.5) = 0.49493", lat5, 0.49493, 5e-6)
    # 6. prepoint vs midpoint for a pure-gauge vector potential
    k_free_gauge = np.exp(1j * (xb**2 - xa**2) / 2) * course.free_propagator(xb, xa, 1.0)
    k_mid = course.time_sliced_kernel(xb, xa, 1.0, 1000, gauge_slope=1.0, rule="midpoint")
    k_pre = course.time_sliced_kernel(xb, xa, 1.0, 1000, gauge_slope=1.0, rule="prepoint")
    print(f"  6. lambda = 1, t = 1, N = 1000: |K_mid/K - 1| = {'below 1e-10' if abs(k_mid / k_free_gauge - 1) < 1e-10 else 'ABOVE'};"
          f" |K_pre/K| = {abs(k_pre / k_free_gauge):.5f} ((1 - eps)^(-(N-1)/2) = {0.999 ** -499.5:.5f},"
          f" e^(1/2) = {math.exp(0.5):.5f})")
    check("6. midpoint rule = gauge phase x free kernel (1e-10)", abs(k_mid / k_free_gauge - 1) < 1e-10)
    check_close("6. prepoint factor (1 - lambda eps)^(-(N-1)/2)", sig(abs(k_pre / k_free_gauge), 9),
                0.999 ** -499.5, 1e-8)
    check_close("6. -> e^(lambda t/2) = 1.64872", math.exp(0.5), 1.64872, 5e-6)
    # 7. |psi_0(0)|^2 from the Euclidean kernel
    ratio_exact = float(course.euclidean_oscillator_kernel(0.0, 0.0, 10.0)) * 2 * math.sinh(5.0)
    xg, hg = course.grid(301, 16.0)
    tmat = course.euclidean_transfer_matrix(harmonic, xg, 0.025)
    lam, vec = np.linalg.eigh(tmat)
    t_pow = (vec * lam**400) @ vec.T                                 # T^400, beta = 10
    ratio_tm = t_pow[150, 150] / np.trace(t_pow) / hg                 # x = 0 is the middle node
    print(f"  7. beta = 10: K_E(0, 0)/Z = {ratio_exact:.6f} = sqrt(tanh 5/pi); transfer matrix {ratio_tm:.6f};"
          f" beta -> inf: 1/sqrt(pi) = {1 / math.sqrt(math.pi):.6f}")
    check_close("7. K_E(0,0;beta)/Z = sqrt(tanh(beta/2)/pi)", ratio_exact, math.sqrt(math.tanh(5.0) / math.pi), 1e-13)
    check_close("7. transfer matrix (dtau = 0.025) agrees to O(dtau^2)", sig(ratio_tm, 6), ratio_exact, 5e-5)
    check_close("7. 1/sqrt(pi) = 0.564190", 1 / math.sqrt(math.pi), 0.564190, 5e-7)
