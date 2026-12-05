def chapter_7():
    def close(label, got, want, tol):
        # like check_close, but printed to 7 significant digits so the output is platform-independent
        check(f"{label}: got {got:.7g}, expected {want:.7g} (tol {tol:.2g})", abs(got - want) <= tol)

    tc = course.onsager_tc()
    tmf = 4.0
    print(f"  square lattice: mean-field T_c = zJ = {tmf:g}, Onsager T_c = 2/ln(1+sqrt2) = {tc:.7f}, "
          f"ratio {tmf / tc:.4f}")
    close("Onsager T_c is self-dual: sinh(2/T_c) = 1", math.sinh(2 / tc), 1.0, 1e-14)
    check("Curie-Weiss m > 0 just below zJ and m = 0 just above",
          course.curie_weiss_magnetization(3.999) > 0 and course.curie_weiss_magnetization(4.001) == 0.0)

    t = np.logspace(-6, -4, 5)
    m = course.curie_weiss_magnetization(tmf * (1 - t))
    beta_mf = course.log_log_slope(t, m)
    dt = np.logspace(-3, -1, 5)
    hh = 1e-9
    chi = course.curie_weiss_magnetization(tmf + dt, h=hh) / hh
    gamma_mf = -course.log_log_slope(dt, chi)
    print(f"  mean field: beta from m(t), t = 1e-6..1e-4: {beta_mf:.5f}; m/sqrt(3t) at t = 1e-6: {m[0] / math.sqrt(3e-6):.5f}")
    print(f"  mean field: gamma from chi(T - T_c), 1e-3..1e-1: {gamma_mf:.5f}; chi(T = 4.1) = {chi[-1]:.5f}")
    close("mean-field beta vs 1/2", beta_mf, 0.5, 1e-4)
    close("Landau amplitude m/sqrt(3t) vs 1", m[0] / math.sqrt(3e-6), 1.0, 1e-5)
    close("mean-field gamma vs 1", gamma_mf, 1.0, 1e-5)
    close("chi(T = 4.1) vs Curie-Weiss 1/(T - zJ)", chi[-1], 10.0, 1e-5)

    t8 = np.logspace(-8, -6, 5)
    beta_2d = course.log_log_slope(t8, course.onsager_magnetization(tc * (1 - t8)))
    print(f"  2D Ising: beta from Yang's M(t), t = 1e-8..1e-6: {beta_2d:.5f}")
    close("2D Ising beta vs 1/8", beta_2d, 0.125, 1e-5)

    K = 1.0
    kp, A = course.decimate_chain(K)
    z8 = course.ising_ring_partition(8, K)
    z8b = course.ising_ring_partition_brute(8, K)
    z4p = course.ising_ring_partition(4, float(kp))
    print(f"  1D decimation at K = 1: K' = {float(kp):.8f}, Z_8(K) = {z8:.6f}, A^4 Z_4(K') = {float(A)**4 * z4p:.6f}")
    close("Z_8(K): transfer matrix vs 256-state sum (relative)", z8 / z8b, 1.0, 1e-13)
    close("Z_8(K) = A^4 Z_4(K') exactly (relative)", float(A) ** 4 * z4p / z8, 1.0, 1e-13)
    close("tanh K' vs tanh^2 K", math.tanh(float(kp)), math.tanh(K) ** 2, 1e-15)
    xi_ratio = float(course.ising_chain_xi_closed_form(kp) / course.ising_chain_xi_closed_form(K))
    close("xi(K')/xi(K) vs 1/2", xi_ratio, 0.5, 1e-13)
    flow = [K]
    for _ in range(5):
        flow.append(float(course.decimate_chain(flow[-1])[0]))
    print("  1D flow K -> K': " + " -> ".join(f"{k:.4f}" for k in flow))
    check("1D flow decreases monotonically toward K = 0 (no finite-T fixed point)",
          all(b < a for a, b in zip(flow, flow[1:])))

    k1, nu1 = course.rg_fixed_point_1d(lambda k: course.migdal_kadanoff_2d(k, True), (0.1, 1.0))
    k2, nu2 = course.rg_fixed_point_1d(lambda k: course.migdal_kadanoff_2d(k, False), (0.1, 2.0))
    kc = 1 / tc
    print(f"  Migdal-Kadanoff b = 2: K* = {k1:.6f} (T_c = {1 / k1:.4f}), nu = {nu1:.4f}; "
          f"decimate-first K* = {k2:.6f} (T_c = {1 / k2:.4f})")
    print(f"  exact: K_c = {kc:.6f} (T_c = {tc:.4f}), nu = 1")
    close("MK K* by fixed-point iteration of the inverse map agrees", k1,
                _ch07_iterate_inverse(lambda k: 0.25 * math.acosh(math.exp(2 * k)), 0.5), 1e-12)
    close("the two MK variants are Kramers-Wannier dual: tanh K2* = exp(-2 K1*)",
                math.tanh(k2), math.exp(-2 * k1), 1e-12)
    close("Onsager K_c is self-dual: tanh K_c = exp(-2 K_c)", math.tanh(kc), math.exp(-2 * kc), 1e-14)

    eps = 1.0
    nu_1, _ = course.epsilon_expansion_exponents(eps, 1, order=1)
    nu_2, eta = course.epsilon_expansion_exponents(eps, 1, order=2)
    print(f"  epsilon = 1, N = 1: nu = {nu_1:.6f} (O(eps)), {nu_2:.6f} (O(eps^2)); eta = {eta:.6f}")
    print("  3D Ising (Pelissetto-Vicari 2002): nu = 0.6301, eta = 0.0364")
    close("nu to O(eps) vs 1/2 + eps/12", nu_1, 0.5 + eps / 12, 1e-15)
    close("nu to O(eps^2) vs 1/2 + eps/12 + 7 eps^2/162", nu_2, 0.5 + eps / 12 + 7 * eps**2 / 162, 1e-15)
    close("eta vs eps^2/54", eta, eps**2 / 54, 1e-15)
    # independent routes through Chapter 6's flow: η = 2γ_φ(u*), ν = 1/y_t
    u_star = course.phi4_wilson_fisher_point(eps)[1]
    close("eta = 2 gamma_phi(u*) at the one-loop fixed point", 2 * float(course.phi4_anomalous_dimension(u_star)),
                eta, 1e-15)
    e_small = 1e-3
    _, ev = course.rg_stability_matrix(lambda g: course.phi4_beta_epsilon(g, e_small),
                                       course.phi4_wilson_fisher_point(e_small))
    slope = (1 / -ev[0] - 0.5) / e_small
    close("d nu/d eps at eps -> 0 from the stability matrix vs 1/12", slope, 1 / 12, 1e-4)

    exercise_answers()
    k, n = 2.0, 0
    xi0 = float(course.ising_chain_xi_closed_form(k))
    while course.ising_chain_xi_closed_form(k) >= 1:
        k, n = float(course.decimate_chain(k)[0]), n + 1
    print(f"  ex 1: K = 2: xi = {xi0:.3f}; decimations until xi < 1: {n}")
    check("ex 1: count vs ceil(log2 xi)", n == math.ceil(math.log2(xi0)))
    print(f"  ex 2: simple cubic, mean-field T_c = 6 vs 4.5115: ratio {6 / 4.5115:.3f}")
    check("ex 2: Curie-Weiss with z = 6 orders below T = 6 only",
          course.curie_weiss_magnetization(5.99, z=6) > 0 and course.curie_weiss_magnetization(6.01, z=6) == 0.0)
    nu_xy, eta_xy = course.epsilon_expansion_exponents(1.0, 2, order=2)
    print(f"  ex 3: N = 2, eps = 1: nu = {nu_xy:.4f}, eta = {eta_xy:.4f}")
    close("ex 3: nu(N=2) vs 1/2 + 1/10 + 11/200", nu_xy, 0.5 + 0.1 + 11 / 200, 1e-15)
    close("ex 3: eta(N=2) vs 1/50", eta_xy, 0.02, 1e-15)
    for name, (a, b, g, nu, d) in {"mean field (d = 4)": (0, 0.5, 1, 0.5, 4),
                                   "2D Ising": (0, 0.125, 1.75, 1, 2)}.items():
        check(f"ex 4: {name}: alpha + 2 beta + gamma = 2 and 2 - alpha = d nu",
              abs(a + 2 * b + g - 2) < 1e-15 and abs(2 - a - d * nu) < 1e-15)


def _ch07_iterate_inverse(inverse_map, k0, steps=200):
    # The fixed point is repulsive under K -> K'; iterating the inverse map converges to it.
    k = k0
    for _ in range(steps):
        k = inverse_map(k)
    return k
