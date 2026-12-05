def chapter_4():
    print("--- 4.1 Infinite well")
    e1 = float(course.infinite_well_energy(1, 1e-9, mass=course.M_E, hbar=course.HBAR)) / course.EV
    print(f"  electron, L = 1 nm: E_1 = {e1:.5f} eV, E_n = n^2 E_1")
    check_close("E_1 [eV] vs h^2/(8 m L^2)", e1, course.H_PLANCK**2 / (8 * course.M_E * 1e-18) / course.EV, 1e-12)

    print("--- 4.2 Finite well V = -V0 for |x| < a: a = 1, V0 = 32 (hbar = m = 1)")
    a, v0 = 1.0, 32.0
    z0 = course.finite_well_z0(a, v0)
    count = course.finite_well_bound_count(z0)
    e_root = course.finite_well_energies(a, v0)
    print(f"  z0 = a sqrt(2 m V0)/hbar = {z0:g}; ceil(2 z0/pi) = {count}")
    e_h, h1 = course.finite_well_fd_energies(a, v0, 10.0, 499, k=8)
    e_h2, h2 = course.finite_well_fd_energies(a, v0, 10.0, 999, k=8)
    rich = (4 * e_h2 - e_h) / 3
    print("   level   root finding    FD h = 0.02    FD h = 0.01    Richardson")
    for i, e in enumerate(e_root):
        print(f"    {i}     {e:12.8f}  {e_h[i]:12.6f}  {e_h2[i]:12.6f}  {rich[i]:12.6f}")
    check("root finding finds ceil(2 z0/pi) = 6 states", len(e_root) == count == 6)
    check("FD (L = 10, h = 0.01) has exactly 6 negative eigenvalues", int(np.sum(e_h2 < 0)) == 6)
    check("levels 0-4: Richardson-extrapolated FD = root finding (to 1e-5)",
          np.max(np.abs(rich[:5] - e_root[:5])) < 1e-5)
    zs = np.sqrt(2 * (e_root + v0)) * a
    lhs_even, lhs_odd = zs[0::2] * np.tan(zs[0::2]), -zs[1::2] / np.tan(zs[1::2])
    check("roots satisfy z tan z = sqrt(z0^2 - z^2) (even) and -z cot z = ... (odd), to 1e-9",
          np.allclose(lhs_even, np.sqrt(z0**2 - zs[0::2] ** 2), atol=1e-9)
          and np.allclose(lhs_odd, np.sqrt(z0**2 - zs[1::2] ** 2), atol=1e-9))
    inf = course.infinite_well_energy(np.arange(1, 7), 2 * a) - v0
    check("every level lies below the infinite well of width 2a (E_n + V0 < n^2 pi^2/8)",
          bool(np.all(e_root < inf)))

    print("--- 4.3 Convergence of the ground state with h (box L = 10)")
    print("     h      error (edge = -V0/2)  ratio    error (naive step)  ratio")
    prev_a = prev_n = None
    ratios_a, ratios_n = [], []
    for npts in (249, 499, 999):
        ea, h = course.finite_well_fd_energies(a, v0, 10.0, npts, k=1)
        en, _ = course.finite_well_fd_energies(a, v0, 10.0, npts, k=1, edge_average=False)
        err_a, err_n = ea[0] - e_root[0], en[0] - e_root[0]
        ra = f"{prev_a / err_a:6.3f}" if prev_a is not None else "     -"
        rn = f"{prev_n / err_n:6.3f}" if prev_n is not None else "     -"
        if prev_a is not None:
            ratios_a.append(prev_a / err_a)
            ratios_n.append(prev_n / err_n)
        print(f"   {h:.2f}     {err_a:+.4e}        {ra}     {err_n:+.4e}       {rn}")
        prev_a, prev_n = err_a, err_n
    print(f"  at h = 0.01 the naive error is {prev_n / prev_a:.1f} times the edge-averaged one")
    check_close("edge-averaged FD: error ratio when h halves -> 4", round(ratios_a[-1], 6), 4.0, 0.05)
    check_close("naively sampled step: ratio -> 2 (first order)", round(ratios_n[-1], 6), 2.0, 0.1)

    print("--- 4.4 A box that is too small (h = 0.01)")
    e_small, _ = course.finite_well_fd_energies(a, v0, 3.0, 299, k=7)
    kappa = math.sqrt(-2 * e_root[-1])
    print(f"  box L = 3: {int(np.sum(e_small < 0))} bound states; level 5 at {e_small[5]:+.4f}"
          f" (true {e_root[5]:.4f}); level 0 moves by {e_small[0] - e_h2[0]:+.2e} from its L = 10 value")
    print(f"  box L = 10: level 5 at {e_h2[5]:+.4f}; decay length of level 5: 1/kappa = {1 / kappa:.3f}")
    check("L = 3 loses the sixth state (5 negative eigenvalues)", int(np.sum(e_small < 0)) == 5)
    check("L = 3 raises level 5 above zero", e_small[5] > 0)
    shift0 = e_small[0] - e_h2[0]
    kappa0 = math.sqrt(-2 * e_root[0])
    check("level 0 barely moves (deep state, decay length 1/kappa = 0.127): |shift| < 1e-3",
          0 < shift0 < 1e-3 and abs(1 / kappa0 - 0.127) < 5e-4)
    check_close("L = 10 level 5 vs root finding", e_h2[5], e_root[5], 0.01)

    print("--- 4.5 Delta-function well, alpha = 1")
    alpha = 1.0
    xg, h = course.grid(999, 30.0)
    v = np.zeros_like(xg)
    v[np.argmin(np.abs(xg))] = -alpha / h
    e_fd, _ = course.eigenstates(course.fd_hamiltonian(v, h), k=2)
    e_lat = -(math.sqrt(1 + alpha**2 * h**2) - 1) / h**2
    a_small = 1e-6
    e_narrow = course.finite_well_energies(a_small, alpha / (2 * a_small))
    print(f"  E = -m alpha^2/(2 hbar^2) = {course.delta_well_energy(alpha):g}")
    print(f"  FD, V = -alpha/h at one point, h = {h:.2f}: E = {e_fd[0]:.8f}"
          f" (lattice closed form {e_lat:.8f}); next level {e_fd[1]:+.5f} > 0")
    print(f"  finite well a = 1e-6, V0 = alpha/(2a): {len(e_narrow)} bound state, E = {e_narrow[0]:.6f}")
    check_close("FD delta well vs -(sqrt(1 + alpha^2 h^2) - 1)/h^2", e_fd[0], e_lat, 1e-9)
    check("only one bound state on the grid", e_fd[1] > 0)
    check_close("narrow finite well -> -alpha^2/2", e_narrow[0], -alpha**2 / 2, 1e-5)
    check("narrow finite well has exactly one bound state", len(e_narrow) == 1)

    exercise_answers()
    de = 3 * e1
    lam = course.H_PLANCK * course.C_LIGHT / (de * course.EV)
    print(f"  ex1: E_2 - E_1 = {de:.5f} eV, photon wavelength {lam * 1e9:.1f} nm")
    check_close("ex1: wavelength [nm] = 8 m c L^2 / (3 h)", lam * 1e9,
                8 * course.M_E * course.C_LIGHT * 1e-18 / (3 * course.H_PLANCK) * 1e9, 1e-6)
    e_weak = course.finite_well_energies(1.0, 0.005)
    print(f"  ex2: z0 = 0.1 (a = 1, V0 = 0.005): E = {e_weak[0]:.5e}; delta limit -z0^4/2 = {-0.1**4 / 2:.5e};"
          f" ratio {e_weak[0] / (-0.1**4 / 2):.5f}")
    check_close("ex2: E/(-z0^4/2) vs 1 - (4/3) z0^2", e_weak[0] / (-0.1**4 / 2), 1 - 4 * 0.01 / 3, 5e-4)
    z0_e = course.finite_well_z0(0.5e-9, 10 * course.EV, mass=course.M_E, hbar=course.HBAR)
    n_e = len(course.finite_well_energies(0.5e-9, 10 * course.EV, mass=course.M_E, hbar=course.HBAR))
    print(f"  ex3: electron, depth 10 eV, width 1 nm: z0 = {z0_e:.4f}, {n_e} bound states")
    check("ex3: root count = ceil(2 z0/pi) = 6", n_e == course.finite_well_bound_count(z0_e) == 6)
    check_close("ex3: z0 = a sqrt(2 m V0)/hbar", z0_e, 0.5e-9 * math.sqrt(2 * course.M_E * 10 * course.EV) / course.HBAR, 1e-12)
