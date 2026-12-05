def chapter_3():
    import itertools
    from scipy import special

    # --- Fock space of a small chain: spectrum = E0 + sum n_k omega_k --------
    kmat = course.lattice_kg_stiffness(3, 1.0, 0.0, periodic=False)
    omegas = np.sqrt(np.linalg.eigvalsh(kmat))
    levels = np.linalg.eigvalsh(course.chain_fock_hamiltonian(kmat, 12))[:6]
    e0 = 0.5 * omegas.sum()
    fock = sorted(e0 + np.dot(nk, omegas) for nk in itertools.product(range(4), repeat=3))[:6]
    print("  3 coupled oscillators (massless chain, a = 1, fixed ends): normal modes "
          + ", ".join(f"{w:.6f}" for w in omegas))
    print("  exact diagonalization, site Fock basis truncated at 12 levels (dimension 1728):")
    print("    E = " + " ".join(f"{e:.6f}" for e in levels))
    print("    E0 + sum_k n_k omega_k = " + " ".join(f"{e:.6f}" for e in fock))
    check_close("ground state = (1/2) sum omega_k = (sqrt(2 - sqrt2) + sqrt2 + sqrt(2 + sqrt2))/2",
                levels[0], (math.sqrt(2 - math.sqrt(2)) + math.sqrt(2) + math.sqrt(2 + math.sqrt(2))) / 2, 1e-6)
    check("six lowest levels = E0 + n.omega (0, w1, w2, 2w1, w3, w1 + w2) to 1e-5",
          np.max(np.abs(levels - np.array(fock))) < 1e-5)

    # --- zero-point energy of the lattice chain and its Casimir term ---------
    print("  massless chain, a = 1, fixed ends, L = (N + 1)a: E0 = sum of omega_k/2")
    print("      N      L       E0            E0 - 2L/(pi a^2) + 1/(2a)    (that) x L")
    for n in (10, 40, 160):
        length = n + 1.0
        e_lat = course.casimir_lattice_energy(n)
        cas = e_lat - 2 * length / math.pi + 0.5
        print(f"  {n:5d}  {length:5.0f}   {e_lat:12.7f}       {cas:+.7e}             {cas * length:+.7f}")
        check_close(f"N = {n}: eigenvalue sum vs (1/(2a))[cot(pi a/(4L)) - 1]", e_lat,
                    course.casimir_lattice_closed_form(n), 1e-9)
    check_close("N = 160: L x (finite part) vs -pi/24 - pi^3/(5760 L^2)", cas * length,
                -math.pi / 24 - math.pi**3 / (5760 * length**2), 1e-10)

    # --- exponential cutoff and zeta function --------------------------------
    print("  exponential cutoff, L = 1: E(eps) = (1/2) sum (n pi/L) e^{-eps n pi/L}")
    print("      eps        E(eps)          E - L/(2 pi eps^2)")
    for eps in (0.1, 0.01, 0.001):
        e_cut = course.casimir_cutoff_energy(1.0, eps)
        fin = course.casimir_cutoff_finite_part(1.0, eps)
        print(f"    {eps:6.3f}  {e_cut:14.6f}     {fin:+.8f}")
        tt = eps * math.pi
        check_close(f"eps = {eps}: sum vs (pi/2) e^t/(e^t - 1)^2", e_cut,
                    0.5 * math.pi * math.exp(tt) / math.expm1(tt) ** 2, 1e-9 * e_cut)
        check_close(f"eps = {eps}: finite part vs -pi/24 + (pi/2)(t^2/240 - t^4/6048), t = pi eps", fin,
                    -math.pi / 24 + 0.5 * math.pi * (tt**2 / 240 - tt**4 / 6048), 1e-8)
    z = float(special.zeta(-1.0))
    print(f"  -pi/24 = {-math.pi / 24:.6f};  zeta(-1) = {z:.8f}, so (pi/(2L)) zeta(-1) = -pi/(24L)")
    check_close("zeta(-1) = -B_2/2 = -1/12", z, -float(special.bernoulli(2)[2]) / 2, 1e-14)

    exercise_answers()
    n = 160
    w2 = np.linalg.eigvalsh(course.lattice_kg_stiffness(n, 1.0, 0.0))
    w2[0] = 0.0                                        # the uniform (zero) mode, exactly
    e_ring = 0.5 * np.sum(np.sqrt(w2))
    c_ring = (e_ring - 2 * n / math.pi) * n
    print(f"  1. periodic ring N = L = 160: L (E0 - 2L/pi) = {c_ring:.6f}  (-pi/6 = {-math.pi / 6:.6f})")
    check_close("1. ring eigenvalue sum = cot(pi/(2N))", e_ring, 1 / math.tan(math.pi / (2 * n)), 1e-9)
    check_close("1. ring Casimir coefficient vs -pi/6 - pi^3/(360 N^2)", c_ring,
                -math.pi / 6 - math.pi**3 / (360 * n**2), 1e-9)
    z3 = float(special.zeta(-3.0))
    print(f"  2. zeta(-3) = {z3:.8f} = 1/120")
    check_close("2. zeta(-3) = -B_4/4 = 1/120", z3, 1 / 120, 1e-14)
    e_um = -math.pi * course.HBARC_MEV_FM * 1e6 / (24 * 1e9)
    print(f"  3. -pi hbar c/(24 L) at L = 1 micron = {e_um:.6f} eV (k_B T at 300 K = "
          f"{course.K_B * 300 / course.EV:.6f} eV)")
    check_close("3. -pi x 0.1973270 eV um / 24", e_um, -math.pi * 0.19732698 / 24, 1e-8)
