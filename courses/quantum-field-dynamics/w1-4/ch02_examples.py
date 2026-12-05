def chapter_2():
    m, a, sites = 1.0, 0.5, 64
    mh = float(course.lattice_mass(m, a))
    print(f"1D Euclidean free lattice field, m = 1, a = 0.5, N = {sites} periodic sites (beta = N a = 32):")
    print(f"  cosh(mhat) = 1 + m^2 a^2/2 = {1 + (m * a) ** 2 / 2:.6f} -> mhat = {mh:.8f}, mhat/a = {mh / a:.8f}")
    check_close("mhat = arccosh(1 + m^2 a^2/2)", mh, math.acosh(1 + (m * a) ** 2 / 2), 1e-14)
    g_mat = np.linalg.inv(course.free_field_kernel((sites,), m, a))[0]
    n = np.arange(sites)
    g_per = course.lattice_propagator_1d(n, m, a, sites)
    g_inf = course.lattice_propagator_1d(n, m, a)
    print("    x = n a   G: A^-1       closed form    continuum e^(-m x)/(2m)")
    for k in (0, 1, 2, 4, 8):
        print(f"    {k * a:5.1f}    {g_mat[k]:.8f}   {g_inf[k]:.8f}     {math.exp(-m * k * a) / (2 * m):.8f}")
    check("A^-1 = periodic closed form, all 64 separations, to 1e-12",
          float(np.max(np.abs(g_mat - g_per))) < 1e-12)
    check("periodic = infinite-lattice form for n <= 8 (wrap-around e^(-N mhat) ~ 1e-14)",
          float(np.max(np.abs(g_per[:9] - g_inf[:9]))) < 1e-12)
    m_eff = course.effective_mass(g_mat[:6], a)
    print(f"  effective mass ln(G(n)/G(n+1))/a, n = 0..4: {m_eff[0]:.8f} at every n")
    check("effective mass = mhat/a for n = 0..4", float(np.max(np.abs(m_eff - mh / a))) < 1e-10)
    print(f"  correlation length xi = a/mhat = {a / mh:.6f} (continuum 1/m = {1 / m:.6f})")
    check_close("xi = 1/(mhat/a)", a / mh, 1 / (2 / a * math.asinh(m * a / 2)), 1e-12)

    print("lattice mass vs bare mass as a -> 0 (m = 1):")
    for sp in (0.5, 0.25, 0.125):
        diff = float(course.lattice_mass(m, sp)) / sp - m
        series = -m**3 * sp**2 / 24 + 3 * m**5 * sp**4 / 640
        print(f"  a = {sp:5.3f}: mhat/a - m = {diff:+.8f}   series -m^3 a^2/24 + 3 m^5 a^4/640 = {series:+.8f}")
        check_close(f"lattice-mass shift at a = {sp}", diff, series, 1e-3 * sp**6 + 1e-14)

    tmat, phi = course.gaussian_transfer_matrix(m, a, phi_max=10.0, points=201)
    lam_all = np.sort(np.linalg.eigvalsh(tmat))[::-1]
    lam = lam_all[:4]
    pred = math.sqrt(2 * math.pi) * np.exp(-mh * (np.arange(4) + 0.5))
    print("transfer matrix T(phi, phi') on 201 field values in [-10, 10] (lattice-field units):")
    print("  lambda_k/sqrt(2 pi), k = 0..3: " + "  ".join(f"{v:.8f}" for v in lam / math.sqrt(2 * math.pi)))
    print("  e^(-mhat (k + 1/2)):           " + "  ".join(f"{v:.8f}" for v in pred / math.sqrt(2 * math.pi)))
    check("transfer eigenvalues = sqrt(2 pi) e^(-mhat(k+1/2)), k = 0..3, to 1e-10",
          float(np.max(np.abs(lam - pred))) < 1e-10)
    gap = math.log(lam[0] / lam[1])
    print(f"  ln(lambda0/lambda1) = {gap:.8f} = mhat: T = sqrt(2 pi) e^(-aH), H = omega(k + 1/2), omega = mhat/a")
    check_close("transfer-matrix gap = mhat", gap, mh, 1e-10)
    check("T is a positive operator (leading 30 eigenvalues > 0)",
          bool(np.all(lam_all[:30] > 0)))

    nz = 16
    lnz_det = course.lattice_log_partition_1d(nz, m, a)
    lam_n = lam_all / math.sqrt(2 * math.pi)
    lnz_tr = math.log(float(np.sum(lam_n[lam_n > 0] ** nz)))
    omega, beta = mh / a, nz * a
    lnz_osc = -math.log(2 * math.sinh(beta * omega / 2))
    print(f"partition function, N = {nz} sites, beta = N a = {beta:.0f}:")
    print(f"  ln Z: determinant {lnz_det:.8f}   Tr T^N {lnz_tr:.8f}   oscillator -ln(2 sinh(beta omega/2)) {lnz_osc:.8f}")
    check_close("ln Z: determinant vs thermal oscillator", lnz_det, lnz_osc, 1e-10)
    check_close("ln Z: transfer-matrix trace vs thermal oscillator", lnz_tr, lnz_osc, 1e-9)
    f_free = -lnz_osc / beta
    print(f"  free energy -ln(Z)/beta = {f_free:.8f}; ground-state energy omega/2 = {omega / 2:.8f}")
    check_close("F = omega/2 + ln(1 - e^(-beta omega))/beta", f_free,
                omega / 2 + math.log(1 - math.exp(-beta * omega)) / beta, 1e-12)

    exercise_answers()
    xi = course.ising_chain_correlation_length(0.5)
    print(f"  Ex 1: Ising chain K = 0.5: xi = {xi:.7f} sites; 1/ln(coth K) = {1 / math.log(1 / math.tanh(0.5)):.7f}")
    check_close("Ex 1 Ising chain xi", xi, 1 / math.log(1 / math.tanh(0.5)), 1e-12)
    m_bare = 2 * math.sinh(0.5)
    print(f"  Ex 2: bare mass for mhat/a = 1 at a = 1: m = 2 sinh(1/2) = {m_bare:.7f}")
    check_close("Ex 2 tuned bare mass", float(course.lattice_mass(m_bare, 1.0)), 1.0, 1e-14)
    g16 = np.linalg.inv(course.free_field_kernel((nz,), m, a))[0, 0]
    g16_th = a / math.tanh(nz * mh / 2) / (2 * math.sinh(mh))
    print(f"  Ex 3: <phi^2> at beta = 8: lattice {g16:.8f}, a coth(N mhat/2)/(2 sinh mhat) = {g16_th:.8f},"
          f" continuum coth(beta m/2)/(2m) = {1 / math.tanh(beta * m / 2) / (2 * m):.8f}")
    check_close("Ex 3 thermal <phi^2>", g16, g16_th, 1e-12)
    g_a = course.lattice_propagator_fourier((1024, 1024), 0.1)[0, 0]
    g_b = course.lattice_propagator_fourier((1024, 1024), 0.05)[0, 0]
    print(f"  Ex 4: 2D, 1024^2 lattice: G(0) = {g_a:.5f} (m = 0.1), {g_b:.5f} (m = 0.05);"
          f" difference {g_b - g_a:.5f}, ln 4/(4 pi) = {math.log(4) / (4 * math.pi):.5f}")
    check_close("Ex 4 logarithmic infrared growth in 2D", g_b - g_a, math.log(4) / (4 * math.pi), 1e-3)
