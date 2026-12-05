def chapter_3():
    print("--- 3.1 The Gaussian saturates Robertson's bound (hbar = 1)")
    n, length = 4096, 200.0
    sigma0, k0 = 1.0, 2.0
    x, dx, _ = course.fft_periodic_grid(n, length)
    psi = course.gaussian_packet(x, sigma0, k0)
    p, phi = course.momentum_distribution(psi, x)
    sigma_p = 1 / (2 * sigma0)
    phi_exact = (2 * math.pi * sigma_p**2) ** -0.25 * np.exp(-(p - k0) ** 2 / (4 * sigma_p**2))
    phi_err = float(np.max(np.abs(np.abs(phi) - phi_exact)))
    for t in (0.0, 5.0):
        psi_t = course.free_evolve_fft(psi, dx, t)
        _, _, spread_x = course.position_moments(psi_t, x)
        p_mean, spread_p = course.momentum_spread_fft(psi_t, x)
        print(f"  t = {t:g}: Delta x = {spread_x:.8f}, <p> = {p_mean:.8f}, Delta p = {spread_p:.8f},"
              f" product = {spread_x * spread_p:.8f}")
        check_close(f"t = {t:g}: Delta x Delta p = sqrt(1 + (t/2)^2)/2", spread_x * spread_p,
                    math.sqrt(1 + (t / 2) ** 2) / 2, 1e-10)
    print(f"  |phi(p)| vs (2 pi sigma_p^2)^(-1/4) exp(-(p - k0)^2/(4 sigma_p^2)): max error"
          f" {'<' if phi_err < 1e-12 else '>='} 1e-12")
    check("FFT momentum amplitude = closed-form Gaussian (to 1e-12)", phi_err < 1e-12)

    print("--- 3.2 Infinite-well ground state (L = 1): Delta x Delta p = sqrt(pi^2/12 - 1/2)")
    want = math.sqrt(math.pi**2 / 12 - 0.5)
    dx_exact = math.sqrt(1 / 12 - 1 / (2 * math.pi**2))
    print(f"  closed form: Delta x = {dx_exact:.8f} L, Delta p = pi hbar/L, product = {want:.8f} hbar"
          f" ({(want / 0.5 - 1) * 100:.1f}% above hbar/2)")
    print("     n      h        Delta x      product (FD p)   error     product (FFT p)  error")
    errs_fd, errs_fft = [], []
    for npts in (99, 199, 399):
        xb, hb = course.grid(npts, 1.0, centered=False)
        _, vb = course.eigenstates(course.fd_hamiltonian(np.zeros(npts), hb), k=1, h=hb)
        psi_b = vb[:, 0]
        _, _, sx = course.position_moments(psi_b, xb)
        _, sp_fd = course.momentum_spread_fd(psi_b, hb)
        _, sp_fft = course.momentum_spread_fft(psi_b, xb, pad=8)
        errs_fd.append(sx * sp_fd - want)
        errs_fft.append(sx * sp_fft - want)
        print(f"  {npts:4d}  {hb:.5f}  {sx:.8f}   {sx * sp_fd:.8f}   {errs_fd[-1]:+.2e}   "
              f"{sx * sp_fft:.8f}   {errs_fft[-1]:+.2e}")
    r_fd = errs_fd[1] / errs_fd[2]
    r_fft = errs_fft[1] / errs_fft[2]
    print(f"  error ratio when h halves: FD {r_fd:.3f} (second order), FFT {r_fft:.3f} (first order)")
    check_close("FD product at n = 399 vs sqrt(pi^2/12 - 1/2)", errs_fd[2] + want, want, 2e-6)
    check_close("FD error ratio -> 4", round(r_fd, 6), 4.0, 0.01)
    check_close("FFT error ratio -> 2 (kink at the walls: |phi|^2 ~ p^-4)", round(r_fft, 6), 2.0, 0.05)
    check("box product 0.568 exceeds the Gaussian's 0.5", want > 0.5 and abs(want - 0.567862) < 5e-7)

    print("--- 3.3 [x, p] on a grid (n = 199, L = 20, h = 0.1)")
    xg, h = course.grid(199, 20.0)
    xm = np.diag(xg).astype(complex)
    pm = course.fd_momentum_matrix(199, h)
    comm = course.commutator(xm, pm)
    tr = complex(np.trace(comm))
    psi_g = course.gaussian_packet(xg, 1.0, k0) * math.sqrt(h)
    psi_g /= np.linalg.norm(psi_g)
    c_g = course.expectation(comm, psi_g)
    pred = math.cos(k0 * h) * math.exp(-h**2 / 8)
    _, vtop = course.eigenstates(course.fd_hamiltonian(np.zeros(199), h))
    top = vtop[:, -1].astype(complex)
    c_top = course.expectation(comm, top)
    print(f"  Tr[X, P] = {abs(tr):.1f} (an identity i hbar 1 would give {199}i)")
    print(f"  Gaussian, k0 = 2: <[X, P]>/(i hbar) = {c_g.imag:.8f}"
          f"  (<cos kh> = cos(k0 h) exp(-h^2/8) = {pred:.8f})")
    print(f"  highest lattice mode: <[X, P]>/(i hbar) = {c_top.imag:.8f}"
          f"  (cos(199 pi/200) = {math.cos(199 * math.pi / 200):.8f})")
    check("trace of a commutator of finite matrices vanishes (|Tr| < 1e-10)", abs(tr) < 1e-10)
    check_close("Gaussian <[X,P]>/(i hbar) vs cos(k0 h) exp(-h^2/8)", c_g.imag, pred, 1e-10)
    check_close("top mode <[X,P]>/(i hbar) vs cos(n pi/(n+1))", c_top.imag,
                math.cos(199 * math.pi / 200), 1e-10)
    rng = np.random.default_rng(3)
    ratios = []
    for _ in range(500):
        v = rng.normal(size=199) + 1j * rng.normal(size=199)
        v /= np.linalg.norm(v)
        ratios.append(course.operator_spread(xm, v) * course.operator_spread(pm, v)
                      / course.robertson_bound(xm, pm, v))
    gauss_ratio = (course.operator_spread(xm, psi_g) * course.operator_spread(pm, psi_g)
                   / course.robertson_bound(xm, pm, psi_g))
    print(f"  Robertson Delta X Delta P / (|<[X,P]>|/2): min over 500 random states {min(ratios):.1f};"
          f" lattice Gaussian {gauss_ratio:.6f}")
    check("Robertson holds for all 500 random states (ratio >= 1)", min(ratios) >= 1.0)
    check_close("lattice Gaussian nearly saturates it", gauss_ratio, 1.0, 1e-3)

    exercise_answers()
    xb, hb = course.grid(399, 1.0, centered=False)
    _, vb = course.eigenstates(course.fd_hamiltonian(np.zeros(399), hb), k=2, h=hb)
    _, _, sx2 = course.position_moments(vb[:, 1], xb)
    _, sp2 = course.momentum_spread_fd(vb[:, 1], hb)
    want2 = math.sqrt(4 * math.pi**2 / 12 - 0.5)
    print(f"  ex1: n = 2 box state: Delta x Delta p = {sx2 * sp2:.5f} hbar"
          f" (sqrt(n^2 pi^2/12 - 1/2) = {want2:.5f})")
    check_close("ex1: n = 2 product on the FD grid", sx2 * sp2, want2, 2e-5)
    sigma_t = 0.010
    delta_f = 1 / (4 * math.pi * sigma_t)
    tt = np.linspace(-0.2, 0.2, 40001)
    window = np.exp(-tt**2 / (4 * sigma_t**2))
    _, sp_w = course.momentum_spread_fft(window, tt, hbar=1.0, pad=4)
    print(f"  ex3: Gaussian window sigma_t = 10 ms: Delta f = 1/(4 pi sigma_t) = {delta_f:.4f} Hz")
    check_close("ex3: Delta f = Delta omega/(2 pi) from the FFT", sp_w / (2 * math.pi), delta_f, 1e-6)
