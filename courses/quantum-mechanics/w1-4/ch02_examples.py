def chapter_2():
    print("--- 2.1 Free Gaussian packet, FFT propagation (hbar = m = 1)")
    n, length = 4096, 200.0
    sigma0, k0 = 1.0, 2.0
    x, dx, _ = course.fft_periodic_grid(n, length)
    psi0 = course.gaussian_packet(x, sigma0, k0)
    print(f"  grid N = {n}, L = {length:g}, dx = {dx:.5f}; sigma0 = {sigma0:g}, k0 = {k0:g}")
    print("     t     <x>        Delta x     sigma(t) closed form")
    worst_norm = worst_width = worst_mean = worst_psi = 0.0
    for t in (0.0, 2.0, 5.0, 10.0):
        psi = course.free_evolve_fft(psi0, dx, t)
        norm, mean, spread = course.position_moments(psi, x)
        exact = course.free_gaussian_exact(x, t, sigma0, k0)
        err = float(np.max(np.abs(psi - exact)))
        width = float(course.gaussian_width(t, sigma0))
        print(f"  {t:4.0f}   {round(mean, 6) + 0.0:9.6f}   {spread:.8f}   {width:.8f}")
        worst_norm = max(worst_norm, abs(norm - 1))
        worst_width = max(worst_width, abs(spread - math.sqrt(1 + (t / (2 * sigma0**2)) ** 2)))
        worst_mean = max(worst_mean, abs(mean - k0 * t))
        worst_psi = max(worst_psi, err)
    print(f"  over these times: max |norm - 1| {'<' if worst_norm < 1e-14 else '>='} 1e-14,"
          f" max |psi - closed form| {'<' if worst_psi < 1e-13 else '>='} 1e-13")
    check("norm conserved to round-off (|norm - 1| < 1e-13)", worst_norm < 1e-13)
    check("Delta x = sqrt(1 + (t/2)^2) at t = 0, 2, 5, 10 (to 1e-10)", worst_width < 1e-10)
    check("<x> = hbar k0 t / m (group velocity 2, to 1e-10)", worst_mean < 1e-10)
    check("FFT result = closed-form psi(x, t) (max error < 1e-12)", worst_psi < 1e-12)

    print("--- 2.2 Probability current and continuity at t = 3")
    t, dt = 3.0, 1e-4
    psi = course.free_evolve_fft(psi0, dx, t)
    rho = np.abs(psi) ** 2
    j = course.probability_current(psi, dx)
    v_field = k0 + (x - k0 * t) * t / (4 * sigma0**4 + t**2)
    j_err = float(np.max(np.abs(j - rho * v_field)) / np.max(np.abs(j)))
    drho = (np.abs(course.free_evolve_fft(psi0, dx, t + dt)) ** 2
            - np.abs(course.free_evolve_fft(psi0, dx, t - dt)) ** 2) / (2 * dt)
    kk = 2 * np.pi * np.fft.fftfreq(n, dx)
    djdx = np.fft.ifft(1j * kk * np.fft.fft(j)).real
    resid = float(np.max(np.abs(drho + djdx)) / np.max(np.abs(drho)))
    j_fd = course.probability_current(psi, dx, spectral=False)
    flux_fd = float(np.sum(j_fd) * dx)
    flux_fd_pred = math.sin(k0 * dx) / dx * math.exp(-dx**2 / (8 * sigma0**2))
    flux = float(np.sum(j) * dx)
    print(f"  integral of j = {flux:.10f}   (<p>/m = hbar k0/m = {k0:g})")
    print(f"  j vs rho * [k0 + (x - k0 t) t/(4 sigma0^4 + t^2)]: max relative error"
          f" {'<' if j_err < 1e-13 else '>='} 1e-13")
    print(f"  same with central differences (np.gradient): integral of j = {flux_fd:.10f}"
          f" (<sin(k dx)>/dx = {flux_fd_pred:.10f})")
    print(f"  continuity residual max|d rho/dt + dj/dx| / max|d rho/dt| = {resid:.1e}")
    check_close("integral of j = hbar k0 / m", flux, k0, 1e-10)
    check("spectral j = rho v(x, t) of the spreading Gaussian (rel. error < 1e-12)", j_err < 1e-12)
    check_close("central-difference flux = sin(k0 dx)/dx exp(-dx^2/(8 sigma0^2))", flux_fd, flux_fd_pred, 1e-10)
    check("continuity: d rho/dt + dj/dx = 0 (rel. residual < 1e-7, dt = 1e-4)", resid < 1e-7)
    real = course.free_evolve_fft(course.gaussian_packet(x, sigma0, 0.0), dx, 0.0)
    flux0 = float(np.sum(course.probability_current(real, dx)) * dx)
    print(f"  real packet (k0 = 0): |integral of j| {'<' if abs(flux0) < 1e-15 else '>='} 1e-15")
    check("a real wave function carries no current (|integral j| < 1e-14)", abs(flux0) < 1e-14)

    print("--- 2.3 The naive grid: finite-difference H, h = 0.1, t = 5")
    xg, h = course.grid(599, 60.0)
    hfd = course.fd_hamiltonian(np.zeros_like(xg), h)
    psi_fd = course.evolve(hfd, course.gaussian_packet(xg, sigma0, k0), 5.0)
    norm_fd = course.norm_on_grid(psi_fd, h)
    mean_fd = float(np.sum(xg * np.abs(psi_fd) ** 2) * h / norm_fd)
    lattice = 5.0 * math.sin(k0 * h) / h * math.exp(-h**2 / (8 * sigma0**2))
    print(f"  <x>(5): FD {mean_fd:.6f}; lattice group velocity prediction {lattice:.6f};"
          f" exact continuum {k0 * 5.0:.1f}")
    check_close("FD <x> vs 5 sin(k0 h)/h exp(-h^2/(8 sigma0^2))", mean_fd, lattice, 1e-6)
    check("FD evolution is still unitary (|norm - 1| < 1e-12)", abs(norm_fd - 1) < 1e-12)

    exercise_answers()
    xb, hb = course.grid(399, 1.0, centered=False)
    phi1 = math.sqrt(2) * np.sin(math.pi * xb)
    phi2 = math.sqrt(2) * np.sin(2 * math.pi * xb)
    x12 = float(np.sum(xb * phi1 * phi2) * hb)
    omega = 3 * math.pi**2 / 2
    print(f"  ex1: x12 = {x12:.6f} L (-16/(9 pi^2) = {-16 / (9 * math.pi**2):.6f}),"
          f" omega = 3 pi^2 hbar/(2 m L^2) = {omega:.4f} hbar/(m L^2)")
    check_close("ex1: x12 by quadrature vs -16/(9 pi^2)", x12, -16 / (9 * math.pi**2), 1e-9)
    hb_mat = course.fd_hamiltonian(np.zeros_like(xb), hb)
    alpha = 0.7
    psi_b = (phi1 + np.exp(1j * alpha) * phi2) / math.sqrt(2)
    ts = np.array([0.0, 0.05, 0.1])
    means = [float(np.sum(xb * np.abs(course.evolve(hb_mat, psi_b, tt)) ** 2) * hb) for tt in ts]
    pred = 0.5 + 2 * x12 * np.cos(omega * ts - alpha) / 2
    check("ex1: <x>(t) = L/2 - (16L/9pi^2) cos(omega t - alpha) on the FD grid (to 1e-5)",
          np.max(np.abs(np.array(means) - pred)) < 1e-5)
    t_e = 2 * math.sqrt(3) * course.M_E * (1e-9) ** 2 / course.HBAR
    t_dust = 2 * math.sqrt(3) * 1e-9 * (1e-6) ** 2 / course.HBAR
    year = 365.25 * 86400
    print(f"  ex2: width doubles at t = 2 sqrt(3) m sigma0^2/hbar: electron, 1 nm: {t_e * 1e15:.1f} fs;"
          f" 1 microgram grain, 1 um: {t_dust / year:.2e} years")
    check_close("ex2: electron doubling time [fs]", t_e * 1e15, 29.92, 0.01)
    check_close("ex2: sigma(t_e) / sigma0 = 2 (SI closed form)",
                float(course.gaussian_width(t_e, 1e-9, mass=course.M_E, hbar=course.HBAR)) / 1e-9, 2.0, 1e-12)
    h_max = math.sqrt(6e-3) / k0
    print(f"  ex4: (k0 h)^2/6 < 1e-3 needs h < {h_max:.4f}; at h = 0.039 the speed ratio is"
          f" {math.sin(k0 * 0.039) / (k0 * 0.039):.5f}")
    check_close("ex4: h_max = sqrt(6e-3)/k0", h_max, 0.03873, 1e-5)
    check("ex4: sin(k0 h)/(k0 h) at h = 0.038 is within 0.1% of 1",
          abs(math.sin(k0 * 0.038) / (k0 * 0.038) - 1) < 1e-3)
