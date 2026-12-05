def chapter_10():
    from scipy import optimize

    n, d = 16, 0.5
    uni = np.ones(n)

    # --- the array factor: summation vs closed form --------------------------
    th = np.linspace(-np.pi / 2, np.pi / 2, 2001)
    th0 = math.radians(30)
    af = course.array_factor(th, uni, d, th0)
    psi = 2 * np.pi * d * (np.sin(th) - math.sin(th0))
    err = np.max(np.abs(af - course.uniform_array_factor(psi, n)))
    print(f"  N = {n}, d = lambda/2, steered to 30 deg: max |sum - sin(N psi/2)/(N sin(psi/2))| = {err:.1e}")
    check("array factor by summation = closed form (2001 angles, 1e-12)", err < 1e-12)

    # --- beamwidth and scan broadening ---------------------------------------
    psi_h = optimize.brentq(lambda p: math.sin(n * p / 2) / (n * math.sin(p / 2)) - 1 / math.sqrt(2),
                            1e-6, 2 * math.pi / n)
    du = 2 * psi_h / (2 * math.pi * d)                 # half-power width in sin(theta)
    print("  scan   exact HPBW    0.886 lambda/(N d cos th0)")
    for deg in (0, 30, 60):
        t0 = math.radians(deg)
        bw = course.array_beamwidth(uni, d, t0)
        approx = 0.886 / (n * d * math.cos(t0))
        print(f"  {deg:3d}   {math.degrees(bw):6.3f} deg    {math.degrees(approx):6.3f} deg")
        check_close(f"HPBW at {deg} deg vs arcsin(sin th0 + du/2) - arcsin(sin th0 - du/2)", bw,
                    math.asin(math.sin(t0) + du / 2) - math.asin(math.sin(t0) - du / 2), 1e-9)
    ratio = [course.array_beamwidth(uni, d, math.radians(t)) * n * d * math.cos(math.radians(t)) / 0.886
             for t in (0, 30, 60)]
    check("0.886 lambda/(N d cos th0) within 0.5 % at 0 and 30 deg, 2.3-2.5 % low at 60 deg",
          max(abs(ratio[0] - 1), abs(ratio[1] - 1)) < 0.005 and 0.023 < ratio[2] - 1 < 0.025)
    u_half = optimize.brentq(lambda x: math.sin(x) / x - 1 / math.sqrt(2), 0.1, 2.0)
    print(f"  large-N constant: 2 x (root of sinc x = 1/sqrt2)/pi = {2 * u_half / math.pi:.4f}")
    check_close("0.886 = 2 x 1.39156/pi", 2 * u_half / math.pi, 0.8859, 1e-4)

    # --- sidelobes and the Taylor taper --------------------------------------
    x1 = optimize.brentq(lambda x: math.tan(x) - x, 4.0, 4.6)
    sl_inf = 20 * math.log10(abs(math.sin(x1) / x1))
    sl16 = course.array_peak_sidelobe_db(uni)
    sl1024 = course.array_peak_sidelobe_db(np.ones(1024), oversample=16)
    print(f"  uniform peak sidelobe: N = 16 {sl16:.2f} dB, N = 1024 {sl1024:.2f} dB, sinc limit {sl_inf:.2f} dB")
    pk = optimize.minimize_scalar(lambda p: -abs(math.sin(n * p / 2) / (n * math.sin(p / 2))),
                                  bounds=(2 * math.pi / n, 4 * math.pi / n), method="bounded",
                                  options={"xatol": 1e-10})
    check_close("N = 16 peak sidelobe vs maximum of sin(N psi/2)/(N sin(psi/2)) in (2pi/N, 4pi/N)", sl16,
                20 * math.log10(-pk.fun), 0.005)
    check_close("N = 1024 peak sidelobe vs sinc limit (tan x = x)", sl1024, sl_inf, 0.005)
    tay = course.taylor_weights(n, 30.0, 5)
    sl_t = course.array_peak_sidelobe_db(tay)
    bw_t = course.array_beamwidth(tay, d)
    bw_u = course.array_beamwidth(uni, d)
    eta = course.array_taper_efficiency(tay)
    print(f"  Taylor (-30 dB, nbar = 5): peak sidelobe {sl_t:.2f} dB, HPBW {math.degrees(bw_t):.3f} deg "
          f"({bw_t / bw_u:.3f} x uniform), taper loss {-course.db10(eta):.2f} dB")
    check_close("Taylor peak sidelobe vs design -30 dB (0.5 dB)", sl_t, -30.0, 0.5)
    a_bs = course.ula_steering_vector(n, d, 0.0)
    snr_t = course.output_sinr(tay * a_bs, a_bs, np.eye(n))
    check_close("taper efficiency = output SNR of the tapered beam / N (white noise)", eta, snr_t / n, 1e-12)
    check("tapering widens the beam and loses SNR", bw_t > bw_u and eta < 1)

    # --- grating lobes -------------------------------------------------------
    d2, t45 = 0.7, math.radians(45)
    g = course.grating_lobe_directions(d2, t45)
    print(f"  d = 0.7 lambda steered to 45 deg: grating lobe at {math.degrees(g[0]):.2f} deg, "
          f"|AF| there = {abs(course.array_factor(g[0], uni, d2, t45)):.6f}; "
          f"grating-free scan limit {math.degrees(course.max_scan_without_grating_lobes(d2)):.2f} deg")
    check_close("grating lobe sin = sin 45 - 1/0.7", math.sin(g[0]), math.sqrt(0.5) - 1 / 0.7, 1e-12)
    check_close("|AF| at the grating lobe = 1 (psi = -2 pi)", abs(course.array_factor(g[0], uni, d2, t45)), 1.0, 1e-12)
    check_close("scan limit for 0.7 lambda: arcsin(3/7)", course.max_scan_without_grating_lobes(d2),
                math.asin(3 / 7), 1e-12)
    print(f"  scan loss (cos element) at 60 deg: {float(course.scan_loss_db(math.radians(60))):.2f} dB one-way")
    check_close("cos 60 deg = 1/2 -> -10 log10 2", float(course.scan_loss_db(math.radians(60))),
                -10 * math.log10(2), 1e-12)

    # --- MVDR: nulling a jammer ----------------------------------------------
    tj, jnr = math.radians(20), 40.0
    a0 = course.ula_steering_vector(n, d, 0.0)
    aj = course.ula_steering_vector(n, d, tj)
    cov = course.interference_covariance(n, d, tj, jnr)
    w = course.mvdr_weights(cov, a0)
    jj = 10 ** (jnr / 10)
    sinr = course.output_sinr(w, a0, cov)
    sm = n - jj * abs(np.vdot(a0, aj)) ** 2 / (1 + jj * n)        # Sherman-Morrison a^H R^-1 a
    q_db = 20 * math.log10(abs(np.vdot(a0, aj)) / n)
    null_db = 20 * math.log10(abs(np.vdot(w, aj)))
    null_cf = 20 * math.log10(abs(np.vdot(a0, aj)) / ((1 + jj * n) * sm))
    sinr_conv = course.output_sinr(a0 / n, a0, cov)
    print(f"  jammer at 20 deg, JNR 40 dB per element, unit signal and noise per element:")
    print(f"    uniform weights: response at 20 deg {q_db:.2f} dB, SINR {course.db10(sinr_conv):.2f} dB")
    print(f"    MVDR weights:    response at 20 deg {null_db:.2f} dB, SINR {course.db10(sinr):.4f} dB "
          f"(no jammer: 10 log10 N = {10 * math.log10(n):.4f} dB)")
    af20 = float(course.uniform_array_factor(np.pi * math.sin(tj), n))
    check_close("uniform response at 20 deg vs sin(N psi/2)/(N sin(psi/2)) (dB)", q_db, 20 * math.log10(abs(af20)), 1e-9)
    check_close("uniform-weight SINR = 1/(1/N + J AF^2)", sinr_conv, 1 / (1 / n + jj * af20 ** 2), 1e-9)
    check_close("MVDR SINR = a^H R^-1 a by Sherman-Morrison", sinr, sm, 1e-9 * sm)
    check_close("MVDR null depth vs a^H v / ((1 + J N) a^H R^-1 a) (dB)", null_db, null_cf, 1e-6)

    # --- sample-matrix inversion: Reed-Mallett-Brennan -----------------------
    rng = np.random.default_rng(10)
    trials, k = 2000, 2 * n
    chol = np.linalg.cholesky(cov)
    x = (rng.standard_normal((trials, k, n)) + 1j * rng.standard_normal((trials, k, n))) / math.sqrt(2)
    x = x @ chol.T
    rhat = np.einsum("tki,tkj->tij", x, x.conj()) / k
    wh = np.linalg.solve(rhat, np.broadcast_to(a0, (trials, n))[..., None])[..., 0]
    num = np.abs(np.einsum("ti,i->t", wh.conj(), a0)) ** 2
    den = np.real(np.einsum("ti,ij,tj->t", wh.conj(), cov, wh))
    rho = num / den / sinr
    a_b, b_b = k + 2 - n, n - 1
    se = math.sqrt(a_b * b_b / ((a_b + b_b) ** 2 * (a_b + b_b + 1)) / trials)
    print(f"  SMI with K = 2N = {k} snapshots, {trials} trials: mean SINR ratio {rho.mean():.4f} "
          f"= {course.db10(rho.mean()):.2f} dB (RMB {course.smi_mean_sinr_loss(n, k):.4f})")
    check_close("SMI mean SINR ratio vs (K + 2 - N)/(K + 1) (3 s.e.)", rho.mean(),
                course.smi_mean_sinr_loss(n, k), 3 * se)

    exercise_answers()
    lim = course.max_scan_without_grating_lobes(0.6)
    print(f"  1. d = 0.6 lambda: scan limit {math.degrees(lim):.2f} deg")
    check_close("1. arcsin(1/0.6 - 1) = arcsin(2/3)", lim, math.asin(2 / 3), 1e-12)
    r1 = course.monopulse_ratio(math.radians(1.0), n, d)
    print(f"  2. Delta/Sigma at 1 deg: {r1.imag:.4f} i (real part {abs(r1.real):.0f}); "
          f"recovered angle {math.degrees(course.monopulse_angle(r1, n, d)):.6f} deg")
    check_close("2. Im Delta/Sigma = tan(N pi sin(1 deg)/4)", r1.imag,
                math.tan(n * math.pi * math.sin(math.radians(1)) / 4), 1e-12)
    check_close("2. monopulse inversion returns 1 deg", math.degrees(course.monopulse_angle(r1, n, d)), 1.0, 1e-9)
    kmin = next(kk for kk in range(n, 1000) if course.smi_mean_sinr_loss(n, kk) >= 10 ** -0.1)
    print(f"  3. K for a mean SMI loss of at most 1 dB with N = 16: {kmin}")
    check("3. K = 72: the smallest integer above (N - 2 + 10^-0.1)/(1 - 10^-0.1)",
          kmin == math.ceil((n - 2 + 10 ** -0.1) / (1 - 10 ** -0.1)))
    two_way = 2 * float(course.scan_loss_db(math.radians(60), 1.5))
    print(f"  4. cos^1.5 element at 60 deg: two-way scan loss {-two_way:.2f} dB")
    check_close("4. two-way loss = 3 x 10 log10 2", -two_way, 30 * math.log10(2), 1e-12)
