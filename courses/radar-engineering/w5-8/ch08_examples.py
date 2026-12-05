def chapter_8():
    def cc(label, got, want, tol):
        # round to 8 significant digits so the printed line is platform-independent
        check_close(label, float(f"{got:.8g}"), float(f"{want:.8g}"), tol)

    c = course.C_LIGHT
    f0 = 10e9
    lam = c / f0

    # --- 8.1 the Doppler shift as a pulse-to-pulse phase advance
    fd = float(course.doppler_shift(30.0, f0))
    x = course.slow_time_samples(0.0, 30.0, f0, 20e3, 64)
    f_meas = np.angle(np.sum(x[1:] * np.conj(x[:-1]))) * 20e3 / (2 * math.pi)
    print(f"10 GHz (lambda = {lam * 100:.4f} cm), v = 30 m/s: f_d = 2v/lambda = {fd:.2f} Hz; "
          f"phase advance over 64 pulses at 20 kHz PRF: {f_meas:.2f} Hz")
    cc("f_d from the pulse-to-pulse phase of R(t) = R0 - v t", f_meas, 2 * 30.0 * f0 / c, 1e-6)
    print(f"  Doppler cycles within a 1 us pulse: {fd * 1e-6:.4f}")

    # --- 8.2 blind speeds and the MTI cancellers
    prf = 1e3
    vb = [float(course.blind_speed(f0, prf, n)) for n in (1, 2)]
    app = float(course.fold_doppler(fd, prf))
    x1 = course.slow_time_samples(0.0, 30.0, f0, prf, 3)
    two = abs(x1[1] - x1[0])
    three = abs(x1[2] - 2 * x1[1] + x1[0])
    h2, h3 = (float(course.mti_response(app, prf, n)) for n in (2, 3))
    print(f"PRF 1 kHz: blind speeds {vb[0]:.2f} and {vb[1]:.2f} m/s; the 30 m/s target folds to {app:.3f} Hz")
    print(f"  two-pulse canceller: |H| = {20 * math.log10(h2):.1f} dB (direct |x1 - x0| = {20 * math.log10(two):.1f} dB); "
          f"three-pulse: {20 * math.log10(h3):.1f} dB (direct {20 * math.log10(three):.1f} dB)")
    cc("first blind speed lambda PRF/2 (m/s)", vb[0], c / f0 * prf / 2, 1e-9)
    cc("folded Doppler = f_d - 2 PRF (Hz)", app, fd - 2 * prf, 1e-6)
    cc("two-pulse |H| = 2|sin(pi f/PRF)|", h2, 2 * abs(math.sin(math.pi * app / prf)), 1e-9)
    cc("two-pulse |H| from the slow-time samples", two, h2, 1e-9)
    cc("three-pulse |H| = (2|sin(pi f/PRF)|)^2", h3, (2 * math.sin(math.pi * app / prf)) ** 2, 1e-9)
    cc("three-pulse |H| from the slow-time samples", three, h3, 1e-9)

    # --- 8.3 MTI improvement factor against Gaussian clutter
    sigma_f = 10.0
    rng = np.random.default_rng(8)
    m = 200_000
    clutter = course.gaussian_clutter(3, m, sigma_f, prf, 1.0, rng)
    p_in = np.mean(np.abs(clutter) ** 2)
    print(f"Gaussian clutter spectrum, sigma_f = {sigma_f:.0f} Hz (sigma_v = {sigma_f * lam / 2:.3f} m/s), "
          f"PRF 1 kHz, {m} seeded realizations:")
    approx = {2: prf ** 2 / (2 * math.pi ** 2 * sigma_f ** 2), 3: prf ** 4 / (8 * math.pi ** 4 * sigma_f ** 4)}
    for n in (2, 3):
        w = course.mti_weights(n)
        out = clutter[:, :n] @ w
        p_out = np.mean(np.abs(out) ** 2)
        i_mc = np.sum(w ** 2) * p_in / p_out
        se = i_mc * np.sqrt(2.0 / m)                 # two sample means of exponential powers
        i_exact = course.mti_improvement_factor(n, sigma_f, prf)
        print(f"  {n}-pulse: I = {10 * math.log10(i_exact):.2f} dB (exact), "
              f"{10 * math.log10(approx[n]):.2f} dB (small-sigma formula), {10 * math.log10(i_mc):.2f} dB (Monte Carlo)")
        cc(f"{n}-pulse I vs small-sigma formula (relative)", i_exact / approx[n], 1.0, 0.01)
        check(f"{n}-pulse I: Monte Carlo {i_mc:.0f} within 3 standard errors of {i_exact:.0f}",
              abs(i_mc - i_exact) <= 3 * se)

    # --- 8.4 a range-Doppler map
    prf2, n_p, n_r = 10e3, 64, 128
    targets = [(20, 30.0, 1.0), (45, -50.0, 0.5), (70, 120.0, 1.0)]
    cube = course.complex_noise((n_p, n_r), 0.01, np.random.default_rng(80))
    for gate, v, amp in targets:
        cube[:, gate] += course.slow_time_samples(gate * 15.0, v, f0, prf2, n_p, amp)
    freqs, rd = course.range_doppler_map(cube, prf2)
    v_res = prf2 / n_p * lam / 2
    v_amb = lam * prf2 / 4
    print(f"range-Doppler map: PRF 10 kHz, N = {n_p} pulses: Doppler bin {prf2 / n_p:.2f} Hz = {v_res:.3f} m/s, "
          f"unambiguous +/- {v_amb:.2f} m/s")
    for gate, v, amp in targets:
        v_meas = freqs[int(np.argmax(np.abs(rd[:, gate])))] * lam / 2
        v_fold = float(course.fold_doppler(course.doppler_shift(v, f0), prf2)) * lam / 2
        print(f"  gate {gate:3d}: true {v:+7.2f} m/s, folded {v_fold:+7.2f} m/s, map peak {v_meas:+7.2f} m/s")
        cc(f"gate {gate}: map peak within half a bin of the folded velocity", v_meas, v_fold, v_res / 2)
    cc("unambiguous velocity lambda PRF/4 (m/s)", v_amb, c / f0 * prf2 / 4, 1e-9)

    # --- 8.5 staggered PRFs and the Chinese remainder theorem
    prfs = [7e3, 8e3]
    v = 600.0
    fd5 = float(course.doppler_shift(v, f0))
    apparent = [fd5 % p for p in prfs]
    f_res = course.resolve_doppler_ambiguity(apparent, prfs, 56e3)
    print(f"staggered PRFs 7 and 8 kHz, v = {v:.0f} m/s: f_d = {fd5 / 1e3:.4f} kHz, seen as "
          f"{apparent[0] / 1e3:.4f} and {apparent[1] / 1e3:.4f} kHz; unfolded {f_res / 1e3:.4f} kHz = {f_res * lam / 2:.2f} m/s")
    cc("unfolded Doppler (Hz)", f_res, fd5, 1e-6)
    crt = course.chinese_remainder([5, 0], [7, 8])
    brute = next(x for x in range(56) if x % 7 == 5 and x % 8 == 0)
    print(f"  in 1 kHz units: x = 5 mod 7, 0 mod 8 -> x = {crt} (brute force {brute}); "
          f"unambiguous to 56 kHz = {56e3 * lam / 2:.1f} m/s")
    check("CRT matches brute force", crt == brute == 40)
    f = np.arange(1, 60001, dtype=float)
    both = np.maximum(course.mti_response(f, prfs[0]), course.mti_response(f, prfs[1]))
    first_blind = f[int(np.argmax(both < 1e-9))]
    print(f"  first common blind Doppler {first_blind / 1e3:.0f} kHz = {first_blind * lam / 2:.1f} m/s "
          f"(single PRFs: {course.blind_speed(f0, prfs[0]):.1f} and {course.blind_speed(f0, prfs[1]):.1f} m/s)")
    cc("first common blind Doppler = lcm(7, 8) kHz", first_blind, 56e3, 0.5)

    exercise_answers()
    # 1. L-band blind speed
    vb1 = float(course.blind_speed(1.3e9, 400.0))
    print(f"  ex 1: 1.3 GHz (lambda = {c / 1.3e9:.4f} m), PRF 400 Hz: first blind speed {vb1:.2f} m/s")
    folded1 = float(course.fold_doppler(course.doppler_shift(vb1, 1.3e9), 400.0))
    check("ex 1: the blind speed folds to zero Doppler (|f| < 1e-9 Hz)", abs(folded1) < 1e-9)
    cc("ex 1: blind speed (m/s)", vb1, c / 1.3e9 * 400 / 2, 1e-9)
    # 2. doubling the clutter width
    for n in (2, 3):
        i20 = course.mti_improvement_factor(n, 20.0, prf)
        i10 = course.mti_improvement_factor(n, 10.0, prf)
        a20 = prf ** 2 / (2 * math.pi ** 2 * 400) if n == 2 else prf ** 4 / (8 * math.pi ** 4 * 20.0 ** 4)
        print(f"  ex 2: sigma_f = 20 Hz, {n}-pulse: I = {10 * math.log10(i20):.2f} dB exact, "
              f"{10 * math.log10(a20):.2f} dB formula; doubling sigma_f cost {10 * math.log10(i10 / i20):.2f} dB")
        cc(f"ex 2: {n}-pulse cost of doubling sigma_f (dB) vs 10 log10 2^(2(n-1))",
           10 * math.log10(i10 / i20), 10 * math.log10(2 ** (2 * (n - 1))), 0.1)
        cc(f"ex 2: {n}-pulse I at 20 Hz (dB) vs formula", 10 * math.log10(i20), 10 * math.log10(a20), 0.1)
    # 3. Doppler resolution of 64 pulses at 10 kHz
    print(f"  ex 3: PRF/N = {prf2 / n_p:.2f} Hz = {v_res:.3f} m/s, CPI {n_p / prf2 * 1e3:.1f} ms")
    cc("ex 3: f_d of the resolution velocity = PRF/N", float(course.doppler_shift(v_res, f0)), prf2 / n_p, 1e-9)
    # 4. CRT: 2 mod 9, 3 mod 10
    x4 = course.chinese_remainder([2, 3], [9, 10])
    print(f"  ex 4: x = 2 mod 9, 3 mod 10 -> {x4} kHz = {x4 * 1e3 * lam / 2:.1f} m/s")
    check("ex 4: CRT 83 matches brute force", x4 == next(x for x in range(90) if x % 9 == 2 and x % 10 == 3) == 83)
    cc("ex 4: unfolded from PRFs 9 and 10 kHz (Hz)", course.resolve_doppler_ambiguity([2e3, 3e3], [9e3, 10e3], 90e3),
       83e3, 1e-9)
