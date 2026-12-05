def chapter_2():
    # --- the chain of masses and springs is a lattice Klein-Gordon field ------
    length, m = 10.0, 1.0
    k3 = 6 * np.pi / length                            # the j = 3 mode of the ring
    w_cont = math.sqrt(k3**2 + m**2)
    print(f"  ring of length L = {length:g}, m = 1; mode k = 6 pi/L, continuum omega = sqrt(k^2 + m^2) = {w_cont:.6f}")
    print("      N      a    omega_3 (eigenvalue of K)   omega_3/omega - 1   -k^4 a^2/(24 omega^2)")
    errs = []
    for n in (20, 40, 80):
        a = length / n
        w = np.sqrt(np.linalg.eigvalsh(course.lattice_kg_stiffness(n, a, m)))
        ks = 2 * np.pi * np.fft.fftfreq(n, d=a)
        check(f"N = {n}: all {n} eigenfrequencies = sqrt(m^2 + (2/a)^2 sin^2(ka/2)) to 1e-10",
              np.max(np.abs(w - np.sort(course.lattice_kg_dispersion(ks, a, m)))) < 1e-10)
        w3 = w[5]                                      # sorted: k = 0, ±1, ±2, ±3, ...
        rel = w3 / w_cont - 1
        lead = -k3**4 * a**2 / (24 * w_cont**2)
        errs.append(rel)
        print(f"  {n:5d}  {a:5.3f}        {w3:.8f}              {rel:+.5e}          {lead:+.5e}")
        check_close(f"N = {n}: omega_3 vs closed form", w3,
                    math.sqrt(m**2 + (2 / a * math.sin(k3 * a / 2)) ** 2), 1e-10)
    print(f"  error ratios N=20/40: {errs[0] / errs[1]:.4f}, N=40/80: {errs[1] / errs[2]:.4f} (a^2 -> 4)")
    check_close("N = 80: error / leading term -k^4 a^2/(24 omega^2)", errs[2] /
                (-k3**4 * (length / 80) ** 2 / (24 * w_cont**2)), 1.0, 2e-3)
    check_close("error ratio N=40/80 -> 4", errs[1] / errs[2], 4.0, 0.02)

    # --- Noether charges under a symplectic integrator ------------------------
    n, a, lam = 256, 0.1, 1.0
    x = a * (np.arange(n) - n // 2)
    k0 = 2.0
    w0 = math.sqrt(k0**2 + m**2)
    phi0 = np.exp(-x**2 / 2) * np.exp(1j * k0 * x)     # wave packet, positive frequency
    v0 = -1j * w0 * phi0
    q0 = course.lattice_field_charge(phi0, v0, a)
    print(f"  complex phi^4 lattice field: N = {n}, a = {a}, m = 1, lambda = {lam}, packet k0 = 2, t = 0..20")
    print(f"    Q(0) = {q0:.6f}  (2 omega0 sqrt(pi) = {2 * w0 * math.sqrt(math.pi):.6f})")
    check_close("Q(0) = 2 omega0 * integral |phi|^2 dx = 2 omega0 sqrt(pi)", q0, 2 * w0 * math.sqrt(math.pi), 1e-9)
    drift = []
    for dt in (0.02, 0.01):
        _, _, en, qs = course.leapfrog_field(phi0, v0, dt, int(round(20 / dt)), a, m, lam, record_every=1)
        drift.append(np.max(np.abs(en - en[0])) / en[0])
        print(f"    dt = {dt}: E(0) = {en[0]:.6f}, max |E(t) - E(0)|/E(0) = {drift[-1]:.4e}")
        check(f"dt = {dt}: charge conserved to 1e-13 (relative)", np.max(np.abs(qs - qs[0])) < 1e-13 * abs(q0))
    print(f"    energy-error ratio dt = 0.02 vs 0.01: {drift[0] / drift[1]:.3f} (second order -> 4)")
    check_close("energy error is O(dt^2): ratio", drift[0] / drift[1], 4.0, 0.05)
    check("energy error bounded: below 2e-4 at dt = 0.02", drift[0] < 2e-4)

    # linear case: leapfrog is exact for the dispersion cos(theta) = 1 - dt^2 omega^2/2
    dt, steps = 0.02, 1000
    phi_n, _ = course.leapfrog_field(phi0, v0, dt, steps, a, m, 0.0)
    ks = 2 * np.pi * np.fft.fftfreq(n, d=a)
    wk = course.lattice_kg_dispersion(ks, a, m)
    th = np.arccos(1 - dt**2 * wk**2 / 2)
    p0, q0k = np.fft.fft(phi0), np.fft.fft(v0)
    pred = np.fft.ifft(p0 * np.cos(steps * th) + dt * q0k * np.sin(steps * th) / np.sin(th))
    exact = np.fft.ifft(p0 * np.cos(wk * steps * dt) + q0k * np.sin(wk * steps * dt) / wk)
    print(f"    lambda = 0, t = 20: max |phi - exact| = {np.max(np.abs(phi_n - exact)):.2e} (phase error)")
    check("lambda = 0: leapfrog = modes with cos(theta) = 1 - dt^2 omega^2/2, to 1e-10",
          np.max(np.abs(phi_n - pred)) < 1e-10)
    check_close("lambda = 0: that phase error, from the two closed forms", np.max(np.abs(phi_n - exact)),
                np.max(np.abs(pred - exact)), 1e-9)

    # --- the canonical vs the Belinfante tensor of the Maxwell field ----------
    da = course.em_gradient_for_fields([1, 0, 0], [0, 1, 0])
    tc, tb = course.em_canonical_stress_tensor(da), course.em_belinfante_stress_tensor(da)
    print("  Maxwell field, uniform E = x, B = y (A0 = -E.x, A = B x x/2):")
    print(f"    canonical : T00 = {tc[0, 0]:+.3f}, T03 = {tc[0, 3]:+.3f}, T30 = {tc[3, 0]:+.3f},"
          f" max|T - T^T| = {np.max(np.abs(tc - tc.T)):.3f}")
    print(f"    Belinfante: T00 = {tb[0, 0]:+.3f}, T03 = {tb[0, 3]:+.3f}, T30 = {tb[3, 0]:+.3f},"
          f" max|T - T^T| = {np.max(np.abs(tb - tb.T)):.3f}, trace = {np.trace(course.METRIC @ tb):+.3f}")
    check_close("Belinfante T00 = (E^2 + B^2)/2", tb[0, 0], 1.0, 1e-14)
    check_close("Belinfante T03 = (E x B)_z", tb[0, 3], 1.0, 1e-14)
    check_close("canonical T03 - T30 (asymmetry)", tc[0, 3] - tc[3, 0], 0.5, 1e-14)
    gauge = np.zeros((4, 4))
    gauge[0, 1] = gauge[1, 0] = 0.7                    # d_mu d_nu Lambda for Lambda = 0.7 t x
    check("gauge change A -> A + dLambda moves T_canonical", np.max(np.abs(
        course.em_canonical_stress_tensor(da + gauge) - tc)) > 0.5)
    check("... and leaves T_Belinfante unchanged (to 1e-14)", np.max(np.abs(
        course.em_belinfante_stress_tensor(da + gauge) - tb)) < 1e-14)
    rng = np.random.default_rng(2)
    da = rng.normal(size=(4, 4))
    f_up = course.METRIC @ course.em_field_strength(da) @ course.METRIC
    e_vec = -f_up[0, 1:]
    b_vec = -np.array([f_up[2, 3], f_up[3, 1], f_up[1, 2]])
    tb = course.em_belinfante_stress_tensor(da)
    check("random gradient: T00 = (E^2+B^2)/2, T0i = (E x B)_i, traceless, symmetric (1e-13)",
          abs(tb[0, 0] - 0.5 * (e_vec @ e_vec + b_vec @ b_vec)) < 1e-13
          and np.max(np.abs(tb[0, 1:] - np.cross(e_vec, b_vec))) < 1e-13
          and abs(np.trace(course.METRIC @ tb)) < 1e-13 and np.max(np.abs(tb - tb.T)) < 1e-13)

    exercise_answers()
    w_max = math.sqrt(1 + 4 / 0.1**2)
    print(f"  1. a = 0.1, m = 1: omega_max = {w_max:.4f}, leapfrog stable for dt < 2/omega_max = {2 / w_max:.5f}")
    check_close("1. omega_max = sqrt(m^2 + 4/a^2) = sqrt(401)", w_max, math.sqrt(401), 1e-12)
    check("1. leapfrog at dt = 0.0995 stays bounded, at dt = 0.1005 blows up (lambda = 0)",
          _ch02_max_amplitude(0.0995) < 10 and _ch02_max_amplitude(0.1005) > 1e3)


def _ch02_max_amplitude(dt):
    """Largest |phi| after 400 leapfrog steps from a single-site kick (a = 0.1, m = 1)."""
    phi = np.zeros(64, dtype=complex)
    phi[32] = 1.0
    out, _ = course.leapfrog_field(phi, np.zeros(64, dtype=complex), dt, 400, 0.1, 1.0, 0.0)
    return float(np.max(np.abs(out)))
