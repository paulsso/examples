def chapter_3():
    from scipy import integrate
    c_exact = 299792458.0
    # --- the conducting sphere: Mie series across the three regions -------------
    kas = np.array([0.05, 0.1, 0.2, 0.5, 1.0, 1.028, 2.0, 5.0, 10.0, 20.0, 50.0])
    mie = course.sphere_rcs_normalized(kas)
    ref = np.array([_ch03_mie_recurrence(x) for x in kas])
    print("  conducting sphere, sigma/(pi a^2) from the Mie series:")
    print("      ka     sigma/pi a^2    9 (ka)^4     region")
    for x, s in zip(kas, mie):
        region = "Rayleigh" if x < 0.5 else ("resonance" if x < 10 else "optical")
        print(f"    {x:6.3f}   {s:12.6g}   {9 * x**4:10.4g}    {region}")
    check("Mie series (scipy Bessel) = independent recurrence implementation to 1e-9 (relative)",
          float(np.max(np.abs(mie / ref - 1))) < 1e-9)
    dev = mie[:2] / (9 * kas[:2] ** 4) - 1
    print(f"  Rayleigh: sigma/(9 (ka)^4 pi a^2) - 1 = {dev[0]:.3e} (ka = 0.05), {dev[1]:.3e} (ka = 0.1); ratio {dev[1] / dev[0]:.3f}")
    check_close("ka = 0.05: sigma/pi a^2 -> 9 (ka)^4 (relative)", mie[0] / (9 * kas[0] ** 4), 1.0, 1e-3)
    check_close("Rayleigh correction is O((ka)^2): deviation ratio for ka x 2", dev[1] / dev[0], 4.0, 0.01)
    q = course.sphere_scattering_efficiency(np.array([0.05, 100.0]))
    print(f"  total scattering: Q(0.05)/(10/3 (ka)^4) = {q[0] / (10 / 3 * 0.05**4):.5f}; Q(100) = {q[1]:.4f} (-> 2)")
    check_close("Rayleigh total scattering (10/3)(ka)^4 (relative)", q[0] / (10 / 3 * 0.05**4), 1.0, 1e-3)
    check_close("optical: total scattering -> 2 pi a^2 (extinction paradox)", q[1], 2.0, 0.01)
    check_close("optical: ka = 50 backscatter -> pi a^2", mie[-1], 1.0, 0.01)
    xs = np.linspace(0.9, 1.2, 3001)
    pk = course.sphere_rcs_normalized(xs)
    i = int(np.argmax(pk))
    print(f"  resonance peak: sigma/pi a^2 = {pk[i]:.4f} at ka = {xs[i]:.3f} (lambda = {2 * math.pi / xs[i]:.3f} a)")
    check_close("resonance peak value, recurrence implementation", pk[i], _ch03_mie_recurrence(xs[i]), 1e-9)
    check("peak exceeds the optical value by > 5 dB", 10 * math.log10(pk[i]) > 5)

    # --- a 10 cm sphere at three frequencies ------------------------------------
    a = 0.10
    print("  sphere a = 10 cm:")
    for f in (100e6, 477e6, 10e9):
        s = float(course.sphere_rcs(a, f))
        print(f"    f = {f / 1e6:7.0f} MHz  ka = {2 * math.pi * a * f / c_exact:7.3f}  sigma = {s:.4e} m^2 = {10 * math.log10(s):+7.2f} dBsm")
    s_lo = [float(course.sphere_rcs(a, f)) for f in (50e6, 100e6)]
    print(f"    Rayleigh: sigma(100 MHz)/sigma(50 MHz) = {s_lo[1] / s_lo[0]:.3f} (lambda^-4: 16)")
    check_close("lambda^-4 law at ka ~ 0.1-0.2 (to the O((ka)^2) correction)", s_lo[1] / s_lo[0], 16.0, 0.1)
    check_close("optical: 10 GHz sphere -> pi a^2 dBsm", 10 * math.log10(float(course.sphere_rcs(a, 10e9))),
                10 * math.log10(math.pi * a**2), 0.2)

    # --- plate and trihedral ----------------------------------------------------
    f0 = 10e9
    lam = c_exact / f0
    plate = float(course.flat_plate_rcs(1.0, f0))
    tri = float(course.trihedral_rcs(1.0, f0))
    print(f"  10 GHz: 1 m x 1 m plate {10 * math.log10(plate):.2f} dBsm; trihedral, 1 m edges {10 * math.log10(tri):.2f} dBsm")
    check_close("plate 4 pi A^2/lam^2 (dBsm)", 10 * math.log10(plate), 10 * math.log10(4 * math.pi / lam**2), 1e-9)
    check_close("trihedral = plate of effective area a^2/sqrt(3)", tri, float(course.flat_plate_rcs(1 / math.sqrt(3), f0)), 1e-6)
    th = np.radians([0.0, 0.5, 1.0, 2.0])
    po = course.rect_plate_rcs(1.0, 1.0, th, f0)
    num = np.array([_ch03_po_plate(1.0, 1.0, t, lam) for t in th])
    null = math.degrees(math.asin(lam / 2))
    print("  plate tilted by theta (physical optics):  " + ", ".join(
        f"{math.degrees(t):.3f} deg: {10 * math.log10(max(p, 1e-30)):+.2f} dBsm" for t, p in zip(th, po)))
    print(f"    first null at sin(theta) = lam/(2a): {null:.3f} deg")
    check("PO closed form = numerical surface integral (midpoint rule) to 1e-5 relative",
          bool(np.all(np.abs(po - num) <= 1e-5 * num)))
    check_close("null of the closed form at theta = asin(lam/2a)",
                float(course.rect_plate_rcs(1.0, 1.0, math.asin(lam / 2), f0)), 0.0, 1e-9)

    # --- Swerling fluctuations ---------------------------------------------------
    pd, pfa = 0.9, 1e-6
    eta = -math.log(pfa)
    print(f"  single pulse, P_d = {pd}, P_fa = 1e-6: required mean SNR")
    req = {}
    for case in (0, 1, 3):
        req[case] = course.swerling_required_snr_db(pd, pfa, case)
    for case in (0, 1, 3):
        print(f"    Swerling {case}: {req[case]:6.2f} dB  (fluctuation loss {req[case] - req[0]:+.2f} dB)")
    check_close("Swerling 1 closed form: SNR = ln P_fa/ln P_d - 1 (dB)", req[1],
                10 * math.log10(math.log(pfa) / math.log(pd) - 1), 1e-8)
    for case, dof in ((1, 1), (3, 2)):
        s = 10 ** (req[case] / 10)
        avg = integrate.quad(lambda p: float(course.marcum_q(math.sqrt(2 * p), math.sqrt(2 * eta)))
                             * p ** (dof - 1) * math.exp(-p * dof / s) / math.gamma(dof) * (dof / s) ** dof,
                             0, np.inf, limit=200)[0]
        check_close(f"Swerling {case}: Marcum Q averaged over the chi-square({2 * dof}) SNR density", avg, pd, 1e-7)
    rng = np.random.default_rng(3)
    n_mc = 40000
    for case in (1, 3):
        p_mc = course.monte_carlo_detection_probability(10 ** (req[case] / 10), pfa, n_mc, swerling=case, rng=rng)
        se = math.sqrt(pd * (1 - pd) / n_mc)
        print(f"    Monte Carlo, Swerling {case}, {n_mc} trials at {req[case]:.2f} dB: P_d = {p_mc:.4f} (3 s.e. = {3 * se:.4f})")
        check_close(f"Swerling {case}: Monte Carlo P_d within 3 standard errors", p_mc, pd, 3 * se)
    lo = {case: course.swerling_required_snr_db(0.3, pfa, case) for case in (0, 1)}
    print(f"  at P_d = 0.3: Swerling 0 {lo[0]:.2f} dB, Swerling 1 {lo[1]:.2f} dB (fluctuation helps)")
    check_close("Swerling 1 at P_d = 0.3, closed form (dB)", lo[1], 10 * math.log10(math.log(pfa) / math.log(0.3) - 1), 1e-8)
    check("below some P_d the fluctuating target needs less SNR", lo[1] < lo[0])

    exercise_answers()
    s_ray = 9 * math.pi * (2 * math.pi / 0.1) ** 4 * 1e-3**6
    print(f"  1. 1 mm conducting sphere at lam = 10 cm, ka = {2 * math.pi * 1e-3 / 0.1:.4f} (Rayleigh 9 pi k^4 a^6): {s_ray:.4e} m^2"
          f" = {10 * math.log10(s_ray):.2f} dBsm")
    check_close("1. Rayleigh formula vs the Mie series (relative)", s_ray / float(course.sphere_rcs(1e-3, c_exact / 0.1)),
                1.0, 1e-3)
    s2 = 10 * math.log10(math.log(pfa) / math.log(0.5) - 1)
    print(f"  2. Swerling 1, P_d = 0.5, P_fa = 1e-6: {s2:.2f} dB")
    check_close("2. root of P_fa^(1/(1+S)) = 0.5", course.swerling_required_snr_db(0.5, pfa, 1), s2, 1e-8)
    edge = (3 * 10 ** (30 / 10) * lam**2 / (4 * math.pi)) ** 0.25
    print(f"  3. trihedral of 30 dBsm at 10 GHz: edge {edge:.4f} m")
    check_close("3. trihedral_rcs(edge) = 30 dBsm", 10 * math.log10(float(course.trihedral_rcs(edge, f0))), 30.0, 1e-9)


def _ch03_mie_recurrence(x):
    """Backscatter sigma/(pi a^2) of a conducting sphere, with the spherical Bessel
    functions from recurrences (Miller's downward recurrence for j_n, upward for
    y_n) instead of scipy: an independent implementation of the Mie series."""
    nmax = int(x + 4 * x ** (1 / 3) + 2)
    start = nmax + 20 + int(x)
    j = np.zeros(start + 2)
    j[start] = 1e-300
    for n in range(start, 0, -1):
        j[n - 1] = (2 * n + 1) / x * j[n] - j[n + 1]
        if abs(j[n - 1]) > 1e250:
            j[n - 1:] *= 1e-250
    j0, j1 = math.sin(x) / x, math.sin(x) / x**2 - math.cos(x) / x
    j *= (j0 / j[0]) if abs(j0) > abs(j1) else (j1 / j[1])
    y = np.zeros(nmax + 1)
    y[0], y[1] = -math.cos(x) / x, -math.cos(x) / x**2 - math.sin(x) / x
    for n in range(1, nmax):
        y[n + 1] = (2 * n + 1) / x * y[n] - y[n - 1]
    h = j[:nmax + 1] + 1j * y
    total = 0j
    for n in range(1, nmax + 1):
        an = j[n] / h[n]
        bn = (x * j[n - 1] - n * j[n]) / (x * h[n - 1] - n * h[n])    # [x z_n]' = x z_{n-1} - n z_n
        total += (-1) ** n * (2 * n + 1) * (an - bn)
    return abs(total) ** 2 / x**2


def _ch03_po_plate(a, b, theta, lam, n=4000):
    """Physical-optics RCS of an a x b plate tilted by theta: 4 pi/lam^2 |cos(theta) *
    integral of exp(i 2k x sin(theta)) over the plate|^2, by the midpoint rule."""
    x = (np.arange(n) + 0.5) / n * a - a / 2
    integral = np.sum(np.exp(2j * (2 * math.pi / lam) * x * math.sin(theta))) * (a / n) * b
    return 4 * math.pi / lam**2 * abs(math.cos(theta) * integral) ** 2
