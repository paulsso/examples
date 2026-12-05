def chapter_5():
    def sig(x, n=8):
        return float(f"{x:.{n}g}")

    def wrap(a):
        return float(np.angle(np.exp(1j * a)))

    # --- Landau–Zener: the time-dependent Schrödinger equation vs the formula ----
    print("Landau-Zener, H = (alpha t/2) sigma_z + V sigma_x, hbar = 1, alpha = 1,")
    print("t in [-80, 80], 160000 exact midpoint steps; P = upper adiabatic population:")
    print("     V    P numerical    exp(-2 pi V^2/alpha)")
    for v in (0.1, 0.3, 0.5):
        p_num = course.landau_zener_numerical(v, 1.0, t_max=80.0, n_steps=160000)
        p_lz = math.exp(-2 * math.pi * v**2)
        print(f"  {v:4.1f}    {p_num:.8f}     {p_lz:.8f}")
        check_close(f"V = {v}: integrated P = exp(-2 pi V^2/alpha)", sig(p_num), p_lz, 1e-5)

    # --- Berry phase on a cone: the gauge-invariant Bargmann product -------------
    theta = math.pi / 3
    print("spin 1/2 around the cone theta = pi/3 (solid angle Omega = pi):")
    print("     N    gamma_N       gamma_N + pi/2   error ratio")
    errors = []
    for n in (8, 16, 32, 64, 128):
        g = course.berry_phase_cone(theta, n)
        errors.append(g + math.pi / 2)
        ratio = f"{errors[-2] / errors[-1]:.3f}" if len(errors) > 1 else ""
        print(f"  {n:4d}   {g:+.8f}   {errors[-1]:+.3e}       {ratio}".rstrip())
    check_close("N = 128: gamma = -Omega/2 = -pi/2", sig(errors[-1] - math.pi / 2), -math.pi / 2, 3e-4)
    check_close("error ratio for N 64 -> 128 (O(1/N^2) => 4)", sig(errors[-2] / errors[-1], 4), 4.0, 0.01)

    # --- the dynamical phase hides the geometric one -----------------------------
    print("field rotating on the cone theta = pi/3, omega0 = 1, one period of the cyclic state:")
    print("  omega   dynamical      total arg<psi0|psi_T>  geometric   -pi(1-cos theta')  geometric + pi/2")
    for w in (0.1, 0.03, 0.01):
        total, dyn, geo, cos_tp = course.rotating_field_phases(1.0, w, theta)
        e_rot = 0.5 * math.sqrt(1 - 2 * w * math.cos(theta) + w * w)     # |omega0 n - omega z|/2
        cos_exact = (math.cos(theta) - w) / (2 * e_rot)
        aa = -math.pi * (1 - cos_exact)
        print(f"  {w:5.2f}  {dyn:+11.5f}   {total:+.6f}            {geo:+.6f}   {aa:+.6f}"
              f"          {geo + math.pi / 2:+.5f}")
        check_close(f"omega = {w}: total phase = pi - E'T (rotating frame)", sig(total, 6),
                    wrap(math.pi - e_rot * 2 * math.pi / w), 2e-5)
        check_close(f"omega = {w}: geometric = -pi(1 - cos theta') (Aharonov-Anandan)",
                    sig(geo, 6), aa, 2e-5)
    check_close("omega = 0.01: geometric -> -Omega/2 = -pi/2 up to pi omega sin^2(theta)",
                sig(geo + math.pi / 2, 4), -math.pi * 0.01 * math.sin(theta) ** 2, 1e-3)

    exercise_answers()
    # 1. Landau–Zener numbers
    p1 = math.exp(-2 * math.pi * 0.2**2 / 0.5)
    a_half = 2 * math.pi * 0.2**2 / math.log(2)
    print(f"  1. V = 0.2, alpha = 0.5: P = {p1:.4f}; P = 1/2 at alpha = {a_half:.4f}")
    check_close("1. P(V = 0.2, alpha = 0.5) by integration", sig(
        course.landau_zener_numerical(0.2, 0.5, t_max=160.0, n_steps=320000), 6), 0.6049, 5e-5)
    check_close("1. P = 1/2 at alpha = 2 pi V^2/ln 2 (integrated)", sig(
        course.landau_zener_numerical(0.2, a_half, t_max=160.0, n_steps=320000), 6), 0.5, 5e-5)
    check_close("1. alpha_1/2 = 0.3626", a_half, 0.3626, 5e-5)
    # 2. adiabaticity parameter at the crossing
    v, alpha = 0.5, 1.0
    e, vec = np.linalg.eigh(v * course.SIGMA_X)                      # H(0)
    hdot = 0.5 * alpha * course.SIGMA_Z
    eta = abs(np.vdot(vec[:, 0], hdot @ vec[:, 1])) / (e[1] - e[0]) ** 2
    print(f"  2. eta = |<-|dH/dt|+>|/(E+ - E-)^2 at t = 0: {eta:.4f} (hbar alpha/(8V^2) = "
          f"{alpha / (8 * v * v):.4f}); exp(-pi/(4 eta)) = {math.exp(-math.pi / (4 * eta)):.4f},"
          f" eta = 0.1: {math.exp(-math.pi / 0.4):.3e}")
    check_close("2. eta = alpha/(8V^2) = 0.5", eta, 0.5, 1e-14)
    check_close("2. exp(-pi/(4 eta)) = exp(-2 pi V^2/alpha) = 0.2079", math.exp(-math.pi / (4 * eta)),
                0.2079, 5e-5)
    check_close("2. eta = 0.1: P = 3.88e-4", math.exp(-math.pi / 0.4), 3.88e-4, 5e-7)
    # 3. spin j: gamma = -m Omega
    g_s1 = course.berry_phase_cone(theta, 400, j=1.0)
    g_half_eq = course.berry_phase_cone(math.pi / 2, 400)
    g_one_eq = course.berry_phase_cone(math.pi / 2, 400, j=1.0)
    print(f"  3. N = 400: spin 1 at theta = pi/3: {g_s1:+.5f}; equator: spin 1/2 {g_half_eq:+.5f},"
          f" spin 1 {round(g_one_eq, 5) + 0.0:+.5f}")
    check("3. spin 1, theta = pi/3: gamma = -Omega = -pi (mod 2 pi)", abs(wrap(g_s1 + math.pi)) < 1e-4)
    check("3. spin 1/2 on the equator: gamma = -pi = +pi (mod 2 pi)", abs(wrap(g_half_eq + math.pi)) < 1e-12)
    check("3. spin 1 on the equator: gamma = -2 pi = 0 (mod 2 pi)", abs(wrap(g_one_eq)) < 1e-12)
    # 4. gauge invariance of the Bargmann product
    rng = np.random.default_rng(5)
    loop = course.spin_half_along(theta, 2 * np.pi * np.arange(64) / 64)
    regauged = loop * np.exp(2j * np.pi * rng.random(64))[:, None]
    g0, g1 = course.berry_phase_bargmann(loop), course.berry_phase_bargmann(regauged)
    print(f"  4. N = 64 loop: gamma = {g0:+.8f}; after random phases on every state: {g1:+.8f}")
    check("4. random regauging leaves the Bargmann phase unchanged (1e-12)", abs(g0 - g1) < 1e-12)
    # 5. sudden vs adiabatic doubling of a box
    x = np.linspace(0, 1, 20001)
    f = np.sqrt(2) * np.sin(np.pi * x) * np.sin(np.pi * x / 2)        # sqrt(2/L) sqrt(1/L), L = 1
    overlap = float(np.sum((f[1:] + f[:-1]) / 2) * (x[1] - x[0]))
    print(f"  5. sudden L -> 2L: |<1'|1>|^2 = {overlap**2:.5f} (32/(9 pi^2) = {32 / (9 * math.pi**2):.5f});"
          " adiabatic: 1, E -> E/4")
    check_close("5. sudden ground-state probability 32/(9 pi^2) (trapezoid overlap)", sig(overlap**2, 7),
                32 / (9 * math.pi**2), 1e-6)
    check_close("5. 32/(9 pi^2) = 0.36025", 32 / (9 * math.pi**2), 0.36025, 5e-6)
    # 6. Aharonov–Bohm
    flux = 1e-3 * 1e-12                                                # 1 mT through 1 µm²
    phase = course.aharonov_bohm_phase(flux)
    period = 2 * math.pi * course.HBAR / (course.E_CHARGE * 1e-12)
    print(f"  6. 1 mT through 1 um^2: e Phi/hbar = {phase:.4f} rad; field period h/(eA) = "
          f"{period * 1e3:.4f} mT")
    check_close("6. phase = 2 pi Phi/(h/e), h/e = 4.135667696e-15 Wb (exact SI)", sig(phase, 8),
                2 * math.pi * flux / 4.135667696e-15, 1e-7)
    check_close("6. AB period h/(eA) = 4.1357 mT", period * 1e3, 4.1357, 5e-5)
    # 7. Chern numbers of the two-band lattice model d = (sin kx, sin ky, m + cos kx + cos ky)
    def d_of(m):
        return lambda kx, ky: (np.sin(kx), np.sin(ky), m + np.cos(kx) + np.cos(ky))

    def degree(m, n=400):                    # (1/4pi) ∫ d̂·(∂x d̂ × ∂y d̂), midpoint rule
        k = -np.pi + 2 * np.pi * (np.arange(n) + 0.5) / n
        kx, ky = np.meshgrid(k, k, indexing="ij")
        d = np.array(d_of(m)(kx, ky))
        dx = np.array([np.cos(kx), 0 * kx, -np.sin(kx)])
        dy = np.array([0 * kx, np.cos(ky), -np.sin(ky)])
        dens = np.einsum("i...,i...->...", d, np.cross(dx, dy, axis=0)) / np.linalg.norm(d, axis=0) ** 3
        return float(dens.sum() * (2 * np.pi / n) ** 2 / (4 * np.pi))

    cherns = {m: course.chern_number_lattice(d_of(m), n_k=40) for m in (-3, -1, 1, 3)}
    print("  7. lower-band Chern number, 40 x 40 plaquettes: "
          + ", ".join(f"m = {m:+d}: {round(c) + 0:+d}" for m, c in cherns.items()))
    for m, c in cherns.items():
        check_close(f"7. m = {m:+d}: C = -(degree of the map d-hat) = {-round(degree(m)):+d}",
                    round(c, 9) + 0.0, -round(degree(m), 6) + 0.0, 1e-9)
