def chapter_8():
    import itertools
    from scipy import constants as sc
    from scipy import linalg

    # --- (a) Pauli algebra σᵢσⱼ = δᵢⱼ + i εᵢⱼₖ σₖ, all nine products
    levi = np.zeros((3, 3, 3))
    for perm in itertools.permutations(range(3)):
        levi[perm] = np.linalg.det(np.eye(3)[list(perm)])
    dev = max(np.max(np.abs(course.PAULI[i] @ course.PAULI[j]
                            - (i == j) * course.SIGMA_0
                            - 1j * sum(levi[i, j, k] * course.PAULI[k] for k in range(3))))
              for i in range(3) for j in range(3))
    print(f"  max |σᵢσⱼ − δᵢⱼ − iεᵢⱼₖσₖ| over the 9 products: {dev:.1e}")
    check("Pauli product rule holds exactly", dev == 0.0)
    sx, sy, sz = course.spin_operators()
    check("[S_x, S_y] = iħS_z (ħ = 1), exactly", np.max(np.abs(course.commutator(sx, sy) - 1j * sz)) == 0.0)
    check("S² = (3/4)ħ² · 1, exactly", np.max(np.abs(sx @ sx + sy @ sy + sz @ sz - 0.75 * np.eye(2))) == 0.0)

    # --- (b) states on the Bloch sphere: θ = 60°, φ = 0.4
    th, ph = np.pi / 3, 0.4
    st = course.spin_state(th, ph)
    n_hat = np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])
    n_sigma = sum(c * s for c, s in zip(n_hat, course.PAULI))
    p_up = abs(st[0]) ** 2
    print(f"  |n+⟩ at θ = 60°: P(S_z = +ħ/2) = {p_up:.6f}; Bloch vector {np.array2string(course.bloch_vector(st), precision=6, floatmode='fixed')}")
    check_close("P(+z) = cos²(θ/2)", p_up, math.cos(th / 2) ** 2, 1e-14)
    check("n̂·σ |n+⟩ = +|n+⟩", np.max(np.abs(n_sigma @ st - st)) < 1e-14)
    check("Bloch vector of |n+⟩ is n̂", np.max(np.abs(course.bloch_vector(st) - n_hat)) < 1e-14)

    # --- (c) sequential Stern–Gerlach: prepare +z, filter +x, measure z
    up = np.array([1.0, 0.0], dtype=complex)
    after_x = course.spin_projector(np.pi / 2, 0.0) @ up
    p_x = np.vdot(after_x, after_x).real
    p_down = np.vdot(course.spin_projector(np.pi, 0.0) @ after_x, course.spin_projector(np.pi, 0.0) @ after_x).real
    p_upz = np.vdot(course.spin_projector(0.0, 0.0) @ after_x, course.spin_projector(0.0, 0.0) @ after_x).real
    print(f"  z+ → x filter passes {p_x:.4f}; then z: +z {p_upz:.4f}, −z {p_down:.4f} of the original beam")
    check_close("fraction through the x filter = 1/2", p_x, 0.5, 1e-14)
    check_close("fraction ending as −z = ½·½", p_down, 0.25, 1e-14)
    check("without the x filter, −z fraction = 0 (to 1e-30)",
          float(np.linalg.norm(course.spin_projector(np.pi, 0.0) @ up) ** 2) < 1e-30)

    # --- (d) rotations and the spinor sign
    axis = [1.0, 1.0, 0.0]
    n_ax = np.array(axis) / math.sqrt(2)
    print("  rotation about (1,1,0)/√2:   angle   R₀₀ = cos(angle/2)")
    for ang, want in ((np.pi / 2, math.cos(np.pi / 4)), (2 * np.pi, -1.0), (4 * np.pi, 1.0)):
        r = course.spin_rotation(ang, axis)
        r_exp = linalg.expm(-0.5j * ang * sum(c * s for c, s in zip(n_ax, course.PAULI)))
        print(f"                              {ang / np.pi:3.1f}π     {r[0, 0].real:+.6f}")
        check(f"R({ang / np.pi:.1f}π) = expm(−i angle n̂·σ/2) to 1e-14", np.max(np.abs(r - r_exp)) < 1e-14)
        check_close(f"R({ang / np.pi:.1f}π)₀₀ = cos(angle/2)", r[0, 0].real, want, 1e-14)
    check("R(2π) = −1 to 1e-15", np.max(np.abs(course.spin_rotation(2 * np.pi, axis) + np.eye(2))) < 1e-15)
    check("R_y(θ)|+z⟩ = |n̂(θ, 0)+⟩", np.max(np.abs(course.spin_rotation(th, [0, 1, 0]) @ up - course.spin_state(th, 0.0))) < 1e-15)

    # --- (e) Larmor precession, H = ω S_z, ω = 2π (one period per time unit)
    om = 2 * np.pi
    hz = om * sz
    plus_x = course.spin_state(np.pi / 2, 0.0)
    worst = 0.0
    for t in (0.1, 0.25, 0.5, 0.8):
        b = course.bloch_vector(course.evolve(hz, plus_x, t))
        worst = max(worst, np.max(np.abs(b - [np.cos(om * t), np.sin(om * t), 0.0])))
    check("⟨σ⟩(t) = (cos ωt, sin ωt, 0) to 1e-13", worst < 1e-13)
    one_turn = course.evolve(hz, plus_x, 1.0)
    print(f"  after one Larmor period: Bloch vector back to (1, 0, 0), state ratio ψ(T)/ψ(0) = "
          f"{np.array2string((one_turn / plus_x).real, precision=6, floatmode='fixed')}")
    check("Bloch vector at t = T is (1, 0, 0) to 1e-13", np.max(np.abs(course.bloch_vector(one_turn) - [1, 0, 0])) < 1e-13)
    check("ψ(T) = −ψ(0) after one full precession", np.max(np.abs(one_turn + plus_x)) < 1e-13)
    check("ψ(2T) = +ψ(0) after two", np.max(np.abs(course.evolve(hz, plus_x, 2.0) - plus_x)) < 1e-13)

    # --- (f) gyromagnetic ratios from g-factors (CODATA 2022)
    g_e = sc.physical_constants["electron g factor"][0]
    g_p = sc.physical_constants["proton g factor"][0]
    gam_e = course.gyromagnetic_ratio(g_e, course.MU_B)
    gam_p = course.gyromagnetic_ratio(g_p, course.MU_N)
    f_e = course.larmor_frequency(gam_e, 1.0)
    f_p = course.larmor_frequency(gam_p, 1.0)
    print(f"  electron: g = {g_e:.8f}, γ/2π = {f_e / 1e9:.6f} GHz/T; at 0.35 T: {course.larmor_frequency(gam_e, 0.35) / 1e9:.4f} GHz")
    print(f"  proton:   g = {g_p:.8f}, γ/2π = {f_p / 1e6:.5f} MHz/T; at 3 T: {course.larmor_frequency(gam_p, 3.0) / 1e6:.3f} MHz")
    print(f"  γ_e/γ_p = {gam_e / gam_p:.3f}")
    check_close("electron γ/2π vs CODATA listed value (MHz/T)", f_e / 1e6,
                sc.physical_constants["electron gyromag. ratio in MHz/T"][0], 1e-4)
    check_close("proton γ/2π vs CODATA listed value (MHz/T)", f_p / 1e6,
                sc.physical_constants["proton gyromag. ratio in MHz/T"][0], 1e-7)
    check_close("γ_e/γ_p = (|g_e|/g_p)(m_p/m_e)", gam_e / gam_p, abs(g_e) / g_p * course.M_P / course.M_E, 1e-6)

    exercise_answers()
    p_tilt = float(abs(np.vdot(course.spin_state(np.radians(120), 0.0), up)) ** 2)
    print(f"  1. analyzer at 120° to +z: P(+) = {p_tilt:.6f}")
    check_close("1. cos²(60°) = 1/4", p_tilt, 0.25, 1e-14)
    n_filters = 9
    state, total = up, 1.0
    for k in range(1, n_filters + 1):
        proj = course.spin_projector(k * np.pi / n_filters, 0.0)
        state = proj @ state
    total = np.vdot(state, state).real
    print(f"  2. {n_filters} filters stepping from +z to −z: transmitted {total:.6f}")
    check_close("2. cos^(2N)(π/2N) with N = 9", total, math.cos(np.pi / (2 * n_filters)) ** (2 * n_filters), 1e-13)
    gam_n = course.gyromagnetic_ratio(sc.physical_constants["neutron g factor"][0], course.MU_N)
    t_neutron = 1 / course.larmor_frequency(gam_n, 0.01)
    print(f"  3. neutron in 10 mT: γ/2π = {course.larmor_frequency(gam_n, 1.0) / 1e6:.4f} MHz/T, "
          f"one 2π precession takes {t_neutron * 1e6:.4f} μs, a 4π one {2 * t_neutron * 1e6:.4f} μs")
    check_close("3. period vs CODATA γ_n/2π (in μs)", t_neutron * 1e6,
                1 / (sc.physical_constants["neutron gyromag. ratio in MHz/T"][0] * 0.01), 1e-6)
