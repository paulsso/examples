def chapter_12():
    from scipy import constants as sc

    def r8(x):
        return float(f"{x:.8g}")

    mu, lam = 2.0, 0.5
    print(f"  O(N) potential -mu^2|phi|^2/2 + lam|phi|^4/4, mu = {mu}, lam = {lam}: minimize from a seeded start,")
    print("  then diagonalize the finite-difference Hessian there")
    for n in [1, 2, 3, 4]:
        vmin = course.mexican_hat_minimum(n, mu, lam, seed=n)
        m2 = course.mexican_hat_spectrum(n, mu, lam, seed=n)
        zeros = int(np.sum(np.abs(m2) < 1e-5))
        heavy = m2[np.abs(m2) >= 1e-5]
        print(f"    N = {n}: |v| = {np.linalg.norm(vmin):.8f}, massless modes {zeros}, "
              f"massive m^2 = {', '.join(f'{x:.6f}' for x in heavy)}")
        check(f"N = {n}: |v| = mu/sqrt(lam), N - 1 Goldstones, one m^2 = 2 mu^2",
              abs(np.linalg.norm(vmin) - mu / np.sqrt(lam)) < 1e-8 and zeros == n - 1
              and heavy.size == 1 and abs(heavy[0] - 2 * mu**2) < 1e-5)

    e, v = 0.3, 5.0
    m2 = course.gauge_boson_mass_matrix([e * np.eye(1)], [v / np.sqrt(2)])
    print(f"  Abelian Higgs, e = {e}, v = {v}: m_A = {np.sqrt(m2[0, 0]):.6f} (e v = {e * v})")
    check_close("Abelian Higgs photon mass = e v", r8(np.sqrt(m2[0, 0])), e * v, 1e-9)

    vev = course.electroweak_vev()
    print(f"  v = (sqrt2 G_F)^(-1/2) = {vev:.2f} GeV")
    check_close("v [GeV] from G_F = 1.1663787e-5 GeV^-2", r8(vev), 1 / np.sqrt(np.sqrt(2) * 1.1663787e-5), 1e-4)
    ew = course.electroweak_tree_level(1 / 128.9)
    sw2 = ew["sin2_theta_w"]
    print(f"  inputs alpha(M_Z) = 1/128.9, G_F, M_Z = {course.M_Z_GEV} GeV ->  sin^2 theta_W = {sw2:.4f}, "
          f"g = {ew['g']:.4f}, g' = {ew['g_prime']:.4f}")
    check_close("sin^2(2 theta_W) = 4 pi alpha/(sqrt2 G_F M_Z^2)", r8(4 * sw2 * (1 - sw2)),
                4 * np.pi / 128.9 / (np.sqrt(2) * 1.1663787e-5 * course.M_Z_GEV**2), 1e-7)
    m2 = course.gauge_boson_mass_matrix(ew["generators"], course.higgs_doublet_vacuum(vev))
    w, vecs = np.linalg.eigh(m2)
    masses = np.sqrt(np.clip(w, 0, None))
    print("  4x4 mass matrix of (W1, W2, W3, B) from |D Phi|^2: masses " + ", ".join(f"{x:.4f}" for x in masses) + " GeV")
    m_w, m_z = masses[1], masses[3]
    check("one massless state (the photon), W1 and W2 degenerate", masses[0] < 1e-4 and abs(masses[1] - masses[2]) < 1e-9)
    check_close("m_W = g v/2 [GeV]", r8(m_w), ew["g"] * vev / 2, 1e-5)
    check_close("m_Z reproduces the input M_Z [GeV]", r8(m_z), course.M_Z_GEV, 1e-5)
    rho = m_w**2 / (m_z**2 * (1 - sw2))
    print(f"  rho = m_W^2/(m_Z^2 cos^2 theta_W) = {rho:.8f}")
    check_close("rho = 1 at tree level", r8(rho), 1.0, 1e-9)
    photon = vecs[:, 0] * np.sign(vecs[3, 0])
    print(f"  photon = {photon[2]:.4f} W3 + {photon[3]:.4f} B   (sin theta_W = {np.sqrt(sw2):.4f}, cos = {np.sqrt(1 - sw2):.4f})")
    check("photon = sin(theta_W) W3 + cos(theta_W) B",
          np.allclose(photon, [0, 0, np.sqrt(sw2), np.sqrt(1 - sw2)], atol=1e-8))
    m_w_meas = sc.physical_constants["W to Z mass ratio"][0] * course.M_Z_GEV
    sw2_os = 1 - sc.physical_constants["W to Z mass ratio"][0] ** 2
    print(f"  measured m_W = {m_w_meas:.3f} GeV (tree level {m_w:.2f}, {100 * (m_w_meas / m_w - 1):.2f}% low); "
          f"on-shell sin^2 theta_W = {sw2_os:.4f}")
    check("tree-level m_W within 1% of the measured value", abs(m_w / m_w_meas - 1) < 0.01)
    m_w0 = course.electroweak_tree_level(sc.fine_structure)["m_w"]
    print(f"  with alpha(0) = 1/137.036 instead: m_W = {m_w0:.2f} GeV ({100 * (m_w0 / m_w_meas - 1):+.2f}%)")
    s2_0 = 4 * np.pi * sc.fine_structure / (np.sqrt(2) * 1.1663787e-5 * course.M_Z_GEV**2)
    check_close("m_W with alpha(0) = M_Z cos(theta_W) [GeV]", r8(m_w0),
                course.M_Z_GEV * np.sqrt(1 - (1 - np.sqrt(1 - s2_0)) / 2), 1e-5)
    check_close("on-shell sin^2 = 1 - (m_W/m_Z)^2 vs CODATA weak mixing angle", r8(sw2_os),
                sc.physical_constants["weak mixing angle"][0], 1e-3)
    dof_before = 4 + 4 * 2
    dof_after = 1 + 3 * 3 + 2
    print(f"  degrees of freedom: doublet 4 + four massless vectors 8 = {dof_before}; "
          f"h 1 + W+, W-, Z 9 + photon 2 = {dof_after}")
    check("degrees of freedom conserved: 3 Goldstones eaten", dof_before == dof_after == 12)

    exercise_answers()
    # 1. complex triplet with |phi|-only potential: O(6) -> O(5)
    m2_6 = course.mexican_hat_spectrum(6, mu, lam, seed=6)
    g6 = int(np.sum(np.abs(m2_6) < 1e-5))
    print(f"  1. complex triplet (O(6) -> O(5)): {g6} Goldstones = dim U(3) - dim U(2) = 9 - 4")
    check("ex 1: 5 Goldstones", g6 == 5 == 9 - 4)
    # 2. lambda and mu from m_h = 125.2 GeV
    m_h = 125.2
    lam_h, mu_h = m_h**2 / (2 * vev**2), m_h / np.sqrt(2)
    print(f"  2. m_h = {m_h} GeV: lambda = {lam_h:.4f}, mu = {mu_h:.2f} GeV")
    check_close("ex 2: v = mu/sqrt(lambda) recovered", r8(mu_h / np.sqrt(lam_h)), vev, 1e-5)
    check_close("ex 2: lambda = G_F m_h^2/sqrt2", r8(lam_h), 1.1663787e-5 * m_h**2 / np.sqrt(2), 1e-7)
    # 3. Q = T3 + Y leaves the vacuum invariant
    q_op = course.SIGMA_Z / 2 + 0.5 * course.SIGMA_0
    qphi = np.linalg.norm(q_op @ course.higgs_doublet_vacuum(vev))
    print(f"  3. |Q Phi_0| = {qphi:.1f}")
    check("ex 3: Q Phi_0 = 0", qphi == 0.0)
    # 4. Abelian Higgs mass ratio
    lam4 = 0.1
    ratio = (e * v) / (np.sqrt(2 * lam4) * v)
    print(f"  4. e = {e}, lambda = {lam4}: m_A/m_h = {ratio:.4f}")
    check_close("ex 4: m_A/m_h = e/sqrt(2 lambda)", r8(ratio), 0.3 / np.sqrt(0.2), 1e-7)
