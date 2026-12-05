def chapter_9():
    alpha, mc2 = course.ALPHA, course.MC2_EV
    ghz = course.EV / course.H_PLANCK / 1e9            # eV -> GHz
    cm1 = course.EV / (course.H_PLANCK * course.C_LIGHT) / 100   # eV -> cm^-1

    def dirac(n, j, z=1):  # exact Dirac energy minus mc², eV (closed form, without cancellation)
        d = (z * alpha) ** 2 / (j + 0.5 + math.sqrt((j + 0.5) ** 2 - (z * alpha) ** 2))
        return mc2 * math.expm1(-0.5 * math.log1p((z * alpha / (n - d)) ** 2))

    print("  (a) n = 2 fine structure, first-order pieces in micro-eV")
    unit = (course.RYDBERG_EV / 4) ** 2 / mc2
    want = {"2s1/2": -2.5, "2p1/2": -2.5, "2p3/2": -0.5}   # (E_n²/mc²)(3 − 4n/(j+½))/2
    for name, l, j in (("2s1/2", 0, 0.5), ("2p1/2", 1, 0.5), ("2p3/2", 1, 1.5)):
        rel, so, dar = course.fine_structure_terms(2, l, j)
        tot = rel + so + dar
        print(f"  {name}: relativistic {rel * 1e6:9.4f}  spin-orbit {so * 1e6:8.4f}  "
              f"Darwin {dar * 1e6:7.4f}  total {tot * 1e6:8.4f}")
        check_close(f"{name} total in units of E_2^2/mc^2", tot / unit, want[name], 1e-12)
        e_fs = course.fine_structure_energy(2, j)
        check_close(f"{name} formula vs exact Dirac, O(alpha^6 mc^2) (micro-eV)", e_fs * 1e6, dirac(2, j) * 1e6, 1e-2)
    split = course.fine_structure_energy(2, 1.5) - course.fine_structure_energy(2, 0.5)
    print(f"  2p3/2 - 2p1/2: {split * 1e6:.4f} micro-eV = {split * ghz:.4f} GHz = {split * cm1:.5f} cm^-1")
    check_close("2p splitting (GHz) = alpha^4 mc^2/32", split * ghz, alpha**4 * mc2 / 32 * ghz, 1e-9)
    check_close("2p splitting from exact Dirac (GHz)", split * ghz, (dirac(2, 1.5) - dirac(2, 0.5)) * ghz, 2e-3)

    print("  (b) 2p in a field: H = xi L.S + mu_B B (L_z + 2 S_z), slopes dE/dB in mu_B")
    xi = 2 * split / 3                                  # ξ(½ − (−1)) = ΔE_fs
    w0 = course.zeeman_levels(0.0, xi)
    check_close("B = 0: lowest level / xi (j = 1/2: L.S = -1)", w0[0] / xi, -1.0, 1e-12)
    check_close("B = 0: highest level / xi (j = 3/2: L.S = +1/2)", w0[-1] / xi, 0.5, 1e-12)
    weak = np.round(course.zeeman_slopes(1e-6, xi), 4)
    strong = np.round(course.zeeman_slopes(1e3, xi), 4)
    print("  weak field  (1e-6 T):", " ".join(f"{x:+.4f}" for x in weak))
    print("  strong field (1e3 T):", " ".join(f"{x:+.4f}" for x in strong))
    landé = sorted([4 / 3 * m for m in (1.5, 0.5, -0.5, -1.5)] + [2 / 3 * m for m in (0.5, -0.5)])
    check("weak-field slopes = g_J m_j (4/3 for 2p3/2, 2/3 for 2p1/2)",
          np.allclose(np.sort(weak), landé, atol=1e-3))
    check("strong-field slopes = m_l + 2 m_s (Paschen-Back)",
          np.allclose(np.sort(strong), sorted([2, 1, 0, 0, -1, -2]), atol=1e-2))
    b_star = split / course.MU_B_EV_PER_T
    print(f"  crossover field B* = dE_fs / mu_B = {b_star:.4f} T")
    check_close("B* (T) from alpha^4 mc^2/(32 mu_B)", b_star, alpha**4 * mc2 / 32 / course.MU_B_EV_PER_T, 1e-9)

    print("  (c) the 21 cm line")
    f_bare = course.hydrogen_hyperfine_frequency(1, reduced_mass=False, anomaly=False) / 1e6
    f_red = course.hydrogen_hyperfine_frequency(1, reduced_mass=True, anomaly=False) / 1e6
    f_full = course.hydrogen_hyperfine_frequency(1) / 1e6
    print(f"  g_p = {course.G_PROTON:.7f}: bare {f_bare:.3f} MHz, reduced mass {f_red:.3f} MHz, "
          f"with a_e {f_full:.3f} MHz; measured 1420.406 MHz")
    mu_b, mu_n = _ch09_const("Bohr magneton"), _ch09_const("nuclear magneton")
    f_si = 4 * _ch09_const("vacuum mag. permeability") / (3 * math.pi * course.A0**3) * mu_b \
        * course.G_PROTON * mu_n / course.H_PLANCK / 1e6   # (2μ₀/3) g_e μ_B g_p μ_N |ψ(0)|², g_e = 2
    check_close("bare formula vs Fermi contact term in SI (MHz)", f_bare, f_si, 1e-6)
    check_close("corrected vs measured 1420.405751768 MHz (rel)", f_full / 1420.405751768, 1.0, 1e-4)
    wavelength = course.C_LIGHT / (f_full * 1e6) * 100
    print(f"  wavelength {wavelength:.3f} cm")
    check_close("wavelength (cm) vs c / 1420.405751768 MHz", wavelength, course.C_LIGHT / 1420.405751768e6 * 100, 0.01)

    exercise_answers()
    # 1. n = 3 intervals
    f31 = (course.fine_structure_energy(3, 1.5) - course.fine_structure_energy(3, 0.5)) * ghz
    f32 = (course.fine_structure_energy(3, 2.5) - course.fine_structure_energy(3, 1.5)) * ghz
    print(f"  ex1: n=3 intervals {f31:.4f} GHz (j=1/2-3/2), {f32:.4f} GHz (j=3/2-5/2)")
    check_close("ex1 j=1/2-3/2 = alpha^2 Ry/54 (GHz)", f31, alpha**2 * course.RYDBERG_EV / 54 * ghz, 1e-9)
    check_close("ex1 ratio 3:1", f31 / f32, 3.0, 1e-9)
    # 3. Landé factors and a Zeeman shift
    gs = [course.zeeman_weak_field_shift(l, 0.5, j, 1, 1.0) / course.MU_B_EV_PER_T
          for l, j in ((0, 0.5), (1, 0.5), (1, 1.5))]
    print("  ex3: g_J(2s1/2, 2p1/2, 2p3/2) =", " ".join(f"{g:.6f}" for g in gs))
    check("ex3 g_J = 2, 2/3, 4/3", np.allclose(gs, [2, 2 / 3, 4 / 3], atol=1e-12))
    shift = course.zeeman_weak_field_shift(1, 0.5, 1.5, 1.5, 0.1) * ghz
    print(f"  ex3: 2p3/2 m=3/2 shift at 0.1 T: {shift:.4f} GHz (mu_B/h = {course.MU_B_EV_PER_T * ghz:.4f} GHz/T)")
    check_close("ex3 shift = 2 mu_B (0.1 T)/h (GHz)", shift, 2 * _ch09_const("Bohr magneton") * 0.1 / course.H_PLANCK / 1e9, 1e-9)
    # 4. the m_j = 1/2 block at B*
    x = 1.5
    closed = [(x - 0.5) / 2 + s * math.sqrt(((x + 0.5) / 2) ** 2 + 0.5) for s in (1, -1)]
    lv, sv = course.lsj_operators(1)
    mj = np.real(np.diag(lv[2] + sv[2]))
    hb = course.zeeman_hamiltonian(b_star, xi)
    sub = np.isclose(mj, 0.5)
    block = np.linalg.eigvalsh(hb[np.ix_(sub, sub)]) / xi
    print(f"  ex4: m_j = 1/2 levels at B*: {block[1]:.6f} xi, {block[0]:.6f} xi")
    check("ex4 block eigenvalues = closed form 0.5 +- sqrt(1.5)", np.allclose(block[::-1], closed, atol=1e-12))
    # 5. linear Stark effect
    z2 = course.hydrogen_z_matrix_element(2, 0, 2, 1)
    stark = abs(z2) * 1e5 * course.A0 * ghz   # |⟨z⟩| e E in eV at E = 1e5 V/m, then GHz
    print(f"  ex5: <2s|z|2p0> = {z2:.8f} a0; 3 e E a0 at 1e5 V/m = {stark:.4f} GHz")
    check_close("ex5 <2s|z|2p0> = -3 a0", z2, -3.0, 1e-9)
    check_close("ex5 shift (GHz) = 3 e E a0 / h", stark, 3 * course.E_CHARGE * 1e5 * course.A0 / course.H_PLANCK / 1e9, 1e-6)
    e_lamb = 1e5 * 1.057845 / stark
    print(f"  ex5: 3 e E a0 equals the 1057.8 MHz Lamb splitting at E = {e_lamb:.3g} V/m")
    check_close("ex5 field (V/m) = h (1057.845 MHz)/(3 e a0)", e_lamb,
                course.H_PLANCK * 1.057845e9 / (3 * course.E_CHARGE * course.A0), 1e-3)
    # 6. polarizability
    a_tot, e1, contrib = course.polarizability_1s_pseudospectrum()
    z12 = course.hydrogen_z_matrix_element(1, 0, 2, 1)
    a2p = 2 * z12**2 / 0.375
    k = np.arange(2, 20001, dtype=float)       # exact |<1s|r|kp>|² (Bethe–Salpeter), in logs
    r2 = np.exp(8 * math.log(2) + 7 * np.log(k) + (2 * k - 5) * np.log(k - 1) - (2 * k + 5) * np.log(k + 1))
    bound = float(np.sum(2 * r2 / 3 / (0.5 - 0.5 / k**2)))
    quad = [3 * course.hydrogen_z_matrix_element(1, 0, int(m), 1) ** 2 for m in k[:7]]
    check("ex6 closed-form |<1s|r|np>|^2 = quadrature for n = 2..8", np.allclose(quad, r2[:7], rtol=1e-8))
    print(f"  ex6: alpha_d = {a_tot:.4f} a0^3 (grid); 2p alone {a2p:.4f}; all bound p states {bound:.4f}"
          f" ({bound / 4.5:.1%})")
    check_close("ex6 pseudospectrum alpha_d vs Dalgarno-Lewis 9/2", a_tot, 4.5, 2e-3)
    check_close("ex6 <1s|z|2p0> = 128 sqrt2/243 a0", z12, 128 * math.sqrt(2) / 243, 1e-10)
    check_close("ex6 bound-state sum: Lyman f-sum 1 - continuum, f_bound = 0.5650", float(np.sum(2 / 3 * r2 * (0.5 - 0.5 / k**2))), 0.5650, 1e-4)
    # 7. 2s hyperfine
    f2s = 1420.405751768 / 8
    print(f"  ex7: 2s hyperfine = 1420.4058/8 = {f2s:.3f} MHz; measured 177.557 MHz")
    check_close("ex7 n^-3 scaling vs measured 177.556834 MHz (rel)", f2s / 177.556834, 1.0, 5e-5)
    breit = 5 / 8 * alpha**2
    print(f"  ex7: measured/predicted - 1 = {177.556834 / f2s - 1:.3e}; Breit (5/8) alpha^2 = {breit:.3e}")
    check_close("ex7 residual vs (5/8) alpha^2 (ppm)", (177.556834 / f2s - 1) * 1e6, breit * 1e6, 2.0)
    check_close("ex7 module n=2 / n=1 ratio", course.hydrogen_hyperfine_frequency(2) / course.hydrogen_hyperfine_frequency(1), 0.125, 1e-15)
    # 8. Bethe's Lamb shift estimate
    lamb = course.lamb_shift_s_leading(2, 2.811769893) / 1e6
    print(f"  ex8: leading-order 2S shift {lamb:.1f} MHz; measured 2s1/2-2p1/2 1057.8 MHz")
    check_close("ex8 estimate within 2% of 1057.845 MHz (rel)", lamb / 1057.845, 1.0, 0.02)


def _ch09_const(name):
    from scipy import constants
    return constants.physical_constants[name][0]
