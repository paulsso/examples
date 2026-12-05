def chapter_9():
    from fractions import Fraction

    # --- the algebra for j = 1, 3/2, 2 ----------------------------------------
    print("angular-momentum matrices (units of hbar), basis m = j..-j:")
    for j in (1, 1.5, 2):
        jx, jy, jz = course.angular_momentum_matrices(j)
        err = max(np.abs(course.commutator(jx, jy) - 1j * jz).max(),
                  np.abs(course.commutator(jy, jz) - 1j * jx).max(),
                  np.abs(course.commutator(jz, jx) - 1j * jy).max())
        j2 = jx @ jx + jy @ jy + jz @ jz
        casimir = np.linalg.eigvalsh(j2)
        spec_jx = np.linalg.eigvalsh(jx)
        print(f"  j = {str(Fraction(j)):>3}: dim {jx.shape[0]}, J^2 eigenvalues "
              f"{casimir.min():.6f}..{casimir.max():.6f}, J_x spectrum "
              + " ".join(f"{round(e, 4) + 0.0:+.4f}" for e in spec_jx[::-1]))
        check(f"j = {Fraction(j)}: [J_i, J_j] = i eps_ijk J_k to 1e-13", err < 1e-13)
        check(f"j = {Fraction(j)}: J^2 = j(j+1) = {j * (j + 1):g} times the identity",
              np.abs(j2 - j * (j + 1) * np.eye(jx.shape[0])).max() < 1e-13)
        check(f"j = {Fraction(j)}: J_x has the J_z spectrum j..-j (rotational symmetry)",
              np.allclose(spec_jx[::-1], j - np.arange(jx.shape[0]), atol=1e-12))
    sx, sy, sz = course.angular_momentum_matrices(0.5)
    check("j = 1/2: (J_x, J_y, J_z) = sigma/2 (Chapter 8's Pauli matrices)",
          all(np.allclose(2 * s, p) for s, p in zip((sx, sy, sz), course.PAULI)))

    # --- spherical harmonics: orthonormality and the differential L+ ----------
    gram, labels = course.spherical_harmonic_gram(4)
    dev = np.abs(gram - np.eye(len(labels))).max()
    print(f"spherical harmonics l <= 4: {len(labels)} functions, quadrature "
          f"{4 + 2} x {2 * 4 + 2} points, max |G - I| {'below' if dev < 1e-13 else 'ABOVE'} 1e-13")
    check("(lmax + 1)^2 = 25 harmonics for lmax = 4", len(labels) == 25)
    check("int Y*_lm Y_l'm' dOmega = delta (Gauss-Legendre x trapezoid, exact)", dev < 1e-13)
    th, ph = 0.7, 1.9
    y10 = course.spherical_harmonic(1, 0, th, ph)
    y11 = course.spherical_harmonic(1, 1, th, ph)
    check_close("Y_1^0(0.7, 1.9) = sqrt(3/4pi) cos(theta)", y10.real,
                math.sqrt(3 / (4 * math.pi)) * math.cos(th), 1e-14)
    check("Y_1^1 = -sqrt(3/8pi) sin(theta) e^{i phi} (Condon-Shortley sign)",
          abs(y11 + math.sqrt(3 / (8 * math.pi)) * math.sin(th) * np.exp(1j * ph)) < 1e-14)
    # L+ = e^{i phi}(d/dtheta + i cot(theta) d/dphi) applied by central differences
    l, m, d = 2, 0, 1e-5
    theta = np.linspace(0.3, 2.8, 6)
    y = lambda t, p: course.spherical_harmonic(l, m, t, p)
    dth = (y(theta + d, ph) - y(theta - d, ph)) / (2 * d)
    dph = (y(theta, ph + d) - y(theta, ph - d)) / (2 * d)
    lplus = np.exp(1j * ph) * (dth + 1j / np.tan(theta) * dph)
    ratio = lplus / course.spherical_harmonic(l, m + 1, theta, ph)
    jp, _ = course.angular_momentum_ladders(2)
    print(f"L+ Y_2^0 / Y_2^1 by finite differences: {ratio.real.mean():.8f} "
          f"(matrix element <2,1|L+|2,0> = {jp[1, 2].real:.8f})")
    check_close("differential L+ Y_2^0 = sqrt(6) Y_2^1", ratio.real.mean(), math.sqrt(6), 1e-8)
    check("the matrix element agrees: <2,1|J+|2,0> = sqrt(6)", abs(jp[1, 2] - math.sqrt(6)) < 1e-14)

    # --- the radial equation: 3D isotropic oscillator -------------------------
    print("3D oscillator V = r^2/2 (hbar = m = omega = 1), radial FD, r_max = 10, n = 1500:")
    levels = {}
    for l in range(3):
        w, _, r, h = course.radial_levels_uniform(lambda r: 0.5 * r**2, l, 10.0, 1500, k=3)
        levels[l] = w
        print(f"  l = {l}: " + "  ".join(f"{e:.6f}" for e in w)
              + "   exact " + "  ".join(f"{2 * nr + l + 1.5:.1f}" for nr in range(3)))
        exact = np.array([2 * nr + l + 1.5 for nr in range(3)])
        check(f"l = {l}: E = 2 n_r + l + 3/2 to 1e-4 (h = {h:.5f})", np.abs(w - exact).max() < 1e-4)
    gap = abs(levels[0][1] - levels[2][0])
    print(f"  accidental degeneracy N = 2: E(n_r=1, l=0) - E(n_r=0, l=2) = {gap:.1e}")
    check("l = 0 and l = 2 agree at E = 7/2 to the O(h^2) discretization error", gap < 1e-4)

    # --- where intuition fails: the vector-model cone and Delta L_x -----------
    print("vector model: L can never point along z")
    for l in (1, 2, 10):
        ang = math.degrees(course.vector_model_angle(l, l))
        jx, jy, jz = course.angular_momentum_matrices(l)
        top = np.zeros(2 * l + 1); top[0] = 1                  # |l, m = l>
        dlx = math.sqrt(course.expectation(jx @ jx, top).real - course.expectation(jx, top).real ** 2)
        dly = math.sqrt(course.expectation(jy @ jy, top).real)
        print(f"  l = {l:2d}, m = l: cone angle {ang:.2f} deg, Delta L_x = {dlx:.4f} hbar, "
              f"Delta L_x Delta L_y = {dlx * dly:.4f} hbar^2")
        check_close(f"l = {l}: cone angle arccos(l/sqrt(l(l+1)))", ang,
                    math.degrees(math.atan(1 / math.sqrt(l))), 1e-10)
        check_close(f"l = {l}: Delta L_x = hbar sqrt(l/2)", dlx, math.sqrt(l / 2), 1e-12)
        check_close(f"l = {l}: Robertson bound |<L_z>|/2 = l/2 saturated", dlx * dly, l / 2, 1e-12)

    exercise_answers()
    jx, _, _ = course.angular_momentum_matrices(1)
    w, v = np.linalg.eigh(jx)
    probs = np.abs(v[:, -1]) ** 2
    print(f"  Ex 2: J_x = +1 eigenvector, P(m = 1, 0, -1) = {probs[0]:.4f} {probs[1]:.4f} {probs[2]:.4f}")
    check("Ex 2: P = 1/4, 1/2, 1/4", np.allclose(probs, [0.25, 0.5, 0.25], atol=1e-12))
    jx, _, _ = course.angular_momentum_matrices(2)
    state = np.zeros(5); state[1] = 1                          # |2, m = 1>
    lx2 = course.expectation(jx @ jx, state).real
    print(f"  Ex 3: <L_x^2> in |2,1> = {lx2:.6f} hbar^2")
    check_close("Ex 3: <L_x^2> = (l(l+1) - m^2)/2 = 5/2", lx2, 2.5, 1e-12)
    count = sum(2 * l + 1 for nr in range(4) for l in range(4) if 2 * nr + l == 3)
    print(f"  Ex 4: degeneracy of the 3D oscillator level N = 3: {count}")
    check("Ex 4: (N+1)(N+2)/2 = 10", count == 10)
