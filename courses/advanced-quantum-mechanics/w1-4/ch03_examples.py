def _ch03_racah_cg(j1, m1, j2, m2, big_j, big_m):
    """Racah's closed-form sum for ⟨j1 m1; j2 m2|J M⟩ — the independent check."""
    if abs(m1 + m2 - big_m) > 1e-9:
        return 0.0
    f = lambda x: math.factorial(int(round(x)))
    pre = math.sqrt((2 * big_j + 1) * f(big_j + j1 - j2) * f(big_j - j1 + j2) * f(j1 + j2 - big_j)
                    / f(j1 + j2 + big_j + 1))
    pre *= math.sqrt(f(big_j + big_m) * f(big_j - big_m) * f(j1 - m1) * f(j1 + m1) * f(j2 - m2) * f(j2 + m2))
    total = 0.0
    for k in range(0, int(round(j1 + j2 - big_j)) + 1):
        args = [j1 + j2 - big_j - k, j1 - m1 - k, j2 + m2 - k, big_j - j2 + m1 + k, big_j - j1 - m2 + k]
        if min(args) < -1e-9:
            continue
        total += (-1) ** k / (f(k) * math.prod(f(a) for a in args))
    return pre * total


def chapter_3():
    from scipy import constants as _sc

    def ms(j):
        return [j - k for k in range(int(round(2 * j)) + 1)]

    # --- the Clebsch–Gordan matrices: orthogonality and Racah's formula
    js = [0.5, 1, 1.5, 2]
    worst_orth, worst_racah, count = 0.0, 0.0, 0
    for j1 in js:
        for j2 in js:
            c, labels = course.coupled_basis(j1, j2)
            worst_orth = max(worst_orth, np.max(np.abs(c.T @ c - np.eye(c.shape[0]))))
            for col, (bj, bm) in enumerate(labels):
                for a, m1 in enumerate(ms(j1)):
                    for b, m2 in enumerate(ms(j2)):
                        worst_racah = max(worst_racah, abs(c[a * len(ms(j2)) + b, col]
                                                           - _ch03_racah_cg(j1, m1, j2, m2, bj, bm)))
                        count += 1
    print(f"CG matrices for j1, j2 in {{1/2, 1, 3/2, 2}}: max |C^T C - I| "
          f"{'< 1e-13' if worst_orth < 1e-13 else worst_orth}, max deviation from Racah's formula "
          f"{'< 1e-13' if worst_racah < 1e-13 else worst_racah} over {count} coefficients")
    check("CG matrices are orthogonal", worst_orth < 1e-13)
    check("diagonalized CGs equal Racah's closed form (Condon-Shortley phases)", worst_racah < 1e-13)
    sel = [((1, 1, 1, -1, 0, 0), 1 / math.sqrt(3)), ((1, 0, 1, 0, 0, 0), -1 / math.sqrt(3)),
           ((0.5, 0.5, 0.5, -0.5, 1, 0), 1 / math.sqrt(2)), ((1, 0, 0.5, 0.5, 1.5, 0.5), math.sqrt(2 / 3))]
    for args, want in sel:
        got = course.clebsch_gordan(*args)
        check_close("<{:g} {:g}; {:g} {:g}|{:g} {:g}>".format(*args), got, want, 1e-13)

    # --- where it fails: the order of coupling flips signs
    worst_swap = 0.0
    for j1, j2 in [(1, 0.5), (1.5, 1), (2, 1)]:
        c, labels = course.coupled_basis(j1, j2)
        for bj, bm in labels:
            for m1 in ms(j1):
                m2 = bm - m1
                if abs(m2) <= j2:
                    lhs = course.clebsch_gordan(j2, m2, j1, m1, bj, bm)
                    rhs = (-1) ** int(round(j1 + j2 - bj)) * course.clebsch_gordan(j1, m1, j2, m2, bj, bm)
                    worst_swap = max(worst_swap, abs(lhs - rhs))
    a_ = course.clebsch_gordan(1, 1, 0.5, -0.5, 0.5, 0.5)
    b_ = course.clebsch_gordan(0.5, -0.5, 1, 1, 0.5, 0.5)
    print(f"order of coupling: <1 1; 1/2 -1/2|1/2 1/2> = {a_:+.6f}, <1/2 -1/2; 1 1|1/2 1/2> = {b_:+.6f}")
    check("swap rule <j2 m2; j1 m1|J M> = (-1)^(j1+j2-J) <j1 m1; j2 m2|J M>", worst_swap < 1e-13)

    # --- Wigner–Eckart: L as a vector operator on 1 x 1/2
    lx, ly, lz = (course.kron(o, np.eye(2)) for o in course.angular_momentum_matrices(1))
    sx, sy, sz = (course.kron(np.eye(3), o) for o in course.angular_momentum_matrices(0.5))
    c, labels = course.coupled_basis(1, 0.5)
    lq = {q: c.T @ op @ c for q, op in course.spherical_components(lx, ly, lz).items()}
    reduced, spread = {}, 0.0
    for jp in (1.5, 0.5):
        for jj in (1.5, 0.5):
            ratios = []
            for q in (1, 0, -1):
                for a, (ja, ma) in enumerate(labels):
                    for b, (jb, mb) in enumerate(labels):
                        if ja == jp and jb == jj:
                            cg = course.clebsch_gordan(jj, mb, 1, q, jp, ma)
                            if abs(cg) > 1e-9:
                                ratios.append(lq[q][a, b].real / cg * math.sqrt(2 * jp + 1))
                            else:
                                spread = max(spread, abs(lq[q][a, b]))
            ratios = np.array(ratios)
            spread = max(spread, np.ptp(ratios))
            reduced[(jp, jj)] = ratios.mean()
    print("Wigner-Eckart for L on (l=1) x (s=1/2): <J'||L||J> = "
          + ", ".join(f"({jp:g},{jj:g}) {v:+.6f}" for (jp, jj), v in reduced.items())
          + f"; spread of the ratios {'< 1e-13' if spread < 1e-13 else spread}")
    check("<J' M'|L_q|J M> / CG is independent of M, M', q", spread < 1e-13)
    for jj in (1.5, 0.5):
        proj = (jj * (jj + 1) + 2 - 0.75) / (2 * jj * (jj + 1))      # <L.J>/J(J+1)
        check_close(f"<{jj:g}||L||{jj:g}> = (L.J/J(J+1)) sqrt(J(J+1)(2J+1))", reduced[(jj, jj)],
                    proj * math.sqrt(jj * (jj + 1) * (2 * jj + 1)), 1e-12)

    # --- Landé g by projection onto each J multiplet
    mu = c.T @ (lz + 2 * sz) @ c
    jzc = c.T @ (lz + sz) @ c
    for jj, l_, s_ in ((1.5, 1, 0.5), (0.5, 1, 0.5)):
        idx = [k for k, (ja, _) in enumerate(labels) if ja == jj]
        block, jblock = mu[np.ix_(idx, idx)], jzc[np.ix_(idx, idx)]
        g_num = np.real(np.diag(block)[0] / np.diag(jblock)[0])
        print(f"2P_{int(2 * jj)}/2: projected (L_z + 2 S_z) = g J_z with g = {g_num:.6f}; "
              f"Lande formula {course.lande_g_factor(jj, l_, s_):.6f}")
        check(f"2P_{int(2 * jj)}/2: L_z + 2S_z is proportional to J_z in the multiplet",
              np.allclose(block, g_num * jblock, atol=1e-13))
        check_close(f"g_J(2P_{int(2 * jj)}/2) numeric vs formula", g_num, course.lande_g_factor(jj, l_, s_), 1e-13)
    check_close("g_J(2P_3/2) = 4/3", course.lande_g_factor(1.5, 1, 0.5), 4 / 3, 1e-15)

    exercise_answers()
    # 1. singlet of two spin-1
    c11, lab11 = course.coupled_basis(1, 1)
    singlet = c11[:, lab11.index((0, 0))]
    print(f"  1. |0 0> of 1 x 1 in |m1 m2> = |1,-1>, |0,0>, |-1,1>: "
          f"{[round(float(singlet[k]), 6) for k in (2, 4, 6)]}")
    check("ex1 |00> = (|1,-1> - |0,0> + |-1,1>)/sqrt 3",
          np.allclose(singlet[[2, 4, 6]], np.array([1, -1, 1]) / math.sqrt(3), atol=1e-13))
    # 2. 1 x 1/2 states with M = 1/2
    vals = [course.clebsch_gordan(1, 1, 0.5, -0.5, 1.5, 0.5), course.clebsch_gordan(1, 0, 0.5, 0.5, 1.5, 0.5),
            course.clebsch_gordan(1, 1, 0.5, -0.5, 0.5, 0.5), course.clebsch_gordan(1, 0, 0.5, 0.5, 0.5, 0.5)]
    print(f"  2. |3/2,1/2>: {vals[0]:+.6f}|1,dn> {vals[1]:+.6f}|0,up>;  |1/2,1/2>: {vals[2]:+.6f}|1,dn> "
          f"{vals[3]:+.6f}|0,up>")
    check("ex2 coefficients sqrt(1/3), sqrt(2/3), sqrt(2/3), -sqrt(1/3)",
          np.allclose(vals, [math.sqrt(1 / 3), math.sqrt(2 / 3), math.sqrt(2 / 3), -math.sqrt(1 / 3)], atol=1e-13))
    # 3. order of coupling
    print(f"  3. <1/2 -1/2; 1 1|1/2 1/2> = {b_:+.6f}")
    check_close("ex3 swapped coefficient = -sqrt(2/3)", b_, -math.sqrt(2 / 3), 1e-13)
    # 4. a 3j symbol and its orthogonality
    w3 = course.wigner_3j(1, 1, 1, 1, -1, 0)
    norm = sum(course.wigner_3j(1, 1, 1, m1, -m1, 0) ** 2 for m1 in (1, 0, -1))
    print(f"  4. (1 1 1; 1 -1 0) = {w3:.6f}; sum over m1 of (1 1 1; m1 -m1 0)^2 = {norm:.6f}")
    check_close("ex4 3j = 1/sqrt 6", w3, 1 / math.sqrt(6), 1e-13)
    check_close("ex4 3j from Racah's formula", w3, _ch03_racah_cg(1, 1, 1, -1, 1, 0) / math.sqrt(3), 1e-13)
    check_close("ex4 orthogonality sum = 1/(2 j3 + 1)", norm, 1 / 3, 1e-13)
    # 5. projection theorem in |3/2, 1/2>
    k = labels.index((1.5, 0.5))
    lz_e, sz_e = (c.T @ lz @ c)[k, k].real, (c.T @ sz @ c)[k, k].real
    print(f"  5. in |3/2,1/2>: <L_z> = {lz_e:.6f}, <S_z> = {sz_e:.6f}; g(2P_1/2) = "
          f"{course.lande_g_factor(0.5, 1, 0.5):.6f}, g(2S_1/2) = {course.lande_g_factor(0.5, 0, 0.5):.6f}")
    check_close("ex5 <L_z> = 1/3", lz_e, 1 / 3, 1e-13)
    check_close("ex5 <S_z> = 1/6", sz_e, 1 / 6, 1e-13)
    check_close("ex5 g(2P_1/2) = 2/3", course.lande_g_factor(0.5, 1, 0.5), 2 / 3, 1e-15)
    check_close("ex5 g(2S_1/2) = 2", course.lande_g_factor(0.5, 0, 0.5), 2.0, 1e-15)
    # 6. Zeeman shift of 2P_3/2, m = 3/2, at 1 T
    mub = course.bohr_magneton_frequency()
    g_e = abs(_sc.physical_constants["electron g factor"][0])
    shift = course.lande_g_factor(1.5, 1, 0.5) * 1.5 * mub * 1.0
    shift_true = course.lande_g_factor(1.5, 1, 0.5, g_s=g_e) * 1.5 * mub
    print(f"  6. mu_B/h = {mub / 1e9:.6f} GHz/T; 2P_3/2 m=3/2 at 1 T: {shift / 1e9:.4f} GHz "
          f"(g_s = {g_e:.8f}: g_J = {course.lande_g_factor(1.5, 1, 0.5, g_s=g_e):.7f}, {shift_true / 1e9:.4f} GHz)")
    check_close("ex6 mu_B/h vs CODATA (GHz/T)", mub / 1e9, _sc.physical_constants["Bohr magneton in Hz/T"][0] / 1e9, 1e-6)
    check_close("ex6 shift = 2 mu_B B / h (GHz)", shift / 1e9, 2 * _sc.physical_constants["Bohr magneton in Hz/T"][0] / 1e9, 1e-5)
    check_close("ex6 g_J with real g_s = 1 + (g_s - 1)/3", course.lande_g_factor(1.5, 1, 0.5, g_s=g_e),
                1 + (g_e - 1) / 3, 1e-14)
    # 7. Wigner–Eckart ratio
    i_m, i_p, i_h = labels.index((1.5, -0.5)), labels.index((1.5, 1.5)), labels.index((1.5, 0.5))
    ratio_l = lq[-1][i_m, i_h].real / lq[1][i_p, i_h].real
    ratio_cg = course.clebsch_gordan(1.5, 0.5, 1, -1, 1.5, -0.5) / course.clebsch_gordan(1.5, 0.5, 1, 1, 1.5, 1.5)
    print(f"  7. <3/2,-1/2|L_-1|3/2,1/2> / <3/2,3/2|L_+1|3/2,1/2> = {ratio_l:.6f}; CG ratio {ratio_cg:.6f}")
    check_close("ex7 ratio of L elements = -2/sqrt 3", ratio_l, -2 / math.sqrt(3), 1e-12)
    check_close("ex7 ratio of CGs = -2/sqrt 3", ratio_cg, -2 / math.sqrt(3), 1e-12)
