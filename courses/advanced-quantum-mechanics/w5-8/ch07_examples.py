def chapter_7():
    from scipy import special

    def sig(x, n=8):
        return float(f"{x:.{n}g}")

    # --- Bohr–Sommerfeld with the Maslov ½: oscillator and quartic ---------------
    ho = course.bohr_sommerfeld_energies(lambda x: 0.5 * np.asarray(x) ** 2, 6, 0.0, -20.0, 20.0)
    dev = np.abs(ho - (np.arange(6) + 0.5)).max()
    print(f"V = x^2/2 (hbar = m = omega = 1): Bohr-Sommerfeld E_0..E_5 = "
          + " ".join(f"{e:.10f}" for e in ho[:3]) + " ...")
    check("oscillator: oint p dx = 2 pi (n + 1/2) gives n + 1/2 exactly (1e-12)", dev < 1e-12)

    quartic = lambda x: np.asarray(x) ** 4
    n_max = 21
    wkb = course.bohr_sommerfeld_energies(quartic, n_max, 0.0, -5.0, 5.0)
    exact = course.grid_energies(quartic, 12.0, 3000, n_max)
    integral = special.gamma(0.25) * special.gamma(1.5) / (4 * special.gamma(1.75))  # ∫₀¹√(1−u⁴)du
    closed = (np.pi * (np.arange(n_max) + 0.5) / (2 * math.sqrt(2) * integral)) ** (4 / 3)
    print("V = x^4: exact (grid, h = 0.002 and 0.001, Richardson) vs Bohr-Sommerfeld:")
    print("    n    exact          WKB            rel. error    rel. error x (n + 1/2)^2")
    for n in (0, 1, 2, 5, 10, 20):
        rel = (wkb[n] - exact[n]) / exact[n]
        print(f"   {n:2d}   {exact[n]:12.7f}   {wkb[n]:12.7f}   {rel:+.3e}    {rel * (n + 0.5) ** 2:+.4f}")
    check_close("grid E_0 = 2^(-2/3) x 1.0603620905 (ground state of p^2 + x^4)", sig(exact[0], 9),
                2 ** (-2 / 3) * 1.0603620904841829, 2e-8)
    check("numerical Bohr-Sommerfeld = closed form [pi(n + 1/2)/(2 sqrt2 I)]^(4/3) (1e-11)",
          np.abs(wkb - closed).max() < 1e-11)
    rel10 = (wkb[10] - exact[10]) / exact[10] * 10.5**2
    rel20 = (wkb[20] - exact[20]) / exact[20] * 20.5**2
    check_close("relative error falls like (n + 1/2)^-2: scaled error n = 20 vs n = 10", sig(rel20 / rel10, 4),
                1.0, 0.01)

    # --- double-well tunneling splitting -----------------------------------------
    print("double well V = (x^2 - a^2)^2/(8a^2), omega = 1: splitting E_1 - E_0")
    print("    a    S_0      exact          instanton      naive WKB      exact/instanton")
    for a in (2.0, 3.0, 4.0, 5.0):
        lev = course.grid_energies(lambda x: course.double_well_potential(x, a), 2 * a + 16, 3000, 2)
        split = lev[1] - lev[0]
        inst = course.double_well_splitting_instanton(a)
        naive = course.double_well_splitting_wkb(a)
        s0 = 2 * a * a / 3
        print(f"   {a:3.1f}  {s0:6.3f}   {split:.6e}   {inst:.6e}   {naive:.6e}   {split / inst:.4f}")
        if a == 5.0:
            check_close("a = 5: exact/instanton = 1 - 71/(72 S_0) + O(S_0^-2)", sig(split / inst, 6),
                        1 - 71 / (72 * s0), 5e-3)
    a40, s40 = 40.0, 2 * 40.0**2 / 3                         # both splittings underflow: compare logs
    x0 = math.sqrt(a40**2 - math.sqrt(8 * a40**2 * 0.5))
    theta40 = course.wkb_action(lambda x: course.double_well_potential(x, a40), 0.5, -x0, x0,
                                n_nodes=400, forbidden=True)
    ratio40 = math.exp(s40 - theta40 - math.log(math.pi) - math.log(4 * a40 / math.sqrt(math.pi)))
    print(f"  a = 40 (S_0 = 1066.7): naive WKB / instanton = {ratio40:.5f}; sqrt(e/pi) = "
          f"{math.sqrt(math.e / math.pi):.5f}")
    check_close("the textbook WKB prefactor is off by sqrt(e/pi) as S_0 -> infinity", sig(ratio40, 6),
                math.sqrt(math.e / math.pi), 1e-3)

    # --- alpha decay: the Gamow factor and Geiger–Nuttall -----------------------
    year = 365.25 * 86400
    emitters = [("Th-232", 88, 228, 4.082, 1.405e10 * year), ("U-238", 90, 234, 4.270, 4.468e9 * year),
                ("Ra-226", 86, 222, 4.871, 1600 * year), ("Po-210", 82, 206, 5.407, 138.376 * 86400),
                ("Rn-222", 84, 218, 5.590, 3.8235 * 86400), ("Po-214", 82, 210, 7.833, 164.3e-6)]
    print("alpha decay, R = 1.2 (A_d^(1/3) + 4^(1/3)) fm, assault rate v/(2R):")
    print("  nucleus   Q/MeV   Z_d/sqrt(Q)   2G/ln10   log10 t1/2: model   measured")
    gaps, measured = [], []
    for name, z, a_d, q, t_half in emitters:
        mu = 4 * a_d * 931.494 / (4 + a_d)
        radius = 1.2 * (a_d ** (1 / 3) + 4 ** (1 / 3))
        two_g = course.gamow_exponent(2, z, q, radius, mu)
        model = course.alpha_decay_log10_half_life(z, a_d, q)
        gaps.append(model - math.log10(t_half))
        measured.append(math.log10(t_half))
        print(f"  {name:7s}  {q:6.3f}    {z / math.sqrt(q):7.3f}     {two_g / math.log(10):6.2f}"
              f"       {model:+7.2f}        {math.log10(t_half):+7.2f}")
        if name == "U-238":
            e2 = course.ALPHA * course.HBARC_MEV_FM
            b = 2 * z * e2 / q
            num = 2 * course.wkb_action(lambda r: 2 * z * e2 / np.asarray(r), q, radius, b,
                                        mass=mu, hbar=course.HBARC_MEV_FM, n_nodes=400, forbidden=True)
            check_close("U-238: 2G closed form = Gauss-Legendre barrier integral", sig(two_g, 8), num, 1e-6)
    span = max(measured) - min(measured)
    print(f"  measured half-lives span {span:.1f} decades; model - measured within "
          f"{min(gaps):+.2f} .. {max(gaps):+.2f}")
    check("one Gamow factor spans 21 decades of half-life to within 1.5 decades",
          span > 21 and max(abs(g) for g in gaps) < 1.5)

    exercise_answers()
    # 1. where WKB fails near a linear turning point (hbar = m = F = 1)
    x_fail = 0.5
    lam_dot = 1.0 / (2 * x_fail) ** 1.5                     # |d(hbar/p)/dx| = hbar m F/p^3
    airy_len = (1 / 2) ** (1 / 3)
    print(f"  1. |d lambda-bar/dx| = 1 at |x| = {x_fail} (Airy length (hbar^2/2mF)^(1/3) = {airy_len:.4f})")
    check_close("1. |d lambda-bar/dx| = 1 at |x| = 1/2", lam_dot, 1.0, 1e-15)
    check_close("1. Airy length 0.7937", airy_len, 0.7937, 5e-5)
    # 2. Langer-corrected hydrogen
    worst = 0.0
    for l in range(3):
        langer = lambda r, l=l: -1 / np.asarray(r) + (l + 0.5) ** 2 / (2 * np.asarray(r) ** 2)
        e = course.bohr_sommerfeld_energies(langer, 3, (l + 0.5) ** 2, 1e-8, 1e5)
        worst = max(worst, np.abs(e + 0.5 / (np.arange(3) + l + 1) ** 2).max())
    print(f"  2. Langer (l + 1/2)^2, n_r = 0..2, l = 0..2: max |E_BS + 1/(2n^2)| "
          f"{'below' if worst < 1e-10 else 'ABOVE'} 1e-10 hartree")
    check("2. radial Bohr-Sommerfeld with Langer's l(l+1) -> (l+1/2)^2 is exact for hydrogen", worst < 1e-10)
    # 3. the quartic WKB constants
    c_wkb = (math.pi / (2 * math.sqrt(2) * integral)) ** (4 / 3)
    print(f"  3. I = int_0^1 sqrt(1 - u^4) du = {integral:.5f}, E_n ~ {c_wkb:.5f} (n + 1/2)^(4/3);"
          f" n = 0: {wkb[0]:.4f} vs {exact[0]:.4f} ({(wkb[0] - exact[0]) / exact[0]:+.1%})")
    check_close("3. I = Gamma(1/4)^2/(6 sqrt(2 pi)) = 0.87402", integral,
                special.gamma(0.25) ** 2 / (6 * math.sqrt(2 * math.pi)), 1e-14)
    check_close("3. c = 1.37651", c_wkb, 1.37651, 5e-6)
    check_close("3. n = 0 relative error -18.2%", sig((wkb[0] - exact[0]) / exact[0], 4), -0.182, 5e-4)
    # 4. Morse: exact Bohr–Sommerfeld
    d_morse = 10.0
    morse = lambda x: d_morse * (1 - np.exp(-np.asarray(x))) ** 2
    bs_m = course.bohr_sommerfeld_energies(morse, 4, 0.0, -3.0, 60.0, e_max=d_morse)
    grid_m = course.grid_energies(lambda x: morse(np.asarray(x) + 16.0), 40.0, 3000, 5)
    w0 = math.sqrt(2 * d_morse)
    formula = w0 * (np.arange(4) + 0.5) - w0**2 * (np.arange(4) + 0.5) ** 2 / (4 * d_morse)
    print("  4. Morse D = 10, a = 1: E_n = " + ", ".join(f"{e:.4f}" for e in bs_m)
          + f"; bound states n < sqrt(2D) - 1/2 = {w0 - 0.5:.3f}; grid E_4 = {grid_m[4]:.3f} > D")
    check("4. Bohr-Sommerfeld = omega(n + 1/2) - omega^2 (n + 1/2)^2/(4D) (1e-10)",
          np.abs(bs_m - formula).max() < 1e-10)
    check("4. grid eigenvalues agree (1e-6)", np.abs(grid_m[:4] - formula).max() < 1e-6)
    check("4. four bound states: the grid's fifth level lies above D", grid_m[4] > d_morse)
    # 5. the quantum bouncer: one hard wall, Maslov index 3/4
    zeros = -special.ai_zeros(3)[0]
    bounce = (1.5 * math.pi * (np.arange(1, 4) - 0.25)) ** (2 / 3)
    print("  5. bouncer, units (hbar^2 m g^2/2)^(1/3): exact " + ", ".join(f"{z:.4f}" for z in zeros)
          + "; WKB n - 1/4: " + ", ".join(f"{b:.4f}" for b in bounce)
          + f"; n = 1 error {(bounce[0] - zeros[0]) / zeros[0]:+.2%}")
    check_close("5. n = 1: Airy zero 2.3381", zeros[0], 2.3381, 5e-5)
    check_close("5. n = 1: WKB 2.3203", bounce[0], 2.3203, 5e-5)
    check_close("5. n = 1 relative error -0.76%", sig((bounce[0] - zeros[0]) / zeros[0], 3), -0.0076, 5e-5)
    # 6. Geiger–Nuttall slope from the leading Gamow term
    mu218 = 4 * 218 * 931.494 / 222
    slope = 4 * math.pi * course.ALPHA * math.sqrt(mu218 / 2) / math.log(10)
    g1 = course.gamow_exponent(2, 84, 5.0, 1e-9, mu218)
    g2 = course.gamow_exponent(2, 84, 6.0, 1e-9, mu218)
    slope_num = (g1 - g2) / math.log(10) / (84 / math.sqrt(5.0) - 84 / math.sqrt(6.0))
    print(f"  6. R -> 0: d(2G/ln10)/d(Z_d/sqrt Q) = {slope_num:.4f} MeV^(1/2) (4 pi alpha sqrt(mu c^2/2)/ln10"
          f" = {slope:.4f}, mu c^2 = {mu218:.1f} MeV)")
    check_close("6. slope 1.703", sig(slope_num, 6), slope, 1e-5)
    check_close("6. slope = 1.703", slope, 1.703, 5e-4)
    # 7. the instanton correction at a = 3
    lev3 = course.grid_energies(lambda x: course.double_well_potential(x, 3.0), 22.0, 3000, 2)
    inst3 = course.double_well_splitting_instanton(3.0)
    corr3 = inst3 * (1 - 71 / (72 * 6.0))
    print(f"  7. a = 3: exact {lev3[1] - lev3[0]:.5f}, instanton {inst3:.5f}, with (1 - 71/(72 S_0)): {corr3:.5f}")
    check_close("7. instanton (4a/sqrt pi) e^{-2a^2/3} = 0.016782", inst3, 0.016782, 5e-7)
    check_close("7. corrected 0.014024 within 4% of exact", sig(corr3 / (lev3[1] - lev3[0]), 4), 1.0, 0.04)
