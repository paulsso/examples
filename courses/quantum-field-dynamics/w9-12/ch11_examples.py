def chapter_11():
    def r8(x):  # 8 significant digits: printed values independent of platform rounding
        return float(f"{float(x):.8g}")
    from fractions import Fraction
    from scipy import integrate, optimize

    # --- π⁰ → γγ: the colour count in the anomaly
    g3 = course.pi0_two_photon_width(3)
    g1 = course.pi0_two_photon_width(1)
    alpha, m, f = course.ALPHA, course.M_PI0_MEV, course.F_PI_MEV
    closed = alpha**2 * m**3 / (64 * math.pi**3 * f**2) * 1e6
    meas = course.PI0_WIDTH_MEASURED_EV
    print(f"pi0 -> gamma gamma, m_pi = {m} MeV, f_pi = {f} MeV, 1/alpha = {1 / alpha:.6f}:")
    print(f"  N_c = 3: Gamma = {g3:.4f} eV    N_c = 1: Gamma = {g1:.4f} eV    measured (PrimEx-II): {meas:.2f} +- 0.12 eV")
    check_close("Γ(N_c = 3) = α² m³/(64π³ f²) (eV)", r8(g3), r8(closed), 1e-9)
    check_close("Γ(N_c = 1)/Γ(N_c = 3) = 1/9", r8(g1 / g3), r8(1 / 9), 1e-12)
    check("N_c = 3 agrees with experiment within its 0.12 eV error", abs(g3 - meas) < 0.12)
    check("N_c = 1 is excluded by a factor of 9", abs(g1 - meas) > 50 * 0.12)

    # --- Anomaly cancellation in one Standard-Model generation
    sums = course.sm_anomaly_sums()
    print("one SM generation (left-handed Weyl fields, Q = T3 + Y), exact sums:")
    print("  " + ", ".join(f"{k}: {v}" for k, v in sums.items()))
    hand_y3 = (6 * Fraction(1, 6) ** 3 + 3 * Fraction(-2, 3) ** 3 + 3 * Fraction(1, 3) ** 3
               + 2 * Fraction(-1, 2) ** 3 + Fraction(1) ** 3)
    check("Σ Y³ = 6(1/6)³ + 3(-2/3)³ + 3(1/3)³ + 2(-1/2)³ + 1³ = 0 by hand and by the function",
          hand_y3 == 0 and sums["U1^3"] == 0)
    check("every gauge and mixed gauge-gravity anomaly vanishes",
          all(sums[k] == 0 for k in ("U1^3", "grav^2 U1", "SU3^2 U1", "SU2^2 U1", "SU3^3")))
    check("Witten SU(2) anomaly: 4 doublets per generation (even)", sums["SU2 Witten"] == 4)
    quarks = course.sm_anomaly_sums(course.SM_GENERATION[:3])
    leptons = course.sm_anomaly_sums(course.SM_GENERATION[3:])
    print(f"  Sum Y^3: quarks {quarks['U1^3']}, leptons {leptons['U1^3']}")
    check("quarks and leptons cancel each other: ΣY³ = -3/4 and +3/4",
          quarks["U1^3"] == Fraction(-3, 4) and leptons["U1^3"] == Fraction(3, 4))
    for nc in (1, 2, 4, 5):
        s = course.sm_anomaly_sums(n_c=nc)
        check(f"N_c = {nc}: ΣY³ = (3 - N_c)/4 = {s['U1^3']}, SU(2)²U(1) = (N_c - 3)/6 = {s['SU2^2 U1']}",
              s["U1^3"] == Fraction(3 - nc, 4) and s["SU2^2 U1"] == Fraction(nc - 3, 6))

    # --- The double-well instanton
    lam, omega = course.double_well_parameters(4.0)
    def xdot(t, h=1e-5):
        return (course.double_well_instanton(t + h, lam) - course.double_well_instanton(t - h, lam)) / (2 * h)
    s0_quad, _ = integrate.quad(lambda t: xdot(t) ** 2, -10, 10, limit=200)
    tau = np.linspace(-3, 3, 13)
    x = course.double_well_instanton(tau, lam)
    xdd = (course.double_well_instanton(tau + 1e-4, lam) - 2 * x
           + course.double_well_instanton(tau - 1e-4, lam)) / 1e-8
    eom = np.max(np.abs(xdd - 4 * lam * x * (x**2 - 1)))
    print(f"double well V = lam (x^2 - 1)^2, hbar = m = 1; instanton x(tau) = tanh(omega tau / 2):")
    print(f"  S0 = 4: lam = {lam:.4f}, omega = {omega:.4f}, int xdot^2 dtau = {s0_quad:.8f}")
    check_close("instanton action ∫ẋ² dτ = (4√2/3)√λ", r8(s0_quad), 4 * math.sqrt(2) / 3 * math.sqrt(lam), 1e-6)
    check("x(τ) solves the Euclidean equation ẍ = +V'(x) (to 1e-5)", eom < 1e-5)
    print("  S0    omega    E1-E0 (exact)   dilute gas      ratio   (ratio-1) S0   with 1-71/(72 S0)")
    rows = []
    for s0 in (4.0, 6.0, 8.0, 10.0, 12.0):
        lam, omega = course.double_well_parameters(s0)
        ex = course.double_well_splitting_exact(lam)
        di = course.double_well_splitting_instanton(lam)
        dc = course.double_well_splitting_instanton(lam, correction=True)
        rows.append((s0, ex, di, dc))
        print(f"  {s0:4.0f}  {omega:6.3f}   {ex:.6e}    {di:.6e}   {ex / di:.4f}   {(ex / di - 1) * s0:+.4f}"
              f"        {ex / dc:.4f}")
    lam12 = course.double_well_parameters(12.0)[0]
    check("exact splitting converged in the grid: n = 1600 vs 2400, wider box (rel. 1e-6)",
          abs(course.double_well_splitting_exact(lam12) /
              course.double_well_splitting_exact(lam12, n=2400, half_width=3.6) - 1) < 1e-6)
    check("dilute-gas ratio rises monotonically toward 1 as S0 grows",
          all(r2[1] / r2[2] > r1[1] / r1[2] for r1, r2 in zip(rows, rows[1:])))
    check_close("(ratio - 1)·S0 at S0 = 12 approaches -71/72", r8((rows[-1][1] / rows[-1][2] - 1) * 12), r8(-71 / 72), 0.07)
    check("with the two-loop factor, within 1 % for S0 >= 10", all(abs(r[1] / r[3] - 1) < 0.01 for r in rows[3:]))

    # --- Winding numbers and the lattice topological charge
    phases = np.linspace(0, 2 * math.pi, 50, endpoint=False)
    wn = [course.winding_number(k * phases) for k in (-2, 0, 1, 3)]
    print(f"winding numbers of e^(i k phi), k = -2, 0, 1, 3: {wn}")
    check("winding number of e^{ikφ} = k", wn == [-2, 0, 1, 3])
    rng = np.random.default_rng(11)
    charges = []
    for q in (-2, 0, 1, 3):
        th = course.u1_charge_q_field(8, q)
        g = rng.uniform(-math.pi, math.pi, (8, 8))           # random gauge transformation
        th[0] += g - np.roll(g, -1, axis=0)
        th[1] += g - np.roll(g, -1, axis=1)
        th += rng.normal(0.0, 0.2, th.shape)                  # and a small random deformation
        charges.append(course.u1_topological_charge(th))
    rough = course.u1_topological_charge(rng.uniform(-math.pi, math.pi, (2, 8, 8)))
    print(f"8x8 U(1) lattice, flux-q field gauge-transformed and deformed: Q = {[int(round(c)) for c in charges]}")
    print(f"  a random (rough) field: Q = {int(round(rough))}")
    check("Q = q exactly, despite gauge transformation and deformation",
          all(abs(c - q) < 1e-10 for c, q in zip(charges, (-2, 0, 1, 3))))
    check("even a random field has integer Q (the torus forces it)", abs(rough - round(rough)) < 1e-10)

    exercise_answers()
    # Ex 1: Γ ∝ 1/f_π²: with f_π = 130.2/√2 MeV.
    gf = course.pi0_two_photon_width(3, f_pi=130.2 / math.sqrt(2))
    print(f"  Ex1 f_pi = 130.2/sqrt 2 = {130.2 / math.sqrt(2):.3f} MeV: Gamma = {gf:.4f} eV")
    check_close("Ex1 Γ scales as 1/f_π²", r8(gf), r8(g3 * (92.1 / (130.2 / math.sqrt(2))) ** 2), 1e-9)
    # Ex 2: with a right-handed neutrino (Y = 0, singlet) nothing changes.
    nu = course.sm_anomaly_sums(course.SM_GENERATION + (("nu^c", 1, 1, Fraction(0)),))
    check("Ex2 adding ν^c (Y = 0) keeps every anomaly zero",
          all(nu[k] == 0 for k in ("U1^3", "grav^2 U1", "SU3^2 U1", "SU2^2 U1", "SU3^3")))
    bl = ((name, c, w, y) for (name, c, w, _), y in zip(
        course.SM_GENERATION, (Fraction(1, 3), Fraction(-1, 3), Fraction(-1, 3), Fraction(-1), Fraction(1))))
    bl = tuple(bl)
    without = course.sm_anomaly_sums(bl)["U1^3"]
    with_nu = course.sm_anomaly_sums(bl + (("nu^c", 1, 1, Fraction(1)),))
    check("Ex2 gauged B-L: Σ(B-L)³ = -1 without ν^c, 0 (and Σ(B-L) = 0) with it",
          without == -1 and with_nu["U1^3"] == 0 and with_nu["grav^2 U1"] == 0)
    # Ex 3: S0 for which the splitting is 1e-6 of ω (leading exponential estimate).
    s_star = optimize.brentq(
        lambda s: math.log(2 * math.sqrt(6 * s / math.pi)) - s - math.log(1e-6), 1, 40)
    lam_s = course.double_well_parameters(s_star)[0]
    ratio = course.double_well_splitting_instanton(lam_s) / course.double_well_parameters(s_star)[1]
    print(f"  Ex3 splitting = 1e-6 omega at S0 = {s_star:.4f}")
    check_close("Ex3 dilute-gas ΔE/ω at that S0", r8(ratio), 1e-6, 1e-13)
