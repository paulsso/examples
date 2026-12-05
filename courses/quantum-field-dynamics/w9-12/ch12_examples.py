def chapter_12():
    def r8(x):  # 8 significant digits: printed values independent of platform rounding
        return float(f"{float(x):.8g}")
    from math import comb
    from scipy import integrate

    # --- Compact U(1) in 2D: exact plaquette three ways, then Monte Carlo
    betas = (1.0, 2.0, 4.0)
    L, sweeps = 8, 3000
    print(f"2D compact U(1), Wilson action, {L}x{L} torus, Metropolis, {sweeps} sweeps per beta (seed 7):")
    for b in betas:
        num, _ = integrate.quad(lambda t: math.cos(t) * math.exp(b * (math.cos(t) - 1)), -math.pi, math.pi)
        den, _ = integrate.quad(lambda t: math.exp(b * (math.cos(t) - 1)), -math.pi, math.pi)
        check(f"β = {b}: I1/I0 from Bessel functions = ratio of θ integrals (1e-13)",
              abs(float(course.u1_plaquette_exact(b)) - num / den) < 1e-13)
    plaq, charge, acc = course.u1_metropolis(L, betas, sweeps, seed=7)
    print("  beta  <cos theta_p> MC        exact (V = 64)  I1/I0 (V = inf)  tau_int  naive err  binned err  accept")
    mc = []
    for i, b in enumerate(betas):
        ex_v = float(course.u1_plaquette_exact(b, volume=L * L))
        ex_inf = float(course.u1_plaquette_exact(b))
        tau = course.integrated_autocorrelation_time(plaq[i])
        errs = course.binning_errors(plaq[i])
        mean = plaq[i].mean()
        mc.append((b, mean, errs[-1], ex_v))
        print(f"  {b:3.0f}   {mean:.5f} +- {errs[-1]:.5f}   {ex_v:.6f}        {ex_inf:.6f}         "
              f"{tau:5.2f}    {errs[0]:.5f}    {errs[-1]:.5f}     {acc[i]:.3f}")
    for b, mean, err, ex_v in mc:
        check(f"β = {b}: MC within 3 binned standard errors of the exact value", abs(mean - ex_v) < 3 * err)
    check("finite-volume (character expansion n != 0) correction below 1e-5 at V = 64 for β <= 4",
          all(abs(float(course.u1_plaquette_exact(b, volume=64)) - float(course.u1_plaquette_exact(b))) < 1e-5
              for b in betas))
    tq = [course.integrated_autocorrelation_time(charge[i] ** 2) for i in range(3)]
    tp = [course.integrated_autocorrelation_time(plaq[i]) for i in range(3)]
    print("  tau_int of Q^2 (sweeps): " + ", ".join(f"beta={b:.0f}: {t:.1f}" for b, t in zip(betas, tq))
          + f";  Q visited at beta=4: {charge[2].min()}..{charge[2].max()}")
    check("topological charge decorrelates ever more slowly as β grows (τ_Q rises 10x from β=1 to 4)",
          tq[0] < tq[1] < tq[2] and tq[2] > 10 * tq[0])
    check("at β = 4 the charge is 10x slower than the plaquette", tq[2] > 10 * tp[2])

    # --- Continuum limit: string tension σa² = -ln(I1/I0), β = 1/(g²a²)
    print("continuum limit: sigma/g^2 = beta * sigma a^2 -> 1/2, with O(a^2) = O(1/beta) corrections")
    vals = []
    for b in (1.0, 4.0, 16.0, 64.0, 256.0):
        s = float(course.u1_string_tension(b))
        vals.append((b, b * s))
        print(f"  beta = {b:5.0f}: sigma a^2 = {s:.6e}, sigma/g^2 = {b * s:.6f}, beta (sigma/g^2 - 1/2) = {b * (b * s - 0.5):.5f}")
    check_close("σ/g² at β = 256 → 1/2 (2D Coulomb: linear potential g²/2)", r8(vals[-1][1]), 0.5, 1e-3)
    check_close("β(σ/g² − 1/2) → 1/4 (asymptotics of I1/I0)", r8(256 * (vals[-1][1] - 0.5)), 0.25, 2e-3)

    # --- 2D Ising: exact 4x4 by enumeration and by transfer matrix; Metropolis with binning
    tc = 2 / math.log(1 + math.sqrt(2))
    e_ex, m_ex, c_ex = course.ising_exact_enumeration(4, tc)

    def _tm_lnz(t, n=4):
        cfg = 1 - 2 * ((np.arange(2**n)[:, None] >> np.arange(n)) & 1)
        intra = np.sum(cfg * np.roll(cfg, 1, axis=1), axis=1)
        inter = cfg @ cfg.T
        tm = np.exp((0.5 * (intra[:, None] + intra[None, :]) + inter) / t)
        return math.log(np.sum(np.linalg.eigvalsh(tm) ** n))
    h = 1e-4
    e_tm = tc**2 * (_tm_lnz(tc + h) - _tm_lnz(tc - h)) / (2 * h) / 16
    print(f"2D Ising, 4x4 torus at T_c = {tc:.6f}: exact <E>/N = {e_ex:.6f}, <|M|>/N = {m_ex:.6f}, C/N = {c_ex:.6f}")
    check_close("enumeration <E>/N = T² d ln Z/dT / N from the 16x16 transfer matrix", r8(e_ex), r8(e_tm), 1e-7)
    series = course.ising_metropolis(4, tc, 2000, seed=3, chains=16)
    errs = course.binning_errors(series)
    tau = course.integrated_autocorrelation_time(series)
    print(f"  Metropolis (checkerboard, 16 chains x 2000 sweeps, seed 3): <E>/N = {series.mean():.5f}")
    print("  binning: error vs block length 2^k: " + ", ".join(f"{e:.5f}" for e in errs))
    print(f"  tau_int = {tau:.3f} sweeps; binned/naive = {errs[-1] / errs[0]:.3f}, sqrt(2 tau_int) = {math.sqrt(2 * tau):.3f}")
    check("Metropolis <E>/N within 3 binned errors of the exact value", abs(series.mean() - e_ex) < 3 * errs[-1])
    check("binned error / naive error ≈ √(2τ_int) (within 5 %)",
          abs(errs[-1] / errs[0] / math.sqrt(2 * tau) - 1) < 0.05)

    # --- φ⁴ on the lattice: action checks
    phi = np.full((4, 4, 4, 4), 0.7)
    check_close("φ⁴ action of a constant field = V(m²φ²/2 + λφ⁴/24)",
                r8(course.phi4_lattice_action(phi, 0.3, 2.0)), r8(256 * (0.15 * 0.49 + 2.0 / 24 * 0.7**4)), 1e-9)
    k = 2 * math.pi * 3 / 16
    wave = np.cos(k * np.arange(16))
    check_close("plane wave: kinetic term = (L/4)·p̂², lattice momentum p̂ = 2 sin(k/2)",
                r8(course.phi4_lattice_action(wave, 0.0, 0.0)), r8(16 / 4 * (2 * math.sin(k / 2)) ** 2), 1e-9)

    # --- Fermion doubling
    zm = [course.naive_fermion_zero_modes(d) for d in (1, 2, 3, 4)]
    wm = course.wilson_doubler_masses(4)
    print(f"naive lattice fermion: zero modes in d = 1..4: {zm}")
    print("Wilson fermions (r = 1, m = 0), d = 4: mass (1/a) -> multiplicity: "
          + ", ".join(f"{mass:g}: {n}" for mass, n in wm.items()))
    check("naive fermions: 2^d species (16 in 4D)", zm == [2, 4, 8, 16])
    check("Wilson: one massless species; doublers at 2k/a with multiplicity C(4, k)",
          wm == {2.0 * kk: comb(4, kk) for kk in range(5)})

    exercise_answers()
    # Ex 1: strong coupling: ⟨cos θ_p⟩ ≈ β/2 for small β.
    small = float(course.u1_plaquette_exact(0.01))
    check_close("Ex1 β = 0.01: I1/I0 ≈ β/2 (1 − β²/8)", r8(small), 0.005 * (1 - 0.01**2 / 8), 1e-10)
    # Ex 2: weak coupling: 1 − ⟨cos θ_p⟩ ≈ 1/(2β).
    big = float(course.u1_plaquette_exact(100.0))
    check_close("Ex2 β = 100: 1 − ⟨cos θ_p⟩ ≈ 1/(2β) + 1/(8β²)", r8(1 - big), 1 / 200 + 1 / 80000, 1e-6)
    # Ex 3: Wilson loop of area A: (I1/I0)^A, so a 2x2 loop at β = 2:
    w22 = float(course.u1_plaquette_exact(2.0)) ** 4
    print(f"  Ex3 <W(2x2)> at beta = 2: {w22:.6f}; sigma a^2 = {float(course.u1_string_tension(2.0)):.6f}")
    check_close("Ex3 −ln⟨W(2x2)⟩/4 = σa²", r8(-math.log(w22) / 4), r8(course.u1_string_tension(2.0)), 1e-12)
    # Ex 4: doublers in d dimensions: 2^d; Wilson masses multiplicities sum to 2^d.
    check("Ex4 Wilson multiplicities sum to 2^d for d = 1..4",
          all(sum(course.wilson_doubler_masses(d).values()) == 2**d for d in (1, 2, 3, 4)))
