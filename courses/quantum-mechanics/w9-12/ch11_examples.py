def chapter_11():
    from scipy import optimize
    from scipy import constants as sc

    def _near(label, got, want, tol, digits=7):
        check(f"{label}: got {got:.{digits}g}, expected {want:.{digits}g} (tol {tol:.2g})", abs(got - want) <= tol)

    # --- Rayleigh-Schrodinger series for H = p^2/2 + x^2/2 + lam x^4 ----------
    order = 25
    size = 4 * order + 2                                 # x^4 reaches 4 quanta per order
    x, _ = course.oscillator_basis_xp(size + 4)
    x4 = np.linalg.matrix_power(x, 4)[:size, :size]
    c = course.rayleigh_schrodinger_series(np.arange(size) + 0.5, x4, order)
    print("RS coefficients of E_0(lam) = sum c_k lam^k (recursion in the number basis):")
    print("  " + "  ".join(f"c{k} = {c[k]:.6g}" for k in range(5)))
    for k, exact in ((1, 3 / 4), (2, -21 / 8), (3, 333 / 16), (4, -30885 / 128)):
        check_close(f"c_{k} (hand calculation / Bender-Wu)", c[k], exact, 1e-9 * abs(exact))
    k = order
    bw = (-1) ** (k + 1) * math.sqrt(6) / math.pi**1.5 * 3**k * math.gamma(k + 0.5) * (1 - 95 / (72 * k))
    print(f"  c{k} = {c[k]:.6e}; Bender-Wu large-order formula {bw:.6e} (ratio {c[k] / bw:.4f})")
    _near(f"c_{k} / Bender-Wu asymptotics (factorial growth, alternating)", c[k] / bw, 1.0, 0.01)

    # --- exact diagonalization vs second order --------------------------------
    print("ground energy: exact diagonalization (100 and 200 states) vs 1/2 + 3lam/4 - 21lam^2/8")
    known = {0.1: 0.559146327, 1.0: 0.803770651}      # literature values
    for lam in (0.01, 0.1, 1.0):
        e100 = course.quartic_oscillator_levels(lam, size=100, k=1)[0]
        e200 = course.quartic_oscillator_levels(lam, size=200, k=1)[0]
        pt2 = 0.5 + 0.75 * lam - 21 / 8 * lam**2
        print(f"  lam = {lam:<5}: exact {e200:.9f}, second order {pt2:.7f}, error {pt2 - e200:+.3e}")
        check(f"lam = {lam}: basis converged (100 vs 200 states agree to 1e-12)", abs(e100 - e200) < 1e-12)
        if lam in known:
            check_close(f"lam = {lam}: E_0 vs the literature value", e200, known[lam], 1e-9)
    e01 = course.quartic_oscillator_levels(0.1, size=200, k=1)[0]
    terms = c * 0.1 ** np.arange(order + 1)
    partial = np.cumsum(terms)
    print("asymptotic series at lam = 0.1: order, term, error of the partial sum")
    for k in range(9):
        print(f"  {k}: {terms[k]:+.6f}  {partial[k] - e01:+.6f}")
    kbest = int(np.argmin(np.abs(terms[1:12]))) + 1
    check("smallest term at k = 3 ~ 1/(3 lam): optimal truncation", kbest == 3)
    check("error of the optimally truncated sum ~ the smallest term (0.0104 < 0.021)",
          abs(partial[2] - e01) < abs(terms[3]) and abs(partial[3] - e01) < abs(terms[3]))
    check("by order 10 the partial sum is off by more than 1 (divergence)", abs(partial[10] - e01) > 1)

    # --- degenerate perturbation theory: linear Stark effect in n = 2 --------
    zmat = course.stark_matrix_n2()
    w = np.linalg.eigvalsh(zmat)
    field = 1e6                                          # V/m
    shift_mev = 3 * course.A0 * field * 1e3              # e F a0 in eV is F a0 numerically
    print(f"n = 2 Stark block: <2s|z|2p0> = {zmat[0, 1]:.6f} a0, eigenvalues of z: "
          + " ".join(f"{round(e, 6) + 0.0:+.6f}" for e in w))
    print(f"  at F = 1e6 V/m the n = 2 level splits by +-3 e F a0 = +-{shift_mev:.4f} meV")
    check_close("<2s|z|2p0> = -3 a0 (closed form)", zmat[0, 1], -3.0, 1e-9)
    check("eigenvalues of z in n = 2: -3, 0, 0, +3 (a0)", np.allclose(w, [-3, 0, 0, 3], atol=1e-9))
    check_close("3 e F a0 at 1 MV/m (meV)", shift_mev, 3 * sc.physical_constants["Bohr radius"][0] * 1e9, 1e-12)

    # --- the variational principle with a Gaussian trial ----------------------
    print("Gaussian trial psi ~ exp(-a x^2):")
    a_q, e_q = course.gaussian_variational_ground(1.0, omega2=0.0)
    e_q_exact = course.quartic_oscillator_levels(1.0, omega2=0.0, size=200, k=1)[0]
    print(f"  H = p^2/2 + x^4:        a* = {a_q:.6f}, E = {e_q:.6f}, exact {e_q_exact:.6f} "
          f"(+{100 * (e_q / e_q_exact - 1):.2f}%)")
    _near("pure quartic: a* = (3/4)^(1/3)", a_q, 0.75 ** (1 / 3), 1e-7)
    _near("pure quartic: E* = (3/4)^(4/3)", e_q, 0.75 ** (4 / 3), 1e-12, 10)
    check_close("pure quartic: exact E_0 vs the literature value 0.667986259", e_q_exact, 0.667986259, 1e-9)
    a_a, e_a = course.gaussian_variational_ground(0.1)
    print(f"  H = p^2/2 + x^2/2 + 0.1x^4: a* = {a_a:.6f}, E = {e_a:.6f}, exact {e01:.6f} "
          f"(+{100 * (e_a / e01 - 1):.2f}%)")
    check("both trial energies lie above the exact ground energies", e_q > e_q_exact and e_a > e01)
    check("lam = 0.1: dE/da = 1/2 - 1/(8a^2) - 3lam/(8a^3) = 0 at a* (to 1e-7)",
          abs(0.5 - 1 / (8 * a_a**2) - 0.3 / (8 * a_a**3)) < 1e-7)
    # the wave function: good overlap, poor tails
    xg, h, psi, e_grid = course.quartic_ground_state_on_grid(1.0, omega2=0.0)
    trial = (2 * a_q / math.pi) ** 0.25 * np.exp(-a_q * xg**2)
    fid = (np.sum(trial * psi) * h) ** 2
    e2_grid = course.quartic_oscillator_levels(1.0, omega2=0.0, size=200, k=3)[2]
    tail = lambda f: np.sum(f[np.abs(xg) > 2] ** 2) * h
    print(f"  quartic: |<trial|exact>|^2 = {fid:.5f}; Eckart bound 1 - F <= (E - E0)/(E2 - E0) = "
          f"{(e_q - e_q_exact) / (e2_grid - e_q_exact):.5f}")
    print(f"  P(|x| > 2): exact {tail(psi):.3e}, trial {tail(trial):.3e} (x{tail(trial) / tail(psi):.1f})")
    check_close("grid ground state agrees with the basis result", e_grid, e_q_exact, 5e-6)
    check("Eckart: 1 - F <= (E_trial - E0)/(E2 - E0)", 1 - fid <= (e_q - e_q_exact) / (e2_grid - e_q_exact))
    check("the 2% energy error hides a tail probability off by a factor > 10", tail(trial) / tail(psi) > 10)

    # --- helium ---------------------------------------------------------------
    print("helium ground state (hartree, then eV):")
    res = optimize.minimize_scalar(course.helium_variational_energy, bounds=(1, 2), method="bounded",
                                   options={"xatol": 1e-10})
    e_pt1 = course.helium_variational_energy(2.0)
    e_var = course.helium_variational_energy(27 / 16)
    r, dx = course.log_grid(4000)
    zeta = 27 / 16
    rho = (2 * zeta**1.5 * r * np.exp(-zeta * r)) ** 2
    j_num = float(np.sum(rho * course.hartree_potential(r, dx, rho) * r) * dx)
    e_hf1, eps1, _ = course.helium_hartree(n=3999)
    e_hf2, eps2, _ = course.helium_hartree(n=7999)
    e_hf, eps = (4 * e_hf2 - e_hf1) / 3, (4 * eps2 - eps1) / 3
    e_meas = -(24.587387 + 54.417765)                    # NIST ionization energies of He and He+ (eV)
    e_exact = -2.903724377                               # nonrelativistic, infinite nuclear mass
    he = course.HARTREE_EV
    print(f"  first-order perturbation (zeta = 2):   {e_pt1:.6f}  {e_pt1 * he:.2f} eV")
    print(f"  variational zeta* = {res.x:.6f} (27/16):  {e_var:.6f}  {e_var * he:.2f} eV")
    print(f"  <1/r12> at zeta = 27/16 by the Hartree integral: {j_num:.6f} (5 zeta/8 = {5 * zeta / 8:.6f})")
    print(f"  Hartree-Fock on the log grid (Richardson): {e_hf:.7f}  {e_hf * he:.2f} eV, eps_1s = {eps:.5f}")
    print(f"  exact nonrelativistic:                 {e_exact:.6f}  {e_exact * he:.2f} eV")
    print(f"  measured (24.587 + 54.418 eV):        {e_meas / he:.6f}  {e_meas:.3f} eV")
    print(f"  correlation energy E_exact - E_HF = {e_exact - e_hf:.5f} hartree = {(e_exact - e_hf) * he:.3f} eV")
    _near("variational minimum at zeta = Z - 5/16 = 27/16", res.x, 27 / 16, 1e-7)
    check_close("E_var = -(27/16)^2 hartree", e_var, -(27 / 16) ** 2, 1e-14)
    check_close("E_var = -77.49 eV as quoted", e_var * he, -77.49, 0.005)
    check_close("first order = -Z^2 + 5Z/8 = -2.75 hartree (-74.83 eV)", e_pt1 * he, -2.75 * he, 1e-12)
    check_close("<1/r12> = 5 zeta/8 (numerical Hartree integral)", j_num, 5 * zeta / 8, 3e-6)
    check_close("Hartree-Fock limit -2.8616800 hartree (Clementi-Roetti)", e_hf, -2.8616800, 1e-7)
    check("ordering: E_pt1 > E_var > E_HF > E_exact (variational bounds)", e_pt1 > e_var > e_hf > e_exact)
    check_close("measured binding vs exact nonrelativistic (relativity, recoil: < 0.02 eV)",
                e_meas, e_exact * he, 0.02)

    exercise_answers()
    c1 = course.rayleigh_schrodinger_series(np.arange(size) + 0.5, x4, 1, state=1)
    print(f"  Ex 2: first-order shift of n = 1: {c1[1]:.6f} lam")
    check_close("Ex 2: 3(2n^2 + 2n + 1)/4 = 15/4 for n = 1", c1[1], 15 / 4, 1e-12)
    res_h = optimize.minimize_scalar(lambda al: 1.5 * al - 2 * math.sqrt(2 * al / math.pi),
                                     bounds=(0.01, 2), method="bounded", options={"xatol": 1e-10})
    print(f"  Ex 3: Gaussian trial for hydrogen: alpha* = {res_h.x:.6f}, E = {res_h.fun:.6f} hartree")
    _near("Ex 3: alpha* = 8/(9 pi)", res_h.x, 8 / (9 * math.pi), 1e-7)
    _near("Ex 3: E = -4/(3 pi)", res_h.fun, -4 / (3 * math.pi), 1e-12, 10)
    zeta_h = optimize.minimize_scalar(lambda zt: course.helium_variational_energy(zt, z=1),
                                      bounds=(0.1, 1.5), method="bounded", options={"xatol": 1e-10})
    print(f"  Ex 4: H- with the same trial: zeta* = {zeta_h.x:.6f}, E = {zeta_h.fun:.6f} hartree (H atom: -0.5)")
    _near("Ex 4: E(H-) = -(11/16)^2", zeta_h.fun, -(11 / 16) ** 2, 1e-12, 10)
    check("Ex 4: the trial does not bind H- (E > -1/2)", zeta_h.fun > -0.5)
