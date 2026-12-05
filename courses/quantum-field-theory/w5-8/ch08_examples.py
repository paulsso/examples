def chapter_8():
    def tiny(x, floor=1e-13):
        """Print a round-off-sized deviation without platform-dependent digits."""
        return f"< {floor:.0e}" if x < floor else f"{x:.1e}"

    def clean(values):
        return ", ".join(f"{round(float(v), 9) + 0.0:+.6f}" for v in values)

    # --- Coulomb gauge: two transverse polarizations
    k3 = np.array([0.3, -1.2, 0.5])
    eps = course.photon_polarizations(k3)
    proj = course.transverse_projector(k3)
    dev = np.abs(eps.T @ eps - proj).max()
    orth = np.abs(eps @ k3).max()
    eig = np.linalg.eigvalsh(proj)
    print(f"Coulomb gauge, k = (0.3, -1.2, 0.5): max |sum eps^i eps^j - (delta^ij - k^i k^j/k^2)| = {tiny(dev)}, "
          f"max |eps.k| = {tiny(orth)}")
    print(f"  eigenvalues of the transverse projector: {clean(eig)} -> {int(round(np.trace(proj)))} physical polarizations")
    check("polarization sum = transverse projector, eps . k = 0", dev < 1e-13 and orth < 1e-13)
    check("transverse projector has rank 2 (trace 2, eigenvalues 0, 1, 1)",
          np.allclose(eig, [0, 1, 1], atol=1e-13) and abs(np.trace(proj) - 2) < 1e-13)

    # --- Ward identity: sum over physical polarizations = -g_{mu nu} M^mu M^nu* when k.M = 0
    rng = np.random.default_rng(8)
    kk = np.concatenate([[np.linalg.norm(k3)], k3])
    e4 = [np.concatenate([[0.0], e]) for e in eps]
    coef = rng.normal(size=4) + 1j * rng.normal(size=4)
    metric = np.diag([1.0, -1.0, -1.0, -1.0])

    def lorentz(a, b):
        return a @ metric @ b

    def compare(amp):
        physical = sum(abs(lorentz(e, amp)) ** 2 for e in e4)
        feynman = -np.real(lorentz(amp, np.conj(amp)))
        return physical, feynman
    conserved = coef[0] * e4[0] + coef[1] * e4[1] + coef[2] * kk
    broken = conserved + 3.0 * np.array([1.0, 0.0, 0.0, 0.0])
    phys_c, feyn_c = compare(conserved)
    phys_b, feyn_b = compare(broken)
    print(f"Ward identity: |k.M| = {tiny(abs(lorentz(kk, conserved)))} -> sum_pol |eps.M|^2 = {phys_c:.6f}, "
          f"-g_mu nu M^mu M^nu* = {feyn_c:.6f}")
    print(f"  with |k.M| = {abs(lorentz(kk, broken)):.3f}: {phys_b:.6f} vs {feyn_b:.6f} (the -g_mu nu rule fails)")
    check_close("conserved current: -g_mu nu replaces the physical polarization sum", feyn_c, phys_c, 1e-12)
    check("non-conserved amplitude: the two sums differ", abs(feyn_b - phys_b) > 0.1)

    # --- Gupta-Bleuler: the one-photon norm matrix
    full = np.linalg.eigvalsh(course.photon_gram_matrix(k3))
    lorenz = np.linalg.eigvalsh(course.photon_gram_matrix(k3, lorenz_subspace=True))
    print(f"covariant quantization, one-photon norms: all 4 polarizations {clean(full)}; "
          f"with k.eps = 0: {clean(lorenz)}")
    check("full space has one negative-norm state", np.allclose(full, [-1, 1, 1, 1], atol=1e-13))
    check("Lorenz-condition subspace: norms 0, 1, 1 (no negative norms)", np.allclose(lorenz, [0, 1, 1], atol=1e-13))

    # --- Casimir energy from the regulated mode sum (hbar = c = 1, a = 1)
    exact = -math.pi**2 / 720
    print(f"Casimir energy per area between plates, a = 1: exact -pi^2/720 = {exact:.8f}")
    print("  delta    finite part   minus exact   predicted pi^4 delta^2/5040")
    finite = {}
    for delta in (0.4, 0.2, 0.1, 0.05, 0.025):
        finite[delta] = course.casimir_mode_sum_finite_part(1.0, delta)
        pred = math.pi**4 * delta**2 / 5040
        print(f"  {delta:5.3f}  {finite[delta]:.8f}  {finite[delta] - exact:.3e}     {pred:.3e}")
    for delta in (0.05, 0.025):
        check_close(f"delta = {delta}: error / (pi^4 delta^2/5040)",
                    (finite[delta] - exact) / (math.pi**4 * delta**2 / 5040), 1.0, 0.01)
    richardson = (4 * finite[0.025] - finite[0.05]) / 3
    print(f"  Richardson from delta = 0.05, 0.025: {richardson:.8f}")
    check_close("Richardson-extrapolated finite part = -pi^2/720", round(richardson, 9), exact, 1e-7)

    # --- SI numbers
    a = 1e-6
    e_area = float(course.casimir_energy_per_area_si(a))
    p_si = float(course.casimir_pressure_si(a))
    h = 1e-10
    p_numeric = (course.casimir_energy_per_area_si(a + h) - course.casimir_energy_per_area_si(a - h)) / (2 * h)
    print(f"a = 1 um: E/A = {e_area * 1e9:.4f} nJ/m^2; pressure -d(E/A)/da = {-float(p_numeric) * 1e3:.4f} mPa "
          f"(attractive), |P| = pi^2 hbar c/(240 a^4) = {p_si * 1e3:.4f} mPa")
    print(f"a = 100 nm: P = {float(course.casimir_pressure_si(1e-7)):.2f} Pa")
    check_close("|P|: d(E/A)/da by central difference vs pi^2 hbar c/(240 a^4) (mPa)", float(p_numeric) * 1e3, p_si * 1e3, 1e-6)
    check_close("P(1 um) = 1.30 mPa", p_si * 1e3, 1.30, 0.005)
    check_close("P(100 nm) = 10^4 P(1 um)", float(course.casimir_pressure_si(1e-7)), 1e4 * p_si, 1e-9)

    exercise_answers()
    # 2. separation at which the Casimir pressure is one atmosphere
    atm = 101325.0
    a_atm = (math.pi**2 * course.HBAR * course.C_LIGHT / (240 * atm)) ** 0.25
    print(f"  P = 1 atm at a = {a_atm * 1e9:.2f} nm")
    check_close("ex 2: P(a = 10.6 nm) = 1 atm", float(course.casimir_pressure_si(a_atm)), atm, 1e-6)
    check_close("ex 2: a = 10.6 nm", a_atm * 1e9, 10.6, 0.05)
    # 3. force on 1 cm^2 plates 1 um apart
    force = p_si * 1e-4
    print(f"  force on 1 cm^2 at 1 um: {force:.3e} N")
    check_close("ex 3: F = 1.30e-7 N", force, 1.300e-7, 0.001e-7)
    # 4. the zero-norm state in the Lorenz subspace is the pure-gauge polarization eps ~ k
    k_lower = np.concatenate([[np.linalg.norm(k3)], -k3])
    basis = course.linalg.null_space(k_lower[None, :])
    gram = basis.T @ course.photon_gram_matrix(k3) @ basis
    w, v = np.linalg.eigh(gram)
    null_vec = basis @ v[:, 0]
    cosine = abs(null_vec @ kk) / (np.linalg.norm(null_vec) * np.linalg.norm(kk))
    check_close("ex 4: the zero-norm polarization is parallel to k^mu (cosine)", cosine, 1.0, 1e-12)
