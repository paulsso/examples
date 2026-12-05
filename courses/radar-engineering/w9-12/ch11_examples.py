def chapter_11():
    from scipy import optimize, stats

    t, sw, sv = 1.0, 1.0, 10.0
    f, h, q, r = course.cv_model(t, sw, sv)
    lam = course.tracking_index(t, sw, sv)

    # --- steady state: Riccati equation vs iteration vs Kalata ----------------
    k_ss, p_pred, p_upd = course.steady_state_kalman(f, h, q, r)
    alpha, beta = (float(v) for v in course.kalata_gains(lam))
    print(f"  T = 1 s, sigma_w = 1 m/s^2, sigma_v = 10 m: tracking index Lambda = {lam:.2f}")
    print(f"  steady-state Kalman gain (Riccati): alpha = {k_ss[0, 0]:.6f}, beta = T K_2 = {t * k_ss[1, 0]:.6f}")
    print(f"  Kalata closed form:                 alpha = {alpha:.6f}, beta = {beta:.6f}")
    check_close("alpha: Riccati vs Kalata", k_ss[0, 0], alpha, 1e-10)
    check_close("beta: Riccati vs Kalata", t * k_ss[1, 0], beta, 1e-10)
    check_close("Kalman pair obeys beta = 2(2 - alpha) - 4 sqrt(1 - alpha)", beta,
                2 * (2 - alpha) - 4 * math.sqrt(1 - alpha), 1e-12)
    bb = float(course.benedict_bordner_beta(alpha))
    print(f"  Benedict-Bordner beta = alpha^2/(2 - alpha) = {bb:.6f} (Kalman: {beta:.6f})")
    a_s = 0.02
    diff_s = 2 * (2 - a_s) - 4 * math.sqrt(1 - a_s) - float(course.benedict_bordner_beta(a_s))
    check_close("at alpha = 0.02 the two relations differ by alpha^4/32 (to 5 %)", diff_s,
                a_s ** 4 / 32, 0.05 * a_s ** 4 / 32)
    p = np.diag([1e6, 1e4])
    for step in range(1, 200):
        _, p, _, _, _ = course.kalman_update(np.zeros(2), p, np.zeros(1), h, r)
        _, p = course.kalman_predict(np.zeros(2), p, f, q)
        if np.max(np.abs(p - p_pred)) < 1e-9 * p_pred[0, 0]:
            break
    print(f"  Riccati recursion from P0 = diag(1e6, 1e4) reaches the DARE solution to 1e-9 in {step} steps;"
          f" filtered position std = {math.sqrt(p_upd[0, 0]):.3f} m = sqrt(alpha) sigma_v")
    check_close("steady filtered position variance = alpha sigma_v^2", p_upd[0, 0], alpha * sv ** 2, 1e-9)
    check("Riccati recursion converges to the DARE solution", step < 199)

    # --- Monte Carlo: error covariance, NEES, and the chi-square gate --------
    rng = np.random.default_rng(11)
    runs, steps = 4000, 100
    xt = np.zeros((runs, 2))
    xe = np.zeros((runs, 2))
    pk = np.diag([1e6, 1e4])
    gate = course.chi2_gate(0.99, 2)
    nis = []
    for k in range(steps):
        xt = xt @ f.T + rng.standard_normal((runs, 1)) * sw * np.array([t * t / 2, t])
        z = xt[:, :1] + sv * rng.standard_normal((runs, 1))
        if k > 0:
            xe, pk = course.kalman_predict(xe, pk, f, q)
        xe, pk, nu, s, _ = course.kalman_update(xe, pk, z, h, r)
        if k >= 50:
            nis.append(nu[:, 0] ** 2 / s[0, 0])
    err = xe - xt
    emp = err.T @ err / runs
    nees = np.mean(np.einsum("ri,ij,rj->r", err, np.linalg.inv(pk), err))
    print(f"  Monte Carlo, {runs} runs x {steps} steps (seeded): error covariance at the last step")
    print(f"    position var {emp[0, 0]:8.3f} m^2   (filter P: {pk[0, 0]:.3f})")
    print(f"    velocity var {emp[1, 1]:8.4f} m^2/s^2 (filter P: {pk[1, 1]:.4f})")
    print(f"    mean NEES {nees:.4f} (chi-square, 2 dof: 2)")
    for i, name in ((0, "position"), (1, "velocity")):
        check_close(f"{name} error variance vs P (3 s.e. = 3 sqrt(2/runs))", emp[i, i], pk[i, i],
                    3 * math.sqrt(2 / runs) * pk[i, i])
    check_close("mean NEES vs 2 (3 s.e. = 3 sqrt(4/runs))", nees, 2.0, 3 * math.sqrt(4 / runs))
    nis = np.concatenate(nis)
    nis2 = nis[: len(nis) // 2] + nis[len(nis) // 2:]   # two independent axes -> 2-D innovation
    inside = np.mean(nis2 <= gate)
    print(f"  chi-square gate, 2 dof, 99 %: {gate:.4f}; fraction of true 2-D innovations inside "
          f"{inside:.5f} ({len(nis2)} samples)")
    check_close("2-dof 99 % gate = -2 ln 0.01", gate, -2 * math.log(0.01), 1e-9)
    check_close("innovations inside the gate = 0.99 (3 s.e.)", inside, 0.99, 3 * math.sqrt(0.0099 / len(nis2)))

    # --- nearest neighbour: Mahalanobis, not Euclidean ------------------------
    s2 = np.diag([100.0, 4.0])
    meas = np.array([[12.0, 0.0], [0.0, 5.0]])
    pick = course.nearest_neighbour(np.zeros(2), s2, meas, gate)
    print(f"  NN with S = diag(100, 4) m^2: candidates at (12, 0) and (0, 5) m -> picks #{pick} "
          f"(d^2 = {float(course.mahalanobis2(meas[0], s2)):.2f} vs {float(course.mahalanobis2(meas[1], s2)):.2f})")
    check("nearest neighbour picks (12, 0): 144/100 < 25/4, though it is farther in metres", pick == 0)

    # --- manoeuvre lag -------------------------------------------------------
    acc = 5.0
    zz = 0.5 * acc * (np.arange(400) * t) ** 2
    print(f"  target accelerating at {acc} m/s^2, noiseless measurements, steady-state alpha-beta filter:")
    for lam_i in (0.1, 0.01):
        a_i, b_i = (float(v) for v in course.kalata_gains(lam_i))
        xs, vs = course.alpha_beta_filter(zz, t, a_i, b_i)
        lag = zz[-1] - xs[-1]
        resid = zz[-1] - (xs[-2] + t * vs[-2])
        print(f"    Lambda = {lam_i:5.2f}: alpha = {a_i:.4f}, beta = {b_i:.5f}, residual {resid:7.2f} m, "
              f"lag {lag:7.2f} m")
        check_close(f"Lambda = {lam_i}: steady residual vs a T^2/beta", resid, acc * t * t / b_i, 1e-6)
        check_close(f"Lambda = {lam_i}: simulated lag vs a T^2 (1 - alpha)/beta", lag,
                    float(course.alpha_beta_lag(acc, t, a_i, b_i)), 1e-6)

    # --- track initiation ----------------------------------------------------
    p_true = course.m_of_n_probability(0.9, 2, 3)
    p_false = course.m_of_n_probability(1e-3, 2, 3)
    print(f"  2-of-3 confirmation: target (P_d = 0.9) {p_true:.4f}, noise (P_fa = 1e-3 per gate) {p_false:.4e}")
    check_close("2-of-3, p = 0.9: 3 p^2 (1 - p) + p^3", p_true, 3 * 0.81 * 0.1 + 0.729, 1e-12)
    check_close("2-of-3, p = 1e-3: 3 p^2 - 2 p^3", p_false, 3e-6 - 2e-9, 1e-15)

    exercise_answers()
    a1, b1 = (float(v) for v in course.kalata_gains(1.0))
    print(f"  2. Lambda = 1: alpha = {a1:.4f}, beta = {b1:.4f}")
    check_close("2. alpha(1) = 3/4", a1, 0.75, 1e-12)
    check_close("2. beta(1) = 1/2", b1, 0.5, 1e-12)
    need = optimize.brentq(lambda x: float(course.alpha_beta_lag(5.0, 1.0, *course.kalata_gains(x))) - 20.0,
                           1e-3, 10.0)
    an, bn = (float(v) for v in course.kalata_gains(need))
    print(f"  3. lag <= 20 m at 5 m/s^2: Lambda >= {need:.4f} (alpha = {an:.4f}, beta = {bn:.4f}), "
          f"sigma_w >= {need * 10:.3f} m/s^2")
    check_close("3. lag = a T^2 beta/Lambda^2 = 20 m", 5.0 * bn / need ** 2, 20.0, 1e-8)
    p35 = course.m_of_n_probability(0.8, 3, 5)
    print(f"  4. 3-of-5 at P_d = 0.8: {p35:.5f}")
    check_close("4. sum_{k>=3} C(5,k) 0.8^k 0.2^(5-k)", p35,
                sum(math.comb(5, kk) * 0.8 ** kk * 0.2 ** (5 - kk) for kk in range(3, 6)), 1e-12)
