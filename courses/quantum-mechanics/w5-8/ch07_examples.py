def chapter_7():
    from scipy import linalg

    # --- (a) spectral theorem and U(t) for a random 6×6 Hermitian H (seed 7)
    h6 = course.random_hermitian(6, seed=7)
    w, v = linalg.eigh(h6)
    eye = np.eye(6)
    print(f"  random Hermitian 6×6 (seed 7): eigenvalues {np.array2string(w, precision=4, floatmode='fixed')}")
    check("completeness: Σ|n⟩⟨n| = 1 to 1e-13", np.max(np.abs(v @ course.dagger(v) - eye)) < 1e-13)
    check("spectral theorem: Σ E_n|n⟩⟨n| = H to 1e-13", np.max(np.abs((v * w) @ course.dagger(v) - h6)) < 1e-13)
    u = course.unitary_propagator(h6, 2.5)
    check("U(2.5) from the eigendecomposition = scipy expm(−iHt) to 1e-12",
          np.max(np.abs(u - linalg.expm(-2.5j * h6))) < 1e-12)
    check("U†U = 1 to 1e-13", np.max(np.abs(course.dagger(u) @ u - eye)) < 1e-13)
    check("U(1)U(1.5) = U(2.5) to 1e-12",
          np.max(np.abs(course.unitary_propagator(h6, 1.0) @ course.unitary_propagator(h6, 1.5) - u)) < 1e-12)
    psi0 = eye[0].astype(complex)
    check("core evolve(H, ψ, t) = U(t)ψ to 1e-12", np.max(np.abs(course.evolve(h6, psi0, 2.5) - u @ psi0)) < 1e-12)

    # --- (b) Rabi oscillations, Ω = 1, Δ = 0.5 (ħ = 1)
    rabi, det = 1.0, 0.5
    hr = course.rabi_hamiltonian(rabi, det)
    ts = np.linspace(0.0, 20.0, 401)
    g = np.array([1.0, 0.0], dtype=complex)
    p_num = np.array([abs(course.evolve(hr, g, t)[1]) ** 2 for t in ts])
    p_formula = course.rabi_probability(ts, rabi, det)
    w_gen = math.sqrt(rabi**2 + det**2)
    t_peak = np.pi / w_gen
    print(f"  Rabi, Ω = {rabi}, Δ = {det}: generalized frequency √(Ω²+Δ²) = {w_gen:.6f}, "
          f"P_max = Ω²/(Ω²+Δ²) = {rabi**2 / w_gen**2:.4f} at t = π/√(Ω²+Δ²) = {t_peak:.6f}")
    check("numerical evolution = Rabi formula on 401 times to 1e-12", np.max(np.abs(p_num - p_formula)) < 1e-12)
    p_peak = abs(course.evolve(hr, g, t_peak)[1]) ** 2
    check_close("evolved P at t = π/√(Ω²+Δ²) = Ω²/(Ω²+Δ²)", p_peak, 0.8, 1e-12)
    p_pi = abs(course.evolve(course.rabi_hamiltonian(1.0, 0.0), g, np.pi)[1]) ** 2
    print(f"  on resonance, a π pulse (Ωt = π): P = {p_pi:.12f}")
    check_close("π pulse on resonance gives full inversion", p_pi, 1.0, 1e-12)

    # --- (c) avoided crossing: H(ε) = [[ε/2, V], [V, −ε/2]], V = 0.3
    vc = 0.3
    eps = np.linspace(-2.0, 2.0, 4001)
    gaps = np.array([np.diff(np.linalg.eigvalsh(np.array([[e / 2, vc], [vc, -e / 2]])))[0] for e in eps])
    lo, hi = course.two_level_energies(eps / 2, -eps / 2, vc)
    print(f"  avoided crossing, V = {vc}: minimum gap {gaps.min():.6f} at ε = 0; "
          f"gap at ε = ±2: {gaps[-1]:.6f}")
    check_close("minimum gap = 2|V|", float(gaps.min()), 2 * vc, 1e-12)
    check("the minimum sits at ε = 0", abs(eps[np.argmin(gaps)]) < 1e-12)
    check("closed-form E₊ − E₋ = numerical gap on all 4001 points", np.max(np.abs(hi - lo - gaps)) < 1e-12)
    check_close("far from the crossing the gap → |ε| (√(4 + 4·0.09) at ε = 2)", float(gaps[-1]),
                math.sqrt(4 + 4 * vc**2), 1e-12)
    check("at ε = 2 the gap is within 5% of the diabatic |ε|", abs(gaps[-1] / 2 - 1) < 0.05)

    # --- (d) the phase of an eigenvector is a convention
    v_h = linalg.eigh(h6)[1]
    w_e, v_e = np.linalg.eig(h6)
    v_e = v_e[:, np.argsort(w_e.real)]
    overlaps = np.abs(np.sum(v_h.conj() * v_e, axis=0))
    check("eigh and eig give the same rays: |⟨v_eigh|v_eig⟩| = 1 for every column",
          np.max(np.abs(overlaps - 1)) < 1e-12)
    check("projectors |v⟩⟨v| agree to 1e-12 (gauge invariant)",
          max(np.max(np.abs(np.outer(v_h[:, j], v_h[:, j].conj()) - np.outer(v_e[:, j], v_e[:, j].conj())))
              for j in range(6)) < 1e-12)
    check("after fix_eigenvector_gauge the vectors agree to 1e-12",
          np.max(np.abs(course.fix_eigenvector_gauge(v_h) - course.fix_eigenvector_gauge(v_e))) < 1e-12)

    exercise_answers()
    p_eq = float(course.rabi_probability(np.pi / math.sqrt(2), 1.0, 1.0))
    p_ev = abs(course.evolve(course.rabi_hamiltonian(1.0, 1.0), g, np.pi / math.sqrt(2))[1]) ** 2
    print(f"  2. Δ = Ω = 1: P_max = {p_eq:.6f} at t = π/√2 = {np.pi / math.sqrt(2):.6f}")
    check_close("2. P_max at Δ = Ω is 1/2 (evolution)", p_ev, 0.5, 1e-12)
    vecs = np.linalg.eigh(np.array([[0.3, 0.3], [0.3, -0.3]]))[1]
    weight = abs(vecs[1, 0]) ** 2
    print(f"  3. ε = 2V: lower state has weight {weight:.6f} on |2⟩")
    check_close("3. weight = (1 + 1/√2)/2", weight, (1 + 1 / math.sqrt(2)) / 2, 1e-12)
    om_si = 2 * np.pi * 1e6                       # Ω/2π = 1 MHz, in rad/s
    p_si = abs(course.evolve(course.rabi_hamiltonian(om_si, 0.0, hbar=course.HBAR), g, 0.5e-6,
                             hbar=course.HBAR)[1]) ** 2
    print(f"  4. Ω/2π = 1 MHz: π pulse = π/Ω = {np.pi / om_si * 1e6:.3f} μs; P after 0.5 μs = {p_si:.10f}")
    check_close("4. SI evolution over 0.5 μs gives full inversion", p_si, 1.0, 1e-12)
