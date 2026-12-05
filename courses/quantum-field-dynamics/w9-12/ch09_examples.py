def chapter_9():
    def r8(x):  # 8 significant digits: printed values independent of platform rounding
        return float(f"{float(x):.8g}")
    from fractions import Fraction
    from scipy import special

    # --- SU(3) structure constants from the Gell-Mann matrices
    t3 = course.gell_mann_matrices() / 2
    f3 = course.structure_constants(t3)
    table = {(1, 2, 3): 1.0, (1, 4, 7): 0.5, (1, 5, 6): -0.5, (2, 4, 6): 0.5,
             (2, 5, 7): 0.5, (3, 4, 5): 0.5, (3, 6, 7): -0.5,
             (4, 5, 8): math.sqrt(3) / 2, (6, 7, 8): math.sqrt(3) / 2}
    print("SU(3) structure constants f^abc (a < b < c, nonzero), from -2i Tr([T^a, T^b] T^c):")
    found = {}
    for a in range(8):
        for b in range(a + 1, 8):
            for c in range(b + 1, 8):
                if abs(f3[a, b, c]) > 1e-12:
                    found[(a + 1, b + 1, c + 1)] = f3[a, b, c]
    print("  " + ", ".join(f"f{k[0]}{k[1]}{k[2]} = {v:+.6f}" for k, v in found.items()))
    check("nonzero independent f^abc: 9, at the textbook index triples", sorted(found) == sorted(table))
    check("each equals the textbook value (1, ±1/2, √3/2) to 1e-14",
          all(abs(found[k] - table[k]) < 1e-14 for k in table))
    perm = max(np.max(np.abs(f3 + f3.transpose(1, 0, 2))), np.max(np.abs(f3 + f3.transpose(0, 2, 1))))
    check("f^abc totally antisymmetric (to 1e-14)", perm < 1e-14)
    check("Jacobi identity for SU(3): max violation < 1e-14", course.jacobi_violation(f3) < 1e-14)

    # --- SU(2): f = ε
    f2 = course.structure_constants(course.sun_generators(2))
    eps = np.zeros((3, 3, 3))
    for (i, j, k), s in {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1,
                         (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.items():
        eps[i, j, k] = s
    check("SU(2) from σ/2: f^abc = ε^abc (to 1e-15)", np.max(np.abs(f2 - eps)) < 1e-15)

    # --- Casimirs and index for N = 2..5, against closed forms
    print("Casimirs from the matrices (fundamental: Σ TᵃTᵃ; adjoint: (T_A^a)_bc = -i f^abc):")
    print("   N   dim   C_F       C_A       T_F       T_A")
    rows = []
    for n in (2, 3, 4, 5):
        tf = course.sun_generators(n)
        ta = course.adjoint_generators(course.structure_constants(tf))
        rows.append((n, len(tf), course.quadratic_casimir(tf), course.quadratic_casimir(ta),
                     course.dynkin_index(tf), course.dynkin_index(ta),
                     course.jacobi_violation(course.structure_constants(tf))))
        print(f"  {n:2d}   {len(tf):3d}   " + "  ".join(f"{v:.6f}" for v in rows[-1][2:6]))
    for n, dim, cf, ca, tfi, tai, jac in rows:
        check(f"SU({n}): N²-1 generators, C_F = (N²-1)/2N, C_A = N, T_F = 1/2, T_A = N, Jacobi",
              dim == n * n - 1 and abs(cf - (n * n - 1) / (2 * n)) < 1e-12 and abs(ca - n) < 1e-12
              and abs(tfi - 0.5) < 1e-15 and abs(tai - n) < 1e-12 and jac < 1e-14)
    gm = course.sun_generators(3)
    check("generalized Gell-Mann SU(3) generators = λ/2 up to order (same Casimir, same f norm)",
          abs(course.quadratic_casimir(gm) - course.quadratic_casimir(t3)) < 1e-14
          and abs(np.sum(course.structure_constants(gm) ** 2) - np.sum(f3 ** 2)) < 1e-12)
    check_close("SU(3) C_F", course.quadratic_casimir(t3), 4 / 3, 1e-14)
    check_close("SU(3) C_A", course.quadratic_casimir(course.adjoint_generators(f3)), 3.0, 1e-13)
    check_close("Σ_abc (f^abc)² = N(N²-1) for SU(3)", np.sum(f3 ** 2), 24.0, 1e-12)

    # --- Faddeev–Popov and Gribov copies in the two-variable gauge model
    z_exact = math.pi ** 1.5 / 2 * (1 + special.erf(1.0))
    z = course.gauge_orbit_partition_function()
    z_naive = course.gauge_fixed_partition_function("naive")
    z_copies = course.gauge_fixed_partition_function("copies")
    z_signed = course.gauge_fixed_partition_function("signed")
    print("gauge model S = (|x|² - 1)², x in R², gauge group SO(2), gauge G(x) = x2 = 0:")
    print(f"  Z without gauge fixing (2D quadrature)      = {z:.8f}")
    print(f"  Z with Δ = |x1| (both Gribov copies)         = {z_naive:.8f}  (ratio {z_naive / z:.6f})")
    print(f"  Z with Δ = |x1|/2 (copies counted)           = {z_copies:.8f}")
    print(f"  Z with signed Δ = x1 (ghost determinant)     = {abs(z_signed):.1f}")
    check_close("Z = (π^{3/2}/2)(1 + erf 1), closed form", r8(z), r8(z_exact), 1e-7)
    check_close("Z with the copy-corrected FP determinant", r8(z_copies), r8(z_exact), 1e-7)
    check_close("naive FP determinant overcounts by the 2 Gribov copies", r8(z_naive / z_exact), 2.0, 1e-7)
    check("signed (ghost) determinant: the copies cancel, Z = 0", abs(z_signed) < 1e-12)

    exercise_answers()
    # Ex 1: completeness Σ_a T^a_ij T^a_kl = ½(δ_il δ_kj − δ_ij δ_kl/N), contracted to C_F = (N² − 1)/2N.
    for n in (2, 3, 4):
        t = course.sun_generators(n)
        lhs = np.einsum("aij,akl->ijkl", t, t)
        d = np.eye(n)
        rhs = 0.5 * (np.einsum("il,kj->ijkl", d, d) - np.einsum("ij,kl->ijkl", d, d) / n)
        check(f"Ex1 SU({n}) completeness (Fierz) relation holds to 1e-14", np.max(np.abs(lhs - rhs)) < 1e-14)
    # Ex 2: colour factor of one-gluon exchange between q and q̄: Σ_a Tᵃ ⊗ (−Tᵃ*).
    tt = sum(np.kron(t, -t.conj()) for t in t3)
    ev = np.sort(np.linalg.eigvalsh(tt))
    print(f"  Ex2 q-qbar colour factor eigenvalues: {ev[0]:+.6f} (x1), {ev[-1]:+.6f} (x8)")
    check_close("Ex2 singlet: -C_F = -4/3", r8(ev[0]), r8(-4 / 3), 1e-12)
    check("Ex2 octet: +1/(2N) = +1/6, eight-fold", np.allclose(ev[1:], 1 / 6, atol=1e-12))
    # Ex 3: restricting the gauge slice to x1 > 0 (one copy per orbit) restores Z with Δ = |x1|.
    from scipy import integrate
    half, _ = integrate.quad(lambda x: x * np.exp(-course.gauge_orbit_model_action(x)), 0, 3,
                             epsabs=1e-13, epsrel=1e-12)
    print(f"  Ex3 2 pi int_0^inf x1 e^-S dx1 = {2 * math.pi * half:.8f}")
    check_close("Ex3 the fundamental region x1 > 0 gives Z", r8(2 * math.pi * half), r8(z_exact), 1e-7)
