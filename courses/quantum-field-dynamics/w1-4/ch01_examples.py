def chapter_1():
    from scipy import special as _sp

    # --- Gaussian integral in N = 3 dimensions, with a source
    a = np.array([[2.0, 0.5, 0.0], [0.5, 1.5, 0.3], [0.0, 0.3, 1.0]])
    j = np.array([0.3, -0.2, 0.5])
    z_closed = course.gaussian_integral_closed(a, j)
    z_grid, mean, second = course.gaussian_integral_grid(a, j, half_width=10.0, points=61)
    # independent closed form: eigenvalues of A and an explicit solve
    lam = np.linalg.eigvalsh(a)
    ainv = np.linalg.inv(a)
    z_eig = (2 * np.pi) ** 1.5 / np.sqrt(np.prod(lam)) * math.exp(0.5 * j @ ainv @ j)
    print("N = 3 Gaussian, A = [[2, 0.5, 0], [0.5, 1.5, 0.3], [0, 0.3, 1]], J = (0.3, -0.2, 0.5):")
    print(f"  det A = {np.prod(lam):.6f}, J.A^-1.J = {j @ ainv @ j:.8f}")
    print(f"  closed form (2 pi)^(3/2) det(A)^(-1/2) exp(J.A^-1.J/2) = {z_closed:.8f}")
    print(f"  trapezoid rule, 61^3 points on [-10, 10]^3            = {z_grid:.8f}")
    check_close("Z closed form vs eigenvalue product", z_closed, z_eig, 1e-10)
    check_close("Z grid vs closed form", z_grid, z_eig, 1e-9)
    conn = second - np.outer(mean, mean)
    err_mean = float(np.max(np.abs(mean - ainv @ j)))
    err_conn = float(np.max(np.abs(conn - ainv)))
    check("grid: <x> = A^-1 J and <x_i x_j> - <x_i><x_j> = (A^-1)_ij to 1e-10", err_mean < 1e-10 and err_conn < 1e-10)
    m4 = course.gaussian_moment_grid(a, (2, 2, 0))
    wick = ainv[0, 0] * ainv[1, 1] + 2 * ainv[0, 1] ** 2
    print(f"  Wick: <x1^2 x2^2> = {m4:.8f}, G11 G22 + 2 G12^2 = {wick:.8f}")
    check_close("four-point moment = sum over 3 pairings", m4, wick, 1e-10)
    npair = len(course.wick_pairings(4))
    check("wick_pairings(4) has 3 terms", npair == 3)

    # --- free field on a periodic 8x8 lattice: propagator = A^-1 = Fourier sum
    mass = 0.5
    k = course.free_field_kernel((8, 8), mass)
    g_matrix = np.linalg.inv(k)[0].reshape(8, 8)
    g_fourier = course.lattice_propagator_fourier((8, 8), mass)
    print("free scalar field, 8x8 periodic lattice, m = 0.5 (lattice units, a = 1):")
    for (x, y) in [(0, 0), (1, 0), (1, 1), (4, 4)]:
        print(f"  G({x},{y}): A^-1 {g_matrix[x, y]:.8f}   momentum sum {g_fourier[x, y]:.8f}")
    err = float(np.max(np.abs(g_matrix - g_fourier)))
    check("lattice propagator: A^-1 = momentum sum 1/(m^2 + phat^2) to 1e-12", err < 1e-12)
    # W[J] = (1/2) J.G.J for two unit sources: the cross term is the exchange
    src = np.zeros(64)
    src[0] = src[3 * 8 + 0] = 1.0
    w_two = 0.5 * src @ np.linalg.solve(k, src)
    print(f"  two unit sources at (0,0) and (3,0): W = ln Z[J]/Z[0] = {w_two:.8f} = G(0) + G(3,0)")
    check_close("W[J] for two sources", w_two, g_fourier[0, 0] + g_fourier[3, 0], 1e-12)

    # --- Grassmann integrals: det A, not det A^(-1/2)
    one = course.grassmann_gaussian([[1.7]])
    b = np.array([[2.0, 1.0], [0.5, 3.0]])
    two = course.grassmann_gaussian(b)
    det_b = b[0, 0] * b[1, 1] - b[0, 1] * b[1, 0]
    prop = course.grassmann_gaussian(b, insert=(0, 1)) / two
    binv01 = -b[0, 1] / det_b
    c = np.array([[3.0, 1.0, 0.5], [0.2, 2.0, 1.0], [0.3, -0.4, 1.5]])
    three = course.grassmann_gaussian(c)
    p = np.array([[0, 1.0, 2, 3], [-1, 0, 4, 5], [-2, -4, 0, 6], [-3, -5, -6, 0]])
    pf = course.grassmann_pfaffian(p)
    pf_formula = p[0, 1] * p[2, 3] - p[0, 2] * p[1, 3] + p[0, 3] * p[1, 2]
    print("Grassmann (Berezin) integrals, explicit algebra:")
    print(f"  one pair, a = 1.7: int dtheta-bar dtheta exp(-theta-bar a theta) = {one:.6f}")
    print(f"  two pairs, A = [[2, 1], [0.5, 3]]: {two:.6f}   det A = {det_b:.6f}")
    print(f"  <theta_1 theta-bar_2> = {prop:.8f}   (A^-1)_12 = {binv01:.8f}")
    print(f"  three pairs: {three:.6f}   det A = {np.linalg.det(c):.6f}")
    print(f"  four real generators: {pf:.6f}   Pf = a12 a34 - a13 a24 + a14 a23 = {pf_formula:.6f}")
    check_close("one Grassmann pair gives a", one, 1.7, 1e-14)
    check_close("two pairs give det A", two, det_b, 1e-12)
    check_close("Grassmann propagator = (A^-1)_12", prop, binv01, 1e-12)
    check_close("three pairs give det A", three, np.linalg.det(c), 1e-10)
    check_close("real generators give the Pfaffian", pf, pf_formula, 1e-12)
    check_close("Pf^2 = det A", pf**2, np.linalg.det(p), 1e-9)

    # --- where it fails: the oscillating Minkowski integral
    exact = math.sqrt(2 * math.pi) * complex(math.cos(math.pi / 4), math.sin(math.pi / 4))
    print("one mode of the Minkowski path integral, I(L) = int_{-L}^{L} exp(i x^2/2) dx:")
    print(f"  I(inf) = sqrt(2 pi) e^(i pi/4) = {exact.real:.6f} + {exact.imag:.6f}i")
    for half in (5.0, 10.0, 20.0):
        v = course.fresnel_truncated(half)
        s_f, c_f = _sp.fresnel(half / math.sqrt(math.pi))
        v_ref = 2 * math.sqrt(math.pi) * complex(c_f, s_f)
        print(f"  L = {half:4.0f}: I = {v.real:.6f} + {v.imag:.6f}i, |I - I(inf)| = {abs(v - exact):.5f}"
              f" (2/L = {2 / half:.5f}), int |integrand| = {2 * half:.0f}")
        check(f"I({half:.0f}) = 2 sqrt(pi) (C + iS) with scipy's Fresnel integrals, to 1e-12", abs(v - v_ref) < 1e-12)
    v_eps = course.fresnel_truncated(1e3, eps=0.01)
    ref_eps = np.sqrt(2 * np.pi / (0.01 - 1j))
    print(f"  with epsilon = 0.01: I(1000) = {v_eps.real:.6f} + {v_eps.imag:.6f}i"
          f" = sqrt(2 pi/(epsilon - i)) = {ref_eps.real:.6f} + {ref_eps.imag:.6f}i")
    check("damped integral reaches sqrt(2 pi/(epsilon - i)) to 1e-12", abs(v_eps - ref_eps) < 1e-12)

    exercise_answers()
    # Ex 1: A = [[2,1],[1,2]], J = (1,0)
    z_ex = course.gaussian_integral_closed([[2.0, 1.0], [1.0, 2.0]], [1.0, 0.0])
    z_ex_grid = course.gaussian_integral_grid([[2.0, 1.0], [1.0, 2.0]], [1.0, 0.0], 12.0, 201)[0]
    print(f"  Ex 1: Z = (2 pi/sqrt 3) e^(1/3) = {z_ex:.6f} (grid {z_ex_grid:.6f})")
    check_close("Ex 1 closed form", z_ex, 2 * math.pi / math.sqrt(3) * math.exp(1 / 3), 1e-12)
    check_close("Ex 1 grid", z_ex_grid, 2 * math.pi / math.sqrt(3) * math.exp(1 / 3), 1e-9)
    # Ex 2: (2n-1)!! pairings
    n8 = len(course.wick_pairings(8))
    print(f"  Ex 2: Wick pairings of 8 fields = {n8} = 7!! = {7 * 5 * 3}")
    check("Ex 2 pairings = 105", n8 == 105)
    # Ex 3: one complex boson and one complex fermion with the same a: Z = 1
    boson = course.gaussian_integral_closed(2 * 1.7 * np.eye(2)) / math.pi
    print(f"  Ex 3: boson 1/a = {boson:.6f}, fermion a = {one:.6f}, product = {boson * one:.12f}")
    check_close("Ex 3 boson x fermion = 1", boson * one, 1.0, 1e-12)
    # Ex 4: the truncation error ~ 2/L
    r = abs(course.fresnel_truncated(20.0) - exact) * 20.0 / 2
    print(f"  Ex 4: (L/2)|I(L) - I(inf)| at L = 20: {r:.5f}")
    check_close("Ex 4 tail ~ 2/L", r, 1.0, 1e-4)
