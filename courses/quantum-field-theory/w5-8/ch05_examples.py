def chapter_5():
    from fractions import Fraction

    from scipy import integrate

    def double_factorial(k):
        out = 1
        while k > 1:
            out *= k
            k -= 2
        return out

    def edges_text(d):
        return " ".join(f"{a}-{b}" for a, b in d["edges"])

    # --- series coefficients of the zero-dimensional theory
    print("zero-dimensional phi^4: Z(lam) = int dx exp(-x^2/2 - lam x^4/4!)/sqrt(2 pi) = sum c_n lam^n")
    coeffs = [course.phi4_zero_dim_coefficient(n) for n in range(4)]
    print("  c_0..c_3 =", ", ".join(str(c) for c in coeffs))
    # independent: the Gaussian moments <x^{4n}> = (4n-1)!! by quadrature
    for n in range(1, 4):
        moment, _ = integrate.quad(lambda x: x ** (4 * n) * math.exp(-x * x / 2), -np.inf, np.inf)
        moment /= math.sqrt(2 * math.pi)
        check_close(f"c_{n} = (-1)^n <x^{4 * n}>/(4!^n n!) with the moment by quadrature",
                    float(coeffs[n]), (-1) ** n * moment / (24**n * math.factorial(n)), 1e-10)

    # --- diagrams from brute-force Wick contraction
    print("Feynman diagrams of <phi(x1)..phi(xE) (phi^4)^n> by enumerating all Wick contractions:")
    known = {  # hand-derived symmetry factors 1/S of the connected diagrams
        (1, 0): [Fraction(1, 8)],
        (2, 0): [Fraction(1, 16), Fraction(1, 48)],
        (1, 2): [Fraction(1, 2)],
        (2, 2): [Fraction(1, 4), Fraction(1, 4), Fraction(1, 6)],
    }
    for (n, e), want in known.items():
        diagrams = course.phi4_wick_diagrams(n, e)
        total = sum(d["count"] for d in diagrams)
        plural = "diagram" if len(diagrams) == 1 else "diagrams"
        print(f"  n = {n}, E = {e}: {total} contractions -> {len(diagrams)} {plural}"
              + ("; the connected ones:" if e else ":"))
        for d in diagrams:
            if e and not d["connected"]:
                continue
            tag = "connected" if d["connected"] else "with a vacuum bubble"
            print(f"    1/S = {str(d['weight']):>6}  {tag:<20} {edges_text(d)}")
        check(f"n = {n}, E = {e}: contractions = (4n + E - 1)!! = {double_factorial(4 * n + e - 1)}",
              total == double_factorial(4 * n + e - 1))
        got = sorted((d["weight"] for d in diagrams if d["connected"]), reverse=True)
        check(f"n = {n}, E = {e}: connected 1/S = {[str(w) for w in got]} (hand-derived)",
              got == sorted(want, reverse=True))
        if e == 0:
            check(f"n = {n}: sum of all vacuum 1/S = |c_{n}| = {abs(coeffs[n])}",
                  sum(d["weight"] for d in diagrams) == abs(coeffs[n]))
    connected2 = sum(d["weight"] for d in course.phi4_wick_diagrams(2, 0) if d["connected"])
    log_z2 = coeffs[2] - coeffs[1] ** 2 / 2
    print(f"  order lam^2 of ln Z: {log_z2}; connected vacuum diagrams: {connected2}")
    check("ln Z sums connected diagrams: c_2 - c_1^2/2 = 1/48 + 1/16 = 1/12", log_z2 == connected2 == Fraction(1, 12))

    # --- exact Z by quadrature against the Bessel closed form
    for lam in (0.1, 1.0):
        z_q = float(course.phi4_zero_dim_partition(lam))
        z_b = float(course.phi4_zero_dim_partition_bessel(lam))
        print(f"Z({lam}) = {z_q:.10f} (quadrature), {z_b:.10f} (Bessel K_1/4)")
        check_close(f"Z({lam}) quadrature vs closed form", z_q, z_b, 1e-12)

    # --- the asymptotic series at lam = 0.1
    lam = 0.1
    z = float(course.phi4_zero_dim_partition(lam))
    sums = course.phi4_zero_dim_partial_sums(lam, 30)
    print(f"partial sums at lam = {lam}: |S_N - Z|")
    for n_trunc in (1, 2, 5, 10, 15, 20, 25, 30):
        print(f"  N = {n_trunc:2d}: {abs(sums[n_trunc] - z):.2e}")
    errors = np.abs(sums - z)
    check("error falls from N = 1 to 15, then grows past N = 25",
          errors[15] < errors[10] < errors[5] < errors[1] and errors[30] > errors[25] > errors[20] > errors[15])
    n_star, smallest, _ = course.phi4_optimal_truncation(lam)
    best = int(np.argmin(errors))
    estimate = math.exp(-n_star) / math.sqrt(math.pi * n_star)
    print(f"  smallest term at n* = {n_star}: {smallest:.3e}; large-order estimate e^(-3/(2 lam))/sqrt(pi n*) = {estimate:.3e}")
    print(f"  best partial sum N = {best}: error {errors[best]:.2e}")
    check(f"n* = 3/(2 lam) = {round(3 / (2 * lam))}", n_star == round(3 / (2 * lam)))
    check_close("smallest term / large-order estimate", smallest / estimate, 1.0, 0.02)
    check("optimal-truncation error is below the smallest term", errors[best] < smallest)
    z1 = float(course.phi4_zero_dim_partition(1.0))
    errors1 = np.abs(course.phi4_zero_dim_partial_sums(1.0, 10) - z1)
    print(f"at lam = 1: best partial sum N = {int(np.argmin(errors1))}, error {errors1.min():.4f}")
    check("at lam = 1 the best truncation is N = 1, 4.4% off",
          int(np.argmin(errors1)) == 1 and abs(errors1.min() - 0.0439) < 5e-4)

    exercise_answers()
    # 1. sunset: 2 vertex orderings x 4 x 4 x 3! = 192 contractions of 4!^2 2! = 1152
    sunset = [d for d in course.phi4_wick_diagrams(2, 2) if d["connected"] and d["weight"] == Fraction(1, 6)]
    check("ex 1: sunset has 2*4*4*3! = 192 of 1152 contractions, 1/S = 1/6",
          len(sunset) == 1 and sunset[0]["count"] == 2 * 4 * 4 * 6)
    # 2. order lam^3: c_3 = -385/3072, connected vacuum sum 11/96
    c1, c2, c3 = coeffs[1], coeffs[2], coeffs[3]
    w3 = c3 - c1 * c2 + c1**3 / 3
    conn3 = sum(d["weight"] for d in course.phi4_wick_diagrams(3, 0) if d["connected"])
    conn3_list = sorted((d["weight"] for d in course.phi4_wick_diagrams(3, 0) if d["connected"]), reverse=True)
    print(f"  order lam^3: connected vacuum 1/S = {', '.join(str(w) for w in conn3_list)}")
    check(f"ex 2: c_3 = {c3} and -W_3 = {-w3} = sum of 4 connected diagrams {conn3}",
          c3 == Fraction(-385, 3072) and -w3 == conn3 == Fraction(11, 96)
          and conn3_list == [Fraction(1, 24), Fraction(1, 32), Fraction(1, 48), Fraction(1, 48)])
    # 3. large-order estimate of c_10
    c10 = abs(float(course.phi4_zero_dim_coefficient(10)))
    est10 = (2 / 3) ** 10 * math.factorial(10) / (math.sqrt(2) * math.pi * 10)
    print(f"  |c_10| = {c10:.4g}, estimate (2/3)^n n!/(sqrt2 pi n) = {est10:.4g}")
    check_close("ex 3: |c_10| / large-order estimate", c10 / est10, 1.0, 0.03)
    # 4. number of contractions for n = 2, E = 4
    check("ex 4: n = 2, E = 4 gives 11!! = 10395 contractions",
          sum(d["count"] for d in course.phi4_wick_diagrams(2, 4)) == 10395)
