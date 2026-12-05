def chapter_4():
    from scipy import special

    m = 1.0
    # --- equal-time correlator by numerical k-integration --------------------
    print("  equal-time correlator D(r) = <0|phi(t, x) phi(t, 0)|0>, m = 1:")
    print("      r    numeric k-integral   m K1(mr)/(4 pi^2 r)   massless 1/(4 pi^2 r^2)")
    for r in (0.1, 0.5, 1.0, 2.0, 4.0):
        num = course.wightman_equal_time_numeric(r, m)
        exact = m * special.k1(m * r) / (4 * np.pi**2 * r)
        print(f"    {r:4.1f}      {num:.6e}         {exact:.6e}          {1 / (4 * np.pi**2 * r * r):.6e}")
        check(f"r = {r:g}: k-integral = m K1(mr)/(4 pi^2 r) to 1e-8 (relative)", abs(num - exact) < 1e-8 * exact)
    check_close("wightman_function(0, 1, 1) = K1(1)/(4 pi^2)", float(course.wightman_function(0.0, 1.0, m).real),
                special.k1(1.0) / (4 * np.pi**2), 1e-15)

    # --- the commutator vanishes outside the light cone; D does not ----------
    print("  commutator C = <0|[phi(t, x), phi(0)]|0> = D(t - i eps, r) - D(-t - i eps, r), m = 1,")
    print("  by k-integration with e^{-eps E}:")
    print("    (t, r)      eps = 0.3      eps = 0.1      eps = 0.03     eps -> 0")
    for t, r in ((1.0, 2.0), (2.0, 1.0)):
        row = []
        for eps in (0.3, 0.1, 0.03):
            num = course.pauli_jordan_numeric(t, r, m, eps)
            cf = complex(course.wightman_function(t - 1j * eps, r, m) - course.wightman_function(-t - 1j * eps, r, m))
            check(f"({t:g}, {r:g}), eps = {eps}: k-integral = D(t - ie) - D(-t - ie) to 1e-11", abs(num - cf) < 1e-11)
            row.append(num.imag)
        lim = complex(course.pauli_jordan(t, r, m))
        print(f"    ({t:g}, {r:g})   " + "".join(f"{v:+.5e}i " for v in row) + f"  {lim.imag:+.5e}i")
        cont = complex(course.wightman_function(t - 1e-10j, r, m) - course.wightman_function(-t - 1e-10j, r, m))
        check(f"({t:g}, {r:g}): eps -> 0 of the K1 form = the J1 form to 1e-8", abs(cont - lim) < 1e-8)
    sig = math.sqrt(3.0)
    check_close("(2, 1): i m J1(m sigma)/(4 pi sigma), sigma = sqrt 3", complex(course.pauli_jordan(2.0, 1.0, m)).imag,
                special.j1(sig) / (4 * np.pi * sig), 1e-14)
    d_space = complex(course.wightman_function(1.0, 2.0, m)).real
    print(f"  but at the spacelike point (1, 2): D = m K1(m sqrt 3)/(4 pi^2 sqrt 3) = {d_space:.6e} != 0")
    check_close("D(1, 2) = K1(sqrt 3)/(4 pi^2 sqrt 3)", d_space, special.k1(sig) / (4 * np.pi**2 * sig), 1e-15)

    # --- one mode: contours and the i eps prescription -----------------------
    print("  one mode, omega = 1, eps = 0.1: G(t) = int dk0/(2 pi) e^{-i k0 t} G~(k0) on the real k0 axis")
    print("    prescription     t     numeric                       closed form")
    for kind in ("feynman", "retarded", "advanced"):
        for t in (2.0, -2.0):
            num = course.mode_propagator_numeric(t, 1.0, 0.1, kind)
            cf = complex(course.mode_propagator(t, 1.0, 0.1, kind))
            nr, ni, cr, ci = (_ch04_clean(v) for v in (num.real, num.imag, cf.real, cf.imag))
            print(f"    {kind:10s}  {t:+5.1f}   {nr:+.7f} {ni:+.7f}i   {cr:+.7f} {ci:+.7f}i")
            check(f"{kind}, t = {t:+g}: numeric = closed form to 1e-9", abs(num - cf) < 1e-9)
    wp = np.sqrt(1.0 - 0.1j)
    check_close("Feynman, eps -> 0: G(2) -> e^{-2i}/2 (real part)",
                complex(course.mode_propagator(2.0, 1.0, 1e-12)).real, math.cos(2.0) / 2, 1e-11)
    print(f"  Feynman poles at k0 = +-omega', omega' = sqrt(omega^2 - i eps) = {wp.real:.7f} {wp.imag:+.7f}i")
    check_close("Im omega' = -sqrt((|1 - 0.1i| - 1)/2)", wp.imag, -math.sqrt((math.hypot(1, 0.1) - 1) / 2), 1e-15)

    exercise_answers()
    r = 0.01
    ratio = float(course.wightman_function(0.0, r, m).real) * 4 * np.pi**2 * r * r
    print(f"  1. D(0.01)/(massless 1/(4 pi^2 r^2)) = {ratio:.6f}")
    check_close("1. mr K1(mr) at mr = 0.01 = 1 + (x^2/2)(ln(x/2) + gamma - 1/2), x = 0.01", ratio,
                1 + 0.5 * r**2 * (math.log(r / 2) + np.euler_gamma - 0.5), 1e-8)
    r = 10.0
    asym = m / (4 * np.pi**2 * r) * math.sqrt(np.pi / (2 * m * r)) * math.exp(-m * r)
    ratio = float(course.wightman_function(0.0, r, m).real) / asym
    series, term = 1.0, 1.0
    for k in range(1, 6):                              # Hankel series of K1: prod (4 - (2j-1)^2)/(k! (8x)^k)
        term *= (4 - (2 * k - 1) ** 2) / (k * 8 * r)
        series += term
    print(f"  2. D(10) / leading asymptotic form = {ratio:.6f}  (Hankel series to 1/x^5: {series:.6f})")
    check_close("2. ratio vs the asymptotic series 1 + 3/(8x) - 15/(128x^2) + ..., x = 10", ratio, series, 1e-6)
    # 3. one oscillator: <0|x(t) x(0)|0> = e^{-i omega t}/(2 omega), from a grid Hamiltonian
    x, h = course.grid(600, 12.0)
    energies, states = course.eigenstates(course.fd_hamiltonian(0.5 * x**2, h), k=6, h=h)
    amp = (states[:, 0] * x * h) @ states                      # <0|x|n>
    corr = np.sum(amp**2 * np.exp(-1j * (energies - energies[0]) * 2.0))
    print(f"  3. grid oscillator: <0|x(2) x(0)|0> = {corr.real:+.5f} {corr.imag:+.5f}i;"
          f"  e^(-2i)/2 = {math.cos(2) / 2:+.5f} {-math.sin(2) / 2:+.5f}i")
    check("3. grid <0|x(t)x(0)|0> = e^{-i t}/2 at t = 2 to 1e-4", abs(corr - np.exp(-2j) / 2) < 1e-4)


def _ch04_clean(v):
    """Round values below the print precision to +0.0, so that no '-0.0000000' appears."""
    return 0.0 if abs(v) < 5e-8 else float(v)
