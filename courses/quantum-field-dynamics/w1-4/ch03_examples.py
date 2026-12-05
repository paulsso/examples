def _ch03_fit(lams, values, constant):
    """Least-squares Taylor coefficients c1..c5 of values(λ) − constant."""
    lams = np.asarray(lams)
    scale = lams.max()
    t = lams / scale
    basis = np.stack([t**k for k in range(1, 6)], axis=1)
    coef, *_ = np.linalg.lstsq(basis, np.asarray(values) - constant, rcond=None)
    return coef / scale ** np.arange(1, 6)


def chapter_3():
    from fractions import Fraction as F
    from scipy import special as _sp

    lam = 1.0
    z_quad = math.exp(course.zero_dim_w(lam))
    z_bessel = math.sqrt(3 / (2 * math.pi * lam)) * _sp.kve(0.25, 3 / (4 * lam))
    print("zero-dimensional phi^4: Z(lambda, J) = int dx/sqrt(2 pi) exp(-x^2/2 - lambda x^4/4! + J x)")
    print(f"  Z(1): quadrature {z_quad:.10f}, sqrt(3/(2 pi lambda)) e^(3/(4 lambda)) K_1/4(3/(4 lambda)) = {z_bessel:.10f}")
    check_close("Z(1) quadrature vs Bessel closed form", z_quad, z_bessel, 1e-12)

    # diagram counting: (symmetry factors), sign (-1)^V from the vertex -lambda
    diagrams = {
        "W":      [F(0), -F(1, 8), F(1, 16) + F(1, 48)],            # figure-eight; dumbbell + basketball
        "G2":     [F(1), -F(1, 2), F(1, 4) + F(1, 4) + F(1, 6)],    # tadpole; cactus, double scoop, sunset
        "G4":     [F(0), -F(1), 3 * F(1, 2) + 4 * F(1, 2)],         # vertex; s,t,u bubbles + leg tadpoles
        "Gamma2": [F(1), F(1, 2), -(F(1, 4) + F(1, 6))],            # 1PI only: no cactus
        "Gamma4": [F(0), F(1), -3 * F(1, 2)],                     # vertex; s,t,u bubbles
    }
    series = course.zero_dim_series(3)
    lams = np.linspace(0.002, 0.016, 8)
    w_q = [course.zero_dim_w(x) for x in lams]
    x2_q = np.array([course.zero_dim_w(x, moment=2) for x in lams])
    x4_q = np.array([course.zero_dim_w(x, moment=4) for x in lams])
    g4_q = x4_q - 3 * x2_q**2
    fits = {
        "W": (0.0, _ch03_fit(lams, w_q, 0.0)),
        "G2": (1.0, _ch03_fit(lams, x2_q, 1.0)),
        "G4": (0.0, _ch03_fit(lams, g4_q, 0.0)),
        "Gamma2": (1.0, _ch03_fit(lams, 1 / x2_q, 1.0)),
        "Gamma4": (0.0, _ch03_fit(lams, -g4_q / x2_q**4, 0.0)),
    }
    print("coefficients of lambda^0, lambda^1, lambda^2: diagrams | exact series | quadrature fit (8 lambdas in [0.002, 0.016])")
    for key in ("W", "G2", "G4", "Gamma2", "Gamma4"):
        d, s = diagrams[key], series[key][:3]
        c0, fit = fits[key]
        print(f"  {key:7s} {', '.join(str(x) for x in d):16s} | {', '.join(str(x) for x in s):16s} |"
              f" {c0:.0f}, {fit[0]:+.6f}, {fit[1]:+.6f}")
        check(f"{key}: diagram counting = exact series to lambda^2", d == s)
        check(f"{key}: quadrature fit = diagrams to 1e-4",
              abs(fit[0] - float(d[1])) < 1e-4 and abs(fit[1] - float(d[2])) < 1e-4)

    # loop expansion = hbar expansion of Gamma(phi)
    phi = 1.0
    s_cl = phi**2 / 2 + lam * phi**4 / 24
    s2, s3, s4 = 1 + lam * phi**2 / 2, lam * phi, lam
    one_loop = 0.5 * math.log(s2)
    two_loop = s4 / (8 * s2**2) - s3**2 / (12 * s2**3)
    print("loop expansion of Gamma(phi) = S + hbar/2 ln S'' + hbar^2 [S''''/(8 S''^2) - S'''^2/(12 S''^3)] + ...,"
          " phi = 1, lambda = 1:")
    print(f"  S(phi) = {s_cl:.8f}, one-loop (1/2) ln S'' = {one_loop:.8f}, two-loop coefficient = 5/162 = {two_loop:.8f}")
    c2 = {}
    for hb in (0.1, 0.05, 0.025, 0.0125):
        gam, _ = course.zero_dim_effective_action(phi, lam, hb)
        c2[hb] = (gam - s_cl - hb * one_loop) / hb**2
        print(f"  hbar = {hb:6.4f}: Gamma = {gam:.8f}, (Gamma - S)/hbar = {(gam - s_cl) / hb:.6f},"
              f" (Gamma - S - hbar/2 ln S'')/hbar^2 = {c2[hb]:.5f}")
    rich = 2 * c2[0.0125] - c2[0.025]
    print(f"  Richardson 2 c(0.0125) - c(0.025) = {rich:.6f}")
    check("two-loop coefficient from the numerical Legendre transform = 5/162 to 2e-5", abs(rich - 5 / 162) < 2e-5)
    check_close("two-loop formula = 5/162 at phi = lambda = 1", two_loop, 5 / 162, 1e-15)

    # where it fails: the series is asymptotic
    print("the series Z(lambda) = sum (-lambda/24)^n (4n-1)!!/n! is asymptotic:")
    print("  lambda = 1: partial sums N = 0..6: "
          + " ".join(f"{v:.4f}" for v in course.zero_dim_partial_sums(1.0, 6)) + f"  (exact {z_bessel:.4f})")
    ps1 = course.zero_dim_partial_sums(1.0, 12)
    n1 = int(np.argmin(np.abs(ps1 - z_bessel)))
    rel1 = abs(ps1[n1] - z_bessel) / z_bessel
    print(f"  lambda = 1: best partial sum N = {n1}, {ps1[n1]:.4f}, relative error {100 * rel1:.1f}%")
    check("lambda = 1: no partial sum is better than 4%", n1 == 1 and rel1 > 0.04)
    for lv in (0.2, 0.1):
        exact = math.sqrt(3 / (2 * math.pi * lv)) * _sp.kve(0.25, 3 / (4 * lv))
        ps = course.zero_dim_partial_sums(lv, 60)
        err = np.abs(ps - exact)
        nbest = int(np.argmin(err))
        nxt = abs(ps[nbest + 1] - ps[nbest])
        print(f"  lambda = {lv}: best truncation N = {nbest} (3/(2 lambda) = {3 / (2 * lv):.1f}),"
              f" error {err[nbest]:.2e} < next term {nxt:.2e}; e^(-3/(2 lambda)) = {math.exp(-3 / (2 * lv)):.2e};"
              f" N = 60 error {err[60]:.1e}")
        check(f"lambda = {lv}: optimal N within 1 of 3/(2 lambda), error below the first omitted term",
              abs(nbest - 3 / (2 * lv)) <= 1 and err[nbest] < nxt)
        check(f"lambda = {lv}: the series diverges (N = 60 error > 1)", err[60] > 1)

    exercise_answers()
    w3 = series["W"][3]
    print(f"  Ex 1: lambda^3 coefficient of W: series {w3} = {float(w3):.6f}, quadrature fit {fits['W'][1][2]:+.4f}")
    check("Ex 1 exact lambda^3 coefficient = -11/96", w3 == F(-11, 96))
    check("Ex 1 quadrature fit of lambda^3 = -11/96 to 2e-3", abs(fits["W"][1][2] + 11 / 96) < 2e-3)
    zq = math.exp(course.zero_dim_w(0.2))
    ps = course.zero_dim_partial_sums(0.2, 12)
    nb = int(np.argmin(np.abs(ps - zq)))
    print(f"  Ex 2: lambda = 0.2: Z = {zq:.8f}; best partial sum N = {nb}: {ps[nb]:.8f}")
    check("Ex 2 optimal truncation N = 7 at lambda = 0.2", nb == 7)
    nn = 100
    ratio = (4 * nn + 3) * (4 * nn + 1) / (24 * (nn + 1))
    print(f"  Ex 4: |c_(n+1)/c_n| at n = 100: {ratio:.4f}; 2n/3 = {2 * nn / 3:.4f}")
    check_close("Ex 4 coefficient ratio ~ 2n/3", ratio / (2 * nn / 3), 1.0, 0.01)
