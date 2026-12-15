#!/usr/bin/env python3
# ============================================================================
#  theory_examples.py — the worked examples of THEORY.md, self-checking
# ============================================================================
#
#  Every number quoted in THEORY.md is printed by this program, and every
#  example asserts its own result against an independent value (a closed
#  form, a second method, or a known constant); the process exits nonzero
#  on any failure. The course's functions come from qfd.py, the
#  module the notebooks use, so the notebooks compute what is checked here.
#
#  Run: make theory      (Python 3.10+, NumPy, SciPy; no Jupyter needed)
# ============================================================================

from __future__ import annotations

import math
import sys

import numpy as np

import qfd as course

PASSED = 0
TOTAL = 0


def check(label: str, ok: bool) -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += bool(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}")


def check_close(label: str, got: float, want: float, tol: float) -> None:
    check(f"{label}: got {got:.10g}, expected {want:.10g} (tol {tol:.2g})", abs(got - want) <= tol)


def exercise_answers() -> None:
    print("  --- exercise answers")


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

def chapter_2():
    m, a, sites = 1.0, 0.5, 64
    mh = float(course.lattice_mass(m, a))
    print(f"1D Euclidean free lattice field, m = 1, a = 0.5, N = {sites} periodic sites (beta = N a = 32):")
    print(f"  cosh(mhat) = 1 + m^2 a^2/2 = {1 + (m * a) ** 2 / 2:.6f} -> mhat = {mh:.8f}, mhat/a = {mh / a:.8f}")
    check_close("mhat = arccosh(1 + m^2 a^2/2)", mh, math.acosh(1 + (m * a) ** 2 / 2), 1e-14)
    g_mat = np.linalg.inv(course.free_field_kernel((sites,), m, a))[0]
    n = np.arange(sites)
    g_per = course.lattice_propagator_1d(n, m, a, sites)
    g_inf = course.lattice_propagator_1d(n, m, a)
    print("    x = n a   G: A^-1       closed form    continuum e^(-m x)/(2m)")
    for k in (0, 1, 2, 4, 8):
        print(f"    {k * a:5.1f}    {g_mat[k]:.8f}   {g_inf[k]:.8f}     {math.exp(-m * k * a) / (2 * m):.8f}")
    check("A^-1 = periodic closed form, all 64 separations, to 1e-12",
          float(np.max(np.abs(g_mat - g_per))) < 1e-12)
    check("periodic = infinite-lattice form for n <= 8 (wrap-around e^(-N mhat) ~ 1e-14)",
          float(np.max(np.abs(g_per[:9] - g_inf[:9]))) < 1e-12)
    m_eff = course.effective_mass(g_mat[:6], a)
    print(f"  effective mass ln(G(n)/G(n+1))/a, n = 0..4: {m_eff[0]:.8f} at every n")
    check("effective mass = mhat/a for n = 0..4", float(np.max(np.abs(m_eff - mh / a))) < 1e-10)
    print(f"  correlation length xi = a/mhat = {a / mh:.6f} (continuum 1/m = {1 / m:.6f})")

    print("lattice mass vs bare mass as a -> 0 (m = 1):")
    for sp in (0.5, 0.25, 0.125):
        diff = float(course.lattice_mass(m, sp)) / sp - m
        series = -m**3 * sp**2 / 24 + 3 * m**5 * sp**4 / 640
        print(f"  a = {sp:5.3f}: mhat/a - m = {diff:+.8f}   series -m^3 a^2/24 + 3 m^5 a^4/640 = {series:+.8f}")
        check_close(f"lattice-mass shift at a = {sp}", diff, series, 1e-3 * sp**6 + 1e-14)

    tmat, phi = course.gaussian_transfer_matrix(m, a, phi_max=10.0, points=201)
    lam_all = np.sort(np.linalg.eigvalsh(tmat))[::-1]
    lam = lam_all[:4]
    pred = math.sqrt(2 * math.pi) * np.exp(-mh * (np.arange(4) + 0.5))
    print("transfer matrix T(phi, phi') on 201 field values in [-10, 10] (lattice-field units):")
    print("  lambda_k/sqrt(2 pi), k = 0..3: " + "  ".join(f"{v:.8f}" for v in lam / math.sqrt(2 * math.pi)))
    print("  e^(-mhat (k + 1/2)):           " + "  ".join(f"{v:.8f}" for v in pred / math.sqrt(2 * math.pi)))
    check("transfer eigenvalues = sqrt(2 pi) e^(-mhat(k+1/2)), k = 0..3, to 1e-10",
          float(np.max(np.abs(lam - pred))) < 1e-10)
    gap = math.log(lam[0] / lam[1])
    print(f"  ln(lambda0/lambda1) = {gap:.8f} = mhat: T = sqrt(2 pi) e^(-aH), H = omega(k + 1/2), omega = mhat/a")
    check_close("transfer-matrix gap = mhat", gap, mh, 1e-10)
    check("T is a positive operator (leading 30 eigenvalues > 0)",
          bool(np.all(lam_all[:30] > 0)))

    nz = 16
    lnz_det = course.lattice_log_partition_1d(nz, m, a)
    lam_n = lam_all / math.sqrt(2 * math.pi)
    lnz_tr = math.log(float(np.sum(lam_n[lam_n > 0] ** nz)))
    omega, beta = mh / a, nz * a
    lnz_osc = -math.log(2 * math.sinh(beta * omega / 2))
    print(f"partition function, N = {nz} sites, beta = N a = {beta:.0f}:")
    print(f"  ln Z: determinant {lnz_det:.8f}   Tr T^N {lnz_tr:.8f}   oscillator -ln(2 sinh(beta omega/2)) {lnz_osc:.8f}")
    check_close("ln Z: determinant vs thermal oscillator", lnz_det, lnz_osc, 1e-10)
    check_close("ln Z: transfer-matrix trace vs thermal oscillator", lnz_tr, lnz_osc, 1e-9)
    f_free = -lnz_osc / beta
    print(f"  free energy -ln(Z)/beta = {f_free:.8f}; ground-state energy omega/2 = {omega / 2:.8f}")
    check_close("F = omega/2 + ln(1 - e^(-beta omega))/beta", f_free,
                omega / 2 + math.log(1 - math.exp(-beta * omega)) / beta, 1e-12)

    exercise_answers()
    xi = course.ising_chain_correlation_length(0.5)
    print(f"  Ex 1: Ising chain K = 0.5: xi = {xi:.7f} sites; 1/ln(coth K) = {1 / math.log(1 / math.tanh(0.5)):.7f}")
    check_close("Ex 1 Ising chain xi", xi, 1 / math.log(1 / math.tanh(0.5)), 1e-12)
    m_bare = 2 * math.sinh(0.5)
    print(f"  Ex 2: bare mass for mhat/a = 1 at a = 1: m = 2 sinh(1/2) = {m_bare:.7f}")
    check_close("Ex 2 tuned bare mass", float(course.lattice_mass(m_bare, 1.0)), 1.0, 1e-14)
    g16 = np.linalg.inv(course.free_field_kernel((nz,), m, a))[0, 0]
    g16_th = a / math.tanh(nz * mh / 2) / (2 * math.sinh(mh))
    print(f"  Ex 3: <phi^2> at beta = 8: lattice {g16:.8f}, a coth(N mhat/2)/(2 sinh mhat) = {g16_th:.8f},"
          f" continuum coth(beta m/2)/(2m) = {1 / math.tanh(beta * m / 2) / (2 * m):.8f}")
    check_close("Ex 3 thermal <phi^2>", g16, g16_th, 1e-12)
    g_a = course.lattice_propagator_fourier((1024, 1024), 0.1)[0, 0]
    g_b = course.lattice_propagator_fourier((1024, 1024), 0.05)[0, 0]
    print(f"  Ex 4: 2D, 1024^2 lattice: G(0) = {g_a:.5f} (m = 0.1), {g_b:.5f} (m = 0.05);"
          f" difference {g_b - g_a:.5f}, ln 4/(4 pi) = {math.log(4) / (4 * math.pi):.5f}")
    check_close("Ex 4 logarithmic infrared growth in 2D", g_b - g_a, math.log(4) / (4 * math.pi), 1e-3)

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

def _ch04_degree_from_topology(dim, external, vertices, field_power=4):
    """D = dL − 2I with I = (nV − E)/2 internal lines and L = I − V + 1 loops."""
    internal = (field_power * vertices - external) / 2
    loops = internal - vertices + 1
    return dim * loops - 2 * internal


def chapter_4():
    from scipy import special as _sp

    print("power counting for phi^4: D = d - (d-2)E/2 + (d-4)V, against D = dL - 2I from the topology:")
    for dim, ext in ((4, 2), (4, 4), (4, 6), (3, 2), (3, 4), (6, 4)):
        ds = [course.superficial_degree(dim, ext, v) for v in (1, 2, 3)]
        dt = [_ch04_degree_from_topology(dim, ext, v) for v in (1, 2, 3)]
        print(f"  d = {dim}, E = {ext}: D(V = 1, 2, 3) = " + ", ".join(f"{x:g}" for x in ds))
        check(f"d = {dim}, E = {ext}: formula = dL - 2I", ds == dt)
    dims = [(4, 3), (4, 4), (4, 6), (3, 6), (6, 3), (2, 8)]
    print("  coupling dimensions [g] = d - n(d-2)/2: "
          + ", ".join(f"phi^{n} in d = {d}: {course.coupling_mass_dimension(d, n):g}" for d, n in dims))
    check("[g] for phi^3, phi^4, phi^6 (d = 4), phi^6 (d = 3), phi^3 (d = 6), phi^8 (d = 2) = 1, 0, -2, 0, 0, 2",
          [course.coupling_mass_dimension(d, n) for d, n in dims] == [1, 0, -2, 0, 0, 2])
    gf = course.G_FERMI_GEV2
    v_ew = (math.sqrt(2) * gf) ** -0.5
    print(f"  Fermi theory: G_F = {gf:.7e} GeV^-2 has [G_F] = -2: G_F^(-1/2) = {gf ** -0.5:.2f} GeV,"
          f" v = (sqrt(2) G_F)^(-1/2) = {v_ew:.2f} GeV")
    check_close("electroweak scale v from G_F (PDG 246.22 GeV)", v_ew, 246.22, 0.01)

    print("master integral I(d, n) = int d^dk/(2 pi)^d (k^2 + Delta)^-n, Delta = 1.3: Gamma-function formula vs radial quadrature")
    for dim, n in ((2, 2), (3, 2), (3, 3), (3.5, 2), (1.5, 1)):
        f_val = float(course.loop_integral_dimreg(dim, n, 1.3))
        r_val = course.loop_integral_radial(dim, n, 1.3)
        print(f"  d = {dim:3g}, n = {n}: formula {f_val:.8g}   radial {r_val:.8g}")
        check_close(f"I(d = {dim:g}, n = {n}) formula vs radial", f_val, r_val, 1e-11)
    check_close("d = 3, n = 2 closed form 1/(8 pi sqrt(Delta))", course.loop_integral_radial(3, 2, 1.3),
                1 / (8 * math.pi * math.sqrt(1.3)), 1e-12)
    print(f"  the pole at d = 4: (4 - d) I(d, 2), Delta = 1 -> 1/(8 pi^2) = {1 / (8 * math.pi**2):.8f}")
    for dim in (3.9, 3.99, 3.999):
        val = (4 - dim) * float(course.loop_integral_dimreg(dim, 2, 1.0))
        print(f"    d = {dim}: {val:.8f}")
    check_close("residue at d = 3.999", (4 - 3.999) * float(course.loop_integral_dimreg(3.999, 2, 1.0)),
                1 / (8 * math.pi**2), 2e-5)
    eps, mu2, delta = 1e-5, 4.0, 1.0
    dimreg = mu2**eps * float(course.loop_integral_dimreg(4 - 2 * eps, 2, delta))
    subtracted = dimreg - (1 / eps - np.euler_gamma + math.log(4 * math.pi)) / (16 * math.pi**2)
    print(f"  d = 4 - 2 eps, eps = 1e-5, mu^2 = 4, Delta = 1: mu^(2 eps) I - (1/eps - gamma + ln 4 pi)/(16 pi^2)"
          f" = {subtracted:.6f}; ln(mu^2/Delta)/(16 pi^2) = {math.log(mu2 / delta) / (16 * math.pi**2):.6f}")
    check_close("MS-bar finite part of the d-dimensional bubble", subtracted, math.log(mu2 / delta) / (16 * math.pi**2), 1e-5)

    print("one-loop bubble at p = 0, m = 1: hard cutoff vs MS-bar at mu = Lambda")
    for lam in (10.0, 100.0, 1000.0):
        cut = float(course.bubble_cutoff(lam, 1.0))
        rad = course.loop_integral_radial(4, 2, 1.0, cutoff=lam)
        ms = course.bubble_msbar(0.0, 1.0, lam**2)
        print(f"  Lambda = {lam:6.0f}: cutoff {cut:.8f} (radial {rad:.8f}), MS-bar {ms:.8f}, difference {cut - ms:+.8f}")
        check_close(f"cutoff bubble closed form vs radial quadrature, Lambda = {lam:g}", cut, rad, 1e-12)
    print(f"  difference -> -1/(16 pi^2) = {-1 / (16 * math.pi**2):+.8f}: a constant, absorbed by the counterterm")
    check_close("cutoff - MS-bar at Lambda = 1000 = (-1 + ln(1 + m^2/L^2) + m^2/(L^2 + m^2))/(16 pi^2)",
                float(course.bubble_cutoff(1000.0, 1.0)) - course.bubble_msbar(0.0, 1.0, 1e6),
                (-1 + math.log1p(1e-6) + 1 / (1e6 + 1)) / (16 * math.pi**2), 1e-12)
    fp = course.feynman_parameter_integral(2.0, 5.0)
    print(f"  Feynman parameters: int_0^1 dx [2x + 5(1 - x)]^-2 = {fp:.12f} = 1/(2*5)")
    check_close("Feynman parameter identity", fp, 0.1, 1e-13)
    b1 = 16 * math.pi**2 * course.bubble_msbar(1.0, 1.0, 1.0)
    beta = math.sqrt(5)
    b1_cf = -(-2 + beta * math.log((beta + 1) / (beta - 1)))
    print(f"  MS-bar bubble at p^2 = m^2 = mu^2: 16 pi^2 B = {b1:.8f};"
          f" closed form 2 - sqrt(5) ln((sqrt(5) + 1)/(sqrt(5) - 1)) = {b1_cf:.8f}")
    check_close("MS-bar bubble at p^2 = m^2", b1, b1_cf, 1e-12)

    print("where a cutoff fails: the photon-mass integral P = int [(2/d) k^2/(k^2+m^2)^2 - 1/(k^2+m^2)], m = 1")
    small = [abs(course.vacuum_polarization_zero(dim, 1.0)) for dim in (0.8, 1.2, 1.5)]
    parts = [course.loop_integral_radial(dim, 1, 1.0) for dim in (0.8, 1.2, 1.5)]
    print("  d = 0.8, 1.2, 1.5 (convergent, no regulator): P = 0 to 1e-12 (each term is "
          + ", ".join(f"{t:.2f}" for t in parts) + ")")
    check("P vanishes for d = 0.8, 1.2, 1.5", max(small) < 1e-12)
    for lam in (10.0, 100.0):
        pc = course.vacuum_polarization_zero(4, 1.0, cutoff=lam)
        cf = -lam**4 / (32 * math.pi**2 * (lam**2 + 1))
        print(f"  d = 4, cutoff Lambda = {lam:4.0f}: P = {pc:.8f}; -Lambda^4/(32 pi^2 (Lambda^2 + m^2)) = {cf:.8f}")
        check_close(f"cutoff P at Lambda = {lam:g}", pc, cf, 1e-9 * abs(cf))
    for dim in (3.7, 3.99):
        i1 = float(course.loop_integral_dimreg(dim, 1, 1.0))
        i2 = float(course.loop_integral_dimreg(dim, 2, 1.0))
        p_dr = (2 - dim) / dim * i1 - (2 / dim) * i2   # k^2/(k^2+m^2)^2 = 1/(k^2+m^2) - m^2/(k^2+m^2)^2
        term = abs((2 - dim) / dim * i1)
        check(f"dim reg, d = {dim}: P = ((2-d)/d) I(d,1) - (2/d) m^2 I(d,2) = 0 (terms ~{term:.3g})",
              abs(p_dr) < 1e-12 * max(1.0, abs(i1)))

    exercise_answers()
    d6 = [course.superficial_degree(6, ext, v, field_power=3) for ext, v in ((2, 2), (2, 4), (3, 3), (4, 2))]
    print(f"  Ex 1: phi^3 in d = 6: D(E, V) for (2,2), (2,4), (3,3), (4,2) = " + ", ".join(f"{x:g}" for x in d6) + " = 6 - 2E")
    check("Ex 1 phi^3 in d = 6: D = 6 - 2E", d6 == [2, 2, 0, -2]
          and d6 == [_ch04_degree_from_topology(6, e, v, 3) for e, v in ((2, 2), (2, 4), (3, 3), (4, 2))])
    b10 = float(course.bubble_cutoff(10.0, 1.0))
    print(f"  Ex 2: cutoff bubble at Lambda = 10 m: {b10:.8f} = (ln 101 - 100/101)/(16 pi^2)")
    check_close("Ex 2", b10, (math.log(101) - 100 / 101) / (16 * math.pi**2), 1e-15)
    b4 = 16 * math.pi**2 * course.bubble_msbar(4.0, 1.0, 1.0)
    beta4 = math.sqrt(2)
    print(f"  Ex 3: 16 pi^2 B(p^2 = 4 m^2, mu = m) = {b4:.8f}")
    check_close("Ex 3", b4, 2 - beta4 * math.log((beta4 + 1) / (beta4 - 1)), 1e-12)
    pc = course.vacuum_polarization_zero(4, 1.0, cutoff=100.0) + 100.0**2 / (32 * math.pi**2)
    print(f"  Ex 4: P + Lambda^2/(32 pi^2) at Lambda = 100: {pc:.8f}; m^2/(32 pi^2) = {1 / (32 * math.pi**2):.8f}")
    check_close("Ex 4 subleading term", pc, 1 / (32 * math.pi**2), 1e-6)

def chapter_5():
    def close(label, got, want, tol):
        # like check_close, but printed to 7 significant digits so the output is platform-independent
        check(f"{label}: got {got:.7g}, expected {want:.7g} (tol {tol:.2g})", abs(got - want) <= tol)

    b1 = 3 / (16 * math.pi**2)      # closed-form one-loop coefficient

    def _j_closed(p2, m):
        # ∫₀¹ dx ln(1 + x(1−x)p²/m²) in closed form (Euclidean p² > 0)
        r = math.sqrt(1 + 4 * m**2 / p2)
        return -2 + r * math.log((r + 1) / (r - 1))

    print("  Euclidean bubble, MS-bar finite part (m = 1, mu = 1):")
    for p2 in (100.0, 1e6):
        got = course.phi4_bubble_msbar(p2, 1.0, 1.0)
        want = -_j_closed(p2, 1.0) / (16 * math.pi**2)
        print(f"    p^2 = {p2:9.0f}: 16 pi^2 Bbar = {16 * math.pi**2 * got:.8f}")
        close(f"Feynman-parameter quadrature vs closed form at p^2 = {p2:g}", got, want, 1e-12)

    lam = 0.5
    print(f"  running of the MOM coupling, lambda = {lam}, m = 1, mu = 1:")
    print(f"    3/(16 pi^2) = {b1:.8f}")
    for q in (0.1, 1.0, 10.0, 1000.0):
        b = course.phi4_mom_beta(lam, q, 1.0) / lam**2
        print(f"    q = {q:7.1f}: q dGamma4/dq / lambda^2 = {b:.8f}")
    g1 = course.phi4_symmetric_vertex(1000.0, lam)
    g2 = course.phi4_symmetric_vertex(2000.0, lam)
    slope = (g2 - g1) / math.log(2.0) / lam**2
    print(f"    Gamma4(q=1000) = {g1:.8f}, Gamma4(q=2000) = {g2:.8f}")
    print(f"    [Gamma4(2000) - Gamma4(1000)] / (lambda^2 ln 2) = {slope:.8f}")
    close("two-scale difference of Gamma4 vs 3/(16 pi^2)", slope, b1, 1e-6)
    for q in (1.0, 1000.0):
        r = math.sqrt(1 + 4 / q**2)
        exact = b1 * (1 - 2 * math.log((r + 1) / (r - 1)) / (q**2 * r))   # m = 1
        close(f"q dGamma4/dq / lambda^2 at q = {q:g} vs closed form", course.phi4_mom_beta(lam, q) / lam**2,
                    exact, 1e-12)
    # decoupling: for q << m the integrand x(1−x)q²/m² integrates to q²/(6m²)
    close("q dGamma4/dq at q = 0.1 vs (3/16pi^2) q^2/(6 m^2) (decoupling)",
                course.phi4_mom_beta(lam, 0.1) / lam**2, b1 * 0.01 / 6, 2e-7)
    # derivative vs finite difference of the vertex (second method)
    h = 1e-4
    fd = (course.phi4_symmetric_vertex(10 * math.exp(h), lam)
          - course.phi4_symmetric_vertex(10 * math.exp(-h), lam)) / (2 * h)
    close("q dGamma4/dq at q = 10: integral vs finite difference", course.phi4_mom_beta(lam, 10.0), fd, 1e-8)

    print("  scheme independence: lambda_MOM given at q_ref = 10, predict Gamma4 at Q = 1000 (m = 1):")
    diffs = []
    for lm in (0.5, 0.25):
        pred_mom = course.phi4_mom_prediction(lm, 10.0, 1000.0, 1.0)
        ls = course.phi4_msbar_from_mom(lm, 10.0, 1.0, 10.0)
        pred_ms = course.phi4_symmetric_vertex(1000.0, ls, 1.0, 10.0)
        diffs.append(pred_ms - pred_mom)
        print(f"    lambda_MOM = {lm}: lambda_MSbar(10) = {ls:.8f}, MOM {pred_mom:.8f}, MS-bar {pred_ms:.8f}, "
              f"difference {pred_ms - pred_mom:.3e}")
    ratio = diffs[0] / diffs[1]
    print(f"    difference ratio when lambda halves: {ratio:.4f}")
    back = course.phi4_symmetric_vertex(10.0, course.phi4_msbar_from_mom(0.5, 10.0, 1.0, 10.0), 1.0, 10.0)
    print(f"    Gamma4(q_ref) from lambda_MSbar(10) = {back:.8f} (input 0.5; residual is O(lambda^3))")
    a = 1.5 * course.phi4_bubble_msbar(100.0, 1.0, 10.0)
    close("Gamma4(q_ref) - 0.5 vs -2a^2 lam^3 - a^3 lam^4, a = (3/2)Bbar(q_ref^2)",
                back - 0.5, -2 * a**2 * 0.5**3 - a**3 * 0.5**4, 1e-14)
    close("scheme difference scales as lambda^3: ratio vs 8", ratio, 8.0, 0.05)

    exercise_answers()
    v = 16 * math.pi**2 * course.phi4_bubble_msbar(4.0, 1.0, 1.0)
    print(f"  ex 2: 16 pi^2 Bbar(p^2 = 4 m^2) = {v:.5f}")
    close("ex 2: -2 + sqrt(2) ln((sqrt2+1)/(sqrt2-1))", -v,
                -2 + math.sqrt(2) * math.log((math.sqrt(2) + 1) / (math.sqrt(2) - 1)), 1e-10)
    b4 = float(course.phi4_beta_one_loop(1.0, n_components=4))
    print(f"  ex 3: O(4) one-loop coefficient (N+8)/(3 16 pi^2) = {b4:.6f}")
    close("ex 3: N = 4 coefficient vs 1/(4 pi^2)", b4, 1 / (4 * math.pi**2), 1e-15)
    close("ex 3: N = 1 reduces to 3/(16 pi^2)", float(course.phi4_beta_one_loop(1.0)), b1, 1e-15)

def chapter_6():
    def close(label, got, want, tol):
        # like check_close, but printed to 7 significant digits so the output is platform-independent
        check(f"{label}: got {got:.7g}, expected {want:.7g} (tol {tol:.2g})", abs(got - want) <= tol)

    from scipy import integrate

    b1 = 3 / (16 * math.pi**2)
    tl = course.phi4_landau_pole(1.0)
    tl_quad = integrate.quad(lambda lam: 1 / (b1 * lam**2), 1.0, np.inf)[0]   # t = ∫ dλ/β(λ)
    print(f"  Landau pole for lambda0 = 1: ln(mu_L/mu0) = {tl:.6f}, mu_L/mu0 = {math.exp(tl):.4e}")
    close("ln(mu_L/mu0) vs ∫_1^∞ dλ/β(λ) by quadrature", tl, tl_quad, 1e-8)
    close("ln(mu_L/mu0) vs 16 pi^2/3", tl, 16 * math.pi**2 / 3, 1e-12)

    ts = np.array([10.0, 30.0, 50.0, 52.0])
    num = course.phi4_flow_numeric(ts, 1.0)
    closed = course.phi4_running_coupling(ts, 1.0)
    print("  one-loop flow from lambda0 = 1: RK (DOP853) vs closed form")
    for t, a, c in zip(ts, num, closed):
        print(f"    t = {t:4.0f}: lambda = {a:.7g} (closed form {c:.7g})")
    check("RK flow matches the closed form to 1e-8 relative at all four times",
          bool(np.all(np.abs(num / closed - 1) < 1e-8)))

    # Callan–Symanzik: the fixed-order vertex at fixed q is μ-independent up to O(λ³)
    lam_mu, big_t = 0.5, 20.0            # λ(μ₀) and ln(q/μ₀)
    def gamma_of_t(t):
        lam_t = float(course.phi4_running_coupling(t, lam_mu))
        return float(course.phi4_fixed_order_vertex(math.exp(big_t - t), lam_t))
    h = 1e-4
    resid = (gamma_of_t(5 + h) - gamma_of_t(5 - h)) / (2 * h)
    lam5 = float(course.phi4_running_coupling(5.0, lam_mu))
    print(f"  Callan-Symanzik at mu = e^5 mu0, q = e^20 mu0: beta = {b1 * lam5**2:.6e}, "
          f"d Gamma4/d ln mu = {resid:.6e}")
    close("d Gamma4/d ln mu vs the O(lambda^3) remainder 2 b^2 lambda^3 ln(q/mu)",
                resid, 2 * b1**2 * lam5**3 * (big_t - 5), 1e-9)

    lead = float(course.phi4_fixed_order_vertex(math.exp(40.0), 1.0))
    improved = float(course.phi4_running_coupling(40.0, 1.0))
    print(f"  q/mu = e^40, lambda(mu) = 1: fixed order Gamma4 = {lead:.6f}, RG-improved lambda(q) = {improved:.6f}")
    close("RG-improved closed form vs the RK flow to t = 40", improved,
                float(course.phi4_flow_numeric([40.0], 1.0)[0]), 1e-9)

    lam2 = 9 * 16 * math.pi**2 / 17
    from scipy import optimize
    zero = optimize.brentq(lambda x: float(course.phi4_beta_two_loop(x)), 10.0, 200.0, xtol=1e-12)
    at_pole = float(course.phi4_flow_numeric([tl], 1.0, beta=course.phi4_beta_two_loop)[0])
    print(f"  two-loop beta: nontrivial zero at lambda = {zero:.4f}; two-loop lambda(t = {tl:.2f}) = {at_pole:.4f}")
    close("two-loop zero vs 9 (16 pi^2)/17", zero, lam2, 1e-8)
    l50 = float(course.phi4_running_coupling(50.0, 1.0))
    frac = 1 - float(course.phi4_beta_two_loop(l50)) / float(course.phi4_beta_one_loop(l50))
    print(f"  at t = 50 (lambda = {l50:.2f}): |two-loop term| / one-loop term = {frac:.4f}")
    close("two-loop/one-loop ratio vs lambda/(9 (16 pi^2)/17)", frac, l50 / lam2, 1e-12)
    t_back = integrate.quad(lambda x: 1 / float(course.phi4_beta_two_loop(x)), 1.0, at_pole, epsrel=1e-12)[0]
    close("two-loop lambda(t_L): ∫_1^lambda dλ/β2 by quadrature returns t_L", t_back, tl, 1e-7)

    eps = 1.0
    fp = course.phi4_wilson_fisher_point(eps)
    _, ev = course.rg_stability_matrix(lambda g: course.phi4_beta_epsilon(g, eps), fp)
    print(f"  Wilson-Fisher point, eps = 1: u*/(16 pi^2) = {fp[1] / (16 * math.pi**2):.6f}, "
          f"stability eigenvalues {ev[0]:.6f}, {ev[1]:.6f}")
    check("beta_r and beta_u vanish at (r*, u*) (|beta| < 1e-10)",
          bool(np.all(np.abs(course.phi4_beta_epsilon(fp, eps)) < 1e-10)))
    close("relevant eigenvalue vs -(2 - eps/3)", ev[0], -(2 - eps / 3), 1e-7)
    close("irrelevant eigenvalue vs +eps", ev[1], eps, 1e-7)

    print("  coupling mass dimensions [g] = d - n(d-2)/2 - k:")
    table = [(2, 0, 4, 2), (4, 0, 4, 0), (6, 0, 4, -2), (4, 2, 4, -2), (4, 0, 3, 1), (6, 0, 3, 0), (3, 0, 6, 0)]
    for n, k, d, want in table:
        g = float(course.operator_coupling_dimension(n, k, d))
        print(f"    d = {d}, n = {n}, k = {k}: [g] = {g:g} ({course.operator_relevance(n, k, d)})")
        close(f"[g] for n = {n}, k = {k}, d = {d} vs power counting", g, want, 0)

    exercise_answers()
    t01 = course.phi4_landau_pole(0.1)
    print(f"  ex 1: lambda0 = 0.1: ln(mu_L/mu0) = {t01:.3f}, log10(mu_L/mu0) = {t01 / math.log(10):.1f}")
    close("ex 1: 10 x the lambda0 = 1 value", t01, 10 * tl, 1e-9)
    for n in (3, 4, 6):
        dc = 2 * n / (n - 2)
        close(f"ex 2: phi^{n} is marginal at d_c = 2n/(n-2) = {dc:g}",
                    float(course.operator_coupling_dimension(n, 0, dc)), 0.0, 1e-12)
    beta_eps = lambda x: -1.0 * x + b1 * x**2
    lam_ir = float(course.phi4_flow_numeric([-5.0], 1.0, beta=beta_eps)[0])
    x5 = b1 + (1 - b1) * math.exp(-5.0)
    print(f"  ex 3: eps = 1, lambda0 = 1, t = -5: lambda = {lam_ir:.6f} (fixed point {1 / b1:.6f})")
    close("ex 3: RK vs 1/(b + (1/lambda0 - b) e^{eps t})", lam_ir, 1 / x5, 1e-7)

def chapter_7():
    def close(label, got, want, tol):
        # like check_close, but printed to 7 significant digits so the output is platform-independent
        check(f"{label}: got {got:.7g}, expected {want:.7g} (tol {tol:.2g})", abs(got - want) <= tol)

    tc = course.onsager_tc()
    tmf = 4.0
    print(f"  square lattice: mean-field T_c = zJ = {tmf:g}, Onsager T_c = 2/ln(1+sqrt2) = {tc:.7f}, "
          f"ratio {tmf / tc:.4f}")
    close("Onsager T_c is self-dual: sinh(2/T_c) = 1", math.sinh(2 / tc), 1.0, 1e-14)
    check("Curie-Weiss m > 0 just below zJ and m = 0 just above",
          course.curie_weiss_magnetization(3.999) > 0 and course.curie_weiss_magnetization(4.001) == 0.0)

    t = np.logspace(-6, -4, 5)
    m = course.curie_weiss_magnetization(tmf * (1 - t))
    beta_mf = course.log_log_slope(t, m)
    dt = np.logspace(-3, -1, 5)
    hh = 1e-9
    chi = course.curie_weiss_magnetization(tmf + dt, h=hh) / hh
    gamma_mf = -course.log_log_slope(dt, chi)
    print(f"  mean field: beta from m(t), t = 1e-6..1e-4: {beta_mf:.5f}; m/sqrt(3t) at t = 1e-6: {m[0] / math.sqrt(3e-6):.5f}")
    print(f"  mean field: gamma from chi(T - T_c), 1e-3..1e-1: {gamma_mf:.5f}; chi(T = 4.1) = {chi[-1]:.5f}")
    close("mean-field beta vs 1/2", beta_mf, 0.5, 1e-4)
    close("Landau amplitude m/sqrt(3t) vs 1", m[0] / math.sqrt(3e-6), 1.0, 1e-5)
    close("mean-field gamma vs 1", gamma_mf, 1.0, 1e-5)
    close("chi(T = 4.1) vs Curie-Weiss 1/(T - zJ)", chi[-1], 10.0, 1e-5)

    t8 = np.logspace(-8, -6, 5)
    beta_2d = course.log_log_slope(t8, course.onsager_magnetization(tc * (1 - t8)))
    print(f"  2D Ising: beta from Yang's M(t), t = 1e-8..1e-6: {beta_2d:.5f}")
    close("2D Ising beta vs 1/8", beta_2d, 0.125, 1e-5)

    K = 1.0
    kp, A = course.decimate_chain(K)
    z8 = course.ising_ring_partition(8, K)
    z8b = course.ising_ring_partition_brute(8, K)
    z4p = course.ising_ring_partition(4, float(kp))
    print(f"  1D decimation at K = 1: K' = {float(kp):.8f}, Z_8(K) = {z8:.6f}, A^4 Z_4(K') = {float(A)**4 * z4p:.6f}")
    close("Z_8(K): transfer matrix vs 256-state sum (relative)", z8 / z8b, 1.0, 1e-13)
    close("Z_8(K) = A^4 Z_4(K') exactly (relative)", float(A) ** 4 * z4p / z8, 1.0, 1e-13)
    close("tanh K' vs tanh^2 K", math.tanh(float(kp)), math.tanh(K) ** 2, 1e-15)
    xi_ratio = float(course.ising_chain_xi_closed_form(kp) / course.ising_chain_xi_closed_form(K))
    close("xi(K')/xi(K) vs 1/2", xi_ratio, 0.5, 1e-13)
    flow = [K]
    for _ in range(5):
        flow.append(float(course.decimate_chain(flow[-1])[0]))
    print("  1D flow K -> K': " + " -> ".join(f"{k:.4f}" for k in flow))
    check("1D flow decreases monotonically toward K = 0 (no finite-T fixed point)",
          all(b < a for a, b in zip(flow, flow[1:])))

    k1, nu1 = course.rg_fixed_point_1d(lambda k: course.migdal_kadanoff_2d(k, True), (0.1, 1.0))
    k2, nu2 = course.rg_fixed_point_1d(lambda k: course.migdal_kadanoff_2d(k, False), (0.1, 2.0))
    kc = 1 / tc
    print(f"  Migdal-Kadanoff b = 2: K* = {k1:.6f} (T_c = {1 / k1:.4f}), nu = {nu1:.4f}; "
          f"decimate-first K* = {k2:.6f} (T_c = {1 / k2:.4f})")
    print(f"  exact: K_c = {kc:.6f} (T_c = {tc:.4f}), nu = 1")
    close("MK K* by fixed-point iteration of the inverse map agrees", k1,
                _ch07_iterate_inverse(lambda k: 0.25 * math.acosh(math.exp(2 * k)), 0.5), 1e-12)
    close("the two MK variants are Kramers-Wannier dual: tanh K2* = exp(-2 K1*)",
                math.tanh(k2), math.exp(-2 * k1), 1e-12)
    close("Onsager K_c is self-dual: tanh K_c = exp(-2 K_c)", math.tanh(kc), math.exp(-2 * kc), 1e-14)

    eps = 1.0
    nu_1, _ = course.epsilon_expansion_exponents(eps, 1, order=1)
    nu_2, eta = course.epsilon_expansion_exponents(eps, 1, order=2)
    print(f"  epsilon = 1, N = 1: nu = {nu_1:.6f} (O(eps)), {nu_2:.6f} (O(eps^2)); eta = {eta:.6f}")
    print("  3D Ising (Pelissetto-Vicari 2002): nu = 0.6301, eta = 0.0364")
    close("nu to O(eps) vs 1/2 + eps/12", nu_1, 0.5 + eps / 12, 1e-15)
    close("nu to O(eps^2) vs 1/2 + eps/12 + 7 eps^2/162", nu_2, 0.5 + eps / 12 + 7 * eps**2 / 162, 1e-15)
    close("eta vs eps^2/54", eta, eps**2 / 54, 1e-15)
    # independent routes through Chapter 6's flow: η = 2γ_φ(u*), ν = 1/y_t
    u_star = course.phi4_wilson_fisher_point(eps)[1]
    close("eta = 2 gamma_phi(u*) at the one-loop fixed point", 2 * float(course.phi4_anomalous_dimension(u_star)),
                eta, 1e-15)
    e_small = 1e-3
    _, ev = course.rg_stability_matrix(lambda g: course.phi4_beta_epsilon(g, e_small),
                                       course.phi4_wilson_fisher_point(e_small))
    slope = (1 / -ev[0] - 0.5) / e_small
    close("d nu/d eps at eps -> 0 from the stability matrix vs 1/12", slope, 1 / 12, 1e-4)

    exercise_answers()
    k, n = 2.0, 0
    xi0 = float(course.ising_chain_xi_closed_form(k))
    while course.ising_chain_xi_closed_form(k) >= 1:
        k, n = float(course.decimate_chain(k)[0]), n + 1
    print(f"  ex 1: K = 2: xi = {xi0:.3f}; decimations until xi < 1: {n}")
    check("ex 1: count vs ceil(log2 xi)", n == math.ceil(math.log2(xi0)))
    print(f"  ex 2: simple cubic, mean-field T_c = 6 vs 4.5115: ratio {6 / 4.5115:.3f}")
    check("ex 2: Curie-Weiss with z = 6 orders below T = 6 only",
          course.curie_weiss_magnetization(5.99, z=6) > 0 and course.curie_weiss_magnetization(6.01, z=6) == 0.0)
    nu_xy, eta_xy = course.epsilon_expansion_exponents(1.0, 2, order=2)
    print(f"  ex 3: N = 2, eps = 1: nu = {nu_xy:.4f}, eta = {eta_xy:.4f}")
    close("ex 3: nu(N=2) vs 1/2 + 1/10 + 11/200", nu_xy, 0.5 + 0.1 + 11 / 200, 1e-15)
    close("ex 3: eta(N=2) vs 1/50", eta_xy, 0.02, 1e-15)
    for name, (a, b, g, nu, d) in {"mean field (d = 4)": (0, 0.5, 1, 0.5, 4),
                                   "2D Ising": (0, 0.125, 1.75, 1, 2)}.items():
        check(f"ex 4: {name}: alpha + 2 beta + gamma = 2 and 2 - alpha = d nu",
              abs(a + 2 * b + g - 2) < 1e-15 and abs(2 - a - d * nu) < 1e-15)


def _ch07_iterate_inverse(inverse_map, k0, steps=200):
    # The fixed point is repulsive under K -> K'; iterating the inverse map converges to it.
    k = k0
    for _ in range(steps):
        k = inverse_map(k)
    return k

def chapter_8():
    def close(label, got, want, tol):
        # like check_close, but printed to 7 significant digits so the output is platform-independent
        check(f"{label}: got {got:.7g}, expected {want:.7g} (tol {tol:.2g})", abs(got - want) <= tol)

    from scipy import integrate

    # 1. The MS-bar V1 and a cutoff differ by a quadratic polynomial in m²: the third m²-derivatives agree.
    h = 2e-3
    msbar3 = float((course.cw_one_loop(1 + 3 * h / 2) - 3 * course.cw_one_loop(1 + h / 2)
                    + 3 * course.cw_one_loop(1 - h / 2) - course.cw_one_loop(1 - 3 * h / 2)) / h**3)
    # d³/d(m²)³ of (1/16π²)∫ k³ ln(k² + m²) dk = (1/16π²)∫ 2k³/(k² + m²)³ dk; it converges, so Λ → ∞
    cut3 = integrate.quad(lambda k: 2 * k**3 / (k**2 + 1) ** 3, 0, np.inf, epsabs=1e-14)[0] / (16 * math.pi**2)
    print(f"  d^3 V1/d(m^2)^3 at m^2 = 1: MS-bar formula {msbar3:.8f}, cutoff integral {cut3:.8f}, "
          f"1/(32 pi^2) = {1 / (32 * math.pi**2):.8f}")
    close("MS-bar V1 vs cutoff V1: third derivative in m^2 (finite differences vs quadrature)",
                msbar3, cut3, 1e-8)
    im = float(np.imag(course.cw_one_loop(-1.0)))
    print(f"  m^2(phi) = -1: Im V1 = {im:.8f}")
    close("Im V1 vs m^4/(64 pi)", im, 1 / (64 * math.pi), 1e-15)

    # 2. Radiative symmetry breaking in massless scalar QED (Coleman-Weinberg).
    e = math.sqrt(4 * math.pi * course.ALPHA)
    lam = 3 * e**4 / (8 * math.pi**2)          # chosen so that m_V = mu at the minimum
    v, ms2, mv2 = course.scalar_qed_masses(e, lam, 1.0)
    ratio = ms2 / mv2
    print(f"  scalar QED, e = sqrt(4 pi alpha) = {e:.6f}, lambda = 3e^4/(8 pi^2) = {lam:.4e}, mu = 1:")
    print(f"    v = {v:.6f}, m_V^2 = {mv2:.6f}, m_S^2 = {ms2:.6e}")
    print(f"    m_S^2/m_V^2 = {ratio:.6e}, 3e^2/(8 pi^2) = 3 alpha/(2 pi) = {3 * course.ALPHA / (2 * math.pi):.6e}, "
          f"m_S/m_V = {math.sqrt(ratio):.5f}")
    close("v vs (mu/e) exp(1/6 - 4 pi^2 lambda/(9 e^4)) = 1/e", v, 1 / e, 1e-9)
    close("m_S^2/m_V^2 vs 3e^2/(8 pi^2) (relative)", ratio / (3 * e**2 / (8 * math.pi**2)), 1.0, 1e-5)
    v2, ms2b, mv2b = course.scalar_qed_masses(e, 0.3 * lam, 1.0)
    close("the ratio does not depend on lambda (lambda -> 0.3 lambda moves v, not the ratio)",
                ms2b / mv2b, ratio, 1e-5 * ratio)

    # 3. Goldstone theorem from the symmetric effective potential: Hessian at the minimum.
    V2 = lambda x: float(course.scalar_qed_potential(np.linalg.norm(x), e, lam))
    _, ev = course.potential_hessian(V2, np.array([v, 0.0]))
    print(f"  Hessian of V_eff(phi1, phi2) at (v, 0): eigenvalues {abs(ev[0]) / ms2:.0f} m_S^2 (to 1e-5) "
          f"and {ev[1] / ms2:.5f} m_S^2")
    check("one flat (Goldstone) direction: |lambda_min| < 1e-5 m_S^2", abs(ev[0]) < 1e-5 * ms2)
    close("radial eigenvalue vs m_S^2 (relative)", ev[1] / ms2, 1.0, 1e-5)

    # 4. Convexity: the exact zero-dimensional Γ vs the loop expansion.
    print("  zero dimensions, s(phi) = -phi^2/2 + phi^4/4: Gamma/N at phi_c = 0 and 0.5 (classical s: 0, -0.109375)")
    for n in (1, 10, 100):
        g0, c0 = course.double_well_effective_action_0d(0.0, n)
        g5, _ = course.double_well_effective_action_0d(0.5, n)
        print(f"    N = {n:3d}: Gamma(0)/N = {g0:.6f}, Gamma(0.5)/N = {g5:.6f}, Gamma''(0)/N = {c0:.6f}")
    laplace = lambda n: -0.25 - (math.log(2) + 0.5 * math.log(math.pi / n)) / n
    g100 = course.double_well_effective_action_0d(0.0, 100)[0]
    print(f"    Laplace (two saddles) at N = 100: {laplace(100):.6f}")
    close("Gamma(0)/N at N = 100 vs two-saddle Laplace estimate", g100, laplace(100), 3e-4)
    grid = np.linspace(-0.9, 0.9, 19)
    curv = np.array([course.double_well_effective_action_0d(p, 10)[1] for p in grid])
    print(f"    N = 10: min Gamma''/N over phi_c in [-0.9, 0.9] = {curv.min():.6f} (s'' at 0 = -1)")
    check("exact Gamma is convex: Gamma'' > 0 on the whole grid", bool(np.all(curv > 0)))
    hh = 1e-3
    gm, g0_, gp = (course.double_well_effective_action_0d(0.3 + k * hh, 10)[0] for k in (-1, 0, 1))
    close("Gamma''/N at phi_c = 0.3: second difference vs 1/(N W''(J))", (gp - 2 * g0_ + gm) / hh**2,
                course.double_well_effective_action_0d(0.3, 10)[1], 1e-4)
    one = complex(course.double_well_one_loop_action_0d(0.0, 10))
    print(f"    one-loop Gamma/N at phi = 0, N = 10: {one.real:.6f} + {one.imag:.6f}i")
    close("one-loop Im Gamma/N at phi = 0 vs pi/(2N)", one.imag, math.pi / 20, 1e-15)

    exercise_answers()
    _, ms2_1, mv2_1 = course.scalar_qed_masses(1.0, 3 / (8 * math.pi**2), 1.0)
    print(f"  ex 2: e = 1: m_S^2/m_V^2 = {ms2_1 / mv2_1:.6f}")
    close("ex 2: vs 3/(8 pi^2)", ms2_1 / mv2_1, 3 / (8 * math.pi**2), 1e-6)
    g1000 = course.double_well_effective_action_0d(0.0, 1000)[0]
    print(f"  ex 3: N = 1000: Gamma(0)/N = {g1000:.6f}, Laplace {laplace(1000):.6f}")
    close("ex 3: numeric vs Laplace at N = 1000", g1000, laplace(1000), 3e-6)
    V4 = lambda x: float(course.scalar_qed_potential(np.linalg.norm(x), e, lam))
    _, ev4 = course.potential_hessian(V4, np.array([v, 0.0, 0.0, 0.0]))
    zeros = int(np.sum(np.abs(ev4) < 1e-5 * ms2))
    print(f"  ex 4: O(4)-symmetric potential at (v, 0, 0, 0): {zeros} zero eigenvalues")
    check("ex 4: N - 1 = 3 Goldstone directions", zeros == 3)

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

def chapter_10():
    def r8(x):  # 8 significant digits: printed values independent of platform rounding
        return float(f"{float(x):.8g}")
    from scipy import optimize

    mz, mb, mc, mtau = course.M_Z_GEV, course.M_BOTTOM_GEV, course.M_CHARM_GEV, course.M_TAU_GEV
    a_mz = course.ALPHA_S_MZ

    # --- β₀: closed form, from the Casimirs of Chapter 9, and its zero
    ca = course.quadratic_casimir(course.adjoint_generators(
        course.structure_constants(course.gell_mann_matrices() / 2)))
    tf = course.dynkin_index(course.gell_mann_matrices() / 2)
    print("beta0 = (11 C_A - 4 T_F n_f)/3 with C_A, T_F from the SU(3) matrices:")
    print("  " + ", ".join(f"n_f={nf}: {(11 * ca - 4 * tf * nf) / 3:.4f}" for nf in (3, 4, 5, 6)))
    check("qcd_beta0 = (11 C_A - 4 T_F n_f)/3 from the matrices, n_f = 0..6",
          all(abs(course.qcd_beta0(nf) - (11 * ca - 4 * tf * nf) / 3) < 1e-12 for nf in range(7)))
    nf_star = optimize.brentq(lambda x: float(course.qcd_beta0(x)), 0, 30)
    print(f"  beta0 = 0 at n_f = {nf_star:.6f}")
    check_close("asymptotic freedom lost at n_f = 33/2", r8(nf_star), 16.5, 1e-9)

    # --- running α_s(Q): one loop (ODE) against the closed form, piece by piece
    def one_loop_closed(q):
        inv = 1 / a_mz
        for lo, hi, nf in ((mb, mz, 5), (mc, mb, 4), (0, mc, 3)):
            top = min(hi, mz)
            bottom = max(lo, q)
            if bottom < top:
                inv -= (11 - 2 * nf / 3) / (2 * math.pi) * math.log(top / bottom)
        return 1 / inv

    def two_loop_implicit(q):
        # exact solution of the two-loop equation, segment by segment, by root finding
        a = a_mz / (4 * math.pi)
        for start, stop, nf in ((mz, max(q, mb), 5), (mb, max(q, mc), 4), (mc, q, 3)):
            if stop >= start:
                continue
            b0, b1 = 11 - 2 * nf / 3, 102 - 38 * nf / 3

            def g(x):
                return 1 / (b0 * x) + b1 / b0**2 * math.log(x / (b0 + b1 * x))
            target = g(a) + math.log(stop**2 / start**2)
            a = optimize.brentq(lambda x: g(x) - target, a, 1.0, xtol=1e-16, rtol=1e-15)
        return 4 * math.pi * a

    scales = [("M_Z", mz), ("m_b", mb), ("m_tau", mtau), ("m_c", mc), ("1 GeV", 1.0)]
    runs = {loops: [course.alpha_s_run(q, loops=loops) for _, q in scales] for loops in (1, 2, 3, 4)}
    print(f"alpha_s(Q) from alpha_s(M_Z) = {a_mz}, MS-bar, thresholds m_c = {mc}, m_b = {mb} GeV:")
    print("  Q         Q/GeV     1-loop   2-loop   3-loop   4-loop")
    for i, (name, q) in enumerate(scales):
        print(f"  {name:8s}  {q:8.4f}  " + "   ".join(f"{runs[l][i]:.4f}" for l in (1, 2, 3, 4)))
    check("1-loop ODE = closed form 1/α + (β₀/2π) ln(Q/Q') at every scale (1e-10)",
          all(abs(runs[1][i] - one_loop_closed(q)) < 1e-10 for i, (_, q) in enumerate(scales)))
    check("2-loop ODE = exact implicit 2-loop solution at every scale (1e-9)",
          all(abs(runs[2][i] - two_loop_implicit(q)) < 1e-9 for i, (_, q) in enumerate(scales)))
    a1, a4 = runs[1][2], runs[4][2]
    print(f"  at m_tau: 2-loop adds {runs[2][2] - a1:+.4f}, loops 3+4 add {a4 - runs[2][2]:+.4f}")
    check("4-loop α_s(m_τ) inside the range of τ-decay determinations, 0.31-0.33", 0.31 <= a4 <= 0.33)
    check("1-loop α_s(m_τ) is more than 10 % below the 4-loop value", a1 < 0.9 * a4)
    check("the 1-vs-4-loop gap grows toward low Q (perturbation theory degrades)",
          (runs[4][4] - runs[1][4]) > 2 * (runs[4][2] - runs[1][2]) > 0)

    # --- Λ_QCD and dimensional transmutation
    lam1 = course.lambda_qcd_one_loop(a_mz, mz, 5)
    lam2 = course.lambda_qcd_two_loop(a_mz, mz, 5)
    print(f"Lambda^(5): one loop {1e3 * lam1:.1f} MeV, two loop {1e3 * lam2:.1f} MeV")
    invariance = [course.lambda_qcd_one_loop(course.alpha_s_run(q), q, 5) for q in (10.0, 30.0, 91.1876, 150.0)]
    check("one-loop Λ⁽⁵⁾ is the same from α_s(Q) at Q = 10, 30, 91, 150 GeV (RG invariant)",
          max(invariance) - min(invariance) < 1e-12)
    check_close("one-loop Λ⁽⁵⁾ = M_Z exp(-6π/(23·0.118)) (GeV)", r8(lam1),
                r8(mz * math.exp(-2 * math.pi / ((23 / 3) * a_mz))), 1e-9)
    inv2 = [course.lambda_qcd_two_loop(course.alpha_s_run(q, loops=2), q, 5) for q in (10.0, 30.0, 150.0)]
    check("two-loop Λ⁽⁵⁾ is RG invariant under two-loop running (1e-9 GeV)",
          max(abs(x - lam2) for x in inv2) < 1e-9)
    lam3 = course.lambda_qcd_one_loop(runs[1][3], mc, 3)
    print(f"one-loop Lambda^(3) = {1e3 * lam3:.1f} MeV: the one-loop Landau pole of 3-flavour QCD")
    check_close("α_s(Q) = 4π/(β₀ ln(Q²/Λ²)) reproduces α_s(m_c) from Λ⁽³⁾",
                r8(4 * math.pi / (9 * math.log(mc**2 / lam3**2))), r8(runs[1][3]), 1e-9)

    # --- QED runs the other way
    dq = 1e-4
    slope_qed = (course.qed_inverse_alpha_leptonic(mz * math.exp(dq))
                 - course.qed_inverse_alpha_leptonic(mz * math.exp(-dq))) / (2 * dq)
    slope_qcd = (1 / course.alpha_s_one_loop(mz * math.exp(dq), a_mz, mz, 5)
                 - 1 / course.alpha_s_one_loop(mz * math.exp(-dq), a_mz, mz, 5)) / (2 * dq)
    inv_mz = float(course.qed_inverse_alpha_leptonic(mz))
    print(f"d(1/alpha)/d ln Q at M_Z: QED (3 leptons) {slope_qed:+.6f}, QCD (5 flavours) {slope_qcd:+.6f}")
    print(f"1/alpha(M_Z), leptons only, one-loop leading log = {inv_mz:.3f}  (1/alpha(0) = {1 / course.ALPHA:.6f})")
    check_close("QED slope = -(2/3π)·3 = -2/π", r8(slope_qed), r8(-2 / math.pi), 1e-6)
    check_close("QCD slope = +β₀/2π = 23/(6π)", r8(slope_qcd), r8(23 / (6 * math.pi)), 1e-6)
    want = 1 / course.ALPHA - 2 / (3 * math.pi) * sum(
        math.log(mz / (m / 1e3)) for m in (0.51099895069, 105.6583755, 1776.82))
    check_close("1/α(M_Z) leptonic, against PDG lepton masses", r8(inv_mz), r8(want), 1e-3)

    exercise_answers()
    # Ex 1: SU(N) with n_f fundamental flavours loses asymptotic freedom at n_f = 11N/2.
    for n in (2, 4):
        root = optimize.brentq(lambda x: float(course.qcd_beta0(x, n_c=n)), 0, 60)
        check_close(f"Ex1 SU({n}): β₀ = 0 at n_f = 11N/2", r8(root), 11 * n / 2, 1e-9)
    # Ex 2: Banks–Zaks: β₁ = 0 at n_f = 153/19; the IR fixed point at n_f = 16.
    b0, b1, _, _ = course.qcd_beta_coefficients(16)
    nf_b1 = optimize.brentq(lambda x: course.qcd_beta_coefficients(x)[1], 0, 16)
    a_star = 4 * math.pi * (-b0 / b1)
    print(f"  Ex2 beta1 = 0 at n_f = {nf_b1:.4f}; n_f = 16: alpha* = -4 pi beta0/beta1 = {a_star:.5f}")
    check_close("Ex2 β₁ = 0 at n_f = 153/19", r8(nf_b1), r8(153 / 19), 1e-6)
    check_close("Ex2 α* at n_f = 16 = 4π(1/3)/(302/3)", r8(a_star), r8(4 * math.pi / 302), 1e-9)
    # Ex 3: where one-loop 3-flavour α_s reaches 1: Q = Λ⁽³⁾ e^{2π/β₀}.
    q1 = optimize.brentq(lambda q: course.alpha_s_one_loop(q, runs[1][3], mc, 3) - 1.0, lam3 * 1.01, mc)
    print(f"  Ex3 one-loop alpha_s = 1 at Q = {q1:.4f} GeV")
    check_close("Ex3 Q(α_s = 1) = Λ⁽³⁾ exp(2π/9)", r8(q1), r8(lam3 * math.exp(2 * math.pi / 9)), 1e-7)
    # Ex 4: one-loop QED Landau pole with the three charged leptons:
    # ln μ = [3π/(2α) + ln(m_e m_μ m_τ)]/3.
    l10 = optimize.brentq(lambda t: float(course.qed_inverse_alpha_leptonic(10.0**t)), 1, 300, xtol=1e-12)
    want4 = (3 * math.pi / (2 * course.ALPHA)
             + math.log(course.M_E_GEV * course.M_MU_GEV * course.M_TAU_GEV)) / 3 / math.log(10)
    print(f"  Ex4 one-loop QED Landau pole (3 leptons): mu = 10^{l10:.2f} GeV")
    check_close("Ex4 log10(μ/GeV) = [3π/2α + ln(m_e m_μ m_τ)]/(3 ln 10)", r8(l10), r8(want4), 1e-5)

def chapter_11():
    def r8(x):  # 8 significant digits: printed values independent of platform rounding
        return float(f"{float(x):.8g}")
    from fractions import Fraction
    from scipy import integrate, optimize

    # --- π⁰ → γγ: the colour count in the anomaly
    g3 = course.pi0_two_photon_width(3)
    g1 = course.pi0_two_photon_width(1)
    alpha, m, f = course.ALPHA, course.M_PI0_MEV, course.F_PI_MEV
    closed = alpha**2 * m**3 / (64 * math.pi**3 * f**2) * 1e6
    meas = course.PI0_WIDTH_MEASURED_EV
    print(f"pi0 -> gamma gamma, m_pi = {m} MeV, f_pi = {f} MeV, 1/alpha = {1 / alpha:.6f}:")
    print(f"  N_c = 3: Gamma = {g3:.4f} eV    N_c = 1: Gamma = {g1:.4f} eV    measured (PrimEx-II): {meas:.2f} +- 0.12 eV")
    check_close("Γ(N_c = 3) = α² m³/(64π³ f²) (eV)", r8(g3), r8(closed), 1e-9)
    check_close("Γ(N_c = 1)/Γ(N_c = 3) = 1/9", r8(g1 / g3), r8(1 / 9), 1e-12)
    check("N_c = 3 agrees with experiment within its 0.12 eV error", abs(g3 - meas) < 0.12)
    check("N_c = 1 is excluded by a factor of 9", abs(g1 - meas) > 50 * 0.12)

    # --- Anomaly cancellation in one Standard-Model generation
    sums = course.sm_anomaly_sums()
    print("one SM generation (left-handed Weyl fields, Q = T3 + Y), exact sums:")
    print("  " + ", ".join(f"{k}: {v}" for k, v in sums.items()))
    hand_y3 = (6 * Fraction(1, 6) ** 3 + 3 * Fraction(-2, 3) ** 3 + 3 * Fraction(1, 3) ** 3
               + 2 * Fraction(-1, 2) ** 3 + Fraction(1) ** 3)
    check("Σ Y³ = 6(1/6)³ + 3(-2/3)³ + 3(1/3)³ + 2(-1/2)³ + 1³ = 0 by hand and by the function",
          hand_y3 == 0 and sums["U1^3"] == 0)
    check("every gauge and mixed gauge-gravity anomaly vanishes",
          all(sums[k] == 0 for k in ("U1^3", "grav^2 U1", "SU3^2 U1", "SU2^2 U1", "SU3^3")))
    check("Witten SU(2) anomaly: 4 doublets per generation (even)", sums["SU2 Witten"] == 4)
    quarks = course.sm_anomaly_sums(course.SM_GENERATION[:3])
    leptons = course.sm_anomaly_sums(course.SM_GENERATION[3:])
    print(f"  Sum Y^3: quarks {quarks['U1^3']}, leptons {leptons['U1^3']}")
    check("quarks and leptons cancel each other: ΣY³ = -3/4 and +3/4",
          quarks["U1^3"] == Fraction(-3, 4) and leptons["U1^3"] == Fraction(3, 4))
    for nc in (1, 2, 4, 5):
        s = course.sm_anomaly_sums(n_c=nc)
        check(f"N_c = {nc}: ΣY³ = (3 - N_c)/4 = {s['U1^3']}, SU(2)²U(1) = (N_c - 3)/6 = {s['SU2^2 U1']}",
              s["U1^3"] == Fraction(3 - nc, 4) and s["SU2^2 U1"] == Fraction(nc - 3, 6))

    # --- The double-well instanton
    lam, omega = course.double_well_parameters(4.0)
    def xdot(t, h=1e-5):
        return (course.double_well_instanton(t + h, lam) - course.double_well_instanton(t - h, lam)) / (2 * h)
    s0_quad, _ = integrate.quad(lambda t: xdot(t) ** 2, -10, 10, limit=200)
    tau = np.linspace(-3, 3, 13)
    x = course.double_well_instanton(tau, lam)
    xdd = (course.double_well_instanton(tau + 1e-4, lam) - 2 * x
           + course.double_well_instanton(tau - 1e-4, lam)) / 1e-8
    eom = np.max(np.abs(xdd - 4 * lam * x * (x**2 - 1)))
    print(f"double well V = lam (x^2 - 1)^2, hbar = m = 1; instanton x(tau) = tanh(omega tau / 2):")
    print(f"  S0 = 4: lam = {lam:.4f}, omega = {omega:.4f}, int xdot^2 dtau = {s0_quad:.8f}")
    check_close("instanton action ∫ẋ² dτ = (4√2/3)√λ", r8(s0_quad), 4 * math.sqrt(2) / 3 * math.sqrt(lam), 1e-6)
    check("x(τ) solves the Euclidean equation ẍ = +V'(x) (to 1e-5)", eom < 1e-5)
    print("  S0    omega    E1-E0 (exact)   dilute gas      ratio   (ratio-1) S0   with 1-71/(72 S0)")
    rows = []
    for s0 in (4.0, 6.0, 8.0, 10.0, 12.0):
        lam, omega = course.double_well_parameters(s0)
        ex = course.double_well_splitting_exact(lam)
        di = course.double_well_splitting_instanton(lam)
        dc = course.double_well_splitting_instanton(lam, correction=True)
        rows.append((s0, ex, di, dc))
        print(f"  {s0:4.0f}  {omega:6.3f}   {ex:.6e}    {di:.6e}   {ex / di:.4f}   {(ex / di - 1) * s0:+.4f}"
              f"        {ex / dc:.4f}")
    lam12 = course.double_well_parameters(12.0)[0]
    check("exact splitting converged in the grid: n = 1600 vs 2400, wider box (rel. 1e-6)",
          abs(course.double_well_splitting_exact(lam12) /
              course.double_well_splitting_exact(lam12, n=2400, half_width=3.6) - 1) < 1e-6)
    check("dilute-gas ratio rises monotonically toward 1 as S0 grows",
          all(r2[1] / r2[2] > r1[1] / r1[2] for r1, r2 in zip(rows, rows[1:])))
    check_close("(ratio - 1)·S0 at S0 = 12 approaches -71/72", r8((rows[-1][1] / rows[-1][2] - 1) * 12), r8(-71 / 72), 0.07)
    check("with the two-loop factor, within 1 % for S0 >= 10", all(abs(r[1] / r[3] - 1) < 0.01 for r in rows[3:]))

    # --- Winding numbers and the lattice topological charge
    phases = np.linspace(0, 2 * math.pi, 50, endpoint=False)
    wn = [course.winding_number(k * phases) for k in (-2, 0, 1, 3)]
    print(f"winding numbers of e^(i k phi), k = -2, 0, 1, 3: {wn}")
    check("winding number of e^{ikφ} = k", wn == [-2, 0, 1, 3])
    rng = np.random.default_rng(11)
    charges = []
    for q in (-2, 0, 1, 3):
        th = course.u1_charge_q_field(8, q)
        g = rng.uniform(-math.pi, math.pi, (8, 8))           # random gauge transformation
        th[0] += g - np.roll(g, -1, axis=0)
        th[1] += g - np.roll(g, -1, axis=1)
        th += rng.normal(0.0, 0.2, th.shape)                  # and a small random deformation
        charges.append(course.u1_topological_charge(th))
    rough = course.u1_topological_charge(rng.uniform(-math.pi, math.pi, (2, 8, 8)))
    print(f"8x8 U(1) lattice, flux-q field gauge-transformed and deformed: Q = {[int(round(c)) for c in charges]}")
    print(f"  a random (rough) field: Q = {int(round(rough))}")
    check("Q = q exactly, despite gauge transformation and deformation",
          all(abs(c - q) < 1e-10 for c, q in zip(charges, (-2, 0, 1, 3))))
    check("even a random field has integer Q (the torus forces it)", abs(rough - round(rough)) < 1e-10)

    exercise_answers()
    # Ex 1: Γ ∝ 1/f_π²: with f_π = 130.2/√2 MeV.
    gf = course.pi0_two_photon_width(3, f_pi=130.2 / math.sqrt(2))
    print(f"  Ex1 f_pi = 130.2/sqrt 2 = {130.2 / math.sqrt(2):.3f} MeV: Gamma = {gf:.4f} eV")
    check_close("Ex1 Γ scales as 1/f_π²", r8(gf), r8(g3 * (92.1 / (130.2 / math.sqrt(2))) ** 2), 1e-9)
    # Ex 2: with a right-handed neutrino (Y = 0, singlet) nothing changes.
    nu = course.sm_anomaly_sums(course.SM_GENERATION + (("nu^c", 1, 1, Fraction(0)),))
    check("Ex2 adding ν^c (Y = 0) keeps every anomaly zero",
          all(nu[k] == 0 for k in ("U1^3", "grav^2 U1", "SU3^2 U1", "SU2^2 U1", "SU3^3")))
    bl = ((name, c, w, y) for (name, c, w, _), y in zip(
        course.SM_GENERATION, (Fraction(1, 3), Fraction(-1, 3), Fraction(-1, 3), Fraction(-1), Fraction(1))))
    bl = tuple(bl)
    without = course.sm_anomaly_sums(bl)["U1^3"]
    with_nu = course.sm_anomaly_sums(bl + (("nu^c", 1, 1, Fraction(1)),))
    check("Ex2 gauged B-L: Σ(B-L)³ = -1 without ν^c, 0 (and Σ(B-L) = 0) with it",
          without == -1 and with_nu["U1^3"] == 0 and with_nu["grav^2 U1"] == 0)
    # Ex 3: S0 for which the splitting is 1e-6 of ω (leading exponential estimate).
    s_star = optimize.brentq(
        lambda s: math.log(2 * math.sqrt(6 * s / math.pi)) - s - math.log(1e-6), 1, 40)
    lam_s = course.double_well_parameters(s_star)[0]
    ratio = course.double_well_splitting_instanton(lam_s) / course.double_well_parameters(s_star)[1]
    print(f"  Ex3 splitting = 1e-6 omega at S0 = {s_star:.4f}")
    check_close("Ex3 consistency: the module's dilute-gas ΔE/ω at that S0", r8(ratio), 1e-6, 1e-13)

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
    # independent: I1/I0 at β = 2 as a ratio of θ integrals, raised to the area 4
    num = integrate.quad(lambda t: math.cos(t) * math.exp(2.0 * math.cos(t)), -math.pi, math.pi, epsabs=0, epsrel=1e-13)[0]
    den = integrate.quad(lambda t: math.exp(2.0 * math.cos(t)), -math.pi, math.pi, epsabs=0, epsrel=1e-13)[0]
    check_close("Ex3 ⟨W(2x2)⟩ vs (θ-integral I1/I0)^4", r8(w22), r8((num / den) ** 4), 1e-12)
    # Ex 4: doublers in d dimensions: 2^d; Wilson masses multiplicities sum to 2^d.
    check("Ex4 Wilson multiplicities sum to 2^d for d = 1..4",
          all(sum(course.wilson_doubler_masses(d).values()) == 2**d for d in (1, 2, 3, 4)))


TITLES = [
    'Path Integrals for Fields',
    'Euclidean Field Theory and Statistical Mechanics',
    'Perturbation Theory from the Generating Functional',
    'Loops, Divergences and Regularization',
    'Renormalization of φ⁴ Theory',
    'The Renormalization Group',
    'Critical Phenomena and Universality',
    'The Effective Potential and Symmetry Breaking',
    'Gauge Theories, Ghosts and BRST',
    'Asymptotic Freedom and Running in QCD',
    'Anomalies, Instantons and Topology',
    'Lattice Field Theory',
]


def main() -> int:
    for n, title in enumerate(TITLES, start=1):
        print(f"\n=== Chapter {n} — {title}")
        globals()[f"chapter_{n}"]()
    print("\n=============================================")
    print(f" theory scorecard: {PASSED} / {TOTAL} checks passed")
    print("=============================================")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    sys.exit(main())
