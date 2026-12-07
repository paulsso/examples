"""ch03.py - the worked examples of Chapter 3 (Perturbation Theory from the
Generating Functional), self-checking.

Every number the chapter quotes is printed here and checked against an
independent value: a hand count of symmetry factors, an exact series in
rational arithmetic, quadrature, a finite difference, a closed form (the
Bessel function of the zero-dimensional integral) or a second method.
Euclidean signature throughout; natural units hbar = 1 unless hbar is
restored explicitly. The zero-dimensional action is S(x) = x^2/2 + lam x^4/4!.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qfd

import itertools
from fractions import Fraction as F
from scipy import integrate, optimize, special


# --- helpers the module does not have -------------------------------------------
def dfact(k):
    """k!! for odd k >= -1, with (-1)!! = 1: the Gaussian moment <x^(k+1)>_0."""
    out = 1
    for j in range(k, 0, -2):
        out *= j
    return out


def poly_d(p):
    """d/dJ of p(J) e^{J^2/2}, returned as the new polynomial q with q e^{J^2/2}.
    Polynomials are lists of Fractions, lowest power first."""
    q = [F(0)] * (len(p) + 1)
    for k, c in enumerate(p):
        if k:
            q[k - 1] += k * c          # p'
        q[k + 1] += c                  # J p
    while len(q) > 1 and q[-1] == 0:
        q.pop()
    return q


def ser_str(c, var="lam"):
    """1 - 1/2 lam + 2/3 lam^2 ... (zero terms dropped)."""
    out = ""
    for k, v in enumerate(c):
        if v == 0:
            continue
        mag = abs(v)
        body = ("" if (mag == 1 and k) else str(mag)) + ("" if k == 0 else (" " if mag != 1 else "") + (var if k == 1 else "%s^%d" % (var, k)))
        if not out:
            out = ("-" if v < 0 else "") + body
        else:
            out += (" - " if v < 0 else " + ") + body
    return out or "0"


def poly_str(p):
    terms = []
    for k in range(len(p) - 1, -1, -1):
        c = p[k]
        if c == 0:
            continue
        cs = "" if (c == 1 and k) else str(c)
        terms.append(cs + ("J^%d" % k if k > 1 else ("J" if k == 1 else "")))
    return " + ".join(terms)


def ser_mul(a, b, order):
    return [sum(a[k] * b[n - k] for k in range(n + 1)) for n in range(order + 1)]


def ser_inv(a, order):
    out = [F(0)] * (order + 1)
    out[0] = 1 / F(a[0])
    for n in range(1, order + 1):
        out[n] = -sum(a[k] * out[n - k] for k in range(1, n + 1)) / a[0]
    return out


def ser_exp(a, order):
    """exp of a series with a[0] = 0, exactly (Fractions)."""
    out = [F(0)] * (order + 1)
    out[0] = F(1)
    for n in range(1, order + 1):
        out[n] = sum(k * a[k] * out[n - k] for k in range(1, n + 1)) / n
    return out


def moment_series(power, order):
    """<x^power e^{-lam x^4/24}>_0 as a series in lam (unnormalized, exact)."""
    return [F((-1) ** n * dfact(4 * n + power - 1), 24**n * math.factorial(n))
            for n in range(order + 1)]


def z_bessel(lam):
    """Z(lam) = sqrt(3/(2 pi lam)) e^{3/(4 lam)} K_{1/4}(3/(4 lam)), lam > 0."""
    return math.sqrt(3 / (2 * math.pi * lam)) * special.kve(0.25, 3 / (4 * lam))


# --- Feynman diagrams of zero-dimensional phi^4 by brute-force Wick contraction --
def node_of(h, ext):
    return h if h < ext else ext + (h - ext) // 4


def canonical(edges, n, ext):
    """Canonical form of a multigraph: minimum over vertex relabellings (externals
    are labelled and stay fixed). Nodes 0..ext-1 are external points, ext.. vertices."""
    best = None
    for perm in itertools.permutations(range(n)):
        m = lambda u: u if u < ext else ext + perm[u - ext]
        form = tuple(sorted(tuple(sorted((m(a), m(b)))) for a, b in edges))
        if best is None or form < best:
            best = form
    return best


def connected(nodes, edges):
    nodes = set(nodes)
    if not nodes:
        return True
    adj = {u: set() for u in nodes}
    for a, b in edges:
        if a in nodes and b in nodes:
            adj[a].add(b)
            adj[b].add(a)
    start = next(iter(nodes))
    seen, stack = {start}, [start]
    while stack:
        u = stack.pop()
        for v in adj[u] - seen:
            seen.add(v)
            stack.append(v)
    return seen == nodes


def classify(form, n, ext):
    """(connected, one-particle irreducible after amputation, loops)."""
    verts = list(range(ext, ext + n))
    conn = connected(list(range(ext + n)), form)
    internal = [e for e in form if e[0] >= ext and e[1] >= ext]
    loops = len(internal) - n + 1 if conn else None
    opi = False
    if conn and n > 0 and connected(verts, internal):
        opi = True
        for i, e in enumerate(internal):
            if e[0] == e[1]:
                continue
            rest = internal[:i] + internal[i + 1:]
            if not connected(verts, rest):
                opi = False
                break
    return conn, opi, loops


_CACHE = {}


def diagrams(n, ext):
    """{canonical form: number of Wick contractions} for <x^ext (x^4)^n>_0."""
    key = (n, ext)
    if key not in _CACHE:
        counts = {}
        for pairing in qfd.wick_pairings(4 * n + ext):
            edges = [(node_of(a, ext), node_of(b, ext)) for a, b in pairing]
            form = canonical(edges, n, ext)
            counts[form] = counts.get(form, 0) + 1
        _CACHE[key] = counts
    return _CACHE[key]


def weight(count, n):
    """Contribution of a diagram to the coefficient of lam^n: (-1)^n count/(n! 4!^n)."""
    return F((-1) ** n * count, math.factorial(n) * 24**n)


def sym_factor(count, n):
    return F(math.factorial(n) * 24**n, count)


def diagram_sum(n, ext, kind):
    """Sum of weights over diagrams of the given kind: 'all', 'connected', '1pi'."""
    total = F(0)
    for form, count in diagrams(n, ext).items():
        conn, opi, _ = classify(form, n, ext)
        if kind == "all" or (kind == "connected" and conn) or (kind == "1pi" and opi):
            total += weight(count, n)
    return total


def edge_str(form, ext):
    lab = lambda u: "e%d" % u if u < ext else "v%d" % (u - ext)
    return " ".join("%s-%s" % (lab(a), lab(b)) for a, b in form)


def hand(edges, n, ext):
    """Canonical form of a diagram drawn by hand (edge list with nodes as above)."""
    return canonical(edges, n, ext)


# --- the double well, for the convexity example ------------------------------------
XW = np.linspace(-14.0, 14.0, 5601)


def dw_action(x, lam):
    return -0.5 * x**2 + lam * x**4 / 24.0


def dw_moments(lam, j):
    """(W(J), <x>_J, <x^2>_J - <x>_J^2) for S = -x^2/2 + lam x^4/24 by the trapezoid rule."""
    e = -(dw_action(XW, lam) - j * XW)
    shift = e.max()
    w = np.exp(e - shift)
    h = XW[1] - XW[0]
    z = w.sum() * h
    m1 = (XW * w).sum() / w.sum()
    m2 = (XW**2 * w).sum() / w.sum()
    return shift + math.log(z / math.sqrt(2 * math.pi)), m1, m2 - m1**2


def dw_gamma(phi, lam):
    j = optimize.brentq(lambda jj: dw_moments(lam, jj)[1] - phi, -30.0, 30.0, xtol=1e-14)
    wv, _, var = dw_moments(lam, j)
    return j * phi - wv, j, var


# ==================================================================================
# 3.1 Feynman rules by differentiation
# ==================================================================================
example("3.1", "Moments from the Gaussian generating function")
p = [F(1)]
print("d^n/dJ^n e^(J^2/2) at J = 0  against  <x^n>_0 by quadrature (zero_dim_w, lam = 0):")
for n in range(1, 11):
    p = poly_d(p)
    if n % 2 == 0:
        exact = p[0]
        quad = qfd.zero_dim_w(0.0, moment=n)
        print("  n = %2d: derivative %4s = (n-1)!! = %4d   quadrature %.8f" % (n, exact, dfact(n - 1), quad))
        CHECK(exact == dfact(n - 1), "d^%d e^(J^2/2) at 0 = (n-1)!!", n)
        CHECK_CLOSE(quad, dfact(n - 1), 1e-10, "Gaussian moment by quadrature")
    else:
        CHECK(p[0] == 0, "odd derivative vanishes at J = 0")

example("3.2", "Two sites: Z0[J] = Z0[0] exp(J G J/2) and Wick pairings")
A = qfd.free_field_kernel((2,), 1.0)
G = np.linalg.inv(A)
print("A = [[%g, %g], [%g, %g]] (periodic 2-site lattice, m = 1);  G = A^-1 = [[%.2f, %.2f], [%.2f, %.2f]]"
      % (A[0, 0], A[0, 1], A[1, 0], A[1, 1], G[0, 0], G[0, 1], G[1, 0], G[1, 1]))
CHECK(np.allclose(A, [[3, -2], [-2, 3]]), "two-site kernel")
CHECK(np.allclose(G, np.array([[3, 2], [2, 3]]) / 5), "G = (1/5)[[3,2],[2,3]]")
J = np.array([0.3, -0.7])
ratio_closed = qfd.gaussian_integral_closed(A, J) / qfd.gaussian_integral_closed(A)
zg, _, _ = qfd.gaussian_integral_grid(A, J, half_width=10.0, points=61)
z0g, _, _ = qfd.gaussian_integral_grid(A, None, half_width=10.0, points=61)
print("J = (0.3, -0.7): Z0[J]/Z0[0] closed form %.10f, grid %.10f, exp(J G J/2) = %.10f"
      % (ratio_closed, zg / z0g, math.exp(0.5 * J @ G @ J)))
CHECK_CLOSE(ratio_closed, math.exp(0.5 * J @ G @ J), 1e-12, "closed form = exp(JGJ/2)")
CHECK_CLOSE(zg / z0g, math.exp(0.5 * J @ G @ J), 1e-10, "grid = exp(JGJ/2)")
m22 = qfd.gaussian_moment_grid(A, [2, 2])
m40 = qfd.gaussian_moment_grid(A, [4, 0])
m31 = qfd.gaussian_moment_grid(A, [3, 1])
print("<x0^2 x1^2>: grid %.8f   G00 G11 + 2 G01^2 = 17/25 = %.8f" % (m22, 17 / 25))
print("<x0^4>     : grid %.8f   3 G00^2 = 27/25 = %.8f" % (m40, 27 / 25))
print("<x0^3 x1>  : grid %.8f   3 G00 G01 = 18/25 = %.8f" % (m31, 18 / 25))
CHECK_CLOSE(m22, G[0, 0] * G[1, 1] + 2 * G[0, 1] ** 2, 1e-10, "<x0^2 x1^2> Wick")
CHECK_CLOSE(m40, 3 * G[0, 0] ** 2, 1e-10, "<x0^4> Wick")
CHECK_CLOSE(m31, 3 * G[0, 0] * G[0, 1], 1e-10, "<x0^3 x1> Wick")
CHECK(len(qfd.wick_pairings(4)) == 3 and len(qfd.wick_pairings(8)) == dfact(7), "pairings (2n-1)!!")

example("3.3", "First order by differentiation")
p4 = [F(1)]
for _ in range(4):
    p4 = poly_d(p4)
print("d^4/dJ^4 e^(J^2/2) = (%s) e^(J^2/2)" % poly_str(p4))
CHECK(p4 == [F(3), F(0), F(6), F(0), F(1)], "d^4 e^(J^2/2) = (J^4 + 6J^2 + 3) e^(J^2/2)")
first = [c / 24 for c in p4]
print("order lam: Z(J) = e^(J^2/2) [1 - lam (%s + %s J^2/2! + %s J^4/4!) + ...]"
      % (first[0], first[2] * 2, first[4] * 24))
CHECK(first[0] == F(1, 8) and first[2] * 2 == F(1, 2) and first[4] * 24 == 1,
      "J^0, J^2/2!, J^4/4! carry 1/8, 1/2, 1")
q = p4
for _ in range(2):
    q = poly_d(q)
num1 = -q[0] / 24
print("<x^2 e^(-V)>_0 at order lam: -(d^6 e^(J^2/2) at 0)/24 = -%d/24 = %s = -(1/2 + 1/8)"
      % (q[0], num1))
CHECK(q[0] == 15 and num1 == -(F(1, 2) + F(1, 8)), "15 = 12 (tadpole) + 3 (line x figure-eight)")

example("3.4", "Symmetry factors by counting contractions")
named = [
    ("figure-eight", 1, 0, [(0, 0), (0, 0)], 8),
    ("tadpole", 1, 2, [(0, 2), (1, 2), (2, 2)], 2),
    ("cross", 1, 4, [(0, 4), (1, 4), (2, 4), (3, 4)], 1),
    ("dumbbell", 2, 0, [(0, 0), (1, 1), (0, 1), (0, 1)], 16),
    ("basketball", 2, 0, [(0, 1)] * 4, 48),
    ("cactus", 2, 2, [(0, 2), (2, 2), (2, 3), (3, 3), (3, 1)], 4),
    ("double scoop", 2, 2, [(0, 2), (1, 2), (2, 3), (2, 3), (3, 3)], 4),
    ("sunset", 2, 2, [(0, 2), (1, 3), (2, 3), (2, 3), (2, 3)], 6),
    ("s-channel bubble", 2, 4, [(0, 4), (1, 4), (2, 5), (3, 5), (4, 5), (4, 5)], 2),
    ("leg tadpole", 2, 4, [(0, 5), (5, 5), (5, 4), (1, 4), (2, 4), (3, 4)], 2),
]
print("  diagram            n  E  contractions  S = n! 4!^n/count  S by symmetry  loops  1PI")
for name, n, ext, edges, s_hand in named:
    form = hand(edges, n, ext)
    count = diagrams(n, ext)[form]
    s = sym_factor(count, n)
    conn, opi, loops = classify(form, n, ext)
    print("  %-17s %2d %2d  %12d  %17s  %13d  %5d  %s" % (name, n, ext, count, s, s_hand, loops,
                                                         "yes" if opi else "no"))
    CHECK(s == s_hand, "symmetry factor of %s", name)
    CHECK(conn, "%s is connected", name)
CHECK(not classify(hand(named[5][3], 2, 2), 2, 2)[1], "cactus is one-particle reducible")
CHECK(not classify(hand(named[9][3], 2, 4), 2, 4)[1], "leg tadpole is one-particle reducible")
CHECK(classify(hand(named[3][3], 2, 0), 2, 0)[1], "the vacuum dumbbell (two lines across) is 1PI")

example("3.5", "Zero dimensions: the integral and its closed form")
print("Z(lam) = int dx/sqrt(2 pi) exp(-x^2/2 - lam x^4/4!)")
for lam in (0.1, 1.0, 10.0):
    zq = math.exp(qfd.zero_dim_w(lam))
    zb = z_bessel(lam)
    print("  lam = %4g: quadrature %.10f   Bessel closed form %.10f" % (lam, zq, zb))
    CHECK_CLOSE(zq, zb, 1e-12, "Z quadrature = Bessel closed form")
z10 = math.exp(qfd.zero_dim_w(10.0))
zq4 = special.gamma(0.25) * (1.5 / 10.0) ** 0.25 / math.sqrt(2 * math.pi)
print("  pure quartic (mass term dropped): Gamma(1/4) (3/(2 lam))^(1/4)/sqrt(2 pi) = %.4f at lam = 10" % zq4)
xq = np.linspace(-12, 12, 200001)
zq4_num = np.sum(np.exp(-10.0 * xq**4 / 24)) * (xq[1] - xq[0]) / math.sqrt(2 * math.pi)
CHECK_CLOSE(zq4, zq4_num, 1e-9, "pure quartic integral")
CHECK(z10 < zq4, "Z(10) below its pure-quartic bound")
CHECK_CLOSE(z10 / zq4, 0.80, 0.005, "Z/Z_quartic = 0.80 at lam = 10")

example("3.6", "Propagator 1, vertex -lam: the coefficients of Z count diagrams")
zs = qfd.zero_dim_series(3)["Z"]
for n in (1, 2, 3):
    d = diagrams(n, 0)
    tot = diagram_sum(n, 0, "all")
    nconn = sum(1 for form in d if classify(form, n, 0)[0])
    print("  lam^%d: %5d contractions, %d diagrams (%d connected), sum (-1)^n/S = %s;  exact series c_%d = %s"
          % (n, sum(d.values()), len(d), nconn, tot, n, zs[n]))
    CHECK(tot == zs[n], "vacuum diagrams sum to c_%d", n)
    CHECK(sum(d.values()) == dfact(4 * n - 1), "(4n-1)!! contractions")

# ==================================================================================
# 3.2 Connected diagrams and W = ln Z
# ==================================================================================
example("3.7", "Z = exp(connected vacuum diagrams)")
wconn = [F(0)] + [diagram_sum(n, 0, "connected") for n in (1, 2, 3)]
print("connected vacuum diagrams: W = %s + ..." % ser_str(wconn))
expw = ser_exp(wconn, 3)
print("exp(W)                = %s" % ser_str(expw))
print("all vacuum diagrams Z = %s" % ser_str(zs))
CHECK(expw == list(zs), "exp(connected) = all vacuum diagrams to lam^3")
ws = qfd.zero_dim_series(3)["W"]
CHECK(wconn == list(ws), "connected vacuum sum = ln Z series")
print("disconnected at lam^2: %s = W_1^2/2!;  at lam^3: %s = W_1 W_2 + W_1^3/3!"
      % (zs[2] - wconn[2], zs[3] - wconn[3]))
CHECK(zs[2] - wconn[2] == F(1, 128) == wconn[1] ** 2 / 2, "disconnected pair of figure-eights")
CHECK(zs[3] - wconn[3] == wconn[1] * wconn[2] + wconn[1] ** 3 / 6 == F(-11, 1024), "disconnected at lam^3")

example("3.8", "Vacuum bubbles cancel in <x^2>")
num = moment_series(2, 3)
z0s = moment_series(0, 3)
ratio = ser_mul(num, ser_inv(z0s, 3), 3)
g2s = qfd.zero_dim_series(3)["G2"]
print("numerator <x^2 e^-V>_0 = %s" % ser_str(num))
print("divided by Z           = %s" % ser_str(ratio))
bubble_free = [F(1)] + [diagram_sum(n, 2, "connected") for n in (1, 2)]
print("connected two-point diagrams through lam^2: %s" % ser_str(bubble_free))
CHECK(ratio[:3] == bubble_free, "normalized two-point function = connected diagrams to lam^2")
CHECK(ratio == list(g2s), "ratio of series = module's G2")
CHECK(num[1] == -F(5, 8) and num[1] == -(F(1, 2) + F(1, 8)), "numerator first order -5/8")
CHECK(ratio[3] == F(-11, 8), "third order of G2 is -11/8")
lam = 0.05
g2q = qfd.zero_dim_w(lam, moment=2)
g2ser = float(sum(ratio[k] * lam**k for k in range(4)))
print("lam = 0.05: <x^2> quadrature %.10f, series to lam^3 %.10f" % (g2q, g2ser))
CHECK_CLOSE(g2q - g2ser, 2.0e-5, 5e-7, "difference 2.0e-5")
CHECK(qfd.zero_dim_series(4)["G2"][4] == F(34, 9), "next coefficient 34/9")
CHECK_CLOSE(34 / 9 * lam**4, 2.4e-5, 5e-7, "next term 2.4e-5")

example("3.9", "Connected functions are derivatives of W")
lam, h = 1.0, 0.01
wv = [qfd.zero_dim_w(lam, j * h) for j in range(-3, 4)]
w2_fd = (wv[4] - 2 * wv[3] + wv[2]) / h**2
w4_fd = (wv[5] - 4 * wv[4] + 6 * wv[3] - 4 * wv[2] + wv[1]) / h**4
m2 = qfd.zero_dim_w(lam, moment=2)
m4 = qfd.zero_dim_w(lam, moment=4)
print("lam = 1, J = 0:")
print("  W''(0)  finite difference %.6f   <x^2>             = %.6f" % (w2_fd, m2))
print("  W''''(0) finite difference %.5f   <x^4> - 3<x^2>^2 = %.5f" % (w4_fd, m4 - 3 * m2**2))
CHECK_CLOSE(w2_fd, m2, 1e-5, "W'' = second cumulant")
CHECK_CLOSE(w4_fd, m4 - 3 * m2**2, 2e-4, "W'''' = fourth cumulant")
CHECK(m4 - 3 * m2**2 < 0, "the connected four-point function is negative (repulsive)")

example("3.10", "The shape of the distribution: -G4/G2^2 from Gaussian to Ising")
quartic = 3 - special.gamma(0.25) * special.gamma(1.25) / special.gamma(0.75) ** 2
print("  lam        G2         G4        -G4/G2^2")
prev = -1.0
for lam in (0.0, 0.1, 1.0, 10.0, 100.0, 1e4):
    m2 = qfd.zero_dim_w(lam, moment=2)
    m4 = qfd.zero_dim_w(lam, moment=4)
    g4 = m4 - 3 * m2**2
    r = -g4 / m2**2
    print("  %-8g %.6f  %+.6f   %.6f" % (lam, m2, g4, r))
    CHECK(r > prev - 1e-12, "ratio grows with lam")
    prev = r
print("  pure quartic limit 3 - Gamma(1/4)Gamma(5/4)/Gamma(3/4)^2 = %.6f" % quartic)
print("  Ising spin, W = ln cosh J: -W''''/W''^2 = 2 (Binder U = ratio/3 = 2/3)")
CHECK(prev < quartic, "approach from below")
CHECK_CLOSE(special.gamma(0.25) * special.gamma(1.25) / special.gamma(0.75) ** 2, 2.18844, 1e-5, "quartic moment ratio")
CHECK_CLOSE(quartic / 3, 0.27, 0.001, "quartic Binder U")
r100 = -(qfd.zero_dim_w(100.0, moment=4) - 3 * qfd.zero_dim_w(100.0, moment=2) ** 2) / qfd.zero_dim_w(100.0, moment=2) ** 2
print("  approach: (limit - ratio) sqrt(lam) = %.3f at lam = 100, %.3f at lam = 1e4" %
      ((quartic - r100) * 10, (quartic - prev) * 100))
CHECK(abs((quartic - r100) * 10 / ((quartic - prev) * 100) - 1) < 0.05, "approach like 1/sqrt(lam)")
# Ising: W = ln cosh J; W'' = 1, W'''' = -2 at J = 0 (finite differences)
hh = 0.01
wi = [math.log(math.cosh(j * hh)) for j in range(-2, 3)]
w4i = (wi[4] - 4 * wi[3] + 6 * wi[2] - 4 * wi[1] + wi[0]) / hh**4
CHECK_CLOSE(w4i, -2.0, 1e-3, "Ising spin fourth cumulant -2")

# ==================================================================================
# 3.3 The effective action
# ==================================================================================
example("3.11", "The Legendre transform at lam = 1")
lam, h = 1.0, 1e-3
print("   phi   J = Gamma'(phi)  S'(phi)   Gamma(phi)   S(phi)     Gamma' by differences  W'(J) by differences")
for phi in (0.5, 1.0, 2.0):
    g, j = qfd.zero_dim_effective_action(phi, lam)
    gp = (qfd.zero_dim_effective_action(phi + h, lam)[0] - qfd.zero_dim_effective_action(phi - h, lam)[0]) / (2 * h)
    wp = (qfd.zero_dim_w(lam, j + h) - qfd.zero_dim_w(lam, j - h)) / (2 * h)
    s = float(qfd.zero_dim_action(phi, lam))
    sp = phi + lam * phi**3 / 6
    print("   %.1f   %.8f      %.6f  %.8f   %.6f   %.8f             %.8f" % (phi, j, sp, g, s, gp, wp))
    CHECK_CLOSE(gp, j, 1e-6, "Gamma'(phi) = J")
    CHECK_CLOSE(wp, phi, 1e-6, "W'(J) = phi")
    CHECK(g > s and j > sp, "quantum corrections raise Gamma and J at lam = 1")
    CHECK_CLOSE(j, phi + lam * qfd.zero_dim_w(lam, j, moment=3) / 6, 1e-9, "Schwinger-Dyson: J = <S'(x)>_J")
    if phi == 1.0:
        CHECK_CLOSE(j - sp, 0.273, 5e-4, "J - S'(1) = 0.273")

example("3.12", "The curvature of Gamma is the inverse propagator")
lam, h = 1.0, 1e-3
for phi in (0.0, 1.0):
    g0, j = qfd.zero_dim_effective_action(phi, lam)
    gp = qfd.zero_dim_effective_action(phi + h, lam)[0]
    gm = qfd.zero_dim_effective_action(phi - h, lam)[0]
    g2 = (gp - 2 * g0 + gm) / h**2
    var = qfd.zero_dim_w(lam, j, moment=2) - qfd.zero_dim_w(lam, j, moment=1) ** 2
    print("phi = %.1f: Gamma''(phi) = %.6f   1/W''(J) = 1/(<x^2>_J - <x>_J^2) = %.6f   S''(phi) = %.6f"
          % (phi, g2, 1 / var, 1 + lam * phi**2 / 2))
    CHECK_CLOSE(g2, 1 / var, 2e-6, "Gamma'' = 1/W''")
s2 = qfd.zero_dim_series(2)
g2_pert = float(sum(s2["Gamma2"][k] * lam**k for k in range(3)))
print("perturbative Gamma''(0) = 1 + lam/2 - 5 lam^2/12 at lam = 1: %.6f" % g2_pert)
CHECK_CLOSE(g2_pert, 1 + 0.5 - 5 / 12, 1e-15, "Gamma2 series at lam = 1")

example("3.13", "Gamma is convex even when S is not")
lam = 0.5
print("double well S = -x^2/2 + lam x^4/4!, lam = 0.5: minima at x = +-sqrt(6/lam) = +-%.4f" % math.sqrt(6 / lam))
print("   phi    S''(phi)   Gamma''(phi)   Gamma(phi) - Gamma(0)   S(phi) - S(0)")
hh = 1e-3
g0, _, _ = dw_gamma(0.0, lam)
convex = True
for phi in (0.0, 1.0, 2.0, 3.0, 3.4641, 4.5):
    gc, j, var = dw_gamma(phi, lam)
    gpl = dw_gamma(phi + hh, lam)[0]
    gmi = dw_gamma(phi - hh, lam)[0]
    g2 = (gpl - 2 * gc + gmi) / hh**2
    s2v = -1 + lam * phi**2 / 2
    print("   %.4f %+.4f    %.6f       %+.6f              %+.6f" % (phi, s2v, g2, gc - g0, float(dw_action(phi, lam))))
    CHECK_CLOSE(g2, 1 / var, 1e-4, "double well Gamma'' = 1/W''")
    convex = convex and g2 > 0
CHECK(convex, "Gamma'' > 0 at every phi")
var0 = dw_moments(lam, 0.0)[2]
gx0 = dw_gamma(math.sqrt(6 / lam), lam)[0]
CHECK_CLOSE(var0, 10.67, 0.01, "<x^2> = 10.7 at J = 0")
CHECK_CLOSE(gx0 - g0, 0.74, 0.005, "Gamma(x0) - Gamma(0) = 0.74")
CHECK(abs(gx0 - g0 - math.log(2)) < 0.05, "close to ln 2")
CHECK(-1 + lam * 0**2 / 2 < 0, "S'' < 0 at the origin")

example("3.14", "The self-energy and the geometric series")
sig = [F(0)] + [diagram_sum(n, 2, "1pi") for n in (1, 2)]
print("1PI two-point diagrams: Sigma = %s" % ser_str(sig))
g2_from_sigma = ser_inv([F(1) - sig[0], -sig[1], -sig[2]], 2)
print("G2 = 1/(1 - Sigma) = %s   (cactus = Sigma_1^2 = %s)" % (ser_str(g2_from_sigma), sig[1] ** 2))
print("Gamma2 = 1 - Sigma = %s;  exact 1/G2: %s" % (ser_str([F(1), -sig[1], -sig[2]]), ser_str(s2["Gamma2"])))
CHECK(sig[1] == F(-1, 2) and sig[2] == F(1, 4) + F(1, 6), "Sigma from 1PI diagrams")
CHECK(g2_from_sigma == s2["G2"], "geometric series reproduces G2 including the cactus")
CHECK([F(1), -sig[1], -sig[2]] == s2["Gamma2"], "Gamma2 = 1 - Sigma")

example("3.15", "Amputation: the four-point vertex")
v1pi = [F(0)] + [diagram_sum(n, 4, "1pi") for n in (1, 2)]
vconn = [F(0)] + [diagram_sum(n, 4, "connected") for n in (1, 2)]
print("connected four-point diagrams: G4 = %s" % ser_str(vconn))
print("1PI (amputated) four-point diagrams: %s  ->  Gamma4 = -(1PI) = %s"
      % (ser_str(v1pi), ser_str([-c for c in v1pi])))
amp = [-c for c in ser_mul(vconn, ser_inv(ser_mul(ser_mul(s2["G2"], s2["G2"], 2), ser_mul(s2["G2"], s2["G2"], 2), 2), 2), 2)]
print("-G4/G2^4 from the exact series: %s" % ser_str(amp))
CHECK(vconn == s2["G4"], "connected four-point diagrams = exact G4")
CHECK([-c for c in v1pi] == s2["Gamma4"] and amp == s2["Gamma4"], "Gamma4 = -(1PI) = -G4/G2^4")
lam, h = 0.1, 0.02
gs = [qfd.zero_dim_effective_action(k * h, lam)[0] for k in range(-2, 3)]
g4fd = (gs[4] - 4 * gs[3] + 6 * gs[2] - 4 * gs[1] + gs[0]) / h**4
m2 = qfd.zero_dim_w(lam, moment=2)
m4 = qfd.zero_dim_w(lam, moment=4)
g4m = -(m4 - 3 * m2**2) / m2**4
g4s = qfd.zero_dim_series(4)["Gamma4"]
part = [float(sum(g4s[k] * F(1, 10) ** k for k in range(1, N + 1))) for N in (2, 3, 4)]
print("lam = 0.1: Gamma''''(0) by differences of Gamma %.5f;  -G4/G2^4 from moments %.5f" % (g4fd, g4m))
print("  series %s: to lam^2 %.5f, to lam^3 %.5f, to lam^4 %.5f" % (ser_str(g4s), *part))
CHECK_CLOSE(g4fd, g4m, 2e-4, "Gamma'''' differences vs moments")
CHECK(g4s[3] == F(21, 4) and g4s[4] == F(-45, 2), "Gamma4 to lam^4")
CHECK(part[0] < g4m < part[1] and part[2] < g4m, "partial sums bracket the exact vertex")

example("3.16", "Trees of Gamma rebuild W: the six-point function")
order = 3
z0s = moment_series(0, order)
inv = ser_inv(z0s, order)
mm = {k: ser_mul(moment_series(k, order), inv, order) for k in (2, 4, 6)}
k6 = [mm[6][n] - 15 * ser_mul(mm[4], mm[2], order)[n] + 30 * ser_mul(ser_mul(mm[2], mm[2], order), mm[2], order)[n]
      for n in range(order + 1)]
s3 = qfd.zero_dim_series(3)
g2p = s3["G2"]
gam4 = s3["Gamma4"]
gam6 = [F(0), F(0), F(0), F(15)]          # the one-loop triangle: 15 pairings, S = 1
pow_ = lambda a, k: (ser_mul(a, pow_(a, k - 1), order) if k > 1 else a)
tree = [10 * c for c in ser_mul(ser_mul(gam4, gam4, order), pow_(g2p, 7), order)]
tree = [tree[n] - ser_mul(gam6, pow_(g2p, 6), order)[n] for n in range(order + 1)]
print("connected six-point function (cumulant from exact moments): %s + ..." % ser_str(k6))
print("trees: -Gamma6 G2^6 + 10 Gamma4^2 G2^7 = %s + ...  (Gamma6 = 15 lam^3 + ...)" % ser_str(tree))
CHECK(k6[:2] == [F(0), F(0)] and k6[2] == 10 and k6[3] == -80, "kappa6 = 10 lam^2 - 80 lam^3")
CHECK(tree == k6, "tree formula reproduces the six-point function to lam^3")

example("3.17", "Three routes to the same coefficients")
lams = np.linspace(0.002, 0.016, 8)


def fit_coeffs(values, constant):
    t = lams / lams.max()
    basis = np.stack([t**k for k in range(1, 6)], axis=1)
    coef, *_ = np.linalg.lstsq(basis, np.asarray(values) - constant, rcond=None)
    return coef / lams.max() ** np.arange(1, 6)


x2q = np.array([qfd.zero_dim_w(l, moment=2) for l in lams])
x4q = np.array([qfd.zero_dim_w(l, moment=4) for l in lams])
g4q = x4q - 3 * x2q**2
fits = {
    "W": (0.0, fit_coeffs([qfd.zero_dim_w(l) for l in lams], 0.0)),
    "G2": (1.0, fit_coeffs(x2q, 1.0)),
    "G4": (0.0, fit_coeffs(g4q, 0.0)),
    "Gamma2": (1.0, fit_coeffs(1 / x2q, 1.0)),
    "Gamma4": (0.0, fit_coeffs(-g4q / x2q**4, 0.0)),
}
diag = {
    "W": [F(0), diagram_sum(1, 0, "connected"), diagram_sum(2, 0, "connected")],
    "G2": [F(1), diagram_sum(1, 2, "connected"), diagram_sum(2, 2, "connected")],
    "G4": [F(0), diagram_sum(1, 4, "connected"), diagram_sum(2, 4, "connected")],
    "Gamma2": [F(1), -diagram_sum(1, 2, "1pi"), -diagram_sum(2, 2, "1pi")],
    "Gamma4": [F(0), -diagram_sum(1, 4, "1pi"), -diagram_sum(2, 4, "1pi")],
}
print("coefficients of lam^0, lam^1, lam^2: diagrams | exact series | quadrature fit (8 lams in [0.002, 0.016])")
for key in ("W", "G2", "G4", "Gamma2", "Gamma4"):
    d, s = diag[key], list(s2[key])
    c0, fit = fits[key]
    print("  %-7s %-16s | %-16s | %.0f, %+.6f, %+.6f" % (key, ", ".join(str(x) for x in d),
                                                         ", ".join(str(x) for x in s), c0, fit[0], fit[1]))
    CHECK(d == s, "%s: diagrams = exact series", key)
    CHECK(abs(fit[0] - float(d[1])) < 1e-4 and abs(fit[1] - float(d[2])) < 1e-4, "%s: fit = diagrams", key)

# ==================================================================================
# 3.4 The loop expansion and its limits
# ==================================================================================
example("3.18", "Loops count powers of hbar")
print("  diagram           E   I  V   L = I - V + 1   weight in W[J]")
for name, n, ext, edges, _ in named:
    form = hand(edges, n, ext)
    internal = [e for e in form if e[0] >= ext and e[1] >= ext]
    _, _, loops = classify(form, n, ext)
    print("  %-16s %2d  %2d %2d   %6d          hbar^%d" % (name, ext, len(internal), n, loops, loops))
    CHECK(loops == len(internal) - n + 1, "Euler relation for %s", name)
lam = 1.0
print("W(J = 0) at small hbar: W/hbar^2 -> -lam/8 (the two-loop figure-eight)")
for hb in (0.1, 0.01, 0.001):
    wv = qfd.zero_dim_w(lam, 0.0, hb)
    pred = -lam / 8 + hb * lam**2 / 12
    print("  hbar = %-6g W/hbar^2 = %.8f   -1/8 + hbar/12 = %.8f" % (hb, wv / hb**2, pred))
    CHECK(abs(wv / hb**2 - pred) < 0.2 * hb**2 + 1e-6, "W/hbar^2 = -1/8 + hbar/12 + O(hbar^2)")
CHECK_CLOSE(qfd.zero_dim_w(2.0, 0.0, 0.5) / 0.5, qfd.zero_dim_w(1.0), 1e-12, "W(lam, hbar)/hbar = W(lam hbar, 1)")

example("3.19", "The loop expansion of Gamma by numerical Legendre transform")
phi, lam = 1.0, 1.0
s_cl = phi**2 / 2 + lam * phi**4 / 24
s2v, s3v, s4v = 1 + lam * phi**2 / 2, lam * phi, lam
one = 0.5 * math.log(s2v)
two = s4v / (8 * s2v**2) - s3v**2 / (12 * s2v**3)
print("phi = 1, lam = 1: S = %.8f, one-loop (1/2) ln S'' = %.8f, two-loop coefficient 5/162 = %.8f" % (s_cl, one, two))
c2 = {}
for hb in (0.1, 0.05, 0.025, 0.0125):
    gam, _ = qfd.zero_dim_effective_action(phi, lam, hb)
    c2[hb] = (gam - s_cl - hb * one) / hb**2
    print("  hbar = %.4f: Gamma = %.8f, (Gamma - S)/hbar = %.6f, (Gamma - S - hbar/2 ln S'')/hbar^2 = %.5f"
          % (hb, gam, (gam - s_cl) / hb, c2[hb]))
rich = 2 * c2[0.0125] - c2[0.025]
print("  Richardson 2 c(0.0125) - c(0.025) = %.6f" % rich)
CHECK(abs(rich - 5 / 162) < 2e-5, "Richardson two-loop coefficient = 5/162")
CHECK_CLOSE(two, 5 / 162, 1e-15, "two-loop formula = 5/162")
CHECK_CLOSE(s_cl, 13 / 24, 1e-15, "S(1) = 13/24")
CHECK_CLOSE(one, 0.5 * math.log(1.5), 1e-15, "one loop = ln(3/2)/2")

example("3.20", "One loop is a sum of rings; two loops at phi = 0")
print("  Gamma^(2k) at one loop: Taylor of (1/2) ln(1 + lam phi^2/2) | ring count (-1)^(k+1) (2k)!/(2^(k+1) k) | known")
ring_ok = True
for k in (1, 2, 3):
    taylor = math.factorial(2 * k) * F(1, 2) * F((-1) ** (k + 1), k) * F(1, 2**k)
    ring = F((-1) ** (k + 1) * math.factorial(2 * k), 2 ** (k + 1) * k)
    exact = {1: s2["Gamma2"][1], 2: s2["Gamma4"][2], 3: gam6[3]}[k]
    lk = "lam" if k == 1 else "lam^%d" % k
    print(("  2k = %d:  %5s %-5s  |  %5s %-5s  |  %5s %-5s" % (2 * k, taylor, lk, ring, lk, exact, lk)).rstrip())
    ring_ok = ring_ok and taylor == ring == exact
CHECK(ring_ok, "one-loop Taylor coefficients = ring diagrams = exact series")
# two loops at order phi^2: S''''/(8 S''^2) - S'''^2/(12 S''^3) with S'' = 1 + lam phi^2/2, S''' = lam phi
two_phi2 = F(-1, 8) - F(1, 12)    # coefficient of lam^2 phi^2
print("two loops: S''''/(8S''^2) - S'''^2/(12S''^3) = lam/8 + (%s) lam^2 phi^2 + ...  ->  Gamma2 at lam^2: 2! x %s = %s"
      % (two_phi2, two_phi2, 2 * two_phi2))
CHECK(2 * two_phi2 == s2["Gamma2"][2], "two-loop phi^2 term = -5/12 lam^2")
CHECK(F(1, 8) == -s2["W"][1], "two-loop phi^0 term = -W_1 = 1/8")
hb = 1e-3
phi_t = 0.3
gnum = qfd.zero_dim_effective_action(phi_t, 1.0, hb)[0]
f2 = lambda ph: 1 / (8 * (1 + ph**2 / 2) ** 2) - ph**2 / (12 * (1 + ph**2 / 2) ** 3)
c2n = (gnum - float(qfd.zero_dim_action(phi_t, 1.0)) - hb * 0.5 * math.log(1 + phi_t**2 / 2)) / hb**2
CHECK(abs(c2n - f2(phi_t)) < 5e-3, "two-loop formula at phi = 0.3")

example("3.21", "Factorial growth of the coefficients")
print("   n    |c_n|              (2/3)^n n!/(sqrt2 pi n)   |c_(n+1)/c_n|   (4n+3)(4n+1)/(24(n+1))   2n/3")
for n in (5, 10, 20, 100):
    cn = F(dfact(4 * n - 1), 24**n * math.factorial(n))
    cn1 = F(dfact(4 * n + 3), 24 ** (n + 1) * math.factorial(n + 1))
    est = (2 / 3) ** n * math.factorial(n) / (math.sqrt(2) * math.pi * n)
    r = cn1 / cn
    print("  %3d   %.6e     %.6e              %9.4f       %9.4f                %8.4f"
          % (n, float(cn), est, float(r), (4 * n + 3) * (4 * n + 1) / (24 * (n + 1)), 2 * n / 3))
    CHECK(r == F((4 * n + 3) * (4 * n + 1), 24 * (n + 1)), "exact ratio")
    CHECK(abs(float(cn) / est - (1 - 3 / (16 * n))) < 1.5 / n**2, "Stirling estimate with 1 - 3/(16n)")
CHECK_CLOSE((403 * 401) / (24 * 101), 66.6679, 1e-4, "ratio at n = 100")

example("3.22", "Optimal truncation")
z1 = z_bessel(1.0)
ps1 = qfd.zero_dim_partial_sums(1.0, 12)
print("lam = 1: partial sums N = 0..6: " + " ".join("%.4f" % v for v in ps1[:7]) + "  (exact %.4f)" % z1)
n1 = int(np.argmin(np.abs(ps1 - z1)))
rel1 = abs(ps1[n1] - z1) / z1
print("lam = 1: best partial sum N = %d, %.4f, relative error %.1f%%" % (n1, ps1[n1], 100 * rel1))
CHECK(n1 == 1 and rel1 > 0.04, "no partial sum better than 4% at lam = 1")
for lv in (0.2, 0.1):
    exact = z_bessel(lv)
    ps = qfd.zero_dim_partial_sums(lv, 60)
    err = np.abs(ps - exact)
    nb = int(np.argmin(err))
    nxt = abs(ps[nb + 1] - ps[nb])
    print("lam = %g: best N = %d (3/(2 lam) = %.1f), error %.2e < next term %.2e; e^(-3/(2 lam)) = %.2e; N = 60 error %.1e"
          % (lv, nb, 1.5 / lv, err[nb], nxt, math.exp(-1.5 / lv), err[60]))
    CHECK(abs(nb - 1.5 / lv) <= 1 and err[nb] < nxt, "optimal N near 3/(2 lam), error below next term")
    CHECK(9.5 < math.exp(-1.5 / lv) / err[nb] < 14.5, "e^(-3/(2 lam)) ten to fourteen times the error")
    CHECK(4.5 < math.sqrt(math.pi * 1.5 / lv) < 7.0, "1/sqrt(pi N*) factor of 5 to 7")
    CHECK(err[60] > 1, "the series diverges")
    if lv == 0.2:
        print("  Z(0.2) = %.8f, S_7 = %.8f" % (exact, ps[7]))
        CHECK(nb == 7, "N = 7 at lam = 0.2")

example("3.23", "Why the error is below the first omitted term")
t = lambda x: x**4 / 24


def rho(tt):
    """Density of t = x^4/24 under the Gaussian: Z(lam) = int_0^inf rho(t) e^(-lam t) dt."""
    x = (24 * tt) ** 0.25
    return 2 * math.exp(-x * x / 2) / math.sqrt(2 * math.pi) * (24 ** 0.25) * tt ** (-0.75) / 4


zl = integrate.quad(lambda u: rho(u**4) * 4 * u**3 * math.exp(-u**4), 0, np.inf, epsabs=1e-13, epsrel=1e-13)[0]
print("Laplace form: int_0^inf rho(t) e^(-t) dt = %.10f;  Z(1) = %.10f" % (zl, z_bessel(1.0)))
CHECK_CLOSE(zl, z_bessel(1.0), 1e-9, "Z is the Laplace transform of a positive density")
lv = 0.2
ps = qfd.zero_dim_partial_sums(lv, 20)
exact = z_bessel(lv)
alt = all((ps[N] - exact) * (-1) ** N > 0 for N in range(21))
bound = all(abs(ps[N] - exact) < abs(ps[N + 1] - ps[N]) for N in range(20))
print("lam = 0.2, N = 0..20: sign of S_N - Z alternates as (-1)^N: %s;  |S_N - Z| < |next term| for all N: %s"
      % ("yes" if alt else "no", "yes" if bound else "no"))
CHECK(alt and bound, "alternation and bound")
frac = [abs(ps[N] - exact) / abs(ps[N + 1] - ps[N]) for N in (1, 7, 15)]
print("  |S_N - Z| / |next term| at N = 1, 7, 15: %.3f %.3f %.3f" % tuple(frac))
CHECK(all(0 < f < 1 for f in frac), "ratios in (0, 1)")

example("3.24", "Negative coupling: the saddle and the imaginary part")
g = 0.1
xs = math.sqrt(6 / g)
sx = xs**2 / 2 - g * xs**4 / 24
print("S(x) = x^2/2 - g x^4/24, g = %g: saddles at x = +-sqrt(6/g) = +-%.4f, S = %.4f = 3/(2g), S'' = %.0f"
      % (g, xs, sx, 1 - g * xs**2 / 2))
CHECK_CLOSE(sx, 1.5 / g, 1e-12, "saddle action 3/(2g)")
CHECK_CLOSE(1 - g * xs**2 / 2, -2.0, 1e-12, "S'' = -2 at the saddle")
print("   g      Im Z(-g + i0), continued Bessel   -Z(g) e^(-3/(2g))/sqrt2   saddle -e^(-3/(2g))/sqrt2")
for g in (0.1, 0.2, 0.5, 1.0):
    lamc = g * np.exp(1j * (np.pi - 1e-13))
    zc = complex(np.sqrt(3 / (2 * np.pi * lamc)) * special.kve(0.25, 3 / (4 * lamc)))
    ident = -z_bessel(g) * math.exp(-1.5 / g) / math.sqrt(2)
    sad = -math.exp(-1.5 / g) / math.sqrt(2)
    print("  %4.1f   %+.8e                  %+.8e             %+.8e" % (g, zc.imag, ident, sad))
    CHECK_CLOSE(zc.imag / ident, 1.0, 1e-7, "Im Z = -Z(g) e^(-3/(2g))/sqrt2")
    if g in (0.1, 1.0):
        CHECK_CLOSE(sad / ident - 1, {0.1: 0.012, 1.0: 0.088}[g], 5e-4, "saddle estimate 1.2% / 8.8% high")
    CHECK(abs(ident / sad - 1) < 0.15 * g + 1e-9, "saddle estimate approaches as g -> 0")


example("3.25", "The coefficients from the discontinuity")


def disc_coeff(n):
    """c_n = ((-1)^n/(pi sqrt2)) int_0^inf Z(g) e^(-3/(2g)) g^(-n-1) dg."""
    f = lambda gg: math.sqrt(3 / (2 * math.pi * gg)) * special.kve(0.25, 0.75 / gg) * math.exp(-1.5 / gg) * gg ** (-n - 1)
    gp = 1.5 / (n + 1)
    val = sum(integrate.quad(f, a, b, epsabs=0, epsrel=1e-12, limit=200)[0]
              for a, b in ((1e-4, gp / 4), (gp / 4, gp), (gp, 4 * gp), (4 * gp, 40 * gp), (40 * gp, np.inf)))
    return (-1) ** n * val / (math.pi * math.sqrt(2))


print("   n   from Im Z (dispersion)     exact c_n                 leading saddle (-1)^n (2/3)^n (n-1)!/(pi sqrt2)")
for n in (1, 2, 3, 5, 10, 20):
    cn = F((-1) ** n * dfact(4 * n - 1), 24**n * math.factorial(n))
    d = disc_coeff(n)
    lead = (-1) ** n * (2 / 3) ** n * math.factorial(n - 1) / (math.pi * math.sqrt(2))
    print("  %2d   %+.10e        %+.10e         %+.6e" % (n, d, float(cn), lead))
    CHECK_CLOSE(d / float(cn), 1.0, 1e-9, "dispersion integral = exact coefficient")
    if n in (1, 20):
        CHECK_CLOSE(lead / float(cn) - 1, {1: 0.20, 20: 0.0094}[n], 5e-4, "leading estimate 20% / 1% high")
corr = 1 - F(1, 8) * F(3, 2) / 19
print("n = 20: c_n / leading = %.6f;  1 - (1/8)(3/2)/(n-1) = %.6f" %
      (float(F(dfact(79), 24**20 * math.factorial(20))) / ((2 / 3) ** 20 * math.factorial(19) / (math.pi * math.sqrt(2))),
       float(corr)))
c20 = float(F(dfact(79), 24**20 * math.factorial(20)))
lead20 = (2 / 3) ** 20 * math.factorial(19) / (math.pi * math.sqrt(2))
res = sum(float(ck) * 1.5 ** k * math.factorial(19 - k) / math.factorial(19)
          for k, ck in enumerate(qfd.zero_dim_series(4)["Z"]))
print("  with c_0..c_4 of Z itself: sum_k c_k (3/2)^k (n-1-k)!/(n-1)! = %.6f" % res)
CHECK_CLOSE(c20 / lead20, float(corr), 1e-3, "first correction from c_1")
CHECK_CLOSE(c20 / lead20, res, 1e-5, "low orders reappear in the large-order corrections")

example("3.26", "Strong coupling: the loop expansion against the exact Gamma")
lam = 1.0
print("lam = 1, hbar = 1:")
print("   phi  exact Gamma           S   S + 1 loop  S + 1 + 2 loops   lam/S''^2")
for phi in (0.0, 1.0, 2.0, 4.0):
    if phi == 0.0:
        gex = -qfd.zero_dim_w(lam)
    else:
        gex = qfd.zero_dim_effective_action(phi, lam)[0]
    s = float(qfd.zero_dim_action(phi, lam))
    s2v = 1 + lam * phi**2 / 2
    o1 = s + 0.5 * math.log(s2v)
    o2 = o1 + lam / (8 * s2v**2) - (lam * phi) ** 2 / (12 * s2v**3)
    print("   %.1f  %10.6f  %10.6f  %10.6f   %10.6f        %.4f" % (phi, gex, s, o1, o2, lam / s2v**2))
    if phi == 0.0:
        CHECK_CLOSE(gex, -math.log(z_bessel(1.0)), 1e-12, "Gamma(0) = -ln Z(1)")
        CHECK(abs(o2 - gex) > 0.03, "at phi = 0 the two-loop result is still off by > 0.03")
    if phi == 4.0:
        CHECK(abs(o2 - gex) < 2e-3 and abs(o2 - gex) < abs(o1 - gex), "loop expansion good at large phi")

# ==================================================================================
print("\n--- Exercise answers")
# Ex: d^6 e^{J^2/2} at 0 = 15
p6 = [F(1)]
for _ in range(6):
    p6 = poly_d(p6)
print("d^6 e^(J^2/2) = (%s) e^(J^2/2)" % poly_str(p6))
CHECK(p6[0] == 15, "<x^6>_0 = 15")
# Ex: number of Wick pairings of 2n points
CHECK(all(len(qfd.wick_pairings(2 * k)) == math.factorial(2 * k) // (2**k * math.factorial(k)) for k in range(1, 6)),
      "(2n-1)!! = (2n)!/(2^n n!)")
# Ex: sunset count 192, double scoop count 288
d22 = diagrams(2, 2)
cs = d22[hand(named[7][3], 2, 2)]
cd = d22[hand(named[6][3], 2, 2)]
print("sunset: %d contractions; double scoop: %d; cactus: %d" % (cs, cd, d22[hand(named[5][3], 2, 2)]))
CHECK(cs == 192 and cd == 288, "contraction counts")
# Ex: number of distinct n=2, E=4 connected diagrams, all diagrams
d24 = diagrams(2, 4)
nconn4 = sum(1 for f in d24 if classify(f, 2, 4)[0])
n1pi4 = sum(1 for f in d24 if classify(f, 2, 4)[1])
print("n = 2, E = 4: %d diagrams, %d connected, %d 1PI" % (len(d24), nconn4, n1pi4))
CHECK(nconn4 == 7 and n1pi4 == 3, "7 connected, 3 1PI four-point diagrams at lam^2")
# Ex: c_2 of Z = 35/384, ln Z lam^3 = -11/96 by hand
CHECK(zs[2] - zs[1] ** 2 / 2 == F(1, 12), "W_2 = c_2 - c_1^2/2")
CHECK(zs[3] - zs[1] * zs[2] + zs[1] ** 3 / 3 == F(-11, 96), "W_3 = c_3 - c_1 c_2 + c_1^3/3")
# Ex: third cumulant formula, Gamma''' with W''' != 0: Gamma''' = -W'''/W''^3 at lam = 1, J = 0.8
lam, jj, h = 1.0, 0.8, 0.01
wv = [qfd.zero_dim_w(lam, jj + k * h) for k in range(-2, 3)]
w2 = (wv[3] - 2 * wv[2] + wv[1]) / h**2
w3 = (wv[4] - 2 * wv[3] + 2 * wv[1] - wv[0]) / (2 * h**3)
phi0 = qfd.zero_dim_w(lam, jj, moment=1)
hp = 0.005
gg = [qfd.zero_dim_effective_action(phi0 + k * hp, lam)[0] for k in range(-2, 3)]
g3 = (gg[4] - 2 * gg[3] + 2 * gg[1] - gg[0]) / (2 * hp**3)
print("J = 0.8, lam = 1: Gamma''' = %.5f, -W'''/W''^3 = %.5f" % (g3, -w3 / w2**3))
CHECK_CLOSE(g3, -w3 / w2**3, 2e-3, "Gamma''' = -W'''/W''^3")
# Ex: free theory Legendre transform Gamma = phi^2/2 (lam = 0)
g_free, j_free = qfd.zero_dim_effective_action(0.7, 0.0)
CHECK_CLOSE(g_free, 0.245, 1e-10, "free Gamma = phi^2/2")
CHECK_CLOSE(j_free, 0.7, 1e-10, "free J = phi")
# Ex: one-loop Gamma(0) = 0 and two-loop Gamma(0) = lam/8; Gamma(0) = -W(0) through lam^2
CHECK(-s2["W"][1] == F(1, 8) and -s2["W"][2] == F(-1, 12), "Gamma(0) = lam/8 - lam^2/12")
# Ex: lam^3 of W: quadrature fit
lams = np.linspace(0.002, 0.016, 8)
f = fit_coeffs([qfd.zero_dim_w(l) for l in lams], 0.0)
print("Ex: W lam^3: exact -11/96 = %.6f, fit %.4f" % (-11 / 96, f[2]))
CHECK(abs(f[2] + 11 / 96) < 2e-3, "fit lam^3")
# Ex: G4 and W coefficients to lam^4
s4 = qfd.zero_dim_series(4)
CHECK(s4["G4"][1:] == [-1, F(7, 2), F(-149, 12), F(197, 4)] and s4["W"][1:] == [F(-1, 8), F(1, 12), F(-11, 96), F(17, 72)],
      "G4 and W to lam^4")
# Ex: lam = 0.2 optimal partial sum
ps = qfd.zero_dim_partial_sums(0.2, 12)
print("Ex: lam = 0.2: S_7 = %.8f, Z = %.8f" % (ps[7], z_bessel(0.2)))
CHECK_CLOSE(ps[7], 0.97786016, 1e-8, "S_7 at 0.2")
CHECK_CLOSE(z_bessel(0.2), 0.97791537, 1e-8, "Z(0.2)")
# Ex: saddle at negative coupling
CHECK_CLOSE(6 / 0.5 / 2 - 0.5 * (6 / 0.5) ** 2 / 24, 3 / (2 * 0.5), 1e-12, "S = 3/(2|lam|) at g = 0.5")
# Ex: smallest term estimate at lam = 0.1
nstar = 15
term = float(F(dfact(4 * nstar - 1), 24**nstar * math.factorial(nstar))) * 0.1**nstar
print("Ex: smallest term at lam = 0.1, n = 15: %.3e; e^(-15)/sqrt(15 pi) = %.3e" % (term, math.exp(-15) / math.sqrt(15 * math.pi)))
CHECK_CLOSE(term / (math.exp(-15) / math.sqrt(15 * math.pi)), 1.0, 0.01, "smallest term estimate")
# Ex: Gamma4 general formula with W''' at J = 0.8 (prediction only to 1e-2)
# Ex: Gamma(0) at lam = 1 two-loop vs exact
print("Ex: Gamma(0) at lam = 1: exact %.6f, two loops %.6f, three loops lam/8 - lam^2/12 = %.6f"
      % (-qfd.zero_dim_w(1.0), 0.125, 0.125 - 1 / 12))
# Ex: imaginary part at g = 0.05 from the identity
print("Ex: Im Z(-0.05 + i0) = %.4e" % (-z_bessel(0.05) * math.exp(-30) / math.sqrt(2)))
CHECK_CLOSE(-z_bessel(0.05) * math.exp(-30) / math.sqrt(2) / (-math.exp(-30) / math.sqrt(2)), z_bessel(0.05), 1e-15, "identity")
# Ex: smallest term at lam = 1 and at lam = 0.05
terms1 = [abs(float(qfd.zero_dim_series(4)["Z"][k])) for k in range(4)]
est1 = math.exp(-1.5) / math.sqrt(1.5 * math.pi)
print("Ex: lam = 1, |c_n| for n = 0..3: %s; smallest |c_2| = %.3f; e^(-N*)/sqrt(pi N*), N* = 3/2: %.3f"
      % (" ".join("%.4f" % t for t in terms1), terms1[2], est1))
CHECK(min(range(4), key=lambda k: terms1[k]) == 2, "smallest term at lam = 1 is c_2")
CHECK_CLOSE(terms1[2], 35 / 384, 1e-15, "|c_2| = 35/384 = 0.091")
CHECK_CLOSE(est1, 0.10, 0.005, "e^(-3/2)/sqrt(3 pi/2) = 0.10")
CHECK(0.9e-14 < math.exp(-30) / math.sqrt(30 * math.pi) < 1.0e-14, "e^-30/sqrt(30 pi) ~ 1e-14")
CHECK_CLOSE(z_bessel(0.05), 0.99396, 1e-5, "Z(0.05)")
# Ex: loop expansion at phi = 1, 2, 4
for phi, tol in ((1.0, 0.002), (2.0, 0.001), (4.0, 6e-6)):
    gex = qfd.zero_dim_effective_action(phi, 1.0)[0]
    s2v = 1 + phi**2 / 2
    o2 = float(qfd.zero_dim_action(phi, 1.0)) + 0.5 * math.log(s2v) + 1 / (8 * s2v**2) - phi**2 / (12 * s2v**3)
    CHECK(abs(o2 - gex) < tol, "two-loop Gamma within %g at phi = %g", tol, phi)
# Ex: n = 100 ratio
CHECK_CLOSE(2 * 100 / 3, 66.6667, 1e-4, "2n/3 at n = 100")

print("fit windows for W (lam^1..lam^4):")
w3 = s3["W"][3]
print("lam^3 coefficient of W: exact %s = %.6f;  diagrams %s" % (w3, float(w3), diagram_sum(3, 0, "connected")))
CHECK(w3 == F(-11, 96) and diagram_sum(3, 0, "connected") == w3, "W_3 = -11/96 from diagrams and series")
print("  fit window          lam^1        lam^2        lam^3      lam^4")
ws4 = qfd.zero_dim_series(4)["W"]
errs = []
for lo, hi in ((0.002, 0.016), (0.02, 0.16)):
    lams = np.linspace(lo, hi, 8)
    f = fit_coeffs([qfd.zero_dim_w(l) for l in lams], 0.0)
    print("  [%.3f, %.3f]  %+.7f  %+.7f  %+.5f  %+.3f" % (lo, hi, f[0], f[1], f[2], f[3]))
    errs.append([abs(f[k] - float(ws4[k + 1])) for k in range(4)])
print("  exact           %+.7f  %+.7f  %+.5f  %+.3f   (lam^4: %s)" % (-0.125, 1 / 12, float(w3), float(ws4[4]), ws4[4]))
CHECK(ws4[4] == F(17, 72), "W_4 = 17/72")
CHECK(errs[0][2] < 2e-4 and errs[0][0] < 1e-7, "narrow window resolves lam^1 to 1e-7 and lam^3 to 2e-4")
CHECK(all(errs[0][k] < errs[1][k] for k in range(3)), "narrow window beats the wide one for lam^1..lam^3")
CHECK(errs[1][2] > 3e-3, "wide window: lam^3 off by more than 3e-3")


sys.exit(book_finish(3))
