"""ch05.py - Chapter 5, Renormalization of phi^4 Theory: every number the chapter quotes.

Euclidean conventions throughout: S_E = int [ (1/2)(d phi)^2 + (1/2) m^2 phi^2 + (lambda/4!) phi^4 ],
natural units hbar = c = 1, masses, momenta and scales in one unit (units of m unless stated),
dimensional regularization in d = 4 - eps (the convention of Peskin and Schroeder).
Run from anywhere: python3 ch05.py (book_check puts the course directory on sys.path).
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qfd

from scipy import integrate, optimize

PI2_16 = 16 * math.pi**2          # 16 pi^2, typed out so the checks do not lean on qfd.LOOP_16PI2
B1 = 3 / PI2_16                   # one-loop coefficient 3/(16 pi^2)
GAMMA_E = 0.57721566490153286     # Euler's constant


def J_closed(p2, m=1.0):
    """int_0^1 dx ln(1 + x(1-x) p^2/m^2) in closed form, Euclidean p^2 > 0."""
    r = math.sqrt(1 + 4 * m**2 / p2)
    return -2 + r * math.log((r + 1) / (r - 1))


def bbar_closed(p2, m=1.0, mu=1.0):
    """MS-bar finite part Bbar(p^2) = -(1/16pi^2)[J(p^2) - ln(mu^2/m^2)], closed form."""
    return -(J_closed(p2, m) - math.log(mu**2 / m**2)) / PI2_16


def mom_slope_closed(q, m=1.0):
    """int_0^1 dx x(1-x)a/(1 + x(1-x)a), a = q^2/m^2, in closed form."""
    a = q**2 / m**2
    r = math.sqrt(1 + 4 / a)
    return 1 - 2 * math.log((r + 1) / (r - 1)) / (a * r)


def phi4_lattice_action(phi, m2, lam, zkin=1.0):
    """S = sum_x [ zkin/2 sum_mu (phi(x+mu) - phi(x))^2 + m2/2 phi^2 + lam/24 phi^4 ], periodic lattice."""
    kin = sum(np.sum((np.roll(phi, -1, axis=ax) - phi) ** 2) for ax in range(phi.ndim))
    return 0.5 * zkin * kin + np.sum(0.5 * m2 * phi**2 + lam / 24 * phi**4)


# ---------------------------------------------------------------------------
# 5.1 Bare and renormalized perturbation theory
# ---------------------------------------------------------------------------

example("5.1", "The divergent vertex functions of phi^4 in four dimensions")
print("D from power counting, D = d - (d-2)E/2 - [g]V, against D = dL - 2I from the topology (d = 4):")
for E in (2, 4, 6):
    ds, ok = [], True
    for V in (1, 2, 3, 4):
        I = (4 * V - E) // 2
        L = I - V + 1
        D = qfd.superficial_degree(4, E, V)
        ok = ok and D == 4 * L - 2 * I
        ds.append(int(D))
    print(f"  E = {E}: D(V = 1, 2, 3, 4) = {ds[0]}, {ds[1]}, {ds[2]}, {ds[3]}")
    CHECK(ok, "power counting = topology for E = %d", E)
    CHECK(all(x == 4 - E for x in ds), "D = 4 - E for E = %d", E)
# divergent Taylor coefficients: even powers of the external momenta up to degree D
n_ct = {E: len([k for k in range(0, 4 - E + 1, 2)]) for E in (2, 4) if 4 - E >= 0}
print(f"  divergent Taylor terms: E = 2 -> {n_ct[2]} (1 and p^2), E = 4 -> {n_ct[4]} (a constant)")
print(f"  counterterms needed: {n_ct[2] + n_ct[4]} (delta_Z, delta_m, delta_lambda)")
CHECK(n_ct[2] + n_ct[4] == 3, "three counterterms")

example("5.2", "Dimensions in d = 4 - eps")
for eps in (0.0, 0.1, 1.0):
    d = 4 - eps
    dphi = (d - 2) / 2
    dlam = float(qfd.coupling_mass_dimension(d, 4))
    print(f"  eps = {eps:3.1f}: d = {d:3.1f}, [phi] = {dphi:.2f}, [m^2] = 2, [lambda_B] = {dlam:.2f}")
    CHECK_CLOSE(dlam, eps, 1e-14, "[lambda_B] = eps")
    CHECK_CLOSE(d - (2 * dphi + 2), 0.0, 1e-14, "kinetic term (d phi)^2 has dimension d")

example("5.3", "One action, two bookkeepings")
rng = np.random.default_rng(5)
phi = rng.normal(0.0, 0.7, size=(4, 4, 4, 4))
m2, lam = 1.0, 0.5
dZ, dm, dl = 0.03, -0.2, 0.07          # any values: the identity is algebra
Z = 1 + dZ
mB2, lamB = (m2 + dm) / Z, (lam + dl) / Z**2
phiB = math.sqrt(Z) * phi
s_bare = phi4_lattice_action(phiB, mB2, lamB)
s_ren = phi4_lattice_action(phi, m2, lam)
s_ct = phi4_lattice_action(phi, dm, dl, zkin=dZ)
print("4^4 lattice, Gaussian random field (seed 5); Z = 1.03, delta_m = -0.2, delta_lambda = 0.07")
print(f"  S_bare[phi_B]          = {s_bare:.8f}")
print(f"  S_ren[phi] + S_ct[phi] = {s_ren + s_ct:.8f}")
print(f"  of which counterterms  = {s_ct:.8f}")
CHECK_CLOSE(s_bare, s_ren + s_ct, 1e-12, "bare action = renormalized + counterterm action")

example("5.4", "The tadpole near four dimensions")
m, mu = 1.0, 2.0
print("mu^eps I(d, 1, m^2) against (m^2/16pi^2)[-2/eps - 1 + gamma - ln 4pi + ln(m^2/mu^2)], m = 1, mu = 2:")
res = []
for eps in (0.1, 0.01, 0.001):
    d = 4 - eps
    exact = mu**eps * float(qfd.loop_integral_dimreg(d, 1, m**2))
    expand = m**2 / PI2_16 * (-2 / eps - 1 + GAMMA_E - math.log(4 * math.pi) + math.log(m**2 / mu**2))
    res.append(exact - expand)
    print(f"  eps = {eps:6.3f}: exact {exact:13.8f}   expansion {expand:13.8f}   difference {exact - expand:.3e}")
CHECK(abs(res[2]) < 5e-5, "expansion good to O(eps) at eps = 1e-3")
CHECK_CLOSE(res[1] / res[2], 10.0, 0.05, "difference falls linearly in eps")

example("5.5", "The physical mass at one loop")
lam = 0.5


def pole_mass2(m2, lam, mu):
    """One-loop MS-bar pole mass: m_P^2 = m^2 + (lam m^2/32pi^2)(ln(m^2/mu^2) - 1)."""
    return m2 + lam * m2 / (2 * PI2_16) * (math.log(m2 / mu**2) - 1)


mp2_a = pole_mass2(1.0, lam, 1.0)
mp2_check = 1.0 + lam / 2 * (-1.0 / PI2_16)     # (lambda/2) x finite tadpole at m = mu: -m^2/16pi^2
print(f"lambda = {lam}, m(mu = 1) = 1: m_P^2 = {mp2_a:.8f}")
CHECK_CLOSE(mp2_a, mp2_check, 1e-15, "pole mass at mu = m")
gaps = []
for lam_ in (0.5, 0.25):
    m2_10 = 1.0 * (1 + lam_ / PI2_16 * math.log(10.0))       # gamma_m = lambda/16pi^2
    a = pole_mass2(1.0, lam_, 1.0)
    b = pole_mass2(m2_10, lam_, 10.0)
    gaps.append(b - a)
    print(f"  lambda = {lam_:4}: m^2(10) = {m2_10:.8f}, m_P^2 from mu = 1: {a:.8f}, from mu = 10: {b:.8f}, "
          f"difference {b - a:.2e}")
print(f"  difference ratio when lambda halves: {gaps[0] / gaps[1]:.4f}")
CHECK_CLOSE(gaps[0] / gaps[1], 4.0, 0.05, "scale dependence of m_P^2 is O(lambda^2)")

example("5.6", "A quadratic divergence and fine tuning")
lam, mp2 = 0.5, 1.0
print(f"cutoff tadpole T = int^Lambda d^4k/(2pi)^4 1/(k^2 + m^2), m = 1; bare mass for m_P = 1 at lambda = {lam}:")
for cut in (10.0, 100.0, 1000.0):
    t_closed = (cut**2 - math.log1p(cut**2)) / PI2_16
    t_radial = qfd.loop_integral_radial(4, 1, 1.0, cutoff=cut)
    mb2 = mp2 - lam / 2 * t_closed
    print(f"  Lambda = {cut:6.0f}: T = {t_closed:12.6f} (radial {t_radial:12.6f}),  m_B^2 = {mb2:12.6f}")
    CHECK_CLOSE(t_radial, t_closed, 1e-10, "cutoff tadpole closed form vs radial quadrature")
print(f"  Lambda = 1000: lambda Lambda^2/(32 pi^2) = {lam * 1e6 / (2 * PI2_16):.4f}")
CHECK_CLOSE(mp2 - lam / 2 * qfd.loop_integral_radial(4, 1, 1.0, cutoff=1000.0), -1582.1216, 1e-7, "m_B^2 at Lambda = 1000")

# ---------------------------------------------------------------------------
# 5.2 The one-loop four-point function
# ---------------------------------------------------------------------------

example("5.7", "Counting the contractions of the bubble")
pairings = qfd.wick_pairings(12)
ext = [0, 1, 2, 3]
vx, vy = {4, 5, 6, 7}, {8, 9, 10, 11}


def vertex_of(f):
    return "x" if f in vx else ("y" if f in vy else None)


classes = {"s": 0, "t": 0, "u": 0, "leg": 0, "other": 0}
for p in pairings:
    partner = {}
    for a, b in p:
        partner[a], partner[b] = b, a
    if any(partner[e] in ext for e in ext):
        classes["other"] += 1
        continue
    where = [vertex_of(partner[e]) for e in ext]
    internal = [(a, b) for a, b in p if a not in ext and b not in ext]
    cross = sum(1 for a, b in internal if vertex_of(a) != vertex_of(b))
    if where.count("x") == 2 and cross == 2:
        pair = tuple(i for i in range(4) if where[i] == where[0])
        key = {(0, 1): "s", (0, 2): "t", (0, 3): "u"}[pair]
        classes[key] += 1
    elif where.count("x") in (1, 3) and cross == 1:
        classes["leg"] += 1
    else:
        classes["other"] += 1
weight = 1 / (math.factorial(2) * math.factorial(4) ** 2)
print(f"<phi1 phi2 phi3 phi4 (phi_x^4)(phi_y^4)>: {len(pairings)} Wick pairings of 12 fields")
print(f"  s-channel bubble: {classes['s']}, t: {classes['t']}, u: {classes['u']}")
print(f"  times 1/(2! 4!^2) = {classes['s'] * weight:.4f} per channel")
print(f"  tadpole on an external leg: {classes['leg']} pairings, weight {classes['leg'] * weight:.4f}")
CHECK(len(pairings) == 10395, "11!! = 10395 pairings")
CHECK(classes["s"] == classes["t"] == classes["u"] == 2 * 12 * 12 * 2, "576 per channel = 2 x 12 x 12 x 2")
CHECK_CLOSE(classes["s"] * weight, 0.5, 1e-15, "symmetry factor 1/2 per channel")
CHECK(classes["leg"] == 4 * 2 * 4 * 24 * 3, "external-leg tadpoles: 4 x 2 x 4 x 24 x 3 = 2304")

example("5.8", "The symmetric point as a tetrahedron")
mu = 1.0
tet = np.array([[1, 1, 1, 0], [1, -1, -1, 0], [-1, 1, -1, 0], [-1, -1, 1, 0]], dtype=float) * mu / 2
p1, p2, p3, p4 = tet
sq = lambda v: float(v @ v)
print("p_i = (mu/2) x vertices of a cube's inscribed tetrahedron (fourth component 0):")
print(f"  p_i^2 = {sq(p1):.4f}, {sq(p2):.4f}, {sq(p3):.4f}, {sq(p4):.4f}   sum p_i = {np.abs(tet.sum(axis=0)).max():.1f}")
print(f"  s = {sq(p1 + p2):.4f}, t = {sq(p1 + p3):.4f}, u = {sq(p1 + p4):.4f}   (mu = 1)")
cosang = float(p1 @ p2) / sq(p1)
print(f"  cos(angle between p_1 and p_2) = {cosang:.6f}")
CHECK(all(abs(sq(v) - 0.75 * mu**2) < 1e-15 for v in tet), "p_i^2 = 3 mu^2/4")
CHECK(all(abs(x - mu**2) < 1e-15 for x in (sq(p1 + p2), sq(p1 + p3), sq(p1 + p4))), "s = t = u = mu^2")
CHECK_CLOSE(cosang, -1 / 3, 1e-15, "tetrahedral angle cos = -1/3")
rng = np.random.default_rng(55)
k = rng.normal(size=(3, 4))
k4 = -k.sum(axis=0)
s_, t_, u_ = sq(k[0] + k[1]), sq(k[0] + k[2]), sq(k[0] + k4)
tot = sum(sq(v) for v in k) + sq(k4)
print(f"  random momenta (seed 55): s + t + u = {s_ + t_ + u_:.8f}, sum p_i^2 = {tot:.8f}")
CHECK_CLOSE(s_ + t_ + u_, tot, 1e-12, "s + t + u = sum p_i^2")

def bubble_d(p2, eps, m=1.0, mu=1.0):
    """mu^eps x the d-dimensional bubble, d = 4 - eps, by quadrature over the Feynman parameter."""
    f = lambda x: float(qfd.loop_integral_dimreg(4 - eps, 2, m**2 + x * (1 - x) * p2))
    return mu**eps * integrate.quad(f, 0, 1, epsabs=0, epsrel=1e-13)[0]


example("5.9", "The bubble near four dimensions")
p2 = 10.0
target = 16 * math.pi**2 * qfd.phi4_bubble_msbar(p2)
print("16 pi^2 [mu^eps B(p^2) - (2/eps - gamma + ln 4pi)/16pi^2], p^2 = 10, m = mu = 1, d = 4 - eps:")
res = []
for eps in (0.1, 0.01, 0.001):
    full = 16 * math.pi**2 * bubble_d(p2, eps)
    pole = 2 / eps - GAMMA_E + math.log(4 * math.pi)
    res.append(full - pole - target)
    print(f"  eps = {eps:6.3f}: 16pi^2 B = {full:14.8f}   minus pole and constants {full - pole:.8f}")
print(f"  MS-bar finite part, phi4_bubble_msbar: {target:.8f};  -J(10) = {-J_closed(p2):.8f}")
CHECK(abs(res[2]) < 5e-3, "finite part reached to O(eps)")
CHECK_CLOSE(res[1] / res[2], 10.0, 0.05, "approach linear in eps")
CHECK_CLOSE(target, -J_closed(p2), 1e-12, "MS-bar finite part = -J")

example("5.10", "Sliding the bubble with mu")
print("16 pi^2 Bbar(p^2; mu), m = 1:")
for p2 in (1.0, 100.0, 1e6):
    vals = [16 * math.pi**2 * qfd.phi4_bubble_msbar(p2, 1.0, mu) for mu in (1.0, 10.0, 100.0)]
    print(f"  p^2 = {p2:7g}: mu = 1: {vals[0]:12.8f}   mu = 10: {vals[1]:12.8f}   mu = 100: {vals[2]:12.8f}")
    CHECK_CLOSE(vals[0], -J_closed(p2), 1e-11, "mu = m: -J closed form")
    CHECK_CLOSE(vals[1] - vals[0], math.log(100.0), 1e-11, "shift ln(mu^2) at mu = 10")
    CHECK_CLOSE(vals[2] - vals[0], math.log(1e4), 1e-11, "shift ln(mu^2) at mu = 100")
print(f"  shifts: ln(10^2) = {math.log(100.0):.8f}, ln(100^2) = {math.log(1e4):.8f}")
CHECK_CLOSE(16 * math.pi**2 * qfd.phi4_bubble_msbar(100.0), -2.71646729, 5e-9, "THEORY value at p^2 = 100")
CHECK_CLOSE(16 * math.pi**2 * qfd.phi4_bubble_msbar(1e6), -11.81554019, 5e-9, "THEORY value at p^2 = 1e6")
a_ = 100.0
r_ = math.sqrt(1 + 4 / a_)
inv_quad = integrate.quad(lambda x: 1 / (1 + a_ * x * (1 - x)), 0, 1, epsabs=0, epsrel=1e-13)[0]
inv_closed = 2 / (a_ * r_) * math.log((r_ + 1) / (r_ - 1))
print(f"  int_0^1 dx/(1 + a x(1-x)), a = 100: quadrature {inv_quad:.10f}   (2/(a r)) ln((r+1)/(r-1)) = {inv_closed:.10f}")
CHECK_CLOSE(inv_quad, inv_closed, 1e-13, "partial-fraction integral")
CHECK_CLOSE(J_closed(a_), -2 + (a_ + 4) / 2 * inv_quad, 1e-12, "J = -2 + ((a+4)/2) int dx/f")


example("5.11", "Crossing the threshold")
print("J(s) = int_0^1 dx ln(1 - x(1-x)s/m^2 - i0) at Minkowski s = -p_E^2, m = 1:")
lam = 1.0
for s in (2.0, 4.0, 5.0, 10.0, 100.0):
    if s < 4:
        y = math.sqrt(4 / s - 1)
        closed = complex(-2 + 2 * y * math.atan(1 / y), 0.0)
        num = integrate.quad(lambda x: math.log(1 - x * (1 - x) * s), 0, 1, epsabs=0, epsrel=1e-13)[0]
        numc = complex(num, 0.0)
    else:
        beta = math.sqrt(1 - 4 / s)
        closed = complex(-2 + (beta * math.log((1 + beta) / (1 - beta)) if beta > 0 else 0.0), -math.pi * beta + 0.0)
        xm, xp = (1 - beta) / 2, (1 + beta) / 2
        edges = [0.0, xm, xp, 1.0] if beta > 0 else [0.0, 0.5, 1.0]
        # 1 - x(1-x)s = s (x - x-)(x - x+): integrate the factored logarithm (no cancellation near the zeros)
        re = sum(integrate.quad(lambda x: math.log(s) + math.log(abs(x - xm)) + math.log(abs(x - xp)), lo, hi,
                                epsabs=0, epsrel=1e-12, limit=200)[0] for lo, hi in zip(edges, edges[1:]))
        numc = complex(re, -math.pi * (xp - xm) + 0.0)    # ln(-|a| - i0) = ln|a| - i pi on (x-, x+)
    print(f"  s = {s:5.1f}: quadrature {numc.real:+.8f} {numc.imag:+.8f}i   closed form {closed.real:+.8f} {closed.imag:+.8f}i")
    CHECK_CLOSE(numc.real, closed.real, 1e-9, "Re J: quadrature vs closed form")
    CHECK_CLOSE(numc.imag, closed.imag, 1e-12, "Im J = -pi beta")
s = 10.0
beta = math.sqrt(1 - 4 / s)
im_m = lam**2 / 2 * (math.pi * beta) / PI2_16              # Im M = -(lam^2/2)(1/16pi^2) Im J_s
pcm = math.sqrt(s) * beta / 2
sigma = lam**2 / (32 * math.pi * s)                        # tree-level, with the 1/2 for identical particles
print(f"  s = 10, lambda = 1: Im M = (lambda^2/32pi^2) pi beta = {im_m:.8f};  2 sqrt(s) |p| sigma = {2 * math.sqrt(s) * pcm * sigma:.8f}")
CHECK_CLOSE(im_m, 2 * math.sqrt(s) * pcm * sigma, 1e-15, "optical theorem at order lambda^2")

# ---------------------------------------------------------------------------
# 5.3 Renormalization conditions and schemes
# ---------------------------------------------------------------------------

example("5.12", "MS and MS-bar couplings")
lam = 0.5
c = (math.log(4 * math.pi) - GAMMA_E) / PI2_16
ratio = math.sqrt(4 * math.pi * math.exp(-GAMMA_E))
lam_ms = lam + 1.5 * lam**2 * c
lam_run = lam + B1 * lam**2 * math.log(ratio)
print(f"lambda_MSbar(1) = {lam}: ln 4pi - gamma_E = {c * PI2_16:.8f}, mubar/mu = {ratio:.6f}")
print(f"  lambda_MS(1) = lambda + (3/2) lambda^2 (ln 4pi - gamma)/16pi^2 = {lam_ms:.8f}")
print(f"  lambda_MSbar(mubar) from one-loop running            = {lam_run:.8f}")
CHECK_CLOSE(lam_ms, lam_run, 1e-15, "lambda_MS(mu) = lambda_MSbar(mubar) at one loop")
s_, t_, u_ = 3.0, 2.0, 1.0
S = sum(qfd.phi4_bubble_msbar(x) for x in (s_, t_, u_))
g_bar = qfd.phi4_vertex_one_loop(s_, t_, u_, lam)
g_ms = lam_ms - lam_ms**2 / 2 * (S + 3 * c)
k = 1.5 * c
print(f"  Gamma4(3, 2, 1): MS-bar {g_bar:.8f}   MS {g_ms:.8f}   difference {g_ms - g_bar:.3e}")
CHECK_CLOSE(g_ms - g_bar, -(2 * k * lam**3 + k**2 * lam**4) * (S + 3 * c) / 2, 1e-15, "difference is O(lambda^3)")


example("5.13", "The pole cancels in the vertex")
lam, m, mu = 0.5, 1.0, 1.0
s_, t_, u_ = 3.0, 2.0, 1.0



target = qfd.phi4_vertex_one_loop(s_, t_, u_, lam, m, mu)
print(f"Gamma4(s, t, u) = (3, 2, 1), lambda = {lam}, m = mu = 1, d = 4 - eps:")
diffs = []
for eps in (0.1, 0.01, 0.001):
    loop = -(lam**2 / 2) * sum(bubble_d(x, eps) for x in (s_, t_, u_))
    dl_msbar = 3 * lam**2 / (2 * PI2_16) * (2 / eps - GAMMA_E + math.log(4 * math.pi))
    g_no, g_ct = lam + loop, lam + loop + dl_msbar
    diffs.append(g_ct - target)
    print(f"  eps = {eps:6.3f}: without counterterm {g_no:12.6f}   with delta_lambda {g_ct:.8f}")
print(f"  eps -> 0 limit, phi4_vertex_one_loop: {target:.8f}")
CHECK(abs(diffs[2]) < 5e-6, "counterterm vertex -> MS-bar vertex")
CHECK_CLOSE(diffs[1] / diffs[2], 10.0, 0.05, "approach is linear in eps")
closed = lam + lam**2 / (2 * PI2_16) * sum(J_closed(x) for x in (s_, t_, u_))
CHECK_CLOSE(target, closed, 1e-13, "MS-bar vertex vs closed form at mu = m")

example("5.14", "The MOM coupling read off the vertex")
lam = 0.5
print(f"Gamma4 at s = t = u = q^2, lambda(mu = 1) = {lam}, m = 1:")
for q in (0.1, 1.0, 10.0, 1000.0, 2000.0):
    g = qfd.phi4_symmetric_vertex(q, lam)
    c = lam + 3 * lam**2 / (2 * PI2_16) * J_closed(q * q)
    print(f"  q = {q:7.1f}: Gamma4 = {g:.8f}   lambda + (3 lambda^2/32 pi^2) J(q^2) = {c:.8f}")
    CHECK_CLOSE(g, c, 1e-12, "symmetric vertex vs closed form")

example("5.15", "Converting a measured MOM coupling to MS-bar")
lm, qref = 0.5, 10.0
ls = qfd.phi4_msbar_from_mom(lm, qref, 1.0, qref)
a = 1.5 * bbar_closed(qref**2, 1.0, qref)
back = qfd.phi4_symmetric_vertex(qref, ls, 1.0, qref)
print(f"lambda_MOM(10) = {lm}: (3/2) Bbar(100; mu = 10) = {a:.8f}")
print(f"  lambda_MSbar(10) = {ls:.8f}   (shift {100 * (ls - lm) / lm:.2f}%)")
print(f"  Gamma4(q_ref) from lambda_MSbar(10) = {back:.8f}, residual {back - lm:.6e}")
print(f"  -2 a^2 lambda^3 - a^3 lambda^4 = {-2 * a**2 * lm**3 - a**3 * lm**4:.6e}")
CHECK_CLOSE(ls, lm + a * lm**2, 1e-14, "lambda_MSbar = lambda_MOM + a lambda_MOM^2")
CHECK_CLOSE(ls, 0.50448513, 5e-9, "THEORY value 0.50448513")
CHECK_CLOSE(back - lm, -2 * a**2 * lm**3 - a**3 * lm**4, 1e-14, "residual is O(lambda^3)")

example("5.16", "Two schemes, one prediction")
Q = 1000.0
print("lambda_MOM given at q_ref = 10, predict Gamma4 at Q = 1000 (m = 1):")
a = 1.5 * bbar_closed(qref**2, 1.0, qref)
b = 1.5 * bbar_closed(Q**2, 1.0, qref)
prev, diffs, gaps = None, [], []
for lm in (0.5, 0.25, 0.125):
    pm = qfd.phi4_mom_prediction(lm, qref, Q, 1.0)
    ls = qfd.phi4_msbar_from_mom(lm, qref, 1.0, qref)
    pms = qfd.phi4_symmetric_vertex(Q, ls, 1.0, qref)
    diffs.append(pms - pm)
    gaps.append(ls - lm)
    print(f"  lambda_MOM = {lm:5}: lambda_MSbar = {ls:.8f}  MOM {pm:.8f}  MS-bar {pms:.8f}  difference {pms - pm:.3e}")
    CHECK_CLOSE(pms - pm, -2 * a * b * lm**3 - a**2 * b * lm**4, 1e-14, "difference = -2ab lam^3 - a^2 b lam^4")
print(f"  coupling gap ratio when lambda halves: {gaps[0] / gaps[1]:.4f}, {gaps[1] / gaps[2]:.4f}")
print(f"  prediction gap ratio when lambda halves: {diffs[0] / diffs[1]:.4f}, {diffs[1] / diffs[2]:.4f}")
CHECK_CLOSE(gaps[0] / gaps[1], 4.0, 1e-12, "couplings differ at O(lambda^2)")
CHECK_CLOSE(diffs[0] / diffs[1], 8.0179, 5e-5, "THEORY ratio 8.0179")
CHECK_CLOSE(diffs[1] / diffs[2], 8.0, 0.02, "ratio tends to 8")

example("5.17", "The first two coefficients are universal")


def ser_mul(x, y, n):
    return np.convolve(x, y)[:n]


def ser_compose(f, g, n):
    """f(g(x)) for power series with g[0] = 0, truncated to n terms."""
    out, power = np.zeros(n), np.zeros(n)
    power[0] = 1.0
    for coef in f[:n]:
        out += coef * power
        power = ser_mul(power, g, n)
    return out


def ser_inverse(g, n):
    """Series h with g(h(x)) = x, g[0] = 0, g[1] = 1 (fixed-point iteration)."""
    h = np.zeros(n)
    h[1] = 1.0
    for _ in range(n + 2):
        h = h - (ser_compose(g, h, n) - np.eye(n)[1])
    return h


N = 6
a_, b_ = B1, -(17 / 3) / PI2_16**2       # one- and two-loop coefficients of lambda phi^4/4!
g_ = 0.0                                 # take the three-loop term zero in the old scheme
c_ = 1.5 * bbar_closed(qref**2, 1.0, qref)   # the MOM -> MS-bar shift of Example 5.15
d_ = 1e-3
beta = np.array([0, 0, a_, b_, g_, 0.0])
lp_of_l = np.array([0, 1, c_, d_, 0, 0.0])                   # lambda' = lambda + c lambda^2 + d lambda^3
dlp = np.array([1, 2 * c_, 3 * d_, 0, 0, 0.0])               # d lambda'/d lambda
l_of_lp = ser_inverse(lp_of_l, N)
beta_new = ser_compose(ser_mul(beta, dlp, N), l_of_lp, N)
print(f"beta = a lambda^2 + b lambda^3, a = {a_:.8f}, b = {b_:.6e};  lambda' = lambda + c lambda^2 + d lambda^3,")
print(f"  c = {c_:.6f}, d = {d_:.0e}")
print(f"  beta'(lambda'): a' = {beta_new[2]:.8f}, b' = {beta_new[3]:.6e}, third coefficient {beta_new[4]:.6e}")
print(f"  hand formula for the third: g + a(d - c^2) - bc = {g_ + a_ * (d_ - c_**2) - b_ * c_:.6e}")
CHECK_CLOSE(beta_new[2], a_, 1e-15, "a' = a")
CHECK_CLOSE(beta_new[3], b_, 1e-15, "b' = b")
CHECK_CLOSE(beta_new[4], g_ + a_ * (d_ - c_**2) - b_ * c_, 1e-15, "third coefficient formula")

# ---------------------------------------------------------------------------
# 5.4 Running, decoupling and the meaning of the coupling
# ---------------------------------------------------------------------------

example("5.18", "The beta function from the bare coupling")
eps, h = 0.05, 1e-5


def lam_from_bare(lb_over, eps, form):
    """Solve lambda_B mu^-eps = F(lambda) for lambda; F truncated or summed geometric."""
    if form == "one-loop":
        F = lambda l: l + B1 * l * l / eps
    else:
        F = lambda l: l / (1 - B1 * l / eps)
    return optimize.brentq(lambda l: F(l) - lb_over, 0.0, 0.9 * eps / B1, xtol=1e-15, rtol=1e-15)


print(f"d = 4 - eps, eps = {eps}: lambda_B fixed, beta = mu d lambda/d mu by central difference")
for lam in (0.1, 0.5):
    out = []
    for form in ("one-loop", "geometric"):
        F = (lambda l: l + B1 * l * l / eps) if form == "one-loop" else (lambda l: l / (1 - B1 * l / eps))
        lb = F(lam)                                    # lambda_B mu^-eps at mu = 1
        lp_ = lam_from_bare(lb * math.exp(-eps * h), eps, form)
        lm_ = lam_from_bare(lb * math.exp(eps * h), eps, form)
        out.append((lp_ - lm_) / (2 * h))
    trunc = -eps * lam + B1 * lam**2
    print(f"  lambda = {lam}: one-loop pole only {out[0]:.8f}   leading poles summed {out[1]:.8f}   "
          f"-eps lambda + 3 lambda^2/16pi^2 = {trunc:.8f}")
    CHECK_CLOSE(out[1], trunc, 1e-9, "summed leading poles give beta exactly")
    exact_trunc = -(eps * lam + B1 * lam**2) / (1 + 2 * B1 * lam / eps)
    CHECK_CLOSE(out[0], exact_trunc, 1e-9, "truncated bare relation: implicit beta")
print(f"  d = 4: beta/lambda^2 = 3/(16 pi^2) = {B1:.8f};  d = 4 - eps zero at 16 pi^2 eps/3 = {PI2_16 * eps / 3:.6f}")
CHECK_CLOSE(float(qfd.phi4_beta_one_loop(1.0)), B1, 1e-15, "module beta coefficient")
CHECK_CLOSE(qfd.phi4_wilson_fisher_point(eps)[1], PI2_16 * eps / 3, 1e-13, "fixed point 16 pi^2 eps/3")

example("5.19", "The vertex does not know mu")
lam, h = 0.5, 1e-4
s_, t_, u_ = 3.0, 2.0, 1.0
explicit = (qfd.phi4_vertex_one_loop(s_, t_, u_, lam, 1.0, math.exp(h))
            - qfd.phi4_vertex_one_loop(s_, t_, u_, lam, 1.0, math.exp(-h))) / (2 * h)
print(f"(s, t, u) = (3, 2, 1), m = 1: mu dGamma4/dmu at fixed lambda = {explicit:.8f};  -3 lambda^2/16pi^2 = {-B1 * lam**2:.8f}")
CHECK_CLOSE(explicit, -B1 * lam**2, 1e-9, "explicit mu dependence = -3 lambda^2/16 pi^2")
gaps = []
for lam in (0.5, 0.25):
    g1 = qfd.phi4_vertex_one_loop(s_, t_, u_, lam, 1.0, 1.0)
    lam10 = lam / (1 - B1 * lam * math.log(10.0))
    g10 = qfd.phi4_vertex_one_loop(s_, t_, u_, lam10, 1.0, 10.0)
    gaps.append(g10 - g1)
    print(f"  lambda(1) = {lam:4}: lambda(10) = {lam10:.8f}; Gamma4 with mu = 1: {g1:.8f}, with mu = 10: {g10:.8f}, "
          f"difference {g10 - g1:.2e}")
print(f"  difference ratio when lambda halves: {gaps[0] / gaps[1]:.4f}")
CHECK_CLOSE(gaps[0] / gaps[1], 8.0, 0.2, "mu dependence of the prediction is O(lambda^3)")

example("5.20", "The slope of the vertex")
lam = 0.5
print(f"q dGamma4/dq / lambda^2, lambda = {lam}, m = 1  (3/16 pi^2 = {B1:.8f}):")
for q in (0.1, 1.0, 10.0, 1000.0):
    sl = qfd.phi4_mom_beta(lam, q) / lam**2
    cf = B1 * mom_slope_closed(q)
    print(f"  q = {q:7.1f}: integral {sl:.8f}   closed form {cf:.8f}   fraction of 3/16pi^2: {sl / B1:.4f}")
    CHECK_CLOSE(sl, cf, 1e-12, "MOM slope vs closed form")
h = 1e-4
fd = (qfd.phi4_symmetric_vertex(10 * math.exp(h), lam) - qfd.phi4_symmetric_vertex(10 * math.exp(-h), lam)) / (2 * h)
print(f"  q = 10: finite difference of Gamma4 / lambda^2 = {fd / lam**2:.8f}")
CHECK_CLOSE(qfd.phi4_mom_beta(lam, 10.0), fd, 1e-8, "integral vs finite difference")
CHECK_CLOSE(qfd.phi4_mom_beta(lam, 1.0) / lam**2, 0.00264414, 5e-9, "THEORY value at q = m")

example("5.21", "The beta function from two amplitudes")
lam = 0.5
g1, g2 = qfd.phi4_symmetric_vertex(1000.0, lam), qfd.phi4_symmetric_vertex(2000.0, lam)
slope = (g2 - g1) / (lam**2 * math.log(2.0))
print(f"Gamma4(q = 1000) = {g1:.8f}, Gamma4(q = 2000) = {g2:.8f}")
print(f"  [Gamma4(2000) - Gamma4(1000)] / (lambda^2 ln 2) = {slope:.8f};  3/(16 pi^2) = {B1:.8f}")
avg = integrate.quad(lambda t: mom_slope_closed(math.exp(t)), math.log(1000.0), math.log(2000.0),
                     epsabs=0, epsrel=1e-13)[0] / math.log(2.0)
print(f"  mean of the closed-form slope over ln q: {B1 * avg:.8f}")
CHECK_CLOSE(slope, B1, 1e-6, "two-amplitude slope = 3/16 pi^2")
CHECK_CLOSE(slope, B1 * avg, 1e-11, "difference = integral of the slope")

example("5.22", "Decoupling below the mass")
lam = 0.5
print("fraction of the asymptotic slope at q << m, against q^2/(6 m^2):")
for q in (0.1, 0.01):
    frac = qfd.phi4_mom_beta(lam, q) / (B1 * lam**2)
    print(f"  q/m = {q:5}: fraction {frac:.6e}   q^2/(6m^2) = {q * q / 6:.6e}   ratio {frac / (q * q / 6):.6f}")
    CHECK_CLOSE(frac / (q * q / 6), 1 - q * q / 5 + 3 * q**4 / 70, 2e-8, "series q^2/(6m^2)(1 - q^2/5m^2 + 3q^4/70m^4)")
for mass in (0.1, 1.0, 10.0):
    frac = qfd.phi4_mom_beta(lam, 1.0, m=mass) / (B1 * lam**2)
    print(f"  q = 1, m = {mass:4}: fraction {frac:.6f}")
    CHECK_CLOSE(frac, mom_slope_closed(1.0 / mass), 1e-12, "slope depends on q/m only")
qhalf = optimize.brentq(lambda q: mom_slope_closed(q) - 0.5, 0.5, 20.0, xtol=1e-14)
print(f"  the slope reaches half its asymptotic value at q = {qhalf:.6f} m")
CHECK_CLOSE(qfd.phi4_mom_beta(lam, qhalf) / (B1 * lam**2), 0.5, 1e-11, "module slope = 1/2 at q_half")

example("5.23", "The bare coupling with a cutoff")
lam = 0.5
print(f"condition Gamma4(0, 0, 0) = lambda = {lam}, m = 1, hard cutoff Lambda:")
for cut in (10.0, 1e3, 1e6, 1e12):
    bl = float(qfd.bubble_cutoff(cut, 1.0))
    lb1 = lam + 1.5 * lam**2 * bl
    lbll = 1 / (1 / lam - B1 * math.log(cut))
    approx = lam + 3 * lam**2 / (2 * PI2_16) * (math.log(cut**2) - 1)
    print(f"  Lambda = {cut:7.0e}: one loop lambda_B = {lb1:.6f}   leading logs summed {lbll:.6f}")
    CHECK_CLOSE(lb1, approx, 2e-3 if cut < 100 else 1e-7, "lambda + (3 lambda^2/32pi^2)(ln Lambda^2 - 1)")
tl = PI2_16 / (3 * lam)
print(f"  leading-log lambda_B diverges at ln(Lambda/m) = 16 pi^2/(3 lambda) = {tl:.4f}, Lambda = {math.exp(tl):.2e} m")
CHECK_CLOSE(tl, 105.27578, 1e-7, "ln Lambda_pole = 105.276")

example("5.24", "Triviality: the largest renormalized coupling")
print("lambda(mu) = 1/(1/lambda_B + (3/16pi^2) ln(Lambda/mu)) at leading log:")
for r in (1e3, 1e6, 1e16, 1e100):
    L = math.log(r)
    lam_b1 = 1 / (1 + B1 * L)
    lam_max = 1 / (B1 * L)
    print(f"  Lambda/mu = {r:7.0e}: lambda_B = 1 -> lambda = {lam_b1:.6f};  lambda_B -> inf -> lambda_max = {lam_max:.6f}")
    CHECK(lam_b1 < lam_max, "lambda(lambda_B = 1) < lambda_max")
CHECK_CLOSE(1 / (B1 * math.log(1e16)), 1.4287716, 1e-7, "lambda_max at 1e16")

# ---------------------------------------------------------------------------
print("\n--- Exercise answers")
# Ex 5.1: phi^6 in d = 3
for E, want in ((2, 2), (4, 1), (6, 0), (8, -1)):
    for V in (1, 2, 3):
        CHECK(qfd.superficial_degree(3, E, V, field_power=6) == want, "phi^6 in d = 3: D = 3 - E/2")
print("  ex 5.1: phi^6, d = 3: D = 3 - E/2 = 2, 1, 0, -1 for E = 2, 4, 6, 8")
# Ex 5.5: cutoff tadpole at Lambda = 10
t10 = (100 - math.log(101)) / PI2_16
print(f"  ex 5.5: T(Lambda = 10) = {t10:.6f}")
CHECK_CLOSE(t10, 0.6040318, 5e-8, "cutoff tadpole at 10")
CHECK_CLOSE(qfd.loop_integral_radial(4, 1, 1.0, cutoff=10.0), t10, 1e-11, "radial at 10")
# Ex 5.8: O(N) group factor
for N in (1, 2, 3, 4):
    d = np.eye(N)
    T = (np.einsum("ab,cd->abcd", d, d) + np.einsum("ac,bd->abcd", d, d) + np.einsum("ad,bc->abcd", d, d))
    s_ch = np.einsum("abef,efcd->abcd", T, T)
    t_ch = s_ch.transpose(0, 2, 1, 3)
    u_ch = s_ch.transpose(0, 2, 3, 1)
    CHECK(np.allclose(s_ch + t_ch + u_ch, (N + 8) * T), "three channels give (N + 8) T for N = %d", N)
b4 = float(qfd.phi4_beta_one_loop(1.0, n_components=4))
print(f"  ex 5.8: N = 4 coefficient (N+8)/(3 16pi^2) = {b4:.6f} = 1/(4 pi^2); in lambda_H = lambda/6: 24/(16 pi^2) = {24 / PI2_16:.6f}")
CHECK_CLOSE(b4, 1 / (4 * math.pi**2), 1e-15, "1/(4 pi^2)")
CHECK_CLOSE(b4 * 36 / 6, 24 / PI2_16, 1e-15, "Higgs normalization 24 lambda_H^2/16pi^2")
# Ex 5.10: J at p^2 = 4 m^2
v = 16 * math.pi**2 * qfd.phi4_bubble_msbar(4.0)
print(f"  ex 5.10: 16 pi^2 Bbar(4 m^2) = {v:.8f}; -2 sqrt2 ln(1 + sqrt2) + 2 = {2 - 2 * math.sqrt(2) * math.log(1 + math.sqrt(2)):.8f}")
CHECK_CLOSE(v, 2 - 2 * math.sqrt(2) * math.log(1 + math.sqrt(2)), 1e-12, "J(4) closed form")
CHECK_CLOSE(v, -0.49290096, 5e-9, "-0.49290096")
# Ex 5.11: d = 3 bubble at p = 2m is 1/32
b3 = integrate.quad(lambda x: float(qfd.loop_integral_dimreg(3, 2, 1 + x * (1 - x) * 4)), 0, 1, epsrel=1e-13)[0]
print(f"  ex 5.11: B_3(p = 2m) = {b3:.10f} = 1/32")
CHECK_CLOSE(b3, 1 / 32, 1e-13, "B_3(2m) = 1/32")
# Ex 5.14: massless MS-bar vertex at q = mu
gm = qfd.phi4_symmetric_vertex(1.0, 0.5, m=1e-4, mu=1.0)
print(f"  ex 5.14: massless Gamma4(q = mu) = {gm:.7f}; lambda - 3 lambda^2/16pi^2 = {0.5 - B1 * 0.25:.7f}")
CHECK_CLOSE(gm, 0.5 - B1 * 0.25, 1e-8, "massless vertex at q = mu")
# Ex 5.15: conversion at q_ref = 100
ls100 = qfd.phi4_msbar_from_mom(0.5, 100.0, 1.0, 100.0)
print(f"  ex 5.15: lambda_MSbar(100) = {ls100:.6f}; massless limit 0.5 + 3(0.25)/16pi^2 = {0.5 + B1 * 0.25:.6f}")
CHECK_CLOSE(ls100, 0.5 + 0.25 * 1.5 * (math.log(1e4) - J_closed(1e4)) / PI2_16, 1e-14, "closed form at 100")
CHECK_CLOSE(ls100, 0.504745, 5e-7, "0.504745")
# Ex 5.16: Minkowski on-shell symmetric point s = 4m^2/3
y = math.sqrt(3 - 1)
jsym = -2 + 2 * y * math.atan(1 / y)
num = integrate.quad(lambda x: math.log(1 - x * (1 - x) * 4 / 3), 0, 1, epsrel=1e-13)[0]
print(f"  ex 5.16: J(s = 4m^2/3) = {jsym:.6f} (quadrature {num:.6f})")
CHECK_CLOSE(jsym, num, 1e-12, "J at s = 4m^2/3")
# Ex 5.18: prediction difference at lambda = 0.25
d25 = (qfd.phi4_symmetric_vertex(Q, qfd.phi4_msbar_from_mom(0.25, qref, 1.0, qref), 1.0, qref)
       - qfd.phi4_mom_prediction(0.25, qref, Q, 1.0))
print(f"  ex 5.18: difference at lambda = 0.25: {d25:.4e}; a = {a:.6f}, b = {b:.6f}")
CHECK_CLOSE(d25, 3.848e-5, 5e-8, "3.848e-5")
# Ex 5.20: fixed points
print(f"  ex 5.20: eps = 1: lambda* = {PI2_16 / 3:.4f};  O(4): lambda* = 48 pi^2 eps/12 = {3 * PI2_16 / 12:.4f} eps")
CHECK_CLOSE(PI2_16 / 3, 52.6379, 1e-4, "52.638")
CHECK_CLOSE(3 * PI2_16 / 12, 4 * math.pi**2, 1e-12, "O(4) fixed point 4 pi^2 eps")
# Ex 5.22: slope at q = 2m
f2 = mom_slope_closed(2.0)
print(f"  ex 5.22: fraction at q = 2m: {f2:.6f} (1 - ln(1 + sqrt2)/sqrt2 = {1 - math.log(1 + math.sqrt(2)) / math.sqrt(2):.6f})")
CHECK_CLOSE(qfd.phi4_mom_beta(1.0, 2.0) / B1, f2, 1e-12, "module at q = 2m")
CHECK_CLOSE(f2, 1 - math.log(1 + math.sqrt(2)) / math.sqrt(2), 1e-14, "closed form at q = 2m")
# Ex 5.25: Landau pole for lambda = 1
tl1 = PI2_16 / 3
print(f"  ex 5.25: lambda = 1: ln(Lambda/mu) = {tl1:.4f}, Lambda/mu = {math.exp(tl1):.2e}")
CHECK_CLOSE(math.exp(tl1), 7.27e22, 0.01, "7e22")

sys.exit(book_finish(5))
