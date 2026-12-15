"""ch05.py - the worked examples of Chapter 5 (Interacting Fields, Wick's
Theorem and Feynman Diagrams), self-checking.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form, a hand count, a second method (matrix
mechanics in a truncated Fock space, quadrature, exact fractions) or a
large-order formula. Natural units hbar = c = 1. The single oscillator of
frequency omega is the field of one mode, x = (a + a^dag)/sqrt(2 omega),
H0 = omega (a^dag a + 1/2), and the interaction is (lam/4!) x^4.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qft

import itertools
from fractions import Fraction as F
from scipy import integrate, special
import warnings
warnings.filterwarnings("ignore", category=integrate.IntegrationWarning)  # roundoff notes; every result is checked


# --- helpers the module does not have -----------------------------------------
def dfact(k):
    """k!! for odd k >= -1 (with (-1)!! = 1)."""
    out = 1
    for j in range(k, 0, -2):
        out *= j
    return out


def ladder(n):
    """The lowering operator a in the first n number states."""
    return np.diag(np.sqrt(np.arange(1.0, n)), 1)


def oscillator(n, omega=1.0, pad=6):
    """x, p, x^4 and H0 in the first n number states (x^4 built exactly at n + pad)."""
    a = ladder(n + pad)
    x = (a + a.T) / math.sqrt(2 * omega)
    p = 1j * math.sqrt(omega / 2) * (a.T - a)
    x4 = np.linalg.matrix_power(x, 4)[:n, :n]
    h0 = np.diag(omega * (np.arange(n) + 0.5))
    return x[:n, :n], p[:n, :n], x4, h0


def x_interaction(x, h0, t):
    """x_I(t) = e^{iH0 t} x e^{-iH0 t} (H0 diagonal)."""
    ph = np.exp(1j * np.diag(h0) * t)
    return ph[:, None] * x * ph.conj()[None, :]


def t_product_vev(times, x, h0):
    """<0|T x_I(t_1) ... x_I(t_k)|0> by matrix products, latest time on the left."""
    order = sorted(times, reverse=True)
    m = np.eye(len(x), dtype=complex)
    for t in order:
        m = m @ x_interaction(x, h0, t)
    return m[0, 0], m


def g_feynman(t, omega=1.0):
    """The eps -> 0 Feynman propagator of one mode, e^{-i omega |t|}/(2 omega)."""
    return np.exp(-1j * omega * abs(t)) / (2 * omega)


def matchings(items):
    """All perfect matchings of a list (written out here, not taken from the module)."""
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for i in range(len(rest)):
        for tail in matchings(rest[:i] + rest[i + 1:]):
            yield [(first, rest[i])] + tail


def wick_sum(times, omega=1.0):
    """Sum over all pairings of products of Feynman propagators."""
    total = 0j
    for m in matchings(list(range(len(times)))):
        term = 1 + 0j
        for i, j in m:
            term *= g_feynman(times[i] - times[j], omega)
        total += term
    return total


def automorphisms(edges, n_ext, n_vert):
    """Symmetry factor S as the order of the graph's symmetry group: vertex
    permutations that fix the external points and map the multigraph to itself,
    times k! for every k-fold line and 2 for every self-loop (each self-loop can
    be flipped), times k! for k self-loops on one vertex."""
    def key(edge_list, perm):
        rel = lambda s: s if s[0] == "e" else f"v{perm[int(s[1:])]}"
        return sorted(tuple(sorted((rel(a), rel(b)))) for a, b in edge_list)
    base = key(edges, list(range(n_vert)))
    n_perm = sum(1 for p in itertools.permutations(range(n_vert)) if key(edges, list(p)) == base)
    mult = {}
    for a, b in edges:
        mult[(a, b)] = mult.get((a, b), 0) + 1
    factor = 1
    for (a, b), k in mult.items():
        factor *= math.factorial(k) * (2**k if a == b else 1)
    return n_perm * factor


def loop_count(edges):
    """Independent loop momenta = internal lines minus the rank of momentum conservation.
    Columns of the incidence matrix are lines; rows are vertices (externals carry fixed momenta)."""
    verts = sorted({s for e in edges for s in e if s[0] == "v"})
    internal = [(a, b) for a, b in edges if a[0] == "v" and b[0] == "v"]
    if not internal:
        return 0
    inc = np.zeros((len(verts), len(internal)))
    for j, (a, b) in enumerate(internal):
        inc[verts.index(a), j] += 1
        inc[verts.index(b), j] -= 1
    return len(internal) - np.linalg.matrix_rank(inc)


def gaussian_moment(k):
    """<x^k>_0 = int x^k e^{-x^2/2} dx / sqrt(2 pi) by quadrature."""
    val, _ = integrate.quad(lambda x: x**k * math.exp(-0.5 * x * x), -np.inf, np.inf,
                            epsabs=1e-13, epsrel=1e-13, limit=200)
    return val / math.sqrt(2 * math.pi)


def zero_dim_moment(k, lam):
    """<x^k>_lam = int x^k e^{-x^2/2 - lam x^4/24} dx / int e^{...} dx, by quadrature."""
    f = lambda x, k: x**k * math.exp(-0.5 * x * x - lam * x**4 / 24)
    num = integrate.quad(f, -np.inf, np.inf, args=(k,), epsabs=1e-15, epsrel=1e-14, limit=200)[0]
    den = integrate.quad(f, -np.inf, np.inf, args=(0,), epsabs=1e-15, epsrel=1e-14, limit=200)[0]
    return num / den


def series_ratio(num, den, order):
    """Coefficients of num/den as power series (lists of Fractions)."""
    out = []
    for k in range(order + 1):
        s = num[k] - sum(out[j] * den[k - j] for j in range(k))
        out.append(s / den[0])
    return out


def series_log(c, order):
    """Coefficients of ln(sum c_k x^k) with c_0 = 1, via w_k = c_k - (1/k) sum_j j w_j c_{k-j}."""
    w = [F(0)]
    for k in range(1, order + 1):
        w.append(c[k] - sum(F(j, k) * w[j] * c[k - j] for j in range(1, k)))
    return w


def fmt_edges(edges):
    return " ".join(f"{a}-{b}" for a, b in edges)


# ============================================================================
# 5.1 The interaction picture and the Dyson series
# ============================================================================
example("5.1", "The mass dimension of a coupling")
print("d = spacetime dimension; [phi] = (d - 2)/2; coupling of phi^n has [g_n] = d - n (d - 2)/2")
print("   d   [phi]   [g_3]   [g_4]   [g_6]")
for d in (2, 3, 4, 6):
    phi = F(d - 2, 2)
    g = {n: d - n * phi for n in (3, 4, 6)}
    print(f"  {d:2d}   {str(phi):>5s}   {str(g[3]):>5s}   {str(g[4]):>5s}   {str(g[6]):>5s}")
    # independent: a coupling is dimensionless exactly at d_c = 2n/(n - 2)
    for n in (3, 4, 6):
        CHECK((g[n] == 0) == (F(2 * n, n - 2) == d), "g_%d dimensionless iff d = 2n/(n-2)", n)
CHECK(4 - 4 * F(4 - 2, 2) == 0, "phi^4 coupling is dimensionless in d = 4")

example("5.2", "The interaction picture for one anharmonic mode")
nb, omega, lam = 60, 1.0, 1.0
x, p, x4, h0 = oscillator(nb, omega)
H = h0 + lam / 24 * x4
E, V = np.linalg.eigh(H)
t = 0.7
xi = x_interaction(x, h0, t)
free = x * math.cos(omega * t) + p * math.sin(omega * t) / omega
err_free = np.max(np.abs(xi - free)[:40, :40])
def u_int(tt):
    return np.diag(np.exp(1j * np.diag(h0) * tt)) @ (V * np.exp(-1j * E * tt)) @ V.T
hint = x_interaction(lam / 24 * x4, h0, t)
rhs = hint @ u_int(t)
resid = {}
for h in (2e-4, 1e-4):
    lhs = 1j * (u_int(t + h) - u_int(t - h)) / (2 * h)
    resid[h] = np.max(np.abs(lhs - rhs)[:20, :20]) / np.max(np.abs(rhs[:20, :20]))
print(f"omega = {omega}, lam = {lam}, t = {t}, {nb} number states")
print(f"  max |x_I(t) - (x cos wt + p sin wt / w)| {'< 1e-12' if err_free < 1e-12 else f'= {err_free:.1e}'}   (x_I is the free field)")
print(f"  i dU_I/dt - H_I(t) U_I by central differences, relative residual:")
print(f"    h = 2e-4: {resid[2e-4]:.2e}   h = 1e-4: {resid[1e-4]:.2e}   ratio {resid[2e-4] / resid[1e-4]:.3f}")
CHECK(err_free < 1e-12, "x_I(t) is the free solution")
CHECK_CLOSE(resid[2e-4] / resid[1e-4], 4.0, 0.01, "residual is the O(h^2) difference error: U_I obeys i dU/dt = H_I U")

example("5.3", "Dyson series for a mode driven by a source")
nb = 40
x, p, x4, h0 = oscillator(nb, omega)
J0, tau, T = 0.5, 1.0, 10.0
Jf = lambda tt: J0 * math.exp(-tt * tt / (2 * tau * tau))
psi0 = np.zeros(nb, complex)
psi0[0] = 1
sol = integrate.solve_ivp(lambda tt, y: -1j * ((h0 + Jf(tt) * x) @ y), (-T, T), psi0,
                          method="DOP853", rtol=1e-12, atol=1e-13)
amp = sol.y[0, -1] * np.exp(1j * 0.5 * omega * 2 * T)          # <0|U_I(T, -T)|0>
# second-order term -1/2 int int J J G_F; the t-integral of J(t)J(t+s) is J0^2 sqrt(pi) tau e^{-s^2/4tau^2}
fs = lambda s: J0**2 * math.sqrt(math.pi) * tau * math.exp(-s * s / (4 * tau * tau))
re = integrate.quad(lambda s: fs(s) * math.cos(omega * s) / (2 * omega), -40, 40, epsabs=1e-14, limit=200)[0]
im = integrate.quad(lambda s: -fs(s) * math.sin(omega * abs(s)) / (2 * omega), -40, 40, epsabs=1e-14, limit=200)[0]
A = -0.5 * (re + 1j * im)
print(f"J(t) = {J0} exp(-t^2/2), omega = 1; <0|U_I(+10, -10)|0> by integrating the Schrodinger equation:")
print(f"  exact (numerical)      {amp.real:+.10f} {amp.imag:+.10f}i")
print(f"  second-order term A    {A.real:+.10f} {A.imag:+.10f}i")
print(f"  1 + A                  {(1 + A).real:+.10f} {(1 + A).imag:+.10f}i")
s4 = 1 + A + A * A / 2
print(f"  1 + A + A^2/2          {s4.real:+.10f} {s4.imag:+.10f}i")
print(f"  exp(A)                 {np.exp(A).real:+.10f} {np.exp(A).imag:+.10f}i")
Jt = J0 * math.sqrt(2 * math.pi) * tau * math.exp(-omega**2 * tau**2 / 2)
print(f"  |amplitude|^2 = {abs(amp)**2:.10f}; exp(-|J(omega)|^2/(2 omega)) = {math.exp(-Jt**2 / (2 * omega)):.10f}")
CHECK_CLOSE(re, Jt**2 / (2 * omega), 1e-12, "Re int int J J G = |J(omega)|^2/(2 omega)")
CHECK(abs(amp - np.exp(A)) < 1e-9, "the amplitude is exp(A) to 1e-9")
CHECK(abs(amp - (1 + A)) > abs(amp - s4) > abs(amp - np.exp(A)), "each order improves the amplitude")
CHECK_CLOSE(abs(amp)**2, math.exp(-Jt**2 / (2 * omega)), 1e-9, "vacuum persistence = Poisson zero-quanta probability")

example("5.4", "Forgetting the time ordering")
non_t = -0.5 * Jt**2 / (2 * omega)                               # (-i)^2/2 <0|(int J x)^2|0>
print(f"second order with T:     {A.real:+.10f} {A.imag:+.10f}i")
print(f"second order without T:  {non_t:+.10f} {0.0:+.10f}i")
print(f"difference: {(A - non_t).real:+.1e} {(A - non_t).imag:+.10f}i  (the commutator term)")
# independent: the difference is -1/2 int int_{t1<t2} J J [x(t1), x(t2)] = imaginary, from -i sin(omega s)/(2 omega)
comm = -0.5 * integrate.quad(lambda s: fs(s) * (-math.sin(omega * abs(s)) / (2 * omega)), -40, 40,
                             epsabs=1e-14, limit=200)[0]
CHECK_CLOSE(A.real, non_t, 1e-12, "real parts agree")
CHECK_CLOSE((A - non_t).imag, comm, 1e-12, "the difference is the commutator integral")

example("5.5", "Imaginary time projects onto the interacting vacuum")
x, p, x4, h0 = oscillator(80, omega)
H = h0 + lam / 24 * x4
E, V = np.linalg.eigh(H)
print(f"lam = 1: E_Omega = {E[0]:.10f}, |<Omega|0>|^2 = {V[0, 0]**2:.10f}")
print("  tau    1 - |<Omega|psi(tau)>|^2")
prev = None
for tt in (0.0, 1.0, 2.0, 3.0):
    psi = V @ (np.exp(-(E - E[0]) * tt) * V[0, :])
    psi /= np.linalg.norm(psi)
    miss = 1 - (V[:, 0] @ psi) ** 2
    print(f"  {tt:3.1f}    {miss:.3e}")
    if prev is not None and tt >= 2:
        CHECK_CLOSE(prev / miss, math.exp(2 * (E[2] - E[0])), 0.02, "decay rate 2(E_2 - E_0) per unit tau")
    prev = miss
print(f"  predicted factor per unit tau: exp(2(E_2 - E_0)) = {math.exp(2 * (E[2] - E[0])):.1f}")
CHECK_CLOSE(E[0], np.linalg.eigvalsh(oscillator(120, omega)[3] + lam / 24 * oscillator(120, omega)[2])[0],
            1e-12, "E_Omega converged in the number basis")

example("5.6", "The denominator carries the vacuum energy")
eps = 0.1
print(f"<0|U_I(T,-T)|0> with T -> T(1 - i eps), eps = {eps}; estimate (i/2T') ln<0|U|0>:")
for TT in (1, 5, 20, 40):
    Tp = TT * (1 - 1j * eps)
    amp6 = np.sum(V[0, :] ** 2 * np.exp(-2j * (E - 0.5 * omega) * Tp))
    est = 1j * np.log(amp6) / (2 * Tp)
    print(f"  T = {TT:2d}: {est.real:.8f} {est.imag:+.2e}i")
print(f"exact E_Omega - omega/2 = {E[0] - 0.5:.8f}")
CHECK_CLOSE(est.real, E[0] - 0.5, 5e-6, "the T = 40 estimate is the energy shift")
CHECK(abs(est.imag) < 2e-5, "the imaginary part dies like 1/T")


# ============================================================================
# 5.2 Wick's theorem
# ============================================================================
example("5.7", "Normal ordering sets the zero")
x, p, x4, h0 = oscillator(30, omega)
a = ladder(36)[:30, :30]
ad = a.T
g0 = 1 / (2 * omega)
x2n = (ad @ ad + 2 * ad @ a + a @ a) / (2 * omega)               # :x^2:
x4n = sum(math.comb(4, k) * np.linalg.matrix_power(ad, k) @ np.linalg.matrix_power(a, 4 - k)
          for k in range(5)) / (2 * omega) ** 2                    # :x^4:
lhs = x4
rhs = x4n + 6 * g0 * x2n + 3 * g0**2 * np.eye(30)
print(f"omega = 1: <0|x^2|0> = {x[0] @ x[:, 0]:.4f}   <0|:x^2:|0> = {x2n[0, 0]:.4f}")
print(f"           <0|x^4|0> = {x4[0, 0]:.4f}   <0|:x^4:|0> = {x4n[0, 0]:.4f}")
err7 = np.max(np.abs(lhs - rhs)[:24, :24])
print(f"x^4 = :x^4: + 6 G(0) :x^2: + 3 G(0)^2, G(0) = 1/(2 omega): max deviation {'< 1e-12' if err7 < 1e-12 else f'{err7:.1e}'}")
CHECK_CLOSE(x4[0, 0], 3 / (4 * omega**2), 1e-14, "<x^4> = 3/(2 omega)^2")
CHECK(abs(x4n[0, 0]) < 1e-15 and abs(x2n[0, 0]) < 1e-15, "normal-ordered vevs vanish")
CHECK(err7 < 1e-12, "equal-time Wick identity for x^4")

example("5.8", "The contraction is the Feynman propagator")
x, p, x4, h0 = oscillator(10, omega)
print("  t      <0|T x(t) x(0)|0> (matrices)   e^{-i|t|}/2              k0 integral, eps = 1e-3")
for tt in (-2.5, -0.4, 0.0, 1.0, 3.0):
    v, _ = t_product_vev([tt, 0.0], x, h0)
    gnum = complex(qft.mode_propagator_numeric(tt, omega, 1e-3))
    gcl = g_feynman(tt, omega)
    print(f"  {tt:+4.1f}   {v.real:+.6f} {v.imag:+.6f}i   {gcl.real:+.6f} {gcl.imag:+.6f}i   "
          f"{gnum.real:+.6f} {gnum.imag:+.6f}i")
    CHECK(abs(v - gcl) < 1e-14, "matrix T-product = e^{-i omega|t|}/(2 omega) at t = %g", tt)
    CHECK(abs(gnum - complex(qft.mode_propagator(tt, omega, 1e-3))) < 1e-9, "numeric k0 integral = finite-eps closed form")
    CHECK(abs(gnum - gcl) < 1e-3, "eps = 1e-3 shifts the propagator by O(eps)")

example("5.9", "Four fields: three pairings")
x, p, x4, h0 = oscillator(12, omega)
times = [0.3, -1.1, 2.0, 0.7]
v4, _ = t_product_vev(times, x, h0)
g = lambda i, j: g_feynman(times[i] - times[j])
terms = [g(0, 1) * g(2, 3), g(0, 2) * g(1, 3), g(0, 3) * g(1, 2)]
print(f"times {times}")
print(f"  <0|T x x x x|0> by matrices: {v4.real:+.10f} {v4.imag:+.10f}i")
for name, tm in zip(("(12)(34)", "(13)(24)", "(14)(23)"), terms):
    print(f"  pairing {name}: {tm.real:+.10f} {tm.imag:+.10f}i")
s9 = sum(terms)
print(f"  sum of the three:       {s9.real:+.10f} {s9.imag:+.10f}i")
CHECK(abs(v4 - s9) < 1e-13, "four-point function = sum over three pairings")
v3, _ = t_product_vev(times[:3], x, h0)
CHECK(abs(v3) < 1e-15, "three fields have zero vev")

example("5.10", "Wick's theorem as an operator identity")
times6 = [0.3, -1.1, 2.0, 0.7, -0.2, 1.4]
v6, _ = t_product_vev(times6, x, h0)
w6 = wick_sum(times6)
n6 = sum(1 for _ in matchings(list(range(6))))
print(f"six fields: {n6} pairings; matrices {v6.real:+.10f} {v6.imag:+.10f}i, Wick sum {w6.real:+.10f} {w6.imag:+.10f}i")
_, m4 = t_product_vev(times, x, h0)
lhs = m4[2, 0]                                         # <2| T x x x x |0>
rhs = 0j
for (i, j), (k, l) in [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)),
                       ((2, 3), (0, 1)), ((1, 3), (0, 2)), ((1, 2), (0, 3))]:
    # one contraction G_ij times <2|:x_k x_l:|0> = sqrt(2) e^{i omega (t_k + t_l)}/(2 omega)
    rhs += g(i, j) * math.sqrt(2) * np.exp(1j * omega * (times[k] + times[l])) / (2 * omega)
print(f"<2|T x x x x|0>: matrices {lhs.real:+.10f} {lhs.imag:+.10f}i, "
      f"six single-contraction terms {rhs.real:+.10f} {rhs.imag:+.10f}i")
CHECK(n6 == dfact(5) == 15, "15 pairings of six fields")
CHECK(abs(v6 - w6) < 1e-13, "six-point function = sum over 15 pairings")
CHECK(abs(lhs - rhs) < 1e-13, "<2|T(xxxx)|0> = sum of one-contraction normal-ordered terms")

example("5.11", "Counting the contractions")
print("  n   E   contractions   (4n + E - 1)!!   diagrams")
for n, e in ((1, 0), (1, 2), (1, 4), (2, 0), (2, 2), (3, 0), (2, 4)):
    ds = qft.phi4_wick_diagrams(n, e)
    tot = sum(d["count"] for d in ds)
    print(f"  {n}   {e}   {tot:12d}   {dfact(4 * n + e - 1):14d}   {len(ds):8d}")
    CHECK(tot == dfact(4 * n + e - 1), "count for n = %d, E = %d", n, e)
CHECK(sum(1 for _ in matchings(list(range(10)))) == 945, "945 matchings of 10 objects by direct enumeration")

example("5.12", "Gaussian moments are Wick's theorem on one point")
print("  2j   <x^2j>_0 (quadrature)   (2j - 1)!!")
for j in range(1, 7):
    mom = gaussian_moment(2 * j)
    print(f"  {2 * j:2d}   {mom:22.8f}   {dfact(2 * j - 1):10d}")
    CHECK_CLOSE(mom, dfact(2 * j - 1), 1e-11, f"<x^{2 * j}> = (2j-1)!!")
CHECK(abs(gaussian_moment(7)) < 1e-12, "odd moments vanish")


# ============================================================================
# 5.3 Feynman diagrams
# ============================================================================
example("5.13", "The first-order two-point function")
d13 = qft.phi4_wick_diagrams(1, 2)
print("<phi(x1) phi(x2) phi(z)^4>: 15 contractions")
for d in d13:
    kind = "connected   " if d["connected"] else "disconnected"
    print(f"  {d['count']:2d} contractions  1/S = {str(d['weight']):>4s}  {kind}  {fmt_edges(d['edges'])}")
CHECK([d["count"] for d in d13] == [12, 3], "12 tadpole contractions and 3 disconnected ones")
CHECK(d13[0]["weight"] == F(4 * 3, 24) and d13[1]["weight"] == F(3, 24), "weights 12/4! and 3/4!")

example("5.14", "A tadpole in one dimension of time")
# Euclidean rules: G_E(tau) = e^{-omega|tau|}/(2 omega), vertex -lam, tadpole 1/S = 1/2:
# delta<x^2> = -(lam/2) G_E(0) int dtau G_E(tau)^2
for om in (1.0, 2.0):
    ge = lambda tt, om=om: math.exp(-om * abs(tt)) / (2 * om)
    integral = integrate.quad(lambda tt: ge(tt) ** 2, -np.inf, np.inf, epsabs=1e-14)[0]
    slope_diag = -0.5 * ge(0.0) * integral
    x, p, x4, h0 = oscillator(80, om)
    def x2_of(l):
        ev, vec = np.linalg.eigh(h0 + l / 24 * x4)
        v0 = vec[:, 0]
        return v0 @ (x @ x) @ v0
    hh = 1e-3
    slope_exact = (x2_of(hh) - x2_of(-hh)) / (2 * hh)
    print(f"omega = {om}: d<x^2>/d lam at 0: diagram {slope_diag:+.8f}, "
          f"exact diagonalization {slope_exact:+.8f}, -1/(16 omega^4) = {-1 / (16 * om**4):+.8f}")
    CHECK_CLOSE(slope_diag, -1 / (16 * om**4), 1e-12, "tadpole integral closed form")
    CHECK_CLOSE(slope_exact, -1 / (16 * om**4), 1e-6, "tadpole slope against diagonalization")

example("5.15", "Loops are momenta that conservation leaves free")
print("  diagram                                       V  I_int  I - V + 1  rank count")
seen = []
for n, e in ((1, 0), (2, 0), (1, 2), (2, 2), (1, 4), (2, 4)):
    for d in qft.phi4_wick_diagrams(n, e):
        if not d["connected"]:
            continue
        edges = d["edges"]
        i_int = sum(1 for a_, b_ in edges if a_[0] == "v" and b_[0] == "v")
        i_ext = len(edges) - i_int
        L_formula = i_int - n + 1
        L_rank = loop_count(edges)
        CHECK(L_formula == L_rank, "loop count two ways for %s", fmt_edges(edges))
        CHECK(4 * n == 2 * i_int + i_ext, "4V = 2 I_int + E for %s", fmt_edges(edges))
        if (n, e) == (2, 4) and len(seen) and seen[-1][0] == (2, 4):
            continue                                  # one four-point example at order 2 is enough
        seen.append(((n, e), edges))
        print(f"  {fmt_edges(edges):44s}  {n}  {i_int:5d}  {L_formula:9d}  {L_rank:10d}")

example("5.16", "Symmetry factors by counting and by symmetry")
fig8 = qft.phi4_wick_diagrams(1, 0)[0]
tad = [d for d in qft.phi4_wick_diagrams(1, 2) if d["connected"]][0]
for name, d in (("figure-eight", fig8), ("tadpole", tad)):
    S = F(24, d["count"])
    print(f"  {name:12s}: {d['count']:2d} of the contractions; S = 4!/count = {S}")
CHECK(F(24, fig8["count"]) == 8 and F(24, tad["count"]) == 2, "S = 8 and S = 2")
CHECK(automorphisms(fig8["edges"], 0, 1) == 8 and automorphisms(tad["edges"], 2, 1) == 2,
      "the same from the graph symmetries")

print("  n  E  diagrams  S from counting = S from symmetries")
for n, e in ((1, 0), (2, 0), (3, 0), (1, 2), (2, 2), (1, 4), (2, 4)):
    ds = qft.phi4_wick_diagrams(n, e)
    agree = sum(1 for d in ds if F(1, automorphisms(d["edges"], e, n)) == d["weight"])
    print(f"  {n}  {e}  {len(ds):8d}  {agree:3d} of {len(ds)} agree")
    CHECK(agree == len(ds), "automorphism S for every diagram n = %d E = %d", n, e)

example("5.17", "The order-lam^2 corrections to the propagator")
d22 = qft.phi4_wick_diagrams(2, 2)
print("<phi(x1) phi(x2)> at order lam^2: 945 contractions, 7 diagrams; the connected ones:")
for d in d22:
    if d["connected"]:
        print(f"  {d['count']:3d} contractions  1/S = {str(d['weight']):>3s}  {fmt_edges(d['edges'])}")
conn22 = sorted((d["weight"] for d in d22 if d["connected"]), reverse=True)
CHECK(conn22 == [F(1, 4), F(1, 4), F(1, 6)], "1/4, 1/4, 1/6 by hand")
CHECK(sum(conn22) == F(2, 3), "the connected weights add up to 2/3")


example("5.18", "Bubbles factor out")
# all weights at order lam^2, E = 2, against (bubble-free) x (vacuum) at lower orders
tot22 = sum(d["weight"] for d in d22)
free_w = {0: F(1), 1: sum(d["weight"] for d in d13 if d["vacuum_free"]),
          2: sum(d["weight"] for d in d22 if d["vacuum_free"])}
vac = {k: abs(qft.phi4_zero_dim_coefficient(k)) for k in range(3)}
prod = sum(free_w[k] * vac[2 - k] for k in range(3))
print("order lam^2 of <phi phi (phi^4)^2>, weights summed over all 7 diagrams:")
print(f"  all diagrams: {tot22} = <x^10>_0/(4!^2 2!) = {F(dfact(9), 24**2 * 2)}")
print(f"  bubble-free x vacuum: {free_w[2]}*1 + {free_w[1]}*{vac[1]} + 1*{vac[2]} = {prod}")
CHECK(tot22 == F(dfact(9), 1152), "all weights = <x^10>/(4!^2 2!)")
CHECK(prod == tot22, "every diagram = bubble-free part x vacuum bubbles")

example("5.19", "The denominator removes the bubbles")
num = [F((-1) ** k * dfact(4 * k + 1), 24**k * math.factorial(k)) for k in range(4)]
den = [qft.phi4_zero_dim_coefficient(k) for k in range(4)]
g2 = series_ratio(num, den, 3)
d32 = qft.phi4_wick_diagrams(3, 2)
conn3 = sum(d["weight"] for d in d32 if d["connected"])
print(f"<x^2>_lam = 1 {g2[1]} lam + {g2[2]} lam^2 {g2[3]} lam^3 + ...  (ratio of the two series)")
print(f"  connected diagrams: order 1: {free_w[1]}, order 2: {sum(conn22)}, order 3: {conn3} (10 diagrams)")
for lv in (0.01, 0.05):
    ex = zero_dim_moment(2, lv)
    ser = float(sum(g2[k] * lv**k for k in range(4)))
    print(f"  lam = {lv}: quadrature {ex:.12f}, series to lam^3 {ser:.12f}, difference {ex - ser:+.1e}")
    CHECK(abs(ex - ser) < 4 * lv**4, "series to third order at lam = %g", lv)
CHECK(g2[1] == -free_w[1] and g2[2] == sum(conn22) and g2[3] == -conn3, "<x^2> = signed sum of connected 1/S")
CHECK(len([d for d in d32 if d["connected"]]) == 10, "ten connected order-lam^3 diagrams")

example("5.20", "ln Z keeps the connected bubbles")
cs = [qft.phi4_zero_dim_coefficient(k) for k in range(4)]
w = series_log(cs, 3)
conn20 = [d["weight"] for d in qft.phi4_wick_diagrams(2, 0) if d["connected"]]
print(f"Z = 1 {cs[1]} lam + {cs[2]} lam^2 + ...;  ln Z = {w[1]} lam + {w[2]} lam^2 + ...")
print(f"  c_2 - c_1^2/2 = {cs[2]} - {cs[1]**2 / 2} = {w[2]}")
print(f"  connected two-vertex bubbles: {' + '.join(str(c) for c in conn20)} = {sum(conn20)}")
print(f"  the disconnected pair 1/128 = (1/8)^2/2!")
CHECK(w[2] == sum(conn20) == F(1, 12), "ln Z at lam^2 = 1/12")
CHECK([d["weight"] for d in qft.phi4_wick_diagrams(2, 0) if not d["connected"]] == [F(1, 8) ** 2 / 2], "1/128")

example("5.21", "The vacuum energy of the anharmonic mode from its bubbles")
x, p, x4, h0 = oscillator(80, 1.0)
ge = lambda tt: math.exp(-abs(tt)) / 2
int2 = integrate.quad(lambda tt: ge(tt) ** 2, -np.inf, np.inf, epsabs=1e-15)[0]
int4 = integrate.quad(lambda tt: ge(tt) ** 4, -np.inf, np.inf, epsabs=1e-15)[0]
e1 = F(1, 8) * F(1, 4)                                              # (1/8) G(0)^2
e2 = -(F(1, 16) * F(1, 4) * F(1, 4) + F(1, 48) * F(1, 32))           # -(1/16 G0^2 int G^2 + 1/48 int G^4)
hh = 1e-3
ep = np.linalg.eigvalsh(h0 + hh / 24 * x4)[0]
em = np.linalg.eigvalsh(h0 - hh / 24 * x4)[0]
print("omega = 1, H = H0 + (lam/4!) x^4:  E_Omega = 1/2 + e1 lam + e2 lam^2 + ...")
print(f"  e1: figure-eight (1/8) G(0)^2 = {e1} = {float(e1):.8f};  diagonalization {(ep - em) / (2 * hh):.8f}")
print(f"  e2: -[(1/16) G(0)^2 int G^2 + (1/48) int G^4] = {e2} = {float(e2):.8f};  "
      f"diagonalization {(ep + em - 1) / (2 * hh**2):.8f}")
print(f"  as g = lam/24: E = 1/2 + (3/4) g {float(e2) * 576:+.4f} g^2")
CHECK_CLOSE(int2, 1 / 4, 1e-13, "int G_E^2 = 1/4")
CHECK_CLOSE(int4, 1 / 32, 1e-13, "int G_E^4 = 1/32")
CHECK_CLOSE((ep - em) / (2 * hh), float(e1), 1e-7, "first-order vacuum energy")
CHECK_CLOSE((ep + em - 1) / (2 * hh**2), float(e2), 1e-6, "second-order vacuum energy")
CHECK(e2 * 576 == F(-21, 8), "the textbook -21/8 g^2")


# ============================================================================
# 5.4 Zero-dimensional field theory and the asymptotic series
# ============================================================================
example("5.22", "The coefficients and the exact integral")
print("zero-dimensional phi^4: Z(lam) = int dx exp(-x^2/2 - lam x^4/4!)/sqrt(2 pi) = sum c_n lam^n")
print("  c_0..c_3 = " + ", ".join(str(qft.phi4_zero_dim_coefficient(n)) for n in range(4)))
for n in range(1, 4):
    cn = qft.phi4_zero_dim_coefficient(n)
    mom = gaussian_moment(4 * n)
    print(f"  c_{n} = {float(cn):+.10f};  (-1)^n <x^{4 * n}>/(4!^n n!) with the moment by quadrature: "
          f"{(-1)**n * mom / (24**n * math.factorial(n)):+.10f}")
    CHECK_CLOSE(float(cn), (-1) ** n * mom / (24**n * math.factorial(n)), 1e-10, f"c_{n} by quadrature")

for lv in (0.1, 1.0):
    zq = float(qft.phi4_zero_dim_partition(lv))
    zb = float(qft.phi4_zero_dim_partition_bessel(lv))
    print(f"Z({lv}) = {zq:.10f} (quadrature), {zb:.10f} (Bessel K_1/4)")
    CHECK_CLOSE(zq, zb, 1e-12, "quadrature vs closed form")
# the closed form directly from scipy's unscaled K, as a third evaluation
z3 = 0.5 * math.sqrt(12 / 0.1) * math.exp(3 / 0.4) * special.kv(0.25, 3 / 0.4) / math.sqrt(2 * math.pi)
CHECK_CLOSE(z3, float(qft.phi4_zero_dim_partition_bessel(0.1)), 1e-13, "unscaled Bessel K")

example("5.23", "The coefficients count diagrams")
for n in (1, 2, 3):
    ds = qft.phi4_wick_diagrams(n, 0)
    tot = sum(d["weight"] for d in ds)
    nconn = sum(1 for d in ds if d["connected"])
    print(f"  n = {n}: {len(ds)} vacuum diagrams ({nconn} connected), sum of 1/S = {tot}, |c_{n}| = "
          f"{abs(qft.phi4_zero_dim_coefficient(n))}")
    CHECK(tot == abs(qft.phi4_zero_dim_coefficient(n)), "sum of vacuum 1/S = |c_n| at n = %d", n)
print("  the n = 3 diagrams:")
for d in qft.phi4_wick_diagrams(3, 0):
    print(f"    1/S = {str(d['weight']):>5s}  {'connected   ' if d['connected'] else 'disconnected'}  {fmt_edges(d['edges'])}")

example("5.24", "Factorial growth")
print("   n   |c_n|            (2/3)^n n!/(sqrt2 pi n)   ratio   |c_n/c_(n-1)|   2n/3")
for n in (5, 10, 20, 30):
    cn = abs(float(qft.phi4_zero_dim_coefficient(n)))
    est = (2 / 3) ** n * math.factorial(n) / (math.sqrt(2) * math.pi * n)
    r = cn / abs(float(qft.phi4_zero_dim_coefficient(n - 1)))
    print(f"  {n:2d}   {cn:.6e}     {est:.6e}              {cn / est:.4f}   {r:8.4f}       {2 * n / 3:6.3f}")
    CHECK_CLOSE(r, (4 * n - 1) * (4 * n - 3) / (24 * n), 1e-12, "exact ratio (4n-1)(4n-3)/(24n)")
    CHECK(abs(cn / est - 1) < 0.5 / n, "Stirling estimate within O(1/n) at n = %d", n)
for n in (10, 20, 30):
    ratio_n = abs(float(qft.phi4_zero_dim_coefficient(n))) / ((2 / 3) ** n * math.factorial(n) / (math.sqrt(2) * math.pi * n))
    CHECK_CLOSE(ratio_n, 1 - 3 / (16 * n), 3e-4, "the 1/n correction to Stirling is -3/(16n)")
    r_n = abs(float(qft.phi4_zero_dim_coefficient(n) / qft.phi4_zero_dim_coefficient(n - 1)))
    CHECK_CLOSE(r_n, 2 * n / 3 - 2 / 3 + 1 / (8 * n), 1e-12, "ratio = 2n/3 - 2/3 + 1/(8n)")

example("5.25", "Negative coupling: the integral runs away")
lneg = -0.1
xmin = math.sqrt(6 / abs(lneg))
expo = lambda xx: -0.5 * xx * xx - lneg * xx**4 / 24
print(f"lam = {lneg}: exponent -x^2/2 + |lam| x^4/24 has its minimum at x = sqrt(6/|lam|) = {xmin:.4f}")
print(f"  integrand there = {math.exp(expo(xmin)):.4e} = exp(-3/(2|lam|)) = {math.exp(-1.5 / abs(lneg)):.4e}")
inner = None
for L in (6.0, xmin, 10.0, 12.0, 14.0):
    val = integrate.quad(lambda xx: math.exp(expo(xx)), -L, L, epsabs=1e-14, epsrel=1e-14, limit=400)[0] / math.sqrt(2 * math.pi)
    print(f"  int from -{L:.3f} to {L:.3f}, / sqrt(2 pi) = {val:.10e}")
    if L == xmin:
        inner = val
s14 = float(qft.phi4_zero_dim_partial_sums(lneg, 14)[-1])
print(f"  series at lam = -0.1 summed to its smallest term, S_14 = {s14:.10e}; difference from the inner integral {inner - s14:+.1e}")
CHECK_CLOSE(expo(xmin), -1.5 / abs(lneg), 1e-12, "barrier exponent -3/(2|lam|)")
CHECK(val > 1e20, "the integral grows without bound")
CHECK(abs(inner - s14) < qft.phi4_optimal_truncation(0.1)[1], "inner integral = optimally truncated series within the smallest term")

example("5.26", "Better, then worse")
lv = 0.1
zex = float(qft.phi4_zero_dim_partition_bessel(lv))
sums = qft.phi4_zero_dim_partial_sums(lv, 30)
print(f"partial sums at lam = {lv}: |S_N - Z|")
errs = {}
for N in (1, 2, 5, 10, 15, 20, 25, 30):
    errs[N] = abs(sums[N] - zex)
    print(f"  N = {N:2d}: {errs[N]:.2e}")
CHECK(errs[1] > errs[2] > errs[5] > errs[10] > errs[15], "error falls to N = 15")
CHECK(errs[15] < errs[20] < errs[25] < errs[30], "and grows after")
CHECK_CLOSE(errs[1], abs(1 - lv / 8 - zex), 1e-15, "S_1 = 1 - lam/8")

example("5.27", "The smallest term")
n_star, smallest, best = qft.phi4_optimal_truncation(lv)
estimate = math.exp(-1.5 / lv) / math.sqrt(math.pi * n_star)
terms = [abs(float(qft.phi4_zero_dim_coefficient(n))) * lv**n for n in range(1, 40)]
print(f"smallest term at n* = {n_star}: {smallest:.3e}; large-order estimate e^(-3/(2 lam))/sqrt(pi n*) = {estimate:.3e}")
print(f"  ratio {smallest / estimate:.4f};  neighbours: n = 14: {terms[13]:.3e}, n = 16: {terms[15]:.3e}")
print(f"partial sum before the smallest term, S_(n*-1) = S_14: error {abs(best - zex):.2e};  S_15: error {abs(sums[15] - zex):.2e} (the best)")
CHECK(n_star == 15 and n_star == round(1.5 / lv), "n* = 3/(2 lam) = 15")
CHECK(min(terms) == terms[n_star - 1], "the module's n* is the argmin")
CHECK_CLOSE(smallest / estimate, 1.0, 0.01, "smallest term against large-order estimate")
CHECK(abs(best - zex) < smallest and abs(sums[15] - zex) < smallest, "truncation error below the smallest term")
CHECK(abs(sums[15] - zex) < abs(best - zex), "S_15 is the best partial sum")

example("5.28", "Strong coupling")
print("  lam    Z(lam)        n*   smallest term   best |S_N - Z|   at N   relative")
for lv in (0.05, 0.1, 0.2, 0.5, 1.0):
    zex = float(qft.phi4_zero_dim_partition_bessel(lv))
    s = qft.phi4_zero_dim_partial_sums(lv, 60)
    errs = np.abs(s - zex)
    nb_ = int(np.argmin(errs[1:]) + 1)
    n_star, smallest, _ = qft.phi4_optimal_truncation(lv)
    if errs[nb_] < 1e-14:          # at the rounding level the best N and its error are platform noise
        print(f"  {lv:4.2f}   {zex:.8f}   {n_star:2d}   {smallest:.3e}       < 1e-14          --    < 1e-14 (rounding)")
        CHECK(errs[n_star] < 1e-14 and errs[n_star - 1] < 1e-14, "S_(n*-1) and S_n* at the rounding level")
    else:
        print(f"  {lv:4.2f}   {zex:.8f}   {n_star:2d}   {smallest:.3e}       {errs[nb_]:.3e}        {nb_:2d}    {errs[nb_] / zex:.1e}")
    if lv == 1.0:
        CHECK(nb_ == 1 and n_star == 2, "at lam = 1 the smallest term is n = 2 and the best sum S_1")
        CHECK_CLOSE(errs[1], 0.0439, 5e-4, "off by 0.044")
        CHECK_CLOSE(errs[1] / zex, 0.048, 1e-3, "4.8 percent")
    CHECK(abs(n_star - 1.5 / lv) <= 1, "n* within one of 3/(2 lam) at lam = %g", lv)
z1 = float(qft.phi4_zero_dim_partition_bessel(1.0))
print(f"at lam = 1: S_1 = 1 - 1/8 = 0.875, Z = {z1:.4f}, error {abs(0.875 - z1):.4f} = {abs(0.875 - z1) / z1:.1%} of Z")


# ============================================================================
# Exercise answers
# ============================================================================
print("\n--- Exercise answers")
# 5.x  phi^6 in d = 3 and phi^3 in d = 6 dimensionless
CHECK(3 - 6 * F(1, 2) == 0 and 6 - 3 * F(4, 2) == 0, "phi^6 in d=3, phi^3 in d=6 dimensionless")
print("[lam] in d = 3 for phi^4: 1; phi^6: 0;  phi^3 in d = 6: 0")
# Dyson third order: 3! orderings
print(f"orderings of 3 times: {math.factorial(3)}")
# :x^4: and x^4 equal-time Wick: 1 + 6 + 3 = 10 terms in T(phi1..phi4) expansion
CHECK(1 + math.comb(4, 2) + 3 == 10, "terms of Wick's theorem for four fields")
print("Wick expansion of four fields: 1 + 6 + 3 = 10 terms")
# 19!! for twenty fields
CHECK(dfact(19) == 654729075, "19!!")
print(f"19!! = {dfact(19)}")
# four-point function at lam^2: 11!! = 10395; <x^12>_0 = 10395 too
CHECK(dfact(11) == 10395 and round(gaussian_moment(12)) == 10395, "11!! = <x^12>")
print(f"four-point at lam^2: 11!! = {dfact(11)} = <x^12>_0 = {gaussian_moment(12):.4f}")
# sunset: 2*4*4*3! = 192 contractions, S = 4!^2 2!/192 = 6
sunset = [d for d in d22 if d["weight"] == F(1, 6)][0]
CHECK(sunset["count"] == 2 * 4 * 4 * 6 == 192 and F(1152, 192) == 6, "sunset count 192, S = 6")
print(f"sunset: {sunset['count']} contractions, S = 1152/192 = 6")
# the other two: 288 each
CHECK(sorted(d["count"] for d in d22 if d["connected"]) == [192, 288, 288], "288, 288, 192")
print("double scoop and chain: 288 contractions each, S = 4")
# W3 = -11/96 and the four connected three-vertex bubbles
CHECK(w[3] == F(-11, 96), "W3 = -11/96")
conn30 = sorted(d["weight"] for d in qft.phi4_wick_diagrams(3, 0) if d["connected"])
CHECK(conn30 == [F(1, 48), F(1, 48), F(1, 32), F(1, 24)] and sum(conn30) == F(11, 96), "four bubbles sum 11/96")
CHECK(w[3] == cs[3] - cs[1] * cs[2] + cs[1] ** 3 / 3, "W3 = c3 - c1 c2 + c1^3/3")
print(f"c_3 = {cs[3]}, W_3 = {w[3]}, connected: {' + '.join(map(str, conn30))} = {sum(conn30)}")
# four-point at order lam^2: fish diagrams S = 2 (three channels) and leg corrections
d24 = qft.phi4_wick_diagrams(2, 4)
fish = [d for d in d24 if d["connected"] and sum(1 for a_, b_ in d["edges"] if (a_, b_) == ("v0", "v1")) == 2]
CHECK(len(fish) == 3 and all(d["weight"] == F(1, 2) for d in fish), "three fish diagrams with S = 2")
legs = [d for d in d24 if d["connected"]]
CHECK(len(legs) == 7, "seven connected four-point diagrams at lam^2 (3 fish + 4 leg tadpoles)")
print(f"four-point at lam^2: {len(legs)} connected diagrams, 3 fish with S = 2")
# cross diagram S = 1
cross = [d for d in qft.phi4_wick_diagrams(1, 4) if d["connected"]][0]
CHECK(cross["weight"] == 1 and cross["count"] == 24, "cross diagram S = 1")
# c_4
c4 = qft.phi4_zero_dim_coefficient(4)
CHECK(c4 == F(dfact(15), 24**4 * 24) and c4 == F(25025, 98304), "c_4 = 25025/98304")
print(f"c_4 = {c4} = {float(c4):.6f}")
# |c_10| estimate
c10 = abs(float(qft.phi4_zero_dim_coefficient(10)))
est10 = (2 / 3) ** 10 * math.factorial(10) / (math.sqrt(2) * math.pi * 10)
print(f"|c_10| = {c10:.1f}, estimate {est10:.1f}, ratio {c10 / est10:.4f}")
CHECK(round(est10) == 1416 and round(c10) == 1390, "1416 vs 1390")
# n* at lam = 0.2 and lam = 2
for lv in (0.2, 2.0):
    n_star, smallest, best = qft.phi4_optimal_truncation(lv)
    zex = float(qft.phi4_zero_dim_partition_bessel(lv))
    print(f"lam = {lv}: n* = {n_star}, smallest term {smallest:.3e}, error of S_(n*-1) = {abs(best - zex):.3e}, "
          f"e^(-3/(2lam))/sqrt(pi n*) = {math.exp(-1.5 / lv) / math.sqrt(math.pi * n_star):.3e}, Z = {zex:.6f}")
n02, sm02, b02 = qft.phi4_optimal_truncation(0.2)
CHECK(n02 in (7, 8), "n* = 7 or 8 at lam = 0.2")
n2, sm2, b2 = qft.phi4_optimal_truncation(2.0)
CHECK(n2 == 1 and b2 == 1.0, "at lam = 2 the series is best at S_0 = 1")
# Exercise 5.5: mean number of quanta from the source
nbar = Jt**2 / (2 * omega)
print(f"source: J(omega) = {Jt:.4f}, Nbar = {nbar:.4f}, P(0) = {math.exp(-nbar):.4f}, P(1) = {nbar * math.exp(-nbar):.4f}")
CHECK_CLOSE(nbar, 0.2889, 5e-5, "Nbar = 0.2889")
CHECK_CLOSE(nbar * math.exp(-nbar), 0.2164, 5e-5, "P(1) = 0.2164")
# Exercise 5.8: the T = 80 estimate
x, p, x4, h0 = oscillator(80, 1.0)
E, V = np.linalg.eigh(h0 + x4 / 24)
Tgrid = np.linspace(1.0, 80.0, 800)
amps = np.array([np.sum(V[0, :] ** 2 * np.exp(-2j * (E - 0.5) * tg * (1 - 0.1j))) for tg in Tgrid])
logs = np.log(np.abs(amps)) + 1j * np.unwrap(np.angle(amps))        # follow the phase continuously
Tp = 80 * (1 - 0.1j)
est80 = 1j * logs[-1] / (2 * Tp)
naive80 = 1j * np.log(amps[-1]) / (2 * Tp)
print(f"T = 80: phase of <0|U|0> = {np.unwrap(np.angle(amps))[-1]:.3f} rad; principal-branch estimate {naive80.real:.8f}")
lnov = math.log(V[0, 0] ** 2)
print(f"T = 80: {est80.real:.8f} {est80.imag:+.2e}i; predicted {E[0] - 0.5 - 0.1 * lnov / (2 * 80 * 1.01):.8f} "
      f"{lnov / (2 * 80 * 1.01):+.2e}i;  ln|<Omega|0>|^2 = {lnov:.7f}")
CHECK_CLOSE(est80.real, 0.0277370, 1e-7, "T = 80 real part")
CHECK_CLOSE(est80.imag, -8.3e-6, 5e-8, "T = 80 imaginary part")
CHECK_CLOSE(np.unwrap(np.angle(amps))[-1], -4.44, 5e-3, "phase -4.44 rad at T = 80")
CHECK_CLOSE(lnov, -0.0013354, 1e-7, "ln overlap")
CHECK(abs(naive80.real - est80.real) > 0.01, "the principal branch wraps at T = 80")
# Exercise 5.16: 27!!
print(f"27!! = {dfact(27)} = {dfact(27):.2e}; at 1e9 per second: {dfact(27) / 1e9 / 86400:.1f} days")
CHECK(2e14 < dfact(27) < 2.2e14, "27!! ~ 2.1e14")
# Example 5.20: the next coefficient of <x^2>
num5 = [F((-1) ** k * dfact(4 * k + 1), 24**k * math.factorial(k)) for k in range(5)]
den5 = [qft.phi4_zero_dim_coefficient(k) for k in range(5)]
g24 = series_ratio(num5, den5, 4)[4]
print(f"<x^2> coefficient of lam^4: {g24} = {float(g24):.4f}")
CHECK(3 < float(g24) < 4, "next coefficient between 3 and 4")
for lv in (0.01, 0.05):
    ratio_next = (zero_dim_moment(2, lv) - float(sum(g2[k] * lv**k for k in range(4)))) / lv**4
    CHECK(abs(ratio_next - float(g24)) < (0.2 if lv == 0.01 else 0.6), "difference / lam^4 near the next coefficient")
    print(f"  lam = {lv}: (quadrature - series to lam^3)/lam^4 = {ratio_next:.2f}")
# Exercise 5.26: omega = 2 vacuum energy
x, p, x4, h0 = oscillator(80, 2.0)
hh = 1e-3
ep = np.linalg.eigvalsh(h0 + hh / 24 * x4)[0]
em = np.linalg.eigvalsh(h0 - hh / 24 * x4)[0]
print(f"omega = 2: e1 = {(ep - em) / (2 * hh):.8f} (1/128 = {1 / 128:.8f}), "
      f"e2 = {(ep + em - 2 * 1.0) / (2 * hh**2):.4e} (-7/(1536*32) = {-7 / (1536 * 32):.4e})")
CHECK_CLOSE((ep - em) / (2 * hh), 1 / (32 * 4), 1e-8, "e1 at omega = 2")
CHECK_CLOSE((ep + em - 2.0) / (2 * hh**2), -7 / (1536 * 32), 1e-5, "e2 at omega = 2")
# Exercise 5.34: the partial sums alternate around Z
zex = float(qft.phi4_zero_dim_partition_bessel(0.1))
s30 = qft.phi4_zero_dim_partial_sums(0.1, 31)
alt = all((s30[N] - zex) * (-1) ** N > 0 for N in range(0, 31))
bound = all(abs(s30[N] - zex) <= abs(float(qft.phi4_zero_dim_coefficient(N + 1))) * 0.1 ** (N + 1) for N in range(31))
print(f"lam = 0.1: S_N - Z alternates in sign for N = 0..30: {alt}; |S_N - Z| <= next term: {bound}")
CHECK(alt and bound, "partial sums bracket Z")
# <x^2> third order coefficient -11/8
CHECK(g2[3] == F(-11, 8), "<x^2> lam^3 coefficient -11/8")
print(f"<x^2> coefficient of lam^3: {g2[3]}")

sys.exit(book_finish(5))
