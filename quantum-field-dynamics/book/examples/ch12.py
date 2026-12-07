#!/usr/bin/env python3
"""Chapter 12 - Lattice Field Theory: the book's worked examples, self-checking.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form, a second method (a quadrature against a
Bessel function, a transfer matrix against an enumeration), or a known
constant. Lattice units (a = 1) throughout; every random number generator
is seeded.

Run: make -C quantum-field-dynamics book-check CH=12
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qfd

from math import comb
from scipy import integrate, special


def r8(x):
    """8 significant digits, so printed values do not depend on rounding noise."""
    return float(f"{float(x):.8g}")


def theta_ratio(beta, n=1):
    """<cos(n theta)> for the weight e^{beta cos theta} on (-pi, pi], by quadrature:
    an independent route to I_n(beta)/I_0(beta)."""
    num = integrate.quad(lambda t: math.cos(n * t) * math.exp(beta * (math.cos(t) - 1)),
                         -math.pi, math.pi, epsabs=0, epsrel=1e-13, limit=200)[0]
    den = integrate.quad(lambda t: math.exp(beta * (math.cos(t) - 1)),
                         -math.pi, math.pi, epsabs=0, epsrel=1e-13, limit=200)[0]
    return num / den


def tadpole_4d(m2):
    """G(0) = int_BZ d^4p/(2pi)^4 1/(phat^2 + m^2) on the infinite 4D lattice, from
    1/A = int_0^inf e^{-tA} dt and (1/2pi) int e^{2t cos p} dp = I_0(2t):
    G(0) = int_0^inf e^{-m^2 t} [e^{-2t} I_0(2t)]^4 dt."""
    f = lambda t: math.exp(-m2 * t) * special.ive(0, 2 * t) ** 4
    edges = [0, 1, 10, 100, 1e3, 1e4, 1e5, 1e6]
    body = sum(integrate.quad(f, a, b, limit=500, epsabs=1e-16, epsrel=1e-12)[0]
               for a, b in zip(edges[:-1], edges[1:]))
    # tail t > T = 1e6: e^{-2t} I_0(2t) = (1 + O(1/t))/sqrt(4 pi t), so the integrand is
    # e^{-m^2 t}/(16 pi^2 t^2), whose integral is [e^{-cT}/T - c E_1(cT)]/(16 pi^2), c = m^2
    T, c = edges[-1], m2
    tail = (math.exp(-c * T) / T - (c * special.exp1(c * T) if c > 0 else 0.0)) / (16 * math.pi**2)
    return body + tail


def ising_transfer_lnz(T, n=4):
    """ln Z of the n x n periodic Ising model (J = k_B = 1) from the 2^n x 2^n
    row-to-row transfer matrix: Z = Tr T^n. Independent of the enumeration."""
    cfg = 1 - 2 * ((np.arange(2**n)[:, None] >> np.arange(n)) & 1)
    intra = np.sum(cfg * np.roll(cfg, 1, axis=1), axis=1)
    inter = cfg @ cfg.T
    tm = np.exp((0.5 * (intra[:, None] + intra[None, :]) + inter) / T)
    return math.log(np.sum(np.linalg.eigvalsh(tm) ** n))


def charge_distribution_k(beta, V, qmax=14):
    """P(Q) of the geometric charge of 2D U(1) on a torus of V plaquettes:
    P(Q) ~ int dk cos(2 pi k Q) F(k)^V, F(k) = int_{-pi}^{pi} e^{beta cos t} cos(kt) dt
    (Poisson summation of the constraint sum_p theta_p = 2 pi Q)."""
    F = lambda k: integrate.quad(lambda t: math.exp(beta * (math.cos(t) - 1)) * math.cos(k * t),
                                 -math.pi, math.pi, limit=200, epsabs=1e-14)[0]
    f0 = F(0.0)
    ks = np.linspace(0, 8, 4001)
    fk = np.array([F(k) / f0 for k in ks]) ** V
    p = np.array([integrate.simpson(fk * np.cos(2 * np.pi * ks * q), x=ks) for q in range(qmax + 1)])
    return p / (p[0] + 2 * p[1:].sum())


def q2_exact_series(beta, V, nmax=12):
    """<Q^2> from <e^{i phi Q}> = sum_n F(n + phi/2pi)^V / sum_n F(n)^V, differentiated
    twice at phi = 0, with A_n, B_n, C_n the integrals of e^{beta cos t} times
    cos(nt), t sin(nt), t^2 cos(nt). A second, independent route to <Q^2>."""
    def q(g):
        return integrate.quad(lambda t: g(t) * math.exp(beta * (math.cos(t) - 1)),
                              -math.pi, math.pi, limit=400, epsabs=1e-13)[0]
    a0 = q(lambda t: 1.0)
    num = den = 0.0
    for n in range(-nmax, nmax + 1):
        a = q(lambda t: math.cos(n * t)) / a0
        b = q(lambda t: t * math.sin(n * t)) / a0
        c = q(lambda t: t * t * math.cos(n * t)) / a0
        num += V * c * a ** (V - 1) - V * (V - 1) * a ** (V - 2) * b * b
        den += a ** V
    return num / den / (4 * math.pi**2)


def acceptance_predicted(beta, step=1.5, n=512, nd=256):
    """Metropolis acceptance of one link of 2D U(1): the link's two plaquettes are
    independent with density e^{beta cos theta}/(2 pi I_0), the proposal is uniform
    in [-step, step]. Midpoint rule in theta, theta' and the proposal d."""
    th = -np.pi + 2 * np.pi * (np.arange(n) + 0.5) / n
    w = np.exp(beta * (np.cos(th) - 1))
    w /= w.sum()
    d = -step + 2 * step * (np.arange(nd) + 0.5) / nd
    p1, p2, dd = th[:, None, None], th[None, :, None], d[None, None, :]
    ds = -beta * (np.cos(p1 + dd) - np.cos(p1) + np.cos(p2 - dd) - np.cos(p2))
    a = np.exp(-np.maximum(ds, 0))
    return float(np.einsum("i,j,ijk->", w, w, a) / nd)


def ar1_series(phi, n, seed):
    """x_{t+1} = phi x_t + xi_t, Gaussian xi of unit variance, started in equilibrium."""
    rng = np.random.default_rng(seed)
    xi = rng.standard_normal(n)
    x = np.empty(n)
    x[0] = xi[0] / math.sqrt(1 - phi**2)
    for t in range(1, n):
        x[t] = phi * x[t - 1] + xi[t]
    return x


def tau_fixed_window(series, W):
    """tau_int = 1/2 + sum_{t=1}^{W} rho(t) with a fixed window W."""
    x = np.asarray(series, float) - np.mean(series)
    n = len(x)
    f = np.fft.rfft(x, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n] / (n - np.arange(n))
    rho = acf / acf[0]
    return 0.5 + rho[1:W + 1].sum()


# ============================================================================
#  12.1 The lattice as a regulator
# ============================================================================

example("12.1", "the phi^4 action of a constant field")
phi = np.full((4, 4, 4, 4), 0.7)
s_const = qfd.phi4_lattice_action(phi, 0.3, 2.0)
s_hand = 256 * (0.5 * 0.3 * 0.7**2 + 2.0 / 24 * 0.7**4)
rng = np.random.default_rng(12)
phi_r = rng.normal(0, 1, (4, 4, 4, 4))
s_rand = qfd.phi4_lattice_action(phi_r, 0.3, 2.0)
kin = sum(np.sum((phi_r[tuple(np.roll(np.arange(4), -1) if ax == a else slice(None) for a in range(4))]
                  - phi_r) ** 2) for ax in range(4))
s_rand_hand = 0.5 * kin + np.sum(0.15 * phi_r**2 + phi_r**4 / 12)
print("4^4 lattice, m^2 = 0.3, lambda = 2, phi = 0.7 everywhere:")
print(f"  S = {s_const:.6f};  V (m^2 phi^2/2 + lambda phi^4/24) = 256 x {s_hand / 256:.8f} = {s_hand:.6f}")
print(f"  random field (seed 12): S = {s_rand:.6f}, by an explicit neighbour loop {s_rand_hand:.6f}")
CHECK_CLOSE(s_const, s_hand, 1e-12, "constant field: S = V(m^2 phi^2/2 + lambda phi^4/24)")
CHECK_CLOSE(s_rand, s_rand_hand, 1e-12, "random field: module action = explicit index loop")
CHECK_CLOSE(r8(s_const), 23.938133, 1e-12, "quoted S = 23.938133")

example("12.2", "lattice momentum of a plane wave")
k = 2 * math.pi * 3 / 16
wave = np.cos(k * np.arange(16))
s_wave = qfd.phi4_lattice_action(wave, 0.0, 0.0)
phat = 2 * math.sin(k / 2)
print(f"L = 16, k = 2 pi 3/16 = {k:.7f}: S_kin = {s_wave:.7f}, (L/4) phat^2 = {16 / 4 * phat**2:.7f}, "
      f"(L/4) k^2 = {16 / 4 * k**2:.7f}")
CHECK_CLOSE(s_wave, 16 / 4 * phat**2, 1e-12, "kinetic term of cos(kn) = (L/4)(2 sin(k/2))^2")
print("   p/pi    p        phat = 2 sin(p/2)   phat/p")
for frac in (0.05, 0.25, 0.5, 0.75, 1.0):
    p = frac * math.pi
    print(f"   {frac:4.2f}  {p:.5f}   {2 * math.sin(p / 2):.5f}             {2 * math.sin(p / 2) / p:.5f}")
CHECK_CLOSE(2 * math.sin(math.pi / 2) / math.pi, 2 / math.pi, 1e-15, "phat/p = 2/pi at the zone edge")
# the propagator on an 8x8 lattice is the inverse of the action's matrix
G = qfd.lattice_propagator_fourier((8, 8), 0.5)
A = qfd.free_field_kernel((8, 8), 0.5)
print(f"8x8, m = 0.5: G(0) from 1/(phat^2 + m^2) = {G[0, 0]:.8f}, from inverting the action's matrix = "
      f"{np.linalg.inv(A)[0, 0]:.8f}")
CHECK_CLOSE(G[0, 0], np.linalg.inv(A)[0, 0], 1e-12, "momentum-space propagator = inverse kernel")

example("12.3", "the lattice tadpole: a cutoff without perturbation theory")
g0 = tadpole_4d(0.0)
g05 = tadpole_4d(0.25)
g05_sum = qfd.lattice_propagator_fourier((32,) * 4, 0.5)[0, 0, 0, 0]
print(f"G(0) = int_BZ d^4p/(2pi)^4 1/phat^2 = {g0:.8f} / a^2   (sphere |p| < pi/a: 1/16 = 0.0625)")
print(f"m = 0.5: Bessel integral {g05:.10f}, momentum sum on 32^4 {g05_sum:.10f}")
CHECK_CLOSE(g05, g05_sum, 1e-9, "Bessel-integral tadpole = momentum sum on a 32^4 lattice (m = 0.5)")
CHECK_CLOSE(r8(g0), 0.15493339, 1e-8, "massless 4D lattice tadpole 0.15493339 (Watson-type integral)")
fm = {m: (tadpole_4d(m * m) - g0) / (m * m) for m in (1e-3, 1e-4)}
slope = (fm[1e-3] - fm[1e-4]) / (math.log(1e-6) - math.log(1e-8))
print(f"[G(m) - G(0)]/m^2: m = 1e-3: {fm[1e-3]:.6f}, m = 1e-4: {fm[1e-4]:.6f}")
print(f"  slope in ln m^2 = {slope:.7f};  continuum 1/(16 pi^2) = {1 / (16 * math.pi**2):.7f}")
CHECK_CLOSE(slope, 1 / (16 * math.pi**2), 2e-5, "coefficient of m^2 ln m^2 is the universal 1/(16 pi^2)")
CHECK(g0 > 1 / 16, "lattice coefficient of 1/a^2 differs from the sphere's 1/16")

example("12.4", "gauge invariance of the plaquette")
rng = np.random.default_rng(4)
theta = rng.uniform(-math.pi, math.pi, (2, 8, 8))
alpha = rng.uniform(-math.pi, math.pi, (8, 8))
theta_g = theta.copy()
theta_g[0] += alpha - np.roll(alpha, -1, axis=0)
theta_g[1] += alpha - np.roll(alpha, -1, axis=1)
dp = qfd.u1_plaquette_angles(theta_g) - qfd.u1_plaquette_angles(theta)
dlink = np.max(np.abs(np.angle(np.exp(1j * (theta_g - theta)))))
s0, s1 = qfd.u1_wilson_action(theta, 2.0), qfd.u1_wilson_action(theta_g, 2.0)
link_sum0, link_sum1 = np.sum(np.cos(theta)), np.sum(np.cos(theta_g))
print(f"random 8x8 field and random gauge transformation (seed 4):")
print(f"  largest change of a link angle  {dlink:.4f}")
print(f"  largest change of a plaquette   {np.max(np.abs(dp)):.1e}")
print(f"  Wilson action at beta = 2: {s0:.8f} -> {s1:.8f}")
print(f"  sum of cos(link angle): {link_sum0:.4f} -> {link_sum1:.4f}  (not invariant)")
CHECK(np.max(np.abs(dp)) < 1e-13, "plaquette angles unchanged by a gauge transformation")
CHECK_CLOSE(s1, s0, 1e-13, "Wilson action gauge invariant")
CHECK(dlink > 2.5 and abs(link_sum1 - link_sum0) > 1, "individual links change by O(1)")

example("12.5", "Wilson's action for small plaquettes, U(1), SU(2) and SU(3)")
rng = np.random.default_rng(5)
print("  group   eps     1 - Re Tr U_p / N   eps^2 Tr X^2 / (2N)   ratio")
for N in (1, 2, 3):
    if N == 1:
        X = np.array([[1.0]])
    else:
        gens = qfd.sun_generators(N)
        c = rng.normal(0, 1, len(gens))
        X = np.einsum("a,aij->ij", c, gens)
        X /= math.sqrt(2 * np.trace(X @ X).real)  # normalise Tr X^2 = 1/2
    tr2 = np.trace(X @ X).real
    for eps in (0.1, 0.01):
        w, v = np.linalg.eigh(X)
        U = v @ np.diag(np.exp(1j * eps * w)) @ v.conj().T
        lhs = 1 - np.trace(U).real / N
        rhs = eps**2 * tr2 / (2 * N)
        name = "U(1) " if N == 1 else f"SU({N})"
        print(f"  {name}   {eps:<5g}   {lhs:.10e}    {rhs:.10e}      {lhs / rhs:.8f}")
        # independent: the Taylor series 1 - Re Tr e^{i eps X}/N = -(1/N) sum_k (-1)^k eps^2k Tr X^2k/(2k)!
        taylor = -sum((-1) ** kk * eps ** (2 * kk) * np.trace(np.linalg.matrix_power(X, 2 * kk)).real
                      / math.factorial(2 * kk) for kk in range(1, 8)) / N
        CHECK_CLOSE(lhs, taylor, 1e-15, "1 - Re Tr U/N from eigenvalues = Taylor series in eps")
        CHECK(abs(lhs / rhs - 1) < 0.3 * eps**2, "ratio -> 1 with an O(eps^2) correction")

example("12.6", "a field of topological charge q")
print("  L    q   Q measured   S/beta = V(1 - cos(2 pi q/V))   2 pi^2 q^2/V")
for L, q in ((8, 1), (8, 2), (16, 1), (32, 1)):
    th = qfd.u1_charge_q_field(L, q)
    Q = qfd.u1_topological_charge(th)
    s = qfd.u1_wilson_action(th, 1.0)
    V = L * L
    print(f"  {L:2d}   {q}   {Q:+.6f}    {s:.8f}                     {2 * math.pi**2 * q * q / V:.8f}")
    CHECK_CLOSE(Q, q, 1e-10, "charge of u1_charge_q_field is q")
    CHECK_CLOSE(s, V * (1 - math.cos(2 * math.pi * q / V)), 1e-10, "uniform flux: S = beta V (1 - cos 2 pi q/V)")
rng = np.random.default_rng(6)
rand_q = qfd.u1_topological_charge(rng.uniform(-math.pi, math.pi, (200, 2, 8, 8)))
print(f"200 random fields: Q from {rand_q.min():+.0f} to {rand_q.max():+.0f}, "
      f"largest distance from an integer {np.max(np.abs(rand_q - np.rint(rand_q))):.1e}")
CHECK(np.max(np.abs(rand_q - np.rint(rand_q))) < 1e-12, "Q is an integer even for random fields")

# ============================================================================
#  12.2 Two-dimensional compact U(1): an exact solution
# ============================================================================

example("12.7", "counting variables in axial gauge")
print("  lattice            sites  links  tree links  remaining  plaquettes")
for L in (4, 8):
    # open L x L block of plaquettes: (L+1)^2 sites
    sites, links = (L + 1) ** 2, 2 * L * (L + 1)
    tree = sites - 1
    print(f"  {L}x{L} open            {sites:3d}    {links:3d}      {tree:3d}         {links - tree:3d}        {L * L:3d}")
    CHECK(links - tree == L * L, "open lattice: remaining links = plaquettes")
for L in (4, 8):
    sites, links = L * L, 2 * L * L
    tree = sites - 1
    print(f"  {L}x{L} torus           {sites:3d}    {links:3d}      {tree:3d}         {links - tree:3d}        {L * L:3d}"
          f"  (V - 1 + 2 holonomies)")
    CHECK(links - tree == L * L - 1 + 2, "torus: remaining = V - 1 plaquettes + 2 holonomies")
# the map from the remaining links to the plaquettes of an open lattice is unimodular
L = 4
idx_x = {}  # x-links (x, y) with x = 0..L-1, y = 0..L
idx_y = {}  # y-links (x, y) with x = 0..L, y = 0..L-1
for x in range(L):
    for y in range(L + 1):
        idx_x[(x, y)] = len(idx_x)
n_x = len(idx_x)
for x in range(L + 1):
    for y in range(L):
        idx_y[(x, y)] = n_x + len(idx_y)
nl = n_x + len(idx_y)
M = np.zeros((L * L, nl))
for x in range(L):
    for y in range(L):
        r = x * L + y
        M[r, idx_x[(x, y)]] += 1
        M[r, idx_y[(x + 1, y)]] += 1
        M[r, idx_x[(x, y + 1)]] -= 1
        M[r, idx_y[(x, y)]] -= 1
# axial gauge: all y-links = 1 (theta = 0), and the x-links of the row y = 0
keep = [idx_x[(x, y)] for x in range(L) for y in range(1, L + 1)]
det = np.linalg.det(M[:, keep])
print(f"open 4x4: Jacobian of (16 remaining x-links) -> (16 plaquette angles) = {det:+.1f}")
CHECK_CLOSE(abs(det), 1.0, 1e-12, "axial gauge: links -> plaquettes has unit Jacobian")

example("12.8", "the plaquette from Bessel functions")
print("  beta   I1/I0 (module)   ratio of theta integrals   difference")
for b in (1.0, 2.0, 4.0):
    mod = float(qfd.u1_plaquette_exact(b))
    quad = theta_ratio(b)
    print(f"  {b:3.0f}    {mod:.10f}     {quad:.10f}               {abs(mod - quad):.0e}")
    CHECK(abs(mod - quad) < 1e-13, "I1/I0 = ratio of theta integrals to 1e-13")
CHECK_CLOSE(r8(qfd.u1_plaquette_exact(1.0)), 0.44638997, 1e-8, "<cos theta_p>(1) = 0.446390")
CHECK_CLOSE(r8(qfd.u1_plaquette_exact(4.0)), 0.86352261, 1e-8, "<cos theta_p>(4) = 0.863523")

example("12.9", "strong and weak coupling")
print("   beta    exact I1/I0    strong b/2 - b^3/16   weak 1 - 1/2b - 1/8b^2")
rows = []
for b in (0.1, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0):
    ex = float(qfd.u1_plaquette_exact(b))
    st = b / 2 - b**3 / 16
    wk = 1 - 1 / (2 * b) - 1 / (8 * b * b)
    rows.append((b, ex, st, wk))
    print(f"  {b:5.1f}   {ex:.8f}     {st:+.8f}           {wk:+.8f}")
CHECK_CLOSE(rows[0][1] - rows[0][2], 0.1**5 / 96, 2e-10, "strong-coupling remainder ~ beta^5/96 at beta = 0.1")
CHECK_CLOSE(rows[-1][1] - rows[-1][3], -1 / (8 * 32.0**3), 2e-7, "weak-coupling remainder ~ -1/(8 beta^3) at beta = 32")
CHECK(abs(rows[3][1] - rows[3][2]) > 0.1 and abs(rows[3][1] - rows[3][3]) > 0.02,
      "at beta = 2 neither series is good to 2%")

example("12.10", "the area law")
print("  beta   sigma a^2 = -ln(I1/I0)   <W(1x1)>    <W(2x2)>    <W(3x3)>    <W(2x4)>")
for b in (1.0, 2.0, 4.0):
    r = theta_ratio(b)
    sig = float(qfd.u1_string_tension(b))
    print(f"  {b:3.0f}    {sig:.6f}                 {r:.6f}    {r**4:.6f}    {r**9:.3e}   {r**8:.3e}")
    CHECK_CLOSE(sig, -math.log(r), 1e-12, "sigma a^2 = -ln of the theta-integral ratio")
w22 = float(qfd.u1_plaquette_exact(2.0)) ** 4
pot = [-math.log(float(qfd.u1_plaquette_exact(2.0)) ** (R * 6)) / 6 for R in (1, 2, 3, 4)]
print("beta = 2, static potential V(R) = -ln<W(R x 6)>/6 for R = 1..4: "
      + ", ".join(f"{v:.6f}" for v in pot))
CHECK_CLOSE(pot[3] - pot[2], float(qfd.u1_string_tension(2.0)), 1e-12, "V(R+1) - V(R) = sigma a^2: a linear potential")

example("12.11", "finite volume and the character expansion")
print("  V (plaquettes)   <cos theta_p> at beta = 2   minus the infinite-volume value")
inf2 = float(qfd.u1_plaquette_exact(2.0))
for V in (2, 3, 4, 16, 64):
    val = float(qfd.u1_plaquette_exact(2.0, volume=V))
    print(f"  {V:3d}              {val:.10f}               {val - inf2:+.3e}")
print(f"  inf              {inf2:.10f}")
v2_closed = special.iv(1, 4.0) / special.iv(0, 4.0)
num = integrate.dblquad(lambda a, b: math.cos(a) * math.exp(2 * (math.cos(a) + math.cos(b) + math.cos(a + b) - 3)),
                        -math.pi, math.pi, -math.pi, math.pi, epsabs=1e-13, epsrel=1e-12)[0]
den = integrate.dblquad(lambda a, b: math.exp(2 * (math.cos(a) + math.cos(b) + math.cos(a + b) - 3)),
                        -math.pi, math.pi, -math.pi, math.pi, epsabs=1e-13, epsrel=1e-12)[0]
print(f"checks: V = 2 is I1(2 beta)/I0(2 beta) = {v2_closed:.10f}; V = 3 by a double integral = {num / den:.10f}")
CHECK_CLOSE(float(qfd.u1_plaquette_exact(2.0, volume=2)), v2_closed, 1e-12, "V = 2: I1(4)/I0(4)")
CHECK_CLOSE(float(qfd.u1_plaquette_exact(2.0, volume=3)), num / den, 1e-10, "V = 3: double integral over the constraint")
for b in (1.0, 2.0, 4.0):
    dv = abs(float(qfd.u1_plaquette_exact(b, volume=64)) - float(qfd.u1_plaquette_exact(b)))
    CHECK(dv < 1e-5, "finite-volume correction below 1e-5 at V = 64, beta = %g", b)
CHECK_CLOSE(qfd.u1_plaquette_exact(4.0, volume=64), 0.863530, 5e-7, "8x8 torus value at beta = 4: 0.863530")

# ============================================================================
#  12.3 Monte Carlo and honest error bars
# ============================================================================

example("12.12", "the action change of one link")
rng = np.random.default_rng(12)
theta = rng.uniform(-math.pi, math.pi, (2, 8, 8))
beta = 2.0
print("  link        d        Delta S (two plaquettes)   Delta S (whole lattice)")
for mu, x, y, d in ((0, 3, 5, 0.7), (1, 6, 0, -1.2), (0, 0, 0, 1.5)):
    p = qfd.u1_plaquette_angles(theta)
    sign, back = (1.0, -1) if mu == 0 else (-1.0, -2)
    pb = np.roll(p, 1, axis=back)
    local = -beta * (math.cos(p[x, y] + sign * d) - math.cos(p[x, y])
                     + math.cos(pb[x, y] - sign * d) - math.cos(pb[x, y]))
    new = theta.copy()
    new[mu, x, y] += d
    full = qfd.u1_wilson_action(new, beta) - qfd.u1_wilson_action(theta, beta)
    print(f"  mu={mu} ({x},{y})  {d:+.1f}     {local:+.10f}              {full:+.10f}")
    CHECK_CLOSE(local, full, 1e-11, "local Delta S = difference of full Wilson actions")

example("12.13", "four sublattices that share no plaquette")
L = 8
counts = []
for mu in (0, 1):
    for parity in (0, 1):
        touched = np.zeros((L, L), int)
        for x in range(L):
            for y in range(L):
                if (y if mu == 0 else x) % 2 != parity:
                    continue
                touched[x, y] += 1  # the plaquette p(x, y) contains theta_mu(x, y)
                if mu == 0:
                    touched[x, (y - 1) % L] += 1  # ... and p(x, y-1) contains -theta_0(x, y)
                else:
                    touched[(x - 1) % L, y] += 1  # ... and p(x-1, y) contains +theta_1(x, y)
        counts.append((mu, parity, int((touched > 0).sum()), int(touched.max())))
for mu, parity, n, mx in counts:
    kind = "x-links, y" if mu == 0 else "y-links, x"
    print(f"  {kind} {'even' if parity == 0 else 'odd '}: 32 links touch {n} plaquettes, each at most {mx} time(s)")
    CHECK(n == 64 and mx == 1, "each sublattice touches every plaquette exactly once")
odd = np.zeros((7, 7), int)
for x in range(7):
    for y in range(0, 7, 2):
        odd[x, y] += 1
        odd[x, (y - 1) % 7] += 1
print(f"  L = 7, x-links on even y: a plaquette is touched up to {odd.max()} times")
CHECK(odd.max() == 2, "odd L: the even rows wrap onto each other")

example("12.14", "predicting the acceptance rate")
plaq, charge, acc = qfd.u1_metropolis(8, (1.0, 2.0, 4.0), 3000, seed=7)
print("  beta   predicted (independent plaquettes)   measured (8x8, step 1.5)")
for i, b in enumerate((1.0, 2.0, 4.0)):
    pr = acceptance_predicted(b)
    print(f"   {b:.0f}     {pr:.4f}                               {acc[i]:.4f}")
    CHECK(abs(pr - acc[i]) < 2e-3, "measured acceptance within 0.002 of the prediction at beta = %g", b)
CHECK(acc[0] > acc[1] > acc[2], "acceptance falls as beta grows at fixed step")

example("12.15", "tau_int of an AR(1) series and the window")
phi_ar = 0.8
x = ar1_series(phi_ar, 100000, seed=15)
tau_exact = (1 + phi_ar) / (2 * (1 - phi_ar))
print(f"AR(1), phi = {phi_ar}, 1e5 samples (seed 15): exact tau_int = (1 + phi)/(2(1 - phi)) = {tau_exact:.4f}")
print("   W     tau_int(W) measured   truncated exact 1/2 + sum_{t<=W} phi^t")
for W in (2, 5, 10, 27, 100, 1000):
    tw = tau_fixed_window(x, W)
    te = 0.5 + sum(phi_ar**t for t in range(1, W + 1))
    print(f"  {W:4d}   {tw:.4f}                {te:.4f}")
tau_auto = qfd.integrated_autocorrelation_time(x)
print(f"automatic window (c = 6): tau_int = {tau_auto:.4f}")
CHECK(abs(tau_auto - tau_exact) < 0.25, "automatic-window tau_int within 0.25 of the exact 4.5")
CHECK_CLOSE(0.5 + sum(phi_ar**t for t in range(1, 28)), tau_exact - phi_ar**28 / (1 - phi_ar), 1e-12,
            "truncation bias at W = 27 is phi^28/(1 - phi)")

example("12.16", "binning an AR(1) series")
errs = qfd.binning_errors(x)
sigma = math.sqrt(1 / (1 - phi_ar**2))
true_err = sigma * math.sqrt(2 * tau_exact / len(x))
print("  block 2^k:  " + "  ".join(f"{2**j:>7d}" for j in range(len(errs))))
print("  error:      " + "  ".join(f"{e:.5f}" for e in errs))
print(f"naive {errs[0]:.5f} (sigma/sqrt(N) = {sigma / math.sqrt(len(x)):.5f}); "
      f"exact sigma sqrt(2 tau/N) = {true_err:.5f}; plateau/naive = {errs[-1] / errs[0]:.3f}, "
      f"sqrt(2 tau) = {math.sqrt(2 * tau_exact):.3f}")
CHECK(abs(errs[-1] / true_err - 1) < 0.1, "binning plateau within 10% of the exact error")
CHECK(errs[1] < errs[2] < errs[3], "binned error rises while blocks are shorter than tau")

example("12.17", "the 4x4 Ising model at T_c, exactly")
tc = 2 / math.log(1 + math.sqrt(2))
e_ex, m_ex, c_ex = qfd.ising_exact_enumeration(4, tc)
h = 1e-4
e_tm = tc**2 * (ising_transfer_lnz(tc + h) - ising_transfer_lnz(tc - h)) / (2 * h) / 16
h2 = 1e-3
u = lambda T, hh=1e-4: T**2 * (ising_transfer_lnz(T + hh) - ising_transfer_lnz(T - hh)) / (2 * hh) / 16
c_tm = (u(tc + h2) - u(tc - h2)) / (2 * h2)
print(f"T_c = {tc:.6f}: enumeration of 65536 states: <E>/N = {e_ex:.6f}, <|M|>/N = {m_ex:.6f}, C/N = {c_ex:.6f}")
print(f"16x16 transfer matrix: <E>/N = {e_tm:.6f}, C/N = {c_tm:.6f}")
CHECK_CLOSE(e_ex, e_tm, 1e-7, "<E>/N: enumeration = transfer matrix")
CHECK_CLOSE(c_ex, c_tm, 1e-5, "C/N: enumeration = transfer matrix")
CHECK_CLOSE(r8(e_ex), -1.5656238, 1e-7, "quoted <E>/N")

example("12.18", "Metropolis and binning for the 4x4 Ising model")
series = qfd.ising_metropolis(4, tc, 2000, seed=3, chains=16)
ierrs = qfd.binning_errors(series)
itau = qfd.integrated_autocorrelation_time(series)
mean_e = series.mean()
print(f"16 checkerboard chains x 2000 sweeps (seed 3): <E>/N = {mean_e:.5f} +- {ierrs[-1]:.5f}")
print("  error vs block length 1, 2, 4, 8, 16: " + ", ".join(f"{e:.5f}" for e in ierrs))
print(f"  tau_int = {itau:.3f} sweeps; binned/naive = {ierrs[-1] / ierrs[0]:.3f}, sqrt(2 tau_int) = "
      f"{math.sqrt(2 * itau):.3f}; deviation from exact = {(mean_e - e_ex) / ierrs[-1]:+.2f} binned errors")
CHECK(abs(mean_e - e_ex) < 3 * ierrs[-1], "Metropolis within 3 binned errors of the exact energy")
CHECK(abs(ierrs[-1] / ierrs[0] / math.sqrt(2 * itau) - 1) < 0.05, "binned/naive = sqrt(2 tau_int) within 5%")

example("12.19", "compact U(1) on an 8x8 torus")
betas = (1.0, 2.0, 4.0)
print("3000 sweeps after 200 of thermalization, seed 7, step 1.5")
print("  beta   <cos theta_p> MC      exact (V = 64)   I1/I0 (V = inf)")
u1rows = []
for i, b in enumerate(betas):
    e = qfd.binning_errors(plaq[i])
    t = qfd.integrated_autocorrelation_time(plaq[i])
    ex64 = float(qfd.u1_plaquette_exact(b, volume=64))
    exinf = float(qfd.u1_plaquette_exact(b))
    u1rows.append((b, plaq[i].mean(), e, t, ex64))
    print(f"   {b:.0f}     {plaq[i].mean():.5f} +- {e[-1]:.5f}   {ex64:.6f}         {exinf:.6f}")
    CHECK(abs(plaq[i].mean() - ex64) < 3 * e[-1], "MC within 3 binned errors of the exact plaquette, beta = %g", b)
    CHECK(abs(theta_ratio(b) - exinf) < 1e-12 and abs(ex64 - exinf) < 1e-5, "exact column checked by quadrature")

example("12.20", "reading the error bars")
print("  beta   naive err   binned err   binned/naive   tau_int   sqrt(2 tau_int)   (MC - exact)/binned err")
for b, m, e, t, ex in u1rows:
    print(f"   {b:.0f}     {e[0]:.5f}     {e[-1]:.5f}      {e[-1] / e[0]:.3f}          {t:.2f}      {math.sqrt(2 * t):.3f}"
          f"             {(m - ex) / e[-1]:+.2f}")
    CHECK(abs(e[-1] / e[0] / math.sqrt(2 * t) - 1) < 0.12, "binned/naive within 12%% of sqrt(2 tau), beta = %g", b)
    CHECK(abs(m - ex) < 1.3 * e[-1], "deviation below 1.3 binned errors, beta = %g", b)
print("  blocks of beta = 4: " + ", ".join(f"{v:.5f}" for v in u1rows[2][2]))
CHECK(all(abs(m - ex) < 0.2 * e[-1] for b, m, e, t, ex in u1rows[:2]), "beta = 1, 2 within 0.2 binned errors")

example("12.21", "the exact distribution of the topological charge")
print("  beta   P(0)      P(+-1)    P(+-2)    P(+-3)     <Q^2> (k integral)  <Q^2> (series)  V/(4 pi^2 beta)")
q2ex = {}
for b in betas:
    pq = charge_distribution_k(b, 64)
    q2k = 2 * sum(q * q * pq[q] for q in range(1, len(pq)))
    q2s = q2_exact_series(b, 64)
    q2ex[b] = q2s
    print(f"   {b:.0f}     {pq[0]:.5f}   {pq[1]:.5f}   {pq[2]:.5f}   {pq[3]:.2e}   {q2k:.6f}            "
          f"{q2s:.6f}        {64 / (4 * math.pi**2 * b):.6f}")
    CHECK(abs(q2k - q2s) < 1e-5 * max(1, q2s), "<Q^2>: Fourier integral = derivative series, beta = %g", b)
    CHECK(abs(pq[0] + 2 * pq[1:].sum() - 1) < 1e-12, "P(Q) normalised")
CHECK(q2ex[1.0] > q2ex[2.0] > q2ex[4.0], "<Q^2> falls with beta")

example("12.22", "topology in the short and the long run")
tq = [qfd.integrated_autocorrelation_time(charge[i] ** 2) for i in range(3)]
tp = [qfd.integrated_autocorrelation_time(plaq[i]) for i in range(3)]
print("3000-sweep run (seed 7):")
print("  beta   changes of Q   tau_int(Q^2)   tau_int(plaquette)   <Q^2> MC   <Q^2> exact")
for i, b in enumerate(betas):
    nch = int(np.sum(charge[i][1:] != charge[i][:-1]))
    print(f"   {b:.0f}     {nch:5d}          {tq[i]:5.1f}          {tp[i]:.2f}                {np.mean(charge[i] ** 2):.3f}"
          f"      {q2ex[b]:.3f}")
print(f"  Q visited at beta = 4: {charge[2].min()}..{charge[2].max()}")
CHECK(tq[0] < tq[1] < tq[2] and tq[2] > 10 * tq[0], "tau of Q^2 rises tenfold from beta = 1 to 4")
CHECK(tq[2] > 10 * tp[2], "at beta = 4 the charge is ten times slower than the plaquette")
CHECK(abs(np.mean(charge[2] ** 2) - q2ex[4.0]) > 0.2, "short run: <Q^2> at beta = 4 badly off")
rel_err_short = math.sqrt(2 * (2 * math.ceil(6 * tq[2]) + 1) / charge[2].size)  # Madras-Sokal error / tau
CHECK(0.4 < rel_err_short < 0.6, "short run: the error of tau_int(Q^2) is about half its size")
p_long, q_long, _ = qfd.u1_metropolis(8, (4.0,), 15000, seed=7)
q2l = q_long[0] ** 2
tl = qfd.integrated_autocorrelation_time(q2l)
err_l = np.std(q2l, ddof=1) * math.sqrt(2 * tl / len(q2l))
nchl = int(np.sum(q_long[0][1:] != q_long[0][:-1]))
print(f"15000-sweep run at beta = 4 (seed 7): {nchl} changes of Q, tau_int(Q^2) = {tl:.1f}, "
      f"<Q^2> = {q2l.mean():.3f} +- {err_l:.3f} (exact {q2ex[4.0]:.3f})")
CHECK(abs(q2l.mean() - q2ex[4.0]) < 2 * err_l, "long run: <Q^2> within 2 errors of the exact value")

# ============================================================================
#  12.4 The continuum limit and lattice fermions
# ============================================================================

example("12.23", "the string tension towards the continuum")
print("   beta   sigma a^2        sigma/g^2 = beta sigma a^2   beta (sigma/g^2 - 1/2)")
sg = {}
for b in (1.0, 4.0, 16.0, 64.0, 256.0):
    s = float(qfd.u1_string_tension(b))
    sg[b] = b * s
    print(f"  {b:5.0f}   {s:.6e}     {b * s:.6f}                     {b * (b * s - 0.5):.5f}")
    CHECK_CLOSE(s, -math.log(special.iv(1, b) / special.iv(0, b)), 1e-12, "sigma a^2 from scipy's I_n directly")
CHECK_CLOSE(r8(sg[256.0]), 0.5, 1e-3, "sigma/g^2 -> 1/2 at beta = 256")
CHECK_CLOSE(r8(256 * (sg[256.0] - 0.5)), 0.25, 2e-3, "beta (sigma/g^2 - 1/2) -> 1/4")

example("12.24", "the O(a^2) correction and extrapolation")
series3 = lambda b: 0.5 + 1 / (4 * b) + 11 / (48 * b * b)
print("   beta   sigma/g^2 exact   1/2 + 1/(4 beta) + 11/(48 beta^2)   difference")
for b in (16.0, 64.0, 256.0):
    print(f"  {b:5.0f}   {sg[b]:.9f}       {series3(b):.9f}                       {sg[b] - series3(b):+.2e}")
CHECK(abs(sg[256.0] - series3(256.0)) < 3e-8, "three-term series at beta = 256 to 3e-8")
CHECK_CLOSE((sg[64.0] - series3(64.0)) / (sg[256.0] - series3(256.0)), 64.0, 0.05,
            "remainder falls like 1/beta^3: ratio 4^3 between beta = 64 and 256")
rich = (4 * sg[256.0] - sg[64.0]) / 3
print(f"Richardson from beta = 64 and 256 (error ~ 1/beta): {rich:.6f}; from beta = 256 alone: {sg[256.0]:.6f}")
CHECK(abs(rich - 0.5) < 2e-5 and abs(rich - 0.5) < abs(sg[256.0] - 0.5) / 50, "extrapolation 50x closer to 1/2")

example("12.25", "the lattice spacing of SU(3) from asymptotic freedom")
b0 = float(qfd.qcd_beta0(0, 3))
print(f"pure SU(3): beta_0 = {b0:g}, beta = 6/g^2, a Lambda = exp(-4 pi^2 beta/(3 beta_0)) (one loop)")
print("   beta   g^2      a Lambda")
for b in (5.7, 6.0, 6.3):
    al = math.exp(-4 * math.pi**2 * b / (3 * b0))
    g2 = 6 / b
    CHECK_CLOSE(al, math.exp(-8 * math.pi**2 / (b0 * g2)), 1e-12, "a Lambda = exp(-8 pi^2/(beta_0 g^2)) with mu = 1/a")
    print(f"   {b:.1f}   {g2:.4f}   {al:.4e}")
db = 3 * b0 * math.log(2) / (4 * math.pi**2)
print(f"halving a needs Delta beta = 3 beta_0 ln 2/(4 pi^2) = {db:.4f}")
print(f"cost of halving a at fixed physical volume in d = 4 with z = 2: 2^4 x 2^2 = {2**4 * 2**2}")
CHECK_CLOSE(math.exp(-4 * math.pi**2 * (6.0 + db) / 33) / math.exp(-4 * math.pi**2 * 6.0 / 33), 0.5, 1e-12,
            "Delta beta halves a Lambda")
CHECK(b0 == 11.0, "beta_0 = 11 for pure SU(3)")

example("12.26", "counting naive fermion doublers")
zm = [qfd.naive_fermion_zero_modes(d) for d in (1, 2, 3, 4)]
print(f"zeros of sum_mu sin^2 p_mu in the Brillouin zone, d = 1..4: {zm}")
print("   p/pi    sin p      p        (1D naive dispersion against the continuum)")
for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
    print(f"   {frac:4.2f}   {math.sin(frac * math.pi):+.5f}   {frac * math.pi:.5f}")
CHECK(zm == [2 ** d for d in (1, 2, 3, 4)], "naive fermions: 2^d species")
CHECK(qfd.naive_fermion_zero_modes(2, n=16) == 4, "count independent of the momentum grid")

example("12.27", "Wilson fermion masses")
for r in (1.0, 0.5):
    wm = qfd.wilson_doubler_masses(4, r=r)
    print(f"d = 4, r = {r:g}: mass (1/a) -> multiplicity: " + ", ".join(f"{m:g}: {n}" for m, n in wm.items()))
    CHECK(wm == {2 * r * k: comb(4, k) for k in range(5)}, "masses 2rk with multiplicity C(4, k)")
p = np.linspace(-math.pi, math.pi, 2001)
naive = np.abs(np.sin(p))
wil = np.sqrt(np.sin(p) ** 2 + (1 - np.cos(p)) ** 2)
print(f"1D, r = 1: |D(p)| at p = pi: naive {naive[-1]:.1e}, Wilson {wil[-1]:.6f}; zeros of the Wilson |D| on the grid: "
      f"{int(np.sum(wil < 1e-12))}")
CHECK_CLOSE(wil[-1], 2.0, 1e-12, "Wilson doubler at p = pi has |D| = 2r")
CHECK(int(np.sum(wil < 1e-12)) == 1, "Wilson: one zero, at p = 0")

example("12.28", "chiralities of the doublers and the overlap operator")
for d in (1, 2, 3, 4):
    chir = [(-1) ** sum(c) for c in np.ndindex(*([2] * d))]
    print(f"d = {d}: chiralities (-1)^n_pi summed over the {2**d} corners = {sum(chir)}")
    CHECK(sum(chir) == 0, "doubler chiralities cancel")
sx = np.array([[0, 1], [1, 0]], complex)
sy = np.array([[0, -1j], [1j, 0]])
g5 = np.diag([1.0, -1.0]).astype(complex)
I2 = np.eye(2)


def d_wilson(pp, r=1.0):
    return 1j * (sx * math.sin(pp[0]) + sy * math.sin(pp[1])) + r * sum(1 - math.cos(q) for q in pp) * I2


def d_overlap(pp):
    X = d_wilson(pp) - I2
    w, v = np.linalg.eigh(X.conj().T @ X)
    return I2 + X @ (v @ np.diag(w ** -0.5) @ v.conj().T)


rng = np.random.default_rng(28)
gw = circ = anti_w = 0.0
for _ in range(500):
    pp = rng.uniform(-math.pi, math.pi, 2)
    D = d_overlap(pp)
    gw = max(gw, np.abs(g5 @ D + D @ g5 - D @ g5 @ D).max())
    circ = max(circ, np.abs(np.abs(np.linalg.eigvals(D) - 1) - 1).max())
    anti_w = max(anti_w, np.abs(g5 @ d_wilson(pp) + d_wilson(pp) @ g5).max())
print("2D free overlap operator D = 1 + X (X^+ X)^(-1/2), X = D_Wilson - 1, at 500 random momenta (seed 28):")
print(f"  max |g5 D + D g5 - D g5 D| = {gw:.1e};  eigenvalues on the circle |lambda - 1| = 1 to {circ:.1e}")
print(f"  Wilson operator: max |g5 D_W + D_W g5| = {anti_w:.3f} (chiral symmetry broken)")
for pp in ((0.0, 0.0), (math.pi, 0.0), (0.0, math.pi), (math.pi, math.pi)):
    ev = np.linalg.eigvals(d_overlap(pp))
    print(f"  p = ({pp[0] / math.pi:.0f}, {pp[1] / math.pi:.0f}) pi: overlap eigenvalues {ev[0].real:.6f}, {ev[1].real:.6f}")
    CHECK_CLOSE(abs(ev[0]), 0.0 if pp == (0.0, 0.0) else 2.0, 1e-12, "overlap: 0 at p = 0, 2 at the doublers")
small = np.linalg.eigvals(d_overlap((0.01, 0.0)))
print(f"  p = (0.01, 0): eigenvalues {small[0]:.6f}, {small[1]:.6f}  (continuum +-i p)")
CHECK(gw < 1e-13 and circ < 1e-13, "overlap obeys Ginsparg-Wilson and lies on the circle")
CHECK(anti_w > 1, "Wilson operator anticommutes with g5 only at r = 0")
CHECK_CLOSE(abs(small[0].imag), 0.01, 1e-5, "overlap is i gamma.p at small p")

# ============================================================================
#  Exercise answers
# ============================================================================
print("\n--- Exercise answers")
# Ex 12.2: lattice energy of a zero-momentum free particle, m = 0.5
e0 = 2 * math.asinh(0.5 / 2)
print(f"Ex 12.2: E(p = 0) = 2 arcsinh(m/2) = {e0:.6f} at m = 0.5")
CHECK_CLOSE(e0, float(qfd.lattice_mass(0.5, 1.0)), 1e-15, "Ex 12.2 matches Chapter 2's lattice mass")
CHECK_CLOSE(math.cosh(e0), 1 + 0.25 / 2, 1e-14, "Ex 12.2 cosh E = 1 + m^2/2")
# Ex 12.4: action of the charge-1 field on 8x8 at beta = 4
s1 = qfd.u1_wilson_action(qfd.u1_charge_q_field(8, 1), 4.0)
print(f"Ex 12.4: S(Q = 1, 8x8, beta = 4) = {s1:.6f}, continuum 2 pi^2 beta/V = {2 * math.pi**2 * 4 / 64:.6f}")
CHECK_CLOSE(s1, 256 * (1 - math.cos(2 * math.pi / 64)), 1e-12, "Ex 12.4 S = beta V (1 - cos 2 pi/V)")
# Ex 12.5: strong coupling
small_b = float(qfd.u1_plaquette_exact(0.01))
print(f"Ex 12.5: I1/I0 at beta = 0.01: {small_b:.10f}")
CHECK_CLOSE(small_b, 0.0049999375, 2e-12, "Ex 12.5 beta/2 - beta^3/16 = 0.0049999375")
# Ex 12.6: weak coupling
big = float(qfd.u1_plaquette_exact(100.0))
print(f"Ex 12.6: 1 - <cos theta_p> at beta = 100: {1 - big:.8e}, 1/(2 beta) + 1/(8 beta^2) = {1 / 200 + 1 / 80000:.8e}")
CHECK_CLOSE(1 - big, 1 / 200 + 1 / 80000, 2e-7, "Ex 12.6 weak-coupling expansion")
th2 = integrate.quad(lambda t: t * t * math.exp(100 * (math.cos(t) - 1)), -math.pi, math.pi)[0] / \
    integrate.quad(lambda t: math.exp(100 * (math.cos(t) - 1)), -math.pi, math.pi)[0]
CHECK_CLOSE(th2 / 2, 1 / 200 + 1 / (4 * 100.0**2), 1e-6, "Ex 12.6 <theta^2>/2 = 1/(2 beta) + 1/(4 beta^2)")
# Ex 12.7: charge-2 Wilson loop, Casimir scaling
for b in (2.0, 64.0):
    s1b = -math.log(theta_ratio(b, 1))
    s2b = -math.log(theta_ratio(b, 2))
    print(f"Ex 12.7: beta = {b:g}: sigma_1 a^2 = {s1b:.6f}, sigma_2 a^2 = {s2b:.6f}, ratio {s2b / s1b:.4f}")
    CHECK_CLOSE(s2b, -math.log(special.iv(2, b) / special.iv(0, b)), 1e-11, "Ex 12.7 sigma_2 = -ln(I2/I0)")
CHECK(abs(-math.log(theta_ratio(64.0, 2)) / -math.log(theta_ratio(64.0, 1)) - 4) < 0.05, "Ex 12.7 ratio -> 4")
# Ex 12.8: the 2x2 loop at beta = 2
print(f"Ex 12.8: <W(2x2)> at beta = 2 = {w22:.6f}, sigma a^2 = -ln<W>/4 = {-math.log(w22) / 4:.6f}")
CHECK_CLOSE(w22, theta_ratio(2.0) ** 4, 1e-12, "Ex 12.8 <W(2x2)> = (theta-integral ratio)^4")
CHECK_CLOSE(w22, 0.237061, 5e-7, "Ex 12.8 quoted 0.237061")
CHECK_CLOSE(-math.log(w22) / 4, 0.359859, 5e-7, "Ex 12.8 quoted 0.359859")
# Ex 12.11: acceptance against the step at beta = 2
a05, api = acceptance_predicted(2.0, step=0.5), acceptance_predicted(2.0, step=math.pi)
print(f"Ex 12.11: predicted acceptance at beta = 2: step 0.5: {a05:.4f}, step pi: {api:.4f}")
pl_s, _, acc_s = qfd.u1_metropolis(8, (2.0,), 400, seed=115, step=0.5, therm=100)
CHECK(abs(acc_s[0] - a05) < 5e-3, "Ex 12.11 short run at step 0.5 confirms the prediction")
CHECK(a05 > 0.8 and api < 0.45, "Ex 12.11 small steps accepted, large steps rejected")
# Ex 12.13: sweeps for an error of 1e-4 on the Ising energy
sig_e = ierrs[0] * math.sqrt(series.size)
n_need = 2 * itau * sig_e**2 / 1e-8
print(f"Ex 12.13: sigma(E/N) = {sig_e:.4f}; for an error of 1e-4: N = 2 tau sigma^2/1e-8 = {n_need:.3e} sweeps")
CHECK_CLOSE(sig_e, np.std(series, ddof=1), 1e-12, "Ex 12.13 sigma from the naive error")
# Ex 12.14: Gaussian estimate of <Q^2> at beta = 4
gauss = 64 / (4 * math.pi**2 * 4)
th2_4 = integrate.quad(lambda t: t * t * math.exp(4 * (math.cos(t) - 1)), -math.pi, math.pi)[0] / \
    integrate.quad(lambda t: math.exp(4 * (math.cos(t) - 1)), -math.pi, math.pi)[0]
print(f"Ex 12.14: V/(4 pi^2 beta) = {gauss:.4f}; with the exact <theta^2> = {th2_4:.4f}: V <theta^2>/(4 pi^2) = "
      f"{64 * th2_4 / (4 * math.pi**2):.4f}; exact <Q^2> = {q2ex[4.0]:.4f}")
CHECK(abs(64 * th2_4 / (4 * math.pi**2) - q2ex[4.0]) < 0.01, "Ex 12.14 Gaussian with exact <theta^2> within 0.01")
# Ex 12.15: sweeps for a 5% error on <Q^2> at beta = 4
var_q2 = np.var(q2l, ddof=1)
n_q = 2 * tl * var_q2 / (0.05 * q2ex[4.0]) ** 2
print(f"Ex 12.15: Var(Q^2) = {var_q2:.3f}, tau = {tl:.1f}: N = 2 tau Var/(0.05 <Q^2>)^2 = {n_q:.2e} sweeps")
CHECK(2e4 < n_q < 2e5, "Ex 12.15 a few times 1e4 sweeps")
# Ex 12.16: the three-term series of beta sigma a^2
CHECK_CLOSE(sg[256.0], series3(256.0), 3e-8, "Ex 12.16 1/2 + 1/(4b) + 11/(48 b^2)")
# Ex 12.17: SU(2)
b0_2 = float(qfd.qcd_beta0(0, 2))
db2 = 2 * b0_2 * math.log(2) / (4 * math.pi**2)
print(f"Ex 12.17: SU(2): beta_0 = {b0_2:.4f}, Delta beta to halve a = {db2:.4f}")
CHECK_CLOSE(b0_2, 22 / 3, 1e-14, "Ex 12.17 beta_0 = 22/3")
# Ex 12.18: multiplicities sum to 2^d
for d in (1, 2, 3, 4, 5):
    CHECK(sum(qfd.wilson_doubler_masses(d).values()) == 2**d, "Ex 12.18 multiplicities sum to 2^%d", d)
# Ex 12.19: a negative bare mass makes doublers light
wm2 = qfd.wilson_doubler_masses(2, m=-2.0)
print(f"Ex 12.19: d = 2, r = 1, m = -2: {wm2}")
CHECK(wm2 == {-2.0: 1, 0.0: 2, 2.0: 1}, "Ex 12.19 at m = -2r the two n_pi = 1 species are massless")

sys.exit(book_finish(12))
