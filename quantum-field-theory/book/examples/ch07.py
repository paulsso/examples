"""ch07.py - the worked examples of Chapter 7, The Dirac Field.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form, a hand computation, a second method or a
counting argument. Natural units hbar = c = 1, metric (+, -, -, -), Dirac
representation unless stated, gamma5 = i g^0 g^1 g^2 g^3, eps^{0123} = +1,
spinors normalized to ubar u = 2m, vbar v = -2m. Momenta and masses in GeV.
"""

import math, sys
import itertools
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qft

G = qft.METRIC                                  # g^{mu nu} = g_{mu nu} numerically
GAM = qft.dirac_gamma_matrices()
GAMW = qft.dirac_gamma_matrices("weyl")
G5 = qft.dirac_gamma5()
G5W = qft.dirac_gamma5("weyl")
I4 = np.eye(4)
SIGMA4 = [np.kron(np.eye(2), s) for s in qft.PAULI]     # Sigma_i = diag(sigma_i, sigma_i)
ALPHAS = [GAM[0] @ GAM[i] for i in (1, 2, 3)]
PL, PR = (I4 - G5) / 2, (I4 + G5) / 2

M = 0.8
P3 = np.array([0.3, -0.7, 1.1])
E = math.sqrt(M * M + P3 @ P3)
P = np.r_[E, P3]


def tiny(x, floor=1e-13):
    """A round-off-sized deviation, printed without platform-dependent digits."""
    return f"< {floor:.0e}" if x < floor else f"{x:.1e}"


def mdev(a, b=0.0):
    return float(np.abs(np.asarray(a) - b).max())


def levi_civita(idx):
    """eps^{mu nu rho sigma}, eps^{0123} = +1, by counting inversions."""
    if len(set(idx)) < 4:
        return 0
    inv = sum(1 for i in range(4) for j in range(i + 1, 4) if idx[i] > idx[j])
    return -1 if inv % 2 else 1


def mdot(a, b):
    return a[0] * b[0] - a[1:] @ b[1:]


def lower(p):
    return G @ p


def omega_boost_x(eta):
    w = np.zeros((4, 4))
    w[0, 1], w[1, 0] = eta, -eta
    return w


def omega_rot_z(theta):
    w = np.zeros((4, 4))
    w[1, 2], w[2, 1] = theta, -theta
    return w


def bar(psi):
    return qft.dirac_bar(psi)


def u(p3, s, m=M):
    return qft.dirac_spinor_u(p3, m, s)


def v(p3, s, m=M):
    return qft.dirac_spinor_v(p3, m, s)


# ===========================================================================
example("7.1", "The Clifford algebra in two representations")
for rep in ("dirac", "weyl"):
    g = qft.dirac_gamma_matrices(rep)
    dev = max(mdev(qft.anticommutator(g[a], g[b]), 2 * G[a, b] * I4) for a in range(4) for b in range(4))
    herm0 = mdev(g[0], g[0].conj().T)
    antih = max(mdev(g[i], -g[i].conj().T) for i in (1, 2, 3))
    print(f"{rep:5}: 16 anticommutators, max |{{g^mu, g^nu}} - 2 g^mu nu| = {tiny(dev)}; "
          f"g^0 Hermitian, g^i anti-Hermitian: {herm0 < 1e-15 and antih < 1e-15}")
    CHECK(dev < 1e-14, "%s Clifford algebra", rep)
    CHECK(herm0 < 1e-15 and antih < 1e-15, "%s hermiticity", rep)
diag = [GAM[a] @ GAM[a] for a in range(4)]
print("(g^0)^2, (g^1)^2, (g^2)^2, (g^3)^2 = " + ", ".join(f"{np.trace(d).real / 4:+.0f}" for d in diag) + " (x 1)")
for a in range(4):
    CHECK(mdev(diag[a], G[a, a] * I4) < 1e-15, "(g^mu)^2 = g^{mu mu}")
# the Dirac -> Weyl change of basis U = [[1, -1], [1, 1]]/sqrt2
U = np.block([[np.eye(2), -np.eye(2)], [np.eye(2), np.eye(2)]]) / math.sqrt(2)
udev = max(mdev(U @ GAM[a] @ U.conj().T, GAMW[a]) for a in range(4))
print(f"U = [[1, -1], [1, 1]]/sqrt2 maps the Dirac gammas to the Weyl gammas: max dev {tiny(udev)}")
CHECK(udev < 1e-14, "unitary map Dirac -> Weyl")

# ===========================================================================
example("7.2", "gamma5 and the chiral projectors")
for rep, g5, g in (("dirac", G5, GAM), ("weyl", G5W, GAMW)):
    anti = max(mdev(qft.anticommutator(g5, g[a])) for a in range(4))
    print(f"{rep:5}: g5 Hermitian {mdev(g5, g5.conj().T) < 1e-15}, g5^2 = 1 {mdev(g5 @ g5, I4) < 1e-15}, "
          f"max |{{g5, g^mu}}| = {tiny(anti)}, Tr g5 = {abs(np.trace(g5)):.0f}")
    CHECK(mdev(g5, g5.conj().T) < 1e-15 and mdev(g5 @ g5, I4) < 1e-15 and anti < 1e-15, "g5 properties %s", rep)
    CHECK(abs(np.trace(g5)) < 1e-15, "Tr g5 = 0")
print("g5 (Dirac) = [[0, 1], [1, 0]]:", mdev(G5, np.block([[np.zeros((2, 2)), np.eye(2)], [np.eye(2), np.zeros((2, 2))]])) < 1e-15,
      "  g5 (Weyl) = diag" + str(tuple(int(x) for x in np.diag(G5W).real)))
CHECK(mdev(G5W, np.diag([-1, -1, 1, 1])) < 1e-15, "Weyl g5 = diag(-1,-1,1,1)")
pl, pr = PL, PR
print(f"P_L = (1 - g5)/2, P_R = (1 + g5)/2: P_L^2 = P_L {mdev(pl @ pl, pl) < 1e-15}, P_R^2 = P_R {mdev(pr @ pr, pr) < 1e-15}, "
      f"P_L P_R = 0 {mdev(pl @ pr) < 1e-15}, P_L + P_R = 1 {mdev(pl + pr, I4) < 1e-15}, rank {np.trace(pl).real:.0f} + {np.trace(pr).real:.0f}")
CHECK(mdev(pl @ pl, pl) < 1e-15 and mdev(pr @ pr, pr) < 1e-15 and mdev(pl @ pr) < 1e-15, "projectors")
CHECK(abs(np.trace(pl) - 2) < 1e-15 and abs(np.trace(pr) - 2) < 1e-15, "each projector has rank 2")
flip = max(mdev(PL @ GAM[a], GAM[a] @ PR) for a in range(4))
print(f"P_L g^mu = g^mu P_R for all mu: max dev {tiny(flip)}")
CHECK(flip < 1e-15, "P_L g^mu = g^mu P_R")

# ===========================================================================
example("7.3", "Slashed vectors")
ps = qft.feynman_slash(P)
print(f"p = (E, 0.3, -0.7, 1.1) GeV, m = 0.8 GeV, E = sqrt(m^2 + p^2) = {E:.6f} GeV")
print(f"pslash pslash = {np.trace(ps @ ps).real / 4:.6f} x 1 (max off-identity {tiny(mdev(ps @ ps, (ps @ ps)[0, 0] * I4))}); p.p = m^2 = {mdot(P, P):.6f}")
CHECK_CLOSE(E, math.sqrt(0.64 + 0.09 + 0.49 + 1.21), 1e-15, "E = sqrt(2.43)")
CHECK(mdev(ps @ ps, M * M * I4) < 1e-13, "pslash^2 = m^2")
q = np.array([2.0, 0.4, 0.1, -1.3])
qs = qft.feynman_slash(q)
print(f"q = (2, 0.4, 0.1, -1.3): pslash qslash + qslash pslash = 2 p.q x 1 with p.q = {mdot(P, q):.6f}: "
      f"{mdev(ps @ qs + qs @ ps, 2 * mdot(P, q) * I4) < 1e-13}")
CHECK(mdev(ps @ qs + qs @ ps, 2 * mdot(P, q) * I4) < 1e-13, "{pslash, qslash} = 2 p.q")
CHECK_CLOSE(mdot(P, q), 2 * E + 1.38, 1e-14, "p.q by hand")
herm = max(mdev(GAM[a].conj().T, GAM[0] @ GAM[a] @ GAM[0]) for a in range(4))
print(f"g^mu^dag = g^0 g^mu g^0: max dev {tiny(herm)};  pslash^dag = g^0 pslash g^0: {mdev(ps.conj().T, GAM[0] @ ps @ GAM[0]) < 1e-14}")
CHECK(herm < 1e-15, "g^mu dag = g0 g^mu g0")

# ===========================================================================
example("7.4", "The generators S^{mu nu} obey the Lorentz algebra")
S = qft.spinor_lorentz_generators()
dev = 0.0
for a, b, c, d in itertools.product(range(4), repeat=4):
    lhs = qft.commutator(S[a, b], S[c, d])
    rhs = 1j * (G[b, c] * S[a, d] - G[a, c] * S[b, d] - G[b, d] * S[a, c] + G[a, d] * S[b, c])
    dev = max(dev, mdev(lhs, rhs))
print(f"[S^mn, S^rs] = i(g^nr S^ms - g^mr S^ns - g^ns S^mr + g^ms S^nr): 256 combinations, max dev {tiny(dev)}")
CHECK(dev < 1e-14, "Lorentz algebra")
rot = mdev(S[1, 2], SIGMA4[2] / 2) + mdev(S[2, 3], SIGMA4[0] / 2) + mdev(S[3, 1], SIGMA4[1] / 2)
boost = max(mdev(S[0, i], 0.5j * ALPHAS[i - 1]) for i in (1, 2, 3))
print(f"S^12, S^23, S^31 = Sigma_z/2, Sigma_x/2, Sigma_y/2: {rot < 1e-15};  S^0i = (i/2) alpha_i: {boost < 1e-15}")
CHECK(rot < 1e-15 and boost < 1e-15, "rotation and boost generators")
hr = max(mdev(S[i, j], S[i, j].conj().T) for i in (1, 2, 3) for j in (1, 2, 3))
ab = max(mdev(S[0, i], -S[0, i].conj().T) for i in (1, 2, 3))
print(f"S^ij Hermitian (max dev {tiny(hr)}), S^0i anti-Hermitian (max dev {tiny(ab)})")
CHECK(hr < 1e-15 and ab < 1e-15, "hermiticity of generators")
# [gamma^mu, S^{rho sigma}] = (J^{rho sigma})^mu_nu gamma^nu, (J^{rs})^mu_nu = i(g^{r mu} delta^s_nu - g^{s mu} delta^r_nu)
dev = 0.0
for r, s, mu in itertools.product(range(4), repeat=3):
    rhs = sum(1j * (G[r, mu] * (s == nu) - G[s, mu] * (r == nu)) * GAM[nu] for nu in range(4))
    dev = max(dev, mdev(qft.commutator(GAM[mu], S[r, s]), rhs))
print(f"[g^mu, S^rs] = (J^rs)^mu_nu g^nu (64 combinations): max dev {tiny(dev)}")
CHECK(dev < 1e-14, "gamma is a vector operator")

# ===========================================================================
example("7.5", "A boost of rapidity 0.7: covariance and the boosted spinor")
eta = 0.7
SB = qft.spinor_transformation(omega_boost_x(eta))
lam = np.eye(4)
lam[0, 0] = lam[1, 1] = math.cosh(eta)
lam[0, 1] = lam[1, 0] = math.sinh(eta)
SBi = np.linalg.inv(SB)
cov = max(mdev(SBi @ GAM[a] @ SB, sum(lam[a, b] * GAM[b] for b in range(4))) for a in range(4))
print(f"Lambda (closed form): cosh 0.7 = {math.cosh(eta):.6f}, sinh 0.7 = {math.sinh(eta):.6f}; "
      f"exp(omega) agrees: {mdev(qft.vector_transformation(omega_boost_x(eta)), lam) < 1e-14}")
print(f"max |S^-1 g^mu S - Lambda^mu_nu g^nu| = {tiny(cov)}")
CHECK(mdev(qft.vector_transformation(omega_boost_x(eta)), lam) < 1e-14, "vector boost closed form")
CHECK(cov < 1e-14, "S^-1 gamma S = Lambda gamma")
pb = lam @ np.array([M, 0, 0, 0])
print(f"rest momentum boosted: p = ({pb[0]:.6f}, {pb[1]:.6f}, 0, 0) = m(cosh, sinh)")
worst = max(mdev(SB @ u(np.zeros(3), s), u(pb[1:], s)) for s in (0, 1))
print(f"max |S u(rest, s) - u(Lambda p, s)| over both spins = {tiny(worst)}")
CHECK(worst < 1e-14, "boosted rest spinor = u(Lambda p)")
CHECK_CLOSE(pb[1], M * math.sinh(eta), 1e-15, "boosted momentum")
closed = math.cosh(eta / 2) * I4 + math.sinh(eta / 2) * ALPHAS[0]
print(f"S = cosh(eta/2) + alpha_x sinh(eta/2): {mdev(SB, closed) < 1e-14}")
CHECK(mdev(SB, closed) < 1e-14, "closed form of the spinor boost")

# ===========================================================================
example("7.6", "Not unitary, yet psibar psi is invariant")
sds = SB.conj().T @ SB
nonu = mdev(sds, I4)
print(f"max |S^dag S - 1| = {nonu:.10f};  sinh 0.7 = {math.sinh(eta):.10f}")
CHECK_CLOSE(nonu, math.sinh(eta), 1e-12, "max |S^dag S - 1| = sinh eta")
CHECK(mdev(sds, math.cosh(eta) * I4 + math.sinh(eta) * ALPHAS[0]) < 1e-13, "S^dag S = cosh + alpha sinh")
adj = mdev(SB.conj().T @ GAM[0] @ SB, GAM[0])
print(f"max |S^dag g^0 S - g^0| = {tiny(adj)}")
CHECK(adj < 1e-14, "S^dag g0 S = g0")
u0 = u(np.zeros(3), 0)
ub = SB @ u0
print(f"rest spinor: ubar u = {(bar(u0) @ u0).real:.6f}, u^dag u = {(u0.conj() @ u0).real:.6f}")
print(f"boosted:     ubar u = {(bar(ub) @ ub).real:.6f}, u^dag u = {(ub.conj() @ ub).real:.6f} "
      f"= 2m cosh 0.7 = {2 * M * math.cosh(eta):.6f}")
CHECK_CLOSE((bar(ub) @ ub).real, 2 * M, 1e-13, "ubar u invariant")
CHECK_CLOSE((ub.conj() @ ub).real, 2 * M * math.cosh(eta), 1e-13, "u^dag u = 2E")

# ===========================================================================
example("7.7", "A spinor needs 4 pi")
print("  theta/pi   S_11 (spinor)          Lambda^1_1 (vector)")
for k in (0, 0.5, 1, 1.5, 2, 3, 4):
    th = k * math.pi
    s11 = qft.spinor_transformation(omega_rot_z(th))[0, 0]
    l11 = qft.vector_transformation(omega_rot_z(th))[1, 1]
    re, im = s11.real + 0.0, s11.imag + 0.0
    re = 0.0 if abs(re) < 5e-13 else re
    im = 0.0 if abs(im) < 5e-13 else im
    l11 = 0.0 if abs(l11) < 5e-13 else l11
    print(f"  {k:4.1f}       {re:+.6f} {im:+.6f}i    {l11:+.6f}")
    CHECK(abs(s11 - np.exp(-0.5j * th)) < 1e-12, "S_11 = exp(-i theta/2)")
    CHECK(abs(qft.vector_transformation(omega_rot_z(th))[1, 1] - math.cos(th)) < 1e-12, "Lambda_11 = cos theta")
S2 = qft.spinor_transformation(omega_rot_z(2 * math.pi))
S4 = qft.spinor_transformation(omega_rot_z(4 * math.pi))
L2 = qft.vector_transformation(omega_rot_z(2 * math.pi))
print(f"theta = 2 pi: S = -1 {mdev(S2, -I4) < 1e-12}, Lambda = +1 {mdev(L2, I4) < 1e-12};  theta = 4 pi: S = +1 {mdev(S4, I4) < 1e-12}")
CHECK(mdev(S2, -I4) < 1e-12 and mdev(L2, I4) < 1e-12 and mdev(S4, I4) < 1e-12, "2 pi and 4 pi")

# ===========================================================================
example("7.8", "Interference between a rotated and an unrotated spinor")
print("  theta/pi   |u + S(theta) u|^2 / |2u|^2   (1 + cos(theta/2))/2")
for k in (0, 1, 2, 3, 4):
    th = k * math.pi
    ss = qft.spinor_transformation(omega_rot_z(th))
    w = u0 + ss @ u0
    ratio = (w.conj() @ w).real / (4 * (u0.conj() @ u0).real)
    want = (1 + math.cos(th / 2)) / 2
    print(f"  {k:4d}       {ratio + 0.0:.6f}                        {abs(want):.6f}")
    CHECK_CLOSE(ratio, want, 1e-12, "interference intensity")
bil = qft.spinor_transformation(omega_rot_z(2 * math.pi)) @ ub
cur = [(bar(bil) @ GAM[a] @ bil).real for a in range(4)]
cur0 = [(bar(ub) @ GAM[a] @ ub).real for a in range(4)]
print(f"bilinears after 2 pi: psibar psi {(bar(bil) @ bil).real:.6f}, psibar g^mu psi unchanged: {max(abs(x - y) for x, y in zip(cur, cur0)) < 1e-12}")
CHECK(abs((bar(bil) @ bil) - 2 * M) < 1e-12 and max(abs(x - y) for x, y in zip(cur, cur0)) < 1e-12, "bilinears unchanged")

# ===========================================================================
example("7.9", "The field equation from the Lagrangian")
res = max(mdev((ps - M * I4) @ u(P3, s)) for s in (0, 1))
resv = max(mdev((ps + M * I4) @ v(P3, s)) for s in (0, 1))
print(f"max |(pslash - m) u| = {tiny(res)},  max |(pslash + m) v| = {tiny(resv)}")
CHECK(res < 1e-13 and resv < 1e-13, "Dirac equation for u and v")
# The Lagrangian density of the plane wave psi = u e^{-ip.x}: psibar (pslash - m) psi
lag = bar(u(P3, 0)) @ (ps - M * I4) @ u(P3, 0)
print(f"on shell: L = ubar (pslash - m) u = {tiny(abs(lag), 1e-12)}")
CHECK(abs(lag) < 1e-12, "L = 0 on shell")
off = np.r_[E + 0.1, P3]
lag_off = (bar(u(P3, 0)) @ (qft.feynman_slash(off) - M * I4) @ u(P3, 0)).real
print(f"off shell (E -> E + 0.1): ubar (pslash' - m) u = {lag_off:.6f} = 0.1 u^dag u = {0.1 * 2 * E:.6f}")
CHECK_CLOSE(lag_off, 0.1 * 2 * E, 1e-13, "off-shell L = dE u^dag u")
# Plane wave on a grid: the operator i gamma^mu d_mu by central differences
h = 1e-4
x0 = np.array([0.3, -0.2, 0.5, 0.1])
def psi_pw(x):
    return u(P3, 1) * np.exp(-1j * mdot(P, x))
dpsi = []
for a in range(4):
    dx = np.zeros(4)
    dx[a] = h
    dpsi.append((psi_pw(x0 + dx) - psi_pw(x0 - dx)) / (2 * h))
lhs = sum(1j * GAM[a] @ dpsi[a] for a in range(4)) - M * psi_pw(x0)
print(f"finite differences, h = 1e-4: max |(i g^mu d_mu - m) psi| = {mdev(lhs):.1e} (O(h^2))")
CHECK(mdev(lhs) < 1e-7, "plane wave solves Dirac eq by finite differences")

# ===========================================================================
example("7.10", "The single-particle Hamiltonian alpha.p + beta m")
def hdirac(p3):
    return sum(p3[i] * ALPHAS[i] for i in range(3)) + M * GAM[0]
ev = np.linalg.eigvalsh(hdirac(P3))
print("eigenvalues of h(p): " + " ".join(f"{x:+.6f}" for x in ev) + f";  E = sqrt(2.43) = {math.sqrt(2.43):.6f}")
CHECK(mdev(ev, [-E, -E, E, E]) < 1e-13, "spectrum +-E")
hu = max(mdev(hdirac(P3) @ u(P3, s), E * u(P3, s)) for s in (0, 1))
hv = max(mdev(hdirac(-P3) @ v(P3, s), -E * v(P3, s)) for s in (0, 1))
print(f"h(p) u(p, s) = +E u: max dev {tiny(hu)};  h(-p) v(p, s) = -E v: max dev {tiny(hv)}")
CHECK(hu < 1e-13 and hv < 1e-13, "u and v are eigenvectors")
print(f"h = g^0 (g.p + m): {mdev(hdirac(P3), GAM[0] @ (sum(P3[i] * GAM[i + 1] for i in range(3)) + M * I4)) < 1e-14}")
CHECK(mdev(hdirac(P3), GAM[0] @ (sum(P3[i] * GAM[i + 1] for i in range(3)) + M * I4)) < 1e-14, "h = g0(g.p + m)")

# ===========================================================================
example("7.11", "The current of a plane wave")
worst = 0.0
for s in (0, 1):
    cu = np.array([(bar(u(P3, s)) @ GAM[a] @ u(P3, s)).real for a in range(4)])
    cv = np.array([(bar(v(P3, s)) @ GAM[a] @ v(P3, s)).real for a in range(4)])
    worst = max(worst, mdev(cu, 2 * P), mdev(cv, 2 * P))
    CHECK(mdev(cu, 2 * P) < 1e-13 and mdev(cv, 2 * P) < 1e-13, "current = 2 p^mu")
print("ubar g^mu u = vbar g^mu v = (" + ", ".join(f"{x:+.6f}" for x in cu) + ") for s = 0 and 1")
print(f"2 p^mu = (" + ", ".join(f"{x:+.6f}" for x in 2 * P) + f"): max deviation {tiny(worst)}")
CHECK_CLOSE(2 * E, 3.117691, 1e-6, "2E")

# ===========================================================================
example("7.12", "The positive-energy spinors u(p, s)")
for s in (0, 1):
    us = u(P3, s)
    print(f"u(p, {s}) = (" + ", ".join(f"{z.real:+.4f}{z.imag:+.4f}i" for z in us) + ")")
gram_bar = np.array([[bar(u(P3, r)) @ u(P3, s) for s in (0, 1)] for r in (0, 1)])
gram_dag = np.array([[u(P3, r).conj() @ u(P3, s) for s in (0, 1)] for r in (0, 1)])
print(f"ubar(p, r) u(p, s) = diag({gram_bar[0, 0].real:.6f}, {gram_bar[1, 1].real:.6f}), off-diagonal {tiny(abs(gram_bar[0, 1]))}")
print(f"u^dag(p, r) u(p, s) = diag({gram_dag[0, 0].real:.6f}, {gram_dag[1, 1].real:.6f}) = 2E, off-diagonal {tiny(abs(gram_dag[0, 1]))}")
CHECK(mdev(gram_bar, 2 * M * np.eye(2)) < 1e-13, "ubar u = 2m delta")
CHECK(mdev(gram_dag, 2 * E * np.eye(2)) < 1e-13, "u^dag u = 2E delta")
r = math.sqrt(P3 @ P3) / (E + M)
print(f"|small|/|large| = |p|/(E + m) = {r:.6f}")
us = u(P3, 0)
CHECK_CLOSE(np.linalg.norm(us[2:]) / np.linalg.norm(us[:2]), r, 1e-13, "small/large ratio")

# ===========================================================================
example("7.13", "The negative-energy spinors v(p, s)")
for s in (0, 1):
    vs = v(P3, s)
    print(f"v(p, {s}) = (" + ", ".join(f"{z.real:+.4f}{z.imag:+.4f}i" for z in vs) + ")")
gram_v = np.array([[bar(v(P3, r)) @ v(P3, s) for s in (0, 1)] for r in (0, 1)])
print(f"vbar(p, r) v(p, s) = diag({gram_v[0, 0].real:.6f}, {gram_v[1, 1].real:.6f}), off-diagonal {tiny(abs(gram_v[0, 1]))}")
CHECK(mdev(gram_v, -2 * M * np.eye(2)) < 1e-13, "vbar v = -2m delta")
cross = max(abs(bar(u(P3, r)) @ v(P3, s)) for r in (0, 1) for s in (0, 1))
cc = max(mdev(1j * GAM[2] @ u(P3, s).conj(), v(P3, s)) for s in (0, 1))
print(f"max |ubar(p, r) v(p, s)| = {tiny(cross)};  max |i g^2 u(p, s)* - v(p, s)| = {tiny(cc)}")
CHECK(cross < 1e-13 and cc < 1e-14, "ubar v = 0 and v = i g2 u*")

# ===========================================================================
example("7.14", "Helicity and chirality")
pmag = math.sqrt(P3 @ P3)
phat = P3 / pmag
hel = sum(phat[i] * SIGMA4[i] for i in range(3))
print(f"|p| = {pmag:.6f} GeV, E = {E:.6f} GeV")
for h_ in (+1, -1):
    w, vecs = np.linalg.eigh(sum(phat[i] * qft.PAULI[i] for i in range(3)))
    chi = vecs[:, 1] if h_ > 0 else vecs[:, 0]
    sp = sum(P3[i] * qft.PAULI[i] for i in range(3))
    uh = np.concatenate([math.sqrt(E + M) * chi, sp @ chi / math.sqrt(E + M)])
    fr = (np.linalg.norm(PR @ uh) ** 2 / np.linalg.norm(uh) ** 2)
    want = (E + h_ * pmag) / (2 * E)
    helv = (uh.conj() @ hel @ uh).real / (uh.conj() @ uh).real
    print(f"helicity {h_:+d}: Sigma.p_hat = {helv:+.6f}, right-handed fraction |P_R u|^2/|u|^2 = {fr:.6f} = (E {'+' if h_ > 0 else '-'} |p|)/2E")
    CHECK_CLOSE(fr, want, 1e-13, "chirality fraction")
    CHECK_CLOSE(helv, h_, 1e-13, "helicity eigenvalue")
    CHECK(mdev((ps - M * I4) @ uh) < 1e-13, "helicity spinor solves Dirac")
for pp in (1.0, 10.0, 100.0):
    ee = math.hypot(pp, M)
    print(f"  |p|/m = {pp / M:7.2f}: (E + |p|)/2E = {(ee + pp) / (2 * ee):.6f}")
    CHECK_CLOSE((ee + pp) / (2 * ee), 1 - (ee - pp) / (2 * ee), 1e-15, "fraction")
CHECK_CLOSE((math.hypot(100.0, M) + 100.0) / (2 * math.hypot(100.0, M)), 1 - M * M / 4e4, 1e-8, "m^2/4p^2 asymptotics")

# ===========================================================================
example("7.15", "Completeness: the spin sums")
du = mdev(qft.dirac_spin_sum(P3, M, "u"), ps + M * I4)
dv = mdev(qft.dirac_spin_sum(P3, M, "v"), ps - M * I4)
print(f"max |sum_s u ubar - (pslash + m)| = {tiny(du)},  max |sum_s v vbar - (pslash - m)| = {tiny(dv)}")
CHECK(du < 1e-13 and dv < 1e-13, "spin sums")
lp, lm = (M * I4 + ps) / (2 * M), (M * I4 - ps) / (2 * M)
print(f"Lambda+- = (m +- pslash)/2m: Lambda+^2 = Lambda+ {mdev(lp @ lp, lp) < 1e-13}, Lambda+ Lambda- = 0 {mdev(lp @ lm) < 1e-13}, "
      f"Tr Lambda+ = {np.trace(lp).real:.6f}")
CHECK(mdev(lp @ lp, lp) < 1e-13 and mdev(lp @ lm) < 1e-13 and abs(np.trace(lp) - 2) < 1e-13, "energy projectors")
rng = np.random.default_rng(7)
worst = 0.0
for _ in range(50):
    p3r, mr = rng.normal(size=3), rng.uniform(0.1, 2.0)
    pr_ = np.r_[math.sqrt(mr * mr + p3r @ p3r), p3r]
    worst = max(worst, mdev(qft.dirac_spin_sum(p3r, mr, "u"), qft.feynman_slash(pr_) + mr * I4),
                mdev(qft.dirac_spin_sum(p3r, mr, "v"), qft.feynman_slash(pr_) - mr * I4))
print(f"50 seeded random (p, m): max deviation of either spin sum {tiny(worst, 1e-12)}")
CHECK(worst < 1e-12, "random spin sums")

# ===========================================================================
example("7.16", "From a spin sum to a trace")
Q3 = np.array([0.4, 0.1, -1.3])
EQ = math.sqrt(M * M + Q3 @ Q3)
Q = np.r_[EQ, Q3]
explicit = sum(abs(bar(u(Q3, r)) @ u(P3, s)) ** 2 for r in (0, 1) for s in (0, 1))
trace = np.trace((qft.feynman_slash(Q) + M * I4) @ (ps + M * I4)).real
pq = mdot(P, Q)
print(f"q = (E_q, 0.4, 0.1, -1.3), E_q = {EQ:.6f};  p.q = {pq:.6f}")
print(f"sum over 4 spin pairs |ubar(q, r) u(p, s)|^2 = {explicit:.6f}")
print(f"Tr[(qslash + m)(pslash + m)] = {trace:.6f};  4(p.q + m^2) = {4 * (pq + M * M):.6f}")
CHECK_CLOSE(explicit, 4 * (pq + M * M), 1e-12, "explicit spin sum = 4(p.q + m^2)")
CHECK_CLOSE(trace, 4 * (pq + M * M), 1e-12, "trace = 4(p.q + m^2)")
CHECK_CLOSE(EQ, math.sqrt(2.5), 1e-15, "E_q")
expl_g = sum(abs(bar(u(Q3, r)) @ GAM[0] @ u(P3, s)) ** 2 for r in (0, 1) for s in (0, 1))
tr_g = np.trace((qft.feynman_slash(Q) + M * I4) @ GAM[0] @ (ps + M * I4) @ GAM[0]).real
want_g = 4 * (2 * EQ * E - pq + M * M)
print(f"with a g^0 vertex: explicit {expl_g:.6f}, trace {tr_g:.6f}, 4(2 E_p E_q - p.q + m^2) = {want_g:.6f}")
CHECK_CLOSE(expl_g, want_g, 1e-12, "g0 vertex explicit")
CHECK_CLOSE(tr_g, want_g, 1e-12, "g0 vertex trace")

# ===========================================================================
example("7.17", "Tr 1 = 4 and the odd traces")
odd1 = max(abs(np.trace(GAM[a])) for a in range(4))
odd3 = max(abs(np.trace(GAM[a] @ GAM[b] @ GAM[c])) for a, b, c in itertools.product(range(4), repeat=3))
odd5 = max(abs(np.trace(GAM[a] @ GAM[b] @ GAM[c] @ GAM[d] @ GAM[e]))
           for a, b, c, d, e in itertools.product(range(4), repeat=5))
print(f"Tr 1 = {np.trace(I4):.0f};  Tr of 1 gamma (4): {tiny(odd1)};  of 3 (64): {tiny(odd3)};  of 5 (1024): {tiny(odd5)}")
CHECK(odd1 < 1e-15 and odd3 < 1e-15 and odd5 < 1e-14, "odd traces vanish")
oddw = max(abs(np.trace(GAMW[a] @ GAMW[b] @ GAMW[c])) for a, b, c in itertools.product(range(4), repeat=3))
print(f"the same in the Weyl representation (3 gammas): {tiny(oddw)}")
CHECK(oddw < 1e-15, "odd traces vanish, Weyl")
g5sq = mdev(G5 @ G5, I4)
print(f"the trick: g5^2 = 1 (dev {tiny(g5sq)}) and g5 g^mu = -g^mu g5")
CHECK(g5sq < 1e-15, "g5^2")

# ===========================================================================
example("7.18", "Two and four gammas")
t2 = max(abs(np.trace(GAM[a] @ GAM[b]) - 4 * G[a, b]) for a in range(4) for b in range(4))
t4 = max(abs(np.trace(GAM[a] @ GAM[b] @ GAM[c] @ GAM[d])
             - 4 * (G[a, b] * G[c, d] - G[a, c] * G[b, d] + G[a, d] * G[b, c]))
         for a, b, c, d in itertools.product(range(4), repeat=4))
print(f"Tr g^mu g^nu = 4 g^mu nu (16 combinations): max dev {tiny(t2)}")
print(f"Tr g^mu g^nu g^rho g^sigma = 4(g^mn g^rs - g^mr g^ns + g^ms g^nr) (256): max dev {tiny(t4)}")
CHECK(t2 < 1e-15 and t4 < 1e-14, "two and four gamma traces")
nonzero = sum(1 for a, b, c, d in itertools.product(range(4), repeat=4)
              if abs(np.trace(GAM[a] @ GAM[b] @ GAM[c] @ GAM[d])) > 0.5)
print(f"non-zero four-gamma traces: {nonzero} of 256 (indices equal in pairs)")
# count: aaaa (4) + aabb, abab, abba with a != b (3 * 12 = 36)
CHECK(nonzero == 4 + 3 * 12, "40 non-zero four-gamma traces")
tpq = np.trace(ps @ qft.feynman_slash(Q)).real
print(f"Tr pslash qslash = {tpq:.6f} = 4 p.q = {4 * pq:.6f}")
CHECK_CLOSE(tpq, 4 * pq, 1e-13, "Tr pslash qslash")

# ===========================================================================
example("7.19", "Contraction identities")
glow = [G[a, a] * GAM[a] for a in range(4)]           # gamma_mu
ks = qft.feynman_slash(np.array([0.9, 0.2, 0.5, -0.4]))
qs = qft.feynman_slash(Q)
c0 = sum(GAM[a] @ glow[a] for a in range(4))
c1 = sum(GAM[a] @ ps @ glow[a] for a in range(4))
c2 = sum(GAM[a] @ ps @ qs @ glow[a] for a in range(4))
c3 = sum(GAM[a] @ ps @ qs @ ks @ glow[a] for a in range(4))
print(f"g^mu g_mu = 4: {mdev(c0, 4 * I4) < 1e-14}")
print(f"g^mu pslash g_mu = -2 pslash: max dev {tiny(mdev(c1, -2 * ps))}")
print(f"g^mu pslash qslash g_mu = 4 p.q: max dev {tiny(mdev(c2, 4 * pq * I4))}")
print(f"g^mu pslash qslash kslash g_mu = -2 kslash qslash pslash: max dev {tiny(mdev(c3, -2 * ks @ qs @ ps))}")
CHECK(mdev(c0, 4 * I4) < 1e-14 and mdev(c1, -2 * ps) < 1e-13, "contractions 0, 1")
CHECK(mdev(c2, 4 * pq * I4) < 1e-13 and mdev(c3, -2 * ks @ qs @ ps) < 1e-13, "contractions 2, 3")

# ===========================================================================
example("7.20", "Traces with gamma5 and the sign of epsilon")
t5a = abs(np.trace(G5))
t5b = max(abs(np.trace(GAM[a] @ GAM[b] @ G5)) for a in range(4) for b in range(4))
t5d = max(abs(np.trace(GAM[a] @ GAM[b] @ GAM[c] @ GAM[d] @ G5) - (-4j) * levi_civita((a, b, c, d)))
          for a, b, c, d in itertools.product(range(4), repeat=4))
print(f"Tr g5 = {tiny(t5a)};  Tr g^mu g^nu g5 (16): {tiny(t5b)}")
print(f"Tr g^mu g^nu g^rho g^sigma g5 = -4i eps^mu nu rho sigma, eps^0123 = +1 (256): max dev {tiny(t5d)}")
CHECK(t5a < 1e-15 and t5b < 1e-15 and t5d < 1e-14, "gamma5 traces")
t0123 = np.trace(GAM[0] @ GAM[1] @ GAM[2] @ GAM[3] @ G5)
print(f"directly: Tr g^0 g^1 g^2 g^3 g5 = {t0123.real + 0.0:+.6f} {t0123.imag:+.6f}i")
CHECK(abs(t0123 - (-4j)) < 1e-14, "Tr g0 g1 g2 g3 g5 = -4i")
tw = max(abs(np.trace(GAMW[a] @ GAMW[b] @ GAMW[c] @ GAMW[d] @ G5W) - (-4j) * levi_civita((a, b, c, d)))
         for a, b, c, d in itertools.product(range(4), repeat=4))
print(f"Weyl representation, same convention: max dev {tiny(tw)}")
CHECK(tw < 1e-14, "Weyl gamma5 trace")

# ===========================================================================
example("7.21", "Charge conjugation")
C = 1j * GAM[2] @ GAM[0]
Ci = np.linalg.inv(C)
cdev = max(mdev(C @ GAM[a].T @ Ci, -GAM[a]) for a in range(4))
print(f"C = i g^2 g^0: max |C g^mu^T C^-1 + g^mu| = {tiny(cdev)}")
print(f"C^T = -C {mdev(C.T, -C) < 1e-15}, C^2 = -1 {mdev(C @ C, -I4) < 1e-15}, C^dag C = 1 {mdev(C.conj().T @ C, I4) < 1e-15}")
CHECK(cdev < 1e-15, "C gamma^T C^-1 = -gamma")
CHECK(mdev(C.T, -C) < 1e-15 and mdev(C @ C, -I4) < 1e-15 and mdev(C.conj().T @ C, I4) < 1e-15, "C properties")
uv = max(mdev(1j * GAM[2] @ u(P3, s).conj(), v(P3, s)) for s in (0, 1))
vu = max(mdev(1j * GAM[2] @ v(P3, s).conj(), u(P3, s)) for s in (0, 1))
print(f"psi^c = i g^2 psi*: u(p, s) -> v(p, s) (dev {tiny(uv)}), v(p, s) -> u(p, s) (dev {tiny(vu)})")
CHECK(uv < 1e-14 and vu < 1e-14, "C maps u <-> v with the same s")
psi = u(P3, 0)
cb = mdev(C @ bar(psi).T, 1j * GAM[2] @ psi.conj())
print(f"C psibar^T = i g^2 psi*: dev {tiny(cb)}")
CHECK(cb < 1e-15, "C psibar^T = i g2 psi*")

# ===========================================================================
example("7.22", "Parity")
pu = max(mdev(GAM[0] @ u(P3, s), u(-P3, s)) for s in (0, 1))
pv = max(mdev(GAM[0] @ v(P3, s), -v(-P3, s)) for s in (0, 1))
print(f"g^0 u(p, s) = +u(-p, s): max dev {tiny(pu)};  g^0 v(p, s) = -v(-p, s): max dev {tiny(pv)}")
CHECK(pu < 1e-15 and pv < 1e-15, "parity of u and v")
psi = np.array([1.0, 0.5j, -0.3, 0.2])
s_, p_ = (bar(psi) @ psi), (bar(psi) @ G5 @ psi)
psp = GAM[0] @ psi
s2, p2 = (bar(psp) @ psp), (bar(psp) @ G5 @ psp)
print(f"for psi = (1, 0.5i, -0.3, 0.2): psibar psi = {s_.real:+.6f} -> {s2.real:+.6f};  psibar i g5 psi = {(1j * p_).real:+.6f} -> {(1j * p2).real:+.6f}")
CHECK(abs(s2 - s_) < 1e-13 and abs(p2 + p_) < 1e-13, "scalar even, pseudoscalar odd")
CHECK(abs(1j * p_) > 1e-3, "pseudoscalar is non-zero for the test spinor")

# ===========================================================================
example("7.23", "Chirality blocks of the bilinears")
# psi_L^dag M psi_R: the matrix that couples chiralities in psibar Gamma psi = psi^dag g0 Gamma psi
vec_lr = max(mdev(PL @ GAM[0] @ GAM[a] @ PR) for a in range(4))
vec_ll = max(mdev(PL @ GAM[0] @ GAM[a] @ PL) for a in range(4))
mass_ll = mdev(PL @ GAM[0] @ PL)
mass_lr = mdev(PL @ GAM[0] @ PR)
print(f"vector  psibar g^mu psi: L-R block {tiny(vec_lr)}, L-L block {vec_ll:.6f} (non-zero)")
print(f"mass    psibar psi:      L-L block {tiny(mass_ll)}, L-R block {mass_lr:.6f} (non-zero)")
CHECK(vec_lr < 1e-15 and vec_ll > 0.4 and mass_ll < 1e-15 and mass_lr > 0.4, "chirality structure")
# the V - A current keeps only the left-handed part
psi = u(P3, 0)
va = np.array([bar(psi) @ GAM[a] @ PL @ psi for a in range(4)])
vl = np.array([bar(PL @ psi) @ GAM[a] @ (PL @ psi) for a in range(4)])
print(f"psibar g^mu P_L psi = psibar_L g^mu psi_L: {mdev(va, vl) < 1e-13}")
CHECK(mdev(va, vl) < 1e-13, "V-A current is left-handed")
# massless Weyl equations: in the Weyl rep, pslash is off-diagonal
k0 = np.array([1.0, 0.0, 0.0, 1.0])
kw = qft.feynman_slash(k0, "weyl")
print(f"Weyl representation, massless k = (1, 0, 0, 1): pslash block-off-diagonal {mdev(kw[:2, :2]) + mdev(kw[2:, 2:]) < 1e-15}, "
      f"null vectors {4 - np.linalg.matrix_rank(kw)}")
CHECK(mdev(kw[:2, :2]) + mdev(kw[2:, 2:]) < 1e-15 and np.linalg.matrix_rank(kw) == 2, "Weyl blocks")

# ===========================================================================
example("7.24", "Orthogonality for the mode expansion")
oo = np.array([[u(P3, r).conj() @ u(P3, s) for s in (0, 1)] for r in (0, 1)])
vv = np.array([[v(P3, r).conj() @ v(P3, s) for s in (0, 1)] for r in (0, 1)])
uvm = max(abs(u(P3, r).conj() @ v(-P3, s)) for r in (0, 1) for s in (0, 1))
uvp = max(abs(u(P3, r).conj() @ v(P3, s)) for r in (0, 1) for s in (0, 1))
print(f"u^dag u = 2E delta: {mdev(oo, 2 * E * np.eye(2)) < 1e-13};  v^dag v = 2E delta: {mdev(vv, 2 * E * np.eye(2)) < 1e-13}  (2E = {2 * E:.6f})")
print(f"max |u^dag(p, r) v(-p, s)| = {tiny(uvm)};  but |u^dag(p, r) v(+p, s)| reaches {uvp:.6f} = 2|p_z|")
CHECK(mdev(oo, 2 * E * np.eye(2)) < 1e-13 and mdev(vv, 2 * E * np.eye(2)) < 1e-13, "u^dag u = v^dag v = 2E")
CHECK(uvm < 1e-13, "u^dag(p) v(-p) = 0")
CHECK_CLOSE(uvp, 2 * abs(P3[2]), 1e-13, "max u^dag(p) v(p) = 2|p_z| for this basis")

# ===========================================================================
example("7.25", "One mode, two statistics")
EM = 1.0
print("  boson, -E b b^dag on n = 0..nmax:  nmax   lowest eigenvalue")
for nmax in (1, 2, 5, 10, 20):
    b = np.diag(np.sqrt(np.arange(1, nmax + 1)), 1)
    lo = np.linalg.eigvalsh(-EM * b @ b.T)[0]
    print(f"                                    {nmax:4d}   {lo:+.6f}")
    CHECK_CLOSE(lo, -nmax * EM, 1e-12, "bosonic floor recedes as -nmax E")
bf = np.array([[0.0, 1.0], [0.0, 0.0]])
lev = np.linalg.eigvalsh(-EM * bf @ bf.T)
print(f"  fermion, -E b b^dag: eigenvalues {lev[0]:+.6f}, {lev[1]:+.6f} = E b^dag b - E")
CHECK(mdev(-EM * bf @ bf.T, EM * bf.T @ bf - EM * np.eye(2)) < 1e-15, "-E bb^dag = E b^dag b - E for fermions")
CHECK(mdev(lev, [-EM, 0.0]) < 1e-15, "fermion levels")

# ===========================================================================
example("7.26", "Jordan-Wigner fermions")
cops = qft.jordan_wigner_annihilators(4)
car = max(mdev(qft.anticommutator(cops[i], cops[j].conj().T), (i == j) * np.eye(16)) for i in range(4) for j in range(4))
cc0 = max(mdev(qft.anticommutator(cops[i], cops[j])) for i in range(4) for j in range(4))
sq = max(mdev(cops[i].conj().T @ cops[i].conj().T) for i in range(4))
print(f"4 modes, Fock dimension 16: max |{{c_i, c_j^dag}} - delta_ij| = {tiny(car)}, max |{{c_i, c_j}}| = {tiny(cc0)}, max |(c_i^dag)^2| = {tiny(sq)}")
CHECK(car < 1e-15 and cc0 < 1e-15 and sq < 1e-15, "CAR and Pauli")
vac = np.zeros(16)
vac[0] = 1.0
s12 = cops[0].conj().T @ cops[1].conj().T @ vac
s21 = cops[1].conj().T @ cops[0].conj().T @ vac
print(f"c_0^dag c_1^dag |0> = -c_1^dag c_0^dag |0>: {mdev(s12, -s21) < 1e-15}, norm {np.linalg.norm(s12):.6f}")
CHECK(mdev(s12, -s21) < 1e-15 and abs(np.linalg.norm(s12) - 1) < 1e-15, "antisymmetry")
# Without the Z strings, operators on different modes commute instead of anticommuting
a1 = np.array([[0.0, 1.0], [0.0, 0.0]])
naive = [qft.kron(*([np.eye(2)] * j + [a1] + [np.eye(2)] * (3 - j))) for j in range(4)]
bad = mdev(qft.anticommutator(naive[0], naive[1].conj().T))
print(f"without the Z strings: max |{{a_0, a_1^dag}}| = {bad:.6f} (they commute instead)")
CHECK_CLOSE(bad, 2.0, 1e-15, "naive operators fail")

# ===========================================================================
example("7.27", "Six modes and sixty-four states")
L, M1 = 10.0, 0.5
KS = 2 * np.pi * np.array([-1, 0, 1]) / L
H6, N6, EPS6 = qft.lattice_dirac_fock_hamiltonian(KS, M1)
print(f"L = {L}, m = {M1}, k = 2 pi n/L, n = -1, 0, 1: k = " + ", ".join(f"{k:+.6f}" for k in KS))
print("single-particle energies: " + ", ".join(f"{e:+.6f}" for e in EPS6))
want = np.sort(np.r_[[-math.hypot(k, M1) for k in KS], [math.hypot(k, M1) for k in KS]])
CHECK(mdev(EPS6, want) < 1e-14, "single-particle energies +-sqrt(k^2 + m^2)")
c6 = qft.jordan_wigner_annihilators(6)
car6 = max(mdev(qft.anticommutator(c6[i], c6[j].conj().T), (i == j) * np.eye(64)) for i in range(6) for j in range(6))
print(f"Fock dimension {H6.shape[0]};  max |{{c_i, c_j^dag}} - delta_ij| = {tiny(car6)};  [H, N] = 0: {mdev(qft.commutator(H6, N6)) < 1e-13}")
CHECK(H6.shape[0] == 2 ** 6 and car6 < 1e-15 and mdev(qft.commutator(H6, N6)) < 1e-13, "Fock space")
CHECK_CLOSE(math.hypot(2 * math.pi / 10, 0.5), 0.802985, 1e-6, "E at n = 1")

# ===========================================================================
example("7.28", "Fermions have a floor, bosons do not")
w6, vecs6 = np.linalg.eigh(H6)
occ = np.rint(np.real(np.einsum("ij,jk,ki->i", vecs6.conj().T, N6, vecs6))).astype(int)
print("  N   fermions: min E   sum of N lowest   bosons: N x lowest level")
for n in range(7):
    ef = round(float(w6[occ == n].min()), 10) + 0.0
    es = round(float(EPS6[:n].sum()), 10) + 0.0
    eb = round(n * float(EPS6[0]), 10) + 0.0
    print(f"  {n}   {ef:+14.7f}   {es:+15.7f}   {eb:+16.7f}")
    CHECK_CLOSE(ef, es, 1e-12, "fermion minimum = sum of N lowest levels")
e0 = w6.min()
e0_want = -sum(math.hypot(k, M1) for k in KS)
print(f"ground state: N = {occ[np.argmin(w6)]}, E_0 = {e0:.7f};  -sum_k sqrt(k^2 + m^2) = {e0_want:.7f}")
CHECK_CLOSE(e0, e0_want, 1e-12, "filled sea energy")
CHECK(occ[np.argmin(w6)] == 3, "ground state N = 3")
CHECK_CLOSE(e0_want, -(0.5 + 2 * 0.8029845), 1e-7, "E_0 by hand")

# ===========================================================================
example("7.29", "Particles and holes")
gap = w6[1] - w6[0]
lowest = {n: float(w6[occ == n].min()) - e0 for n in (2, 3, 4)}
print(f"lowest excitation {gap:.6f} = m;  cheapest state with N = 2: +{lowest[2]:.6f}, N = 4: +{lowest[4]:.6f} (one hole, one particle)")
CHECK_CLOSE(gap, M1, 1e-12, "gap = m")
CHECK_CLOSE(lowest[2], M1, 1e-12, "hole costs m")
CHECK_CLOSE(lowest[4], M1, 1e-12, "particle costs m")
absE = np.abs(EPS6)
subsets = sorted(e0 + sum(absE[i] for i in range(6) if (mask >> i) & 1) for mask in range(64))
sd = mdev(np.sort(w6), subsets)
print(f"all 64 eigenvalues = E_0 + (sum of any subset of |eps_i|): max dev {tiny(sd, 1e-12)}")
CHECK(sd < 1e-12, "spectrum = sea + particles and holes with positive energies")
qvals = sorted(set(int(n) - 3 for n in occ))
print(f"charge Q = N - 3 takes the values {qvals}; Q = 0 for the sea")
CHECK(qvals == [-3, -2, -1, 0, 1, 2, 3], "charges")

# ===========================================================================
example("7.30", "The charge and spin of an antiparticle")
print("  s   electron u(0, s)^dag (Sigma_z/2) u/2m   v(0, s)^dag (Sigma_z/2) v/2m   positron spin = minus that")
for s in (0, 1):
    ue, ve = u(np.zeros(3), s), v(np.zeros(3), s)
    se = (ue.conj() @ SIGMA4[2] @ ue).real / 2 / (2 * M)
    sv = (ve.conj() @ SIGMA4[2] @ ve).real / 2 / (2 * M)
    print(f"  {s}   {se:+.6f}                              {sv:+.6f}                          {-sv:+.6f}")
    CHECK_CLOSE(se, 0.5 if s == 0 else -0.5, 1e-15, "electron spin")
    CHECK_CLOSE(-sv, 0.5 if s == 0 else -0.5, 1e-15, "positron spin")
off = abs(v(np.zeros(3), 0).conj() @ SIGMA4[2] @ v(np.zeros(3), 1))
print(f"off-diagonal v(0, 0)^dag Sigma_z v(0, 1) = {off:.1f}; v(0, s)^dag v(0, s)/2m = 1 for both s")
CHECK(off < 1e-15, "spin diagonal")

# ===========================================================================
example("7.31", "Causality: the anticommutator vanishes outside the light cone")
mm, tt, rr = 1.0, 0.5, 1.0
s_inv = math.sqrt(rr * rr - tt * tt)
d_s = qft.wightman_function(0.0, s_inv, mm).real
print(f"spacelike point t = {tt}, r = {rr}, m = {mm}: s = sqrt(r^2 - t^2) = {s_inv:.6f}")
print("   eps     D(t-ie) - D(-t-ie)   D(t-ie) + D(-t-ie)")
for eps in (0.1, 0.01, 0.001):
    a = qft.wightman_function(tt - 1j * eps, rr, mm)
    b = qft.wightman_function(-tt - 1j * eps, rr, mm)
    print(f"  {eps:6.3f}   {abs(a - b):.6f}             {(a + b).real:.6f}")
CHECK(abs(qft.wightman_function(tt - 1e-3j, rr, mm) - qft.wightman_function(-tt - 1e-3j, rr, mm)) < 1e-4, "difference -> 0")
print(f"limits: 0 and 2 D(s) = 2 m K1(m s)/(4 pi^2 s) = {2 * d_s:.6f}")
from scipy import special
CHECK_CLOSE(2 * d_s, 2 * mm * special.kv(1, mm * s_inv) / (4 * math.pi ** 2 * s_inv), 1e-13, "2 D(s) closed form")
num = qft.pauli_jordan_numeric(tt, rr, mm, 0.01)
cf = qft.wightman_function(tt - 0.01j, rr, mm) - qft.wightman_function(-tt - 0.01j, rr, mm)
CHECK_CLOSE(abs(num), abs(cf), 1e-6, "numerical integral agrees")
t2_, r2_ = 1.5, 1.0
inside = qft.pauli_jordan(t2_, r2_, mm)
reg = qft.wightman_function(t2_ - 1e-4j, r2_, mm) - qft.wightman_function(-t2_ - 1e-4j, r2_, mm)
print(f"timelike t = {t2_}, r = {r2_}: limit {inside.imag:.6f}i = i m J1(m sigma)/(4 pi sigma); regulated (eps = 1e-4) {reg.imag:.6f}i")
CHECK_CLOSE(reg.imag, inside.imag, 1e-4, "timelike value")
sig = math.sqrt(t2_ ** 2 - r2_ ** 2)
CHECK_CLOSE(inside.imag, mm * special.j1(mm * sig) / (4 * math.pi * sig), 1e-13, "J1 closed form")

# ===========================================================================
print("\n--- Exercise answers")
# Ex 7.2: the 16 Clifford basis matrices
basis = [I4] + list(GAM) + [0.5j * qft.commutator(GAM[a], GAM[b]) for a in range(4) for b in range(a + 1, 4)]
basis += [gm @ G5 for gm in GAM] + [G5]
gram = np.array([[np.trace(x.conj().T @ y) for y in basis] for x in basis])
rank = np.linalg.matrix_rank(np.array([b_.ravel() for b_ in basis]))
print(f"ex7.2: {len(basis)} matrices, rank {rank}; Gram matrix Tr(A^dag B) = 4 x identity: {mdev(gram, 4 * np.eye(16)) < 1e-13}")
CHECK(rank == 16 and mdev(gram, 4 * np.eye(16)) < 1e-13, "ex7.2 basis")
# Ex 7.4: diagonal of S^dag S - 1
print(f"ex7.4: cosh 0.7 - 1 = {math.cosh(eta) - 1:.6f}, sinh 0.7 = {math.sinh(eta):.6f}")
CHECK_CLOSE(np.abs(np.diag(sds) - 1).max(), math.cosh(eta) - 1, 1e-13, "ex7.4 diagonal")
# Ex 7.5: S(pi) = -i Sigma_z
CHECK(mdev(qft.spinor_transformation(omega_rot_z(math.pi)), -1j * SIGMA4[2]) < 1e-13, "ex7.5 S(pi)")
print(f"ex7.5: S(pi) = -i Sigma_z: {mdev(qft.spinor_transformation(omega_rot_z(math.pi)), -1j * SIGMA4[2]) < 1e-13}")
# Ex 7.9: spin sum at rest
rest = qft.dirac_spin_sum(np.zeros(3), 1.0, "u")
print(f"ex7.9: sum u ubar at rest, m = 1: diag{tuple(int(round(x)) for x in np.diag(rest).real)} = m(1 + g^0): {mdev(rest, I4 + GAM[0]) < 1e-15}")
CHECK(mdev(rest, np.diag([2, 2, 0, 0])) < 1e-15, "ex7.9")
# Ex 7.10: electron at 1 GeV
me = qft.M_E_MEV * 1e-3
ee = math.hypot(1.0, me)
wrong = (ee - 1.0) / (2 * ee)
print(f"ex7.10: electron, |p| = 1 GeV: wrong-chirality fraction (E - |p|)/2E = {wrong:.3e}, m^2/4p^2 = {me * me / 4:.3e}")
CHECK_CLOSE(wrong / (me * me / 4), 1.0, 1e-6, "ex7.10")
# Ex 7.11: THEORY's trace with off-shell q
qq = np.array([2.0, 0.4, 0.1, -1.3])
tr15 = np.trace((ps + M * I4) @ (qft.feynman_slash(qq) + M * I4)).real
print(f"ex7.11: Tr[(pslash + m)(qslash + m)] = {tr15:.4f} = 4(p.q + m^2) = {4 * (mdot(P, qq) + M * M):.4f}")
CHECK_CLOSE(tr15, 20.5508, 1e-5, "ex7.11 value")
CHECK_CLOSE(tr15, 4 * (mdot(P, qq) + M * M), 1e-13, "ex7.11 identity")
# Ex 7.12: u-v spin sum
uv_sum = sum(abs(bar(u(Q3, r)) @ v(P3, s)) ** 2 for r in (0, 1) for s in (0, 1))
print(f"ex7.12: sum |ubar(q) v(p)|^2 = {uv_sum:.6f} = 4(p.q - m^2) = {4 * (pq - M * M):.6f}")
CHECK_CLOSE(uv_sum, 4 * (pq - M * M), 1e-12, "ex7.12")
# Ex 7.13: Tr[g^mu pslash g_mu qslash] = -8 p.q
tr18 = sum(np.trace(GAM[a] @ ps @ glow[a] @ qs) for a in range(4)).real
print(f"ex7.13: Tr[g^mu pslash g_mu qslash] = {tr18:.6f} = -8 p.q = {-8 * pq:.6f}")
CHECK_CLOSE(tr18, -8 * pq, 1e-13, "ex7.13")
# Ex 7.14: six-gamma trace has 15 terms
t6 = np.trace(GAM[0] @ GAM[0] @ GAM[1] @ GAM[1] @ GAM[2] @ GAM[2]).real
print(f"ex7.14: 5 x 3 x 1 = 15 terms; e.g. Tr g^0 g^0 g^1 g^1 g^2 g^2 = {t6:+.0f} = 4 g^00 g^11 g^22")
CHECK_CLOSE(t6, 4 * G[0, 0] * G[1, 1] * G[2, 2], 1e-15, "ex7.14")
# Ex 7.15: lower indices
gl = [G[a, a] * GAM[a] for a in range(4)]
t20 = np.trace(gl[0] @ gl[1] @ gl[2] @ gl[3] @ G5)
print(f"ex7.15: Tr g_0 g_1 g_2 g_3 g5 = {t20.real + 0.0:+.0f}{t20.imag:+.0f}i = -4i eps_0123 with eps_0123 = -1")
CHECK(abs(t20 - 4j) < 1e-14, "ex7.15")
# Ex 7.20: charge-neutral excitation 2m
neutral = np.sort(w6[occ == 3])
print(f"ex7.20: cheapest N = 3 excitation = {neutral[1] - neutral[0]:.6f} = 2m")
CHECK_CLOSE(neutral[1] - neutral[0], 2 * M1, 1e-12, "ex7.20")
# Ex 7.21: ten modes
K10 = 2 * np.pi * np.arange(-2, 3) / L
H10, N10, E10 = qft.lattice_dirac_fock_hamiltonian(K10, M1)
w10, v10 = np.linalg.eigh(H10)
n10 = int(round(np.real(v10[:, 0].conj() @ N10 @ v10[:, 0])))
e0_10 = -sum(math.hypot(k, M1) for k in K10)
print(f"ex7.21: ten modes, Fock dimension {H10.shape[0]}: ground state N = {n10}, E_0 = {w10[0]:.7f} = {e0_10:.7f}; gap {w10[1] - w10[0]:.6f}")
CHECK_CLOSE(w10[0], e0_10, 1e-11, "ex7.21 E0")
CHECK(n10 == 5, "ex7.21 half filling")
CHECK_CLOSE(w10[1] - w10[0], M1, 1e-11, "ex7.21 gap")
# Ex 7.18: zero-point energies per momentum
print(f"ex7.18: six-mode sea E_0 = {e0:.7f} = -(1/2) sum_i |eps_i| = {-0.5 * np.abs(EPS6).sum():.7f}: -|eps|/2 per fermionic mode")
CHECK_CLOSE(e0, -0.5 * np.abs(EPS6).sum(), 1e-12, "ex7.18 sea = -1/2 sum |eps|")

sys.exit(book_finish(7))
