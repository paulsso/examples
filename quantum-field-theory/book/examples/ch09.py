"""ch09.py - the self-checking example program of Chapter 9,
Quantum Electrodynamics at Tree Level.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form, a second method, or a known constant.
Natural units hbar = c = 1, energies in GeV, metric (+, -, -, -), Dirac
representation of the gamma matrices, spinors normalized to u-bar u = 2m.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qft

from fractions import Fraction
from scipy import integrate, linalg

G = qft.dirac_gamma_matrices()          # gamma^mu, Dirac representation
G5 = qft.dirac_gamma5()
ONE = np.eye(4)
METRIC = qft.METRIC
ALPHA = qft.ALPHA
M_E = qft.LEPTON_MASSES_GEV["e"]
M_MU = qft.LEPTON_MASSES_GEV["mu"]
NB = qft.GEV2_TO_NB


def dot(a, b):
    return qft.minkowski_dot(np.asarray(a), np.asarray(b))


def current(bar_spinor, spinor):
    """j^mu = bar_spinor gamma^mu spinor, bar_spinor already barred (a row)."""
    return np.array([bar_spinor @ G[mu] @ spinor for mu in range(4)])


def u_of(p, m, s):
    return qft.dirac_spinor_u(np.asarray(p)[1:], m, s)


def v_of(p, m, s):
    return qft.dirac_spinor_v(np.asarray(p)[1:], m, s)


def amplitude(p1, p2, p3, p4, m_e, m_mu, s1, s2, s3, s4, xi=1.0):
    """M / e^2 for e-(p1,s1) e+(p2,s2) -> mu-(p3,s3) mu+(p4,s4), photon
    propagator in a general covariant gauge: numerator g_{mu nu} - (1 - xi) q_mu q_nu / q^2."""
    s = dot(p1 + p2, p1 + p2)
    q_lower = METRIC @ (np.asarray(p1) + np.asarray(p2))
    j_e = current(qft.dirac_bar(v_of(p2, m_e, s2)), u_of(p1, m_e, s1))
    j_m = current(qft.dirac_bar(u_of(p3, m_mu, s3)), v_of(p4, m_mu, s4))
    numerator = METRIC - (1 - xi) * np.outer(q_lower, q_lower) / s
    return (j_e @ numerator @ j_m) / s


# --- helicity spinors (built here; the module quantizes spin along z) --------
def chi_helicity(p3, h):
    """Two-component spinor with sigma . p-hat chi = h chi, h = +1 or -1."""
    p3 = np.asarray(p3, dtype=float)
    n = p3 / np.linalg.norm(p3)
    sn = n[0] * qft.SIGMA_X + n[1] * qft.SIGMA_Y + n[2] * qft.SIGMA_Z
    w, vecs = np.linalg.eigh(sn)
    return vecs[:, int(np.argmin(np.abs(w - h)))]


def u_hel(p, m, h):
    p3 = np.asarray(p, dtype=float)[1:]
    e = math.sqrt(m * m + p3 @ p3)
    chi = chi_helicity(p3, h)
    sp = p3[0] * qft.SIGMA_X + p3[1] * qft.SIGMA_Y + p3[2] * qft.SIGMA_Z
    return np.concatenate([math.sqrt(e + m) * chi, sp @ chi / math.sqrt(e + m)])


def v_hel(p, m, h):
    """v = i gamma^2 u*: the spinor of an antiparticle of helicity h."""
    return 1j * G[2] @ np.conj(u_hel(p, m, h))


def gauss_legendre(f, a, b, n=40):
    x, w = np.polynomial.legendre.leggauss(n)
    xm, xr = (b + a) / 2, (b - a) / 2
    return xr * sum(wi * f(xm + xr * xi) for xi, wi in zip(x, w))


# ============================================================================
#  9.1 The theory and its Feynman rules
# ============================================================================

example("9.1", "Gauge covariance at a point")
p = np.array([1.3, 0.4, -0.2, 0.7])
p[0] = math.sqrt(0.5**2 + p[1:] @ p[1:])
u0 = u_of(p, 0.5, 0)
e_c = math.sqrt(4 * math.pi * ALPHA)


def psi(x):
    return u0 * np.exp(-1j * dot(p, x))


def a_lower(x):
    return np.array([0.3 * math.sin(x[0] + x[1]), 0.2 * math.cos(x[2]),
                     0.1 * x[3] ** 2, 0.5 * math.sin(x[1] * x[2])])


def gauge(x):
    return 0.7 * math.sin(x[0]) * math.cos(x[3]) + 0.2 * x[1]


def deriv(f, x, mu, h=1e-5):
    dx = np.zeros(4)
    dx[mu] = h
    return (f(x + dx) - f(x - dx)) / (2 * h)


x0 = np.array([0.4, -0.3, 0.8, 0.25])
psi_new = lambda x: np.exp(1j * gauge(x)) * psi(x)
a_new = lambda x: a_lower(x) - np.array([deriv(gauge, x, mu) for mu in range(4)]) / e_c
worst_cov, worst_plain = 0.0, 0.0
for mu in range(4):
    d_old = deriv(psi, x0, mu) + 1j * e_c * a_lower(x0)[mu] * psi(x0)
    d_new = deriv(psi_new, x0, mu) + 1j * e_c * a_new(x0)[mu] * psi_new(x0)
    worst_cov = max(worst_cov, np.max(np.abs(d_new - np.exp(1j * gauge(x0)) * d_old)))
    plain = deriv(psi_new, x0, mu) - np.exp(1j * gauge(x0)) * deriv(psi, x0, mu)
    worst_plain = max(worst_plain, np.max(np.abs(plain)))
dalpha = np.array([deriv(gauge, x0, mu) for mu in range(4)])
print(f"|e| = sqrt(4 pi alpha) = {e_c:.8f}")
print(f"max |D'psi' - e^(i lambda) D psi| over mu and components: {'< 1e-8' if worst_cov < 1e-8 else worst_cov}")
print(f"max |d psi' - e^(i lambda) d psi|  (no gauge field):     {worst_plain:.3f}")
CHECK_CLOSE(e_c, 0.30282212, 1e-8, "e = 0.30282212")
CHECK_CLOSE(e_c**2 / (4 * math.pi), ALPHA, 1e-15, "e^2/(4 pi) = alpha")
CHECK(worst_cov < 1e-8, "covariant derivative transforms like psi: %g", worst_cov)
CHECK_CLOSE(worst_plain, max(abs(dalpha[mu]) * np.max(np.abs(psi(x0))) for mu in range(4)), 1e-6,
            "ordinary derivative misses by |d alpha| |psi|")

example("9.2", "The current of a plane wave")
p = np.array([0.0, 0.3, -0.4, 1.2])
m = 0.5
p[0] = math.sqrt(m * m + p[1:] @ p[1:])
print(f"p = ({p[0]:.6f}, {p[1]}, {p[2]}, {p[3]}),  m = {m}")
worst = 0.0
for s in (0, 1):
    ju = current(qft.dirac_bar(u_of(p, m, s)), u_of(p, m, s))
    jv = current(qft.dirac_bar(v_of(p, m, s)), v_of(p, m, s))
    print(f"  s = {s}: u-bar gamma u = ({', '.join(f'{z.real:+.6f}' for z in ju)})")
    print(f"         v-bar gamma v = ({', '.join(f'{z.real:+.6f}' for z in jv)})")
    worst = max(worst, np.max(np.abs(ju - 2 * p)), np.max(np.abs(jv - 2 * p)))
print(f"2p = ({', '.join(f'{z:+.6f}' for z in 2 * p)})")
CHECK(worst < 1e-12, "u-bar gamma^mu u = v-bar gamma^mu v = 2 p^mu: %g", worst)
CHECK_CLOSE((qft.dirac_bar(u_of(p, m, 0)) @ u_of(p, m, 0)).real, 2 * m, 1e-12, "u-bar u = 2m")

# ============================================================================

example("9.3", "Which second-order terms contribute")
terms = [(a, b) for a in ("H_e", "H_mu") for b in ("H_e", "H_mu")]
useful = [t for t in terms if sorted(t) == ["H_e", "H_mu"]]
print(f"(H_e + H_mu)^2 has {len(terms)} ordered terms: {', '.join('x'.join(t) for t in terms)}")
print(f"terms with one electron vertex and one muon vertex: {len(useful)}")
print(f"weight {len(useful)}/2! = {Fraction(len(useful), math.factorial(2))}")
CHECK(len(terms) == 4 and len(useful) == 2, "two of four orderings contribute")
CHECK(Fraction(len(useful), 2) == 1, "the 1/2! cancels")

example("9.4", "The fermion propagator inverts the Dirac operator")
p_off = np.array([0.9, 0.2, -0.5, 0.3])
m = 0.4
ps = qft.feynman_slash(p_off)
prod = (ps - m * ONE) @ (ps + m * ONE)
p2 = dot(p_off, p_off)
print(f"p^2 = {p2:.4f}, m^2 = {m*m:.4f}  (off shell)")
print(f"(pslash - m)(pslash + m) = {p2 - m*m:.4f} x identity: max deviation {'< 1e-14' if np.max(np.abs(prod - (p2 - m*m) * ONE)) < 1e-14 else 'large'}")
sf = 1j * (ps + m * ONE) / (p2 - m * m)
check = (ps - m * ONE) @ sf
print(f"(pslash - m) S_F(p) = i x identity: {np.allclose(check, 1j * ONE, atol=1e-13)}")
CHECK(np.max(np.abs(prod - (p2 - m * m) * ONE)) < 1e-14, "(p-m)(p+m) = p^2 - m^2")
CHECK(np.allclose(check, 1j * ONE, atol=1e-13), "S_F is i over the Dirac operator")
CHECK_CLOSE(p2, 0.9**2 - 0.2**2 - 0.5**2 - 0.3**2, 1e-14, "p^2 by hand")

example("9.5", "Fermion operators anticommute")
c1, c2 = qft.jordan_wigner_annihilators(2)
vac = np.zeros(4, complex)
vac[0] = 1.0
s12 = qft.dagger(c1) @ qft.dagger(c2) @ vac
s21 = qft.dagger(c2) @ qft.dagger(c1) @ vac
print(f"b1+ b2+ |0> = {np.real(s12).round(3)}")
print(f"b2+ b1+ |0> = {np.real(s21).round(3)}")
print(f"sum = {np.max(np.abs(s12 + s21)):.1f}   |b1+ b1+ |0>| = {np.linalg.norm(qft.dagger(c1) @ qft.dagger(c1) @ vac):.1f}")
CHECK(np.allclose(s12, -s21) and np.linalg.norm(s12) > 0.5, "exchange gives a minus sign")
CHECK(np.allclose(qft.anticommutator(c1, qft.dagger(c2)), 0), "{b1, b2+} = 0")
CHECK(np.allclose(qft.dagger(c1) @ qft.dagger(c1), 0), "Pauli: (b+)^2 = 0")

# ============================================================================

example("9.6", "The annihilating pair as a circularly polarized source")
sqrt_s = 20.0
p1, p2, p3, p4 = qft.qed_cm_kinematics(sqrt_s, 0.0, 0.0, 0.0)
energy = sqrt_s / 2
for s1, s2 in ((0, 0), (1, 1), (0, 1)):
    j_e = current(qft.dirac_bar(v_of(p2, 0.0, s2)), u_of(p1, 0.0, s1))
    print(f"  e- spin {'up' if s1 == 0 else 'dn'}, e+ spin {'up' if s2 == 0 else 'dn'}: "
          f"v-bar gamma u / (2E) = ({', '.join(f'{round(z.real / (2*energy), 3) + 0.0:+.3f}{round(z.imag / (2*energy), 3) + 0.0:+.3f}i' for z in j_e)})")
j_uu = current(qft.dirac_bar(v_of(p2, 0.0, 0)), u_of(p1, 0.0, 0))
j_dd = current(qft.dirac_bar(v_of(p2, 0.0, 1)), u_of(p1, 0.0, 1))
j_ud = current(qft.dirac_bar(v_of(p2, 0.0, 1)), u_of(p1, 0.0, 0))
CHECK(np.allclose(j_uu / (2 * energy), [0, 1, 1j, 0], atol=1e-12), "up-up pair: (0, 1, i, 0) 2E")
CHECK(np.allclose(j_dd / (2 * energy), [0, -1, 1j, 0], atol=1e-12), "down-down pair: -(0, 1, -i, 0) 2E")
CHECK(np.allclose(j_ud, 0, atol=1e-12), "opposite spins (J_z = 0) do not annihilate")
j_du = current(qft.dirac_bar(v_of(p2, 0.0, 0)), u_of(p1, 0.0, 1))
CHECK(np.allclose(j_du, 0, atol=1e-12), "e- down, e+ up (J_z = 0) does not annihilate")
mfwd = abs(amplitude(p1, p2, p3, p4, 0.0, 0.0, 0, 0, 0, 0))
print(f"|M|/e^2 for all spins up at theta = 0: {mfwd:.6f}  (= 1 + cos 0)")
CHECK_CLOSE(mfwd, 2.0, 1e-12, "|M|/e^2 = 1 + cos theta = 2 forward")

example("9.7", "Gauge independence of the amplitude")
p1, p2, p3, p4 = qft.qed_cm_kinematics(0.5, M_E, M_MU, math.acos(0.3))
q_lower = METRIC @ (p1 + p2)
worst_ward = 0.0
worst_xi = 0.0
for s1 in (0, 1):
    for s2 in (0, 1):
        j_e = current(qft.dirac_bar(v_of(p2, M_E, s2)), u_of(p1, M_E, s1))
        worst_ward = max(worst_ward, abs(q_lower @ j_e))
        for s3 in (0, 1):
            for s4 in (0, 1):
                a1 = amplitude(p1, p2, p3, p4, M_E, M_MU, s1, s2, s3, s4, xi=1.0)
                for xi in (0.0, 3.0):
                    a2 = amplitude(p1, p2, p3, p4, M_E, M_MU, s1, s2, s3, s4, xi=xi)
                    worst_xi = max(worst_xi, abs(a2 - a1))
print(f"max |q_mu v-bar gamma^mu u| over the 4 electron spin pairs: {'< 1e-12' if worst_ward < 1e-12 else worst_ward}")
print(f"max change of M/e^2 between xi = 1 and xi = 0, 3:          {'< 1e-12' if worst_xi < 1e-12 else worst_xi}")
CHECK(worst_ward < 1e-12, "q . j_e = 0: %g", worst_ward)
CHECK(worst_xi < 1e-12, "M independent of xi: %g", worst_xi)

# ============================================================================
#  9.2 e+e- -> mu+mu-: the amplitude squared
# ============================================================================

example("9.8", "Kinematics in the centre-of-mass frame")
p1, p2, p3, p4 = qft.qed_cm_kinematics(0.5, M_E, M_MU, math.acos(0.3))
s, t, u = qft.mandelstam_invariants(p1, p2, p3, p4)
for name, v in (("p1", p1), ("p2", p2), ("p3", p3), ("p4", p4)):
    print(f"  {name} = ({', '.join(f'{round(float(z), 6) + 0.0:+.6f}' for z in v)})   p^2 = {dot(v, v):.6e}")
print(f"s = {s:.6f}  t = {t:.6f}  u = {u:.6f}  GeV^2")
print(f"s + t + u = {s + t + u:.8f} = 2 m_e^2 + 2 m_mu^2 = {2*M_E**2 + 2*M_MU**2:.8f}")
pi_, pf_ = math.sqrt(0.0625 - M_E**2), math.sqrt(0.0625 - M_MU**2)
CHECK_CLOSE(s, 0.25, 1e-14, "s = 0.25")
CHECK_CLOSE(t, M_E**2 + M_MU**2 - 2 * (0.0625 - pi_ * pf_ * 0.3), 1e-13, "t closed form")
CHECK_CLOSE(s + t + u, 2 * M_E**2 + 2 * M_MU**2, 1e-13, "s + t + u = sum m^2")
CHECK_CLOSE(dot(p3, p3), M_MU**2, 1e-13, "p3 on shell")

example("9.9", "Sixteen spin amplitudes at 20 GeV")
p1, p2, p3, p4 = qft.qed_cm_kinematics(20.0, M_E, M_MU, math.acos(0.6))
lab = ("up", "dn")
total, small = 0.0, 0
print("  e-  e+  |  mu- mu+:  up,up    up,dn    dn,up    dn,dn    (|M|^2/e^4)")
for s1 in (0, 1):
    for s2 in (0, 1):
        row = []
        for s3 in (0, 1):
            for s4 in (0, 1):
                a2 = abs(amplitude(p1, p2, p3, p4, M_E, M_MU, s1, s2, s3, s4)) ** 2
                total += a2
                small += a2 < 1e-6
                row.append(a2)
        print(f"  {lab[s1]}  {lab[s2]}  |          " + "  ".join(f"{z:7.4f}" for z in row))
print(f"sum/4 = {total/4:.8f};  entries below 1e-6: {small}")
CHECK_CLOSE(total / 4, qft.ee_mumu_msq_spinors(p1, p2, p3, p4, M_E, M_MU), 1e-12, "table = module spinor sum")
CHECK_CLOSE(total / 4, 1.36007145, 1e-8, "sum/4 = 1.36007145")
CHECK(small == 8, "eight entries vanish (J_z = 0 initial states): %d", small)

lam = qft.boost_matrix(0.7, (0.0, 1.0, 0.0))
pb = [lam @ v for v in (p1, p2, p3, p4)]
bo = qft.ee_mumu_msq_spinors(*pb, M_E, M_MU)
one_cm = abs(amplitude(p1, p2, p3, p4, M_E, M_MU, 0, 0, 0, 0)) ** 2
one_bo = abs(amplitude(*pb, M_E, M_MU, 0, 0, 0, 0)) ** 2
print(f"after a boost along y (rapidity 0.7): sum/4 = {bo:.8f};  up,up -> up,up entry = {one_bo:.4f}")
CHECK_CLOSE(bo, total / 4, 1e-12, "spin sum invariant under the boost")
CHECK(abs(one_bo - one_cm) > 0.01, "single z-spin amplitude is not invariant")

# ============================================================================

example("9.10", "Completeness relations")
p3vec = np.array([0.3, -0.2, 0.5])
m = 0.7
e = math.sqrt(m * m + p3vec @ p3vec)
pv = np.concatenate([[e], p3vec])
du = np.max(np.abs(qft.dirac_spin_sum(p3vec, m, "u") - (qft.feynman_slash(pv) + m * ONE)))
dv = np.max(np.abs(qft.dirac_spin_sum(p3vec, m, "v") - (qft.feynman_slash(pv) - m * ONE)))
print(f"max |sum u u-bar - (pslash + m)| = {'< 1e-14' if du < 1e-14 else du}")
print(f"max |sum v v-bar - (pslash - m)| = {'< 1e-14' if dv < 1e-14 else dv}")
tr = np.trace(qft.dirac_spin_sum(p3vec, m, "u")).real
print(f"Tr sum u u-bar = {tr:.6f} = 4m")
CHECK(du < 1e-14 and dv < 1e-14, "completeness relations")
CHECK_CLOSE(tr, 4 * m, 1e-13, "trace 4m")

example("9.11", "The trace theorems, with gamma^5")
worst2 = max(abs(np.trace(G[a] @ G[b]) - 4 * METRIC[a, b]) for a in range(4) for b in range(4))
worst4 = 0.0
worst_odd = 0.0
worst5 = 0.0
g = METRIC


def levi(a, b, c, d):
    perm = [a, b, c, d]
    if len(set(perm)) < 4:
        return 0
    sign, arr = 1, perm[:]
    for i in range(4):
        for j in range(3 - i):
            if arr[j] > arr[j + 1]:
                arr[j], arr[j + 1] = arr[j + 1], arr[j]
                sign = -sign
    return sign


for a in range(4):
    for b in range(4):
        for c in range(4):
            worst_odd = max(worst_odd, abs(np.trace(G[a] @ G[b] @ G[c])))
            for d in range(4):
                t4 = np.trace(G[a] @ G[b] @ G[c] @ G[d])
                want = 4 * (g[a, b] * g[c, d] - g[a, c] * g[b, d] + g[a, d] * g[b, c])
                worst4 = max(worst4, abs(t4 - want))
                t5 = np.trace(G[a] @ G[b] @ G[c] @ G[d] @ G5)
                worst5 = max(worst5, abs(t5 - (-4j * levi(a, b, c, d))))
t0123 = np.trace(G[0] @ G[1] @ G[2] @ G[3] @ G5)
print(f"Tr 1 = {np.trace(ONE):.0f};  Tr g^m g^n = 4 g^mn: max error < 1e-14")
print(f"Tr of 3 gammas: max |.| < 1e-14;  Tr of 4 gammas vs 4(gg - gg + gg): max error < 1e-14")
print(f"Tr g^0 g^1 g^2 g^3 g^5 = {t0123.real:+.0f}{t0123.imag:+.0f}i  = -4i eps^0123 with eps^0123 = +1")
print(f"all 256 Tr g^m g^n g^r g^s g^5 vs -4i eps^mnrs: max error < 1e-14")
CHECK(worst2 < 1e-14 and worst_odd < 1e-14 and worst4 < 1e-14, "trace theorems")
CHECK(abs(t0123 - (-4j)) < 1e-14, "sign of the gamma5 trace")
CHECK(worst5 < 1e-14, "gamma5 trace for all index sets")

example("9.12", "Two tensors and their contraction")
p1, p2, p3, p4 = qft.qed_cm_kinematics(0.5, M_E, M_MU, math.acos(0.3))
a_m = qft.feynman_slash(p2) - M_E * ONE
b_m = qft.feynman_slash(p1) + M_E * ONE
le = np.array([[np.trace(a_m @ G[i] @ b_m @ G[j]) for j in range(4)] for i in range(4)])
le_closed = 4 * (np.outer(p2, p1) + np.outer(p1, p2) - METRIC * (dot(p1, p2) + M_E**2))
c_m = qft.feynman_slash(p3) + M_MU * ONE
d_m = qft.feynman_slash(p4) - M_MU * ONE
lm = np.array([[np.trace(c_m @ G[i] @ d_m @ G[j]) for j in range(4)] for i in range(4)])
lm_closed = 4 * (np.outer(p3, p4) + np.outer(p4, p3) - METRIC * (dot(p3, p4) + M_MU**2))
contr = np.sum(le * (METRIC @ lm @ METRIC)).real
p13, p24, p14, p23, p12, p34 = dot(p1, p3), dot(p2, p4), dot(p1, p4), dot(p2, p3), dot(p1, p2), dot(p3, p4)
formula = 32 * (p13 * p24 + p14 * p23 + M_MU**2 * p12 + M_E**2 * p34 + 2 * M_E**2 * M_MU**2)
print(f"L_e^(mu nu): numerical trace vs 4[p2 p1 + p1 p2 - g(p1.p2 + m_e^2)]: max error < 1e-14")
print(f"L_mu^(mu nu): numerical trace vs closed form:                       max error < 1e-14")
print(f"L_e^(mu nu) L_mu,(mu nu) = {contr:.10f} GeV^4")
print(f"32[(p1.p3)(p2.p4) + (p1.p4)(p2.p3) + m_mu^2 p1.p2 + m_e^2 p3.p4 + 2 m_e^2 m_mu^2] = {formula:.10f}")
CHECK(np.max(np.abs(le - le_closed)) < 1e-14, "electron tensor")
CHECK(np.max(np.abs(lm - lm_closed)) < 1e-14, "muon tensor")
CHECK_CLOSE(contr, formula, 1e-13, "contraction = 32[...]")

# ============================================================================


def msq_formula(p1, p2, p3, p4, m_e, m_mu):
    """(8 e^4/s^2)[(p1.p3)(p2.p4) + (p1.p4)(p2.p3) + m_mu^2 p1.p2 + m_e^2 p3.p4 + 2 m_e^2 m_mu^2], e = 1."""
    s = dot(p1 + p2, p1 + p2)
    return 8 / s**2 * (dot(p1, p3) * dot(p2, p4) + dot(p1, p4) * dot(p2, p3)
                       + m_mu**2 * dot(p1, p2) + m_e**2 * dot(p3, p4) + 2 * m_e**2 * m_mu**2)


example("9.13", "Three methods, one number")
print("  sqrt(s)  cos(th)   16 spinor amplitudes   numerical traces   dot-product formula")
expect = {0.22: 1.96055655, 0.5: 1.25254723, 20.0: 1.36007145}
for rs, c in ((0.22, -0.7), (0.5, 0.3), (20.0, 0.6)):
    p = qft.qed_cm_kinematics(rs, M_E, M_MU, math.acos(c))
    a_s = qft.ee_mumu_msq_spinors(*p, M_E, M_MU)
    a_t = qft.ee_mumu_msq_traces(*p, M_E, M_MU)
    a_f = msq_formula(*p, M_E, M_MU)
    print(f"  {rs:7.2f}  {c:6.2f}  {a_s:20.8f}  {a_t:17.8f}  {a_f:20.8f}")
    CHECK_CLOSE(a_s, a_f, 1e-12, "spinors = formula")
    CHECK_CLOSE(a_t, a_f, 1e-12, "traces = formula")
    CHECK_CLOSE(a_s, expect[rs], 1e-8, "quoted value")

example("9.14", "The massless limit and its mass corrections")
c = 0.6
p = qft.qed_cm_kinematics(20.0, M_E, M_MU, math.acos(c))
s, t, u = qft.mandelstam_invariants(*p)
exact = qft.ee_mumu_msq_spinors(*p, M_E, M_MU)
massless = qft.ee_mumu_msq_massless(s, t, u)
r = 4 * M_MU**2 / s
print(f"20 GeV, cos 0.6:  exact {exact:.8f}   massless 2(t^2 + u^2)/s^2 {massless:.6f}   1 + cos^2 = {1 + c*c:.2f}")
print(f"r = 4 m_mu^2/s = {r:.4e}")
print(f"exact - (1 + cos^2)          = {exact - (1 + c*c):.4e};  r sin^2   = {r * (1 - c*c):.4e}")
print(f"(1 + cos^2) - massless       = {(1 + c*c) - massless:.4e};  r(1 + cos^2) = {r * (1 + c*c):.4e}")
print(f"exact - massless             = {exact - massless:.4e};  2r         = {2 * r:.4e}")
print(f"gap / (r sin^2) = {(exact - massless) / (r * (1 - c * c)):.3f} = 2/sin^2 = {2 / (1 - c * c):.3f}")
CHECK_CLOSE(massless, 1.359848, 1e-6, "massless value 1.359848")
CHECK_CLOSE(exact - (1 + c * c), r * (1 - c * c), 1e-8, "excess r sin^2 (m_e terms ~1e-9)")
CHECK_CLOSE((1 + c * c) - massless, r * (1 + c * c), 1e-7, "shortfall r(1+c^2) (r^2 and m_e terms ~1e-8)")
CHECK_CLOSE(exact - massless, 2 * r, 1e-7, "gap 2r")
CHECK_CLOSE((exact - massless) / (r * (1 - c * c)), 2 / (1 - c * c), 1e-3, "gap is 2/sin^2 = 3.1 times r sin^2")
CHECK_CLOSE(round(2 / (1 - c * c), 1), 3.1, 1e-12, "3.1 times at cos 0.6")
tt, uu = -s / 2 * (1 - c), -s / 2 * (1 + c)
CHECK_CLOSE(qft.ee_mumu_msq_massless(s, tt, uu), 1 + c * c, 1e-14, "massless kinematics give 1 + cos^2 exactly")

# ============================================================================
#  9.3 Angular distribution and cross section
# ============================================================================

example("9.15", "The differential cross section at 20 GeV")
rs, c = 20.0, 0.6
d_closed = qft.ee_mumu_dcs(rs, c)
d_general = qft.dsigma_domega_cm(1 + c * c, rs, 0.0, 0.0) * (4 * math.pi * ALPHA) ** 2
print(f"dsigma/dOmega(cos 0.6) = {d_closed:.6e} GeV^-2/sr = {d_closed * NB * 1e3:.4f} pb/sr")
print(f"from |M|^2 |p_f| / (64 pi^2 s |p_i|) with |M|^2 = e^4(1 + cos^2): {d_general * NB * 1e3:.4f} pb/sr")
ratio = qft.ee_mumu_dcs(rs, 1.0) / qft.ee_mumu_dcs(rs, 0.0)
print(f"forward / 90 degrees = {ratio:.4f}")
CHECK_CLOSE(d_general, d_closed, 1e-13, "general 2->2 formula = alpha^2(1+c^2)/(4s)")
CHECK_CLOSE(d_closed, ALPHA**2 * 1.36 / (4 * 400), 1e-13, "alpha^2 (1 + cos^2)/(4s) by hand")
CHECK_CLOSE(ratio, 2.0, 1e-14, "forward/90 = 2")

example("9.16", "The total cross section in nanobarns")
hbarc_gev_fm = qft.HBAR * qft.C_LIGHT / (1e9 * qft.EV) * 1e15
gev2_mb = hbarc_gev_fm**2 * 10
print(f"hbar c = {hbarc_gev_fm * 1e3:.6f} MeV fm;  1 GeV^-2 = (hbar c)^2 = {gev2_mb:.6f} mb")
sig_s = qft.ee_mumu_sigma(1.0) * NB
quad = integrate.quad(lambda x: 2 * math.pi * qft.ee_mumu_dcs(1.0, x), -1, 1, epsrel=1e-13)[0] * NB
print(f"sigma * s = {sig_s:.4f} nb GeV^2 (4 pi alpha^2/3);  quad of 1 + cos^2: {quad:.4f}")
s20 = qft.ee_mumu_sigma(20.0) * NB
print(f"sigma(sqrt s = 20 GeV) = {s20:.4f} nb")
CHECK_CLOSE(gev2_mb, 0.3893793722, 1e-9, "GeV^-2 in mb (PDG 0.3893793721)")
CHECK_CLOSE(gev2_mb * 1e6, NB, 1e-12, "module constant")
CHECK_CLOSE(sig_s, quad, 1e-10, "closed form vs angular integral")
CHECK_CLOSE(sig_s, 4 * math.pi * ALPHA**2 / 3 * 0.3893793722e6, 1e-8, "86.85 nb GeV^2")
CHECK_CLOSE(s20, sig_s / 400, 1e-12, "1/s scaling")
CHECK_CLOSE(s20, 0.2171, 1e-4, "0.2171 nb")

# ============================================================================

example("9.17", "Helicity spinors are chirality eigenstates at high energy")
p1, p2, p3, p4 = qft.qed_cm_kinematics(20.0, M_E, M_MU, math.acos(0.6))
print("  spinor        chirality c   |gamma5 psi - c psi| / |psi|")
res = {}
for name, f, pp, mm, h, sign in (("u(e-, h=+)", u_hel, p1, M_E, +1, +1), ("u(e-, h=-)", u_hel, p1, M_E, -1, -1),
                                  ("v(e+, h=+)", v_hel, p2, M_E, +1, -1), ("v(e+, h=-)", v_hel, p2, M_E, -1, +1),
                                  ("u(mu-, h=+)", u_hel, p3, M_MU, +1, +1), ("v(mu+, h=+)", v_hel, p4, M_MU, +1, -1)):
    sp = f(pp, mm, h)
    rr = np.linalg.norm(G5 @ sp - sign * sp) / np.linalg.norm(sp)
    res[name] = rr
    print(f"  {name:12s}  {sign:+d}            {rr:.2e}")
print(f"m/E for e: {M_E / 10:.2e};  for mu: {M_MU / 10:.2e}")
for name, mm, pp in (("u(e-, h=+)", M_E, p1), ("v(e+, h=+)", M_E, p2), ("u(mu-, h=+)", M_MU, p3), ("v(mu+, h=+)", M_MU, p4)):
    e_ = pp[0]
    CHECK_CLOSE(res[name], math.sqrt(2 * (1 - math.sqrt(e_**2 - mm**2) / e_)), 1e-9, "residual = sqrt(2(1 - |p|/E)) ~ m/E")
CHECK(res["u(mu-, h=+)"] < 1.1 * M_MU / 10 and res["u(e-, h=+)"] < 1.1 * M_E / 10, "residuals of order m/E")

example("9.18", "Four helicity amplitudes")
c = 0.6
p1, p2, p3, p4 = qft.qed_cm_kinematics(20.0, 0.0, 0.0, math.acos(c))
hl = {+1: "R", -1: "L"}
print("  e- e+ -> mu- mu+     |M|^2/e^4")
total, nonzero = 0.0, 0
for h1 in (+1, -1):
    for h2 in (+1, -1):
        for h3 in (+1, -1):
            for h4 in (+1, -1):
                j_e = current(qft.dirac_bar(v_hel(p2, 0.0, h2)), u_hel(p1, 0.0, h1))
                j_m = current(qft.dirac_bar(u_hel(p3, 0.0, h3)), v_hel(p4, 0.0, h4))
                a2 = abs((j_e @ METRIC @ j_m) / 400.0) ** 2
                total += a2
                if a2 > 1e-12:
                    nonzero += 1
                    print(f"  {hl[h1]}  {hl[h2]}  ->  {hl[h3]}   {hl[h4]}        {a2:.6f}")
                    want = (1 + c) ** 2 if h1 == h3 else (1 - c) ** 2
                    CHECK_CLOSE(a2, want, 1e-12, "(1 +- cos)^2")
                    CHECK(h1 == -h2 and h3 == -h4, "opposite helicities")
print(f"nonzero: {nonzero} of 16;  (1 + c)^2 = {(1 + c)**2:.2f}, (1 - c)^2 = {(1 - c)**2:.2f};  sum/4 = {total / 4:.6f}")
CHECK(nonzero == 4, "four nonzero amplitudes")
CHECK_CLOSE(total / 4, 1 + c * c, 1e-12, "sum/4 = 1 + cos^2")

example("9.19", "Rotation functions d^1")
sq2 = math.sqrt(2)
jy = np.array([[0, 1, 0], [-1, 0, 1], [0, -1, 0]], dtype=complex) / (sq2 * 1j)   # basis m = +1, 0, -1
th = math.acos(0.6)
d = linalg.expm(-1j * th * jy).real
print(f"theta = {math.degrees(th):.4f} deg (cos = 0.6)")
print(f"d^1_(1,1)  = {d[0, 0]:.6f}   (1 + cos)/2 = {(1 + 0.6) / 2:.6f}")
print(f"d^1_(1,-1) = {d[0, 2]:.6f}   (1 - cos)/2 = {(1 - 0.6) / 2:.6f}")
print(f"d^1_(1,0)  = {d[0, 1]:.6f}   -sin/sqrt2  = {-math.sin(th) / sq2:.6f}")
print(f"(1 + c)^2 + (1 - c)^2 = {(1.6)**2 + 0.4**2:.2f} = 2(1 + c^2) = {2 * 1.36:.2f}")
CHECK_CLOSE(d[0, 0], 0.8, 1e-13, "d11")
CHECK_CLOSE(d[0, 2], 0.2, 1e-13, "d1-1")
CHECK_CLOSE(d[0, 1], -math.sin(th) / sq2, 1e-13, "d10")
CHECK_CLOSE(1.6**2 + 0.4**2, 2 * 1.36, 1e-14, "identity")

example("9.20", "No forward-backward asymmetry")
rs = 0.5


def msq_cos(x, rs=rs):
    return qft.ee_mumu_msq_spinors(*qft.qed_cm_kinematics(rs, M_E, M_MU, math.acos(x)), M_E, M_MU)


fwd = gauss_legendre(msq_cos, 0.0, 1.0, 20)
bwd = gauss_legendre(msq_cos, -1.0, 0.0, 20)
afb = (fwd - bwd) / (fwd + bwd)
print(f"sqrt(s) = 0.5 GeV, masses kept, 16 spinor amplitudes, 20-point Gauss-Legendre per hemisphere")
print(f"forward {fwd:.10f}   backward {bwd:.10f}")
print(f"A_FB = {'below 1e-12 in magnitude' if abs(afb) < 1e-12 else afb}")
CHECK(abs(afb) < 1e-12, "A_FB = 0: %g", afb)
r5 = 4 * M_MU**2 / 0.25
CHECK_CLOSE(fwd + bwd, 2 * (1 + r5 + (1 - r5) / 3), 1e-5, "integral of 1 + r + (1-r)c^2 (m_e terms ~1e-6)")

# ============================================================================

example("9.21", "The threshold factor")
rs = 0.25
beta = math.sqrt(1 - 4 * M_MU**2 / rs**2)
closed = beta * (3 - beta**2) / 2
sig_m = qft.ee_mumu_sigma(rs, M_MU)
sig_0 = qft.ee_mumu_sigma(rs)
e4 = (4 * math.pi * ALPHA) ** 2
sig_num = qft.cross_section_2to2(
    lambda x: e4 * qft.ee_mumu_msq_spinors(*qft.qed_cm_kinematics(rs, 0.0, M_MU, math.acos(x)), 0.0, M_MU),
    rs, 0.0, M_MU)
print(f"sqrt(s) = {rs} GeV: beta = {beta:.6f}")
print(f"sigma/sigma(m = 0) = beta(3 - beta^2)/2 = {sig_m / sig_0:.6f}")
print(f"sigma from 16 spinor amplitudes, integrated: {sig_num * NB:.6f} nb;  closed form: {sig_m * NB:.6f} nb")
CHECK_CLOSE(sig_m / sig_0, closed, 1e-13, "ratio")
CHECK_CLOSE(sig_m / sig_0, 0.725232, 1e-6, "0.725232")
CHECK_CLOSE(sig_num, sig_m, 1e-10, "spinor integral = closed form")

example("9.22", "From isotropic to 1 + cos^2(theta)")
rs, c = 0.25, 0.6
p1, p2, p3, p4 = qft.qed_cm_kinematics(rs, 0.0, M_MU, math.acos(c))
r = 4 * M_MU**2 / rs**2
print(f"sqrt(s) = {rs} GeV, cos 0.6, e-_R e+_L initial state, r = 4 m_mu^2/s = {r:.6f}")
j_e = current(qft.dirac_bar(v_hel(p2, 0.0, -1)), u_hel(p1, 0.0, +1))
for h3, h4, want, label in ((+1, -1, (1 + c) ** 2, "(1 + cos)^2"), (-1, +1, (1 - c) ** 2, "(1 - cos)^2"),
                            (+1, +1, r * (1 - c * c), "r sin^2"), (-1, -1, r * (1 - c * c), "r sin^2")):
    j_m = current(qft.dirac_bar(u_hel(p3, M_MU, h3)), v_hel(p4, M_MU, h4))
    a2 = abs((j_e @ METRIC @ j_m) / rs**2) ** 2
    print(f"  mu-_{hl[h3]} mu+_{hl[h4]}: |M|^2/e^4 = {a2:.6f}   {label} = {want:.6f}")
    CHECK_CLOSE(a2, want, 1e-12, "massive helicity amplitude")
print("  sqrt(s)    beta     forward/90deg   2/(1 + 4m^2/s)")
for rs in (0.215, 0.25, 0.5, 20.0):
    r = 4 * M_MU**2 / rs**2
    ratio = qft.ee_mumu_dcs(rs, 1.0, M_MU) / qft.ee_mumu_dcs(rs, 0.0, M_MU)
    print(f"  {rs:7.3f}  {math.sqrt(1 - r):.4f}  {ratio:12.4f}  {2 / (1 + r):14.4f}")
    p0 = qft.qed_cm_kinematics(rs, 0.0, M_MU, 0.0)
    p90 = qft.qed_cm_kinematics(rs, 0.0, M_MU, math.pi / 2)
    ratio_sp = qft.ee_mumu_msq_spinors(*p0, 0.0, M_MU) / qft.ee_mumu_msq_spinors(*p90, 0.0, M_MU)
    CHECK_CLOSE(ratio_sp, 2 / (1 + r), 1e-12, "spinor ratio forward/90")
    CHECK_CLOSE(ratio, 2 / (1 + r), 1e-12, "dcs ratio forward/90")

# ============================================================================
#  9.4 Quarks, colour and the R-ratio
# ============================================================================

example("9.23", "Quark pairs at the Upsilon(4S)")
rs = 10.58
smm = qft.ee_mumu_sigma(rs) * NB
print(f"sigma(mu mu) at {rs} GeV = {smm:.4f} nb")
tot = Fraction(0)
for q in "udsc":
    w = 3 * qft.QUARK_CHARGES[q] ** 2
    tot += w
    print(f"  {q} qbar: N_c Q^2 = {str(w):4s}  sigma = {float(w) * smm:.4f} nb")
print(f"  udsc continuum: {str(tot)} x sigma(mu mu) = {float(tot) * smm:.4f} nb  (no colour: {float(tot) / 3 * smm:.4f} nb)")
CHECK(tot == Fraction(10, 3), "udsc weight 10/3")
CHECK_CLOSE(smm, 86.8545 / rs**2, 1e-5, "sigma(mu mu)")
CHECK_CLOSE(float(tot) * smm, 10 / 3 * 86.8545 / rs**2, 1e-5, "continuum")

example("9.24", "The R staircase")
print("R = N_c sum Q_q^2:")
for fl, want in (("uds", Fraction(2)), ("udsc", Fraction(10, 3)), ("udscb", Fraction(11, 3))):
    rr = qft.r_ratio(fl)
    r1 = qft.r_ratio(fl, n_colours=1)
    print(f"  {fl:6s} R = {str(rr):5s} = {float(rr):.4f}   without colour: {r1}")
    CHECK(rr == want, "R(%s)", fl)
    CHECK(rr == 3 * r1, "colour factor 3 for %s", fl)
CHECK(qft.r_ratio("udscbt") == 5, "with top: 5")

example("9.25", "The leading QCD correction")
for fl, a_s in (("udscb", 0.18), ("uds", 0.30)):
    rr = float(qft.r_ratio(fl))
    print(f"  {fl:6s} alpha_s = {a_s:.2f}: R = {rr:.4f} x (1 + alpha_s/pi) = {rr * (1 + a_s / math.pi):.4f}")
CHECK_CLOSE(11 / 3 * (1 + 0.18 / math.pi), 3.8767, 1e-4, "udscb with 0.18")
CHECK_CLOSE(2 * (1 + 0.3 / math.pi), 2.1910, 1e-4, "uds with 0.30")

# ============================================================================

example("9.26", "What colour does to the hadron rate")
for rs in (2.0, 10.0, 30.0):
    fl = "uds" if rs < 3 else ("udsc" if rs < 10.5 else "udscb")
    smm = qft.ee_mumu_sigma(rs) * NB
    rr, r1 = qft.r_ratio(fl), qft.r_ratio(fl, n_colours=1)
    print(f"  sqrt(s) = {rs:4.1f} GeV ({fl:5s}): sigma(hadrons) = {float(rr) * smm:.4f} nb   without colour {float(r1) * smm:.4f} nb")
    CHECK_CLOSE(float(rr) * smm / (float(r1) * smm), 3.0, 1e-14, "factor 3")
CHECK_CLOSE(2 * 86.8545 / 4, 43.427, 1e-4, "2 GeV hadrons")

example("9.27", "The Z boson and the asymmetry")
gf, mz = qft.G_FERMI, qft.M_Z_GEV
pref = 3 * math.sqrt(2) * gf * mz**2 / (32 * math.pi * ALPHA)
sw2 = 0.2312
gl, gr = -0.5 + sw2, sw2
print(f"G_F = {gf:.7e} GeV^-2, M_Z = {mz} GeV")
print("  sqrt(s)   s/(s - M_Z^2)   A_FB leading    A_FB full gamma+Z (sin^2 = 0.2312)")
for rs in (10.58, 35.0, 58.0):
    s = rs * rs
    chi = s / (s - mz * mz)
    lead = pref * chi
    rz = math.sqrt(2) * gf * mz**2 / (math.pi * ALPHA) * chi   # (g^2/c_W^2) s / (e^2 (s - M_Z^2))
    amp = {(i, j): 1 + i * j * rz for i in (gl, gr) for j in (gl, gr)}
    a_f = amp[(gl, gl)] ** 2 + amp[(gr, gr)] ** 2
    a_b = amp[(gl, gr)] ** 2 + amp[(gr, gl)] ** 2
    full = 0.75 * (a_f - a_b) / (a_f + a_b)
    print(f"  {rs:6.2f}  {chi:14.5f}  {lead:13.4f}  {full:13.4f}")
    if rs == 35.0:
        CHECK_CLOSE(lead, -0.0969, 2e-4, "leading A_FB at 35 GeV")
        CHECK_CLOSE(full, lead, 0.1 * abs(lead), "full within 10% of leading")
        CHECK_CLOSE(lead, -3 * gf * s / (16 * math.sqrt(2) * math.pi * ALPHA) * mz**2 / (mz**2 - s), 1e-12, "two forms")
pole = (1 / complex(mz**2 - mz**2, mz * 2.4952)).real
print(f"Re 1/(s - M_Z^2 + i M_Z Gamma_Z) at s = M_Z^2: {pole:.1f}")
CHECK(abs(pole) < 1e-15, "interference vanishes on the pole")

# ============================================================================
print("\n--- Exercise answers")
v_coul = ALPHA * qft.HBARC_MEV_FM / 1e5 * 1e6           # alpha hbar c / (1 Angstrom) in eV
print(f"9.2: Coulomb energy at 1 Angstrom = -{v_coul:.2f} eV")
CHECK_CLOSE(v_coul, 14.40, 1e-3, "14.40 eV")
print(f"9.14: m_e^2/s at 20 GeV = {(M_E / 20) ** 2:.2e}")
CHECK_CLOSE((M_E / 20) ** 2, 6.5e-10, 0.01, "m_e^2/s")
s1058 = qft.ee_mumu_sigma(10.58) * NB
print(f"9.15: sigma(10.58 GeV) = {s1058:.3f} nb; pairs per ab^-1 = {s1058 * 1e3 * 1e6:.2e}")
CHECK_CLOSE(s1058, 0.776, 1e-3, "Upsilon(4S) 0.776 nb")
CHECK_CLOSE(s1058 * 1e9, 7.76e8, 1e-3, "7.8e8 pairs per ab^-1")
c43 = 4 * math.pi * ALPHA**2 / 3
print(f"9.16: 4 pi alpha^2/3 = {c43:.4e} -> {c43 * 0.38938e6:.2f} nb GeV^2")
CHECK_CLOSE(c43, 2.2306e-4, 1e-4, "4 pi alpha^2 / 3")
print(f"9.17: sqrt(s) for 1 nb = {math.sqrt(sig_s):.3f} GeV; for 1 fb = {math.sqrt(sig_s * 1e6) / 1e3:.2f} TeV")
CHECK_CLOSE(math.sqrt(sig_s * 1e6) / 1e3, 9.32, 1e-3, "9.3 TeV")
b = math.sqrt(1 - 1 / 1.21)
print(f"9.20: beta at 1.1 x 2 m_mu = {b:.4f}; fraction = {b * (3 - b * b) / 2:.4f}")
CHECK_CLOSE(b, 0.4166, 1e-4, "beta 0.4166")
CHECK_CLOSE(b * (3 - b * b) / 2, 0.5887, 1e-4, "fraction 0.5887")
CHECK_CLOSE(qft.ee_mumu_sigma(1.1 * 2 * M_MU, M_MU) / qft.ee_mumu_sigma(1.1 * 2 * M_MU), 0.5887, 1e-4, "module fraction")
print(f"9.22: scalar pairs at high energy / mu pairs = {(math.pi / 3) / (4 * math.pi / 3):.2f}")
CHECK_CLOSE(integrate.quad(lambda x: 1 + x * x, -1, 1)[0] * 2 * math.pi, 16 * math.pi / 3, 1e-13, "16 pi/3")
rq = float(qft.r_ratio("udsc")) * (1 + 0.2 / math.pi)
print(f"9.23: R(udsc)(1 + 0.2/pi) = {rq:.3f}")
CHECK_CLOSE(rq, 3.546, 1e-3, "R with QCD 3.546")
r_nc4 = qft.r_ratio("uds", n_colours=4)
print(f"9.25: R(uds) with 4 colours = {r_nc4}; x 1.09: {float(r_nc4) * 1.09:.2f}; 3 colours x 1.09: {2 * 1.09:.2f}")
CHECK(r_nc4 == Fraction(8, 3), "N_c = 4")

sys.exit(book_finish(9))
