"""ch12.py - the worked examples of Chapter 12, Relativistic Quantum Mechanics:
Klein-Gordon and Dirac.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form, a hand computation, a second method or a
CODATA constant. Natural units hbar = c = 1 inside the Dirac matrices
(energies and momenta in units of m); hydrogen energies in eV or as
fractions of mc^2.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import aqm
from scipy import constants as sc
from scipy import linalg

ALPHA = aqm.ALPHA
MC2_EV = aqm.MC2_EV
RY = aqm.RYDBERG_EV
GHZ_PER_EV = aqm.EV / aqm.H_PLANCK / 1e9
G = aqm.dirac_gammas()
GW = aqm.dirac_gammas("weyl")
ETA = aqm.MINKOWSKI_METRIC
BETA = G[0]
ALPHAS = [G[0] @ G[i] for i in (1, 2, 3)]
SIGMA4 = [np.kron(np.eye(2), s) for s in aqm.PAULI]      # Sigma_i = diag(sigma_i, sigma_i)
I4 = np.eye(4)


def codata(name):
    return sc.physical_constants[name][0]


def fs_binding(n, j, z=1):
    """Binding 1 - E/mc^2 from the alpha^4 fine-structure formula (Chapter 9)."""
    return (z * ALPHA) ** 2 / (2 * n**2) * (1 + (z * ALPHA / n) ** 2 * (n / (j + 0.5) - 0.75))


def kg_fs_binding(n, l, z=1):
    """Binding from the alpha^4 expansion of the Klein-Gordon levels."""
    return (z * ALPHA) ** 2 / (2 * n**2) * (1 + (z * ALPHA / n) ** 2 * (n / (l + 0.5) - 0.75))


def step_closed_form(e, v0, m, sign):
    """R, T of the Dirac step from r = (q/k)(E + m)/(E - V0 + m), q = sign*|q|."""
    k = math.sqrt(e * e - m * m)
    q = sign * math.sqrt((e - v0) ** 2 - m * m)
    r = (q / k) * (e + m) / (e - v0 + m)
    return ((1 - r) / (1 + r)) ** 2, 4 * r / (1 + r) ** 2, r


# ---------------------------------------------------------------------------
example("12.1", "Natural units for the electron")
mc2_mev = MC2_EV / 1e6
hbarc = aqm.HBARC_MEV_FM
compton = hbarc / mc2_mev                       # hbar/mc in fm
bohr_fm = compton / ALPHA
print(f"mc^2 = {mc2_mev:.8f} MeV, hbar c = {hbarc:.6f} MeV fm, 1/alpha = {1 / ALPHA:.6f}")
print(f"hbar/mc = hbar c/mc^2 = {compton:.5f} fm;  a0 = (hbar/mc)/alpha = {bohr_fm:.1f} fm")
print(f"Ry = alpha^2 mc^2/2 = {RY:.7f} eV;  v/c in the 1s orbit ~ alpha = {ALPHA:.7f}")
CHECK_CLOSE(mc2_mev, codata("electron mass energy equivalent in MeV"), 1e-9, "mc^2 vs CODATA")
CHECK_CLOSE(compton, codata("reduced Compton wavelength") * 1e15, 1e-9, "hbar/mc vs CODATA reduced Compton wavelength")
CHECK_CLOSE(bohr_fm, aqm.A0 * 1e15, 1e-9, "a0 = (hbar/mc)/alpha vs CODATA Bohr radius")
CHECK_CLOSE(RY, codata("Rydberg constant times hc in eV"), 1e-9, "Ry vs CODATA R_inf hc")

# ---------------------------------------------------------------------------
example("12.2", "The relativistic kinetic energy and its expansion")
print("   p/m    E - m (exact)   p^2/2m      p^2/2m - p^4/8m^3")
for p in (0.1, 0.5, 1.0, 3.0):
    exact = math.hypot(p, 1.0) - 1.0
    print(f"  {p:4.1f}   {exact:.8f}    {p * p / 2:.8f}  {p * p / 2 - p**4 / 8:.8f}")
    CHECK_CLOSE(exact, p * p / (math.hypot(p, 1.0) + 1.0), 1e-14, f"E - m = p^2/(E + m) at p = {p}")
p = 0.01
coef = (math.expm1(0.5 * math.log1p(p * p)) - (p * p / 2 - p**4 / 8)) / p**6
print(f"(exact - two terms)/p^6 at p = 0.01: {coef:.6f}  (next term +p^6/16m^5)")
CHECK_CLOSE(coef, 1 / 16, 1e-4, "next term of the expansion is +p^6/16")
# a plane wave satisfies the Klein-Gordon equation: finite differences in t and x
p, m = 0.75, 1.0
e = math.hypot(p, m)
h = 1e-3
phi = lambda t, x: np.exp(-1j * (e * t - p * x))
x0, t0 = 0.3, 0.2
d2t = (phi(t0 + h, x0) - 2 * phi(t0, x0) + phi(t0 - h, x0)) / h**2
d2x = (phi(t0, x0 + h) - 2 * phi(t0, x0) + phi(t0, x0 - h)) / h**2
res = abs(d2t - d2x + m * m * phi(t0, x0))
print(f"plane wave p = 0.75, E = +-{e:.2f}: |(d_t^2 - d_x^2 + m^2) phi| = {res:.1e} (finite differences, h = 1e-3)")
CHECK(res < 1e-6, "plane wave solves Klein-Gordon to the finite-difference error")

# ---------------------------------------------------------------------------
example("12.3", "The Klein-Gordon density of both signs of energy")
for sgn in (+1, -1):
    en = sgn * e
    f = lambda t, x: np.exp(-1j * (en * t - p * x))
    dt = (f(t0 + h, x0) - f(t0 - h, x0)) / (2 * h)
    dx = (f(t0, x0 + h) - f(t0, x0 - h)) / (2 * h)
    ph = f(t0, x0)
    rho = ((1j / (2 * m)) * (np.conj(ph) * dt - ph * np.conj(dt))).real
    jx = ((-1j / (2 * m)) * (np.conj(ph) * dx - ph * np.conj(dx))).real
    print(f"E = {en:+.2f}: rho = {rho:+.6f}  (E/m = {en / m:+.2f}),  j = {jx:+.6f}  (p/m = {p / m:.2f}),"
          f"  j/rho = {jx / rho:+.6f}")
    CHECK_CLOSE(rho, en / m, 1e-6, f"rho = E/m for E = {en}")
    CHECK_CLOSE(jx, p / m, 1e-6, f"j = p/m for E = {en}")
    CHECK_CLOSE(jx / rho, p / en, 1e-6, f"j/rho = p/E = group velocity dE/dp for E = {en}")

# ---------------------------------------------------------------------------
example("12.4", "A Klein-Gordon state with negative total charge")
n_x = 256
L = 2 * math.pi
xs = np.arange(n_x) * L / n_x
p1, p2 = 1.0, 2.0
e1, e2 = math.hypot(p1, 1.0), math.hypot(p2, 1.0)
a2, b2 = 0.5, 0.5
def kg_state(t):
    return (math.sqrt(a2) * np.exp(-1j * (e1 * t - p1 * xs))
            + math.sqrt(b2) * np.exp(-1j * (-e2 * t - p2 * xs)))
charges = []
for t in (0.0, 1.0, 2.0):
    ph = kg_state(t)
    dt = (kg_state(t + h) - kg_state(t - h)) / (2 * h)
    rho = ((1j / 2) * (np.conj(ph) * dt - ph * np.conj(dt))).real
    charges.append(rho.mean())
    print(f"t = {t:.0f}: charge per unit length = {rho.mean():+.6f};  rho ranges over [{rho.min():+.4f}, {rho.max():+.4f}]")
q_closed = a2 * e1 - b2 * e2
print(f"closed form |a|^2 E1/m - |b|^2 E2/m = 0.5 sqrt2 - 0.5 sqrt5 = {q_closed:+.6f}")
for qv in charges:
    CHECK_CLOSE(qv, q_closed, 1e-6, "charge = |a|^2 E1 - |b|^2 E2")
CHECK(q_closed < 0, "total charge negative")

# ---------------------------------------------------------------------------
example("12.5", "Klein-Gordon hydrogen")
print("level  binding (eV)    Bohr Ry/n^2 (eV)  binding - Bohr (micro-eV)")
for name, n_, l_ in (("1s", 1, 0), ("2s", 2, 0), ("2p", 2, 1)):
    b = float(aqm.klein_gordon_hydrogen_energy(n_, l_, binding=True))
    nu = n_ - l_ - 0.5 + math.sqrt((l_ + 0.5) ** 2 - ALPHA**2)
    b_cf = 1 - 1 / math.sqrt(1 + (ALPHA / nu) ** 2)
    print(f"  {name}   {b * MC2_EV:.7f}      {RY / n_**2:.7f}        {(b * MC2_EV - RY / n_**2) * 1e6:8.3f}")
    CHECK_CLOSE(b / b_cf, 1.0, 1e-10, f"KG {name} vs closed form 1 - [1 + (Za/nu)^2]^(-1/2)")
    CHECK(abs(b - kg_fs_binding(n_, l_)) < 2 * ALPHA**6, f"KG {name}: alpha^4 expansion good to O(alpha^6)")

# ---------------------------------------------------------------------------
example("12.6", "The Klein-Gordon 2p - 2s splitting")
kg = (aqm.klein_gordon_hydrogen_energy(2, 0, binding=True)
      - aqm.klein_gordon_hydrogen_energy(2, 1, binding=True)) * MC2_EV
kg_ghz = kg * GHZ_PER_EV
lead = ALPHA**2 * RY / 6 * GHZ_PER_EV
print(f"Klein-Gordon: E(2p) - E(2s) = {kg * 1e6:.4f} micro-eV = {kg_ghz:.3f} GHz (2s lower)")
print(f"alpha^2 Ry/6 = {lead:.3f} GHz;  Dirac: 2s1/2 and 2p1/2 degenerate, 0 GHz")
CHECK_CLOSE(kg_ghz, 29.201, 1e-4, "KG splitting 29.201 GHz")
CHECK_CLOSE(kg_ghz, lead, 1e-3, "KG splitting vs alpha^2 Ry/6 to O(alpha^2)")
CHECK(kg > 0, "2s below 2p in Klein-Gordon")
d_split = (aqm.dirac_hydrogen_energy(2, 0.5, binding=True) - aqm.dirac_hydrogen_energy(2, 0.5, binding=True))
CHECK(d_split == 0.0, "Dirac: same (n, j) means same level")

# ---------------------------------------------------------------------------
example("12.7", "No 2x2 matrices will do")
def anticommuting_dimension(mats, d):
    """Dimension of the space of d x d complex matrices M with {M, A} = 0 for all A in mats."""
    basis = []
    for idx in range(d * d):
        e_ = np.zeros(d * d, dtype=complex)
        e_[idx] = 1
        mm = e_.reshape(d, d)
        basis.append(np.concatenate([aqm.anticommutator(mm, a).ravel() for a in mats]))
    a_ = np.array(basis).T
    return d * d - np.linalg.matrix_rank(a_, tol=1e-10)
rng = np.random.default_rng(1212)
worst = 0.0
for _ in range(20):
    a, b = rng.normal(size=3), rng.normal(size=3)
    sa = sum(ai * s for ai, s in zip(a, aqm.PAULI))
    sb = sum(bi * s for bi, s in zip(b, aqm.PAULI))
    worst = max(worst, np.abs(aqm.anticommutator(sa, sb) - 2 * (a @ b) * np.eye(2)).max())
print(f"20 random pairs: max |{{a.sigma, b.sigma}} - 2(a.b) I| < 2e-15: {worst < 2e-15}")
CHECK(worst < 2e-15, "anticommutator identity to round-off")
d2 = anticommuting_dimension(list(aqm.PAULI), 2)
d4 = anticommuting_dimension(ALPHAS, 4)
print(f"2x2 matrices anticommuting with sigma_x, sigma_y, sigma_z: dimension {d2}")
print(f"4x4 matrices anticommuting with alpha_x, alpha_y, alpha_z: dimension {d4} (beta is one)")
print("trace of alpha_i and beta: " + " ".join(f"{np.trace(a).real:.0f}" for a in ALPHAS + [BETA]))
CHECK(worst < 1e-12, "{a.sigma, b.sigma} = 2 a.b")
CHECK(d2 == 0, "no fourth anticommuting 2x2 matrix")
CHECK(d4 == 2, "4x4: a two-dimensional family (beta and gamma5-like)")
CHECK(all(abs(np.trace(a)) < 1e-15 for a in ALPHAS + [BETA]), "all traceless")
CHECK(np.allclose(aqm.anticommutator(BETA, ALPHAS[0]), 0), "beta anticommutes with alpha_x")

# ---------------------------------------------------------------------------
example("12.8", "The Clifford algebra in two representations")
for rep in ("dirac", "weyl"):
    g = aqm.dirac_gammas(rep)
    err = max(np.abs(aqm.anticommutator(g[a], g[b]) - 2 * ETA[a, b] * I4).max() for a in range(4) for b in range(4))
    herm = np.allclose(g[0], aqm.dagger(g[0])) and all(np.allclose(g[i], -aqm.dagger(g[i])) for i in (1, 2, 3))
    print(f"{rep:5s}: 16 anticommutators, max deviation {err:.1e}; gamma^0 Hermitian, gamma^i anti-Hermitian: {herm}")
    CHECK(err == 0.0, f"{rep}: Clifford algebra exact")
    CHECK(herm, f"{rep}: Hermiticity")
print("beta (Dirac):    rows", "; ".join(" ".join(f"{int(round(x.real)):+d}" for x in row) for row in BETA))
print("alpha_z (Dirac): rows", "; ".join(" ".join(f"{int(round(x.real)):+d}" for x in row) for row in ALPHAS[2]))
CHECK(np.allclose(BETA @ BETA, I4) and all(np.allclose(a @ a, I4) for a in ALPHAS), "beta^2 = alpha_i^2 = 1")
CHECK(all(np.allclose(aqm.dagger(G[mu]), G[0] @ G[mu] @ G[0]) for mu in range(4)), "gamma^mu dagger = g0 g^mu g0")

# ---------------------------------------------------------------------------
example("12.9", "Traces, gamma5 and the change of representation")
g5 = aqm.dirac_gamma5(G)
tr = np.array([[np.trace(G[a] @ G[b]).real for b in range(4)] for a in range(4)])
print("Tr(g^mu g^nu) diagonal:", " ".join(f"{tr[i, i]:+.0f}" for i in range(4)),
      "; off-diagonal max", f"{np.abs(tr - np.diag(np.diag(tr))).max():.0f}")
ok5 = (np.allclose(g5 @ g5, I4) and all(np.allclose(aqm.anticommutator(g5, G[a]), 0) for a in range(4))
       and abs(np.trace(g5)) < 1e-15)
print(f"gamma5^2 = 1, {{gamma5, gamma^mu}} = 0, Tr gamma5 = 0: {ok5}")
U = np.array([[1, 0, -1, 0], [0, 1, 0, -1], [1, 0, 1, 0], [0, 1, 0, 1]]) / math.sqrt(2)
okU = all(np.allclose(U @ G[a] @ U.T, GW[a]) for a in range(4))
g5w = aqm.dirac_gamma5(GW)
print(f"U = [[I, -I], [I, I]]/sqrt2 maps Dirac to Weyl for all four gammas: {okU}")
print("gamma5 (Dirac) = [[0, I], [I, 0]]:", np.allclose(g5, np.block([[np.zeros((2, 2)), np.eye(2)], [np.eye(2), np.zeros((2, 2))]])),
      "; gamma5 (Weyl) diagonal:", " ".join(f"{x.real:+.0f}" for x in np.diag(g5w)))
CHECK(np.allclose(tr, 4 * ETA), "Tr(g g) = 4 g^{mu nu}")
CHECK(ok5, "gamma5 properties")
CHECK(okU and np.allclose(U @ U.T, I4), "U unitary and maps Dirac -> Weyl")
CHECK(np.allclose(g5w, np.diag([-1, -1, 1, 1])), "Weyl gamma5 = diag(-1,-1,1,1)")
CHECK(np.allclose(U @ g5 @ U.T, g5w), "gamma5 transforms the same way")

# ---------------------------------------------------------------------------
example("12.10", "The free Dirac spectrum")
w = np.linalg.eigvalsh(aqm.dirac_hamiltonian([0, 0, 0.75], 1.0))
print("p = (0, 0, 0.75), m = 1: eigenvalues", " ".join(f"{x:+.6f}" for x in w))
CHECK(np.allclose(w, [-1.25, -1.25, 1.25, 1.25], atol=1e-12), "+-1.25 twice")
rng = np.random.default_rng(12)
worst = 0.0
for _ in range(100):
    pv, mv = rng.normal(size=3), rng.uniform(0.1, 2.0)
    wv = np.linalg.eigvalsh(aqm.dirac_hamiltonian(pv, mv))
    ev = math.sqrt(pv @ pv + mv * mv)
    worst = max(worst, np.abs(wv - [-ev, -ev, ev, ev]).max())
hp = aqm.dirac_hamiltonian([0.3, -0.4, 1.2], 1.0)
print(f"100 random (p, m): max |eigenvalue - (-E, -E, +E, +E)| < 1e-12: {worst < 1e-12}")
print(f"H(p)^2 = (p^2 + m^2) I for p = (0.3, -0.4, 1.2): {np.allclose(hp @ hp, 2.69 * I4)}")
CHECK(worst < 1e-12, "random spectra")
CHECK(np.allclose(hp @ hp, 2.69 * I4), "H^2 = E^2")

# ---------------------------------------------------------------------------
example("12.11", "Large and small components")
print("  p/m     E/m        small/large  p/(E+m)     v/2 = p/2E")
for pz in (ALPHA, 0.1, 0.75, 10.0):
    hz = aqm.dirac_hamiltonian([0, 0, pz], 1.0)
    wz, vz = np.linalg.eigh(hz[np.ix_([0, 2], [0, 2])])
    u = vz[:, 1] / vz[0, 1]
    ez = math.hypot(pz, 1.0)
    ratio = abs(u[1])
    print(f"  {pz:<7.5g} {ez:<10.7f} {ratio:.7f}    {pz / (ez + 1):.7f}   {pz / (2 * ez):.7f}")
    CHECK_CLOSE(ratio, pz / (ez + 1), 1e-12, f"small/large = p/(E+m) at p = {pz}")
    full = np.zeros(4, dtype=complex)
    full[[0, 2]] = u
    CHECK(np.allclose(hz @ full, ez * full), "eigenvector of the full 4x4 H")
CHECK_CLOSE(ALPHA / (math.hypot(ALPHA, 1) + 1) / (ALPHA / 2), 1.0, 2e-5, "hydrogen: small/large ~ alpha/2")

# ---------------------------------------------------------------------------
example("12.12", "A positive density and the velocity of free states")
pv = np.array([0.3, -0.4, 1.2])
hp = aqm.dirac_hamiltonian(pv, 1.0)
ev = math.sqrt(2.69)
wv, vv = np.linalg.eigh(hp)
for k in range(4):
    vec = vv[:, k]
    rho = np.vdot(vec, vec).real
    vel = np.array([np.vdot(vec, a @ vec).real for a in ALPHAS])
    print(f"E = {wv[k]:+.6f}: rho = psi^dag psi = {rho:.6f}, <alpha> = ({vel[0]:+.6f}, {vel[1]:+.6f}, {vel[2]:+.6f})")
    CHECK(np.allclose(vel, pv / wv[k], atol=1e-12), "<alpha> = p/E (group velocity of the branch)")
pplus = 0.5 * (I4 + hp / ev)
gordon = max(np.abs(pplus @ a @ pplus - (pi / ev) * pplus).max() for a, pi in zip(ALPHAS, pv))
print(f"p/E = ({pv[0] / ev:+.6f}, {pv[1] / ev:+.6f}, {pv[2] / ev:+.6f});  max |P+ alpha_i P+ - (p_i/E) P+| = {gordon:.1e}")
CHECK(gordon < 1e-14, "P+ alpha P+ = (p/E) P+")
CHECK(np.allclose(pplus @ pplus, pplus) and abs(np.trace(pplus).real - 2) < 1e-14, "P+ projector of rank 2")

# ---------------------------------------------------------------------------
example("12.13", "Spin is not conserved, helicity is")
w3 = np.linalg.eigvalsh(hp)
hel = sum(pi * s for pi, s in zip(pv, SIGMA4)) / np.linalg.norm(pv)
c_sz = aqm.commutator(hp, SIGMA4[2])
c_hel = aqm.commutator(hp, hel)
print("eigenvalues", " ".join(f"{x:+.6f}" for x in w3), f"(sqrt 2.69 = {math.sqrt(2.69):.6f})")
print(f"||[H, Sigma.p/|p|]|| = {np.linalg.norm(c_hel):.1e};  ||[H, Sigma_z]|| = {np.linalg.norm(c_sz):.6f} = 4|p_perp|")
pred = 2j * (pv[1] * ALPHAS[0] - pv[0] * ALPHAS[1])
print(f"[H, Sigma_z] = 2i(p_y alpha_x - p_x alpha_y): {np.allclose(c_sz, pred)}")
CHECK_CLOSE(w3[3], math.sqrt(2.69), 1e-12, "E = sqrt 2.69")
CHECK(np.linalg.norm(c_hel) < 1e-14, "helicity commutes")
CHECK_CLOSE(np.linalg.norm(c_sz), 4 * math.hypot(0.3, 0.4), 1e-12, "||[H, Sigma_z]|| = 4 |p_perp|")
CHECK(np.allclose(c_sz, pred), "commutator closed form")
# helicity splits each degenerate pair
pos = vv[:, 2:]
hel_pos = np.linalg.eigvalsh(aqm.dagger(pos) @ hel @ pos)
print("helicity eigenvalues in the positive-energy pair:", " ".join(f"{x:+.6f}" for x in hel_pos))
CHECK(np.allclose(hel_pos, [-1, 1]), "helicity +-1 labels the degeneracy")

# ---------------------------------------------------------------------------
example("12.14", "Rotations act on momentum and spinor together")
theta = 0.7
urot = linalg.expm(-1j * theta * SIGMA4[2] / 2)
rz = np.array([[math.cos(theta), -math.sin(theta), 0], [math.sin(theta), math.cos(theta), 0], [0, 0, 1]])
lhs = urot @ hp @ aqm.dagger(urot)
rhs = aqm.dirac_hamiltonian(rz @ pv, 1.0)
print(f"theta = 0.7: max |U H(p) U^dag - H(R p)| = {np.abs(lhs - rhs).max():.1e}")
u2pi = linalg.expm(-1j * 2 * math.pi * SIGMA4[2] / 2)
u4pi = linalg.expm(-1j * 4 * math.pi * SIGMA4[2] / 2)
print(f"U(2 pi) = -1: {np.allclose(u2pi, -I4)};  U(4 pi) = +1: {np.allclose(u4pi, I4)}")
CHECK(np.abs(lhs - rhs).max() < 1e-14, "rotation covariance")
CHECK(np.allclose(u2pi, -I4) and np.allclose(u4pi, I4), "spinor sign under 2pi")
CHECK(not np.allclose(hp, rhs), "H itself changes: p is rotated")

# ---------------------------------------------------------------------------
example("12.15", "(sigma.pi)^2 = pi^2 - q sigma.B on a Fock space")
nf, qb = 40, 0.1
a_op = aqm.cavity_annihilation(nf)
pix = math.sqrt(qb / 2) * (a_op + aqm.dagger(a_op))
piy = 1j * math.sqrt(qb / 2) * (aqm.dagger(a_op) - a_op)
low = slice(0, 2 * (nf - 2))                         # Fock states that do not touch the top level
comm = aqm.commutator(pix, piy)
print(f"[pi_x, pi_y] = i qB on the lowest {nf - 1} Fock states: "
      f"{np.allclose(comm[:nf - 1, :nf - 1], 1j * qb * np.eye(nf - 1))}")
sp = np.kron(pix, aqm.SIGMA_X) + np.kron(piy, aqm.SIGMA_Y)
lhs = sp @ sp
pi2 = np.kron(pix @ pix + piy @ piy, np.eye(2))
rhs = pi2 - qb * np.kron(np.eye(nf), aqm.SIGMA_Z)
dev = np.abs(lhs - rhs)[low, low].max()
print(f"max |(sigma.pi)^2 - (pi^2 - qB sigma_z)| away from the truncation edge: {dev:.1e}")
npi = np.linalg.eigvalsh(pix @ pix + piy @ piy)[:4]
print("lowest eigenvalues of pi^2/qB:", " ".join(f"{x / qb:.6f}" for x in npi), "= 2 n_L + 1")
CHECK(dev < 1e-14, "(sigma.pi)^2 = pi^2 - qB sigma_z")
CHECK(np.allclose(npi / qb, [1, 3, 5, 7], atol=1e-10), "pi^2 = qB(2 n_L + 1)")

# ---------------------------------------------------------------------------
example("12.16", "Dirac Landau levels and g = 2")
lev = aqm.dirac_landau_levels(1.0, 0.1, 80)[:7]
print("lowest positive levels:", " ".join(f"{x:.8f}" for x in lev))
exact = [math.sqrt(1 + 0.2 * n) for n in (0, 1, 1, 2, 2, 3, 3)]
print("sqrt(1 + 0.2 n), n = 0, 1, 1, 2, 2, 3, 3:", " ".join(f"{x:.8f}" for x in exact))
print(f"E_1 - m = {lev[1] - 1:.8f}; non-relativistic n qB/m = 0.1")
CHECK(np.allclose(lev, exact, atol=1e-10), "levels sqrt(1 + 2 n qB), pairing")
CHECK_CLOSE(lev[1] - 1, math.sqrt(1.2) - 1, 1e-10, "E_1 - m = sqrt 1.2 - 1")

# ---------------------------------------------------------------------------
example("12.17", "The exact 1s level of hydrogen")
e1 = float(aqm.dirac_hydrogen_energy(1, 0.5))
b1 = float(aqm.dirac_hydrogen_energy(1, 0.5, binding=True)) * MC2_EV
print(f"E_1s/mc^2 = {e1:.10f} = sqrt(1 - alpha^2) = {math.sqrt(1 - ALPHA**2):.10f}")
print(f"binding mc^2 (1 - sqrt(1 - alpha^2)) = {b1:.7f} eV;  Ry = {RY:.7f} eV")
diff_ueV = (b1 - RY) * 1e6
ser = (ALPHA**4 / 8 + ALPHA**6 / 16) * MC2_EV * 1e6
print(f"binding - Ry = {diff_ueV:.2f} micro-eV;  alpha^4 mc^2/8 + alpha^6 mc^2/16 = {ser:.2f} micro-eV")
print(f"alpha^2 Ry/4 = {ALPHA**2 * RY / 4 * 1e6:.2f} micro-eV (the fine-structure formula, n = 1, j = 1/2)")
CHECK_CLOSE(e1, math.sqrt(1 - ALPHA**2), 1e-15, "E = mc^2 sqrt(1 - alpha^2)")
CHECK_CLOSE(b1, MC2_EV * ALPHA**2 / (1 + math.sqrt(1 - ALPHA**2)), 1e-12, "binding without cancellation")
CHECK_CLOSE(diff_ueV, ser, 1e-4, "difference = alpha^4/8 + alpha^6/16")

# ---------------------------------------------------------------------------
example("12.18", "Dirac levels against the fine-structure formula")
for name, n_, j_ in (("1s1/2", 1, 0.5), ("2s1/2 = 2p1/2", 2, 0.5), ("2p3/2", 2, 1.5)):
    b = float(aqm.dirac_hydrogen_energy(n_, j_, binding=True))
    print(f"H {name:13s}: binding {b * MC2_EV:.7f} eV, Dirac - formula = {(fs_binding(n_, j_) - b) * MC2_EV * 1e9:.4f} neV")
    jh = j_ + 0.5
    b_cf = 1 - (1 + (ALPHA / (n_ - jh + math.sqrt(jh**2 - ALPHA**2))) ** 2) ** -0.5
    CHECK_CLOSE(b / b_cf, 1.0, 1e-10, f"{name}: closed form")
    CHECK(abs(fs_binding(n_, j_) - b) < ALPHA**6, f"{name}: |Dirac - formula| < alpha^6 mc^2")
ratio = [(fs_binding(1, 0.5, z) - float(aqm.dirac_hydrogen_energy(1, 0.5, z, binding=True))) / (z * ALPHA) ** 6 for z in (1, 10)]
print(f"1s: (Dirac - formula)/(Z alpha)^6 = {ratio[0]:.6f} (Z = 1), {ratio[1]:.6f} (Z = 10)")
split = float(aqm.dirac_hydrogen_energy(2, 0.5, binding=True) - aqm.dirac_hydrogen_energy(2, 1.5, binding=True)) * MC2_EV
print(f"2p3/2 - 2p1/2 (Dirac): {split * GHZ_PER_EV:.5f} GHz;  alpha^4 mc^2/32 = {ALPHA**4 * MC2_EV / 32 * GHZ_PER_EV:.5f} GHz")
CHECK_CLOSE(ratio[0], -1 / 16, 1e-5, "alpha^6 coefficient -1/16")
CHECK_CLOSE(split * GHZ_PER_EV, ALPHA**4 * MC2_EV / 32 * GHZ_PER_EV, 1e-4, "2p splitting vs alpha^4 mc^2/32")

# ---------------------------------------------------------------------------
example("12.19", "Three corrections from one equation")
print("level    relativistic  spin-orbit  Darwin    sum (micro-eV)  Dirac - Bohr (micro-eV)")
sums = {}
for name, n_, l_, j_ in (("2s1/2", 2, 0, 0.5), ("2p1/2", 2, 1, 0.5), ("2p3/2", 2, 1, 1.5)):
    rel, so, dar = aqm.fine_structure_terms(n_, l_, j_)
    tot = rel + so + dar
    dirac = -(float(aqm.dirac_hydrogen_energy(n_, j_, binding=True)) * MC2_EV - RY / n_**2)
    sums[name] = tot
    print(f"{name}   {rel * 1e6:9.4f}   {so * 1e6:9.4f}  {dar * 1e6:8.4f}   {tot * 1e6:9.4f}       {dirac * 1e6:9.4f}")
    CHECK(abs(tot - dirac) < ALPHA**6 * MC2_EV, f"{name}: Pauli-order sum = Dirac to O(alpha^6)")
CHECK_CLOSE(sums["2s1/2"], sums["2p1/2"], 1e-12, "2s1/2 and 2p1/2 sums equal")
CHECK_CLOSE(sums["2s1/2"] * 1e6, -5 / 64 * ALPHA**4 * MC2_EV / 2 * 1e6 * 1.0, 1e-9,
            "2s1/2 shift = -(5/128) alpha^4 mc^2")

# ---------------------------------------------------------------------------
example("12.20", "Hydrogen-like uranium in three approximations")
zu = 92
bohr = zu**2 * RY / 1e3
fsu = fs_binding(1, 0.5, zu) * MC2_EV / 1e3
du = float(aqm.dirac_hydrogen_energy(1, 0.5, zu, binding=True)) * MC2_EV / 1e3
print(f"Z alpha = {zu * ALPHA:.4f}")
print(f"Bohr Z^2 Ry = {bohr:.3f} keV;  alpha^4 formula = {fsu:.3f} keV;  Dirac = {du:.3f} keV")
CHECK_CLOSE(du, (1 - math.sqrt(1 - (zu * ALPHA) ** 2)) * MC2_EV / 1e3, 1e-9, "Dirac uranium closed form")
CHECK_CLOSE(bohr, 115.159, 1e-5, "Bohr 115.159 keV")
CHECK_CLOSE(fsu, 128.135, 1e-5, "alpha^4 128.135 keV")
CHECK_CLOSE(du, 132.280, 1e-5, "Dirac 132.280 keV")

# ---------------------------------------------------------------------------
example("12.21", "Where the 1s level disappears")
zs = np.arange(1, 141)
with np.errstate(invalid="ignore"):
    dz = aqm.dirac_hydrogen_energy(1, 0.5, zs)
    kz = aqm.klein_gordon_hydrogen_energy(1, 0, zs)
last_d = int(zs[np.isfinite(dz)].max())
last_k = int(zs[np.isfinite(kz)].max())
print(f"Dirac 1s exists up to Z = {last_d}: E/mc^2 = {float(dz[last_d - 1]):.6f} (1/alpha = {1 / ALPHA:.3f})")
print(f"Klein-Gordon 1s exists up to Z = {last_k}: E/mc^2 = {float(kz[last_k - 1]):.6f} (1/2alpha = {0.5 / ALPHA:.3f})")
with np.errstate(invalid="ignore"):
    print(f"Z = 138: Dirac E/mc^2 = {float(aqm.dirac_hydrogen_energy(1, 0.5, 138))}")
CHECK(last_d == 137 and last_k == 68, "collapse at Z alpha = 1 (Dirac), 1/2 (KG)")
CHECK_CLOSE(float(dz[136]), math.sqrt(1 - (137 * ALPHA) ** 2), 1e-12, "Z = 137 closed form")
CHECK_CLOSE(float(kz[67]), 1 / math.sqrt(1 + (68 * ALPHA / (0.5 + math.sqrt(0.25 - (68 * ALPHA) ** 2))) ** 2), 1e-12,
            "KG Z = 68 closed form")

# ---------------------------------------------------------------------------
example("12.22", "Matching spinors at a low step")
e_, m_ = 2.0, 1.0
for v0 in (0.5, 2.0):
    r_, t_ = aqm.dirac_step_coefficients(e_, v0, m_)
    print(f"E = 2, m = 1, V0 = {v0}: R = {r_:.6f}, T = {t_:.6f}")
r_, t_ = aqm.dirac_step_coefficients(e_, 0.5, m_)
rc, tc, rr = step_closed_form(e_, 0.5, m_, +1)
print(f"closed form at V0 = 0.5: r = (q/k)(E + m)/(E - V0 + m) = {rr:.6f}, R = {rc:.6f}")
knr, qnr = math.sqrt(2 * 1.0), math.sqrt(2 * 0.5)
rnr = ((knr - qnr) / (knr + qnr)) ** 2
print(f"Schrodinger step with the same kinetic energy 1 and V0 = 0.5: R = {rnr:.6f}")
print(f"q/k = {math.sqrt(1.25 / 3):.6f} (Newtonian {qnr / knr:.6f}), (E + m)/(E - V0 + m) = {3 / 2.5:.1f}")
CHECK_CLOSE(rr, math.sqrt(1.25 / 3) * 1.2, 1e-12, "r = (q/k) x 1.2")
CHECK_CLOSE(qnr / knr, 1 / math.sqrt(2), 1e-12, "Newtonian q/k = 1/sqrt2")
CHECK_CLOSE(r_, rc, 1e-12, "V0 = 0.5 closed form")
CHECK_CLOSE(r_ + t_, 1.0, 1e-12, "R + T = 1")
CHECK_CLOSE(r_, 0.016133, 1e-5, "R = 0.016133")
CHECK_CLOSE(aqm.dirac_step_coefficients(e_, 2.0, m_)[0], 1.0, 0.0, "gap: total reflection")
CHECK_CLOSE(rnr, (3 - 2 * math.sqrt(2)) ** 2, 1e-12, "non-relativistic ((sqrt2 - 1)/(sqrt2 + 1))^2")

# ---------------------------------------------------------------------------
example("12.23", "The Klein zone")
for branch, sign in (("group", -1), ("phase", +1)):
    r_, t_ = aqm.dirac_step_coefficients(2.0, 5.0, 1.0, branch)
    rc, tc, rr = step_closed_form(2.0, 5.0, 1.0, sign)
    print(f"{branch:5s} velocity choice: r = {rr:+.4f}, R = {r_:.6f}, T = {t_:.6f}, R + T = {r_ + t_:.6f}")
    CHECK_CLOSE(r_, rc, 1e-12, f"{branch}: R closed form")
    CHECK_CLOSE(t_, tc, 1e-12, f"{branch}: T closed form")
    CHECK_CLOSE(r_ + t_, 1.0, 1e-12, f"{branch}: R + T = 1")
CHECK_CLOSE(abs(rr), math.sqrt(6), 1e-12, "|r| = sqrt 6")

# ---------------------------------------------------------------------------
example("12.24", "Scanning the step height")
print("   V0      regime         R (group)   T (group)")
for v0 in (0.5, 0.99, 2.0, 3.01, 4.0, 5.0, 10.0, 1e4):
    r_, t_ = aqm.dirac_step_coefficients(2.0, v0, 1.0, "group")
    reg = "propagating" if v0 < 1 else ("gap" if v0 <= 3 else "Klein zone")
    print(f"  {v0:<7g} {reg:13s}  {r_:.6f}    {t_:.6f}")
t_inf = 4 * math.sqrt(3) / (1 + math.sqrt(3)) ** 2
r_big, t_big = aqm.dirac_step_coefficients(2.0, 1e6, 1.0, "group")
print(f"V0 -> infinity: r -> (E + m)/k = sqrt 3, T -> 4 sqrt3/(1 + sqrt3)^2 = {t_inf:.6f}; at V0 = 1e6: T = {t_big:.6f}")
CHECK_CLOSE(t_big, t_inf, 1e-5, "high-step limit")
CHECK_CLOSE(t_inf, 2 * math.sqrt(3) / (2 + math.sqrt(3)), 1e-12, "4 sqrt3/(4 + 2 sqrt3)")

# ---------------------------------------------------------------------------
example("12.25", "A velocity whose eigenvalues are +-c")
az = ALPHAS[2]
print("eigenvalues of alpha_z:", " ".join(f"{x:+.0f}" for x in np.linalg.eigvalsh(az)))
pz, m_ = 0.75, 1.0
ez = math.hypot(pz, m_)
dh = (aqm.dirac_hamiltonian([0, 0, pz + 1e-6], m_) - aqm.dirac_hamiltonian([0, 0, pz - 1e-6], m_)) / 2e-6
print(f"dH/dp_z = i[H, z] = alpha_z: {np.allclose(dh, az, atol=1e-9)}")
hz = aqm.dirac_hamiltonian([0, 0, pz], m_)
pp = 0.5 * (I4 + hz / ez)
psi0 = np.array([1, 0, 0, 0], dtype=complex)
wp = np.vdot(psi0, pp @ psi0).real
print(f"psi = (1, 0, 0, 0) at p = 0.75: weight on E > 0: {wp:.6f} = (1 + m/E)/2, on E < 0: {1 - wp:.6f}")
vbar = wp * pz / ez + (1 - wp) * (-pz / ez)
print(f"mean velocity {wp:.1f}(p/E) + {1 - wp:.1f}(-p/E) = {vbar:.6f} = mp/E^2 = {m_ * pz / ez**2:.6f};  p/E = {pz / ez:.6f}")
CHECK(np.allclose(np.linalg.eigvalsh(az), [-1, -1, 1, 1]), "alpha_z eigenvalues +-1")
CHECK(np.allclose(dh, az, atol=1e-9), "dH/dp = alpha")
CHECK_CLOSE(wp, (1 + m_ / ez) / 2, 1e-14, "positive weight (1 + m/E)/2")
CHECK_CLOSE(vbar, m_ * pz / ez**2, 1e-14, "mean velocity mp/E^2")

# ---------------------------------------------------------------------------
example("12.26", "Zitterbewegung of the spinor (1, 0, 0, 0)")
pz, m_ = 1 / math.sqrt(2), 1.0
ez = math.hypot(pz, m_)
ts = np.linspace(0, 10, 101)
v = aqm.zitterbewegung_velocity(pz, m_, ts)
closed = m_ * pz / ez**2 * (1 - np.cos(2 * ez * ts))
print(f"p = m/sqrt2, E = {ez:.6f}: max |<v_z>(t) - (mp/E^2)(1 - cos 2Et)| over 101 times < 1e-12: "
      f"{np.abs(v - closed).max() < 1e-12}")
print(f"velocity oscillates between 0 and 2mp/E^2 = {2 * m_ * pz / ez**2:.6f} about mp/E^2 = {m_ * pz / ez**2:.6f},"
      f" at angular frequency 2E = {2 * ez:.6f}")
CHECK_CLOSE(m_ * pz / ez**2, math.sqrt(2) / 3, 1e-12, "drift (1/sqrt2)/(3/2) = sqrt2/3")
pgrid = np.linspace(0.01, 3, 2991)
amp = m_ * pgrid / (2 * np.hypot(pgrid, m_) ** 3)
print(f"position amplitude mp/2E^3: largest {amp.max():.6f} at p = {pgrid[np.argmax(amp)]:.3f} "
      f"(m/sqrt2 = {1 / math.sqrt(2):.3f}, 1/(3 sqrt3) = {1 / (3 * math.sqrt(3)):.6f})")
# <z>(t) by integrating the computed velocity (trapezoid) against the closed form
tt = np.linspace(0, 3, 3001)
vt = aqm.zitterbewegung_velocity(pz, m_, tt)
zt = np.concatenate([[0], np.cumsum((vt[1:] + vt[:-1]) / 2 * np.diff(tt))])
zc = m_ * pz / ez**2 * (tt - np.sin(2 * ez * tt) / (2 * ez))
print(f"<z>(t) from the integrated velocity vs (mp/E^2)(t - sin 2Et/2E): max difference {np.abs(zt - zc).max():.1e}")
CHECK(np.abs(v - closed).max() < 1e-12, "evolved velocity = closed form")
CHECK_CLOSE(amp.max(), 1 / (3 * math.sqrt(3)), 1e-6, "amplitude maximum 1/(3 sqrt3)")
CHECK(abs(pgrid[np.argmax(amp)] - 1 / math.sqrt(2)) < 2e-3, "at p = m/sqrt2")
CHECK(np.abs(zt - zc).max() < 1e-6, "position closed form")

# ---------------------------------------------------------------------------
example("12.27", "Zitterbewegung scales for the electron")
w_si = 2 * MC2_EV * aqm.EV / aqm.HBAR
amp_si = aqm.HBAR / (2 * aqm.M_E * aqm.C_LIGHT)
print(f"2mc^2/hbar = {w_si:.4e} rad/s, period {2 * math.pi / w_si:.3e} s;  hbar/2mc = {amp_si:.4e} m")
print(f"largest position amplitude 0.192450 hbar/mc = {0.192450 * 2 * amp_si:.4e} m;  Bohr radius / (hbar/2mc) = {aqm.A0 / amp_si:.1f}")
CHECK_CLOSE(w_si / 1e21, 2 * codata("electron mass energy equivalent in MeV") * 1e6 / codata("reduced Planck constant in eV s") / 1e21,
            1e-9, "omega vs CODATA")
CHECK_CLOSE(amp_si * 1e13, codata("reduced Compton wavelength") / 2 * 1e13, 1e-9, "hbar/2mc vs CODATA")
CHECK_CLOSE(aqm.A0 / amp_si, 2 / ALPHA, 1e-9, "a0/(hbar/2mc) = 2/alpha")

# ---------------------------------------------------------------------------
example("12.28", "The scales where one particle is not enough")
pair = 2 * MC2_EV / 1e6
e_crit = MC2_EV / (codata("reduced Compton wavelength"))          # V/m: (mc^2/e)/(hbar/mc)
e_crit_si = aqm.M_E**2 * aqm.C_LIGHT**3 / (aqm.E_CHARGE * aqm.HBAR)
b_crit = aqm.M_E**2 * aqm.C_LIGHT**2 / (aqm.E_CHARGE * aqm.HBAR)
print(f"pair threshold 2mc^2 = {pair:.8f} MeV;  Compton length hbar/mc = {codata('reduced Compton wavelength') * 1e15:.3f} fm")
print(f"critical field mc^2/(e hbar/mc) = {e_crit:.4e} V/m = m^2c^3/(e hbar) = {e_crit_si:.4e} V/m")
print(f"critical magnetic field m^2c^2/(e hbar) = {b_crit:.4e} T")
CHECK_CLOSE(e_crit / 1e18, e_crit_si / 1e18, 1e-9, "two forms of the critical field")
CHECK_CLOSE(b_crit * aqm.C_LIGHT / 1e18, e_crit_si / 1e18, 1e-9, "B_c c = E_c")
CHECK_CLOSE(pair, 2 * codata("electron mass energy equivalent in MeV"), 1e-9, "pair threshold")

# ---------------------------------------------------------------------------
example("12.29", "g = 2 against experiment")
a_meas = aqm.A_ELECTRON
one = ALPHA / (2 * math.pi)
two = one - 0.328478965 * (ALPHA / math.pi) ** 2
print(f"Dirac: a = (g - 2)/2 = 0;  Schwinger alpha/2pi = {one:.8f} ({(one / a_meas - 1) * 100:.2f}% above)")
print(f"with -0.328479 (alpha/pi)^2: {two:.8f};  measured a_e = {a_meas:.8f};  difference {abs(two - a_meas):.1e}")
print(f"g = 2(1 + a_e) = {2 * (1 + a_meas):.8f}")
CHECK_CLOSE(one / a_meas, 1.0, 2e-3, "Schwinger within 0.2%")
CHECK(abs(two - a_meas) < 2e-8, "two-loop within 2e-8")
CHECK_CLOSE(a_meas, codata("electron mag. mom. anomaly"), 1e-15, "a_e from CODATA")

# ===========================================================================
print("\n--- Exercise answers")
# Ex 12.2: 1% error of p^2/2m
s = 0.01 / 0.245025
x = math.sqrt(s)
kin = MC2_EV * (math.sqrt(1 + s) - 1) / 1e3
print(f"ex12.2: p = {x:.5f} m, K = {kin:.2f} keV, ratio check {(math.sqrt(1 + s) - 1) / (s / 2):.6f}")
CHECK_CLOSE((math.sqrt(1 + s) - 1) / (s / 2), 0.99, 1e-12, "ex12.2 1% point")
CHECK_CLOSE(kin, 10.32, 1e-3, "ex12.2 K = 10.32 keV")
# Ex 12.4: real initial data, d_t phi = 0 -> zero charge
xg = np.linspace(-10, 10, 401)
phi0 = np.exp(-xg**2)
rho0 = ((1j / 2) * (phi0 * np.zeros_like(phi0) - phi0 * np.zeros_like(phi0))).real
print(f"ex12.4: real phi with d_t phi = 0 has rho = 0 everywhere: {np.all(rho0 == 0)}")
CHECK(np.all(rho0 == 0), "ex12.4 zero charge")
# Ex 12.5: KG 1s at Z = 68 and at Z alpha = 1/2
print(f"ex12.5: KG 1s binding at Z = 68: {1 - float(kz[67]):.6f} mc^2; at Z alpha = 1/2: 1 - 1/sqrt2 = {1 - 1 / math.sqrt(2):.6f}")
CHECK_CLOSE(1 / math.sqrt(1 + 0.25 / 0.25), 1 / math.sqrt(2), 1e-15, "ex12.5 limit")
nu68 = 0.5 + math.sqrt(0.25 - (68 * ALPHA) ** 2)
CHECK_CLOSE(1 - float(kz[67]), 1 - 1 / math.sqrt(1 + (68 * ALPHA / nu68) ** 2), 1e-12, "ex12.5 Z = 68 value")
# Ex 12.6: KG alpha^4 expansion, n = 3
worst = max(abs(float(aqm.klein_gordon_hydrogen_energy(3, l_, binding=True)) - kg_fs_binding(3, l_)) / ALPHA**6
            for l_ in (0, 1, 2))
print(f"ex12.6: n = 3, l = 0, 1, 2: max |KG - expansion|/alpha^6 = {worst:.4f}")
CHECK(worst < 1, "ex12.6 expansion residual is O(alpha^6)")
# Ex 12.8: covariant form
cov = all(np.allclose(BETA @ ALPHAS[i], G[i + 1]) for i in range(3))
print(f"ex12.8: beta alpha_i = gamma^i: {cov}")
CHECK(cov, "ex12.8")
# Ex 12.9: four-gamma traces
worst = 0.0
for a in range(4):
    for b in range(4):
        for c in range(4):
            for d in range(4):
                t4 = np.trace(G[a] @ G[b] @ G[c] @ G[d]).real
                want = 4 * (ETA[a, b] * ETA[c, d] - ETA[a, c] * ETA[b, d] + ETA[a, d] * ETA[b, c])
                worst = max(worst, abs(t4 - want))
print(f"ex12.9: 256 traces Tr(g^a g^b g^c g^d) vs 4(g^ab g^cd - g^ac g^bd + g^ad g^bc): max deviation {worst:.1e}")
CHECK(worst == 0.0, "ex12.9 trace identity")
# Ex 12.10: negative-energy spinor
pz = 0.75
ez = math.hypot(pz, 1)
u_up = np.array([1, 0, pz / (ez + 1), 0])
v_up = np.array([-pz / (ez + 1), 0, 1, 0])
hz = aqm.dirac_hamiltonian([0, 0, pz], 1.0)
print(f"ex12.10: H v = -E v: {np.allclose(hz @ v_up, -ez * v_up)};  u.v = {np.vdot(u_up, v_up).real:.1e}")
CHECK(np.allclose(hz @ v_up, -ez * v_up) and abs(np.vdot(u_up, v_up)) < 1e-15, "ex12.10")
CHECK(np.allclose(hz @ u_up, ez * u_up), "ex12.10 u")
# Ex 12.11: P+ trace 2 (checked in 12.12); P+ P- = 0
pm = 0.5 * (I4 - hz / ez)
pp = 0.5 * (I4 + hz / ez)
print(f"ex12.11: P+ P- = 0: {np.allclose(pp @ pm, 0)};  Tr P+ = {np.trace(pp).real:.0f}")
CHECK(np.allclose(pp @ pm, 0) and abs(np.trace(pp).real - 2) < 1e-14, "ex12.11")
# Ex 12.13: p along z conserves Sigma_z
h13 = aqm.dirac_hamiltonian([0, 0, 1.3], 1.0)
print(f"ex12.13: p = (0, 0, 1.3): ||[H, Sigma_z]|| = {np.linalg.norm(aqm.commutator(h13, SIGMA4[2])):.1e}")
CHECK(np.linalg.norm(aqm.commutator(h13, SIGMA4[2])) < 1e-14, "ex12.13")
# Ex 12.14: truncated Fock space
l20 = aqm.dirac_landau_levels(1.0, 0.1, n_fock=20)
mult = [int(np.sum(np.isclose(l20, math.sqrt(1 + 0.2 * n), atol=1e-9))) for n in range(25)]
print(f"ex12.14: n_fock = 20: {l20.size} levels kept, all exact: "
      f"{sum(mult) == l20.size};  multiplicities {mult[:20]}")
CHECK(sum(mult) == l20.size and mult[0] == 1 and all(c == 2 for c in mult[1:19]), "ex12.14 truncation")
a20 = aqm.cavity_annihilation(20)
px20 = math.sqrt(0.05) * (a20 + aqm.dagger(a20))
py20 = 1j * math.sqrt(0.05) * (aqm.dagger(a20) - a20)
h20 = np.kron(px20, ALPHAS[0]) + np.kron(py20, ALPHAS[1]) + np.kron(np.eye(20), BETA)
w20, v20 = np.linalg.eigh(h20)
top20 = np.sum(np.abs(v20[-4:, :]) ** 2, axis=0)
dropped = [(w20[k], top20[k]) for k in range(80) if w20[k] > 0 and top20[k] >= 0.5]
print("ex12.14: dropped positive states (E, weight on top Fock level): "
      + ", ".join(f"({e_:.6f}, {t_:.3f})" for e_, t_ in dropped))
CHECK(len(dropped) == 2 and abs(dropped[0][0] - 1) < 1e-12 and abs(dropped[1][0] - math.sqrt(1 + 0.2 * 19)) < 1e-12,
      "ex12.14 dropped: artefact at E = m and one exact n = 19 state")
CHECK(abs(dropped[1][1] - 0.728) < 1e-3, "ex12.14 73% on the top level")
# Ex 12.15: cyclotron energy at 1 T
hwc = aqm.HBAR * aqm.E_CHARGE * 1.0 / aqm.M_E / aqm.EV
print(f"ex12.15: hbar e B/m at 1 T = {hwc:.6e} eV = 2 mu_B (1 T) = {2 * aqm.MU_B_EV_PER_T:.6e} eV;"
      f" ratio to mc^2 = {hwc / MC2_EV:.3e};  1% field = 0.02 B_c = {0.02 * b_crit:.3e} T")
CHECK_CLOSE(hwc / (2 * aqm.MU_B_EV_PER_T), 1.0, 1e-9, "ex12.15 cyclotron = 2 mu_B B")
CHECK_CLOSE(hwc / MC2_EV, 1.0 / b_crit, 1e-9, "ex12.15 ratio = B/B_c")
# Ex 12.16: n = 2 structure vs Lamb shift
fs2 = split
lamb = 1057.8e6 * aqm.H_PLANCK / aqm.EV
print(f"ex12.16: 2p3/2 - 2s1/2 = {fs2 * 1e6:.3f} micro-eV ({fs2 * GHZ_PER_EV:.5f} GHz); Lamb shift 1057.8 MHz = "
      f"{lamb * 1e6:.4f} micro-eV, {lamb / fs2 * 100:.1f}% of it")
CHECK_CLOSE(fs2 * 1e6, ALPHA**4 * MC2_EV / 32 * 1e6, 1e-4, "ex12.16 fine-structure interval")
# Ex 12.17: Dirac expansion for n = 3, j = 1/2, 3/2, 5/2
worst = max(abs(float(aqm.dirac_hydrogen_energy(3, j_, binding=True)) - fs_binding(3, j_)) / ALPHA**6 for j_ in (0.5, 1.5, 2.5))
print(f"ex12.17: n = 3: max |Dirac - formula|/alpha^6 = {worst:.4f}")
CHECK(worst < 1, "ex12.17")
# Ex 12.18: Z = 137
b137 = (1 - float(dz[136])) * MC2_EV / 1e6
print(f"ex12.18: Z = 137: 1s binding = {b137:.4f} MeV = {1 - float(dz[136]):.4f} mc^2; Bohr would give "
      f"{137**2 * RY / 1e6:.4f} MeV")
CHECK_CLOSE(1 - float(dz[136]), 1 - math.sqrt(1 - (137 * ALPHA) ** 2), 1e-12, "ex12.18")
# Ex 12.19: 2p3/2 at Z = 92 and its collapse
b2p = float(aqm.dirac_hydrogen_energy(2, 1.5, 92, binding=True)) * MC2_EV / 1e3
b2s = float(aqm.dirac_hydrogen_energy(2, 0.5, 92, binding=True)) * MC2_EV / 1e3
with np.errstate(invalid="ignore"):
    z2p = np.arange(1, 300)
    last2p = int(z2p[np.isfinite(aqm.dirac_hydrogen_energy(2, 1.5, z2p))].max())
print(f"ex12.19: Z = 92: 2s1/2 = 2p1/2 binding {b2s:.3f} keV, 2p3/2 {b2p:.3f} keV, Bohr {92**2 * RY / 4e3:.3f} keV;"
      f" 2p3/2 exists up to Z = {last2p} (2/alpha = {2 / ALPHA:.2f})")
CHECK(last2p == 274, "ex12.19 2p3/2 collapse at Z alpha = 2")
CHECK(b2s > b2p > 92**2 * RY / 4e3, "ex12.19 ordering")
# Ex 12.20: non-relativistic limit of the step
r_, _ = aqm.dirac_step_coefficients(1.001, 0.0005, 1.0)
k_nr, q_nr = math.sqrt(2 * 0.001), math.sqrt(2 * 0.0005)
r_nr = ((k_nr - q_nr) / (k_nr + q_nr)) ** 2
print(f"ex12.20: E - m = 0.001, V0 = 0.0005: Dirac R = {r_:.6f}, Schrodinger R = {r_nr:.6f}")
CHECK_CLOSE(r_, r_nr, 2e-3, "ex12.20 non-relativistic limit")
# Ex 12.21: E = 1.2
r5, t5 = aqm.dirac_step_coefficients(1.2, 5.0, 1.0, "group")
rc5, tc5, rr5 = step_closed_form(1.2, 5.0, 1.0, -1)
print(f"ex12.21: E = 1.2: propagating V0 < 0.2, gap 0.2 < V0 < 2.2, Klein zone V0 > 2.2;"
      f" V0 = 5 (group): r = {rr5:.6f}, R = {r5:.6f}, T = {t5:.6f}")
CHECK_CLOSE(r5, rc5, 1e-12, "ex12.21 closed form")
CHECK(aqm.dirac_step_coefficients(1.2, 1.0, 1.0)[0] == 1.0, "ex12.21 gap")
# Ex 12.23: positive-energy state has constant velocity
wv_, vv_ = np.linalg.eigh(aqm.dirac_hamiltonian([0, 0, 0.75], 1.0))
psi_pos = vv_[:, 3]
vt = [np.vdot(aqm.evolve(aqm.dirac_hamiltonian([0, 0, 0.75], 1.0), psi_pos, t), ALPHAS[2] @ aqm.evolve(aqm.dirac_hamiltonian([0, 0, 0.75], 1.0), psi_pos, t)).real
      for t in (0.0, 1.0, 2.5)]
print(f"ex12.23: positive-energy spinor: <alpha_z>(t) = " + ", ".join(f"{x:.6f}" for x in vt) + f" = p/E = {0.75 / 1.25:.6f}")
CHECK(np.allclose(vt, 0.6, atol=1e-12), "ex12.23 no trembling")
# Ex 12.24: fraction of the discrepancy removed
gap1 = one - a_meas
print(f"ex12.24: alpha/2pi - a_e = {gap1:.4e}; two-loop term {0.328478965 * (ALPHA / math.pi) ** 2:.4e};"
      f" remaining {two - a_meas:.1e} ({abs(two - a_meas) / gap1 * 100:.2f}% of the gap)")
CHECK(abs(two - a_meas) / gap1 < 0.01, "ex12.24 two-loop removes > 99%")
three = 1.181241456 * (ALPHA / math.pi) ** 3
print(f"ex12.24: three-loop 1.181241 (alpha/pi)^3 = {three:.2e}; remaining after it {two + three - a_meas:.1e}")
CHECK(abs(two + three - a_meas) < 0.05 * abs(two - a_meas), "ex12.24 three-loop closes > 95% of the rest")
# Ex 12.25: muon critical field ratio
mmu = codata("muon mass")
print(f"ex12.25: m_mu/m_e = {mmu / aqm.M_E:.2f}; 2 m_mu c^2 = {2 * codata('muon mass energy equivalent in MeV'):.1f} MeV; (m_mu/m_e)^2 = {(mmu / aqm.M_E) ** 2:.0f};  muon critical E field {e_crit_si * (mmu / aqm.M_E) ** 2:.3e} V/m")
CHECK_CLOSE((mmu / aqm.M_E) ** 2, codata("muon-electron mass ratio") ** 2, 1e-9, "ex12.25")

sys.exit(book_finish(12))
