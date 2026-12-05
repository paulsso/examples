"""ch08.py - the worked examples of Chapter 8, Spin One-Half.

Every number the chapter quotes is printed here and checked against an
independent value: a hand computation, a closed form, a second method
(scipy.linalg.expm, a numerical eigensolver, Rodrigues' rotation formula,
a thermal density matrix) or a CODATA constant.
Spin operators are in units of hbar (qm.spin_operators() with hbar = 1);
laboratory quantities are SI.
"""

import math, sys
import itertools
import numpy as np
from scipy import constants as sc
from scipy import linalg
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qm

SX, SY, SZ = qm.PAULI
I2 = qm.SIGMA_0
UP = np.array([1.0, 0.0], dtype=complex)
DOWN = np.array([0.0, 1.0], dtype=complex)
R2 = math.sqrt(2.0)


def n_sigma(n):
    return sum(c * s for c, s in zip(n, qm.PAULI))


def unit(theta, phi):
    return np.array([math.sin(theta) * math.cos(phi), math.sin(theta) * math.sin(phi), math.cos(theta)])


def vec(v, digits=6):
    """A real 3-vector as '(a, b, c)' with fixed digits; -0 printed as 0."""
    return "(" + ", ".join(f"{(x if abs(x) >= 0.5 * 10 ** -digits else 0.0):.{digits}f}" for x in v) + ")"


def cnum(z, digits=6):
    """A complex number as '+a+bi' with fixed digits; -0 printed as +0."""
    re_, im_ = (0.0 if abs(x) < 0.5 * 10 ** -digits else x for x in (z.real, z.imag))
    return f"{re_:+.{digits}f}{im_:+.{digits}f}i"


def maxabs(a):
    return float(np.max(np.abs(a)))


def rodrigues(axis, angle):
    """3x3 rotation matrix by `angle` about the unit vector `axis` (right-hand rule)."""
    n = np.asarray(axis, float) / np.linalg.norm(axis)
    k = np.array([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]])
    return np.eye(3) + math.sin(angle) * k + (1 - math.cos(angle)) * k @ k


levi = np.zeros((3, 3, 3))
for perm in itertools.permutations(range(3)):
    levi[perm] = np.linalg.det(np.eye(3)[list(perm)])

AMU = sc.physical_constants["atomic mass constant"][0]
G_N = sc.physical_constants["neutron g factor"][0]
M_N = sc.physical_constants["neutron mass"][0]

# ============================================================================
#  8.1 Stern-Gerlach and the two-state space
# ============================================================================

example("8.1", "Deflection of a silver atom")
mu_z = abs(qm.G_ELECTRON) / 2 * qm.MU_B           # |mu_z| of one unpaired electron spin
m_ag = 107.8682 * AMU
grad, length, speed = 1000.0, 0.035, 500.0         # T/m, m, m/s
force = mu_z * grad
acc = force / m_ag
t_mag = length / speed
z_exit = 0.5 * acc * t_mag ** 2
print(f"mu_z = {mu_z:.4e} J/T   force = {force:.4e} N   acceleration = {acc:.4e} m/s^2")
print(f"time in magnet = {t_mag * 1e6:.1f} us   deflection = +/-{z_exit * 1e3:.4f} mm   splitting = {2 * z_exit * 1e3:.4f} mm")
CHECK_CLOSE(mu_z / qm.MU_B, 1.00115965, 1e-8, "mu_z = (|g|/2) mu_B")
# hand value with 4-digit constants: 9.274e-24 * 1.0012 * 1000 / (107.87 * 1.6605e-27) * (7e-5)^2 / 2
hand = 9.274e-24 * 1.0012 * 1000 / (107.87 * 1.6605e-27) * (7e-5) ** 2 / 2
CHECK_CLOSE(z_exit, hand, 1e-3, "deflection matches hand value")
# second method: step the equation of motion z'' = F/m with velocity Verlet
z, vz, dt = 0.0, 0.0, t_mag / 1000
for _ in range(1000):
    vz_half = vz + 0.5 * acc * dt
    z += vz_half * dt
    vz = vz_half + 0.5 * acc * dt
CHECK_CLOSE(z, z_exit, 1e-12, "Verlet trajectory gives the same deflection")
CHECK_CLOSE(2 * z_exit * 1e3, 0.2540, 1e-4, "splitting 0.2540 mm")
CHECK(acc / sc.g > 5000, "more than five thousand times g")
CHECK(abs(z_exit * 1e3 - 0.125) < 0.005, "deflection about an eighth of a millimetre")

example("8.2", "A classical band against two quantum spots")
rng = np.random.default_rng(1922)
n_atoms = 100_000
v = rng.normal(size=(n_atoms, 3))
cos_cl = v[:, 2] / np.linalg.norm(v, axis=1)          # mu_z/|mu| for isotropic classical moments
cos_qm = np.where(rng.random(n_atoms) < 0.5, 1.0, -1.0)  # unpolarized beam: +1 or -1, each with 1/2
edges = np.linspace(-1, 1, 6)
h_cl = np.histogram(cos_cl, edges)[0] / n_atoms
h_qm = np.histogram(cos_qm, edges)[0] / n_atoms
print(f"{n_atoms} atoms; fraction landing in five equal bins of mu_z/|mu| from -1 to +1:")
print("  classical (isotropic):  " + "  ".join(f"{x:.4f}" for x in h_cl))
print("  quantum (spin 1/2):     " + "  ".join(f"{x:.4f}" for x in h_qm))
inner_cl = float(np.mean(np.abs(cos_cl) < 0.5))
inner_qm = float(np.mean(np.abs(cos_qm) < 0.5))
print(f"  fraction with |mu_z| < |mu|/2: classical {inner_cl:.4f}, quantum {inner_qm:.4f}")
sig = math.sqrt(0.2 * 0.8 / n_atoms)
CHECK(all(abs(x - 0.2) < 5 * sig for x in h_cl), "classical bins flat (uniform cos theta) within 5 sigma")
CHECK(h_qm[1] == h_qm[2] == h_qm[3] == 0.0, "quantum: nothing in the middle bins")
CHECK(abs(h_qm[0] - 0.5) < 5 * math.sqrt(0.25 / n_atoms), "quantum: half in the bottom bin")
CHECK(abs(inner_cl - 0.5) < 5 * math.sqrt(0.25 / n_atoms), "classical: half within |mu|/2")
CHECK(inner_qm == 0.0, "quantum: none within |mu|/2")
CHECK_CLOSE(sig, 0.0013, 1e-4, "binomial noise per bin about 0.0013")

example("8.3", "The length of a spin-1/2 vector")
print(" j    spots 2j+1   |J|/hbar    cone angle for m = j (deg)")
for j in (0.5, 1.0, 1.5):
    jx, jy, jz = qm.angular_momentum_matrices(j)
    j2 = np.linalg.eigvalsh(jx @ jx + jy @ jy + jz @ jz)
    length_j = math.sqrt(j2.max())
    ang = math.degrees(qm.vector_model_angle(j, j))
    print(f" {j:3.1f}  {int(round(2 * j + 1)):5d}        {length_j:.6f}    {ang:.4f}")
    CHECK_CLOSE(length_j, math.sqrt(j * (j + 1)), 1e-13, "|J| = sqrt(j(j+1)) from the J^2 matrix")
    CHECK_CLOSE(ang, math.degrees(math.acos(np.linalg.eigvalsh(jz).max() / length_j)), 1e-10,
                "cone angle from J_z and J^2 eigenvalues")
CHECK_CLOSE(math.degrees(qm.vector_model_angle(0.5, 0.5)), math.degrees(math.acos(1 / math.sqrt(3))), 1e-12,
            "spin 1/2: angle = arccos(1/sqrt 3)")
CHECK_CLOSE(math.degrees(qm.vector_model_angle(0.5, 0.5)), 54.7356, 1e-6, "54.7356 deg")

example("8.4", "Probabilities from a spinor")
psi = np.array([3, 4j]) / 5
sx, sy, sz = qm.spin_operators()
p_up, p_dn = abs(psi[0]) ** 2, abs(psi[1]) ** 2
mean_sz = qm.expectation(sz, psi).real
spread = qm.operator_spread(sz, psi)
print(f"psi = (3, 4i)/5: norm {np.vdot(psi, psi).real:.6f}")
print(f"P(up) = {p_up:.6f}   P(down) = {p_dn:.6f}   <S_z> = {mean_sz:+.6f} hbar   Delta S_z = {spread:.6f} hbar")
CHECK_CLOSE(p_up, 9 / 25, 1e-15, "P(up) = 9/25")
CHECK_CLOSE(p_dn, 16 / 25, 1e-15, "P(down) = 16/25")
CHECK_CLOSE(mean_sz, 0.5 * 9 / 25 - 0.5 * 16 / 25, 1e-15, "<S_z> = -0.14")
CHECK_CLOSE(spread, math.sqrt(0.25 - 0.14 ** 2), 1e-15, "Delta S_z = 0.48")

example("8.5", "Six states on three axes")
plus_x, minus_x = np.array([1, 1]) / R2, np.array([1, -1]) / R2
plus_y, minus_y = np.array([1, 1j]) / R2, np.array([1, -1j]) / R2
six = [("+z", UP), ("-z", DOWN), ("+x", plus_x), ("-x", minus_x), ("+y", plus_y), ("-y", minus_y)]
print("|<a|b>|^2   " + "  ".join(f"{name:>5}" for name, _ in six))
table = np.array([[abs(np.vdot(a, b)) ** 2 for _, b in six] for _, a in six])
for (name, _), row in zip(six, table):
    print(f"   {name:>5}   " + "  ".join(f"{x:5.2f}" for x in row))
want = np.full((6, 6), 0.5)
for k in range(3):
    want[2 * k:2 * k + 2, 2 * k:2 * k + 2] = np.eye(2)
CHECK(maxabs(table - want) < 1e-15, "overlaps: 1 on the diagonal, 0 within an axis, 1/2 across axes")
sy_built = 0.5 * (np.outer(plus_y, plus_y.conj()) - np.outer(minus_y, minus_y.conj()))
sx_built = 0.5 * (np.outer(plus_x, plus_x.conj()) - np.outer(minus_x, minus_x.conj()))
print(f"S_x built from |+-x>: {np.array2string(sx_built.real, precision=2, floatmode='fixed').replace(chr(10), '')}")
print(f"S_y built from |+-y>: [[0, -0.5i], [+0.5i, 0]]")
CHECK(maxabs(sx_built - sx) < 1e-15, "S_x from its eigenvectors = spin_operators()[0]")
CHECK(maxabs(sy_built - sy) < 1e-15, "S_y from its eigenvectors = spin_operators()[1]")
CHECK(abs(sy_built[0, 1] + 0.5j) < 1e-15 and abs(sy_built[1, 0] - 0.5j) < 1e-15, "S_y entries -i/2, +i/2")

example("8.6", "Eigenvalues +-hbar/2 along any axis")
print("axis n                          eigenvalues of S.n     |<v+|spin_state>|")
for label, (th, ph) in (("z", (0.0, 0.0)), ("(1,1,1)/sqrt3", (math.acos(1 / math.sqrt(3)), math.pi / 4)),
                        ("theta=1.1, phi=0.7", (1.1, 0.7))):
    n = unit(th, ph)
    w, vecs = np.linalg.eigh(0.5 * n_sigma(n))
    ov = abs(np.vdot(vecs[:, 1], qm.spin_state(th, ph)))
    print(f"  {label:22s}  {vec(n, 4):26s} {w[0]:+.6f} {w[1]:+.6f}   {ov:.6f}")
    CHECK(maxabs(w - [-0.5, 0.5]) < 1e-14, "eigenvalues of S.n are -1/2, +1/2")
    CHECK_CLOSE(ov, 1.0, 1e-14, "upper eigenvector is spin_state(theta, phi) up to a phase")
    m = n_sigma(n)
    CHECK(abs(np.trace(m)) < 1e-15 and abs(np.linalg.det(m) + 1) < 1e-14, "Tr(n.sigma) = 0, det = -1")

# ============================================================================
#  8.2 The Pauli algebra
# ============================================================================

example("8.7", "Nine products, exactly")
dev = max(maxabs(qm.PAULI[i] @ qm.PAULI[j] - (i == j) * I2
                 - 1j * sum(levi[i, j, k] * qm.PAULI[k] for k in range(3)))
          for i in range(3) for j in range(3))
print(f"max |sigma_i sigma_j - delta_ij - i eps_ijk sigma_k| over the 9 products: {dev:.1e}")
xy = SX @ SY
print(f"sigma_x sigma_y = [[{xy[0, 0].imag:+.0f}i, {abs(xy[0, 1]):.0f}], [{abs(xy[1, 0]):.0f}, {xy[1, 1].imag:+.0f}i]] = i sigma_z")
CHECK(dev == 0.0, "Pauli product rule exact")
CHECK(np.array_equal(xy, 1j * SZ), "sigma_x sigma_y = i sigma_z exactly")
CHECK(np.array_equal(SY @ SX, -1j * SZ), "sigma_y sigma_x = -i sigma_z exactly")
CHECK(all(np.array_equal(s @ s, I2) for s in qm.PAULI), "sigma_i^2 = 1")

example("8.8", "Spin commutators and S^2")
c_xy = qm.commutator(sx, sy) - 1j * sz
c_yz = qm.commutator(sy, sz) - 1j * sx
c_zx = qm.commutator(sz, sx) - 1j * sy
s2 = sx @ sx + sy @ sy + sz @ sz
print(f"[S_x,S_y] - iS_z, [S_y,S_z] - iS_x, [S_z,S_x] - iS_y: max entries {maxabs(c_xy):.1e}, {maxabs(c_yz):.1e}, {maxabs(c_zx):.1e}")
print(f"S^2 = {s2[0, 0].real:.2f} * 1 (off-diagonal {maxabs(s2 - np.diag(np.diag(s2))):.1e});  s(s+1) for s = 1/2: {0.5 * 1.5:.2f}")
CHECK(maxabs(c_xy) == 0 and maxabs(c_yz) == 0 and maxabs(c_zx) == 0, "cyclic commutators exact")
CHECK(maxabs(s2 - 0.75 * I2) == 0, "S^2 = 3/4 exactly")
jx, jy, jz = qm.angular_momentum_matrices(0.5)
CHECK(maxabs(jx - sx) < 1e-15 and maxabs(jy - sy) < 1e-15 and maxabs(jz - sz) < 1e-15,
      "Chapter 9's j = 1/2 matrices are S = sigma/2")

example("8.9", "Expanding a Hermitian 2x2 matrix in Pauli matrices")
m = qm.random_hermitian(2, seed=3)
basis = (I2,) + qm.PAULI
coef = np.array([np.trace(b @ m).real / 2 for b in basis])
rebuilt = sum(c * b for c, b in zip(coef, basis))
a_len = float(np.linalg.norm(coef[1:]))
w = np.linalg.eigvalsh(m)
print(f"M = random_hermitian(2, seed=3):  a0 = {coef[0]:+.6f}, a = {vec(coef[1:])}")
print(f"max |M - (a0 + a.sigma)| = {'below 1e-15' if maxabs(rebuilt - m) < 1e-15 else 'LARGE'}")
print(f"a0 -/+ |a| = {coef[0] - a_len:+.6f}, {coef[0] + a_len:+.6f};  eigvalsh: {w[0]:+.6f}, {w[1]:+.6f}")
CHECK(maxabs(rebuilt - m) < 1e-15, "M = a0 + a.sigma")
CHECK(maxabs(w - [coef[0] - a_len, coef[0] + a_len]) < 1e-14, "eigenvalues a0 -+ |a|")
CHECK_CLOSE(w[1] - w[0], 3.824953, 1e-6, "splitting 2|a| = 3.824953")
lo, hi = qm.two_level_energies(m[0, 0].real, m[1, 1].real, m[0, 1])
CHECK(abs(lo - w[0]) < 1e-14 and abs(hi - w[1]) < 1e-14, "Chapter 7's two_level_energies agrees")
CHECK(all(abs(np.trace(s)) == 0 for s in qm.PAULI), "Pauli matrices are traceless")

example("8.10", "The vector identity with random vectors")
rng = np.random.default_rng(8)
worst = 0.0
for _ in range(5):
    a, b = rng.normal(size=3), rng.normal(size=3)
    lhs = n_sigma(a) @ n_sigma(b)
    rhs = np.dot(a, b) * I2 + 1j * n_sigma(np.cross(a, b))
    worst = max(worst, maxabs(lhs - rhs))
a, b = np.array([1.0, 2.0, 0.0]), np.array([0.0, 1.0, 3.0])
lhs = n_sigma(a) @ n_sigma(b)
print(f"a = (1, 2, 0), b = (0, 1, 3): a.b = {np.dot(a, b):.0f}, a x b = ({', '.join(f'{x:.0f}' for x in np.cross(a, b))})")
print(f"(a.sigma)(b.sigma) = [[{lhs[0, 0].real:.0f}{lhs[0, 0].imag:+.0f}i, {lhs[0, 1].real:+.0f}{lhs[0, 1].imag:+.0f}i], "
      f"[{lhs[1, 0].real:+.0f}{lhs[1, 0].imag:+.0f}i, {lhs[1, 1].real:.0f}{lhs[1, 1].imag:+.0f}i]]")
print(f"five random pairs: identity holds to 1e-14: {worst < 1e-14}")
CHECK(worst < 1e-14, "identity holds for random vectors")
CHECK(maxabs(lhs - (2 * I2 + 1j * n_sigma([6, -3, 1]))) == 0, "(a.s)(b.s) = 2 + i(6,-3,1).s exactly")

example("8.11", "The rotation operator against expm")
axis = [1.0, 1.0, 0.0]
n_ax = np.array(axis) / R2
print("rotation about (1,1,0)/sqrt2:  angle   R_00 = cos(angle/2)   max |R - expm|")
for ang, want in ((math.pi / 2, math.cos(math.pi / 4)), (2 * math.pi, -1.0), (4 * math.pi, 1.0)):
    r = qm.spin_rotation(ang, axis)
    r_exp = linalg.expm(-0.5j * ang * n_sigma(n_ax))
    ok = maxabs(r - r_exp) < 1e-14
    print(f"                              {ang / math.pi:3.1f}pi    {r[0, 0].real:+.6f}             {'< 1e-14' if ok else 'LARGE'}")
    CHECK(ok, "spin_rotation = expm to 1e-14")
    CHECK_CLOSE(r[0, 0].real, want, 1e-14, "R_00 = cos(angle/2)")
CHECK(maxabs(qm.spin_rotation(2 * math.pi, axis) + I2) < 1e-15, "R(2 pi) = -1")
CHECK(maxabs(qm.spin_rotation(4 * math.pi, axis) - I2) < 1e-15, "R(4 pi) = +1")

# ============================================================================
#  8.3 The Bloch sphere and measurement
# ============================================================================

example("8.12", "A state at theta = 60 degrees")
th, ph = math.pi / 3, 0.4
st = qm.spin_state(th, ph)
n_hat = unit(th, ph)
print(f"|n+> = ({st[0].real:.6f}, {st[1].real:.6f}{st[1].imag:+.6f}i)")
print(f"P(S_z = +hbar/2) = {abs(st[0]) ** 2:.6f};  Bloch vector {vec(qm.bloch_vector(st))}")
print(f"n = (sin th cos ph, sin th sin ph, cos th) = {vec(n_hat)}")
CHECK_CLOSE(abs(st[0]) ** 2, math.cos(th / 2) ** 2, 1e-14, "P(+z) = cos^2(theta/2) = 3/4")
CHECK_CLOSE(abs(st[0]) ** 2, 0.75, 1e-14, "P = 0.75")
CHECK(maxabs(n_sigma(n_hat) @ st - st) < 1e-14, "n.sigma |n+> = |n+>")
CHECK(maxabs(qm.bloch_vector(st) - n_hat) < 1e-14, "Bloch vector = n")

example("8.13", "Reading a spinor's direction")
psi = np.array([3, 4j]) / 5
bv = qm.bloch_vector(psi)
a_, b_ = psi
hand = np.array([2 * (a_.conjugate() * b_).real, 2 * (a_.conjugate() * b_).imag, abs(a_) ** 2 - abs(b_) ** 2])
theta_r = math.acos(bv[2])
phi_r = math.atan2(bv[1], bv[0])
print(f"psi = (3, 4i)/5: Bloch vector {vec(bv)}, length {np.linalg.norm(bv):.6f}")
print(f"theta = {math.degrees(theta_r):.6f} deg, phi = {math.degrees(phi_r):.6f} deg;  |<spin_state(theta, phi)|psi>| = {abs(np.vdot(qm.spin_state(theta_r, phi_r), psi)):.6f}")
CHECK(maxabs(bv - hand) < 1e-15, "Bloch vector = (2 Re a*b, 2 Im a*b, |a|^2 - |b|^2)")
CHECK(maxabs(bv - [0, 0.96, -0.28]) < 1e-15, "Bloch vector (0, 0.96, -0.28)")
CHECK_CLOSE(math.degrees(theta_r), math.degrees(math.acos(-0.28)), 1e-12, "theta = arccos(-0.28)")
CHECK_CLOSE(math.degrees(theta_r), 106.260205, 1e-8, "theta = 106.260205 deg")
CHECK_CLOSE(math.degrees(phi_r), 90.0, 1e-12, "phi = 90 deg")
CHECK(abs(math.degrees(theta_r) - 90 - 16) < 0.5, "tipped about 16 deg below the equator")
CHECK_CLOSE(abs(np.vdot(qm.spin_state(theta_r, phi_r), psi)), 1.0, 1e-14, "same ray")

example("8.14", "Antipodes are orthogonal")
rng = np.random.default_rng(5)
print("angle between n and m (deg)   |<n+|m+>|^2   cos^2(angle/2)")
for _ in range(4):
    t1, t2 = np.arccos(rng.uniform(-1, 1, 2))
    p1, p2 = rng.uniform(0, 2 * math.pi, 2)
    n1, n2 = unit(t1, p1), unit(t2, p2)
    big = math.acos(np.clip(np.dot(n1, n2), -1, 1))
    ov = abs(np.vdot(qm.spin_state(t1, p1), qm.spin_state(t2, p2))) ** 2
    print(f"        {math.degrees(big):8.4f}               {ov:.6f}      {math.cos(big / 2) ** 2:.6f}")
    CHECK_CLOSE(ov, math.cos(big / 2) ** 2, 1e-13, "overlap = cos^2(angle/2)")
    CHECK_CLOSE(ov, (1 + np.dot(n1, n2)) / 2, 1e-13, "overlap = (1 + n.m)/2")
t1, p1 = 1.1, 0.7
ov_anti = abs(np.vdot(qm.spin_state(t1, p1), qm.spin_state(math.pi - t1, p1 + math.pi))) ** 2
print(f"        {180.0:8.4f}               {ov_anti:.6f}      {0.0:.6f}   (antipodal pair)")
CHECK(ov_anti < 1e-30, "antipodal spinors are orthogonal")
ov_perp = abs(np.vdot(UP, plus_x)) ** 2
CHECK_CLOSE(ov_perp, 0.5, 1e-15, "perpendicular axes: overlap 1/2, not 0")
CHECK_CLOSE(math.degrees(math.acos(math.sqrt(ov_perp))), 45.0, 1e-9, "45 deg apart in Hilbert space")

example("8.15", "The projector onto '+' along n")
th, ph = 1.1, 0.7
P = qm.spin_projector(th, ph)
Pm = qm.spin_projector(math.pi - th, ph + math.pi)
w = np.linalg.eigvalsh(P)
print(f"n at theta = 1.1, phi = 0.7:  Tr P = {np.trace(P).real:.6f}, eigenvalues {abs(w[0]):.6f}, {w[1]:.6f}")
print(f"P^2 = P, P = P^dagger, P_+ + P_- = 1, P_+ P_- = 0: all to 1e-15: "
      f"{maxabs(P @ P - P) < 1e-15 and maxabs(P - P.conj().T) < 1e-15 and maxabs(P + Pm - I2) < 1e-15 and maxabs(P @ Pm) < 1e-15}")
prob = qm.expectation(P, UP).real
print(f"P(+n) for |+z> = <+z|P|+z> = {prob:.6f};  cos^2(theta/2) = {math.cos(th / 2) ** 2:.6f}")
st = qm.spin_state(th, ph)
CHECK(maxabs(P - np.outer(st, st.conj())) < 1e-15, "(1 + n.sigma)/2 = |n+><n+|")
CHECK(maxabs(w - [0, 1]) < 1e-15, "eigenvalues 0 and 1")
CHECK(maxabs(P @ P - P) < 1e-15 and maxabs(P + Pm - I2) < 1e-15 and maxabs(P @ Pm) < 1e-15, "projector algebra")
CHECK_CLOSE(prob, math.cos(0.55) ** 2, 1e-15, "probability cos^2(0.55)")

example("8.16", "Counting particles at five analyzer angles")
rng = np.random.default_rng(0)
n_part = 1000
print(f"{n_part} particles prepared |+z> per angle")
print("  angle (deg)   P(+) = cos^2(angle/2)   count '+'   expected +- std")
for deg in (0, 45, 90, 120, 180):
    p = qm.expectation(qm.spin_projector(math.radians(deg), 0.0), UP).real
    count = int(np.sum(rng.random(n_part) < p))
    std = math.sqrt(n_part * p * (1 - p))
    print(f"  {deg:8d}       {p:.6f}                {count:5d}       {n_part * p:6.1f} +- {std:4.1f}")
    CHECK_CLOSE(p, math.cos(math.radians(deg) / 2) ** 2, 1e-15, "P(+) = cos^2(angle/2)")
    CHECK(abs(count - n_part * p) <= 4 * std + 1e-9, "count within 4 std of expectation")
CHECK(qm.expectation(qm.spin_projector(math.pi, 0.0), UP).real < 1e-30, "180 deg: never '+'")

example("8.17", "Unpolarized and partially polarized beams")
proj = lambda s: np.outer(s, s.conj())  # noqa: E731
rho_z = 0.5 * (proj(UP) + proj(DOWN))
rho_x = 0.5 * (proj(plus_x) + proj(minus_x))
rho_08 = 0.8 * proj(UP) + 0.2 * proj(DOWN)
rho_sup = proj(plus_x)
rng = np.random.default_rng(3)
th_r, ph_r = math.acos(rng.uniform(-1, 1)), rng.uniform(0, 2 * math.pi)
p_rand = qm.expectation(qm.spin_projector(th_r, ph_r), rho_z).real
print(f"50/50 mix of |+-z> vs 50/50 mix of |+-x>: same rho = 1/2 to 1e-15: {maxabs(rho_z - rho_x) < 1e-15 and maxabs(rho_z - I2 / 2) < 1e-15}")
print("beam                           Bloch vector r               |r|        Tr rho^2")
for label, rho in (("50/50 mix of |+z>, |-z>", rho_z), ("80/20 mix of |+z>, |-z>", rho_08),
                   ("superposition |+x>", rho_sup)):
    r = qm.bloch_vector(rho)
    pur = np.trace(rho @ rho).real
    print(f"  {label:28s} {vec(r):28s} {np.linalg.norm(r):.6f}   {pur:.6f}")
    CHECK_CLOSE(pur, (1 + np.dot(r, r)) / 2, 1e-15, "purity = (1 + |r|^2)/2")
    CHECK(maxabs(rho - 0.5 * (I2 + n_sigma(r))) < 1e-15, "rho = (1 + r.sigma)/2")
print(f"unpolarized beam along a random axis: P(+) = {p_rand:.6f}")
CHECK(maxabs(rho_z - rho_x) < 1e-15, "the two mixtures are the same rho = 1/2")
CHECK(maxabs(qm.bloch_vector(rho_08) - [0, 0, 0.6]) < 1e-15, "80/20 mix: r = (0, 0, 0.6)")
CHECK_CLOSE(np.trace(rho_08 @ rho_08).real, 0.68, 1e-15, "purity 0.68")
CHECK_CLOSE(p_rand, 0.5, 1e-15, "unpolarized: 1/2 along any axis")

example("8.18", "Three magnets: z, x, z")
after_x = qm.spin_projector(math.pi / 2, 0.0) @ UP
p_x = np.vdot(after_x, after_x).real
end_dn = qm.spin_projector(math.pi, 0.0) @ after_x
end_up = qm.spin_projector(0.0, 0.0) @ after_x
p_dn, p_up = np.vdot(end_dn, end_dn).real, np.vdot(end_up, end_up).real
p_direct = np.linalg.norm(qm.spin_projector(math.pi, 0.0) @ UP) ** 2
print(f"z+ -> x filter passes {p_x:.4f}; then z: +z {p_up:.4f}, -z {p_dn:.4f} of the original beam")
print(f"z+ -> z analyzer directly: -z {p_direct:.4f}")
CHECK_CLOSE(p_x, 0.5, 1e-14, "x filter passes 1/2")
CHECK_CLOSE(p_dn, 0.25, 1e-14, "-z fraction 1/4")
CHECK_CLOSE(p_up, 0.25, 1e-14, "+z fraction 1/4")
CHECK(p_direct < 1e-30, "no x filter: -z fraction 0")

example("8.19", "Polarizers and spins compared")
print("analyzer angle    photon: cos^2(alpha)    spin axis 2*alpha: cos^2(alpha)")
for deg in (0, 30, 45, 60, 90):
    al = math.radians(deg)
    ph_amp = abs(np.dot([1.0, 0.0], [math.cos(al), math.sin(al)])) ** 2
    sp = abs(np.vdot(qm.spin_state(2 * al, 0.0), UP)) ** 2
    print(f"   {deg:3d} deg            {ph_amp:.6f}                   {sp:.6f}")
    CHECK_CLOSE(ph_amp, sp, 1e-15, "Malus's law = spin law with doubled angle")
photon_chain = math.cos(math.radians(45)) ** 2 * math.cos(math.radians(45)) ** 2
print(f"polarizers 0 -> 45 -> 90 deg pass {photon_chain:.4f} of the polarized light (0 without the middle one)")
CHECK_CLOSE(photon_chain, p_dn, 1e-15, "three polarizers = z, x, -z spin chain = 1/4")

example("8.20", "Turning a beam around with N filters")
print("   N   projector chain   cos^(2N)(pi/2N)   1 - pi^2/(4N)")
for n_f in (1, 2, 3, 9, 30, 100):
    state = UP.copy()
    for k in range(1, n_f + 1):
        state = qm.spin_projector(k * math.pi / n_f, 0.0) @ state
    frac = np.vdot(state, state).real
    closed = math.cos(math.pi / (2 * n_f)) ** (2 * n_f)
    print(f" {n_f:3d}      {frac:.6f}          {closed:.6f}          {1 - math.pi ** 2 / (4 * n_f):+.6f}")
    CHECK_CLOSE(frac, closed, 1e-13, "chain = cos^(2N)(pi/2N)")
CHECK_CLOSE(math.cos(math.pi / 18) ** 18, 0.759148, 1e-6, "N = 9: 0.759148")
CHECK_CLOSE(math.cos(math.pi / 6) ** 6, 27 / 64, 1e-15, "N = 3: (3/4)^3 = 27/64")
CHECK(math.cos(math.pi / 200) ** 200 > 0.975, "N = 100 loses less than 2.5%")
CHECK(abs(math.cos(math.pi / 200) ** 200 - (1 - math.pi ** 2 / 400) - 3.0e-4) < 0.1e-4, "approximation good to 3e-4 at N = 100")

# ============================================================================
#  8.4 Spin in a magnetic field
# ============================================================================

example("8.21", "The Zeeman splitting of an electron spin")
gam_e = qm.gyromagnetic_ratio(qm.G_ELECTRON, qm.MU_B)
f_1t = qm.larmor_frequency(gam_e, 1.0)
de_ev = sc.h * f_1t / sc.e
de_k = sc.h * f_1t / sc.k
x300 = sc.h * f_1t / (2 * sc.k * 300.0)
# thermal state as a density matrix, H = -gamma B S_z = +|gamma| B S_z for the electron (gamma < 0)
h_e = sc.hbar * gam_e * 1.0 * (SZ / 2)
rho_th = linalg.expm(-h_e / (sc.k * 300.0))
rho_th /= np.trace(rho_th)
pol = qm.bloch_vector(rho_th)[2]
print(f"electron in B = 1 T: f = {f_1t / 1e9:.6f} GHz, Delta E = h f = {de_ev * 1e6:.4f} ueV = {de_k:.4f} K x k_B")
print(f"at 300 K: <sigma_z> = {pol:+.6f} (spin down favoured; tanh(DeltaE/2kT) = {math.tanh(x300):.6f})")
CHECK_CLOSE(de_ev, abs(qm.G_ELECTRON) * qm.MU_B * 1.0 / sc.e, 1e-12, "h f = |g| mu_B B")
CHECK_CLOSE(de_ev * 1e6, 115.8, 1e-3, "about 116 ueV")
CHECK_CLOSE(pol, -math.tanh(x300), 1e-12, "thermal <sigma_z> = -tanh(DeltaE/2kT)")
CHECK_CLOSE(de_k, 1.3449, 1e-4, "1.345 K")
CHECK_CLOSE(sc.k * 300 / sc.e * 1e3, 26, 0.01, "kT at 300 K about 26 meV")
CHECK_CLOSE(abs(pol) * 100, 0.22, 0.01, "polarization 0.22%")

example("8.22", "Precession of |+x>")
om = 2 * math.pi
hz = om * sz
print("H = omega S_z, omega = 2 pi (period T = 1), start |+x>")
print("   t/T     <sigma> from evolve          (cos wt, sin wt, 0)")
worst = 0.0
for t in (0.0, 0.125, 0.25, 0.5, 0.75):
    bv = qm.bloch_vector(qm.evolve(hz, plus_x, t))
    cl = np.array([math.cos(om * t), math.sin(om * t), 0.0])
    worst = max(worst, maxabs(bv - cl))
    print(f"  {t:5.3f}   {vec(bv, 4):26s}   {vec(cl, 4)}")
CHECK(worst < 1e-13, "Bloch vector precesses as (cos wt, sin wt, 0)")
e_lev = np.linalg.eigvalsh(hz)
CHECK(maxabs(e_lev - [-math.pi, math.pi]) < 1e-14, "levels -+ hbar omega/2")

example("8.23", "Precession about a tilted field")
hz_t = om * (sz + 0.5 * sx)
axis_t = np.array([0.5, 0.0, 1.0]) / math.sqrt(1.25)
w_t = om * math.sqrt(1.25)
period_t = 2 * math.pi / w_t
ts = np.linspace(0, period_t, 41)
bvs = np.array([qm.bloch_vector(qm.evolve(hz_t, UP, t)) for t in ts])
along = bvs @ axis_t
p_dn = np.array([abs(qm.evolve(hz_t, UP, t)[1]) ** 2 for t in ts])
print(f"H = omega (S_z + 0.5 S_x): axis {vec(axis_t)}, rate {w_t / om:.6f} omega, period {period_t:.6f} T")
print(f"from |+z>: n.<sigma> stays {along.min():.6f}..{along.max():.6f}; lowest z = {bvs[:, 2].min():.6f} at t = {ts[np.argmin(bvs[:, 2])]:.6f}")
print(f"max P(down) = {p_dn.max():.6f};  Rabi: Omega^2/(Omega^2 + Delta^2) with Omega = omega/2, Delta = omega: {0.25 / 1.25:.6f}")
CHECK(np.ptp(along) < 1e-13, "component along the field axis is conserved")
CHECK_CLOSE(along[0], 1 / math.sqrt(1.25), 1e-14, "n_z = 1/sqrt(1.25)")
CHECK_CLOSE(bvs[:, 2].min(), 0.6, 1e-13, "lowest z = cos(2 alpha) = 0.6")
CHECK_CLOSE(ts[np.argmin(bvs[:, 2])], period_t / 2, 1e-12, "reached at half a period")
CHECK(maxabs(bvs[-1] - [0, 0, 1]) < 1e-13, "back at +z after one period")
CHECK(maxabs(p_dn - qm.rabi_probability(ts, 0.5 * om, om)) < 1e-13, "P(down) = Chapter 7's Rabi formula")
CHECK_CLOSE(p_dn.max(), 0.2, 1e-13, "max P(down) = 0.2")

example("8.24", "Spinor rotation against vector rotation")
st = qm.spin_state(1.1, 0.7)
ax = np.array([1.0, 2.0, 2.0])
ang = 1.0
b_rot = qm.bloch_vector(qm.spin_rotation(ang, ax) @ st)
b_rod = rodrigues(ax, ang) @ qm.bloch_vector(st)
print(f"Bloch vector of |n+> (theta = 1.1, phi = 0.7): {vec(qm.bloch_vector(st))}")
print(f"rotate by 1 rad about (1,2,2)/3:")
print(f"  Bloch vector of R|n+>:            {vec(b_rot)}")
print(f"  Rodrigues 3x3 rotation of n:      {vec(b_rod)}")
r_y = qm.spin_rotation(1.1, [0, 1, 0]) @ UP
print(f"R_y(1.1)|+z> = ({r_y[0].real:.6f}, {r_y[1].real:.6f});  spin_state(1.1, 0) = ({math.cos(0.55):.6f}, {math.sin(0.55):.6f})")
CHECK(maxabs(b_rot - b_rod) < 1e-14, "SU(2) rotation of spinor = SO(3) rotation of Bloch vector")
CHECK(maxabs(r_y - qm.spin_state(1.1, 0.0)) < 1e-15, "R_y(theta)|+z> = |n(theta,0)+>")
CHECK(maxabs(qm.bloch_vector(-qm.spin_rotation(ang, ax) @ st) - b_rod) < 1e-14, "-R gives the same rotation")

example("8.25", "Rotations that do not commute")
rx, ry = qm.spin_rotation(math.pi / 2, [1, 0, 0]), qm.spin_rotation(math.pi / 2, [0, 1, 0])


def angle_axis(r):
    """Angle in [0, 2 pi] and axis of R = cos(a/2) - i sin(a/2) n.sigma."""
    c = (np.trace(r) / 2).real
    nv = np.array([(np.trace(s @ r) / 2 * 1j).real for s in qm.PAULI])   # Tr(sigma_k R)/2 = -i sin(a/2) n_k
    s_half = np.linalg.norm(nv)
    return 2 * math.atan2(s_half, c), nv / s_half


for label, r in (("R_x(90) R_y(90)", rx @ ry), ("R_y(90) R_x(90)", ry @ rx)):
    a_, n_ = angle_axis(r)
    print(f"{label}: takes +z to {vec(qm.bloch_vector(r @ UP), 4)}")
    print(f"    = one rotation by {math.degrees(a_):.4f} deg about {vec(n_ * math.sqrt(3), 4)}/sqrt3")
    CHECK(maxabs(r - qm.spin_rotation(a_, n_)) < 1e-14, "product = single rotation (angle, axis)")
    CHECK_CLOSE(math.degrees(a_), 120.0, 1e-12, "composite angle 120 deg")
CHECK(maxabs(qm.bloch_vector(rx @ ry @ UP) - [1, 0, 0]) < 1e-15, "Rx Ry |+z> -> +x")
CHECK(maxabs(qm.bloch_vector(ry @ rx @ UP) - [0, -1, 0]) < 1e-15, "Ry Rx |+z> -> -y")
CHECK(maxabs(rx @ ry - 0.5 * (I2 - 1j * (SX + SY + SZ))) < 1e-15, "Rx Ry = (1 - i(sx+sy+sz))/2")
CHECK(maxabs(ry @ rx - 0.5 * (I2 - 1j * (SX + SY - SZ))) < 1e-15, "Ry Rx = (1 - i(sx+sy-sz))/2")
CHECK(maxabs(rodrigues([1, 1, 1], 2 * math.pi / 3) @ np.array([1.0, 0, 0]) - [0, 1, 0]) < 1e-15
      and maxabs(rodrigues([1, 1, 1], 2 * math.pi / 3) @ np.array([0, 0, 1.0]) - [1, 0, 0]) < 1e-15,
      "120 deg about (1,1,1) cycles x -> y -> z -> x")

example("8.26", "One full turn flips the sign")
print("rotate |+x> about z:  angle    sqrt2 psi_up          sqrt2 psi_down        <sigma_x>")
for k in range(5):
    r = qm.spin_rotation(k * math.pi, [0, 0, 1]) @ plus_x
    print(f"                     {k}pi     {cnum(R2 * r[0])}   {cnum(R2 * r[1])}   {qm.bloch_vector(r)[0]:+.6f}")
    want = np.array([np.exp(-1j * k * math.pi / 2), np.exp(1j * k * math.pi / 2)]) / R2
    CHECK(maxabs(r - want) < 1e-15, "R_z(a)|+x> = (e^{-ia/2}, e^{ia/2})/sqrt2")
one_turn = qm.evolve(hz, plus_x, 1.0)
ratio = (one_turn / plus_x).real
print(f"Larmor, H = 2 pi S_z, after one period T: psi(T)/psi(0) = ({ratio[0]:.6f}, {ratio[1]:.6f}), "
      f"Bloch vector {vec(qm.bloch_vector(one_turn), 4)}")
CHECK(maxabs(one_turn + plus_x) < 1e-13, "psi(T) = -psi(0)")
CHECK(maxabs(qm.evolve(hz, plus_x, 2.0) - plus_x) < 1e-13, "psi(2T) = +psi(0)")
CHECK(maxabs(qm.bloch_vector(one_turn) - [1, 0, 0]) < 1e-13, "Bloch vector back after T")

example("8.27", "A neutron interferometer")
print("precession angle   I = |psi + R psi|^2/4   (1 + cos(angle/2))/2")
rng = np.random.default_rng(11)
psi_n = rng.normal(size=2) + 1j * rng.normal(size=2)
psi_n /= np.linalg.norm(psi_n)
for k in range(5):
    a_ = k * math.pi
    out = psi_n + qm.spin_rotation(a_, [0, 0, 1]) @ psi_n
    inten = np.vdot(out, out).real / 4
    print(f"      {k}pi              {inten:.6f}               {(1 + math.cos(a_ / 2)) / 2:.6f}")
    CHECK_CLOSE(inten, (1 + math.cos(a_ / 2)) / 2, 1e-14, "I = (1 + cos(a/2))/2 for any spinor")
gam_n = qm.gyromagnetic_ratio(G_N, qm.MU_N)
lam = 1.8e-10
v_n = sc.h / (M_N * lam)
bl_4pi = 4 * math.pi * v_n / gam_n
print(f"neutron |gamma|/2pi = {gam_n / (2 * math.pi) / 1e6:.4f} MHz/T; lambda = 1.8 A gives v = {v_n:.1f} m/s")
print(f"field x path for a 4 pi turn: B L = {bl_4pi * 1e5:.3f} mT cm (2 pi: {bl_4pi / 2 * 1e5:.3f} mT cm)")
CHECK_CLOSE(gam_n, sc.physical_constants["neutron gyromag. ratio"][0], 1e-8, "gamma_n vs CODATA")
CHECK_CLOSE(v_n, 2197.8, 1e-4, "v = h/(m lambda)")
CHECK_CLOSE(G_N, -3.826, 1e-3, "neutron g = -3.826")
CHECK_CLOSE(bl_4pi * 1e5, 4 * math.pi * 2197.8 / 1.83247e8 * 1e5, 1e-4, "B L hand value")

example("8.28", "ESR and MRI frequencies")
gam_p = qm.gyromagnetic_ratio(qm.G_PROTON, qm.MU_N)
f_e, f_p = qm.larmor_frequency(gam_e, 1.0), qm.larmor_frequency(gam_p, 1.0)
print(f"electron: g = {qm.G_ELECTRON:.8f}, gamma/2pi = {f_e / 1e9:.6f} GHz/T; at 0.35 T: {qm.larmor_frequency(gam_e, 0.35) / 1e9:.4f} GHz")
print(f"proton:   g = {qm.G_PROTON:.8f}, gamma/2pi = {f_p / 1e6:.5f} MHz/T; at 3 T: {qm.larmor_frequency(gam_p, 3.0) / 1e6:.3f} MHz")
ratio_formula = abs(qm.G_ELECTRON) / qm.G_PROTON * sc.m_p / sc.m_e
print(f"gamma_e/gamma_p = {gam_e / gam_p:.3f};  (|g_e|/g_p)(m_p/m_e) = {ratio_formula:.3f}")
CHECK_CLOSE(f_e / 1e6, sc.physical_constants["electron gyromag. ratio in MHz/T"][0], 1e-4, "electron vs CODATA")
CHECK_CLOSE(f_p / 1e6, sc.physical_constants["proton gyromag. ratio in MHz/T"][0], 1e-7, "proton vs CODATA")
CHECK_CLOSE(gam_e / gam_p, ratio_formula, 1e-9, "ratio = (|g_e|/g_p)(m_p/m_e)")
CHECK_CLOSE(gam_e / gam_p, sc.physical_constants["electron gyromag. ratio"][0]
            / sc.physical_constants["proton gyromag. ratio"][0], 1e-5, "ratio vs CODATA ratios")
CHECK_CLOSE(sc.m_p / sc.m_e, 1836, 1e-3, "mass ratio about 1836")

# ============================================================================
#  Exercise answers
# ============================================================================
print("\n--- Exercise answers")

# Ex 8.1: gradient for 1 mm splitting (deflection is linear in the gradient)
g_1mm = grad * 1e-3 / (2 * z_exit)
print(f"Ex 8.1: gradient for a 1 mm splitting: {g_1mm:.0f} T/m; at 250 m/s the 1000 T/m splitting is {2 * z_exit * 4 * 1e3:.3f} mm")
CHECK_CLOSE(g_1mm, 3937, 1e-3, "Ex 8.1 gradient")
CHECK_CLOSE(2 * z_exit * 4 * 1e3, 1.016, 1e-3, "Ex 8.1 slower atoms")

# Ex 8.2: classical fraction with |mu_z| > 0.9 |mu| (uniform cos theta)
outer = float(np.mean(np.abs(cos_cl) > 0.9))
print(f"Ex 8.2: classical fraction with |mu_z| > 0.9|mu|: exact 0.1, the sample of Example 8.2 gives {outer:.4f}")
CHECK(abs(outer - 0.1) < 5 * math.sqrt(0.09 / n_atoms), "Ex 8.2 sample within 5 sigma of 0.1")

# Ex 8.4: (1 + i, 2)/sqrt6
psi4 = np.array([1 + 1j, 2]) / math.sqrt(6)
print(f"Ex 8.4: P(up) = {abs(psi4[0]) ** 2:.6f}, P(down) = {abs(psi4[1]) ** 2:.6f}, <S_z> = {qm.expectation(sz, psi4).real:+.6f}")
CHECK_CLOSE(abs(psi4[0]) ** 2, 1 / 3, 1e-15, "Ex 8.4 P(up)")
CHECK_CLOSE(qm.expectation(sz, psi4).real, -1 / 6, 1e-15, "Ex 8.4 <S_z>")

# Ex 8.5: the other phase choice for |+y> flips the sign of the commutator
py_alt, my_alt = np.array([1, -1j]) / R2, np.array([1, 1j]) / R2
sy_alt = 0.5 * (np.outer(py_alt, py_alt.conj()) - np.outer(my_alt, my_alt.conj()))
print(f"Ex 8.5: with |+y> = (1, -i)/sqrt2, [S_x, S_y] = -i S_z: {maxabs(qm.commutator(sx, sy_alt) + 1j * sz) < 1e-15}")
CHECK(maxabs(qm.commutator(sx, sy_alt) + 1j * sz) < 1e-15, "Ex 8.5 left-handed choice")

# Ex 8.6: the -1 eigenvector of n.sigma is spin_state(pi - theta, phi + pi)
th6, ph6 = 1.1, 0.7
v_minus = qm.spin_state(math.pi - th6, ph6 + math.pi)
hand6 = np.array([math.sin(th6 / 2), -np.exp(1j * ph6) * math.cos(th6 / 2)])
print(f"Ex 8.6: n.sigma v = -v for v = (sin(th/2), -e^(i ph) cos(th/2)): {maxabs(n_sigma(unit(th6, ph6)) @ hand6 + hand6) < 1e-15}")
CHECK(maxabs(n_sigma(unit(th6, ph6)) @ hand6 + hand6) < 1e-15, "Ex 8.6 eigenvector")
CHECK(maxabs(v_minus - hand6) < 1e-15, "Ex 8.6 = spin_state(pi - theta, phi + pi)")

# Ex 8.7: sigma_x sigma_y sigma_z = i
print(f"Ex 8.7: sigma_x sigma_y sigma_z = i * 1: {np.array_equal(SX @ SY @ SZ, 1j * I2)}")
CHECK(np.array_equal(SX @ SY @ SZ, 1j * I2), "Ex 8.7")

# Ex 8.9: M = [[2, 1 - i], [1 + i, 0]]
m9 = np.array([[2, 1 - 1j], [1 + 1j, 0]])
c9 = [np.trace(b @ m9).real / 2 for b in basis]
w9 = np.linalg.eigvalsh(m9)
print(f"Ex 8.9: a0 = {c9[0]:.0f}, a = ({c9[1]:.0f}, {c9[2]:.0f}, {c9[3]:.0f}); eigenvalues {w9[0]:.6f}, {w9[1]:.6f}")
CHECK(maxabs(np.array(c9) - [1, 1, 1, 1]) < 1e-15, "Ex 8.9 coefficients")
CHECK(maxabs(w9 - [1 - math.sqrt(3), 1 + math.sqrt(3)]) < 1e-14, "Ex 8.9 eigenvalues 1 -+ sqrt3")

# Ex 8.10: composition about a common axis
r12 = qm.spin_rotation(0.7, [1, 2, 3]) @ qm.spin_rotation(1.9, [1, 2, 3])
print(f"Ex 8.10: R(0.7)R(1.9) = R(2.6) about (1,2,3): {maxabs(r12 - qm.spin_rotation(2.6, [1, 2, 3])) < 1e-15}")
CHECK(maxabs(r12 - qm.spin_rotation(2.6, [1, 2, 3])) < 1e-15, "Ex 8.10")

# Ex 8.11: R(pi, x)|up> = -i|down>
r11 = qm.spin_rotation(math.pi, [1, 0, 0]) @ UP
print(f"Ex 8.11: R(pi, x)|up> = ({r11[0].real:.0f}, {r11[1].imag:+.0f}i)")
CHECK(maxabs(r11 - np.array([0, -1j])) < 1e-15, "Ex 8.11")

# Ex 8.12: Bloch vector (0, -1, 0)
print(f"Ex 8.12: Bloch vector of (1, -i)/sqrt2: {vec(qm.bloch_vector(minus_y))}")
CHECK(maxabs(qm.bloch_vector(minus_y) - [0, -1, 0]) < 1e-15, "Ex 8.12")

# Ex 8.14: overlap probability 0.9 -> angle between Bloch vectors
ang15 = 2 * math.degrees(math.acos(math.sqrt(0.9)))
p15 = abs(np.vdot(UP, qm.spin_state(math.radians(ang15), 0.0))) ** 2
print(f"Ex 8.14: |<n|m>|^2 = 0.9 needs an angle of {ang15:.4f} deg")
CHECK_CLOSE(p15, 0.9, 1e-14, "Ex 8.14 overlap")
CHECK_CLOSE(ang15, 36.8699, 1e-5, "Ex 8.14 angle")

# Ex 8.14 / 8.16: analyzer at 120 deg
p120 = abs(np.vdot(qm.spin_state(math.radians(120), 0.0), UP)) ** 2
print(f"Ex 8.15: analyzer at 120 deg: P(+) = {p120:.6f}")
CHECK_CLOSE(p120, 0.25, 1e-14, "Ex 8.15")

# Ex 8.16: 1000 particles at 90 deg
print(f"Ex 8.16: N = 1000, p = 1/2: mean 500, std {math.sqrt(1000 * 0.25):.1f}; 519 is {(519 - 500) / math.sqrt(250):.1f} std high")
CHECK_CLOSE((519 - 500) / math.sqrt(250), 1.2, 1e-2, "Ex 8.16 1.2 sigma")
from scipy import stats
CHECK_CLOSE(2 * stats.norm.sf(1.2), 0.23, 0.005, "Ex 8.16 about 23% of runs deviate by 1.2 sigma or more")
CHECK_CLOSE(math.sqrt(250), 15.8, 1e-2, "Ex 8.16 std")

# Ex 8.17: 70% |+z>, 30% |+x>
rho18 = 0.7 * proj(UP) + 0.3 * proj(plus_x)
r18 = qm.bloch_vector(rho18)
print(f"Ex 8.17: r = {vec(r18, 2)}, |r| = {np.linalg.norm(r18):.6f}, P(+z) = {rho18[0, 0].real:.2f}")
CHECK(maxabs(r18 - [0.3, 0, 0.7]) < 1e-15, "Ex 8.17 r")
CHECK_CLOSE(np.linalg.norm(r18), math.sqrt(0.58), 1e-15, "Ex 8.17 |r|")
CHECK_CLOSE(rho18[0, 0].real, 0.85, 1e-15, "Ex 8.17 P(+z)")

# Ex 8.18: N filters
s9 = UP.copy()
for k in range(1, 10):
    s9 = qm.spin_projector(k * math.pi / 9, 0.0) @ s9
print(f"Ex 8.18: N = 9: {np.vdot(s9, s9).real:.6f}; N = 1000: {math.cos(math.pi / 2000) ** 2000:.6f}")
CHECK_CLOSE(np.vdot(s9, s9).real, 0.759148, 1e-6, "Ex 8.18 N = 9")

# Ex 8.19: z, filter at Theta, -z: sin^2(Theta)/4
best = max((abs(np.vdot(DOWN, qm.spin_projector(t, 0.0) @ UP)) ** 2, t) for t in np.linspace(0, math.pi, 181))
print(f"Ex 8.19: best middle angle {math.degrees(best[1]):.0f} deg passes {best[0]:.4f}")
CHECK_CLOSE(best[0], 0.25, 1e-14, "Ex 8.19 max 1/4")
CHECK_CLOSE(math.degrees(best[1]), 90.0, 1e-9, "Ex 8.19 at 90 deg")

# Ex 8.21: proton polarization at 3 T, 300 K
x_p = sc.h * qm.larmor_frequency(gam_p, 3.0) / (2 * sc.k * 300.0)
print(f"Ex 8.21: proton, 3 T, 300 K: polarization tanh(hf/2kT) = {math.tanh(x_p):.4e}")
CHECK_CLOSE(math.tanh(x_p) * 1e5, 1.0217, 1e-3, "Ex 8.21")
CHECK_CLOSE(1.0 / 18.015 * sc.N_A * 2 / 1e22, 6.7, 0.01, "Ex 8.21 water: 6.7e22 protons per cm^3")

# Ex 8.23: field along (1, 0, 1)/sqrt2, start at +z
h24 = om * (sz + sx)
ts24 = np.linspace(0, 1 / math.sqrt(2), 201)
pmax24 = max(abs(qm.evolve(h24, UP, t)[1]) ** 2 for t in ts24)
print(f"Ex 8.23: field at 45 deg: max P(down) = {pmax24:.6f}, sin^2(45 deg) = {math.sin(math.pi / 4) ** 2:.6f}")
CHECK_CLOSE(pmax24, 0.5, 1e-12, "Ex 8.23 P_max = 1/2")

# Ex 8.24: R(pi, x) R(pi, y) = R(pi, z)
rr = qm.spin_rotation(math.pi, [1, 0, 0]) @ qm.spin_rotation(math.pi, [0, 1, 0])
print(f"Ex 8.24: R(pi,x)R(pi,y) = R(pi,z): {maxabs(rr - qm.spin_rotation(math.pi, [0, 0, 1])) < 1e-15}")
CHECK(maxabs(rr - qm.spin_rotation(math.pi, [0, 0, 1])) < 1e-15, "Ex 8.24")
CHECK(maxabs(rr + 1j * SZ) < 1e-15, "Ex 8.24 = -i sigma_z")
rr2 = qm.spin_rotation(math.pi, [0, 1, 0]) @ qm.spin_rotation(math.pi, [1, 0, 0])
CHECK(maxabs(rr2 - 1j * SZ) < 1e-15 and maxabs(rr2 - qm.spin_rotation(-math.pi, [0, 0, 1])) < 1e-15,
      "Ex 8.24 other order = +i sigma_z = R(-pi, z)")

# Ex 8.25: R(angle + 2 pi) = -R(angle)
r26a, r26b = qm.spin_rotation(0.9, [2, -1, 1]), qm.spin_rotation(0.9 + 2 * math.pi, [2, -1, 1])
print(f"Ex 8.25: R(0.9 + 2 pi) = -R(0.9) about (2,-1,1): {maxabs(r26a + r26b) < 1e-15}")
CHECK(maxabs(r26a + r26b) < 1e-15, "Ex 8.25")

# Ex 8.26: neutron in 10 mT
t_n = 1 / qm.larmor_frequency(gam_n, 0.01)
print(f"Ex 8.26: neutron in 10 mT: 2 pi takes {t_n * 1e6:.4f} us, 4 pi {2 * t_n * 1e6:.4f} us")
CHECK_CLOSE(t_n * 1e6, 1 / (sc.physical_constants["neutron gyromag. ratio in MHz/T"][0] * 0.01), 1e-6, "Ex 8.26")
CHECK_CLOSE(t_n * 1e6, 3.4288, 1e-4, "Ex 8.26 3.4288 us")
CHECK_CLOSE(qm.larmor_frequency(gam_n, 0.01) / 1e3, 291.647, 1e-6, "Ex 8.26 291.647 kHz")

# Ex 8.27: Earth's field, 50 uT
fe50, fp50 = qm.larmor_frequency(gam_e, 50e-6), qm.larmor_frequency(gam_p, 50e-6)
print(f"Ex 8.27: B = 50 uT: electron {fe50 / 1e6:.4f} MHz, proton {fp50:.1f} Hz")
CHECK_CLOSE(fp50, 42.577478 * 50, 1e-6, "Ex 8.27 proton")
CHECK_CLOSE(fe50 / 1e6, 28024.95 * 50e-6, 1e-6, "Ex 8.27 electron")

sys.exit(book_finish(8))
