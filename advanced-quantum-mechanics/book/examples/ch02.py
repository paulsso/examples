"""ch02.py - the worked examples of Chapter 2, Symmetries, Conservation Laws
and Time Reversal.

Every number the chapter quotes is printed here and checked against an
independent value: a hand computation, a closed form (ladder-operator matrix
elements, Clebsch-Gordan-free angular integrals, the singlet-triplet
energies), a second method (FFT shift against the shifted Gaussian, Rodrigues'
rotation matrix, degenerate perturbation theory) or a counting formula.

Units: hbar = 1 throughout. Angular momenta are in units of hbar, angles in
radians, model Hamiltonians in arbitrary energy units; the grid examples use
hbar = m = omega = 1; the hydrogen matrix element is in atomic units (a0).
Roundoff-level numbers are printed as bounds ("< 1e-12") so the output does
not depend on the linear-algebra library.
"""

import math, sys
import numpy as np
from scipy import linalg, special
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import aqm

SX, SY, SZ = aqm.PAULI
I2 = np.eye(2, dtype=complex)
R2 = math.sqrt(2.0)


def maxabs(a):
    return float(np.max(np.abs(a)))


def bound(x, b):
    """'< b' when |x| < b, else the value: keeps roundoff out of quoted output."""
    return f"< {b:.0e}" if abs(x) < b else f"{x:.2e}"


def overlap2(a, b):
    """Transition probability |<a|b>|^2 for normalized vectors."""
    return abs(np.vdot(a, b)) ** 2


def normalized(v):
    return v / np.linalg.norm(v)


def random_state(rng, d):
    return normalized(rng.normal(size=d) + 1j * rng.normal(size=d))


def random_unitary(rng, d):
    q, r = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))
    return q * (np.diag(r) / np.abs(np.diag(r)))


def rodrigues(axis, angle):
    n = np.asarray(axis, float) / np.linalg.norm(axis)
    k = np.array([[0, -n[2], n[1]], [n[2], 0, -n[0]], [-n[1], n[0], 0]])
    return np.eye(3) + math.sin(angle) * k + (1 - math.cos(angle)) * k @ k


def spin_ops(j):
    return aqm.angular_momentum_matrices(j)


def total_spin_dimer():
    return [aqm.kron(s, I2) / 2 + aqm.kron(I2, s) / 2 for s in aqm.PAULI]


def fmt_list(v, digits=6):
    return "[" + ", ".join(f"{(x if abs(x) >= 0.5 * 10 ** -digits else 0.0):.{digits}f}" for x in v) + "]"


# ============================================================================
#  2.1 Symmetry operators and Wigner's theorem
# ============================================================================

example("2.1", "What a symmetry must preserve")
rng = np.random.default_rng(1)
phi, psi = random_state(rng, 3), random_state(rng, 3)
U = random_unitary(rng, 3)
p0 = overlap2(phi, psi)
p_u = overlap2(U @ phi, U @ psi)
p_k = overlap2(phi.conj(), psi.conj())
p_uk = overlap2(U @ phi.conj(), U @ psi.conj())
p_phase = overlap2(np.exp(0.9j) * phi, np.exp(-2.1j) * psi)
S = np.diag([1.0, 2.0, 1.0])            # linear, invertible, not unitary
p_s = overlap2(normalized(S @ phi), normalized(S @ psi))
print(f"|<phi|psi>|^2                      = {p0:.8f}")
print(f"after a random unitary U           = {p_u:.8f}")
print(f"after complex conjugation K        = {p_k:.8f}")
print(f"after U K                          = {p_uk:.8f}")
print(f"after separate phases on each ket  = {p_phase:.8f}")
print(f"after S = diag(1, 2, 1), renormed  = {p_s:.8f}")
for v, name in [(p_u, "U"), (p_k, "K"), (p_uk, "UK"), (p_phase, "phases")]:
    CHECK_CLOSE(v, p0, 1e-14, f"{name} preserves the transition probability")
CHECK(abs(p_s - p0) > 1e-3, "a non-unitary S changes the transition probability")

example("2.2", "Complex conjugation is antiunitary, and its square is linear")
c = np.exp(0.7j)
ip = np.vdot(phi, psi)
ip_k = np.vdot(phi.conj(), psi.conj())
print(f"<phi|psi>       = {ip.real:+.8f} {ip.imag:+.8f} i")
print(f"<K phi|K psi>   = {ip_k.real:+.8f} {ip_k.imag:+.8f} i   (the complex conjugate)")
anti = maxabs((c * psi).conj() - np.conj(c) * psi.conj())
lin = maxabs((c * psi).conj() - c * psi.conj())
print(f"K(c psi) - c* K psi: {bound(anti, 1e-15)};  K(c psi) - c K psi: {lin:.6f}  (c = e^0.7i)")
theta = lambda v: U @ np.conj(v)                    # Theta = U K
sq_lin = maxabs(theta(theta(c * psi)) - c * theta(theta(psi)))
sq_mat = maxabs(theta(theta(psi)) - (U @ U.conj()) @ psi)
print(f"(UK)^2 (c psi) - c (UK)^2 psi: {bound(sq_lin, 1e-14)};  (UK)^2 = the matrix U U*: {bound(sq_mat, 1e-14)}")
CHECK_CLOSE(ip_k.real, ip.real, 1e-15, "Re <K phi|K psi> = Re <phi|psi>")
CHECK_CLOSE(ip_k.imag, -ip.imag, 1e-15, "Im <K phi|K psi> = -Im <phi|psi>")
CHECK(anti < 1e-15, "K is antilinear")
CHECK_CLOSE(lin, abs(c - np.conj(c)) * maxabs(psi), 1e-14, "K is not linear: |c - c*| max|psi|")
CHECK(sq_lin < 1e-14 and sq_mat < 1e-14, "the square of an antiunitary map is linear (unitary U U*)")

example("2.3", "Translating a wave packet")
n, length = 512, 40.0
xg = -length / 2 + length * np.arange(n) / n
kg = 2 * np.pi * np.fft.fftfreq(n, d=length / n)
dx = length / n
x0, k0, a = -3.0, 1.0, 5.0
packet = lambda x: np.pi ** -0.25 * np.exp(-(x - x0) ** 2 / 2 + 1j * k0 * x)
psi0 = packet(xg)
psi_a = np.fft.ifft(np.exp(-1j * kg * a) * np.fft.fft(psi0))   # T(a) = exp(-i a p)
mean_x = lambda f: float(np.sum(xg * np.abs(f) ** 2) * dx)
mean_p = lambda f: float(np.sum(kg * np.abs(np.fft.fft(f)) ** 2) / np.sum(np.abs(np.fft.fft(f)) ** 2))
err_shift = maxabs(psi_a - packet(xg - a))
print(f"<x>: {mean_x(psi0):+.6f} -> {mean_x(psi_a):+.6f}   <p>: {mean_p(psi0):.6f} -> {mean_p(psi_a):.6f}")
print(f"max |T(a) psi(x) - psi(x - a)| = {bound(err_shift, 1e-12)}   (a = 5, 512 points)")
CHECK_CLOSE(mean_x(psi0), x0, 1e-9, "<x> = x0 before")
CHECK_CLOSE(mean_x(psi_a), x0 + a, 1e-9, "<x> = x0 + a after")
CHECK_CLOSE(mean_p(psi_a), k0, 1e-9, "<p> = k0, unchanged")
CHECK(err_shift < 1e-12, "exp(-i a p) psi(x) = psi(x - a)")

example("2.4", "The group commutator of two rotations")
for j in (0.5, 1, 1.5, 2):
    jx, jy, jz = spin_ops(j)
    alg = max(maxabs(aqm.commutator(jx, jy) - 1j * jz), maxabs(aqm.commutator(jy, jz) - 1j * jx),
              maxabs(aqm.commutator(jz, jx) - 1j * jy))
    cas = maxabs(jx @ jx + jy @ jy + jz @ jz - j * (j + 1) * np.eye(int(2 * j + 1)))
    CHECK(alg < 1e-14 and cas < 1e-13, "[J_i, J_j] = i eps J_k and J^2 = j(j+1) for j = %g", j)
print("angular_momentum_matrices(j), j = 1/2 ... 2: [J_x, J_y] = i J_z (cyclic) and J^2 = j(j+1): "
      "max error < 1e-13")
devs = {}
for eps in (0.02, 0.01):
    rx = lambda t: aqm.rotation_operator(1, (1, 0, 0), t)
    ry = lambda t: aqm.rotation_operator(1, (0, 1, 0), t)
    grp = rx(eps) @ ry(eps) @ rx(-eps) @ ry(-eps)
    d_q = maxabs(grp - aqm.rotation_operator(1, (0, 0, 1), eps ** 2))
    cl = rodrigues((1, 0, 0), eps) @ rodrigues((0, 1, 0), eps) @ rodrigues((1, 0, 0), -eps) @ rodrigues((0, 1, 0), -eps)
    d_c = maxabs(cl - rodrigues((0, 0, 1), eps ** 2))
    devs[eps] = (d_q, d_c)
    print(f"eps = {eps:.2f}: |Rx Ry Rx^-1 Ry^-1 - Rz(eps^2)|: j = 1 matrices {d_q:.3e}, "
          f"3-d rotation matrices {d_c:.3e}")
ratio = devs[0.02][0] / devs[0.01][0]
print(f"halving eps divides the deviation by {ratio:.2f} (order eps^3)")
CHECK(abs(ratio - 8) < 0.2, "group-commutator deviation is O(eps^3)")
CHECK_CLOSE(devs[0.01][0], devs[0.01][1], 0.05, "spin-1 and 3-d deviations have the same size")
d_wrong = maxabs(rx(0.01) @ ry(0.01) @ rx(-0.01) @ ry(-0.01) - aqm.rotation_operator(1, (0, 0, 1), -1e-4))
CHECK(d_wrong > 1e-4, "the sign matters: Rz(-eps^2) is wrong by 2 eps^2")

example("2.5", "A rotation by 2 pi")
axis = (1, 2, 3)
rows = []
for j in (0.5, 1, 1.5, 2):
    d2 = aqm.rotation_operator(j, axis, 2 * np.pi)
    d4 = aqm.rotation_operator(j, axis, 4 * np.pi)
    s2 = float(np.real(d2[0, 0]))
    dev = max(maxabs(d2 - s2 * np.eye(d2.shape[0])), maxabs(d4 - np.eye(d4.shape[0])))
    rows.append((j, s2, float(np.real(d4[0, 0])), dev))
    CHECK_CLOSE(s2, (-1) ** int(2 * j), 1e-12, f"D(2 pi) = (-1)^(2j) for j = {j}")
    CHECK(dev < 1e-12, "D(2 pi) is a multiple of I and D(4 pi) = I for j = %g", j)
print("axis (1, 2, 3):   j     D(2 pi)    D(4 pi)")
for j, s2, s4, dev in rows:
    print(f"                 {j:3g}    {s2:+.6f}  {s4:+.6f}  x identity")
print("max deviation from a multiple of the identity < 1e-12")

# ============================================================================
#  2.2 Conservation laws and parity
# ============================================================================

example("2.6", "Conserved and non-conserved spin in a dimer")
coupling, b = 1.0, 0.3
stot = total_spin_dimer()
h_dimer = aqm.heisenberg_dimer(coupling) + b * stot[2]
up, dn = np.array([1, 0], complex), np.array([0, 1], complex)
right = np.array([1, 1], complex) / R2
s1z = aqm.kron(SZ, I2) / 2
psi_ud = np.kron(up, dn)
psi_rr = np.kron(right, right)
print(f"H = J S1.S2 + b S_z(total), J = {coupling}, b = {b}")
print("   t     <S1z>(|ud>)  cos(Jt)/2    <Sz tot>(|ud>)  <Sx tot>(|rr>)  cos(bt)")
for t in (0.0, 1.0, 2.0, 3.0):
    a_t = aqm.evolve(h_dimer, psi_ud, t)
    r_t = aqm.evolve(h_dimer, psi_rr, t)
    v1 = aqm.expectation(s1z, a_t).real
    vz = aqm.expectation(stot[2], a_t).real
    vx = aqm.expectation(stot[0], r_t).real
    print(f"  {t:3.1f}    {v1:+.6f}    {math.cos(coupling * t) / 2:+.6f}    {vz + 0.0:+.6f}       "
          f"{vx:+.6f}       {math.cos(b * t):+.6f}")
    CHECK_CLOSE(v1, math.cos(coupling * t) / 2, 1e-12, "<S1z> = cos(Jt)/2 from |ud>")
    CHECK(abs(vz) < 1e-12, "S_z(total) is conserved")
    CHECK_CLOSE(vx, math.cos(b * t), 1e-12, "S_x(total) precesses at b")
comm_z = maxabs(aqm.commutator(h_dimer, stot[2]))
comm_x = maxabs(aqm.commutator(h_dimer, stot[0]))
print(f"max |[H, S_z tot]| {bound(comm_z, 1e-15)},  max |[H, S_x tot]| = {comm_x:.6f} (= b/2)")
CHECK(comm_z < 1e-15, "[H, S_z] = 0")
CHECK_CLOSE(comm_x, b / 2, 1e-14, "[H, S_x] = i b S_y, largest element b/2")

example("2.7", "The Heisenberg dimer: good quantum numbers and a forced degeneracy")
hd = aqm.heisenberg_dimer(1.0)
ed = np.linalg.eigvalsh(hd)
c_max = max(maxabs(aqm.commutator(hd, s)) for s in stot)
print(f"J S1.S2 (J = 1): eigenvalues {fmt_list(ed)}; max |[H, S_tot]| {bound(c_max, 1e-15)}")
CHECK(np.allclose(ed, [-0.75, 0.25, 0.25, 0.25], atol=1e-14), "eigenvalues -3/4 and 1/4 (x3)")
CHECK(c_max < 1e-15, "[H, S_tot] = 0")
s2 = sum(s @ s for s in stot)
ew, ev = np.linalg.eigh(h_dimer)
print(f"with b = {b}:   E          <S^2>      <S_z>")
for k in range(4):
    v = ev[:, k]
    e2, ez = aqm.expectation(s2, v).real, aqm.expectation(stot[2], v).real
    var = aqm.expectation(s2 @ s2, v).real - e2 ** 2 + aqm.expectation(stot[2] @ stot[2], v).real - ez ** 2
    print(f"            {ew[k]:+.6f}  {e2 + 0.0:.6f}  {ez + 0.0:+.6f}")
    big_s = 0 if e2 < 1 else 1
    CHECK_CLOSE(ew[k], (big_s * (big_s + 1) - 1.5) / 2 + b * ez, 1e-13, "E = [S(S+1) - 3/2]/2 + b M")
    CHECK(abs(var) < 1e-12, "eigenvectors have sharp S^2 and S_z")
CHECK(np.allclose(ew, [-0.75, 0.25 - b, 0.25, 0.25 + b], atol=1e-14), "triplet split by b M")

example("2.8", "Parity on a symmetric grid")
x, h = aqm.grid(1200, 24.0)
pi_mat = np.eye(x.size)[::-1]
hx = aqm.fd_hamiltonian(x ** 2 / 2, h)
dmat = (np.eye(x.size, k=1) - np.eye(x.size, k=-1)) / (2 * h)
pmat = -1j * dmat
xm = np.diag(x)
checks = {
    "Pi^2 = 1": maxabs(pi_mat @ pi_mat - np.eye(x.size)),
    "Pi X Pi = -X": maxabs(pi_mat @ xm @ pi_mat + xm),
    "Pi P Pi = -P": maxabs(pi_mat @ pmat @ pi_mat + pmat),
    "[H, Pi] = 0": maxabs(aqm.commutator(hx, pi_mat)),
}
print("grid: 1200 points, box of length 24, V = x^2/2")
print("  " + ";  ".join(f"{k}: {bound(v, 1e-12)}" for k, v in checks.items()))
for k_, v in checks.items():
    CHECK(v < 1e-12, k_)
ex, psi_ho = aqm.eigenstates(hx, k=6, h=h)
par = [float(psi_ho[:, k] @ pi_mat @ psi_ho[:, k] * h) for k in range(6)]
print("  parities <n|Pi|n>, n = 0..5: " + ", ".join(f"{p:+.6f}" for p in par))
for k in range(6):
    CHECK_CLOSE(par[k], (-1) ** k, 1e-10, f"state {k} has parity (-1)^n")

example("2.9", "Parity selection rules for the oscillator")
_, psi3 = aqm.eigenstates(hx, k=3, h=h)
psi3 = psi3 * np.sign(psi3[np.argmax(np.abs(psi3), axis=0), range(3)])
x01 = abs(np.sum(psi3[:, 0] * x * psi3[:, 1]) * h)
x02 = abs(np.sum(psi3[:, 0] * x * psi3[:, 2]) * h)
xx02 = abs(np.sum(psi3[:, 0] * x ** 2 * psi3[:, 2]) * h)
print(f"|<0|x|1>| = {x01:.6f}, |<0|x|2>| {bound(x02, 1e-10)}, |<0|x^2|2>| = {xx02:.6f}   "
      f"(exact 1/sqrt2 = {1 / R2:.6f}, 0, sqrt2/2)")
CHECK_CLOSE(x01, 1 / R2, 1e-4, "<0|x|1> = 1/sqrt 2")
CHECK(x02 < 1e-10, "<0|x|2> = 0 by parity")
CHECK_CLOSE(xx02, R2 / 2, 1e-4, "<0|x^2|2> = sqrt2/2")
xmat = psi_ho.T @ (x[:, None] * psi_ho) * h
print("|<m|x|n>|, m, n = 0..5:")
for m in range(6):
    print("  " + "  ".join(f"{abs(xmat[m, k]):.4f}" for k in range(6)))
same_par = max(abs(xmat[m, k]) for m in range(6) for k in range(6) if (m + k) % 2 == 0)
far = max(abs(xmat[m, k]) for m in range(6) for k in range(6) if (m + k) % 2 == 1 and abs(m - k) > 1)
print(f"largest same-parity element {bound(same_par, 1e-10)};  largest |m - n| >= 3 element {far:.1e}")
CHECK(same_par < 1e-10, "x connects only opposite parities")
CHECK(far < 1e-4, "x connects only n +- 1 (ladder algebra), up to grid error")
for m in range(5):
    CHECK_CLOSE(abs(xmat[m, m + 1]), math.sqrt((m + 1) / 2), 2e-4, f"<{m}|x|{m + 1}> = sqrt((n+1)/2)")

example("2.10", "Laporte's rule in hydrogen")
nodes, weights = np.polynomial.legendre.leggauss(40)
th = np.arccos(nodes)
ylm = {l: np.real(special.sph_harm_y(l, 0, th, 0.0)) for l in range(4)}
ang = np.array([[2 * np.pi * np.sum(weights * ylm[lp] * nodes * ylm[l]) for l in range(4)] for lp in range(4)])
print("<l'0|cos theta|l0>, l', l = 0..3:")
for lp in range(4):
    print("  " + "  ".join(f"{(ang[lp, l] if abs(ang[lp, l]) > 1e-14 else 0.0):.6f}" for l in range(4)))
for lp in range(4):
    for l in range(4):
        want = 0.0
        if lp == l + 1:
            want = (l + 1) / math.sqrt((2 * l + 1) * (2 * l + 3))
        elif l == lp + 1:
            want = l / math.sqrt((2 * l - 1) * (2 * l + 1))
        CHECK_CLOSE(ang[lp, l], want, 1e-13, f"angular integral l'={lp}, l={l}")
par_y = max(maxabs(np.real(special.sph_harm_y(l, m, np.pi - 0.7, 0.4 + np.pi)) - (-1) ** l * np.real(special.sph_harm_y(l, m, 0.7, 0.4)))
            + maxabs(np.imag(special.sph_harm_y(l, m, np.pi - 0.7, 0.4 + np.pi)) - (-1) ** l * np.imag(special.sph_harm_y(l, m, 0.7, 0.4)))
            for l in range(4) for m in range(-l, l + 1))
CHECK(par_y < 1e-13, "Y_lm(-r) = (-1)^l Y_lm(r)")
z_1s2p = ang[1, 0] * aqm.radial_dipole_integral(1, 0, 2, 1)
z_1s2s = ang[0, 0] * aqm.radial_dipole_integral(1, 0, 2, 0)
print(f"<1s|z|2p0> = {z_1s2p:.6f} a0 (closed form 128 sqrt2/243 = {128 * R2 / 243:.6f});  "
      f"<1s|z|2s> = {abs(z_1s2s):.6f}")
CHECK_CLOSE(z_1s2p, 128 * R2 / 243, 1e-10, "<1s|z|2p0> = 128 sqrt2/243")
CHECK(abs(z_1s2s) < 1e-14, "<1s|z|2s> = 0 by parity")

# ============================================================================
#  2.3 Time reversal
# ============================================================================

example("2.11", "Running the film backwards")
xs, hs = aqm.grid(800, 30.0)
h_anh = aqm.fd_hamiltonian(xs ** 2 / 2 + 0.1 * xs ** 4, hs)
pk = np.pi ** -0.25 * np.exp(-(xs + 1.0) ** 2 / 2 + 1.5j * xs)
pk = pk / math.sqrt(aqm.norm_on_grid(pk, hs))
dm = (np.eye(xs.size, k=1) - np.eye(xs.size, k=-1)) / (2 * hs)
ex_ = lambda f: float(np.sum(xs * np.abs(f) ** 2) * hs)
ep_ = lambda f: float(np.real(np.vdot(f, -1j * dm @ f)) * hs)
t_run = 3.0
f1 = aqm.evolve(h_anh, pk, t_run)
f2 = np.conj(f1)
f3 = aqm.evolve(h_anh, f2, t_run)
f4 = np.conj(f3)
back = math.sqrt(aqm.norm_on_grid(f4 - pk, hs))
no_k = aqm.evolve(h_anh, f1, t_run)
stay = abs(np.vdot(pk, no_k) * hs)
print("V = x^2/2 + 0.1 x^4, packet x0 = -1, k0 = 1.5, t = 3")
print(f"  start          <x> = {ex_(pk):+.6f}  <p> = {ep_(pk):+.6f}")
print(f"  after U(t)     <x> = {ex_(f1):+.6f}  <p> = {ep_(f1):+.6f}")
print(f"  then K         <x> = {ex_(f2):+.6f}  <p> = {ep_(f2):+.6f}")
print(f"  K U(t) K U(t): distance from the start {bound(back, 1e-10)}")
print(f"  U(t) U(t) instead: |<start|U(2t) start>| = {stay:.6f}")
CHECK(back < 1e-10, "K U K U = 1 for real H")
CHECK_CLOSE(ex_(f2), ex_(f1), 1e-14, "K keeps <x>")
CHECK_CLOSE(ep_(f2), -ep_(f1), 1e-12, "K reverses <p>")
CHECK(stay < 0.9, "running forward twice does not return")

example("2.12", "Complex conjugation reverses momentum, not position")
xi_g, hi_g = aqm.grid(400, 20.0)
dg = (np.eye(xi_g.size, k=1) - np.eye(xi_g.size, k=-1)) / (2 * hi_g)
pg = -1j * dg
xg_m = np.diag(xi_g).astype(complex)
print(f"grid P = -i D (central difference): max |P* + P| {bound(maxabs(pg.conj() + pg), 1e-15)}, "
      f"max |X* - X| {bound(maxabs(xg_m.conj() - xg_m), 1e-15)}")
CHECK(maxabs(pg.conj() + pg) < 1e-15, "P is imaginary: K P K = -P")
f = np.pi ** -0.25 * np.exp(-(xi_g - 0.5) ** 2 / 2 + 2j * xi_g)
f = f / math.sqrt(aqm.norm_on_grid(f, hi_g))
cxp = aqm.commutator(xg_m, pg)
c_mid = np.vdot(f, cxp @ f) * hi_g
c_rev = np.vdot(f.conj(), cxp @ f.conj()) * hi_g
p_f = np.vdot(f, pg @ f).real * hi_g
p_kf = np.vdot(f.conj(), pg @ f.conj()).real * hi_g
print(f"packet k0 = 2: <p> = {p_f:+.6f}, <K psi|p|K psi> = {p_kf:+.6f}")
print(f"<[X, P]> = {c_mid.imag:.6f} i in psi and {c_rev.imag:.6f} i in K psi;  "
      f"grid closed forms: <p> = sin(k0 h) e^(-h^2/4)/h = {math.sin(2 * hi_g) * math.exp(-hi_g ** 2 / 4) / hi_g:.6f}, "
      f"<[X, P]> = i cos(k0 h) e^(-h^2/4) = {math.cos(2 * hi_g) * math.exp(-hi_g ** 2 / 4):.6f} i")
CHECK(abs(c_mid.real) < 1e-12 and abs(c_rev.real) < 1e-12, "<[X, P]> is imaginary")
CHECK_CLOSE(p_kf, -p_f, 1e-12, "K reverses <p>")
CHECK_CLOSE(p_f, math.sin(2 * hi_g) / hi_g * math.exp(-hi_g ** 2 / 4), 1e-10, "<p> = sin(k0 h) e^(-h^2/4)/h")
CHECK_CLOSE(c_rev.imag, c_mid.imag, 1e-12, "<[X,P]> is the same i in both states")
CHECK_CLOSE(c_mid.imag, math.cos(2 * hi_g) * math.exp(-hi_g ** 2 / 4), 1e-10, "<[X,P]> = i cos(k0 h) e^(-h^2/4)")

# ============================================================================
#  2.3.2 Time reversal with spin
# ============================================================================

example("2.13", "Which components complex conjugation flips")
for j in (1, 1.5):
    jx, jy, jz = spin_ops(j)
    uj = aqm.time_reversal_unitary(j)
    kflip = [maxabs(np.conj(o) - s * o) for o, s in zip((jx, jy, jz), (1, -1, 1))]
    rflip = [maxabs(uj @ o @ aqm.dagger(uj) - s * o) for o, s in zip((jx, jy, jz), (-1, 1, -1))]
    full = [maxabs(aqm.time_reverse_operator(uj, o) + o) for o in (jx, jy, jz)]
    print(f"j = {j:g}: K J K = (J_x, -J_y, J_z) {bound(max(kflip), 1e-15)};  "
          f"R_y(pi) J R_y(pi)^-1 = (-J_x, J_y, -J_z) {bound(max(rflip), 1e-14)};  "
          f"Theta J Theta^-1 = -J {bound(max(full), 1e-14)}")
    CHECK(max(kflip) < 1e-15 and max(rflip) < 1e-14 and max(full) < 1e-14, "flips for j = %g", j)

example("2.14", "Theta for spin one-half")
half = aqm.time_reversal_unitary(0.5)
print(f"spin 1/2: U = -i sigma_y = {(np.real(half).round(12) + 0.0).tolist()}, "
      f"Theta^2 = U U* = {(np.real(np.diag(half @ half.conj())).round(12) + 0.0).tolist()}")
CHECK(maxabs(half - (-1j * SY)) < 1e-14, "U = -i sigma_y")
CHECK(maxabs(half @ half.conj() + I2) < 1e-14, "Theta^2 = -1")
th_, ph_ = 0.7, 1.1
n_up = np.array([math.cos(th_ / 2), np.exp(1j * ph_) * math.sin(th_ / 2)])
bl = lambda v: np.array([aqm.expectation(s, v).real for s in aqm.PAULI])
tv = aqm.apply_antiunitary(half, n_up)
print(f"spin along (theta, phi) = (0.7, 1.1): Bloch vector {fmt_list(bl(n_up))}; "
      f"after Theta {fmt_list(bl(tv))}")
CHECK(maxabs(bl(tv) + bl(n_up)) < 1e-15, "Theta reverses the Bloch vector")
n_dn = np.array([math.sin(th_ / 2), -np.exp(1j * ph_) * math.cos(th_ / 2)])   # spin along -n
CHECK_CLOSE(abs(np.vdot(n_dn, tv)), 1.0, 1e-15, "Theta |n> is |-n> up to a phase")

example("2.15", "Two rewinds are not enough")
print("  system                     Theta^2")
for name, spins in [("spin 1/2", (0.5,)), ("spin 1", (1,)), ("spin 3/2", (1.5,)), ("spin 2", (2,)),
                    ("2 spins 1/2", (0.5, 0.5)), ("3 spins 1/2", (0.5,) * 3), ("4 spins 1/2", (0.5,) * 4),
                    ("spin 1 x spin 1/2", (1, 0.5))]:
    u = aqm.time_reversal_unitary(*spins)
    t2 = u @ u.conj()
    sign = float(np.real(t2[0, 0]))
    want = (-1) ** int(round(2 * sum(spins)))
    print(f"  {name:22s}     {sign:+.0f} x identity")
    CHECK(maxabs(t2 - want * np.eye(u.shape[0])) < 1e-12, f"Theta^2 = (-1)^(2 j_total) for {name}")
    CHECK(maxabs(np.imag(u)) < 1e-12, f"U is real for {name}")

# ============================================================================
#  2.4 Kramers degeneracy and its limits
# ============================================================================

example("2.16", "Theta v is orthogonal to v")
rng3 = np.random.default_rng(3)
cases = [("spin 1/2", half), ("spin 3/2", aqm.time_reversal_unitary(1.5)),
         ("3 spins 1/2", aqm.time_reversal_unitary(0.5, 0.5, 0.5)),
         ("spin 1", aqm.time_reversal_unitary(1)), ("2 spins 1/2", aqm.time_reversal_unitary(0.5, 0.5))]
print("max and min of |<v|Theta v>| over 1000 random unit vectors (seed 3):")
for name, u in cases:
    vals = []
    for _ in range(1000):
        v = random_state(rng3, u.shape[0])
        vals.append(abs(np.vdot(v, aqm.apply_antiunitary(u, v))))
    mx, mn = max(vals), min(vals)
    t2 = float(np.real((u @ u.conj())[0, 0]))
    if t2 < 0:
        print(f"  {name:12s} Theta^2 = -1: max {bound(mx, 1e-15)}")
        CHECK(mx < 1e-15, f"{name}: Theta v orthogonal to v")
    else:
        print(f"  {name:12s} Theta^2 = +1: max {mx:.4f}, min {mn:.4f}")
        CHECK(mx > 0.5, f"{name}: Theta v not orthogonal to v in general")

example("2.17", "Kramers pairs in random Hamiltonians")
rng2 = np.random.default_rng(2)
systems = [
    ("spin 1/2 x 3 orbitals", aqm.kron(np.eye(3), half), -1),
    ("spin 3/2", aqm.time_reversal_unitary(1.5), -1),
    ("three spins 1/2", aqm.time_reversal_unitary(0.5, 0.5, 0.5), -1),
    ("spin 1 x 2 orbitals", aqm.kron(np.eye(2), aqm.time_reversal_unitary(1)), +1),
    ("two spins 1/2", aqm.time_reversal_unitary(0.5, 0.5), +1),
    ("spin 1", aqm.time_reversal_unitary(1), +1),
]
samples = 200
print(f"random Theta-invariant Hamiltonians, {samples} each (seed 2):")
for name, u, sign in systems:
    theta2 = u @ u.conj()
    split, gap, inv = 0.0, np.inf, 0.0
    for _ in range(samples):
        hr = aqm.random_time_reversal_invariant_hamiltonian(u, rng2)
        inv = max(inv, maxabs(aqm.time_reverse_operator(u, hr) - hr))
        e = np.linalg.eigvalsh(hr)
        split = max(split, maxabs(aqm.kramers_pair_splittings(e))) if e.size % 2 == 0 else split
        gap = min(gap, float(np.min(np.diff(e))))
    dim = u.shape[0]
    if sign < 0:
        print(f"  {name:22s} dim {dim}, Theta^2 = -1: largest pair splitting "
              f"{'< 1e-12' if split < 1e-12 else f'{split:.2e}'} -> {dim // 2} Kramers doublets")
        CHECK(np.allclose(theta2, -np.eye(dim), atol=1e-12) and split < 1e-12 and inv < 1e-13,
              f"{name}: every level doubly degenerate")
    else:
        print(f"  {name:22s} dim {dim}, Theta^2 = +1: smallest level spacing {gap:.3g} -> no degeneracy")
        CHECK(np.allclose(theta2, np.eye(dim), atol=1e-12) and gap > 1e-4 and inv < 1e-13,
              f"{name}: spectra nondegenerate")

example("2.18", "Only a magnetic field splits a Kramers pair")
rng7 = np.random.default_rng(7)
u6 = aqm.kron(np.eye(3), half)
h0 = aqm.random_time_reversal_invariant_hamiltonian(u6, rng7)
v_even = aqm.random_time_reversal_invariant_hamiltonian(u6, rng7)
zee = aqm.kron(np.eye(3), SZ / 2)
print(f"Theta S_z Theta^-1 = -S_z: {bound(maxabs(aqm.time_reverse_operator(u6, zee) + zee), 1e-15)};  "
      f"Theta V Theta^-1 = V for the T-even V: {bound(maxabs(aqm.time_reverse_operator(u6, v_even) - v_even), 1e-15)}")
e0, w0 = np.linalg.eigh(h0)
pred = []
for k in range(3):
    blk = w0[:, 2 * k:2 * k + 2]
    mu = np.linalg.eigvalsh(aqm.dagger(blk) @ zee @ blk)
    pred.append(mu[1] - mu[0])
print("doublet       splitting/b at b = 1e-3    first-order prediction")
for k in range(3):
    eb = np.linalg.eigvalsh(h0 + 1e-3 * zee)
    s_b = (eb[2 * k + 1] - eb[2 * k]) / 1e-3
    print(f"  {k + 1}             {s_b:.6f}                  {pred[k]:.6f}")
    CHECK_CLOSE(s_b, pred[k], 2e-3, f"doublet {k + 1}: splitting linear in b, slope from degenerate PT")
ev_even = np.linalg.eigvalsh(h0 + 0.5 * v_even)
sp_even = maxabs(aqm.kramers_pair_splittings(ev_even))
print(f"H0 + 0.5 V (T-even): largest pair splitting {bound(sp_even, 1e-12)}")
CHECK(sp_even < 1e-12, "a T-even perturbation of any size leaves the pairs intact")
CHECK(min(pred) > 1e-3, "every doublet has a nonzero g along z")

example("2.19", "A real basis for integer spin")
u1 = aqm.time_reversal_unitary(1)
m1, m0, mm1 = np.eye(3, dtype=complex)
print("U for spin 1 = exp(-i pi J_y):")
for row in np.real(u1):
    print("  " + "  ".join(f"{(x if abs(x) > 1e-12 else 0.0):+.6f}" for x in row))
CHECK(maxabs(u1 - np.array([[0, 0, 1], [0, -1, 0], [1, 0, 0]])) < 1e-12, "U maps |1> -> |-1>, |0> -> -|0>")
cart = np.array([(m1 + mm1) / R2, 1j * m0, 1j * (m1 - mm1) / R2]).T
inv_err = maxabs(np.column_stack([aqm.apply_antiunitary(u1, cart[:, k]) for k in range(3)]) - cart)
CHECK(inv_err < 1e-15, "three invariant vectors")
w6 = aqm.kron(np.eye(2), cart)
u12 = aqm.kron(np.eye(2), u1)
hr = aqm.random_time_reversal_invariant_hamiltonian(u12, np.random.default_rng(5))
hp = aqm.dagger(w6) @ hr @ w6
print(f"random T-invariant H, spin 1 x 2 orbitals (seed 5): max |Im H| = {maxabs(np.imag(hr)):.4f} "
      f"in the |m> basis, {bound(maxabs(np.imag(hp)), 1e-15)} in the invariant basis")
CHECK(maxabs(np.imag(hp)) < 1e-15, "T-invariant H is real in a Theta-invariant basis")
CHECK(maxabs(np.imag(hr)) > 0.1, "but not in the |m> basis")
CHECK(maxabs(np.linalg.eigvalsh(hr) - np.linalg.eigvalsh(np.real(hp))) < 1e-13, "same spectrum")

example("2.20", "A spin-1 ion in a crystal field")
jx, jy, jz = spin_ops(1)
d_, e_ = 1.0, 0.2
hz = d_ * jz @ jz + e_ * (jx @ jx - jy @ jy)
ez, wz = np.linalg.eigh(hz)
print(f"D Sz^2 + E(Sx^2 - Sy^2), D = 1, E = 0.2: eigenvalues {fmt_list(ez)}; "
      f"T-invariant: {bound(maxabs(aqm.time_reverse_operator(u1, hz) - hz), 1e-14)}")
CHECK(maxabs(aqm.time_reverse_operator(u1, hz) - hz) < 1e-14, "H is T-even")
CHECK(np.allclose(ez, [0, d_ - e_, d_ + e_], atol=1e-14), "levels 0, D - E, D + E")
sz_exp = [aqm.expectation(jz, wz[:, k]).real for k in range(3)]
print("  eigenvectors (m = 1, 0, -1) and <S_z>:")
for k in range(3):
    v = wz[:, k] * np.sign(np.real(wz[np.argmax(np.abs(wz[:, k])), k]))
    print(f"    E = {ez[k]:.6f}: {fmt_list(np.real(v))}  <S_z> = {round(sz_exp[k] + 0.0, 6) + 0.0:+.6f}")
CHECK(max(abs(s) for s in sz_exp) < 1e-14, "every level has <S_z> = 0 (quenched)")
CHECK_CLOSE(abs(wz[0, 1]), 1 / R2, 1e-12, "D - E level is (|1> - |-1>)/sqrt2")
ez0 = np.linalg.eigvalsh(d_ * jz @ jz)
print(f"  E = 0: eigenvalues {fmt_list(ez0)} (axial symmetry, not Kramers)")
CHECK(np.allclose(ez0, [0, 1, 1], atol=1e-14), "E = 0 gives 0, D, D")

example("2.21", "Level repulsion along a T-even path")
rngp = np.random.default_rng(7)
lam = np.linspace(0, np.pi, 121)
u_half3 = aqm.kron(np.eye(3), half)
u_one2 = aqm.kron(np.eye(2), u1)
res = {}
for name, u in [("spin 1/2 x 3 orbitals", u_half3), ("spin 1 x 2 orbitals", u_one2)]:
    h1 = aqm.random_time_reversal_invariant_hamiltonian(u, rngp)
    h2 = aqm.random_time_reversal_invariant_hamiltonian(u, rngp)
    lev = np.array([np.linalg.eigvalsh(np.cos(t) * h1 + np.sin(t) * h2) for t in lam])
    res[name] = lev
pair = maxabs(res["spin 1/2 x 3 orbitals"][:, 1::2] - res["spin 1/2 x 3 orbitals"][:, 0::2])
gap_h = float(np.min(res["spin 1/2 x 3 orbitals"][:, 2::2] - res["spin 1/2 x 3 orbitals"][:, 1:-1:2]))
gap_1 = float(np.min(np.diff(res["spin 1 x 2 orbitals"], axis=1)))
print(f"H(lambda) = H1 cos(lambda) + H2 sin(lambda), 121 points on [0, pi] (seed 7)")
print(f"  spin 1/2 x 3 orbitals: pair splitting {bound(pair, 1e-12)} all along; "
      f"closest approach of different doublets {gap_h:.4f}")
print(f"  spin 1 x 2 orbitals:   closest approach of any two levels {gap_1:.4f}")
CHECK(pair < 1e-12, "Kramers pairs move rigidly")
CHECK(gap_h > 1e-3 and gap_1 > 1e-3, "no crossings on the path")
# spacing statistics: random T-invariant spin-1 Hamiltonians against uncorrelated levels
rngs = np.random.default_rng(11)
small_t, small_d, n_sp = 0, 0, 0
for _ in range(2000):
    hr = aqm.random_time_reversal_invariant_hamiltonian(u1, rngs)
    e = np.linalg.eigvalsh(hr)
    s = np.diff(e) / np.mean(np.diff(e))
    small_t += int(np.sum(s < 0.1))
    ed_ = np.sort(rngs.normal(size=3))                        # three uncorrelated levels
    sd = np.diff(ed_) / np.mean(np.diff(ed_))
    small_d += int(np.sum(sd < 0.1))
    n_sp += 2
ft, fd = small_t / n_sp, small_d / n_sp
print(f"spin 1, 2000 random T-invariant H (seed 11): spacings below 0.1 x mean: {ft:.4f}; "
      f"three independent Gaussian numbers: {fd:.4f}")
CHECK(ft < fd / 4, "level repulsion: small spacings are much rarer than for uncorrelated levels")

example("2.22", "Eigenvalues of the matrix U are not properties of Theta")
lam_u, vec_u = np.linalg.eig(half)
order = np.argsort(lam_u.imag)
lam_u, vec_u = lam_u[order], vec_u[:, order]
ov = [abs(np.vdot(vec_u[:, k], aqm.apply_antiunitary(half, vec_u[:, k]))) for k in range(2)]
print(f"matrix -i sigma_y: eigenvalues {sorted(np.round(lam_u.imag, 12).tolist())} (times i); "
      f"|<e|Theta e>| for its eigenvectors: {bound(max(ov), 1e-15)}")
CHECK(np.allclose(lam_u.imag, [-1, 1], atol=1e-14) and np.allclose(lam_u.real, 0, atol=1e-14), "eigenvalues +-i")
CHECK(max(ov) < 1e-15, "eigenvectors of U are not eigenvectors of Theta")
vinv = cart[:, 0]
alpha = 0.4
vph = np.exp(1j * alpha) * vinv
ratio = np.vdot(vph, aqm.apply_antiunitary(u1, vph))
print(f"spin 1: Theta v = v; for e^(0.4 i) v the 'eigenvalue' is e^({np.angle(ratio):+.6f} i)")
CHECK_CLOSE(np.angle(ratio), -2 * alpha, 1e-14, "phase of the eigenvalue shifts by -2 alpha")
# a Hamiltonian that commutes with the matrix U but not with Theta
rngc = np.random.default_rng(4)
ga = rngc.normal(size=(3, 3)) + 1j * rngc.normal(size=(3, 3))
gb = rngc.normal(size=(3, 3)) + 1j * rngc.normal(size=(3, 3))
ga, gb = (ga + aqm.dagger(ga)) / 2, (gb + aqm.dagger(gb)) / 2
hc = aqm.kron(ga, I2) + aqm.kron(gb, SY)
ec = np.linalg.eigvalsh(hc)
print(f"H = A x 1 + B x sigma_y (seed 4): max |[H, U]| {bound(maxabs(aqm.commutator(hc, u6)), 1e-14)}, "
      f"max |U H* U^-1 - H| = {maxabs(aqm.time_reverse_operator(u6, hc) - hc):.4f}")
print(f"  smallest level spacing {np.min(np.diff(ec)):.4f}: no Kramers pairs")
CHECK(maxabs(aqm.commutator(hc, u6)) < 1e-14, "H commutes with the matrix U")
CHECK(np.min(np.diff(ec)) > 1e-3, "and is not degenerate")

example("2.23", "Dyson's threefold way: counting parameters")


def invariant_dimension(u):
    """Real dimension of {H Hermitian : U H* U^dag = H}, from the kernel of a real-linear map."""
    d = u.shape[0]
    basis = []
    for p in range(d):
        for q in range(d):
            e = np.zeros((d, d), complex)
            if p == q:
                e[p, p] = 1
            elif p < q:
                e[p, q] = e[q, p] = 1 / R2
            else:
                e[p, q], e[q, p] = 1j / R2, -1j / R2
            basis.append(e)
    cols = [np.concatenate([np.real(aqm.time_reverse_operator(u, e) - e).ravel(),
                            np.imag(aqm.time_reverse_operator(u, e) - e).ravel()]) for e in basis]
    sv = np.linalg.svd(np.array(cols).T, compute_uv=False)
    return d * d - int(np.sum(sv > 1e-10))


dim6 = 6
n_gue = dim6 * dim6
n_goe = invariant_dimension(u_one2)
n_gse = invariant_dimension(u_half3)
print("Hermitian 6 x 6 matrices, real parameters:")
print(f"  no time reversal           {n_gue}   (N^2 = 36)")
print(f"  Theta^2 = +1 (spin 1 x 2)  {n_goe}   (real symmetric, N(N+1)/2 = 21)")
print(f"  Theta^2 = -1 (spin 1/2 x 3) {n_gse}   (quaternion-real, n(2n-1) = 15, n = 3 doublets)")
CHECK(n_goe == dim6 * (dim6 + 1) // 2, "GOE count")
CHECK(n_gse == 3 * (2 * 3 - 1), "GSE count")
hq = aqm.random_time_reversal_invariant_hamiltonian(u_half3, np.random.default_rng(6))
worst = 0.0
for p in range(3):
    for q in range(3):
        blk = hq[2 * p:2 * p + 2, 2 * q:2 * q + 2]
        q0 = np.trace(blk) / 2
        qv = [np.trace(blk @ s) / 2 for s in aqm.PAULI]          # blk = q0 + sum qk sigma_k
        worst = max(worst, abs(q0.imag), *[abs(c.real) for c in qv])
print(f"each 2 x 2 block of a random spin-1/2 T-invariant H is a + i(b.sigma) with real a, b: "
      f"deviation {bound(worst, 1e-15)}")
CHECK(worst < 1e-15, "quaternion-real blocks")

# ============================================================================
#  Exercise answers
# ============================================================================
print("\n--- Exercise answers")

# Exercise 2.2: the product of two antiunitaries is the unitary U_a U_b*
ua, ub = random_unitary(rng, 3), random_unitary(rng, 3)
prod = lambda v: ua @ np.conj(ub @ np.conj(v))             # (U_a K)(U_b K) = U_a U_b*
lin_err = maxabs(prod(c * psi) - c * prod(psi))
print(f"  2.2  (U_a K)(U_b K) = U_a U_b*, linear: {bound(lin_err, 1e-14)}")
CHECK(lin_err < 1e-14 and maxabs(prod(psi) - ua @ ub.conj() @ psi) < 1e-14, "ex product of antiunitaries")

# Exercise 2.5: character of a rotation
chis = []
for j in (0.5, 1, 1.5, 2):
    for ang_ in (0.9, 2 * np.pi):
        tr = np.trace(aqm.rotation_operator(j, (1, 2, 3), ang_)).real
        closed = (2 * j + 1) * (-1) ** int(2 * j) if abs(ang_ - 2 * np.pi) < 1e-12 else \
            math.sin((2 * j + 1) * ang_ / 2) / math.sin(ang_ / 2)
        CHECK_CLOSE(tr, closed, 1e-12, f"character j={j}, angle={ang_}")
    chis.append(np.trace(aqm.rotation_operator(j, (1, 2, 3), 0.9)).real)
print("  2.5  chi(0.9) = " + ", ".join(f"{v:.6f}" for v in chis) + " for j = 1/2, 1, 3/2, 2")

# Exercise 2.15: Theta = K in momentum space, phi(p) -> phi*(-p)
fk = np.fft.fft(psi0)
fk_conj = np.fft.fft(np.conj(psi0))
mirror = np.conj(fk[(-np.arange(n)) % n])
print(f"  2.15 FFT of psi* against conj(phi(-p)): {bound(maxabs(fk_conj - mirror) / maxabs(fk), 1e-14)}")
CHECK(maxabs(fk_conj - mirror) / maxabs(fk) < 1e-14, "K phi(p) = phi*(-p)")

# Exercise 2.16: Theta^2 = exp(-2 pi i J_y) (THEORY Ex 2)
t2s = []
for j in (0.5, 1, 1.5, 2):
    u = aqm.time_reversal_unitary(j)
    _, jy, _ = spin_ops(j)
    t2s.append(float(np.real(np.diag(u @ u.conj())).mean()))
    CHECK(maxabs(np.imag(u)) < 1e-12 and maxabs(np.real(jy)) < 1e-15, "U real and J_y imaginary, j = %g", j)
    CHECK(maxabs(u @ u.conj() - aqm.rotation_operator(j, (0, 1, 0), 2 * np.pi)) < 1e-12, "U U* = R_y(2 pi)")
print("  2.16 Theta^2 = " + ", ".join(f"{v:+.6f}" for v in t2s) + " for j = 1/2, 1, 3/2, 2")

# Exercise 2.17: sigma is T-odd; an invariant spin-1/2 H is a multiple of I (THEORY Ex 3)
flips = [maxabs(aqm.time_reverse_operator(half, s) + s) for s in aqm.PAULI]
h2 = aqm.random_time_reversal_invariant_hamiltonian(half, np.random.default_rng(8))
print(f"  2.17 Theta sigma_k Theta^-1 + sigma_k: {bound(max(flips), 1e-15)}; invariant 2 x 2 H: "
      f"off-diagonal {bound(abs(h2[0, 1]), 1e-15)}, H11 - H22 {bound(abs(h2[0, 0] - h2[1, 1]), 1e-15)}")
CHECK(max(flips) < 1e-15, "sigma is T-odd")
CHECK(abs(h2[0, 1]) < 1e-15 and abs(h2[0, 0] - h2[1, 1]) < 1e-15, "invariant spin-1/2 H is c I")

# Exercise 2.19: expectation values in a Kramers pair: <Theta psi|A|Theta psi> = +-<psi|A|psi>
rng9 = np.random.default_rng(9)
hk = aqm.random_time_reversal_invariant_hamiltonian(u6, rng9)
a_even = aqm.random_time_reversal_invariant_hamiltonian(u6, rng9)
_, wk = np.linalg.eigh(hk)
v = wk[:, 0]
tv = aqm.apply_antiunitary(u6, v)
e_even = (aqm.expectation(a_even, v).real, aqm.expectation(a_even, tv).real)
e_odd = (aqm.expectation(zee, v).real, aqm.expectation(zee, tv).real)
print(f"  2.19 Kramers partners: T-even A {e_even[0]:+.6f}, {e_even[1]:+.6f};  S_z {e_odd[0]:+.6f}, {e_odd[1]:+.6f}")
CHECK_CLOSE(e_even[1], e_even[0], 1e-12, "T-even expectation equal in partners")
CHECK_CLOSE(e_odd[1], -e_odd[0], 1e-12, "T-odd expectation opposite in partners")
CHECK(abs(np.vdot(v, a_even @ tv)) < 1e-12, "T-even A has no element between Kramers partners")

# Exercise 2.21: spin-1 invariant basis (THEORY Ex 7), computed in Example 2.19 (inv_err)
print(f"  2.21 max |Theta v - v| over (|1>+|-1>)/sqrt2, i|0>, i(|1>-|-1>)/sqrt2: {bound(inv_err, 1e-15)}")
CHECK(maxabs(aqm.dagger(cart) @ cart - np.eye(3)) < 1e-15, "invariant vectors orthonormal")

# Exercise 2.23: crystal field plus b S_z: levels 0 and D +- sqrt(E^2 + b^2)
for bz in (0.05, 0.4):
    eb = np.linalg.eigvalsh(hz + bz * jz)
    want = sorted([0.0, d_ - math.sqrt(e_ ** 2 + bz ** 2), d_ + math.sqrt(e_ ** 2 + bz ** 2)])
    CHECK(np.allclose(eb, want, atol=1e-13), "crystal field + b S_z, b = %g", bz)
eb = np.linalg.eigvalsh(hz + 0.05 * jz)
print(f"  2.23 D = 1, E = 0.2, b = 0.05: levels {fmt_list(eb)} (shift of D + E: {eb[2] - 1.2:.6f})")
CHECK_CLOSE(eb[2] - 1.2, 0.05 ** 2 / (2 * 0.2), 2e-4, "quadratic shift b^2/(2E)")

# Exercise 2.25: number of parameters (threefold way) for general N
for nn in (1, 2, 3, 4):
    CHECK(invariant_dimension(aqm.kron(np.eye(nn), half)) == nn * (2 * nn - 1), "GSE count n = %d", nn)
    CHECK(invariant_dimension(np.eye(nn, dtype=complex)) == nn * (nn + 1) // 2, "GOE count N = %d", nn)
print("  2.25 parameter counts n(2n-1) for n = 1..4 doublets: " +
      ", ".join(str(invariant_dimension(aqm.kron(np.eye(nn), half))) for nn in (1, 2, 3, 4)))

sys.exit(book_finish(2))
