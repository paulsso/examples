"""ch11.py - the worked examples of Chapter 11 (Quantum Information: Qubits,
Gates and Algorithms), self-checking.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form, a hand computation or a second method.
Qubit 0 is the leftmost (most significant) tensor factor, as in aqm.py.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import aqm

from fractions import Fraction
from itertools import combinations

H, S, T = aqm.GATE_H, aqm.GATE_S, aqm.GATE_T
CNOT, CZ, SWAP = aqm.GATE_CNOT, aqm.GATE_CZ, aqm.GATE_SWAP
X, Y, Z = aqm.SIGMA_X, aqm.SIGMA_Y, aqm.SIGMA_Z
I2 = np.eye(2, dtype=complex)
KET0 = np.array([1, 0], dtype=complex)
KET1 = np.array([0, 1], dtype=complex)
PLUS = np.array([1, 1], dtype=complex) / math.sqrt(2)
MINUS = np.array([1, -1], dtype=complex) / math.sqrt(2)

# The four Bell states written out by hand (independent of any circuit).
PHI_P = np.array([1, 0, 0, 1], dtype=complex) / math.sqrt(2)
PSI_P = np.array([0, 1, 1, 0], dtype=complex) / math.sqrt(2)
PHI_M = np.array([1, 0, 0, -1], dtype=complex) / math.sqrt(2)
PSI_M = np.array([0, 1, -1, 0], dtype=complex) / math.sqrt(2)
BELL_HAND = {(0, 0): PHI_P, (0, 1): PSI_P, (1, 0): PHI_M, (1, 1): PSI_M}
BELL_NAME = {(0, 0): "Phi+", (0, 1): "Psi+", (1, 0): "Phi-", (1, 1): "Psi-"}


def spinor(theta, phi):
    """cos(theta/2)|0> + e^{i phi} sin(theta/2)|1>."""
    return np.array([math.cos(theta / 2), np.exp(1j * phi) * math.sin(theta / 2)])


def rot(n, angle):
    """R_n(angle) = cos(angle/2) I - i sin(angle/2) n.sigma (closed form)."""
    n = np.asarray(n, dtype=float)
    n = n / np.linalg.norm(n)
    return math.cos(angle / 2) * I2 - 1j * math.sin(angle / 2) * (n[0] * X + n[1] * Y + n[2] * Z)


def rotation_params(u):
    """Write a 2x2 unitary as e^{i alpha} R_n(theta), 0 <= theta <= pi when possible."""
    alpha = np.angle(np.linalg.det(u)) / 2
    v = np.exp(-1j * alpha) * u
    c = np.trace(v).real / 2
    if c < 0:                       # choose the branch with cos(theta/2) >= 0
        alpha += math.pi
        v = -v
        c = -c
    theta = 2 * math.acos(min(1.0, c))
    s = math.sin(theta / 2)
    n = np.array([(1j * np.trace(v @ p)).real / (2 * s) for p in (X, Y, Z)]) if s > 1e-14 else np.zeros(3)
    return (alpha + math.pi) % (2 * math.pi) - math.pi, theta, n


def sphere_rule(n_z=8, n_phi=16):
    """Gauss-Legendre in z = cos(theta) times a uniform phi grid: the exact
    Bloch-sphere average of low-degree polynomials in the amplitudes."""
    zq, wq = np.polynomial.legendre.leggauss(n_z)
    for z, w in zip(zq, wq):
        for k in range(n_phi):
            yield w / 2 / n_phi, math.acos(z), 2 * math.pi * k / n_phi


def bloch_of(psi):
    return aqm.bloch_vector(aqm.pure_density_matrix(psi))


def fmt_c(z):
    z = complex(z)
    re = 0.0 if abs(z.real) < 5e-7 else z.real
    im = 0.0 if abs(z.imag) < 5e-7 else z.imag
    return f"{re:+.4f}{im:+.4f}i"


def fmt_vec(v):
    return "(" + ", ".join(fmt_c(z) for z in v) + ")"


def teleport_rho(psi, pair):
    """Teleportation with a general two-qubit resource state `pair` (4x4),
    by density matrices: Bob's average corrected state (2x2)."""
    rho = np.kron(aqm.pure_density_matrix(psi), pair)
    u = aqm.kron(H, I2, I2) @ aqm.kron(CNOT, I2)
    rho = u @ rho @ u.conj().T
    out = np.zeros((2, 2), dtype=complex)
    r = rho.reshape(2, 2, 2, 2, 2, 2)
    for m0 in (0, 1):
        for m1 in (0, 1):
            bob = r[m0, m1, :, m0, m1, :]
            c = np.linalg.matrix_power(Z, m0) @ np.linalg.matrix_power(X, m1)
            out += c @ bob @ c.conj().T
    return out


def avg_teleport_fidelity(pair):
    return sum(w * np.vdot(spinor(th, ph), teleport_rho(spinor(th, ph), pair) @ spinor(th, ph)).real
               for w, th, ph in sphere_rule())


def trace_distance(a, b):
    return 0.5 * np.abs(np.linalg.eigvalsh(a - b)).sum()


def hadamard_all(psi, n):
    for q in range(n):
        psi = aqm.apply_gate(psi, H, [q], n)
    return psi


# ============================================================================
# 11.1 Qubits, registers and gates
# ============================================================================

example("11.1", "A qubit on the Bloch sphere")
th, ph = math.pi / 3, math.pi / 4
psi = spinor(th, ph)
r = bloch_of(psi)
r_closed = np.array([math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th)])
print(f"theta = pi/3, phi = pi/4: amplitudes {fmt_vec(psi)}")
print(f"  Bloch vector ({r[0]:.6f}, {r[1]:.6f}, {r[2]:.6f}), length {np.linalg.norm(r):.6f}")
plus = H @ KET0
rp = bloch_of(plus)
print(f"H|0> = {fmt_vec(plus)}, Bloch vector ({rp[0]:.6f}, {rp[1]:.6f}, {rp[2]:.6f})")
CHECK(np.allclose(r, r_closed, atol=1e-12), "Bloch vector = (sin th cos ph, sin th sin ph, cos th)")
CHECK_CLOSE(np.linalg.norm(r), 1.0, 1e-12, "pure state on the surface")
CHECK(np.allclose(rp, [1, 0, 0], atol=1e-12), "H|0> = |+> points along +x")
CHECK_CLOSE(r[0], math.sqrt(6) / 4, 1e-12, "x = sqrt(6)/4")

example("11.2", "Basis order: qubit 0 is the leftmost factor")
for bits in ("011", "101", "110"):
    q = [int(b) for b in bits]
    idx = 4 * q[0] + 2 * q[1] + q[2]
    v = aqm.kron(*[KET1 if b else KET0 for b in q])
    print(f"|{bits}> = basis vector {int(np.argmax(np.abs(v)))}  (4 q0 + 2 q1 + q2 = {idx})")
    CHECK(int(np.argmax(np.abs(v))) == idx, "index of |%s>", bits)
s011 = np.zeros(8, dtype=complex)
s011[3] = 1
a = aqm.apply_gate(s011, X, [0], 3)
b = aqm.apply_gate(s011, X, [2], 3)
print(f"X on qubit 0 of |011>: basis vector {int(np.argmax(np.abs(a)))}   X on qubit 2: basis vector {int(np.argmax(np.abs(b)))}")
CHECK(int(np.argmax(np.abs(a))) == 7 and int(np.argmax(np.abs(b))) == 2, "X0|011> = |111>, X2|011> = |010>")
CHECK(np.allclose(a, aqm.kron(X, I2, I2) @ s011), "apply_gate(X, [0]) = (X x I x I)")
CHECK(np.allclose(b, aqm.kron(I2, I2, X) @ s011), "apply_gate(X, [2]) = (I x I x X)")

example("11.3", "apply_gate against an explicit permutation")
rng = np.random.default_rng(1)
n5 = 5
psi5 = rng.normal(size=32) + 1j * rng.normal(size=32)
psi5 /= np.linalg.norm(psi5)
out = aqm.apply_gate(psi5, CNOT, [3, 1], n5)            # control qubit 3, target qubit 1
want = np.zeros(32, dtype=complex)
for i in range(32):
    bit = lambda q: (i >> (n5 - 1 - q)) & 1
    j = i ^ (1 << (n5 - 1 - 1)) if bit(3) else i
    want[j] = psi5[i]
err = np.abs(out - want).max()
print(f"5 qubits, CNOT with control 3 and target 1: max |apply_gate - permutation| = {err:.1e}")
CHECK(err < 1e-15, "apply_gate CNOT = bit-flip permutation")
CHECK_CLOSE(np.linalg.norm(out), 1.0, 1e-12, "norm preserved")
print("  n   state vector      full 2^n x 2^n matrix   (complex128, 16 bytes each)")
units = ["B", "KiB", "MiB", "GiB", "TiB", "PiB", "EiB"]


def human(nbytes):
    k = int(math.log2(nbytes) // 10)
    return f"{nbytes / 2**(10 * k):.0f} {units[k]}"


for n in (10, 20, 30):
    sv, mat = 16 * 2**n, 16 * 4**n
    print(f"  {n:2d}  {human(sv):>12s}      {human(mat):>12s}")
CHECK(human(16 * 2**30) == "16 GiB" and human(16 * 4**20) == "16 TiB", "memory table")

example("11.4", "Hadamard, S and T identities")
ids = [("H^2 = I", H @ H, I2), ("H X H = Z", H @ X @ H, Z), ("H Z H = X", H @ Z @ H, X),
       ("H Y H = -Y", H @ Y @ H, -Y), ("T^2 = S", T @ T, S), ("S^2 = Z", S @ S, Z),
       ("T^8 = I", np.linalg.matrix_power(T, 8), I2)]
for name, lhs, rhs in ids:
    dev = np.abs(lhs - rhs).max()
    print(f"  {name:10s} max deviation < 1e-15: {dev < 1e-15}")
    CHECK(dev < 1e-15, "%s", name)
CHECK(np.allclose(H, (X + Z) / math.sqrt(2)), "H = (X + Z)/sqrt 2")

example("11.5", "Single-qubit gates as rotations")
print("  gate   alpha/pi   theta/pi   axis n")
for name, g, (a_want, th_want, n_want) in (("H", H, (0.5, 1.0, (1 / math.sqrt(2), 0, 1 / math.sqrt(2)))),
                                          ("S", S, (0.25, 0.5, (0, 0, 1))),
                                          ("T", T, (0.125, 0.25, (0, 0, 1))),
                                          ("X", X, (0.5, 1.0, (1, 0, 0)))):
    al, tht, n = rotation_params(g)
    print(f"  {name:4s}  {al / math.pi:8.4f}   {tht / math.pi:8.4f}   ({n[0]:.4f}, {n[1]:.4f}, {n[2]:.4f})")
    CHECK_CLOSE(al / math.pi, a_want, 1e-12, f"{name}: alpha")
    CHECK_CLOSE(tht / math.pi, th_want, 1e-12, f"{name}: theta")
    CHECK(np.allclose(n, n_want, atol=1e-12), "%s: axis", name)
    CHECK(np.allclose(np.exp(1j * al) * rot(n, tht), g, atol=1e-12), "%s = e^{i alpha} R_n(theta)", name)

example("11.6", "Two-qubit gates")
cnot_cz = np.kron(I2, H) @ CZ @ np.kron(I2, H)
swap_cz = SWAP @ CZ @ SWAP
swap3 = aqm.circuit_unitary([(CNOT, [0, 1]), (CNOT, [1, 0]), (CNOT, [0, 1])], 2)
bell = CNOT @ np.kron(PLUS, KET0)
print(f"  (I x H) CZ (I x H) = CNOT: {np.allclose(cnot_cz, CNOT)}")
print(f"  SWAP CZ SWAP = CZ (control and target interchangeable): {np.allclose(swap_cz, CZ)}")
print(f"  three alternating CNOTs = SWAP: {np.allclose(swap3, SWAP)}")
print(f"  CNOT |+>|0> = {fmt_vec(bell)}")
CHECK(np.allclose(cnot_cz, CNOT), "CNOT from CZ")
CHECK(np.allclose(swap_cz, CZ), "CZ symmetric")
CHECK(np.allclose(swap3, SWAP), "SWAP from 3 CNOTs")
CHECK(np.allclose(bell, PHI_P), "CNOT|+0> = Phi+")
CHECK(np.allclose(aqm.controlled_phase(math.pi), CZ), "controlled_phase(pi) = CZ")

example("11.7", "How CNOT moves Pauli errors")
rules = [("X x I", np.kron(X, I2), "X x X", np.kron(X, X)),
         ("I x X", np.kron(I2, X), "I x X", np.kron(I2, X)),
         ("Z x I", np.kron(Z, I2), "Z x I", np.kron(Z, I2)),
         ("I x Z", np.kron(I2, Z), "Z x Z", np.kron(Z, Z))]
for before, p, after, q in rules:
    ok = np.allclose(CNOT @ p @ CNOT, q)
    print(f"  CNOT ({before}) CNOT = {after}: {ok}")
    CHECK(ok, "CNOT %s CNOT = %s", before, after)

example("11.8", "Euler angles of a random unitary")
rng = np.random.default_rng(8)
g = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
u, _ = np.linalg.qr(g)
alpha = np.angle(np.linalg.det(u)) / 2
v = np.exp(-1j * alpha) * u
a_, b_ = v[0, 0], v[1, 0]
gam = 2 * math.atan2(abs(b_), abs(a_))
bpd = -2 * np.angle(a_)
bmd = 2 * np.angle(b_)
beta, delta = (bpd + bmd) / 2, (bpd - bmd) / 2
rz = lambda t: rot((0, 0, 1), t)
ry = lambda t: rot((0, 1, 0), t)
recon = np.exp(1j * alpha) * rz(beta) @ ry(gam) @ rz(delta)
err = np.abs(recon - u).max()
print(f"  alpha = {alpha:.6f}, beta = {beta:.6f}, gamma = {gam:.6f}, delta = {delta:.6f} rad")
print(f"  max |e^(i alpha) Rz(beta) Ry(gamma) Rz(delta) - U| = {err:.1e}")
CHECK(err < 1e-12, "Euler ZYZ reconstruction")
CHECK(np.allclose(u.conj().T @ u, I2), "U unitary")
for n in (1, 2, 3):
    print(f"  n = {n}: a general U(2^n) has {4**n} real parameters")
CHECK(all(4**n == (2**n) ** 2 for n in (1, 2, 3)), "dim U(d) = d^2")

example("11.9", "The rotation T(HTH)")
uu = T @ H @ T @ H
al, tht, n = rotation_params(uu)
c8, s8 = math.cos(math.pi / 8), math.sin(math.pi / 8)
n_closed = np.array([c8, s8, c8]) / math.sqrt(1 + c8**2)
print(f"  rotation angle theta = {tht:.6f} rad = {tht / math.pi:.6f} pi")
print(f"  cos(theta/2) = {math.cos(tht / 2):.6f};  cos^2(pi/8) = {c8**2:.6f}")
print(f"  axis n = ({n[0]:.6f}, {n[1]:.6f}, {n[2]:.6f})")
CHECK_CLOSE(math.cos(tht / 2), c8**2, 1e-12, "cos(theta/2) = cos^2(pi/8)")
CHECK_CLOSE(tht, 2 * math.acos(c8**2), 1e-12, "theta from the closed form")
CHECK(np.allclose(n, n_closed, atol=1e-12), "axis (c, s, c)/sqrt(1 + c^2)")
CHECK(np.allclose(np.exp(1j * al) * rot(n_closed, tht), uu, atol=1e-12), "T HTH = e^{i a} R_n(theta)")
CHECK(np.allclose(T, np.exp(1j * math.pi / 8) * rot((0, 0, 1), math.pi / 4)), "T = e^{i pi/8} R_z(pi/4)")
CHECK(np.allclose(H @ T @ H, np.exp(1j * math.pi / 8) * rot((1, 0, 0), math.pi / 4)), "HTH = e^{i pi/8} R_x(pi/4)")

example("11.10", "Powers of T(HTH) fill the circle")
target = 1.0
best = (None, 10.0)
print("  powers k <= K   best k   |k theta - 1 rad| (mod 2 pi)")
kk = 0
results = {}
for K in (10, 100, 1000, 10000):
    while kk < K:
        kk += 1
        d = abs((kk * tht - target + math.pi) % (2 * math.pi) - math.pi)
        if d < best[1]:
            best = (kk, d)
    results[K] = best
    print(f"  {K:6d}          {best[0]:6d}   {best[1]:.2e}")
# check one power directly with matrices: R_n(k theta) vs (T HTH)^k up to phase
kb = results[10000][0]
pk = np.linalg.matrix_power(uu, kb)
_, thk, nk = rotation_params(pk)
ang_k = thk if np.dot(nk, n_closed) > 0 else 2 * math.pi - thk
CHECK_CLOSE(min(abs(ang_k - target), 2 * math.pi - abs(ang_k - target)), results[10000][1], 1e-9,
            "matrix power agrees with k theta mod 2 pi")
CHECK(results[10000][1] < results[1000][1] < results[100][1] < results[10][1], "approach improves with K")
CHECK(all(results[K][1] < 2 * math.pi / K * 2 for K in (100, 1000, 10000)), "error of order 2 pi / K")

# ============================================================================
# 11.2 No cloning and the ebit
# ============================================================================

example("11.11", "CNOT as a would-be cloner")
print("  input     fidelity |<psi psi| CNOT |psi 0>|^2   formula c^6 + s^6 + 2 c^3 s^3 cos(phi)")
for name, th_, ph_ in (("|0>", 0.0, 0.0), ("|1>", math.pi, 0.0), ("|+>", math.pi / 2, 0.0),
                       ("|+i>", math.pi / 2, math.pi / 2), ("|->", math.pi / 2, math.pi)):
    p_ = spinor(th_, ph_)
    f = abs(np.vdot(np.kron(p_, p_), CNOT @ np.kron(p_, KET0))) ** 2
    c, s = math.cos(th_ / 2), math.sin(th_ / 2)
    fc = c**6 + s**6 + 2 * c**3 * s**3 * math.cos(ph_)
    print(f"  {name:5s}     {f:.6f}                               {fc:.6f}")
    CHECK_CLOSE(f, fc, 1e-12, f"cloning fidelity of {name}")

example("11.12", "A copier for one basis fails on the other")
copier = np.kron(H, H) @ CNOT @ np.kron(H, I2)          # copies |+>, |-> using a blank |0>
for name, p_ in (("|+>", PLUS), ("|->", MINUS), ("|0>", KET0), ("|1>", KET1)):
    f = abs(np.vdot(np.kron(p_, p_), copier @ np.kron(p_, KET0))) ** 2
    print(f"  (H x H) CNOT (H x I) on {name}|0>: two-copy fidelity {f:.6f}")
    CHECK_CLOSE(f, {"|+>": 1.0, "|->": 1.0, "|0>": 0.5, "|1>": 0.0}[name], 1e-12, f"copier fidelity {name}")
s_ = abs(np.vdot(KET0, PLUS))
print(f"  overlap <0|+> = {s_:.6f}; overlap of the copies <00|++> = {s_**2:.6f}")
CHECK_CLOSE(s_, 1 / math.sqrt(2), 1e-12, "<0|+> = 1/sqrt 2")
CHECK_CLOSE(abs(np.vdot(np.kron(KET0, KET0), np.kron(PLUS, PLUS))), 0.5, 1e-12, "<00|++> = 1/2")

example("11.13", "Copies would make mixtures distinguishable")
print("  copies N   trace distance D_N   Helstrom success (1 + D_N)/2")
dn = {}
for N in (1, 2, 3, 4):
    def ens(a, b):
        va, vb = aqm.kron(*[a] * N), aqm.kron(*[b] * N)
        return 0.5 * (np.outer(va, va.conj()) + np.outer(vb, vb.conj()))
    dn[N] = trace_distance(ens(KET0, KET1), ens(PLUS, MINUS))
    print(f"  {N:4d}       {dn[N]:.6f}             {(1 + dn[N]) / 2:.6f}")
CHECK_CLOSE(dn[1], 0.0, 1e-12, "one copy: identical density matrices")
CHECK_CLOSE(dn[2], 0.5, 1e-12, "two copies: D = 1/2 (hand computation)")
CHECK(dn[4] > dn[3] > dn[2], "more copies, more distinguishable")

example("11.14", "The Bell basis from CNOT and H")
for m in ((0, 0), (0, 1), (1, 0), (1, 1)):
    v = CNOT @ np.kron(H @ (KET1 if m[0] else KET0), KET1 if m[1] else KET0)
    ent = aqm.entanglement_entropy(v, (2, 2), base=2)
    rho_a = aqm.partial_trace(aqm.pure_density_matrix(v), [2, 2], keep=[0])
    print(f"  B_{m[0]}{m[1]} = {fmt_vec(v)} = {BELL_NAME[m]:4s}  entropy {ent:.6f} bit")
    CHECK(np.allclose(v, BELL_HAND[m]), "B_%d%d = %s", m[0], m[1], BELL_NAME[m])
    CHECK_CLOSE(ent, 1.0, 1e-12, "one ebit")
    CHECK(np.allclose(rho_a, I2 / 2), "reduced state I/2")
gram = np.array([[np.vdot(BELL_HAND[a], CNOT @ np.kron(H @ (KET1 if b[0] else KET0), KET1 if b[1] else KET0))
                  for b in BELL_HAND] for a in BELL_HAND])
CHECK(np.allclose(gram, np.eye(4)), "Bell basis orthonormal")

example("11.15", "Local Paulis walk through the Bell basis")
for b in ((0, 0), (0, 1), (1, 0), (1, 1)):
    op = np.linalg.matrix_power(Z, b[0]) @ np.linalg.matrix_power(X, b[1])
    v = np.kron(op, I2) @ PHI_P
    hit = [BELL_NAME[m] for m in BELL_HAND if abs(abs(np.vdot(BELL_HAND[m], v)) - 1) < 1e-12]
    print(f"  (Z^{b[0]} X^{b[1]} x I)|Phi+> = {hit[0]}")
    CHECK(hit == [BELL_NAME[b]], "Z^b0 X^b1 gives B_b0b1")
rng = np.random.default_rng(15)
amat = rng.normal(size=(2, 2)) + 1j * rng.normal(size=(2, 2))
dev = np.abs(np.kron(amat, I2) @ PHI_P - np.kron(I2, amat.T) @ PHI_P).max()
print(f"  random A: max |(A x I)Phi+ - (I x A^T)Phi+| = {dev:.1e}")
CHECK(dev < 1e-14, "transpose trick")

# ============================================================================
# 11.3 Teleportation and superdense coding
# ============================================================================

psi_t = np.array([0.6, 0.8j])

example("11.16", "The Bell-basis expansion of |psi>|Phi+>")
full = np.kron(psi_t, PHI_P)
print("  psi = 0.6|0> + 0.8i|1>")
for m in ((0, 0), (0, 1), (1, 0), (1, 1)):
    bob = np.einsum("ab,abc->c", BELL_HAND[m].conj().reshape(2, 2), full.reshape(2, 2, 2))
    want = 0.5 * np.linalg.matrix_power(X, m[1]) @ np.linalg.matrix_power(Z, m[0]) @ psi_t
    print(f"  <{BELL_NAME[m]:4s}| on qubits 0,1 leaves Bob {fmt_vec(bob)} = (1/2) X^{m[1]} Z^{m[0]} psi")
    CHECK(np.allclose(bob, want), "Bell expansion term %d%d", m[0], m[1])
recon = sum(np.kron(BELL_HAND[m], 0.5 * np.linalg.matrix_power(X, m[1]) @ np.linalg.matrix_power(Z, m[0]) @ psi_t)
            for m in BELL_HAND)
CHECK(np.allclose(recon, full), "the sum of the four terms is |psi>|Phi+>")

example("11.17", "Teleportation branch by branch")
print("  m0 m1   prob    Bob's corrected state     fidelity")
for m0, m1, p, bobc in aqm.teleport(psi_t):
    f = abs(np.vdot(psi_t, bobc)) ** 2
    print(f"   {m0}  {m1}   {p:.4f}  {fmt_vec(bobc)}   {f:.6f}")
    CHECK_CLOSE(p, 0.25, 1e-12, "branch probability 1/4")
    CHECK_CLOSE(f, 1.0, 1e-12, "fidelity 1")

example("11.18", "Teleportation of 1000 random qubit states")
rng = np.random.default_rng(11)
fids, probs = [], []
for _ in range(1000):
    p_ = rng.normal(size=2) + 1j * rng.normal(size=2)
    p_ /= np.linalg.norm(p_)
    for m0, m1, p, bobc in aqm.teleport(p_):
        fids.append(abs(np.vdot(p_, bobc)) ** 2)
        probs.append(p)
print(f"{len(fids)} outcomes: min fidelity {min(fids):.12f}, outcome probabilities in "
      f"[{min(probs):.12f}, {max(probs):.12f}]")
CHECK(min(fids) > 1 - 1e-12, "fidelity 1 for every state and outcome")
CHECK(max(abs(p - 0.25) for p in probs) < 1e-12, "every outcome has probability 1/4")

example("11.19", "Teleportation through a noisy pair")
basis_rot = np.kron(X @ Z, I2)                         # maps the singlet to Phi+ (up to sign)
CHECK(np.allclose(np.abs(basis_rot @ PSI_M), np.abs(PHI_P)), "local rotation Psi- -> Phi+")
print("  Werner pair p|Phi+><Phi+| + (1-p) I/4: average fidelity vs (1 + p)/2")
for p in (0.0, 1 / 3, 0.5, 0.8, 1.0):
    pair = basis_rot @ aqm.werner_state(p) @ basis_rot.conj().T
    f = avg_teleport_fidelity(pair)
    print(f"  p = {p:.4f}: F = {f:.6f}   (1 + p)/2 = {(1 + p) / 2:.6f}")
    CHECK_CLOSE(f, (1 + p) / 2, 1e-12, f"Werner teleportation p = {p}")
CHECK_CLOSE(avg_teleport_fidelity(basis_rot @ aqm.werner_state(1 / 3) @ basis_rot.conj().T), 2 / 3, 1e-12,
            "p = 1/3 meets the classical 2/3")

example("11.20", "Superdense coding")
pm = aqm.superdense_probabilities()
print("  message b0b1 -> P(outcome 00, 01, 10, 11)")
for msg in range(4):
    print(f"  {msg >> 1}{msg & 1}  ->  " + "  ".join(f"{x:.6f}" for x in pm[msg]))
CHECK(np.allclose(pm, np.eye(4), atol=1e-12), "decoded with certainty")

example("11.21", "What the travelling qubit carries")
encoded = []
for msg in range(4):
    op = np.linalg.matrix_power(Z, msg >> 1) @ np.linalg.matrix_power(X, msg & 1)
    encoded.append(np.kron(op, I2) @ PHI_P)
red = [aqm.partial_trace(aqm.pure_density_matrix(v), [2, 2], keep=[0]) for v in encoded]
chi_pair = aqm.von_neumann_entropy(sum(aqm.pure_density_matrix(v) for v in encoded) / 4, base=2)
chi_qubit = aqm.von_neumann_entropy(sum(red) / 4, base=2) - sum(aqm.von_neumann_entropy(r_, base=2) for r_ in red) / 4
single = [np.linalg.matrix_power(Z, msg >> 1) @ np.linalg.matrix_power(X, msg & 1) @ KET0 for msg in range(4)]
chi_single = aqm.von_neumann_entropy(sum(aqm.pure_density_matrix(v) for v in single) / 4, base=2)
print(f"  travelling qubit alone: reduced state I/2 for all four messages: {all(np.allclose(r_, I2 / 2) for r_ in red)}")
print(f"  Holevo chi of the pair (four orthogonal pure states): {chi_pair:.6f} bits")
print(f"  Holevo chi of the travelling qubit alone:             {chi_qubit:.6f} bits")
print(f"  Holevo chi without the ebit (encode on |0>):          {chi_single:.6f} bits")
CHECK(all(np.allclose(r_, I2 / 2) for r_ in red), "reduced states I/2")
CHECK_CLOSE(chi_pair, 2.0, 1e-12, "chi = log2 4")
CHECK_CLOSE(chi_qubit, 0.0, 1e-12, "intercepted qubit carries nothing")
CHECK_CLOSE(chi_single, 1.0, 1e-12, "one qubit alone: one bit")

# ============================================================================
# 11.4 Quantum algorithms
# ============================================================================

example("11.22", "Deutsch's problem with a bit oracle and phase kickback")
funcs = {"f = 0": (0, 0), "f = 1": (1, 1), "f = x": (0, 1), "f = not x": (1, 0)}
print("  f           U_f|x>|-> phases   P(qubit 0 = 0)   phase-oracle P(0)")
for name, fv in funcs.items():
    uf = np.zeros((4, 4))
    for x in (0, 1):
        for y in (0, 1):
            uf[2 * x + (y ^ fv[x]), 2 * x + y] = 1
    phases = [np.vdot(np.kron(KET1 if x else KET0, MINUS), uf @ np.kron(KET1 if x else KET0, MINUS)).real
              for x in (0, 1)]
    st = np.kron(H @ KET0, H @ KET1)
    st = np.kron(H, I2) @ (uf @ st)
    p0 = float(np.sum(np.abs(st[:2]) ** 2))
    p_dj = aqm.deutsch_jozsa_zero_probability(list(fv))
    print(f"  {name:10s}  ({phases[0]:+.0f}, {phases[1]:+.0f})           {p0:.6f}         {p_dj:.6f}")
    CHECK(np.allclose(phases, [(-1) ** fv[0], (-1) ** fv[1]]), "kickback phase (-1)^f(x)")
    CHECK_CLOSE(p0, 1.0 if fv[0] == fv[1] else 0.0, 1e-12, f"Deutsch {name}")
    CHECK_CLOSE(p_dj, p0, 1e-12, "bit oracle and phase oracle agree")

example("11.23", "Deutsch-Jozsa for n = 3")
cases = {"constant f = 1": [1] * 8, "balanced 01010101": [0, 1, 0, 1, 0, 1, 0, 1],
         "balanced 00111100": [0, 0, 1, 1, 1, 1, 0, 0], "balanced 10010110": [1, 0, 0, 1, 0, 1, 1, 0]}
for name, fv in cases.items():
    p = aqm.deutsch_jozsa_zero_probability(fv)
    amp = sum((-1) ** v for v in fv) / 8
    print(f"  {name:20s} P(000) = {abs(p):.6f}")
    CHECK(sum(fv) in (0, 4, 8), "f constant or balanced")
    CHECK_CLOSE(p, amp**2, 1e-12, f"P(000) = (sum (-1)^f / 8)^2 for {name}")
print(f"  deterministic classical worst case: 2^(n-1) + 1 = {2**2 + 1} queries")
CHECK_CLOSE(2**49 + 1, 5.6e14, 0.01, "n = 50: 2^49 + 1 = 5.6e14")

example("11.24", "One query reads the bias")
rng = np.random.default_rng(3)
n = 5
print("  n = 5, random f of Hamming weight w:  P(00000)   (1 - 2w/N)^2")
for w in (0, 4, 8, 16, 24, 32):
    f = np.zeros(32, dtype=int)
    f[rng.choice(32, size=w, replace=False)] = 1
    p = aqm.deutsch_jozsa_zero_probability(f)
    print(f"  w = {w:2d}                               {p:.6f}   {(1 - 2 * w / 32) ** 2:.6f}")
    CHECK_CLOSE(p, (1 - 2 * w / 32) ** 2, 1e-12, f"bias formula w = {w}")
print("  n = 3, balanced f, k distinct random queries: P(all answers equal)")
fbal = [0, 1, 1, 0, 1, 0, 0, 1]
for k in range(1, 6):
    subsets = list(combinations(range(8), k))
    same = sum(1 for sub in subsets if len({fbal[i] for i in sub}) == 1)
    exact = Fraction(same, len(subsets))
    closed = Fraction(2 * math.comb(4, k), math.comb(8, k))
    print(f"  k = {k}: {str(exact):>5s} = {float(exact):.6f}")
    CHECK(exact == closed, "2 C(4,k)/C(8,k) for k = %d", k)

example("11.25", "Grover with N = 4: one iteration suffices")
psi = np.full(4, 0.5)
marked = 3
print(f"  start            {np.array2string(psi, precision=3, floatmode='fixed')}")
psi = psi * np.where(np.arange(4) == marked, -1, 1)
print(f"  after oracle     {np.array2string(psi, precision=3, floatmode='fixed')}  mean {psi.mean():.3f}")
psi = 2 * psi.mean() - psi
print(f"  after diffusion  {np.array2string(psi, precision=3, floatmode='fixed')}")
p4 = aqm.grover_success(2, marked, 1)
print(f"  grover_success(2, 3, 1) = {p4:.6f};  sin^2(3 pi/6) = {math.sin(3 * math.pi / 6) ** 2:.6f}")
CHECK(np.allclose(psi, [0, 0, 0, 1]), "state after one iteration is |11>")
CHECK_CLOSE(p4, 1.0, 1e-12, "certain success")
CHECK_CLOSE(math.asin(math.sqrt(1 / 4)), math.pi / 6, 1e-15, "theta = pi/6")

example("11.26", "Grover search, N = 1024, one marked item")
theta = math.asin(1 / 32)
k_opt = aqm.grover_optimal_iterations(1024)
print(f"theta = asin(1/32) = {theta:.7f}; k_opt = floor(pi/(4 theta)) = {k_opt}; floor(pi sqrt(N)/4) = {math.floor(math.pi * 32 / 4)}")
CHECK(k_opt == 25 and math.floor(math.pi / (4 * theta)) == 25 and math.floor(math.pi * 32 / 4) == 25, "k_opt = 25")
for k in (1, 6, 12, 25, 37, 50):
    p = aqm.grover_success(10, 377, k)
    print(f"  k = {k:2d}: p = {p:.6f}   sin^2((2k+1) theta) = {math.sin((2 * k + 1) * theta) ** 2:.6f}")
    CHECK_CLOSE(p, math.sin((2 * k + 1) * theta) ** 2, 1e-12, f"Grover k = {k}")
pk = [aqm.grover_success(10, 377, k) for k in range(51)]
CHECK(int(np.argmax(pk)) == 25, "k = 25 maximizes p over 0..50")
CHECK_CLOSE(pk[50], 2.301502257e-4, 1e-9, "p(50) = 2.3e-4")

example("11.27", "Overshooting, and the wrong number of marked items")
print(f"  period of p in k: pi/(2 theta) = {math.pi / (2 * theta):.4f} iterations")
CHECK_CLOSE(math.pi / (2 * theta), 50.2573, 1e-5, "period")
for k in (50, 75, 100):
    p = aqm.grover_success(10, 377, k)
    print(f"  M = 1, k = {k:3d}: p = {p:.6f}")
    CHECK_CLOSE(p, math.sin((2 * k + 1) * theta) ** 2, 1e-12, f"M = 1 k = {k}")
th4 = math.asin(1 / 16)
marked4 = [3, 100, 555, 1000]
for k in (12, 25):
    p = aqm.grover_success(10, marked4, k)
    print(f"  M = 4, k = {k:3d}: p = {p:.6f}")
    CHECK_CLOSE(p, math.sin((2 * k + 1) * th4) ** 2, 1e-12, f"M = 4 k = {k}")

example("11.28", "The product form of the QFT")
n, x = 3, 5
col = aqm.qft_matrix(n)[:, x]
factors = [np.array([1, np.exp(2j * math.pi * x / 2**l)]) / math.sqrt(2) for l in range(1, n + 1)]
prod = aqm.kron(*factors)
for l in range(1, n + 1):
    frac = (x / 2**l) % 1
    print(f"  factor l = {l} (qubit {l - 1}): (|0> + e^(2 pi i {frac:.3f})|1>)/sqrt 2")
print(f"  max |F|5> - product| = {np.abs(col - prod).max():.1e}")
CHECK(np.abs(col - prod).max() < 1e-14, "product form")
CHECK(np.allclose(col, np.exp(2j * math.pi * x * np.arange(8) / 8) / math.sqrt(8)), "F_y5 = e^{2 pi i 5y/8}/sqrt 8")

example("11.29", "The QFT circuit against the DFT matrix")
for nq in range(1, 7):
    gates = aqm.qft_circuit(nq)
    u = aqm.circuit_unitary(gates, nq)
    dft = np.fft.ifft(np.eye(2**nq), axis=0) * math.sqrt(2**nq)
    err = np.abs(u - dft).max()
    unit = np.abs(u.conj().T @ u - np.eye(2**nq)).max()
    n_h = sum(1 for g_, t_ in gates if len(t_) == 1)
    n_sw = sum(1 for g_, t_ in gates if len(t_) == 2 and np.allclose(g_, SWAP))
    n_cp = len(gates) - n_h - n_sw
    print(f"  n = {nq}: {len(gates):2d} gates ({n_h} H, {n_cp:2d} controlled phases, {n_sw} swaps); "
          f"|circuit - DFT| < 1e-12: {err < 1e-12}")
    CHECK(err < 1e-12 and unit < 1e-12, "QFT circuit = sqrt(N) ifft, unitary, n = %d", nq)
    CHECK(n_h == nq and n_cp == nq * (nq - 1) // 2 and n_sw == nq // 2, "gate counts n = %d", nq)
    CHECK(np.abs(aqm.qft_matrix(nq) - dft).max() < 1e-12, "qft_matrix = sqrt(N) ifft, n = %d", nq)

example("11.30", "The QFT finds a period")
F = aqm.qft_matrix(4)
per4 = np.zeros(16, dtype=complex)
per4[::4] = 0.5
p4 = np.abs(F @ per4) ** 2
peaks = [int(y) for y in np.nonzero(p4 > 1e-12)[0]]
print(f"  r = 4: peaks at y = {peaks}, each p = {p4[peaks[0]]:.6f}")
CHECK(peaks == [0, 4, 8, 12], "peaks at multiples of N/r")
CHECK(np.allclose(p4[peaks], 0.25, atol=1e-12), "each peak 1/r")
per3 = np.zeros(16, dtype=complex)
per3[::3] = 1
per3 /= np.linalg.norm(per3)
p3 = np.abs(F @ per3) ** 2
top = sorted(int(y) for y in np.argsort(p3)[-5:])
print("  r = 3 (does not divide 16): " + ", ".join(f"P({y}) = {p3[y]:.4f}" for y in top))
print(f"  probability within 1 of 16k/3 (k = 0, 1, 2): {p3[[0, 5, 6, 10, 11]].sum():.4f}")


def convergents(fr):
    a_, out_ = fr, []
    h0, h1, k0, k1 = 0, 1, 1, 0
    while True:
        q = a_.numerator // a_.denominator
        h0, h1 = h1, q * h1 + h0
        k0, k1 = k1, q * k1 + k0
        out_.append(Fraction(h1, k1))
        if a_.numerator % a_.denominator == 0:
            return out_
        a_ = 1 / (a_ - q)


cv5 = convergents(Fraction(5, 16))
print(f"  continued-fraction convergents of 5/16: {', '.join(str(c) for c in cv5)}  -> r = 3")
CHECK(top == [0, 5, 6, 10, 11], "r = 3 peaks next to 16k/3")
CHECK_CLOSE(p3[0], 6**2 / (16 * 6), 1e-12, "P(0) = r_count/N = 6/16")
CHECK(Fraction(1, 3) in cv5, "1/3 is a convergent of 5/16")
CHECK_CLOSE(np.sum(p3), 1.0, 1e-12, "normalized")

# ============================================================================
# Exercise answers
# ============================================================================
print("\n--- Exercise answers")

# Ex 11.1: index of |110> in both conventions
CHECK(int(np.argmax(np.abs(aqm.kron(KET1, KET1, KET0)))) == 6, "ex11.1 |110> -> 6")
CHECK(int("110"[::-1], 2) == 3, "ex11.1 reversed convention -> 3")
print("  ex11.1: |110> is basis vector 6 (qubit 0 most significant), 3 in the reversed convention")

# Ex 11.2: memory
print(f"  ex11.2: n = 30 state vector {human(16 * 2**30)}; n = 50 {human(16 * 2**50)}")
CHECK(human(16 * 2**50) == "16 PiB", "ex11.2 16 PiB")

# Ex 11.3: Hadamard transform
x3 = np.zeros(8, dtype=complex)
x3[5] = 1
hx = hadamard_all(x3, 3)
want = np.array([(-1) ** bin(5 & y).count("1") for y in range(8)]) / math.sqrt(8)
CHECK(np.allclose(hx, want), "ex11.3 H^3|101> = sum (-1)^{x.y}|y>/sqrt 8")
CHECK(np.allclose(hadamard_all(np.eye(8)[0].astype(complex), 3), np.full(8, 1 / math.sqrt(8))), "ex11.3 uniform")
print("  ex11.3: H^(x)3 |101> signs " + " ".join("+" if v > 0 else "-" for v in (hx * math.sqrt(8)).real))

# Ex 11.4: the seven identities (THEORY exercise 1)
cnot_from_cz = np.kron(I2, H) @ CZ @ np.kron(I2, H)
for name, ok in {"HXH = Z": np.allclose(H @ X @ H, Z), "HZH = X": np.allclose(H @ Z @ H, X),
                 "T^2 = S": np.allclose(T @ T, S), "S^2 = Z": np.allclose(S @ S, Z),
                 "CNOT = (I x H)CZ(I x H)": np.allclose(cnot_from_cz, CNOT),
                 "CNOT(X x I)CNOT = X x X": np.allclose(CNOT @ np.kron(X, I2) @ CNOT, np.kron(X, X)),
                 "CNOT(I x Z)CNOT = Z x Z": np.allclose(CNOT @ np.kron(I2, Z) @ CNOT, np.kron(Z, Z))}.items():
    CHECK(ok, "ex11.4 %s", name)

# Ex 11.5: reversed CNOT
rev = np.kron(H, H) @ CNOT @ np.kron(H, H)
CHECK(np.allclose(rev, SWAP @ CNOT @ SWAP), "ex11.5 (H x H) CNOT (H x H) = CNOT with roles swapped")

# Ex 11.6: T(HTH) derivation: the matrix product equals the closed form
c8, s8 = math.cos(math.pi / 8), math.sin(math.pi / 8)
closed = c8**2 * I2 - 1j * (s8 * c8 * X + s8**2 * Y + s8 * c8 * Z)
CHECK(np.allclose(rot((0, 0, 1), math.pi / 4) @ rot((1, 0, 0), math.pi / 4), closed), "ex11.6 Rz Rx product")
CHECK_CLOSE(tht, 1.096057, 1e-6, "ex11.6 theta = 1.096057 rad")
CHECK_CLOSE(tht / math.pi, 0.348886, 1e-6, "ex11.6 theta/pi = 0.348886")
CHECK_CLOSE(math.cos(tht), (2 * math.sqrt(2) - 1) / 4, 1e-12, "irrationality: cos theta = (2 sqrt2 - 1)/4")
xx = 2 * math.cos(tht)
CHECK_CLOSE(4 * xx * xx + 4 * xx - 7, 0.0, 1e-12, "2 cos theta solves 4x^2 + 4x - 7 = 0")
print(f"  ex11.6: theta = {tht:.6f} rad = {tht / math.pi:.6f} pi, cos(theta/2) = {c8**2:.6f}")

# Ex 11.7: counting bound
for eps, want_l in ((1e-2, 19.93), (1e-3, 29.90), (1e-6, 59.79)):
    lmin = 3 * math.log2(1 / eps)
    print(f"  ex11.7: eps = {eps:.0e}: L >= 3 log2(1/eps) = {lmin:.2f}")
    CHECK_CLOSE(lmin, want_l, 1e-3, "ex11.7 counting bound")

# Ex 11.8: controlled global phase is a relative phase
alpha9 = 0.7
cu = np.kron(np.diag([1, 0]), I2) + np.kron(np.diag([0, 1]), np.exp(1j * alpha9) * I2)
CHECK(np.allclose(cu, np.kron(np.diag([1, np.exp(1j * alpha9)]), I2)), "ex11.8 controlled-e^{ia} = phase on control")
CHECK(np.allclose(np.kron(np.diag([1, 0]), I2) + np.kron(np.diag([0, 1]), -I2), np.kron(Z, I2)), "ex11.8 C(-I) = Z x I")

# Ex 11.9: Bloch average of the CNOT-cloning fidelity (THEORY exercise 2)
avg = sum(w * abs(np.vdot(np.kron(spinor(t, f), spinor(t, f)), CNOT @ np.kron(spinor(t, f), KET0))) ** 2
          for w, t, f in sphere_rule())
f_plus = abs(np.vdot(np.kron(PLUS, PLUS), CNOT @ np.kron(PLUS, KET0))) ** 2
print(f"  ex11.9: fidelity for |+> {f_plus:.6f}; Bloch-sphere average {avg:.6f}")
CHECK_CLOSE(f_plus, 0.5, 1e-12, "ex11.9 |+>")
CHECK_CLOSE(avg, 0.5, 1e-12, "ex11.9 average 1/2")

# Ex 11.10: garbage state overlap would need 1/s
print(f"  ex11.10: s = 1/sqrt2 needs |<e0|e+>| = 1/s = {math.sqrt(2):.6f} > 1")
CHECK(math.sqrt(2) > 1, "ex11.10")

# Ex 11.13: entanglement made by CNOT from cos(th/2)|0> + ... with th = pi/3
v15 = CNOT @ np.kron(spinor(math.pi / 3, 0), KET0)
e15 = aqm.entanglement_entropy(v15, (2, 2), base=2)
h2 = -(0.75 * math.log2(0.75) + 0.25 * math.log2(0.25))
print(f"  ex11.13: entropy of CNOT(|psi>|0>) for theta = pi/3: {e15:.6f} bit")
CHECK_CLOSE(e15, h2, 1e-12, "ex11.13 binary entropy H(3/4)")
CHECK_CLOSE(e15, 0.811278, 1e-6, "ex11.13 0.811278")

# Ex 11.12: Bell measurement maps B_m to |m>
bm = np.kron(H, I2) @ CNOT
for m, v in BELL_HAND.items():
    CHECK(np.allclose(bm @ v, np.eye(4)[2 * m[0] + m[1]]), "ex11.12 Bell measurement %d%d", m[0], m[1])

# Ex 11.14: teleportation without the bits; measure-and-prepare (THEORY exercise 4)
avg_nc = avg_mp = 0.0
for w, t, f in sphere_rule():
    p_ = spinor(t, f)
    raw = [(p, np.linalg.matrix_power(X, m1) @ np.linalg.matrix_power(Z, m0) @ bb) for m0, m1, p, bb in aqm.teleport(p_)]
    rho_b = sum(p * np.outer(bb, bb.conj()) for p, bb in raw)
    avg_nc += w * np.vdot(p_, rho_b @ p_).real
    avg_mp += w * (math.cos(t / 2) ** 4 + math.sin(t / 2) ** 4)
print(f"  ex11.14: no classical bits: average fidelity {avg_nc:.6f}; Z measure-and-prepare {avg_mp:.6f}")
CHECK_CLOSE(avg_nc, 0.5, 1e-12, "ex11.14 I/2")
CHECK_CLOSE(avg_mp, 2 / 3, 1e-12, "ex11.14 2/3")

# Ex 11.15: Phi- as the resource: Bob first applies Z
for t, f in ((0.4, 1.1), (2.0, -0.3)):
    p_ = spinor(t, f)
    st = np.kron(p_, PHI_M)
    st = aqm.apply_gate(aqm.apply_gate(st, CNOT, [0, 1], 3), H, [0], 3).reshape(2, 2, 2)
    for m0 in (0, 1):
        for m1 in (0, 1):
            bb = st[m0, m1] / np.linalg.norm(st[m0, m1])
            fixed = np.linalg.matrix_power(Z, m0) @ np.linalg.matrix_power(X, m1) @ Z @ bb
            CHECK_CLOSE(abs(np.vdot(p_, fixed)) ** 2, 1.0, 1e-12, "ex11.15 Phi- resource with extra Z")

# Ex 11.16: dephased pair F = (2 + lambda)/3
for lam in (1.0, math.exp(-1), 0.0):
    pair = 0.5 * (1 + lam) * np.outer(PHI_P, PHI_P) + 0.5 * (1 - lam) * np.outer(PHI_M, PHI_M)
    f = avg_teleport_fidelity(pair)
    CHECK_CLOSE(f, (2 + lam) / 3, 1e-12, f"ex11.16 dephased pair lambda = {lam}")
    if abs(lam - math.exp(-1)) < 1e-12:
        print(f"  ex11.16: dephased pair, lambda = e^-1: F = {f:.6f}")

# Ex 11.17: superdense (THEORY exercise 5)
CHECK(np.allclose(aqm.superdense_probabilities(), np.eye(4), atol=1e-12), "ex11.17 identity table")

# Ex 11.18: superdense coding without entanglement (pair |00>)
tab = np.zeros((4, 4))
for msg in range(4):
    op = np.linalg.matrix_power(Z, msg >> 1) @ np.linalg.matrix_power(X, msg & 1)
    s20 = np.kron(op @ KET0, KET0)
    s20 = np.kron(H, I2) @ CNOT @ s20
    tab[msg] = np.abs(s20) ** 2
print("  ex11.18: decoding table with |00> instead of |Phi+> (rows = messages):")
for msg in range(4):
    print("     " + "  ".join(f"{x:.2f}" for x in tab[msg]))
CHECK(np.allclose(tab[0], tab[2]) and np.allclose(tab[1], tab[3]), "ex11.18 Z encodes nothing")
CHECK(np.allclose(tab[0], [0.5, 0, 0.5, 0]) and np.allclose(tab[1], [0, 0.5, 0, 0.5]), "ex11.18 table")

# Ex 11.19: Deutsch-Jozsa classical worst case (THEORY exercise 6)
CHECK(2 ** (3 - 1) + 1 == 5, "ex11.19 five queries")
# brute force: after 4 equal answers some balanced f is still consistent
consistent = any(sum(fv) == 4 and all(fv[i] == 0 for i in range(4))
                 for fv in ([int(b) for b in f"{m:08b}"] for m in range(256)))
CHECK(consistent, "ex11.19 four zeros still consistent with a balanced f")

# Ex 11.20: Bernstein-Vazirani
a_bv = 0b101
fv = [bin(a_bv & x).count("1") % 2 for x in range(8)]
st = hadamard_all(np.eye(8)[0].astype(complex), 3) * (-1.0) ** np.array(fv)
st = hadamard_all(st, 3)
CHECK_CLOSE(abs(st[a_bv]) ** 2, 1.0, 1e-12, "ex11.20 output |a> with certainty")
print(f"  ex11.20: Bernstein-Vazirani a = 101: P(101) = {abs(st[a_bv]) ** 2:.6f}")

# Ex 11.21: Grover variants (THEORY exercise 7)
k4 = aqm.grover_optimal_iterations(1024, 4)
p_m4 = aqm.grover_success(10, marked4, k4)
print(f"  ex11.21: N = 4: p = {aqm.grover_success(2, 3, 1):.6f}; N = 1024, M = 4: sin theta = 1/16, "
      f"theta = {th4:.7f}, k = {k4}, p = {p_m4:.6f}")
CHECK(k4 == 12 and math.floor(math.pi / (4 * th4)) == 12, "ex11.21 k = 12")
CHECK_CLOSE(p_m4, math.sin(25 * th4) ** 2, 1e-12, "ex11.21 p = sin^2(25 theta)")
CHECK_CLOSE(p_m4, 0.999947, 1e-6, "ex11.21 0.999947")

# Ex 11.22: floor(pi/(4 theta)) is the integer nearest pi/(4 theta) - 1/2, and maximizes p
for nn, mm in ((1024, 1), (1024, 4), (1024, 3), (4, 1), (100, 1), (2**20, 1)):
    th_ = math.asin(math.sqrt(mm / nn))
    kf = math.floor(math.pi / (4 * th_))
    kmax = max(range(kf + 3), key=lambda k: math.sin((2 * k + 1) * th_) ** 2)
    CHECK(kf == kmax == round(math.pi / (4 * th_) - 0.5), "ex11.22 floor = argmax for N=%d M=%d", nn, mm)
th3 = math.asin(math.sqrt(3 / 1024))
print(f"  ex11.22: N = 1024, M = 3: k_opt = {math.floor(math.pi / (4 * th3))}, (pi/4) sqrt(N/M) = {math.pi / 4 * math.sqrt(1024 / 3):.2f}")
CHECK(math.floor(math.pi / (4 * th3)) == 14, "ex11.22 M = 3: k = 14")

# Example 11.26 text: classical expected queries without replacement (N+1)/2
nn = 1024
exp_q = sum(k for k in range(1, nn + 1)) / nn
print(f"  Example 11.26 text: classical expected queries (N + 1)/2 = {exp_q:.1f}; ratio to 25: {exp_q / 25:.1f}")
CHECK_CLOSE(exp_q, 512.5, 1e-12, "Example 11.26 text")

# Ex 11.23: gate counts
for nq, want_g in ((10, 60), (20, 220)):
    g_ = nq * (nq + 1) // 2 + nq // 2
    print(f"  ex11.23: n = {nq}: {g_} gates; FFT n 2^n = {nq * 2**nq}")
    CHECK(g_ == want_g, "ex11.23 gate count n = %d", nq)
CHECK(len(aqm.qft_circuit(10)) == 60, "ex11.23 qft_circuit(10) has 60 gates")

# Ex 11.23: inverse QFT = reversed circuit with conjugate gates
inv_gates = [(g_.conj().T, t_) for g_, t_ in reversed(aqm.qft_circuit(4))]
CHECK(np.allclose(aqm.circuit_unitary(inv_gates, 4), aqm.qft_matrix(4).conj().T), "ex11.23 inverse QFT")
CHECK(np.allclose(aqm.qft_matrix(4).conj().T, np.fft.fft(np.eye(16), axis=0) / 4), "ex11.23 = fft / sqrt N")

# Ex 11.24: period 8 on 4 qubits
per8 = np.zeros(16, dtype=complex)
per8[::8] = 1 / math.sqrt(2)
p8 = np.abs(aqm.qft_matrix(4) @ per8) ** 2
pk8 = [int(y) for y in np.nonzero(p8 > 1e-12)[0]]
print(f"  ex11.24: r = 8: peaks at {pk8}, each p = {p8[0]:.6f}")
CHECK(pk8 == list(range(0, 16, 2)) and np.allclose(p8[pk8], 1 / 8), "ex11.24 eight peaks of 1/8")

sys.exit(book_finish(11))
