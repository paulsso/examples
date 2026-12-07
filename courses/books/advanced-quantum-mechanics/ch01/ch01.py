#!/usr/bin/env python3
"""ch01.py - Chapter 1, Density Operators and the Structure of Quantum Theory.

Prints the output quoted in book/01-density-operators.md and checks every
number the chapter states against an independent value (a closed form, a
hand computation or a second method). Run: make book-check CH=1
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import aqm

LN2 = math.log(2)
ZERO = np.array([1, 0], dtype=complex)
ONE = np.array([0, 1], dtype=complex)
PLUS = (ZERO + ONE) / math.sqrt(2)
PLUS_I = (ZERO + 1j * ONE) / math.sqrt(2)
HAD = np.array([[1, 1], [1, -1]], dtype=complex) / math.sqrt(2)


def tiny(x):
    """Roundoff-level numbers depend on the BLAS: print a bound instead."""
    return "< 1e-14" if x < 1e-14 else f"{x:.1e}"


def entropy_of(probs, base=math.e):
    """Shannon entropy of a list of probabilities (independent of aqm)."""
    return -sum(p * math.log(p) for p in probs if p > 0) / math.log(base)


def cz(x):
    """Round roundoff-level values to an exact zero, so no '-0.000000' is printed."""
    x = float(x)
    return 0.0 if abs(x) < 5e-13 else x


def fmt(v, n=6):
    return "[" + ", ".join(f"{cz(x):.{n}f}" for x in v) + "]"


def random_unitary(d, rng):
    z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    q, r = np.linalg.qr(z)
    return q * (np.diag(r) / np.abs(np.diag(r)))


def random_hermitian(d, rng):
    z = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    return (z + z.conj().T) / 2


# ============================================================================
# 1.1 States as operators
# ============================================================================
example("1.1", "A global phase drops out of the projector")
psi = np.array([1, 1 + 1j]) / math.sqrt(3)
alpha = 0.7
rho = aqm.pure_density_matrix(psi)
rho_phase = aqm.pure_density_matrix(np.exp(1j * alpha) * psi)
print(f"psi = (1, 1+i)/sqrt 3; rho_00 = {rho[0, 0].real:.6f}, rho_11 = {rho[1, 1].real:.6f}, "
      f"rho_01 = {rho[0, 1].real:.6f} {rho[0, 1].imag:+.6f}i")
print(f"multiply psi by exp(0.7i): max |rho' - rho| {tiny(np.max(np.abs(rho_phase - rho)))}")
for name, s in zip("xyz", aqm.PAULI):
    print(f"  <sigma_{name}>: <psi|s|psi> = {aqm.expectation(s, psi).real:+.6f}, "
          f"Tr(rho s) = {aqm.expectation(s, rho).real:+.6f}")
CHECK(np.allclose(rho, rho_phase, atol=1e-15), "global phase drops out")
CHECK(np.allclose(rho, np.array([[1, 1 - 1j], [1 + 1j, 2]]) / 3, atol=1e-15), "rho by hand")
for s, want in zip(aqm.PAULI, (2 / 3, 2 / 3, -1 / 3)):
    CHECK_CLOSE(aqm.expectation(s, psi).real, want, 1e-15, "<sigma> from the vector")
    CHECK_CLOSE(aqm.expectation(s, rho).real, want, 1e-15, "<sigma> from rho")

example("1.2", "An ensemble average two ways")
probs = [0.5, 0.3, 0.2]
members = [ZERO, PLUS, PLUS_I]
rho2 = aqm.ensemble_density_matrix(probs, members)
print("ensemble {|0>: 0.5, |+>: 0.3, |+i>: 0.2}")
print(f"rho = [[{rho2[0, 0].real:.6f}, {rho2[0, 1].real:.6f}{rho2[0, 1].imag:+.6f}i], "
      f"[{rho2[1, 0].real:.6f}{rho2[1, 0].imag:+.6f}i, {rho2[1, 1].real:.6f}]]")
for name, s, want in zip("xyz", aqm.PAULI, (0.3, 0.2, 0.5)):
    avg = sum(p * aqm.expectation(s, m).real for p, m in zip(probs, members))
    tr = aqm.expectation(s, rho2).real
    print(f"  <sigma_{name}>: sum_k p_k <psi_k|s|psi_k> = {avg:.6f}, Tr(rho s) = {tr:.6f}")
    CHECK_CLOSE(avg, want, 1e-15, "ensemble average by hand")
    CHECK_CLOSE(tr, want, 1e-15, "trace rule")
CHECK(np.allclose(rho2, [[0.75, 0.15 - 0.1j], [0.15 + 0.1j, 0.25]], atol=1e-15), "rho of Example 1.2")

example("1.3", "Which matrices are states?")
cands = [("Example 1.2", rho2),
         ("[[0.5, 0.6], [0.6, 0.5]]", np.array([[0.5, 0.6], [0.6, 0.5]], complex)),
         ("[[0.5, 0.5], [-0.5, 0.5]]", np.array([[0.5, 0.5], [-0.5, 0.5]], complex)),
         ("diag(0.6, 0.5)", np.diag([0.6, 0.5]).astype(complex))]
print("candidate                    Hermitian  trace     min eigenvalue  state?")
results = []
for name, m in cands:
    herm = np.allclose(m, m.conj().T)
    lam = np.linalg.eigvals(m)
    lmin = float(np.min(np.real(lam)))
    ok = aqm.is_density_matrix(m)
    results.append((herm, ok, lmin))
    print(f"  {name:26s} {str(herm):9s}  {np.trace(m).real:.6f}  {lmin:+.6f}       {ok}")
CHECK(results[0][1] and not results[1][1] and not results[2][1] and not results[3][1],
      "only Example 1.2's matrix is a state")
CHECK_CLOSE(results[1][2], -0.1, 1e-14, "eigenvalues 0.5 +- 0.6")
CHECK(not results[2][0], "[[0.5, 0.5], [-0.5, 0.5]] is not Hermitian")
print(f"pure test rho^2 = rho: Example 1.1 max |rho^2 - rho| {tiny(np.max(np.abs(rho @ rho - rho)))}, "
      f"Example 1.2 max |rho^2 - rho| = {np.max(np.abs(rho2 @ rho2 - rho2)):.6f}")
CHECK(np.allclose(rho @ rho, rho, atol=1e-15), "Example 1.1 is pure")
# (rho^2 - rho)_00 = 0.75^2 + |0.15-0.1i|^2 - 0.75 = -0.155 for Example 1.2
CHECK_CLOSE(np.max(np.abs(rho2 @ rho2 - rho2)), 0.155, 1e-14, "Example 1.2 is mixed")

example("1.4", "Purity from pure to maximally mixed")
rng = np.random.default_rng(1)
for d in (2, 3, 4):
    pm = aqm.purity(np.eye(d) / d)
    print(f"  I/{d}: purity {pm:.6f}  (1/d = {1 / d:.6f})")
    CHECK_CLOSE(pm, 1 / d, 1e-15, "purity of I/d")
v = rng.normal(size=4) + 1j * rng.normal(size=4)
rho_pure = aqm.pure_density_matrix(v)
g = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4))
rho_mix = g @ g.conj().T
rho_mix /= np.trace(rho_mix).real
for name, m in (("random pure state, d = 4", rho_pure), ("random mixed state, d = 4", rho_mix)):
    lam = np.linalg.eigvalsh(m)
    print(f"  {name}: Tr rho^2 = {aqm.purity(m):.6f}, sum lambda^2 = {np.sum(lam**2):.6f}, "
          f"sum |rho_ij|^2 = {np.sum(np.abs(m)**2):.6f}")
    CHECK_CLOSE(aqm.purity(m), np.sum(lam**2), 1e-13, "purity = sum of squared eigenvalues")
    CHECK_CLOSE(aqm.purity(m), np.sum(np.abs(m)**2), 1e-13, "purity = Frobenius norm squared")
CHECK_CLOSE(aqm.purity(rho_pure), 1.0, 1e-14, "pure state has purity 1")
CHECK(0.25 < aqm.purity(rho_mix) < 1, "mixed purity between 1/d and 1")

example("1.5", "Von Neumann entropy in nats and bits")
for d in (2, 3, 4):
    s = aqm.von_neumann_entropy(np.eye(d) / d)
    print(f"  I/{d}: S = {s:.6f} nats = {aqm.von_neumann_entropy(np.eye(d) / d, base=2):.6f} bits  (ln d = {math.log(d):.6f})")
    CHECK_CLOSE(s, math.log(d), 1e-13, "S(I/d) = ln d")
    CHECK_CLOSE(aqm.von_neumann_entropy(np.eye(d) / d, base=2), math.log2(d), 1e-13, "S in bits = log2 d")
s91 = aqm.von_neumann_entropy(np.diag([0.9, 0.1]))
print(f"  diag(0.9, 0.1): S = {s91:.6f} nats = {aqm.von_neumann_entropy(np.diag([0.9, 0.1]), base=2):.6f} bits")
CHECK_CLOSE(s91, entropy_of([0.9, 0.1]), 1e-14, "S(diag(0.9, 0.1))")
CHECK_CLOSE(s91, 0.325083, 1e-6, "S(diag(0.9, 0.1)) = 0.325083")
CHECK_CLOSE(entropy_of([0.9, 0.1], 2), 0.468996, 1e-6, "0.468996 bits")
print(f"  pure state of Example 1.1: S = {abs(aqm.von_neumann_entropy(rho)):.6f}")
CHECK(abs(aqm.von_neumann_entropy(rho)) < 1e-12, "pure state has S = 0")
# unitary invariance
u4 = random_unitary(4, np.random.default_rng(2))
CHECK_CLOSE(aqm.von_neumann_entropy(u4 @ rho_mix @ u4.conj().T), aqm.von_neumann_entropy(rho_mix), 1e-12,
            "entropy is unitarily invariant")

example("1.6", "A qubit with Bloch vector (0.3, 0, 0.4)")
r = np.array([0.3, 0.0, 0.4])
rq = aqm.density_from_bloch(r)
lam = np.sort(np.linalg.eigvalsh(rq))[::-1]
print(f"|r| = {np.linalg.norm(r):.6f}, purity {aqm.purity(rq):.6f} = (1 + |r|^2)/2 = {(1 + r @ r) / 2:.6f}")
print(f"eigenvalues {fmt(lam)}, S = {aqm.von_neumann_entropy(rq):.7f} nats = "
      f"{aqm.von_neumann_entropy(rq, base=2):.7f} bits")
print(f"Bloch vector recovered: {fmt(aqm.bloch_vector(rq))}")
CHECK_CLOSE(aqm.purity(rq), 0.625, 1e-14, "purity 0.625")
CHECK(np.allclose(lam, [0.75, 0.25], atol=1e-14), "eigenvalues (1 +- 0.5)/2")
CHECK_CLOSE(aqm.von_neumann_entropy(rq), entropy_of([0.75, 0.25]), 1e-13, "S from eigenvalues")
CHECK_CLOSE(entropy_of([0.75, 0.25]), 0.5623351, 5e-8, "S = 0.5623351")
CHECK_CLOSE(entropy_of([0.75, 0.25], 2), 0.8112781, 5e-8, "S = 0.8112781 bits")
CHECK(np.allclose(aqm.bloch_vector(rq), r, atol=1e-15), "Bloch vector recovered")

example("1.7", "Mixtures lie on chords")
print("  w    r = (1-w) z + w x          |r|        purity     eigenvalues")
for w in (0.0, 0.25, 0.5, 0.75, 1.0):
    m = aqm.ensemble_density_matrix([1 - w, w], [ZERO, PLUS])
    rv = aqm.bloch_vector(m)
    ev = np.sort(np.linalg.eigvalsh(m))[::-1]
    print(f"  {w:.2f} ({rv[0]:.6f}, {rv[1]:.6f}, {rv[2]:.6f})  {np.linalg.norm(rv):.6f}   "
          f"{aqm.purity(m):.6f}   {fmt(ev)}")
    CHECK(np.allclose(rv, [w, 0, 1 - w], atol=1e-15), "Bloch vector is linear in the weights")
    rn = math.hypot(w, 1 - w)
    CHECK_CLOSE(aqm.purity(m), (1 + rn**2) / 2, 1e-14, "purity (1 + |r|^2)/2")
    CHECK(np.allclose(ev, [(1 + rn) / 2, (1 - rn) / 2], atol=1e-14), "eigenvalues (1 +- |r|)/2")
CHECK_CLOSE((1 + 1 / math.sqrt(2)) / 2, 0.853553, 1e-6, "0.853553")

# ============================================================================
# 1.2 Mixtures and ensembles
# ============================================================================
example("1.8", "A mixture against a superposition")
mix = aqm.ensemble_density_matrix([0.5, 0.5], [ZERO, ONE])
sup = aqm.pure_density_matrix(PLUS)
print("                     <sigma_z>   P(+z)      <sigma_x>   P(+x)      rho_01     purity")
for name, m in (("mixture |0>,|1>", mix), ("superposition |+>", sup)):
    sz = aqm.expectation(aqm.SIGMA_Z, m).real
    sx = aqm.expectation(aqm.SIGMA_X, m).real
    print(f"  {name:18s} {sz:+.6f}   {(1 + sz) / 2:.6f}   {sx:+.6f}   {(1 + sx) / 2:.6f}   "
          f"{m[0, 1].real:.6f}   {aqm.purity(m):.6f}")
CHECK(abs(aqm.expectation(aqm.SIGMA_X, mix)) < 1e-15, "mixture <sigma_x> = 0")
CHECK_CLOSE(aqm.expectation(aqm.SIGMA_X, sup).real, 1.0, 1e-15, "superposition <sigma_x> = 1")
CHECK(abs(aqm.expectation(aqm.SIGMA_Z, sup)) < 1e-15 and abs(aqm.expectation(aqm.SIGMA_Z, mix)) < 1e-15,
      "both <sigma_z> = 0")
CHECK_CLOSE(sup[0, 1].real, 0.5, 1e-15, "coherence 1/2")

example("1.9", "Dephasing shrinks the coherence")
print("  lambda   rho_01     <sigma_x>   purity     S (nats)")
for lam_ in (1.0, 0.6, 0.2, 0.0):
    m = sup.copy()
    m[0, 1] *= lam_
    m[1, 0] *= lam_
    sx = aqm.expectation(aqm.SIGMA_X, m).real
    s = aqm.von_neumann_entropy(m)
    print(f"  {lam_:.1f}      {m[0, 1].real:.6f}   {sx:.6f}    {aqm.purity(m):.6f}   {cz(s):.6f}")
    CHECK_CLOSE(sx, lam_, 1e-15, "<sigma_x> = lambda")
    CHECK_CLOSE(aqm.purity(m), (1 + lam_**2) / 2, 1e-15, "purity (1 + lambda^2)/2")
    CHECK_CLOSE(s, entropy_of([(1 + lam_) / 2, (1 - lam_) / 2]), 1e-13, "entropy of (1 +- lambda)/2")
CHECK_CLOSE(entropy_of([0.8, 0.2]), 0.500402, 1e-6, "0.500402")
CHECK_CLOSE(entropy_of([0.6, 0.4]), 0.673012, 1e-6, "0.673012")

example("1.10", "Two ensembles, one density operator")
a = math.sqrt(3) / 2 * ZERO + 0.5 * ONE
b = math.sqrt(3) / 2 * ZERO - 0.5 * ONE
rho_e1 = aqm.ensemble_density_matrix([0.75, 0.25], [ZERO, ONE])
rho_e2 = aqm.ensemble_density_matrix([0.5, 0.5], [a, b])
ra, rb = aqm.bloch_vector(aqm.pure_density_matrix(a)), aqm.bloch_vector(aqm.pure_density_matrix(b))
print(f"<a|b> = {np.vdot(a, b).real:.6f}; cross terms <0|.|1> of |a><a| and |b><b|: "
      f"{np.outer(a, a.conj())[0, 1].real:+.6f}, {np.outer(b, b.conj())[0, 1].real:+.6f}")
print(f"Bloch vectors: |a> {fmt(ra)}, |b> {fmt(rb)}, mixture {fmt(aqm.bloch_vector(rho_e2))}")
print(f"ensemble 1 rho = diag{fmt(np.real(np.diag(rho_e1)))}, ensemble 2 rho = diag{fmt(np.real(np.diag(rho_e2)))}, "
      f"max |rho1 - rho2| {tiny(np.max(np.abs(rho_e1 - rho_e2)))}")
CHECK_CLOSE(np.vdot(a, b).real, 0.5, 1e-15, "<a|b> = 3/4 - 1/4")
CHECK_CLOSE(np.outer(a, a.conj())[0, 1].real, math.sqrt(3) / 4, 1e-15, "cross term sqrt3/4")
CHECK_CLOSE(np.outer(b, b.conj())[0, 1].real, -math.sqrt(3) / 4, 1e-15, "cross term -sqrt3/4")
CHECK(np.allclose(rho_e1, rho_e2, atol=1e-15) and np.allclose(rho_e1, np.diag([0.75, 0.25]), atol=1e-15),
      "both ensembles give diag(3/4, 1/4)")
CHECK(np.allclose(ra, [math.sqrt(3) / 2, 0, 0.5], atol=1e-15), "Bloch vector of |a>")

example("1.11", "Hughston-Jozsa-Wootters: ensembles from a unitary")
vecs = np.array([math.sqrt(0.75) * ZERO, math.sqrt(0.25) * ONE])          # rows: sqrt(p_i)|psi_i>
mapped = HAD @ vecs                                                          # rows: sum_i u_ji sqrt(p_i)|psi_i>
q = np.sum(np.abs(mapped)**2, axis=1)
print(f"Hadamard: weights q = {fmt(q)}, states {fmt((mapped[0] / math.sqrt(q[0])).real)} and "
      f"{fmt((mapped[1] / math.sqrt(q[1])).real)}")
CHECK(np.allclose(q, [0.5, 0.5], atol=1e-15), "Hadamard gives weights 1/2")
CHECK(np.allclose(mapped[0] / math.sqrt(q[0]), a, atol=1e-15) and np.allclose(mapped[1] / math.sqrt(q[1]), b, atol=1e-15),
      "Hadamard gives |a>, |b>")
omega = np.exp(2j * np.pi / 3)
dft = np.array([[omega**(i * j) for i in range(3)] for j in range(3)]) / math.sqrt(3)
vecs3 = np.vstack([vecs, np.zeros(2)])
mapped3 = dft @ vecs3
q3 = np.sum(np.abs(mapped3)**2, axis=1)
states3 = [mapped3[j] / math.sqrt(q3[j]) for j in range(3)]
rho3 = aqm.ensemble_density_matrix(q3, states3)
print(f"3x3 Fourier matrix: weights q = {fmt(q3)}")
for j, s in enumerate(states3):
    rv = aqm.bloch_vector(aqm.pure_density_matrix(s))
    az = math.degrees(math.atan2(rv[1], rv[0])) % 360
    print(f"  phi_{j}: Bloch vector {fmt(rv)}, azimuth {az:.1f} deg")
    CHECK_CLOSE(rv[2], 0.5, 1e-14, "z = 1/2")
    CHECK_CLOSE(math.hypot(rv[0], rv[1]), math.sqrt(3) / 2, 1e-14, "radius sqrt3/2")
    CHECK_CLOSE(az, 120 * j, 1e-9, "azimuth 120 j")
print(f"three-member ensemble: max |rho - diag(3/4, 1/4)| {tiny(np.max(np.abs(rho3 - np.diag([0.75, 0.25]))))}")
CHECK(np.allclose(q3, 1 / 3, atol=1e-15), "weights 1/3")
CHECK(np.allclose(rho3, np.diag([0.75, 0.25]), atol=1e-15), "three-member ensemble gives the same rho")

example("1.12", "No measurement tells the ensembles apart")
rng = np.random.default_rng(3)
ens = [([0.75, 0.25], [ZERO, ONE]), ([0.5, 0.5], [a, b]), (list(q3), states3)]
worst = 0.0
for _ in range(1000):
    A = random_hermitian(2, rng)
    vals = [sum(p * aqm.expectation(A, s).real for p, s in zip(pp, ss)) for pp, ss in ens]
    worst = max(worst, max(vals) - min(vals))
print(f"1000 random observables, ensemble averages sum_k p_k <psi_k|A|psi_k>: "
      f"largest spread between the three ensembles {tiny(worst)}")
povm_r = [np.outer(v, v.conj()) for v in (random_unitary(2, rng))]
pr = [aqm.povm_probabilities(povm_r, aqm.ensemble_density_matrix(pp, ss)) for pp, ss in ens]
print(f"a random orthonormal-basis measurement: probabilities {fmt(pr[0])}, {fmt(pr[1])}, {fmt(pr[2])}")
CHECK(worst < 1e-13, "ensembles agree on every observable")
CHECK(np.allclose(pr[0], pr[1], atol=1e-14) and np.allclose(pr[0], pr[2], atol=1e-14), "same probabilities")
CHECK_CLOSE(sum(pr[0]), 1.0, 1e-14, "probabilities sum to 1")

# ============================================================================
# 1.3 Composite systems
# ============================================================================
example("1.13", "The partial trace by its defining property")
rng = np.random.default_rng(4)
g = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
rho_ab = g @ g.conj().T
rho_ab /= np.trace(rho_ab).real
rho_a = aqm.partial_trace(rho_ab, [2, 3], keep=[0])
rho_b = aqm.partial_trace(rho_ab, [2, 3], keep=[1])
by_hand = np.zeros((2, 2), complex)
for i in range(2):
    for j in range(2):
        by_hand[i, j] = sum(rho_ab[3 * i + k, 3 * j + k] for k in range(3))
worst = 0.0
for _ in range(100):
    X = random_hermitian(2, rng)
    worst = max(worst, abs(np.trace(rho_a @ X) - np.trace(rho_ab @ np.kron(X, np.eye(3)))))
print(f"random state on C^2 x C^3: rho_A is {rho_a.shape[0]}x{rho_a.shape[1]} with trace {np.trace(rho_a).real:.6f}, "
      f"rho_B is {rho_b.shape[0]}x{rho_b.shape[1]} with trace {np.trace(rho_b).real:.6f}")
print(f"  |partial_trace - index sum sum_k rho_(ik),(jk)| {tiny(np.max(np.abs(rho_a - by_hand)))}")
print(f"  100 random X: max |Tr(rho_A X) - Tr(rho (X x I))| {tiny(worst)}")
print(f"  both reduced states are density matrices: {aqm.is_density_matrix(rho_a) and aqm.is_density_matrix(rho_b)}")
CHECK(np.allclose(rho_a, by_hand, atol=1e-15), "index formula")
CHECK(worst < 1e-14, "defining property")
CHECK(aqm.is_density_matrix(rho_a) and aqm.is_density_matrix(rho_b), "reduced states are states")

example("1.14", "The singlet: a pure whole with mixed parts")
psi_s = aqm.two_qubit_singlet()
rho_s = aqm.pure_density_matrix(psi_s)
ra_s = aqm.partial_trace(rho_s, [2, 2], keep=[0])
rb_s = aqm.partial_trace(rho_s, [2, 2], keep=[1])
s_s, _, _ = aqm.schmidt_decomposition(psi_s, (2, 2))
print(f"singlet: Tr rho^2 = {aqm.purity(rho_s):.6f}, S(rho) = {abs(aqm.von_neumann_entropy(rho_s)):.6f}")
print(f"  rho_A = diag{fmt(np.real(np.diag(ra_s)))}, off-diagonal |.| {tiny(abs(ra_s[0, 1]))}; "
      f"rho_B = diag{fmt(np.real(np.diag(rb_s)))}")
print(f"  reduced purity {aqm.purity(ra_s):.6f}, S(rho_A) = {aqm.von_neumann_entropy(ra_s):.6f} nats = "
      f"{aqm.von_neumann_entropy(ra_s, base=2):.6f} bit")
print(f"  Schmidt coefficients {fmt(s_s, 8)}")
CHECK(np.allclose(ra_s, np.eye(2) / 2, atol=1e-15) and np.allclose(rb_s, np.eye(2) / 2, atol=1e-15), "halves are I/2")
CHECK_CLOSE(aqm.purity(rho_s), 1.0, 1e-15, "singlet is pure")
CHECK_CLOSE(aqm.von_neumann_entropy(ra_s), LN2, 1e-12, "S = ln 2")
CHECK_CLOSE(aqm.von_neumann_entropy(ra_s, base=2), 1.0, 1e-12, "one bit")
CHECK(np.allclose(s_s, [1 / math.sqrt(2)] * 2, atol=1e-14), "Schmidt 1/sqrt 2")

example("1.15", "What Bob does cannot change Alice's state")
th = math.pi / 8
psi_t = np.array([math.cos(th), 0, 0, math.sin(th)], complex)
rho_t = aqm.pure_density_matrix(psi_t)
ra0 = aqm.partial_trace(rho_t, [2, 2], keep=[0])
ub = random_unitary(2, np.random.default_rng(5))
ra_u = aqm.partial_trace(aqm.kron(np.eye(2), ub) @ rho_t @ aqm.kron(np.eye(2), ub).conj().T, [2, 2], keep=[0])
print(f"cos(pi/8)|00> + sin(pi/8)|11>: rho_A = diag{fmt(np.real(np.diag(ra0)))}, Bloch z = {aqm.bloch_vector(ra0)[2]:.6f}")
print(f"  after a random unitary on B: max |change of rho_A| {tiny(np.max(np.abs(ra_u - ra0)))}")
minus = (ZERO - ONE) / math.sqrt(2)
avg = np.zeros((2, 2), complex)
for name, bvec in (("+", PLUS), ("-", minus)):
    proj = aqm.kron(np.eye(2), np.outer(bvec, bvec.conj()))
    pb = np.trace(proj @ rho_t).real
    cond = aqm.partial_trace(proj @ rho_t @ proj, [2, 2], keep=[0]) / pb
    avg += pb * cond
    print(f"  Bob measures sigma_x, outcome {name}: probability {pb:.6f}, Alice's state Bloch vector "
          f"{fmt(aqm.bloch_vector(cond))}, purity {aqm.purity(cond):.6f}")
    CHECK_CLOSE(pb, 0.5, 1e-15, "Bob's outcome probability 1/2")
    CHECK_CLOSE(aqm.purity(cond), 1.0, 1e-14, "conditional state is pure")
    CHECK_CLOSE(aqm.bloch_vector(cond)[0], (1 if name == "+" else -1) * math.sin(2 * th), 1e-14, "x = +-sin 2theta")
print(f"  averaged over Bob's outcomes: max |rho_A - before| {tiny(np.max(np.abs(avg - ra0)))}")
CHECK(np.allclose(ra0, np.diag([math.cos(th)**2, math.sin(th)**2]), atol=1e-15), "rho_A = diag(cos^2, sin^2)")
CHECK_CLOSE(aqm.bloch_vector(ra0)[2], math.cos(2 * th), 1e-15, "z = cos 2theta")
CHECK(np.allclose(ra_u, ra0, atol=1e-15), "local unitary leaves rho_A")
CHECK(np.allclose(avg, ra0, atol=1e-15), "nonselective measurement leaves rho_A")

example("1.16", "The golden-ratio state (|00> + |01> + |10>)/sqrt 3")
psi3 = np.array([1, 1, 1, 0], complex) / math.sqrt(3)
s3, _, _ = aqm.schmidt_decomposition(psi3, (2, 2))
phi = (1 + math.sqrt(5)) / 2
ra3 = aqm.partial_trace(aqm.pure_density_matrix(psi3), [2, 2], keep=[0])
e3 = aqm.entanglement_entropy(psi3, (2, 2))
print(f"rho_A = c c^dag = [[{ra3[0, 0].real:.6f}, {ra3[0, 1].real:.6f}], [{ra3[1, 0].real:.6f}, {ra3[1, 1].real:.6f}]]")
print(f"Schmidt coefficients {fmt(s3, 7)}; phi/sqrt 3 = {phi / math.sqrt(3):.7f}, 1/(phi sqrt 3) = {1 / (phi * math.sqrt(3)):.7f}")
print(f"lambda = s^2 = {fmt(s3**2, 7)}; (3 +- sqrt 5)/6 = {(3 + math.sqrt(5)) / 6:.7f}, {(3 - math.sqrt(5)) / 6:.7f}")
print(f"S_E = {e3:.7f} nats = {aqm.entanglement_entropy(psi3, (2, 2), base=2):.7f} bit; "
      f"S(rho_A) = {aqm.von_neumann_entropy(ra3):.7f} nats")
CHECK(np.allclose(ra3, np.array([[2, 1], [1, 1]]) / 3, atol=1e-15), "rho_A = [[2,1],[1,1]]/3")
CHECK_CLOSE(s3[0], phi / math.sqrt(3), 1e-14, "s1 = phi/sqrt3")
CHECK_CLOSE(s3[1], 1 / (phi * math.sqrt(3)), 1e-14, "s2 = 1/(phi sqrt3)")
CHECK_CLOSE(s3[0]**2, phi**2 / 3, 1e-14, "lambda1 = phi^2/3")
CHECK_CLOSE(e3, entropy_of([(3 + math.sqrt(5)) / 6, (3 - math.sqrt(5)) / 6]), 1e-13, "S_E closed form")
CHECK_CLOSE(e3, 0.3812641, 5e-8, "S_E = 0.3812641")
CHECK_CLOSE(aqm.von_neumann_entropy(ra3), e3, 1e-13, "S(rho_A) = S_E")

example("1.17", "Entanglement entropy from product to Bell state")
print("  theta      s_1        s_2        S_E (bits)")
for k in range(5):
    t = k * math.pi / 16
    vec = np.array([math.cos(t), 0, 0, math.sin(t)])
    s, _, _ = aqm.schmidt_decomposition(vec, (2, 2))
    se = aqm.entanglement_entropy(vec, (2, 2), base=2)
    print(f"  {k}pi/16    {s[0]:.6f}   {cz(s[1]):.6f}   {cz(se):.6f}")
    CHECK_CLOSE(se, entropy_of([math.cos(t)**2, math.sin(t)**2], 2), 1e-13, "S_E = H2(cos^2 theta)")
CHECK_CLOSE(entropy_of([math.cos(math.pi / 8)**2, math.sin(math.pi / 8)**2], 2), 0.600876, 1e-6, "0.600876 at pi/8")
rng = np.random.default_rng(6)
n_samp = 20000
vs = rng.normal(size=(n_samp, 4)) + 1j * rng.normal(size=(n_samp, 4))
se_rand = np.array([aqm.entanglement_entropy(v / np.linalg.norm(v), (2, 2)) for v in vs])
mean, sem = se_rand.mean(), se_rand.std() / math.sqrt(n_samp)
page = 1 / 3 + 1 / 4 - 1 / 4
print(f"  {n_samp} random two-qubit states (seed 6): mean S_E = {mean:.4f} +- {sem:.4f} nats; "
      f"Page's formula 1/3 + 1/4 - 1/4 = {page:.4f}")
print(f"  fraction with S_E < 0.01 nats: {np.mean(se_rand < 0.01):.4f}")
CHECK(abs(mean - 1 / 3) < 4 * sem, "Page average 1/3 nat within 4 standard errors")
CHECK(np.mean(se_rand < 0.01) < 0.02, "random states are almost never nearly products")

example("1.18", "The Werner state and the Peres test")
print("  p        purity     eigenvalues of rho_W           min eigenvalue of rho_W^T_B")
for p in (0.0, 0.25, 1 / 3, 0.5, 1.0):
    w = aqm.werner_state(p)
    ev = np.linalg.eigvalsh(w)
    pt = np.min(np.linalg.eigvalsh(aqm.partial_transpose(w, (2, 2))))
    print(f"  {p:.6f} {aqm.purity(w):.6f}   {fmt(np.sort(ev)[::-1])}   {cz(pt):+.6f}")
    CHECK_CLOSE(aqm.purity(w), (1 + 3 * p * p) / 4, 1e-14, "purity (1 + 3p^2)/4")
    CHECK(np.allclose(np.sort(ev), sorted([(1 + 3 * p) / 4] + [(1 - p) / 4] * 3), atol=1e-14), "spectrum")
    CHECK_CLOSE(pt, min((1 - 3 * p) / 4, (1 + p) / 4), 1e-14, "min PT eigenvalue")
w5 = aqm.werner_state(0.5)
pt5 = np.linalg.eigvalsh(aqm.partial_transpose(w5, (2, 2)))
print(f"  p = 1/2: rho_W^T_B eigenvalues {fmt(np.sort(pt5))}")
edge = [np.min(np.linalg.eigvalsh(aqm.partial_transpose(aqm.werner_state(p), (2, 2))))
        for p in (1 / 3 - 1e-6, 1 / 3 + 1e-6)]
print(f"  at p = 1/3 - 1e-6 the minimum is {edge[0]:+.2e}, at p = 1/3 + 1e-6 it is {edge[1]:+.2e}")
CHECK_CLOSE(aqm.purity(w5), 0.4375, 1e-14, "purity 0.4375")
CHECK(np.allclose(np.sort(pt5), [-0.125, 0.375, 0.375, 0.375], atol=1e-14), "PT spectrum at p = 1/2")
CHECK(edge[0] > 0 > edge[1], "sign change at p = 1/3")
CHECK(all(aqm.is_density_matrix(aqm.werner_state(p)) for p in (0.0, 0.5, 1.0)), "Werner states are states")

example("1.19", "Purifying a mixed state")
for name, m in (("diag(3/4, 1/4)", np.diag([0.75, 0.25]).astype(complex)), ("Example 1.2", rho2)):
    big = aqm.purify(m)
    back = aqm.partial_trace(aqm.pure_density_matrix(big), [2, 2], keep=[0])
    print(f"  {name}: |Psi| = {np.linalg.norm(big):.6f}, max |Tr_R |Psi><Psi| - rho| {tiny(np.max(np.abs(back - m)))}, "
          f"S_E(Psi) = {aqm.entanglement_entropy(big, (2, 2)):.7f}, S(rho) = {aqm.von_neumann_entropy(m):.7f} nats")
    CHECK(np.allclose(back, m, atol=1e-14), "purification traces back")
    CHECK_CLOSE(np.linalg.norm(big), 1.0, 1e-14, "purification is normalized")
    CHECK_CLOSE(aqm.entanglement_entropy(big, (2, 2)), aqm.von_neumann_entropy(m), 1e-12, "S_E = S(rho)")
r2n = math.sqrt(0.38)
CHECK_CLOSE(aqm.von_neumann_entropy(rho2), entropy_of([(1 + r2n) / 2, (1 - r2n) / 2]), 1e-13, "S of Example 1.2")

example("1.20", "Two purifications differ by a Hadamard on the ancilla")
p1 = math.sqrt(0.75) * np.kron(ZERO, ZERO) + 0.5 * np.kron(ONE, ONE)
p2 = (np.kron(a, ZERO) + np.kron(b, ONE)) / math.sqrt(2)
m1, m2 = p1.reshape(2, 2), p2.reshape(2, 2)          # rows: system, columns: ancilla
u_t = np.linalg.solve(m1, m2)                         # M2 = M1 U^T
u_anc = u_t.T
print(f"Psi_1 = sqrt(3/4)|00> + sqrt(1/4)|11>, Psi_2 = (|a>|0> + |b>|1>)/sqrt 2")
print(f"  both reduce to diag(3/4, 1/4): {np.allclose(aqm.partial_trace(aqm.pure_density_matrix(p1), [2, 2], [0]), aqm.partial_trace(aqm.pure_density_matrix(p2), [2, 2], [0]), atol=1e-15)}")
print(f"  ancilla unitary from M_2 = M_1 U^T: [[{u_anc[0, 0].real:.6f}, {u_anc[0, 1].real:.6f}], "
      f"[{u_anc[1, 0].real:.6f}, {u_anc[1, 1].real:.6f}]]")
print(f"  |(I x H) Psi_1 - Psi_2| {tiny(np.linalg.norm(aqm.kron(np.eye(2), HAD) @ p1 - p2))}")
CHECK(np.allclose(u_anc, HAD, atol=1e-15), "the ancilla unitary is the Hadamard")
CHECK(np.allclose(aqm.kron(np.eye(2), HAD) @ p1, p2, atol=1e-15), "(I x H) Psi1 = Psi2")

# ============================================================================
# 1.4 Measurement
# ============================================================================
example("1.21", "The trace rule is additive; its square is not")
rng = np.random.default_rng(7)
g = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
rho_q = g @ g.conj().T
rho_q /= np.trace(rho_q).real
dev_lin, sums_sq, lo, hi = 0.0, [], 1.0, 0.0
for _ in range(1000):
    basis = random_unitary(3, rng)
    mus = [np.real(basis[:, k].conj() @ rho_q @ basis[:, k]) for k in range(3)]
    dev_lin = max(dev_lin, abs(sum(mus) - 1))
    lo, hi = min(lo, min(mus)), max(hi, max(mus))
    sums_sq.append(sum(m * m for m in mus))
print(f"random qutrit rho, 1000 random orthonormal bases:")
print(f"  mu(P) = Tr(rho P): all values in [{lo:.4f}, {hi:.4f}], max |sum over basis - 1| {tiny(dev_lin)}")
print(f"  mu(P) = Tr(rho P)^2: sum over a basis ranges from {min(sums_sq):.4f} to {max(sums_sq):.4f}")
CHECK(dev_lin < 1e-14 and lo >= 0 and hi <= 1, "trace rule is a frame function")
CHECK(max(sums_sq) - min(sums_sq) > 0.1, "squared rule is not additive")
CHECK(min(sums_sq) >= 1 / 3 - 1e-12, "sum of squares >= 1/3 by Cauchy-Schwarz")

example("1.22", "A hidden-variable model of one qubit")
rng = np.random.default_rng(8)
n_hv = 200000
xy = rng.uniform(-1, 1, size=(3 * n_hv, 2))
xy = xy[np.sum(xy**2, axis=1) < 1][:n_hv]
lam_hv = np.column_stack([xy, np.sqrt(1 - np.sum(xy**2, axis=1))])    # density (1/pi) lambda.m about m = z
print(f"{n_hv} hidden variables lambda, density (lambda.m)/pi on the hemisphere about m = z (seed 8)")
print("  angle   frequency of +   quantum (1 + cos)/2   frequency of + for -n")
for deg in (0, 60, 90, 120, 180):
    t = math.radians(deg)
    n = np.array([math.sin(t), 0, math.cos(t)])
    plus_frac = np.mean(lam_hv @ n > 0)
    minus_frac = np.mean(lam_hv @ (-n) > 0)
    print(f"  {deg:3d}     {plus_frac:.4f}           {(1 + math.cos(t)) / 2:.4f}                {minus_frac:.4f}")
    CHECK(abs(plus_frac - (1 + math.cos(t)) / 2) < 4 * math.sqrt(0.25 / n_hv) + 1e-12, "model reproduces (1 + cos)/2")
    CHECK_CLOSE(plus_frac + minus_frac, 1.0, 1e-12, "outcomes for n and -n are complementary")
CHECK(n_hv == lam_hv.shape[0], "enough samples")

example("1.23", "The trine POVM")
povm = aqm.trine_povm()
trines = aqm.trine_states()
print(f"max |sum E_k - I| {tiny(np.max(np.abs(sum(povm) - np.eye(2))))}")
for k, e in enumerate(povm):
    ev = np.sort(np.linalg.eigvalsh(e))
    nk = aqm.bloch_vector(aqm.pure_density_matrix(trines[k]))
    print(f"  E_{k}: eigenvalues {fmt(ev)}, Bloch vector n_{k} = {fmt(nk)}, E^2 = E? {np.allclose(e @ e, e)}")
    CHECK(np.allclose(ev, [0, 2 / 3], atol=1e-15), "eigenvalues 0, 2/3")
    CHECK(not np.allclose(e @ e, e), "E_k is not a projector")
    tk = 2 * math.pi * k / 3
    CHECK(np.allclose(nk, [math.sin(tk), 0, math.cos(tk)], atol=1e-15), "n_k = (sin, 0, cos)")
p0 = aqm.povm_probabilities(povm, ZERO)
pmix = aqm.povm_probabilities(povm, np.eye(2) / 2)
print(f"input |0>: p = {fmt(p0)};  input I/2: p = {fmt(pmix)}")
CHECK(np.allclose(sum(povm), np.eye(2), atol=1e-14), "trine is complete")
CHECK(np.allclose(p0, [2 / 3, 1 / 6, 1 / 6], atol=1e-14), "p = (2/3, 1/6, 1/6)")
CHECK(np.allclose(pmix, [1 / 3] * 3, atol=1e-14), "I/2 gives 1/3 each")

example("1.24", "Three outcomes on the state |+>")
p5 = aqm.povm_probabilities(povm, PLUS)
thk = 2 * np.pi * np.arange(3) / 3
print(f"input |+> (r = x): p = {fmt(p5)};  (1 + sin theta_k)/3 = {fmt((1 + np.sin(thk)) / 3)}")
CHECK(np.allclose(p5, (1 + np.sin(thk)) / 3, atol=1e-14), "p_k = (1 + sin theta_k)/3")
CHECK(np.allclose(p5, [0.333333, 0.622008, 0.044658], atol=5e-7), "quoted values")
for name, rv in (("(0.3, 0, 0.4)", np.array([0.3, 0, 0.4])), ("(0, 0.8, 0)", np.array([0, 0.8, 0]))):
    pr_ = aqm.povm_probabilities(povm, aqm.density_from_bloch(rv))
    formula = np.array([(1 + rv @ np.array([math.sin(t), 0, math.cos(t)])) / 3 for t in thk])
    print(f"input r = {name}: p = {fmt(pr_)};  (1 + r.n_k)/3 = {fmt(formula)}")
    CHECK(np.allclose(pr_, formula, atol=1e-14), "p_k = (1 + r.n_k)/3")

example("1.25", "The anti-trine never fires on its own state")
anti = aqm.trine_povm(anti=True)
print("  p(outcome k | state j)   trine POVM                  anti-trine POVM")
for j, s in enumerate(trines):
    pt_ = aqm.povm_probabilities(povm, s)
    pa_ = aqm.povm_probabilities(anti, s)
    print(f"  state {j}:                {fmt(pt_)}    {fmt(pa_)}")
    want_t = np.full(3, 1 / 6)
    want_t[j] = 2 / 3
    want_a = np.full(3, 0.5)
    want_a[j] = 0.0
    CHECK(np.allclose(pt_, want_t, atol=1e-14), "trine 2/3 on the diagonal, 1/6 off")
    CHECK(np.allclose(pa_, want_a, atol=1e-14), "anti-trine 0 on the diagonal, 1/2 off")
CHECK(np.allclose(sum(anti), np.eye(2), atol=1e-14), "anti-trine is complete")

example("1.26", "Naimark dilation of the trine")
V = aqm.naimark_isometry(povm)
U = aqm.complete_to_unitary(V)
print(f"V is {V.shape[0]}x{V.shape[1]}: max |V^dag V - I| {tiny(np.max(np.abs(V.conj().T @ V - np.eye(2))))}; "
      f"U is {U.shape[0]}x{U.shape[1]}: max |U^dag U - I| {tiny(np.max(np.abs(U.conj().T @ U - np.eye(3))))}")
for k in range(3):
    row = V[k]
    ph = np.vdot(trines[k], row.conj())          # phase of <e_k| relative to sqrt(2/3)<psi_k|
    row = row / (ph / abs(ph))
    print(f"  row {k} of V (phase fixed): ({cz(row[0].real):+.6f}, {cz(row[1].real):+.6f}) = sqrt(2/3) <psi_{k}|")
    CHECK(np.allclose(row, math.sqrt(2 / 3) * trines[k].conj(), atol=1e-14), "row k = sqrt(2/3)<psi_k|")
for name, s in (("|0>", ZERO), ("|+>", PLUS)):
    p_povm = aqm.povm_probabilities(povm, s)
    p_proj = np.abs(U @ np.concatenate([s, [0]]))**2
    print(f"  input {name}: POVM {fmt(p_povm)}, projective on U(psi, 0) {fmt(p_proj)}")
    CHECK(np.allclose(p_povm, p_proj, atol=1e-14), "dilation reproduces the POVM")
CHECK(np.allclose(V.conj().T @ V, np.eye(2), atol=1e-14), "V is an isometry")
CHECK(np.allclose(U.conj().T @ U, np.eye(3), atol=1e-14), "U is unitary")
CHECK(np.allclose(U[:, :2], V, atol=1e-15), "U's first columns are V")

example("1.27", "How much a measurement learns about the trine")
priors = [1 / 3] * 3
i_tr = aqm.povm_mutual_information(priors, trines, povm)
i_an = aqm.povm_mutual_information(priors, trines, anti)
rho_bar = aqm.ensemble_density_matrix(priors, trines)
chi = aqm.von_neumann_entropy(rho_bar, base=2)
h_t = math.log2(3) - entropy_of([2 / 3, 1 / 6, 1 / 6], 2)
h_a = math.log2(3) - 1
print(f"average state: max |rho_bar - I/2| {tiny(np.max(np.abs(rho_bar - np.eye(2) / 2)))}, "
      f"Holevo chi = S(rho_bar) = {chi:.7f} bit")
print(f"  trine POVM:      I(X;Y) = {i_tr:.7f} bit;  log2 3 - H(2/3, 1/6, 1/6) = {h_t:.7f}")
print(f"  anti-trine POVM: I(X;Y) = {i_an:.7f} bit;  log2 3 - 1 = log2(3/2) = {h_a:.7f}")
best_proj, best_axis = 0.0, None
for th_deg in range(0, 181):
    for ph_deg in range(0, 180, 5):
        t, f = math.radians(th_deg), math.radians(ph_deg)
        mvec = [math.sin(t) * math.cos(f), math.sin(t) * math.sin(f), math.cos(t)]
        proj_m = aqm.density_from_bloch(mvec)
        val = aqm.povm_mutual_information(priors, trines, [proj_m, np.eye(2) - proj_m])
        if val > best_proj + 1e-12:
            best_proj, best_axis = val, (th_deg, ph_deg)
h14 = entropy_of([0.25, 0.75], 2)
print(f"  best projective measurement (axes on a 1 deg x 5 deg grid): I = {best_proj:.6f} bit, axis at polar angle "
      f"{best_axis[0]} deg (n_0);  1 - (2/3) h(1/4) = {1 - 2 / 3 * h14:.6f}")
CHECK_CLOSE(best_proj, 1 - 2 / 3 * h14, 1e-12, "best projective = 1 - (2/3) h(1/4)")
CHECK_CLOSE(1 - 2 / 3 * h14, 0.459148, 1e-6, "0.459148")
t, f = math.radians(best_axis[0]), math.radians(best_axis[1])
mbest = np.array([math.sin(t) * math.cos(f), math.sin(t) * math.sin(f), math.cos(t)])
CHECK(any(abs(abs(mbest @ np.array([math.sin(tk), 0, math.cos(tk)])) - 1) < 1e-12 for tk in thk),
      "optimal axis is one of +-n_k")
CHECK(best_proj < i_an, "projective measurement is worse than the anti-trine")
CHECK_CLOSE(i_tr, 1 / 3, 1e-12, "trine gives 1/3 bit")
CHECK_CLOSE(h_t, 1 / 3, 1e-14, "closed form 1/3")
CHECK_CLOSE(i_an, math.log2(1.5), 1e-12, "anti-trine log2(3/2)")
CHECK_CLOSE(i_an, 0.5849625, 5e-8, "0.5849625")
CHECK_CLOSE(chi, 1.0, 1e-12, "chi = 1 bit")

# ============================================================================
# Exercise answers (checked, not quoted)
# ============================================================================
print("\n--- Exercise answers")
# 1.2: [[0.7, 0.3i], [-0.3i, 0.3]]
m = np.array([[0.7, 0.3j], [-0.3j, 0.3]])
ev = np.sort(np.linalg.eigvalsh(m))[::-1]
print(f"1.2: eigenvalues {fmt(ev)}, purity {aqm.purity(m):.6f}")
CHECK(aqm.is_density_matrix(m), "ex1.2 is a state")
CHECK(np.allclose(ev, [(1 + math.sqrt(0.52)) / 2, (1 - math.sqrt(0.52)) / 2], atol=1e-14), "ex1.2 eigenvalues")
CHECK_CLOSE(ev[0], 0.860555, 1e-6, "ex1.2 0.860555")
CHECK_CLOSE(ev[1], 0.139445, 1e-6, "ex1.2 0.139445")
CHECK_CLOSE(aqm.purity(m), 0.76, 1e-14, "ex1.2 purity 0.76")
# 1.4: -ln purity <= S for Example 1.6
print(f"1.4: -ln 0.625 = {-math.log(0.625):.6f} <= S = {entropy_of([0.75, 0.25]):.6f}")
CHECK_CLOSE(-math.log(0.625), 0.470004, 1e-6, "ex1.4 0.470004")
CHECK(-math.log(0.625) <= entropy_of([0.75, 0.25]), "ex1.4 Renyi-2 below von Neumann")
# 1.5: |r| > 1
m = aqm.density_from_bloch([0.6, 0.6, 0.6])
print(f"1.5: |r| = {math.sqrt(1.08):.6f}, min eigenvalue {np.min(np.linalg.eigvalsh(m)):.6f}, state? {aqm.is_density_matrix(m)}")
CHECK_CLOSE(np.min(np.linalg.eigvalsh(m)), (1 - math.sqrt(1.08)) / 2, 1e-14, "ex1.5 min eigenvalue")
CHECK_CLOSE((1 - math.sqrt(1.08)) / 2, -0.019615, 1e-6, "ex1.5 -0.019615")
CHECK(not aqm.is_density_matrix(m), "ex1.5 not a state")
# 1.7: |rho_01|^2 <= rho_00 rho_11 for Example 1.2
print(f"1.7: |rho_01|^2 = {abs(rho2[0, 1])**2:.6f} <= rho_00 rho_11 = {(rho2[0, 0] * rho2[1, 1]).real:.6f}")
CHECK_CLOSE(abs(rho2[0, 1])**2, 0.0325, 1e-15, "ex1.7 0.0325")
CHECK_CLOSE((rho2[0, 0] * rho2[1, 1]).real, 0.1875, 1e-15, "ex1.7 0.1875")
# 1.9: equal-weight ensemble for r = (0.3, 0, 0.4)
e_plus = aqm.pure_density_matrix(np.linalg.eigh(aqm.density_from_bloch([0.3, 0.866025403784, 0.4]))[1][:, -1])
e_minus = aqm.pure_density_matrix(np.linalg.eigh(aqm.density_from_bloch([0.3, -0.866025403784, 0.4]))[1][:, -1])
mix13 = 0.5 * e_plus + 0.5 * e_minus
print(f"1.9: t = {math.sqrt(0.75):.6f}, endpoints |r +- t y| = {math.sqrt(0.09 + 0.75 + 0.16):.6f}, "
      f"mixture Bloch vector {fmt(aqm.bloch_vector(mix13))}")
CHECK_CLOSE(math.sqrt(0.75), 0.866025, 1e-6, "ex1.9 t")
CHECK(np.allclose(aqm.bloch_vector(mix13), [0.3, 0, 0.4], atol=1e-11), "ex1.9 mixture")
CHECK_CLOSE(aqm.purity(e_plus), 1.0, 1e-12, "ex1.9 endpoints pure")
# 1.10: four-member ensemble from the 4x4 Fourier matrix
f4 = np.array([[1j**(i * j) for i in range(4)] for j in range(4)]) / 2
mapped4 = f4 @ np.vstack([vecs, np.zeros((2, 2))])
q4 = np.sum(np.abs(mapped4)**2, axis=1)
st4 = [mapped4[j] / math.sqrt(q4[j]) for j in range(4)]
rho4 = aqm.ensemble_density_matrix(q4, st4)
az4 = [math.degrees(math.atan2(*aqm.bloch_vector(aqm.pure_density_matrix(s))[1::-1])) % 360 for s in st4]
print(f"1.10: weights {fmt(q4)}, azimuths {fmt(az4, 1)}, rho = diag(3/4, 1/4): {np.allclose(rho4, np.diag([0.75, 0.25]), atol=1e-15)}")
CHECK(np.allclose(q4, 0.25, atol=1e-15), "ex1.10 weights 1/4")
CHECK(np.allclose(az4, [0, 90, 180, 270], atol=1e-9), "ex1.10 azimuths")
CHECK(np.allclose(rho4, np.diag([0.75, 0.25]), atol=1e-15), "ex1.10 same rho")
# 1.12: cos theta|00> + sin theta|11> at pi/8
s16 = entropy_of([math.cos(math.pi / 8)**2, math.sin(math.pi / 8)**2])
print(f"1.12: lambda = {math.cos(math.pi / 8)**2:.6f}, {math.sin(math.pi / 8)**2:.6f}; S = {s16:.6f} nats = {s16 / LN2:.6f} bits")
CHECK_CLOSE(s16, aqm.von_neumann_entropy(ra0), 1e-13, "ex1.12 entropy")
CHECK_CLOSE(s16, 0.416496, 1e-6, "ex1.12 0.416496")
# 1.13: (|00> + |11> + |12>)/sqrt 3 on C^2 x C^3
v18 = np.zeros(6)
v18[0] = v18[4] = v18[5] = 1 / math.sqrt(3)
s18, _, _ = aqm.schmidt_decomposition(v18, (2, 3))
print(f"1.13: Schmidt coefficients {fmt(s18)}, S_E = {aqm.entanglement_entropy(v18, (2, 3)):.6f} nats")
CHECK(np.allclose(s18**2, [2 / 3, 1 / 3], atol=1e-14), "ex1.13 lambda = 2/3, 1/3")
CHECK_CLOSE(aqm.entanglement_entropy(v18, (2, 3)), entropy_of([2 / 3, 1 / 3]), 1e-13, "ex1.13 entropy")
CHECK_CLOSE(entropy_of([2 / 3, 1 / 3]), 0.636514, 1e-6, "ex1.13 0.636514")
# 1.14: Werner at p = 1/3
w3 = aqm.werner_state(1 / 3)
print(f"1.14: purity {aqm.purity(w3):.6f}, S = {aqm.von_neumann_entropy(w3):.6f} nats")
CHECK_CLOSE(aqm.purity(w3), 1 / 3, 1e-14, "ex1.14 purity 1/3")
CHECK_CLOSE(aqm.von_neumann_entropy(w3), 0.5 * LN2 + 0.5 * math.log(6), 1e-13, "ex1.14 entropy")
CHECK_CLOSE(aqm.von_neumann_entropy(w3), 1.242453, 1e-6, "ex1.14 1.242453")
# 1.15: purify I/2
big = np.array([1, 0, 0, 1]) / math.sqrt(2)
back = aqm.partial_trace(aqm.pure_density_matrix(big), [2, 2], [0])
big_mod = aqm.purify(np.eye(2) / 2)
print(f"1.15: (|00> + |11>)/sqrt 2 reduces to I/2: {np.allclose(back, np.eye(2) / 2, atol=1e-15)}, "
      f"S_E = {aqm.entanglement_entropy(big, (2, 2), base=2):.6f} bit; purify(I/2) Schmidt "
      f"{fmt(aqm.schmidt_decomposition(big_mod, (2, 2))[0])}")
CHECK(np.allclose(back, np.eye(2) / 2, atol=1e-15), "ex1.15 Bell state purifies I/2")
CHECK(np.allclose(aqm.schmidt_decomposition(big_mod, (2, 2))[0], [1 / math.sqrt(2)] * 2, atol=1e-14), "ex1.15 purify maximally entangled")
CHECK_CLOSE(aqm.entanglement_entropy(big, (2, 2), base=2), 1.0, 1e-12, "ex1.15 one bit")
# 1.16: ancilla state of Example 1.2's purification
big2 = aqm.purify(rho2)
rho_r = aqm.partial_trace(aqm.pure_density_matrix(big2), [2, 2], [1])
evr = np.sort(np.linalg.eigvalsh(rho_r))[::-1]
print(f"1.16: |r| = {r2n:.6f}, rho_R = diag{fmt(np.real(np.diag(rho_r)))}, eigenvalues {fmt(evr)}")
CHECK(np.allclose(evr, [(1 + r2n) / 2, (1 - r2n) / 2], atol=1e-14), "ex1.16 ancilla spectrum")
CHECK(np.allclose(rho_r, np.diag(np.diag(rho_r)), atol=1e-14), "ex1.16 ancilla state diagonal")
CHECK_CLOSE((1 + r2n) / 2, 0.808221, 1e-6, "ex1.16 0.808221")
# 1.19: tetrahedron POVM
tet = np.array([[0, 0, 1], [2 * math.sqrt(2) / 3, 0, -1 / 3],
                [-math.sqrt(2) / 3, math.sqrt(2 / 3), -1 / 3], [-math.sqrt(2) / 3, -math.sqrt(2 / 3), -1 / 3]])
tpovm = [0.5 * aqm.density_from_bloch(n) for n in tet]
pt0 = aqm.povm_probabilities(tpovm, ZERO)
vt = aqm.naimark_isometry(tpovm)
print(f"1.19: max |sum E_k - I| {tiny(np.max(np.abs(sum(tpovm) - np.eye(2))))}, p(|0>) = {fmt(pt0)}, V is {vt.shape[0]}x{vt.shape[1]}")
CHECK(np.allclose(sum(tpovm), np.eye(2), atol=1e-14), "ex1.19 complete")
CHECK(np.allclose(pt0, [0.5, 1 / 6, 1 / 6, 1 / 6], atol=1e-14), "ex1.19 probabilities")
CHECK(np.allclose(vt.conj().T @ vt, np.eye(2), atol=1e-14) and vt.shape == (4, 2), "ex1.19 isometry 4x2")
# 1.20: trine on |1>
p1_ = aqm.povm_probabilities(povm, ONE)
print(f"1.20: trine on |1>: {fmt(p1_)}")
CHECK(np.allclose(p1_, [0, 0.5, 0.5], atol=1e-14), "ex1.20 (0, 1/2, 1/2)")
# 1.22: Holevo chi of {|0>, |+>} equal weights
rbar = aqm.ensemble_density_matrix([0.5, 0.5], [ZERO, PLUS])
chi2 = aqm.von_neumann_entropy(rbar, base=2)
print(f"1.22: chi({{|0>, |+>}}) = {chi2:.6f} bit")
CHECK_CLOSE(chi2, entropy_of([(1 + 1 / math.sqrt(2)) / 2, (1 - 1 / math.sqrt(2)) / 2], 2), 1e-13, "ex1.22 chi")
CHECK_CLOSE(chi2, 0.600876, 1e-6, "ex1.22 0.600876")

# numbers stated in the running text
CHECK_CLOSE(aqm.purity(np.diag([2 / 3, 1 / 6, 1 / 6])), 0.5, 1e-15, "text: (2/3, 1/6, 1/6) has purity 1/2")
CHECK_CLOSE(aqm.purity(np.diag([0.5, 0.5, 0.0])), 0.5, 1e-15, "text: (1/2, 1/2, 0) has purity 1/2")
CHECK_CLOSE(aqm.von_neumann_entropy(np.diag([2 / 3, 1 / 6, 1 / 6])), 0.868, 5e-4, "text: entropy 0.868")
CHECK_CLOSE(aqm.von_neumann_entropy(np.diag([0.5, 0.5, 0.0])), 0.693, 5e-4, "text: entropy 0.693")
CHECK_CLOSE(-0.9 * math.log(0.9), 0.094824, 1e-6, "text: 0.094824")
CHECK_CLOSE(-0.1 * math.log(0.1), 0.230259, 1e-6, "text: 0.230259")
CHECK_CLOSE(-0.75 * math.log(0.75), 0.215762, 1e-6, "text: 0.215762")
CHECK_CLOSE(-0.25 * math.log(0.25), 0.346574, 1e-6, "text: 0.346574")
CHECK_CLOSE(math.sqrt(0.52), 0.721110, 1e-6, "text: sqrt 0.52")
CHECK_CLOSE(entropy_of([0.25, 0.75], 2), 0.811278, 1e-6, "text: h(1/4)")
CHECK_CLOSE(math.sqrt(0.25 / n_hv), 0.001, 2e-4, "text: sampling error about 0.001")
CHECK_CLOSE(i_an / i_tr, 1.75, 3e-3, "text: anti-trine learns about 75% more")
CHECK_CLOSE(math.degrees(math.acos(np.array([1, 0, 0]) @ np.array([math.sin(thk[1]), 0, math.cos(thk[1])]))), 30, 1e-9,
            "text: |+> is 30 deg from n_1")
CHECK_CLOSE(math.degrees(math.acos(np.array([1, 0, 0]) @ np.array([math.sin(thk[2]), 0, math.cos(thk[2])]))), 150, 1e-9,
            "text: |+> is 150 deg from n_2")
CHECK_CLOSE(np.linalg.det(rho2).real, 0.155, 1e-14, "text: det of Example 1.2's rho")
CHECK(np.allclose(rho2 @ rho2 - rho2, -np.linalg.det(rho2) * np.eye(2), atol=1e-15), "text: rho^2 - rho = -det(rho) I")

sys.exit(book_finish(1))
