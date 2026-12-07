"""Chapter 9 - Gauge Theories, Ghosts and BRST.

Prints the output quoted in book/09-gauge-theories.md and checks every number
the chapter states against an independent value: a closed form, a hand
computation, a second method, or an exact identity computed another way.
Natural units hbar = c = 1. Lie-algebra quantities are dimensionless; the toy
gauge models are zero-dimensional integrals; the ring lattice is in lattice
units.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qfd

import itertools
from scipy import integrate, optimize, special
from scipy.linalg import expm, expm_frechet, null_space


# ---------------------------------------------------------------------------
#  Helpers that the module does not have
# ---------------------------------------------------------------------------

def levi_civita3():
    eps = np.zeros((3, 3, 3))
    for (i, j, k), s in {(0, 1, 2): 1, (1, 2, 0): 1, (2, 0, 1): 1,
                         (0, 2, 1): -1, (2, 1, 0): -1, (1, 0, 2): -1}.items():
        eps[i, j, k] = s
    return eps


def to_matrix(vec, gens):
    """A = A^a T^a for a vector of components."""
    return np.einsum("a,aij->ij", vec, gens)


def components(mat, gens):
    """A^a = 2 Tr(A T^a) for generators with Tr(T^a T^b) = delta/2."""
    return np.array([2 * np.trace(mat @ t) for t in gens])


def tiny(x, bound):
    """'< bound' for a number known to be at rounding level."""
    return f"< {bound:.0e}" if abs(x) < bound else f"{x:.2e}"


def clean(x, tol=1e-9):
    """Print a rounding-level number as 0 (no platform-dependent '-0.000000')."""
    return 0.0 if abs(x) < tol else float(x)


def brst_ghost(f, g=1.0):
    """s c^a = -(g/2) f^{abc} c^b c^c as Grassmann elements (c^a = generator a)."""
    n = f.shape[0]
    c = [qfd.Grassmann.generator(a) for a in range(n)]
    out = []
    for a in range(n):
        e = qfd.Grassmann()
        for b in range(n):
            for d in range(n):
                if f[a, b, d] != 0:
                    e = e + c[b] * c[d] * (-g / 2 * f[a, b, d])
        out.append(e)
    return out


def apply_s(expr, s_gen):
    """An odd derivation s acting from the left on a Grassmann polynomial in the c^a:
    s(c^{i1} ... c^{ik}) = sum_j (-1)^(j-1) c^{i1} ... (s c^{ij}) ... c^{ik}."""
    out = qfd.Grassmann()
    for key, v in expr.terms.items():
        for j, i in enumerate(key):
            left, right = qfd.Grassmann({key[:j]: 1.0}), qfd.Grassmann({key[j + 1:]: 1.0})
            out = out + left * s_gen[i] * right * ((-1) ** j * v)
    return out


def max_coef(e):
    return max([abs(v) for v in e.terms.values()] + [0.0])


def ring_fp_matrix(w):
    """Faddeev-Popov matrix of lattice Landau gauge on a ring: the weighted
    Laplacian sum_x w_x (e_{x+1} - e_x)(e_{x+1} - e_x)^T with w_x = cos theta_x."""
    n = len(w)
    m = np.zeros((n, n))
    for x in range(n):
        e = np.zeros(n)
        e[(x + 1) % n] += 1
        e[x] -= 1
        m += w[x] * np.outer(e, e)
    return m


def ring_copies(n, phi):
    """All solutions of the lattice Landau gauge condition on a U(1) ring of n
    links with holonomy phi: sin theta_x equal on every link, so each angle is
    beta or pi - beta, with m links at pi - beta and sum = phi mod 2 pi.
    Returns (m, beta, multiplicity C(n, m)) for generic phi."""
    out = []
    for m in range(n + 1):
        if n == 2 * m:
            continue
        for k in range(-3 * n, 3 * n + 1):
            beta = (phi - m * math.pi + 2 * math.pi * k) / (n - 2 * m)
            if -math.pi / 2 < beta < math.pi / 2:
                out.append((m, beta, math.comb(n, m)))
    return out


def ring_copy_data(n, phi):
    rows = []
    for m, beta, mult in ring_copies(n, phi):
        w = np.array([-math.cos(beta)] * m + [math.cos(beta)] * (n - m))
        ev = np.linalg.eigvalsh(ring_fp_matrix(w))
        ev = ev[np.argsort(np.abs(ev))][1:]          # drop the global (constant) zero mode
        rows.append((m, beta, mult, float(np.prod(ev)), bool(np.all(ev > 0)), w))
    return rows


def ring_brute_force(n, phi, rng, starts=3000):
    """Count the stationary points of F(alpha) = sum cos(theta_x + alpha_{x+1} - alpha_x)
    by root-finding its gradient from random starts (alpha_0 = 0)."""
    th = np.full(n, phi / n)

    def grad(a):
        al = np.concatenate([[0.0], a])
        s = np.sin(th + np.roll(al, -1) - al)
        return (s - np.roll(s, 1))[1:]

    found = []
    for _ in range(starts):
        sol = optimize.root(grad, rng.uniform(-math.pi, math.pi, n - 1), tol=1e-13)
        if sol.success and np.max(np.abs(grad(sol.x))) < 1e-10:
            a = np.mod(sol.x + math.pi, 2 * math.pi) - math.pi
            if not any(np.max(np.abs(np.mod(a - b + math.pi, 2 * math.pi) - math.pi)) < 1e-6 for b in found):
                found.append(a)
    return len(found)


rng = np.random.default_rng(2026)
T3 = qfd.gell_mann_matrices() / 2
F3 = qfd.structure_constants(T3)
TA3 = qfd.adjoint_generators(F3)
METRIC = np.diag([1.0, -1.0, -1.0, -1.0])
mdot = lambda u, v: u @ METRIC @ v

# ---------------------------------------------------------------------------
#  9.1  Non-Abelian gauge invariance
# ---------------------------------------------------------------------------

example("9.1", "SU(2) from sigma/2: f = epsilon")
t2 = qfd.sun_generators(2)
f2 = qfd.structure_constants(t2)
pauli_half = np.array(qfd.PAULI) / 2
print("sun_generators(2) = sigma/2:", tiny(np.max(np.abs(t2 - pauli_half)), 1e-15))
print("[T^1, T^2] = i T^3:", tiny(np.max(np.abs(t2[0] @ t2[1] - t2[1] @ t2[0] - 1j * t2[2])), 1e-15))
print(f"f123 = {f2[0, 1, 2]:+.6f}, f231 = {f2[1, 2, 0]:+.6f}, f312 = {f2[2, 0, 1]:+.6f}, "
      f"f213 = {f2[1, 0, 2]:+.6f}, f113 = {f2[0, 0, 2]:+.6f}")
print("max |f^abc - eps^abc| =", tiny(np.max(np.abs(f2 - levi_civita3())), 1e-15))
CHECK(np.max(np.abs(t2 - pauli_half)) < 1e-15, "sun_generators(2) are sigma/2")
CHECK(np.max(np.abs(f2 - levi_civita3())) < 1e-15, "SU(2) structure constants = Levi-Civita")
CHECK(np.max(np.abs(t2[0] @ t2[1] - t2[1] @ t2[0] - 1j * t2[2])) < 1e-15, "[T1,T2] = i T3")

example("9.2", "The structure constants of SU(3)")
table = {(1, 2, 3): 1.0, (1, 4, 7): 0.5, (1, 5, 6): -0.5, (2, 4, 6): 0.5, (2, 5, 7): 0.5,
         (3, 4, 5): 0.5, (3, 6, 7): -0.5, (4, 5, 8): math.sqrt(3) / 2, (6, 7, 8): math.sqrt(3) / 2}
found = {}
for a, b, c in itertools.combinations(range(8), 3):
    if abs(F3[a, b, c]) > 1e-12:
        found[(a + 1, b + 1, c + 1)] = F3[a, b, c]
items = list(found.items())
print("nonzero f^abc with a < b < c, from -2i Tr([T^a, T^b] T^c), T = lambda/2:")
for row in (items[:5], items[5:]):
    print("  " + ", ".join(f"f{k[0]}{k[1]}{k[2]} = {v:+.6f}" for k, v in row))
anti = max(np.max(np.abs(F3 + F3.transpose(1, 0, 2))), np.max(np.abs(F3 + F3.transpose(0, 2, 1))))
print(f"independent nonzero values: {len(found)}; total antisymmetry violation {tiny(anti, 1e-14)}")
print(f"sum over all a, b, c of (f^abc)^2 = {np.sum(F3**2):.6f}")
CHECK(sorted(found) == sorted(table), "nine nonzero f at the textbook triples")
CHECK(all(abs(found[k] - table[k]) < 1e-14 for k in table), "f values 1, 1/2, sqrt3/2")
CHECK(anti < 1e-14, "f totally antisymmetric")
CHECK_CLOSE(np.sum(F3**2), 3 * (9 - 1), 1e-12, "sum f^2 = N(N^2-1) = 24")
CHECK_CLOSE(6 * sum(v**2 for v in table.values()), 24.0, 1e-12, "six orderings of nine values give 24")

example("9.3", "The Jacobi identity: genuine and counterfeit f")
for n in range(2, 7):
    v = qfd.jacobi_violation(qfd.structure_constants(qfd.sun_generators(n)))
    print(f"SU({n}): {n * n - 1:2d} generators, max Jacobi violation {tiny(v, 1e-14)}")
    CHECK(v < 1e-14, "Jacobi identity holds for SU(%d)", n)
fake = F3.copy()
for p in itertools.permutations((3, 4, 7)):
    fake[p] = 1.1 * F3[p]
jv = qfd.jacobi_violation(fake)
ta_fake = qfd.adjoint_generators(fake)
comm = np.einsum("aij,bjk->abik", ta_fake, ta_fake) - np.einsum("bij,ajk->abik", ta_fake, ta_fake)
rep_fail = np.max(np.abs(comm - 1j * np.einsum("abc,cij->abij", fake, ta_fake)))
print(f"counterfeit SU(3) with f458 = f678 x 1.1: still antisymmetric, Jacobi violation {jv:.4f}")
print(f"  its 'adjoint matrices' miss [T_A^a, T_A^b] = i f^abc T_A^c by {rep_fail:.4f}")
CHECK_CLOSE(jv, rep_fail, 1e-12, "Jacobi violation = failure of the adjoint commutator")
CHECK(np.max(np.abs(fake + fake.transpose(1, 0, 2))) < 1e-14, "counterfeit f still antisymmetric")
CHECK(jv > 0.05, "counterfeit f violates Jacobi")

example("9.4", "The covariant derivative transforms like psi")
g = 0.9
A0, A1 = rng.normal(size=8), rng.normal(size=8)            # A(x) = (A0 + A1 x)^a T^a, one direction
a0, a1, a2 = rng.normal(size=8), rng.normal(size=8), rng.normal(size=8)
psi0 = rng.normal(size=3) + 1j * rng.normal(size=3)
psi1 = rng.normal(size=3) + 1j * rng.normal(size=3)
x0 = 0.3
alpha = a0 + a1 * x0 + a2 * x0**2
dalpha = a1 + 2 * a2 * x0
X = 1j * to_matrix(alpha, T3)
U = expm(X)
dU = expm_frechet(X, 1j * to_matrix(dalpha, T3), compute_expm=False)
Amat = to_matrix(A0 + A1 * x0, T3)
Aprime = U @ Amat @ U.conj().T - (1j / g) * dU @ U.conj().T
psi, dpsi = psi0 + psi1 * x0, psi1
lhs = dU @ psi + U @ dpsi - 1j * g * Aprime @ (U @ psi)
rhs = U @ (dpsi - 1j * g * Amat @ psi)
miss = np.linalg.norm(dU @ psi + U @ dpsi - U @ dpsi)
h = 1e-5
dU_fd = (expm(1j * to_matrix(a0 + a1 * (x0 + h) + a2 * (x0 + h)**2, T3))
         - expm(1j * to_matrix(a0 + a1 * (x0 - h) + a2 * (x0 - h)**2, T3))) / (2 * h)
herm = np.max(np.abs(Aprime - Aprime.conj().T))
print(f"SU(3), g = {g}, random A(x), alpha(x), psi(x), at x = {x0}:")
print("  |D'(U psi) - U (D psi)| =", tiny(np.linalg.norm(lhs - rhs), 1e-13))
print(f"  |d(U psi) - U (d psi)|  = {miss:.6f}   (the ordinary derivative is not covariant)")
print(f"  A' Hermitian: {tiny(herm, 1e-14)};  Tr A' = {tiny(abs(np.trace(Aprime)), 1e-14)}")
CHECK(np.linalg.norm(lhs - rhs) < 1e-13, "covariant derivative transforms covariantly")
CHECK_CLOSE(miss, np.linalg.norm(dU_fd @ psi), 1e-8, "ordinary-derivative miss = |(dU) psi|, finite differences")
CHECK(herm < 1e-14 and abs(np.trace(Aprime)) < 1e-14, "A' stays in the Lie algebra")

example("9.5", "A finite gauge transformation and its infinitesimal form")
print(" epsilon    |dA/eps - [(1/g) d alpha + f A alpha]|   ratio to epsilon")
errs = []
for eps in (1e-2, 1e-3, 1e-4):
    Xe = 1j * eps * to_matrix(alpha, T3)
    Ue = expm(Xe)
    dUe = expm_frechet(Xe, 1j * eps * to_matrix(dalpha, T3), compute_expm=False)
    Ap = Ue @ Amat @ Ue.conj().T - (1j / g) * dUe @ Ue.conj().T
    da = components(Ap - Amat, T3).real / eps
    pred = dalpha / g + np.einsum("abc,b,c->a", F3, A0 + A1 * x0, alpha)
    err = np.max(np.abs(da - pred))
    errs.append(err)
    print(f"  {eps:.0e}   {err:.3e}                                  {err / eps:.4f}")
CHECK_CLOSE(errs[0] / errs[1], 10.0, 0.02, "error falls like epsilon (1e-2 -> 1e-3)")
CHECK_CLOSE(errs[1] / errs[2], 10.0, 0.02, "error falls like epsilon (1e-3 -> 1e-4)")

example("9.6", "Constant potentials with a field strength")
g6, a6, b6 = 1.2, 0.5, 0.7
A_1 = np.zeros(8); A_1[0] = a6                       # A_1 along T^1
A_2 = np.zeros(8); A_2[1] = b6                       # A_2 along T^2
M1, M2 = to_matrix(A_1, T3), to_matrix(A_2, T3)
Fmat = -1j * g6 * (M1 @ M2 - M2 @ M1)                # (i/g)[D_1, D_2] with D = -igA
Fa = components(Fmat, T3).real
print(f"g = {g6}, A_1 = {a6} T^1, A_2 = {b6} T^2 (constant):  F_12^a = 2 Tr(F_12 T^a):")
print("  " + " ".join(f"{v:+.4f}" for v in Fa))
print(f"  g f^123 A^1_1 A^2_2 = {g6 * a6 * b6:.4f}")
Fab = -1j * g6 * (M1 @ M1 - M1 @ M1)
print(f"same potentials along one generator (Abelian case): max |F| = {np.max(np.abs(Fab)):.4f}")
CHECK_CLOSE(Fa[2], g6 * a6 * b6 * F3[0, 1, 2], 1e-14, "F^3_12 = g f^123 a b")
CHECK(np.max(np.abs(np.delete(Fa, 2))) < 1e-15, "other components vanish")
CHECK_CLOSE(g6 * a6 * b6, 0.42, 1e-14, "0.42 by hand")

example("9.7", "F rotates in the adjoint, Tr F^2 does not change")
Fvec = rng.normal(size=8)
beta7 = rng.normal(size=8)
U7 = expm(1j * to_matrix(beta7, T3))
Fp = components(U7 @ to_matrix(Fvec, T3) @ U7.conj().T, T3).real
R = expm(1j * np.einsum("a,abc->bc", beta7, TA3))
R_traces = np.array([[2 * np.trace(T3[a] @ U7 @ T3[b] @ U7.conj().T).real for b in range(8)] for a in range(8)])
print(f"random F^a and U = exp(i beta^a T^a): components move by up to {np.max(np.abs(Fp - Fvec)):.4f}")
print(f"  sum_a (F^a)^2 before {np.sum(Fvec**2):.8f}, after {np.sum(Fp**2):.8f}")
print("  F'^a = R^ab F^b with R = exp(i beta^c T_A^c):", tiny(np.max(np.abs(Fp - R @ Fvec)), 1e-13))
print("  R real orthogonal:", tiny(np.max(np.abs(R @ R.T - np.eye(8))) + np.max(np.abs(R.imag)), 1e-13))
CHECK_CLOSE(np.sum(Fp**2), np.sum(Fvec**2), 1e-12, "Tr F^2 gauge invariant")
CHECK(np.max(np.abs(Fp - R @ Fvec)) < 1e-13, "adjoint rotation")
CHECK(np.max(np.abs(R - R_traces)) < 1e-13, "R from traces = exp(i beta T_A)")
CHECK_CLOSE(np.max(np.abs(Fp - Fvec)), np.max(np.abs(R_traces @ Fvec - Fvec)), 1e-12, "change computed two ways")

example("9.8", "The adjoint matrices form a representation")
comm = np.einsum("aij,bjk->abik", TA3, TA3) - np.einsum("bij,ajk->abik", TA3, TA3)
rep = np.max(np.abs(comm - 1j * np.einsum("abc,cij->abij", F3, TA3)))
ta2 = qfd.adjoint_generators(f2)
ev = np.linalg.eigvalsh(ta2[2])
print("SU(3): (T_A^a)_bc = -i f^abc are 8x8, Hermitian:",
      tiny(np.max(np.abs(TA3 - TA3.conj().transpose(0, 2, 1))), 1e-15))
print("  [T_A^a, T_A^b] = i f^abc T_A^c:", tiny(rep, 1e-14))
print(f"SU(2): eigenvalues of T_A^3 = {ev[0]:+.6f} {ev[1]:+.6f} {ev[2]:+.6f} (spin 1)")
CHECK(rep < 1e-14, "adjoint commutator")
CHECK(np.max(np.abs(ev - np.array([-1, 0, 1]))) < 1e-14, "SU(2) adjoint = spin 1")

example("9.9", "Casimirs and indices of SU(N)")
print("  N  dim F  dim A   C_F       C_A       T_F       T_A")
for n in (2, 3, 4, 5):
    tf = qfd.sun_generators(n)
    ta = qfd.adjoint_generators(qfd.structure_constants(tf))
    cf, ca = qfd.quadratic_casimir(tf), qfd.quadratic_casimir(ta)
    tfi, tai = qfd.dynkin_index(tf), qfd.dynkin_index(ta)
    print(f"  {n}   {n:3d}   {len(tf):3d}    {cf:.6f}  {ca:.6f}  {tfi:.6f}  {tai:.6f}")
    CHECK_CLOSE(cf, (n * n - 1) / (2 * n), 1e-12, "C_F = (N^2-1)/2N")
    CHECK_CLOSE(ca, n, 1e-12, "C_A = N")
    CHECK_CLOSE(tfi, 0.5, 1e-14, "T_F = 1/2")
    CHECK_CLOSE(tai, n, 1e-12, "T_A = N")
    sq = np.einsum("aij,ajk->ik", tf, tf)
    CHECK(np.max(np.abs(sq - np.diag(np.diag(sq)))) < 1e-14 and np.ptp(np.diag(sq).real) < 1e-13,
          "sum T^a T^a proportional to 1 for N=%d", n)

example("9.10", "Completeness and the colour factors of SU(3)")
for n in (2, 3, 4):
    t = qfd.sun_generators(n)
    lhs = np.einsum("aij,akl->ijkl", t, t)
    d = np.eye(n)
    rhs = 0.5 * (np.einsum("il,kj->ijkl", d, d) - np.einsum("ij,kl->ijkl", d, d) / n)
    print(f"SU({n}): max |sum_a T^a_ij T^a_kl - (d_il d_kj - d_ij d_kl / N)/2| =", tiny(np.max(np.abs(lhs - rhs)), 1e-14))
    CHECK(np.max(np.abs(lhs - rhs)) < 1e-14, "completeness for N=%d", n)
cf3, ca3, tf3 = qfd.quadratic_casimir(T3), qfd.quadratic_casimir(TA3), qfd.dynkin_index(T3)
print(f"SU(3): quark loop T_F = {tf3:.6f}, gluon loop C_A = {ca3:.6f}, quark self-energy C_F = {cf3:.6f}")
print(f"  C_F dim F = {cf3 * 3:.6f} = T_F dim A = {tf3 * 8:.6f};  C_A / C_F = {ca3 / cf3:.6f}")
CHECK_CLOSE(cf3 * 3, tf3 * 8, 1e-13, "C_R d_R = T_R d_G")
CHECK_CLOSE(ca3 / cf3, 9 / 4, 1e-13, "C_A/C_F = 9/4")
CHECK_CLOSE(cf3, 4 / 3, 1e-14, "C_F = 4/3")

# ---------------------------------------------------------------------------
#  9.2  Faddeev-Popov
# ---------------------------------------------------------------------------

A_TOY = 2.0

example("9.11", "A zero mode in a gauge-invariant Gaussian")
H = A_TOY * np.array([[1.0, -1.0], [-1.0, 1.0]])
w, v = np.linalg.eigh(H)
print(f"S = (a/2)(x1 - x2)^2, a = {A_TOY}: Hessian eigenvalues {w[0]:+.6f}, {w[1]:+.6f}")
print(f"  zero mode ({abs(v[0, 0]):.6f}, {abs(v[1, 0]):.6f}): the gauge direction x -> x + alpha(1, 1)")
for xi in (1.0, 0.25):
    Hx = H + np.diag([0.0, 1.0 / xi])
    wx = np.linalg.eigvalsh(Hx)
    print(f"  with x2^2/(2 xi), xi = {xi}: eigenvalues {wx[0]:.6f}, {wx[1]:.6f}; det = {np.linalg.det(Hx):.6f} = a/xi")
    CHECK_CLOSE(np.linalg.det(Hx), A_TOY / xi, 1e-12, "det = a/xi")
    CHECK(wx[0] > 0, "gauge fixed Hessian positive")
    CHECK_CLOSE(wx[0] + wx[1], 2 * A_TOY + 1 / xi, 1e-12, "trace")
CHECK(abs(w[0]) < 1e-15 and abs(w[1] - 2 * A_TOY) < 1e-14, "eigenvalues 0 and 2a")
CHECK(abs(abs(v[0, 0]) - 1 / math.sqrt(2)) < 1e-15 and v[0, 0] * v[1, 0] > 0, "zero mode along (1,1)")

example("9.12", "The integral grows like the orbit length")
print("   L     Z_box(L) (2D quadrature)   closed form       Z_box/L    sqrt(2pi/a) - 2/(aL)")
for L in (5.0, 10.0, 20.0, 40.0):
    zq, _ = integrate.dblquad(lambda y, x: np.exp(-A_TOY * (x - y)**2 / 2), -L / 2, L / 2, -L / 2, L / 2,
                              epsabs=1e-11, epsrel=1e-11)
    exact = (L * math.sqrt(2 * math.pi / A_TOY) * math.erf(L * math.sqrt(A_TOY / 2))
             - 2 / A_TOY * (1 - math.exp(-A_TOY * L**2 / 2)))
    print(f"  {L:4.0f}   {zq:.8f}               {exact:.8f}     {zq / L:.6f}   {math.sqrt(2 * math.pi / A_TOY) - 2 / (A_TOY * L):.6f}")
    CHECK_CLOSE(zq, exact, 1e-9, "box integral closed form")
    CHECK_CLOSE(zq / L, math.sqrt(2 * math.pi / A_TOY) - 2 / (A_TOY * L), 1e-9, "Z/L large-L form")
print(f"sqrt(2 pi / a) = {math.sqrt(2 * math.pi / A_TOY):.8f}")
CHECK_CLOSE(math.sqrt(2 * math.pi / A_TOY), math.sqrt(math.pi), 1e-15, "sqrt(2pi/2) = sqrt(pi)")

example("9.13", "A compact gauge orbit: the SO(2) model")
Z_SO2 = qfd.gauge_orbit_partition_function()
z_exact = math.pi**1.5 / 2 * (1 + special.erf(1.0))
z_polar = 2 * math.pi * integrate.quad(lambda r: r * np.exp(-qfd.gauge_orbit_model_action(r)), 0, 4,
                                       epsabs=1e-13, epsrel=1e-13)[0]
print("S = (|x|^2 - 1)^2 on R^2:")
print(f"  Z by 2D quadrature                 = {Z_SO2:.8f}")
print(f"  Z = 2 pi int r e^-S dr (orbits)    = {z_polar:.8f}")
print(f"  (pi^(3/2)/2)(1 + erf 1)            = {z_exact:.8f}")
print(f"  orbit volume 2 pi = {2 * math.pi:.8f};  Z / (2 pi) = {z_exact / (2 * math.pi):.8f}")
CHECK_CLOSE(Z_SO2, z_exact, 1e-9, "2D quadrature = closed form")
CHECK_CLOSE(z_polar, z_exact, 1e-11, "polar = closed form")

example("9.14", "Counting where an orbit crosses the slice")
sig = 1e-3
delta = lambda u: np.exp(-u**2 / (2 * sig**2)) / (math.sqrt(2 * math.pi) * sig)
print(f"int dtheta delta(r sin theta), delta a Gaussian of width {sig:g}:")
for r in (0.5, 1.0, 2.0):
    val = integrate.quad(lambda th: delta(r * math.sin(th)), -math.pi / 2, 3 * math.pi / 2,
                         points=[0.0, math.pi], limit=200, epsabs=1e-12)[0]
    wtd = integrate.quad(lambda th: abs(r * math.cos(th)) * delta(r * math.sin(th)), -math.pi / 2, 3 * math.pi / 2,
                         points=[0.0, math.pi], limit=200, epsabs=1e-12)[0]
    print(f"  r = {r}: integral = {val:.6f} (2/r = {2 / r:.6f});  with |dG/dtheta| inserted: {wtd:.6f}")
    CHECK_CLOSE(val, 2 / r, 1e-5, "delta integral = 2/r")
    CHECK_CLOSE(wtd, 2.0, 1e-5, "with Jacobian = number of crossings")

example("9.15", "The answer does not depend on the slice")
print("G = x1 cos(beta) + x2 sin(beta), gauge x -> x + alpha(1, 1), a = 2:")
print("  beta/pi   Delta = cos + sin   Z_FP = Delta int ds e^-S on the slice")
for bp in (0.0, 1 / 6, 1 / 3, 1 / 2, 2 / 3):
    bt = bp * math.pi
    dlt = math.cos(bt) + math.sin(bt)
    zf = abs(dlt) * integrate.quad(lambda s: math.exp(-A_TOY * (s * dlt)**2 / 2), -np.inf, np.inf, epsabs=1e-13)[0]
    print(f"  {bp:.4f}    {dlt:+.6f}           {zf:.8f}")
    CHECK_CLOSE(zf, math.sqrt(2 * math.pi / A_TOY), 1e-10, "Z_FP independent of the slice")
print(f"  0.7500    {math.cos(0.75 * math.pi) + math.sin(0.75 * math.pi):+.6f}           slice along the orbits: no gauge fixing")
print(f"sqrt(2 pi / a) = {math.sqrt(2 * math.pi / A_TOY):.8f}")
CHECK(abs(math.cos(0.75 * math.pi) + math.sin(0.75 * math.pi)) < 1e-15, "Delta = 0 at beta = 3pi/4")

example("9.16", "Averaging over gauges: what depends on xi")
print("   xi    <(x1-x2)^2>   <x2^2>     <x1^2>      (from the inverse of the gauge-fixed Hessian)")
for xi in (0.5, 1.0, 3.0):
    cov = np.linalg.inv(np.array([[A_TOY, -A_TOY], [-A_TOY, A_TOY + 1 / xi]]))
    d2 = cov[0, 0] + cov[1, 1] - 2 * cov[0, 1]
    print(f"  {xi:4.1f}   {d2:.6f}      {cov[1, 1]:.6f}   {cov[0, 0]:.6f}")
    CHECK_CLOSE(d2, 1 / A_TOY, 1e-12, "<(x1-x2)^2> = 1/a")
    CHECK_CLOSE(cov[1, 1], xi, 1e-12, "<x2^2> = xi")
    CHECK_CLOSE(cov[0, 0], xi + 1 / A_TOY, 1e-12, "<x1^2> = xi + 1/a")
# Monte Carlo cross-check of one row with seeded samples from the weight e^{-S - x2^2/(2 xi)}
xi = 1.0
x2s = rng.normal(0, math.sqrt(xi), 400000)
x1s = x2s + rng.normal(0, 1 / math.sqrt(A_TOY), x2s.size)
print(f"  sampling xi = 1 (400000 seeded draws): <(x1-x2)^2> = {np.mean((x1s - x2s)**2):.3f}, <x2^2> = {np.mean(x2s**2):.3f}")
CHECK(abs(np.mean((x1s - x2s)**2) - 0.5) < 0.005 and abs(np.mean(x2s**2) - 1) < 0.01, "sampling agrees")

example("9.17", "A determinant from Grassmann variables")
M = np.array([[2.0, 0.5, -0.3], [0.1, 1.5, 0.4], [-0.2, 0.3, 1.0]])
gdet = qfd.grassmann_gaussian(M)
Ms = (M + M.T) / 2
bos = qfd.gaussian_integral_closed(Ms)
print("M = [[2, 0.5, -0.3], [0.1, 1.5, 0.4], [-0.2, 0.3, 1]]:")
print(f"  ghost pair  int dcbar dc e^(-cbar M c) = {gdet:.8f};  det M = {np.linalg.det(M):.8f}")
print(f"  real boson  int d^3x e^(-x.Ms.x/2)     = {bos:.8f};  (2 pi)^(3/2) det(Ms)^(-1/2) = "
      f"{(2 * math.pi)**1.5 / math.sqrt(np.linalg.det(Ms)):.8f}")
hand = 2.0 * (1.5 * 1.0 - 0.4 * 0.3) - 0.5 * (0.1 * 1.0 - 0.4 * (-0.2)) + (-0.3) * (0.1 * 0.3 - 1.5 * (-0.2))
CHECK_CLOSE(gdet, hand, 1e-13, "Berezin integral = det by cofactors")
CHECK_CLOSE(bos, (2 * math.pi)**1.5 / math.sqrt(np.linalg.det(Ms)), 1e-13, "bosonic Gaussian")
CHECK_CLOSE(hand, 2.571, 1e-12, "det by hand")

example("9.18", "The Faddeev-Popov matrix in a constant SU(2) background")
k = np.array([1.0, 0.0, 0.0, 0.0])                  # Euclidean k, k^2 = 1
nhat = np.array([0.6, 0.0, 0.8])
print("Euclidean, k^2 = 1, n^b = k.A^b = A nhat, nhat = (0.6, 0, 0.8), g = 1:")
print("    A     eigenvalues of M = k^2 - g n.T_A        det M      k^2 (k^4 - g^2 n^2)")
for amp in (0.0, 0.5, 1.0, 1.5):
    nvec = amp * nhat
    Mfp = (k @ k) * np.eye(3) - np.einsum("b,bij->ij", nvec, ta2)
    evm = np.linalg.eigvalsh(Mfp)
    dm = np.linalg.det(Mfp).real
    pred = (k @ k) * ((k @ k)**2 - nvec @ nvec)
    print(f"   {amp:.1f}   {clean(evm[0]):+.6f} {evm[1]:+.6f} {evm[2]:+.6f}       {clean(dm):+.6f}   {clean(pred):+.6f}")
    CHECK_CLOSE(dm, pred, 1e-13, "det M closed form")
    CHECK(np.max(np.abs(evm - np.array([1 - amp, 1.0, 1 + amp]))) < 1e-14, "eigenvalues k^2 -+ g|n|, k^2")
print("QED (f = 0): M = k^2 for every A")

example("9.19", "Two polarizations from four components and two ghosts")
shape, m_ir = (4, 4, 4, 4), 0.5
K = qfd.free_field_kernel(shape, m_ir)
sgn, logdet = np.linalg.slogdet(K)
ps = np.meshgrid(*[2 * np.pi * np.fft.fftfreq(s) for s in shape], indexing="ij")
logdet_f = float(np.sum(np.log(m_ir**2 + sum(4 * np.sin(p / 2)**2 for p in ps))))
lnz_scalar = -0.5 * logdet
print(f"periodic 4^4 lattice, IR mass {m_ir}: ln det K = {logdet:.6f} (matrix), {logdet_f:.6f} (Fourier sum)")
print(f"  4 components, Feynman gauge: -(4/2) ln det K = {-2 * logdet:.6f}")
print(f"  ghost pair c, cbar:          +ln det K       = {logdet:+.6f}")
print(f"  total ln Z = {-logdet:.6f} = 2 x (one real scalar, {lnz_scalar:.6f})")
CHECK_CLOSE(logdet, logdet_f, 1e-10, "ln det K: matrix = Fourier")
CHECK(sgn > 0, "K positive")
CHECK_CLOSE(-2 * logdet_f + logdet_f, 2 * (-0.5 * logdet), 1e-10, "4 - 2 = 2 scalar degrees of freedom")

# ---------------------------------------------------------------------------
#  9.3  BRST
# ---------------------------------------------------------------------------

example("9.20", "Integrating out the auxiliary field B")
print("Euclidean: int dB exp(-xi B^2/2 + i B G) against sqrt(2 pi/xi) exp(-G^2/(2 xi)):")
for xi, G in ((2.0, 0.8), (0.5, 1.5)):
    num = integrate.quad(lambda b: math.exp(-xi * b * b / 2) * math.cos(b * G), -np.inf, np.inf, epsabs=1e-13)[0]
    imag = integrate.quad(lambda b: math.exp(-xi * b * b / 2) * math.sin(b * G), -np.inf, np.inf, epsabs=1e-13)[0]
    cf = math.sqrt(2 * math.pi / xi) * math.exp(-G * G / (2 * xi))
    print(f"  xi = {xi}, G = {G}: quadrature {num:.8f} (imaginary part {tiny(imag, 1e-12)}), closed form {cf:.8f}")
    CHECK_CLOSE(num, cf, 1e-11, "B integral = Gaussian in G")
    CHECK(abs(imag) < 1e-12, "odd part vanishes")

example("9.21", "s^2 = 0 on the ghosts needs the Jacobi identity")
F3gm = F3
for name, f, gg in (("SU(2)", f2, 1.0), ("SU(3)", F3gm, 0.7)):
    s_c = brst_ghost(f, gg)
    s2 = max(max_coef(apply_s(s_c[a], s_c)) for a in range(len(s_c)))
    nmono = len(s_c[0].terms) if name == "SU(2)" else max(len(e.terms) for e in s_c)
    # constant gauge field: s A^a = g f^{abc} A^b c^c; s(A^b c^c) = (s A^b) c^c + A^b s c^c
    dim = f.shape[0]
    Av = rng.normal(size=dim)
    cg = [qfd.Grassmann.generator(a) for a in range(dim)]
    sA = [sum((cg[c] * (gg * f[a, b, c] * Av[b]) for b in range(dim) for c in range(dim) if f[a, b, c] != 0),
              qfd.Grassmann()) for a in range(dim)]
    s2A = 0.0
    for a in range(dim):
        e = qfd.Grassmann()
        for b in range(dim):
            for c in range(dim):
                if f[a, b, c] != 0:
                    e = e + sA[b] * cg[c] * (gg * f[a, b, c]) + s_c[c] * (gg * f[a, b, c] * Av[b])
        s2A = max(s2A, max_coef(e))
    print(f"{name}, g = {gg}: max coefficient of s^2 c^a {tiny(s2, 1e-15)}; of s^2 A^a (constant A) {tiny(s2A, 1e-15)}")
    CHECK(s2 < 1e-15 and s2A < 1e-15, "nilpotent on c and constant A for %s", name)
s_c = brst_ghost(fake, 1.0)
s2_fake = max(max_coef(apply_s(s_c[a], s_c)) for a in range(8))
Kt = np.einsum("abr,bpq->apqr", fake, fake)
anti_sum = sum(np.sign(np.linalg.det(np.eye(3)[list(p)])) * Kt.transpose(0, *[1 + q for q in p])
               for p in itertools.permutations(range(3)))
print(f"counterfeit f of Example 9.3: max coefficient of s^2 c^a = {s2_fake:.4f}")
CHECK_CLOSE(s2_fake, 0.5 * np.max(np.abs(anti_sum)), 1e-12,
            "s^2 c = (g^2/2) x antisymmetrized f f, computed by einsum")
CHECK(s2_fake > 0.01, "counterfeit f: s^2 != 0")

example("9.22", "Z does not depend on xi or on the gauge condition")
print("G = x2 + gamma x1, Delta = 1 + gamma, B integrated, a = 2:")
print("   xi    gamma   Z(xi, gamma) by 2D quadrature")
zref = (2 * math.pi)**1.5 / math.sqrt(A_TOY)
for xi, gm in ((0.5, 0.0), (1.0, 0.0), (3.0, 0.0), (1.0, 0.5), (1.0, 2.0)):
    zz = integrate.dblquad(lambda x2, x1: math.exp(-A_TOY * (x1 - x2)**2 / 2 - (x2 + gm * x1)**2 / (2 * xi)),
                           -40, 40, -40, 40, epsabs=1e-11, epsrel=1e-11)[0]
    zz *= (1 + gm) * math.sqrt(2 * math.pi / xi)
    print(f"  {xi:4.1f}    {gm:4.1f}    {zz:.8f}")
    CHECK_CLOSE(zz, zref, 1e-8, "Z independent of xi and gamma")
print(f"(2 pi)^(3/2)/sqrt(a) = {zref:.8f}")

example("9.23", "Physical states as the cohomology of Q")
# basis: T1, T2, a (unphysical gluon), b (its partner), c, cbar
Q = np.zeros((6, 6))
Q[4, 2] = 1.0       # Q a = c
Q[3, 5] = 1.0       # Q cbar = b
eta = np.zeros((6, 6))
eta[0, 0] = eta[1, 1] = 1.0
eta[2, 3] = eta[3, 2] = 1.0
eta[4, 5] = eta[5, 4] = 1.0
kerQ = null_space(Q)
rk = np.linalg.matrix_rank(Q)
gram_ker = kerQ.T @ eta @ kerQ
ev_eta = np.linalg.eigvalsh(eta)
ev_ker = np.linalg.eigvalsh(gram_ker)
imQ = Q[:, [2, 5]]
print("states T1, T2, a, b, c, cbar; Q a = c, Q cbar = b; metric: <Ti|Ti> = 1, <a|b> = 1, <c|cbar> = 1")
print(f"  Q^2 = 0: {tiny(np.max(np.abs(Q @ Q)), 1e-15)};  Q self-adjoint in the metric: {tiny(np.max(np.abs(eta @ Q - Q.T @ eta)), 1e-15)}")
print(f"  metric eigenvalues: {' '.join(f'{x:+.0f}' for x in ev_eta)}  (two negative norms)")
print(f"  dim ker Q = {kerQ.shape[1]}, dim im Q = {rk}, cohomology dimension = {kerQ.shape[1] - rk}")
print(f"  metric on ker Q: eigenvalues {' '.join(f'{x:+.6f}' for x in ev_ker)}")
print(f"  im Q is null and orthogonal to ker Q: {tiny(np.max(np.abs(imQ.T @ eta @ kerQ)), 1e-15)}")
CHECK(np.max(np.abs(Q @ Q)) == 0 and np.max(np.abs(eta @ Q - Q.T @ eta)) == 0, "Q nilpotent and self-adjoint")
CHECK(kerQ.shape[1] == 4 and rk == 2, "ker 4, im 2")
CHECK(np.sum(ev_eta < 0) == 2, "two negative-norm directions")
CHECK(np.min(ev_ker) > -1e-14 and np.sum(ev_ker > 0.5) == 2, "ker Q positive semidefinite, rank 2")
CHECK(np.max(np.abs(imQ.T @ eta @ kerQ)) < 1e-15, "exact states null")

example("9.24", "The polarization sum and what the ghosts must cancel")
kv = 1.3 * np.array([1.0, 0.36, 0.48, 0.8])                     # light-like
khat = kv[1:] / np.linalg.norm(kv[1:])
nbar = np.concatenate([[1.0], -khat]) / (2 * kv[0])              # light-like, k.nbar = 1
e_t = null_space(khat[None, :]).T
eps1, eps2 = (np.concatenate([[0.0], e]) for e in e_t)
psum = np.outer(eps1, eps1) + np.outer(eps2, eps2) - (np.outer(kv, nbar) + np.outer(nbar, kv)) / mdot(kv, nbar)
print(f"k = 1.3 (1, 0.36, 0.48, 0.8): k.k = {tiny(mdot(kv, kv), 1e-14)}, nbar.nbar = {tiny(mdot(nbar, nbar), 1e-14)}, k.nbar = {mdot(kv, nbar):.6f}")
print("  -g^mu nu = sum over 2 transverse eps eps - (k nbar + nbar k)/(k.nbar):", tiny(np.max(np.abs(psum + METRIC)), 1e-14))
Jr = rng.normal(size=4) + 1j * rng.normal(size=4)
Jc = Jr - mdot(kv, Jr) / mdot(kv, nbar) * nbar                     # k.J = 0
for name, J in (("conserved", Jc), ("not conserved", Jr)):
    full = -(J @ METRIC @ J.conj()).real
    trans = sum(abs(mdot(e, J))**2 for e in (eps1, eps2))
    extra = -2 * (mdot(kv, J) * np.conj(mdot(nbar, J))).real / mdot(kv, nbar)
    print(f"  {name:13s} J: -J.J* = {full:+.6f}, transverse sum = {trans:+.6f}, difference {clean(full - trans):+.6f}")
    CHECK_CLOSE(full - trans, extra, 1e-12, "difference = -2 Re[(k.J)(nbar.J*)]/(k.nbar)")
CHECK(abs(mdot(kv, Jc)) < 1e-14, "projected current conserved")
CHECK(np.max(np.abs(psum + METRIC)) < 1e-14, "polarization completeness")
CHECK_CLOSE(mdot(kv, nbar), 1.0, 1e-14, "k.nbar = 1")

# ---------------------------------------------------------------------------
#  9.4  Gribov copies
# ---------------------------------------------------------------------------

example("9.25", "Two Gribov copies per orbit")
z_naive = qfd.gauge_fixed_partition_function("naive")
print("gauge condition G = x2 = 0; each circle crosses it at x1 = +r and x1 = -r, |dG/dtheta| = r:")
print(f"  Z without gauge fixing        = {Z_SO2:.8f}")
print(f"  2 pi int dx1 |x1| e^-S        = {z_naive:.8f}   ratio {z_naive / Z_SO2:.6f}")
CHECK_CLOSE(z_naive, 2 * z_exact, 1e-9, "naive FP = 2 Z")

example("9.26", "Counting the copies restores Z")
z_cop = qfd.gauge_fixed_partition_function("copies")
print(f"  1/Delta = 1/r + 1/r, Delta = |x1|/2:  2 pi int dx1 (|x1|/2) e^-S = {z_cop:.8f}")
print(f"  closed form (pi^(3/2)/2)(1 + erf 1)                   = {z_exact:.8f}")
CHECK_CLOSE(z_cop, z_exact, 1e-9, "copy-corrected FP = Z")

example("9.27", "The signed determinant cancels the copies")
z_sig = qfd.gauge_fixed_partition_function("signed")
print(f"  Delta = x1 (signed): 2 pi int dx1 x1 e^-S = {abs(z_sig):.1f}")
CHECK(abs(z_sig) < 1e-12, "signed FP = 0")
print("gauge conditions on one orbit theta in [0, 2 pi), r = 1: copies and the signed count")
gfuncs = (("sin t", lambda t: np.sin(t), lambda t: np.cos(t)),
          ("sin t - 0.3", lambda t: np.sin(t) - 0.3, lambda t: np.cos(t)),
          ("sin t + 1.5 sin 3t", lambda t: np.sin(t) + 1.5 * np.sin(3 * t), lambda t: np.cos(t) + 4.5 * np.cos(3 * t)),
          ("cos 2t + 0.5 sin t", lambda t: np.cos(2 * t) + 0.5 * np.sin(t), lambda t: -2 * np.sin(2 * t) + 0.5 * np.cos(t)))
for name, G, dG in gfuncs:
    tt = np.linspace(0, 2 * np.pi, 200001)[:-1] + 1e-7
    gv = G(tt)
    idx = np.nonzero(np.sign(gv) != np.sign(np.roll(gv, -1)))[0]
    roots = [optimize.brentq(G, tt[i], tt[i] + (tt[1] - tt[0])) if i < len(tt) - 1 else
             optimize.brentq(G, tt[i], 2 * np.pi + tt[0]) for i in idx]
    signed = int(round(sum(np.sign(dG(r)) for r in roots)))
    sd = 1e-3
    dlt = lambda u: np.exp(-u**2 / (2 * sd**2)) / (math.sqrt(2 * math.pi) * sd)
    win = lambda fn: sum(integrate.quad(fn, r - 0.05, r + 0.05, points=[r], limit=200, epsabs=1e-12)[0] for r in roots)
    cnt = win(lambda t: abs(dG(t)) * dlt(G(t)))
    sgn_int = win(lambda t: dG(t) * dlt(G(t)))
    gaps = np.min(np.abs(gv[np.all(np.abs(np.subtract.outer(tt, np.array(roots)) % (2 * np.pi) - np.pi) < np.pi - 0.05, axis=1)]))
    CHECK(gaps > 0.01, "G stays away from zero outside the windows for %s", name)
    print(f"  G = {name:20s}: {len(roots)} copies; sum of signs {signed:+d};"
          f"  int |G'| delta(G) = {cnt:.4f}, int G' delta(G) = {clean(sgn_int, 1e-6):+.4f}")
    CHECK_CLOSE(cnt, len(roots), 1e-4, "smeared count = number of copies")
    CHECK(abs(sgn_int) < 1e-4 and signed == 0, "signed count vanishes for %s", name)

PHI = 0.5
example("9.28", "Gribov copies of lattice Landau gauge on a ring")
print(f"U(1) ring, N links, holonomy Phi = {PHI}; copies = stationary points of sum_x cos theta_x")
print("    N   copies   local maxima   (closed form: #k with |Phi + 2 pi k| < N pi/2)")
for n in (3, 4, 8, 16):
    rows = ring_copy_data(n, PHI)
    ncop = sum(r[2] for r in rows)
    nmax = sum(r[2] for r in rows if r[4])
    pred = sum(1 for kk in range(-n, n + 1) if abs(PHI + 2 * math.pi * kk) < n * math.pi / 2)
    print(f"   {n:2d}   {ncop:6d}   {nmax:3d}            {pred}")
    CHECK(nmax == pred, "local maxima count N=%d", n)
nb = ring_brute_force(3, PHI, np.random.default_rng(7))
nb4 = ring_brute_force(4, PHI, np.random.default_rng(8))
print(f"brute-force root finding from 3000 random gauges: N = 3 finds {nb}, N = 4 finds {nb4}")
CHECK(nb == sum(r[2] for r in ring_copy_data(3, PHI)), "N=3 copies by brute force")
CHECK(nb4 == sum(r[2] for r in ring_copy_data(4, PHI)), "N=4 copies by brute force")
rows3 = ring_copy_data(3, 3.0)
print(f"N = 3 with Phi = 3.0: {sum(r[2] for r in rows3 if r[4])} local maxima (Phi = 0.5: 1)")
CHECK(sum(r[2] for r in rows3 if r[4]) == 2, "two maxima at Phi = 3")

example("9.29", "Neuberger's zero: the signed sum over copies")
print("    N   copies   sum of |det' M|        sum of sign(det' M)")
for n in (3, 4, 8, 16):
    rows = ring_copy_data(n, PHI)
    ncop = sum(r[2] for r in rows)
    signed = sum(r[2] * int(np.sign(r[3])) for r in rows)
    absum = sum(r[2] * abs(r[3]) for r in rows)
    # matrix-tree theorem: det' of a weighted cycle Laplacian = N sum_x prod_{y != x} w_y
    mt = sum(r[2] * abs(n * sum(np.prod(np.delete(r[5], x)) for x in range(n))) for r in rows)
    print(f"   {n:2d}   {ncop:6d}   {absum:.6e}           {signed:+d}")
    CHECK(signed == 0, "signed sum = Euler characteristic of the torus = 0 (N=%d)", n)
    CHECK_CLOSE(absum, mt, 1e-10, "det' by eigenvalues = matrix-tree theorem")

example("9.30", "A slice that misses orbits")
c_off = 0.5
z_off = 2 * math.pi * integrate.quad(lambda x1: abs(x1) / 2 * math.exp(-qfd.gauge_orbit_model_action(math.hypot(x1, c_off))),
                                     -4, 4, points=[0.0], epsabs=1e-13, epsrel=1e-12)[0]
z_off_exact = math.pi**1.5 / 2 * (1 + special.erf(1 - c_off**2))
print(f"G = x2 - {c_off}: circles with r < {c_off} never cross it; Delta = |x1|/2 on the rest")
print(f"  Z_slice = {z_off:.8f};  (pi^(3/2)/2)(1 + erf(1 - c^2)) = {z_off_exact:.8f};  Z = {z_exact:.8f}")
print(f"  missing weight 2 pi int_0^c r e^-S dr = {z_exact - z_off:.8f}")
miss_q = 2 * math.pi * integrate.quad(lambda r: r * math.exp(-(r * r - 1)**2), 0, c_off, epsabs=1e-14)[0]
CHECK_CLOSE(z_off, z_off_exact, 1e-10, "offset slice closed form")
CHECK_CLOSE(z_exact - z_off, miss_q, 1e-10, "missing orbits")

example("9.31", "The Gribov horizon comes closer in a larger box")
print("constant SU(2) background A^b_mu = A nhat^b delta_mu1, g = 1, periodic box of side L, Euclidean:")
print("     L    k_min = 2 pi/L   A at which the lowest FP eigenvalue crosses zero")
for Lb in (4.0, 8.0, 16.0, 32.0):
    kmin = 2 * math.pi / Lb
    kvec = np.array([0.0, kmin, 0.0, 0.0])
    lowest = lambda amp: np.linalg.eigvalsh((kvec @ kvec) * np.eye(3)
                                            - np.einsum("b,bij->ij", amp * kmin * nhat, ta2))[0]
    a_c = optimize.brentq(lowest, 1e-6, 10.0, xtol=1e-14)
    print(f"   {Lb:4.0f}   {kmin:.6f}         {a_c:.6f}")
    CHECK_CLOSE(a_c, kmin, 1e-10, "horizon at g A = k_min")
hol = expm(1j * 1.0 * (2 * math.pi / 8.0) * 8.0 * np.einsum("b,bij->ij", nhat, ta2))
hol_f = expm(1j * 1.0 * (2 * math.pi / 8.0) * 8.0 * np.einsum("b,bij->ij", nhat, t2))
print("at the horizon g A L = 2 pi: adjoint holonomy exp(i g A L nhat.T_A) = 1:",
      tiny(np.max(np.abs(hol - np.eye(3))), 1e-14) + f"; fundamental holonomy = {np.real(hol_f[0, 0]):+.6f} x 1")
CHECK(np.max(np.abs(hol - np.eye(3))) < 1e-14, "adjoint holonomy trivial at the horizon")
CHECK(np.max(np.abs(hol_f + np.eye(2))) < 1e-14, "fundamental holonomy = -1 (centre)")

# ---------------------------------------------------------------------------
#  Exercise answers (checked, not quoted)
# ---------------------------------------------------------------------------
print("\n--- Exercise answers")
# Ex 9.1: f458 by hand: [T4, T5] = (i/2)(T3 + sqrt3 T8) -> f453 = 1/2, f458 = sqrt3/2
c45 = T3[3] @ T3[4] - T3[4] @ T3[3]
print(f"Ex 9.1: [T4, T5] components: T3 {components(c45, T3)[2].imag:.6f} i, T8 {components(c45, T3)[7].imag:.6f} i")
CHECK_CLOSE(components(c45, T3)[7].imag, math.sqrt(3) / 2, 1e-14, "Ex: f458 = sqrt3/2")
CHECK_CLOSE(components(c45, T3)[2].imag, 0.5, 1e-14, "Ex: f453 = 1/2")
# Ex: sum f^2 = N(N^2-1)
for n in (2, 4):
    s = np.sum(qfd.structure_constants(qfd.sun_generators(n))**2)
    print(f"Ex: SU({n}) sum f^2 = {s:.6f}")
    CHECK_CLOSE(s, n * (n * n - 1), 1e-12, "sum f^2 = N(N^2-1)")
# Ex: commuting generators of SU(3): only T3 and T8 commute with each other among diagonal (rank 2)
diag_idx = [a for a in range(8) if np.allclose(T3[a], np.diag(np.diag(T3[a])))]
print(f"Ex: diagonal Gell-Mann generators {[a + 1 for a in diag_idx]}")
CHECK(diag_idx == [2, 7], "Cartan: T3, T8")
# Ex: q-qbar exchange eigenvalues
tt = sum(np.kron(t, -t.conj()) for t in T3)
ev = np.sort(np.linalg.eigvalsh(tt))
print(f"Ex: q-qbar colour factor eigenvalues {ev[0]:+.6f} (x1), {ev[-1]:+.6f} (x8)")
CHECK_CLOSE(ev[0], -4 / 3, 1e-13, "singlet -C_F")
CHECK(np.max(np.abs(ev[1:] - 1 / 6)) < 1e-13, "octet +1/6 eight times")
# Ex: q-q exchange eigenvalues: antitriplet -2/3 (x3), sextet +1/3 (x6)
tq = sum(np.kron(t, t) for t in T3)
evq = np.sort(np.linalg.eigvalsh(tq))
print(f"Ex: q-q colour factor eigenvalues {evq[0]:+.6f} (x3), {evq[-1]:+.6f} (x6)")
CHECK(np.max(np.abs(evq[:3] + 2 / 3)) < 1e-13 and np.max(np.abs(evq[3:] - 1 / 3)) < 1e-13, "qq channels")
# Ex: SU(2) qqbar singlet -3/4, triplet +1/4
tt2 = sum(np.kron(t, -t.conj()) for t in t2)
ev2 = np.sort(np.linalg.eigvalsh(tt2))
print(f"Ex: SU(2) singlet {ev2[0]:+.6f}, triplet {ev2[-1]:+.6f}")
CHECK_CLOSE(ev2[0], -0.75, 1e-14, "SU(2) singlet -3/4")
CHECK_CLOSE(ev2[-1], 0.25, 1e-14, "SU(2) triplet 1/4")
# Ex: fundamental modular region x1 > 0
z_half = 2 * math.pi * integrate.quad(lambda x: x * math.exp(-qfd.gauge_orbit_model_action(x)), 0, 4,
                                      epsabs=1e-13, epsrel=1e-13)[0]
print(f"Ex: half slice x1 > 0 with Delta = |x1|: Z = {z_half:.8f}")
CHECK_CLOSE(z_half, z_exact, 1e-11, "fundamental modular region gives Z")
# Ex: slice x1 = 0 in translation toy -> Delta = 1, Z_FP = sqrt(2 pi/a)
print(f"Ex: translation toy with G = x1: Z_FP = {math.sqrt(2 * math.pi / A_TOY):.6f}")
# Ex: Z_box/L at L = 100
print(f"Ex: Z_box/L at L = 100: {math.sqrt(2 * math.pi / A_TOY) - 2 / (A_TOY * 100):.6f}")
# Ex: delta integral for G = x2 - c: crossings at r > c only, 2/sqrt(r^2 - c^2)... |dG/dtheta| = |x1|
# Ex: number of local maxima of the ring for N = 32, Phi = 0.5
rows32 = ring_copies(32, PHI)
nmax32 = sum(1 for m, b, mu in rows32 if m == 0)
print(f"Ex: N = 32 ring: {nmax32} equal-angle copies with cos beta > 0")
CHECK(nmax32 == 16, "N=32: 16 maxima")
for kk in (0, -1):
    bk = (PHI + 2 * math.pi * kk) / 32
    wk = np.full(32, math.cos(bk))
    pd = np.prod(np.sort(np.abs(np.linalg.eigvalsh(ring_fp_matrix(wk))))[1:])
    print(f"Ex: N = 32, k = {kk}: beta = {bk:.4f}, cos^31 beta = {math.cos(bk)**31:.3f}, det'M/N^2 = {pd / 32**2:.3f}")
    CHECK_CLOSE(pd / 32**2, math.cos(bk)**31, 1e-9, "det'M = N^2 cos^(N-1) beta")
zq100 = integrate.quad(lambda y: (100 - abs(y)) * math.exp(-A_TOY * y * y / 2), -100, 100, points=[0.0], epsabs=1e-12)[0]
print(f"Ex: Z_box/L at L = 100 by quadrature: {zq100 / 100:.6f}")
CHECK_CLOSE(zq100 / 100, math.sqrt(math.pi) - 0.01, 1e-9, "Z_box/L at L=100")
# Ex: polarizations in d dimensions: d - 2
print("Ex: d - 2 polarizations: d = 3 -> 1, d = 4 -> 2, d = 10 -> 8")
# Ex: horizon for L = 100
print(f"Ex: horizon at L = 100: A = {2 * math.pi / 100:.6f}")
# Ex: det of FP matrix for SU(3) constant background along T^3: eigenvalues of T_A^3 = 0 (x4? ), +-1, +-1/2
evA3 = np.sort(np.linalg.eigvalsh(TA3[2]))
print("Ex: eigenvalues of SU(3) T_A^3:", " ".join(f"{x:+.2f}" for x in evA3))
CHECK(np.allclose(evA3, [-1, -0.5, -0.5, 0, 0, 0.5, 0.5, 1]), "SU(3) T_A^3 spectrum")
# Ex: Z(xi) with gamma = -1 fails: Delta = 0
# Ex: the Fierz C_F contraction
n = 3
print(f"Ex: contraction (1/2)(N - 1/N) = {(n - 1 / n) / 2:.6f}")
CHECK_CLOSE((n - 1 / n) / 2, 4 / 3, 1e-15, "C_F from completeness")

sys.exit(book_finish(9))
