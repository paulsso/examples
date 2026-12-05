"""ch11.py - the worked examples of Chapter 11 (Approximation Methods:
Perturbation Theory and the Variational Principle), self-checking.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form, a hand calculation, a second method or a
literature constant. Units: hbar = m = omega = 1 for the oscillators and the
box (box width L = 1); atomic units (hartree, a0) for hydrogen and helium.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qm

from scipy import optimize, sparse
from scipy import constants as sc
from scipy.sparse.linalg import eigsh, spsolve

PI = math.pi
HE = qm.HARTREE_EV


# --- helpers the module does not have -----------------------------------------
def two_level(lam):
    """H = [[0, lam], [lam, 1]]: the two-level model of Sub chapter 11.1."""
    return np.array([[0.0, lam], [lam, 1.0]])


def box_x(m, n):
    """<m|x|n> for the box [0, 1], psi_n = sqrt(2) sin(n pi x) (closed form)."""
    if m == n:
        return 0.5
    if (m + n) % 2 == 0:
        return 0.0
    return -8 * m * n / (PI**2 * (m * m - n * n) ** 2)


def box_e(n):
    return n * n * PI**2 / 2


def box_second_order(n, mmax=20000):
    """E^(2) of box level n for V = x, by the sum over states."""
    return sum(box_x(m, n) ** 2 / (box_e(n) - box_e(m)) for m in range(1, mmax + 1) if m != n)


def quartic_x4(size):
    """x^4 in the first `size` number states, exact (built at size + 4)."""
    x, _ = qm.oscillator_basis_xp(size + 4)
    return np.linalg.matrix_power(x, 4)[:size, :size]


# ============================================================================
# 11.1 Non-degenerate perturbation theory
# ============================================================================
example("11.1", "A two-level system: exact energy against second order")
print("H = [[0, lam], [lam, 1]]: exact ground energy vs E0 + lam^2 E2 = -lam^2")
for lam in (0.05, 0.1, 0.3):
    e_exact = qm.two_level_energies(0.0, 1.0, lam)[0]
    e_pt2 = -lam**2
    print(f"  lam = {lam:<4}: exact {e_exact:+.8f}  second order {e_pt2:+.8f}  "
          f"error {e_pt2 - e_exact:+.2e}  lam^4 = {lam**4:.2e}")
    CHECK_CLOSE(e_exact, np.linalg.eigvalsh(two_level(lam))[0], 1e-14, "two_level_energies vs eigvalsh")
    CHECK_CLOSE(e_exact, (1 - math.sqrt(1 + 4 * lam**2)) / 2, 1e-14, "closed form (1 - sqrt(1+4lam^2))/2")
    # the next term of the series is +lam^4: the error is -lam^4 (1 - 2 lam^2 + ...)
    CHECK(abs((e_pt2 - e_exact) / lam**4 + 1) < 2.5 * lam**2, "error ~ -lam^4 at lam = %g", lam)

example("11.2", "The first-order state correction")
lam = 0.1
w, v = np.linalg.eigh(two_level(lam))
c_exact = v[1, 0] / v[0, 0]                  # intermediate normalization: <0|psi> = 1
print(f"lam = {lam}: ground state = |0> + c|1> with c = {c_exact:+.8f}")
print(f"  first order: c = -lam/(E1 - E0) = {-lam:+.8f}; difference {c_exact + lam:+.2e} (lam^3 = {lam**3:.0e})")
print(f"  energy from the state: E = lam*c = {lam * c_exact:+.8f} (exact {w[0]:+.8f})")
CHECK_CLOSE(c_exact, w[0] / lam, 1e-13, "c = E/lam from the first row of H")
CHECK_CLOSE(c_exact + lam, lam**3, 0.03 * lam**3, "the next correction is +lam^3")
CHECK_CLOSE(lam * c_exact, w[0], 1e-14, "E = <0|H|psi> with <0|psi> = 1")

example("11.3", "A box with a tilted floor: the first-order shift")
x, h = qm.grid(2000, 1.0, centered=False)
e0 = qm.eigenstates(qm.fd_hamiltonian(0 * x, h), k=3)[0]
e1 = qm.eigenstates(qm.fd_hamiltonian(1.0 * x, h), k=3)[0]
print("box [0, 1], V = lam x, lam = 1, grid of 2000 points:")
print("  n   E_n(0)       E_n(1)       shift      first order <n|x|n>")
for n in range(3):
    print(f"  {n + 1}   {e0[n]:.6f}   {e1[n]:.6f}   {e1[n] - e0[n]:.6f}   {box_x(n + 1, n + 1):.6f}")
    CHECK_CLOSE(e1[n] - e0[n], 0.5, 0.003, "shift ~ <x> = 1/2 for every level")
    CHECK_CLOSE(e0[n], box_e(n + 1), 2e-5, "unperturbed grid level vs n^2 pi^2/2")
xs = np.linspace(0, 1, 200001)
for n in (1, 2, 3):
    avg = np.trapezoid(2 * np.sin(n * PI * xs) ** 2 * xs, xs)
    CHECK_CLOSE(avg, 0.5, 1e-10, "<n|x|n> = 1/2 by quadrature")
e_tilt = e1 - e0

example("11.4", "The second-order energy of a displaced oscillator")
size = 60
xb, pb = qm.oscillator_basis_xp(size + 4)
h0 = ((pb @ pb).real / 2 + xb @ xb / 2)[:size, :size]
x1 = xb[:size, :size]
print("H = p^2/2 + x^2/2 + lam x; terms |<m|x|0>|^2/(E0 - Em):")
for m in (1, 2, 3):
    print(f"  m = {m}: <m|x|0> = {x1[m, 0]:.6f}, term {x1[m, 0]**2 / (0.5 - (m + 0.5)):+.6f}")
CHECK_CLOSE(x1[1, 0], 1 / math.sqrt(2), 1e-14, "<1|x|0> = 1/sqrt(2)")
CHECK(abs(x1[2, 0]) < 1e-15 and abs(x1[3, 0]) < 1e-15, "x connects |0> to |1> only")
for lam in (0.1, 0.5):
    e_ex = np.linalg.eigvalsh(h0 + lam * x1)[0]
    print(f"  lam = {lam}: diagonalization {e_ex:.10f}, 1/2 - lam^2/2 = {0.5 - lam**2 / 2:.10f}")
    CHECK_CLOSE(e_ex, 0.5 - lam**2 / 2, 1e-12, "displaced oscillator: exact = second order")
CHECK_CLOSE(h0[0, 0], 0.5, 1e-14, "H0 diagonal from x, p matrices")

example("11.5", "Level repulsion in the tilted box")
print("box [0, 1], V = lam x: E_n^(2) by the sum over states vs closed form (n^2 pi^2 - 15)/(24 n^4 pi^4)")
e2s = {}
for n in (1, 2, 3):
    e2 = box_second_order(n)
    closed = (n * n * PI**2 - 15) / (24 * n**4 * PI**4)
    e2s[n] = e2
    near = [box_x(m, n) ** 2 / (box_e(n) - box_e(m)) for m in (n - 1, n + 1) if m >= 1]
    print(f"  n = {n}: E2 = {e2:+.7f}  closed form {closed:+.7f}  neighbours: "
          + "  ".join(f"{t:+.7f}" for t in near))
    CHECK_CLOSE(e2, closed, 1e-9, "second order vs closed form")
print(f"  grid, lam = 1: E_1 - E_1(0) - 1/2 = {e_tilt[0] - 0.5:+.7f}  (E2 = {e2s[1]:+.7f})")
print(f"  grid, lam = 1: E_2 - E_2(0) - 1/2 = {e_tilt[1] - 0.5:+.7f}  (E2 = {e2s[2]:+.7f})")
nbox = 600
vbox = np.array([[box_x(m, n) for n in range(1, nbox + 1)] for m in range(1, nbox + 1)])
e4s = [qm.rayleigh_schrodinger_series([box_e(n) for n in range(1, nbox + 1)], vbox, 4, state=s)[4]
       for s in (0, 1)]
print(f"  fourth order (recursion in {nbox} box states): {e4s[0]:+.3e} (n = 1), {e4s[1]:+.3e} (n = 2)")
CHECK_CLOSE(e_tilt[0] - 0.5 - e2s[1], e4s[0], 2e-8, "grid residual = fourth order (n = 1)")
CHECK_CLOSE(e_tilt[1] - 0.5 - e2s[2], e4s[1], 2e-8, "grid residual = fourth order (n = 2)")
CHECK(e2s[1] < 0 < e2s[2] and e2s[3] > 0, "ground pushed down, n = 2, 3 pushed up")
CHECK_CLOSE(e_tilt[0] - 0.5, e2s[1], 1e-6, "grid shift minus first order = E2 (n = 1)")
CHECK_CLOSE(e_tilt[1] - 0.5, e2s[2], 1e-6, "grid shift minus first order = E2 (n = 2)")

example("11.6", "The recursion to high order: Catalan numbers")
c2 = qm.rayleigh_schrodinger_series([0.0, 1.0], np.array([[0.0, 1.0], [1.0, 0.0]]), 12)
print("rayleigh_schrodinger_series for H = [[0, lam], [lam, 1]], orders 0-12:")
print("  " + " ".join(f"{c:+.0f}" for c in c2))
catalan = [math.comb(2 * k, k) // (k + 1) for k in range(6)]
want = np.zeros(13)
for k in range(6):
    want[2 * k + 2] = (-1) ** (k + 1) * catalan[k]
print("  even orders 2k + 2: (-1)^(k+1) x Catalan(k) =", ", ".join(str(int(t)) for t in want[2::2]))
CHECK(np.allclose(c2, want, atol=1e-9), "RS coefficients = signed Catalan numbers")
for lam in (0.2, 0.45):
    s = float(np.sum(c2 * lam ** np.arange(13)))
    ex = (1 - math.sqrt(1 + 4 * lam**2)) / 2
    print(f"  lam = {lam}: partial sum to order 12 {s:+.8f}, exact {ex:+.8f}")
CHECK(abs(np.sum(c2 * 0.2 ** np.arange(13)) - (1 - math.sqrt(1.16)) / 2) < 5e-8, "fast convergence at lam = 0.2")
CHECK(abs(np.sum(c2 * 0.45 ** np.arange(13)) - (1 - math.sqrt(1 + 4 * 0.45**2)) / 2) > 1e-3,
      "slow convergence near the radius 1/2")

# ============================================================================
# 11.2 The anharmonic oscillator
# ============================================================================
example("11.7", "x^4 acting on the ground state")
x4 = quartic_x4(12)
print("components of x^4|0> (x = (a + a+)/sqrt(2)):")
for m in range(6):
    print(f"  <{m}|x^4|0> = {x4[m, 0]:.8f}")
CHECK_CLOSE(x4[0, 0], 3 / 4, 1e-14, "<0|x^4|0> = 3/4")
CHECK_CLOSE(x4[2, 0], 6 * math.sqrt(2) / 4, 1e-14, "<2|x^4|0> = 6 sqrt2/4")
CHECK_CLOSE(x4[4, 0], 2 * math.sqrt(6) / 4, 1e-14, "<4|x^4|0> = 2 sqrt6/4")
CHECK(all(abs(x4[m, 0]) < 1e-14 for m in (1, 3, 5)), "odd components vanish (parity)")
# wrong if built without the +4 padding:
x6, _ = qm.oscillator_basis_xp(6)
bad = np.linalg.matrix_power(x6, 4)
print(f"  built at size 6 without padding: <4|x^4|4> = {bad[4, 4]:.6f} "
      f"(exact {quartic_x4(12)[4, 4]:.6f})")
CHECK_CLOSE(quartic_x4(12)[4, 4], (6 * 16 + 6 * 4 + 3) / 4, 1e-12, "<4|x^4|4> = (6n^2 + 6n + 3)/4")
CHECK(abs(bad[4, 4] - 30.75) > 1, "truncation corrupts the corner of the product")

example("11.8", "First and second order for the quartic oscillator")
e1 = x4[0, 0]
terms = {m: x4[m, 0] ** 2 / (0.5 - (m + 0.5)) for m in (2, 4)}
print(f"E1 = <0|x^4|0> = {e1:.6f}")
print(f"E2 = {terms[2]:.6f} (m = 2) {terms[4]:+.6f} (m = 4) = {terms[2] + terms[4]:.6f}")
CHECK_CLOSE(terms[2] + terms[4], -21 / 8, 1e-13, "E2 = -9/4 - 3/8 = -21/8")
order = 25
size = 4 * order + 2
x4big = quartic_x4(size)
c = qm.rayleigh_schrodinger_series(np.arange(size) + 0.5, x4big, order)
fracs = (1 / 2, 3 / 4, -21 / 8, 333 / 16, -30885 / 128)
print("recursion: " + "  ".join(f"c{k} = {c[k]:.10g}" for k in range(5)))
print("fractions: 1/2, 3/4, -21/8, 333/16, -30885/128")
for k in range(5):
    CHECK_CLOSE(c[k], fracs[k], 1e-12, "c_k vs the exact fraction")

example("11.9", "Exact diagonalization as the referee")
print("ground energy of p^2/2 + x^2/2 + lam x^4: basis of 100 and 200 states vs second order")
known = {0.01: 0.507256205, 0.1: 0.559146327, 1.0: 0.803770651}
exact_e = {}
for lam in (0.01, 0.1, 1.0):
    e100 = qm.quartic_oscillator_levels(lam, size=100, k=1)[0]
    e200 = qm.quartic_oscillator_levels(lam, size=200, k=1)[0]
    pt1 = 0.5 + 0.75 * lam
    pt2 = pt1 - 21 / 8 * lam**2
    exact_e[lam] = e200
    print(f"  lam = {lam:<4}: exact {e200:.9f}  first {pt1:.6f}  second {pt2:.7f}  "
          f"error {pt2 - e200:+.3e}  |E100 - E200| < 1e-12: {abs(e100 - e200) < 1e-12}")
    CHECK(abs(e100 - e200) < 1e-12, "basis converged at lam = %g", lam)
    CHECK_CLOSE(e200, known[lam], 1e-9, "E0 vs the literature value")
CHECK(0.5 + 0.75 - 21 / 8 < 0, "second order is negative at lam = 1")

example("11.10", "Factorial growth of the coefficients")
print("  k    c_k              c_k/c_(k-1)   -3k")
for k in (5, 10, 15, 20, 25):
    print(f"  {k:2d}   {c[k]:+.6e}   {c[k] / c[k - 1]:+9.3f}   {-3 * k:+4d}")
for k in (20, 25):
    CHECK(abs(c[k] / c[k - 1] / (-3 * k) - 1) < 0.05, "ratio ~ -3k at k = %d", k)
k = order
bw = (-1) ** (k + 1) * math.sqrt(6) / PI**1.5 * 3**k * math.gamma(k + 0.5) * (1 - 95 / (72 * k))
print(f"c25 = {c[k]:.6e}; Bender-Wu {bw:.6e}; ratio {c[k] / bw:.4f}")
CHECK_CLOSE(c[k] / bw, 1.0, 0.005, "c_25 within 0.5% of Bender-Wu")
CHECK(all(np.sign(c[j]) == (-1) ** (j + 1) for j in range(1, order + 1)), "signs alternate")

example("11.11", "Dyson's argument: a convergent series and a divergent one")
size_c = 60
xs_, _ = qm.oscillator_basis_xp(size_c + 2)
v2 = (xs_ @ xs_)[:size_c, :size_c] / 2
cq = qm.rayleigh_schrodinger_series(np.arange(size_c) + 0.5, v2, 6)
binom = [0.5 * math.comb(1, 0)] + [0.5 * float(np.prod([(0.5 - j) for j in range(kk)]) / math.factorial(kk))
                                   for kk in range(1, 7)]
print("V = x^2/2 (spring stiffened): E0 = sqrt(1 + lam)/2")
print("  c_k: " + "  ".join(f"{t:+.9f}" for t in cq))
print("  c_k/c_(k-1) for k = 2..6: " + "  ".join(f"{cq[kk] / cq[kk - 1]:+.3f}" for kk in range(2, 7))
      + "  -> -1: radius 1")
for kk in range(2, 7):
    CHECK_CLOSE(cq[kk] / cq[kk - 1], (1.5 - kk) / kk, 1e-12, "ratio (3/2 - k)/k")
CHECK(np.allclose(cq, binom, atol=1e-12), "x^2 coefficients = binomial series of sqrt(1+lam)/2")
print("V = x^4: |c_k|^(1/k) = " + "  ".join(f"{abs(c[kk]) ** (1 / kk):.2f}" for kk in (5, 10, 15, 20, 25)))
roots = [abs(c[kk]) ** (1 / kk) for kk in (5, 10, 15, 20, 25)]
CHECK(all(roots[i] < roots[i + 1] for i in range(4)), "root test grows without bound: radius 0")
CHECK(roots[-1] > 25, "|c_25|^(1/25) > 25")

example("11.12", "Optimal truncation at lam = 0.1")
e01 = exact_e[0.1]
tms = c * 0.1 ** np.arange(order + 1)
partial = np.cumsum(tms)
print("order k, term c_k lam^k, error of the partial sum (exact 0.559146327):")
for kk in range(9):
    print(f"  {kk}: {tms[kk]:+.6f}  {partial[kk] - e01:+.6f}")
print(f"  10: partial-sum error {partial[10] - e01:+.3f}")
kbest = int(np.argmin(np.abs(tms[1:12]))) + 1
CHECK(kbest == 3, "smallest term at k = 3 ~ 1/(3 lam)")
CHECK(abs(partial[2] - e01) < abs(tms[3]) and abs(partial[3] - e01) < abs(tms[3]),
      "optimal error below the smallest term")
CHECK(abs(partial[10] - e01) > 1, "order 10 off by more than 1")

# ============================================================================
# 11.3 Degenerate perturbation theory
# ============================================================================
example("11.13", "Second order breaks down as two levels merge")
g = 0.1
print(f"H = [[0, g], [g, D]], g = {g}: ground shift, exact vs second order -g^2/D")
for d in (1.0, 0.1, 0.01, 0.001):
    ex = qm.two_level_energies(0.0, d, g)[0]
    pt = -g * g / d
    print(f"  D = {d:<5}: exact {ex:+.6f}  second order {pt:+.6f}  ratio {pt / ex:.3f}")
    CHECK_CLOSE(ex, (d - math.sqrt(d * d + 4 * g * g)) / 2, 1e-14, "closed form two-level")
CHECK_CLOSE(qm.two_level_energies(0.0, 0.0, g)[0], -g, 1e-15, "D = 0: exact shift is -g, linear in g")
CHECK_CLOSE(-g * g / 1.0 / qm.two_level_energies(0.0, 1.0, g)[0], 1.0, 0.011, "D >> g: second order good")

example("11.14", "Diagonalize inside the degenerate subspace")
H0 = np.diag([0.0, 0.0, 1.0])
V = np.array([[0.2, 0.5, 0.3], [0.5, -0.4, 0.1], [0.3, 0.1, 0.0]])
block = np.linalg.eigvalsh(V[:2, :2])
print("H0 = diag(0, 0, 1); V restricted to the degenerate pair: [[0.2, 0.5], [0.5, -0.4]]")
print(f"  first-order shifts (eigenvalues of the block): {block[0]:+.6f} {block[1]:+.6f}")
print(f"  closed form -0.1 -+ sqrt(0.34): {-0.1 - math.sqrt(0.34):+.6f} {-0.1 + math.sqrt(0.34):+.6f}")
for lam in (1e-2, 1e-3):
    w3 = np.linalg.eigvalsh(H0 + lam * V)[:2] / lam
    print(f"  lam = {lam:.0e}: exact (E - 0)/lam = {w3[0]:+.6f} {w3[1]:+.6f}")
    CHECK(np.allclose(w3, block, atol=5 * lam), "exact/lam -> block eigenvalues, error O(lam)")
CHECK_CLOSE(block[1], -0.1 + math.sqrt(0.34), 1e-14, "block eigenvalue closed form")
wv, vv = np.linalg.eigh(V[:2, :2])
vv = vv * np.sign(vv[0])
CHECK(np.allclose(vv[:, 1], [0.870, 0.493], atol=5e-4) and np.allclose(vv[:, 0], [0.493, -0.870], atol=5e-4),
      "Ex 11.11: good states 0.870|1> + 0.493|2>, 0.493|1> - 0.870|2>")
CHECK_CLOSE(vv[1, 1] / vv[0, 1], 0.566, 5e-4, "Ex 11.11: c2/c1 = 0.566")
CHECK_CLOSE(vv[1, 0] / vv[0, 0], -1.766, 5e-4, "Ex 11.11: c2/c1 = -1.766")
naive = (V[0, 0], V[1, 1])
print(f"  diagonal elements alone (wrong basis): {naive[0]:+.6f} {naive[1]:+.6f}")

example("11.15", "A square box with V = lam x y: symmetry picks the good states")
nn = 120
xg, hg = qm.grid(nn, 1.0, centered=False)
t1 = 1 / (2 * hg * hg)
T1 = sparse.diags([np.full(nn - 1, -t1), np.full(nn, 2 * t1), np.full(nn - 1, -t1)], [-1, 0, 1])
I1 = sparse.identity(nn)
H2 = (sparse.kron(T1, I1) + sparse.kron(I1, T1)).tocsc()
XX, YY = np.meshgrid(xg, xg, indexing="ij")
VV = sparse.diags((XX * YY).ravel()).tocsc()
lam = 1e-3
w0 = np.sort(eigsh(H2, k=3, sigma=0, which="LM")[0])
wl, vl = eigsh(H2 + lam * VV, k=3, sigma=0, which="LM")
order_ = np.argsort(wl)
wl, vl = wl[order_], vl[:, order_]
x12 = box_x(1, 2)
lo, hi = 0.25 - x12**2, 0.25 + x12**2
print(f"<1|x|2> = -16/(9 pi^2) = {x12:.6f}; first-order shifts of the (1,2)/(2,1) pair: 1/4 -+ <1|x|2>^2")
print(f"  closed form: {lo:.6f} {hi:.6f}")
print(f"  grid 120 x 120, lam = 1e-3: {(wl[1] - w0[1]) / lam:.6f} {(wl[2] - w0[2]) / lam:.6f}")
print(f"  ground (1,1), non-degenerate: {(wl[0] - w0[0]) / lam:.6f} (1/4)")
CHECK_CLOSE((wl[1] - w0[1]) / lam, lo, 2e-5, "lower split level")
CHECK_CLOSE((wl[2] - w0[2]) / lam, hi, 2e-5, "upper split level")
CHECK_CLOSE((wl[0] - w0[0]) / lam, 0.25, 2e-5, "ground shift 1/4")
CHECK_CLOSE(x12**2, 256 / (81 * PI**4), 1e-15, "<1|x|2>^2 = 256/(81 pi^4)")
psi_lo = vl[:, 1].reshape(nn, nn)
psi_hi = vl[:, 2].reshape(nn, nn)
sym_lo = np.sum(psi_lo * psi_lo.T) / np.sum(psi_lo**2)
sym_hi = np.sum(psi_hi * psi_hi.T) / np.sum(psi_hi**2)
print(f"  exchange symmetry <psi(x,y)|psi(y,x)>: lower {sym_lo:+.6f}, upper {sym_hi:+.6f}")
CHECK_CLOSE(sym_lo, -1.0, 1e-6, "lower state antisymmetric")
CHECK_CLOSE(sym_hi, 1.0, 1e-6, "upper state symmetric")

# --- 11.3.2 Stark effect --------------------------------------------------------
example("11.16", "Selection rules in the n = 2 shell")
Z = qm.stark_matrix_n2()
print("matrix of z in (2s, 2p0, 2p+1, 2p-1), units a0:")
for row in Z:
    print("  " + " ".join(f"{round(e, 9) + 0.0:+.6f}" for e in row))
r_int = -3 * math.sqrt(3)          # int R20 R21 r^3 dr = (1/(8 sqrt3)) (2*4! - 5!)
ang = 1 / math.sqrt(3)             # <Y00|cos(theta)|Y10>
print(f"radial integral -3 sqrt3 = {r_int:.6f}, angular 1/sqrt3 = {ang:.6f}, product {r_int * ang:.6f}")
CHECK_CLOSE(Z[0, 1], r_int * ang, 1e-9, "<2s|z|2p0> = (-3 sqrt3)(1/sqrt3) = -3")
CHECK_CLOSE((2 * 24 - 120) / (8 * math.sqrt(3)), r_int, 1e-14, "radial integral by hand")
mask = np.ones((4, 4), bool)
mask[0, 1] = mask[1, 0] = False
CHECK(np.abs(Z[mask]).max() < 1e-9, "every other element vanishes")
CHECK_CLOSE(qm.hydrogen_z_matrix_element(1, 0, 0, 2, 1, 0), 2**7.5 / 3**5, 1e-9,
            "<1s|z|2p0> = 2^7.5/3^5 a0 (closed form)")

example("11.17", "The linear Stark splitting of n = 2")
w, vec = np.linalg.eigh(Z)
print("eigenvalues of z (a0): " + " ".join(f"{round(e, 9) + 0.0:+.6f}" for e in w))
for j in (0, 3):
    s = vec[:, j] * np.sign(vec[0, j])
    print(f"  z = {w[j]:+.0f} a0: state = {s[0]:+.6f} 2s {s[1]:+.6f} 2p0")
CHECK(np.allclose(w, [-3, 0, 0, 3], atol=1e-9), "eigenvalues -3, 0, 0, +3")
CHECK(abs(abs(vec[0, 0]) - 1 / math.sqrt(2)) < 1e-9, "good states (2s -+ 2p0)/sqrt2")
CHECK(vec[0, 0] * vec[1, 0] > 0, "z = -3 a0 state is (2s + 2p0)/sqrt2")
a0 = qm.A0
for F in (1e5, 1e6, 1e7):
    print(f"  F = {F:.0e} V/m: shifts +-3 e F a0 = +-{3 * a0 * F * 1e3:.4f} meV")
a0_si = sc.hbar**2 * 4 * PI * sc.epsilon_0 / (sc.m_e * sc.e**2)
CHECK_CLOSE(3 * a0 * 1e6 * 1e3, 3 * a0_si * 1e6 * 1e3, 1e-9, "0.1588 meV at 1 MV/m, a0 from hbar, m_e, e")
CHECK_CLOSE(3 * a0 * 1e6 * 1e3, 0.1588, 5e-5, "0.1588 meV")
d_debye = 3 * sc.e * a0 / (1e-21 / sc.c)
print(f"  permanent dipole 3 e a0 = {3 * sc.e * a0:.4e} C m = {d_debye:.3f} D")
CHECK_CLOSE(d_debye, 3 * 4.80320471257e-10 * 0.529177210544e-8 / 1e-18, 1e-9, "3 e a0 in debye (Gaussian units)")

example("11.18", "The ground state: no linear effect, a quadratic one")
z11 = qm.hydrogen_z_matrix_element(1, 0, 0, 1, 0, 0)
print(f"|<1s|z|1s>| < 1e-12 a0: {abs(z11) < 1e-12} (parity)")
N = 20000
rr = np.linspace(40 / N, 40, N)
hr = rr[1] - rr[0]
u1s = 2 * rr * np.exp(-rr)
A = sparse.diags([np.full(N - 1, -0.5 / hr**2), 1 / hr**2 + 1 / rr**2 - 1 / rr + 0.5,
                  np.full(N - 1, -0.5 / hr**2)], [-1, 0, 1]).tocsc()
up = spsolve(A, -(1 / math.sqrt(3)) * rr * u1s)      # (H0 - E0) psi1 = -z psi0, p channel
e2 = (1 / math.sqrt(3)) * np.sum(u1s * rr * up) * hr
alpha = -2 * e2
print(f"first-order equation solved on a grid (20000 points to r = 40 a0): E2 = {e2:.6f} F^2, alpha = {alpha:.6f} a0^3")
shape = rr**2 * (1 + rr / 2) * np.exp(-rr)
dev = np.max(np.abs(up / np.max(np.abs(up)) + shape / np.max(shape)))
print(f"  psi1 radial shape r^2 (1 + r/2) e^-r: max deviation {dev:.1e}")
CHECK(abs(z11) < 1e-12, "<1s|z|1s> = 0")
CHECK_CLOSE(alpha, 4.5, 1e-5, "alpha = 9/2 a0^3 (closed form)")
CHECK(dev < 1e-5, "Dalgarno-Lewis shape r^2(1 + r/2)e^-r")
z12 = qm.hydrogen_z_matrix_element(1, 0, 0, 2, 1, 0)
a2p = 2 * z12**2 / (3 / 8)
print(f"  <1s|z|2p0> = {z12:.6f} a0; the 2p0 term alone gives alpha = 2|z12|^2/(E2 - E1) = {a2p:.4f} "
      f"({100 * a2p / alpha:.0f}%)")
CHECK_CLOSE(a2p, 2 * 2**15 / 3**10 / (3 / 8), 1e-9, "2p0 contribution 2^16/(3^10 3/8)")
f_au = sc.physical_constants["atomic unit of electric field"][0]
F = 1e6
shift_1s = -0.5 * alpha * (F / f_au) ** 2 * HE * 1e3
print(f"  at F = 1e6 V/m: 1s shift {shift_1s:.2e} meV, n = 2 splitting +-{3 * a0 * F * 1e3:.4f} meV, "
      f"ratio {3 * a0 * F * 1e3 / abs(shift_1s):.1e}")
CHECK_CLOSE(shift_1s, -0.5 * 4.5 * (F * a0 / HE) ** 2 / (1 / HE) * 1e3 / 1.0, 1e-6,
            "1s shift = -alpha F^2/2 with F in E_h/(e a0)")
CHECK_CLOSE(f_au, HE / a0, 1e-9, "atomic unit of field = E_h/(e a0)")

# ============================================================================
# 11.4 The variational principle
# ============================================================================
example("11.19", "Random trial states never beat the ground energy")
Hr = qm.random_hermitian(6, seed=11)
ev = np.linalg.eigvalsh(Hr)
rng = np.random.default_rng(2026)
trials = rng.normal(size=(20000, 6)) + 1j * rng.normal(size=(20000, 6))
trials /= np.linalg.norm(trials, axis=1)[:, None]
vals = np.einsum("ij,jk,ik->i", trials.conj(), Hr, trials).real
print(f"6 x 6 random Hermitian H (seed 11): E0 = {ev[0]:+.6f}, E5 = {ev[-1]:+.6f}, Tr H/6 = {np.trace(Hr).real / 6:+.6f}")
print(f"20000 random normalized trials: min <H> = {vals.min():+.6f}, mean {vals.mean():+.6f}, max {vals.max():+.6f}")
print(f"  fraction within 0.5 of E0: {np.mean(vals < ev[0] + 0.5):.4f}")
CHECK(vals.min() >= ev[0] and vals.max() <= ev[-1], "every trial inside [E0, E5]")
CHECK_CLOSE(vals.mean(), np.trace(Hr).real / 6, 0.02, "mean <H> over random states = Tr H/n")
CHECK_CLOSE(qm.expectation(Hr, np.linalg.eigh(Hr)[1][:, 0]).real, ev[0], 1e-12, "<H> in the eigenvector = E0")

example("11.20", "Stationarity: energy error ~ eps^2, state error ~ eps")
size = 12
xb, pb = qm.oscillator_basis_xp(size + 4)
Hosc = ((pb @ pb).real / 2 + xb @ xb / 2)[:size, :size]
print("oscillator, trial |0> + eps|2> (normalized):")
for eps in (0.1, 0.01):
    phi = np.zeros(size)
    phi[0], phi[2] = 1, eps
    phi /= np.linalg.norm(phi)
    de = qm.expectation(Hosc, phi).real - 0.5
    dist = np.linalg.norm(phi - np.eye(size)[0])
    print(f"  eps = {eps:<4}: state error |phi - psi0| = {dist:.6f}, energy error {de:.8f} "
          f"(2 eps^2/(1 + eps^2) = {2 * eps**2 / (1 + eps**2):.8f})")
    CHECK_CLOSE(de, 2 * eps**2 / (1 + eps**2), 1e-13, "energy error closed form")
    CHECK_CLOSE(dist, eps, 0.01 * eps, "state error ~ eps")

example("11.21", "A Gaussian trial for the quartic oscillator")
a_q, e_q = qm.gaussian_variational_ground(1.0, omega2=0.0)
e_q_exact = qm.quartic_oscillator_levels(1.0, omega2=0.0, size=200, k=3)
print(f"H = p^2/2 + x^4: a* = {a_q:.6f}, E* = {e_q:.6f}, exact {e_q_exact[0]:.6f} "
      f"(+{100 * (e_q / e_q_exact[0] - 1):.2f}%)")
print(f"  (3/4)^(1/3) = {0.75 ** (1 / 3):.6f}, (3/4)^(4/3) = {0.75 ** (4 / 3):.6f}")
print(f"  <T> = a/2 = {a_q / 2:.6f}, <V> = 3/(16a^2) = {3 / (16 * a_q**2):.6f}")
CHECK_CLOSE(a_q, 0.75 ** (1 / 3), 1e-7, "a* = (3/4)^(1/3)")
CHECK_CLOSE(e_q, 0.75 ** (4 / 3), 1e-12, "E* = (3/4)^(4/3)")
CHECK_CLOSE(e_q_exact[0], 0.667986259, 1e-9, "exact quartic E0 (literature)")
CHECK_CLOSE((a_q / 2) / (3 / (16 * a_q**2)), 2.0, 1e-6, "virial: <T> = 2<V> at the optimum")
a_a, e_a = qm.gaussian_variational_ground(0.1)
print(f"H = p^2/2 + x^2/2 + 0.1 x^4: a* = {a_a:.6f}, E* = {e_a:.6f}, exact {e01:.6f} (+{100 * (e_a / e01 - 1):.2f}%)")
CHECK(abs(0.5 - 1 / (8 * a_a**2) - 0.3 / (8 * a_a**3)) < 1e-7, "dE/da = 0 at a* (lam = 0.1)")
CHECK(e_q > e_q_exact[0] and e_a > e01, "both bounds above the exact energies")
CHECK_CLOSE(e_a, 0.560307, 5e-7, "E* = 0.560307")

example("11.22", "Many parameters: the basis as a variational family")
print("H = p^2/2 + x^4 in the first N oscillator states (Omega = 2):")
prev = math.inf
lv = []
for nb in (1, 3, 5, 9, 17, 33):
    e_n = qm.quartic_oscillator_levels(1.0, omega2=0.0, size=nb, k=1)[0]
    lv.append(e_n)
    print(f"  N = {nb:2d}: E = {e_n:.9f}   above exact by {e_n - e_q_exact[0]:.2e}")
    CHECK(e_n <= prev + 1e-15 and e_n >= e_q_exact[0] - 1e-12, "monotone upper bounds (N = %d)", nb)
    prev = e_n
CHECK_CLOSE(lv[0], float(qm.gaussian_trial_energy(1.0, 1.0, omega2=0.0)), 1e-14,
            "N = 1 is the Gaussian with a = Omega/2 = 1: E = 1/2 + 3/16")
CHECK_CLOSE(lv[0], 0.6875, 1e-14, "E(a = 1) = 11/16")

example("11.23", "Overlap and Eckart's inequality")
xq, hq, psi, e_grid = qm.quartic_ground_state_on_grid(1.0, omega2=0.0)
trial = (2 * a_q / PI) ** 0.25 * np.exp(-a_q * xq**2)
fid = (np.sum(trial * psi) * hq) ** 2
e0q, e1q, e2q = e_q_exact
eck2 = (e_q - e0q) / (e2q - e0q)
eck1 = (e_q - e0q) / (e1q - e0q)
print(f"pure quartic levels: E0 = {e0q:.6f}, E1 = {e1q:.6f}, E2 = {e2q:.6f}")
print(f"grid ground state (3000 points, L = 12): E0 = {e_grid:.6f}")
print(f"|<trial|exact>|^2 = {fid:.5f}, infidelity {1 - fid:.5f}")
print(f"Eckart bound (E* - E0)/(E2 - E0) = {eck2:.5f}; with E1 instead: {eck1:.5f}")
CHECK_CLOSE(e_grid, e0q, 5e-6, "grid ground state vs basis")
CHECK(1 - fid <= eck2, "Eckart's inequality holds")
CHECK_CLOSE(fid, 0.99842, 6e-6, "overlap 0.99842")
CHECK_CLOSE(np.sum(trial**2) * hq, 1.0, 1e-10, "trial normalized on the grid")

example("11.24", "The tails: where the Gaussian is wrong")
tail = lambda f: np.sum(f[np.abs(xq) > 2] ** 2) * hq
print(f"P(|x| > 2): exact {tail(psi):.3e}, trial {tail(trial):.3e} (x{tail(trial) / tail(psi):.1f})")
print("  x     exact |psi|^2   trial |psi|^2   ratio")
for x0 in (0.0, 1.0, 2.0, 3.0):
    i = int(np.argmin(np.abs(xq - x0)))
    print(f"  {x0:.1f}   {psi[i]**2:.4e}      {trial[i]**2:.4e}      {trial[i]**2 / psi[i]**2:.3g}")
kap = lambda xx: np.sqrt(2 * (xx**4 - e0q))
xa, xb_ = 2.5, 3.0
ia, ib = int(np.argmin(np.abs(xq - xa))), int(np.argmin(np.abs(xq - xb_)))
xx = np.linspace(xq[ia], xq[ib], 20001)
wkb = math.sqrt(kap(xq[ia]) / kap(xq[ib])) * math.exp(-np.trapezoid(kap(xx), xx))
print(f"  psi(3)/psi(2.5): grid {psi[ib] / psi[ia]:.4e}, WKB {wkb:.4e}, "
      f"exp(-sqrt2 (3^3 - 2.5^3)/3) = {math.exp(-math.sqrt(2) * (27 - 15.625) / 3):.4e}")
CHECK(tail(trial) / tail(psi) > 10, "tail probability off by more than 10")
CHECK_CLOSE(tail(psi), 1.320e-5, 0.001e-5, "exact tail 1.320e-5")
CHECK_CLOSE(psi[ib] / psi[ia] / wkb, 1.0, 0.01, "grid tail vs WKB to 1%")

example("11.25", "Helium at first order")
e_pt1 = qm.helium_variational_energy(2.0)
e_meas = -(24.587387 + 54.417765)                       # NIST ionization energies (eV)
print(f"E(0) = -Z^2 = -4 hartree = {-4 * HE:.2f} eV (no repulsion)")
print(f"<1/r12> at zeta = Z = 2: 5Z/8 = {5 * 2 / 8:.3f} hartree = {5 / 4 * HE:.2f} eV")
print(f"first order: {e_pt1:.6f} hartree = {e_pt1 * HE:.2f} eV; measured {e_meas:.3f} eV")
CHECK_CLOSE(e_pt1, -4 + 5 / 4, 1e-15, "-Z^2 + 5Z/8")
CHECK_CLOSE(e_pt1 * HE, -74.83, 0.005, "-74.83 eV")
r, dx = qm.log_grid(4000)
rho2 = (2 * 2**1.5 * r * np.exp(-2 * r)) ** 2
j2 = float(np.sum(rho2 * qm.hartree_potential(r, dx, rho2) * r) * dx)
print(f"  <1/r12> by the Hartree integral on the log grid: {j2:.6f}")
CHECK_CLOSE(j2, 1.25, 5e-6, "numerical <1/r12> = 5/4 at zeta = 2")

example("11.26", "Screening: the best exponent")
res = optimize.minimize_scalar(qm.helium_variational_energy, bounds=(1, 2), method="bounded",
                               options={"xatol": 1e-10})
zeta = 27 / 16
e_var = qm.helium_variational_energy(zeta)
rho = (2 * zeta**1.5 * r * np.exp(-zeta * r)) ** 2
j_num = float(np.sum(rho * qm.hartree_potential(r, dx, rho) * r) * dx)
print(f"zeta* = {res.x:.6f} (27/16 = {27 / 16:.6f}), E* = {e_var:.6f} hartree = {e_var * HE:.2f} eV")
print(f"  parts at zeta*: kinetic {zeta**2:.6f}, nuclear {-4 * zeta:.6f}, repulsion {5 * zeta / 8:.6f}")
print(f"  <1/r12> by the Hartree integral: {j_num:.6f} (5 zeta/8 = {5 * zeta / 8:.6f})")
CHECK_CLOSE(res.x, 27 / 16, 1e-7, "zeta* = Z - 5/16")
CHECK_CLOSE(e_var, -(27 / 16) ** 2, 1e-14, "E* = -(27/16)^2")
CHECK_CLOSE(e_var * HE, -77.49, 0.005, "-77.49 eV")
CHECK_CLOSE(j_num, 5 * zeta / 8, 3e-6, "<1/r12> = 5 zeta/8")
CHECK_CLOSE(zeta**2, -e_var, 1e-14, "virial: <T> = -E")

example("11.27", "Hartree-Fock: the best single orbital")
e_hf1, eps1, it1 = qm.helium_hartree(n=3999)
e_hf2, eps2, it2 = qm.helium_hartree(n=7999)
e_hf, eps = (4 * e_hf2 - e_hf1) / 3, (4 * eps2 - eps1) / 3
print(f"helium_hartree, 4000 intervals: E = {e_hf1:.7f}, eps = {eps1:.6f}")
print(f"helium_hartree, 8000 intervals: E = {e_hf2:.7f}, eps = {eps2:.6f}")
print(f"Richardson (4 E_8000 - E_4000)/3: E_HF = {e_hf:.7f} hartree = {e_hf * HE:.2f} eV, eps_1s = {eps:.5f}")
print(f"  Koopmans: -eps_1s = {-eps * HE:.2f} eV vs measured first ionization 24.59 eV")
CHECK_CLOSE(e_hf, -2.8616800, 1e-7, "Clementi-Roetti HF limit")
CHECK_CLOSE(eps, -0.917956, 2e-5, "HF orbital energy -0.917956")
CHECK(abs(e_hf2 - e_hf) < abs(e_hf1 - e_hf) / 3.5, "grid error falls ~4x per halving (O(dx^2))")
CHECK_CLOSE(-eps * HE, 24.98, 0.005, "Koopmans 24.98 eV")

example("11.28", "Correlation energy and the measured energy")
e_exact = -2.903724377                                  # nonrelativistic, infinite nuclear mass
ladder = [("zeroth order (no repulsion)", -4.0), ("first order, zeta = 2", e_pt1),
          ("variational, zeta = 27/16", e_var), ("Hartree-Fock", e_hf),
          ("exact nonrelativistic", e_exact), ("measured", e_meas / HE)]
for name, e in ladder:
    print(f"  {name:28s} {e:+.6f} hartree  {e * HE:+8.3f} eV")
print(f"correlation energy E_exact - E_HF = {e_exact - e_hf:.5f} hartree = {(e_exact - e_hf) * HE:.3f} eV")
print(f"measured - exact nonrelativistic = {e_meas - e_exact * HE:+.4f} eV")
CHECK(e_pt1 > e_var > e_hf > e_exact, "variational ordering")
CHECK_CLOSE(e_exact - e_hf, -0.04204, 5e-6, "correlation energy")
CHECK_CLOSE(e_meas, e_exact * HE, 0.02, "measured vs nonrelativistic within 0.02 eV")
CHECK_CLOSE((e_exact - e_hf) / e_exact, 0.01448, 5e-5, "correlation is 1.4% of the total")

# ============================================================================
print("\n--- Exercise answers")
# Ex 11.1: fourth-order coefficient of the two-level model = +1
CHECK_CLOSE(c2[4], 1.0, 1e-12, "Ex 11.1: c4 = +1")
# Ex 11.3: electron in a 1 nm well, F = 1e7 V/m
L = 1e-9
unit = sc.hbar**2 / (sc.m_e * L**2) / sc.e                         # eV
first = sc.e * 1e7 * L / 2 / sc.e * 1e3                             # meV
second = e2s[1] * (1e7 * L) ** 2 / unit                            # eV, (eFL)^2/unit, eFL in eV
print(f"Ex 11.3: unit {unit:.4f} eV, first order {first:.2f} meV, second order {second:.2e} eV")
CHECK_CLOSE(first, 5.0, 1e-12, "Ex 11.3: eFL/2 = 5 meV")
CHECK_CLOSE(second, -2.88e-6, 0.01e-6, "Ex 11.3: second order -2.88e-6 eV")
CHECK_CLOSE(unit, 0.0762, 0.0001 / 0.0762, "Ex 11.3: hbar^2/(m L^2) = 0.0762 eV")
CHECK_CLOSE(PI**2 / 2 * unit, 0.376, 0.0005 / 0.376, "Ex 11.3: E1 = 0.376 eV")
# Ex 11.5: second-order bound |E2| <= Var(V)/(E1 - E0) in the tilted box
var = 1 / 12 - 1 / (2 * PI**2)
bound = var / (box_e(2) - box_e(1))
print(f"Ex 11.5: Var(x) = {var:.6f}, bound {bound:.7f}, |E2| = {abs(e2s[1]):.7f}")
CHECK(abs(e2s[1]) <= bound, "Ex 11.5: |E2| <= Var(V)/gap")
CHECK_CLOSE(var, 0.5 - 0.25 - 0 + (1 / 3 - 1 / (2 * PI**2)) - 0.5 + 0.25 - 1 / 3 + 1 / 12, 1e-15,
            "Ex 11.5: Var = 1/12 - 1/(2 pi^2)")
CHECK_CLOSE(np.trapezoid(2 * np.sin(PI * xs) ** 2 * xs**2, xs) - 0.25, var, 1e-10,
            "Ex 11.5: Var(x) by quadrature")
for n in (1, 2, 3):
    CHECK_CLOSE(np.trapezoid(2 * np.sin(n * PI * xs) ** 2 * xs**2, xs), 1 / 3 - 1 / (2 * n * n * PI**2), 1e-10,
                "Ex 11.2: <x^2>_n = 1/3 - 1/(2 n^2 pi^2)")
# Ex 11.7: first-order shift of n = 1
c1 = qm.rayleigh_schrodinger_series(np.arange(size_c) + 0.5, quartic_x4(size_c), 1, state=1)
print(f"Ex 11.7: first-order shift of n = 1: {c1[1]:.6f} lam")
CHECK_CLOSE(c1[1], 15 / 4, 1e-12, "Ex 11.7: 15/4")
# Ex 11.8: lam where second order crosses zero
lam0 = (0.75 + math.sqrt(0.75**2 + 4 * 21 / 8 * 0.5)) / (2 * 21 / 8)
print(f"Ex 11.8: second order vanishes at lam = {lam0:.5f}")
CHECK_CLOSE(0.5 + 0.75 * lam0 - 21 / 8 * lam0**2, 0.0, 1e-14, "Ex 11.8: root")
CHECK_CLOSE(lam0, 0.60208, 5e-6, "Ex 11.8: 0.60208")
# Ex 11.9: optimal truncation at lam = 0.05
e005 = qm.quartic_oscillator_levels(0.05, size=200, k=1)[0]
t005 = c * 0.05 ** np.arange(order + 1)
kb = int(np.argmin(np.abs(t005[1:20]))) + 1
err = np.cumsum(t005)[kb - 1] - e005
print(f"Ex 11.9: lam = 0.05: E0 = {e005:.9f}, smallest term at k = {kb} ({t005[kb]:+.2e}), "
      f"error of the sum to k = {kb - 1}: {err:+.2e}")
CHECK(kb in (6, 7), "Ex 11.9: optimal order ~ 1/(3 lam) = 6.7")
CHECK(abs(err) < abs(t005[kb]), "Ex 11.9: error below the smallest term")
CHECK_CLOSE(abs(partial[2] - e01) / abs(err), 20.5, 0.03, "Ex 11.9: best accuracy improves ~twentyfold")
CHECK_CLOSE(abs(err), 5.1e-4, 0.02, "Ex 11.9: error 5.1e-4")
# Ex 11.12: (1,3)/(3,1) pair: no first-order splitting
CHECK(box_x(1, 3) == 0.0, "Ex 11.12: <1|x|3> = 0")
w5 = np.sort(eigsh(H2 + lam * VV, k=6, sigma=0, which="LM")[0])
w50 = np.sort(eigsh(H2, k=6, sigma=0, which="LM")[0])
print(f"Ex 11.12: (1,3)/(3,1) shifts: {(w5[4] - w50[4]) / lam:.6f} {(w5[5] - w50[5]) / lam:.6f}")
CHECK(abs((w5[4] - w50[4]) / lam - 0.25) < 1e-4 and abs((w5[5] - w50[5]) / lam - 0.25) < 1e-4,
      "Ex 11.12: both shift by 1/4")
# Ex 11.14: field where the n = 2 Stark splitting equals the 2p fine structure 4.53e-5 eV
f_fs = 4.53e-5 / (6 * a0)
print(f"Ex 11.14: 6 e F a0 = 4.53e-5 eV at F = {f_fs:.2e} V/m")
CHECK_CLOSE(f_fs, 1.43e5, 0.005e5, "Ex 11.14: 1.43e5 V/m")
# the Lamb shift (1057.8 MHz) separates the pair 2s1/2, 2p1/2
lamb_ev = qm.H_PLANCK * 1.0578e9 / qm.EV
f_lamb = lamb_ev / (6 * a0)
print(f"Ex 11.14: Lamb shift {lamb_ev:.2e} eV; 6 e F a0 equals it at F = {f_lamb:.2e} V/m, {f_fs / f_lamb:.1f} times weaker")
CHECK_CLOSE(lamb_ev, 4.4e-6, 0.03, "Ex 11.14: Lamb shift ~4.4e-6 eV")
CHECK(8 < f_fs / f_lamb < 12, "Ex 11.14: about ten times weaker field")
# Ex 11.15: Gaussian trial for hydrogen
rh = optimize.minimize_scalar(lambda al: 1.5 * al - 2 * math.sqrt(2 * al / PI), bounds=(0.01, 2),
                              method="bounded", options={"xatol": 1e-10})
print(f"Ex 11.15: alpha* = {rh.x:.6f}, E = {rh.fun:.6f} hartree ({100 * (rh.fun / -0.5 - 1):+.1f}%)")
CHECK_CLOSE(rh.x, 8 / (9 * PI), 1e-7, "Ex 11.15: alpha* = 8/(9 pi)")
CHECK_CLOSE(rh.fun, -4 / (3 * PI), 1e-12, "Ex 11.15: E = -4/(3 pi)")
CHECK_CLOSE(-4 / (3 * PI), -0.424413, 5e-7, "Ex 11.15: -0.424413")
CHECK_CLOSE(rh.fun / -0.5, 0.85, 0.002, "Ex 11.15: 15% above -1/2")
# Ex 11.16: exponential trial for the harmonic oscillator
rx = optimize.minimize_scalar(lambda a: a * a / 2 + 1 / (4 * a * a), bounds=(0.1, 3), method="bounded",
                              options={"xatol": 1e-10})
xs2 = np.linspace(-30, 30, 600001)
aa = 2 ** -0.25
ps = math.sqrt(aa) * np.exp(-aa * np.abs(xs2))
print(f"Ex 11.16: a* = {rx.x:.6f}, E = {rx.fun:.6f}; <x^2> by quadrature {np.trapezoid(ps**2 * xs2**2, xs2):.6f}")
CHECK_CLOSE(rx.fun, math.sqrt(2) / 2, 1e-12, "Ex 11.16: E = 1/sqrt2")
CHECK_CLOSE(rx.fun / 0.5 - 1, 0.41, 0.01, "Ex 11.16: 41% above 1/2")
CHECK_CLOSE(np.trapezoid(ps**2 * xs2**2, xs2), 1 / (2 * aa * aa), 1e-8, "Ex 11.16: <x^2> = 1/(2a^2)")
# Ex 11.18: Eckart with E1
print(f"Ex 11.18: (E* - E0)/(E1 - E0) = {eck1:.5f}, (E* - E0)/(E2 - E0) = {eck2:.5f}")
CHECK(eck1 > eck2, "Ex 11.18: E1 gives a weaker bound")
CHECK_CLOSE(e1q - e0q, 1.73, 0.005 / 1.73, "Ex 11.18: E1 - E0 = 1.73")
CHECK_CLOSE(e2q - e0q, 4.03, 0.005 / 4.03, "Ex 11.18: E2 - E0 = 4.03")
# Ex 11.20: H-
rz = optimize.minimize_scalar(lambda zt: qm.helium_variational_energy(zt, z=1), bounds=(0.1, 1.5),
                              method="bounded", options={"xatol": 1e-10})
print(f"Ex 11.20: H-: zeta* = {rz.x:.6f}, E = {rz.fun:.6f} hartree (H + e: -0.5)")
CHECK_CLOSE(rz.fun, -(11 / 16) ** 2, 1e-12, "Ex 11.20: -(11/16)^2")
CHECK(rz.fun > -0.5, "Ex 11.20: no binding from the trial")

# numbers the prose derives from the examples
CHECK_CLOSE(d_debye / 1.85, 4.1, 0.01, "3 e a0 is about four times water's 1.85 D")
CHECK_CLOSE(2 * x12**2, 0.065, 0.001 / 0.065, "(1,2)/(2,1) splitting 2s = 0.065")
CHECK_CLOSE((-0.1 * 0.1 / 0.1) / qm.two_level_energies(0.0, 0.1, 0.1)[0], (1 + math.sqrt(5)) / 2, 1e-12,
            "D = g: second order off by 62% (golden ratio)")
CHECK_CLOSE((e_var - e_pt1) * HE, -2.66, 0.005 / 2.66, "screening gains 2.66 eV")
CHECK_CLOSE((e_hf - e_var) * HE, -0.38, 0.005 / 0.38, "Hartree-Fock gains 0.38 eV")
CHECK_CLOSE((e_pt1 * HE) - e_meas, 4.2, 0.05 / 4.2, "first order 4.2 eV short")
CHECK_CLOSE(-4 * HE - e_meas, -29.8, 0.1 / 29.8, "no repulsion: off by ~30 eV")
CHECK(1.25 / 2.903724 > 0.40, "repulsion over 40% of the total energy")
CHECK_CLOSE((partial[2] - e01) / (0.5 + 0.75 * 0.1 - 21 / 8 * 0.01 - e01), 1.0, 1e-12, "second-order error at 0.1")
CHECK_CLOSE(abs(partial[2] - e01) / e01, 0.0186, 0.0005 / 0.0186, "second order 2% low at lam = 0.1")
CHECK_CLOSE(abs(partial[2] - e01) / (e_a - e01), 9.0, 0.02, "Gaussian bound error ~9x smaller than second order")
CHECK_CLOSE(e_q_exact[0] - e_grid, 1.5e-6, 0.05, "grid energy 1.5e-6 below the basis value")
CHECK_CLOSE(abs(partial[10] - e01) / e01, 3.29, 0.01, "order 10 off by more than three times the energy")

sys.exit(book_finish(11))
