"""ch03.py - Chapter 3 of the Advanced Quantum Mechanics book: adding angular
momenta, Clebsch-Gordan coefficients, 3j symbols, tensor operators, the
Wigner-Eckart and projection theorems, Lande factors and the convention traps.

Every number the chapter quotes is printed here and checked against an
independent value: a hand computation, a closed form, Racah's formula or a
second method. Angular momenta are in units of hbar; the Zeeman numbers are
in GHz with CODATA 2022 constants.

    python3 ch03.py        (or: make -C advanced-quantum-mechanics book-check CH=3)
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import aqm

from fractions import Fraction
from itertools import product

from scipy import constants as sc


# --- helpers ------------------------------------------------------------------

def ms(j):
    """m = j, j-1, ..., -j (the order of the module's bases)."""
    return [j - k for k in range(int(round(2 * j)) + 1)]


def js(j):
    """1/2, 1, 3/2 ... as text."""
    return f"{int(round(2 * j))}/2" if abs(2 * j - round(2 * j)) < 1e-9 and int(round(2 * j)) % 2 else f"{int(round(j))}"


def mstr(m):
    s = js(abs(m))
    return ("-" if m < 0 else "+") + s if m != 0 else "0"


def total_j(j1, j2):
    """Components of J = J1 x I + I x J2 and of J1, J2 on the product space."""
    a = aqm.angular_momentum_matrices(j1)
    b = aqm.angular_momentum_matrices(j2)
    d1, d2 = a[0].shape[0], b[0].shape[0]
    big = [aqm.kron(x, np.eye(d2)) + aqm.kron(np.eye(d1), y) for x, y in zip(a, b)]
    one = [aqm.kron(x, np.eye(d2)) for x in a]
    two = [aqm.kron(np.eye(d1), y) for y in b]
    return big, one, two


def sq(ops):
    return sum(o @ o for o in ops)


def fact(x):
    return math.factorial(int(round(x)))


def racah_terms(j1, m1, j2, m2, bj, bm):
    """Racah's closed form, returned as (prefactor^2 as a Fraction, list of (k, term))."""
    pre2 = Fraction(int(round(2 * bj + 1)) * fact(bj + j1 - j2) * fact(bj - j1 + j2) * fact(j1 + j2 - bj),
                    fact(j1 + j2 + bj + 1))
    pre2 *= fact(bj + bm) * fact(bj - bm) * fact(j1 - m1) * fact(j1 + m1) * fact(j2 - m2) * fact(j2 + m2)
    terms = []
    for k in range(0, int(round(j1 + j2 - bj)) + 1):
        args = [j1 + j2 - bj - k, j1 - m1 - k, j2 + m2 - k, bj - j2 + m1 + k, bj - j1 - m2 + k]
        if min(args) < -1e-9:
            continue
        den = fact(k)
        for a in args:
            den *= fact(a)
        terms.append((k, Fraction((-1) ** k, den)))
    return pre2, terms


def racah_cg(j1, m1, j2, m2, bj, bm):
    """<j1 m1; j2 m2|J M> from Racah's formula (independent of the module)."""
    if abs(m1 + m2 - bm) > 1e-9 or not (abs(j1 - j2) - 1e-9 <= bj <= j1 + j2 + 1e-9):
        return 0.0
    if abs(m1) > j1 + 1e-9 or abs(m2) > j2 + 1e-9 or abs(bm) > bj + 1e-9:
        return 0.0
    pre2, terms = racah_terms(j1, m1, j2, m2, bj, bm)
    return math.sqrt(pre2) * float(sum(t for _, t in terms))


def racah_3j(a, b, c, ma, mb, mc):
    """3j symbol from Racah's CG formula and the defining relation."""
    phase = (-1) ** int(round(a - b - mc))
    return phase * racah_cg(a, ma, b, mb, c, -mc) / math.sqrt(2 * c + 1)


def n_pairs(j1, j2, bm):
    """Number of (m1, m2) with m1 + m2 = M, by the trapezoid formula (independent of any loop over m)."""
    if abs(bm) > j1 + j2 + 1e-9:
        return 0
    return int(round(min(j1 + j2 - abs(bm), 2 * min(j1, j2)))) + 1


def jvals(j1, j2):
    out, j = [], j1 + j2
    while j >= abs(j1 - j2) - 1e-9:
        out.append(j)
        j -= 1
    return out


JS = [0.5, 1, 1.5, 2]

# The (l = 1) x (s = 1/2) system used throughout Sub chapters 3.3 and 3.4.
LX, LY, LZ = (aqm.kron(o, np.eye(2)) for o in aqm.angular_momentum_matrices(1))
SX, SY, SZ = (aqm.kron(np.eye(3), o) for o in aqm.angular_momentum_matrices(0.5))
JX, JY, JZ = LX + SX, LY + SY, LZ + SZ
C12, LAB12 = aqm.coupled_basis(1, 0.5)
LQ = {q: C12.T @ op @ C12 for q, op in aqm.spherical_components(LX, LY, LZ).items()}
SQ = {q: C12.T @ op @ C12 for q, op in aqm.spherical_components(SX, SY, SZ).items()}
JQ = {q: C12.T @ op @ C12 for q, op in aqm.spherical_components(JX, JY, JZ).items()}


def reduced_elements(tq, labels, k=1):
    """Divide every element by its CG/sqrt(2J'+1): {(J', J): [ratios]}, largest forbidden element."""
    blocks, forbidden, counts = {}, 0.0, {}
    for q, mat in tq.items():
        for a, (jp, mp) in enumerate(labels):
            for b, (jj, mm) in enumerate(labels):
                counts[(jp, jj)] = counts.get((jp, jj), 0) + 1
                cg = aqm.clebsch_gordan(jj, mm, k, q, jp, mp)
                if abs(cg) > 1e-9:
                    blocks.setdefault((jp, jj), []).append(mat[a, b].real * math.sqrt(2 * jp + 1) / cg)
                else:
                    forbidden = max(forbidden, abs(mat[a, b]))
    return blocks, forbidden, counts


# =============================================================================
# 3.1 Two bases for one space
# =============================================================================

example("3.1", "The total J obeys the algebra")
for j1, j2 in [(1, 0.5), (1.5, 2)]:
    big, _, _ = total_j(j1, j2)
    jx, jy, jz = big
    res = max(np.max(np.abs(aqm.commutator(jx, jy) - 1j * jz)),
              np.max(np.abs(aqm.commutator(jy, jz) - 1j * jx)),
              np.max(np.abs(aqm.commutator(jz, jx) - 1j * jy)))
    w = np.linalg.eigvalsh(sq(big))
    vals = sorted({round(float(x), 6) for x in w}, reverse=True)
    mult = [int(np.sum(np.abs(w - v) < 1e-6)) for v in vals]
    print(f"{js(j1)} x {js(j2)}: dimension {len(w)}; max |[J_x, J_y] - i J_z| (and cyclic) "
          f"{'< 1e-13' if res < 1e-13 else res}")
    print("  J^2 eigenvalues: " + ", ".join(f"{v:g} (x{n})" for v, n in zip(vals, mult))
          + "  ->  J = " + ", ".join(js(j) for j in jvals(j1, j2)))
    CHECK(res < 1e-13, "J obeys the angular-momentum algebra")
    CHECK(len(vals) == len(jvals(j1, j2)), "one J^2 eigenvalue per allowed J")
    for v, n, j in zip(vals, mult, jvals(j1, j2)):
        CHECK_CLOSE(v, j * (j + 1), 1e-6, f"J^2 eigenvalue J(J+1) for J = {j}")
        CHECK(n == int(round(2 * j + 1)), "multiplicity 2J+1 for J = %g", j)

example("3.2", "J^2 is not diagonal in the product basis")
big, one, two = total_j(0.5, 0.5)
j2op = sq(big).real
print("basis |up up>, |up dn>, |dn up>, |dn dn>; J^2 =")
for row in j2op:
    print("  " + "  ".join(f"{x:+.4f}" for x in row))
comm = aqm.commutator(sq(big), one[2])
print(f"max |[J^2, J1z]| = {np.max(np.abs(comm)):.6f};  max |[J^2, J1^2]| = "
      f"{np.max(np.abs(aqm.commutator(sq(big), sq(one)))):.1f};  max |[J^2, J_z]| = "
      f"{np.max(np.abs(aqm.commutator(sq(big), big[2]))):.1f}")
want = 1.5 * np.eye(4) + 2 * aqm.heisenberg_dimer(1.0).real        # J^2 = 3/2 + 2 S1.S2
CHECK(np.allclose(j2op, want, atol=1e-14), "J^2 = 3/2 + 2 S1.S2 (heisenberg_dimer)")
CHECK(np.allclose(j2op, [[2, 0, 0, 0], [0, 1, 1, 0], [0, 1, 1, 0], [0, 0, 0, 2]], atol=1e-14),
      "J^2 matrix by hand")
CHECK_CLOSE(np.max(np.abs(comm)), 1.0, 1e-14, "[J^2, J1z] has entries of size 1")
CHECK(np.max(np.abs(aqm.commutator(sq(big), sq(one)))) < 1e-14, "[J^2, J1^2] = 0")
CHECK(np.max(np.abs(aqm.commutator(sq(big), big[2]))) < 1e-14, "[J^2, J_z] = 0")

example("3.3", "Counting states with each M")
j1, j2 = 2, 1.5
counts = {}
for m1 in ms(j1):
    for m2 in ms(j2):
        counts[m1 + m2] = counts.get(m1 + m2, 0) + 1
mlist = sorted(counts, reverse=True)
print(f"j1 = 2, j2 = 3/2: M     " + " ".join(f"{mstr(m):>5}" for m in mlist))
print(f"   product states n(M)  " + " ".join(f"{counts[m]:>5d}" for m in mlist))
new = [counts[m] - counts.get(m + 1, 0) for m in mlist]
print(f"   n(M) - n(M+1), M > 0 " + " ".join(f"{n:>5d}" if m > 0 else f"{'.':>5}" for m, n in zip(mlist, new)))
starts = [m for m, n in zip(mlist, new) if n > 0]
print("   multiplets start at M = J = " + ", ".join(js(m) for m in starts))
CHECK(starts == jvals(j1, j2), "multiplets start at J = 7/2, 5/2, 3/2, 1/2")
CHECK([counts[m] for m in mlist] == [1, 2, 3, 4, 4, 3, 2, 1], "n(M) staircase")
print("dimension check  (2j1+1)(2j2+1) = sum over J of (2J+1):")
for a, b in [(0.5, 0.5), (1, 1), (2, 1.5), (3, 2)]:
    parts = [int(round(2 * j + 1)) for j in jvals(a, b)]
    lhs = int(round((2 * a + 1) * (2 * b + 1)))
    print(f"  {js(a)} x {js(b)}: {lhs} = " + " + ".join(str(p) for p in parts))
    CHECK(lhs == sum(parts), "dimension count for %g x %g", a, b)

example("3.4", "Two spins one-half: triplet and singlet")
c, labels = aqm.coupled_basis(0.5, 0.5)
names = ["|up up>", "|up dn>", "|dn up>", "|dn dn>"]
for k, (bj, bm) in enumerate(labels):
    terms = " ".join(f"{c[i, k]:+.6f} {names[i]}" for i in range(4) if abs(c[i, k]) > 1e-12)
    print(f"|{js(bj)}, {mstr(bm)}> = {terms}")
r2 = 1 / math.sqrt(2)
want = np.array([[1, 0, 0, 0], [0, r2, r2, 0], [0, 0, 0, 1], [0, r2, -r2, 0]]).T
CHECK(np.allclose(c, want, atol=1e-14), "triplet and singlet as in the first course")

example("3.5", "1 x 1/2 by hand")
big, _, _ = total_j(1, 0.5)
jminus = (big[0] - 1j * big[1]).real
top = np.zeros(6)
top[0] = 1.0                                           # |1, up>  (m1 slow, m2 fast)
low = jminus @ top
print(f"J- |1,up> = {low[1]:.6f} |1,dn> + {low[2]:.6f} |0,up>   (norm^2 = {low @ low:.6f})")
low = low / np.linalg.norm(low)
other = np.array([0, low[2], -low[1], 0, 0, 0])        # orthogonal in the M = 1/2 subspace
other *= np.sign(other[1])                             # Condon-Shortley: |1,dn> coefficient > 0
print(f"|3/2, +1/2> = {low[1]:+.6f} |1,dn> {low[2]:+.6f} |0,up>")
print(f"|1/2, +1/2> = {other[1]:+.6f} |1,dn> {other[2]:+.6f} |0,up>")
c, labels = aqm.coupled_basis(1, 0.5)
CHECK_CLOSE(low[1], math.sqrt(1 / 3), 1e-14, "<1 1; 1/2 -1/2|3/2 1/2> = sqrt(1/3)")
CHECK_CLOSE(low[2], math.sqrt(2 / 3), 1e-14, "<1 0; 1/2 1/2|3/2 1/2> = sqrt(2/3)")
CHECK_CLOSE(other[1], math.sqrt(2 / 3), 1e-14, "<1 1; 1/2 -1/2|1/2 1/2> = sqrt(2/3)")
CHECK_CLOSE(other[2], -math.sqrt(1 / 3), 1e-14, "<1 0; 1/2 1/2|1/2 1/2> = -sqrt(1/3)")
CHECK(np.allclose(c[:, labels.index((1.5, 0.5))], low, atol=1e-13), "module column |3/2,1/2>")
CHECK(np.allclose(c[:, labels.index((0.5, 0.5))], other, atol=1e-13), "module column |1/2,1/2>")
CHECK_CLOSE(np.dot(top, top) * 3, 3.0, 1e-15, "norm^2 of J-|1,up> is j(j+1)-m(m-1) = 3")

example("3.6", "Two signs for one eigenvector")
idx = [1, 2]                                           # |1,dn>, |0,up>: the M = 1/2 subspace
sub = sq(big).real[np.ix_(idx, idx)]
w, v = np.linalg.eigh(sub)
vec = v[:, 0] * np.sign(v[0, 0])
print("M = +1/2 subspace of 1 x 1/2 (basis |1,dn>, |0,up>):")
print(f"  J^2 = [[{sub[0, 0]:.6f}, {sub[0, 1]:.6f}], [{sub[1, 0]:.6f}, {sub[1, 1]:.6f}]]")
print(f"  eigenvalues {w[0]:.6f} (J = 1/2) and {w[1]:.6f} (J = 3/2)")
print(f"  J = 1/2 eigenvector: +/-({vec[0]:+.6f}, {vec[1]:+.6f}); Condon-Shortley keeps the + sign")
CHECK_CLOSE(sub[0, 0], 2 + 0.75 - 1, 1e-14, "diagonal 1.75 = l(l+1) + s(s+1) + 2 m1 m2")
CHECK_CLOSE(sub[1, 1], 2 + 0.75, 1e-14, "diagonal 2.75")
CHECK_CLOSE(sub[0, 1], math.sqrt(2), 1e-14, "off-diagonal sqrt 2")
CHECK_CLOSE(w[0], 0.75, 1e-14, "eigenvalue 3/4")
CHECK_CLOSE(w[1], 3.75, 1e-14, "eigenvalue 15/4")
CHECK(np.allclose(vec, [math.sqrt(2 / 3), -math.sqrt(1 / 3)], atol=1e-14), "J = 1/2 eigenvector")

example("3.7", "Selected coefficients")
sel = [((1, 1, 1, -1, 0, 0), 1 / math.sqrt(3), "1/sqrt 3"), ((1, 0, 1, 0, 0, 0), -1 / math.sqrt(3), "-1/sqrt 3"),
       ((0.5, 0.5, 0.5, -0.5, 1, 0), 1 / math.sqrt(2), "1/sqrt 2"),
       ((1, 0, 0.5, 0.5, 1.5, 0.5), math.sqrt(2 / 3), "sqrt(2/3)")]
for args, want, text in sel:
    got = aqm.clebsch_gordan(*args)
    a = args
    print(f"<{js(a[0])} {mstr(a[1])}; {js(a[2])} {mstr(a[3])}|{js(a[4])} {mstr(a[5])}> = {got:+.8f}"
          f"   closed form {text} = {want:+.8f}")
    CHECK_CLOSE(got, want, 1e-13, f"CG {args}")
print(f"forbidden: <1 1; 1 0|1 0> = {aqm.clebsch_gordan(1, 1, 1, 0, 1, 0):.1f} (m1 + m2 != M), "
      f"<1/2 1/2; 1/2 1/2|0 1> = {aqm.clebsch_gordan(0.5, 0.5, 0.5, 0.5, 0, 1):.1f} (|M| > J), "
      f"<1 0; 1 0|3 0> = {aqm.clebsch_gordan(1, 0, 1, 0, 3, 0):.1f} (triangle)")
CHECK(aqm.clebsch_gordan(1, 1, 1, 0, 1, 0) == 0.0 and aqm.clebsch_gordan(1, 0, 1, 0, 3, 0) == 0.0
      and aqm.clebsch_gordan(0.5, 0.5, 0.5, 0.5, 0, 1) == 0.0, "selection rules give exact zeros")

example("3.8", "The 1 x 1/2 table")
c, labels = aqm.coupled_basis(1, 0.5)
rows = [(m1, m2) for m1 in ms(1) for m2 in ms(0.5)]
print("  m1, m2  | " + " ".join(f"{js(bj) + ',' + mstr(bm):>10}" for bj, bm in labels))
for i, (m1, m2) in enumerate(rows):
    print(f"  {mstr(m1):>2}, {mstr(m2):>4} | " + " ".join(f"{(c[i, k] if abs(c[i, k]) > 1e-14 else 0.0):>+10.6f}" for k in range(6)))
nz = int(np.sum(np.abs(c) > 1e-12))
orth = max(np.max(np.abs(c.T @ c - np.eye(6))), np.max(np.abs(c @ c.T - np.eye(6))))
print(f"nonzero entries {nz} = 1 + 4 + 4 + 1;  max |C^T C - I|, |C C^T - I| "
      f"{'< 1e-14' if orth < 1e-14 else orth}")
CHECK(nz == 10, "10 nonzero entries")
CHECK(orth < 1e-14, "C is orthogonal both ways")
CHECK(all(abs(c[i, k]) < 1e-14 for i, (m1, m2) in enumerate(rows) for k, (bj, bm) in enumerate(labels)
          if abs(m1 + m2 - bm) > 1e-9), "entries vanish unless m1 + m2 = M")

# =============================================================================
# 3.2 Computing the coefficients
# =============================================================================

example("3.9", "The top-M subspaces of 3/2 x 2")
big, one, _ = total_j(1.5, 2)
j2op = sq(big).real
mtot = np.real(np.diag(big[2]))
for bj in jvals(1.5, 2):
    idx = np.flatnonzero(np.abs(mtot - bj) < 1e-9)
    w = np.linalg.eigvalsh(j2op[np.ix_(idx, idx)])
    print(f"M = {js(bj)}: subspace dimension {len(idx)}, J^2 eigenvalues "
          + ", ".join(f"{x:.4f}" for x in w) + f"; picked J(J+1) = {bj * (bj + 1):.4f}")
    want = sorted(j * (j + 1) for j in jvals(1.5, 2) if j >= bj - 1e-9)
    CHECK(np.allclose(w, want, atol=1e-12), "top-M eigenvalues are J(J+1) for J >= M")
    CHECK(int(np.sum(np.abs(w - bj * (bj + 1)) < 1e-6)) == 1, "J(J+1) is non-degenerate there")

example("3.10", "Residuals of all sixteen tables")
worst = {"J2": 0.0, "Jz": 0.0, "Jminus": 0.0, "orth": 0.0}
for j1, j2 in product(JS, JS):
    big, _, _ = total_j(j1, j2)
    c, labels = aqm.coupled_basis(j1, j2)
    jjs = np.array([bj * (bj + 1) for bj, _ in labels])
    mms = np.array([bm for _, bm in labels])
    worst["J2"] = max(worst["J2"], np.max(np.abs(sq(big).real @ c - c * jjs)))
    worst["Jz"] = max(worst["Jz"], np.max(np.abs(big[2].real @ c - c * mms)))
    jm = (big[0] - 1j * big[1]).real @ c
    for k, (bj, bm) in enumerate(labels):
        if bm > -bj + 1e-9:
            k2 = labels.index((bj, bm - 1))
            worst["Jminus"] = max(worst["Jminus"], np.max(np.abs(
                jm[:, k] - math.sqrt(bj * (bj + 1) - bm * (bm - 1)) * c[:, k2])))
    worst["orth"] = max(worst["orth"], np.max(np.abs(c.T @ c - np.eye(len(labels)))))
print("j1, j2 in {1/2, 1, 3/2, 2}: max |J^2 C - C J(J+1)| " + ("< 1e-12" if worst["J2"] < 1e-12 else str(worst["J2"]))
      + ", max |J_z C - C M| " + ("< 1e-12" if worst["Jz"] < 1e-12 else str(worst["Jz"])))
print("  max |J- |J M> - sqrt(J(J+1) - M(M-1)) |J M-1>| " + ("< 1e-12" if worst["Jminus"] < 1e-12 else str(worst["Jminus"]))
      + ", max |C^T C - I| " + ("< 1e-13" if worst["orth"] < 1e-13 else str(worst["orth"])))
CHECK(worst["J2"] < 1e-12 and worst["Jz"] < 1e-12, "columns are J^2 and J_z eigenvectors")
CHECK(worst["Jminus"] < 1e-12, "J- acts with Condon-Shortley elements")
CHECK(worst["orth"] < 1e-13, "C orthogonal")

example("3.11", "The sign pattern of the top states")
n_top, bad = 0, 0
for j1, j2 in product(JS, JS):
    for bj in jvals(j1, j2):
        for m1 in ms(j1):
            m2 = bj - m1
            if abs(m2) <= j2 + 1e-9:
                cg = aqm.clebsch_gordan(j1, m1, j2, m2, bj, bj)
                n_top += 1
                if abs(cg) < 1e-12 or np.sign(cg) != (-1) ** int(round(j1 - m1)):
                    bad += 1
print(f"<j1 m1; j2 J-m1|J J> over all sixteen tables: {n_top} coefficients, all nonzero with sign "
      f"(-1)^(j1-m1): {'yes' if bad == 0 else 'no'}")
row = [(m1, aqm.clebsch_gordan(1.5, m1, 2, 1.5 - m1, 1.5, 1.5)) for m1 in ms(1.5) if abs(1.5 - m1) <= 2]
print("  3/2 x 2, |3/2, 3/2>: " + ", ".join(f"m1 = {mstr(m1)}: {v:+.6f}" for m1, v in row))
CHECK(bad == 0, "top-state signs alternate starting positive")
CHECK(n_top == sum(n_pairs(a, b, bj) for a, b in product(JS, JS) for bj in jvals(a, b)), "96 = sum of n(J)")
CHECK(all(abs(v - racah_cg(1.5, m1, 2, 1.5 - m1, 1.5, 1.5)) < 1e-13 for m1, v in row),
      "3/2 x 2 top state vs Racah")

example("3.12", "Racah's formula by hand")
for args in [(1, 0, 0.5, 0.5, 1.5, 0.5), (1, 0, 1, 0, 0, 0)]:
    pre2, terms = racah_terms(*args)
    val = math.sqrt(pre2) * float(sum(t for _, t in terms))
    a = args
    print(f"<{js(a[0])} {mstr(a[1])}; {js(a[2])} {mstr(a[3])}|{js(a[4])} {mstr(a[5])}>: prefactor^2 = {pre2}, "
          + "terms " + ", ".join(f"k={k}: {t}" for k, t in terms)
          + f"  ->  {val:+.6f}  (module {aqm.clebsch_gordan(*args):+.6f})")
    CHECK_CLOSE(val, aqm.clebsch_gordan(*args), 1e-14, f"Racah by hand {args}")
CHECK(racah_terms(1, 0, 0.5, 0.5, 1.5, 0.5)[0] == Fraction(2, 3), "prefactor^2 = 2/3")
CHECK(racah_terms(1, 0, 1, 0, 0, 0)[0] == Fraction(1, 3), "prefactor^2 = 1/3")

example("3.13", "Two methods, 2916 coefficients")
worst_orth, worst_racah, count = 0.0, 0.0, 0
for j1, j2 in product(JS, JS):
    c, labels = aqm.coupled_basis(j1, j2)
    worst_orth = max(worst_orth, np.max(np.abs(c.T @ c - np.eye(c.shape[0]))))
    for col, (bj, bm) in enumerate(labels):
        for a, m1 in enumerate(ms(j1)):
            for b, m2 in enumerate(ms(j2)):
                worst_racah = max(worst_racah, abs(c[a * len(ms(j2)) + b, col] - racah_cg(j1, m1, j2, m2, bj, bm)))
                count += 1
print(f"CG matrices for j1, j2 in {{1/2, 1, 3/2, 2}}: max |C^T C - I| "
      f"{'< 1e-13' if worst_orth < 1e-13 else worst_orth}, max deviation from Racah's formula "
      f"{'< 1e-13' if worst_racah < 1e-13 else worst_racah} over {count} coefficients")
print(f"  2916 = (2^2 + 3^2 + 4^2 + 5^2)^2 = {(4 + 9 + 16 + 25) ** 2}")
CHECK(worst_orth < 1e-13, "CG matrices orthogonal")
CHECK(worst_racah < 1e-13, "diagonalized CGs equal Racah's closed form")
CHECK(count == 2916 == 54 ** 2, "2916 coefficients")

example("3.14", "Closed forms for j2 = 1/2 and for J = 0")
n_half, worst = 0, 0.0
for tj1 in range(1, 9):
    j1 = tj1 / 2
    for bm in ms(j1 + 0.5):
        f = {
            (j1 + 0.5, bm - 0.5, 0.5): math.sqrt((j1 + bm + 0.5) / (2 * j1 + 1)),
            (j1 + 0.5, bm + 0.5, -0.5): math.sqrt((j1 - bm + 0.5) / (2 * j1 + 1)),
            (j1 - 0.5, bm - 0.5, 0.5): -math.sqrt((j1 - bm + 0.5) / (2 * j1 + 1)),
            (j1 - 0.5, bm + 0.5, -0.5): math.sqrt((j1 + bm + 0.5) / (2 * j1 + 1)),
        }
        for (bj, m1, m2), want in f.items():
            if abs(bm) > bj + 1e-9 or abs(m1) > j1 + 1e-9:
                continue
            worst = max(worst, abs(aqm.clebsch_gordan(j1, m1, 0.5, m2, bj, bm) - want))
            n_half += 1
n_zero, worst0 = 0, 0.0
for tj in range(0, 9):
    j = tj / 2
    for m in ms(j):
        worst0 = max(worst0, abs(aqm.clebsch_gordan(j, m, j, -m, 0, 0) - (-1) ** int(round(j - m)) / math.sqrt(2 * j + 1)))
        n_zero += 1
print(f"j2 = 1/2, j1 = 1/2 ... 4: {n_half} coefficients, max deviation from sqrt((j1 +- M + 1/2)/(2j1 + 1)) "
      f"{'< 1e-13' if worst < 1e-13 else worst}")
print(f"J = 0, j = 0 ... 4: {n_zero} coefficients, max deviation from (-1)^(j-m)/sqrt(2j + 1) "
      f"{'< 1e-13' if worst0 < 1e-13 else worst0}")
print(f"  d electron: <2 0; 1/2 1/2|5/2 1/2> = {aqm.clebsch_gordan(2, 0, 0.5, 0.5, 2.5, 0.5):.6f} = sqrt(3/5), "
      f"<2 1; 1/2 -1/2|5/2 1/2> = {aqm.clebsch_gordan(2, 1, 0.5, -0.5, 2.5, 0.5):.6f} = sqrt(2/5)")
CHECK(worst < 1e-13 and n_half == sum(4 * tj + 2 for tj in range(1, 9)), "j2 = 1/2 closed forms")
CHECK(worst0 < 1e-13 and n_zero == sum(range(1, 10)), "J = 0 closed form")
CHECK_CLOSE(aqm.clebsch_gordan(2, 0, 0.5, 0.5, 2.5, 0.5), math.sqrt(3 / 5), 1e-13, "sqrt(3/5)")
CHECK_CLOSE(aqm.clebsch_gordan(2, 1, 0.5, -0.5, 2.5, 0.5), math.sqrt(2 / 5), 1e-13, "sqrt(2/5)")

example("3.15", "Symmetries of the 3j symbol")
half = [k / 2 for k in range(0, 5)]
n_sym, worst_even, worst_odd, worst_flip = 0, 0.0, 0.0, 0.0
for a, b, cc in product(half, half, half):
    if not (abs(a - b) - 1e-9 <= cc <= a + b + 1e-9) or abs((a + b + cc) - round(a + b + cc)) > 1e-9:
        continue
    sign = (-1) ** int(round(a + b + cc))
    for ma, mb in product(ms(a), ms(b)):
        mc = -ma - mb
        if abs(mc) > cc + 1e-9:
            continue
        w = aqm.wigner_3j(a, b, cc, ma, mb, mc)
        n_sym += 1
        worst_even = max(worst_even, abs(aqm.wigner_3j(b, cc, a, mb, mc, ma) - w),
                         abs(aqm.wigner_3j(cc, a, b, mc, ma, mb) - w))
        worst_odd = max(worst_odd, abs(aqm.wigner_3j(b, a, cc, mb, ma, mc) - sign * w),
                        abs(aqm.wigner_3j(a, cc, b, ma, mc, mb) - sign * w))
        worst_flip = max(worst_flip, abs(aqm.wigner_3j(a, b, cc, -ma, -mb, -mc) - sign * w))
print(f"all 3j symbols with j1, j2, j3 <= 2: {n_sym} symbols")
print(f"  max change under cyclic permutations {'< 1e-13' if worst_even < 1e-13 else worst_even}; "
      f"odd permutations and m -> -m give (-1)^(j1+j2+j3) times the symbol: deviation "
      f"{'< 1e-13' if max(worst_odd, worst_flip) < 1e-13 else max(worst_odd, worst_flip)}")
CHECK(worst_even < 1e-13, "3j invariant under cyclic permutations")
CHECK(n_sym == sum(sum(n_pairs(a, b, -m3) for m3 in ms(cc))
                   for a, b, cc in product(half, half, half)
                   if abs(a - b) - 1e-9 <= cc <= a + b + 1e-9 and abs((a + b + cc) - round(a + b + cc)) < 1e-9),
      "303 symbols by the n(M) count")
CHECK(worst_odd < 1e-13 and worst_flip < 1e-13, "odd permutations and m flip")

example("3.16", "Orthogonality of the 3j symbols for 3/2 x 2")
j1, j2 = 1.5, 2
w1, w2, n1 = 0.0, 0.0, 0
for j3, j3p in product(jvals(j1, j2), jvals(j1, j2)):
    for m3, m3p in product(ms(j3), ms(j3p)):
        s = sum(aqm.wigner_3j(j1, j2, j3, m1, m2, m3) * aqm.wigner_3j(j1, j2, j3p, m1, m2, m3p)
                for m1, m2 in product(ms(j1), ms(j2)))
        want = (1 / (2 * j3 + 1)) if (j3 == j3p and m3 == m3p) else 0.0
        w1 = max(w1, abs(s - want))
        n1 += 1
n2 = 0
for m1, m2, m1p, m2p in product(ms(j1), ms(j2), ms(j1), ms(j2)):
    s = sum((2 * j3 + 1) * aqm.wigner_3j(j1, j2, j3, m1, m2, -m1 - m2) * aqm.wigner_3j(j1, j2, j3, m1p, m2p, -m1 - m2)
            for j3 in jvals(j1, j2) if abs(m1 + m2) <= j3 + 1e-9)
    want = 1.0 if (m1 == m1p and m2 == m2p) else 0.0
    w2 = max(w2, abs(s - want))
    n2 += 1
print(f"sum over m1, m2 of (j1 j2 j3; m1 m2 m3)(j1 j2 j3'; m1 m2 m3') = delta delta/(2j3 + 1): "
      f"{n1} cases, max deviation {'< 1e-13' if w1 < 1e-13 else w1}")
print(f"sum over j3, m3 of (2j3 + 1)(j1 j2 j3; m1 m2 m3)(j1 j2 j3; m1' m2' m3) = delta delta: "
      f"{n2} cases, max deviation {'< 1e-13' if w2 < 1e-13 else w2}")
CHECK(w1 < 1e-13 and n1 == 400, "first orthogonality relation")
CHECK(w2 < 1e-13 and n2 == 400, "second orthogonality relation")

# =============================================================================
# 3.3 Tensor operators and the Wigner-Eckart theorem
# =============================================================================


def tensor_residual(tq, jops, k):
    """Largest violation of [J_z, T_q] = q T_q and [J+-, T_q] = sqrt(k(k+1) - q(q+-1)) T_{q+-1}."""
    jx, jy, jz = jops
    jp, jm = jx + 1j * jy, jx - 1j * jy
    res = 0.0
    for q in range(-k, k + 1):
        res = max(res, np.max(np.abs(aqm.commutator(jz, tq[q]) - q * tq[q])))
        for s, ladder in ((1, jp), (-1, jm)):
            target = tq.get(q + s, 0 * tq[q])
            res = max(res, np.max(np.abs(aqm.commutator(ladder, tq[q])
                                         - math.sqrt(k * (k + 1) - q * (q + s)) * target)))
    return res


def fmt_res(x, lim=1e-13):
    return f"< {lim:.0e}" if x < lim else f"{x:.6f}"


example("3.17", "J and L are vector operators; L is not one with respect to S")
j32 = aqm.angular_momentum_matrices(1.5)
r1 = tensor_residual(aqm.spherical_components(*j32), j32, 1)
r2 = tensor_residual(aqm.spherical_components(LX, LY, LZ), (JX, JY, JZ), 1)
r3 = tensor_residual(aqm.spherical_components(SX, SY, SZ), (JX, JY, JZ), 1)
r4 = tensor_residual(aqm.spherical_components(LX, LY, LZ), (SX, SY, SZ), 1)
print(f"J_q of j = 3/2 with respect to J:              max residual {fmt_res(r1)}")
print(f"L_q on 1 x 1/2 with respect to J = L + S:      max residual {fmt_res(r2)}")
print(f"S_q on 1 x 1/2 with respect to J = L + S:      max residual {fmt_res(r3)}")
print(f"L_q on 1 x 1/2 with respect to S alone:        max residual {fmt_res(r4)}")
CHECK(r1 < 1e-13 and r2 < 1e-13 and r3 < 1e-13, "J, L, S are vector operators w.r.t. J")
CHECK_CLOSE(r4, math.sqrt(2), 1e-13, "w.r.t. S alone: [S+, L_0] = 0 misses sqrt 2 L_{+1}")

example("3.18", "Position as a rank-1 tensor")
th, ph = 0.7, 1.3
x, y, z = (np.array([[v]]) for v in (math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th)))
rq = {q: complex(v[0, 0]) for q, v in aqm.spherical_components(x, y, z).items()}
y1 = {1: -math.sqrt(3 / (8 * math.pi)) * math.sin(th) * complex(math.cos(ph), math.sin(ph)),
      0: math.sqrt(3 / (4 * math.pi)) * math.cos(th),
      -1: math.sqrt(3 / (8 * math.pi)) * math.sin(th) * complex(math.cos(ph), -math.sin(ph))}
print(f"unit vector at theta = {th}, phi = {ph}:")
for q in (1, 0, -1):
    yy = math.sqrt(4 * math.pi / 3) * y1[q]
    qs = f"{q:+d}" if q else "0"
    print(f"  r_{qs:<2} = {rq[q].real:+.6f} {rq[q].imag:+.6f}i   sqrt(4 pi/3) Y_1^{qs:<2} = {yy.real:+.6f} {yy.imag:+.6f}i")
    CHECK(abs(rq[q] - yy) < 1e-14, "r_q = sqrt(4pi/3) Y_1^q for q = %d", q)

example("3.19", "A rank-2 tensor built from J")
jx, jy, jz = aqm.angular_momentum_matrices(1.5)
jp, jm = jx + 1j * jy, jx - 1j * jy
t2 = {2: jp @ jp}
for q in (2, 1, 0, -1):
    t2[q - 1] = aqm.commutator(jm, t2[q]) / math.sqrt(6 - q * (q - 1))
jsq = jx @ jx + jy @ jy + jz @ jz
r_t2 = tensor_residual(t2, (jx, jy, jz), 2)
d0 = np.max(np.abs(t2[0] - math.sqrt(2 / 3) * (3 * jz @ jz - jsq)))
dm2 = np.max(np.abs(t2[-2] - jm @ jm))
print(f"j = 3/2: T_2 = J+^2, T_(q-1) = [J-, T_q]/sqrt(6 - q(q-1))")
print(f"  max |T_0 - sqrt(2/3)(3 J_z^2 - J^2)| {fmt_res(d0)};  max |T_-2 - J-^2| {fmt_res(dm2)}")
print(f"  rank-2 commutation rules: max residual {fmt_res(r_t2, 1e-12)}")
print("  diagonal of T_0 (m = 3/2 ... -3/2): " + ", ".join(f"{x:+.6f}" for x in np.diag(t2[0]).real))
CHECK(d0 < 1e-13 and dm2 < 1e-13, "T_0 and T_-2 as derived")
CHECK(r_t2 < 1e-12, "T_q is a rank-2 tensor")
CHECK(np.allclose(np.diag(t2[0]).real, math.sqrt(2 / 3) * np.array([3, -3, -3, 3]), atol=1e-13),
      "T_0 diagonal sqrt(2/3)(3m^2 - 15/4) = +-sqrt 6")

example("3.20", "L on (l = 1) x (s = 1/2) reduces to four numbers")
blocks, forbidden, counts = reduced_elements(LQ, LAB12)
order = [(1.5, 1.5), (1.5, 0.5), (0.5, 1.5), (0.5, 0.5)]
spread = max(np.ptp(blocks[b]) for b in order)
print("Wigner-Eckart for L on (l=1) x (s=1/2): <J'||L||J> = "
      + ", ".join(f"({jp:g},{jj:g}) {np.mean(blocks[(jp, jj)]):+.6f}" for jp, jj in order)
      + f"; spread of the ratios {'< 1e-13' if spread < 1e-13 else spread}")
print("  elements per block (all M, M', q): " + ", ".join(f"({jp:g},{jj:g}) {counts[(jp, jj)]}" for jp, jj in order)
      + "; allowed by the CG coefficient: " + ", ".join(f"{len(blocks[b])}" for b in order))
for jj in (1.5, 0.5):
    proj = (jj * (jj + 1) + 2 - 0.75) / (2 * jj * (jj + 1))
    want = proj * math.sqrt(jj * (jj + 1) * (2 * jj + 1))
    print(f"  projection theorem <{js(jj)}||L||{js(jj)}> = ({Fraction(proj).limit_denominator(10)}) "
          f"sqrt(J(J+1)(2J+1)) = {want:.6f}")
    CHECK_CLOSE(np.mean(blocks[(jj, jj)]), want, 1e-12, f"<{jj}||L||{jj}> projection theorem")
CHECK(spread < 1e-13, "ratios independent of M, M', q")
CHECK_CLOSE(np.mean(blocks[(1.5, 1.5)]), 2 / 3 * math.sqrt(15), 1e-12, "(2/3) sqrt 15")
CHECK_CLOSE(np.mean(blocks[(0.5, 0.5)]), 4 / 3 * math.sqrt(1.5), 1e-12, "(4/3) sqrt(3/2)")
CHECK_CLOSE(np.mean(blocks[(1.5, 0.5)]), 2 / math.sqrt(3), 1e-12, "off-diagonal 2/sqrt 3")
CHECK_CLOSE(np.mean(blocks[(0.5, 1.5)]), -2 / math.sqrt(3), 1e-12, "off-diagonal -2/sqrt 3")
CHECK([counts[b] for b in order] == [48, 24, 24, 12], "block sizes 48, 24, 24, 12")
CHECK([len(blocks[b]) for b in order] == [10, 6, 6, 4], "allowed elements counted by hand: 10, 6, 6, 4")

example("3.21", "Selection rules for free")
n_forb = sum(counts[b] - len(blocks[b]) for b in order)
print(f"L on 1 x 1/2: {n_forb} of 108 elements forbidden by the CG coefficient; largest of them "
      f"{'< 1e-15' if forbidden < 1e-15 else forbidden}")
c11, lab11 = aqm.coupled_basis(1, 1)
l1 = aqm.spherical_components(*(aqm.kron(o, np.eye(3)) for o in aqm.angular_momentum_matrices(1)))
l1c = {q: c11.T @ op @ c11 for q, op in l1.items()}
i00 = lab11.index((0, 0))
zero_zero = max(abs(l1c[q][i00, i00]) for q in (1, 0, -1))
zero_zero = zero_zero if zero_zero >= 1e-14 else 0.0
e10 = l1c[0][lab11.index((1, 0)), i00].real
print(f"two p electrons (1 x 1), L1 acting on the first: max |<0 0|L1_q|0 0>| "
      f"{'< 1e-14' if zero_zero < 1e-14 else zero_zero} (J = 0 -> J' = 0 forbidden)")
print(f"  but <1 0|L1_0|0 0> = {e10:.6f} = sqrt(2/3), so <1||L1||0> = sqrt 3 x {e10:.6f} = {e10 * math.sqrt(3):.6f}")
CHECK(n_forb == 108 - (10 + 6 + 6 + 4) and forbidden < 1e-15, "82 forbidden elements vanish")
CHECK(zero_zero < 1e-14, "0 -> 0 vanishes for a vector operator")
CHECK_CLOSE(e10, math.sqrt(2 / 3), 1e-14, "<1 0|L1_0|0 0> = sqrt(2/3) by hand")
CHECK_CLOSE(e10 * math.sqrt(3), math.sqrt(2), 1e-14, "<1||L1||0> = sqrt 2")

example("3.22", "Two vectors, one geometry")
bl, _, _ = reduced_elements(LQ, LAB12)
bs, _, _ = reduced_elements(SQ, LAB12)
bjj, _, _ = reduced_elements(JQ, LAB12)
idx = [k for k, (bj, _) in enumerate(LAB12) if bj == 1.5]
rl, rs, rj = np.mean(bl[(1.5, 1.5)]), np.mean(bs[(1.5, 1.5)]), np.mean(bjj[(1.5, 1.5)])
ratio_dev = max(np.max(np.abs(LQ[q][np.ix_(idx, idx)] / rl - SQ[q][np.ix_(idx, idx)] / rs)) for q in (1, 0, -1))
print(f"J = 3/2 block of 1 x 1/2: <3/2||L||3/2> = {rl:.6f}, <3/2||S||3/2> = {rs:.6f}, sum {rl + rs:.6f}")
print(f"  <3/2||J||3/2> = {rj:.6f} = sqrt(J(J+1)(2J+1)) = sqrt 15 = {math.sqrt(15):.6f}")
print(f"  max |L_q/<||L||> - S_q/<||S||>| over the block: {fmt_res(ratio_dev)}")
CHECK_CLOSE(rs, math.sqrt(15) / 3, 1e-12, "<3/2||S||3/2> = sqrt15/3")
CHECK_CLOSE(rl + rs, math.sqrt(15), 1e-12, "L + S = J")
CHECK_CLOSE(rj, math.sqrt(15), 1e-12, "<J||J||J>")
CHECK(ratio_dev < 1e-13, "same geometry")

example("3.23", "Inside a multiplet every vector is parallel to J")
for name, op in (("L", LQ), ("S", SQ)):
    for bj in (1.5, 0.5):
        idx = [k for k, (b, _) in enumerate(LAB12) if b == bj]
        diag_j = [k for k in idx if LAB12[k][1] != 0][0]
        jz_blk = JQ[0][np.ix_(idx, idx)]
        fac = np.trace(op[0][np.ix_(idx, idx)] @ jz_blk).real / np.trace(jz_blk @ jz_blk).real
        dev = max(np.max(np.abs(op[q][np.ix_(idx, idx)] - fac * JQ[q][np.ix_(idx, idx)])) for q in (1, 0, -1))
        l_, s_ = 2.0, 0.75
        jj = bj * (bj + 1)
        want = (jj + l_ - s_) / (2 * jj) if name == "L" else (jj + s_ - l_) / (2 * jj)
        print(f"  {name} in J = {js(bj)}: {name}_q = ({Fraction(fac).limit_denominator(10)}) J_q, "
              f"factor {fac:+.6f}, max deviation over all q {fmt_res(dev)}")
        CHECK_CLOSE(fac, want, 1e-13, f"{name}.J/J(J+1) for J = {bj}")
        CHECK(dev < 1e-13, "%s proportional to J in J = %g", name, bj)

example("3.24", "Lande factors by projection")
mu = C12.T @ (LZ + 2 * SZ) @ C12
jzc = C12.T @ (LZ + SZ) @ C12
for bj, l_, s_ in ((1.5, 1, 0.5), (0.5, 1, 0.5)):
    idx = [k for k, (ja, _) in enumerate(LAB12) if ja == bj]
    block, jblock = mu[np.ix_(idx, idx)], jzc[np.ix_(idx, idx)]
    g_num = np.real(np.diag(block)[0] / np.diag(jblock)[0])
    print(f"2P_{int(2 * bj)}/2: projected (L_z + 2 S_z) = g J_z with g = {g_num:.6f}; "
          f"Lande formula {aqm.lande_g_factor(bj, l_, s_):.6f}")
    CHECK(np.allclose(block, g_num * jblock, atol=1e-13), "L_z + 2S_z proportional to J_z in the multiplet")
    CHECK_CLOSE(g_num, 1 + (bj * (bj + 1) + 0.75 - 2) / (2 * bj * (bj + 1)), 1e-13, "Lande by hand")
off = [k for k, (ja, _) in enumerate(LAB12) if ja == 1.5], [k for k, (ja, _) in enumerate(LAB12) if ja == 0.5]
offmax = np.max(np.abs(mu[np.ix_(off[0], off[1])]))
print(f"  the block of L_z + 2 S_z between J = 3/2 and J = 1/2 is not zero: largest element {offmax:.6f}")
CHECK_CLOSE(offmax, math.sqrt(2) / 3, 1e-13, "off-diagonal block sqrt2/3")
CHECK_CLOSE(aqm.lande_g_factor(1.5, 1, 0.5), 4 / 3, 1e-15, "g(2P_3/2) = 4/3")
CHECK_CLOSE(aqm.lande_g_factor(0.5, 1, 0.5), 2 / 3, 1e-15, "g(2P_1/2) = 2/3")

example("3.25", "Weak-field Zeeman slopes from exact diagonalization")
ldots = (LX @ SX + LY @ SY + LZ @ SZ).real
zee = (LZ + 2 * SZ).real
b = 1e-6
e0 = np.linalg.eigvalsh(ldots)
slopes = (np.linalg.eigvalsh(ldots + b * zee) - e0) / b
print("H = zeta L.S + b (L_z + 2 S_z) on 1 x 1/2, zeta = 1, b = 1e-6 (model units):")
print("  level  zero-field E   slope dE/db   g_J m_J")
pred = sorted([(1.5, m, 4 / 3 * m) for m in ms(1.5)] + [(0.5, m, 2 / 3 * m) for m in ms(0.5)],
              key=lambda t: (t[0] == 1.5, t[2]))
for k, (bj, m, gm) in enumerate(pred):
    print(f"  J = {js(bj)}   {e0[k]:+.6f}     {slopes[k]:+.6f}     {gm:+.6f}   (m_J = {mstr(m)})")
    CHECK_CLOSE(slopes[k], gm, 1e-6, f"slope g m for J = {bj}, m = {m}")
CHECK(np.allclose(e0, [-1, -1, 0.5, 0.5, 0.5, 0.5], atol=1e-13), "L.S eigenvalues -1, 1/2")
mub = aqm.bohr_magneton_frequency() / 1e9
print(f"weak-field shifts g_J m_J (mu_B/h) B at B = 1 T (mu_B/h = {mub:.6f} GHz/T):")
for name, bj, l_ in (("2S_1/2", 0.5, 0), ("2P_1/2", 0.5, 1), ("2P_3/2", 1.5, 1)):
    g = aqm.lande_g_factor(bj, l_, 0.5)
    print(f"  {name}: g_J = {g:.6f}; shifts " + ", ".join(f"{g * m * mub:+.4f}" for m in ms(bj)) + " GHz")
CHECK_CLOSE(mub, sc.physical_constants["Bohr magneton in Hz/T"][0] / 1e9, 1e-9, "mu_B/h CODATA")

# =============================================================================
# 3.4 Where it fails: conventions
# =============================================================================

example("3.26", "Swapping j1 and j2")
worst_swap, n_swap = 0.0, 0
for j1, j2 in [(1, 0.5), (1.5, 1), (2, 1)]:
    c, labels = aqm.coupled_basis(j1, j2)
    for bj, bm in labels:
        for m1 in ms(j1):
            m2 = bm - m1
            if abs(m2) <= j2:
                lhs = aqm.clebsch_gordan(j2, m2, j1, m1, bj, bm)
                rhs = (-1) ** int(round(j1 + j2 - bj)) * aqm.clebsch_gordan(j1, m1, j2, m2, bj, bm)
                worst_swap = max(worst_swap, abs(lhs - rhs))
                n_swap += 1
a_ = aqm.clebsch_gordan(1, 1, 0.5, -0.5, 0.5, 0.5)
b_ = aqm.clebsch_gordan(0.5, -0.5, 1, 1, 0.5, 0.5)
print(f"order of coupling: <1 1; 1/2 -1/2|1/2 1/2> = {a_:+.6f}, <1/2 -1/2; 1 1|1/2 1/2> = {b_:+.6f}")
print(f"  (-1)^(j1+j2-J) rule for 1 x 1/2, 3/2 x 1, 2 x 1: {n_swap} coefficients, max deviation "
      f"{'< 1e-13' if worst_swap < 1e-13 else worst_swap}")
CHECK(worst_swap < 1e-13, "swap rule")
CHECK(n_swap == sum(n_pairs(a, b, bm) ** 2 for a, b in [(1, 0.5), (1.5, 1), (2, 1)] for bm in ms(a + b)),
      "75 = sum of n(M)^2")
CHECK_CLOSE(a_, math.sqrt(2 / 3), 1e-13, "+sqrt(2/3)")
CHECK_CLOSE(b_, -math.sqrt(2 / 3), 1e-13, "-sqrt(2/3)")
CHECK_CLOSE(racah_cg(0.5, -0.5, 1, 1, 0.5, 0.5), b_, 1e-13, "swapped coefficient vs Racah")

example("3.27", "Probabilities do not see the phase; interference does")
c, labels = aqm.coupled_basis(1, 0.5)
flip = np.array([(-1) ** int(round(1.5 - bj)) for bj, _ in labels])
c_alt = c * flip
i32, i12 = labels.index((1.5, 0.5)), labels.index((0.5, 0.5))
print(f"alternative table: J = 1/2 columns times -1; max change of |C|^2: "
      f"{np.max(np.abs(c ** 2 - c_alt ** 2)):.1f}")
for name, cm in (("Condon-Shortley", c), ("flipped J = 1/2", c_alt)):
    psi = (cm[:, i32] + cm[:, i12]) / math.sqrt(2)
    lz_e = psi @ LZ.real @ psi
    print(f"  (|3/2,1/2> + |1/2,1/2>)/sqrt 2 with the {name:16} table: <L_z> = {lz_e:.6f}")
    want = (1 + 2 * math.sqrt(2) / 3) / 2 if name.startswith("Condon") else (1 - 2 * math.sqrt(2) / 3) / 2
    CHECK_CLOSE(lz_e, want, 1e-14, f"<L_z> = (1 +- 2 sqrt2/3)/2 ({name})")
CHECK(np.max(np.abs(c ** 2 - c_alt ** 2)) == 0.0, "probabilities unchanged")

example("3.28", "Reduced matrix elements in three conventions")
print("  (J', J)     this book   Edmonds (3j form)   Sakurai-Napolitano")
worst_e = 0.0
for jp, jj in order:
    r = np.mean(blocks[(jp, jj)])
    # Edmonds: <J'M'|T_q|JM> = (-1)^(J'-M') (J' k J; -M' q M) <J'||T||J>_E; read it off one allowed element
    vals_e = []
    for q, mat in LQ.items():
        for a, (ja, ma) in enumerate(LAB12):
            for bb, (jb, mb) in enumerate(LAB12):
                if ja == jp and jb == jj:
                    w3 = racah_3j(jp, 1, jj, -ma, q, mb)
                    if abs(w3) > 1e-9:
                        vals_e.append(mat[a, bb].real / ((-1) ** int(round(jp - ma)) * w3))
    r_e = np.mean(vals_e)
    worst_e = max(worst_e, np.ptp(vals_e), abs(r_e - r))
    r_s = r * math.sqrt((2 * jj + 1) / (2 * jp + 1))
    print(f"  ({jp:g}, {jj:g})   {r:+.6f}    {r_e:+.6f}           {r_s:+.6f}")
    # Sakurai: <J'M'|T_q|JM> = <J M; k q|J' M'> R_S / sqrt(2J+1): check on one element directly
    a = LAB12.index((jp, jp))
    for q in (1, 0, -1):
        mb = jp - q
        if abs(mb) <= jj:
            bb = LAB12.index((jj, mb))
            cg = racah_cg(jj, mb, 1, q, jp, jp)
            if abs(cg) > 1e-9:
                CHECK_CLOSE(LQ[q][a, bb].real, cg * r_s / math.sqrt(2 * jj + 1), 1e-13, "Sakurai form")
CHECK(worst_e < 1e-12, "Edmonds' 3j form gives the same reduced elements as this book")

example("3.29", "Line strengths are convention-free")
total = 0.0
for jp, jj in order:
    ia = [k for k, (b, _) in enumerate(LAB12) if b == jp]
    ib = [k for k, (b, _) in enumerate(LAB12) if b == jj]
    s_line = sum(np.sum(np.abs(LQ[q][np.ix_(ia, ib)]) ** 2) for q in (1, 0, -1))
    r = np.mean(blocks[(jp, jj)])
    r_s = r * math.sqrt((2 * jj + 1) / (2 * jp + 1))
    total += s_line
    print(f"  S({jp:g}, {jj:g}) = sum |<J'M'|L_q|JM>|^2 = {s_line:.6f} = {Fraction(s_line).limit_denominator(20)};"
          f"  R^2 = {r * r:.6f};  R_S^2 (2J'+1)/(2J+1) = {r_s * r_s * (2 * jp + 1) / (2 * jj + 1):.6f}")
    CHECK_CLOSE(s_line, r * r, 1e-12, "line strength = R^2 in this convention")
    for k in ib:      # summed over M' and q only: R^2/(2J+1) for every M (the 2p decay rates of Chapter 4)
        per_m = sum(np.sum(np.abs(LQ[q][np.ix_(ia, [k])]) ** 2) for q in (1, 0, -1))
        CHECK_CLOSE(per_m, r * r / (2 * jj + 1), 1e-12, "sum over M', q is R^2/(2J+1) for each M")
    CHECK_CLOSE(s_line, r_s * r_s * (2 * jp + 1) / (2 * jj + 1), 1e-12, "and in Sakurai's")
print(f"  sum of the four = {total:.6f} = Tr(L.L) = l(l+1) x 6 = 12")
CHECK_CLOSE(total, 12.0, 1e-12, "sum rule")
true_el = LQ[0][LAB12.index((0.5, 0.5)), LAB12.index((1.5, 0.5))].real
cg = aqm.clebsch_gordan(1.5, 0.5, 1, 0, 0.5, 0.5)
r_s = np.mean(blocks[(0.5, 1.5)]) * math.sqrt(4 / 2)
mixed = cg * r_s / math.sqrt(2)
print(f"<1/2 1/2|L_0|3/2 1/2>: true {true_el:.6f}; Sakurai's reduced element in this book's formula gives {mixed:.6f}")
CHECK_CLOSE(true_el, math.sqrt(2) / 3, 1e-14, "true element sqrt2/3 (by hand from Example 3.5)")
CHECK_CLOSE(mixed, 2 / 3, 1e-13, "mixed conventions: 2/3, off by sqrt 2")

# =============================================================================
# Exercise answers (checked, not quoted)
# =============================================================================

print("\n--- Exercise answers")
# 3.1 J values for 3/2 x 3/2 and three spins 1/2
print(f"  3.1  3/2 x 3/2: J = {', '.join(js(j) for j in jvals(1.5, 1.5))}; 16 = 7+5+3+1; "
      f"1/2 x 1/2 x 1/2: dim 8 = 4 + 2 + 2")
CHECK(sum(int(2 * j + 1) for j in jvals(1.5, 1.5)) == 16, "ex3.1 16")
big3 = [aqm.kron(o, np.eye(4)) + aqm.kron(np.eye(2), o, np.eye(2)) + aqm.kron(np.eye(4), o) for o in aqm.PAULI]
w3 = np.linalg.eigvalsh(sq([b / 2 for b in big3]))
CHECK(int(np.sum(np.abs(w3 - 3.75) < 1e-9)) == 4 and int(np.sum(np.abs(w3 - 0.75) < 1e-9)) == 4,
      "ex3.1 three spins: J = 3/2 once, J = 1/2 twice")
# 3.2 [J^2, J1z] = 2i (J1 x J2)_z
worst = 0.0
for j1, j2 in [(0.5, 0.5), (1, 0.5), (1.5, 2)]:
    big, one, two = total_j(j1, j2)
    lhs = aqm.commutator(sq(big), one[2])
    rhs = 2j * (one[0] @ two[1] - one[1] @ two[0])
    worst = max(worst, np.max(np.abs(lhs - rhs)))
print(f"  3.2  max |[J^2, J1z] - 2i (J1 x J2)_z| = {fmt_res(worst)}")
CHECK(worst < 1e-12, "ex3.2 commutator identity")
# 3.3 sum identity
ok = all(sum(int(round(2 * j + 1)) for j in jvals(a / 2, b / 2)) == (a + 1) * (b + 1)
         for a in range(0, 13) for b in range(0, 13))
print(f"  3.3  sum (2J+1) = (2j1+1)(2j2+1) for all j1, j2 <= 6: {ok}")
CHECK(ok, "ex3.3")
# 3.4 J = 0 of two spin-1 (THEORY Ex 1)
c11, lab11 = aqm.coupled_basis(1, 1)
singlet = c11[:, lab11.index((0, 0))]
print(f"  3.4  |0 0> of 1 x 1 on |1,-1>, |0,0>, |-1,1>: {[round(float(singlet[k]), 6) for k in (2, 4, 6)]}; "
      f"<1 1; 1 -1|0 0> = {aqm.clebsch_gordan(1, 1, 1, -1, 0, 0):.6f}")
CHECK(np.allclose(singlet[[2, 4, 6]], np.array([1, -1, 1]) / math.sqrt(3), atol=1e-13), "ex3.4 singlet")
CHECK_CLOSE(aqm.clebsch_gordan(1, 1, 1, -1, 0, 0), 1 / math.sqrt(3), 1e-13, "ex3.4 1/sqrt3")
# 3.5 1 x 1: |1 0>
v10 = c11[:, lab11.index((1, 0))]
v20 = c11[:, lab11.index((2, 0))]
print(f"  3.5  |1 0> on |1,-1>, |0,0>, |-1,1>: {[round(float(v10[k]), 6) for k in (2, 4, 6)]}; "
      f"|2 0>: {[round(float(v20[k]), 6) for k in (2, 4, 6)]}")
CHECK(np.allclose(v10[[2, 4, 6]], [1 / math.sqrt(2), 0, -1 / math.sqrt(2)], atol=1e-13), "ex3.5 |1 0>")
CHECK(np.allclose(v20[[2, 4, 6]], [1 / math.sqrt(6), 2 / math.sqrt(6), 1 / math.sqrt(6)], atol=1e-13), "ex3.5 |2 0>")
# 3.6 exchange symmetry (-1)^(2j - J)
swap = np.zeros((9, 9))
for a in range(3):
    for bb in range(3):
        swap[3 * bb + a, 3 * a + bb] = 1
ev = [(bj, float(c11[:, k] @ swap @ c11[:, k])) for k, (bj, bm) in enumerate(lab11)]
print("  3.6  exchange eigenvalue of each 1 x 1 multiplet: "
      + ", ".join(f"J = {bj:g}: {v:+.0f}" for (bj, bm), (_, v) in zip(lab11, ev) if bm == bj))
CHECK(all(abs(v - (-1) ** int(round(2 - bj))) < 1e-13 for bj, v in ev), "ex3.6 (-1)^(2j-J)")
# 3.7 invert: |1,dn> in coupled basis
row = C12[1, :]
print(f"  3.7  |1,dn> = {row[LAB12.index((1.5, 0.5))]:+.6f} |3/2,1/2> {row[LAB12.index((0.5, 0.5))]:+.6f} |1/2,1/2>; "
      f"P(J = 3/2) = {row[LAB12.index((1.5, 0.5))] ** 2:.6f}")
CHECK_CLOSE(row[LAB12.index((1.5, 0.5))], math.sqrt(1 / 3), 1e-13, "ex3.7")
CHECK_CLOSE(row[LAB12.index((0.5, 0.5))], math.sqrt(2 / 3), 1e-13, "ex3.7")
# 3.8 |0,up>: probabilities and <J^2>
row = C12[2, :]
p32, p12 = row[LAB12.index((1.5, 0.5))] ** 2, row[LAB12.index((0.5, 0.5))] ** 2
jsq_e = p32 * 3.75 + p12 * 0.75
print(f"  3.8  |0,up>: P(3/2) = {p32:.6f}, P(1/2) = {p12:.6f}, <J^2> = {jsq_e:.6f}")
CHECK_CLOSE(p32, 2 / 3, 1e-13, "ex3.8 P = 2/3")
CHECK_CLOSE(jsq_e, (sq([JX, JY, JZ]).real)[2, 2], 1e-13, "ex3.8 <J^2> = 2.75 diagonal element")
CHECK_CLOSE(jsq_e, 2.75, 1e-13, "ex3.8 2.75")
# 3.9 nonzero entries of the 1 x 1 table
nz = int(np.sum(np.abs(c11) > 1e-12))
print(f"  3.9  1 x 1 table: allowed positions 1+4+9+4+1 = 19, nonzero entries {nz}")
CHECK(nz == 18, "ex3.9 18 nonzero")
# 3.10 conceptual (degenerate eigenspaces) - no number
# 3.11 recursion for the top state
rat = aqm.clebsch_gordan(1, 0, 0.5, 0.5, 0.5, 0.5) / aqm.clebsch_gordan(1, 1, 0.5, -0.5, 0.5, 0.5)
print(f"  3.11 c(0)/c(1) for |1/2,1/2> of 1 x 1/2 = {rat:.6f} = -1/sqrt 2")
CHECK_CLOSE(rat, -1 / math.sqrt(2), 1e-13, "ex3.11 ratio")
# 3.12 Racah by hand for <1/2 1/2; 1/2 -1/2|1 0>
pre2, terms = racah_terms(0.5, 0.5, 0.5, -0.5, 1, 0)
print(f"  3.12 <1/2 1/2; 1/2 -1/2|1 0>: prefactor^2 = {pre2}, terms {[str(t) for _, t in terms]}")
CHECK(pre2 == Fraction(1, 2) and [t for _, t in terms] == [Fraction(1)], "ex3.12 terms")
# 3.13 squares of 1 x 1 coefficients are rationals
sqs = sorted({str(Fraction(float(x * x)).limit_denominator(100)) for x in c11.flatten() if abs(x) > 1e-12})
print(f"  3.13 squared 1 x 1 coefficients: {', '.join(sqs)}")
CHECK(all(abs(float(Fraction(s)) - x * x) < 1e-13 for s in sqs for x in [math.sqrt(float(Fraction(s)))]), "ex3.13")
CHECK(set(sqs) == {"1", "1/2", "1/6", "2/3", "1/3"}, "ex3.13 set of squares")
# 3.14 d electron, j = 5/2 and 3/2 states with M = 1/2
v = [aqm.clebsch_gordan(2, 0, 0.5, 0.5, 1.5, 0.5), aqm.clebsch_gordan(2, 1, 0.5, -0.5, 1.5, 0.5)]
print(f"  3.14 |3/2,1/2> of 2 x 1/2: {v[0]:+.6f} |0,up> {v[1]:+.6f} |1,dn>")
CHECK_CLOSE(v[0], -math.sqrt(2 / 5), 1e-13, "ex3.14 -sqrt(2/5)")
CHECK_CLOSE(v[1], math.sqrt(3 / 5), 1e-13, "ex3.14 sqrt(3/5)")
# 3.15 a 3j symbol (THEORY Ex 4)
w3j = aqm.wigner_3j(1, 1, 1, 1, -1, 0)
norm = sum(aqm.wigner_3j(1, 1, 1, m1, -m1, 0) ** 2 for m1 in (1, 0, -1))
print(f"  3.15 (1 1 1; 1 -1 0) = {w3j:.6f}; sum over m1 of (1 1 1; m1 -m1 0)^2 = {norm:.6f}")
CHECK_CLOSE(w3j, 1 / math.sqrt(6), 1e-13, "ex3.15 1/sqrt6")
CHECK_CLOSE(w3j, racah_3j(1, 1, 1, 1, -1, 0), 1e-13, "ex3.15 Racah")
CHECK_CLOSE(norm, 1 / 3, 1e-13, "ex3.15 1/3")
# 3.16 (1 1 1; 0 0 0) and (1 1 2; 0 0 0)
a0, a2 = aqm.wigner_3j(1, 1, 1, 0, 0, 0), aqm.wigner_3j(1, 1, 2, 0, 0, 0)
print(f"  3.16 (1 1 1; 0 0 0) = {abs(a0):.6f}, (1 1 2; 0 0 0) = {a2:.6f} = sqrt(2/15)")
CHECK(abs(a0) < 1e-14, "ex3.16 zero")
CHECK_CLOSE(a2, math.sqrt(2 / 15), 1e-13, "ex3.16 sqrt(2/15)")
# 3.17 derivation (no number); 3.18 L.S from spherical components
lsq = aqm.spherical_components(LX, LY, LZ)
ssq = aqm.spherical_components(SX, SY, SZ)
dot = sum((-1) ** q * lsq[q] @ ssq[-q] for q in (1, 0, -1))
wls = np.linalg.eigvalsh(dot)
print(f"  3.18 sum_q (-1)^q L_q S_-q: max |. - L.S| = {fmt_res(np.max(np.abs(dot - ldots)))}; "
      f"eigenvalues {wls[0]:+.6f} (x2), {wls[-1]:+.6f} (x4)")
CHECK(np.max(np.abs(dot - ldots)) < 1e-14, "ex3.18 scalar product")
CHECK_CLOSE(wls[0], -1, 1e-13, "ex3.18 -1")
CHECK_CLOSE(wls[-1], 0.5, 1e-13, "ex3.18 1/2")
# 3.19 THEORY Ex 7
i_m, i_p, i_h = LAB12.index((1.5, -0.5)), LAB12.index((1.5, 1.5)), LAB12.index((1.5, 0.5))
ratio_l = LQ[-1][i_m, i_h].real / LQ[1][i_p, i_h].real
ratio_cg = aqm.clebsch_gordan(1.5, 0.5, 1, -1, 1.5, -0.5) / aqm.clebsch_gordan(1.5, 0.5, 1, 1, 1.5, 1.5)
ratio_j = (math.sqrt(3.75 - 0.5 * (-0.5)) / math.sqrt(2)) / (-math.sqrt(3.75 - 0.5 * 1.5) / math.sqrt(2))
print(f"  3.19 <3/2,-1/2|L_-1|3/2,1/2> / <3/2,3/2|L_+1|3/2,1/2> = {ratio_l:.6f}; CG ratio {ratio_cg:.6f}; "
      f"J ratio {ratio_j:.6f}")
CHECK_CLOSE(ratio_l, -2 / math.sqrt(3), 1e-12, "ex3.19 L ratio")
CHECK_CLOSE(ratio_cg, -2 / math.sqrt(3), 1e-12, "ex3.19 CG ratio")
CHECK_CLOSE(ratio_j, -2 / math.sqrt(3), 1e-14, "ex3.19 J ratio")
# 3.20 <1/2 1/2|L_0|3/2 1/2> two ways
cg_e = aqm.clebsch_gordan(1.5, 0.5, 1, 0, 0.5, 0.5)
pred_el = cg_e * np.mean(blocks[(0.5, 1.5)]) / math.sqrt(2)
print(f"  3.20 <3/2 1/2; 1 0|1/2 1/2> = {cg_e:.6f}; WE prediction {pred_el:.6f}; direct sqrt2/3 = {math.sqrt(2) / 3:.6f}")
CHECK_CLOSE(cg_e, -1 / math.sqrt(3), 1e-13, "ex3.20 CG -1/sqrt3")
CHECK_CLOSE(pred_el, math.sqrt(2) / 3, 1e-13, "ex3.20 prediction")
# 3.21 a rank-2 tensor has no J = 1/2 diagonal block
lp, lm = LX + 1j * LY, LX - 1j * LY
q2 = {2: lp @ lp}
for q in (2, 1, 0, -1):
    q2[q - 1] = aqm.commutator(lm, q2[q]) / math.sqrt(6 - q * (q - 1))
i12s = [k for k, (bj, _) in enumerate(LAB12) if bj == 0.5]
i32s = [k for k, (bj, _) in enumerate(LAB12) if bj == 1.5]
blk = max(np.max(np.abs((C12.T @ q2[q] @ C12)[np.ix_(i12s, i12s)])) for q in q2)
blk32 = max(np.max(np.abs((C12.T @ q2[q] @ C12)[np.ix_(i32s, i32s)])) for q in q2)
print(f"  3.21 rank-2 tensor from L on 1 x 1/2: max |J = 1/2 block| = {fmt_res(blk, 1e-14)}; "
      f"J = 3/2 block max {blk32:.6f}; J' from J = 2 by k = 1: 1, 2, 3")
CHECK(blk < 1e-14, "ex3.21 no quadrupole moment in J = 1/2")
CHECK(blk32 > 0.1, "ex3.21 J = 3/2 has a quadrupole block")
CHECK(jvals(2, 1) == [3, 2, 1], "ex3.21 J' = 1, 2, 3")
# 3.22 THEORY Ex 5
k = LAB12.index((1.5, 0.5))
lz_e, sz_e = (C12.T @ LZ @ C12)[k, k].real, (C12.T @ SZ @ C12)[k, k].real
print(f"  3.22 in |3/2,1/2>: <L_z> = {lz_e:.6f}, <S_z> = {sz_e:.6f}; g = {(lz_e + 2 * sz_e) / 0.5:.6f}; "
      f"g(2P_1/2) = {aqm.lande_g_factor(0.5, 1, 0.5):.6f}, g(2S_1/2) = {aqm.lande_g_factor(0.5, 0, 0.5):.6f}")
CHECK_CLOSE(lz_e, 1 / 3, 1e-13, "ex3.22 <L_z> = 1/3")
CHECK_CLOSE(sz_e, 1 / 6, 1e-13, "ex3.22 <S_z> = 1/6")
CHECK_CLOSE((lz_e + 2 * sz_e) / 0.5, 4 / 3, 1e-13, "ex3.22 g = 4/3")
CHECK_CLOSE(aqm.lande_g_factor(0.5, 0, 0.5), 2.0, 1e-15, "ex3.22 g(2S_1/2) = 2")
# 3.23 THEORY Ex 6
g_e = abs(sc.physical_constants["electron g factor"][0])
mub_hz = aqm.bohr_magneton_frequency()
shift = aqm.lande_g_factor(1.5, 1, 0.5) * 1.5 * mub_hz
g_true = aqm.lande_g_factor(1.5, 1, 0.5, g_s=g_e)
shift_true = g_true * 1.5 * mub_hz
print(f"  3.23 mu_B/h = {mub_hz / 1e9:.6f} GHz/T; 2P_3/2 m=3/2 at 1 T: {shift / 1e9:.4f} GHz "
      f"(g_s = {g_e:.7f}: g_J = {g_true:.7f}, {shift_true / 1e9:.4f} GHz, difference {(shift_true - shift) / 1e6:.1f} MHz)")
CHECK_CLOSE(mub_hz / 1e9, sc.physical_constants["Bohr magneton in Hz/T"][0] / 1e9, 1e-9, "ex3.23 mu_B/h")
CHECK_CLOSE(shift / 1e9, 2 * sc.physical_constants["Bohr magneton in Hz/T"][0] / 1e9, 1e-9, "ex3.23 shift")
CHECK_CLOSE(g_true, 1 + (g_e - 1) / 3, 1e-14, "ex3.23 g_J true")
CHECK_CLOSE(shift_true / 1e9, 28.0087, 1e-4 / 28, "ex3.23 28.0087 GHz")
CHECK_CLOSE((shift_true - shift) / 1e6, (g_e - 2) / 2 * mub_hz / 1e6, 1e-6, "ex3.23 difference (g_s-2)/2 mu_B")
# 3.24 more Lande factors
gl = {"2D_5/2": aqm.lande_g_factor(2.5, 2, 0.5), "2D_3/2": aqm.lande_g_factor(1.5, 2, 0.5),
      "3P_1": aqm.lande_g_factor(1, 1, 1), "3P_2": aqm.lande_g_factor(2, 1, 1)}
print("  3.24 " + ", ".join(f"g({k}) = {v:.6f}" for k, v in gl.items()))
for (kname, v), want in zip(gl.items(), (6 / 5, 4 / 5, 1.5, 1.5)):
    CHECK_CLOSE(v, want, 1e-15, f"ex3.24 {kname}")
# 3.25 THEORY Ex 3
print(f"  3.25 <1/2 -1/2; 1 1|1/2 1/2> = {b_:+.6f} = (-1)^(1 + 1/2 - 1/2) x {a_:.6f}")
CHECK_CLOSE(b_, -math.sqrt(2 / 3), 1e-13, "ex3.25")
# 3.26 swap for 1/2 x 1/2
c22, lab22 = aqm.coupled_basis(0.5, 0.5)
sw = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]])
sgn = [float(c22[:, k] @ sw @ c22[:, k]) for k in range(4)]
print(f"  3.26 1/2 x 1/2 columns under the swap: {', '.join(f'{v:+.0f}' for v in sgn)}")
CHECK(np.allclose(sgn, [1, 1, 1, -1], atol=1e-14), "ex3.26 only the singlet flips")
# 3.27 Edmonds = this book (3j relation): checked in Example 3.28
# 3.28 hermiticity relations
r_ab, r_ba = np.mean(blocks[(1.5, 0.5)]), np.mean(blocks[(0.5, 1.5)])
rs_ab, rs_ba = r_ab * math.sqrt(2 / 4), r_ba * math.sqrt(4 / 2)
print(f"  3.28 R(1/2,3/2) = {r_ba:+.6f} = -R(3/2,1/2); R_S(1/2,3/2) = {rs_ba:+.6f} = -(4/2) R_S(3/2,1/2) = "
      f"{-2 * rs_ab:+.6f}")
CHECK_CLOSE(r_ba, -r_ab, 1e-13, "ex3.28 this book")
CHECK_CLOSE(rs_ba, -2 * rs_ab, 1e-13, "ex3.28 Sakurai")

sys.exit(book_finish(3))
