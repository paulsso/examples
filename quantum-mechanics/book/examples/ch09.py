"""ch09.py - worked examples of Chapter 9, "Angular Momentum in Three Dimensions".

Every number quoted in book/09-angular-momentum.md is printed here and checked
against an independent value: a hand computation, a closed form (Bessel zeros,
2 n_r + l + 3/2, j(j + 1)), a second method (exact polynomial algebra, finite
differences of the differential operators), or a known constant.

Units: hbar = 1 for every angular momentum (so J and L are in units of hbar),
hbar = m = omega = 1 for the 3D oscillator, hbar = m = 1 for the spherical box,
SI for the classical top of Example 9.29.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qm

from fractions import Fraction
from scipy import linalg, optimize, special


# ---------------------------------------------------------------------------
# Helpers that the module does not provide.
# ---------------------------------------------------------------------------
def monomials(d):
    """Exponents (a, b, c) of the monomials x^a y^b z^c with a + b + c = d."""
    return [(a, b, d - a - b) for a in range(d, -1, -1) for b in range(d - a, -1, -1)]


def polynomial_L(d):
    """L_x, L_y, L_z = -i(r x grad) acting on homogeneous polynomials of degree d,
    as exact matrices in the monomial basis (hbar = 1). Returns (Lx, Ly, Lz, basis)."""
    basis = monomials(d)
    index = {m: i for i, m in enumerate(basis)}
    n = len(basis)

    def op(c1, v1, c2, v2):          # -i (x_c1 d/dx_v1 - x_c2 d/dx_v2)
        mat = np.zeros((n, n), dtype=complex)
        for col, mono in enumerate(basis):
            for c, v, sign in ((c1, v1, 1), (c2, v2, -1)):
                if mono[v] == 0:
                    continue
                new = list(mono)
                coef = new[v]
                new[v] -= 1
                new[c] += 1
                mat[index[tuple(new)], col] += -1j * sign * coef
        return mat

    # x = 0, y = 1, z = 2: L_x = -i(y d_z - z d_y), L_y = -i(z d_x - x d_z), L_z = -i(x d_y - y d_x)
    return op(1, 2, 2, 1), op(2, 0, 0, 2), op(0, 1, 1, 0), basis


def commutator_error(jx, jy, jz):
    """max |[J_i, J_j] - i eps_ijk J_k| over the three cyclic pairs."""
    return max(np.abs(qm.commutator(jx, jy) - 1j * jz).max(),
               np.abs(qm.commutator(jy, jz) - 1j * jx).max(),
               np.abs(qm.commutator(jz, jx) - 1j * jy).max())


def top_state(j):
    """|j, m = j> in the basis m = j, ..., -j."""
    v = np.zeros(int(round(2 * j)) + 1, dtype=complex)
    v[0] = 1.0
    return v


def basis_state(j, m):
    v = np.zeros(int(round(2 * j)) + 1, dtype=complex)
    v[int(round(j - m))] = 1.0
    return v


def spherical_bessel_zeros(l, count):
    """First `count` positive zeros of j_l(x), bracketed on a fine grid and
    polished by brentq (independent of the finite-difference grid)."""
    xs = np.linspace(0.5, 40.0, 40001)
    f = special.spherical_jn(l, xs)
    out = []
    for i in range(len(xs) - 1):
        if f[i] * f[i + 1] < 0:
            out.append(optimize.brentq(lambda x: special.spherical_jn(l, x), xs[i], xs[i + 1], xtol=1e-15))
            if len(out) == count:
                break
    return out


def L2_differential(f, th, ph, d=1e-4):
    """-[ (1/sin) d_th (sin d_th) + (1/sin^2) d_ph^2 ] f by central differences (hbar = 1)."""
    f0 = f(th, ph)
    dth = (f(th + d, ph) - f(th - d, ph)) / (2 * d)
    d2th = (f(th + d, ph) - 2 * f0 + f(th - d, ph)) / d**2
    d2ph = (f(th, ph + d) - 2 * f0 + f(th, ph - d)) / d**2
    return -(d2th + np.cos(th) / np.sin(th) * dth + d2ph / np.sin(th) ** 2)


def L_plus_differential(f, th, ph, d=1e-5):
    """L+ f = e^{i ph} (d_th + i cot th d_ph) f by central differences (hbar = 1)."""
    dth = (f(th + d, ph) - f(th - d, ph)) / (2 * d)
    dph = (f(th, ph + d) - f(th, ph - d)) / (2 * d)
    return np.exp(1j * ph) * (dth + 1j / np.tan(th) * dph)


def L_minus_differential(f, th, ph, d=1e-5):
    """L- f = e^{-i ph} (-d_th + i cot th d_ph) f by central differences (hbar = 1)."""
    dth = (f(th + d, ph) - f(th - d, ph)) / (2 * d)
    dph = (f(th, ph + d) - f(th, ph - d)) / (2 * d)
    return np.exp(-1j * ph) * (-dth + 1j / np.tan(th) * dph)


def frac(x):
    return str(Fraction(x).limit_denominator(64))


# ===========================================================================
# 9.1 The angular-momentum algebra
# ===========================================================================
example("9.1", "L_z on the first-degree polynomials")
lx, ly, lz, basis = polynomial_L(1)
states = {"x + iy": np.array([1, 1j, 0]), "z": np.array([0, 0, 1]), "x - iy": np.array([1, -1j, 0])}
print("basis x, y, z; L_z = -i(x d/dy - y d/dx), hbar = 1")
print("L_z matrix in this basis:")
for row in lz:
    print("  " + "  ".join(f"{v.real:+.0f}{v.imag:+.0f}i" for v in row))
for name, want in (("x + iy", 1), ("z", 0), ("x - iy", -1)):
    v = states[name].astype(complex)
    out = lz @ v
    ratio = (np.vdot(v, out) / np.vdot(v, v)).real
    print(f"  L_z ({name}) = {ratio:+.0f} x ({name})")
    CHECK(np.abs(out - want * v).max() == 0, "L_z (%s) = %d (%s) exactly", name, want, name)
    CHECK_CLOSE(ratio, want, 1e-15, "eigenvalue of L_z on " + name)

example("9.2", "The commutators, exactly, on polynomials")
print(" degree  dimension  max|[L_i, L_j] - i eps_ijk L_k|")
for d in range(1, 5):
    lx, ly, lz, basis = polynomial_L(d)
    err = commutator_error(lx, ly, lz)
    print(f"   {d}        {len(basis):2d}        {err:.1f}")
    CHECK(err == 0.0, "degree %d: commutators hold exactly (integer arithmetic)", d)
    CHECK(len(basis) == (d + 1) * (d + 2) // 2, "degree %d: (d+1)(d+2)/2 monomials", d)

example("9.3", "L^2 and L_z on second-degree polynomials")
lx, ly, lz, basis = polynomial_L(2)
L2 = lx @ lx + ly @ ly + lz @ lz
ev = np.sort(np.linalg.eigvals(L2).real)
print("L^2 eigenvalues on the 6 monomials of degree 2: " + " ".join(f"{e + 0.0:.0f}" for e in np.round(ev, 12)))
r2 = np.zeros(6, dtype=complex)
for i, m in enumerate(basis):
    if m in ((2, 0, 0), (0, 2, 0), (0, 0, 2)):
        r2[i] = 1.0
print(f"L^2 (x^2 + y^2 + z^2) = {np.abs(L2 @ r2).max():.0f}   max|[L^2, L_z]| = {np.abs(qm.commutator(L2, lz)).max():.0f}")
CHECK(np.allclose(ev, [0, 6, 6, 6, 6, 6], atol=1e-12), "L^2 spectrum on degree 2 is 0 (x1) and 6 = 2*3 (x5)")
CHECK(np.abs(L2 @ r2).max() == 0, "r^2 is rotation invariant: L^2 r^2 = 0")
CHECK(np.abs(qm.commutator(L2, lz)).max() == 0, "[L^2, L_z] = 0 exactly")
CHECK(np.abs(qm.commutator(L2, lx)).max() == 0, "[L^2, L_x] = 0 exactly")

example("9.4", "Climbing the ladder on x + iy, z, x - iy")
lx, ly, lz, basis = polynomial_L(1)
lp, lm = lx + 1j * ly, lx - 1j * ly
xpiy, zz, xmiy = (np.array(v, dtype=complex) for v in ([1, 1j, 0], [0, 0, 1], [1, -1j, 0]))


def show(v):
    terms = []
    for c, name in zip(v, "xyz"):
        if abs(c) > 0:
            terms.append(f"({c.real:+.0f}{c.imag:+.0f}i){name}")
    return " ".join(terms) if terms else "0"


for label, vec, want in (("L+ (x + iy)", lp @ xpiy, 0 * xpiy), ("L+ z", lp @ zz, -xpiy),
                         ("L- (x + iy)", lm @ xpiy, -2 * zz), ("L- z", lm @ zz, xmiy),
                         ("L- (x - iy)", lm @ xmiy, 0 * xmiy)):
    print(f"  {label:12s} = {show(vec)}")
    CHECK(np.abs(vec - want).max() == 0, "%s exactly as derived by hand", label)
norm_ratio = np.linalg.norm(lm @ (-xpiy / math.sqrt(2))) / np.linalg.norm(zz)
print(f"with Y_1^1 ~ -(x + iy)/sqrt2 and Y_1^0 ~ z: L- Y_1^1 = {norm_ratio:.6f} Y_1^0 (sqrt 2 = {math.sqrt(2):.6f})")
CHECK_CLOSE(norm_ratio, math.sqrt(2), 1e-15, "L- Y_1^1 = sqrt(2) Y_1^0")

example("9.5", "The ladder must stop: j = 3/2 against j = 5/4")
for j in (1.5, 1.25):
    m = j
    norms = []
    while True:
        n2 = j * (j + 1) - m * (m - 1)               # ||J- |j, m>||^2 in hbar^2
        norms.append((m, n2))
        if n2 <= 1e-12:
            break
        m -= 1
    print(f"j = {frac(j)}: j(j+1) = {frac(j * (j + 1))}; ||J-|j, m>||^2 = j(j+1) - m(m-1) for m = j, j-1, ...")
    print("   " + ",  ".join(f"m = {frac(mm)}: {frac(nn)}" for mm, nn in norms))
    if j == 1.5:
        CHECK([nn for _, nn in norms] == [3, 4, 3, 0], "j = 3/2 lowering norms 3, 4, 3, 0")
    else:
        CHECK(norms[-1][1] == -2 and norms[-1][0] == -1.75, "j = 5/4 reaches m = -7/4 with norm^2 -2 < 0")
try:
    qm.angular_momentum_matrices(1.25)
    raised = False
except ValueError as e:
    raised = True
    print(f"qm.angular_momentum_matrices(1.25) raises ValueError: {e}")
CHECK(raised, "the module refuses j = 5/4")

example("9.6", "The j = 1 matrices")
jp, jm = qm.angular_momentum_ladders(1)
jx, jy, jz = qm.angular_momentum_matrices(1)
s = 1 / math.sqrt(2)
print("basis m = 1, 0, -1 (units of hbar)")
print("  " + "".join(f"{name:26s}" for name in ("J+", "J_x", "J_y / i")) + "J_z")
mats = (jp.real, jx.real, (jy / 1j).real, jz.real)
for i in range(3):
    print("  " + "   ".join(" ".join(f"{mat[i, k] + 0.0:+.4f}" for k in range(3)) for mat in mats))
CHECK(np.allclose(jp, [[0, math.sqrt(2), 0], [0, 0, math.sqrt(2)], [0, 0, 0]], atol=1e-15), "J+ by hand")
CHECK(np.allclose(jx, s * np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]]), atol=1e-15), "J_x by hand")
CHECK(np.allclose(jy, s * np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]]), atol=1e-15), "J_y by hand")
CHECK(np.allclose(jz, np.diag([1, 0, -1]), atol=0), "J_z by hand")

example("9.7", "The algebra for j = 1/2 to 2")
print("  j     dim  max|[J_i,J_j] - i eps J_k|  J^2 eigenvalues       J_x spectrum            Tr J_z")
for j in (0.5, 1, 1.5, 2):
    jx, jy, jz = qm.angular_momentum_matrices(j)
    err = commutator_error(jx, jy, jz)
    j2 = jx @ jx + jy @ jy + jz @ jz
    cas = np.linalg.eigvalsh(j2)
    spec = np.linalg.eigvalsh(jx)[::-1]
    tr = np.trace(jz).real
    print(f"  {frac(j):>3s}   {jx.shape[0]}    below 1e-13               {cas.min():.6f}..{cas.max():.6f}   "
          + " ".join(f"{round(e, 4) + 0.0:+.1f}" for e in spec) + f"   {tr + 0.0:.0f}")
    CHECK(err < 1e-13, "j = %s: commutators to 1e-13", frac(j))
    CHECK(np.abs(j2 - j * (j + 1) * np.eye(jx.shape[0])).max() < 1e-13, "j = %s: J^2 = j(j+1) 1", frac(j))
    CHECK(np.allclose(spec, j - np.arange(jx.shape[0]), atol=1e-12), "j = %s: J_x has spectrum j..-j", frac(j))
    CHECK(tr == 0, "j = %s: Tr J_z = 0", frac(j))
sx, sy, sz = qm.angular_momentum_matrices(0.5)
ok = all(np.allclose(2 * a, p, atol=1e-15) for a, p in zip((sx, sy, sz), qm.PAULI))
print(f"  j = 1/2: (J_x, J_y, J_z) = sigma/2: {ok}")
CHECK(ok, "j = 1/2 gives the Pauli matrices over two")
a, ad = qm.ladder_operators(5)
diag = np.diag(qm.commutator(a, ad)).real
print("  oscillator, 5 levels: diag [a, a+] = " + " ".join(f"{d + 0.0:+.0f}" for d in diag) + f", trace {diag.sum() + 0.0:.0f}")
CHECK(np.allclose(diag, [1, 1, 1, 1, -4]), "truncated [a, a+] = diag(1, 1, 1, 1, -4)")

example("9.8", "Rotating J_z into J_x")
print("  j     max|U J_z U+ - J_x|   exp(-2 pi i J_z)")
for j in (0.5, 1, 1.5, 2):
    jx, jy, jz = qm.angular_momentum_matrices(j)
    U = linalg.expm(-1j * (math.pi / 2) * jy)
    err = np.abs(U @ jz @ U.conj().T - jx).max()
    R = linalg.expm(-2j * math.pi * jz)
    sign = np.diag(R).real.mean()
    print(f"  {frac(j):>3s}   below 1e-13          {sign:+.0f} x identity")
    CHECK(err < 1e-13, "j = %s: exp(-i pi/2 J_y) J_z exp(i pi/2 J_y) = J_x", frac(j))
    CHECK(np.abs(R - (-1) ** int(round(2 * j)) * np.eye(jz.shape[0])).max() < 1e-13,
          "j = %s: a 2 pi rotation is (-1)^{2j}", frac(j))

# ===========================================================================
# 9.2 Orbital angular momentum and spherical harmonics
# ===========================================================================
example("9.9", "The differential L^2 on three harmonics")
th = np.array([0.4, 1.1, 2.3])
ph = 0.8
for l, m in ((2, 1), (3, -2), (4, 3)):
    f = lambda t, p, l=l, m=m: qm.spherical_harmonic(l, m, t, p)
    ratio = L2_differential(f, th, ph) / f(th, ph)
    print(f"  (L^2 Y_{l}^{m:+d}) / Y_{l}^{m:+d} at theta = 0.4, 1.1, 2.3: "
          + "  ".join(f"{z.real:.5f}" for z in ratio) + f"   l(l+1) = {l * (l + 1)}")
    CHECK(np.abs(ratio - l * (l + 1)).max() < 1e-5, "L^2 Y_l^m = l(l+1) Y_l^m by finite differences (l = %d)", l)
    lz_ratio = (f(th, ph + 1e-5) - f(th, ph - 1e-5)) / (2e-5) * (-1j) / f(th, ph)
    CHECK(np.abs(lz_ratio - m).max() < 1e-8, "L_z = -i d/dphi gives m = %d", m)

example("9.10", "A would-be m = 1/2 harmonic")
th = np.array([0.5, 1.2, 2.0])
f = lambda t, p: np.sqrt(np.sin(t)) * np.exp(0.5j * p)
turn = f(th, 2 * math.pi) / f(th, 0.0)
lzf = (f(th, 0.3 + 1e-5) - f(th, 0.3 - 1e-5)) / 2e-5 * (-1j) / f(th, 0.3)
lpf = L_plus_differential(f, th, 0.3)
lmf = L_minus_differential(f, th, 0.3)
g = lambda t, p: -np.exp(-0.5j * p) * np.cos(t) / np.sqrt(np.sin(t))
lmg = L_minus_differential(g, th, 0.3)
print(f"  f = sqrt(sin theta) e^(i phi/2) at theta = 0.5, 1.2, 2.0")
print(f"  f(phi = 2 pi) / f(phi = 0)      = " + "  ".join(f"{z.real:+.6f}" for z in turn))
print(f"  (L_z f) / f                     = " + "  ".join(f"{z.real:+.6f}" for z in lzf))
print(f"  |L+ f|                          = below 1e-9")
print(f"  (L- f) / (-e^(-i phi/2) cos/sqrt(sin)) = " + "  ".join(f"{(z / g(t, 0.3)).real:+.6f}" for z, t in zip(lmf, th)))
print(f"  (L- L- f) sin^(3/2) theta e^(3i phi/2) = "
      + "  ".join(f"{(z * np.sin(t) ** 1.5 * np.exp(1.5j * 0.3)).real:+.6f}" for z, t in zip(lmg, th)))
CHECK(np.allclose(turn, -1, atol=1e-14), "f changes sign after one full turn")
CHECK(np.abs(lzf - 0.5).max() < 1e-8, "L_z f = f/2")
CHECK(np.abs(lpf).max() < 1e-9, "L+ f = 0: f would be the top state of l = 1/2")
CHECK(np.abs(lmf / g(th, 0.3) - 1).max() < 1e-8, "L- f = -e^{-i phi/2} cos/sqrt(sin)")
CHECK(np.abs(lmg * np.sin(th) ** 1.5 * np.exp(1.5j * 0.3) + 1).max() < 1e-7,
      "L- L- f = -e^{-3i phi/2}/sin^{3/2}: the ladder does not stop at m = -1/2")

example("9.11", "The differential L+ on Y_2^0")
ph = 1.9
theta = np.linspace(0.3, 2.8, 6)
y20 = lambda t, p: qm.spherical_harmonic(2, 0, t, p)
ratio = L_plus_differential(y20, theta, ph) / qm.spherical_harmonic(2, 1, theta, ph)
jp, _ = qm.angular_momentum_ladders(2)
print(f"  (L+ Y_2^0) / Y_2^1 at 6 angles from 0.3 to 2.8: mean {ratio.real.mean():.8f}, spread below 1e-8")
print(f"  matrix element <2, 1|J+|2, 0> = {jp[1, 2].real:.8f}   sqrt(6) = {math.sqrt(6):.8f}")
CHECK_CLOSE(ratio.real.mean(), math.sqrt(6), 1e-8, "differential L+ Y_2^0 = sqrt(6) Y_2^1")
CHECK(np.ptp(ratio.real) < 1e-8 and np.abs(ratio.imag).max() < 1e-8, "the ratio is the same at every angle and real")
CHECK_CLOSE(jp[1, 2].real, math.sqrt(6), 1e-14, "<2,1|J+|2,0> = sqrt(6)")

example("9.12", "The first harmonics against their formulas")
th, ph = 0.7, 1.9
c, s_, e = math.cos(th), math.sin(th), np.exp(1j * ph)
formulas = {
    (0, 0): 1 / math.sqrt(4 * math.pi) + 0j,
    (1, 0): math.sqrt(3 / (4 * math.pi)) * c + 0j,
    (1, 1): -math.sqrt(3 / (8 * math.pi)) * s_ * e,
    (1, -1): math.sqrt(3 / (8 * math.pi)) * s_ / e,
    (2, 0): math.sqrt(5 / (16 * math.pi)) * (3 * c * c - 1) + 0j,
    (2, 1): -math.sqrt(15 / (8 * math.pi)) * s_ * c * e,
    (2, 2): math.sqrt(15 / (32 * math.pi)) * s_ * s_ * e * e,
}
print(f"  theta = {th}, phi = {ph}")
worst = 0.0
for (l, m), want in formulas.items():
    got = qm.spherical_harmonic(l, m, th, ph)
    worst = max(worst, abs(got - want))
    print(f"  Y_{l}^{m if m <= 0 else '+' + str(m):<2} = {got.real:+.10f} {got.imag:+.10f}i")
print(f"  max |module - formula| below 1e-14")
CHECK(worst < 1e-14, "seven harmonics agree with their closed forms")
CHECK_CLOSE(qm.spherical_harmonic(1, 0, th, ph).real, 0.3737038139, 1e-10, "Y_1^0(0.7, 1.9) = 0.3737038139")
CHECK_CLOSE(math.sqrt(3 / (4 * math.pi)) * math.cos(0.7), 0.3737038139, 1e-10, "sqrt(3/4pi) cos 0.7")

example("9.13", "Nodes and parity")
print("  l  m   zeros of P_l^m(cos theta) in (0, pi)   l - |m|   parity Y(pi - th, phi + pi)/Y")
tt = np.linspace(1e-6, math.pi - 1e-6, 200001)
for l in range(4):
    for m in range(0, l + 1):
        vals = qm.spherical_harmonic(l, m, tt, 0.0).real
        zeros = int(np.sum(np.sign(vals[:-1]) * np.sign(vals[1:]) < 0))
        par = qm.spherical_harmonic(l, m, math.pi - 0.9, 0.4 + math.pi) / qm.spherical_harmonic(l, m, 0.9, 0.4)
        print(f"  {l}  {m}   {zeros:>20d}                    {l - abs(m)}         {par.real:+.0f}")
        CHECK(zeros == l - abs(m), "Y_%d^%d has l - |m| nodal cones", l, m)
        CHECK(abs(par - (-1) ** l) < 1e-12, "parity of Y_%d^%d is (-1)^l", l, m)

example("9.14", "The argument-order trap")
th, ph = 0.7, 1.9
right = qm.spherical_harmonic(1, 1, th, ph)
swapped = special.sph_harm_y(1, 1, ph, th)            # old (phi, theta) order kept
y31 = qm.spherical_harmonic(3, 1, th, ph)
ported = special.sph_harm_y(1, 3, ph, th)             # old sph_harm(m=1, l=3, phi, theta), names kept
for label, z in (("Y_1^1(theta = 0.7, phi = 1.9)", right), ("sph_harm_y(1, 1, 1.9, 0.7)", swapped),
                 ("Y_3^1(theta = 0.7, phi = 1.9)", y31), ("sph_harm_y(1, 3, 1.9, 0.7)", ported)):
    print(f"  {label:30s} = {z.real + 0.0:+.8f} {z.imag + 0.0:+.8f}i")
CHECK(abs(right - (-math.sqrt(3 / (8 * math.pi)) * math.sin(th) * np.exp(1j * ph))) < 1e-14, "Y_1^1 correct")
CHECK(abs(swapped - (-math.sqrt(3 / (8 * math.pi)) * math.sin(ph) * np.exp(1j * th))) < 1e-14,
      "swapped angles give Y_1^1(1.9, 0.7)")
CHECK(abs(swapped - right) > 0.3, "and that is a different number")
CHECK(ported == 0, "m > l returns 0 without an error")

example("9.15", "Gauss-Legendre points in cos theta")
print("  harmonics l <= 4, 10 points in phi")
print("  n_theta   max|G - I|    <Y_3^0|Y_3^0>   <Y_4^0|Y_4^0>")
for nt in (3, 4, 5, 6):
    G, labels = qm.spherical_harmonic_gram(4, n_theta=nt)
    dev = np.abs(G - np.eye(25)).max()
    i3, i4 = labels.index((3, 0)), labels.index((4, 0))
    dtxt = f"{dev:.6f}  " if dev > 1e-13 else "below 1e-13"
    print(f"     {nt}      {dtxt}     {G[i3, i3].real:.6f}        {G[i4, i4].real:.6f}")
    if nt == 3:
        CHECK(abs(G[i3, i3]) < 1e-14, "3 points: the nodes are the zeros of P_3, so <Y_3^0|Y_3^0> = 0")
        CHECK_CLOSE(dev, 1.006230590, 1e-8, "3 points: max |G - I|")
    if nt == 4:
        CHECK(abs(G[i4, i4]) < 1e-14, "4 points: <Y_4^0|Y_4^0> = 0")
        CHECK_CLOSE(dev, 1.0, 1e-12, "4 points: max |G - I| = 1")
    if nt >= 5:
        CHECK(dev < 1e-13, "%d points: exact (degree 8 <= 2n - 1)", nt)
CHECK(np.allclose(np.polynomial.legendre.leggauss(3)[0], np.sort(np.roots([5 / 2, 0, -3 / 2, 0]).real)),
      "the 3 Gauss nodes are the zeros of P_3")

example("9.16", "Equally spaced points in phi")
G, labels = qm.spherical_harmonic_gram(4)
print(f"  harmonics l <= 4: {len(labels)} functions; default {4 + 2} x {2 * 4 + 2} points: max|G - I| below 1e-13")
CHECK(len(labels) == 25, "(lmax + 1)^2 = 25")
CHECK(np.abs(G - np.eye(25)).max() < 1e-13, "default quadrature exact")
print("  n_phi   max|G - I|    worst entry")
for nphi in (8, 9, 10):
    G, labels = qm.spherical_harmonic_gram(4, n_phi=nphi)
    D = np.abs(G - np.eye(25))
    i, j = np.unravel_index(D.argmax(), D.shape)
    if D.max() > 1e-13:
        print(f"   {nphi:2d}     {D.max():.6f}      <Y_{labels[i][0]}^{labels[i][1]:+d}|Y_{labels[j][0]}^{labels[j][1]:+d}> = {G[i, j].real:.6f}")
        CHECK(sorted([labels[i], labels[j]]) == [(4, -4), (4, 4)], "8 points alias m' - m = 8")
        CHECK_CLOSE(G[i, j].real, 1.0, 1e-12, "aliased overlap <Y_4^-4|Y_4^4> = 1")
    else:
        print(f"   {nphi:2d}     below 1e-13")
        CHECK(D.max() < 1e-13, "%d points in phi: exact", nphi)
k = 8
for N in (8, 9):
    ssum = np.exp(1j * k * 2 * np.pi * np.arange(N) / N).sum() / N
    CHECK(abs(ssum - (1 if N == 8 else 0)) < 1e-14, "trapezoid mean of e^{8i phi} on %d points", N)

# ===========================================================================
# 9.3 Central potentials and the radial equation
# ===========================================================================
example("9.17", "One state, two Laplacians")
p = np.array([0.3, -0.4, 0.5])
psi = lambda q: q[2] * np.exp(-0.5 * (q @ q))
d = 1e-3
lap = sum((psi(p + d * e) - 2 * psi(p) + psi(p - d * e)) / d**2 for e in np.eye(3))
cart = (-0.5 * lap + 0.5 * (p @ p) * psi(p)) / psi(p)
r0 = math.sqrt(p @ p)
u = lambda r: r**2 * np.exp(-0.5 * r**2)
u2 = (u(r0 + d) - 2 * u(r0) + u(r0 - d)) / d**2
rad = (-0.5 * u2 + (0.5 * r0**2 + qm.centrifugal_potential(1, r0)) * u(r0)) / u(r0)
print(f"  psi = z exp(-r^2/2) at (0.3, -0.4, 0.5), r = {r0:.6f}")
print(f"  Cartesian:  (H psi)/psi = {cart:.5f}")
print(f"  radial, l = 1, u = r^2 exp(-r^2/2):  (H u)/u = {rad:.5f}   2 n_r + l + 3/2 = 2.5")
CHECK_CLOSE(cart, 2.5, 1e-5, "Cartesian finite differences give E = 5/2")
CHECK_CLOSE(rad, 2.5, 1e-5, "radial equation with the centrifugal term gives E = 5/2")

example("9.18", "A particle in a spherical box")
print("  V = 0 for r < 1, hbar = m = 1; radial FD with n = 2000 against x^2/2, j_l(x) = 0")
for l in range(3):
    E, vec, r, h = qm.radial_levels_uniform(lambda r: 0 * r, l, 1.0, 2000, k=2)
    x = spherical_bessel_zeros(l, 2)
    exact = [z * z / 2 for z in x]
    print(f"  l = {l}: FD {E[0]:.4f} {E[1]:.4f}   Bessel {exact[0]:.4f} {exact[1]:.4f}   (zeros {x[0]:.4f} {x[1]:.4f})")
    CHECK(np.abs(E - exact).max() < 1e-4, "l = %d: FD levels = Bessel zeros^2/2 to 1e-4", l)
    if l == 0:
        CHECK_CLOSE(exact[0], math.pi**2 / 2, 1e-12, "l = 0: x = pi, E = pi^2/2")
        CHECK_CLOSE(exact[1], 2 * math.pi**2, 1e-12, "l = 0: x = 2 pi")
CHECK_CLOSE(spherical_bessel_zeros(1, 1)[0], 4.493409458, 1e-9, "first zero of j_1 = tan x - x root")
CHECK_CLOSE(optimize.brentq(lambda x: math.tan(x) - x, 4.0, 4.6), 4.493409458, 1e-9, "tan x = x")

example("9.19", "Shells of the spherical box")
levels = []
for l in range(7):
    for n_r, x in enumerate(spherical_bessel_zeros(l, 3)):
        levels.append((x, n_r + 1, l))
levels.sort()
names = "spdfghi"
print("  level  x = ka     E = x^2/2   2l+1   states (x2 for spin)  running total")
total = 0
totals = []
for x, n, l in levels[:10]:
    total += 2 * (2 * l + 1)
    totals.append(total)
    print(f"   {n}{names[l]}    {x:7.4f}   {x * x / 2:8.4f}    {2 * l + 1:2d}         {2 * (2 * l + 1):2d}              {total}")
CHECK(totals == [2, 8, 18, 20, 34, 40, 58, 68, 90, 92], "shell closures of the spherical box")
CHECK([f"{n}{names[l]}" for _, n, l in levels[:10]] == ["1s", "1p", "1d", "2s", "1f", "2p", "1g", "2d", "1h", "3s"],
      "level order 1s 1p 1d 2s 1f 2p 1g 2d 1h 3s")

example("9.20", "The effective potential of the 3D oscillator")
print("  l   r_min (numeric)  (l(l+1))^(1/4)   V_eff,min   sqrt(l(l+1))   lowest E   E - V_eff,min")
for l in (1, 2, 3, 10):
    res = optimize.minimize_scalar(lambda r: 0.5 * r * r + qm.centrifugal_potential(l, r),
                                   bounds=(0.1, 10), method="bounded", options={"xatol": 1e-10})
    E, *_ = qm.radial_levels_uniform(lambda r: 0.5 * r * r, l, 12.0, 3000, k=1)
    rm, vm = (l * (l + 1)) ** 0.25, math.sqrt(l * (l + 1))
    print(f"  {l:2d}     {res.x:.6f}        {rm:.6f}        {res.fun:.6f}     {vm:.6f}    {E[0]:.4f}     {E[0] - vm:.4f}")
    CHECK_CLOSE(res.x, rm, 1e-7, "r_min = (l(l+1))^(1/4)")
    CHECK_CLOSE(res.fun, vm, 1e-10, "V_min = sqrt(l(l+1))")
    CHECK_CLOSE(E[0], l + 1.5, 2e-4, "lowest level l + 3/2")
    CHECK_CLOSE(E[0] - vm, l + 1.5 - vm, 2e-4, "E - V_min")
    CHECK(abs((l + 1.5 - vm) - 1) < 0.09, "the gap tends to 1 = zero point of omega_r = 2")
for l in (1, 2, 3, 10):
    rm, dd = (l * (l + 1)) ** 0.25, 1e-4
    veff = lambda r: 0.5 * r * r + qm.centrifugal_potential(l, r)
    curv = (veff(rm + dd) - 2 * veff(rm) + veff(rm - dd)) / dd**2
    CHECK_CLOSE(curv, 4.0, 1e-6, "V_eff'' at r_min = 4 for every l (omega_r = 2)")

example("9.21", "u grows like r^(l+1)")
print("  ground state of each l, V = r^2/2, r_max = 10, n = 1500; slope of ln u between r = 0.1 and 0.2")
print("  l   measured slope   exact for r^(l+1) e^(-r^2/2)   l + 1")
for l in range(4):
    E, vec, r, h = qm.radial_levels_uniform(lambda r: 0.5 * r * r, l, 10.0, 1500, k=1)
    i1, i2 = np.argmin(abs(r - 0.1)), np.argmin(abs(r - 0.2))
    u0 = vec[:, 0]
    slope = math.log(abs(u0[i2] / u0[i1])) / math.log(r[i2] / r[i1])
    exact = (l + 1) - (r[i2] ** 2 - r[i1] ** 2) / (2 * math.log(r[i2] / r[i1]))
    print(f"  {l}      {slope:.4f}             {exact:.4f}                {l + 1}")
    CHECK(abs(slope - exact) < 2e-3, "l = %d: log slope matches r^(l+1) e^(-r^2/2)", l)

example("9.22", "The 3D oscillator on the radial grid")
print("  V = r^2/2 (hbar = m = omega = 1), r_max = 10, n = 1500")
levels = {}
for l in range(3):
    E, vec, r, h = qm.radial_levels_uniform(lambda r: 0.5 * r * r, l, 10.0, 1500, k=3)
    levels[l] = E
    exact = np.array([2 * nr + l + 1.5 for nr in range(3)])
    print(f"  l = {l}: " + "  ".join(f"{e:.6f}" for e in E) + "   exact " + "  ".join(f"{x:.1f}" for x in exact))
    CHECK(np.abs(E - exact).max() < 1e-4, "l = %d: E = 2 n_r + l + 3/2 to 1e-4", l)
print(f"  h = {h:.6f}")
CHECK_CLOSE(h, 10.0 / 1501, 1e-15, "h = r_max/(n + 1)")
pred = [n1 + 0.5 - h * h * (2 * n1 * n1 + 2 * n1 + 1) / 32 for n1 in (1, 3, 5)]
print("  l = 0 against the odd 1D levels n + 1/2 - h^2 (2n^2 + 2n + 1)/32, n = 1, 3, 5: "
      + "  ".join(f"{x:.6f}" for x in pred))
CHECK(np.abs(levels[0] - pred).max() < 1e-8, "l = 0 radial levels = odd 1D oscillator levels with Chapter 5's O(h^2) error")

example("9.23", "Counting the states of level N two ways")
print("  N   E      Cartesian (n_x, n_y, n_z)   (n_r, l) pairs        states   (N+1)(N+2)/2")
for N in range(6):
    cart = sum(1 for nx in range(N + 1) for ny in range(N + 1) for nz in range(N + 1) if nx + ny + nz == N)
    pairs = [(nr, N - 2 * nr) for nr in range(N // 2 + 1)]
    sph = sum(2 * l + 1 for _, l in pairs)
    ptxt = " ".join(f"({nr},{l})" for nr, l in pairs)
    print(f"  {N}  {N + 1.5:4.1f}   {cart:10d}                 {ptxt:20s}  {sph:4d}      {(N + 1) * (N + 2) // 2:4d}")
    CHECK(cart == sph == (N + 1) * (N + 2) // 2, "N = %d: both counts equal (N+1)(N+2)/2", N)

example("9.24", "Accidental degeneracy is exact; its grid splitting is O(h^2)")
print("  E(n_r = 1, l = 0) - E(n_r = 0, l = 2), both exactly 7/2")
gaps = []
for n in (750, 1500, 3000):
    E0, *_ = qm.radial_levels_uniform(lambda r: 0.5 * r * r, 0, 10.0, n, k=2)
    E2, *_ = qm.radial_levels_uniform(lambda r: 0.5 * r * r, 2, 10.0, n, k=1)
    gaps.append(E0[1] - E2[0])
    print(f"  n = {n:4d}, h = {10.0 / (n + 1):.5f}: gap {gaps[-1]:+.2e}")
print(f"  ratios {gaps[0] / gaps[1]:.2f}  {gaps[1] / gaps[2]:.2f}  (h^2 scaling: 4)")
CHECK(abs(gaps[1]) < 1e-4 and abs(abs(gaps[1]) - 2.8e-5) < 0.05e-5, "gap 2.8e-5 at n = 1500")
CHECK(abs(gaps[0] / gaps[1] - 4) < 0.05 and abs(gaps[1] / gaps[2] - 4) < 0.05, "gap shrinks like h^2")
xs0 = spherical_bessel_zeros(0, 2)
xs2 = spherical_bessel_zeros(2, 1)
print(f"  spherical box for comparison: E(2s) - E(1d) = {xs0[1] ** 2 / 2 - xs2[0] ** 2 / 2:.4f} (no degeneracy)")
CHECK_CLOSE(xs0[1] ** 2 / 2 - xs2[0] ** 2 / 2, 3.1305, 1e-4, "box splitting 2s - 1d")

# ===========================================================================
# 9.4 The vector model and its limits
# ===========================================================================
example("9.25", "The cone angle")
print("  l    m   sqrt(l(l+1))   cone angle (deg)   <L_x^2> + <L_y^2>")
for l, m in ((1, 1), (2, 2), (2, 1), (2, 0), (10, 10)):
    jx, jy, jz = qm.angular_momentum_matrices(l)
    st = basis_state(l, m)
    perp = (qm.expectation(jx @ jx, st) + qm.expectation(jy @ jy, st)).real
    ang = math.degrees(qm.vector_model_angle(l, m))
    print(f"  {l:2d}  {m:2d}     {math.sqrt(l * (l + 1)):.4f}         {ang:6.2f}             {perp:.4f}")
    CHECK_CLOSE(perp, l * (l + 1) - m * m, 1e-12, "<L_x^2> + <L_y^2> = l(l+1) - m^2")
    CHECK_CLOSE(ang, math.degrees(math.acos(m / math.sqrt(l * (l + 1)))), 1e-10, "cone angle")
    if m == l:
        CHECK_CLOSE(ang, math.degrees(math.atan(1 / math.sqrt(l))), 1e-10, "m = l: angle = arctan(1/sqrt l)")
CHECK_CLOSE(math.degrees(qm.vector_model_angle(1, 1)), 45.0, 1e-12, "45 deg at l = 1")
CHECK_CLOSE(math.degrees(qm.vector_model_angle(2, 2)), 35.26438968, 1e-8, "35.26 deg at l = 2")
CHECK_CLOSE(math.degrees(qm.vector_model_angle(10, 10)), 17.54840061, 1e-8, "17.55 deg at l = 10")

example("9.26", "Measuring L_x in the states |2, m>")
jx, jy, jz = qm.angular_momentum_matrices(2)
wx, vx = np.linalg.eigh(jx)
order = np.argsort(-wx)
wx, vx = wx[order], vx[:, order]
print("  state     P(L_x = +2, +1, 0, -1, -2)            <L_x>   Delta L_x   sqrt((6 - m^2)/2)")
exact_probs = {2: [1 / 16, 1 / 4, 3 / 8, 1 / 4, 1 / 16], 1: [1 / 4, 1 / 4, 0, 1 / 4, 1 / 4],
               0: [3 / 8, 0, 1 / 4, 0, 3 / 8]}
for m in (2, 1, 0, -1, -2):
    st = basis_state(2, m)
    probs = np.abs(vx.conj().T @ st) ** 2
    mean = qm.expectation(jx, st).real
    dl = qm.operator_spread(jx, st)
    print(f"  {'|2,%s>' % (m if m <= 0 else '+%d' % m):8s} " + " ".join(f"{p:.4f}" for p in probs) + f"   {mean + 0.0:+.3f}    {dl:.4f}      {math.sqrt((6 - m * m) / 2):.4f}")
    CHECK(np.allclose(probs, exact_probs[abs(m)], atol=1e-12), "P(L_x) in |2,%d> by hand", m)
    CHECK(abs(mean) < 1e-12, "<L_x> = 0")
    CHECK_CLOSE(dl, math.sqrt((6 - m * m) / 2), 1e-12, "Delta L_x = sqrt((l(l+1) - m^2)/2)")
    CHECK_CLOSE(np.dot(probs, wx ** 2), (6 - m * m) / 2, 1e-12, "sum P k^2 = <L_x^2>")

example("9.27", "A precessing top: <L> in a field")
l, beta = 2, math.pi / 3
jx, jy, jz = qm.angular_momentum_matrices(l)
psi0 = linalg.expm(-1j * beta * jy) @ top_state(l)
H = 1.0 * jz                                            # H = omega L_z, omega = 1
print(f"  |2, 2> tilted by 60 deg about y, H = omega L_z (omega = 1)")
print("  t        <L_x>     <L_y>     <L_z>    |<L>|    Delta L_z")
for t in (0.0, math.pi / 2, math.pi, 3 * math.pi / 2):
    st = qm.unitary_propagator(H, t) @ psi0
    mx, my, mz = (qm.expectation(a, st).real for a in (jx, jy, jz))
    print(f"  {t:5.3f}   {round(mx, 4) + 0.0:+.4f}   {round(my, 4) + 0.0:+.4f}   {round(mz, 4) + 0.0:+.4f}   {math.sqrt(mx * mx + my * my + mz * mz):.4f}   {qm.operator_spread(jz, st):.4f}")
    CHECK_CLOSE(mx, l * math.sin(beta) * math.cos(t), 1e-12, "<L_x> = l sin(beta) cos(omega t)")
    CHECK_CLOSE(my, l * math.sin(beta) * math.sin(t), 1e-12, "<L_y> = l sin(beta) sin(omega t)")
    CHECK_CLOSE(mz, l * math.cos(beta), 1e-12, "<L_z> = l cos(beta)")
    CHECK_CLOSE(qm.operator_spread(jz, st), math.sqrt(l / 2) * math.sin(beta), 1e-12, "Delta L_z = sqrt(l/2) sin(beta)")
print(f"  |<L>| = l = 2, against sqrt(l(l+1)) = {math.sqrt(6):.4f}")

example("9.28", "Robertson's bound for L_x and L_y")
print("  state     Delta L_x   Delta L_y   product   bound |<L_z>|/2")
for l, m in ((1, 1), (2, 2), (10, 10), (2, 1), (2, 0)):
    jx, jy, jz = qm.angular_momentum_matrices(l)
    st = basis_state(l, m)
    dx, dy = qm.operator_spread(jx, st), qm.operator_spread(jy, st)
    bound = qm.robertson_bound(jx, jy, st)
    print(f"  {'|%d,%d>' % (l, m):9s} {dx:.4f}      {dy:.4f}      {dx * dy:.4f}    {bound:.4f}")
    CHECK_CLOSE(dx * dy, (l * (l + 1) - m * m) / 2, 1e-12, "product = (l(l+1) - m^2)/2")
    CHECK_CLOSE(bound, abs(m) / 2, 1e-12, "bound = |m|/2")
    if m == l:
        CHECK_CLOSE(dx, math.sqrt(l / 2), 1e-12, "Delta L_x = sqrt(l/2) in |l, l>")
        CHECK_CLOSE(dx * dy, bound, 1e-12, "|l, l> saturates the bound")

example("9.29", "How slowly the cone closes")
print("  l          cone angle (rad)   1/sqrt(l)       ratio")
for l in (1, 10, 100, 10000, 10**8):
    ang = float(qm.vector_model_angle(l, l))
    print(f"  {l:<9d}  {ang:.6e}       {1 / math.sqrt(l):.6e}    {ang * math.sqrt(l):.6f}")
    CHECK_CLOSE(ang, math.atan(1 / math.sqrt(l)), 1e-12, "angle = arctan(1/sqrt(l))")
CHECK_CLOSE(float(qm.vector_model_angle(10**8, 10**8)) * 1e4, 1.0, 1e-8, "ratio -> 1")
inertia = 0.5 * 0.05 * 0.02**2                           # solid disc, 50 g, radius 2 cm
omega = 2 * math.pi * 20                                 # 20 revolutions per second
Lc = inertia * omega
lq = Lc / qm.HBAR
print(f"  toy top: I = {inertia:.1e} kg m^2, omega = {omega:.2f} rad/s, L = {Lc:.4e} J s")
print(f"  l = L/hbar = {lq:.3e}, cone angle = {1 / math.sqrt(lq):.1e} rad")
CHECK_CLOSE(lq, Lc / 1.054571817e-34, 1e-9, "hbar from CODATA")
CHECK(1e-16 < 1 / math.sqrt(lq) < 1e-15, "cone angle of a toy top is ~3e-16 rad")

# ===========================================================================
# Exercise answers (not quoted in the chapter)
# ===========================================================================
print("\n--- Exercise answers")
# Ex 9.2: [L_z, x] 1 = i y, [L_z, y] 1 = -i x, [L_z, z] = 0 (polynomial matrices, hbar = 1)
lx, ly, lz, basis = polynomial_L(1)
xv, yv, zv = np.eye(3, dtype=complex)
CHECK(np.allclose(lz @ xv, 1j * yv) and np.allclose(lz @ yv, -1j * xv) and np.allclose(lz @ zv, 0),
      "Ex 9.2: L_z x = i y, L_z y = -i x, L_z z = 0")
# Ex 9.3 and 9.24: L^2 on degree 3 and 4
lx, ly, lz, basis = polynomial_L(3)
ev = np.round(np.sort(np.linalg.eigvals(lx @ lx + ly @ ly + lz @ lz).real), 9)
print("  Ex 9.3: L^2 on degree 3: " + " ".join(f"{e + 0.0:.0f}" for e in ev))
CHECK(list(ev) == [2, 2, 2] + [12] * 7, "Ex 9.3: degree 3 holds l = 1 (x3) and l = 3 (x7)")
lx, ly, lz, basis = polynomial_L(4)
ev = np.round(np.sort(np.linalg.eigvals(lx @ lx + ly @ ly + lz @ lz).real), 9)
CHECK(list(ev) == [0] + [6] * 5 + [20] * 9, "Ex 9.24: degree 4 holds l = 0, 2, 4")
# Ex 9.5: ladder norms
jp, jm = qm.angular_momentum_ladders(2)
n1 = np.linalg.norm(jp @ basis_state(2, 0)) ** 2
n2 = np.linalg.norm(jm @ basis_state(2, -1)) ** 2
print(f"  Ex 9.5: ||J+|2,0>||^2 = {n1:.6f}, ||J-|2,-1>||^2 = {n2:.6f}")
CHECK_CLOSE(n1, 6, 1e-12, "Ex 9.5: 6")
CHECK_CLOSE(n2, 4, 1e-12, "Ex 9.5: 4")
# Ex 9.6: J_x = +1 eigenvector for j = 1
jx, jy, jz = qm.angular_momentum_matrices(1)
w, v = np.linalg.eigh(jx)
probs = np.abs(v[:, -1]) ** 2
print(f"  Ex 9.6: J_x = +1 eigenvector, P(m = 1, 0, -1) = {probs[0]:.4f} {probs[1]:.4f} {probs[2]:.4f}")
CHECK(np.allclose(probs, [0.25, 0.5, 0.25], atol=1e-12), "Ex 9.6: 1/4, 1/2, 1/4")
CHECK(np.allclose(np.abs(v[:, -1]), [0.5, 1 / math.sqrt(2), 0.5], atol=1e-12), "Ex 9.6: (1/2, 1/sqrt2, 1/2)")
# Ex 9.7: Tr J^2 identities
for j in (1, 1.5, 2, 3):
    jx, jy, jz = qm.angular_momentum_matrices(j)
    want = j * (j + 1) * (2 * j + 1) / 3
    CHECK_CLOSE(np.trace(jx @ jx).real, want, 1e-12, "Ex 9.7: Tr J_x^2")
    CHECK_CLOSE(np.trace(jy @ jy).real, want, 1e-12, "Ex 9.7: Tr J_y^2")
    CHECK_CLOSE(np.trace(jz @ jz).real, want, 1e-12, "Ex 9.7: Tr J_z^2")
jz2 = qm.angular_momentum_matrices(2)[2]
print("  Ex 9.7: Tr J_z^2 for j = 2: %.0f" % np.trace(jz2 @ jz2).real)
CHECK_CLOSE(np.trace(jz2 @ jz2).real, 10, 1e-12, "Ex 9.7: 10")
# Ex 9.10: Y_1^1 normalization from sin(theta) e^{i phi}
u, wu = np.polynomial.legendre.leggauss(10)
norm2 = 2 * math.pi * np.sum(wu * (1 - u ** 2))
print(f"  Ex 9.10: int sin^2(theta) dOmega = {norm2:.6f} = 8 pi/3, factor sqrt(3/(8 pi)) = {math.sqrt(3 / (8 * math.pi)):.6f}")
CHECK_CLOSE(norm2, 8 * math.pi / 3, 1e-13, "Ex 9.10: 8 pi/3")
CHECK_CLOSE(math.sqrt(3 / (8 * math.pi)), 0.345494, 1e-6, "Ex 9.10: 0.345494")
# Ex 9.11: L- Y_1^0 = sqrt(2) Y_1^-1
th = np.array([0.6, 1.3])
ratio = L_minus_differential(lambda t, p: qm.spherical_harmonic(1, 0, t, p), th, 0.4) \
    / qm.spherical_harmonic(1, -1, th, 0.4)
CHECK(np.allclose(ratio, math.sqrt(2), atol=1e-8), "Ex 9.11: L- Y_1^0 = sqrt 2 Y_1^-1")
# Ex 9.12: Unsold
tt = np.array([0.3, 1.0, 2.2])
for l in range(5):
    tot = sum(abs(qm.spherical_harmonic(l, m, tt, 0.7)) ** 2 for m in range(-l, l + 1))
    CHECK(np.allclose(tot, (2 * l + 1) / (4 * math.pi), atol=1e-14), "Ex 9.12: Unsold l = %d", l)
print(f"  Ex 9.12: sum_m |Y_3^m|^2 = 7/(4 pi) = {7 / (4 * math.pi):.6f}")
CHECK_CLOSE(7 / (4 * math.pi), 0.557042, 1e-6, "Ex 9.12: 0.557042")
# Ex 9.13: x/r and y/r
th, ph = 0.8, 2.1
ym, yp = qm.spherical_harmonic(1, -1, th, ph), qm.spherical_harmonic(1, 1, th, ph)
CHECK(abs(math.sqrt(2 * math.pi / 3) * (ym - yp) - math.sin(th) * math.cos(ph)) < 1e-14, "Ex 9.13: x/r")
CHECK(abs(1j * math.sqrt(2 * math.pi / 3) * (ym + yp) - math.sin(th) * math.sin(ph)) < 1e-14, "Ex 9.13: y/r")
# Ex 9.14: parity of the whole multiplet (checked for l <= 3 in Example 9.13, here l = 4, all m)
for m in range(-4, 5):
    par = qm.spherical_harmonic(4, m, math.pi - 0.9, 0.4 + math.pi) / qm.spherical_harmonic(4, m, 0.9, 0.4)
    CHECK(abs(par - 1) < 1e-12, "Ex 9.14: Y_4^%d is even", m)
# Ex 9.15: minimum quadrature for lmax = 10
for nt, nphi, good in ((11, 21, True), (10, 21, False), (11, 20, False)):
    G, lab = qm.spherical_harmonic_gram(10, n_theta=nt, n_phi=nphi)
    dev = np.abs(G - np.eye(len(lab))).max()
    CHECK((dev < 1e-12) == good, "Ex 9.15: lmax = 10 with %d x %d points exact: %s", nt, nphi, good)
    if not good:
        CHECK(dev > 0.5, "Ex 9.15: error of order 1")
print("  Ex 9.15: lmax = 10 needs 11 x 21 points; 10 x 21 and 11 x 20 fail; 121 harmonics")
CHECK(len(lab) == 121, "Ex 9.15: 121 harmonics")
# Ex 9.16: Monte Carlo 1/sqrt(N) = 1e-13
CHECK_CLOSE(1 / math.sqrt(1e26), 1e-13, 1e-20, "Ex 9.16: N = 1e26")
# Ex 9.18: l = 0 sphere levels = odd levels of a 1D well of width 2a (a = 1) = levels of width a
E, *_ = qm.radial_levels_uniform(lambda r: 0 * r, 0, 1.0, 2000, k=3)
odd = [qm.infinite_well_energy(2 * k, 2.0) for k in (1, 2, 3)]
same = [qm.infinite_well_energy(k, 1.0) for k in (1, 2, 3)]
CHECK(np.allclose(odd, same, rtol=1e-14), "Ex 9.18: odd levels of width 2a = levels of width a")
CHECK(np.abs(E - np.array(odd)).max() < 1e-3, "Ex 9.18: FD sphere l = 0 levels match")
# Ex 9.19: states below E = 30 in the spherical box
cnt = 0
for l in range(8):
    for x in spherical_bessel_zeros(l, 3):
        if x * x / 2 < 30:
            cnt += 2 * (2 * l + 1)
print(f"  Ex 9.19: spin-1/2 particles below E = 30: {cnt}")
CHECK(cnt == 40, "Ex 9.19: 40")
# Ex 9.20: Gauss's theorem for grad(1/r) through the cube [-1, 1]^3
xg, wg = np.polynomial.legendre.leggauss(60)
Yg, Zg = np.meshgrid(xg, xg, indexing="ij")
flux = 6 * -np.sum(np.outer(wg, wg) / (1 + Yg**2 + Zg**2) ** 1.5)
print(f"  Ex 9.20: flux of grad(1/r) through a cube = {flux:.10f} (-4 pi = {-4 * math.pi:.10f})")
CHECK_CLOSE(flux, -4 * math.pi, 1e-9, "Ex 9.20: flux -4 pi")
# Ex 9.21: spherical well threshold z0 = pi/2, i.e. V0 = pi^2/8 for a = 1 (hbar = m = 1)
for v0, bound, want in ((1.1, False, 0.0023), (1.4, True, -0.0135)):
    E, *_ = qm.radial_levels_uniform(lambda r, v0=v0: np.where(r < 1.0, -v0, 0.0), 0, 40.0, 8000, k=1)
    CHECK((E[0] < 0) == bound, "Ex 9.21: V0 = %.1f bound: %s", v0, bound)
    CHECK(abs(E[0] - want) < 5e-5, "Ex 9.21: V0 = %.1f level %.4f", v0, want)
    print(f"  Ex 9.21: V0 = {v0}: lowest l = 0 level {E[0]:+.4f} ({'bound' if bound else 'box continuum'})")
print(f"  Ex 9.21: threshold V0 = pi^2/8 = {math.pi ** 2 / 8:.4f}")
CHECK_CLOSE(math.pi ** 2 / 8, 1.2337, 1e-4, "Ex 9.21: 1.2337")
# Ex 9.23, 9.24: oscillator counts
CHECK(sum(2 * l + 1 for l in (3, 1)) == 10 == 4 * 5 // 2, "Ex 9.23: N = 3 has 3 + 7 = 10 states")
CHECK(sum(2 * l + 1 for l in (4, 2, 0)) == 15, "Ex 9.24: N = 4 has 9 + 5 + 1 = 15")
# Ex 9.25: Richardson on the l = 0 ground level
Ea, *_ = qm.radial_levels_uniform(lambda r: 0.5 * r * r, 0, 10.0, 749, k=1)
Eb, *_ = qm.radial_levels_uniform(lambda r: 0.5 * r * r, 0, 10.0, 1499, k=1)
rich = (4 * Eb[0] - Ea[0]) / 3
print(f"  Ex 9.25: E(h = 1/75) = {Ea[0]:.8f}, E(h = 1/150) = {Eb[0]:.8f}, Richardson {rich:.8f}")
CHECK_CLOSE(Ea[0], 1.49997222, 1e-8, "Ex 9.25: E(1/75)")
CHECK_CLOSE(Eb[0], 1.49999306, 1e-8, "Ex 9.25: E(1/150)")
CHECK(abs(rich - 1.5) < 1e-8, "Ex 9.25: Richardson removes the h^2 error")
# Ex 9.26: 2D oscillator degeneracy N + 1, L_z = N, N-2, ..., -N
for N in range(6):
    CHECK(len([nx for nx in range(N + 1)]) == N + 1 == len(range(-N, N + 1, 2)), "Ex 9.26: N + 1 states, N + 1 values of m")
# Ex 9.27: <L_x^2> in |2, 1>
jx, jy, jz = qm.angular_momentum_matrices(2)
lx2 = qm.expectation(jx @ jx, basis_state(2, 1)).real
print(f"  Ex 9.27: <L_x^2> in |2,1> = {lx2:.6f}")
CHECK_CLOSE(lx2, 2.5, 1e-12, "Ex 9.27: 5/2")
# Ex 9.28: P(L_x = 0) = 0 in |2, +-1>; P(L_x = +-1) = 0 in |2, 0>
wx, vx = np.linalg.eigh(jx)
p1 = np.abs(vx.conj().T @ basis_state(2, 1)) ** 2
p0 = np.abs(vx.conj().T @ basis_state(2, 0)) ** 2
k0, kp, km = np.argmin(abs(wx)), np.argmin(abs(wx - 1)), np.argmin(abs(wx + 1))
CHECK(p1[k0] < 1e-14, "Ex 9.28: P(L_x = 0) = 0 in |2, 1>")
CHECK(p0[kp] < 1e-14 and p0[km] < 1e-14, "Ex 9.28: P(L_x = +-1) = 0 in |2, 0>")
# Ex 9.30: product / bound in |l, l-1>
for l in (2, 5, 50):
    jx, jy, jz = qm.angular_momentum_matrices(l)
    st = basis_state(l, l - 1)
    pr = qm.operator_spread(jx, st) * qm.operator_spread(jy, st)
    CHECK_CLOSE(pr, (3 * l - 1) / 2, 1e-10, "Ex 9.30: product (3l - 1)/2")
    CHECK_CLOSE(qm.robertson_bound(jx, jy, st), (l - 1) / 2, 1e-10, "Ex 9.30: bound (l - 1)/2")
CHECK_CLOSE((3 * 2 - 1) / (2 - 1), 5, 1e-15, "Ex 9.30: ratio 5 at l = 2")
# Ex 9.31: |l, 0> product l(l+1)/2
for l in (1, 2, 3):
    jx, jy, jz = qm.angular_momentum_matrices(l)
    st = basis_state(l, 0)
    CHECK_CLOSE(qm.operator_spread(jx, st) * qm.operator_spread(jy, st), l * (l + 1) / 2, 1e-12, "Ex 9.31")
# Ex 9.32: cone angle below 1 degree and below 1e-3 rad
lim1 = 1 / math.tan(math.radians(1)) ** 2
lim2 = 1 / math.tan(1e-3) ** 2
l1, l2 = math.floor(lim1) + 1, math.floor(lim2) + 1
print(f"  Ex 9.32: 1/tan^2(1 deg) = {lim1:.1f} -> l = {l1};  1/tan^2(1e-3) = {lim2:.2f} -> l = {l2}")
CHECK(l1 == 3283 and math.degrees(qm.vector_model_angle(l1, l1)) < 1 < math.degrees(qm.vector_model_angle(l1 - 1, l1 - 1)),
      "Ex 9.32: l = 3283")
CHECK(l2 == 10**6 and qm.vector_model_angle(l2, l2) < 1e-3 < qm.vector_model_angle(l2 - 1, l2 - 1), "Ex 9.32: l = 10^6")
CHECK_CLOSE(lim2, 999999.33, 1e-8, "Ex 9.32: 999,999.33")
# Section 9.4.1 text: spin one-half cone angle arccos(1/sqrt 3) = 54.74 deg
ang = math.degrees(qm.vector_model_angle(0.5, 0.5))
print(f"  9.4.1: spin one-half cone angle = {ang:.2f} deg")
CHECK_CLOSE(ang, math.degrees(math.acos(1 / math.sqrt(3))), 1e-12, "j = 1/2 cone angle = arccos(1/sqrt 3)")
CHECK_CLOSE(ang, 54.74, 5e-3, "54.74 deg")

sys.exit(book_finish(9))
