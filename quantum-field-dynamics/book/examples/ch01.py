"""ch01.py - the worked examples of Chapter 1, Path Integrals for Fields.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form (determinants, eigenvalues, Fresnel and
error functions, the hyperbolic lattice propagator), a second numerical
method (a grid sum, a momentum sum, a quadrature), or a hand count.
Natural units hbar = c = 1. The Minkowski metric is (+, -, -, -); every
lattice is Euclidean and in lattice units (a = 1) unless a spacing is given.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qfd
from scipy import special


def clean(v, digits=8):
    """Round values below the print precision to +0.0, so that no '-0.00000000' appears."""
    return 0.0 if abs(v) < 0.5 * 10.0**-digits else float(v)


def cfmt(z, digits=6):
    """A complex number as '1.234567 + 0.765432i'."""
    re, im = clean(z.real, digits), clean(z.imag, digits)
    sign = "+" if im >= 0 else "-"
    return f"{re:.{digits}f} {sign} {abs(im):.{digits}f}i"


def lattice_action_sum(phi, mass, spacing=1.0):
    """S = sum_x a^d [1/2 sum_mu ((phi_{x+mu} - phi_x)/a)^2 + 1/2 m^2 phi_x^2] on a
    periodic lattice, summed link by link (independent of free_field_kernel)."""
    d = phi.ndim
    s = 0.0
    for mu in range(d):
        s += 0.5 * np.sum(((np.roll(phi, -1, axis=mu) - phi) / spacing) ** 2)
    s += 0.5 * mass**2 * np.sum(phi**2)
    return float(spacing**d * s)


def lattice_mass(mass, spacing=1.0):
    """m-hat from cosh m-hat = 1 + m^2 a^2/2 (computed with arccosh, not the module)."""
    return math.acosh(1.0 + 0.5 * (mass * spacing) ** 2)


def ring_propagator(n, sites, mass, spacing=1.0):
    """<phi_n phi_0> on a periodic chain of `sites` sites, the closed form
    a cosh(m-hat (N/2 - n)) / (2 sinh m-hat sinh(N m-hat / 2))."""
    mh = lattice_mass(mass, spacing)
    return spacing * math.cosh(mh * (sites / 2 - n)) / (2 * math.sinh(mh) * math.sinh(sites * mh / 2))


def tridiag(n, diag, off):
    return diag * np.eye(n) + off * (np.eye(n, k=1) + np.eye(n, k=-1))


def first_version_gaussian_integral_grid(a_matrix, source=None, half_width=10.0, points=61):
    """The course's first version of qfd.gaussian_integral_grid, verbatim: it
    accepted any matrix A and silently integrated exp(-1/2 x^T A x + J^T x),
    which sees only the symmetric part of A. qfd.py now raises ValueError for
    a non-symmetric A, like gaussian_integral_closed; Example 1.8 keeps the
    first version to show what the quadratic form does with the antisymmetric part."""
    a = np.asarray(a_matrix, dtype=float)
    n = a.shape[0]
    j = np.zeros(n) if source is None else np.asarray(source, dtype=float)
    axis = np.linspace(-half_width, half_width, points)
    h = axis[1] - axis[0]
    xs = np.stack(np.meshgrid(*([axis] * n), indexing="ij"), axis=-1).reshape(-1, n)
    expo = -0.5 * np.einsum("pi,ij,pj->p", xs, a, xs) + xs @ j
    w = np.exp(expo)
    z = float(w.sum() * h**n)
    p = w / w.sum()
    mean = p @ xs
    second = np.einsum("p,pi,pj->ij", p, xs, xs)
    return z, mean, second


# ============================================================================
# 1.1 From particles to fields
# ============================================================================
example("1.1", "Composing time slices with the N-dimensional Gaussian")
# Euclidean free particle, m = 1: N slices of length eps, endpoints xa, xb.
# The N - 1 intermediate points carry the quadratic form (1/eps) tridiag(2, -1)
# and the source J = (xa/eps, 0, ..., 0, xb/eps).
xa, xb, total = 0.3, 1.1, 2.0
print(f"Euclidean free particle, x_a = {xa}, x_b = {xb}, total time {total}")
print("   N   det tridiag(2,-1)   composed kernel     one-slice kernel at T")
k_exact = math.exp(-((xb - xa) ** 2) / (2 * total)) / math.sqrt(2 * math.pi * total)
for nsl in (2, 5, 10, 40):
    eps = total / nsl
    a_mat = tridiag(nsl - 1, 2.0, -1.0) / eps
    j = np.zeros(nsl - 1)
    j[0] += xa / eps
    j[-1] += xb / eps
    integral = qfd.gaussian_integral_closed(a_mat, j)
    kernel = (2 * math.pi * eps) ** (-nsl / 2) * math.exp(-(xa**2 + xb**2) / (2 * eps)) * integral
    det_t = np.linalg.det(tridiag(nsl - 1, 2.0, -1.0))
    print(f"  {nsl:2d}   {det_t:12.6f}        {kernel:.10f}     {k_exact:.10f}")
    CHECK_CLOSE(det_t, nsl, 1e-9, f"det tridiag(2,-1) of size {nsl - 1} = {nsl}")
    CHECK_CLOSE(kernel, k_exact, 1e-12, f"{nsl} slices compose to the exact kernel")

example("1.2", "The mean path is the classical path")
nsl = 10
eps = total / nsl
a_mat = tridiag(nsl - 1, 2.0, -1.0) / eps
j = np.zeros(nsl - 1)
j[0] += xa / eps
j[-1] += xb / eps
mean = np.linalg.solve(a_mat, j)
line = xa + (xb - xa) * np.arange(1, nsl) / nsl
print(f"N = {nsl} slices: <x_k> = A^-1 J for k = 1..9")
print("  " + " ".join(f"{v:.2f}" for v in mean))
print("  straight line x_a + (x_b - x_a) k/N:")
print("  " + " ".join(f"{v:.2f}" for v in line))
CHECK(np.max(np.abs(mean - line)) < 1e-12, "A^-1 J is the straight line to 1e-12")
# the classical action of the straight line, sum (x_{k+1} - x_k)^2 / (2 eps)
path = np.concatenate(([xa], mean, [xb]))
s_cl = float(np.sum(np.diff(path) ** 2) / (2 * eps))
print(f"  action of the mean path {s_cl:.6f}   (x_b - x_a)^2/(2T) = {(xb - xa) ** 2 / (2 * total):.6f}")
CHECK_CLOSE(s_cl, (xb - xa) ** 2 / (2 * total), 1e-12, "sliced action of the mean path = continuum action")

example("1.3", "A free field is a set of independent oscillators")
ring, m_ring = 8, 0.5
k_ring = qfd.free_field_kernel((ring,), m_ring)
eig = np.sort(np.linalg.eigvalsh(k_ring))
modes = np.sort([m_ring**2 + 4 * math.sin(math.pi * kk / ring) ** 2 for kk in range(ring)])
print(f"periodic chain of {ring} sites, m = {m_ring}: eigenvalues of A against m^2 + 4 sin^2(pi k/{ring})")
for kk in range(ring):
    print(f"  {eig[kk]:.8f}   {modes[kk]:.8f}")
CHECK(np.max(np.abs(eig - modes)) < 1e-12, "eigenvalues of the chain kernel = m^2 + phat^2")
lndet = float(np.sum(np.log(modes)))
print(f"  ln det A = sum of ln(m^2 + phat^2) = {lndet:.8f}")
CHECK_CLOSE(np.linalg.slogdet(k_ring)[1], lndet, 1e-12, "ln det A = sum over modes")

example("1.4", "Correlators as derivatives of ln Z[J]")
ring6 = 6
k6 = qfd.free_field_kernel((ring6,), 0.5)
g6 = qfd.lattice_propagator_fourier((ring6,), 0.5)


def ln_z(src):
    return math.log(qfd.gaussian_integral_closed(k6, src))


hd = 1e-3
second = []
for site in range(ring6):
    e0 = np.zeros(ring6)
    e0[0] = hd
    es = np.zeros(ring6)
    es[site] += hd
    d2 = (ln_z(e0 + es) - ln_z(e0 - es) - ln_z(-e0 + es) + ln_z(-e0 - es)) / (4 * hd * hd)
    second.append(d2)
print("periodic chain of 6 sites, m = 0.5; d^2 ln Z / dJ_0 dJ_n at J = 0 by central differences, h = 1e-3:")
print("  n   d^2 ln Z      momentum sum G(n)")
for site in range(4):
    print(f"  {site}   {second[site]:.8f}    {g6[site]:.8f}")
CHECK(max(abs(second[s] - g6[s]) for s in range(ring6)) < 1e-7, "second derivative of ln Z = G(n) to 1e-7")
CHECK_CLOSE(g6[1], g6[5], 1e-14, "G(1) = G(5): the ring has no preferred direction")

example("1.5", "Time ordering comes for free")
# one oscillator (a field in 0+1 dimensions) of frequency m = 1 on a time lattice a = 0.05
m_osc, a_t, n_t = 1.0, 0.05, 400
kt = qfd.free_field_kernel((n_t,), m_osc, a_t)
gt = np.linalg.inv(kt)[0]
print(f"oscillator omega = {m_osc} on a periodic time lattice, a = {a_t}, N = {n_t} (T = {n_t * a_t:.0f})")
print("    tau    G(tau) = A^-1    G(-tau)       lattice closed form    e^(-omega|tau|)/(2 omega)")
for steps in (0, 10, 20, 40):
    tau = steps * a_t
    closed = ring_propagator(steps, n_t, m_osc, a_t)
    cont = math.exp(-m_osc * tau) / (2 * m_osc)
    print(f"   {tau:4.1f}   {gt[steps]:.8f}     {gt[(-steps) % n_t]:.8f}    {closed:.8f}             {cont:.8f}")
    CHECK_CLOSE(gt[steps], closed, 1e-10, f"A^-1 = closed-form lattice propagator at tau = {tau}")
    CHECK_CLOSE(gt[steps], gt[(-steps) % n_t], 1e-12, "G(tau) = G(-tau)")
    CHECK(abs(gt[steps] - cont) < 2e-4, "lattice approaches e^(-omega|tau|)/(2 omega)")
mhat = lattice_mass(m_osc, a_t)
print(f"  lattice frequency m-hat/a = {mhat / a_t:.8f}")
CHECK_CLOSE(mhat / a_t, 2 * math.asinh(m_osc * a_t / 2) / a_t, 1e-12, "m-hat = 2 arcsinh(ma/2)")

# ============================================================================
# 1.2 Gaussian integrals in N dimensions
# ============================================================================
example("1.6", "One variable: completing the square")
a1, j1 = 2.0, 0.6
z1_grid = qfd.gaussian_integral_grid([[a1]], [j1])[0]
z1_closed = math.sqrt(2 * math.pi / a1) * math.exp(j1**2 / (2 * a1))
print(f"a = {a1}, J = {j1}: sqrt(2 pi/a) e^(J^2/2a) = {z1_closed:.8f}, grid of 61 points = {z1_grid:.8f}")
CHECK_CLOSE(z1_grid, z1_closed, 1e-12, "one-dimensional Gaussian with a source")
print("  points   h       relative error   aliasing estimate 2 e^(-2 pi^2/(a h^2)) cos(2 pi (J/a)/h)")
for pts in (11, 21, 31):
    zg = qfd.gaussian_integral_grid([[a1]], [j1], points=pts)[0]
    hh = 20 / (pts - 1)
    alias = sum(2 * math.exp(-2 * math.pi**2 * k * k / (a1 * hh * hh)) * math.cos(2 * math.pi * k * (j1 / a1) / hh)
                for k in (1, 2, 3))
    print(f"  {pts:4d}   {hh:.3f}   {zg / z1_closed - 1:+.3e}       {alias:+.3e}")
    CHECK(abs((zg / z1_closed - 1) - alias) < 1e-3 * abs(alias) + 1e-15, "grid error is the aliasing term at %d points", pts)

example("1.7", "Three variables: the course's worked example")
A3 = np.array([[2.0, 0.5, 0.0], [0.5, 1.5, 0.3], [0.0, 0.3, 1.0]])
J3 = np.array([0.3, -0.2, 0.5])
lam = np.linalg.eigvalsh(A3)
G3 = np.linalg.inv(A3)
z3_closed = qfd.gaussian_integral_closed(A3, J3)
z3_grid, mean3, second3 = qfd.gaussian_integral_grid(A3, J3)
z3_eig = float(np.prod(np.sqrt(2 * np.pi / lam)) * math.exp(0.5 * J3 @ G3 @ J3))
det_hand = 2 * (1.5 * 1.0 - 0.3 * 0.3) - 0.5 * (0.5 * 1.0 - 0.0)
print("A = [[2, 0.5, 0], [0.5, 1.5, 0.3], [0, 0.3, 1]], J = (0.3, -0.2, 0.5)")
print("  eigenvalues of A: " + ", ".join(f"{v:.8f}" for v in lam))
print(f"  det A = {np.prod(lam):.6f}, J.A^-1.J = {J3 @ G3 @ J3:.8f}")
print(f"  product of sqrt(2 pi/lambda_i) times exp(J.A^-1.J/2) = {z3_eig:.8f}")
print(f"  closed form (2 pi)^(3/2) det(A)^(-1/2) exp(J.A^-1.J/2) = {z3_closed:.8f}")
print(f"  equal-weight sum, 61^3 points on [-10, 10]^3          = {z3_grid:.8f}")
CHECK_CLOSE(np.prod(lam), det_hand, 1e-12, "det A = 2.57 by cofactors")
CHECK_CLOSE(z3_closed, z3_eig, 1e-10, "closed form = eigenvalue product")
CHECK_CLOSE(z3_grid, z3_eig, 1e-9, "grid = eigenvalue product")
CHECK_CLOSE(z3_closed, 12.21475627, 5e-9, "Z = 12.21475627 as THEORY.md quotes")

example("1.8", "Only the symmetric part of A counts")
B2 = np.array([[2.0, 1.0], [0.0, 1.5]])
S2 = 0.5 * (B2 + B2.T)
J2 = np.array([0.3, -0.2])
zb = first_version_gaussian_integral_grid(B2, J2)[0]
zs = qfd.gaussian_integral_closed(S2, J2)
try:
    qfd.gaussian_integral_grid(B2, J2)
    grid_refuses = False
except ValueError:
    grid_refuses = True
print("B = [[2, 1], [0, 1.5]] (not symmetric), J = (0.3, -0.2)")
print(f"  grid sum with B                         = {zb:.8f}")
print(f"  closed form with (B + B^T)/2 = [[2, 0.5], [0.5, 1.5]] = {zs:.8f}")
print(f"  det B = {np.linalg.det(B2):.4f}, det (B + B^T)/2 = {np.linalg.det(S2):.4f}")
CHECK_CLOSE(zb, zs, 1e-10, "x^T B x sees only the symmetric part")
CHECK_CLOSE(np.linalg.det(S2), 2.75, 1e-12, "det of the symmetric part = 2.75")
CHECK(grid_refuses, "qfd.gaussian_integral_grid now refuses a non-symmetric A")

example("1.9", "The source is a knob: mean and covariance")
conn3 = second3 - np.outer(mean3, mean3)
mu_exact = G3 @ J3
print("  <x_i> on the grid:  " + "  ".join(f"{clean(v):.8f}" for v in mean3))
print("  A^-1 J:             " + "  ".join(f"{clean(v):.8f}" for v in mu_exact))
print("  covariance <x_i x_j> - <x_i><x_j> on the grid, row by row:")
for row in conn3:
    print("    " + "  ".join(f"{clean(v):.8f}" for v in row))
print("  A^-1, row by row:")
for row in G3:
    print("    " + "  ".join(f"{clean(v):.8f}" for v in row))
CHECK(np.max(np.abs(mean3 - mu_exact)) < 1e-10, "grid mean = A^-1 J to 1e-10")
CHECK(np.max(np.abs(conn3 - G3)) < 1e-10, "grid covariance = A^-1 to 1e-10")

example("1.10", "Four-point moments are sums over pairings")
m22 = qfd.gaussian_moment_grid(A3, (2, 2, 0))
w22 = G3[0, 0] * G3[1, 1] + 2 * G3[0, 1] ** 2
m112 = qfd.gaussian_moment_grid(A3, (1, 1, 2))
w112 = G3[0, 1] * G3[2, 2] + 2 * G3[0, 2] * G3[1, 2]
print(f"  <x1^2 x2^2>   grid {m22:.8f}   G11 G22 + 2 G12^2     = {w22:.8f}")
print(f"  <x1 x2 x3^2>  grid {m112:.8f}   G12 G33 + 2 G13 G23   = {w112:.8f}")
print("  the pairings of four labels: " + str(qfd.wick_pairings(4)))
CHECK_CLOSE(m22, w22, 1e-10, "<x1^2 x2^2> = three pairings")
CHECK_CLOSE(m22, 0.50265712, 5e-9, "<x1^2 x2^2> = 0.50265712 as THEORY.md quotes")
CHECK_CLOSE(m112, w112, 1e-10, "<x1 x2 x3^2> = three pairings")
CHECK(len(qfd.wick_pairings(4)) == 3, "wick_pairings(4) has 3 terms")

example("1.11", "Counting pairings, and the connected part")
print("  n    len(wick_pairings(n))   (n - 1)!!")
for nn in (2, 4, 6, 8, 10, 12):
    cnt = len(qfd.wick_pairings(nn))
    dfac = math.prod(range(nn - 1, 0, -2))
    print(f"  {nn:2d}   {cnt:20d}   {dfac:9d}")
    CHECK(cnt == dfac, "pairings of %d fields = (n-1)!!", nn)
CHECK(len(qfd.wick_pairings(5)) == 0, "no pairings for an odd number of fields")
x2 = qfd.gaussian_moment_grid([[2.0]], (2,))
x4 = qfd.gaussian_moment_grid([[2.0]], (4,))
x6 = qfd.gaussian_moment_grid([[2.0]], (6,))
print(f"  one variable, a = 2: <x^2> = {x2:.8f}, <x^4> = {x4:.8f}, <x^6> = {x6:.8f}")
print(f"  connected four-point part <x^4> - 3<x^2>^2 = {clean(x4 - 3 * x2**2):.8f}")
CHECK_CLOSE(x2, 0.5, 1e-12, "<x^2> = 1/a")
CHECK_CLOSE(x4, 0.75, 1e-12, "<x^4> = 3/a^2")
CHECK_CLOSE(x6, 15 / 8, 1e-12, "<x^6> = 15/a^3")
CHECK(abs(x4 - 3 * x2**2) < 1e-12, "the connected four-point function of a Gaussian vanishes")

# ============================================================================
# 1.3 The free field
# ============================================================================
example("1.12", "The lattice action is a quadratic form")
rng = np.random.default_rng(1)
phi2 = rng.normal(size=(8, 8))
k8 = qfd.free_field_kernel((8, 8), 0.5)
quad2 = 0.5 * phi2.ravel() @ k8 @ phi2.ravel()
sum2 = lattice_action_sum(phi2, 0.5)
phi3 = rng.normal(size=(4, 4, 4))
k3 = qfd.free_field_kernel((4, 4, 4), 1.0, spacing=0.5)
quad3 = 0.5 * phi3.ravel() @ k3 @ phi3.ravel()
sum3 = lattice_action_sum(phi3, 1.0, 0.5)
print("random field (seed 1), S = 1/2 phi.A.phi against the sum over links and sites:")
print(f"  8x8, m = 0.5, a = 1:       quadratic form {quad2:.8f}   link sum {sum2:.8f}")
print(f"  4x4x4, m = 1, a = 0.5:     quadratic form {quad3:.8f}   link sum {sum3:.8f}")
CHECK_CLOSE(quad2, sum2, 1e-12, "8x8 action = 1/2 phi A phi")
CHECK_CLOSE(quad3, sum3, 1e-12, "4x4x4 action with spacing = 1/2 phi A phi")
CHECK(np.allclose(k8, k8.T), "the kernel is symmetric")

example("1.13", "One Minkowski mode: the propagator i/(a + i eps)")
xs = np.linspace(-60.0, 60.0, 240001)
hx = xs[1] - xs[0]
print("weight exp(i a x^2/2 - eps x^2/2), eps = 0.1; <x^2> by the trapezoid rule on [-60, 60]")
print("     a     <x^2> quadrature          i/(a + i eps)")
for a_mode in (1.25, -1.25, 0.0):
    wgt = np.exp((1j * a_mode - 0.1) * xs**2 / 2)
    var = complex(np.sum(xs**2 * wgt) * hx / (np.sum(wgt) * hx))
    exact = 1j / (a_mode + 0.1j)
    print(f"  {a_mode:+5.2f}   {cfmt(var)}    {cfmt(exact)}")
    CHECK(abs(var - exact) < 1e-9, "one-mode propagator = i/(a + i eps) for a = %g", a_mode)
CHECK_CLOSE(abs(1j / (0.0 + 0.1j)), 10.0, 1e-12, "on shell the mode's variance is 1/eps")

example("1.14", "The lattice propagator: A^-1 equals the momentum sum")
g_mat = np.linalg.inv(k8)[0].reshape(8, 8)
g_fft = qfd.lattice_propagator_fourier((8, 8), 0.5)
p8 = 2 * np.pi * np.arange(8) / 8
den = 0.25 + 4 * np.sin(p8[:, None] / 2) ** 2 + 4 * np.sin(p8[None, :] / 2) ** 2
print("free scalar field, 8x8 periodic lattice, m = 0.5 (lattice units, a = 1):")
for (x, y) in [(0, 0), (1, 0), (1, 1), (4, 4)]:
    direct = float(np.sum(np.cos(p8[:, None] * x + p8[None, :] * y) / den) / 64)
    print(f"  G({x},{y}): A^-1 {g_mat[x, y]:.8f}   momentum sum {direct:.8f}")
    CHECK_CLOSE(g_mat[x, y], direct, 1e-12, f"G({x},{y}) A^-1 = explicit momentum sum")
CHECK(np.max(np.abs(g_mat - g_fft)) < 1e-12, "A^-1 = lattice_propagator_fourier on every site")
print(f"  sum over all sites of G(x) = {g_mat.sum():.8f} = 1/m^2")
CHECK_CLOSE(g_mat.sum(), 4.0, 1e-10, "zero-momentum sum rule: sum_x G(x) = 1/m^2")

example("1.15", "Two sources exchange a quantum")
src = np.zeros(64)
src[0] = src[3 * 8 + 0] = 1.0
w_direct = 0.5 * src @ np.linalg.solve(k8, src)
w_ratio = math.log(qfd.gaussian_integral_closed(k8, src) / qfd.gaussian_integral_closed(k8))
print("two unit sources at (0,0) and (3,0) on the 8x8 lattice, m = 0.5:")
print(f"  W = ln Z[J]/Z[0] from the 64-dimensional closed form = {w_ratio:.8f}")
print(f"  1/2 J.A^-1.J = {w_direct:.8f}")
print(f"  G(0,0) + G(3,0) = {g_fft[0, 0]:.8f} + {g_fft[3, 0]:.8f} = {g_fft[0, 0] + g_fft[3, 0]:.8f}")
CHECK_CLOSE(w_ratio, g_fft[0, 0] + g_fft[3, 0], 1e-10, "ln Z[J]/Z[0] = G(0) + G(3,0)")
CHECK_CLOSE(w_direct, g_fft[0, 0] + g_fft[3, 0], 1e-12, "W[J] for two sources")
CHECK_CLOSE(w_direct, 0.43565355, 5e-9, "W = 0.43565355 as THEORY.md quotes")

example("1.16", "A static force of range 1/m")
nt_s, nx_s, m_s = 32, 64, 0.5
g_2d = qfd.lattice_propagator_fourier((nt_s, nx_s), m_s)
g_static = g_2d.sum(axis=0)       # sum over the time separation: the p0 = 0 propagator
mh_s = lattice_mass(m_s)
print(f"two static sources on a {nt_s}x{nx_s} lattice (time x space), m = {m_s}, m-hat = {mh_s:.8f}")
print("   r   E_int = -sum_t G(t, r)    closed form -cosh(m-hat(L/2 - r))/(...)   ratio E(r+1)/E(r)")
for r in range(1, 6):
    e_int = -g_static[r]
    closed = -ring_propagator(r, nx_s, m_s)
    ratio = g_static[r + 1] / g_static[r]
    print(f"   {r}   {e_int:.8f}              {closed:.8f}                            {ratio:.8f}")
    CHECK_CLOSE(e_int, closed, 1e-12, f"static interaction energy at r = {r}")
    CHECK_CLOSE(ratio, math.exp(-mh_s), 1e-9, "interaction falls by e^-mhat per site")
print(f"  e^(-m-hat) = {math.exp(-mh_s):.8f}; infinite-lattice form -e^(-m-hat r)/(2 sinh m-hat) at r = 1:"
      f" {-math.exp(-mh_s) / (2 * math.sinh(mh_s)):.8f}")
CHECK(all(g_static[r] > g_static[r + 1] > 0 for r in range(1, 10)), "energy rises with r: an attractive force")

example("1.17", "One Minkowski mode, truncated")
exact_I = math.sqrt(2 * math.pi) * complex(math.cos(math.pi / 4), math.sin(math.pi / 4))
print("I(L) = int_{-L}^{L} exp(i x^2/2) dx;  I(inf) = sqrt(2 pi) e^(i pi/4) = " + cfmt(exact_I))
print("     L    I(L)                    |I - I(inf)|   2/L       int |integrand|")
for half in (5.0, 10.0, 20.0):
    v = qfd.fresnel_truncated(half)
    s_f, c_f = special.fresnel(half / math.sqrt(math.pi))
    v_ref = 2 * math.sqrt(math.pi) * complex(c_f, s_f)
    print(f"  {half:4.0f}    {cfmt(v)}    {abs(v - exact_I):.5f}      {2 / half:.5f}   {2 * half:.0f}")
    CHECK(abs(v - v_ref) < 1e-12, "I(%g) = 2 sqrt(pi)(C + iS) with scipy's Fresnel integrals", half)
    CHECK(abs(abs(v - exact_I) * half / 2 - 1) < 0.01, "|I(L) - I(inf)| = 2/L to 1%")

example("1.18", "Damping the mode, or rotating the contour")
eps_d = 0.01
v_eps = qfd.fresnel_truncated(1e3, eps=eps_d)
ref_eps = complex(np.sqrt(2 * np.pi / (eps_d - 1j)))
print(f"epsilon = {eps_d}: I(1000) = {cfmt(v_eps)};  sqrt(2 pi/(epsilon - i)) = {cfmt(ref_eps)}")
CHECK(abs(v_eps - ref_eps) < 1e-12, "damped integral reaches sqrt(2 pi/(eps - i))")
dev = abs(ref_eps - exact_I)
print(f"  |I_eps(inf) - I(inf)| = {dev:.6f};  first order (eps/2) sqrt(2 pi) = {eps_d / 2 * math.sqrt(2 * math.pi):.6f}")
CHECK_CLOSE(dev, eps_d / 2 * math.sqrt(2 * math.pi), 1e-4, "the eps-dependence is eps/2 relative")
ys = np.linspace(-12.0, 12.0, 4001)
rot = complex(np.exp(1j * np.pi / 4) * np.sum(np.exp(-ys**2 / 2)) * (ys[1] - ys[0]))
print(f"  rotated contour x = e^(i pi/4) y: e^(i pi/4) int exp(-y^2/2) dy = {cfmt(rot)}")
CHECK(abs(rot - exact_I) < 1e-12, "rotated contour gives sqrt(2 pi) e^(i pi/4)")

# ============================================================================
# 1.4 Grassmann integration for fermions
# ============================================================================
G = qfd.Grassmann
t0, t1, t2, t3 = (G.generator(i) for i in range(4))

example("1.19", "Anticommuting numbers in code")
prod01 = t0 * t1
prod10 = t1 * t0
sq = t0 * t0
mix = (t0 + t1) * (t0 - t1)
ex = (t0 * t1 + t2 * t3).exp()
print(f"  theta_0 theta_1 -> {prod01.terms}")
print(f"  theta_1 theta_0 -> {prod10.terms}")
print(f"  theta_0 theta_0 -> {sq.terms}")
print(f"  (theta_0 + theta_1)(theta_0 - theta_1) -> {mix.terms}")
print(f"  exp(theta_0 theta_1 + theta_2 theta_3) -> {ex.terms}")
CHECK(prod01.terms == {(0, 1): 1.0} and prod10.terms == {(0, 1): -1.0}, "theta_1 theta_0 = -theta_0 theta_1")
CHECK(sq.terms == {}, "theta_0^2 = 0")
CHECK(mix.terms == {(0, 1): -2.0}, "(t0 + t1)(t0 - t1) = -2 t0 t1")
CHECK(ex.terms == {(): 1.0, (0, 1): 1.0, (2, 3): 1.0, (0, 1, 2, 3): 1.0}, "the exponential series stops")

example("1.20", "Berezin's integral")
fa, fb = 0.7, 2.3
f_lin = G.scalar(fa) + t0 * fb
print(f"  int dtheta (a + b theta) with a = {fa}, b = {fb}: {f_lin.integrate(0).body():.6f}")
CHECK_CLOSE(f_lin.integrate(0).body(), fb, 1e-15, "int dtheta (a + b theta) = b")
shifted = G.scalar(fa) + (t0 + t1) * fb
print(f"  shifted, int dtheta_0 f(theta_0 + theta_1) -> {shifted.integrate(0).terms}")
CHECK(shifted.integrate(0).terms == {(): fb}, "translation invariance: the shift by theta_1 drops out")
cs = 3.0
scaled = G.scalar(fa) + t0 * (fb * cs)
print(f"  scaled, int dtheta f(c theta) with c = {cs}: {scaled.integrate(0).body():.6f} = c b")
CHECK_CLOSE(scaled.integrate(0).body(), cs * fb, 1e-14, "int dtheta f(c theta) = c int dtheta f(theta)")
one = qfd.grassmann_gaussian([[1.7]])
tb, th = G.generator(0), G.generator(1)
by_hand = qfd.berezin((-(tb * th * 1.7)).exp(), [0, 1]).body()
print(f"  one pair, a = 1.7: int dtheta-bar dtheta exp(-theta-bar a theta) = {one:.6f} (by hand {by_hand:.6f})")
CHECK_CLOSE(one, 1.7, 1e-14, "one Grassmann pair gives a")
CHECK_CLOSE(by_hand, 1.7, 1e-14, "berezin() on the explicit exponential gives a")

example("1.21", "The fermionic Gaussian is det A")
Bf = np.array([[2.0, 1.0], [0.5, 3.0]])
Cf = np.array([[3.0, 1.0, 0.5], [0.2, 2.0, 1.0], [0.3, -0.4, 1.5]])
two = qfd.grassmann_gaussian(Bf)
three = qfd.grassmann_gaussian(Cf)
det_b = 2.0 * 3.0 - 1.0 * 0.5
det_c = (3.0 * (2.0 * 1.5 - 1.0 * (-0.4)) - 1.0 * (0.2 * 1.5 - 1.0 * 0.3) + 0.5 * (0.2 * (-0.4) - 2.0 * 0.3))
print(f"  two pairs, A = [[2, 1], [0.5, 3]]: {two:.6f}   det A = {det_b:.6f}")
print(f"  three pairs, A = [[3, 1, 0.5], [0.2, 2, 1], [0.3, -0.4, 1.5]]: {three:.6f}   det A = {det_c:.6f}")
sym_det = np.linalg.det(0.5 * (Bf + Bf.T))
print(f"  det of the symmetric part of the 2x2 A = {sym_det:.6f} (what a bosonic integral would see)")
CHECK_CLOSE(two, det_b, 1e-12, "two pairs give det A")
CHECK_CLOSE(three, det_c, 1e-12, "three pairs give det A")
CHECK_CLOSE(det_c, 9.86, 1e-12, "det of the 3x3 = 9.86 by cofactors")
CHECK(abs(sym_det - det_b) > 0.05, "the symmetric part has a different determinant")

example("1.22", "The fermion propagator and the sign of a loop")
prop = qfd.grassmann_gaussian(Bf, insert=(0, 1)) / two
binv01 = -Bf[0, 1] / det_b
prop10 = qfd.grassmann_gaussian(Bf, insert=(1, 0)) / two
binv10 = -Bf[1, 0] / det_b
print(f"  <theta_1 theta-bar_2> = {prop:.8f}   (A^-1)_12 = -a12/det A = {binv01:.8f}")
print(f"  <theta_2 theta-bar_1> = {prop10:.8f}   (A^-1)_21 = -a21/det A = {binv10:.8f}")
CHECK_CLOSE(prop, binv01, 1e-12, "Grassmann propagator = (A^-1)_12")
CHECK_CLOSE(prop10, binv10, 1e-12, "Grassmann propagator = (A^-1)_21")
Sb = np.array([[2.0, 0.5], [0.5, 1.5]])
z_boson = qfd.gaussian_integral_closed(2 * Sb) ** 2 / math.pi**2   # complex z = x + iy: int d^2z/pi e^{-z* S z}
z_fermi = qfd.grassmann_gaussian(Sb)
print(f"  S = [[2, 0.5], [0.5, 1.5]]: complex boson Z_B = {z_boson:.8f} = 1/det S = {1 / np.linalg.det(Sb):.8f}")
print(f"  complex fermion Z_F = {z_fermi:.8f} = det S;  ln Z_B = {math.log(z_boson):.8f}, ln Z_F = {math.log(z_fermi):.8f}")
print(f"  Z_B Z_F = {z_boson * z_fermi:.12f}")
CHECK_CLOSE(z_boson, 1 / 2.75, 1e-12, "complex boson gives 1/det")
CHECK_CLOSE(z_fermi, 2.75, 1e-12, "complex fermion gives det")
CHECK_CLOSE(z_boson * z_fermi, 1.0, 1e-12, "boson and fermion loops cancel")

example("1.23", "Real generators: the Pfaffian")
P = np.array([[0, 1.0, 2, 3], [-1, 0, 4, 5], [-2, -4, 0, 6], [-3, -5, -6, 0]])
pf = qfd.grassmann_pfaffian(P)
pf_formula = P[0, 1] * P[2, 3] - P[0, 2] * P[1, 3] + P[0, 3] * P[1, 2]
pf2 = qfd.grassmann_pfaffian(np.array([[0, 2.5], [-2.5, 0]]))
print(f"  2x2, a12 = 2.5: Pf = {pf2:.6f}")
print(f"  four real generators: {pf:.6f}   Pf = a12 a34 - a13 a24 + a14 a23 = {pf_formula:.6f}")
print(f"  Pf^2 = {pf**2:.6f}   det A = {np.linalg.det(P):.6f}")
CHECK_CLOSE(pf2, 2.5, 1e-14, "2x2 Pfaffian = a12")
CHECK_CLOSE(pf, pf_formula, 1e-12, "real generators give the Pfaffian")
CHECK_CLOSE(pf, 8.0, 1e-12, "Pf = 6 - 10 + 12 = 8")
CHECK_CLOSE(pf**2, np.linalg.det(P), 1e-9, "Pf^2 = det A")

# ============================================================================
print("\n--- Exercise answers")
# Ex 1.1: det tridiag(2,-1) of size n is n + 1 (recursion D_n = 2 D_{n-1} - D_{n-2})
dd = [1, 2]
for nn in range(2, 12):
    dd.append(2 * dd[-1] - dd[-2])
print(f"  Ex 1.1: D_n for n = 0..11: {dd}")
CHECK(dd == list(range(1, 13)), "D_n = n + 1")
# Ex 1.3: 50 slices
nsl = 50
eps = total / nsl
a_mat = tridiag(nsl - 1, 2.0, -1.0) / eps
j = np.zeros(nsl - 1)
j[0] += xa / eps
j[-1] += xb / eps
k50 = (2 * math.pi * eps) ** (-nsl / 2) * math.exp(-(xa**2 + xb**2) / (2 * eps)) * qfd.gaussian_integral_closed(a_mat, j)
print(f"  Ex 1.3: 50 slices give {k50:.10f}, exact {k_exact:.10f}")
CHECK_CLOSE(k50, k_exact, 1e-12, "50 slices compose exactly")
CHECK_CLOSE(k_exact, math.exp(-0.16) / math.sqrt(4 * math.pi), 1e-15, "K = e^{-0.16}/sqrt(4 pi)")
CHECK_CLOSE(k_exact, 0.2403853247, 1e-10, "K = 0.2403853247")
# Ex 1.4: variables on a 32^3 x 64 lattice and the size of a dense kernel
nvar = 32**3 * 64
print(f"  Ex 1.4: {nvar} variables; dense kernel {nvar**2 * 8 / 1e12:.1f} TB")
CHECK(nvar == 2097152, "32^3 x 64 = 2097152")
CHECK_CLOSE(nvar**2 * 8 / 1e12, 35.2, 0.01, "dense kernel of 35 TB")
# Ex 1.6: open chain (Dirichlet) propagator is not translation invariant
nop = 8
kop = tridiag(nop, 2.0 + 0.25, -1.0)
gop = np.linalg.inv(kop)
print(f"  Ex 1.6: open chain of 8, m = 0.5: G(0,1) = {gop[0, 1]:.8f}, G(3,4) = {gop[3, 4]:.8f}")
CHECK(abs(gop[0, 1] - gop[3, 4]) > 0.01, "open chain: G depends on position, not only separation")
CHECK_CLOSE(gop[0, 1], gop[1, 0], 1e-14, "still symmetric G(0,1) = G(1,0)")
# Ex 1.7: A = [[2,1],[1,2]], J = (1,0)
z_ex = qfd.gaussian_integral_closed([[2.0, 1.0], [1.0, 2.0]], [1.0, 0.0])
z_ex_grid = qfd.gaussian_integral_grid([[2.0, 1.0], [1.0, 2.0]], [1.0, 0.0], 12.0, 201)[0]
print(f"  Ex 1.7: Z = (2 pi/sqrt 3) e^(1/3) = {z_ex:.6f} (grid {z_ex_grid:.6f})")
CHECK_CLOSE(z_ex, 2 * math.pi / math.sqrt(3) * math.exp(1 / 3), 1e-12, "Ex 1.7 closed form")
CHECK_CLOSE(z_ex_grid, 2 * math.pi / math.sqrt(3) * math.exp(1 / 3), 1e-9, "Ex 1.7 grid")
CHECK_CLOSE(z_ex, 5.062722, 1e-6, "Ex 1.7 = 5.062722")
# Ex 1.8: diag(1, 4, 9)
z_diag = qfd.gaussian_integral_closed(np.diag([1.0, 4.0, 9.0]))
print(f"  Ex 1.8: diag(1, 4, 9): Z = (2 pi)^(3/2)/6 = {z_diag:.8f}")
CHECK_CLOSE(z_diag, (2 * math.pi) ** 1.5 / 6, 1e-12, "Ex 1.8")
CHECK_CLOSE(z_diag, 2.62493499, 1e-8, "Ex 1.8 value")
# Ex 1.10: pairings of 8 fields
n8 = len(qfd.wick_pairings(8))
print(f"  Ex 1.10: Wick pairings of 8 fields = {n8} = 7!! = {7 * 5 * 3}")
CHECK(n8 == 105, "105 pairings of 8")
# Ex 1.11: <x1^4> = 3 G11^2
m4 = qfd.gaussian_moment_grid(A3, (4, 0, 0))
print(f"  Ex 1.11: <x1^4> = {m4:.8f} = 3 G11^2 = {3 * G3[0, 0] ** 2:.8f}")
CHECK_CLOSE(m4, 3 * G3[0, 0] ** 2, 1e-10, "Ex 1.11")
# Ex 1.12: <x1 x2 x3 x1 x2 x3> = <x1^2 x2^2 x3^2>: 15 pairings
m222 = qfd.gaussian_moment_grid(A3, (2, 2, 2))
labels = [0, 1, 2, 0, 1, 2]
wick6 = sum(math.prod(G3[labels[p], labels[q]] for p, q in pairing) for pairing in qfd.wick_pairings(6))
print(f"  Ex 1.12: <x1^2 x2^2 x3^2> = {m222:.8f}, sum over 15 pairings = {wick6:.8f}")
CHECK_CLOSE(m222, wick6, 1e-10, "Ex 1.12 six-point moment")
g = G3
grouped = (g[0, 0] * g[1, 1] * g[2, 2] + 2 * g[0, 0] * g[1, 2] ** 2 + 2 * g[1, 1] * g[0, 2] ** 2
           + 2 * g[2, 2] * g[0, 1] ** 2 + 8 * g[0, 1] * g[1, 2] * g[0, 2])
CHECK_CLOSE(grouped, wick6, 1e-14, "Ex 1.12 grouped form with coefficients 1, 2, 2, 2, 8")
# Ex 1.14: phat^2 at p = pi/4
pq = math.pi / 4
print(f"  Ex 1.14: p = pi/4: phat^2 = {4 * math.sin(pq / 2) ** 2:.7f}, p^2 = {pq**2:.7f}, p^2 - p^4/12 = {pq**2 - pq**4 / 12:.7f}")
CHECK_CLOSE(4 * math.sin(pq / 2) ** 2, 0.5857864, 1e-7, "phat^2 at pi/4")
CHECK_CLOSE(4 * math.sin(pq / 2) ** 2, pq**2 - pq**4 / 12 + pq**6 / 360, 1e-4, "series of phat^2")
# Ex 1.15: sum rule on 16x16 with m = 0.25
g16 = qfd.lattice_propagator_fourier((16, 16), 0.25)
print(f"  Ex 1.15: 16x16, m = 0.25: sum_x G(x) = {g16.sum():.6f} = 1/m^2")
CHECK_CLOSE(g16.sum(), 16.0, 1e-9, "Ex 1.15 sum rule")
# Ex 1.17: m = 0.25 range
mh25 = lattice_mass(0.25)
print(f"  Ex 1.17: m = 0.25: m-hat = {mh25:.8f}, e^(-m-hat) = {math.exp(-mh25):.8f}, range 1/m-hat = {1 / mh25:.6f}")
CHECK_CLOSE(mh25, 2 * math.asinh(0.125), 1e-12, "m-hat(0.25)")
g2 = qfd.lattice_propagator_fourier((32, 128), 0.25).sum(axis=0)
CHECK_CLOSE(g2[4] / g2[3], math.exp(-mh25), 1e-6, "Ex 1.17 ratio on a 32x128 lattice")
# Ex 1.18: three sources: W = 3/2 G(0) + sum of pair terms
src3 = np.zeros(64)
src3[0] = src3[3 * 8] = src3[3 * 8 + 3] = 1.0
w3 = 0.5 * src3 @ np.linalg.solve(k8, src3)
w3_pairs = 1.5 * g_fft[0, 0] + g_fft[3, 0] + g_fft[0, 3] + g_fft[3, 3]
print(f"  Ex 1.18: three sources at (0,0), (3,0), (3,3): W = {w3:.8f} = 3/2 G(0) + G(3,0) + G(0,3) + G(3,3) = {w3_pairs:.8f}")
CHECK_CLOSE(w3, w3_pairs, 1e-12, "Ex 1.18")
# Ex 1.19: tail 2/L
r20 = abs(qfd.fresnel_truncated(20.0) - exact_I) * 20.0 / 2
print(f"  Ex 1.19: (L/2)|I(L) - I(inf)| at L = 20: {r20:.5f}")
CHECK_CLOSE(r20, 1.0, 1e-4, "Ex 1.19 tail ~ 2/L")
# Ex 1.20: product of N = 100 modes each truncated at L = 20
prod_rel = abs((qfd.fresnel_truncated(20.0) / exact_I) ** 100 - 1)
print(f"  Ex 1.20: 100 modes truncated at L = 20: |prod I(L)/I(inf) - 1| = {prod_rel:.4f}")
CHECK(prod_rel > 0.5, "100 truncated modes: relative error of order 1")
# Ex 1.25: one complex boson x one complex fermion
boson1 = qfd.gaussian_integral_closed(2 * 1.7 * np.eye(2)) / math.pi
print(f"  Ex 1.25: boson 1/a = {boson1:.6f}, fermion a = {one:.6f}, product = {boson1 * one:.12f}")
CHECK_CLOSE(boson1 * one, 1.0, 1e-12, "Ex 1.25 boson x fermion = 1")
CHECK_CLOSE(boson1, 0.588235, 1e-6, "Ex 1.25 1/1.7")
# Ex 1.27: Pf^2 = det for a random antisymmetric 6x6 (seed 3)
rng = np.random.default_rng(3)
X6 = rng.normal(size=(6, 6))
X6 = X6 - X6.T
pf6 = qfd.grassmann_pfaffian(X6)
print(f"  Ex 1.27: random antisymmetric 6x6 (seed 3): Pf^2 = {pf6**2:.6f}, det = {np.linalg.det(X6):.6f}")
CHECK_CLOSE(pf6**2, np.linalg.det(X6), 1e-9, "Ex 1.27 Pf^2 = det for 6x6")

sys.exit(book_finish(1))
