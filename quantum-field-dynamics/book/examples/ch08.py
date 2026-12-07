"""Chapter 8 - The Effective Potential and Symmetry Breaking.

Prints the output quoted in book/08-effective-potential.md and checks every
number the chapter states against an independent value: a closed form, a
second method (quadrature against finite differences, a lattice determinant
against a momentum sum, a series against an exact integral) or a known
constant. Natural units hbar = c = 1, Euclidean signature; one-loop
potentials in MS-bar with d = 4 - 2 eps; field values and masses in units of
the renormalization scale mu (mu = 1 unless stated), potentials in mu^4.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qfd

from scipy import integrate, optimize, special

PI2 = math.pi**2


# ---------------------------------------------------------------------------
#  Helpers that the module does not have
# ---------------------------------------------------------------------------

def d3(f, x, h):
    """Third derivative by the four-point central difference (error O(h^2))."""
    return (f(x + 1.5 * h) - 3 * f(x + 0.5 * h) + 3 * f(x - 0.5 * h) - f(x - 1.5 * h)) / h**3


def d3_rich(f, x, h):
    """Richardson-extrapolated third derivative: removes the O(h^2) error of d3."""
    return (4 * d3(f, x, h / 2) - d3(f, x, h)) / 3


def v1_cutoff_closed(m2, cutoff):
    """(1/2) int_{|k|<L} d^4k/(2 pi)^4 ln(k^2 + m^2), in closed form (derived in Section 8.1.3)."""
    L2 = cutoff**2
    return ((L2**2 - m2**2) * math.log(L2 + m2) + m2**2 * math.log(m2) - L2**2 / 2 + m2 * L2) / (64 * PI2)


def v1_cutoff_quad(m2, cutoff):
    """The same integral by radial quadrature: (1/16 pi^2) int_0^L k^3 ln(k^2 + m^2) dk."""
    val = integrate.quad(lambda k: k**3 * math.log(k * k + m2), 0, cutoff, epsabs=0, epsrel=1e-13, limit=200)[0]
    return val / (16 * PI2)


def cutoff_minus_msbar_over_m4(m2, cutoff, mu=1.0):
    """[V1_cut - V1_MSbar - a - b m^2] / m^4, with a = L^4 (ln L^2 - 1/2)/(64 pi^2) and
    b = L^2/(32 pi^2), written with log1p so that nothing large cancels."""
    L2 = cutoff**2
    x = m2 / L2
    lp = math.log1p(x)
    cut = (L2**2 * (lp - x) - m2**2 * math.log(L2) - m2**2 * lp + m2**2 * math.log(m2)) / (64 * PI2)
    ms = m2**2 * (math.log(m2 / mu**2) - 1.5) / (64 * PI2)
    return (cut - ms) / m2**2


# Zero-dimensional double well, by my own quadrature (a second method beside the module's)
_GRID = np.linspace(-4.0, 4.0, 80001)
_DX = _GRID[1] - _GRID[0]


def dw_action(phi):
    return -0.5 * phi**2 + 0.25 * phi**4


def dw_moments(J, n):
    """W(J) = ln int dphi exp(-N s + J phi), the mean, the variance and the weight at phi > 0."""
    f = -n * dw_action(_GRID) + J * _GRID
    fmax = f.max()
    w = np.exp(f - fmax)
    z = np.sum(w) * _DX
    mean = np.sum(w * _GRID) * _DX / z
    var = np.sum(w * (_GRID - mean) ** 2) * _DX / z
    right = np.sum(w[_GRID > 0]) * _DX / z
    return fmax + math.log(z), mean, var, right


def dw_source(phi_c, n):
    """The source J with <phi>_J = phi_c (root of the mean)."""
    return optimize.brentq(lambda j: dw_moments(j, n)[1] - phi_c, -60.0 * n, 60.0 * n, xtol=1e-13)


def laplace_gamma0(n):
    """Two-saddle Laplace estimate of Gamma(0)/N."""
    return -0.25 - (math.log(2) + 0.5 * math.log(math.pi / n)) / n


def so_generators(n):
    """The n(n-1)/2 antisymmetric generators of O(n)."""
    gens = []
    for a in range(n):
        for b in range(a + 1, n):
            t = np.zeros((n, n))
            t[a, b], t[b, a] = -1.0, 1.0
            gens.append(t)
    return gens


E_CODATA = math.sqrt(4 * math.pi * qfd.ALPHA)
LAM0 = 3 * E_CODATA**4 / (8 * PI2)


def sqed(x, e=E_CODATA, lam=LAM0, mu=1.0):
    """Scalar-QED V_eff as a function of a vector of real field components."""
    return float(qfd.scalar_qed_potential(np.linalg.norm(x), e, lam, mu))


# ===========================================================================
#  8.1 The effective potential
# ===========================================================================

example("8.1", "The exact effective action against the classical one")
lam = 1.0
print(f"zero-dimensional phi^4, S = x^2/2 + lam x^4/24, lam = {lam:g}")
print("  hbar   phi    exact Gamma    S(phi)     S + (hbar/2) ln S''   residual")
resid = {}
for hbar in (1.0, 0.1):
    for phi in (0.0, 1.0, 2.0):
        g, _ = qfd.zero_dim_effective_action(phi, lam, hbar)
        s = float(qfd.zero_dim_action(phi, lam))
        one = s + 0.5 * hbar * math.log(1 + lam * phi**2 / 2)
        resid[(hbar, phi)] = g - one
        print(f"  {hbar:4.1f}  {phi:4.1f}   {g:11.7f}  {s:10.7f}   {one:11.7f}        {g - one:+.3e}")
CHECK_CLOSE(qfd.zero_dim_effective_action(0.0, lam, 1.0)[0], -qfd.zero_dim_w(lam), 1e-9, "Gamma(0) = -W(0) at J = 0")
CHECK(all(abs(resid[(0.1, p)]) < 0.015 * abs(resid[(1.0, p)]) for p in (0.0, 1.0, 2.0)),
      "residual shrinks like hbar^2 (factor ~100 from hbar = 1 to 0.1)")
CHECK_CLOSE(resid[(0.1, 0.0)] / 0.1**2, 1 / 8, 0.01, "two-loop Gamma(0) ~ hbar^2 lam/8")
CHECK(resid[(1.0, 2.0)] < resid[(1.0, 1.0)] < resid[(1.0, 0.0)], "residual falls where the well is stiff")

example("8.2", "Taylor coefficients of Gamma are the 1PI vertices")
ser = qfd.zero_dim_series(4)
print("perturbative 1PI vertices at zero momentum (zero dimensions):")
print(f"  Gamma2(0) = 1 + {ser['Gamma2'][1]} lam + ({ser['Gamma2'][2]}) lam^2 + ...")
print(f"  Gamma4(0) = lam + ({ser['Gamma4'][2]}) lam^2 + ...")
CHECK(float(ser["Gamma2"][1]) == 0.5, "tadpole: Gamma2 one-loop coefficient 1/2")
CHECK(abs(float(ser["Gamma2"][2]) - (-1 / 6 - 1 / 4)) < 1e-15, "two loops: sunset -1/6 plus double scoop -1/4")
CHECK(abs(float(ser["Gamma4"][2]) - (-3 / 2)) < 1e-15, "one-loop Gamma4: three channels of lam^2/2")
lam = 0.1
h = 1e-3
gp = qfd.zero_dim_effective_action(h, lam)[0]
g0 = qfd.zero_dim_effective_action(0.0, lam)[0]
gam2_fd = 2 * (gp - g0) / h**2
x2 = qfd.zero_dim_w(lam, moment=2)
x4 = qfd.zero_dim_w(lam, moment=4)
gam4_mom = -(x4 - 3 * x2**2) / x2**4
s2 = 1 + lam / 2 - 5 * lam**2 / 12
g4c = [float(c) for c in ser["Gamma4"]]
s4 = lam - 1.5 * lam**2
partial = [sum(g4c[k] * lam**k for k in range(kmax + 1)) for kmax in (2, 3, 4)]
print(f"lam = {lam}:")
print(f"  Gamma''(0): second difference {gam2_fd:.7f}   1/<x^2> {1 / x2:.7f}   two-loop series {s2:.7f}")
print(f"  Gamma''''(0): -<x^4>_c/<x^2>^4 {gam4_mom:.7f}   series through lam^2, lam^3, lam^4: {partial[0]:.7f}, {partial[1]:.7f}, {partial[2]:.7f}")
CHECK_CLOSE(gam2_fd, 1 / x2, 1e-7, "Gamma''(0) by finite differences = 1/<x^2>")
CHECK_CLOSE(1 / x2 - s2, 5 / 6 * lam**3, 0.2 * lam**3, "Gamma2 series error is the lam^3 term (5/6)")
CHECK(g4c[3] == 21 / 4 and g4c[4] == -45 / 2, "Gamma4 coefficients 21/4, -45/2")
CHECK(abs(partial[2] - gam4_mom) < abs(partial[0] - gam4_mom) < 0.005, "partial sums approach the exact vertex")

example("8.3", "Gamma'(phi) is the source")
lam = 1.0
print("phi    J from the Legendre transform   dGamma/dphi (central difference)   classical S'(phi)")
for phi in (0.5, 1.0, 2.0):
    g, j = qfd.zero_dim_effective_action(phi, lam)
    hh = 1e-4
    dg = (qfd.zero_dim_effective_action(phi + hh, lam)[0] - qfd.zero_dim_effective_action(phi - hh, lam)[0]) / (2 * hh)
    print(f"{phi:3.1f}    {j:.7f}                       {dg:.7f}                          {phi + lam * phi**3 / 6:.7f}")
    CHECK_CLOSE(dg, j, 2e-7, "Gamma' = J")

# ---------------------------------------------------------------------------

example("8.4", "Tr ln on a lattice is a volume times a momentum sum")
L = 6
print(f"periodic {L}^4 lattice, A = -Lattice Laplacian + m^2 (lattice units)")
print("  m^2    (1/2V) ln det A     (1/2V) sum_p ln(m^2 + p_hat^2)")
vals = {}
for m in (1.0, math.sqrt(0.5)):
    A = qfd.free_field_kernel((L,) * 4, m)
    _, logdet = np.linalg.slogdet(A)
    ps = np.meshgrid(*[2 * np.pi * np.fft.fftfreq(L)] * 4, indexing="ij")
    phat2 = sum(4 * np.sin(p / 2) ** 2 for p in ps)
    msum = 0.5 * float(np.mean(np.log(m * m + phat2)))
    vals[m] = (0.5 * logdet / L**4, msum)
    print(f"  {m * m:4.2f}   {0.5 * logdet / L**4:.8f}          {msum:.8f}")
    CHECK_CLOSE(0.5 * logdet / L**4, msum, 1e-12, "ln det = sum over momenta")
dv = vals[1.0][1] - vals[math.sqrt(0.5)][1]
print(f"  V1(m^2 = 1) - V1(m^2 = 0.5) per site: {dv:.7f}")
CHECK(dv > 0, "heavier field, larger V1")

example("8.5", "The six-point vertex from the ring diagram")
lam, m0 = 1.0, 1.0
i3 = qfd.loop_integral_radial(4, 3, m0**2)
ring = 720 * (1 / 6) * (lam / 2) ** 3 * i3
f = lambda x: float(np.real(qfd.cw_one_loop(x)))
third = d3_rich(f, m0**2, 1e-2)
from_v1 = 720 * (lam / 2) ** 3 * third / 6
print(f"lam = {lam:g}, m0 = {m0:g}: ring with three mass insertions, I3 = int d^4k/(2pi)^4 (k^2+m0^2)^-3 = {i3:.8f}")
print(f"  Gamma6(0) from the ring           = {ring:.8f}")
print(f"  Gamma6(0) from d^3 V1/d(m^2)^3    = {from_v1:.8f}")
print(f"  closed form 15 lam^3/(32 pi^2 m0^2) = {15 * lam**3 / (32 * PI2 * m0**2):.8f}")
CHECK_CLOSE(i3, 1 / (32 * PI2), 1e-11, "I3 = 1/(32 pi^2 m^2)")
CHECK_CLOSE(ring, 15 / (32 * PI2), 1e-10, "ring = closed form")
CHECK_CLOSE(from_v1, 15 / (32 * PI2), 1e-8, "V1 third derivative = closed form")

example("8.6", "c = 3/2 from the d-dimensional integral")
m2 = 2.0
pole = lambda eps: -(m2 / (16 * PI2)) * (1 / eps - np.euler_gamma + math.log(4 * math.pi))
target = m2 / (32 * PI2) * (math.log(m2) - 1)
print(f"dV1/dm^2 = (1/2) int d^dk/(2pi)^d 1/(k^2 + m^2), d = 4 - 2 eps, m^2 = {m2:g}, mu = 1")
print("    eps      (1/2) I1 minus its MS-bar pole")
prev = None
fins = {}
for eps in (1e-2, 1e-3, 1e-4):
    i1 = float(qfd.loop_integral_dimreg(4 - 2 * eps, 1, m2))
    fins[eps] = 0.5 * (i1 - pole(eps))
    print(f"  {eps:7.0e}    {fins[eps]:.8f}")
prev = (10 * fins[1e-4] - fins[1e-3]) / 9
print(f"  linear extrapolation to eps = 0: {prev:.8f}")
CHECK_CLOSE((fins[1e-3] - target) / (fins[1e-4] - target), 10.0, 0.05, "error linear in eps")
cw_slope = (float(np.real(qfd.cw_one_loop(m2 + 1e-5))) - float(np.real(qfd.cw_one_loop(m2 - 1e-5)))) / 2e-5
print(f"  limit (m^2/32 pi^2)(ln m^2 - 1) = {target:.8f};  slope of cw_one_loop = {cw_slope:.8f}")
CHECK_CLOSE(prev, target, 5e-9, "MS-bar finite part extrapolated")
CHECK_CLOSE(cw_slope, target, 1e-9, "dV1/dm^2 of the c = 3/2 formula")
# integrate the slope from 0 to m^2 by quadrature: recovers the c = 3/2 potential
integ = integrate.quad(lambda x: x / (32 * PI2) * (math.log(x) - 1), 0, m2)[0]
print(f"  integral of the slope from 0 to m^2: {integ:.8f} = m^4 (ln m^2 - 3/2)/(64 pi^2) = {m2**2 * (math.log(m2) - 1.5) / (64 * PI2):.8f}")
CHECK_CLOSE(integ, float(np.real(qfd.cw_one_loop(m2))), 1e-10, "integrated slope = cw_one_loop")

example("8.7", "c = 5/6 for a gauge boson")
print(f"(d - 1) polarizations: per polarization, (d-1)/3 x (1/2) I1 minus the pole, m^2 = {m2:g}")
fins = {}
for eps in (1e-3, 1e-4):
    i1 = float(qfd.loop_integral_dimreg(4 - 2 * eps, 1, m2))
    fins[eps] = ((3 - 2 * eps) * 0.5 * i1 - 3 * 0.5 * pole(eps)) / 3
    print(f"  eps = {eps:.0e}: {fins[eps]:.8f}")
fin = (10 * fins[1e-4] - fins[1e-3]) / 9
print(f"  linear extrapolation to eps = 0: {fin:.8f}")
want = m2 / (32 * PI2) * (math.log(m2) - 1 / 3)
slope56 = (float(np.real(qfd.cw_one_loop(m2 + 1e-5, c=5 / 6))) - float(np.real(qfd.cw_one_loop(m2 - 1e-5, c=5 / 6)))) / 2e-5
print(f"  limit (m^2/32 pi^2)(ln m^2 - 1/3) = {want:.8f};  slope of cw_one_loop(c = 5/6) = {slope56:.8f}")
CHECK_CLOSE(fin, want, 5e-9, "gauge boson finite part")
CHECK_CLOSE(slope56, want, 1e-9, "c = 5/6 formula has this slope")

# ---------------------------------------------------------------------------

example("8.8", "The cutoff potential in closed form")
print("V1 with |k| < Lambda: closed form against radial quadrature")
for cutoff, m2 in ((10.0, 1.0), (10.0, 4.0), (100.0, 1.0)):
    a, b = v1_cutoff_closed(m2, cutoff), v1_cutoff_quad(m2, cutoff)
    print(f"  Lambda = {cutoff:5.0f}, m^2 = {m2:g}:  closed {a:.9g}   quadrature {b:.9g}")
    CHECK_CLOSE(a, b, 1e-11, "cutoff closed form = quadrature")

example("8.9", "The third m^2-derivative does not know the regulator")
h = 2e-3
ms3 = d3_rich(lambda x: float(np.real(qfd.cw_one_loop(x))), 1.0, 1e-2)
q3 = integrate.quad(lambda k: 2 * k**3 / (k**2 + 1) ** 3, 0, np.inf, epsabs=1e-14)[0] / (16 * PI2)
print(f"at m^2 = 1: MS-bar formula {ms3:.8f}, cutoff integral (Lambda -> infinity) {q3:.8f}, 1/(32 pi^2) = {1 / (32 * PI2):.8f}")
print("  finite cutoff, (1/16 pi^2) int_0^Lambda 2k^3/(k^2 + 1)^3 dk against (1/32 pi^2) Lambda^4/(Lambda^2 + 1)^2:")
for cutoff in (3.0, 10.0, 100.0):
    c3 = integrate.quad(lambda k: 2 * k**3 / (k**2 + 1) ** 3, 0, cutoff, epsabs=1e-15)[0] / (16 * PI2)
    cl = (cutoff**4 / (cutoff**2 + 1) ** 2) / (32 * PI2)
    print(f"    Lambda = {cutoff:5.0f}: {c3:.8f}   {cl:.8f}")
    CHECK_CLOSE(c3, cl, 1e-13, "finite-cutoff third derivative")
CHECK_CLOSE(ms3, q3, 1e-8, "MS-bar vs cutoff third derivative")
CHECK_CLOSE(q3, 1 / (32 * PI2), 1e-12, "quadrature = 1/(32 pi^2)")

example("8.10", "Cutoff minus MS-bar is a quadratic polynomial in m^2")
print("R = [V1_cut - V1_MSbar - a - b m^2]/m^4 at mu = 1, against c = (ln(mu^2/Lambda^2) + 1)/(64 pi^2):")
print("  Lambda    m^2    64 pi^2 R - ln(mu^2/Lambda^2)")
for cutoff in (10.0, 100.0, 1000.0):
    for m2 in (0.5, 2.0):
        r = cutoff_minus_msbar_over_m4(m2, cutoff)
        val = 64 * PI2 * r - math.log(1 / cutoff**2)
        print(f"  {cutoff:6.0f}   {m2:4.1f}    {val:.8f}")
        CHECK_CLOSE(val, 1.0, 2 * m2 / cutoff**2, "c = (ln(mu^2/Lambda^2) + 1)/(64 pi^2) up to O(m^2/Lambda^2)")

example("8.11", "Counting species with (-1)^F")
M_W, M_Z, M_T = 80.37, qfd.M_Z_GEV, qfd.M_TOP_GEV
gauge = 6 * M_W**4 + 3 * M_Z**4
top = 12 * M_T**4
print(f"sum of (-1)^F n m^4 (GeV^4), with m_W = {M_W} GeV, m_Z = {M_Z} GeV, m_t = {M_T} GeV:")
print(f"  W+, W- (6 dof): {6 * M_W**4:.4e}   Z (3 dof): {3 * M_Z**4:.4e}   top (12 dof): -{top:.4e}")
print(f"  total {gauge - top:.4e}   top / gauge bosons = {top / gauge:.2f}")
CHECK_CLOSE(top / gauge, 12 * 172.5**4 / (6 * 80.37**4 + 3 * 91.1876**4), 1e-12, "ratio")
CHECK(gauge - top < 0, "the top quark makes the m^4 ln m^2 coefficient negative")

# ===========================================================================
#  8.2 Radiative symmetry breaking
# ===========================================================================

e = E_CODATA
lam = LAM0

example("8.12", "Weighing the loops of scalar QED")
B = 3 * e**4 / (64 * PI2)
scal = (lam**2 / 4 + lam**2 / 36) / (64 * PI2)
print(f"e = {e:.6f}, lam = 3e^4/(8 pi^2) = {lam:.4e}")
print(f"  coefficient of phi^4 ln phi^2: photon loop 3e^4/(64 pi^2) = {B:.4e}")
print(f"  scalar loops (radial lam/2, Goldstone lam/6): (lam^2/4 + lam^2/36)/(64 pi^2) = {scal:.4e}")
print(f"  ratio scalar/photon = {scal / B:.3e}")
CHECK_CLOSE(scal / B, (5 / 54) * lam**2 / e**4, 1e-12, "ratio = (5/54) lam^2/e^4")
CHECK_CLOSE(scal / B, 45 * e**4 / (3456 * math.pi**4), 1e-12, "= 45 e^4/(3456 pi^4) at this lam")

example("8.13", "The minimum of massless scalar QED")
v, ms2, mv2 = qfd.scalar_qed_masses(e, lam)
print(f"e = {e:.6f}, lam = {lam:.4e}, mu = 1")
print(f"  v = {v:.6f}, m_V^2 = e^2 v^2 = {mv2:.6f}, m_S^2 = V''(v) = {ms2:.6e}")
pred = (1 / e) * math.exp(1 / 6 - 4 * PI2 * lam / (9 * e**4))
print(f"  closed form (mu/e) exp(1/6 - 4 pi^2 lam/(9 e^4)) = {pred:.6f}")
CHECK_CLOSE(v, pred, 1e-9, "v closed form")
CHECK_CLOSE(v, 1 / e, 1e-9, "v = 1/e at this lam")
CHECK_CLOSE(mv2, 1.0, 1e-9, "m_V = mu")
V0 = float(qfd.scalar_qed_potential(v, e, lam))
CHECK(V0 < 0 and V0 < float(qfd.scalar_qed_potential(0.9 * v, e, lam)), "a minimum below V(0) = 0")

example("8.14", "One curve for every lambda")
print("V(phi)/v^4 at phi/v = 0.5, 1, 1.5, and B x^4 (ln x^2 - 1/2)")
for scale in (0.3, 1.0, 2.0):
    vv, _, _ = qfd.scalar_qed_masses(e, scale * lam)
    row = [float(qfd.scalar_qed_potential(x * vv, e, scale * lam)) / vv**4 for x in (0.5, 1.0, 1.5)]
    print(f"  lam = {scale:3.1f} x 3e^4/(8 pi^2): v = {vv:8.4f}   " + "  ".join(f"{r:+.6e}" for r in row))
    for x, r in zip((0.5, 1.0, 1.5), row):
        CHECK_CLOSE(r, B * x**4 * (math.log(x * x) - 0.5), 1e-9, "universal curve")
print("  B x^4 (ln x^2 - 1/2):                  " + "  ".join(f"{B * x**4 * (math.log(x * x) - 0.5):+.6e}" for x in (0.5, 1.0, 1.5)))

# ---------------------------------------------------------------------------

example("8.15", "The light scalar")
print(f"  m_S^2/m_V^2 = {ms2 / mv2:.6e}, 3 alpha/(2 pi) = {3 * qfd.ALPHA / (2 * math.pi):.6e}, m_S/m_V = {math.sqrt(ms2 / mv2):.5f}")
CHECK_CLOSE(ms2 / mv2 / (3 * qfd.ALPHA / (2 * math.pi)), 1.0, 1e-5, "ratio = 3 alpha/(2 pi)")
CHECK_CLOSE(math.sqrt(ms2 / mv2), 0.05903, 6e-6, "m_S/m_V = 0.05903")
print("   e        lam/(3e^4/8pi^2)    v           m_S^2/m_V^2     3e^2/(8 pi^2)")
for ee in (0.1, e, 0.6):
    for scale in (0.3, 1.0):
        lm = scale * 3 * ee**4 / (8 * PI2)
        vv, a2, b2 = qfd.scalar_qed_masses(ee, lm)
        print(f"  {ee:.4f}    {scale:3.1f}                 {vv:10.4f}   {a2 / b2:.6e}    {3 * ee**2 / (8 * PI2):.6e}")
        CHECK_CLOSE(a2 / b2 / (3 * ee**2 / (8 * PI2)), 1.0, 1e-5, "ratio independent of lam")

example("8.16", "Tree term against loop term at the minimum")
tree = lam * v**4 / 24
loop = 3 * float(np.real(qfd.cw_one_loop(e**2 * v**2, 1.0, 5 / 6)))
print(f"  tree lam v^4/24 = {tree:.6e}, loop = {loop:.6e}, ratio tree/loop = {tree / loop:.6f}")
print(f"  V(v) = {tree + loop:.6e} = -B v^4/2 = {-B * v**4 / 2:.6e}")
CHECK_CLOSE(tree / loop, -0.4, 1e-9, "tree/loop = -2/5")
CHECK_CLOSE((tree + loop) / (-B * v**4 / 2), 1.0, 1e-9, "V(v) = -B v^4/2")
for scale in (0.3, 2.0):
    lm = scale * lam
    vv, _, _ = qfd.scalar_qed_masses(e, lm)
    t = lm * vv**4 / 24
    lp = 3 * float(np.real(qfd.cw_one_loop(e**2 * vv**2, 1.0, 5 / 6)))
    print(f"  lam = {scale} x 3e^4/(8 pi^2): tree/loop = {t / lp:.6f}, -(lam/24)/(B/2 + lam/24) = {-(lm / 24) / (B / 2 + lm / 24):.6f}")
    CHECK_CLOSE(t / lp, -(lm / 24) / (B / 2 + lm / 24), 1e-8, "tree/loop formula")

# ---------------------------------------------------------------------------

example("8.17", "The effective potential knows the beta function")
print("massless O(N) phi^4, V = lam (phi^2)^2/24 + one loop; beta from mu dV/dmu = 0 at phi = 1")
lam_t = 0.5
for n_c in (1, 2, 4):
    def v1(mu, n_c=n_c):
        return float(np.real(qfd.cw_one_loop(lam_t / 2, mu) + (n_c - 1) * qfd.cw_one_loop(lam_t / 6, mu)))
    hm = 1e-4
    mu_dv1 = (v1(1 + hm) - v1(1 - hm)) / (2 * hm)
    beta = -24 * mu_dv1
    print(f"  N = {n_c}: beta from V1 = {beta:.8f}   phi4_beta_one_loop = {float(qfd.phi4_beta_one_loop(lam_t, n_c)):.8f}   (N+8) lam^2/(48 pi^2) = {(n_c + 8) * lam_t**2 / (48 * PI2):.8f}")
    CHECK_CLOSE(beta, (n_c + 8) * lam_t**2 / (48 * PI2), 1e-9, "beta from mu-independence")
    CHECK_CLOSE(float(qfd.phi4_beta_one_loop(lam_t, n_c)), (n_c + 8) * lam_t**2 / (48 * PI2), 1e-14, "module beta")

example("8.18", "Changing mu moves lambda, not the vacuum")
beta_e4 = 9 * e**4 / (4 * PI2)
print(f"scalar QED: mu dlam/dmu = 9 e^4/(4 pi^2) = {beta_e4:.4e} (e^4 term)")
vs = []
for mu in (0.5, 1.0, 2.0):
    lm = lam + beta_e4 * math.log(mu)
    vv, a2, b2 = qfd.scalar_qed_masses(e, lm, mu)
    vs.append((vv, a2))
    print(f"  mu = {mu:3.1f}: lam(mu) = {lm:.6e}   v = {vv:.6f}   m_S^2 = {a2:.6e}")
    CHECK_CLOSE(vv, 1 / e, 1e-8, "v independent of mu")
    CHECK_CLOSE(a2 / ms2, 1.0, 1e-5, "m_S independent of mu")

example("8.19", "The minimum sits where the running quartic has turned negative")
lam_eff = lambda p: 24 * float(qfd.scalar_qed_potential(p, e, lam)) / p**4
phi0 = optimize.brentq(lambda p: float(qfd.scalar_qed_potential(p, e, lam)), 1.05 * v, 3 * v, xtol=1e-14)
print(f"  lam_eff(phi) = 24 V/phi^4: at phi = v: {lam_eff(v):.6e} = -12 B = {-12 * B:.6e}")
print(f"  V(phi0) = 0 at phi0 = {phi0:.6f};  v/phi0 = {v / phi0:.6f},  exp(-1/4) = {math.exp(-0.25):.6f}")
CHECK_CLOSE(lam_eff(v), -12 * B, 1e-9, "lam_eff(v) = -12B")
CHECK_CLOSE(v / phi0, math.exp(-0.25), 1e-9, "v/phi0 = e^(-1/4)")
CHECK_CLOSE(lam_eff(phi0), 0.0, 1e-12, "lam_eff(phi0) = 0")

example("8.20", "Pure phi^4: a minimum outside perturbation theory")
print("massless phi^4 at one loop: ln(lam v^2/(2 mu^2)) = 1 - 32 pi^2/(3 lam) at the would-be minimum")
print("   lam    log at minimum     (3 lam/16 pi^2) x log   ln(v/mu)       lam(mu = v), one-loop running")
for lm in (0.1, 0.5, 1.0):
    Bp = lm**2 / (256 * PI2)
    A = lm / 24 + Bp * (math.log(lm / 2) - 1.5)          # V = phi^4 (A + Bp ln phi^2)
    t_min = -A / Bp - 0.5                                 # ln v^2 from A + Bp ln v^2 = -Bp/2
    # numerical check in log variables: d/dt [exp(2t)(A + Bp t)] = 0
    t_num = optimize.brentq(lambda t: 2 * (A + Bp * t) + Bp, t_min - 5, t_min + 5, xtol=1e-12)
    log_at = math.log(lm / 2) + t_min
    lam_run = float(qfd.phi4_running_coupling(t_min / 2, lm))
    print(f"  {lm:4.1f}   {log_at:12.4f}        {3 * lm / (16 * PI2) * log_at:+.6f}         {t_min / 2:10.4f}     {lam_run:.6f}")
    CHECK_CLOSE(log_at, 1 - 32 * PI2 / (3 * lm), 1e-9, "log at minimum")
    CHECK_CLOSE(t_num, t_min, 1e-9, "numerical minimum")
    CHECK_CLOSE(3 * lm / (16 * PI2) * log_at, 3 * lm / (16 * PI2) - 2, 1e-12, "expansion parameter = -2 + O(lam)")
    CHECK(lam_run > 0, "running coupling stays positive: no minimum after RG improvement")
    CHECK_CLOSE(lam_run, lm / (1 - 3 * lm / (16 * PI2) * t_min / 2), 1e-12, "one-loop running closed form")

# ===========================================================================
#  8.3 Convexity
# ===========================================================================

example("8.21", "Variances make W convex and Gamma convex")
n = 10
phi_c = 0.3
J = dw_source(phi_c, n)
hj = 1e-3
w_m, w_0, w_p = (dw_moments(J + k * hj, n)[0] for k in (-1, 0, 1))
w2_fd = (w_p - 2 * w_0 + w_m) / hj**2
var = dw_moments(J, n)[2]
g_mod, gpp_mod = qfd.double_well_effective_action_0d(phi_c, n)
hh = 1e-3
gm, g0_, gp = (qfd.double_well_effective_action_0d(phi_c + k * hh, n)[0] for k in (-1, 0, 1))
print(f"N = {n}, phi_c = {phi_c}: J = {J:.6f}")
print(f"  W''(J): second difference {w2_fd:.7f}   variance <phi^2> - <phi>^2 {var:.7f}")
print(f"  Gamma''/N: second difference of Gamma/N {(gp - 2 * g0_ + gm) / hh**2:.7f}   1/(N W'') {1 / (n * var):.7f}   module {gpp_mod:.7f}")
CHECK_CLOSE(w2_fd, var, 1e-6, "W'' = variance")
CHECK_CLOSE((gp - 2 * g0_ + gm) / hh**2, 1 / (n * var), 1e-4, "Gamma'' = 1/W''")
CHECK_CLOSE(gpp_mod, 1 / (n * var), 1e-7, "module curvature = 1/(N var)")
CHECK_CLOSE(gpp_mod, 0.1259017, 1e-7, "quoted 0.1259017")

example("8.22", "The exact Gamma of a double well")
print("s(phi) = -phi^2/2 + phi^4/4 (classical s: 0 at phi = 0, -0.109375 at 0.5; s''(0) = -1)")
table = {}
for nn in (1, 10, 100):
    g0, c0 = qfd.double_well_effective_action_0d(0.0, nn)
    g5, _ = qfd.double_well_effective_action_0d(0.5, nn)
    table[nn] = (g0, g5, c0)
    print(f"  N = {nn:3d}: Gamma(0)/N = {g0:.6f}, Gamma(0.5)/N = {g5:.6f}, Gamma''(0)/N = {c0:.6f}")
    # independent: Gamma(0)/N = -W(0)/N and Gamma''(0)/N = 1/(N <phi^2>) at J = 0 from my quadrature
    w0, _, v0, _ = dw_moments(0.0, nn)
    CHECK_CLOSE(g0, -w0 / nn, 1e-9, "Gamma(0) = -W(0)")
    CHECK_CLOSE(c0, 1 / (nn * v0), 1e-8, "Gamma''(0) = 1/(N <phi^2>)")
CHECK_CLOSE(dw_action(0.5), -0.109375, 1e-15, "s(0.5)")
grid = np.linspace(-0.9, 0.9, 19)
curv = np.array([qfd.double_well_effective_action_0d(p, 10)[1] for p in grid])
print(f"  N = 10: min Gamma''/N over phi_c in [-0.9, 0.9] = {curv.min():.6f}")
CHECK(bool(np.all(curv > 0)), "exact Gamma is convex on the grid")
print(f"  N x Gamma''(0)/N = {1 * table[1][2]:.4f}, {10 * table[10][2]:.4f}, {100 * table[100][2]:.4f}  (-> 1)")
CHECK_CLOSE(100 * table[100][2], 1.0, 0.02, "Gamma''(0) -> 1/N")
print(f"  gap Gamma(0.5) - Gamma(0): {1 * (table[1][1] - table[1][0]):.4f}, {10 * (table[10][1] - table[10][0]):.4f}, {100 * (table[100][1] - table[100][0]):.4f}")

# ---------------------------------------------------------------------------

example("8.23", "Two saddles and the Laplace estimate")
print("   N      exact Gamma(0)/N    Laplace -1/4 - (ln 2 + ln(pi/N)/2)/N    difference     -3/(4 N^2)")
for nn in (100, 1000):
    g = qfd.double_well_effective_action_0d(0.0, nn)[0]
    lp = laplace_gamma0(nn)
    print(f"  {nn:5d}   {g:.7f}           {lp:.7f}                         {g - lp:+.3e}     {-0.75 / nn**2:+.3e}")
    CHECK_CLOSE(g - lp, -0.75 / nn**2, 0.1 * 0.75 / nn**2, "next Laplace term -3/(4N^2)")
CHECK_CLOSE(qfd.double_well_effective_action_0d(0.0, 100)[0], laplace_gamma0(100), 3e-4, "N = 100")

example("8.24", "A mixture of two vacua")
pc = 0.5
mix = 0.5 * (1 + pc) * math.log(1 + pc) + 0.5 * (1 - pc) * math.log(1 - pc)
print(f"phi_c = {pc}: J -> artanh(phi_c) = {math.atanh(pc):.6f}, weight in the right well -> (1 + phi_c)/2 = {(1 + pc) / 2}")
print(f"N Gamma gap -> lost mixing entropy (1+p)/2 ln(1+p) + (1-p)/2 ln(1-p) = {mix:.6f}")
print("     N        J          weight phi > 0    Gamma(0.5) - Gamma(0)")
for nn in (10, 100, 1000):
    J = dw_source(pc, nn)
    right = dw_moments(J, nn)[3]
    gap = nn * (qfd.double_well_effective_action_0d(pc, nn)[0] - qfd.double_well_effective_action_0d(0.0, nn)[0])
    print(f"  {nn:5d}    {J:.6f}    {right:.6f}          {gap:.6f}")
    if nn == 1000:
        CHECK_CLOSE(J, math.atanh(pc), 2e-3, "J -> artanh")
        CHECK_CLOSE(right, 0.75, 1e-3, "weight -> 3/4")
        CHECK_CLOSE(gap, mix, 2e-3, "gap -> mixing entropy")

# ---------------------------------------------------------------------------

example("8.25", "The one-loop Gamma is complex where s'' < 0")
one = complex(qfd.double_well_one_loop_action_0d(0.0, 10))
print(f"phi = 0, N = 10: one-loop Gamma/N = {one.real:.6f} + {one.imag:.6f}i   exact {qfd.double_well_effective_action_0d(0.0, 10)[0]:.6f}")
CHECK_CLOSE(one.imag, math.pi / 20, 1e-15, "Im = pi/(2N)")
CHECK_CLOSE(one.real, 0.5 * math.log(10 / (2 * math.pi)) / 10, 1e-15, "Re = ln(N/2pi)/(2N)")
for nn in (10, 100):
    o = complex(qfd.double_well_one_loop_action_0d(1.2, nn))
    ex = qfd.double_well_effective_action_0d(1.2, nn)[0]
    print(f"phi = 1.2, N = {nn:3d}: one-loop {o.real:.6f} (imaginary part {o.imag:.0f})   exact {ex:.6f}   difference {ex - o.real:+.2e}")
    CHECK(o.imag == 0, "real outside the spinodal")
    CHECK(abs(ex - o.real) < 3.0 / nn**2, "one loop good to O(1/N^2) outside the spinodal")

example("8.26", "Im V1 counts the unstable modes")
m2 = -1.0
ball = integrate.quad(lambda k: k**3, 0, math.sqrt(-m2))[0] / (8 * PI2)  # int d^4k/(2pi)^4 over k^2 < |m^2|
im_count = 0.5 * math.pi * ball
print(f"m^2(phi) = {m2:g}: Im V1 = {float(np.imag(qfd.cw_one_loop(m2))):.8f}   (pi/2) x (modes with k^2 < |m^2|) = {im_count:.8f}   m^4/(64 pi) = {1 / (64 * math.pi):.8f}")
print(f"  gauge-boson c = 5/6: Im V1 = {float(np.imag(qfd.cw_one_loop(m2, c=5 / 6))):.8f};  decay rate per volume 2|Im V1| = {2 / (64 * math.pi):.8f}")
CHECK_CLOSE(float(np.imag(qfd.cw_one_loop(m2))), 1 / (64 * math.pi), 1e-15, "Im V1 = m^4/(64 pi)")
CHECK_CLOSE(im_count, 1 / (64 * math.pi), 1e-14, "mode count")
CHECK_CLOSE(float(np.imag(qfd.cw_one_loop(m2, c=5 / 6))), 1 / (64 * math.pi), 1e-15, "c-independent")

# ===========================================================================
#  8.4 Goldstone's theorem
# ===========================================================================

example("8.27", "The Hessian of V_eff at the scalar-QED minimum")
hess, ev = qfd.potential_hessian(sqed, [v, 0.0])
print(f"Hessian at (v, 0), in units of m_S^2:")
print(f"  [[{hess[0, 0] / ms2:+.6f}, {hess[0, 1] / ms2:+.6f}], [{hess[1, 0] / ms2:+.6f}, {hess[1, 1] / ms2:+.6f}]]")
print(f"  eigenvalues {abs(ev[0]) / ms2:.0f} m_S^2 (to 1e-5) and {ev[1] / ms2:.5f} m_S^2")
CHECK(abs(ev[0]) < 1e-5 * ms2, "one flat direction")
CHECK_CLOSE(ev[1] / ms2, 1.0, 1e-5, "radial eigenvalue = m_S^2")
CHECK_CLOSE(hess[1, 1], (1 / v) * (qfd.scalar_qed_potential(v * 1.000001, e, lam) - qfd.scalar_qed_potential(v * 0.999999, e, lam)) / (2e-6 * v), 1e-5 * ms2, "angular curvature = V'(v)/v = 0")

example("8.28", "The zero mode points along T v")
theta = 0.7
x = v * np.array([math.cos(theta), math.sin(theta)])
hess, _ = qfd.potential_hessian(sqed, x)
w, vecs = np.linalg.eigh(hess)
zero_vec = vecs[:, 0]
Tv = np.array([[0.0, -1.0], [1.0, 0.0]]) @ x
overlap = abs(zero_vec @ Tv) / np.linalg.norm(Tv)
print(f"vacuum at angle theta = {theta}: (phi1, phi2) = ({x[0]:.6f}, {x[1]:.6f})")
print(f"  eigenvalues/m_S^2: {w[0] / ms2:+.1e}, {w[1] / ms2:.5f};  |<zero mode, T v/|T v|>| = {overlap:.8f}")
CHECK(abs(w[0]) < 1e-5 * ms2, "zero eigenvalue")
CHECK_CLOSE(overlap, 1.0, 1e-8, "zero mode along T v")
CHECK_CLOSE(np.linalg.norm(hess @ Tv) / (ms2 * np.linalg.norm(Tv)), 0.0, 1e-5, "Hessian annihilates T v")

example("8.29", "Counting broken generators of O(N)")
print("   N   generators   rank of {T v}   zero eigenvalues of the Hessian at (v, 0, ..., 0)")
for nn in (2, 3, 4, 5):
    gens = so_generators(nn)
    vec = np.zeros(nn)
    vec[0] = v
    rank = np.linalg.matrix_rank(np.array([t @ vec for t in gens]), tol=1e-9)
    _, evn = qfd.potential_hessian(sqed, vec)
    zeros = int(np.sum(np.abs(evn) < 1e-5 * ms2))
    print(f"  {nn:2d}   {len(gens):5d}        {rank:5d}            {zeros}")
    CHECK(len(gens) == nn * (nn - 1) // 2, "dim O(N)")
    CHECK(rank == nn - 1, "N - 1 broken generators")
    CHECK(zeros == nn - 1 if nn != 4 else zeros == 3, "Goldstone count")

example("8.30", "Degrees of freedom and the depth of the vacuum")
before = 2 + 2
after = 1 + 3
depth = float(qfd.scalar_qed_potential(v, e, lam))
print(f"  symmetric phase: complex scalar (2) + massless photon (2) = {before}")
print(f"  broken phase:    real scalar (1) + massive vector (3)     = {after}")
print(f"  m_V = e v = {e * v:.6f} mu;  V(v) = {depth:.6e} = -3/(128 pi^2) mu^4 = {-3 / (128 * PI2):.6e}")
CHECK(before == after, "degrees of freedom conserved")
CHECK_CLOSE(depth, -3 / (128 * PI2), 1e-11, "V(v) = -3 mu^4/(128 pi^2) when e v = mu")
for scale in (0.3, 2.0):
    vv, a2, b2 = qfd.scalar_qed_masses(e, scale * lam)
    dd = float(qfd.scalar_qed_potential(vv, e, scale * lam))
    CHECK_CLOSE(dd / (-3 * b2**2 / (128 * PI2)), 1.0, 1e-9, "V(v) = -3 m_V^4/(128 pi^2) for every lam")
    CHECK_CLOSE(dd / (-a2 * vv**2 / 16), 1.0, 1e-5, "Exercise 8.11: V(v) = -m_S^2 v^2/16")

# ===========================================================================
#  Exercise answers (checked, not quoted)
# ===========================================================================

print("\n--- Exercise answers")
# Exercise 8.9: m_S^2/m_V^2 at e = 1
_, a2, b2 = qfd.scalar_qed_masses(1.0, 3 / (8 * PI2))
print(f"e = 1: m_S^2/m_V^2 = {a2 / b2:.6f}")
CHECK_CLOSE(a2 / b2, 3 / (8 * PI2), 1e-6, "e = 1 ratio")
CHECK_CLOSE(3 / (8 * PI2), 0.037995, 5e-7, "0.037995")
# Exercise 8.15: Laplace at N = 1000
g1000 = qfd.double_well_effective_action_0d(0.0, 1000)[0]
print(f"N = 1000: exact {g1000:.6f}, Laplace {laplace_gamma0(1000):.6f}, difference {g1000 - laplace_gamma0(1000):.2e}")
CHECK_CLOSE(g1000, -0.247812, 5e-7, "exact -0.247812")
CHECK_CLOSE(laplace_gamma0(1000), -0.247812, 5e-7, "Laplace -0.247812")
# Exercise 8.22: O(4) three zeros
_, ev4 = qfd.potential_hessian(sqed, [v, 0, 0, 0])
print(f"O(4): {int(np.sum(np.abs(ev4) < 1e-5 * ms2))} zero eigenvalues")
CHECK(int(np.sum(np.abs(ev4) < 1e-5 * ms2)) == 3, "three Goldstones")

# Exercise 8.3: Gamma8 from the n = 4 ring and from the fourth m^2-derivative
i4 = qfd.loop_integral_radial(4, 4, 1.0)
g8_ring = 40320 * (-1 / 8) * (1 / 2) ** 4 * i4
f4 = lambda x: float(np.real(qfd.cw_one_loop(x)))
d4h = lambda h: (f4(1 + 2 * h) - 4 * f4(1 + h) + 6 * f4(1.0) - 4 * f4(1 - h) + f4(1 - 2 * h)) / h**4
d4 = (4 * d4h(1e-2) - d4h(2e-2)) / 3
g8_v1 = 40320 * (1 / 16) * d4 / 24
print(f"Gamma8(0): ring {g8_ring:.6f}, V1 {g8_v1:.6f}, -105/(32 pi^2) = {-105 / (32 * PI2):.6f}")
CHECK_CLOSE(i4, 1 / (96 * PI2), 1e-12, "I4")
CHECK_CLOSE(g8_ring, -0.332460, 5e-7, "Gamma8 ring")
CHECK_CLOSE(g8_v1, -105 / (32 * PI2), 1e-5, "Gamma8 from V1")
# Exercise 8.6: cutoff for 1% accuracy
lam_c = math.sqrt(optimize.brentq(lambda L2: (L2 / (L2 + 1)) ** 2 - 0.99, 1.0, 1e4))
print(f"1% cutoff: Lambda/m = {lam_c:.2f}, Lambda^2/m^2 = {lam_c**2:.1f}")
CHECK_CLOSE(lam_c, 14.09, 0.005, "Lambda = 14.09 m")
# Exercise 8.8: lambda = 0 at mu = 1
v0, _, _ = qfd.scalar_qed_masses(e, 0.0)
print(f"lam = 0: v = {v0:.6f}")
CHECK_CLOSE(v0, math.exp(1 / 6) / e, 1e-8, "v = e^(1/6)/e")
CHECK_CLOSE(v0, 3.901169, 5e-7, "3.901169")
# Example 8.10 deviation 2 m^2/(3 Lambda^2)
CHECK_CLOSE(1 - (64 * PI2 * cutoff_minus_msbar_over_m4(0.5, 10.0) - math.log(1e-2)), 2 * 0.5 / 300, 5e-5, "deviation 2m^2/(3 Lambda^2)")
# Exercise 8.11: N = 4 beta coefficient
print(f"(N+8)/(48 pi^2) at N = 4: {12 / (48 * PI2):.6f}")
CHECK_CLOSE(float(qfd.phi4_beta_one_loop(1.0, 4)), 0.025330, 5e-7, "N = 4 coefficient")
# Exercise 8.14: N Gamma''(0) ~ 1 + 1/N
c100 = 100 * qfd.double_well_effective_action_0d(0.0, 100)[1]
print(f"N = 100: N Gamma''(0)/N = {c100:.4f}, 1 + 1/N = 1.0100")
CHECK_CLOSE(c100, 1.0104, 5e-5, "1.0104")
CHECK(abs(c100 - 1.01) < 5 / 100**2, "difference O(1/N^2)")
# Exercise 8.16: mixing entropy at 0.9 and the limit ln 2
mix9 = 0.5 * (1.9 * math.log(1.9) + 0.1 * math.log(0.1))
print(f"lost mixing entropy at 0.9: {mix9:.6f}; at 1: ln 2 = {math.log(2):.3f}")
CHECK_CLOSE(mix9, 0.494632, 5e-7, "0.494632")
_p = 0.75  # ln 2 - S_mix(p) is the gap of Example 8.24 at phi_c = 0.5
CHECK_CLOSE(math.log(2) + _p * math.log(_p) + (1 - _p) * math.log(1 - _p), mix, 1e-12, "gap = ln 2 - S_mix")
# Exercise 8.17: decay rate at m^2 = -4
rate = 2 * float(np.imag(qfd.cw_one_loop(-4.0)))
print(f"decay rate at m^2 = -4: {rate:.6f}")
CHECK_CLOSE(rate, 1 / (2 * math.pi), 1e-12, "1/(2 pi)")
CHECK_CLOSE(rate, 0.159155, 5e-7, "0.159155")
# Exercise 8.20: angular eigenvalue at 0.9 v
hx, evx = qfd.potential_hessian(sqed, [0.9 * v, 0.0])
ang = hx[1, 1] / ms2
print(f"angular eigenvalue at 0.9 v: {ang:.6f} m_S^2, closed form {0.81 * 0.5 * math.log(0.81):.6f}")
CHECK_CLOSE(ang, 0.81 * 0.5 * math.log(0.81), 2e-5, "angular curvature")
CHECK_CLOSE(0.81 * 0.5 * math.log(0.81), -0.085342, 5e-7, "-0.085342")
# Exercise 8.9: m_S/m_V at e = 1
print(f"e = 1: m_S/m_V = {math.sqrt(3 / (8 * PI2)):.3f}")
CHECK_CLOSE(math.sqrt(3 / (8 * PI2)), 0.195, 5e-4, "0.195")

sys.exit(book_finish(8))
