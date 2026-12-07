"""ch11.py - the worked examples of Chapter 11, Radiative Corrections: Loops,
Regularization and Running alpha.

Natural units hbar = c = 1, masses and momenta in GeV, metric (+, -, -, -),
Dirac representation of the gamma matrices, spinors normalized to u-bar u = 2m.
Every number the chapter quotes is printed here and checked against an
independent value: a closed form, a second method or a literature constant.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qft

import warnings
from itertools import product
from scipy import integrate, special, optimize
from scipy import constants as sc

warnings.filterwarnings("ignore", category=integrate.IntegrationWarning)

ALPHA = qft.ALPHA
ME = qft.LEPTON_MASSES_GEV["e"]
MMU = qft.LEPTON_MASSES_GEV["mu"]
MTAU = qft.LEPTON_MASSES_GEV["tau"]
MZ = qft.M_Z_GEV
G = qft.dirac_gamma_matrices()
METRIC = qft.METRIC
INV16PI2 = 1 / (16 * np.pi**2)


def r8(x):
    """Round to 8 significant digits, the precision the chapter prints."""
    return float(f"{x:.8g}")


def quad(f, a, b, **kw):
    kw.setdefault("epsabs", 0)
    kw.setdefault("epsrel", 1e-12)
    kw.setdefault("limit", 400)
    return integrate.quad(f, a, b, **kw)[0]


def tiny(x, bound=1e-13):
    """Print a round-off-sized number as a bound, so the output is platform independent."""
    return f"< {bound:.0e}" if abs(x) < bound else f"{x:.1e}"


def lower(v):
    """Lower the index of a four-vector with the metric (+, -, -, -)."""
    return METRIC @ np.asarray(v, dtype=float)


def pi_quadrature(q, m, charge=1.0, colours=1):
    """Pi-hat(-Q^2) = (2 alpha/pi) N_c Q_f^2 int x(1-x) ln(1 + x(1-x)Q^2/m^2) dx by quadrature."""
    z = (q / m) ** 2
    return 2 * ALPHA / np.pi * colours * charge**2 * quad(lambda x: x * (1 - x) * np.log1p(x * (1 - x) * z), 0, 1)


# ---------------------------------------------------------------- 11.1.1
example("11.1", "Counting loops")
# (name, N_e, N_gamma, V, I_e, I_gamma)
DIAGRAMS = [
    ("electron self-energy", 2, 0, 2, 1, 1),
    ("vacuum polarization", 0, 2, 2, 2, 0),
    ("vertex correction", 2, 1, 3, 2, 1),
    ("three-photon triangle", 0, 3, 3, 3, 0),
    ("light-by-light box", 0, 4, 4, 4, 0),
    ("two-photon exchange box", 4, 0, 4, 2, 2),
    ("two-loop vacuum polarization", 0, 2, 4, 4, 1),
    ("two-loop rainbow self-energy", 2, 0, 4, 3, 2),
]
print("diagram                         N_e N_g   V  I_e I_g   L")
for name, ne, ng, v, ie, ig in DIAGRAMS:
    loops = ie + ig - v + 1
    print(f"{name:30s} {ne:3d} {ng:3d} {v:3d} {ie:4d} {ig:3d} {loops:3d}")
    CHECK(2 * v == 2 * ie + ne, "%s: two fermion ends per vertex", name)
    CHECK(v == 2 * ig + ng, "%s: one photon end per vertex", name)
    want_loops = 2 if name.startswith("two-loop") else 1
    CHECK(loops == want_loops, "%s: L = %d", name, loops)

example("11.2", "The superficial degree of divergence")
print("diagram                        D = 4L - I_e - 2I_g   4 - 3N_e/2 - N_g")
for name, ne, ng, v, ie, ig in DIAGRAMS:
    loops = ie + ig - v + 1
    d_direct = 4 * loops - ie - 2 * ig
    d_formula = 4 - 1.5 * ne - ng
    print(f"{name:30s} {d_direct:12d} {d_formula:18.0f}")
    CHECK(d_direct == d_formula, "%s: D by counting = D by formula", name)
print("all (N_e, N_g) with D >= 0:")
table = [(ne, ng, int(4 - 1.5 * ne - ng)) for ne in (0, 2, 4) for ng in range(0, 5) if 4 - 1.5 * ne - ng >= 0]
for ne, ng, d in table:
    print(f"  N_e = {ne}, N_g = {ng}:  D = {d}")
CHECK([(ne, ng) for ne, ng, _ in table] == [(0, 0), (0, 1), (0, 2), (0, 3), (0, 4), (2, 0), (2, 1)],
      "only vacuum, 1-4 photon and the 2-electron functions have D >= 0")

# ---------------------------------------------------------------- 11.1.2
example("11.3", "The self-energy: linear becomes logarithmic")
rng = np.random.default_rng(11)
k = rng.normal(size=4)
kslash = qft.feynman_slash(k)
contr_k = sum(METRIC[mu, mu] * G[mu] @ kslash @ G[mu] for mu in range(4))
contr_1 = sum(METRIC[mu, mu] * G[mu] @ G[mu] for mu in range(4))
dev_k = np.max(np.abs(contr_k + 2 * kslash))
dev_1 = np.max(np.abs(contr_1 - 4 * np.eye(4)))
print(f"gamma^mu kslash gamma_mu + 2 kslash: max |entry| {tiny(dev_k)}")
print(f"gamma^mu gamma_mu - 4:               max |entry| {tiny(dev_1)}")
CHECK(dev_k < 1e-13, "gamma^mu kslash gamma_mu = -2 kslash")
CHECK(dev_1 < 1e-13, "gamma^mu gamma_mu = 4")
# the k-odd part of the numerator -2kslash + 4m averages to zero over a 4-sphere
pts = rng.normal(size=(20000, 4))
pts /= np.linalg.norm(pts, axis=1)[:, None]
pts = np.concatenate([pts, -pts])            # antipodal pairs: exact symmetric integration
avg = np.abs(pts.mean(axis=0)).max()
print(f"average of k_E over 40000 antipodal points on the unit 3-sphere: {tiny(avg, 1e-15)}")
CHECK(avg < 1e-15, "symmetric integration kills the term odd in k")

example("11.4", "Furry's theorem")


def loop_numerator(indices, momenta, m, reverse=False):
    """Tr[g^mu1 (p1slash + m) g^mu2 (p2slash + m) ...] or the reversed-orientation loop
    Tr[g^mu1 (-pnslash + m) g^mun ... g^mu2 (-p1slash + m)]."""
    n = len(indices)
    one = np.eye(4)
    if not reverse:
        mat = one
        for mu, p in zip(indices, momenta):
            mat = mat @ G[mu] @ (qft.feynman_slash(p) + m * one)
        return np.trace(mat)
    order = [0] + list(range(n - 1, 0, -1))           # gamma^mu1, then mu_n, ..., mu_2
    props = list(range(n - 1, -1, -1))                # momenta p_n, ..., p_1, reversed
    mat = one
    for mu_pos, p_pos in zip(order, props):
        mat = mat @ G[indices[mu_pos]] @ (-qft.feynman_slash(momenta[p_pos]) + m * one)
    return np.trace(mat)


print(" photons   max |N_forward|   max |N_fwd + N_rev|/max|N_fwd|   max |N_fwd - N_rev|/max|N_fwd|")
for n in (2, 3, 4, 5):
    moms = rng.normal(size=(n, 4))
    big = plus = minus = 0.0
    for idx in product(range(4), repeat=n):
        f = loop_numerator(idx, moms, 0.7)
        r = loop_numerator(idx, moms, 0.7, reverse=True)
        big, plus, minus = max(big, abs(f)), max(plus, abs(f + r)), max(minus, abs(f - r))
    print(f"   {n}        {big:10.4f}        {tiny(plus / big, 1e-14):>14s}              {tiny(minus / big, 1e-14):>14s}")
    if n % 2:
        CHECK(plus < 1e-12 * big, "n = %d: the two orientations cancel", n)
        CHECK(minus > 0.1 * big, "n = %d: and they are not zero separately", n)
    else:
        CHECK(minus < 1e-12 * big, "n = %d: the two orientations are equal", n)

# ---------------------------------------------------------------- 11.2.1
example("11.5", "Rotating the contour")
E = 1.0
print("   eps     real-axis quadrature           closed form i pi/(2 a^3)")
euclid = 1j * np.pi / (2 * E**3)
prev = None
for eps in (0.1, 0.01, 0.001):
    f = lambda x: 1 / (x * x - E * E + 1j * eps) ** 2
    tot = 0j
    for a, b in ((-np.inf, -3.0), (3.0, np.inf)):
        tot += quad(lambda x: f(x).real, a, b) + 1j * quad(lambda x: f(x).imag, a, b)
    tot += (quad(lambda x: f(x).real, -3, 3, limit=2000, points=[-1, 1], epsrel=1e-10)
            + 1j * quad(lambda x: f(x).imag, -3, 3, limit=2000, points=[-1, 1], epsrel=1e-10))
    aa = np.sqrt(E * E - 1j * eps)
    cf = 1j * np.pi / (2 * aa**3)
    print(f"  {eps:5.3f}   {tot.real:+.8f} {tot.imag:+.8f}i   {cf.real:+.8f} {cf.imag:+.8f}i")
    CHECK(abs(tot - cf) < 1e-8, "eps = %g: quadrature on the real axis = closed form", eps)
    if prev is not None:
        CHECK(abs(abs(cf - euclid) / abs(prev - euclid) - 0.1) < 0.01, "error shrinks like eps")
    prev = cf
euc_num = 1j * quad(lambda x: 1 / (x * x + E * E) ** 2, -np.inf, np.inf)
print(f"  Wick-rotated: i int dk4 (k4^2 + E^2)^-2 = {euc_num.imag:.8f}i;  i pi/(2E^3) = {euclid.imag:.8f}i")
CHECK_CLOSE(euc_num.imag, np.pi / 2, 1e-12, "Euclidean integral = pi/(2E^3)")

example("11.6", "The bubble with a hard cutoff")
print("  Lambda/m    closed form    radial quadrature   [ln(L^2/m^2) - 1]/16pi^2")
for lam in (10.0, 1000.0):
    cf = qft.euclidean_bubble_cutoff(lam, 1.0)
    num = quad(lambda kk: kk**3 / (kk * kk + 1) ** 2, 0, lam) / (8 * np.pi**2)
    asym = (np.log(lam**2) - 1) * INV16PI2
    print(f"  {lam:7.0f}     {cf:.8f}     {num:.8f}         {asym:.8f}")
    CHECK(abs(cf - num) < 1e-11, "cutoff bubble at Lambda/m = %g: closed form = quadrature", lam)
    CHECK(abs(cf - asym) < 2.5 / lam**2 * INV16PI2, "difference from the asymptotic form is 2m^2/Lambda^2")
CHECK_CLOSE(qft.euclidean_bubble_cutoff(10.0, 1.0), 0.02295572, 5e-9, "0.02295572 at Lambda/m = 10")
CHECK_CLOSE(qft.euclidean_bubble_cutoff(1000.0, 1.0), 0.08115518, 5e-9, "0.08115518 at Lambda/m = 1000")

# ---------------------------------------------------------------- 11.2.2
example("11.7", "Integrals in d dimensions")
print("    d     radial quadrature   Gamma(2 - d/2)/(4 pi)^(d/2)")
for d in (3.0, 3.5):
    area = 2 * np.pi ** (d / 2) / special.gamma(d / 2)
    num = area / (2 * np.pi) ** d * quad(lambda kk: kk ** (d - 1) / (kk * kk + 1) ** 2, 0, np.inf)
    cf = special.gamma(2 - d / 2) / (4 * np.pi) ** (d / 2)
    print(f"  {d:4.1f}      {num:.8f}          {cf:.8f}")
    CHECK(abs(num - cf) < 1e-11, "d = %g: radial quadrature = Gamma-function formula", d)
CHECK_CLOSE(special.gamma(0.5) / (4 * np.pi) ** 1.5, 1 / (8 * np.pi), 1e-15, "d = 3 gives 1/(8 pi)")
print("  near d = 4 (m = mu = 1): exact vs [2/eps - gamma_E + ln 4 pi]/16pi^2")
errs = []
for eps in (0.1, 0.01, 0.001):
    exact = special.gamma(eps / 2) * (4 * np.pi) ** (eps / 2) * INV16PI2
    expan = (2 / eps - np.euler_gamma + np.log(4 * np.pi)) * INV16PI2
    errs.append(exact - expan)
    print(f"    eps = {eps:5.3f}:  {exact:.8f}   {expan:.8f}   difference {exact - expan:.3e}")
CHECK(abs(errs[1] / errs[0] - 0.1) < 0.02 and abs(errs[2] / errs[1] - 0.1) < 0.002,
      "the remainder is O(eps)")

example("11.8", "One logarithm, two constants")
h = 1e-3
slope_cut = (qft.euclidean_bubble_cutoff(1e3 * np.exp(h / 2), 1.0)
             - qft.euclidean_bubble_cutoff(1e3 * np.exp(-h / 2), 1.0)) / (2 * h)
eps = 1e-6
slope_dim = (eps / 2) * special.gamma(eps / 2) * INV16PI2
print(f"coefficient of ln Lambda^2 (cutoff, Lambda = 1000m): {slope_cut:.8f}")
print(f"coefficient of ln mu^2 (dim. reg., eps = 1e-6):     {slope_dim:.8f}")
print(f"1/16pi^2:                                           {INV16PI2:.8f}")
const_dim = -np.euler_gamma + np.log(4 * np.pi)
print(f"constants: cutoff -1;  dim. reg. 2/eps - gamma_E + ln 4pi = 2/eps + {const_dim:.7f}")
CHECK_CLOSE(r8(slope_cut), INV16PI2, 2e-8, "cutoff log coefficient = 1/16pi^2")
CHECK_CLOSE(r8(slope_dim), INV16PI2, 2e-9, "dim-reg log coefficient = 1/16pi^2")
CHECK_CLOSE(slope_cut, (1 - 2e-6) * INV16PI2, 1e-12, "cutoff slope = (1 - 2m^2/Lambda^2)/16pi^2")
CHECK_CLOSE(slope_dim, special.gamma(1 + eps / 2) * INV16PI2, 1e-15, "dim-reg slope = Gamma(1 + eps/2)/16pi^2")
CHECK_CLOSE(const_dim, 2.5310242469692907 - 0.5772156649015329, 1e-13, "ln 4pi - gamma_E")

example("11.9", "Gauge invariance chooses the regulator")
print("  g^{mu nu} part of Pi^{mu nu}(0):  J = int d^dk_E/(2pi)^d [(1 - 2/d)k^2 + m^2]/(k^2 + m^2)^2, m = 1")
for lam in (10.0, 100.0):
    num = quad(lambda kk: kk**3 * (0.5 * kk * kk + 1) / (kk * kk + 1) ** 2, 0, lam) / (8 * np.pi**2)
    cf = (lam**2 - lam**2 / (lam**2 + 1)) / (32 * np.pi**2)
    print(f"    cutoff, d = 4, Lambda/m = {lam:5.0f}:  J = {num:.6f}   closed form {cf:.6f}   J/Lambda^2 = {num / lam**2:.6f}")
    CHECK(abs(num - cf) < 1e-10 * cf, "cutoff J closed form at Lambda/m = %g", lam)
CHECK_CLOSE(1 / (32 * np.pi**2), 0.0031662869888, 1e-12, "J/Lambda^2 -> 1/32pi^2")
for d in (1.0, 1.5):
    # k = tan(theta): the integrand becomes sin^(d-1) cos^(1-d) [(1 - 2/d) sin^2 + cos^2] on [0, pi/2];
    # the end-point powers go into quad's algebraic weight
    area = 2 * np.pi ** (d / 2) / special.gamma(d / 2)
    smooth = lambda th: ((np.sinc(th / np.pi)) ** (d - 1) * np.sinc(0.5 - th / np.pi) ** (1 - d)
                         * ((1 - 2 / d) * np.sin(th) ** 2 + np.cos(th) ** 2))
    j_d = area / (2 * np.pi) ** d * integrate.quad(smooth, 0, np.pi / 2, weight="alg", wvar=(d - 1, 1 - d),
                                                   epsabs=1e-14, epsrel=1e-12, limit=200)[0]
    print(f"    dimensional, d = {d}:  J {tiny(j_d, 1e-14)}")
    CHECK(abs(j_d) < 1e-10, "dim reg: J = 0 at d = %g", d)

# ---------------------------------------------------------------- 11.3.1
example("11.10", "Transversality")
q = np.array([0.7, 0.2, -0.4, 1.1])
q2 = qft.minkowski_dot(q, q)
P = q2 * METRIC - np.outer(q, q)                # P^{mu nu} = q^2 g^{mu nu} - q^mu q^nu
qP = lower(q) @ P                               # q_mu P^{mu nu}
Pmixed = P @ METRIC                             # P^{mu}_{nu}
PP = Pmixed @ Pmixed
print(f"q = {q},  q^2 = {q2:+.4f}")
print(f"max |q_mu P^(mu nu)| {tiny(np.abs(qP).max())}")
print(f"max |P.P - q^2 P|    {tiny(np.abs(PP - q2 * Pmixed).max())}")
print(f"trace P^mu_mu = {np.trace(Pmixed):+.6f} = 3q^2 = {3 * q2:+.6f}")
CHECK(np.abs(qP).max() < 1e-14, "q_mu P^{mu nu} = 0")
CHECK(np.abs(PP - q2 * Pmixed).max() < 1e-14, "P/q^2 is a projector")
CHECK_CLOSE(np.trace(Pmixed), 3 * q2, 1e-13, "trace = 3q^2")

example("11.11", "Summing the bubbles")
Pi_val = 0.1
D0 = -1j * np.eye(4) / q2                       # -i g^mu_nu / q^2 (mixed indices)
X = 1j * Pi_val * Pmixed                        # i (q^2 g - q q) Pi (mixed)
total, term = np.zeros((4, 4), complex), D0.copy()
for n in range(60):
    total += term
    term = term @ X @ D0
proj = Pmixed / q2                              # g - qq/q^2, mixed
closed = -1j / (q2 * (1 - Pi_val)) * proj - 1j / q2 * (np.eye(4) - proj)
print(f"Pi = {Pi_val}: 60 terms of D0 + D0 X D0 + ... vs -i(g - qq/q^2)/(q^2(1 - Pi)) - i qq/q^4")
print(f"  max |difference| {tiny(np.abs(total - closed).max())}")
CHECK(np.abs(total - closed).max() < 1e-13, "geometric series of bubbles = closed form")
j1 = np.array([1.0, 0.3, 0.0, 0.0])
j1 = j1 - qft.minkowski_dot(q, j1) / q2 * q     # make j1 conserved: q.j1 = 0
j2 = np.array([0.2, -0.5, 0.9, 0.1])
j2 = j2 - qft.minkowski_dot(q, j2) / q2 * q
amp = lower(j1) @ total @ j2
want = -1j * qft.minkowski_dot(j1, j2) / (q2 * (1 - Pi_val))
print(f"  conserved currents: j1.D.j2 = {amp.imag:+.8f}i,  -i j1.j2/(q^2(1 - Pi)) = {want.imag:+.8f}i")
CHECK(abs(amp - want) < 1e-13, "q^mu q^nu terms drop out between conserved currents")

example("11.12", "The bare charge")
print("leading log, electron loop only: 1/alpha_0 = 1/alpha - ln(Lambda^2/m_e^2)/(3 pi)")
for name, lam in (("Lambda = 1 TeV", 1e3), ("Lambda = M_Planck = 1.22e19 GeV", 1.22e19)):
    inv0 = 1 / ALPHA - np.log(lam**2 / ME**2) / (3 * np.pi)
    print(f"  {name:32s}: 1/alpha_0 = {inv0:.3f}")
    CHECK_CLOSE(inv0, 1 / ALPHA - 4 * math.log(10) * math.log10(lam / ME) / (6 * np.pi), 1e-12, "bare 1/alpha_0")
log10_pole = math.log10(ME) + 3 * np.pi / (2 * ALPHA) / math.log(10)
root = optimize.brentq(lambda x: 1 / ALPHA - 2 * (x * math.log(10) - math.log(ME)) / (3 * np.pi), 0, 1000, xtol=1e-12)
print(f"  1/alpha_0 = 0 (the Landau pole) at Lambda = 10^{log10_pole:.1f} GeV")
CHECK_CLOSE(log10_pole, root, 1e-9, "Landau pole: closed form = root of 1/alpha_0(Lambda)")
inv_tev = 1 / ALPHA - np.log(1e6 / ME**2) / (3 * np.pi)
inv_pl = 1 / ALPHA - np.log(1.22e19**2 / ME**2) / (3 * np.pi)
CHECK_CLOSE(r8(inv_tev), 133.96, 0.01 / 133.96, "1/alpha_0(1 TeV) = 133.96")
CHECK_CLOSE(r8(inv_pl), 126.10, 0.01 / 126.10, "1/alpha_0(Planck) = 126.10")

# ---------------------------------------------------------------- 11.3.2
example("11.13", "Feynman parameters")
A, B = 2.0, 5.0
f1 = quad(lambda x: 1 / (x * A + (1 - x) * B) ** 2, 0, 1)
f2 = quad(lambda x: 2 * x / (x * A + (1 - x) * B) ** 3, 0, 1)
f3 = quad(lambda x: quad(lambda y: 2 / (x * A + y * B + (1 - x - y) * 3.0) ** 3, 0, 1 - x), 0, 1)
print(f"A = {A}, B = {B}, C = 3")
print(f"  int_0^1 dx [xA + (1-x)B]^-2        = {f1:.8f};  1/(AB)   = {1 / (A * B):.8f}")
print(f"  int_0^1 dx 2x [xA + (1-x)B]^-3     = {f2:.8f};  1/(A^2 B) = {1 / (A * A * B):.8f}")
print(f"  int dx dy 2 [xA + yB + (1-x-y)C]^-3 = {f3:.8f};  1/(ABC)  = {1 / (A * B * 3.0):.8f}")
CHECK_CLOSE(f1, 1 / (A * B), 1e-12, "1/(AB)")
CHECK_CLOSE(f2, 1 / (A * A * B), 1e-12, "1/(A^2 B)")
CHECK_CLOSE(f3, 1 / (A * B * 3.0), 1e-10, "1/(ABC)")

example("11.14", "The electron loop from 100 keV to the Z")
print("    Q [GeV]     closed form     quadrature     leading log   LL - 5/3 (alpha/3pi)")
for qq in (1e-4, 1e-3, 1.0, MZ):
    cf = qft.vacuum_polarization(qq, ME)
    qd = pi_quadrature(qq, ME)
    ll = qft.vacuum_polarization_leading_log(qq, ME)
    print(f"  {qq:9.4g}   {cf:.7e}   {qd:.7e}   {ll:+.6e}   {ll - 5 * ALPHA / (9 * np.pi):+.6e}")
    CHECK(abs(cf - qd) < 1e-12 * qd, "Pi at Q = %g GeV: closed form = quadrature", qq)
CHECK_CLOSE(qft.vacuum_polarization(1.0, ME), 1.0446200e-2, 5e-10, "Pi(1 GeV)")
CHECK_CLOSE(qft.vacuum_polarization(MZ, ME), 1.7434663e-2, 5e-10, "Pi(M_Z)")
CHECK(qft.vacuum_polarization_leading_log(1e-4, ME) < 0, "leading log has the wrong sign below m_e")
diff_hi = qft.vacuum_polarization(1.0, ME) - qft.vacuum_polarization_leading_log(1.0, ME) + 5 * ALPHA / (9 * np.pi)
print(f"  at 1 GeV: closed form - (LL - 5/3 alpha/3pi) = {diff_hi:.1e}")
CHECK(abs(diff_hi) < 5e-9, "above 1 GeV, LL - 5/3 matches to printed digits")

example("11.15", "The Uehling potential and the 2S level")
I_u = quad(lambda u: (1 + 0.5 / u**2) * np.sqrt(u * u - 1) / u**4, 1, np.inf)
print(f"int_1^inf du (1 + 1/2u^2) sqrt(u^2 - 1)/u^4 = {I_u:.10f}  (2/5 gives the delta-function strength)")
CHECK_CLOSE(I_u, 0.4, 1e-12, "the u-integral is 2/5")
mc2_mhz = sc.m_e * sc.c**2 / sc.h / 1e6
n = 2
shift_delta = -4 * ALPHA**5 / (15 * np.pi * n**3) * mc2_mhz
a_bohr = 1 / (ALPHA * ME)


def inner_2s(u):
    lam = 1 / a_bohr + 2 * ME * u
    return (1 / (2 * a_bohr**3)) * (1 / lam**2 - 2 / (a_bohr * lam**3) + 3 / (2 * a_bohr**2 * lam**4))


full = -ALPHA * (2 * ALPHA / (3 * np.pi)) * quad(
    lambda u: (1 + 0.5 / u**2) * np.sqrt(u * u - 1) / u**2 * inner_2s(u), 1, np.inf)
shift_full = full / ME * mc2_mhz
print(f"2S shift, contact term -4 alpha^5 m/(15 pi n^3): {shift_delta:.3f} MHz")
print(f"2S shift, full Uehling potential:                {shift_full:.3f} MHz   ratio {shift_full / shift_delta:.5f}")
print(f"next order, 1 - (25 pi/64) alpha:                                  {1 - 25 * np.pi / 64 * ALPHA:.5f}")
CHECK_CLOSE(shift_delta, -135.644 / 5, 0.001 / 27.13, "contact term = -(1/5) x Bethe's prefactor 135.644 MHz")
CHECK(abs(shift_full / shift_delta - (1 - 25 * np.pi / 64 * ALPHA)) < 1e-4, "ratio = 1 - (5 pi/48)(15/4) alpha")
# the contact term once more, from a direct sum over the 2S density with a delta function
psi0_sq = (ALPHA * ME) ** 3 / (np.pi * n**3)
CHECK_CLOSE(-4 * ALPHA**2 / (15 * ME**2) * psi0_sq / ME * mc2_mhz, shift_delta, 1e-12, "contact term from |psi(0)|^2")

# ---------------------------------------------------------------- 11.3.3
example("11.16", "Running to the Z with lepton loops")
e_ll = 1 / qft.alpha_running(MZ, [(ME, -1, 1)])
e_1l = 1 / qft.alpha_running(MZ, [(ME, -1, 1)], leading_log=False)
l_ll = 1 / qft.alpha_running(MZ)
l_1l = 1 / qft.alpha_running(MZ, leading_log=False)
print(f"1/alpha(0) = {1 / ALPHA:.3f}")
print(f"1/alpha(Q = M_Z), electron only: leading log {e_ll:.3f}, full one loop {e_1l:.3f}")
print(f"1/alpha(Q = M_Z), e + mu + tau:  leading log {l_ll:.3f}, full one loop {l_1l:.3f}")
logs = sum(np.log(MZ**2 / mf**2) for mf in (ME, MMU, MTAU))
CHECK_CLOSE(r8(l_ll), 1 / ALPHA - logs / (3 * np.pi), 1e-7, "leptons, leading log by hand")
CHECK_CLOSE(r8(e_ll), 1 / ALPHA - np.log(MZ**2 / ME**2) / (3 * np.pi), 1e-7, "electron, leading log by hand")
CHECK_CLOSE(r8(e_1l), (1 - pi_quadrature(MZ, ME)) / ALPHA, 1e-7, "electron, one loop by quadrature")
quad_l = (1 - sum(pi_quadrature(MZ, mf) for mf in (ME, MMU, MTAU))) / ALPHA
CHECK_CLOSE(r8(l_1l), quad_l, 1e-7, "leptons, one loop by quadrature")
CHECK_CLOSE(r8(l_1l), 1 / ALPHA - (logs - 5) / (3 * np.pi), 2e-3 / 132.7, "leptons, one loop = LL + 5/(3 pi)")
CHECK(2.4e-4 < (l_ll + 5 / (3 * np.pi)) - l_1l < 2.6e-4, "LL + 0.531 exceeds the one-loop value by 2.5e-4")
CHECK_CLOSE(round(5 / (9 * np.pi), 2), 0.18, 1e-12, "5/(9 pi) = 0.18")
CHECK_CLOSE(round(e_1l - e_ll, 3), 0.177, 1e-12, "electron: one loop - LL = 0.177")
for mf, want in ((ME, 2.39), (MMU, 1.26), (MTAU, 0.66)):
    CHECK_CLOSE(round(qft.vacuum_polarization(MZ, mf) / ALPHA, 2), want, 1e-12, "Pi_f/alpha at M_Z")

example("11.17", "The dispersion relation")


def pi_dispersive(qq, m):
    """(alpha Q^2/3 pi) int_{4m^2} ds R(s)/(s(s + Q^2)), R = (1 + 2m^2/s) sqrt(1 - 4m^2/s),
    with s = 4m^2 u^2 and the u-integral split at u = 1 + 10 Q/m."""
    Q2 = qq * qq

    def integrand(u):
        s = 4 * m * m * u * u
        return (1 + 2 * m * m / s) * np.sqrt(1 - 1 / (u * u)) / (s + Q2) * 2 / u

    u_mid = 1 + 10 * qq / m
    tot = quad(integrand, 1, u_mid, limit=1000) + quad(integrand, u_mid, np.inf, limit=1000)
    return ALPHA * Q2 / (3 * np.pi) * tot


print("  lepton  Q [GeV]   Pi, Feynman-parameter closed form   Pi, dispersion integral")
for name, mf, qq in (("e", ME, 1e-3), ("e", ME, MZ), ("mu", MMU, MZ), ("tau", MTAU, MZ)):
    cf = qft.vacuum_polarization(qq, mf)
    dsp = pi_dispersive(qq, mf)
    print(f"  {name:5s}  {qq:8.4g}        {cf:.8e}                 {dsp:.8e}")
    CHECK(abs(cf - dsp) < 1e-9 * cf, "%s at Q = %g: dispersion = closed form", name, qq)
beta_mu = np.sqrt(1 - 4 * MMU**2 / 1.0)
CHECK_CLOSE(beta_mu * (3 - beta_mu**2) / 2, (1 + 2 * MMU**2) * beta_mu, 1e-14, "R = beta(3 - beta^2)/2 at s = 1")

example("11.18", "What the leptons leave to the hadrons")
pis = {name: qft.vacuum_polarization(MZ, mf) for name, mf in (("e", ME), ("mu", MMU), ("tau", MTAU))}
for name, v in pis.items():
    print(f"  Pi_{name:3s}(-M_Z^2) = {v:.5f}")
d_lep = 1 - ALPHA * l_1l
d_had = 1 - ALPHA * 128.9 - d_lep
print(f"  Delta alpha_lep = {d_lep:.5f};  measured 1/alpha(M_Z) = 128.9 needs Delta alpha_had = {d_had:.4f}")
CHECK_CLOSE(d_lep, sum(pis.values()), 1e-14, "Delta alpha_lep = sum of the three loops")
CHECK_CLOSE(round(d_lep, 5), 0.03142, 1e-9, "Delta alpha_lep = 0.03142")
CHECK(0.027 < d_had < 0.029, "Delta alpha_had in [0.027, 0.029], as dispersion analyses of R(s) find")

# ---------------------------------------------------------------- 11.4.1
example("11.19", "The Gordon identity")
sig = np.array([[0.5j * (G[a] @ G[b] - G[b] @ G[a]) for b in range(4)] for a in range(4)])
m_g = 1.0
worst = 0.0
for trial in range(4):
    p3, pp3 = rng.normal(size=3), rng.normal(size=3)
    p = np.concatenate([[np.sqrt(m_g**2 + p3 @ p3)], p3])
    pp = np.concatenate([[np.sqrt(m_g**2 + pp3 @ pp3)], pp3])
    qv = lower(pp - p)                          # q_nu
    for s, sp in product((0, 1), repeat=2):
        u = qft.dirac_spinor_u(p3, m_g, s)
        ubar = qft.dirac_bar(qft.dirac_spinor_u(pp3, m_g, sp))
        for mu in range(4):
            lhs = ubar @ G[mu] @ u
            sq = sum(sig[mu, nu] * qv[nu] for nu in range(4))
            rhs = ubar @ ((p[mu] + pp[mu]) * np.eye(4) + 1j * sq) @ u / (2 * m_g)
            worst = max(worst, abs(lhs - rhs))
print("u-bar(p') gamma^mu u(p) vs u-bar(p')[(p + p')^mu + i sigma^{mu nu} q_nu]u(p)/2m:")
print(f"  4 momentum pairs x 4 spin pairs x 4 components: max |difference| {tiny(worst, 1e-13)}")
CHECK(worst < 1e-12, "Gordon identity")

example("11.20", "Schwinger's form factor")


def f2_two_dim(Qm):
    """F2(-Q^2)/(alpha/2pi) = int dz int_0^{1-z} dx 2z(1-z)/((1-z)^2 + x y Q^2/m^2), y = 1 - x - z."""
    t = Qm * Qm
    inner = lambda z: quad(lambda x: 2 * z * (1 - z) / ((1 - z) ** 2 + x * (1 - x - z) * t), 0, 1 - z, epsrel=1e-11)
    return quad(inner, 0, 1, epsrel=1e-10)


def f2_closed(Qm):
    if Qm == 0:
        return 1.0
    t = Qm * Qm
    b = np.sqrt(1 + 4 / t)
    return 2 / (t * b) * np.log((b + 1) / (b - 1))


print("   Q/m    F2/(alpha/2pi): Feynman-parameter quadrature   closed form")
for Qm in (0.0, 1.0, 10.0):
    num, cf = f2_two_dim(Qm), f2_closed(Qm)
    print(f"  {Qm:5.1f}         {num:.8f}                         {cf:.8f}")
    CHECK(abs(num - cf) < 1e-9, "F2 at Q/m = %g", Qm)
print(f"  F2(0) = alpha/2pi = {ALPHA / (2 * np.pi):.10f}")
CHECK_CLOSE(qft.electron_anomaly_qed(1), ALPHA / (2 * np.pi), 1e-16, "Schwinger term = alpha/2pi")

example("11.21", "Four loops against experiment")
a_meas = sc.physical_constants["electron mag. mom. anomaly"][0]
print("a_e through (alpha/pi)^n        minus measured (CODATA 2022)")
for order in range(1, 5):
    a = qft.electron_anomaly_qed(order)
    print(f"  n = {order}:   {a:.13f}      {a - a_meas:+.3e}")
c2 = qft.electron_anomaly_c2()
print(f"C2 = 197/144 + pi^2/12 - (pi^2/2) ln 2 + (3/4) zeta(3) = {c2:.12f}")
CHECK_CLOSE(c2, -0.328478965579, 1e-12, "C2 against the literature value")
CHECK_CLOSE(qft.electron_anomaly_qed(2), ALPHA / (2 * np.pi) + c2 * (ALPHA / np.pi) ** 2, 1e-17, "order 2 sum")


def vp_insertion(m_lepton, m_loop):
    """a from a loop of mass m_loop on the internal photon: (alpha/pi) int_0^1 dx (1-x) Pi-hat(Q^2 = x^2 m^2/(1-x))."""
    f = lambda x: (1 - x) * qft.vacuum_polarization(x * m_lepton / np.sqrt(1 - x), m_loop)
    return ALPHA / np.pi * quad(f, 0, 1)


ex_mu = vp_insertion(ME, MMU) / (ALPHA / np.pi) ** 2
ap_mu = qft.electron_anomaly_heavy_vp(MMU) / (ALPHA / np.pi) ** 2
print(f"muon loop in the electron's vertex, coefficient of (alpha/pi)^2:")
print(f"  insertion integral {ex_mu:.8e};  (1/45)(m_e/m_mu)^2 = {ap_mu:.8e}")
CHECK_CLOSE(ex_mu, 5.19738676e-7, 1e-15, "insertion integral = literature 5.19738676e-7")
CHECK(abs(ap_mu / ex_mu - 1) < 1e-4, "(1/45)(m/M)^2 is the leading term")
vp = qft.electron_anomaly_heavy_vp(MMU) + qft.electron_anomaly_heavy_vp(MTAU)
resid = a_meas - qft.electron_anomaly_qed(4) - vp
print(f"mu and tau loops: {vp:.3e};  remainder {resid:.2e} = {resid / a_meas * 1e9:.1f} ppb")
CHECK(abs(qft.electron_anomaly_qed(4) - a_meas) < 5e-12, "four orders agree with a_e to 5e-12")
CHECK_CLOSE(r8(resid / a_meas * 1e9), 1.8, 0.05, "remainder 1.8 ppb")

# ---------------------------------------------------------------- 11.4.2
example("11.22", "The photon mass cancels")
Q, El = 10.0, 1.0
print(f"electron, -q^2 = ({Q:g} GeV)^2, resolution E_l = {El:g} GeV; leading logs only")
print("   mu_gamma [GeV]   virtual factor   real (soft) factor      sum")
sums = []
for mug in (1e-3, 1e-6, 1e-9):
    lnq = np.log(Q**2 / ME**2)
    virt = 1 - ALPHA / np.pi * lnq * np.log(Q**2 / mug**2)
    real = ALPHA / np.pi * lnq * np.log(El**2 / mug**2)
    sums.append(virt + real)
    print(f"     {mug:7.0e}        {virt:+.6f}        {real:+.6f}       {virt + real:.6f}")
CHECK(max(sums) - min(sums) < 1e-12, "the sum does not depend on the photon mass")
CHECK_CLOSE(sums[0], 1 - ALPHA / np.pi * np.log(Q**2 / ME**2) * np.log(Q**2 / El**2), 1e-13, "sum = Sudakov form")

example("11.23", "The size of the Sudakov logarithm")
print("   -q^2 [GeV^2]  E_l [GeV]   (alpha/pi) ln(-q^2/m^2) ln(-q^2/E_l^2)   exp(-that)")
for Q, El in ((10.0, 1.0), (10.0, 0.1), (100.0, 0.1)):
    s_log = ALPHA / np.pi * np.log(Q**2 / ME**2) * np.log(Q**2 / El**2)
    print(f"     {Q * Q:8.0f}      {El:4.1f}                {s_log:.4f}                     {np.exp(-s_log):.4f}")
    CHECK_CLOSE(s_log, 4 * ALPHA / np.pi * math.log(Q / ME) * math.log(Q / El), 1e-13, "double log")
CHECK_CLOSE(round(ALPHA / np.pi * np.log(100 / ME**2) * np.log(100), 4), 0.2114, 1e-12, "0.2114")

example("11.24", "Radiation from the beams")


def beta_eikonal(sqrt_s, m=ME):
    """(alpha/4pi^2) int dOmega [2 p1.p2/((p1.n)(p2.n)) - m^2/(p1.n)^2 - m^2/(p2.n)^2] for
    e+ e- beams of energy sqrt_s/2, in u = 1 - |cos theta| on a log scale."""
    e_b = sqrt_s / 2
    v = np.sqrt(1 - (m / e_b) ** 2)
    omv = (m / e_b) ** 2 / (1 + v)

    def eik(u):
        a, b = omv + v * u, 2 - omv - v * u
        return 2 * (2 * (1 + v * v) / (a * b) - (1 - v * v) / a**2 - (1 - v * v) / b**2)

    ang = quad(lambda y: eik(np.exp(y)) * np.exp(y), np.log(1e-30), 0.0)
    return ALPHA / (4 * np.pi**2) * 2 * np.pi * ang


print("   sqrt(s) [GeV]   beta = (2 alpha/pi)[ln(s/m^2) - 1]   eikonal angular integral")
for rs in (1.02, 10.58, MZ):
    b1, b2 = qft.isr_radiator(rs), beta_eikonal(rs)
    print(f"     {rs:7.2f}              {b1:.6f}                        {b2:.6f}")
    CHECK(abs(b1 - b2) < 1e-7, "radiator at sqrt(s) = %g", rs)

# ---------------------------------------------------------------- exercise answers
print("\n--- Exercise answers")
# 11.1: phi^4 in d dimensions
for d in (4, 6):
    for n_ext in (2, 4):
        for v in (1, 2, 3):
            i = (4 * v - n_ext) // 2
            dd = d * (i - v + 1) - 2 * i
            CHECK(dd == (d - 4) * v + d - (d - 2) * n_ext // 2, "phi^4 D in d = %d", d)
print("11.1: phi^4 D = (d - 4)V + d - (d - 2)N/2; d = 4: D = 4 - N")
# 11.2: two-loop vertex
CHECK(4 * 2 - 4 - 2 * 2 == 0 and 4 + 2 - 5 + 1 == 2, "two-loop vertex L = 2, D = 0")
print("11.2: two-loop vertex V = 5, I_e = 4, I_g = 2: L = 2, D = 0")
# 11.3: d-dimensional contractions
print("11.3: gamma^mu gamma^nu gamma_mu = (2 - d) gamma^nu (checked at d = 4)")
gg = sum(METRIC[mu, mu] * G[mu] @ G[1] @ G[mu] for mu in range(4))
CHECK(np.abs(gg + 2 * G[1]).max() < 1e-14, "gamma^mu gamma^1 gamma_mu = -2 gamma^1")
# 11.5: three propagators
num = quad(lambda kk: kk**3 / (kk * kk + 2.0) ** 3, 0, np.inf) / (8 * np.pi**2)
print(f"11.5: int d^4k_E/(2pi)^4 (k^2 + Delta)^-3 at Delta = 2: {num:.8f}; 1/(32 pi^2 Delta) = {1 / (64 * np.pi**2):.8f}")
CHECK_CLOSE(num, 1 / (64 * np.pi**2), 1e-12, "1/(32 pi^2 Delta)")
# 11.6: large-Lambda expansion
x = 100.0
expan = (np.log(x) - 1 + 2 / x - 1.5 / x**2) * INV16PI2
print(f"11.6: [ln x - 1 + 2/x - 3/(2x^2)]/16pi^2 at Lambda/m = 10: {expan:.8f}; closed form {qft.euclidean_bubble_cutoff(10.0, 1.0):.8f}")
CHECK(abs(expan - qft.euclidean_bubble_cutoff(10.0, 1.0)) < 2.5 / x**3 * INV16PI2, "expansion to 1/x^2")
CHECK_CLOSE(round((2 / x - 1.5 / x**2) * INV16PI2, 7), 1.257e-4, 1e-12, "gap 1.257e-4")
CHECK_CLOSE(qft.euclidean_bubble_cutoff(10.0, 1.0) - (np.log(x) - 1) * INV16PI2, 1.2571e-4, 1e-8, "gap in Example 11.6")
# 11.8: tadpole
for eps in (0.001,):
    d = 4 - eps
    exact = special.gamma(1 - d / 2) / (4 * np.pi) ** (d / 2)
    expan = -INV16PI2 * (2 / eps - np.euler_gamma + np.log(4 * np.pi) + 1)
    print(f"11.8: tadpole at eps = {eps}, m = mu = 1: {exact:.6f}; -[2/eps - gamma_E + ln 4pi + 1]/16pi^2 = {expan:.6f}")
    CHECK(abs(exact - expan) < 0.003 * INV16PI2, "tadpole expansion, remainder O(eps)")
lam = 10.0
tad_num = quad(lambda kk: kk**3 / (kk * kk + 1), 0, lam) / (8 * np.pi**2)
CHECK_CLOSE(tad_num, (lam**2 - np.log1p(lam**2)) * INV16PI2, 1e-12, "cutoff tadpole")
# 11.10: cutoff where 1/alpha_0 = 100
log10_lam = math.log10(ME) + 3 * np.pi * (1 / ALPHA - 100) / 2 / math.log(10)
print(f"11.10: 1/alpha_0 = 100 at Lambda = 10^{log10_lam:.1f} GeV")
CHECK_CLOSE(1 / ALPHA - 2 * (log10_lam * math.log(10) - math.log(ME)) / (3 * np.pi), 100, 1e-12, "1/alpha_0 = 100")
# 11.11: Uehling expansion (THEORY exercise 2)
ratio = qft.vacuum_polarization(1e-5, ME) / (ALPHA * (1e-5 / ME) ** 2 / (15 * np.pi))
print(f"11.11: Pi / (alpha Q^2/(15 pi m^2)) at Q = 1e-5 GeV: {ratio:.5f}; 1 - (3/28)Q^2/m^2 = {1 - 3 / 28 * (1e-5 / ME) ** 2:.5f}")
CHECK_CLOSE(r8(ratio), 1 - 3 / 28 * (1e-5 / ME) ** 2, 1e-6, "Uehling ratio")
CHECK_CLOSE(6 * quad(lambda x: x**2 * (1 - x) ** 2, 0, 1), 1 / 5, 1e-14, "6 int x^2(1-x)^2 = 1/5")
CHECK_CLOSE(6 * quad(lambda x: x**3 * (1 - x) ** 3, 0, 1) / 2 / (1 / 5), 3 / 28, 1e-13, "3/28")
# 11.12: -5/18
v518 = quad(lambda x: x * (1 - x) * np.log(x * (1 - x)), 0, 1)
print(f"11.12: int x(1-x) ln(x(1-x)) dx = {v518:.10f}; -5/18 = {-5 / 18:.10f}")
CHECK_CLOSE(v518, -5 / 18, 1e-12, "-5/18")
# 11.13: 1/alpha(10 GeV) (THEORY exercise 1)
a10 = 1 / qft.alpha_running(10.0, leading_log=False)
pis10 = [pi_quadrature(10.0, mf) for mf in (ME, MMU, MTAU)]
print(f"11.13: 1/alpha(Q = 10 GeV), leptons, one loop: {a10:.3f}")
CHECK_CLOSE(r8(a10), (1 - sum(pis10)) / ALPHA, 1e-7, "1/alpha(10 GeV) by quadrature")
CHECK_CLOSE(round(a10, 3), 134.120, 1e-12, "134.120")
CHECK_CLOSE(round(np.log(MZ**2 / 100) / (3 * np.pi), 2), 0.47, 1e-12, "0.47 per lepton from 10 GeV to M_Z")
# 11.14: quark loops (THEORY exercise 3)
charges = (2 / 3, -1 / 3, -1 / 3, 2 / 3, -1 / 3)
for label, masses, want in (("constituent", (0.3, 0.3, 0.5, 1.5, 4.5), 0.0275),
                            ("current", (0.0022, 0.0047, 0.095, 1.27, 4.18), 0.0410)):
    quarks = list(zip(masses, charges, (3,) * 5))
    da = 1 - ALPHA / qft.alpha_running(MZ, quarks)
    hand = ALPHA / (3 * np.pi) * sum(3 * qf**2 * np.log(MZ**2 / mf**2) for mf, qf, _ in quarks)
    print(f"11.14: {label} masses: Delta alpha_had = {da:.4f}")
    CHECK_CLOSE(da, hand, 1e-14, "quark leading log by hand")
    CHECK_CLOSE(round(da, 4), want, 1e-12, "quoted value")
# 11.15: muon two-loop electron-VP coefficient
coef = vp_insertion(MMU, ME) / (ALPHA / np.pi) ** 2
ll_c = np.log(MMU / ME) / 3 - 25 / 36
print(f"11.15: electron loop in the muon vertex: {coef:.7f} (alpha/pi)^2; (1/3)ln(m_mu/m_e) - 25/36 = {ll_c:.7f}")
CHECK_CLOSE(coef, 1.0942583, 1e-7, "literature 1.0942583")
CHECK(abs(coef - ll_c - np.pi**2 / 4 * ME / MMU) < 2e-3, "next term (pi^2/4) m_e/m_mu")
CHECK_CLOSE(round(np.pi**2 / 4 * ME / MMU, 4), 0.0119, 1e-12, "(pi^2/4) m_e/m_mu = 0.0119")
CHECK_CLOSE(round(ll_c + np.pi**2 / 4 * ME / MMU, 4), 1.0947, 1e-12, "three terms: 1.0947")
CHECK(42000 < (MMU / ME) ** 2 < 43500, "(m_mu/m_e)^2 about 43,000")
# 11.16: F2 at large Q
Qm = 100.0
ratio_f2 = f2_closed(Qm) / (2 / Qm**2 * np.log(Qm**2))
print(f"11.16: F2 / [(alpha/pi)(m^2/Q^2) ln(Q^2/m^2)] at Q = 100m: {ratio_f2:.5f}")
CHECK(abs(ratio_f2 - 1) < 1e-3, "F2 asymptotic")
# 11.17: radiator at 10.58 GeV (THEORY exercise 4)
beta = qft.isr_radiator(10.58)
print(f"11.17: beta(10.58 GeV) = {beta:.4f};  beta ln 10 = {beta * np.log(10):.3f}")
CHECK_CLOSE(round(beta, 4), 0.0877, 1e-12, "0.0877")
CHECK_CLOSE(round(beta * np.log(10), 3), 0.202, 1e-12, "0.202")
# 11.18: exponentiated
frac = 0.1**beta - 0.01**beta
print(f"11.18: 0.1^beta - 0.01^beta = {frac:.3f};  P(x < 0.01) = {0.01**beta:.3f}")
CHECK_CLOSE(frac, quad(lambda xx: beta * xx ** (beta - 1), 0.01, 0.1), 1e-12, "exponentiated fraction")
CHECK_CLOSE(round(frac, 3), 0.149, 1e-12, "0.149")

sys.exit(book_finish(11))
