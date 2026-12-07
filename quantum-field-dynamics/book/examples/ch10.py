"""ch10.py - the worked examples of Chapter 10, Asymptotic Freedom and Running in QCD.

Every number the chapter quotes is printed here and checked against an
independent value: a hand computation, a closed form, a second method, or a
literature constant. Energies in GeV; alpha_s in MS-bar; with a = alpha_s/4pi,
da/d ln mu^2 = -beta0 a^2 - beta1 a^3 - beta2 a^4 - beta3 a^5.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qfd

from fractions import Fraction
from scipy import integrate, optimize

MZ, MB, MC, MT = qfd.M_Z_GEV, qfd.M_BOTTOM_GEV, qfd.M_CHARM_GEV, qfd.M_TOP_GEV
MTAU = qfd.M_TAU_GEV
A_MZ = qfd.ALPHA_S_MZ
ZETA3 = 1.2020569031595942


def r8(x):
    """Round to 8 significant digits, so printed values do not depend on the platform."""
    return float(f"{float(x):.8g}")


def frac(x, den=1000):
    """A float that is a simple rational, as an exact Fraction."""
    return Fraction(float(x)).limit_denominator(den)


def b0_hand(nf):
    return 11 - 2 * nf / 3


def one_loop_closed(q, alpha_ref=A_MZ):
    """One-loop alpha_s(Q) from M_Z, by hand: 1/alpha changes by (beta0/2pi) ln on each segment."""
    inv = 1 / alpha_ref
    segs = [(MB, MZ, 5), (MC, MB, 4), (0.0, MC, 3)] if q < MZ else [(MZ, MT, 5), (MT, math.inf, 6)]
    for lo, hi, nf in segs:
        if q < MZ:
            top, bottom = min(hi, MZ), max(lo, q)
            if bottom < top:
                inv -= b0_hand(nf) / (2 * math.pi) * math.log(top / bottom)
        else:
            bottom, top = max(lo, MZ), min(hi, q)
            if bottom < top:
                inv += b0_hand(nf) / (2 * math.pi) * math.log(top / bottom)
    return 1 / inv


def g2(a, nf):
    """t(a) up to a constant for the two-loop flow, t = ln mu^2: dt/da = -1/(a^2 (b0 + b1 a))."""
    b0, b1 = 11 - 2 * nf / 3, 102 - 38 * nf / 3
    return 1 / (b0 * a) + b1 / b0**2 * math.log(a / (b0 + b1 * a))


def two_loop_implicit(q):
    """Exact two-loop alpha_s(Q < M_Z) by root finding on the implicit solution, segment by segment."""
    a = A_MZ / (4 * math.pi)
    for start, stop, nf in ((MZ, max(q, MB), 5), (MB, max(q, MC), 4), (MC, q, 3)):
        if stop >= start:
            continue
        target = g2(a, nf) + math.log(stop**2 / start**2)
        a = optimize.brentq(lambda x: g2(x, nf) - target, a, 1.0, xtol=1e-16, rtol=1e-15)
    return 4 * math.pi * a


# ---- truncated power series in a, with exact Fraction coefficients -------------
NS = 6  # keep powers a^0 .. a^5


def s_mul(p, q):
    out = [Fraction(0)] * NS
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            if i + j < NS:
                out[i + j] += x * y
    return out


def s_compose(p, q):
    """p(q(a)) for q with q[0] = 0."""
    out = [Fraction(0)] * NS
    power = [Fraction(1)] + [Fraction(0)] * (NS - 1)
    for c in p:
        out = [o + c * w for o, w in zip(out, power)]
        power = s_mul(power, q)
    return out


def s_invert(q):
    """The series inverse r of q (q[0] = 0, q[1] = 1): q(r(x)) = x, by fixed-point iteration."""
    r = [Fraction(0), Fraction(1)] + [Fraction(0)] * (NS - 2)
    for _ in range(NS):
        qr = s_compose(q, r)
        r = [ri - (qri - (1 if i == 1 else 0)) for i, (ri, qri) in enumerate(zip(r, qr))]
    return r


# =============================================================================
#  10.1 The QCD beta function
# =============================================================================

example("10.1", "Colour factors from the SU(3) matrices")
t3 = qfd.gell_mann_matrices() / 2
f3 = qfd.structure_constants(t3)
CF = qfd.quadratic_casimir(t3)
CA = qfd.quadratic_casimir(qfd.adjoint_generators(f3))
TF = qfd.dynkin_index(t3)
TA = qfd.dynkin_index(qfd.adjoint_generators(f3))
print(f"generators T^a = lambda^a/2: {t3.shape[0]} gluons acting on {t3.shape[1]} colours")
print(f"C_F = {CF:.6f}   C_A = {CA:.6f}   T_F = {TF:.6f}   T_A = {TA:.6f}")
print(f"sum_abc (f^abc)^2 = {np.sum(f3**2):.6f} = C_A x (number of gluons)")
CHECK(t3.shape == (8, 3, 3), "eight 3x3 generators")
CHECK_CLOSE(CF, (3**2 - 1) / (2 * 3), 1e-12, "C_F = (N^2-1)/2N = 4/3")
CHECK_CLOSE(CA, 3.0, 1e-12, "C_A = N = 3")
CHECK_CLOSE(TF, 0.5, 1e-12, "T_F = 1/2")
CHECK_CLOSE(TA, 3.0, 1e-12, "T_A = N")
CHECK_CLOSE(np.sum(f3**2), 24.0, 1e-12, "sum f^2 = N(N^2-1) = 24")
CA_F, CF_F, TF_F = frac(CA), frac(CF), frac(TF)
CHECK(CA_F == 3 and CF_F == Fraction(4, 3) and TF_F == Fraction(1, 2), "Casimirs are the exact rationals")

example("10.2", "The four coefficients and the rate of running at M_Z")
b5 = qfd.qcd_beta_coefficients(5)
print("n_f = 5:  beta0 = %.7f  beta1 = %.6f  beta2 = %.6f  beta3 = %.4f" % tuple(float(x) for x in b5))
rates = [float(b5[k]) * A_MZ ** (k + 2) * 8 * math.pi / (4 * math.pi) ** (k + 2) for k in range(4)]
print("mu d(alpha_s)/d mu at alpha_s = 0.118, term by term:")
print("  " + "  ".join(f"{-r:+.4e}" for r in rates) + f"   total {-sum(rates):+.6f}")
h = 1e-3
deriv = (qfd.alpha_s_run(MZ * math.exp(h), loops=4) - qfd.alpha_s_run(MZ * math.exp(-h), loops=4)) / (2 * h)
print(f"  slope of the four-loop solution alpha_s_run at M_Z: {deriv:+.6f}")
CHECK_CLOSE(b5[0], 23 / 3, 1e-14, "beta0(5) = 23/3")
CHECK_CLOSE(b5[1], 116 / 3, 1e-13, "beta1(5) = 116/3")
CHECK_CLOSE(b5[2], 9769 / 54, 1e-12, "beta2(5) = 9769/54")
CHECK_CLOSE(b5[3], 29242.964 - 6946.2896 * 5 + 405.08904 * 25 + 1.4993141 * 125, 1e-6,
            "beta3(5) against the published decimal coefficients")
CHECK_CLOSE(rates[0], A_MZ**2 * (23 / 3) / (2 * math.pi), 1e-14, "first term = beta0 alpha^2/2pi")
CHECK_CLOSE(deriv, -sum(rates), 1e-6, "ODE solution slope = sum of the four terms")
CHECK(rates[0] > rates[1] > rates[2] > rates[3], "each loop smaller than the last at M_Z")

example("10.3", "beta1 and beta2 from the Casimirs; beta3 against the literature")
print(" n_f   beta1(Casimirs)  beta1(module)   beta2(Casimirs)  beta2(module)   beta3(module)")
for nf in (3, 4, 5, 6):
    cb1 = Fraction(34, 3) * CA_F**2 - 4 * CF_F * TF_F * nf - Fraction(20, 3) * CA_F * TF_F * nf
    cb2 = (Fraction(2857, 54) * CA_F**3 + 2 * CF_F**2 * TF_F * nf - Fraction(205, 9) * CF_F * CA_F * TF_F * nf
           - Fraction(1415, 27) * CA_F**2 * TF_F * nf + Fraction(44, 9) * CF_F * TF_F**2 * nf**2
           + Fraction(158, 27) * CA_F * TF_F**2 * nf**2)
    bb = qfd.qcd_beta_coefficients(nf)
    print(f"  {nf}   {float(cb1):12.6f}    {float(bb[1]):12.6f}   {float(cb2):12.6f}    {float(bb[2]):12.6f}   {float(bb[3]):12.4f}")
    CHECK_CLOSE(bb[1], float(cb1), 1e-12, "beta1 from Casimirs, n_f = %d" % nf)
    CHECK_CLOSE(bb[2], float(cb2), 1e-12, "beta2 from Casimirs, n_f = %d" % nf)
    CHECK_CLOSE(bb[3], 29242.964 - 6946.2896 * nf + 405.08904 * nf**2 + 1.4993141 * nf**3, 1e-6,
                "beta3 against published decimals, n_f = %d" % nf)
CHECK(qfd.qcd_beta_coefficients(6)[2] < 0, "beta2 negative at n_f = 6")
CHECK(cb2 == Fraction(2857, 2) - Fraction(5033, 18) * 6 + Fraction(325, 54) * 36, "Casimir beta2 = closed form")

example("10.4", "A quark loop screens like an electron loop")
dqcd = float(qfd.qcd_beta0(4) - qfd.qcd_beta0(5))
print(f"one more flavour lowers beta0 by {dqcd:.6f} = (4/3) T_F")
print(f"QED, one unit-charge Dirac fermion: beta0 = -4/3 = {-4/3:.6f}")
hq = 1e-4
q0 = 0.01  # between m_e and m_mu: only the electron is active
slope_e = (qfd.qed_inverse_alpha_leptonic(q0 * math.exp(hq)) - qfd.qed_inverse_alpha_leptonic(q0 * math.exp(-hq))) / (2 * hq)
slope_q = (1 / qfd.alpha_s_one_loop(MZ * math.exp(hq), A_MZ, MZ, 6) - 1 / qfd.alpha_s_one_loop(MZ * math.exp(-hq), A_MZ, MZ, 6)
           - 1 / qfd.alpha_s_one_loop(MZ * math.exp(hq), A_MZ, MZ, 5) + 1 / qfd.alpha_s_one_loop(MZ * math.exp(-hq), A_MZ, MZ, 5)) / (2 * hq)
print(f"d(1/alpha)/d ln Q from the electron alone: {float(slope_e):+.8f}")
print(f"d(1/alpha_s)/d ln Q from one extra quark:  {float(slope_q):+.8f}")
CHECK_CLOSE(dqcd, 4 / 3 * TF, 1e-12, "per-flavour beta0 = (4/3) T_F")
CHECK_CLOSE(slope_e, -2 / (3 * math.pi), 1e-7, "electron slope -2/3pi")
CHECK_CLOSE(slope_q, -1 / (3 * math.pi), 1e-7, "quark slope -1/3pi = T_F x electron slope")

example("10.5", "Counterterms assemble beta0 in any covariant gauge")
nf = 5
print("pole coefficients z in Z = 1 + z a (2/eps), d = 4 - eps, n_f = 5:")
print("  xi       Z_2       Z_3        Z_1F       Z_g = Z_1F/(Z_2 Z_3^(1/2))   beta0 = -2 x Z_g")
for xi in (Fraction(0), Fraction(1), Fraction(3)):
    z2 = -CF_F * xi
    z3 = (Fraction(13, 6) - xi / 2) * CA_F - Fraction(4, 3) * TF_F * nf
    z1f = -(CF_F * xi + CA_F * (3 + xi) / 4)
    zg = z1f - z2 - z3 / 2
    print(f"  {str(xi):3s}  {str(z2):>8s}  {str(z3):>8s}  {str(z1f):>9s}   {str(zg):>12s}                {str(-2 * zg):>6s}")
    CHECK(-2 * zg == Fraction(23, 3), "beta0 = 23/3 independent of xi = %s" % xi)
    CHECK_CLOSE(float(-2 * zg), qfd.qcd_beta0(5), 1e-14, "counterterms reproduce qcd_beta0(5)")
CHECK((-CF_F * 1) == -Fraction(4, 3), "Feynman-gauge Z_2 pole = -C_F")

example("10.6", "Antiscreening as a spin effect")
print("per helicity pair: (-1)^(2s) [ (2 s)^2 - 1/3 ]   paramagnetic + diamagnetic")
para_g, dia = 4.0, -1 / 3
para_q = 1.0
print(f"  gluon (s = 1):  {para_g:+.4f} {dia:+.4f} = {para_g + dia:+.6f}   times C_A = {CA * (para_g + dia):+.6f}")
print(f"  quark (s = 1/2): -({para_q:.4f} {dia:+.4f}) = {-(para_q + dia):+.6f}   times 2 T_F per flavour = {-2 * TF * (para_q + dia):+.6f}")
print(f"  scalar (s = 0):  {dia:+.6f}   times T_R per complex scalar")
print(f"  gluon without its spin term: C_A x (-1/3) = {CA * dia:+.6f}  (it would screen)")
for nf in range(7):
    CHECK_CLOSE(CA * (para_g + dia) - nf * 2 * TF * (para_q + dia), qfd.qcd_beta0(nf), 1e-12,
                "spin decomposition = beta0, n_f = %d" % nf)
CHECK_CLOSE(CA * (para_g + dia), 11.0, 1e-12, "gluon total 11")

example("10.7", "Where asymptotic freedom is lost")
nf_star = optimize.brentq(lambda x: float(qfd.qcd_beta0(x)), 0, 30, xtol=1e-14)
print(f"QCD: beta0(n_f) = 0 at n_f = {nf_star:.6f}; nature has 6, beta0(6) = {float(qfd.qcd_beta0(6)):.4f}")
print("  N   C_A (adjoint matrices)   T_F    n_f* = 11 C_A/(4 T_F)   11N/2")
for n in (2, 3, 4, 5):
    t = qfd.sun_generators(n)
    ca = qfd.quadratic_casimir(qfd.adjoint_generators(qfd.structure_constants(t)))
    tf = qfd.dynkin_index(t)
    nstar = 11 * ca / (4 * tf)
    print(f"  {n}   {ca:.6f}                 {tf:.3f}  {nstar:10.4f}              {11 * n / 2:6.2f}")
    CHECK_CLOSE(nstar, 11 * n / 2, 1e-12, "n_f* = 11N/2 for SU(%d)" % n)
    root = optimize.brentq(lambda x: float(qfd.qcd_beta0(x, n_c=n)), 0, 80)
    CHECK_CLOSE(root, 11 * n / 2, 1e-9, "qcd_beta0 zero for SU(%d)" % n)
CHECK_CLOSE(nf_star, 16.5, 1e-10, "QCD loses asymptotic freedom at 33/2")

# =============================================================================
#  10.2 Solving the RG equation
# =============================================================================

example("10.8", "One-loop alpha_s at the bottom mass")
L = math.log(MZ / MB)
inc = (23 / 3) / (2 * math.pi) * L
a_mb1 = 1 / (1 / A_MZ + (23 / 3) / (2 * math.pi) * math.log(MB / MZ))
print(f"1/alpha_s(M_Z) = {1 / A_MZ:.6f};  ln(M_Z/m_b) = {L:.6f};  (beta0/2pi) ln = {inc:.6f}")
print(f"1/alpha_s(m_b) = {1 / A_MZ - inc:.6f}  ->  alpha_s(m_b) = {a_mb1:.6f}")
print(f"alpha_s_one_loop: {float(qfd.alpha_s_one_loop(MB, A_MZ, MZ, 5)):.6f}   alpha_s_run(loops=1): {qfd.alpha_s_run(MB, loops=1):.6f}")
CHECK_CLOSE(qfd.alpha_s_run(MB, loops=1), a_mb1, 1e-10, "ODE = hand closed form at m_b")
CHECK_CLOSE(qfd.alpha_s_one_loop(MB, A_MZ, MZ, 5), a_mb1, 1e-14, "alpha_s_one_loop = hand")
CHECK_CLOSE(r8(a_mb1), 0.2122, 5e-5, "alpha_s(m_b) one loop = 0.2122")

example("10.9", "Leading logarithms summed")
x = (23 / 3) / (2 * math.pi) * A_MZ * math.log(MB / MZ)
print(f"x = (beta0/2pi) alpha_s(M_Z) ln(m_b/M_Z) = {x:.6f}")
print("  terms kept   alpha_s(m_b) = alpha0 (1 - x + x^2 - ...)")
partial = 0.0
sums = []
for k in range(8):
    partial += A_MZ * (-x) ** k
    sums.append(partial)
    print(f"  {k + 1}            {partial:.6f}")
print(f"  all (resummed) {A_MZ / (1 + x):.6f}")
CHECK_CLOSE(A_MZ / (1 + x), a_mb1, 1e-14, "geometric sum = one-loop solution")
CHECK(abs(sums[-1] - a_mb1) < abs(sums[1] - a_mb1) / 50, "partial sums converge to it")
CHECK_CLOSE(sums[1], A_MZ * (1 - x), 1e-15, "fixed order alpha0 - b alpha0^2 L")

example("10.10", "Asymptotic freedom in numbers")
M_PLANCK = 1.22089e19
print("  Q (GeV)      alpha_s, one loop   1/alpha_s")
for q in (MZ, 1e3, 1e4, 1e16, M_PLANCK):
    a = qfd.alpha_s_run(q, loops=1)
    print(f"  {q:10.4e}   {a:.6f}            {1 / a:.4f}")
    CHECK_CLOSE(a, one_loop_closed(q), 1e-10, "UV one-loop ODE = closed form through m_t, Q = %g" % q)
lam0 = 1.0
tL = 16 * math.pi**2 / (3 * lam0)
print(f"phi^4 with lambda0 = 1 reaches its Landau pole after ln(mu/mu0) = {tL:.2f}")
print(f"QCD over the same span from M_Z: alpha_s = {float(qfd.alpha_s_one_loop(MZ * math.exp(tL), A_MZ, MZ, 6)):.6f} (n_f = 6)")
CHECK_CLOSE(tL, 52.6379, 1e-4, "phi^4 Landau t_L = 16pi^2/3")
CHECK_CLOSE(qfd.alpha_s_one_loop(MZ * math.exp(tL), A_MZ, MZ, 6), 1 / (1 / A_MZ + 7 / (2 * math.pi) * tL), 1e-14,
            "QCD after t_L, closed form")

example("10.11", "Two loops at the bottom mass")
a_mb2 = qfd.alpha_s_run(MB, loops=2)
a_mb2_imp = two_loop_implicit(MB)
print(f"alpha_s(m_b): two-loop ODE {a_mb2:.8f}   exact implicit solution {a_mb2_imp:.8f}")
print(f"two loops minus one loop: {a_mb2 - a_mb1:+.6f}  ({100 * (a_mb2 - a_mb1) / a_mb1:.2f} %)")
CHECK_CLOSE(a_mb2, a_mb2_imp, 1e-10, "two-loop ODE = implicit solution")
CHECK(a_mb2 > a_mb1, "two loops run faster toward the infrared")

example("10.12", "A change of scheme leaves beta0 and beta1 alone")
bf = [Fraction(23, 3), Fraction(116, 3), Fraction(9769, 54)]
c1, c2 = Fraction(2), Fraction(-3)
beta = [Fraction(0), Fraction(0), -bf[0], -bf[1], -bf[2], Fraction(0)]   # beta(a) = -b0 a^2 - b1 a^3 - b2 a^4
aprime = [Fraction(0), Fraction(1), c1, c2, Fraction(0), Fraction(0)]    # a' = a + c1 a^2 + c2 a^3
dap = [Fraction(1), 2 * c1, 3 * c2, Fraction(0), Fraction(0), Fraction(0)]  # da'/da
a_of_ap = s_invert(aprime)
betap = s_compose(s_mul(dap, beta), a_of_ap)
print(f"a' = a + {c1} a^2 + ({c2}) a^3,  n_f = 5")
print(f"  beta0' = {betap[2] * -1}   beta1' = {betap[3] * -1}   beta2' = {betap[4] * -1} = {float(-betap[4]):.6f}")
want2 = bf[2] - c1 * bf[1] + (c2 - c1**2) * bf[0]
print(f"  beta2 - c1 beta1 + (c2 - c1^2) beta0 = {want2} = {float(want2):.6f}")
CHECK(-betap[2] == bf[0] and -betap[3] == bf[1], "beta0, beta1 scheme independent")
CHECK(-betap[4] == want2, "beta2' = beta2 - c1 beta1 + (c2 - c1^2) beta0")
CHECK(s_compose(aprime, a_of_ap)[:5] == [0, 1, 0, 0, 0], "series inverse is exact")

example("10.13", "How large is each term of the beta function?")
print("  scale    n_f  alpha_s(4 loop)  beta1 a/beta0  beta2 a^2/beta0  beta3 a^3/beta0")
ratios = {}
for name, q in (("M_Z", MZ), ("m_tau", MTAU), ("1 GeV", 1.0)):
    nf = int(qfd.n_flavours(q))
    al = qfd.alpha_s_run(q, loops=4)
    a = al / (4 * math.pi)
    bb = qfd.qcd_beta_coefficients(nf)
    rr = [float(bb[k]) * a**k / float(bb[0]) for k in (1, 2, 3)]
    ratios[name] = rr
    print(f"  {name:6s}   {nf}    {al:.4f}           {rr[0]:.4f}         {rr[1]:.4f}           {rr[2]:.4f}")
CHECK_CLOSE(ratios["M_Z"][0], (116 / 3) / (23 / 3) * A_MZ / (4 * math.pi), 1e-12, "beta1 a/beta0 at M_Z by hand")
CHECK(all(ratios["1 GeV"][k] > 3 * ratios["M_Z"][k] for k in range(3)), "terms grow toward 1 GeV")
CHECK(ratios["1 GeV"][0] > 0.25, "two-loop term over a quarter of the one-loop term at 1 GeV")

# =============================================================================
#  10.3 Thresholds
# =============================================================================

example("10.14", "The slope of 1/alpha_s changes at each threshold")
print("  Q (GeV)  n_f   d(1/alpha_s)/d ln Q (one loop)   beta0/2pi")
hq = 1e-4
for q in (1.0, 1.2, 1.4, 4.0, 4.4, 91.1876, 180.0):
    nf = int(qfd.n_flavours(q))
    s = (1 / qfd.alpha_s_run(q * math.exp(hq)) - 1 / qfd.alpha_s_run(q * math.exp(-hq))) / (2 * hq)
    print(f"  {q:8.4f}  {nf}     {s:.6f}                         {b0_hand(nf) / (2 * math.pi):.6f}")
    CHECK_CLOSE(s, b0_hand(nf) / (2 * math.pi), 1e-6, "slope = beta0/2pi at Q = %g" % q)
lo = qfd.alpha_s_run(MB * (1 - 1e-9), loops=1)
hi = qfd.alpha_s_run(MB * (1 + 1e-9), loops=1)
print(f"alpha_s just below and above m_b: {lo:.8f}  {hi:.8f}")
CHECK(abs(lo - hi) < 1e-8, "alpha_s continuous at m_b")

example("10.15", "The size of the neglected matching step")
print("  threshold  alpha_s (4 loops)   step (11/72)(alpha_s/pi)^2")
steps = {}
for name, q in (("m_b", MB), ("m_c", MC)):
    al = qfd.alpha_s_run(q, loops=4)
    st = 11 / 72 * (al / math.pi) ** 2
    steps[name] = st
    print(f"  {name:9s}  {al:.4f}              {100 * st:.3f} %")
CHECK_CLOSE(steps["m_b"], 11 / 72 * (0.2246 / math.pi) ** 2, 2e-3, "step at m_b by hand")
CHECK(0.0007 < steps["m_b"] < 0.0009 and 0.002 < steps["m_c"] < 0.0025, "about 0.08 % and 0.2 %")

example("10.16", "alpha_s from M_Z to 1 GeV at one to four loops")
scales = [("M_Z", MZ), ("m_b", MB), ("m_tau", MTAU), ("m_c", MC), ("1 GeV", 1.0)]
runs = {lp: [qfd.alpha_s_run(q, loops=lp) for _, q in scales] for lp in (1, 2, 3, 4)}
print("  Q        Q/GeV     1-loop   2-loop   3-loop   4-loop")
for i, (name, q) in enumerate(scales):
    print(f"  {name:7s}  {q:8.4f}  " + "   ".join(f"{runs[lp][i]:.4f}" for lp in (1, 2, 3, 4)))
for i, (_, q) in enumerate(scales):
    CHECK_CLOSE(runs[1][i], one_loop_closed(q), 1e-10, "1-loop = closed form at %g" % q)
    CHECK_CLOSE(runs[2][i], two_loop_implicit(q), 1e-9, "2-loop = implicit at %g" % q)
    CHECK(runs[1][i] <= runs[2][i] <= runs[3][i] <= runs[4][i], "loop orders increase at %g" % q)
table = {"m_b": (0.2122, 0.2236, 0.2243, 0.2246), "m_tau": (0.2794, 0.3133, 0.3174, 0.3191),
         "m_c": (0.3192, 0.3743, 0.3828, 0.3868), "1 GeV": (0.3583, 0.4444, 0.4627, 0.4730)}
for i, (name, _) in enumerate(scales[1:], start=1):
    for lp in (1, 2, 3, 4):
        CHECK(round(runs[lp][i], 4) == table[name][lp - 1], "table entry %s %d loops" % (name, lp))

example("10.17", "Against the tau-decay determinations")
im = 2
print(f"alpha_s(m_tau): one loop {runs[1][im]:.4f}, two loops add {runs[2][im] - runs[1][im]:+.4f}, "
      f"loops 3 + 4 add {runs[4][im] - runs[2][im]:+.4f}, four loops {runs[4][im]:.4f}")
print(f"one loop is {100 * (1 - runs[1][im] / runs[4][im]):.1f} % below four loops; tau decays: 0.31 - 0.33")
CHECK(0.31 <= runs[4][im] <= 0.33, "four-loop inside 0.31-0.33")
CHECK(runs[1][im] < 0.9 * runs[4][im], "one loop more than 10 % low")
CHECK_CLOSE(runs[2][im] - runs[1][im], 0.0339, 1e-4, "two-loop increment")
CHECK_CLOSE(runs[4][im] - runs[2][im], 0.0058, 1e-4, "loops 3+4 increment")

example("10.18", "The lever arm between M_Z and m_tau")
print("  alpha_s(M_Z)   alpha_s(m_tau), 4 loops   1 loop")
vals4, vals1 = [], []
for ar in (0.117, 0.118, 0.119):
    v4 = qfd.alpha_s_run(MTAU, ar, loops=4)
    v1 = qfd.alpha_s_run(MTAU, ar, loops=1)
    vals4.append(v4)
    vals1.append(v1)
    print(f"  {ar:.3f}          {v4:.4f}                    {v1:.4f}")
amp4 = (vals4[2] - vals4[0]) / 0.002
amp1 = (vals1[2] - vals1[0]) / 0.002
print(f"d alpha_s(m_tau) / d alpha_s(M_Z): four loops {amp4:.3f}, one loop {amp1:.3f}, "
      f"(alpha(m_tau)/alpha(M_Z))^2 at one loop {(vals1[1] / 0.118) ** 2:.3f}")
CHECK_CLOSE(amp1, (vals1[1] / 0.118) ** 2, 2e-3, "one-loop amplification = ratio squared")
CHECK(amp4 > amp1 > 5, "amplification larger at four loops, above 5")

# =============================================================================
#  10.4 Lambda, QED, and the end of perturbation theory
# =============================================================================

example("10.19", "Lambda^(5) at one loop from four starting scales")
print("  Q (GeV)    alpha_s(Q), 1 loop   Lambda^(5) = Q exp(-2pi/(beta0 alpha_s)) (MeV)")
lams = []
for q in (10.0, 30.0, MZ, 150.0):
    al = qfd.alpha_s_run(q)
    lm = qfd.lambda_qcd_one_loop(al, q, 5)
    lams.append(lm)
    print(f"  {q:8.4f}   {al:.6f}             {1e3 * lm:.4f}")
lam_hand = MZ * math.exp(-6 * math.pi / (23 * A_MZ))
print(f"M_Z exp(-6 pi/(23 x 0.118)) = {1e3 * lam_hand:.4f} MeV;  Lambda/M_Z = {lam_hand / MZ:.4e}")
CHECK(max(lams) - min(lams) < 1e-12, "one-loop Lambda RG invariant")
CHECK_CLOSE(lams[2], lam_hand, 1e-12, "Lambda^(5) = closed form")
CHECK_CLOSE(1e3 * lam_hand, 87.83, 1e-4, "87.8 MeV")

example("10.20", "Lambda is invisible at every order")
print("  alpha_s    Lambda/mu = exp(-2pi/(beta0 alpha_s))   divided by alpha_s^5")
prev = None
for al in (0.3, 0.2, 0.118, 0.05, 0.02):
    r = math.exp(-2 * math.pi / ((23 / 3) * al))
    print(f"  {al:5.3f}      {r:.4e}                           {r / al**5:.4e}")
    if prev is not None and al < 0.2:
        CHECK(r / al**5 < prev, "ratio to alpha^5 falls as alpha -> 0 below 0.2")
    prev = r / al**5
CHECK(math.exp(-2 * math.pi / ((23 / 3) * 0.2)) / 0.2**5 > math.exp(-2 * math.pi / ((23 / 3) * 0.3)) / 0.3**5,
      "at large alpha the ratio still rises")
CHECK(prev < 1e-8, "at alpha = 0.02 the ratio is below 1e-8")
CHECK_CLOSE(math.exp(-2 * math.pi / ((23 / 3) * 0.118)), lam_hand / MZ, 1e-12, "row 0.118 = Lambda/M_Z")

example("10.21", "Two-loop Lambda and the Lambdas of fewer flavours")
lam2 = qfd.lambda_qcd_two_loop(A_MZ, MZ, 5)
inv2 = [qfd.lambda_qcd_two_loop(qfd.alpha_s_run(q, loops=2), q, 5) for q in (10.0, 30.0, 150.0)]
a = A_MZ / (4 * math.pi)
L2 = 1 / ((23 / 3) * a) + (116 / 3) / (23 / 3) ** 2 * math.log((23 / 3) ** 2 * a / (23 / 3 + 116 / 3 * a))
print(f"two loops: ln(M_Z^2/Lambda^2) = {L2:.6f} (one loop: {4 * math.pi / ((23 / 3) * A_MZ):.6f})")
print(f"Lambda^(5): one loop {1e3 * lam_hand:.1f} MeV, two loops {1e3 * lam2:.1f} MeV, ratio {lam2 / lam_hand:.3f}")
print(f"two-loop Lambda^(5) from Q = 10, 30, 150 GeV: " + ", ".join(f"{1e3 * x:.4f}" for x in inv2) + " MeV")
lam4 = qfd.lambda_qcd_one_loop(runs[1][1], MB, 4)
lam3 = qfd.lambda_qcd_one_loop(runs[1][3], MC, 3)
print(f"one loop: Lambda^(4) = {1e3 * lam4:.1f} MeV, Lambda^(3) = {1e3 * lam3:.1f} MeV")
CHECK_CLOSE(lam2, MZ * math.exp(-L2 / 2), 1e-12, "two-loop Lambda by hand")
CHECK(max(abs(x - lam2) for x in inv2) < 1e-9, "two-loop Lambda RG invariant")
CHECK_CLOSE(lam4, MB * (lam_hand / MB) ** ((23 / 3) / (25 / 3)), 1e-12, "Lambda4 = m_b (Lambda5/m_b)^(b5/b4)")
CHECK_CLOSE(lam3, MC * (lam4 / MC) ** ((25 / 3) / 9), 1e-12, "Lambda3 = m_c (Lambda4/m_c)^(b4/b3)")
CHECK(lam_hand < lam4 < lam3, "Lambda grows as flavours are removed")

example("10.22", "QED and QCD run in opposite directions")
dq = 1e-4
slope_qed = float(qfd.qed_inverse_alpha_leptonic(MZ * math.exp(dq)) - qfd.qed_inverse_alpha_leptonic(MZ * math.exp(-dq))) / (2 * dq)
slope_qcd = float(1 / qfd.alpha_s_one_loop(MZ * math.exp(dq), A_MZ, MZ, 5) - 1 / qfd.alpha_s_one_loop(MZ * math.exp(-dq), A_MZ, MZ, 5)) / (2 * dq)
print(f"d(1/alpha)/d ln Q at M_Z: QED (3 leptons) {slope_qed:+.6f}, QCD (5 flavours) {slope_qcd:+.6f}")
CHECK_CLOSE(slope_qed, -2 / math.pi, 1e-6, "QED slope -2/pi")
CHECK_CLOSE(slope_qcd, 23 / (6 * math.pi), 1e-6, "QCD slope 23/6pi")

example("10.23", "1/alpha from 137 to 132 with the leptons")
print("  Q (GeV)     1/alpha, leptons only, one loop")
ME, MMU = 0.51099895069e-3, 105.6583755e-3
for q in (ME, MMU, MTAU, 10.0, MZ):
    v = float(qfd.qed_inverse_alpha_leptonic(q))
    want = 1 / qfd.ALPHA - 2 / (3 * math.pi) * sum(math.log(max(q / m, 1.0)) for m in (ME, MMU, 1.77682))
    print(f"  {q:10.4e}  {v:.3f}")
    CHECK_CLOSE(v, want, 1e-6, "1/alpha at %g by hand with PDG masses" % q)
inv_mz = float(qfd.qed_inverse_alpha_leptonic(MZ))
print(f"measured 1/alpha(M_Z) = 128.9 lies {inv_mz - 128.9:.1f} lower")
CHECK_CLOSE(1 / qfd.ALPHA, 137.035999, 1e-8, "1/alpha(0)")
CHECK_CLOSE(inv_mz, 132.200, 1e-5, "132.200 at M_Z")

example("10.24", "The one-loop Landau pole of three-flavour QCD")
a_mc1 = runs[1][3]
print(f"alpha_s(m_c), one loop = {a_mc1:.8f};  Lambda^(3) = m_c exp(-2pi/(9 alpha_s)) = {1e3 * lam3:.1f} MeV")
back = 4 * math.pi / (9 * math.log(MC**2 / lam3**2))
print(f"4pi/(beta0 ln(m_c^2/Lambda^2)) = {back:.8f}")
for q in (1.0, 0.5, 0.3, 0.2, 0.15):
    print(f"  Q = {q:4.2f} GeV: one-loop alpha_s = {float(qfd.alpha_s_one_loop(q, a_mc1, MC, 3)):.4f}")
CHECK_CLOSE(back, a_mc1, 1e-12, "Lambda^(3) reproduces alpha_s(m_c)")
CHECK_CLOSE(1e3 * lam3, 142.5, 1e-3, "142.5 MeV")
CHECK_CLOSE(qfd.alpha_s_one_loop(1.0, a_mc1, MC, 3), runs[1][4], 1e-10, "closed-form 3-flavour = ODE at 1 GeV")

example("10.25", "The loop orders part ways")
print("  Q        4-loop minus 1-loop   relative to 4-loop")
gaps = []
for i, (name, q) in enumerate(scales[1:], start=1):
    g = runs[4][i] - runs[1][i]
    gaps.append(g)
    print(f"  {name:7s}  {g:.4f}               {100 * g / runs[4][i]:.1f} %")
CHECK(all(gaps[k + 1] > gaps[k] for k in range(len(gaps) - 1)), "gap grows toward low Q")
CHECK(gaps[3] > 2 * gaps[1], "gap at 1 GeV more than twice that at m_tau")
CHECK_CLOSE(gaps[3], 0.4730 - 0.3583, 2e-4, "gap at 1 GeV from the table")

example("10.26", "Where each truncation puts its pole")
print("  loops   alpha_s(m_c)   pole of the truncated flow (MeV)")
poles = {}
for lp in (1, 2, 3, 4):
    b = qfd.qcd_beta_coefficients(3)[:lp]
    a0 = runs[lp][3] / (4 * math.pi)
    # ln(Q*^2/m_c^2) = -int_{a0}^inf da / (sum b_k a^{k+2}); substitute a = a0/u
    val, _ = integrate.quad(lambda u: (a0 / u**2) / sum(float(bk) * (a0 / u) ** (k + 2) for k, bk in enumerate(b)),
                            0, 1, epsabs=1e-13, epsrel=1e-12)
    poles[lp] = MC * math.exp(-val / 2)
    print(f"  {lp}       {runs[lp][3]:.4f}         {1e3 * poles[lp]:.1f}")
CHECK_CLOSE(poles[1], lam3, 1e-9, "one-loop pole = Lambda^(3)")
a0 = runs[2][3] / (4 * math.pi)
ln2 = (64 / 81) * math.log(1 / 64) - g2(a0, 3)
CHECK_CLOSE(poles[2], MC * math.exp(ln2 / 2), 1e-9, "two-loop pole closed form")
CHECK(poles[1] < poles[2] < poles[3] < poles[4], "higher truncations put the pole higher")
CHECK(poles[4] > 2 * poles[1], "four-loop pole more than twice the one-loop pole")

# =============================================================================
print("\n--- Exercise answers")
# Ex 10.1: alpha-convention coefficients 1/2pi, 1/8pi^2, 1/32pi^3, 1/128pi^4
for k, want in enumerate((1 / (2 * math.pi), 1 / (8 * math.pi**2), 1 / (32 * math.pi**3), 1 / (128 * math.pi**4))):
    CHECK_CLOSE(8 * math.pi / (4 * math.pi) ** (k + 2), want, 1e-15, "Ex10.1 coefficient %d" % k)
# Ex 10.2: generators normalized Tr = delta: C_A' = 2 C_A, T_F' = 1, beta0' = 2 beta0, alpha' = alpha/2
for nf in range(7):
    b0p = (11 * 2 * CA - 4 * 1.0 * nf) / 3
    CHECK_CLOSE(b0p, 2 * qfd.qcd_beta0(nf), 1e-12, "Ex10.2 beta0' = 2 beta0")
# Ex 10.3: linear estimate of alpha_s(100 GeV)
lin = A_MZ + deriv * math.log(100 / MZ)
a100 = qfd.alpha_s_run(100.0, loops=4)
print(f"  Ex10.3 linear estimate alpha_s(100) = {lin:.5f}; alpha_s_run (4 loops) = {a100:.5f}")
CHECK(abs(lin - a100) < 5e-5, "Ex10.3 linear estimate good to 5e-5")
# Ex 10.4: SU(2), SU(4)
for n in (2, 4):
    root = optimize.brentq(lambda x: float(qfd.qcd_beta0(x, n_c=n)), 0, 60)
    print(f"  Ex10.4 SU({n}): n_f* = {root:.4f}")
    CHECK_CLOSE(root, 11 * n / 2, 1e-9, "Ex10.4")
# Ex 10.5: N = 4 super Yang-Mills
b_n4 = Fraction(11, 3) - 4 * Fraction(2, 3) - 6 * Fraction(1, 6)
print(f"  Ex10.5 N=4 SYM: beta0 / C_A = {b_n4}")
CHECK(b_n4 == 0, "Ex10.5 N=4 SYM beta0 = 0")
b_n1 = Fraction(11, 3) - Fraction(2, 3)
CHECK(b_n1 == 3, "Ex10.5 N=1 SYM beta0 = 3 C_A")
# Ex 10.8: where one-loop alpha_s halves
qh = optimize.brentq(lambda q: qfd.alpha_s_run(q, loops=1) - A_MZ / 2, 1e3, 1e8, xtol=1e-6)
qh_hand = MT * math.exp((1 / A_MZ - 23 / (6 * math.pi) * math.log(MT / MZ)) / (7 / (2 * math.pi)))
print(f"  Ex10.8 one-loop alpha_s = 0.059 at Q = {qh:.4e} GeV")
CHECK_CLOSE(qh, qh_hand, 1e-7, "Ex10.8 halving scale")
# Ex 10.10: Banks-Zaks
b0_16, b1_16, _, _ = qfd.qcd_beta_coefficients(16)
nf_b1 = optimize.brentq(lambda v: qfd.qcd_beta_coefficients(v)[1], 0, 16)
a_star = -4 * math.pi * b0_16 / b1_16
b0_15, b1_15, _, _ = qfd.qcd_beta_coefficients(15)
print(f"  Ex10.10 beta1 = 0 at n_f = {nf_b1:.4f}; alpha*(16) = {a_star:.5f}; alpha*(15) = {-4 * math.pi * b0_15 / b1_15:.5f}")
CHECK_CLOSE(nf_b1, 153 / 19, 1e-9, "Ex10.10 153/19")
CHECK_CLOSE(a_star, 4 * math.pi / 302, 1e-12, "Ex10.10 alpha* = 4pi/302")
CHECK_CLOSE(-4 * math.pi * b0_15 / b1_15, 4 * math.pi * 1 / 88, 1e-12, "Ex10.10 alpha*(15) = 4pi/88")
# Ex 10.12: MS -> MS-bar
ratio = math.exp((math.log(4 * math.pi) - 0.5772156649015329) / 2)
print(f"  Ex10.12 Lambda_MSbar/Lambda_MS = {ratio:.4f}")
CHECK_CLOSE(ratio, math.sqrt(4 * math.pi * math.exp(-0.5772156649015329)), 1e-14, "Ex10.12")
# Ex 10.13: Lambda4 from continuity at m_b (checked in Example 10.21)
print(f"  Ex10.13 Lambda4 = {1e3 * lam4:.1f} MeV, Lambda3 = {1e3 * lam3:.1f} MeV")
# Ex 10.15: uncertainty propagation
print(f"  Ex10.15 +-0.001 at M_Z -> +-{0.001 * amp4:.4f} at m_tau (4 loops)")
CHECK_CLOSE(0.001 * amp4, (vals4[2] - vals4[0]) / 2, 1e-12, "Ex10.15")
# Ex 10.16: run 0.32 at m_tau up to M_Z
up = qfd.alpha_s_run(MZ, 0.32, MTAU, loops=4)
up1 = qfd.alpha_s_run(MZ, 0.32, MTAU, loops=1)
print(f"  Ex10.16 alpha_s(m_tau) = 0.32 -> alpha_s(M_Z) = {up:.4f} (4 loops), {up1:.4f} (1 loop)")
CHECK_CLOSE(up1, 1 / (1 / 0.32 + 25 / (6 * math.pi) * math.log(MB / MTAU)
                      + 23 / (6 * math.pi) * math.log(MZ / MB)), 1e-10, "Ex10.16 one loop by hand (m_tau > m_c: n_f = 4)")
CHECK_CLOSE(qfd.alpha_s_run(MTAU, up, MZ, loops=4), 0.32, 1e-9, "Ex10.16 round trip")
# Ex 10.18: sensitivity of Lambda to alpha_s(M_Z)
rl = qfd.lambda_qcd_one_loop(0.119, MZ, 5) / qfd.lambda_qcd_one_loop(0.118, MZ, 5)
print(f"  Ex10.18 Lambda5(0.119)/Lambda5(0.118) = {rl:.4f}")
CHECK_CLOSE(rl, math.exp(2 * math.pi / (23 / 3) * (1 / 0.118 - 1 / 0.119)), 1e-12, "Ex10.18")
l3 = [qfd.lambda_qcd_one_loop(qfd.alpha_s_run(MC, ar), MC, 3) for ar in (0.118, 0.119)]
print(f"  Ex10.18 Lambda3(0.119)/Lambda3(0.118) = {l3[1] / l3[0]:.4f} = ratio^(23/27) = {rl ** (23 / 27):.4f}")
CHECK_CLOSE(l3[1] / l3[0], rl ** (23 / 27), 1e-9, "Ex10.18 Lambda3 scales as Lambda5^(23/27)")
# Ex 10.19: QED Landau pole
l10 = optimize.brentq(lambda t: float(qfd.qed_inverse_alpha_leptonic(10.0**t)), 1, 300, xtol=1e-12)
want4 = (3 * math.pi / (2 * qfd.ALPHA) + math.log(qfd.M_E_GEV * qfd.M_MU_GEV * qfd.M_TAU_GEV)) / 3 / math.log(10)
print(f"  Ex10.19 QED Landau pole (3 leptons): 10^{l10:.2f} GeV")
CHECK_CLOSE(l10, want4, 1e-9, "Ex10.19")
# Ex 10.20: QED slope with five quarks too
s_all = -2 / (3 * math.pi) * (3 + 3 * (4 / 9 + 1 / 9 + 1 / 9 + 4 / 9 + 1 / 9))
print(f"  Ex10.20 slope with 3 leptons + 5 quarks = {s_all:.4f} = -40/(9 pi)")
CHECK_CLOSE(s_all, -40 / (9 * math.pi), 1e-14, "Ex10.20")
# Ex 10.21: where one-loop three-flavour alpha_s = 1
q1 = optimize.brentq(lambda q: float(qfd.alpha_s_one_loop(q, a_mc1, MC, 3)) - 1.0, lam3 * 1.01, MC)
print(f"  Ex10.21 one-loop alpha_s = 1 at Q = {q1:.4f} GeV")
CHECK_CLOSE(q1, lam3 * math.exp(2 * math.pi / 9), 1e-9, "Ex10.21")

sys.exit(book_finish(10))
