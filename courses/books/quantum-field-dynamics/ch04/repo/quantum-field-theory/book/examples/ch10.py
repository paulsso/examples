"""ch10.py - Chapter 10, More QED Processes: Compton, Mott and Bhabha.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form, a second method (explicit spinors against
traces, root finding against a formula, quadrature against a closed form) or
a known constant. Natural units hbar = c = 1; energies in GeV unless a line
says MeV or keV; metric (+, -, -, -); gamma matrices in the Dirac
representation; spinors normalized to u-bar u = 2m.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qft

from scipy import constants as sc, integrate, optimize

ALPHA = qft.ALPHA
M_E_MEV = qft.M_E_MEV
M_E = qft.M_E_GEV
G = qft.dirac_gamma_matrices()
ONE = np.eye(4)
SIGMA_T_UNITS = 8 * np.pi / 3          # sigma_T in units of r_e^2


def r8(x):
    """Round to 8 significant digits (what the chapter prints)."""
    return float(f"{x:.8g}")


def quad(f, a, b):
    return integrate.quad(f, a, b, epsabs=0, epsrel=1e-12, limit=200)[0]


# --- helpers for the Compton amplitude with open photon indices -----------------
def compton_momenta(k, theta, m=1.0):
    """p, k, k', p' in the electron rest frame (photon along +z, out in x-z plane)."""
    w = k * m
    wp = w * qft.compton_energy_ratio(k, theta)
    p = np.array([m, 0.0, 0.0, 0.0])
    kk = np.array([w, 0.0, 0.0, w])
    kp = np.array([wp, wp * np.sin(theta), 0.0, wp * np.cos(theta)])
    return p, kk, kp, p + kk - kp


def compton_gamma_tensor(k, theta, m=1.0, diagrams="both"):
    """Gamma^{mu nu}: the 4x4 Dirac matrix with M = -e^2 eps_mu eps'*_nu u'bar Gamma^{mu nu} u
    (mu: incoming photon, nu: outgoing photon); e = 1."""
    p, kk, kp, pp = compton_momenta(k, theta, m)
    prop_s = (qft.feynman_slash(p + kk) + m * ONE) / (2 * qft.minkowski_dot(p, kk))
    prop_u = (qft.feynman_slash(p - kp) + m * ONE) / (-2 * qft.minkowski_dot(p, kp))
    gam = np.zeros((4, 4, 4, 4), complex)
    for mu in range(4):
        for nu in range(4):
            if diagrams in ("both", "s"):
                gam[mu, nu] += G[nu] @ prop_s @ G[mu]
            if diagrams in ("both", "u"):
                gam[mu, nu] += G[mu] @ prop_u @ G[nu]
    return gam


def compton_amplitude_tensor(k, theta, s, sp, m=1.0, diagrams="both"):
    """M^{mu nu} = -u'bar(s') Gamma^{mu nu} u(s) for given electron spins (e = 1)."""
    p, kk, kp, pp = compton_momenta(k, theta, m)
    u = qft.dirac_spinor_u(p[1:], m, s)
    ub = qft.dirac_bar(qft.dirac_spinor_u(pp[1:], m, sp))
    gam = compton_gamma_tensor(k, theta, m, diagrams)
    return np.array([[-(ub @ gam[mu, nu] @ u) for nu in range(4)] for mu in range(4)])


def lower(v):
    return qft.METRIC @ np.asarray(v)


def mott_helicity_spinor(pmag, theta, m, h):
    """u(p, h) for momentum pmag along (sin theta, 0, cos theta), helicity h = +1 or -1,
    Dirac representation, u-bar u = 2m."""
    e = math.sqrt(pmag**2 + m**2)
    if h > 0:
        chi = np.array([np.cos(theta / 2), np.sin(theta / 2)], complex)
    else:
        chi = np.array([-np.sin(theta / 2), np.cos(theta / 2)], complex)
    return np.concatenate([math.sqrt(e + m) * chi, h * pmag * chi / math.sqrt(e + m)])


print("Chapter 10: More QED Processes: Compton, Mott and Bhabha")
print("natural units, Dirac representation, u-bar u = 2m, CODATA 2022 constants")

# =============================================================================
# 10.1 Compton kinematics and the classical limit
# =============================================================================
example("10.1", "The Compton formula from the mass shell")
w, th = 0.662, np.pi / 2                       # MeV, the 137-Cs line at 90 degrees


def mass_shell(wp, w=w, th=th):
    e_out = w + M_E_MEV - wp
    px, pz = -wp * np.sin(th), w - wp * np.cos(th)
    return e_out**2 - px**2 - pz**2 - M_E_MEV**2


wp_root = optimize.brentq(mass_shell, 1e-6, w, xtol=1e-15)
k_cs = w / M_E_MEV
wp_formula = w * qft.compton_energy_ratio(k_cs, th)
print(f"photon 662 keV, k = omega/m = {k_cs:.6f}, theta = 90 deg")
print(f"omega' from 1/(1 + k(1 - cos theta)): {wp_formula * 1e3:.4f} keV")
print(f"omega' from p'^2 = m^2 (root finder):  {wp_root * 1e3:.4f} keV")
print(f"electron kinetic energy T = omega - omega' = {(w - wp_formula) * 1e3:.4f} keV")
CHECK_CLOSE(wp_formula * 1e3, wp_root * 1e3, 1e-9, "Compton formula vs mass-shell root")
CHECK_CLOSE(r8(wp_formula * 1e3), 288.39012, 1e-8, "662 keV at 90 deg -> 288.3901 keV (THEORY.md)")

example("10.2", "A shift fixed by the electron mass")
hc_mev_pm = 2 * np.pi * sc.hbar * sc.c / (1e6 * sc.e) * 1e12      # MeV pm
print("theta = 90 deg   omega [keV]    omega' [keV]   omega'/omega   lambda' - lambda [pm]")
for w_kev in (17.48, 662.0, 10000.0):
    wmev = w_kev * 1e-3
    root = optimize.brentq(lambda x: mass_shell(x, wmev, np.pi / 2), 1e-9, wmev, xtol=1e-16)
    shift = hc_mev_pm / root - hc_mev_pm / wmev
    print(f"               {w_kev:9.2f}   {root * 1e3:11.4f}   {root / wmev:11.6f}     {shift:.6f}")
    CHECK_CLOSE(shift, qft.compton_shift(np.pi / 2) * 1e12, 1e-6, f"shift at {w_kev} keV = lambda_c")
lam_c = sc.h / (sc.m_e * sc.c) * 1e12
frac = lam_c / (hc_mev_pm / 0.01748)
print(f"shift / lambda for the 17.48 keV X-ray: {100 * frac:.2f}%")
CHECK_CLOSE(frac, 1 / qft.compton_energy_ratio(0.01748 / M_E_MEV, np.pi / 2) - 1, 1e-9, "fractional shift = omega/omega' - 1")
print(f"lambda_c = h/(m_e c) = {lam_c:.6f} pm   (qft.compton_shift(pi/2) = {qft.compton_shift(np.pi / 2) * 1e12:.6f} pm)")
CHECK_CLOSE(qft.LAMBDA_COMPTON * 1e12, lam_c, 1e-10, "LAMBDA_COMPTON = h/(m_e c)")
CHECK_CLOSE(r8(lam_c), 2.4263102, 1e-7, "lambda_c = 2.426310 pm")

example("10.3", "Compton edges of cobalt-60")
print("line [keV]     k        backscattered omega' [keV]   Compton edge T_max [keV]")
for w_kev in (1173.2, 1332.5):
    k = w_kev / (M_E_MEV * 1e3)
    back = w_kev * qft.compton_energy_ratio(k, np.pi)
    tmax = w_kev - back
    # independent: maximize T over angle numerically
    res = optimize.minimize_scalar(lambda c: -(w_kev * (1 - qft.compton_energy_ratio(k, np.arccos(c)))),
                                   bounds=(-1, 1), method="bounded", options={"xatol": 1e-12})
    print(f"{w_kev:9.1f}   {k:7.4f}       {back:10.1f}                   {tmax:8.1f}")
    CHECK_CLOSE(tmax, w_kev * 2 * k / (1 + 2 * k), 1e-12, "T_max = omega 2k/(1+2k)")
    CHECK_CLOSE(-res.fun, tmax, 1e-8, "T_max is the maximum over angles")
CHECK_CLOSE(r8(1173.2 * (1 - qft.compton_energy_ratio(1173.2 / (M_E_MEV * 1e3), np.pi))), 963.4, 1e-4, "edge 963.4 keV")
CHECK_CLOSE(r8(1332.5 * (1 - qft.compton_energy_ratio(1332.5 / (M_E_MEV * 1e3), np.pi))), 1118.1, 1e-4, "edge 1118.1 keV")

example("10.4", "Three electron lengths")
r_e_fm = qft.R_E_CLASSICAL * 1e15
lbar_fm = float(qft.compton_wavelength_fm(M_E_MEV))
a0_fm = sc.physical_constants["Bohr radius"][0] * 1e15
print(f"r_e = alpha/m_e           = {r_e_fm:.6f} fm")
print(f"lambda-bar_c = 1/m_e      = {lbar_fm:.4f} fm")
print(f"a_0 = 1/(alpha m_e)       = {a0_fm:.1f} fm")
print(f"r_e / lambda-bar_c = {r_e_fm / lbar_fm:.10f}   lambda-bar_c / a_0 = {lbar_fm / a0_fm:.10f}   alpha = {ALPHA:.10f}")
CHECK_CLOSE(r_e_fm, ALPHA * qft.HBARC_MEV_FM / M_E_MEV, 1e-9, "r_e = alpha hbar c/(m_e c^2)")
CHECK_CLOSE(r_e_fm / lbar_fm, ALPHA, 1e-9, "r_e/lambda-bar = alpha")
CHECK_CLOSE(lbar_fm / a0_fm, ALPHA, 1e-9, "lambda-bar/a_0 = alpha")

example("10.5", "The Thomson cross section")
sig_t_b = qft.thomson_cross_section()
sig_t_nat = 8 * np.pi * ALPHA**2 / (3 * M_E**2)                   # GeV^-2
print(f"sigma_T = (8 pi/3) r_e^2            = {sig_t_b:.6f} b")
print(f"sigma_T = 8 pi alpha^2/(3 m_e^2)    = {sig_t_nat:.6f} GeV^-2 = {sig_t_nat * qft.GEV_INV2_MB * 1e-3:.6f} b")
CHECK_CLOSE(sig_t_b, sig_t_nat * qft.GEV_INV2_MB * 1e-3, 1e-8, "sigma_T in barns two ways")
CHECK_CLOSE(r8(sig_t_b), 0.66524587, 1e-7, "sigma_T = 0.66525 b")
mm20 = qft.ee_mumu_sigma(20.0) * qft.GEV2_TO_NB
print(f"compare sigma(e+e- -> mu+mu-) at 20 GeV = {mm20:.4f} nb: ratio {sig_t_b * 1e9 / mm20:.3g}")
CHECK_CLOSE(mm20, 4 * np.pi * ALPHA**2 / (3 * 400) * qft.GEV_INV2_MB * 1e6, 1e-12, "mu pair at 20 GeV")
CHECK_CLOSE(sig_t_b, 8 * np.pi / 3 * (sc.fine_structure * sc.hbar / (sc.m_e * sc.c)) ** 2 / 1e-28, 1e-8,
            "sigma_T from SI constants")

# =============================================================================
# 10.2 Klein-Nishina
# =============================================================================
example("10.6", "The two propagator denominators")
k, th = 1.957, np.pi / 3
p, kk, kp, pp = compton_momenta(k, th)
den_s = qft.minkowski_dot(p + kk, p + kk) - 1.0
den_u = qft.minkowski_dot(p - kp, p - kp) - 1.0
wp = k * qft.compton_energy_ratio(k, th)
print(f"k = {k}, theta = 60 deg, m = 1: omega = {k:.6f}, omega' = {wp:.6f}")
print(f"s-channel (p + k)^2 - m^2  = {den_s:.6f}   2 m omega  = {2 * k:.6f}")
print(f"u-channel (p - k')^2 - m^2 = {den_u:.6f}   -2 m omega' = {-2 * wp:.6f}")
print(f"p'^2 = {qft.minkowski_dot(pp, pp):.12f}  (on shell)")
CHECK_CLOSE(den_s, 2 * k, 1e-12, "s-channel denominator")
CHECK_CLOSE(den_u, -2 * wp, 1e-12, "u-channel denominator")
CHECK_CLOSE(qft.minkowski_dot(pp, pp), 1.0, 1e-12, "p' on shell")

example("10.7", "The Ward identity diagram by diagram")
print("replace eps(k) by k; outgoing photon eps' = y-polarized; k = 1.957, theta = 60 deg")
print("  spins (s, s')   |s-channel|    |u-channel|    |sum|        |u'bar eps' u|")
eps_out = np.array([0.0, 0.0, 1.0, 0.0])
max_sum = 0.0
for s in (0, 1):
    for sp in (0, 1):
        ms = compton_amplitude_tensor(k, th, s, sp, diagrams="s")
        mu_ = compton_amplitude_tensor(k, th, s, sp, diagrams="u")
        a_s = lower(kk) @ ms @ lower(eps_out)
        a_u = lower(kk) @ mu_ @ lower(eps_out)
        u = qft.dirac_spinor_u(p[1:], 1.0, s)
        ub = qft.dirac_bar(qft.dirac_spinor_u(pp[1:], 1.0, sp))
        direct = ub @ qft.feynman_slash(eps_out) @ u
        tot = abs(a_s + a_u)
        max_sum = max(max_sum, tot)
        print(f"    ({s}, {sp})         {abs(a_s):.6f}      {abs(a_u):.6f}      {'< 1e-12' if tot < 1e-12 else f'{tot:.3e}'}      {abs(direct):.6f}")
        CHECK_CLOSE(abs(a_s), abs(direct), 1e-10, "s-channel alone gives -u'bar eps' u")
        CHECK_CLOSE(abs(a_u), abs(direct), 1e-10, "u-channel alone gives +u'bar eps' u")
CHECK(max_sum < 1e-12, "k_mu M^mu = 0 for the sum (max %g)", max_sum)

example("10.8", "Transverse polarizations against -g")
pols_in = [np.array([0, 1.0, 0, 0]), np.array([0, 0, 1.0, 0])]
pols_out = [np.array([0.0, np.cos(th), 0.0, -np.sin(th)]), np.array([0, 0, 1.0, 0])]
print(f"k = {k}, theta = 60 deg, sum over electron spins, |M|^2 / e^4 (not averaged)")
results = {}
for diag in ("both", "s"):
    trans = 0.0
    cov = 0.0
    for s in (0, 1):
        for sp in (0, 1):
            mt = compton_amplitude_tensor(k, th, s, sp, diagrams=diag)
            for e1 in pols_in:
                for e2 in pols_out:
                    trans += abs(lower(e1) @ mt @ lower(e2)) ** 2
            g = np.diag(qft.METRIC)
            cov += np.real(np.sum(np.outer(g, g) * np.abs(mt) ** 2))
    results[diag] = (trans, cov)
    label = "both diagrams " if diag == "both" else "s-channel only"
    print(f"  {label}:  transverse sum {trans:.8f}   g_{{mu a}} g_{{nu b}} M^{{mu nu}} M^{{a b}}* {cov:.8f}")
P = qft.compton_energy_ratio(k, th)
kn = 4 * 2 * (P + 1 / P - np.sin(th) ** 2)
print(f"  Klein-Nishina 4 x 2(P + 1/P - sin^2 theta) = {kn:.8f}")
CHECK_CLOSE(results["both"][0], results["both"][1], 1e-10, "transverse = -g sum with both diagrams")
CHECK_CLOSE(results["both"][0], kn, 1e-10, "transverse sum = 4 x Klein-Nishina numerator")
CHECK(abs(results["s"][0] - results["s"][1]) > 0.1, "s-channel alone: -g shortcut fails")

example("10.9", "Four routes to the spin-averaged |M|^2")


def compton_msq_traces(k, theta, m=1.0):
    """(1/4) sum |M|^2 from numerical traces with the -g polarization sums (e = 1)."""
    p, kk, kp, pp = compton_momenta(k, theta, m)
    gam = compton_gamma_tensor(k, theta, m)
    a = qft.feynman_slash(pp) + m * ONE
    b = qft.feynman_slash(p) + m * ONE
    g0 = G[0]
    gd = np.diag(qft.METRIC)
    tot = 0.0
    for mu in range(4):
        for nu in range(4):
            gbar = g0 @ gam[mu, nu].conj().T @ g0
            tot += gd[mu] * gd[nu] * np.real(np.trace(a @ gam[mu, nu] @ b @ gbar))
    return tot / 4


def compton_msq_dots(k, theta, m=1.0):
    """Peskin-Schroeder form: 2[pk'/pk + pk/pk' + 2m^2(1/pk - 1/pk') + m^4(1/pk - 1/pk')^2]."""
    p, kk, kp, pp = compton_momenta(k, theta, m)
    a, b = qft.minkowski_dot(p, kk), qft.minkowski_dot(p, kp)
    d = 1 / a - 1 / b
    return 2 * (b / a + a / b + 2 * m**2 * d + m**4 * d**2)


print("    k     theta   16 spinor amps   numerical traces   dot products   2(P + 1/P - sin^2)")
for k, deg in [(1e-3, 60.0), (1.957, 60.0), (50.0, 150.0)]:
    thr = np.radians(deg)
    sp_ = qft.compton_msq_spinors(k, thr)
    tr_ = compton_msq_traces(k, thr)
    dt_ = compton_msq_dots(k, thr)
    P = qft.compton_energy_ratio(k, thr)
    kn = 2 * (P + 1 / P - np.sin(thr) ** 2)
    print(f"  {k:7.3f}  {deg:5.1f}   {sp_:13.8f}    {tr_:13.8f}    {dt_:13.8f}    {kn:13.8f}")
    for v, name in ((sp_, "spinors"), (tr_, "traces"), (dt_, "dot products")):
        CHECK_CLOSE(v, kn, 1e-9, f"{name} = Klein-Nishina at k = {k}")
        CHECK(f"{v:.8f}" == f"{kn:.8f}", "%s agrees to the printed digits at k = %g", name, k)
CHECK_CLOSE(r8(qft.compton_msq_spinors(1.957, np.pi / 3)), 3.46786682, 1e-8, "3.46786682 (THEORY.md)")
CHECK_CLOSE(r8(qft.compton_msq_spinors(50.0, np.radians(150.0))), 188.12375, 1e-7, "188.123749 (THEORY.md)")

example("10.10", "Lab-frame phase space")
print("dsigma/dOmega / r_e^2 from |M|^2 and the numerical Jacobian |d(omega' + E')/d omega'|")
print("    k     theta   Jacobian (numeric)   m omega/(omega' E')   from |M|^2      klein_nishina_dcs")
for k, deg in [(0.1, 30.0), (1.957, 60.0), (10.0, 120.0)]:
    thr = np.radians(deg)
    p, kk, kp, pp = compton_momenta(k, thr)
    wp = kp[0]
    n = np.array([np.sin(thr), 0.0, np.cos(thr)])

    def etot(x):
        return x + math.sqrt(1.0 + np.sum((kk[1:] - x * n) ** 2))

    h = 1e-5 * wp
    jac = (etot(wp + h) - etot(wp - h)) / (2 * h)
    jac_cf = k / (wp * pp[0])
    msq = qft.compton_msq_spinors(k, thr)
    dcs = msq * wp / (4 * k * pp[0] * jac)
    print(f"  {k:6.3f}  {deg:5.1f}     {jac:.8f}          {jac_cf:.8f}          {dcs:.8f}      {qft.klein_nishina_dcs(k, thr):.8f}")
    CHECK_CLOSE(jac, jac_cf, 1e-8, "Jacobian = m omega/(omega' E')")
    CHECK_CLOSE(dcs, qft.klein_nishina_dcs(k, thr), 1e-8, f"dsigma/dOmega at k = {k}")

example("10.11", "The angular distribution")
angles = [0, 30, 60, 90, 120, 150, 180]
print("dsigma/dOmega / r_e^2;  photon in along theta = 0")
print("     k     " + "".join(f"{a:>8d}" for a in angles) + "   back/forward")
for k in (1e-3, 0.1, 1.957, 10.0):
    vals = [qft.klein_nishina_dcs(k, np.radians(a)) for a in angles]
    print(f"  {k:7.3f}  " + "".join(f"{v:8.4f}" for v in vals) + f"   {vals[-1] / vals[0]:.4f}")
    CHECK_CLOSE(vals[0], 1.0, 1e-12, "forward dsigma/dOmega = r_e^2 at every k")
    CHECK_CLOSE(vals[-1], 0.5 * (1 + 2 * k) ** -2 * ((1 + 2 * k) ** -1 + (1 + 2 * k)), 1e-12, "backward closed form")
thomson = [0.5 * (1 + np.cos(np.radians(a)) ** 2) for a in angles]
print("  Thomson  " + "".join(f"{v:8.4f}" for v in thomson))
CHECK_CLOSE(qft.klein_nishina_dcs(1e-3, np.pi / 2), 0.5 / 1.001**2 * (1 / 1.001 + 1.001 - 1), 1e-12, "k=1e-3 at 90 deg")

example("10.12", "The total cross section: quadrature against closed form")
print("     k      quadrature    closed form   sigma/sigma_T")
for k in [0.01, 0.1, 1.957, 10.0, 1000.0]:
    q = 2 * np.pi * quad(lambda c: qft.klein_nishina_dcs(k, np.arccos(c)), -1, 1)
    cf = qft.klein_nishina_total(k)
    print(f"  {k:8.3f}   {q:.8f}    {cf:.8f}    {cf / SIGMA_T_UNITS:.8f}")
    CHECK_CLOSE(q, cf, 1e-9, f"KN total at k = {k}")
expect = {0.01: 0.98050702, 0.1: 0.84133815, 1.957: 0.31748457, 10.0: 0.12275976, 1000.0: 0.00303382}
for k, v in expect.items():
    CHECK_CLOSE(r8(qft.klein_nishina_total(k) / SIGMA_T_UNITS), v, 1e-8, f"sigma/sigma_T at {k} (THEORY.md)")
print("(the closed form and quadrature are in units of r_e^2; sigma_T = 8 pi/3 = 8.37758041)")
CHECK_CLOSE(r8(SIGMA_T_UNITS), 8.3775804, 1e-8, "8 pi/3")

def kn_series(k):
    return 1 - 2 * k + 26 / 5 * k**2 - 133 / 10 * k**3 + 1144 / 35 * k**4


for k in (1e-3, 1e-2, 0.05):
    q = 2 * np.pi * quad(lambda c: qft.klein_nishina_dcs(k, np.arccos(c)), -1, 1) / SIGMA_T_UNITS
    CHECK(abs(q - kn_series(k)) < 100 * k**5 + 1e-11, "series error is O(k^5) at k = %g", k)
bad = abs(qft.klein_nishina_total(1e-6) / SIGMA_T_UNITS - kn_series(1e-6))
print(f"closed form at k = 1e-6 off by more than 1e-6: {'yes' if bad > 1e-6 else 'no'} (cancellation in the 1/k^3 term)")
CHECK(bad > 1e-6, "closed form loses digits at k = 1e-6")
CHECK(abs(qft.klein_nishina_total(1e-3) / SIGMA_T_UNITS - kn_series(1e-3)) < 1e-8, "closed form fine at k = 1e-3")

example("10.13", "The high-energy logarithm")
print("     k       sigma/sigma_T    (3/8k)(ln 2k + 1/2)    ratio")
for k in (10.0, 100.0, 1000.0, 1e4):
    cf = qft.klein_nishina_total(k) / SIGMA_T_UNITS
    asym = 3 / (8 * k) * (np.log(2 * k) + 0.5)
    print(f"  {k:8.0f}    {cf:.8f}       {asym:.8f}          {asym / cf:.4f}")
    CHECK(asym > cf, "asymptote lies above at k = %g", k)
CHECK_CLOSE(r8(3 / 80 * (np.log(20) + 0.5) / (qft.klein_nishina_total(10.0) / SIGMA_T_UNITS)), 1.0678, 2e-3,
            "7% high at k = 10")
CHECK_CLOSE(qft.klein_nishina_total(1000.0) / (np.pi / 1000 * (np.log(2000) + 0.5)), 0.99867691, 1e-7,
            "0.13% at k = 1000")

example("10.14", "Gamma rays in water")
n_e_per_g = 10 * sc.Avogadro / 18.015                         # electrons per gram of H2O
print(f"electrons per gram of water: {n_e_per_g:.4e}")
print("  E [MeV]     k      sigma_KN [b]   mu/rho [cm^2/g]   half-value layer [cm]   Thomson HVL [cm]")
hvl_t = math.log(2) / (n_e_per_g * sig_t_b * 1e-24)
for e_mev in (0.1, 1.0, 10.0):
    k = e_mev / M_E_MEV
    sig = qft.klein_nishina_total(k) * qft.R_E_CLASSICAL**2 / 1e-28
    mu = n_e_per_g * sig * 1e-24
    print(f"  {e_mev:6.1f}   {k:7.4f}     {sig:.5f}        {mu:.5f}            {math.log(2) / mu:7.2f}              {hvl_t:.2f}")
    CHECK_CLOSE(sig, qft.klein_nishina_total(k) / SIGMA_T_UNITS * sig_t_b, 1e-10, "sigma in barns")
CHECK_CLOSE(n_e_per_g, 3.343e23, 1e-3, "3.343e23 electrons per gram")
for e_mev in (1.0, 10.0):
    r = qft.klein_nishina_total(e_mev / M_E_MEV)
    print(f"Thomson underestimates the half-value layer at {e_mev:4.1f} MeV by a factor {SIGMA_T_UNITS / r:.2f}")
mu1 = n_e_per_g * qft.klein_nishina_total(1 / M_E_MEV) * qft.R_E_CLASSICAL**2 * 1e4
CHECK_CLOSE(mu1, 0.0707, 3e-3, "1 MeV: Compton alone gives ~0.0707 cm^2/g (tables)")

# =============================================================================
# 10.3 Mott scattering
# =============================================================================
example("10.15", "Fourier transform of a screened Coulomb potential")
print("V(r) = e^{-mu r}/(4 pi r);  V~(q) = (4 pi/q) int r sin(qr) V(r) dr  vs  1/(q^2 + mu^2)")
print("    mu       q     V~(q) by quadrature    1/(q^2 + mu^2)     1/q^2")
for mu in (1.0, 0.1, 0.001):
    for q in (1.0, 3.0):
        val = integrate.quad(lambda r: np.exp(-mu * r), 0, np.inf, weight="sin", wvar=q)[0] / q
        print(f"  {mu:6.3f}   {q:4.1f}      {val:.10f}         {1 / (q * q + mu * mu):.10f}    {1 / q**2:.10f}")
        CHECK_CLOSE(val, 1 / (q * q + mu * mu), 1e-9, f"Yukawa transform at mu = {mu}, q = {q}")

example("10.16", "Rutherford recovered")
p_slow = 0.01 * M_E                               # a slow electron, beta ~ 0.01
t_kin = math.sqrt(p_slow**2 + M_E**2) - M_E
for deg in (30.0, 90.0):
    thr = np.radians(deg)
    rel = qft.rutherford_dcs(p_slow, thr)
    nonrel = (ALPHA / (4 * t_kin)) ** 2 / np.sin(thr / 2) ** 4
    print(f"p = 0.01 m_e, theta = {deg:4.1f}: relativistic Rutherford / (alpha/4T)^2/sin^4 = {rel / nonrel:.6f}")
    CHECK_CLOSE(rel / nonrel, (math.sqrt(p_slow**2 + M_E**2) * 2 * t_kin / p_slow**2) ** 2, 1e-10,
                "ratio = (2ET/p^2)^2")
ruth = qft.rutherford_dcs(1.0, np.pi / 2, Z=79)
mott = qft.mott_dcs(1.0, np.pi / 2, Z=79)
print(f"gold, p = 1 GeV, 90 deg: Rutherford {ruth:.8f} GeV^-2/sr = {ruth * qft.GEV_INV2_MB * 1e3:.4f} ub/sr")
print(f"                         Mott       {mott:.8f} GeV^-2/sr = {mott * qft.GEV_INV2_MB * 1e3:.4f} ub/sr")
e1 = math.sqrt(1 + M_E**2)
CHECK_CLOSE(ruth, 79**2 * ALPHA**2 * e1**2 / (4 * 1.0 * 0.5**2), 1e-12, "Rutherford at 1 GeV 90 deg by hand")
CHECK_CLOSE(r8(mott), 0.16617094, 1e-8, "Mott gold 0.16617094 GeV^-2 (THEORY.md)")

example("10.17", "The Mott factor from spinors")
print("1/2 sum |u'bar gamma^0 u|^2 / (4E^2)  vs  1 - beta^2 sin^2(theta/2)")
for pp_, deg in [(M_E, 90.0), (1.0, 90.0), (1.0, 170.0)]:
    thr = np.radians(deg)
    f = qft.mott_spin_factor_spinors(pp_, thr)
    beta2 = pp_**2 / (pp_**2 + M_E**2)
    want = 1 - beta2 * np.sin(thr / 2) ** 2
    print(f"  p = {pp_:.6f} GeV, theta = {deg:5.1f}:  {f:.8f}  vs  {want:.8f}")
    CHECK_CLOSE(f, want, 1e-10, f"Mott factor at p = {pp_}, {deg} deg")
q2 = 4 * 1.0 * np.sin(np.pi / 4) ** 2
msq = (79 * 4 * np.pi * ALPHA) ** 2 * 4 * e1**2 * qft.mott_spin_factor_spinors(1.0, np.pi / 2) / q2**2
print(f"gold at 1 GeV, 90 deg: |M|^2/(16 pi^2) from spinors = {msq / (16 * np.pi**2):.8f} GeV^-2;"
      f" mott_dcs = {mott:.8f}")
CHECK_CLOSE(msq / (16 * np.pi**2), mott, 1e-9, "Mott dsigma/dOmega from spinor |M|^2")

example("10.18", "Helicity amplitudes")
print("|u'bar(h') gamma^0 u(+)|^2 / (4E^2), incoming helicity +, along z")
print("   p [GeV]   theta   no flip (h' = +)   cos^2(theta/2)   flip (h' = -)   (m/E)^2 sin^2(theta/2)")
for pmag, deg in [(M_E, 90.0), (1.0, 90.0), (1.0, 180.0)]:
    thr = np.radians(deg)
    e = math.sqrt(pmag**2 + M_E**2)
    u_in = mott_helicity_spinor(pmag, 0.0, M_E, +1)
    a_nf = abs(qft.dirac_bar(mott_helicity_spinor(pmag, thr, M_E, +1)) @ G[0] @ u_in) ** 2 / (4 * e * e)
    a_f = abs(qft.dirac_bar(mott_helicity_spinor(pmag, thr, M_E, -1)) @ G[0] @ u_in) ** 2 / (4 * e * e)
    cf_nf = np.cos(thr / 2) ** 2
    cf_f = (M_E / e) ** 2 * np.sin(thr / 2) ** 2
    z = lambda x: f"{x:.6e}" if x > 1e-20 else "0           "
    print(f"  {pmag:9.6f}  {deg:5.1f}     {z(a_nf)}       {z(cf_nf)}     {z(a_f)}      {z(cf_f)}")
    CHECK_CLOSE(a_nf, cf_nf, 1e-12, "no-flip = cos^2(theta/2)")
    CHECK_CLOSE(a_f, cf_f, 1e-12, "flip = (m/E)^2 sin^2(theta/2)")
    CHECK_CLOSE(a_nf + a_f, qft.mott_spin_factor_spinors(pmag, thr), 1e-10, "sum = Mott factor")
# helicity check: u(p, +) is an eigenvector of the helicity operator
sig_n = lambda t: np.array([[np.cos(t), np.sin(t)], [np.sin(t), -np.cos(t)]])
hel = np.block([[sig_n(0.7), np.zeros((2, 2))], [np.zeros((2, 2)), sig_n(0.7)]])
uu = mott_helicity_spinor(1.0, 0.7, M_E, -1)
CHECK(np.allclose(hel @ uu, -uu), "helicity spinor is a helicity eigenvector")
CHECK_CLOSE(np.real(qft.dirac_bar(uu) @ uu), 2 * M_E, 1e-12, "u-bar u = 2m for the helicity spinor")

# =============================================================================
# 10.4 Bhabha scattering and crossing
# =============================================================================
example("10.19", "Bhabha kinematics")
p1, p2, p3, p4 = qft.qed_cm_kinematics(10.0, M_E, M_E, np.arccos(0.5))
s, t, u = qft.mandelstam_invariants(p1, p2, p3, p4)
print(f"sqrt(s) = 10 GeV, cos theta = 0.5: s = {s:.6f}, t = {t:.6f}, u = {u:.6f} GeV^2")
print(f"s + t + u = {s + t + u:.6e} GeV^2 = 4 m_e^2 = {4 * M_E**2:.6e}")
CHECK_CLOSE(s + t + u, 4 * M_E**2, 1e-9, "s + t + u = 4m^2")
CHECK_CLOSE(t, -2 * (25.0 - M_E**2) * 0.5, 1e-12, "t = -2 p^2 (1 - cos theta)")
CHECK_CLOSE(r8(t), -25.0, 1e-6, "t ~ -25")

example("10.20", "The Fermi sign from operator algebra")
c = qft.jordan_wigner_annihilators(4)          # modes: b1, d2, b3, d4
b1, d2, b3, d4 = c
dag = qft.dagger
vac = np.zeros(16, complex)
vac[0] = 1.0
CHECK(np.allclose(b1 @ vac, 0) and np.allclose(d4 @ vac, 0), "vacuum annihilated")
init = dag(b1) @ dag(d2) @ vac
final = dag(b3) @ dag(d4) @ vac
t_op = (dag(b3) @ b1) @ (-(dag(d4) @ d2))      # electron scatters, positron scatters (normal-ordered -d^dag d)
s_op = (dag(b3) @ dag(d4)) @ (d2 @ b1)         # pair annihilates, pair is created
amp_t = np.vdot(final, t_op @ init)
amp_s = np.vdot(final, s_op @ init)
print(f"<f| (b3^dag b1)(-d4^dag d2) |i> = {amp_t.real:+.0f}   (t-channel operator string)")
print(f"<f| (b3^dag d4^dag)(d2 b1)  |i> = {amp_s.real:+.0f}   (s-channel operator string)")
print(f"relative sign = {np.real(amp_s / amp_t):+.0f}")
CHECK_CLOSE(amp_t.real, -1.0, 1e-12, "t-channel string = -1")
CHECK_CLOSE(amp_s.real, 1.0, 1e-12, "s-channel string = +1")
anti = max(np.max(np.abs(b1 @ dag(d2) + dag(d2) @ b1)), np.max(np.abs(b3 @ dag(b3) + dag(b3) @ b3 - np.eye(16))))
CHECK(anti < 1e-14, "Jordan-Wigner operators anticommute")

example("10.21", "What the sign does to the cross section")
sp_m = qft.bhabha_msq_spinors(p1, p2, p3, p4)
sp_p = qft.bhabha_msq_spinors(p1, p2, p3, p4, relative_sign=+1)
s0, t0, u0 = 100.0, -25.0, -75.0
tch, sch, inter = 2 * (s0**2 + u0**2) / t0**2, 2 * (t0**2 + u0**2) / s0**2, 4 * u0**2 / (s0 * t0)
print(f"sqrt(s) = 10 GeV, cos theta = 0.5, (1/4) sum |M|^2 / e^4:")
print(f"  spinors, relative sign -1: {sp_m:.6f}     relative sign +1: {sp_p:.6f}")
print(f"  t-channel {tch:.4f} + s-channel {sch:.4f} + interference {inter:.4f} = {tch + sch + inter:.4f}")
print(f"  wrong sign / right sign = {sp_p / sp_m:.4f}")
CHECK_CLOSE(sp_m, qft.bhabha_msq_massless(s0, t0, u0), 1e-6, "spinors = massless formula")
CHECK_CLOSE(sp_p, tch + sch - inter, 1e-6, "+ sign flips the interference")
CHECK_CLOSE(r8(sp_p / sp_m), 1.4260355, 1e-6, "43% too large")

example("10.22", "The massless formula against spinors")
print("sqrt(s) = 10 GeV;  (1/4) sum |M|^2 / e^4")
print("  cos theta   spinors (m_e kept)   massless formula   t-channel   s-channel   interference")
for cth in (-0.8, 0.0, 0.5, 0.9, 0.99):
    q = qft.qed_cm_kinematics(10.0, M_E, M_E, np.arccos(cth))
    spv = qft.bhabha_msq_spinors(*q)
    s_, t_, u_ = 100.0, -50.0 * (1 - cth), -50.0 * (1 + cth)
    cf = qft.bhabha_msq_massless(s_, t_, u_)
    tc, sc_, it = 2 * (s_**2 + u_**2) / t_**2, 2 * (t_**2 + u_**2) / s_**2, 4 * u_**2 / (s_ * t_)
    print(f"  {cth:7.2f}     {spv:14.6f}     {cf:14.6f}   {tc:10.4f}  {sc_:9.4f}   {it:10.4f}")
    CHECK_CLOSE(spv, cf, 1e-6, f"Bhabha spinors vs massless at cos = {cth}")
    CHECK_CLOSE(tc + sc_ + it, cf, 1e-12, "three terms add up")
    CHECK(it <= 0, "interference is negative")

example("10.23", "Crossing: electron-muon scattering")


def emu_msq_spinors(p1, p2, p3, p4, m_e, m_mu):
    """(1/4) sum |M|^2 for e-(p1) mu-(p2) -> e-(p3) mu-(p4), M = (e^2/t)[u3bar g^mu u1][u4bar g_mu u2]."""
    t = qft.minkowski_dot(p1 - p3, p1 - p3)
    tot = 0.0
    for a in (0, 1):
        for b in (0, 1):
            for c_ in (0, 1):
                for d in (0, 1):
                    j1 = np.array([qft.dirac_bar(qft.dirac_spinor_u(p3[1:], m_e, c_)) @ G[mu]
                                   @ qft.dirac_spinor_u(p1[1:], m_e, a) for mu in range(4)])
                    j2 = np.array([qft.dirac_bar(qft.dirac_spinor_u(p4[1:], m_mu, d)) @ G[mu]
                                   @ qft.dirac_spinor_u(p2[1:], m_mu, b) for mu in range(4)])
                    tot += abs((j1 @ qft.METRIC @ j2) / t) ** 2
    return tot / 4


m_mu = qft.LEPTON_MASSES_GEV["mu"]
print("e- mu- -> e- mu- at sqrt(s) = 20 GeV, (1/4) sum |M|^2 / e^4")
print("  cos theta   spinors (masses kept)   2(s^2 + u^2)/t^2   e+e- -> mu+mu- formula with s <-> t")
for cth in (-0.5, 0.0, 0.5):
    sq = 20.0
    pstar = float(qft.cm_momentum(sq, M_E, m_mu))
    ee, em = math.sqrt(pstar**2 + M_E**2), math.sqrt(pstar**2 + m_mu**2)
    n = np.array([math.sin(math.acos(cth)), 0.0, cth])
    k1 = np.array([ee, 0, 0, pstar])
    k2 = np.array([em, 0, 0, -pstar])
    k3 = np.concatenate([[ee], pstar * n])
    k4 = np.concatenate([[em], -pstar * n])
    s_, t_, u_ = qft.mandelstam_invariants(k1, k2, k3, k4)
    spv = emu_msq_spinors(k1, k2, k3, k4, M_E, m_mu)
    cf = 2 * (s_**2 + u_**2) / t_**2
    crossed = qft.ee_mumu_msq_massless(t_, s_, u_)
    print(f"  {cth:7.2f}      {spv:14.6f}        {cf:14.6f}     {crossed:14.6f}")
    CHECK_CLOSE(crossed, cf, 1e-12, "crossing s <-> t")
    CHECK_CLOSE(spv, cf, 3e-3, f"e mu spinors vs massless at cos = {cth} (mass terms ~ m_mu^2/s)")
CHECK_CLOSE(qft.ee_mumu_msq_massless(-25.0, 100.0, -75.0), 50.0, 1e-12, "Bhabha t-channel term from crossing")

example("10.24", "Bhabha against muon pairs")
print("sqrt(s) = 10 GeV;  dsigma/dOmega in nb/sr")
print("  theta [deg]   Bhabha        e+e- -> mu+mu-    ratio")
for deg in (5.0, 10.0, 30.0, 90.0, 150.0):
    cth = math.cos(math.radians(deg))
    b = qft.bhabha_dcs(10.0, cth) * qft.GEV2_TO_NB
    mm = qft.ee_mumu_dcs(10.0, cth) * qft.GEV2_TO_NB
    print(f"    {deg:6.1f}     {b:12.5g}   {mm:12.5g}    {b / mm:10.5g}")
    CHECK_CLOSE(b, qft.bhabha_msq_massless(100.0, -50 * (1 - cth), -50 * (1 + cth), math.sqrt(4 * np.pi * ALPHA))
                / (64 * np.pi**2 * 100.0) * qft.GEV2_TO_NB, 1e-12, "bhabha_dcs = |M|^2/(64 pi^2 s)")
CHECK_CLOSE(qft.bhabha_dcs(10.0, 0.0) / qft.ee_mumu_dcs(10.0, 0.0), 9.0, 1e-12, "ratio 9 at 90 deg")

example("10.25", "A small-angle luminometer")
sqrt_s = 91.19
s_ = sqrt_s**2
th1, th2 = 0.030, 0.050                        # rad
exact = 2 * np.pi * quad(lambda c: qft.bhabha_dcs(sqrt_s, c), math.cos(th2), math.cos(th1))
approx = 16 * np.pi * ALPHA**2 / s_ * (1 / th1**2 - 1 / th2**2)
print(f"sqrt(s) = {sqrt_s} GeV, {th1 * 1e3:.0f} < theta < {th2 * 1e3:.0f} mrad (one side)")
print(f"  sigma, full tree-level QED integral: {exact * qft.GEV2_TO_NB:.4f} nb")
print(f"  sigma, (16 pi alpha^2/s)(1/theta_1^2 - 1/theta_2^2): {approx * qft.GEV2_TO_NB:.4f} nb")
mm_sigma = qft.ee_mumu_sigma(sqrt_s) * qft.GEV2_TO_NB
print(f"  for comparison, QED sigma(e+e- -> mu+mu-) over all angles: {mm_sigma:.5f} nb")
CHECK_CLOSE(exact, approx, 2e-3, "small-angle formula")
CHECK(exact * qft.GEV2_TO_NB > 1000 * mm_sigma, "luminometer rate >> muon pairs (pure QED)")
CHECK_CLOSE(mm_sigma, 4 * np.pi * ALPHA**2 / (3 * s_) * qft.GEV2_TO_NB, 1e-12, "4 pi alpha^2/(3s)")

# =============================================================================
print("\n--- Exercise answers")
# 10.1 Compton edge of 662 keV
k = 0.662 / M_E_MEV
tmax = 662 * (1 - qft.compton_energy_ratio(k, np.pi))
print(f"10.1  Cs-137 Compton edge T_max = {tmax:.1f} keV")
CHECK(f"{tmax:.1f}" == "477.7", "ex 10.1: 477.7 keV")
CHECK_CLOSE(tmax, 662 * 2 * k / (1 + 2 * k), 1e-12, "ex 10.1 closed form")
# 10.2 backscatter peak
back = 662 * qft.compton_energy_ratio(k, np.pi)
print(f"10.2  backscatter peak at 662 keV: {back:.1f} keV; limit m/2 = {M_E_MEV * 500:.1f} keV;"
      f" at 10 MeV: {10000 * qft.compton_energy_ratio(10 / M_E_MEV, np.pi):.1f} keV")
CHECK_CLOSE(r8(back), 184.3, 1e-3, "ex 10.2 backscatter")
CHECK_CLOSE(10000 * qft.compton_energy_ratio(10 / M_E_MEV, np.pi), 10000 / (1 + 20 / M_E_MEV), 1e-12, "ex 10.2 at 10 MeV")
CHECK(abs(10000 * qft.compton_energy_ratio(10 / M_E_MEV, np.pi) - 249.1) < 0.05, "ex 10.2: 249.1 keV")
# 10.5 proton Thomson
ratio = (sc.m_e / sc.m_p) ** 2
print(f"10.5  (m_e/m_p)^2 = {ratio:.4e}; proton Thomson cross section = {sig_t_b * ratio:.4e} b")
CHECK_CLOSE(r8(ratio), 2.9660e-7, 1e-3, "ex 10.5")
# 10.9 forward scattering
print(f"10.9 forward dsigma/dOmega / r_e^2 at k = 50: {qft.klein_nishina_dcs(50.0, 0.0):.6f}")
CHECK_CLOSE(qft.klein_nishina_dcs(50.0, 0.0), 1.0, 1e-12, "ex 10.9")
# 10.10 Thomson limit at 60 deg
lim = qft.klein_nishina_dcs(1e-7, np.radians(60.0))
print(f"10.10 KN at k = 1e-7, 60 deg: {lim:.8f} (Thomson 0.625)")
CHECK_CLOSE(r8(lim), 0.62499994, 1e-7, "ex 10.10")
CHECK_CLOSE(lim, 0.625, 1e-6, "ex 10.10 limit")
# 10.11 half of sigma_T
k_half = optimize.brentq(lambda x: qft.klein_nishina_total(x) / SIGMA_T_UNITS - 0.5, 0.01, 10, xtol=1e-14)
q_half = 2 * np.pi * quad(lambda c: qft.klein_nishina_dcs(k_half, np.arccos(c)), -1, 1) / SIGMA_T_UNITS
print(f"10.11 sigma = sigma_T/2 at k = {k_half:.4f}, omega = {k_half * M_E_MEV * 1e3:.1f} keV; quadrature there {q_half:.8f}")
CHECK_CLOSE(q_half, 0.5, 1e-8, "ex 10.11 quadrature")
CHECK_CLOSE(r8(k_half), 0.6902, 2e-4, "ex 10.11 k")
# 10.12 first-order
print(f"10.12 k = 0.01: 1 - 2k = 0.98, with 26k^2/5: {1 - 0.02 + 5.2e-4:.5f}, exact {qft.klein_nishina_total(0.01) / SIGMA_T_UNITS:.5f}")
CHECK_CLOSE(qft.klein_nishina_total(0.01) / SIGMA_T_UNITS, 0.98052, 2e-5, "ex 10.12")
# 10.14 gold recoil
m_au = 196.96657 * sc.physical_constants["atomic mass constant energy equivalent in MeV"][0] * 1e-3
ep = 1 / (1 + (1 / m_au) * (1 - 0))
print(f"10.14 M(Au) = {m_au:.2f} GeV; E'/E at 1 GeV, 90 deg = {ep:.5f}")
CHECK_CLOSE(r8(ep), 0.99458, 1e-4, "ex 10.14")
# 10.15 momentum transfer
qmag = 2 * 1.0 * math.sin(math.pi / 4)
print(f"10.15 |q| = {qmag:.4f} GeV = {qmag / qft.HBARC_GEV_FM:.2f} fm^-1; 1/|q| = {qft.HBARC_GEV_FM / qmag:.4f} fm")
CHECK_CLOSE(qmag / qft.HBARC_GEV_FM, 7.17, 1e-3, "ex 10.15")
# 10.16 backscattering
backf = qft.mott_spin_factor_spinors(1.0, np.pi)
print(f"10.16 Mott factor at 180 deg, 1 GeV: {backf:.4e} = (m/E)^2 = {M_E**2 / (1 + M_E**2):.4e}")
CHECK_CLOSE(backf / (M_E**2 / (1 + M_E**2)), 1.0, 1e-6, "ex 10.16")
CHECK_CLOSE(r8(backf), 2.6112e-7, 1e-4, "ex 10.16 value")
# 10.17 spinless vs electron
print(f"10.17 Mott/Rutherford, gold 1 GeV 90 deg: {mott / ruth:.8f}; at p = m_e: {qft.mott_dcs(M_E, np.pi / 2) / qft.rutherford_dcs(M_E, np.pi / 2):.4f}")
CHECK_CLOSE(r8(mott / ruth), 0.50000013, 1e-8, "ex 10.17")
CHECK_CLOSE(round(79 * ALPHA, 2), 0.58, 1e-12, "text: Z alpha = 0.58 for gold")
# 10.20 Bhabha at 90 degrees
b90 = qft.bhabha_msq_massless(1.0, -0.5, -0.5)
d90 = qft.bhabha_dcs(10.0, 0.0) * qft.GEV2_TO_NB
print(f"10.20 Bhabha (1/4) sum |M|^2 at 90 deg = {b90:.4f} e^4; dsigma/dOmega at 10 GeV = {d90:.5f} nb/sr")
CHECK_CLOSE(b90, 9.0, 1e-12, "ex 10.20")
CHECK_CLOSE(d90, 9 * ALPHA**2 / (4 * 100) * qft.GEV2_TO_NB, 1e-12, "ex 10.20 dcs")
# 10.22 counting rate
lum = 1e31                                         # cm^-2 s^-1
rate = exact * qft.GEV_INV2_MB * 1e-27 * lum
days = 1e6 / rate / 86400
print(f"10.22 rate at L = 1e31 cm^-2 s^-1: {rate:.2f} per second; per hour {rate * 3600:.0f}; 1e6 events in {days:.0f} days")
CHECK_CLOSE(rate, exact * qft.GEV2_TO_NB * 1e-33 * lum, 1e-12, "ex 10.22")
CHECK(12 < days < 14, "ex 10.22: about two weeks")
# 10.23 angular precision
w1 = (2 / th1**2) / (1 / th1**2 - 1 / th2**2)
dth = 1e-3 * th1 / w1
num = (16 * np.pi * ALPHA**2 / s_ * (1 / (th1 + 1e-7) ** 2 - 1 / th2**2) - approx) / approx / (1e-7 / th1)
print(f"10.23 d ln sigma / d ln theta_1 = {w1:.4f} (numerical {-num:.4f}); 0.1% needs d theta_1 = {dth * 1e6:.1f} urad"
      f" = {dth * 2.5e6:.0f} um at 2.5 m")
CHECK_CLOSE(-num, w1, 1e-4, "ex 10.23 logarithmic derivative")
CHECK_CLOSE(w1, 3.125, 1e-12, "ex 10.23 factor 3.125")

sys.exit(book_finish(10))
