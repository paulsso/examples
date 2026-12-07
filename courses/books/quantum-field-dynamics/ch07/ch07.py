"""Chapter 7 - Critical Phenomena and Universality.

Prints the output quoted in book/07-critical-phenomena.md and checks every
number the chapter states against an independent value: a closed form, a
second method, an exact enumeration or a published constant. Ising units:
J = k_B = 1, K = J/(k_B T); lattice quantities in lattice units. The field
theory of Section 7.4 is Euclidean, in d = 4 - eps, with lambda phi^4/4!.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qfd

import itertools
from scipy import integrate, optimize, special


# ---------------------------------------------------------------------------
#  Helpers that the module does not have
# ---------------------------------------------------------------------------

def soft_spin_moments(lam):
    """Single-site weight exp(-(lam/4!)(phi^2 - 1)^2): returns Z by quadrature,
    Z in closed form, <(phi^2 - 1)^2> by quadrature, the same from -d ln Z/da
    of the closed form, and the kurtosis <phi^4>/<phi^2>^2."""
    a = lam / 24.0
    w = lambda x: math.exp(-a * (x * x - 1) ** 2)
    quad = lambda f: integrate.quad(f, -np.inf, np.inf, epsabs=0, epsrel=1e-13, limit=400)[0]
    z_num = quad(w)
    # int exp(-a x^4 + 2a x^2 - a) dx = (pi/2) e^{-a/2} [I_{-1/4}(a/2) + I_{1/4}(a/2)]
    zc = lambda aa: math.pi / 2 * math.exp(-aa / 2) * (special.iv(-0.25, aa / 2) + special.iv(0.25, aa / 2))
    dzc = (math.pi / 2 * math.exp(-a / 2) * (-0.5 * (special.iv(-0.25, a / 2) + special.iv(0.25, a / 2))
                                             + 0.5 * (special.ivp(-0.25, a / 2) + special.ivp(0.25, a / 2))))
    q_num = quad(lambda x: (x * x - 1) ** 2 * w(x)) / z_num
    q_closed = -dzc / zc(a)
    m2 = quad(lambda x: x * x * w(x)) / z_num
    m4 = quad(lambda x: x**4 * w(x)) / z_num
    return z_num, zc(a), q_num, q_closed, m4 / m2**2


def yang_local_slope(tau):
    """Analytic d ln M / d ln(-t) of Yang's M = (1 - sinh^-4(2/T))^{1/8}, T = T_c(1 - tau)."""
    tc = qfd.onsager_tc()
    T = tc * (1 - tau)
    s = math.sinh(2 / T)
    ds = math.cosh(2 / T) * 2 * tc / T**2
    return tau * 0.125 * 4 * s**-5 * ds / (1 - s**-4)


def sphere_area(d):
    """Area of the unit sphere in d dimensions, S_d = 2 pi^{d/2} / Gamma(d/2)."""
    return 2 * math.pi ** (d / 2) / math.gamma(d / 2)


def oz_propagator(r, m, d):
    """Continuum Ornstein-Zernike propagator in d dimensions, the Fourier
    transform of 1/(k^2 + m^2): (2 pi)^{-d/2} (m/r)^{d/2-1} K_{d/2-1}(m r)."""
    return (2 * math.pi) ** (-d / 2) * (m / r) ** (d / 2 - 1) * special.kv(d / 2 - 1, m * r)


def mean_field_free_energy(m, T, z=4, h=0.0):
    """Mean-field free energy per spin f(m) = z m^2/2 - T ln 2cosh((z m + h)/T) (J = 1)."""
    return z * m * m / 2 - T * math.log(2 * math.cosh((z * m + h) / T))


def mk_two_coupling(K, L):
    """The truncated square-lattice decimation (b = sqrt2) with a next-nearest
    coupling L: K' = 2K^2 + L, L' = K^2 (Maris and Kadanoff 1978)."""
    return 2 * K * K + L, K * K


def mk_two_coupling_fate(K, L, steps=200):
    """+1 if (K, L) flows to strong coupling (ordered), -1 to zero (disordered)."""
    for _ in range(steps):
        K, L = mk_two_coupling(K, L)
        if K > 5:
            return 1
        if K < 1e-8:
            return -1
    return 0


def mk_two_coupling_kc(L0):
    """Critical K on the line L = L0 of the two-coupling map, by bisection on the fate."""
    lo, hi = 0.05, 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mk_two_coupling_fate(mid, L0) > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def dual_coupling(K):
    """Kramers-Wannier dual coupling: tanh K~ = exp(-2K)."""
    return math.atanh(math.exp(-2 * K))


TC = qfd.onsager_tc()
KC = 1 / TC
mk_bond_first = lambda k: qfd.migdal_kadanoff_2d(k, True)
mk_decimate_first = lambda k: qfd.migdal_kadanoff_2d(k, False)

# Pelissetto and Vicari (2002), 3D Ising; XY and Heisenberg values quoted in the text
NU_3D, ETA_3D = 0.6301, 0.0364
NU_XY = 0.672
NU_HEIS = 0.711
TC_SC_MC = 4.5115          # simple cubic Ising, Monte Carlo (Pelissetto and Vicari 2002)
NU_BOOTSTRAP = 0.62997     # conformal bootstrap (Kos, Poland, Simmons-Duffin and Vichi 2016)

# ---------------------------------------------------------------------------
#  7.1  Critical behaviour and its exponents
# ---------------------------------------------------------------------------

example("7.1", "Critical temperatures of the square lattice")
tmf = 4.0
print(f"mean field: T_c = zJ = {tmf:g}")
print(f"Onsager:    T_c = 2/ln(1 + sqrt2) = {TC:.7f}, K_c = {KC:.7f}")
print(f"ratio mean field / exact = {tmf / TC:.4f}")
print(f"self-duality: sinh(2K_c) = {math.sinh(2 * KC):.15f}, tanh K_c = {math.tanh(KC):.7f}, "
      f"exp(-2K_c) = {math.exp(-2 * KC):.7f}")
CHECK_CLOSE(TC, 2.2691853, 1e-7, "Onsager T_c")
CHECK_CLOSE(KC, 0.5 * math.log(1 + math.sqrt(2)), 1e-15, "K_c = ln(1 + sqrt2)/2")
CHECK_CLOSE(tmf / TC, 1.7627, 1e-4, "mean-field T_c is 1.7627 times too high")
CHECK_CLOSE(math.sinh(2 * KC), 1.0, 1e-14, "self-dual point sinh 2K_c = 1")
CHECK_CLOSE(math.tanh(KC), math.sqrt(2) - 1, 1e-14, "tanh K_c = sqrt2 - 1")
CHECK_CLOSE(math.tanh(KC), math.exp(-2 * KC), 1e-14, "tanh K_c = exp(-2K_c)")

example("7.2", "Soft spins become Ising spins")
print(" lambda   Z (quadrature)  Z (Bessel)    <(phi^2-1)^2>  closed form   x lambda/12  <phi^4>/<phi^2>^2")
soft = {}
for lam in (1, 10, 100, 1000):
    zn, zc, qn, qc, kurt = soft_spin_moments(lam)
    soft[lam] = (qn, kurt)
    print(f"{lam:6d}   {zn:.9f}     {zc:.9f}   {qn:.9f}    {qc:.9f}   {qn * lam / 12:.6f}     {kurt:.6f}")
    CHECK_CLOSE(zn, zc, 1e-12, f"soft-spin Z: quadrature vs Bessel closed form, lambda = {lam}")
    CHECK_CLOSE(qn, qc, 1e-9, f"<(phi^2-1)^2>: quadrature vs -d ln Z/da, lambda = {lam}")
CHECK_CLOSE(soft[1000][0] * 1000 / 12, 1.0, 0.01, "equipartition: <(phi^2-1)^2> -> 12/lambda")
CHECK(soft[1000][1] < soft[100][1] < soft[10][1] < soft[1][1] < 3,
      "kurtosis falls from below the Gaussian 3 toward the Ising value 1")
CHECK_CLOSE(soft[1000][1], 1.0122253, 1e-6, "kurtosis at lambda = 1000")

example("7.3", "The effective exponent of Yang's magnetization")
print("   -t        d ln M/d ln(-t)   (finite difference)")
for tau in (1e-1, 1e-2, 1e-4, 1e-6):
    h = 1e-4
    mp = qfd.onsager_magnetization(TC * (1 - tau * (1 + h)))
    mm = qfd.onsager_magnetization(TC * (1 - tau * (1 - h)))
    num = (math.log(mp) - math.log(mm)) / (math.log(1 + h) - math.log(1 - h))
    ana = yang_local_slope(tau)
    print(f"  {tau:.0e}     {ana:.7f}         {num:.7f}")
    CHECK_CLOSE(num, ana, 1e-7, f"local slope at -t = {tau:g}: finite difference vs analytic")
t8 = np.logspace(-8, -6, 5)
beta_fit = qfd.log_log_slope(t8, qfd.onsager_magnetization(TC * (1 - t8)))
print(f"log_log_slope over -t = 1e-8..1e-6: beta = {beta_fit:.5f}")
CHECK_CLOSE(beta_fit, 0.125, 1e-5, "2D Ising beta = 1/8")
CHECK_CLOSE(yang_local_slope(1e-1), 0.1018114, 1e-7, "effective exponent at -t = 0.1")
CHECK_CLOSE(yang_local_slope(1e-2), 0.1227374, 1e-7, "effective exponent at -t = 0.01")

example("7.4", "Three exponent sets and the relations between them")
sets = {}
# mean field and 2D Ising: exact; 3D Ising: from nu and eta through the relations, d = 3
sets["mean field"] = dict(alpha=0.0, beta=0.5, gamma=1.0, delta=3.0, nu=0.5, eta=0.0, d=4)
sets["2D Ising"] = dict(alpha=0.0, beta=0.125, gamma=1.75, delta=15.0, nu=1.0, eta=0.25, d=2)
nu3, eta3 = NU_3D, ETA_3D
g3 = nu3 * (2 - eta3)
a3 = 2 - 3 * nu3
b3 = (2 - a3 - g3) / 2
d3 = (3 + 2 - eta3) / (3 - 2 + eta3)
sets["3D Ising"] = dict(alpha=a3, beta=b3, gamma=g3, delta=d3, nu=nu3, eta=eta3, d=3)
print("               alpha    beta     gamma    delta    nu       eta    | a+2b+g  b(delta-1)  dnu   nu(2-eta)")
for name, s in sets.items():
    rush = s["alpha"] + 2 * s["beta"] + s["gamma"]
    widom = s["beta"] * (s["delta"] - 1)
    hyper = s["d"] * s["nu"]
    fisher = s["nu"] * (2 - s["eta"])
    print(f"{name:12s}  {s['alpha']:7.4f}  {s['beta']:7.4f}  {s['gamma']:7.4f}  {s['delta']:7.4f}  "
          f"{s['nu']:7.4f}  {s['eta']:6.4f} | {rush:6.4f}  {widom:7.4f}   {hyper:6.4f} {fisher:7.4f}")
    CHECK_CLOSE(rush, 2.0, 1e-12, f"{name}: Rushbrooke alpha + 2 beta + gamma = 2")
    CHECK_CLOSE(widom, s["gamma"], 1e-12, f"{name}: Widom gamma = beta(delta - 1)")
    CHECK_CLOSE(hyper, 2 - s["alpha"], 1e-12, f"{name}: hyperscaling d nu = 2 - alpha")
    CHECK_CLOSE(fisher, s["gamma"], 1e-12, f"{name}: Fisher gamma = nu(2 - eta)")
# the derived 3D values against the directly measured ones quoted in the text
CHECK_CLOSE(g3, 1.2372, 5e-4, "3D gamma from nu, eta vs 1.237")
CHECK_CLOSE(b3, 0.3265, 5e-4, "3D beta from nu, eta vs 0.3265")
CHECK_CLOSE(a3, 0.110, 1e-3, "3D alpha from nu vs 0.110")
CHECK_CLOSE(d3, 4.789, 1e-3, "3D delta from eta vs 4.789")

example("7.5", "Fisher's relation from the correlation function")
d2, eta2 = 2, 0.25
print("  xi       chi = int d^2r G (quadrature)   closed form S_d Gamma(2-eta) xi^(2-eta)")
xis = np.array([10.0, 100.0, 1000.0])
chis = []
for xi in xis:
    f = lambda r, xi=xi: sphere_area(d2) * r ** (d2 - 1) * r ** (-(d2 - 2 + eta2)) * math.exp(-r / xi)
    chi = integrate.quad(f, 0, np.inf, limit=400)[0]
    closed = sphere_area(d2) * math.gamma(2 - eta2) * xi ** (2 - eta2)
    chis.append(chi)
    print(f"  {xi:6.0f}   {chi:.8e}                  {closed:.8e}")
    CHECK_CLOSE(chi, closed, 1e-8, f"chi integral vs closed form at xi = {xi:g}")
slope_fisher = qfd.log_log_slope(xis, np.array(chis))
print(f"log_log_slope of chi against xi: {slope_fisher:.6f} = 2 - eta = gamma/nu = 7/4")
CHECK_CLOSE(slope_fisher, 1.75, 1e-8, "chi ~ xi^{2-eta} with eta = 1/4")

# ---------------------------------------------------------------------------
#  7.2  Mean-field theory and its failure
# ---------------------------------------------------------------------------

example("7.6", "Solving the Curie-Weiss equation")
print("   T     curie_weiss_magnetization   fixed-point iteration   m = tanh(4m/T)?")
for T in (1.0, 2.0, 3.0, 3.9):
    m = qfd.curie_weiss_magnetization(T)
    x = 1.0
    for _ in range(20000):
        x = math.tanh(4 * x / T)
    print(f"  {T:.1f}   {m:.10f}                {x:.10f}            {abs(m - math.tanh(4 * m / T)):.1e}")
    CHECK_CLOSE(m, x, 1e-9, f"Curie-Weiss root vs iteration at T = {T}")
    CHECK(abs(m - math.tanh(4 * m / T)) < 1e-14, "root satisfies the equation at T = %g", T)
print(f"  just above: m(4.001) = {qfd.curie_weiss_magnetization(4.001):g}, "
      f"just below: m(3.999) = {qfd.curie_weiss_magnetization(3.999):.6f}")
CHECK(qfd.curie_weiss_magnetization(4.001) == 0.0 and qfd.curie_weiss_magnetization(3.999) > 0,
      "order appears exactly at T_c = zJ = 4")
CHECK_CLOSE(qfd.curie_weiss_magnetization(2.0), 0.9575040, 1e-7, "m(T = 2)")

example("7.7", "The mean-field exponent beta")
t = np.logspace(-6, -4, 5)
m = qfd.curie_weiss_magnetization(tmf * (1 - t))
beta_mf = qfd.log_log_slope(t, m)
amp = m[0] / math.sqrt(3e-6)
print(f"beta from m(t), -t = 1e-6..1e-4: {beta_mf:.5f}")
print(f"m/sqrt(3(-t)) at -t = 1e-6: {amp:.5f};  exact m^2 = 3(T_c - T)T^2/T_c^3 gives "
      f"{math.sqrt(3 * 1e-6 * (1 - 1e-6) ** 2) / math.sqrt(3e-6):.5f}")
CHECK_CLOSE(beta_mf, 0.5, 1e-4, "mean-field beta = 1/2")
CHECK_CLOSE(amp, 1.0, 1e-5, "Landau amplitude m = sqrt(3(-t))")
m_big = qfd.curie_weiss_magnetization(3.6)
x = 1.0
for _ in range(2000):
    x = math.tanh(4 * x / 3.6)
print(f"at T = 3.6 (-t = 0.1): m = {m_big:.6f}, leading form sqrt(3 * 0.1) = {math.sqrt(0.3):.6f}")
CHECK_CLOSE(m_big, x, 1e-12, "m(3.6) vs iteration")
CHECK_CLOSE(m_big, 0.525430, 1e-6, "m(3.6)")

example("7.8", "The mean-field susceptibility on both sides of T_c")
print("   T       chi = dm/dh (h = 1e-9)   (1-m^2)/(T - 4(1-m^2))   chi |T - T_c|")
hh = 1e-9
chis_above, dts = [], np.logspace(-3, -1, 5)
for T in (3.9, 3.999, 4.001, 4.1):
    m0 = qfd.curie_weiss_magnetization(T)
    chi = (qfd.curie_weiss_magnetization(T, h=hh) - m0) / hh
    closed = (1 - m0**2) / (T - 4 * (1 - m0**2))
    print(f"  {T:.3f}    {chi:14.6f}           {closed:14.6f}          {chi * abs(T - 4):.5f}")
    CHECK_CLOSE(chi, closed, 1e-4, f"chi(T = {T}) vs closed form")
chi_up = np.array([qfd.curie_weiss_magnetization(4 + dt, h=hh) / hh for dt in dts])
gamma_mf = -qfd.log_log_slope(dts, chi_up)
print(f"gamma from chi(T - T_c), 1e-3..1e-1: {gamma_mf:.5f}; chi(T = 4.1) = {chi_up[-1]:.5f}")
CHECK_CLOSE(gamma_mf, 1.0, 1e-5, "mean-field gamma = 1")
CHECK_CLOSE(chi_up[-1], 10.0, 1e-5, "chi(4.1) = 1/(T - zJ) = 10")
chi_below = (qfd.curie_weiss_magnetization(3.999, h=hh) - qfd.curie_weiss_magnetization(3.999)) / hh
CHECK_CLOSE(chi_below * 0.001, 0.5, 1e-3, "amplitude ratio: chi below = 1/(2(T_c - T))")

example("7.9", "The critical isotherm")
hs = np.logspace(-9, -6, 4)
ms = np.array([qfd.curie_weiss_magnetization(4.0, h=x) for x in hs])
delta_inv = qfd.log_log_slope(hs, ms)
print("   h        m(T_c, h)        (3h/T_c)^(1/3)")
for x, mm in zip(hs, ms):
    print(f"  {x:.0e}   {mm:.8e}   {(3 * x / 4) ** (1 / 3):.8e}")
    CHECK_CLOSE(mm / (3 * x / 4) ** (1 / 3), 1.0, 2e-5, f"critical isotherm amplitude at h = {x:g}")
print(f"slope 1/delta = {delta_inv:.5f}, so delta = {1 / delta_inv:.4f}")
CHECK_CLOSE(delta_inv, 1 / 3, 1e-5, "1/delta = 1/3")

example("7.10", "Landau coefficients of the mean-field free energy")
T = 3.8
res = optimize.minimize_scalar(lambda x: mean_field_free_energy(x, T), bounds=(0.0, 1.0), method="bounded",
                               options={"xatol": 1e-12})
mcw = qfd.curie_weiss_magnetization(T)
a2 = 4 / 2 * (1 - 4 / T)
b4 = 4**4 / (12 * T**3)
print(f"T = {T}: minimum of f(m) at m = {res.x:.8f}; Curie-Weiss root {mcw:.8f}")
print(f"Landau form: f = -T ln2 + a m^2 + b m^4 with a = (z/2)(1 - z/T) = {a2:.8f}, b = z^4/(12T^3) = {b4:.8f}")
print("   m       f(m) - f(0)       a m^2 + b m^4     difference / m^6   -T(zm/T)^6/45 / m^6")
for x in (0.02, 0.1):
    df = mean_field_free_energy(x, T) - mean_field_free_energy(0.0, T)
    landau = a2 * x**2 + b4 * x**4
    six = -T * (4 / T) ** 6 / 45
    print(f"  {x:.2f}   {df:.10e}   {landau:.10e}   {(df - landau) / x**6:.5f}          {six:.5f}")
    CHECK_CLOSE((df - landau) / x**6, six, 0.02, f"remainder is the m^6 term at m = {x}")
m_landau = math.sqrt(-a2 / (2 * b4))
print(f"Landau minimum sqrt(-a/2b) = {m_landau:.6f} = sqrt(3(T_c - T)T^2/T_c^3) = "
      f"{math.sqrt(3 * (4 - T) * T**2 / 64):.6f}")
CHECK_CLOSE(res.x, mcw, 1e-7, "free-energy minimum = Curie-Weiss root")
CHECK_CLOSE(m_landau, math.sqrt(3 * 0.2 * T**2 / 64), 1e-12, "Landau minimum closed form")

example("7.11", "Ornstein-Zernike decay of the 3D lattice propagator")
mass = 0.2
G = qfd.lattice_propagator_fourier((128, 128, 128), mass)
mhat = 2 * math.asinh(mass / 2)
print(f"m = {mass}, 128^3 periodic lattice; lattice decay rate 2 arcsinh(m/2) = {mhat:.6f}")
print("   r     G(r,0,0)        4 pi r G e^(mhat r)   local rate ln[r G(r)/((r+1) G(r+1))]")
for r in (4, 8, 16, 24):
    pref = 4 * math.pi * r * G[r, 0, 0] * math.exp(mhat * r)
    rate = math.log(r * G[r, 0, 0] / ((r + 1) * G[r + 1, 0, 0]))
    print(f"  {r:3d}   {G[r, 0, 0]:.6e}    {pref:.5f}              {rate:.5f}")
pref24 = 4 * math.pi * 24 * G[24, 0, 0] * math.exp(mhat * 24)
rate24 = math.log(24 * G[24, 0, 0] / (25 * G[25, 0, 0]))
CHECK_CLOSE(pref24, 1.0, 0.01, "G(r) -> e^{-r/xi}/(4 pi r) at large r")
CHECK_CLOSE(rate24, mhat, 2e-3, "decay rate -> lattice mass")
CHECK_CLOSE(1 / mhat, 5.0083, 1e-4, "xi = 1/mhat")
# the continuum formula used in 7.2.3 is the same function at d = 3
CHECK_CLOSE(oz_propagator(7.0, mass, 3), math.exp(-mass * 7) / (4 * math.pi * 7), 1e-14,
            "Bessel form of OZ at d = 3 equals e^{-mr}/(4 pi r)")

example("7.12", "Scaling dimensions at the Gaussian fixed point")
print("  d   [r] (phi^2)   [u] (phi^4)   phi^4 is     [phi] = (d-2)/2")
for d in (2, 3, 4, 5, 6):
    gr = float(qfd.operator_coupling_dimension(2, 0, d))
    gu = float(qfd.operator_coupling_dimension(4, 0, d))
    print(f"  {d}   {gr:4.1f}          {gu:5.1f}         {qfd.operator_relevance(4, 0, d):10s}   {(d - 2) / 2:.1f}")
    CHECK_CLOSE(gr, 2.0, 0, f"[r] = 2 in d = {d}")
    CHECK_CLOSE(gu, 4 - d, 0, f"[u] = 4 - d in d = {d}")
print("Gaussian exponents: y_t = 2 -> nu = 1/2; eta = 0 for every d")

example("7.13", "The Ginzburg criterion: fluctuations against order")
print("  d   R(t) at -t = 1e-2, 1e-3, 1e-4           slope    (d-4)/2   int G d^dr (xi = 1)")
ts = np.array([1e-2, 1e-3, 1e-4])
ginz = {}
for d in (2, 3, 4, 5):
    R = []
    for tt in ts:
        xi = tt**-0.5
        ball = integrate.quad(lambda r: sphere_area(d) * r ** (d - 1) * oz_propagator(r, 1 / xi, d), 0, xi,
                              limit=200)[0]
        R.append(ball / (sphere_area(d) / d * xi**d) / (3 * tt))
    R = np.array(R)
    s = qfd.log_log_slope(ts, R)
    tot = integrate.quad(lambda r: sphere_area(d) * r ** (d - 1) * oz_propagator(r, 1.0, d), 0, np.inf,
                         limit=200)[0]
    ginz[d] = R
    print(f"  {d}   {R[0]:.4e}  {R[1]:.4e}  {R[2]:.4e}    {s:6.3f}   {(d - 4) / 2:5.1f}     {tot:.6f}")
    CHECK_CLOSE(s, (d - 4) / 2, 1e-9, f"Ginzburg ratio exponent in d = {d}")
    CHECK_CLOSE(tot, 1.0, 1e-8, f"int G = xi^2 = chi in d = {d}")
t_ginzburg = 1e-2 * ginz[3][0] ** 2
print(f"d = 3: the ratio reaches 1 at -t_G = {t_ginzburg:.2e}")
CHECK_CLOSE(t_ginzburg, 4.42e-4, 1e-2, "3D Ginzburg temperature in these units")
CHECK_CLOSE(ginz[3][0], 0.2102764, 1e-6, "3D ratio at t = 0.01")

example("7.14", "Mean field in one and two dimensions")
T1 = 1.5
m_chain = qfd.curie_weiss_magnetization(T1, z=2)
xi_chain = float(qfd.ising_chain_xi_closed_form(1 / T1))
print(f"chain (z = 2): mean field predicts T_c = 2 and m(T = {T1}) = {m_chain:.6f}")
print(f"  exact: m = 0 at every T > 0; xi(T = {T1}) = {xi_chain:.6f} lattice spacings")
print(f"square lattice: T_c(mean field)/T_c(exact) = {tmf / TC:.4f}; beta(mean field)/beta(exact) = {0.5 / 0.125:g}")
M2 = float(qfd.onsager_magnetization(2.0))
print(f"  at T = 2: mean field m = {qfd.curie_weiss_magnetization(2.0):.4f}, Yang M = {M2:.4f}")
CHECK_CLOSE(m_chain, math.tanh(2 * m_chain / T1), 1e-14, "chain mean-field root")
CHECK_CLOSE(m_chain, 0.7755, 1e-4, "chain mean-field m at T = 1.5")
CHECK_CLOSE(xi_chain, qfd.ising_chain_correlation_length(1 / T1), 1e-12, "xi closed form vs transfer matrix")
CHECK_CLOSE(xi_chain, 1.8521, 1e-4, "chain xi at T = 1.5")
CHECK_CLOSE(M2, 0.9113, 1e-4, "Yang M(2)")

example("7.15", "Hyperscaling with mean-field exponents")
print("  d   2 - alpha   d nu    holds?")
for d in (2, 3, 4, 5, 6):
    lhs, rhs = 2 - 0.0, d * 0.5
    print(f"  {d}   {lhs:.1f}         {rhs:.1f}     {'yes' if abs(lhs - rhs) < 1e-12 else 'no'}")
    CHECK((abs(lhs - rhs) < 1e-12) == (d == 4), "hyperscaling with mean-field exponents only at d = 4 (d = %d)", d)

# ---------------------------------------------------------------------------
#  7.3  Real-space renormalization
# ---------------------------------------------------------------------------

example("7.16", "Decimating an 8-spin ring")
K = 1.0
kp, A = qfd.decimate_chain(K)
kp, A = float(kp), float(A)
print(f"K = 1: K' = {kp:.8f}, A = 2 sqrt(cosh 2K) = {A:.8f}")
print("  s1 s2   sum_s exp(K s (s1+s2))   A exp(K' s1 s2)")
for s1, s2 in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
    lhs = sum(math.exp(K * s * (s1 + s2)) for s in (1, -1))
    rhs = A * math.exp(kp * s1 * s2)
    print(f"  {s1:+d} {s2:+d}   {lhs:.10f}             {rhs:.10f}")
    CHECK_CLOSE(lhs, rhs, 1e-14, f"decimation identity for s1, s2 = {s1}, {s2}")
z8 = qfd.ising_ring_partition(8, K)
z8b = qfd.ising_ring_partition_brute(8, K)
z4p = qfd.ising_ring_partition(4, kp)
print(f"Z_8(K) by 256-state sum = {z8b:.6f}, transfer matrix = {z8:.6f}, A^4 Z_4(K') = {A**4 * z4p:.6f}")
CHECK_CLOSE(z8 / z8b, 1.0, 1e-13, "Z_8 transfer matrix vs brute force")
CHECK_CLOSE(A**4 * z4p / z8b, 1.0, 1e-13, "Z_8(K) = A^4 Z_4(K')")
CHECK_CLOSE(math.tanh(kp), math.tanh(K) ** 2, 1e-15, "tanh K' = tanh^2 K")
CHECK_CLOSE(kp, 0.66250137, 1e-8, "K' at K = 1")

example("7.17", "The flow of the chain and its correlation length")
flow = [1.0]
for _ in range(5):
    flow.append(float(qfd.decimate_chain(flow[-1])[0]))
print("  step   K          xi = -1/ln tanh K   xi (transfer matrix)   xi_n / xi_{n-1}")
prev = None
for n, k in enumerate(flow):
    xi_c = float(qfd.ising_chain_xi_closed_form(k))
    xi_t = qfd.ising_chain_correlation_length(k)
    ratio = "" if prev is None else f"             {xi_c / prev:.6f}"
    print(f"  {n}      {k:.6f}   {xi_c:.8f}          {xi_t:.8f}{ratio}")
    CHECK_CLOSE(xi_c, xi_t, 1e-9, f"xi closed form vs transfer-matrix eigenvalues at step {n}")
    if prev is not None:
        CHECK_CLOSE(xi_c / prev, 0.5, 1e-9, f"xi halves at step {n}")
    prev = xi_c
CHECK(all(b < a for a, b in zip(flow, flow[1:])), "the flow decreases monotonically to K = 0")
big = 10.0
print(f"strong coupling: K = {big:g} -> K' = {float(qfd.decimate_chain(big)[0]):.6f} = K - ln2/2 "
      f"= {big - math.log(2) / 2:.6f}")
CHECK_CLOSE(float(qfd.decimate_chain(big)[0]), big - math.log(2) / 2, 1e-8, "K' = K - ln2/2 at large K")

example("7.18", "The free energy from the flow")
K = 1.0
g, w = 0.0, 1.0
print("  terms   sum_n 2^-(n+1) ln A(K_n) + 2^-N ln 2")
partial = {}
for n in range(40):
    kn, An = qfd.decimate_chain(K)
    g += w * 0.5 * math.log(float(An))
    w *= 0.5
    K = float(kn)
    if n + 1 in (1, 2, 4, 8, 40):
        partial[n + 1] = g + w * math.log(2)
        print(f"  {n + 1:3d}     {partial[n + 1]:.12f}")
exact_f = math.log(2 * math.cosh(1.0))
print(f"exact ln(2 cosh K) at K = 1: {exact_f:.12f}")
CHECK_CLOSE(partial[40], exact_f, 1e-13, "RG free energy = ln(2 cosh K)")
CHECK_CLOSE(partial[1], 0.5 * math.log(2 * math.sqrt(math.cosh(2.0))) + 0.5 * math.log(2), 1e-15,
            "one-term partial sum")

example("7.19", "Decimating one site of the square lattice")
K = KC
rows, rhs = [], []
for s in itertools.product((1, -1), repeat=4):
    S = sum(s)
    pairs = sum(s[i] * s[j] for i in range(4) for j in range(i + 1, 4))
    rows.append([1.0, pairs, s[0] * s[1] * s[2] * s[3]])
    rhs.append(math.log(2 * math.cosh(K * S)))
sol, *_ = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)
resid = np.max(np.abs(np.array(rows) @ sol - np.array(rhs)))
g_pair = 0.125 * math.log(math.cosh(4 * K))
g_four = 0.125 * math.log(math.cosh(4 * K)) - 0.5 * math.log(math.cosh(2 * K))
g_const = math.log(2) + 0.5 * math.log(math.cosh(2 * K)) + 0.125 * math.log(math.cosh(4 * K))
print(f"K = K_c = {K:.7f}: fit of ln 2cosh(K(s1+s2+s3+s4)) over 16 states, max residual {resid:.1e}")
print(f"  constant   {sol[0]:.8f}   closed form ln2 + (1/2)ln cosh 2K + (1/8)ln cosh 4K = {g_const:.8f}")
print(f"  each pair  {sol[1]:.8f}   closed form (1/8) ln cosh 4K = {g_pair:.8f}")
print(f"  four-spin  {sol[2]:.8f}   closed form (1/8) ln cosh 4K - (1/2) ln cosh 2K = {g_four:.8f}")
print(f"  new nearest-neighbour coupling (two removed sites): {2 * g_pair:.6f}; "
      f"next-nearest: {g_pair:.6f}; four-spin: {g_four:.6f}")
CHECK(resid < 1e-14, "three couplings reproduce all 16 states exactly")
CHECK_CLOSE(sol[0], g_const, 1e-14, "constant term")
CHECK_CLOSE(sol[1], g_pair, 1e-14, "pair coupling")
CHECK_CLOSE(sol[2], g_four, 1e-14, "four-spin coupling")

example("7.20", "Migdal-Kadanoff fixed points")
k1, nu1 = qfd.rg_fixed_point_1d(mk_bond_first, (0.1, 1.0))
k2, nu2 = qfd.rg_fixed_point_1d(mk_decimate_first, (0.1, 2.0))
# independent: the fixed point is repulsive, so iterate the inverse map K = (1/4) arccosh(e^{2K})
kinv = 0.5
for _ in range(200):
    kinv = 0.25 * math.acosh(math.exp(2 * kinv))
print(f"bond moving first:  K* = {k1:.6f} (T_c = {1 / k1:.4f}), nu = {nu1:.4f}; inverse-map iteration {kinv:.6f}")
print(f"decimating first:   K* = {k2:.6f} (T_c = {1 / k2:.4f}), nu = {nu2:.4f}")
print(f"exact (Onsager):    K_c = {KC:.6f} (T_c = {TC:.4f}), nu = 1")
CHECK_CLOSE(k1, kinv, 1e-12, "MK fixed point by inverse iteration")
CHECK_CLOSE(k1, 0.304689, 1e-6, "MK K*")
CHECK_CLOSE(1 / k1, 3.2820, 1e-4, "MK T_c")
CHECK_CLOSE(nu1, 1.3383, 1e-4, "MK nu")
CHECK_CLOSE(1 / k2, 1.6410, 1e-4, "decimate-first T_c")
CHECK(k1 < KC < k2, "the two MK fixed points bracket K_c")

example("7.21", "The two orderings are dual")
x = float(np.real([r for r in np.roots([1, 1, 1, -1]) if abs(r.imag) < 1e-12][0]))
k_closed = -0.5 * math.log(x)
lam_closed = 4 * x / (1 + x * x)
print(f"real root of x^3 + x^2 + x - 1 = 0: x = {x:.10f}; K* = -ln(x)/2 = {k_closed:.10f}")
print(f"R'(K*) = 2 tanh 4K* = 4x/(1 + x^2) = {lam_closed:.7f}; nu = ln2/ln R' = {math.log(2) / math.log(lam_closed):.7f}")
print(f"decimate-first K* = {k2:.10f} = 2 K* = {2 * k_closed:.10f}; its dual {dual_coupling(k1):.10f}")
print("  K      dual(R1(K))     R2(dual(K))")
for K in (0.2, 0.3, 0.44, 0.6):
    lhs = dual_coupling(float(mk_bond_first(K)))
    rhs = float(mk_decimate_first(dual_coupling(K)))
    print(f"  {K:.2f}   {lhs:.10f}    {rhs:.10f}")
    CHECK_CLOSE(lhs, rhs, 1e-11, f"duality conjugates the two MK maps at K = {K}")
CHECK_CLOSE(k1, k_closed, 1e-13, "MK K* from the cubic")
CHECK_CLOSE(k2, 2 * k_closed, 1e-13, "decimate-first K* = 2 K*")
CHECK_CLOSE(dual_coupling(k1), k2, 1e-12, "the fixed points are dual")
CHECK_CLOSE(math.tanh(k2), math.exp(-2 * k1), 1e-12, "tanh K2* = exp(-2 K1*)")
CHECK_CLOSE(math.log(2) / math.log(lam_closed), nu1, 1e-8, "nu closed form vs rg_fixed_point_1d")
CHECK_CLOSE(nu2, nu1, 1e-8, "both orderings give the same nu")

example("7.22", "Deviations grow by R'(K*) per step")
print("  n   K_n (from K* + 1e-6)   delta_n          delta_n / delta_{n-1}")
k = k1 + 1e-6
prev = 1e-6
growth = []
for n in range(1, 7):
    k = float(mk_bond_first(k))
    dlt = k - k1
    growth.append(dlt / prev)
    print(f"  {n}   {k:.10f}           {dlt:.6e}     {dlt / prev:.6f}")
    prev = dlt
CHECK_CLOSE(growth[0], lam_closed, 1e-5, "first growth factor = R'(K*)")
CHECK_CLOSE(2 * math.tanh(4 * k1), lam_closed, 1e-12, "R'(K*) = 2 tanh 4K*")
CHECK_CLOSE(2 ** (1 / nu1), lam_closed, 1e-8, "b^{1/nu} = R'(K*)")

example("7.23", "A two-coupling flow and its critical line")
ev = np.sort(np.linalg.eigvals(np.array([[4 / 3, 1.0], [2 / 3, 0.0]])).real)[::-1]
nu_mk2 = math.log(math.sqrt(2)) / math.log(ev[0])
print(f"fixed point (K*, L*) = (1/3, 1/9) -> {mk_two_coupling(1 / 3, 1 / 9)}")
print(f"stability eigenvalues {ev[0]:.6f}, {ev[1]:.6f}  ((2 +- sqrt10)/3); nu = ln sqrt2 / ln lambda_1 = {nu_mk2:.4f}")
print("  L0     K_c(L0)     (K, L) after 4 steps        after 16 steps")
kcs = {}
for L0 in (0.0, 0.05, 0.1):
    kc = mk_two_coupling_kc(L0)
    kcs[L0] = kc
    K, L = kc, L0
    after = {}
    for n in range(1, 17):
        K, L = mk_two_coupling(K, L)
        after[n] = (K, L)
    print(f"  {L0:.2f}   {kc:.6f}    ({after[4][0]:.6f}, {after[4][1]:.6f})       "
          f"({after[16][0]:.6f}, {after[16][1]:.6f})")
    CHECK(abs(after[16][0] - 1 / 3) < 1e-4 and abs(after[16][1] - 1 / 9) < 1e-4,
          "critical point at L0 = %g flows to the fixed point", L0)
CHECK_CLOSE(mk_two_coupling(1 / 3, 1 / 9)[0], 1 / 3, 1e-15, "fixed point K*")
CHECK_CLOSE(ev[0], (2 + math.sqrt(10)) / 3, 1e-12, "relevant eigenvalue")
CHECK_CLOSE(ev[1], (2 - math.sqrt(10)) / 3, 1e-12, "irrelevant eigenvalue")
CHECK_CLOSE(nu_mk2, 0.6385, 1e-4, "nu of the two-coupling map")
CHECK_CLOSE(kcs[0.0], 0.392092, 1e-6, "K_c at L0 = 0")
print(f"T_c(L0 = 0) = {1 / kcs[0.0]:.4f} against Onsager {TC:.4f}")
CHECK_CLOSE(1 / kcs[0.0], 2.5504, 1e-4, "T_c of the two-coupling map")

# ---------------------------------------------------------------------------
#  7.4  Universality and the epsilon expansion
# ---------------------------------------------------------------------------

example("7.24", "nu from the thermal eigenvalue")
print("  eps    eigenvalues of M at (r*, u*)     1/y_t      1/2 + eps/12")
for e in (0.1, 1.0):
    _, evw = qfd.rg_stability_matrix(lambda gg, e=e: qfd.phi4_beta_epsilon(gg, e), qfd.phi4_wilson_fisher_point(e))
    nu_m = 1 / -evw[0]
    print(f"  {e:.1f}    {evw[0]:.6f}, {evw[1]:.6f}              {nu_m:.6f}   {0.5 + e / 12:.6f}")
    CHECK_CLOSE(evw[0], -(2 - e / 3), 1e-7, f"relevant eigenvalue -(2 - eps/3) at eps = {e}")
    CHECK_CLOSE(evw[1], e, 1e-7, f"irrelevant eigenvalue +eps at eps = {e}")
    CHECK_CLOSE(nu_m, 1 / (2 - e / 3), 1e-7, f"1/y_t at eps = {e}")
e_small = 1e-3
_, evs = qfd.rg_stability_matrix(lambda gg: qfd.phi4_beta_epsilon(gg, e_small), qfd.phi4_wilson_fisher_point(e_small))
slope_nu = (1 / -evs[0] - 0.5) / e_small
print(f"d nu/d eps at eps = 1e-3 from the matrix: {slope_nu:.5f} (1/12 = {1 / 12:.5f})")
CHECK_CLOSE(slope_nu, 1 / 12, 1e-4, "d nu / d eps -> 1/12")
nu_o1 = qfd.epsilon_expansion_exponents(1.0, 1, order=1)[0]
CHECK_CLOSE(nu_o1, 0.5 + 1 / 12, 1e-15, "nu to O(eps) at eps = 1")

example("7.25", "eta from the two-loop anomalous dimension")
print("  eps    u*/(16 pi^2)   gamma_phi(u*)    2 gamma_phi     eps^2/54")
for e in (0.1, 1.0):
    u_star = qfd.phi4_wilson_fisher_point(e)[1]
    gphi = float(qfd.phi4_anomalous_dimension(u_star))
    eta_e = qfd.epsilon_expansion_exponents(e, 1)[1]
    print(f"  {e:.1f}    {u_star / qfd.LOOP_16PI2:.6f}       {gphi:.8f}       {2 * gphi:.8f}      {e**2 / 54:.8f}")
    CHECK_CLOSE(2 * gphi, e**2 / 54, 1e-15, f"eta = 2 gamma_phi(u*) at eps = {e}")
    CHECK_CLOSE(eta_e, e**2 / 54, 1e-15, f"module eta vs eps^2/54 at eps = {e}")
CHECK_CLOSE(gphi, 1 / 108, 1e-15, "gamma_phi(u*) = eps^2/108 at eps = 1")

example("7.26", "O(N) exponents and two exact checks")
print("  N        nu (O(eps))  nu (O(eps^2))   eta")
for N in (-2, 0, 1, 2, 3, 10**6):
    n1 = qfd.epsilon_expansion_exponents(1.0, N, order=1)[0]
    n2, et = qfd.epsilon_expansion_exponents(1.0, N)
    print(f"  {N:<7d}  {n1:.6f}     {n2:.6f}        {et:.6f}")
n2m, etm = qfd.epsilon_expansion_exponents(1.0, -2)
CHECK(n2m == 0.5 and etm == 0.0, "N = -2 is Gaussian: nu = 1/2, eta = 0")
# N -> infinity: nu = 1/(d - 2) = 1/(2 - eps) = 1/2 + eps/4 + eps^2/8 + ...
for e in (0.1, 0.5, 1.0):
    big_n = qfd.epsilon_expansion_exponents(e, 10**8)
    CHECK_CLOSE(big_n[0], 0.5 + e / 4 + e**2 / 8, 1e-7, f"large N matches the series of 1/(2 - eps) at eps = {e}")
    CHECK(big_n[1] < 1e-8, "eta -> 0 at large N")
print(f"N -> infinity: 1/(2 - eps) at eps = 1 is {1 / (2 - 1.0):g}; its series to eps^2: {0.5 + 0.25 + 0.125:g}")
CHECK_CLOSE(qfd.epsilon_expansion_exponents(1.0, 0)[0], 0.591796875, 1e-12, "N = 0 nu")
CHECK_CLOSE(qfd.epsilon_expansion_exponents(1.0, 3)[0], 0.6784373, 1e-7, "N = 3 nu")
CHECK_CLOSE(qfd.epsilon_expansion_exponents(1.0, 3)[1], 5 / 242, 1e-15, "N = 3 eta")

example("7.27", "epsilon = 1 against the three-dimensional Ising model")
nu_1 = qfd.epsilon_expansion_exponents(1.0, 1, order=1)[0]
nu_2, eta_2 = qfd.epsilon_expansion_exponents(1.0, 1)
print(f"eps = 1, N = 1: nu = {nu_1:.6f} (O(eps)), {nu_2:.6f} (O(eps^2)); eta = {eta_2:.6f}")
print(f"3D Ising (Pelissetto-Vicari 2002): nu = {NU_3D}, eta = {ETA_3D}")
print(f"errors: nu {100 * (nu_1 / NU_3D - 1):+.1f}% and {100 * (nu_2 / NU_3D - 1):+.1f}%; "
      f"eta / eta_3D = {eta_2 / ETA_3D:.3f}")
CHECK_CLOSE(nu_2, 0.5 + 1 / 12 + 7 / 162, 1e-15, "nu to O(eps^2) = 1/2 + 1/12 + 7/162")
CHECK_CLOSE(eta_2, 1 / 54, 1e-15, "eta = 1/54")
CHECK_CLOSE(100 * (nu_1 / NU_3D - 1), -7.4, 0.05, "O(eps) nu is 7% low")
CHECK_CLOSE(100 * (nu_2 / NU_3D - 1), -0.6, 0.05, "O(eps^2) nu within 0.6%")
CHECK_CLOSE(eta_2 / ETA_3D, 0.509, 1e-3, "eta is half its value")

example("7.28", "All six exponents at first order in epsilon")
print("  exponent   O(eps), N = 1, eps = 1   3D Ising (from nu, eta)")
first = dict(nu=0.5 + 1 / 12, eta=0.0)
first["gamma"] = 1 + 1 / 6
first["alpha"] = 1 / 6
first["beta"] = 0.5 - 1 / 6
first["delta"] = 3 + 1.0
for name in ("alpha", "beta", "gamma", "delta", "nu", "eta"):
    print(f"  {name:8s}   {first[name]:.4f}                   {sets['3D Ising'][name]:.4f}")
# independent: the same first-order values from the scaling relations applied to nu(eps) at small eps
e = 1e-6
nu_e = 0.5 + e / 12
d_e = 4 - e
alpha_e = 2 - d_e * nu_e
gamma_e = 2 * nu_e
beta_e = (2 - alpha_e - gamma_e) / 2
delta_e = (d_e + 2) / (d_e - 2)
CHECK_CLOSE((alpha_e - 0) / e, first["alpha"], 1e-5, "alpha = eps/6 from hyperscaling")
CHECK_CLOSE((gamma_e - 1) / e, first["gamma"] - 1, 1e-5, "gamma = 1 + eps/6 from Fisher")
CHECK_CLOSE((beta_e - 0.5) / e, first["beta"] - 0.5, 1e-5, "beta = 1/2 - eps/6 from Rushbrooke")
CHECK_CLOSE((delta_e - 3) / e, first["delta"] - 3, 1e-5, "delta = 3 + eps")

example("7.29", "Two truncations of one series")
nu_inv_series = 2 - 1 / 3 - 19 / 162
print(f"nu  = 1/2 + eps/12 + 7 eps^2/162 at eps = 1:          {nu_2:.6f}")
print(f"1/nu = 2 - eps/3 - 19 eps^2/162 at eps = 1, inverted: {1 / nu_inv_series:.6f}")
print(f"spread {1 / nu_inv_series - nu_2:.4f}; 3D Ising {NU_3D}; conformal bootstrap {NU_BOOTSTRAP}")
# the 1/nu series agrees with 1/nu(eps) to O(eps^3): check the remainder scales as eps^3
rem = []
for e in (1e-2, 2e-2, 4e-2):
    nu_e = qfd.epsilon_expansion_exponents(e, 1)[0]
    rem.append(abs(1 / nu_e - (2 - e / 3 - 19 * e**2 / 162)))
p = qfd.log_log_slope(np.array([1e-2, 2e-2, 4e-2]), np.array(rem))
print(f"remainder of the 1/nu series scales as eps^{p:.3f}")
CHECK_CLOSE(p, 3.0, 0.02, "1/nu series correct to O(eps^2)")
CHECK_CLOSE(1 / nu_inv_series, 0.645418, 1e-6, "inverted 1/nu truncation")
CHECK(nu_2 < NU_BOOTSTRAP < 1 / nu_inv_series, "the two truncations bracket the true nu")

example("7.30", "Stability of the Gaussian and Wilson-Fisher points")
print("  eps    point            u*/(16 pi^2)   eigenvalues      relevant directions")
for e in (1.0, -1.0):
    for label, pt in (("Gaussian", np.zeros(2)), ("Wilson-Fisher", qfd.phi4_wilson_fisher_point(e))):
        _, evp = qfd.rg_stability_matrix(lambda gg, e=e: qfd.phi4_beta_epsilon(gg, e), pt)
        nrel = int(np.sum(evp < 0))
        print(f"  {e:+.0f}    {label:15s}  {pt[1] / qfd.LOOP_16PI2:+.6f}      {evp[0]:+.6f}, {evp[1]:+.6f}   {nrel}")
        if label == "Gaussian":
            CHECK_CLOSE(evp[1], -e, 1e-7, f"Gaussian u eigenvalue = -eps at eps = {e}")
            CHECK(nrel == (2 if e > 0 else 1), "Gaussian relevant count at eps = %g", e)
        else:
            CHECK(nrel == (1 if e > 0 else 2), "Wilson-Fisher relevant count at eps = %g", e)
            CHECK_CLOSE(evp[1], e, 1e-7, f"Wilson-Fisher u eigenvalue = +eps at eps = {e}")

# ---------------------------------------------------------------------------
#  Exercise answers (not quoted in the chapter)
# ---------------------------------------------------------------------------

print("\n--- Exercise answers")
# 7.2: kurtosis at lambda = 1000
print(f"ex 7.2: kurtosis at lambda = 1000: {soft[1000][1]:.4f}")
CHECK_CLOSE(soft[1000][1], 1.0122, 1e-4, "ex 7.2 kurtosis")
# 7.5: 2D Ising delta from Widom and from hyperscaling
print(f"ex 7.5: delta = 1 + gamma/beta = {1 + 1.75 / 0.125:g}; (d + 2 - eta)/(d - 2 + eta) = {(4 - 0.25) / 0.25:g}")
CHECK_CLOSE(1 + 1.75 / 0.125, 15, 1e-15, "ex 7.5 Widom delta")
CHECK_CLOSE((4 - 0.25) / 0.25, 15, 1e-15, "ex 7.5 hyperscaling delta")
# 7.6: correlation at r = 100 relative to r = 1 for eta = 1/4 in d = 2
print(f"ex 7.6: G(100)/G(1) = 100^(-1/4) = {100 ** -0.25:.4f}")
CHECK_CLOSE(100 ** -0.25, 0.3162, 1e-4, "ex 7.6")
# 7.4: scaling relations for mean field (d = 4) and 2D Ising
for name, (a, b, gg, nu, d) in {"mean field": (0, 0.5, 1, 0.5, 4), "2D Ising": (0, 0.125, 1.75, 1, 2)}.items():
    CHECK(abs(a + 2 * b + gg - 2) < 1e-15 and abs(2 - a - d * nu) < 1e-15, "ex 7.4 %s", name)
# 7.9: m(2) mean field vs Yang
print(f"ex 7.9: mean field m(2) = {qfd.curie_weiss_magnetization(2.0):.4f}, Yang {float(qfd.onsager_magnetization(2.0)):.4f}, "
      f"mean field 0.99 T_c^MF: {qfd.curie_weiss_magnetization(3.96):.4f}, Yang 0.99 T_c: "
      f"{float(qfd.onsager_magnetization(0.99 * TC)):.4f}")
CHECK_CLOSE(qfd.curie_weiss_magnetization(3.96), 0.1725, 1e-4, "ex 7.9 mean field at 0.99 T_c")
CHECK_CLOSE(float(qfd.onsager_magnetization(0.99 * TC)), 0.6859, 1e-4, "ex 7.9 Yang at 0.99 T_c")
# 7.12: specific-heat jump 3/2
dT = 1e-4
u = lambda T: -2 * qfd.curie_weiss_magnetization(T) ** 2
c_below = (u(4 - dT) - u(4 - 2 * dT)) / dT
print(f"ex 7.12: mean-field C just below T_c = {c_below:.4f} (3/2), 0 above")
CHECK_CLOSE(c_below, 1.5, 1e-3, "ex 7.12 specific-heat jump")
# 7.14: simple cubic
print(f"ex 7.14: simple cubic T_c ratio {6 / TC_SC_MC:.3f}; square {4 / TC:.3f}")
CHECK_CLOSE(6 / TC_SC_MC, 1.330, 1e-3, "ex 7.14 ratio")
CHECK(qfd.curie_weiss_magnetization(5.99, z=6) > 0 and qfd.curie_weiss_magnetization(6.01, z=6) == 0.0,
      "ex 7.14 z = 6 orders below 6")
# 7.15: Ginzburg temperature in d = 3
print(f"ex 7.15: -t_G = {t_ginzburg:.2e}")
# 7.16: xi(K = 2) and decimations
k, n = 2.0, 0
xi0 = float(qfd.ising_chain_xi_closed_form(k))
while qfd.ising_chain_xi_closed_form(k) >= 1:
    k, n = float(qfd.decimate_chain(k)[0]), n + 1
print(f"ex 7.16: xi(K = 2) = {xi0:.3f}; decimations until xi < 1: {n}")
CHECK_CLOSE(xi0, 27.296, 1e-4, "ex 7.16 xi")
CHECK(n == 5 == math.ceil(math.log2(xi0)), "ex 7.16 five decimations")
# 7.18: b = 3 decimation
kb3 = math.atanh(math.tanh(1.0) ** 3)
print(f"ex 7.18: b = 3 from K = 1: K' = {kb3:.6f}; xi ratio (1/3): "
      f"{float(qfd.ising_chain_xi_closed_form(kb3) / qfd.ising_chain_xi_closed_form(1.0)):.6f}")
CHECK_CLOSE(kb3, 0.474396, 1e-6, "ex 7.18 K'")
# 7.22: 3D Migdal-Kadanoff
k3a, nu3a = qfd.rg_fixed_point_1d(lambda kk: 0.5 * np.log(np.cosh(8 * kk)), (0.02, 1.0))
k3b, nu3b = qfd.rg_fixed_point_1d(lambda kk: 2 * np.log(np.cosh(2 * kk)), (0.05, 2.0))
print(f"ex 7.22: 3D MK: T_c = {1 / k3a:.2f} and {1 / k3b:.2f}; nu = {nu3a:.3f}; Monte Carlo T_c = {TC_SC_MC}")
CHECK_CLOSE(k3b, 4 * k3a, 1e-10, "ex 7.22 orderings related by K -> 4K")
CHECK_CLOSE(1 / k3a, 15.32, 1e-3, "ex 7.22 T_c bond-first")
CHECK_CLOSE(1 / k3b, 3.83, 1e-3, "ex 7.22 T_c decimate-first")
CHECK_CLOSE(nu3a, 1.065, 1e-3, "ex 7.22 nu")
CHECK_CLOSE(nu3b, nu3a, 1e-7, "ex 7.22 same nu")
# 7.24: local slope of the critical line at the fixed point
kc_a, kc_b = mk_two_coupling_kc(1 / 9 - 1e-3), mk_two_coupling_kc(1 / 9 + 1e-3)
slope_line = (kc_b - kc_a) / 2e-3
print(f"ex 7.24: K_c(1/9) = {mk_two_coupling_kc(1 / 9):.6f}; dK_c/dL0 = {slope_line:.4f}; -1/lambda_1 = {-1 / ev[0]:.4f}")
CHECK_CLOSE(mk_two_coupling_kc(1 / 9), 1 / 3, 1e-6, "ex 7.24 critical line through the fixed point")
CHECK_CLOSE(slope_line, -1 / ev[0], 2e-3, "ex 7.24 slope of the critical line")
# 7.25: the irrelevant eigenvalue of the two-coupling map
y2 = math.log(abs(ev[1])) / math.log(math.sqrt(2))
print(f"ex 7.25: y_2 = ln|lambda_2| / ln sqrt2 = {y2:.4f}; |lambda_2|^4 = {abs(ev[1]) ** 4:.4f}")
CHECK_CLOSE(y2, -2.7360, 1e-4, "ex 7.25 irrelevant exponent")
CHECK_CLOSE(abs(ev[1]) ** 4, 0.0225, 1e-3, "ex 7.25 deviation after 4 steps")
# 7.27: large N at d = 3
print(f"ex 7.27: large N, eps = 1: series {0.875:g}, exact 1/(d-2) = 1")
# 7.28: O(eps) alpha, beta for general N, checked at N = 2, 3
for N in (1, 2, 3):
    e = 1e-6
    nu_e = qfd.epsilon_expansion_exponents(e, N, order=1)[0]
    alpha_e = 2 - (4 - e) * nu_e
    beta_e = (2 - alpha_e - 2 * nu_e) / 2
    CHECK_CLOSE(alpha_e / e, (4 - N) / (2 * (N + 8)), 1e-5, f"ex 7.28 alpha coefficient N = {N}")
    CHECK_CLOSE((beta_e - 0.5) / e, -3 / (2 * (N + 8)), 1e-5, f"ex 7.28 beta coefficient N = {N}")
# 7.29: N = 2
nu_xy, eta_xy = qfd.epsilon_expansion_exponents(1.0, 2)
print(f"ex 7.29: N = 2: nu = {nu_xy:.4f}, eta = {eta_xy:.4f}; nu vs 0.672: {100 * (nu_xy / NU_XY - 1):+.1f}%")
CHECK_CLOSE(nu_xy, 0.5 + 0.1 + 11 / 200, 1e-15, "ex 7.29 nu")
CHECK_CLOSE(eta_xy, 0.02, 1e-15, "ex 7.29 eta")
CHECK_CLOSE(100 * (nu_xy / NU_XY - 1), -2.5, 0.05, "ex 7.29 2.5% low")
# 7.30: N = 0 self-avoiding walks
nu_saw = qfd.epsilon_expansion_exponents(1.0, 0)[0]
print(f"ex 7.30: N = 0: nu = {nu_saw:.4f} (1/2 + 1/16 + 15/512); Flory 3/5; Monte Carlo 0.5876")
CHECK_CLOSE(nu_saw, 0.5 + 1 / 16 + 15 / 512, 1e-15, "ex 7.30 nu(N = 0)")
# 7.31: N = 3 against Heisenberg
nu_h = qfd.epsilon_expansion_exponents(1.0, 3)[0]
print(f"ex 7.31: N = 3: nu = {nu_h:.4f} vs {NU_HEIS}: {100 * (nu_h / NU_HEIS - 1):+.1f}%")
CHECK_CLOSE(100 * (nu_h / NU_HEIS - 1), -4.6, 0.05, "ex 7.31")

sys.exit(book_finish(7))
