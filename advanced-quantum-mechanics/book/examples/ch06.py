"""ch06.py - worked examples of Chapter 6, "Scattering Theory in Three
Dimensions".

Every number quoted in book/06-scattering.md is printed here and checked
against an independent value: a closed form, a hand computation, a second
numerical method (Numerov against the closed-form matching, quadrature
against an analytic integral, the Lippmann-Schwinger equation solved as a
linear system against the radial ODE), or a known constant.
Units: hbar = m = 1 with lengths in units of the range, unless MeV and fm
are stated.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import aqm

from scipy import integrate, linalg, optimize, special


# ---------------------------------------------------------------------------
# Helpers the module does not have
# ---------------------------------------------------------------------------
def square_well(k0, radius=1.0):
    """V = -K0^2/2 inside R (hbar = m = 1), the half value on a grid node at R."""
    def v(r):
        inside = np.where(r < radius, -0.5 * k0**2, 0.0)
        return np.where(np.abs(r - radius) < 1e-12, -0.25 * k0**2, inside)
    return v


def yukawa(g, mu=1.0):
    return lambda r: g * np.exp(-mu * r) / np.where(r > 0, r, 1.0)


def l_max_hs(ka):
    """Enough partial waves for the hard sphere: l <= ka + 3 (ka)^(1/3) + 15."""
    return int(ka + 3 * ka ** (1 / 3) + 15)


def legendre_q(l_max, z):
    """Legendre functions of the second kind Q_0..Q_lmax for z > 1, from
    Neumann's integral Q_l(z) = (1/2) int_{-1}^{1} P_l(t)/(z - t) dt (Gauss-Legendre).
    The upward recursion is unstable here: Q_l is its decaying solution."""
    t, w = special.roots_legendre(200)
    ls = np.arange(l_max + 1)
    return 0.5 * special.eval_legendre(ls[:, None], t[None, :]) @ (w / (z - t))


def zero_energy_u(g, r_max=60.0):
    """Zero-energy s-wave solution of u'' = 2V u for V = g e^{-r}/r (hbar = m = mu = 1),
    started as u = r + g r^2, by an adaptive Runge-Kutta integrator (DOP853).
    Returns (u, u') at r_max; outside the range u = c (r - a)."""
    r0 = 1e-6
    rhs = lambda r, y: [y[1], 2 * g * math.exp(-r) / r * y[0]]
    sol = integrate.solve_ivp(rhs, (r0, r_max), [r0 + g * r0**2, 1 + 2 * g * r0],
                              method="DOP853", rtol=1e-12, atol=1e-14)
    return sol.y[0, -1], sol.y[1, -1]


def lowest_radial_level(potential, n, length):
    """Lowest l = 0 level of -u''/2 + V u = E u on (0, length) with u = 0 at
    both ends: second-order finite differences, n interior points."""
    h = length / (n + 1)
    r = h * np.arange(1, n + 1)
    d = potential(r) + 1 / h**2
    e = -0.5 / h**2 * np.ones(n - 1)
    return float(linalg.eigh_tridiagonal(d, e, select="i", select_range=(0, 0), eigvals_only=True)[0])


def swave_lippmann_schwinger(g, k, n=800, r_max=25.0, n_terms=8):
    """The l = 0 Lippmann-Schwinger equation for V = g e^{-r}/r,
    u(r) = sin kr + int G(r, r') 2V(r') u(r') dr', G = -(1/k) sin(k r<) e^{i k r>},
    discretized with the trapezoid rule. Returns the exact T = e^{i delta} sin delta
    from the linear solve, the Born-series partial sums of T, and the spectral
    radius of the kernel."""
    r = np.linspace(0.0, r_max, n + 1)[1:]
    h = r[1] - r[0]
    w = np.full(n, h)
    w[-1] = h / 2
    v = g * np.exp(-r) / r
    kernel = (-(1 / k) * np.sin(k * np.minimum.outer(r, r)) * np.exp(1j * k * np.maximum.outer(r, r))
              * (2 * v * w)[None, :])
    u0 = np.sin(k * r)
    t_of = lambda u: -(1 / k) * np.sum(w * np.sin(k * r) * 2 * v * u)
    t_exact = t_of(linalg.solve(np.eye(n) - kernel, u0))
    partial, sums, un = 0.0, [], u0.copy()
    for _ in range(n_terms):
        partial = partial + t_of(un)
        sums.append(partial)
        un = kernel @ un
    rho = float(np.max(np.abs(linalg.eigvals(kernel))))
    return t_exact, sums, rho


def sig(x, n=8):
    return float(f"{x:.{n}g}")


E2 = aqm.ALPHA * aqm.HBARC_MEV_FM          # e^2 = alpha hbar c, MeV fm
M_ALPHA = 3727.379                         # MeV, alpha-particle mass
M_AU = 196.966570 * 931.494                # MeV, gold-197 (atomic mass in u times u c^2)
HC = aqm.HBARC_MEV_FM


# ===========================================================================
# 6.1 The scattering problem
# ===========================================================================
example("6.1", "An outgoing spherical wave carries constant flux")
f_test = 0.3 - 0.2j                        # any amplitude, hbar = m = 1, k = 2
k = 2.0
print(f"psi_sc = f e^(ikr)/r with f = {f_test.real:.1f}{f_test.imag:+.1f}i, k = {k:g}: (hbar = m = 1)")
print("      r      radial current j_r     r^2 j_r     k|f|^2")
for r in (1.0, 10.0, 100.0):
    eps = 1e-4
    psi = lambda x: f_test * np.exp(1j * k * x) / x
    dpsi = (psi(r + eps) - psi(r - eps)) / (2 * eps)
    jr = float(np.imag(np.conj(psi(r)) * dpsi))   # j = (hbar/m) Im(psi* d psi/dr)
    print(f"  {r:6g}    {jr:.6e}        {r * r * jr:.6f}    {k * abs(f_test)**2:.6f}")
    CHECK_CLOSE(r * r * jr, k * abs(f_test) ** 2, 1e-7, f"r^2 j_r = k|f|^2 at r = {r}")

example("6.2", "The classical hard sphere")
a = 1.0
th = np.linspace(0.3, math.pi - 0.3, 5)
b = lambda t: a * np.cos(t / 2)                     # impact parameter of a ray deflected by t
eps = 1e-6
dbdth = (b(th + eps) - b(th - eps)) / (2 * eps)
dsdo = b(th) / np.sin(th) * np.abs(dbdth)
print("b(theta) = a cos(theta/2); dsigma/dOmega = (b/sin theta)|db/dtheta|, a = 1:")
print("  theta (deg): " + "  ".join(f"{math.degrees(t):6.1f}" for t in th))
print("  dsigma/dOmega: " + "  ".join(f"{x:.4f}" for x in dsdo))
x, wts = special.roots_legendre(64)
s_class = 2 * math.pi * np.sum(wts * 0.25)
print(f"  sigma = int (a^2/4) dOmega = {s_class:.6f} = pi a^2 x {s_class / math.pi:.6f}")
CHECK(np.max(np.abs(dsdo - 0.25)) < 1e-8, "classical hard sphere is isotropic, a^2/4")
CHECK_CLOSE(s_class, math.pi, 1e-12, "classical sigma = pi a^2")

example("6.3", "Reduced mass and centre-of-mass energy")
mu_aau = M_ALPHA * M_AU / (M_ALPHA + M_AU)
e_cm = 5.0 * M_AU / (M_ALPHA + M_AU)
m_n, m_p = 939.56542, 938.27209                     # MeV
mu_np = m_n * m_p / (m_n + m_p)
print(f"alpha (m = {M_ALPHA:.1f} MeV) on gold-197 (M = {M_AU:.1f} MeV):")
print(f"  reduced mass {mu_aau:.1f} MeV = {mu_aau / M_ALPHA:.4f} m_alpha")
print(f"  E_lab = 5 MeV -> E_cm = E_lab M/(m + M) = {e_cm:.4f} MeV")
print(f"neutron on proton: reduced mass {mu_np:.3f} MeV; E_cm = E_lab/2 to {abs(m_p / (m_n + m_p) - 0.5):.1e}")
CHECK_CLOSE(e_cm, 0.5 * mu_aau * (2 * 5.0 / M_ALPHA), 1e-12, "E_cm = mu v^2/2 with the lab velocity")
CHECK_CLOSE(mu_aau / M_ALPHA, 1 / (1 + M_ALPHA / M_AU), 1e-12, "mu/m = 1/(1 + m/M)")
CHECK_CLOSE(e_cm, 4.900, 5e-4, "E_cm = 4.900 MeV")

example("6.4", "The outgoing Green's function")
k = 1.0
gfun = lambda r: -np.exp(1j * k * r) / (4 * np.pi * r)       # (lap + k^2) g = delta^3
print("g(r) = -e^{ikr}/(4 pi r), k = 1:")
for r in (0.5, 2.0, 5.0):
    hh = 1e-3
    u = lambda x: x * gfun(x)                                # (lap + k^2) g = (u'' + k^2 u)/r
    lap = (u(r + hh) - 2 * u(r) + u(r - hh)) / hh**2
    res = abs((lap + k * k * u(r)) / r)
    print(f"  r = {r:3g}:  |(lap + k^2) g| = {res:.1e}   (|g| = {abs(gfun(r)):.4f})")
    CHECK(res < 1e-6 * abs(gfun(r)) + 1e-7, "g solves the Helmholtz equation away from 0 at r = %g", r)
for r in (1e-2, 1e-4):
    flux = 4 * math.pi * r * r * (gfun(r * (1 + 1e-6)) - gfun(r * (1 - 1e-6))) / (2e-6 * r)
    print(f"  r = {r:g}: flux of grad g through the sphere 4 pi r^2 g'(r) = {flux.real:.8f}{flux.imag:+.8f}i")
    CHECK_CLOSE(flux.real, 1.0, 1e-3, f"Gauss: flux of grad g -> 1 at r = {r}")
print("  hbar = m = 1: G0+ = 2g = -(1/2pi) e^{ikr}/r, the -(m/2 pi hbar^2) of the text")

example("6.5", "The far-field approximation")
k = 1.0
print("|r - r'| -> r - r_hat.r' : relative error of e^{ik|r-r'|}/|r-r'|, r' = 1 along z, r along x, k = 1")
print("        r       error       k r'^2/(2r)")
for r in (10.0, 100.0, 1000.0, 10000.0):
    rv = np.array([r, 0.0, 0.0])
    rp = np.array([0.0, 0.0, 1.0])
    d = np.linalg.norm(rv - rp)
    exact = np.exp(1j * k * d) / d
    approx = np.exp(1j * k * r) / r * np.exp(-1j * k * np.dot(rv / r, rp))
    err = abs(exact / approx - 1)
    print(f"  {r:7g}    {err:.4e}    {k / (2 * r):.4e}")
    CHECK_CLOSE(err / (k / (2 * r)), 1.0, 2e-3, f"far-field error = k r'^2/(2r) at r = {r}")

example("6.6", "The Born series as repeated scattering")
print("l = 0 Lippmann-Schwinger equation for V = g e^{-r}/r (trapezoid, 800 points on (0, 25]):")
print("     g     k    spectral radius   T exact (linear solve)   Numerov e^{i d}sin d    relative error of Born sums n = 1, 2, 4, 8")
ls_rows = {}
for g, k in ((-0.1, 1.0), (-1.0, 1.0), (-1.0, 3.0), (-1.0, 0.1)):
    t_ex, sums, rho = swave_lippmann_schwinger(g, k)
    d0 = aqm.radial_phase_shifts(yukawa(g), k, 0, r_max=30.0)[0]
    t_num = np.exp(1j * d0) * np.sin(d0)
    errs = [abs(sums[n - 1] - t_ex) / abs(t_ex) for n in (1, 2, 4, 8)]
    ls_rows[(g, k)] = (t_ex, t_num, rho, errs)
    print(f"  {g:5.1f}  {k:3g}     {rho:.4f}        {t_ex.real:.4f}{t_ex.imag:+.4f}i         "
          f"{t_num.real:.4f}{t_num.imag:+.4f}i      " + "  ".join(f"{e:.1e}" for e in errs))
    CHECK(abs(t_ex - t_num) < 2e-3, "LS linear solve = Numerov phase shift at g = %g, k = %g", g, k)
rho_weak, rho_strong = ls_rows[(-0.1, 1.0)][2], ls_rows[(-1.0, 1.0)][2]
CHECK_CLOSE(rho_strong / rho_weak, 10.0, 1e-9, "spectral radius is linear in g")
CHECK(ls_rows[(-1.0, 0.1)][2] > 1 and ls_rows[(-1.0, 0.1)][3][3] > ls_rows[(-1.0, 0.1)][3][0],
      "g = -1, k = 0.1: radius > 1 and the Born series diverges")
CHECK(ls_rows[(-0.1, 1.0)][3][3] < 1e-8, "g = -0.1: eight Born terms reach 1e-8")
for (g, k), (_, _, rho, errs) in ls_rows.items():
    if rho < 1:
        CHECK_CLOSE((errs[3] / errs[1]) ** (1 / 6), rho, 0.08 * rho, f"Born error falls like rho^n at g = {g}, k = {k}")


# ===========================================================================
# 6.2 The Born approximation
# ===========================================================================
example("6.7", "Born amplitudes by quadrature")
q = np.array([0.0, math.sqrt(2.0), 2.0, 4.0])
fy_num = aqm.born_amplitude(yukawa(-0.1), q)
fy_cf = aqm.yukawa_born_amplitude(q, -0.1, 1.0)
v0g = -0.5
fg_num = aqm.born_amplitude(lambda r: v0g * np.exp(-r**2), q, r_max=12.0, n_points=12000)
fg_cf = -(1 / (2 * math.pi)) * v0g * math.pi**1.5 * np.exp(-q**2 / 4)
print("f_B(q) = -(2m/hbar^2 q) int r V sin(qr) dr  (Simpson) against closed forms, hbar = m = 1:")
print("     q      Yukawa g = -0.1, mu = 1: quad / 2|g|/(1+q^2)      Gaussian V0 = -0.5, b = 1: quad / closed")
for i, qq in enumerate(q):
    print(f"  {qq:6.4f}      {fy_num[i]:.8f}  {fy_cf[i]:.8f}              {fg_num[i]:.8f}  {fg_cf[i]:.8f}")
CHECK(np.max(np.abs(fy_num - fy_cf)) < 1e-9, "Yukawa Born quadrature = -2mg/(mu^2 + q^2)")
CHECK(np.max(np.abs(fg_num - fg_cf)) < 1e-9, "Gaussian Born quadrature = (sqrt(pi)/2)|V0| b^3 e^{-q^2 b^2/4}")

example("6.8", "The form factor of a uniform sphere")
k0 = 1.0
qs = np.array([0.5, 1.0, 2.0, 3.0])
fs_num = aqm.born_amplitude(square_well(k0), qs, r_max=5.0, n_points=50000)
fs_cf = k0**2 * (np.sin(qs) - qs * np.cos(qs)) / qs**3
print("square well K0 R = 1: f_B = K0^2 (sin qR - qR cos qR)/q^3, R = 1:")
print("  q:        " + "  ".join(f"{x:8.4f}" for x in qs))
print("  quad:     " + "  ".join(f"{x:8.6f}" for x in fs_num))
print("  closed:   " + "  ".join(f"{x:8.6f}" for x in fs_cf))
q_zero = optimize.brentq(lambda qq: float(aqm.born_amplitude(square_well(k0), qq, r_max=5.0, n_points=50000)[0]),
                         4.0, 5.0, xtol=1e-12)
print(f"  f_B(0) = K0^2 R^3/3 = {k0**2 / 3:.6f}; first zero of the quadrature at qR = {q_zero:.6f}")
x_tan = optimize.brentq(lambda x: math.tan(x) - x, 4.0, 4.6, xtol=1e-14)
print(f"  root of tan x = x: {x_tan:.6f}; on a nucleus of R = 7 fm the minimum sits at q = {x_tan / 7:.4f} fm^-1")
CHECK(np.max(np.abs(fs_num - fs_cf)) < 1e-9, "square-well Born quadrature = closed form")
CHECK_CLOSE(q_zero, x_tan, 1e-6, "first zero at tan qR = qR")
CHECK_CLOSE(x_tan, 4.493409, 1e-6, "4.493409")

example("6.9", "Yukawa: the Born angular distribution")
g = -0.1
print("V = g e^{-r}/r, g = -0.1, k = mu = 1: q = 2 sin(theta/2), dsigma/dOmega = 4g^2/(1 + q^2)^2")
for deg in (0, 90, 180):
    thr = math.radians(deg)
    qq = 2 * math.sin(thr / 2)
    val = float(aqm.yukawa_born_amplitude(qq, g, 1.0)) ** 2
    print(f"  theta = {deg:3d}:  q^2 = {qq * qq:.4f}   dsigma/dOmega = {val:.6f}")
    CHECK_CLOSE(val, 4 * g * g / (1 + qq * qq) ** 2, 1e-15, f"Born Yukawa at {deg}")
CHECK_CLOSE(float(aqm.yukawa_born_amplitude(0.0, g, 1.0)) ** 2 / float(aqm.yukawa_born_amplitude(2.0, g, 1.0)) ** 2,
            25.0, 1e-12, "forward/backward = (1 + 4k^2/mu^2)^2 = 25")

example("6.10", "Rutherford from Yukawa: 5 MeV alphas on gold")
g_au = 2 * 79 * E2
ruth = float(aqm.rutherford_cross_section(math.pi / 2, g_au, 5.0))
k_fm = math.sqrt(2 * M_ALPHA * 5.0) / HC
print(f"e^2 = alpha hbar c = {E2:.6f} MeV fm; Z1 Z2 e^2 = {g_au:.3f} MeV fm; Z1 Z2 e^2/(4E) = {g_au / 20:.4f} fm")
print(f"k = sqrt(2 m_alpha E)/hbar c = {k_fm:.4f} fm^-1 (lambda = {2 * math.pi / k_fm:.2f} fm)")
print(f"Rutherford at 90 deg: {ruth:.1f} fm^2/sr = {ruth / 100:.3f} b/sr")
for mu_s in (1e-3, 1e-4, 1e-6):
    born = float(aqm.yukawa_born_amplitude(2 * k_fm * math.sin(math.pi / 4), g_au, mu_s,
                                           mass=M_ALPHA, hbar=HC) ** 2)
    print(f"  Yukawa Born, mu = {mu_s:.0e} fm^-1: {born:.4f} fm^2/sr  (ratio to Rutherford {born / ruth:.8f})")
CHECK_CLOSE(born, ruth, 1e-4, "Yukawa Born with mu -> 0 reproduces Rutherford")
CHECK_CLOSE(ruth, (g_au / 20) ** 2 / math.sin(math.pi / 4) ** 4, 1e-12, "(Z1Z2e^2/4E)^2/sin^4 45")
CHECK_CLOSE(ruth, 517.6, 0.05, "517.6 fm^2/sr")
d_min = g_au / 5.0
print(f"head-on distance of closest approach d = Z1 Z2 e^2/E = {d_min:.1f} fm; gold radius 1.2 A^(1/3) = "
      f"{1.2 * 197 ** (1 / 3):.1f} fm")
CHECK_CLOSE(d_min, 45.5, 0.05, "d = 45.5 fm")
CHECK_CLOSE(1.2 * 197 ** (1 / 3), 7.0, 0.05, "R_Au = 7.0 fm")

example("6.11", "Screening and a counting rate")
a0_fm = aqm.A0 * 1e15
a_tf = 0.8853 * a0_fm / 79 ** (1 / 3)
mu_tf = 1 / a_tf
theta_s = mu_tf / k_fm
sig_scr = 16 * math.pi * M_ALPHA**2 * g_au**2 / (HC**4 * mu_tf**2 * (mu_tf**2 + 4 * k_fm**2))
eta = M_ALPHA * g_au / (HC**2 * k_fm)                 # Sommerfeld parameter m g/(hbar^2 k)
born_par = 2 * M_ALPHA * g_au / (HC**2 * mu_tf)       # 2m|g|/(hbar^2 mu)
theta_cl = d_min / a_tf                               # classical deflection at b = a_TF (theta ~ d/b)
print(f"Thomas-Fermi screening length 0.8853 a0 Z^(-1/3) = {a_tf:.0f} fm, mu = {mu_tf:.3e} fm^-1")
print(f"Born: screening acts below theta ~ mu/k = {theta_s:.2e} rad")
print(f"validity: 2m|g|/(hbar^2 mu) = {born_par:.2e};  eta = m g/(hbar^2 k) = {eta:.1f}")
print(f"classical: deflection at b = a_TF is d/a_TF = {theta_cl:.2e} rad = {math.degrees(theta_cl):.2f} deg")
n_au = 19.32 / 196.97 * 6.02214076e23 * 1e6            # atoms per m^3
nt = n_au * 1e-6                                       # 1 micron foil, per m^2
flux_alpha = 1e-9 / (2 * aqm.E_CHARGE)                 # 1 nA of He++, per second
rate = flux_alpha * nt * ruth * 1e-30 * 1e-3           # 1 msr detector at 90 deg
print(f"1 nA of alphas = {flux_alpha:.3e} /s on 1 um of gold (n t = {nt:.3e} m^-2),")
print(f"  1 msr detector at 90 deg: rate = I n t (dsigma/dOmega) dOmega = {rate:.0f} counts/s")
CHECK_CLOSE(a_tf, 0.8853 * 52917.72 / 79 ** (1 / 3), 1e-6, "a_TF from a0 = 52917.72 fm")
# dOmega = (pi/k^2) d(q^2); integrate in u = ln(mu^2 + q^2), where the integrand is smooth
sig_scr_quad = math.pi / k_fm**2 * integrate.quad(
    lambda u: float(aqm.yukawa_born_amplitude(math.sqrt(max(math.exp(u) - mu_tf**2, 0.0)), g_au, mu_tf,
                                              mass=M_ALPHA, hbar=HC)) ** 2 * math.exp(u),
    math.log(mu_tf**2), math.log(mu_tf**2 + 4 * k_fm**2), limit=200, epsabs=0, epsrel=1e-11)[0]
CHECK_CLOSE(sig_scr_quad, sig_scr, 1e-6, "screened sigma by quadrature over angles")
CHECK_CLOSE(eta, g_au / (HC * math.sqrt(2 * 5.0 / M_ALPHA)), 1e-12, "eta = Z1 Z2 e^2/(hbar v)")
CHECK_CLOSE(theta_cl, 2 * eta * theta_s, 1e-12, "d/a_TF = 2 eta mu/k")
CHECK_CLOSE(rate, 1e-9 / (2 * 1.602176634e-19) * (19.32 / 196.97 * 6.02214076e23 * 1e6 * 1e-6) * 5.176e-28 * 1e-3,
            2e-4, "counting rate by hand")

example("6.12", "Born against the exact Yukawa cross section")
print("Yukawa V = g e^{-r}/r (hbar = m = mu = 1), k = 1, l <= 25:")
print("     g     theta   dsigma/dOmega exact   Born     ratio  |  2m|g|/(hbar^2 mu)")
yk_amp = {}
for g in (-0.1, -1.0):
    deltas = aqm.radial_phase_shifts(yukawa(g), 1.0, 25, r_max=30.0)
    amp = (lambda dd: (lambda t: aqm.partial_wave_amplitude(dd, 1.0, t)))(deltas)
    yk_amp[g] = (deltas, amp)
    for deg in (0, 90, 180):
        thr = math.radians(deg)
        exact = abs(amp(thr)) ** 2
        born = float(aqm.yukawa_born_amplitude(2 * math.sin(thr / 2), g, 1.0) ** 2)
        tail = f"  |  {2 * abs(g):.1f}" if deg == 0 else ""
        print(f"  {g:5.1f}   {deg:4d}      {exact:.6f}          {born:.6f}   {exact / born:.3f}{tail}")
    ratios = [abs(amp(math.radians(t))) ** 2 / float(aqm.yukawa_born_amplitude(2 * math.sin(math.radians(t) / 2), g, 1.0)) ** 2
              for t in (0, 90, 180)]
    if g == -0.1:
        CHECK(max(abs(x - 1) for x in ratios) < 0.15, "g = -0.1: Born within 15% at 0, 90, 180")
    else:
        CHECK(ratios[2] > 2 and abs(ratios[0] - 1) < 0.05, "g = -1: forward within 5%, backward off by > 2")
CHECK_CLOSE(abs(yk_amp[-0.1][1](0.0)) ** 2, 0.041556, 1e-6, "0.041556")
CHECK_CLOSE(abs(yk_amp[-1.0][1](math.pi)) ** 2, 0.405995, 1e-6, "0.405995")

example("6.13", "A bound state the Born approximation cannot see")
gc = optimize.brentq(lambda gg: zero_energy_u(gg)[1], -0.9, -0.8, xtol=1e-13)
print(f"zero-energy bound state of g e^(-mu r)/r appears at 2m|g|/(hbar^2 mu) = {2 * abs(gc):.5f}")
levels = [lowest_radial_level(yukawa(-1.0), n, 80.0) for n in (4000, 8000, 16000)]
e_rich = levels[2] + (levels[2] - levels[1]) / 3
print("g = -1: lowest l = 0 level, finite differences on (0, 80): " +
      ", ".join(f"n = {n}: {e:.7f}" for n, e in zip((4000, 8000, 16000), levels)))
print(f"  Richardson: E_b = {e_rich:.6f}, kappa = sqrt(-2E) = {math.sqrt(-2 * e_rich):.4f}")
u_end, up_end = zero_energy_u(-1.0)
a_exact = 60.0 - u_end / up_end
u_end2, up_end2 = zero_energy_u(-0.1)
a_weak = 60.0 - u_end2 / up_end2
d_small = aqm.radial_phase_shifts(yukawa(-1.0), 0.001, 0, r_max=40.0, n_points=20000)[0]
print(f"scattering length a = r - u/u' at zero energy: g = -1: {a_exact:.4f}, g = -0.1: {a_weak:.4f}")
print(f"  Born a_B = 2m g/(hbar^2 mu^2): -2.0 and -0.2;  -tan(delta_0)/k at k = 0.001: {-math.tan(d_small) / 0.001:.4f}")
print(f"  1/a = {1 / a_exact:.4f} against kappa = {math.sqrt(-2 * e_rich):.4f}")
CHECK_CLOSE(2 * abs(gc), 1.67981, 2e-5, "critical Yukawa strength 1.6798")
CHECK(abs(levels[2] - levels[1]) < abs(levels[1] - levels[0]) / 3.5, "FD levels converge at second order")
CHECK(e_rich < 0, "g = -1 binds")
CHECK_CLOSE(-math.tan(d_small) / 0.001, a_exact, 2e-3, "a from the phase shift = a from the zero-energy solution")
CHECK(a_exact > 0 and a_weak < 0, "a > 0 with a bound state, a < 0 without")
CHECK_CLOSE(e_rich, -0.0102858, 2e-6, "E_b")


# ===========================================================================
# 6.3 Partial waves
# ===========================================================================
example("6.14", "The plane wave as a sum of partial waves")
k, r, tt = 1.0, 5.0, 0.7
exact = np.exp(1j * k * r * math.cos(tt))
print(f"e^(ikr cos theta) = sum (2l+1) i^l j_l(kr) P_l(cos theta) at kr = {k * r:g}, theta = {tt}:")
errs = {}
for lm in (2, 5, 8, 12, 20):
    ls = np.arange(lm + 1)
    s = np.sum((2 * ls + 1) * (1j) ** ls * special.spherical_jn(ls, k * r) * special.eval_legendre(ls, math.cos(tt)))
    errs[lm] = abs(s - exact)
    print(f"  l <= {lm:2d}: |sum - exact| = {errs[lm]:.2e}")
CHECK(errs[20] < 1e-11, "Rayleigh expansion converges")
CHECK(errs[5] > 0.1 and errs[12] < 1e-4, "terms with l < kr matter, l >> kr do not")

example("6.15", "Square well: Numerov against the closed forms")
d = aqm.radial_phase_shifts(square_well(1.0), 1.0, 3, r_max=20.0)
kp = math.sqrt(2.0)
d0_cf = float(aqm.square_well_phase_shift(1.0, 1.0))
log_der = kp * special.spherical_jn(1, kp, True) / special.spherical_jn(1, kp)
t1 = ((special.spherical_jn(1, 1.0, True) - log_der * special.spherical_jn(1, 1.0))
      / (special.spherical_yn(1, 1.0, True) - log_der * special.spherical_yn(1, 1.0)))
print(f"square well K0 R = 1, kR = 1, Numerov h = 0.002: delta_0 = {d[0]:.7f}, delta_1 = {d[1]:.7f}")
print(f"  closed forms: delta_0 = {d0_cf:.7f}  (tan(kR + delta) = (k/k') tan k'R),  delta_1 = {math.atan(t1):.7f}")
print(f"  delta_2 = {d[2]:.3e}, delta_3 = {d[3]:.3e}")
CHECK_CLOSE(d[0], d0_cf, 1e-6, "delta_0")
CHECK_CLOSE(d[1], math.atan(t1), 1e-6, "delta_1")
CHECK(abs(d[3]) < abs(d[2]) < abs(d[1]), "phase shifts fall with l")

example("6.16", "How fast Numerov converges")
print("square well K0 R = 1, kR = 1: error of delta_0 against the closed form (r_max = 20)")
print("      h        error          ratio")
prev = None
errs_n = []
for n in (2500, 5000, 10000, 20000):
    err = aqm.radial_phase_shifts(square_well(1.0), 1.0, 0, r_max=20.0, n_points=n)[0] - d0_cf
    errs_n.append(err)
    print(f"  {20 / n:.4f}   {err:.3e}" + (f"      {prev / err:.2f}" if prev else ""))
    prev = err
CHECK(3.6 < errs_n[2] / errs_n[3] < 4.4, "the step at R limits Numerov to second order")
yk_ref = aqm.radial_phase_shifts(yukawa(-1.0), 1.0, 0, r_max=30.0, n_points=60000)[0]
e1 = aqm.radial_phase_shifts(yukawa(-1.0), 1.0, 0, r_max=30.0, n_points=3750)[0] - yk_ref
e2 = aqm.radial_phase_shifts(yukawa(-1.0), 1.0, 0, r_max=30.0, n_points=7500)[0] - yk_ref
print(f"Yukawa g = -1 (no step): h = 0.008 -> 0.004 cuts the error {e1 / e2:.1f}x")
CHECK(6 < e1 / e2 < 10, "a smooth potential converges faster than second order")

example("6.17", "Partial waves of the Yukawa potential")
dw = yk_amp[-0.1][0]
ds = yk_amp[-1.0][0]
print("k = mu = 1: phase shifts and partial cross sections sigma_l = (4 pi/k^2)(2l+1) sin^2 delta_l")
print("   l    g = -0.1: delta_l   sigma_l       g = -1: delta_l   sigma_l     bound 4 pi (2l+1)")
for l in range(6):
    sw_l = 4 * math.pi * (2 * l + 1) * math.sin(dw[l]) ** 2
    ss_l = 4 * math.pi * (2 * l + 1) * math.sin(ds[l]) ** 2
    print(f"  {l:2d}     {dw[l]:.6f}     {sw_l:.6f}         {ds[l]:.6f}      {ss_l:.6f}     {4 * math.pi * (2 * l + 1):.4f}")
s_sum_w = aqm.partial_wave_cross_section(dw, 1.0)
s_sum_s = aqm.partial_wave_cross_section(ds, 1.0)
print(f"  sum over l <= 25: {s_sum_w:.6f} (g = -0.1), {s_sum_s:.6f} (g = -1)")
CHECK(all(abs(ds[l + 1]) < abs(ds[l]) for l in range(10)), "|delta_l| falls with l")
CHECK_CLOSE(s_sum_s, aqm.integrated_cross_section(yk_amp[-1.0][1]), 1e-9, "sum of sigma_l = int |f|^2")
CHECK(4 * math.pi * math.sin(ds[0]) ** 2 / s_sum_s > 0.7, "s wave carries most of sigma at g = -1")

example("6.18", "The optical theorem")
print("     g     sigma = int |f|^2 dOmega   (4 pi/k) Im f(0)   Born sigma 16 pi g^2/(mu^2(mu^2 + 4k^2))")
for g in (-0.1, -1.0):
    amp = yk_amp[g][1]
    s_quad = aqm.integrated_cross_section(amp)
    s_opt = 4 * math.pi * amp(0.0).imag
    s_born = aqm.integrated_cross_section(lambda t: aqm.yukawa_born_amplitude(2 * np.sin(t / 2), g, 1.0))
    print(f"  {g:5.1f}      {s_quad:.6f}               {s_opt:.6f}           {s_born:.6f}")
    CHECK_CLOSE(s_quad, s_opt, 1e-7, f"optical theorem at g = {g}")
    CHECK_CLOSE(s_born, 16 * math.pi * g * g / 5, 1e-9, f"Born sigma at g = {g}")
CHECK_CLOSE(aqm.integrated_cross_section(yk_amp[-0.1][1]), 0.106901, 1e-6, "0.106901")
CHECK_CLOSE(aqm.integrated_cross_section(yk_amp[-1.0][1]), 12.420324, 1e-7, "12.420324")

example("6.19", "Born phase shifts")
g = -0.1
ql = legendre_q(25, 1 + 1 / 2)                    # z = 1 + mu^2/(2k^2)
d_born = -g * ql                                  # -(m g/(hbar^2 k)) Q_l(z), k = mu = 1
print("g = -0.1, k = mu = 1: delta_l^B = -(2mk/hbar^2) int V j_l^2 r^2 dr = -(m g/(hbar^2 k)) Q_l(1 + mu^2/2k^2)")
print("   l    exact delta_l   Born (quadrature)   Born (Q_l)")
for l in range(4):
    quad = -2 * integrate.quad(lambda rr: g * math.exp(-rr) * rr * special.spherical_jn(l, rr) ** 2, 0, 60,
                               limit=200)[0]
    print(f"  {l:2d}    {dw[l]:.6f}       {quad:.6f}            {d_born[l]:.6f}")
    CHECK_CLOSE(quad, d_born[l], 1e-10, f"Born delta_{l}: quadrature = Q_l closed form")
CHECK_CLOSE(d_born[0], 0.1 * 0.5 * math.log(5.0), 1e-14, "delta_0^B = (|g|/2) ln 5")
th_test = np.array([0.0, 1.0, math.pi])
f_from_dl = np.array([np.sum((2 * np.arange(26) + 1) * d_born * special.eval_legendre(np.arange(26), math.cos(t)))
                      for t in th_test])
f_closed = aqm.yukawa_born_amplitude(2 * np.sin(th_test / 2), g, 1.0)
print("  (1/k) sum (2l+1) delta_l^B P_l(cos theta) at theta = 0, 1, pi: " +
      ", ".join(f"{x:.6f}" for x in f_from_dl) + "  (closed f_B: " + ", ".join(f"{x:.6f}" for x in f_closed) + ")")
CHECK(np.max(np.abs(f_from_dl - f_closed)) < 1e-6, "sum of Born phase shifts = f_B")

example("6.20", "The threshold law")
print("square well K0 R = 1 (closed-form matching): delta_0/k and delta_1/k^3 as k -> 0")
print("      kR       delta_0/(kR)     delta_1/(kR)^3")
jn, yn = special.spherical_jn, special.spherical_yn


def sw_delta1(kk, k0):
    kp_ = math.sqrt(kk * kk + k0 * k0)
    t = ((kk * jn(1, kk, True) * jn(1, kp_) - kp_ * jn(1, kk) * jn(1, kp_, True))
         / (kk * yn(1, kk, True) * jn(1, kp_) - kp_ * yn(1, kk) * jn(1, kp_, True)))
    return math.atan(t)


rat0, rat1 = [], []
for kk in (0.4, 0.2, 0.1, 0.01):
    r0_ = float(aqm.square_well_phase_shift(kk, 1.0)) / kk
    r1_ = sw_delta1(kk, 1.0) / kk**3
    rat0.append(r0_)
    rat1.append(r1_)
    print(f"  {kk:6g}     {r0_:.6f}        {r1_:.6f}")
x1 = 1.0                                             # K0 R
lim1 = (1 - x1 / math.tan(x1)) / x1**2 - 1 / 3        # delta_1/(kR)^3 as k -> 0
print(f"  limits: -a/R = {-float(aqm.square_well_scattering_length(1.0)):.6f};  "
      f"(1 - x cot x)/x^2 - 1/3 at x = K0 R = 1: {lim1:.6f}")
CHECK_CLOSE(rat0[-1], -float(aqm.square_well_scattering_length(1.0)), 1e-4, "delta_0/k -> -a")
CHECK_CLOSE(rat1[-1], lim1, 1e-4, "delta_1/k^3 -> p-wave limit")

example("6.21", "Scattering lengths: exact, numerical and Born")
print("square-well scattering length a/R: closed form, -tan(delta_0)/k at kR = 0.001, Born -K0^2 R^2/3")
for k0 in (0.1, 1.0, 1.5):
    a_cf = float(aqm.square_well_scattering_length(k0))
    d0n = aqm.radial_phase_shifts(square_well(k0), 1e-3, 0, r_max=20.0)[0]
    a_num = -math.tan(d0n) / 1e-3
    print(f"  K0 R = {k0:3.1f}:  {a_cf:+.6f}   {a_num:+.6f}   {-k0**2 / 3:+.6f}")
    CHECK_CLOSE(sig(a_num, 6), a_cf, 5e-5 + 1e-5 * abs(a_cf), f"a at K0 R = {k0}")
CHECK_CLOSE(float(aqm.square_well_scattering_length(1.5)), 1 - math.tan(1.5) / 1.5, 1e-14, "closed form")
print(f"  Born at threshold K0 R = pi/2: -pi^2/12 = {-math.pi**2 / 12:.6f}")

example("6.22", "Levinson's theorem")
print("square well: delta_0 followed continuously from kR = 200 down to kR = 0.001 (closed form)")
print("   K0 R    bound s states   delta_0(200)   delta_0(0.001)   delta_0(0.001)/pi")
ks = np.linspace(200.0, 0.001, 400001)
lev = {}
for k0 in (1.0, 1.6, 3.0, 4.4934, 5.0):
    kp_ = np.sqrt(ks**2 + k0**2)
    ph = np.unwrap(np.arctan2(ks * np.sin(kp_), kp_ * np.cos(kp_)) - ks)
    ph -= 2 * math.pi * round(ph[0] / (2 * math.pi))
    n_b = int((k0 + math.pi / 2) // math.pi)                     # s bound states: K0 R > (2n - 1) pi/2
    lev[k0] = (ph[-1], n_b)
    print(f"  {k0:6.4f}        {n_b}            {ph[0]:.4f}         {ph[-1]:.6f}        {ph[-1] / math.pi:.4f}")
    CHECK(abs(ph[-1] / math.pi - n_b) < 0.01, "Levinson: delta_0(0) = n_b pi at K0 R = %g", k0)
    CHECK(abs(math.tan(ph[-1]) - math.tan(float(aqm.square_well_phase_shift(0.001, k0)))) < 1e-9,
          "unwrapped phase agrees with the module mod pi at K0 R = %g", k0)
CHECK_CLOSE(lev[1.6][0], math.pi - math.atan(0.001 * float(aqm.square_well_scattering_length(1.6))), 1e-6,
            "delta_0 = pi - arctan(ka) just past threshold")

example("6.23", "The deuteron and the effective range")
b_d = 2.224566                                                 # MeV
kap = math.sqrt(2 * mu_np * b_d) / HC
r_e = 1.75
a_pred = 1 / (kap - r_e * kap**2 / 2)
print(f"deuteron: B = {b_d} MeV, reduced mass {mu_np:.3f} MeV: kappa = sqrt(2 mu B)/hbar c = {kap:.5f} fm^-1")
print(f"  1/kappa = {1 / kap:.3f} fm against a_t = 5.42 fm")
print(f"  with r_e = {r_e} fm: 1/a = kappa - r_e kappa^2/2 gives a = {a_pred:.3f} fm")
CHECK_CLOSE(kap, 0.23161, 1e-5, "kappa")
CHECK_CLOSE(a_pred, 5.42, 0.01, "effective range reproduces a_t")
# the same correction for the K0 R = 1.6 well (Exercise answer below), from the bound state
a16 = float(aqm.square_well_scattering_length(1.6))
kap16 = optimize.brentq(lambda xx: math.sqrt(1.6**2 - xx**2) / math.tan(math.sqrt(1.6**2 - xx**2)) + xx, 1e-6, 0.5)
re16 = 2 * (kap16 - 1 / a16) / kap16**2
kk = 1e-3
kcot = kk / math.tan(float(aqm.square_well_phase_shift(kk, 1.6)))
kk2 = 2e-2
kcot2 = kk2 / math.tan(float(aqm.square_well_phase_shift(kk2, 1.6)))
re_scatt = 2 * (kcot2 - kcot) / (kk2**2 - kk**2)
print(f"square well K0 R = 1.6: r_e from the bound state {re16:.4f} R, from k cot delta_0 {re_scatt:.4f} R")
CHECK_CLOSE(re16, re_scatt, 0.01, "effective range: bound state = scattering")


# ===========================================================================
# 6.4 The hard sphere
# ===========================================================================
example("6.24", "Hard-sphere phase shifts")
ka = 1.0
dhs = aqm.hard_sphere_phase_shifts(ka, 4)
print("tan delta_l = j_l(ka)/y_l(ka) at ka = 1, and the small-ka law -(ka)^(2l+1)/((2l+1)!!(2l-1)!!)")
dfact = lambda n: 1 if n <= 0 else n * dfact(n - 2)
for l in range(5):
    lead = -ka ** (2 * l + 1) / (dfact(2 * l + 1) * dfact(2 * l - 1))
    print(f"  l = {l}:  delta_l = {dhs[l]:+.6e}   leading term {lead:+.6e}")
CHECK_CLOSE(dhs[0], -1.0, 1e-14, "delta_0 = -ka exactly")
x = 1.0
CHECK_CLOSE(math.tan(dhs[1]), (math.sin(x) / x**2 - math.cos(x) / x) / (-math.cos(x) / x**2 - math.sin(x) / x),
            1e-13, "delta_1 from j_1, y_1 closed forms")
CHECK(all(dhs[l] < 0 for l in range(5)), "hard sphere: all phase shifts negative (repulsive)")

example("6.25", "Four times the geometric cross section")
print("hard sphere at ka = 0.1 and 1: |f|^2/a^2 at 0, 90, 180 degrees (classical a^2/4 = 0.25)")
for ka in (0.1, 1.0):
    dd = aqm.hard_sphere_phase_shifts(ka, l_max_hs(ka))
    vals = [abs(aqm.partial_wave_amplitude(dd, ka, math.radians(t))) ** 2 for t in (0, 90, 180)]
    s = aqm.partial_wave_cross_section(dd, ka) / math.pi
    print(f"  ka = {ka:3g}:  " + "  ".join(f"{v:.4f}" for v in vals) + f"   sigma/(pi a^2) = {s:.6f}")
    if ka == 0.1:
        CHECK(max(vals) / min(vals) < 1.05, "ka = 0.1: isotropic to 5%")
        CHECK_CLOSE(vals[1], math.sin(0.1) ** 2 / 0.01, 1e-3, "|f|^2 = sin^2(ka)/k^2 ~ a^2")
CHECK_CLOSE(aqm.partial_wave_cross_section(aqm.hard_sphere_phase_shifts(0.01, 15), 0.01) / math.pi,
            4 * (1 - 0.01**2 / 3), 1e-7, "ka = 0.01: 4(1 - (ka)^2/3)")

example("6.26", "From 4 pi a^2 to 2 pi a^2")
print("hard sphere: sigma/(pi a^2) = (4/(ka)^2) sum (2l+1) sin^2 delta_l, l <= ka + 3(ka)^(1/3) + 15")
print("      ka      sigma/(pi a^2)   (sigma/(2 pi a^2) - 1)(ka)^(2/3)")
excess = {}
for ka in (0.01, 0.1, 1.0, 10.0, 100.0, 1000.0):
    s = aqm.partial_wave_cross_section(aqm.hard_sphere_phase_shifts(ka, l_max_hs(ka)), ka) / math.pi
    excess[ka] = (s / 2 - 1) * ka ** (2 / 3)
    print(f"  {ka:7g}    {s:.6f}         {excess[ka]:.4f}")
    if ka == 1000.0:
        CHECK_CLOSE(s, 2.0, 0.01, "ka = 1000: 2 pi a^2 within 1%")
CHECK(abs(excess[1000.0] / excess[100.0] - 1) < 0.02, "excess falls like (ka)^(-2/3)")
s_more = aqm.partial_wave_cross_section(aqm.hard_sphere_phase_shifts(1000.0, l_max_hs(1000.0) + 40), 1000.0)
s_base = aqm.partial_wave_cross_section(aqm.hard_sphere_phase_shifts(1000.0, l_max_hs(1000.0)), 1000.0)
CHECK(abs(s_more / s_base - 1) < 1e-12, "the l cutoff is converged at ka = 1000")

example("6.27", "The forward diffraction peak")
print("hard sphere, a = 1: forward amplitude and the first minimum of |f|^2")
print("     ka     Re f(0)     Im f(0)    (ka/2)(sigma/2 pi a^2)   |f(0)|^2/(ka)^2   first min ka*theta")
peak = {}
for ka in (30.0, 100.0):
    dd = aqm.hard_sphere_phase_shifts(ka, l_max_hs(ka))
    f0 = complex(aqm.partial_wave_amplitude(dd, ka, 0.0))
    s = aqm.partial_wave_cross_section(dd, ka)
    tgrid = np.linspace(1.0 / ka, 5.0 / ka, 8001)
    vals = np.abs(aqm.partial_wave_amplitude(dd, ka, tgrid)) ** 2
    i = int(np.argmin(vals))
    res = optimize.minimize_scalar(lambda t: abs(aqm.partial_wave_amplitude(dd, ka, t)) ** 2,
                                   bracket=(tgrid[i - 1], tgrid[i], tgrid[i + 1]), tol=1e-12)
    peak[ka] = res.x * ka
    print(f"  {ka:5g}   {f0.real:8.4f}   {f0.imag:8.4f}        {ka * s / (4 * math.pi):8.4f}"
          f"              {abs(f0)**2 / ka**2:.4f}           {res.x * ka:.4f}")
    CHECK_CLOSE(f0.imag, ka * s / (4 * math.pi), 1e-9, f"optical theorem at ka = {ka}")
j11 = special.jn_zeros(1, 1)[0]
print(f"  black disk (Fraunhofer): |f(0)|^2 = (ka)^2/4 a^2, first zero at ka*theta = j_1,1 = {j11:.4f}")
CHECK(abs(peak[100.0] / j11 - 1) < abs(peak[30.0] / j11 - 1) < 0.06, "first minimum approaches 3.8317/ka")
CHECK(abs(peak[100.0] / j11 - 1) < 0.03, "within 3% at ka = 100")

example("6.28", "What a detector counts")
ka = 100.0
dd = aqm.hard_sphere_phase_shifts(ka, l_max_hs(ka))
xg, wg = special.roots_legendre(600)
print(f"ka = {ka:g}: cross section outside a forward cone theta < theta_d, in units of pi a^2")
print("   ka*theta_d    counted     black disk + reflection: 1 + J0^2 + J1^2 - (1 - cos theta_d)/2")
counted = {}
for xd in (2.0, 5.0, 10.0, 20.0):
    td = xd / ka
    c = math.cos(td)
    xs = (xg + 1) / 2 * (c + 1) - 1
    ws = wg * (c + 1) / 2
    s = 2 * math.pi * np.sum(ws * np.abs(aqm.partial_wave_amplitude(dd, ka, np.arccos(xs))) ** 2) / math.pi
    model = 1 + special.j0(xd) ** 2 + special.j1(xd) ** 2 - (1 - c) / 2
    counted[xd] = s
    print(f"     {xd:5g}        {s:.4f}       {model:.4f}")
    CHECK(abs(s - model) < 0.05, "counted sigma = Fraunhofer model within 0.05 at ka theta_d = %g", xd)
CHECK(counted[2.0] > counted[5.0] > counted[10.0] > counted[20.0] > 1.0, "counted sigma falls toward pi a^2")


# ===========================================================================
# Exercise answers
# ===========================================================================
print("\n--- Exercise answers")
# 6.2: Rutherford from the classical orbit, b = (d/2) cot(theta/2)
dd_ = 2.0
bb = lambda t: dd_ / 2 / math.tan(t / 2)
t0 = 1.0
dbd = (bb(t0 + 1e-6) - bb(t0 - 1e-6)) / 2e-6
cl = bb(t0) / math.sin(t0) * abs(dbd)
print(f"  6.2 classical Coulomb orbit, d = 2, theta = 1: (b/sin)|db/dtheta| = {cl:.6f}, (d/4)^2/sin^4(1/2) = "
      f"{(dd_ / 4) ** 2 / math.sin(0.5) ** 4:.6f}")
CHECK_CLOSE(cl, (dd_ / 4) ** 2 / math.sin(0.5) ** 4, 1e-6, "6.2 classical Rutherford")
# 6.3: neutron of 1 MeV on a proton and on carbon-12
m_c12 = 12 * 931.49410242                                # MeV, atomic mass of 12C (12 u)
print(f"  6.3 E_cm for 1 MeV neutrons: on p {1.0 * m_p / (m_n + m_p):.4f} MeV, on 12C {m_c12 / (m_n + m_c12):.4f} MeV (12/13 = {12 / 13:.4f})")
CHECK_CLOSE(m_c12 / (m_n + m_c12), 0.9225, 1e-4, "6.3 n-12C")
CHECK_CLOSE(1.0 * m_p / (m_n + m_p), 0.4997, 1e-4, "6.3 n-p")
# 6.5: Fraunhofer condition for a nucleus seen from 10 cm
print(f"  6.5 k R^2/(2r) for k = 1 fm^-1, R = 7 fm, r = 10 cm: {1.0 * 49 / (2 * 1e14):.2e}")
CHECK_CLOSE(49 / 2e14, 2.45e-13, 1e-15, "6.5")
# 6.6: the second Born term relative to the first, g = -0.1 and -1 at k = 1
t_w = ls_rows[(-0.1, 1.0)]
t_s = ls_rows[(-1.0, 1.0)]
print(f"  6.6 relative error of the first Born term (l = 0): g = -0.1: {t_w[3][0]:.3f}, g = -1: {t_s[3][0]:.3f}")
# 6.7 Gaussian: f_B(0) = sqrt(pi)/2 |V0| b^3 m/hbar^2
print(f"  6.7 Gaussian V0 = -0.5, b = 1: f_B(0) = (sqrt(pi)/2)(0.5) = {math.sqrt(math.pi) / 4:.6f}")
CHECK_CLOSE(fg_cf[0], math.sqrt(math.pi) / 4, 1e-14, "6.7")
# 6.10: Yukawa Born total cross section
s2 = 16 * math.pi * 0.01 / 5
print(f"  6.10 g = -0.1, mu = k = 1: sigma_Born = {s2:.5f}")
CHECK_CLOSE(s2, 0.10053, 5e-6, "6.10 sigma_Born = 0.10053")
# 6.11: Geiger-Marsden ratio 15 vs 150 degrees
ratio_gm = math.sin(math.radians(75)) ** 4 / math.sin(math.radians(7.5)) ** 4
print(f"  6.11 dsigma/dOmega(15 deg)/dsigma/dOmega(150 deg) = sin^4 75/sin^4 7.5 = {ratio_gm:.0f}")
CHECK_CLOSE(ratio_gm, float(aqm.rutherford_cross_section(math.radians(15), 1, 1)) /
            float(aqm.rutherford_cross_section(math.radians(150), 1, 1)), 1e-12, "6.11")
# 6.12: closest approach of 7.7 MeV alphas on gold and on aluminium
print(f"  6.12 7.7 MeV alphas, head-on: gold {g_au / 7.7:.1f} fm; aluminium (Z = 13) {2 * 13 * E2 / 7.7:.2f} fm "
      f"vs R_Al + R_alpha = 1.2(27^(1/3) + 4^(1/3)) = {1.2 * (3 + 4 ** (1 / 3)):.2f} fm")
CHECK_CLOSE(g_au / 7.7, 29.5, 0.05, "6.12 gold")
CHECK(2 * 13 * E2 / 7.7 < 1.2 * (3 + 4 ** (1 / 3)), "6.12 aluminium: the alpha reaches the nuclear surface")
# 6.14: Born at higher energy, g = -1, k = 5
d5 = aqm.radial_phase_shifts(yukawa(-1.0), 5.0, 40, r_max=30.0)
ex180 = abs(aqm.partial_wave_amplitude(d5, 5.0, math.pi)) ** 2
ex0 = abs(aqm.partial_wave_amplitude(d5, 5.0, 0.0)) ** 2
bo180 = float(aqm.yukawa_born_amplitude(10.0, -1.0, 1.0)) ** 2
bo0 = float(aqm.yukawa_born_amplitude(0.0, -1.0, 1.0)) ** 2
print(f"  6.14 g = -1, k = 5: exact/Born at 0 deg {ex0 / bo0:.3f}, at 180 deg {ex180 / bo180:.3f}")
CHECK(abs(ex180 / bo180 - 1) < 0.5 and abs(ex0 / bo0 - 1) < 0.1, "6.14 Born improves at higher energy")
# 6.15: partial waves needed at kr = 5
print(f"  6.15 kr = 5: error with l <= 5: {errs[5]:.2f}, l <= 12: {errs[12]:.1e}")
# 6.17: repulsive Yukawa g = +0.1: delta_0 sign
d_rep = aqm.radial_phase_shifts(yukawa(0.1), 1.0, 2, r_max=30.0)
print(f"  6.17 g = +0.1, k = 1: delta_0 = {d_rep[0]:+.6f}, delta_1 = {d_rep[1]:+.6f} (Born -/+ {d_born[0]:.6f}, {d_born[1]:.6f})")
CHECK(d_rep[0] < 0 and d_rep[1] < 0 and abs(d_rep[0] + d_born[0]) < 0.01, "6.17 repulsive: negative phase shifts")
# 6.18: optical theorem at second order (Theory exercise 3)
ratios = []
for g in (-0.1, -0.01):
    dl = aqm.radial_phase_shifts(yukawa(g), 1.0, 20, r_max=30.0)
    im_f0 = aqm.partial_wave_amplitude(dl, 1.0, 0.0).imag
    ratios.append(im_f0 / (16 * math.pi * g**2 / 5 / (4 * math.pi)))
print(f"  6.18 Im f(0) / (k sigma_Born/4 pi): g = -0.1: {ratios[0]:.4f}, g = -0.01: {ratios[1]:.4f}")
CHECK_CLOSE(sig(ratios[1], 4), 1.0, 0.01, "6.18 g = -0.01 ratio = 1 to O(g)")
CHECK(6 < (ratios[0] - 1) / (ratios[1] - 1) < 14, "6.18 deviation shrinks ~10x")
CHECK_CLOSE(sig(ratios[0], 5), 1.0634, 1e-4, "6.18 1.0634")
# 6.19: unitarity bound of the s wave at k = 1 and k = 0.1
print(f"  6.19 s-wave bound 4 pi/k^2: k = 1: {4 * math.pi:.4f}; g = -1 s wave uses {4 * math.pi * math.sin(ds[0])**2:.4f}")
# 6.21: K0 R = 1.6 (Theory exercise 5)
print(f"  6.21 K0 R = 1.6: a = {a16:.3f} R; kappa R = {kap16:.5f} (R/a = {1 / a16:.5f}),"
      f" E_B = {-kap16**2 / 2:.4e} vs -1/(2a^2) = {-1 / (2 * a16**2):.4e}; r_e = {re16:.3f} R")
CHECK_CLOSE(a16, 22.395, 5e-4, "6.21 a = 22.395 R")
CHECK_CLOSE(kap16, 0.04568, 1e-5, "6.21 kappa")
CHECK_CLOSE(-kap16**2 / 2, -1.0432e-3, 1e-7, "6.21 E_B")
# 6.22: n-p (Theory exercise 6)
a_s, a_t = -23.7, 5.42
s_np = math.pi * (3 * a_t**2 + a_s**2) / 100
print(f"  6.22 n-p: sigma = pi(3 a_t^2 + a_s^2) = {s_np:.1f} b (triplet part {3 * math.pi * a_t**2 / 100:.2f} b,"
      f" singlet {math.pi * a_s**2 / 100:.2f} b)")
CHECK_CLOSE(s_np, 20.4, 0.05, "6.22 20.4 b")
CHECK_CLOSE(3 * math.pi * a_t**2 / 100, 2.77, 0.005, "6.22 triplet 2.77 b")
# 6.23: Ramsauer-Townsend well (Theory exercise 7)
root = optimize.brentq(lambda xx: math.tan(xx) - xx, 4.0, 4.6)
d_rt = aqm.radial_phase_shifts(square_well(root), 1e-3, 1, r_max=20.0)
k7 = 1e-3
d0_7 = float(aqm.square_well_phase_shift(k7, root))
d1_7 = sw_delta1(k7, root)
s7 = (math.sin(d0_7) ** 2 + 3 * math.sin(d1_7) ** 2) / k7**2
p_share = 3 * math.sin(d1_7) ** 2 / k7**2 / s7
print(f"  6.23 tan(K0 R) = K0 R at K0 R = {root:.4f}; kR = 0.001: delta_0 = {d0_7:+.3e} (mod pi),"
      f" delta_1 = {d1_7:+.3e}, p-wave share {p_share:.3f}; Numerov |a| = {abs(math.tan(d_rt[0]) / 1e-3):.1e} R")
CHECK_CLOSE(d0_7 / (k7**3 / 6), 1.0, 1e-5, "6.23 delta_0 = (kR)^3/6")
CHECK_CLOSE(d1_7 / (-k7**3 / 3), 1.0, 1e-5, "6.23 delta_1 = -(kR)^3/3")
CHECK_CLOSE(p_share, 12 / 13, 1e-5, "6.23 p share 12/13")
CHECK(abs(math.tan(d_rt[0]) / 1e-3) < 1e-3, "6.23 s wave transparent")
# 6.24: hard sphere ka = 0.1 (Theory exercise 4)
d_hs = aqm.hard_sphere_phase_shifts(0.1, 3)
s_hs = aqm.partial_wave_cross_section(d_hs, 0.1) / math.pi
print(f"  6.24 ka = 0.1: delta_0 = {d_hs[0]:.6f}, delta_1 = {d_hs[1]:.4e} (-(ka)^3/3 = {-1e-3 / 3:.4e}),"
      f" sigma/(pi a^2) = {s_hs:.5f}")
x = 0.1
t1c = (math.sin(x) / x**2 - math.cos(x) / x) / (-math.cos(x) / x**2 - math.sin(x) / x)
CHECK_CLOSE(d_hs[1], math.atan(t1c), 1e-14, "6.24 delta_1 closed form")
CHECK_CLOSE(sig(s_hs, 6), (4 * math.sin(x) ** 2 + 12 * math.sin(math.atan(t1c)) ** 2) / x**2, 2e-5, "6.24 sigma")
# 6.25: repulsive square barrier V0 = kappa0^2/2: a = R[1 - tanh(kappa0 R)/(kappa0 R)]
bar = []
for kz in (1.0, 3.0, 10.0):
    vb = lambda r, kz=kz: np.where(r < 1, 0.5 * kz**2, np.where(np.abs(r - 1) < 1e-12, 0.25 * kz**2, 0.0))
    a_num = -math.tan(aqm.radial_phase_shifts(vb, 1e-3, 0, r_max=20.0)[0]) / 1e-3
    a_cf = 1 - math.tanh(kz) / kz
    bar.append((kz, a_cf, a_num))
    CHECK_CLOSE(a_num, a_cf, 2e-3, f"6.25 barrier a at kappa0 R = {kz}")
print("  6.25 repulsive barrier, a/R = 1 - tanh(x)/x: " + ", ".join(f"x = {kz:g}: {a_cf:.4f} (Numerov {a_num:.4f})"
                                                                   for kz, a_cf, a_num in bar))
# 6.27: the black-disk diffraction cross section, 2 pi a^2 int_0^inf J1(x)^2/x dx = pi a^2
airy = integrate.quad(lambda xx: special.j1(xx) ** 2 / xx, 0, 50.0, limit=400)[0]
airy_cf = 0.5 * (1 - special.j0(50.0) ** 2 - special.j1(50.0) ** 2)
print(f"  6.27 int_0^50 J1(x)^2/x dx = {airy:.6f} = (1 - J0(50)^2 - J1(50)^2)/2 = {airy_cf:.6f} -> 1/2")
CHECK_CLOSE(airy, airy_cf, 1e-10, "6.27 encircled-energy formula")
CHECK(abs(airy - 0.5) < 0.01, "6.27 Airy integral -> 1/2")
# 6.26: width of the peak at ka = 1000 for a = 1 fm... in degrees for 1/(ka)
print(f"  6.26 ka = 1000: first zero at {math.degrees(j11 / 1000):.3f} deg; ka = 100: {math.degrees(j11 / 100):.2f} deg")

# ---------------------------------------------------------------------------
# Checks of the derived numbers the chapter's prose states (nothing printed)
# ---------------------------------------------------------------------------
CHECK(abs(1 - mu_aau / M_ALPHA - 0.02) < 0.002 and abs(1 - e_cm / 5.0 - 0.02) < 0.002, "6.3: 2% corrections")
fl = 4 * math.pi * 0.01**2 * (gfun(0.01 * (1 + 1e-6)) - gfun(0.01 * (1 - 1e-6))) / (2e-8)
CHECK_CLOSE(fl.real - 1, 0.01**2 / 2, 1e-7, "6.4: flux = 1 + (kr)^2/2")
q90 = 2 * k_fm * math.sin(math.pi / 4)
CHECK_CLOSE(q90, 1.38, 0.005, "6.10: q = 1.38 fm^-1 at 90 deg")
CHECK_CLOSE(1 - (1 + 1e-6 / q90**2) ** -2, 1.04e-6, 0.01e-6, "6.10: mu = 1e-3 changes sigma by 1e-6")
CHECK(6 < d_min / (1.2 * 197 ** (1 / 3)) < 7, "6.10: d is six times the nuclear radius")
CHECK_CLOSE(2 * eta, 44.6, 0.05, "6.11: 2 eta = 44.6")
CHECK(4e5 < born_par < 6e5, "6.11: validity parameter ~ half a million")
r_fwd = abs(yk_amp[-1.0][1](0.0)) ** 2 / 4.0
CHECK(abs(r_fwd - 1) < 0.03, "6.12: forward within 3% at g = -1")
CHECK_CLOSE(1 - 0.2 / abs(a_weak), 0.10, 0.005, "6.13: Born a about 10% below exact at g = -0.1")
ratios_l = [dw[l] / dw[l + 1] for l in range(1, 5)]
CHECK(all(2.5 < x < 3.5 for x in ratios_l), "6.17: phase shifts fall ~3 per l")
CHECK_CLOSE(math.sin(ds[0]) ** 2, 0.79, 0.005, "6.17: s wave uses 79% of its bound")
CHECK_CLOSE(4 * math.pi * math.sin(ds[0]) ** 2 / s_sum_s, 0.80, 0.005, "6.17: s wave carries 80% of sigma")
CHECK_CLOSE(1 - 16 * math.pi * 0.01 / 5 / aqm.integrated_cross_section(yk_amp[-0.1][1]), 0.06, 0.005, "6.18: Born 6% low")
CHECK_CLOSE(1 - 16 * math.pi / 5 / aqm.integrated_cross_section(yk_amp[-1.0][1]), 0.19, 0.005, "6.18: Born 19% low")
CHECK_CLOSE(1 - d_born[0] / dw[0], 0.035, 0.001, "6.19: 3.5%")
CHECK_CLOSE(1 - d_born[1] / dw[1], 0.014, 0.001, "6.19: 1.4%")
CHECK_CLOSE(1 - d_born[3] / dw[3], 0.002, 0.001, "6.19: 0.2%")
CHECK_CLOSE(rat1[-1] * 1e-6, 2.5e-8, 0.05e-8, "6.20: p-wave phase 2.5e-8 at kR = 0.01")
CHECK_CLOSE(rat0[-1] * 0.01, 0.0056, 0.00005, "6.20: s-wave phase 0.0056")
a15 = float(aqm.square_well_scattering_length(1.5))
d15 = aqm.radial_phase_shifts(square_well(1.5), 1e-3, 0, r_max=20.0)[0]
CHECK(abs(-math.tan(d15) / 1e-3 / a15 - 1) < 3e-6, "6.21: solver within 3e-6 relative")
CHECK_CLOSE(1 - (1 / 3) / 0.557408, 0.40, 0.005, "6.21: Born 40% off at K0 R = 1")
CHECK_CLOSE(a15 / -0.75, 11.2, 0.05, "6.21: eleven times")
CHECK_CLOSE(1 - (1 / kap) / 5.42, 0.20, 0.005, "6.23: 1/kappa misses a_t by 20%")
CHECK(abs(a_pred / 5.42 - 1) < 0.001, "6.23: within 0.1%")
CHECK(abs(re16 / re_scatt - 1) < 2e-4, "6.23: two routes to r_e agree to 1e-4")
over = [lead / dl for lead, dl in ((-1 / 3, dhs[1]), (-2 / 90, dhs[2]), (-1 / 1575, dhs[3]), (-1 / 99225, dhs[4]))]
CHECK(abs(min(over) - 1.12) < 0.01 and abs(max(over) - 1.55) < 0.01, "6.24: leading term high by 12-55%")
falls = [dhs[l] / dhs[l + 1] for l in range(4)]
CHECK(abs(min(falls) - 4.7) < 0.1 and abs(max(falls) - 60.4) < 0.5, "6.24: fall by 5 to 60 per l")
dd1 = aqm.hard_sphere_phase_shifts(1.0, l_max_hs(1.0))
CHECK_CLOSE(abs(aqm.partial_wave_amplitude(dd1, 1.0, 0.0)) ** 2 / abs(aqm.partial_wave_amplitude(dd1, 1.0, math.pi)) ** 2,
            6.2, 0.05, "6.25: forward/backward factor 6 at ka = 1")
CHECK_CLOSE(2 * excess[100.0] / 100 ** (2 / 3), 0.091, 0.002, "6.28: edge excess 0.09 pi a^2 at ka = 100")
k_n = math.sqrt(2 * 939.0 * 1.0) / HC
CHECK_CLOSE(k_n * 7, 1.5, 0.05, "6.28: 1 MeV neutrons on 7 fm, ka ~ 1.5")
CHECK_CLOSE(2 * math.pi * 1e-3 / 500e-9, 1.26e4, 0.01e4, "6.28: raindrop ka ~ 1e4")
CHECK_CLOSE(math.log(10) / 5, 0.46, 0.005, "6.14: (m|g|/hbar^2 k) ln(2k/mu) = 0.46")
CHECK_CLOSE(math.tan(1.6), -34.23, 0.005, "6.21: tan 1.6 = -34.23")
CHECK_CLOSE(12 * math.sin(d_hs[1]) ** 2 / 0.01, 1.3e-4, 0.05e-4, "6.24: p-wave part 1.3e-4")
CHECK_CLOSE(j11 / 100, 0.0383, 0.00005, "6.26: 0.0383 rad")
CHECK(abs(peak[100.0] / j11 - 0.98) < 0.005, "6.26: exact minimum 2% inside")

sys.exit(book_finish(6))
