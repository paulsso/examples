"""ch10.py - the worked examples of Chapter 10, The Hydrogen Atom.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form (Bohr levels, Laguerre polynomials, the
cusp-error formula, the hard-sphere shift), a second method (quadrature,
ODE shooting, a uniform-grid solver, a dense QL eigensolver, an orbit
integration) or a CODATA constant from scipy.constants.
Units: atomic units (r in Bohr radii a0, energies in hartree) unless eV, nm
or SI are stated.
"""

import math, sys
from fractions import Fraction
import numpy as np
from scipy import constants as sc
from scipy import integrate, linalg, optimize, special
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qm

COULOMB = lambda r: -1.0 / r
K_E = 1 / (4 * math.pi * sc.epsilon_0)
M_D = sc.physical_constants["deuteron mass"][0]
M_ALPHA = sc.physical_constants["alpha particle mass"][0]
M_MU = sc.physical_constants["muon mass"][0]
R_E = sc.physical_constants["classical electron radius"][0]
EPS = np.finfo(float).eps
SPDF = "spdf"


def u_exact(n, l, r):
    """u_nl(r) = r R_nl(r) from the closed form (Z = 1)."""
    return r * qm.hydrogen_radial_function(n, l, r)


def u_second_derivative(n, l, r, h=1e-4):
    """u'' by a central difference of the closed form (an independent route)."""
    return (u_exact(n, l, r + h) - 2 * u_exact(n, l, r) + u_exact(n, l, r - h)) / h**2


def exact_level(n):
    return -0.5 / n**2


def edlen_1966(vac_nm):
    """Edlen's original 1966 dispersion formula for standard air."""
    s2 = (1e3 / vac_nm) ** 2
    return 1 + 1e-8 * (8342.13 + 2406030 / (130 - s2) + 15997 / (38.9 - s2))


def r_h():
    """Rydberg constant for hydrogen, R_inf/(1 + m_e/m_p), in 1/m."""
    return sc.Rydberg / (1 + sc.m_e / sc.m_p)


def richardson_pair(potential, l, k, r_min=1e-8, shift=-1.0):
    e1, u1, r1, dx1 = qm.radial_levels_log(potential, l, k=k, n=3999, r_min=r_min, shift=shift)
    e2, u2, r2, dx2 = qm.radial_levels_log(potential, l, k=k, n=7999, r_min=r_min, shift=shift)
    return e1, e2, (4 * e2 - e1) / 3, u2, dx1


# ---------------------------------------------------------------------------
# 10.1 Scales and the radial equation
# ---------------------------------------------------------------------------

def ex_10_1():
    example("10.1", "Atomic units from SI constants")
    a0 = sc.hbar**2 / (K_E * sc.m_e * sc.e**2)
    eh = K_E * sc.e**2 / a0 / sc.e
    alpha = K_E * sc.e**2 / (sc.hbar * sc.c)
    v = alpha * sc.c
    t_au = sc.hbar / (eh * sc.e)
    print(f"k_e = 1/(4 pi eps0) = {K_E:.8e} N m^2/C^2")
    print(f"a0  = hbar^2/(k_e m_e e^2) = {a0 * 1e10:.8f} angstrom")
    print(f"E_h = k_e e^2/a0 = {eh:.6f} eV,  R_inf hc = E_h/2 = {eh / 2:.6f} eV")
    print(f"alpha = k_e e^2/(hbar c) = 1/{1 / alpha:.5f}")
    print(f"speed scale alpha c = {v:.7e} m/s,  time unit hbar/E_h = {t_au:.7e} s")
    CHECK_CLOSE(a0, qm.A0, 1e-9 * qm.A0, "a0 from SI vs CODATA Bohr radius")
    CHECK_CLOSE(eh, qm.HARTREE_EV, 1e-8, "E_h from SI vs CODATA hartree")
    CHECK_CLOSE(eh / 2, sc.Rydberg * sc.h * sc.c / sc.eV, 1e-8, "E_h/2 = R_inf h c")
    CHECK_CLOSE(alpha, sc.fine_structure, 1e-11, "alpha from SI vs CODATA")
    CHECK_CLOSE(v, a0 / t_au, 1e-6, "alpha c = a0/(hbar/E_h)")
    CHECK_CLOSE(qm.RYDBERG_EV, 13.605693, 1e-6, "13.605693 eV quoted")
    print(f"1s mean radius 1.5 a0 = {1.5 * a0 * 1e10:.4f} angstrom")
    CHECK_CLOSE(1.5 * a0 * 1e10, 0.7938, 1e-4, "1.5 a0 in angstrom")
    return a0, eh, t_au


def ex_10_2(a0, eh):
    example("10.2", "An uncertainty estimate, and the classical collapse")
    energy = lambda r: sc.hbar**2 / (2 * sc.m_e * r**2) - K_E * sc.e**2 / r
    res = optimize.minimize_scalar(energy, bounds=(1e-12, 1e-9), method="bounded",
                                   options={"xatol": 1e-22})
    print(f"E(r) = hbar^2/(2 m r^2) - k_e e^2/r is least at r = {res.x * 1e10:.6f} angstrom, "
          f"E = {res.fun / sc.e:.6f} eV")
    CHECK_CLOSE(res.x, a0, 1e-6 * a0, "estimate minimum at a0")
    CHECK_CLOSE(res.fun / sc.e, -eh / 2, 1e-6, "estimate minimum energy -E_h/2")
    t_closed = a0**3 / (4 * R_E**2 * sc.c)
    # dr/dt = -(4/3) r_e^2 c / r^2; with r in units of a0 and tau = rate t this is dr/dtau = -1/r^2
    rate = 4 / 3 * R_E**2 * sc.c / a0**3                     # 1/s
    hit = lambda t, y: y[0] - 1e-3
    hit.terminal = True
    sol = integrate.solve_ivp(lambda t, y: [-1 / y[0] ** 2], (0, 1), [1.0],
                              events=hit, rtol=1e-12, atol=1e-14)
    t_num = (sol.t_events[0][0] + 1e-9 / 3) / rate          # plus the last r^3/3 below r = 1e-3
    print(f"classical radiating orbit from a0: falls in t = a0^3/(4 r_e^2 c) = {t_closed:.4e} s "
          f"(integrated: {t_num:.4e} s)")
    CHECK_CLOSE(t_num, t_closed, 1e-6 * t_closed, "collapse time: ODE vs closed form")
    r_e = K_E * sc.e**2 / (sc.m_e * sc.c**2)
    print(f"classical electron radius r_e = k_e e^2/(m_e c^2) = {r_e * 1e15:.4f} fm")
    CHECK_CLOSE(r_e, R_E, 1e-9 * R_E, "r_e from SI vs CODATA")
    CHECK(1.5e-11 < t_closed < 1.6e-11, "collapse time is about 1.6e-11 s")
    return t_closed


def ex_10_3():
    example("10.3", "Effective potentials for l = 1, 2, 3")
    print(" l   r at minimum   V_eff minimum   lowest level (n = l + 1)   level - minimum")
    for l in (1, 2, 3):
        veff = lambda r: l * (l + 1) / (2 * r**2) - 1 / r
        res = optimize.minimize_scalar(veff, bounds=(0.1, 50), method="bounded",
                                       options={"xatol": 1e-10})
        e = exact_level(l + 1)
        print(f" {l}   {res.x:10.6f}    {res.fun:12.8f}    {e:12.8f}               {e - res.fun:+.8f}")
        CHECK_CLOSE(res.x, l * (l + 1), 1e-6, f"l = {l}: minimum at l(l+1)")
        CHECK_CLOSE(res.fun, -1 / (2 * l * (l + 1)), 1e-12, f"l = {l}: depth -1/(2l(l+1))")
        CHECK_CLOSE(e - res.fun, 1 / (2 * l * (l + 1) ** 2), 1e-12, f"l = {l}: gap 1/(2l(l+1)^2)")


def ex_10_4():
    example("10.4", "The ground state by hand")
    h = 1e-4
    print(" kappa   E_L(0.5)     E_L(1)       E_L(2)       E_L(4)      [E_L = (H u)/u for u = r e^{-kappa r}]")
    for kappa in (1.0, 0.8):
        u = lambda r: r * np.exp(-kappa * r)
        vals = []
        for r in (0.5, 1.0, 2.0, 4.0):
            upp = (u(r + h) - 2 * u(r) + u(r - h)) / h**2
            el = (-0.5 * upp - u(r) / r) / u(r)
            vals.append(el)
            CHECK_CLOSE(el, -kappa**2 / 2 + (kappa - 1) / r, 1e-7, f"local energy kappa = {kappa}, r = {r}")
        print(f" {kappa:.1f}   " + "   ".join(f"{v:+.7f}" for v in vals))
    CHECK_CLOSE(vals[0] - vals[3], (0.8 - 1) * (1 / 0.5 - 1 / 4), 1e-7, "kappa = 0.8 local energy varies")


# ---------------------------------------------------------------------------
# 10.2 The spectrum and the wave functions
# ---------------------------------------------------------------------------

def series(n, l):
    """Coefficients of f(r) from c_{k+1} = 2[kappa(k + l + 1) - 1]/((k + 1)(k + 2l + 2)) c_k."""
    kappa = Fraction(1, n)
    c = [Fraction(1)]
    for k in range(n + 1):
        c.append(c[-1] * 2 * (kappa * (k + l + 1) - 1) / ((k + 1) * (k + 2 * l + 2)))
    return c


def ex_10_5():
    example("10.5", "The 3s and 3p polynomials from the recursion")
    for l in (0, 1):
        c = series(3, l)
        print(f"  3{SPDF[l]}: c_0..c_3 = " + ", ".join(str(x) for x in c[:4]))
        # compare with the generalized Laguerre polynomial L_{n-l-1}^{2l+1}(2r/3), scaled to f(0) = 1
        for r in (0.7, 2.0, 5.0, 9.0):
            f_series = sum(float(ck) * r**k for k, ck in enumerate(c))
            lag = special.eval_genlaguerre(3 - l - 1, 2 * l + 1, 2 * r / 3)
            lag0 = special.eval_genlaguerre(3 - l - 1, 2 * l + 1, 0.0)
            CHECK_CLOSE(f_series, lag / lag0, 1e-12, f"3{SPDF[l]}: series = Laguerre at r = {r}")
        CHECK(c[3 - l] == 0, "series terminates after n - l - 1 terms")
    CHECK(series(3, 0)[1] == Fraction(-2, 3) and series(3, 0)[2] == Fraction(2, 27), "3s coefficients")
    CHECK(series(3, 1)[1] == Fraction(-1, 6), "3p coefficient")


def ex_10_6():
    example("10.6", "Shooting either side of E = -1/2")
    print("    E       u(4)          u(8)          u(12)")
    finals = {}
    for e in (-0.51, -0.50, -0.49):
        r0 = 1e-6
        sol = integrate.solve_ivp(lambda r, y: [y[1], 2 * (-1 / r - e) * y[0]], (r0, 12),
                                  [r0 - r0**2, 1 - 2 * r0], rtol=1e-11, atol=1e-14, dense_output=True)
        vals = [float(sol.sol(x)[0]) for x in (4, 8, 12)]
        finals[e] = vals
        print(f"  {e:+.2f}  " + "  ".join(f"{v:+.5e}" for v in vals))
    for i, x in enumerate((4, 8, 12)):
        CHECK_CLOSE(finals[-0.5][i], x * math.exp(-x), 1e-8, f"E = -1/2 gives u = r e^-r at r = {x}")
    CHECK(finals[-0.51][2] > 10 and finals[-0.49][2] < -10, "off-level solutions diverge with opposite signs")
    CHECK(finals[-0.49][0] > 0 > finals[-0.49][1], "E = -0.49 crosses zero between r = 4 and 8")


def ex_10_7():
    example("10.7", "The Bohr levels and their degeneracy")
    print(" n   E_n (hartree)   E_n (eV)      l values   n^2   with spin 2n^2")
    for n in range(1, 6):
        e_ev = float(qm.hydrogen_energy_ev(n))
        deg = sum(2 * l + 1 for l in range(n))
        print(f" {n}   {exact_level(n):+.8f}     {e_ev:+.6f}    0..{n - 1}       {deg:2d}    {2 * deg:2d}")
        CHECK_CLOSE(e_ev, exact_level(n) * qm.HARTREE_EV, 1e-9, f"E_{n} = -1/(2n^2) hartree")
        CHECK(deg == n * n, "degeneracy n^2")
    he = float(qm.hydrogen_energy_ev(1, z=2))
    li = float(qm.hydrogen_energy_ev(1, z=3))
    print(f"He+ (Z = 2): E_1 = {he:.5f} eV;  Li2+ (Z = 3): E_1 = {li:.5f} eV  (infinite nuclear mass)")
    CHECK_CLOSE(he, -4 * qm.HARTREE_EV / 2, 1e-9, "He+ E_1 = -Z^2/2 hartree")
    CHECK_CLOSE(li, -9 * qm.HARTREE_EV / 2, 1e-9, "Li2+ E_1 = -Z^2/2 hartree")


def radial_quad(n, l, power, a=0.0, b=np.inf):
    return integrate.quad(lambda r: qm.hydrogen_radial_function(n, l, r) ** 2 * r**power, a, b, limit=200)[0]


def ex_10_8():
    example("10.8", "Normalization and mean radius by quadrature")
    for n, l in ((1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2)):
        norm = radial_quad(n, l, 2)
        mean_r = radial_quad(n, l, 3)
        closed = qm.hydrogen_mean_radius(n, l)
        print(f"  {n}{SPDF[l]}: norm {norm:.10f}, <r> = {mean_r:.8f} a0 (closed form {closed:g})")
        CHECK_CLOSE(norm, 1.0, 1e-10, f"{n}{SPDF[l]} normalized")
        CHECK_CLOSE(mean_r, (3 * n * n - l * (l + 1)) / 2, 1e-8, f"{n}{SPDF[l]} <r>")


def ex_10_9():
    example("10.9", "Peaks and nodes of the radial densities")
    for n in (1, 2, 3):
        l = n - 1
        res = optimize.minimize_scalar(lambda r: -radial_density(n, l, r), bounds=(0.1, 30),
                                       method="bounded", options={"xatol": 1e-10})
        print(f"  {n}{SPDF[l]}: most probable radius {res.x:.6f} a0 (n^2 = {n * n}), <r> = {qm.hydrogen_mean_radius(n, l):g} a0")
        CHECK_CLOSE(res.x, n * n, 1e-6, f"{n}{SPDF[l]} peak at n^2")
    nodes = {}
    for n, l, brackets in ((2, 0, [(1, 3)]), (3, 0, [(1, 3), (5, 9)]), (3, 1, [(4, 8)])):
        nodes[(n, l)] = [optimize.brentq(lambda r: qm.hydrogen_radial_function(n, l, r), a, b, xtol=1e-14)
                         for a, b in brackets]
        print(f"  {n}{SPDF[l]}: nodes at r = " + ", ".join(f"{x:.7f}" for x in nodes[(n, l)]) + " a0")
    CHECK_CLOSE(nodes[(2, 0)][0], 2.0, 1e-10, "2s node at 2")
    CHECK_CLOSE(nodes[(3, 0)][0], (9 - 3 * math.sqrt(3)) / 2, 1e-10, "3s inner node")
    CHECK_CLOSE(nodes[(3, 0)][1], (9 + 3 * math.sqrt(3)) / 2, 1e-10, "3s outer node")
    CHECK_CLOSE(nodes[(3, 1)][0], 6.0, 1e-10, "3p node at 6")


def radial_density(n, l, r):
    return r**2 * qm.hydrogen_radial_function(n, l, r) ** 2


def kinetic_quad(n, l):
    """<T> = int [u'^2/2 + l(l+1) u^2/(2 r^2)] dr with u' by central differences."""
    h = 1e-6
    up = lambda r: (u_exact(n, l, r + h) - u_exact(n, l, r - h)) / (2 * h)
    f = lambda r: 0.5 * up(r) ** 2 + l * (l + 1) / 2 * qm.hydrogen_radial_function(n, l, r) ** 2
    return integrate.quad(f, 0, np.inf, limit=200)[0]


def ex_10_10():
    example("10.10", "The virial theorem: <T> = -E, <V> = 2E")
    print(" state   <1/r>         <V>           <T>          E_n")
    for n, l in ((1, 0), (2, 0), (2, 1), (3, 2)):
        inv_r = radial_quad(n, l, 1)
        t = kinetic_quad(n, l)
        e = exact_level(n)
        print(f"  {n}{SPDF[l]}    {inv_r:.8f}   {-inv_r:+.8f}   {t:.8f}   {e:+.8f}")
        CHECK_CLOSE(inv_r, 1 / n**2, 1e-10, f"{n}{SPDF[l]}: <1/r> = 1/n^2")
        CHECK_CLOSE(t, -e, 1e-8, f"{n}{SPDF[l]}: <T> = -E")
        CHECK_CLOSE(t - inv_r, e, 1e-8, f"{n}{SPDF[l]}: <T> + <V> = E")


def kepler_precession(beta, orbits=6):
    """Aphelion angles of the orbit in V = -1/r - beta/r^2 from r = (1, 0), v = (0, 0.8)."""
    def rhs(t, y):
        x, yy, vx, vy = y
        r = math.hypot(x, yy)
        f = -1 / r**3 - 2 * beta / r**4
        return [vx, vy, f * x, f * yy]
    aph = lambda t, y: y[0] * y[2] + y[1] * y[3]           # r . v = 0, falling through zero: aphelion
    aph.direction = -1
    sol = integrate.solve_ivp(rhs, (0, 40), [1.0, 0.0, 0.0, 0.8], method="DOP853", rtol=1e-12,
                              atol=1e-13, events=aph)
    ys = sol.y_events[0][:orbits]
    ang = np.unwrap(np.arctan2(ys[:, 1], ys[:, 0]))
    big_l = 0.8
    lenz = [(y[3] * big_l - y[0] / math.hypot(y[0], y[1]), -y[2] * big_l - y[1] / math.hypot(y[0], y[1])) for y in ys]
    return np.diff(ang), lenz


def ex_10_11():
    example("10.11", "A 1/r^2 perturbation: orbits precess, levels split")
    beta = 0.05
    big_l = 0.8
    for b in (0.0, beta):
        steps, lenz = kepler_precession(b)
        mean_step = float(np.mean(steps))
        z = lambda x: x if abs(x) >= 5e-5 else 0.0                # no "-0.0000"
        print(f"  classical, beta = {b:.2f}: aphelion advance {z(mean_step) if b else abs(mean_step):+.6f} rad/orbit, "
              f"A ({z(lenz[0][0]):+.4f}, {z(lenz[0][1]):+.4f}) -> ({z(lenz[-1][0]):+.4f}, {z(lenz[-1][1]):+.4f})")
        if b == 0.0:
            CHECK(abs(mean_step) < 1e-8, "pure Coulomb orbit closes")
            CHECK_CLOSE(math.hypot(*lenz[-1]), math.sqrt(1 + 2 * (0.32 - 1) * big_l**2), 1e-8, "|A| = eccentricity")
            CHECK_CLOSE(lenz[-1][0], lenz[0][0], 1e-8, "A conserved")
        else:
            gamma = math.sqrt(1 - 2 * b / big_l**2)
            pred = 2 * math.pi * (1 / gamma - 1)
            print(f"      predicted 2 pi (1/gamma - 1) = {pred:.6f} rad = {math.degrees(pred):.2f} deg")
            CHECK_CLOSE(mean_step, pred, 1e-7, "precession per orbit")
    print("  quantum, beta = 0.05 (log grid + Richardson) vs closed form:")
    for l, k in ((1, 2), (2, 1)):
        _, _, rich, _, _ = richardson_pair(lambda r: -1 / r - beta / r**2, l, k)
        lp = (-1 + math.sqrt((2 * l + 1) ** 2 - 8 * beta)) / 2
        for i in range(k):
            n = l + 1 + i
            closed = -0.5 / (i + lp + 1) ** 2
            print(f"    {n}{SPDF[l]}: {rich[i]:+.8f}  closed form {closed:+.8f}  (Coulomb {exact_level(n):+.8f})")
            CHECK_CLOSE(rich[i], closed, 1e-10, f"{n}{SPDF[l]} with 1/r^2 term")
    CHECK(True, "")


def ex_10_12():
    example("10.12", "A lithium-like model potential")
    b = 0.5
    pot = lambda r: -(1 + 2 * np.exp(-r / b)) / r
    print("  V(r) = -[1 + 2 exp(-r/b)]/r, b = 0.5 a0: Z = 3 at the nucleus, 1 far away")
    levels = {}
    for l, k in ((0, 3), (1, 2), (2, 1)):
        _, _, rich, _, _ = richardson_pair(pot, l, k, shift=-5.0)
        for i in range(k):
            levels[(l + 1 + i, l)] = rich[i]
    # a second method: the uniform-grid solver at two spacings, Richardson-extrapolated
    def uniform(l, k):
        e1 = qm.radial_levels_uniform(pot, l, 60.0, 11999, k=k)[0]
        e2 = qm.radial_levels_uniform(pot, l, 60.0, 23999, k=k)[0]
        return (4 * e2 - e1) / 3
    second = {}
    for l, k in ((0, 3), (1, 2), (2, 1)):
        for i, e in enumerate(uniform(l, k)):
            second[(l + 1 + i, l)] = e
    print("  state   model (hartree)   uniform grid    hydrogen")
    for key in ((1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2)):
        n, l = key
        print(f"   {n}{SPDF[l]}    {levels[key]:+.6f}         {second[key]:+.6f}       {exact_level(n):+.6f}")
        CHECK_CLOSE(levels[key], second[key], 2e-6, f"model {n}{SPDF[l]}: log vs uniform grid")
    dev = max(abs(levels[k] - second[k]) for k in levels)
    print(f"  largest difference between the two solvers: {dev:.1e} hartree")
    CHECK(dev < 2e-6, "solvers agree to 2e-6")
    CHECK(levels[(2, 0)] < levels[(2, 1)] and levels[(3, 0)] < levels[(3, 1)] < levels[(3, 2)], "s < p < d")
    CHECK(abs(levels[(3, 2)] - exact_level(3)) < 2e-4, "3d nearly hydrogenic")
    de = levels[(2, 1)] - levels[(2, 0)]
    lam = sc.h * sc.c / (de * qm.HARTREE_EV * sc.e) * 1e9
    print(f"  2p -> 2s: {de:.6f} hartree = {de * qm.HARTREE_EV:.4f} eV, wavelength {lam:.1f} nm")
    CHECK_CLOSE(lam, 45.56335253 / de, 1e-4, "lambda = 45.5634 nm/(Delta E in hartree)")
    return levels


# ---------------------------------------------------------------------------
# 10.3 Reduced mass and spectral lines
# ---------------------------------------------------------------------------

def ex_10_13():
    example("10.13", "Hydrogen's reduced mass")
    f_h = qm.reduced_mass_factor(qm.M_P)
    f_d = qm.reduced_mass_factor(M_D)
    e_inf = float(qm.hydrogen_energy_ev(1))
    e_h = float(qm.hydrogen_energy_ev(1, nuclear_mass=qm.M_P))
    e_d = float(qm.hydrogen_energy_ev(1, nuclear_mass=M_D))
    print(f"m_p/m_e = {sc.m_p / sc.m_e:.2f};  infinite mass: E_1 = {e_inf:.6f} eV")
    CHECK_CLOSE(sc.m_p / sc.m_e, sc.physical_constants["proton-electron mass ratio"][0], 1e-9, "m_p/m_e")
    print(f"hydrogen:  mu/m_e = {f_h:.9f}, E_1 = {e_h:.6f} eV (shift {e_h - e_inf:+.6f} eV)")
    print(f"deuterium: mu/m_e = {f_d:.9f}, E_1 = {e_d:.6f} eV (shift {e_d - e_inf:+.6f} eV)")
    CHECK_CLOSE(f_h, sc.m_p / (sc.m_p + sc.m_e), 1e-15, "mu/m_e for H")
    CHECK_CLOSE(f_d, M_D / (M_D + sc.m_e), 1e-15, "mu/m_e for D")
    CHECK_CLOSE(e_h, -sc.Rydberg * sc.h * sc.c / sc.eV * sc.m_p / (sc.m_p + sc.m_e), 1e-8, "H E_1")
    CHECK_CLOSE(e_h - e_inf, 13.605693 * sc.m_e / (sc.m_p + sc.m_e), 1e-9, "shift = R hc m_e/(m_p + m_e)")
    CHECK_CLOSE(e_h - e_inf, 0.007406, 5e-7, "7.4 meV")


def ex_10_14():
    example("10.14", "H-alpha of hydrogen and deuterium")
    lh = qm.hydrogen_line_nm(2, 3)
    ld = qm.hydrogen_line_nm(2, 3, nuclear_mass=M_D)
    print(f"vacuum: H {lh:.3f} nm, D {ld:.3f} nm, separation {lh - ld:.4f} nm")
    first = lh * (sc.m_e / sc.m_p - sc.m_e / M_D)
    print(f"first-order estimate lambda (m_e/m_p - m_e/m_d) = {first:.4f} nm")
    print(f"standard air: H {lh / qm.air_refractive_index(lh):.3f} nm, D {ld / qm.air_refractive_index(ld):.3f} nm")
    CHECK_CLOSE(ld / lh, (1 + sc.m_e / M_D) / (1 + sc.m_e / sc.m_p), 1e-14, "lambda_D/lambda_H = mass ratio")
    CHECK_CLOSE(lh - ld, first, 2e-4, "first-order isotope shift")


def ex_10_15():
    example("10.15", "Lines and series limits from the Rydberg formula")
    print(f"  R_inf = E_h/(2hc) = {qm.HARTREE_EV * sc.e / (2 * sc.h * sc.c):.10e} 1/m")
    CHECK_CLOSE(qm.HARTREE_EV * sc.e / (2 * sc.h * sc.c), sc.Rydberg, 1e-9, "R_inf")
    for name, lo, up in (("Lyman alpha", 1, 2), ("Balmer H-alpha", 2, 3), ("Balmer H-beta", 2, 4)):
        lam = qm.hydrogen_line_nm(lo, up)
        ref = 1e9 / (r_h() * (1 / lo**2 - 1 / up**2))
        print(f"  {name:15s} {up}->{lo}: vacuum {lam:.3f} nm   (R_H formula {ref:.3f} nm)")
        CHECK_CLOSE(lam, ref, 1e-8, f"{name} vs R_H formula")
    for name, lo in (("Lyman", 1), ("Balmer", 2), ("Paschen", 3)):
        lam = qm.hydrogen_line_nm(lo, 1e9)
        print(f"  {name:8s} series limit (n -> infinity): {lam:.3f} nm = {lo * lo} / R_H")
        CHECK_CLOSE(lam, 1e9 * lo**2 / r_h(), 1e-6, f"{name} limit")


def ex_10_16():
    example("10.16", "The Balmer series in standard air")
    print("  line    vacuum (nm)   air (nm)    n - 1")
    for up in range(3, 9):
        vac = qm.hydrogen_line_nm(2, up)
        n_air = qm.air_refractive_index(vac)
        print(f"  {up}->2   {vac:9.3f}     {vac / n_air:9.3f}   {n_air - 1:.4e}")
        CHECK_CLOSE(vac / n_air, vac / edlen_1966(vac), 1e-4, f"{up}->2 air wavelength vs Edlen 1966")
    lim = qm.hydrogen_line_nm(2, 1e9)
    print(f"  limit   {lim:9.3f}     {lim / qm.air_refractive_index(lim):9.3f}")
    lam = qm.hydrogen_line_nm(2, 3)
    CHECK_CLOSE(lam / qm.air_refractive_index(lam), 656.288, 5e-4, "H-alpha air 656.288")
    CHECK_CLOSE(qm.air_refractive_index(lam) - 1, 2.7625e-4, 1e-8, "n - 1 at H-alpha")
    lya = qm.hydrogen_line_nm(1, 2)
    try:
        qm.air_refractive_index(lya)
        refused = False
    except ValueError:
        refused = True
    print(f"  Lyman alpha {lya:.3f} nm: air_refractive_index raises ValueError: {refused}")
    CHECK(refused, "Lyman alpha refused")


def dirac_level(n, j):
    return -0.5 / n**2 * (1 + qm.ALPHA**2 / n**2 * (n / (j + 0.5) - 0.75))


def ex_10_17():
    example("10.17", "The size of fine structure")
    split = dirac_level(2, 1.5) - dirac_level(2, 0.5)
    ev = split * qm.HARTREE_EV
    ghz = ev * sc.e / sc.h / 1e9
    gap = exact_level(3) - exact_level(2)
    print(f"n = 2: E(2p3/2) - E(2p1/2) = {split:.5e} hartree = {ev:.4e} eV = {ghz:.3f} GHz")
    print(f"       alpha^2/32 = {qm.ALPHA**2 / 32:.5e} hartree; ratio to the n = 2 -> 3 gap: {split / gap:.2e}")
    shift1 = (dirac_level(1, 0.5) - exact_level(1)) * qm.HARTREE_EV
    print(f"1s: Dirac - Bohr = {shift1:.4e} eV (-alpha^2/8 hartree)")
    CHECK_CLOSE(split, qm.ALPHA**2 / 32, 1e-15, "2p splitting alpha^2/32")
    CHECK_CLOSE(shift1, -qm.ALPHA**2 / 8 * qm.HARTREE_EV, 1e-12, "1s shift -alpha^2/8")
    CHECK(2.3e-5 < split / gap < 2.5e-5, "fine structure ~2.4e-5 of the gap")


# ---------------------------------------------------------------------------
# 10.4 Computing hydrogen on a grid
# ---------------------------------------------------------------------------

def ex_10_18():
    example("10.18", "Where the logarithmic grid puts its points")
    r, dx = qm.log_grid(4000)
    print(f"n = 4000, r in [1e-8, 200] a0: dx = {dx:.8f}")
    print("  local spacing r dx near r = 1e-8, 1e-3, 1, 40: "
          + ", ".join(f"{x * dx:.3e}" for x in (1e-8, 1e-3, 1.0, 40.0)) + " a0")
    below = int(np.sum(r < 1.0))
    sub = int(np.sum(r < 1e-3))
    print(f"  points below 1 a0: {below} of 4000; below 1e-3 a0: {sub}")
    h_u = 200 / 4001
    print(f"  a uniform grid of 4000 points on [0, 200] has h = {h_u:.4f} and {int(1.0 / h_u)} points below 1 a0")
    p_in = radial_quad(1, 0, 2, 0, 1)
    print(f"  probability that the 1s electron is inside 1 a0: {p_in:.4f}")
    CHECK_CLOSE(p_in, 1 - 5 * math.exp(-2), 1e-10, "P(r < 1) = 1 - 5 e^-2")
    CHECK_CLOSE(dx, math.log(200 / 1e-8) / 4001, 1e-15, "dx = ln(r_max/r_min)/(n + 1)")
    CHECK(abs(below - math.log(1 / 1e-8) / dx) < 1.5, "count below 1 a0 = ln(1/r_min)/dx")
    CHECK(abs(sub - math.log(1e-3 / 1e-8) / dx) < 1.5, "count below 1e-3 a0")
    CHECK_CLOSE(np.max(np.diff(r) / r[:-1]), math.expm1(dx), 1e-12, "constant relative spacing e^dx - 1")


def ex_10_19():
    example("10.19", "Log-grid eigenvectors against r R_nl")
    for l, k in ((0, 2), (1, 1), (2, 1)):
        e, u, r, dx = qm.radial_levels_log(COULOMB, l, k=k, n=4000)
        for i in range(k):
            n = l + 1 + i
            ex = u_exact(n, l, r)
            dev = np.max(np.abs(u[:, i] - ex))
            norm = np.sum(u[:, i] ** 2 * r) * dx
            print(f"  {n}{SPDF[l]}: max |u - r R| = {dev:.1e} (peak {np.max(np.abs(ex)):.4f}), sum u^2 r dx = {norm:.12f}")
            CHECK(dev < 1e-5, "eigenvector matches closed form to 1e-5")
            CHECK_CLOSE(norm, 1.0, 1e-12, "grid normalization")


def ex_10_20():
    example("10.20", "The naive reduction against shift-invert")
    n = 4000
    r, dx = qm.log_grid(n)
    d_a = 1 / dx**2 + 0.25 / 2 - r                     # l = 0, r^2 V = -r
    o_a = np.full(n - 1, -0.5 / dx**2)
    s = 1 / r
    d_m, o_m = d_a * s * s, o_a * s[:-1] * s[1:]       # M = B^(-1/2) A B^(-1/2), still tridiagonal
    norm_m = float(np.max(np.abs(d_m)) + 2 * np.max(np.abs(o_m)))
    print(f"largest entry of M = {np.max(np.abs(d_m)):.2e}, ||M|| ~ {norm_m:.2e} hartree, eps ||M|| ~ {EPS * norm_m:.1e} hartree")
    bis = linalg.eigh_tridiagonal(d_m, o_m, eigvals_only=True, select="i", select_range=(0, 1),
                                  lapack_driver="stebz")
    ql = linalg.eigh_tridiagonal(d_m, o_m, eigvals_only=True, lapack_driver="sterf")[:2]
    si = qm.radial_levels_log(COULOMB, 0, k=2, n=n)[0]
    print("  bisection on M:      1s and 2s both off by more than 1 hartree (garbage)")
    print(f"  QL iteration on M:   1s {ql[0]:+.8f}   2s {ql[1]:+.8f}")
    print(f"  shift-invert (A, B): 1s {si[0]:+.8f}   2s {si[1]:+.8f}")
    CHECK(1e19 < norm_m < 1e21, "norm of M ~ 1e20")
    CHECK(abs(bis[0] + 0.5) > 1.0 and abs(bis[1] + 0.125) > 1.0, "bisection results are garbage")
    CHECK(max(abs(bis[0]), abs(bis[1])) < EPS * norm_m, "bisection error within eps ||M||")
    CHECK_CLOSE(ql[0], si[0], 1e-10, "QL agrees with shift-invert (1s)")
    CHECK_CLOSE(ql[1], si[1], 1e-10, "QL agrees with shift-invert (2s)")
    CHECK_CLOSE(si[0], -0.5, 2e-6, "shift-invert 1s near -1/2")
    CHECK_CLOSE(np.max(np.abs(d_m)), 1 / (dx**2 * r[0] ** 2), 0.01, "largest entry ~ 1/(dx^2 r_min^2)")
    CHECK_CLOSE(norm_m, 2 / (dx**2 * r[0] ** 2), 0.01, "||M|| ~ 2/(dx^2 r_min^2)")


def convergence_table(ls, wall):
    data = {}
    for l in ls:
        k = 4 - l
        e1, e2, rich, u2, dx1 = richardson_pair(COULOMB, l, k)
        data[l] = (e1, e2, rich, u2)
        for i in range(k):
            n = l + 1 + i
            ex = exact_level(n)
            err1, err2 = e1[i] - ex, e2[i] - ex
            line = f"  {n}{SPDF[l]}: dx {err1:+.3e}  dx/2 {err2:+.3e}  ratio {err1 / err2:.3f}"
            if wall:
                w = 2e-8 / n**3
                line += f"  wall removed {(err1 - w) / (err2 - w):.4f}  Richardson {rich[i] - ex:+.3e} (2r_min/n^3 {w:.3e})"
                CHECK_CLOSE((err1 - w) / (err2 - w), 4.0, 0.01, f"{n}s: ratio 4 with wall removed")
                CHECK_CLOSE(rich[i] - ex, w, 1e-11, f"{n}s: Richardson residual = wall shift to 1e-11")
            else:
                line += f"  Richardson {rich[i] - ex:+.1e}"
                CHECK_CLOSE(err1 / err2, 4.0, 0.002, f"{n}{SPDF[l]}: second order")
                CHECK(abs(rich[i] - ex) < 1e-11, f"{n}{SPDF[l]}: Richardson exact to 1e-11")
            print(line)
    return data


def ex_10_21():
    example("10.21", "p, d and f levels at dx and dx/2")
    print(f"  errors E_nl + 1/(2n^2) in hartree, dx = {qm.log_grid(3999)[1]:.5f} and dx/2")
    return convergence_table((1, 2, 3), wall=False)


def ex_10_22():
    example("10.22", "The s levels and the wall at r_min")
    data = convergence_table((0,), wall=True)
    e1 = data[0][0]
    raw = (e1[0] + 0.5) / (data[0][1][0] + 0.5)
    CHECK_CLOSE(raw, 4.287, 2e-3, "raw 1s ratio 4.287")
    return data


def ex_10_23():
    example("10.23", "Moving the wall out")
    ref = {l: richardson_pair(COULOMB, l, 2)[2] for l in (0, 1)}
    out = {}
    for a in (1e-3, 1e-4):
        print(f"  r_min = {a:g}:")
        for l in (0, 1):
            rich = richardson_pair(COULOMB, l, 2, r_min=a)[2]
            for i in range(2):
                n = l + 1 + i
                shift = rich[i] - ref[l][i]
                if l == 0:
                    pred = 2 * a / n**3
                    print(f"    {n}s: shift {shift:.4e}   2 r_min/n^3 = {pred:.4e}   ratio {shift / pred:.4f}")
                    out[(a, n)] = shift / pred
                else:
                    print(f"    {n}p: shift {shift:+.1e}")
                    CHECK(abs(shift) < 1e-10, "p levels do not feel the wall")
    CHECK_CLOSE(out[(1e-3, 1)], 0.984, 1e-3, "1s ratio 0.984 at r_min = 1e-3")
    CHECK_CLOSE(out[(1e-4, 1)], 0.998, 1e-3, "1s ratio 0.998 at r_min = 1e-4")
    fall = abs(1 - out[(1e-3, 1)]) / abs(1 - out[(1e-4, 1)])
    print(f"  1s: relative correction falls {fall:.1f}-fold when r_min falls tenfold")
    CHECK(5 < fall < 10, "correction roughly proportional to r_min")


def ex_10_24(s_data, pdf_data):
    example("10.24", "Nodes and the n^2 degeneracy from the computed levels")
    allu = {0: s_data[0]}
    allu.update(pdf_data)
    levels = []
    for l, (e1, e2, rich, u2) in sorted(allu.items()):
        for i in range(e2.size):
            n = l + 1 + i
            nodes = qm.count_radial_nodes(u2[:, i])
            CHECK(nodes == n - l - 1, f"{n}{SPDF[l]}: nodes = n - l - 1")
            levels.append((e2[i], l, nodes))
    print("  n   levels within 1e-5 of -1/(2n^2)    radial nodes    sum of (2l + 1)")
    for n in range(1, 5):
        found = sorted((l, nd) for e, l, nd in levels if abs(e - exact_level(n)) < 1e-5)
        deg = sum(2 * l + 1 for l, _ in found)
        names = " ".join(f"{n}{SPDF[l]}" for l, _ in found)
        nodes = " ".join(str(nd) for _, nd in found)
        print(f"  {n}   {names:30s}    {nodes:12s}    {deg}")
        CHECK(deg == n * n, f"n = {n}: degeneracy n^2")


def ex_10_25():
    example("10.25", "1s and 2p on a uniform grid at h = 0.02")
    out = {}
    for l, n in ((0, 1), (1, 2)):
        w, _, _, h = qm.radial_levels_uniform(COULOMB, l, 30.0, 1499, k=1)
        err = w[0] - exact_level(n)
        out[n] = err
        print(f"  {n}{SPDF[l]}: E(h) = {w[0]:.8f}, error {err:+.4e}, error/h^2 = {err / h**2:+.5f}")
    print(f"  |1s error| / |2p error| = {abs(out[1] / out[2]):.1f}")
    CHECK_CLOSE(out[1], 0.02**2 / 8, 0.002 * 0.02**2 / 8, "1s error h^2/8")
    CHECK_CLOSE(out[2], -0.02**2 / 384, 0.002 * 0.02**2 / 384, "2p error -h^2/384")
    CHECK_CLOSE(abs(out[1] / out[2]), 48.0, 0.2, "ratio 48")
    e_log = qm.radial_levels_log(COULOMB, 0, k=1, n=4000)[0][0]
    print(f"  log grid, 4000 points: 1s error {e_log + 0.5:+.2e}, {abs(out[1] / (e_log + 0.5)):.0f} times smaller")
    CHECK(abs(e_log + 0.5) < 1e-6, "log grid 1s error below 1e-6")
    CHECK(abs(out[1] / (e_log + 0.5)) > 50, "log grid more than 50 times better")


def u_second_from_equation(n, l, r):
    """u'' = 2[V + l(l+1)/(2r^2) - E] u, with u from the closed form."""
    return 2 * (-1 / r + l * (l + 1) / (2 * r * r) - exact_level(n)) * u_exact(n, l, r)


def cusp_coefficient(n, l):
    upp2 = integrate.quad(lambda r: u_second_from_equation(n, l, r) ** 2, 0, np.inf, limit=400)[0]
    up0 = qm.hydrogen_radial_function(n, l, 0.0) if l == 0 else 0.0     # u'(0) = R(0)
    return upp2, 2 * up0**2, -(upp2 - 2 * up0**2) / 24


def ex_10_26():
    example("10.26", "The cusp error from two integrals")
    print("  state   int (u'')^2 dr   2Z u'(0)^2   predicted error/h^2")
    pred = {}
    for n, l, upp2_exact, closed in ((1, 0, 5.0, 1 / 8), (2, 1, 1 / 16, -1 / 384)):
        upp2, bnd, coeff = cusp_coefficient(n, l)
        pred[n] = coeff
        print(f"   {n}{SPDF[l]}     {upp2:.6f}         {bnd:.6f}     {coeff:+.6f}")
        CHECK_CLOSE(upp2, upp2_exact, 1e-9, f"{n}{SPDF[l]}: int u''^2")
        CHECK_CLOSE(coeff, closed, 1e-10, f"{n}{SPDF[l]}: predicted coefficient")
    print("   h       1s error/h^2   2p error/h^2")
    for h_target in (0.08, 0.04, 0.02, 0.01):
        n = int(round(30.0 / h_target)) - 1
        e1, _, _, h = qm.radial_levels_uniform(COULOMB, 0, 30.0, n, k=1)
        e2 = qm.radial_levels_uniform(COULOMB, 1, 30.0, n, k=1)[0]
        c1, c2 = (e1[0] + 0.5) / h**2, (e2[0] + 0.125) / h**2
        print(f"   {h:.2f}    {c1:+.5f}       {c2:+.6f}")
        CHECK_CLOSE(c1, pred[1], 0.004 * abs(pred[1]), f"1s coefficient at h = {h}")
        CHECK_CLOSE(c2, pred[2], 0.006 * abs(pred[2]), f"2p coefficient at h = {h}")
    e50, _, _, h = qm.radial_levels_uniform(COULOMB, 1, 50.0, 4999, k=1)
    c50 = (e50[0] + 0.125) / h**2
    print(f"   2p with r_max = 50 at h = 0.01: {c50:+.7f}")
    CHECK_CLOSE(c50, -1 / 384, 2e-4 / 384, "2p coefficient with r_max = 50")


def ex_10_27():
    example("10.27", "Reading Kato's cusp off a computed eigenvector")
    print("  d ln R/dr of the log-grid eigenvectors (n = 8000) against the closed form")
    print("  r_min    r        1s grid     1s exact    2s grid     2s exact")
    for r_min in (1e-8, 1e-12):
        e, u, r, dx = qm.radial_levels_log(COULOMB, 0, k=2, n=8000, r_min=r_min)
        big_r = u / r[:, None]
        for x in (1e-3, 1e-2):
            i = int(np.argmin(np.abs(r - x)))
            row = []
            for k, n in enumerate((1, 2)):
                grid = (big_r[i + 1, k] - big_r[i - 1, k]) / (r[i + 1] - r[i - 1]) / big_r[i, k]
                # closed form: 1s: -1;  2s: -1/2 - (1/2)/(1 - r/2)
                exact = -1.0 if n == 1 else -0.5 - 0.5 / (1 - r[i] / 2)
                row += [grid, exact]
                if r_min == 1e-12:
                    CHECK_CLOSE(grid, exact, 1e-4, f"{n}s log-derivative at r = {x} (r_min = 1e-12)")
                else:
                    CHECK_CLOSE(grid - exact, r_min / r[i] ** 2, 0.15 * r_min / r[i] ** 2 + 2e-5,
                                f"{n}s: wall distortion r_min/r^2 at r = {x}")
            print(f"  {r_min:.0e}  {r[i]:.4f}   {row[0]:+.6f}   {row[1]:+.6f}   {row[2]:+.6f}   {row[3]:+.6f}")
    CHECK_CLOSE(-0.5 - 0.5 / (1 - 0.0 / 2), -1.0, 1e-15, "2s: R'(0)/R(0) = -Z")


# ---------------------------------------------------------------------------
# Exercise answers
# ---------------------------------------------------------------------------

def exercise_answers(t_au, levels):
    print("\n--- Exercise answers")
    # 10.1 classical orbit period at a0 with speed alpha c
    period = 2 * math.pi * qm.A0 / (qm.ALPHA * sc.c)
    print(f"  Ex 10.1: orbit period 2 pi a0/(alpha c) = {period:.4e} s = 2 pi hbar/E_h")
    CHECK_CLOSE(period, 2 * math.pi * t_au, 1e-9 * period, "Ex 10.1 period")
    CHECK_CLOSE(period * 1e18, 152.0, 0.01, "Ex 10.1 152 as")
    # 10.2 He+ scales
    print(f"  Ex 10.2: He+ <r>_1s = 0.75 a0 = {0.75 * qm.A0 * 1e10:.4f} angstrom, E_1 = {float(qm.hydrogen_energy_ev(1, z=2)):.3f} eV")
    CHECK_CLOSE(0.75 * qm.A0 * 1e10, 0.3969, 1e-4, "Ex 10.2 He+ <r>")
    # 10.3 the estimate with dp = hbar/(2r)
    res = optimize.minimize_scalar(lambda r: 1 / (8 * r**2) - 1 / r, bounds=(0.01, 10), method="bounded",
                                   options={"xatol": 1e-12})
    print(f"  Ex 10.3: with dp = hbar/(2r): r = {res.x:.6f} a0, E = {res.fun:.6f} hartree = {res.fun * qm.HARTREE_EV:.2f} eV")
    CHECK_CLOSE(res.x, 0.25, 1e-8, "Ex 10.3 r = a0/4")
    CHECK_CLOSE(res.fun, -2.0, 1e-10, "Ex 10.3 E = -2 hartree")
    # 10.5 local energy at kappa = 0.8, r = 1
    print(f"  Ex 10.5: kappa = 0.8, r = 1: E_L = {-0.32 - 0.2:.2f}")
    # 10.6 2p by hand: local energy of r^2 e^{-r/2} with l = 1
    u = lambda r: r**2 * math.exp(-r / 2)
    h = 1e-4
    els = [(-0.5 * (u(r + h) - 2 * u(r) + u(r - h)) / h**2 + (1 / r**2 - 1 / r) * u(r)) / u(r) for r in (0.5, 2.0, 7.0)]
    print(f"  Ex 10.6: local energy of r^2 e^(-r/2), l = 1: " + ", ".join(f"{x:+.6f}" for x in els))
    for x in els:
        CHECK_CLOSE(x, -0.125, 1e-6, "Ex 10.6 2p local energy -1/8")
    # 10.9 Li2+
    li = float(qm.hydrogen_energy_ev(1, z=3))
    lam_li = qm.hydrogen_line_nm(1, 2, z=3, nuclear_mass=None)
    lya_inf = qm.hydrogen_line_nm(1, 2, nuclear_mass=None)
    lya_h = qm.hydrogen_line_nm(1, 2)
    print(f"  Ex 10.9: Li2+ E_1 = {li:.3f} eV, ionization {-li:.3f} eV; 2->1 (infinite mass) {lam_li:.3f} nm"
          f" = {lya_inf:.3f}/9 (Lyman alpha with the H reduced mass {lya_h:.3f} nm, /9 = {lya_h / 9:.3f})")
    CHECK_CLOSE(lam_li, 1e9 / (sc.Rydberg * 9 * 0.75), 1e-9, "Ex 10.9 Li2+ Lyman alpha")
    CHECK_CLOSE(lya_inf / 9, lam_li, 1e-12, "Ex 10.9 Li2+ line = infinite-mass Lyman alpha / 9")
    CHECK_CLOSE(round(lya_inf, 3), 121.502, 1e-9, "Ex 10.9 infinite-mass Lyman alpha 121.502 nm")
    CHECK_CLOSE(round(lya_h / 9, 3), 13.508, 1e-9, "Ex 10.9 121.568/9 = 13.508 nm")
    # 10.10 P(r > 2 a0) in 1s
    p_out = radial_quad(1, 0, 2, 2.0, np.inf)
    print(f"  Ex 10.10: P(r > 2 a0) in 1s = {p_out:.6f}  (13 e^-4 = {13 * math.exp(-4):.6f})")
    CHECK_CLOSE(p_out, 13 * math.exp(-4), 1e-10, "Ex 10.10")
    # 10.11 4f
    mean4f = radial_quad(4, 3, 3)
    peak = optimize.minimize_scalar(lambda r: -radial_density(4, 3, r), bounds=(1, 40), method="bounded",
                                    options={"xatol": 1e-10}).x
    print(f"  Ex 10.11: 4f <r> = {mean4f:.6f}, peak {peak:.6f}")
    CHECK_CLOSE(mean4f, 18.0, 1e-8, "Ex 10.11 <r> 4f")
    CHECK_CLOSE(peak, 16.0, 1e-6, "Ex 10.11 peak 4f")
    # 10.12 penetration
    p2s, p2p = radial_quad(2, 0, 2, 0, 1), radial_quad(2, 1, 2, 0, 1)
    print(f"  Ex 10.12: P(r < 1 a0): 2s {p2s:.5f}, 2p {p2p:.5f}, ratio {p2s / p2p:.2f}")
    CHECK_CLOSE(p2s, 1 - math.exp(-1) * 2.625, 1e-10, "Ex 10.12 2s closed form 1 - (21/8) e^-1")
    CHECK_CLOSE(p2p, 1 - math.exp(-1) * (1 + 1 + 1 / 2 + 1 / 6 + 1 / 24), 1e-10, "Ex 10.12 2p closed form")
    # 10.14 Yukawa
    y3 = qm.radial_levels_log(lambda r: -np.exp(-r / 3) / r, 0, k=2)[0]
    y35 = qm.radial_levels_log(lambda r: -np.exp(-r / 3.5) / r, 0, k=2)[0]
    print(f"  Ex 10.14: Yukawa D = 3: s levels {y3[0]:+.4f}, {y3[1]:+.1e};  D = 3.5: {y35[0]:+.4f}, {y35[1]:+.1e}")
    CHECK(y3[0] < 0 < y3[1], "Ex 10.14 D = 3: one bound s state")
    CHECK(y35[1] < 0, "Ex 10.14 D = 3.5: second s state bound")
    p3 = qm.radial_levels_log(lambda r: -np.exp(-r / 3) / r, 1, k=1)[0]
    CHECK(p3[0] > 0, "Ex 10.14 D = 3: no bound p state")
    # 10.15 model 3d vs hydrogen
    p3d = radial_quad(3, 2, 2, 0, 1)
    print(f"  Ex 10.15: model 3d - hydrogen 3d = {levels[(3, 2)] - exact_level(3):+.2e} hartree; hydrogen 3d P(r < 1) = {p3d:.1e}")
    CHECK_CLOSE(p3d, 6.5e-6, 0.01e-6, "Ex 10.15 3d inside r < 1")
    # 10.16 He+ 2->1 with the alpha-particle mass
    lam_he = qm.hydrogen_line_nm(1, 2, z=2, nuclear_mass=M_ALPHA)
    print(f"  Ex 10.16: He+ 2->1: {lam_he:.4f} nm (Lyman alpha / 4 = {qm.hydrogen_line_nm(1, 2) / 4:.4f} nm)")
    CHECK_CLOSE(lam_he, 1e9 / (4 * sc.Rydberg * 0.75 / (1 + sc.m_e / M_ALPHA)), 1e-9, "Ex 10.16")
    # 10.17 positronium
    e_ps = float(qm.hydrogen_energy_ev(1, nuclear_mass=sc.m_e))
    lam_ps = qm.hydrogen_line_nm(1, 2, nuclear_mass=sc.m_e)
    print(f"  Ex 10.17: positronium E_1 = {e_ps:.4f} eV, 2->1 {lam_ps:.3f} nm")
    CHECK_CLOSE(e_ps, -qm.RYDBERG_EV / 2, 1e-12, "Ex 10.17 E_1")
    CHECK_CLOSE(lam_ps, 2 * qm.hydrogen_line_nm(1, 2, nuclear_mass=None), 1e-9, "Ex 10.17 lambda")
    # 10.18 muonic hydrogen
    f_mu = (M_MU * sc.m_p / (M_MU + sc.m_p)) / sc.m_e
    a_mu = qm.A0 / f_mu * 1e15
    e_mu = -f_mu * qm.RYDBERG_EV
    lam_mu = sc.h * sc.c / (-0.75 * e_mu * sc.e) * 1e9
    print(f"  Ex 10.18: muonic H: mu/m_e = {f_mu:.2f}, radius {a_mu:.1f} fm, E_1 = {e_mu:.1f} eV, 2->1 {lam_mu:.4f} nm ({-0.75 * e_mu / 1e3:.3f} keV)")
    CHECK_CLOSE(f_mu, 185.84, 1e-4, "Ex 10.18 mass ratio")
    CHECK_CLOSE(M_MU / sc.m_e, 206.77, 1e-4, "Ex 10.18 muon is 207 electron masses")
    CHECK_CLOSE(a_mu, 284.7, 2e-4, "Ex 10.18 radius")
    # 10.19 fine structure of H-alpha
    comps = [(0.5, 0.5), (0.5, 1.5), (1.5, 0.5), (1.5, 1.5), (2.5, 1.5)]
    bohr = exact_level(3) - exact_level(2)
    lam = qm.hydrogen_line_nm(2, 3)
    shifts = [lam * (bohr / (dirac_level(3, ju) - dirac_level(2, jl)) - 1) for ju, jl in comps]
    print("  Ex 10.19: H-alpha component shifts (nm): " + ", ".join(f"{s:+.4f}" for s in shifts))
    a2 = qm.ALPHA**2 * lam * 72 / 5
    CHECK_CLOSE(min(shifts), -a2 * (5 / 128 - 1 / 216), 1e-6, "Ex 10.19 3p3/2 -> 2s1/2")
    CHECK_CLOSE(max(shifts), -a2 * (1 / 128 - 1 / 72), 1e-6, "Ex 10.19 3s1/2 -> 2p3/2")
    CHECK(sum(s < 0 for s in shifts) == 4, "Ex 10.19 four of five move shorter")
    # 10.20 He II 468.6
    he = qm.hydrogen_line_nm(3, 4, z=2, nuclear_mass=M_ALPHA)
    print(f"  Ex 10.20: He+ 4->3: vacuum {he:.3f} nm, air {he / qm.air_refractive_index(he):.3f} nm")
    CHECK_CLOSE(he, 1e9 / (4 * sc.Rydberg * (1 / 9 - 1 / 16) / (1 + sc.m_e / M_ALPHA)), 1e-9, "Ex 10.20")
    # 10.21 Pickering 6->4 vs H-alpha
    pk = qm.hydrogen_line_nm(4, 6, z=2, nuclear_mass=M_ALPHA)
    print(f"  Ex 10.21: He+ 6->4 {pk:.3f} nm vs H 3->2 {lam:.3f} nm (vacuum): {lam - pk:.3f} nm apart")
    CHECK_CLOSE(pk / lam, (1 + sc.m_e / M_ALPHA) / (1 + sc.m_e / sc.m_p), 1e-13, "Ex 10.21 ratio")
    # 10.23 shift sigma = 0
    s0 = qm.radial_levels_log(COULOMB, 0, k=4, shift=0.0)[0]
    print("  Ex 10.23: shift = 0 returns " + ", ".join(f"{x:+.5f}" for x in s0))
    CHECK(np.all(np.abs(s0) < 0.01), "Ex 10.23 levels near zero, not 1s")
    # 10.27 dx for 1e-9 on 2p without Richardson
    e1 = qm.radial_levels_log(COULOMB, 1, k=1, n=3999)
    c = (e1[0][0] + 0.125) / e1[3] ** 2
    dx_need = math.sqrt(1e-9 / abs(c))
    n_need = math.log(2e10) / dx_need
    print(f"  Ex 10.27: 2p error = {c:.3e} dx^2 -> dx = {dx_need:.2e}, about {n_need:.0f} points")
    CHECK(60000 < n_need < 66000, "Ex 10.27 about 63,000 points")
    # 10.28 He+ cusp error Z^4 h^2/8
    w, _, _, h = qm.radial_levels_uniform(lambda r: -2.0 / r, 0, 15.0, 749, k=1)
    coeff = (w[0] + 2.0) / h**2
    print(f"  Ex 10.28: He+ 1s at h = {h:.2f}: error/h^2 = {coeff:.4f} (Z^4/8 = 2)")
    CHECK_CLOSE(coeff, 2.0, 0.02, "Ex 10.28 Z^4/8")
    # 10.30 ns coefficients: int u''^2 = (8n - 3)/n^4, error/h^2 = 1/(8 n^4)
    for n in (2, 3, 4):
        upp2, bnd, coeff = cusp_coefficient(n, 0)
        w, _, _, h = qm.radial_levels_uniform(COULOMB, 0, 40.0 * n, 4000 * n - 1, k=n)
        meas = (w[n - 1] - exact_level(n)) / h**2
        print(f"  Ex 10.30: {n}s: int u''^2 = {upp2:.6f} ((8n-3)/n^4 = {(8 * n - 3) / n**4:.6f}), "
              f"2Z u'(0)^2 = {bnd:.6f}, predicted {coeff:.7f} (1/(8n^4) = {1 / (8 * n**4):.7f}), measured {meas:.7f}")
        CHECK_CLOSE(upp2, (8 * n - 3) / n**4, 1e-8, f"Ex 10.30 {n}s int u''^2")
        CHECK_CLOSE(bnd, 8 / n**3, 1e-12, f"Ex 10.30 {n}s boundary term")
        CHECK_CLOSE(meas, 1 / (8 * n**4), 0.003 / (8 * n**4), f"Ex 10.30 {n}s measured")

def main():
    a0, eh, t_au = ex_10_1()
    ex_10_2(a0, eh)
    ex_10_3()
    ex_10_4()
    ex_10_5()
    ex_10_6()
    ex_10_7()
    ex_10_8()
    ex_10_9()
    ex_10_10()
    ex_10_11()
    levels = ex_10_12()
    ex_10_13()
    ex_10_14()
    ex_10_15()
    ex_10_16()
    ex_10_17()
    ex_10_18()
    ex_10_19()
    ex_10_20()
    pdf = ex_10_21()
    s = ex_10_22()
    ex_10_23()
    ex_10_24(s, pdf)
    ex_10_25()
    ex_10_26()
    ex_10_27()
    exercise_answers(t_au, levels)
    return book_finish(10)


if __name__ == "__main__":
    sys.exit(main())
