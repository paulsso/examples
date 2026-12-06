"""ch07.py - worked examples of Chapter 7, "The WKB Approximation and
Semiclassical Physics".

Every number quoted in book/07-wkb.md is printed here and checked against an
independent value: a closed form, a second numerical method (finite
differences on a grid, direct quadrature, Airy functions from SciPy), or a
known constant. Units: hbar = m = 1 in the model problems; MeV, fm and
seconds for alpha decay; SI where a physical constant appears.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import aqm

from scipy import constants as sc
from scipy import integrate, optimize, special
from scipy.linalg import eigh_tridiagonal


# ---------------------------------------------------------------------------
# Helpers the module does not have
# ---------------------------------------------------------------------------
def sig(x, n=8):
    """x rounded to n significant digits (what the chapter quotes)."""
    return float(f"{x:.{n}g}")


def quartic(x):
    return np.asarray(x, dtype=float) ** 4


def quartic_wkb_closed(n):
    """[pi(n + 1/2)/(2 sqrt2 I)]^(4/3), I = Gamma(1/4)^2/(6 sqrt(2 pi))."""
    i_val = special.gamma(0.25) ** 2 / (6 * math.sqrt(2 * math.pi))
    return (math.pi * (np.asarray(n) + 0.5) / (2 * math.sqrt(2) * i_val)) ** (4 / 3)


def grid_states(potential, length, n_points, k):
    """Lowest k eigenpairs of the FD Hamiltonian that aqm.fd_hamiltonian builds
    on aqm.grid, solved as a tridiagonal matrix (fast); eigenvectors
    normalized so that sum |psi|^2 h = 1, as aqm.eigenstates does."""
    x, h = aqm.grid(n_points, length)
    t = 1 / (2 * h * h)
    e, psi = eigh_tridiagonal(potential(x) + 2 * t, -t * np.ones(n_points - 1),
                              select="i", select_range=(0, k - 1))
    return x, h, e, psi / math.sqrt(h)


def log10_half_life(z_d, a_d, q_mev, r0_fm=1.2):
    """Gamow's model: t1/2 = ln 2 (2R/v) e^(2G), with R = r0 (A_d^(1/3) + 4^(1/3))
    fm, reduced mass from A x 931.494 MeV, nonrelativistic v. log10(t1/2 / s)."""
    mu = 4 * a_d * 931.494 / (4 + a_d)
    radius = r0_fm * (a_d ** (1 / 3) + 4 ** (1 / 3))
    v = sc.c * math.sqrt(2 * q_mev / mu) * 1e15                      # fm/s
    two_g = aqm.gamow_exponent(2, z_d, q_mev, radius, mu)
    return math.log10(math.log(2) * 2 * radius / v) + two_g / math.log(10)


def plain_gauss_action(potential, energy, a, b, n_nodes):
    """(1/hbar) int_a^b p dx by Gauss-Legendre on [a, b] WITHOUT the sine
    substitution (the square-root endpoints spoil its convergence)."""
    u, w = special.roots_legendre(n_nodes)
    x = 0.5 * (a + b) + 0.5 * (b - a) * u
    p = np.sqrt(2 * np.clip(energy - potential(x), 0.0, None))
    return float(np.sum(w * p) * 0.5 * (b - a))


def left_fraction(psi, x, h):
    return float(np.sum(np.abs(psi[x < 0]) ** 2) * h)


# ===========================================================================
# 7.1  The semiclassical wave function
# ===========================================================================
example("7.1", "How well the WKB form solves a ramp")
# V = x (m = F = 1), E = 0: allowed for x < 0, p = sqrt(-2x).
# psi = p^(-1/2) exp(i int p dx); int p dx = -(1/3)(-2x)^(3/2) + const.
def psi_ramp(x):
    p = np.sqrt(-2 * x)
    return p ** -0.5 * np.exp(-1j * (-2 * x) ** 1.5 / 3)


print("  V = x, E = 0 (hbar = m = F = 1): residual eps = (psi'' + p^2 psi)/(p^2 psi)")
print("     x      eps (finite differences)   5/(32|x|^3)    |d lambda-bar/dx|")
for x0 in (-0.5, -1.0, -2.0, -4.0):
    hh = 1e-3
    d2 = (psi_ramp(x0 + hh) - 2 * psi_ramp(x0) + psi_ramp(x0 - hh)) / hh**2
    p2 = -2 * x0
    eps_fd = ((d2 + p2 * psi_ramp(x0)) / (p2 * psi_ramp(x0))).real
    eps_cf = 5 / (32 * abs(x0) ** 3)
    lam_dot = 1 / (-2 * x0) ** 1.5
    print(f"   {x0:5.1f}      {eps_fd:.6f}               {eps_cf:.6f}       {lam_dot:.6f}")
    CHECK_CLOSE(eps_fd, eps_cf, 1e-5, "ramp residual = 5/(32|x|^3)")
    CHECK_CLOSE(eps_cf, 1.25 * lam_dot**2, 1e-14, "eps = (5/4)(d lambda-bar/dx)^2 on a ramp")

example("7.2", "The amplitude as time spent")
# x^4 well; exact states from the FD Hamiltonian on 4000 points of [-4, 4]
xq, hq, eq, psiq = grid_states(quartic, 8.0, 4000, 22)
# classical fraction of time in |x| < b/2: x = b sin(phi), dx/p ∝ dphi/sqrt(1 + sin^2 phi)
f = lambda ph: 1 / math.sqrt(1 + math.sin(ph) ** 2)
frac_cl = integrate.quad(f, 0, math.pi / 6, epsabs=1e-14)[0] / integrate.quad(f, 0, math.pi / 2, epsabs=1e-14)[0]
print("  V = x^4: probability of |x| < b/2 (b = outer turning point at E_n)")
print("     n     E_n (grid)    b          quantum    classical    P(|x| > b)")
for n in (0, 2, 10, 20):
    e_n = eq[n]
    b = e_n ** 0.25
    rho = psiq[:, n] ** 2
    p_in = float(np.sum(rho[np.abs(xq) < b / 2]) * hq)
    p_out = float(np.sum(rho[np.abs(xq) > b]) * hq)
    print(f"    {n:2d}   {e_n:10.5f}   {b:.5f}    {p_in:.5f}    {frac_cl:.5f}      {p_out:.5f}")
    if n == 20:
        CHECK(abs(p_in - frac_cl) < 0.01, "n = 20 within 0.01 of the classical fraction")
        p20_out = p_out
    if n == 0:
        p0_in, p0_out = p_in, p_out
    if n == 10:
        p10_out, b10_2 = p_out, b
    if n == 20:
        b20_2 = b
print(f"  P(|x| > b): n = 10 over n = 20 = {p10_out / p20_out:.4f}; b_20/b_10 = {b20_2 / b10_2:.4f}")
CHECK_CLOSE(p10_out / p20_out, b20_2 / b10_2, 0.01, "leakage scales like the Airy length, 1/b")
# classical fraction independent check: the same ratio by plain quadrature of dx/p on [0, b], b = 1
g = lambda x: 1 / math.sqrt(2 * (1 - x**4))
num = integrate.quad(g, 0, 0.5)[0] / integrate.quad(g, 0, 1, limit=200)[0]
CHECK_CLOSE(frac_cl, num, 1e-8, "classical fraction by direct quadrature of dx/p")
CHECK(p0_in > frac_cl + 0.15, "ground state is far from classical in the centre")
CHECK(p20_out < p0_out / 2, "leakage beyond b shrinks with n")

example("7.3", "The oscillator's tail")
# psi_0 = pi^(-1/4) exp(-x^2/2), E = 1/2: kappa = sqrt(x^2 - 1), turning point x = 1
def tail_action(x):
    return 0.5 * (x * math.sqrt(x * x - 1) - math.acosh(x))


print("  V = x^2/2, E = 1/2: psi(x)/psi(3) in the forbidden region")
print("     x     exact          WKB kappa^(-1/2) e^(-int kappa)   bare e^(-int kappa)")
for xx in (3.0, 4.0, 5.0, 6.0):
    ex = math.exp(-(xx * xx - 9) / 2)
    wk = (9 - 1) ** 0.25 / (xx * xx - 1) ** 0.25 * math.exp(-(tail_action(xx) - tail_action(3.0)))
    bare = math.exp(-(tail_action(xx) - tail_action(3.0)))
    print(f"    {xx:.0f}    {ex:.6e}   {wk:.6e}                     {bare:.6e}")
    if xx == 6.0:
        ratio6_wkb, ratio6_bare = wk / ex, bare / ex
num_int = integrate.quad(lambda t: math.sqrt(t * t - 1), 1, 4)[0]
CHECK_CLOSE(tail_action(4.0), num_int, 1e-10, "int_1^x sqrt(t^2 - 1) dt closed form")
print(f"  at x = 6: WKB/exact = {ratio6_wkb:.6f}, bare/exact = {ratio6_bare:.4f}")
CHECK(abs(ratio6_wkb - 1) < 0.02, "WKB tail ratio within 2% at x = 6")
CHECK_CLOSE(ratio6_bare / ratio6_wkb, (35 / 8) ** 0.25, 1e-12, "bare/WKB = (kappa(6)/kappa(3))^(1/2)")

# ===========================================================================
example("7.4", "Where WKB fails on a ramp")
x_fail = optimize.brentq(lambda x: 1 / (2 * x) ** 1.5 - 1, 0.1, 2.0, xtol=1e-15)
ell = 0.5 ** (1 / 3)
print(f"  V = x (hbar = m = F = 1): |d lambda-bar/dx| = 1/(2|x|)^(3/2) = 1 at |x| = {x_fail:.4f}")
print(f"  Airy length (hbar^2/2mF)^(1/3) = {ell:.4f}; ratio |x|/l = {x_fail / ell:.4f} = 2^(-2/3)")
CHECK_CLOSE(x_fail, 0.5, 1e-12, "|x| = 1/2")
CHECK_CLOSE(ell, 0.7937, 5e-5, "Airy length 0.7937")
CHECK_CLOSE(x_fail / ell, 2 ** (-2 / 3), 1e-12, "ratio 2^(-2/3)")

example("7.5", "The failure zone shrinks as n grows")
print("  V = x^4: d = distance from the turning point b where |d lambda-bar/dx| = 1")
print("      n     E_n (WKB)     b         l = (2V'(b))^(-1/3)   d         d/l      d/b")
for n in (0, 1, 10, 100):
    e_n = float(quartic_wkb_closed(n))
    b = e_n ** 0.25
    ell_b = (2 * 4 * b**3) ** (-1 / 3)
    xs = optimize.brentq(lambda x: 4 * x**3 / (2 * (e_n - x**4)) ** 1.5 - 1, 1e-9, b * (1 - 1e-15), xtol=1e-15)
    d = b - xs
    print(f"    {n:3d}   {e_n:11.5f}   {b:.5f}   {ell_b:.5f}               {d:.5f}   {d / ell_b:.4f}   {d / b:.4f}")
    if n == 100:
        CHECK_CLOSE(d / ell_b, 2 ** (-2 / 3), 0.01, "large n: d/l -> 2^(-2/3) (linear ramp)")
        d100_b = d / b
    if n == 0:
        d0_b = d / b
CHECK(d0_b > 0.3 and d100_b < 0.02, "failure zone: a third of the well at n = 0, under 2% at n = 100")

# ===========================================================================
# 7.2  Turning points and quantization
# ===========================================================================
example("7.6", "Ai against its asymptotic forms")
print("     z      Ai(z)          asymptotic      difference")
for z in (6.0, 3.0, 1.0, -1.0, -3.0, -6.0):
    ai = special.airy(z)[0]
    if z > 0:
        zeta = 2 / 3 * z**1.5
        asym = math.exp(-zeta) / (2 * math.sqrt(math.pi) * z**0.25)
    else:
        zeta = 2 / 3 * (-z) ** 1.5
        asym = math.cos(zeta - math.pi / 4) / (math.sqrt(math.pi) * (-z) ** 0.25)
    print(f"   {z:+5.1f}   {ai:+.6e}   {asym:+.6e}   {asym - ai:+.2e}")
    if z == 6.0:
        rel6 = (asym - ai) / ai
    if z == 1.0:
        rel1 = (asym - ai) / ai
print(f"  relative error on the forbidden side: z = 1: {rel1:+.4f}, z = 6: {rel6:+.4f}")
CHECK_CLOSE(rel6, 5 / (72 * (2 / 3 * 6**1.5)), 2e-3, "forbidden side: leading correction 5/(72 zeta)")
CHECK(rel1 > 0.05 and rel6 < 0.01, "asymptotic form improves away from the turning point")

example("7.7", "Reading the pi/4 from the Airy function")
print("  phase phi(z) = atan2(Ai(-z), Bi(-z)) minus zeta = (2/3) z^(3/2)")
print("      z      phi - zeta     pi/4 - 5/(48 z^(3/2))")
for z in (0.0, 0.5, 1.0, 2.0, 5.0, 10.0):
    ai, _, bi, _ = special.airy(-z)
    zeta = 2 / 3 * z**1.5
    off = (math.atan2(ai, bi) - zeta) % (2 * math.pi)
    pred = f"{math.pi / 4 - 5 / (48 * z**1.5):.6f}" if z >= 2 else "   -"
    print(f"    {z:5.1f}    {off:.6f}       {pred}")
    if z == 0.0:
        CHECK_CLOSE(off, math.pi / 6, 1e-12, "at the turning point Ai/Bi = 1/sqrt3: phase pi/6")
    if z == 10.0:
        CHECK_CLOSE(off, math.pi / 4 - 5 / (48 * z**1.5), 1e-5, "z = 10 phase")
        CHECK(abs(off - math.pi / 4) < 0.004, "phase within 0.004 of pi/4 at z = 10")

example("7.8", "The oscillator with and without the Maslov 1/2")
ho = lambda x: 0.5 * np.asarray(x) ** 2
ho_half = aqm.bohr_sommerfeld_energies(ho, 6, 0.0, -20.0, 20.0)
ho_zero = aqm.bohr_sommerfeld_energies(ho, 6, 0.0, -20.0, 20.0, maslov=0.0)
ho_grid = aqm.grid_energies(ho, 20.0, 2000, 6)
print("  V = x^2/2 (hbar = m = omega = 1)")
print("  mu = 1/2: " + " ".join(f"{e:.10f}" for e in ho_half))
print("  mu = 0:   " + " ".join(f"{e:.10f}" for e in ho_zero))
print("  grid:     " + " ".join(f"{e:.10f}" for e in ho_grid))
CHECK(np.abs(ho_half - (np.arange(6) + 0.5)).max() < 1e-12, "mu = 1/2 gives n + 1/2 (1e-12)")
CHECK(np.abs(ho_zero - np.arange(6)).max() < 1e-12, "mu = 0 gives n (1e-12)")
CHECK(np.abs(ho_grid - (np.arange(6) + 0.5)).max() < 1e-8, "grid confirms n + 1/2")

example("7.9", "Why the sine substitution")
a5, b5 = -math.sqrt(5.0), math.sqrt(5.0)                   # E = 5/2
exact_loop = 2 * math.pi * 2.5
print("  V = x^2/2, E = 5/2: oint p dx = 2 pi E = 5 pi; error of 2 x (half-loop quadrature)")
print("   nodes   with x = c + w sin(phi)   plain Gauss-Legendre")
errs_sub, errs_plain = {}, {}
for nn in (4, 8, 16, 64):
    es = 2 * aqm.wkb_action(ho, 2.5, a5, b5, n_nodes=nn) - exact_loop
    ep = 2 * plain_gauss_action(ho, 2.5, a5, b5, nn) - exact_loop
    errs_sub[nn], errs_plain[nn] = es, ep
    print(f"    {nn:3d}      {es:+.3e}                {ep:+.3e}")
CHECK(abs(errs_sub[16]) < 1e-13, "substitution: 16 nodes exact to rounding")
CHECK_CLOSE(errs_plain[16] / errs_plain[64], 4**3, 0.1, "plain rule: error falls like n^(-3)")

example("7.10", "One state per 2 pi hbar of phase space")
i_quart = special.gamma(0.25) ** 2 / (6 * math.sqrt(2 * math.pi))
lev = aqm.grid_energies(quartic, 12.0, 3000, 60)
print("  V = x^4: number of states below E")
print("      E      area/(2 pi)   Bohr-Sommerfeld count   grid count")
for e_cut in (10.0, 50.0, 200.0):
    area = 4 * math.sqrt(2) * i_quart * e_cut**0.75
    bs_count = math.floor(area / (2 * math.pi) + 0.5)
    g_count = int(np.sum(lev < e_cut))
    print(f"    {e_cut:5.0f}    {area / (2 * math.pi):8.4f}       {bs_count:4d}                  {g_count:4d}")
    CHECK(bs_count == g_count, "Bohr-Sommerfeld count = grid count at E = %g", e_cut)
area_num = 2 * aqm.wkb_action(quartic, 50.0, -50**0.25, 50**0.25)
CHECK_CLOSE(area_num, 4 * math.sqrt(2) * i_quart * 50**0.75, 1e-12, "phase-space area by quadrature")

example("7.11", "A hard wall: the quantum bouncer")
zeros = -special.ai_zeros(4)[0]
nn = np.arange(1, 5)
wkb34 = (1.5 * math.pi * (nn - 0.25)) ** (2 / 3)
wkb12 = (1.5 * math.pi * (nn - 0.5)) ** (2 / 3)
print("  V = mgx, hard floor at x = 0; energies in units (hbar^2 m g^2/2)^(1/3)")
print("    n    exact (-a_n)   WKB mu = 3/4   error      WKB mu = 1/2   error")
for k in range(4):
    print(f"    {k + 1}    {zeros[k]:.5f}       {wkb34[k]:.5f}      {(wkb34[k] - zeros[k]) / zeros[k]:+.3%}    "
          f"{wkb12[k]:.5f}      {(wkb12[k] - zeros[k]) / zeros[k]:+.2%}")
# independent check of the bouncer by the grid: -psi''/2 + x psi = E psi (units hbar = m = g = 1 -> unit 2^(-1/3))
gb = aqm.grid_energies(lambda x: np.asarray(x) + 7.5, 15.0, 3000, 2)   # x' = x + 7.5 in [0, 15]
gb_scaled = (gb - 0.0) / 0.5 ** (1 / 3)
CHECK(np.abs(gb_scaled - zeros[:2]).max() < 1e-6, "grid bouncer = Airy zeros")
CHECK_CLOSE((wkb34[0] - zeros[0]) / zeros[0], -0.00764, 5e-5, "n = 1 error -0.76%")
CHECK_CLOSE(wkb34[0], 2.3203, 5e-5, "WKB 2.3203")
CHECK_CLOSE(zeros[0], 2.3381, 5e-5, "exact 2.3381")

example("7.12", "Bohr-Sommerfeld is exact for the Morse oscillator")
d_morse = 10.0
morse = lambda x: d_morse * (1 - np.exp(-np.asarray(x))) ** 2
bs_m = aqm.bohr_sommerfeld_energies(morse, 4, 0.0, -3.0, 60.0, e_max=d_morse)
grid_m = aqm.grid_energies(lambda x: morse(np.asarray(x) + 16.0), 40.0, 3000, 5)
w0 = math.sqrt(2 * d_morse)
formula = w0 * (np.arange(4) + 0.5) - w0**2 * (np.arange(4) + 0.5) ** 2 / (4 * d_morse)
print(f"  V = 10 (1 - e^(-x))^2, omega = sqrt(2D) = {w0:.6f} (hbar = m = 1)")
print("    n    Bohr-Sommerfeld   formula        grid")
for k in range(4):
    print(f"    {k}    {bs_m[k]:.10f}     {formula[k]:.10f}   {grid_m[k]:.10f}")
print(f"  bound states: n + 1/2 < sqrt(2D) = {w0:.4f}, so n <= 3; grid E_4 = {grid_m[4]:.4f} > D = 10")
CHECK(np.abs(bs_m - formula).max() < 1e-10, "Bohr-Sommerfeld = formula (1e-10)")
CHECK(np.abs(grid_m[:4] - formula).max() < 1e-6, "grid = formula (1e-6)")
CHECK(grid_m[4] > d_morse, "fifth grid level above D")

example("7.13", "Hydrogen with and without Langer's (l + 1/2)^2")
print("  radial Bohr-Sommerfeld, atomic units; exact E = -1/(2 n^2), n = n_r + l + 1")
print("    l   n_r   Langer (l+1/2)^2     l(l+1)            exact")
worst = 0.0
for l in (0, 1, 2):
    langer = lambda r, l=l: -1 / np.asarray(r) + (l + 0.5) ** 2 / (2 * np.asarray(r) ** 2)
    e_l = aqm.bohr_sommerfeld_energies(langer, 2, (l + 0.5) ** 2, 1e-8, 1e5)
    if l > 0:
        naive = lambda r, l=l: -1 / np.asarray(r) + l * (l + 1) / (2 * np.asarray(r) ** 2)
        e_nv = aqm.bohr_sommerfeld_energies(naive, 2, l * (l + 1), 1e-8, 1e5)
    for nr in (0, 1):
        ex = -0.5 / (nr + l + 1) ** 2
        worst = max(worst, abs(e_l[nr] - ex))
        nv = f"{e_nv[nr]:+.10f}" if l > 0 else "   (no barrier)"
        print(f"    {l}    {nr}    {e_l[nr]:+.10f}      {nv}    {ex:+.10f}")
        if l > 0:
            CHECK_CLOSE(e_nv[nr], -0.5 / (nr + 0.5 + math.sqrt(l * (l + 1))) ** 2, 1e-10,
                        "naive l(l+1): E = -1/(2(n_r + 1/2 + sqrt(l(l+1)))^2)")
        if l == 1 and nr == 0:
            naive_err = (e_nv[0] - ex) / ex
print(f"  Langer: max |error| {'below' if worst < 1e-10 else 'ABOVE'} 1e-10 hartree; l(l+1), l = 1, n_r = 0: {naive_err:+.2%}")
CHECK(worst < 1e-10, "Langer exact")

# ===========================================================================
# 7.3  How accurate is semiclassics?
# ===========================================================================
example("7.14", "The quartic well in closed form")
i_beta = special.gamma(0.25) * special.gamma(1.5) / (4 * special.gamma(1.75))
i_quad = integrate.quad(lambda u: math.sqrt(1 - u**4), 0, 1, epsabs=1e-14, limit=200)[0]
c_wkb = (math.pi / (2 * math.sqrt(2) * i_quart)) ** (4 / 3)
wkb_q = aqm.bohr_sommerfeld_energies(quartic, 21, 0.0, -5.0, 5.0)
print(f"  I = int_0^1 sqrt(1 - u^4) du: Gamma(1/4)^2/(6 sqrt(2 pi)) = {i_quart:.10f}, quadrature {i_quad:.10f}")
print(f"  c = [pi/(2 sqrt2 I)]^(4/3) = {c_wkb:.6f};  E_n = c (n + 1/2)^(4/3)")
print(f"  numerical Bohr-Sommerfeld vs closed form, n = 0..20: max difference "
      f"{'below' if np.abs(wkb_q - quartic_wkb_closed(np.arange(21))).max() < 1e-11 else 'ABOVE'} 1e-11")
CHECK_CLOSE(i_quart, i_quad, 1e-12, "I closed form = quadrature")
CHECK_CLOSE(i_quart, i_beta, 1e-14, "I = Beta-function form")
CHECK_CLOSE(c_wkb, 1.37651, 5e-6, "c = 1.37651")
CHECK(np.abs(wkb_q - quartic_wkb_closed(np.arange(21))).max() < 1e-11, "numerical = closed form")

example("7.15", "Bohr-Sommerfeld against the exact quartic levels")
exact_q = aqm.grid_energies(quartic, 12.0, 3000, 21)
print("  V = x^4: exact (grid, h = 0.004 and 0.002, Richardson) vs Bohr-Sommerfeld")
print("    n    exact          WKB            rel. error    rel. error x (n + 1/2)^2")
for n in (0, 1, 2, 5, 10, 20):
    rel = (wkb_q[n] - exact_q[n]) / exact_q[n]
    print(f"   {n:2d}   {exact_q[n]:12.7f}   {wkb_q[n]:12.7f}   {rel:+.3e}    {rel * (n + 0.5) ** 2:+.4f}")
a_var = 0.75 ** (1 / 3)                                   # Gaussian trial e^(-a x^2): E(a) = a/2 + 3/(16 a^2)
e_var = a_var / 2 + 3 / (16 * a_var**2)
print(f"  ground state: WKB {wkb_q[0]:.6f} ({(wkb_q[0] - exact_q[0]) / exact_q[0]:+.1%}), "
      f"Gaussian variational {e_var:.6f} ({(e_var - exact_q[0]) / exact_q[0]:+.1%}), exact {exact_q[0]:.6f}")
e_var_num = optimize.minimize_scalar(lambda a: a / 2 + 3 / (16 * a * a), bounds=(0.1, 3), method="bounded",
                                     options={"xatol": 1e-12}).fun
CHECK_CLOSE(e_var, e_var_num, 1e-10, "Gaussian variational minimum")
CHECK_CLOSE(sig(exact_q[0], 9), 2 ** (-2 / 3) * 1.0603620904841829, 2e-8,
            "grid E_0 = 2^(-2/3) x 1.0603620905 (p^2 + x^4 ground state)")
rel10 = (wkb_q[10] - exact_q[10]) / exact_q[10] * 10.5**2
rel20 = (wkb_q[20] - exact_q[20]) / exact_q[20] * 20.5**2
CHECK_CLOSE(rel20 / rel10, 1.0, 0.01, "relative error falls like (n + 1/2)^-2")
CHECK_CLOSE((wkb_q[0] - exact_q[0]) / exact_q[0], -0.1822, 5e-4, "n = 0: -18.2%")
# second, independent exact value: dense FD eigenvalues on another grid
CHECK_CLOSE(exact_q[10], eq[10], 2e-4, "two grids agree on E_10")

example("7.16", "The nodes of the n = 10 state")
n10 = 10
e10 = wkb_q[n10]
a10, b10 = aqm.turning_points(quartic, e10, 0.0, -5, 5)
psi10 = psiq[:, n10]
sc_idx = np.where(np.sign(psi10[:-1]) * np.sign(psi10[1:]) < 0)[0]
nodes_exact = [xq[i] - psi10[i] * (xq[i + 1] - xq[i]) / (psi10[i + 1] - psi10[i]) for i in sc_idx]
nodes_wkb = []
for k in range(n10):
    target = 0.75 * math.pi + k * math.pi
    nodes_wkb.append(optimize.brentq(lambda x: aqm.wkb_action(quartic, e10, a10, x) - target,
                                     a10 + 1e-12, b10 - 1e-12, xtol=1e-14))
print(f"  V = x^4, n = 10: {len(nodes_exact)} exact nodes; WKB nodes at int_a^x p dx = 3pi/4 + k pi")
print("    k   exact node   WKB node    difference")
for k in range(5, 10):
    print(f"    {k}   {nodes_exact[k]:.5f}      {nodes_wkb[k]:.5f}     {nodes_wkb[k] - nodes_exact[k]:+.5f}")
ell10 = (8 * b10**3) ** (-1 / 3)
print(f"  turning point b = {b10:.5f}; last exact node at b - {b10 - nodes_exact[9]:.5f} = "
      f"{(b10 - nodes_exact[9]) / ell10:.2f} Airy lengths (l = {ell10:.5f})")
CHECK(len(nodes_exact) == 10, "exact state has 10 nodes")
CHECK(abs(nodes_wkb[5] - nodes_exact[5]) < 2e-3, "middle node within 2e-3")
CHECK(max(abs(nodes_wkb[k] - nodes_exact[k]) for k in range(10)) < 1e-2, "all nodes within 1e-2")
CHECK_CLOSE(nodes_wkb[5], -nodes_wkb[4], 1e-10, "WKB nodes symmetric")

example("7.17", "The density at the turning point")
ai0 = special.airy(0.0)[0]
print(f"  V = x^4: |psi(b)|^2 exact vs the Airy patch 2 pi l Ai(0)^2 / T_half, T_half = int_a^b dx/p, Ai(0) = {ai0:.5f}")
print("     n    b          l          T_half     Airy patch    exact")
for n in (0, 2, 10, 20):
    e_n = eq[n]
    b = e_n ** 0.25
    ell_b = (8 * b**3) ** (-1 / 3)
    t_half = 2 * b / math.sqrt(2 * e_n) * integrate.quad(f, 0, math.pi / 2, epsabs=1e-14)[0]
    patch = 2 * math.pi * ell_b * ai0**2 / t_half
    ex = float(np.interp(b, xq, psiq[:, n] ** 2))
    print(f"    {n:2d}   {b:.5f}   {ell_b:.5f}   {t_half:.5f}    {patch:.5f}       {ex:.5f}")
    if n == 20:
        CHECK_CLOSE(patch / ex, 1.0, 0.02, "n = 20: Airy patch within 2%")
    if n == 10:
        CHECK_CLOSE(patch / ex, 1.0, 0.03, "n = 10: Airy patch within 3%")
        r10 = patch / ex
    if n == 0:
        r0 = patch / ex
        # T_half against direct quadrature of dx/p
        th_q = integrate.quad(lambda x: 1 / math.sqrt(2 * (e_n - x**4)), 0, b, limit=200)[0] * 2
        CHECK_CLOSE(t_half, th_q, 1e-7, "T_half by direct quadrature")
print(f"  ratio patch/exact: n = 0: {r0:.3f}, n = 10: {r10:.3f}")
k_int = integrate.quad(f, 0, math.pi / 2, epsabs=1e-14)[0]
CHECK_CLOSE(patch, 2 * math.pi * 8 ** (-1 / 3) * ai0**2 * math.sqrt(2) / (2 * k_int), 1e-12,
            "for x^4 the Airy-patch density is the same for every n")
CHECK_CLOSE(ai0, 1 / (3 ** (2 / 3) * special.gamma(2 / 3)), 1e-14, "Ai(0) = 1/(3^(2/3) Gamma(2/3))")

# ===========================================================================
# 7.4  Tunnelling
# ===========================================================================
example("7.18", "The inverted parabola: WKB against Kemble's exact result")
print("  V = V0 - x^2/2 (hbar = m = omega = 1): exact T = 1/(1 + e^(2G)), WKB e^(-2G), G = pi (V0 - E)")
print("   V0 - E    G (quadrature)   exact T        WKB e^(-2G)    WKB/exact")
for de in (0.0, 0.25, 0.5, 1.0, 2.0):
    if de > 0:
        x0 = math.sqrt(2 * de)
        g = aqm.wkb_action(lambda x: 5.0 - 0.5 * np.asarray(x) ** 2, 5.0 - de, -x0, x0, forbidden=True)
        CHECK_CLOSE(g, math.pi * de, 1e-12, "parabolic barrier G = pi (V0 - E)")
    else:
        g = 0.0
    t_ex = 1 / (1 + math.exp(2 * math.pi * de))
    t_w = math.exp(-2 * g)
    print(f"    {de:4.2f}      {g:.6f}       {t_ex:.6e}   {t_w:.6e}   {t_w / t_ex:.6f}")
    if de == 2.0:
        CHECK_CLOSE(t_w / t_ex, 1 + math.exp(-4 * math.pi), 1e-12, "ratio 1 + e^(-2G)")

example("7.19", "The rectangular barrier: where the prefactor goes")
print("  V0 = 1, width a = 5 (hbar = m = 1): exact T vs e^(-2 kappa a) and 16 E (V0 - E)/V0^2 e^(-2 kappa a)")
print("     E      exact T        e^(-2G)        with prefactor   exact/e^(-2G)")
for e_b in (0.25, 0.5, 0.75):
    kap = math.sqrt(2 * (1 - e_b))
    t_ex = 1 / (1 + math.sinh(kap * 5) ** 2 / (4 * e_b * (1 - e_b)))
    t_w = math.exp(-2 * kap * 5)
    pref = 16 * e_b * (1 - e_b) * t_w
    print(f"    {e_b:4.2f}   {t_ex:.6e}   {t_w:.6e}   {pref:.6e}     {t_ex / t_w:.4f}")
    CHECK_CLOSE(pref / t_ex, 1.0, 1e-3, "thick barrier: prefactor formula within 0.1%")
    g_num = aqm.wkb_action(lambda x: np.where((np.asarray(x) >= 0) & (np.asarray(x) <= 5), 1.0, 0.0), e_b, 0.0, 5.0,
                           forbidden=True)
    CHECK_CLOSE(g_num, kap * 5, 1e-12, "G = kappa a by quadrature")

example("7.20", "Uranium-238: the Coulomb barrier integral")
mu_u = 4 * 234 * 931.494 / 238
r_u = 1.2 * (234 ** (1 / 3) + 4 ** (1 / 3))
e2 = aqm.ALPHA * aqm.HBARC_MEV_FM
b_u = 2 * 90 * e2 / 4.270
two_g_u = aqm.gamow_exponent(2, 90, 4.270, r_u, mu_u)
num_u = 2 * aqm.wkb_action(lambda r: 2 * 90 * e2 / np.asarray(r), 4.270, r_u, b_u, mass=mu_u,
                           hbar=aqm.HBARC_MEV_FM, n_nodes=400, forbidden=True)
two_g0 = math.pi * 2 * 90 * aqm.ALPHA * math.sqrt(2 * mu_u / 4.270)     # 4 pi Z alpha c/v with Z1 Z2 = 2 Z
print(f"  e^2 = alpha hbar c = {e2:.6f} MeV fm, mu c^2 = {mu_u:.2f} MeV")
print(f"  R = 1.2 (234^(1/3) + 4^(1/3)) = {r_u:.4f} fm, b = 2 Z e^2/Q = {b_u:.4f} fm, x = R/b = {r_u / b_u:.5f}")
print(f"  V(R) = {2 * 90 * e2 / r_u:.3f} MeV")
print(f"  2G closed form = {two_g_u:.6f}, Gauss-Legendre = {num_u:.6f}")
print(f"  leading term 2G_0 (R -> 0) = {two_g0:.4f}; e^(-2G) = {math.exp(-two_g_u):.4e}")
CHECK_CLOSE(two_g_u, num_u, 1e-8, "closed form = quadrature")
CHECK_CLOSE(two_g_u, 87.975343, 1e-7, "2G = 87.975343")
CHECK_CLOSE(aqm.gamow_exponent(2, 90, 4.270, 1e-12, mu_u), two_g0, 1e-6, "R -> 0 limit = 4 pi Z alpha c/v")

example("7.21", "Six alpha emitters and the Geiger-Nuttall law")
year = 365.25 * 86400
emitters = [("Th-232", 88, 228, 4.082, 1.405e10 * year), ("U-238", 90, 234, 4.270, 4.468e9 * year),
            ("Ra-226", 86, 222, 4.871, 1600 * year), ("Po-210", 82, 206, 5.407, 138.376 * 86400),
            ("Rn-222", 84, 218, 5.590, 3.8235 * 86400), ("Po-214", 82, 210, 7.833, 164.3e-6)]
print("  R = 1.2 (A_d^(1/3) + 4^(1/3)) fm, assault rate v/(2R):")
print("  nucleus   Q/MeV   Z_d/sqrt(Q)   2G/ln10   log10 t1/2: model   measured")
gaps, measured, xs_gn, models = [], [], [], {}
for name, z, a_d, q, t_half in emitters:
    mu = 4 * a_d * 931.494 / (4 + a_d)
    radius = 1.2 * (a_d ** (1 / 3) + 4 ** (1 / 3))
    two_g = aqm.gamow_exponent(2, z, q, radius, mu)
    model = log10_half_life(z, a_d, q)
    # independent: the half-life itself in seconds, then its logarithm
    v = sc.c * math.sqrt(2 * q / mu) * 1e15
    CHECK_CLOSE(math.log10(math.log(2) * (2 * radius / v) * math.exp(two_g)), model, 1e-10,
                "log10 of ln2 (2R/v) e^(2G) for %s" % name)
    gaps.append(model - math.log10(t_half))
    measured.append(math.log10(t_half))
    models[name] = (model, two_g / math.log(10))
    print(f"  {name:7s}  {q:6.3f}    {z / math.sqrt(q):7.3f}     {two_g / math.log(10):6.2f}"
          f"       {model:+7.2f}        {math.log10(t_half):+7.2f}")
rates = [sc.c * math.sqrt(2 * q / (4 * a_d * 931.494 / (4 + a_d))) * 1e15 / (2 * 1.2 * (a_d ** (1 / 3) + 4 ** (1 / 3)))
         for _, z, a_d, q, _ in emitters]
print(f"  assault rates v/(2R): {min(rates):.2e} .. {max(rates):.2e} per second")
CHECK(all(5e20 < r < 2e21 for r in rates), "assault rates ~1e21 /s")
span = max(measured) - min(measured)
print(f"  measured half-lives span {span:.1f} decades; model - measured within "
      f"{min(gaps):+.2f} .. {max(gaps):+.2f}")
others = [abs(g) for (nm, *_), g in zip(emitters, gaps) if nm != "Po-210"]
print(f"  without Po-210 (N = 126): |model - measured| <= {max(others):.2f}")
CHECK(span > 21, "measured half-lives span 21 decades")
CHECK(max(others) < 0.5 and abs(gaps[3]) < 1.7, "five within 0.5 decade, Po-210 within 1.7")

example("7.22", "The Geiger-Nuttall slope")
mu218 = 4 * 218 * 931.494 / 222
slope = 4 * math.pi * aqm.ALPHA * math.sqrt(mu218 / 2) / math.log(10)
g1 = aqm.gamow_exponent(2, 84, 5.0, 1e-9, mu218)
g2 = aqm.gamow_exponent(2, 84, 6.0, 1e-9, mu218)
slope_num = (g1 - g2) / math.log(10) / (84 / math.sqrt(5.0) - 84 / math.sqrt(6.0))
qs = np.linspace(4.0, 9.0, 51)
full = np.array([log10_half_life(84, 218, q) for q in qs])
slope_fit = np.polyfit(84 / np.sqrt(qs), full, 1)[0]
print(f"  daughter Z_d = 84, A_d = 218: mu c^2 = {mu218:.1f} MeV")
print(f"  leading term: 4 pi alpha sqrt(mu c^2/2)/ln 10 = {slope:.4f} MeV^(1/2)")
print(f"  finite difference of 2G/ln10 with R -> 0:      {slope_num:.4f} MeV^(1/2)")
print(f"  straight-line fit to the full model, Q = 4..9 MeV: {slope_fit:.4f} MeV^(1/2)")
CHECK_CLOSE(slope_num, slope, 1e-5, "finite difference = leading term")
CHECK_CLOSE(slope, 1.703, 5e-4, "slope 1.703")
CHECK(slope_fit < slope, "the radius term flattens the full model's slope")

example("7.23", "Two wells, two parities")
a3 = 3.0
x3, h3, e3, psi3 = grid_states(lambda x: aqm.double_well_potential(x, a3), 22.0, 2200, 2)
de3 = e3[1] - e3[0]
left = (psi3[:, 0] + np.sign(psi3[np.argmin(np.abs(x3 + a3)), 1] / psi3[np.argmin(np.abs(x3 + a3)), 0]) * psi3[:, 1]) / math.sqrt(2)
p_left0 = left_fraction(left, x3, h3)
t_tr = math.pi / de3
evolved = (psi3[:, 0] * np.exp(-1j * e3[0] * t_tr)
           + np.sign(psi3[np.argmin(np.abs(x3 + a3)), 1] / psi3[np.argmin(np.abs(x3 + a3)), 0])
           * psi3[:, 1] * np.exp(-1j * e3[1] * t_tr)) / math.sqrt(2)
p_left1 = left_fraction(evolved, x3, h3)
print(f"  a = 3 (barrier a^2/8 = {a3 * a3 / 8:.3f}, omega = 1): E_0 = {e3[0]:.6f}, E_1 = {e3[1]:.6f}, "
      f"Delta E = {de3:.5e}")
print(f"  (psi_0 + psi_1)/sqrt2: P(x < 0) = {p_left0:.6f} at t = 0, {p_left1:.6f} at t = pi/Delta E = {t_tr:.1f}")
print(f"  transfer time / classical period 2 pi: {t_tr / (2 * math.pi):.2f}")
CHECK(p_left0 > 0.99 and p_left1 < 0.01, "complete transfer in pi/Delta E")
CHECK_CLOSE(p_left0 + p_left1, 1.0, 1e-6, "P_L(0) + P_L(pi/dE) = 1 (two-level beat)")
CHECK_CLOSE(de3, 0.01355, 5e-3, "a = 3 splitting 0.01355")

example("7.24", "Exact, instanton and textbook splittings")
print("  V = (x^2 - a^2)^2/(8a^2), omega = 1: splitting E_1 - E_0")
print("    a    S_0      exact          instanton      naive WKB      exact/instanton")
split_tab = {}
for a in (2.0, 3.0, 4.0, 5.0):
    levs = aqm.grid_energies(lambda x: aqm.double_well_potential(x, a), 2 * a + 16, 3000, 2)
    split = levs[1] - levs[0]
    inst = aqm.double_well_splitting_instanton(a)
    s0 = 2 * a * a / 3
    naive = f"{aqm.double_well_splitting_wkb(a):.6e}" if a > 2 else "  (E = top) "
    split_tab[a] = (split, inst)
    print(f"   {a:3.1f}  {s0:6.3f}   {split:.6e}   {inst:.6e}   {naive}   {split / inst:.4f}")
    if a == 5.0:
        CHECK_CLOSE(split / inst, 1 - 71 / (72 * s0), 5e-3, "a = 5: exact/instanton = 1 - 71/(72 S_0)")
s0_num = integrate.quad(lambda x: math.sqrt(2 * aqm.double_well_potential(x, 3.0)), -3, 3)[0]
CHECK_CLOSE(s0_num, 6.0, 1e-10, "S_0 = 2a^2/3 by quadrature at a = 3")
try:
    aqm.double_well_splitting_wkb(2.0)
    raised = False
except ValueError:
    raised = True
CHECK(raised, "naive WKB raises at a = 2 (E = barrier top)")

example("7.25", "The deep-barrier limit: sqrt(e/pi)")
print("  ratio naive WKB / instanton as the barrier deepens (logs: both underflow at a = 40)")
print("     a      S_0       ratio")
for a in (5.0, 10.0, 20.0, 40.0):
    s0 = 2 * a * a / 3
    x0 = math.sqrt(a * a - math.sqrt(8 * a * a * 0.5))
    theta = aqm.wkb_action(lambda x: aqm.double_well_potential(x, a), 0.5, -x0, x0, n_nodes=400, forbidden=True)
    ratio = math.exp(s0 - theta - math.log(math.pi) - math.log(4 * a / math.sqrt(math.pi)))
    print(f"    {a:4.0f}   {s0:8.2f}   {ratio:.5f}")
    if a == 40.0:
        ratio40 = ratio
print(f"  sqrt(e/pi) = {math.sqrt(math.e / math.pi):.5f}")
CHECK_CLOSE(ratio40, math.sqrt(math.e / math.pi), 1e-3, "ratio -> sqrt(e/pi)")

example("7.26", "The instanton's first correction at a = 3")
lev3 = aqm.grid_energies(lambda x: aqm.double_well_potential(x, 3.0), 22.0, 3000, 2)
inst3 = aqm.double_well_splitting_instanton(3.0)
corr3 = inst3 * (1 - 71 / (72 * 6.0))
ex3 = lev3[1] - lev3[0]
print(f"  S_0 = 6: exact {ex3:.5f}, instanton (12/sqrt pi) e^(-6) = {inst3:.6f} ({inst3 / ex3 - 1:+.1%}),")
print(f"  with (1 - 71/432): {corr3:.5f} ({corr3 / ex3 - 1:+.1%})")
CHECK_CLOSE(inst3, 12 / math.sqrt(math.pi) * math.exp(-6), 1e-15, "instanton closed form")
CHECK_CLOSE(inst3, 0.016782, 5e-7, "0.016782")
CHECK_CLOSE(corr3 / ex3, 1.0, 0.04, "corrected within 4%")
CHECK_CLOSE(ex3, de3, 1e-5, "two grids agree on the a = 3 splitting")


# ===========================================================================
print("\n--- Exercise answers")
# 7.2: oscillator residual at the centre, eps = 1/(8E^2)
e10o = 10.5
pc = lambda x: math.sqrt(2 * e10o - x * x)
hh = 1e-3
pp = (pc(hh) - 2 * pc(0) + pc(-hh)) / hh**2
eps0 = -0.5 * pp / pc(0) ** 3
print(f"7.2  oscillator n = 10, x = 0: eps = {eps0:.6f}, 1/(8E^2) = {1 / (8 * e10o**2):.6f}")
CHECK_CLOSE(eps0, 1 / (8 * e10o**2), 1e-6, "eps(0) = 1/(8E^2)")
CHECK_CLOSE(1 / (8 * e10o**2), 0.001134, 5e-7, "0.001134")
# 7.3: the drift of the normalized WKB tail: psi_WKB -> sqrt2 e^(1/4) e^(-x^2/2) (1 + 3/(16 x^2))
wkb3 = (9 - 1) ** -0.25 * math.exp(-tail_action(3.0))
limit = math.sqrt(2) * math.exp(0.25) * math.exp(-4.5) / wkb3
print(f"7.3  oscillator tail: WKB/exact normalized at x = 3 tends to {limit:.4f} (1/(1 + 3/144) = {1 / (1 + 3 / 144):.4f})")
xbig = 20.0
wbig = (xbig**2 - 1) ** -0.25 * math.exp(-tail_action(xbig))
CHECK_CLOSE(wbig / (math.sqrt(2) * math.exp(0.25) * math.exp(-xbig**2 / 2)), 1 + 3 / (16 * xbig**2), 1e-6,
            "asymptotic WKB tail sqrt2 e^(1/4) e^(-x^2/2)(1 + 3/(16x^2))")
CHECK_CLOSE(limit, 1 / (1 + 3 / 144), 2e-3, "limit of the normalized ratio")
# 7.4: |d lambda/dx| = 0.1 at d = 5^(2/3) l
d01 = optimize.brentq(lambda d: 1 / (2 * d) ** 1.5 - 0.1, 0.01, 100)
print(f"7.4  ramp: |d lambda-bar/dx| = 0.1 at d = {d01 / ell:.4f} l (5^(2/3) = {5 ** (2 / 3):.4f})")
CHECK_CLOSE(d01 / ell, 5 ** (2 / 3), 1e-10, "d = 5^(2/3) l")
# 7.5: oscillator n = 10, where |d lambda/dx| = 1
bo = math.sqrt(21.0)
xs_o = optimize.brentq(lambda x: x / (21 - x * x) ** 1.5 - 1, 0, bo - 1e-12, xtol=1e-15)
ell_o = (2 * bo) ** (-1 / 3)
print(f"7.5  oscillator n = 10: b = {bo:.5f}, failure at b - {bo - xs_o:.5f}; linear estimate 2^(-2/3) l = {2 ** (-2 / 3) * ell_o:.5f}")
CHECK_CLOSE(bo - xs_o, 2 ** (-2 / 3) * ell_o, 0.02, "linear-ramp estimate within 2%")
# 7.6: Airy length for an electron in 1 V/nm
ell_e = (sc.hbar**2 / (2 * sc.m_e * sc.e * 1e9)) ** (1 / 3)
print(f"7.6  electron, F = 1 V/nm: l = {ell_e * 1e9:.4f} nm")
CHECK_CLOSE(ell_e * 1e9, 0.3365, 5e-4, "l = 0.3365 nm")
ell_e5 = ell_e / 5 ** (1 / 3)
width5 = 4.5 / 5.0                                          # W/(eF) in nm for W = 4.5 eV, F = 5 V/nm
print(f"     at 5 V/nm: l = {ell_e5 * 1e9:.4f} nm; a 4.5 eV barrier is {width5:.3f} nm = {width5 / (ell_e5 * 1e9):.2f} l wide")
CHECK_CLOSE(ell_e5 * 1e9, (sc.hbar**2 / (2 * sc.m_e * sc.e * 5e9)) ** (1 / 3) * 1e9, 1e-12, "l at 5 V/nm")
# 7.9: quartic n = 10: (E_11 - E_9)/2 vs 2 pi / T(E_10)
t_full = 4 * eq[10] ** 0.25 / math.sqrt(2 * eq[10]) * integrate.quad(f, 0, math.pi / 2, epsabs=1e-14)[0]
spacing = (exact_q[11] - exact_q[9]) / 2
print(f"7.9  quartic n = 10: (E_11 - E_9)/2 = {spacing:.5f}, 2 pi/T = {2 * math.pi / t_full:.5f}")
CHECK_CLOSE(spacing / (2 * math.pi / t_full), 1.0, 2e-3, "level spacing = classical frequency")
# 7.11: Morse D = 50: n + 1/2 < 10 -> 10 states
d50 = 50.0
nmax = math.sqrt(2 * d50) - 0.5
gm50 = aqm.grid_energies(lambda x: d50 * (1 - np.exp(-(np.asarray(x) + 12.0))) ** 2, 50.0, 4000, 12)
nb50 = int(np.sum(gm50 < d50))
print(f"7.11 Morse D = 50: n < sqrt(2D) - 1/2 = {nmax:.2f}, so {math.floor(nmax) + 1} states; grid count {nb50}")
CHECK(nb50 == 10, "Morse D = 50: ten bound states")
# 7.12: neutron bouncer in SI
unit = (sc.hbar**2 * sc.m_n * sc.g**2 / 2) ** (1 / 3)
e1n = zeros[0] * unit
z1 = e1n / (sc.m_n * sc.g)
print(f"7.12 neutron: unit (hbar^2 m g^2/2)^(1/3) = {unit / sc.e * 1e12:.4f} peV, E_1 = {e1n / sc.e * 1e12:.4f} peV, "
      f"height E_1/(mg) = {z1 * 1e6:.2f} um, length unit {unit / (sc.m_n * sc.g) * 1e6:.3f} um")
CHECK_CLOSE(e1n / sc.e * 1e12, 1.407, 2e-3, "E_1 = 1.407 peV")
CHECK_CLOSE(z1 * 1e6, 13.72, 5e-3, "z_1 = 13.7 um")
# 7.14: x^6: exponent 3/2 and error law
sextic = lambda x: np.asarray(x, dtype=float) ** 6
wkb6 = aqm.bohr_sommerfeld_energies(sextic, 21, 0.0, -4.0, 4.0)
ex6 = aqm.grid_energies(sextic, 8.0, 3000, 21)
r6_10 = (wkb6[10] - ex6[10]) / ex6[10] * 10.5**2
r6_20 = (wkb6[20] - ex6[20]) / ex6[20] * 20.5**2
expo = math.log(wkb6[20] / wkb6[10]) / math.log(20.5 / 10.5)
print(f"7.14 x^6: WKB exponent {expo:.6f}; rel. error x (n + 1/2)^2: n = 10 {r6_10:+.4f}, n = 20 {r6_20:+.4f}; "
      f"n = 0 error {(wkb6[0] - ex6[0]) / ex6[0]:+.1%}")
CHECK_CLOSE(expo, 1.5, 1e-10, "x^6 levels scale like (n + 1/2)^(3/2)")
CHECK_CLOSE(r6_20 / r6_10, 1.0, 0.02, "x^6 error also falls like (n + 1/2)^-2")
# 7.15: n for 1e-6 accuracy
n_req = math.sqrt(abs(rel20) / 1e-6) - 0.5
print(f"7.15 quartic: |rel. error| = 1e-6 at n + 1/2 = {n_req + 0.5:.1f}, so n >= {math.ceil(n_req)}")
CHECK_CLOSE(n_req + 0.5, 188, 0.01, "n + 1/2 ~ 188")
# 7.18: Kemble G = pi (V0 - E)/(hbar omega), omega = 2
g_om = aqm.wkb_action(lambda x: 3.0 - 2.0 * np.asarray(x) ** 2, 2.0, -math.sqrt(0.5), math.sqrt(0.5), forbidden=True)
print(f"7.18 V = 3 - 2x^2 (omega = 2), E = 2: G = {g_om:.6f}, pi (V0 - E)/omega = {math.pi / 2:.6f}")
CHECK_CLOSE(g_om, math.pi / 2, 1e-12, "Kemble exponent with omega = 2")
# 7.19: Fowler-Nordheim triangular barrier, W = 4.5 eV, F = 5 V/nm
w_fn, f_fn = 4.5 * sc.e, sc.e * 5e9
g_fn = 2 * math.sqrt(2 * sc.m_e) * w_fn**1.5 / (3 * sc.hbar * f_fn)
g_fn_num = aqm.wkb_action(lambda x: w_fn - f_fn * np.asarray(x), 0.0, 0.0, w_fn / f_fn, mass=sc.m_e,
                          hbar=sc.hbar, forbidden=True)
print(f"7.19 W = 4.5 eV, F = 5 V/nm: width W/eF = {w_fn / f_fn * 1e9:.3f} nm, G = {g_fn:.4f} "
      f"(quadrature {g_fn_num:.4f}), e^(-2G) = {math.exp(-2 * g_fn):.3e}; at 10 V/nm {math.exp(-g_fn):.3e}")
CHECK_CLOSE(g_fn, g_fn_num, 1e-10, "Fowler-Nordheim exponent closed form = quadrature")
print(f"7.19 doubling the field multiplies T by e^G = {math.exp(-g_fn) / math.exp(-2 * g_fn):.0f}")
CHECK_CLOSE(math.exp(g_fn), 680, 0.005, "7.19 doubling F gains a factor of about 680")
# 7.21: Po-210 vs Po-214
dm = models["Po-210"][0] - models["Po-214"][0]
dg = models["Po-210"][1] - models["Po-214"][1]
print(f"7.21 Po-210 - Po-214: model {dm:.2f} decades, of which 2G/ln10 {dg:.2f}, prefactor {dm - dg:.2f}")
CHECK_CLOSE(dm - dg, math.log10(math.sqrt(7.833 / 5.407) * (206 ** (1 / 3) + 4 ** (1 / 3))
                                / (210 ** (1 / 3) + 4 ** (1 / 3)) * math.sqrt((4 * 206 / 210) / (4 * 210 / 214))), 1e-10,
            "prefactor decades = log10 of (R/v) ratio")
# 7.22: r0 = 1.3 for U-238
l12 = log10_half_life(90, 234, 4.270, r0_fm=1.2)
l13 = log10_half_life(90, 234, 4.270, r0_fm=1.3)
print(f"7.22 U-238: r0 = 1.2 fm -> {l12:+.2f}, r0 = 1.3 fm -> {l13:+.2f}: shift {l13 - l12:+.2f} decades")
# 7.23: the sqrt(R) term
corr_sqrt = 4 / aqm.HBARC_MEV_FM * math.sqrt(2 * mu_u * 2 * 90 * e2 * r_u)
print(f"7.23 U-238: 2G_0 - (4/hbar) sqrt(2 mu Z1 Z2 e^2 R) = {two_g0:.3f} - {corr_sqrt:.3f} = {two_g0 - corr_sqrt:.3f}"
      f" (closed form {two_g_u:.3f})")
x_u = r_u / b_u
third = two_g0 / (math.pi / 2) * x_u**1.5 / 3
print(f"     third term (2 sqrt(2 mu Q)/hbar) b x^(3/2)/3 = {third:.3f}: three terms {two_g0 - corr_sqrt + third:.3f}")
CHECK_CLOSE(two_g0 - corr_sqrt, two_g_u, 0.03, "two terms within 3%")
CHECK_CLOSE(two_g0 - corr_sqrt + third, two_g_u, 1e-3, "three terms within 0.1%")
CHECK_CLOSE(corr_sqrt, two_g0 / (math.pi / 2) * 2 * math.sqrt(x_u), 1e-12, "sqrt(R) term = factor x 2 sqrt(x)")

sys.exit(book_finish(7))
