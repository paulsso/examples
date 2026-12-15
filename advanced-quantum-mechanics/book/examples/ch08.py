"""ch08.py - Chapter 8, Path Integrals in Quantum Mechanics.

Prints the output of every worked example of book/08-path-integrals.md and
checks every number the chapter states against an independent value: a
closed form, a second method or a hand computation. Units hbar = m = 1 (and
omega = 1 for the oscillator) unless a line says otherwise.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import aqm
from scipy import linalg, special


def sig(x, n=8):
    """Round to n significant digits (what the chapter prints)."""
    return float(f"{x:.{n}g}")


def first_version_transfer_matrix_spectrum(potential, dtau, length=16.0, n_points=301, k=None, mass=1.0, hbar=1.0):
    """The course's first version of aqm.transfer_matrix_spectrum, verbatim:
    it accepted any dtau. aqm.py now raises ValueError when the kernel width
    sqrt(hbar dtau/m) is below the grid spacing (Exercise 8.19)."""
    x, _ = aqm.grid(n_points, length)
    lam = linalg.eigvalsh(aqm.euclidean_transfer_matrix(potential, x, dtau, mass, hbar))[::-1]
    if k is not None:
        lam = lam[:k]
    with np.errstate(divide="ignore", invalid="ignore"):   # round-off eigenvalues ≤ 0 give nan
        return lam, -hbar * np.log(lam) / dtau


def harmonic(x):
    return 0.5 * np.asarray(x, dtype=float) ** 2


def packet0(x, sigma0=1.0, k0=2.0):
    """Normalized Gaussian packet, |psi|^2 of standard deviation sigma0."""
    return (2 * np.pi * sigma0**2) ** -0.25 * np.exp(-x**2 / (4 * sigma0**2) + 1j * k0 * x)


def packet_t(x, t, sigma0=1.0, k0=2.0):
    """The same packet at time t (hbar = m = 1), closed form."""
    a = 1 + 1j * t / (2 * sigma0**2)
    return ((2 * np.pi * sigma0**2) ** -0.25 / np.sqrt(a)
            * np.exp(-(x - k0 * t) ** 2 / (4 * sigma0**2 * a) + 1j * k0 * x - 0.5j * k0**2 * t))


def hermite_functions(n_max, x):
    """psi_0 .. psi_{n_max} of the oscillator (hbar = m = omega = 1) by the
    stable three-term recurrence."""
    x = np.asarray(x, dtype=float)
    psi = np.zeros((n_max + 1,) + x.shape)
    psi[0] = np.pi**-0.25 * np.exp(-x**2 / 2)
    if n_max >= 1:
        psi[1] = math.sqrt(2.0) * x * psi[0]
    for n in range(2, n_max + 1):
        psi[n] = math.sqrt(2.0 / n) * x * psi[n - 1] - math.sqrt((n - 1) / n) * psi[n - 2]
    return psi


XA, XB = 0.3, -0.5

# ============================================================================
# 8.1 From the propagator to a sum over paths
# ============================================================================

example("8.1", "The free kernel moves a Gaussian packet")
xa_grid = np.linspace(-14.0, 14.0, 14001)
dxa = xa_grid[1] - xa_grid[0]
psi_a = packet0(xa_grid)
print("sigma0 = 1, k0 = 2, t = 1: psi(x_b, 1) = integral of K0(x_b, x_a; 1) psi(x_a, 0) dx_a")
print("   x_b     quadrature               closed form             |difference|")
worst = 0.0
for xb in (-1.0, 0.0, 2.0, 4.0):
    quad = np.sum(aqm.free_propagator(xb, xa_grid, 1.0) * psi_a) * dxa
    exact = packet_t(xb, 1.0)
    worst = max(worst, abs(quad - exact))
    print(f"  {xb:5.1f}   {quad.real:+.6f} {quad.imag:+.6f}i   {exact.real:+.6f} {exact.imag:+.6f}i"
          f"   {abs(quad - exact):.1e}")
CHECK(worst < 1e-10, "kernel quadrature = closed-form packet (1e-10), got %.2e", worst)
xs = np.linspace(-15, 19, 3401)
psi1 = np.array([np.sum(aqm.free_propagator(x, xa_grid, 1.0) * psi_a) * dxa for x in xs])
rho = np.abs(psi1) ** 2
hx = xs[1] - xs[0]
norm = np.sum(rho) * hx
mean = np.sum(xs * rho) * hx / norm
width = math.sqrt(np.sum((xs - mean) ** 2 * rho) * hx / norm)
print(f"norm {norm:.8f}   <x> = {mean:.6f} (k0 t = 2)   width {width:.6f} (sqrt(1 + 1/4) = {math.sqrt(1.25):.6f})")
CHECK_CLOSE(norm, 1.0, 1e-8, "norm conserved by the kernel")
CHECK_CLOSE(mean, 2.0, 1e-6, "centre moves at hbar k0/m")
CHECK_CLOSE(width, math.sqrt(1.25), 1e-6, "sigma(t) = sigma0 sqrt(1 + (t/(2 sigma0^2))^2)")

example("8.2", "The Fresnel integral and the principal square root")
print("integral of exp(i a y^2 - delta y^2) dy on [-L, L], against sqrt(pi/(delta - i a))")
print("     a    delta    quadrature               closed form          phase/pi")
for a in (1.0, -1.0):
    for delta, half in ((0.05, 30.0), (0.005, 95.0)):
        y = np.linspace(-half, half, int(2 * half / 0.002) + 1)
        f = np.exp(1j * a * y**2 - delta * y**2)
        quad = (np.sum(f) - 0.5 * (f[0] + f[-1])) * (y[1] - y[0])
        closed = np.sqrt(np.pi / (delta - 1j * a))
        print(f"  {a:+4.0f}   {delta:5.3f}   {quad.real:.6f} {quad.imag:+.6f}i   "
              f"{closed.real:.6f} {closed.imag:+.6f}i   {np.angle(quad) / math.pi:+.4f}")
        CHECK(abs(quad - closed) < 1e-8, "a = %g, delta = %g: quadrature = closed form", a, delta)
    limit = np.sqrt(1j * np.pi / a)
    print(f"  delta -> 0: sqrt(i pi/a) = {limit.real:.6f} {limit.imag:+.6f}i,"
          f" modulus sqrt(pi) = {abs(limit):.6f}, phase {np.angle(limit) / math.pi:+.2f} pi")
    CHECK_CLOSE(np.angle(limit) / math.pi, 0.25 * np.sign(a), 1e-14, "principal root phase +-pi/4")
    CHECK_CLOSE(abs(limit), math.sqrt(math.pi), 1e-14, "|Fresnel| = sqrt(pi/|a|)")

example("8.3", "The symmetric split is third order per step")
rng = np.random.default_rng(8)
def random_hermitian(n):
    z = rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))
    return (z + z.conj().T) / 4
T_op, V_op = random_hermitian(6), random_hermitian(6)
H_op = T_op + V_op
print("6x6 random Hermitian T and V (seed 8); U = exp(-i eps (T + V))")
print("    eps     |U - Lie|     ratio   |U - Strang|   ratio   |U - Strang| / |BCH term|")
prev = None
for eps in (0.2, 0.1, 0.05, 0.025):
    u = linalg.expm(-1j * eps * H_op)
    lie = linalg.expm(-1j * eps * V_op) @ linalg.expm(-1j * eps * T_op)
    half = linalg.expm(-0.5j * eps * V_op)
    strang = half @ linalg.expm(-1j * eps * T_op) @ half
    a_m, b_m = -1j * eps * V_op, -1j * eps * T_op
    bch = (aqm.commutator(b_m, aqm.commutator(b_m, a_m)) / 12
           - aqm.commutator(a_m, aqm.commutator(a_m, b_m)) / 24)
    e_lie, e_str = np.linalg.norm(u - lie, 2), np.linalg.norm(u - strang, 2)
    rel = e_str / np.linalg.norm(bch, 2)
    if prev is None:
        print(f"  {eps:5.3f}   {e_lie:.4e}             {e_str:.4e}            {rel:.4f}")
    else:
        print(f"  {eps:5.3f}   {e_lie:.4e}   {prev[0] / e_lie:.3f}   {e_str:.4e}   {prev[1] / e_str:.3f}    {rel:.4f}")
    if prev is not None:
        last_ratios = (prev[0] / e_lie, prev[1] / e_str)
    prev = (e_lie, e_str, rel)
CHECK_CLOSE(last_ratios[0], 4.0, 0.05, "Lie split local error O(eps^2): ratio 4")
CHECK_CLOSE(last_ratios[1], 8.0, 0.05, "Strang split local error O(eps^3): ratio 8")
CHECK(abs(rel - 1) < 0.02, "Strang error = leading BCH commutator term to 2%% at eps = 0.025: %.4f", rel)
t_total = 1.0
glob = []
for n in (10, 20, 40):
    eps = t_total / n
    half = linalg.expm(-0.5j * eps * V_op)
    step = half @ linalg.expm(-1j * eps * T_op) @ half
    glob.append(np.linalg.norm(linalg.expm(-1j * t_total * H_op) - np.linalg.matrix_power(step, n), 2))
print(f"global error at t = 1, N = 10, 20, 40 Strang steps: {glob[0]:.4e} {glob[1]:.4e} {glob[2]:.4e}"
      f"   ratios {glob[0] / glob[1]:.3f} {glob[1] / glob[2]:.3f}")
CHECK_CLOSE(glob[1] / glob[2], 4.0, 0.02, "global Strang error is O(eps^2)")

example("8.4", "The action of a polygon")
def polygon_action(path_pts, t, potential=None):
    """Sum over slices of m(dx)^2/(2 eps) - eps (V(x_k) + V(x_k+1))/2."""
    n = len(path_pts) - 1
    eps = t / n
    dx = np.diff(path_pts)
    s = np.sum(dx**2) / (2 * eps)
    if potential is not None:
        v = potential(path_pts)
        s -= eps * np.sum(v[:-1] + v[1:]) / 2
    return float(s)
print("free particle, t = 1: straight line from 0 to 1, and x(s) = s + 0.1 sin(2 pi s)")
s_wiggle = 0.5 + 0.01 * math.pi**2
print(f"   N    straight line   wiggly path    S_N - S      ratio      (continuum S = {s_wiggle:.6f})")
errs = []
for n in (4, 8, 16, 32, 64):
    s = np.linspace(0.0, 1.0, n + 1)
    s_line = polygon_action(s, 1.0)
    s_wig = polygon_action(s + 0.1 * np.sin(2 * np.pi * s), 1.0)
    errs.append(s_wig - s_wiggle)
    ratio = f"{errs[-2] / errs[-1]:.4f}" if len(errs) > 1 else ""
    print(f"  {n:3d}    {s_line:.10f}    {s_wig:.6f}    {errs[-1]:+.4e}   {ratio}".rstrip())
    CHECK_CLOSE(s_line, 0.5, 1e-14, "polygon action of the straight line is exact")
CHECK_CLOSE(errs[-2] / errs[-1], 4.0, 1e-3, "polygon action converges as eps^2")
CHECK_CLOSE(s_wiggle, 0.598696, 5e-7, "S = 1/2 + 0.01 pi^2")

example("8.5", "Two slits as two families of paths")
d, t1, t2 = 2.0, 1.0, 5.0
print(f"source at 0 (t = 0), point slits at +-{d / 2:g} (t = {t1:g}), screen at t = {t1 + t2:g}")
xs = np.linspace(-20.0, 20.0, 400001)
amp = (aqm.free_propagator(xs, d / 2, t2) * aqm.free_propagator(d / 2, 0.0, t1)
       + aqm.free_propagator(xs, -d / 2, t2) * aqm.free_propagator(-d / 2, 0.0, t1))
inten = np.abs(amp) ** 2
single = np.abs(aqm.free_propagator(xs, d / 2, t2) * aqm.free_propagator(d / 2, 0.0, t1)) ** 2
pred = 4 * single * np.cos(d * xs / (2 * t2)) ** 2
CHECK(np.max(np.abs(inten - pred)) < 1e-14, "intensity = 4 |K K|^2 cos^2(d x/(2 t2))")
zeros_idx = np.where((inten[1:-1] < inten[:-2]) & (inten[1:-1] < inten[2:]))[0] + 1
zeros = xs[zeros_idx]
spacing = np.diff(zeros)
print(f"dark fringes at x = " + ", ".join(f"{z:+.4f}" for z in zeros))
print(f"fringe spacing {spacing.mean():.4f}   2 pi hbar t2/(m d) = {2 * math.pi * t2 / d:.4f}")
CHECK(np.max(np.abs(spacing - 2 * math.pi * t2 / d)) < 2e-4, "fringe spacing 2 pi t2/d")
CHECK_CLOSE(zeros[len(zeros) // 2], math.pi * t2 / d, 2e-4, "first dark fringe at pi t2/d")
print(f"intensity at x = 0: {inten[200000]:.6f} = 4 x single-slit {single[200000]:.6f}")
CHECK_CLOSE(inten[200000], 4 * single[200000], 1e-14, "bright centre: 4x one path")

example("8.6", "Slicing the free particle: exact for every N")
k0 = aqm.free_propagator(XB, XA, 1.0)
print(f"x_a = {XA}, x_b = {XB}, t = 1: K0 = {k0.real:+.8f} {k0.imag:+.8f}i")
print("      N    K_N                         |K_N/K0 - 1|")
worst = 0.0
for n in (1, 2, 3, 10, 100, 1000):
    kn = aqm.time_sliced_kernel(XB, XA, 1.0, n)
    r = abs(kn / k0 - 1)
    worst = max(worst, r)
    print(f"   {n:4d}    {kn.real:+.8f} {kn.imag:+.8f}i   {'below 1e-12' if r < 1e-12 else f'{r:.1e}'}")
CHECK(worst < 1e-12, "free kernels compose exactly (1e-12), got %.1e", worst)
CHECK_CLOSE(abs(k0) ** 2, 1 / (2 * math.pi), 1e-14, "|K0|^2 = 1/(2 pi t)")
CHECK_CLOSE(np.angle(k0), -math.pi / 4 + 0.32, 1e-14, "phase -pi/4 + (x_b - x_a)^2/2")

# ============================================================================
# 8.2 Quadratic Lagrangians: the oscillator exactly
# ============================================================================

example("8.7", "The classical action and its stationarity")
tt = np.linspace(0.0, 1.0, 20001)
x_cl = np.sin(tt) / math.sin(1.0)
lag = 0.5 * (np.cos(tt) / math.sin(1.0)) ** 2 - 0.5 * x_cl**2
s_quad = float(np.sum((lag[1:] + lag[:-1]) / 2) * (tt[1] - tt[0]))
s_cl = float(aqm.oscillator_classical_action(1.0, 0.0, 1.0))
print("oscillator (omega = 1), x_a = 0 at t = 0 to x_b = 1 at t = 1: x_cl(s) = sin s/sin 1")
print(f"S_cl: closed form cot(1)/2 = {s_cl:.8f}   trapezoid along x_cl: {s_quad:.8f}")
CHECK_CLOSE(s_cl, 0.5 / math.tan(1.0), 1e-15, "S_cl = cot(1)/2")
CHECK_CLOSE(s_cl, 0.32105, 5e-6, "S_cl = 0.32105")
CHECK_CLOSE(s_quad, s_cl, 1e-8, "quadrature of L along the classical path")
print("   a      S[x_cl + a sin(pi s)]    S_cl + a^2 (pi^2 - 1)/4")
for a in (-0.2, -0.1, 0.1, 0.2):
    pth = x_cl + a * np.sin(np.pi * tt)
    vel = np.cos(tt) / math.sin(1.0) + a * np.pi * np.cos(np.pi * tt)
    lg = 0.5 * vel**2 - 0.5 * pth**2
    sa = float(np.sum((lg[1:] + lg[:-1]) / 2) * (tt[1] - tt[0]))
    pr = s_cl + a * a * (math.pi**2 - 1) / 4
    print(f"  {a:+4.1f}   {sa:.8f}               {pr:.8f}")
    CHECK_CLOSE(sa, pr, 1e-8, "no linear term in a: the classical path is stationary")

example("8.8", "Mehler's kernel solves the Schrodinger equation")
km = aqm.mehler_kernel(XB, XA, 1.0)
print(f"K(x_b = {XB}, 1; x_a = {XA}, 0) = {km.real:+.8f} {km.imag:+.8f}i,  |K|^2 = {abs(km) ** 2:.8f}")
CHECK_CLOSE(km.real, 0.38208135, 5e-9, "Mehler real part")
CHECK_CLOSE(km.imag, -0.20773251, 5e-9, "Mehler imaginary part")
dt, dxx = 1e-4, 1e-3
dk_dt = (aqm.mehler_kernel(XB, XA, 1.0 + dt) - aqm.mehler_kernel(XB, XA, 1.0 - dt)) / (2 * dt)
d2k = (aqm.mehler_kernel(XB + dxx, XA, 1.0) - 2 * km + aqm.mehler_kernel(XB - dxx, XA, 1.0)) / dxx**2
resid = 1j * dk_dt - (-0.5 * d2k + 0.5 * XB**2 * km)
print(f"|i dK/dt - (-K''/2 + x_b^2 K/2)| = {abs(resid):.1e}  (finite differences, steps 1e-4 and 1e-3)")
CHECK(abs(resid) < 1e-6, "Mehler satisfies the Schrodinger equation (1e-6)")
print("   t       |K_Mehler/K_0 - 1|")
small = []
for t in (0.1, 0.05, 0.025):
    r = abs(aqm.mehler_kernel(XB, XA, t) / aqm.free_propagator(XB, XA, t) - 1)
    small.append(r)
    print(f"  {t:5.3f}   {r:.4e}")
CHECK(small[0] / small[1] > 1.9 and small[1] / small[2] > 1.9, "K_Mehler -> K_0 as t -> 0")
print(f"|K|^2 = 1/(2 pi sin 1) = {1 / (2 * math.pi * math.sin(1.0)):.8f}")
CHECK_CLOSE(abs(km) ** 2, 1 / (2 * math.pi * math.sin(1.0)), 1e-14, "|K|^2 = 1/(2 pi sin t)")

example("8.9", "Slicing the oscillator: an O(eps^2) error")
print(f"oscillator, omega = 1, t = 1: Mehler K = {km.real:+.8f} {km.imag:+.8f}i")
print("     N    |K_N - K_Mehler|    ratio    |K_N - K_lattice|")
errors, kns = [], {}
for n in (10, 20, 40, 80, 160):
    k_n = aqm.time_sliced_kernel(XB, XA, 1.0, n, omega=1.0)
    kns[n] = k_n
    eps = 1.0 / n
    w_lat = math.acos(1 - eps**2 / 2) / eps
    m_lat = math.sin(w_lat * eps) / (w_lat * eps)
    k_lat = aqm.mehler_kernel(XB, XA, 1.0, omega=w_lat, mass=m_lat)
    errors.append(abs(k_n - km))
    ratio = f"{errors[-2] / errors[-1]:.4f}" if len(errors) > 1 else "      "
    lat = abs(k_n - k_lat)
    print(f"   {n:3d}    {errors[-1]:.4e}        {ratio}   {'below 1e-12' if lat < 1e-12 else lat}")
    CHECK(lat < 1e-12, "N = %d: K_N = lattice Mehler kernel (1e-12)", n)
CHECK_CLOSE(errors[-2] / errors[-1], 4.0, 1e-3, "error ratio 80 -> 160 is 4")
rich = (4 * kns[160] - kns[80]) / 3
print(f"Richardson (4 K_160 - K_80)/3 = {rich.real:+.8f} {rich.imag:+.8f}i,  |error| {abs(rich - km):.1e}")
CHECK(abs(rich - km) < 1e-9, "Richardson-extrapolated sliced kernel = Mehler (1e-9)")

example("8.10", "The lattice oscillator behind the slices")
print("   N    omega~ - 1     eps^2/24       M - 1          -eps^2/6")
for n in (10, 20, 40):
    eps = 1.0 / n
    w_lat = math.acos(1 - eps**2 / 2) / eps
    m_lat = math.sin(w_lat * eps) / (w_lat * eps)
    print(f"  {n:3d}   {w_lat - 1:.6e}   {eps**2 / 24:.6e}   {m_lat - 1:+.6e}   {-eps**2 / 6:+.6e}")
    CHECK_CLOSE((w_lat - 1) / (eps**2 / 24), 1.0, 0.003, "omega~ = 1 + eps^2/24 + ...")
    CHECK_CLOSE((m_lat - 1) / (-eps**2 / 6), 1.0, 0.003, "M = 1 - eps^2/6 + ...")
dw = 1e-5
dk_dw = (aqm.mehler_kernel(XB, XA, 1.0, omega=1 + dw) - aqm.mehler_kernel(XB, XA, 1.0, omega=1 - dw)) / (2 * dw)
dk_dm = (aqm.mehler_kernel(XB, XA, 1.0, mass=1 + dw) - aqm.mehler_kernel(XB, XA, 1.0, mass=1 - dw)) / (2 * dw)
coef = dk_dw / 24 - dk_dm / 6
print(f"predicted K_N - K = eps^2 (dK/domega/24 - dK/dm/6) = eps^2 ({coef.real:+.6f} {coef.imag:+.6f}i)")
actual = (kns[160] - km) * 160**2
print(f"measured (K_160 - K) N^2                           =       ({actual.real:+.6f} {actual.imag:+.6f}i)")
CHECK(abs(actual - coef) < 2e-3 * abs(coef), "error constant predicted from omega~ and M (0.2%%)")
print(f"|coefficient| = {abs(coef):.6f}  -> |K_N - K| ~ {abs(coef):.4f}/N^2")

example("8.11", "Half a period is a parity flip")
x, h = aqm.grid(800, 20.0)
ham = aqm.fd_hamiltonian(0.5 * x**2, h)
psi0 = np.exp(-(x - 2.0) ** 2) * (1 + 0.3 * x)
psi0 = psi0 / math.sqrt(aqm.norm_on_grid(psi0, h))
psi_pi = aqm.evolve(ham, psi0, math.pi)
fid = abs(np.vdot(-1j * psi0[::-1], psi_pi) * h)
phase = np.angle(np.vdot(psi0[::-1], psi_pi) * h)
lev = linalg.eigvalsh(ham)[:4]
print(f"grid: 800 points on [-10, 10], h = {h:.5f}; packet exp(-(x - 2)^2)(1 + 0.3 x)")
print(f"|<-i psi(-x)|psi(pi)>| = {fid:.5f}   phase of <psi(-x)|psi(pi)> = {phase / math.pi:+.4f} pi")
print("grid levels E_0..E_3: " + ", ".join(f"{e:.6f}" for e in lev))
CHECK_CLOSE(fid, 1.0, 1e-3, "overlap with -i psi(-x) is 1")
CHECK_CLOSE(sig(phase / math.pi, 4), -0.4996, 1e-9, "phase -0.4996 pi")
CHECK_CLOSE(phase / math.pi, -0.5, 1e-3, "phase -pi/2")
CHECK(np.all(lev < np.arange(4) + 0.5), "grid levels lie below n + 1/2")
w_exact = np.exp(-1j * np.pi * (np.arange(6) + 0.5))
print("exp(-i pi (n + 1/2)), n = 0..5: " + ", ".join(("+i" if w.imag > 0 else "-i") for w in w_exact))
CHECK(np.allclose(w_exact, -1j * (-1.0) ** np.arange(6)), "exp(-i pi(n + 1/2)) = -i (-1)^n")

example("8.12", "The Maslov phase past each focal point")
print("   t     nu   arg(K_N e^{-iS_cl})/pi (N = 400)   Mehler -1/4 - nu/2   |K_N - K|")
for t in (1.0, 3.0, 3.3, 4.0, 5.0, 7.0):
    kn = aqm.time_sliced_kernel(XB, XA, t, 400, omega=1.0)
    kmt = aqm.mehler_kernel(XB, XA, t)
    s_t = float(aqm.oscillator_classical_action(XB, XA, t))
    ph = np.angle(kn * np.exp(-1j * s_t)) / math.pi
    nu = math.floor(t / math.pi)
    want = -0.25 - nu / 2
    ph = ph - 2 * round((ph - want) / 2)
    print(f"  {t:3.1f}    {nu}    {ph:+.5f}                         {want:+.2f}              {abs(kn - kmt):.1e}")
    CHECK_CLOSE(ph, want, 2e-4, f"t = {t}: Maslov phase")
    CHECK(abs(kn - kmt) < 1e-4, "t = %g: sliced = Mehler with nu (1e-4)", t)
k4 = aqm.time_sliced_kernel(XB, XA, 4.0, 400, omega=1.0)
CHECK_CLOSE(sig(abs(k4 - aqm.mehler_kernel(XB, XA, 4.0)), 2), 6.2e-6, 1e-9, "t = 4: 6.2e-6")

# ============================================================================
# 8.3 Imaginary time
# ============================================================================

example("8.13", "The Euclidean kernel as a sum over levels")
psis_b = hermite_functions(80, np.array([XB, 0.0]))
psis_a = hermite_functions(80, np.array([XA, 0.0]))
print("  tau    x_b    x_a    closed form K_E      sum n = 0..80        all positive")
for tau in (0.5, 3.0):
    weights = np.exp(-tau * (np.arange(81) + 0.5))
    for j, (xb, xa) in enumerate(((XB, XA), (0.0, 0.0))):
        ke = float(aqm.euclidean_oscillator_kernel(xb, xa, tau))
        ks = float(np.sum(weights * psis_b[:, j] * psis_a[:, j]))
        CHECK_CLOSE(ke, ks, 1e-13, "Mehler (Euclidean) = spectral sum")
        if j == 0:
            xg = np.linspace(-6, 6, 241)
            pos = bool(np.all(aqm.euclidean_oscillator_kernel(xg[:, None], xg[None, :], tau) > 0))
            CHECK(pos, "K_E > 0 everywhere")
        print(f"  {tau:3.1f}   {xb:+4.1f}   {xa:+4.1f}   {ke:.10f}         {ks:.10f}         "
              f"{'yes' if pos else 'no'}" if j == 0 else
              f"  {tau:3.1f}   {xb:+4.1f}   {xa:+4.1f}   {ke:.10f}         {ks:.10f}")
ke3 = float(aqm.euclidean_oscillator_kernel(0.0, 0.0, 3.0))
pred = math.exp(-1.5) * hermite_functions(0, np.array([0.0]))[0, 0] ** 2
print(f"tau = 3, x = 0: K_E = {ke3:.6f}; ground-state term e^(-3/2) psi_0(0)^2 = {pred:.6f}")
CHECK_CLOSE(ke3 / pred, 1.0, 0.01, "long tau: ground state dominates (1%)")

example("8.14", "The partition function from closed paths")
beta = 2.0
z_closed = 1 / (2 * math.sinh(beta / 2))
z_levels = sum(math.exp(-beta * (n + 0.5)) for n in range(80))
xq = np.linspace(-12, 12, 4801)
z_trace = float(np.sum(aqm.euclidean_oscillator_kernel(xq, xq, beta)) * (xq[1] - xq[0]))
db = 1e-4
lnz = lambda b: -math.log(2 * math.sinh(b / 2))
e_num = -(lnz(beta + db) - lnz(beta - db)) / (2 * db)
e_mean = 0.5 / math.tanh(beta / 2)
print(f"beta = 2 (hbar omega = 1):")
print(f"  Z = 1/(2 sinh 1) = {z_closed:.8f}   sum of e^(-beta E_n) = {z_levels:.8f}"
      f"   integral of K_E(x, x; beta) dx = {z_trace:.8f}")
print(f"  <E> = coth(1)/2 = {e_mean:.8f}   -d ln Z/d beta (finite difference) = {e_num:.8f}")
CHECK_CLOSE(z_closed, z_levels, 1e-15, "Z = level sum")
CHECK_CLOSE(z_trace, z_closed, 1e-12, "Z = trace of the Euclidean kernel")
CHECK_CLOSE(z_closed, 0.42546, 5e-6, "Z = 0.42546")
CHECK_CLOSE(e_mean, 0.65652, 5e-6, "<E> = 0.65652")
CHECK_CLOSE(e_num, e_mean, 1e-8, "<E> = -d ln Z / d beta")
n_occ = 1 / math.expm1(beta)
print(f"  <E> = 1/2 + 1/(e^beta - 1) = 0.5 + {n_occ:.8f}: zero point plus Bose occupation")
CHECK_CLOSE(0.5 + n_occ, e_mean, 1e-15, "Planck form")

example("8.15", "E_0 from the transfer matrix")
print("Euclidean transfer matrix, V = x^2/2, grid 301 points on [-8, 8]:")
print("   dtau    E_0 = -ln(lambda_0)/dtau   arccosh(1 + dtau^2/2)/(2 dtau)   E_0 - 1/2    ratio")
errs = []
for dtau in (0.4, 0.2, 0.1, 0.05):
    _, energies = aqm.transfer_matrix_spectrum(harmonic, dtau, k=2)
    lattice = math.acosh(1 + dtau**2 / 2) / (2 * dtau)
    errs.append(energies[0] - 0.5)
    ratio = f"{errs[-2] / errs[-1]:.4f}" if len(errs) > 1 else ""
    print(f"   {dtau:4.2f}   {energies[0]:.10f}               {lattice:.10f}"
          f"                   {errs[-1]:+.4e}   {ratio}".rstrip())
    CHECK_CLOSE(energies[0], lattice, 2e-10, f"dtau = {dtau}: transfer matrix = lattice closed form")
CHECK_CLOSE(errs[-1], -0.05**2 / 48, 5e-8, "E_0 - 1/2 = -dtau^2/48")
CHECK_CLOSE(errs[-2] / errs[-1], 4.0, 0.01, "error ratio 4")

example("8.16", "The whole lattice ladder at a coarse step")
dtau = 0.5
lam, en = aqm.transfer_matrix_spectrum(harmonic, dtau, k=4)
w_t = math.acosh(1 + dtau**2 / 2) / dtau
print(f"dtau = 0.5: omega~ = arccosh(1.125)/0.5 = {w_t:.8f}")
print("   n    E_n (transfer matrix)   (n + 1/2) omega~   n + 1/2")
for n in range(4):
    print(f"   {n}    {en[n]:.8f}              {(n + 0.5) * w_t:.8f}         {n + 0.5}")
    CHECK_CLOSE(en[n], (n + 0.5) * w_t, 1e-8, f"E_{n} = (n + 1/2) omega~")
e0_exp = 0.5 - dtau**2 / 48
print(f"E_0 = {en[0]:.5f};  1/2 - dtau^2/48 = {e0_exp:.6f};  with + 3 dtau^4/1280: {e0_exp + 3 * dtau**4 / 1280:.6f}")
CHECK_CLOSE(sig(en[0], 5), 0.49493, 1e-12, "E_0(0.5) = 0.49493")
CHECK_CLOSE(math.acosh(1.125), en[0], 1e-8, "arccosh(1.125) = E_0(0.5)")
CHECK_CLOSE(e0_exp, 0.494792, 5e-7, "expansion 0.494792")
print(f"spacing E_1 - E_0 = {en[1] - en[0]:.6f}: even, but below 1")
CHECK_CLOSE(en[1] - en[0], w_t, 1e-8, "spacing omega~")

example("8.17", "E_0 from the partition function")
print("   beta   N    Z = Tr T^N (dtau = 0.025)   exact Z          -ln(Tr T^N)/beta   exact -ln Z/beta")
for beta in (1.0, 2.0, 5.0, 10.0, 20.0):
    n = int(round(beta / 0.025))
    z_tm = aqm.transfer_matrix_partition_function(harmonic, beta, n)
    z_ex = 1 / (2 * math.sinh(beta / 2))
    f = -math.log(z_tm) / beta
    corr = 0.5 + math.log1p(-math.exp(-beta)) / beta
    print(f"  {beta:5.1f}  {n:3d}    {z_tm:.8e}             {z_ex:.8e}   {f:.6f}           {corr:.6f}")
    w_lat = math.acosh(1 + 0.025**2 / 2) / 0.025
    CHECK_CLOSE(z_tm / (1 / (2 * math.sinh(beta * w_lat / 2))), 1.0, 1e-9, "Tr T^N = lattice Z")
    CHECK_CLOSE(-math.log(z_ex) / beta, corr, 1e-14, "-ln Z/beta = 1/2 + ln(1 - e^-beta)/beta")
    CHECK_CLOSE(f, corr, 5e-5, "transfer matrix free energy to O(dtau^2)")
z200 = aqm.transfer_matrix_partition_function(harmonic, 2.0, 200)
z200_lat = 1 / (2 * math.sinh(100 * math.acosh(1 + 0.01**2 / 2)))
print(f"beta = 2, dtau = 0.01: Tr T^200 = {z200:.7f} = lattice 1/(2 sinh(beta omega~/2)) = {z200_lat:.7f};"
      f" Z = {1 / (2 * math.sinh(1.0)):.7f}")
CHECK_CLOSE(z200, z200_lat, 1e-8, "Tr T^200 = lattice Z")
CHECK_CLOSE(sig(z200, 7), 0.4254614, 1e-12, "0.4254614")
CHECK_CLOSE(z200, 1 / (2 * math.sinh(1.0)), 1e-5, "Tr T^200 = Z to O(dtau^2)")

example("8.18", "The ground-state density from closed paths")
xg, hg = aqm.grid(301, 16.0)
tmat = aqm.euclidean_transfer_matrix(harmonic, xg, 0.025)
lam_all, vec = np.linalg.eigh(tmat)
print("  beta   K_E(0,0)/Z closed form   transfer matrix (dtau = 0.025)   classical sqrt(beta/(2 pi))")
for beta in (0.5, 2.0, 10.0):
    n = int(round(beta / 0.025))
    tp = (vec * lam_all**n) @ vec.T
    r_tm = tp[150, 150] / np.trace(tp) / hg
    r_ex = math.sqrt(math.tanh(beta / 2) / math.pi)
    r_cl = math.sqrt(beta / (2 * math.pi))
    print(f"  {beta:4.1f}   {r_ex:.6f}                 {r_tm:.6f}                         {r_cl:.6f}")
    CHECK_CLOSE(r_ex, float(aqm.euclidean_oscillator_kernel(0.0, 0.0, beta)) * 2 * math.sinh(beta / 2), 1e-13,
                "K_E(0,0)/Z = sqrt(tanh(beta/2)/pi)")
    CHECK_CLOSE(r_tm, r_ex, 5e-5, "transfer matrix agrees to O(dtau^2)")
    if beta == 10.0:
        CHECK_CLOSE(sig(r_ex, 6), 0.564164, 1e-12, "0.564164")
        CHECK_CLOSE(sig(r_tm, 6), 0.564186, 1e-12, "0.564186")
print(f"beta -> infinity: |psi_0(0)|^2 = 1/sqrt(pi) = {1 / math.sqrt(math.pi):.6f}")
CHECK_CLOSE(1 / math.sqrt(math.pi), 0.564190, 5e-7, "1/sqrt(pi)")

example("8.19", "Tunneling as an imaginary-time path")
a = 3.0
dw_pot = lambda x: aqm.double_well_potential(x, a)
tau_g = np.linspace(-40, 40, 160001)
kink = a * np.tanh(tau_g / 2)
kdot = (a / 2) / np.cosh(tau_g / 2) ** 2
s_e = float(np.sum(0.5 * kdot**2 + dw_pot(kink)) * (tau_g[1] - tau_g[0]))
print(f"double well V = (x^2 - a^2)^2/(8 a^2), a = 3: kink x(tau) = a tanh(tau/2)")
print(f"Euclidean action of the kink: {s_e:.8f}   S_0 = 2a^2/3 = {2 * a * a / 3:.8f}")
CHECK_CLOSE(s_e, 2 * a * a / 3, 1e-9, "kink action = 2a^2/3")
resid = np.max(np.abs(kdot - np.sqrt(2 * dw_pot(kink))))
CHECK(resid < 1e-12, "kink obeys dx/dtau = sqrt(2V): zero Euclidean energy")
_, en_dw = aqm.transfer_matrix_spectrum(dw_pot, 0.05, length=20.0, n_points=401, k=2)
lev_dw = aqm.grid_energies(dw_pot, 22.0, 3000, 2)
inst = aqm.double_well_splitting_instanton(a)
corr = inst * (1 - 71 / (72 * 6.0))
print(f"splitting E_1 - E_0: transfer matrix (dtau = 0.05) {en_dw[1] - en_dw[0]:.6f}   grid {lev_dw[1] - lev_dw[0]:.6f}")
print(f"instanton (4a/sqrt pi) e^(-2a^2/3) = {inst:.6f};  with (1 - 71/(72 S_0)): {corr:.6f}")
print(f"E_0: transfer matrix {en_dw[0]:.6f}   grid (Richardson) {lev_dw[0]:.6f}")
CHECK_CLOSE(en_dw[1] - en_dw[0], lev_dw[1] - lev_dw[0], 2e-5, "transfer matrix splitting = grid splitting")
CHECK_CLOSE(inst, 0.016782, 5e-7, "instanton 0.016782")
CHECK_CLOSE(corr / (lev_dw[1] - lev_dw[0]), 1.0, 0.04, "corrected instanton within 4%")

# ============================================================================
# 8.4 Stationary phase and the limits
# ============================================================================

example("8.20", "Stationary phase for a Bessel function")
print("J_0(lam) = (1/2 pi) integral of exp(i lam cos theta) over theta")
print("    lam      J_0 (scipy)      stationary phase   difference    next term")
for lam_ in (10.0, 100.0, 1000.0):
    j0 = special.j0(lam_)
    sp = math.sqrt(2 / (math.pi * lam_)) * math.cos(lam_ - math.pi / 4)
    nxt = math.sqrt(2 / (math.pi * lam_)) * math.sin(lam_ - math.pi / 4) / (8 * lam_)
    print(f"  {lam_:6.0f}   {j0:+.8f}     {sp:+.8f}        {j0 - sp:+.2e}     {nxt:+.2e}")
    CHECK(abs(j0 - sp - nxt) < 0.2 * lam_**-2.5, "lam = %g: remainder O(lam^-5/2)", lam_)
th = np.linspace(0, 2 * np.pi, 20001)[:-1]
j0q = float(np.mean(np.cos(10.0 * np.cos(th))))
CHECK_CLOSE(j0q, special.j0(10.0), 1e-13, "J_0(10) by quadrature of the integral")

example("8.21", "The Van Vleck determinant rebuilds the kernel")
dd = 1e-4
def s_of(xb, xa, t):
    return float(aqm.oscillator_classical_action(xb, xa, t))
print("   t    d2S/dx_a dx_b     -1/sin t       |K_vV - K_Mehler|")
for t in (1.0, 4.0):
    mixed = (s_of(XB + dd, XA + dd, t) - s_of(XB + dd, XA - dd, t)
             - s_of(XB - dd, XA + dd, t) + s_of(XB - dd, XA - dd, t)) / (4 * dd * dd)
    nu = math.floor(t / math.pi)
    k_vv = (math.sqrt(abs(mixed) / (2 * math.pi)) * np.exp(-1j * math.pi / 4 - 1j * math.pi * nu / 2)
            * np.exp(1j * s_of(XB, XA, t)))
    diff = abs(k_vv - aqm.mehler_kernel(XB, XA, t))
    print(f"  {t:3.1f}   {mixed:+.6f}        {-1 / math.sin(t):+.6f}       {diff:.1e}")
    CHECK_CLOSE(mixed, -1 / math.sin(t), 1e-6, "mixed derivative -1/sin t")
    CHECK(diff < 1e-7, "Van Vleck kernel = Mehler (1e-7)")
    if t == 1.0:
        vv1 = abs(mixed) / (2 * math.pi)
print(f"t = 1: |S_ab|/(2 pi) = {vv1:.5f} = |K|^2 = {abs(km) ** 2:.5f}")
CHECK_CLOSE(sig(-1 / math.sin(1.0), 6), -1.18840, 1e-12, "-1.18840")
CHECK_CLOSE(sig(vv1, 5), 0.18914, 1e-12, "0.18914")
CHECK_CLOSE(vv1, abs(km) ** 2, 1e-8, "Van Vleck = |K|^2")

example("8.22", "Typical paths are rough")
rng = np.random.default_rng(2026)
n_paths = 4000
print(f"Brownian bridges from 0 to 0 in tau = 1, {n_paths} samples, seed 2026")
print("     N    sum (dx)^2          (N-1)/N   sum (dx)^2/(2 eps)   (N-1)/2   |dx|/eps")
for n in (10, 100, 1000):
    eps = 1.0 / n
    inc = rng.standard_normal((n_paths, n)) * math.sqrt(eps)
    inc -= inc.sum(axis=1, keepdims=True) / n          # pin the end: bridge increments
    q = np.sum(inc**2, axis=1)
    mq, sq = q.mean(), q.std(ddof=1) / math.sqrt(n_paths)
    kin = q / (2 * eps)
    speed = np.mean(np.abs(inc)) / eps
    print(f"  {n:5d}    {mq:.4f} +- {sq:.4f}   {(n - 1) / n:.4f}    {kin.mean():9.2f}"
          f"          {(n - 1) / 2:7.1f}   {speed:6.1f}")
    CHECK(abs(mq - (n - 1) / n) < 4 * sq, "N = %d: quadratic variation (N-1)/N within 4 sigma", n)
    CHECK(abs(speed / math.sqrt(2 * (n - 1) / (math.pi * n) / eps) - 1) < 0.02,
          "N = %d: mean |dx|/eps = sqrt(2(1 - 1/N)/(pi eps))", n)

example("8.23", "Midpoint against prepoint for A = lambda x")
lam_g = 1.0
k_gauge = np.exp(1j * lam_g * (XB**2 - XA**2) / 2) * aqm.free_propagator(XB, XA, 1.0)
print("lambda = 1, t = 1: exact kernel e^{i lambda (x_b^2 - x_a^2)/2} K0")
print("      N    |K_mid/K - 1|    |K_pre/K|    (1 - lambda eps)^(-(N-1)/2)")
for n in (10, 100, 1000):
    k_mid = aqm.time_sliced_kernel(XB, XA, 1.0, n, gauge_slope=lam_g, rule="midpoint")
    k_pre = aqm.time_sliced_kernel(XB, XA, 1.0, n, gauge_slope=lam_g, rule="prepoint")
    r_mid = abs(k_mid / k_gauge - 1)
    pre = abs(k_pre / k_gauge)
    fac = (1 - lam_g / n) ** (-(n - 1) / 2)
    print(f"   {n:4d}    {'below 1e-10' if r_mid < 1e-10 else f'{r_mid:.1e}'}      {pre:.5f}      {fac:.5f}")
    CHECK(r_mid < 1e-10, "N = %d: midpoint exact", n)
    CHECK_CLOSE(pre, fac, 1e-10, f"N = {n}: prepoint factor")
print(f"N -> infinity: e^(lambda t/2) = {math.exp(0.5):.5f}")
CHECK_CLOSE(sig(fac, 6), 1.64831, 1e-12, "1.64831")
CHECK_CLOSE(math.exp(0.5), 1.64872, 5e-6, "1.64872")

# ============================================================================
# Exercise answers
# ============================================================================
print("\n--- Exercise answers")
# 8.2 spreading at t = 5, 10
for t, want in ((5.0, math.sqrt(7.25)), (10.0, math.sqrt(26.0))):
    s = math.sqrt(1 + (t / 2) ** 2)
    print(f"8.2: sigma({t:g}) = {s:.4f}")
    CHECK_CLOSE(s, want, 1e-14, "spreading")
CHECK_CLOSE(math.sqrt(7.25), 2.6926, 5e-5, "2.6926")
CHECK_CLOSE(math.sqrt(26.0), 5.0990, 5e-5, "5.0990")
# 8.3 SI magnitude of the free kernel, electron, 1 ns
from scipy import constants as sc
k_si = math.sqrt(sc.m_e / (2 * math.pi * sc.hbar * 1e-9))
print(f"8.3: |K0| electron, t = 1 ns: {k_si:.4e} 1/m; spreading length sqrt(hbar t/m) = {math.sqrt(sc.hbar * 1e-9 / sc.m_e):.4e} m")
CHECK_CLOSE(k_si / 1e6, 1.1725, 5e-4, "1.17e6 per metre")
CHECK_CLOSE(math.sqrt(sc.hbar * 1e-9 / sc.m_e) * 1e6, 0.3402, 5e-4, "0.34 micrometre")
# 8.6 the polygon action with N = 4
s4 = np.linspace(0, 1, 5)
p4 = polygon_action(s4 + 0.1 * np.sin(2 * np.pi * s4), 1.0)
print(f"8.6: N = 4 polygon action of s + 0.1 sin(2 pi s): {p4:.4f} (continuum {s_wiggle:.6f})")
CHECK_CLOSE(p4, 0.58, 1e-12, "0.58")
# 8.8 the composition by quadrature with a convergence factor
yq = np.linspace(-120, 120, 480001)
for delta in (1e-2, 1e-3):
    integrand = (aqm.free_propagator(XB, yq, 0.5) * aqm.free_propagator(yq, XA, 0.5) * np.exp(-delta * yq**2))
    comp = np.sum(integrand) * (yq[1] - yq[0])
    print(f"8.8: delta = {delta:g}: integral = {comp.real:+.6f} {comp.imag:+.6f}i, |minus K0| = {abs(comp - k0):.2e}")
    if delta == 1e-3:
        CHECK(abs(comp - k0) < 2e-3, "composition converges to K0")
        e3 = abs(comp - k0)
    else:
        e2 = abs(comp - k0)
CHECK_CLOSE(e2 / e3, 10.0, 0.5, "error proportional to delta")
# 8.10/8.11 second variation for t = 4
print(f"8.11: t = 4, eta = a sin(pi s/4): second variation a^2 (t/4)((pi/t)^2 - 1) = {4 / 4 * ((math.pi / 4) ** 2 - 1):.4f} a^2")
CHECK_CLOSE((math.pi / 4) ** 2 - 1, -0.3831, 5e-5, "-0.3831")
# 8.14 prediction at N = 320
k320 = aqm.time_sliced_kernel(XB, XA, 1.0, 320, omega=1.0)
print(f"8.14: |K_320 - K| = {abs(k320 - km):.4e} (prediction 1.5503e-06/4 = {1.5503e-06 / 4:.4e})")
CHECK_CLOSE(abs(k320 - km) / 3.8758e-7, 1.0, 1e-3, "N = 320 error")
# 8.16 Morse index of the sliced action
for t, want in ((1.0, 0), (4.0, 1), (7.0, 2)):
    n = 400
    eps = t / n
    hess = (np.diag(np.full(n - 1, 2 / eps - eps)) - np.diag(np.full(n - 2, 1 / eps), 1)
            - np.diag(np.full(n - 2, 1 / eps), -1))
    neg = int(np.sum(linalg.eigvalsh(hess) < 0))
    print(f"8.16: t = {t:g}: negative eigenvalues of the sliced action's Hessian: {neg} (nu = {want})")
    CHECK(neg == want, "Morse index = Maslov index at t = %g", t)
# 8.17 high temperature
zb = 1 / (2 * math.sinh(0.05))
print(f"8.17: beta = 0.1: Z = {zb:.5f}, classical 1/beta = 10, (1/beta)(1 - beta^2/24) = {10 * (1 - 0.01 / 24):.5f}")
CHECK_CLOSE(zb, 9.99583, 5e-6, "Z(0.1)")
CHECK_CLOSE(10 * (1 - 0.01 / 24), zb, 1e-5, "first quantum correction")
# 8.19 grid failure at small dtau (the first version of the course function; the current one raises)
_, e_small = first_version_transfer_matrix_spectrum(harmonic, 0.001, k=1)
try:
    aqm.transfer_matrix_spectrum(harmonic, 0.001, k=1)
    CHECK(False, "aqm.transfer_matrix_spectrum raises at dtau = 0.001")
except ValueError:
    CHECK(True, "aqm.transfer_matrix_spectrum raises at dtau = 0.001")
lat_small = math.acosh(1 + 0.001**2 / 2) / (2 * 0.001)
print(f"8.19: dtau = 0.001 on the 301-point grid: E_0 = {e_small[0]:.6f}, lattice closed form {lat_small:.6f}")
CHECK(abs(e_small[0] - lat_small) > 1e-3, "the grid fails when sqrt(dtau) ~ h")
x301, h301 = aqm.grid(301, 16.0)
print(f"      h = {h301:.5f}, sqrt(dtau) = {math.sqrt(0.001):.5f}, e^(-2 pi^2 dtau/h^2) = {math.exp(-2 * math.pi**2 * 0.001 / h301**2):.1e}")
# 8.21 the dtau^4 term
e05 = math.acosh(1.125)
print(f"8.20: 1/2 - dtau^2/48 + 3 dtau^4/1280 at 0.5: {0.5 - 0.25 / 48 + 3 * 0.0625 / 1280:.6f}; exact {e05:.6f}")
CHECK_CLOSE(0.5 - 0.25 / 48 + 3 * 0.0625 / 1280, 0.494938, 5e-7, "0.494938")
CHECK(abs(0.5 - 0.25 / 48 + 3 * 0.0625 / 1280 - e05) < 1e-5, "dtau^4 term closes most of the gap")
CHECK_CLOSE(math.acosh(1 + 0.3**2 / 2), 2 * math.asinh(0.15), 1e-15, "arccosh(1 + u^2/2) = 2 asinh(u/2)")
# 8.22 quartic oscillator
quart = lambda x: np.asarray(x, dtype=float) ** 4
e_q = []
for dtau in (0.02, 0.01):
    _, eq = aqm.transfer_matrix_spectrum(quart, dtau, length=10.0, n_points=401, k=1)
    e_q.append(eq[0])
e_rich = (4 * e_q[1] - e_q[0]) / 3
e_grid = aqm.grid_energies(quart, 10.0, 2000, 1)[0]
print(f"8.21: V = x^4: E_0(dtau = 0.02) = {e_q[0]:.6f}, E_0(0.01) = {e_q[1]:.6f}, Richardson {e_rich:.6f};"
      f" grid {e_grid:.6f}; 2^(-2/3) x 1.0603621 = {2 ** (-2 / 3) * 1.0603621:.6f}")
CHECK_CLOSE(e_rich, e_grid, 2e-6, "quartic E_0: transfer matrix + Richardson = grid")
CHECK_CLOSE(e_grid, 0.667986, 5e-7, "0.667986")
# 8.23 gap from Z
zb10 = 1 / (2 * math.sinh(5.0))
gap = -math.log(zb10 * math.exp(5.0) - 1) / 10
print(f"8.22: beta = 10: -ln(Z e^(beta/2) - 1)/beta = {gap:.6f}")
CHECK_CLOSE(gap, 1 + math.log1p(-math.exp(-10)) / 10, 1e-12, "gap from Z")
CHECK_CLOSE(gap, 0.999995, 5e-7, "0.999995")
# 8.28 prepoint factors
for n, want in ((10, 1.6066), (100, 1.6446)):
    f = (1 - 1 / n) ** (-(n - 1) / 2)
    print(f"8.26: N = {n}: (1 - 1/N)^(-(N-1)/2) = {f:.4f}")
    CHECK_CLOSE(f, want, 5e-5, "prepoint factor")

sys.exit(book_finish(8))
