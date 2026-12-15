"""Chapter 5 — Adiabatic Evolution and Geometric Phases: the book's examples.

Every number quoted in book/05-geometric-phases.md is printed here and checked
against an independent value (a closed form, a second method or a known
constant). Units: hbar = 1 model units, except the Aharonov-Bohm numbers (SI).
"""

import math, sys
import numpy as np
from scipy import special
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import aqm

PI = math.pi
SX, SY, SZ = aqm.SIGMA_X, aqm.SIGMA_Y, aqm.SIGMA_Z


def wrap(a):
    """Reduce an angle to (-pi, pi]."""
    return float(np.angle(np.exp(1j * a)))


def evolve_states(field, dt, psi0):
    """All states psi_0 ... psi_n under the exact midpoint steps of H = b.sigma."""
    steps = aqm.two_level_step_propagators(field, dt)
    psi = np.empty((len(steps) + 1, 2), complex)
    psi[0] = psi0
    for k, u in enumerate(steps):
        psi[k + 1] = u @ psi[k]
    return psi


def evolve(field, dt, psi0):
    """The final state only."""
    psi = np.asarray(psi0, complex)
    for u in aqm.two_level_step_propagators(field, dt):
        psi = u @ psi
    return psi


def turned_field(omega0, t_turn, n_steps):
    """Field (omega0/2) n(t), n turned from z to x at a constant rate over t_turn."""
    dt = t_turn / n_steps
    ang = 0.5 * PI * (np.arange(n_steps) + 0.5) / n_steps
    field = 0.5 * omega0 * np.column_stack([np.sin(ang), np.zeros(n_steps), np.cos(ang)])
    return field, dt


def turned_field_leak_exact(omega0, t_turn):
    """Rotating-frame (Rabi) closed form for the population that leaves the
    aligned state when the field turns by pi/2 at the constant rate pi/(2T)."""
    rate = 0.5 * PI / t_turn
    big = math.hypot(omega0, rate)
    return (rate / big) ** 2 * math.sin(0.5 * big * t_turn) ** 2


def spin_half_lower(theta, phi):
    """Spin-1/2 state anti-aligned with (theta, phi): (sin theta/2, -e^{i phi} cos theta/2)."""
    return np.array([math.sin(theta / 2), -np.exp(1j * phi) * math.cos(theta / 2)])


def unit(theta, phi):
    return np.array([math.sin(theta) * math.cos(phi), math.sin(theta) * math.sin(phi), math.cos(theta)])


def triangle_solid_angle(a, b, c):
    """Solid angle of the geodesic triangle abc (Van Oosterom-Strackee), signed."""
    num = np.dot(a, np.cross(b, c))
    den = 1 + np.dot(a, b) + np.dot(b, c) + np.dot(c, a)
    return 2 * math.atan2(num, den)


def rodrigues(v, axis, angle):
    """Rotate v about the unit axis by angle."""
    return (v * math.cos(angle) + np.cross(axis, v) * math.sin(angle)
            + axis * np.dot(axis, v) * (1 - math.cos(angle)))


def qwz(m):
    return lambda kx, ky: (np.sin(kx), np.sin(ky), m + np.cos(kx) + np.cos(ky))


def degree_of_dhat(m, n=400):
    """(1/4 pi) int d-hat.(d_x d-hat x d_y d-hat) d^2k by the midpoint rule,
    written with d itself: d.(d_x d x d_y d)/|d|^3."""
    k = -PI + 2 * PI * (np.arange(n) + 0.5) / n
    kx, ky = np.meshgrid(k, k, indexing="ij")
    d = np.array(qwz(m)(kx, ky))
    ddx = np.array([np.cos(kx), 0 * kx, -np.sin(kx)])
    ddy = np.array([0 * kx, np.cos(ky), -np.sin(ky)])
    dens = np.einsum("i...,i...->...", d, np.cross(ddx, ddy, axis=0)) / np.linalg.norm(d, axis=0) ** 3
    return float(dens.sum() * (2 * PI / n) ** 2 / (4 * PI))


# =============================================================================
# 5.1 The adiabatic theorem
# =============================================================================

example("5.1", "Following a turning field")
print("H = (omega0/2) n(t).sigma, omega0 = 1, n turned from z to x in time T; start aligned")
print("     T    steps    P(still aligned)   1 - P")
for t_turn, n_steps in ((1.0, 2000), (10.0, 4000), (100.0, 20000)):
    field, dt = turned_field(1.0, t_turn, n_steps)
    psi = evolve(field, dt, np.array([1, 0], complex))
    p_stay = abs(np.vdot(aqm.spin_half_along(PI / 2, 0.0), psi)) ** 2
    print(f"  {t_turn:5.0f}  {n_steps:6d}    {p_stay:.8f}       {1 - p_stay:.3e}")
    CHECK_CLOSE(1 - p_stay, turned_field_leak_exact(1.0, t_turn), 1e-7,
                f"T = {t_turn}: leakage = rotating-frame Rabi formula")
CHECK(1 - p_stay < 1e-3, "T = 100: the spin follows the field to better than 1e-3")

example("5.2", "Two identities of the instantaneous basis")
theta0, phi0, h = 1.0, 0.4, 1e-5
up = aqm.spin_half_along(theta0, phi0)
dn = spin_half_lower(theta0, phi0)
d_up = (aqm.spin_half_along(theta0, phi0 + h) - aqm.spin_half_along(theta0, phi0 - h)) / (2 * h)
ham = lambda ph: 0.5 * sum(c * s for c, s in zip(unit(theta0, ph), aqm.PAULI))
d_ham = (ham(phi0 + h) - ham(phi0 - h)) / (2 * h)
nn = np.vdot(up, d_up)
mn = np.vdot(dn, d_up)
rhs = np.vdot(dn, d_ham @ up) / (0.5 - (-0.5))
print(f"theta = 1, phi = 0.4, field along (theta, phi), E = +-1/2; derivatives in phi:")
print(f"  <+|d+>          = {nn.real:+.8f} {nn.imag:+.8f}i   (i sin^2(theta/2) = {math.sin(theta0 / 2) ** 2:+.8f}i)")
print(f"  <-|d+>          = {mn.real:+.8f} {mn.imag:+.8f}i")
print(f"  <-|dH|+>/(E+ - E-) = {rhs.real:+.8f} {rhs.imag:+.8f}i")
CHECK(abs(nn.real) < 1e-9, "<n|dn> is purely imaginary")
CHECK_CLOSE(nn.imag, math.sin(theta0 / 2) ** 2, 1e-9, "<+|d_phi +> = i sin^2(theta/2)")
CHECK(abs(mn - rhs) < 1e-9, "<m|dn> = <m|dH|n>/(E_n - E_m)")
CHECK_CLOSE(abs(mn), 0.5 * math.sin(theta0), 1e-9, "|<-|d_phi +>| = sin(theta)/2")

example("5.3", "The Berry connection of spin 1/2")
print("gauge (cos theta/2, e^{i phi} sin theta/2); A_phi = i<+|d_phi +>, A_theta = i<+|d_theta +>")
print("  theta      A_phi (finite diff)  -sin^2(theta/2)   A_theta")
for th in (PI / 6, PI / 3, PI / 2, 2 * PI / 3):
    s0 = aqm.spin_half_along(th, 0.3)
    a_phi = (1j * np.vdot(s0, (aqm.spin_half_along(th, 0.3 + h) - aqm.spin_half_along(th, 0.3 - h)) / (2 * h))).real
    a_th = (1j * np.vdot(s0, (aqm.spin_half_along(th + h, 0.3) - aqm.spin_half_along(th - h, 0.3)) / (2 * h))).real
    print(f"  {th:.6f}   {a_phi:+.8f}          {-math.sin(th / 2) ** 2:+.8f}       {a_th:+.1e}".replace("-0.0e+00", "+0.0e+00"))
    CHECK_CLOSE(a_phi, -math.sin(th / 2) ** 2, 1e-9, f"A_phi at theta = {th:.4f}")
    CHECK(abs(a_th) < 1e-12, "A_theta = 0 in this gauge")
print(f"  loop at theta = pi/3: 2 pi A_phi = {-2 * PI * math.sin(PI / 6) ** 2:+.8f} = -Omega/2 = -pi/2")
CHECK_CLOSE(-2 * PI * math.sin(PI / 6) ** 2, -PI / 2, 1e-15, "2 pi A_phi = -pi/2 at theta = pi/3")

example("5.4", "Leakage from the turning field")
print("omega0 = 1, turn by pi/2 at rate W = pi/(2T); eta = W/(2 omega0) at every instant")
print("     T    1-P numerical   Rabi closed form   envelope W^2/(omega0^2+W^2)   (2 eta)^2")
leak_factor = {}
for t_turn, n_steps in ((5.0, 4000), (20.0, 8000), (50.0, 10000), (200.0, 40000)):
    field, dt = turned_field(1.0, t_turn, n_steps)
    psi = evolve(field, dt, np.array([1, 0], complex))
    leak = 1 - abs(np.vdot(aqm.spin_half_along(PI / 2, 0.0), psi)) ** 2
    rate = 0.5 * PI / t_turn
    env = rate**2 / (1 + rate**2)
    print(f"  {t_turn:5.0f}   {leak:.4e}      {turned_field_leak_exact(1.0, t_turn):.4e}"
          f"         {env:.4e}                {rate**2:.4e}")
    CHECK_CLOSE(leak, turned_field_leak_exact(1.0, t_turn), 1e-7, f"T = {t_turn}: Rabi formula")
    CHECK(leak <= env * (1 + 1e-6), "leakage below the envelope")
    CHECK(leak <= rate**2, "leakage below (2 eta)^2")
    leak_factor[t_turn] = leak / env
print("  interference factor sin^2(Omega T/2) = (1-P)/envelope: "
      + ", ".join(f"T = {t:g}: {f:.3f}" for t, f in leak_factor.items()))
CHECK(leak_factor[50.0] < 0.02, "T = 50: the boundary terms nearly cancel")
CHECK(all(0.245 <= leak_factor[t] <= 0.325 for t in (5.0, 20.0, 200.0)),
      "T = 5, 20, 200: interference factor about 0.25 to 0.32")

example("5.5", "Doubling a box suddenly or slowly")
x = np.linspace(0, 1, 20001)
f = np.sqrt(2) * np.sin(PI * x) * np.sin(PI * x / 2)       # sqrt(2/L) sqrt(1/L), L = 1
ov1 = float(np.sum((f[1:] + f[:-1]) / 2) * (x[1] - x[0]))
f2 = np.sqrt(2) * np.sin(PI * x) * np.sin(PI * x)
ov2 = float(np.sum((f2[1:] + f2[:-1]) / 2) * (x[1] - x[0]))
n_odd = np.arange(1, 4_000_001, 2, dtype=float)
p_odd = 32 / (PI**2 * (n_odd**2 - 4) ** 2)
p_total = 0.5 + p_odd.sum()
e_mean = 0.5 * 1 + float(np.sum(p_odd * n_odd**2 / 4))      # in units of E1, E_n' = n^2 E1/4
print("ground state of a box of width L, wall moved to 2L; energies in units of E1 = pi^2/(2L^2)")
print(f"  sudden:    P(new n=1) = {ov1**2:.5f}  (32/(9 pi^2) = {32 / (9 * PI**2):.5f}),"
      f"  P(new n=2) = {ov2**2:.5f}")
print(f"             sum of P_n = {p_total:.7f}, mean energy = {e_mean:.7f} E1 (unchanged)")
print(f"  adiabatic: P(new n=1) = 1, energy E1/4 = {0.25:.2f} E1; work done on the wall = 0.75 E1")
CHECK_CLOSE(ov1**2, 32 / (9 * PI**2), 1e-7, "sudden P1 = 32/(9 pi^2)")
CHECK_CLOSE(32 / (9 * PI**2), 0.36025, 5e-6, "32/(9 pi^2) = 0.36025")
CHECK_CLOSE(ov2**2, 0.5, 1e-7, "sudden P2 = 1/2")
CHECK_CLOSE(p_total, 1.0, 1e-7, "probabilities sum to 1")
CHECK_CLOSE(e_mean, 1.0, 1e-6, "sudden: mean energy stays E1")

example("5.6", "A gap that closes defeats slowness")
print("alpha = 0.01 (slow), t in [-800, 800], 800000 steps; P = probability of jumping the gap")
print("     V      2V (min gap)  eta at crossing   P numerical   exp(-2 pi V^2/alpha)")
for v in (0.0, 0.02, 0.05, 0.1):
    p_num = aqm.landau_zener_numerical(v, 0.01, t_max=800.0, n_steps=800000)
    p_lz = math.exp(-2 * PI * v**2 / 0.01)
    eta = 0.01 / (8 * v * v) if v > 0 else math.inf
    print(f"  {v:5.2f}     {2 * v:5.2f}        {eta:9.4f}        {p_num:.6f}      {p_lz:.6f}")
    CHECK_CLOSE(p_num, p_lz, 1e-5, f"V = {v}: Landau-Zener")

# =============================================================================
# 5.2 Landau-Zener
# =============================================================================

example("5.7", "Diabatic and adiabatic states")
v, alpha = 0.5, 1.0
print("H = (alpha t/2) sigma_z + V sigma_x, alpha = 1, V = 0.5")
print("     t     E-          E+        gap      weight of lower state on |up>")
for t in (-4.0, -1.0, 0.0, 1.0, 4.0):
    e, vec = np.linalg.eigh(0.5 * alpha * t * SZ + v * SX)
    w = abs(vec[0, 0]) ** 2
    w_exact = 0.5 * (1 - alpha * t / math.sqrt(alpha**2 * t**2 + 4 * v**2))
    print(f"  {t:+5.1f}  {e[0]:+.6f}  {e[1]:+.6f}  {e[1] - e[0]:.6f}   {w:.6f}")
    CHECK_CLOSE(e[1] - e[0], math.sqrt(alpha**2 * t**2 + 4 * v**2), 1e-12, "gap = sqrt(alpha^2 t^2 + 4V^2)")
    CHECK_CLOSE(w, w_exact, 1e-12, "weight (1 - alpha t/sqrt(...))/2")

example("5.8", "The adiabatic parameter at the crossing")
e, vec = np.linalg.eigh(v * SX)
hdot = 0.5 * alpha * SZ
me = abs(np.vdot(vec[:, 0], hdot @ vec[:, 1]))
eta = me / (e[1] - e[0]) ** 2
print(f"V = 0.5, alpha = 1, t = 0: gap = {e[1] - e[0]:.6f}, |<-|dH/dt|+>| = {me:.6f}")
print(f"  eta = |<-|dH/dt|+>|/gap^2 = {eta:.6f}   (alpha/(8V^2) = {alpha / (8 * v * v):.6f})")
print(f"  P = exp(-pi/(4 eta)) = {math.exp(-PI / (4 * eta)):.6f}   (exp(-2 pi V^2/alpha) = {math.exp(-2 * PI * v * v / alpha):.6f})")
print(f"  eta = 0.1: P = exp(-pi/0.4) = {math.exp(-PI / 0.4):.4e}")
CHECK_CLOSE(me, 0.5, 1e-14, "|<-|dH|+>| = alpha/2")
CHECK_CLOSE(eta, 0.5, 1e-14, "eta = alpha/(8V^2)")
CHECK_CLOSE(math.exp(-PI / (4 * eta)), aqm.landau_zener_probability(v, alpha), 1e-14, "two forms agree")
CHECK_CLOSE(math.exp(-PI / (4 * eta)), 0.2079, 5e-5, "P = 0.2079")
CHECK_CLOSE(math.exp(-PI / 0.4), 3.882e-4, 5e-8, "eta = 0.1: P = 3.882e-4")
CHECK(math.exp(-PI / 2) / math.exp(-PI / 0.4) > 500, "a factor 5 in eta: more than 500 in P")

example("5.9", "The fast limit and first-order perturbation theory")
s_f, c_f = special.fresnel(1e6)            # int_0^x cos(pi t^2/2), x large: -> 1/2 each
fres = 2 * 2 * (c_f**2 + s_f**2)           # |int e^{i pi u^2/2} du|^2 over the whole line = 2
print(f"|int exp(i alpha t^2/2) dt|^2 = (2 pi/alpha) x {fres / 2:.5f}  (Fresnel integrals)")
print("  x = 2 pi V^2/alpha   1 - P = 1 - e^-x   first order = x   ratio")
for xx in (0.01, 0.1, 0.5, 1.0, 2.0, 5.0):
    exact = 1 - math.exp(-xx)
    print(f"      {xx:5.2f}             {exact:.6f}          {xx:5.2f}      {xx / exact:.4f}")
CHECK_CLOSE(fres / 2, 1.0, 1e-6, "Fresnel: |int e^{i pi u^2/2}|^2 = 2")
v_fast = 0.04
p_fast = aqm.landau_zener_numerical(v_fast, 1.0, t_max=80.0, n_steps=160000)
print(f"  integrated, V = 0.04, alpha = 1: 1 - P = {1 - p_fast:.6f}; x = {2 * PI * v_fast**2:.6f};"
      f" 1 - e^-x = {1 - math.exp(-2 * PI * v_fast**2):.6f}")
CHECK_CLOSE(1 - p_fast, 1 - math.exp(-2 * PI * v_fast**2), 2e-5, "fast sweep: 1 - P = 1 - e^-x")
CHECK_CLOSE(1 - p_fast, 2 * PI * v_fast**2, 2e-4, "fast sweep: 1 - P ~ x (first order)")

example("5.10", "Integrating through the crossing")
print("alpha = 1, t in [-80, 80], 160000 exact midpoint steps; P = upper adiabatic population")
print("     V    P numerical    exp(-2 pi V^2/alpha)   difference")
d80 = []
for v_ in (0.1, 0.3, 0.5):
    p_num = aqm.landau_zener_numerical(v_, 1.0, t_max=80.0, n_steps=160000)
    p_lz = math.exp(-2 * PI * v_**2)
    print(f"  {v_:4.1f}    {p_num:.8f}     {p_lz:.8f}         {p_num - p_lz:+.1e}")
    CHECK_CLOSE(p_num, p_lz, 1e-5, f"V = {v_}: P = exp(-2 pi V^2/alpha)")
    d80.append(p_num - p_lz)
d_half = [aqm.landau_zener_numerical(v_, 1.0, 80.0, 320000) - aqm.landau_zener_numerical(v_, 1.0, 80.0, 160000)
          for v_ in (0.1, 0.3, 0.5)]
d_long = [aqm.landau_zener_numerical(v_, 1.0, 160.0, 320000) - math.exp(-2 * PI * v_**2) for v_ in (0.1, 0.3, 0.5)]
print("  halving dt changes P by   " + "  ".join(f"{d:+.1e}" for d in d_half))
print("  T = 160: P - formula      " + "  ".join(f"{d:+.1e}" for d in d_long))
CHECK(max(abs(d) for d in d_half) < 1e-9, "step error below 1e-9")
CHECK(abs(d_long[2]) < 0.2 * 1.5304e-06, "doubling T shrinks the V = 0.5 difference more than fivefold")
shrink = [abs(a80 / a160) for a80, a160 in zip(d80, d_long)]
print("  doubling the interval shrinks the differences by factors " + ", ".join(f"{r:.1f}" for r in shrink))
CHECK(all(3 <= r <= 11.5 for r in shrink), "shrink factors between 3 and 11")

example("5.11", "Reading out in the diabatic basis")
print("V = 0.3, alpha = 1, dt = 0.001, start in the lower adiabatic state at -T")
print("     T    P adiabatic    P diabatic = |<up|psi(T)>|^2   diabatic - exp(-2 pi V^2)   2 sqrt(P(1-P)) V/(alpha T)")
p_lz = math.exp(-2 * PI * 0.09)
for t_max in (20.0, 40.0, 80.0):
    n = int(round(2 * t_max / 0.001))
    dt = 2 * t_max / n
    tm = -t_max + dt * (np.arange(n) + 0.5)
    field = np.column_stack([np.full(n, 0.3), np.zeros(n), 0.5 * tm])
    _, v0 = np.linalg.eigh(-0.5 * t_max * SZ + 0.3 * SX)
    _, v1 = np.linalg.eigh(0.5 * t_max * SZ + 0.3 * SX)
    psi = evolve(field, dt, v0[:, 0])
    p_ad = abs(np.vdot(v1[:, 1], psi)) ** 2
    p_di = abs(psi[0]) ** 2
    bound = 2 * math.sqrt(p_lz * (1 - p_lz)) * 0.3 / t_max
    print(f"  {t_max:4.0f}    {p_ad:.6f}       {p_di:.6f}                    {p_di - p_lz:+.2e}"
          f"                   {bound:.2e}")
    CHECK_CLOSE(p_ad, p_lz, 3e-4, f"T = {t_max}: adiabatic read-out")
    CHECK(abs(p_di - p_lz) <= 1.02 * bound, "diabatic read-out error within 2 sqrt(P(1-P)) V/(alpha T)")
    CHECK(abs(p_di - p_lz) >= 0.5 * bound, "and of that order")
    if t_max == 20.0:
        err20 = abs(p_ad - p_lz)
CHECK(abs(p_ad - p_lz) < err20, "adiabatic read-out improves with T")

# =============================================================================
# 5.3 Berry's phase
# =============================================================================

example("5.12", "Two gauges, one phase")
theta = PI / 3
n_loop = 2000
phis = 2 * PI * np.arange(n_loop) / n_loop
dphi = 2 * PI / n_loop


def loop_integral(state):
    tot = 0.0
    for ph in phis:
        s0 = state(ph)
        ds = (state(ph + h) - state(ph - h)) / (2 * h)
        tot += (1j * np.vdot(s0, ds)).real * dphi
    return tot


north = lambda ph: aqm.spin_half_along(theta, ph)
south = lambda ph: np.exp(-1j * ph) * aqm.spin_half_along(theta, ph)
g_n, g_s = loop_integral(north), loop_integral(south)
print("spin 1/2 around the cone theta = pi/3, closed loop integral of A_phi:")
print(f"  north gauge (cos, e^(i phi) sin):    {g_n:+.8f}   (-pi(1 - cos theta) = {-PI * (1 - math.cos(theta)):+.8f})")
print(f"  south gauge (e^(-i phi) cos, sin):   {g_s:+.8f}   (+pi(1 + cos theta) = {PI * (1 + math.cos(theta)):+.8f})")
print(f"  difference {g_s - g_n:.8f} = 2 pi; e^(i gamma) equal: {abs(np.exp(1j * g_n) - np.exp(1j * g_s)) < 1e-8}")
CHECK_CLOSE(g_n, -PI / 2, 1e-8, "north gauge: -pi/2")
CHECK_CLOSE(g_s, 3 * PI / 2, 1e-8, "south gauge: +3 pi/2")
CHECK_CLOSE(g_s - g_n, 2 * PI, 1e-8, "gauges differ by 2 pi")

example("5.13", "Berry flux through a cap and through the sphere")
n_th, n_ph = 90, 180
th_grid = np.linspace(0, PI, n_th + 1)
ph_grid = 2 * PI * np.arange(n_ph + 1) / n_ph
st = aqm.spin_half_along(th_grid[:, None], ph_grid[None, :])          # (n_th+1, n_ph+1, 2)
flux = np.zeros((n_th, n_ph))
for i in range(n_th):
    for j in range(n_ph):
        loop = np.array([st[i, j], st[i + 1, j], st[i + 1, j + 1], st[i, j + 1]])
        flux[i, j] = aqm.berry_phase_bargmann(loop)
cap = flux[th_grid[1:] <= PI / 3 + 1e-12].sum()
whole = flux.sum()
print(f"spin 1/2 aligned state, {n_th} x {n_ph} plaquettes, each a 4-state Bargmann loop:")
print(f"  flux through the cap theta < pi/3:  {cap:+.8f}   (-Omega/2 = -pi/2 = {-PI / 2:+.8f})")
print(f"  flux through the whole sphere:      {whole:+.8f}   (-2 pi = {-2 * PI:+.8f})")
print(f"  largest single plaquette phase:     {np.abs(flux).max():.2e}")
boundary = aqm.berry_phase_cone(PI / 3, n_ph)
print(f"  Bargmann phase of the boundary loop: {boundary:+.8f}   (N = {n_ph} points on theta = pi/3)")
CHECK_CLOSE(cap, boundary, 1e-12, "lattice Stokes: plaquette sum = boundary loop, exactly")
CHECK_CLOSE(cap, -PI / 2, 2e-4, "cap flux = -Omega/2 up to the 1/N^2 polygon error")
CHECK_CLOSE(whole, -2 * PI, 1e-10, "sphere flux = -2 pi (monopole of strength 1/2)")
CHECK(np.abs(flux).max() < 0.01, "plaquettes are small")

example("5.14", "Parallel transport and the Foucault pendulum")
lat = math.radians(48.85)                          # Paris
print("tangent vector carried around a circle of colatitude theta by minimal rotations:")
print("   latitude    N      rotation (deg)   Omega = 2 pi (1 - cos theta) (deg)   360 - rotation")
for lat_deg, n in ((48.85, 1000), (48.85, 4000), (90.0 - 60.0, 2000)):
    th_c = math.radians(90.0 - lat_deg)
    pts = [unit(th_c, 2 * PI * k / n) for k in range(n + 1)]
    v0 = np.array([math.cos(th_c), 0.0, -math.sin(th_c)])            # local south (theta-hat)
    vec = v0.copy()
    for k in range(n):
        ax = np.cross(pts[k], pts[k + 1])
        sn = np.linalg.norm(ax)
        vec = rodrigues(vec, ax / sn, math.atan2(sn, np.dot(pts[k], pts[k + 1])))
    rot = math.atan2(np.dot(pts[0], np.cross(v0, vec)), np.dot(v0, vec)) % (2 * PI)
    omega_cap = 2 * PI * (1 - math.cos(th_c))
    poly = sum(triangle_solid_angle(np.array([0, 0, 1.0]), pts[k], pts[k + 1]) for k in range(n))
    print(f"   {lat_deg:6.2f}  {n:5d}    {math.degrees(rot):11.6f}        {math.degrees(omega_cap):11.6f}"
          f"                   {360 - math.degrees(rot):10.6f}")
    CHECK_CLOSE(rot, poly % (2 * PI), 1e-9, "holonomy = solid angle of the geodesic polygon")
    CHECK(abs(rot - omega_cap) < 30 / n**2, "holonomy -> Omega as 1/N^2")
sid_day = 23.9345
print(f"  Foucault, Paris: plane turns 360 sin(lat) = {360 * math.sin(lat):.2f} deg per sidereal day"
      f" = {360 * math.sin(lat) / sid_day:.2f} deg/hour")
CHECK_CLOSE(360 - math.degrees(2 * PI * (1 - math.cos(PI / 2 - lat))), 360 * math.sin(lat), 1e-9,
            "360 - Omega = 360 sin(latitude)")

example("5.15", "The Bargmann product around a cone")
print("spin 1/2 around the cone theta = pi/3 (solid angle Omega = pi):")
print("     N    gamma_N        gamma_N + pi/2   error ratio")
errs = []
for n in (8, 16, 32, 64, 128):
    g = aqm.berry_phase_cone(PI / 3, n)
    errs.append(g + PI / 2)
    ratio = f"{errs[-2] / errs[-1]:.3f}" if len(errs) > 1 else ""
    print(f"  {n:4d}   {g:+.8f}    {errs[-1]:+.3e}       {ratio}".rstrip())
CHECK_CLOSE(errs[-1], 0.0, 3e-4, "N = 128: gamma = -pi/2")
CHECK_CLOSE(errs[-2] / errs[-1], 4.0, 0.01, "O(1/N^2): ratio 4")

example("5.16", "The geodesic polygon")
print("gamma_N against -1/2 the solid angle of the geodesic polygon through the N field directions:")
print("     N    gamma_N         -Omega_polygon/2    |difference| < 1e-14")
for n in (3, 8, 128):
    g = aqm.berry_phase_cone(PI / 3, n)
    pts = [unit(PI / 3, 2 * PI * k / n) for k in range(n)]
    om = sum(triangle_solid_angle(np.array([0, 0, 1.0]), pts[k], pts[(k + 1) % n]) for k in range(n))
    print(f"  {n:4d}   {g:+.10f}   {-om / 2:+.10f}     {abs(g + om / 2) < 1e-14}")
    CHECK_CLOSE(g, -om / 2, 1e-12, f"N = {n}: gamma_N = -Omega_polygon/2")
a, b, c = unit(0.3, 0.1), unit(1.2, 2.0), unit(2.0, -1.0)
tri = np.array([aqm.spin_half_along(0.3, 0.1), aqm.spin_half_along(1.2, 2.0), aqm.spin_half_along(2.0, -1.0)])
g3 = aqm.berry_phase_bargmann(tri)
print(f"  three arbitrary directions: gamma_3 = {g3:+.10f}, -Omega_triangle/2 = {-triangle_solid_angle(a, b, c) / 2:+.10f}")
CHECK_CLOSE(g3, -triangle_solid_angle(a, b, c) / 2, 1e-12, "Pancharatnam triangle")

example("5.17", "Spin j: which phases can be seen")
print("Bargmann phase of |j, m = j> carried around a cone, N = 400; -j Omega reduced to (-pi, pi]")
print("   j     theta     gamma_N       -j Omega      -j Omega (mod 2 pi)")
for j, th, label in ((0.5, PI / 3, "pi/3"), (1.0, PI / 3, "pi/3"), (0.5, PI / 2, "pi/2"), (1.0, PI / 2, "pi/2"),
                     (1.5, PI / 3, "pi/3")):
    g = aqm.berry_phase_cone(th, 400, j=j)
    target = -j * 2 * PI * (1 - math.cos(th))
    print(f"  {j:3.1f}   {label:>5}   {g + 0.0:+.6f}     {target:+.6f}      {wrap(target) + 0.0:+.6f}")
    CHECK(abs(wrap(g - target)) < 1e-4 * max(1, j), "gamma = -j Omega mod 2 pi")

# =============================================================================
# 5.4.1 Cyclic evolution, dynamical phase
# =============================================================================

example("5.18", "A field rotating on a cone")
print("omega0 = 1, cone theta = pi/3, one period T = 2 pi/omega of the exactly cyclic state")
print("  omega   total arg<psi0|psi_T>  dynamical    geometric    -pi(1-cos theta')  geometric + pi/2")
results = {}
for w in (0.1, 0.03, 0.01):
    total, dyn, geo, cos_tp = aqm.rotating_field_phases(1.0, w, PI / 3)
    big = math.sqrt(1 - 2 * w * math.cos(PI / 3) + w * w)            # |omega0 n - omega z|
    cos_exact = (math.cos(PI / 3) - w) / big
    aa = -PI * (1 - cos_exact)
    results[w] = (total, dyn, geo, cos_exact, big)
    print(f"  {w:5.2f}      {total:+.6f}        {dyn:+11.5f}   {geo:+.6f}     {aa:+.6f}         {geo + PI / 2:+.5f}")
    CHECK_CLOSE(cos_tp, cos_exact, 1e-12, "cos theta' of the cyclic state")
    CHECK_CLOSE(total, wrap(PI - 0.5 * big * 2 * PI / w), 2e-5, "total = pi - E'T")
    CHECK_CLOSE(geo, aa, 4e-6, "geometric = -pi(1 - cos theta') to 3e-6")
CHECK_CLOSE(results[0.01][2] + PI / 2, -PI * 0.01 * math.sin(PI / 3) ** 2, 1e-3,
            "geometric + pi/2 ~ -pi omega sin^2 theta")
print(f"  first-order prediction -pi omega sin^2 theta at omega = 0.01: {-PI * 0.01 * 0.75:+.5f}")

example("5.19", "The dynamical phase dwarfs the geometric one")
print("  omega   dynamical (integrated)   -(omega0 T/2) cos(theta'-theta)   |dynamical/geometric|")
for w in (0.1, 0.03, 0.01):
    total, dyn, geo, cos_exact, big = results[w]
    tp = math.acos(cos_exact)
    dyn_exact = -0.5 * (2 * PI / w) * math.cos(tp - PI / 3)
    print(f"  {w:5.2f}       {dyn:+12.5f}            {dyn_exact:+12.5f}                {abs(dyn / geo):8.1f}")
    CHECK_CLOSE(dyn, dyn_exact, 2e-7, f"omega = {w}: dynamical phase closed form")
    CHECK_CLOSE(wrap(total - dyn), wrap(PI * (1 + cos_exact)), 2e-5, "total - dynamical = pi(1 + cos theta')")
w = 0.01
cos_exact = results[w][3]
period = 2 * PI / w
nst = 20000
dt = period / nst
tm = dt * (np.arange(nst) + 0.5)
fld = 0.5 * np.column_stack([math.sin(PI / 3) * np.cos(w * tm), math.sin(PI / 3) * np.sin(w * tm),
                             np.full(nst, math.cos(PI / 3))])
b_rot = 0.5 * np.array([math.sin(PI / 3), 0.0, math.cos(PI / 3) - w])
_, vv = np.linalg.eigh(sum(cc * ss for cc, ss in zip(b_rot, aqm.PAULI)))
traj = evolve_states(fld, dt, vv[:, 1])
g_traj = aqm.berry_phase_bargmann(traj[:-1:10])
print(f"  omega = 0.01: Bargmann product of 2000 states along the trajectory: {g_traj:+.6f}"
      f" (-pi(1 - cos theta') = {-PI * (1 - cos_exact):+.6f})")
CHECK_CLOSE(g_traj, -PI * (1 - cos_exact), 1e-5, "trajectory Bargmann = Aharonov-Anandan phase")

example("5.20", "Gauge noise from a naive connection")
rng = np.random.default_rng(20)
n = 64
phis64 = 2 * PI * np.arange(n) / n
smooth = aqm.spin_half_along(PI / 3, phis64)
eig = []
for ph in phis64:                                   # eigensolver output: one arbitrary phase per state
    _, vv = np.linalg.eigh(0.5 * sum(c * s for c, s in zip(unit(PI / 3, ph), aqm.PAULI)))
    eig.append(vv[:, 1] * np.exp(2j * PI * rng.random()))
eig = np.array(eig)


def naive(states):        # sum of the linearized connection -Im<psi_k|psi_{k+1} - psi_k>
    nxt = np.roll(states, -1, axis=0)
    return float(-np.sum(np.imag(np.einsum("ki,ki->k", states.conj(), nxt - states))))


print(f"spin 1/2, cone theta = pi/3, N = 64 states; exact -pi/2 = {-PI / 2:+.6f}")
print(f"  linearized sum, smooth gauge:            {naive(smooth):+.6f}")
print(f"  linearized sum, eigensolver phases:      {naive(eig):+.6f}")
print(f"  Bargmann product, smooth gauge:          {aqm.berry_phase_bargmann(smooth):+.6f}")
print(f"  Bargmann product, eigensolver phases:    {aqm.berry_phase_bargmann(eig):+.6f}")
CHECK(abs(naive(smooth) + PI / 2) < 0.05, "linearized sum is close in a smooth gauge")
CHECK(abs(naive(eig) + PI / 2) > 0.5, "linearized sum is gauge noise with random phases")
CHECK(abs(aqm.berry_phase_bargmann(smooth) - aqm.berry_phase_bargmann(eig)) < 1e-12, "Bargmann gauge invariant")

# =============================================================================
# 5.4 Aharonov-Bohm and Chern numbers
# =============================================================================

example("5.21", "An Aharonov-Bohm phase in the laboratory")
area, field_t = 1e-12, 1e-3
flux_wb = field_t * area
phase = aqm.aharonov_bohm_phase(flux_wb)
phi0 = aqm.H_PLANCK / aqm.E_CHARGE
period = phi0 / area
print(f"ring area 1 um^2, B = 1 mT: flux = {flux_wb:.1e} Wb")
print(f"  phase e Phi/hbar = {phase:.4f} rad = 2 pi x {flux_wb / phi0:.5f}")
print(f"  flux quantum h/e = {phi0:.9e} Wb; field period h/(eA) = {period * 1e3:.4f} mT")
CHECK_CLOSE(phase, 2 * PI * flux_wb / 4.135667696e-15, 1e-9, "phase = 2 pi Phi/(h/e)")
CHECK_CLOSE(phase, 1.5193, 5e-5, "phase = 1.5193 rad")
CHECK_CLOSE(phi0, 4.135667696e-15, 1e-24, "h/e exact SI")
CHECK_CLOSE(period * 1e3, 4.1357, 5e-5, "period 4.1357 mT")

def ring_h(nsite, f):
    hm = np.zeros((nsite, nsite), complex)
    for jj in range(nsite):
        hm[(jj + 1) % nsite, jj] = -np.exp(2j * PI * f / nsite)
        hm[jj, (jj + 1) % nsite] = -np.exp(-2j * PI * f / nsite)
    return hm


example("5.22", "Berry's boxed particle")
n_ring, box = 24, 6
print(f"ring of {n_ring} sites; the particle is confined to a box of {box} sites, which is moved")
print("one site at a time around the ring; gamma = -arg prod <u_s|u_s+1> (Bargmann)")
print("     f     box ground energy   gamma          2 pi f (mod 2 pi)")
for f in (0.0, 0.1, 0.25, 0.4):
    hm = ring_h(n_ring, f)
    states, energies = [], []
    for s in range(n_ring):
        idx = [(s + k) % n_ring for k in range(box)]
        e, vv = np.linalg.eigh(hm[np.ix_(idx, idx)])
        u = np.zeros(n_ring, complex)
        u[idx] = vv[:, 0] * np.exp(2j * PI * rng.random())         # arbitrary eigensolver phase
        states.append(u)
        energies.append(e[0])
    g = aqm.berry_phase_bargmann(np.array(states))
    print(f"  {f:5.2f}     {energies[0]:+.8f}      {g:+.6f}      {wrap(2 * PI * f):+.6f}")
    CHECK_CLOSE(energies[0], -2 * math.cos(PI / (box + 1)), 1e-12, "box energy independent of flux")
    CHECK(max(energies) - min(energies) < 1e-12, "same energy at every position")
    CHECK(abs(wrap(g - 2 * PI * f)) < 1e-10, "gamma = 2 pi Phi/Phi0 = q Phi/hbar")

example("5.23", "Chern numbers of the two-band lattice model")
print("d(k) = (sin kx, sin ky, m + cos kx + cos ky), lower band, plaquette products on n x n grids")
print("     m      C (n = 40)    C (n = 10)")
cherns = {}
for m in (-3.0, -1.0, 1.0, 3.0):
    c40 = aqm.chern_number_lattice(qwz(m), n_k=40)
    c10 = aqm.chern_number_lattice(qwz(m), n_k=10)
    cherns[m] = c40
    print(f"  {m:+5.1f}    {round(c40, 9) + 0.0:+.9f}   {round(c10, 9) + 0.0:+.9f}")
    CHECK(abs(c40 - round(c40)) < 1e-9 and abs(c10 - c40) < 1e-9, "integer, grid independent")
CHECK(round(cherns[1.0]) == 1 and round(cherns[-1.0]) == -1, "C = +-1 for m = +-1")
CHECK(round(cherns[3.0]) == 0 and round(cherns[-3.0]) == 0, "C = 0 for |m| = 3")
cu = aqm.chern_number_lattice(qwz(1.0), n_k=40, band=1)
print(f"  upper band, m = +1: C = {cu + 0.0:+.9f}")
CHECK_CLOSE(cu, -1.0, 1e-9, "upper band has the opposite Chern number")

example("5.24", "The degree of the map k -> d-hat")
print("deg = (1/4 pi) int d-hat.(d_x d-hat x d_y d-hat) d^2k, 400 x 400 midpoint rule")
print("     m      degree       -degree    C (plaquettes)")
for m in (-3.0, -1.0, 1.0, 3.0):
    dg = degree_of_dhat(m)
    print(f"  {m:+5.1f}   {dg + 0.0:+.6f}   {-dg + 0.0:+.6f}    {round(cherns[m]) + 0:+d}")
    CHECK(abs(dg - round(dg)) < 1e-4, "degree is an integer")
    CHECK(round(cherns[m]) == -round(dg), "C = -deg")

example("5.25", "The gap must close")
k = -PI + 2 * PI * np.arange(200) / 200
kx, ky = np.meshgrid(k, k, indexing="ij")
print("     m      min gap 2|d|      C (n = 40)")
for m in (-2.5, -1.5, -0.5, 0.5, 1.5, 2.5):
    d = np.array(qwz(m)(kx, ky))
    gap = 2 * np.linalg.norm(d, axis=0).min()
    c = aqm.chern_number_lattice(qwz(m), n_k=40)
    want_gap = 2 * min(abs(m), abs(m - 2), abs(m + 2))
    print(f"  {m:+5.1f}     {gap:.6f}       {round(c) + 0:+d}")
    CHECK_CLOSE(gap, want_gap, 1e-12, "min gap 2 min(|m|, |m-2|, |m+2|) at a high-symmetry point")
    CHECK(round(c) == (0 if abs(m) > 2 else (1 if m > 0 else -1)), "C pattern")
for m in (0.0, 2.0, -2.0):
    d = np.array(qwz(m)(kx, ky))
    CHECK(np.linalg.norm(d, axis=0).min() < 1e-12, "the gap closes at m = %g" % m)

# =============================================================================
print("\n--- Exercise answers")
# =============================================================================

# 5.2: <-|d_phi +> for a field rotating about z
print(f"  5.2  |<-|d+/dt>| = (omega/2) sin theta = {0.5 * math.sin(1.0):.8f} at theta = 1, omega = 1")
CHECK_CLOSE(abs(mn), 0.5 * math.sin(1.0), 1e-9, "Ex 5.2: (omega/2) sin theta")

# 5.3: south gauge connection
s_south = lambda th, ph: np.exp(-1j * ph) * aqm.spin_half_along(th, ph)
a_south = (1j * np.vdot(s_south(PI / 3, 0.3), (s_south(PI / 3, 0.3 + h) - s_south(PI / 3, 0.3 - h)) / (2 * h))).real
print(f"  5.3  south gauge A_phi at theta = pi/3: {a_south:.8f} (cos^2(theta/2) = {math.cos(PI / 6) ** 2:.8f})")
CHECK_CLOSE(a_south, math.cos(PI / 6) ** 2, 1e-9, "Ex 5.3: A' = A + 1 = cos^2(theta/2)")

# 5.4: turning field
t_need = 0.5 * PI / 0.01
big50 = math.hypot(1.0, 0.5 * PI / 50)
print(f"  5.4  (2 eta)^2 = (pi/(2T))^2 < 1e-4 needs T > 50 pi = {t_need:.2f}; at T = 50,"
      f" Omega T/2 = {0.5 * big50 * 50:.4f} = 8 pi {0.5 * big50 * 50 - 8 * PI:+.4f},"
      f" sin^2 = {math.sin(0.5 * big50 * 50) ** 2:.4f}")
CHECK_CLOSE(t_need, 157.08, 5e-5, "Ex 5.4: T = 50 pi")
CHECK_CLOSE(math.sin(0.5 * big50 * 50) ** 2 * (0.5 * PI / 50) ** 2 / big50**2, turned_field_leak_exact(1.0, 50.0),
            1e-15, "Ex 5.4: same as the closed form")

# 5.5: P_3 and the general formula
x3 = np.sqrt(2) * np.sin(PI * x) * np.sin(3 * PI * x / 2)
ov3 = float(np.sum((x3[1:] + x3[:-1]) / 2) * (x[1] - x[0]))
x4 = np.sqrt(2) * np.sin(PI * x) * np.sin(4 * PI * x / 2)
ov4 = float(np.sum((x4[1:] + x4[:-1]) / 2) * (x[1] - x[0]))
print(f"  5.5  P3 = {ov3**2:.6f} (32/(25 pi^2) = {32 / (25 * PI**2):.6f}); P4 = {ov4**2:.1e}")
CHECK_CLOSE(ov3**2, 32 / (25 * PI**2), 1e-7, "Ex 5.5: P3")
CHECK(ov4**2 < 1e-12, "Ex 5.5: P4 = 0")

# 5.6: <2|d_L 1> in a box of width L = 1
xx = np.linspace(0, 1, 200001)
d1 = (np.sqrt(2 / (1 + h)) * np.sin(PI * xx / (1 + h)) - np.sqrt(2 / (1 - h)) * np.sin(PI * xx / (1 - h))) / (2 * h)
g21 = np.sqrt(2) * np.sin(2 * PI * xx) * d1
m21 = float(np.sum((g21[1:] + g21[:-1]) / 2) * (xx[1] - xx[0]))
print(f"  5.6  <2|d_L 1> = {m21:.6f} (L = 1; -4/(3L) = {-4 / 3:.6f}); wall speed u << 9 pi^2/8 = {9 * PI**2 / 8:.3f},"
      f" = {9 * PI / 8:.3f} x the ground-state speed pi/L")
CHECK_CLOSE(m21, -4 / 3, 1e-6, "Ex 5.6: <2|d_L 1> = -4/(3L)")

# 5.7: the 90%-10% window
w_win = 16 * 0.5 / 3
tw = 8 * 0.5 / 3
wgt = 0.5 * (1 + tw / math.sqrt(tw**2 + 1))
print(f"  5.7  weight 0.9 at alpha t = -8V/3; window 16V/(3 alpha) = {w_win:.4f} for V = 0.5; weight at -8V/3: {wgt:.6f}")
CHECK_CLOSE(wgt, 0.9, 1e-12, "Ex 5.7: weight 0.9 at alpha t = -8V/3")

# 5.8: P in terms of the minimum gap and the crossing time
dmin, tc = 2 * 0.5, 2 * 0.5 / 1.0
print(f"  5.8  exp(-(pi/2) Delta tau_c) = {math.exp(-0.5 * PI * dmin * tc):.6f} for V = 0.5, alpha = 1")
CHECK_CLOSE(math.exp(-0.5 * PI * dmin * tc), math.exp(-PI / 2), 1e-15, "Ex 5.8: same as exp(-2 pi V^2/alpha)")

# 5.9: THEORY exercise 1
p1 = aqm.landau_zener_probability(0.2, 0.5)
a_half = 2 * PI * 0.2**2 / math.log(2)
p1n = aqm.landau_zener_numerical(0.2, 0.5, t_max=160.0, n_steps=320000)
phn = aqm.landau_zener_numerical(0.2, a_half, t_max=160.0, n_steps=320000)
print(f"  5.9  V = 0.2, alpha = 0.5: P = {p1:.4f} (integrated {p1n:.6f}); P = 1/2 at alpha = {a_half:.4f}"
      f" (integrated {phn:.6f})")
CHECK_CLOSE(p1, 0.6049, 5e-5, "Ex 5.9: P = 0.6049")
CHECK_CLOSE(p1n, p1, 5e-5, "Ex 5.9: integration agrees")
CHECK_CLOSE(a_half, 0.3626, 5e-5, "Ex 5.9: alpha_1/2 = 0.3626")
CHECK_CLOSE(phn, 0.5, 5e-5, "Ex 5.9: integrated P = 1/2")

# 5.10: faster than any power
for eta_ in (0.1, 0.05, 0.02):
    print(f"  5.10 eta = {eta_:4.2f}: P = {math.exp(-PI / (4 * eta_)):.3e}, eta^5 = {eta_**5:.3e},"
          f" P/eta^5 = {math.exp(-PI / (4 * eta_)) / eta_**5:.3e}")
CHECK_CLOSE(math.exp(-PI / 0.2), 1.507e-7, 5e-4 * 1.507e-7, "Ex 5.10: eta = 0.05")
CHECK(math.exp(-PI / 0.08) / 0.02**5 < math.exp(-PI / 0.2) / 0.05**5 < math.exp(-PI / 0.4) / 0.1**5,
      "Ex 5.10: P/eta^5 falls")

# 5.11: slower and faster sweeps
p_slow = aqm.landau_zener_probability(0.3, 0.1)
p_fast10 = aqm.landau_zener_probability(0.3, 10.0)
p_fast10n = aqm.landau_zener_numerical(0.3, 10.0, t_max=40.0, n_steps=160000)
print(f"  5.11 V = 0.3: alpha = 0.1: P = {p_slow:.3e}; alpha = 10: P = {p_fast10:.4f} (integrated {p_fast10n:.4f})")
CHECK_CLOSE(p_slow, 3.50e-3, 5e-6, "Ex 5.11: alpha = 0.1")
CHECK_CLOSE(p_fast10n, p_fast10, 1e-4, "Ex 5.11: alpha = 10 integrated")
CHECK_CLOSE(p_fast10, 0.9450, 5e-5, "Ex 5.11: alpha = 10")
CHECK_CLOSE(0.1 / (8 * 0.09), 0.139, 5e-4 / 0.139, "Ex 5.11: eta = 0.139")
CHECK_CLOSE(2 * PI * 0.09 / 10, 0.0565, 1e-4, "Ex 5.11: x = 0.0565")
CHECK_CLOSE(1 - p_fast10, 0.0550, 5e-5, "Ex 5.11: 1 - P = 0.0550")
CHECK(abs((2 * PI * 0.09 / 10) / (1 - p_fast10) - 1) < 0.03, "Ex 5.11: first order within 3%")

# 5.13: Foucault at the pole
print(f"  5.13 pole: 360 deg per sidereal day = {360 / sid_day:.3f} deg/hour; equator: 0; latitude 30: 180 deg per day")
CHECK_CLOSE(360 / sid_day, 15.041, 5e-5, "Ex 5.13: 15.041 deg/h")
CHECK_CLOSE(360 * math.sin(math.radians(30)), 180, 1e-12, "Ex 5.13: 30 deg latitude")

# 5.15: THEORY exercise 4
rng16 = np.random.default_rng(5)
loop64 = aqm.spin_half_along(PI / 3, 2 * PI * np.arange(64) / 64)
reg = loop64 * np.exp(2j * PI * rng16.random(64))[:, None]
g0, g1 = aqm.berry_phase_bargmann(loop64), aqm.berry_phase_bargmann(reg)
print(f"  5.15 N = 64: gamma = {g0:+.8f}; after random phases: {g1:+.8f}")
CHECK(abs(g0 - g1) < 1e-12, "Ex 5.15: regauging leaves the Bargmann phase unchanged")

# 5.16: predict N = 256
g256 = aqm.berry_phase_cone(PI / 3, 256)
print(f"  5.16 N = 256: error predicted {errs[-1] / 4:.3e}, computed {g256 + PI / 2:.3e}; N^2 x error = {256**2 * (g256 + PI / 2):.4f}")
CHECK_CLOSE(g256 + PI / 2, errs[-1] / 4, 0.002 * errs[-1] / 4, "Ex 5.16: error / 4")

# 5.17: first-order expansion of theta'
for w in (0.1, 0.01):
    total, dyn, geo, cos_exact, big = results[w]
    first = -PI / 2 - PI * w * 0.75
    print(f"  5.17 omega = {w}: first order {first:+.6f}, exact {-PI * (1 - cos_exact):+.6f},"
          f" difference {-PI * (1 - cos_exact) - first:+.2e}")
    CHECK(abs(-PI * (1 - cos_exact) - first) < 2 * w * w, "Ex 5.17: second-order remainder")

# 5.18: omega = omega0 cos theta
tot19, dyn19, geo19, c19 = aqm.rotating_field_phases(1.0, 0.5, PI / 3)
print(f"  5.18 omega = omega0 cos theta = 0.5: cos theta' = {abs(c19):.1e}, geometric = {geo19:+.6f} (-pi)")
CHECK(abs(c19) < 1e-12, "Ex 5.18: theta' = pi/2")
CHECK(abs(wrap(geo19 + PI)) < 1e-5, "Ex 5.18: geometric = -pi")

# 5.19: ratio and the precision needed on omega0
ratio = abs(results[0.01][1] / results[0.01][2])
print(f"  5.19 |dyn/geo| at omega = 0.01: {ratio:.1f} (estimate 2 omega0/omega = 200); "
      f"delta omega0/omega0 < 0.01 omega/(pi omega0) = {0.01 * 0.01 / PI:.2e}")
CHECK_CLOSE(ratio, 200, 0.02, "Ex 5.19: ratio ~ 2 omega0/omega")
CHECK_CLOSE(0.01 * 0.01 / PI, 3.18e-5, 5e-3, "Ex 5.19: 3.2e-5")

# 5.20: superconducting ring
phi0_2e = aqm.H_PLANCK / (2 * aqm.E_CHARGE)
print(f"  5.20 h/2e = {phi0_2e:.9e} Wb; field period for 1 um^2: {phi0_2e / area * 1e3:.4f} mT")
CHECK_CLOSE(phi0_2e, 2.067833848e-15, 1e-24, "Ex 5.20: h/2e")
CHECK_CLOSE(phi0_2e / area * 1e3, 2.0678, 5e-5, "Ex 5.20: 2.0678 mT")

# 5.23: jumps of C
for m in (-0.01, 0.01, 1.99, 2.01):
    print(f"  5.23 m = {m:+.2f}: C = {round(aqm.chern_number_lattice(qwz(m), n_k=60)) + 0:+d}")
CHECK(round(aqm.chern_number_lattice(qwz(0.01), n_k=60)) - round(aqm.chern_number_lattice(qwz(-0.01), n_k=60)) == 2,
      "Ex 5.23: C jumps by 2 at m = 0 (two Dirac points)")
CHECK(round(aqm.chern_number_lattice(qwz(1.99), n_k=60)) - round(aqm.chern_number_lattice(qwz(2.01), n_k=60)) == 1,
      "Ex 5.23: C jumps by 1 at m = 2")

# 5.24: coarse grids
coarse = {nk: aqm.chern_number_lattice(qwz(1.0), n_k=nk) for nk in (2, 3, 4, 6)}
print("  5.24 m = 1, n_k = 2, 3, 4, 6: C = " + ", ".join(f"{round(c) + 0:+d}" for c in coarse.values()))
CHECK(round(coarse[2]) == 0 and all(round(coarse[nk]) == 1 for nk in (3, 4, 6)), "Ex 5.24: n_k = 2 fails, 3 suffices")

sys.exit(book_finish(5))
