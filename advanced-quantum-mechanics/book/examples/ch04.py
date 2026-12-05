"""ch04.py - Chapter 4 of the book: Time-Dependent Perturbation Theory and
Fermi's Golden Rule.

Prints the output quoted in book/04-golden-rule.md and checks every number
the chapter states against an independent value: a closed form, a second
method, or a known constant. Units: hbar = 1 in the model calculations,
atomic units for the hydrogenic functions, SI for the emission rates.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import aqm

from scipy import constants as sc
from scipy import integrate, linalg, optimize

SX, SY, SZ = aqm.SIGMA_X, aqm.SIGMA_Y, aqm.SIGMA_Z


def two_level_u(lam, gap, t):
    """Exact propagator of H = [[0, lam], [lam, gap]] by matrix exponential."""
    return linalg.expm(-1j * np.array([[0.0, lam], [lam, gap]]) * t)


def ladder_amplitude(w, weights, times):
    """<0|exp(-iHt)|0> from the eigenvalues w and weights |<0|n>|^2."""
    return np.exp(-1j * np.outer(np.asarray(times), w)) @ weights


# ============================================================================
# 4.1 The interaction picture and the Dyson series
# ============================================================================

example("4.1", "The interaction picture of a static coupling")
lam, t = 0.1, 2.5
h0 = np.diag([0.0, 1.0])
v = lam * SX
u0 = linalg.expm(1j * h0 * t)
v_i = u0 @ v @ u0.conj().T
closed = lam * (SX * math.cos(t) + SY * math.sin(t))
print(f"H0 = diag(0, 1), V = {lam} sigma_x, t = {t}")
print(f"  V_I(t)[1,0] = {v_i[1, 0].real:+.6f}{v_i[1, 0].imag:+.6f}i   "
      f"lam e^(i t) = {lam * math.cos(t):+.6f}{lam * math.sin(t):+.6f}i")
print(f"  V_I(t) = lam (sigma_x cos t + sigma_y sin t) to {np.abs(v_i - closed).max():.0e}")
comm = aqm.commutator(lam * SX, lam * SY)          # V_I(0) and V_I(pi/2)
print(f"  ||[V_I(0), V_I(pi/2)]|| = {np.abs(comm).max():.6f} (2 lam^2 = {2 * lam**2:.6f})")
CHECK_CLOSE(v_i[1, 0].real, lam * math.cos(t), 1e-15, "Re V_I[1,0] = lam cos t")
CHECK_CLOSE(v_i[1, 0].imag, lam * math.sin(t), 1e-15, "Im V_I[1,0] = lam sin t")
CHECK(np.abs(v_i - closed).max() < 1e-15, "V_I is the rotating field")
CHECK(np.allclose(comm, 2j * lam**2 * SZ, atol=1e-16), "[V_I(0), V_I(pi/2)] = 2i lam^2 sigma_z")

example("4.2", "Slow amplitudes")
e_lev = np.array([5.0, 6.0])
lam, t_end = 0.1, 10.0
v = lam * SX


def rhs_interaction(t, y):
    c = y[:2] + 1j * y[2:]
    ph = np.exp(1j * e_lev * t)
    vi = (ph[:, None] * v) * np.conj(ph)[None, :]       # <n|V|m> e^{i(E_n - E_m)t}
    dc = -1j * vi @ c
    return np.concatenate([dc.real, dc.imag])


sol = integrate.solve_ivp(rhs_interaction, (0, t_end), [1, 0, 0, 0], method="DOP853",
                          rtol=1e-11, atol=1e-13, dense_output=True)
c_end = sol.y[:2, -1] + 1j * sol.y[2:, -1]
h_full = np.diag(e_lev) + v
psi_s = linalg.expm(-1j * h_full * t_end) @ np.array([1, 0], dtype=complex)
p_int, p_sch = abs(c_end[1]) ** 2, abs(psi_s[1]) ** 2
ts = np.linspace(0, t_end, 2001)
dci = np.array([np.abs(rhs_interaction(tt, sol.sol(tt))[:2] + 1j * rhs_interaction(tt, sol.sol(tt))[2:]).max()
                for tt in ts])
w_full, vec_full = linalg.eigh(h_full)
psi_t = vec_full @ (np.exp(-1j * np.outer(w_full, ts)) * (vec_full.conj().T @ np.array([1, 0])[:, None]))
dcs = np.abs(-1j * h_full @ psi_t).max(axis=0)
print(f"E = (5, 6), V = {lam} sigma_x, t = {t_end}")
print(f"  P_f from the interaction-picture amplitudes {p_int:.8f}, from exp(-iHt) {p_sch:.8f}")
print(f"  max |dc/dt|: interaction picture {dci.max():.4f}, Schroedinger picture {dcs.max():.4f}")
CHECK_CLOSE(p_int, p_sch, 1e-9, "interaction-picture P_f = Schroedinger-picture P_f")
CHECK(dci.max() <= lam + 1e-12, "interaction amplitudes change no faster than ||V||")
CHECK(dcs.max() > 4.9, "Schroedinger amplitudes turn at the level energies")

example("4.3", "The Dyson series order by order")
t = 10.0
print(f"H = [[0, lam], [lam, 1]], start in |0>, t = {t}")
print("    lam   |c_f - c_f(1)|   |c_i - 1 - c_i(2)|")
err_f, err_i = [], []
for lam in (0.1, 0.05, 0.025):
    ui = np.diag(np.exp(1j * np.array([0.0, 1.0]) * t)) @ two_level_u(lam, 1.0, t)
    cf1 = -lam * (np.exp(1j * t) - 1)
    ci2 = 1j * lam**2 * t - lam**2 * (1 - np.exp(-1j * t))
    err_f.append(abs(ui[1, 0] - cf1))
    err_i.append(abs(ui[0, 0] - 1 - ci2))
    print(f"  {lam:5.3f}   {err_f[-1]:.4e}       {err_i[-1]:.4e}")
print(f"  ratios on halving lam: {err_f[0] / err_f[1]:.2f}, {err_f[1] / err_f[2]:.2f} (first order); "
      f"{err_i[0] / err_i[1]:.2f}, {err_i[1] / err_i[2]:.2f} (second order)")
CHECK(7.5 < err_f[0] / err_f[1] < 8.5 and 7.5 < err_f[1] / err_f[2] < 8.5, "first-order error ~ lam^3")
CHECK(15 < err_i[0] / err_i[1] < 17 and 15 < err_i[1] / err_i[2] < 17, "second-order error ~ lam^4")
# the secular term i lam^2 t is the stationary second-order shift -lam^2
lam = 0.05
e0 = (1 - math.sqrt(1 + 4 * lam**2)) / 2
CHECK_CLOSE(e0, -lam**2, 2 * lam**4, "exact ground energy = -lam^2 + O(lam^4)")

example("4.4", "Why the time ordering matters")
b, om, t = 0.5, 1.0, 2 * math.pi
rot = linalg.expm(-1j * om * t * SZ / 2)
u_exact = rot @ linalg.expm(-1j * (b * SX - om * SZ / 2) * t)
n_steps = 20000
dt = t / n_steps
u_prod = np.eye(2, dtype=complex)
for k in range(n_steps):
    tm = (k + 0.5) * dt
    u_prod = linalg.expm(-1j * dt * b * (SX * math.cos(om * tm) + SY * math.sin(om * tm))) @ u_prod
area = (b / om) * (SX * math.sin(om * t) + SY * (1 - math.cos(om * t)))
u_naive = linalg.expm(-1j * area)
p_rabi = b**2 / (b**2 + om**2 / 4) * math.sin(math.sqrt(b**2 + om**2 / 4) * t) ** 2
print(f"H(t) = {b} (sigma_x cos t + sigma_y sin t), one full turn t = 2 pi, start in |up>")
print(f"  rotating-frame closed form P_flip = {abs(u_exact[1, 0]) ** 2:.6f}")
print(f"  time-ordered product of {n_steps} steps P_flip = {abs(u_prod[1, 0]) ** 2:.6f}")
print(f"  naive exp(-i integral H dt) P_flip = {abs(u_naive[1, 0]) ** 2:.6f}")
CHECK_CLOSE(abs(u_exact[1, 0]) ** 2, p_rabi, 1e-13, "closed form = Rabi with coupling b, detuning omega")
CHECK(np.abs(u_prod - u_exact).max() < 1e-7, "time-ordered product converges to the exact U")
CHECK(abs(u_naive[1, 0]) < 1e-15, "the integral of H over a full turn vanishes")
# commuting case: H(t) = f(t) sigma_x, the naive exponential is exact
u_c = np.eye(2, dtype=complex)
for k in range(n_steps):
    tm = (k + 0.5) * dt
    u_c = linalg.expm(-1j * dt * b * math.cos(om * tm) * SX) @ u_c
CHECK(np.abs(u_c - linalg.expm(-1j * (b / om) * math.sin(om * t) * SX)).max() < 1e-12,
      "commuting H(t): product = exp(-i integral)")

# ============================================================================
# 4.2 Harmonic perturbations and the two-level benchmark
# ============================================================================

example("4.5", "A constant coupling switched on at t = 0")
lam, gap = 0.05, 1.0
print(f"H = [[0, {lam}], [{lam}, {gap}]] from t = 0, start in |0>")
for t in (math.pi, 2 * math.pi, 3 * math.pi):
    p1 = float(aqm.first_order_transition_probability(lam, gap, t))
    pex = abs(two_level_u(lam, gap, t)[1, 0]) ** 2
    print(f"  t = {t:7.4f}: first order {p1:.6f}   exact {pex:.6f}")
    CHECK_CLOSE(pex, float(aqm.two_level_exact_transition_probability(lam, gap, t)), 1e-14,
                "static coupling = Rabi's formula with detuning omega_fi")
    CHECK_CLOSE(p1, 4 * lam**2 * math.sin(gap * t / 2) ** 2 / gap**2, 1e-15, "4 lam^2 sin^2(wt/2)/w^2")
p_max_exact = 4 * lam**2 / (gap**2 + 4 * lam**2)
print(f"  largest P: first order 4 lam^2 = {4 * lam**2:.6f}, exact 4 lam^2/(1 + 4 lam^2) = {p_max_exact:.6f}")

example("4.6", "Resonant and anti-resonant terms")
f0, wfi, om, t = 0.001, 1.0, 0.98, 50.0
dlt, sig = wfi - om, wfi + om
term_res = -f0 * (np.exp(1j * dlt * t) - 1) / dlt
term_anti = -f0 * (np.exp(1j * sig * t) - 1) / sig


def rhs_cos(tt, y):
    c = y[:2] + 1j * y[2:]
    vv = 2 * f0 * math.cos(om * tt)
    dc = -1j * np.array([vv * c[1], vv * c[0] + wfi * c[1]])
    return np.concatenate([dc.real, dc.imag])


sol = integrate.solve_ivp(rhs_cos, (0, t), [1, 0, 0, 0], method="DOP853", rtol=1e-11, atol=1e-14)
p_tdse = sol.y[1, -1] ** 2 + sol.y[3, -1] ** 2
p_both = abs(term_res + term_anti) ** 2
p_rwa = float(aqm.first_order_transition_probability(f0, dlt, t))
print(f"V(t) = 2 F cos(wt) sigma_x, F = {f0}, w_fi = {wfi}, w = {om}, t = {t}")
print(f"  |resonant term| = {abs(term_res):.6f}   |anti-resonant term| = {abs(term_anti):.6f}")
print(f"  first order, both terms {p_both:.6e}; resonant term only {p_rwa:.6e}")
print(f"  integrated Schroedinger equation (no RWA) {p_tdse:.6e}")
CHECK_CLOSE(abs(term_res), 2 * f0 * abs(math.sin(dlt * t / 2)) / dlt, 1e-15, "|resonant| = 2F|sin(Delta t/2)|/Delta")
CHECK(abs(term_anti) <= 2 * f0 / sig + 1e-18, "|anti-resonant| <= 2F/(w_fi + w)")
CHECK_CLOSE(p_rwa, abs(term_res) ** 2, 1e-18, "module formula = |resonant term|^2")
CHECK_CLOSE(p_tdse / p_both, 1.0, 2e-3, "both-term first order matches the full TDSE")
CHECK_CLOSE(p_both / p_tdse - 1, 0.0008, 1e-4, "both terms: 0.08% from the TDSE")
CHECK_CLOSE(abs(term_res) / abs(term_anti), 68.5, 0.5, "resonant term 68 times larger")
CHECK_CLOSE(p_rwa / p_tdse - 1, 0.0095, 5e-4, "dropping the anti-resonant term costs about 1%")

example("4.7", "Height, width and area of the sinc^2 line")
x_half = optimize.brentq(lambda x: math.sin(x) ** 2 / x**2 - 0.5, 0.5, 2.0)
v1 = 0.01
print(f"sin^2 x / x^2 = 1/2 at x = {x_half:.5f}: FWHM = 4x/t = {4 * x_half:.4f}/t")
print("     t   peak V^2 t^2   FWHM        area     2 pi V^2 t")
big_d = 400.0
grid_d = np.linspace(-big_d, big_d, 2_000_001)
for t in (10.0, 20.0, 50.0):
    peak = float(aqm.first_order_transition_probability(v1, 0.0, t))
    fw = 2 * optimize.brentq(lambda d: float(aqm.first_order_transition_probability(v1, d, t)) - peak / 2,
                             1e-9, 2 * math.pi / t)
    area = float(integrate.trapezoid(aqm.first_order_transition_probability(v1, grid_d, t), grid_d)) \
        + 4 * v1**2 / big_d                                    # the two tails beyond |Delta| = D
    print(f"  {t:4.0f}   {peak:.6f}      {fw:.6f}   {area:.6f}   {2 * math.pi * v1**2 * t:.6f}")
    CHECK_CLOSE(peak, (v1 * t) ** 2, 1e-15, "peak = V^2 t^2")
    CHECK_CLOSE(fw * t, 4 * x_half, 1e-9, "FWHM = 5.5662/t")
    CHECK_CLOSE(area, 2 * math.pi * v1**2 * t, 1e-8, "area = 2 pi V^2 t")
CHECK_CLOSE(4 * x_half, 5.5662, 1e-4, "FWHM constant 5.5662")

example("4.8", "The line becomes a delta function")
a, v1 = 0.5, 0.01
dd = np.linspace(-200, 200, 1_600_001)
g = (a / math.pi) / (a**2 + dd**2)
print(f"weight g = Lorentzian of half width a = {a}; ratio = integral(P g) / (2 pi V^2 t g(0))")
print("     t    a t    ratio (quadrature)   1 - (1 - e^{-at})/(at)")
for t in (10.0, 50.0, 250.0):
    num = float(integrate.trapezoid(aqm.first_order_transition_probability(v1, dd, t) * g, dd))
    ratio = num / (2 * math.pi * v1**2 * t / (math.pi * a))
    closed = 1 - (1 - math.exp(-a * t)) / (a * t)
    print(f"  {t:5.0f}  {a * t:5.0f}    {ratio:.6f}             {closed:.6f}")
    CHECK_CLOSE(ratio, closed, 2e-5, "smeared line = closed form")

example("4.9", "Weak detuned driving: first order against Rabi")
v1, dlt, t = 0.01, 0.3, 10.0
p1 = float(aqm.first_order_transition_probability(v1, dlt, t))
pex = float(aqm.two_level_exact_transition_probability(v1, dlt, t))
pnum = aqm.integrate_driven_two_level(v1, 1.0, 1.0 - dlt, t)
print(f"V = {v1}, Delta = {dlt}, t = {t:g}: first order {p1:.6f}, exact (Rabi) {pex:.6f}, integrated TDSE {pnum:.6f}")
print(f"  first order / exact = {p1 / pex:.6f}")
CHECK_CLOSE(pex, pnum, 1e-8, "Rabi = integrated TDSE")
w_r = math.sqrt(dlt**2 + 4 * v1**2)
CHECK_CLOSE(pex, 4 * v1**2 / w_r**2 * math.sin(w_r * t / 2) ** 2, 1e-15, "Rabi formula by hand")
CHECK_CLOSE(p1 / pex - 1, 0.0039, 1e-4, "first order 0.4% high")

example("4.10", "The pi pulse")
v1 = 0.05
t = math.pi / (2 * v1)
p1 = float(aqm.first_order_transition_probability(v1, 0.0, t))
pex = float(aqm.two_level_exact_transition_probability(v1, 0.0, t))
pnum = aqm.integrate_driven_two_level(v1, 1.0, 1.0, t)
print(f"V = {v1}, Delta = 0.0, t = {t:.4g}: first order {p1:.6f}, exact (Rabi) {pex:.6f}, integrated TDSE {pnum:.6f}")
print(f"  pi^2/4 = {math.pi**2 / 4:.6f}")
CHECK_CLOSE(p1, math.pi**2 / 4, 1e-12, "first order at Vt = pi/2 is pi^2/4")
CHECK_CLOSE(pnum, 1.0, 1e-8, "a pi pulse inverts the population")

# ============================================================================
# 4.3 Fermi's golden rule
# ============================================================================

N_LEV, DELTA, VC = 801, 0.025, 0.03
H_LAD = aqm.discretized_continuum_hamiltonian(N_LEV, DELTA, VC)
PSI0 = np.zeros(N_LEV + 1)
PSI0[0] = 1.0
GAMMA = float(aqm.golden_rule_rate(VC, 1 / DELTA))
BAND = N_LEV * DELTA
T_H = 2 * math.pi / DELTA
W_LAD, V_LAD = linalg.eigh(H_LAD)
WT_LAD = V_LAD[0] ** 2

example("4.11", "The three scales of the ladder model")
print(f"V = {VC}, spacing delta = {DELTA}, rho = 1/delta = {1 / DELTA:g}, {N_LEV} levels, band B = N delta = {BAND:.3f}")
print(f"  golden rule Gamma = 2 pi V^2 rho = {GAMMA:.6f}, lifetime 1/Gamma = {1 / GAMMA:.4f}")
print(f"  scales: delta = {DELTA}  <<  Gamma = {GAMMA:.4f}  <<  B = {BAND:.3f}")
print(f"  times:  1/B = {1 / BAND:.4f}  <<  1/Gamma = {1 / GAMMA:.4f}  <<  Heisenberg time 2 pi/delta = {T_H:.2f}")
print(f"  line width at t = 1/Gamma: 5.5662 Gamma = {5.5662 * GAMMA:.4f}")
CHECK_CLOSE(GAMMA, 2 * math.pi * VC**2 / DELTA, 1e-15, "Gamma = 2 pi V^2/delta")
CHECK_CLOSE(GAMMA, 0.226195, 1e-6, "Gamma = 0.226195")
CHECK_CLOSE(T_H, 251.327, 1e-3, "Heisenberg time")
CHECK(DELTA < GAMMA < BAND, "delta << Gamma << B")
CHECK_CLOSE(5.5662 * GAMMA / DELTA, 50.4, 0.1, "line fifty spacings wide")
CHECK_CLOSE(BAND / (5.5662 * GAMMA), 15.9, 0.1, "sixteen times narrower than the band")

example("4.12", "Counting states in a box")
R = 100
n = np.arange(1, R + 1)
s = n[:, None, None] ** 2 + n[None, :, None] ** 2 + n[None, None, :] ** 2
count = int((s <= R * R).sum())
weyl1 = math.pi * R**3 / 6
weyl2 = weyl1 - 3 * math.pi * R**2 / 8
print(f"positive integer triples with nx^2 + ny^2 + nz^2 <= R^2, R = {R}:")
print(f"  count {count}   octant volume pi R^3/6 = {weyl1:.0f}   with the wall term - 3 pi R^2/8: {weyl2:.0f}")
print(f"  relative difference: octant {count / weyl1 - 1:+.4f}, with wall term {count / weyl2 - 1:+.6f}")
CHECK(abs(count / weyl1 - 1) < 0.03, "count = octant volume to 3%")
CHECK(abs(count / weyl2 - 1) < 2e-4, "count = Weyl two-term law to 2e-4")
CHECK_CLOSE(count / weyl1 - 1, -9 / (4 * R), 0.002, "wall term = -9/(4R)")

example("4.13", "A level decaying into 801 states")
t_fit = np.linspace(0, 20, 201)
p_fit_all = aqm.survival_probability(H_LAD, PSI0, t_fit)
mask = t_fit >= 2
gamma_fit = -np.polyfit(t_fit[mask], np.log(p_fit_all[mask]), 1)[0]
print(f"ladder: {N_LEV} levels, spacing {DELTA}, V = {VC}: golden rule 2 pi V^2 rho = {GAMMA:.6f}, "
      f"fitted decay rate (t in [2, 20]) {gamma_fit:.6f} ({100 * (gamma_fit / GAMMA - 1):+.2f}%)")
CHECK_CLOSE(gamma_fit / GAMMA, 1.0, 0.01, "fitted rate = golden rule to 1%")
CHECK_CLOSE(float(aqm.survival_probability(H_LAD, PSI0, [0.0])[0]), 1.0, 1e-12, "P(0) = 1")
CHECK_CLOSE(WT_LAD.sum(), 1.0, 1e-12, "weights sum to 1")

example("4.14", "Exponential decay beyond first order")
c_edge = 4 * VC**2 / (DELTA * BAND)
gamma_band = GAMMA / (1 - c_edge)
z2 = 1 / (1 - c_edge) ** 2
print(f"  Gamma t    exact P    e^(-Gamma t)   Z^2 e^(-Gamma' t)   first order 1 - Gamma t")
for gt in (0.5, 1.0, 2.0, 4.0):
    pt = float(aqm.survival_probability(H_LAD, PSI0, [gt / GAMMA])[0])
    pole = z2 * math.exp(-gamma_band * gt / GAMMA)
    print(f"   {gt:4.1f}    {pt:.6f}   {math.exp(-gt):.6f}       {pole:.6f}          {1 - gt:+.6f}")
    CHECK_CLOSE(pt / pole, 1.0, 7e-4, "exact = residue x exponential at the band-corrected rate")
    CHECK_CLOSE(pt / math.exp(-gt), 1.0, 0.015, "exact = e^{-Gamma t} to 1.5%")
print(f"  Z^2 = 1/(1 - c)^2 = {z2:.6f}, Gamma' = Gamma/(1 - c) = {gamma_band:.6f}")

example("4.15", "The self-energy and the band edges")
e_k = DELTA * (np.arange(N_LEV) - (N_LEV - 1) / 2)
print(f"c = 4 V^2/(delta B) = {c_edge:.6f}")
for z in (0.1 + 0.1j, 0.5 + 0.2j):
    sig_num = np.sum(VC**2 / (z - e_k))
    sig_pred = -0.5j * GAMMA + c_edge * z
    print(f"  Sigma({z.real:.1f}{z.imag:+.1f}i) = {sig_num.real:+.7f}{sig_num.imag:+.7f}i   "
          f"-i Gamma/2 + c z = {sig_pred.real:+.7f}{sig_pred.imag:+.7f}i")
    CHECK(abs(sig_num - sig_pred) < 5e-6, "Sigma(z) = -i Gamma/2 + c z near the band centre")
print(f"  band-corrected rate Gamma/(1 - c) = {gamma_band:.6f}, fitted {gamma_fit:.6f}, "
      f"ratio {gamma_fit / gamma_band:.6f}")
CHECK_CLOSE(gamma_fit / gamma_band, 1.0, 2e-5, "fitted rate = band-corrected golden rule")

example("4.16", "Before the rate: quadratic loss")
print("      t     1 - P      N V^2 t^2   Gamma t")
for tq in (0.02, 0.05, 0.1):
    pq = float(aqm.survival_probability(H_LAD, PSI0, [tq])[0])
    print(f"  {tq:5.2f}   {1 - pq:.6f}   {N_LEV * VC**2 * tq**2:.6f}   {GAMMA * tq:.6f}")
    CHECK_CLOSE(1 - pq, N_LEV * VC**2 * tq**2, 0.04 * N_LEV * VC**2 * tq**2, "short-time loss is N V^2 t^2")
t_cross = GAMMA / (N_LEV * VC**2)
print(f"  N V^2 t^2 = Gamma t at t = Gamma/(N V^2) = 2 pi/B = {t_cross:.4f}")
CHECK_CLOSE(t_cross, 2 * math.pi / BAND, 1e-12, "crossover at 2 pi/B")
pq5 = float(aqm.survival_probability(H_LAD, PSI0, [0.05])[0])
CHECK_CLOSE(GAMMA * 0.05 / (1 - pq5), 6.3, 0.05, "six times smaller than Gamma t")

example("4.17", "The revival at the Heisenberg time")
tt = np.linspace(T_H - 5, T_H + 30, 3501)
pr = aqm.survival_probability(H_LAD, PSI0, tt)
k = int(np.argmax(pr))
t_peak = T_H + 2 / GAMMA
print(f"Heisenberg time 2 pi/delta = {T_H:.2f}; just before it P = {float(aqm.survival_probability(H_LAD, PSI0, [T_H - 5])[0]):.2e}")
print(f"  801 levels: revival peak P = {pr[k]:.4f} at t = {tt[k]:.2f}")
print(f"  picket fence: P = (2/e)^2 = {(2 / math.e) ** 2:.4f} at t = T + 2/Gamma = {t_peak:.2f}")
CHECK_CLOSE(tt[k], t_peak, 0.3, "revival time T + 2/Gamma")
CHECK_CLOSE(pr[k], (2 / math.e) ** 2, 0.015, "revival height (2/e)^2")
CHECK_CLOSE(pr[k] / (2 / math.e) ** 2 - 1, 0.015, 0.001, "finite ladder 1.5% high")
# the picket-fence amplitude e^{-Gt/2} - G(t-T)e^{-G(t-T)/2} against the ladder on [T, 1.5T]
t_rev = np.linspace(T_H + 1, 1.5 * T_H, 400)
amp_lad = ladder_amplitude(W_LAD, WT_LAD, t_rev)
amp_pf = np.exp(-GAMMA * t_rev / 2) - GAMMA * (t_rev - T_H) * np.exp(-GAMMA * (t_rev - T_H) / 2)
print(f"  max |amplitude - picket-fence formula| on [T, 1.5 T]: {np.abs(np.abs(amp_lad) - np.abs(amp_pf)).max():.4f}")
CHECK(np.abs(np.abs(amp_lad) - np.abs(amp_pf)).max() < 0.01, "picket-fence formula describes the first revival")
# twice the band: the revival approaches (2/e)^2
H2 = aqm.discretized_continuum_hamiltonian(2 * N_LEV - 1, DELTA, VC)
psi2 = np.zeros(2 * N_LEV)
psi2[0] = 1.0
w2, vv2 = linalg.eigh(H2)
wt2 = vv2[0] ** 2
pr2 = np.abs(ladder_amplitude(w2, wt2, tt)) ** 2
k2 = int(np.argmax(pr2))
print(f"  1601 levels: revival peak P = {pr2[k2]:.4f} at t = {tt[k2]:.2f}")
CHECK(abs(pr2[k2] - (2 / math.e) ** 2) < 0.6 * abs(pr[k] - (2 / math.e) ** 2), "a wider band: closer to (2/e)^2")

example("4.18", "From weak to strong coupling")
print("     V      Gamma     Gamma T   Gamma/B   fit/Gamma   weight outside band")
for vv in (0.005, 0.03, 0.06, 0.3):
    hv = aqm.discretized_continuum_hamiltonian(N_LEV, DELTA, vv)
    gv = float(aqm.golden_rule_rate(vv, 1 / DELTA))
    wv, vecv = linalg.eigh(hv)
    wtv = vecv[0] ** 2
    tv = np.linspace(0.25 / gv, min(2.5 / gv, 0.8 * T_H), 60)
    pv = np.abs(ladder_amplitude(wv, wtv, tv)) ** 2
    fit = -np.polyfit(tv, np.log(pv), 1)[0]
    out = float(wtv[np.abs(wv) > BAND / 2].sum())
    print(f"  {vv:5.3f}  {gv:9.6f}  {gv * T_H:8.2f}   {gv / BAND:.4f}    {fit / gv:.4f}      {out:.4f}")
    if vv == 0.005:
        CHECK_CLOSE(1 - math.exp(-gv * T_H), 0.79, 0.005, "79% decayed before the echo")
    CHECK_CLOSE(gv * T_H, (2 * math.pi * vv / DELTA) ** 2, 1e-9, "Gamma T = (2 pi V/delta)^2")
    if vv < 0.1:
        CHECK_CLOSE(fit / gv, 1 / (1 - 4 * vv**2 / (DELTA * BAND)), 2e-3, "weak coupling: band-corrected golden rule")
        CHECK(out < 1e-10, "weak coupling: nothing outside the band")
    else:
        CHECK(fit / gv < 0.6 and out > 0.4, "strong coupling: golden rule fails, bound states split off")

# ============================================================================
# 4.4 Sudden changes and spontaneous emission
# ============================================================================

example("4.19", "An infinite well doubles its width suddenly")
n2 = 999
x2, h2 = aqm.grid(n2, 2.0, centered=False)
n1 = (n2 + 1) // 2 - 1                                      # interior points of [0, 1]
_, old = aqm.eigenstates(aqm.fd_hamiltonian(np.zeros(n1), h2), k=1, h=h2)
_, new = aqm.eigenstates(aqm.fd_hamiltonian(np.zeros(n2), h2), k=40, h=h2)
amps = np.array([np.sum(old[:, 0] * new[:n1, i]) * h2 for i in range(40)])
probs = amps**2
print(f"old ground state of [0, 1] expanded in the eigenstates of [0, 2] (grid of {n2} points)")
print(f"  P(n=1) = {probs[0]:.6f}   32/(9 pi^2) = {32 / (9 * math.pi**2):.6f}")
print(f"  P(n=2) = {probs[1]:.6f}   1/2")
print(f"  P(n=3) = {probs[2]:.6f}   P(n=4) = {probs[3]:.2e}   sum over n <= 40: {probs.sum():.6f}")
CHECK_CLOSE(probs[0], 32 / (9 * math.pi**2), 1e-5, "P1 = 32/(9 pi^2)")
CHECK_CLOSE(probs[1], 0.5, 1e-5, "P2 = 1/2")
CHECK(probs[3] < 1e-12, "P(4) vanishes")
# closed form for odd n: <phi_n|psi> = (sqrt2/pi) int_0^pi sin u sin(nu/2) du = (sqrt2/pi) 4 sin(n pi/2)/(4 - n^2)
p_closed = lambda m: (math.sqrt(2) / math.pi * 4 * math.sin(m * math.pi / 2) / (4 - m**2)) ** 2
CHECK_CLOSE(probs[2], p_closed(3), 1e-5, "P3 closed form")
CHECK_CLOSE(p_closed(1), 32 / (9 * math.pi**2), 1e-15, "closed form reproduces P1")

example("4.20", "Tritium beta decay in the sudden limit")
ov = float(aqm.hydrogenic_1s_overlap(1, 2))
p11 = aqm.sudden_transition_probability(1, 1, 0, 2, 1)
print(f"tritium -> 3He+: <1s,Z=2|1s,Z=1> = {ov:.6f}, P(1s) closed form {ov**2:.6f}, quadrature {p11:.6f}")
CHECK_CLOSE(ov, 16 * math.sqrt(2) / 27, 1e-15, "overlap = 16 sqrt2/27")
CHECK_CLOSE(p11, ov**2, 1e-11, "P(1s) quadrature = closed form")
ke = 5.0e3                                                   # eV, a typical beta electron
gam = 1 + ke / (sc.m_e * sc.c**2 / sc.eV)
beta = math.sqrt(1 - 1 / gam**2)
t_au = sc.hbar / (aqm.HARTREE_EV * sc.eV)
t_leave = aqm.A0 / (beta * sc.c)
print(f"  a 5 keV electron: v/c = {beta:.4f}, v = {beta / aqm.ALPHA:.1f} atomic units of speed")
print(f"  time to cross a0: {t_leave:.3e} s = {t_leave / t_au:.4f} atomic time units ({t_au:.4e} s)")
CHECK_CLOSE(t_leave / t_au, aqm.ALPHA / beta, 1e-9, "a0/v in atomic units = alpha c / v")
CHECK(t_leave / t_au < 0.1, "beta decay is sudden")

example("4.21", "The energy given to the electron")
r10 = lambda r: aqm.hydrogenic_radial_wavefunction(1, 0, r, 1.0)
inv_r = integrate.quad(lambda r: r10(r) ** 2 * r, 0, np.inf)[0]
der = lambda r: (r10(r + 1e-5) - r10(r - 1e-5)) / 2e-5
kin = integrate.quad(lambda r: 0.5 * der(r) ** 2 * r**2, 1e-5, np.inf)[0]
e_new = kin - 2 * inv_r
print(f"in the old state: <T> = {kin:.6f}, <1/r> = {inv_r:.6f}; <H_new> = <T> - 2<1/r> = {e_new:.6f} hartree")
print(f"  above the He+ ground state -2: {e_new + 2:.6f} hartree = {(e_new + 2) * aqm.HARTREE_EV:.4f} eV")
CHECK_CLOSE(kin, 0.5, 1e-8, "<T> = 1/2")
CHECK_CLOSE(inv_r, 1.0, 1e-12, "<1/r> = 1")
CHECK_CLOSE(e_new, -1.5, 1e-8, "<H_new> = -3/2")
CHECK_CLOSE((e_new + 2) * aqm.HARTREE_EV, 13.6057, 1e-4, "mean excitation 13.6057 eV")

example("4.22", "The angular factor 1/3")
xg, wg = np.polynomial.legendre.leggauss(40)                 # cos(theta) nodes
phi = np.linspace(0, 2 * math.pi, 128, endpoint=False)
ct, ph = np.meshgrid(xg, phi, indexing="ij")
st = np.sqrt(1 - ct**2)
wgt = wg[:, None] * (2 * math.pi / phi.size)
y00 = 1 / math.sqrt(4 * math.pi)
y1 = {0: math.sqrt(3 / (4 * math.pi)) * ct + 0j,
      1: -math.sqrt(3 / (8 * math.pi)) * st * np.exp(1j * ph),
      -1: math.sqrt(3 / (8 * math.pi)) * st * np.exp(-1j * ph)}
unit = (st * np.cos(ph), st * np.sin(ph), ct)
print("  m    |<Y00|x/r|Y1m>|^2   |<Y00|y/r|Y1m>|^2   |<Y00|z/r|Y1m>|^2   sum")
for m in (1, 0, -1):
    comps = [abs(np.sum(wgt * y00 * u * y1[m])) ** 2 for u in unit]
    print(f"  {m:+d}   {comps[0]:.6f}            {comps[1]:.6f}            {comps[2]:.6f}            {sum(comps):.6f}")
    CHECK_CLOSE(sum(comps), 1 / 3, 1e-13, "angular factor 1/3 for each m")

example("4.23", "The 2p lifetime of hydrogen")
rad = aqm.radial_dipole_integral(1, 0, 2, 1)
r_len = abs(rad) / math.sqrt(3) * aqm.A0                     # |<1s|r|2p m>|, any m
omega = 0.375 * aqm.HARTREE_EV * aqm.EV / aqm.HBAR
a_rate = aqm.spontaneous_emission_rate(omega, r_len)
a_closed = (2 / 3) ** 8 * aqm.ALPHA**5 * aqm.M_E * aqm.C_LIGHT**2 / aqm.HBAR
print(f"2p -> 1s: radial integral {rad:.6f} a0 (closed 128 sqrt6/243 = {128 * math.sqrt(6) / 243:.6f}), "
      f"omega = {omega:.6e} rad/s")
print(f"  |<1s|r|2p m>|^2 = {(rad / aqm.A0 * aqm.A0) ** 2 / 3:.6f} a0^2 (2^15/3^10 = {2**15 / 3**10:.6f})")
print(f"  A = {a_rate:.4e} s^-1, (2/3)^8 alpha^5 m c^2/hbar = {a_closed:.4e} s^-1, lifetime {1e9 / a_rate:.3f} ns")
CHECK_CLOSE(abs(rad), 128 * math.sqrt(6) / 243, 1e-11, "radial integral = 128 sqrt6/243")
CHECK_CLOSE(rad**2 / 3, 2**15 / 3**10, 1e-11, "|r|^2 = 2^15/3^10 a0^2")
CHECK_CLOSE(a_rate / a_closed, 1.0, 1e-10, "A = closed form")
CHECK_CLOSE(a_rate / 1e8, 6.27, 0.005, "A = 6.27e8 s^-1")
CHECK_CLOSE(1e9 / a_rate, 1.60, 0.005, "lifetime 1.60 ns")

example("4.24", "The natural linewidth of Lyman-alpha")
lam_ly = 2 * math.pi * aqm.C_LIGHT / omega
print(f"A/2 pi = {a_rate / (2 * math.pi) / 1e6:.2f} MHz, lambda = 2 pi c/omega = {lam_ly * 1e9:.2f} nm "
      f"(4/(3 R_inf) = {4 / (3 * sc.Rydberg) * 1e9:.2f} nm)")
print(f"  line frequency omega/2 pi = {omega / (2 * math.pi):.4e} Hz, quality factor omega/A = {omega / a_rate:.3e}")
print(f"  fractional width A/omega = {a_rate / omega:.3e}; (2/3)^8 alpha^3 / (3/8) = {(2 / 3) ** 8 * aqm.ALPHA**3 / 0.375:.3e}")
CHECK_CLOSE(lam_ly * 1e9, 4 / (3 * sc.Rydberg) * 1e9, 1e-6, "lambda = 4/(3 R_inf)")
CHECK_CLOSE(a_rate / (2 * math.pi) / 1e6, 99.76, 0.01, "A/2pi = 99.76 MHz")
CHECK_CLOSE(a_rate / omega / ((2 / 3) ** 8 * aqm.ALPHA**3 / 0.375), 1.0, 1e-9, "A/omega = (2/3)^8 alpha^3/(3/8)")
CHECK_CLOSE(math.log10(omega / a_rate), 7.39, 0.01, "golden-rule window more than seven decades")
CHECK_CLOSE(1 / a_rate / t_au / 1e7, 6.6, 0.01, "2p lifetime = 6.6e7 atomic time units")
CHECK_CLOSE(a_rate * t_au, (2 / 3) ** 8 * aqm.ALPHA**3, 1e-9, "A in atomic units = (2/3)^8 alpha^3")

# ============================================================================
# Exercise answers (checked, not quoted)
# ============================================================================
print("\n--- Exercise answers")
# 4.3 commuting case: nested integral = (1/2)(integral)^2
tt_ = 1.7
nested = integrate.dblquad(lambda t2, t1: math.cos(t1) * math.cos(t2), 0, tt_, 0, lambda t1: t1)[0]
print(f"  4.3: nested integral {nested:.10f}, (1/2) sin^2 t = {0.5 * math.sin(tt_) ** 2:.10f}")
CHECK_CLOSE(nested, 0.5 * math.sin(tt_) ** 2, 1e-10, "time-ordered double integral = (1/2)(int f)^2")
# 4.5 weak rotating field over a full turn
b_w = 0.05
p_w = b_w**2 / (b_w**2 + 0.25) * math.sin(math.sqrt(b_w**2 + 0.25) * 2 * math.pi) ** 2
print(f"  4.5: b = 0.05, one full turn: P_flip = {p_w:.3e}, 4 b^2 = {4 * b_w**2:.3e}, (2 pi)^2 b^6 4 = {4 * (2 * math.pi) ** 2 * b_w**6:.3e}")
CHECK_CLOSE(p_w / (4 * (2 * math.pi) ** 2 * b_w**6), 1.0, 0.03, "P ~ 16 pi^2 b^6")
# 4.7 adiabatic switch-on: admixture
lam = 0.05
admix = (1 - 1 / math.sqrt(1 + 4 * lam**2)) / 2
wv, vv_ = linalg.eigh(np.array([[0, lam], [lam, 1.0]]))
print(f"  4.7: lam^2/omega^2 = {lam**2:.6f}, exact admixture {admix:.6f}, eigenvector {vv_[1, 0] ** 2:.6f}")
CHECK_CLOSE(vv_[1, 0] ** 2, admix, 1e-14, "admixture of |1> in the ground state")
CHECK_CLOSE(admix, lam**2, 3 * lam**4, "admixture = lam^2 + O(lam^4)")
# 4.8, 4.9 linewidth for a 1 microsecond pulse, central lobe fraction
fw_hz = 5.5662 / (2 * math.pi * 1e-6)
lobe = integrate.quad(lambda x: (math.sin(x) / x) ** 2 if x else 1.0, -math.pi, math.pi)[0] / math.pi
print(f"  4.8: FWHM for t = 1 us: {fw_hz / 1e6:.4f} MHz; 4.9: central lobe holds {lobe:.4f} of the area")
CHECK_CLOSE(fw_hz / 1e6, 0.8859, 1e-4, "FWHM 0.886 MHz")
CHECK_CLOSE(lobe, 0.9028, 1e-4, "central lobe 90.3%")
# 4.10 ten percent on resonance
x10 = optimize.brentq(lambda x: x**2 / math.sin(x) ** 2 - 1.1, 0.1, 1.5)
p_ex = float(aqm.two_level_exact_transition_probability(1.0, 0.0, x10))
print(f"  4.10: P1/P = 1.1 at Vt = {x10:.4f} (series sqrt(0.3) = {math.sqrt(0.3):.4f}); exact P there {p_ex:.4f}")
CHECK_CLOSE(float(aqm.first_order_transition_probability(1.0, 0.0, x10)) / p_ex, 1.1, 1e-12, "root")
CHECK_CLOSE(x10, 0.5322, 1e-4, "Vt = 0.5322")
CHECK_CLOSE(p_ex, 0.2575, 1e-4, "P = 0.2575")
# 4.11 light shift
v1, dlt = 0.01, 0.3
w_r = math.sqrt(dlt**2 + 4 * v1**2)
print(f"  4.11: W - Delta = {w_r - dlt:.6e}, 2V^2/Delta = {2 * v1**2 / dlt:.6e}, pi/(W - Delta) = {math.pi / (w_r - dlt):.0f}")
CHECK_CLOSE(w_r - dlt, 2 * v1**2 / dlt, 2e-6, "W - Delta = 2V^2/Delta")
CHECK_CLOSE(math.pi / (w_r - dlt), 4717, 1.0 / 4717 * 2, "dephasing time")
# 4.13 2D density of states (hbar = m = 1, area A): count lattice points in a quarter disc
Rq = 400
nq = np.arange(1, Rq + 1)
cnt2 = int(((nq[:, None] ** 2 + nq[None, :] ** 2) <= Rq * Rq).sum())
print(f"  4.13: quarter-disc count {cnt2}, pi R^2/4 - R = {math.pi * Rq**2 / 4 - Rq:.0f}")
CHECK(abs(cnt2 / (math.pi * Rq**2 / 4 - Rq) - 1) < 1e-3, "2D count = pi R^2/4 - R")
# 4.15 a wider band halves the excess
w3, v3 = w2, vv2
tf = np.linspace(2, 20, 181)
p3_ = np.abs(ladder_amplitude(w3, v3[0] ** 2, tf)) ** 2
g3 = -np.polyfit(tf, np.log(p3_), 1)[0]
c3 = 4 * VC**2 / (DELTA * (2 * N_LEV - 1) * DELTA)
print(f"  4.15: 1601 levels: fitted rate {g3:.6f} ({100 * (g3 / GAMMA - 1):+.2f}%), Gamma/(1 - c) = {GAMMA / (1 - c3):.6f}")
CHECK_CLOSE(g3 / (GAMMA / (1 - c3)), 1.0, 2e-5, "1601 levels: band-corrected rate")
CHECK_CLOSE(100 * (g3 / GAMMA - 1), 0.36, 0.02, "excess +0.36%")
CHECK_CLOSE(c3, 0.003598, 1e-6, "c for 1601 levels")
# 4.14 band-edge constant, predicted excess and intercept
CHECK_CLOSE(c_edge, 0.007191, 1e-6, "c = 0.007191")
CHECK_CLOSE(1 / (1 - c_edge), 1.00724, 1e-5, "predicted excess 0.72%")
CHECK_CLOSE(-2 * math.log(1 - c_edge), 0.0144, 1e-4, "ln Z^2 = 0.0144")
intercept = np.polyfit(t_fit[mask], np.log(p_fit_all[mask]), 1)[1]
CHECK_CLOSE(intercept, -2 * math.log(1 - c_edge), 3e-4, "fitted intercept = ln Z^2")
# 4.16 a level off the band centre: Lamb-like shift and rate
e0 = 5.0
hoff = aqm.discretized_continuum_hamiltonian(N_LEV, DELTA, VC, level_energy=e0)
wo, vo = linalg.eigh(hoff)
to = np.linspace(2, 15, 60)
ao = ladder_amplitude(wo, vo[0] ** 2, to)
shift = -np.polyfit(to, np.unwrap(np.angle(ao)), 1)[0] - e0
rate_o = -np.polyfit(to, np.log(np.abs(ao) ** 2), 1)[0]
half = BAND / 2
re_sig = VC**2 / DELTA * math.log((half + e0) / (half - e0))
dsig = VC**2 / DELTA * (1 / (half + e0) + 1 / (half - e0))
print(f"  4.16: shift {shift:.6f}, V^2 rho ln((B/2+E)/(B/2-E)) = {re_sig:.6f}, /(1 - Sigma') = {re_sig / (1 - dsig):.6f}; "
      f"rate/Gamma {rate_o / GAMMA:.5f}, 1/(1 - Sigma') = {1 / (1 - dsig):.5f}")
CHECK_CLOSE(shift / (re_sig / (1 - dsig)), 1.0, 2e-3, "level shift")
CHECK_CLOSE(rate_o / GAMMA * (1 - dsig), 1.0, 2e-3, "off-centre rate")
# 4.17 second revival
x_sr = 3 + math.sqrt(5)
p_sr = (x_sr - x_sr**2 / 2) ** 2 * math.exp(-x_sr)
tt2 = np.linspace(2 * T_H - 5, 2 * T_H + 40, 4501)
pr_2 = aqm.survival_probability(H_LAD, PSI0, tt2)
k2r = int(np.argmax(pr_2))
print(f"  4.17: second revival: predicted P = {p_sr:.4f} at t = {2 * T_H + x_sr / GAMMA:.2f}; "
      f"801 levels {pr_2[k2r]:.4f} at {tt2[k2r]:.2f}")
CHECK_CLOSE(pr_2[k2r], p_sr, 0.01, "second revival height")
CHECK_CLOSE(tt2[k2r], 2 * T_H + x_sr / GAMMA, 0.5, "second revival time")
# 4.18 Zeno: measure every 0.05 for a total time 5
p_step = float(aqm.survival_probability(H_LAD, PSI0, [0.05])[0])
print(f"  4.18: 100 measurements spaced 0.05: survival {p_step**100:.4f}; unobserved e^(-5 Gamma) ~ "
      f"{float(aqm.survival_probability(H_LAD, PSI0, [5.0])[0]):.4f}")
CHECK_CLOSE(p_step**100, 0.836, 1e-3, "Zeno survival 0.836")
CHECK_CLOSE(-math.log(p_step**100) / 5, 0.036, 5e-4, "Zeno effective rate 0.036")
CHECK_CLOSE(gamma_band / (-math.log(p_step**100) / 5), 6.3, 0.15, "six times smaller")
CHECK_CLOSE(float(aqm.survival_probability(H_LAD, PSI0, [5.0])[0]), z2 * math.exp(-5 * gamma_band), 1e-4, "free decay")
# 4.20 well: energy unchanged in the sudden limit, quartered when slow
e_old_new = float(old[:, 0] @ aqm.fd_hamiltonian(np.zeros(n2), h2)[:n1, :n1] @ old[:, 0] * h2)
e_old = float(old[:, 0] @ aqm.fd_hamiltonian(np.zeros(n1), h2) @ old[:, 0] * h2)
print(f"  4.20: <H_new> in the old state {e_old_new:.6f} = E_old {e_old:.6f} (pi^2/2 = {math.pi**2 / 2:.6f}); "
      f"adiabatic end energy pi^2/8 = {math.pi**2 / 8:.6f}")
CHECK_CLOSE(e_old_new, e_old, 1e-10, "sudden expansion keeps <H>")
CHECK_CLOSE(e_old, math.pi**2 / 2, 2e-5, "E_old = pi^2/2")
# 4.21 tritium 2s
p21 = aqm.sudden_transition_probability(2, 1, 0, 2, 1)
pn = [aqm.sudden_transition_probability(m, 1, 0, 2, 1) for m in range(1, 9)]
print(f"  4.21: P(2s) = {p21:.6f}, P(1s) + P(2s) = {p11 + p21:.6f}, sum n <= 8 = {sum(pn):.6f}")
CHECK_CLOSE(p21, 0.25, 1e-11, "P(2s) = 1/4")
CHECK_CLOSE(p11 + p21, 0.952332, 1e-6, "P(1s) + P(2s)")
CHECK(sum(pn) < 1, "bound s states do not exhaust the probability")
# 4.23 reduced mass
mu_ratio = aqm.M_P / (aqm.M_E + aqm.M_P)
print(f"  4.23: reduced mass: A = {a_rate * mu_ratio:.4e} s^-1, lambda = {lam_ly / mu_ratio * 1e9:.2f} nm")
CHECK_CLOSE(aqm.spontaneous_emission_rate(omega * mu_ratio, r_len / mu_ratio) / (a_rate * mu_ratio), 1.0, 1e-12,
            "A scales as mu")
CHECK_CLOSE(a_rate * mu_ratio / 1e8, 6.2649, 1e-4, "A = 6.2649e8")
CHECK_CLOSE(lam_ly / mu_ratio * 1e9, 121.57, 0.005, "lambda = 121.57 nm")
fs = aqm.ALPHA**2 / 32 * aqm.HARTREE_EV * aqm.EV / aqm.H_PLANCK          # 2p3/2 - 2p1/2 in Hz
CHECK_CLOSE(fs / 1e9, 11.0, 0.05, "2p fine structure about 11 GHz")
CHECK_CLOSE(fs / (a_rate / (2 * math.pi)), 110, 2, "a hundred times the natural width")
# 4.24 Lyman beta partial rate
rad3 = aqm.radial_dipole_integral(1, 0, 3, 1)
om3 = (1 - 1 / 9) / 2 * aqm.HARTREE_EV * aqm.EV / aqm.HBAR
a3 = aqm.spontaneous_emission_rate(om3, abs(rad3) / math.sqrt(3) * aqm.A0)
print(f"  4.24: radial 1s-3p {rad3:.6f} a0 (81/(64 sqrt6) = {81 / (64 * math.sqrt(6)):.6f}), A(3p -> 1s) = {a3:.4e} s^-1, "
      f"ratio to 2p {a3 / a_rate:.4f}")
CHECK_CLOSE(abs(rad3), 81 / (64 * math.sqrt(6)), 1e-11, "1s-3p radial integral")
CHECK_CLOSE(a3 / a_rate, ((4 / 9) / (3 / 8)) ** 3 * (81 / (64 * math.sqrt(6))) ** 2 / (128 * math.sqrt(6) / 243) ** 2,
            1e-10, "A ratio from omega^3 |r|^2")

sys.exit(book_finish(4))
