"""ch06.py - worked examples of Chapter 6, "Scattering in One Dimension:
Steps, Barriers and Tunneling".

Every number quoted in book/06-tunneling.md is printed here and checked
against an independent value: a hand formula, a different algebraic form,
a direct solution of the matching equations, a second method, or a known
constant. Units: hbar = m = 1 unless SI is stated.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qm

from scipy import constants as sc
from scipy import optimize


# ---------------------------------------------------------------------------
# Helpers the module does not have
# ---------------------------------------------------------------------------
def barrier_by_linear_solve(E, v0, a):
    """Solve the four matching conditions of the rectangular barrier V = v0 on
    [0, a] directly, as a 4x4 linear system (hbar = m = 1). Unknowns
    r, B, C, t with psi = e^{ikx} + r e^{-ikx}, B e^{iqx} + C e^{-iqx},
    t e^{ikx}, and q = sqrt(2(E - v0)) (imaginary below the top).
    Returns (r, t)."""
    k = math.sqrt(2 * E)
    q = np.sqrt(complex(2 * (E - v0)))
    eq, ea = np.exp(1j * q * a), np.exp(-1j * q * a)
    ek = np.exp(1j * k * a)
    M = np.array([
        [-1, 1, 1, 0],                       # psi(0):  1 + r = B + C
        [1j * k, 1j * q, -1j * q, 0],        # psi'(0): ik(1 - r) = iq(B - C)
        [0, eq, ea, -ek],                    # psi(a):  B e^{iqa} + C e^{-iqa} = t e^{ika}
        [0, 1j * q * eq, -1j * q * ea, -1j * k * ek],   # psi'(a)
    ], dtype=complex)
    rhs = np.array([1, 1j * k, 0, 0], dtype=complex)
    r, B, C, t = np.linalg.solve(M, rhs)
    return r, t


def t_double(E, w2=2.0):
    """Two barriers of height 1: [0, 2] and [5, 5 + w2] (gap 3)."""
    return qm.transfer_matrix_scattering(E, [0.0, 2.0, 5.0, 5.0 + w2], [0.0, 1.0, 0.0, 1.0, 0.0])[1]


def find_peak(f, lo, hi, n=1101):
    """Maximum of f on [lo, hi]: a scan, then Brent's method."""
    scan = np.linspace(lo, hi, n)
    vals = [f(e) for e in scan]
    i = int(np.argmax(vals))
    res = optimize.minimize_scalar(lambda e: -f(e), bracket=(scan[i - 1], scan[i], scan[i + 1]), tol=1e-12)
    return res.x, -res.fun


def sech2_exact(E, v0, al):
    """Landau-Lifshitz transmission of V0 sech^2(alpha x), hbar = m = 1."""
    k = math.sqrt(2 * E)
    s = math.sqrt(2 * v0 / al**2 - 0.25)
    sh2 = math.sinh(math.pi * k / al) ** 2
    return sh2 / (sh2 + math.cosh(math.pi * s) ** 2)


def sech2_wkb(E, v0, al):
    """Closed-form WKB exponent of the sech^2 barrier: exp(-2 pi (sqrt(2V0) - k)/alpha)."""
    return math.exp(-2 * math.pi * (math.sqrt(2 * v0) - math.sqrt(2 * E)) / al)


def sech2_staircase(E, v0, al, nsteps, half=30.0):
    xe = np.linspace(-half, half, nsteps + 1)
    xm = (xe[:-1] + xe[1:]) / 2
    return qm.transfer_matrix_scattering(E, xe, np.r_[0.0, v0 / np.cosh(al * xm) ** 2, 0.0])[1]


ME, HB, EV = qm.M_E, qm.HBAR, qm.EV
RY_A0SQ = qm.HARTREE_EV / 2 * (qm.A0 * 1e10) ** 2      # hbar^2/(2 m_e) in eV angstrom^2


# ===========================================================================
# 6.1 Unbound states and probability current
# ===========================================================================
example("6.1", "An electron at 1 eV as a plane wave")
k_e = math.sqrt(2 * ME * 1 * EV) / HB
lam = 2 * math.pi / k_e
v_e = HB * k_e / ME
print(f"k = sqrt(2mE)/hbar = {k_e * 1e-9:.4f} /nm   wavelength 2 pi/k = {lam * 1e9:.4f} nm")
print(f"speed hbar k/m = {v_e:.4e} m/s   sqrt(2E/m) = {math.sqrt(2 * EV / ME):.4e} m/s")
CHECK_CLOSE(lam, float(qm.de_broglie_wavelength(1.0)), 1e-12, "2 pi/k = h/p (Chapter 1's de Broglie wavelength)")
CHECK_CLOSE(v_e, math.sqrt(2 * EV / ME), 1e-12, "hbar k/m = sqrt(2E/m)")
CHECK_CLOSE(k_e * 1e-10, math.sqrt(1.0 / RY_A0SQ), 1e-9, "k = sqrt(E/(Ry a0^2)) in 1/angstrom")

example("6.2", "A broad packet is nearly a plane wave")
x, dx, _ = qm.fft_periodic_grid(4096, 800.0)
print("  sigma    Delta k    1/(2 sigma)   Delta E/E0 ~ 2 Delta k/k0 (k0 = 1)")
for sigma in (2.0, 20.0, 50.0):
    psi = qm.gaussian_packet(x, sigma, k0=1.0)
    p_mean, dk = qm.momentum_spread_fft(psi, x)
    print(f"  {sigma:5.0f}   {dk:.6f}   {1 / (2 * sigma):.6f}      {2 * dk:.6f}")
    CHECK_CLOSE(dk, 1 / (2 * sigma), 1e-8, f"Delta k = 1/(2 sigma) at sigma = {sigma}")
    CHECK_CLOSE(p_mean, 1.0, 1e-8, "<k> = k0")

example("6.3", "The current of a plane wave")
x, dx, _ = qm.fft_periodic_grid(256, 2 * math.pi * 10)   # k = 1 and k = 0.5 fit the box
for k, amp in ((1.0, 1.0), (1.0, 0.5), (0.5, 1.0)):
    j = qm.probability_current(amp * np.exp(1j * k * x), dx)
    print(f"  A = {amp:.1f}, k = {k:.1f}:  j = {j.mean():.10f} at every grid point   hbar k |A|^2/m = {k * amp**2:.4f}")
    CHECK_CLOSE(j.mean(), k * amp**2, 1e-12, "j = hbar k |A|^2 / m")
    CHECK(j.max() - j.min() < 1e-12, "plane-wave current is uniform")

# --- 6.1.2
example("6.4", "Density ripples, current does not")
rr = 0.4 * np.exp(0.7j)
x, dx, _ = qm.fft_periodic_grid(512, 2 * math.pi * 10)
psi = np.exp(1j * x) + rr * np.exp(-1j * x)
rho, j = np.abs(psi) ** 2, qm.probability_current(psi, dx)
print(f"psi = e^(ix) + r e^(-ix), |r| = {abs(rr):.1f}")
print(f"  density: min {rho.min():.6f} = (1 - |r|)^2 = {(1 - abs(rr))**2:.6f},  max {rho.max():.6f} = (1 + |r|)^2 = {(1 + abs(rr))**2:.6f}")
print(f"  current: min {j.min():.10f}, max {j.max():.10f};  1 - |r|^2 = {1 - abs(rr)**2:.10f}")
CHECK_CLOSE(rho.min(), (1 - abs(rr)) ** 2, 1e-3, "density minimum (1 - |r|)^2 (grid-limited)")
CHECK_CLOSE(rho.max(), (1 + abs(rr)) ** 2, 1e-3, "density maximum (1 + |r|)^2 (grid-limited)")
CHECK(abs(j.max() - (1 - abs(rr) ** 2)) < 1e-12 and abs(j.min() - (1 - abs(rr) ** 2)) < 1e-12,
      "current = k(1 - |r|^2) at every point")

example("6.5", "Evanescent waves and the current under a barrier")
kap = 1.0
xs = np.linspace(0.0, 2.0, 200001)
h = xs[1] - xs[0]
j_decay = qm.probability_current(np.exp(-kap * xs) + 0j, h, spectral=False)
ca, cb = 0.3 + 0.0j, np.exp(0.5j)
j_mix = qm.probability_current(ca * np.exp(kap * xs) + cb * np.exp(-kap * xs), h, spectral=False)
want = 2 * kap * np.imag(ca * np.conj(cb))
print(f"psi = e^(-x):                 max |j| < 1e-14: {np.abs(j_decay).max() < 1e-14}")
print(f"psi = 0.3 e^(x) + e^(0.5i) e^(-x): j from {j_mix.min():.8f} to {j_mix.max():.8f}")
print(f"  2 kappa Im(a b*) = {want:.8f}")
CHECK(np.abs(j_decay).max() < 1e-14, "a single real exponential carries no current")
CHECK(abs(j_mix.min() - want) < 1e-8 and abs(j_mix.max() - want) < 1e-8, "j = 2 kappa Im(a b*) everywhere")
CHECK_CLOSE(want, -2 * 0.3 * math.sin(0.5), 1e-15, "Im(a b*) = -0.3 sin 0.5")

# ===========================================================================
# 6.2 The potential step
# ===========================================================================
example("6.6", "Step amplitudes at E = 2V0")
r, t = qm.step_amplitudes(2.0, 1.0)
print(f"k1 = 2, k2 = sqrt(2):  r = {r.real:.6f}  (3 - 2 sqrt 2 = {3 - 2 * math.sqrt(2):.6f})")
print(f"                      t = {t.real:.6f}  (4 - 2 sqrt 2 = {4 - 2 * math.sqrt(2):.6f})")
print(f"1 + r = {1 + r.real:.6f} = t;  k1(1 - r) = {2 * (1 - r.real):.6f} = k2 t = {math.sqrt(2) * t.real:.6f}")
CHECK_CLOSE(r.real, 3 - 2 * math.sqrt(2), 1e-14, "r = 3 - 2 sqrt 2")
CHECK_CLOSE(t.real, 4 - 2 * math.sqrt(2), 1e-14, "t = 4 - 2 sqrt 2")
CHECK(abs(r.imag) < 1e-15 and abs(t.imag) < 1e-15, "r, t real above the step")
CHECK_CLOSE(2 * (1 - r.real), math.sqrt(2) * t.real, 1e-14, "derivative matching")

example("6.7", "The flux factor")
print("  E/V0    R          T = (k2/k1)|t|^2   |t|^2      R + T")
for E in (1.05, 1.25, 2.0, 5.0, 10.0):
    R, T = qm.step_coefficients(E, 1.0)
    _, tt = qm.step_amplitudes(E, 1.0)
    k1, k2 = math.sqrt(2 * E), math.sqrt(2 * (E - 1))
    print(f"  {E:5.2f}   {R:.6f}   {T:.6f}           {abs(tt)**2:.6f}   {R + T:.10f}")
    CHECK_CLOSE(T, 4 * k1 * k2 / (k1 + k2) ** 2, 1e-14, f"T = 4k1k2/(k1+k2)^2 at E = {E}")
    CHECK_CLOSE(R + T, 1.0, 1e-14, f"R + T = 1 at E = {E}")
    CHECK(abs(tt) ** 2 > 1.0, "|t|^2 > 1 above a step up")
R2, T2 = qm.step_coefficients(2.0, 1.0)
CHECK_CLOSE(R2, 0.029437, 5e-7, "R(2V0) = 0.029437")
CHECK_CLOSE(T2, 0.970563, 5e-7, "T(2V0) = 0.970563")

example("6.8", "Quantum reflection: high energy and the other side")
R10, _ = qm.step_coefficients(10.0, 1.0)
R100, _ = qm.step_coefficients(100.0, 1.0)
print(f"R(10 V0) = {R10:.4e}   (V0/4E)^2 = {(1 / 40) ** 2:.4e}")
print(f"R(100 V0) = {R100:.4e}   (V0/4E)^2 = {(1 / 400) ** 2:.4e}")
Rback, Tback = qm.step_coefficients(1.0, -1.0)     # from the high side: E - V0 = 1, drop by 1
print(f"same wave numbers, incident from the high side: R = {Rback:.6f}, T = {Tback:.6f}")
n_glass = 1.5
print(f"light at normal incidence on glass, n = 1.5: R = ((n - 1)/(n + 1))^2 = {((n_glass - 1) / (n_glass + 1)) ** 2:.4f}")
CHECK_CLOSE(R10 / (1 / 40) ** 2, 1.0, 0.11, "R -> (V0/4E)^2 at E = 10 V0 (10% level)")
CHECK_CLOSE(R100 / (1 / 400) ** 2, 1.0, 0.011, "R -> (V0/4E)^2 at E = 100 V0 (1% level)")
CHECK_CLOSE(Rback, R2, 1e-14, "reflection is the same from either side")
CHECK_CLOSE(((n_glass - 1) / (n_glass + 1)) ** 2, 0.04, 1e-15, "Fresnel R = 0.04")

# --- 6.2.2
example("6.9", "Below the step: total reflection with a phase")
print("  E/V0   kappa/k    r                     |r|        phase/pi   -2 arctan(kappa/k)/pi")
for E in (0.1, 0.5, 0.9):
    r, t = qm.step_amplitudes(E, 1.0)
    R, T = qm.step_coefficients(E, 1.0)
    k, kap = math.sqrt(2 * E), math.sqrt(2 * (1 - E))
    ph = math.atan2(r.imag, r.real)
    print(f"  {E:4.1f}   {kap / k:.6f}   {r.real:+.6f}{r.imag:+.6f}i   {abs(r):.10f}   {ph / math.pi:+.6f}   {-2 * math.atan(kap / k) / math.pi:+.6f}")
    CHECK_CLOSE(abs(r), 1.0, 1e-14, f"|r| = 1 at E = {E}")
    CHECK(T == 0.0, "T = 0 below the step")
    CHECK_CLOSE(ph, -2 * math.atan(kap / k), 1e-14, "phase of r = -2 arctan(kappa/k)")
r_half, t_half = qm.step_amplitudes(0.5, 1.0)
CHECK(abs(r_half - (-1j)) < 1e-15, "r = -i at E = V0/2")

example("6.10", "How far the wave gets in")
kap_si = math.sqrt(2 * ME * (2 - 1) * EV) / HB
r, t = qm.step_amplitudes(1 * EV, 2 * EV, mass=ME, hbar=HB)
print(f"electron at 1 eV, step of 2 eV: kappa = {kap_si * 1e-9:.4f} /nm, depth 1/kappa = {1e9 / kap_si:.4f} nm")
print(f"  t = {t.real:.6f}{t.imag:+.6f}i,  |psi(0)|^2 = |t|^2 = {abs(t)**2:.6f}  (incident density 1)")
print(f"  |psi(1/kappa)|^2 = {abs(t)**2 * math.exp(-2):.6f}, |psi(1 nm)|^2 = {abs(t)**2 * math.exp(-2 * kap_si * 1e-9):.3e}")
xs = np.linspace(0, 1e-9, 100001)
jin = qm.probability_current(t * np.exp(-kap_si * xs), xs[1] - xs[0], mass=ME, hbar=HB, spectral=False)
print(f"  current inside: max |j| / (hbar k/m) < 1e-14: {np.abs(jin).max() / v_e < 1e-14}")
CHECK_CLOSE(abs(t) ** 2, 2.0, 1e-12, "|t|^2 = 4k^2/(k^2 + kappa^2) = 2 at k = kappa")
CHECK_CLOSE(kap_si, k_e, 1e-12, "kappa = k when V0 - E = E")
CHECK(np.abs(jin).max() / v_e < 1e-14, "no current inside the step")
CHECK_CLOSE(abs(t) ** 2 * math.exp(-2 * kap_si * 1e-9) / (2 * math.exp(-2 * k_e * 1e-9)), 1.0, 1e-9, "density at 1 nm")

example("6.11", "The hard wall as a limit")
print("  V0        kappa       r                     |psi(0)| = |1 + r|   2k/sqrt(k^2 + kappa^2)")
for v0 in (10.0, 100.0, 1e4):
    r, t = qm.step_amplitudes(1.0, v0)
    k, kap = math.sqrt(2.0), math.sqrt(2 * (v0 - 1))
    print(f"  {v0:7.0f}   {kap:9.4f}   {r.real:+.6f}{r.imag:+.6f}i   {abs(1 + r):.6f}             {2 * k / math.hypot(k, kap):.6f}")
    CHECK_CLOSE(abs(1 + r), 2 * k / math.hypot(k, kap), 1e-13, f"|1 + r| = |t| = 2k/sqrt(k^2 + kappa^2) at V0 = {v0}")
CHECK(abs(qm.step_amplitudes(1.0, 1e8)[0] + 1) < 1e-3, "r -> -1 as V0 -> infinity")

# ===========================================================================
# 6.3 The rectangular barrier
# ===========================================================================
example("6.12", "Solving the four matching conditions")
print("  V0 = 1, a = 1:   E     |r|^2 + |t|^2    T (4x4 solve)    T (closed form)")
for E in (0.2, 0.5, 0.9):
    r, t = barrier_by_linear_solve(E, 1.0, 1.0)
    tc = float(qm.barrier_transmission(E, 1.0, 1.0))
    print(f"                 {E:4.1f}   {abs(r)**2 + abs(t)**2:.10f}   {abs(t)**2:.8f}       {tc:.8f}")
    CHECK_CLOSE(abs(r) ** 2 + abs(t) ** 2, 1.0, 1e-13, f"|r|^2 + |t|^2 = 1 at E = {E}")
    CHECK_CLOSE(abs(t) ** 2, tc, 1e-13, f"4x4 solve = barrier_transmission at E = {E}")
CHECK_CLOSE(float(qm.barrier_transmission(0.2, 1.0, 1.0)), 0.19407250, 5e-9, "T(0.2) = 0.19407250")

example("6.13", "An electron at a thin barrier (SI)")
kap = math.sqrt(2 * ME * (2 - 1) * EV) / HB
print(f"E = 1 eV, V0 = 2 eV: kappa = {kap * 1e-9:.4f} /nm")
print("  a (nm)   T (transfer matrix)   1/cosh^2(kappa a)")
for a_nm in (0.25, 0.5, 1.0):
    _, tt = qm.transfer_matrix_scattering(1 * EV, [0.0, a_nm * 1e-9], [0.0, 2 * EV, 0.0], mass=ME, hbar=HB)
    exact = 1 / math.cosh(kap * a_nm * 1e-9) ** 2
    print(f"  {a_nm:5.2f}    {tt:.6e}          {exact:.6e}")
    CHECK_CLOSE(tt / exact, 1.0, 1e-11, f"T = 1/cosh^2(kappa a) at a = {a_nm} nm")
CHECK_CLOSE(1 / math.cosh(kap * 0.5e-9) ** 2, 0.023547, 5e-7, "T(0.5 nm) = 0.023547")
CHECK_CLOSE(math.cosh(kap * 1e-9) ** 2 / math.cosh(kap * 0.5e-9) ** 2, 166.0, 0.003, "doubling 0.5 -> 1 nm divides T by ~166")

example("6.14", "The thick-barrier limit")
print("  V0 = 1, E = 0.2:  a     exact T        16E(V0-E)/V0^2 e^(-2 kappa a)   ratio")
E = 0.2
kap = math.sqrt(2 * (1 - E))
pref = 16 * E * (1 - E)
for a in (0.5, 1.0, 2.0, 4.0):
    ex = float(qm.barrier_transmission(E, 1.0, a))
    approx = pref * math.exp(-2 * kap * a)
    print(f"                  {a:3.1f}   {ex:.6e}   {approx:.6e}                    {ex / approx:.6f}")
ex4 = float(qm.barrier_transmission(E, 1.0, 4.0))
slope = (math.log(float(qm.barrier_transmission(E, 1.0, 4.01))) - math.log(float(qm.barrier_transmission(E, 1.0, 3.99)))) / 0.02
print(f"d ln T/da at a = 4: {slope:.6f}   -2 kappa = {-2 * kap:.6f}")
CHECK_CLOSE(ex4 / (pref * math.exp(-2 * kap * 4)), 1.0, 2e-3, "ratio -> 1 for a thick barrier")
CHECK_CLOSE(slope, -2 * kap, 1e-4, "d ln T/da -> -2 kappa")
CHECK_CLOSE(pref, 2.56, 1e-14, "prefactor 16 E (V0 - E)/V0^2 = 2.56")

example("6.15", "The tunnelling microscope")
kappa_stm = math.sqrt(2 * ME * 4.5 * EV) / HB
per_A = math.exp(2 * kappa_stm * 1e-10)
print(f"work function 4.5 eV: kappa = {kappa_stm * 1e-9:.4f} /nm = {kappa_stm * 1e-10:.4f} /angstrom")
print(f"current ratio per angstrom of gap: e^(2 kappa * 1 A) = {per_A:.3f}")
print(f"over 5 angstrom: {per_A ** 5:.3e}")
CHECK_CLOSE(kappa_stm * 1e-10, math.sqrt(4.5 / RY_A0SQ), 1e-9, "kappa = sqrt(phi/(Ry a0^2)) in 1/angstrom")
CHECK_CLOSE(per_A, 8.790, 5e-4, "8.790 per angstrom")

# --- 6.3.2
example("6.16", "Above the top")
print("  V0 = 1, a = 1:   E      T (closed form)   T (4x4 solve)   classical")
for E in (1.5, 2.0, 5.0):
    tc = float(qm.barrier_transmission(E, 1.0, 1.0))
    _, t = barrier_by_linear_solve(E, 1.0, 1.0)
    print(f"                 {E:4.1f}    {tc:.8f}        {abs(t)**2:.8f}      1")
    CHECK_CLOSE(abs(t) ** 2, tc, 1e-13, f"4x4 solve = sin^2 form at E = {E}")
CHECK_CLOSE(float(qm.barrier_transmission(1.5, 1.0, 1.0)), 0.80904547, 5e-9, "T(1.5) = 0.80904547")

example("6.17", "Transmission resonances of a barrier with a = 2")
print("  n   E_n = V0 + n^2 pi^2/(2a^2)   T (transfer matrix)   inside wavelength 2 pi/q")
for n in (1, 2, 3):
    e_n = 1.0 + (n * math.pi / 2.0) ** 2 / 2
    tt = qm.transfer_matrix_scattering(e_n, [0.0, 2.0], [0.0, 1.0, 0.0])[1]
    q = math.sqrt(2 * (e_n - 1))
    print(f"  {n}   {e_n:9.6f}                   {tt:.10f}          {2 * math.pi / q:.6f}")
    CHECK_CLOSE(tt, 1.0, 1e-12, f"T = 1 at resonance n = {n}")
    CHECK_CLOSE(2 * math.pi / q, 4.0 / n, 1e-12, "a = n half-wavelengths")
e_min, t_min = find_peak(lambda e: -qm.transfer_matrix_scattering(e, [0.0, 2.0], [0.0, 1.0, 0.0])[1], 2.4, 5.8)
t_min = -t_min
print(f"  minimum between n = 1 and 2: E = {e_min:.6f}, T = {t_min:.6f}")
e_mid = 1.0 + (1.5 * math.pi / 2.0) ** 2 / 2
t_mid = 1 / (1 + 1 / (4 * e_mid * (e_mid - 1)))
print(f"  at q a = 3 pi/2 (sin^2 = 1): E = {e_mid:.6f}, T = {t_mid:.6f}")
CHECK_CLOSE(float(qm.barrier_transmission(e_mid, 1.0, 2.0)), t_mid, 1e-13, "T at sin^2 = 1")
CHECK(t_min < t_mid and 2.233701 < e_min < e_mid, "the minimum lies below q a = 3 pi/2, above the n = 1 resonance")

# ===========================================================================
# 6.4 Transfer matrices, WKB, resonant tunnelling
# ===========================================================================
example("6.18", "Transfer matrix against the closed form")
print("  barrier V0 = 1, a = 1:   E      closed form    transfer matrix   |R + T - 1| < 1e-12")
worst = 0.0
for E in (0.2, 0.5, 0.9, 1.5, 2.0, 5.0):
    R, T = qm.transfer_matrix_scattering(E, [0.0, 1.0], [0.0, 1.0, 0.0])
    tc = float(qm.barrier_transmission(E, 1.0, 1.0))
    print(f"                         {E:5.2f}    {tc:.8f}     {T:.8f}        {abs(R + T - 1) < 1e-12}")
    worst = max(worst, abs(T - tc))
    CHECK(abs(R + T - 1) < 1e-12, "R + T = 1 at E = %g", E)
CHECK(worst < 1e-12, "transfer matrix = closed form to 1e-12 at all six energies")

example("6.19", "A random staircase")
rng = np.random.default_rng(1)
edges = np.cumsum(rng.uniform(0.2, 1.0, 12))
pots = np.r_[0.0, rng.uniform(-1.0, 2.0, 11), 0.3]
R, T = qm.transfer_matrix_scattering(0.8, edges, pots)
print(f"11 layers (seed 1), edges {edges[0]:.3f} ... {edges[-1]:.3f}, V from {pots[1:-1].min():.3f} to {pots[1:-1].max():.3f}")
print(f"E = 0.8 from the left:  R = {R:.6f}, T = {T:.6f}, |R + T - 1| < 1e-12: {abs(R + T - 1) < 1e-12}")
Rb, Tb = qm.transfer_matrix_scattering(0.8, -edges[::-1], pots[::-1])
print(f"E = 0.8 from the right: R = {Rb:.6f}, T = {Tb:.6f}")
n_forbidden = int(np.sum(pots[1:-1] > 0.8))
print(f"layers with V > E (forbidden): {n_forbidden}")
CHECK(abs(R + T - 1) < 1e-12, "R + T = 1 for the random stack")
CHECK(abs(Tb - T) < 1e-12, "T is the same from either side (reciprocity)")
CHECK_CLOSE(T, 0.865611, 5e-7, "T = 0.865611")

example("6.20", "A smooth barrier as a staircase")
v0, al, E = 1.0, 0.5, 0.5
t_ex = sech2_exact(E, v0, al)
print(f"V0 sech^2(x/2), E = 0.5: exact T = {t_ex:.6e}")
print("  steps   staircase T     relative error   error ratio")
prev = None
for ns in (750, 1500, 3000, 6000):
    ts = sech2_staircase(E, v0, al, ns)
    err = ts / t_ex - 1
    ratio = "-" if prev is None else f"{prev / err:.3f}"
    print(f"  {ns:5d}   {ts:.6e}    {err:+.3e}       {ratio}")
    if prev is not None:
        CHECK_CLOSE(prev / err, 4.0, 0.01, "staircase error falls as 1/N^2")
    prev = err
CHECK_CLOSE(sech2_staircase(E, v0, al, 6000) / t_ex, 1.0, 1e-5, "6000 steps reproduce the exact T to 1e-5")
rich = (4 * sech2_staircase(E, v0, al, 6000) - sech2_staircase(E, v0, al, 3000)) / 3
CHECK(abs(rich / t_ex - 1) < 3e-10, "Richardson (4 T6000 - T3000)/3 good to 2e-10")
CHECK(abs(1 / math.cosh(0.5 * 30) ** 2 - 4e-13) < 0.5e-13, "sech^2(15) ~ 4e-13")

# --- 6.4.2
example("6.21", "WKB against the exact rectangular barrier")
print("  E = V0/2:   a     exact T        exp(-2 kappa a)   exact/WKB")
for a in (0.5, 1.0, 2.0, 5.0):
    exact = float(qm.barrier_transmission(0.5, 1.0, a))
    xg = np.linspace(-1.0, a + 1.0, 200001)
    wkb = qm.wkb_transmission(0.5, xg, np.where((xg > 0) & (xg < a), 1.0, 0.0))
    print(f"            {a:4.1f}   {exact:.6e}   {math.exp(-2 * a):.6e}      {exact / math.exp(-2 * a):.4f}")
    CHECK_CLOSE(exact, 1 / math.cosh(a) ** 2, 1e-14, f"exact T = 1/cosh^2(kappa a) at a = {a}")
    CHECK_CLOSE(wkb / math.exp(-2 * a), 1.0, 1e-4, f"wkb_transmission = exp(-2 kappa a) at a = {a}")
CHECK_CLOSE(float(qm.barrier_transmission(0.5, 1.0, 5.0)) / math.exp(-10.0), 4.0, 1e-3, "exact/WKB -> 4")

example("6.22", "WKB on a smooth barrier")
xs = np.linspace(-30.0, 30.0, 600001)
t_w = qm.wkb_transmission(0.5, xs, 1.0 / np.cosh(0.5 * xs) ** 2)
print(f"V0 = 1, alpha = 0.5, E = 0.5: exact {sech2_exact(0.5, 1.0, 0.5):.6e}, WKB {t_w:.6e}, exact/WKB {sech2_exact(0.5, 1.0, 0.5) / t_w:.4f}")
CHECK_CLOSE(t_w / sech2_wkb(0.5, 1.0, 0.5), 1.0, 1e-6, "wkb_transmission = closed-form exponent")
print("  alpha   exact/WKB at E = 0.1, 0.3, 0.5     exp(pi alpha/(4 sqrt(2 V0)))")
for al in (0.5, 0.25, 0.1):
    ratios = [sech2_exact(e, 1.0, al) / sech2_wkb(e, 1.0, al) for e in (0.1, 0.3, 0.5)]
    approx = math.exp(math.pi * al / (4 * math.sqrt(2.0)))
    print(f"  {al:4.2f}    {ratios[0]:.4f}  {ratios[1]:.4f}  {ratios[2]:.4f}             {approx:.4f}")
    CHECK(max(abs(r - approx) for r in ratios) < 0.01, "exact/WKB within 0.01 of the estimate at alpha = %g", al)

example("6.23", "Gamow's estimate for alpha decay")
m_alpha = sc.physical_constants["alpha particle mass"][0]
e2 = sc.e ** 2 / (4 * math.pi * sc.epsilon_0)
gam = {}
print("  nucleus   Q (MeV)  Z'  R (fm)  b (fm)   G (closed)  G (wkb_transmission)  e^-G        tau = (2R/v) e^G")
for name, Q, Z, A in (("U-238", 4.27, 90, 234), ("Po-212", 8.95, 82, 208)):
    E = Q * 1e6 * sc.e
    R = 1.2e-15 * A ** (1 / 3)
    b = 2 * Z * e2 / E
    k = math.sqrt(2 * m_alpha * E) / sc.hbar
    G = 2 * k * b * (math.acos(math.sqrt(R / b)) - math.sqrt(R / b * (1 - R / b)))
    r = R + (b - R) * (1 - (1 - np.linspace(0.0, 1.0, 200001)) ** 2)     # dense near b
    G_num = -math.log(qm.wkb_transmission(E, r, 2 * Z * e2 / r, mass=m_alpha, hbar=sc.hbar))
    v = math.sqrt(2 * E / m_alpha)
    tau = 2 * R / v * math.exp(G)
    gam[name] = (G, tau)
    print(f"  {name:7s}   {Q:5.2f}    {Z}  {R * 1e15:5.2f}   {b * 1e15:5.1f}    {G:7.3f}     {G_num:7.3f}               {math.exp(-G):.2e}    {tau:.1e} s")
    CHECK_CLOSE(G_num, G, 1e-6, f"numerical WKB exponent = closed form for {name}")
    eta = 2 * Z * e2 / (sc.hbar * v)
    CHECK_CLOSE(math.pi * k * b, 2 * math.pi * eta, 1e-12, f"leading term pi k b = 2 pi eta for {name}")
ratio_est = gam["U-238"][1] / gam["Po-212"][1]
t_u = 4.468e9 * 365.25 * 86400 / math.log(2)
t_po = 0.3e-6 / math.log(2)
print(f"  measured mean lives t_1/2/ln 2: U-238 {t_u:.1e} s (estimate/measured {gam['U-238'][1] / t_u:.0e}),"
      f" Po-212 {t_po:.1e} s (estimate/measured {gam['Po-212'][1] / t_po:.0f})")
print(f"  lifetime ratio U/Po: estimate {ratio_est:.1e}, measured {t_u / t_po:.1e}, off by a factor {ratio_est / (t_u / t_po):.0f}")
CHECK(1e24 < ratio_est < 1e26 and 1e23 < t_u / t_po < 1e24, "both ratios near 10^24")
CHECK(10 < ratio_est / (t_u / t_po) < 30, "the estimate gets the ratio within a factor 30")

# --- 6.4.3
example("6.24", "Two barriers in series")
e_res, t_res = find_peak(t_double, 0.05, 0.6)
t1 = float(qm.barrier_transmission(e_res, 1.0, 2.0))
print(f"barriers [0, 2] and [5, 7], V0 = 1: first resonance E = {e_res:.6f}, T = {t_res:.8f}")
print(f"  one barrier alone T1 = {t1:.6f}, product T1 T2 = {t1 * t1:.3e}")
off = t_double(0.15)
t1off = float(qm.barrier_transmission(0.15, 1.0, 2.0))
print(f"  off resonance, E = 0.15: two barriers {off:.3e}, one barrier {t1off:.3e}, product {t1off**2:.3e}")
CHECK_CLOSE(t_res, 1.0, 1e-8, "symmetric double barrier: T = 1 at resonance")
CHECK(t_res > 20 * t1, "two barriers transmit more than one at resonance")
CHECK(off < t1off ** 2, "off resonance two barriers transmit less than the product")
CHECK_CLOSE(e_res, 0.244935, 5e-7, "E_res = 0.244935")

example("6.25", "The resonances are the levels of the well")
wl = qm.finite_well_energies(1.5, 1.0) + 1.0          # measured from the well bottom
e_res2, t_res2 = find_peak(t_double, 0.7, 0.95)
print(f"finite well, width 3, depth 1: levels {wl[0]:.6f}, {wl[1]:.6f} (above the bottom)")
print(f"double-barrier resonances:     E = {e_res:.6f}, {e_res2:.6f}   (T = {t_res:.6f}, {t_res2:.6f})")
print(f"infinite well of width 3: pi^2/18 = {math.pi**2 / 18:.6f}, 4 pi^2/18 = {4 * math.pi**2 / 18:.6f}")
print(f"relative offsets: {e_res / wl[0] - 1:+.4f}, {e_res2 / wl[1] - 1:+.4f};  kappa a at the resonances: {2 * math.sqrt(2 * (1 - e_res)):.3f}, {2 * math.sqrt(2 * (1 - e_res2)):.3f}")
CHECK(abs(e_res - wl[0]) / wl[0] < 0.005, "first resonance within 0.5% of the well level")
CHECK(0.02 < abs(e_res2 - wl[1]) / wl[1] < 0.05, "second resonance 2-5% from the well level")
CHECK_CLOSE(t_res2, 1.0, 1e-8, "second resonance also T = 1")
CHECK(wl[0] < math.pi**2 / 18, "finite-well level below the infinite-well level")

example("6.26", "Width and lifetime of the resonance")
half = t_res / 2
lo = optimize.brentq(lambda e: t_double(e) - half, e_res - 0.05, e_res, xtol=1e-14)
hi = optimize.brentq(lambda e: t_double(e) - half, e_res, e_res + 0.05, xtol=1e-14)
fwhm = hi - lo
v = math.sqrt(2 * e_res)
kap = math.sqrt(2 * (1 - e_res))
L_eff = 3.0 + 2 / kap
gamma_est = 2 * t1 * v / (2 * L_eff)
print(f"full width at half maximum: Gamma = {fwhm:.6e}")
print(f"estimate (T1 + T2) v/(2 L_eff): v = {v:.6f}, L_eff = 3 + 2/kappa = {L_eff:.6f}, Gamma = {gamma_est:.6e}")
print(f"lifetime hbar/Gamma = {1 / fwhm:.1f} time units, round trip 2 L_eff/v = {2 * L_eff / v:.2f}")
mid = t_double(e_res + fwhm)
print(f"Lorentzian check: T(E_res + Gamma) = {mid:.4f} (Lorentzian 0.2)")
CHECK_CLOSE(gamma_est / fwhm, 1.0, 0.02, "Fabry-Perot width estimate within 2%")
CHECK_CLOSE(mid, 0.2, 0.01, "Lorentzian line shape: T = 1/5 one width from the peak")

# ===========================================================================
print("\n--- Exercise answers")
# 6.1: electron wavelength vs a 0.5 nm barrier
print(f"6.1  proton at 1 eV: k = {math.sqrt(2 * qm.M_P * EV) / HB * 1e-9:.1f} /nm, wavelength {2 * math.pi * HB / math.sqrt(2 * qm.M_P * EV) * 1e12:.2f} pm")
CHECK_CLOSE(2 * math.pi * HB / math.sqrt(2 * qm.M_P * EV), float(qm.de_broglie_wavelength(1.0, mass=qm.M_P)), 1e-12, "proton wavelength")
# 6.2: energy spread of a sigma = 20 packet
print(f"6.2  sigma = 20, k0 = 1: Delta E = hbar^2 k0 Delta k/m = {1.0 / 40:.4f}")
# 6.3: current of cos(kx)
x, dx, _ = qm.fft_periodic_grid(256, 2 * math.pi * 10)
print(f"6.3  max |j| for cos(x) < 1e-13: {np.abs(qm.probability_current(np.cos(x) + 0j, dx)).max() < 1e-13}")
CHECK(np.abs(qm.probability_current(np.cos(x) + 0j, dx)).max() < 1e-13, "standing wave carries no current")
# 6.5: step down to -3E
r_drop, t_drop = qm.step_coefficients(1.0, -3.0)
print(f"6.5  step down V0 = -3E: R = {r_drop:.6f}, T = {t_drop:.6f}")
CHECK_CLOSE(r_drop, 1 / 9, 1e-14, "R = 1/9")
# 6.6: R just above the step
for E in (1.001, 1.01):
    print(f"6.6  E = {E}: R = {qm.step_coefficients(E, 1.0)[0]:.4f}")
k1, k2 = math.sqrt(2 * 1.01), math.sqrt(0.02)
CHECK_CLOSE(qm.step_coefficients(1.01, 1.0)[0], ((k1 - k2) / (k1 + k2)) ** 2, 1e-14, "R(1.01)")
CHECK_CLOSE(1 - qm.step_coefficients(1.001, 1.0)[0], 4 * math.sqrt(0.001 / 1.001), 0.01, "1 - R ~ 4 sqrt((E-V0)/E)")
for E in (1.01, 1.001):
    print(f"     approximation 4 sqrt((E - V0)/E) = {4 * math.sqrt((E - 1) / E):.3f}, exact 1 - R = {1 - qm.step_coefficients(E, 1.0)[0]:.3f}")
CHECK_CLOSE(4 * math.sqrt(0.01 / 1.01), 0.398, 5e-4, "0.398")
CHECK_CLOSE(4 * math.sqrt(0.001 / 1.001), 0.126, 5e-4, "0.126")
# Example 6.8 text: k2/k1 = 1/1.5 at E = 1.8 V0
R18 = qm.step_coefficients(1.8, 1.0)[0]
print(f"     step at E = 1.8 V0: k2/k1 = {math.sqrt(0.8 / 1.8):.6f}, R = {R18:.4f}")
CHECK_CLOSE(R18, 0.04, 1e-12, "E = 1.8 V0 reflects like glass")
# 6.7: proton penetration depth at 1 eV below a 2 eV step
d_p = HB / math.sqrt(2 * qm.M_P * EV)
print(f"6.7  proton depth 1/kappa = {d_p * 1e12:.3f} pm, electron/proton = {1e9 / kap_si / (d_p * 1e9):.2f}")
CHECK_CLOSE((1 / kap_si) / d_p, math.sqrt(qm.M_P / ME), 1e-12, "depth ratio sqrt(m_p/m_e)")
# 6.9: E -> V0 limit
t_top = float(qm.barrier_transmission(1.0, 1.0, 1.0))
t_near = qm.transfer_matrix_scattering(1.0 + 1e-7, [0.0, 1.0], [0.0, 1.0, 0.0])[1]
t_below = qm.transfer_matrix_scattering(1.0 - 1e-7, [0.0, 1.0], [0.0, 1.0, 0.0])[1]
print(f"6.9 E = V0: T = {t_top:.6f}; transfer matrix at V0 +- 1e-7: {t_near:.8f}, {t_below:.8f}")
CHECK_CLOSE(t_top, 2 / 3, 1e-14, "1/(1 + V0 a^2/2) = 2/3")
CHECK_CLOSE(t_near, 2 / 3, 5e-8, "approached from above")
CHECK_CLOSE(t_below, 2 / 3, 5e-8, "approached from below")
# 6.10: proton at the same SI barrier
_, tp = qm.transfer_matrix_scattering(1 * EV, [0.0, 0.5e-9], [0.0, 2 * EV, 0.0], mass=qm.M_P, hbar=HB)
kp = math.sqrt(2 * qm.M_P * EV) / HB
print(f"6.10 proton, 1 eV, 2 eV, 0.5 nm: kappa a = {kp * 0.5e-9:.1f}, T = {tp:.2e}")
CHECK_CLOSE(tp * math.cosh(kp * 0.5e-9) ** 2, 1.0, 1e-9, "proton T = 1/cosh^2")
# 6.11: STM half angstrom
half_A = math.exp(2 * kappa_stm * 0.5e-10)
print(f"6.11 STM: 0.5 angstrom closer multiplies the current by {half_A:.3f}")
CHECK_CLOSE(half_A, math.sqrt(per_A), 1e-12, "square root of the per-angstrom factor")
CHECK_CLOSE(half_A, 2.965, 5e-4, "2.965")
# 6.12: T at E = V0 for a = 2
t2top = float(qm.barrier_transmission(1.0, 1.0, 2.0))
print(f"6.12 a = 2, E = V0: T = {t2top:.6f}")
CHECK_CLOSE(t2top, 1 / 3, 1e-14, "1/(1 + 2) = 1/3")
# 6.13: Ramsauer-Townsend: a well of depth 1, width 2
for n in (1, 2):
    e_rt = -1.0 + (n * math.pi / 2.0) ** 2 / 2           # q a = n pi, q = sqrt(2(E + 1))
    print(f"6.13 well V = -1 on [0, 2]: q a = {n} pi at E = {e_rt:.6f}, T = {float(qm.barrier_transmission(e_rt, -1.0, 2.0)):.10f}")
    CHECK_CLOSE(float(qm.barrier_transmission(e_rt, -1.0, 2.0)), 1.0, 1e-12, "Ramsauer-Townsend T = 1")
    CHECK_CLOSE(e_rt, n * n * math.pi**2 / 8 - 1, 1e-14, "E = n^2 pi^2/8 - 1")
e_q = 0.1
print(f"     T at E = 0.1: {float(qm.barrier_transmission(e_q, -1.0, 2.0)):.6f}")
q_w = math.sqrt(2 * (e_q + 1))
CHECK_CLOSE(float(qm.barrier_transmission(e_q, -1.0, 2.0)), 1 / (1 + math.sin(2 * q_w) ** 2 / (4 * e_q * (e_q + 1))), 1e-14, "well T(0.1) from the sin^2 form")
# 6.14: reversed staircase convergence: midpoint vs left-endpoint sampling
v0, al, E = 1.0, 0.5, 0.5
xe = np.linspace(-30, 30, 1501)
t_left = qm.transfer_matrix_scattering(E, xe, np.r_[0.0, v0 / np.cosh(al * xe[:-1]) ** 2, 0.0])[1]
t_mid1500 = sech2_staircase(E, v0, al, 1500)
print(f"6.14 1500 steps sampled at left ends: relative error {t_left / sech2_exact(E, v0, al) - 1:+.3e} (midpoints {t_mid1500 / sech2_exact(E, v0, al) - 1:+.3e})")
CHECK_CLOSE(t_left / t_mid1500, 1.0, 1e-9, "a shifted staircase transmits the same")
# 6.15: the course's first version evaluated the exponentials at absolute positions and overflowed far
# from the origin (verbatim copy; qm.py now refers each region's waves to its own left edge)
def first_version_transfer_matrix_scattering(energy, edges, potentials, mass=1.0, hbar=1.0):
    edges = np.asarray(edges, dtype=float)
    k = qm._scattering_wavenumber(energy, np.asarray(potentials, dtype=float), mass, hbar)

    a, b = 1.0 + 0j, 0.0j                     # outgoing wave only on the right
    for j in range(len(edges) - 1, -1, -1):   # walk the matching leftwards
        x, kl, kr = edges[j], k[j], k[j + 1]
        psi = a * np.exp(1j * kr * x) + b * np.exp(-1j * kr * x)            # ψ at the edge
        dpsi = 1j * kr * (a * np.exp(1j * kr * x) - b * np.exp(-1j * kr * x))  # ψ′ at the edge
        a = 0.5 * (psi + dpsi / (1j * kl)) * np.exp(-1j * kl * x)           # invert the 2×2
        b = 0.5 * (psi - dpsi / (1j * kl)) * np.exp(1j * kl * x)            # matching matrix
    a_in, b_out = a, b
    r = abs(b_out / a_in) ** 2
    t = (k[-1].real / k[0].real) * abs(1 / a_in) ** 2 if k[-1].real > 0 else 0.0
    return float(r), float(t)


with np.errstate(all="ignore"):
    far = [first_version_transfer_matrix_scattering(0.5, [x0, x0 + 1.0], [0.0, 1.0, 0.0])[1] for x0 in (0.0, 400.0, 800.0)]
print(f"6.15 barrier [x0, x0 + 1], E = 0.5: T = {far[0]:.8f} (x0 = 0), {far[1]:.8f} (x0 = 400), {far[2]} (x0 = 800)")
CHECK(abs(far[1] - far[0]) < 1e-10 and math.isnan(far[2]), "translation invariance holds until e^(kappa x) overflows")
fixed = [qm.transfer_matrix_scattering(0.5, [x0, x0 + 1.0], [0.0, 1.0, 0.0])[1] for x0 in (0.0, 400.0, 800.0)]
CHECK(max(abs(f - far[0]) for f in fixed) < 1e-10, "the module's current version is translation invariant at x0 = 800")
# 6.16: sech^2 WKB exponent integral check at E = 0.3
xs = np.linspace(-30.0, 30.0, 600001)
t_w3 = qm.wkb_transmission(0.3, xs, 1.0 / np.cosh(0.5 * xs) ** 2)
print(f"6.16 E = 0.3: WKB {t_w3:.6e}, closed form {sech2_wkb(0.3, 1.0, 0.5):.6e}")
CHECK_CLOSE(t_w3 / sech2_wkb(0.3, 1.0, 0.5), 1.0, 1e-6, "sech^2 WKB exponent at E = 0.3")
# 6.17: Q doubled
dG = gam['U-238'][0] - gam['Po-212'][0]
pref = (1.2 * 234 ** (1 / 3)) / (1.2 * 208 ** (1 / 3)) * math.sqrt(8.95 / 4.27)
print(f"6.17 G(U-238) - G(Po-212) = {dG:.2f}, e^dG = {math.exp(dG):.1e}, prefactor ratio (R_U/R_Po)(v_Po/v_U) = {pref:.3f}")
CHECK_CLOSE(math.exp(dG) * pref / ratio_est, 1.0, 1e-9, "lifetime ratio = e^dG x prefactor ratio")
CHECK(abs(pref - 1.5) < 0.01, "prefactor ratio ~ 1.5")
# 6.18: asymmetric double barrier
e_as, t_as = find_peak(lambda e: t_double(e, 2.5), 0.05, 0.6)
T1a, T2a = float(qm.barrier_transmission(e_as, 1.0, 2.0)), float(qm.barrier_transmission(e_as, 1.0, 2.5))
fp = 4 * T1a * T2a / (T1a + T2a) ** 2
print(f"6.18 widths 2 and 2.5: peak E = {e_as:.6f}, T = {t_as:.4f}; T1 = {T1a:.6f}, T2 = {T2a:.6f}, 4T1T2/(T1+T2)^2 = {fp:.4f}")
CHECK_CLOSE(t_as, fp, 0.01, "Fabry-Perot peak formula to 1%")
CHECK(t_as < 0.75, "asymmetric peak well below 1")

# 6.19: thicker barriers, same gap: the width shrinks with T1
def t_thick(e):
    return qm.transfer_matrix_scattering(e, [0.0, 2.5, 5.5, 8.0], [0.0, 1.0, 0.0, 1.0, 0.0])[1]
e_th, t_th = find_peak(t_thick, 0.05, 0.6)
lo = optimize.brentq(lambda e: t_thick(e) - t_th / 2, e_th - 0.05, e_th, xtol=1e-14)
hi = optimize.brentq(lambda e: t_thick(e) - t_th / 2, e_th, e_th + 0.05, xtol=1e-14)
t1_th = float(qm.barrier_transmission(e_th, 1.0, 2.5))
print(f"6.19 widths 2.5, gap 3: resonance E = {e_th:.6f}, T = {t_th:.6f}, Gamma = {hi - lo:.4e}; "
      f"Gamma ratio {(hi - lo) / fwhm:.4f}, T1 ratio {t1_th / t1:.4f}, e^(-2 kappa 0.5) = {math.exp(-kap):.4f}")
CHECK_CLOSE(((hi - lo) / fwhm) / (t1_th / t1), 1.0, 0.03, "width scales with the single-barrier T")

sys.exit(book_finish(6))
