#!/usr/bin/env python3
"""ch02.py - the worked examples of Chapter 2, Classical Field Theory and
Noether's Theorem, self-checking.

Every number the chapter quotes is printed here and asserted against an
independent value: a closed form, a second method, or a known constant.
Natural units hbar = c = 1, metric (+, -, -, -); lattice quantities in units
of the mass m = 1.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qft

G = qft.METRIC


# --- helpers (the module has no continuum plane-wave tools) -----------------
def gauss_legendre_2d(f, t0, t1, x0, x1, n=80):
    """Integral of f(t, x) over a rectangle by an n x n Gauss-Legendre rule."""
    z, w = np.polynomial.legendre.leggauss(n)
    t = 0.5 * (t1 - t0) * z + 0.5 * (t1 + t0)
    x = 0.5 * (x1 - x0) * z + 0.5 * (x1 + x0)
    tt, xx = np.meshgrid(t, x, indexing="ij")
    ww = np.outer(w, w) * 0.25 * (t1 - t0) * (x1 - x0)
    return float(np.sum(ww * f(tt, xx)))


def scalar_tensor(dphi_low, phi, m):
    """Canonical T^{mu nu} = d^mu phi d^nu phi - g^{mu nu} L of a real scalar
    with L = (1/2) d phi . d phi - (1/2) m^2 phi^2, from d_mu phi (lower)."""
    d_up = G @ dphi_low
    lag = 0.5 * dphi_low @ d_up - 0.5 * m**2 * phi**2
    return np.outer(d_up, d_up) - G * lag


# ============================================================================
#  2.1 Lagrangian densities and the field equations
# ============================================================================
example("2.1", "The Lagrangian density is a Lorentz scalar")
m = 1.0
k = np.array([math.sqrt(5.0), 2.0, 0.0, 0.0])          # k^mu = (omega, k, 0, 0), k.k = m^2
xpt = np.array([0.3, 1.1, -0.4, 0.2])                   # an event x^mu
amp = 0.5


def lag_plane_wave(kvec, xvec):
    """L = (1/2) d_mu phi d^mu phi - (1/2) m^2 phi^2 for phi = A cos(k.x), at x."""
    phase = qft.minkowski_dot(kvec, xvec)
    dphi_low = -amp * np.sin(phase) * (G @ kvec)         # d_mu cos(k.x) = -sin(k.x) k_mu
    return 0.5 * dphi_low @ G @ dphi_low - 0.5 * m**2 * (amp * np.cos(phase)) ** 2


lam = qft.boost_matrix(0.5)
k2, x2 = lam @ k, lam @ xpt
l1, l2 = lag_plane_wave(k, xpt), lag_plane_wave(k2, x2)
print(f"frame S : k = ({k[0]:.6f}, {k[1]:.6f}),  k.x = {qft.minkowski_dot(k, xpt):+.6f},  L = {l1:+.8f}")
print(f"frame S': k = ({k2[0]:.6f}, {k2[1]:.6f}),  k.x = {qft.minkowski_dot(k2, x2):+.6f},  L = {l2:+.8f}")
print(f"k.k in both frames: {qft.minkowski_dot(k, k):.12f}, {qft.minkowski_dot(k2, k2):.12f}")
phase = qft.minkowski_dot(k, xpt)
CHECK_CLOSE(l1, 0.5 * amp**2 * m**2 * (math.sin(phase) ** 2 - math.cos(phase) ** 2), 1e-14,
            "L = (A^2 m^2/2)(sin^2 - cos^2) for an on-shell plane wave")
CHECK_CLOSE(l2, l1, 1e-13, "L is the same in the boosted frame")
CHECK_CLOSE(qft.minkowski_dot(k2, k2), 1.0, 1e-12, "k.k = m^2 in the boosted frame")
CHECK(abs(k2[0] - k[0]) > 0.5, "the components really changed")

example("2.2", "The first variation vanishes on solutions")
T_END, X_END, kk = 2.0, 2.0, 1.5


def eta(t, x):
    return np.sin(np.pi * t / T_END) ** 2 * np.sin(np.pi * x / X_END) ** 2


def eta_t(t, x):
    return (np.pi / T_END) * np.sin(2 * np.pi * t / T_END) * np.sin(np.pi * x / X_END) ** 2


def eta_x(t, x):
    return (np.pi / X_END) * np.sin(np.pi * t / T_END) ** 2 * np.sin(2 * np.pi * x / X_END)


print("phi = cos(omega t - k x), k = 1.5, omega = sqrt(k^2 + M^2); Lagrangian mass m = 1")
print("    M     dS (gradient form)     (M^2 - m^2) * int eta phi")
for big_m in (1.0, 1.2):
    w = math.sqrt(kk**2 + big_m**2)
    phi = lambda t, x: np.cos(w * t - kk * x)
    phi_t = lambda t, x: -w * np.sin(w * t - kk * x)
    phi_x = lambda t, x: kk * np.sin(w * t - kk * x)
    ds = gauss_legendre_2d(lambda t, x: phi_t(t, x) * eta_t(t, x) - phi_x(t, x) * eta_x(t, x)
                           - m**2 * phi(t, x) * eta(t, x), 0, T_END, 0, X_END)
    parts = (big_m**2 - m**2) * gauss_legendre_2d(lambda t, x: eta(t, x) * phi(t, x), 0, T_END, 0, X_END)
    print(f"  {big_m:.1f}     {round(ds, 10) + 0.0:+.10f}          {round(parts, 10) + 0.0:+.10f}")
    CHECK_CLOSE(ds, parts, 1e-12, f"M = {big_m}: dS = -int eta (box + m^2) phi")
    if big_m == 1.0:
        CHECK(abs(ds) < 1e-12, "on a solution the first variation vanishes")
    else:
        CHECK(abs(ds) > 1e-2, "off the solution it does not")

example("2.3", "Phase and group velocity")
k0 = 2.0
w0 = math.sqrt(k0**2 + m**2)
h = 1e-5
vg_num = (math.sqrt((k0 + h) ** 2 + m**2) - math.sqrt((k0 - h) ** 2 + m**2)) / (2 * h)
print(f"k = 2, m = 1: omega = {w0:.6f}, v_phase = omega/k = {w0 / k0:.6f}, v_group = k/omega = {k0 / w0:.6f}")
print(f"d omega/dk by central difference: {vg_num:.6f};  v_phase * v_group = {w0 / k0 * k0 / w0:.6f}")
m_pi = 139.57039
lam_pi = float(qft.compton_wavelength_fm(m_pi))
print(f"pion, m = {m_pi} MeV: 1/m = hbar c/(m c^2) = {lam_pi:.5f} fm; k = 2m is {2 * m_pi:.2f} MeV = {2 / lam_pi:.5f} fm^-1")
CHECK_CLOSE(vg_num, k0 / w0, 1e-9, "d omega/dk = k/omega")
CHECK_CLOSE(w0, math.sqrt(5), 1e-15, "omega = sqrt 5")
CHECK_CLOSE(lam_pi, 197.3269804 / m_pi, 1e-9, "1/m_pi in fm from hbar c = 197.327 MeV fm")

example("2.4", "The energy of a travelling wave")
L, nx = 10.0, 400
kw = 6 * math.pi / L
ww = math.sqrt(kw**2 + m**2)
xs = L * np.arange(nx) / nx
print(f"phi = A cos(k x - omega t) on a ring L = 10, A = {amp}, k = 6 pi/L = {kw:.6f}, omega = {ww:.6f}")
energies = []
for t in (0.0, 0.7, 2.3):
    ph = kw * xs - ww * t
    pi_ = amp * ww * np.sin(ph)                          # pi = phi_t
    gx = -amp * kw * np.sin(ph)
    dens = 0.5 * pi_**2 + 0.5 * gx**2 + 0.5 * m**2 * (amp * np.cos(ph)) ** 2
    e = float(np.sum(dens) * L / nx)
    energies.append(e)
    print(f"  t = {t:3.1f}: H = int dx [pi^2/2 + (phi')^2/2 + m^2 phi^2/2] = {e:.8f}")
print(f"  closed form A^2 omega^2 L/2 = {0.5 * amp**2 * ww**2 * L:.8f}")
for e in energies:
    CHECK_CLOSE(e, 0.5 * amp**2 * ww**2 * L, 1e-12, "H = A^2 omega^2 L/2 at every time")

# ============================================================================
#  2.2 Klein-Gordon from masses and springs
# ============================================================================
example("2.5", "The stiffness matrix of a small ring")
kmat = qft.lattice_kg_stiffness(4, 0.5, 1.0)
print("K for N = 4, a = 0.5, m = 1 (phi'' = -K phi):")
for row in kmat:
    print("   " + "  ".join(f"{v:+5.1f}" for v in row))
ev4 = np.linalg.eigvalsh(kmat)
pred4 = np.sort(1 + 16 * np.sin(2 * np.pi * np.arange(4) / 4 / 2) ** 2)
print("eigenvalues omega^2:", "  ".join(f"{v:.6f}" for v in ev4),
      " ; 1 + 16 sin^2(ka/2):", "  ".join(f"{v:.6f}" for v in pred4))
ev2 = np.linalg.eigvalsh(qft.lattice_kg_stiffness(2, 0.5, 1.0))
ev1 = np.linalg.eigvalsh(qft.lattice_kg_stiffness(1, 0.5, 1.0))
print(f"N = 2: eigenvalues {ev2[0]:.6f}, {ev2[1]:.6f}  (m^2 and m^2 + 4/a^2);  N = 1: {ev1[0]:.6f}  (m^2)")
CHECK_CLOSE(kmat[0, 0], 2 / 0.25 + 1, 1e-15, "diagonal 2/a^2 + m^2 = 9")
CHECK_CLOSE(kmat[0, 3], -4.0, 1e-15, "periodic corner -1/a^2 = -4")
CHECK(np.max(np.abs(ev4 - pred4)) < 1e-12, "N = 4 eigenvalues match the dispersion formula")
CHECK(abs(ev2[0] - 1) < 1e-12 and abs(ev2[1] - 17) < 1e-12, "N = 2 ring: doubled bond, 1 and 17")
CHECK(abs(ev1[0] - 1) < 1e-15, "N = 1 ring: K = m^2")

example("2.6", "The lattice Laplacian of a plane wave")
n20, a20 = 20, 0.5
xj = a20 * np.arange(n20)
wave = np.exp(1j * kw * xj)
ratio = qft.lattice_laplacian(wave, a20) / wave
lat = -(2 / a20 * math.sin(kw * a20 / 2)) ** 2
print(f"N = 20, a = 0.5, k = 6 pi/L = {kw:.6f}")
print(f"  (lattice Laplacian of e^(ikx))/e^(ikx) = {ratio[0].real:+.8f}  at every site (spread < 1e-12)")
print(f"  -(2/a)^2 sin^2(ka/2)                  = {lat:+.8f}")
print(f"  continuum -k^2                        = {-kw**2:+.8f}")
ka2 = (kw * a20) ** 2
print(f"  relative difference {lat / -kw**2 - 1:+.6f};  -(ka)^2/12 = {-ka2 / 12:+.6f},"
      f"  -(ka)^2/12 + (ka)^4/360 = {-ka2 / 12 + ka2**2 / 360:+.6f}")
CHECK(np.max(np.abs(ratio - lat)) < 1e-12, "a plane wave is an exact eigenvector of the lattice Laplacian")
CHECK_CLOSE(lat / -kw**2 - 1, -ka2 / 12 + ka2**2 / 360 - ka2**3 / 20160, 1e-6, "relative error = -(ka)^2/12 + (ka)^4/360 + ...")

example("2.7", "All the modes of a ring")
length = 10.0
w20 = np.sqrt(np.linalg.eigvalsh(qft.lattice_kg_stiffness(20, 0.5, 1.0)))
ks20 = 2 * np.pi * np.fft.fftfreq(20, d=0.5)
formula20 = np.sort(qft.lattice_kg_dispersion(ks20, 0.5, 1.0))
print("N = 20, a = 0.5, m = 1: sqrt(eigenvalues of K) against the dispersion formula")
print("   j   k = 2 pi j/L   omega (eigen)   omega (formula)   sqrt(k^2 + m^2)")
for j in range(0, 11, 2):
    kj = 2 * np.pi * j / length
    we = w20[0] if j == 0 else w20[2 * j - 1]
    print(f"  {j:2d}   {kj:10.6f}   {we:12.8f}   {float(qft.lattice_kg_dispersion(kj, 0.5, 1.0)):14.8f}"
          f"   {math.sqrt(kj**2 + 1):14.8f}")
print("max |eigen - formula| over all 20 modes < 1e-13")
CHECK(np.max(np.abs(w20 - formula20)) < 1e-13, "all 20 eigenfrequencies obey the dispersion formula")
CHECK(abs(w20[1] - w20[2]) < 1e-12 and abs(w20[5] - w20[6]) < 1e-12, "+k and -k are degenerate")
CHECK(abs(w20[-1] - math.sqrt(17)) < 1e-12, "the zone-edge mode j = 10 is single, omega = sqrt 17")

example("2.8", "The a^2 convergence of one mode")
k3 = 6 * np.pi / length
w_cont = math.sqrt(k3**2 + 1)
print(f"mode k = 6 pi/L = {k3:.6f}; continuum omega = sqrt(k^2 + m^2) = {w_cont:.6f}")
print("    N      a     omega_3 (eigen)   omega_3/omega - 1   -k^4 a^2/(24 omega^2)")
errs = []
for n in (20, 40, 80):
    a = length / n
    wn = np.sqrt(np.linalg.eigvalsh(qft.lattice_kg_stiffness(n, a, 1.0)))
    w3 = wn[5]                                           # sorted: k = 0, +-1, +-2, +-3
    rel = w3 / w_cont - 1
    lead = -k3**4 * a**2 / (24 * w_cont**2)
    errs.append(rel)
    print(f"  {n:4d}  {a:5.3f}     {w3:.8f}       {rel:+.5e}          {lead:+.5e}")
    CHECK_CLOSE(w3, math.sqrt(1 + (2 / a * math.sin(k3 * a / 2)) ** 2), 1e-10, f"N = {n}: omega_3 closed form")
print(f"error ratios N = 20/40: {errs[0] / errs[1]:.4f},  N = 40/80: {errs[1] / errs[2]:.4f}")
print(f"N = 80: error / leading term = {errs[2] / (-k3**4 * (length / 80) ** 2 / (24 * w_cont**2)):.4f}")
CHECK_CLOSE(errs[1] / errs[2], 4.0, 0.02, "error falls by 4 when a halves")
CHECK_CLOSE(errs[2] / (-k3**4 * (length / 80) ** 2 / (24 * w_cont**2)), 1.0, 2e-3, "leading term to 0.1%")

example("2.9", "The Brillouin zone is an ultraviolet cutoff")
print("    N      a     k_max = pi/a   omega_max (eigen)   sqrt(m^2 + 4/a^2)   sqrt(k_max^2 + m^2)")
for n in (20, 40, 80):
    a = length / n
    wmax = math.sqrt(np.linalg.eigvalsh(qft.lattice_kg_stiffness(n, a, 1.0))[-1])
    print(f"  {n:4d}  {a:5.3f}    {math.pi / a:9.5f}      {wmax:10.6f}         {math.sqrt(1 + 4 / a**2):10.6f}"
          f"          {math.sqrt((math.pi / a) ** 2 + 1):10.6f}")
    CHECK_CLOSE(wmax, math.sqrt(1 + 4 / a**2), 1e-10, f"N = {n}: omega_max = sqrt(m^2 + 4/a^2)")
a = 0.125
kz = math.pi / a
vg_edge = (float(qft.lattice_kg_dispersion(kz + 1e-6, a, 1.0)) - float(qft.lattice_kg_dispersion(kz - 1e-6, a, 1.0))) / 2e-6
print("group velocity |d omega/dk| at the zone edge (a = 0.125) < 1e-6")
a_fm = 0.1 * lam_pi
print(f"pion with a = 0.1/m: a = {a_fm:.5f} fm, cutoff pi/a = {math.pi / 0.1 * m_pi:.1f} MeV")
CHECK(abs(vg_edge) < 1e-6, "group velocity vanishes at the zone edge")
CHECK_CLOSE(math.pi / 0.1 * m_pi, 4384.7, 1e-4, "cutoff pi/a = 10 pi m_pi")

# ============================================================================
#  2.3 Noether's theorem
# ============================================================================
example("2.10", "A symmetry and a total derivative")
rng = np.random.default_rng(10)
kv = rng.normal(size=(3, 4))                             # three plane waves, complex amplitudes
kv[:, 0] = np.sqrt(np.sum(kv[:, 1:] ** 2, axis=1) + m**2)
cv = rng.normal(size=3) + 1j * rng.normal(size=3)


def cfield(x):
    """phi(x) = sum_n c_n exp(-i k_n.x) and d_mu phi, a complex KG solution."""
    ph = np.exp(-1j * (kv @ G @ x))
    phi = np.sum(cv * ph)
    dphi = -1j * np.sum((cv * ph)[:, None] * (kv @ G), axis=0)   # d_mu phi = -i k_mu phi
    return phi, dphi


def clag(phi, dphi):
    return float(np.real(np.conj(dphi) @ G @ dphi) - m**2 * abs(phi) ** 2)


x0 = rng.normal(size=4)
phi_x, dphi_x = cfield(x0)
alpha = 0.73
l_rot = clag(np.exp(1j * alpha) * phi_x, np.exp(1j * alpha) * dphi_x)
print(f"complex field, three on-shell waves: L(x) = {clag(phi_x, dphi_x):+.10f}")
print(f"after phi -> e^(i 0.73) phi:            L(x) = {l_rot:+.10f}")
b = np.array([0.2, -0.1, 0.3, 0.05])
eps = 1e-5
dl = (clag(*cfield(x0 + eps * b)) - clag(*cfield(x0 - eps * b))) / (2 * eps)
dmu_l = np.array([(clag(*cfield(x0 + eps * e)) - clag(*cfield(x0 - eps * e))) / (2 * eps) for e in np.eye(4)])
print(f"translation by b: dL/d(eps) = {dl:+.8f};  b^mu d_mu L = {b @ dmu_l:+.8f}")
CHECK_CLOSE(l_rot, clag(phi_x, dphi_x), 1e-12, "L is invariant under a phase rotation")
CHECK_CLOSE(dl, b @ dmu_l, 1e-7, "under a translation L changes by b^mu d_mu L = d_mu(b^mu L)")
CHECK(abs(dl) > 1e-2, "and that change is not zero")

example("2.11", "The divergence of the U(1) current")


def current(x):
    phi, dphi = cfield(x)
    return np.real(1j * (np.conj(phi) * (G @ dphi) - phi * (G @ np.conj(dphi))))   # j^mu


hd = 1e-4
div = sum((current(x0 + hd * e)[mu] - current(x0 - hd * e)[mu]) / (2 * hd) for mu, e in enumerate(np.eye(4)))
dt_j0 = (current(x0 + hd * np.eye(4)[0])[0] - current(x0 - hd * np.eye(4)[0])[0]) / (2 * hd)
print(f"at a random event: j^mu = ({', '.join(f'{v:+.6f}' for v in current(x0))})")
print(f"  d_t j^0 = {dt_j0:+.8f},  |d_mu j^mu| < 1e-6  (central differences, h = 1e-4)")
CHECK(abs(div) < 1e-6, "d_mu j^mu = 0 on a solution")
CHECK(abs(dt_j0) > 0.1, "although d_t j^0 alone is not zero")

example("2.12", "Energy and momentum of a travelling wave")
print(f"phi = A cos(k x - omega t), A = {amp}, k = {kw:.6f}, omega = {ww:.6f}, ring L = 10, t = 0.4")
tq = 0.4
ph = kw * xs - ww * tq
t_int = np.zeros((4, 4))
t00_vs_h = 0.0
for j in range(nx):
    # d_t phi = A omega sin(ph), d_x phi = -A k sin(ph)
    dphi = np.array([amp * ww * math.sin(ph[j]), -amp * kw * math.sin(ph[j]), 0.0, 0.0])
    tm = scalar_tensor(dphi, amp * math.cos(ph[j]), m)
    hden = 0.5 * dphi[0] ** 2 + 0.5 * dphi[1] ** 2 + 0.5 * m**2 * (amp * math.cos(ph[j])) ** 2
    t00_vs_h = max(t00_vs_h, abs(tm[0, 0] - hden))
    t_int += tm * L / nx
energy, mom = t_int[0, 0], t_int[0, 1]
print(f"  E = int T^00 dx = {energy:.8f}   (A^2 omega^2 L/2 = {0.5 * amp**2 * ww**2 * L:.8f})")
print(f"  P = int T^01 dx = {mom:.8f}   (A^2 omega k L/2 = {0.5 * amp**2 * ww * kw * L:.8f})")
print(f"  P/E = {mom / energy:.6f} = k/omega = {kw / ww:.6f};  int T^10 dx = {t_int[1, 0]:.8f}")
CHECK(t00_vs_h < 1e-14, "T^00 = Hamiltonian density at every point")
CHECK_CLOSE(energy, 0.5 * amp**2 * ww**2 * L, 1e-12, "E = A^2 omega^2 L/2")
CHECK_CLOSE(mom, 0.5 * amp**2 * ww * kw * L, 1e-12, "P = A^2 omega k L/2")
CHECK_CLOSE(t_int[1, 0], mom, 1e-12, "energy flux = momentum density (symmetric T)")

example("2.13", "Symmetry and trace of the scalar tensor")
rng = np.random.default_rng(13)
kr = rng.normal(size=(4, 4))
kr[:, 0] = np.sqrt(np.sum(kr[:, 1:] ** 2, axis=1) + m**2)
ar = rng.normal(size=4)
xr = rng.normal(size=4)
phases = kr @ G @ xr
phir = float(np.sum(ar * np.cos(phases)))
dphir = -np.sum((ar * np.sin(phases))[:, None] * (kr @ G), axis=0)
tr_ = scalar_tensor(dphir, phir, m)
trace = float(np.sum(G * tr_))
dd = float(dphir @ G @ dphir)
print(f"real field, four on-shell waves, at a random event: phi = {phir:+.6f}, d phi.d phi = {dd:+.6f}")
print("  max |T - T^T| < 1e-14")
print(f"  trace g_mu nu T^mu nu = {trace:+.8f};  -d phi.d phi + 2 m^2 phi^2 = {-dd + 2 * m**2 * phir**2:+.8f}")
CHECK(np.max(np.abs(tr_ - tr_.T)) < 1e-14, "the canonical scalar tensor is symmetric")
CHECK_CLOSE(trace, -dd + 2 * m**2 * phir**2, 1e-12, "trace = -(d phi)^2 + 2 m^2 phi^2")

example("2.14", "The charge of a Gaussian packet")
n, a, lam_c = 256, 0.1, 1.0
x = a * (np.arange(n) - n // 2)
phi0 = np.exp(-x**2 / 2) * np.exp(1j * k0 * x)
v0 = -1j * w0 * phi0
q0 = qft.lattice_field_charge(phi0, v0, a)
print(f"phi = exp(-x^2/2 + 2ix), phi' = -i omega0 phi, omega0 = sqrt 5; N = 256, a = 0.1")
print(f"  Q = a sum i(phi* phi' - phi phi'*) = {q0:.6f}")
print(f"  2 omega0 sqrt(pi)                  = {2 * w0 * math.sqrt(math.pi):.6f}")
print(f"  a sum |phi|^2 = {a * np.sum(np.abs(phi0) ** 2):.10f},  sqrt(pi) = {math.sqrt(math.pi):.10f}")
CHECK_CLOSE(q0, 2 * w0 * math.sqrt(math.pi), 1e-9, "Q = 2 omega0 sqrt(pi)")
CHECK_CLOSE(a * np.sum(np.abs(phi0) ** 2), math.sqrt(math.pi), 1e-13, "a sum |phi|^2 = sqrt(pi)")

example("2.15", "Charges of both signs")
q_neg = qft.lattice_field_charge(phi0, +1j * w0 * phi0, a)
re_phi = np.real(phi0)
q_real = qft.lattice_field_charge(re_phi, np.real(v0), a)
k1 = 1.0
w1 = math.sqrt(k1**2 + 1)
pa = np.exp(-(x + 5) ** 2 / 2 + 1j * k0 * x)
pb = np.exp(-(x - 5) ** 2 / 2 + 1j * k1 * x)
q_mix = qft.lattice_field_charge(pa + pb, -1j * w0 * pa + 1j * w1 * pb, a)
print(f"  phi ~ e^(-i omega t), omega = +sqrt 5 : Q = {q0:+.6f}")
print(f"  phi ~ e^(+i omega t)                  : Q = {q_neg:+.6f}")
print(f"  real part of the packet (real field)  : Q = {q_real + 0.0:+.6f}")
print(f"  e^(-i sqrt5 t) at x = -5 plus e^(+i sqrt2 t) at x = +5: Q = {q_mix:+.6f}"
      f"  (2 sqrt(pi)(sqrt5 - sqrt2) = {2 * math.sqrt(math.pi) * (w0 - w1):.6f})")
CHECK_CLOSE(q_neg, -q0, 1e-12, "negative frequency: Q flips sign")
CHECK(q_real == 0.0, "a real field has no charge")
CHECK_CLOSE(q_mix, 2 * math.sqrt(math.pi) * (w0 - w1), 1e-9, "two packets: Q = 2 sqrt(pi)(omega_a - omega_b)")

# ============================================================================
#  2.4 Noether on the computer; the Maxwell tensor
# ============================================================================
example("2.16", "The energy of the lattice packet")
e_lat = qft.lattice_field_energy(phi0, v0, a, 1.0, lam_c)
grad_lat = 2 / a**2 * (1 - math.cos(k0 * a) * math.exp(-a**2 / 4))
e_closed = math.sqrt(math.pi) * (w0**2 + 1 + grad_lat) + 0.25 * lam_c * math.sqrt(math.pi / 2)
e_cont = math.sqrt(math.pi) * (w0**2 + 1 + k0**2 + 0.5) + 0.25 * lam_c * math.sqrt(math.pi / 2)
print("H = a sum [ |phi'|^2 + |phi_{j+1} - phi_j|^2/a^2 + m^2|phi|^2 + (lambda/4)|phi|^4 ], lambda = 1")
print(f"  lattice_field_energy                     = {e_lat:.6f}")
print(f"  closed form with lattice gradient term   = {e_closed:.6f}")
print(f"  continuum: gradient term sqrt(pi)(k0^2 + 1/2) = {math.sqrt(math.pi) * (k0**2 + 0.5):.6f}, H = {e_cont:.6f}")
print(f"  lattice gradient term sqrt(pi)(2/a^2)(1 - cos(k0 a) e^(-a^2/4)) = {math.sqrt(math.pi) * grad_lat:.6f}")
CHECK_CLOSE(e_lat, e_closed, 1e-9, "lattice energy = closed form")
CHECK_CLOSE(e_lat, 18.881742, 1e-6, "E(0) = 18.881742")

example("2.17", "Kick and drift each conserve the charge")
rng = np.random.default_rng(17)
ps = rng.normal(size=32) + 1j * rng.normal(size=32)
vs = rng.normal(size=32) + 1j * rng.normal(size=32)
dts = 0.05
qa = qft.lattice_field_charge(ps, vs, a)
ea = qft.lattice_field_energy(ps, vs, a, 1.0, lam_c)
v_k = vs + dts * qft.lattice_field_force(ps, a, 1.0, lam_c)
p_d = ps + dts * vs
q_kick = qft.lattice_field_charge(ps, v_k, a) - qa
q_drift = qft.lattice_field_charge(p_d, vs, a) - qa
pf, vf = qft.leapfrog_field(ps, vs, dts, 1, a, 1.0, lam_c)
print(f"random complex state, 32 sites, dt = {dts}: Q = {qa:+.6f}, E = {ea:.6f}")
print("  kick  v -> v + dt F(phi):  |dQ|/Q < 1e-13")
print("  drift phi -> phi + dt v:   |dQ|/Q < 1e-13")
print(f"  one full leapfrog step:    |dQ|/Q < 1e-13,"
      f"  dE/E = {qft.lattice_field_energy(pf, vf, a, 1.0, lam_c) / ea - 1:+.2e}")
CHECK(abs(q_kick) < 1e-13 * abs(qa), "kick conserves Q to rounding")
CHECK(abs(q_drift) < 1e-13 * abs(qa), "drift conserves Q to rounding")
CHECK(abs(qft.lattice_field_charge(pf, vf, a) - qa) < 1e-13 * abs(qa), "a full step conserves Q")
CHECK(abs(qft.lattice_field_energy(pf, vf, a, 1.0, lam_c) / ea - 1) > 1e-6, "the energy does change in one step")

example("2.18", "Exact charge, wobbling energy")
print(f"complex phi^4: N = {n}, a = {a}, m = 1, lambda = {lam_c}, packet k0 = 2, t = 0..20")
drift = []
for dt in (0.02, 0.01):
    _, _, en, qs = qft.leapfrog_field(phi0, v0, dt, int(round(20 / dt)), a, 1.0, lam_c, record_every=1)
    drift.append(np.max(np.abs(en - en[0])) / en[0])
    half = len(en) // 2
    print(f"  dt = {dt}: max |Q(t) - Q(0)|/Q(0) < 1e-13,"
          f"  max |E(t) - E(0)|/E(0) = {drift[-1]:.4e}")
    CHECK(np.max(np.abs(qs - qs[0])) < 1e-13 * abs(q0), f"dt = {dt}: charge to 1e-13")
    early = np.max(np.abs(en[:half] - en[0]))
    late = np.max(np.abs(en[half:] - en[0]))
    CHECK(late < 1.5 * early, f"dt = {dt}: no drift (second half no worse than the first)")
print(f"  energy-error ratio dt = 0.02 vs 0.01: {drift[0] / drift[1]:.3f}")
CHECK_CLOSE(drift[0], 1.5303e-4, 1e-3, "energy wobble 1.5303e-4 at dt = 0.02")
CHECK_CLOSE(drift[0] / drift[1], 4.0, 0.05, "energy error O(dt^2)")

example("2.19", "Leapfrog solves a modified dispersion relation")
dt, steps = 0.02, 1000
phi_n, _ = qft.leapfrog_field(phi0, v0, dt, steps, a, 1.0, 0.0)
ks = 2 * np.pi * np.fft.fftfreq(n, d=a)
wk = qft.lattice_kg_dispersion(ks, a, 1.0)
th = np.arccos(1 - dt**2 * wk**2 / 2)
p0k, q0k = np.fft.fft(phi0), np.fft.fft(v0)
pred = np.fft.ifft(p0k * np.cos(steps * th) + dt * q0k * np.sin(steps * th) / np.sin(th))
exact = np.fft.ifft(p0k * np.cos(wk * steps * dt) + q0k * np.sin(wk * steps * dt) / wk)
w_lat0 = float(qft.lattice_kg_dispersion(k0, a, 1.0))
th0 = math.acos(1 - dt**2 * w_lat0**2 / 2) / dt
print(f"lambda = 0, dt = 0.02, t = 20; the packet's central mode k0 = 2:")
print(f"  continuum   omega = sqrt(k0^2 + m^2)                 = {w0:.6f}")
print(f"  lattice     omega = sqrt(m^2 + (2/a)^2 sin^2(k0 a/2)) = {w_lat0:.6f}")
print(f"  leapfrog    theta/dt, cos theta = 1 - dt^2 omega^2/2  = {th0:.6f}")
print("  max |phi - leapfrog closed form| < 1e-10")
print(f"  max |phi - exact lattice solution| = {np.max(np.abs(phi_n - exact)):.2e} (phase error)")
CHECK(np.max(np.abs(phi_n - pred)) < 1e-10, "leapfrog = modes rotating by theta per step")
CHECK_CLOSE(np.max(np.abs(phi_n - exact)), np.max(np.abs(pred - exact)), 1e-9, "phase error from the closed forms")
CHECK(w_lat0 < w0 and th0 > w_lat0, "space lowers omega, time raises it")
CHECK_CLOSE((th0 / w_lat0 - 1) / (dt**2 * w_lat0**2 / 24), 1.0, 1e-3, "theta/dt = omega (1 + dt^2 omega^2/24)")
# the shadow energy of the linear map: sum_k |v_k|^2 + omega_k^2 (1 - omega_k^2 dt^2/4) |phi_k|^2
ph_s, v_s = phi0.copy(), v0.copy()
e_list, s_list = [], []
for _ in range(steps + 1):
    pk, vk = np.fft.fft(ph_s), np.fft.fft(v_s)
    s_list.append(a / n * float(np.sum(np.abs(vk) ** 2 + wk**2 * (1 - wk**2 * dt**2 / 4) * np.abs(pk) ** 2)))
    e_list.append(qft.lattice_field_energy(ph_s, v_s, a, 1.0, 0.0))
    ph_s, v_s = qft.leapfrog_field(ph_s, v_s, dt, 1, a, 1.0, 0.0)
e_arr, s_arr = np.array(e_list), np.array(s_list)
print(f"  energy        E: max |E(t) - E(0)|/E(0)      = {np.max(np.abs(e_arr - e_arr[0])) / e_arr[0]:.2e}")
print("  shadow energy  : max |H~(t) - H~(0)|/H~(0)   < 1e-13")
CHECK(np.max(np.abs(s_arr - s_arr[0])) < 1e-13 * s_arr[0], "lambda = 0: the shadow energy is conserved to rounding")
CHECK_CLOSE(e_arr[0], s_arr[0] + a / n * float(np.sum(wk**4 * dt**2 / 4 * np.abs(p0k) ** 2)), 1e-10,
            "E(0) = H~(0) + the dt^2 term (Parseval)")
CHECK(np.max(np.abs(e_arr - e_arr[0])) > 1e-6 * e_arr[0], "while the ordinary energy wobbles")

example("2.20", "The CFL bound")


def kick_amplitude(dt, steps=400):
    phi = np.zeros(64, dtype=complex)
    phi[32] = 1.0
    out, vout = qft.leapfrog_field(phi, np.zeros(64, dtype=complex), dt, steps, 0.1, 1.0, 0.0)
    return float(np.max(np.abs(out))), out, vout


w_max = math.sqrt(1 + 4 / 0.1**2)
print(f"a = 0.1, m = 1: omega_max = sqrt(m^2 + 4/a^2) = {w_max:.4f}, stable for dt < 2/omega_max = {2 / w_max:.5f}")
amp_lo, _, _ = kick_amplitude(0.0995)
amp_hi, _, _ = kick_amplitude(0.1005)
amp_hi10, _, _ = kick_amplitude(0.1005, 410)
c = 1 - 0.1005**2 * w_max**2 / 2
growth = abs(c) + math.sqrt(c * c - 1)
print(f"  single-site kick, 400 steps: dt = 0.0995 -> max|phi| = {amp_lo:.4f};  dt = 0.1005 -> {amp_hi:.3e}")
print(f"  growth per step at dt = 0.1005: measured {(amp_hi10 / amp_hi) ** 0.1:.5f},"
      f" predicted |c| + sqrt(c^2 - 1) = {growth:.5f} (c = {c:.6f})")
CHECK_CLOSE(w_max, math.sqrt(401), 1e-12, "omega_max = sqrt 401")
CHECK(amp_lo < 10 and amp_hi > 1e3, "bounded below the bound, exponential growth above it")
CHECK_CLOSE((amp_hi10 / amp_hi) ** 0.1, growth, 1e-5, "growth factor of the zone-edge mode")

example("2.21", "The canonical Maxwell tensor")
da = qft.em_gradient_for_fields([1, 0, 0], [0, 1, 0])
tc = qft.em_canonical_stress_tensor(da)
gauge = np.zeros((4, 4))
gauge[0, 1] = gauge[1, 0] = 0.7                          # d_mu d_nu Lambda, Lambda = 0.7 t x
tc_g = qft.em_canonical_stress_tensor(da + gauge)
print("uniform E = x^, B = y^; gauge A0 = -E.x, A = B x x/2")
print(f"  canonical: T00 = {tc[0, 0]:+.3f}, T03 = {tc[0, 3]:+.3f}, T30 = {tc[3, 0]:+.3f}, max|T - T^T| = {np.max(np.abs(tc - tc.T)):.3f}")
print(f"  after A -> A + d(0.7 t x): T00 = {tc_g[0, 0]:+.3f}, T03 = {tc_g[0, 3]:+.3f}, T30 = {tc_g[3, 0]:+.3f}")
f_low = qft.em_field_strength(da)
f_up = G @ f_low @ G
e_vec = -f_up[0, 1:]
b_vec = -np.array([f_up[2, 3], f_up[3, 1], f_up[1, 2]])
print(f"  fields from F: E = ({', '.join(f'{v + 0.0:g}' for v in e_vec)}), B = ({', '.join(f'{v + 0.0:g}' for v in b_vec)});  (E^2 + B^2)/2 = {0.5 * (e_vec @ e_vec + b_vec @ b_vec):.3f}")
CHECK(abs(tc[0, 0]) < 1e-15, "canonical T00 = 0 here")
CHECK_CLOSE(tc[0, 3], 0.5, 1e-14, "canonical T03 = 0.5")
CHECK(abs(tc[3, 0]) < 1e-15, "canonical T30 = 0")
CHECK(np.max(np.abs(tc_g - tc)) > 0.5, "gauge change moves the canonical tensor")
CHECK(np.allclose(e_vec, [1, 0, 0]) and np.allclose(b_vec, [0, 1, 0]), "the gradient has E = x, B = y")
# independent: T_c^{mu nu} = -F^{mu lam} d^nu A_lam - g^{mu nu} L by explicit loops
lag_em = -0.25 * np.sum(f_low * f_up)
d_up = G @ da                                            # [nu, lam] = d^nu A_lam
tc_loop = np.array([[-sum(f_up[mu, l] * d_up[nu, l] for l in range(4)) - G[mu, nu] * lag_em
                     for nu in range(4)] for mu in range(4)])
CHECK(np.max(np.abs(tc_loop - tc)) < 1e-14, "module tensor = explicit Noether recipe")

example("2.22", "The Belinfante tensor")
tb = qft.em_belinfante_stress_tensor(da)
tb_g = qft.em_belinfante_stress_tensor(da + gauge)
# -div(A0 E) for A0 = -E.x by central differences (closed form: A0 E = -(E.x) E, -div = E.E = 1)
x_s = np.array([0.37, -0.2, 0.9])
hh = 1e-6
def a0e(xv):
    return -(np.array([1.0, 0, 0]) @ xv) * np.array([1.0, 0, 0])
divergence = sum((a0e(x_s + hh * e)[i] - a0e(x_s - hh * e)[i]) / (2 * hh) for i, e in enumerate(np.eye(3)))
print(f"  Belinfante: T00 = {tb[0, 0]:+.3f}, T03 = {tb[0, 3]:+.3f}, T30 = {tb[3, 0]:+.3f},"
      f" max|T - T^T| = {np.max(np.abs(tb - tb.T)):.3f}, trace = {np.sum(G * tb):+.3f}")
print("  after the gauge change: max |T_B change| < 1e-14")
print(f"  T00(Belinfante) - T00(canonical) = {tb[0, 0] - tc[0, 0]:.3f};  -div(A0 E) = {-divergence:.3f}")
CHECK_CLOSE(tb[0, 0], 1.0, 1e-14, "T00 = (E^2 + B^2)/2 = 1")
CHECK_CLOSE(tb[0, 3], 1.0, 1e-14, "T03 = (E x B)_z = 1")
CHECK(np.max(np.abs(tb - tb.T)) < 1e-15 and abs(np.sum(G * tb)) < 1e-15, "symmetric and traceless")
CHECK(np.max(np.abs(tb_g - tb)) < 1e-14, "gauge invariant")
CHECK_CLOSE(tb[0, 0] - tc[0, 0], -divergence, 1e-8, "difference is -div(A0 E)")
rng = np.random.default_rng(2)
dar = rng.normal(size=(4, 4))
fur = G @ qft.em_field_strength(dar) @ G
er = -fur[0, 1:]
br = -np.array([fur[2, 3], fur[3, 1], fur[1, 2]])
tbr = qft.em_belinfante_stress_tensor(dar)
ok = (abs(tbr[0, 0] - 0.5 * (er @ er + br @ br)) < 1e-13 and np.max(np.abs(tbr[0, 1:] - np.cross(er, br))) < 1e-13
      and abs(np.sum(G * tbr)) < 1e-13 and np.max(np.abs(tbr - tbr.T)) < 1e-13)
print(f"  random gradient (seed 2): T00 = (E^2 + B^2)/2, T0i = (E x B)_i, traceless, symmetric: {ok}")
CHECK(ok, "random gradient: Belinfante identities")

example("2.23", "Angular momentum needs a symmetric tensor")
# M^{mu nu rho}(x) = x^nu T^{mu rho} - x^rho T^{mu nu}; uniform fields, so T is constant
def m_tensor(t, xv):
    return np.einsum("n,mr->mnr", xv, t) - np.einsum("r,mn->mnr", xv, t)


def div_m(t):
    out = np.zeros((4, 4))
    for mu in range(4):
        e = np.eye(4)[mu]
        out += (m_tensor(t, 1.0 * e)[mu] - m_tensor(t, -1.0 * e)[mu]) / 2.0
    return out


dmc, dmb = div_m(tc), div_m(tb)
print("d_mu M^{mu nu rho} for the uniform crossed fields (nonzero entries):")
for name, dm in (("canonical ", dmc), ("Belinfante", dmb)):
    entries = [f"(nu,rho) = ({i},{j}): {dm[i, j]:+.3f}" for i in range(4) for j in range(4) if abs(dm[i, j]) > 1e-12]
    print(f"  {name}: " + ("; ".join(entries) if entries else "all zero"))
CHECK(np.max(np.abs(dmc - (tc - tc.T))) < 1e-14, "d_mu M = T^{nu rho} - T^{rho nu} (canonical)")
CHECK_CLOSE(dmc[0, 3], 0.5, 1e-14, "canonical boost charge not conserved: d_mu M^{mu 03} = 0.5")
CHECK(np.max(np.abs(dmb)) < 1e-14, "Belinfante: M conserved")

# ============================================================================
print("\n--- Exercise answers")
# 2.3 dimensions: [phi] = 1 in 4D, lambda dimensionless; in 1+1D [phi] = 0, [lambda] = 2
for dim in (4, 2):
    dphi = (dim - 2) / 2
    dl = dim - 4 * dphi
    print(f"  d = {dim}: [phi] = {dphi:g}, [lambda] = {dl:g}")
    CHECK_CLOSE(dl, 0 if dim == 4 else 2, 0, f"[lambda] in d = {dim}")
# standing wave energy A^2 omega^2 L/4
sw = []
for t in (0.0, 0.9):
    pt = -amp * ww * np.cos(kw * xs) * np.sin(ww * t)
    px = -amp * kw * np.sin(kw * xs) * np.cos(ww * t)
    pp = amp * np.cos(kw * xs) * np.cos(ww * t)
    sw.append(float(np.sum(0.5 * pt**2 + 0.5 * px**2 + 0.5 * pp**2) * L / nx))
print(f"  standing wave A cos(kx) cos(omega t): H = {sw[0]:.8f}, {sw[1]:.8f}; A^2 omega^2 L/4 = {amp**2 * ww**2 * L / 4:.8f}")
CHECK(all(abs(s - amp**2 * ww**2 * L / 4) < 1e-12 for s in sw), "standing wave H = A^2 omega^2 L/4")
# fixed ends
nd, ad = 9, 1.0
wd = np.sqrt(np.linalg.eigvalsh(qft.lattice_kg_stiffness(nd, ad, 1.0, periodic=False)))
wd_pred = np.sqrt(1 + (2 / ad) ** 2 * np.sin(np.arange(1, nd + 1) * np.pi / (2 * (nd + 1))) ** 2)
print(f"  fixed ends, N = 9, a = 1: lowest omega = {wd[0]:.6f}, highest = {wd[-1]:.6f}")
CHECK(np.max(np.abs(wd - wd_pred)) < 1e-12, "Dirichlet chain: sin(j pi/(2(N+1)))")
# N = 160 prediction
wn160 = np.sqrt(np.linalg.eigvalsh(qft.lattice_kg_stiffness(160, length / 160, 1.0)))
rel160 = wn160[5] / w_cont - 1
print(f"  N = 160: omega_3/omega - 1 = {rel160:+.4e} (errs[N=80]/4 = {errs[2] / 4:+.4e})")
CHECK_CLOSE(rel160, errs[2] / 4, 2e-6, "N = 160 error is a quarter of N = 80")
# lattice group velocity at k = 6 pi/L, a = 0.5
vg_lat = math.sin(k3 * 0.5) / 0.5 / float(qft.lattice_kg_dispersion(k3, 0.5, 1.0))
vg_num = (float(qft.lattice_kg_dispersion(k3 + 1e-6, 0.5, 1.0)) - float(qft.lattice_kg_dispersion(k3 - 1e-6, 0.5, 1.0))) / 2e-6
print(f"  lattice group velocity at k = 6 pi/L, a = 0.5: {vg_lat:.6f} (continuum k/omega = {k3 / w_cont:.6f})")
CHECK_CLOSE(vg_num, vg_lat, 1e-8, "lattice v_g = sin(ka)/(a omega)")
# charge of a k0 = 0 packet
v00 = -1j * 1.0 * np.exp(-x**2 / 2)                    # phi' = -i m phi, k0 = 0
q00 = qft.lattice_field_charge(np.exp(-x**2 / 2), v00, a)
print(f"  packet with k0 = 0: Q = {q00:.6f} (2 m sqrt(pi) = {2 * math.sqrt(math.pi):.6f})")
CHECK_CLOSE(q00, 2 * math.sqrt(math.pi), 1e-9, "Q = 2 sqrt(pi)")
# CFL
print(f"  a = 0.1: omega_max = {w_max:.4f}, dt < {2 / w_max:.5f};  a = 0.05: dt < {2 / math.sqrt(1 + 4 / 0.05**2):.6f}")
CHECK_CLOSE(2 / w_max, 0.09988, 1e-5, "CFL bound 0.09988")
# energy wobble at dt = 0.005
_, _, en5, _ = qft.leapfrog_field(phi0, v0, 0.005, 4000, a, 1.0, lam_c, record_every=1)
d5 = np.max(np.abs(en5 - en5[0])) / en5[0]
print(f"  dt = 0.005: max |dE/E| = {d5:.3e} (prediction from dt = 0.01: {drift[1] / 4:.3e})")
CHECK_CLOSE(d5 / (drift[1] / 4), 1.0, 0.02, "dt = 0.005 wobble is a quarter of dt = 0.01")
# phase error at dt = 0.01
phi_n2, _ = qft.leapfrog_field(phi0, v0, 0.01, 2000, a, 1.0, 0.0)
pe2 = float(np.max(np.abs(phi_n2 - exact)))
pe1 = float(np.max(np.abs(phi_n - exact)))
print(f"  lambda = 0 phase error at t = 20: dt = 0.02 -> {pe1:.3e}, dt = 0.01 -> {pe2:.3e}, ratio {pe1 / pe2:.3f}")
CHECK_CLOSE(pe1 / pe2, 4.0, 0.02, "phase error O(dt^2)")
# -div(A0 E) = 1
print(f"  T00 difference = -div(A0 E) = {-divergence:.3f}")
CHECK_CLOSE(-divergence, 1.0, 1e-8, "-div(A0 E) = 1")

sys.exit(book_finish(2))
