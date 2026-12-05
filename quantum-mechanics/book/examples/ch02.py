"""ch02.py - worked examples of Chapter 2, "The Wave Function and the
Schrodinger Equation".

Every number quoted in book/02-schrodinger-equation.md is printed here and
checked against an independent value: a closed form, a second method, or a
known constant. The course module qm.py does the physics; helpers below
cover only what the module has no function for.

Units: hbar = m = 1 model units unless an example says SI.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qm

from scipy import constants as sc, integrate, optimize

# The common packet of the chapter: sigma0 = 1, k0 = 2 on 4096 points over L = 200.
N, L = 4096, 200.0
SIGMA0, K0 = 1.0, 2.0
X, DX, KGRID = qm.fft_periodic_grid(N, L)
PSI0 = qm.gaussian_packet(X, SIGMA0, K0)


def lt(value, bound):
    """'<' or '>=' for a printed bound, so the printed text cannot lie."""
    return "<" if value < bound else ">="


def spectral_derivative(psi, dx, order=1):
    k = 2 * np.pi * np.fft.fftfreq(len(psi), dx)
    return np.fft.ifft((1j * k) ** order * np.fft.fft(psi))


def mean_p_derivative(psi, dx):
    """<p> = integral psi* (-i d/dx) psi dx with the derivative taken spectrally."""
    return float(np.real(np.sum(np.conj(psi) * (-1j) * spectral_derivative(psi, dx)) * dx))


def heat_evolve_fft(psi, dx, t):
    """The heat (diffusion) equation dpsi/dt = (1/2) d2psi/dx2: the Schrodinger
    equation without the i. Each Fourier component decays by exp(-k^2 t/2)."""
    k = 2 * np.pi * np.fft.fftfreq(len(psi), dx)
    return np.fft.ifft(np.exp(-k**2 * t / 2) * np.fft.fft(psi))


def box_phi(n, x):
    """Infinite-well eigenfunction sqrt(2) sin(n pi x) on [0, 1]."""
    return math.sqrt(2) * np.sin(n * math.pi * x)


def fd_mean(xg, psi, h):
    rho = np.abs(psi) ** 2
    return float(np.sum(xg * rho) * h / (np.sum(rho) * h))


# ---------------------------------------------------------------------------
example("2.1", "A normalized Gaussian on a grid")
norm, mean, width = qm.position_moments(PSI0, X)
peak = float(np.abs(PSI0[N // 2]) ** 2)
print(f"grid N = {N}, L = {L:g}, dx = {DX:.7f}; sigma0 = {SIGMA0:g}, k0 = {K0:g}")
print(f"norm = {norm:.8f}   <x> = {round(mean, 8) + 0.0:.8f}   Delta x = {width:.8f}")
print(f"peak density |psi(0)|^2 = {peak:.8f}   1/sqrt(2 pi sigma0^2) = {1 / math.sqrt(2 * math.pi):.8f}")
CHECK(abs(norm - 1) < 1e-13, "norm of gaussian_packet is 1")
CHECK(abs(mean) < 1e-12, "packet centred at 0")
CHECK_CLOSE(width, SIGMA0, 1e-12, "sigma0 is the standard deviation of |psi|^2")
CHECK_CLOSE(peak, 1 / math.sqrt(2 * math.pi * SIGMA0**2), 1e-14, "peak density")
CHECK(X[N // 2] == 0.0, "x = 0 is a grid point")

# ---------------------------------------------------------------------------
example("2.2", "The Born rule for an interval")


def rho_packet(x):
    return float(np.abs(qm.gaussian_packet(x, SIGMA0, K0)) ** 2)


p1 = integrate.quad(rho_packet, -1, 1, epsabs=1e-14)[0]
p2 = integrate.quad(rho_packet, -2, 2, epsabs=1e-14)[0]
p3 = integrate.quad(rho_packet, 3, np.inf, epsabs=1e-14)[0]
print(f"P(-1 < x < 1) = {p1:.8f}   erf(1/sqrt 2)       = {math.erf(1 / math.sqrt(2)):.8f}")
print(f"P(-2 < x < 2) = {p2:.8f}   erf(sqrt 2)         = {math.erf(math.sqrt(2)):.8f}")
print(f"P(x > 3)      = {p3:.8f}   erfc(3/sqrt 2) / 2  = {math.erfc(3 / math.sqrt(2)) / 2:.8f}")
CHECK_CLOSE(p1, math.erf(1 / math.sqrt(2)), 1e-12, "P within one sigma")
CHECK_CLOSE(p2, math.erf(math.sqrt(2)), 1e-12, "P within two sigma")
CHECK_CLOSE(p3, math.erfc(3 / math.sqrt(2)) / 2, 1e-12, "P beyond three sigma")

# ---------------------------------------------------------------------------
example("2.3", "Normalizable and non-normalizable")
print("    L    exp(-|x|)    (1+x^2)^(-1/2)   (1+x^2)^(-1/4)")
for big in (10.0, 100.0, 1000.0):
    a = 2 * integrate.quad(lambda s: math.exp(-2 * s), 0, big, epsabs=1e-13, limit=200)[0]
    b = 2 * integrate.quad(lambda s: 1 / (1 + s * s), 0, big, epsabs=1e-13, limit=200)[0]
    c = 2 * integrate.quad(lambda s: 1 / math.sqrt(1 + s * s), 0, big, epsabs=1e-13, limit=200)[0]
    print(f"  {big:5.0f}   {a:.6f}     {b:.6f}         {c:.6f}")
    CHECK_CLOSE(a, 1 - math.exp(-2 * big), 1e-10, "integral of exp(-2|x|)")
    CHECK_CLOSE(b, 2 * math.atan(big), 1e-10, "integral of 1/(1+x^2) = 2 atan L")
    CHECK_CLOSE(c, 2 * math.asinh(big), 1e-10, "integral of 1/sqrt(1+x^2) = 2 asinh L")
print(f"  limit   1            pi = {math.pi:.6f}    diverges like 2 ln(2L)")
CHECK_CLOSE(2 * math.asinh(1000.0), 2 * math.log(2000.0), 1e-6, "2 asinh L ~ 2 ln 2L")

# ---------------------------------------------------------------------------
example("2.4", "A global phase changes nothing")
alpha = 1.234
psi3 = qm.free_evolve_fft(PSI0, DX, 3.0)
psi3p = np.exp(1j * alpha) * psi3
m_a, m_b = qm.position_moments(psi3, X), qm.position_moments(psi3p, X)
j_a = float(np.sum(qm.probability_current(psi3, DX)) * DX)
j_b = float(np.sum(qm.probability_current(psi3p, DX)) * DX)
pk_a = np.abs(np.fft.fft(psi3)) ** 2
pk_b = np.abs(np.fft.fft(psi3p)) ** 2
fut = np.max(np.abs(qm.free_evolve_fft(psi3p, DX, 2.0) - np.exp(1j * alpha) * qm.free_evolve_fft(psi3, DX, 2.0)))
i6 = int(np.argmin(np.abs(X - 6.0)))
print(f"alpha = {alpha}; at t = 3, x = {X[i6]:.4f}:")
print(f"  psi          = {psi3[i6].real:+.6f} {psi3[i6].imag:+.6f}i")
print(f"  e^(i alpha) psi = {psi3p[i6].real:+.6f} {psi3p[i6].imag:+.6f}i")
d_mom = max(abs(m_a[i] - m_b[i]) for i in range(3))
print(f"  change in (norm, <x>, Delta x): {lt(d_mom, 1e-14)} 1e-14;  in integral of j: {lt(abs(j_a - j_b), 1e-14)} 1e-14")
print(f"  change in |psi~(k)|^2 (relative): {lt(np.max(np.abs(pk_a - pk_b)) / np.max(pk_a), 1e-14)} 1e-14;"
      f"  in the state 2 time units later: {lt(fut / np.max(np.abs(psi3)), 1e-14)} 1e-14")
CHECK(d_mom < 1e-14, "moments unchanged by a global phase")
CHECK(abs(j_a - j_b) < 1e-14, "current unchanged by a global phase")
CHECK(np.max(np.abs(pk_a - pk_b)) / np.max(pk_a) < 1e-14, "momentum distribution unchanged")
CHECK(fut / np.max(np.abs(psi3)) < 1e-14, "global phase rides along under evolution")
CHECK(abs(psi3p[i6] - psi3[i6]) > 0.1 * abs(psi3[i6]), "the wave function itself does change")

# ---------------------------------------------------------------------------
example("2.5", "Relative phase moves the particle")
x12 = -16 / (9 * math.pi**2)
left12 = 4 / (3 * math.pi)
print(f"psi = (phi_1 + e^(i alpha) phi_2)/sqrt 2 in a box [0, 1]")
print("  alpha     <x>/L       P(left half)   |c1|^2  |c2|^2")
for name, al in (("0   ", 0.0), ("pi/2", math.pi / 2), ("pi  ", math.pi)):
    def rho_box(s, al=al):
        v = (box_phi(1, s) + np.exp(1j * al) * box_phi(2, s)) / math.sqrt(2)
        return float(abs(v) ** 2)
    mx = integrate.quad(lambda s: s * rho_box(s), 0, 1, epsabs=1e-14)[0]
    pl = integrate.quad(rho_box, 0, 0.5, epsabs=1e-14)[0]
    print(f"  {name}     {mx:.6f}    {pl:.6f}       0.5     0.5")
    CHECK_CLOSE(mx, 0.5 + x12 * math.cos(al), 1e-12, "<x> = 1/2 + x12 cos alpha")
    CHECK_CLOSE(pl, 0.5 + left12 * math.cos(al), 1e-12, "P_left = 1/2 + (4/3pi) cos alpha")
print(f"  x12 = -16/(9 pi^2) = {x12:.6f};  integral of phi_1 phi_2 over the left half = 4/(3 pi) = {left12:.6f}")

# ---------------------------------------------------------------------------
example("2.6", "The phase gradient carries momentum")
print("  state                        k0     <p> derivative   <p> Fourier")
for name, kk in (("Gaussian, sigma0 = 1", 0.0), ("Gaussian, sigma0 = 1", 2.0), ("Gaussian, sigma0 = 1", 5.0)):
    psi = qm.gaussian_packet(X, SIGMA0, kk)
    pd = mean_p_derivative(psi, DX)
    pf = qm.momentum_spread_fft(psi, X)[0]
    print(f"  {name:26s}  {kk:5.1f}    {round(pd, 8) + 0.0:+.8f}      {round(pf, 8) + 0.0:+.8f}")
    CHECK_CLOSE(pd, kk, 1e-10, "<p> = hbar k0 (derivative)")
    CHECK_CLOSE(pf, kk, 1e-10, "<p> = hbar k0 (Fourier)")
sech = 1 / np.cosh(X) / math.sqrt(2.0) * np.exp(-1.5j * X)
pd = mean_p_derivative(sech, DX)
pf = qm.momentum_spread_fft(sech, X)[0]
print(f"  {'sech(x)/sqrt 2':26s}  {-1.5:5.1f}    {pd:+.8f}      {pf:+.8f}")
CHECK_CLOSE(qm.norm_on_grid(sech, DX), 1.0, 1e-12, "sech(x)/sqrt 2 is normalized")
CHECK_CLOSE(pd, -1.5, 1e-10, "<p> of sech packet (derivative)")
CHECK_CLOSE(pf, -1.5, 1e-10, "<p> of sech packet (Fourier)")

# ---------------------------------------------------------------------------
example("2.7", "An electron of 1 eV as a plane wave (SI)")
ek = 1.0 * qm.EV
p = math.sqrt(2 * qm.M_E * ek)
kw = p / qm.HBAR
lam = 2 * math.pi / kw
omega = ek / qm.HBAR
v = p / qm.M_E
vphase = omega / kw
dk = kw * 1e-6
vgroup = (qm.HBAR * (kw + dk) ** 2 / (2 * qm.M_E) - qm.HBAR * (kw - dk) ** 2 / (2 * qm.M_E)) / (2 * dk)
print(f"k = p/hbar = {kw:.4e} 1/m;  lambda = 2 pi/k = {lam * 1e9:.4f} nm"
      f"  (qm.de_broglie_wavelength: {float(qm.de_broglie_wavelength(1.0)) * 1e9:.4f} nm)")
print(f"omega = E/hbar = {omega:.4e} rad/s;  f = {omega / (2 * math.pi):.4e} Hz")
print(f"particle speed p/m      = {v:.4e} m/s")
print(f"phase velocity omega/k  = {vphase:.4e} m/s   (ratio to p/m: {vphase / v:.6f})")
print(f"group velocity d omega/dk = {vgroup:.4e} m/s   (ratio to p/m: {vgroup / v:.6f})")
CHECK_CLOSE(lam, float(qm.de_broglie_wavelength(1.0)), 1e-12, "lambda = h/p")
CHECK_CLOSE(lam * 1e9, 1.2264, 1e-4, "lambda of a 1 eV electron is 1.2264 nm")
CHECK_CLOSE(vphase / v, 0.5, 1e-12, "phase velocity is half the particle speed")
CHECK_CLOSE(vgroup / v, 1.0, 1e-9, "group velocity is the particle speed")

# ---------------------------------------------------------------------------
example("2.8", "A constant potential only turns the phase")
xg, h = qm.grid(599, 60.0)
v0, t = 0.7, 2.0
psig = qm.gaussian_packet(xg, SIGMA0, K0, x0=-5.0)
h0 = qm.fd_hamiltonian(np.zeros_like(xg), h)
hv = qm.fd_hamiltonian(np.full_like(xg, v0), h)
ps0 = qm.evolve(h0, psig, t)
psv = qm.evolve(hv, psig, t)
dpsi = float(np.max(np.abs(psv - np.exp(-1j * v0 * t) * ps0)))
drho = float(np.max(np.abs(np.abs(psv) ** 2 - np.abs(ps0) ** 2)))
ph = float(np.angle(np.vdot(ps0, psv)))
print(f"fd_hamiltonian on {xg.size} points, h = {h:.3f}; V0 = {v0}, t = {t:g}")
print(f"  max |psi_V - e^(-i V0 t) psi_0| {lt(dpsi, 1e-12)} 1e-12;  max |rho_V - rho_0| {lt(drho, 1e-12)} 1e-12")
print(f"  phase of <psi_0(t)|psi_V(t)> = {ph:.8f} rad  (-V0 t = {-v0 * t:g})")
CHECK(dpsi < 1e-12, "psi_V = exp(-i V0 t) psi_0")
CHECK(drho < 1e-12, "densities agree")
CHECK_CLOSE(ph, -v0 * t, 1e-10, "relative phase -V0 t")

# ---------------------------------------------------------------------------
example("2.9", "The present fixes the future, and the past")
psi10 = qm.free_evolve_fft(PSI0, DX, 10.0)
back = qm.free_evolve_fft(psi10, DX, -10.0)
comp = qm.free_evolve_fft(qm.free_evolve_fft(PSI0, DX, 4.0), DX, 6.0)
w10 = qm.position_moments(psi10, X)[2]
wb = qm.position_moments(back, X)[2]
e_back = float(np.max(np.abs(back - PSI0)))
e_comp = float(np.max(np.abs(comp - psi10)))
fd_back = qm.evolve(h0, qm.evolve(h0, psig, 5.0), -5.0)
e_fd = float(np.max(np.abs(fd_back - psig)))
print(f"forward to t = 10: Delta x = {w10:.8f};  back to t = 0: Delta x = {wb:.8f}")
print(f"  FFT: max |U(-10) U(10) psi0 - psi0| {lt(e_back, 1e-13)} 1e-13;  max |U(6) U(4) psi0 - U(10) psi0| {lt(e_comp, 1e-13)} 1e-13")
print(f"  fd_hamiltonian, evolve: max |U(-5) U(5) psi - psi| {lt(e_fd, 1e-12)} 1e-12")
CHECK_CLOSE(w10, math.sqrt(26), 1e-10, "width at t = 10")
CHECK_CLOSE(wb, 1.0, 1e-12, "width restored")
CHECK(e_back < 1e-13, "FFT evolution reversible")
CHECK(e_comp < 1e-13, "U(6)U(4) = U(10)")
CHECK(e_fd < 1e-12, "FD evolution reversible")

# ---------------------------------------------------------------------------
example("2.10", "Two packets interfere")
kc = 4.0
qa = qm.gaussian_packet(X, 1.0, kc, x0=-10.0)
qb = qm.gaussian_packet(X, 1.0, -kc, x0=10.0)
tc = 2.5
ua, ub = qm.free_evolve_fft(qa, DX, tc), qm.free_evolve_fft(qb, DX, tc)
both = (ua + ub) / math.sqrt(2)
rho = np.abs(both) ** 2
classical = (np.abs(ua) ** 2 + np.abs(ub) ** 2) / 2
i0 = N // 2
# minima of rho near the centre (the dark fringes), refined by a parabola through three points
def refined_extrema(arr, lo, hi, kind):
    out = []
    for i in range(lo, hi):
        if (kind > 0 and arr[i] > arr[i - 1] and arr[i] > arr[i + 1]) or \
           (kind < 0 and arr[i] < arr[i - 1] and arr[i] < arr[i + 1]):
            y0, y1, y2 = arr[i - 1], arr[i], arr[i + 1]
            out.append(X[i] + DX * 0.5 * (y0 - y2) / (y0 - 2 * y1 + y2))
    return np.array(out)


def rho_pair(xx):
    a_ = qm.free_gaussian_exact(np.array([xx]), tc, 1.0, kc, x0=-10.0)[0]
    b_ = qm.free_gaussian_exact(np.array([xx]), tc, 1.0, -kc, x0=10.0)[0]
    return abs((a_ + b_) / math.sqrt(2)) ** 2


# grid minima, then the exact minimum of the closed-form density next to each
minima = np.array([optimize.minimize_scalar(rho_pair, bounds=(m - DX, m + DX), method="bounded",
                                            options={"xatol": 1e-12}).x
                   for m in refined_extrema(rho, i0 - 60, i0 + 61, -1)])
maxima = refined_extrema(rho, i0 - 60, i0 + 61, +1)
spacing = float(np.mean(np.diff(minima)))
# exact zeros: rho at x = pi/(2 k0) from the closed form
xz = math.pi / (2 * kc)
za = qm.free_gaussian_exact(np.array([xz, 0.0]), tc, 1.0, kc, x0=-10.0)
zb = qm.free_gaussian_exact(np.array([xz, 0.0]), tc, 1.0, -kc, x0=10.0)
rho_z = abs((za[0] + zb[0]) / math.sqrt(2)) ** 2
ratio0 = rho[i0] / classical[i0]
print(f"sigma0 = 1, k0 = +-4, starting at x0 = -+10; they meet at x = 0 when t = {tc}")
print(f"  rho(0) / [(|psi_a|^2 + |psi_b|^2)/2] at x = 0: {ratio0:.8f}")
print(f"  dark fringes near the centre: {', '.join(f'{m:+.4f}' for m in minima)}")
print(f"  mean spacing of the dark fringes {spacing:.6f};  pi/k0 = {math.pi / kc:.6f}")
print(f"  rho at x = pi/(2 k0) = {xz:.6f}: {lt(rho_z, 1e-15)} 1e-15")
print(f"  bright fringes: {', '.join(f'{round(m, 4) + 0.0:+.4f}' for m in maxima if m > -0.1)} (pulled inward by the envelope)")
CHECK_CLOSE(ratio0, 2.0, 1e-10, "constructive interference doubles the density at 0")
CHECK_CLOSE(spacing, math.pi / kc, 1e-6, "dark-fringe spacing pi/k0")
CHECK(np.all(np.abs(minima / (math.pi / kc) - 0.5 - np.round(minima / (math.pi / kc) - 0.5)) < 1e-6),
      "dark fringes at (n + 1/2) pi/k0")
CHECK(rho_z < 1e-15, "dark fringe at pi/(2 k0)")
CHECK(abs(maxima[maxima > 0.1][0] - math.pi / kc) > 0.005, "bright fringe shifted from pi/k0")
CHECK_CLOSE(qm.position_moments(both, X)[0], 1.0, 1e-12, "norm 1 during the overlap")
later = (qm.free_evolve_fft(qa, DX, 5.0) + qm.free_evolve_fft(qb, DX, 5.0)) / math.sqrt(2)
rl = np.abs(later) ** 2
p_left = float(np.sum(rl[X < 0]) * DX + 0.5 * rl[i0] * DX)
print(f"  at t = 5 the packets have passed through each other: P(x < 0) = {p_left:.8f}")
CHECK_CLOSE(p_left, 0.5, 1e-10, "symmetric split after the collision")

# ---------------------------------------------------------------------------
example("2.11", "Why the i: Schrodinger against the heat equation")
print("  equation       k0    norm at t = 2    closed form")
for kk in (0.0, 2.0):
    g = qm.gaussian_packet(X, SIGMA0, kk)
    ns = qm.position_moments(qm.free_evolve_fft(g, DX, 2.0), X)[0]
    nh = qm.norm_on_grid(heat_evolve_fft(g, DX, 2.0), DX)
    pred = math.sqrt(2 * SIGMA0**2 / (2 * SIGMA0**2 + 2.0)) * math.exp(-2 * SIGMA0**2 * kk**2 * 2.0 / (2 * SIGMA0**2 + 2.0))
    print(f"  Schrodinger   {kk:3.0f}    {ns:.8f}       1")
    print(f"  heat          {kk:3.0f}    {nh:.8f}       {pred:.8f}")
    CHECK_CLOSE(ns, 1.0, 1e-13, "Schrodinger keeps the norm")
    CHECK_CLOSE(nh, pred, 1e-12, "heat norm sqrt(2s^2/(2s^2+t)) exp(-2 s^2 k0^2 t/(2s^2+t))")

# ---------------------------------------------------------------------------
example("2.12", "A stationary state only turns its phase")
xb, hb = qm.grid(399, 1.0, centered=False)
hbox = qm.fd_hamiltonian(np.zeros_like(xb), hb)
wb_, vb_ = qm.eigenstates(hbox, k=2, h=hb)
phi1 = vb_[:, 0] * np.sign(vb_[199, 0])
e1 = float(wb_[0])
e1_lat = (1 - math.cos(math.pi * hb)) / hb**2
tt = 0.3
psit = qm.evolve(hbox, phi1.astype(complex), tt)
drho = float(np.max(np.abs(np.abs(psit) ** 2 - phi1**2)))
ov = np.sum(phi1 * psit) * hb
ang = float(np.angle(ov))
want = math.remainder(-e1 * tt, 2 * math.pi)
print(f"box [0, 1], fd_hamiltonian on {xb.size} points, h = 1/{round(1 / hb)}")
print(f"  E_1 = {e1:.8f}   lattice (1 - cos(pi h))/h^2 = {e1_lat:.8f}   continuum pi^2/2 = {math.pi**2 / 2:.8f}")
print(f"  t = {tt}: max |rho(t) - rho(0)| {lt(drho, 1e-12)} 1e-12;  <phi_1|psi(t)> = {abs(ov):.8f} e^(i {ang:.8f})")
print(f"  -E_1 t = {-e1 * tt:.8f}")
CHECK_CLOSE(e1, e1_lat, 1e-10, "FD E_1 equals the lattice closed form")
CHECK(abs(e1 - math.pi**2 / 2) < 1e-4, "E_1 close to pi^2/2")
CHECK(drho < 1e-12, "density static")
CHECK_CLOSE(abs(ov), 1.0, 1e-12, "overlap modulus 1")
CHECK_CLOSE(ang, want, 1e-10, "phase -E_1 t")

# ---------------------------------------------------------------------------
example("2.13", "Expanding a parabola in box states")


def psi_parab(s):
    return math.sqrt(30) * s * (1 - s)


print("   n    c_n (quadrature)   8 sqrt(15)/(n pi)^3 (odd n)")
cs = {}
for n in range(1, 7):
    cn = integrate.quad(lambda s: float(box_phi(n, s)) * psi_parab(s), 0, 1, epsabs=1e-14)[0]
    cf = 8 * math.sqrt(15) / (n * math.pi) ** 3 if n % 2 else 0.0
    cs[n] = cn
    print(f"   {n}    {round(cn, 8) + 0.0:+.8f}        {cf:+.8f}")
    CHECK_CLOSE(cn, cf, 1e-12, "c_n closed form")
print("   N    sum_{n<=N} |c_n|^2    sum_{n<=N} |c_n|^2 E_n")
for nmax in (1, 3, 9, 99):
    s2 = sum((8 * math.sqrt(15) / (n * math.pi) ** 3) ** 2 for n in range(1, nmax + 1, 2))
    se = sum((8 * math.sqrt(15) / (n * math.pi) ** 3) ** 2 * (n * math.pi) ** 2 / 2 for n in range(1, nmax + 1, 2))
    print(f"  {nmax:2d}    {s2:.8f}            {se:.8f}")
    if nmax == 99:
        CHECK_CLOSE(s2, 1.0, 1e-9, "sum |c_n|^2 -> 1")
        CHECK_CLOSE(se, 5.0, 2e-6, "<E> -> 5")
    if nmax == 1:
        CHECK_CLOSE(s2, 960 / math.pi**6, 1e-14, "|c_1|^2 = 960/pi^6")
        CHECK_CLOSE(s2, cs[1] ** 2, 1e-12, "|c_1|^2 from quadrature")
e_direct = integrate.quad(lambda s: psi_parab(s) * 0.5 * 2 * math.sqrt(30), 0, 1)[0]
print(f"  <H> directly: integral of psi (-psi''/2) dx = {e_direct:.8f}")
CHECK_CLOSE(e_direct, 5.0, 1e-12, "<H> = 5 directly")
CHECK_CLOSE(sum(1 / n**4 for n in range(1, 200001, 2)), math.pi**4 / 96, 1e-12, "sum over odd 1/n^4 = pi^4/96")

# ---------------------------------------------------------------------------
example("2.14", "Bohr frequencies: a sloshing particle")
xf, hf = qm.grid(999, 1.0, centered=False)
hfd = qm.fd_hamiltonian(np.zeros_like(xf), hf)
psi12 = ((box_phi(1, xf) + box_phi(2, xf)) / math.sqrt(2)).astype(complex)
om = 3 * math.pi**2 / 2
period = 2 * math.pi / om
print(f"psi = (phi_1 + phi_2)/sqrt 2; omega = (E_2 - E_1)/hbar = 3 pi^2/2 = {om:.4f}, period {period:.6f}")
print("   t/T     <x> fd_hamiltonian   1/2 + x12 cos(omega t)")
wmax = 0.0
wf, vf = np.linalg.eigh(hfd)
for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
    tt = frac * period
    ps = vf @ (np.exp(-1j * wf * tt) * (vf.T @ psi12))
    mx = fd_mean(xf, ps, hf)
    cf = 0.5 + x12 * math.cos(om * tt)
    wmax = max(wmax, abs(mx - cf))
    print(f"   {frac:4.2f}    {mx:.5f}              {cf:.5f}")
print(f"  max difference {lt(wmax, 2e-5)} 2e-5 (the lattice levels of h = 1/1000)")
CHECK(wmax < 2e-5, "FD <x>(t) follows the Bohr-frequency closed form")
CHECK_CLOSE(om, 14.8044, 1e-4, "omega = 14.8044")

# ---------------------------------------------------------------------------
example("2.15", "The momentum distribution does not change")
pp, ph0 = qm.momentum_distribution(PSI0, X)
_, ph10 = qm.momentum_distribution(psi10, X)
pm, ps = qm.momentum_spread_fft(PSI0, X)
pm10, ps10 = qm.momentum_spread_fft(psi10, X)
dd = float(np.max(np.abs(np.abs(ph10) ** 2 - np.abs(ph0) ** 2)))
print(f"t = 0:  <p> = {pm:.8f}   Delta p = {ps:.8f}   sigma0 Delta p = {SIGMA0 * ps:.8f}")
print(f"t = 10: <p> = {pm10:.8f}   Delta p = {ps10:.8f}")
print(f"  max change of |phi(p)|^2 between t = 0 and 10: {lt(dd, 1e-12)} 1e-12")
CHECK_CLOSE(pm, K0, 1e-10, "<p> = k0")
CHECK_CLOSE(ps, 1 / (2 * SIGMA0), 1e-10, "Delta p = 1/(2 sigma0)")
CHECK_CLOSE(ps10, 1 / (2 * SIGMA0), 1e-10, "Delta p unchanged at t = 10")
CHECK(dd < 1e-12, "momentum distribution unchanged")

# ---------------------------------------------------------------------------
example("2.16", "The closed form solves the Schrodinger equation")
t4, dtt = 4.0, 1e-4
pc = qm.free_gaussian_exact(X, t4, SIGMA0, K0)
dpdt = (qm.free_gaussian_exact(X, t4 + dtt, SIGMA0, K0) - qm.free_gaussian_exact(X, t4 - dtt, SIGMA0, K0)) / (2 * dtt)
res = 1j * dpdt + 0.5 * spectral_derivative(pc, DX, 2)
rel = float(np.max(np.abs(res)) / np.max(np.abs(dpdt)))
nc, mc, wc = qm.position_moments(pc, X)
pk = float(np.abs(qm.free_gaussian_exact(np.array([8.0]), t4, SIGMA0, K0)[0]) ** 2)
sig4 = float(qm.gaussian_width(t4, SIGMA0))
print(f"t = 4: max|i dpsi/dt + (1/2) d2psi/dx2| / max|dpsi/dt| = {rel:.1e}  (time step 1e-4)")
print(f"  norm {nc:.8f}, <x> {mc:.8f}, Delta x {wc:.8f}, sigma(4) = sqrt 5 = {sig4:.8f}")
print(f"  density at the centre x = 8: {pk:.8f};  1/(sqrt(2 pi) sigma(4)) = {1 / (math.sqrt(2 * math.pi) * sig4):.8f}")
CHECK(rel < 1e-7, "closed form satisfies the equation to O(dt^2)")
dpdt3 = (qm.free_gaussian_exact(X, t4 + 1e-3, SIGMA0, K0) - qm.free_gaussian_exact(X, t4 - 1e-3, SIGMA0, K0)) / 2e-3
rel3 = float(np.max(np.abs(1j * dpdt3 + 0.5 * spectral_derivative(pc, DX, 2))) / np.max(np.abs(dpdt3)))
CHECK(abs(rel3 / rel - 100) < 2, "residual scales as dt^2 (ratio %.2f)", rel3 / rel)
CHECK_CLOSE(nc, 1.0, 1e-13, "closed form normalized")
CHECK_CLOSE(mc, 8.0, 1e-10, "<x> = 8")
CHECK_CLOSE(wc, math.sqrt(5), 1e-10, "Delta x = sqrt 5")
CHECK_CLOSE(pk, 1 / (math.sqrt(2 * math.pi) * sig4), 1e-14, "peak density")

# ---------------------------------------------------------------------------
example("2.17", "Free Gaussian packet, FFT propagation")
print(f"grid N = {N}, L = {L:g}, dx = {DX:.5f}; sigma0 = {SIGMA0:g}, k0 = {K0:g}")
print("    t     <x>        Delta x     sigma(t) closed form")
worst_norm = worst_width = worst_mean = worst_psi = 0.0
for tt in (0.0, 2.0, 5.0, 10.0):
    psi = qm.free_evolve_fft(PSI0, DX, tt)
    nn, mm, ww = qm.position_moments(psi, X)
    err = float(np.max(np.abs(psi - qm.free_gaussian_exact(X, tt, SIGMA0, K0))))
    wid = float(qm.gaussian_width(tt, SIGMA0))
    print(f"  {tt:4.0f}   {round(mm, 6) + 0.0:9.6f}   {ww:.8f}   {wid:.8f}")
    worst_norm = max(worst_norm, abs(nn - 1))
    worst_width = max(worst_width, abs(ww - math.sqrt(1 + (tt / 2) ** 2)))
    worst_mean = max(worst_mean, abs(mm - K0 * tt))
    worst_psi = max(worst_psi, err)
print(f"over these times: max |norm - 1| {lt(worst_norm, 1e-14)} 1e-14, max |psi - closed form| {lt(worst_psi, 1e-13)} 1e-13")
CHECK(worst_norm < 1e-13, "norm conserved")
CHECK(worst_width < 1e-10, "Delta x = sqrt(1 + (t/2)^2)")
CHECK(worst_mean < 1e-10, "<x> = k0 t")
CHECK(worst_psi < 1e-12, "FFT = closed form")

# ---------------------------------------------------------------------------
example("2.18", "Spreading times in SI units")
u = sc.physical_constants["atomic mass constant"][0]
print("  particle            sigma0      tau = 2 m sigma0^2/hbar   sigma(tau)/sigma0")
for name, mass, s0, unit, scale in (("electron", qm.M_E, 1e-10, "fs", 1e15),
                                    ("electron", qm.M_E, 1e-6, "ns", 1e9),
                                    ("C60 (720 u)", 720 * u, 1e-8, "us", 1e6)):
    tau = 2 * mass * s0**2 / qm.HBAR
    r = float(qm.gaussian_width(tau, s0, mass=mass, hbar=qm.HBAR)) / s0
    s0txt = f"{s0 * 1e9:g} nm" if s0 < 1e-7 else f"{s0 * 1e6:g} um"
    print(f"  {name:16s}   {s0txt:8s}    {tau * scale:9.4f} {unit}             {r:.8f}")
    CHECK_CLOSE(r, math.sqrt(2), 1e-12, "sigma(tau) = sqrt 2 sigma0")
CHECK_CLOSE(2 * qm.M_E * 1e-20 / qm.HBAR * 1e15, 0.17276, 1e-4, "electron 0.1 nm: 0.17276 fs")

# ---------------------------------------------------------------------------
example("2.19", "The chirp: fast components run ahead")
phase = np.unwrap(np.angle(psi10))
k_local = np.gradient(phase, DX)
s10 = float(qm.gaussian_width(10.0, SIGMA0))
slope = 10.0 / (4 * SIGMA0**4 + 100.0)
inside = np.abs(X - 20.0) < 2.5 * s10
k_formula = K0 + (X - 20.0) * slope
dev = float(np.max(np.abs(k_local[inside] - k_formula[inside])))
print(f"t = 10: centre 20, sigma(10) = {s10:.6f}; slope t/(4 sigma0^4 + t^2) = {slope:.7f}")
print("   x          local wave number    k0 + (x - 20) slope")
for xx in (20.0 - s10, 20.0, 20.0 + s10):
    phx = qm.free_gaussian_exact(np.array([xx - 1e-4, xx + 1e-4]), 10.0, SIGMA0, K0)
    kl = float(np.angle(phx[1] / phx[0]) / 2e-4)
    print(f"   {xx:8.5f}   {kl:.6f}             {K0 + (xx - 20.0) * slope:.6f}")
    CHECK_CLOSE(kl, K0 + (xx - 20.0) * slope, 1e-7, "local wave number")
print(f"  over |x - 20| < 2.5 sigma: max |unwrapped-phase gradient - formula| {lt(dev, 1e-9)} 1e-9")
CHECK(dev < 1e-9, "chirp formula across the packet")

# ---------------------------------------------------------------------------
example("2.20", "A real packet spreads in place")
real0 = qm.gaussian_packet(X, SIGMA0, 0.0)
print("    t     <x>         Delta x      <p>          integral of j   max |j|")
for tt in (0.0, 5.0):
    r_t = qm.free_evolve_fft(real0, DX, tt)
    nn, mm, ww = qm.position_moments(r_t, X)
    pmean = qm.momentum_spread_fft(r_t, X)[0]
    jj = qm.probability_current(r_t, DX)
    ji = float(np.sum(jj) * DX)
    jmax = float(np.max(np.abs(jj)))
    print(f"  {tt:4.0f}   {round(mm, 8) + 0.0:.8f}   {ww:.8f}   {round(pmean, 8) + 0.0:.8f}   "
          f"{lt(abs(ji), 1e-14)} 1e-14        {jmax:.6f}")
    CHECK(abs(mm) < 1e-12, "real packet stays at 0")
    CHECK_CLOSE(ww, float(qm.gaussian_width(tt, SIGMA0)), 1e-10, "real packet width sigma(t)")
    CHECK(abs(pmean) < 1e-12, "<p> = 0")
    CHECK(abs(ji) < 1e-14, "no net current")
    if tt == 5.0:
        vfield = X * tt / (4 + tt**2)
        jpred = float(np.max(np.abs(np.abs(r_t) ** 2 * vfield)))
        CHECK_CLOSE(jmax, jpred, 1e-10, "j = rho x t/(4 + t^2) for the real packet")
        jmax5 = jmax
pr, phr = qm.momentum_distribution(qm.free_evolve_fft(real0, DX, 5.0), X)
w = np.abs(phr) ** 2
# p grid from -pi/dx to just below pi/dx: drop the unpaired first point, then compare with its mirror
asym = float(np.max(np.abs(w[1:] - w[1:][::-1])) / np.max(w))
print(f"  |phi(p)|^2 against |phi(-p)|^2 at t = 5: max relative difference {lt(asym, 1e-12)} 1e-12")
print(f"  max |j| at t = 5 from rho x t/(4 + t^2): {jpred:.6f}")
CHECK(asym < 1e-12, "momentum distribution symmetric")

# ---------------------------------------------------------------------------
example("2.21", "Currents of plane waves")
kp = 2 * math.pi * 64 / L
ew = np.exp(1j * kp * X)
print(f"k = 2 pi 64/L = {kp:.7f} (a wave that fits the periodic box)")
print("  state                        min j        max j        (hbar k/m)(|A|^2 - |B|^2)")
for name, st, pred in (("e^(ikx)", ew, kp), ("0.5 e^(ikx)", 0.5 * ew, 0.25 * kp),
                       ("cos(kx)", np.cos(kp * X).astype(complex), 0.0),
                       ("e^(ikx) + 0.5 e^(-ikx)", ew + 0.5 / ew, 0.75 * kp)):
    jj = qm.probability_current(st, DX)
    print(f"  {name:26s}  {round(jj.min(), 7) + 0.0:+.7f}   {round(jj.max(), 7) + 0.0:+.7f}   {pred:+.7f}")
    CHECK(abs(jj.min() - pred) < 1e-11 and abs(jj.max() - pred) < 1e-11, "plane-wave current %s", name)

# ---------------------------------------------------------------------------
example("2.22", "Probability is conserved locally")
t3 = 3.0
psi3 = qm.free_evolve_fft(PSI0, DX, t3)
j3 = qm.probability_current(psi3, DX)
djdx = np.real(spectral_derivative(j3, DX))
resids = {}
for dt_ in (2e-4, 1e-4):
    drdt = (np.abs(qm.free_evolve_fft(PSI0, DX, t3 + dt_)) ** 2
            - np.abs(qm.free_evolve_fft(PSI0, DX, t3 - dt_)) ** 2) / (2 * dt_)
    resids[dt_] = float(np.max(np.abs(drdt + djdx)) / np.max(np.abs(drdt)))
    if dt_ == 1e-4:
        dnorm = float(np.sum(drdt) * DX)
print("t = 3: residual max|d rho/dt + dj/dx| / max|d rho/dt|, with d rho/dt by central differences")
for dt_ in (2e-4, 1e-4):
    print(f"  dt = {dt_:.0e}: {resids[dt_]:.1e}")
ratio = resids[2e-4] / resids[1e-4]
print(f"  ratio {ratio:.2f} (O(dt^2): 4);  d/dt of the norm: |integral of d rho/dt| {lt(abs(dnorm), 1e-12)} 1e-12")
CHECK(resids[1e-4] < 1e-7, "continuity residual small")
CHECK(abs(ratio - 4) < 0.05, "residual is O(dt^2)")
CHECK(abs(dnorm) < 1e-12, "norm constant")

# ---------------------------------------------------------------------------
example("2.23", "Current equals density times velocity")
rho3 = np.abs(psi3) ** 2
vfield = K0 + (X - K0 * t3) * t3 / (4 * SIGMA0**4 + t3**2)
jerr = float(np.max(np.abs(j3 - rho3 * vfield)) / np.max(np.abs(j3)))
flux = float(np.sum(j3) * DX)
pmean3 = mean_p_derivative(psi3, DX)
print(f"t = 3: integral of j = {flux:.10f};  <p>/m = {pmean3:.10f}  (hbar k0/m = {K0:g})")
print(f"  j against rho [k0 + (x - k0 t) t/(4 sigma0^4 + t^2)]: max relative error {lt(jerr, 1e-13)} 1e-13")
real_j = float(np.sum(qm.probability_current(real0, DX)) * DX)
print(f"  real packet (k0 = 0) at t = 0: max |j| {lt(np.max(np.abs(qm.probability_current(real0, DX))), 1e-14)} 1e-14")
CHECK_CLOSE(flux, K0, 1e-10, "integral of j = hbar k0/m")
CHECK_CLOSE(pmean3, K0, 1e-10, "<p> = hbar k0")
CHECK(jerr < 1e-12, "j = rho v")
CHECK(np.max(np.abs(qm.probability_current(real0, DX))) < 1e-14, "real psi has j = 0")

# ---------------------------------------------------------------------------
example("2.24", "Exact on a ring: the FFT and wrap-around")
hpw = np.fft.ifft(KGRID**2 / 2 * np.fft.fft(ew))
e_pw = float(np.max(np.abs(hpw - kp**2 / 2 * ew)))
print(f"H e^(ikx) by FFT against (k^2/2) e^(ikx), k = {kp:.7f}: max difference {lt(e_pw, 1e-10)} 1e-10")
t40 = 40.0
psi40 = qm.free_evolve_fft(PSI0, DX, t40)
n40, m40, w40 = qm.position_moments(psi40, X)
ring = sum(qm.free_gaussian_exact(X + m * L, t40, SIGMA0, K0) for m in range(-3, 4))
e_ring = float(np.max(np.abs(psi40 - ring)))
s40 = float(qm.gaussian_width(t40, SIGMA0))
beyond = 0.5 * math.erfc((L / 2 - K0 * t40) / (s40 * math.sqrt(2)))
print(f"t = 40 on the box [-100, 100): FFT <x> = {m40:.4f}, Delta x = {w40:.4f}, norm = {n40:.8f}")
print(f"  free line: <x> = {K0 * t40:.4f}, sigma(40) = {s40:.4f}; fraction beyond x = 100: {beyond:.4f}")
print(f"  FFT against the closed form wrapped around the ring: max difference {lt(e_ring, 1e-12)} 1e-12")
CHECK(e_pw < 1e-10, "plane waves are exact eigenvectors of the FFT kinetic energy")
CHECK(abs(m40 - 80) > 10, "wrap-around ruins <x>")
CHECK_CLOSE(n40, 1.0, 1e-12, "still unitary")
CHECK(e_ring < 1e-12, "FFT = periodized closed form")
CHECK_CLOSE(s40, math.sqrt(401), 1e-12, "sigma(40) = sqrt(401)")

# ---------------------------------------------------------------------------
example("2.25", "Central differences undercount the flux")
j_fd = qm.probability_current(psi3, DX, spectral=False)
flux_fd = float(np.sum(j_fd) * DX)
flux_pred = math.sin(K0 * DX) / DX * math.exp(-DX**2 / (8 * SIGMA0**2))
print(f"t = 3: integral of j, spectral        = {flux:.10f}")
print(f"       integral of j, np.gradient     = {flux_fd:.10f}")
print(f"       sin(k0 dx)/dx exp(-dx^2/8)     = {flux_pred:.10f}   (shortfall {100 * (1 - flux_fd / 2):.3f}%)")
CHECK_CLOSE(flux_fd, flux_pred, 1e-10, "central-difference flux = <sin(k dx)>/dx")

# ---------------------------------------------------------------------------
example("2.26", "The naive grid runs slow")
print("  h        <x>(5) fd_hamiltonian   5 sin(k0 h)/h exp(-h^2/8)   lag      |norm - 1|")
for htarget in (0.05, 0.1, 0.2):
    xg2, h2 = qm.grid(int(round(60.0 / htarget)) - 1, 60.0)
    hfd2 = qm.fd_hamiltonian(np.zeros_like(xg2), h2)
    pf = qm.evolve(hfd2, qm.gaussian_packet(xg2, SIGMA0, K0), 5.0)
    nf = qm.norm_on_grid(pf, h2)
    mf = float(np.sum(xg2 * np.abs(pf) ** 2) * h2 / nf)
    pred = 5.0 * math.sin(K0 * h2) / h2 * math.exp(-h2**2 / (8 * SIGMA0**2))
    print(f"  {h2:.2f}     {mf:.6f}                {pred:.6f}                   {10 - mf:.4f}   {lt(abs(nf - 1), 1e-12)} 1e-12")
    CHECK_CLOSE(mf, pred, 1e-6, "FD <x> = lattice group velocity prediction")
    CHECK(abs(nf - 1) < 1e-12, "FD evolution unitary")
    if htarget == 0.1:
        CHECK_CLOSE(mf, 9.921057, 1e-6, "FD <x>(5) at h = 0.1")
        CHECK_CLOSE(1 - mf / 10, 0.0079, 1e-4, "0.8% slow")
CHECK_CLOSE((K0 * 0.1) ** 2 / 6 + 0.1**2 / 8, 0.0079167, 1e-6, "(k0 h)^2/6 + h^2/8 at h = 0.1")

# ---------------------------------------------------------------------------
print("\n--- Exercise answers")
pa = qm.gaussian_packet(X, 1.0, 2.0, x0=-20.0)
pb = qm.gaussian_packet(X, 0.7, -1.0, x0=15.0)
lin = qm.free_evolve_fft(0.6 * pa + 0.8j * pb, DX, 7.0) - (0.6 * qm.free_evolve_fft(pa, DX, 7.0)
                                                         + 0.8j * qm.free_evolve_fft(pb, DX, 7.0))
e_lin = float(np.max(np.abs(lin)))
print(f"Sec 2.2.2: linearity of free_evolve_fft: max |U(a psi_a + b psi_b) - (a U psi_a + b U psi_b)| {lt(e_lin, 1e-13)} 1e-13")
CHECK(e_lin < 1e-13, "evolution is linear")
a_ho = math.sqrt(2 / math.sqrt(math.pi))
n_ho = integrate.quad(lambda s: (a_ho * s * math.exp(-s * s / 2)) ** 2, -np.inf, np.inf)[0]
print(f"Ex 2.1: A = sqrt(2/sqrt(pi)) = {a_ho:.7f}; norm {n_ho:.10f}")
CHECK_CLOSE(n_ho, 1.0, 1e-12, "Ex 2.1 normalization")
CHECK_CLOSE(a_ho, 1.0622519, 1e-7, "Ex 2.1 A")
pb12 = (math.erf(math.sqrt(2)) - math.erf(1 / math.sqrt(2))) / 2
print(f"Ex 2.2: P(1 < x < 2) = {pb12:.7f}")
CHECK_CLOSE(pb12, integrate.quad(rho_packet, 1, 2, epsabs=1e-14)[0], 1e-12, "Ex 2.2 by quadrature")
CHECK_CLOSE(pb12, 0.1359051, 1e-7, "Ex 2.2 value")
cos_a = (0.75 - 0.5) / left12
print(f"Ex 2.5: cos alpha = 3 pi/16 = {cos_a:.6f}, alpha = {math.acos(cos_a):.3f}; largest P_left = {0.5 + left12:.4f}")
CHECK_CLOSE(cos_a, 3 * math.pi / 16, 1e-14, "Ex 2.5 cos alpha")
CHECK_CLOSE(math.acos(cos_a), 0.941, 5e-4, "Ex 2.5 alpha")
CHECK_CLOSE(0.5 + left12, 0.9244, 5e-5, "Ex 2.5 max P_left")
m_n = sc.physical_constants["neutron mass"][0]
p_n = math.sqrt(2 * m_n * 0.025 * qm.EV)
lam_n = float(qm.de_broglie_wavelength(0.025, mass=m_n))
print(f"Ex 2.8: neutron, 0.025 eV: p = {p_n:.3e} kg m/s, lambda = {lam_n * 1e9:.4f} nm,"
      f" group velocity {p_n / m_n:.0f} m/s, phase velocity {p_n / (2 * m_n):.0f} m/s")
CHECK_CLOSE(lam_n, sc.h / p_n, 1e-12, "Ex 2.8 lambda = h/p")
CHECK_CLOSE(lam_n * 1e9, 0.1809, 5e-4, "Ex 2.8 lambda 0.1809 nm")
CHECK_CLOSE(p_n / m_n, 2187, 1e-3, "Ex 2.8 v = 2187 m/s")
CHECK_CLOSE(p_n / (2 * m_n), 1093, 1e-3, "Ex 2.8 phase velocity 1093 m/s")
CHECK_CLOSE(p_n, 3.66e-24, 2e-3, "Ex 2.8 p")
print(f"Ex 2.11: fringe spacing for k0 = 2: pi/2 = {math.pi / 2:.4f}")
print(f"Ex 2.13: x12 = {x12:.6f} L, omega = {om:.4f} hbar/(m L^2)")
CHECK_CLOSE(integrate.quad(lambda s: s * float(box_phi(1, s) * box_phi(2, s)), 0, 1)[0], x12, 1e-12, "Ex 2.13 x12")
om13 = 4 * math.pi**2
x13 = integrate.quad(lambda s: s * float(box_phi(1, s) * box_phi(3, s)), 0, 1)[0]
print(f"Ex 2.15: omega_31 = 4 pi^2 = {om13:.4f}; |x13| {lt(abs(x13), 1e-14)} 1e-14")
CHECK(abs(x13) < 1e-14, "Ex 2.15 x13 = 0")
CHECK_CLOSE(om13, (9 - 1) * math.pi**2 / 2, 1e-12, "Ex 2.15 omega")
print(f"Ex 2.17: t = 20: <x> = {K0 * 20:.1f}, sigma = sqrt(101) = {float(qm.gaussian_width(20.0, SIGMA0)):.6f}")
psi20 = qm.free_evolve_fft(PSI0, DX, 20.0)
_, m20, w20 = qm.position_moments(psi20, X)
CHECK_CLOSE(m20, 40.0, 1e-6, "Ex 2.17 <x>(20), FFT (tails start to wrap)")
CHECK_CLOSE(w20, math.sqrt(101), 1e-6, "Ex 2.17 sigma(20), FFT")
CHECK_CLOSE(float(qm.gaussian_width(20.0, SIGMA0)), 10.049876, 1e-6, "Ex 2.17 sigma(20) closed form")
t_e = 2 * math.sqrt(3) * qm.M_E * (1e-9) ** 2 / qm.HBAR
t_dust = 2 * math.sqrt(3) * 1e-9 * (1e-6) ** 2 / qm.HBAR
year = 365.25 * 86400
print(f"Ex 2.19: doubling time: electron, 1 nm: {t_e * 1e15:.1f} fs; 1 microgram, 1 um: {t_dust / year:.3e} years")
CHECK_CLOSE(t_e * 1e15, 29.92, 0.01, "Ex 2.19 electron")
CHECK_CLOSE(t_dust / year, 1.04e6, 0.01, "Ex 2.19 grain")
CHECK_CLOSE(t_dust, 3.3e13, 0.01, "Ex 2.19 grain in seconds")
CHECK_CLOSE(float(qm.gaussian_width(t_e, 1e-9, mass=qm.M_E, hbar=qm.HBAR)) / 1e-9, 2.0, 1e-12, "Ex 2.19 doubling")
res = optimize.minimize_scalar(lambda s_: float(qm.gaussian_width(10.0, s_)), bounds=(0.1, 10), method="bounded",
                               options={"xatol": 1e-10})
print(f"Ex 2.20: model units, t = 10: best sigma0 = {res.x:.6f} = sqrt(5), sigma(10) = {res.fun:.6f} = sqrt(10)")
CHECK_CLOSE(res.x, math.sqrt(5), 1e-6, "best sigma0 = sqrt(t/2)")
CHECK_CLOSE(res.fun, math.sqrt(10), 1e-10, "smallest sigma(t) = sqrt t")
s_best = math.sqrt(qm.HBAR * 1e-6 / (2 * qm.M_E))
print(f"Ex 2.20: electron, t = 1 us: best sigma0 = {s_best * 1e6:.3f} um, sigma(t) = {math.sqrt(2) * s_best * 1e6:.3f} um")
CHECK_CLOSE(float(qm.gaussian_width(1e-6, s_best, mass=qm.M_E, hbar=qm.HBAR)), math.sqrt(qm.HBAR * 1e-6 / qm.M_E), 1e-12,
            "Ex 2.20 sigma = sqrt(hbar t/m)")
conv = qm.free_gaussian_exact(X, -5.0, SIGMA0, K0, x0=10.0)
w_start = qm.position_moments(conv, X)[2]
w_focus = qm.position_moments(qm.free_evolve_fft(conv, DX, 5.0), X)[2]
print(f"Ex 2.21: converging packet: Delta x = {w_start:.6f} at the start, {w_focus:.6f} after t = 5")
CHECK_CLOSE(w_start, math.sqrt(1 + 6.25), 1e-10, "Ex 2.21 start width")
CHECK_CLOSE(w_focus, 1.0, 1e-10, "Ex 2.21 focus")
h_max = math.sqrt(6e-3) / K0
h_pk = math.sqrt(1e-3 / (K0**2 / 6 + 1 / (8 * SIGMA0**2)))
h_root = optimize.brentq(lambda hh: math.sin(K0 * hh) / (K0 * hh) * math.exp(-hh**2 / (8 * SIGMA0**2)) - (1 - 1e-3),
                         1e-3, 0.1, xtol=1e-14)
print(f"Ex 2.25: plane wave h < {h_max:.4f}; sigma0 = 1 packet h < {h_pk:.4f} (exact root {h_root:.4f})")
CHECK_CLOSE(h_max, 0.0387, 1e-4, "Ex 2.25 h_max")
CHECK_CLOSE(h_pk, 0.0355, 5e-5, "Ex 2.25 packet h_max")
CHECK_CLOSE(h_pk, h_root, 1e-4, "Ex 2.25 small-h formula vs root")
print(f"Ex 2.26: Nyquist wave number pi/dx = {math.pi / DX:.4f}")
CHECK_CLOSE(math.pi / DX, N * math.pi / L, 1e-12, "Ex 2.26 pi/dx")
alias = qm.momentum_spread_fft(qm.gaussian_packet(X, SIGMA0, 70.0), X)[0]
print(f"Ex 2.26: k0 = 70 sampled on the grid has <p> = {alias:.2f} (70 - 2 pi/dx = {70 - 2 * math.pi / DX:.2f})")
CHECK_CLOSE(alias, 70 - 2 * math.pi / DX, 1e-6, "Ex 2.26 aliasing")
CHECK_CLOSE(70 - 2 * math.pi / DX, -58.68, 5e-5, "Ex 2.26 -58.68")

tau_mm = 2 * qm.M_E * (1e-3) ** 2 / qm.HBAR
print(f"Sec 2.3.2: electron tau for sigma0 = 1 mm: {tau_mm * 1e3:.2f} ms (hbar/m = {qm.HBAR / qm.M_E:.3e} m^2/s)")
CHECK_CLOSE(tau_mm * 1e3, 17.0, 0.02, "Sec 2.3.2 tau about 17 ms per mm^2")
CHECK_CLOSE(qm.HBAR / qm.M_E, 1.16e-4, 0.005, "Sec 2.3.2 hbar/m")

sys.exit(book_finish(2))
