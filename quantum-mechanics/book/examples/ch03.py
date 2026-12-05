"""ch03.py - worked examples of Chapter 3, "Observables, Operators and Uncertainty".

Every number quoted in book/03-uncertainty.md is printed here and checked
against an independent value: a closed form, a second method, or a known
constant. Units: hbar = m = 1 (model units) unless an example says otherwise;
x in length units, p in hbar/length. Example 3.32 uses SI units and
Examples 3.33 and the Gabor exercise use seconds and hertz.

Run: make -C quantum-mechanics book-check CH=3
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qm

from scipy import constants as sc, integrate


# ---------------------------------------------------------------------------
# Helpers the module does not have.
# ---------------------------------------------------------------------------
def spectral_derivative(f, dx):
    """d/dx by FFT on a periodic grid (exact for band-limited periodic f)."""
    k = 2 * np.pi * np.fft.fftfreq(len(f), dx)
    return np.fft.ifft(1j * k * np.fft.fft(f))


def bound(x):
    """Print a round-off-sized number as a bound (1e-12 at the finest), so the
    output does not depend on the platform's floating-point details."""
    for e in (-12, -11, -10, -9, -8, -7, -6):
        if x < 10.0**e:
            return f"< 1e{e}"
    return f"{x:.2e}"


def box_state(n_pts, level=1, length=1.0):
    """Infinite-well state `level` as the eigenvector of fd_hamiltonian on
    [0, L], normalized so sum |psi|^2 h = 1. Returns (x, h, psi, energy)."""
    x, h = qm.grid(n_pts, length, centered=False)
    e, v = qm.eigenstates(qm.fd_hamiltonian(np.zeros(n_pts), h), k=level, h=h)
    psi = v[:, level - 1]
    if psi[np.argmax(np.abs(psi))] < 0:
        psi = -psi
    return x, h, psi, e[level - 1]


def box_phi2(p):
    """|phi_1(p)|^2 of the L = 1 box ground state sqrt(2) sin(pi x) (hbar = 1):
    4 pi cos^2(p/2) / (pi^2 - p^2)^2, with its limit 1/(4 pi) at p = +-pi."""
    p = np.asarray(p, dtype=float)
    out = np.empty_like(p)
    near = np.abs(np.abs(p) - math.pi) < 1e-6
    out[near] = 1 / (4 * math.pi)
    q = p[~near]
    out[~near] = 4 * math.pi * np.cos(q / 2) ** 2 / (math.pi**2 - q**2) ** 2
    return out


PI = math.pi
SIG0, K0 = 1.0, 2.0                       # the Gaussian of Chapter 2
XG, DXG, _ = qm.fft_periodic_grid(4096, 200.0)
PSI_G = qm.gaussian_packet(XG, SIG0, K0)


# ===========================================================================
# 3.1 Observables are Hermitian operators
# ===========================================================================
example("3.1", "Operators acting on the Gaussian of Chapter 2")
norm, xm, sx = qm.position_moments(PSI_G, XG)
dpsi = spectral_derivative(PSI_G, DXG)
pmean_c = np.sum(np.conj(PSI_G) * (-1j) * dpsi) * DXG
print(f"sigma0 = 1, k0 = 2 on 4096 points, L = 200 (hbar = 1)")
print(f"norm = {norm:.10f}   <x> = {abs(xm):.10f}   Delta x = {sx:.10f}")
print(f"<p> = integral psi* (-i hbar psi') dx = {pmean_c.real:.10f} {'+' if pmean_c.imag >= 0 else '-'} "
      f"{bound(abs(pmean_c.imag))} i")
CHECK_CLOSE(norm, 1.0, 1e-12, "Gaussian normalized")
CHECK(abs(xm) < 1e-12, "<x> = 0")
CHECK_CLOSE(sx, SIG0, 1e-12, "Delta x = sigma0")
CHECK_CLOSE(pmean_c.real, K0, 1e-12, "<p> = hbar k0")
CHECK(abs(pmean_c.imag) < 1e-12, "<p> is real")

example("3.2", "The momentum matrix is Hermitian; d/dx alone is not")
n, hh = 199, 0.1
P = qm.fd_momentum_matrix(n, hh)
D = (np.eye(n, k=1) - np.eye(n, k=-1)) / (2 * hh)          # d/dx, central difference
rng = np.random.default_rng(7)
f = rng.normal(size=n) + 1j * rng.normal(size=n)
g = rng.normal(size=n) + 1j * rng.normal(size=n)
herm_p = abs(np.vdot(f, P @ g) - np.vdot(P @ f, g))
herm_d = abs(np.vdot(f, D @ g) + np.vdot(D @ f, g))
ff = f / np.linalg.norm(f)
ep, ed = qm.expectation(P, ff), qm.expectation(D, ff)
print(f"n = 199, h = 0.1, two seeded random complex vectors f, g")
print(f"max |P - P^dagger| = {np.max(np.abs(P - qm.dagger(P))):.1f}")
print(f"|<f|P g> - <P f|g>| {bound(herm_p)}     |<f|D g> + <D f|g>| {bound(herm_d)}")
print(f"<f|P|f> = {ep.real:+.6f} {'+' if ep.imag >= 0 else '-'} {bound(abs(ep.imag))} i   (real)")
print(f"<f|D|f> = {bound(abs(ed.real))} {'+' if ed.imag >= 0 else '-'} {abs(ed.imag):.6f} i   (imaginary)")
CHECK(np.max(np.abs(P - qm.dagger(P))) == 0.0, "P = P^dagger exactly")
CHECK(herm_p < 1e-12 and herm_d < 1e-12, "Hermitian / anti-Hermitian identities")
CHECK(abs(ep.imag) < 1e-13 and abs(ed.real) < 1e-13, "<P> real, <D> imaginary")
CHECK_CLOSE(ed.imag, ep.real, 1e-12, "<D> = i<P>/hbar")

example("3.3", "Eigenvalues of a Hermitian matrix are real")
A = qm.random_hermitian(6, seed=1)
lam, vec = np.linalg.eig(A)                     # the general solver: reality is not imposed
vec = vec / np.linalg.norm(vec, axis=0)
gram = qm.dagger(vec) @ vec
G = np.random.default_rng(1).normal(size=(6, 6)) + 1j * np.random.default_rng(2).normal(size=(6, 6))
lam_g = np.linalg.eigvals(G)
print("random_hermitian(6, seed=1), eigenvalues by the general solver np.linalg.eig:")
print("  " + "  ".join(f"{v.real:+.4f}" for v in sorted(lam, key=lambda z: z.real)))
print(f"  max |Im lambda| {bound(np.max(np.abs(lam.imag)))}"
      f"   max |<v_i|v_j>| (i != j) {bound(np.max(np.abs(gram - np.diag(np.diag(gram)))))}")
print(f"a non-Hermitian random matrix: max |Im lambda| = {np.max(np.abs(lam_g.imag)):.4f}")
lam_h = np.linalg.eigvalsh(A)
CHECK(np.max(np.abs(lam.imag)) < 1e-12, "Hermitian eigenvalues are real")
CHECK(np.max(np.abs(np.sort(lam.real) - lam_h)) < 1e-12, "eig agrees with eigvalsh")
CHECK(np.max(np.abs(gram - np.eye(6))) < 1e-12, "eigenvectors orthonormal")
CHECK(np.max(np.abs(lam_g.imag)) > 0.5, "non-Hermitian matrix has complex eigenvalues")
CHECK_CLOSE(np.sum(lam_h), np.trace(A).real, 1e-12, "sum of eigenvalues = trace")

# --- 3.1.2 measurement postulate: the parabola state in the box --------------
NB = 399
XB, HB = qm.grid(NB, 1.0, centered=False)
EB, VB = qm.eigenstates(qm.fd_hamiltonian(np.zeros(NB), HB), h=HB)
VB = VB * np.sign(VB[1, :])                     # every mode starts upward
PAR = math.sqrt(30) * XB * (1 - XB)
CB = VB.T @ PAR * HB                            # c_n = <phi_n|psi>
PROB = CB**2

example("3.4", "Energy probabilities of the parabola state")
print("psi = sqrt(30) x (1 - x) in the box [0, 1]; grid n = 399 (hbar = m = 1)")
print("  n   |c_n|^2 (grid)   960/(n^6 pi^6) or 0   E_n (grid)   n^2 pi^2/2")
for k in range(1, 6):
    exact = 960 / (k**6 * PI**6) if k % 2 else 0.0
    print(f"  {k}   {PROB[k - 1]:.8f}       {exact:.8f}          {EB[k - 1]:9.5f}    {k * k * PI * PI / 2:9.5f}")
    CHECK(abs(PROB[k - 1] - exact) < 1e-10, "|c_%d|^2 vs closed form", k)
print(f"sum of all 399 |c_n|^2 = {np.sum(PROB):.8f}")
CHECK_CLOSE(np.sum(PROB), 1.0, 1e-9, "probabilities add to 1")
CHECK_CLOSE(PROB[0], 960 / PI**6, 1e-9, "|c_1|^2 = 960/pi^6")

example("3.5", "The mean energy two ways")
Hfd = qm.fd_hamiltonian(np.zeros(NB), HB)
mean_spec = float(np.sum(EB * PROB))
mean_op = float(PAR @ Hfd @ PAR * HB)
h2_grid = float(np.sum(EB**2 * PROB))
partial = {N: sum(960 / (k**6 * PI**6) * (k * k * PI * PI / 2) ** 2 for k in range(1, N + 1, 2))
           for N in (1, 3, 11, 101, 1001)}
print(f"sum E_n |c_n|^2 = {mean_spec:.8f}   <psi|H psi> = {mean_op:.8f}   exact 5 (grid: 5 - 5h^2 = {5 - 5 * HB**2:.8f})")
print(f"E_1 = pi^2/2 = {PI * PI / 2:.8f}, below <H>")
print("<H^2> = sum E_n^2 |c_n|^2 from the closed-form c_n, odd n <= N:")
print("  " + "   ".join(f"N = {N}: {v:.4f}" for N, v in partial.items()))
print(f"exact <H^2> = (1/4) integral |psi''|^2 dx = 30,  Delta H = sqrt(30 - 25) = {math.sqrt(5):.8f}")
CHECK_CLOSE(mean_spec, mean_op, 1e-9, "spectral sum = <psi|H psi>")
CHECK_CLOSE(mean_op, 5 - 5 * HB**2, 1e-10, "grid <H> = 5 - 5 h^2 (trapezoid sum of 30 x(1-x))")
CHECK_CLOSE(mean_op, 5.0, 1e-4, "<H> -> 5")
CHECK_CLOSE(partial[1001], 30 - 120 / (PI**2 * 1001), 1e-5, "partial sums -> 30 like 120/(pi^2 N)")
CHECK_CLOSE(30 - 240 / PI**2 * sum(1 / k**2 for k in range(1, 200001, 2)), 0.0, 1e-3,
            "sum over odd n of 1/n^2 = pi^2/8")
CHECK(partial[1] < partial[3] < partial[11] < partial[101] < 30, "partial sums rise to 30")

example("3.6", "Simulated energy measurements")
rng = np.random.default_rng(2026)
draws = rng.choice(NB, size=100000, p=PROB / PROB.sum())
energies = EB[draws]
frac1 = float(np.mean(draws == 0))
smean, sstd = float(energies.mean()), float(energies.std())
counts = {k: int(np.sum(draws == k - 1)) for k in (1, 3, 5, 7)}
print("100000 copies, seed 2026: outcome counts " + ", ".join(f"E_{k}: {c}" for k, c in counts.items()))
print(f"fraction E_1 = {frac1:.5f} (prediction {960 / PI**6:.5f})")
print(f"sample mean = {smean:.4f} (prediction 5)   sample spread = {sstd:.4f} (prediction {math.sqrt(5):.4f})")
same = []
for k in np.unique(draws):                    # after outcome E_k the state is phi_k
    c_again = VB.T @ VB[:, k] * HB            # amplitudes of a second measurement
    same.append(c_again[k] ** 2)
print(f"second measurement right after the first: P(same E_n) = {min(same):.10f} for every outcome seen")
CHECK(min(same) > 1 - 1e-10, "collapse: repeated measurement gives the same value")
se_frac = math.sqrt(960 / PI**6 * (1 - 960 / PI**6) / 100000)
CHECK(abs(frac1 - 960 / PI**6) < 4 * se_frac, "fraction of E_1 within 4 standard errors")
CHECK(abs(smean - mean_op) < 4 * math.sqrt(5 / 100000), "sample mean within 4 standard errors")
var_g = h2_grid - mean_op**2
mu4 = float(np.sum(PROB * (EB - mean_op) ** 4))
CHECK(abs(sstd**2 - var_g) < 3 * math.sqrt((mu4 - var_g**2) / 100000),
      "sample variance within 3 standard errors (mu4 is huge: heavy tail)")
CHECK(sum(counts.values()) == np.sum(np.isin(draws, [0, 2, 4, 6])), "counts")
# Numbers quoted in the text: one standard error of the mean, the tail's share.
CHECK_CLOSE(math.sqrt(5 / 100000), 0.00707, 1e-5, "standard error sqrt(5/N) = 0.007")
CHECK(abs(smean - 5) < math.sqrt(5 / 100000), "sample mean within one standard error of 5")
var_tail = sum(960 / (k**6 * PI**6) * (k * k * PI * PI / 2 - 5) ** 2 for k in range(9, 200001, 2))
p_tail = sum(960 / (k**6 * PI**6) for k in range(9, 200001, 2))
CHECK_CLOSE(var_tail / 5, 0.30, 0.01, "levels n >= 9 carry 30% of the variance")
CHECK_CLOSE(p_tail * 1e6, 2.8, 0.1, "their probability is about three parts per million")
CHECK_CLOSE(960 / PI**6 * 100, 99.856, 1e-3, "99.856%")
CHECK_CLOSE(960 / (3**6 * PI**6) * 100, 0.137, 1e-3, "0.137%")

# ===========================================================================
# 3.2 Momentum and momentum space
# ===========================================================================
example("3.7", "Momentum of a plane wave, continuum and lattice")
for hh in (0.1, 0.01):
    nn = 199
    xs = hh * np.arange(1, nn + 1)
    wave = np.exp(1j * K0 * xs)
    Pw = qm.fd_momentum_matrix(nn, hh) @ wave
    ratio = Pw[1:-1] / wave[1:-1]             # interior rows
    print(f"h = {hh:<5}: (P psi)_j/psi_j = {ratio.real.mean():.8f} (all interior j),"
          f" sin(kh)/h = {math.sin(K0 * hh) / hh:.8f}, 1 - ratio/k = {1 - ratio.real.mean() / K0:.2e}")
    CHECK(np.ptp(ratio.real) < 1e-12 and np.max(np.abs(ratio.imag)) < 1e-12, "plane wave is an interior eigenvector")
    CHECK_CLOSE(ratio.real.mean(), math.sin(K0 * hh) / hh, 1e-12, "lattice momentum sin(kh)/h")
    CHECK_CLOSE(1 - ratio.real.mean() / K0, (K0 * hh) ** 2 / 6, 0.02 * (K0 * hh) ** 2 / 6 + 1e-9,
                "relative error ~ (kh)^2/6")
dpw = spectral_derivative(np.exp(1j * 2 * PI * 64 / 200 * XG), DXG) / np.exp(1j * 2 * PI * 64 / 200 * XG)
print(f"continuum (FFT derivative), k = 2 pi 64/200 = {2 * PI * 64 / 200:.8f}: -i psi'/psi = "
      f"{(-1j * dpw).real.mean():.8f}")
CHECK_CLOSE((-1j * dpw).real.mean(), 2 * PI * 64 / 200, 1e-12, "FFT derivative exact on a grid wave")

example("3.8", "The boundary term in <f|p g> - <p f|g>")
def bracket(f, df, g, dg):
    """<f|p g> - <p f|g> on [0, 1] by quadrature, hbar = 1 (real f, g)."""
    a = integrate.quad(lambda x: f(x) * dg(x), 0, 1)[0] * (-1j)       # <f|p g>
    b = integrate.quad(lambda x: df(x) * g(x), 0, 1)[0] * (+1j)       # <p f|g> = (-i f')* g
    return a, b
a, b = bracket(lambda x: x, lambda x: 1.0, lambda x: x * x, lambda x: 2 * x)
print(f"f = x, g = x^2:         <f|p g> = {a.imag:+.6f} i   <p f|g> = {b.imag:+.6f} i"
      f"   difference = {(a - b).imag:+.6f} i   (-i hbar [f* g]_0^1 = -1 i)")
CHECK_CLOSE((a - b).imag, -1.0, 1e-12, "boundary term -i")
CHECK_CLOSE(a.imag, -2 / 3, 1e-12, "<x|p x^2> = -2i/3")
a2, b2 = bracket(lambda x: x * (1 - x), lambda x: 1 - 2 * x,
                 lambda x: x * x * (1 - x), lambda x: 2 * x - 3 * x * x)
print(f"f = x(1-x), g = x^2(1-x): <f|p g> = {a2.imag:+.6f} i   <p f|g> = {b2.imag:+.6f} i"
      f"   difference = {abs((a2 - b2).imag):.6f} i")
CHECK(abs((a2 - b2).imag) < 1e-12, "no boundary term when f, g vanish at the walls")
CHECK_CLOSE(a2.imag, -1 / 60, 1e-12, "<f|p g> = -i/60")

example("3.9", "Kinetic energy of the Gaussian three ways")
pm_fft, sp_fft = qm.momentum_spread_fft(PSI_G, XG)
p2_fft = pm_fft**2 + sp_fft**2
p2_grad = float(np.sum(np.abs(dpsi) ** 2) * DXG)
p2_closed = K0**2 + 1 / (4 * SIG0**2)
print(f"<p^2> from momentum_spread_fft: <p>^2 + Delta p^2 = {p2_fft:.10f}")
print(f"<p^2> = hbar^2 integral |psi'|^2 dx:               {p2_grad:.10f}")
print(f"closed form hbar^2 (k0^2 + 1/(4 sigma0^2)):         {p2_closed:.10f}")
print(f"<T> = <p^2>/(2m) = {p2_closed / 2:.4f}: {K0**2 / 2:.4f} from the motion, {1 / (8 * SIG0**2):.4f} from the confinement")
CHECK_CLOSE(p2_fft, p2_closed, 1e-10, "FFT <p^2>")
CHECK_CLOSE(p2_grad, p2_closed, 1e-10, "gradient <p^2>")

# --- 3.2.2 momentum space ------------------------------------------------------
example("3.10", "The Gaussian in momentum space")
pg, phig = qm.momentum_distribution(PSI_G, XG)
sig_p = 1 / (2 * SIG0)
phi_exact = (2 * PI * sig_p**2) ** -0.25 * np.exp(-(pg - K0) ** 2 / (4 * sig_p**2))
err = float(np.max(np.abs(np.abs(phig) - phi_exact)))
dp = pg[1] - pg[0]
print(f"|phi(p)| by FFT vs (2 pi sigma_p^2)^(-1/4) exp(-(p - k0)^2/(4 sigma_p^2)): max error {bound(err)}")
print(f"sum |phi|^2 Delta p = {np.sum(np.abs(phig) ** 2) * dp:.10f}")
print(f"<p> = {pm_fft:.8f}   Delta p = {sp_fft:.8f}   hbar/(2 sigma0) = {sig_p:.8f}")
print(f"Delta x Delta p = {sx * sp_fft:.8f}")
CHECK(err < 1e-12, "FFT amplitude = closed form")
CHECK_CLOSE(sp_fft, sig_p, 1e-10, "Delta p = hbar/(2 sigma0)")
CHECK_CLOSE(pm_fft, K0, 1e-10, "<p> = hbar k0")
CHECK_CLOSE(sx * sp_fft, 0.5, 1e-10, "product 1/2")

example("3.11", "The momentum grid of the FFT")
for pad in (1, 8):
    pp, ph = qm.momentum_distribution(PSI_G, XG, pad=pad)
    m, s = qm.momentum_spread_fft(PSI_G, XG, pad=pad)
    print(f"pad = {pad}: {len(pp)} momenta, spacing {pp[1] - pp[0]:.10f} = 2 pi hbar/({pad} x 200),"
          f" from {pp[0]:.6f} to {pp[-1]:.6f};  Delta p = {s:.10f}")
    CHECK_CLOSE(pp[1] - pp[0], 2 * PI / (pad * 200), 1e-12, "momentum spacing 2 pi/(pad L)")
    CHECK_CLOSE(-pp[0], PI / DXG, 1e-12, "Nyquist momentum pi hbar/dx")
    CHECK_CLOSE(s, 0.5, 1e-10, "Delta p independent of padding for the Gaussian")
print(f"dx = {DXG:.9f}, Nyquist momentum pi hbar/dx = {PI / DXG:.6f};"
      f" |phi| there is exp(-(p_max - k0)^2) ~ 1e{-(PI / DXG - K0) ** 2 / math.log(10):.0f} of its peak")

example("3.12", "Position from momentum space, and the grid-origin phase")
psi3 = qm.gaussian_packet(XG, SIG0, K0, x0=3.0)
p8, phi8 = qm.momentum_distribution(psi3, XG, pad=8)
raw = np.fft.fft(np.concatenate([psi3, np.zeros(7 * len(psi3))])) * DXG / math.sqrt(2 * PI)
raw = raw[np.argsort(np.fft.fftfreq(len(raw), DXG))]
raw /= math.sqrt(np.sum(np.abs(raw) ** 2) * (p8[1] - p8[0]))
def x_from_phi(p, phi):
    """<x> = i hbar integral phi* dphi/dp dp = -hbar integral |phi|^2 dtheta/dp dp."""
    w = np.abs(phi) ** 2
    theta = np.unwrap(np.angle(phi))
    keep = w > 1e-30 * w.max()
    dth = np.gradient(theta, p[1] - p[0])
    return float(-np.sum((w * dth)[keep]) * (p[1] - p[0]))
xa, xr = x_from_phi(p8, phi8), x_from_phi(p8, raw)
print(f"Gaussian centred at x0 = 3 on the grid [-100, 100), pad = 8")
print(f"<x> = i hbar integral phi* dphi/dp dp: with the origin phase {xa:.6f};"
      f" without it {xr:.6f} (3 minus the first grid point, -100)")
CHECK_CLOSE(xa, 3.0, 1e-6, "<x> from momentum space")
CHECK_CLOSE(xr, 3.0 - XG[0], 1e-6, "raw FFT measures x from the first grid point")
CHECK_CLOSE(qm.position_moments(psi3, XG)[1], xa, 1e-6, "agrees with position space")

# --- 3.2.3 the box ground state ---------------------------------------------
X1, H1, PSI1, E1 = box_state(399)
example("3.13", "Position spread of the box ground state")
x2_closed = 1 / 3 - 1 / (2 * PI**2)
dx_closed = math.sqrt(1 / 12 - 1 / (2 * PI**2))
_, xm1, sx1 = qm.position_moments(PSI1, X1)
x2_grid = float(np.sum(X1**2 * PSI1**2) * H1)
print(f"closed form: <x> = 0.5 L, <x^2> = L^2 (1/3 - 1/(2 pi^2)) = {x2_closed:.8f} L^2, Delta x = {dx_closed:.8f} L")
print(f"grid n = 399: <x> = {xm1:.8f}, <x^2> = {x2_grid:.8f}, Delta x = {sx1:.8f}")
print(f"uniform density on [0, L] for comparison: Delta x = L/sqrt(12) = {1 / math.sqrt(12):.8f} L")
CHECK_CLOSE(xm1, 0.5, 1e-12, "<x> = L/2")
CHECK_CLOSE(x2_grid, x2_closed, 1e-8, "<x^2>")
CHECK_CLOSE(sx1, dx_closed, 1e-8, "Delta x")
CHECK_CLOSE(integrate.quad(lambda x: x * x * 2 * math.sin(PI * x) ** 2, 0, 1)[0], x2_closed, 1e-12,
            "<x^2> by quadrature")

example("3.14", "The momentum density of the box ground state")
pb, phib = qm.momentum_distribution(PSI1, X1, pad=16)
wb = np.abs(phib) ** 2
print("   p       |phi|^2 (FFT, n = 399, pad 16)   4 pi cos^2(p/2)/(pi^2 - p^2)^2")
for target in (0.0, PI, 2 * PI, 3 * PI, 20.0, 60.0):
    i = int(np.argmin(np.abs(pb - target)))
    exact = float(box_phi2(np.array([pb[i]]))[0])
    print(f"  {pb[i]:7.4f}     {wb[i]:.6e}                   {exact:.6e}")
    CHECK(abs(wb[i] - exact) < 2e-3 * max(exact, 1e-6) + 2e-9, "FFT density vs closed form at p = %.3f", pb[i])
p2_quad = 2 * integrate.quad(lambda p: p * p * box_phi2(np.array([p]))[0], 0, 4000, limit=4000)[0] \
    + 2 * 2 * PI / 4000
print(f"<p^2> = integral p^2 |phi|^2 dp = {p2_quad:.6f}   (pi hbar/L)^2 = {PI**2:.6f}")
CHECK_CLOSE(p2_quad, PI**2, 1e-5, "<p^2> = pi^2")
print("partial <p^4>: integral_{-P}^{P} p^4 |phi|^2 dp / P")
row = []
for Pc in (100.0, 400.0, 1600.0):
    val = 2 * integrate.quad(lambda p: p**4 * box_phi2(np.array([p]))[0], 0, Pc, limit=4000)[0]
    row.append(val / Pc)
print("  " + "   ".join(f"P = {Pc:.0f}: {v:.4f}" for Pc, v in zip((100, 400, 1600), row))
      + f"   -> 4 pi = {4 * PI:.4f}: grows without bound")
CHECK_CLOSE(row[-1], 4 * PI, 0.01, "<p^4> partial integral grows like 4 pi P")
CHECK_CLOSE(4 / PI**3, 0.1290, 1e-4, "|phi(0)|^2 = 4/pi^3")
i60 = int(np.argmin(np.abs(pb - 60.0)))
CHECK_CLOSE((wb[i60] / box_phi2(np.array([pb[i60]]))[0] - 1) * 100, 0.37, 0.005, "0.37% at p = 60")
CHECK_CLOSE((1 - dx_closed * math.sqrt(12)) * 100, 37.4, 0.1, "ground state 37% narrower than uniform")

# ===========================================================================
# 3.3 Commutators and the uncertainty principle
# ===========================================================================
ft = qm.gaussian_packet(XG, 1.0) .real             # a real test function
Dx = lambda u: spectral_derivative(u, DXG)
pop = lambda u: -1j * Dx(u)

example("3.15", "[x, p] applied to a test function")
lhs = XG * pop(ft) - pop(XG * ft)
err_c = float(np.max(np.abs(lhs - 1j * ft)))
print(f"f = real Gaussian, sigma = 1; spectral derivative on 4096 points, L = 200")
print(f"max |(x p - p x) f - i hbar f| {bound(err_c)}   (max |f| = {np.max(np.abs(ft)):.6f})")
print(f"x p f alone: max {np.max(np.abs(XG * pop(ft))):.6f};  p x f alone: max {np.max(np.abs(pop(XG * ft))):.6f}")
CHECK(err_c < 1e-10, "[x, p] f = i hbar f")

example("3.16", "Commutator algebra: [x, p^2] and [p, V]")
p2f = pop(pop(ft))
e1 = float(np.max(np.abs(XG * p2f - pop(pop(XG * ft)) - 2j * pop(ft))))
V = XG**2 / 2
e2 = float(np.max(np.abs(pop(V * ft) - V * pop(ft) - (-1j) * XG * ft)))
Vc = np.cos(XG)
e3 = float(np.max(np.abs(pop(Vc * ft) - Vc * pop(ft) - (-1j) * (-np.sin(XG)) * ft)))
print(f"max |[x, p^2] f - 2 i hbar p f|        {bound(e1)}")
print(f"max |[p, x^2/2] f - (-i hbar x) f|     {bound(e2)}")
print(f"max |[p, cos x] f - (i hbar sin x) f|   {bound(e3)}")
CHECK(e1 < 1e-9 and e2 < 1e-9 and e3 < 1e-9, "commutator identities")

example("3.17", "Ehrenfest's theorem on a grid")
ne, Le = 399, 20.0
xe, he = qm.grid(ne, Le)
He = qm.fd_hamiltonian(xe**2 / 2, he)
pe = qm.fd_momentum_matrix(ne, he)
psie = qm.gaussian_packet(xe, 1.0, k0=0.5, x0=1.0) * math.sqrt(he)
psie /= np.linalg.norm(psie)
dt = 1e-3
plus, minus = qm.evolve(He, psie, dt), qm.evolve(He, psie, -dt)
Xe = np.diag(xe)
dxdt = (qm.expectation(Xe, plus) - qm.expectation(Xe, minus)).real / (2 * dt)
dpdt = (qm.expectation(pe, plus) - qm.expectation(pe, minus)).real / (2 * dt)
mean_p = qm.expectation(pe, psie).real
xH = qm.expectation(qm.commutator(Xe, He), psie) / 1j
pH = qm.expectation(qm.commutator(pe, np.diag(xe**2 / 2)), psie) / 1j
mean_x = qm.expectation(Xe, psie).real
print(f"V = x^2/2 on 399 points, L = 20; packet x0 = 1, k0 = 0.5 (hbar = m = 1)")
print(f"d<x>/dt (from evolve, dt = 1e-3) = {dxdt:.6f}   <[x, H]>/(i hbar) = {xH.real:.6f}   <p> = {mean_p:.6f}")
print(f"d<p>/dt (from evolve)            = {dpdt:.6f}   <[p, V]>/(i hbar) = {pH.real:.6f}   -<V'> = -<x> = {-mean_x:.6f}")
CHECK_CLOSE(xH.real, mean_p, 1e-12, "[X, T_fd] = i P exactly on the lattice")
CHECK_CLOSE(dxdt, mean_p, 1e-6, "d<x>/dt = <p>/m")
CHECK_CLOSE(dpdt, pH.real, 1e-5, "d<p>/dt = <[p,V]>/(i hbar)")
CHECK_CLOSE(pH.real, -mean_x * math.cos(0.5 * he) * math.exp(-he**2 / 8), 1e-8,
            "<[P,V]>/(i hbar) = -<x> cos(k0 h) exp(-h^2/8) on the lattice")
CHECK_CLOSE(mean_x, 1.0, 1e-8, "<x> = x0")
CHECK_CLOSE(mean_p, math.sin(0.5 * he) / he * math.exp(-he**2 / 8), 1e-8, "lattice <p>")

example("3.18", "Commuting and non-commuting observables")
A5 = qm.random_hermitian(5, seed=2)
B5 = A5 @ A5 - 2 * A5
_, U5 = np.linalg.eigh(A5)
Bd = qm.dagger(U5) @ B5 @ U5
off = float(np.linalg.norm(Bd - np.diag(np.diag(Bd))))
print(f"A = random_hermitian(5, seed=2), B = A^2 - 2A: ||[A, B]|| {bound(np.linalg.norm(qm.commutator(A5, B5)))}")
print(f"B in the eigenbasis of A: off-diagonal norm {bound(off)} (diagonal)")
Xg = np.diag(qm.grid(199, 20.0)[0]).astype(complex)
Pg = qm.fd_momentum_matrix(199, 0.1)
_, UP = np.linalg.eigh(Pg)
Xd = qm.dagger(UP) @ Xg @ UP
frac_x = float(np.linalg.norm(np.diag(np.diag(Xd))) ** 2 / np.linalg.norm(Xd) ** 2)
print(f"X, P on the n = 199 grid: ||[X, P]|| = {np.linalg.norm(qm.commutator(Xg, Pg)):.6f};"
      f" diagonal of P in the X basis = {np.max(np.abs(np.diag(Pg))):.1f}")
print(f"share of ||X||^2 on the diagonal in the eigenbasis of P: {frac_x:.6f}")
CHECK(np.linalg.norm(qm.commutator(A5, B5)) < 1e-12 and off < 1e-12, "commuting -> common eigenbasis")
CHECK(np.max(np.abs(np.diag(Pg))) == 0.0, "position eigenstates have <P> = 0")
CHECK(frac_x < 0.2, "X far from diagonal in P's eigenbasis")
CHECK_CLOSE(np.linalg.norm(qm.commutator(Xg, Pg)), math.sqrt(2 * 198 * 0.25), 1e-12,
            "||[X,P]||_F = sqrt(2 (n-1)) / 2")

# --- 3.3.2 Robertson ----------------------------------------------------------
A8 = qm.random_hermitian(8, seed=4)
B8 = qm.random_hermitian(8, seed=6)
r = np.random.default_rng(5)
s8 = r.normal(size=8) + 1j * r.normal(size=8)
s8 /= np.linalg.norm(s8)
fa = (A8 - qm.expectation(A8, s8).real * np.eye(8)) @ s8
gb = (B8 - qm.expectation(B8, s8).real * np.eye(8)) @ s8

example("3.19", "A variance is a squared length")
print(f"A = random_hermitian(8, seed=4), state seeded 5")
print(f"operator_spread(A) = {qm.operator_spread(A8, s8):.8f}   ||(A - <A>) psi|| = {np.linalg.norm(fa):.8f}")
print(f"<A> = {qm.expectation(A8, s8).real:+.8f}; an eigenvector of A has spread "
      f"{bound(qm.operator_spread(A8, np.linalg.eigh(A8)[1][:, 0]))}")
CHECK_CLOSE(qm.operator_spread(A8, s8), np.linalg.norm(fa), 1e-12, "Delta A = ||f||")
CHECK(qm.operator_spread(A8, np.linalg.eigh(A8)[1][:, 0]) < 1e-7, "eigenvector has zero spread")

example("3.20", "Robertson's chain of inequalities, number by number")
fg = np.vdot(fa, gb)
c8 = qm.expectation(qm.commutator(A8, B8), s8)
vals = [np.vdot(fa, fa).real * np.vdot(gb, gb).real, abs(fg) ** 2, fg.imag**2, abs(c8) ** 2 / 4]
print(f"Delta A^2 Delta B^2 = {vals[0]:.8f}")
print(f"|<f|g>|^2           = {vals[1]:.8f}   (Cauchy-Schwarz)")
print(f"(Im <f|g>)^2        = {vals[2]:.8f}   (drop the real part)")
print(f"|<[A, B]>|^2/4      = {vals[3]:.8f}   (equal to the line above)")
print(f"<[A, B]> = ({bound(abs(c8.real))}) {'+' if c8.imag >= 0 else '-'} {abs(c8.imag):.8f} i;"
      f"  Delta A Delta B = {math.sqrt(vals[0]):.8f} >= {qm.robertson_bound(A8, B8, s8):.8f}")
CHECK(vals[0] >= vals[1] >= vals[2], "chain holds")
CHECK_CLOSE(vals[2], vals[3], 1e-12, "(Im<f|g>)^2 = |<[A,B]>|^2/4")
CHECK(abs(c8.real) < 1e-12, "<[A,B]> purely imaginary")

example("3.21", "Who reaches the bound: Gaussian, sech and box")
num = pop(PSI_G) - K0 * PSI_G
den = (XG - 0.0) * PSI_G
mask = np.abs(PSI_G) > 1e-6
mask = mask & (np.abs(XG) > 1e-3)
lam_ratio = num[mask] / den[mask]
print(f"Gaussian: (p - <p>)psi / ((x - <x>)psi) = {lam_ratio.imag.mean():.8f} i at every x;"
      f" i hbar/(2 sigma0^2) = 0.5 i")
CHECK_CLOSE(lam_ratio.imag.mean(), 0.5, 1e-9, "lambda = hbar/(2 sigma0^2)")
CHECK(np.ptp(lam_ratio.imag) < 1e-8 and np.max(np.abs(lam_ratio.real)) < 1e-8, "g = i lambda f")
sech = 1 / np.cosh(XG) / math.sqrt(2)
_, _, sxs = qm.position_moments(sech, XG)
_, sps = qm.momentum_spread_fft(sech, XG)
print("   state              Delta x      Delta p      product    closed form")
print(f"   Gaussian            {sx:.8f}   {sp_fft:.8f}   {sx * sp_fft:.8f}   1/2")
print(f"   sech(x)/sqrt(2)     {sxs:.8f}   {sps:.8f}   {sxs * sps:.8f}   pi/6 = {PI / 6:.8f}")
print(f"   box ground state    {sx1:.8f}   {qm.momentum_spread_fd(PSI1, H1)[1]:.8f}   "
      f"{sx1 * qm.momentum_spread_fd(PSI1, H1)[1]:.8f}   sqrt(pi^2/12 - 1/2) = {math.sqrt(PI**2 / 12 - 0.5):.8f}")
CHECK_CLOSE(sxs, PI / math.sqrt(12), 1e-10, "sech Delta x = pi/sqrt(12)")
CHECK_CLOSE(sps, 1 / math.sqrt(3), 1e-10, "sech Delta p = 1/sqrt(3)")
CHECK_CLOSE(sxs * sps, PI / 6, 1e-10, "sech product pi/6")
CHECK_CLOSE((PI / 3 - 1) * 100, 4.7, 0.05, "sech 4.7% above the bound")

# --- 3.3.3 product in time and in the box --------------------------------------
example("3.22", "The spreading Gaussian and its chirp")
print("   t     Delta x      Delta p      product      sqrt(1+(t/2)^2)/2   cov(x,p)     Dx^2 Dp^2 - cov^2")
for t in (0.0, 2.0, 5.0):
    pt = qm.free_evolve_fft(PSI_G, DXG, t)
    _, xt, sxt = qm.position_moments(pt, XG)
    pmt, spt = qm.momentum_spread_fft(pt, XG)
    cov = float(np.real(np.sum(np.conj(pt) * (XG - xt) * (pop(pt) - pmt * pt)) * DXG))
    print(f"  {t:3.0f}   {sxt:.8f}   {spt:.8f}   {sxt * spt:.8f}   {math.sqrt(1 + (t / 2) ** 2) / 2:.8f}"
          f"          {round(cov, 6) + 0.0:+.6f}     {sxt**2 * spt**2 - cov**2:.8f}")
    CHECK_CLOSE(sxt * spt, math.sqrt(1 + (t / 2) ** 2) / 2, 1e-10, "product vs closed form")
    CHECK_CLOSE(spt, 0.5, 1e-10, "Delta p constant")
    CHECK_CLOSE(cov, t / 4, 1e-9, "covariance = hbar t/(4 m sigma0^2) ... = t Delta p^2/m")
    CHECK_CLOSE(sxt**2 * spt**2 - cov**2, 0.25, 1e-9, "Schrodinger-Robertson equality")
    CHECK_CLOSE(sxt, float(qm.gaussian_width(t, SIG0)), 1e-10, "Delta x = sigma(t)")

example("3.23", "The box ground state is not a minimum-uncertainty state")
want = math.sqrt(PI**2 / 12 - 0.5)
sp1 = qm.momentum_spread_fd(PSI1, H1)[1]
print(f"closed form: Delta x = {dx_closed:.8f} L, Delta p = pi hbar/L = {PI:.8f} hbar/L")
print(f"product = hbar sqrt(pi^2/12 - 1/2) = {want:.8f} hbar, {(want / 0.5 - 1) * 100:.1f}% above hbar/2")
print(f"grid n = 399 (momentum_spread_fd): Delta p = {sp1:.8f}, product = {sx1 * sp1:.8f}")
CHECK_CLOSE(sx1 * sp1, want, 2e-6, "grid product")
CHECK_CLOSE((want / 0.5 - 1) * 100, 13.57, 0.01, "13.6% above")
CHECK(sx1 * sp1 > 0.5, "above the bound")

example("3.24", "Uncertainty products of the excited box states")
xb5, hb5 = qm.grid(399, 1.0, centered=False)
_, vb5 = qm.eigenstates(qm.fd_hamiltonian(np.zeros(399), hb5), k=5, h=hb5)
print("  n   Delta x (grid)   Delta x closed   Delta p (grid)   product (grid)   hbar sqrt(n^2 pi^2/12 - 1/2)")
for k in range(1, 6):
    _, _, sxk = qm.position_moments(vb5[:, k - 1], xb5)
    _, spk = qm.momentum_spread_fd(vb5[:, k - 1], hb5)
    dxk = math.sqrt(1 / 12 - 1 / (2 * k * k * PI**2))
    prod_k = math.sqrt(k * k * PI**2 / 12 - 0.5)
    print(f"  {k}   {sxk:.8f}       {dxk:.8f}       {spk:.6f}         {sxk * spk:.6f}         {prod_k:.6f}")
    CHECK_CLOSE(sxk, dxk, 1e-8, "Delta x_n")
    CHECK_CLOSE(sxk * spk, prod_k, 2e-5 * k, "product_n")
CHECK_CLOSE(1 / math.sqrt(12), 0.28867513, 1e-8, "uniform limit L/sqrt(12)")

# ===========================================================================
# 3.4 Uncertainty on a computer
# ===========================================================================
example("3.25", "The finite-difference <p^2> is the lattice kinetic energy")
p2_fd = qm.momentum_spread_fd(PSI1, H1)[1] ** 2
T_fd = float(PSI1 @ qm.fd_hamiltonian(np.zeros(399), H1) @ PSI1 * H1)
lat = 4 / H1**2 * math.sin(PI * H1 / 2) ** 2
print(f"n = 399, h = 1/400: <p^2>_FD = {p2_fd:.8f}   2m psi^T T_fd psi h = {2 * T_fd:.8f}")
print(f"2 E_1(h) = (4/h^2) sin^2(pi h/2) = {lat:.8f}   pi^2 = {PI**2:.8f}")
print(f"relative error {p2_fd / PI**2 - 1:.4e}   leading term -(pi h)^2/12 = {-(PI * H1) ** 2 / 12:.4e}")
CHECK_CLOSE(p2_fd, 2 * T_fd, 1e-12, "FD <p^2> = 2m <T_fd>")
CHECK_CLOSE(p2_fd, lat, 1e-12, "FD <p^2> = lattice eigenvalue")
CHECK_CLOSE(p2_fd / PI**2 - 1, -(PI * H1) ** 2 / 12, 1e-9, "relative error -(pi h)^2/12")

example("3.26", "Two estimates of Delta p, two orders of convergence")
print("     n      h        Delta x      product (FD p)   error     product (FFT p)  error")
errs_fd, errs_fft = [], []
for npts in (99, 199, 399):
    xb_, hb_, ps_, _ = box_state(npts)
    _, _, sxb = qm.position_moments(ps_, xb_)
    _, spfd = qm.momentum_spread_fd(ps_, hb_)
    _, spff = qm.momentum_spread_fft(ps_, xb_, pad=8)
    errs_fd.append(sxb * spfd - want)
    errs_fft.append(sxb * spff - want)
    print(f"  {npts:4d}  {hb_:.5f}  {sxb:.8f}   {sxb * spfd:.8f}   {errs_fd[-1]:+.2e}   "
          f"{sxb * spff:.8f}   {errs_fft[-1]:+.2e}")
r_fd, r_fft = errs_fd[1] / errs_fd[2], errs_fft[1] / errs_fft[2]
print(f"  error ratio when h halves: FD {r_fd:.3f} (second order), FFT {r_fft:.3f} (first order)")
CHECK_CLOSE(errs_fd[2] + want, want, 2e-6, "FD product at n = 399")
CHECK_CLOSE(r_fd, 4.0, 0.01, "FD ratio 4")
CHECK_CLOSE(r_fft, 2.0, 0.05, "FFT ratio 2")
CHECK(all(e < 0 for e in errs_fd) and all(e > 0 for e in errs_fft), "FD below, FFT above")
CHECK(250 < errs_fft[2] / abs(errs_fd[2]) < 300, "FFT error nearly 300 times the FD error at h = 1/400")
# FD error predicted from the lattice: product * (sqrt(1 - (pi h)^2/12) - 1) ~ -want (pi h)^2/24
CHECK_CLOSE(errs_fd[2], -want * (PI * 0.0025) ** 2 / 24, 0.01 * abs(errs_fd[2]), "FD error -(pi h)^2/24 relative")

example("3.27", "Why the corner costs an order: coherent aliasing")
coef = PI**2 / 3 * (4 * math.log(2) - 1)
print(f"prediction: <p^2>_FFT - pi^2 = (pi^2/3)(4 ln 2 - 1) h = {coef:.7f} h")
print("     n       h          (<p^2>_FFT - pi^2)/h    |Phi|^2/|phi|^2 at p = pi hbar/h")
for npts in (99, 399, 1599):
    xb_, hb_, ps_, _ = box_state(npts)
    _, spff = qm.momentum_spread_fft(ps_, xb_, pad=8)
    pz, phz = qm.momentum_distribution(ps_, xb_, pad=8)
    edge = float(np.abs(phz[0]) ** 2 / box_phi2(np.array([pz[0]]))[0])
    print(f"  {npts:5d}   {hb_:.6f}     {(spff**2 - PI**2) / hb_:.7f}              {edge:.4f}")
    CHECK(abs(pz[0] + PI / hb_) < 1e-9, "first FFT momentum is -pi/h")
    if npts == 1599:
        CHECK_CLOSE((spff**2 - PI**2) / hb_, coef, 1e-5, "aliasing coefficient")
        CHECK_CLOSE(edge, PI**4 / 16, 2e-3, "zone-edge enhancement pi^4/16")
I_num = 2 * integrate.quad(lambda u: (u * u / math.sin(u) ** 4 - 1 / u**2) if u > 0.05
                           else 2 / 3 + 11 * u * u / 45 + 62 * u**4 / 945, 0, PI / 2, limit=400)[0]
print(f"pi^4/16 = {PI**4 / 16:.4f};  check of the integral: pi I - 4 = {PI * I_num - 4:.7f}")
CHECK_CLOSE(PI * I_num - 4, coef, 1e-8, "integral identity")
CHECK_CLOSE(coef / (2 * PI**2), 0.295, 1e-3, "relative Delta p error 0.295 h")
CHECK_CLOSE(want * coef / (2 * PI**2), 0.168, 1e-3, "product error 0.168 h")
CHECK_CLOSE(errs_fft[2], want * coef / (2 * PI**2) * 0.0025, 0.01 * errs_fft[2], "0.168 h at h = 1/400")

# --- 3.4.2 [X, P] on a grid ------------------------------------------------------
xg, h = qm.grid(199, 20.0)
xm_ = np.diag(xg).astype(complex)
pm_ = qm.fd_momentum_matrix(199, h)
comm = qm.commutator(xm_, pm_)

example("3.28", "The trace of a commutator vanishes")
tr = complex(np.trace(comm))
rngt = np.random.default_rng(11)
Ar = rngt.normal(size=(50, 50)) + 1j * rngt.normal(size=(50, 50))
Br = rngt.normal(size=(50, 50)) + 1j * rngt.normal(size=(50, 50))
print(f"n = 199, L = 20, h = 0.1: Tr[X, P] = {abs(tr):.1f} (an identity i hbar 1 would give 199i)")
print(f"two random complex 50 x 50 matrices: |Tr[A, B]| {bound(abs(np.trace(qm.commutator(Ar, Br))))},"
      f" while |Tr AB| = {abs(np.trace(Ar @ Br)):.4f}")
CHECK(abs(tr) < 1e-10, "Tr[X,P] = 0")
CHECK(abs(np.trace(qm.commutator(Ar, Br))) < 1e-10, "Tr[A,B] = 0")

example("3.29", "What [X, P] is on the lattice")
S = np.eye(199, k=1)
pred_c = 0.5j * (S + S.T)
psi_g = qm.gaussian_packet(xg, 1.0, K0) * math.sqrt(h)
psi_g /= np.linalg.norm(psi_g)
c_g = qm.expectation(comm, psi_g)
pred = math.cos(K0 * h) * math.exp(-h**2 / 8)
_, vtop = qm.eigenstates(qm.fd_hamiltonian(np.zeros(199), h))
c_top = qm.expectation(comm, vtop[:, -1].astype(complex))
mode_err = max(abs(qm.expectation(comm, vtop[:, i].astype(complex)).imag - math.cos((i + 1) * PI / 200))
               for i in range(199))
print(f"max |[X, P] - (i hbar/2)(S + S^dagger)| {bound(np.max(np.abs(comm - pred_c)))}")
print(f"Gaussian, k0 = 2: <[X, P]>/(i hbar) = {c_g.imag:.8f}  (<cos kh> = cos(k0 h) exp(-h^2/8) = {pred:.8f})")
print(f"highest lattice mode: <[X, P]>/(i hbar) = {c_top.imag:.8f}  (cos(199 pi/200) = {math.cos(199 * PI / 200):.8f})")
print(f"all 199 sine modes: max |<[X, P]>/(i hbar) - cos(m pi/200)| {bound(mode_err)}")
CHECK(np.max(np.abs(comm - pred_c)) < 1e-12, "[X,P] = (i/2)(S + S^T)")
CHECK_CLOSE(c_g.imag, pred, 1e-10, "Gaussian <[X,P]>")
CHECK_CLOSE(c_top.imag, math.cos(199 * PI / 200), 1e-10, "top mode")
CHECK(mode_err < 1e-10, "every mode cos(m pi/(n+1))")

example("3.30", "Robertson's inequality holds on the grid anyway")
rng3 = np.random.default_rng(3)
ratios = []
for _ in range(500):
    v = rng3.normal(size=199) + 1j * rng3.normal(size=199)
    v /= np.linalg.norm(v)
    ratios.append(qm.operator_spread(xm_, v) * qm.operator_spread(pm_, v) / qm.robertson_bound(xm_, pm_, v))
gauss_ratio = qm.operator_spread(xm_, psi_g) * qm.operator_spread(pm_, psi_g) / qm.robertson_bound(xm_, pm_, psi_g)
print(f"Delta X Delta P / (|<[X, P]>|/2): min over 500 random states {min(ratios):.1f};"
      f" median {np.median(ratios):.0f}; lattice Gaussian {gauss_ratio:.6f}")
print(f"lattice Gaussian: Delta X = {qm.operator_spread(xm_, psi_g):.8f}, Delta P = {qm.operator_spread(pm_, psi_g):.8f},"
      f" bound = {qm.robertson_bound(xm_, pm_, psi_g):.8f}")
CHECK(min(ratios) >= 1.0, "Robertson for 500 random states")
CHECK_CLOSE(gauss_ratio, 1.0, 1e-3, "lattice Gaussian nearly saturates")
CHECK(gauss_ratio >= 1.0, "and is not below it")
CHECK_CLOSE((1 - qm.operator_spread(pm_, psi_g) / 0.5) * 100, 2.1, 0.1, "Delta P 2% below 0.5")
CHECK_CLOSE(gauss_ratio - 1, 2.6e-5, 0.1e-5, "within 3e-5 of the bound")

# --- 3.4.3 meaning ---------------------------------------------------------------
example("3.31", "Measuring x on half the copies and p on the other half")
rngm = np.random.default_rng(42)
print("   t   position half: std      momentum half: std     product    sqrt(1+(t/2)^2)/2")
for t in (0.0, 5.0):
    pt = qm.free_evolve_fft(PSI_G, DXG, t)
    rho = np.abs(pt) ** 2
    xs_ = rngm.choice(XG, size=20000, p=rho / rho.sum()) + rngm.uniform(-DXG / 2, DXG / 2, 20000)
    pp_, ph_ = qm.momentum_distribution(pt, XG, pad=4)
    w = np.abs(ph_) ** 2
    dpp = pp_[1] - pp_[0]
    ps_s = rngm.choice(pp_, size=20000, p=w / w.sum()) + rngm.uniform(-dpp / 2, dpp / 2, 20000)
    sxs_, sps_ = float(np.std(xs_)), float(np.std(ps_s))
    exact_t = math.sqrt(1 + (t / 2) ** 2) / 2
    print(f"  {t:3.0f}   {sxs_:.4f} (exact {float(qm.gaussian_width(t, 1.0)):.4f})   {sps_:.4f} (exact 0.5000)"
          f"       {sxs_ * sps_:.4f}     {exact_t:.4f}")
    CHECK(abs(sxs_ * sps_ / exact_t - 1) < 0.03, "sampled product within 3%% at t = %g", t)
CHECK_CLOSE(1 / math.sqrt(2 * 20000) * 100, 0.5, 0.01, "statistical error of a spread ~0.5%")

example("3.32", "Heisenberg's microscope, in numbers")
lam_m, eps = 1e-12, math.radians(30)
dx_m = lam_m / (2 * math.sin(eps))
dp_m = 2 * sc.h / lam_m * math.sin(eps)
print(f"gamma-ray photon lambda = 1 pm, half-angle 30 deg: resolution Delta x ~ lambda/(2 sin eps) = {dx_m:.3e} m")
print(f"recoil spread Delta p ~ 2 (h/lambda) sin eps = {dp_m:.4e} kg m/s")
print(f"product = {dx_m * dp_m:.4e} J s = h = {dx_m * dp_m / (sc.hbar / 2):.4f} x (hbar/2), for any lambda and eps")
CHECK_CLOSE(dx_m * dp_m, sc.h, 1e-12, "microscope product = h")
CHECK_CLOSE(dx_m * dp_m / (sc.hbar / 2), 4 * PI, 1e-12, "= 4 pi (hbar/2)")

example("3.33", "Gabor's limit: a Gaussian click and a rectangular window")
sig_t = 0.002
tt = np.linspace(-0.1, 0.1, 40001)
win = np.exp(-tt**2 / (4 * sig_t**2))
_, _, st_ = qm.position_moments(win, tt)
_, sw = qm.momentum_spread_fft(win, tt, hbar=1.0, pad=4)
df_ = sw / (2 * PI)
print(f"Gaussian click, sigma_t = 2 ms: Delta f = {df_:.6f} Hz = 1/(4 pi sigma_t);"
      f" Delta t Delta f = {st_ * df_:.7f} = 1/(4 pi)")
CHECK_CLOSE(st_, sig_t, 1e-9, "Delta t = sigma_t")
CHECK_CLOSE(df_, 1 / (4 * PI * sig_t), 1e-6, "Gabor Delta f")
CHECK_CLOSE(st_ * df_, 1 / (4 * PI), 1e-8, "Gabor product")
print("rectangular window |t| < 10 ms: Delta f grows with the sample rate fs (T = samples inside / fs):")
rect_df = []
for fs in (8000, 32000, 128000):
    nt = int(round(0.2 * fs))
    t_r = (np.arange(nt) - nt // 2) / fs
    rect = (np.abs(t_r) < 0.01).astype(float)
    _, st_r = qm.position_moments(rect, t_r)[1:]
    _, sw_r = qm.momentum_spread_fft(rect, t_r, hbar=1.0, pad=2)
    rect_df.append(sw_r / (2 * PI))
    t_len = rect.sum() / fs
    est = math.sqrt(math.log(2) * fs / (PI**2 * t_len))
    print(f"  fs = {fs:6d} Hz: Delta t = {st_r * 1e3:.4f} ms, Delta f = {sw_r / (2 * PI):7.2f} Hz,"
          f"  sqrt(ln 2 fs/(pi^2 T)) = {est:7.2f} Hz")
    CHECK_CLOSE(sw_r / (2 * PI), est, 1e-4, "rect Delta f vs coherent-aliasing formula")
    CHECK_CLOSE(st_r / (t_len / math.sqrt(12)), 1.0, 1e-3, "rect Delta t = T/sqrt(12)")
CHECK_CLOSE(rect_df[1] / rect_df[0], 2.0, 0.02, "Delta f doubles when the band quadruples")
CHECK_CLOSE(rect_df[2] / rect_df[1], 2.0, 0.02, "Delta f doubles again")


# ===========================================================================
print("\n--- Exercise answers")
# Ex 3.5: sum over odd n of 960/(n^6 pi^6) = 1
s6 = sum(960 / (k**6 * PI**6) for k in range(1, 2001, 2))
print(f"Ex 3.5: sum_odd 960/(n^6 pi^6) = {s6:.10f}; (63/64) zeta(6) 960/pi^6 with zeta(6) = pi^6/945")
CHECK_CLOSE(s6, 1.0, 1e-12, "Ex 3.5")
# Ex 3.6: (phi1 + phi2)/sqrt 2
e1_, e2_ = PI**2 / 2, 2 * PI**2
print(f"Ex 3.6: <H> = {(e1_ + e2_) / 2:.4f} = 5 pi^2/4, Delta H = {(e2_ - e1_) / 2:.4f} = 3 pi^2/4")
CHECK_CLOSE((e1_ + e2_) / 2, 12.337, 1e-4, "Ex 3.6 mean")
CHECK_CLOSE((e2_ - e1_) / 2, 7.4022, 1e-4, "Ex 3.6 spread")
# Ex 3.9: box kinetic energy
print(f"Ex 3.9: <T> = <p^2>/(2m) = pi^2/2 = {PI**2 / 2:.6f} = E_1")
CHECK_CLOSE(E1, PI**2 / 2, 1e-4, "Ex 3.9 grid E_1")
# Ex 3.11: Nyquist at h = 0.1 and aliasing of k0 = 40
print(f"Ex 3.11: pi/h = {PI / 0.1:.4f}; k0 = 40 appears at 40 - 2 pi/h = {40 - 2 * PI / 0.1:.4f}")
kk = 2 * PI * np.fft.fftfreq(4096, 0.1)
spec = np.abs(np.fft.fft(qm.gaussian_packet(0.1 * np.arange(4096) - 204.8, 1.0, 40.0)))
print(f"         FFT peak of the k0 = 40 packet on h = 0.1: k = {kk[np.argmax(spec)]:.4f}")
CHECK(abs(kk[np.argmax(spec)] - (40 - 2 * PI / 0.1)) < 2 * PI / 409.6, "Ex 3.11 aliasing")
# Ex 3.14 / 3.15 n/a numerically.  Ex 3.21: e^{-|x|}
xe_, dxe = np.linspace(-40, 40, 400001, retstep=True)
psi_e = np.exp(-np.abs(xe_))
_, _, sx_e = qm.position_moments(psi_e, xe_)
dpsi_e = np.diff(psi_e) / dxe
p2_e = float(np.sum(dpsi_e**2) * dxe / (np.sum(psi_e**2) * dxe))
print(f"Ex 3.21: psi = e^-|x|: Delta x = {sx_e:.6f} (1/sqrt 2), Delta p = {math.sqrt(p2_e):.6f} (1), "
      f"product {sx_e * math.sqrt(p2_e):.6f}")
CHECK_CLOSE(sx_e, 1 / math.sqrt(2), 1e-6, "Ex 3.21 Delta x")
CHECK_CLOSE(math.sqrt(p2_e), 1.0, 1e-5, "Ex 3.21 Delta p")
# Ex 3.22: n = 2 box product
want2 = math.sqrt(4 * PI**2 / 12 - 0.5)
_, h2_, ps2, _ = box_state(399, level=2)
x2b = qm.grid(399, 1.0, centered=False)[0]
prod2 = qm.position_moments(ps2, x2b)[2] * qm.momentum_spread_fd(ps2, h2_)[1]
print(f"Ex 3.22: n = 2: sqrt(4 pi^2/12 - 1/2) = {want2:.5f}; grid h = 1/400: {prod2:.5f}")
CHECK_CLOSE(want2, 1.67029, 1e-5, "Ex 3.22 closed")
CHECK_CLOSE(prod2, 1.67027, 1e-5, "Ex 3.22 grid")
# Ex 3.23: product reaches 1 at t = 2 sqrt 3
t1 = 2 * math.sqrt(3)
print(f"Ex 3.23: sqrt(1 + (t/2)^2)/2 = 1 at t = 2 sqrt 3 = {t1:.4f}; Delta x there = {float(qm.gaussian_width(t1, 1.0)):.4f}")
CHECK_CLOSE(math.sqrt(1 + (t1 / 2) ** 2) / 2, 1.0, 1e-12, "Ex 3.23")
CHECK_CLOSE(float(qm.gaussian_width(t1, 1.0)), 2.0, 1e-12, "Ex 3.23 width")
# Ex 3.25: FD error at n = 799 predicted
_, h799, ps799, _ = box_state(799)
x799 = qm.grid(799, 1.0, centered=False)[0]
e799 = qm.position_moments(ps799, x799)[2] * qm.momentum_spread_fd(ps799, h799)[1] - want
print(f"Ex 3.25: n = 799: FD product error {e799:+.3e} (prediction {errs_fd[2] / 4:+.3e})")
CHECK_CLOSE(e799, errs_fd[2] / 4, 0.01 * abs(e799), "Ex 3.25")
# Ex 3.26: Richardson on the FFT estimate
rich = 2 * (errs_fft[2] + want) - (errs_fft[1] + want)
print(f"Ex 3.26: Richardson 2 P(h/2) - P(h) from n = 199, 399: {rich:.8f} (error {rich - want:+.1e})")
CHECK(abs(rich - want) < 2e-6, "Ex 3.26 Richardson")
CHECK_CLOSE(abs(errs_fd[2]) / (rich - want), 4.9, 0.1, "Ex 3.26 five times better than FD")
# Ex 3.28: sine modes with n = 3
for m in (1, 2, 3):
    xs3, h3 = qm.grid(3, 1.0, centered=False)
    v3 = np.sin(m * PI * np.arange(1, 4) / 4).astype(complex)
    v3 /= np.linalg.norm(v3)
    c3 = qm.expectation(qm.commutator(np.diag(xs3).astype(complex), qm.fd_momentum_matrix(3, h3)), v3)
    CHECK_CLOSE(c3.imag, math.cos(m * PI / 4), 1e-12, "Ex 3.28 n = 3")
print(f"Ex 3.28: n = 3 modes: <[X,P]>/(i hbar) = cos(m pi/4) = {math.cos(PI / 4):.6f}, 0, {math.cos(3 * PI / 4):.6f}")
# Ex 3.29: truncated ladder operators
a6, _ = qm.ladder_operators(6)
cc = qm.commutator(a6, qm.dagger(a6))
print(f"Ex 3.29: N = 6 levels: diag [a, a^dagger] = {np.round(np.diag(cc).real, 6)}; trace {np.trace(cc).real:.1f}")
CHECK_CLOSE(np.diag(cc).real[-1], -5.0, 1e-12, "Ex 3.29 last entry -(N-1)")
CHECK(abs(np.trace(cc)) < 1e-12, "Ex 3.29 trace 0")
# Ex 3.31: Gabor with sigma_t = 10 ms
print(f"Ex 3.31: Delta f = 1/(4 pi 0.010 s) = {1 / (4 * PI * 0.010):.4f} Hz")
tt2 = np.linspace(-0.2, 0.2, 40001)
_, sw2 = qm.momentum_spread_fft(np.exp(-tt2**2 / (4 * 0.010**2)), tt2, hbar=1.0, pad=4)
CHECK_CLOSE(sw2 / (2 * PI), 1 / (4 * PI * 0.010), 1e-6, "Ex 3.31 FFT")
CHECK_CLOSE(1 / (4 * PI * 0.010), 7.9577, 1e-4, "Ex 3.31 value")
# Ex 3.33: 10 fs laser pulse at 800 nm
dfl = 1 / (4 * PI * 10e-15)
f0 = sc.c / 800e-9
print(f"Ex 3.33: sigma_t = 10 fs: Delta f >= {dfl:.4e} Hz; carrier c/800 nm = {f0:.4e} Hz; ratio {dfl / f0:.4f}")
CHECK_CLOSE(dfl, 7.9577e12, 1e-4, "Ex 3.33 Delta f")
CHECK_CLOSE(dfl / f0, 0.0212, 1e-3, "Ex 3.33 ratio")

sys.exit(book_finish(3))
