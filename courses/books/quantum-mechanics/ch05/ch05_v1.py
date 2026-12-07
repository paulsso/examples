"""Chapter 5 — The Harmonic Oscillator: the book's worked examples, self-checking.

Oscillator units ħ = m = ω = 1 throughout (lengths in √(ħ/mω), momenta in
√(ħmω), energies in ħω, times in 1/ω), except Examples 5.2 and 5.7, which
use SI constants from scipy.constants (CODATA 2022) through qm.py.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qm

from scipy import constants as sc
from scipy import special, stats


# --- helpers (the module has no spectral derivative or quadrature helpers) ---
def spectral_derivative(f, dx):
    """df/dx of a smooth function that vanishes at the ends of a periodic grid."""
    k = 2 * np.pi * np.fft.fftfreq(len(f), dx)
    return np.fft.ifft(1j * k * np.fft.fft(f))


def lower(f, dx, x):
    """a f = (x f + f′)/√2 in position space."""
    return (x * f + spectral_derivative(f, dx)) / math.sqrt(2)


def raise_(f, dx, x):
    """a† f = (x f − f′)/√2 in position space."""
    return (x * f - spectral_derivative(f, dx)) / math.sqrt(2)


def integral(f, dx):
    """Riemann sum on a uniform grid; spectrally accurate for smooth f that
    vanishes at both ends."""
    return complex(np.sum(f) * dx)


def pm6(v):
    """+.6f without a platform-dependent sign on round-off zeros."""
    return f"{round(float(v), 6) + 0.0:+.6f}"


def below(v, b):
    """Round-off-sized results are printed as a bound, not as digits."""
    return f"< {b:.0e}" if abs(v) < b else f"{v:.1e}"


def fmt_array(v, digits):
    return "[" + " ".join(f"{e:.{digits}f}" for e in v) + "]"


def fd_spread_after(psi0, h_matrix, x, t):
    """(⟨x⟩, Δx, Δp) of exp(−iHt) ψ0 on the grid."""
    psi = qm.evolve(h_matrix, psi0, t)
    _, mean, width = qm.position_moments(psi, x)
    _, dp = qm.momentum_spread_fft(psi, x)
    return mean, width, dp


# ============================================================================
# 5.1 From a parabola to a ladder
# ============================================================================

# --- Example 5.1 ------------------------------------------------------------
example("5.1", "The Lennard-Jones minimum is a parabola")
# V(r) = 4[(1/r)^12 − (1/r)^6] in units of ε and σ.
lj = lambda r: 4 * (r**-12 - r**-6)  # noqa: E731
r_min = 2 ** (1 / 6)
k_closed = 72 / 2 ** (1 / 3)
d = 1e-4
k_fd = (lj(r_min + d) - 2 * lj(r_min) + lj(r_min - d)) / d**2
print(f"r_min = 2^(1/6) sigma = {r_min:.7f} sigma,  V(r_min) = {lj(r_min):.7f} eps")
print(f"curvature k = V''(r_min): numerical {k_fd:.5f}, closed form 72/2^(1/3) = {k_closed:.5f} eps/sigma^2")
print("   u/sigma    V - V_min      k u^2/2      ratio")
ratios = {}
for u in (0.001, -0.001, 0.01, -0.01, 0.1, -0.1):
    dv = lj(r_min + u) - lj(r_min)
    harm = k_closed * u**2 / 2
    ratios[u] = dv / harm
    print(f"   {u:+.3f}    {dv:.8f}   {harm:.8f}   {dv / harm:.4f}")
CHECK_CLOSE(lj(r_min), -1.0, 1e-14, "LJ well depth is -eps at r = 2^(1/6) sigma")
CHECK_CLOSE(k_fd, k_closed, 1e-6, "finite-difference curvature equals 72/2^(1/3)")
CHECK_CLOSE(k_closed, 57.146438, 1e-7, "72/2^(1/3) = 57.146438")
CHECK(abs(ratios[0.001] - 1) < 0.01 and abs(ratios[-0.001] - 1) < 0.01, "0.1% displacement: harmonic to 1%")
CHECK(abs(ratios[0.01] - 1) < 0.07 and abs(ratios[-0.01] - 1) < 0.07, "1% displacement: harmonic to 7%")
CHECK(ratios[0.1] < 1 < ratios[-0.1], "anharmonic: softer outward, stiffer inward")
CHECK(ratios[0.1] < 0.75 and ratios[-0.1] > 1.4, "at 10% the parabola is off by tens of percent")

# --- Example 5.2 ------------------------------------------------------------
example("5.2", "Oscillator units for a trapped ion and a laboratory mass")
m_ion = 40 * sc.atomic_mass
w_ion = 2 * math.pi * 1e6
x0_ion = math.sqrt(qm.HBAR / (m_ion * w_ion))
e_ion = qm.HBAR * w_ion
print(f"ion, m = 40 u, omega = 2 pi x 1 MHz: x0 = {x0_ion * 1e9:.3f} nm, "
      f"hbar omega = {e_ion / qm.EV * 1e9:.4f} neV = k_B x {e_ion / qm.K_B * 1e6:.3f} uK")
m_lab, w_lab, amp = 1e-3, 2 * math.pi * 1.0, 1e-2
x0_lab = math.sqrt(qm.HBAR / (m_lab * w_lab))
n_lab = 0.5 * m_lab * w_lab**2 * amp**2 / (qm.HBAR * w_lab)
print(f"1 g at 1 Hz: x0 = {x0_lab:.3e} m; 1 cm amplitude is n = {n_lab:.2e} quanta")
CHECK_CLOSE(x0_ion, 15.90e-9, 1e-3, "ion x0 = 15.9 nm")
CHECK_CLOSE(e_ion / qm.K_B, 47.99e-6, 1e-3, "ion hbar omega / k_B = 48 uK")
CHECK_CLOSE(e_ion / qm.EV, qm.H_PLANCK * 1e6 / qm.EV, 1e-12, "hbar omega = h f")
CHECK_CLOSE(x0_lab, 1.296e-16, 1e-3, "1 g at 1 Hz: x0 = 1.3e-16 m")
CHECK_CLOSE(n_lab, 2.98e27, 1e-2, "1 cm amplitude is 3e27 quanta")

# --- Example 5.3 ------------------------------------------------------------
example("5.3", "Checking [a, a+] = 1 and H = a+a + 1/2 on a test function")
xs, dxs, _ = qm.fft_periodic_grid(512, 40.0)
f = (1 + xs + xs**2) * np.exp(-xs**2 / 3)
comm_f = lower(raise_(f, dxs, xs), dxs, xs) - raise_(lower(f, dxs, xs), dxs, xs)
h_f = -0.5 * spectral_derivative(spectral_derivative(f, dxs), dxs) + 0.5 * xs**2 * f
n_f = raise_(lower(f, dxs, xs), dxs, xs) + 0.5 * f
err_comm = float(np.max(np.abs(comm_f - f)))
err_h = float(np.max(np.abs(h_f - n_f)))
print("f(x) = (1 + x + x^2) exp(-x^2/3) on 512 points of [-20, 20)")
print(f"max |[a, a+] f - f| {below(err_comm, 1e-12)}")
print(f"max |(p^2 + x^2)/2 f - (a+a + 1/2) f| {below(err_h, 1e-12)}")
CHECK(err_comm < 1e-12, "[a, a+] f = f to round-off")
CHECK(err_h < 1e-12, "(p^2 + x^2)/2 = a+a + 1/2 on f")

# --- Example 5.4 ------------------------------------------------------------
example("5.4", "The ladder in position space")
print("  n   ||a psi_n||^2   ||a+ psi_n||^2   max|a+ psi_n - sqrt(n+1) psi_(n+1)|")
worst = 0.0
for n in range(5):
    psi_n = qm.hermite_function(n, xs)
    lo_n = lower(psi_n, dxs, xs)
    hi_n = raise_(psi_n, dxs, xs)
    nlo = integral(np.abs(lo_n) ** 2, dxs).real
    nhi = integral(np.abs(hi_n) ** 2, dxs).real
    dev = float(np.max(np.abs(hi_n - math.sqrt(n + 1) * qm.hermite_function(n + 1, xs))))
    dev_lo = float(np.max(np.abs(lo_n - math.sqrt(n) * qm.hermite_function(max(n - 1, 0), xs)))) if n else \
        float(np.max(np.abs(lo_n)))
    worst = max(worst, dev, dev_lo)
    print(f"  {n}   {nlo:.10f}    {nhi:.10f}     {below(dev, 1e-13)}")
    CHECK_CLOSE(nlo, n, 1e-12, f"||a psi_{n}||^2 = n")
    CHECK_CLOSE(nhi, n + 1, 1e-12, f"||a+ psi_{n}||^2 = n + 1")
CHECK(worst < 1e-12, "a psi_n = sqrt(n) psi_(n-1) and a+ psi_n = sqrt(n+1) psi_(n+1)")

# --- Example 5.5 ------------------------------------------------------------
example("5.5", "The ground state from a psi_0 = 0")
psi0 = math.pi ** -0.25 * np.exp(-xs**2 / 2)
resid = float(np.max(np.abs(xs * psi0 + spectral_derivative(psi0, dxs))))
norm0, mean0, dx0 = qm.position_moments(psi0, xs)
_, dp0 = qm.momentum_spread_fft(psi0, xs)
e0 = integral(np.conj(psi0) * (-0.5 * spectral_derivative(spectral_derivative(psi0, dxs), dxs)
                                + 0.5 * xs**2 * psi0), dxs).real
print(f"pi^(-1/4) = {math.pi ** -0.25:.8f};  max |(x + d/dx) psi_0| {below(resid, 1e-13)}")
print(f"norm = {norm0:.10f}  <x> {below(mean0, 1e-15)}  dx = {dx0:.8f}  dp = {dp0:.8f}  <H> = {e0:.10f}")
CHECK(resid < 1e-12, "(x + d/dx) psi_0 = 0")
CHECK_CLOSE(norm0, 1.0, 1e-12, "psi_0 normalized by pi^(-1/4)")
CHECK_CLOSE(dx0, 1 / math.sqrt(2), 1e-12, "dx = 1/sqrt 2")
CHECK_CLOSE(dp0, 1 / math.sqrt(2), 1e-12, "dp = 1/sqrt 2")
CHECK_CLOSE(e0, 0.5, 1e-12, "<H> = 1/2")
CHECK_CLOSE(np.max(np.abs(psi0 - qm.hermite_function(0, xs))), 0.0, 1e-15, "module psi_0 agrees")

# --- Example 5.6 ------------------------------------------------------------
example("5.6", "The uncertainty floor for Gaussians of every width")
print("  sigma    dx         dp         <H> on grid   (sigma^2 + 1/(4 sigma^2))/2")
energies = {}
for sig in (0.3, 0.5, 1 / math.sqrt(2), 1.0, 1.5):
    g = qm.gaussian_packet(xs, sig)
    _, _, sx = qm.position_moments(g, xs)
    _, sp = qm.momentum_spread_fft(g, xs)
    e_grid = (sx**2 + sp**2) / 2
    e_formula = (sig**2 + 1 / (4 * sig**2)) / 2
    energies[sig] = e_grid
    print(f"  {sig:.4f}  {sx:.6f}  {sp:.6f}   {e_grid:.6f}      {e_formula:.6f}")
    CHECK_CLOSE(e_grid, e_formula, 1e-10, f"<H> of Gaussian sigma={sig}")
    CHECK_CLOSE(sx * sp, 0.5, 1e-10, "every unchirped Gaussian has dx dp = 1/2")
CHECK(min(energies, key=energies.get) == 1 / math.sqrt(2), "minimum at sigma = 1/sqrt 2")
CHECK_CLOSE(min(energies.values()), 0.5, 1e-10, "minimum <H> = 1/2")

# --- Example 5.7 ------------------------------------------------------------
example("5.7", "Zero-point energy and isotopes")
ratio_md_mp = sc.physical_constants["deuteron-proton mass ratio"][0]
zpe_ratio = 1 / math.sqrt(ratio_md_mp)
print(f"m_d/m_p = {ratio_md_mp:.8f};  same spring: omega_D2/omega_H2 = ZPE_D2/ZPE_H2 = {zpe_ratio:.6f}")
print(f"D2 sits lower in the well by {1 - zpe_ratio:.4f} of the H2 zero-point energy")
CHECK_CLOSE(ratio_md_mp, qm.sc.physical_constants["deuteron mass"][0] / qm.M_P, 1e-9, "mass ratio")
CHECK_CLOSE(zpe_ratio, 1 / math.sqrt(2), 5e-4, "ZPE ratio close to 1/sqrt 2")
CHECK_CLOSE(zpe_ratio, 0.707282, 1e-6, "ZPE ratio 0.707282")


# ============================================================================
# 5.2 Hermite functions and the number-basis matrices
# ============================================================================

# --- Example 5.8 ------------------------------------------------------------
example("5.8", "The first Hermite functions")
herm = [np.polynomial.Polynomial([1.0]), np.polynomial.Polynomial([0.0, 2.0])]
for n in range(1, 5):
    herm.append(np.polynomial.Polynomial([0.0, 2.0]) * herm[n] - 2 * n * herm[n - 1])
xq = np.linspace(-6, 6, 2400)  # no grid point at x = 0
print("  n   H_n(x) coefficients (x^0 ... x^n)    psi_n(0)     nodes  turning point sqrt(2n+1)")
for n in range(5):
    coeffs = herm[n].coef
    psi_n = qm.hermite_function(n, xq)
    nodes = int(np.sum(np.sign(psi_n[1:]) * np.sign(psi_n[:-1]) < 0))
    val0 = float(qm.hermite_function(n, 0.0))
    closed = herm[n](0.0) / math.sqrt(2**n * math.factorial(n) * math.sqrt(math.pi))
    cs = " ".join(f"{c:+.0f}" for c in coeffs)
    print(f"  {n}   {cs:36s}  {pm6(val0)}    {nodes}     {math.sqrt(2 * n + 1):.6f}")
    CHECK(np.allclose(coeffs, special.hermite(n).coef[::-1]), "H_%d by recurrence = scipy", n)
    CHECK_CLOSE(val0, closed, 1e-14, f"psi_{n}(0) from H_n(0)")
    CHECK(nodes == n, "psi_%d has %d nodes", n, nodes)
pts = np.array([0.3, 1.2, 2.5])
closed5 = special.eval_hermite(5, pts) * np.exp(-pts**2 / 2) / math.sqrt(2**5 * 120 * math.sqrt(math.pi))
CHECK(np.max(np.abs(qm.hermite_function(5, pts) - closed5)) < 1e-13, "recurrence psi_5 = closed form")

# --- Example 5.9 ------------------------------------------------------------
example("5.9", "The closed form overflows, the recurrence does not")
n_big, xb = 200, 3.0
h_val = float(special.eval_hermite(n_big, xb))
fact = float(special.factorial(n_big))
naive = h_val * math.exp(-xb**2 / 2) / np.sqrt(2.0**n_big * fact * math.sqrt(math.pi))
rec = float(qm.hermite_function(n_big, xb))
log_psi = (math.log(abs(h_val)) - xb**2 / 2 - 0.5 * (n_big * math.log(2) + special.gammaln(n_big + 1)
                                                     + 0.5 * math.log(math.pi)))
via_logs = math.copysign(math.exp(log_psi), h_val)
print(f"n = {n_big}, x = {xb}: H_n(x) = {h_val:.4e}, n! = {fact}, closed form gives {naive}")
print(f"recurrence: psi_200(3) = {rec:+.8f};  closed form in logarithms: {via_logs:+.8f}")
xg2, hg2 = qm.grid(8000, 50.0)
p200 = qm.hermite_function(n_big, xg2)
norm200 = float(np.sum(p200**2) * hg2)
over = float(np.sum(p200 * qm.hermite_function(198, xg2)) * hg2)
lg = 0.5 * special.gammaln(n_big + 1) - n_big / 2 * math.log(2) - special.gammaln(n_big / 2 + 1) - 0.25 * math.log(math.pi)
psi0_closed = (-1) ** (n_big // 2) * math.exp(lg)
print(f"norm of psi_200 = {norm200:.10f}, <psi_198|psi_200> {below(over, 1e-13)}, psi_200(0) = {float(qm.hermite_function(n_big, 0.0)):+.8f}")
CHECK(math.isinf(fact), "200! overflows a double")
CHECK(naive == 0.0, "the naive closed form returns 0")
CHECK_CLOSE(rec, via_logs, 1e-9, "recurrence equals closed form evaluated in logarithms")
CHECK_CLOSE(norm200, 1.0, 1e-10, "psi_200 is normalized")
CHECK(abs(over) < 1e-10, "psi_200 orthogonal to psi_198")
CHECK_CLOSE(float(qm.hermite_function(n_big, 0.0)), psi0_closed, 1e-10, "psi_200(0) from H_200(0) = (-1)^100 200!/100!")
CHECK(not math.isfinite(float(special.factorial(171))) and math.isfinite(float(special.factorial(170))),
      "n! overflows first at n = 171")

# --- Example 5.10 -----------------------------------------------------------
example("5.10", "Orthonormality by quadrature")
xg, hg = qm.grid(2000, 30.0)
gram = np.array([[np.sum(qm.hermite_function(i, xg) * qm.hermite_function(j, xg)) * hg
                  for j in range(6)] for i in range(6)])
gdev = float(np.max(np.abs(gram - np.eye(6))))
print(f"Gram matrix of psi_0..psi_5 on 2000 points of [-15, 15]: max |G - I| {below(gdev, 1e-12)}")
CHECK(gdev < 1e-12, "psi_0..psi_5 orthonormal to 1e-12")

# --- Example 5.11 -----------------------------------------------------------
example("5.11", "psi_40 and the classical particle")
xg4, hg4 = qm.grid(20000, 40.0)
print("  n   A = sqrt(2n+1)  P(|x| < A/2) quantum  classical 1/3   P(|x| > A) quantum")
p_out = {}
for n in (0, 4, 40):
    amp_n = math.sqrt(2 * n + 1)
    rho = qm.hermite_function(n, xg4) ** 2
    p_in = float(np.sum(rho[np.abs(xg4) < amp_n / 2]) * hg4)
    p_out[n] = float(np.sum(rho[np.abs(xg4) > amp_n]) * hg4)
    print(f"  {n:2d}  {amp_n:.6f}       {p_in:.6f}             {1 / 3:.6f}       {p_out[n]:.6f}")
    if n == 40:
        CHECK(abs(p_in - 1 / 3) < 0.005, "psi_40: P(|x|<A/2) within 0.005 of classical 1/3")
CHECK_CLOSE(p_out[0], math.erfc(1.0), 1e-4, "ground state outside turning point: erfc(1)")
CHECK(p_out[40] < p_out[4] < p_out[0], "forbidden-region probability shrinks with n")
CHECK_CLOSE((2 / math.pi) * math.asin(0.5), 1 / 3, 1e-15, "classical P(|x|<A/2) = (2/pi) arcsin(1/2) = 1/3")

# --- Example 5.12 -----------------------------------------------------------
example("5.12", "x and p in the number basis")
x5, p5 = qm.oscillator_xp_matrices(5)
print("x (N = 5):")
for row in x5.real:
    print("   " + " ".join(f"{v:8.5f}" for v in row))
print("p/i (N = 5):")
for row in (p5 / 1j).real:
    print("   " + " ".join(f"{v:8.5f}" for v in row))
print("  n   <n-1|x|n> quadrature   sqrt(n/2)      <n-1|p|n> quadrature")
for n in range(1, 5):
    xe = integral(qm.hermite_function(n - 1, xs) * xs * qm.hermite_function(n, xs), dxs).real
    pe = integral(qm.hermite_function(n - 1, xs) * (-1j) * spectral_derivative(qm.hermite_function(n, xs), dxs), dxs)
    print(f"  {n}   {xe:.10f}         {math.sqrt(n / 2):.10f}   {pe.imag:+.10f}i")
    CHECK_CLOSE(xe, math.sqrt(n / 2), 1e-12, f"<{n - 1}|x|{n}> = sqrt(n/2)")
    CHECK_CLOSE(pe.imag, -math.sqrt(n / 2), 1e-12, f"<{n - 1}|p|{n}> = -i sqrt(n/2)")
    CHECK_CLOSE(x5[n - 1, n].real, math.sqrt(n / 2), 1e-15, "matrix entry")
CHECK(np.allclose(x5, x5.conj().T) and np.allclose(p5, p5.conj().T), "x and p Hermitian")

# --- Example 5.13 -----------------------------------------------------------
example("5.13", "Diagonal elements of x^2, x^4 and p^4")
x20, p20 = qm.oscillator_xp_matrices(20)
x2m, x4m, p4m = x20 @ x20, np.linalg.matrix_power(x20, 4), np.linalg.matrix_power(p20, 4)
print("  n   <x^2> matrix  quadrature   <x^4> matrix  quadrature   3(2n^2+2n+1)/4   <p^4> matrix")
for n in range(5):
    psi_n = qm.hermite_function(n, xs)
    q2 = integral(psi_n**2 * xs**2, dxs).real
    q4 = integral(psi_n**2 * xs**4, dxs).real
    exact4 = 3 * (2 * n * n + 2 * n + 1) / 4
    print(f"  {n}   {x2m[n, n].real:.8f}    {q2:.8f}   {x4m[n, n].real:.8f}   {q4:.8f}    {exact4:.8f}      {p4m[n, n].real:.8f}")
    CHECK_CLOSE(x2m[n, n].real, n + 0.5, 1e-12, "<x^2> = n + 1/2")
    CHECK_CLOSE(q2, n + 0.5, 1e-10, "<x^2> by quadrature")
    CHECK_CLOSE(x4m[n, n].real, exact4, 1e-12, "<x^4> = 3(2n^2+2n+1)/4")
    CHECK_CLOSE(q4, exact4, 1e-10, "<x^4> by quadrature")
    CHECK_CLOSE(p4m[n, n].real, exact4, 1e-12, "<p^4> = <x^4>")


# --- Example 5.14 -----------------------------------------------------------
example("5.14", "Truncation to N = 10")
n_lev = 10
a10, ad10 = qm.ladder_operators(n_lev)
comm10 = qm.commutator(a10, ad10)
diag10 = np.diag(comm10).real
x10, p10 = qm.oscillator_xp_matrices(n_lev)
h10 = (x10 @ x10 + p10 @ p10) / 2
hd10 = np.diag(h10).real
print(f"diag [a, a+]       = {fmt_array(diag10, 0)}")
print(f"Tr [a, a+]         = {abs(np.trace(comm10)) + 0.0:.1f}")
print(f"diag (x^2 + p^2)/2 = {fmt_array(hd10, 1)}")
print(f"largest off-diagonal |(x^2 + p^2)/2| {below(np.max(np.abs(h10 - np.diag(np.diag(h10)))), 1e-14)}")
CHECK(np.allclose(diag10[:-1], 1.0, atol=1e-14), "[a, a+] = 1 on levels 0..N-2")
CHECK_CLOSE(diag10[-1], -(n_lev - 1), 1e-12, "top entry -(N-1) = -9")
CHECK(abs(np.trace(comm10)) < 1e-12, "trace of a commutator is 0")
CHECK(np.max(np.abs(h10 - np.diag(np.diag(h10)))) < 1e-14, "(x^2+p^2)/2 diagonal")
CHECK(np.allclose(hd10[:-1], np.arange(n_lev - 1) + 0.5, atol=1e-13), "n + 1/2 below the top")
CHECK_CLOSE(hd10[-1], (n_lev - 1) / 2, 1e-12, "top level (N-1)/2 = 4.5")
CHECK(np.max(np.abs(a10 @ np.eye(n_lev)[:, 3] - math.sqrt(3) * np.eye(n_lev)[:, 2])) < 1e-15, "a exact: a|3> = sqrt3 |2>")

# --- Example 5.15 -----------------------------------------------------------
example("5.15", "Every finite commutator is traceless")
rng = np.random.default_rng(5)
A = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
B = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
tr_ab = np.trace(qm.commutator(A, B))
cxp = qm.commutator(x10, p10)
print(f"random 6x6 A, B: Tr AB = {np.trace(A @ B).real:+.6f}{np.trace(A @ B).imag:+.6f}i, "
      f"|Tr [A, B]| {below(abs(tr_ab), 1e-12)}")
print(f"truncated x, p (N = 10): diag [x, p]/i = {fmt_array(np.diag(cxp / 1j).real, 0)}")
print(f"Tr [x, p] = {abs(np.trace(cxp)) + 0.0:.1f}, while Tr(i 1) would be 10i")
CHECK(abs(tr_ab) < 1e-12, "Tr [A, B] = 0 for random matrices")
CHECK(abs(np.trace(A @ B)) > 1, "while Tr AB itself is not small")
CHECK(np.allclose(np.diag(cxp / 1j)[:-1], 1) and abs(np.diag(cxp / 1j)[-1] + 9) < 1e-12, "[x, p] = i diag(1..1, -9)")
CHECK(np.max(np.abs(cxp - np.diag(np.diag(cxp)))) < 1e-14, "[x, p] diagonal")

# --- Example 5.16 -----------------------------------------------------------
example("5.16", "Gauss-Hermite quadrature from the truncated x")
nodes, vecs = np.linalg.eigh(x10.real)
gh_x, gh_w = special.roots_hermite(n_lev)
weights = math.sqrt(math.pi) * vecs[0, :] ** 2
print(f"eigenvalues of x (N = 10): {fmt_array(nodes, 4)}")
print(f"largest {nodes[-1]:.7f};  max |eig - zeros of H_10| {below(np.max(np.abs(nodes - np.sort(gh_x))), 1e-12)}")
print(f"weights sqrt(pi) v_0^2: max |w - Gauss-Hermite w| {below(np.max(np.abs(weights - gh_w[np.argsort(gh_x)])), 1e-12)}")
q_x8 = float(np.sum(weights * nodes**8))
q_cos = float(np.sum(weights * np.cos(nodes)))
print(f"int x^8 e^(-x^2) dx: quadrature {q_x8:.10f}, exact 105 sqrt(pi)/16 = {105 * math.sqrt(math.pi) / 16:.10f}")
print(f"int cos x e^(-x^2) dx: quadrature {q_cos:.10f}, exact sqrt(pi) e^(-1/4) = {math.sqrt(math.pi) * math.exp(-0.25):.10f}")
CHECK(np.max(np.abs(nodes - np.sort(gh_x))) < 1e-12, "nodes = zeros of H_10")
CHECK_CLOSE(nodes[-1], 3.4361591, 1e-7, "largest node 3.4361591")
CHECK(np.max(np.abs(np.polynomial.hermite.hermval(nodes, [0] * 10 + [1]))) /
      np.max(np.abs(np.polynomial.hermite.hermval(nodes + 0.1, [0] * 10 + [1]))) < 1e-9, "H_10 vanishes at the nodes")
CHECK(np.max(np.abs(weights - gh_w[np.argsort(gh_x)])) < 1e-12, "Golub-Welsch weights")
CHECK_CLOSE(q_x8, 105 * math.sqrt(math.pi) / 16, 1e-12, "x^8 integrated exactly")
CHECK_CLOSE(q_cos, math.sqrt(math.pi) * math.exp(-0.25), 1e-9, "cos x integrated to 1e-9")


# ============================================================================
# 5.3 Coherent states
# ============================================================================

# --- Example 5.17 -----------------------------------------------------------
example("5.17", "A coherent state with alpha = 2")
alpha, n_c = 2.0, 60
c = qm.coherent_state(alpha, n_c)
nn = np.arange(n_c)
prob = np.abs(c) ** 2
mean_n = float(prob @ nn)
var_n = float(prob @ nn**2 - mean_n**2)
tail = float(stats.poisson.sf(n_c - 1, alpha**2))
a60, _ = qm.ladder_operators(n_c)
eig_res = float(np.max(np.abs(a60 @ c - alpha * c)[:-1]))
print(f"norm = {np.sum(prob):.12f}, neglected tail P(n >= 60) = {tail:.1e}")
print(f"<n> = {mean_n:.6f}, Var n = {var_n:.6f}, max |P(n) - Poisson(4)| {below(np.max(np.abs(prob - stats.poisson.pmf(nn, 4.0))), 1e-14)}")
print(f"max |a c - alpha c| on levels 0..58 {below(eig_res, 1e-14)}")
CHECK_CLOSE(np.sum(prob), 1.0, 1e-12, "norm 1")
CHECK(tail < 1e-30, "tail below 1e-30")
CHECK_CLOSE(mean_n, 4.0, 1e-10, "<n> = |alpha|^2")
CHECK_CLOSE(var_n, 4.0, 1e-10, "Var n = |alpha|^2")
CHECK(np.max(np.abs(prob - stats.poisson.pmf(nn, 4.0))) < 1e-14, "Poisson pmf")
CHECK(eig_res < 1e-14, "a|alpha> = alpha|alpha> below the truncation edge")

# --- Example 5.18 -----------------------------------------------------------
example("5.18", "Relative number fluctuations fall as 1/|alpha|")
print("   alpha   levels   <n>          dn          dn/<n>     1/|alpha|")
for al, lev in ((1.0, 40), (2.0, 60), (5.0, 120), (10.0, 250)):
    pr = np.abs(qm.coherent_state(al, lev)) ** 2
    m = float(pr @ np.arange(lev))
    s = math.sqrt(float(pr @ np.arange(lev) ** 2) - m**2)
    print(f"   {al:5.1f}   {lev:4d}    {m:10.6f}   {s:9.6f}   {s / m:.6f}   {1 / al:.6f}")
    CHECK_CLOSE(m, al**2, 1e-9, f"<n> = {al}^2")
    CHECK_CLOSE(s / m, 1 / al, 1e-9, "dn/<n> = 1/|alpha|")

# --- Example 5.19 -----------------------------------------------------------
example("5.19", "The coherent state is a displaced ground state")
alc = 1.0 + 0.5j
cc = qm.coherent_state(alc, 40)
psi_sum = sum(cc[n] * qm.hermite_function(n, xs) for n in range(40))
psi_cl = qm.coherent_wavefunction(alc, xs)
_, mx, sx = qm.position_moments(psi_cl, xs)
mp, sp = qm.momentum_spread_fft(psi_cl, xs)
dev_sum = float(np.max(np.abs(psi_sum - psi_cl)))
print(f"alpha = 1 + 0.5i: max |sum c_n psi_n(x) - psi_alpha(x)| {below(dev_sum, 1e-12)}")
print(f"<x> = {mx:.8f} (sqrt2 Re alpha = {math.sqrt(2):.8f}),  <p> = {mp:.8f} (sqrt2 Im alpha = {math.sqrt(2) / 2:.8f})")
print(f"dx = {sx:.8f}, dp = {sp:.8f}")
CHECK(dev_sum < 1e-12, "number-basis sum equals displaced Gaussian (phase included)")
CHECK_CLOSE(mx, math.sqrt(2), 1e-12, "<x> = sqrt2 Re alpha")
CHECK_CLOSE(mp, math.sqrt(2) * 0.5, 1e-10, "<p> = sqrt2 Im alpha")
CHECK_CLOSE(sx, 1 / math.sqrt(2), 1e-12, "dx = 1/sqrt2")
CHECK_CLOSE(sp, 1 / math.sqrt(2), 1e-10, "dp = 1/sqrt2")

# --- Example 5.20 -----------------------------------------------------------
example("5.20", "The coherent state follows the classical orbit")
x60, p60 = qm.oscillator_xp_matrices(n_c)
print("     t      <x>(t)     sqrt2 alpha cos t   dx dp")
worst_x = worst_u = 0.0
for t in (0.0, 1.0, 2.0, math.pi):
    psi = np.exp(-1j * (nn + 0.5) * t) * c
    ex = qm.expectation(x60, psi).real
    sxx = qm.operator_spread(x60, psi)
    spp = qm.operator_spread(p60, psi)
    classical = math.sqrt(2) * alpha * math.cos(t)
    print(f"  {t:6.4f}  {pm6(ex)}   {pm6(classical)}          {sxx * spp:.6f}")
    worst_x = max(worst_x, abs(ex - classical))
    worst_u = max(worst_u, abs(sxx * spp - 0.5))
    # |alpha e^{-it}> up to the global phase e^{-it/2}
    CHECK(abs(abs(np.vdot(qm.coherent_state(alpha * np.exp(-1j * t), n_c), psi)) - 1) < 1e-12,
          "evolved state = |alpha e^(-it)>")
CHECK(worst_x < 1e-12, "<x>(t) = sqrt2 alpha cos t")
CHECK(worst_u < 1e-12, "dx dp = 1/2 at all times")

# --- Example 5.21 -----------------------------------------------------------
example("5.21", "Ehrenfest without coherence: (|0> + |1>)/sqrt2")
c01 = np.zeros(n_c, complex)
c01[:2] = 1 / math.sqrt(2)
print("     t      <x>      cos t/sqrt2     dx       sqrt(1 - cos^2 t/2)")
for t in (0.0, math.pi / 4, math.pi / 2, math.pi):
    psi = np.exp(-1j * (nn + 0.5) * t) * c01
    ex = qm.expectation(x60, psi).real
    sxx = qm.operator_spread(x60, psi)
    print(f"  {t:6.4f}  {pm6(ex)}  {pm6(math.cos(t) / math.sqrt(2))}     {sxx:.6f}  {math.sqrt(1 - math.cos(t)**2 / 2):.6f}")
    CHECK_CLOSE(ex, math.cos(t) / math.sqrt(2), 1e-14, "<x> = cos t / sqrt2")
    CHECK_CLOSE(sxx, math.sqrt(1 - math.cos(t) ** 2 / 2), 1e-14, "dx^2 = 1 - cos^2 t/2")
    CHECK_CLOSE(qm.expectation(p60, psi).real, -math.sin(t) / math.sqrt(2), 1e-14, "<p> = d<x>/dt")

# --- Example 5.22 -----------------------------------------------------------
example("5.22", "The coherent packet on the finite-difference grid")
xg3, hg3 = qm.grid(399, 20.0)
H_grid = qm.fd_hamiltonian(xg3**2 / 2, hg3)
psi_g0 = qm.coherent_wavefunction(alpha, xg3)
psi_gt = qm.evolve(H_grid, psi_g0, math.pi)
rho = np.abs(psi_gt) ** 2 * hg3
gm = float(rho @ xg3)
gw = float(np.sqrt(rho @ xg3**2 - gm**2))
print(f"grid h = {hg3}, after t = pi: <x> = {gm:.6f} (off by {gm + 2 * math.sqrt(2):.1e}), "
      f"dx = {gw:.6f} (off by {gw - 1 / math.sqrt(2):.1e})")
CHECK_CLOSE(gm, -2 * math.sqrt(2), 1e-4, "<x>(pi) = -2 sqrt2 within 1e-4")
CHECK_CLOSE(gw, 1 / math.sqrt(2), 1e-4, "dx(pi) = 1/sqrt2 within 1e-4")
CHECK_CLOSE(gm, -2.828387, 1e-6, "quoted -2.828387")
CHECK_CLOSE(gw, 0.707078, 1e-6, "quoted 0.707078")

# --- Example 5.23 -----------------------------------------------------------
example("5.23", "A squeezed packet breathes at 2 omega")
sig_s = 0.35
x0s = 2 * math.sqrt(2)
n_s = 120
g_s = qm.gaussian_packet(xs, sig_s, x0=x0s)
c_s = np.array([integral(qm.hermite_function(n, xs) * g_s, dxs) for n in range(n_s)])
ns = np.arange(n_s)
xm_s, pm_s = qm.oscillator_xp_matrices(n_s)
print(f"sigma = {sig_s}, x0 = 2 sqrt2: {n_s} number states hold {np.sum(np.abs(c_s)**2):.12f} of the norm")
print("     t      <x>        x0 cos t     dx        formula    dp        formula")
sq = {}
for t in (0.0, math.pi / 4, math.pi / 2, 3 * math.pi / 4, math.pi):
    psi = np.exp(-1j * (ns + 0.5) * t) * c_s
    mean = qm.expectation(xm_s, psi).real
    width, dp = qm.operator_spread(xm_s, psi), qm.operator_spread(pm_s, psi)
    fx = math.sqrt(sig_s**2 * math.cos(t) ** 2 + math.sin(t) ** 2 / (4 * sig_s**2))
    fp = math.sqrt(math.cos(t) ** 2 / (4 * sig_s**2) + sig_s**2 * math.sin(t) ** 2)
    sq[round(t, 6)] = (width, dp)
    print(f"  {t:6.4f}  {pm6(mean)}  {pm6(x0s * math.cos(t))}   {width:.6f}  {fx:.6f}   {dp:.6f}  {fp:.6f}")
    CHECK_CLOSE(mean, x0s * math.cos(t), 1e-10, "centre on the classical orbit")
    CHECK_CLOSE(width, fx, 1e-10, "dx(t) formula")
    CHECK_CLOSE(dp, fp, 1e-10, "dp(t) formula")
CHECK_CLOSE(np.sum(np.abs(c_s) ** 2), 1.0, 1e-12, "120 levels hold the squeezed state")
CHECK_CLOSE(sq[round(math.pi / 2, 6)][0], 1 / (2 * sig_s), 1e-10, "dx(pi/2) = 1/(2 sigma)")
CHECK_CLOSE(sq[round(math.pi, 6)][0], sig_s, 1e-10, "dx(pi) = sigma: period pi, frequency 2 omega")
# the same packet on the h = 0.05 grid (as the notebook does it): the centre and width to 1e-2
mean_g, width_g, dp_g = fd_spread_after(qm.gaussian_packet(xg3, sig_s, x0=x0s), H_grid, xg3, math.pi / 2)
print(f"on the h = 0.05 grid at t = pi/2: <x> = {mean_g:+.6f}, dx = {width_g:.6f}, dp = {dp_g:.6f}")
CHECK(abs(mean_g) < 0.01 and abs(width_g - 1 / (2 * sig_s)) < 0.01, "grid agrees to 1e-2")

# --- Example 5.24 -----------------------------------------------------------
example("5.24", "Below the vacuum in one quadrature only")
print("     t      dx dp (number basis)   formula")
for t in (0.0, math.pi / 8, math.pi / 4, math.pi / 2):
    psi = np.exp(-1j * (ns + 0.5) * t) * c_s
    prod = qm.operator_spread(xm_s, psi) * qm.operator_spread(pm_s, psi)
    fx2 = sig_s**2 * math.cos(t) ** 2 + math.sin(t) ** 2 / (4 * sig_s**2)
    fp2 = math.cos(t) ** 2 / (4 * sig_s**2) + sig_s**2 * math.sin(t) ** 2
    print(f"  {t:6.4f}   {prod:.6f}              {math.sqrt(fx2 * fp2):.6f}")
    CHECK_CLOSE(prod, math.sqrt(fx2 * fp2), 1e-10, "dx dp(t)")
    CHECK(prod >= 0.5 - 1e-12, "Heisenberg respected")
peak = (sig_s**2 + 1 / (4 * sig_s**2)) / 2
db = 10 * math.log10(sig_s**2 / 0.5)
print(f"largest product (sigma^2 + 1/(4 sigma^2))/2 = {peak:.6f} at t = pi/4")
print(f"dx^2 at t = 0 is {sig_s**2 / 0.5:.3f} of the vacuum value, {db:.2f} dB")
CHECK_CLOSE(peak, 1.0816582, 1e-7, "peak product")
CHECK_CLOSE(db, -6.1083, 1e-4, "squeezing in dB")


# ============================================================================
# 5.4 The oscillator on a grid
# ============================================================================

# --- Example 5.25 -----------------------------------------------------------
example("5.25", "Two errors of opposite sign: walls and grid")
print("   box L   points   E_0(h = 0.05)      E_0 - 1/2")
e_box = {}
for L, npts in ((5.0, 99), (6.0, 119), (8.0, 159), (10.0, 199), (20.0, 399)):
    e, hh = qm.fd_oscillator_levels(npts, L, 1)
    CHECK_CLOSE(hh, 0.05, 1e-14, "h = 0.05")
    e_box[L] = e[0]
    print(f"   {L:5.1f}   {npts:4d}     {e[0]:.10f}    {e[0] - 0.5:+.3e}")
grid_only = -0.05**2 / 32
CHECK(e_box[5.0] > 0.5 and e_box[20.0] < 0.5, "small box: walls win (above); large box: grid wins (below)")
CHECK_CLOSE(e_box[20.0] - 0.5, grid_only, 0.01 * abs(grid_only), "large box: only the grid error -h^2/32")
CHECK_CLOSE(e_box[10.0], e_box[20.0], 1e-9, "walls at +-5 already invisible at 1e-9")
print(f"grid-only prediction -h^2/32 = {grid_only:+.3e}")

# --- Example 5.26 -----------------------------------------------------------
example("5.26", "The h^2 law for the finite-difference levels")
e1, h1 = qm.fd_oscillator_levels(199, 20.0, 4)
e2, h2 = qm.fd_oscillator_levels(399, 20.0, 4)
print("  n   E_n(h = 0.1)  E_n(h = 0.05)  ratio   predicted  actual (h = 0.1)")
for n in range(4):
    exact = n + 0.5
    pred = -h1**2 * (2 * n * n + 2 * n + 1) / 32
    ratio = (e1[n] - exact) / (e2[n] - exact)
    print(f"  {n}   {e1[n]:.8f}    {e2[n]:.8f}     {ratio:.3f}   {pred:+.6f}  {e1[n] - exact:+.6f}")
    CHECK_CLOSE(ratio, 4.0, 0.01, "error ratio 4 when h halves")
    CHECK_CLOSE(e1[n] - exact, pred, 0.003 * abs(pred), "first-order formula within 0.3%")
CHECK_CLOSE(e1[0], 0.49968730, 1e-8, "E_0(0.1)")
CHECK_CLOSE(e2[0], 0.49992186, 1e-8, "E_0(0.05)")
CHECK_CLOSE(1 - math.cos(0.3) - (0.3**2 / 2 - 0.3**4 / 24), 0.3**6 / 720, 1e-6, "1 - cos y series")

# --- Example 5.27 -----------------------------------------------------------
example("5.27", "Finite differences below, Rayleigh-Ritz above")
L_r = 20.0
gl_x, gl_w = np.polynomial.legendre.leggauss(600)
xr = gl_x * L_r / 2
wr = gl_w * L_r / 2


def ritz_levels(K, k=2):
    kk = np.arange(1, K + 1)
    basis = np.sqrt(2 / L_r) * np.sin(np.outer(kk, xr + L_r / 2) * math.pi / L_r)
    vmat = (basis * (wr * xr**2 / 2)) @ basis.T
    hmat = vmat + np.diag((kk * math.pi / L_r) ** 2 / 2)
    return np.linalg.eigvalsh(hmat)[:k]


print("  method                    E_0             E_1")
fd_ref = {}
for npts in (99, 199):
    e, hh = qm.fd_oscillator_levels(npts, L_r, 2)
    fd_ref[npts] = e
    print(f"  FD, h = {hh:.4f}            {e[0]:.10f}    {e[1]:.10f}")
ritz = {}
for K in (20, 30, 40, 60):
    ritz[K] = ritz_levels(K)
    print(f"  Ritz, {K:2d} box sines        {ritz[K][0]:.10f}    {ritz[K][1]:.10f}")
print("  exact                     0.5000000000    1.5000000000")
for npts in fd_ref:
    CHECK(np.all(fd_ref[npts] < np.array([0.5, 1.5])), "FD levels below exact")
for K in ritz:
    CHECK(np.all(ritz[K] > np.array([0.5, 1.5]) - 1e-12), "Ritz levels above exact")
CHECK(ritz[20][0] > ritz[30][0] > ritz[40][0] >= ritz[60][0] - 1e-13, "Ritz decreases as the basis grows")
CHECK_CLOSE(ritz[60][0], 0.5, 1e-10, "60 sines: E_0 to 1e-10")

# --- Example 5.28 -----------------------------------------------------------
example("5.28", "Richardson extrapolation removes the h^2 term")
print("  n   E_n(0.1) - exact   E_n(0.05) - exact   (4E(0.05) - E(0.1))/3 - exact")
rich = []
for n in range(4):
    r = (4 * e2[n] - e1[n]) / 3 - (n + 0.5)
    rich.append(r)
    print(f"  {n}   {e1[n] - n - 0.5:+.3e}         {e2[n] - n - 0.5:+.3e}          {r:+.3e}")
    CHECK(abs(r) < abs(e2[n] - n - 0.5) / 50, "Richardson gains more than a factor 50")
CHECK(all(abs(rich[n + 1]) > abs(rich[n]) for n in range(3)), "O(h^4) remainder grows with n")
CHECK(abs(rich[0]) < 2e-7, "E_0 Richardson error below 2e-7")

# --- Example 5.29 -----------------------------------------------------------
example("5.29", "Errors grow like n^2 until the walls take over")
e_all, h_all = qm.fd_oscillator_levels(399, 20.0, 80)
print("   n    E_n(h = 0.05)    error       -h^2(2n^2+2n+1)/32   turning point")
errs = {}
for n in (0, 5, 10, 20, 30, 40, 50, 60, 70):
    err = e_all[n] - (n + 0.5)
    pred = -h_all**2 * (2 * n * n + 2 * n + 1) / 32
    errs[n] = (err, pred)
    print(f"  {n:3d}   {e_all[n]:12.6f}   {err:+.3e}   {pred:+.3e}           {math.sqrt(2 * n + 1):.3f}")
for n in (0, 5, 10, 20, 30, 40):
    CHECK_CLOSE(errs[n][0], errs[n][1], 0.01 * abs(errs[n][1]), f"n = {n}: formula within 1%")
CHECK(errs[50][0] - errs[50][1] > 0.37, "n = 50: walls lift the level by almost 0.4")
CHECK(errs[60][0] > 0 and errs[70][0] > errs[60][0], "past n ~ 50 the walls push levels up")
first_bad = next(n for n in range(80) if e_all[n] - (n + 0.5) > 0)
print(f"first level above n + 1/2: n = {first_bad} (turning point {math.sqrt(2 * first_bad + 1):.3f}, wall at 10)")
CHECK(first_bad == 51 and math.sqrt(2 * 50 + 1) > 10, "walls take over where sqrt(2n+1) reaches 10")


# ============================================================================
# Exercise answers
# ============================================================================
print("\n--- Exercise answers")

# 5.1 pendulum of length 1 m
w_pend = math.sqrt(sc.g / 1.0)
print(f"5.1  pendulum l = 1 m: omega = {w_pend:.4f} rad/s, T = {2 * math.pi / w_pend:.4f} s")
CHECK_CLOSE(w_pend, 3.1316, 1e-4, "5.1 omega")
CHECK_CLOSE(2 * math.pi / w_pend, 2.0064, 1e-4, "5.1 period")

# 5.3 electron with hbar omega = 1 meV
w_e = 1e-3 * qm.EV / qm.HBAR
x0_e = math.sqrt(qm.HBAR / (qm.M_E * w_e))
x0_e_alt = qm.HBARC_MEV_FM * 1e6 * 1e-15 / math.sqrt(sc.physical_constants["electron mass energy equivalent in MeV"][0] * 1e6 * 1e-3)
print(f"5.3  electron, hbar omega = 1 meV: x0 = {x0_e * 1e9:.3f} nm (hbar c / sqrt(mc^2 hbar omega) = {x0_e_alt * 1e9:.3f} nm)")
CHECK_CLOSE(x0_e, x0_e_alt, 1e-9, "5.3 two routes to x0")
CHECK_CLOSE(x0_e * 1e9, 8.729, 1e-3, "5.3 x0 = 8.729 nm")

# 5.2 third derivative of the Lennard-Jones potential at the minimum
d3 = 1e-3
v3 = (lj(r_min + 2 * d3) - 2 * lj(r_min + d3) + 2 * lj(r_min - d3) - lj(r_min - 2 * d3)) / (2 * d3**3)
print(f"5.2  third derivative at r_min = {v3:.2f} eps/sigma^3, -1512/r_min^3 = {-1512 / r_min**3:.2f}")
CHECK_CLOSE(v3, -1512 / r_min**3, 1e-4, "5.2 V3 = -1512 eps/r_m^3")

# 5.8 zero-point energy and spread of the ion
print(f"5.8  ion: hbar omega/2 = {e_ion / 2 / qm.EV * 1e9:.4f} neV, dx = x0/sqrt2 = {x0_ion / math.sqrt(2) * 1e9:.3f} nm")
CHECK_CLOSE(e_ion / 2 / qm.EV * 1e9, 2.0678, 1e-4, "5.8 ZPE")
CHECK_CLOSE(x0_ion / math.sqrt(2) * 1e9, 11.240, 1e-4, "5.8 dx")

# 5.12 psi_1 outside its turning points
a1 = math.sqrt(3)
p_closed = 2 * a1 / math.sqrt(math.pi) * math.exp(-3) + math.erfc(a1)
xfine = np.linspace(a1, 12, 200001)
p_quad = 2 * np.trapezoid(qm.hermite_function(1, xfine) ** 2, xfine)
print(f"5.12 P(|x| > sqrt3) for n = 1: closed form {p_closed:.5f}, quadrature {p_quad:.5f}")
CHECK_CLOSE(p_quad, p_closed, 1e-8, "5.12 closed form")
CHECK_CLOSE(p_closed, 0.11161, 1e-4, "5.12 value")

# 5.15 <5|x^2|3>
x2_big = (lambda m: m @ m)(qm.oscillator_xp_matrices(12)[0])
print(f"5.15 <5|x^2|3> = {x2_big[5, 3].real:.6f} = sqrt5 = {math.sqrt(5):.6f}")
CHECK_CLOSE(x2_big[5, 3].real, math.sqrt(5), 1e-14, "5.15")
CHECK_CLOSE(x2_big[1, 3].real, math.sqrt(1.5), 1e-14, "5.15 <1|x^2|3>")

# 5.16 largest node
print(f"5.16 largest zero of H_10 = {nodes[-1]:.6f}")
CHECK_CLOSE(nodes[-1], float(np.max(special.roots_hermite(10)[0])), 1e-12, "5.16")
# the determinant recurrence D_N = lam D_(N-1) - ((N-1)/2) D_(N-2) gives H_N/2^N
lam_t = 1.3
D = [1.0, lam_t]
for N in range(2, 11):
    D.append(lam_t * D[-1] - (N - 1) / 2 * D[-2])
CHECK_CLOSE(D[10], special.eval_hermite(10, lam_t) / 2**10, 1e-12, "5.16 D_N = H_N/2^N")
CHECK_CLOSE(np.linalg.det(lam_t * np.eye(10) - x10.real), D[10], 1e-12, "5.16 det recurrence")

# 5.17 <3|x^4|3> in N = 5 and N = 6
for nl, want in ((5, 13.75), (6, 18.75)):
    got = np.linalg.matrix_power(qm.oscillator_xp_matrices(nl)[0], 4)[3, 3].real
    print(f"5.17 <3|x^4|3> with N = {nl}: {got:.4f}")
    CHECK_CLOSE(got, want, 1e-12, f"5.17 N = {nl}")

# 5.19 <2|x^6|2>
for nl in (5, 6, 30):
    got = np.linalg.matrix_power(qm.oscillator_xp_matrices(nl)[0], 6)[2, 2].real
    print(f"5.19 <2|x^6|2> with N = {nl}: {got:.4f}")
    if nl >= 6:
        CHECK_CLOSE(got, 46.875, 1e-12, "5.19 exact from N = 6")
    else:
        CHECK(abs(got - 46.875) > 1, "5.19 N = 5 is wrong")
for n in range(6):
    q6 = integral(qm.hermite_function(n, xs) ** 2 * xs**6, dxs).real
    CHECK_CLOSE(q6, 5 / 8 * (4 * n**3 + 6 * n**2 + 8 * n + 3), 1e-10, "5.19 <n|x^6|n> = (5/8)(4n^3+6n^2+8n+3)")

# 5.20 alpha = 2: P(3) = P(4)
pc = np.abs(qm.coherent_state(2.0, 30)) ** 2
print(f"5.20 P(3) = {pc[3]:.6f}, P(4) = {pc[4]:.6f}, 32 e^-4/3 = {32 * math.exp(-4) / 3:.6f}")
CHECK_CLOSE(pc[3], 32 * math.exp(-4) / 3, 1e-14, "5.20 P(3)")
CHECK_CLOSE(pc[4], pc[3], 1e-14, "5.20 P(4) = P(3)")
CHECK(np.all(np.delete(pc, [3, 4]) < pc[3] - 0.01), "5.20 mode")
CHECK_CLOSE(pc[3], 0.195367, 1e-6, "5.20 value")

# 5.22 overlap of |2> and |-2>
ov = abs(np.vdot(qm.coherent_state(2.0, 80), qm.coherent_state(-2.0, 80))) ** 2
ov2 = abs(np.vdot(qm.coherent_state(2.0, 80), qm.coherent_state(2.5, 80))) ** 2
print(f"5.22 |<2|-2>|^2 = {ov:.4e} (e^-16 = {math.exp(-16):.4e}),  |<2|2.5>|^2 = {ov2:.6f} (e^-0.25 = {math.exp(-0.25):.6f})")
CHECK_CLOSE(ov, math.exp(-16), 1e-18, "5.22 e^-16")
CHECK_CLOSE(ov / math.exp(-16), 1.0, 1e-10, "5.22 relative")
CHECK_CLOSE(ov2, math.exp(-0.25), 1e-12, "5.22 e^-1/4")

# 5.24 alpha = 2i
c2i = qm.coherent_state(2j, n_c)
xs_2i = [qm.expectation(x60, np.exp(-1j * (nn + 0.5) * t) * c2i).real for t in (0.0, 1.0, math.pi / 2)]
print(f"5.24 alpha = 2i: <x>(0) = {pm6(xs_2i[0])}, <x>(1) = {pm6(xs_2i[1])}, <x>(pi/2) = {pm6(xs_2i[2])}; "
      f"2 sqrt2 sin t at t = 1: {2 * math.sqrt(2) * math.sin(1):+.6f}")
for t, v in zip((0.0, 1.0, math.pi / 2), xs_2i):
    CHECK_CLOSE(v, 2 * math.sqrt(2) * math.sin(t), 1e-12, "5.24 <x> = 2 sqrt2 sin t")

# 5.25 the grid packet lags: effective frequency 1 - h^2 (<n> + 1)/8
w_eff = 1 - 0.05**2 * (4 + 1) / 8
pred_lag = -2 * math.sqrt(2) * math.cos(math.pi * (1 - w_eff))
print(f"5.25 omega_eff = {w_eff:.6f}; predicted <x>(pi) = {pred_lag:.6f}, grid {gm:.6f}")
CHECK_CLOSE(pred_lag, gm, 1e-5, "5.25 lag explains the grid shortfall to 1e-5")
e_sp, _ = qm.fd_oscillator_levels(399, 20.0, 6)
CHECK_CLOSE(e_sp[5] - e_sp[4], 1 - 0.05**2 * (4 + 1) / 8, 1e-5, "5.25 spacing E_5 - E_4")

# 5.27 a wide Gaussian sigma = 1.2
sw = 1.2
gw_ = qm.gaussian_packet(xs, sw)
cw = np.array([integral(qm.hermite_function(n, xs) * gw_, dxs) for n in range(60)])
dxw = qm.operator_spread(qm.oscillator_xp_matrices(60)[0], np.exp(-1j * (np.arange(60) + 0.5) * math.pi / 2) * cw)
print(f"5.27 sigma = 1.2: dx(pi/2) = {dxw:.6f} = 1/(2 sigma) = {1 / (2 * sw):.6f}")
CHECK_CLOSE(dxw, 1 / (2 * sw), 1e-10, "5.27")

# 5.30 E_2 at h = 0.2
e_h2, hh2 = qm.fd_oscillator_levels(99, 20.0, 3)
pred2 = -hh2**2 * 13 / 32
print(f"5.30 h = {hh2}: E_2 - 5/2 predicted {pred2:+.5f}, actual {e_h2[2] - 2.5:+.5f}")
CHECK_CLOSE(e_h2[2] - 2.5, pred2, 0.02 * abs(pred2), "5.30 within 2%")
CHECK_CLOSE(pred2, -0.01625, 1e-12, "5.30 prediction")

# 5.32 h for E_10 to a relative 1e-4
h_need = math.sqrt(32 * 10.5e-4 / 221)
npts = int(round(20.0 / h_need)) - 1
e_need, h_used = qm.fd_oscillator_levels(npts, 20.0, 11)
rel = abs(e_need[10] - 10.5) / 10.5
print(f"5.32 h = {h_need:.4f}; with {npts} points (h = {h_used:.4f}) the E_10 relative error is {rel:.2e}")
CHECK_CLOSE(h_need, 0.01233, 1e-3, "5.32 h")
CHECK_CLOSE(rel, 1e-4, 0.03, "5.32 achieved")
CHECK_CLOSE(math.sqrt(16e-4), 0.04, 1e-12, "5.32 E_0 needs h = 0.04")
e_h04, _ = qm.fd_oscillator_levels(499, 20.0, 1)
CHECK_CLOSE(abs(e_h04[0] - 0.5) / 0.5, 1e-4, 0.01, "5.32 E_0 at h = 0.04 has relative error 1e-4")

# 5.34 levels within 1% on the h = 0.05 grid
e_399, _ = qm.fd_oscillator_levels(399, 20.0, 399)
good = np.abs(e_399 - (np.arange(399) + 0.5)) / (np.arange(399) + 0.5) < 0.01
first_fail = int(np.argmin(good))
print(f"5.34 h = 0.05 on [-10, 10]: levels n = 0..{first_fail - 1} are within 1% ({first_fail} of 399)")
CHECK(np.all(good[:first_fail]) and not good[first_fail], "5.34 contiguous")
CHECK(np.sum(good) == first_fail, "5.34 no later level within 1%")
CHECK(first_fail == 54, "5.34 54 levels")
rel54 = (e_399[54] - 54.5) / 54.5
print(f"5.34 relative error at n = 54: {rel54:+.4f}; formula alone reaches 1% near n = 64")
CHECK_CLOSE(rel54, 0.0123, 0.01, "5.34 +1.2% at n = 54")
n_formula = next(n for n in range(400) if 0.05**2 * (2 * n * n + 2 * n + 1) / (32 * (n + 0.5)) > 0.01)
CHECK(n_formula == 64, "5.34 grid formula alone crosses 1% at n = 64")

sys.exit(book_finish(5))
