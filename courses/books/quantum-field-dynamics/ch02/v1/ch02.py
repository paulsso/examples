"""ch02.py - Chapter 2, Euclidean Field Theory and Statistical Mechanics.

Prints the output of every worked example of book/02-euclidean-lattice.md
and checks every number the chapter states against an independent value: a
closed form, a second method or a hand computation. Natural units
hbar = c = 1 (k_B = 1 where temperatures appear); Euclidean signature
throughout; lattice quantities in lattice units unless a line says
otherwise.
"""

import math, sys
import itertools
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qfd
from scipy import integrate, linalg, special


# ---------------------------------------------------------------------------
# Helpers the module does not have
# ---------------------------------------------------------------------------
def r8(x):
    """Round to 8 decimals and drop the sign of a rounded zero."""
    return round(float(x), 8) + 0.0


def ray_integral(f, theta):
    """Integral of f(z) dz along the full line z = e^{i theta} s, s in R."""
    u = np.exp(1j * theta)
    re = integrate.quad(lambda s: (f(u * s) * u).real, -np.inf, np.inf, limit=400)[0]
    im = integrate.quad(lambda s: (f(u * s) * u).imag, -np.inf, np.inf, limit=400)[0]
    return complex(re, im)


def explicit_action_1d(phi, mass, spacing):
    """S = sum_n a [ (phi_{n+1} - phi_n)^2/(2 a^2) + m^2 phi_n^2/2 ], periodic,
    written out term by term (no matrix)."""
    total = 0.0
    n = len(phi)
    for i in range(n):
        d = (phi[(i + 1) % n] - phi[i]) / spacing
        total += spacing * (0.5 * d * d + 0.5 * mass**2 * phi[i] ** 2)
    return total


def tadpole(dim, M):
    """G(0) = int_BZ d^d k/(2 pi)^d 1/(M^2 + khat^2) in lattice units, by
    Schwinger proper time: int_0^inf ds e^{-s M^2} [e^{-2s} I_0(2s)]^d."""
    f = lambda s: math.exp(-s * M * M) * special.ive(0, 2 * s) ** dim
    return integrate.quad(f, 0, np.inf, limit=500)[0]


def ising_ring_correlator_brute(n_sites, K, r):
    """<s_0 s_r> on a periodic Ising chain by summing all 2^N configurations."""
    num = den = 0.0
    for s in itertools.product((1, -1), repeat=n_sites):
        s = np.array(s)
        w = math.exp(K * float(np.sum(s * np.roll(s, -1))))
        num += s[0] * s[r] * w
        den += w
    return num / den


def improved_kernel_1d(sites, M):
    """Kernel of the O(a^2)-improved action (lattice units):
    -Delta_imp phi_n = (phi_{n+2} - 16 phi_{n+1} + 30 phi_n - 16 phi_{n-1} + phi_{n-2})/12,
    plus M^2, on a periodic ring."""
    a = (30.0 / 12 + M * M) * np.eye(sites)
    for step, c in ((1, -16.0 / 12), (2, 1.0 / 12)):
        a += c * (np.roll(np.eye(sites), step, axis=1) + np.roll(np.eye(sites), -step, axis=1))
    return a


m, a = 1.0, 0.5
mh = float(qfd.lattice_mass(m, a))

# ===========================================================================
# 2.1 The Wick rotation
# ===========================================================================
example("2.1", "One mode, rotated in the field variable")
print("I = int exp(i x^2/2) dx along the ray x = e^(i theta) s:")
exact = math.sqrt(2 * math.pi) * np.exp(1j * math.pi / 4)
for k in (1, 2, 3, 4, 6):
    th = k * math.pi / 16
    val = ray_integral(lambda z: np.exp(0.5j * z * z), th)
    print(f"  theta = {k}pi/16: I = {val.real:.8f} + {val.imag:.8f}i")
    CHECK(abs(val - exact) < 1e-8, "ray integral at theta = %d pi/16 equals sqrt(2 pi) e^(i pi/4)", k)
print(f"  sqrt(2 pi) e^(i pi/4) = {exact.real:.8f} + {exact.imag:.8f}i")
at_quarter = ray_integral(lambda z: np.exp(0.5j * z * z), math.pi / 4) / np.exp(1j * math.pi / 4)
print(f"  at theta = pi/4 the integrand is e^(i pi/4) e^(-s^2/2): integral/e^(i pi/4) = {at_quarter.real:.8f}")
CHECK_CLOSE(at_quarter.real, math.sqrt(2 * math.pi), 1e-9, "theta = pi/4 gives a real Gaussian integral")

example("2.2", "The iepsilon picks the direction of rotation")
w0 = 1.0
f = lambda k0: 1.0 / (k0 * k0 - w0 * w0)
print("J = int dk0 / (k0^2 - omega^2 + i eps) along k0 = e^(i theta) s, omega = 1:")
for label, th in (("pi/8", math.pi / 8), ("pi/4", math.pi / 4), ("3pi/8", 3 * math.pi / 8),
                  ("pi/2", math.pi / 2), ("-pi/8", -math.pi / 8), ("-pi/4", -math.pi / 4)):
    val = ray_integral(f, th)
    print(f"  theta = {label:>5}: J = {r8(val.real):+.8f} {r8(val.imag):+.8f}i")
    want = -1j * math.pi / w0 if th > 0 else 1j * math.pi / w0
    CHECK(abs(val - want) < 1e-8, "ray integral at theta = %s", label)
# the real axis itself at a small finite epsilon: -i pi/sqrt(1 - i eps) exactly
eps = 1e-3
g_eps = lambda s: 1.0 / (s * s - 1 + 1j * eps)
on_axis = 0j
for lo, hi, pole in ((-np.inf, -2, None), (-2, 0, -1), (0, 2, 1), (2, np.inf, None)):
    kw = {} if pole is None else {"points": [pole]}
    on_axis += complex(integrate.quad(lambda s: g_eps(s).real, lo, hi, limit=4000, **kw)[0],
                       integrate.quad(lambda s: g_eps(s).imag, lo, hi, limit=4000, **kw)[0])
want_eps = -1j * math.pi / np.sqrt(1 - 1j * eps)
print(f"  real axis, eps = 1e-3:  J = {r8(on_axis.real):+.8f} {r8(on_axis.imag):+.8f}i")
print(f"     exact -i pi/sqrt(1 - i eps) = {want_eps.real:+.8f} {want_eps.imag:+.8f}i")
CHECK(abs(on_axis - want_eps) < 1e-7, "real axis at finite eps = -i pi/sqrt(1 - i eps)")
print(f"  -i pi/omega = {-math.pi:+.8f}i (counterclockwise);  +i pi/omega after a clockwise turn")

example("2.3", "The Euclidean action of two paths")
N3 = 8
kern = qfd.free_field_kernel((N3,), m, a)
n3 = np.arange(N3)
smooth = np.cos(2 * math.pi * n3 / N3)
rough = np.cos(math.pi * n3)          # alternating +1, -1
print("N = 8, m = 1, a = 0.5:")
print("  path                  sum phi^2   1/2 phi.A.phi   term by term   weight e^(-S_E)")
for name, phi in (("smooth cos(2 pi n/8)", smooth), ("rough (-1)^n        ", rough)):
    s_mat = 0.5 * phi @ kern @ phi
    s_sum = explicit_action_1d(phi, m, a)
    print(f"  {name}  {phi @ phi:5.1f}       {s_mat:10.6f}      {s_sum:10.6f}     {math.exp(-s_mat):.3e}")
    CHECK_CLOSE(s_mat, s_sum, 1e-12, "S_E from the kernel = explicit sum")
# hand values: smooth: kinetic sum_n (1/a) (1 - cos(2pi/8)) * ... closed forms
s_smooth = 0.5 * (N3 / 2) * (4 * math.sin(math.pi / N3) ** 2 + (m * a) ** 2) / a
s_rough = 0.5 * N3 * (4 + (m * a) ** 2) / a
CHECK_CLOSE(0.5 * smooth @ kern @ smooth, s_smooth, 1e-12, "smooth action = (N/4)(phat^2 + m^2 a^2)/a")
CHECK_CLOSE(0.5 * rough @ kern @ rough, s_rough, 1e-12, "rough action = (N/2)(4 + m^2 a^2)/a")

example("2.4", "The 4D Euclidean propagator as a diffusion kernel")
print("G(r) = int_0^inf ds (4 pi s)^(-2) e^(-s m^2 - r^2/(4 s)), m = 1:")
print("    r     proper time     m K1(m r)/(4 pi^2 r)   massless 1/(4 pi^2 r^2)")
for r in (0.1, 0.5, 1.0, 2.0, 4.0):
    pt = integrate.quad(lambda s: (4 * math.pi * s) ** -2 * math.exp(-s - r * r / (4 * s)),
                        0, np.inf, limit=400)[0]
    closed = special.k1(r) / (4 * math.pi**2 * r)
    print(f"  {r:4.1f}   {pt:.8e}   {closed:.8e}         {1 / (4 * math.pi**2 * r * r):.8e}")
    CHECK_CLOSE(pt, closed, 1e-8, f"proper-time integral = m K1(mr)/(4 pi^2 r) at r = {r}")
r4 = 4.0
asym = math.sqrt(math.pi / (2 * r4)) * math.exp(-r4) / (4 * math.pi**2 * r4)
print(f"  r = 4: G/[sqrt(pi/(2r)) e^(-r)/(4 pi^2 r)] = {special.k1(r4) / (4 * math.pi**2 * r4) / asym:.6f}"
      " (-> 1 as r -> infinity)")
CHECK_CLOSE(special.k1(r4) / (4 * math.pi**2 * r4) / asym, 1 + 3 / (8 * r4) - 15 / (128 * r4**2), 2e-3,
            "large-r asymptotics of K1")

example("2.5", "A Schwinger function is a sum of decaying exponentials")
xg, hg = qfd.grid(1200, 16.0)
Hq = qfd.fd_hamiltonian(0.5 * xg**2 + 0.25 * xg**4, hg)
Eq, Vq = qfd.eigenstates(Hq, k=40, h=hg)
x0n = (Vq[:, 0] * xg) @ Vq * hg           # <0|x|n>
wts = x0n**2
print("V = x^2/2 + x^4/4 (lambda = 6 in lambda x^4/4!), 1200-point grid on [-8, 8]:")
print(f"  E_0 = {Eq[0]:.6f}   E_1 - E_0 = {Eq[1] - Eq[0]:.6f}   E_3 - E_0 = {Eq[3] - Eq[0]:.6f}")
print("  |<0|x|n>|^2, n = 1..5: " + " ".join(f"{wts[k]:.3e}" for k in range(1, 6)))
CHECK(max(wts[0], wts[2], wts[4]) < 1e-20, "even states have zero weight (parity)")
CHECK(min(wts[1], wts[3], wts[5]) > 0, "odd-state weights are positive")
print("   tau    G(tau) spectral sum   G(tau) = <x e^(-(H-E0)tau) x>   m_eff(tau) = -d ln G/d tau")
xpsi0 = xg * Vq[:, 0]
for tau in (0.0, 0.5, 1.0, 2.0, 4.0):
    g_sum = float(np.sum(wts * np.exp(-(Eq - Eq[0]) * tau)))
    prop = linalg.expm(-(Hq - Eq[0] * np.eye(len(xg))) * tau) @ xpsi0
    g_exp = float(xpsi0 @ prop * hg)
    meff = float(np.sum(wts * (Eq - Eq[0]) * np.exp(-(Eq - Eq[0]) * tau))) / g_sum
    print(f"  {tau:4.1f}   {g_sum:.8f}          {g_exp:.8f}                    {meff:.5f}")
    CHECK_CLOSE(g_sum, g_exp, 1e-9, f"spectral sum = matrix exponential at tau = {tau}")
CHECK_CLOSE(float(np.sum(wts)), float(np.sum(Vq[:, 0] ** 2 * xg**2) * hg), 1e-12, "G(0) = <0|x^2|0>")
CHECK(abs(meff - (Eq[1] - Eq[0])) < 1e-5, "m_eff -> E_1 - E_0 at long tau")

# ===========================================================================
# 2.2 The quantum-statistical dictionary
# ===========================================================================
example("2.6", "The oscillator's partition function from N time slices")
beta = 2.0
z_exact = 1 / (2 * math.sinh(beta / 2))
print(f"omega = 1, beta = 2: Z = 1/(2 sinh(beta/2)) = {z_exact:.8f}")
print("     N     a = beta/N   Z_N (det)     1/(2 sinh(N mhat/2))   Z_N - Z       ratio")
prev = None
for N6 in (4, 8, 16, 32, 64):
    sp = beta / N6
    zN = math.exp(qfd.lattice_log_partition_1d(N6, 1.0, sp))
    zc = 1 / (2 * math.sinh(N6 * float(qfd.lattice_mass(1.0, sp)) / 2))
    err = zN - z_exact
    ratio = "" if prev is None else f"{prev / err:.4f}"
    print(f"  {N6:4d}   {sp:8.5f}     {zN:.8f}    {zc:.8f}             {err:+.4e}   {ratio}")
    CHECK_CLOSE(zN, zc, 1e-11, f"det = lattice closed form, N = {N6}")
    # leading error: Z_N - Z = (beta a^2/48) cosh(beta/2)/(2 sinh^2(beta/2)) * ... check sign and order
    if prev is not None:
        CHECK(3.8 < prev / err < 4.1, "error falls by ~4 per halving of a (N = %d)", N6)
    prev = err
lead = beta * (beta / 64) ** 2 / 48 * math.cosh(beta / 2) / (2 * math.sinh(beta / 2) ** 2)
print(f"  leading error (beta a^2/48) cosh(beta/2)/(2 sinh^2(beta/2)) at N = 64: {lead:+.4e}")
CHECK_CLOSE(prev, lead, 2e-3 * lead, "Z_N - Z = beta a^2 cosh(beta/2)/(96 sinh^2(beta/2))")

example("2.7", "A fermionic mode needs antiperiodic time")
r7 = lambda N, b: 1 - b / N
for N7 in (2, 3):
    rr = r7(N7, 2.0)
    Mf = np.eye(N7) - rr * np.eye(N7, k=-1)
    Mf[0, N7 - 1] = rr                    # antiperiodic: psi_{-1} = -psi_{N-1}
    g = qfd.grassmann_gaussian(Mf)
    print(f"  N = {N7}: Grassmann integral {g:.8f}   det M {np.linalg.det(Mf):.8f}   1 + (1 - a omega)^N {1 + rr**N7:.8f}")
    CHECK_CLOSE(g, 1 + rr**N7, 1e-12, f"Grassmann integral = 1 + r^N at N = {N7}")
print("omega = 1, beta = 2:     antiperiodic det        periodic det")
for N7 in (10, 100, 1000, 10000):
    rr = r7(N7, 2.0)
    print(f"  N = {N7:5d}:           {1 + rr**N7:.8f}              {1 - rr**N7:.8f}")
    CHECK_CLOSE(1 + rr**N7, 1 + math.exp(-2.0), 1.5 / N7, f"antiperiodic -> 1 + e^(-beta omega), N = {N7}")
print(f"  Tr e^(-beta omega n)   = 1 + e^(-2) = {1 + math.exp(-2):.8f}")
print(f"  Tr (-1)^n e^(-beta omega n) = 1 - e^(-2) = {1 - math.exp(-2):.8f}")
Mp = np.eye(3) - 0.5 * np.eye(3, k=-1)
Mp[0, 2] = -0.5                           # periodic: psi_{-1} = +psi_{N-1}
CHECK_CLOSE(qfd.grassmann_gaussian(Mp), 1 - 0.5**3, 1e-12, "periodic Grassmann integral = 1 - r^N")
CHECK_CLOSE(1 + math.exp(-2.0), sum(math.exp(-2.0 * n) for n in (0, 1)), 1e-15, "two-state trace")

example("2.8", "Matsubara modes and the determinant identity")
N8, M8 = 8, 0.5
mh8 = float(qfd.lattice_mass(M8, 1.0))
eig8 = np.sort(np.linalg.eigvalsh(qfd.free_field_kernel((N8,), M8, 1.0)))
modes = np.sort(M8**2 + 4 * np.sin(math.pi * np.arange(N8) / N8) ** 2)
print(f"N = 8 ring, M = ma = 0.5: eigenvalues of -Delta + M^2 = M^2 + 4 sin^2(pi k/N):")
print("  " + "  ".join(f"{v:.6f}" for v in eig8))
CHECK(np.max(np.abs(eig8 - modes)) < 1e-12, "kernel eigenvalues = M^2 + 4 sin^2(pi k/N)")
prod = float(np.prod(modes))
print(f"  product = {prod:.8f}   4 sinh^2(N mhat/2) = {4 * math.sinh(N8 * mh8 / 2) ** 2:.8f}   "
      f"2 cosh(N mhat) - 2 = {2 * math.cosh(N8 * mh8) - 2:.8f}")
CHECK_CLOSE(prod, 4 * math.sinh(N8 * mh8 / 2) ** 2, 1e-12, "determinant identity")
bt = 4.0
nn = np.arange(1, 10**6 + 1)
cont = math.exp(float(np.sum(np.log1p((bt / (2 * math.pi * nn)) ** 2))))
print(f"continuum, beta omega = 4: prod_(n=1..10^6) (1 + (2/(pi n))^2) = {cont:.5f}"
      f" = sinh(2)/2 = {math.sinh(2) / 2:.5f}")
CHECK_CLOSE(cont, math.sinh(2) / 2, 1e-6, "Euler's product for sinh")

example("2.9", "The dictionary in physical units")
hbarc = qfd.HBARC_MEV_FM
m_pi = 139.57039  # MeV, charged pion
xi_pi = hbarc / m_pi
print(f"hbar c = {hbarc:.6f} MeV fm")
print(f"charged pion, m c^2 = 139.570 MeV: correlation length xi = hbar/(m c) = {xi_pi:.4f} fm")
CHECK_CLOSE(xi_pi, 1.41383, 1e-4, "pion Compton wavelength / 2 pi")
t150 = 150.0
print(f"k_B T = 150 MeV: T = {t150 * 1e6 * qfd.EV / qfd.K_B:.4e} K, imaginary-time circle hbar c/(k_B T) = {hbarc / t150:.4f} fm")
CHECK_CLOSE(t150 * 1e6 * qfd.EV / qfd.K_B, 1.7406e12, 1e-4, "150 MeV in kelvin")
CHECK_CLOSE(hbarc / t150, 1.31551, 1e-4, "150 MeV circle in fm")
tau_room = qfd.HBAR / (qfd.K_B * 300.0)
print(f"T = 300 K: hbar/(k_B T) = {tau_room * 1e15:.3f} fs")
CHECK_CLOSE(tau_room * 1e15, 25.46, 1e-3, "room-temperature imaginary-time circle")
CHECK_CLOSE(hbarc, 197.3269804, 1e-9, "hbar c from CODATA")

example("2.10", "Sampling the lattice field as a Markov chain")
rho = math.exp(-mh)
var0 = a / (2 * math.sinh(mh))
rng = np.random.default_rng(20261206)
chains, length = 100, 20000
phi = np.empty((chains, length))
phi[:, 0] = math.sqrt(var0) * rng.standard_normal(chains)
noise = math.sqrt(var0 * (1 - rho**2)) * rng.standard_normal((chains, length))
for k in range(1, length):
    phi[:, k] = rho * phi[:, k - 1] + noise[:, k]
print(f"AR(1): phi_(n+1) = e^(-mhat) phi_n + noise, e^(-mhat) = {rho:.6f}, var = a/(2 sinh mhat) = {var0:.6f}")
print(f"{chains} independent chains of {length} steps (seeded), averaged over position:")
print("   n   x = n a   <phi_j phi_(j+n)> sampled     exact a e^(-mhat n)/(2 sinh mhat)")
for k in (0, 1, 2, 4, 8):
    per_chain = np.mean(phi[:, : length - 8] * phi[:, k : length - 8 + k], axis=1)
    mean, err = per_chain.mean(), per_chain.std(ddof=1) / math.sqrt(chains)
    ex = float(qfd.lattice_propagator_1d(k, m, a))
    print(f"  {k:2d}   {k * a:5.1f}     {mean:.4f} +- {err:.4f}            {ex:.4f}")
    CHECK(abs(mean - ex) < 4 * err, "sampled correlator within 4 sigma at n = %d", k)
CHECK_CLOSE(var0 * rho**3, float(qfd.lattice_propagator_1d(3, m, a)), 1e-14, "AR(1) covariance = lattice propagator")

# ===========================================================================
# 2.3 The free field on a lattice
# ===========================================================================
example("2.11", "The kernel of a six-site ring")
A6 = qfd.free_field_kernel((6,), m, a)
print("m = 1, a = 0.5: A = (1/a)(-Delta_lat + m^2 a^2) =")
for row in A6:
    print("  [" + " ".join(f"{v:5.2f}" for v in row) + " ]")
CHECK_CLOSE(A6[0, 0], (2 + (m * a) ** 2) / a, 1e-15, "diagonal (2 + m^2 a^2)/a = 4.5")
CHECK_CLOSE(A6[0, 1], -1 / a, 1e-15, "off-diagonal -1/a = -2")
CHECK_CLOSE(A6[0, 5], -1 / a, 1e-15, "corner -1/a (periodic)")
CHECK(np.count_nonzero(A6) == 18, "three nonzero entries per row")

example("2.12", "Lattice momenta and the Brillouin-zone integral")
N12 = 8
eig12 = np.sort(np.linalg.eigvalsh(qfd.free_field_kernel((N12,), m, a)))
print(f"N = 8, m = 1, a = 0.5: p = 2 pi k/(N a), phat^2 = (4/a^2) sin^2(p a/2)")
print("   k     p          p^2         phat^2      a (m^2 + phat^2)")
pred12 = []
for k in range(0, 5):
    p = 2 * math.pi * k / (N12 * a)
    ph2 = 4 / a**2 * math.sin(p * a / 2) ** 2
    pred12 += [a * (m**2 + ph2)] * (1 if k in (0, 4) else 2)
    print(f"  {k:2d}   {p:8.5f}   {p * p:9.5f}   {ph2:9.5f}    {a * (m * m + ph2):9.5f}")
CHECK(np.max(np.abs(eig12 - np.sort(pred12))) < 1e-12, "eigenvalues of A = a (m^2 + phat^2), with multiplicity")
print("G(n) = a int_(-pi)^(pi) dk/2 pi cos(k n)/(m^2 a^2 + 2 - 2 cos k):")
for n12 in (0, 1, 3):
    q = a * integrate.quad(lambda k: math.cos(k * n12) / ((m * a) ** 2 + 2 - 2 * math.cos(k)),
                           -math.pi, math.pi)[0] / (2 * math.pi)
    cf = a * math.exp(-mh * n12) / (2 * math.sinh(mh))
    print(f"  n = {n12}: quadrature {q:.10f}   residue a e^(-mhat n)/(2 sinh mhat) {cf:.10f}")
    CHECK_CLOSE(q, cf, 1e-12, f"BZ integral = residue formula at n = {n12}")

example("2.13", "The 64-site propagator against the continuum")
N13 = 64
G13 = np.linalg.inv(qfd.free_field_kernel((N13,), m, a))[0]
n13 = np.arange(N13)
Gper = qfd.lattice_propagator_1d(n13, m, a, sites=N13)
Ginf = qfd.lattice_propagator_1d(n13, m, a)
print(f"m = 1, a = 0.5, N = 64: cosh(mhat) = 1 + m^2 a^2/2 = {1 + (m * a) ** 2 / 2:.6f}, mhat = {mh:.8f}")
print("    x = n a   A^-1          closed form    continuum e^(-m x)/(2m)")
for k in (0, 1, 2, 4, 8):
    print(f"    {k * a:5.1f}    {G13[k]:.8f}   {Ginf[k]:.8f}     {math.exp(-m * k * a) / (2 * m):.8f}")
CHECK(np.max(np.abs(G13 - Gper)) < 1e-12, "A^-1 = periodic closed form, all 64 separations")
CHECK(np.max(np.abs(Gper[:9] - Ginf[:9])) < 1e-12, "periodic = infinite-lattice form for n <= 8")
CHECK_CLOSE(mh, math.acosh(1.125), 1e-15, "mhat = arccosh(1.125)")
CHECK_CLOSE(G13[0], a / (2 * math.sinh(mh)), 1e-12, "G(0) = a/(2 sinh mhat)")
CHECK_CLOSE(G13[0], 1 / math.sqrt(m * m * (4 + (m * a) ** 2)), 1e-12, "G(0) = 1/sqrt(m^2(4 + m^2 a^2))")

example("2.14", "Images on a short ring")
N14 = 8
G14 = np.linalg.inv(qfd.free_field_kernel((N14,), m, a))[0]
print("N = 8, m = 1, a = 0.5 (Na = 4):")
print("   n    A^-1          image sum (j = -40..40)   cosh form        infinite lattice")
for k in range(0, 5):
    imgs = sum(a * math.exp(-mh * abs(k + j * N14)) / (2 * math.sinh(mh)) for j in range(-40, 41))
    cf = float(qfd.lattice_propagator_1d(k, m, a, sites=N14))
    print(f"  {k:2d}    {G14[k]:.8f}    {imgs:.8f}                {cf:.8f}       {float(qfd.lattice_propagator_1d(k, m, a)):.8f}")
    CHECK_CLOSE(imgs, cf, 1e-13, f"image sum = cosh form at n = {k}")
    CHECK_CLOSE(G14[k], cf, 1e-13, f"A^-1 = cosh form at n = {k}")

example("2.15", "Reading the mass off the correlator")
meff = qfd.effective_mass(G13, a)
print("effective mass ln(G(n)/G(n+1))/a, N = 64, m = 1, a = 0.5:")
print("  n = 0..4:   " + "  ".join(f"{v:.8f}" for v in meff[:5]))
print("  n = 28..31: " + "  ".join(f"{v:.8f}" for v in meff[28:32]))
pred15 = [math.log(math.cosh(mh * (N13 / 2 - k)) / math.cosh(mh * (N13 / 2 - k - 1))) / a for k in range(28, 32)]
print("  cosh-form prediction ln[cosh(mhat(N/2-n))/cosh(mhat(N/2-n-1))]/a:")
print("              " + "  ".join(f"{v:.8f}" for v in pred15))
CHECK(np.max(np.abs(meff[:5] - mh / a)) < 1e-10, "effective mass = mhat/a for n = 0..4")
CHECK(np.max(np.abs(meff[28:32] - np.array(pred15))) < 1e-9, "wrap-around effective mass")
CHECK_CLOSE(meff[31], math.log(1.125) / a, 1e-10, "m_eff(31) = ln(cosh mhat)/a = 2 ln 1.125")
print(f"  correlation length xi = a/mhat = {a / mh:.6f} (continuum 1/m = 1)")
CHECK_CLOSE(a / mh, 1.010238, 1e-6, "xi = a/mhat")

example("2.16", "The continuum limit at fixed distance")
print("G(x) on the infinite lattice at x = 1 and x = 3 (m = 1), against e^(-m x)/(2m):")
print("     a       G(1)          (G/Gc - 1)/a^2    G(3)          (G/Gc - 1)/a^2")
for sp in (0.5, 0.25, 0.125, 0.0625):
    g1 = float(qfd.lattice_propagator_1d(round(1 / sp), m, sp))
    g3 = float(qfd.lattice_propagator_1d(round(3 / sp), m, sp))
    c1, c3 = math.exp(-1) / 2, math.exp(-3) / 2
    d1, d3 = (g1 / c1 - 1) / sp**2, (g3 / c3 - 1) / sp**2
    print(f"  {sp:6.4f}   {g1:.8f}    {d1:+.6f}         {g3:.8f}    {d3:+.6f}")
CHECK_CLOSE(d1, -1 / 12, 2e-3, "(G/Gc - 1)/a^2 -> m^2(m x/24 - 1/8) = -1/12 at x = 1")
CHECK(abs(d3) < 2e-3, "a^2 coefficient vanishes at x = 3/m")
print(f"  continuum e^(-1)/2 = {math.exp(-1) / 2:.8f}; leading coefficient m x/24 - 1/8 = -1/12 at x = 1, 0 at x = 3")

example("2.17", "The lattice mass is not the bare mass")
print("m = 1:     mhat/a - m      -m^3 a^2/24 + 3 m^5 a^4/640   difference")
for sp in (0.5, 0.25, 0.125):
    diff = float(qfd.lattice_mass(m, sp)) / sp - m
    series = -m**3 * sp**2 / 24 + 3 * m**5 * sp**4 / 640
    print(f"  a = {sp:5.3f}: {diff:+.8f}     {series:+.8f}                  {diff - series:+.2e}")
    nxt = -5 * m**7 * sp**6 / 7168
    CHECK_CLOSE(diff - series, nxt, 0.05 * abs(nxt), f"remainder = next term -5 m^7 a^6/7168 at a = {sp}")

example("2.18", "Tuning the bare mass to hold the physics fixed")
print("m_phys = 1: bare m(a) = (2/a) sinh(m_phys a/2)")
print("      a      m(a)         measured mhat/a   m(a) - 1     a^2/24")
for sp in (2.0, 0.5, 0.25, 0.125):
    mb = 2 / sp * math.sinh(sp / 2)
    meas = float(qfd.lattice_mass(mb, sp)) / sp
    print(f"  {sp:6.3f}   {mb:.8f}   {meas:.8f}        {mb - 1:.3e}    {sp * sp / 24:.3e}")
    CHECK_CLOSE(meas, 1.0, 1e-14, f"tuned bare mass gives mhat/a = 1 at a = {sp}")
    if sp < 1:
        CHECK_CLOSE(mb - 1, sp * sp / 24, 0.01 * sp * sp / 24 + sp**4 / 1920 * 1.01, "m(a) - 1 ~ a^2/24")

example("2.19", "Why the tuning diverges once fields interact")
print("G(0) = <phi(x)^2> at fixed physical m = 1, in physical units, d = 1, 2, 4:")
print("     a       d = 1          d = 2         (1/4pi) ln(32/(m a)^2)   d = 4 times a^2")
for sp in (0.5, 0.1, 0.02, 0.004):
    g1 = tadpole(1, sp) * sp
    g2 = tadpole(2, sp)
    g4 = tadpole(4, sp) / sp**2
    print(f"  {sp:6.3f}   {g1:.8f}     {g2:.8f}    {math.log(32 / sp**2) / (4 * math.pi):.8f}"
          f"               {g4 * sp * sp:.8f}")
    CHECK_CLOSE(g1, sp / math.sqrt(sp * sp * (4 + sp * sp)), 1e-10, f"d = 1 proper time = closed form at a = {sp}")
    if sp <= 0.1:
        CHECK(abs(g2 - math.log(32 / sp**2) / (4 * math.pi)) < sp * sp * (1 + abs(math.log(sp))),
              "d = 2 approaches (1/4pi) ln(32/(ma)^2) at a = %g", sp)
fft4 = qfd.lattice_propagator_fourier((24, 24, 24, 24), 0.5)[0, 0, 0, 0]
print(f"  check, d = 4 at M = ma = 0.5: proper time {tadpole(4, 0.5):.8f}   24^4 momentum sum {fft4:.8f}")
CHECK_CLOSE(tadpole(4, 0.5), fft4, 1e-7, "4D tadpole: proper time = momentum sum")
fft2 = qfd.lattice_propagator_fourier((256, 256), 0.5)[0, 0]
CHECK_CLOSE(tadpole(2, 0.5), fft2, 1e-9, "2D tadpole: proper time = momentum sum")
CHECK(abs(tadpole(4, 0.004) - 0.1549) < 1e-4, "4D massless tadpole constant ~ 0.1549")

# ===========================================================================
# 2.4 Transfer matrices and reflection positivity
# ===========================================================================
example("2.20", "e^(-S) is a product of transfer-matrix elements")
M20 = m * a
rng20 = np.random.default_rng(7)
phi20 = rng20.standard_normal(5)
Tfun = lambda x, y: math.exp(-0.25 * M20**2 * x * x - 0.5 * (x - y) ** 2 - 0.25 * M20**2 * y * y)
prodT = math.prod(Tfun(phi20[i], phi20[(i + 1) % 5]) for i in range(5))
S20 = 0.5 * phi20 @ qfd.free_field_kernel((5,), M20, 1.0) @ phi20
print("five sites, lattice-field units, M = ma = 0.5, phi = " + " ".join(f"{v:+.4f}" for v in phi20))
print(f"  -ln prod_n T(phi_n, phi_(n+1)) = {-math.log(prodT):.10f}")
print(f"  S = 1/2 phi.(-Delta + M^2).phi  = {S20:.10f}")
CHECK_CLOSE(-math.log(prodT), S20, 1e-12, "product of T = e^(-S)")
T20, grid20 = qfd.gaussian_transfer_matrix(m, a)
print(f"  grid matrix: {T20.shape[0]} x {T20.shape[1]}, field values in [{grid20[0]:.0f}, {grid20[-1]:.0f}],"
      " symmetric to rounding")
CHECK(np.max(np.abs(T20 - T20.T)) < 1e-15, "T is symmetric")

example("2.21", "The transfer-matrix spectrum")
lam_all = np.sort(np.linalg.eigvalsh(T20))[::-1]
lam = lam_all[:4]
pred21 = np.exp(-mh * (np.arange(4) + 0.5))
print("201 field values in [-10, 10], m = 1, a = 0.5:")
print("  lambda_k/sqrt(2 pi), k = 0..3: " + "  ".join(f"{v:.8f}" for v in lam / math.sqrt(2 * math.pi)))
print("  e^(-mhat (k + 1/2)):           " + "  ".join(f"{v:.8f}" for v in pred21))
CHECK(np.max(np.abs(lam / math.sqrt(2 * math.pi) - pred21)) < 1e-10, "eigenvalues = sqrt(2 pi) e^(-mhat(k+1/2))")
gap = math.log(lam[0] / lam[1])
print(f"  ln(lambda0/lambda1) = {gap:.8f} = mhat;  omega = mhat/a = {gap / a:.8f}")
CHECK_CLOSE(gap, mh, 1e-10, "gap = mhat")
CHECK_CLOSE(math.cosh(gap), 1 + (m * a) ** 2 / 2, 1e-10, "cosh(gap) = 1 + M^2/2 (Mehler matching)")

example("2.22", "One state in the phi channel")
lam_v, vec = np.linalg.eigh(T20)
order = np.argsort(lam_v)[::-1]
vec = vec[:, order]
phi_mat = vec[:, 0] @ (grid20[:, None] * vec[:, :6])  # <0|phi|k> in lattice-field units
w22 = phi_mat**2
print("|<0|phi|k>|^2 from the eigenvectors of T (lattice-field units):")
print("  " + "  ".join(f"k={k}: {w22[k]:.3e}" for k in range(1, 6)))
print(f"  k = 1: {w22[1]:.8f}   1/(2 sinh mhat) = {1 / (2 * math.sinh(mh)):.8f}")
CHECK_CLOSE(w22[1], 1 / (2 * math.sinh(mh)), 1e-10, "|<0|phi|1>|^2 = 1/(2 sinh mhat)")
CHECK(max(w22[2], w22[3], w22[4], w22[5]) < 1e-20, "no other state is reached by phi")
print(f"  physical units: a |<0|phi|1>|^2 = {a * w22[1]:.8f} = G(0) of Example 2.13")
CHECK_CLOSE(a * w22[1], G13[0], 1e-10, "a |<0|phi|1>|^2 = G(0)")

example("2.23", "One partition function, three ways")
nz = 16
lnz_det = qfd.lattice_log_partition_1d(nz, m, a)
lam_n = lam_all / math.sqrt(2 * math.pi)
lnz_tr = math.log(float(np.sum(lam_n[lam_n > 0] ** nz)))
omega, beta23 = mh / a, nz * a
lnz_osc = -math.log(2 * math.sinh(beta23 * omega / 2))
print(f"N = 16 sites, m = 1, a = 0.5, beta = N a = {beta23:.0f}, omega = mhat/a = {omega:.8f}:")
print(f"  ln Z: determinant {lnz_det:.8f}   Tr T^N {lnz_tr:.8f}")
print(f"        thermal oscillator -ln(2 sinh(beta omega/2)) {lnz_osc:.8f}")
CHECK_CLOSE(lnz_det, lnz_osc, 1e-10, "determinant = thermal oscillator")
CHECK_CLOSE(lnz_tr, lnz_osc, 1e-9, "Tr T^N = thermal oscillator")
cont23 = -math.log(2 * math.sinh(beta23 * m / 2))
print(f"  continuum oscillator (omega = m = 1): {cont23:.8f}")
CHECK_CLOSE(cont23, -math.log(2 * math.sinh(4.0)), 1e-15, "continuum ln Z")

example("2.24", "Long imaginary time projects onto the ground state")
print(f"free energy F = -ln Z/beta, m = 1, a = 0.5, omega/2 = {omega / 2:.8f}:")
print("     N    beta    F (determinant)   omega/2 + ln(1 - e^(-beta omega))/beta   F - omega/2")
for N24 in (2, 4, 8, 16, 32, 64):
    b24 = N24 * a
    F = -qfd.lattice_log_partition_1d(N24, m, a) / b24
    Fo = omega / 2 + math.log(1 - math.exp(-b24 * omega)) / b24
    print(f"  {N24:4d}   {b24:5.1f}    {F:.8f}        {Fo:.8f}                              {F - omega / 2:+.3e}")
    CHECK_CLOSE(F, Fo, 1e-10, f"F(beta) at N = {N24}")
CHECK_CLOSE(-lnz_osc / beta23, 0.49488744, 1e-8, "F at N = 16")

example("2.25", "The Ising chain: the same construction with a spin")
K25 = 1.0
T25 = np.array([[math.exp(K25), math.exp(-K25)], [math.exp(-K25), math.exp(K25)]])
l25 = np.sort(np.linalg.eigvalsh(T25))[::-1]
print(f"K = 1: T = [[e^K, e^-K], [e^-K, e^K]], eigenvalues {l25[0]:.7f}, {l25[1]:.7f}")
print(f"  2 cosh K = {2 * math.cosh(K25):.7f}, 2 sinh K = {2 * math.sinh(K25):.7f}")
CHECK_CLOSE(l25[0], 2 * math.cosh(K25), 1e-14, "lambda0 = 2 cosh K")
CHECK_CLOSE(l25[1], 2 * math.sinh(K25), 1e-14, "lambda1 = 2 sinh K")
zb = qfd.ising_ring_partition_brute(10, K25)
zt = l25[0] ** 10 + l25[1] ** 10
print(f"  N = 10 ring: Z by 2^10 configurations = {zb:.6f}   lambda0^N + lambda1^N = {zt:.6f}")
CHECK_CLOSE(zb, zt, 1e-12, "Z = Tr T^N")
c3 = ising_ring_correlator_brute(10, K25, 3)
t = math.tanh(K25)
print(f"  <s_0 s_3>: enumeration {c3:.8f}   (t^3 + t^7)/(1 + t^10) = {(t**3 + t**7) / (1 + t**10):.8f}, t = tanh K")
CHECK_CLOSE(c3, (t**3 + t**7) / (1 + t**10), 1e-12, "ring correlator")
xi25 = qfd.ising_chain_correlation_length(K25)
print(f"  xi = 1/ln(lambda0/lambda1) = {xi25:.7f} sites = 1/ln coth K = {1 / math.log(1 / t):.7f}")
CHECK_CLOSE(xi25, 1 / math.log(1 / t), 1e-12, "xi = 1/ln coth K")

example("2.26", "An antiferromagnet has no positive transfer matrix")
K26 = -0.5
t26 = math.tanh(K26)
l26 = np.linalg.eigvalsh(np.array([[math.exp(K26), math.exp(-K26)], [math.exp(-K26), math.exp(K26)]]))
print(f"K = -0.5: eigenvalues of T: {np.sort(l26)[::-1][0]:.7f}, {np.sort(l26)[::-1][1]:.7f}")
CHECK_CLOSE(min(l26), 2 * math.sinh(K26), 1e-14, "negative eigenvalue 2 sinh K")
c_link = ising_ring_correlator_brute(12, K26, 1)
c_site = ising_ring_correlator_brute(12, K26, 2)
ring = lambda r, N: (t26**r + t26**(N - r)) / (1 + t26**N)
print(f"  N = 12 ring, by enumeration:")
print(f"  link reflection, F = s_1:  <Theta(F) F> = <s_0 s_1>    = {c_link:+.8f}   (tanh K = {t26:+.8f})")
print(f"  site reflection, F = s_1:  <Theta(F) F> = <s_-1 s_1>   = {c_site:+.8f}   (tanh^2 K = {t26**2:+.8f})")
CHECK_CLOSE(c_link, ring(1, 12), 1e-12, "link correlator, ring formula")
CHECK_CLOSE(c_site, ring(2, 12), 1e-12, "site correlator, ring formula")
CHECK(c_link < 0 and c_site > 0, "link reflection positivity fails, site holds")
T2 = np.array([[math.exp(K26), math.exp(-K26)], [math.exp(-K26), math.exp(K26)]]) @ \
     np.array([[math.exp(K26), math.exp(-K26)], [math.exp(-K26), math.exp(K26)]])
print(f"  two steps: eigenvalues of T^2: {np.sort(np.linalg.eigvalsh(T2))[::-1][0]:.7f}, {np.sort(np.linalg.eigvalsh(T2))[::-1][1]:.7f}")
CHECK(np.all(np.linalg.eigvalsh(T2) > 0), "T^2 is positive")

example("2.27", "The Hamiltonian behind the transfer matrix")
Hk = -np.log(lam_all[:6] / math.sqrt(2 * math.pi)) / a
print("H = -(1/a) ln(T/sqrt(2 pi)), levels k = 0..5 (m = 1, a = 0.5):")
print("  " + "  ".join(f"{v:.8f}" for v in Hk))
print("  omega (k + 1/2):")
print("  " + "  ".join(f"{omega * (k + 0.5):.8f}" for k in range(6)))
CHECK(np.max(np.abs(Hk - omega * (np.arange(6) + 0.5))) < 1e-8, "levels = omega(k + 1/2)")
print("  the leading 30 eigenvalues of T are all positive")
CHECK(np.all(lam_all[:30] > 0), "leading 30 eigenvalues positive")
# the Gaussian factor e^{-(x-y)^2/2} has positive Fourier transform: Toeplitz part positive
K_toe = np.exp(-0.5 * (grid20[:, None] - grid20[None, :]) ** 2)
fourier = math.sqrt(2 * math.pi) * math.exp(-0.5 * (math.pi / (grid20[1] - grid20[0])) ** 2)
CHECK(fourier > 0, "Fourier transform of the Gaussian is positive")

example("2.28", "An improved action and its ghost")
M28 = 1.0
c1 = 4 - math.sqrt(9 - 3 * M28**2)
c2 = 4 + math.sqrt(9 - 3 * M28**2)
E1, E2 = math.acosh(c1), math.acosh(c2)
w1 = 3 / ((c2 - c1) * math.sinh(E1))
w2 = -3 / ((c2 - c1) * math.sinh(E2))
N28 = 64
G28 = np.linalg.inv(improved_kernel_1d(N28, M28))[0]
print("M = ma = 1, kernel M^2 + (phi_(n+2) - 16 phi_(n+1) + 30 phi_n - ...)/12:")
print(f"  poles: cosh E = 4 -+ sqrt(9 - 3M^2): E1 = {E1:.8f}, E2 = {E2:.8f}")
print(f"  standard action: mhat = 2 arcsinh(M/2) = {float(qfd.lattice_mass(M28, 1.0)):.8f}; continuum 1")
print(f"  weights: w1 = {w1:+.8f}, w2 = {w2:+.8f}")
print("   n    G(n) (64-site inverse)   w1 e^(-E1 n) + w2 e^(-E2 n)")
for k in range(0, 4):
    two = w1 * math.exp(-E1 * k) + w2 * math.exp(-E2 * k)
    print(f"  {k:2d}    {G28[k]:.10f}             {two:.10f}")
    CHECK_CLOSE(G28[k], two, 1e-12, f"improved propagator = two exponentials at n = {k}")
gram = np.array([[G28[2], G28[3]], [G28[3], G28[4]]])
det28 = float(np.linalg.det(gram))
pred_det = w1 * w2 * math.exp(-2 * E1 - 2 * E2) * (math.exp(-E1) - math.exp(-E2)) ** 2
print(f"  F = c1 phi_1 + c2 phi_2: Gram matrix <phi_-i phi_j> = G(i + j), det = {det28:+.6e}")
print(f"  w1 w2 e^(-2E1 - 2E2)(e^(-E1) - e^(-E2))^2 = {pred_det:+.6e}")
CHECK_CLOSE(det28, pred_det, 1e-9, "Gram determinant = w1 w2 (...)^2")
CHECK(det28 < 0, "Gram determinant is negative: reflection positivity fails")
ev = np.linalg.eigvalsh(gram)
print(f"  Gram eigenvalues: {ev[0]:+.6e}, {ev[1]:+.6e}")
CHECK(ev[0] < 0 < ev[1], "one negative Gram eigenvalue")
G_std = qfd.lattice_propagator_1d(np.arange(5), M28, 1.0)
det_std = G_std[2] * G_std[4] - G_std[3] ** 2
CHECK(abs(det_std) < 1e-15, "standard action (one exponential): Gram determinant zero")
me_imp = qfd.effective_mass(G28[:4], 1.0)
CHECK(np.all(me_imp < E1), "improved-action effective mass approaches E1 from below")

# ===========================================================================
# Exercise answers
# ===========================================================================
print("\n--- Exercise answers")
xi = qfd.ising_chain_correlation_length(0.5)
print(f"  Ising chain K = 0.5: xi = {xi:.7f} sites; 1/ln(coth K) = {1 / math.log(1 / math.tanh(0.5)):.7f}")
CHECK_CLOSE(xi, 1.2954428, 1e-7, "Ex Ising chain xi at K = 0.5")
m_bare = 2 * math.sinh(0.5)
print(f"  bare mass for mhat/a = 1 at a = 1: m = 2 sinh(1/2) = {m_bare:.7f}")
CHECK_CLOSE(float(qfd.lattice_mass(m_bare, 1.0)), 1.0, 1e-14, "Ex tuned bare mass")
CHECK_CLOSE(m_bare, 1.0421906, 1e-7, "Ex tuned bare mass value")
g16 = np.linalg.inv(qfd.free_field_kernel((16,), m, a))[0, 0]
g16_th = a / math.tanh(16 * mh / 2) / (2 * math.sinh(mh))
print(f"  <phi^2> at N = 16, beta = 8: lattice {g16:.8f}, formula {g16_th:.8f}, continuum coth(4)/2 = {1 / math.tanh(4) / 2:.8f}")
CHECK_CLOSE(g16, g16_th, 1e-12, "Ex thermal <phi^2>")
CHECK_CLOSE(g16, 0.48542431, 1e-8, "Ex thermal <phi^2> value")
g_a = qfd.lattice_propagator_fourier((1024, 1024), 0.1)[0, 0]
g_b = qfd.lattice_propagator_fourier((1024, 1024), 0.05)[0, 0]
print(f"  2D 1024^2: G(0) = {g_a:.5f} (m = 0.1), {g_b:.5f} (m = 0.05), difference {g_b - g_a:.5f}, ln4/(4pi) = {math.log(4) / (4 * math.pi):.5f}")
CHECK_CLOSE(g_b - g_a, tadpole(2, 0.05) - tadpole(2, 0.1), 1e-9, "Ex 2D difference, two methods")
CHECK_CLOSE(g_b - g_a, math.log(4) / (4 * math.pi), 1e-3, "Ex 2D difference ~ ln4/4pi")
# Exercise 2.4: short-distance ratio at r = 0.1
z = 0.1
ratio = z * special.k1(z)
print(f"  4D propagator ratio to massless at r = 0.1: {ratio:.5f}; series 1 + (z^2/2) ln(z/2) + (z^2/4)(2 gamma - 1) = "
      f"{1 + z * z / 2 * math.log(z / 2) + z * z / 4 * (2 * np.euler_gamma - 1):.5f}")
CHECK_CLOSE(ratio, 0.98538, 1e-5, "Ex 4D short-distance ratio")
CHECK_CLOSE(ratio, 1 + z * z / 2 * math.log(z / 2) + z * z / 4 * (2 * np.euler_gamma - 1), 1e-4, "Ex K1 series")
# Exercise 2.5: m_eff(0) from two weights
w1e, w3e = float(wts[1]), float(wts[3])
me0 = (w1e * (Eq[1] - Eq[0]) + w3e * (Eq[3] - Eq[0])) / (w1e + w3e)
print(f"  m_eff(0) from n = 1, 3: {me0:.5f}")
CHECK_CLOSE(me0, 1.40903, 2e-5, "Ex m_eff(0) two-state estimate")
# Exercise 2.8: N = 3 antiperiodic determinant
CHECK_CLOSE(1 + (1 / 3) ** 3, 1.03703704, 1e-8, "Ex 1 + 1/27")
# Exercise 2.11: 155 MeV circle
print(f"  hbar c/(155 MeV) = {hbarc / 155:.3f} fm; ratio to xi_pi {hbarc / 155 / xi_pi:.3f}")
CHECK_CLOSE(hbarc / 155, 1.273, 1e-3, "Ex 155 MeV circle")
CHECK_CLOSE(hbarc / 155 / xi_pi, 0.90, 0.01, "Ex circle about 10% shorter than xi_pi")
# Exercise 2.13
CHECK_CLOSE(2 * math.asinh(0.25), math.acosh(1.125), 1e-15, "Ex arcsinh = arccosh form")
CHECK_CLOSE(math.asinh(0.25), 0.24746646, 1e-8, "Ex arcsinh(0.25)")
# Exercise 2.16: thermal enhancement and lattice deficit
CHECK_CLOSE(1 / math.tanh(4) - 1, 6.7e-4, 0.1e-4 + 1e-6, "Ex coth 4 - 1")
CHECK_CLOSE(g16 / (1 / math.tanh(4) / 2), 0.970, 1e-3, "Ex lattice deficit 3%")
# Exercise 2.17
CHECK_CLOSE(2 * math.log(1.125), 0.23556607, 1e-8, "Ex m_eff(N/2 - 1)")
# Exercise 2.18: relative deviation at x = 3, a = 0.5
g3_05 = float(qfd.lattice_propagator_1d(6, m, 0.5)) / (math.exp(-3) / 2) - 1
CHECK_CLOSE(g3_05, 9.0e-5, 0.1e-5, "Ex relative deviation at x = 3")
# Exercise 2.19 check value
CHECK_CLOSE(2 * math.asinh(1.0421906 / 2), 1.0, 1e-7, "Ex bare mass round trip")
# Exercise 2.21: bare m^2 in 4D at a = 0.1, lambda = 1
g0_4d = tadpole(4, 0.1) / 0.01
print(f"  4D, a = 0.1: G(0) = {g0_4d:.2f}, (lambda/2) G(0) = {g0_4d / 2:.2f}, bare m^2 = {1 - g0_4d / 2:.2f}")
CHECK_CLOSE(g0_4d / 2, 7.72, 1e-3, "Ex tadpole shift")
CHECK_CLOSE(1 - g0_4d / 2, -6.72, 1e-3, "Ex bare m^2")
# Exercise 2.22: mu = sinh(mhat)/mhat
CHECK_CLOSE(math.sinh(mh) / mh, 1.04133, 1e-5, "Ex oscillator mass mu")
# Exercise 2.26: large-K xi
CHECK_CLOSE(math.exp(2) / 2, 3.6945, 1e-4, "Ex e^2/2")
# Exercise 2.27: gap from the free energy
dF = -4.548e-5
gap27 = -math.log(1 - math.exp(8 * dF)) / 8
print(f"  gap from F at beta = 8: {gap27:.5f}")
CHECK_CLOSE(gap27, 0.98987, 1e-4, "Ex gap from free energy")
# Exercise 2.29: ghost at M = 0
CHECK_CLOSE(math.acosh(7), 2.6339, 1e-4, "Ex ghost energy arccosh 7")

sys.exit(book_finish(2))
