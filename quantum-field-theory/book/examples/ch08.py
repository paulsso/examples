#!/usr/bin/env python3
"""ch08.py - the worked examples of Chapter 8, The Electromagnetic Field and Photons.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form, a second method, or a known constant.
Natural Heaviside-Lorentz units (hbar = c = 1, alpha = e^2/4pi), metric
(+, -, -, -), four-vectors as arrays (t, x, y, z). dA[mu, nu] = d_mu A_nu
with both indices down, as in qft.em_field_strength.

Run: make -C quantum-field-theory book-check CH=8
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qft

import itertools
from scipy import integrate, special
from scipy import constants as sc

G = qft.METRIC                    # g_{mu nu} = g^{mu nu} = diag(1, -1, -1, -1)
E_HL = math.sqrt(4 * math.pi * qft.ALPHA)   # Heaviside-Lorentz unit charge


def tiny(x, floor):
    """Print a round-off-sized number without platform-dependent digits."""
    return f"< {floor:.0e}" if abs(x) < floor else f"{x:.1e}"


def clean(values, fmt="{:+.6f}"):
    return ", ".join(fmt.format(round(float(v), 9) + 0.0) for v in values)


def mdot(a, b):
    """Minkowski product a.b = a^0 b^0 - a.b (no complex conjugation)."""
    return a @ G @ b


def levi_civita4():
    """eps^{mu nu rho sigma} with eps^{0123} = +1."""
    eps = np.zeros((4, 4, 4, 4))
    for perm in itertools.permutations(range(4)):
        p = list(perm)
        sign = 1
        for i in range(4):
            for j in range(i + 1, 4):
                if p[i] > p[j]:
                    sign = -sign
        eps[tuple(perm)] = sign
    return eps


def levi_civita3():
    eps = np.zeros((3, 3, 3))
    eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1.0
    eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1.0
    return eps


def grad4(f, x, h):
    """Central-difference gradient d_mu f at x (f returns an array)."""
    out = []
    for mu in range(4):
        e = np.zeros(4)
        e[mu] = h
        out.append((f(x + e) - f(x - e)) / (2 * h))
    return np.array(out)


def lagrangian_maxwell(dA):
    f_low = qft.em_field_strength(dA)
    f_up = G @ f_low @ G
    return -0.25 * np.sum(f_low * f_up)


# ============================================================================
#  8.1 The classical Maxwell field
# ============================================================================

# --- Example 8.1: E, B and the invariants from F
example("8.1", "E, B and the invariants of F")
e_vec = np.array([0.3, -0.4, 1.2])
b_vec = np.array([0.5, 0.1, -0.7])
dA = qft.em_gradient_for_fields(e_vec, b_vec)
F = qft.em_field_strength(dA)
e_from_f = F[0, 1:]                                  # E^i = F_{0i}
b_from_f = -np.array([F[2, 3], F[3, 1], F[1, 2]])    # F_{ij} = -eps_{ijk} B^k
F_up = G @ F @ G
ff = np.sum(F * F_up)
eps4 = levi_civita4()
F_dual_up = 0.5 * np.einsum("mnrs,rs->mn", eps4, F)  # F~^{mu nu} = 1/2 eps^{mu nu rho sigma} F_{rho sigma}
ffdual = np.sum(F * F_dual_up)
T = qft.em_belinfante_stress_tensor(dA)
print("F_{mu nu} (rows mu = t, x, y, z):")
for row in F:
    print("  " + "  ".join(f"{v:+.2f}" for v in row))
print(f"E = F_0i = ({clean(e_from_f, '{:+.2f}')}),  B = ({clean(b_from_f, '{:+.2f}')})")
print(f"F_mn F^mn = {ff:+.4f}   2(B^2 - E^2) = {2 * (b_vec @ b_vec - e_vec @ e_vec):+.4f}")
print(f"L = -F^2/4 = {lagrangian_maxwell(dA):+.4f}   (E^2 - B^2)/2 = {0.5 * (e_vec @ e_vec - b_vec @ b_vec):+.4f}")
print(f"F_mn F~^mn = {ffdual:+.4f}   -4 E.B = {-4 * e_vec @ b_vec:+.4f}")
print(f"T^00 = {T[0, 0]:.4f} = (E^2 + B^2)/2 = {0.5 * (e_vec @ e_vec + b_vec @ b_vec):.4f}")
CHECK(np.allclose(e_from_f, e_vec, atol=1e-14), "E^i = F_{0i}")
CHECK(np.allclose(b_from_f, b_vec, atol=1e-14), "F_{ij} = -eps_{ijk} B^k")
CHECK(np.allclose(F, -F.T), "F antisymmetric")
CHECK_CLOSE(ff, 2 * (b_vec @ b_vec - e_vec @ e_vec), 1e-13, "F^2 = 2(B^2 - E^2)")
CHECK_CLOSE(lagrangian_maxwell(dA), 0.5 * (e_vec @ e_vec - b_vec @ b_vec), 1e-13, "L = (E^2 - B^2)/2")
CHECK_CLOSE(ffdual, -4 * e_vec @ b_vec, 1e-13, "F F~ = -4 E.B with eps^0123 = +1")
CHECK_CLOSE(T[0, 0], 0.5 * (e_vec @ e_vec + b_vec @ b_vec), 1e-13, "T^00 = (E^2+B^2)/2")
CHECK_CLOSE(round(ff, 4), -1.88, 1e-12, "F^2 = -1.88 as quoted")

# --- Example 8.2: Heaviside-Lorentz charge and Coulomb energies
example("8.2", "Heaviside-Lorentz charge and Coulomb energies")
hbarc_mev_fm = qft.HBARC_MEV_FM
a0_fm = sc.physical_constants["Bohr radius"][0] * 1e15
v_fm = qft.ALPHA * hbarc_mev_fm / 1.0
v_bohr_ev = qft.ALPHA * hbarc_mev_fm * 1e6 / a0_fm
print(f"alpha = 1/{1 / qft.ALPHA:.6f};  e = sqrt(4 pi alpha) = {E_HL:.8f}  (Gaussian units: e = sqrt(alpha) = {math.sqrt(qft.ALPHA):.8f})")
print(f"V(r) = e^2/(4 pi r) = alpha hbar c / r:  r = 1 fm -> {v_fm:.5f} MeV;  r = a_0 -> {v_bohr_ev:.5f} eV")
print(f"Hartree energy (CODATA) = {qft.HARTREE_EV:.5f} eV")
CHECK_CLOSE(E_HL**2 / (4 * math.pi), qft.ALPHA, 1e-15, "e^2/4pi = alpha")
CHECK_CLOSE(E_HL, 0.30282212, 1e-8, "e = 0.30282212")
CHECK_CLOSE(v_fm, sc.e**2 / (4 * math.pi * sc.epsilon_0 * 1e-15) / sc.e / 1e6, 1e-9,
            "alpha hbar c / 1 fm = e^2/(4 pi eps0 1 fm) in SI")
CHECK_CLOSE(v_bohr_ev, qft.HARTREE_EV, 1e-9, "alpha hbar c / a0 = Hartree")

# --- Example 8.3: a plane wave and the field equation
example("8.3", "Which plane waves solve the Maxwell equation")


def divergence_of_f(a_of_x, x0, h=1e-3):
    """d_mu F^{mu nu} at x0 by nested central differences."""
    def f_up(x):
        dA_x = grad4(a_of_x, x, h)
        return G @ qft.em_field_strength(dA_x) @ G
    dF = grad4(f_up, x0, h)                       # dF[mu, mu', nu] = d_mu F^{mu' nu}
    return np.einsum("mmn->n", dF)


x0 = np.array([0.2, -0.5, 0.3, 0.7])
k_null = np.array([1.0, 0.0, 0.0, 1.0])           # k^mu, k^2 = 0
k_off = np.array([1.3, 0.4, -0.2, 0.7])           # k^2 = 1
cases = [("k^2 = 0, eps = (0, 1, 0, 0)", k_null, np.array([0.0, 1.0, 0.0, 0.0])),
         ("k^2 = 0, eps = (1, 0, 0, 0)", k_null, np.array([1.0, 0.0, 0.0, 0.0])),
         ("k^2 = 1, eps = (0, 1, 0, 0)", k_off, np.array([0.0, 1.0, 0.0, 0.0])),
         ("k^2 = 1, eps = k", k_off, k_off.copy())]
print("A_mu = eps_mu cos(k.x);  d_mu F^{mu nu} vs -(k^2 eps^nu - k^nu k.eps) cos(k.x)")
for label, k_up, eps_up in cases:
    eps_low, k_low = G @ eps_up, G @ k_up
    a_fun = lambda x, el=eps_low, ku=k_up: el * np.cos(mdot(ku, x))
    div = divergence_of_f(a_fun, x0)
    pred = -(mdot(k_up, k_up) * eps_up - k_up * mdot(k_up, eps_up)) * math.cos(mdot(k_up, x0))
    print(f"  {label:28s} |d.F| = {np.abs(div).max():.4f}   predicted {np.abs(pred).max():.4f}")
    CHECK(np.allclose(div, pred, atol=2e-6), "%s: d_mu F^{mu nu} matches closed form", label)
CHECK_CLOSE(mdot(k_off, k_off), 1.0, 1e-14, "k_off is unit-mass shell")

# ============================================================================
#  8.1.2 Gauge invariance and degrees of freedom
# ============================================================================

# --- Example 8.4: a gauge transformation leaves F alone
example("8.4", "A gauge transformation leaves F unchanged")
a_base = lambda x: np.array([0.4 * x[1] - 0.2 * x[3], -0.7 * x[0] + 0.1 * x[2] ** 2,
                             0.3 * x[3] * x[0], 0.25 * x[1] - 0.5 * x[2]])
lam = lambda x: math.sin(1.1 * x[0] - 0.4 * x[1]) * math.cos(0.8 * x[2] + 0.3 * x[3]) + 0.2 * x[1] * x[3]
h = 1e-4
a_gauge = lambda x: a_base(x) + grad4(lambda y: np.array([lam(y)]), x, h)[:, 0]
dA0 = grad4(a_base, x0, h)
dA1 = grad4(a_gauge, x0, h)
F0, F1 = qft.em_field_strength(dA0), qft.em_field_strength(dA1)
print(f"at x = (0.2, -0.5, 0.3, 0.7): max |A' - A| = {np.abs(a_gauge(x0) - a_base(x0)).max():.4f}, "
      f"max |dA' - dA| = {np.abs(dA1 - dA0).max():.4f}")
print(f"  max |F' - F| = {tiny(np.abs(F1 - F0).max(), 1e-6)}   (E and B unchanged)")
CHECK(np.abs(F1 - F0).max() < 1e-6, "F unchanged by A -> A + d lambda")
hess = grad4(lambda y: grad4(lambda z: np.array([lam(z)]), y, 1e-4)[:, 0], x0, 1e-4)
CHECK_CLOSE(np.abs(dA1 - dA0).max(), np.abs(hess).max(), 1e-5, "dA changes by the Hessian of lambda")
CHECK(np.abs(dA1 - dA0).max() > 0.1, "the potentials themselves change")

# --- Example 8.5: canonical momenta of the Maxwell field
example("8.5", "Canonical momenta: pi^0 = 0")
hstep = 1e-3
pi_c = np.zeros(4)
for nu in range(4):
    dp, dm = dA.copy(), dA.copy()
    dp[0, nu] += hstep
    dm[0, nu] -= hstep
    pi_c[nu] = (lagrangian_maxwell(dp) - lagrangian_maxwell(dm)) / (2 * hstep)
print(f"fields of Example 8.1: E = ({clean(e_vec, '{:+.2f}')})")
print(f"pi^nu = dL/d(d_0 A_nu) = ({clean(pi_c, '{:+.6f}')})")
print("  pi^0 = 0: A_0 has no momentum;  pi^i = -F^{0i} = E^i")
CHECK_CLOSE(pi_c[0], 0.0, 1e-12, "pi^0 = 0")
CHECK(np.allclose(pi_c[1:], e_vec, atol=1e-10), "pi^i = E^i")
CHECK(np.allclose(pi_c, -F_up[0], atol=1e-10), "pi^nu = -F^{0 nu}")

# --- Example 8.6: counting polarizations in d dimensions
example("8.6", "Counting polarizations in d dimensions")
rng = np.random.default_rng(6)
print("  d   components   rank of delta^ij - k^i k^j/k^2   physical polarizations")
for d in (3, 4, 5, 6, 11):
    k = rng.normal(size=d - 1)
    proj = np.eye(d - 1) - np.outer(k, k) / (k @ k)
    rank = np.linalg.matrix_rank(proj, tol=1e-10)
    print(f"  {d:2d}  {d:6d}       {rank:6d}                           {d - 2:3d}")
    CHECK(rank == d - 2, "d = %d: rank %d = d - 2", d, rank)
    CHECK_CLOSE(np.trace(proj), d - 2, 1e-12, f"d = {d}: trace = d - 2")

# ============================================================================
#  8.1.3 Minimal coupling
# ============================================================================

# --- Example 8.7: the covariant derivative is covariant
example("8.7", "The covariant derivative transforms like the field")
u0 = qft.dirac_spinor_u([0.3, -0.2, 0.6], 1.0, 0)
p_up = np.array([math.sqrt(1 + 0.49), 0.3, -0.2, 0.6])
psi = lambda x: u0 * np.exp(-1j * mdot(p_up, x)) * (1 + 0.3 * math.sin(x[1] - x[3]))
a_fld = lambda x: np.array([0.2 * math.cos(x[2]), 0.5 * x[0] * x[3], -0.3 * math.sin(x[1]), 0.1 * x[2]])  # A_mu
alpha_f = lambda x: 0.7 * math.sin(x[0] + 2 * x[1]) + 0.4 * x[2] * x[3]
dalpha = lambda x: np.array([0.7 * math.cos(x[0] + 2 * x[1]), 1.4 * math.cos(x[0] + 2 * x[1]),
                             0.4 * x[3], 0.4 * x[2]])                                      # d_mu alpha
e_ch = E_HL
psi_t = lambda x: np.exp(1j * alpha_f(x)) * psi(x)
a_t = lambda x: a_fld(x) - dalpha(x) / e_ch


def cov_deriv(psi_f, a_f, x, h=1e-5):
    d = grad4(psi_f, x, h)                            # d[mu] = d_mu psi
    return d + 1j * e_ch * a_f(x)[:, None] * psi_f(x)[None, :]


D_before = cov_deriv(psi, a_fld, x0)
D_after = cov_deriv(psi_t, a_t, x0)
plain_after = grad4(psi_t, x0, 1e-5)
phase = np.exp(1j * alpha_f(x0))
dev_cov = np.abs(D_after - phase * D_before).max()
dev_plain = np.abs(plain_after - phase * grad4(psi, x0, 1e-5)).max()
print(f"e = {e_ch:.5f}, alpha(x) = 0.7 sin(t + 2x) + 0.4 y z, at x = (0.2, -0.5, 0.3, 0.7)")
print(f"  max |D'psi' - e^(i alpha) D psi| = {tiny(dev_cov, 1e-8)}")
print(f"  max |d psi' - e^(i alpha) d psi| = {dev_plain:.4f}  (the ordinary derivative is not covariant)")
CHECK(dev_cov < 1e-8, "D_mu psi -> e^{i alpha} D_mu psi")
extra = np.abs(1j * dalpha(x0)[:, None] * psi_t(x0)[None, :]).max()
CHECK_CLOSE(dev_plain, extra, 1e-8, "ordinary derivative picks up i d alpha psi'")

# --- Example 8.8: [D_mu, D_nu] = ie F_{mu nu}
example("8.8", "The commutator of covariant derivatives is the field strength")
phi_s = lambda x: np.array([np.exp(0.3j * x[0] - 0.2j * x[1]) * (1.0 + 0.2 * x[2] - 0.1 * x[3] ** 2)])


def d_comp(psi_f, mu, x, h=1e-3):
    e = np.zeros(4)
    e[mu] = h
    return (psi_f(x + e) - psi_f(x - e)) / (2 * h) + 1j * e_ch * a_fld(x)[mu] * psi_f(x)


comm = np.zeros((4, 4), dtype=complex)
for mu in range(4):
    for nu in range(4):
        dmu_dnu = d_comp(lambda y: d_comp(phi_s, nu, y), mu, x0)
        dnu_dmu = d_comp(lambda y: d_comp(phi_s, mu, y), nu, x0)
        comm[mu, nu] = (dmu_dnu - dnu_dmu)[0]
F_a = qft.em_field_strength(grad4(a_fld, x0, 1e-5))
pred = 1j * e_ch * F_a * phi_s(x0)[0]
print(f"[D_mu, D_nu] phi vs i e F_mu nu phi at x0: max deviation {tiny(np.abs(comm - pred).max(), 1e-6)}")
print(f"  F_xz = {F_a[1, 3]:+.4f}  ([D_x, D_z] phi)/(i e phi) = {(comm[1, 3] / (1j * e_ch * phi_s(x0)[0])).real:+.4f}")
CHECK(np.abs(comm - pred).max() < 1e-6, "[D_mu, D_nu] = i e F_{mu nu}")
CHECK_CLOSE(F_a[1, 3], -0.5 * x0[0], 1e-8, "F_xz = d_x A_z - d_z A_x = -0.5 t")

# --- Example 8.9: the Dirac current of a plane wave
example("8.9", "The current of a Dirac plane wave")
gam = qft.dirac_gamma_matrices()
p3 = np.array([0.3, -0.2, 0.6])
m = 1.0
E_p = math.sqrt(m * m + p3 @ p3)
for s in (0, 1):
    u = qft.dirac_spinor_u(p3, m, s)
    ubar = qft.dirac_bar(u)
    J = np.array([(ubar @ gam[mu] @ u).real for mu in range(4)])
    print(f"  spin {s}: ubar gamma^mu u = ({clean(J, '{:.6f}')});  2 p^mu = ({clean(2 * np.r_[E_p, p3], '{:.6f}')})")
    CHECK(np.allclose(J, 2 * np.r_[E_p, p3], atol=1e-13), "ubar gamma u = 2p (spin %d)", s)
    CHECK_CLOSE((ubar @ u).real, 2 * m, 1e-13, "ubar u = 2m")
print(f"  charge density e ubar gamma^0 u = e u^dag u = 2 E e = {2 * E_p * E_HL:.6f}")
CHECK_CLOSE(2 * E_p, 2 * math.sqrt(1.49), 1e-14, "2E for |p|^2 = 0.49")

# ============================================================================
#  8.2 Quantizing in Coulomb gauge
# ============================================================================

# --- Example 8.10: the Coulomb potential from 1/k^2
example("8.10", "The Coulomb potential from 1/k^2")
sigma = 0.2
print(f"Gaussian charge of width sigma = {sigma}: V(r) = int d^3k/(2pi)^3 e^(ik.r) e^(-k^2 sigma^2/2)/k^2")
print("   r     4 pi r V(r) (Fourier)   erf(r/(sigma sqrt 2))")
for r in (0.1, 0.2, 0.4, 0.8, 1.6):
    v = qft.radial_fourier_3d(lambda p: np.exp(-p**2 * sigma**2 / 2) / p**2, r, pmax=60.0)
    exact = special.erf(r / (sigma * math.sqrt(2)))
    print(f"  {r:4.1f}   {4 * math.pi * r * v:.8f}            {exact:.8f}")
    CHECK_CLOSE(4 * math.pi * r * v, exact, 1e-9, f"Gaussian-smeared Coulomb potential at r = {r}")

# --- Example 8.11: two transverse polarizations
example("8.11", "Two transverse polarizations")
k3 = np.array([0.3, -1.2, 0.5])
eps = qft.photon_polarizations(k3)
proj = qft.transverse_projector(k3)
dev = np.abs(eps.T @ eps - proj).max()
orth = np.abs(eps @ k3).max()
eig = np.linalg.eigvalsh(proj)
print(f"k = (0.3, -1.2, 0.5), |k| = {np.linalg.norm(k3):.6f}")
print(f"  eps_1 = ({clean(eps[0])}),  eps_2 = ({clean(eps[1])})")
print(f"  eps_a . eps_b = [[{eps[0] @ eps[0]:.6f}, {abs(eps[0] @ eps[1]):.6f}], [{abs(eps[1] @ eps[0]):.6f}, {eps[1] @ eps[1]:.6f}]]")
print(f"  max |sum eps^i eps^j - (delta^ij - k^i k^j/k^2)| = {tiny(dev, 1e-13)}, max |eps.k| = {tiny(orth, 1e-13)}")
print(f"  eigenvalues of the transverse projector: {clean(eig)} -> {int(round(np.trace(proj)))} physical polarizations")
CHECK(dev < 1e-13 and orth < 1e-13, "polarization sum = transverse projector, eps.k = 0")
CHECK(np.allclose(eps @ eps.T, np.eye(2), atol=1e-14), "eps orthonormal")
CHECK(np.allclose(eig, [0, 1, 1], atol=1e-13), "eigenvalues 0, 1, 1")
CHECK_CLOSE(np.linalg.norm(k3), math.sqrt(1.78), 1e-15, "|k| = sqrt(1.78)")

# --- Example 8.12: helicity of circular polarizations
example("8.12", "Helicity of the circular polarizations")
eps3 = levi_civita3()
S = np.array([-1j * eps3[i] for i in range(3)])            # (S_i)_{jk} = -i eps_{ijk}
khat = k3 / np.linalg.norm(k3)
hel = np.einsum("i,ijk->jk", khat, S)
e_plus = (eps[0] + 1j * eps[1]) / math.sqrt(2)
e_minus = (eps[0] - 1j * eps[1]) / math.sqrt(2)
w_hel = np.linalg.eigvalsh(hel)
print(f"eigenvalues of k.S (spin-1 matrices (S_i)_jk = -i eps_ijk): {clean(w_hel)}")
print(f"  (k.S) eps_+ = {np.vdot(e_plus, hel @ e_plus).real:+.6f} eps_+,  (k.S) eps_- = {np.vdot(e_minus, hel @ e_minus).real:+.6f} eps_-")
print(f"  (k.S) khat  = {np.vdot(khat, hel @ khat).real:+.6f} khat  (the longitudinal state, absent for a photon)")
phi = 0.7
rot = qft.rotation_matrix(phi, khat)[1:, 1:]
ratio = np.vdot(e_plus, rot @ e_plus)
print(f"  rotation by phi = 0.7 about k: eps_+ -> {ratio.real:+.6f}{ratio.imag:+.6f}i times eps_+  (e^(-i phi) = {math.cos(phi):+.6f}{-math.sin(phi):+.6f}i)")
CHECK(np.allclose(w_hel, [-1, 0, 1], atol=1e-13), "helicity eigenvalues -1, 0, 1")
CHECK(np.allclose(hel @ e_plus, e_plus, atol=1e-13), "eps_+ has helicity +1")
CHECK(np.allclose(hel @ e_minus, -e_minus, atol=1e-13), "eps_- has helicity -1")
CHECK(np.allclose(hel @ khat, 0, atol=1e-13), "khat has helicity 0")
CHECK(np.allclose(rot @ e_plus, np.exp(-1j * phi) * e_plus, atol=1e-13), "rotation multiplies eps_+ by e^{-i phi}")

# ============================================================================
#  8.2.2 Mode expansion and Fock space
# ============================================================================

# --- Example 8.13: transverse and longitudinal parts
example("8.13", "Splitting a vector field mode into transverse and longitudinal parts")
rng = np.random.default_rng(13)
v = rng.normal(size=3)
v_t = proj @ v
v_l = v - v_t
print(f"k = (0.3, -1.2, 0.5), random v = ({clean(v, '{:+.4f}')})")
print(f"  P v = ({clean(v_t, '{:+.4f}')}),  (1 - P) v = ({clean(v_l, '{:+.4f}')})")
print(f"  k.(P v) = {tiny(k3 @ v_t, 1e-14)};  |(1 - P) v x k| = {tiny(np.linalg.norm(np.cross(v_l, k3)), 1e-14)}")
print(f"  max |P^2 - P| = {tiny(np.abs(proj @ proj - proj).max(), 1e-14)};  P (i k chi) = 0: {tiny(np.abs(proj @ (1j * k3)).max(), 1e-14)}")
CHECK(abs(k3 @ v_t) < 1e-14, "transverse part has k.v = 0")
CHECK(np.linalg.norm(np.cross(v_l, k3)) < 1e-14, "longitudinal part parallel to k")
CHECK(np.abs(proj @ proj - proj).max() < 1e-14, "P idempotent")
CHECK(np.abs(proj @ k3).max() < 1e-14, "P annihilates gradients")
CHECK_CLOSE(v_t @ v_t + v_l @ v_l, v @ v, 1e-13, "Pythagoras for the split")

# --- Example 8.14: photons in a laser beam
example("8.14", "Counting the photons in a laser beam")
power, lam_nm = 1e-3, 532.0
e_photon = sc.h * sc.c / (lam_nm * 1e-9)
rate = power / e_photon
print(f"P = 1 mW at {lam_nm:.0f} nm: hbar omega = {e_photon / sc.eV:.4f} eV = {e_photon:.4e} J")
print(f"  photons per second = {rate:.4e};  radiation force if absorbed P/c = {power / sc.c * 1e12:.4f} pN")
hc_ev_nm = sc.physical_constants["inverse meter-electron volt relationship"][0] * 1e9
CHECK_CLOSE(e_photon / sc.eV, hc_ev_nm / lam_nm, 1e-9, "E = 1239.84 eV nm / lambda")
CHECK_CLOSE(rate * (sc.h / (lam_nm * 1e-9)), power / sc.c, 1e-9, "N hbar k = P/c")
CHECK_CLOSE(rate, 2.678e15, 0.001e15, "2.678e15 photons per second")

# --- Example 8.15: the zero-point energy density with a cutoff
example("8.15", "The zero-point energy density with a cutoff")
quad_val, _ = integrate.quad(lambda k: 2 * 0.5 * k * 4 * math.pi * k**2 / (2 * math.pi) ** 3, 0, 1.0)
print(f"rho_0 = 2 x (1/2) int_{{|k|<L}} d^3k/(2pi)^3 |k| = L^4/(8 pi^2):  L = 1 -> {quad_val:.8f}  vs 1/(8 pi^2) = {1 / (8 * math.pi**2):.8f}")
lam_min = 100e-9
cut = 2 * math.pi / lam_min
rho_si = qft.HBAR * qft.C_LIGHT * cut**4 / (8 * math.pi**2)
cas_density = abs(float(qft.casimir_energy_per_area_si(1e-6))) / 1e-6
print(f"cutoff at wavelength 100 nm (L = {cut:.4e} /m): rho_0 = hbar c L^4/(8 pi^2) = {rho_si:.4e} J/m^3")
print(f"  compare the Casimir energy per volume between plates 1 um apart: {cas_density:.4e} J/m^3")
CHECK_CLOSE(quad_val, 1 / (8 * math.pi**2), 1e-12, "rho_0 = Lambda^4/(8 pi^2)")
CHECK_CLOSE(rho_si / cas_density, (2 * math.pi / 0.1) ** 4 * 720 / (8 * math.pi**4), 1e-9,
            "ratio = (2pi a/lambda_min)^4 x 90/pi^4 ... closed form")
CHECK(rho_si / cas_density > 1e5, "bulk zero-point energy dwarfs the Casimir energy")

# ============================================================================
#  8.3 Covariant quantization
# ============================================================================

# --- Example 8.16: the gauge-fixing term in Feynman gauge
example("8.16", "In Feynman gauge the Lagrangian is four Klein-Gordon fields")
rng = np.random.default_rng(16)
n_grid = 6
axis = 2 * math.pi * np.arange(n_grid) / n_grid
X = np.stack(np.meshgrid(axis, axis, axis, axis, indexing="ij"))      # X[mu] = x^mu on the grid
A_grid = np.zeros((4,) + X.shape[1:])
dA_grid = np.zeros((4, 4) + X.shape[1:])                               # dA_grid[mu, nu] = d_mu A_nu
for _ in range(6):
    q = rng.integers(-2, 3, size=4)
    amp = rng.normal(size=4)
    ph = rng.uniform(0, 2 * math.pi)
    arg = np.tensordot(q, X, axes=1) + ph
    A_grid += amp[:, None, None, None, None] * np.cos(arg)
    for mu in range(4):
        dA_grid[mu] += -q[mu] * amp[:, None, None, None, None] * np.sin(arg)
g_diag = np.diag(G)
d_up_A_up = dA_grid * g_diag[:, None, None, None, None, None] * g_diag[None, :, None, None, None, None]
F_grid = dA_grid - dA_grid.transpose(1, 0, 2, 3, 4, 5)
F_grid_up = F_grid * g_diag[:, None, None, None, None, None] * g_diag[None, :, None, None, None, None]
div_A = np.einsum("mm...->...", dA_grid * g_diag[:, None, None, None, None, None])   # d_mu A^mu = g^{mu mu} d_mu A_mu
L_maxwell_gf = -0.25 * np.sum(F_grid * F_grid_up, axis=(0, 1)) - 0.5 * div_A**2
L_kg = -0.5 * np.sum(dA_grid * d_up_A_up, axis=(0, 1))
mean1, mean2 = L_maxwell_gf.mean(), L_kg.mean()
print(f"random periodic A_mu on a {n_grid}^4 grid (6 Fourier modes)")
print(f"  <-F^2/4 - (d.A)^2/2> = {mean1:.8f}")
print(f"  <-(1/2) d_mu A_nu d^mu A^nu> = {mean2:.8f}")
print(f"  pointwise, the two densities differ by up to {np.abs(L_maxwell_gf - L_kg).max():.4f}: a total derivative")
CHECK_CLOSE(mean1, mean2, 1e-12, "the two actions agree")
CHECK(np.abs(L_maxwell_gf - L_kg).max() > 0.1, "the densities differ pointwise")

# --- Example 8.17: one-photon norms in covariant quantization
example("8.17", "One-photon norms with [a_mu, a_nu^dag] = -g_mu nu")
gram = qft.photon_gram_matrix(k3)
full = np.linalg.eigvalsh(gram)
print(f"Gram matrix <eps'|eps> = -g_mu nu: diagonal ({clean(np.diag(gram), '{:+.0f}')})")
print(f"  eigenvalues for all 4 polarizations: {clean(full)}")
for label, ev in (("eps = (1, 0, 0, 0), timelike", np.array([1.0, 0, 0, 0])),
                  ("eps = (0, 0, 0, 1), longitudinal", np.array([0.0, 0, 0, 1])),
                  ("eps = (1, 0, 0, 1), along k", np.array([1.0, 0, 0, 1]))):
    print(f"  {label:34s} norm {ev @ gram @ ev:+.6f}")
CHECK(np.allclose(full, [-1, 1, 1, 1], atol=1e-13), "eigenvalues -1, 1, 1, 1")
CHECK_CLOSE(np.array([1.0, 0, 0, 0]) @ gram @ np.array([1.0, 0, 0, 0]), -1.0, 1e-15, "timelike photon norm -1")
CHECK_CLOSE(np.array([1.0, 0, 0, 1]) @ gram @ np.array([1.0, 0, 0, 1]), 0.0, 1e-15, "(1,0,0,1) null")

# --- Example 8.18: the Gupta-Bleuler subspace
example("8.18", "The Lorenz-condition subspace: norms 0, 1, 1")
gram_l = qft.photon_gram_matrix(k3, lorenz_subspace=True)
w_l, v_l3 = np.linalg.eigh(gram_l)
k_lower = np.concatenate([[np.linalg.norm(k3)], -k3])
k_upper = np.concatenate([[np.linalg.norm(k3)], k3])
basis = qft.linalg.null_space(k_lower[None, :])
null_vec = basis @ v_l3[:, 0]
cosine = abs(null_vec @ k_upper) / (np.linalg.norm(null_vec) * np.linalg.norm(k_upper))
eps4 = [np.r_[0.0, e] for e in eps]
cross = max(abs(e @ qft.photon_gram_matrix(k3) @ k_upper) for e in eps4)
print(f"k = (|k|, 0.3, -1.2, 0.5): with k.eps = 0, norms {clean(w_l)}")
print(f"  null direction vs k^mu: cosine = {cosine:.12f}")
print(f"  overlap of the null state with the transverse photons: {tiny(cross, 1e-14)}")
CHECK(np.allclose(w_l, [0, 1, 1], atol=1e-13), "Lorenz subspace norms 0, 1, 1")
CHECK_CLOSE(cosine, 1.0, 1e-12, "null polarization parallel to k^mu")
CHECK(cross < 1e-14, "null state orthogonal to physical photons")
CHECK_CLOSE(mdot(k_upper, k_upper), 0.0, 1e-14, "k on the light cone")

# ============================================================================
#  8.3.2 The Ward identity
# ============================================================================

# --- Example 8.19: on the light cone the Ward identity says M^0 = M^3
example("8.19", "On the light cone the Ward identity says M^0 = M^3")
rng = np.random.default_rng(19)
omega = 2.0
kz = np.array([omega, 0, 0, omega])
eps_z = [np.array([0, 1.0, 0, 0]), np.array([0, 0, 1.0, 0])]
c = rng.normal(size=3) + 1j * rng.normal(size=3)
M = c[0] * eps_z[0] + c[1] * eps_z[1] + c[2] * kz
print(f"k = (2, 0, 0, 2), M = c1 eps_1 + c2 eps_2 + c3 k with seeded complex c")
print("  M^mu = (" + ", ".join(f"{z.real:+.4f}{z.imag:+.4f}i" for z in M) + ")")
print(f"  k_mu M^mu = {tiny(abs(mdot(kz, M)), 1e-14)};  M^0 - M^3 = {tiny(abs(M[0] - M[3]), 1e-14)}")
phys = abs(M[1]) ** 2 + abs(M[2]) ** 2
feyn = -np.real(mdot(M, np.conj(M)))
print(f"  |M^1|^2 + |M^2|^2 = {phys:.6f};  -g_mu nu M^mu M^nu* = {feyn:.6f}")
CHECK(abs(M[0] - M[3]) < 1e-14, "M^0 = M^3")
CHECK_CLOSE(feyn, phys, 1e-13, "-g rule = transverse sum")
CHECK_CLOSE(phys, abs(c[0]) ** 2 + abs(c[1]) ** 2, 1e-13, "= |c1|^2 + |c2|^2")

# --- Example 8.20: the -g rule (THEORY.md's worked example)
example("8.20", "The -g rule needs the Ward identity")
rng = np.random.default_rng(8)
kk = np.concatenate([[np.linalg.norm(k3)], k3])
e4 = [np.concatenate([[0.0], e]) for e in eps]
coef = rng.normal(size=4) + 1j * rng.normal(size=4)


def compare(amp):
    physical = sum(abs(mdot(e, amp)) ** 2 for e in e4)
    feynman = -np.real(mdot(amp, np.conj(amp)))
    return physical, feynman


conserved = coef[0] * e4[0] + coef[1] * e4[1] + coef[2] * kk
broken = conserved + 3.0 * np.array([1.0, 0.0, 0.0, 0.0])
phys_c, feyn_c = compare(conserved)
phys_b, feyn_b = compare(broken)
print(f"Ward identity: |k.M| = {tiny(abs(mdot(kk, conserved)), 1e-13)} -> sum_pol |eps.M|^2 = {phys_c:.6f}, "
      f"-g_mu nu M^mu M^nu* = {feyn_c:.6f}")
print(f"  with |k.M| = {abs(mdot(kk, broken)):.3f}: {phys_b:.6f} vs {feyn_b:.6f} (the -g_mu nu rule fails)")
print(f"  |c1|^2 + |c2|^2 = {abs(coef[0]) ** 2 + abs(coef[1]) ** 2:.6f}")
CHECK_CLOSE(feyn_c, phys_c, 1e-12, "conserved: -g rule = physical sum")
CHECK_CLOSE(phys_c, abs(coef[0]) ** 2 + abs(coef[1]) ** 2, 1e-12, "physical sum = |c1|^2+|c2|^2")
CHECK(abs(feyn_b - phys_b) > 0.1, "broken: the sums differ")
CHECK_CLOSE(abs(mdot(kk, broken)), 3 * math.sqrt(1.78), 1e-12, "|k.M| = 3|k|")
CHECK_CLOSE(round(phys_c, 6), 10.1919, 1e-6, "10.191900 as quoted")
CHECK_CLOSE(round(feyn_b, 6), 12.087557, 1e-9, "12.087557 as quoted")

# --- Example 8.21: violations along the time axis and along k
example("8.21", "Violations along the time axis and along k")
m0 = conserved[0]
print("    c    timelike: phys      -g rule     -2c Re M^0 - c^2 + phys   along k: phys      -g rule")
for cval in (-3.0, -1.0, 0.0, 1.0, 3.0):
    pt, ft = compare(conserved + cval * np.array([1.0, 0, 0, 0]))
    pk, fk = compare(conserved + cval * kk)
    pred_t = phys_c - 2 * cval * m0.real - cval**2
    print(f"  {cval:+4.1f}   {pt:10.6f}   {ft:10.6f}   {pred_t:10.6f}                 {pk:10.6f}   {fk:10.6f}")
    CHECK_CLOSE(ft, pred_t, 1e-12, f"timelike violation c = {cval}: -2c Re M0 - c^2")
    CHECK_CLOSE(pt, phys_c, 1e-12, f"physical sum blind to timelike piece, c = {cval}")
    CHECK_CLOSE(fk, phys_c, 1e-12, f"violation along k is harmless, c = {cval}")
    CHECK_CLOSE(pk, phys_c, 1e-12, f"physical sum unchanged along k, c = {cval}")
print(f"  Re M^0 = {m0.real:+.6f}: second agreement at c = -2 Re M^0 = {-2 * m0.real:+.6f}")
pt2, ft2 = compare(conserved - 2 * m0.real * np.array([1.0, 0, 0, 0]))
CHECK_CLOSE(ft2, pt2, 1e-12, "accidental agreement at c = -2 Re M0")

# ============================================================================
#  8.3.3 The photon propagator
# ============================================================================

# --- Example 8.22: inverting the kinetic operator
example("8.22", "Inverting the photon's kinetic operator")
k_up = k_off
k_lo = G @ k_up
ksq = mdot(k_up, k_up)
print(f"k = (1.3, 0.4, -0.2, 0.7), k^2 = {ksq:.6f}")
print("   xi     max |O D - 1|   D_00          D_11")
for xi in (0.5, 1.0, 3.0):
    O = -ksq * G + (1 - 1 / xi) * np.outer(k_up, k_up)            # O^{mu nu}
    D = -(G - (1 - xi) * np.outer(k_lo, k_lo) / ksq) / ksq         # D_{nu rho} = i x this is the propagator
    dev_inv = np.abs(O @ D - np.eye(4)).max()
    print(f"  {xi:4.1f}   {tiny(dev_inv, 1e-14):12s}    {D[0, 0]:+.6f}     {D[1, 1]:+.6f}")
    CHECK(dev_inv < 1e-14, "xi = %g: O D = 1", xi)
    CHECK_CLOSE(D[1, 1], (1 + (1 - xi) * 0.16) / 1.0, 1e-13, f"xi = {xi}: D_11 closed form")
O_nogf = -ksq * G + np.outer(k_up, k_up)
print(f"no gauge fixing (1/xi = 0): det O = {tiny(np.linalg.det(O_nogf), 1e-13)}, O k_nu = {tiny(np.abs(O_nogf @ k_lo).max(), 1e-14)}")
CHECK(abs(np.linalg.det(O_nogf)) < 1e-13, "without gauge fixing O is singular")
CHECK(np.abs(O_nogf @ k_lo).max() < 1e-14, "k_nu is the zero mode")

# --- Example 8.23: gauge-parameter independence
example("8.23", "Conserved currents do not see the gauge parameter")
rng = np.random.default_rng(23)


def conserve(j):
    """Project out k: j - (k.j/k^2) k, so that k_mu j^mu = 0."""
    return j - (mdot(k_up, j) / ksq) * k_up


J1, J2 = conserve(rng.normal(size=4)), conserve(rng.normal(size=4))
R1, R2 = rng.normal(size=4), rng.normal(size=4)


def exchange(j1, j2, xi):
    D = -(G - (1 - xi) * np.outer(k_lo, k_lo) / ksq) / ksq       # D_{mu nu} / i
    return j1 @ D @ j2                                           # J1^mu D_{mu nu} J2^nu


kvec = k_up[1:]
kmag2 = kvec @ kvec


def coulomb_exchange(j1, j2):
    """J1_mu D_C^{mu nu} J2_nu / i in Coulomb gauge: D^00 = 1/|k|^2, D^ij = (delta - k k/|k|^2)/k^2."""
    j1_low, j2_low = G @ j1, G @ j2
    Dc = np.zeros((4, 4))
    Dc[0, 0] = 1 / kmag2
    Dc[1:, 1:] = (np.eye(3) - np.outer(kvec, kvec) / kmag2) / ksq
    return j1_low @ Dc @ j2_low


print("J1 D J2 / i for conserved currents (k.J = 0) and for random ones:")
print("   gauge                 conserved      random")
vals_c, vals_r = [], []
for name, xi in (("Landau,  xi = 0", 0.0), ("Feynman, xi = 1", 1.0), ("xi = 3", 3.0)):
    vc, vr = exchange(J1, J2, xi), exchange(R1, R2, xi)
    vals_c.append(vc)
    vals_r.append(vr)
    print(f"  {name:20s} {vc:+.8f}   {vr:+.8f}")
vcoul = coulomb_exchange(J1, J2)
print(f"  {'Coulomb gauge':20s} {vcoul:+.8f}")
print(f"  -J1.J2/k^2 = {-mdot(J1, J2) / ksq:+.8f}")
CHECK(max(vals_c) - min(vals_c) < 1e-13, "conserved: xi-independent")
CHECK(max(vals_r) - min(vals_r) > 0.01, "random currents: xi-dependent")
CHECK_CLOSE(vcoul, vals_c[1], 1e-13, "Coulomb gauge = Feynman gauge for conserved currents")
CHECK_CLOSE(vals_c[1], -mdot(J1, J2) / ksq, 1e-13, "= -J1.J2/k^2")

# ============================================================================
#  8.4 The Casimir effect
# ============================================================================

# --- Example 8.24: the one-dimensional warm-up
example("8.24", "The one-dimensional Casimir energy, recalled")
print(f"massless scalar between two points, L = 1: E(eps) - L/(2 pi eps^2) -> -pi/24 = {-math.pi / 24:.8f}")
for e1 in (0.1, 0.03, 0.01):
    fp = qft.casimir_cutoff_finite_part(1.0, e1)
    two = -math.pi / 24 + math.pi**3 * e1**2 / 480
    print(f"  eps = {e1:4.2f}: {fp:.8f}   -pi/24 + pi^3 eps^2/480 = {two:.8f}   difference {fp - two:+.1e}")
    CHECK_CLOSE(fp, two, 1.5 * (math.pi / 2) * (math.pi * e1) ** 4 / 6048 + 1e-12, f"1D finite part at eps = {e1}")
    CHECK_CLOSE(fp - two, -(math.pi / 2) * (math.pi * e1) ** 4 / 6048, 0.02 * (math.pi / 2) * (math.pi * e1) ** 4 / 6048 + 1e-13, f"next term at eps = {e1}")

# --- Example 8.25: counting modes between plates
example("8.25", "Counting modes between plates: no surface term")
print("modes with omega < Omega per unit area, a = 1, Omega = (M + 1/2) pi")
print("     M    EM: N - a Omega^3/(3pi^2)   Omega/24     scalar (Dirichlet): (N - bulk)/Omega^2   -1/(8pi)")
for Mm in (10, 100, 1000):
    Om = (Mm + 0.5) * math.pi
    n = np.arange(0, Mm + 1)
    kap = n * math.pi
    w = np.ones(Mm + 1)
    w[0] = 0.5
    n_em = math.fsum(w * (Om**2 - kap**2)) / (2 * math.pi)
    bulk_em = Om**3 / (3 * math.pi**2)
    n_sc = math.fsum((Om**2 - kap[1:] ** 2)) / (4 * math.pi)
    bulk_sc = Om**3 / (6 * math.pi**2)
    print(f"  {Mm:5d}   {n_em - bulk_em:14.6f}            {Om / 24:10.6f}   {(n_sc - bulk_sc) / Om**2:+.6f}                         {-1 / (8 * math.pi):+.6f}")
    CHECK_CLOSE(n_em - bulk_em, Om / 24, 1e-9, f"M = {Mm}: EM excess = Omega/24")
    CHECK_CLOSE((n_sc - bulk_sc) / Om**2, -1 / (8 * math.pi) + 1 / (48 * Om), 1e-9, f"M = {Mm}: scalar surface term")

# --- Example 8.26: the regulated in-plane integral
example("8.26", "The regulated in-plane integral f(n)")
a_pl, delta = 1.0, 0.1


def f_closed(kap, d):
    return np.exp(-d * kap) * (kap**2 / d + 2 * kap / d**2 + 2 / d**3) / (2 * math.pi)


print(f"a = 1, delta = {delta}: f(n) = (1/2pi) int_(n pi/a)^inf w^2 e^(-delta w) dw")
print("   n    closed form       quadrature        2D integral int d^2k/(2pi)^2 w e^(-delta w)")
for n in (0, 1, 2, 5):
    kap = n * math.pi / a_pl
    fc = f_closed(kap, delta)
    fq, _ = integrate.quad(lambda w: w**2 * math.exp(-delta * w), kap, np.inf)
    f2, _ = integrate.quad(lambda kp: kp * math.sqrt(kp**2 + kap**2) * math.exp(-delta * math.sqrt(kp**2 + kap**2)), 0, np.inf)
    print(f"  {n:2d}   {fc:.8e}    {fq / (2 * math.pi):.8e}    {f2 / (2 * math.pi):.8e}")
    CHECK_CLOSE(fc, fq / (2 * math.pi), 1e-9, f"f({n}) closed form vs omega quadrature")
    CHECK_CLOSE(fc, f2 / (2 * math.pi), 1e-9, f"f({n}) closed form vs in-plane quadrature")

# --- Example 8.27: the Euler-Maclaurin ingredients
example("8.27", "The Euler-Maclaurin ingredients")
fn = lambda n: f_closed(n * math.pi / a_pl, delta)
hd = 1e-4
# derivatives at n = 0 from the closed form f'(n) = -(1/2pi)(pi/a)^3 n^2 e^{-c n}
d1 = fn(1e-8j).imag / 1e-8                         # complex-step derivative
c_ = delta * math.pi / a_pl
fp_prime = lambda n: -(math.pi / a_pl) ** 3 * n**2 * math.exp(-c_ * n) / (2 * math.pi)
d3 = (fp_prime(hd) - 2 * fp_prime(0) + fp_prime(-hd)) / hd**2
d5_coef = np.polynomial.polynomial.polyder([0, 0, 1, -c_, c_**2 / 2, -c_**3 / 6, c_**4 / 24], 4)[0]
d5 = -(math.pi / a_pl) ** 3 * d5_coef / (2 * math.pi)
integral, _ = integrate.quad(fn, 0, np.inf)
print(f"a = 1, delta = 0.1:")
print(f"  f'(0) = {tiny(d1, 1e-12)}    (the B2 term vanishes)")
print(f"  f'''(0) = {d3:.6f}   -pi^2/a^3 = {-math.pi**2:.6f}")
print(f"  f^(5)(0) = {d5:.6f}   -6 pi^4 delta^2/a^5 = {-6 * math.pi**4 * delta**2:.6f}")
print(f"  int_0^inf f(n) dn = {integral:.4f}   3a/(pi^2 delta^4) = {3 * a_pl / (math.pi**2 * delta**4):.4f}")
print(f"  terms: -B4/4! f'''(0) = {(1 / 30) / 24 * d3:.8f}   -B6/6! f^(5)(0) = {-(1 / 42) / 720 * d5:.4e}")
CHECK(abs(d1) < 1e-12, "f'(0) = 0")
CHECK_CLOSE(d3, -math.pi**2, 1e-6, "f'''(0) = -pi^2/a^3")
CHECK_CLOSE(d5, -6 * math.pi**4 * delta**2, 1e-12, "f^(5)(0) = -6 pi^4 delta^2/a^5")
CHECK_CLOSE(integral, 3 * a_pl / (math.pi**2 * delta**4), 1e-8, "bulk integral = 3a/(pi^2 delta^4)")
CHECK_CLOSE((1 / 30) / 24 * (-math.pi**2), -math.pi**2 / 720, 1e-15, "-B4/4! f''' = -pi^2/720")
CHECK_CLOSE(-(1 / 42) / 720 * (-6 * math.pi**4 * delta**2), math.pi**4 * delta**2 / 5040, 1e-15, "B6 term")
CHECK_CLOSE(special.bernoulli(6)[4], -1 / 30, 1e-12, "B4 = -1/30")
CHECK_CLOSE(special.bernoulli(6)[6], 1 / 42, 1e-12, "B6 = 1/42")

# --- Example 8.28: the finite part and Richardson extrapolation
example("8.28", "The Casimir energy from the regulated mode sum")
exact = -math.pi**2 / 720
print(f"Casimir energy per area between plates, a = 1: exact -pi^2/720 = {exact:.8f}")
print("  delta    finite part   minus exact   predicted pi^4 delta^2/5040")
finite = {}
for dl in (0.4, 0.2, 0.1, 0.05, 0.025):
    finite[dl] = qft.casimir_mode_sum_finite_part(1.0, dl)
    predd = math.pi**4 * dl**2 / 5040
    print(f"  {dl:5.3f}  {finite[dl]:.8f}  {finite[dl] - exact:.3e}     {predd:.3e}")
for dl in (0.05, 0.025):
    ratio = (finite[dl] - exact) / (math.pi**4 * dl**2 / 5040)
    CHECK_CLOSE(ratio, 1.0, 0.01, f"delta = {dl}: error / prediction")
richardson = (4 * finite[0.025] - finite[0.05]) / 3
print(f"  Richardson from delta = 0.05, 0.025: {richardson:.8f}")
CHECK_CLOSE(round(richardson, 9), exact, 1e-7, "Richardson = -pi^2/720")
rat05 = (finite[0.05] - exact) / (math.pi**4 * 0.05**2 / 5040)
print(f"  error / prediction at delta = 0.05: {rat05:.4f}")
CHECK_CLOSE(round(rat05, 4), 0.9985, 1e-9, "ratio 0.9985 at delta = 0.05")
f2a = qft.casimir_mode_sum_finite_part(2.0, 0.05)
print(f"  a = 2, delta = 0.05: {f2a:.8f}   -pi^2/(720 x 8) = {exact / 8:.8f}")
CHECK_CLOSE(f2a, exact / 8 + math.pi**4 * 0.05**2 / (5040 * 32), 2e-7, "a^-3 scaling")

# --- Example 8.29: SI numbers
example("8.29", "The Casimir pressure in SI units")
a = 1e-6
e_area = float(qft.casimir_energy_per_area_si(a))
p_si = float(qft.casimir_pressure_si(a))
hfd = 1e-10
p_numeric = (qft.casimir_energy_per_area_si(a + hfd) - qft.casimir_energy_per_area_si(a - hfd)) / (2 * hfd)
print(f"hbar c = {qft.HBAR * qft.C_LIGHT:.6e} J m")
print(f"a = 1 um: E/A = {e_area * 1e9:.4f} nJ/m^2; pressure -d(E/A)/da = {-float(p_numeric) * 1e3:.4f} mPa "
      f"(attractive), |P| = pi^2 hbar c/(240 a^4) = {p_si * 1e3:.4f} mPa")
print(f"a = 100 nm: P = {float(qft.casimir_pressure_si(1e-7)):.2f} Pa")
print(f"a = 10 nm:  P = {float(qft.casimir_pressure_si(1e-8)) / 101325:.3f} atm")
CHECK_CLOSE(float(p_numeric) * 1e3, p_si * 1e3, 1e-6, "|P| = d(E/A)/da")
CHECK_CLOSE(e_area, -math.pi**2 * sc.hbar * sc.c / (720 * a**3), 1e-20, "E/A closed form in SI")
CHECK_CLOSE(p_si * 1e3, 1.30, 0.005, "P(1 um) = 1.30 mPa")
CHECK_CLOSE(float(qft.casimir_pressure_si(1e-7)) / p_si, 1e4, 1e-9, "a^-4 scaling")

# --- Example 8.30: sphere against plate
example("8.30", "Sphere against plate: the proximity-force approximation")
R_sph = 0.1
print(f"sphere of radius R = {R_sph * 100:.0f} cm above a plate; F = int 2 pi rho P(h(rho)) d rho, h = a + R - sqrt(R^2 - rho^2)")
print("    a        integrated force       2 pi R |E/A|(a)      ratio")
for a_s in (0.5e-6, 1e-6, 3e-6):
    # in the gap variable u = h - a in [0, R], the ring area is 2 pi rho d rho = 2 pi (R - u) du
    integrand = lambda u, a_s=a_s: 2 * math.pi * (R_sph - u) * float(qft.casimir_pressure_si(a_s + u))
    f_int, _ = integrate.quad(integrand, 0, R_sph, points=[a_s, 10 * a_s, 100 * a_s], limit=400)
    f_pfa = 2 * math.pi * R_sph * abs(float(qft.casimir_energy_per_area_si(a_s)))
    print(f"  {a_s * 1e6:4.1f} um    {f_int:.6e} N        {f_pfa:.6e} N     {f_int / f_pfa:.6f}")
    CHECK_CLOSE(f_int / f_pfa, 1.0, 5 * a_s / R_sph, f"PFA at a = {a_s}")
f1 = 2 * math.pi * R_sph * abs(float(qft.casimir_energy_per_area_si(1e-6)))
CHECK_CLOSE(f1, math.pi**3 * sc.hbar * sc.c * R_sph / (360 * 1e-18), 1e-20, "pi^3 hbar c R/(360 a^3)")

# --- Example 8.31: where real metals stop being mirrors
example("8.31", "Where real metals stop being mirrors")
hw_p = 9.0
lam_p = sc.h * sc.c / (hw_p * sc.eV)
print(f"gold, plasma energy hbar omega_p = {hw_p:.1f} eV: plasma wavelength 2 pi c/omega_p = {lam_p * 1e9:.1f} nm")
for a_s in (1e-6, 1e-7, 1.064e-8):
    print(f"  a = {a_s * 1e9:7.2f} nm: a / lambda_p = {a_s / lam_p:6.3f}")
CHECK_CLOSE(lam_p * 1e9, hc_ev_nm / hw_p, 1e-9, "lambda_p = 1239.84 eV nm / 9 eV")

# ============================================================================
print("\n--- Exercise answers")
# 8.3: two protons 1 fm apart
print(f"  8.3: alpha hbar c / 1 fm = {v_fm:.4f} MeV")
CHECK_CLOSE(v_fm, 1.44, 0.005, "ex 8.3: 1.44 MeV")
# 8.13: FM transmitter photon rate
rate_fm = 5e4 / (sc.h * 1e8)
print(f"  8.12: 50 kW at 100 MHz: {rate_fm:.3e} photons/s, hbar omega = {sc.h * 1e8 / sc.eV:.3e} eV")
CHECK_CLOSE(rate_fm, 7.546e29, 0.001e29, "ex 8.12: 7.55e29 photons/s")
# 8.16: norms of (a0 + a3)^dag and (a0 + 2 a3)^dag one-photon states
n1 = np.array([1.0, 0, 0, 1]) @ gram @ np.array([1.0, 0, 0, 1])
n2 = np.array([1.0, 0, 0, 2]) @ gram @ np.array([1.0, 0, 0, 2])
print(f"  8.15: norms {n1:+.1f}, {n2:+.1f}")
CHECK(n1 == 0.0 and n2 == 3.0, "ex 8.15: norms 0 and 3")
# 8.22: Landau gauge propagator is transverse
D_landau = -(G - np.outer(k_lo, k_lo) / ksq) / ksq
print(f"  8.21: Landau gauge: max |k^mu D_mu nu| = {tiny(np.abs(k_up @ D_landau).max(), 1e-14)}")
CHECK(np.abs(k_up @ D_landau).max() < 1e-14, "ex 8.21: Landau propagator transverse")
# 8.24: zeta(-3) = 1/120 gives -pi^2/720
zeta_m3 = -special.bernoulli(4)[4] / 4
print(f"  8.23: zeta(-3) = -B4/4 = {zeta_m3:.8f};  -(pi^2/6) zeta(-3) = {-(math.pi**2 / 6) * zeta_m3:.8f}")
CHECK_CLOSE(zeta_m3, 1 / 120, 1e-12, "ex 8.23: zeta(-3) = 1/120")
CHECK_CLOSE(float(special.zeta(-3)), 1 / 120, 1e-12, "ex 8.23: scipy zeta(-3)")
CHECK_CLOSE(-(math.pi**2 / 6) * zeta_m3, exact, 1e-12, "ex 8.23: -pi^2/720")
# 8.26: predicted vs observed error at delta = 0.1
print(f"  8.25: delta = 0.1: observed {finite[0.1] - exact:.4e}, predicted {math.pi**4 * 0.01 / 5040:.4e}")
CHECK_CLOSE((finite[0.1] - exact) / (math.pi**4 * 0.01 / 5040), 1.0, 0.01, "ex 8.25: ratio at 0.1")
rel = 1 - (finite[0.1] - exact) / (math.pi**4 * 0.01 / 5040)
print(f"        relative difference {100 * rel:.1f} %")
CHECK_CLOSE(round(100 * rel, 1), 0.6, 1e-9, "ex 8.25: 0.6 %")
# 8.27: Richardson residual is O(delta^4)
res = richardson - exact
print(f"  8.26: Richardson residual {res:.2e}")
CHECK(abs(res) < 2e-8, "ex 8.26: Richardson residual below 2e-8")
# 8.28: one atmosphere
atm = 101325.0
a_atm = (math.pi**2 * qft.HBAR * qft.C_LIGHT / (240 * atm)) ** 0.25
print(f"  8.27: P = 1 atm at a = {a_atm * 1e9:.2f} nm")
CHECK_CLOSE(float(qft.casimir_pressure_si(a_atm)), atm, 1e-9, "ex 8.27: P = 1 atm")
CHECK_CLOSE(round(a_atm * 1e9, 2), 10.64, 1e-9, "ex 8.27: 10.64 nm")
# 8.29: force on 1 cm^2 at 1 um
force = p_si * 1e-4
print(f"  8.28: force on 1 cm^2 at 1 um: {force:.3e} N")
CHECK_CLOSE(force, 1.300e-7, 0.001e-7, "ex 8.28: 1.30e-7 N")
print(f"        equivalent mass F/g = {force / sc.g * 1e9:.1f} ug")
CHECK_CLOSE(force / sc.g * 1e9, 13.3, 0.05, "ex 8.28: about 13 ug")
# 8.30: weight per area of a 100 nm gold film
w_film = 19300 * sc.g * 100e-9
print(f"  8.29: weight per area of 100 nm gold: {w_film * 1e3:.2f} mPa;  Casimir/weight at 1 um = {p_si / w_film:.4f}")
CHECK_CLOSE(w_film * 1e3, 18.93, 0.01, "ex 8.29: 18.93 mPa")
a_eq = (math.pi**2 * qft.HBAR * qft.C_LIGHT / (240 * w_film)) ** 0.25
print(f"        Casimir pressure equals the weight at a = {a_eq * 1e6:.2f} um")
CHECK_CLOSE(a_eq * 1e6, (p_si / w_film) ** 0.25, 1e-12, "ex 8.29: a^-4 scaling")
CHECK_CLOSE(round(a_eq * 1e6, 2), 0.51, 1e-9, "ex 8.29: 0.51 um")
CHECK_CLOSE(round(100 * p_si / w_film, 1), 6.9, 1e-9, "ex 8.29: 6.9 %")

sys.exit(book_finish(8))
