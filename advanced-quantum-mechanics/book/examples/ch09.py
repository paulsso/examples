"""ch09.py - the worked examples of Chapter 9 (Atomic Structure: Fine Structure,
Zeeman and Hyperfine Effects), each checked against an independent value:
a closed form, a second method, or a CODATA constant.

Units: energies in eV (or micro-eV), frequencies in Hz, fields in tesla and
V/m; the Stark parts and the radial integrals use atomic units
(hbar = m_e = e = 4 pi eps0 = 1, lengths in a0, energies in hartree).
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import aqm
from scipy import constants as sc
from scipy import integrate

ALPHA, MC2 = aqm.ALPHA, aqm.MC2_EV
GHZ = aqm.EV / aqm.H_PLANCK / 1e9                        # eV -> GHz
MHZ = GHZ * 1e3                                          # eV -> MHz
CM1 = aqm.EV / (aqm.H_PLANCK * aqm.C_LIGHT) / 100        # eV -> cm^-1
UEV = 1e6                                                # eV -> micro-eV
LAMB_2S = 1057.845                                       # MHz, measured 2s1/2 - 2p1/2
F21 = 1420.405751768                                     # MHz, measured 21 cm line


def codata(name):
    return sc.physical_constants[name][0]


def dirac(n, j, z=1):
    """Exact Dirac-Coulomb energy minus mc^2 in eV (closed form, no cancellation)."""
    d = (z * ALPHA) ** 2 / (j + 0.5 + math.sqrt((j + 0.5) ** 2 - (z * ALPHA) ** 2))
    return MC2 * math.expm1(-0.5 * math.log1p((z * ALPHA / (n - d)) ** 2))


def radial_mean(n, l, f, z=1.0):
    """<n l| f(r) |n l> by quadrature of R_nl^2 r^2 (atomic units)."""
    g = lambda r: aqm.hydrogenic_radial_wavefunction(n, l, r, z) ** 2 * r**2 * f(r)
    val, _ = integrate.quad(g, 0, np.inf, epsabs=1e-13, epsrel=1e-12, limit=200)
    return val


def p_squared(n, l, z=1.0, h=1e-6):
    """<p^2> = int (R'^2 + l(l+1) R^2/r^2) r^2 dr, with R' by central differences."""
    rf = lambda r: aqm.hydrogenic_radial_wavefunction(n, l, r, z)
    def g(r):
        d = (rf(r + h) - rf(r - h)) / (2 * h)
        return d**2 * r**2 + l * (l + 1) * rf(r) ** 2
    val, _ = integrate.quad(g, h, np.inf, epsabs=1e-12, epsrel=1e-10, limit=200)
    return val


# ============================================================================
#  9.1 The fine structure of hydrogen
# ============================================================================

example("9.1", "Hydrogen's ladder of energy scales")
ry = aqm.RYDBERG_EV
ry_codata = codata("Rydberg constant times hc in eV")
fine = ALPHA**4 * MC2
lamb = ALPHA**5 * MC2 * math.log(1 / ALPHA**2)
hfs = ALPHA**4 * MC2 * aqm.G_PROTON * aqm.M_E / aqm.M_P
print(f"mc^2 = {MC2:.2f} eV   alpha = 1/{1 / ALPHA:.6f}")
print(f"Bohr       Ry = alpha^2 mc^2/2          = {ry:.6f} eV")
print(f"fine       alpha^4 mc^2                 = {fine:.4e} eV")
print(f"Lamb       alpha^5 mc^2 ln(1/alpha^2)   = {lamb:.4e} eV")
print(f"hyperfine  alpha^4 mc^2 g_p m_e/m_p     = {hfs:.4e} eV")
CHECK_CLOSE(ry, ry_codata, 1e-9, "Ry = alpha^2 mc^2/2 vs CODATA R_inf hc")
CHECK_CLOSE(fine / (2 * ry), ALPHA**2, 1e-12, "fine/Bohr scale = alpha^2")
CHECK(lamb < fine and hfs < fine, "Lamb and hyperfine scales below fine structure")

example("9.2", "How fast is the electron?")
for n, l, z in ((1, 0, 1), (2, 0, 1), (2, 1, 1), (1, 0, 80)):
    p2 = p_squared(n, l, z, h=1e-5 / z)
    v = ALPHA * math.sqrt(p2)
    print(f"Z = {z:2d}  n = {n} l = {l}:  <p^2> = {p2:.6f} au   v_rms/c = {v:.6f}   Z alpha/n = {z * ALPHA / n:.6f}")
    CHECK_CLOSE(p2, z**2 / n**2, 1e-7, "<p^2> = Z^2/n^2 (virial theorem)")
    CHECK_CLOSE(v, z * ALPHA / n, 1e-8, "v_rms/c = Z alpha/n")

example("9.3", "The p^4 correction from (E - V)^2")
for n, l in ((1, 0), (2, 0), (2, 1), (3, 2)):
    en = -0.5 / n**2                                          # hartree
    quad = radial_mean(n, l, lambda r: (en + 1 / r) ** 2)     # <(E - V)^2>, au
    # H_rel = -p^4/(8 m^3 c^2) = -(4 m^2 (E-V)^2)/(8 m^3 c^2) = -(E-V)^2/(2 m c^2);
    # in au: -(E-V)^2 alpha^2/2 hartree.
    rel_quad = -0.5 * quad * ALPHA**2 * aqm.HARTREE_EV
    rel_mod = aqm.fine_structure_terms(n, l, l + 0.5)[0]
    print(f"n = {n} l = {l}: <(E-V)^2> = {quad:.8f} au  <H_rel> = {rel_quad * UEV:10.4f} micro-eV"
          f"  (closed form {rel_mod * UEV:10.4f})")
    CHECK_CLOSE(quad, en**2 * (4 * n / (l + 0.5) - 3), 1e-9, "<(E-V)^2> = E_n^2 (4n/(l+1/2) - 3)")
    CHECK_CLOSE(rel_quad * UEV, rel_mod * UEV, 1e-6, "quadrature vs fine_structure_terms")

example("9.4", "Radial expectation values")
print(" n l     <1/r>       <1/r^2>      <1/r^3>    (quadrature; closed forms agree)")
for n, l in ((1, 0), (2, 0), (2, 1), (3, 1), (3, 2)):
    m1 = radial_mean(n, l, lambda r: 1 / r)
    m2 = radial_mean(n, l, lambda r: 1 / r**2)
    m3 = radial_mean(n, l, lambda r: 1 / r**3) if l > 0 else float("inf")
    s3 = f"{m3:11.8f}" if l > 0 else "   diverges"
    print(f" {n} {l}  {m1:11.8f}  {m2:11.8f}  {s3}")
    CHECK_CLOSE(m1, 1 / n**2, 1e-10, "<1/r> = Z/n^2")
    CHECK_CLOSE(m2, 1 / (n**3 * (l + 0.5)), 1e-10, "<1/r^2> = Z^2/(n^3 (l+1/2))")
    if l > 0:
        CHECK_CLOSE(m3, 1 / (n**3 * l * (l + 0.5) * (l + 1)), 1e-9, "<1/r^3> = Z^3/(n^3 l(l+1/2)(l+1))")

example("9.5", "The Darwin term and the Compton wavelength")
lam_c = aqm.HBAR / (aqm.M_E * aqm.C_LIGHT)
print(f"reduced Compton wavelength hbar/mc = {lam_c * 1e15:.4f} fm = alpha a0 = {ALPHA * aqm.A0 * 1e15:.4f} fm")
CHECK_CLOSE(lam_c, ALPHA * aqm.A0, 1e-9, "hbar/mc = alpha a0")
e2 = aqm.E_CHARGE**2 / (4 * math.pi * sc.epsilon_0)
for n in (1, 2, 3):
    psi0 = aqm.hydrogenic_radial_wavefunction(n, 0, 0.0) ** 2 / (4 * math.pi)   # a0^-3
    darwin_si = math.pi * aqm.HBAR**2 / (2 * aqm.M_E**2 * aqm.C_LIGHT**2) * e2 * psi0 / aqm.A0**3 / aqm.EV
    darwin_mod = aqm.fine_structure_terms(n, 0, 0.5)[2]
    print(f"{n}s: |psi(0)|^2 = {psi0:.6f} a0^-3 (1/(pi n^3) = {1 / (math.pi * n**3):.6f})"
          f"   Darwin {darwin_mod * UEV:8.4f} micro-eV")
    CHECK_CLOSE(psi0, 1 / (math.pi * n**3), 1e-12, "|psi_ns(0)|^2 = 1/(pi n^3)")
    CHECK_CLOSE(darwin_si / darwin_mod, 1.0, 1e-8, "Darwin term in SI vs (E_n^2/mc^2) 2n")
ratio_smear = (6 / 8)
print(f"smearing: <dV> = (1/6)<dr^2> lap V matches H_D when <dr^2> = {ratio_smear:.2f} (hbar/mc)^2")
CHECK_CLOSE(ratio_smear * (1 / 6), 1 / 8, 1e-15, "(1/6)(3/4) = 1/8, the coefficient of hbar^2 lap V/(m^2 c^2)")

example("9.6", "L.S in the product and coupled bases")
lv, sv = aqm.lsj_operators(1)
ls = sum(a @ b for a, b in zip(lv, sv))
jv = [a + b for a, b in zip(lv, sv)]
j2 = sum(a @ a for a in jv)
w = np.linalg.eigvalsh(ls)
print("eigenvalues of L.S (hbar^2):", " ".join(f"{x:+.4f}" for x in w))
print(f"[L.S, J^2] = 0: {np.linalg.norm(aqm.commutator(ls, j2)) < 1e-12}   "
      f"[L.S, J_z] = 0: {np.linalg.norm(aqm.commutator(ls, jv[2])) < 1e-12}   "
      f"||[L.S, L_z]|| = {np.linalg.norm(aqm.commutator(ls, lv[2])):.4f}")
CHECK(np.allclose(w, sorted([-1, -1, 0.5, 0.5, 0.5, 0.5]), atol=1e-12), "L.S = (j(j+1) - l(l+1) - 3/4)/2")
CHECK(np.linalg.norm(aqm.commutator(ls, j2)) < 1e-12, "L.S commutes with J^2")
CHECK(np.linalg.norm(aqm.commutator(ls, lv[2])) > 0.5, "L.S does not commute with L_z")

example("9.7", "The n = 2 fine structure term by term")
unit = (aqm.RYDBERG_EV / 4) ** 2 / MC2
want_tot = {"2s1/2": -2.5, "2p1/2": -2.5, "2p3/2": -0.5}
print("micro-eV     relativistic  spin-orbit    Darwin     total   total/(E_2^2/mc^2)")
for name, l, j in (("2s1/2", 0, 0.5), ("2p1/2", 1, 0.5), ("2p3/2", 1, 1.5)):
    rel, so, dar = aqm.fine_structure_terms(2, l, j)
    tot = rel + so + dar
    print(f"{name}:      {rel * UEV:10.4f}  {so * UEV:10.4f}  {dar * UEV:9.4f}  {tot * UEV:9.4f}   {tot / unit:+.4f}")
    CHECK_CLOSE(tot / unit, want_tot[name], 1e-12, f"{name} total = (E_2^2/2mc^2)(3 - 4n/(j+1/2))")
    CHECK_CLOSE(tot, aqm.fine_structure_energy(2, j) + aqm.RYDBERG_EV / 4, 1e-9,
                f"{name} pieces sum to E_nj - E_n")

example("9.8", "The j-only formula against the exact Dirac energy")
print("level    E_nj - E_n (micro-eV)   Dirac - formula (micro-eV)")
for n, l, j in ((1, 0, 0.5), (2, 0, 0.5), (2, 1, 1.5), (3, 0, 0.5), (3, 1, 1.5), (3, 2, 2.5)):
    fs = aqm.fine_structure_energy(n, j)
    shift = fs + aqm.RYDBERG_EV / n**2
    diff = dirac(n, j) - fs
    name = f"{n}{'spd'[l]}{int(2 * j)}/2"
    print(f"{name:7s}  {shift * UEV:12.4f}            {diff * UEV:+.6f}")
    CHECK(abs(diff) < 5 * ALPHA**6 * MC2, "Dirac - formula is O(alpha^6 mc^2)")
split = aqm.fine_structure_energy(2, 1.5) - aqm.fine_structure_energy(2, 0.5)
split_dirac = dirac(2, 1.5) - dirac(2, 0.5)
print(f"alpha^6 mc^2 = {ALPHA**6 * MC2 * UEV:.4f} micro-eV")
print(f"2p3/2 - 2p1/2: {split * UEV:.4f} micro-eV = {split * GHZ:.4f} GHz = {split * CM1:.5f} cm^-1")
print(f"exact Dirac:   {split_dirac * GHZ:.6f} GHz, larger by {(split_dirac - split) * MHZ:.3f} MHz")
CHECK_CLOSE(split * GHZ, ALPHA**4 * MC2 / 32 * GHZ, 1e-9, "2p splitting = alpha^4 mc^2/32")
CHECK_CLOSE((split_dirac - split) * MHZ, 0.3644, 2e-3, "Dirac - formula for the 2p splitting (MHz)")
CHECK_CLOSE((split_dirac - split) / (5 / 256 * ALPHA**6 * MC2), 1.0, 1e-3,
            "difference = (5/256) alpha^6 mc^2 from the next order of the Dirac expansion")

# ============================================================================
#  9.2 Atoms in a magnetic field
# ============================================================================

example("9.9", "The size of the magnetic energy")
mub_ghz = aqm.bohr_magneton_frequency() / 1e9
print(f"mu_B = {aqm.MU_B_EV_PER_T * UEV:.4f} micro-eV/T,  mu_B/h = {mub_ghz:.6f} GHz/T")
print(f"2p fine-structure splitting = {split * UEV:.4f} micro-eV = mu_B x {split / aqm.MU_B_EV_PER_T:.4f} T")
CHECK_CLOSE(aqm.MU_B_EV_PER_T, aqm.E_CHARGE * aqm.HBAR / (2 * aqm.M_E) / aqm.EV, 1e-9, "mu_B = e hbar/2m in eV/T")
CHECK_CLOSE(mub_ghz, aqm.MU_B_EV_PER_T * GHZ, 1e-9, "mu_B/h from eV/T")

example("9.10", "Lande factors from the projection theorem")
for l in (1, 2):
    lv, sv = aqm.lsj_operators(l)
    jv = [a + b for a, b in zip(lv, sv)]
    j2 = sum(a @ a for a in jv)
    w, v = np.linalg.eigh(10 * j2 + jv[2])          # distinct labels 10 j(j+1) + m
    mu = lv[2] + 2 * sv[2]
    for j in (l - 0.5, l + 0.5):
        g_num = []
        for k in range(len(w)):
            jj = 10 * j * (j + 1)
            m = w[k] - jj
            if abs(m) <= j + 1e-9 and abs(m) > 1e-9 and abs(round(2 * m) - 2 * m) < 1e-9:
                g_num.append(np.real(v[:, k].conj() @ mu @ v[:, k]) / m)
        g_hand = 1 + (j * (j + 1) + 0.75 - l * (l + 1)) / (2 * j * (j + 1))
        print(f"l = {l}, j = {j}: <L_z + 2S_z>/m_j = {np.mean(g_num):.6f} for all {len(g_num)} m_j;"
              f"  lande_g_factor = {aqm.lande_g_factor(j, l, 0.5):.6f}")
        CHECK(np.allclose(g_num, g_hand, atol=1e-10), "projection theorem: <L_z+2S_z> = g_J m_j")
        CHECK_CLOSE(aqm.lande_g_factor(j, l, 0.5), g_hand, 1e-12, "lande_g_factor vs hand formula")

example("9.11", "Weak-field slopes of the 2p levels")
xi = 2 * split / 3
weak = aqm.zeeman_slopes(1e-6, xi)
print(f"xi = 2 dE_fs/3 = {xi * UEV:.4f} micro-eV")
print("slopes dE/dB in mu_B at 1e-6 T:", " ".join(f"{x:+.4f}" for x in weak))
lande = sorted([4 / 3 * m for m in (1.5, 0.5, -0.5, -1.5)] + [2 / 3 * m for m in (0.5, -0.5)])
CHECK(np.allclose(np.sort(weak), lande, atol=1e-4), "weak-field slopes = g_J m_j")
CHECK(np.allclose(weak[:2], [-1 / 3, 1 / 3], atol=1e-4), "the two lowest levels are 2p1/2 with g_J m_j = -+1/3")

example("9.12", "Strong field: Paschen-Back and the leftover spin-orbit energy")
b = 1e3
hs = aqm.zeeman_hamiltonian(b, xi)
w, v = np.linalg.eigh(hs)
lv, sv = aqm.lsj_operators(1)
ml_d, ms_d = np.real(np.diag(lv[2])), np.real(np.diag(sv[2]))
print(f"B = {b:.0f} T, mu_B B / xi = {aqm.MU_B_EV_PER_T * b / xi:.1f}")
print(" m_l   m_s   slope    (E - mu_B B (m_l + 2 m_s))/xi   m_l m_s")
slopes = aqm.zeeman_slopes(b, xi)
for k in range(6):
    i = int(np.argmax(np.abs(v[:, k]) ** 2))
    ml, ms = ml_d[i], ms_d[i]
    resid = (w[k] - aqm.MU_B_EV_PER_T * b * (ml + 2 * ms)) / xi
    sl = 0.0 if abs(slopes[k]) < 5e-5 else slopes[k]
    print(f" {ml:+.0f}   {ms:+.1f}   {sl:+.4f}        {resid:+.4f}                {ml * ms + 0.0:+.2f}")
    CHECK_CLOSE(slopes[k], ml + 2 * ms, 2e-3, "strong-field slope = m_l + 2 m_s")
    CHECK_CLOSE(resid, ml * ms, 2e-3, "residual = xi m_l m_s (first order in L.S, uncoupled basis)")

example("9.13", "The crossover field B*")
b_star = split / aqm.MU_B_EV_PER_T
b_si = ALPHA**4 * aqm.M_E * aqm.C_LIGHT**2 / 32 / (aqm.E_CHARGE * aqm.HBAR / (2 * aqm.M_E))
print(f"B* = dE_fs / mu_B = {b_star:.4f} T   (x = mu_B B*/xi = {aqm.MU_B_EV_PER_T * b_star / xi:.4f})")
CHECK_CLOSE(b_star, b_si, 1e-9, "B* vs alpha^4 m c^2/32 over e hbar/2m in SI")
CHECK_CLOSE(aqm.MU_B_EV_PER_T * b_star / xi, 1.5, 1e-12, "B* is x = 3/2")

example("9.14", "Blocks of fixed m_j")
hb = aqm.zeeman_hamiltonian(0.5, xi) / xi
mj = ml_d + ms_d
leak = max(abs(hb[i, k]) for i in range(6) for k in range(6) if abs(mj[i] - mj[k]) > 0.1)
w0 = aqm.zeeman_levels(0.0, xi) / xi
print("basis m_j:", " ".join(f"{x:+.1f}" for x in mj))
print(f"largest element between different m_j: {leak:.1e}")
print("B = 0 levels / xi:", " ".join(f"{x:+.4f}" for x in w0))
CHECK(leak == 0.0, "H has no elements between different m_j")
CHECK(np.allclose(w0, [-1, -1, 0.5, 0.5, 0.5, 0.5], atol=1e-12), "B = 0: -xi (j=1/2) and xi/2 (j=3/2)")
for x in (0.3, 2.0):
    lev = aqm.zeeman_levels(x * xi / aqm.MU_B_EV_PER_T, xi) / xi
    CHECK(np.any(np.isclose(lev, 0.5 + 2 * x, atol=1e-12)) and np.any(np.isclose(lev, 0.5 - 2 * x, atol=1e-12)),
          "stretched states m_j = +-3/2 are exactly xi/2 +- 2 mu_B B")
print("stretched states m_j = +-3/2: E = xi/2 +- 2 mu_B B exactly (checked at x = 0.3 and 2)")

example("9.15", "The six 2p levels through the crossover")
print(" B/B*     x     levels / xi")
for frac in (0.0, 0.2, 1.0, 5.0):
    x = 1.5 * frac
    lev = aqm.zeeman_levels(frac * b_star, xi) / xi
    print(f" {frac:4.1f}  {x:5.2f}  " + " ".join(f"{e:+8.4f}" for e in lev))
    CHECK_CLOSE(np.sum(lev), 0.0, 1e-12, "trace of H is zero")
    for sgn in (1, -1):
        mjh = (x - 0.5) / 2 + sgn * math.sqrt(((x + 0.5) / 2) ** 2 + 0.5)
        CHECK(np.any(np.isclose(lev, mjh, atol=1e-12)), "m_j = 1/2 closed form present")
lev02 = aqm.zeeman_levels(0.2 * b_star, xi) / xi
weak_pred = sorted([0.5 + 4 / 3 * m * 0.3 for m in (1.5, 0.5, -0.5, -1.5)] + [-1 + 2 / 3 * m * 0.3 for m in (0.5, -0.5)])
print("weak-field formula at 0.2 B*: " + " ".join(f"{e:+8.4f}" for e in weak_pred))
CHECK(np.max(np.abs(np.sort(lev02) - weak_pred)) < 0.05, "weak-field formula within 0.05 xi at 0.2 B*")
lev5 = aqm.zeeman_levels(5 * b_star, xi) / xi
strong_pred = sorted([7.5 * (ml + 2 * ms) + ml * ms for ml in (1, 0, -1) for ms in (0.5, -0.5)])
print("strong-field formula at 5 B*: " + " ".join(f"{e:+8.4f}" for e in strong_pred))
CHECK(np.max(np.abs(np.sort(lev5) - strong_pred)) < 0.1, "strong-field formula within 0.1 xi at 5 B*")

# ============================================================================
#  9.3 Atoms in an electric field
# ============================================================================

example("9.16", "Parity and the first matrix elements of z")
z11 = aqm.hydrogen_z_matrix_element(1, 0, 1, 0)
z12 = aqm.hydrogen_z_matrix_element(1, 0, 2, 1)
a2p = 2 * z12**2 / (0.5 - 0.125)
print(f"<1s|z|1s> = {z11:.1f} (selection rule l' = l +- 1)")
print(f"<1s|z|2p0> = {z12:.8f} a0   (128 sqrt2/243 = {128 * math.sqrt(2) / 243:.8f})")
print(f"2p0 term alone: alpha = 2|<1s|z|2p0>|^2/(E_2p - E_1s) = {a2p:.4f} a0^3")
CHECK(z11 == 0.0, "<1s|z|1s> = 0 by parity")
CHECK_CLOSE(z12, 128 * math.sqrt(2) / 243, 1e-10, "<1s|z|2p0> closed form")
CHECK_CLOSE(a2p, 2 * (128 * math.sqrt(2) / 243) ** 2 / 0.375, 1e-9, "2p-only polarizability")

example("9.17", "Dalgarno-Lewis: the first-order state in closed form")
# psi1 = f(r) cos(theta), f = -(r + r^2/2) e^-r / sqrt(pi); check (H0 - E0) psi1 = -z psi0, l = 1 channel
f = lambda r: -(r + r**2 / 2) * np.exp(-r) / math.sqrt(math.pi)
rr = np.linspace(0.2, 12.0, 60)
hh = 1e-4
f0, fp, fm = f(rr), f(rr + hh), f(rr - hh)
d1, d2 = (fp - fm) / (2 * hh), (fp - 2 * f0 + fm) / hh**2
lhs = -0.5 * (d2 + 2 * d1 / rr - 2 * f0 / rr**2) - f0 / rr + 0.5 * f0
rhs = -rr * np.exp(-rr) / math.sqrt(math.pi)
dev = np.max(np.abs(lhs - rhs))
print(f"(H0 - E0) psi1 = -z psi0 on 60 points in [0.2, 12] a0, to 1e-6: {dev < 1e-6}")
r2 = radial_mean(1, 0, lambda r: r**2)
r3 = radial_mean(1, 0, lambda r: r**3)
alpha_dl = 2 / 3 * (r2 + r3 / 2)
print(f"<r^2> = {r2:.6f}, <r^3> = {r3:.6f};  alpha_d = (2/3)<r^2 + r^3/2> = {alpha_dl:.6f} a0^3")
CHECK(dev < 1e-6, "psi1 solves the first-order equation")
CHECK_CLOSE(r2, 3.0, 1e-10, "<r^2>_1s = 3")
CHECK_CLOSE(r3, 7.5, 1e-10, "<r^3>_1s = 15/2")
CHECK_CLOSE(alpha_dl, 4.5, 1e-10, "alpha_d = 9/2")

example("9.18", "The polarizability as a sum over a box spectrum")
a_tot, e1, contrib = aqm.polarizability_1s_pseudospectrum()
bound = e1 < 0
print(f"box r_max = 30 a0, 2000 points: alpha_d = {a_tot:.4f} a0^3 (exact 9/2)")
print("lowest l = 1 box levels (hartree):", " ".join(f"{e:.5f}" for e in e1[:4]),
      " exact -1/2n^2:", " ".join(f"{-0.5 / n**2:.5f}" for n in (2, 3, 4, 5)))
print(f"states with E < 0: {int(bound.sum())}, they give {contrib[bound].sum():.4f};"
      f"  E > 0 states give {contrib[~bound].sum():.4f}")
CHECK_CLOSE(a_tot, 4.5, 2e-3, "pseudospectrum alpha_d vs 9/2")
CHECK_CLOSE(e1[0], -0.125, 1e-4, "lowest box level ~ E_2p")
CHECK_CLOSE(e1[1], -0.5 / 9, 1e-4, "second box level ~ E_3p")

example("9.19", "Bound states alone are not enough")
k = np.arange(2, 20001, dtype=float)
r2k = np.exp(8 * math.log(2) + 7 * np.log(k) + (2 * k - 5) * np.log(k - 1) - (2 * k + 5) * np.log(k + 1))
quad = [3 * aqm.hydrogen_z_matrix_element(1, 0, int(m), 1) ** 2 for m in k[:7]]
print(" n   |<1s|r|np>|^2 formula   quadrature")
for m in range(3):
    print(f" {int(k[m])}     {r2k[m]:.10f}       {quad[m]:.10f}")
ab = 2 * r2k / 3 / (0.5 - 0.5 / k**2)
fsum = 2 / 3 * r2k * (0.5 - 0.5 / k**2)
print(f"2p alone {ab[0]:.4f}; all bound p states {ab.sum():.4f} = {ab.sum() / 4.5:.1%} of 9/2")
print(f"oscillator strengths: bound {fsum.sum():.4f}, continuum {1 - fsum.sum():.4f} (sum rule: total 1)")
CHECK(np.allclose(quad, r2k[:7], rtol=1e-8), "closed form = quadrature for n = 2..8")
CHECK_CLOSE(ab[0], a2p, 1e-9, "2p term = Example 9.16")
CHECK_CLOSE(ab.sum(), 3.6633, 1e-4, "bound-state sum 3.6633")
CHECK_CLOSE(fsum.sum(), 0.5650, 1e-4, "bound oscillator strength 0.5650")

example("9.20", "The linear Stark effect of n = 2")
z22 = aqm.hydrogen_z_matrix_element(2, 0, 2, 1)
rad = aqm.radial_dipole_integral(2, 0, 2, 1)
stark = abs(z22) * 1e5 * aqm.A0 * GHZ
print(f"radial integral {rad:.6f} a0 (-3 sqrt3 = {-3 * math.sqrt(3):.6f}), angular 1/sqrt3; <2s|z|2p0> = {z22:.6f} a0")
print(f"3 e F a0 at F = 1e5 V/m: {stark:.4f} GHz")
CHECK_CLOSE(rad, -3 * math.sqrt(3), 1e-9, "radial integral -3 sqrt3")
CHECK_CLOSE(z22, -3.0, 1e-9, "<2s|z|2p0> = -3 a0")
CHECK_CLOSE(stark, 3 * aqm.E_CHARGE * 1e5 * aqm.A0 / aqm.H_PLANCK / 1e9, 1e-9, "3 e F a0 / h in SI")
w4, v4 = np.linalg.eigh(np.array([[0, z22], [z22, 0]]))
print(f"eigenvalues of z in (2s, 2p0): {w4[0]:+.4f}, {w4[1]:+.4f};  lower state ({v4[0, 0]:+.4f}, {v4[1, 0]:+.4f})")
CHECK(np.allclose(w4, [-3, 3]), "eigenvalues -+3")

example("9.21", "Fine structure and the Lamb shift tame the linear effect")
cg_half = aqm.clebsch_gordan(1, 0, 0.5, 0.5, 0.5, 0.5)
cg_3half = aqm.clebsch_gordan(1, 0, 0.5, 0.5, 1.5, 0.5)
c1, c3 = z22 * cg_half, z22 * cg_3half
dfs = split * MHZ
print(f"<2s1/2|z|2p1/2> = {c1:+.6f} a0 (sqrt3),  <2s1/2|z|2p3/2> = {c3:+.6f} a0 (-sqrt6)")
f_lamb = aqm.H_PLANCK * LAMB_2S * 1e6 / (3 * aqm.E_CHARGE * aqm.A0)
print(f"3 e F a0 = h x 1057.8 MHz at F = {f_lamb:.3g} V/m")
print(" F (V/m)    levels of the m_j = 1/2 block (MHz from 2p1/2)")
rows = []
for field in (1e3, 1e4, f_lamb, 1e5, 1e6):
    vv = field * aqm.A0 * aqm.E_CHARGE / aqm.H_PLANCK / 1e6               # e F a0 / h, MHz
    hm = np.array([[LAMB_2S, c1 * vv, c3 * vv], [c1 * vv, 0, 0], [c3 * vv, 0, dfs]])
    lev = np.linalg.eigvalsh(hm)
    rows.append((field, vv, lev))
    print(f" {field:8.3g}   {lev[0]:+12.3f} {lev[1]:+12.3f} {lev[2]:+12.3f}")
print(" F (V/m)    lower pair half gap  sqrt3 eFa0/h    outer half spread  3eFa0/h   (MHz)")
for field, vv, lev in rows:
    print(f" {field:8.3g}   {(lev[1] - lev[0]) / 2:12.3f}     {math.sqrt(3) * vv:10.3f}    {(lev[2] - lev[0]) / 2:12.3f}   {3 * vv:10.3f}")
field, vv, lev = rows[0]
pert = (c1 * vv) ** 2 / LAMB_2S + (c3 * vv) ** 2 / (LAMB_2S - dfs)
print(f"at 1e3 V/m the 2s level moves {lev[1] - LAMB_2S:+.4f} MHz; second order predicts {pert:+.4f} MHz")
CHECK_CLOSE(lev[1] - LAMB_2S, pert, 1e-3, "weak field: 2s shift is second order")
field, vv, lev = rows[3]
CHECK_CLOSE((lev[1] - lev[0]) / 2 / (math.sqrt(3) * vv), 1.0, 0.05, "1e5 V/m: 2s1/2-2p1/2 pair splits by +-sqrt3 e F a0")
field, vv, lev = rows[4]
CHECK_CLOSE((lev[2] - lev[0]) / 2 / (3 * vv), 1.0, 0.02, "1e6 V/m: outer half spread -> 3 e F a0")
f_fs = aqm.H_PLANCK * dfs * 1e6 / (3 * aqm.E_CHARGE * aqm.A0)
print(f"3 e F a0 = h x 10.949 GHz (the fine structure) at F = {f_fs:.3g} V/m")
CHECK_CLOSE(f_fs, f_lamb * dfs / LAMB_2S, 1e-9, "fine-structure field")
CHECK_CLOSE(c1, math.sqrt(3), 1e-9, "<2s1/2|z|2p1/2> = sqrt3 a0")
CHECK_CLOSE(c3, -math.sqrt(6), 1e-9, "<2s1/2|z|2p3/2> = -sqrt6 a0")
CHECK_CLOSE(f_lamb, 2.756e4, 1e-3, "crossover estimate 2.76e4 V/m")

# ============================================================================
#  9.4 Hyperfine structure and the Lamb shift
# ============================================================================

example("9.22", "The proton's magnet")
mu_n_over_b = codata("nuclear magneton") / codata("Bohr magneton")
mu_p = codata("proton mag. mom. to nuclear magneton ratio")
print(f"mu_N/mu_B = {mu_n_over_b:.6e} = m_e/m_p = 1/{1 / mu_n_over_b:.3f}")
print(f"g_p = {aqm.G_PROTON:.7f}: mu_p = (g_p/2) mu_N = {aqm.G_PROTON / 2:.6f} mu_N")
f_ratio = (4 / 3) * aqm.G_PROTON * aqm.M_E / aqm.M_P * 32
print(f"1s hyperfine / 2p fine structure = (4/3) g_p (m_e/m_p) x 32 = {f_ratio:.4f}")
CHECK_CLOSE(mu_n_over_b, aqm.M_E / aqm.M_P, 1e-9, "mu_N/mu_B = m_e/m_p")
CHECK_CLOSE(aqm.G_PROTON / 2, mu_p, 1e-9, "mu_p/mu_N = g_p/2")
CHECK_CLOSE(f_ratio, aqm.hydrogen_hyperfine_frequency(1, False, False) / 1e9 / (split * GHZ), 1e-9,
            "ratio from hydrogen_hyperfine_frequency")

example("9.23", "S.I and the total spin F")
sx, sy, sz = (0.5 * p for p in aqm.PAULI)
si = sum(aqm.kron(a, b) for a, b in zip((sx, sy, sz), (sx, sy, sz)))
fv = [aqm.kron(a, np.eye(2)) + aqm.kron(np.eye(2), a) for a in (sx, sy, sz)]
f2 = np.real(np.linalg.eigvalsh(sum(a @ a for a in fv)))
w = np.linalg.eigvalsh(si)
print("eigenvalues of S.I (hbar^2):", " ".join(f"{x:+.4f}" for x in w))
print("eigenvalues of F^2 (hbar^2):", " ".join(f"{x:+.4f}" for x in f2))
CHECK(np.allclose(w, [-0.75, 0.25, 0.25, 0.25]), "S.I = (F(F+1) - 3/2)/2: -3/4 (F=0), +1/4 (F=1)")
CHECK(np.allclose(f2, [0, 2, 2, 2]), "F = 0 singlet, F = 1 triplet")
CHECK_CLOSE(w[1] - w[0], 1.0, 1e-12, "F = 1 - F = 0 gap of S.I is 1")

example("9.24", "The 21 cm line from g_p and alpha")
f_bare = aqm.hydrogen_hyperfine_frequency(1, reduced_mass=False, anomaly=False) / 1e6
f_red = aqm.hydrogen_hyperfine_frequency(1, reduced_mass=True, anomaly=False) / 1e6
f_full = aqm.hydrogen_hyperfine_frequency(1) / 1e6
print(f"bare (4/3) g_p (m_e/m_p) alpha^4 mc^2/h = {f_bare:.3f} MHz")
print(f"x (1 + m_e/m_p)^-3                      = {f_red:.3f} MHz")
print(f"x (1 + a_e), a_e = {aqm.A_ELECTRON:.6e}       = {f_full:.3f} MHz")
print(f"measured {F21} MHz: ratio {f_full / F21:.6f};  wavelength {aqm.C_LIGHT / (f_full * 1e6) * 100:.3f} cm"
      f" (measured {aqm.C_LIGHT / (F21 * 1e6) * 100:.3f} cm)")
print(f"1s Breit factor (3/2) alpha^2 = {1.5 * ALPHA**2 * 1e6:.1f} ppm")
f_si = 4 * codata("vacuum mag. permeability") / (3 * math.pi * aqm.A0**3) * codata("Bohr magneton") \
    * aqm.G_PROTON * codata("nuclear magneton") / aqm.H_PLANCK / 1e6
CHECK_CLOSE(f_bare, f_si, 1e-6, "bare formula vs (2 mu0/3) g_e mu_B g_p mu_N |psi(0)|^2 in SI")
CHECK_CLOSE(f_red / f_bare, (1 + aqm.M_E / aqm.M_P) ** -3, 1e-12, "reduced-mass factor")
CHECK_CLOSE(f_full / F21, 1.0, 1e-4, "within 100 ppm of the measured line")
CHECK_CLOSE((f_full / F21 - 1) * 1e6, 56.1, 0.01, "56 ppm above")

example("9.25", "The degeneracy Dirac could not break")
e2s = dirac(2, 0.5)
lamb_ev = LAMB_2S * 1e6 * aqm.H_PLANCK / aqm.EV
print(f"Dirac: E(2s1/2) = E(2p1/2) = mc^2 {e2s:+.7f} eV (depends on n and j only)")
print(f"measured 2s1/2 - 2p1/2 = {LAMB_2S} MHz = {lamb_ev * UEV:.4f} micro-eV")
print(f"ratio to the 2p fine-structure splitting: {LAMB_2S / (split * MHZ):.4f}")
CHECK(abs(e2s - aqm.fine_structure_energy(2, 0.5)) < ALPHA**6 * MC2, "Dirac = j-only formula up to alpha^6")
CHECK_CLOSE(lamb_ev * UEV, 4.375, 2e-3, "Lamb shift 4.375 micro-eV")

example("9.26", "Bethe's estimate of the 2S Lamb shift")
blog = 2.811769893
lam_mod = aqm.lamb_shift_s_leading(2, blog) / 1e6
bracket = math.log(ALPHA**-2) - blog + 19 / 30
hand = 4 * ALPHA**5 * MC2 / (3 * math.pi * 8) * bracket * MHZ
print(f"ln(1/alpha^2) = {math.log(ALPHA**-2):.4f}, ln(k0/Ry) = {blog:.4f}, 19/30 = {19 / 30:.4f}; bracket {bracket:.4f}")
print(f"k0 = exp(2.8118) Ry = {math.exp(blog):.3f} Ry = {math.exp(blog) * aqm.RYDBERG_EV:.1f} eV")
print(f"4 alpha^5 mc^2/(3 pi n^3) = {4 * ALPHA**5 * MC2 / (3 * math.pi * 8) * MHZ:.3f} MHz;  shift {lam_mod:.1f} MHz")
print(f"measured {LAMB_2S} MHz: estimate is {(lam_mod / LAMB_2S - 1) * 100:+.1f}%")
CHECK_CLOSE(lam_mod, hand, 1e-9, "lamb_shift_s_leading vs hand formula")
CHECK_CLOSE(lam_mod, 1039.3, 1e-4, "1039.3 MHz")
CHECK_CLOSE(19 / 30, 5 / 6 - 1 / 5, 1e-15, "19/30 = 5/6 - 1/5")

# ============================================================================
#  Exercise answers
# ============================================================================
print("\n--- Exercise answers")
# ex9.1: (Z alpha)^2 for Z = 1, 26, 92
for z in (1, 26, 92):
    print(f"ex9.1: Z = {z}: (Z alpha)^2 = {(z * ALPHA) ** 2:.4g}")
CHECK_CLOSE((92 * ALPHA) ** 2, 0.4507, 1e-3, "ex9.1 uranium (Z alpha)^2")
# ex9.2: v/c = 1/2 at Z = 1/(2 alpha)
print(f"ex9.2: Z = 1/(2 alpha) = {1 / (2 * ALPHA):.2f}")
CHECK_CLOSE(1 / (2 * ALPHA), 68.52, 1e-4, "ex9.2 Z for v/c = 1/2")
# ex9.4: 1s pieces
rel1, so1, dar1 = aqm.fine_structure_terms(1, 0, 0.5)
print(f"ex9.4: 1s rel {rel1 * UEV:.4f}, Darwin {dar1 * UEV:.4f}, total {(rel1 + dar1) * UEV:.4f} micro-eV;"
      f" -alpha^4 mc^2/8 = {-fine / 8 * UEV:.4f}")
CHECK_CLOSE(rel1, -5 / 8 * fine, 1e-12, "ex9.4 rel = -(5/8) alpha^4 mc^2")
CHECK_CLOSE(dar1, fine / 2, 1e-12, "ex9.4 Darwin = alpha^4 mc^2/2")
CHECK_CLOSE((rel1 + dar1) * UEV, -181.1, 1e-3, "ex9.4 total -181.1 micro-eV")
# ex9.5: n = 3 intervals
f31 = (aqm.fine_structure_energy(3, 1.5) - aqm.fine_structure_energy(3, 0.5)) * GHZ
f32 = (aqm.fine_structure_energy(3, 2.5) - aqm.fine_structure_energy(3, 1.5)) * GHZ
print(f"ex9.5: n = 3: {f31:.4f} GHz (j = 1/2 - 3/2), {f32:.4f} GHz (3/2 - 5/2), ratio {f31 / f32:.4f}")
CHECK_CLOSE(f31, ALPHA**2 * aqm.RYDBERG_EV / 54 * GHZ, 1e-9, "ex9.5 alpha^2 Ry/54")
CHECK_CLOSE(f32, ALPHA**2 * aqm.RYDBERG_EV / 162 * GHZ, 1e-9, "ex9.5 alpha^2 Ry/162")
CHECK_CLOSE(f31 / f32, 3.0, 1e-9, "ex9.5 ratio 3")
# ex9.6: the sum depends on j only, every level with n <= 5
ok = True
for n in range(1, 6):
    for l in range(n):
        for j in ([0.5] if l == 0 else [l - 0.5, l + 0.5]):
            tot = sum(aqm.fine_structure_terms(n, l, j))
            ok &= abs(tot - (aqm.RYDBERG_EV / n**2) ** 2 / (2 * MC2) * (3 - 4 * n / (j + 0.5))) < 1e-15
CHECK(ok, "ex9.6 sum depends on j only, n = 1..5")
# ex9.7: g_J and the 0.1 T shift
gs = [aqm.lande_g_factor(j, l, 0.5) for l, j in ((0, 0.5), (1, 0.5), (1, 1.5))]
sh = aqm.zeeman_weak_field_shift(1, 0.5, 1.5, 1.5, 0.1) * GHZ
print("ex9.7: g_J =", " ".join(f"{g:.6f}" for g in gs), f"; 2p3/2 m=3/2 at 0.1 T: {sh:.4f} GHz")
CHECK(np.allclose(gs, [2, 2 / 3, 4 / 3]), "ex9.7 g_J")
CHECK_CLOSE(sh, 2 * codata("Bohr magneton") * 0.1 / aqm.H_PLANCK / 1e9, 1e-9, "ex9.7 2 mu_B B/h")
# ex9.8: normal Zeeman triplet spacing at 1 T
print(f"ex9.8: normal Zeeman spacing at 1 T: {mub_ghz:.4f} GHz")
# ex9.9: sodium B*
b_na = 17.196 / CM1 / aqm.MU_B_EV_PER_T
print(f"ex9.9: Na 3p splitting 17.196 cm^-1 = {17.196 / CM1 * 1e3:.3f} meV -> B* = {b_na:.1f} T")
CHECK_CLOSE(b_na, 17.196 * 100 * aqm.H_PLANCK * aqm.C_LIGHT / codata("Bohr magneton"), 1e-9, "ex9.9 SI")
# ex9.10: the two m_l + 2 m_s = 0 levels at x = 10 and 100
for x in (10.0, 100.0):
    lev = aqm.zeeman_levels(x * xi / aqm.MU_B_EV_PER_T, xi) / xi
    mid = lev[2:4]
    print(f"ex9.10: x = {x:.0f}: middle levels {mid[0]:+.4f}, {mid[1]:+.4f} xi; gap {mid[1] - mid[0]:.4f} (1/x = {1 / x:.4f})")
    CHECK_CLOSE(mid[1] - mid[0], 1 / x, 0.02, "ex9.10 gap ~ xi/x at second order")
# ex9.11: m_j = 1/2 block at B*
x = 1.5
closed = sorted((x - 0.5) / 2 + s * math.sqrt(((x + 0.5) / 2) ** 2 + 0.5) for s in (1, -1))
hb = aqm.zeeman_hamiltonian(b_star, xi)
sub = np.isclose(mj, 0.5)
block = np.linalg.eigvalsh(hb[np.ix_(sub, sub)]) / xi
print(f"ex9.11: m_j = 1/2 at B*: {block[1]:.6f} xi, {block[0]:.6f} xi")
CHECK(np.allclose(block, closed, atol=1e-12), "ex9.11 block = 1/2 +- sqrt(3/2)")
CHECK_CLOSE(block[1], 0.5 + math.sqrt(1.5), 1e-12, "ex9.11 1.724745")
# ex9.12: m_j = -1/2 block
sub = np.isclose(mj, -0.5)
block = np.linalg.eigvalsh(hb[np.ix_(sub, sub)]) / xi
closed_m = sorted((-x - 0.5) / 2 + s * math.sqrt(((-x + 0.5) / 2) ** 2 + 0.5) for s in (1, -1))
print(f"ex9.12: m_j = -1/2 at B*: {block[1]:.6f} xi, {block[0]:.6f} xi")
CHECK(np.allclose(block, closed_m, atol=1e-12), "ex9.12 closed form with x -> -x")
# ex9.13: Unsold bound
print(f"ex9.13: Unsold 2<z^2>/(E_2 - E_1) = {2 * 1.0 / 0.375:.4f} >= 4.5 >= 2p-only {a2p:.4f}")
CHECK_CLOSE(radial_mean(1, 0, lambda r: r**2) / 3, 1.0, 1e-10, "ex9.13 <z^2>_1s = 1")
# ex9.14: Stark shift size in SI
eps0 = sc.epsilon_0
alpha_si = 4 * math.pi * eps0 * 4.5 * aqm.A0**3
vol = 4.5 * (aqm.A0 * 1e10) ** 3
f_au = codata("atomic unit of electric field")
print(f"ex9.14: alpha_d = 4 pi eps0 x 4.5 a0^3 = {alpha_si:.4e} C m^2/V  (volume {vol:.4f} A^3)")
print(f"ex9.14: atomic unit of field E_h/(e a0) = {f_au:.4e} V/m")
for field in (1e6, 1e8):
    shift_au = -0.5 * 4.5 * (field / f_au) ** 2 * aqm.HARTREE_EV * aqm.EV / aqm.H_PLANCK
    shift_si = -0.5 * alpha_si * field**2 / aqm.H_PLANCK
    print(f"ex9.14: field {field:.0e} V/m: 1s shift -alpha_d F^2/2 = {shift_si:.4e} Hz")
    CHECK_CLOSE(shift_au / shift_si, 1.0, 1e-8, "atomic units vs SI")
    frac = abs(shift_si) * aqm.H_PLANCK / aqm.EV / (aqm.HARTREE_EV / 2)
    print(f"ex9.14: field {field:.0e} V/m: shift / 13.6 eV binding = {frac:.2e}")
    if field == 1e6:
        CHECK(1.5e-11 < frac < 2.5e-11, "ex9.14 about two parts in 1e11 at 1e6 V/m")
    else:
        CHECK(frac < 1e-6, "ex9.14 less than a part in 1e6 at 1e8 V/m")

# 9.3.2 text: 2p3/2 above 2s1/2
print(f"2p3/2 - 2s1/2 = {dfs - LAMB_2S:.1f} MHz (2p3/2 - 2p1/2 = {dfs:.1f} MHz)")
CHECK_CLOSE((dfs - LAMB_2S) / 1000, 9.9, 0.05, "2p3/2 lies 9.9 GHz above 2s1/2")

# ex9.17: 2s hyperfine
f2s = F21 / 8
print(f"ex9.17: 2s hyperfine {f2s:.3f} MHz; measured 177.557 MHz; residual {(177.556834 / f2s - 1) * 1e6:.1f} ppm;"
      f" (5/8) alpha^2 = {5 / 8 * ALPHA**2 * 1e6:.1f} ppm")
CHECK_CLOSE((177.556834 / f2s - 1) * 1e6, 5 / 8 * ALPHA**2 * 1e6, 2.0, "ex9.17 Breit")
# ex9.18: Einstein A of the 21 cm line (magnetic dipole, |<F=0|mu_z|F=1,0>| = mu_B)
omega = 2 * math.pi * F21 * 1e6
a_m1 = codata("vacuum mag. permeability") * omega**3 * codata("Bohr magneton") ** 2 / (3 * math.pi * aqm.HBAR * aqm.C_LIGHT**3)
a_mod = aqm.spontaneous_emission_rate(omega, codata("Bohr magneton") / (aqm.E_CHARGE * aqm.C_LIGHT))
years = 1 / a_m1 / (365.25 * 86400)
print(f"ex9.18: A = {a_m1:.4e} s^-1; lifetime {years / 1e6:.1f} million years")
CHECK_CLOSE(a_m1 / a_mod, 1.0, 1e-9, "ex9.18 M1 formula = E1 formula with d = mu/c")
# ex9.19: muonium
g_mu = abs(codata("muon g factor"))
r_mu = 1 / codata("muon-electron mass ratio")
f_mu = 4 / 3 * g_mu * r_mu * ALPHA**4 * MC2 / (1 + r_mu) ** 3 * (1 + aqm.A_ELECTRON) * MHZ
print(f"ex9.19: muonium: g_mu = {g_mu:.7f}, m_e/m_mu = 1/{1 / r_mu:.4f}: {f_mu:.1f} MHz (measured 4463.3 MHz)")
CHECK_CLOSE(f_mu / 4463.302, 1.0, 3e-4, "ex9.19 muonium within 300 ppm")
print(f"ex9.19: {(f_mu / 4463.302 - 1) * 1e6:.0f} ppm high")
# ex9.20: 1S Lamb shift
l1s = aqm.lamb_shift_s_leading(1, 2.984128556) / 1e6
print(f"ex9.20: 1S bracket {math.log(ALPHA**-2) - 2.984128556 + 19 / 30:.4f}; leading-order 1S shift {l1s:.0f} MHz; ratio to 2S estimate {l1s / lam_mod:.3f}")
CHECK_CLOSE(l1s / lam_mod, 8 * (math.log(ALPHA**-2) - 2.984128556 + 19 / 30) / bracket, 1e-12, "ex9.20 ratio")

sys.exit(book_finish(9))
