"""ch04.py - the worked examples of Chapter 4, Square Wells and Bound States.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form, a second method or a known constant.
Units: hbar = m = 1 model units unless a line says SI or eV.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qm
from scipy import constants as sc
from scipy import optimize

A, V0 = 1.0, 32.0                       # the chapter's standard finite well
Z0 = 8.0                                # its strength a sqrt(2 m V0)/hbar


# --- helpers -------------------------------------------------------------------
def trapz(y, x):
    """Trapezoid rule on a uniform or non-uniform grid."""
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


def box_state(n, x, length=1.0):
    """Infinite-well eigenfunction sqrt(2/L) sin(n pi x/L) on [0, L]."""
    return math.sqrt(2 / length) * np.sin(n * np.pi * x / length)


def sign_changes(v, tol=1e-10):
    v = v[np.abs(v) > tol * np.max(np.abs(v))]
    return int(np.sum(np.sign(v[1:]) != np.sign(v[:-1])))


def well_state_parts(i, e, a=A, v0=V0):
    """For level i (even i: even state, odd i: odd state) of the finite well with
    energy e: k, kappa, the inside and outside integrals of the unnormalized
    psi (cos kx or sin kx inside, continued as an exponential), and psi(a)^2."""
    k = math.sqrt(2 * (e + v0))
    kap = math.sqrt(-2 * e)
    s2 = math.sin(2 * k * a) / (2 * k)
    if i % 2 == 0:
        inside, edge = a + s2, math.cos(k * a) ** 2
    else:
        inside, edge = a - s2, math.sin(k * a) ** 2
    outside = edge / kap                 # 2 * int_a^inf edge e^{-2 kappa (x - a)} dx
    return k, kap, inside, outside, edge


def richardson_fd(a, v0, length, k, h1=0.01):
    """(4 E(h/2) - E(h))/3 for the lowest k FD levels in a box of the given length."""
    e1, _ = qm.finite_well_fd_energies(a, v0, length, int(round(length / h1)) - 1, k=k)
    e2, _ = qm.finite_well_fd_energies(a, v0, length, int(round(length / (h1 / 2))) - 1, k=k)
    return (4 * e2 - e1) / 3


E_ROOT = qm.finite_well_energies(A, V0)                 # the six levels, root finding
EV, ME, HBAR, HP, C = qm.EV, qm.M_E, qm.HBAR, qm.H_PLANCK, qm.C_LIGHT
KT300 = sc.k * 300 / EV                                 # k_B T at 300 K in eV


# =============================================================================
# 4.1 The infinite square well
# =============================================================================
example("4.1", "The box spectrum in model units")
n = np.arange(1, 6)
en = qm.infinite_well_energy(n, 1.0)
print("L = 1, hbar = m = 1:  E_n = n^2 pi^2/2")
for k, e in zip(n, en):
    print(f"  n = {k}:  E_n = {e:9.5f}   E_n/E_1 = {e / en[0]:5.2f}")
print(f"  gaps E_(n+1) - E_n: {', '.join(f'{d:.4f}' for d in np.diff(en))}")
CHECK_CLOSE(en[0], math.pi**2 / 2, 1e-12, "E_1 = pi^2/2")
CHECK(np.allclose(en / en[0], n**2, atol=1e-12), "E_n/E_1 = n^2")
CHECK(np.allclose(np.diff(en), (2 * n[:-1] + 1) * math.pi**2 / 2), "gap = (2n+1) pi^2/2")

example("4.2", "Orthonormal sines and their nodes")
xq = np.linspace(0, 1, 20001)
S = np.array([[trapz(box_state(m, xq) * box_state(k, xq), xq) for k in range(1, 5)] for m in range(1, 5)])
print(f"overlaps int psi_m psi_n dx, m, n = 1..4 (trapezoid rule, 20001 points): max |S - I| = {np.max(np.abs(S - np.eye(4))):.1e}")
xg, hg = qm.grid(199, 1.0, centered=False)
wg, vg = qm.eigenstates(qm.fd_hamiltonian(np.zeros_like(xg), hg), k=4, h=hg)
nodes = [sign_changes(vg[:, j]) for j in range(4)]
ovl = [abs(np.sum(vg[:, j] * box_state(j + 1, xg)) * hg) for j in range(4)]
print("grid eigenvectors (n = 199 points): nodes " + ", ".join(map(str, nodes))
      + "; |overlap with sqrt(2) sin(n pi x)| = " + ", ".join(f"{o:.6f}" for o in ovl))
CHECK(np.max(np.abs(S - np.eye(4))) < 1e-6, "sines are orthonormal")
CHECK(nodes == [0, 1, 2, 3], "state n has n - 1 nodes")
CHECK(np.allclose(ovl, 1.0, atol=1e-9), "grid eigenvectors are the sampled sines")

example("4.3", "The ground state against the uncertainty bound")
p1 = box_state(1, xq)
mx = trapz(xq * p1**2, xq)
dx = math.sqrt(trapz(xq**2 * p1**2, xq) - mx**2)
dp = math.sqrt(trapz(np.gradient(p1, xq) ** 2, xq))   # <p^2> = int |psi'|^2 (hbar = 1)
e_bound = 1 / (8 * dx**2)
print(f"L = 1: <x> = {mx:.5f}, Delta x = {dx:.5f}, Delta p = {dp:.5f} (pi = {math.pi:.5f})")
print(f"  Delta x Delta p = {dx * dp:.4f} hbar  (bound 0.5; excess {100 * (dx * dp / 0.5 - 1):.1f}%)")
print(f"  E_1 = {math.pi**2 / 2:.4f};  uncertainty floor hbar^2/(8 m Delta x^2) = {e_bound:.4f};"
      f"  ratio {math.pi**2 / 2 / e_bound:.4f}")
CHECK_CLOSE(dx, math.sqrt(1 / 12 - 1 / (2 * math.pi**2)), 1e-6, "Delta x = L sqrt(1/12 - 1/(2 pi^2))")
CHECK_CLOSE(dp, math.pi, 1e-5, "Delta p = pi hbar/L")
CHECK_CLOSE(dx * dp, math.sqrt(math.pi**2 / 12 - 0.5), 1e-5, "product = sqrt(pi^2/12 - 1/2)")
CHECK_CLOSE(math.pi**2 / 2 / e_bound, (dx * dp / 0.5) ** 2, 1e-5, "E_1/floor = (product/(1/2))^2")

example("4.4", "An electron in a 1 nm box")
# independent: (hbar c)^2/(m c^2) from CODATA eV-unit constants (MeV fm = eV nm)
hbarc_ev_nm = sc.physical_constants["reduced Planck constant times c in MeV fm"][0]
mc2_ev = sc.physical_constants["electron mass energy equivalent in MeV"][0] * 1e6
e1_ev = float(qm.infinite_well_energy(1, 1e-9, mass=ME, hbar=HBAR)) / EV
unit = HBAR**2 / (ME * 1e-18) / EV
print(f"energy unit hbar^2/(m L^2) = {unit:.5f} eV")
print(f"E_1 = (pi^2/2) x unit = {e1_ev:.5f} eV;  h^2/(8 m L^2) = {HP**2 / (8 * ME * 1e-18) / EV:.5f} eV")
print(f"E_2 = {4 * e1_ev:.5f} eV, E_3 = {9 * e1_ev:.5f} eV")
print(f"check: (hbar c)^2/(m c^2) with hbar c = {hbarc_ev_nm:.3f} eV nm, m c^2 = {mc2_ev:.0f} eV:"
      f" {hbarc_ev_nm**2 / mc2_ev:.5f} eV nm^2")
e1p = float(qm.infinite_well_energy(1, 1e-9, mass=qm.M_P, hbar=HBAR)) / EV
print(f"a proton in the same box: E_1 = {e1p:.4e} eV (m_p/m_e = {qm.M_P / ME:.2f})")
CHECK_CLOSE(e1_ev, HP**2 / (8 * ME * 1e-18) / EV, 1e-12, "E_1 vs h^2/(8 m L^2)")
CHECK_CLOSE(e1_ev, math.pi**2 / 2 * unit, 1e-12, "E_1 = (pi^2/2) hbar^2/(m L^2)")
CHECK_CLOSE(unit, hbarc_ev_nm**2 / mc2_ev, 1e-9, "unit = (hbar c)^2/(m c^2 L^2)")
CHECK_CLOSE(e1p, e1_ev * ME / qm.M_P, 1e-12, "proton E_1 = electron E_1 x m_e/m_p")

example("4.5", "Absorption wavelengths and the thermal limit")
print("   L [nm]    E_1 [eV]    E_2 - E_1 [eV]   lambda(1 -> 2) [nm]")
for L in (0.5, 0.7, 2.0):
    e1L = float(qm.infinite_well_energy(1, L * 1e-9, mass=ME, hbar=HBAR)) / EV
    lam = HP * C / (3 * e1L * EV) * 1e9
    print(f"   {L:5.2f}    {e1L:8.5f}     {3 * e1L:8.5f}          {lam:7.1f}")
    CHECK_CLOSE(lam, 8 * ME * C * (L * 1e-9) ** 2 / (3 * HP) * 1e9, 1e-9, "lambda = 8 m c L^2/(3 h)")
    CHECK_CLOSE(e1L, e1_ev / L**2, 1e-12, "E_1 scales as 1/L^2")
l_star = math.sqrt(3 * e1_ev / KT300)
print(f"k_B T at 300 K = {KT300:.6f} eV; E_2 - E_1 = k_B T at L = {l_star:.2f} nm")
CHECK_CLOSE(3 * float(qm.infinite_well_energy(1, l_star * 1e-9, mass=ME, hbar=HBAR)) / EV, KT300, 1e-9,
            "E_2 - E_1 = kT at L*")
CHECK_CLOSE(KT300, 0.025852, 1e-5, "kT(300 K) = 25.85 meV")

# =============================================================================
# 4.2 The finite square well
# =============================================================================
example("4.6", "Wavenumbers and decay lengths")
print(f"a = 1, V0 = 32: level   E           k = sqrt(2(E+V0))   kappa = sqrt(-2E)   1/kappa")
for i in (0, 5):
    k, kap, *_ = well_state_parts(i, E_ROOT[i])
    print(f"               {i}    {E_ROOT[i]:11.6f}      {k:8.5f}            {kap:8.5f}         {1 / kap:.4f}")
    CHECK_CLOSE(k**2 + kap**2, 2 * V0, 1e-9, "k^2 + kappa^2 = 2 V0")
k0, kap0, *_ = well_state_parts(0, E_ROOT[0])
print(f"level 0: wavelength inside 2 pi/k = {2 * math.pi / k0:.4f}; one quarter wave {math.pi / (2 * k0):.4f} vs a = 1")
CHECK_CLOSE(1 / kap0, 0.127, 5e-4, "ground-state decay length 0.127")
CHECK(math.pi / (2 * k0) > A, "ground state: less than a quarter wave fits in [0, a]")

example("4.7", "Logarithmic derivatives at the edge")
print("level  parity  psi'/psi inside at x = a    -kappa (outside)    difference")
for i, e in enumerate(E_ROOT):
    k, kap, *_ = well_state_parts(i, e)
    inside = -k * math.tan(k * A) if i % 2 == 0 else k / math.tan(k * A)
    print(f"  {i}     {'even' if i % 2 == 0 else 'odd '}      {inside:12.8f}           {-kap:12.8f}      {inside + kap:+.1e}")
    CHECK(abs(inside + kap) < 1e-9, "level %d: log derivative matches", i)

example("4.8", "How much of each state lies outside")
xs, hs = qm.grid(999, 10.0)
ws, vs = qm.eigenstates(qm.fd_hamiltonian(qm.finite_well_potential(xs, A, V0), hs), k=6, h=hs)
on_edge = np.isclose(np.abs(xs), A)
print("level   P(|x| > a) closed form   FD eigenvector (h = 0.01, L = 10)")
for i in (0, 1, 4, 5):
    _, _, inside, outside, _ = well_state_parts(i, E_ROOT[i])
    p_out = outside / (inside + outside)
    p_fd = np.sum(vs[~on_edge & (np.abs(xs) > A), i] ** 2) * hs + 0.5 * np.sum(vs[on_edge, i] ** 2) * hs
    print(f"  {i}          {p_out:.5f}                  {p_fd:.5f}")
    CHECK(abs(p_out - p_fd) < (2e-4 if i < 5 else 1e-2), "level %d: P_out closed form vs grid", i)
    if i == 0:
        CHECK_CLOSE(p_out, 0.0034275, 1e-6, "ground state: 0.34% outside")

example("4.9", "Three wells with z0 = 8")
e_a2 = qm.finite_well_energies(2.0, 8.0)
z0_si = qm.finite_well_z0(0.5e-9, 1.0, mass=ME, hbar=HBAR)        # z0 of a 1 J deep well; z0 grows as sqrt(V0)
v0_si = (Z0 / z0_si) ** 2                                         # depth (J) giving z0 = 8 at a = 0.5 nm
e_si = qm.finite_well_energies(0.5e-9, v0_si, mass=ME, hbar=HBAR) / EV
unit_a = HBAR**2 / (ME * (0.5e-9) ** 2) / EV
print(f"(a, V0) = (1, 32): z0 = {qm.finite_well_z0(1.0, 32.0):g}; (2, 8): z0 = {qm.finite_well_z0(2.0, 8.0):g};"
      f" electron, a = 0.5 nm: z0 = 8 needs V0 = {v0_si / EV:.4f} eV")
print("  E/V0 for each:  " + "  ".join(f"{x:.6f}" for x in E_ROOT / V0))
print("                  " + "  ".join(f"{x:.6f}" for x in e_a2 / 8.0))
print("                  " + "  ".join(f"{x:.6f}" for x in e_si / (v0_si / EV)))
print(f"  electron levels [eV]: " + ", ".join(f"{x:.4f}" for x in e_si))
CHECK(len(e_a2) == len(e_si) == 6, "all three wells have six levels")
CHECK(np.allclose(e_a2 / 8.0, E_ROOT / V0, atol=1e-10), "(2, 8) has the same E/V0 as (1, 32)")
CHECK(np.allclose(e_si / (v0_si / EV), E_ROOT / V0, atol=1e-9), "electron well has the same E/V0")
CHECK_CLOSE(v0_si / EV, 32 * unit_a, 1e-9, "V0 = z0^2 hbar^2/(2 m a^2) = 32 hbar^2/(m a^2)")

example("4.10", "The six roots on their branches")
zr = np.sqrt(2 * (E_ROOT + V0)) * A
print("branch  interval [k pi/2, (k+1) pi/2]   parity   z_k          E_k            residual")
for kb, zk in enumerate(zr):
    lhs = zk * math.tan(zk) if kb % 2 == 0 else -zk / math.tan(zk)
    res = lhs - math.sqrt(Z0**2 - zk**2)
    print(f"  {kb}     [{kb * math.pi / 2:6.4f}, {(kb + 1) * math.pi / 2:6.4f}]"
          f"              {'even' if kb % 2 == 0 else 'odd '}    {zk:.8f}   {E_ROOT[kb]:12.8f}   {res:+.1e}")
    CHECK(kb * math.pi / 2 < zk < (kb + 1) * math.pi / 2, "root %d lies on branch %d", kb, kb)
    CHECK(abs(res) < 1e-9, "root %d satisfies its equation", kb)
CHECK(5 * math.pi / 2 < Z0 < 3 * math.pi, "z0 = 8 lies in (5 pi/2, 3 pi): the sixth branch is cut off")

example("4.11", "The staircase ceil(2 z0/pi)")
print("   z0      2 z0/pi    ceil    roots found")
for z0v in (0.05, 1.5, 1.6, 3.1, 3.2, 8.0, 12.0):
    cnt = len(qm.finite_well_energies(z0v, 0.5))      # a = z0, V0 = 1/2 gives z0 = a
    print(f"  {z0v:5.2f}    {2 * z0v / math.pi:6.3f}      {qm.finite_well_bound_count(z0v):2d}        {cnt:2d}")
    CHECK(cnt == math.ceil(2 * z0v / math.pi), "count at z0 = %g", z0v)
CHECK(len(qm.finite_well_energies(0.05, 0.5)) == 1, "a very weak well still binds once")

example("4.12", "A second root finder on the phase form")
zb = []
for kb in range(qm.finite_well_bound_count(Z0)):
    j = kb // 2
    if kb % 2 == 0:      # tan z = q/z  ->  z = j pi + arctan(q/z)
        g = lambda z, j=j: (z - j * math.pi) - math.atan(math.sqrt(Z0**2 - z**2) / z)
    else:                # cot z = -q/z ->  z = (j + 1) pi - arctan(z/q)
        g = lambda z, j=j: (z - (j + 1) * math.pi) + math.atan2(z, math.sqrt(max(Z0**2 - z**2, 0.0)))
    lo, hi = kb * math.pi / 2 + 1e-12, min((kb + 1) * math.pi / 2, Z0) - 1e-12
    zb.append(optimize.bisect(g, lo, hi, xtol=1e-14))
eb = np.array(zb) ** 2 / 2 - V0
print("level   brentq (finite_well_energies)   bisection on the phase form   difference")
for i in range(6):
    print(f"  {i}         {E_ROOT[i]:13.8f}               {eb[i]:13.8f}           {E_ROOT[i] - eb[i]:+.1e}")
CHECK(np.max(np.abs(eb - E_ROOT)) < 1e-10, "two root finders agree to 1e-10")

example("4.13", "Effective width of a leaky well")
nn = np.arange(1, 7)
e_inf = qm.infinite_well_energy(nn, 2 * A)
e_eff = e_inf / (1 + 1 / Z0) ** 2
print("level   E + V0      infinite well n^2 pi^2/8    width 2(a + 1/sqrt(2 V0))    ratio")
for i in range(6):
    print(f"  {i}    {E_ROOT[i] + V0:9.5f}       {e_inf[i]:9.5f}                {e_eff[i]:9.5f}            "
          f"{(E_ROOT[i] + V0) / e_eff[i]:.4f}")
CHECK(bool(np.all(E_ROOT + V0 < e_inf)), "every level lies below the infinite well of width 2a")
CHECK(abs((E_ROOT[0] + V0) / e_eff[0] - 1) < 2e-3, "effective width: ground state to 0.2%")
CHECK(abs((E_ROOT[5] + V0) / e_eff[5] - 1) < 0.1, "effective width: top level to 10%")
CHECK(round(100 * (1 - (E_ROOT[0] + V0) / e_inf[0])) == 21 and round(100 * (1 - (E_ROOT[5] + V0) / e_inf[5])) == 29,
      "ground state 21%, top state 29% below the infinite well")

# =============================================================================
# 4.3 The delta-function well
# =============================================================================
example("4.14", "The kink of e^(-kappa |x|)")
alpha = 1.0
e_d = qm.delta_well_energy(alpha)
kap_d = math.sqrt(-2 * e_d)
dd = 1e-6
slope_r = (math.exp(-kap_d * 2 * dd) - math.exp(-kap_d * dd)) / dd       # one-sided, x > 0
slope_l = (math.exp(-kap_d * dd) - math.exp(-kap_d * 2 * dd)) / dd       # one-sided, x < 0
print(f"alpha = 1: E = -m alpha^2/(2 hbar^2) = {e_d:g}, kappa = {kap_d:g}")
print(f"  psi'(0+) = {slope_r:.5f}, psi'(0-) = {slope_l:.5f}, jump {slope_r - slope_l:.5f};"
      f" -2 m alpha psi(0)/hbar^2 = {-2 * alpha:.5f}")
CHECK_CLOSE(e_d, -0.5, 1e-15, "E = -1/2 for alpha = 1")
CHECK_CLOSE(slope_r - slope_l, -2 * alpha, 1e-5, "derivative jump = -2 m alpha psi(0)/hbar^2")
CHECK_CLOSE(qm.delta_well_energy(0.5, mass=2.0), -2.0 * 0.25 / 2, 1e-15, "E scales as m alpha^2")

example("4.15", "Shrinking a well at fixed area")
print("   a          V0 = alpha/(2a)     z0       bound states   lowest E")
for aw in (10.0, 3.0, 1.0, 0.1, 1e-3, 1e-6):
    ew = qm.finite_well_energies(aw, alpha / (2 * aw))
    z0w = qm.finite_well_z0(aw, alpha / (2 * aw))
    print(f"  {aw:7g}    {alpha / (2 * aw):11.4e}       {z0w:7.4f}        {len(ew)}         {ew[0]:.6f}")
    CHECK(len(ew) == math.ceil(2 * math.sqrt(alpha * aw) / math.pi), "count at a = %g", aw)
    CHECK_CLOSE(z0w, math.sqrt(alpha * aw), 1e-12, "z0 = sqrt(alpha a)")
CHECK_CLOSE(qm.finite_well_energies(1e-6, 0.5e6)[0], -0.5, 1e-5, "a = 1e-6: E -> -1/2")
CHECK_CLOSE((qm.finite_well_energies(1e-3, 500.0)[0] + 0.5) / 1e-3, 2 / 3, 0.01, "a = 1e-3: E + 1/2 = (2/3) a")

example("4.16", "kappa a -> z0^2 for shallow wells")
print("   z0      kappa a        z0^2          kappa a / z0^2")
ratios = []
for z0v in (0.5, 0.2, 0.05):
    ew = qm.finite_well_energies(1.0, z0v**2 / 2)
    q = math.sqrt(-2 * ew[0])
    ratios.append(q / z0v**2)
    print(f"  {z0v:4.2f}    {q:.6e}   {z0v**2:.6e}     {q / z0v**2:.6f}")
CHECK(ratios[0] < ratios[1] < ratios[2] < 1, "ratio rises towards 1 as z0 shrinks")
CHECK(abs(1 - ratios[2]) < 2e-3, "z0 = 0.05: kappa a = z0^2 to 0.2%")
CHECK_CLOSE((1 - ratios[1]) / (1 - ratios[2]), (0.2 / 0.05) ** 2, 0.05, "deficit scales as z0^2")

example("4.17", "The lattice delta well")
xd, hd = qm.grid(999, 30.0)
vd = np.zeros_like(xd)
vd[np.argmin(np.abs(xd))] = -alpha / hd
ed, psid = qm.eigenstates(qm.fd_hamiltonian(vd, hd), k=2, h=hd)
e_lat = -(math.sqrt(1 + alpha**2 * hd**2) - 1) / hd**2
e_narrow = qm.finite_well_energies(1e-6, alpha / 2e-6)
print(f"h = {hd:.2f}, V = -alpha/h = {-alpha / hd:.4f} at x = 0 only")
print(f"  FD ground state E = {ed[0]:.8f}; lattice closed form {e_lat:.8f}; continuum {e_d:g}")
print(f"  next eigenvalue {ed[1]:+.5f} (positive: a box state)")
print(f"  finite well a = 1e-6, V0 = alpha/(2a): {len(e_narrow)} bound state, E = {e_narrow[0]:.6f}")
CHECK_CLOSE(ed[0], e_lat, 1e-9, "FD delta well vs -(sqrt(1 + alpha^2 h^2) - 1)/h^2")
CHECK(ed[1] > 0, "only one bound state on the grid")
CHECK(np.min(np.abs(xd)) < 1e-12, "the grid has a point at x = 0")
r_lat = math.sqrt(1 + alpha**2 * hd**2) - alpha * hd
j0 = int(np.argmin(np.abs(xd)))
CHECK_CLOSE(abs(psid[j0 + 5, 0] / psid[j0, 0]), r_lat**5, 1e-9, "psi_j = r^|j| on the lattice")

example("4.18", "Lattice error alpha^4 h^2/8")
print("   h       E(h)            E(h) + 1/2      (E(h) + 1/2)/h^2")
for npts in (149, 299, 599, 999):
    xx, hh = qm.grid(npts, 30.0)
    vv = np.zeros_like(xx)
    vv[np.argmin(np.abs(xx))] = -alpha / hh
    e0 = qm.eigenstates(qm.fd_hamiltonian(vv, hh), k=1)[0][0]
    print(f"  {hh:.2f}    {e0:.8f}    {e0 + 0.5:.6e}    {(e0 + 0.5) / hh**2:.6f}")
    CHECK_CLOSE(e0, -(math.sqrt(1 + alpha**2 * hh**2) - 1) / hh**2, 1e-9, "FD = lattice closed form")
    CHECK_CLOSE((e0 + 0.5) / hh**2, alpha**4 / 8 - alpha**6 * hh**2 / 16, 1.01 * 5 * alpha**8 * hh**4 / 128 + 1e-7,
                "error/h^2 = a^4/8 - a^6 h^2/16 + O(h^4)")

# =============================================================================
# 4.4 Finite differences for bound states
# =============================================================================
example("4.19", "The free box on a grid")
xb, hb = qm.grid(99, 1.0, centered=False)
wb, _ = qm.eigenstates(qm.fd_hamiltonian(np.zeros_like(xb), hb), k=3)
print(f"L = 1, n = 99 interior points, h = {hb:.2f}")
for kk in range(3):
    lat = (1 - math.cos((kk + 1) * math.pi * hb)) / hb**2
    cont = (kk + 1) ** 2 * math.pi**2 / 2
    print(f"  E_{kk + 1}: FD {wb[kk]:.7f}   lattice (1 - cos k pi h)/h^2 {lat:.7f}   exact {cont:.7f}"
          f"   error {wb[kk] - cont:+.3e}")
    CHECK_CLOSE(wb[kk], lat, 1e-10, "FD = lattice closed form")
    CHECK(wb[kk] < cont, "FD level %d lies below the exact one", kk + 1)

example("4.20", "Six negative eigenvalues")
w1, h1 = qm.finite_well_fd_energies(A, V0, 10.0, 499, k=8)
w2, h2 = qm.finite_well_fd_energies(A, V0, 10.0, 999, k=8)
print(f"box L = 10, h = {h2:.2f} (999 points): {int(np.sum(w2 < 0))} negative eigenvalues")
print("level   root finding    FD h = 0.01    FD - root     kinetic      edge         sum")
for i in range(7):
    if i < 6:
        _, kap, inside, outside, edge = well_state_parts(i, E_ROOT[i])
        p_in, p_out, psi_a2 = inside / (inside + outside), outside / (inside + outside), edge / (inside + outside)
        kin = -(h2**2 / 6) * ((E_ROOT[i] + V0) ** 2 * p_in + E_ROOT[i] ** 2 * p_out)   # -(h^2/24) int (psi'')^2
        pot = (h2**2 / 3) * V0 * kap * psi_a2                                          # trapezoid error at the edges
        print(f"  {i}    {E_ROOT[i]:12.8f}   {w2[i]:11.6f}    {w2[i] - E_ROOT[i]:+.2e}   {kin:+.2e}   {pot:+.2e}   {kin + pot:+.2e}")
        if i < 5:
            CHECK(abs((w2[i] - E_ROOT[i]) / (kin + pot) - 1) < 0.01, "level %d: FD error = kinetic + edge to 1%%", i)
        else:
            box5 = 2 * kap * psi_a2 * math.exp(-2 * kap * (5.0 - A))
            CHECK(abs((w2[i] - E_ROOT[i] - kin - pot) / box5 - 1) < 0.1, "level 5: remainder = box shift")
    else:
        print(f"  {i}         --         {w2[i]:+11.6f}    (box state)")
CHECK(int(np.sum(w2 < 0)) == 6 == len(E_ROOT), "FD (L = 10, h = 0.01) has exactly 6 negative eigenvalues")
CHECK(w2[0] > E_ROOT[0] and w2[3] < E_ROOT[3], "FD errors have mixed signs")

example("4.21", "Extrapolating the six levels")
rich = (4 * w2 - w1) / 3
print(" level   root finding    FD h = 0.02    FD h = 0.01    Richardson     Richardson - root")
for i in range(6):
    print(f"   {i}    {E_ROOT[i]:12.8f}   {w1[i]:11.6f}    {w2[i]:11.6f}    {rich[i]:11.6f}     {rich[i] - E_ROOT[i]:+.1e}")
CHECK(np.max(np.abs(rich[:5] - E_ROOT[:5])) < 1e-5, "levels 0-4: Richardson = root finding to 1e-5")
CHECK(abs(rich[5] - E_ROOT[5]) > 1e-3, "level 5: Richardson misses by > 1e-3 (box error)")
CHECK(np.all(np.abs((w1[:5] - E_ROOT[:5]) / (w2[:5] - E_ROOT[:5]) - 4) < 0.1), "levels 0-4: error ratio ~ 4")

example("4.22", "Edge-averaged against naive sampling")
print("   h      error (edge = -V0/2)  ratio    error (naive step)  ratio")
prev_a = prev_n = None
ratios_a, ratios_n = [], []
for npts in (249, 499, 999):
    ea, h = qm.finite_well_fd_energies(A, V0, 10.0, npts, k=1)
    en_, _ = qm.finite_well_fd_energies(A, V0, 10.0, npts, k=1, edge_average=False)
    err_a, err_n = ea[0] - E_ROOT[0], en_[0] - E_ROOT[0]
    ra = f"{prev_a / err_a:6.3f}" if prev_a is not None else "     -"
    rn = f"{prev_n / err_n:6.3f}" if prev_n is not None else "     -"
    if prev_a is not None:
        ratios_a.append(prev_a / err_a)
        ratios_n.append(prev_n / err_n)
    print(f"   {h:.2f}     {err_a:+.4e}        {ra}     {err_n:+.4e}       {rn}")
    prev_a, prev_n = err_a, err_n
print(f"  at h = 0.01 the naive error is {prev_n / prev_a:.1f} times the edge-averaged one")
CHECK_CLOSE(ratios_a[-1], 4.0, 0.05, "edge-averaged: error ratio -> 4 (second order)")
CHECK_CLOSE(ratios_n[-1], 2.0, 0.1, "naive step: error ratio -> 2 (first order)")
CHECK_CLOSE(prev_n / prev_a, 54.6, 0.002, "naive/averaged error at h = 0.01")

example("4.23", "Predicting the first-order error")
da = 1e-5
dEda = (qm.finite_well_energies(A + da, V0)[0] - qm.finite_well_energies(A - da, V0)[0]) / (2 * da)
print(f"dE_0/da = {dEda:.5f} (central difference of finite_well_energies)")
print("   h      naive error    -(dE_0/da) h/2    ratio")
for npts in (249, 499, 999, 1999):
    en_, h = qm.finite_well_fd_energies(A, V0, 10.0, npts, k=1, edge_average=False)
    err = en_[0] - E_ROOT[0]
    pred = -dEda * h / 2
    print(f"  {h:.3f}   {err:.4e}      {pred:.4e}       {err / pred:.4f}")
CHECK_CLOSE(err / pred, 1.0, 0.01, "h = 0.005: naive error = -(dE/da) h/2 to 1%")
# independent value of dE/da: implicit differentiation of z tan z = sqrt(z0^2 - z^2) at fixed V0
z_g = math.sqrt(2 * (E_ROOT[0] + V0))           # a = 1, so z = k
F_z = math.tan(z_g) + z_g / math.cos(z_g) ** 2 + z_g / math.sqrt(Z0**2 - z_g**2)   # dF/dz
F_a = -(Z0 / A) * Z0 / math.sqrt(Z0**2 - z_g**2)                                     # dF/da via z0 = a sqrt(2 V0)
# with z = k a and k fixed by E: dz/da|_E = k; z(a) solves F(z, z0(a)) = 0 -> dz/da = -F_a/F_z
dz_da = -F_a / F_z
# E = z^2/(2 a^2) - V0 -> dE/da = (z dz/da)/a^2 - z^2/a^3
CHECK_CLOSE(dEda, z_g * dz_da / A**2 - z_g**2 / A**3, 1e-6, "dE/da by implicit differentiation")

example("4.24", "A box that is too small")
e_small, _ = qm.finite_well_fd_energies(A, V0, 3.0, 299, k=7)
kap5 = math.sqrt(-2 * E_ROOT[5])
print(f"box L = 3 (h = 0.01): {int(np.sum(e_small < 0))} negative eigenvalues; level 5 at {e_small[5]:+.4f}"
      f" (true {E_ROOT[5]:.4f})")
print(f"  level 0 moves by {e_small[0] - w2[0]:+.2e} from its L = 10 value (decay length {1 / kap0:.3f})")
print(f"box L = 10: level 5 at {w2[5]:+.4f}; its decay length 1/kappa = {1 / kap5:.3f}")
kz = math.sqrt(2 * V0)                                   # k at E = 0
d_cross = -1 / (kz / math.tan(kz * A))                   # odd state: k cot ka = -1/d
L_cross = 2 * (A + d_cross)
e_lo = qm.finite_well_fd_energies(A, V0, 3.6, 359, k=7)[0][5]
e_hi = qm.finite_well_fd_energies(A, V0, 3.8, 379, k=7)[0][5]
print(f"level 5 reaches E = 0 when k cot ka = -1/d: d = {d_cross:.3f}, L = {L_cross:.3f};"
      f" grid: E_5(3.6) = {e_lo:+.4f}, E_5(3.8) = {e_hi:+.4f}")
CHECK(e_lo > 0 > e_hi and 3.6 < L_cross < 3.8, "level 5 crosses zero between L = 3.6 and 3.8")
CHECK(int(np.sum(e_small < 0)) == 5, "L = 3 loses the sixth state")
CHECK(e_small[5] > 0, "L = 3 raises level 5 above zero")
CHECK(0 < e_small[0] - w2[0] < 1e-3, "level 0 barely moves")
CHECK_CLOSE(w2[5], E_ROOT[5], 0.01, "L = 10 level 5 vs root finding (to 0.01)")

example("4.25", "Predicting the wall shift")
ref = richardson_fd(A, V0, 40.0, 6)
print(" L    level   measured shift   2 kappa psi(a)^2 e^(-2 kappa d)   ratio")
for L, i in ((4.0, 4), (5.0, 4), (6.0, 4), (8.0, 5), (10.0, 5), (12.0, 5)):
    rL = richardson_fd(A, V0, L, 6)
    _, kap, inside, outside, edge = well_state_parts(i, E_ROOT[i])
    pred = 2 * kap * edge / (inside + outside) * math.exp(-2 * kap * (L / 2 - A))
    shift = rL[i] - ref[i]
    print(f"{L:4.0f}     {i}      {shift:.4e}          {pred:.4e}                    {shift / pred:.4f}")
    CHECK(abs(shift / pred - 1) < 0.05, "wall-shift formula at L = %g, level %d", L, i)

example("4.26", "Eigenvalues that move with L")
print("   L     level 5      level 6     level 7     L^2 x level 6")
lv = {}
for L in (10.0, 20.0, 40.0):
    eL, _ = qm.finite_well_fd_energies(A, V0, L, int(round(L / 0.01)) - 1, k=8)
    lv[L] = eL
    print(f"  {L:4.0f}   {eL[5]:+.6f}   {eL[6]:+.6f}   {eL[7]:+.6f}    {L**2 * eL[6]:.3f}")
CHECK(abs(lv[20.0][5] - lv[40.0][5]) < 1e-6, "bound level 5 stops moving once the box is large")
CHECK(lv[10.0][6] / lv[20.0][6] > 4 and lv[20.0][6] / lv[40.0][6] > 4, "box states fall at least as 1/L^2")
rr = [lv[10.0][j] / lv[20.0][j] for j in (6, 7)] + [lv[20.0][j] / lv[40.0][j] for j in (6, 7)]
CHECK(4.4 < min(rr) and max(rr) < 5.8, "doubling L divides levels 6, 7 by 4.4 to 5.8")
CHECK(min(lv[L][6] for L in lv) > 0, "levels 6 and up are positive")

# =============================================================================
print("\n--- Exercise answers")
# 4.2: Delta x for psi_n: L sqrt(1/12 - 1/(2 n^2 pi^2))
p2 = box_state(2, xq)
dx2 = math.sqrt(trapz(xq**2 * p2**2, xq) - trapz(xq * p2**2, xq) ** 2)
print(f"Ex 4.2: Delta x for n = 2: {dx2:.5f} L")
CHECK_CLOSE(dx2, math.sqrt(1 / 12 - 1 / (8 * math.pi**2)), 1e-6, "Ex 4.2 Delta x_2")
# 4.3: <x>(t) for (psi_1 + psi_2)/sqrt 2: amplitude 16/(9 pi^2), period 4/(3 pi)
x12 = trapz(box_state(1, xq) * xq * box_state(2, xq), xq)
print(f"Ex 4.3: x_12 = {x12:.6f}, amplitude {abs(x12):.5f} L, period {2 * math.pi / (3 * math.pi**2 / 2):.5f} m L^2/hbar")
CHECK_CLOSE(x12, -16 / (9 * math.pi**2), 1e-7, "Ex 4.3 x_12 = -16 L/(9 pi^2)")
CHECK_CLOSE(2 * math.pi / (3 * math.pi**2 / 2), 4 / (3 * math.pi), 1e-12, "Ex 4.3 period 4/(3 pi)")
# 4.4: 2 -> 1 at L = 1 nm
lam1 = HP * C / (3 * e1_ev * EV) * 1e9
print(f"Ex 4.4: E_2 - E_1 = {3 * e1_ev:.5f} eV, wavelength {lam1:.1f} nm")
CHECK_CLOSE(lam1, 8 * ME * C * 1e-18 / (3 * HP) * 1e9, 1e-9, "Ex 4.4 lambda = 8 m c L^2/(3h)")
CHECK_CLOSE(lam1, 1099.1, 1e-4, "Ex 4.4 1099.1 nm")
# 4.5: electron in a 1 cm box
e1cm = float(qm.infinite_well_energy(1, 1e-2, mass=ME, hbar=HBAR)) / EV
ncm = math.sqrt(KT300 / e1cm)
print(f"Ex 4.5: L = 1 cm: E_1 = {e1cm:.4e} eV; n with E_n = k_B T(300 K): {ncm:.3e}; "
      f"relative gap 2/n = {2 / ncm:.1e}")
CHECK_CLOSE(e1cm, e1_ev * 1e-14, 1e-12, "Ex 4.5 E_1 scales as 1/L^2")
# 4.9: P_out of level 2
_, _, ins2, out2, _ = well_state_parts(2, E_ROOT[2])
print(f"Ex 4.9: level 2: P(|x| > a) = {out2 / (ins2 + out2):.5f}; all levels: "
      + ", ".join(f"{100 * o / (i_ + o):.2g}%" for i_, o in [well_state_parts(j, E_ROOT[j])[2:4] for j in range(6)]))
CHECK(abs(out2 / (ins2 + out2) - (np.sum(vs[~on_edge & (np.abs(xs) > A), 2] ** 2) * hs
                                   + 0.5 * np.sum(vs[on_edge, 2] ** 2) * hs)) < 2e-4, "Ex 4.9 vs grid")
# 4.10: electron, 10 eV deep, 1 nm wide
z0_e = qm.finite_well_z0(0.5e-9, 10 * EV, mass=ME, hbar=HBAR)
n_e = len(qm.finite_well_energies(0.5e-9, 10 * EV, mass=ME, hbar=HBAR))
print(f"Ex 4.10: z0 = {z0_e:.4f}, 2 z0/pi = {2 * z0_e / math.pi:.4f}, {n_e} bound states")
CHECK(n_e == qm.finite_well_bound_count(z0_e) == 6, "Ex 4.10 six states")
CHECK_CLOSE(z0_e, 0.5 * math.sqrt(2 * mc2_ev * 10) / hbarc_ev_nm, 1e-9, "Ex 4.10 z0 via hbar c and m c^2")
# 4.11: depth at which a second state appears, electron, 2a = 1 nm
v_thr = (math.pi / 2) ** 2 * HBAR**2 / (2 * ME * (0.5e-9) ** 2) / EV
print(f"Ex 4.11: z0 = pi/2 at V0 = {v_thr:.5f} eV (= E_1 of a 1 nm infinite well)")
CHECK_CLOSE(v_thr, e1_ev, 1e-12, "Ex 4.11 threshold = pi^2 hbar^2/(2 m (2a)^2)")
CHECK(len(qm.finite_well_energies(0.5e-9, 1.001 * v_thr * EV, mass=ME, hbar=HBAR)) == 2, "Ex 4.11 above: 2")
CHECK(len(qm.finite_well_energies(0.5e-9, 0.999 * v_thr * EV, mass=ME, hbar=HBAR)) == 1, "Ex 4.11 below: 1")
# 4.14: effective-width prediction for V0 = 128 (z0 = 16)
e128 = qm.finite_well_energies(1.0, 128.0)
pred128 = math.pi**2 / 8 / (1 + 1 / 16) ** 2 - 128
rel128 = (pred128 - e128[0]) / (e128[0] + 128)
print(f"Ex 4.14: V0 = 128: effective width predicts {pred128:.4f}; root finding {e128[0]:.4f};"
      f" relative error in E + V0 {rel128:.1e} (z0 = 8: {1 - (E_ROOT[0] + V0) / e_eff[0]:.1e})")
CHECK(abs(pred128 - e128[0]) < 1e-3, "Ex 4.14 effective width to 1e-3")
CHECK(abs(rel128 - 1.7e-4) < 5e-6, "Ex 4.14 relative error 1.7e-4")
# 4.16: weak well at z0 = 0.1
e_weak = qm.finite_well_energies(1.0, 0.005)
print(f"Ex 4.16: z0 = 0.1: E = {e_weak[0]:.5e}; E/(-z0^4/2) = {e_weak[0] / (-0.1**4 / 2):.5f};"
      f" 1 - 4 z0^2/3 = {1 - 4 * 0.01 / 3:.5f}")
CHECK_CLOSE(e_weak[0] / (-0.1**4 / 2), 1 - 4 * 0.01 / 3, 5e-4, "Ex 4.16 weak-well correction")
# 4.17: Delta x Delta p for the delta-well state
xx = np.linspace(0, 40, 400001)                        # half line; psi is even
pd = np.exp(-xx)                                       # kappa = 1, normalized below
pd /= math.sqrt(2 * trapz(pd**2, xx))
dxd = math.sqrt(2 * trapz(xx**2 * pd**2, xx))
dpd = math.sqrt(2 * trapz(np.gradient(pd, xx, edge_order=2) ** 2, xx))
print(f"Ex 4.17: Delta x = {dxd:.5f}/kappa, Delta p = {dpd:.5f} hbar kappa, product {dxd * dpd:.4f} hbar")
CHECK_CLOSE(dxd * dpd, 1 / math.sqrt(2), 1e-4, "Ex 4.17 product = 1/sqrt 2")
# 4.18: electron delta well, alpha = 1 eV nm
hb2m = hbarc_ev_nm**2 / mc2_ev                         # hbar^2/m in eV nm^2
print(f"Ex 4.18: hbar^2/m = {hb2m:.6f} eV nm^2; E = {-1 / (2 * hb2m):.4f} eV; 1/kappa = {hb2m:.4f} nm")
CHECK_CLOSE(-1 / (2 * hb2m), qm.delta_well_energy(1 * EV * 1e-9, mass=ME, hbar=HBAR) / EV, 1e-9,
            "Ex 4.18 E in SI")
# 4.19: lattice ratio r at h = 0.03
print(f"Ex 4.19: h = 0.03: r = sqrt(1 + alpha^2 h^2) - alpha h = {r_lat:.7f}; e^(-kappa h) = {math.exp(-0.03):.7f}")
CHECK_CLOSE(r_lat**2 + 2 * alpha * hd * r_lat - 1, 0.0, 1e-14, "Ex 4.19 r solves r^2 + 2 alpha h r - 1 = 0")
# 4.21: predicted FD error of the free-box E_1
print(f"Ex 4.21: -pi^4 h^2/24 = {-math.pi**4 * hb**2 / 24:.4e}; actual {wb[0] - math.pi**2 / 2:.4e}")
CHECK_CLOSE(wb[0] - math.pi**2 / 2, -math.pi**4 * hb**2 / 24, 1e-7, "Ex 4.21 leading FD error")
# 4.24: Richardson on the naive step
n1, _ = qm.finite_well_fd_energies(A, V0, 10.0, 499, k=1, edge_average=False)
n2, _ = qm.finite_well_fd_energies(A, V0, 10.0, 999, k=1, edge_average=False)
r4, r2 = (4 * n2[0] - n1[0]) / 3 - E_ROOT[0], 2 * n2[0] - n1[0] - E_ROOT[0]
print(f"Ex 4.24: naive step, (4E(h/2) - E(h))/3 error {r4:+.3e}; 2E(h/2) - E(h) error {r2:+.3e}")
CHECK(abs(r4) > 2e-3 and abs(r2) < 3e-4, "Ex 4.24 the first-order formula is the right one")
# 4.25: a grid with no point on the edge
for npts in (500, 501):
    ea, h = qm.finite_well_fd_energies(A, V0, 10.0, npts, k=1)
    print(f"Ex 4.25: n = {npts}, h = {h:.6f}: error {ea[0] - E_ROOT[0]:+.3e}")
    CHECK(abs(ea[0] - E_ROOT[0]) > 1e-3, "Ex 4.25 no edge point: first-order-sized error")
# 4.26: box needed for a level-5 shift of 1e-6
_, k5, i5, o5, ed5 = well_state_parts(5, E_ROOT[5])
d_need = math.log(2 * k5 * ed5 / (i5 + o5) / 1e-6) / (2 * k5)
print(f"Ex 4.26: psi(a)^2 = {ed5 / (i5 + o5):.4f}; d = {d_need:.2f}, L = 2(a + d) = {2 * (A + d_need):.1f}")
L_r = round(2 * (A + d_need), 1)                        # keeps a grid point on x = a
sh = richardson_fd(A, V0, L_r, 6)[5] - ref[5]
pr = 2 * k5 * ed5 / (i5 + o5) * math.exp(-2 * k5 * (L_r / 2 - A))
print(f"         at L = {L_r:.1f}: measured shift {sh:.3e}, formula {pr:.3e}")
CHECK(abs(sh / pr - 1) < 0.1, "Ex 4.26 shift at L = %.1f matches the formula to 10%% (got %.3g)", L_r, sh)

sys.exit(book_finish(4))
