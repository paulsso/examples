"""Chapter 12 - Symmetry Breaking: Goldstone Bosons and the Higgs Mechanism.

Prints the output quoted in book/12-symmetry-breaking.md and checks every
number the chapter states against an independent value: a closed form, a
second method or a measured constant. Natural units hbar = c = 1; masses in
GeV for the electroweak examples, in units of mu for the toy potentials.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qft

from scipy import constants as sc
from scipy import integrate, optimize


# ---------------------------------------------------------------------------
#  Helpers that the module does not have
# ---------------------------------------------------------------------------

def so_generators(n):
    """The n(n-1)/2 real antisymmetric generators of O(n): (T_ab)_ij = d_ai d_bj - d_aj d_bi.
    delta phi = theta T phi is an infinitesimal rotation in the (a, b) plane."""
    gens = []
    for a in range(n):
        for b in range(a + 1, n):
            t = np.zeros((n, n))
            t[a, b], t[b, a] = -1.0, 1.0
            gens.append(t)
    return gens


def real_rank(vectors, tol=1e-9):
    """Rank of a set of (possibly complex) vectors over the real numbers."""
    rows = [np.concatenate([np.real(v), np.imag(v)]) for v in vectors]
    s = np.linalg.svd(np.array(rows), compute_uv=False)
    return int(np.sum(s > tol * max(1.0, s[0]))), s


def spin_matrices(j):
    """Spin-j matrices (J_x, J_y, J_z) in the basis m = j, j-1, ..., -j."""
    m = np.arange(j, -j - 1, -1)
    jp = np.zeros((m.size, m.size), dtype=complex)
    for k in range(1, m.size):
        jp[k - 1, k] = math.sqrt(j * (j + 1) - m[k] * (m[k] + 1))
    jx = (jp + jp.conj().T) / 2
    jy = (jp - jp.conj().T) / (2j)
    return jx, jy, np.diag(m).astype(complex)


def zero_point_fluct_1d(n):
    """<pi^2> = (1/N) sum_{k != 0} 1/(2 omega_k) for a massless lattice field on a ring of N sites, a = 1."""
    k = 2 * np.pi * np.arange(1, n) / n
    return float(np.sum(1.0 / (2 * qft.lattice_kg_dispersion(k, 1.0, 0.0))) / n)


def zero_point_fluct(n, dim):
    """The same in dim space dimensions, periodic box of n^dim sites, a = 1."""
    k = 2 * np.pi * np.arange(n) / n
    grids = np.meshgrid(*([k] * dim), indexing="ij")
    w2 = sum((2 * np.sin(g / 2)) ** 2 for g in grids)
    w = np.sqrt(w2.ravel()[1:])                       # drop the k = 0 mode
    return float(np.sum(1.0 / (2 * w)) / n**dim)


def double_well_splitting(size, mu=1.0, lam=1.0, n=1200, box=8.0):
    """E_1 - E_0 of the uniform mode of a field in a volume `size`: H = p^2/(2 size) + size*(V - V_min)."""
    x, h = qft.grid(n, box)
    pot = size * (qft.mexican_hat_potential(x[:, None], mu, lam) + mu**4 / (4 * lam))
    w, _ = qft.eigenstates(qft.fd_hamiltonian(pot, h, mass=size), k=2)
    return w[1] - w[0]


def m_w_from_inputs(alpha, g_fermi, m_z, delta_r=0.0):
    """m_W from m_W^2 (1 - m_W^2/m_Z^2) = pi alpha / (sqrt2 G_F (1 - delta_r))."""
    a = math.pi * alpha / (math.sqrt(2) * g_fermi * (1 - delta_r))
    return math.sqrt(m_z**2 / 2 * (1 + math.sqrt(1 - 4 * a / m_z**2)))


MU, LAM = 2.0, 0.5
VEV = MU / math.sqrt(LAM)                    # 2 sqrt2
pot = lambda p: qft.mexican_hat_potential(p, MU, LAM)

# ---------------------------------------------------------------------------
#  12.1  Hidden symmetry
# ---------------------------------------------------------------------------

example("12.1", "A symmetric potential with an asymmetric minimum")
v0 = pot(np.zeros(2))
vmin = pot(np.array([VEV, 0.0]))
print(f"mu = {MU}, lambda = {LAM}: v = mu/sqrt(lambda) = {VEV:.8f}")
print(f"V(0) = {v0:.6f}   V(v) = {vmin:.6f}   -mu^4/(4 lambda) = {-MU**4 / (4 * LAM):.6f}")
CHECK_CLOSE(vmin, -MU**4 / (4 * LAM), 1e-12, "V at the minimum = -mu^4/(4 lambda)")
CHECK_CLOSE(VEV, 2 * math.sqrt(2), 1e-15, "v = 2 sqrt2")
rng = np.random.default_rng(12)
phi = rng.normal(size=2) * 2
c, s = math.cos(0.7), math.sin(0.7)
rot = np.array([[c, -s], [s, c]])
print(f"random point phi = ({phi[0]:.6f}, {phi[1]:.6f}): V(phi) = {pot(phi):.8f}, V(R phi) = {pot(rot @ phi):.8f}")
CHECK_CLOSE(pot(rot @ phi), pot(phi), 1e-12, "V is invariant under a rotation by 0.7 rad")
vac = np.array([VEV, 0.0])
dist = np.linalg.norm(rot @ vac - vac)
print(f"vacuum (v, 0) rotated by 0.7 rad moves a distance {dist:.6f} = 2 v sin(0.35); V unchanged")
CHECK_CLOSE(dist, 2 * VEV * math.sin(0.35), 1e-12, "rotated vacuum is a different point")
CHECK_CLOSE(pot(rot @ vac), vmin, 1e-12, "rotated vacuum has the same energy")

example("12.2", "Eight seeds, eight vacua")
angles = []
for seed in range(8):
    vm = qft.mexican_hat_minimum(2, MU, LAM, seed=seed)
    ang = math.degrees(math.atan2(vm[1], vm[0]))
    angles.append(ang)
    print(f"seed {seed}: vacuum = ({vm[0]:+.6f}, {vm[1]:+.6f})  |v| = {np.linalg.norm(vm):.8f}  angle {ang:+8.2f} deg")
    CHECK_CLOSE(np.linalg.norm(vm), VEV, 1e-9, "every numerical vacuum lies on |phi| = mu/sqrt(lambda)")
    start = np.random.default_rng(seed).normal(size=2)
    CHECK_CLOSE(math.atan2(vm[1], vm[0]), math.atan2(start[1], start[0]), 1e-9, "minimizer keeps the start's direction")
CHECK(len(set(round(a, 2) for a in angles)) == 8, "eight different directions")
CHECK(abs(angles[7] - 90.0) < 0.5, "seed 7 lands near the phi_2 axis")

example("12.3", "The discrete case: two vacua and the wall between them")
signs = [int(np.sign(qft.mexican_hat_minimum(1, MU, LAM, seed=s)[0])) for s in range(10)]
print("N = 1, seeds 0-9: vacuum sign " + " ".join("+" if x > 0 else "-" for x in signs))
CHECK(signs.count(1) == 6 and signs.count(-1) == 4, "six seeds at +v, four at -v")
m2_1 = qft.mexican_hat_spectrum(1, MU, LAM, seed=4)
print(f"fluctuation m^2 at -v: {m2_1[0]:.6f} (2 mu^2 = {2 * MU**2}); no zero modes")
CHECK_CLOSE(m2_1[0], 2 * MU**2, 1e-6, "N = 1: one massive mode, m^2 = 2 mu^2")
# kink: tension from the integral sqrt(2 (V - V_min)) and from the tanh profile's energy
dv = lambda p: qft.mexican_hat_potential(np.array([p]), MU, LAM) + MU**4 / (4 * LAM)
sigma_int, _ = integrate.quad(lambda p: math.sqrt(max(2 * dv(p), 0.0)), -VEV, VEV)
x = np.linspace(-20, 20, 40001)
prof = VEV * np.tanh(MU * x / math.sqrt(2))
grad = np.gradient(prof, x)
edens = 0.5 * grad**2 + qft.mexican_hat_potential(prof[:, None], MU, LAM) + MU**4 / (4 * LAM)
sigma_prof = integrate.trapezoid(edens, x)
sigma_cf = 2 * math.sqrt(2) / 3 * MU**3 / LAM
print(f"kink phi = v tanh(mu x/sqrt2): energy per area {sigma_prof:.5f}; "
      f"integral of sqrt(2 dV) {sigma_int:.5f}; (2 sqrt2/3) mu^3/lambda = {sigma_cf:.5f}")
CHECK_CLOSE(sigma_int, sigma_cf, 1e-8, "kink tension: integral = closed form")
CHECK_CLOSE(sigma_prof, sigma_cf, 1e-6, "kink tension: energy of the tanh profile = closed form")

example("12.4", "Across the brim and along it")
sig = 0.01
d_rad = pot(np.array([VEV + sig, 0.0])) - vmin
d_tan = pot(np.array([VEV, sig])) - vmin
d_arc = pot(VEV * np.array([math.cos(sig / VEV), math.sin(sig / VEV)])) - vmin
print(f"step 0.01 radially:            dV = {d_rad:.6e}   (m^2/2) s^2 + lambda v s^3 + lambda s^4/4 = "
      f"{0.5 * 2 * MU**2 * sig**2 + LAM * VEV * sig**3 + LAM * sig**4 / 4:.6e}")
print(f"step 0.01 along the tangent:   dV = {d_tan:.6e}   lambda s^4/4 = {LAM * sig**4 / 4:.6e}")
print(f"step 0.01 along the brim (arc): dV = {d_arc:.1e}")
CHECK_CLOSE(d_rad, MU**2 * sig**2 + LAM * VEV * sig**3 + LAM * sig**4 / 4, 1e-12, "radial dV exact expansion")
CHECK_CLOSE(d_tan / (LAM * sig**4 / 4), 1.0, 1e-4, "tangent dV = lambda s^4/4")
CHECK(abs(d_arc) < 1e-13, "no cost along the brim")

example("12.5", "Counting zero modes for N = 1 to 4")
for n in [1, 2, 3, 4]:
    vm = qft.mexican_hat_minimum(n, MU, LAM, seed=n)
    m2 = qft.mexican_hat_spectrum(n, MU, LAM, seed=n)
    zeros = int(np.sum(np.abs(m2) < 1e-5))
    heavy = m2[np.abs(m2) >= 1e-5]
    print(f"N = {n}: |v| = {np.linalg.norm(vm):.8f}, massless modes {zeros}, massive m^2 = "
          + ", ".join(f"{x:.6f}" for x in heavy))
    CHECK(zeros == n - 1 and heavy.size == 1, "N = %d: N - 1 zero modes and one massive", n)
    CHECK_CLOSE(heavy[0], 2 * MU**2, 1e-6, "massive mode m^2 = 2 mu^2")
    CHECK_CLOSE(np.linalg.norm(vm), VEV, 1e-9, "|v| = mu/sqrt(lambda)")

example("12.6", "The finite-difference step and the noise floor")
vm3 = qft.mexican_hat_minimum(3, MU, LAM, seed=3)
print("    h       largest |zero mode|   massive m^2 - 8")
noise = {}
for h in [1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6]:
    ev = np.linalg.eigvalsh(qft.hessian_fd(pot, vm3, h))
    noise[h] = max(abs(ev[0]), abs(ev[1]))
    print(f"  {h:.0e}     {noise[h]:.2e}             {ev[2] - 8:+.2e}")
CHECK_CLOSE(noise[1e-1], 1e-2, 1e-6, "h = 0.1: zero mode = h^2 (truncation)")
CHECK_CLOSE(noise[1e-2] / 1e-4, 1.0, 1e-4, "h = 0.01: zero mode = h^2")
CHECK(noise[1e-4] < 1e-7, "h = 1e-4 is near the optimum")
CHECK(noise[1e-6] > 1e-6 and noise[1e-5] > noise[1e-4], "rounding takes over below h = 1e-4")

example("12.7", "Tunnelling of the uniform mode in a box of size L")
mu_t, lam_t = 1.0, 1.0
s0 = 2 * math.sqrt(2) / 3 * mu_t**3 / lam_t
sizes = [4, 8, 12, 16]
split = {L: double_well_splitting(L) for L in sizes}
print(f"V = -x^2/2 + x^4/4 (mu = lambda = 1), H = p^2/(2L) + L (V - V_min), 1200 grid points on [-4, 4]")
print("   L    E_1 - E_0")
for L in sizes:
    print(f"  {L:2d}    {split[L]:.4e}")
CHECK(all(split[a] > split[b] for a, b in zip(sizes, sizes[1:])), "splitting falls with L")
split_fine = double_well_splitting(16, n=2000)
CHECK_CLOSE(split[16] / split_fine, 1.0, 2e-3, "L = 16 splitting converged in the grid")
CHECK_CLOSE(split[4], 0.1156, 1e-3, "L = 4 splitting")

example("12.8", "The exponent is the kink's tension")
slopes = []
for a, b in zip(sizes, sizes[1:]):
    y_a = math.log(split[a]) - 0.5 * math.log(a)
    y_b = math.log(split[b]) - 0.5 * math.log(b)
    slopes.append(-(y_b - y_a) / (b - a))
print("slope -d[ln dE - (1/2) ln L]/dL: " + ", ".join(f"{x:.4f}" for x in slopes)
      + f"   kink tension S_0 = {s0:.4f}")
omega = math.sqrt(2) * mu_t
d = 2 * mu_t / math.sqrt(lam_t)
for L in [8, 16]:
    s_tot = L * s0
    inst = 2 * omega * math.sqrt(L * omega * d**2 / math.pi) * math.exp(-s_tot) * (1 - 71 / (72 * s_tot))
    print(f"L = {L:2d}: S = L S_0 = {s_tot:.4f}; instanton 2w sqrt(L w d^2/pi) e^(-S)(1 - 71/(72 S)) = {inst:.4e}, "
          f"exact/instanton = {split[L] / inst:.4f}")
    CHECK_CLOSE(split[L] / inst, 1.0, 0.01 if L == 16 else 0.02, "instanton formula with its first correction")
CHECK_CLOSE(slopes[-1], s0, 0.01, "slope approaches the kink tension")
CHECK(slopes[0] < slopes[1] < slopes[2] < s0, "slopes rise towards S_0")

# ---------------------------------------------------------------------------
#  12.2  Goldstone's theorem
# ---------------------------------------------------------------------------

example("12.9", "Generators acting on the O(3) vacuum")
gens3 = so_generators(3)
names = ["T_12", "T_13", "T_23"]
hess3 = qft.hessian_fd(pot, vm3)
u = vm3 / np.linalg.norm(vm3)
print(f"numerical vacuum (seed 3): ({vm3[0]:+.6f}, {vm3[1]:+.6f}, {vm3[2]:+.6f})")
for name, t in zip(names, gens3):
    tv = t @ vm3
    print(f"  {name} phi_0 = ({tv[0]:+.6f}, {tv[1]:+.6f}, {tv[2]:+.6f})   |M^2 T phi_0| < 1e-6: {np.linalg.norm(hess3 @ tv) < 1e-6}")
    CHECK(np.linalg.norm(hess3 @ tv) < 1e-6, "M^2 T phi_0 = 0 (finite-difference noise)")
rank3, sv3 = real_rank([t @ vm3 for t in gens3])
# unbroken combination: theta with sum theta_a T_a phi_0 = 0 is the rotation about the vacuum axis
mat = np.array([t @ vm3 for t in gens3]).T
_, _, vt = np.linalg.svd(mat)
theta = vt[-1] * np.sign(vt[-1][2])
axis = np.array([theta[2], -theta[1], theta[0]])   # T_12 ~ rotation about 3, T_13 about -2, T_23 about 1
print(f"rank of {{T phi_0}} = {rank3}; unbroken combination {theta[0]:+.4f} T_12 {theta[1]:+.4f} T_13 "
      f"{theta[2]:+.4f} T_23 = rotation about ({axis[0]:+.4f}, {axis[1]:+.4f}, {axis[2]:+.4f}) = phi_0/|phi_0|")
CHECK(rank3 == 2, "two broken generators")
CHECK(np.allclose(axis, u, atol=1e-9) or np.allclose(axis, -u, atol=1e-9), "unbroken rotation axis is the vacuum")

example("12.10", "dim G - dim H for O(N)")
print("  N   dim O(N)  dim O(N-1)  broken   rank{T phi_0}   Hessian zeros")
for n in range(2, 7):
    vmn = qft.mexican_hat_minimum(n, MU, LAM, seed=n)
    gens = so_generators(n)
    rk, _ = real_rank([t @ vmn for t in gens])
    zeros = int(np.sum(np.abs(qft.mexican_hat_spectrum(n, MU, LAM, seed=n)) < 1e-5))
    dg, dh = n * (n - 1) // 2, (n - 1) * (n - 2) // 2
    print(f"  {n}     {dg:2d}         {dh:2d}         {dg - dh}           {rk}               {zeros}")
    CHECK(dg - dh == n - 1 == rk == zeros, "N = %d: broken generators = rank = zero modes = N - 1", n)

example("12.11", "A twist around the brim costs only gradient energy")
print("ring of n sites, a = 1, phi_j = v (cos 2 pi j/n, sin 2 pi j/n): potential energy 0, gradient energy E")
twist = {}
for n in [10, 20, 40, 80]:
    j = np.arange(n)
    field = VEV * np.stack([np.cos(2 * np.pi * j / n), np.sin(2 * np.pi * j / n)], axis=-1)
    dphi = np.roll(field, -1, axis=0) - field
    e_grad = 0.5 * np.sum(dphi**2)
    e_pot = np.sum(pot(field) - vmin)
    twist[n] = e_grad
    print(f"  n = {n:2d}: E = {e_grad:.6f}   n E = {n * e_grad:.4f}   potential {abs(e_pot):.1e}")
    CHECK_CLOSE(e_grad, 2 * n * VEV**2 * math.sin(math.pi / n) ** 2, 1e-12, "lattice twist energy closed form")
    CHECK(abs(e_pot) < 1e-12, "twist stays on the brim")
print(f"n E -> 2 pi^2 v^2 = {2 * math.pi**2 * VEV**2:.4f}")
CHECK_CLOSE(80 * twist[80], 2 * math.pi**2 * VEV**2, 1e-3, "n E tends to 2 pi^2 v^2")

example("12.12", "A tilted hat: pseudo-Goldstone bosons")
eps = 0.1
tilt = lambda p: qft.mexican_hat_potential(p, MU, LAM) - eps * p[..., -1]
res = optimize.minimize(tilt, np.array([0.3, -0.2, 0.1, 1.0]), method="BFGS", options={"gtol": 1e-12})
v_t = res.x
roots = np.roots([LAM, 0.0, -MU**2, -eps])
v_cubic = max(r.real for r in roots if abs(r.imag) < 1e-12)
m2_t = np.linalg.eigvalsh(qft.hessian_fd(tilt, v_t))
print(f"O(4), mu = {MU}, lambda = {LAM}, tilt -eps phi_4 with eps = {eps}")
print(f"vacuum (0, 0, 0, {v_t[3]:.6f}) (first three below 1e-6: {bool(np.max(np.abs(v_t[:3])) < 1e-6)}); root of lambda v^3 - mu^2 v = eps: {v_cubic:.6f}")
print(f"m^2: {m2_t[0]:.6f}, {m2_t[1]:.6f}, {m2_t[2]:.6f} (eps/v = {eps / v_cubic:.6f}); "
      f"{m2_t[3]:.6f} (3 lambda v^2 - mu^2 = {3 * LAM * v_cubic**2 - MU**2:.6f})")
CHECK_CLOSE(v_t[3], v_cubic, 1e-7, "tilted vacuum on the phi_4 axis at the cubic root")
CHECK(np.max(np.abs(v_t[:3])) < 1e-6, "tilt picks the direction")
for k in range(3):
    CHECK_CLOSE(m2_t[k], eps / v_cubic, 1e-6, "pseudo-Goldstone m^2 = eps/v")
CHECK_CLOSE(m2_t[3], 3 * LAM * v_cubic**2 - MU**2, 1e-6, "radial mode m^2 = 3 lambda v^2 - mu^2")
CHECK_CLOSE(m2_t[0] / m2_t[3], 0.0043, 0.01, "pion/radial mass^2 ratio 0.0043")

example("12.13", "The complex doublet: four generators, three broken")
v_d = 1.0
phi_d = qft.higgs_doublet_vacuum(v_d)
t_gens = [s / 2 for s in qft.PAULI] + [0.5 * qft.SIGMA_0]
rk_d, sv_d = real_rank([t @ phi_d for t in t_gens])
for name, t in zip(["T_1", "T_2", "T_3", "Y"], t_gens):
    tv = t @ phi_d
    print(f"  {name} Phi_0 = ({tv[0].real:+.4f}{tv[0].imag:+.4f}i, {tv[1].real:+.4f}{tv[1].imag:+.4f}i)")
mat_d = np.array([np.concatenate([np.real(t @ phi_d), np.imag(t @ phi_d)]) for t in t_gens]).T
_, _, vt_d = np.linalg.svd(mat_d)
null = vt_d[-1] * np.sign(vt_d[-1][3])
print(f"real rank {rk_d}: broken generators 3; unbroken combination "
      f"({null[0]:+.4f}, {null[1]:+.4f}, {null[2]:+.4f}, {null[3]:+.4f}) ~ T_3 + Y = Q")
CHECK(rk_d == 3, "U(2) -> U(1): three broken generators")
CHECK(np.allclose(null, [0, 0, 1 / math.sqrt(2), 1 / math.sqrt(2)], atol=1e-12), "unbroken generator is T_3 + Y")
m2_o4 = qft.mexican_hat_spectrum(4, MU, LAM, seed=13)
CHECK(int(np.sum(np.abs(m2_o4) < 1e-5)) == 3, "as a real 4-vector: O(4) -> O(3), three zero modes")

example("12.14", "Zero-point fluctuations of a Goldstone field in three space dimensions")
print("<pi^2> = (1/N^3) sum_{k != 0} 1/(2 omega_k), massless lattice field, a = 1")
f3 = {}
for n in [8, 16, 32, 64]:
    f3[n] = zero_point_fluct(n, 3)
    print(f"  N = {n:2d}: <pi^2> = {f3[n]:.6f}")
r1 = (f3[16] - f3[8]) / (f3[32] - f3[16])
r2 = (f3[32] - f3[16]) / (f3[64] - f3[32])
print(f"successive differences shrink by {r1:.2f}, {r2:.2f}: the sum converges")
CHECK(f3[64] - f3[32] < 2e-3 and r2 > 3.5, "3D: <pi^2> converges like 1/N^2")

example("12.15", "In one space dimension the fluctuations grow without bound")
f1 = {}
for n in [100, 1000, 10000, 100000]:
    f1[n] = zero_point_fluct_1d(n)
    print(f"  N = {n:6d}: <pi^2> = {f1[n]:.6f}   <pi^2> - ln(N)/(2 pi) = {f1[n] - math.log(n) / (2 * math.pi):.6f}")
inc = (f1[100000] - f1[10000])
print(f"increase per factor 10 in N: {inc:.6f}   ln(10)/(2 pi) = {math.log(10) / (2 * math.pi):.6f}")
CHECK_CLOSE(inc, math.log(10) / (2 * math.pi), 1e-6, "1D: <pi^2> grows as ln(N)/(2 pi)")
const_1d = f1[100000] - math.log(100000) / (2 * math.pi)

# ---------------------------------------------------------------------------
#  12.3  The Higgs mechanism
# ---------------------------------------------------------------------------

example("12.16", "The photon mass in the Abelian Higgs model")
e_c, v_c = 0.3, 5.0
mA = math.sqrt(qft.gauge_boson_mass_matrix([e_c * np.eye(1)], [v_c / math.sqrt(2)])[0, 0])
mA_rot = math.sqrt(qft.gauge_boson_mass_matrix([e_c * np.eye(1)], [v_c / math.sqrt(2) * np.exp(0.9j)])[0, 0])
print(f"e = {e_c}, v = {v_c}: M^2 = Phi_0^+ {{e, e}} Phi_0 = 2 e^2 v^2/2 -> m_A = {mA:.6f} (e v = {e_c * v_c})")
print(f"vacuum rephased by e^(0.9 i): m_A = {mA_rot:.6f}")
CHECK_CLOSE(mA, e_c * v_c, 1e-12, "m_A = e v")
CHECK_CLOSE(mA_rot, mA, 1e-12, "mass independent of the vacuum phase")

example("12.17", "Couplings proportional to masses")
hs = np.linspace(-0.05, 0.05, 11)
vals = [pot(np.array([VEV + h, 0.0])) - vmin for h in hs]
coef = np.polynomial.polynomial.polyfit(hs, vals, 4)
m_h2 = 2 * MU**2
print(f"V(v + h) - V(v) = {coef[2]:.6f} h^2 + {coef[3]:.6f} h^3 + {coef[4]:.6f} h^4   (v = 2 sqrt2, m_h^2 = {m_h2})")
print(f"   m_h^2/2 = {m_h2 / 2:.6f},  m_h^2/(2v) = {m_h2 / (2 * VEV):.6f},  m_h^2/(8v^2) = {m_h2 / (8 * VEV**2):.6f}")
CHECK_CLOSE(coef[2], m_h2 / 2, 1e-8, "h^2 coefficient m_h^2/2")
CHECK_CLOSE(coef[3], m_h2 / (2 * VEV), 1e-6, "h^3 coefficient lambda v = m_h^2/(2v)")
CHECK_CLOSE(coef[4], m_h2 / (8 * VEV**2), 1e-4, "h^4 coefficient lambda/4 = m_h^2/(8 v^2)")
mA2 = lambda h: qft.gauge_boson_mass_matrix([e_c * np.eye(1)], [(VEV + h) / math.sqrt(2)])[0, 0]
dh = 1e-4
lin = (mA2(dh) - mA2(-dh)) / (2 * dh) / 2          # coefficient of h A^2 in (1/2) m_A^2(h) A^2
quad_c = (mA2(dh) - 2 * mA2(0) + mA2(-dh)) / dh**2 / 4
print(f"e = {e_c}: (1/2) m_A^2(v + h) A^2 = (1/2) m_A^2 A^2 + {lin:.6f} h A^2 + {quad_c:.6f} h^2 A^2;"
      f"  m_A^2/v = {mA2(0) / VEV:.6f}, m_A^2/(2v^2) = {mA2(0) / (2 * VEV**2):.6f}")
CHECK_CLOSE(lin, mA2(0) / VEV, 1e-8, "h A A coupling m_A^2/v")
CHECK_CLOSE(quad_c, mA2(0) / (2 * VEV**2), 1e-6, "h h A A coupling m_A^2/(2 v^2) = e^2/2")

example("12.18", "The penetration depth is the inverse photon mass")
m_ph = 1.5
L_box, n_pts = 12.0, 2400
xg, hg = qft.grid(n_pts, L_box, centered=False)
# -B'' + m^2 B = 0, B(0) = 1, B(L) = 0: the fd_hamiltonian kinetic matrix with mass 1/2 is -d^2/dx^2
A_mat = qft.fd_hamiltonian(np.full(n_pts, m_ph**2), hg, mass=0.5)
rhs = np.zeros(n_pts)
rhs[0] = 1.0 / hg**2
B = np.linalg.solve(A_mat, rhs)
b_at = float(np.interp(1 / m_ph, xg, B))
slope = (math.log(B[400]) - math.log(B[800])) / (xg[800] - xg[400])
print(f"static field in the condensate, -B'' + m_A^2 B = 0 with m_A = {m_ph}: B(1/m_A) = {b_at:.5f} (e^-1 = {math.exp(-1):.5f}),"
      f" decay length {1 / slope:.5f} (1/m_A = {1 / m_ph:.5f})")
CHECK_CLOSE(b_at, math.exp(-1), 1e-4, "B falls by e at x = 1/m_A")
CHECK_CLOSE(1 / slope, 1 / m_ph, 1e-5, "decay length 1/m_A")
for lam_L in [50.0, 100.0]:
    mass_ev = qft.HBARC_MEV_FM * 1e6 / (lam_L * 1e6)       # MeV fm -> eV nm
    print(f"lambda_L = {lam_L:.0f} nm  ->  m_A c^2 = hbar c/lambda_L = {mass_ev:.4f} eV")
CHECK_CLOSE(qft.HBARC_MEV_FM / 50.0, 3.9465, 1e-4, "50 nm <-> 3.9465 eV")

example("12.19", "Type I or type II?")
print("  e     lambda   m_A = e v    m_h = sqrt(2 lambda) v   kappa = m_h/(sqrt2 m_A)   type")
for e_s, lam_s in [(0.5, 0.1), (0.2, 0.5)]:
    v_s = np.linalg.norm(qft.mexican_hat_minimum(2, 1.0, lam_s, seed=1))
    m_h_s = math.sqrt(qft.mexican_hat_spectrum(2, 1.0, lam_s, seed=1)[-1])
    m_a_s = math.sqrt(qft.gauge_boson_mass_matrix([e_s * np.eye(1)], [v_s / math.sqrt(2)])[0, 0])
    kappa = m_h_s / (math.sqrt(2) * m_a_s)
    kind = "II" if kappa > 1 / math.sqrt(2) else "I"
    print(f"  {e_s}   {lam_s}      {m_a_s:.4f}       {m_h_s:.4f}                  {kappa:.4f}                   {kind}")
    CHECK_CLOSE(kappa, math.sqrt(lam_s) / e_s, 1e-6, "kappa = sqrt(lambda)/e")
CHECK(math.sqrt(0.1) / 0.5 < 1 / math.sqrt(2) < math.sqrt(0.5) / 0.2, "first type I, second type II")

example("12.20", "Polarizations of a massive vector")
m_v = 1.5
for kz in [2.0, 20.0, 200.0]:
    E = math.hypot(kz, m_v)
    k4 = np.array([E, 0.0, 0.0, kz])
    eps_l = np.array([kz, 0.0, 0.0, E]) / m_v
    diff = eps_l - k4 / m_v
    print(f"|k| = {kz:5.0f}: k.eps_L = {abs(qft.minkowski_dot(k4, eps_l)) < 1e-10 * E**2 and 0}, eps_L.eps_L = {qft.minkowski_dot(eps_l, eps_l):+.6f},"
          f" eps_L^0 = {eps_l[0]:.4f}, eps_L - k/m = {diff[0]:+.6f}(1,0,0,-1)  [-m/(E+|k|) = {-m_v / (E + kz):+.6f}]")
    CHECK(abs(qft.minkowski_dot(k4, eps_l)) < 1e-10 * E**2, "k.eps_L = 0")
    CHECK_CLOSE(qft.minkowski_dot(eps_l, eps_l), -1.0, 1e-10, "eps_L normalized")
    CHECK_CLOSE(diff[0], -m_v / (E + kz), 1e-10, "eps_L - k/m = -m/(E+|k|) (1,0,0,-1)")
k4 = np.array([math.hypot(2.0, m_v), 0.0, 0.0, 2.0])
pols = [np.array([0, 1.0, 0, 0]), np.array([0, 0, 1.0, 0]), np.array([2.0, 0, 0, k4[0]]) / m_v]
sum_pol = sum(np.outer(p, p) for p in pols)
target = -qft.METRIC + np.outer(k4, k4) / m_v**2
proj = (np.eye(4) - np.outer(k4, k4) @ qft.METRIC / m_v**2)      # P^mu_nu = delta - k^mu k_nu/m^2
evp = np.sort(np.linalg.eigvals(proj).real)
print(f"sum over 3 polarizations = -g + k k/m^2: {np.allclose(sum_pol, target)};"
      f" eigenvalues of delta^mu_nu - k^mu k_nu/m^2: {evp[0]:.0f}, {evp[1]:.0f}, {evp[2]:.0f}, {evp[3]:.0f}")
CHECK(np.allclose(sum_pol, target, atol=1e-12), "polarization sum")
CHECK(np.allclose(evp, [0, 1, 1, 1], atol=1e-12), "three physical polarizations")

example("12.21", "The R_xi propagator: a physical pole and a gauge pole")
rng = np.random.default_rng(21)
kk = rng.normal(size=4) * np.array([2.0, 1.0, 1.0, 1.0])
k2 = qft.minkowski_dot(kk, kk)
kup = np.outer(kk, kk)
ginv = qft.METRIC
print(f"m_A = {m_v}, off-shell k^2 = {k2:.6f}")
for xi in [0.0, 1.0, 3.0]:
    lhs = (ginv - (1 - xi) * kup / (k2 - xi * m_v**2)) / (k2 - m_v**2)
    rhs = (ginv - kup / m_v**2) / (k2 - m_v**2) + kup / m_v**2 / (k2 - xi * m_v**2)
    print(f"  xi = {xi:.0f}: Goldstone and gauge pole at k^2 = xi m_A^2 = {xi * m_v**2:.4f}"
          f" (mass {math.sqrt(xi) * m_v:.4f}); R_xi = unitary + pole term to 1e-12: {np.max(np.abs(lhs - rhs)) < 1e-12}")
    CHECK(np.max(np.abs(lhs - rhs)) < 1e-12, "R_xi = unitary + k k/m^2 /(k^2 - xi m^2)")

# ---------------------------------------------------------------------------
#  12.4  Electroweak symmetry breaking
# ---------------------------------------------------------------------------

ew = qft.electroweak_tree_level(1 / 128.9)
vev = qft.electroweak_vev()
g, gp, sw2 = ew["g"], ew["g_prime"], ew["sin2_theta_w"]
X = ew["generators"]
phi0 = qft.higgs_doublet_vacuum(vev)

example("12.22", "The SU(2) x U(1) generators on the doublet")
T = [x / g for x in X[:3]]
Yh = X[3] / gp
c12 = qft.commutator(T[0], T[1])
print(f"g = {g:.4f}, g' = {gp:.4f}: X_a = g sigma_a/2 (a = 1, 2, 3), X_4 = g' Y with Y = {Yh[0, 0].real:.1f}")
print(f"[T_1, T_2] = i T_3: {np.allclose(c12, 1j * T[2])};  [T_2, T_3] = i T_1: {np.allclose(qft.commutator(T[1], T[2]), 1j * T[0])};"
      f"  [T_a, Y] = 0: {all(np.allclose(qft.commutator(t, Yh), 0) for t in T)};  Tr T_a T_b = delta_ab/2: "
      f"{np.allclose([[np.trace(a @ b) for b in T] for a in T], 0.5 * np.eye(3))}")
CHECK(np.allclose(c12, 1j * T[2]) and np.allclose(qft.commutator(T[1], T[2]), 1j * T[0])
      and np.allclose(qft.commutator(T[2], T[0]), 1j * T[1]), "su(2) algebra")
CHECK(all(np.allclose(qft.commutator(t, Yh), 0) for t in T), "Y commutes with SU(2)")
CHECK(np.allclose(Yh, 0.5 * np.eye(2)), "hypercharge 1/2")

example("12.23", "The mass matrix against its closed form")
M2 = qft.gauge_boson_mass_matrix(X, phi0)
closed = vev**2 / 4 * np.array([[g**2, 0, 0, 0], [0, g**2, 0, 0], [0, 0, g**2, -g * gp], [0, 0, -g * gp, gp**2]])
print("M^2 (GeV^2), rows and columns (W1, W2, W3, B):")
for row in M2:
    print("   " + "  ".join(f"{x:9.2f}" for x in row))
print(f"closed form v^2/4 [g^2, g^2, (g^2, -g g'; -g g', g'^2)]: g^2 v^2/4 = {g**2 * vev**2 / 4:.2f}, "
      f"-g g' v^2/4 = {-g * gp * vev**2 / 4:.2f}, g'^2 v^2/4 = {gp**2 * vev**2 / 4:.2f}")
CHECK(np.allclose(M2, closed, rtol=1e-12, atol=1e-9), "mass matrix = closed form")
CHECK_CLOSE(np.linalg.det(M2[2:, 2:]), 0.0, 1e-6, "(W3, B) block is singular")

example("12.24", "W, Z and the photon")
w, vecs = np.linalg.eigh(M2)
masses = np.sqrt(np.clip(w, 0, None))
print(f"inputs alpha(M_Z) = 1/128.9, G_F = {qft.G_FERMI:.7e} GeV^-2, M_Z = {qft.M_Z_GEV} GeV")
print(f"v = {vev:.4f} GeV, sin^2 theta_W = {sw2:.4f}, g = {g:.4f}, g' = {gp:.4f}")
print("masses: " + ", ".join(f"{x:.4f}" for x in masses) + " GeV")
photon = vecs[:, 0] * np.sign(vecs[3, 0])
zvec = vecs[:, 3] * np.sign(vecs[2, 3])
print(f"photon = {photon[2]:.4f} W3 + {photon[3]:.4f} B;  Z = {zvec[2]:.4f} W3 {zvec[3]:+.4f} B;"
      f"  sin theta_W = {math.sqrt(sw2):.4f}, cos theta_W = {math.sqrt(1 - sw2):.4f}")
CHECK(masses[0] < 1e-4 and abs(masses[1] - masses[2]) < 1e-9, "massless photon, degenerate W1, W2")
CHECK_CLOSE(masses[1], g * vev / 2, 1e-10, "m_W = g v/2")
CHECK_CLOSE(masses[3], qft.M_Z_GEV, 1e-10, "m_Z = input M_Z")
CHECK_CLOSE(masses[3], math.hypot(g, gp) * vev / 2, 1e-10, "m_Z = sqrt(g^2 + g'^2) v/2")
CHECK(np.allclose(photon, [0, 0, math.sqrt(sw2), math.sqrt(1 - sw2)], atol=1e-8), "photon = s W3 + c B")
CHECK(np.allclose(zvec, [0, 0, math.sqrt(1 - sw2), -math.sqrt(sw2)], atol=1e-8), "Z = c W3 - s B")
CHECK_CLOSE(gp / g, math.sqrt(sw2 / (1 - sw2)), 1e-12, "tan theta_W = g'/g")

example("12.25", "The photon couples to Q, the Z to T_3 - sin^2 theta_W Q")
sw, cw = math.sqrt(sw2), math.sqrt(1 - sw2)
e_em = math.sqrt(4 * math.pi / 128.9)
Q = T[2] + Yh
XA = sw * X[2] + cw * X[3]
XZ = cw * X[2] - sw * X[3]
print(f"e = sqrt(4 pi alpha) = {e_em:.5f};  g sin theta_W = {g * sw:.5f};  g' cos theta_W = {gp * cw:.5f}")
print(f"sin theta_W X_3 + cos theta_W X_4 = diag({XA[0, 0].real:.5f}, {XA[1, 1].real:.5f}) = e Q;"
      f"  |X_A Phi_0| = {np.linalg.norm(XA @ phi0):.1e}")
print(f"cos theta_W X_3 - sin theta_W X_4 = (g/cos theta_W)(T_3 - sin^2 theta_W Q): {np.allclose(XZ, g / cw * (T[2] - sw2 * Q))}")
CHECK_CLOSE(g * sw, e_em, 1e-12, "e = g sin theta_W")
CHECK_CLOSE(gp * cw, e_em, 1e-12, "e = g' cos theta_W")
CHECK(np.allclose(XA, e_em * Q, atol=1e-14), "photon generator = e Q")
CHECK(np.allclose(XZ, g / cw * (T[2] - sw2 * Q), atol=1e-14), "Z generator")
CHECK(np.linalg.norm(XA @ phi0) < 1e-12, "photon generator annihilates the vacuum")

example("12.26", "rho = 1 for any doublet vacuum, 1/2 for a triplet")
rng = np.random.default_rng(26)
for trial in range(3):
    z = rng.normal(size=2) + 1j * rng.normal(size=2)
    z *= (vev / math.sqrt(2)) / np.linalg.norm(z)
    mm = np.sqrt(np.clip(np.linalg.eigvalsh(qft.gauge_boson_mass_matrix(X, z)), 0, None))
    rho_t = mm[1] ** 2 / (mm[3] ** 2 * (1 - sw2))
    print(f"  random doublet vacuum ({z[0]:+.1f}, {z[1]:+.1f}) GeV: masses " + ", ".join(f"{x:.4f}" for x in mm)
          + f";  rho = {rho_t:.8f}")
    CHECK(np.allclose(mm, masses, atol=1e-4), "masses independent of the vacuum's orientation")
    CHECK_CLOSE(rho_t, 1.0, 1e-10, "rho = 1 for a doublet")
jx, jy, jz = spin_matrices(1)
u_t = 50.0
X3 = [g * jx, g * jy, g * jz, gp * 1.0 * np.eye(3)]
phi_t = np.array([0, 0, u_t], dtype=complex)                       # T_3 = -1, Y = 1: Q = 0
mt = np.sqrt(np.clip(np.linalg.eigvalsh(qft.gauge_boson_mass_matrix(X3, phi_t)), 0, None))
rho_trip = mt[1] ** 2 / (mt[3] ** 2 * (1 - sw2))
print(f"  triplet T = 1, Y = 1, vacuum in T_3 = -1, u = {u_t}: masses " + ", ".join(f"{x:.4f}" for x in mt)
      + f";  rho = {rho_trip:.8f}")
CHECK(mt[0] < 1e-6, "triplet: photon still massless")
CHECK_CLOSE(rho_trip, 0.5, 1e-10, "rho = 1/2 for a Y = 1 triplet")

example("12.27", "The Fermi constant, v and the muon lifetime")
gf_check = 1.1663787e-5
print(f"G_F = {qft.G_FERMI:.7e} GeV^-2:  v = (sqrt2 G_F)^(-1/2) = {vev:.4f} GeV;  g^2/(8 m_W^2) sqrt2 = "
      f"{math.sqrt(2) * g**2 / (8 * masses[1] ** 2):.7e} GeV^-2")
CHECK_CLOSE(vev, 1 / math.sqrt(math.sqrt(2) * gf_check), 1e-12, "v from G_F")
CHECK_CLOSE(vev, 246.22, 2e-5, "v = 246.22 GeV")
CHECK_CLOSE(math.sqrt(2) * g**2 / (8 * masses[1] ** 2), qft.G_FERMI, 1e-10, "G_F/sqrt2 = g^2/(8 m_W^2)")
m_mu = qft.LEPTON_MASSES_GEV["mu"]
hbar_gev_s = sc.hbar / (sc.e * 1e9)
gamma_tree = qft.G_FERMI**2 * m_mu**5 / (192 * math.pi**3)
tau_tree = hbar_gev_s / gamma_tree
xr = (qft.M_E_GEV / m_mu) ** 2
f_ps = 1 - 8 * xr + 8 * xr**3 - xr**4 - 12 * xr**2 * math.log(xr)
qed = 1 + qft.ALPHA / (2 * math.pi) * (25 / 4 - math.pi**2)
tau_corr = tau_tree / (f_ps * qed)
tau_meas = 2.1969811e-6
print(f"muon: tau = 192 pi^3 hbar/(G_F^2 m_mu^5) = {tau_tree * 1e6:.4f} us; with the electron-mass factor"
      f" {f_ps:.6f} and QED factor {qed:.6f}: {tau_corr * 1e6:.5f} us; measured {tau_meas * 1e6:.5f} us")
CHECK_CLOSE(tau_tree * 1e6, 2.1873, 1e-4, "tree-level muon lifetime")
CHECK(abs(tau_tree / tau_meas - 1) < 0.005, "tree level within 0.5%")
CHECK_CLOSE(100 * (1 - tau_tree / tau_meas), 0.44, 0.01, "tree level 0.44% short")
CHECK(abs(tau_corr / tau_meas - 1) < 1e-5, "corrected lifetime within 1e-5")

example("12.28", "Predicting the W mass")
m_w_meas = sc.physical_constants["W to Z mass ratio"][0] * qft.M_Z_GEV
sw2_os = 1 - sc.physical_constants["W to Z mass ratio"][0] ** 2
m_w0 = qft.electroweak_tree_level(qft.ALPHA)["m_w"]
s2w = 4 * sw2 * (1 - sw2)
print(f"sin^2 2theta_W = 4 pi alpha/(sqrt2 G_F M_Z^2) = {s2w:.7f}")
print(f"tree level m_W = {ew['m_w']:.4f} GeV; measured 0.88145 M_Z = {m_w_meas:.3f} GeV ({100 * (ew['m_w'] / m_w_meas - 1):+.2f}%)")
print(f"with alpha(0) = 1/137.036: m_W = {m_w0:.2f} GeV ({100 * (m_w0 / m_w_meas - 1):+.2f}%)")
print(f"sin^2 theta_W: 0.2311 from the couplings, 1 - m_W^2/m_Z^2 = {sw2_os:.4f} on shell"
      f" (CODATA weak mixing angle {sc.physical_constants['weak mixing angle'][0]})")
CHECK_CLOSE(s2w, 4 * math.pi / 128.9 / (math.sqrt(2) * gf_check * qft.M_Z_GEV**2), 1e-12, "sin^2 2theta")
CHECK_CLOSE(ew["m_w"], m_w_from_inputs(1 / 128.9, gf_check, qft.M_Z_GEV), 1e-10, "m_W from the quadratic")
CHECK_CLOSE(ew["m_w"], 79.9596, 1e-6, "m_W = 79.96")
CHECK_CLOSE(m_w_meas, 80.377, 1e-5, "measured m_W")
CHECK_CLOSE(100 * (m_w_meas / ew["m_w"] - 1), 0.52, 0.01, "0.52% low")
CHECK_CLOSE(m_w0, m_w_from_inputs(qft.ALPHA, gf_check, qft.M_Z_GEV), 1e-10, "m_W with alpha(0)")
CHECK_CLOSE(100 * (m_w0 / m_w_meas - 1), 0.70, 0.01, "+0.70%")
CHECK_CLOSE(sw2, 0.2311, 2e-4, "sin^2 theta_W = 0.2311")
CHECK_CLOSE(sw2_os, sc.physical_constants["weak mixing angle"][0], 1e-3, "on-shell sin^2 vs CODATA")
CHECK_CLOSE(100 * (m_w0 / ew["m_w"] - 1), 1.2, 0.03, "running alpha moves m_W by 1.2%")
CHECK_CLOSE(100 * (sw2 / sw2_os - 1), 3.6, 0.02, "3.6% between the two sin^2 definitions")

example("12.29", "The top quark's contribution to rho")
m_t = 172.6
drho = 3 * qft.G_FERMI * m_t**2 / (8 * math.sqrt(2) * math.pi**2)
dr = -(1 - sw2) / sw2 * drho
m_w_top = m_w_from_inputs(1 / 128.9, qft.G_FERMI, qft.M_Z_GEV, delta_r=dr)
print(f"m_t = {m_t} GeV: Delta rho = 3 G_F m_t^2/(8 sqrt2 pi^2) = {drho:.5f}")
print(f"Delta r = -(cos^2/sin^2) Delta rho = {dr:.5f}  ->  m_W = {m_w_top:.2f} GeV (tree {ew['m_w']:.2f}, measured {m_w_meas:.2f})")
CHECK_CLOSE(drho, 0.00934, 2e-3, "Delta rho_top")
CHECK(ew["m_w"] < m_w_meas < m_w_top, "top's shift overshoots the measurement")
CHECK_CLOSE(m_w_top, 80.47, 1e-3, "m_W with the top's Delta rho")

# ---------------------------------------------------------------------------
#  Exercise answers (not quoted in the chapter)
# ---------------------------------------------------------------------------

print("\n--- Exercise answers")
# opening: range of the weak force hbar c/m_W
print(f"opening: hbar c/m_W = {qft.HBARC_GEV_FM / m_w_meas:.5f} fm")
CHECK_CLOSE(qft.HBARC_GEV_FM / m_w_meas, 2.5e-3, 0.02, "weak range 2.5e-3 fm")
print(f"text 12.3.2: 3.9465 eV / m_W = {3.9465e-9 / m_w_meas:.1e}")
CHECK_CLOSE(3.9465e-9 / m_w_meas / 5e-11, 1.0, 0.05, "superconducting photon ~ 5e-11 m_W")
# 12.1 V_min for mu = 1, lambda = 1/4
print(f"12.1: mu = 1, lambda = 1/4: v = {1 / math.sqrt(0.25):.4f}, V_min = {qft.mexican_hat_potential(np.array([2.0, 0, 0]), 1.0, 0.25):.4f}")
CHECK_CLOSE(qft.mexican_hat_potential(np.array([2.0, 0, 0]), 1.0, 0.25), -1.0, 1e-14, "ex 12.1")
CHECK_CLOSE(np.linalg.norm(qft.mexican_hat_minimum(3, 1.0, 0.25, seed=0)), 2.0, 1e-9, "ex 12.1 numerical v")
# 12.2 kink width between tanh = +-tanh(1): 4/m_h; check the profile solves phi'' = V'(phi)
m_h_k = math.sqrt(2) * MU
xs = np.linspace(-3, 3, 601)
hx = xs[1] - xs[0]
pk = VEV * np.tanh(MU * xs / math.sqrt(2))
resid = (pk[2:] - 2 * pk[1:-1] + pk[:-2]) / hx**2 - (-MU**2 * pk[1:-1] + LAM * pk[1:-1] ** 3)
print(f"12.2: width 4/m_h = {4 / m_h_k:.4f}; max residual of phi'' - V'(phi) = {np.max(np.abs(resid)):.1e}")
CHECK(np.max(np.abs(resid)) < 1e-3, "ex 12.2 tanh solves the static equation (fd residual O(h^2))")
CHECK_CLOSE(4 / m_h_k, math.sqrt(2), 1e-14, "ex 12.2 width sqrt2")
# 12.4 cubic coupling sigma pi^2 = lambda v
hh = 1e-3
f = lambda s, p: pot(np.array([p, VEV + s])) - vmin
c_spp = (f(hh, hh) - f(-hh, hh) - f(hh, 0) + f(-hh, 0)) / (2 * hh * hh**2)
print(f"12.4: coefficient of sigma pi^2 = {c_spp:.6f}, lambda v = {LAM * VEV:.6f}")
CHECK_CLOSE(c_spp, LAM * VEV, 1e-5, "ex 12.4 sigma pi^2 coupling")
# 12.6 optimal h ~ (eps V)^(1/4)
h_opt = (2.2e-16 * 8) ** 0.25
print(f"12.6: (eps * 8)^(1/4) = {h_opt:.1e}")
CHECK(1e-4 < h_opt < 1e-3, "ex 12.6 optimum near 1e-4")
# 12.7 predict L = 20
pred20 = split[16] * math.exp(-4 * s0) * math.sqrt(20 / 16) * (1 - 71 / (72 * 20 * s0)) / (1 - 71 / (72 * 16 * s0))
act20 = double_well_splitting(20)
print(f"12.7: L = 20 predicted {pred20:.3e}, computed {act20:.3e}")
CHECK_CLOSE(act20 / pred20, 1.0, 0.02, "ex 12.7 prediction")
# 12.10 complex triplet -> five Goldstones
m2_6 = qft.mexican_hat_spectrum(6, MU, LAM, seed=6)
g6 = int(np.sum(np.abs(m2_6) < 1e-5))
print(f"12.10: O(6) -> O(5) zero modes {g6} = 9 - 4")
CHECK(g6 == 5 == 9 - 4, "ex 12.10")
# 12.11 winding w: energy w^2 times
for wnum in [2, 3]:
    n = 80
    j = np.arange(n)
    field = VEV * np.stack([np.cos(2 * np.pi * wnum * j / n), np.sin(2 * np.pi * wnum * j / n)], axis=-1)
    e_w = 0.5 * np.sum((np.roll(field, -1, axis=0) - field) ** 2)
    print(f"12.11: winding {wnum}: E / E(winding 1) = {e_w / twist[80]:.4f}")
    CHECK_CLOSE(e_w / twist[80], wnum**2, 0.01, "ex 12.11 w^2 scaling")
# 12.13 eps = 0.4
eps2 = 0.4
roots2 = np.roots([LAM, 0.0, -MU**2, -eps2])
v2 = max(r.real for r in roots2 if abs(r.imag) < 1e-12)
tilt2 = lambda p: qft.mexican_hat_potential(p, MU, LAM) - eps2 * p[..., -1]
m2_t2 = np.linalg.eigvalsh(qft.hessian_fd(tilt2, np.array([0, 0, 0, v2])))
print(f"12.13: eps = 0.4: v = {v2:.6f}, m_pi^2 = {m2_t2[0]:.6f} = eps/v = {eps2 / v2:.6f}; ratio m_pi^2(0.4)/m_pi^2(0.1) = {m2_t2[0] / m2_t[0]:.4f}")
CHECK_CLOSE(m2_t2[0], eps2 / v2, 1e-6, "ex 12.13")
print(f"12.14: SU(3) x SU(3) -> SU(3): {8 + 8 - 8} Goldstones")
CHECK(8 + 8 - 8 == 8, "ex 12.14")
# 12.16 2+1 dimensions at zero temperature converge
f2 = {n: zero_point_fluct(n, 2) for n in [32, 64, 128, 256]}
print("12.16: 2D lattice <pi^2>: " + ", ".join(f"N = {n}: {f2[n]:.5f}" for n in f2))
CHECK(f2[256] - f2[128] < 0.55 * (f2[128] - f2[64]), "ex 12.16 2D converges (differences halve)")
# 12.17 1D: N for <pi^2> = v^2 = 1
n_needed = math.exp(2 * math.pi * (1.0 - const_1d))
print(f"12.17: c = {const_1d:.5f}; <pi^2> = 1 needs N = exp(2 pi (1 - c)) = {n_needed:.0f}")
CHECK_CLOSE(zero_point_fluct_1d(int(round(n_needed))), 1.0, 1e-4, "ex 12.17 N for <pi^2> = 1")
n_v5 = math.exp(2 * math.pi * (5.0 - const_1d))
print(f"12.17: v^2 = 5 needs N = {n_v5:.1e}")
CHECK_CLOSE(n_v5 / 1e13, 4.0, 0.05, "ex 12.17 v^2 = 5: 4e13 sites")
# 12.19 hhAA = e^2/2 already in Example 12.17
print(f"12.19: e^2/2 = {e_c**2 / 2:.4f}")
CHECK_CLOSE(quad_c, e_c**2 / 2, 1e-6, "ex 12.19")
# 12.21 THEORY exercise 4
lam4 = 0.1
v4 = np.linalg.norm(qft.mexican_hat_minimum(2, 1.0, lam4, seed=4))
m_h4 = math.sqrt(qft.mexican_hat_spectrum(2, 1.0, lam4, seed=4)[-1])
m_a4 = math.sqrt(qft.gauge_boson_mass_matrix([e_c * np.eye(1)], [v4 / math.sqrt(2)])[0, 0])
print(f"12.21: e = 0.3, lambda = 0.1: m_A/m_h = {m_a4 / m_h4:.4f}, kappa = {m_h4 / (math.sqrt(2) * m_a4):.4f}")
CHECK_CLOSE(m_a4 / m_h4, 0.3 / math.sqrt(0.2), 1e-7, "ex 12.21 ratio")
CHECK_CLOSE(m_h4 / (math.sqrt(2) * m_a4), math.sqrt(0.1) / 0.3, 1e-7, "ex 12.21 kappa")
print(f"12.20: Abelian Higgs dof: 2 + 2 = {2 + 2} = 1 + 3 = {1 + 3}")
CHECK(2 + 2 == 1 + 3, "ex 12.20")
# 12.22 100 nm
print(f"12.22: 100 nm -> {qft.HBARC_MEV_FM / 100:.4f} eV; m_A = 1 eV -> {qft.HBARC_MEV_FM:.1f} nm")
CHECK_CLOSE(qft.HBARC_MEV_FM / 100, 1.9733, 1e-4, "ex 12.22")
# 12.24 longitudinal W at 1 TeV
eL = 1000.0 / m_w_meas
print(f"12.24: E = 1000 GeV: E/m_W = {eL:.2f}, (E/m_W)^2 = {eL**2:.0f}")
CHECK_CLOSE(eL, 12.44, 1e-3, "ex 12.24")
# 12.26 W+- charges
tp = (T[0] + 1j * T[1])
print(f"12.26: [Q, T_+] = +T_+: {np.allclose(qft.commutator(Q, tp), tp)}; [Q, T_-] = -T_-: "
      f"{np.allclose(qft.commutator(Q, tp.conj().T), -tp.conj().T)}")
CHECK(np.allclose(qft.commutator(Q, tp), tp) and np.allclose(qft.commutator(Q, tp.conj().T), -tp.conj().T), "ex 12.26")
# 12.27 THEORY exercise 3
q_exact = qft.SIGMA_Z / 2 + 0.5 * qft.SIGMA_0
qphi = np.linalg.norm(q_exact @ phi0)
row = M2 @ photon
print(f"12.27: Q = diag({q_exact[0, 0].real:.0f}, {q_exact[1, 1].real:.0f}), |Q Phi_0| = {qphi:.1f}, |M^2 photon| = {np.linalg.norm(row):.1e}")
CHECK(qphi == 0.0 and np.linalg.norm(row) < 1e-9, "ex 12.27")
# 12.28 Z charges T_3 - s^2 Q
for name, t3, q in [("nu_L", 0.5, 0), ("e_L", -0.5, -1), ("e_R", 0.0, -1), ("u_L", 0.5, 2 / 3)]:
    print(f"12.28: {name}: T_3 - s^2 Q = {t3 - sw2 * q:+.4f}")
CHECK_CLOSE(-0.5 + sw2, -0.2689, 2e-4, "ex 12.28 e_L")
print(f"12.28: g_V(e) = -1/2 + 2 s^2 = {-0.5 + 2 * sw2:.3f}")
CHECK_CLOSE(-0.5 + 2 * sw2, -0.038, 0.02, "ex 12.28 electron vector coupling")
CHECK_CLOSE(m_w_top - m_w_meas, 0.09, 0.15, "top overshoot about 0.1 GeV")
# 12.29 septet T = 3, Y = 2 in T_3 = -2
j7 = spin_matrices(3)
X7 = [g * j7[0], g * j7[1], g * j7[2], gp * 2.0 * np.eye(7)]
phi7 = np.zeros(7, dtype=complex)
phi7[5] = 30.0                                                        # m = -2
m7 = np.sqrt(np.clip(np.linalg.eigvalsh(qft.gauge_boson_mass_matrix(X7, phi7)), 0, None))
rho7 = m7[1] ** 2 / (m7[3] ** 2 * (1 - sw2))
print(f"12.29: septet T = 3, Y = 2: rho = {rho7:.8f}; formula (T(T+1) - Y^2)/(2 Y^2): doublet "
      f"{(0.75 - 0.25) / 0.5:.2f}, triplet {(2 - 1) / 2:.2f}, septet {(12 - 4) / 8:.2f}")
CHECK_CLOSE(rho7, 1.0, 1e-10, "ex 12.29 septet rho = 1")
CHECK(m7[0] < 1e-6, "ex 12.29 septet photon massless")
# 12.30 THEORY exercise 2
m_h_ew = 125.2
lam_ew, mu_ew = m_h_ew**2 / (2 * vev**2), m_h_ew / math.sqrt(2)
vm_h = qft.mexican_hat_minimum(4, mu_ew, lam_ew, seed=2)
m2_h = np.linalg.eigvalsh(qft.hessian_fd(lambda p: qft.mexican_hat_potential(p, mu_ew, lam_ew), vm_h, h=1e-2))
print(f"12.30: lambda = {lam_ew:.4f} (G_F m_h^2/sqrt2 = {qft.G_FERMI * m_h_ew**2 / math.sqrt(2):.4f}), mu = {mu_ew:.2f} GeV;"
      f" numerical |v| = {np.linalg.norm(vm_h):.4f}, m_h = {math.sqrt(m2_h[-1]):.4f}")
CHECK_CLOSE(lam_ew, qft.G_FERMI * m_h_ew**2 / math.sqrt(2), 1e-12, "ex 12.30 lambda")
CHECK_CLOSE(np.linalg.norm(vm_h), vev, 1e-6, "ex 12.30 vev")
CHECK_CLOSE(math.sqrt(m2_h[-1]), m_h_ew, 1e-4, "ex 12.30 m_h")
# 12.31 1/alpha that reproduces m_W at tree level
inv_a = optimize.brentq(lambda ia: qft.electroweak_tree_level(1 / ia)["m_w"] - m_w_meas, 120, 140)
print(f"12.31: tree-level m_W = 80.377 needs 1/alpha = {inv_a:.2f}")
CHECK(128.9 < inv_a < 137.036, "ex 12.31 between alpha(M_Z) and alpha(0)")
# 12.32 degrees of freedom
print(f"12.32: before 4 + 4*2 = {4 + 8}; after 1 + 3*3 + 2 = {1 + 9 + 2}")
CHECK(4 + 4 * 2 == 1 + 3 * 3 + 2 == 12, "ex 12.32")

sys.exit(book_finish(12))
