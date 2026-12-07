"""ch03.py - the worked examples of Chapter 3, Canonical Quantization of the
Free Scalar Field, self-checking.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form, a second method or a known constant.
Natural units hbar = c = 1; lattice quantities in units of the spacing a.
"""

import math, sys
import itertools
import numpy as np
from scipy import integrate, linalg, special
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qft


def fmt(values, spec="{:.6f}"):
    return " ".join(spec.format(v) for v in values)


def ladder(nmax):
    """Truncated lowering operator b on nmax levels."""
    return np.diag(np.sqrt(np.arange(1.0, nmax)), 1)


def site_ops(n, nmax, omega_site):
    """Site field and momentum operators phi_j, pi_j in the truncated site
    Fock basis used by qft.chain_fock_hamiltonian."""
    b = ladder(nmax)
    eye = np.eye(nmax)
    phis, pis = [], []
    for j in range(n):
        ops_b = [b if i == j else eye for i in range(n)]
        bj = qft.kron(*ops_b)
        phis.append((bj + bj.conj().T) / math.sqrt(2.0 * omega_site[j]))
        pis.append(1j * math.sqrt(omega_site[j] / 2.0) * (bj.conj().T - bj))
    return phis, pis


# ---------------------------------------------------------------------------
# 3.1  From oscillators to a quantum field
# ---------------------------------------------------------------------------

example("3.1", "One oscillator in a truncated Fock basis")
h1 = qft.chain_fock_hamiltonian(np.array([[4.0]]), 6)
b6 = ladder(6)
comm = qft.commutator(b6, b6.T)
print("K = [[4]], omega = 2, nmax = 6")
print("diag H         =", fmt(np.diag(h1), "{:.1f}"))
print("omega (n + 1/2) =", fmt(2.0 * (np.arange(6) + 0.5), "{:.1f}"))
print("diag [b, b+]   =", fmt(np.diag(comm), "{:.0f}"), "  trace", f"{np.trace(comm):.1f}")
CHECK(np.allclose(h1, np.diag(2.0 * (np.arange(6) + 0.5)), atol=1e-14), "single site H = omega(n + 1/2)")
CHECK(np.allclose(np.diag(comm), [1, 1, 1, 1, 1, -5]) and abs(np.trace(comm)) < 1e-14,
      "truncated [b, b+] = diag(1, ..., 1, -(nmax - 1)), traceless")

example("3.2", "Normal modes of three coupled sites")
k3 = qft.lattice_kg_stiffness(3, 1.0, 0.0, periodic=False)
w2, modes = np.linalg.eigh(k3)
w3 = np.sqrt(w2)
modes = modes * np.sign(modes[0])          # first component positive
print("K = tridiag(-1, 2, -1); eigenvalues", fmt(w2))
print("omega_k  =", fmt(w3))
print("2 sin(k pi/8) =", fmt([2 * math.sin(k * math.pi / 8) for k in (1, 2, 3)]))
for k in range(3):
    print(f"mode {k + 1}: O_jk = " + fmt(np.round(modes[:, k], 6) + 0.0, "{:+.6f}"))
print(f"max |O^T O - 1| < 1e-15: {np.max(np.abs(modes.T @ modes - np.eye(3))) < 1e-15}")
CHECK(np.allclose(w2, [2 - math.sqrt(2), 2.0, 2 + math.sqrt(2)], atol=1e-14), "eigenvalues 2 -+ sqrt2, 2")
CHECK(np.allclose(w3, [2 * math.sin(k * math.pi / 8) for k in (1, 2, 3)], atol=1e-14),
      "omega_k = 2 sin(k pi/8)")
dst = np.array([[math.sin(j * k * math.pi / 4) for k in (1, 2, 3)] for j in (1, 2, 3)])
dst = dst / np.linalg.norm(dst, axis=0)
CHECK(np.allclose(modes, dst, atol=1e-14), "mode shapes are sin(jk pi/4), normalized")
CHECK(np.max(np.abs(modes.T @ modes - np.eye(3))) < 1e-15, "O orthogonal")

example("3.3", "The chain Hamiltonian in the site basis")
H3 = qft.chain_fock_hamiltonian(k3, 12)
lev3, vec3 = np.linalg.eigh(H3)
om_site = math.sqrt(2.0)
print(f"dimension {H3.shape[0]} = 12^3;  max |H - H^T| = {np.max(np.abs(H3 - H3.T)):.1f}")
print(f"site frequency Omega = sqrt(K_jj) = {om_site:.6f};  coupling K_ij/(2 Omega) = {-1 / (2 * om_site):.6f}")
print(f"<000|H|000> = 3 Omega/2 = {H3[0, 0]:.6f}   true ground energy {lev3[0]:.6f}")
p000 = vec3[0, 0] ** 2
sqk = linalg.sqrtm(k3).real
bmat = om_site * np.eye(3)
p_gauss = math.sqrt(np.linalg.det(sqk) * np.linalg.det(bmat)) / np.linalg.det((sqk + bmat) / 2)
print(f"|<000|0>|^2 = {p000:.6f}   Gaussian overlap formula {p_gauss:.6f}")
CHECK(np.max(np.abs(H3 - H3.T)) == 0.0, "H symmetric")
CHECK_CLOSE(H3[0, 0], 3 / math.sqrt(2), 1e-14, "<000|H|000> = 3/sqrt2")
CHECK(lev3[0] < H3[0, 0], "variational: E0 < <000|H|000>")
CHECK_CLOSE(p000, p_gauss, 1e-6, "vacuum overlap = Gaussian formula")

example("3.4", "Three coupled oscillators are three independent modes")
e0_3 = 0.5 * w3.sum()
fock_list = sorted((e0_3 + np.dot(nk, w3), nk) for nk in itertools.product(range(5), repeat=3))
labels = {(0, 0, 0): "vacuum", (1, 0, 0): "w1", (0, 1, 0): "w2", (2, 0, 0): "2w1",
          (0, 0, 1): "w3", (1, 1, 0): "w1 + w2"}
print("  level   exact        E0 + n.omega   occupation (n1 n2 n3)")
for i in range(6):
    e_f, nk = fock_list[i]
    print(f"  {i:4d}   {lev3[i]:.6f}     {e_f:.6f}       {nk[0]} {nk[1]} {nk[2]}   {labels[nk]}")
fock6 = np.array([f[0] for f in fock_list[:6]])
dev6 = np.abs(lev3[:6] - fock6)
print(f"largest deviation {dev6.max():.1e} (level {int(np.argmax(dev6))})")
CHECK_CLOSE(lev3[0], (math.sqrt(2 - math.sqrt(2)) + math.sqrt(2) + math.sqrt(2 + math.sqrt(2))) / 2, 1e-6,
            "E0 = (sqrt(2 - sqrt2) + sqrt2 + sqrt(2 + sqrt2))/2")
CHECK(dev6.max() < 1e-5, "six lowest levels = E0 + n.omega to 1e-5")
CHECK(int(np.argmax(dev6)) == 3 and 1.2e-7 < dev6.max() < 1.4e-7, "largest error 1.3e-7 at the fourth level")

example("3.5", "Truncation error against levels per site")
print("  nmax   dimension   |E0 error|   |E3 error| (two quanta in mode 1)")
errs = []
for nmax in (4, 6, 8, 10, 12):
    lv = np.linalg.eigvalsh(qft.chain_fock_hamiltonian(k3, nmax))[:4]
    errs.append((abs(lv[0] - fock6[0]), abs(lv[3] - fock6[3])))
    print(f"  {nmax:4d}   {nmax**3:9d}   {errs[-1][0]:.1e}      {errs[-1][1]:.1e}")
CHECK(all(errs[i + 1][0] < errs[i][0] and errs[i + 1][1] < errs[i][1] for i in range(4)),
      "errors fall monotonically with nmax")
CHECK(all(e[0] < e[1] for e in errs), "excited level less accurate than ground state")
CHECK(errs[-1][1] < 2e-7, "nmax = 12: fourth level to 2e-7")

# ---------------------------------------------------------------------------
# 3.2  The free scalar field as operators
# ---------------------------------------------------------------------------

example("3.6", "Normal modes of a ring are Fourier modes")
nr, ar, mr = 16, 0.5, 1.0
lr = nr * ar
kring = qft.lattice_kg_stiffness(nr, ar, mr)
w_ring = np.sort(np.sqrt(np.linalg.eigvalsh(kring)))
ns = np.arange(-nr // 2 + 1, nr // 2 + 1)
kvals = 2 * np.pi * ns / lr
w_disp = np.sort(qft.lattice_kg_dispersion(kvals, ar, mr))
print(f"ring N = {nr}, a = {ar}, m = {mr}, L = {lr:.0f}: k = 2 pi n/L, n = -7 ... 8")
print("    n      k       omega (eigenvalues of K)   lattice dispersion   continuum sqrt(k^2 + m^2)")
for n in (0, 1, 2, 4, 8):
    k = 2 * np.pi * n / lr
    w_k = float(qft.lattice_kg_dispersion(k, ar, mr))
    # find the eigenfrequency closest to this dispersion value
    w_e = w_ring[np.argmin(np.abs(w_ring - w_k))]
    print(f"  {n:3d}   {k:6.4f}        {w_e:.6f}              {w_k:.6f}            {math.sqrt(k * k + mr * mr):.6f}")
print(f"max |sorted eigenfrequencies - sorted dispersion| < 1e-12: {np.max(np.abs(w_ring - w_disp)) < 1e-12}")
CHECK(np.max(np.abs(w_ring - w_disp)) < 1e-12, "ring spectrum = lattice dispersion at k = 2 pi n/L")
CHECK_CLOSE(float(qft.lattice_kg_dispersion(2 * np.pi / lr, ar, mr)),
            math.sqrt(1 + (4 / ar**2) * math.sin(math.pi * ar / lr) ** 2), 1e-14, "n = 1 by hand")
CHECK_CLOSE(w_ring[-1], math.sqrt(mr**2 + 4 / ar**2), 1e-12, "top of the band sqrt(m^2 + 4/a^2)")

example("3.7", "The mode expansion gives the canonical commutator")
n8, a8, m8 = 8, 0.5, 1.0
l8 = n8 * a8
x8 = a8 * np.arange(n8)
k8 = 2 * np.pi * np.arange(-n8 // 2 + 1, n8 // 2 + 1) / l8
w8 = qft.lattice_kg_dispersion(k8, a8, m8)
u = np.exp(1j * np.outer(x8, k8)) / np.sqrt(2 * w8 * l8)          # u_k(x_j)
c_phi_pi = (1j * w8 * (u[:, None, :] * u.conj()[None, :, :] + u.conj()[:, None, :] * u[None, :, :])).sum(axis=2)
c_phi_phi = (u[:, None, :] * u.conj()[None, :, :] - u.conj()[:, None, :] * u[None, :, :]).sum(axis=2)
c_pi_pi = ((w8**2) * (u[:, None, :] * u.conj()[None, :, :] - u.conj()[:, None, :] * u[None, :, :])).sum(axis=2)
print(f"ring N = {n8}, a = {a8}, m = {m8}:  [phi(x_j), Pi(x_l)] = sum_k i omega_k (u_k(x_j) u_k*(x_l) + c.c.)")
print("diag of [phi, Pi]/i =", fmt(np.diag(c_phi_pi / 1j).real, "{:.6f}"), "  (1/a = 2)")
print(f"off-diagonal [phi, Pi], [phi, phi] and [Pi, Pi] all below 1e-13: "
      f"{max(np.max(np.abs(c_phi_pi - np.diag(np.diag(c_phi_pi)))), np.max(np.abs(c_phi_phi)), np.max(np.abs(c_pi_pi))) < 1e-13}")
CHECK(np.max(np.abs(c_phi_pi - 1j * np.eye(n8) / a8)) < 1e-14, "[phi_j, Pi_l] = i delta_jl/a")
CHECK(np.max(np.abs(c_phi_phi)) < 1e-14, "[phi, phi] = 0")
CHECK(np.max(np.abs(c_pi_pi)) < 1e-13, "[Pi, Pi] = 0")
# with the wrong normalization 1/sqrt(omega) instead of 1/sqrt(2 omega) the result doubles
u_bad = u * math.sqrt(2.0)
c_bad = (1j * w8 * (u_bad[:, None, :] * u_bad.conj()[None, :, :]
                    + u_bad.conj()[:, None, :] * u_bad[None, :, :])).sum(axis=2)
print(f"with 1/sqrt(omega L) in place of 1/sqrt(2 omega L): [phi, Pi]/i on the diagonal = {c_bad[0, 0].imag:.6f}")
CHECK_CLOSE(c_bad[0, 0].imag, 2 / a8, 1e-13, "wrong normalization doubles the commutator")

example("3.8", "Inverting the expansion: a_k and a_k+ are canonical")
# a_k = a sum_j e^{-ikx_j} (omega phi_j + i Pi_j)/sqrt(2 omega L): coefficient vectors on (phi, Pi)
cf_a = a8 * np.exp(-1j * np.outer(k8, x8)) * (w8 / np.sqrt(2 * w8 * l8))[:, None]
cp_a = a8 * np.exp(-1j * np.outer(k8, x8)) * (1j / np.sqrt(2 * w8 * l8))[:, None]
cf_ad, cp_ad = cf_a.conj(), cp_a.conj()                     # a_k+


def bracket(fa, pa, fb, pb):
    """[A, B] for A = fa.phi + pa.Pi, B = fb.phi + pb.Pi, with [phi_j, Pi_l] = i delta_jl/a."""
    return (1j / a8) * (fa @ pb.T - pa @ fb.T)


c_aad = bracket(cf_a, cp_a, cf_ad, cp_ad)
c_aa = bracket(cf_a, cp_a, cf_a, cp_a)
print(f"8 modes: max |[a_k, a_q+] - delta_kq| < 1e-14: {np.max(np.abs(c_aad - np.eye(n8))) < 1e-14}")
print(f"         max |[a_k, a_q]| < 1e-14: {np.max(np.abs(c_aa)) < 1e-14}")
# and back: phi_j from the a's reproduces phi_j
phi_back = (u @ cf_a + u.conj() @ cf_ad)          # coefficient of phi_l in sum_k u_k a_k + c.c.
pi_back = (u @ cp_a + u.conj() @ cp_ad)
print(f"phi_j rebuilt from a_k, a_k+ equals phi_j (no Pi part) to 1e-14: "
      f"{np.max(np.abs(phi_back - np.eye(n8))) < 1e-14 and np.max(np.abs(pi_back)) < 1e-14}")
CHECK(np.max(np.abs(c_aad - np.eye(n8))) < 1e-14, "[a_k, a_q+] = delta_kq")
CHECK(np.max(np.abs(c_aa)) < 1e-14, "[a_k, a_q] = 0")
CHECK(np.max(np.abs(phi_back - np.eye(n8))) < 1e-14 and np.max(np.abs(pi_back)) < 1e-14,
      "the inversion is exact")

example("3.9", "Zero-point energy of a ring: mode sum and energy density")
print("  m = 1, a = 0.5:  E0 = (1/2) sum_k omega_k  against  L x eps_vac,  eps_vac = (1/2) int dk/(2 pi) omega(k)")
eps_vac = integrate.quad(lambda k: 0.5 * float(qft.lattice_kg_dispersion(k, 0.5, 1.0)) / (2 * np.pi),
                         -np.pi / 0.5, np.pi / 0.5, epsabs=1e-13, epsrel=1e-13, limit=200)[0]
print(f"  vacuum energy density eps_vac = {eps_vac:.10f}")
print("     N     L    E0 (eigenvalues)   sum of dispersion   L x eps_vac       difference")
diffs = []
for n in (16, 32, 64):
    length = n * 0.5
    e_ev = qft.chain_zero_point_energy(qft.lattice_kg_stiffness(n, 0.5, 1.0))
    kk = 2 * np.pi * np.arange(n) / length
    e_disp = 0.5 * float(np.sum(qft.lattice_kg_dispersion(kk, 0.5, 1.0)))
    diffs.append(e_ev - length * eps_vac)
    dtxt = f"{diffs[-1]:+.2e}" if abs(diffs[-1]) > 1e-12 else " < 1e-12"
    print(f"  {n:4d}  {length:4.0f}   {e_ev:.10f}      {e_disp:.10f}     {length * eps_vac:.10f}   {dtxt}")
    CHECK_CLOSE(e_ev, e_disp, 1e-12, f"N = {n}: eigenvalue sum = dispersion sum")
m_eff = 2 / 0.5 * math.asinh(0.5 / 2)
print(f"  m' = (2/a) asinh(ma/2) = {m_eff:.6f};  ratio of differences L = 8 -> 16: {diffs[1] / diffs[0]:.3e},"
      f"  e^(-8 m')/sqrt(2) = {math.exp(-m_eff * 8) / math.sqrt(2):.3e}")
CHECK(abs(diffs[0]) < 1e-3 and abs(diffs[1]) < 1e-6 and abs(diffs[2]) < 1e-9,
      "finite-size part shrinks exponentially")
CHECK(0.95 < (diffs[1] / diffs[0]) / (math.exp(-m_eff * 8) / math.sqrt(2)) < 1.0, "decay ~ L^{-1/2} e^{-m' L}")

example("3.10", "Heisenberg picture: a(t) = a e^{-i omega t}")
nm = 30
hosc = qft.chain_fock_hamiltonian(np.array([[4.0]]), nm)       # omega = 2
bq = ladder(nm)
t = 0.7
ut = linalg.expm(-1j * hosc * t)
a_t = ut.conj().T @ bq @ ut
dev_heis = np.max(np.abs(a_t - bq * np.exp(-2j * t)))
print(f"omega = 2, t = {t}: max |e^(iHt) a e^(-iHt) - a e^(-i omega t)| < 1e-13: {dev_heis < 1e-13}")
alpha = 1.5
nn = np.arange(nm)
coh = np.exp(-alpha**2 / 2) * alpha**nn / np.sqrt(special.factorial(nn))
phi_op = (bq + bq.T) / math.sqrt(2 * 2.0)
print("coherent state alpha = 1.5:   t    <phi(t)>     sqrt(2/omega) alpha cos(omega t)")
for tt in (0.0, 0.4, 0.7, 1.2):
    psi_t = linalg.expm(-1j * hosc * tt) @ coh
    val = float(np.real(np.vdot(psi_t, phi_op @ psi_t)))
    want = math.sqrt(2 / 2.0) * alpha * math.cos(2.0 * tt)
    print(f"                             {tt:.1f}   {val:+.8f}   {want:+.8f}")
    CHECK_CLOSE(val, want, 1e-12, f"coherent <phi({tt})> follows the classical wave")
CHECK(dev_heis < 1e-13, "a(t) = a e^{-i omega t}")

# ---------------------------------------------------------------------------
# 3.3  Fock space and particles
# ---------------------------------------------------------------------------

example("3.11", "Vacuum fluctuations of the chain")
phis3, pis3 = site_ops(3, 12, [om_site] * 3)
g = vec3[:, 0]
corr = np.array([[float(np.real(g @ (phis3[i] @ (phis3[j] @ g)))) for j in range(3)] for i in range(3)])
half_kinv = 0.5 * np.linalg.inv(sqk)
print("<0|phi_i phi_j|0> from the 1728-state ground vector:")
for i in range(3):
    print("   " + fmt(corr[i], "{:+.6f}"))
print("(1/2) K^(-1/2) = sum_k O_ik O_jk/(2 omega_k):")
for i in range(3):
    print("   " + fmt(half_kinv[i], "{:+.6f}"))
print(f"uncoupled sites: <phi_j^2> = 1/(2 Omega) = {1 / (2 * om_site):.6f}")
CHECK(np.max(np.abs(corr - half_kinv)) < 1e-6, "vacuum correlator = K^{-1/2}/2")
CHECK(np.allclose(half_kinv, (modes / (2 * w3)) @ modes.T, atol=1e-14), "K^{-1/2}/2 = sum_k O O/(2 omega)")

example("3.12", "The invariant measure d^3p/(2E)")
mass = 1.0
p = np.array([0.3, -0.4, 1.2])


def boosted(pvec, lam):
    e = math.sqrt(mass**2 + pvec @ pvec)
    return (lam @ np.concatenate(([e], pvec)))


print("m = 1, p = (0.3, -0.4, 1.2)")
for eta, direc in ((0.8, (0, 0, 1)), (1.3, (1, 1, 1))):
    lam = qft.boost_matrix(eta, direc)
    pp = boosted(p, lam)
    jac = np.zeros((3, 3))
    hstep = 1e-5
    for c in range(3):
        dp = np.zeros(3)
        dp[c] = hstep
        jac[:, c] = (boosted(p + dp, lam)[1:] - boosted(p - dp, lam)[1:]) / (2 * hstep)
    e_in = math.sqrt(mass**2 + p @ p)
    print(f"boost eta = {eta} along {direc}: E = {e_in:.6f}, E' = {pp[0]:.6f}, "
          f"det(dp'/dp) = {np.linalg.det(jac):.8f}, E'/E = {pp[0] / e_in:.8f}")
    CHECK_CLOSE(np.linalg.det(jac), pp[0] / e_in, 1e-8, f"Jacobian = E'/E, eta = {eta}")
    CHECK_CLOSE(qft.minkowski_dot(pp, pp), mass**2, 1e-12, "boosted momentum on shell")

example("3.13", "Two quanta: six symmetric states")
two = [nk for nk in itertools.product(range(3), repeat=3) if sum(nk) == 2]
two.sort(key=lambda nk: np.dot(nk, w3))
print("  (n1 n2 n3)   E0 + n.omega   nearest exact level   index")
for nk in two:
    e_f = e0_3 + np.dot(nk, w3)
    idx = int(np.argmin(np.abs(lev3[:40] - e_f)))
    print(f"   {nk[0]} {nk[1]} {nk[2]}       {e_f:.6f}       {lev3[idx]:.6f}          {idx}")
    CHECK(abs(lev3[idx] - e_f) < 1e-5, "two-quantum level %s present", str(nk))
print(f"count: bosons M(M+1)/2 = {3 * 4 // 2}, distinguishable M^2 = 9, fermions M(M-1)/2 = 3")
CHECK(len(two) == 3 * 4 // 2, "number of two-quantum Fock states = M(M+1)/2")
nmodes_big = 10
CHECK(sum(1 for nk in itertools.product(range(3), repeat=nmodes_big) if sum(nk) == 2)
      == math.comb(nmodes_big + 1, 2), "M = 10: C(M + 1, 2) two-quantum states")

example("3.14", "Counting quanta with the number operator")
ops_a = []
for k in range(3):
    ak = sum(modes[j, k] * (math.sqrt(w3[k] / 2) * phis3[j] + 1j * pis3[j] / math.sqrt(2 * w3[k]))
             for j in range(3))
    ops_a.append(ak)
print("  level   energy      <N> = sum_k <a_k+ a_k>    (n1 n2 n3) expected")
nvals = []
for i in range(8):
    v = vec3[:, i]
    occ = [float(np.vdot(ops_a[k] @ v, ops_a[k] @ v).real) for k in range(3)]
    nvals.append(sum(occ))
    e_f, nk = fock_list[i]
    print(f"  {i:4d}   {lev3[i]:.6f}   {sum(occ):.5f}  = " + " + ".join(f"{o:.5f}" for o in occ)
          + f"    {nk[0]} {nk[1]} {nk[2]}")
    CHECK(all(abs(occ[k] - nk[k]) < 1e-5 for k in range(3)), "level %d occupations = %s", i, str(nk))
CHECK(abs(nvals[0]) < 1e-6, "vacuum has no quanta")

example("3.15", "The complex field: particles and antiparticles")
nc, wc = 8, 1.0
hc = qft.chain_fock_hamiltonian(np.diag([wc * wc, wc * wc]), nc)        # phi_1, phi_2: two uncoupled modes
(ph1, ph2), (pp1, pp2) = site_ops(2, nc, [wc, wc])
qch = ph2 @ pp1 - ph1 @ pp2                                             # Q = i(phi* pi* - phi pi), phi = (phi_1 + i phi_2)/sqrt2
bc = ladder(nc)
b1, b2 = np.kron(bc, np.eye(nc)), np.kron(np.eye(nc), bc)
ac = (b1 + 1j * b2) / math.sqrt(2)
bbar = (b1 - 1j * b2) / math.sqrt(2)
q_ab = ac.conj().T @ ac - bbar.conj().T @ bbar
print(f"phi = (phi_1 + i phi_2)/sqrt2, omega = 1, {nc} levels per real mode")
print(f"Noether charge phi_2 pi_1 - phi_1 pi_2 equals a+a - b+b to 1e-14: {np.max(np.abs(qch - q_ab)) < 1e-14}")
vac = np.zeros(nc * nc)
vac[0] = 1.0
print("  state        energy   charge")
for name, st, e_want, q_want in (("|0>", vac, 1.0, 0.0),
                                 ("a+|0>", ac.conj().T @ vac, 2.0, 1.0),
                                 ("b+|0>", bbar.conj().T @ vac, 2.0, -1.0),
                                 ("a+ b+|0>", ac.conj().T @ (bbar.conj().T @ vac), 3.0, 0.0),
                                 ("a+ a+|0>", ac.conj().T @ (ac.conj().T @ vac), 3.0, 2.0)):
    st = st / np.linalg.norm(st)
    e_st = float(np.vdot(st, hc @ st).real)
    q_st = round(float(np.vdot(st, qch @ st).real), 9) + 0.0
    print(f"  {name:10s}   {e_st:.6f}   {q_st:+.6f}")
    CHECK_CLOSE(e_st, e_want, 1e-12, f"{name} energy")
    CHECK_CLOSE(q_st, q_want, 1e-12, f"{name} charge")
    CHECK(np.linalg.norm(qch @ st - q_want * st) < 1e-12, "%s is a charge eigenstate", name)
two = np.linalg.eigvalsh(qch[np.ix_(*(2 * [[i for i in range(nc * nc) if (i // nc) + (i % nc) == 2]]))])
print("charges of the three two-quantum states:", fmt(np.round(two, 6) + 0.0, "{:+.0f}"))
CHECK(np.allclose(two, [-2, 0, 2], atol=1e-12), "two quanta: charges -2, 0, +2")

# ---------------------------------------------------------------------------
# 3.4  The vacuum energy and the Casimir effect
# ---------------------------------------------------------------------------

example("3.16", "Vacuum energy density with a momentum cutoff")


def rho_closed(lam_, m_):
    if m_ == 0.0:
        return lam_**4 / (16 * math.pi**2)
    s = math.sqrt(lam_**2 + m_**2)
    return (lam_ * (2 * lam_**2 + m_**2) * s / 8 - m_**4 / 8 * math.asinh(lam_ / m_)) / (4 * math.pi**2)


print("  rho(Lambda, m) = int_{|p|<Lambda} d^3p/(2 pi)^3 E_p/2")
print("    Lambda   m   numeric        closed form    rho/(Lambda^4/16 pi^2)")
for lam_, m_ in ((1.0, 0.0), (10.0, 1.0), (100.0, 1.0)):
    num = integrate.quad(lambda q: q * q * math.sqrt(q * q + m_ * m_) / (4 * math.pi**2), 0, lam_,
                         epsabs=0, epsrel=1e-13)[0]
    cl = rho_closed(lam_, m_)
    print(f"    {lam_:6.0f}  {m_:3.0f}   {num:.6e}   {cl:.6e}   {cl / (lam_**4 / (16 * math.pi**2)):.8f}")
    CHECK_CLOSE(num, cl, 1e-11, f"rho closed form, Lambda = {lam_}, m = {m_}")
CHECK_CLOSE(rho_closed(100.0, 1.0) / (100.0**4 / (16 * math.pi**2)), 1 + 1 / 100.0**2, 1e-7,
            "rho ~ (Lambda^4 + m^2 Lambda^2)/(16 pi^2)")
dens_1d = integrate.quad(lambda k: 0.5 * abs(2 * math.sin(k / 2)) / (2 * math.pi), -math.pi, math.pi)[0]
print(f"  1D massless lattice, a = 1: (1/2) int_BZ dk/(2 pi) omega(k) = {dens_1d:.8f};  2/pi = {2 / math.pi:.8f}")
CHECK_CLOSE(dens_1d, 2 / math.pi, 1e-12, "1D lattice vacuum energy density 2/(pi a^2)")

example("3.17", "What normal ordering subtracts")
sym = 0.5 * (b6 @ b6.T + b6.T @ b6)
num_op = b6.T @ b6
print("nmax = 6, omega = 1")
print("diag (1/2)(a a+ + a+ a) =", fmt(np.diag(sym), "{:.1f}"))
print("diag :same: = a+ a      =", fmt(np.diag(num_op), "{:.1f}"))
print("difference              =", fmt(np.diag(sym - num_op), "{:.1f}"))
CHECK(np.allclose(np.diag(sym - num_op)[:-1], 0.5), "normal ordering removes 1/2 on every true level")
CHECK_CLOSE(np.diag(sym - num_op)[-1], -2.5, 1e-14, "truncation artefact on the top level -(nmax - 1)/2")

example("3.18", "The 1D Casimir energy with an exponential cutoff")
print("  L = 1: E(eps) = (1/2) sum (n pi/L) e^{-eps n pi/L}")
print("      eps        E(eps)          L/(2 pi eps^2)    E - L/(2 pi eps^2)   -pi/24 + (pi/2)(t^2/240 - t^4/6048)")
for eps in (0.1, 0.01, 0.001):
    e_cut = qft.casimir_cutoff_energy(1.0, eps)
    fin = qft.casimir_cutoff_finite_part(1.0, eps)
    tt = eps * math.pi
    pred = -math.pi / 24 + 0.5 * math.pi * (tt**2 / 240 - tt**4 / 6048)
    print(f"    {eps:6.3f}  {e_cut:14.6f}   {1 / (2 * math.pi * eps**2):14.6f}      {fin:+.8f}          {pred:+.8f}")
    CHECK_CLOSE(e_cut, 0.5 * math.pi * math.exp(tt) / math.expm1(tt) ** 2, 1e-9 * e_cut,
                f"eps = {eps}: sum vs (pi/2) e^t/(e^t - 1)^2")
    CHECK_CLOSE(fin, pred, 1e-8, f"eps = {eps}: finite part")
print(f"  -pi/24 = {-math.pi / 24:.8f}")

example("3.19", "A piston: the bulk term exerts no force")
ltot, epsp = 10.0, 0.01
print(f"  box of total length {ltot:.0f}, partition at L1, eps = {epsp}:  E(L1) + E(L - L1) - L/(2 pi eps^2)")
print("     L1     regulated sum      -pi/24 (1/L1 + 1/L2)     force, numeric    -(pi/24)(1/L1^2 - 1/L2^2)")
for l1 in (2.0, 3.0, 4.0, 5.0):
    def etot(x):
        return (qft.casimir_cutoff_energy(x, epsp) + qft.casimir_cutoff_energy(ltot - x, epsp)
                - ltot / (2 * math.pi * epsp**2))
    val = etot(l1)
    pred = -math.pi / 24 * (1 / l1 + 1 / (ltot - l1))
    hd = 1e-3
    force = round(-(etot(l1 + hd) - etot(l1 - hd)) / (2 * hd), 6) + 0.0
    fpred = round(-math.pi / 24 * (1 / l1**2 - 1 / (ltot - l1) ** 2), 6) + 0.0
    print(f"    {l1:4.1f}     {val:+.8f}          {pred:+.8f}            {force:+.6f}          {fpred:+.6f}")
    CHECK_CLOSE(val, pred, 2e-5, f"L1 = {l1}: piston energy")
    CHECK_CLOSE(force, fpred, 2e-5, f"L1 = {l1}: piston force")

example("3.20", "Zeta-function regularization")
z1, z3 = float(special.zeta(-1.0)), float(special.zeta(-3.0))
bern = {2: 1 / 6, 4: -1 / 30}            # exact Bernoulli numbers B_2, B_4
print(f"scipy zeta(-1) = {z1:.10f}   -B_2/2 = -1/12 = {-bern[2] / 2:.10f}")
for tt in (0.1, 0.01):
    nn_ = np.arange(1, int(80 / tt))
    s = float(np.sum(nn_ * np.exp(-nn_ * tt)))
    print(f"t = {tt}: sum n e^(-nt) - 1/t^2 = {s - 1 / tt**2:+.10f}   -1/12 + t^2/240 = {-1 / 12 + tt**2 / 240:+.10f}")
    CHECK_CLOSE(s - 1 / tt**2, -1 / 12 + tt**2 / 240 - tt**4 / 6048, 1e-9, f"t = {tt}: constant term -1/12")
print(f"(pi/(2L)) zeta(-1) at L = 1: {math.pi / 2 * z1:.8f} = -pi/24")
CHECK_CLOSE(z1, -1 / 12, 1e-14, "zeta(-1) = -1/12")
CHECK_CLOSE(z1, -bern[2] / 2, 1e-14, "zeta(-1) = -B_2/2")

example("3.21", "The lattice regulator")
print("  massless chain, a = 1, fixed ends, L = (N + 1)a")
print("      N      L       E0 (eigenvalues)   closed form      E0 - 2L/pi + 1/2     (that) x L")
for n in (10, 40, 160):
    length = n + 1.0
    e_lat = qft.casimir_lattice_energy(n)
    e_cot = (1 / math.tan(math.pi / (4 * length)) - 1) / 2
    cas = e_lat - 2 * length / math.pi + 0.5
    print(f"  {n:5d}  {length:5.0f}     {e_lat:12.7f}     {e_cot:12.7f}     {cas:+.7e}       {cas * length:+.7f}")
    CHECK_CLOSE(e_lat, e_cot, 1e-9, f"N = {n}: eigenvalue sum = (1/2)[cot(pi/(4L)) - 1]")
    CHECK_CLOSE(qft.casimir_lattice_closed_form(n), e_cot, 1e-12, f"N = {n}: module closed form")
print(f"  N = 160: -pi/24 - pi^3/(5760 L^2) = {-math.pi / 24 - math.pi**3 / (5760 * 161.0**2):+.7f}")
CHECK_CLOSE(cas * length, -math.pi / 24 - math.pi**3 / (5760 * length**2), 1e-10, "N = 160 finite part")

example("3.22", "Two regulators, one Casimir energy")
print("  L x (E - divergent terms):  lattice a = 1 against exponential cutoff eps = 0.05")
print("     L     lattice        prediction      cutoff         prediction")
for length in (10, 20, 40, 80):
    lat = (qft.casimir_lattice_energy(length - 1) - 2 * length / math.pi + 0.5) * length
    lat_p = -math.pi / 24 - math.pi**3 / (5760 * length**2) - math.pi**5 / (967680 * length**4)
    cut = qft.casimir_cutoff_finite_part(float(length), 0.05) * length
    tt = 0.05 * math.pi / length
    cut_p = -math.pi / 24 + 0.5 * math.pi * (tt**2 / 240 - tt**4 / 6048)
    print(f"    {length:3d}   {lat:+.8f}    {lat_p:+.8f}    {cut:+.8f}    {cut_p:+.8f}")
    CHECK_CLOSE(lat, lat_p, 1e-9, f"L = {length}: lattice")
    CHECK_CLOSE(cut, cut_p, 1e-8, f"L = {length}: cutoff")
CHECK(abs(lat - cut) < 2e-6, "the two regulators agree at L = 80")

example("3.23", "Restoring units")
hbarc_ev_m = qft.HBARC_MEV_FM * 1e6 * 1e-15        # eV m
length_m = 100e-9
e_cas = -math.pi * hbarc_ev_m / (24 * length_m)
f_cas = math.pi * hbarc_ev_m / (24 * length_m**2) * qft.EV     # newtons, magnitude
print(f"hbar c = {qft.HBARC_MEV_FM:.6f} MeV fm = {hbarc_ev_m * 1e9:.6f} eV nm")
print(f"L = 100 nm: E_Cas = -pi hbar c/(24 L) = {e_cas:.6f} eV,  |F| = pi hbar c/(24 L^2) = {f_cas * 1e12:.4f} pN")
CHECK_CLOSE(e_cas, -math.pi * 197.3269804 / (24 * 100), 1e-9, "E_Cas at 100 nm from hbar c = 197.327 eV nm")
CHECK_CLOSE(f_cas, math.pi * qft.HBAR * qft.C_LIGHT / (24 * length_m**2), 1e-9, "force in SI from hbar and c")

# ---------------------------------------------------------------------------
print("\n--- Exercise answers")

# Exercise 3.2: trace of K = sum of omega^2
print(f"3.2  sum omega_k^2 = {np.sum(w3**2):.6f} = Tr K = {np.trace(k3):.1f}")
CHECK_CLOSE(np.sum(w3**2), 6.0, 1e-13, "Ex 3.2 trace")

# Exercise 3.3: massive three-site chain, m = 1
k3m = qft.lattice_kg_stiffness(3, 1.0, 1.0, periodic=False)
w3m = np.sqrt(np.linalg.eigvalsh(k3m))
e0m = qft.chain_zero_point_energy(k3m)
print(f"3.3  m = 1: omega_k = {fmt(w3m)};  E0 = {e0m:.6f}")
CHECK(np.allclose(w3m, [math.sqrt(1 + 4 * math.sin(k * math.pi / 8) ** 2) for k in (1, 2, 3)], atol=1e-14),
      "Ex 3.3 omega_k^2 = m^2 + 4 sin^2(k pi/8)")
CHECK_CLOSE(e0m, 0.5 * sum(math.sqrt(1 + 4 * math.sin(k * math.pi / 8) ** 2) for k in (1, 2, 3)), 1e-13,
            "Ex 3.3 E0")
lvm = np.linalg.eigvalsh(qft.chain_fock_hamiltonian(k3m, 10))[:2]
print(f"     chain_fock_hamiltonian(K, 10): E0 = {lvm[0]:.6f}, E1 - E0 = {lvm[1] - lvm[0]:.6f}")
CHECK_CLOSE(lvm[0], e0m, 1e-6, "Ex 3.3 Fock ground state")
CHECK_CLOSE(lvm[1] - lvm[0], w3m[0], 1e-6, "Ex 3.3 first gap = omega_1")

# Exercise 3.5: three-site massive ring
kr3 = qft.lattice_kg_stiffness(3, 1.0, 1.0)
lv_r3 = np.linalg.eigvalsh(qft.chain_fock_hamiltonian(kr3, 10))[:6]
print(f"3.5  ring N = 3, m = 1: omega = {fmt(np.sqrt(np.linalg.eigvalsh(kr3)))};  levels {fmt(lv_r3)}")
CHECK(np.max(np.abs(lv_r3 - np.array([2.5, 3.5, 4.5, 4.5, 4.5, 5.5]))) < 1e-5, "Ex 3.5 levels 2.5, 3.5, 4.5 (x3), 5.5")

# Exercise 3.9: first ring mode with more than 1% lattice error
rel = [float(qft.lattice_kg_dispersion(2 * np.pi * n / 8.0, 0.5, 1.0)) / math.sqrt((2 * np.pi * n / 8.0) ** 2 + 1) - 1
       for n in range(1, 5)]
print("3.9  a = 0.5, L = 8: omega_lattice/E_p - 1 for n = 1..4: " + fmt(rel, "{:+.4f}"))
CHECK(abs(rel[0]) < 0.01 < abs(rel[1]), "Ex 3.9 n = 2 is the first beyond 1%")
CHECK_CLOSE(rel[0], -(2 * np.pi / 8) ** 4 * 0.25 / (24 * (1 + (2 * np.pi / 8) ** 2)), 2e-4, "Ex 3.9 -k^4a^2/(24 w^2)")

# Exercise 3.13: finite-size energy of a massive ring against the continuum Bessel sum
bessel = -(1.0 / math.pi) * sum(float(special.k1(n * 4.0)) / n for n in range(1, 40))
fs = {}
for n in (64, 256):
    a_ = 4.0 / n
    ev_ = integrate.quad(lambda k: 0.5 * float(qft.lattice_kg_dispersion(k, a_, 1.0)) / (2 * np.pi),
                         -np.pi / a_, np.pi / a_, epsabs=1e-13, epsrel=1e-13, limit=400)[0]
    fs[n] = qft.chain_zero_point_energy(qft.lattice_kg_stiffness(n, a_, 1.0)) - 4.0 * ev_
print(f"3.13 m = 1, L = 4: -(m/pi) sum K1(nmL)/n = {bessel:.8f};  lattice N = 64: {fs[64]:.8f},  N = 256: {fs[256]:.8f}")
CHECK(abs(fs[256] - bessel) < abs(fs[64] - bessel) and abs(fs[256] - bessel) < 5e-7,
      "Ex 3.13 lattice finite-size energy converges to the Bessel sum")
small = 1e-4
bsmall = -(small / math.pi) * sum(float(special.k1(n * small * 4.0)) / n for n in range(1, 200000))
CHECK(abs(bsmall / (-math.pi / 24) - 1) < 1e-3, "Ex 3.13 m -> 0 gives -pi/(6L) at L = 4")

# Exercise 3.17: Fock states with n quanta in M modes
cnt = sum(1 for nk in itertools.product(range(4), repeat=3) if sum(nk) == 3)
print(f"3.17 three quanta in three modes: {cnt} states = C(5, 3) = {math.comb(5, 3)}")
CHECK(cnt == math.comb(5, 3) == 10, "Ex 3.17 count")

# Exercise 3.20: Planck cutoff against the observed dark energy
G = 6.67430e-11
mpc = 3.0856775814913673e22
h0 = 67.4e3 / mpc
omega_l = 0.685
rho_si = omega_l * 3 * h0**2 / (8 * math.pi * G) * qft.C_LIGHT**2        # J/m^3
hbarc_j_m = qft.HBAR * qft.C_LIGHT
rho_gev4 = rho_si * hbarc_j_m**3 / (1e9 * qft.EV) ** 4
mpl_gev = math.sqrt(qft.HBAR * qft.C_LIGHT / G) * qft.C_LIGHT**2 / (1e9 * qft.EV)
rho_pl = mpl_gev**4 / (16 * math.pi**2)
print(f"3.20 rho_Lambda = {rho_si:.3e} J/m^3 = ({rho_gev4 ** 0.25 * 1e12:.2f} meV)^4;  M_Pl = {mpl_gev:.4e} GeV")
print(f"     M_Pl^4/(16 pi^2) = {rho_pl:.2e} GeV^4;  ratio 10^{math.log10(rho_pl / rho_gev4):.1f}")
CHECK_CLOSE(mpl_gev, 1.220890e19, 1e-5, "Ex 3.20 Planck mass (CODATA 1.220890e19 GeV)")
CHECK(2.2 < rho_gev4 ** 0.25 * 1e12 < 2.3, "Ex 3.20 rho_Lambda^(1/4) about 2.2-2.3 meV")
CHECK(120 < math.log10(rho_pl / rho_gev4) < 121.5, "Ex 3.20 about 120 orders")

# Exercise 3.23: sharp cutoff
avg = integrate.quad(lambda f: (f * f - f) / 2, 0, 1)[0]
print(f"3.23 average over f of (f^2 - f)/2 = {avg:.10f} = -1/12")
CHECK_CLOSE(avg, -1 / 12, 1e-14, "Ex 3.23 average")
for x in (100.0, 100.25, 100.5):
    nmax_ = math.floor(x)
    f = x - nmax_
    s_ = nmax_ * (nmax_ + 1) / 2
    rem = s_ - x * x / 2
    want = x * (0.5 - f) + (f * f - f) / 2
    print(f"     x = {x:6.2f}: sum_(n<=x) n - x^2/2 = {rem:+.4f} = x(1/2 - f) + (f^2 - f)/2 = {want:+.4f}")
    CHECK_CLOSE(rem, want, 1e-9, f"Ex 3.23 sharp cutoff at x = {x}")

# Exercise 3.24: zeta(-3)
print(f"3.24 scipy zeta(-3) = {z3:.10f};  -B_4/4 = 1/120 = {-bern[4] / 4:.10f}")
CHECK_CLOSE(z3, 1 / 120, 1e-14, "Ex 3.24 zeta(-3) = 1/120")
CHECK_CLOSE(z3, -bern[4] / 4, 1e-14, "Ex 3.24 zeta(-3) = -B_4/4")

# Exercise 3.25: Gaussian cutoff has the same finite part
for tt in (0.01, 0.003):
    nn_ = np.arange(1, int(10 / tt))
    sg = float(np.sum(nn_ * np.exp(-(nn_ * tt) ** 2)))
    print(f"3.25 t = {tt}: sum n e^(-(nt)^2) - 1/(2t^2) = {sg - 1 / (2 * tt**2):+.8f}")
    CHECK_CLOSE(sg - 1 / (2 * tt**2), -1 / 12 - tt**2 / 120, 1e-9, f"Ex 3.25 Gaussian cutoff t = {tt}")

# Exercise 3.26: periodic ring, N = 160
n = 160
e_ring = qft.chain_zero_point_energy(qft.lattice_kg_stiffness(n, 1.0, 0.0))
c_ring = (e_ring - 2 * n / math.pi) * n
print(f"3.26 ring N = L = 160: E0 = {e_ring:.7f} = cot(pi/320) = {1 / math.tan(math.pi / 320):.7f};"
      f"  L (E0 - 2L/pi) = {c_ring:.6f}  (-pi/6 = {-math.pi / 6:.6f})")
CHECK_CLOSE(e_ring, 1 / math.tan(math.pi / (2 * n)), 1e-9, "Ex 3.26 ring sum = cot(pi/(2N))")
CHECK_CLOSE(c_ring, -math.pi / 6 - math.pi**3 / (360 * n**2), 1e-9, "Ex 3.26 ring Casimir coefficient")

# Exercise 3.27: 1 micron in eV against k_B T
e_um = -math.pi * qft.HBARC_MEV_FM * 1e6 / (24 * 1e9)
kt = qft.K_B * 300 / qft.EV
print(f"3.27 -pi hbar c/(24 L) at L = 1 um = {e_um:.6f} eV;  k_B T at 300 K = {kt:.6f} eV")
CHECK_CLOSE(e_um, -math.pi * 0.19732698 / 24, 1e-8, "Ex 3.27 Casimir energy at 1 um")
CHECK_CLOSE(kt, 0.025852, 1e-6, "Ex 3.27 k_B T at 300 K")

sys.exit(book_finish(3))
