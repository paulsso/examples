"""ch11.py - the worked examples of Chapter 11, Anomalies, Instantons and Topology.

Natural units hbar = c = 1. Minkowski metric (+, -, -, -) with
gamma5 = i g0 g1 g2 g3 and eps^{0123} = +1 (the quantum field theory book's
convention) for the anomaly; Euclidean signature, eps_{1234} = +1, for the
index; hbar = m = 1 for the double well; MeV and eV for the pion; radians for
lattice link angles (lattice units). Every number the chapter quotes is printed
here and checked against an independent value: a hand computation, a closed
form, a second method or a literature constant.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qfd

import itertools
from fractions import Fraction
from scipy import integrate, linalg, optimize
from scipy import constants as sc

PI = math.pi


def r8(x):
    """Round to 8 significant digits, the most the chapter prints."""
    return float(f"{float(x):.8g}")


def sz(x, digits=4):
    """Format with a sign, never printing -0.0000."""
    v = round(float(x), digits) + 0.0
    return f"{v:+.{digits}f}"


def tiny(x, bound=1e-12):
    """Print a round-off-sized number as a bound, so the output is platform independent."""
    return f"< {bound:.0e}" if abs(x) < bound else f"{x:.1e}"


def quad(f, a, b, **kw):
    kw.setdefault("epsabs", 0)
    kw.setdefault("epsrel", 1e-12)
    kw.setdefault("limit", 400)
    return integrate.quad(f, a, b, **kw)[0]


# --- Dirac matrices: Dirac representation, metric (+,-,-,-) -------------------
S1 = np.array([[0, 1], [1, 0]], dtype=complex)
S2 = np.array([[0, -1j], [1j, 0]], dtype=complex)
S3 = np.array([[1, 0], [0, -1]], dtype=complex)
I2, Z2 = np.eye(2), np.zeros((2, 2))
G0 = np.block([[I2, Z2], [Z2, -I2]]).astype(complex)
GI = [np.block([[Z2, s], [-s, Z2]]) for s in (S1, S2, S3)]
GAMMA = [G0] + GI
G5 = 1j * G0 @ GI[0] @ GI[1] @ GI[2]
SIGMA = [np.block([[s, Z2], [Z2, s]]) for s in (S1, S2, S3)]
METRIC = np.diag([1.0, -1.0, -1.0, -1.0])


def levi_civita(n):
    """Totally antisymmetric symbol with eps[0, 1, ..., n-1] = +1, by counting inversions."""
    eps = np.zeros((n,) * n)
    for p in itertools.permutations(range(n)):
        inv = sum(1 for i in range(n) for j in range(i + 1, n) if p[i] > p[j])
        eps[p] = (-1) ** inv
    return eps


EPS4 = levi_civita(4)


def bar(psi):
    return psi.conj() @ G0


def expm_g5(alpha):
    """exp(i alpha gamma5) = cos(alpha) + i sin(alpha) gamma5, since gamma5^2 = 1."""
    return math.cos(alpha) * np.eye(4) + 1j * math.sin(alpha) * G5


# ---------------------------------------------------------------- 11.1.1
example("11.1", "A chiral rotation of the bilinears")
rng = np.random.default_rng(2026)
psi = rng.normal(size=4) + 1j * rng.normal(size=4)
chi = rng.normal(size=4) + 1j * rng.normal(size=4)
alpha = 0.3
U5 = expm_g5(alpha)
psi_r, chi_r = U5 @ psi, U5 @ chi
dv = max(abs(bar(chi_r) @ g @ psi_r - bar(chi) @ g @ psi) for g in GAMMA)
da = max(abs(bar(chi_r) @ g @ G5 @ psi_r - bar(chi) @ g @ G5 @ psi) for g in GAMMA)
S = (bar(psi) @ psi).real
P = (bar(psi) @ (1j * G5) @ psi).real
S_r = (bar(psi_r) @ psi_r).real
P_r = (bar(psi_r) @ (1j * G5) @ psi_r).real
print(f"psi -> exp(i alpha gamma5) psi, alpha = {alpha}:")
print(f"  max change of chibar gamma^mu psi:        {tiny(dv)}")
print(f"  max change of chibar gamma^mu gamma5 psi: {tiny(da)}")
print(f"  psibar psi: {S:.6f} -> {S_r:.6f}   cos(2a) S + sin(2a) P = {math.cos(2*alpha)*S + math.sin(2*alpha)*P:.6f}")
print(f"  psibar i gamma5 psi: {P:.6f} -> {P_r:.6f}   cos(2a) P - sin(2a) S = {math.cos(2*alpha)*P - math.sin(2*alpha)*S:.6f}")
print(f"  S^2 + P^2: {S*S + P*P:.6f} -> {S_r*S_r + P_r*P_r:.6f}")
CHECK(np.allclose(G5 @ G5, np.eye(4)) and all(np.allclose(G5 @ g, -g @ G5) for g in GAMMA),
      "gamma5^2 = 1 and gamma5 anticommutes with every gamma^mu")
CHECK(dv < 1e-12, "the vector bilinear (and so the massless kinetic term) is chirally invariant")
CHECK(da < 1e-12, "the axial bilinear is chirally invariant")
CHECK_CLOSE(S_r, math.cos(2 * alpha) * S + math.sin(2 * alpha) * P, 1e-12, "mass term rotates by 2 alpha")
CHECK_CLOSE(P_r, math.cos(2 * alpha) * P - math.sin(2 * alpha) * S, 1e-12, "pseudoscalar rotates by -2 alpha")
CHECK_CLOSE(S_r**2 + P_r**2, S**2 + P**2, 1e-12, "S^2 + P^2 is invariant")
# vector (U(1)) rotation leaves everything invariant
psi_v = np.exp(0.7j) * psi
CHECK_CLOSE((bar(psi_v) @ psi_v).real, S, 1e-12, "a vector phase leaves the mass term alone")


# ---------------------------------------------------------------- 11.1.1
example("11.2", "Shifting a linearly divergent integral")
a = 0.3


def g1(x):
    return x / math.sqrt(x * x + 1)


print(f"1D: int_-L^L [g(x + a) - g(x)] dx, g = x/sqrt(x^2 + 1), a = {a}; surface term a[g(+inf) - g(-inf)] = {2*a}")
for L in (10.0, 100.0, 1000.0):
    v = quad(lambda x: g1(x + a) - g1(x), -L, L)
    # closed form: [sqrt((x+a)^2+1) - sqrt(x^2+1)] between -L and L
    cf = (math.sqrt((L + a) ** 2 + 1) - math.sqrt(L * L + 1)) - (math.sqrt((a - L) ** 2 + 1) - math.sqrt(L * L + 1))
    print(f"  L = {L:6.0f}: {v:.8f}")
    CHECK_CLOSE(v, cf, 1e-9, "1D shifted integral against its antiderivative")
CHECK(abs(quad(lambda x: g1(x + a) - g1(x), -1000, 1000) - 2 * a) < 1e-6, "1D shift -> 2a")


def shift4(K, a, m=1.0):
    """int_{|k|<K} d^4k f^0(k + a e0), f^mu = k^mu/(k^2 + m^2)^2 (Euclidean); the unshifted
    integral vanishes by symmetry. The 3D transverse integral is done in closed form."""
    def inner(k0):
        R2 = K * K - (k0 - a) ** 2
        if R2 <= 0:
            return 0.0
        R, c = math.sqrt(R2), k0 * k0 + m * m
        return k0 * 2 * PI * (math.atan(R / math.sqrt(c)) / math.sqrt(c) - R / (R2 + c))
    return quad(inner, a - K, a + K, points=[0.0], epsrel=1e-10)


print(f"4D: int_(|k|<K) d^4k [f^0(k + a) - f^0(k)], f^mu = k^mu/(k^2 + 1)^2; surface term pi^2 a/2 = {PI*PI*a/2:.6f}")
vals4 = []
for K in (10.0, 100.0, 1000.0):
    v = shift4(K, a)
    vals4.append(v)
    print(f"  K = {K:6.0f}: {v:.6f}")
CHECK_CLOSE(vals4[-1], PI**2 * a / 2, 1e-5, "4D shift -> pi^2 a / 2, independent of the cutoff")
CHECK(abs(vals4[0] - PI**2 * a / 2) > abs(vals4[1] - PI**2 * a / 2) > abs(vals4[2] - PI**2 * a / 2),
      "4D shift converges as K grows")
# the surface integral of k^0 k^0/K^4 over S^3 of radius K: a K^3 * 2 pi^2 * <khat_0^2> / K^3 with <khat0^2> = 1/4
khat = rng.normal(size=(200000, 4))
khat /= np.linalg.norm(khat, axis=1)[:, None]
CHECK(abs(np.mean(khat[:, 0] ** 2) - 0.25) < 0.005, "<khat_0^2> = 1/4 on S^3 (Monte Carlo)")


# ---------------------------------------------------------------- 11.1.1
example("11.3", "The gamma5 trace and F Ftilde")
trace_ok = 0
for mu, nu, rho, sig in itertools.product(range(4), repeat=4):
    t = np.trace(GAMMA[mu] @ GAMMA[nu] @ GAMMA[rho] @ GAMMA[sig] @ G5)
    trace_ok += abs(t - (-4j) * EPS4[mu, nu, rho, sig]) < 1e-12
Evec = np.array([0.3, -1.2, 0.5])
Bvec = np.array([0.7, 0.4, -0.9])
Fup = np.zeros((4, 4))           # F^{mu nu}: F^{i0} = E^i, F^{ij} = -eps_ijk B^k
eps3 = levi_civita(3)
for i in range(3):
    Fup[i + 1, 0], Fup[0, i + 1] = Evec[i], -Evec[i]
    for j in range(3):
        Fup[i + 1, j + 1] = -np.einsum("k,k", eps3[i, j], Bvec)
Fdn = METRIC @ Fup @ METRIC
Ftil_up = 0.5 * np.einsum("mnrs,rs->mn", EPS4, Fdn)
FFt = np.einsum("mn,mn", Fdn, Ftil_up)
FF = np.einsum("mn,mn", Fdn, Fup)
epsFF = np.einsum("mnrs,mn,rs", EPS4, Fdn, Fdn)
EB = float(Evec @ Bvec)
print(f"Tr(g^mu g^nu g^rho g^sigma g5) = -4i eps^(mu nu rho sigma), eps^0123 = +1: {trace_ok} of 256 index sets")
print(f"E = (0.3, -1.2, 0.5), B = (0.7, 0.4, -0.9): E.B = {EB:.4f}")
print(f"  F_mn F^mn = {FF:.4f}   2(B^2 - E^2) = {2*(Bvec@Bvec - Evec@Evec):.4f}")
print(f"  F_mn Ftilde^mn = {FFt:.4f}   -4 E.B = {-4*EB:.4f}   eps FF = {epsFF:.4f}")
CHECK(trace_ok == 256, "all 256 gamma5 traces equal -4i eps")
CHECK_CLOSE(np.trace(G0 @ GI[0] @ GI[1] @ GI[2] @ G5).imag, -4.0, 1e-12, "Tr g0 g1 g2 g3 g5 = -4i directly")
CHECK_CLOSE(FF, 2 * (Bvec @ Bvec - Evec @ Evec), 1e-12, "F F = 2(B^2 - E^2)")
CHECK_CLOSE(FFt, -4 * EB, 1e-12, "F Ftilde = -4 E.B for eps^0123 = +1")
CHECK_CLOSE(epsFF, 2 * FFt, 1e-12, "eps FF = 2 F Ftilde")


# ---------------------------------------------------------------- 11.1.2
def ring_charge(phi, occupied_max, eps=1e-5, sign=+1, nmax=3000000, label=False):
    """Regulated charge sum_n (occ_n - 1/2) reg_n of one chirality on a ring.
    Levels E_n = sign*(n + phi) in units of 2 pi / L. occupied: n <= occupied_max
    (sign = +1) or n >= occupied_max (sign = -1). reg = exp(-eps|E_n|) (energy)
    or exp(-eps|n|) (label)."""
    n = np.arange(-nmax, nmax + 1)
    E = sign * (n + phi)
    occ = (n <= occupied_max) if sign > 0 else (n >= occupied_max)
    reg = np.exp(-eps * np.abs(n)) if label else np.exp(-eps * np.abs(E))
    return float(np.sum((occ - 0.5) * reg))


def vac_occupied(phi):
    """Highest occupied label of the instantaneous right-mover vacuum: all n with n + phi < 0."""
    return math.ceil(-phi) - 1


example("11.4", "Spectral flow on a ring")
print("right movers E_n = (2 pi/L)(n + Phi), left movers E_n = -(2 pi/L)(n + Phi); regulator exp(-eps|E|), eps = 1e-5")
print("  Phi    Q_R(evolved)  Q_L(evolved)  Q = Q_R + Q_L  Q5 = Q_R - Q_L   Q_R(vacuum at Phi)")
flow = []
for phi in (0.25, 0.5, 0.75, 1.25, 1.5, 1.75, 2.25):
    qr = ring_charge(phi, -1)            # the state that started as the Phi -> 0+ vacuum: n <= -1 filled
    ql = ring_charge(phi, 0, sign=-1)    # left movers: E_n = -(n + Phi) < 0 for n >= 0, filled
    qv = ring_charge(phi, vac_occupied(phi))
    flow.append((phi, qr, ql, qv))
    print(f"  {phi:4.2f}  {sz(qr)}       {sz(ql)}       {sz(qr+ql)}        {sz(qr-ql)}          {sz(qv)}")
for phi, qr, ql, qv in flow:
    CHECK_CLOSE(qr, phi - 0.5, 1e-3, "evolved Q_R = Phi - 1/2 (Hurwitz zeta(0, Phi) = 1/2 - Phi)")
    CHECK_CLOSE(ql, 0.5 - phi, 1e-3, "evolved Q_L = 1/2 - Phi")
    CHECK_CLOSE(qr + ql, 0.0, 1e-9, "vector charge conserved")
    CHECK_CLOSE(qv, (phi - math.floor(phi)) - 0.5, 1e-4, "vacuum Q_R is the periodic sawtooth")
CHECK_CLOSE(flow[5][1] - flow[2][1], 1.0, 1e-3, "Q_R grows by one per flux quantum")
CHECK_CLOSE((flow[5][1] - flow[5][2]) - (flow[2][1] - flow[2][2]), 2.0, 2e-3, "Q5 grows by two per flux quantum")


example("11.5", "One regulator, one symmetry")
print("  Phi    energy regulator: Q_R(vacuum)  Q_R(evolved)    label regulator: Q_R(vacuum)  Q_R(evolved)")
regs = []
for phi in (0.25, 0.75, 1.25, 1.75):
    ev = ring_charge(phi, vac_occupied(phi))
    ee = ring_charge(phi, -1)
    lv = ring_charge(phi, vac_occupied(phi), label=True)
    le = ring_charge(phi, -1, label=True)
    regs.append((phi, ev, ee, lv, le))
    print(f"  {phi:4.2f}            {sz(ev)}         {sz(ee)}                    {sz(lv)}        {sz(le)}")
CHECK(abs(regs[2][1] - regs[0][1]) < 1e-6 and abs(regs[3][1] - regs[1][1]) < 1e-6,
      "energy regulator: the vacuum is the same at Phi and Phi + 1 (large gauge invariance)")
CHECK(abs(regs[2][2] - regs[0][2] - 1) < 1e-3, "energy regulator: the evolved Q_R grows by 1 (anomaly)")
CHECK(all(abs(r[4] + 0.5) < 1e-3 for r in regs), "label regulator: the evolved Q_R stays -1/2 (conserved)")
CHECK(abs(regs[2][3] - regs[0][3] + 1) < 1e-3, "label regulator: vacuum at Phi + 1 differs by one unit")


example("11.6", "The lowest Landau level is chiral")
x, h = qfd.grid(2000, 24.0)
qB = 1.0
H_perp = 2 * qfd.fd_hamiltonian(0.5 * (qB * x) ** 2, h)   # p_x^2 + (qB x)^2
lev = linalg.eigh_tridiagonal(np.diag(H_perp), np.diag(H_perp, 1), eigvals_only=True,
                              select="i", select_range=(0, 2))
print(f"p_x^2 + (qB x)^2, qB = 1, finite differences: {lev[0]:.5f}, {lev[1]:.5f}, {lev[2]:.5f}   [(2n+1)|qB|: 1, 3, 5]")
print(f"  (sigma.pi)^2 = that - qB sigma_z: sigma_z = +1: {lev[0]-1:.5f}, {lev[1]-1:.5f}, {lev[2]-1:.5f};"
      f" sigma_z = -1: {lev[0]+1:.5f}, {lev[1]+1:.5f}, {lev[2]+1:.5f}")
alpha_z = G0 @ GI[2]
dz = np.max(np.abs(alpha_z - G5 @ SIGMA[2]))
print(f"  alpha_z = gamma5 Sigma_z: max difference {tiny(dz)}  -> on the LLL (Sigma_z = +1) H = gamma5 p_z")
eE, eB = 0.2, 1.0
rate = 2 * (eE / (2 * PI)) * (eB / (2 * PI))
print(f"  eE = {eE}, eB = {eB}: dQ5/dt per volume = 2 (eE/2pi)(eB/2pi) = {rate:.7f}   (e^2/8pi^2)|F Ftilde| = {4*eE*eB/(8*PI*PI):.7f}")
CHECK_CLOSE(lev[0], 1.0, 1e-4, "LLL of the transverse oscillator: |qB|")
CHECK_CLOSE(lev[1], 3.0, 1e-4, "first excited: 3|qB|")
CHECK_CLOSE(lev[2], 5.0, 1e-4, "second excited: 5|qB|")
CHECK(dz < 1e-12, "alpha_z = gamma5 Sigma_z")
CHECK_CLOSE(rate, eE * eB / (2 * PI**2), 1e-12, "rate = e^2 E B / 2 pi^2")
CHECK_CLOSE(rate, 4 * eE * eB / (8 * PI**2), 1e-12, "rate = (e^2/8 pi^2) |F Ftilde| with |F Ftilde| = 4EB")


# ---------------------------------------------------------------- 11.1.3
def landau_trace(t, eB, chir, nmax=200000):
    """Per-area trace of exp(-t (iDslash)^2) for one 2D chirality in a constant field:
    levels 2 eB n (chir = +1, n >= 0) or 2 eB (n + 1) (chir = -1), each eB/2pi per area."""
    n = np.arange(nmax)
    lv = 2 * eB * n if chir > 0 else 2 * eB * (n + 1)
    return eB / (2 * PI) * float(np.sum(np.exp(-t * lv)))


example("11.7", "The regulated Jacobian in two dimensions")
eB = 1.0
print("2D, constant eB = 1: per-area traces of exp(-t (iDslash)^2) by chirality (sums over Landau levels)")
print("     t       chirality +     chirality -     difference      free 1/(4 pi t)")
for t in (0.01, 0.1, 1.0, 10.0):
    tp, tm = landau_trace(t, eB, +1), landau_trace(t, eB, -1)
    print(f"  {t:6.2f}   {tp:12.6f}   {tm:12.6f}   {tp-tm:12.8f}   {1/(4*PI*t):12.6f}")
    CHECK_CLOSE(tp - tm, eB / (2 * PI), 1e-10, "chiral trace = eB/2pi for every t")
    CHECK_CLOSE(tp, eB / (2 * PI) / (1 - math.exp(-2 * eB * t)), 1e-10, "chirality + trace: geometric series")
    if t <= 0.01:
        CHECK_CLOSE(tp - 1 / (4 * PI * t), eB / (4 * PI), 2e-3, "small t: free heat kernel + eB/4pi")


example("11.8", "The four-dimensional index from two Landau problems")
N12, N34 = 2, 3
eB12, eB34 = 1.0, 0.5
A12, A34 = 2 * PI * N12 / eB12, 2 * PI * N34 / eB34
Fe = np.zeros((4, 4))
Fe[0, 1], Fe[1, 0] = eB12, -eB12
Fe[2, 3], Fe[3, 2] = eB34, -eB34
top = np.einsum("mnrs,mn,rs", EPS4, Fe, Fe) / (32 * PI**2) * A12 * A34
print(f"Euclidean T^4, fluxes N12 = {N12}, N34 = {N34}: (e^2/32pi^2) int eps FF d^4x = {top:.8f}")
print("     t      Tr gamma5 exp(-t Dslash^2)  (gamma5 = s12 s34, levels add)")
for t in (0.05, 0.5, 5.0):
    tot = 0.0
    for s1, s2 in itertools.product((+1, -1), repeat=2):
        tot += s1 * s2 * landau_trace(t, eB12, s1) * A12 * landau_trace(t, eB34, s2) * A34
    print(f"  {t:5.2f}      {tot:.8f}")
    CHECK_CLOSE(tot, N12 * N34, 1e-8, "4D index = N12 N34 at every t")
CHECK_CLOSE(top, N12 * N34, 1e-12, "(e^2/32 pi^2) int eps F F = N12 N34")


# ---------------------------------------------------------------- 11.2.1
example("11.9", "The colour factor and the two-photon amplitude")
Qu, Qd = Fraction(2, 3), Fraction(-1, 3)
fac = Qu**2 - Qd**2
print(f"Q_u^2 - Q_d^2 = {Qu**2} - {Qd**2} = {fac};  N_c (Q_u^2 - Q_d^2) = N_c/3;  N_c Tr(t3 Q^2) = N_c/6")
m, f = qfd.M_PI0_MEV, qfd.F_PI_MEV
k1 = m / 2 * np.array([1, 0, 0, 1.0])
k2 = m / 2 * np.array([1, 0, 0, -1.0])
pols = [np.array([0, 1, 0, 0.0]), np.array([0, 0, 1, 0.0])]
k1d, k2d = METRIC @ k1, METRIC @ k2
polsum = 0.0
for e1, e2 in itertools.product(pols, repeat=2):
    amp = np.einsum("mnrs,m,n,r,s", EPS4, METRIC @ e1, METRIC @ e2, k1d, k2d)
    polsum += amp**2
gcoup = qfd.ALPHA * 3 / (3 * PI * f)        # alpha N_c / (3 pi f_pi), N_c = 3
gamma_pol = 0.5 * (1 / (2 * m)) * (1 / (8 * PI)) * gcoup**2 * polsum * 1e6
print(f"sum over photon polarizations |eps k1 k2 e1 e2|^2 = {polsum/m**4:.6f} m^4   (m^4/2)")
print(f"g = alpha N_c/(3 pi f_pi) = {gcoup*1e3:.6f} GeV^-1;  Gamma = (1/2)(1/2m)(1/8pi) g^2 sum = {gamma_pol:.4f} eV")
print(f"closed form alpha^2 m^3/(64 pi^3 f^2): {qfd.pi0_two_photon_width(3):.4f} eV")
CHECK(fac == Fraction(1, 3), "Q_u^2 - Q_d^2 = 1/3")
CHECK_CLOSE(polsum / m**4, 0.5, 1e-12, "polarization sum = m^4/2")
CHECK_CLOSE(gamma_pol, qfd.pi0_two_photon_width(3), 1e-10, "width from the amplitude = closed form")
CHECK_CLOSE(gamma_pol, gcoup**2 * m**3 / (64 * PI) * 1e6, 1e-10, "Gamma = g^2 m^3 / 64 pi")


example("11.10", "The width against the number of colours")
meas, err = qfd.PI0_WIDTH_MEASURED_EV, 0.12
widths = qfd.pi0_two_photon_width(np.arange(1, 6))
print(f"m_pi0 = {m} MeV, f_pi = {f} MeV, 1/alpha = {1/qfd.ALPHA:.6f}; PrimEx-II: {meas:.2f} +- {err:.2f} eV")
print("  N_c   Gamma (eV)   (Gamma - measured)/error")
for nc, w in zip(range(1, 6), widths):
    print(f"   {nc}    {w:8.4f}      {(w - meas)/err:+8.2f}")
hbar_evs = sc.hbar / sc.e
tau_part = hbar_evs / widths[2]
print(f"  partial lifetime hbar/Gamma(N_c = 3) = {tau_part:.4e} s")
closed3 = qfd.ALPHA**2 * m**3 / (64 * PI**3 * f**2) * 1e6
CHECK_CLOSE(widths[2], closed3, 1e-12, "N_c = 3 width = alpha^2 m^3/(64 pi^3 f^2)")
CHECK_CLOSE(r8(widths[2]), 7.7796344, 1e-7, "N_c = 3: 7.7796 eV (THEORY.md)")
CHECK_CLOSE(r8(widths[0]), r8(closed3 / 9), 1e-7, "N_c = 1: one ninth")
CHECK(all(abs(widths[k] - closed3 * ((k + 1) / 3) ** 2) < 1e-12 for k in range(5)), "Gamma ~ N_c^2")
CHECK(abs(widths[2] - meas) < err, "N_c = 3 inside the measurement")
CHECK(all(abs(w - meas) > 5 * err for i, w in enumerate(widths) if i != 2), "other N_c excluded by > 5 errors")
CHECK_CLOSE(tau_part, 6.582119569e-16 / widths[2], 1e-9, "hbar = 6.582119569e-16 eV s")


# ---------------------------------------------------------------- 11.2.2
example("11.11", "The anomaly coefficient of a gauge group")


def dsym(T):
    """A^{abc} = Tr(T^a {T^b, T^c}) for a set of generators."""
    TT = np.einsum("bij,cjk->bcik", T, T)
    anti = TT + TT.transpose(1, 0, 2, 3)
    return np.einsum("aki,bcik->abc", T, anti)


T2 = qfd.sun_generators(2)
T3 = qfd.gell_mann_matrices() / 2
T3bar = -T3.conj()
A2, A3, A3b = dsym(T2), dsym(T3), dsym(T3bar)
print(f"SU(2) doublet:  max |Tr(T^a{{T^b,T^c}})| = {tiny(np.max(np.abs(A2)))}")
print(f"SU(3) triplet:  Tr(T1{{T1,T8}}) = {A3[0,0,7].real:.6f}  Tr(T8{{T8,T8}}) = {A3[7,7,7].real:.6f}"
      f"  max = {np.max(np.abs(A3)):.6f}")
print(f"SU(3) antitriplet: Tr(T1{{T1,T8}}) = {A3b[0,0,7].real:.6f};  triplet + antitriplet: max = {tiny(np.max(np.abs(A3 + A3b)))}")
CHECK(np.max(np.abs(A2)) < 1e-12, "SU(2) has no cubic anomaly")
CHECK_CLOSE(A3[0, 0, 7].real, 1 / (2 * math.sqrt(3)), 1e-12, "Tr(T1{T1,T8}) = d_118/2 = 1/(2 sqrt 3)")
CHECK_CLOSE(A3[7, 7, 7].real, -1 / (2 * math.sqrt(3)), 1e-12, "Tr(T8{T8,T8}) = d_888/2 = -1/(2 sqrt 3)")
CHECK_CLOSE(np.max(np.abs(A3)), 1 / (2 * math.sqrt(3)), 1e-12, "largest SU(3) coefficient")
CHECK(np.max(np.abs(A3 + A3b)) < 1e-12, "3 + 3bar: vectorlike, anomaly free")
# SU(2) pseudo-real: sigma_2 T sigma_2 = -T*
CHECK(all(np.allclose(S2 @ t @ S2, -t.conj()) for t in T2), "SU(2) doublet is pseudo-real")


example("11.12", "One Standard-Model generation")
sums = qfd.sm_anomaly_sums()
print("left-handed Weyl fields (name, colours, SU(2) dim, Y), Q = T3 + Y:")
print("  " + ", ".join(f"{n}({c},{w},{y})" for n, c, w, y in qfd.SM_GENERATION))
terms = [(n, c * w * y**3) for n, c, w, y in qfd.SM_GENERATION]
print("  Sum Y^3 term by term: " + " + ".join(f"({t})" for _, t in terms) + f" = {sum(t for _, t in terms)}")
print("  " + ", ".join(f"{k}: {v}" for k, v in sums.items()))
hand = (6 * Fraction(1, 6) ** 3 + 3 * Fraction(-2, 3) ** 3 + 3 * Fraction(1, 3) ** 3
        + 2 * Fraction(-1, 2) ** 3 + Fraction(1) ** 3)
hand_grav = 6 * Fraction(1, 6) + 3 * Fraction(-2, 3) + 3 * Fraction(1, 3) + 2 * Fraction(-1, 2) + 1
hand_su3 = 2 * Fraction(1, 6) + Fraction(-2, 3) + Fraction(1, 3)
hand_su2 = 3 * Fraction(1, 6) + Fraction(-1, 2)
CHECK(hand == 0 and sums["U1^3"] == 0, "Sum Y^3 = 0 by hand and by the module")
CHECK(hand_grav == 0 and sums["grav^2 U1"] == 0, "Sum Y = 0")
CHECK(hand_su3 == 0 and sums["SU3^2 U1"] == 0, "SU(3)^2 U(1) = 0")
CHECK(hand_su2 == 0 and sums["SU2^2 U1"] == 0, "SU(2)^2 U(1) = 0")
CHECK(sums["SU3^3"] == 0, "SU(3)^3 = 0")
CHECK(sums["SU2 Witten"] == 4, "four doublets")
CHECK([t for _, t in terms] == [Fraction(1, 36), Fraction(-8, 9), Fraction(1, 9), Fraction(-1, 4), Fraction(1)],
      "term by term: 1/36, -8/9, 1/9, -1/4, 1")
# electric charges from Q = T3 + Y
CHECK(Fraction(1, 2) + Fraction(1, 6) == Fraction(2, 3) and Fraction(-1, 2) + Fraction(1, 6) == Fraction(-1, 3)
      and Fraction(-1, 2) - Fraction(1, 2) == -1, "Q = T3 + Y gives 2/3, -1/3, -1")


example("11.13", "Quarks against leptons, and the number of colours")
q_s = qfd.sm_anomaly_sums(qfd.SM_GENERATION[:3])
l_s = qfd.sm_anomaly_sums(qfd.SM_GENERATION[3:])
print(f"N_c = 3: Sum Y^3 quarks {q_s['U1^3']}, leptons {l_s['U1^3']};  SU(2)^2U(1) quarks {q_s['SU2^2 U1']}, leptons {l_s['SU2^2 U1']}")
print("  N_c   Sum Y^3   Sum Y   SU3^2U1   SU2^2U1   doublets")
for nc in range(1, 6):
    s = qfd.sm_anomaly_sums(n_c=nc)
    print(f"   {nc}    {str(s['U1^3']):>6}    {str(s['grav^2 U1']):>4}    {str(s['SU3^2 U1']):>5}     {str(s['SU2^2 U1']):>5}      {s['SU2 Witten']}")
    CHECK(s["U1^3"] == Fraction(3 - nc, 4), "Sum Y^3 = (3 - N_c)/4")
    CHECK(s["SU2^2 U1"] == Fraction(nc - 3, 6), "SU(2)^2 U(1) = (N_c - 3)/6")
    CHECK(s["grav^2 U1"] == 0 and s["SU3^2 U1"] == 0, "Sum Y and SU(3)^2 U(1) vanish for every N_c")
    CHECK(s["SU2 Witten"] == nc + 1, "N_c + 1 doublets")
CHECK(q_s["U1^3"] == Fraction(-3, 4) and l_s["U1^3"] == Fraction(3, 4), "quarks -3/4, leptons +3/4")
CHECK(q_s["SU2^2 U1"] == Fraction(1, 2) and l_s["SU2^2 U1"] == Fraction(-1, 2), "SU(2)^2U(1): +1/2 and -1/2")


example("11.14", "Charges fixed by anomaly cancellation")
print("  N_c   Q_u      Q_d      all gauge anomalies   N_c(Q_u^2 - Q_d^2)   doublets")
for nc in range(1, 6):
    qu = Fraction(1, 2) * (1 + Fraction(1, nc))
    qd = Fraction(1, 2) * (-1 + Fraction(1, nc))
    fields = (("Q", 3, 2, Fraction(1, 2 * nc)), ("u^c", 3, 1, -qu), ("d^c", 3, 1, -qd),
              ("L", 1, 2, Fraction(-1, 2)), ("e^c", 1, 1, Fraction(1)))
    s = qfd.sm_anomaly_sums(fields, n_c=nc)
    zero = all(s[k] == 0 for k in ("U1^3", "grav^2 U1", "SU3^2 U1", "SU2^2 U1", "SU3^3"))
    width_fac = nc * (qu**2 - qd**2)
    print(f"   {nc}    {str(qu):>5}    {str(qd):>5}    {'all zero' if zero else 'NOT zero':>12}          {str(width_fac):>3}              {s['SU2 Witten']}")
    CHECK(zero, "N_c-dependent charges: every perturbative anomaly cancels")
    CHECK(width_fac == 1, "then N_c(Q_u^2 - Q_d^2) = 1")
    CHECK(qu - qd == 1 and Fraction(1, 2) + Fraction(1, 2 * nc) == qu, "Q_u - Q_d = 1 and Q_u = T3 + Y_Q")
    CHECK(s["SU2 Witten"] % 2 == (nc + 1) % 2, "Witten: N_c + 1 doublets")


# ---------------------------------------------------------------- 11.3.1
example("11.15", "The instanton solves the inverted-potential equation")
lam, omega = qfd.double_well_parameters(4.0)
tau = np.linspace(-3, 3, 13)
xc = qfd.double_well_instanton(tau, lam)
hh = 1e-4
xdd = (qfd.double_well_instanton(tau + hh, lam) - 2 * xc + qfd.double_well_instanton(tau - hh, lam)) / hh**2
eom = np.max(np.abs(xdd - 4 * lam * xc * (xc**2 - 1)))
xdot = omega / 2 / np.cosh(omega * tau / 2) ** 2
first = np.max(np.abs(0.5 * xdot**2 - lam * (xc**2 - 1) ** 2))
print(f"V = lam (x^2 - 1)^2 with S0 = 4: lam = {lam:.4f}, omega = sqrt(8 lam) = {omega:.4f}")
print(f"  x(tau) = tanh(omega tau/2) on 13 points of [-3, 3]: max |xddot - V'(x)| = {tiny(eom, 1e-5)}")
print(f"  zero Euclidean energy: max |xdot^2/2 - V(x)| = {tiny(first)}")
print(f"  x(0) = {float(qfd.double_well_instanton(0.0, lam)):.1f};  x(+-1/omega) = +-{float(qfd.double_well_instanton(1/omega, lam)):.6f} = tanh(1/2)")
CHECK_CLOSE(lam, 4.5, 1e-12, "lam = (3 S0 / 4 sqrt 2)^2 = 4.5")
CHECK_CLOSE(omega, 6.0, 1e-12, "omega = 6")
CHECK(eom < 1e-5, "Euclidean equation of motion")
CHECK(first < 1e-12, "first integral: xdot^2/2 = V")
CHECK_CLOSE(float(qfd.double_well_instanton(1 / omega, lam)), math.tanh(0.5), 1e-12, "x(1/omega) = tanh(1/2)")


example("11.16", "The instanton's action three ways")
print("  S0    lam       omega    int xdot^2 dtau   int sqrt(2V) dx   omega^3/(12 lam)   omega d^2/6")
for s0 in (4.0, 8.0, 12.0):
    lam, omega = qfd.double_well_parameters(s0)
    a1 = quad(lambda t: (omega / 2 / math.cosh(omega * t / 2) ** 2) ** 2, -40 / omega, 40 / omega)
    a2 = quad(lambda y: math.sqrt(2 * lam) * (1 - y * y), -1, 1)
    a3 = omega**3 / (12 * lam)
    a4 = omega * 4 / 6
    print(f"  {s0:4.0f}  {lam:7.4f}   {omega:6.3f}     {a1:.8f}       {a2:.8f}       {a3:.8f}        {a4:.8f}")
    for v in (a1, a2, a3, a4, float(qfd.double_well_instanton_action(lam))):
        CHECK_CLOSE(v, s0, 1e-9, "every form of the action equals S0")
    CHECK_CLOSE(omega, 1.5 * s0, 1e-12, "omega = 3 S0 / 2 for a = 1")


example("11.17", "The fluctuation operator around the instanton")
lam, omega = qfd.double_well_parameters(4.0)
xg, hg = qfd.grid(4000, 40 / omega)
Ufl = omega**2 * (1 - 1.5 / np.cosh(omega * xg / 2) ** 2)          # V''(x_cl(tau))
Hfl = 2 * qfd.fd_hamiltonian(Ufl / 2, hg)                            # -d^2/dtau^2 + V''
ev, vec = linalg.eigh_tridiagonal(np.diag(Hfl), np.diag(Hfl, 1), select="i", select_range=(0, 3))
zm = omega / 2 / np.cosh(omega * xg / 2) ** 2
ov = abs(vec[:, 0] @ zm) / np.linalg.norm(zm)
print(f"-d^2/dtau^2 + V''(x_cl) = -d^2 + omega^2 (1 - (3/2) sech^2(omega tau/2)), S0 = 4, box 40/omega, 4000 points:")
print(f"  eigenvalues / omega^2: {abs(ev[0])/omega**2:.4f}, {ev[1]/omega**2:.4f}, {ev[2]/omega**2:.4f}, {ev[3]/omega**2:.4f}"
      f"   [Poschl-Teller: 0, 3/4, then continuum from 1]")
print(f"  |<lowest eigenvector, xdot_cl>| / |xdot_cl| = {ov:.8f}")
CHECK(abs(ev[0]) / omega**2 < 1e-5, "zero mode")
CHECK_CLOSE(ev[1] / omega**2, 0.75, 1e-4, "second bound state 3/4 omega^2")
CHECK(ev[2] / omega**2 > 1.0 and ev[3] > ev[2], "continuum above omega^2")
CHECK(ov > 0.99999, "zero mode is xdot_cl")
# Euclidean action of xdot: integral xdot^2 = S0 (normalization of the zero mode)
CHECK_CLOSE(np.sum(zm**2) * hg, 4.0, 1e-6, "|xdot_cl|^2 = S0")


# ---------------------------------------------------------------- 11.3.2
example("11.18", "How dilute is the instanton gas?")
print("  S0   omega   E1-E0 (exact)   density n = (E1-E0)/2   spacing 1/n   width 2/omega   spacing/width")
dil = []
for s0 in (4.0, 8.0, 12.0):
    lam, omega = qfd.double_well_parameters(s0)
    de = qfd.double_well_splitting_exact(lam)
    nden = de / 2
    ratio = (1 / nden) / (2 / omega)
    dil.append(ratio)
    print(f"  {s0:3.0f}  {omega:5.1f}   {de:.6e}    {nden:.6e}            {1/nden:9.2f}     {2/omega:.4f}       {ratio:9.1f}")
    CHECK_CLOSE(ratio, omega / de, 1e-12, "spacing/width = omega/(E1 - E0)")
CHECK(dil[0] < dil[1] < dil[2] and dil[0] > 10, "the gas gets more dilute as S0 grows")
# exponentiation: odd/even Poisson sums are sinh/cosh
xp = 0.37
odd = sum(xp**k / math.factorial(k) for k in range(1, 40, 2))
even = sum(xp**k / math.factorial(k) for k in range(0, 40, 2))
CHECK_CLOSE(odd / even, math.tanh(xp), 1e-14, "odd/even chains sum to tanh")


def tri_det_ratio(d1, d0, off):
    """det(tridiag(off, d1, off)) / det(tridiag(off, d0, off)) by the three-term recursion
    (a discrete Gel'fand-Yaglom formula), rescaled at each step."""
    a1, b1, a0, b0 = 1.0, d1[0], 1.0, d0[0]
    for k in range(1, len(d1)):
        a1, b1 = b1, d1[k] * b1 - off * off * a1
        a0, b0 = b0, d0[k] * b0 - off * off * a0
        s = abs(b0)
        a1, b1, a0, b0 = a1 / s, b1 / s, a0 / s, b0 / s
    return b1 / b0


example("11.19", "The determinant ratio and the 12")
lam, omega = qfd.double_well_parameters(4.0)
print("det(-d^2 + V'' + mu^2)/det(-d^2 + omega^2 + mu^2), S0 = 4 (omega = 6), box 40/omega, 16000 points")
print("  mu^2/omega^2   lattice ratio    (k-1)(k-2)/((k+1)(k+2)), k = 2 sqrt(1 + mu^2/omega^2)   12 omega^2 ratio / mu^2")
xg, hg = qfd.grid(16000, 40 / omega)
Ufl = omega**2 * (1 - 1.5 / np.cosh(omega * xg / 2) ** 2)
for m2 in (1.0, 0.1, 0.001):
    mu2 = m2 * omega**2
    r = tri_det_ratio(2 / hg**2 + Ufl + mu2, 2 / hg**2 + (omega**2 + mu2) * np.ones(xg.size), -1 / hg**2)
    k = 2 * math.sqrt(1 + m2)
    pt = (k - 1) * (k - 2) / ((k + 1) * (k + 2))
    print(f"  {m2:10.3f}     {r:.8e}   {pt:.8e}                                  {12*omega**2*r/mu2:.5f}")
    CHECK_CLOSE(r / pt, 1.0, 1e-4, "lattice determinant ratio = Poschl-Teller formula")
k_lim = 2 * math.sqrt(1 + 1e-9)
CHECK_CLOSE(12 * ((k_lim - 1) * (k_lim - 2) / ((k_lim + 1) * (k_lim + 2))) / 1e-9, 1.0, 1e-6,
            "mu -> 0: det'/det0 = 1/(12 omega^2)")
lam_, om_ = qfd.double_well_parameters(5.0)
K_formula = math.sqrt(5.0 / (2 * PI)) * math.sqrt(12) * om_
CHECK_CLOSE(K_formula, om_ * math.sqrt(6 * 5.0 / PI), 1e-12, "K = sqrt(S0/2pi) sqrt(12) omega = omega sqrt(6 S0/pi)")


example("11.20", "Exact splitting against the dilute gas")
print("double well V = lam (x^2 - 1)^2, hbar = m = 1:")
print("  S0    omega    E1-E0 (exact)   dilute gas      ratio   (ratio-1) S0   with 1-71/(72 S0)")
rows = []
for s0 in (4.0, 6.0, 8.0, 10.0, 12.0):
    lam, omega = qfd.double_well_parameters(s0)
    ex = qfd.double_well_splitting_exact(lam)
    di = qfd.double_well_splitting_instanton(lam)
    dc = qfd.double_well_splitting_instanton(lam, correction=True)
    rows.append((s0, ex, di, dc))
    print(f"  {s0:4.0f}  {omega:6.3f}   {ex:.6e}    {di:.6e}   {ex / di:.4f}   {(ex / di - 1) * s0:+.4f}"
          f"        {ex / dc:.4f}")
    CHECK_CLOSE(di, 2 * omega * math.sqrt(6 * s0 / PI) * math.exp(-s0), 1e-12, "dilute gas formula")
CHECK(all(r2[1] / r2[2] > r1[1] / r1[2] for r1, r2 in zip(rows, rows[1:])), "ratio rises toward 1")
CHECK(abs((rows[-1][1] / rows[-1][2] - 1) * 12 + 71 / 72) < 0.07, "(ratio - 1) S0 -> -71/72")
CHECK(all(abs(r[1] / r[3] - 1) < 0.01 for r in rows[3:]), "two-loop factor: within 1% from S0 = 10")
CHECK_CLOSE(r8(rows[0][1]), 0.41450710, 2e-7, "S0 = 4 exact splitting 4.145071e-01 (THEORY.md)")


# ---------------------------------------------------------------- 11.3.3
example("11.21", "A function with a vanishing Taylor series")
print("omega = 1 fixed, S0 = 1/(12 lam): the splitting carries e^(-S0) = e^(-1/(12 lam))")
print("   lam        S0     e^(-S0)        e^(-S0)/lam^2    e^(-S0)/lam^10   e^(-S0)/lam^20")
tay = []
for lam in (1 / 120, 1 / 240, 1 / 480, 1 / 960):
    s0 = 1 / (12 * lam)
    e = math.exp(-s0)
    tay.append([e / lam**k for k in (2, 10, 20)])
    print(f"  {lam:.6f}  {s0:4.0f}   {e:.4e}     {e/lam**2:.4e}       {e/lam**10:.4e}       {e/lam**20:.4e}")
    CHECK_CLOSE(qfd.double_well_instanton_action(lam, a=(1 / math.sqrt(8 * lam))), s0, 1e-12,
                "S0 = omega^3/(12 lam) with omega = sqrt(8 lam) a = 1")
CHECK(all(tay[-1][i] < tay[-2][i] for i in range(3)), "every column eventually falls to zero")
CHECK(tay[1][2] > tay[0][2], "the k = 20 column first rises")
CHECK(all(tay[i + 1][0] < tay[i][0] and tay[i + 1][1] < tay[i][1] for i in range(3)), "k = 2, 10 fall throughout")


example("11.22", "Trusting the exact number")
lam12 = qfd.double_well_parameters(12.0)[0]
xs, hs = qfd.grid(1600, 6.0)
Hs = qfd.fd_hamiltonian(lam12 * (xs**2 - 1) ** 2, hs)
e_plain = linalg.eigh_tridiagonal(np.diag(Hs), np.diag(Hs, 1), eigvals_only=True, select="i", select_range=(0, 1))
plain = e_plain[1] - e_plain[0]
rich = qfd.double_well_splitting_exact(lam12)
big = qfd.double_well_splitting_exact(lam12, n=2400, half_width=3.6)
dense = np.linalg.eigvalsh(Hs)
print(f"S0 = 12 (lam = {lam12:.4f}): E1 - E0 on [-3, 3]")
print(f"  n = 1600, no extrapolation:     {plain:.9e}")
print(f"  n = 800 and 1600, Richardson:   {rich:.9e}   (rel. change {abs(rich/plain-1):.1e})")
print(f"  n = 2400 on [-3.6, 3.6]:        {big:.9e}   (rel. difference {tiny(abs(big/rich-1), 1e-6)})")
print(f"  dense eigvalsh, n = 1600:       {dense[1]-dense[0]:.9e}")
CHECK(abs(big / rich - 1) < 1e-6, "converged in grid and box")
CHECK(abs((dense[1] - dense[0]) / plain - 1) < 1e-8, "dense and tridiagonal solvers agree")
CHECK(1e-5 < abs(rich / plain - 1) < 1e-2, "Richardson step is a small, visible correction")


# ---------------------------------------------------------------- 11.4.1
example("11.23", "Winding numbers of a circle map")
phases = np.linspace(0, 2 * PI, 50, endpoint=False)
wn = [qfd.winding_number(k * phases) for k in (-2, 0, 1, 3)]
noisy = [qfd.winding_number(k * phases + 0.3 * rng.normal(size=50)) for k in (-2, 0, 1, 3)]
alias = [qfd.winding_number(k * phases) for k in (24, 26, 30)]
print(f"e^(ik phi) on 50 points, k = -2, 0, 1, 3: {wn}")
print(f"  with 0.3 rad of random noise added:     {noisy}")
print(f"  k = 24, 26, 30 (steps 2 pi k/50 near or above pi): {alias}")
CHECK(wn == [-2, 0, 1, 3], "winding = k")
CHECK(noisy == [-2, 0, 1, 3], "noise does not change the winding")
CHECK(alias == [24, 26 - 50, 30 - 50], "undersampled maps alias to k - 50")


example("11.24", "The BPST instanton's topological charge")


def bpst_q(rho, rmax=np.inf):
    """Q = int d^4x (6/pi^2) rho^4/(x^2 + rho^2)^4 = 2 pi^2 int r^3 (...) dr."""
    return quad(lambda r: 2 * PI**2 * r**3 * 6 / PI**2 * rho**4 / (r * r + rho * rho) ** 4, 0, rmax)


print("charge density (g^2/32pi^2) F Ftilde = (6/pi^2) rho^4/(x^2 + rho^2)^4:")
for rho in (0.5, 1.0, 2.0):
    q, qin = bpst_q(rho), bpst_q(rho, rho)
    print(f"  rho = {rho}: Q = {q:.10f}   fraction inside |x| < rho: {qin:.10f}")
    CHECK_CLOSE(q, 1.0, 1e-10, "Q = 1 for every size")
    CHECK_CLOSE(qin, 0.5, 1e-10, "half the charge within rho")
print("  action 8 pi^2/g^2 = 2 pi/alpha_s; tunnelling factor e^(-2 pi/alpha_s):")
for a_s in (qfd.ALPHA_S_MZ, 0.3, 0.5):
    print(f"    alpha_s = {a_s:5.3f}: 2 pi/alpha_s = {2*PI/a_s:7.3f}   e^(-2 pi/alpha_s) = {math.exp(-2*PI/a_s):.3e}")
    CHECK_CLOSE(8 * PI**2 / (4 * PI * a_s), 2 * PI / a_s, 1e-12, "8 pi^2/g^2 = 2 pi/alpha_s")


# ---------------------------------------------------------------- 11.4.2
def pendulum_e0(V0, theta, I=1.0, N=60):
    """Ground energy of H = (p - theta/2pi)^2/(2I) + V0 (1 - cos phi) in the basis e^{in phi}."""
    n = np.arange(-N, N + 1)
    d = (n - theta / (2 * PI)) ** 2 / (2 * I) + V0
    return linalg.eigh_tridiagonal(d, -V0 / 2 * np.ones(2 * N), eigvals_only=True,
                                   select="i", select_range=(0, 0))[0]


example("11.25", "A theta band: the pendulum")
print("H = (p_phi - theta/2pi)^2/2 + V0 (1 - cos phi), I = 1: S0 = 8 sqrt(V0), omega = sqrt(V0)")
print("   V0    S0      W = E(pi) - E(0)   4 omega sqrt(2 S0/pi) e^-S0   ratio    [E(pi/2)-E(0)]/W")
prev = 0
for V0 in (1.0, 2.0, 4.0, 8.0):
    S0, w = 8 * math.sqrt(V0), math.sqrt(V0)
    e0, eh, ep = pendulum_e0(V0, 0.0), pendulum_e0(V0, PI / 2), pendulum_e0(V0, PI)
    W = ep - e0
    inst = 4 * w * math.sqrt(2 * S0 / PI) * math.exp(-S0)
    print(f"  {V0:4.0f}  {S0:6.3f}    {W:.6e}       {inst:.6e}               {W/inst:.4f}   {(eh-e0)/W:.5f}")
    CHECK(W / inst > prev and W / inst < 1, "ratio rises toward 1")
    prev = W / inst
    CHECK(abs((eh - e0) / W - 0.5) < 3e-3, "E(theta) - E(0) ~ (1 - cos theta)/2 W")
    CHECK_CLOSE(pendulum_e0(V0, 2 * PI + 0.3), pendulum_e0(V0, 0.3), 1e-12, "E(theta + 2 pi) = E(theta)")
CHECK(prev > 0.95, "S0 = 22.6: within 5%")


example("11.26", "The U(1)_A problem in numbers")
m_eta, m_etap = 547.862, 957.78
bound = math.sqrt(3) * qfd.M_PI0_MEV
print(f"Weinberg's bound without the anomaly: m < sqrt(3) m_pi0 = {bound:.2f} MeV")
print(f"  eta: {m_eta} MeV = {m_eta/bound:.2f} x bound;  eta': {m_etap} MeV = {m_etap/bound:.2f} x bound")
CHECK_CLOSE(bound, 1.7320508075688772 * 134.9768, 1e-12, "sqrt(3) * 134.9768")
CHECK(m_etap > 4 * bound, "the eta' is more than four times the bound")
CHECK(round(m_eta / bound, 2) == 2.34 and round(m_etap / bound, 2) == 4.10, "ratios 2.34, 4.10")


# ---------------------------------------------------------------- 11.4.3
def gauge_transform(theta, g):
    th = theta.copy()
    th[0] += g - np.roll(g, -1, axis=0)
    th[1] += g - np.roll(g, -1, axis=1)
    return th


example("11.27", "Plaquettes are gauge invariant")
rng = np.random.default_rng(11)
th = rng.uniform(-PI, PI, (2, 8, 8))
gt = rng.uniform(-PI, PI, (8, 8))
th2 = gauge_transform(th, gt)
p1, p2 = qfd.u1_plaquette_angles(th), qfd.u1_plaquette_angles(th2)
dp = np.max(np.abs(np.angle(np.exp(1j * (p2 - p1)))))
dl = np.max(np.abs(np.angle(np.exp(1j * (th2 - th)))))
dS = abs(qfd.u1_wilson_action(th2, 2.0) - qfd.u1_wilson_action(th, 2.0))
print(f"8x8 torus, random links, random gauge transformation alpha(x):")
print(f"  largest change of a link angle (mod 2 pi):      {dl:.4f}")
print(f"  largest change of a plaquette angle (mod 2 pi): {tiny(dp)}")
print(f"  change of the Wilson action at beta = 2:        {tiny(dS, 1e-10)}")
print(f"  Q before and after: {qfd.u1_topological_charge(th):+.10f}, {qfd.u1_topological_charge(th2):+.10f}")
CHECK(dl > 1.0, "links change a lot")
CHECK(dp < 1e-12, "plaquettes do not change")
CHECK(dS < 1e-10, "Wilson action unchanged")
CHECK_CLOSE(qfd.u1_topological_charge(th2), qfd.u1_topological_charge(th), 1e-12, "Q unchanged")


example("11.28", "Why Q is an integer on a torus")
rng = np.random.default_rng(5)
fields = rng.uniform(-PI, PI, (2000, 2, 8, 8))
raw = qfd.u1_plaquette_angles(fields)
unwrapped_sum = np.max(np.abs(raw.sum(axis=(-2, -1))))
Qs = qfd.u1_topological_charge(fields)
dev = np.max(np.abs(Qs - np.rint(Qs)))
vals, counts = np.unique(np.rint(Qs).astype(int), return_counts=True)
print(f"2000 random 8x8 fields: max |sum_p theta_p (unwrapped)| = {tiny(unwrapped_sum)}, max |Q - round(Q)| = {tiny(dev)}")
print("  Q:     " + " ".join(f"{v:4d}" for v in vals))
print("  count: " + " ".join(f"{c:4d}" for c in counts))
print(f"  mean Q = {np.mean(Qs):+.3f}, standard deviation {np.std(Qs):.3f}")
CHECK(unwrapped_sum < 1e-12, "each link enters two plaquettes with opposite signs")
CHECK(dev < 1e-12, "Q integer for every field")
CHECK(counts.sum() == 2000, "2000 fields")
CHECK(abs(np.mean(Qs)) < 0.2, "charge distribution symmetric")
CHECK_CLOSE(round(math.sqrt(64 / 12), 2), 2.31, 1e-9, "sqrt(64/12) = 2.31")
CHECK(np.std(Qs) > math.sqrt(64 / 12) and round(np.std(Qs), 2) == 2.37, "std 2.37 a little above 2.31")
# each link appears in exactly two plaquettes with opposite signs: check the incidence matrix
inc = np.zeros((64, 128))
for l in range(128):
    e = np.zeros(128); e[l] = 1
    inc[:, l] = qfd.u1_plaquette_angles(e.reshape(2, 8, 8)).ravel()
CHECK(np.all(np.sort(inc, axis=0)[[0, -1]] == np.array([[-1], [1]])) and np.all(np.abs(inc).sum(axis=0) == 2),
      "incidence: every link in exactly two plaquettes, +1 and -1")


example("11.29", "Smooth, deformed and rough fields")
rng = np.random.default_rng(11)
charges = []
for q in (-2, 0, 1, 3):
    t = qfd.u1_charge_q_field(8, q)
    t = gauge_transform(t, rng.uniform(-PI, PI, (8, 8)))
    t += rng.normal(0.0, 0.2, t.shape)
    charges.append(qfd.u1_topological_charge(t))
print(f"flux-q fields (q = -2, 0, 1, 3), gauge transformed and deformed by 0.2 rad: Q = {[int(round(c)) for c in charges]}")
print(f"  flux per plaquette 2 pi q/L^2 for q = 3: {2*PI*3/64:.4f} rad")
print("  noise sigma (rad)   fraction of 200 deformed q = 2 fields that keep Q = 2")
keep = []
for sig in (0.2, 0.5, 1.0, 2.0):
    ok = 0
    for _ in range(200):
        t = qfd.u1_charge_q_field(8, 2) + rng.normal(0.0, sig, (2, 8, 8))
        ok += int(round(qfd.u1_topological_charge(t))) == 2
    keep.append(ok / 200)
    print(f"      {sig:4.1f}               {ok/200:.3f}")
CHECK(all(abs(c - q) < 1e-10 for c, q in zip(charges, (-2, 0, 1, 3))), "Q = q under gauge transformation and small deformation")
CHECK(keep[0] == 1.0, "sigma = 0.2: always kept")
CHECK(keep[1] > 0.7 and keep[2] < 0.3 and keep[3] < 0.3, "rough fields lose the charge")
CHECK_CLOSE(np.sum(qfd.u1_plaquette_angles(qfd.u1_charge_q_field(8, 3)) - 2 * PI * 3 / 64 * 0) , 0.0, 1e-12,
            "raw plaquette sum of the smooth field is zero")
plq = np.angle(np.exp(1j * qfd.u1_plaquette_angles(qfd.u1_charge_q_field(8, 3))))
CHECK(np.allclose(plq, 2 * PI * 3 / 64), "smooth q = 3 field: uniform flux 2 pi q / L^2 per plaquette")


# ---------------------------------------------------------------- exercise answers
print("\n--- Exercise answers")
# Ex 11.1 (pseudoscalar invariant): checked above (S^2 + P^2). Ex: Q5 rotation angle.
# Ex 11.2: shift of int dx [g(x+a) - g(x)] for g = arctan: a [pi/2 - (-pi/2)] = pi a
v = quad(lambda x: math.atan(x + 0.5) - math.atan(x), -1e4, 1e4)
print(f"  Ex 11.2 arctan shift, a = 0.5: {v:.5f}  (pi a = {PI*0.5:.5f})")
CHECK_CLOSE(v, PI * 0.5, 1e-3, "arctan shift = pi a")
# Ex 11.3: F Ftilde for E parallel to B: E = 2 z, B = 3 z -> -24
CHECK_CLOSE(-4 * 2 * 3, -24, 1e-12, "F Ftilde = -24")
# Ex 11.4: 2D anomaly rate: dQ5/dt = 2 dPhi/dt, Phi = e A L/2pi -> e E L / pi
eE_, L_ = 0.1, 50.0
print(f"  Ex 11.4 dQ5/dt = eEL/pi for eE = 0.1, L = 50: {eE_*L_/PI:.6f}; time per flux quantum 2 pi/(eE L) = {2*PI/(eE_*L_):.6f}")
CHECK_CLOSE(2 * (eE_ * L_ / (2 * PI)), eE_ * L_ / PI, 1e-12, "2 dPhi/dt = eEL/pi")
# Ex 11.6: degeneracy per area eB/2pi for B = 1 T in natural units: eB/(2 pi hbar) per m^2
deg = sc.e * 1.0 / sc.h
print(f"  Ex 11.6 Landau degeneracy at B = 1 T: eB/h = {deg:.6e} per m^2")
CHECK_CLOSE(deg, 1 / 4.135667696e-15, 1e-9, "flux quantum h/e = 4.1357e-15 Wb")
# Ex 11.9: f_pi = 130.2/sqrt 2
gf = qfd.pi0_two_photon_width(3, f_pi=130.2 / math.sqrt(2))
print(f"  Ex 11.9 f_pi = 130.2/sqrt 2 = {130.2/math.sqrt(2):.3f} MeV: Gamma = {gf:.4f} eV  (x {(92.1/(130.2/math.sqrt(2)))**2:.6f})")
CHECK_CLOSE(r8(gf), r8(qfd.pi0_two_photon_width(3) * (92.1 / (130.2 / math.sqrt(2))) ** 2), 1e-9, "Gamma ~ 1/f^2")
CHECK_CLOSE(round(gf, 4), 7.7855, 1e-9, "7.7855 eV")
# Ex 11.10: Gamma ~ m^3: charged pion mass instead
CHECK_CLOSE(qfd.pi0_two_photon_width(3, m_pi=139.57039) / qfd.pi0_two_photon_width(3), (139.57039 / 134.9768) ** 3, 1e-12, "m^3")
print(f"  Ex 11.10 with m = 139.57039 MeV: {qfd.pi0_two_photon_width(3, m_pi=139.57039):.4f} eV")
# Ex 11.12 / THEORY Ex 2: right-handed neutrino and B - L
nu = qfd.sm_anomaly_sums(qfd.SM_GENERATION + (("nu^c", 1, 1, Fraction(0)),))
CHECK(all(nu[k] == 0 for k in ("U1^3", "grav^2 U1", "SU3^2 U1", "SU2^2 U1", "SU3^3")), "nu^c changes nothing")
bl = tuple((n, c, w, y) for (n, c, w, _), y in zip(
    qfd.SM_GENERATION, (Fraction(1, 3), Fraction(-1, 3), Fraction(-1, 3), Fraction(-1), Fraction(1))))
s_without = qfd.sm_anomaly_sums(bl)
s_with = qfd.sm_anomaly_sums(bl + (("nu^c", 1, 1, Fraction(1)),))
print(f"  Ex 11.12 B-L: Sum(B-L)^3 = {s_without['U1^3']}, Sum(B-L) = {s_without['grav^2 U1']} without nu^c;"
      f" {s_with['U1^3']}, {s_with['grav^2 U1']} with it")
CHECK(s_without["U1^3"] == -1 and s_without["grav^2 U1"] == -1, "B-L without nu^c: -1, -1")
CHECK(s_with["U1^3"] == 0 and s_with["grav^2 U1"] == 0, "B-L with nu^c: 0, 0")
# Ex 11.13: mixed SU(2)^2 (B-L) vanishes: quarks 3*(1/3) + leptons (-1) = 0
CHECK(s_without["SU2^2 U1"] == 0 and s_without["SU3^2 U1"] == 0, "B-L mixed anomalies vanish")
# Ex 11.14: a fourth-generation-like vectorlike lepton doublet pair: L + Lbar adds nothing
vl = qfd.sm_anomaly_sums((("L", 1, 2, Fraction(-1, 2)), ("Lbar", 1, 2, Fraction(1, 2))))
CHECK(all(vl[k] == 0 for k in ("U1^3", "grav^2 U1", "SU2^2 U1")) and vl["SU2 Witten"] == 2, "vectorlike pair")
# Ex 11.16: inst action at S0 for general a: S0 = (4 sqrt2/3) sqrt(lam) a^3
CHECK_CLOSE(qfd.double_well_instanton_action(2.0, a=1.5), 4 * math.sqrt(2) / 3 * math.sqrt(2.0) * 1.5**3, 1e-12, "a^3 scaling")
print(f"  Ex 11.15 lam = 2, a = 1.5: S0 = {float(qfd.double_well_instanton_action(2.0, a=1.5)):.6f}")
# Ex 11.18 (THEORY Ex 3): S0 for 1e-6 omega
s_star = optimize.brentq(lambda s: math.log(2 * math.sqrt(6 * s / PI)) - s - math.log(1e-6), 1, 40, xtol=1e-14)
lam_s, om_s = qfd.double_well_parameters(s_star)
print(f"  Ex 11.17 splitting = 1e-6 omega at S0 = {s_star:.4f}; prefactor {2*math.sqrt(6*s_star/PI):.2f}, costs {s_star - 6*math.log(10):.2f} in S0")
CHECK_CLOSE(round(2 * math.sqrt(6 * s_star / PI), 1), 11.1, 1e-9, "prefactor 11.1")
CHECK_CLOSE(round(s_star - 6 * math.log(10), 1), 2.4, 1e-9, "costs 2.4")
CHECK_CLOSE(qfd.double_well_splitting_instanton(lam_s) / om_s, 1e-6, 1e-12, "dilute gas = 1e-6 omega")
CHECK_CLOSE(round(s_star, 4), 16.2255, 1e-9, "S0 = 16.2255")
# Ex 11.20: correction factor at S0 = 6
print(f"  Ex 11.18 1 - 71/(72*6) = {1 - 71/432:.6f}")
CHECK_CLOSE(rows[1][1] / rows[1][3], 0.9659, 1e-4, "S0 = 6: exact/corrected 0.9659")
# Ex 11.21: free-particle limit of the PT ratio at mu >> omega -> 1
k_big = 2 * math.sqrt(1 + 1e4)
pt_big = (k_big - 1) * (k_big - 2) / ((k_big + 1) * (k_big + 2))
print(f"  Ex 11.19 Poschl-Teller ratio at mu = 100 omega: {pt_big:.3f}; 1 - 6/k = {1 - 6/k_big:.3f}")
CHECK_CLOSE(round(pt_big, 3), 0.970, 1e-9, "large mu: 0.970")
CHECK(abs(pt_big - (1 - 6 / k_big)) < 1e-3, "1 - 6/k")
print(f"  Ex 11.16 1 - tanh(2.5) = {1 - math.tanh(2.5):.4f}, 2 e^-5 = {2*math.exp(-5):.4f}")
CHECK_CLOSE(round(1 - math.tanh(2.5), 4), 0.0134, 1e-9, "1 - tanh 2.5")
# Ex 11.22: electroweak instanton factor e^{-4 pi / alpha_W}, alpha_W = 1/30
ew = -4 * PI * 30 / math.log(10)
print(f"  Ex 11.22 e^(-4 pi/alpha_W), alpha_W = 1/30: 10^({ew:.1f})")
CHECK_CLOSE(ew, -120 * PI / math.log(10), 1e-12, "log10 e^{-120 pi}")
# Ex 11.25: Bogomolny: S >= 8 pi^2 |Q| / g^2 -> for Q = 2 at g^2 = 4 pi * 0.3
print(f"  Ex 11.23 minimum action for Q = 2, alpha_s = 0.3: {2*2*PI/0.3:.4f}")
# Ex 11.27: theta periodicity of the rotor: shift n -> n + 1
CHECK_CLOSE(pendulum_e0(0.0, 2 * PI), pendulum_e0(0.0, 0.0), 1e-12, "free rotor: theta = 2 pi same spectrum")
CHECK_CLOSE(pendulum_e0(0.0, PI), 0.125, 1e-12, "free rotor at theta = pi: ground (1/2)^2/2 = 1/8, degenerate")
# Ex 11.29: q = 3 field on L = 8: largest plaquette angle 2 pi 3/64; for q such that flux > pi the field is not smooth
print(f"  Ex 11.27 flux per plaquette on 8x8 reaches pi at q = {64/2:.0f}")
CHECK(round(qfd.u1_topological_charge(qfd.u1_charge_q_field(8, 33))) == 33 - 64, "q = 33 aliases to -31")

sys.exit(book_finish(11))
