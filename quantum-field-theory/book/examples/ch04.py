"""ch04.py - the worked examples of Chapter 4, Causality, Propagators and the Feynman iε.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form (Bessel and Hankel functions, residues), a
second numerical method (momentum or k0 integration, a finite-difference
Hamiltonian, a lattice of springs), or a symmetry. Natural units hbar = c = 1,
metric (+, -, -, -), and m = 1, so lengths and times are in units of 1/m.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qft
from scipy import integrate, linalg, special

M = 1.0


def first_version_mode_propagator(t, omega, eps, kind="feynman"):
    """The course's first version of qft.mode_propagator, kept verbatim: its
    Feynman branch uses the principal root of omega^2 - i eps, which grows with
    |t| for eps < 0 (Example 4.29). qft.py now takes the root with Im w < 0."""
    t = np.asarray(t, dtype=float)
    if kind == "feynman":
        w = np.sqrt(omega**2 - 1j * eps)
        return np.exp(-1j * w * np.abs(t)) / (2 * w)
    if kind == "retarded":
        return np.where(t > 0, -1j * np.exp(-eps * np.abs(t)) * np.sin(omega * t) / omega, 0.0)
    if kind == "advanced":
        return np.where(t < 0, 1j * np.exp(-eps * np.abs(t)) * np.sin(omega * t) / omega, 0.0)
    raise ValueError(kind)


def clean(v, digits=7):
    """Round values below the print precision to +0.0, so that no '-0.0000000' appears."""
    return 0.0 if abs(v) < 0.5 * 10.0**-digits else float(v)


def cfmt(z, digits=7):
    """A complex number as '+0.1234567 -0.7654321i'."""
    return f"{clean(z.real, digits):+.{digits}f} {clean(z.imag, digits):+.{digits}f}i"


def oscillator_on_grid():
    """The unit-mass oscillator, omega = 1, on 600 points of [-6, 6] (h = 0.01997):
    energies, eigenvectors (normalized so sum |psi|^2 h = 1) and the grid."""
    x, h = qft.grid(600, 12.0)
    ham = qft.fd_hamiltonian(0.5 * x**2, h)
    energies, states = qft.eigenstates(ham, h=h)
    return x, h, ham, energies, states


def grid_correlator(states, energies, x, h, n, t, kmax=12):
    """<n|x(t) x(0)|n> = sum_k |<n|x|k>|^2 e^{-i(E_k - E_n)t} from the grid states."""
    amp = (states[:, n] * x * h) @ states[:, :kmax]
    return complex(np.sum(amp**2 * np.exp(-1j * (energies[:kmax] - energies[n]) * t)))


def wightman_numeric(t, r, m, eps):
    """D(t - i eps, r) by momentum integration with e^{-eps E}: the radial Fourier
    transform of e^{-(eps + i t)E}/(2E)."""
    f = lambda p: np.exp(-(eps + 1j * t) * np.sqrt(p**2 + m**2)) / (2 * np.sqrt(p**2 + m**2))
    return qft.radial_fourier_3d(f, r, pmax=45.0 / eps)


X, H_GRID, HAM, E_GRID, PSI = oscillator_on_grid()

# ============================================================================
# 4.1 The two-point function
# ============================================================================
example("4.1", "One oscillator's two-point function")
amp = (PSI[:, 0] * X * H_GRID) @ PSI[:, :6]
print("unit-mass oscillator, omega = 1, finite-difference grid h = %.5f" % H_GRID)
print("|<0|x|n>|^2 for n = 0..5: " + "  ".join(f"{clean(a * a):.6f}" for a in amp))
c1 = grid_correlator(PSI, E_GRID, X, H_GRID, 0, 1.0)
print(f"<0|x(1) x(0)|0> grid = {cfmt(c1, 5)}   e^(-i)/2 = {cfmt(np.exp(-1j) / 2, 5)}")
CHECK_CLOSE(amp[1] ** 2, 0.5, 1e-4, "|<0|x|1>|^2 = 1/(2 omega)")
CHECK(all(amp[k] ** 2 < 1e-8 for k in (0, 2, 3, 4, 5)), "only n = 1 has <0|x|n> != 0")
CHECK(abs(c1 - np.exp(-1j) / 2) < 1e-4, "grid <0|x(1)x(0)|0> = e^{-i}/2")

example("4.2", "The invariant measure d3p/(2E)")
rng = np.random.default_rng(4)
p3 = rng.normal(size=3)
eta = 0.8
lam = qft.boost_matrix(eta, (1.0, 0.0, 0.0))


def boosted(q):
    e = math.sqrt(M * M + q @ q)
    return (lam @ np.concatenate(([e], q)))


jac = np.empty((3, 3))
step = 1e-5
for j in range(3):
    dq = np.zeros(3)
    dq[j] = step
    jac[:, j] = (boosted(p3 + dq)[1:] - boosted(p3 - dq)[1:]) / (2 * step)
pb = boosted(p3)
e0 = math.sqrt(M * M + p3 @ p3)
print(f"p = ({p3[0]:+.6f}, {p3[1]:+.6f}, {p3[2]:+.6f}), E = {e0:.6f}; boost along x, rapidity {eta}")
print(f"p' = ({pb[1]:+.6f}, {pb[2]:+.6f}, {pb[3]:+.6f}), E' = {pb[0]:.6f}")
print(f"det(dp'/dp) = {np.linalg.det(jac):.8f}   E'/E = {pb[0] / e0:.8f}")
print(f"so d3p'/(2E') = d3p/(2E): ratio {np.linalg.det(jac) * e0 / pb[0]:.8f}")
CHECK_CLOSE(np.linalg.det(jac), pb[0] / e0, 1e-8, "Jacobian of a boost on the mass shell = E'/E")
CHECK_CLOSE(qft.minkowski_dot(pb, pb), M * M, 1e-12, "boosted momentum stays on shell")

example("4.3", "The equal-time correlator by k-integration")
print("    r    numeric k-integral   m K1(mr)/(4 pi^2 r)   massless 1/(4 pi^2 r^2)")
for r in (0.1, 0.5, 1.0, 2.0, 4.0):
    num = qft.wightman_equal_time_numeric(r, M)
    exact = M * special.k1(M * r) / (4 * np.pi**2 * r)
    print(f"  {r:4.1f}      {num:.6e}         {exact:.6e}          {1 / (4 * np.pi**2 * r * r):.6e}")
    CHECK(abs(num - exact) < 1e-8 * exact, "r = %g: k-integral = m K1(mr)/(4 pi^2 r)", r)
d01 = float(qft.wightman_function(0.0, 1.0, M).real)
print(f"D(0, 1) = K1(1)/(4 pi^2) = {d01:.10f}")
CHECK_CLOSE(d01, special.k1(1.0) / (4 * np.pi**2), 1e-15, "wightman_function(0, 1, 1)")

example("4.4", "An integral that converges only with help")
r = 1.0
print("Abel-regulated int_0^inf e^{-eps p} sin(p r) dp at r = 1, against r/(r^2 + eps^2):")
for eps in (0.3, 0.1, 0.01):
    num = integrate.quad(lambda p: math.exp(-eps * p), 0.0, np.inf, weight="sin", wvar=r)[0]
    print(f"  eps = {eps:<5}  numeric {num:.8f}   r/(r^2 + eps^2) {r / (r * r + eps * eps):.8f}")
    CHECK_CLOSE(num, r / (r * r + eps * eps), 1e-9, "Abel integral = r/(r^2+eps^2)")
print("eps -> 0 limit: 1/r = 1")
print("remainder integrand p/E - 1 against -m^2/(2p^2):")
for p in (10.0, 100.0):
    rem = p / math.hypot(p, M) - 1.0
    print(f"  p = {p:5.0f}: {rem:+.6e}   {-M * M / (2 * p * p):+.6e}")
    CHECK(abs(rem - (-M**2 / (2 * p * p) + 3 * M**4 / (8 * p**4))) < 1.0 / p**6, "p/E - 1 = -m^2/(2p^2) + 3m^4/(8p^4) + O(p^-6) at p = %g", p)

example("4.5", "Short distance and long distance")
print("    r    D/(massless) = mr K1(mr)    D/(leading e^{-mr} form)")
for r in (0.1, 1.0, 4.0):
    d = float(qft.wightman_function(0.0, r, M).real)
    lead = M / (4 * np.pi**2 * r) * math.sqrt(np.pi / (2 * M * r)) * math.exp(-M * r)
    print(f"  {r:4.1f}       {d * 4 * np.pi**2 * r * r:.6f}                {d / lead:.6f}")
    CHECK_CLOSE(d * 4 * np.pi**2 * r * r, M * r * special.k1(M * r), 1e-12, "D/(massless) = mr K1(mr)")
    CHECK_CLOSE(d / lead, special.k1e(M * r) / math.sqrt(np.pi / (2 * M * r)), 1e-12, "D/lead = K1(x) e^x/sqrt(pi/2x)")
lam_pi = float(qft.compton_wavelength_fm(139.57039))
print(f"charged pion: 1/m = hbar c/(m c^2) = {lam_pi:.4f} fm; D falls by e^-1 per {lam_pi:.3f} fm at large r")
CHECK_CLOSE(lam_pi, 197.3269804 / 139.57039, 1e-6, "pion Compton wavelength")

example("4.6", "Boost to the simultaneous frame")
x4 = np.array([1.0, 2.0, 0.0, 0.0])
eta = -math.atanh(x4[0] / x4[1])
xs = qft.boost_matrix(eta, (1.0, 0.0, 0.0)) @ x4
d_closed = float(qft.wightman_function(1.0, 2.0, M).real)
d_eq = qft.wightman_equal_time_numeric(xs[1], M)
print(f"x - y = (t, r) = (1, 2): interval x^2 = {qft.minkowski_dot(x4, x4):+.6f}")
print(f"boost with rapidity {eta:+.6f} (v = {math.tanh(eta):+.4f}): (t', x') = ({clean(xs[0]):+.6f}, {xs[1]:.6f})")
print(f"equal-time k-integral at r = sqrt 3:   D = {d_eq:.6e}")
print(f"closed form m K1(m s)/(4 pi^2 s) at (1, 2): D = {d_closed:.6e}  (not zero)")
CHECK_CLOSE(xs[1], math.sqrt(3.0), 1e-12, "boosted point is (0, sqrt 3)")
CHECK(abs(xs[0]) < 1e-12, "boosted time is 0")
CHECK_CLOSE(d_eq, d_closed, 1e-10, "D(1, 2) = D(0, sqrt 3)")
CHECK_CLOSE(d_closed, special.k1(math.sqrt(3)) / (4 * np.pi**2 * math.sqrt(3)), 1e-15, "D(1,2) closed form")

example("4.7", "The Chapter 1 amplitude inside D")
t, r, dt = 1.0, 2.0, 1e-4
dd = complex(qft.wightman_function(t + dt, r, M) - qft.wightman_function(t - dt, r, M)) / (2 * dt)
u = complex(qft.sqrt_hamiltonian_amplitude(t, r, M))
print(f"at (t, r) = (1, 2): 2i dD/dt (central difference, dt = 1e-4) = {cfmt(2j * dd, 7)}")
print(f"U = i m^2 t K2(ms)/(2 pi^2 s^2), s = sqrt 3          = {cfmt(u, 7)}")
CHECK(abs(2j * dd - u) < 1e-9, "U = 2i dD/dt")
CHECK_CLOSE(u.imag, special.kv(2, math.sqrt(3)) / (2 * np.pi**2 * 3), 1e-15, "U(1,2) closed form")

example("4.8", "The vacuum of a chain of springs is correlated")
a, n = 0.05, 1200
K = qft.lattice_kg_stiffness(n, a, M)
w2, v = linalg.eigh(K)
corr = (v[0, :] / np.sqrt(w2)) @ v.T / (2 * a)          # <phi_0 phi_j> = (K^{-1/2})_{0j}/(2a)
print(f"periodic chain, spacing a = {a}, {n} sites (length {n * a:g}), m = 1, in 1 + 1 dimensions")
print("    r    lattice <phi(0) phi(r)>   continuum K0(mr)/(2 pi)   ratio")
for r in (0.5, 1.0, 2.0, 4.0):
    j = int(round(r / a))
    cont = special.k0(M * r) / (2 * np.pi)
    print(f"  {r:4.1f}      {corr[j]:.6e}            {cont:.6e}        {corr[j] / cont:.5f}")
    CHECK(abs(corr[j] / cont - 1) < 5e-4, "lattice correlator -> K0(mr)/(2 pi) at r = %g", r)

# ============================================================================
# 4.2 The commutator
# ============================================================================
example("4.9", "The same commutator in every state")
t = 1.0
c0 = grid_correlator(PSI, E_GRID, X, H_GRID, 0, t)
c0r = grid_correlator(PSI, E_GRID, X, H_GRID, 0, -t)      # <0|x(0)x(t)|0> = <0|x(-t)x(0)|0>
c1 = grid_correlator(PSI, E_GRID, X, H_GRID, 1, t, kmax=12)
c1r = grid_correlator(PSI, E_GRID, X, H_GRID, 1, -t, kmax=12)
print("oscillator, omega = 1, t = 1 (grid):")
print(f"  <0|x(t)x(0)|0> = {cfmt(c0, 5)}     <1|x(t)x(0)|1> = {cfmt(c1, 5)}")
print(f"  <0|[x(t),x(0)]|0> = {cfmt(c0 - c0r, 5)}  <1|[x(t),x(0)]|1> = {cfmt(c1 - c1r, 5)}")
print(f"  -i sin(omega t)/omega = {cfmt(-1j * math.sin(t), 5)}")
CHECK(abs(c1 - (np.exp(1j * t) + 2 * np.exp(-1j * t)) / 2) < 2e-4, "<1|x(t)x(0)|1> = (e^{it} + 2e^{-it})/2")
CHECK(abs((c0 - c0r) + 1j * math.sin(t)) < 1e-4, "vacuum commutator = -i sin t")
CHECK(abs((c1 - c1r) + 1j * math.sin(t)) < 5e-4, "n = 1 commutator = -i sin t (grid accuracy)")

example("4.10", "The rotation that reverses a spacelike interval")
x4 = np.array([1.0, 2.0, 0.0, 0.0])
eta = math.atanh(0.5)
b = qft.boost_matrix(-eta, (1, 0, 0))
binv = qft.boost_matrix(eta, (1, 0, 0))
lam = binv @ qft.rotation_matrix(np.pi, (0, 0, 1)) @ b
y4 = lam @ x4
print(f"Lambda = B(+{eta:.6f}) R_z(pi) B(-{eta:.6f})")
print(f"Lambda (1, 2, 0, 0) = ({clean(y4[0]):+.6f}, {clean(y4[1]):+.6f}, {clean(y4[2]):+.6f}, {clean(y4[3]):+.6f})")
print(f"Lorentz: {qft.is_lorentz(lam)}   det = {np.linalg.det(lam):+.6f}   Lambda^0_0 = {lam[0, 0]:.6f}")
CHECK(np.allclose(y4, -x4, atol=1e-12), "Lambda x = -x")
CHECK(qft.is_lorentz(lam), "Lambda is Lorentz")
CHECK_CLOSE(np.linalg.det(lam), 1.0, 1e-12, "proper")
CHECK(lam[0, 0] >= 1.0, "orthochronous")
CHECK_CLOSE(lam[0, 0], 5.0 / 3.0, 1e-12, "Lambda^0_0 = (1 + v^2)/(1 - v^2) = 5/3")

example("4.11", "No continuous map reverses a timelike interval")
rng = np.random.default_rng(11)


def random_lorentz(rng):
    lam = np.eye(4)
    for _ in range(3):
        d = rng.normal(size=3)
        lam = qft.boost_matrix(rng.uniform(-3, 3), d) @ qft.rotation_matrix(rng.uniform(0, 2 * np.pi), rng.normal(size=3)) @ lam
    return lam


tl, sl = np.array([2.0, 1.0, 0.0, 0.0]), np.array([1.0, 2.0, 0.0, 0.0])
tmin, flips_t, flips_s, ok = np.inf, 0, 0, True
for _ in range(2000):
    lam = random_lorentz(rng)
    ok &= qft.is_lorentz(lam, 1e-9) and lam[0, 0] >= 1.0
    yt, ys = lam @ tl, lam @ sl
    tmin = min(tmin, yt[0])
    flips_t += yt[0] < 0
    flips_s += ys[0] < 0
print("2000 random proper orthochronous transformations (three boosts and rotations each):")
print(f"  timelike (2, 1, 0, 0): time component negative in {flips_t} of 2000; min t' = {tmin:.4f} >= sigma = {math.sqrt(3):.4f}")
print(f"  spacelike (1, 2, 0, 0): time component negative in {flips_s} of 2000")
CHECK(ok, "all random matrices are proper orthochronous Lorentz")
CHECK(flips_t == 0, "a timelike interval keeps its time order")
CHECK(tmin >= math.sqrt(3) - 1e-9, "t' >= sqrt(x^2)")
CHECK(flips_s > 0, "a spacelike interval's time order is frame dependent")

example("4.12", "Particle and antiparticle terms")
tiny = 1e-10
for (t, r) in ((1.0, 2.0), (2.0, 1.0)):
    dp = complex(qft.wightman_function(t - 1j * tiny, r, M))
    dm = complex(qft.wightman_function(-t - 1j * tiny, r, M))
    kind = "spacelike" if r > abs(t) else "timelike "
    print(f"{kind} (t, r) = ({t:g}, {r:g}): D(x) = {cfmt(dp, 7)}   D(-x) = {cfmt(dm, 7)}")
    print(f"                           D(x) - D(-x) = {cfmt(dp - dm, 7)}")
    if r > abs(t):
        CHECK(abs(dp - dm) < 1e-9, "spacelike: the two terms cancel")
    else:
        CHECK(abs((dp - dm) - 1j * special.j1(math.sqrt(3)) / (4 * np.pi * math.sqrt(3))) < 1e-9, "timelike: J1 form")
        CHECK(abs(dm - dp.conjugate()) < 1e-9, "timelike: D(-x) = D(x)*")

example("4.13", "A cancellation, not a zero")
u = complex(qft.sqrt_hamiltonian_amplitude(1.0, 2.0, M))
print("regulated commutator C = D(t - i eps, r) - D(-t - i eps, r) at the spacelike point (1, 2):")
print("    eps        C                C/eps")
for eps in (0.3, 0.1, 0.03, 0.01):
    c = complex(qft.wightman_function(1.0 - 1j * eps, 2.0, M) - qft.wightman_function(-1.0 - 1j * eps, 2.0, M))
    print(f"  {eps:5.2f}   {clean(c.imag):+.5e}i    {c.imag / eps:+.7f}i")
print(f"  eps -> 0 slope: -U(1, 2) = {-u.imag:+.7f}i")
c = complex(qft.wightman_function(1.0 - 1e-6j, 2.0, M) - qft.wightman_function(-1.0 - 1e-6j, 2.0, M))
CHECK(abs(c / 1e-6 + u) < 1e-6, "C/eps -> -U")
CHECK(abs(c.real) < 1e-15, "C is imaginary")

example("4.14", "The regulated commutator by k-integration")
print("Im C, C = <0|[phi(t, x), phi(0)]|0> regulated by e^{-eps E}, m = 1:")
print("  (t, r)      eps = 0.3      eps = 0.1      eps = 0.03     eps -> 0")
for t, r in ((1.0, 2.0), (2.0, 1.0)):
    row = []
    for eps in (0.3, 0.1, 0.03):
        num = qft.pauli_jordan_numeric(t, r, M, eps)
        cf = complex(qft.wightman_function(t - 1j * eps, r, M) - qft.wightman_function(-t - 1j * eps, r, M))
        CHECK(abs(num - cf) < 1e-11, "(%g, %g), eps = %g: k-integral = K1 form", t, r, eps)
        row.append(num.imag)
    lim = complex(qft.pauli_jordan(t, r, M))
    print(f"  ({t:g}, {r:g})   " + "".join(f"{v:+.5e}i " for v in row) + f"  {clean(lim.imag):+.5e}i")
    cont = complex(qft.wightman_function(t - 1e-10j, r, M) - qft.wightman_function(-t - 1e-10j, r, M))
    CHECK(abs(cont - lim) < 1e-8, "(%g, %g): eps -> 0 of the K1 form = pauli_jordan", t, r)
print("each k-integral = D(t - i eps, r) - D(-t - i eps, r) to 1e-11")

example("4.15", "From K1 to J1")
x = math.sqrt(3.0)
k_up, k_dn = special.kv(1, 1j * x), special.kv(1, -1j * x)
print(f"x = m sigma = sqrt 3 = {x:.6f}")
print(f"K1(+ix) = {cfmt(k_up, 7)}   -(pi/2) H1^(2)(x) = {cfmt(-np.pi / 2 * special.hankel2(1, x), 7)}")
print(f"K1(-ix) = {cfmt(k_dn, 7)}   -(pi/2) H1^(1)(x) = {cfmt(-np.pi / 2 * special.hankel1(1, x), 7)}")
print(f"K1(+ix) + K1(-ix) = {cfmt(k_up + k_dn, 7)}   -pi J1(x) = {-np.pi * special.j1(x):+.7f}")
pj = complex(qft.pauli_jordan(2.0, 1.0, M))
print(f"pauli_jordan(2, 1, 1) = {pj.imag:.10f} i = i m J1(m sigma)/(4 pi sigma)")
CHECK(abs(k_up + np.pi / 2 * special.hankel2(1, x)) < 1e-14, "K1(ix) = -(pi/2) H2")
CHECK(abs(k_dn + np.pi / 2 * special.hankel1(1, x)) < 1e-14, "K1(-ix) = -(pi/2) H1")
CHECK(abs(k_up + k_dn + np.pi * special.j1(x)) < 1e-14, "sum = -pi J1")
CHECK_CLOSE(pj.imag, special.j1(x) / (4 * np.pi * x), 1e-14, "pauli_jordan(2, 1)")
CHECK(complex(qft.pauli_jordan(-2.0, 1.0, M)).imag == -pj.imag, "odd in t")

example("4.16", "The light-cone delta function")
r = 1.0
print("regulated massless commutator at r = 1, integrated over 0 < t < infinity:")
for eps in (0.05, 0.01, 0.002):
    f = lambda t: ((1 / (r * r - (t - 1j * eps) ** 2) - 1 / (r * r - (t + 1j * eps) ** 2)) / (4 * np.pi**2)).imag
    val = integrate.quad(f, 0, r, limit=500)[0] + integrate.quad(f, r, np.inf, limit=500)[0]
    exact = -1 / (4 * np.pi * r) + math.atan(eps / r) / (2 * np.pi**2 * r)
    print(f"  eps = {eps:<6} integral = {val:+.7f}i   closed form {exact:+.7f}i")
    CHECK_CLOSE(val, exact, 1e-10, "regulated light-cone integral")
print(f"  eps -> 0       -1/(4 pi r) = {-1 / (4 * np.pi * r):+.7f}i")
CHECK_CLOSE(-1 / (4 * np.pi), -0.0795775, 1e-7, "-1/(4 pi)")

# ============================================================================
# 4.3 Green's functions and the i eps
# ============================================================================
example("4.17", "Three Green's functions, one jump")
d = 1e-7
print("one mode, omega = 1, eps -> 0: jump of dG/dt at t = 0, and |(d^2/dt^2 + omega^2) G| at t = 1.3")
for kind in ("feynman", "retarded", "advanced"):
    g = lambda s: complex(qft.mode_propagator(s, 1.0, 0.0, kind))
    jump = (g(2 * d) - g(d)) / d - (g(-d) - g(-2 * d)) / d
    hh, t0 = 1e-3, 1.3
    res = (g(t0 + hh) - 2 * g(t0) + g(t0 - hh)) / hh**2 + g(t0)
    print(f"  {kind:9s} jump = {cfmt(jump, 5)}   residual {abs(res):.1e}")
    CHECK(abs(jump + 1j) < 1e-4, "%s: jump of G' = -i", kind)
    CHECK(abs(res) < 1e-6, "%s: free equation away from t = 0", kind)

example("4.18", "Differences are free solutions")
print("    t     G_R - G_A          -i sin(t)          G_F - G_R          e^{+it}/2")
for t in (-2.0, 2.0):
    gf, gr, ga = (complex(qft.mode_propagator(t, 1.0, 0.0, k)) for k in ("feynman", "retarded", "advanced"))
    print(f"  {t:+4.1f}   {cfmt(gr - ga, 5)}   {cfmt(-1j * math.sin(t), 5)}   {cfmt(gf - gr, 5)}   {cfmt(np.exp(1j * t) / 2, 5)}")
    CHECK(abs((gr - ga) + 1j * math.sin(t)) < 1e-14, "G_R - G_A = commutator at t = %g", t)
    CHECK(abs((gf - gr) - np.exp(1j * t) / 2) < 1e-14, "G_F - G_R = D(-t) at t = %g", t)

example("4.19", "Retarded = theta(t) times the commutator")
print("oscillator, omega = 1: theta(t) <0|[x(t), x(0)]|0> from the grid, against the closed form")
for t in (-1.0, 1.0, 2.0):
    comm = grid_correlator(PSI, E_GRID, X, H_GRID, 0, t) - grid_correlator(PSI, E_GRID, X, H_GRID, 0, -t)
    grid_r = comm if t > 0 else 0j
    gr = complex(qft.mode_propagator(t, 1.0, 0.0, "retarded"))
    print(f"  t = {t:+4.1f}: grid {cfmt(grid_r, 5)}   closed form {cfmt(gr, 5)}")
    CHECK(abs(grid_r - gr) < 1e-4, "retarded = theta * commutator at t = %g", t)

example("4.20", "Feynman = the time-ordered product")
print("oscillator, omega = 1: <0|T x(t) x(0)|0> from the grid, against e^{-i omega |t|}/(2 omega)")
for t in (-2.0, 2.0):
    tg = grid_correlator(PSI, E_GRID, X, H_GRID, 0, abs(t))     # t < 0: <0|x(0)x(t)|0> = <0|x(|t|)x(0)|0>
    gf = complex(qft.mode_propagator(t, 1.0, 1e-12, "feynman"))
    print(f"  t = {t:+4.1f}: grid {cfmt(tg, 5)}   e^(-2i)/2 {cfmt(gf, 5)}")
    CHECK(abs(tg - gf) < 1e-4, "T-product = Feynman at t = %g", t)
    CHECK(abs(gf - np.exp(-2j) / 2) < 1e-11, "Feynman eps -> 0 = e^{-2i}/2")

example("4.21", "Advanced, and the half-and-half")
print("    t     G_A               (G_R + G_A)/2     -i sin(|t|)/2     i Im G_F")
for t in (-2.0, 2.0):
    gf, gr, ga = (complex(qft.mode_propagator(t, 1.0, 0.0, k)) for k in ("feynman", "retarded", "advanced"))
    pv = (gr + ga) / 2
    print(f"  {t:+4.1f}   {cfmt(ga, 5)}   {cfmt(pv, 5)}   {cfmt(-1j * math.sin(abs(t)) / 2, 5)}   {cfmt(1j * gf.imag, 5)}")
    CHECK(abs(ga - (1j * math.sin(t) if t < 0 else 0)) < 1e-14, "advanced = +i theta(-t) sin t")
    CHECK(abs(pv + 1j * math.sin(abs(t)) / 2) < 1e-14, "half-and-half = -i sin|t|/2")
    CHECK(abs(pv - 1j * gf.imag) < 1e-14, "half-and-half = i Im G_F")

example("4.22", "The Feynman propagator depends only on x^2")
print("D_F(t, r) = D(|t| - i0, r) against the invariant form m K1(m s)/(4 pi^2 s), s = sqrt(-x^2 + i0):")
for t, r in ((2.0, 1.0), (-2.0, 1.0), (3.0, math.sqrt(6.0)), (1.0, 2.0), (0.0, math.sqrt(3.0))):
    df = complex(qft.wightman_function(abs(t) - 1e-12j, r, M))
    x2 = t * t - r * r
    s = np.sqrt(complex(-x2, 1e-12))
    inv = M * special.kv(1, M * s) / (4 * np.pi**2 * s)
    print(f"  ({t:+.3f}, {r:.3f})  x^2 = {x2:+.1f}   D_F = {cfmt(df, 7)}   {cfmt(inv, 7)}")
    CHECK(abs(df - inv) < 1e-9, "D_F = invariant form at (%g, %g)", t, r)

example("4.23", "The i eps projects onto the vacuum")
x0 = 2.0
psi0 = (np.exp(-(X - x0) ** 2 / 2) / np.pi**0.25).astype(complex)
print(f"ground state displaced to x0 = {x0:g} (|alpha|^2 = {x0 * x0 / 2:g}), evolved with exp(-i H T (1 - i eps)):")
print("   eps     T    eps T    |<0|psi>|^2 grid    exp(-|alpha|^2 e^{-2 eps T})")
for eps, T in ((0.0, 20.0), (0.05, 20.0), (0.05, 40.0), (0.1, 20.0), (0.1, 60.0)):
    psi = qft.evolve(HAM, psi0, T * (1 - 1j * eps))
    psi = psi / math.sqrt(qft.norm_on_grid(psi, H_GRID))
    fid = abs(np.sum(PSI[:, 0] * psi) * H_GRID) ** 2
    pred = math.exp(-x0 * x0 / 2 * math.exp(-2 * eps * T))
    print(f"  {eps:5.2f}  {T:4.0f}   {eps * T:4.1f}      {fid:.5f}              {pred:.5f}")
    CHECK(abs(fid - pred) < 1e-4, "vacuum projection at eps = %g, T = %g", eps, T)

example("4.24", "Wick rotation: the Euclidean propagator")
print("int dk/(2 pi) e^{ik tau}/(k^2 + omega^2) by Fourier quadrature, against G_F(t = -i tau) = e^{-omega tau}/(2 omega):")
for tau in (0.5, 1.0, 2.0):
    num = integrate.quad(lambda k: 1 / (k * k + 1.0), 0, np.inf, weight="cos", wvar=tau)[0] / np.pi
    print(f"  tau = {tau:3.1f}:  numeric {num:.8f}   e^(-tau)/2 {math.exp(-tau) / 2:.8f}")
    CHECK_CLOSE(num, math.exp(-tau) / 2, 1e-9, "Euclidean propagator at tau = %g" % tau)

# ============================================================================
# 4.4 One mode, numerically
# ============================================================================
example("4.25", "Where the Feynman poles sit")
omega, eps = 1.0, 0.1
wp = np.sqrt(omega**2 - 1j * eps)
print(f"omega = 1, eps = 0.1: poles of 1/(k0^2 - omega^2 + i eps) at k0 = +-omega'")
print(f"omega' = sqrt(omega^2 - i eps) = {wp.real:.7f} {wp.imag:+.7f}i")
print(f"-sqrt((|1 - 0.1i| - 1)/2) = {-math.sqrt((math.hypot(1, 0.1) - 1) / 2):+.7f}")
print(f"first order: omega - i eps/(2 omega) = 1 - 0.05i; second order: real part 1 + eps^2/(8 omega^3) = {1 + eps**2 / 8:.7f}")
CHECK_CLOSE(wp.imag, -math.sqrt((math.hypot(1, 0.1) - 1) / 2), 1e-15, "Im omega'")
CHECK_CLOSE(wp.real, math.sqrt((math.hypot(1, 0.1) + 1) / 2), 1e-15, "Re omega'")
CHECK(abs(wp - (1 - 0.05j + 0.00125)) < 1e-4, "second-order expansion")

example("4.26", "Residues by a contour integral")
t = 2.0
print("t = +2: G = -2 pi i x (residues below the axis), each by a numerical circle integral")
th = np.linspace(0, 2 * np.pi, 4001)[:-1]


def circle_residue(f, z0, rad=0.02):
    z = z0 + rad * np.exp(1j * th)
    return np.mean(f(z) * rad * np.exp(1j * th))          # (1/(2 pi i)) closed integral f dz


for kind, gt, poles in (("feynman", lambda k: 1j / (k * k - 1 + 0.1j), [wp]),
                        ("retarded", lambda k: 1j / ((k + 0.1j) ** 2 - 1), [1 - 0.1j, -1 - 0.1j])):
    res = sum(circle_residue(lambda k: np.exp(-1j * k * t) * gt(k) / (2 * np.pi), z) for z in poles)
    g = -2j * np.pi * res                 # t > 0: close below, clockwise
    cf = complex(qft.mode_propagator(t, 1.0, 0.1, kind))
    print(f"  {kind:9s} t = +2: contour {cfmt(g, 7)}   closed form {cfmt(cf, 7)}")
    CHECK(abs(g - cf) < 1e-12, "%s residue = closed form", kind)
print(f"  retarded check: -i e^(-0.2) sin 2 = {cfmt(-1j * math.exp(-0.2) * math.sin(2), 7)}")
print(f"  decay rates: |G_F| ~ e^(-{-wp.imag:.4f}|t|)   G_R envelope ~ e^(-0.1 t)")
CHECK_CLOSE(complex(qft.mode_propagator(2.0, 1.0, 0.1, "retarded")).imag, -math.exp(-0.2) * math.sin(2), 1e-15, "retarded value")

example("4.27", "Approaching eps -> 0")
t = 2.0
g0 = np.exp(-2j) / 2
slope = g0 * (-1j * t - 1.0) * (-1j / 2)
print(f"predicted slope dG_F/deps = (e^(-2i)/2)(-2i - 1)(-i/2) = {cfmt(slope, 7)}")
for e in (0.1, 0.01, 0.001):
    g = complex(qft.mode_propagator(t, 1.0, e, "feynman"))
    print(f"  eps = {e:<6} G_F(2) = {cfmt(g, 7)}   (G_F - e^(-2i)/2)/eps = {cfmt((g - g0) / e, 5)}")
gz = complex(qft.mode_propagator(t, 1.0, 1e-12, "feynman"))
print(f"  eps -> 0   G_F(2) = {cfmt(gz, 7)}   e^(-2i)/2 = {cfmt(g0, 7)}")
g = complex(qft.mode_propagator(t, 1.0, 1e-6, "feynman"))
CHECK(abs((g - g0) / 1e-6 - slope) < 1e-5, "linear approach with the predicted slope")
CHECK_CLOSE(gz.real, math.cos(2.0) / 2, 1e-11, "Re G_F(2) -> cos(2)/2 = -0.2080734183")

example("4.28", "No contour: integrating along the real k0 axis")
print("omega = 1, eps = 0.1: G(t) = int dk0/(2 pi) e^{-i k0 t} G~(k0) on the real k0 axis")
print("  prescription     t     numeric                       closed form")
for kind in ("feynman", "retarded", "advanced"):
    for t in (2.0, -2.0):
        num = qft.mode_propagator_numeric(t, 1.0, 0.1, kind)
        cf = complex(qft.mode_propagator(t, 1.0, 0.1, kind))
        print(f"  {kind:10s}  {t:+5.1f}   {cfmt(num)}   {cfmt(cf)}")
        CHECK(abs(num - cf) < 1e-9, "%s, t = %+g: numeric = closed form", kind, t)

example("4.29", "The sign of eps picks the arrow of time")
print("Feynman form with eps = -0.1, omega = 1: real-axis integral, -conj G_F(+0.1), mode_propagator(eps = -0.1)")
for t in (2.0, -2.0):
    num = qft.mode_propagator_numeric(t, 1.0, -0.1, "feynman")
    anti = -np.conj(complex(qft.mode_propagator(t, 1.0, 0.1, "feynman")))
    naive = complex(first_version_mode_propagator(t, 1.0, -0.1, "feynman"))
    print(f"  t = {t:+4.1f}:  {cfmt(num)}   {cfmt(anti)}   {cfmt(naive)}")
    CHECK(abs(num - anti) < 1e-9, "anti-Feynman integral = -conj(G_F)")
    CHECK(abs(naive - num) > 0.1, "the first version's principal root does not apply at eps < 0")
    CHECK(abs(complex(qft.mode_propagator(t, 1.0, -0.1, "feynman")) - num) < 1e-9,
          "the module's mode_propagator (root with Im w < 0) agrees at eps < 0")

# ============================================================================
print("\n--- Exercise answers")
c2 = grid_correlator(PSI, E_GRID, X, H_GRID, 0, 2.0)
amp1 = float(((PSI[:, 0] * X * H_GRID) @ PSI[:, 1]) ** 2)
shift_phase, shift_amp = 2 * H_GRID**2 / 8 * math.sin(2) / 2, (amp1 - 0.5) * math.cos(2)
print(f"4.3  grid <0|x(2)x(0)|0> = {cfmt(c2, 5)}   e^(-2i)/2 = {cfmt(np.exp(-2j) / 2, 5)}   h^2/8 = {H_GRID**2 / 8:.2e}")
print(f"     real-part shift {c2.real - math.cos(2) / 2:.2e} = phase lag {shift_phase:.2e} + weight {shift_amp:.2e}")
CHECK(abs(c2 - np.exp(-2j) / 2) < 1e-4, "grid correlator at t = 2")
CHECK_CLOSE(c2.real - math.cos(2) / 2, shift_phase + shift_amp, 2e-6, "real-part shift = phase lag + weight deficit")
r = 0.01
ratio = float(qft.wightman_function(0.0, r, M).real) * 4 * np.pi**2 * r * r
series = 1 + 0.5 * r**2 * (math.log(r / 2) + np.euler_gamma - 0.5)
c1x = grid_correlator(PSI, E_GRID, X, H_GRID, 1, 1.0)
print(f"4.12 <1|x(1)x(0)|1> = (e^i + 2e^-i)/2 = {cfmt((np.exp(1j) + 2 * np.exp(-1j)) / 2, 5)}   grid {cfmt(c1x, 5)}")
CHECK(abs((np.exp(1j) + 2 * np.exp(-1j)) / 2 - (0.81045 - 0.42074j)) < 1e-5, "Exercise 4.12 value")
CHECK(abs(c1x - (0.81045 - 0.42074j)) < 2e-4, "grid agrees")
print(f"4.4  D(0.01)/(1/(4 pi^2 r^2)) = {ratio:.6f}   series {series:.6f}")
CHECK_CLOSE(ratio, series, 1e-8, "small-r series of mr K1(mr)")
r = 10.0
asym = M / (4 * np.pi**2 * r) * math.sqrt(np.pi / (2 * M * r)) * math.exp(-M * r)
ratio = float(qft.wightman_function(0.0, r, M).real) / asym
series, term = 1.0, 1.0
for k in range(1, 6):
    term *= (4 - (2 * k - 1) ** 2) / (k * 8 * r)
    series += term
print(f"4.5  D(10)/leading form = {ratio:.6f}   Hankel series to 1/x^5 {series:.6f}   3/(8x) = {3 / 80:.4f}")
CHECK_CLOSE(ratio, series, 1e-6, "Hankel series at x = 10")
a2, n2 = 0.1, 600
K2 = qft.lattice_kg_stiffness(n2, a2, M)
w2b, v2b = linalg.eigh(K2)
corr2 = (v2b[0, :] / np.sqrt(w2b)) @ v2b.T / (2 * a2)
rat2 = corr2[10] / (special.k0(1.0) / (2 * np.pi))
print(f"4.9  lattice/continuum at r = 1, a = 0.1: {rat2:.5f}   (a = 0.05: {corr[20] / (special.k0(1.0) / (2 * np.pi)):.5f})")
CHECK_CLOSE(rat2, 0.99917, 1e-5, "a = 0.1 ratio")
CHECK_CLOSE((1 - rat2) / (1 - corr[20] / (special.k0(1.0) / (2 * np.pi))), 4.0, 0.02, "O(a^2) scaling")
u = complex(qft.sqrt_hamiltonian_amplitude(1.0, 2.0, M))
devs = []
for e in (0.3, 0.03):
    c = complex(qft.wightman_function(1.0 - 1j * e, 2.0, M) - qft.wightman_function(-1.0 - 1j * e, 2.0, M))
    devs.append(abs(c.imag / e + u.imag))
print(f"4.14 |C/eps + U|: {devs[0]:.2e} at eps = 0.3, {devs[1]:.2e} at eps = 0.03, ratio {devs[0] / devs[1]:.1f}")
CHECK(80 < devs[0] / devs[1] < 100, "C/eps + U scales like eps^2")
print(f"4.16 m^2/(8 pi) = {1 / (8 * np.pi):.7f};  m J1(m sigma)/(4 pi sigma) at sigma = 1e-4: {special.j1(1e-4) / (4 * np.pi * 1e-4):.7f}")
CHECK_CLOSE(special.j1(1e-4) / (4 * np.pi * 1e-4), 1 / (8 * np.pi), 1e-9, "small-sigma limit")
et = -math.log(-math.log(0.99) / 2) / 2
print(f"4.25 eps T for vacuum weight 0.99: {et:.3f}")
CHECK_CLOSE(math.exp(-2 * math.exp(-2 * et)), 0.99, 1e-12, "eps T for 0.99")
w3 = np.sqrt(9 - 0.1j)
print(f"4.27 omega = 3, eps = 0.1: omega' = {w3.real:.7f} {w3.imag:+.7f}i   eps/(2 omega) = {0.1 / 6:.7f}")
CHECK_CLOSE(-w3.imag, 0.1 / 6, 1e-6, "Im omega' ~ eps/(2 omega)")
wbar = np.sqrt(1 + 0.1j)
wneg = -wbar
gfix = np.exp(-1j * wneg * 2.0) / (2 * wneg)
num = qft.mode_propagator_numeric(2.0, 1.0, -0.1, "feynman")
print(f"4.31 root with Im w < 0: w = {wneg.real:+.7f} {wneg.imag:+.7f}i;  e^(-2iw)/(2w) = {cfmt(gfix)}   real-axis {cfmt(num)}")
CHECK(abs(gfix - num) < 1e-9, "the Im w < 0 root reproduces the anti-Feynman integral")
CHECK(abs(complex(qft.mode_propagator(2.0, 1.0, -0.1, "feynman")) - gfix) < 1e-12, "qft.mode_propagator uses this root")

sys.exit(book_finish(4))
