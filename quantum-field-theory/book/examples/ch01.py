"""ch01.py - the worked examples of Chapter 1, "Why Fields: Relativity,
Causality and Natural Units", self-checking.

Every number the chapter quotes is printed here and checked against an
independent value: a CODATA table entry, a closed form, a hand computation or
a second method. Run: make -C quantum-field-theory book-check CH=1
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qft

from scipy import constants as sc, special

CODATA = sc.physical_constants
G = qft.METRIC
M_PI_MEV = 139.57039      # charged pion, MeV (PDG)


def nz(x, digits=6):
    """Round for printing, turning -0.0 into 0.0."""
    return round(float(x), digits) + 0.0


def tiny(x, floor):
    """A round-off-sized deviation, printed as a bound rather than platform-dependent digits."""
    return f"< {floor:.0e}" if x < floor else f"{x:.2e}"


def gamma_of(v):
    return 1.0 / math.sqrt(1.0 - v * v)


def wigner_angle(v1, v2):
    """Rotation left over by B_y(v2) B_x(v1), from the module's polar decomposition."""
    lam = qft.boost_matrix(math.atanh(v2), (0, 1, 0)) @ qft.boost_matrix(math.atanh(v1), (1, 0, 0))
    _, rot, angle = qft.boost_rotation_decomposition(lam)
    return lam, rot, angle


def sqrt_kernel_closed(r, m, eps=0.0):
    """Position kernel of sqrt(p^2 + m^2) e^{-eps E}: -d/d(eps) of U(-i eps, r)."""
    s = math.sqrt(r * r + eps * eps)
    return -(m * m / (2 * math.pi**2)) * (special.kv(2, m * s) / s**2
                                          - eps * eps * m * special.kv(3, m * s) / s**3)


# ----------------------------------------------------------------------------
# 1.1 Natural units
# ----------------------------------------------------------------------------

example("1.1", "The conversion constants")
hbarc = qft.HBARC_MEV_FM
hbar_gev_s = sc.hbar / (1e9 * sc.eV)
print(f"hbar c = {hbarc:.8f} MeV fm = {qft.HBARC_GEV_FM:.8f} GeV fm")
print(f"1 GeV^-1 = {qft.HBARC_GEV_FM:.8f} fm (length) = {hbar_gev_s:.7e} s (time)")
print(f"1 GeV^-2 = (hbar c)^2 = {qft.GEV_INV2_MB:.8f} mb;  1 fm = {1 / qft.HBARC_GEV_FM:.7f} GeV^-1")
CHECK_CLOSE(hbarc, CODATA["reduced Planck constant times c in MeV fm"][0], 1e-12,
            "hbar c against the CODATA table entry")
CHECK_CLOSE(hbar_gev_s * 1e9, CODATA["reduced Planck constant in eV s"][0], 1e-12,
            "hbar in GeV s against the CODATA entry in eV s")
CHECK_CLOSE(qft.GEV_INV2_MB, 0.3893793721, 1e-9, "(hbar c)^2 = 0.38937937 GeV^2 mb")
CHECK_CLOSE(qft.HBARC_GEV_FM / (sc.c * 1e15), hbar_gev_s, 1e-12,
            "a length of 1 GeV^-1 divided by c is the time 1 GeV^-1")

example("1.2", "Atomic scales in natural units")
alpha = qft.ALPHA
m_e = qft.M_E_MEV
a0_fm = 1.0 / (alpha * m_e) * hbarc
ry_ev = 0.5 * alpha**2 * m_e * 1e6
print(f"alpha = e^2/(4 pi) = 1/{1 / alpha:.6f}   m_e = {m_e:.8f} MeV")
print(f"a0 = 1/(alpha m_e) = {1 / (alpha * m_e):.6f} MeV^-1 = {a0_fm:.1f} fm")
print(f"Ry = alpha^2 m_e/2 = {ry_ev:.7f} eV;  v/c in the 1s orbit = alpha = {alpha:.7f}")
CHECK_CLOSE(a0_fm, CODATA["Bohr radius"][0] * 1e15, 1e-9, "a0 = 1/(alpha m_e) against CODATA")
CHECK_CLOSE(ry_ev, CODATA["Rydberg constant times hc in eV"][0], 1e-9, "Ry = alpha^2 m_e/2 against CODATA")
CHECK_CLOSE(alpha, sc.e**2 / (4 * math.pi * sc.epsilon_0 * sc.hbar * sc.c), 1e-9,
            "alpha = e^2/(4 pi eps0 hbar c) in SI")

example("1.3", "Compton wavelengths of four particles")
masses = [("electron", m_e, CODATA["reduced Compton wavelength"][0]),
          ("muon", qft.LEPTON_MASSES_GEV["mu"] * 1e3, CODATA["reduced muon Compton wavelength"][0]),
          ("charged pion", M_PI_MEV, None),
          ("proton", CODATA["proton mass energy equivalent in MeV"][0],
           CODATA["reduced proton Compton wavelength"][0])]
print("particle        mc^2 (MeV)     hbar/(mc) (fm)")
for name, mass, codata in masses:
    lam = float(qft.compton_wavelength_fm(mass))
    print(f"{name:14s} {mass:12.6f}   {lam:14.6f}")
    if codata is not None:
        CHECK_CLOSE(lam, codata * 1e15, 1e-8, f"{name} reduced Compton wavelength against CODATA")
    else:
        CHECK_CLOSE(lam * mass, 197.3269804, 1e-9, "pion: lambda m = hbar c")

example("1.4", "The Thomson cross section in barns")
sigma_t_nat = 8 * math.pi * alpha**2 / (3 * (m_e * 1e-3) ** 2)     # GeV^-2
sigma_t_b = sigma_t_nat * qft.GEV_INV2_MB * 1e-3
print(f"sigma_T = 8 pi alpha^2/(3 m_e^2) = {sigma_t_nat:.6f} GeV^-2 = {sigma_t_b:.6f} b")
print(f"classical electron radius r_e = alpha/m_e = {alpha / m_e * hbarc:.6f} fm")
CHECK_CLOSE(sigma_t_b, CODATA["Thomson cross section"][0] / 1e-28, 1e-9, "sigma_T against CODATA")
CHECK_CLOSE(sigma_t_b, float(qft.thomson_cross_section()), 1e-9, "sigma_T against (8 pi/3) r_e^2 in SI")
CHECK_CLOSE(alpha / m_e * hbarc, CODATA["classical electron radius"][0] * 1e15, 1e-9,
            "r_e against CODATA")

example("1.5", "Muon pairs at 10 GeV")
s = 10.0**2
sigma_mumu = 4 * math.pi * alpha**2 / (3 * s)
print(f"sigma(e+e- -> mu+mu-) = 4 pi alpha^2/(3 s), sqrt(s) = 10 GeV:")
print(f"  {sigma_mumu:.6e} GeV^-2 = {sigma_mumu * qft.GEV_INV2_MB * 1e6:.5f} nb"
      f"   (= {4 * math.pi * alpha**2 / 3 * qft.GEV_INV2_MB * 1e6:.4f} nb / s[GeV^2])")
print(f"  area ratio to Thomson: {sigma_mumu / sigma_t_nat:.4e} = 0.5 (m_e/sqrt s)^2")
CHECK_CLOSE(sigma_mumu * qft.GEV_INV2_MB * 1e6, 0.86855, 1e-4, "0.8686 nb by hand")
CHECK_CLOSE(sigma_mumu / sigma_t_nat, 0.5 * (m_e * 1e-3 / 10.0) ** 2, 1e-12,
            "ratio = m_e^2/(2 s)")

# ----------------------------------------------------------------------------
# 1.2 The Lorentz group
# ----------------------------------------------------------------------------

example("1.6", "Minkowski products and the mass shell")
x = np.array([3.0, 1.0, 2.0, 2.0])
y = np.array([1.0, 0.0, 0.0, 1.0])
print(f"x = {x.tolist()}, y = {y.tolist()}: x.y = {qft.minkowski_dot(x, y):+.1f}, "
      f"x.x = {qft.minkowski_dot(x, x):+.1f}, y.y = {qft.minkowski_dot(y, y):+.1f}")
CHECK(qft.minkowski_dot(x, y) == 3.0 - 2.0, "x.y = 3 - 2 by hand")
CHECK(qft.minkowski_dot(x, x) == 0.0 and qft.minkowski_dot(y, y) == 0.0, "both are lightlike")
pvec = np.array([0.3, -0.4, 1.2])
mass = 0.938272
p4 = np.concatenate([[math.sqrt(mass**2 + pvec @ pvec)], pvec])
p4b = qft.boost_matrix(1.7, (1, 2, -1)) @ p4
print(f"proton p = {np.round(p4, 6).tolist()} GeV: p.p = {qft.minkowski_dot(p4, p4):.6f} GeV^2 = m^2")
print(f"after a boost (eta = 1.7): E' = {p4b[0]:.6f} GeV, p'.p' = {qft.minkowski_dot(p4b, p4b):.6f} GeV^2")
CHECK_CLOSE(qft.minkowski_dot(p4, p4), mass**2, 1e-12, "on shell: p.p = m^2")
CHECK_CLOSE(qft.minkowski_dot(p4b, p4b), mass**2, 1e-12, "still m^2 after the boost")
CHECK_CLOSE(x @ G @ y, qft.minkowski_dot(x, y), 1e-15, "x^T g y = minkowski_dot")

example("1.7", "Testing Lambda^T g Lambda = g")
cands = {
    "boost, v = 0.6 along x": qft.boost_matrix(math.atanh(0.6)),
    "rotation by 40 deg about (1, 1, 0)": qft.rotation_matrix(math.radians(40), (1, 1, 0)),
    "Galilean boost x' = x - 0.6 t": np.array([[1, 0, 0, 0], [-0.6, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1.0]]),
}
for name, lam in cands.items():
    dev = np.max(np.abs(lam.T @ G @ lam - G))
    print(f"{name:36s} max |L^T g L - g| = {tiny(dev, 1e-15)}   is_lorentz: {qft.is_lorentz(lam)}")
    CHECK(qft.is_lorentz(lam) == (dev < 1e-15), "%s: is_lorentz agrees with the deviation", name)
gal = cands["Galilean boost x' = x - 0.6 t"]
defect = gal.T @ G @ gal - G
print(f"Galilean defect: (L^T g L - g)_00 = {defect[0, 0]:+.2f}, _01 = {defect[0, 1]:+.2f}")
CHECK(qft.is_lorentz(cands["boost, v = 0.6 along x"]), "boost is Lorentz")
CHECK(qft.is_lorentz(cands["rotation by 40 deg about (1, 1, 0)"]), "rotation is Lorentz")
CHECK(not qft.is_lorentz(gal), "Galilean boost is not")
CHECK_CLOSE(defect[0, 0], -0.36, 1e-15, "defect_00 = -v^2")
CHECK_CLOSE(defect[0, 1], 0.6, 1e-15, "defect_01 = +v")

example("1.8", "The boost matrix for v = 0.6")
eta = math.atanh(0.6)
b = qft.boost_matrix(eta)
print(f"eta = atanh 0.6 = {eta:.8f};  gamma = cosh eta = {b[0, 0]:.6f}, gamma v = sinh eta = {b[0, 1]:.6f}")
for name, k in (("forward light ray (1, 1, 0, 0)", np.array([1.0, 1, 0, 0])),
                ("backward light ray (1, -1, 0, 0)", np.array([1.0, -1, 0, 0]))):
    kb = b @ k
    print(f"{name}: -> {np.round(kb, 6).tolist()} = {kb[0] / k[0]:.6f} x itself")
print(f"e^eta = {math.exp(eta):.6f} = sqrt((1 + v)/(1 - v)) = {math.sqrt(1.6 / 0.4):.6f}")
CHECK_CLOSE(b[0, 0], gamma_of(0.6), 1e-14, "gamma = 1.25")
CHECK_CLOSE(b[0, 1], 0.75, 1e-14, "gamma v = 0.75")
CHECK(np.allclose(b @ np.array([1.0, 1, 0, 0]), 2.0 * np.array([1.0, 1, 0, 0]), atol=1e-14),
      "forward ray is an eigenvector with eigenvalue e^eta = 2")
CHECK(np.allclose(b @ np.array([1.0, -1, 0, 0]), 0.5 * np.array([1.0, -1, 0, 0]), atol=1e-14),
      "backward ray: eigenvalue e^-eta = 1/2")

example("1.9", "Rapidities add: 0.6 and 0.8")
eta1, eta2 = math.atanh(0.6), math.atanh(0.8)
b12 = qft.boost_matrix(eta1) @ qft.boost_matrix(eta2)
v12 = b12[0, 1] / b12[0, 0]
print(f"atanh(0.6) = {eta1:.8f} = ln 2,  atanh(0.8) = {eta2:.8f} = ln 3")
print(f"B(0.6) B(0.8): v = {v12:.8f};  (0.6 + 0.8)/(1 + 0.48) = {1.4 / 1.48:.8f} = 35/37")
print(f"velocity_addition(0.6, 0.8) = {qft.velocity_addition(0.6, 0.8):.8f};  naive sum 1.4")
CHECK_CLOSE(eta1, math.log(2), 1e-14, "atanh 0.6 = ln 2")
CHECK_CLOSE(eta2, math.log(3), 1e-14, "atanh 0.8 = ln 3")
CHECK(np.max(np.abs(b12 - qft.boost_matrix(math.log(6)))) < 1e-13, "B(ln 2) B(ln 3) = B(ln 6)")
CHECK_CLOSE(v12, 35 / 37, 1e-14, "composed velocity 35/37")
CHECK_CLOSE(qft.velocity_addition(0.6, 0.8), math.tanh(math.log(6)), 1e-14, "tanh ln 6 = 35/37")

example("1.10", "A random Lorentz transformation")
rng = np.random.default_rng(1)
lam = np.eye(4)
for _ in range(3):
    lam = qft.rotation_matrix(rng.uniform(0, 2 * np.pi), rng.normal(size=3)) @ lam
    lam = qft.boost_matrix(rng.uniform(-2, 2), rng.normal(size=3)) @ lam
xe = np.array([1.0, 2.0, -0.5, 0.3])
xp = lam @ xe
print(f"x = {xe.tolist()}  ->  x' = {np.round(xp, 6).tolist()}")
print(f"x.x = {qft.minkowski_dot(xe, xe):.8f},  x'.x' = {qft.minkowski_dot(xp, xp):.8f}")
print(f"Lambda^0_0 = {lam[0, 0]:.6f} >= 1, det Lambda = {np.linalg.det(lam):.6f}")
CHECK(qft.is_lorentz(lam, 1e-12), "Lambda^T g Lambda = g to 1e-12")
CHECK_CLOSE(qft.minkowski_dot(xp, xp), -3.34, 1e-11, "interval -3.34 invariant")
CHECK_CLOSE(qft.minkowski_dot(xe, xe), 1 - 4 - 0.25 - 0.09, 1e-15, "x.x by hand")
CHECK(lam[0, 0] >= 1.0 and abs(np.linalg.det(lam) - 1) < 1e-10, "proper orthochronous")
CHECK_CLOSE(xp[0], 2.400131, 1e-6, "x'^0 as quoted")
inv = G @ lam.T @ G
CHECK(np.allclose(inv @ lam, np.eye(4), atol=1e-11), "Lambda^-1 = g Lambda^T g")

example("1.11", "Boosts along x and y do not commute")
bx = qft.boost_matrix(math.atanh(0.6), (1, 0, 0))
by = qft.boost_matrix(math.atanh(0.8), (0, 1, 0))
lyx, lxy = by @ bx, bx @ by
print(f"B_y(0.8) B_x(0.6), spatial block:\n{np.array2string(lyx[1:, 1:], precision=6, suppress_small=True)}")
print(f"max |B_y B_x - B_x B_y| = {np.max(np.abs(lyx - lxy)):.6f}")
print(f"asymmetry of B_y B_x: entry (1,2) = {lyx[1, 2]:.6f}, entry (2,1) = {lyx[2, 1]:.6f}")
print(f"same four-velocity column?  B_y B_x: {np.round(lyx[:, 0], 6).tolist()}")
print(f"                            B_x B_y: {np.round(lxy[:, 0], 6).tolist()}")
CHECK_CLOSE(lyx[1, 2], 0.0, 1e-15, "(B_y B_x)_12 = 0")
CHECK_CLOSE(lyx[2, 1], gamma_of(0.6) * 0.6 * gamma_of(0.8) * 0.8, 1e-14,
            "(B_y B_x)_21 = g1 v1 g2 v2 = 1")
CHECK_CLOSE(np.max(np.abs(lyx - lxy)), 1.0, 1e-14, "commutator size 1")
CHECK_CLOSE(lyx[0, 0], gamma_of(0.6) * gamma_of(0.8), 1e-14, "gamma of product = g1 g2 = 25/12")

example("1.12", "Thomas-Wigner angles")
print("  v1     v2     angle (deg)   cos(angle)    (g1 + g2)/(1 + g1 g2)")
for v1, v2 in ((0.6, 0.6), (0.6, 0.9), (0.9, 0.9), (0.99, 0.99)):
    _, rot, ang = wigner_angle(v1, v2)
    g1, g2 = gamma_of(v1), gamma_of(v2)
    form = (g1 + g2) / (1 + g1 * g2)
    print(f"{v1:5.2f}  {v2:5.2f}   {math.degrees(ang):10.6f}   {math.cos(ang):.8f}    {form:.8f}")
    CHECK_CLOSE(math.cos(ang), form, 1e-12, f"cos theta formula at ({v1}, {v2})")
    CHECK(np.allclose(rot[1:, 1:].T @ rot[1:, 1:], np.eye(3), atol=1e-12)
          and abs(rot[0, 0] - 1) < 1e-12, "leftover is a pure rotation")
_, rot, ang = wigner_angle(0.01, 0.01)
print(f"slow boosts v1 = v2 = 0.01: angle = {ang:.6e} rad;  v1 v2/2 = {0.01 * 0.01 / 2:.6e}")
CHECK_CLOSE(ang, 5e-5, 1e-4, "small-velocity limit v1 v2/2")
_, rot, ang = wigner_angle(0.6, 0.6)
same = np.allclose(rot, qft.rotation_matrix(ang, (0, 0, 1)), atol=1e-12)
print(f"(0.6, 0.6): leftover R = rotation_matrix(+{math.degrees(ang):.4f} deg, z axis): {same}")
CHECK(same, "R is a rotation by +theta about +z")

# ----------------------------------------------------------------------------
# 1.3 Causality
# ----------------------------------------------------------------------------

example("1.13", "Classifying intervals")
events = [("(1, 0.4)", np.array([1.0, 0.4, 0, 0])), ("(0.4, 1)", np.array([0.4, 1.0, 0, 0])),
          ("(2, 1, 1, 1)", np.array([2.0, 1, 1, 1])), ("(1, 0.6, 0.8, 0)", np.array([1.0, 0.6, 0.8, 0])),
          ("(1, 1, 1, 1)", np.array([1.0, 1, 1, 1]))]
print("event (t, x...)     x.x       kind        proper time or distance")
kinds = []
for name, ev in events:
    q = qft.minkowski_dot(ev, ev)
    kind = "timelike" if q > 1e-12 else ("spacelike" if q < -1e-12 else "lightlike")
    kinds.append(kind)
    meas = f"tau = {math.sqrt(q):.6f}" if q > 1e-12 else (f"d = {math.sqrt(-q):.6f}" if q < -1e-12 else "0")
    print(f"{name:18s} {q:+8.4f}   {kind:10s}  {meas}")
CHECK(kinds == ["timelike", "spacelike", "timelike", "lightlike", "spacelike"], "classification")
CHECK_CLOSE(math.sqrt(qft.minkowski_dot(events[0][1], events[0][1])), math.sqrt(0.84), 1e-15, "tau = sqrt 0.84")

example("1.14", "One spacelike event, two time orders")
ev_t, ev_s = np.array([1.0, 0.4, 0, 0]), np.array([0.4, 1.0, 0, 0])
print("  eta      v       timelike (1, 0.4): t'    spacelike (0.4, 1): t'")
drift = 0.0
for eta_k in (-1.5, -0.5, -math.atanh(0.4), -0.2, 0.0, 0.5, 1.5):
    bt, bs = qft.boost_matrix(eta_k) @ ev_t, qft.boost_matrix(eta_k) @ ev_s
    drift = max(drift, abs(qft.minkowski_dot(bt, bt) - 0.84), abs(qft.minkowski_dot(bs, bs) + 0.84))
    print(f"{eta_k:+6.3f}  {math.tanh(eta_k):+6.3f}       {nz(bt[0]):+9.6f}                 {nz(bs[0]):+9.6f}")
print(f"largest change of x.x over the boosts: {tiny(drift, 1e-14)}")
CHECK(drift < 1e-14, "intervals invariant along the family")
CHECK_CLOSE((qft.boost_matrix(-math.atanh(0.4)) @ ev_s)[0], 0.0, 1e-15, "t' = 0 at v = -t/x = -0.4")
CHECK((qft.boost_matrix(-1.5) @ ev_t)[0] > 0 and (qft.boost_matrix(1.5) @ ev_t)[0] > 0,
      "timelike event stays in the future")
# the boost convention: x'^0 = gamma (t + v x)
CHECK_CLOSE((qft.boost_matrix(0.5) @ ev_s)[0], math.cosh(0.5) * 0.4 + math.sinh(0.5), 1e-15,
            "t' = gamma(t + v x) with the module's sign")

example("1.15", "A signal at twice the speed of light")
emit, arrive = np.array([0.0, 0, 0, 0]), np.array([1.0, 2.0, 0, 0])
print("frame v     t'(emit)   t'(arrive)   order")
for vv in (0.0, 0.3, 0.5, 0.6, 0.9):
    bb = qft.boost_matrix(-math.atanh(vv))         # frame moving at +v: t' = gamma(t - v x)
    ta = (bb @ arrive)[0]
    order = "emit first" if ta > 1e-12 else ("simultaneous" if abs(ta) < 1e-12 else "ARRIVES FIRST")
    print(f"{vv:4.1f}       {nz((bb @ emit)[0]):+.4f}    {nz(ta):+.6f}    {order}")
CHECK_CLOSE((qft.boost_matrix(-math.atanh(0.6)) @ arrive)[0], -0.25, 1e-14, "t' = 1.25(1 - 1.2) = -0.25")
CHECK_CLOSE((qft.boost_matrix(-math.atanh(0.5)) @ arrive)[0], 0.0, 1e-15, "simultaneous at v = c^2/u")

example("1.16", "Local operations cannot signal")
up, dn = np.array([1, 0], complex), np.array([0, 1], complex)
bell = (np.kron(up, up) + np.kron(dn, dn)) / math.sqrt(2)
rho = np.outer(bell, bell.conj())
rho_b = qft.partial_trace(rho, [2, 2], [1])
ua = np.cos(0.7) * qft.SIGMA_0 - 1j * np.sin(0.7) * qft.SIGMA_Y        # Alice's local rotation
u_loc = qft.kron(ua, qft.SIGMA_0)
rho_b_loc = qft.partial_trace(u_loc @ rho @ qft.dagger(u_loc), [2, 2], [1])
# Alice measures sigma_x and forgets the result: Bob's average state
proj = [(qft.SIGMA_0 + s * qft.SIGMA_X) / 2 for s in (+1, -1)]
rho_b_meas = sum(qft.partial_trace(qft.kron(p, qft.SIGMA_0) @ rho @ qft.kron(p, qft.SIGMA_0), [2, 2], [1])
                 for p in proj)
cnot = np.array([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0]], complex)
prod = np.kron(up, up)
rho0 = np.outer(prod, prod.conj())
hadamard_a = qft.kron((qft.SIGMA_X + qft.SIGMA_Z) / math.sqrt(2), qft.SIGMA_0)
st = hadamard_a @ rho0 @ qft.dagger(hadamard_a)
rho_b_before = qft.partial_trace(st, [2, 2], [1])
rho_b_joint = qft.partial_trace(cnot @ st @ qft.dagger(cnot), [2, 2], [1])
print(f"Bell pair: Bob's <sigma_z> = {qft.expectation(qft.SIGMA_Z, rho_b).real:+.6f}, "
      f"<sigma_x> = {qft.expectation(qft.SIGMA_X, rho_b).real:+.6f}")
print(f"after Alice's local rotation: max |change in rho_B| = {tiny(np.max(np.abs(rho_b_loc - rho_b)), 1e-15)}")
print(f"after Alice's sigma_x measurement: max |change in rho_B| = {tiny(np.max(np.abs(rho_b_meas - rho_b)), 1e-15)}")
comm_norm = np.linalg.norm(qft.commutator(u_loc, qft.kron(qft.SIGMA_0, qft.SIGMA_Z)), 2)
print(f"||[A (x) 1, 1 (x) B]|| for A = U_A, B = sigma_z: {tiny(comm_norm, 1e-15)}")
CHECK(comm_norm < 1e-15, "operators on different qubits commute")
print(f"a joint gate (CNOT) on |+>|up>: Bob's <sigma_z> {qft.expectation(qft.SIGMA_Z, rho_b_before).real:+.6f}"
      f" -> {qft.expectation(qft.SIGMA_Z, rho_b_joint).real:+.6f}")
CHECK(np.max(np.abs(rho_b_loc - rho_b)) < 1e-15, "local unitary leaves rho_B alone")
CHECK(np.max(np.abs(rho_b_meas - rho_b)) < 1e-15, "non-selective local measurement leaves rho_B alone")
CHECK(np.allclose(rho_b, np.eye(2) / 2), "Bob's state is maximally mixed")
CHECK_CLOSE(qft.expectation(qft.SIGMA_Z, rho_b_joint).real, 0.0, 1e-15, "CNOT changes Bob's <sigma_z> to 0")
CHECK_CLOSE(qft.expectation(qft.SIGMA_Z, rho_b_before).real, 1.0, 1e-15, "before CNOT Bob has +1")

example("1.17", "A commutator that grows")
J = 1.0
hxx = J * qft.kron(qft.SIGMA_X, qft.SIGMA_X)
a0op, bop = qft.kron(qft.SIGMA_Z, qft.SIGMA_0), qft.kron(qft.SIGMA_0, qft.SIGMA_Z)
print("  t      ||[A(t), B]||    2|sin 2Jt|")
for tt in (0.0, 0.1, 0.3, math.pi / 4, 1.2):
    w, vecs = np.linalg.eigh(hxx)
    u = vecs @ np.diag(np.exp(-1j * w * tt)) @ vecs.conj().T
    at = qft.dagger(u) @ a0op @ u
    nrm = np.linalg.norm(qft.commutator(at, bop), 2)
    print(f"{tt:5.3f}    {nrm:.8f}       {2 * abs(math.sin(2 * J * tt)):.8f}")
    CHECK_CLOSE(nrm, 2 * abs(math.sin(2 * J * tt)), 1e-12, f"commutator norm at t = {tt:.3f}")

# ----------------------------------------------------------------------------
# 1.4 Why one relativistic particle is not enough
# ----------------------------------------------------------------------------

example("1.18", "Two signs of energy and of density")
pk, mk = 0.75, 1.0
ek = math.hypot(pk, mk)
print(f"p = {pk}, m = {mk}: E = +-sqrt(p^2 + m^2) = +-{ek:.6f}")
hstep = 1e-4
for sgn in (+1, -1):
    phi = lambda t: np.exp(-1j * (sgn * ek * t))             # at x = 0
    dphi = (phi(hstep) - phi(-hstep)) / (2 * hstep)
    rho_kg = (1j / (2 * mk) * (np.conj(phi(0)) * dphi - phi(0) * np.conj(dphi))).real
    print(f"E = {sgn * ek:+.2f}: rho = (i/2m)(phi* d_t phi - c.c.) = {rho_kg:+.6f} = E/m;"
          f"  group velocity dE/dp = {sgn * pk / ek:+.2f}")
    CHECK_CLOSE(rho_kg, sgn * ek / mk, 1e-7, f"rho = E/m for sign {sgn}")
CHECK_CLOSE(ek, 1.25, 1e-15, "E = 1.25")

example("1.19", "The kernel of sqrt(p^2 + m^2)")
print("  r    numeric (eps -> 0)    closed form -m^2 K2(mr)/(2 pi^2 r^2)    massless -1/(pi^2 r^4)")
for r in (1.0, 2.0, 5.0):
    num = [qft.radial_fourier_3d(lambda p, e=e: np.sqrt(p * p + 1) * np.exp(-e * np.sqrt(p * p + 1)), r, 45 / e)
           for e in (0.02, 0.01, 0.005)]
    k0 = (num[0] - 6 * num[1] + 8 * num[2]) / 3
    kc = sqrt_kernel_closed(r, 1.0)
    print(f"{r:4.1f}   {k0:+.6e}          {kc:+.6e}                         {-1 / (math.pi**2 * r**4):+.6e}")
    CHECK_CLOSE(k0, kc, 1e-6 * abs(kc), f"kernel at r = {r} (relative 1e-6)")
reg = qft.radial_fourier_3d(lambda p: np.sqrt(p * p + 1) * np.exp(-0.3 * np.sqrt(p * p + 1)), 2.0, 150.0)
print(f"regulated at eps = 0.3, r = 2: numeric {reg:+.10e}, closed form {sqrt_kernel_closed(2.0, 1.0, 0.3):+.10e}")
CHECK_CLOSE(reg, sqrt_kernel_closed(2.0, 1.0, 0.3), 1e-12, "regulated kernel to 1e-12")
CHECK_CLOSE(sqrt_kernel_closed(50.0, 1e-6), -1 / (math.pi**2 * 50.0**4), 1e-6 * 1 / (math.pi**2 * 50.0**4),
            "m -> 0 limit is -1/(pi^2 r^4)")

example("1.20", "Testing the radial Fourier integral")
print("f(p) = exp(-p^2/2):  (2 pi)^(-3/2) exp(-r^2/2)")
for r in (0.5, 1.0, 3.0):
    num = qft.radial_fourier_3d(lambda p: np.exp(-p * p / 2), r, 12.0)
    ex = (2 * math.pi) ** -1.5 * math.exp(-r * r / 2)
    print(f"  r = {r:3.1f}: numeric {num:.10e}   exact {ex:.10e}")
    CHECK_CLOSE(num, ex, 1e-13, f"Gaussian transform at r = {r}")

example("1.21", "The closed form, at complex time and by differentiation")
reg = qft.sqrt_hamiltonian_amplitude_numeric(1.0, 2.0, 1.0, 0.3)
cf = complex(qft.sqrt_hamiltonian_amplitude(1.0 - 0.3j, 2.0, 1.0))
print(f"U(1 - 0.3i, 2): numeric {reg.real:+.10e} {reg.imag:+.10e}i")
print(f"                closed  {cf.real:+.10e} {cf.imag:+.10e}i   |diff| {tiny(abs(reg - cf), 1e-14)}")
CHECK(abs(reg - cf) < 1e-14, "regulated amplitude = closed form at complex time to 1e-14")
dt = 1e-4
dD = (qft.wightman_function(1.0 + dt, 2.0, 1.0) - qft.wightman_function(1.0 - dt, 2.0, 1.0)) / (2 * dt)
u_fd = complex(2j * dD)
u_cf = complex(qft.sqrt_hamiltonian_amplitude(1.0, 2.0, 1.0))
print(f"2i dD/dt at (1, 2) by central difference: {u_fd.imag:.7e} i;  closed form U: {u_cf.imag:.7e} i")
CHECK_CLOSE(u_fd.imag, u_cf.imag, 1e-7 * abs(u_cf.imag), "U = 2i dD/dt")
CHECK(abs(u_cf.real) < 1e-20, "U is purely imaginary at real spacelike points")

example("1.22", "The leak outside the light cone")
print("U(t, r), m = 1, t = 1:")
print("   r    numeric, eps -> 0    closed form        e^{-ms}       U/asymptotic")
for r in (2.0, 5.0, 10.0):
    u = [qft.sqrt_hamiltonian_amplitude_numeric(1.0, r, 1.0, e) for e in (0.02, 0.01, 0.005)]
    u0 = (u[0] - 6 * u[1] + 8 * u[2]) / 3
    exact = complex(qft.sqrt_hamiltonian_amplitude(1.0, r, 1.0))
    sv = math.sqrt(r * r - 1.0)
    asym = 1.0 * math.sqrt(math.pi / 2) * math.exp(-sv) / (2 * math.pi**2 * sv**2.5)
    print(f"{r:5.1f}   {u0.imag:.4e} i        {exact.imag:.4e} i     {math.exp(-sv):.4e}    {exact.imag / asym:.4f}")
    CHECK(abs(u0 - exact) < 1e-5 * abs(exact), "r = %g: extrapolated numeric = closed form (1e-5)" % r)
    CHECK(exact.imag > 0, "positive imaginary amplitude")
    if r == 10.0:
        corr = 1 + 15 / (8 * sv) + 105 / (128 * sv**2)
        print(f"        next terms of K2's expansion at s = {sv:.4f}: 1 + 15/(8s) + 105/(128s^2) = {corr:.4f}")
        CHECK_CLOSE(exact.imag / asym, corr, 1e-3, "asymptotic series of K2 explains the ratio")
u_10 = complex(qft.sqrt_hamiltonian_amplitude(1.0, 10.0, 1.0)).imag
CHECK(abs(u_10 - 1.1612e-08) < 1e-12, "U(1, 10) = 1.1612e-8 to 4 digits")
small_t = complex(qft.sqrt_hamiltonian_amplitude(1e-6, 2.0, 1.0)).imag
print(f"t -> 0 at r = 2: U(1e-6, 2) = {small_t:.4e} i  (vanishes linearly in t)")
CHECK_CLOSE(small_t / 1e-6, special.kv(2, 2.0) / (2 * math.pi**2 * 4), 1e-6, "slope m^2 K2(mr)/(2 pi^2 r^2)")

example("1.23", "The energy cost of localization")
print("electron confined to dx      dp >= hbar c/(2 dx)   dp/(m_e c)   E - m_e c^2 at p = dp")
for name, dxf in (("Bohr radius", a0_fm), ("Compton wavelength", float(qft.compton_wavelength_fm(m_e))),
                  ("10 fm", 10.0)):
    dp = hbarc / (2 * dxf)
    ke = math.hypot(dp, m_e) - m_e
    print(f"{name:20s} {dxf:9.2f} fm   {dp:12.6f} MeV   {dp / m_e:10.6f}   {ke:12.6f} MeV")
dp_c = hbarc / (2 * float(qft.compton_wavelength_fm(m_e)))
CHECK_CLOSE(dp_c / m_e, 0.5, 1e-12, "at the Compton wavelength dp = m/2")
CHECK_CLOSE(hbarc / (2 * a0_fm) / m_e, alpha / 2, 1e-12, "at the Bohr radius dp = alpha m/2")
CHECK_CLOSE(hbarc / 20.0, 9.86634902, 1e-8, "10 fm: 9.866 MeV")
CHECK(math.hypot(hbarc / 20.0, m_e) - m_e > 2 * m_e, "10 fm: above the pair threshold")

example("1.24", "Correlator against commutator at spacelike separation")
d_sp = complex(qft.wightman_function(0.5, 2.0, 1.0)).real
print(f"(t, r) = (0.5, 2), m = 1:  D = <0|phi(x) phi(0)|0> = m K1(ms)/(4 pi^2 s) = {d_sp:.8e}")
print("  eps     <[phi(x), phi(0)]> regulated (numeric)    D(t - i eps) - D(-t - i eps)")
for e in (0.3, 0.1, 0.03, 0.01):
    pj = qft.pauli_jordan_numeric(0.5, 2.0, 1.0, e)
    cfj = complex(qft.wightman_function(0.5 - 1j * e, 2.0, 1.0) - qft.wightman_function(-0.5 - 1j * e, 2.0, 1.0))
    print(f"{e:5.2f}     {pj.imag:+.6e} i                          {cfj.imag:+.6e} i")
    CHECK(abs(pj - cfj) < 1e-12, "regulated commutator = closed form at eps = %g" % e)
ratio = complex(qft.pauli_jordan_numeric(0.5, 2.0, 1.0, 0.01)).imag / 0.01
print(f"commutator/eps at eps = 0.01: {ratio:+.6f} i (finite), so the commutator -> 0 with eps; D stays {d_sp:.4e}")
s_sp = math.sqrt(4 - 0.25)
slope = -2 * 0.5 * 1.0**2 * special.kv(2, s_sp) / (4 * math.pi**2 * s_sp**2)
CHECK_CLOSE(ratio, slope, 2e-3, "leading behaviour -2 t m^2 K2(ms)/(4 pi^2 s^2) eps")
CHECK_CLOSE(d_sp, special.kv(1, s_sp) / (4 * math.pi**2 * s_sp), 1e-14, "D closed form by hand")
inside = complex(qft.pauli_jordan(2.0, 0.5, 1.0))
print(f"inside the cone, (t, r) = (2, 0.5): <[phi, phi]> = {inside.imag:+.6e} i (not zero)")
CHECK_CLOSE(inside.imag, special.j1(math.sqrt(3.75)) / (4 * math.pi * math.sqrt(3.75)), 1e-14,
            "inside: m J1(m sigma)/(4 pi sigma)")

example("1.25", "Quanta of a lattice of springs")
a = 0.1
print(f"lattice Klein-Gordon dispersion, a = {a}, m = 1:")
print("  k      omega_lattice    sqrt(k^2 + m^2)   relative difference")
for kk in (0.5, 2.0, 5.0, 10.0, math.pi / a):
    wl = float(qft.lattice_kg_dispersion(kk, a, 1.0))
    wc = math.hypot(kk, 1.0)
    print(f"{kk:6.3f}   {wl:12.8f}     {wc:12.8f}      {(wl - wc) / wc:+.3e}")
wl = float(qft.lattice_kg_dispersion(0.5, a, 1.0))
CHECK_CLOSE((wl - math.hypot(0.5, 1)) / math.hypot(0.5, 1), -0.5**4 * a**2 / (24 * (1 + 0.25)), 1e-3 * 2.1e-5,
            "small-k error -k^4 a^2/(24 omega^2)")
CHECK_CLOSE(float(qft.lattice_kg_dispersion(math.pi / a, a, 1.0)), math.sqrt(1 + 4 / a**2), 1e-14,
            "zone edge omega = sqrt(m^2 + 4/a^2)")

# ----------------------------------------------------------------------------
print("\n--- Exercise answers")
lam_pi = float(qft.compton_wavelength_fm(M_PI_MEV))
print(f"pion Compton wavelength (Yukawa range) = {lam_pi:.4f} fm")
CHECK_CLOSE(lam_pi, 1.41382, 2e-5, "pion range")
r_w = qft.HBARC_GEV_FM / 80.377
print(f"range of the weak force 1/M_W (M_W = 80.377 GeV): {r_w:.4e} fm;  proton/electron Compton ratio "
      f"{float(qft.compton_wavelength_fm(m_e)) / 0.8409:.0f} (charge radius 0.8409 fm)")
CHECK_CLOSE(r_w, 2.455e-3, 1e-3, "W range 2.5e-3 fm")
v10 = math.tanh(10 * math.atanh(0.5))
print(f"ten boosts of 0.5c: v = {v10:.6f}, rapidity of each = {math.atanh(0.5):.4f}")
CHECK_CLOSE(v10, (3**10 - 1) / (3**10 + 1), 1e-15, "tanh(10 atanh 0.5)")
CHECK_CLOSE(v10, 0.99997, 1e-5, "0.99997")
CHECK_CLOSE(math.atanh(0.5), math.log(math.sqrt(3)), 1e-15, "atanh 0.5 = ln sqrt 3")
sig = 1 / 100.0 * qft.GEV_INV2_MB * 1e3
print(f"sigma ~ 1/s at sqrt(s) = 10 GeV: {sig:.4f} microbarn")
CHECK_CLOSE(sig, 3.893794, 1e-5, "3.894 microbarn")
rate = 1e34 * sigma_mumu * qft.GEV_INV2_MB * 1e-27
print(f"mu pairs at 1e34 cm^-2 s^-1: {rate:.3f} per second, {rate * 86400:.4e} per day")
CHECK_CLOSE(rate, 8.6855, 1e-4, "8.69 per second")
mpl = math.sqrt(sc.hbar * sc.c / sc.G) * sc.c**2 / (1e9 * sc.eV)
print(f"Planck mass sqrt(hbar c/G) = {mpl:.5e} GeV;  1/M_Pl = {qft.HBARC_GEV_FM / mpl:.5e} fm")
CHECK_CLOSE(mpl, CODATA["Planck mass energy equivalent in GeV"][0], 1e-5, "Planck mass")
CHECK_CLOSE(qft.HBARC_GEV_FM / mpl * 1e-15, CODATA["Planck length"][0], 1e-5, "Planck length")
m_p_gev = CODATA["proton mass energy equivalent in MeV"][0] * 1e-3
eta_lhc = math.acosh(6800.0 / m_p_gev)
print(f"6.8 TeV proton: gamma = {6800 / m_p_gev:.2f}, rapidity = {eta_lhc:.4f}, ln(2 gamma) = "
      f"{math.log(2 * 6800 / m_p_gev):.4f}, 1 - v = {1 - math.tanh(eta_lhc):.4e}")
CHECK_CLOSE(eta_lhc, math.log(2 * 6800 / m_p_gev), 1e-7, "rapidity = ln 2 gamma for gamma >> 1")
CHECK_CLOSE(1 - math.tanh(eta_lhc), 1 / (2 * (6800 / m_p_gev) ** 2), 1e-3 * 1e-8, "1 - v = 1/(2 gamma^2)")
_, rot, ang = wigner_angle(0.6, 0.8)
print(f"Thomas-Wigner rotation of B_y(0.8) B_x(0.6): {math.degrees(ang):.2f} deg, cos = {math.cos(ang):.8f}")
CHECK_CLOSE(math.cos(ang), 35 / 37, 1e-12, "cos theta = 35/37")
CHECK_CLOSE(math.degrees(ang), 18.92, 5e-3 / 18.92, "18.92 deg")
CHECK(np.allclose(rot[1:, 1:].T @ rot[1:, 1:], np.eye(3)) and abs(np.linalg.det(rot) - 1) < 1e-12,
      "rotation is orthogonal with det 1")
dp1 = hbarc / 2.0
print(f"localizing to 1 fm: dp >= {dp1:.2f} MeV = {dp1 / m_e:.0f} m_e c;  E - m = {math.hypot(dp1, m_e) - m_e:.2f} MeV")
CHECK_CLOSE(dp1, 98.663490, 1e-5, "98.66 MeV")
CHECK(round(dp1 / m_e) == 193, "193 m_e c")
def loop_time(vv):
    """Alice's clock when Bob's speed-2 reply (speed 2 in a frame moving at vv) reaches her."""
    gg = gamma_of(vv)
    tb, xb = (qft.boost_matrix(-math.atanh(vv)) @ np.array([1.0, 2.0, 0, 0]))[:2]
    tmeet = (xb + 2 * tb) / (2 - vv)               # x' = xb - 2(t' - tb) meets x' = -v t'
    return tmeet / gg
print(f"tachyon loop: Alice's clock at the reply, v = 0.8: {nz(loop_time(0.8)):+.4f}, v = 0.9: {loop_time(0.9):+.4f}")
CHECK_CLOSE(loop_time(0.9), -5 / 11, 1e-14, "t = (4 - 5v)/(2 - v) = -5/11 at v = 0.9")
CHECK_CLOSE(loop_time(0.8), 0.0, 1e-14, "loop closes at v = 0.8")
xs = np.linspace(0.0, 2 * math.pi / math.sqrt(3), 2001)      # one spatial period of the beat, t = 0
hh = 1e-5
phi_t = lambda t: 1.5 * np.exp(-1j * (1.0 * t)) + 1.0 * np.exp(-1j * (2.0 * t - math.sqrt(3) * xs))
dphi = (phi_t(hh) - phi_t(-hh)) / (2 * hh)
rho_two = (1j / 2 * (np.conj(phi_t(0)) * dphi - phi_t(0) * np.conj(dphi))).real
print(f"two positive-energy waves (E = 1, 2; a = 1.5, 1): min rho = {rho_two.min():+.6f}, "
      f"(a1 - a2)(E1 a1 - E2 a2) = {(1.5 - 1) * (1.5 - 2):+.2f}")
CHECK_CLOSE(rho_two.min(), -0.25, 1e-6, "negative KG density from positive energies")
w_ext = [1 / 3, -2, 8 / 3]
print(f"extrapolation weights for eps = 2h, h, h/2: {w_ext[0]:.6f}, {w_ext[1]:.6f}, {w_ext[2]:.6f}")
for pw in (0, 1, 2):
    val = sum(wi * (e ** pw) for wi, e in zip(w_ext, (2.0, 1.0, 0.5)))
    CHECK_CLOSE(val, 1.0 if pw == 0 else 0.0, 1e-14, f"weights kill eps^{pw}" if pw else "weights sum to 1")
t_pi = 1.0 / 0.13957039 * qft.HBARC_GEV_FM / (sc.c * 1e15)
print(f"light crosses the pion range in {t_pi:.4e} s")
CHECK_CLOSE(t_pi, 4.716e-24, 1e-3, "4.7e-24 s")
u_half = complex(qft.sqrt_hamiltonian_amplitude(0.5, 2.0, 1.0)).imag
print(f"U(0.5, 2) = {u_half:.4e} i;  U(1, 2) = {complex(qft.sqrt_hamiltonian_amplitude(1.0, 2.0, 1.0)).imag:.4e} i")
CHECK(u_half > 0 and u_half < complex(qft.sqrt_hamiltonian_amplitude(1.0, 2.0, 1.0)).imag,
      "the leak grows as t approaches r")
d_mu = hbarc / 2.0 / (qft.LEPTON_MASSES_GEV["mu"] * 1e3)
print(f"muon localized to 1 fm: dp/(m_mu c) = {d_mu:.4f}")
CHECK_CLOSE(d_mu, 98.66349 / 105.6583755, 1e-6, "muon ratio")

sys.exit(book_finish(1))
