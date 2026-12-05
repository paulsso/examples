"""ch12.py - the worked examples of Chapter 12, Identical Particles,
Entanglement and Bell's Theorem, self-checking.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form, a second method (quadrature, an explicit
permutation sum, a projector calculation), or a known constant. Lengths are in
units of the box width L (L = 1); spins are in the basis |uu>, |ud>, |du>,
|dd> = |00>, |01>, |10>, |11>, with hbar = 1 for spin operators.

Run: make -C quantum-mechanics book-check CH=12
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qm

from itertools import permutations
from scipy import integrate, optimize

PI = math.pi
PI2 = PI * PI
S2 = math.sqrt(2.0)


def z(v, nd=6):
    """Round for printing, turning -0.0 into 0.0."""
    return round(float(v), nd) + 0.0


def x_moment(n, m, power):
    """<n| x^power |m> in the unit box, by adaptive quadrature."""
    f = lambda t: t**power * qm.box_orbital(n, t) * qm.box_orbital(m, t)
    return integrate.quad(f, 0.0, 1.0, epsabs=1e-14, epsrel=1e-13, limit=200)[0]


def x_nm_closed(n, m):
    """Closed form of <n|x|m> in the unit box, n != m."""
    if (n + m) % 2 == 0:
        return 0.0
    return -8.0 * n * m / (PI2 * (n * n - m * m) ** 2)


def x2_closed(n):
    """<x^2>_n = 1/3 - 1/(2 n^2 pi^2) in the unit box."""
    return 1.0 / 3.0 - 1.0 / (2.0 * n * n * PI2)


def separation_closed(n, m):
    """Distinguishable, boson and fermion <(x1 - x2)^2> for orbitals n, m."""
    d = x2_closed(n) + x2_closed(m) - 2 * 0.5 * 0.5
    ex = 2.0 * x_nm_closed(n, m) ** 2
    return {"distinguishable": d, "boson": d - ex, "fermion": d + ex}


def ket(*amps):
    return np.array(amps, dtype=complex)


def rho_of(psi):
    return np.outer(psi, psi.conj())


SWAP = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=complex)


def chsh_x_z(e, a, a2, b, b2):
    return e(a, b) - e(a, b2) + e(a2, b) + e(a2, b2)


def corr_cos_sin(t, ta, tb):
    """E(a, b) for cos t|00> + sin t|11> with analyzers in the x-z plane:
    cos ta cos tb + sin 2t sin ta sin tb (closed form, derived in the text)."""
    return math.cos(ta) * math.cos(tb) + math.sin(2 * t) * math.sin(ta) * math.sin(tb)


def main() -> int:
    x, h = qm.grid(1200, 1.0, centered=False)

    # ======================================================================
    # 12.1 Identical particles
    # ======================================================================
    example("12.1", "Labels that leave a mark")
    p, q = 0.25, 0.5
    pd = (qm.box_orbital(1, p) * qm.box_orbital(2, q)) ** 2
    pd_swap = (qm.box_orbital(1, q) * qm.box_orbital(2, p)) ** 2
    pb = ((qm.box_orbital(1, p) * qm.box_orbital(2, q) + qm.box_orbital(2, p) * qm.box_orbital(1, q)) / S2) ** 2
    pb_swap = ((qm.box_orbital(1, q) * qm.box_orbital(2, p) + qm.box_orbital(2, q) * qm.box_orbital(1, p)) / S2) ** 2
    pf = ((qm.box_orbital(1, p) * qm.box_orbital(2, q) - qm.box_orbital(2, p) * qm.box_orbital(1, q)) / S2) ** 2
    pf_swap = ((qm.box_orbital(1, q) * qm.box_orbital(2, p) - qm.box_orbital(2, q) * qm.box_orbital(1, p)) / S2) ** 2
    print("joint density |psi(x1, x2)|^2 for orbitals n = 1, 2 in the unit box")
    print(f"  distinguishable: (0.25, 0.50) -> {z(pd, 6):.6f}   (0.50, 0.25) -> {z(pd_swap, 6):.6f}")
    print(f"  boson          : (0.25, 0.50) -> {z(pb, 6):.6f}   (0.50, 0.25) -> {z(pb_swap, 6):.6f}")
    print(f"  fermion        : (0.25, 0.50) -> {z(pf, 6):.6f}   (0.50, 0.25) -> {z(pf_swap, 6):.6f}")
    # closed forms: psi_1(1/4) = sqrt2 sin(pi/4) = 1, psi_2(1/2) = sqrt2 sin(pi) = 0,
    # psi_1(1/2) = sqrt2, psi_2(1/4) = sqrt2
    CHECK_CLOSE(pd, 0.0, 1e-14, "product density at (1/4, 1/2) is 0")
    CHECK_CLOSE(pd_swap, 4.0, 1e-13, "product density at (1/2, 1/4) is (sqrt2 sqrt2)^2 = 4")
    CHECK_CLOSE(pb, 2.0, 1e-13, "boson density = (0 + 2)^2 / 2 = 2")
    CHECK_CLOSE(pf, 2.0, 1e-13, "fermion density = (0 - 2)^2 / 2 = 2")
    CHECK(abs(pb - pb_swap) < 1e-13 and abs(pf - pf_swap) < 1e-13, "symmetrized densities are swap-symmetric")
    psi_d = qm.two_particle_box_state(1, 2, x, "distinguishable")
    psi_b = qm.two_particle_box_state(1, 2, x, "boson")
    psi_f = qm.two_particle_box_state(1, 2, x, "fermion")
    asym_d = np.abs(psi_d**2 - psi_d.T**2).max()
    print(f"  on the 1200 x 1200 grid: max | |psi(x1,x2)|^2 - |psi(x2,x1)|^2 | = "
          f"{asym_d:.4f} (distinguishable), < 1e-12 (boson and fermion)")
    CHECK(asym_d > 1.0, "the product density is not symmetric under exchange")
    CHECK(np.abs(psi_b**2 - psi_b.T**2).max() < 1e-12 and np.abs(psi_f**2 - psi_f.T**2).max() < 1e-12,
          "boson and fermion densities are exchange-symmetric on the grid")

    example("12.2", "Exchange eigenvalues and the 50/50 split of a product")
    ip = lambda f, g: float(np.sum(f * g) * h * h)
    norms = [ip(s, s) for s in (psi_d, psi_b, psi_f)]
    eb = ip(psi_b, psi_b.T)
    ef = ip(psi_f, psi_f.T)
    ed = ip(psi_d, psi_d.T)
    wb = ip(psi_b, psi_d) ** 2
    wf = ip(psi_f, psi_d) ** 2
    print(f"  norms: distinguishable {norms[0]:.6f}, boson {norms[1]:.6f}, fermion {norms[2]:.6f}")
    print(f"  <P12>: boson {eb:+.6f}, fermion {ef:+.6f}, distinguishable {z(ed):+.6f}")
    print(f"  product = (psi_+ + psi_-)/sqrt2: weights |<psi_+|prod>|^2 = {wb:.6f}, |<psi_-|prod>|^2 = {wf:.6f}")
    for nv in norms:
        CHECK_CLOSE(nv, 1.0, 1e-9, "grid norm = 1")
    CHECK_CLOSE(eb, 1.0, 1e-9, "boson: P12 eigenvalue +1")
    CHECK_CLOSE(ef, -1.0, 1e-9, "fermion: P12 eigenvalue -1")
    CHECK_CLOSE(ed, 0.0, 1e-12, "product: <P12> = |<1|2>|^2 = 0")
    CHECK_CLOSE(wb, 0.5, 1e-9, "weight 1/2 on the symmetric part")
    CHECK_CLOSE(wf, 0.5, 1e-9, "weight 1/2 on the antisymmetric part")
    CHECK(np.allclose(psi_d, (psi_b + psi_f) / S2, atol=1e-13), "product = (psi_B + psi_F)/sqrt 2 pointwise")

    example("12.3", "A three-fermion Slater determinant")
    phis = [lambda t, n=n: qm.box_orbital(n, t) for n in (1, 2, 3)]
    pts = [0.21, 0.47, 0.83]
    v = qm.slater_determinant(phis, pts)

    def leibniz(orbs, xs):
        total = 0.0
        for perm in permutations(range(len(xs))):
            inv = sum(1 for i in range(len(perm)) for j in range(i + 1, len(perm)) if perm[i] > perm[j])
            term = (-1) ** inv
            for i, j in enumerate(perm):
                term *= orbs[i](xs[j])
            total += term
        return total / math.sqrt(math.factorial(len(xs)))

    v_leib = leibniz(phis, pts)
    v_swap = qm.slater_determinant(phis, [pts[1], pts[0], pts[2]])
    v_cyc = qm.slater_determinant(phis, [pts[1], pts[2], pts[0]])
    print(f"  Psi(0.21, 0.47, 0.83) = {v:+.6f}   (sum over the 6 permutations: {v_leib:+.6f})")
    print(f"  Psi(0.47, 0.21, 0.83) = {v_swap:+.6f}   (one swap: sign flips)")
    print(f"  Psi(0.47, 0.83, 0.21) = {v_cyc:+.6f}   (cyclic shift = two swaps: unchanged)")
    CHECK_CLOSE(v, v_leib, 1e-13, "determinant = explicit Leibniz sum")
    CHECK_CLOSE(v_swap, -v_leib, 1e-13, "one transposition flips the sign")
    CHECK_CLOSE(v_cyc, v_leib, 1e-13, "a cyclic permutation is even")

    example("12.4", "Pauli exclusion, two ways")
    rep = qm.slater_determinant([phis[0], phis[0], phis[2]], pts)
    coin = qm.slater_determinant(phis, [0.3, 0.3, 0.8])
    diag = np.abs(np.diag(psi_f)).max()
    print(f"  repeated orbital (1, 1, 3), positions (0.21, 0.47, 0.83): |Psi| {'< 1e-14' if abs(rep) < 1e-14 else abs(rep)}")
    print(f"  orbitals (1, 2, 3), two particles at one point (0.3, 0.3, 0.8): |Psi| {'< 1e-14' if abs(coin) < 1e-14 else abs(coin)}")
    print(f"  two-fermion grid state (n = 1, 2): max |psi(x, x)| on the diagonal {'< 1e-12' if diag < 1e-12 else diag}")
    CHECK(abs(rep) < 1e-14, "repeated orbital: two equal rows")
    CHECK(abs(coin) < 1e-14, "coincident positions: two equal columns")
    CHECK(diag < 1e-12, "fermion wave function vanishes for x1 = x2")

    example("12.5", "Filling the box: fermions, bosons, electrons")
    nfd = 400
    lev = np.linalg.eigvalsh(qm.fd_hamiltonian(np.zeros(nfd), 1.0 / (nfd + 1)))[:6]
    ratio = lev / lev[0]
    print("  N   spinless fermions   bosons   spin-1/2 fermions   (units of E_1; FD check for spinless fermions)")
    for n in range(1, 6):
        ef_ = n * (n + 1) * (2 * n + 1) // 6
        eb_ = n
        es_ = sum((k // 2 + 1) ** 2 for k in range(n))
        fd = ratio[:n].sum()
        print(f"  {n}   {ef_:3d} (FD {fd:7.3f})     {eb_:3d}      {es_:3d}")
        CHECK_CLOSE(fd, ef_, 1e-3, f"FD: N = {n} spinless fermions sum n^2")
        CHECK(ef_ == sum(k * k for k in range(1, n + 1)), "N(N+1)(2N+1)/6 = sum n^2")
    CHECK(sum((k // 2 + 1) ** 2 for k in range(3)) == 6, "three electrons: 1 + 1 + 4 = 6")

    # ======================================================================
    # 12.2 The exchange "force"
    # ======================================================================
    example("12.6", "The matrix elements of the exchange term")
    m1 = x_moment(1, 1, 1)
    m2 = x_moment(2, 2, 1)
    s1 = x_moment(1, 1, 2)
    s2 = x_moment(2, 2, 2)
    x12 = x_moment(1, 2, 1)
    print(f"  <x>_1 = {m1:.6f}   <x>_2 = {m2:.6f}                  (closed form 1/2)")
    print(f"  <x^2>_1 = {s1:.6f}   <x^2>_2 = {s2:.6f}          (1/3 - 1/(2 n^2 pi^2))")
    print(f"  <1|x|2> = {x12:.6f}   -16/(9 pi^2) = {-16 / (9 * PI2):.6f}")
    print(f"  distinguishable <(x1-x2)^2> = <x^2>_1 + <x^2>_2 - 2<x>_1<x>_2 = {s1 + s2 - 2 * m1 * m2:.6f}"
          f"   1/6 - 5/(8 pi^2) = {1 / 6 - 5 / (8 * PI2):.6f}")
    print(f"  exchange term 2|<1|x|2>|^2 = {2 * x12**2:.6f}")
    CHECK_CLOSE(m1, 0.5, 1e-12, "<x>_1 = 1/2 by symmetry")
    CHECK_CLOSE(m2, 0.5, 1e-12, "<x>_2 = 1/2 by symmetry")
    CHECK_CLOSE(s1, x2_closed(1), 1e-12, "<x^2>_1 closed form")
    CHECK_CLOSE(s2, x2_closed(2), 1e-12, "<x^2>_2 closed form")
    CHECK_CLOSE(x12, -16 / (9 * PI2), 1e-12, "<1|x|2> = -16/(9 pi^2)")
    CHECK_CLOSE(s1 + s2 - 2 * m1 * m2, 1 / 6 - 5 / (8 * PI2), 1e-12, "distinguishable closed form")
    CHECK_CLOSE(2 * x12**2, 0.064891, 5e-7, "exchange term 0.064891")

    example("12.7", "Three kinds of pair in one box")
    closed = separation_closed(1, 2)
    print("two particles in a box of width L = 1, states n = 1 and n = 2: <(x1 - x2)^2> / L^2")
    seps = {}
    for kind, psi in (("distinguishable", psi_d), ("boson", psi_b), ("fermion", psi_f)):
        sep = qm.mean_square_separation(psi, x, h)
        seps[kind] = sep
        print(f"  {kind:15s}: grid {sep:.6f}   closed form {closed[kind]:.6f}   rms separation {math.sqrt(sep):.4f} L")
        CHECK_CLOSE(sep, closed[kind], 2e-6, f"{kind}: grid vs closed form")
    print(f"  boson - distinguishable = {seps['boson'] - seps['distinguishable']:+.6f}, "
          f"fermion - distinguishable = {seps['fermion'] - seps['distinguishable']:+.6f}")
    CHECK_CLOSE(seps["boson"], 0.038450, 6e-7, "boson 0.038450")
    CHECK_CLOSE(seps["fermion"], 0.168232, 6e-7, "fermion 0.168232")
    CHECK_CLOSE(seps["distinguishable"], 0.103341, 6e-7, "distinguishable 0.103341")
    CHECK_CLOSE(seps["fermion"] - seps["distinguishable"], 2 * (16 / (9 * PI2)) ** 2, 4e-6, "shift = exchange term")

    example("12.8", "Bunching and antibunching")
    print("  kind              int |psi(x, x)|^2 dx   P(|x1 - x2| < 0.1): grid   quadrature")
    want_diag = {"distinguishable": 1.0, "boson": 2.0, "fermion": 0.0}
    sepmat = np.abs(x[:, None] - x[None, :]) < 0.1
    a1 = lambda t: qm.box_orbital(1, t)
    a2 = lambda t: qm.box_orbital(2, t)
    dens = {"distinguishable": lambda u, w: (a1(u) * a2(w)) ** 2,
            "boson": lambda u, w: (a1(u) * a2(w) + a2(u) * a1(w)) ** 2 / 2,
            "fermion": lambda u, w: (a1(u) * a2(w) - a2(u) * a1(w)) ** 2 / 2}
    near = {}
    for kind, psi in (("distinguishable", psi_d), ("boson", psi_b), ("fermion", psi_f)):
        dsum = float(np.sum(np.diag(psi) ** 2) * h)
        pgrid = float(np.sum(psi[sepmat] ** 2) * h * h)
        pquad = integrate.dblquad(lambda w, u: dens[kind](u, w), 0, 1,
                                  lambda u: max(0.0, u - 0.1), lambda u: min(1.0, u + 0.1),
                                  epsabs=1e-11, epsrel=1e-11)[0]
        near[kind] = pquad
        print(f"  {kind:15s}   {dsum:.6f}               {pgrid:.4f}         {pquad:.4f}")
        CHECK_CLOSE(dsum, want_diag[kind], 1e-6, f"{kind}: diagonal integral (closed form)")
        CHECK_CLOSE(pgrid, pquad, 3e-3, f"{kind}: near-probability, grid vs quadrature")
    CHECK(near["boson"] > near["distinguishable"] > near["fermion"], "bosons bunch, fermions antibunch")

    example("12.9", "Exchange needs overlap: which pairs feel it")
    print("  n  m   <n|x|m> quadrature   closed form   2|<n|x|m>|^2")
    for n, m in ((1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)):
        val = x_moment(n, m, 1)
        cf = x_nm_closed(n, m)
        print(f"  {n}  {m}   {z(val):+.6f}            {z(cf):+.6f}     {2 * cf * cf:.6f}")
        CHECK_CLOSE(val, cf, 1e-12, f"<{n}|x|{m}> closed form")
    CHECK(x_nm_closed(1, 3) == 0 and x_nm_closed(2, 4) == 0, "same parity about L/2: no exchange term")

    example("12.10", "Singlet and triplet")
    sx, sy, sz = (0.5 * s for s in qm.PAULI)
    i2 = qm.SIGMA_0
    stot = [qm.kron(s, i2) + qm.kron(i2, s) for s in (sx, sy, sz)]
    s2op = sum(s @ s for s in stot)
    ev = np.linalg.eigvalsh(s2op)
    trip = [ket(1, 0, 0, 0), ket(0, 1, 1, 0) / S2, ket(0, 0, 0, 1)]
    sing = qm.singlet_state()
    s1s2 = sum(qm.kron(s, s) for s in (sx, sy, sz))
    print(f"  eigenvalues of S^2 = (S1 + S2)^2: {', '.join(f'{z(e, 9):g}' for e in ev)}   (s(s+1): 0 once, 2 three times)")
    for name, st in (("|uu>", trip[0]), ("(|ud> + |du>)/sqrt2", trip[1]), ("|dd>", trip[2]), ("singlet", sing)):
        s2v = qm.expectation(s2op, st).real
        szv = qm.expectation(stot[2], st).real
        swv = qm.expectation(SWAP, st).real
        print(f"  {name:22s}: S^2 = {z(s2v):.0f}, S_z = {z(szv):+.0f}, SWAP = {z(swv):+.0f}, "
              f"S1.S2 = {z(qm.expectation(s1s2, st).real):+.2f}")
        want = 0.0 if name == "singlet" else 2.0
        CHECK_CLOSE(s2v, want, 1e-13, f"{name}: S^2 = s(s+1)")
        CHECK_CLOSE(swv, -1.0 if name == "singlet" else 1.0, 1e-13, f"{name}: exchange parity of the spin state")
        CHECK(np.allclose(s2op @ st, want * st, atol=1e-13), f"{name} is an eigenvector of S^2")
    sig_dot = sum(qm.kron(s, s) for s in qm.PAULI)
    CHECK(np.allclose(SWAP, (np.eye(4) + sig_dot) / 2, atol=1e-15), "SWAP = (1 + sigma1.sigma2)/2 (Dirac identity)")
    CHECK(np.allclose(ev, [0, 2, 2, 2], atol=1e-13), "S^2 spectrum 0, 2, 2, 2")

    example("12.11", "Hund's rule in a box")
    g, w = 1.0, 0.05
    phi1, phi2 = qm.box_orbital(1, x), qm.box_orbital(2, x)
    vint = g * np.exp(-((x[:, None] - x[None, :]) ** 2) / (2 * w * w))
    jdir = float(np.sum(np.outer(phi1**2, phi2**2) * vint) * h * h)
    kex = float(np.sum(np.outer(phi1 * phi2, phi1 * phi2) * vint) * h * h)
    e_sing = float(np.sum(psi_b**2 * vint) * h * h)   # symmetric space: spin singlet
    e_trip = float(np.sum(psi_f**2 * vint) * h * h)   # antisymmetric space: spin triplet
    e_dist = float(np.sum(psi_d**2 * vint) * h * h)
    print(f"  repulsion g exp(-(x1-x2)^2/(2w^2)), g = 1, w = 0.05")
    print(f"  direct J = {jdir:.6f}   exchange K = {kex:.6f}")
    print(f"  singlet (symmetric space) {e_sing:.6f} = J + K;  triplet (antisymmetric space) {e_trip:.6f} = J - K")
    print(f"  distinguishable {e_dist:.6f} = J;  splitting E_S - E_T = {e_sing - e_trip:.6f} = 2K")
    print("  contact limit, w -> 0:   w       J / (g sqrt(2 pi) w)   K / (g sqrt(2 pi) w)")
    ratios = []
    for ww in (0.05, 0.02, 0.01):
        vv = g * np.exp(-((x[:, None] - x[None, :]) ** 2) / (2 * ww * ww))
        cc = g * math.sqrt(2 * PI) * ww
        jj = float(np.sum(np.outer(phi1**2, phi2**2) * vv) * h * h) / cc
        kk = float(np.sum(np.outer(phi1 * phi2, phi1 * phi2) * vv) * h * h) / cc
        ratios.append((jj, kk))
        print(f"                           {ww:.2f}    {jj:.4f}                 {kk:.4f}")
    CHECK_CLOSE(e_sing, jdir + kex, 1e-12, "E_singlet = J + K (full 2D state vs orbital integrals)")
    CHECK_CLOSE(e_trip, jdir - kex, 1e-12, "E_triplet = J - K")
    CHECK_CLOSE(e_dist, jdir, 1e-12, "distinguishable: direct term only")
    CHECK(kex > 0 and e_trip < e_dist < e_sing, "triplet lowest: Hund's first rule")
    CHECK(abs(ratios[-1][0] - 1) < 1e-4 and abs(ratios[-1][1] - 1) < 3e-3,
          "contact limit: J, K -> g int phi1^2 phi2^2 dx = g (closed form, Section 12.2.2)")
    CHECK(ratios[0][1] < ratios[1][1] < ratios[2][1], "K approaches the contact value monotonically")
    k_pred = [1 - 2.5 * PI2 * ww**2 for ww in (0.05, 0.02)]
    CHECK_CLOSE(k_pred[0], 0.938, 5e-4, "K ~ 1 - (5 pi^2/2) w^2 = 0.938 at w = 0.05")
    CHECK_CLOSE(k_pred[1], 0.990, 5e-4, "K ~ 0.990 at w = 0.02")
    CHECK_CLOSE((1 - ratios[2][1]) / 0.01**2, 2.5 * PI2, 0.01, "slope of K/(g sqrt(2pi) w) in w^2 is 5 pi^2/2")
    fprime2 = integrate.quad(lambda t: (PI * (-math.sin(PI * t) + 3 * math.sin(3 * PI * t))) ** 2, 0, 1)[0]
    CHECK_CLOSE(fprime2, 5 * PI2, 1e-10, "int ((psi1 psi2)')^2 = 5 pi^2")
    CHECK(abs(integrate.quad(lambda t: math.sin(2 * PI * t) * math.sin(4 * PI * t), 0, 1)[0]) < 1e-14,
          "J has no w^2 correction")

    # ======================================================================
    # 12.3 Entanglement
    # ======================================================================
    example("12.12", "Building two-qubit states with kron")
    k0, k1 = ket(1, 0), ket(0, 1)
    kp = (k0 + k1) / S2
    v0p = qm.kron(k0[:, None], kp[:, None]).ravel()
    print(f"  |0>|+> = {np.round(v0p.real, 6).tolist()}   (basis |00>, |01>, |10>, |11>)")
    a_op, b_op = qm.SIGMA_X, qm.SIGMA_Z
    lhs = qm.kron(a_op, b_op) @ v0p
    rhs = qm.kron((a_op @ k0)[:, None], (b_op @ kp)[:, None]).ravel()
    print(f"  (sigma_x (x) sigma_z)|0>|+> = {np.round(lhs.real, 6).tolist()} = (sigma_x|0>)(sigma_z|+>)")
    CHECK(np.allclose(v0p, [1 / S2, 1 / S2, 0, 0], atol=1e-15), "|0>|+> components")
    CHECK(np.allclose(lhs, rhs, atol=1e-15), "(A (x) B)(a (x) b) = Aa (x) Bb")
    CHECK(np.allclose(lhs, [0, 0, 1 / S2, -1 / S2], atol=1e-15), "hand result (0, 0, 1, -1)/sqrt2")
    print("  qubits n   amplitudes 2^n   real parameters: general 2^(n+1) - 2, product 2n")
    for n in (1, 2, 10, 20):
        print(f"  {n:2d}        {2**n:<17d}{2**(n + 1) - 2:<20d}{2 * n}")
    CHECK(2**11 - 2 == 2046, "10 qubits: 2046 real parameters")

    example("12.13", "Product or entangled? The rank test")
    states = [
        ("|0>|+>", v0p),
        ("(|00>+|01>+|10>+|11>)/2", ket(1, 1, 1, 1) / 2),
        ("(|00>+|01>+|10>-|11>)/2", ket(1, 1, 1, -1) / 2),
        ("cos(pi/8)|00>+sin(pi/8)|11>", ket(math.cos(PI / 8), 0, 0, math.sin(PI / 8))),
        ("singlet", sing),
    ]
    want_rank = [1, 1, 2, 2, 2]
    want_det = [0.0, 0.0, 0.5, 0.5 * math.sin(PI / 4), 0.5]
    print("  state                          rank of c   |det c|    s_1 s_2")
    for (name, st), r, dw in zip(states, want_rank, want_det):
        c = st.reshape(2, 2)
        rk = np.linalg.matrix_rank(c, tol=1e-12)
        dt = abs(np.linalg.det(c))
        s = qm.schmidt_decomposition(st, (2, 2))[0]
        print(f"  {name:30s} {rk}           {z(dt):.6f}   {z(s[0] * s[1]):.6f}")
        CHECK(rk == r, f"{name}: rank {r}")
        CHECK_CLOSE(dt, dw, 1e-13, f"{name}: |det c| by hand")
        CHECK_CLOSE(s[0] * s[1], dt, 1e-13, f"{name}: s1 s2 = |det c|")

    example("12.14", "Schmidt coefficients from the SVD")
    print("entanglement of two-qubit states:")
    ent_states = [("product |0>|+>", v0p), ("cos(pi/8)|00> + sin(pi/8)|11>", states[3][1]), ("singlet", sing)]
    want_s = [(1.0, 0.0), (math.cos(PI / 8), math.sin(PI / 8)), (1 / S2, 1 / S2)]
    for (name, st), sw in zip(ent_states, want_s):
        s, A, B = qm.schmidt_decomposition(st, (2, 2))
        recon = sum(s[k] * qm.kron(A[:, k:k + 1], B[:, k:k + 1]).ravel() for k in range(2))
        print(f"  {name:30s}: Schmidt s = {z(s[0]):.6f}, {z(s[1]):.6f};  sum s^2 = {np.sum(s**2):.6f};  "
              f"reconstruction error < 1e-15")
        CHECK_CLOSE(s[0], sw[0], 1e-14, f"{name}: s_1")
        CHECK_CLOSE(s[1], sw[1], 1e-14, f"{name}: s_2")
        CHECK(np.abs(recon - st).max() < 1e-15, f"{name}: sum_k s_k a_k (x) b_k rebuilds the state")
        CHECK_CLOSE(np.sum(s**2), 1.0, 1e-14, "sum s^2 = 1")

    example("12.15", "Entanglement entropy and purity along a family")
    print("  t/pi     s_1       s_2       S (bits)   H2(cos^2 t)   Tr rho_A^2   1 - sin^2(2t)/2")
    for frac in (0.0, 1 / 16, 1 / 8, 3 / 16, 1 / 4):
        t = frac * PI
        st = ket(math.cos(t), 0, 0, math.sin(t))
        s = qm.schmidt_decomposition(st, (2, 2))[0]
        ent = qm.entanglement_entropy(st, (2, 2))
        c2 = math.cos(t) ** 2
        h2 = 0.0 if c2 in (0.0, 1.0) else -c2 * math.log2(c2) - (1 - c2) * math.log2(1 - c2)
        ra = qm.partial_trace(rho_of(st), (2, 2), keep=[0])
        pur = np.trace(ra @ ra).real
        pc = 1 - math.sin(2 * t) ** 2 / 2
        print(f"  {frac:.4f}   {z(s[0]):.6f}  {z(s[1]):.6f}  {z(ent):.6f}   {z(h2):.6f}      {pur:.6f}     {pc:.6f}")
        CHECK_CLOSE(ent, h2, 1e-12, f"t = {frac} pi: S = H2(cos^2 t)")
        CHECK_CLOSE(pur, pc, 1e-13, f"t = {frac} pi: purity cos^4 + sin^4")
    CHECK_CLOSE(qm.entanglement_entropy(states[3][1], (2, 2)), 0.600876, 5e-7, "S(pi/8) = 0.600876 bits")
    CHECK_CLOSE(qm.entanglement_entropy(sing, (2, 2)), 1.0, 1e-12, "singlet: 1 bit")
    CHECK_CLOSE(qm.entanglement_entropy(v0p, (2, 2)), 0.0, 1e-12, "product: 0 bits")

    example("12.16", "The singlet looks the same along every axis")
    rng = np.random.default_rng(1216)
    print("  random rotation U = exp(-i theta n.sigma/2) on both spins:  <singlet|U (x) U|singlet>")
    worst = 0.0
    for _ in range(3):
        nv = rng.normal(size=3)
        nv /= np.linalg.norm(nv)
        th = rng.uniform(0, 2 * PI)
        u = math.cos(th / 2) * i2 - 1j * math.sin(th / 2) * sum(c * s for c, s in zip(nv, qm.PAULI))
        amp = sing.conj() @ qm.kron(u, u) @ sing
        worst = max(worst, abs(amp - 1))
        print(f"  axis ({nv[0]:+.3f}, {nv[1]:+.3f}, {nv[2]:+.3f}), angle {th:.4f}: overlap {z(amp.real):+.6f} {z(amp.imag):+.6f}i")
    CHECK(worst < 1e-14, "U (x) U singlet = det(U) singlet = singlet for SU(2)")
    hmat = np.array([[1, 1], [1, -1]], dtype=complex) / S2          # columns |+x>, |-x>
    c_x = hmat.conj().T @ sing.reshape(2, 2) @ hmat.conj()
    print(f"  singlet in the x basis |+x>, |-x>: coefficients {[z(v) for v in c_x.real.ravel()]}")
    CHECK(np.allclose(c_x.ravel(), -sing, atol=1e-15), "x basis: same form, overall sign -1 = det of the basis change")

    example("12.17", "Reduced density matrices by the partial trace")
    for name, st in ent_states:
        rho = rho_of(st)
        ra = qm.partial_trace(rho, (2, 2), keep=[0])
        lam = np.sort(np.linalg.eigvalsh(ra))[::-1]
        s = qm.schmidt_decomposition(st, (2, 2))[0]
        ex_direct = [qm.expectation(qm.kron(o, i2), st).real for o in qm.PAULI]
        ex_red = [qm.expectation(o, ra).real for o in qm.PAULI]
        print(f"  {name:30s}: rho_A = [[{z(ra[0, 0].real):.6f}, {z(ra[0, 1].real):.6f}], "
              f"[{z(ra[1, 0].real):.6f}, {z(ra[1, 1].real):.6f}]]  eigenvalues {z(lam[0]):.6f}, {z(lam[1]):.6f}  "
              f"Bloch r = ({z(ex_red[0], 4):.4f}, {z(ex_red[1], 4):.4f}, {z(ex_red[2], 4):.4f})")
        CHECK(np.allclose(lam, s**2, atol=1e-14), f"{name}: eigenvalues of rho_A = s_k^2")
        CHECK(np.allclose(ex_direct, ex_red, atol=1e-14), f"{name}: Tr(rho_A O) = <psi|O (x) 1|psi>")
    CHECK(np.allclose(qm.partial_trace(rho_of(sing), (2, 2), keep=[0]), np.eye(2) / 2, atol=1e-15),
          "singlet: rho_A = 1/2")
    c8, s8 = math.cos(PI / 8) ** 2, math.sin(PI / 8) ** 2
    CHECK(np.allclose(qm.partial_trace(rho_of(states[3][1]), (2, 2), keep=[0]), np.diag([c8, s8]), atol=1e-15),
          "cos(pi/8) state: rho_A = diag(cos^2, sin^2)")
    CHECK_CLOSE(c8 - s8, math.cos(PI / 4), 1e-15, "Bloch z = cos(pi/4)")

    example("12.18", "Mixed is not the same as superposed")
    rho_mix = np.eye(2) / 2
    rho_plus = rho_of(kp)
    rho_mix_x = 0.5 * rho_of(kp) + 0.5 * rho_of((k0 - k1) / S2)
    for name, r in (("1/2 (half of a singlet)", rho_mix), ("|+><+| (superposition)", rho_plus)):
        bl = [qm.expectation(o, r).real for o in qm.PAULI]
        pur = np.trace(r @ r).real
        p_x = qm.expectation((i2 + qm.SIGMA_X) / 2, r).real
        print(f"  {name:25s}: Bloch vector ({z(bl[0], 4):.4f}, {z(bl[1], 4):.4f}, {z(bl[2], 4):.4f}), "
              f"purity {pur:.4f}, P(+x) = {p_x:.4f}, P(+z) = {qm.expectation((i2 + qm.SIGMA_Z) / 2, r).real:.4f}")
    print(f"  50/50 of |0>,|1> vs 50/50 of |+x>,|-x>: max |difference| {'< 1e-15' if np.abs(rho_mix - rho_mix_x).max() < 1e-15 else 'large'}")
    CHECK_CLOSE(np.trace(rho_mix @ rho_mix).real, 0.5, 1e-15, "maximally mixed purity 1/2")
    CHECK_CLOSE(np.trace(rho_plus @ rho_plus).real, 1.0, 1e-15, "pure state purity 1")
    CHECK_CLOSE(qm.expectation((i2 + qm.SIGMA_X) / 2, rho_plus).real, 1.0, 1e-15, "|+>: P(+x) = 1")
    CHECK_CLOSE(qm.expectation((i2 + qm.SIGMA_X) / 2, rho_mix).real, 0.5, 1e-15, "1/2: P(+x) = 1/2")
    CHECK(np.abs(rho_mix - rho_mix_x).max() < 1e-15, "two different mixtures, one density matrix")

    # ======================================================================
    # 12.4 EPR, Bell and no signaling
    # ======================================================================
    example("12.19", "Singlet correlations and joint probabilities")
    print("  theta/deg   E = spin_correlation   -cos(theta)   P(same)   P(opposite)   P(same) - P(opp)")
    for deg in (0, 60, 90, 120, 180):
        th = math.radians(deg)
        e = qm.spin_correlation(sing, 0.0, th)
        pa = [(i2 + sg * qm.spin_observable(0.0)) / 2 for sg in (1, -1)]
        pbm = [(i2 + sg * qm.spin_observable(th)) / 2 for sg in (1, -1)]
        joint = [[qm.expectation(qm.kron(pa[i], pbm[j]), sing).real for j in range(2)] for i in range(2)]
        same = joint[0][0] + joint[1][1]
        opp = joint[0][1] + joint[1][0]
        print(f"  {deg:5d}       {z(e):+.6f}              {z(-math.cos(th)):+.6f}     {z(same):.6f}  {z(opp):.6f}      {z(same - opp):+.6f}")
        CHECK_CLOSE(e, -math.cos(th), 1e-14, f"E({deg} deg) = -cos theta")
        CHECK_CLOSE(same, math.sin(th / 2) ** 2, 1e-14, f"P(same) = sin^2(theta/2) at {deg} deg")
        CHECK_CLOSE(same - opp, e, 1e-14, "E = P(same) - P(opposite)")

    example("12.20", "The glove picture: hidden directions on a sphere")
    rng = np.random.default_rng(1220)
    nlam = 400000
    lam = rng.normal(size=(nlam, 3))
    lam /= np.linalg.norm(lam, axis=1)[:, None]
    print(f"  theta/deg   local model (N = {nlam})   -1 + 2 theta/pi   quantum -cos(theta)")
    avec = np.array([0.0, 0.0, 1.0])
    for deg in (0, 45, 90, 135, 180):
        th = math.radians(deg)
        bvec = np.array([math.sin(th), 0.0, math.cos(th)])
        e_lhv = float(np.mean(np.sign(lam @ avec) * -np.sign(lam @ bvec)))
        lin = -1 + 2 * th / PI
        print(f"  {deg:5d}       {e_lhv:+.3f}                    {lin:+.3f}            {z(-math.cos(th), 3):+.3f}")
        CHECK_CLOSE(e_lhv, lin, 0.006, f"sphere model E({deg} deg) = -1 + 2 theta/pi (sampling error ~ 0.0016)")
    CHECK(abs(-1 + 2 * (PI / 4) / PI - (-math.cos(PI / 4))) > 0.2, "45 deg: linear -0.5 vs quantum -0.707")

    example("12.21", "Sixteen local strategies and their mixtures")
    strat = qm.chsh_local_strategies()
    vals = np.array([sv for _, sv in strat])
    print("  (A, A', B, B')  ->  S = AB - AB' + A'B + A'B'")
    for (st, sv) in strat[:4]:
        print(f"  {st}  ->  S = {sv:+d}")
    print(f"  ... all {len(strat)} strategies: values taken {sorted(set(vals.tolist()))}, "
          f"+2 for {int(np.sum(vals == 2))}, -2 for {int(np.sum(vals == -2))}")
    rng = np.random.default_rng(1221)
    mix = rng.dirichlet(np.full(16, 0.05), size=20000) @ vals
    print(f"  20000 random mixtures of strategies: max |S| = {np.abs(mix).max():.4f}")
    for (pp, qq, rr, ss), sv in strat:
        CHECK(sv == pp * (rr - ss) + qq * (rr + ss), "S = A(B - B') + A'(B + B')")
        CHECK((rr - ss == 0) != (rr + ss == 0), "exactly one bracket vanishes")
    CHECK(len(strat) == 16 and set(vals.tolist()) == {-2, 2}, "16 strategies, each S = +-2")
    CHECK(np.abs(mix).max() <= 2 + 1e-12, "mixtures stay inside |S| <= 2")

    example("12.22", "The quantum violation")
    ang = (0.0, PI / 2, PI / 4, 3 * PI / 4)
    s_q = qm.chsh_value(sing, *ang)
    print(f"CHSH, singlet, a = 0, a' = pi/2, b = pi/4, b' = 3pi/4: S = {s_q:.6f}   |S| = 2 sqrt 2 = {2 * S2:.6f}")
    print("  family a = 0, b = phi, a' = 2 phi, b' = 3 phi:")
    print("  phi/pi    S = chsh_value   cos 3phi - 3 cos phi")
    for frac in (0.0, 1 / 8, 1 / 4, 3 / 8, 1 / 2):
        ph = frac * PI
        sv = qm.chsh_value(sing, 0.0, 2 * ph, ph, 3 * ph)
        cf = math.cos(3 * ph) - 3 * math.cos(ph)
        print(f"  {frac:.3f}     {z(sv):+.6f}        {z(cf):+.6f}")
        CHECK_CLOSE(sv, cf, 1e-13, f"S(phi = {frac} pi) closed form")
    mism = lambda ta, tb: (1 + qm.spin_correlation(sing, ta, tb)) / 2      # P(equal results)
    a_, a2_, b_, b2_ = ang
    chain = mism(a_, b_) + mism(a2_, b_) + mism(a2_, b2_)
    ends = mism(a_, b2_)
    print(f"  P(equal results): three 45-degree links {mism(a_, b_):.6f} each, sum {chain:.6f};"
          f"  135-degree ends {ends:.6f}")
    print(f"  S = 2 (M_ab - M_ab' + M_a'b + M_a'b') - 2 = {2 * (chain - ends) - 2:.6f};"
          f"  linear model: 3 x 1/4 = {3 * 0.25:.2f} vs 3/4")
    CHECK_CLOSE(mism(a_, b_), math.sin(PI / 8) ** 2, 1e-14, "M(45 deg) = sin^2(pi/8)")
    CHECK_CLOSE(chain, 3 * math.sin(PI / 8) ** 2, 1e-14, "chain sum 3 sin^2(pi/8)")
    CHECK_CLOSE(ends, math.sin(3 * PI / 8) ** 2, 1e-14, "ends sin^2(3 pi/8)")
    CHECK_CLOSE(2 * (chain - ends) - 2, s_q, 1e-14, "S from the mismatch probabilities")
    CHECK(ends > chain, "the triangle inequality of local models fails")
    win_l, win_q = 0.5 + 2 / 8, 0.5 + abs(s_q) / 8
    print(f"  CHSH game, win probability 1/2 + |S|/8: local {win_l:.6f}, quantum {win_q:.6f}"
          f"   cos^2(pi/8) = {math.cos(PI / 8) ** 2:.6f}")
    CHECK_CLOSE(win_q, math.cos(PI / 8) ** 2, 1e-14, "1/2 + sqrt2/4 = cos^2(pi/8)")
    CHECK_CLOSE(win_l, 0.75, 1e-15, "local game value 3/4")
    CHECK_CLOSE(abs(s_q), 2 * S2, 1e-13, "|S| = 2 sqrt 2")
    CHECK_CLOSE(s_q, -4 * math.cos(PI / 4), 1e-13, "S = -4 cos(pi/4)")
    CHECK(abs(s_q) > 2, "violates the local bound")

    example("12.23", "Tsirelson's bound and a weaker violation")
    rng = np.random.default_rng(12)
    best = 0.0
    for _ in range(20):
        res = optimize.minimize(lambda a: -abs(qm.chsh_value(sing, *a)), rng.uniform(0, PI, 4),
                                method="BFGS", options={"gtol": 1e-10})
        best = max(best, -res.fun)
    print(f"  singlet: max |S| over all x-z angles (20 seeded BFGS starts): {best:.6f}   2 sqrt 2 = {2 * S2:.6f}")
    CHECK_CLOSE(best, 2 * S2, 1e-8, "Tsirelson: nothing above 2 sqrt 2")
    oa, oa2, ob, ob2 = (qm.spin_observable(t_) for t_ in ang)
    bop = qm.kron(oa, ob - ob2) + qm.kron(oa2, ob + ob2)
    comm = lambda u, v: u @ v - v @ u
    b2 = bop @ bop
    ident = 4 * np.eye(4) + qm.kron(comm(oa, oa2), comm(ob, ob2))
    evb = np.sort(np.linalg.eigvalsh(bop))
    print(f"  CHSH operator at the optimal angles: eigenvalues {', '.join(f'{z(e):+.6f}' for e in evb)}")
    print(f"  B^2 = 4 + [A, A'] (x) [B, B']: max deviation {'< 1e-14' if np.abs(b2 - ident).max() < 1e-14 else 'large'};"
          f"  largest eigenvalue of B^2 = {np.linalg.eigvalsh(b2).max():.6f} = 8")
    CHECK(np.abs(b2 - ident).max() < 1e-14, "B^2 = 4 + [A,A'](x)[B,B'] (operator identity)")
    CHECK_CLOSE(evb[0], -2 * S2, 1e-13, "lowest eigenvalue -2 sqrt 2")
    CHECK_CLOSE(evb[-1], 2 * S2, 1e-13, "highest eigenvalue 2 sqrt 2")
    CHECK_CLOSE(np.linalg.eigvalsh(b2).max(), 8.0, 1e-13, "||B^2|| = 8")
    CHECK_CLOSE(qm.expectation(bop, sing).real, s_q, 1e-13, "<B> = S")
    print("  cos t|00> + sin t|11>:  t/pi   max |S| (BFGS)   2 sqrt(1 + sin^2 2t)")
    for frac in (0.0, 1 / 16, 1 / 8, 1 / 4):
        t = frac * PI
        st = ket(math.cos(t), 0, 0, math.sin(t))
        bt = 0.0
        for _ in range(12):
            res = optimize.minimize(lambda a: -abs(qm.chsh_value(st, *a)), rng.uniform(0, PI, 4),
                                    method="BFGS", options={"gtol": 1e-10})
            bt = max(bt, -res.fun)
        hor = 2 * math.sqrt(1 + math.sin(2 * t) ** 2)
        print(f"                          {frac:.4f}   {bt:.6f}         {hor:.6f}")
        CHECK_CLOSE(bt, hor, 1e-7, f"t = {frac} pi: optimum = 2 sqrt(1 + sin^2 2t)")
        # the closed-form correlation used in the text
        CHECK_CLOSE(qm.spin_correlation(st, 0.3, 1.1), corr_cos_sin(t, 0.3, 1.1), 1e-14,
                    "E = cos a cos b + sin 2t sin a sin b")

    example("12.24", "What Bob holds when Alice has looked")
    print("Bob's conditional Bloch vector after Alice measures along theta and finds +1 or -1")
    for th in (0.0, 1.0, PI / 2, 2.5):
        rho_b, probs, conds = qm.bob_state_after_alice_measures(sing, th)
        zb = [qm.expectation(qm.SIGMA_Z, c).real for c in conds]
        xb = [qm.expectation(qm.SIGMA_X, c).real for c in conds]
        print(f"  theta = {th:.4f}: P(+-) = {probs[0]:.4f}, {probs[1]:.4f};  Bob | +1: ({z(xb[0], 4):+.4f}, 0, {z(zb[0], 4):+.4f})"
              f"   Bob | -1: ({z(xb[1], 4):+.4f}, 0, {z(zb[1], 4):+.4f})")
        CHECK_CLOSE(zb[0], -math.cos(th), 1e-13, "Bob's z given +1 = -cos theta")
        CHECK_CLOSE(xb[0], -math.sin(th), 1e-13, "Bob's x given +1 = -sin theta: Bob points along -n")
        CHECK_CLOSE(probs[0], 0.5, 1e-14, "p+ = 1/2")

    example("12.25", "Averaged over Alice's outcomes, nothing moves")
    part = states[3][1]
    rb_untouched = {"singlet": qm.partial_trace(rho_of(sing), (2, 2), keep=[1]),
                    "cos(pi/8)": qm.partial_trace(rho_of(part), (2, 2), keep=[1])}
    print("  Alice's axis theta     singlet: max |rho_B - 1/2|    cos(pi/8)|00> + sin(pi/8)|11>: Bob's <sigma_z>")
    worst = {"singlet": 0.0, "cos(pi/8)": 0.0}
    for th in (0.0, 0.7, PI / 2, 2.5, PI):
        rb, _, _ = qm.bob_state_after_alice_measures(sing, th)
        rp, _, _ = qm.bob_state_after_alice_measures(part, th)
        d1 = np.abs(rb - rb_untouched["singlet"]).max()
        d2 = np.abs(rp - rb_untouched["cos(pi/8)"]).max()
        worst["singlet"] = max(worst["singlet"], d1)
        worst["cos(pi/8)"] = max(worst["cos(pi/8)"], d2)
        print(f"  {th:.4f}                 {'< 1e-14' if d1 < 1e-14 else f'{d1:.1e}'}"
              f"                     {qm.expectation(qm.SIGMA_Z, rp).real:.6f}")
    CHECK(worst["singlet"] < 1e-14, "singlet: rho_B = 1/2 for every axis")
    CHECK(worst["cos(pi/8)"] < 1e-14, "partial state: rho_B = Tr_A rho for every axis")
    CHECK_CLOSE(qm.expectation(qm.SIGMA_Z, rb_untouched["cos(pi/8)"]).real, math.cos(PI / 4), 1e-15,
                "Bob's <sigma_z> = cos^2 - sin^2 = cos(pi/4)")

    example("12.26", "Two notebooks, compared afterwards")
    rng = np.random.default_rng(1226)
    nrun = 20000
    print(f"  {nrun} singlet pairs per setting; Bob always measures along z")
    print("  Alice's axis   Bob's fraction of +1   correlation <AB> (records compared)   -cos(theta)")
    for th in (0.0, PI / 2, PI / 3):
        pa = [(i2 + sg * qm.spin_observable(th)) / 2 for sg in (1, -1)]
        pbz = [(i2 + sg * qm.SIGMA_Z) / 2 for sg in (1, -1)]
        outcomes = [(1, 1), (1, -1), (-1, 1), (-1, -1)]
        probs = [qm.expectation(qm.kron(pa[0 if a == 1 else 1], pbz[0 if b == 1 else 1]), sing).real for a, b in outcomes]
        idx = rng.choice(4, size=nrun, p=np.array(probs) / sum(probs))
        a_rec = np.array([outcomes[i][0] for i in idx])
        b_rec = np.array([outcomes[i][1] for i in idx])
        frac_b = float(np.mean(b_rec == 1))
        corr = float(np.mean(a_rec * b_rec))
        print(f"  {th:.4f}         {frac_b:.4f}                 {corr:+.4f}                                {z(-math.cos(th), 4):+.4f}")
        CHECK(abs(frac_b - 0.5) < 0.012, "Bob's marginal stays 1/2 (3 sigma = 0.011)")
        CHECK(abs(corr + math.cos(th)) < 0.025, "the correlation appears in the compared records")

    # ======================================================================
    print("\n--- Exercise answers")
    # 12.3: dimensions of the symmetric and antisymmetric subspaces of C^d (x) C^d
    for d in (2, 3, 4):
        sw = np.zeros((d * d, d * d))
        for i in range(d):
            for j in range(d):
                sw[j * d + i, i * d + j] = 1
        sym = int(round(np.trace((np.eye(d * d) + sw) / 2)))
        anti = int(round(np.trace((np.eye(d * d) - sw) / 2)))
        print(f"Ex 12.3: d = {d}: product {d * d}, symmetric {sym}, antisymmetric {anti}")
        CHECK(sym == d * (d + 1) // 2 and anti == d * (d - 1) // 2, "d(d+1)/2 and d(d-1)/2")
    # 12.5: three spinless fermions, three bosons
    w3 = np.linalg.eigvalsh(qm.fd_hamiltonian(np.zeros(400), 1 / 401))[:3]
    print(f"Ex 12.5: three spinless fermions {w3.sum() / w3[0]:.3f} E_1 (exact 14), bosons 3 E_1")
    CHECK_CLOSE(w3.sum() / w3[0], 14.0, 1e-3, "14 E_1")
    # 12.6: five electrons in a 1 nm box
    e1 = qm.H_PLANCK**2 / (8 * qm.M_E * (1e-9) ** 2) / qm.EV
    print(f"Ex 12.6: E_1 = {e1:.4f} eV for L = 1 nm; five electrons 19 E_1 = {19 * e1:.3f} eV; "
          f"five spinless fermions 55 E_1 = {55 * e1:.3f} eV")
    CHECK_CLOSE(e1, 0.37603, 1e-4, "E_1(1 nm) = 0.376 eV")
    CHECK(sum((k // 2 + 1) ** 2 for k in range(5)) == 19, "1+1+4+4+9 = 19")
    # 12.7: states 1 and 3
    c13 = separation_closed(1, 3)
    for kind in ("distinguishable", "boson", "fermion"):
        sep = qm.mean_square_separation(qm.two_particle_box_state(1, 3, x, kind), x, h)
        print(f"Ex 12.7: states 1 and 3, {kind:15s}: {sep:.6f}   1/6 - 5/(9 pi^2) = {1 / 6 - 5 / (9 * PI2):.6f}")
        CHECK_CLOSE(sep, 1 / 6 - 5 / (9 * PI2), 2e-6, f"Ex 12.7 {kind}")
        CHECK_CLOSE(c13[kind], 1 / 6 - 5 / (9 * PI2), 1e-15, "no exchange term")
    b1 = lambda t: qm.box_orbital(1, t)
    b3 = lambda t: qm.box_orbital(3, t)
    dens13 = {"distinguishable": lambda u, w: (b1(u) * b3(w)) ** 2,
              "boson": lambda u, w: (b1(u) * b3(w) + b3(u) * b1(w)) ** 2 / 2,
              "fermion": lambda u, w: (b1(u) * b3(w) - b3(u) * b1(w)) ** 2 / 2}
    near13 = {}
    for kind in ("distinguishable", "boson", "fermion"):
        near13[kind] = integrate.dblquad(lambda w, u: dens13[kind](u, w), 0, 1,
                                         lambda u: max(0.0, u - 0.1), lambda u: min(1.0, u + 0.1),
                                         epsabs=1e-11, epsrel=1e-11)[0]
    print(f"Ex 12.7: but P(|x1 - x2| < 0.1) still differs: distinguishable {near13['distinguishable']:.4f}, "
          f"boson {near13['boson']:.4f}, fermion {near13['fermion']:.4f}")
    CHECK(near13["boson"] > near13["distinguishable"] > near13["fermion"], "Ex 12.7 the distributions still differ")
    # 12.9: probability of being in the same half of the box
    left = x < 0.5
    ov = 4 / (3 * PI)
    for kind, psi, want in (("distinguishable", psi_d, 0.5), ("boson", psi_b, 0.5 + 2 * ov**2),
                            ("fermion", psi_f, 0.5 - 2 * ov**2)):
        same = float((np.sum(psi[np.ix_(left, left)] ** 2) + np.sum(psi[np.ix_(~left, ~left)] ** 2)) * h * h)
        print(f"Ex 12.9: P(same half) {kind:15s}: grid {same:.6f}   closed form {want:.6f}")
        CHECK_CLOSE(same, want, 2e-3, f"Ex 12.9 {kind}")
    ovq = integrate.quad(lambda t: qm.box_orbital(1, t) * qm.box_orbital(2, t), 0, 0.5)[0]
    CHECK_CLOSE(ovq, 4 / (3 * PI), 1e-12, "int_0^1/2 psi1 psi2 = 4/(3 pi)")
    print(f"Ex 12.9: (4/(3 pi))^2 = {ov**2:.6f}")
    # 12.10: states 1 and 4
    c14 = separation_closed(1, 4)
    for kind in ("distinguishable", "boson", "fermion"):
        sep = qm.mean_square_separation(qm.two_particle_box_state(1, 4, x, kind), x, h)
        print(f"Ex 12.10: states 1 and 4, {kind:15s}: grid {sep:.6f}   closed form {c14[kind]:.6f}")
        CHECK_CLOSE(sep, c14[kind], 3e-6, f"Ex 12.10 {kind}")
    CHECK_CLOSE(c14["distinguishable"], 1 / 6 - 17 / (32 * PI2), 1e-15, "1/6 - 17/(32 pi^2)")
    print(f"Ex 12.10: <1|x|4> = -32/(225 pi^2) = {-32 / (225 * PI2):.6f}, exchange term {2 * (32 / (225 * PI2)) ** 2:.6f}")
    # 12.13: the "-|11>" state is maximally entangled
    st = ket(1, 1, 1, -1) / 2
    print(f"Ex 12.13: (|00>+|01>+|10>-|11>)/2: s = {np.round(qm.schmidt_decomposition(st, (2, 2))[0], 6).tolist()}, "
          f"S = {qm.entanglement_entropy(st, (2, 2)):.6f} bits")
    CHECK_CLOSE(qm.entanglement_entropy(st, (2, 2)), 1.0, 1e-12, "Ex 12.13 one bit")
    # 12.15: entropy family
    for t, want in ((PI / 8, 0.600876), (PI / 4, 1.0), (PI / 6, None)):
        ent = qm.entanglement_entropy(ket(math.cos(t), 0, 0, math.sin(t)), (2, 2))
        print(f"Ex 12.15: t = {t:.6f}: S = {ent:.6f} bits")
        if want is not None:
            CHECK_CLOSE(ent, want, 5e-7, "Ex 12.15 entropy")
    CHECK_CLOSE(qm.entanglement_entropy(ket(math.cos(PI / 6), 0, 0, math.sin(PI / 6)), (2, 2)),
                -0.75 * math.log2(0.75) - 0.25 * math.log2(0.25), 1e-12, "S(pi/6) = H2(3/4)")
    # 12.16: a random 2 x 3 state has 2 Schmidt terms
    rng = np.random.default_rng(1216)
    r23 = rng.normal(size=6) + 1j * rng.normal(size=6)
    r23 /= np.linalg.norm(r23)
    s23 = qm.schmidt_decomposition(r23, (2, 3))[0]
    print(f"Ex 12.16: random 2 x 3 state: {len(s23)} Schmidt coefficients, S = {qm.entanglement_entropy(r23, (2, 3)):.6f} bits (<= 1)")
    CHECK(len(s23) == 2 and qm.entanglement_entropy(r23, (2, 3)) <= 1.0, "Ex 12.16 at most min(dA, dB) terms")
    # 12.17: purity at pi/8
    print(f"Ex 12.17: purity at t = pi/8: 1 - sin^2(pi/4)/2 = {1 - math.sin(PI / 4) ** 2 / 2:.6f}")
    CHECK_CLOSE(1 - math.sin(PI / 4) ** 2 / 2, 0.75, 1e-15, "Ex 12.17 0.75")
    # 12.19: classical mixture vs Bell state
    bell = ket(1, 0, 0, 1) / S2
    mix_cl = 0.5 * rho_of(ket(1, 0, 0, 0)) + 0.5 * rho_of(ket(0, 0, 0, 1))
    zz = [qm.expectation(qm.kron(qm.SIGMA_Z, qm.SIGMA_Z), r).real for r in (rho_of(bell), mix_cl)]
    xx = [qm.expectation(qm.kron(qm.SIGMA_X, qm.SIGMA_X), r).real for r in (rho_of(bell), mix_cl)]
    same_a = np.allclose(qm.partial_trace(rho_of(bell), (2, 2), [0]), qm.partial_trace(mix_cl, (2, 2), [0]))
    print(f"Ex 12.19: <ZZ> Bell {zz[0]:+.0f}, mixture {zz[1]:+.0f};  <XX> Bell {xx[0]:+.0f}, mixture {z(xx[1]):+.0f};"
          f"  same rho_A: {same_a}")
    CHECK(abs(zz[0] - 1) < 1e-15 and abs(zz[1] - 1) < 1e-15 and abs(xx[0] - 1) < 1e-15 and abs(xx[1]) < 1e-15 and same_a,
          "Ex 12.19 the x correlation separates them")
    yy = qm.expectation(qm.kron(qm.SIGMA_Y, qm.SIGMA_Y), rho_of(bell)).real
    n_xy = (qm.SIGMA_X + qm.SIGMA_Y) / S2
    nn = qm.expectation(qm.kron(n_xy, n_xy), rho_of(bell)).real
    print(f"Ex 12.19: Bell state <YY> = {yy:+.0f}; same axis (x + y)/sqrt2 on both sides: {nn:+.6f}")
    CHECK(abs(yy + 1) < 1e-15 and abs(nn) < 1e-15, "Ex 12.19 anticorrelated along y, uncorrelated along (x+y)/sqrt2")
    # 12.20: sigma.sigma on the singlet = -3
    print(f"Ex 12.20: <singlet| sigma1.sigma2 |singlet> = {qm.expectation(sig_dot, sing).real:+.6f}")
    CHECK_CLOSE(qm.expectation(sig_dot, sing).real, -3.0, 1e-14, "Ex 12.20 -3")
    # 12.21: joint probability at 60 degrees
    th = math.radians(60)
    p_pp = 0.5 * math.sin(th / 2) ** 2
    pa = (i2 + qm.spin_observable(0.0)) / 2
    pb60 = (i2 + qm.spin_observable(th)) / 2
    print(f"Ex 12.21: P(+, +) at 60 deg = {p_pp:.6f} (projectors: {qm.expectation(qm.kron(pa, pb60), sing).real:.6f})")
    CHECK_CLOSE(p_pp, qm.expectation(qm.kron(pa, pb60), sing).real, 1e-15, "Ex 12.21 P(++)")
    CHECK_CLOSE(p_pp, 0.125, 1e-15, "Ex 12.21 1/8")
    # 12.22: Bell's local model on a circle, deterministic midpoint quadrature in lambda
    lamc = 2 * PI * (np.arange(7200) + 0.5) / 7200
    e_c = lambda a, b: float(np.mean(-np.sign(np.cos(a - lamc)) * np.sign(np.cos(b - lamc))))
    s_c = chsh_x_z(e_c, *ang)
    print(f"Ex 12.22: circle model E(pi/4) = {e_c(0, PI / 4):+.4f}, E(3pi/4) = {e_c(0, 3 * PI / 4):+.4f}, S = {s_c:+.4f}")
    CHECK_CLOSE(e_c(0, PI / 4), -0.5, 1e-12, "Ex 12.22 E(pi/4) = -1/2")
    CHECK_CLOSE(s_c, -2.0, 1e-12, "Ex 12.22 S = -2")
    # 12.23: the notebook family for cos(pi/8)|00> + sin(pi/8)|11>
    fam = lambda ph: abs(qm.chsh_value(part, 0.0, 2 * ph, ph, 3 * ph))
    phs = np.linspace(0, PI, 3601)
    vals_f = [fam(p) for p in phs]
    k = int(np.argmax(vals_f))
    res = optimize.minimize_scalar(lambda p: -fam(p), bounds=(phs[max(k - 1, 0)], phs[min(k + 1, 3600)]),
                                   method="bounded", options={"xatol": 1e-12})
    print(f"Ex 12.23: family max |S| for cos(pi/8)|00>+sin(pi/8)|11>: {-res.fun:.4f} at phi = {res.x / PI:.4f} pi;"
          f" best over all angles 2 sqrt(3/2) = {2 * math.sqrt(1.5):.4f}")
    CHECK(2 < -res.fun < 2 * math.sqrt(1.5), "Ex 12.23 family violates, but less than the optimum")
    # closed form of the family: |S| = |3 cos(phi) - cos(3 phi)| type combination with sin(2t) weights
    fam_cf = lambda ph: abs(corr_cos_sin(PI / 8, 0, ph) - corr_cos_sin(PI / 8, 0, 3 * ph)
                            + corr_cos_sin(PI / 8, 2 * ph, ph) + corr_cos_sin(PI / 8, 2 * ph, 3 * ph))
    CHECK_CLOSE(-res.fun, fam_cf(res.x), 1e-13, "Ex 12.23 closed-form correlation agrees")
    # 12.26: Bob's <sigma_z> in the partially entangled state
    print(f"Ex 12.26: Bob's P(up) = cos^2(pi/8) = {math.cos(PI / 8) ** 2:.6f} for every axis of Alice")
    CHECK_CLOSE(math.cos(PI / 8) ** 2, 0.853553, 5e-7, "Ex 12.26")

    return book_finish(12)


if __name__ == "__main__":
    sys.exit(main())
