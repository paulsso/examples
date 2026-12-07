"""ch10.py - the worked examples of Chapter 10, Open Quantum Systems and
Decoherence, self-checking.

Every number the chapter quotes is printed here and checked against an
independent value: a closed form, a second method (a partial trace of the
dilation, an ODE integration of the Bloch equations, an eigenvalue of a
small matrix), or a known constant. Qubit convention as in aqm: |0> is the
ground state, |1> the excited state, sigma_- = |0><1|, sigma_z = diag(1, -1),
so the ground state has Bloch component r_z = +1. Units hbar = 1 with rates
and times in any consistent unit, except Example 10.9 (SI).

Run: make -C advanced-quantum-mechanics book-check CH=10
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import aqm

from scipy import integrate, linalg, optimize

SM = aqm.SIGMA_MINUS
SP = aqm.dagger(SM)
SX, SY, SZ = aqm.SIGMA_X, aqm.SIGMA_Y, aqm.SIGMA_Z
I2 = np.eye(2, dtype=complex)
KET0 = np.array([1, 0], dtype=complex)
KET1 = np.array([0, 1], dtype=complex)
PLUS = np.full((2, 2), 0.5, dtype=complex)               # |+><+|
GROUND = np.diag([1, 0]).astype(complex)
EXCITED = np.diag([0, 1]).astype(complex)
Z2 = np.zeros((2, 2), dtype=complex)


def z(v, nd=6):
    """Round for printing, turning -0.0 into 0.0."""
    return round(float(v), nd) + 0.0


def fmt(v, nd=6):
    return f"{z(v, nd):.{nd}f}"


def superop_of_kraus(ks):
    """Row-major superoperator sum_k K (x) K* of a Kraus map (vec(K r K^+) = (K (x) K*) vec r)."""
    return sum(np.kron(k, k.conj()) for k in ks)


def apply_super(s, rho):
    d = rho.shape[0]
    return (s @ rho.reshape(-1)).reshape(d, d)


def random_state(rng, d):
    a = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    r = a @ aqm.dagger(a)
    return r / np.trace(r)


def bell_choi_test(channel):
    """(id (x) Phi)(|Phi+><Phi+|) for a qubit map, built by hand from the definition."""
    out = np.zeros((4, 4), dtype=complex)
    for i in range(2):
        for j in range(2):
            e = np.zeros((2, 2), dtype=complex)
            e[i, j] = 1
            out += 0.5 * np.kron(e, channel(e))
    return out


# =============================================================================
# 10.1 Quantum channels
# =============================================================================

def example_10_1():
    example("10.1", "Kraus operators of a beam splitter")
    p = 0.3
    u = np.eye(4, dtype=complex)                    # basis |s e>: 00, 01, 10, 11
    c, s = math.sqrt(1 - p), math.sqrt(p)
    u[np.ix_([2, 1], [2, 1])] = [[c, -s], [s, c]]   # |10> -> c|10> + s|01>
    ks = aqm.kraus_from_unitary(u, np.array([1, 0]), 2, 2)
    print(f"p = {p}: K0 = diag({fmt(ks[0][0, 0].real)}, {fmt(ks[0][1, 1].real)}), "
          f"K1 = {fmt(ks[1][0, 1].real)} |0><1|")
    comp = sum(aqm.dagger(k) @ k for k in ks)
    err = np.abs(comp - I2).max()
    print(f"sum K^+ K = I: {err < 1e-15}")
    CHECK(np.allclose(u @ aqm.dagger(u), np.eye(4), atol=1e-15), "U is unitary")
    CHECK_CLOSE(ks[0][1, 1].real, math.sqrt(0.7), 1e-15, "K0[1,1] = sqrt(1-p)")
    CHECK_CLOSE(ks[0][0, 0].real, 1.0, 1e-15, "K0[0,0] = 1")
    CHECK_CLOSE(ks[1][0, 1].real, math.sqrt(0.3), 1e-15, "K1[0,1] = sqrt(p)")
    CHECK(abs(ks[1][1, 0]) + abs(ks[1][0, 0]) + abs(ks[1][1, 1]) < 1e-15, "K1 has one entry")
    CHECK(err < 1e-15, "completeness")
    # the Kraus form against the partial trace of the dilation, on |+><+|
    env0 = np.diag([1, 0]).astype(complex)
    big = u @ np.kron(PLUS, env0) @ aqm.dagger(u)
    by_trace = aqm.partial_trace(big, [2, 2], [0])
    by_kraus = aqm.apply_kraus(PLUS, ks)
    print("Tr_E[U(rho (x) |0><0|)U^+] for rho = |+><+|:")
    for row in by_trace:
        print("   ", "  ".join(fmt(x.real) for x in row))
    print(f"partial trace = Kraus sum to 1e-15: {np.abs(by_trace - by_kraus).max() < 1e-15}")
    CHECK(np.abs(by_trace - by_kraus).max() < 1e-15, "Kraus sum = partial trace of the dilation")
    CHECK_CLOSE(by_trace[0, 0].real, 0.5 + 0.5 * p, 1e-15, "ground population (1+p)/2")
    CHECK_CLOSE(by_trace[0, 1].real, 0.5 * math.sqrt(1 - p), 1e-15, "coherence sqrt(1-p)/2")


def example_10_2():
    example("10.2", "Amplitude damping shrinks the Bloch ball")
    p = 0.3
    ks = aqm.kraus_amplitude_damping(p)
    states = [("|0>", GROUND), ("|1>", EXCITED), ("|+>", PLUS),
              ("|+i>", aqm.pure_density_matrix([1, 1j])), ("I/2", I2 / 2)]
    print(f"p = {p}:   state      r before               r after")
    for name, rho in states:
        r0 = aqm.bloch_vector(rho)
        r1 = aqm.bloch_vector(aqm.apply_kraus(rho, ks))
        print(f"          {name:5s}  ({z(r0[0], 3):6.3f}, {z(r0[1], 3):6.3f}, {z(r0[2], 3):6.3f})"
              f"   ({z(r1[0], 3):6.3f}, {z(r1[1], 3):6.3f}, {z(r1[2], 3):6.3f})")
        pred = np.array([math.sqrt(1 - p) * r0[0], math.sqrt(1 - p) * r0[1], p + (1 - p) * r0[2]])
        CHECK(np.allclose(r1, pred, atol=1e-15), "affine Bloch map for %s", name)
    CHECK_CLOSE(math.sqrt(1 - p), 0.83666, 1e-5, "sqrt(0.7) = 0.837")


def example_10_3():
    example("10.3", "Two Kraus sets, one channel")
    q = 0.1
    lam = 1 - (1 - 2 * q) ** 2
    set_a = [math.sqrt(1 - q) * I2, math.sqrt(q) * SZ]
    set_b = [np.diag([1, math.sqrt(1 - lam)]).astype(complex), np.diag([0, math.sqrt(lam)]).astype(complex)]
    print(f"set A: sqrt(1-q) I, sqrt(q) sigma_z with q = {q}")
    print(f"set B: diag(1, sqrt(1-lambda)), diag(0, sqrt(lambda)) with lambda = {fmt(lam, 2)}")
    rng = np.random.default_rng(1003)
    diff = max(np.abs(aqm.apply_kraus(r, set_a) - aqm.apply_kraus(r, set_b)).max()
               for r in (random_state(rng, 2) for _ in range(20)))
    print(f"same output on 20 random states (to 1e-15): {diff < 1e-15}")
    out = aqm.apply_kraus(PLUS, set_a)
    print(f"coherence factor of both: {fmt(2 * out[0, 1].real, 4)} (= 1 - 2q = sqrt(1 - lambda))")
    # the unitary that mixes one set into the other: B_j = sum_k W_jk A_k
    w = np.array([[np.trace(aqm.dagger(a) @ b).real / 2 / (np.trace(aqm.dagger(a) @ a).real / 2)
                   for a in set_a] for b in set_b])
    mixed = [sum(w[j, k] * set_a[k] for k in range(2)) for j in range(2)]
    print("mixing matrix W:", "  ".join(fmt(x, 4) for x in w.reshape(-1)))
    CHECK(diff < 1e-15, "the two sets give the same channel")
    CHECK_CLOSE(lam, 0.36, 1e-15, "lambda = 1 - (1-2q)^2 = 0.36")
    CHECK_CLOSE(2 * out[0, 1].real, 0.8, 1e-15, "coherence factor 0.8")
    CHECK(np.allclose(w @ w.T, np.eye(2), atol=1e-15), "W is orthogonal (unitary)")
    CHECK(all(np.allclose(m, b, atol=1e-15) for m, b in zip(mixed, set_b)), "B = W A")
    CHECK(np.allclose(w, [[math.sqrt(0.9), math.sqrt(0.1)], [math.sqrt(0.1), -math.sqrt(0.9)]], atol=1e-15),
          "W = [[sqrt .9, sqrt .1], [sqrt .1, -sqrt .9]]")


# =============================================================================
# 10.1.2 Complete positivity
# =============================================================================

def example_10_4():
    example("10.4", "Transposing half of a Bell state")
    rng = np.random.default_rng(1004)
    sts = [random_state(rng, 2) for _ in range(1000)]
    worst = max(np.abs(np.linalg.eigvalsh(r.T) - np.linalg.eigvalsh(r)).max() for r in sts)
    print(f"transpose of 1000 random qubit states: spectrum unchanged: {worst < 1e-14}")
    out = bell_choi_test(lambda r: r.T)
    ev = np.linalg.eigvalsh(out)
    print("(id (x) T)|Phi+><Phi+| eigenvalues:", "  ".join(fmt(x, 4) for x in ev))
    swap = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=complex)
    CHECK(worst < 1e-14, "transpose is a positive map: same spectrum")
    CHECK(np.allclose(out, swap / 2), "(id x T)|Phi+><Phi+| = SWAP/2")
    CHECK(np.allclose(ev, [-0.5, 0.5, 0.5, 0.5]), "eigenvalues -1/2, 1/2, 1/2, 1/2")
    bell = np.array([1, 0, 0, 1], dtype=complex) / math.sqrt(2)
    CHECK(np.allclose(out, aqm.partial_transpose(aqm.pure_density_matrix(bell), [2, 2], 1)),
          "same as aqm.partial_transpose")


def example_10_5():
    example("10.5", "Choi matrices of amplitude damping and the transpose")
    p = 0.3
    ks = aqm.kraus_amplitude_damping(p)
    j_ad = aqm.choi_matrix(lambda r: aqm.apply_kraus(r, ks), 2)
    j_t = aqm.choi_matrix(lambda r: r.T, 2)
    ev_ad = np.linalg.eigvalsh(j_ad)
    ev_t = np.linalg.eigvalsh(j_t)
    print("amplitude damping, p = 0.3: Choi eigenvalues", "  ".join(fmt(x, 4) for x in ev_ad))
    print("transpose:                  Choi eigenvalues", "  ".join(fmt(x, 4) for x in ev_t))
    # by hand: the two vectors (I x K_k) sum_i |ii>
    v0 = np.array([1, 0, 0, math.sqrt(1 - p)])
    v1 = np.array([0, 0, math.sqrt(p), 0])
    by_hand = np.outer(v0, v0) + np.outer(v1, v1)
    CHECK(np.allclose(j_ad, by_hand, atol=1e-15), "J = |v0><v0| + |v1><v1|")
    CHECK(np.allclose(ev_ad, [0, 0, p, 2 - p], atol=1e-14), "eigenvalues {0, 0, p, 2-p}")
    CHECK(np.allclose(ev_t, [-1, 1, 1, 1], atol=1e-14), "transpose: {-1, 1, 1, 1}")
    swap = np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]], dtype=complex)
    CHECK(np.allclose(j_t, swap), "Choi of transpose = SWAP")
    CHECK_CLOSE(np.trace(j_ad).real, 2.0, 1e-14, "Tr J = d")


def example_10_6():
    example("10.6", "Kraus operators recovered from a Choi matrix")
    p = 0.3
    ks = aqm.kraus_amplitude_damping(p)
    j = aqm.choi_matrix(lambda r: aqm.apply_kraus(r, ks), 2)
    w, v = np.linalg.eigh(j)
    keep = [i for i in range(4) if w[i] > 1e-12]
    # (I x K)|Omega> = sum_i |i> (x) K|i>: entry [2*i + a] = K[a, i]
    rec = [math.sqrt(w[i]) * v[:, i].reshape(2, 2).T for i in keep]
    print(f"rank of J = {len(keep)} -> {len(keep)} Kraus operators")
    for n, k in enumerate(rec):
        print(f"  K'_{n} =", "  ".join(fmt(abs(x), 6) for x in k.reshape(-1)), "(moduli)")
    rng = np.random.default_rng(1006)
    diff = max(np.abs(aqm.apply_kraus(r, rec) - aqm.apply_kraus(r, ks)).max()
               for r in (random_state(rng, 2) for _ in range(20)))
    vmat = sum(np.kron(k, np.eye(2)[:, [n]]) for n, k in enumerate(rec))   # V = sum_k K_k (x) |k>
    iso = np.abs(aqm.dagger(vmat) @ vmat - I2).max()
    print(f"same channel on 20 random states: {diff < 1e-14};  V^+V = I: {iso < 1e-14}  (V is {vmat.shape[0]} x {vmat.shape[1]})")
    CHECK(len(keep) == 2, "two Kraus operators")
    CHECK(diff < 1e-14, "recovered Kraus set gives the same channel")
    CHECK(iso < 1e-14, "Stinespring isometry")
    CHECK(sorted(round(float(np.linalg.norm(k) ** 2), 12) for k in rec) == [round(p, 12), round(2 - p, 12)],
          "Hilbert-Schmidt norms^2 = Choi eigenvalues")


# =============================================================================
# 10.2 The Lindblad master equation
# =============================================================================

def example_10_7():
    example("10.7", "The semigroup law for amplitude damping")
    p1, p2 = 0.3, 0.5
    s1 = superop_of_kraus(aqm.kraus_amplitude_damping(p1))
    s2 = superop_of_kraus(aqm.kraus_amplitude_damping(p2))
    p12 = 1 - (1 - p1) * (1 - p2)
    s12 = superop_of_kraus(aqm.kraus_amplitude_damping(p12))
    print(f"p = {p1} then p = {p2}: one channel with p = {fmt(p12, 2)}  (1 - p = 0.7 x 0.5)")
    CHECK(np.allclose(s2 @ s1, s12, atol=1e-15), "composition of amplitude-damping channels")
    CHECK_CLOSE(p12, 0.65, 1e-15, "p = 0.65")
    gt = -math.log(1 - p1)
    prop = aqm.lindblad_propagator(Z2, [SM], gt)
    print(f"Lindblad, L = sigma_-, gamma t = -ln(1 - p) = {fmt(gt)}: "
          f"exp(L t) = Kraus superoperator to 1e-13: {np.abs(prop - s1).max() < 1e-13}")
    CHECK(np.abs(prop - s1).max() < 1e-13, "exp(L t) = amplitude damping with p = 1 - e^{-gamma t}")
    CHECK_CLOSE(gt, 0.356675, 1e-6, "gamma t = 0.356675")
    ta, tb = 0.4, 0.9
    pa = aqm.lindblad_propagator(Z2, [SM], ta)
    pb = aqm.lindblad_propagator(Z2, [SM], tb)
    pab = aqm.lindblad_propagator(Z2, [SM], ta + tb)
    CHECK(np.abs(pa @ pb - pab).max() < 1e-14, "Phi_t Phi_s = Phi_{t+s}")


def example_10_8():
    example("10.8", "One Kraus step of length dt")
    h = 0.5 * SX
    lop = SM
    m = 1j * h + 0.5 * aqm.dagger(lop) @ lop
    prev = None
    print("    dt      |step - exact|   ratio   |sum K^+K - I| / dt^2")
    for dt in (0.1, 0.05, 0.025):
        k0 = I2 - m * dt
        k1 = math.sqrt(dt) * lop
        step = aqm.apply_kraus(PLUS, [k0, k1])
        exact = apply_super(aqm.lindblad_propagator(h, [lop], dt), PLUS)
        err = np.abs(step - exact).max()
        dev = np.abs(aqm.dagger(k0) @ k0 + aqm.dagger(k1) @ k1 - I2).max() / dt**2
        ratio = "" if prev is None else f"{prev / err:6.2f}"
        print(f"  {dt:6.3f}   {err:.3e}      {ratio:6s}  {dev:.6f}")
        CHECK_CLOSE(dev, np.abs(aqm.dagger(m) @ m).max(), 1e-12, "deviation = dt^2 M^+M")
        if prev is not None:
            CHECK(3.6 < prev / err < 4.4, "error falls as dt^2 (ratio %g)", prev / err)
        prev = err
    CHECK_CLOSE(np.abs(aqm.dagger(m) @ m).max(), 0.5, 1e-15, "max |M^+M| = 1/2")


def example_10_9():
    example("10.9", "The rate of a Lindblad term from the golden rule")
    rad = aqm.radial_dipole_integral(1, 0, 2, 1)
    r_len = abs(rad) / math.sqrt(3) * aqm.A0
    omega = 0.375 * aqm.HARTREE_EV * aqm.EV / aqm.HBAR
    gam = aqm.spontaneous_emission_rate(omega, r_len)
    closed = (2 / 3) ** 8 * aqm.ALPHA**5 * aqm.M_E * aqm.C_LIGHT**2 / aqm.HBAR
    print(f"hydrogen 2p -> 1s: gamma = {gam:.4e} s^-1, T1 = 1/gamma = {1e9 / gam:.3f} ns")
    print(f"natural linewidth gamma/2pi = {gam / (2 * math.pi) / 1e6:.2f} MHz, "
          f"transition frequency omega/2pi = {omega / (2 * math.pi):.4e} Hz")
    print(f"omega/gamma = {omega / gam:.2e}  (the bath forgets in ~1/omega, the atom decays in 1/gamma)")
    CHECK_CLOSE(gam / closed, 1.0, 1e-10, "A = (2/3)^8 alpha^5 m c^2 / hbar")
    CHECK_CLOSE(1e9 / gam, 1.595, 0.0005, "lifetime 1.595 ns")
    CHECK_CLOSE(gam / (2 * math.pi) / 1e6, 99.76, 0.005, "linewidth 99.76 MHz")
    CHECK_CLOSE(omega / gam / 1e7, 2.47, 0.005, "omega/gamma = 2.47e7")
    CHECK_CLOSE(omega / (2 * math.pi) / 1e15, 2.4674, 0.0001, "Lyman-alpha 2.467e15 Hz")


def example_10_10():
    example("10.10", "Superoperator against the direct right-hand side")
    rng = np.random.default_rng(10)
    d = 4
    a = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    b = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    x = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    vec_err = np.abs((a @ x @ b).reshape(-1) - np.kron(a, b.T) @ x.reshape(-1)).max()
    print(f"vec(A X B) = (A (x) B^T) vec(X) to 1e-12: {vec_err < 1e-12}")
    h, ls = random_model()
    sup = aqm.lindblad_superoperator(h, ls)
    rho = random_state(rng, d)
    diff = np.abs(apply_super(sup, rho) - aqm.lindblad_rhs(rho, h, ls)).max()
    tr_row = np.abs(np.eye(d).reshape(-1) @ sup).max()
    print(f"random 4-level model: L is {sup.shape[0]} x {sup.shape[1]}; "
          f"L vec(rho) = rhs: {diff < 1e-12}; vec(I)^T L = 0: {tr_row < 1e-12}")
    CHECK(vec_err < 1e-12, "vec identity")
    CHECK(diff < 1e-12, "superoperator = direct rhs")
    CHECK(tr_row < 1e-12, "vec(I)^T L = 0: trace preserved")
    CHECK(sup.shape == (16, 16), "d^2 x d^2")


def random_model():
    """The random 4-level model of THEORY.md, Chapter 10 (a)."""
    rng = np.random.default_rng(10)
    d = 4
    a = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    hr = (a + aqm.dagger(a)) / 2
    ls = [0.5 * (rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) for _ in range(3)]
    psi = rng.normal(size=d) + 1j * rng.normal(size=d)
    psi /= np.linalg.norm(psi)
    random_model.psi = psi
    return hr, ls


def example_10_11():
    example("10.11", "Two hundred exact steps of a random model")
    hr, ls = random_model()
    psi = random_model.psi
    traj = aqm.lindblad_evolve(np.outer(psi, psi.conj()), hr, ls, np.arange(1, 201) * 0.05)
    tr_err = max(abs(np.trace(r) - 1) for r in traj)
    herm_err = max(np.abs(r - aqm.dagger(r)).max() for r in traj)
    min_eig = min(np.linalg.eigvalsh((r + aqm.dagger(r)) / 2).min() for r in traj)
    pur = [aqm.purity(r) for r in traj]
    print(f"200 steps of dt = 0.05: max|Tr rho - 1| < 1e-12: {tr_err < 1e-12}, "
          f"max|rho - rho^+| < 1e-12: {herm_err < 1e-12}")
    print(f"smallest eigenvalue along the path = {max(min_eig, 0.0):.4f}; "
          f"purity 1 -> {pur[-1]:.4f}")
    CHECK(tr_err < 1e-12, "trace preserved to 1e-12")
    CHECK(herm_err < 1e-12, "hermiticity preserved to 1e-12")
    CHECK(min_eig > -1e-12, "rho stays positive")
    CHECK_CLOSE(max(min_eig, 0.0), 0.0025, 0.00005, "min eigenvalue 0.0025")
    # an independent integrator: scipy's adaptive RK on the direct right-hand side
    rho0 = np.outer(psi, psi.conj())
    f = lambda t, y: aqm.lindblad_rhs(y.reshape(4, 4), hr, ls).reshape(-1)
    sol = integrate.solve_ivp(f, (0, 10.0), rho0.reshape(-1).astype(complex), rtol=1e-11, atol=1e-13)
    CHECK(np.abs(sol.y[:, -1].reshape(4, 4) - traj[-1]).max() < 1e-8, "exp(L t) = adaptive ODE solution")
    ss = aqm.lindblad_steady_state(hr, ls)
    CHECK(np.abs(traj[-1] - ss).max() < 1e-6, "reached the steady state by t = 10")
    CHECK_CLOSE(pur[-1], aqm.purity(ss), 1e-6, "final purity = steady-state purity")


def example_10_12():
    example("10.12", "An RK4 step that leaves the state space")
    sup = aqm.lindblad_superoperator(Z2, [SM])
    print("  gamma dt   RK4 rho_11   RK4 rho_00   exact rho_11   trace")
    for x in (0.1, 1.0, 2.0, 3.0):
        k = np.eye(4) + sup * x + (sup * x) @ (sup * x) / 2 + np.linalg.matrix_power(sup * x, 3) / 6 \
            + np.linalg.matrix_power(sup * x, 4) / 24
        r = apply_super(k, EXCITED)
        exact = math.exp(-x)
        poly = 1 - x + x**2 / 2 - x**3 / 6 + x**4 / 24
        print(f"  {x:5.1f}    {r[1, 1].real:10.6f}   {r[0, 0].real:10.6f}   {exact:10.6f}    {np.trace(r).real:.6f}")
        CHECK_CLOSE(r[1, 1].real, poly, 1e-14, "RK4 factor = Taylor quartic of e^-x")
        CHECK_CLOSE(np.trace(r).real, 1.0, 1e-14, "RK4 preserves the trace")
    CHECK_CLOSE(1 - 3 + 4.5 - 4.5 + 81 / 24, 1.375, 1e-15, "x = 3: 1.375")
    root = optimize.brentq(lambda x: 1 - x + x**2 / 2 - x**3 / 6 + x**4 / 24 - 1, 1, 4)
    print(f"RK4 keeps rho_00 >= 0 only while gamma dt <= {root:.6f}")
    CHECK_CLOSE(root, 2.785294, 1e-6, "RK4 real-axis stability limit 2.785294")


def example_10_13():
    example("10.13", "A negative rate pushes an eigenvalue below zero")
    bad = aqm.lindblad_evolve(GROUND, Z2, [SX], [0.1], rates=[-1.0])[0]
    good = aqm.lindblad_evolve(GROUND, Z2, [SX], [0.1], rates=[1.0])[0]
    ev_b = np.linalg.eigvalsh(bad)
    ev_g = np.linalg.eigvalsh(good)
    zb = aqm.bloch_vector(bad)[2]
    print(f"rate +1: eigenvalues {fmt(ev_g[0])}, {fmt(ev_g[1])};  r_z = {fmt(aqm.bloch_vector(good)[2])}")
    print(f"rate -1: eigenvalues {fmt(ev_b[0])}, {fmt(ev_b[1])};  r_z = {fmt(zb)};  "
          f"Tr rho = {fmt(np.trace(bad).real)}")
    CHECK_CLOSE(zb, math.exp(0.2), 1e-12, "z = e^{0.2}")
    CHECK_CLOSE(ev_b[0], (1 - math.exp(0.2)) / 2, 1e-12, "lowest eigenvalue (1 - e^0.2)/2")
    CHECK_CLOSE(ev_b[1], (1 + math.exp(0.2)) / 2, 1e-12, "highest eigenvalue (1 + e^0.2)/2")
    CHECK_CLOSE(np.trace(bad).real, 1.0, 1e-12, "trace still 1")
    CHECK(np.allclose(bad, aqm.dagger(bad)), "still Hermitian")
    CHECK_CLOSE(aqm.bloch_vector(good)[2], math.exp(-0.2), 1e-12, "rate +1: z = e^{-0.2}")


def pauli_generator(gx, gy, gz):
    return aqm.lindblad_superoperator(Z2, [SX, SY, SZ], [gx, gy, gz])


def example_10_14():
    example("10.14", "Positive but not completely positive")
    gx, gy, gz = -0.3, 1.0, 1.0
    t = 0.1
    prop = linalg.expm(pauli_generator(gx, gy, gz) * t)
    chan = lambda r: apply_super(prop, r)
    lam = [aqm.bloch_vector(chan(0.5 * s))[i] for i, s in enumerate((SX, SY, SZ))]
    rates = [2 * (gy + gz), 2 * (gx + gz), 2 * (gx + gy)]
    print(f"rates (gamma_x, gamma_y, gamma_z) = ({gx}, {gy}, {gz}), t = {t}")
    print("Bloch-axis decay rates", "  ".join(fmt(r, 1) for r in rates),
          "-> factors", "  ".join(fmt(x) for x in lam))
    rng = np.random.default_rng(1014)
    worst = 1.0
    for _ in range(2000):
        v = rng.normal(size=3)
        r = density_on_sphere(v)
        worst = min(worst, np.linalg.eigvalsh(chan(r)).min())
    jev = np.linalg.eigvalsh(aqm.choi_matrix(chan, 2))
    bell = np.linalg.eigvalsh(bell_choi_test(chan))
    print(f"2000 random pure states: smallest output eigenvalue {fmt(worst, 4)} (a positive map)")
    print("Choi eigenvalues", "  ".join(fmt(x, 4) for x in jev))
    print(f"on half of |Phi+>: smallest eigenvalue {fmt(bell[0], 4)}")
    for i in range(3):
        CHECK_CLOSE(lam[i], math.exp(-rates[i] * t), 1e-12, "axis factor e^{-Gamma t}")
    CHECK(worst > 0, "positive on every sampled state")
    px = (1 + lam[0] - lam[1] - lam[2]) / 4
    CHECK_CLOSE(jev[0], 2 * px, 1e-12, "lowest Choi eigenvalue = 2 p_x (Pauli-channel weights)")
    CHECK(jev[0] < 0, "not completely positive")
    CHECK_CLOSE(bell[0], px, 1e-12, "Bell test eigenvalue = p_x")
    # with all rates >= 0 the same construction is CP
    ok = np.linalg.eigvalsh(aqm.choi_matrix(lambda r: apply_super(linalg.expm(pauli_generator(0.3, 1, 1) * t), r), 2))
    CHECK(ok.min() > 0, "rates (0.3, 1, 1): CP")


def density_on_sphere(v):
    v = np.asarray(v, dtype=float)
    return aqm.density_from_bloch(v / np.linalg.norm(v))


# =============================================================================
# 10.3 Relaxation, dephasing and the driven atom
# =============================================================================

TIMES = np.linspace(0.1, 4.0, 40)


def fit_rate_time(times, y):
    return -1 / np.polyfit(times, np.log(y), 1)[0]


def example_10_15():
    example("10.15", "Fitting T1")
    t1 = 1.0
    pop = aqm.lindblad_evolve(EXCITED, Z2, [math.sqrt(1 / t1) * SM], TIMES)[:, 1, 1].real
    t1_fit = fit_rate_time(TIMES, pop)
    print(f"L = sigma_-/sqrt(T1), T1 = 1: rho_11 at t = 1, 2, 4: "
          f"{fmt(pop[9])}, {fmt(pop[19])}, {fmt(pop[39])}")
    print(f"fitted T1 = {t1_fit:.6f}")
    CHECK_CLOSE(t1_fit, t1, 1e-9, "T1 fit")
    for i, tt in ((9, 1.0), (19, 2.0), (39, 4.0)):
        CHECK_CLOSE(pop[i], math.exp(-tt), 1e-12, "rho_11 = e^{-t}")


def example_10_16():
    example("10.16", "Fitting T2 with pure dephasing")
    t1, gphi = 1.0, 0.3
    jumps = [math.sqrt(1 / t1) * SM, math.sqrt(gphi / 2) * SZ]
    pop = aqm.lindblad_evolve(EXCITED, Z2, jumps, TIMES)[:, 1, 1].real
    coh = np.abs(aqm.lindblad_evolve(PLUS, Z2, jumps, TIMES)[:, 0, 1])
    t1_fit = fit_rate_time(TIMES, pop)
    t2_fit = fit_rate_time(TIMES, coh)
    print("L1 = sqrt(1/T1) sigma_-, L2 = sqrt(gamma_phi/2) sigma_z, T1 = 1, gamma_phi = 0.3")
    print(f"fitted T1 = {t1_fit:.6f}, T2 = {t2_fit:.6f}  (1/T2 = 1/(2 T1) + gamma_phi)")
    CHECK_CLOSE(t1_fit, 1.0, 1e-9, "T1 unchanged by dephasing")
    CHECK_CLOSE(t2_fit, 1 / (0.5 / t1 + gphi), 1e-9, "T2 = 1.25")
    CHECK_CLOSE(t2_fit, 1.25, 1e-9, "T2 = 1.25")


def example_10_17():
    example("10.17", "T2 = 2 T1 without dephasing, and why not more")
    coh = np.abs(aqm.lindblad_evolve(PLUS, Z2, [SM], TIMES)[:, 0, 1])
    t2 = fit_rate_time(TIMES, coh)
    print(f"gamma_phi = 0: fitted T2 = {t2:.6f} T1")
    CHECK_CLOSE(t2, 2.0, 1e-9, "T2 = 2 T1")
    # a hypothetical T2 = 2.5 T1 starting from |+>: |r|^2 = e^{-2t/T2} + (1 - e^{-t})^2
    r2 = lambda t, t2h: math.exp(-2 * t / t2h) + (1 - math.exp(-t)) ** 2
    print("  t/T1    |r|^2 (T2 = 2 T1)   |r|^2 (T2 = 2.5 T1)")
    for t in (1.0, 3.0, 5.0, 8.0):
        print(f"  {t:4.1f}    {r2(t, 2.0):.6f}            {r2(t, 2.5):.6f}")
        CHECK(r2(t, 2.0) <= 1.0, "T2 = 2T1 stays in the ball")
        CHECK_CLOSE(r2(t, 2.0), 1 - math.exp(-t) + math.exp(-2 * t), 1e-14, "closed form 1 - e^-t + e^-2t")
    root = optimize.brentq(lambda t: r2(t, 2.5) - 1, 1.0, 6.0, xtol=1e-14)
    # independent: |r|^2 = 1  <=>  e^{0.2 t} = 2 - e^{-t}, solved by Newton
    tn = 3.0
    for _ in range(50):
        g = math.exp(0.2 * tn) - 2 + math.exp(-tn)
        dg = 0.2 * math.exp(0.2 * tn) - math.exp(-tn)
        tn -= g / dg
    print(f"T2 = 2.5 T1 would leave the Bloch ball at t = {root:.4f} T1")
    CHECK_CLOSE(root, tn, 1e-10, "crossing time by Newton on e^{0.2t} = 2 - e^{-t}")
    CHECK_CLOSE(root, 3.3799, 0.00005, "t = 3.380")


def example_10_18():
    example("10.18", "A qubit in a thermal bath")
    nbar, g = 0.5, 1.0
    jth = [math.sqrt(g * (nbar + 1)) * SM, math.sqrt(g * nbar) * SP]
    pe = aqm.lindblad_steady_state(Z2, jth)[1, 1].real
    rates = np.sort(-np.linalg.eigvals(aqm.lindblad_superoperator(Z2, jth)).real)
    print(f"nbar = {nbar}, gamma = {g}: steady rho_11 = {fmt(pe)}, rho_11/rho_00 = {fmt(pe / (1 - pe))}")
    print("eigenvalues of -L:", "  ".join(fmt(x, 4) for x in rates))
    print(f"hbar omega / k T = ln((nbar + 1)/nbar) = {fmt(math.log((nbar + 1) / nbar))}")
    CHECK_CLOSE(pe, nbar / (2 * nbar + 1), 1e-12, "rho_11 = nbar/(2 nbar + 1)")
    CHECK_CLOSE(pe / (1 - pe), nbar / (nbar + 1), 1e-12, "Boltzmann ratio nbar/(nbar+1)")
    CHECK(np.allclose(rates, [0, g * (2 * nbar + 1) / 2, g * (2 * nbar + 1) / 2, g * (2 * nbar + 1)], atol=1e-12),
          "rates {0, (2nbar+1)/2 twice, 2nbar+1}")
    CHECK_CLOSE(math.exp(-math.log(3)), 1 / 3, 1e-15, "e^{-ln 3} = 1/3")


def bloch_ode(omega, delta, gamma):
    """Optical Bloch equations for (u, v, w) = (2 Re rho01, 2 Im rho01, rho11 - rho00),
    derived by hand from H = -Delta|1><1| + (Omega/2) sigma_x and L = sqrt(Gamma) sigma_-."""
    def f(t, y):
        u, v, w = y
        return [-gamma / 2 * u + delta * v,
                -gamma / 2 * v - delta * u - omega * w,
                -gamma * (w + 1) + omega * v]
    return f


def example_10_19():
    example("10.19", "Damped Rabi oscillations")
    omega, gamma = 5.0, 1.0
    h, j = aqm.driven_two_level_ops(omega, 0.0, gamma)
    ts = np.array([0.2, 0.6, 1.0, 2.0, 4.0, 8.0, 40.0])
    traj = aqm.lindblad_evolve(GROUND, h, j, ts)
    sol = integrate.solve_ivp(bloch_ode(omega, 0.0, gamma), (0, 40), [0, 0, -1], t_eval=ts,
                              rtol=1e-11, atol=1e-13)
    ss = (omega**2 / 4) / (omega**2 / 2 + gamma**2 / 4)
    print(f"Omega = {omega}, Delta = 0, Gamma = {gamma}, from |0>:")
    print("   t     rho_11 (exp L t)   rho_11 (Bloch ODE)   sin^2(Omega t/2)")
    for n, t in enumerate(ts):
        r11 = traj[n][1, 1].real
        ode = (sol.y[2, n] + 1) / 2
        print(f"  {t:4.1f}   {r11:.6f}           {ode:.6f}             {math.sin(omega * t / 2) ** 2:.6f}")
        CHECK_CLOSE(r11, ode, 1e-8, "Lindblad = Bloch ODE")
    print(f"steady state (Omega^2/4)/(Omega^2/2 + Gamma^2/4) = {ss:.6f}")
    CHECK_CLOSE(traj[-1][1, 1].real, ss, 1e-12, "t = 40 is the steady state")
    CHECK_CLOSE(ss, 0.490196, 1e-6, "25/51")
    h1, j1 = aqm.driven_two_level_ops(1.0, 0.0, 1.0)
    late = aqm.lindblad_evolve(GROUND, h1, j1, [40.0])[0][1, 1].real
    print(f"Omega = Gamma: rho_11(t = 40) = {late:.6f}")
    CHECK_CLOSE(late, 1 / 3, 1e-12, "Omega = Gamma reaches 1/3 by t = 40")


def example_10_20():
    example("10.20", "The steady-state line")
    print("driven two-level atom, Gamma = 1:")
    for om, de in ((1.0, 0.0), (1.0, 1.0), (10.0, 0.0), (0.1, 0.0)):
        h, j = aqm.driven_two_level_ops(om, de, 1.0)
        ss = aqm.lindblad_steady_state(h, j)
        closed = (om**2 / 4) / (de**2 + om**2 / 2 + 0.25)
        print(f"  Omega = {om:4.1f}, Delta = {de:3.1f}: rho_11 = {ss[1, 1].real:.6f}   "
              f"formula {closed:.6f}")
        CHECK_CLOSE(ss[1, 1].real, closed, 1e-12, "rho_11 vs closed form")
        # second method: steady state of the hand-derived Bloch equations (3x3 linear solve)
        a = np.array([[-0.5, de, 0], [-de, -0.5, -om], [0, om, -1.0]])
        u, v, w = np.linalg.solve(a, [0, 0, 1.0])
        CHECK_CLOSE((w + 1) / 2, closed, 1e-12, "Bloch-equation steady state")
        CHECK_CLOSE(ss[0, 1].real, u / 2, 1e-12, "Re rho01 = u/2")
        CHECK_CLOSE(ss[0, 1].imag, v / 2, 1e-12, "Im rho01 = v/2")
    CHECK_CLOSE(1 / 7, 0.142857, 1e-6, "1/7")
    CHECK_CLOSE(25 / 50.25, 0.497512, 1e-6, "Omega = 10: 25/50.25")
    CHECK_CLOSE(0.0025 / 0.255, 0.009804, 1e-6, "Omega = 0.1: 0.0025/0.255")


def example_10_21():
    example("10.21", "Saturation and power broadening")
    h, j = aqm.driven_two_level_ops(1e3, 0.0, 1.0)
    sat = aqm.lindblad_steady_state(h, j)[1, 1].real
    print(f"Omega = 1000 Gamma: rho_11 = {sat:.8f}")
    CHECK_CLOSE(sat, 0.25e6 / (0.5e6 + 0.25), 1e-12, "rho_11 at Omega = 1000")
    CHECK_CLOSE(sat, 0.49999975, 1e-10, "0.49999975")
    print("   Omega   FWHM (root of rho_11 = peak/2)   Gamma sqrt(1 + 2 Omega^2/Gamma^2)")
    for om in (0.1, 1.0, 3.0, 10.0):
        peak = (om**2 / 4) / (om**2 / 2 + 0.25)

        def excess(de):
            hh, jj = aqm.driven_two_level_ops(om, de, 1.0)
            return aqm.lindblad_steady_state(hh, jj)[1, 1].real - peak / 2
        fwhm = 2 * optimize.brentq(excess, 0.01, 50.0, xtol=1e-13)
        pred = math.sqrt(1 + 2 * om**2)
        print(f"  {om:5.1f}   {fwhm:.6f}                         {pred:.6f}")
        CHECK_CLOSE(fwhm, pred, 1e-9, "FWHM = Gamma sqrt(1 + 2 Omega^2/Gamma^2)")
    CHECK_CLOSE(math.sqrt(3), 1.732051, 1e-6, "sqrt 3")


# =============================================================================
# 10.4 Decoherence and measurement
# =============================================================================

N_MAX = 24
A_OP = aqm.cavity_annihilation(N_MAX)
ZC = np.zeros((N_MAX, N_MAX), dtype=complex)


def cat_rho(alpha):
    cat = aqm.cavity_coherent_state(alpha, N_MAX) + aqm.cavity_coherent_state(-alpha, N_MAX)
    cat /= np.linalg.norm(cat)
    return np.outer(cat, cat.conj())


def example_10_22():
    example("10.22", "A coherent state stays coherent")
    alpha, t = 2.0, 0.5
    psi = aqm.cavity_coherent_state(alpha, N_MAX)
    rho = aqm.lindblad_evolve(np.outer(psi, psi.conj()), ZC, [A_OP], [t])[0]
    target = aqm.cavity_coherent_state(alpha * math.exp(-t / 2), N_MAX)
    fid = np.vdot(target, rho @ target).real
    pur = aqm.purity(rho)
    nbar = np.trace(rho @ aqm.dagger(A_OP) @ A_OP).real
    print(f"|alpha = 2>, gamma t = {t}: fidelity with |alpha e^(-gamma t/2)> = |{fmt(alpha * math.exp(-t / 2), 6)}> "
          f"is {fid:.8f}")
    print(f"purity {pur:.8f}; mean photon number {nbar:.6f} = 4 e^(-gamma t)")
    tail = sum(abs(x) ** 2 for x in aqm.cavity_coherent_state(alpha, 200)[N_MAX:])
    print(f"Fock-space truncation at n = {N_MAX}: weight lost {tail:.1e}")
    CHECK_CLOSE(fid, 1.0, 1e-8, "fidelity 1")
    CHECK_CLOSE(pur, 1.0, 1e-8, "purity 1")
    CHECK_CLOSE(nbar, 4 * math.exp(-t), 1e-7, "n = |alpha|^2 e^{-gamma t}")
    CHECK_CLOSE(alpha * math.exp(-t / 2), 1.557602, 1e-6, "2 e^-0.25")
    CHECK(tail < 1e-9, "truncation negligible")
    # a superposition is not: purity of the alpha = 2 cat after the same time
    cat_t = aqm.lindblad_evolve(cat_rho(alpha), ZC, [A_OP], [t])[0]
    print(f"the cat |2> + |-2> after the same time: purity {aqm.purity(cat_t):.6f}")
    c = math.exp(-2 * alpha**2 * (1 - math.exp(-t)))
    e = math.exp(-2 * (alpha * math.exp(-t / 2)) ** 2)
    # closed form: rho = (|b><b| + |-b><-b| + c(|b><-b| + h.c.))/(2(1 + c e)); Tr rho^2 below
    tr2 = (2 + 2 * e**2 + 2 * c**2 + 2 * c**2 * e**2 + 8 * c * e) / (4 * (1 + c * e) ** 2)
    CHECK_CLOSE(aqm.purity(cat_t), tr2, 1e-8, "cat purity closed form")
    CHECK_CLOSE(aqm.purity(cat_t), 0.501287, 1e-6, "purity 0.501287")


def example_10_23():
    example("10.23", "Cat coherence for three sizes")
    t = 0.1
    prop = aqm.lindblad_propagator(ZC, [A_OP], t)
    measured = {}
    print(f"cat |alpha> + |-alpha>, L = a, gamma = 1, t = {t}:")
    for alpha in (1.0, 1.5, 2.0):
        rho_t = apply_super(prop, cat_rho(alpha))
        c = aqm.cat_coherence(rho_t, alpha * math.exp(-t / 2))
        exact = math.exp(-2 * alpha**2 * (1 - math.exp(-t)))
        measured[alpha] = rate = -math.log(c) / t
        print(f"  alpha = {alpha}: coherence {c:.6f}, mean rate {rate:.4f} "
              f"({rate / (2 * alpha**2):.4f} x 2|alpha|^2)")
        CHECK_CLOSE(c, exact, 1e-9, "coherence vs exp(-2 alpha^2 (1 - e^-t))")
        # second method: c from the off-diagonal overlap <beta|rho|-beta>
        b = aqm.cavity_coherent_state(alpha * math.exp(-t / 2), N_MAX)
        mb = aqm.cavity_coherent_state(-alpha * math.exp(-t / 2), N_MAX)
        e = math.exp(-2 * (alpha * math.exp(-t / 2)) ** 2)
        off = np.vdot(b, rho_t @ mb).real
        diag = np.vdot(b, rho_t @ b).real
        # <b|rho|-b> / <b|rho|b> = (2e + c(1 + e^2)) / (1 + e^2 + 2ce), solve for c
        rr = off / diag
        c2 = (rr * (1 + e**2) - 2 * e) / ((1 + e**2) - 2 * rr * e)
        CHECK_CLOSE(c2, exact, 1e-8, "coherence from matrix elements")
    print(f"energy decay factor in the same time: e^(-0.1) = {math.exp(-t):.6f};  "
          f"(1 - e^(-0.1))/0.1 = {(1 - math.exp(-t)) / t:.4f}")
    CHECK_CLOSE(measured[2.0] / measured[1.0], 4.0, 1e-8, "rate ratio alpha = 2 : 1 is 4")
    CHECK_CLOSE((1 - math.exp(-t)) / t, 0.9516, 0.00005, "0.9516")


def example_10_24():
    example("10.24", "Decoherence long before dissipation")
    alpha = 2.0
    t_e = -math.log(1 - 1 / (2 * alpha**2))
    rho_e = aqm.lindblad_evolve(cat_rho(alpha), ZC, [A_OP], [t_e])[0]
    c_e = aqm.cat_coherence(rho_e, alpha * math.exp(-t_e / 2))
    num = lambda r: np.trace(r @ aqm.dagger(A_OP) @ A_OP).real
    ratio = num(rho_e) / num(cat_rho(alpha))
    print(f"alpha = 2: coherence falls to 1/e at gamma t = -ln(7/8) = {t_e:.5f}")
    print(f"coherence then {c_e:.6f};  photon number kept {ratio:.4f};  "
          f"short-time estimate 1/(2|alpha|^2) = {1 / (2 * alpha ** 2):.5f}")
    CHECK_CLOSE(t_e, 0.13353, 0.000005, "gamma t = 0.13353")
    CHECK_CLOSE(c_e, math.exp(-1), 1e-9, "coherence = 1/e")
    CHECK_CLOSE(ratio, 7 / 8, 1e-9, "photon number 7/8")


def example_10_25():
    example("10.25", "Quadratic survival at short times")
    omega = 1.0
    h = 0.5 * omega * SX
    dh2 = (aqm.expectation(h @ h, KET0) - aqm.expectation(h, KET0) ** 2).real
    print(f"H = (Omega/2) sigma_x, Omega = 1, from |0>: (Delta H)^2 = {dh2:.4f}")
    print("    t     P(t)          1 - (Delta H)^2 t^2   difference / t^4")
    for t in (0.05, 0.1, 0.2, 0.4):
        psi = linalg.expm(-1j * h * t) @ KET0
        p = abs(psi[0]) ** 2
        quad = 1 - dh2 * t**2
        print(f"  {t:5.2f}   {p:.10f}   {quad:.10f}         {(p - quad) / t**4:.6f}")
        CHECK_CLOSE(p, math.cos(omega * t / 2) ** 2, 1e-14, "P = cos^2(Omega t / 2)")
        CHECK_CLOSE((p - quad) / t**4, 1 / 48, 2e-3, "next term t^4/48")
    CHECK_CLOSE(dh2, 0.25, 1e-15, "(Delta H)^2 = Omega^2/4")


def example_10_26():
    example("10.26", "An interrupted Rabi pi-rotation")
    print("    N    P_N (simulated)   cos^(2N)(pi/2N)   1 - pi^2/(4N)")
    for n in (1, 2, 5, 10, 100):
        s = aqm.zeno_survival(n)
        closed = math.cos(math.pi / (2 * n)) ** (2 * n)
        print(f"  {n:4d}   {z(s, 6):.6f}          {z(closed, 6):.6f}          {1 - math.pi ** 2 / (4 * n):.6f}")
        CHECK_CLOSE(s, closed, 1e-12, "simulated = closed form")
    n99 = next(n for n in range(1, 1000) if aqm.zeno_survival(n) >= 0.99)
    print(f"smallest N with P_N >= 0.99: {n99};  estimate pi^2/(4 x 0.01) = {math.pi ** 2 / 0.04:.1f}")
    CHECK(n99 == 246, "N = 246")
    CHECK(math.cos(math.pi / 492) ** 492 >= 0.99 > math.cos(math.pi / 490) ** 490, "245 fails, 246 passes")
    CHECK_CLOSE(aqm.zeno_survival(10), 0.780546, 1e-6, "P_10")
    CHECK_CLOSE(aqm.zeno_survival(100), 0.975627, 1e-6, "P_100")
    CHECK_CLOSE(1 - math.pi**2 / 400, 0.97533, 1e-5, "1 - pi^2/400")
    CHECK(aqm.zeno_survival(1) < 1e-30, "P_1 = 0")


def example_10_27():
    example("10.27", "Zeno from strong dephasing")
    omega = 1.0
    print("Omega = 1, L = sqrt(gamma_phi/2) sigma_z (coherence decay gamma_phi):")
    print("  gamma_phi   slowest rate of L   (g - sqrt(g^2 - 4 Omega^2))/2   Omega^2/gamma_phi")
    for g in (5.0, 20.0, 50.0, 200.0):
        h, j = aqm.driven_two_level_ops(omega, 0.0, 0.0, gamma_phi=g)
        ev = np.sort(-np.linalg.eigvals(aqm.lindblad_superoperator(h, j)).real)
        slow = ev[1]
        closed = (g - math.sqrt(g * g - 4 * omega**2)) / 2
        print(f"  {g:7.1f}     {slow:.6f}            {closed:.6f}                    {omega ** 2 / g:.6f}")
        CHECK_CLOSE(slow, closed, 1e-10, "slow eigenvalue closed form")
        CHECK(abs(ev[0]) < 1e-12, "a zero eigenvalue (the steady state)")
    # population transfer at gamma_phi = 50 over t = 10: w = rho00 - rho11 decays at the slow rate
    g = 50.0
    rho = aqm.lindblad_evolve(GROUND, 0.5 * SX, [math.sqrt(g / 2) * SZ], [10.0])[0]
    print(f"gamma_phi = 50, t = 10: rho_11 = {rho[1, 1].real:.6f}  (without dephasing sin^2(5) = {math.sin(5) ** 2:.6f})")
    lam1 = (g - math.sqrt(g * g - 4)) / 2
    lam2 = (g + math.sqrt(g * g - 4)) / 2
    # w(t) for w' = -Omega v ... exact solution of the 2x2 (v, w) system with w(0)=1, v(0)=0
    w = (lam2 * math.exp(-lam1 * 10) - lam1 * math.exp(-lam2 * 10)) / (lam2 - lam1)
    CHECK_CLOSE(rho[1, 1].real, (1 - w) / 2, 1e-10, "rho_11 from the two-mode solution")


def exercise_answers():
    print("\n--- Exercise answers")
    # Ex 10.1 depolarizing Kraus operators
    p = 0.4
    ks = [math.sqrt(1 - 3 * p / 4) * I2] + [math.sqrt(p / 4) * s for s in (SX, SY, SZ)]
    CHECK(np.allclose(sum(aqm.dagger(k) @ k for k in ks), I2), "ex depolarizing completeness")
    r = np.array([0.3, -0.5, 0.6])
    CHECK(np.allclose(aqm.bloch_vector(aqm.apply_kraus(aqm.density_from_bloch(r), ks)), (1 - p) * r),
          "ex depolarizing r -> (1-p) r")
    print(f"  depolarizing p = 0.4: r -> {1 - p:.1f} r")
    # Ex 10.2 phase damping on |+> for set A with q: coherence 1 - 2q, q = 0.5 kills it
    out = aqm.apply_kraus(PLUS, [math.sqrt(0.5) * I2, math.sqrt(0.5) * SZ])
    CHECK(abs(out[0, 1]) < 1e-15, "ex q = 1/2 fully dephases")
    # Ex 10.4 universal NOT / lambda-depolarizing Choi eigenvalues
    for lam in (-1.0, -1 / 3, 0.5):
        ch = lambda rr, lam=lam: lam * rr + (1 - lam) * np.trace(rr) * I2 / 2
        ev = np.sort(np.linalg.eigvalsh(aqm.choi_matrix(ch, 2)))
        CHECK(np.allclose(ev, sorted([(1 + 3 * lam) / 2] + [(1 - lam) / 2] * 3), atol=1e-14),
              "ex lambda-depolarizing Choi eigenvalues, lambda = %g", lam)
    print("  lambda = -1: Choi eigenvalues -1, 1, 1, 1; CP iff -1/3 <= lambda <= 1")
    # Ex 10.5 Choi partial trace over output = I
    ks_ad = aqm.kraus_amplitude_damping(0.3)
    j = aqm.choi_matrix(lambda rr: aqm.apply_kraus(rr, ks_ad), 2)
    CHECK(np.allclose(aqm.partial_trace(j, [2, 2], [0]), I2), "ex Tr_out J = I")
    CHECK(np.allclose(aqm.partial_trace(j, [2, 2], [1]), np.diag([1.3, 0.7])), "ex Tr_in J = Phi(I)")
    print("  Tr_out J = I;  Tr_in J = Phi(I) = diag(1.3, 0.7)")
    # Ex 10.7 shift invariance: L -> L + c, H -> H - (i/2) gamma (c* L - c L^+)
    rng = np.random.default_rng(1007)
    lop = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    a = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    h = (a + aqm.dagger(a)) / 2
    c = 0.7 - 0.4j
    g = 0.8
    h2 = h - 0.5j * g * (np.conj(c) * lop - c * aqm.dagger(lop))
    s1 = aqm.lindblad_superoperator(h, [lop], [g])
    s2 = aqm.lindblad_superoperator(h2, [lop + c * np.eye(3)], [g])
    CHECK(np.allclose(h2, aqm.dagger(h2)), "ex shifted H Hermitian")
    CHECK(np.abs(s1 - s2).max() < 1e-12, "ex generator invariant under L -> L + c")
    print("  L -> L + c with H -> H - (i gamma/2)(c* L - c L^+): same generator")
    # Ex 10.9 survival of hydrogen 2p after 1 ns
    gam = aqm.spontaneous_emission_rate(0.375 * aqm.HARTREE_EV * aqm.EV / aqm.HBAR,
                                        abs(aqm.radial_dipole_integral(1, 0, 2, 1)) / math.sqrt(3) * aqm.A0)
    surv = math.exp(-gam * 1e-9)
    print(f"  hydrogen 2p still excited after 1 ns: {surv:.4f}")
    CHECK_CLOSE(surv, math.exp(-1 / 1.5953), 2e-4, "ex 2p survival after 1 ns")
    CHECK_CLOSE(surv, 0.5343, 0.00005, "ex 0.5343")
    # Ex 10.10 superoperator size for the cavity
    CHECK(aqm.lindblad_superoperator(ZC, [A_OP]).shape == (576, 576), "ex 576 x 576")
    print("  cavity, n_max = 24: superoperator 576 x 576")
    CHECK(576**2 * 16 == 5308416, "ex 5.3 MB")
    CHECK_CLOSE((100**2) ** 2 * 16 / 1e9, 1.6, 1e-12, "ex n_max = 100: 1.6 GB")
    # Ex 10.11 RK4 at gamma dt = 2.5 still positive, 3 not: see Example 10.12; root
    rk = lambda x: 1 - x + x**2 / 2 - x**3 / 6 + x**4 / 24
    CHECK(rk(2.5) < 1 and rk(3.0) > 1, "ex RK4 2.5 ok, 3 not")
    CHECK(all(rk(x) > 0 for x in np.linspace(0, 10, 1001)), "ex RK4 quartic positive")
    print(f"  RK4 factor at gamma dt = 2.5: {rk(2.5):.6f}")
    CHECK_CLOSE(rk(2.5), 0.6484375, 1e-12, "ex 2.5 -> 0.6484375")
    # Ex 10.13 negative rate from a mixed start z0 = 0.5: eigenvalue hits 0 at t = ln 2 / 2
    t0 = math.log(2) / 2
    bad = aqm.lindblad_evolve(aqm.density_from_bloch([0, 0, 0.5]), Z2, [SX], [t0], rates=[-1.0])[0]
    CHECK_CLOSE(np.linalg.eigvalsh(bad)[0], 0.0, 1e-12, "ex mixed start hits 0 at ln2/2")
    print(f"  rate -1 from r_z = 0.5: eigenvalue reaches 0 at t = ln 2 / 2 = {t0:.6f}")
    # Ex 10.14 Pauli generator: Bloch rates triangle  <=>  gamma_i >= 0
    for gs in ((0.3, 1, 1), (-0.3, 1, 1), (0.0, 1, 2)):
        gx, gy, gz = gs
        R = [2 * (gy + gz), 2 * (gx + gz), 2 * (gx + gy)]
        tri = all(R[i] <= R[(i + 1) % 3] + R[(i + 2) % 3] + 1e-15 for i in range(3))
        cp = np.linalg.eigvalsh(aqm.choi_matrix(
            lambda rr: apply_super(linalg.expm(pauli_generator(gx, gy, gz) * 0.05), rr), 2)).min() > -1e-14
        CHECK(tri == (min(gs) >= 0) == cp, "ex triangle <=> rates >= 0 <=> CP for %s", gs)
    # Ex 10.15 T_phi for T1 = 100 us, T2 = 150 us
    gphi = 1 / 150 - 1 / 200
    print(f"  T1 = 100 us, T2 = 150 us: gamma_phi = {gphi:.6f} /us, T_phi = {1 / gphi:.1f} us")
    CHECK_CLOSE(1 / gphi, 600.0, 1e-9, "ex T_phi = 600 us")
    # Ex 10.16 thermal population of a 5 GHz qubit at 50 mK
    x = aqm.H_PLANCK * 5e9 / (aqm.K_B * 0.05)
    nb = 1 / math.expm1(x)
    print(f"  5 GHz at 50 mK: hbar omega/kT = {x:.4f}, nbar = {nb:.5f}, rho_11 = {nb / (2 * nb + 1):.5f}")
    CHECK_CLOSE(x, 4.7992, 0.0001, "ex h f / k T = 4.799")
    CHECK_CLOSE(nb, 0.00830, 0.000005, "ex nbar 0.00830")
    CHECK_CLOSE(nb / (2 * nb + 1), 0.00817, 0.000005, "ex rho_11 = 0.00817")
    CHECK_CLOSE(nb / (2 * nb + 1), math.exp(-x) / (1 + math.exp(-x)), 1e-12, "ex Boltzmann")
    # Ex 10.17 Bloch equations for T1/T2 relaxation from |+>: x = e^{-t/T2}, z = 1 - e^{-t/T1}
    jumps = [SM, math.sqrt(0.15) * SZ]
    rr = aqm.lindblad_evolve(PLUS, Z2, jumps, [0.7])[0]
    bv = aqm.bloch_vector(rr)
    CHECK_CLOSE(bv[0], math.exp(-0.7 / 1.25), 1e-12, "ex x = e^{-t/T2}")
    CHECK_CLOSE(bv[2], 1 - math.exp(-0.7), 1e-12, "ex z = 1 - e^{-t/T1}")
    # Ex 10.18 weak drive Lorentzian
    for de in (0.0, 0.5, 2.0):
        h, jj = aqm.driven_two_level_ops(0.1, de, 1.0)
        lor = 0.1**2 / (1 + 4 * de**2)
        CHECK(abs(aqm.lindblad_steady_state(h, jj)[1, 1].real / lor - 1) < 0.021,
              "ex weak drive Lorentzian within 2%% at Delta = %g", de)
    CHECK_CLOSE(0.0025 / 0.255, 0.009804, 1e-6, "ex exact 0.009804")
    # Ex 10.19 scattering rate Gamma rho_11 -> Gamma/2; coherence at Omega = Gamma, Delta = 0
    h, jj = aqm.driven_two_level_ops(1.0, 0.0, 1.0)
    ss = aqm.lindblad_steady_state(h, jj)
    print(f"  Omega = Gamma, Delta = 0: rho_01 = {fmt(ss[0, 1].real)} + {fmt(ss[0, 1].imag)} i")
    CHECK_CLOSE(ss[0, 1].real, 0.0, 1e-12, "ex Re rho01 = 0 on resonance")
    CHECK_CLOSE(abs(ss[0, 1].imag), 1 / 3, 1e-12, "ex |Im rho01| = 1/3")
    CHECK_CLOSE(abs(ss[0, 1]) ** 2, 1 / 9, 1e-12, "ex |rho01|^2 = 1/9 < rho00 rho11 = 2/9")
    # Ex 10.20 with dephasing: rho_11 = R/(Gamma + 2R), R = Omega^2 G2 / (2 (Delta^2 + G2^2))
    for om, de, gp in ((1.0, 0.0, 0.5), (2.0, 1.0, 1.0), (0.5, -0.7, 2.0)):
        h, jj = aqm.driven_two_level_ops(om, de, 1.0, gamma_phi=gp)
        g2 = 0.5 + gp
        rate = om**2 * g2 / (2 * (de**2 + g2**2))
        CHECK_CLOSE(aqm.lindblad_steady_state(h, jj)[1, 1].real, rate / (1 + 2 * rate), 1e-12,
                    "ex rho_11 with dephasing")
    h, jj = aqm.driven_two_level_ops(1.0, 0.0, 1.0, gamma_phi=0.5)
    v = aqm.lindblad_steady_state(h, jj)[1, 1].real
    print(f"  Omega = Gamma, Delta = 0, gamma_phi = Gamma/2: rho_11 = {v:.6f}")
    CHECK_CLOSE(v, 0.25, 1e-12, "ex rho_11 = 1/4")
    # Ex 10.21 cavity: |alpha|^2 = 10, 1/gamma = 160 us -> decoherence time 8 us
    CHECK_CLOSE(160 / (2 * 10), 8.0, 1e-15, "ex 8 us")
    # Ex 10.23 photons for c = 1% with 99% energy kept
    n_need = math.log(100) / (2 * 0.01)
    print(f"  coherence 1% while 99% of the energy remains: |alpha|^2 = {n_need:.2f}")
    CHECK_CLOSE(n_need, 230.26, 0.005, "ex |alpha|^2 = 230.26")
    CHECK_CLOSE(math.exp(-2 * n_need * 0.01), 0.01, 1e-12, "ex check")
    # Ex 10.24 general angle theta: P ~ 1 - theta^2/(4N)
    s = aqm.zeno_survival(200, total_angle=math.pi / 2)
    CHECK_CLOSE(s, math.cos(math.pi / 800) ** 400, 1e-12, "ex theta = pi/2, N = 200")
    CHECK_CLOSE(1 - s, (math.pi / 2) ** 2 / 800, 2e-5, "ex 1 - theta^2/(4N)")
    print(f"  theta = pi/2, N = 200: P = {s:.6f}, 1 - theta^2/(4N) = {1 - (math.pi / 2) ** 2 / 800:.6f}")
    # Ex 10.26 fastest decay of the slow mode at gamma_phi = 2 Omega
    def slow(gp):
        ev = np.sort(-np.linalg.eigvals(aqm.lindblad_superoperator(0.5 * SX, [math.sqrt(gp / 2) * SZ])).real)
        return ev[1]
    res = optimize.minimize_scalar(lambda gp: -slow(gp), bounds=(0.5, 6), method="bounded",
                                   options={"xatol": 1e-9})
    print(f"  slowest rate is largest at gamma_phi = {res.x:.4f} Omega, where it equals {slow(res.x):.4f} Omega")
    CHECK_CLOSE(res.x, 2.0, 1e-3, "ex gamma_phi = 2 Omega")
    CHECK_CLOSE(slow(2.0), 1.0, 1e-6, "ex rate Omega at critical damping")


def main():
    for f in (example_10_1, example_10_2, example_10_3, example_10_4, example_10_5, example_10_6,
              example_10_7, example_10_8, example_10_9, example_10_10, example_10_11, example_10_12,
              example_10_13, example_10_14, example_10_15, example_10_16, example_10_17, example_10_18,
              example_10_19, example_10_20, example_10_21, example_10_22, example_10_23, example_10_24,
              example_10_25, example_10_26, example_10_27):
        f()
    exercise_answers()
    return book_finish(10)


if __name__ == "__main__":
    sys.exit(main())
