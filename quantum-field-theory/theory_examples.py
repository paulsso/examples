#!/usr/bin/env python3
# ============================================================================
#  theory_examples.py — the worked examples of THEORY.md, self-checking
# ============================================================================
#
#  Every number quoted in THEORY.md is printed by this program, and every
#  example asserts its results against independent values (a closed form, a
#  second method, or a known constant); the process exits nonzero on any
#  failure. A few exercise answers that are plain arithmetic on an already
#  checked result are printed but not counted as checks. The course's functions come from qft.py, the
#  module the notebooks use, so the notebooks compute what is checked here.
#
#  Run: make theory      (Python 3.10+, NumPy, SciPy; no Jupyter needed)
# ============================================================================

from __future__ import annotations

import math
import sys

import numpy as np

import qft as course

PASSED = 0
TOTAL = 0


def check(label: str, ok: bool) -> None:
    global PASSED, TOTAL
    TOTAL += 1
    PASSED += bool(ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {label}")


def check_close(label: str, got: float, want: float, tol: float) -> None:
    check(f"{label}: got {got:.10g}, expected {want:.10g} (tol {tol:.2g})", abs(got - want) <= tol)


def exercise_answers() -> None:
    print("  --- exercise answers")


def chapter_1():
    from scipy import constants as sc, special

    # --- natural units -------------------------------------------------------
    hbarc = course.HBARC_MEV_FM
    lam_e = float(course.compton_wavelength_fm(course.M_E_MEV))
    print(f"  hbar c = {hbarc:.8g} MeV fm;  electron hbar/(m_e c) = {lam_e:.8g} fm;"
          f"  1 GeV^-2 = {course.GEV_INV2_MB:.8g} mb")
    check_close("hbar c vs CODATA table entry (MeV fm)", hbarc,
                sc.physical_constants["reduced Planck constant times c in MeV fm"][0], 1e-9)
    check_close("reduced Compton wavelength vs CODATA (fm)", lam_e,
                sc.physical_constants["reduced Compton wavelength"][0] * 1e15, 1e-6)
    check_close("(hbar c)^2 in GeV^2 mb vs 0.3893793721", course.GEV_INV2_MB, 0.3893793721, 1e-9)

    # --- boosts and rapidity -------------------------------------------------
    eta1, eta2 = np.arctanh(0.6), np.arctanh(0.8)
    b12 = course.boost_matrix(eta1) @ course.boost_matrix(eta2)
    v = b12[0, 1] / b12[0, 0]                          # velocity of the composed boost
    print(f"  rapidities: atanh(0.6) = {eta1:.8f} = ln 2, atanh(0.8) = {eta2:.8f} = ln 3")
    print(f"  B(0.6) B(0.8) along x: v = {v:.8f} = (0.6 + 0.8)/(1 + 0.48) = 35/37")
    check_close("atanh(0.6) = ln 2", eta1, math.log(2), 1e-14)
    check_close("atanh(0.8) = ln 3", eta2, math.log(3), 1e-14)
    check("B(eta1) B(eta2) = B(eta1 + eta2) to 1e-13",
          np.max(np.abs(b12 - course.boost_matrix(math.log(6)))) < 1e-13)
    check_close("composed velocity = 35/37", v, 35 / 37, 1e-14)
    check_close("velocity_addition(0.6, 0.8) = tanh(ln 6)", course.velocity_addition(0.6, 0.8),
                math.tanh(math.log(6)), 1e-14)

    # --- invariance of the interval under a random Lorentz transformation ----
    rng = np.random.default_rng(1)
    lam = np.eye(4)
    for _ in range(3):
        lam = course.rotation_matrix(rng.uniform(0, 2 * np.pi), rng.normal(size=3)) @ lam
        lam = course.boost_matrix(rng.uniform(-2, 2), rng.normal(size=3)) @ lam
    x = np.array([1.0, 2.0, -0.5, 0.3])                # a spacelike event
    xp = lam @ x
    print(f"  random Lorentz transformation (3 boosts, 3 rotations): x = {x.tolist()}")
    print(f"    x'^0 = {xp[0]:.6f}, but x.x = {course.minkowski_dot(x, x):.8f} -> "
          f"x'.x' = {course.minkowski_dot(xp, xp):.8f}")
    check("Lambda^T g Lambda = g to 1e-12", course.is_lorentz(lam, 1e-12))
    check_close("interval invariant", course.minkowski_dot(xp, xp), course.minkowski_dot(x, x), 1e-11)

    # --- the amplitude of e^{-i t sqrt(p^2 + m^2)} outside the light cone ----
    m, t = 1.0, 1.0
    print("  U(t, r) = <x|exp(-i t sqrt(p^2 + m^2))|0>, m = 1, t = 1 (outside the light cone):")
    print("      r   numeric, eps -> 0   closed form i m^2 t K2(ms)/(2 pi^2 s^2)   e^{-m s}")
    for r in (2.0, 5.0, 10.0):
        u = [course.sqrt_hamiltonian_amplitude_numeric(t, r, m, e) for e in (0.02, 0.01, 0.005)]
        u0 = (u[0] - 6 * u[1] + 8 * u[2]) / 3           # quadratic extrapolation to eps = 0
        exact = complex(course.sqrt_hamiltonian_amplitude(t, r, m))
        s = math.sqrt(r * r - t * t)
        print(f"  {r:5.1f}    {u0.imag:.4e} i          {exact.imag:.4e} i "
              f"                       {math.exp(-m * s):.4e}")
        check(f"r = {r:g}: extrapolated numeric U = closed form to 1e-5 (relative)",
              abs(u0 - exact) < 1e-5 * abs(exact))
    reg = course.sqrt_hamiltonian_amplitude_numeric(t, 2.0, m, 0.3)
    check("regulated U(1 - 0.3i, 2): numeric = closed form at complex time to 1e-12",
          abs(reg - complex(course.sqrt_hamiltonian_amplitude(t - 0.3j, 2.0, m))) < 1e-12)

    exercise_answers()
    r_pi = float(course.compton_wavelength_fm(139.57039))
    print(f"  1. pion Compton wavelength (Yukawa range) = {r_pi:.4f} fm")
    check_close("1. hbar/(m_pi c) = 197.327/139.570 fm", r_pi, 1.41382, 2e-5)
    b, rot, angle = course.boost_rotation_decomposition(
        course.boost_matrix(np.arctanh(0.8), (0, 1, 0)) @ course.boost_matrix(np.arctanh(0.6), (1, 0, 0)))
    g1, g2 = 1.25, 5 / 3
    print(f"  2. Thomas-Wigner rotation of B_y(0.8) B_x(0.6): {math.degrees(angle):.2f} deg")
    check_close("2. cos(theta) = (g1 + g2)/(1 + g1 g2) = 35/37", math.cos(angle),
                (g1 + g2) / (1 + g1 * g2), 1e-12)
    check("2. the leftover rotation is a rotation (R^T R = 1, det 1)",
          np.allclose(rot[1:, 1:].T @ rot[1:, 1:], np.eye(3)) and abs(np.linalg.det(rot) - 1) < 1e-12)
    sigma_ub = 1.0 / 10.0**2 * course.GEV_INV2_MB * 1e3
    print(f"  3. sigma ~ 1/s at sqrt(s) = 10 GeV: {sigma_ub:.4f} microbarn")
    check_close("3. 0.01 GeV^-2 in microbarn", sigma_ub, 3.893794, 1e-5)
    dp = hbarc / 2.0
    print(f"  4. localizing to 1 fm: dp >= hbar c/(2 fm) = {dp:.2f} MeV = {dp / course.M_E_MEV:.0f} m_e c")
    check_close("4. 197.327/2 MeV", dp, 98.663490, 1e-5)

def chapter_2():
    # --- the chain of masses and springs is a lattice Klein-Gordon field ------
    length, m = 10.0, 1.0
    k3 = 6 * np.pi / length                            # the j = 3 mode of the ring
    w_cont = math.sqrt(k3**2 + m**2)
    print(f"  ring of length L = {length:g}, m = 1; mode k = 6 pi/L, continuum omega = sqrt(k^2 + m^2) = {w_cont:.6f}")
    print("      N      a    omega_3 (eigenvalue of K)   omega_3/omega - 1   -k^4 a^2/(24 omega^2)")
    errs = []
    for n in (20, 40, 80):
        a = length / n
        w = np.sqrt(np.linalg.eigvalsh(course.lattice_kg_stiffness(n, a, m)))
        ks = 2 * np.pi * np.fft.fftfreq(n, d=a)
        check(f"N = {n}: all {n} eigenfrequencies = sqrt(m^2 + (2/a)^2 sin^2(ka/2)) to 1e-10",
              np.max(np.abs(w - np.sort(course.lattice_kg_dispersion(ks, a, m)))) < 1e-10)
        w3 = w[5]                                      # sorted: k = 0, ±1, ±2, ±3, ...
        rel = w3 / w_cont - 1
        lead = -k3**4 * a**2 / (24 * w_cont**2)
        errs.append(rel)
        print(f"  {n:5d}  {a:5.3f}        {w3:.8f}              {rel:+.5e}          {lead:+.5e}")
        check_close(f"N = {n}: omega_3 vs closed form", w3,
                    math.sqrt(m**2 + (2 / a * math.sin(k3 * a / 2)) ** 2), 1e-10)
    print(f"  error ratios N=20/40: {errs[0] / errs[1]:.4f}, N=40/80: {errs[1] / errs[2]:.4f} (a^2 -> 4)")
    check_close("N = 80: error / leading term -k^4 a^2/(24 omega^2)", errs[2] /
                (-k3**4 * (length / 80) ** 2 / (24 * w_cont**2)), 1.0, 2e-3)
    check_close("error ratio N=40/80 -> 4", errs[1] / errs[2], 4.0, 0.02)

    # --- Noether charges under a symplectic integrator ------------------------
    n, a, lam = 256, 0.1, 1.0
    x = a * (np.arange(n) - n // 2)
    k0 = 2.0
    w0 = math.sqrt(k0**2 + m**2)
    phi0 = np.exp(-x**2 / 2) * np.exp(1j * k0 * x)     # wave packet, positive frequency
    v0 = -1j * w0 * phi0
    q0 = course.lattice_field_charge(phi0, v0, a)
    print(f"  complex phi^4 lattice field: N = {n}, a = {a}, m = 1, lambda = {lam}, packet k0 = 2, t = 0..20")
    print(f"    Q(0) = {q0:.6f}  (2 omega0 sqrt(pi) = {2 * w0 * math.sqrt(math.pi):.6f})")
    check_close("Q(0) = 2 omega0 * integral |phi|^2 dx = 2 omega0 sqrt(pi)", q0, 2 * w0 * math.sqrt(math.pi), 1e-9)
    drift = []
    for dt in (0.02, 0.01):
        _, _, en, qs = course.leapfrog_field(phi0, v0, dt, int(round(20 / dt)), a, m, lam, record_every=1)
        drift.append(np.max(np.abs(en - en[0])) / en[0])
        print(f"    dt = {dt}: E(0) = {en[0]:.6f}, max |E(t) - E(0)|/E(0) = {drift[-1]:.4e}")
        check(f"dt = {dt}: charge conserved to 1e-13 (relative)", np.max(np.abs(qs - qs[0])) < 1e-13 * abs(q0))
    print(f"    energy-error ratio dt = 0.02 vs 0.01: {drift[0] / drift[1]:.3f} (second order -> 4)")
    check_close("energy error is O(dt^2): ratio", drift[0] / drift[1], 4.0, 0.05)
    check("energy error bounded: below 2e-4 at dt = 0.02", drift[0] < 2e-4)

    # linear case: leapfrog is exact for the dispersion cos(theta) = 1 - dt^2 omega^2/2
    dt, steps = 0.02, 1000
    phi_n, _ = course.leapfrog_field(phi0, v0, dt, steps, a, m, 0.0)
    ks = 2 * np.pi * np.fft.fftfreq(n, d=a)
    wk = course.lattice_kg_dispersion(ks, a, m)
    th = np.arccos(1 - dt**2 * wk**2 / 2)
    p0, q0k = np.fft.fft(phi0), np.fft.fft(v0)
    pred = np.fft.ifft(p0 * np.cos(steps * th) + dt * q0k * np.sin(steps * th) / np.sin(th))
    exact = np.fft.ifft(p0 * np.cos(wk * steps * dt) + q0k * np.sin(wk * steps * dt) / wk)
    print(f"    lambda = 0, t = 20: max |phi - exact| = {np.max(np.abs(phi_n - exact)):.2e} (phase error)")
    check("lambda = 0: leapfrog = modes with cos(theta) = 1 - dt^2 omega^2/2, to 1e-10",
          np.max(np.abs(phi_n - pred)) < 1e-10)
    check_close("lambda = 0: that phase error, from the two closed forms", np.max(np.abs(phi_n - exact)),
                np.max(np.abs(pred - exact)), 1e-9)

    # --- the canonical vs the Belinfante tensor of the Maxwell field ----------
    da = course.em_gradient_for_fields([1, 0, 0], [0, 1, 0])
    tc, tb = course.em_canonical_stress_tensor(da), course.em_belinfante_stress_tensor(da)
    print("  Maxwell field, uniform E = x, B = y (A0 = -E.x, A = B x x/2):")
    print(f"    canonical : T00 = {tc[0, 0]:+.3f}, T03 = {tc[0, 3]:+.3f}, T30 = {tc[3, 0]:+.3f},"
          f" max|T - T^T| = {np.max(np.abs(tc - tc.T)):.3f}")
    print(f"    Belinfante: T00 = {tb[0, 0]:+.3f}, T03 = {tb[0, 3]:+.3f}, T30 = {tb[3, 0]:+.3f},"
          f" max|T - T^T| = {np.max(np.abs(tb - tb.T)):.3f}, trace = {np.trace(course.METRIC @ tb):+.3f}")
    check_close("Belinfante T00 = (E^2 + B^2)/2", tb[0, 0], 1.0, 1e-14)
    check_close("Belinfante T03 = (E x B)_z", tb[0, 3], 1.0, 1e-14)
    check_close("canonical T03 - T30 (asymmetry)", tc[0, 3] - tc[3, 0], 0.5, 1e-14)
    gauge = np.zeros((4, 4))
    gauge[0, 1] = gauge[1, 0] = 0.7                    # d_mu d_nu Lambda for Lambda = 0.7 t x
    check("gauge change A -> A + dLambda moves T_canonical", np.max(np.abs(
        course.em_canonical_stress_tensor(da + gauge) - tc)) > 0.5)
    check("... and leaves T_Belinfante unchanged (to 1e-14)", np.max(np.abs(
        course.em_belinfante_stress_tensor(da + gauge) - tb)) < 1e-14)
    rng = np.random.default_rng(2)
    da = rng.normal(size=(4, 4))
    f_up = course.METRIC @ course.em_field_strength(da) @ course.METRIC
    e_vec = -f_up[0, 1:]
    b_vec = -np.array([f_up[2, 3], f_up[3, 1], f_up[1, 2]])
    tb = course.em_belinfante_stress_tensor(da)
    check("random gradient: T00 = (E^2+B^2)/2, T0i = (E x B)_i, traceless, symmetric (1e-13)",
          abs(tb[0, 0] - 0.5 * (e_vec @ e_vec + b_vec @ b_vec)) < 1e-13
          and np.max(np.abs(tb[0, 1:] - np.cross(e_vec, b_vec))) < 1e-13
          and abs(np.trace(course.METRIC @ tb)) < 1e-13 and np.max(np.abs(tb - tb.T)) < 1e-13)

    exercise_answers()
    w_max = math.sqrt(1 + 4 / 0.1**2)
    print(f"  1. a = 0.1, m = 1: omega_max = {w_max:.4f}, leapfrog stable for dt < 2/omega_max = {2 / w_max:.5f}")
    check_close("1. omega_max = sqrt(m^2 + 4/a^2) = sqrt(401)", w_max, math.sqrt(401), 1e-12)
    check("1. leapfrog at dt = 0.0995 stays bounded, at dt = 0.1005 blows up (lambda = 0)",
          _ch02_max_amplitude(0.0995) < 10 and _ch02_max_amplitude(0.1005) > 1e3)


def _ch02_max_amplitude(dt):
    """Largest |phi| after 400 leapfrog steps from a single-site kick (a = 0.1, m = 1)."""
    phi = np.zeros(64, dtype=complex)
    phi[32] = 1.0
    out, _ = course.leapfrog_field(phi, np.zeros(64, dtype=complex), dt, 400, 0.1, 1.0, 0.0)
    return float(np.max(np.abs(out)))

def chapter_3():
    import itertools
    from scipy import special

    # --- Fock space of a small chain: spectrum = E0 + sum n_k omega_k --------
    kmat = course.lattice_kg_stiffness(3, 1.0, 0.0, periodic=False)
    omegas = np.sqrt(np.linalg.eigvalsh(kmat))
    levels = np.linalg.eigvalsh(course.chain_fock_hamiltonian(kmat, 12))[:6]
    e0 = 0.5 * omegas.sum()
    fock = sorted(e0 + np.dot(nk, omegas) for nk in itertools.product(range(4), repeat=3))[:6]
    print("  3 coupled oscillators (massless chain, a = 1, fixed ends): normal modes "
          + ", ".join(f"{w:.6f}" for w in omegas))
    print("  exact diagonalization, site Fock basis truncated at 12 levels (dimension 1728):")
    print("    E = " + " ".join(f"{e:.6f}" for e in levels))
    print("    E0 + sum_k n_k omega_k = " + " ".join(f"{e:.6f}" for e in fock))
    check_close("ground state = (1/2) sum omega_k = (sqrt(2 - sqrt2) + sqrt2 + sqrt(2 + sqrt2))/2",
                levels[0], (math.sqrt(2 - math.sqrt(2)) + math.sqrt(2) + math.sqrt(2 + math.sqrt(2))) / 2, 1e-6)
    check("six lowest levels = E0 + n.omega (0, w1, w2, 2w1, w3, w1 + w2) to 1e-5",
          np.max(np.abs(levels - np.array(fock))) < 1e-5)

    # --- zero-point energy of the lattice chain and its Casimir term ---------
    print("  massless chain, a = 1, fixed ends, L = (N + 1)a: E0 = sum of omega_k/2")
    print("      N      L       E0            E0 - 2L/(pi a^2) + 1/(2a)    (that) x L")
    for n in (10, 40, 160):
        length = n + 1.0
        e_lat = course.casimir_lattice_energy(n)
        cas = e_lat - 2 * length / math.pi + 0.5
        print(f"  {n:5d}  {length:5.0f}   {e_lat:12.7f}       {cas:+.7e}             {cas * length:+.7f}")
        check_close(f"N = {n}: eigenvalue sum vs (1/(2a))[cot(pi a/(4L)) - 1]", e_lat,
                    course.casimir_lattice_closed_form(n), 1e-9)
    check_close("N = 160: L x (finite part) vs -pi/24 - pi^3/(5760 L^2)", cas * length,
                -math.pi / 24 - math.pi**3 / (5760 * length**2), 1e-10)

    # --- exponential cutoff and zeta function --------------------------------
    print("  exponential cutoff, L = 1: E(eps) = (1/2) sum (n pi/L) e^{-eps n pi/L}")
    print("      eps        E(eps)          E - L/(2 pi eps^2)")
    for eps in (0.1, 0.01, 0.001):
        e_cut = course.casimir_cutoff_energy(1.0, eps)
        fin = course.casimir_cutoff_finite_part(1.0, eps)
        print(f"    {eps:6.3f}  {e_cut:14.6f}     {fin:+.8f}")
        tt = eps * math.pi
        check_close(f"eps = {eps}: sum vs (pi/2) e^t/(e^t - 1)^2", e_cut,
                    0.5 * math.pi * math.exp(tt) / math.expm1(tt) ** 2, 1e-9 * e_cut)
        check_close(f"eps = {eps}: finite part vs -pi/24 + (pi/2)(t^2/240 - t^4/6048), t = pi eps", fin,
                    -math.pi / 24 + 0.5 * math.pi * (tt**2 / 240 - tt**4 / 6048), 1e-8)
    z = float(special.zeta(-1.0))
    print(f"  -pi/24 = {-math.pi / 24:.6f};  zeta(-1) = {z:.8f}, so (pi/(2L)) zeta(-1) = -pi/(24L)")
    check_close("zeta(-1) = -B_2/2 = -1/12", z, -float(special.bernoulli(2)[2]) / 2, 1e-14)

    exercise_answers()
    n = 160
    e_ring = course.chain_zero_point_energy(course.lattice_kg_stiffness(n, 1.0, 0.0))
    c_ring = (e_ring - 2 * n / math.pi) * n
    print(f"  1. periodic ring N = L = 160: L (E0 - 2L/pi) = {c_ring:.6f}  (-pi/6 = {-math.pi / 6:.6f})")
    check_close("1. ring eigenvalue sum = cot(pi/(2N))", e_ring, 1 / math.tan(math.pi / (2 * n)), 1e-9)
    check_close("1. ring Casimir coefficient vs -pi/6 - pi^3/(360 N^2)", c_ring,
                -math.pi / 6 - math.pi**3 / (360 * n**2), 1e-9)
    z3 = float(special.zeta(-3.0))
    print(f"  2. zeta(-3) = {z3:.8f} = 1/120")
    check_close("2. zeta(-3) = -B_4/4 = 1/120", z3, 1 / 120, 1e-14)
    e_um = -math.pi * course.HBARC_MEV_FM * 1e6 / (24 * 1e9)
    print(f"  3. -pi hbar c/(24 L) at L = 1 micron = {e_um:.6f} eV (k_B T at 300 K = "
          f"{course.K_B * 300 / course.EV:.6f} eV)")
    check_close("3. -pi x 0.1973270 eV um / 24", e_um, -math.pi * 0.19732698 / 24, 1e-8)

def chapter_4():
    from scipy import special

    m = 1.0
    # --- equal-time correlator by numerical k-integration --------------------
    print("  equal-time correlator D(r) = <0|phi(t, x) phi(t, 0)|0>, m = 1:")
    print("      r    numeric k-integral   m K1(mr)/(4 pi^2 r)   massless 1/(4 pi^2 r^2)")
    for r in (0.1, 0.5, 1.0, 2.0, 4.0):
        num = course.wightman_equal_time_numeric(r, m)
        exact = m * special.k1(m * r) / (4 * np.pi**2 * r)
        print(f"    {r:4.1f}      {num:.6e}         {exact:.6e}          {1 / (4 * np.pi**2 * r * r):.6e}")
        check(f"r = {r:g}: k-integral = m K1(mr)/(4 pi^2 r) to 1e-8 (relative)", abs(num - exact) < 1e-8 * exact)
    check_close("wightman_function(0, 1, 1) = K1(1)/(4 pi^2)", float(course.wightman_function(0.0, 1.0, m).real),
                special.k1(1.0) / (4 * np.pi**2), 1e-15)

    # --- the commutator vanishes outside the light cone; D does not ----------
    print("  commutator C = <0|[phi(t, x), phi(0)]|0> = D(t - i eps, r) - D(-t - i eps, r), m = 1,")
    print("  by k-integration with e^{-eps E}:")
    print("    (t, r)      eps = 0.3      eps = 0.1      eps = 0.03     eps -> 0")
    for t, r in ((1.0, 2.0), (2.0, 1.0)):
        row = []
        for eps in (0.3, 0.1, 0.03):
            num = course.pauli_jordan_numeric(t, r, m, eps)
            cf = complex(course.wightman_function(t - 1j * eps, r, m) - course.wightman_function(-t - 1j * eps, r, m))
            check(f"({t:g}, {r:g}), eps = {eps}: k-integral = D(t - ie) - D(-t - ie) to 1e-11", abs(num - cf) < 1e-11)
            row.append(num.imag)
        lim = complex(course.pauli_jordan(t, r, m))
        print(f"    ({t:g}, {r:g})   " + "".join(f"{v:+.5e}i " for v in row) + f"  {lim.imag:+.5e}i")
        cont = complex(course.wightman_function(t - 1e-10j, r, m) - course.wightman_function(-t - 1e-10j, r, m))
        check(f"({t:g}, {r:g}): eps -> 0 of the K1 form = the J1 form to 1e-8", abs(cont - lim) < 1e-8)
    sig = math.sqrt(3.0)
    check_close("(2, 1): i m J1(m sigma)/(4 pi sigma), sigma = sqrt 3", complex(course.pauli_jordan(2.0, 1.0, m)).imag,
                special.j1(sig) / (4 * np.pi * sig), 1e-14)
    d_space = complex(course.wightman_function(1.0, 2.0, m)).real
    print(f"  but at the spacelike point (1, 2): D = m K1(m sqrt 3)/(4 pi^2 sqrt 3) = {d_space:.6e} != 0")
    check_close("D(1, 2) = K1(sqrt 3)/(4 pi^2 sqrt 3)", d_space, special.k1(sig) / (4 * np.pi**2 * sig), 1e-15)

    # --- one mode: contours and the i eps prescription -----------------------
    print("  one mode, omega = 1, eps = 0.1: G(t) = int dk0/(2 pi) e^{-i k0 t} G~(k0) on the real k0 axis")
    print("    prescription     t     numeric                       closed form")
    for kind in ("feynman", "retarded", "advanced"):
        for t in (2.0, -2.0):
            num = course.mode_propagator_numeric(t, 1.0, 0.1, kind)
            cf = complex(course.mode_propagator(t, 1.0, 0.1, kind))
            nr, ni, cr, ci = (_ch04_clean(v) for v in (num.real, num.imag, cf.real, cf.imag))
            print(f"    {kind:10s}  {t:+5.1f}   {nr:+.7f} {ni:+.7f}i   {cr:+.7f} {ci:+.7f}i")
            check(f"{kind}, t = {t:+g}: numeric = closed form to 1e-9", abs(num - cf) < 1e-9)
    wp = np.sqrt(1.0 - 0.1j)
    check_close("Feynman, eps -> 0: G(2) -> e^{-2i}/2 (real part)",
                complex(course.mode_propagator(2.0, 1.0, 1e-12)).real, math.cos(2.0) / 2, 1e-11)
    print(f"  Feynman poles at k0 = +-omega', omega' = sqrt(omega^2 - i eps) = {wp.real:.7f} {wp.imag:+.7f}i")
    check_close("Im omega' = -sqrt((|1 - 0.1i| - 1)/2)", wp.imag, -math.sqrt((math.hypot(1, 0.1) - 1) / 2), 1e-15)

    exercise_answers()
    r = 0.01
    ratio = float(course.wightman_function(0.0, r, m).real) * 4 * np.pi**2 * r * r
    print(f"  1. D(0.01)/(massless 1/(4 pi^2 r^2)) = {ratio:.6f}")
    check_close("1. mr K1(mr) at mr = 0.01 = 1 + (x^2/2)(ln(x/2) + gamma - 1/2), x = 0.01", ratio,
                1 + 0.5 * r**2 * (math.log(r / 2) + np.euler_gamma - 0.5), 1e-8)
    r = 10.0
    asym = m / (4 * np.pi**2 * r) * math.sqrt(np.pi / (2 * m * r)) * math.exp(-m * r)
    ratio = float(course.wightman_function(0.0, r, m).real) / asym
    series, term = 1.0, 1.0
    for k in range(1, 6):                              # Hankel series of K1: prod (4 - (2j-1)^2)/(k! (8x)^k)
        term *= (4 - (2 * k - 1) ** 2) / (k * 8 * r)
        series += term
    print(f"  2. D(10) / leading asymptotic form = {ratio:.6f}  (Hankel series to 1/x^5: {series:.6f})")
    check_close("2. ratio vs the asymptotic series 1 + 3/(8x) - 15/(128x^2) + ..., x = 10", ratio, series, 1e-6)
    # 3. one oscillator: <0|x(t) x(0)|0> = e^{-i omega t}/(2 omega), from a grid Hamiltonian
    x, h = course.grid(600, 12.0)
    energies, states = course.eigenstates(course.fd_hamiltonian(0.5 * x**2, h), k=6, h=h)
    amp = (states[:, 0] * x * h) @ states                      # <0|x|n>
    corr = np.sum(amp**2 * np.exp(-1j * (energies - energies[0]) * 2.0))
    print(f"  3. grid oscillator: <0|x(2) x(0)|0> = {corr.real:+.5f} {corr.imag:+.5f}i;"
          f"  e^(-2i)/2 = {math.cos(2) / 2:+.5f} {-math.sin(2) / 2:+.5f}i")
    check("3. grid <0|x(t)x(0)|0> = e^{-i t}/2 at t = 2 to 1e-4", abs(corr - np.exp(-2j) / 2) < 1e-4)


def _ch04_clean(v):
    """Round values below the print precision to +0.0, so that no '-0.0000000' appears."""
    return 0.0 if abs(v) < 5e-8 else float(v)

def chapter_5():
    from fractions import Fraction

    from scipy import integrate

    def double_factorial(k):
        out = 1
        while k > 1:
            out *= k
            k -= 2
        return out

    def edges_text(d):
        return " ".join(f"{a}-{b}" for a, b in d["edges"])

    # --- series coefficients of the zero-dimensional theory
    print("zero-dimensional phi^4: Z(lam) = int dx exp(-x^2/2 - lam x^4/4!)/sqrt(2 pi) = sum c_n lam^n")
    coeffs = [course.phi4_zero_dim_coefficient(n) for n in range(4)]
    print("  c_0..c_3 =", ", ".join(str(c) for c in coeffs))
    # independent: the Gaussian moments <x^{4n}> = (4n-1)!! by quadrature
    for n in range(1, 4):
        moment, _ = integrate.quad(lambda x: x ** (4 * n) * math.exp(-x * x / 2), -np.inf, np.inf)
        moment /= math.sqrt(2 * math.pi)
        check_close(f"c_{n} = (-1)^n <x^{4 * n}>/(4!^n n!) with the moment by quadrature",
                    float(coeffs[n]), (-1) ** n * moment / (24**n * math.factorial(n)), 1e-10)

    # --- diagrams from brute-force Wick contraction
    print("Feynman diagrams of <phi(x1)..phi(xE) (phi^4)^n> by enumerating all Wick contractions:")
    known = {  # hand-derived symmetry factors 1/S of the connected diagrams
        (1, 0): [Fraction(1, 8)],
        (2, 0): [Fraction(1, 16), Fraction(1, 48)],
        (1, 2): [Fraction(1, 2)],
        (2, 2): [Fraction(1, 4), Fraction(1, 4), Fraction(1, 6)],
    }
    for (n, e), want in known.items():
        diagrams = course.phi4_wick_diagrams(n, e)
        total = sum(d["count"] for d in diagrams)
        plural = "diagram" if len(diagrams) == 1 else "diagrams"
        print(f"  n = {n}, E = {e}: {total} contractions -> {len(diagrams)} {plural}"
              + ("; the connected ones:" if e else ":"))
        for d in diagrams:
            if e and not d["connected"]:
                continue
            tag = "connected" if d["connected"] else "with a vacuum bubble"
            print(f"    1/S = {str(d['weight']):>6}  {tag:<20} {edges_text(d)}")
        check(f"n = {n}, E = {e}: contractions = (4n + E - 1)!! = {double_factorial(4 * n + e - 1)}",
              total == double_factorial(4 * n + e - 1))
        got = sorted((d["weight"] for d in diagrams if d["connected"]), reverse=True)
        check(f"n = {n}, E = {e}: connected 1/S = {[str(w) for w in got]} (hand-derived)",
              got == sorted(want, reverse=True))
        if e == 0:
            check(f"n = {n}: sum of all vacuum 1/S = |c_{n}| = {abs(coeffs[n])}",
                  sum(d["weight"] for d in diagrams) == abs(coeffs[n]))
    connected2 = sum(d["weight"] for d in course.phi4_wick_diagrams(2, 0) if d["connected"])
    log_z2 = coeffs[2] - coeffs[1] ** 2 / 2
    print(f"  order lam^2 of ln Z: {log_z2}; connected vacuum diagrams: {connected2}")
    check("ln Z sums connected diagrams: c_2 - c_1^2/2 = 1/48 + 1/16 = 1/12", log_z2 == connected2 == Fraction(1, 12))

    # --- exact Z by quadrature against the Bessel closed form
    for lam in (0.1, 1.0):
        z_q = float(course.phi4_zero_dim_partition(lam))
        z_b = float(course.phi4_zero_dim_partition_bessel(lam))
        print(f"Z({lam}) = {z_q:.10f} (quadrature), {z_b:.10f} (Bessel K_1/4)")
        check_close(f"Z({lam}) quadrature vs closed form", z_q, z_b, 1e-12)

    # --- the asymptotic series at lam = 0.1
    lam = 0.1
    z = float(course.phi4_zero_dim_partition(lam))
    sums = course.phi4_zero_dim_partial_sums(lam, 30)
    print(f"partial sums at lam = {lam}: |S_N - Z|")
    for n_trunc in (1, 2, 5, 10, 15, 20, 25, 30):
        print(f"  N = {n_trunc:2d}: {abs(sums[n_trunc] - z):.2e}")
    errors = np.abs(sums - z)
    check("error falls from N = 1 to 15, then grows past N = 25",
          errors[15] < errors[10] < errors[5] < errors[1] and errors[30] > errors[25] > errors[20] > errors[15])
    n_star, smallest, s_before = course.phi4_optimal_truncation(lam)
    best = int(np.argmin(errors))
    estimate = math.exp(-n_star) / math.sqrt(math.pi * n_star)
    print(f"  smallest term at n* = {n_star}: {smallest:.3e}; large-order estimate e^(-3/(2 lam))/sqrt(pi n*) = {estimate:.3e}")
    print(f"  phi4_optimal_truncation returns S_(n*-1) = S_{n_star - 1}: error {abs(s_before - z):.2e};"
          f"  best partial sum N = {best}: error {errors[best]:.2e}")
    check("S_(n*-1) is the partial sum before the smallest term", abs(s_before - sums[n_star - 1]) < 1e-15)
    check(f"n* = 3/(2 lam) = {round(3 / (2 * lam))}", n_star == round(3 / (2 * lam)))
    check_close("smallest term / large-order estimate", smallest / estimate, 1.0, 0.02)
    check("optimal-truncation error is below the smallest term", errors[best] < smallest)
    z1 = float(course.phi4_zero_dim_partition(1.0))
    errors1 = np.abs(course.phi4_zero_dim_partial_sums(1.0, 10) - z1)
    print(f"at lam = 1: best partial sum N = {int(np.argmin(errors1))}, error {errors1.min():.4f} "
          f"= {100 * errors1.min() / z1:.1f}% of Z")
    check("at lam = 1 the best truncation is N = 1, off by 0.044 (4.8% of Z)",
          int(np.argmin(errors1)) == 1 and abs(errors1.min() - 0.0439) < 5e-4
          and abs(errors1.min() / z1 - 0.048) < 5e-4)

    exercise_answers()
    # 1. sunset: 2 vertex orderings x 4 x 4 x 3! = 192 of the 9!! = 945 contractions; S = 4!^2 2!/192
    diagrams = course.phi4_wick_diagrams(2, 2)
    sunset = [d for d in diagrams if d["connected"] and d["weight"] == Fraction(1, 6)]
    check("ex 1: sunset has 2*4*4*3! = 192 of the 9!! = 945 contractions, S = 4!^2 2!/192 = 6",
          len(sunset) == 1 and sunset[0]["count"] == 2 * 4 * 4 * 6
          and sum(d["count"] for d in diagrams) == 945 and 24**2 * 2 // sunset[0]["count"] == 6)
    # 2. order lam^3: c_3 = -385/3072, connected vacuum sum 11/96
    c1, c2, c3 = coeffs[1], coeffs[2], coeffs[3]
    w3 = c3 - c1 * c2 + c1**3 / 3
    conn3 = sum(d["weight"] for d in course.phi4_wick_diagrams(3, 0) if d["connected"])
    conn3_list = sorted((d["weight"] for d in course.phi4_wick_diagrams(3, 0) if d["connected"]), reverse=True)
    print(f"  order lam^3: connected vacuum 1/S = {', '.join(str(w) for w in conn3_list)}")
    check(f"ex 2: c_3 = {c3} and -W_3 = {-w3} = sum of 4 connected diagrams {conn3}",
          c3 == Fraction(-385, 3072) and -w3 == conn3 == Fraction(11, 96)
          and conn3_list == [Fraction(1, 24), Fraction(1, 32), Fraction(1, 48), Fraction(1, 48)])
    # 3. large-order estimate of c_10
    c10 = abs(float(course.phi4_zero_dim_coefficient(10)))
    est10 = (2 / 3) ** 10 * math.factorial(10) / (math.sqrt(2) * math.pi * 10)
    print(f"  |c_10| = {c10:.4g}, estimate (2/3)^n n!/(sqrt2 pi n) = {est10:.4g}")
    check_close("ex 3: |c_10| / large-order estimate", c10 / est10, 1.0, 0.03)
    # 4. number of contractions for n = 2, E = 4
    check("ex 4: n = 2, E = 4 gives 11!! = 10395 contractions",
          sum(d["count"] for d in course.phi4_wick_diagrams(2, 4)) == 10395)

def chapter_6():
    # --- unit conversion used for every cross section below
    print(f"1 GeV^-2 = {course.GEV2_TO_MB:.4f} mb  (hbar c = {course.HBARC_MEV_FM:.3f} MeV fm)")
    check_close("1 GeV^-2 = (hbar c)^2 = 0.3894 mb", course.GEV2_TO_MB, 0.389379, 2e-6)

    # --- two-body phase space: closed form vs Monte Carlo in two frames
    sqrt_s, m1, m2 = 10.0, 1.0, 3.0
    p_star = float(course.cm_momentum(sqrt_s, m1, m2))
    # independent |p*|: solve E1 + E2 = sqrt(s) for |p| by bisection
    lo, hi = 0.0, sqrt_s
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if math.hypot(m1, mid) + math.hypot(m2, mid) < sqrt_s:
            lo = mid
        else:
            hi = mid
    exact = float(course.two_body_phase_space(sqrt_s, m1, m2))
    print(f"two-body phase space, sqrt(s) = {sqrt_s} GeV, m1 = {m1}, m2 = {m2}:")
    print(f"  |p*| = {p_star:.6f} GeV, int dPi_2 = |p*|/(4 pi sqrt s) = {exact:.6f}")
    check_close("|p*| from the Kallen function vs bisection on E1 + E2 = sqrt(s)", p_star, lo, 1e-12)
    for eta in (0.0, 1.0):
        mc, err = course.two_body_phase_space_mc(sqrt_s, m1, m2, rapidity=eta, n=2_000_000, eps=0.01, seed=5)
        print(f"  Monte Carlo, pair rapidity {eta}: {mc:.5f} +- {err:.5f}  ({(mc - exact) / err:+.1f} sigma)")
        check(f"Monte Carlo at rapidity {eta} within 3 sigma of |p*|/(4 pi sqrt s)", abs(mc - exact) < 3 * err)

    # --- Mandelstam variables for a generic boosted 2 -> 2 configuration
    ma, mb, mc_, md = 0.5, 1.5, 1.0, 2.0
    rs = 7.0
    pa = float(course.cm_momentum(rs, ma, mb))
    pc = float(course.cm_momentum(rs, mc_, md))
    theta = 0.8
    p1 = np.array([math.hypot(ma, pa), 0, 0, pa])
    p2 = np.array([math.hypot(mb, pa), 0, 0, -pa])
    p3 = np.array([math.hypot(mc_, pc), pc * math.sin(theta), 0, pc * math.cos(theta)])
    p4 = np.array([math.hypot(md, pc), -pc * math.sin(theta), 0, -pc * math.cos(theta)])
    boost = np.eye(4)
    ch, sh = math.cosh(0.6), math.sinh(0.6)   # boost along y, rapidity 0.6
    boost[0, 0] = boost[2, 2] = ch
    boost[0, 2] = boost[2, 0] = sh
    s, t, u = course.mandelstam_invariants(*(boost @ p for p in (p1, p2, p3, p4)))
    print(f"Mandelstam (boosted frame): s = {s:.6f}, t = {t:.6f}, u = {u:.6f}, s + t + u = {s + t + u:.6f} GeV^2")
    check_close("s = (sqrt s)^2 after a boost", s, rs**2, 1e-12)
    check_close("s + t + u = sum of m^2 = 7.5", s + t + u, ma**2 + mb**2 + mc_**2 + md**2, 1e-12)

    # --- phi^4 tree level 2 -> 2: M = -lambda
    lam, rs = 1.0, 10.0
    dsdo = float(course.dsigma_domega_cm(lam**2, rs, 0.5, 0.5))
    print(f"phi^4, lambda = {lam}, sqrt(s) = {rs} GeV: dsigma/dOmega = {dsdo:.5e} GeV^-2 (lambda^2/(64 pi^2 s) = {lam**2 / (64 * math.pi**2 * rs**2):.5e})")
    check_close("dsigma/dOmega = lambda^2/(64 pi^2 s) (m = 0.5 GeV)", dsdo, lam**2 / (64 * math.pi**2 * rs**2), 1e-15)
    for m in (0.0, 0.5):
        sig = course.cross_section_2to2(lambda c: lam**2, rs, m, m, identical_final=True)
        print(f"  m = {m}: sigma (flux x numeric angular integral x 1/2) = {sig:.5e} GeV^-2 = {sig * course.GEV2_TO_MB * 1e6:.2f} nb")
        check_close(f"m = {m}: sigma = lambda^2/(32 pi s) = 9.947e-5 GeV^-2", sig, lam**2 / (32 * math.pi * rs**2), 1e-14)
    wrong = course.cross_section_2to2(lambda c: lam**2, rs, 0.0, 0.0, identical_final=False)
    print(f"  without the identical-particle 1/2: {wrong * course.GEV2_TO_MB * 1e6:.2f} nb (twice too large)")
    check_close("sigma without the 1/2 = lambda^2/(16 pi s)", wrong, lam**2 / (16 * math.pi * rs**2), 1e-14)

    exercise_answers()
    # 2. massless two-body phase space = 1/(8 pi)
    check_close("ex 2: massless int dPi_2 = 1/(8 pi) = 0.0398", float(course.two_body_phase_space(5.0, 0.0, 0.0)),
                1 / (8 * math.pi), 1e-15)
    # 3. phi -> chi chi with |M|^2 = mu^2, M = 1 GeV, mu = 0.1 GeV, massless chi
    width = float(course.two_body_decay_width(0.1**2, 1.0, 0.0, 0.0, identical=True))
    tau = course.HBAR / (1e9 * course.EV) / width
    print(f"  Gamma = {width:.4e} GeV, tau = {tau:.3e} s")
    check_close("ex 3: Gamma = mu^2/(32 pi M) = 9.947e-5 GeV", width, 0.01 / (32 * math.pi), 1e-18)
    check_close("ex 3: tau = hbar/Gamma = 6.62e-21 s", tau, 6.6170e-21, 0.0005e-21)
    # 4. sqrt(s) where the lambda = 1 cross section is 1 nb
    s_1nb = 1.0 / (32 * math.pi * 1e-6 / course.GEV2_TO_MB)
    sig = course.cross_section_2to2(lambda c: 1.0, math.sqrt(s_1nb), 0.0, 0.0, identical_final=True)
    print(f"  sigma = 1 nb at sqrt(s) = {math.sqrt(s_1nb):.1f} GeV")
    check_close("ex 4: sigma(sqrt s = 62.2 GeV) = 1 nb", sig * course.GEV2_TO_MB * 1e6, 1.0, 1e-9)
    check_close("ex 4: sqrt(s) = 62.2 GeV", math.sqrt(s_1nb), 62.2, 0.05)

def chapter_7():
    import itertools

    g_lower = np.diag([1.0, -1.0, -1.0, -1.0])   # g^{mu nu} = g_{mu nu} numerically
    eye4 = np.eye(4)

    def tiny(x, floor=1e-13):
        """Print a round-off-sized deviation without platform-dependent digits."""
        return f"< {floor:.0e}" if x < floor else f"{x:.1e}"

    def levi_civita(idx):
        """epsilon^{mu nu rho sigma} with epsilon^{0123} = +1, by counting inversions."""
        if len(set(idx)) < 4:
            return 0
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if idx[i] > idx[j])
        return -1 if inv % 2 else 1

    # --- Clifford algebra in two representations
    for rep in ("dirac", "weyl"):
        g = course.dirac_gamma_matrices(rep)
        dev = max(np.abs(course.anticommutator(g[m], g[n]) - 2 * g_lower[m, n] * eye4).max()
                  for m in range(4) for n in range(4))
        g5 = course.dirac_gamma5(rep)
        dev5 = max(np.abs(course.anticommutator(g5, g[m])).max() for m in range(4))
        print(f"{rep:>5} representation: max |{{g^mu, g^nu}} - 2 g^mu nu| = {tiny(dev)}, "
              f"max |{{g5, g^mu}}| = {tiny(dev5)}, g5^2 = 1: {np.allclose(g5 @ g5, eye4)}")
        check(f"{rep}: Clifford algebra, {{g5, g^mu}} = 0, g5^2 = 1",
              dev < 1e-14 and dev5 < 1e-14 and np.allclose(g5 @ g5, eye4, atol=1e-14))

    # --- trace theorems, every index combination
    g = course.dirac_gamma_matrices()
    g5 = course.dirac_gamma5()
    t2 = max(abs(np.trace(g[m] @ g[n]) - 4 * g_lower[m, n]) for m in range(4) for n in range(4))
    t4 = max(abs(np.trace(g[a] @ g[b] @ g[c] @ g[d])
                 - 4 * (g_lower[a, b] * g_lower[c, d] - g_lower[a, c] * g_lower[b, d] + g_lower[a, d] * g_lower[b, c]))
             for a, b, c, d in itertools.product(range(4), repeat=4))
    odd = max(max(abs(np.trace(g[m])) for m in range(4)),
              max(abs(np.trace(g[a] @ g[b] @ g[c])) for a, b, c in itertools.product(range(4), repeat=3)))
    t5 = max(abs(np.trace(g[a] @ g[b] @ g[c] @ g[d] @ g5) - (-4j) * levi_civita((a, b, c, d)))
             for a, b, c, d in itertools.product(range(4), repeat=4))
    print("trace theorems (max deviation over all index combinations):")
    print(f"  Tr g^mu g^nu = 4 g^mu nu (16): {tiny(t2)};  Tr of 4 gammas (256): {tiny(t4)}")
    print(f"  Tr of 1 or 3 gammas = 0 (68): {tiny(odd)};  Tr g^mu g^nu g^rho g^sigma g5 = -4i eps^mu nu rho sigma (256): {tiny(t5)}")
    check("trace theorems hold for all 16 + 256 + 68 + 256 index combinations",
          max(t2, t4, odd, t5) < 1e-13)

    # --- plane-wave spinors and spin sums
    m = 0.8
    p3 = np.array([0.3, -0.7, 1.1])
    p = np.concatenate([[math.sqrt(m * m + p3 @ p3)], p3])
    dev_u = np.abs(course.dirac_spin_sum(p3, m, "u") - (course.feynman_slash(p) + m * eye4)).max()
    dev_v = np.abs(course.dirac_spin_sum(p3, m, "v") - (course.feynman_slash(p) - m * eye4)).max()
    norms = [complex(course.dirac_bar(course.dirac_spinor_u(p3, m, s)) @ course.dirac_spinor_u(p3, m, s)).real
             for s in (0, 1)]
    print(f"spinors at p = (0.3, -0.7, 1.1) GeV, m = {m} GeV: ubar u = {norms[0]:.6f}, {norms[1]:.6f}")
    print(f"  max |sum u ubar - (pslash + m)| = {tiny(dev_u)},  max |sum v vbar - (pslash - m)| = {tiny(dev_v)}")
    check("ubar u = 2m for both spins", all(abs(x - 2 * m) < 1e-13 for x in norms))
    check("spin sums equal pslash +- m", dev_u < 1e-13 and dev_v < 1e-13)
    vdev = max(np.abs(1j * g[2] @ np.conj(course.dirac_spinor_u(p3, m, s)) - course.dirac_spinor_v(p3, m, s)).max()
               for s in (0, 1))
    cmat = 1j * g[2] @ g[0]
    cdev = max(np.abs(cmat @ g[mu].T @ np.linalg.inv(cmat) + g[mu]).max() for mu in range(4))
    print(f"charge conjugation C = i g^2 g^0: max |C g^mu^T C^-1 + g^mu| = {tiny(cdev)}; max |i g^2 u* - v| = {tiny(vdev)}")
    check("C g^mu^T C^-1 = -g^mu and v(p, s) = i g^2 u(p, s)*", cdev < 1e-14 and vdev < 1e-14)

    # --- the spinor representation of a boost and of a 2 pi rotation
    eta = 0.7
    omega = np.zeros((4, 4))
    omega[0, 1], omega[1, 0] = eta, -eta
    s_boost = course.spinor_transformation(omega)
    lam = np.eye(4)                     # independent closed form of the x-boost
    lam[0, 0] = lam[1, 1] = math.cosh(eta)
    lam[0, 1] = lam[1, 0] = math.sinh(eta)
    s_inv = np.linalg.inv(s_boost)
    cov = max(np.abs(s_inv @ g[mu] @ s_boost - sum(lam[mu, nu] * g[nu] for nu in range(4))).max() for mu in range(4))
    p_boosted = lam @ np.array([m, 0, 0, 0])
    sdev = np.abs(s_boost @ course.dirac_spinor_u(np.zeros(3), m, 0) - course.dirac_spinor_u(p_boosted[1:], m, 0)).max()
    unit = np.abs(course.dagger(s_boost) @ s_boost - eye4).max()
    adj = np.abs(course.dagger(s_boost) @ g[0] @ s_boost - g[0]).max()
    print(f"boost eta = {eta} along x: max |S^-1 g^mu S - Lambda^mu_nu g^nu| = {tiny(cov)}; "
          f"max |S u(rest) - u(Lambda p)| = {tiny(sdev)}")
    print(f"  S is not unitary (max |S^dag S - 1| = {unit:.4f}) but S^dag g^0 S = g^0 (dev {tiny(adj)})")
    check("S(Lambda)^-1 g^mu S(Lambda) = Lambda^mu_nu g^nu with Lambda = cosh/sinh closed form", cov < 1e-14)
    check("boosting the rest spinor gives u(Lambda p)", sdev < 1e-14)
    check_close("S^dag S = S^2 = cosh(eta) + alpha_x sinh(eta): max |S^dag S - 1| = sinh(eta)",
                unit, math.sinh(eta), 1e-12)
    check("S^dag g^0 S = g^0, so psibar psi is invariant", adj < 1e-14)
    omega = np.zeros((4, 4))
    omega[1, 2], omega[2, 1] = 2 * math.pi, -2 * math.pi
    s_rot = course.spinor_transformation(omega)
    v_rot = course.vector_transformation(omega)
    print(f"rotation by 2 pi about z: S = {np.real(np.trace(s_rot)) / 4:+.6f} x 1, Lambda = {np.trace(v_rot) / 4:+.6f} x 1")
    check("2 pi rotation: S = -1 while Lambda = +1",
          np.allclose(s_rot, -eye4, atol=1e-12) and np.allclose(v_rot, eye4, atol=1e-12))

    # --- second quantization: a Dirac sea of Jordan-Wigner fermions in 1+1 D
    length, m1 = 10.0, 0.5
    momenta = 2 * np.pi * np.array([-1, 0, 1]) / length
    ham, number, eps = course.lattice_dirac_fock_hamiltonian(momenta, m1)
    w, vecs = np.linalg.eigh(ham)
    occ = np.rint(np.real(np.einsum("ij,jk,ki->i", course.dagger(vecs), number, vecs))).astype(int)
    c_ops = course.jordan_wigner_annihilators(6)
    car = max(np.abs(course.anticommutator(c_ops[i], course.dagger(c_ops[j])) - (i == j) * np.eye(64)).max()
              for i in range(6) for j in range(6))
    print(f"1+1 D Dirac field, L = {length}, m = {m1}, k = 2 pi n/L (n = -1, 0, 1): 6 modes, Fock dimension 64")
    print(f"  single-particle energies: {', '.join(f'{e:+.6f}' for e in eps)};  max |{{c_i, c_j^dag}} - delta_ij| = {tiny(car)}")
    print("  N  fermions: min E (Fock)  sum of N lowest   bosons: -N E_max")
    rows_ok = True
    for n in range(7):
        e_fock = round(float(w[occ == n].min()), 10) + 0.0   # no "-0.0000000"
        e_sum = round(float(np.sort(eps)[:n].sum()), 10) + 0.0
        print(f"  {n}  {e_fock:+18.7f}  {e_sum:+16.7f}  {-n * np.abs(eps).max():+17.7f}")
        rows_ok &= abs(e_fock - e_sum) < 1e-12
    e0 = w.min()
    print(f"  ground state: N = {occ[np.argmin(w)]}, E_0 = {e0:.7f} = -sum_k E_k = {-np.sum(np.sqrt(momenta**2 + m1**2)):.7f}; "
          f"lowest excitation {w[1] - w[0]:.6f} = m")
    check("fermionic Fock minimum in each N sector = sum of the N lowest single-particle energies", rows_ok)
    check("{c_i, c_j^dag} = delta_ij for the Jordan-Wigner operators", car < 1e-15)
    check_close("filled Dirac sea: E_0 = -sum_k sqrt(k^2 + m^2)", e0, -np.sum(np.sqrt(momenta**2 + m1**2)), 1e-12)
    check_close("gap above the sea = m (one particle or one hole)", w[1] - w[0], m1, 1e-12)

    exercise_answers()
    # 1. spin sum at rest = diag(2m, 2m, 0, 0)
    rest = course.dirac_spin_sum(np.zeros(3), 1.0, "u")
    check("ex 1: sum u ubar at rest, m = 1: diag(2, 2, 0, 0)", np.allclose(rest, np.diag([2, 2, 0, 0]), atol=1e-15))
    # 2. Tr[(pslash + m)(qslash + m)] = 4(p.q + m^2)
    q = np.array([2.0, 0.4, 0.1, -1.3])
    tr = np.trace((course.feynman_slash(p) + m * eye4) @ (course.feynman_slash(q) + m * eye4)).real
    pq = p[0] * q[0] - p[1:] @ q[1:]
    print(f"  Tr[(pslash + m)(qslash + m)] = {tr:.6f}, 4(p.q + m^2) = {4 * (pq + m * m):.6f}")
    check_close("ex 2: Tr[(pslash + m)(qslash + m)] = 4(p.q + m^2)", tr, 4 * (pq + m * m), 1e-12)
    # 3. the 16 matrices 1, g^mu, sigma^{mu nu}, g^mu g5, g5 are linearly independent
    basis = [eye4] + list(g) + [0.5j * course.commutator(g[a], g[b]) for a in range(4) for b in range(a + 1, 4)]
    basis += [gm @ g5 for gm in g] + [g5]
    rank = np.linalg.matrix_rank(np.array([b.ravel() for b in basis]))
    check(f"ex 3: the 16 Clifford basis matrices have rank {rank} = 16", rank == 16 and len(basis) == 16)
    # 4. charge-neutral (N = 3) excitation costs 2m
    neutral = np.sort(w[occ == 3])
    check_close("ex 4: lowest N = 3 excitation (particle-hole pair) = 2m", neutral[1] - neutral[0], 2 * m1, 1e-12)

def chapter_8():
    def tiny(x, floor=1e-13):
        """Print a round-off-sized deviation without platform-dependent digits."""
        return f"< {floor:.0e}" if x < floor else f"{x:.1e}"

    def clean(values):
        return ", ".join(f"{round(float(v), 9) + 0.0:+.6f}" for v in values)

    # --- Coulomb gauge: two transverse polarizations
    k3 = np.array([0.3, -1.2, 0.5])
    eps = course.photon_polarizations(k3)
    proj = course.transverse_projector(k3)
    dev = np.abs(eps.T @ eps - proj).max()
    orth = np.abs(eps @ k3).max()
    eig = np.linalg.eigvalsh(proj)
    print(f"Coulomb gauge, k = (0.3, -1.2, 0.5): max |sum eps^i eps^j - (delta^ij - k^i k^j/k^2)| = {tiny(dev)}, "
          f"max |eps.k| = {tiny(orth)}")
    print(f"  eigenvalues of the transverse projector: {clean(eig)} -> {int(round(np.trace(proj)))} physical polarizations")
    check("polarization sum = transverse projector, eps . k = 0", dev < 1e-13 and orth < 1e-13)
    check("transverse projector has rank 2 (trace 2, eigenvalues 0, 1, 1)",
          np.allclose(eig, [0, 1, 1], atol=1e-13) and abs(np.trace(proj) - 2) < 1e-13)

    # --- Ward identity: sum over physical polarizations = -g_{mu nu} M^mu M^nu* when k.M = 0
    rng = np.random.default_rng(8)
    kk = np.concatenate([[np.linalg.norm(k3)], k3])
    e4 = [np.concatenate([[0.0], e]) for e in eps]
    coef = rng.normal(size=4) + 1j * rng.normal(size=4)
    metric = np.diag([1.0, -1.0, -1.0, -1.0])

    def lorentz(a, b):
        return a @ metric @ b

    def compare(amp):
        physical = sum(abs(lorentz(e, amp)) ** 2 for e in e4)
        feynman = -np.real(lorentz(amp, np.conj(amp)))
        return physical, feynman
    conserved = coef[0] * e4[0] + coef[1] * e4[1] + coef[2] * kk
    broken = conserved + 3.0 * np.array([1.0, 0.0, 0.0, 0.0])
    phys_c, feyn_c = compare(conserved)
    phys_b, feyn_b = compare(broken)
    print(f"Ward identity: |k.M| = {tiny(abs(lorentz(kk, conserved)))} -> sum_pol |eps.M|^2 = {phys_c:.6f}, "
          f"-g_mu nu M^mu M^nu* = {feyn_c:.6f}")
    print(f"  with |k.M| = {abs(lorentz(kk, broken)):.3f}: {phys_b:.6f} vs {feyn_b:.6f} (the -g_mu nu rule fails)")
    check_close("conserved current: -g_mu nu replaces the physical polarization sum", feyn_c, phys_c, 1e-12)
    check("non-conserved amplitude: the two sums differ", abs(feyn_b - phys_b) > 0.1)

    # --- Gupta-Bleuler: the one-photon norm matrix
    full = np.linalg.eigvalsh(course.photon_gram_matrix(k3))
    lorenz = np.linalg.eigvalsh(course.photon_gram_matrix(k3, lorenz_subspace=True))
    print(f"covariant quantization, one-photon norms: all 4 polarizations {clean(full)}; "
          f"with k.eps = 0: {clean(lorenz)}")
    check("full space has one negative-norm state", np.allclose(full, [-1, 1, 1, 1], atol=1e-13))
    check("Lorenz-condition subspace: norms 0, 1, 1 (no negative norms)", np.allclose(lorenz, [0, 1, 1], atol=1e-13))

    # --- Casimir energy from the regulated mode sum (hbar = c = 1, a = 1)
    exact = -math.pi**2 / 720
    print(f"Casimir energy per area between plates, a = 1: exact -pi^2/720 = {exact:.8f}")
    print("  delta    finite part   minus exact   predicted pi^4 delta^2/5040")
    finite = {}
    for delta in (0.4, 0.2, 0.1, 0.05, 0.025):
        finite[delta] = course.casimir_mode_sum_finite_part(1.0, delta)
        pred = math.pi**4 * delta**2 / 5040
        print(f"  {delta:5.3f}  {finite[delta]:.8f}  {finite[delta] - exact:.3e}     {pred:.3e}")
    for delta in (0.05, 0.025):
        check_close(f"delta = {delta}: error / (pi^4 delta^2/5040)",
                    (finite[delta] - exact) / (math.pi**4 * delta**2 / 5040), 1.0, 0.01)
    richardson = (4 * finite[0.025] - finite[0.05]) / 3
    print(f"  Richardson from delta = 0.05, 0.025: {richardson:.8f}")
    check_close("Richardson-extrapolated finite part = -pi^2/720", round(richardson, 9), exact, 1e-7)

    # --- SI numbers
    a = 1e-6
    e_area = float(course.casimir_energy_per_area_si(a))
    p_si = float(course.casimir_pressure_si(a))
    h = 1e-10
    p_numeric = (course.casimir_energy_per_area_si(a + h) - course.casimir_energy_per_area_si(a - h)) / (2 * h)
    print(f"a = 1 um: E/A = {e_area * 1e9:.4f} nJ/m^2; pressure -d(E/A)/da = {-float(p_numeric) * 1e3:.4f} mPa "
          f"(attractive), |P| = pi^2 hbar c/(240 a^4) = {p_si * 1e3:.4f} mPa")
    print(f"a = 100 nm: P = {float(course.casimir_pressure_si(1e-7)):.2f} Pa")
    check_close("|P|: d(E/A)/da by central difference vs pi^2 hbar c/(240 a^4) (mPa)", float(p_numeric) * 1e3, p_si * 1e3, 1e-6)
    check_close("P(1 um) = 1.30 mPa", p_si * 1e3, 1.30, 0.005)
    h7 = 1e-11
    p_num7 = (course.casimir_energy_per_area_si(1e-7 + h7) - course.casimir_energy_per_area_si(1e-7 - h7)) / (2 * h7)
    check_close("|P(100 nm)| [Pa]: pi^2 hbar c/(240 a^4) vs d(E/A)/da by central difference",
                float(course.casimir_pressure_si(1e-7)), float(p_num7), 1e-5)

    exercise_answers()
    # 2. separation at which the Casimir pressure is one atmosphere
    atm = 101325.0
    a_atm = (math.pi**2 * course.HBAR * course.C_LIGHT / (240 * atm)) ** 0.25
    print(f"  P = 1 atm at a = {a_atm * 1e9:.2f} nm")
    check_close("ex 2: P(a = 10.6 nm) = 1 atm", float(course.casimir_pressure_si(a_atm)), atm, 1e-6)
    check_close("ex 2: a = 10.6 nm", a_atm * 1e9, 10.6, 0.05)
    # 3. force on 1 cm^2 plates 1 um apart
    force = p_si * 1e-4
    print(f"  force on 1 cm^2 at 1 um: {force:.3e} N")
    check_close("ex 3: F = 1.30e-7 N", force, 1.300e-7, 0.001e-7)
    # 4. the zero-norm state in the Lorenz subspace is the pure-gauge polarization eps ~ k
    k_lower = np.concatenate([[np.linalg.norm(k3)], -k3])
    basis = course.linalg.null_space(k_lower[None, :])
    gram = basis.T @ course.photon_gram_matrix(k3) @ basis
    w, v = np.linalg.eigh(gram)
    null_vec = basis @ v[:, 0]
    cosine = abs(null_vec @ kk) / (np.linalg.norm(null_vec) * np.linalg.norm(kk))
    check_close("ex 4: the zero-norm polarization is parallel to k^mu (cosine)", cosine, 1.0, 1e-12)

def chapter_9():
    from fractions import Fraction
    from scipy import constants as sc, integrate

    def r8(x):
        return float(f"{x:.8g}")

    m_e = sc.physical_constants["electron mass energy equivalent in MeV"][0] * 1e-3
    m_mu = sc.physical_constants["muon mass energy equivalent in MeV"][0] * 1e-3
    dot = lambda a, b: a[0] * b[0] - a[1:] @ b[1:]

    print("  e-(p1) e+(p2) -> mu-(p3) mu+(p4), spin-averaged |M|^2 / e^4 (Dirac representation)")
    print("    sqrt(s)  cos(th)   16 spinor amplitudes   numerical traces   dot-product formula")
    for sqrt_s, ct in [(0.22, -0.7), (0.5, 0.3), (20.0, 0.6)]:
        p1, p2, p3, p4 = course.qed_cm_kinematics(sqrt_s, m_e, m_mu, np.arccos(ct))
        a = course.ee_mumu_msq_spinors(p1, p2, p3, p4, m_e, m_mu)
        b = course.ee_mumu_msq_traces(p1, p2, p3, p4, m_e, m_mu)
        s = sqrt_s**2
        c = 8 / s**2 * (dot(p1, p3) * dot(p2, p4) + dot(p1, p4) * dot(p2, p3)
                        + m_e**2 * dot(p3, p4) + m_mu**2 * dot(p1, p2) + 2 * m_e**2 * m_mu**2)
        print(f"    {sqrt_s:6.2f}  {ct:6.2f}   {a:20.8f}   {b:16.8f}   {c:19.8f}")
        check(f"spinors = traces = formula at sqrt(s) = {sqrt_s} GeV",
              abs(a - c) < 1e-12 * c and abs(b - c) < 1e-12 * c)
    p1, p2, p3, p4 = course.qed_cm_kinematics(20.0, m_e, m_mu, np.arccos(0.6))
    s, t, u = 400.0, dot(p1 - p3, p1 - p3), dot(p1 - p4, p1 - p4)
    msq0 = course.ee_mumu_msq_massless(s, t, u)
    print(f"  massless 2(t^2 + u^2)/s^2 at 20 GeV, cos 0.6: {msq0:.6f}   (1 + cos^2 = 1.36)")
    check_close("massless |M|^2/e^4 vs 1 + cos^2(theta) (masses ~ m_mu^2/s)", r8(msq0), 1.36, 1e-3)

    # total cross section: integrate dsigma/dOmega numerically, convert with hbar c from SI
    gev2_nb = (sc.hbar * sc.c / (1e9 * sc.e)) ** 2 * 1e28 * 1e9
    print(f"  1 GeV^-2 = (hbar c)^2 = {course.GEV2_TO_NB * 1e-6:.6f} mb")
    check_close("GeV^-2 in mb from SI hbar c", r8(course.GEV2_TO_NB * 1e-6), gev2_nb * 1e-6, 1e-6)
    num = 2 * np.pi * integrate.quad(lambda x: course.ee_mumu_dcs(1.0, x), -1, 1)[0] * gev2_nb
    closed = course.ee_mumu_sigma(1.0) * course.GEV2_TO_NB
    print(f"  sigma * s = {closed:.4f} nb GeV^2 (4 pi alpha^2/3);  quad of 1 + cos^2: {num:.4f}")
    check_close("sigma * s [nb GeV^2], closed form vs angular integral", r8(closed), r8(num), 1e-6)
    s20 = course.ee_mumu_sigma(20.0) * course.GEV2_TO_NB
    num20 = 2 * np.pi * integrate.quad(lambda x: course.ee_mumu_dcs(20.0, x), -1, 1)[0] * gev2_nb
    print(f"  sigma(sqrt s = 20 GeV) = {s20:.4f} nb")
    check_close("sigma(20 GeV) [nb], closed form vs angular integral at 20 GeV", r8(s20), r8(num20), 1e-7)
    thr = 0.25
    num_t = 2 * np.pi * integrate.quad(lambda x: course.ee_mumu_dcs(thr, x, m_mu), -1, 1)[0]
    ratio = course.ee_mumu_sigma(thr, m_mu) / course.ee_mumu_sigma(thr)
    print(f"  near threshold, sqrt(s) = {thr} GeV: sigma/sigma(m = 0) = {ratio:.6f}")
    check_close("massive sigma: beta(3 - beta^2)/2 vs angular integral",
                r8(course.ee_mumu_sigma(thr, m_mu)), r8(num_t), 1e-9 * num_t)

    print("  R = N_c sum Q_q^2:")
    for fl, want in [("uds", Fraction(2)), ("udsc", Fraction(10, 3)), ("udscb", Fraction(11, 3))]:
        r = course.r_ratio(fl)
        print(f"    {fl:6s} R = {str(r):5s} = {float(r):.4f}   without colour: {str(course.r_ratio(fl, 1))}")
        check(f"R({fl}) = {want}", r == want and course.r_ratio(fl, 1) * 3 == want)

    exercise_answers()
    # 1. sigma(mu mu) at the Upsilon(4S), sqrt(s) = 10.58 GeV
    s_b = course.ee_mumu_sigma(10.58) * course.GEV2_TO_NB
    print(f"  1. sigma(10.58 GeV) = {s_b:.3f} nb")
    check_close("ex 1: sigma(10.58 GeV) [nb]", r8(s_b), 86.8545 / 10.58**2, 1e-4)
    # 3. R between charm and bottom with (1 + alpha_s/pi), alpha_s = 0.2
    r_qcd = float(course.r_ratio("udsc")) * (1 + 0.2 / np.pi)
    print(f"  3. R(udsc) (1 + alpha_s/pi) at alpha_s = 0.2: {r_qcd:.3f}   (arithmetic, not a check)")
    # 4. sigma/sigma(m = 0) at sqrt(s) = 1.1 * 2 m_mu
    beta = np.sqrt(1 - 1 / 1.1**2)
    rat = course.ee_mumu_sigma(2.2 * m_mu, m_mu) / course.ee_mumu_sigma(2.2 * m_mu)
    quad4 = 2 * np.pi * integrate.quad(lambda x: course.ee_mumu_dcs(2.2 * m_mu, x, m_mu), -1, 1)[0]
    print(f"  4. beta = {beta:.4f}, sigma/sigma(m = 0) = {rat:.4f}")
    check_close("ex 4: threshold suppression, closed form vs angular integral of dsigma/dOmega",
                r8(rat), r8(quad4 / course.ee_mumu_sigma(2.2 * m_mu)), 1e-7)
    # 5. forward-backward asymmetry vanishes at tree level in pure QED: integrate the
    #    16 explicit spinor amplitudes (masses kept) over each hemisphere
    nodes, weights = np.polynomial.legendre.leggauss(20)
    def hemisphere(sign):
        cs = sign * (nodes + 1) / 2
        return sum(w / 2 * course.ee_mumu_msq_spinors(*course.qed_cm_kinematics(20.0, m_e, m_mu, np.arccos(c)),
                                                       m_e, m_mu) for c, w in zip(cs, weights))
    f, b = hemisphere(+1), hemisphere(-1)
    a_fb = (f - b) / (f + b)
    print(f"  5. A_FB from the spinor amplitudes at 20 GeV: |A_FB| < 1e-12: {abs(a_fb) < 1e-12}")
    check("ex 5: A_FB = 0 in tree-level QED (spinor amplitudes, 20-point Gauss per hemisphere)", abs(a_fb) < 1e-12)

def chapter_10():
    from scipy import constants as sc, integrate, optimize

    def r8(x):
        return float(f"{x:.8g}")

    m_e = sc.physical_constants["electron mass energy equivalent in MeV"][0]   # MeV
    r_e = sc.physical_constants["classical electron radius"][0]
    sig_t = course.thomson_cross_section()
    print(f"  sigma_T = (8 pi/3) r_e^2 = {sig_t:.5f} b")
    check_close("sigma_T [b] from alpha, m_e: (8 pi/3)(alpha hbar/(m_e c))^2",
                r8(sig_t), 8 * np.pi / 3 * (sc.fine_structure * sc.hbar / (sc.m_e * sc.c)) ** 2 / 1e-28, 1e-8)
    check_close("r_e = alpha hbar/(m_e c) [fm]", r_e * 1e15, sc.fine_structure * sc.hbar / (sc.m_e * sc.c) * 1e15, 1e-8)

    # Compton kinematics: solve energy-momentum conservation for omega' by root finding
    w, th = 0.662, np.pi / 2                      # MeV photon (137-Cs line), 90 degrees
    def mass_shell(wp):
        e_out = w + m_e - wp
        px, pz = -wp * np.sin(th), w - wp * np.cos(th)
        return e_out**2 - px**2 - pz**2 - m_e**2
    wp_root = optimize.brentq(mass_shell, 1e-6, w, xtol=1e-15)
    wp_formula = w * course.compton_energy_ratio(w / m_e, th)
    hc = 2 * np.pi * sc.hbar * sc.c / (1e6 * sc.e)  # MeV m
    shift = (hc / wp_root - hc / w) * 1e12
    print(f"  662 keV photon at 90 deg: omega' = {wp_formula * 1e3:.4f} keV (root of p'^2 = m^2: {wp_root * 1e3:.4f})")
    print(f"  lambda' - lambda = {shift:.6f} pm = lambda_c = h/(m_e c) = {course.compton_shift(th) * 1e12:.6f} pm")
    check_close("omega' [keV]: formula vs root of mass-shell condition", r8(wp_formula * 1e3), r8(wp_root * 1e3), 1e-6)
    check_close("Compton shift at 90 deg [pm] vs h/(m_e c)", r8(shift), sc.h / (sc.m_e * sc.c) * 1e12, 1e-6)

    print("  gamma e -> gamma e, <|M|^2>/e^4: 16 spinor/polarization amplitudes vs Klein-Nishina")
    for k, deg in [(1e-3, 60.0), (1.957, 60.0), (50.0, 150.0)]:
        thr = np.radians(deg)
        msq = course.compton_msq_spinors(k, thr)
        p = 1 / (1 + k * (1 - np.cos(thr)))
        want = 2 * (p + 1 / p - np.sin(thr) ** 2)
        print(f"    k = {k:7.3f}  theta = {deg:5.1f}:  spinors {msq:.8f}   2(P + 1/P - sin^2) {want:.8f}")
        check(f"Compton |M|^2 from spinors = Klein-Nishina at k = {k}", abs(msq - want) < 1e-12 * want)

    print("  total Compton cross section sigma/sigma_T:   quadrature   closed form   (3/8k)(ln 2k + 1/2)")
    for k in [0.01, 0.1, 1.957, 10.0, 1000.0]:
        q = 2 * np.pi * integrate.quad(lambda c: course.klein_nishina_dcs(k, np.arccos(c)), -1, 1,
                                       epsabs=0, epsrel=1e-12)[0] / (8 * np.pi / 3)
        cf = course.klein_nishina_total(k) / (8 * np.pi / 3)
        asym = f"{3 / (8 * k) * (np.log(2 * k) + 0.5):.5f}" if k > 1 else "-"
        print(f"    k = {k:8.3f}   {q:.8f}   {cf:.8f}   {asym}")
        check(f"KN total at k = {k}: quadrature = closed form", abs(q - cf) < 1e-9 * cf)
    check_close("high-energy KN, k = 1000: closed form / asymptote",
                r8(course.klein_nishina_total(1000.0) / (np.pi / 1000 * (np.log(2000) + 0.5))), 1.0, 2e-3)

    print("  Mott factor 1/2 sum |u'bar g0 u|^2 / 4E^2 from spinors vs 1 - beta^2 sin^2(theta/2):")
    m_gev = m_e * 1e-3
    for p, deg in [(m_gev, 90.0), (1.0, 90.0), (1.0, 170.0)]:
        thr = np.radians(deg)
        f = course.mott_spin_factor_spinors(p, thr)
        beta2 = p**2 / (p**2 + m_gev**2)
        want = 1 - beta2 * np.sin(thr / 2) ** 2
        print(f"    p = {p:.6f} GeV, theta = {deg:5.1f}:  {f:.8f}  vs  {want:.8f}")
        check(f"Mott factor at p = {p:.4g} GeV, {deg} deg", abs(f - want) < 1e-10)
    e1 = np.sqrt(1.0 + m_gev**2)
    q2 = 4 * 1.0**2 * np.sin(np.pi / 4) ** 2                 # |q|^2 at 90 deg, p = 1 GeV
    msq = (79 * 4 * np.pi * sc.fine_structure) ** 2 * 4 * e1**2 * course.mott_spin_factor_spinors(1.0, np.pi / 2) / q2**2
    check_close("Mott dsigma/dOmega at 90 deg, 1 GeV, Z = 79: formula vs spinor |M|^2/(16 pi^2) [GeV^-2]",
                r8(course.mott_dcs(1.0, np.pi / 2, Z=79)), r8(msq / (16 * np.pi**2)), 1e-9 * msq / (16 * np.pi**2))

    print("  Bhabha at sqrt(s) = 10 GeV, cos(theta) = 0.5, <|M|^2>/e^4:")
    p1, p2, p3, p4 = course.qed_cm_kinematics(10.0, m_gev, m_gev, np.arccos(0.5))
    s, t, u = 100.0, -25.0, -75.0
    sp = course.bhabha_msq_spinors(p1, p2, p3, p4)
    wrong = course.bhabha_msq_spinors(p1, p2, p3, p4, relative_sign=+1)
    cf = course.bhabha_msq_massless(s, t, u)
    tch, sch, inter = 2 * (s**2 + u**2) / t**2, 2 * (t**2 + u**2) / s**2, 4 * u**2 / (s * t)
    print(f"    spinors (relative sign -1): {sp:.6f}    with sign +1: {wrong:.6f}")
    print(f"    t-channel {tch:.4f} + s-channel {sch:.4f} + interference {inter:.4f} = {cf:.4f}")
    check_close("Bhabha |M|^2: spinors vs massless closed form", r8(sp), cf, 1e-6)
    check_close("t-channel term = e+e- -> mu+mu- with s <-> t (crossing)",
                course.ee_mumu_msq_massless(t, s, u), tch, 1e-12)
    check("the + sign gives t + s - interference instead", abs(wrong - (tch + sch - inter)) < 1e-6)

    exercise_answers()
    # 1. Compton edge of the 662 keV line
    k = 0.662 / m_e
    t_max = 0.662 * (1 - course.compton_energy_ratio(k, np.pi))
    print(f"  1. Compton edge at 662 keV: T_max = {t_max * 1e3:.1f} keV")
    check_close("ex 1: T_max = E 2k/(1 + 2k) [keV]", r8(t_max * 1e3), 662 * 2 * k / (1 + 2 * k), 1e-4)
    # 2. Thomson limit of the differential cross section
    lim = course.klein_nishina_dcs(1e-7, np.radians(60.0))
    check_close("ex 2: KN dsigma/dOmega -> (1 + cos^2)/2 as k -> 0", r8(lim), 0.625, 1e-6)
    # 3. photon energy at which sigma = sigma_T/2
    k_half = optimize.brentq(lambda x: course.klein_nishina_total(x) / (8 * np.pi / 3) - 0.5, 0.01, 10, xtol=1e-14)
    print(f"  3. sigma = sigma_T/2 at k = {k_half:.4f} (omega = {k_half * m_e * 1e3:.1f} keV)")
    q_half = 2 * np.pi * integrate.quad(lambda c: course.klein_nishina_dcs(k_half, np.arccos(c)), -1, 1,
                                        epsabs=0, epsrel=1e-12)[0] / (8 * np.pi / 3)
    check_close("ex 3: sigma(k_half)/sigma_T by quadrature", r8(q_half), 0.5, 1e-7)
    # 4. Bhabha at 90 degrees
    b90 = course.bhabha_msq_massless(1.0, -0.5, -0.5)
    print(f"  4. Bhabha <|M|^2> at 90 deg = {b90:.4f} e^4")
    check_close("ex 4: Bhabha at 90 deg = 9 e^4", b90, 9.0, 1e-12)
    # 5. Mott backscattering at 1 GeV
    back = course.mott_spin_factor_spinors(1.0, np.pi)
    print(f"  5. Mott factor at 180 deg, 1 GeV: {back:.4e} = 1 - beta^2 = (m/E)^2")
    check_close("ex 5: backscattering factor / (m/E)^2", r8(back / (m_gev**2 / (1 + m_gev**2))), 1.0, 1e-6)

def chapter_11():
    from scipy import constants as sc, integrate, special

    def r8(x):
        return float(f"{x:.8g}")

    alpha = sc.fine_structure
    m = course.LEPTON_MASSES_GEV
    me = m["e"]

    # regulators: hard cutoff vs dimensional regularization, same logarithm
    print("  Euclidean bubble int d^4k/(2pi)^4 (k^2 + m^2)^-2 with |k| < Lambda:")
    for lam in [10.0, 1000.0]:
        num = integrate.quad(lambda k: 2 * np.pi**2 * k**3 / (2 * np.pi) ** 4 / (k**2 + 1) ** 2, 0, lam,
                             epsabs=0, epsrel=1e-12, limit=200)[0]
        cf = course.euclidean_bubble_cutoff(lam, 1.0)
        print(f"    Lambda/m = {lam:6.0f}: closed form {cf:.8f}, radial quadrature {num:.8f}")
        check(f"cutoff bubble at Lambda/m = {lam:g}", abs(cf - num) < 1e-10)
    h = 1e-3
    slope_cut = (course.euclidean_bubble_cutoff(1e3 * np.exp(h / 2), 1.0)
                 - course.euclidean_bubble_cutoff(1e3 * np.exp(-h / 2), 1.0)) / (2 * h)   # ln Lambda^2 changes by 2h
    eps = 1e-6
    slope_dim = (eps / 2) * special.gamma(eps / 2) / (16 * np.pi**2)               # d/d ln mu^2 of Gamma(eps/2)(4 pi mu^2/m^2)^(eps/2)/16pi^2
    print(f"  coefficient of ln Lambda^2: {slope_cut:.6f}; of ln mu^2 in dim. reg.: {slope_dim:.6f}; 1/16pi^2 = {1 / (16 * np.pi**2):.6f}")
    check_close("cutoff log coefficient = 1/16pi^2", r8(slope_cut), 1 / (16 * np.pi**2), 1e-7)
    check_close("dim-reg log coefficient = 1/16pi^2", r8(slope_dim), 1 / (16 * np.pi**2), 1e-8)

    print("  electron-loop vacuum polarization Pi(-Q^2):")
    print("      Q [GeV]     closed form     quadrature     leading log   LL - 5/3 (alpha/3pi)")
    for q in [1e-4, 1e-3, 1.0, course.M_Z_GEV]:
        cf = course.vacuum_polarization(q, me)
        quad = 2 * alpha / np.pi * integrate.quad(lambda x: x * (1 - x) * np.log1p(x * (1 - x) * (q / me) ** 2),
                                                  0, 1, epsabs=0, epsrel=1e-13)[0]
        ll = course.vacuum_polarization_leading_log(q, me)
        print(f"    {q:9.4g}   {cf:.7e}   {quad:.7e}   {ll:+.6e}   {ll - 5 * alpha / (9 * np.pi):+.6e}")
        check(f"Pi at Q = {q:g} GeV: closed form = quadrature", abs(cf - quad) < 1e-12 * quad)

    print("  1/alpha(Q = M_Z) from lepton loops:")
    e_ll = 1 / course.alpha_running(course.M_Z_GEV, [(me, -1, 1)])
    e_1l = 1 / course.alpha_running(course.M_Z_GEV, [(me, -1, 1)], leading_log=False)
    l_ll = 1 / course.alpha_running(course.M_Z_GEV)
    l_1l = 1 / course.alpha_running(course.M_Z_GEV, leading_log=False)
    print(f"    electron only: leading log {e_ll:.3f}, full one loop {e_1l:.3f}")
    print(f"    e + mu + tau:  leading log {l_ll:.3f}, full one loop {l_1l:.3f}")
    logs = sum(np.log(course.M_Z_GEV**2 / mf**2) for mf in m.values())
    check_close("1/alpha, leptons, leading log = 1/alpha - sum ln(M_Z^2/m^2)/3pi", r8(l_ll), 1 / alpha - logs / (3 * np.pi), 1e-5)
    check_close("1/alpha, leptons, one loop = LL + 3 x 5/(9 pi)", r8(l_1l), 1 / alpha - (logs - 5) / (3 * np.pi), 2e-3)
    check_close("1/alpha, electron only, one loop", r8(e_1l), 1 / alpha - (np.log(course.M_Z_GEV**2 / me**2) - 5 / 3) / (3 * np.pi), 1e-3)
    d_lep = 1 - alpha * l_1l
    d_had = 1 - alpha * 128.9 - d_lep
    print(f"    Delta alpha_lep = {d_lep:.5f}; measured 1/alpha(M_Z) = 128.9 needs Delta alpha_had = {d_had:.4f}")
    check("hadronic Delta alpha inferred in [0.027, 0.029] (dispersion analyses of R(s))", 0.027 < d_had < 0.029)

    print("  electron g - 2:  a_e through (alpha/pi)^n   minus measured (CODATA 2022)")
    a_meas = sc.physical_constants["electron mag. mom. anomaly"][0]
    for n in range(1, 5):
        a = course.electron_anomaly_qed(n)
        print(f"    n = {n}:   {a:.13f}   {a - a_meas:+.3e}")
    check_close("Schwinger a = alpha/2pi", course.electron_anomaly_qed(1), alpha / (2 * np.pi), 1e-15)
    check_close("C2 closed form vs the literature value -0.328478965579", course.electron_anomaly_c2(), -0.328478965579, 1e-12)
    vp = course.electron_anomaly_heavy_vp(m["mu"]) + course.electron_anomaly_heavy_vp(m["tau"])
    resid = a_meas - course.electron_anomaly_qed(4) - vp
    print(f"  mu and tau vacuum polarization: {vp:.3e}; remainder {resid:.2e} = {resid / a_meas * 1e9:.1f} ppb")
    check_close("(1/45)(m_e/m_mu)^2 vs the full two-loop coefficient 5.19738676e-7",
                r8(course.electron_anomaly_heavy_vp(m["mu"]) / (alpha / np.pi) ** 2), 5.19738676e-7, 1e-10)
    check("four QED orders agree with a_e to better than 5e-12", abs(course.electron_anomaly_qed(4) - a_meas) < 5e-12)

    exercise_answers()
    # 1. alpha at Q = 10 GeV from lepton loops (full one loop)
    a10 = 1 / course.alpha_running(10.0, leading_log=False)
    print(f"  1. 1/alpha(Q = 10 GeV), leptons, one loop: {a10:.3f}")
    pis = [2 * alpha / np.pi * integrate.quad(lambda x: x * (1 - x) * np.log1p(x * (1 - x) * 100 / mf**2),
                                              0, 1, epsabs=0, epsrel=1e-13)[0] for mf in m.values()]
    check_close("ex 1: 1/alpha(10 GeV) vs quadrature of the three loops", r8(a10), (1 - sum(pis)) / alpha, 1e-5)
    # 2. Uehling limit Q << m
    ratio = course.vacuum_polarization(1e-5, me) / (alpha * (1e-5 / me) ** 2 / (15 * np.pi))
    print(f"  2. Pi / (alpha Q^2/(15 pi m^2)) at Q = 0.02 m_e: {ratio:.5f}")
    check_close("ex 2: Uehling limit", r8(ratio), 1 - 3 / 28 * (1e-5 / me) ** 2, 1e-6)
    # 3. quark loops in leading log with assumed masses
    for label, masses in [("0.3, 0.3, 0.5, 1.5, 4.5", (0.3, 0.3, 0.5, 1.5, 4.5)),
                          ("0.0022, 0.0047, 0.095, 1.27, 4.18", (0.0022, 0.0047, 0.095, 1.27, 4.18))]:
        quarks = list(zip(masses, (2 / 3, -1 / 3, -1 / 3, 2 / 3, -1 / 3), (3,) * 5))
        da = 1 - alpha / course.alpha_running(course.M_Z_GEV, quarks)
        want = alpha / (3 * np.pi) * sum(3 * qf**2 * np.log(course.M_Z_GEV**2 / mf**2) for mf, qf, _ in quarks)
        print(f"  3. quark masses ({label}) GeV: Delta alpha_had = {da:.4f}   (leading log {want:.4f}; not a check)")
    # 4. ISR radiator at the B factory
    beta = course.isr_radiator(10.58)
    print(f"  4. radiator beta at sqrt(s) = 10.58 GeV: {beta:.4f}")
    # independent: the angular integral of the soft-photon (eikonal) factor of the two beams,
    # (alpha/4pi^2) int dOmega [2 p1.p2/((p1.n)(p2.n)) - m^2/(p1.n)^2 - m^2/(p2.n)^2], n = (1, n-hat),
    # done numerically in u = 1 - |cos theta| on a log scale (the peaks have width m^2/s)
    e_b = 10.58 / 2
    v = np.sqrt(1 - (me / e_b) ** 2)
    one_minus_v = (me / e_b) ** 2 / (1 + v)
    def eikonal(u):          # integrand at cos theta = 1 - u, plus its mirror at -(1 - u)
        a, b = one_minus_v + v * u, 2 - one_minus_v - v * u        # 1 - v c and 1 + v c
        return 2 * (2 * (1 + v * v) / (a * b) - (1 - v * v) / a**2 - (1 - v * v) / b**2)
    ang = integrate.quad(lambda y: eikonal(np.exp(y)) * np.exp(y), np.log(1e-30), 0.0,
                         epsabs=0, epsrel=1e-12, limit=400)[0]
    beta_eik = alpha / (4 * np.pi**2) * 2 * np.pi * ang
    check_close("ex 4: (2 alpha/pi)(ln(s/m_e^2) - 1) vs angular integral of the eikonal factor", r8(beta), r8(beta_eik), 1e-7)
    frac = beta * np.log(10.0)
    resummed = 0.1**beta - 0.01**beta                       # all-orders soft resummation, beta x^(beta-1) dx
    print(f"  4. fraction with 1% < omega/E < 10%: beta ln 10 = {frac:.3f} at first order; "
          f"resummed 0.1^beta - 0.01^beta = {resummed:.3f}   (arithmetic, not a check)")

def chapter_12():
    from scipy import constants as sc

    def r8(x):
        return float(f"{x:.8g}")

    mu, lam = 2.0, 0.5
    print(f"  O(N) potential -mu^2|phi|^2/2 + lam|phi|^4/4, mu = {mu}, lam = {lam}: minimize from a seeded start,")
    print("  then diagonalize the finite-difference Hessian there")
    for n in [1, 2, 3, 4]:
        vmin = course.mexican_hat_minimum(n, mu, lam, seed=n)
        m2 = course.mexican_hat_spectrum(n, mu, lam, seed=n)
        zeros = int(np.sum(np.abs(m2) < 1e-5))
        heavy = m2[np.abs(m2) >= 1e-5]
        print(f"    N = {n}: |v| = {np.linalg.norm(vmin):.8f}, massless modes {zeros}, "
              f"massive m^2 = {', '.join(f'{x:.6f}' for x in heavy)}")
        check(f"N = {n}: |v| = mu/sqrt(lam), N - 1 Goldstones, one m^2 = 2 mu^2",
              abs(np.linalg.norm(vmin) - mu / np.sqrt(lam)) < 1e-8 and zeros == n - 1
              and heavy.size == 1 and abs(heavy[0] - 2 * mu**2) < 1e-5)

    e, v = 0.3, 5.0
    m2 = course.gauge_boson_mass_matrix([e * np.eye(1)], [v / np.sqrt(2)])
    print(f"  Abelian Higgs, e = {e}, v = {v}: m_A = {np.sqrt(m2[0, 0]):.6f} (e v = {e * v})")
    check_close("Abelian Higgs photon mass = e v", r8(np.sqrt(m2[0, 0])), e * v, 1e-9)

    vev = course.electroweak_vev()
    print(f"  v = (sqrt2 G_F)^(-1/2) = {vev:.2f} GeV")
    check_close("v [GeV] from G_F = 1.1663787e-5 GeV^-2", r8(vev), 1 / np.sqrt(np.sqrt(2) * 1.1663787e-5), 1e-4)
    ew = course.electroweak_tree_level(1 / 128.9)
    sw2 = ew["sin2_theta_w"]
    print(f"  inputs alpha(M_Z) = 1/128.9, G_F, M_Z = {course.M_Z_GEV} GeV ->  sin^2 theta_W = {sw2:.4f}, "
          f"g = {ew['g']:.4f}, g' = {ew['g_prime']:.4f}")
    check_close("sin^2(2 theta_W) = 4 pi alpha/(sqrt2 G_F M_Z^2)", r8(4 * sw2 * (1 - sw2)),
                4 * np.pi / 128.9 / (np.sqrt(2) * 1.1663787e-5 * course.M_Z_GEV**2), 1e-7)
    m2 = course.gauge_boson_mass_matrix(ew["generators"], course.higgs_doublet_vacuum(vev))
    w, vecs = np.linalg.eigh(m2)
    masses = np.sqrt(np.clip(w, 0, None))
    print("  4x4 mass matrix of (W1, W2, W3, B) from |D Phi|^2: masses " + ", ".join(f"{x:.4f}" for x in masses) + " GeV")
    m_w, m_z = masses[1], masses[3]
    check("one massless state (the photon), W1 and W2 degenerate", masses[0] < 1e-4 and abs(masses[1] - masses[2]) < 1e-9)
    check_close("m_W = g v/2 [GeV]", r8(m_w), ew["g"] * vev / 2, 1e-5)
    check_close("m_Z reproduces the input M_Z [GeV]", r8(m_z), course.M_Z_GEV, 1e-5)
    rho = m_w**2 / (m_z**2 * (1 - sw2))
    print(f"  rho = m_W^2/(m_Z^2 cos^2 theta_W) = {rho:.8f}")
    check_close("rho = 1 at tree level", r8(rho), 1.0, 1e-9)
    photon = vecs[:, 0] * np.sign(vecs[3, 0])
    print(f"  photon = {photon[2]:.4f} W3 + {photon[3]:.4f} B   (sin theta_W = {np.sqrt(sw2):.4f}, cos = {np.sqrt(1 - sw2):.4f})")
    check("photon = sin(theta_W) W3 + cos(theta_W) B",
          np.allclose(photon, [0, 0, np.sqrt(sw2), np.sqrt(1 - sw2)], atol=1e-8))
    m_w_meas = sc.physical_constants["W to Z mass ratio"][0] * course.M_Z_GEV
    sw2_os = 1 - sc.physical_constants["W to Z mass ratio"][0] ** 2
    print(f"  measured m_W = {m_w_meas:.3f} GeV (tree level {m_w:.2f}, {100 * (m_w_meas / m_w - 1):.2f}% low); "
          f"on-shell sin^2 theta_W = {sw2_os:.4f}")
    check("tree-level m_W within 1% of the measured value", abs(m_w / m_w_meas - 1) < 0.01)
    m_w0 = course.electroweak_tree_level(sc.fine_structure)["m_w"]
    print(f"  with alpha(0) = 1/137.036 instead: m_W = {m_w0:.2f} GeV ({100 * (m_w0 / m_w_meas - 1):+.2f}%)")
    s2_0 = 4 * np.pi * sc.fine_structure / (np.sqrt(2) * 1.1663787e-5 * course.M_Z_GEV**2)
    check_close("m_W with alpha(0) = M_Z cos(theta_W) [GeV]", r8(m_w0),
                course.M_Z_GEV * np.sqrt(1 - (1 - np.sqrt(1 - s2_0)) / 2), 1e-5)
    check_close("on-shell sin^2 = 1 - (m_W/m_Z)^2 vs CODATA weak mixing angle", r8(sw2_os),
                sc.physical_constants["weak mixing angle"][0], 1e-3)
    dof_before = 4 + 4 * 2
    dof_after = 1 + 3 * 3 + 2
    print(f"  degrees of freedom: doublet 4 + four massless vectors 8 = {dof_before}; "
          f"h 1 + W+, W-, Z 9 + photon 2 = {dof_after} (counting, not a check)")

    exercise_answers()
    # 1. complex triplet with |phi|-only potential: O(6) -> O(5)
    m2_6 = course.mexican_hat_spectrum(6, mu, lam, seed=6)
    g6 = int(np.sum(np.abs(m2_6) < 1e-5))
    print(f"  1. complex triplet (O(6) -> O(5)): {g6} Goldstones = dim U(3) - dim U(2) = 9 - 4")
    check("ex 1: 5 Goldstones", g6 == 5 == 9 - 4)
    # 2. lambda and mu from m_h = 125.2 GeV
    m_h = 125.2
    lam_h, mu_h = m_h**2 / (2 * vev**2), m_h / np.sqrt(2)
    print(f"  2. m_h = {m_h} GeV: lambda = {lam_h:.4f}, mu = {mu_h:.2f} GeV")
    pot_h = lambda p: course.mexican_hat_potential(p, mu_h, lam_h)
    vmin_h = course.mexican_hat_minimum(4, mu_h, lam_h, seed=2)
    m2_h = np.linalg.eigvalsh(course.hessian_fd(pot_h, vmin_h, h=1e-2))
    check_close("ex 2: numerical minimum of the doublet potential sits at |phi| = v [GeV]",
                r8(np.linalg.norm(vmin_h)), r8(vev), 1e-5)
    check_close("ex 2: its radial mode has mass m_h [GeV]", r8(np.sqrt(m2_h[-1])), m_h, 1e-4)
    # 3. Q = T3 + Y leaves the vacuum invariant
    q_op = course.SIGMA_Z / 2 + 0.5 * course.SIGMA_0
    qphi = np.linalg.norm(q_op @ course.higgs_doublet_vacuum(vev))
    print(f"  3. |Q Phi_0| = {qphi:.1f}")
    check("ex 3: Q Phi_0 = 0", qphi == 0.0)
    # 4. Abelian Higgs mass ratio
    lam4 = 0.1
    v4 = course.mexican_hat_minimum(2, 1.0, lam4, seed=4)            # phi = (phi1 + i phi2)/sqrt2, mu = 1
    m_h4 = np.sqrt(course.mexican_hat_spectrum(2, 1.0, lam4, seed=4)[-1])
    m_a4 = np.sqrt(course.gauge_boson_mass_matrix([e * np.eye(1)], [np.linalg.norm(v4) / np.sqrt(2)])[0, 0])
    ratio = m_a4 / m_h4
    print(f"  4. e = {e}, lambda = {lam4}: m_A/m_h = {ratio:.4f}")
    check_close("ex 4: m_A/m_h from the mass matrix and the Hessian = e/sqrt(2 lambda)", r8(ratio), 0.3 / np.sqrt(0.2), 1e-7)


TITLES = [
    'Why Fields: Relativity, Causality and Natural Units',
    "Classical Field Theory and Noether's Theorem",
    'Canonical Quantization of the Free Scalar Field',
    'Causality, Propagators and the Feynman iε',
    "Interacting Fields, Wick's Theorem and Feynman Diagrams",
    'Scattering: The S-Matrix, LSZ and Cross Sections',
    'The Dirac Field',
    'The Electromagnetic Field and Photons',
    'Quantum Electrodynamics at Tree Level',
    'More QED Processes: Compton, Mott and Bhabha',
    'Radiative Corrections: Loops, Regularization and Running α',
    'Symmetry Breaking: Goldstone Bosons and the Higgs Mechanism',
]


def main() -> int:
    for n, title in enumerate(TITLES, start=1):
        print(f"\n=== Chapter {n} — {title}")
        globals()[f"chapter_{n}"]()
    print("\n=============================================")
    print(f" theory scorecard: {PASSED} / {TOTAL} checks passed")
    print("=============================================")
    return 0 if PASSED == TOTAL else 1


if __name__ == "__main__":
    sys.exit(main())
