#!/usr/bin/env python3
# ============================================================================
#  theory_examples.py — the worked examples of THEORY.md, self-checking
# ============================================================================
#
#  Every number quoted in THEORY.md is printed by this program, and every
#  example asserts its own result against an independent value (a closed
#  form, a second method, or a known constant); the process exits nonzero
#  on any failure. The course's functions come from aqm.py, the
#  module the notebooks use, so the notebooks compute what is checked here.
#
#  Run: make theory      (Python 3.10+, NumPy, SciPy; no Jupyter needed)
# ============================================================================

from __future__ import annotations

import math
import sys

import numpy as np

import aqm as course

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
    ln2 = math.log(2)

    def tiny(x):  # roundoff-level numbers depend on the BLAS: print a bound
        return "< 1e-14" if x < 1e-14 else f"{x:.1e}"

    # --- the singlet: reduced state, purity, entropy, Schmidt form
    psi = course.two_qubit_singlet()
    rho = course.pure_density_matrix(psi)
    rho_a = course.partial_trace(rho, [2, 2], keep=[0])
    s, _, _ = course.schmidt_decomposition(psi, (2, 2))
    print(f"singlet: Tr rho^2 = {course.purity(rho):.6f}, reduced state diag = "
          f"{np.real(np.diag(rho_a)).round(6).tolist()}, off-diagonal |.| {tiny(abs(rho_a[0, 1]))}")
    print(f"  reduced purity {course.purity(rho_a):.6f}, S(rho_A) = {course.von_neumann_entropy(rho_a):.6f} nats"
          f" = {course.von_neumann_entropy(rho_a, base=2):.6f} bit, Schmidt coefficients {s.round(8).tolist()}")
    check("reduced state of the singlet is I/2", np.allclose(rho_a, np.eye(2) / 2, atol=1e-15))
    check_close("S(rho_A) = ln 2", course.von_neumann_entropy(rho_a), ln2, 1e-12)
    check_close("Schmidt coefficients 1/sqrt 2", s[0], 1 / math.sqrt(2), 1e-12)

    # --- two ensembles, one density operator; mixture vs superposition
    zero, one = np.array([1, 0], complex), np.array([0, 1], complex)
    a = math.sqrt(3) / 2 * zero + 0.5 * one
    b = math.sqrt(3) / 2 * zero - 0.5 * one
    rho1 = course.ensemble_density_matrix([0.75, 0.25], [zero, one])
    rho2 = course.ensemble_density_matrix([0.5, 0.5], [a, b])
    print(f"ensembles {{|0>:3/4, |1>:1/4}} and {{|a>,|b>: 1/2 each}}: max |rho1 - rho2| "
          f"{tiny(np.max(np.abs(rho1 - rho2)))}")
    check("both ensembles give diag(3/4, 1/4)", np.allclose(rho1, rho2, atol=1e-15)
          and np.allclose(rho1, np.diag([0.75, 0.25]), atol=1e-15))
    plus = (zero + one) / math.sqrt(2)
    sx_mix = course.expectation(course.SIGMA_X, np.eye(2) / 2).real
    sx_sup = course.expectation(course.SIGMA_X, plus).real
    print(f"<sigma_x>: mixture of |0>,|1> {sx_mix:.6f}, superposition |+> {sx_sup:.6f}")
    check("mixture gives <sigma_x> = 0, superposition 1", abs(sx_mix) < 1e-15 and abs(sx_sup - 1) < 1e-15)

    # --- purification
    big = course.purify(np.diag([0.75, 0.25]))
    back = course.partial_trace(course.pure_density_matrix(big), [2, 2], keep=[0])
    check("purification traces back to diag(3/4, 1/4)", np.allclose(back, np.diag([0.75, 0.25]), atol=1e-15))

    # --- trine POVM and its Naimark dilation
    povm = course.trine_povm()
    v = course.naimark_isometry(povm)
    u = course.complete_to_unitary(v)
    p_povm = course.povm_probabilities(povm, zero)
    p_proj = np.abs(u @ np.concatenate([zero, [0]])) ** 2
    print(f"trine POVM: |sum E_k - I| {tiny(np.max(np.abs(sum(povm) - np.eye(2))))}, "
          f"V is {v.shape[0]}x{v.shape[1]}, |V^dag V - I| {tiny(np.max(np.abs(v.conj().T @ v - np.eye(2))))}, "
          f"|U^dag U - I| {tiny(np.max(np.abs(u.conj().T @ u - np.eye(3))))}")
    print(f"  input |0>: POVM probabilities {p_povm.round(6).tolist()}, "
          f"projective on U(|0>,0) {p_proj.round(6).tolist()}")
    check("trine POVM is complete", np.allclose(sum(povm), np.eye(2), atol=1e-14))
    check("Naimark V is an isometry and U unitary", np.allclose(v.conj().T @ v, np.eye(2), atol=1e-14)
          and np.allclose(u.conj().T @ u, np.eye(3), atol=1e-14))
    check("probabilities (2/3, 1/6, 1/6) both ways", np.allclose(p_povm, [2 / 3, 1 / 6, 1 / 6], atol=1e-14)
          and np.allclose(p_proj, [2 / 3, 1 / 6, 1 / 6], atol=1e-14))

    exercise_answers()
    # 1. Bloch vector (0.3, 0, 0.4)
    r = np.array([0.3, 0.0, 0.4])
    rq = course.density_from_bloch(r)
    lam = np.array([(1 + 0.5) / 2, (1 - 0.5) / 2])
    s_closed = float(-np.sum(lam * np.log(lam)))
    print(f"  1. purity {course.purity(rq):.6f}, eigenvalues {np.sort(np.linalg.eigvalsh(rq))[::-1].round(6).tolist()}, "
          f"S = {course.von_neumann_entropy(rq):.7f} nats")
    check_close("ex1 purity (1+|r|^2)/2", course.purity(rq), (1 + 0.25) / 2, 1e-14)
    check_close("ex1 entropy", course.von_neumann_entropy(rq), s_closed, 1e-13)
    check_close("ex1 entropy = 0.5623351", s_closed, 0.5623351, 5e-8)
    check("ex1 Bloch vector recovered", np.allclose(course.bloch_vector(rq), r, atol=1e-15))
    check("ex1 eigenvalues (1 +- |r|)/2", np.allclose(np.sort(np.linalg.eigvalsh(rq)), [0.25, 0.75], atol=1e-14))
    # 2. overlap of the two ensemble members
    ov = np.vdot(a, b).real
    print(f"  2. <a|b> = {ov:.6f}")
    check_close("ex2 <a|b> = 3/4 - 1/4", ov, 0.5, 1e-15)
    # 3. (|00> + |01> + |10>)/sqrt 3
    psi3 = np.array([1, 1, 1, 0], complex) / math.sqrt(3)
    s3, _, _ = course.schmidt_decomposition(psi3, (2, 2))
    phi = (1 + math.sqrt(5)) / 2
    l3 = np.array([(3 + math.sqrt(5)) / 6, (3 - math.sqrt(5)) / 6])
    e3 = course.entanglement_entropy(psi3, (2, 2))
    print(f"  3. Schmidt coefficients {s3.round(7).tolist()}, lambda = {(s3**2).round(7).tolist()}, "
          f"S = {e3:.7f} nats")
    check_close("ex3 s1 = phi/sqrt 3", s3[0], phi / math.sqrt(3), 1e-14)
    check_close("ex3 s2 = 1/(phi sqrt 3)", s3[1], 1 / (phi * math.sqrt(3)), 1e-14)
    check_close("ex3 entropy from (3 +- sqrt5)/6", e3, float(-np.sum(l3 * np.log(l3))), 1e-13)
    check_close("ex3 entropy = reduced-state entropy",
                course.von_neumann_entropy(course.partial_trace(course.pure_density_matrix(psi3), [2, 2], [0])),
                e3, 1e-13)
    # 4. two purifications related by a Hadamard on the ancilla
    p1 = np.kron(zero, zero) * math.sqrt(0.75) + np.kron(one, one) * 0.5
    p2 = (np.kron(a, zero) + np.kron(b, one)) / math.sqrt(2)
    had = np.array([[1, 1], [1, -1]]) / math.sqrt(2)
    print(f"  4. |(I x H) Psi1 - Psi2| {tiny(np.linalg.norm(course.kron(np.eye(2), had) @ p1 - p2))}")
    check("ex4 purifications related by I x H", np.allclose(course.kron(np.eye(2), had) @ p1, p2, atol=1e-15))
    # 5. trine POVM on |+>
    p5 = course.povm_probabilities(povm, plus)
    th = 2 * np.pi * np.arange(3) / 3
    print(f"  5. trine POVM on |+>: {p5.round(6).tolist()}")
    check("ex5 p_k = (1 + sin theta_k)/3", np.allclose(p5, (1 + np.sin(th)) / 3, atol=1e-14))
    # 6. accessible information of the trine ensemble
    trines = course.trine_states()
    i_trine = course.povm_mutual_information([1 / 3] * 3, trines, povm)
    i_anti = course.povm_mutual_information([1 / 3] * 3, trines, course.trine_povm(anti=True))
    rho_avg = course.ensemble_density_matrix([1 / 3] * 3, trines)
    chi = course.von_neumann_entropy(rho_avg, base=2)
    print(f"  6. I(trine POVM) = {i_trine:.7f} bit, I(anti-trine) = {i_anti:.7f} bit, Holevo chi = {chi:.7f} bit")
    check_close("ex6 trine POVM gives 1/3 bit", i_trine, 1 / 3, 1e-12)
    check_close("ex6 anti-trine gives log2(3/2)", i_anti, math.log2(1.5), 1e-12)
    check_close("ex6 Holevo chi = S(I/2) = 1 bit", chi, 1.0, 1e-12)
    # 7. Werner state
    w = course.werner_state(0.5)
    pt_min = np.min(np.linalg.eigvalsh(course.partial_transpose(w, (2, 2))))
    print(f"  7. Werner p = 1/2: purity {course.purity(w):.6f}, min eigenvalue of rho^T_B {pt_min:.6f}")
    check_close("ex7 purity (1 + 3p^2)/4", course.purity(w), (1 + 3 * 0.25) / 4, 1e-14)
    check_close("ex7 min eigenvalue (1 - 3p)/4", pt_min, (1 - 1.5) / 4, 1e-14)
    check("ex7 spectra: rho_W {(1+3p)/4, (1-p)/4 x3}, rho_W^T_B {(1-3p)/4, (1+p)/4 x3}",
          np.allclose(np.linalg.eigvalsh(w), [0.125, 0.125, 0.125, 0.625], atol=1e-14)
          and np.allclose(np.linalg.eigvalsh(course.partial_transpose(w, (2, 2))), [-0.125, 0.375, 0.375, 0.375],
                          atol=1e-14))
    edge = [np.min(np.linalg.eigvalsh(course.partial_transpose(course.werner_state(p), (2, 2))))
            for p in (1 / 3 - 1e-6, 1 / 3 + 1e-6)]
    check("ex7 partial transpose turns negative at p = 1/3", edge[0] > 0 > edge[1])
    check("ex7 Werner states are density matrices", all(course.is_density_matrix(course.werner_state(p))
                                                         for p in (0.0, 0.5, 1.0)))

def chapter_2():
    rng = np.random.default_rng(2)
    half = course.time_reversal_unitary(0.5)
    print(f"spin 1/2: U = -i sigma_y = {(np.real(half).round(12) + 0.0).tolist()}, "
          f"Theta^2 = U U* = {(np.real(np.diag(half @ half.conj())).round(12) + 0.0).tolist()}")
    check("Theta = -i sigma_y K for spin 1/2", np.allclose(half, -1j * course.SIGMA_Y, atol=1e-14))

    # --- Kramers: random Theta-invariant Hamiltonians
    systems = [
        ("spin 1/2 x 3 orbitals", course.kron(np.eye(3), half), -1),
        ("spin 3/2", course.time_reversal_unitary(1.5), -1),
        ("three spins 1/2", course.time_reversal_unitary(0.5, 0.5, 0.5), -1),
        ("spin 1 x 2 orbitals", course.kron(np.eye(2), course.time_reversal_unitary(1)), +1),
        ("two spins 1/2", course.time_reversal_unitary(0.5, 0.5), +1),
        ("spin 1", course.time_reversal_unitary(1), +1),
    ]
    samples = 200
    print(f"random Theta-invariant Hamiltonians, {samples} each (seed 2):")
    for name, u, sign in systems:
        theta2 = u @ u.conj()
        split, gap, inv = 0.0, np.inf, 0.0
        for _ in range(samples):
            h = course.random_time_reversal_invariant_hamiltonian(u, rng)
            inv = max(inv, np.max(np.abs(course.time_reverse_operator(u, h) - h)))
            e = np.linalg.eigvalsh(h)
            split = max(split, np.max(np.abs(course.kramers_pair_splittings(e)))) if e.size % 2 == 0 else split
            gap = min(gap, np.min(np.diff(e)))
        dim = u.shape[0]
        if sign < 0:
            print(f"  {name:22s} dim {dim}, Theta^2 = -1: largest pair splitting "
                  f"{'< 1e-12' if split < 1e-12 else f'{split:.2e}'} -> {dim // 2} Kramers doublets")
            check(f"{name}: Theta^2 = -1 and every level doubly degenerate",
                  np.allclose(theta2, -np.eye(dim), atol=1e-12) and split < 1e-12 and inv < 1e-13)
        else:
            print(f"  {name:22s} dim {dim}, Theta^2 = +1: smallest level spacing {gap:.3g} -> no degeneracy")
            check(f"{name}: Theta^2 = +1 and spectra nondegenerate",
                  np.allclose(theta2, np.eye(dim), atol=1e-12) and gap > 1e-4 and inv < 1e-13)

    # --- where it fails: Theta is not the matrix -i sigma_y
    lam = np.linalg.eigvals(half)
    vs = rng.normal(size=(1000, 2)) + 1j * rng.normal(size=(1000, 2))
    overlaps = [abs(np.vdot(v, course.apply_antiunitary(half, v))) / np.vdot(v, v).real for v in vs]
    print(f"matrix -i sigma_y has eigenvalues {sorted(np.round(lam.imag, 12).tolist())} (times i), "
          f"yet max |<v|Theta v>|/<v|v> over 1000 random v: {'< 1e-15' if max(overlaps) < 1e-15 else max(overlaps)}")
    check("eigenvalues of the matrix U are +-i", np.allclose(sorted(lam.imag), [-1, 1], atol=1e-14))
    check("Theta v is orthogonal to v for every spin-1/2 v (no eigenvectors)", max(overlaps) < 1e-15)

    exercise_answers()
    # 1. rotation by 2 pi
    r2pi = {j: np.real(np.diag(course.rotation_operator(j, (1, 2, 3), 2 * np.pi))).mean() for j in (0.5, 1, 1.5, 2)}
    print("  1. R(2 pi) = " + ", ".join(f"{v:+.6f} (j={j:g})" for j, v in r2pi.items()))
    check("ex1 R(2 pi) = (-1)^(2j)", all(np.allclose(course.rotation_operator(j, (1, 2, 3), 2 * np.pi),
                                                    (-1) ** int(2 * j) * np.eye(int(2 * j) + 1), atol=1e-12)
                                        for j in r2pi))
    # 2. Theta^2 = (-1)^(2j)
    t2 = {}
    for j in (0.5, 1, 1.5, 2):
        u = course.time_reversal_unitary(j)
        t2[j] = np.real(np.diag(u @ u.conj())).mean()
        _, jy, _ = course.angular_momentum_matrices(j)
        check(f"ex2 Theta^2 = exp(-2 pi i J_y) = (-1)^(2j) for j = {j:g}",
              np.allclose(u @ u.conj(), (-1) ** int(2 * j) * np.eye(int(2 * j) + 1), atol=1e-12)
              and np.allclose(np.imag(u), 0, atol=1e-12) and np.allclose(np.real(jy), 0))
    print("  2. Theta^2 = " + ", ".join(f"{v:+.6f} (j={j:g})" for j, v in t2.items()))
    # 3. Theta sigma Theta^-1 = -sigma; T-invariant 2x2 H is a constant
    flips = [np.allclose(course.time_reverse_operator(half, s), -s, atol=1e-14) for s in course.PAULI]
    h2 = course.random_time_reversal_invariant_hamiltonian(half, rng)
    print(f"  3. Theta sigma_k Theta^-1 = -sigma_k: {flips}; random invariant 2x2 H: "
          f"off-diagonal {'< 1e-15' if abs(h2[0, 1]) < 1e-15 else abs(h2[0, 1])}, "
          f"H11 - H22 {'< 1e-15' if abs(h2[0, 0] - h2[1, 1]) < 1e-15 else abs(h2[0, 0] - h2[1, 1])}")
    check("ex3 sigma is T-odd", all(flips))
    check("ex3 invariant spin-1/2 H is c I", abs(h2[0, 1]) < 1e-15 and abs(h2[0, 0] - h2[1, 1]) < 1e-15)
    # 4. parity selection rule on a grid (oscillator, hbar = m = omega = 1)
    x, hx = course.grid(1200, 24.0)
    _, psi = course.eigenstates(course.fd_hamiltonian(x**2 / 2, hx), k=3, h=hx)
    psi = psi * np.sign(psi[np.argmax(np.abs(psi), axis=0), range(3)])
    x01 = abs(np.sum(psi[:, 0] * x * psi[:, 1]) * hx)
    x02 = abs(np.sum(psi[:, 0] * x * psi[:, 2]) * hx)
    xx02 = abs(np.sum(psi[:, 0] * x**2 * psi[:, 2]) * hx)
    print(f"  4. grid oscillator: |<0|x|1>| = {x01:.6f}, |<0|x|2>| {'< 1e-10' if x02 < 1e-10 else x02}, "
          f"|<0|x^2|2>| = {xx02:.6f}")
    check_close("ex4 <0|x|1> = 1/sqrt 2", x01, 1 / math.sqrt(2), 1e-4)
    check("ex4 <0|x|2> = 0 by parity", x02 < 1e-10)
    check_close("ex4 <0|x^2|2> = 1/sqrt 2", xx02, 1 / math.sqrt(2), 1e-4)
    # 5. Heisenberg dimer
    hd = course.heisenberg_dimer(1.0)
    stot = [course.kron(s, np.eye(2)) / 2 + course.kron(np.eye(2), s) / 2 for s in course.PAULI]
    ed = np.linalg.eigvalsh(hd)
    print(f"  5. J S1.S2 (J = 1): eigenvalues {(np.round(ed, 6) + 0.0).tolist()}; "
          f"max |[H, S_tot]| {'< 1e-15' if max(np.max(np.abs(course.commutator(hd, s))) for s in stot) < 1e-15 else 'large'}")
    check("ex5 [H, S_tot] = 0", all(np.allclose(course.commutator(hd, s), 0, atol=1e-15) for s in stot))
    check("ex5 eigenvalues [S(S+1) - 3/2]/2: -3/4 once, 1/4 thrice",
          np.allclose(ed, [-0.75, 0.25, 0.25, 0.25], atol=1e-14))
    # 6. spin-1 zero-field splitting
    jx, jy, jz = course.angular_momentum_matrices(1)
    d_, e_ = 1.0, 0.2
    hz = d_ * jz @ jz + e_ * (jx @ jx - jy @ jy)
    u1 = course.time_reversal_unitary(1)
    ez = np.linalg.eigvalsh(hz)
    print(f"  6. D Sz^2 + E(Sx^2 - Sy^2), D = 1, E = 0.2: eigenvalues {(np.round(ez, 6) + 0.0).tolist()}")
    check("ex6 H is time-reversal invariant", np.allclose(course.time_reverse_operator(u1, hz), hz, atol=1e-14))
    check("ex6 eigenvalues 0, D - E, D + E", np.allclose(ez, [0, d_ - e_, d_ + e_], atol=1e-14))
    # 7. Theta-invariant (Cartesian) basis of spin 1
    m1, m0, mm1 = np.eye(3, dtype=complex)
    cart = [(m1 + mm1) / math.sqrt(2), 1j * m0, 1j * (m1 - mm1) / math.sqrt(2)]
    print(f"  7. spin 1: max |Theta v - v| over (|1>+|-1>)/sqrt2, i|0>, i(|1>-|-1>)/sqrt2: "
          f"{'< 1e-15' if max(np.max(np.abs(course.apply_antiunitary(u1, v) - v)) for v in cart) < 1e-15 else 'large'}")
    check("ex7 three Theta-invariant orthonormal vectors",
          all(np.allclose(course.apply_antiunitary(u1, v), v, atol=1e-15) for v in cart)
          and np.allclose(np.array(cart).conj() @ np.array(cart).T, np.eye(3), atol=1e-15))

def _ch03_racah_cg(j1, m1, j2, m2, big_j, big_m):
    """Racah's closed-form sum for ⟨j1 m1; j2 m2|J M⟩ — the independent check."""
    if abs(m1 + m2 - big_m) > 1e-9:
        return 0.0
    f = lambda x: math.factorial(int(round(x)))
    pre = math.sqrt((2 * big_j + 1) * f(big_j + j1 - j2) * f(big_j - j1 + j2) * f(j1 + j2 - big_j)
                    / f(j1 + j2 + big_j + 1))
    pre *= math.sqrt(f(big_j + big_m) * f(big_j - big_m) * f(j1 - m1) * f(j1 + m1) * f(j2 - m2) * f(j2 + m2))
    total = 0.0
    for k in range(0, int(round(j1 + j2 - big_j)) + 1):
        args = [j1 + j2 - big_j - k, j1 - m1 - k, j2 + m2 - k, big_j - j2 + m1 + k, big_j - j1 - m2 + k]
        if min(args) < -1e-9:
            continue
        total += (-1) ** k / (f(k) * math.prod(f(a) for a in args))
    return pre * total


def chapter_3():
    from scipy import constants as _sc

    def ms(j):
        return [j - k for k in range(int(round(2 * j)) + 1)]

    # --- the Clebsch–Gordan matrices: orthogonality and Racah's formula
    js = [0.5, 1, 1.5, 2]
    worst_orth, worst_racah, count = 0.0, 0.0, 0
    for j1 in js:
        for j2 in js:
            c, labels = course.coupled_basis(j1, j2)
            worst_orth = max(worst_orth, np.max(np.abs(c.T @ c - np.eye(c.shape[0]))))
            for col, (bj, bm) in enumerate(labels):
                for a, m1 in enumerate(ms(j1)):
                    for b, m2 in enumerate(ms(j2)):
                        worst_racah = max(worst_racah, abs(c[a * len(ms(j2)) + b, col]
                                                           - _ch03_racah_cg(j1, m1, j2, m2, bj, bm)))
                        count += 1
    print(f"CG matrices for j1, j2 in {{1/2, 1, 3/2, 2}}: max |C^T C - I| "
          f"{'< 1e-13' if worst_orth < 1e-13 else worst_orth}, max deviation from Racah's formula "
          f"{'< 1e-13' if worst_racah < 1e-13 else worst_racah} over {count} coefficients")
    check("CG matrices are orthogonal", worst_orth < 1e-13)
    check("diagonalized CGs equal Racah's closed form (Condon-Shortley phases)", worst_racah < 1e-13)
    sel = [((1, 1, 1, -1, 0, 0), 1 / math.sqrt(3)), ((1, 0, 1, 0, 0, 0), -1 / math.sqrt(3)),
           ((0.5, 0.5, 0.5, -0.5, 1, 0), 1 / math.sqrt(2)), ((1, 0, 0.5, 0.5, 1.5, 0.5), math.sqrt(2 / 3))]
    for args, want in sel:
        got = course.clebsch_gordan(*args)
        check_close("<{:g} {:g}; {:g} {:g}|{:g} {:g}>".format(*args), got, want, 1e-13)

    # --- where it fails: the order of coupling flips signs
    worst_swap = 0.0
    for j1, j2 in [(1, 0.5), (1.5, 1), (2, 1)]:
        c, labels = course.coupled_basis(j1, j2)
        for bj, bm in labels:
            for m1 in ms(j1):
                m2 = bm - m1
                if abs(m2) <= j2:
                    lhs = course.clebsch_gordan(j2, m2, j1, m1, bj, bm)
                    rhs = (-1) ** int(round(j1 + j2 - bj)) * course.clebsch_gordan(j1, m1, j2, m2, bj, bm)
                    worst_swap = max(worst_swap, abs(lhs - rhs))
    a_ = course.clebsch_gordan(1, 1, 0.5, -0.5, 0.5, 0.5)
    b_ = course.clebsch_gordan(0.5, -0.5, 1, 1, 0.5, 0.5)
    print(f"order of coupling: <1 1; 1/2 -1/2|1/2 1/2> = {a_:+.6f}, <1/2 -1/2; 1 1|1/2 1/2> = {b_:+.6f}")
    check("swap rule <j2 m2; j1 m1|J M> = (-1)^(j1+j2-J) <j1 m1; j2 m2|J M>", worst_swap < 1e-13)

    # --- Wigner–Eckart: L as a vector operator on 1 x 1/2
    lx, ly, lz = (course.kron(o, np.eye(2)) for o in course.angular_momentum_matrices(1))
    sx, sy, sz = (course.kron(np.eye(3), o) for o in course.angular_momentum_matrices(0.5))
    c, labels = course.coupled_basis(1, 0.5)
    lq = {q: c.T @ op @ c for q, op in course.spherical_components(lx, ly, lz).items()}
    reduced, spread = {}, 0.0
    for jp in (1.5, 0.5):
        for jj in (1.5, 0.5):
            ratios = []
            for q in (1, 0, -1):
                for a, (ja, ma) in enumerate(labels):
                    for b, (jb, mb) in enumerate(labels):
                        if ja == jp and jb == jj:
                            cg = course.clebsch_gordan(jj, mb, 1, q, jp, ma)
                            if abs(cg) > 1e-9:
                                ratios.append(lq[q][a, b].real / cg * math.sqrt(2 * jp + 1))
                            else:
                                spread = max(spread, abs(lq[q][a, b]))
            ratios = np.array(ratios)
            spread = max(spread, np.ptp(ratios))
            reduced[(jp, jj)] = ratios.mean()
    print("Wigner-Eckart for L on (l=1) x (s=1/2): <J'||L||J> = "
          + ", ".join(f"({jp:g},{jj:g}) {v:+.6f}" for (jp, jj), v in reduced.items())
          + f"; spread of the ratios {'< 1e-13' if spread < 1e-13 else spread}")
    check("<J' M'|L_q|J M> / CG is independent of M, M', q", spread < 1e-13)
    for jj in (1.5, 0.5):
        proj = (jj * (jj + 1) + 2 - 0.75) / (2 * jj * (jj + 1))      # <L.J>/J(J+1)
        check_close(f"<{jj:g}||L||{jj:g}> = (L.J/J(J+1)) sqrt(J(J+1)(2J+1))", reduced[(jj, jj)],
                    proj * math.sqrt(jj * (jj + 1) * (2 * jj + 1)), 1e-12)

    # --- Landé g by projection onto each J multiplet
    mu = c.T @ (lz + 2 * sz) @ c
    jzc = c.T @ (lz + sz) @ c
    for jj, l_, s_ in ((1.5, 1, 0.5), (0.5, 1, 0.5)):
        idx = [k for k, (ja, _) in enumerate(labels) if ja == jj]
        block, jblock = mu[np.ix_(idx, idx)], jzc[np.ix_(idx, idx)]
        g_num = np.real(np.diag(block)[0] / np.diag(jblock)[0])
        print(f"2P_{int(2 * jj)}/2: projected (L_z + 2 S_z) = g J_z with g = {g_num:.6f}; "
              f"Lande formula {course.lande_g_factor(jj, l_, s_):.6f}")
        check(f"2P_{int(2 * jj)}/2: L_z + 2S_z is proportional to J_z in the multiplet",
              np.allclose(block, g_num * jblock, atol=1e-13))
        check_close(f"g_J(2P_{int(2 * jj)}/2) numeric vs formula", g_num, course.lande_g_factor(jj, l_, s_), 1e-13)
    check_close("g_J(2P_3/2) = 4/3", course.lande_g_factor(1.5, 1, 0.5), 4 / 3, 1e-15)

    exercise_answers()
    # 1. singlet of two spin-1
    c11, lab11 = course.coupled_basis(1, 1)
    singlet = c11[:, lab11.index((0, 0))]
    print(f"  1. |0 0> of 1 x 1 in |m1 m2> = |1,-1>, |0,0>, |-1,1>: "
          f"{[round(float(singlet[k]), 6) for k in (2, 4, 6)]}")
    check("ex1 |00> = (|1,-1> - |0,0> + |-1,1>)/sqrt 3",
          np.allclose(singlet[[2, 4, 6]], np.array([1, -1, 1]) / math.sqrt(3), atol=1e-13))
    # 2. 1 x 1/2 states with M = 1/2
    vals = [course.clebsch_gordan(1, 1, 0.5, -0.5, 1.5, 0.5), course.clebsch_gordan(1, 0, 0.5, 0.5, 1.5, 0.5),
            course.clebsch_gordan(1, 1, 0.5, -0.5, 0.5, 0.5), course.clebsch_gordan(1, 0, 0.5, 0.5, 0.5, 0.5)]
    print(f"  2. |3/2,1/2>: {vals[0]:+.6f}|1,dn> {vals[1]:+.6f}|0,up>;  |1/2,1/2>: {vals[2]:+.6f}|1,dn> "
          f"{vals[3]:+.6f}|0,up>")
    check("ex2 coefficients sqrt(1/3), sqrt(2/3), sqrt(2/3), -sqrt(1/3)",
          np.allclose(vals, [math.sqrt(1 / 3), math.sqrt(2 / 3), math.sqrt(2 / 3), -math.sqrt(1 / 3)], atol=1e-13))
    # 3. order of coupling
    print(f"  3. <1/2 -1/2; 1 1|1/2 1/2> = {b_:+.6f}")
    check_close("ex3 swapped coefficient = -sqrt(2/3)", b_, -math.sqrt(2 / 3), 1e-13)
    # 4. a 3j symbol and its orthogonality
    w3 = course.wigner_3j(1, 1, 1, 1, -1, 0)
    norm = sum(course.wigner_3j(1, 1, 1, m1, -m1, 0) ** 2 for m1 in (1, 0, -1))
    print(f"  4. (1 1 1; 1 -1 0) = {w3:.6f}; sum over m1 of (1 1 1; m1 -m1 0)^2 = {norm:.6f}")
    check_close("ex4 3j = 1/sqrt 6", w3, 1 / math.sqrt(6), 1e-13)
    check_close("ex4 3j from Racah's formula", w3, _ch03_racah_cg(1, 1, 1, -1, 1, 0) / math.sqrt(3), 1e-13)
    check_close("ex4 orthogonality sum = 1/(2 j3 + 1)", norm, 1 / 3, 1e-13)
    # 5. projection theorem in |3/2, 1/2>
    k = labels.index((1.5, 0.5))
    lz_e, sz_e = (c.T @ lz @ c)[k, k].real, (c.T @ sz @ c)[k, k].real
    print(f"  5. in |3/2,1/2>: <L_z> = {lz_e:.6f}, <S_z> = {sz_e:.6f}; g(2P_1/2) = "
          f"{course.lande_g_factor(0.5, 1, 0.5):.6f}, g(2S_1/2) = {course.lande_g_factor(0.5, 0, 0.5):.6f}")
    check_close("ex5 <L_z> = 1/3", lz_e, 1 / 3, 1e-13)
    check_close("ex5 <S_z> = 1/6", sz_e, 1 / 6, 1e-13)
    check_close("ex5 g(2P_1/2) = 2/3", course.lande_g_factor(0.5, 1, 0.5), 2 / 3, 1e-15)
    check_close("ex5 g(2S_1/2) = 2", course.lande_g_factor(0.5, 0, 0.5), 2.0, 1e-15)
    # 6. Zeeman shift of 2P_3/2, m = 3/2, at 1 T
    mub = course.bohr_magneton_frequency()
    g_e = abs(_sc.physical_constants["electron g factor"][0])
    shift = course.lande_g_factor(1.5, 1, 0.5) * 1.5 * mub * 1.0
    shift_true = course.lande_g_factor(1.5, 1, 0.5, g_s=g_e) * 1.5 * mub
    print(f"  6. mu_B/h = {mub / 1e9:.6f} GHz/T; 2P_3/2 m=3/2 at 1 T: {shift / 1e9:.4f} GHz "
          f"(g_s = {g_e:.8f}: g_J = {course.lande_g_factor(1.5, 1, 0.5, g_s=g_e):.7f}, {shift_true / 1e9:.4f} GHz)")
    check_close("ex6 mu_B/h vs CODATA (GHz/T)", mub / 1e9, _sc.physical_constants["Bohr magneton in Hz/T"][0] / 1e9, 1e-6)
    check_close("ex6 shift = 2 mu_B B / h (GHz)", shift / 1e9, 2 * _sc.physical_constants["Bohr magneton in Hz/T"][0] / 1e9, 1e-5)
    check_close("ex6 g_J with real g_s = 1 + (g_s - 1)/3", course.lande_g_factor(1.5, 1, 0.5, g_s=g_e),
                1 + (g_e - 1) / 3, 1e-14)
    # 7. Wigner–Eckart ratio
    i_m, i_p, i_h = labels.index((1.5, -0.5)), labels.index((1.5, 1.5)), labels.index((1.5, 0.5))
    ratio_l = lq[-1][i_m, i_h].real / lq[1][i_p, i_h].real
    ratio_cg = course.clebsch_gordan(1.5, 0.5, 1, -1, 1.5, -0.5) / course.clebsch_gordan(1.5, 0.5, 1, 1, 1.5, 1.5)
    print(f"  7. <3/2,-1/2|L_-1|3/2,1/2> / <3/2,3/2|L_+1|3/2,1/2> = {ratio_l:.6f}; CG ratio {ratio_cg:.6f}")
    check_close("ex7 ratio of L elements = -2/sqrt 3", ratio_l, -2 / math.sqrt(3), 1e-12)
    check_close("ex7 ratio of CGs = -2/sqrt 3", ratio_cg, -2 / math.sqrt(3), 1e-12)

def chapter_4():
    from scipy import constants as _sc
    from scipy import integrate as _int
    from scipy import optimize as _opt

    # --- first order vs exact for a driven two-level system (hbar = 1)
    wfi = 1.0
    for v, detuning, t in ((0.01, 0.3, 10.0), (0.05, 0.0, math.pi / 2 / 0.05)):
        p1 = float(course.first_order_transition_probability(v, detuning, t))
        pex = float(course.two_level_exact_transition_probability(v, detuning, t))
        pnum = course.integrate_driven_two_level(v, wfi, wfi - detuning, t)
        print(f"V = {v}, Delta = {detuning}, t = {t:.4g}: first order {p1:.6f}, exact (Rabi) {pex:.6f}, "
              f"integrated TDSE {pnum:.6f}")
        check(f"Rabi formula = integrated TDSE to 1e-8 (Delta = {detuning})", abs(pex - pnum) < 1e-8)
    check_close("on resonance at Vt = pi/2 first order gives pi^2/4", p1, math.pi**2 / 4, 1e-12)

    # --- Fermi's golden rule: a level coupled to a discretized flat continuum
    n_lev, delta, vc = 801, 0.025, 0.03
    h = course.discretized_continuum_hamiltonian(n_lev, delta, vc)
    psi0 = np.zeros(n_lev + 1)
    psi0[0] = 1.0
    gamma = float(course.golden_rule_rate(vc, 1 / delta))
    t_h = 2 * math.pi / delta                                   # Heisenberg time
    t = np.linspace(0, 20, 201)
    tt = np.linspace(t_h - 5, t_h + 30, 3501)
    p_all = course.survival_probability(h, psi0, np.concatenate([t, [0.05], tt]))   # one diagonalization
    p, p_short, pr = p_all[:t.size], p_all[t.size], p_all[t.size + 1:]
    fit = t >= 2
    slope_fit, intercept_fit = np.polyfit(t[fit], np.log(p[fit]), 1)
    gamma_fit = -slope_fit
    c_edge = 2 * vc**2 / (delta**2 * ((n_lev - 1) / 2 + 0.5))     # finite-band renormalization
    gamma_band = gamma / (1 - c_edge)
    print(f"ladder: {n_lev} levels, spacing {delta}, V = {vc}: golden rule 2 pi V^2 rho = {gamma:.6f}, "
          f"fitted decay rate (t in [2, 20]) {gamma_fit:.6f} ({100 * (gamma_fit / gamma - 1):+.2f}%)")
    print(f"  finite-band correction Gamma/(1 - 4V^2/(delta B)) = {gamma_band:.6f}; "
          f"fit intercept ln Z^2 = {intercept_fit:.4f}, -2 ln(1 - 4V^2/(delta B)) = {-2 * math.log(1 - c_edge):.4f}")
    check_close("fitted rate vs golden rule (relative)", gamma_fit / gamma, 1.0, 0.01)
    check_close("fitted rate vs band-corrected golden rule (relative)", gamma_fit / gamma_band, 1.0, 2e-4)
    print(f"  t = 0.05: 1 - P = {1 - p_short:.6f}, quadratic N V^2 t^2 = {n_lev * vc**2 * 0.05**2:.6f}, "
          f"golden rule Gamma t = {gamma * 0.05:.6f}")
    check_close("short times are quadratic, not exponential", 1 - p_short, n_lev * vc**2 * 0.05**2, 3e-5)

    # --- sudden limit: tritium beta decay (Z = 1 -> 2)
    ov = course.hydrogenic_1s_overlap(1, 2)
    p11 = course.sudden_transition_probability(1, 1, 0, 2, 1)
    print(f"tritium -> 3He+: <1s,Z=2|1s,Z=1> = {ov:.6f}, P(1s) closed form {ov**2:.6f}, quadrature {p11:.6f}")
    check_close("overlap = 16 sqrt 2 / 27", ov, 16 * math.sqrt(2) / 27, 1e-15)
    check_close("P(1s) quadrature vs (16 sqrt2/27)^2", p11, ov**2, 1e-11)

    # --- spontaneous emission 2p -> 1s
    rad = course.radial_dipole_integral(1, 0, 2, 1)
    r_len = abs(rad) / math.sqrt(3) * course.A0       # |<1s|r|2p m>|, any m
    omega = 0.375 * course.HARTREE_EV * course.EV / course.HBAR
    a_rate = course.spontaneous_emission_rate(omega, r_len)
    a_closed = (2 / 3) ** 8 * course.ALPHA**5 * course.M_E * course.C_LIGHT**2 / course.HBAR
    print(f"2p -> 1s: radial integral {rad:.6f} a0 (closed 128 sqrt6/243 = {128 * math.sqrt(6) / 243:.6f}), "
          f"omega = {omega:.6e} rad/s")
    print(f"  A = {a_rate:.4e} s^-1, (2/3)^8 alpha^5 m c^2/hbar = {a_closed:.4e} s^-1, lifetime {1e9 / a_rate:.3f} ns")
    check_close("radial integral = 128 sqrt 6 / 243", abs(rad), 128 * math.sqrt(6) / 243, 1e-11)
    check_close("A vs closed form (relative)", a_rate / a_closed, 1.0, 1e-10)
    check_close("A = 6.27e8 s^-1 (units 1e8)", a_rate / 1e8, 6.27, 0.005)
    check_close("lifetime 1.60 ns", 1e9 / a_rate, 1.60, 0.005)

    exercise_answers()
    # 1. width and area of the sinc^2 line
    x_half = _opt.brentq(lambda x: math.sin(x) ** 2 / x**2 - 0.5, 0.5, 2.0)
    t1, v1 = 50.0, 0.01
    big_d = 400.0                                   # trapezoid on [-D, D] plus the tail 4V^2/D
    grid_d = np.linspace(-big_d, big_d, 2_000_001)
    area = float(_int.trapezoid(course.first_order_transition_probability(v1, grid_d, t1), grid_d)) + 4 * v1**2 / big_d
    print(f"  1. sin^2 x/x^2 = 1/2 at x = {x_half:.5f}: FWHM = {4 * x_half:.4f}/t; "
          f"area at V = {v1}, t = {t1}: {area:.6f} (2 pi V^2 t = {2 * math.pi * v1**2 * t1:.6f})")
    fd = np.linspace(0, 4 * x_half / t1, 2001)
    pl = course.first_order_transition_probability(v1, fd, t1)
    check_close("ex1 half maximum at Delta = 2x/t", float(course.first_order_transition_probability(
        v1, 2 * x_half / t1, t1)) / (v1 * t1) ** 2, 0.5, 1e-12)
    check("ex1 line falls monotonically to half height", bool(np.all(np.diff(pl[fd <= 2 * x_half / t1]) <= 0)))
    check_close("ex1 FWHM constant 5.5662", 4 * x_half, 5.5662, 1e-4)
    check_close("ex1 area = 2 pi V^2 t", area, 2 * math.pi * v1**2 * t1, 1e-8)
    # 2. when first order is 10% too high on resonance
    x10 = _opt.brentq(lambda x: x**2 / math.sin(x) ** 2 - 1.1, 0.1, 1.5)
    p_ex = float(course.two_level_exact_transition_probability(1.0, 0.0, x10))
    print(f"  2. P1/P = 1.1 at Vt = {x10:.4f} (series sqrt(0.3) = {math.sqrt(0.3):.4f}); exact P there {p_ex:.4f}")
    check_close("ex2 root satisfies (Vt)^2/sin^2(Vt) = 1.1",
                float(course.first_order_transition_probability(1.0, 0.0, x10)) / p_ex, 1.1, 1e-12)
    check_close("ex2 root near the series estimate", x10, math.sqrt(0.3), 0.02)
    check_close("ex2 exact P = sin^2(Vt)", p_ex, math.sin(x10) ** 2, 1e-14)
    # 3. Heisenberg time and the revival
    k = int(np.argmax(pr))
    print(f"  3. Heisenberg time 2 pi/delta = {t_h:.2f}; revival peak P = {pr[k]:.4f} at t = {tt[k]:.2f} "
          f"(picket fence: (2/e)^2 = {(2 / math.e) ** 2:.4f} at {t_h + 2 / gamma:.2f})")
    check_close("ex3 revival time 2 pi/delta + 2/Gamma", tt[k], t_h + 2 / gamma, 0.3)
    check_close("ex3 revival height (2/e)^2", pr[k], (2 / math.e) ** 2, 0.015)
    # 4. tritium: probability of 2s
    p21 = course.sudden_transition_probability(2, 1, 0, 2, 1)
    print(f"  4. P(2s) = {p21:.6f}, P(1s) + P(2s) = {p11 + p21:.6f}")
    check_close("ex4 P(2s) = 1/4", p21, 0.25, 1e-11)
    # 5. energy given to the electron
    r10 = lambda r: course.hydrogenic_radial_wavefunction(1, 0, r, 1.0)
    inv_r = _int.quad(lambda r: r10(r) ** 2 * r, 0, np.inf)[0]
    dr = lambda r: (r10(r + 1e-5) - r10(r - 1e-5)) / 2e-5
    kin = _int.quad(lambda r: 0.5 * dr(r) ** 2 * r**2, 1e-5, np.inf)[0]      # <T> = (1/2) int |R'|^2 r^2 dr
    e_new = kin - 2 * inv_r
    print(f"  5. <T> = {kin:.6f}, <1/r> = {inv_r:.6f}, <H'> = {e_new:.6f} hartree; above the He+ ground state -2: "
          f"{e_new + 2:.6f} hartree = {(e_new + 2) * course.HARTREE_EV:.4f} eV")
    check_close("ex5 <T> = Z^2/2", kin, 0.5, 1e-8)
    check_close("ex5 <1/r> = Z = 1", inv_r, 1.0, 1e-12)
    check_close("ex5 <H'> = -3/2", e_new, -1.5, 1e-8)
    check_close("ex5 mean excitation = 1/2 hartree in eV", (e_new + 2) * course.HARTREE_EV, 13.6057, 1e-4)
    # 6. natural linewidth, wavelength, reduced mass
    mu_ratio = course.M_P / (course.M_E + course.M_P)
    lam = 2 * math.pi * course.C_LIGHT / omega
    print(f"  6. A/2pi = {a_rate / (2 * math.pi) / 1e6:.2f} MHz, lambda = {lam * 1e9:.2f} nm (infinite mass); "
          f"reduced mass: A = {a_rate * mu_ratio:.4e} s^-1, lambda = {lam / mu_ratio * 1e9:.2f} nm")
    check_close("ex6 wavelength = 4/(3 R_inf) (nm)", lam * 1e9, 4 / (3 * _sc.Rydberg) * 1e9, 1e-6)
    check_close("ex6 A from omega -> (mu/m_e) omega, a0 -> (m_e/mu) a0 = (mu/m_e) A (rel)",
                course.spontaneous_emission_rate(omega * mu_ratio, r_len / mu_ratio) / (a_rate * mu_ratio), 1.0, 1e-12)
    # 7. sudden expansion of an infinite well, L = 1 -> 2
    n2 = 999
    x2, h2 = course.grid(n2, 2.0, centered=False)
    n1 = (n2 + 1) // 2 - 1                       # interior points of [0, 1]
    _, old = course.eigenstates(course.fd_hamiltonian(np.zeros(n1), h2), k=1, h=h2)
    _, new = course.eigenstates(course.fd_hamiltonian(np.zeros(n2), h2), k=2, h=h2)
    amp = [abs(np.sum(old[:, 0] * new[:n1, i]) * h2) for i in range(2)]
    print(f"  7. well 1 -> 2: P(n=1) = {amp[0] ** 2:.6f} (32/(9 pi^2) = {32 / (9 * math.pi**2):.6f}), "
          f"P(n=2) = {amp[1] ** 2:.6f}")
    check_close("ex7 P(n=1) = 32/(9 pi^2)", amp[0] ** 2, 32 / (9 * math.pi**2), 1e-5)
    check_close("ex7 P(n=2) = 1/2", amp[1] ** 2, 0.5, 1e-5)

def chapter_5():
    def sig(x, n=8):
        return float(f"{x:.{n}g}")

    def wrap(a):
        return float(np.angle(np.exp(1j * a)))

    # --- Landau–Zener: the time-dependent Schrödinger equation vs the formula ----
    print("Landau-Zener, H = (alpha t/2) sigma_z + V sigma_x, hbar = 1, alpha = 1,")
    print("t in [-80, 80], 160000 exact midpoint steps; P = upper adiabatic population:")
    print("     V    P numerical    exp(-2 pi V^2/alpha)")
    for v in (0.1, 0.3, 0.5):
        p_num = course.landau_zener_numerical(v, 1.0, t_max=80.0, n_steps=160000)
        p_lz = math.exp(-2 * math.pi * v**2)
        print(f"  {v:4.1f}    {p_num:.8f}     {p_lz:.8f}")
        check_close(f"V = {v}: integrated P = exp(-2 pi V^2/alpha)", sig(p_num), p_lz, 1e-5)

    # --- Berry phase on a cone: the gauge-invariant Bargmann product -------------
    theta = math.pi / 3
    print("spin 1/2 around the cone theta = pi/3 (solid angle Omega = pi):")
    print("     N    gamma_N       gamma_N + pi/2   error ratio")
    errors = []
    for n in (8, 16, 32, 64, 128):
        g = course.berry_phase_cone(theta, n)
        errors.append(g + math.pi / 2)
        ratio = f"{errors[-2] / errors[-1]:.3f}" if len(errors) > 1 else ""
        print(f"  {n:4d}   {g:+.8f}   {errors[-1]:+.3e}       {ratio}".rstrip())
    check_close("N = 128: gamma = -Omega/2 = -pi/2", sig(errors[-1] - math.pi / 2), -math.pi / 2, 3e-4)
    check_close("error ratio for N 64 -> 128 (O(1/N^2) => 4)", sig(errors[-2] / errors[-1], 4), 4.0, 0.01)

    # --- the dynamical phase hides the geometric one -----------------------------
    print("field rotating on the cone theta = pi/3, omega0 = 1, one period of the cyclic state:")
    print("  omega   dynamical      total arg<psi0|psi_T>  geometric   -pi(1-cos theta')  geometric + pi/2")
    for w in (0.1, 0.03, 0.01):
        total, dyn, geo, cos_tp = course.rotating_field_phases(1.0, w, theta)
        e_rot = 0.5 * math.sqrt(1 - 2 * w * math.cos(theta) + w * w)     # |omega0 n - omega z|/2
        cos_exact = (math.cos(theta) - w) / (2 * e_rot)
        aa = -math.pi * (1 - cos_exact)
        print(f"  {w:5.2f}  {dyn:+11.5f}   {total:+.6f}            {geo:+.6f}   {aa:+.6f}"
              f"          {geo + math.pi / 2:+.5f}")
        check_close(f"omega = {w}: total phase = pi - E'T (rotating frame)", sig(total, 6),
                    wrap(math.pi - e_rot * 2 * math.pi / w), 2e-5)
        check_close(f"omega = {w}: geometric = -pi(1 - cos theta') (Aharonov-Anandan)",
                    sig(geo, 6), aa, 2e-5)
    check_close("omega = 0.01: geometric -> -Omega/2 = -pi/2 up to pi omega sin^2(theta)",
                sig(geo + math.pi / 2, 4), -math.pi * 0.01 * math.sin(theta) ** 2, 1e-3)

    exercise_answers()
    # 1. Landau–Zener numbers
    p1 = math.exp(-2 * math.pi * 0.2**2 / 0.5)
    a_half = 2 * math.pi * 0.2**2 / math.log(2)
    print(f"  1. V = 0.2, alpha = 0.5: P = {p1:.4f}; P = 1/2 at alpha = {a_half:.4f}")
    check_close("1. P(V = 0.2, alpha = 0.5) by integration", sig(
        course.landau_zener_numerical(0.2, 0.5, t_max=160.0, n_steps=320000), 6), 0.6049, 5e-5)
    check_close("1. P = 1/2 at alpha = 2 pi V^2/ln 2 (integrated)", sig(
        course.landau_zener_numerical(0.2, a_half, t_max=160.0, n_steps=320000), 6), 0.5, 5e-5)
    check_close("1. alpha_1/2 = 0.3626", a_half, 0.3626, 5e-5)
    # 2. adiabaticity parameter at the crossing
    v, alpha = 0.5, 1.0
    e, vec = np.linalg.eigh(v * course.SIGMA_X)                      # H(0)
    hdot = 0.5 * alpha * course.SIGMA_Z
    eta = abs(np.vdot(vec[:, 0], hdot @ vec[:, 1])) / (e[1] - e[0]) ** 2
    print(f"  2. eta = |<-|dH/dt|+>|/(E+ - E-)^2 at t = 0: {eta:.4f} (hbar alpha/(8V^2) = "
          f"{alpha / (8 * v * v):.4f}); exp(-pi/(4 eta)) = {math.exp(-math.pi / (4 * eta)):.4f},"
          f" eta = 0.1: {math.exp(-math.pi / 0.4):.3e}")
    check_close("2. eta = alpha/(8V^2) = 0.5", eta, 0.5, 1e-14)
    check_close("2. exp(-pi/(4 eta)) = exp(-2 pi V^2/alpha) = 0.2079", math.exp(-math.pi / (4 * eta)),
                0.2079, 5e-5)
    check_close("2. eta = 0.1: P = 3.88e-4", math.exp(-math.pi / 0.4), 3.88e-4, 5e-7)
    # 3. spin j: gamma = -m Omega
    g_s1 = course.berry_phase_cone(theta, 400, j=1.0)
    g_half_eq = course.berry_phase_cone(math.pi / 2, 400)
    g_one_eq = course.berry_phase_cone(math.pi / 2, 400, j=1.0)
    print(f"  3. N = 400: spin 1 at theta = pi/3: {g_s1:+.5f}; equator: spin 1/2 {g_half_eq:+.5f},"
          f" spin 1 {round(g_one_eq, 5) + 0.0:+.5f}")
    check("3. spin 1, theta = pi/3: gamma = -Omega = -pi (mod 2 pi)", abs(wrap(g_s1 + math.pi)) < 1e-4)
    check("3. spin 1/2 on the equator: gamma = -pi = +pi (mod 2 pi)", abs(wrap(g_half_eq + math.pi)) < 1e-12)
    check("3. spin 1 on the equator: gamma = -2 pi = 0 (mod 2 pi)", abs(wrap(g_one_eq)) < 1e-12)
    # 4. gauge invariance of the Bargmann product
    rng = np.random.default_rng(5)
    loop = course.spin_half_along(theta, 2 * np.pi * np.arange(64) / 64)
    regauged = loop * np.exp(2j * np.pi * rng.random(64))[:, None]
    g0, g1 = course.berry_phase_bargmann(loop), course.berry_phase_bargmann(regauged)
    print(f"  4. N = 64 loop: gamma = {g0:+.8f}; after random phases on every state: {g1:+.8f}")
    check("4. random regauging leaves the Bargmann phase unchanged (1e-12)", abs(g0 - g1) < 1e-12)
    # 5. sudden vs adiabatic doubling of a box
    x = np.linspace(0, 1, 20001)
    f = np.sqrt(2) * np.sin(np.pi * x) * np.sin(np.pi * x / 2)        # sqrt(2/L) sqrt(1/L), L = 1
    overlap = float(np.sum((f[1:] + f[:-1]) / 2) * (x[1] - x[0]))
    print(f"  5. sudden L -> 2L: |<1'|1>|^2 = {overlap**2:.5f} (32/(9 pi^2) = {32 / (9 * math.pi**2):.5f});"
          " adiabatic: 1, E -> E/4")
    check_close("5. sudden ground-state probability 32/(9 pi^2) (trapezoid overlap)", sig(overlap**2, 7),
                32 / (9 * math.pi**2), 1e-6)
    check_close("5. 32/(9 pi^2) = 0.36025", 32 / (9 * math.pi**2), 0.36025, 5e-6)
    # 6. Aharonov–Bohm
    flux = 1e-3 * 1e-12                                                # 1 mT through 1 µm²
    phase = course.aharonov_bohm_phase(flux)
    period = 2 * math.pi * course.HBAR / (course.E_CHARGE * 1e-12)
    print(f"  6. 1 mT through 1 um^2: e Phi/hbar = {phase:.4f} rad; field period h/(eA) = "
          f"{period * 1e3:.4f} mT")
    check_close("6. phase = 2 pi Phi/(h/e), h/e = 4.135667696e-15 Wb (exact SI)", sig(phase, 8),
                2 * math.pi * flux / 4.135667696e-15, 1e-7)
    check_close("6. AB period h/(eA) = 4.1357 mT", period * 1e3, 4.1357, 5e-5)
    # 7. Chern numbers of the two-band lattice model d = (sin kx, sin ky, m + cos kx + cos ky)
    def d_of(m):
        return lambda kx, ky: (np.sin(kx), np.sin(ky), m + np.cos(kx) + np.cos(ky))

    def degree(m, n=400):                    # (1/4pi) ∫ d̂·(∂x d̂ × ∂y d̂), midpoint rule
        k = -np.pi + 2 * np.pi * (np.arange(n) + 0.5) / n
        kx, ky = np.meshgrid(k, k, indexing="ij")
        d = np.array(d_of(m)(kx, ky))
        dx = np.array([np.cos(kx), 0 * kx, -np.sin(kx)])
        dy = np.array([0 * kx, np.cos(ky), -np.sin(ky)])
        dens = np.einsum("i...,i...->...", d, np.cross(dx, dy, axis=0)) / np.linalg.norm(d, axis=0) ** 3
        return float(dens.sum() * (2 * np.pi / n) ** 2 / (4 * np.pi))

    cherns = {m: course.chern_number_lattice(d_of(m), n_k=40) for m in (-3, -1, 1, 3)}
    print("  7. lower-band Chern number, 40 x 40 plaquettes: "
          + ", ".join(f"m = {m:+d}: {round(c) + 0:+d}" for m, c in cherns.items()))
    for m, c in cherns.items():
        check_close(f"7. m = {m:+d}: C = -(degree of the map d-hat) = {-round(degree(m)):+d}",
                    round(c, 9) + 0.0, -round(degree(m), 6) + 0.0, 1e-9)

def chapter_6():
    from scipy import optimize, special

    def sig(x, n=8):
        return float(f"{x:.{n}g}")

    def square_well(k0, radius=1.0):
        """V = −K₀²/2 inside R (ħ = m = 1), the half value on the node at R."""
        def v(r):
            inside = np.where(r < radius, -0.5 * k0**2, 0.0)
            return np.where(np.abs(r - radius) < 1e-12, -0.25 * k0**2, inside)
        return v

    def yukawa(g, mu=1.0):
        return lambda r: g * np.exp(-mu * r) / np.where(r > 0, r, 1.0)

    # --- the radial solver against the square well's closed forms --------------
    d = course.radial_phase_shifts(square_well(1.0), 1.0, 3, r_max=20.0)
    kp = math.sqrt(2.0)                                   # k' = sqrt(k² + K0²), k = K0 = 1
    log_der = kp * special.spherical_jn(1, kp, True) / special.spherical_jn(1, kp)
    t1 = ((special.spherical_jn(1, 1.0, True) - log_der * special.spherical_jn(1, 1.0))
          / (special.spherical_yn(1, 1.0, True) - log_der * special.spherical_yn(1, 1.0)))
    print(f"square well K0 R = 1, kR = 1, Numerov h = 0.002: delta_0 = {d[0]:.7f}, delta_1 = {d[1]:.7f}")
    check_close("delta_0: tan(kR + delta) = (k/k') tan(k'R)", sig(d[0], 7),
                float(course.square_well_phase_shift(1.0, 1.0)), 1e-6)
    check_close("delta_1: matching j_1 inside to j_1, y_1 outside", sig(d[1], 7), math.atan(t1), 1e-6)

    # --- Yukawa: exact partial waves vs the first Born approximation ------------
    print("Yukawa V = g e^{-r}/r (hbar = m = mu = 1), k = 1, l <= 25:")
    print("     g     theta   dsigma/dOmega exact   Born     |  sigma: int|f|^2   (4pi/k)Im f(0)   Born")
    for g in (-0.1, -1.0):
        deltas = course.radial_phase_shifts(yukawa(g), 1.0, 25, r_max=30.0)
        amp = lambda th: course.partial_wave_amplitude(deltas, 1.0, th)
        s_quad = course.integrated_cross_section(amp)
        s_opt = 4 * math.pi * amp(0.0).imag
        s_born = 16 * math.pi * g**2 / (1.0 * (1.0 + 4.0))
        for th, name in ((0.0, "0"), (math.pi / 2, "90"), (math.pi, "180")):
            exact = abs(amp(th)) ** 2
            born = float(course.yukawa_born_amplitude(2 * math.sin(th / 2), g, 1.0) ** 2)
            tail = (f"  |  {s_quad:.6f}           {s_opt:.6f}         {s_born:.6f}" if name == "0" else "")
            print(f"  {g:5.1f}   {name:>4}      {exact:.6f}          {born:.6f}{tail}")
        check_close(f"g = {g}: optical theorem, int|f|^2 dOmega = (4 pi/k) Im f(0)", sig(s_quad, 8), s_opt,
                    1e-7 * s_opt)
        check_close(f"g = {g}: Born sigma by quadrature = 16 pi m^2 g^2/(mu^2(mu^2 + 4k^2))", sig(
            course.integrated_cross_section(lambda th: course.yukawa_born_amplitude(2 * np.sin(th / 2), g, 1.0)),
            8), s_born, 1e-7 * s_born)
        if g == -0.1:
            check("g = -0.1: Born within 15% of exact at 0, 90, 180 degrees", all(
                abs(abs(amp(t)) ** 2 / course.yukawa_born_amplitude(2 * math.sin(t / 2), g, 1.0) ** 2 - 1) < 0.15
                for t in (0.0, math.pi / 2, math.pi)))
        else:
            check("g = -1: Born off by more than a factor 2 at 180 degrees",
                  abs(amp(math.pi)) ** 2 / course.yukawa_born_amplitude(2.0, g, 1.0) ** 2 > 2)
    q = np.array([0.0, math.sqrt(2.0), 2.0])
    fb_num = course.born_amplitude(yukawa(-0.1), q)
    check("numerical Born integral = -2mg/(mu^2 + q^2) at q = 0, sqrt 2, 2 (1e-9)",
          np.abs(fb_num - course.yukawa_born_amplitude(q, -0.1, 1.0)).max() < 1e-9)

    # --- scattering length: exact, from the phase shift, and Born ----------------
    print("square-well scattering length a/R: closed form, -tan(delta_0)/k at kR = 0.001, Born -K0^2 R^2/3")
    for k0 in (0.1, 1.0, 1.5):
        a_exact = float(course.square_well_scattering_length(k0))
        d0 = course.radial_phase_shifts(square_well(k0), 1e-3, 0, r_max=20.0)[0]
        a_num = -math.tan(d0) / 1e-3
        print(f"  K0 R = {k0:3.1f}:  {a_exact:+.6f}   {a_num:+.6f}   {-k0**2 / 3:+.6f}")
        check_close(f"K0 R = {k0}: a from the radial solver at k = 0.001", sig(a_num, 6), a_exact,
                    5e-5 + 1e-5 * abs(a_exact))

    # --- the hard sphere: 4 pi a^2 at low energy, 2 pi a^2 at high --------------
    print("hard sphere: sigma/(pi a^2) = (4/(ka)^2) sum (2l+1) sin^2 delta_l, l <= ka + 3(ka)^(1/3) + 15")
    print("      ka      sigma/(pi a^2)   (sigma/(2 pi a^2) - 1)(ka)^(2/3)")
    excess = {}
    for ka in (0.01, 0.1, 1.0, 10.0, 100.0, 1000.0):
        l_max = int(ka + 3 * ka ** (1 / 3) + 15)
        s = course.partial_wave_cross_section(course.hard_sphere_phase_shifts(ka, l_max), ka) / math.pi
        excess[ka] = (s / 2 - 1) * ka ** (2 / 3)
        print(f"  {ka:7g}    {s:.6f}         {excess[ka]:.4f}")
        if ka == 0.01:
            check_close("ka = 0.01: sigma -> 4 pi a^2 (1 - (ka)^2/3)", sig(s, 8), 4 * (1 - ka**2 / 3), 1e-7)
        if ka == 1000.0:
            check_close("ka = 1000: sigma -> 2 pi a^2 (within 1%)", sig(s, 6), 2.0, 0.01 * 2)
    check("the excess over 2 pi a^2 falls like (ka)^(-2/3): scaled excess flat to 2% from 100 to 1000",
          abs(excess[1000.0] / excess[100.0] - 1) < 0.02)

    exercise_answers()
    # 1. Rutherford, alpha on gold at 5 MeV
    e2 = course.ALPHA * course.HBARC_MEV_FM                             # MeV fm
    ruth = float(course.rutherford_cross_section(math.pi / 2, 2 * 79 * e2, 5.0))
    m_alpha = 3727.379                                                  # MeV, alpha-particle mass
    k_fm = math.sqrt(2 * m_alpha * 5.0) / course.HBARC_MEV_FM           # 1/fm (nonrelativistic)
    mu_tiny = 1e-6                                                      # 1/fm
    born = float(course.yukawa_born_amplitude(2 * k_fm * math.sin(math.pi / 4), 2 * 79 * e2, mu_tiny,
                                              mass=m_alpha, hbar=course.HBARC_MEV_FM) ** 2)
    print(f"  1. alpha + Au, 5 MeV, 90 deg: e^2 = {e2:.6f} MeV fm, dsigma/dOmega = {ruth:.1f} fm^2/sr"
          f" = {ruth / 100:.3f} b/sr; head-on closest approach {2 * 79 * e2 / 5:.1f} fm")
    check_close("1. Yukawa Born with mu -> 0 reproduces Rutherford (fm^2/sr)", sig(born, 8), ruth, 1e-4)
    check_close("1. 517.6 fm^2/sr", ruth, 517.6, 0.05)
    check_close("1. d = Z1 Z2 e^2/E = 45.5 fm", 2 * 79 * e2 / 5, 45.5, 0.05)
    # 2. Born total cross section of the Yukawa potential (worked above for g = -0.1)
    s2 = 16 * math.pi * 0.01 / 5
    print(f"  2. g = -0.1, mu = k = 1: sigma_Born = {s2:.5f}")
    check_close("2. sigma_Born = 0.10053", s2, 0.10053, 5e-6)
    # 3. the optical theorem at second order
    ratios = []
    for g in (-0.1, -0.01):
        deltas = course.radial_phase_shifts(yukawa(g), 1.0, 20, r_max=30.0)
        im_f0 = course.partial_wave_amplitude(deltas, 1.0, 0.0).imag
        ratios.append(im_f0 / (16 * math.pi * g**2 / 5 / (4 * math.pi)))
    print(f"  3. Im f(0) / (k sigma_Born/4 pi): g = -0.1: {ratios[0]:.4f}, g = -0.01: {ratios[1]:.4f}")
    check_close("3. g = -0.01: Im f(0) = k sigma_Born/(4 pi) to O(g)", sig(ratios[1], 4), 1.0, 0.01)
    check("3. the deviation shrinks ~10x when g does", 6 < (ratios[0] - 1) / (ratios[1] - 1) < 14)
    # 4. hard sphere at ka = 0.1
    d_hs = course.hard_sphere_phase_shifts(0.1, 3)
    s_hs = course.partial_wave_cross_section(d_hs, 0.1) / math.pi
    print(f"  4. ka = 0.1: delta_0 = {d_hs[0]:.6f}, delta_1 = {d_hs[1]:.4e} (-(ka)^3/3 = {-1e-3 / 3:.4e}),"
          f" sigma/(pi a^2) = {s_hs:.5f}")
    check_close("4. delta_0 = -ka", d_hs[0], -0.1, 1e-12)
    check_close("4. delta_1 = -(ka)^3/3 to O((ka)^5)", d_hs[1], -1e-3 / 3, 3e-6)
    x = 0.1
    t1_closed = (math.sin(x) / x**2 - math.cos(x) / x) / (-math.cos(x) / x**2 - math.sin(x) / x)
    check_close("4. sigma/(pi a^2) = [4 sin^2(ka) + 12 sin^2(delta_1)]/(ka)^2, j_1, y_1 closed forms",
                sig(s_hs, 6), (4 * math.sin(x) ** 2 + 12 * math.sin(math.atan(t1_closed)) ** 2) / x**2, 2e-5)
    # 5. a shallow bound state: K0 R = 1.6
    a16 = float(course.square_well_scattering_length(1.6))
    kappa = optimize.brentq(lambda x: math.sqrt(1.6**2 - x**2) / math.tan(math.sqrt(1.6**2 - x**2)) + x,
                            1e-6, 0.5)
    print(f"  5. K0 R = 1.6: a = {a16:.3f} R; bound state kappa R = {kappa:.5f} (R/a = {1 / a16:.5f}),"
          f" E_B = {-kappa**2 / 2:.4e} vs -1/(2a^2) = {-1 / (2 * a16**2):.4e}")
    check_close("5. a(K0 R = 1.6) = 22.395 R", a16, 22.395, 5e-4)
    check_close("5. kappa ~ 1/a to 5%", kappa * a16, 1.0, 0.05)
    # 6. low-energy neutron-proton scattering
    a_s, a_t = -23.7, 5.42                                              # fm
    s_np = math.pi * (3 * a_t**2 + a_s**2) / 100                        # barn
    print(f"  6. n-p: sigma = pi(3 a_t^2 + a_s^2) = {s_np:.1f} b (triplet part {3 * math.pi * a_t**2 / 100:.2f} b)")
    check_close("6. sigma_np = 4 pi (3/4 a_t^2 + 1/4 a_s^2) = 20.4 b", s_np, 20.4, 0.05)
    # 7. Ramsauer–Townsend: an attractive well with a = 0
    root = optimize.brentq(lambda x: math.tan(x) - x, 4.0, 4.6)
    d_rt = course.radial_phase_shifts(square_well(root), 1e-3, 1, r_max=20.0)
    k7 = 1e-3                                    # closed-form matching (the Numerov phases carry ~1e-8 error)
    kp7 = math.sqrt(k7**2 + root**2)
    d0_cf = float(course.square_well_phase_shift(k7, root))
    jn, yn = special.spherical_jn, special.spherical_yn
    t1_cf = ((k7 * jn(1, k7, True) * jn(1, kp7) - kp7 * jn(1, k7) * jn(1, kp7, True))
             / (k7 * yn(1, k7, True) * jn(1, kp7) - kp7 * yn(1, k7) * jn(1, kp7, True)))
    d1_cf = math.atan(t1_cf)
    s7 = (math.sin(d0_cf) ** 2 + 3 * math.sin(d1_cf) ** 2) / k7**2    # sigma/(4 pi R^2)
    p_share = 3 * math.sin(d1_cf) ** 2 / k7**2 / s7
    print(f"  7. tan(K0 R) = K0 R at K0 R = {root:.4f}; closed-form matching at kR = 0.001: delta_0 = {d0_cf:+.3e}"
          f" (mod pi), delta_1 = {d1_cf:+.3e}, sigma/(4 pi R^2) = {s7:.2e}, p-wave share {p_share:.3f}")
    check_close("7. first nonzero root of tan x = x: 4.4934", root, 4.4934, 5e-5)
    check_close("7. delta_0 = (kR)^3/6 at leading order (rel)", d0_cf / (k7**3 / 6), 1.0, 1e-5)
    check_close("7. delta_1 = -(kR)^3/3 at leading order (rel)", d1_cf / (-k7**3 / 3), 1.0, 1e-5)
    check_close("7. p-wave share of sigma = 12/13", p_share, 12 / 13, 1e-5)
    check("7. at that depth the s wave is transparent: |a| < 1e-3 R",
          abs(math.tan(d_rt[0]) / 1e-3) < 1e-3)

def chapter_7():
    from scipy import special

    def sig(x, n=8):
        return float(f"{x:.{n}g}")

    # --- Bohr–Sommerfeld with the Maslov ½: oscillator and quartic ---------------
    ho = course.bohr_sommerfeld_energies(lambda x: 0.5 * np.asarray(x) ** 2, 6, 0.0, -20.0, 20.0)
    dev = np.abs(ho - (np.arange(6) + 0.5)).max()
    print(f"V = x^2/2 (hbar = m = omega = 1): Bohr-Sommerfeld E_0..E_5 = "
          + " ".join(f"{e:.10f}" for e in ho[:3]) + " ...")
    check("oscillator: oint p dx = 2 pi (n + 1/2) gives n + 1/2 exactly (1e-12)", dev < 1e-12)

    quartic = lambda x: np.asarray(x) ** 4
    n_max = 21
    wkb = course.bohr_sommerfeld_energies(quartic, n_max, 0.0, -5.0, 5.0)
    exact = course.grid_energies(quartic, 12.0, 3000, n_max)
    integral = special.gamma(0.25) * special.gamma(1.5) / (4 * special.gamma(1.75))  # ∫₀¹√(1−u⁴)du
    closed = (np.pi * (np.arange(n_max) + 0.5) / (2 * math.sqrt(2) * integral)) ** (4 / 3)
    print("V = x^4: exact (grid, h = 0.004 and 0.002, Richardson) vs Bohr-Sommerfeld:")
    print("    n    exact          WKB            rel. error    rel. error x (n + 1/2)^2")
    for n in (0, 1, 2, 5, 10, 20):
        rel = (wkb[n] - exact[n]) / exact[n]
        print(f"   {n:2d}   {exact[n]:12.7f}   {wkb[n]:12.7f}   {rel:+.3e}    {rel * (n + 0.5) ** 2:+.4f}")
    check_close("grid E_0 = 2^(-2/3) x 1.0603620905 (ground state of p^2 + x^4)", sig(exact[0], 9),
                2 ** (-2 / 3) * 1.0603620904841829, 2e-8)
    check("numerical Bohr-Sommerfeld = closed form [pi(n + 1/2)/(2 sqrt2 I)]^(4/3) (1e-11)",
          np.abs(wkb - closed).max() < 1e-11)
    rel10 = (wkb[10] - exact[10]) / exact[10] * 10.5**2
    rel20 = (wkb[20] - exact[20]) / exact[20] * 20.5**2
    check_close("relative error falls like (n + 1/2)^-2: scaled error n = 20 vs n = 10", sig(rel20 / rel10, 4),
                1.0, 0.01)

    # --- double-well tunneling splitting -----------------------------------------
    print("double well V = (x^2 - a^2)^2/(8a^2), omega = 1: splitting E_1 - E_0")
    print("    a    S_0      exact          instanton      naive WKB      exact/instanton")
    for a in (2.0, 3.0, 4.0, 5.0):
        lev = course.grid_energies(lambda x: course.double_well_potential(x, a), 2 * a + 16, 3000, 2)
        split = lev[1] - lev[0]
        inst = course.double_well_splitting_instanton(a)
        s0 = 2 * a * a / 3
        naive = f"{course.double_well_splitting_wkb(a):.6e}" if a > 2 else "  (E = top) "
        print(f"   {a:3.1f}  {s0:6.3f}   {split:.6e}   {inst:.6e}   {naive}   {split / inst:.4f}")
        if a == 5.0:
            check_close("a = 5: exact/instanton = 1 - 71/(72 S_0) + O(S_0^-2)", sig(split / inst, 6),
                        1 - 71 / (72 * s0), 5e-3)
    a40, s40 = 40.0, 2 * 40.0**2 / 3                         # both splittings underflow: compare logs
    x0 = math.sqrt(a40**2 - math.sqrt(8 * a40**2 * 0.5))
    theta40 = course.wkb_action(lambda x: course.double_well_potential(x, a40), 0.5, -x0, x0,
                                n_nodes=400, forbidden=True)
    ratio40 = math.exp(s40 - theta40 - math.log(math.pi) - math.log(4 * a40 / math.sqrt(math.pi)))
    print(f"  a = 40 (S_0 = 1066.7): naive WKB / instanton = {ratio40:.5f}; sqrt(e/pi) = "
          f"{math.sqrt(math.e / math.pi):.5f}")
    check_close("the textbook WKB prefactor is off by sqrt(e/pi) as S_0 -> infinity", sig(ratio40, 6),
                math.sqrt(math.e / math.pi), 1e-3)

    # --- alpha decay: the Gamow factor and Geiger–Nuttall -----------------------
    year = 365.25 * 86400
    emitters = [("Th-232", 88, 228, 4.082, 1.405e10 * year), ("U-238", 90, 234, 4.270, 4.468e9 * year),
                ("Ra-226", 86, 222, 4.871, 1600 * year), ("Po-210", 82, 206, 5.407, 138.376 * 86400),
                ("Rn-222", 84, 218, 5.590, 3.8235 * 86400), ("Po-214", 82, 210, 7.833, 164.3e-6)]
    print("alpha decay, R = 1.2 (A_d^(1/3) + 4^(1/3)) fm, assault rate v/(2R):")
    print("  nucleus   Q/MeV   Z_d/sqrt(Q)   2G/ln10   log10 t1/2: model   measured")
    gaps, measured = [], []
    for name, z, a_d, q, t_half in emitters:
        mu = 4 * a_d * 931.494 / (4 + a_d)
        radius = 1.2 * (a_d ** (1 / 3) + 4 ** (1 / 3))
        two_g = course.gamow_exponent(2, z, q, radius, mu)
        model = course.alpha_decay_log10_half_life(z, a_d, q)
        gaps.append(model - math.log10(t_half))
        measured.append(math.log10(t_half))
        print(f"  {name:7s}  {q:6.3f}    {z / math.sqrt(q):7.3f}     {two_g / math.log(10):6.2f}"
              f"       {model:+7.2f}        {math.log10(t_half):+7.2f}")
        if name == "U-238":
            e2 = course.ALPHA * course.HBARC_MEV_FM
            b = 2 * z * e2 / q
            num = 2 * course.wkb_action(lambda r: 2 * z * e2 / np.asarray(r), q, radius, b,
                                        mass=mu, hbar=course.HBARC_MEV_FM, n_nodes=400, forbidden=True)
            check_close("U-238: 2G closed form = Gauss-Legendre barrier integral", sig(two_g, 8), num, 1e-6)
    span = max(measured) - min(measured)
    print(f"  measured half-lives span {span:.1f} decades; model - measured within "
          f"{min(gaps):+.2f} .. {max(gaps):+.2f}")
    others = [abs(g) for (nm, *_), g in zip(emitters, gaps) if nm != "Po-210"]
    print(f"  without Po-210 (N = 126): |model - measured| <= {max(others):.2f}")
    check("one Gamow factor spans 21 decades of half-life: five within 0.5 decade, Po-210 within 1.7",
          span > 21 and max(others) < 0.5 and abs(gaps[3]) < 1.7)

    exercise_answers()
    # 1. where WKB fails near a linear turning point (hbar = m = F = 1)
    x_fail = 0.5
    lam_dot = 1.0 / (2 * x_fail) ** 1.5                     # |d(hbar/p)/dx| = hbar m F/p^3
    airy_len = (1 / 2) ** (1 / 3)
    print(f"  1. |d lambda-bar/dx| = 1 at |x| = {x_fail} (Airy length (hbar^2/2mF)^(1/3) = {airy_len:.4f})")
    check_close("1. |d lambda-bar/dx| = 1 at |x| = 1/2", lam_dot, 1.0, 1e-15)
    check_close("1. Airy length 0.7937", airy_len, 0.7937, 5e-5)
    # 2. Langer-corrected hydrogen
    worst = 0.0
    for l in range(3):
        langer = lambda r, l=l: -1 / np.asarray(r) + (l + 0.5) ** 2 / (2 * np.asarray(r) ** 2)
        e = course.bohr_sommerfeld_energies(langer, 3, (l + 0.5) ** 2, 1e-8, 1e5)
        worst = max(worst, np.abs(e + 0.5 / (np.arange(3) + l + 1) ** 2).max())
    print(f"  2. Langer (l + 1/2)^2, n_r = 0..2, l = 0..2: max |E_BS + 1/(2n^2)| "
          f"{'below' if worst < 1e-10 else 'ABOVE'} 1e-10 hartree")
    check("2. radial Bohr-Sommerfeld with Langer's l(l+1) -> (l+1/2)^2 is exact for hydrogen", worst < 1e-10)
    # 3. the quartic WKB constants
    c_wkb = (math.pi / (2 * math.sqrt(2) * integral)) ** (4 / 3)
    print(f"  3. I = int_0^1 sqrt(1 - u^4) du = {integral:.5f}, E_n ~ {c_wkb:.5f} (n + 1/2)^(4/3);"
          f" n = 0: {wkb[0]:.4f} vs {exact[0]:.4f} ({(wkb[0] - exact[0]) / exact[0]:+.1%})")
    check_close("3. I = Gamma(1/4)^2/(6 sqrt(2 pi)) = 0.87402", integral,
                special.gamma(0.25) ** 2 / (6 * math.sqrt(2 * math.pi)), 1e-14)
    check_close("3. c = 1.37651", c_wkb, 1.37651, 5e-6)
    check_close("3. n = 0 relative error -18.2%", sig((wkb[0] - exact[0]) / exact[0], 4), -0.182, 5e-4)
    # 4. Morse: exact Bohr–Sommerfeld
    d_morse = 10.0
    morse = lambda x: d_morse * (1 - np.exp(-np.asarray(x))) ** 2
    bs_m = course.bohr_sommerfeld_energies(morse, 4, 0.0, -3.0, 60.0, e_max=d_morse)
    grid_m = course.grid_energies(lambda x: morse(np.asarray(x) + 16.0), 40.0, 3000, 5)
    w0 = math.sqrt(2 * d_morse)
    formula = w0 * (np.arange(4) + 0.5) - w0**2 * (np.arange(4) + 0.5) ** 2 / (4 * d_morse)
    print("  4. Morse D = 10, a = 1: E_n = " + ", ".join(f"{e:.4f}" for e in bs_m)
          + f"; bound states n < sqrt(2D) - 1/2 = {w0 - 0.5:.3f}; grid E_4 = {grid_m[4]:.3f} > D")
    check("4. Bohr-Sommerfeld = omega(n + 1/2) - omega^2 (n + 1/2)^2/(4D) (1e-10)",
          np.abs(bs_m - formula).max() < 1e-10)
    check("4. grid eigenvalues agree (1e-6)", np.abs(grid_m[:4] - formula).max() < 1e-6)
    check("4. four bound states: the grid's fifth level lies above D", grid_m[4] > d_morse)
    # 5. the quantum bouncer: one hard wall, Maslov index 3/4
    zeros = -special.ai_zeros(3)[0]
    bounce = (1.5 * math.pi * (np.arange(1, 4) - 0.25)) ** (2 / 3)
    print("  5. bouncer, units (hbar^2 m g^2/2)^(1/3): exact " + ", ".join(f"{z:.4f}" for z in zeros)
          + "; WKB n - 1/4: " + ", ".join(f"{b:.4f}" for b in bounce)
          + f"; n = 1 error {(bounce[0] - zeros[0]) / zeros[0]:+.2%}")
    check_close("5. n = 1: Airy zero 2.3381", zeros[0], 2.3381, 5e-5)
    check_close("5. n = 1: WKB 2.3203", bounce[0], 2.3203, 5e-5)
    check_close("5. n = 1 relative error -0.76%", sig((bounce[0] - zeros[0]) / zeros[0], 3), -0.0076, 5e-5)
    # 6. Geiger–Nuttall slope from the leading Gamow term
    mu218 = 4 * 218 * 931.494 / 222
    slope = 4 * math.pi * course.ALPHA * math.sqrt(mu218 / 2) / math.log(10)
    g1 = course.gamow_exponent(2, 84, 5.0, 1e-9, mu218)
    g2 = course.gamow_exponent(2, 84, 6.0, 1e-9, mu218)
    slope_num = (g1 - g2) / math.log(10) / (84 / math.sqrt(5.0) - 84 / math.sqrt(6.0))
    print(f"  6. R -> 0: d(2G/ln10)/d(Z_d/sqrt Q) = {slope_num:.4f} MeV^(1/2) (4 pi alpha sqrt(mu c^2/2)/ln10"
          f" = {slope:.4f}, mu c^2 = {mu218:.1f} MeV)")
    check_close("6. slope 1.703", sig(slope_num, 6), slope, 1e-5)
    check_close("6. slope = 1.703", slope, 1.703, 5e-4)
    # 7. the instanton correction at a = 3
    lev3 = course.grid_energies(lambda x: course.double_well_potential(x, 3.0), 22.0, 3000, 2)
    inst3 = course.double_well_splitting_instanton(3.0)
    corr3 = inst3 * (1 - 71 / (72 * 6.0))
    print(f"  7. a = 3: exact {lev3[1] - lev3[0]:.5f}, instanton {inst3:.5f}, with (1 - 71/(72 S_0)): {corr3:.5f}")
    check_close("7. instanton (4a/sqrt pi) e^{-2a^2/3} = 0.016782", inst3, 0.016782, 5e-7)
    check_close("7. corrected 0.014024 within 4% of exact", sig(corr3 / (lev3[1] - lev3[0]), 4), 1.0, 0.04)

def chapter_8():
    def sig(x, n=8):
        return float(f"{x:.{n}g}")

    xa, xb = 0.3, -0.5
    # --- the free particle: time slicing is exact for every N -------------------
    worst = max(abs(course.time_sliced_kernel(xb, xa, 1.0, n) / course.free_propagator(xb, xa, 1.0) - 1)
                for n in (2, 10, 100, 1000))
    print(f"free particle, x_a = {xa}, x_b = {xb}, t = 1 (hbar = m = 1): N-slice kernel / exact kernel - 1, "
          f"N = 2..1000: max {'below' if worst < 1e-12 else 'ABOVE'} 1e-12")
    check("free kernels compose exactly: K_N = K for every N (1e-12)", worst < 1e-12)

    # --- the oscillator: time-sliced product vs Mehler --------------------------
    k_exact = course.mehler_kernel(xb, xa, 1.0)
    print(f"oscillator, omega = 1, t = 1: Mehler K = {k_exact.real:+.8f} {k_exact.imag:+.8f}i")
    print("     N    |K_N - K_Mehler|    ratio    |K_N - K_lattice|")
    errors = []
    for n in (10, 20, 40, 80, 160):
        k_n = course.time_sliced_kernel(xb, xa, 1.0, n, omega=1.0)
        eps = 1.0 / n
        w_lat = math.acos(1 - eps**2 / 2) / eps                     # cos(w eps) = 1 - eps^2/2
        m_lat = math.sin(w_lat * eps) / (w_lat * eps)
        k_lat = course.mehler_kernel(xb, xa, 1.0, omega=w_lat, mass=m_lat)
        errors.append(abs(k_n - k_exact))
        ratio = f"{errors[-2] / errors[-1]:.4f}" if len(errors) > 1 else "      "
        lat = abs(k_n - k_lat)
        print(f"   {n:3d}    {errors[-1]:.4e}        {ratio}   {'below 1e-12' if lat < 1e-12 else lat}")
        check(f"N = {n}: K_N = Mehler kernel of the lattice oscillator (omega~, M) to 1e-12", lat < 1e-12)
    check_close("error ratio N = 80 -> 160 (O(eps^2) => 4)", sig(errors[-2] / errors[-1], 5), 4.0, 1e-3)

    # --- imaginary time: E_0 from the transfer matrix ----------------------------
    harmonic = lambda x: 0.5 * np.asarray(x) ** 2
    print("Euclidean transfer matrix, V = x^2/2, grid 301 points on [-8, 8]:")
    print("   dtau    E_0 = -ln(lambda_0)/dtau   arccosh(1 + dtau^2/2)/(2 dtau)   E_0 - 1/2    ratio")
    errs = []
    for dtau in (0.4, 0.2, 0.1, 0.05):
        _, energies = course.transfer_matrix_spectrum(harmonic, dtau, k=2)
        lattice = math.acosh(1 + dtau**2 / 2) / (2 * dtau)
        errs.append(energies[0] - 0.5)
        ratio = f"{errs[-2] / errs[-1]:.4f}" if len(errs) > 1 else ""
        print(f"   {dtau:4.2f}   {energies[0]:.10f}               {lattice:.10f}"
              f"                   {errs[-1]:+.4e}   {ratio}".rstrip())
        check_close(f"dtau = {dtau}: E_0 = lattice-oscillator closed form", sig(energies[0], 10), lattice, 2e-10)
    check_close("dtau = 0.05: E_0 - 1/2 = -dtau^2/48 + O(dtau^4)", sig(errs[-1], 5), -0.05**2 / 48, 5e-8)
    check_close("error ratio dtau 0.1 -> 0.05 (O(dtau^2) => 4)", sig(errs[-2] / errs[-1], 4), 4.0, 0.01)

    exercise_answers()
    # 1. the classical action, by quadrature along the classical path
    tt = np.linspace(0.0, 1.0, 20001)
    path = np.sin(tt) / math.sin(1.0)                               # x(0) = 0, x(1) = 1
    lag = 0.5 * (np.cos(tt) / math.sin(1.0)) ** 2 - 0.5 * path**2
    s_quad = float(np.sum((lag[1:] + lag[:-1]) / 2) * (tt[1] - tt[0]))
    s_cl = float(course.oscillator_classical_action(1.0, 0.0, 1.0))
    print(f"  1. S_cl(x_a = 0, x_b = 1, t = 1) = cot(1)/2 = {s_cl:.5f}; trapezoid along x_cl(t): {s_quad:.5f}")
    check_close("1. S_cl = cos 1/(2 sin 1) = 0.32105", s_cl, 0.32105, 5e-6)
    check_close("1. quadrature of L along the classical path", sig(s_quad, 7), s_cl, 1e-8)
    # 2. Van Vleck
    d = 1e-4
    mixed = (course.oscillator_classical_action(xb + d, xa + d, 1.0) - course.oscillator_classical_action(xb + d, xa - d, 1.0)
             - course.oscillator_classical_action(xb - d, xa + d, 1.0) + course.oscillator_classical_action(xb - d, xa - d, 1.0)) / (4 * d * d)
    vv = abs(mixed) / (2 * math.pi)
    print(f"  2. d^2 S/dx_a dx_b = {mixed:.5f} = -1/sin 1; |K|^2 = {abs(k_exact) ** 2:.5f}, |S_ab|/(2 pi) = {vv:.5f}")
    check_close("2. -1/sin(1) by finite differences", sig(mixed, 6), -1 / math.sin(1.0), 1e-5)
    check_close("2. |K|^2 = omega/(2 pi sin omega t) = 0.18914", abs(k_exact) ** 2, 0.18914, 5e-6)
    check_close("2. Van Vleck |S_ab|/(2 pi hbar) = |K|^2", sig(vv, 6), abs(k_exact) ** 2, 1e-5)
    # 3. Maslov phase past the focal point
    k4 = course.time_sliced_kernel(xb, xa, 4.0, 400, omega=1.0)
    m4 = course.mehler_kernel(xb, xa, 4.0)
    x, h = course.grid(800, 20.0)
    ham = course.fd_hamiltonian(0.5 * x**2, h)
    psi0 = np.exp(-(x - 2.0) ** 2) * (1 + 0.3 * x)                   # an arbitrary packet
    psi0 = psi0 / math.sqrt(course.norm_on_grid(psi0, h))
    psi_pi = course.evolve(ham, psi0, math.pi)
    fidelity = abs(np.vdot(-1j * psi0[::-1], psi_pi) * h)
    phase = np.angle(np.vdot(psi0[::-1], psi_pi) * h)
    print(f"  3. t = 4 > pi: |K_N - K_Mehler(nu = 1)| = {abs(k4 - m4):.1e} (N = 400);"
          f" psi(x, pi) vs psi(-x): overlap {fidelity:.5f}, phase {phase / math.pi:+.4f} pi")
    check("3. the sliced product carries the extra e^{-i pi/2} past t = pi (1e-4)", abs(k4 - m4) < 1e-4)
    check_close("3. psi(x, pi) = -i psi(-x): phase -pi/2", sig(phase / math.pi, 4), -0.5, 1e-3)
    check_close("3. overlap |<-i psi(-x)|psi(pi)>| = 1", sig(fidelity, 5), 1.0, 1e-3)
    # 4. the partition function
    z_exact = 1 / (2 * math.sinh(1.0))
    z_levels = sum(math.exp(-2.0 * (n + 0.5)) for n in range(60))
    z_tm = course.transfer_matrix_partition_function(harmonic, 2.0, 200)
    e_mean = 0.5 / math.tanh(1.0)
    print(f"  4. beta = 2: Z = 1/(2 sinh 1) = {z_exact:.5f}, Tr T^200 = {z_tm:.5f}; <E> = coth(1)/2 = {e_mean:.5f}")
    check_close("4. Z = sum over levels", z_exact, z_levels, 1e-15)
    z_lat = 1 / (2 * math.sinh(100 * math.acosh(1 + 0.01**2 / 2)))     # (beta/2) omega~, omega~ dtau = arccosh
    check_close("4. Tr T^200 = 1/(2 sinh(beta omega~/2)), the lattice oscillator", sig(z_tm, 9), z_lat, 1e-8)
    check_close("4. ... = Z to O(dtau^2) (dtau = 0.01)", sig(z_tm, 7), z_exact, 1e-5)
    check_close("4. <E> = 0.65652", e_mean, 0.65652, 5e-6)
    # 5. the lattice oscillator at dtau = 0.5
    _, e5 = course.transfer_matrix_spectrum(harmonic, 0.5, k=1)
    lat5 = math.acosh(1.125)
    print(f"  5. dtau = 0.5: E_0 = {e5[0]:.5f}, arccosh(1.125)/1 = {lat5:.5f}, 1/2 - dtau^2/48 = {0.5 - 0.25 / 48:.6f}")
    check_close("5. transfer matrix = arccosh(1 + dtau^2/2)/(2 dtau)", sig(e5[0], 9), lat5, 1e-8)
    check_close("5. E_0(0.5) = 0.49493", lat5, 0.49493, 5e-6)
    # 6. prepoint vs midpoint for a pure-gauge vector potential
    k_free_gauge = np.exp(1j * (xb**2 - xa**2) / 2) * course.free_propagator(xb, xa, 1.0)
    k_mid = course.time_sliced_kernel(xb, xa, 1.0, 1000, gauge_slope=1.0, rule="midpoint")
    k_pre = course.time_sliced_kernel(xb, xa, 1.0, 1000, gauge_slope=1.0, rule="prepoint")
    print(f"  6. lambda = 1, t = 1, N = 1000: |K_mid/K - 1| = {'below 1e-10' if abs(k_mid / k_free_gauge - 1) < 1e-10 else 'ABOVE'};"
          f" |K_pre/K| = {abs(k_pre / k_free_gauge):.5f} ((1 - eps)^(-(N-1)/2) = {0.999 ** -499.5:.5f},"
          f" e^(1/2) = {math.exp(0.5):.5f})")
    check("6. midpoint rule = gauge phase x free kernel (1e-10)", abs(k_mid / k_free_gauge - 1) < 1e-10)
    check_close("6. prepoint factor (1 - lambda eps)^(-(N-1)/2)", sig(abs(k_pre / k_free_gauge), 9),
                0.999 ** -499.5, 1e-8)
    check_close("6. -> e^(lambda t/2) = 1.64872", math.exp(0.5), 1.64872, 5e-6)
    # 7. |psi_0(0)|^2 from the Euclidean kernel
    ratio_exact = float(course.euclidean_oscillator_kernel(0.0, 0.0, 10.0)) * 2 * math.sinh(5.0)
    xg, hg = course.grid(301, 16.0)
    tmat = course.euclidean_transfer_matrix(harmonic, xg, 0.025)
    lam, vec = np.linalg.eigh(tmat)
    t_pow = (vec * lam**400) @ vec.T                                 # T^400, beta = 10
    ratio_tm = t_pow[150, 150] / np.trace(t_pow) / hg                 # x = 0 is the middle node
    print(f"  7. beta = 10: K_E(0, 0)/Z = {ratio_exact:.6f} = sqrt(tanh 5/pi); transfer matrix {ratio_tm:.6f};"
          f" beta -> inf: 1/sqrt(pi) = {1 / math.sqrt(math.pi):.6f}")
    check_close("7. K_E(0,0;beta)/Z = sqrt(tanh(beta/2)/pi)", ratio_exact, math.sqrt(math.tanh(5.0) / math.pi), 1e-13)
    check_close("7. transfer matrix (dtau = 0.025) agrees to O(dtau^2)", sig(ratio_tm, 6), ratio_exact, 5e-5)
    check_close("7. 1/sqrt(pi) = 0.564190", 1 / math.sqrt(math.pi), 0.564190, 5e-7)

def chapter_9():
    alpha, mc2 = course.ALPHA, course.MC2_EV
    ghz = course.EV / course.H_PLANCK / 1e9            # eV -> GHz
    cm1 = course.EV / (course.H_PLANCK * course.C_LIGHT) / 100   # eV -> cm^-1

    def dirac(n, j, z=1):  # exact Dirac energy minus mc², eV (closed form, without cancellation)
        d = (z * alpha) ** 2 / (j + 0.5 + math.sqrt((j + 0.5) ** 2 - (z * alpha) ** 2))
        return mc2 * math.expm1(-0.5 * math.log1p((z * alpha / (n - d)) ** 2))

    print("  (a) n = 2 fine structure, first-order pieces in micro-eV")
    unit = (course.RYDBERG_EV / 4) ** 2 / mc2
    want = {"2s1/2": -2.5, "2p1/2": -2.5, "2p3/2": -0.5}   # (E_n²/mc²)(3 − 4n/(j+½))/2
    for name, l, j in (("2s1/2", 0, 0.5), ("2p1/2", 1, 0.5), ("2p3/2", 1, 1.5)):
        rel, so, dar = course.fine_structure_terms(2, l, j)
        tot = rel + so + dar
        print(f"  {name}: relativistic {rel * 1e6:9.4f}  spin-orbit {so * 1e6:8.4f}  "
              f"Darwin {dar * 1e6:7.4f}  total {tot * 1e6:8.4f}")
        check_close(f"{name} total in units of E_2^2/mc^2", tot / unit, want[name], 1e-12)
        e_fs = course.fine_structure_energy(2, j)
        check_close(f"{name} formula vs exact Dirac, O(alpha^6 mc^2) (micro-eV)", e_fs * 1e6, dirac(2, j) * 1e6, 1e-2)
    split = course.fine_structure_energy(2, 1.5) - course.fine_structure_energy(2, 0.5)
    print(f"  2p3/2 - 2p1/2: {split * 1e6:.4f} micro-eV = {split * ghz:.4f} GHz = {split * cm1:.5f} cm^-1")
    check_close("2p splitting (GHz) = alpha^4 mc^2/32", split * ghz, alpha**4 * mc2 / 32 * ghz, 1e-9)
    check_close("2p splitting from exact Dirac (GHz)", split * ghz, (dirac(2, 1.5) - dirac(2, 0.5)) * ghz, 2e-3)

    print("  (b) 2p in a field: H = xi L.S + mu_B B (L_z + 2 S_z), slopes dE/dB in mu_B")
    xi = 2 * split / 3                                  # ξ(½ − (−1)) = ΔE_fs
    w0 = course.zeeman_levels(0.0, xi)
    check_close("B = 0: lowest level / xi (j = 1/2: L.S = -1)", w0[0] / xi, -1.0, 1e-12)
    check_close("B = 0: highest level / xi (j = 3/2: L.S = +1/2)", w0[-1] / xi, 0.5, 1e-12)
    weak = np.round(course.zeeman_slopes(1e-6, xi), 4)
    strong = np.round(course.zeeman_slopes(1e3, xi), 4)
    print("  weak field  (1e-6 T):", " ".join(f"{x:+.4f}" for x in weak))
    print("  strong field (1e3 T):", " ".join(f"{x:+.4f}" for x in strong))
    landé = sorted([4 / 3 * m for m in (1.5, 0.5, -0.5, -1.5)] + [2 / 3 * m for m in (0.5, -0.5)])
    check("weak-field slopes = g_J m_j (4/3 for 2p3/2, 2/3 for 2p1/2)",
          np.allclose(np.sort(weak), landé, atol=1e-3))
    check("strong-field slopes = m_l + 2 m_s (Paschen-Back)",
          np.allclose(np.sort(strong), sorted([2, 1, 0, 0, -1, -2]), atol=1e-2))
    b_star = split / course.MU_B_EV_PER_T
    print(f"  crossover field B* = dE_fs / mu_B = {b_star:.4f} T")
    check_close("B* (T) vs alpha^4 m_e c^2/32 over e hbar/(2 m_e) in SI", b_star,
                alpha**4 * course.M_E * course.C_LIGHT**2 / 32 / (course.E_CHARGE * course.HBAR / (2 * course.M_E)), 1e-9)

    print("  (c) the 21 cm line")
    f_bare = course.hydrogen_hyperfine_frequency(1, reduced_mass=False, anomaly=False) / 1e6
    f_red = course.hydrogen_hyperfine_frequency(1, reduced_mass=True, anomaly=False) / 1e6
    f_full = course.hydrogen_hyperfine_frequency(1) / 1e6
    print(f"  g_p = {course.G_PROTON:.7f}: bare {f_bare:.3f} MHz, reduced mass {f_red:.3f} MHz, "
          f"with a_e {f_full:.3f} MHz; measured 1420.406 MHz")
    mu_b, mu_n = _codata("Bohr magneton"), _codata("nuclear magneton")
    f_si = 4 * _codata("vacuum mag. permeability") / (3 * math.pi * course.A0**3) * mu_b \
        * course.G_PROTON * mu_n / course.H_PLANCK / 1e6   # (2μ₀/3) g_e μ_B g_p μ_N |ψ(0)|², g_e = 2
    check_close("bare formula vs Fermi contact term in SI (MHz)", f_bare, f_si, 1e-6)
    check_close("corrected vs measured 1420.405751768 MHz (rel)", f_full / 1420.405751768, 1.0, 1e-4)
    wavelength = course.C_LIGHT / (f_full * 1e6) * 100
    print(f"  wavelength {wavelength:.3f} cm")
    check_close("wavelength (cm) vs c / 1420.405751768 MHz", wavelength, course.C_LIGHT / 1420.405751768e6 * 100, 0.01)

    exercise_answers()
    # 1. n = 3 intervals
    f31 = (course.fine_structure_energy(3, 1.5) - course.fine_structure_energy(3, 0.5)) * ghz
    f32 = (course.fine_structure_energy(3, 2.5) - course.fine_structure_energy(3, 1.5)) * ghz
    print(f"  ex1: n=3 intervals {f31:.4f} GHz (j=1/2-3/2), {f32:.4f} GHz (j=3/2-5/2)")
    check_close("ex1 j=1/2-3/2 = alpha^2 Ry/54 (GHz)", f31, alpha**2 * course.RYDBERG_EV / 54 * ghz, 1e-9)
    check_close("ex1 ratio 3:1", f31 / f32, 3.0, 1e-9)
    # 3. Landé factors and a Zeeman shift
    gs = [course.zeeman_weak_field_shift(l, 0.5, j, 1, 1.0) / course.MU_B_EV_PER_T
          for l, j in ((0, 0.5), (1, 0.5), (1, 1.5))]
    print("  ex3: g_J(2s1/2, 2p1/2, 2p3/2) =", " ".join(f"{g:.6f}" for g in gs))
    check("ex3 g_J = 2, 2/3, 4/3", np.allclose(gs, [2, 2 / 3, 4 / 3], atol=1e-12))
    shift = course.zeeman_weak_field_shift(1, 0.5, 1.5, 1.5, 0.1) * ghz
    print(f"  ex3: 2p3/2 m=3/2 shift at 0.1 T: {shift:.4f} GHz (mu_B/h = {course.MU_B_EV_PER_T * ghz:.4f} GHz/T)")
    check_close("ex3 shift = 2 mu_B (0.1 T)/h (GHz)", shift, 2 * _codata("Bohr magneton") * 0.1 / course.H_PLANCK / 1e9, 1e-9)
    # 4. the m_j = 1/2 block at B*
    x = 1.5
    closed = [(x - 0.5) / 2 + s * math.sqrt(((x + 0.5) / 2) ** 2 + 0.5) for s in (1, -1)]
    lv, sv = course.lsj_operators(1)
    mj = np.real(np.diag(lv[2] + sv[2]))
    hb = course.zeeman_hamiltonian(b_star, xi)
    sub = np.isclose(mj, 0.5)
    block = np.linalg.eigvalsh(hb[np.ix_(sub, sub)]) / xi
    print(f"  ex4: m_j = 1/2 levels at B*: {block[1]:.6f} xi, {block[0]:.6f} xi")
    check("ex4 block eigenvalues = closed form 0.5 +- sqrt(1.5)", np.allclose(block[::-1], closed, atol=1e-12))
    # 5. linear Stark effect
    z2 = course.hydrogen_z_matrix_element(2, 0, 2, 1)
    stark = abs(z2) * 1e5 * course.A0 * ghz   # |⟨z⟩| e E in eV at E = 1e5 V/m, then GHz
    print(f"  ex5: <2s|z|2p0> = {z2:.8f} a0; 3 e E a0 at 1e5 V/m = {stark:.4f} GHz")
    check_close("ex5 <2s|z|2p0> = -3 a0", z2, -3.0, 1e-9)
    check_close("ex5 shift (GHz) = 3 e E a0 / h", stark, 3 * course.E_CHARGE * 1e5 * course.A0 / course.H_PLANCK / 1e9, 1e-6)
    e_lamb = 1e5 * 1.057845 / stark
    print(f"  ex5: 3 e E a0 equals the 1057.8 MHz Lamb splitting at E = {e_lamb:.3g} V/m")
    check_close("ex5 field (V/m) = h (1057.845 MHz)/(3 e a0)", e_lamb,
                course.H_PLANCK * 1.057845e9 / (3 * course.E_CHARGE * course.A0), 1e-3)
    # 6. polarizability
    a_tot, e1, contrib = course.polarizability_1s_pseudospectrum()
    z12 = course.hydrogen_z_matrix_element(1, 0, 2, 1)
    a2p = 2 * z12**2 / 0.375
    k = np.arange(2, 20001, dtype=float)       # exact |<1s|r|kp>|² (Bethe–Salpeter), in logs
    r2 = np.exp(8 * math.log(2) + 7 * np.log(k) + (2 * k - 5) * np.log(k - 1) - (2 * k + 5) * np.log(k + 1))
    bound = float(np.sum(2 * r2 / 3 / (0.5 - 0.5 / k**2)))
    quad = [3 * course.hydrogen_z_matrix_element(1, 0, int(m), 1) ** 2 for m in k[:7]]
    check("ex6 closed-form |<1s|r|np>|^2 = quadrature for n = 2..8", np.allclose(quad, r2[:7], rtol=1e-8))
    print(f"  ex6: alpha_d = {a_tot:.4f} a0^3 (grid); 2p alone {a2p:.4f}; all bound p states {bound:.4f}"
          f" ({bound / 4.5:.1%})")
    check_close("ex6 pseudospectrum alpha_d vs Dalgarno-Lewis 9/2", a_tot, 4.5, 2e-3)
    check_close("ex6 <1s|z|2p0> = 128 sqrt2/243 a0", z12, 128 * math.sqrt(2) / 243, 1e-10)
    check_close("ex6 bound-state sum: Lyman f-sum 1 - continuum, f_bound = 0.5650", float(np.sum(2 / 3 * r2 * (0.5 - 0.5 / k**2))), 0.5650, 1e-4)
    # 7. 2s hyperfine
    f2s = 1420.405751768 / 8
    print(f"  ex7: 2s hyperfine = 1420.4058/8 = {f2s:.3f} MHz; measured 177.557 MHz")
    check_close("ex7 n^-3 scaling vs measured 177.556834 MHz (rel)", f2s / 177.556834, 1.0, 5e-5)
    breit = 5 / 8 * alpha**2
    print(f"  ex7: measured/predicted - 1 = {177.556834 / f2s - 1:.3e}; Breit (5/8) alpha^2 = {breit:.3e}")
    check_close("ex7 residual vs (5/8) alpha^2 (ppm)", (177.556834 / f2s - 1) * 1e6, breit * 1e6, 2.0)
    # 8. Bethe's Lamb shift estimate
    lamb = course.lamb_shift_s_leading(2, 2.811769893) / 1e6
    print(f"  ex8: leading-order 2S shift {lamb:.1f} MHz; measured 2s1/2-2p1/2 1057.8 MHz")
    check_close("ex8 estimate within 2% of 1057.845 MHz (rel)", lamb / 1057.845, 1.0, 0.02)


def chapter_10():
    print("  (a) T1 and T2 of a qubit: L1 = sqrt(1/T1) sigma_-, L2 = sqrt(gamma_phi/2) sigma_z")
    t1, gphi = 1.0, 0.3
    h0 = np.zeros((2, 2), dtype=complex)
    jumps = [math.sqrt(1 / t1) * course.SIGMA_MINUS, math.sqrt(gphi / 2) * course.SIGMA_Z]
    plus = np.full((2, 2), 0.5, dtype=complex)                    # |+⟩⟨+|
    excited = np.diag([0, 1]).astype(complex)
    times = np.linspace(0.1, 4.0, 40)
    pop = course.lindblad_evolve(excited, h0, jumps, times)[:, 1, 1].real
    coh = np.abs(course.lindblad_evolve(plus, h0, jumps, times)[:, 0, 1])
    t1_fit = -1 / np.polyfit(times, np.log(pop), 1)[0]
    t2_fit = -1 / np.polyfit(times, np.log(coh), 1)[0]
    print(f"  fitted T1 = {t1_fit:.6f}, T2 = {t2_fit:.6f}  (1/T2 = 1/(2 T1) + gamma_phi)")
    check_close("T1 fit", t1_fit, t1, 1e-9)
    check_close("T2 fit vs 1/(1/(2T1) + gamma_phi) = 1.25", t2_fit, 1 / (0.5 / t1 + gphi), 1e-9)
    rng = np.random.default_rng(10)
    d = 4
    a = rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))
    hr = (a + course.dagger(a)) / 2
    ls = [0.5 * (rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d))) for _ in range(3)]
    psi = rng.normal(size=d) + 1j * rng.normal(size=d)
    psi /= np.linalg.norm(psi)
    traj = course.lindblad_evolve(np.outer(psi, psi.conj()), hr, ls, np.arange(1, 201) * 0.05)
    tr_err = max(abs(np.trace(r) - 1) for r in traj)
    herm_err = max(np.abs(r - course.dagger(r)).max() for r in traj)
    min_eig = min(np.linalg.eigvalsh((r + course.dagger(r)) / 2).min() for r in traj)
    print(f"  random 4-level model, 200 steps: max|Tr rho - 1| < 1e-12: {tr_err < 1e-12}, "
          f"min eigenvalue = {max(min_eig, 0.0):.4f}")
    check("trace preserved to 1e-12", tr_err < 1e-12)
    check("hermiticity preserved to 1e-12", herm_err < 1e-12)
    check("rho stays positive (min eigenvalue > -1e-12)", min_eig > -1e-12)
    sup = course.lindblad_superoperator(hr, ls)
    rho = traj[17]
    check("superoperator = direct right-hand side", np.allclose((sup @ rho.reshape(-1)).reshape(d, d),
                                                                  course.lindblad_rhs(rho, hr, ls), atol=1e-12))

    print("  (b) driven two-level atom: steady-state excited population (Gamma = 1)")
    for om, de in ((1.0, 0.0), (1.0, 1.0), (10.0, 0.0), (0.1, 0.0)):
        h, j = course.driven_two_level_ops(om, de, 1.0)
        ss = course.lindblad_steady_state(h, j)[1, 1].real
        closed = (om**2 / 4) / (de**2 + om**2 / 2 + 0.25)
        print(f"  Omega = {om:4.1f}, Delta = {de:3.1f}: rho_ee = {ss:.6f}")
        check_close(f"rho_ee vs (Omega^2/4)/(Delta^2 + Omega^2/2 + Gamma^2/4)", ss, closed, 1e-12)
    h, j = course.driven_two_level_ops(1.0, 0.0, 1.0)
    late = course.lindblad_evolve(np.diag([1, 0]).astype(complex), h, j, [40.0])[0][1, 1].real
    check_close("evolution from |0> reaches the steady state by t = 40", late, 1 / 3, 1e-12)

    print("  (c) a cat state (|a> + |-a>) in a cavity with energy decay rate gamma = 1")
    n_max, t = 24, 0.1
    a_op = course.cavity_annihilation(n_max)
    prop = course.lindblad_propagator(np.zeros((n_max, n_max)), [a_op], t)
    measured = {}
    for alpha in (1.0, 1.5, 2.0):
        cat = course.cavity_coherent_state(alpha, n_max) + course.cavity_coherent_state(-alpha, n_max)
        cat /= np.linalg.norm(cat)
        rho_t = (prop @ np.outer(cat, cat.conj()).reshape(-1)).reshape(n_max, n_max)
        c = course.cat_coherence(rho_t, alpha * math.exp(-t / 2))
        exact = math.exp(-2 * alpha**2 * (1 - math.exp(-t)))
        measured[alpha] = rate = -math.log(c) / t
        print(f"  alpha = {alpha}: coherence at t = 0.1: {c:.6f}, mean rate {rate:.4f}"
              f" ({rate / (2 * alpha**2):.4f} x 2|alpha|^2)")
        check_close(f"coherence vs exp(-2 alpha^2 (1 - e^-t)), alpha = {alpha}", c, exact, 1e-9)
    check_close("measured rate ratio alpha=2 : alpha=1 (separation^2 scaling)", measured[2.0] / measured[1.0], 4.0, 1e-8)

    exercise_answers()
    # 1. Stinespring dilation of amplitude damping
    p = 0.3
    u = np.eye(4, dtype=complex)                        # basis |s e⟩: 00, 01, 10, 11
    u[np.ix_([2, 1], [2, 1])] = [[math.sqrt(1 - p), -math.sqrt(p)], [math.sqrt(p), math.sqrt(1 - p)]]
    ks = course.kraus_from_unitary(u, np.array([1, 0]), 2, 2)
    ref = [np.array([[1, 0], [0, math.sqrt(1 - p)]]), np.array([[0, math.sqrt(p)], [0, 0]])]
    print(f"  ex1: K0 = diag(1, {ks[0][1, 1].real:.6f}), K1[0,1] = {ks[1][0, 1].real:.6f}")
    check("ex1 Kraus from the unitary = closed-form amplitude damping",
          all(np.allclose(k, r) for k, r in zip(ks, ref)))
    check("ex1 completeness sum K^dag K = I", np.allclose(sum(course.dagger(k) @ k for k in ks), np.eye(2)))
    check("ex1 matches the Lindblad decay over gamma t = -ln(1 - p)",
          np.allclose(course.apply_kraus(plus, ks),
                      course.lindblad_evolve(plus, h0, [course.SIGMA_MINUS], [-math.log(1 - p)])[0]))
    # 2. Choi matrices
    ev_ad = np.sort(np.linalg.eigvalsh(course.choi_matrix(lambda r: course.apply_kraus(r, ks), 2)))
    ev_tr = np.sort(np.linalg.eigvalsh(course.choi_matrix(lambda r: r.T, 2)))
    print("  ex2: Choi eigenvalues, amplitude damping:", " ".join(f"{x:.4f}" for x in np.round(ev_ad, 4) + 0.0),
          "| transpose:", " ".join(f"{x:.4f}" for x in ev_tr))
    check("ex2 amplitude damping Choi = {0, 0, p, 2 - p}", np.allclose(ev_ad, [0, 0, p, 2 - p], atol=1e-12))
    check("ex2 transpose Choi = SWAP, eigenvalues {-1, 1, 1, 1}", np.allclose(ev_tr, [-1, 1, 1, 1]))
    bell = np.array([1, 0, 0, 1]) / math.sqrt(2)
    pt = np.outer(bell, bell).reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    check_close("ex2 (I x T) on a Bell state: lowest eigenvalue", np.linalg.eigvalsh(pt)[0], -0.5, 1e-12)
    # 3. T2 <= 2 T1
    coh0 = np.abs(course.lindblad_evolve(plus, h0, [course.SIGMA_MINUS], times)[:, 0, 1])
    t2_pure = -1 / np.polyfit(times, np.log(coh0), 1)[0]
    print(f"  ex3: gamma_phi = 0 gives T2 = {t2_pure:.6f} T1")
    check_close("ex3 T2 = 2 T1 without pure dephasing", t2_pure, 2.0, 1e-9)
    # 4. saturation and power broadening
    h, j = course.driven_two_level_ops(1e3, 0.0, 1.0)
    sat = course.lindblad_steady_state(h, j)[1, 1].real
    peak = 1 / 3

    def excess(de):
        hh, jj = course.driven_two_level_ops(1.0, de, 1.0)
        return course.lindblad_steady_state(hh, jj)[1, 1].real - peak / 2
    from scipy.optimize import brentq
    fwhm = 2 * brentq(excess, 0.1, 5.0, xtol=1e-14)
    print(f"  ex4: Omega = 1000: rho_ee = {sat:.6f}; FWHM at Omega = Gamma: {fwhm:.6f} Gamma")
    check_close("ex4 saturation rho_ee -> 1/2", sat, 0.5, 1e-6)
    check_close("ex4 FWHM = Gamma sqrt(1 + 2 Omega^2/Gamma^2) = sqrt 3", fwhm, math.sqrt(3), 1e-9)
    # 5. thermal bath
    nbar = 0.5
    hth = np.zeros((2, 2), dtype=complex)
    jth = [math.sqrt(nbar + 1) * course.SIGMA_MINUS, math.sqrt(nbar) * course.dagger(course.SIGMA_MINUS)]
    pe = course.lindblad_steady_state(hth, jth)[1, 1].real
    rates = np.sort(-np.linalg.eigvals(course.lindblad_superoperator(hth, jth)).real)
    print(f"  ex5: nbar = 0.5: rho_ee = {pe:.6f}; decay rates", " ".join(f"{x:.4f}" for x in np.round(rates, 4) + 0.0))
    check_close("ex5 rho_ee = nbar/(2 nbar + 1)", pe, nbar / (2 * nbar + 1), 1e-12)
    check("ex5 rates {0, (2nbar+1)/2 twice, 2nbar+1}", np.allclose(rates, [0, 1, 1, 2], atol=1e-12))
    # 6. 1/e time of the alpha = 2 cat
    t_e = -math.log(1 - 1 / 8)
    cat = course.cavity_coherent_state(2.0, n_max) + course.cavity_coherent_state(-2.0, n_max)
    cat /= np.linalg.norm(cat)
    rho_e = course.lindblad_evolve(np.outer(cat, cat.conj()), np.zeros((n_max, n_max)), [a_op], [t_e])[0]
    c_e = course.cat_coherence(rho_e, 2.0 * math.exp(-t_e / 2))
    n_ratio = np.trace(rho_e @ course.dagger(a_op) @ a_op).real / np.trace(np.outer(cat, cat.conj()) @ course.dagger(a_op) @ a_op).real
    print(f"  ex6: t = {t_e:.5f}/gamma: coherence {c_e:.6f}, photon number kept {n_ratio:.4f}")
    check_close("ex6 coherence = 1/e", c_e, math.exp(-1), 1e-9)
    check_close("ex6 photon number fraction = e^-gamma t = 7/8", n_ratio, 7 / 8, 1e-9)
    # 7. Zeno
    surv = {n: course.zeno_survival(n) for n in (1, 10, 100)}
    print("  ex7: survival", ", ".join(f"N={n}: {s:.6f}" for n, s in surv.items()))
    for n, s in surv.items():
        check_close(f"ex7 N={n} vs cos^(2N)(pi/(2N))", round(s, 12), round(math.cos(math.pi / (2 * n)) ** (2 * n), 12), 1e-12)
    check_close("ex7 N=100 vs 1 - pi^2/(4N)", surv[100], 1 - math.pi**2 / 400, 5e-4)
    n99 = next(n for n in range(1, 1000) if course.zeno_survival(n) >= 0.99)
    print(f"  ex7: smallest N with survival >= 0.99: {n99}")
    check("ex7 N_99 = ceil of the closed-form solution",
          n99 == next(n for n in range(1, 1000) if math.cos(math.pi / (2 * n)) ** (2 * n) >= 0.99))
    check("ex7 N_99 near pi^2/(4 x 0.01) = 246.7", abs(n99 - math.pi**2 / 0.04) < 2)
    # 8. a negative rate
    z0 = np.diag([1, 0]).astype(complex)
    bad = course.lindblad_evolve(z0, h0, [course.SIGMA_X], [0.1], rates=[-1.0])[0]
    lo = np.linalg.eigvalsh(bad)[0]
    print(f"  ex8: rate -1 on sigma_x, t = 0.1: eigenvalues {lo:.6f}, {np.linalg.eigvalsh(bad)[1]:.6f}")
    check_close("ex8 lowest eigenvalue (1 - e^0.2)/2", lo, (1 - math.exp(0.2)) / 2, 1e-12)
    check_close("ex8 trace still 1", np.trace(bad).real, 1.0, 1e-12)

def chapter_11():
    H, S, T = course.GATE_H, course.GATE_S, course.GATE_T
    X, Z = course.SIGMA_X, course.SIGMA_Z

    print("  (a) teleportation of 1000 random qubit states (seed 11)")
    rng = np.random.default_rng(11)
    fids, probs = [], []
    for _ in range(1000):
        psi = rng.normal(size=2) + 1j * rng.normal(size=2)
        psi /= np.linalg.norm(psi)
        for m0, m1, p, bob in course.teleport(psi):
            fids.append(abs(np.vdot(psi, bob)) ** 2)
            probs.append(p)
    print(f"  4000 outcomes: min fidelity {min(fids):.12f}, outcome probabilities in "
          f"[{min(probs):.12f}, {max(probs):.12f}]")
    check("fidelity 1 for every state and outcome (to 1e-12)", min(fids) > 1 - 1e-12)
    check("every outcome has probability 1/4 (to 1e-12)", max(abs(p - 0.25) for p in probs) < 1e-12)

    print("  (b) Grover search, N = 1024, one marked item: simulation vs sin^2((2k+1) theta)")
    n, marked = 10, 377
    theta = math.asin(1 / 32)
    k_opt = course.grover_optimal_iterations(1024)
    print(f"  optimal iterations floor(pi/(4 theta)) = {k_opt}; floor(pi sqrt(N)/4) = {math.floor(math.pi * 32 / 4)}")
    check("k_opt = 25", k_opt == 25 and math.floor(math.pi * 32 / 4) == 25)
    for k in (1, 6, 12, 25, 37, 50):
        p = course.grover_success(n, marked, k)
        print(f"  k = {k:2d}: p = {p:.6f}")
        check_close(f"k = {k} vs sin^2((2k+1) theta)", p, math.sin((2 * k + 1) * theta) ** 2, 1e-12)
    pk = [course.grover_success(n, marked, k) for k in range(0, 51)]
    check("k = 25 maximizes p over k = 0..50", int(np.argmax(pk)) == 25)

    print("  (c) the QFT circuit vs the DFT matrix")
    for nq in (1, 2, 3, 4, 5, 6):
        gates = course.qft_circuit(nq)
        u = course.circuit_unitary(gates, nq)
        dft = np.fft.ifft(np.eye(2**nq), axis=0) * math.sqrt(2**nq)   # e^{+2πi jk/N}/√N
        err = np.abs(u - dft).max()
        unit = np.abs(u.conj().T @ u - np.eye(2**nq)).max()
        print(f"  n = {nq}: {len(gates):2d} gates (H and controlled phases {nq * (nq + 1) // 2}, swaps {nq // 2})")
        check(f"n = {nq}: circuit = sqrt(N) ifft to 1e-12, unitary", err < 1e-12 and unit < 1e-12)
        check(f"n = {nq}: qft_matrix = sqrt(N) ifft", np.abs(course.qft_matrix(nq) - dft).max() < 1e-12)
        check(f"n = {nq}: gate count n(n+1)/2 + floor(n/2)", len(gates) == nq * (nq + 1) // 2 + nq // 2)

    exercise_answers()
    # 1. identities
    cnot_from_cz = np.kron(np.eye(2), H) @ course.GATE_CZ @ np.kron(np.eye(2), H)
    ids = {"HXH = Z": np.allclose(H @ X @ H, Z), "HZH = X": np.allclose(H @ Z @ H, X),
           "T^2 = S": np.allclose(T @ T, S), "S^2 = Z": np.allclose(S @ S, Z),
           "CNOT = (I x H) CZ (I x H)": np.allclose(cnot_from_cz, course.GATE_CNOT),
           "CNOT (X x I) CNOT = X x X": np.allclose(course.GATE_CNOT @ np.kron(X, np.eye(2)) @ course.GATE_CNOT,
                                                    np.kron(X, X)),
           "CNOT (I x Z) CNOT = Z x Z": np.allclose(course.GATE_CNOT @ np.kron(np.eye(2), Z) @ course.GATE_CNOT,
                                                    np.kron(Z, Z))}
    for name, ok in ids.items():
        check(f"ex1 {name}", ok)
    # 2. cloning with CNOT
    plus = np.array([1, 1], dtype=complex) / math.sqrt(2)
    out = course.GATE_CNOT @ np.kron(plus, [1, 0])
    f_plus = abs(np.vdot(np.kron(plus, plus), out)) ** 2
    zq, wq = np.polynomial.legendre.leggauss(8)
    phis = 2 * math.pi * np.arange(16) / 16
    avg = 0.0
    for z, w in zip(zq, wq):
        for ph in phis:
            th = math.acos(z)
            psi = np.array([math.cos(th / 2), np.exp(1j * ph) * math.sin(th / 2)])
            avg += w / 2 / 16 * abs(np.vdot(np.kron(psi, psi), course.GATE_CNOT @ np.kron(psi, [1, 0]))) ** 2
    print(f"  ex2: CNOT 'clone' of |+>: fidelity {f_plus:.6f}; Bloch-sphere average {avg:.6f}")
    check_close("ex2 fidelity for |+> = 1/2", f_plus, 0.5, 1e-12)
    check_close("ex2 average of c^6 + s^6 over the sphere = 1/2", avg, 0.5, 1e-12)
    # 3. universality angle
    u = T @ H @ T @ H
    u = u / np.sqrt(np.linalg.det(u))
    half = np.angle(np.linalg.eigvals(u))
    ang = 2 * abs(half[0])
    print(f"  ex3: T(HTH) is a rotation by {ang:.6f} rad = {ang / math.pi:.6f} pi")
    check_close("ex3 cos(theta/2) = cos^2(pi/8)", math.cos(ang / 2), math.cos(math.pi / 8) ** 2, 1e-12)
    # 4. teleportation without the classical bits; measure-and-prepare
    avg_nc, avg_mp = 0.0, 0.0
    for z, w in zip(zq, wq):
        for ph in phis:
            th = math.acos(z)
            psi = np.array([math.cos(th / 2), np.exp(1j * ph) * math.sin(th / 2)])
            raw = [(p, np.linalg.matrix_power(X, m1) @ np.linalg.matrix_power(Z, m0) @ b)
                   for m0, m1, p, b in course.teleport(psi)]          # undo Bob's correction
            rho_bob = sum(p * np.outer(b, b.conj()) for p, b in raw)
            avg_nc += w / 32 * np.vdot(psi, rho_bob @ psi).real
            avg_mp += w / 32 * (math.cos(th / 2) ** 4 + math.sin(th / 2) ** 4)
    print(f"  ex4: no classical bits: average fidelity {avg_nc:.6f}; Z measure-and-prepare {avg_mp:.6f}")
    check_close("ex4 uncorrected Bob state = I/2: fidelity 1/2", avg_nc, 0.5, 1e-12)
    check_close("ex4 measure-and-prepare fidelity 2/3", avg_mp, 2 / 3, 1e-12)
    # 5. superdense coding
    pmat = course.superdense_probabilities()
    check("ex5 Bob decodes each 2-bit message with certainty", np.allclose(pmat, np.eye(4), atol=1e-12))
    # 6. Deutsch–Jozsa, n = 3
    const = course.deutsch_jozsa_zero_probability([1] * 8)
    bal = [course.deutsch_jozsa_zero_probability(f) for f in
           ([0, 1, 0, 1, 0, 1, 0, 1], [0, 0, 1, 1, 1, 1, 0, 0], [1, 0, 0, 1, 0, 1, 1, 0])]
    print(f"  ex6: P(000) constant {const:.6f}, balanced {max(bal):.6f}; classical worst case {2**2 + 1} queries")
    check_close("ex6 constant f: P(000) = 1", const, 1.0, 1e-12)
    check_close("ex6 balanced f: P(000) = 0", round(max(bal), 12), 0.0, 1e-12)
    # 7. Grover variants
    p4 = course.grover_success(2, 3, 1)
    th4 = math.asin(math.sqrt(4 / 1024))
    k4 = course.grover_optimal_iterations(1024, 4)
    p_m4 = course.grover_success(10, [3, 100, 555, 1000], k4)
    print(f"  ex7: N = 4, one iteration: p = {p4:.6f}; N = 1024, M = 4: k = {k4}, p = {p_m4:.6f}")
    check_close("ex7 N = 4: p = sin^2(3 pi/6) = 1", p4, 1.0, 1e-12)
    check("ex7 M = 4: k = floor(pi/(4 asin(1/16))) = 12", k4 == math.floor(math.pi / (4 * th4)) == 12)
    check_close("ex7 M = 4: p = sin^2(25 theta)", p_m4, math.sin(25 * th4) ** 2, 1e-12)
    # 8. QFT of a periodic state
    nq, r = 4, 4
    per = np.zeros(16, dtype=complex)
    per[::r] = 0.5
    probs_q = np.abs(course.qft_matrix(nq) @ per) ** 2
    peaks = np.nonzero(probs_q > 1e-12)[0]
    print(f"  ex8: QFT of the period-4 state on 4 qubits: peaks at {[int(x) for x in peaks]}, each p = {probs_q[peaks[0]]:.6f}")
    check("ex8 peaks at multiples of N/r = 4", [int(x) for x in peaks] == [0, 4, 8, 12])
    check("ex8 each peak 1/r", np.allclose(probs_q[peaks], 0.25, atol=1e-12))

def chapter_12():
    alpha, g_metric = course.ALPHA, course.MINKOWSKI_METRIC
    mc2_ev = course.M_E * course.C_LIGHT**2 / course.EV

    print("  (a) Clifford algebra {g^mu, g^nu} = 2 g^{mu nu} and the free spectrum")
    for rep in ("dirac", "weyl"):
        g = course.dirac_gammas(rep)
        err = max(np.abs(course.anticommutator(g[a], g[b]) - 2 * g_metric[a, b] * np.eye(4)).max()
                  for a in range(4) for b in range(4))
        print(f"  {rep:5s} representation: 16 anticommutators, max deviation < 1e-15: {err < 1e-15}")
        check(f"{rep}: Clifford algebra holds exactly", err < 1e-15)
        check(f"{rep}: gamma^0 Hermitian, gamma^i anti-Hermitian",
              np.allclose(g[0], course.dagger(g[0])) and all(np.allclose(g[i], -course.dagger(g[i])) for i in (1, 2, 3)))
    rng = np.random.default_rng(12)
    worst = 0.0
    for _ in range(100):
        p, m = rng.normal(size=3), rng.uniform(0.1, 2.0)
        w = np.linalg.eigvalsh(course.dirac_hamiltonian(p, m))
        e = math.sqrt(p @ p + m * m)
        worst = max(worst, np.abs(w - [-e, -e, e, e]).max())
    print("  100 random (p, m): eigenvalues = -E, -E, +E, +E with E = sqrt(p^2 + m^2)")
    check("free Dirac spectrum +-sqrt(p^2 + m^2), each twice (to 1e-12)", worst < 1e-12)

    print("  (b) Dirac-Coulomb levels vs the fine-structure formula (Chapter 9)")

    def fs(n, j, z):  # binding 1 − E/mc² from the α⁴ formula
        return (z * alpha) ** 2 / (2 * n**2) * (1 + (z * alpha / n) ** 2 * (n / (j + 0.5) - 0.75))

    for name, n, j in (("1s1/2", 1, 0.5), ("2s1/2 = 2p1/2", 2, 0.5), ("2p3/2", 2, 1.5)):
        b = course.dirac_hydrogen_energy(n, j, binding=True)
        print(f"  H {name:13s}: binding {b * mc2_ev:.7f} eV, Dirac - formula = "
              f"{(fs(n, j, 1) - b) * mc2_ev * 1e9:.4f} neV")
        jh = j + 0.5
        b_cf = 1 - (1 + (alpha / (n - jh + math.sqrt(jh**2 - alpha**2))) ** 2) ** -0.5
        check_close(f"{name}: binding vs 1 - [1 + (alpha/(n - j - 1/2 + sqrt((j + 1/2)^2 - alpha^2)))^2]^(-1/2) (rel)",
                    b / b_cf, 1.0, 1e-10)
        check(f"{name}: |Dirac - formula| < alpha^6 mc^2", abs(fs(n, j, 1) - b) < alpha**6)
    ratio = [(fs(1, 0.5, z) - course.dirac_hydrogen_energy(1, 0.5, z, binding=True)) / (z * alpha) ** 6 for z in (1, 10)]
    print(f"  1s: (Dirac - formula)/(Z alpha)^6 = {ratio[0]:.6f} (Z = 1), {ratio[1]:.6f} (Z = 10)")
    check_close("1s alpha^6 coefficient vs sqrt(1 - x^2) = 1 - x^2/2 - x^4/8 - x^6/16: -1/16", ratio[0], -1 / 16, 1e-5)
    e1 = course.dirac_hydrogen_energy(1, 0.5)
    b1 = course.dirac_hydrogen_energy(1, 0.5, binding=True) * mc2_ev
    check_close("1s: E = mc^2 sqrt(1 - alpha^2)", e1, math.sqrt(1 - alpha**2), 1e-15)
    split = (course.dirac_hydrogen_energy(2, 0.5, binding=True) - course.dirac_hydrogen_energy(2, 1.5, binding=True)) * mc2_ev
    print(f"  2p3/2 - 2p1/2 (Dirac): {split * course.EV / course.H_PLANCK / 1e9:.5f} GHz")
    check_close("2p splitting vs alpha^4 mc^2/32 (GHz, to O(alpha^6))", split * course.EV / course.H_PLANCK / 1e9,
                alpha**4 * mc2_ev / 32 * course.EV / course.H_PLANCK / 1e9, 1e-3)

    print("  (c) Dirac Landau levels (m = 1, qB = 0.1): sqrt(m^2 + 2 n qB) and g = 2")
    lev = course.dirac_landau_levels(1.0, 0.1, 80)[:7]
    print("  lowest positive levels:", " ".join(f"{x:.8f}" for x in lev))
    exact = [math.sqrt(1 + 0.2 * n) for n in (0, 1, 1, 2, 2, 3, 3)]
    check("levels = sqrt(1 + 0.2 n): n = 0 once, n >= 1 twice (to 1e-10)", np.allclose(lev, exact, atol=1e-10))
    print(f"  E_1 - m = {lev[1] - 1:.8f}; non-relativistic n qB/m = 0.1")
    check_close("E_1 - m vs sqrt(1.2) - 1", lev[1] - 1, math.sqrt(1.2) - 1, 1e-10)

    print("  (d) the Klein step: m = 1, E = 2, V0 = 5 (Klein zone V0 > E + m)")
    for branch in ("group", "phase"):
        r_, t_ = course.dirac_step_coefficients(2.0, 5.0, 1.0, branch)
        print(f"  {branch:5s} velocity choice: R = {r_:.6f}, T = {t_:.6f}, R + T = {r_ + t_:.6f}")
        kappa = (1 if branch == "group" else -1) * math.sqrt(6)   # r = (q/k)(E+m)/(E−V₀+m) = ∓√6
        check_close(f"{branch}: R = ((1 - r)/(1 + r))^2, r = {kappa:+.4f}", r_, ((1 - kappa) / (1 + kappa)) ** 2, 1e-12)
        check_close(f"{branch}: R + T = 1", r_ + t_, 1.0, 1e-12)

    exercise_answers()
    # 1. traces and gamma5
    g = course.dirac_gammas()
    g5 = course.dirac_gamma5(g)
    tr = np.array([[np.trace(g[a] @ g[b]).real for b in range(4)] for a in range(4)])
    check("ex1 Tr(g^mu g^nu) = 4 g^{mu nu}", np.allclose(tr, 4 * g_metric))
    check("ex1 gamma5^2 = 1, {gamma5, g^mu} = 0, Tr gamma5 = 0",
          np.allclose(g5 @ g5, np.eye(4)) and all(np.allclose(course.anticommutator(g5, g[a]), 0) for a in range(4))
          and abs(np.trace(g5)) < 1e-15)
    gw = course.dirac_gammas("weyl")
    u = np.array([[1, 0, -1, 0], [0, 1, 0, -1], [1, 0, 1, 0], [0, 1, 0, 1]]) / math.sqrt(2)
    check("ex1 Weyl = U Dirac U^dag, U = [[1, -1], [1, 1]]/sqrt2", all(np.allclose(u @ g[a] @ u.T, gw[a]) for a in range(4)))
    check("ex1 Weyl gamma5 = diag(-1, -1, 1, 1)", np.allclose(course.dirac_gamma5(gw), np.diag([-1, -1, 1, 1])))
    # 2. Klein–Gordon hydrogen
    kg = (course.klein_gordon_hydrogen_energy(2, 0, binding=True)
          - course.klein_gordon_hydrogen_energy(2, 1, binding=True)) * mc2_ev
    kg_ghz = kg * course.EV / course.H_PLANCK / 1e9
    print(f"  ex2: Klein-Gordon 2p - 2s = {kg_ghz:.3f} GHz (Dirac: 2s1/2 = 2p1/2)")
    check_close("ex2 KG 2p - 2s vs alpha^2 Ry/6 (GHz)", kg_ghz, alpha**2 * course.RYDBERG_EV / 6 * course.EV / course.H_PLANCK / 1e9, 0.01)
    # 3. a free spinor at p = (0.3, -0.4, 1.2)
    p = np.array([0.3, -0.4, 1.2])
    hp = course.dirac_hamiltonian(p, 1.0)
    w = np.linalg.eigvalsh(hp)
    sig = [np.kron(np.eye(2), s) for s in course.PAULI]                # Σ_i = diag(σ_i, σ_i)
    hel = sum(pi * s for pi, s in zip(p, sig)) / np.linalg.norm(p)
    print(f"  ex3: eigenvalues {w[0]:.6f} {w[1]:.6f} {w[2]:.6f} {w[3]:.6f}; ||[H, Sigma_z]|| = "
          f"{np.linalg.norm(course.commutator(hp, sig[2])):.6f}")
    check_close("ex3 E = sqrt(2.69)", w[3], math.sqrt(2.69), 1e-12)
    check("ex3 helicity Sigma.p/|p| commutes with H", np.allclose(course.commutator(hp, hel), 0))
    check_close("ex3 ||[H, Sigma_z]||_F = 4 |p_perp|", np.linalg.norm(course.commutator(hp, sig[2])),
                4 * math.hypot(0.3, 0.4), 1e-12)
    # 4. hydrogen 1s
    print(f"  ex4: 1s binding {b1:.6f} eV vs Ry {course.RYDBERG_EV:.6f} eV: difference {(b1 - course.RYDBERG_EV) * 1e6:.2f} micro-eV")
    check_close("ex4 difference = alpha^4 mc^2/8 + alpha^6 mc^2/16 (micro-eV)", (b1 - course.RYDBERG_EV) * 1e6,
                (alpha**4 / 8 + alpha**6 / 16) * mc2_ev * 1e6, 1e-4)
    # 5. hydrogen-like uranium
    bu = course.dirac_hydrogen_energy(1, 0.5, 92, binding=True) * mc2_ev / 1e3
    print(f"  ex5: U91+ 1s binding: Dirac {bu:.3f} keV, Bohr {92**2 * course.RYDBERG_EV / 1e3:.3f} keV, "
          f"alpha^4 formula {fs(1, 0.5, 92) * mc2_ev / 1e3:.3f} keV; critical Z = 1/alpha = {1 / alpha:.3f}")
    check_close("ex5 Dirac 1s binding = mc^2 (1 - sqrt(1 - (92 alpha)^2)) (keV)", bu,
                (1 - math.sqrt(1 - (92 * alpha) ** 2)) * mc2_ev / 1e3, 1e-9)
    with np.errstate(invalid="ignore"):
        check("ex5 Z = 138: 1s energy not real", bool(np.isnan(course.dirac_hydrogen_energy(1, 0.5, 138))))
    # 6. the step below and inside the gap
    r_low, t_low = course.dirac_step_coefficients(2.0, 0.5, 1.0)
    r_gap, _ = course.dirac_step_coefficients(2.0, 2.0, 1.0)
    k, q = math.sqrt(3), math.sqrt(1.5**2 - 1)
    rr = (q / k) * 3 / (1.5 + 1)
    print(f"  ex6: V0 = 0.5: R = {r_low:.6f}, T = {t_low:.6f}; V0 = 2 (gap): R = {r_gap:.6f}")
    check_close("ex6 V0 = 0.5 vs closed form", r_low, ((1 - rr) / (1 + rr)) ** 2, 1e-12)
    check_close("ex6 gap: total reflection", r_gap, 1.0, 0.0)
    # 7. Zitterbewegung
    pz, m = 1 / math.sqrt(2), 1.0
    e = math.sqrt(pz**2 + m**2)
    ts = np.linspace(0, 10, 101)
    v = course.zitterbewegung_velocity(pz, m, ts)
    closed = m * pz / e**2 * (1 - np.cos(2 * e * ts))
    w_si = 2 * mc2_ev * course.EV / course.HBAR
    amp_si = course.HBAR / (2 * course.M_E * course.C_LIGHT)
    print(f"  ex7: max|<v_z> - (mp/E^2)(1 - cos 2Et)| < 1e-12: {np.abs(v - closed).max() < 1e-12}; "
          f"amplitude mp/(2E^3) = {m * pz / (2 * e**3):.6f}/m")
    print(f"  ex7: electron: 2mc^2/hbar = {w_si:.4e} rad/s, hbar/(2mc) = {amp_si:.4e} m")
    check("ex7 evolved velocity = closed form", np.abs(v - closed).max() < 1e-12)
    check_close("ex7 amplitude at p = m/sqrt2 = 1/(3 sqrt 3)", m * pz / (2 * e**3), 1 / (3 * math.sqrt(3)), 1e-12)
    check_close("ex7 omega (1e21 rad/s) vs CODATA 2 m_e c^2 (MeV) / hbar (eV s)", w_si / 1e21,
                2 * _codata("electron mass energy equivalent in MeV") * 1e6
                / _codata("reduced Planck constant in eV s") / 1e21, 1e-9)
    check_close("ex7 hbar/(2mc) = reduced Compton wavelength / 2 (1e-13 m)", amp_si * 1e13,
                _codata("reduced Compton wavelength") / 2 * 1e13, 1e-9)
    # 8. g - 2
    a_meas = _codata("electron mag. mom. anomaly")
    print(f"  ex8: alpha/2pi = {alpha / (2 * math.pi):.8f}; with -0.328479 (alpha/pi)^2: "
          f"{alpha / (2 * math.pi) - 0.328478965 * (alpha / math.pi) ** 2:.8f}; measured {a_meas:.8f}")
    check_close("ex8 Schwinger term within 0.2% of a_e (rel)", alpha / (2 * math.pi) / a_meas, 1.0, 2e-3)
    check_close("ex8 two-loop value vs a_e", alpha / (2 * math.pi) - 0.328478965 * (alpha / math.pi) ** 2, a_meas, 5e-8)


def _codata(name):
    from scipy import constants
    return constants.physical_constants[name][0]


TITLES = [
    'Density Operators and the Structure of Quantum Theory',
    'Symmetries, Conservation Laws and Time Reversal',
    'Adding Angular Momenta: Clebsch–Gordan and Wigner–Eckart',
    "Time-Dependent Perturbation Theory and Fermi's Golden Rule",
    'Adiabatic Evolution and Geometric Phases',
    'Scattering Theory in Three Dimensions',
    'The WKB Approximation and Semiclassical Physics',
    'Path Integrals in Quantum Mechanics',
    'Atomic Structure: Fine Structure, Zeeman and Hyperfine Effects',
    'Open Quantum Systems and Decoherence',
    'Quantum Information: Qubits, Gates and Algorithms',
    'Relativistic Quantum Mechanics: Klein–Gordon and Dirac',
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
