"""ch07.py - the worked examples of Chapter 7, Dirac Notation and Two-Level Systems.

Every number the chapter quotes is printed here and checked against an
independent value: a hand computation, a closed form, a second algorithm
(scipy.linalg.expm, numpy.linalg.eig, a Taylor series, an ODE solver) or an
identity such as trace = sum of eigenvalues. Units: hbar = 1 and times in
1/Omega for the two-level system, except where SI is stated.
"""

import math, sys
import numpy as np
from book_check import example, CHECK, CHECK_CLOSE, book_finish
import qm

from scipy import linalg, optimize
from scipy.integrate import solve_ivp


def cfmt(z):
    """A complex number with 8 decimals, as a+bi."""
    z = complex(z)
    re = 0.0 if abs(z.real) < 5e-9 else z.real
    im = 0.0 if abs(z.imag) < 5e-9 else z.imag
    return f"{re:.8f}{'+' if im >= 0 else '-'}{abs(im):.8f}i"


def maxabs(a):
    return float(np.max(np.abs(a)))


# Shared objects --------------------------------------------------------------
H6 = qm.random_hermitian(6, seed=7)
E6, V6 = qm.eigenstates(H6)
I6 = np.eye(6)

# =============================================================================
# 7.1 Kets, bras and bases
# =============================================================================
example("7.1", "Inner products in C^3")
psi = np.array([1, 1j, 1 - 1j]) / 2
phi = np.array([1, 1, 1j]) / math.sqrt(3)
e3 = np.array([0, 0, 1], dtype=complex)
n_psi = np.vdot(psi, psi)
n_phi = np.vdot(phi, phi)
phi_psi = np.vdot(phi, psi)
naive = np.dot(phi, psi)
c3 = np.vdot(e3, psi)
c3r = np.vdot(psi, e3)
print(f"<psi|psi> = {cfmt(n_psi)}   <phi|phi> = {cfmt(n_phi)}")
print(f"<phi|psi> = {cfmt(phi_psi)}   (orthogonal)")
print(f"without the conjugate, sum phi_j psi_j = {cfmt(naive)}")
print(f"<3|psi> = {cfmt(c3)}   <psi|3> = {cfmt(c3r)}")
# hand values: |1|^2+|i|^2+|1-i|^2 = 4, /4 = 1; (1 + i + (-i)(1-i))/(2 sqrt3) = 0
CHECK_CLOSE(abs(n_psi - 1), 0, 1e-15, "<psi|psi> = 1")
CHECK_CLOSE(abs(n_phi - 1), 0, 1e-15, "<phi|phi> = 1")
CHECK_CLOSE(abs(phi_psi), 0, 1e-15, "<phi|psi> = 0 by hand")
CHECK_CLOSE(abs(naive - (1 + 1j) / math.sqrt(3)), 0, 1e-15, "unconjugated sum = (1+i)/sqrt3")
CHECK_CLOSE(abs(c3 - (1 - 1j) / 2), 0, 1e-15, "<3|psi> = (1-i)/2")
CHECK_CLOSE(abs(c3r - np.conj(c3)), 0, 1e-15, "conjugate symmetry")

example("7.2", "Bras, antilinearity and the outer product")
chi = np.array([1, 2j, 0]) / math.sqrt(5)
bra_chi = chi.conj()                     # the row <chi|
chi_psi = bra_chi @ psi
c = 2j
anti = np.vdot(c * chi, psi)
outer = np.outer(psi, chi.conj())        # |psi><chi|
applied = outer @ chi
rank = np.linalg.matrix_rank(outer)
print(f"<chi|psi> = {cfmt(chi_psi)}   hand: 3/(2 sqrt 5) = {3 / (2 * math.sqrt(5)):.8f}")
print(f"<(2i)chi|psi> = {cfmt(anti)}   = (2i)* <chi|psi>")
print(f"|psi><chi| applied to |chi> gives |psi> to 1e-15: {maxabs(applied - psi) < 1e-15}")
print(f"rank of |psi><chi| = {rank},  Tr |psi><chi| = {cfmt(np.trace(outer))}")
CHECK_CLOSE(abs(chi_psi - 3 / (2 * math.sqrt(5))), 0, 1e-15, "<chi|psi> = 3/(2 sqrt5)")
CHECK_CLOSE(abs(anti - (-2j) * chi_psi), 0, 1e-15, "antilinear in the bra")
CHECK(maxabs(applied - psi) < 1e-15, "|psi><chi|chi> = |psi>")
CHECK(rank == 1, "outer product has rank 1")
CHECK_CLOSE(abs(np.trace(outer) - chi_psi), 0, 1e-15, "Tr |psi><chi| = <chi|psi>")

example("7.3", "Global and relative phases")
basis = np.eye(3)
probs = np.abs(basis.conj().T @ psi) ** 2
psi_g = np.exp(0.7j) * psi
probs_g = np.abs(basis.conj().T @ psi_g) ** 2
psi_r = np.array([1, -1j, 1 - 1j]) / 2      # relative phase of component 2 flipped
probs_r = np.abs(basis.conj().T @ psi_r) ** 2
plus_i = np.array([1, 1j, 0]) / math.sqrt(2)
p_psi = abs(np.vdot(plus_i, psi)) ** 2
p_psi_g = abs(np.vdot(plus_i, psi_g)) ** 2
p_psi_r = abs(np.vdot(plus_i, psi_r)) ** 2
print("probabilities in the basis {|1>,|2>,|3>}:")
print(f"  psi              {probs[0]:.4f} {probs[1]:.4f} {probs[2]:.4f}")
print(f"  e^(0.7i) psi     {probs_g[0]:.4f} {probs_g[1]:.4f} {probs_g[2]:.4f}")
print(f"  psi' (i -> -i)   {probs_r[0]:.4f} {probs_r[1]:.4f} {probs_r[2]:.4f}")
print("probability of |+i> = (|1> + i|2>)/sqrt2:")
print(f"  psi {p_psi:.4f}   e^(0.7i) psi {p_psi_g:.4f}   psi' {p_psi_r:.4f}")
CHECK(np.allclose(probs, [0.25, 0.25, 0.5], atol=1e-15), "probabilities 1/4, 1/4, 1/2")
CHECK(np.allclose(probs_g, probs, atol=1e-15), "global phase changes no probability")
CHECK(np.allclose(probs_r, probs, atol=1e-15), "relative phase invisible in this basis")
CHECK_CLOSE(p_psi, 0.5, 1e-15, "|<+i|psi>|^2 = |1+1|^2/8 = 1/2")
CHECK_CLOSE(p_psi_g, 0.5, 1e-15, "global phase: same")
CHECK_CLOSE(p_psi_r, 0.0, 1e-15, "|<+i|psi'>|^2 = |1-1|^2/8 = 0")

example("7.4", "Completeness in C^2")
plus = np.array([1, 1]) / math.sqrt(2)
minus = np.array([1, -1]) / math.sqrt(2)
proj_sum = np.outer(plus, plus.conj()) + np.outer(minus, minus.conj())
v = np.array([0.6, 0.8j])
cp, cm = np.vdot(plus, v), np.vdot(minus, v)
rebuilt = cp * plus + cm * minus
only_plus = cp * plus
print(f"|+><+| + |-><-| = 1 to 1e-15: {maxabs(proj_sum - np.eye(2)) < 1e-15}")
print(f"<+|v> = {cfmt(cp)}   <-|v> = {cfmt(cm)}")
print(f"|<+|v>|^2 = {abs(cp)**2:.4f}   |<-|v>|^2 = {abs(cm)**2:.4f}   sum = {abs(cp)**2 + abs(cm)**2:.4f}")
print(f"rebuilt from both, to 1e-15: {maxabs(rebuilt - v) < 1e-15};  "
      f"from |+> alone: norm {np.linalg.norm(only_plus):.6f}")
CHECK(maxabs(proj_sum - np.eye(2)) < 1e-15, "completeness")
CHECK_CLOSE(abs(cp - (0.6 + 0.8j) / math.sqrt(2)), 0, 1e-15, "<+|v> = (0.6+0.8i)/sqrt2")
CHECK_CLOSE(abs(cm - (0.6 - 0.8j) / math.sqrt(2)), 0, 1e-15, "<-|v> = (0.6-0.8i)/sqrt2")
CHECK_CLOSE(abs(cp) ** 2, 0.5, 1e-15, "probability 1/2")
CHECK(maxabs(rebuilt - v) < 1e-15, "Sum |n><n|v> = v")
CHECK_CLOSE(np.linalg.norm(only_plus), math.sqrt(0.5), 1e-15, "half the vector is lost without |->")
CHECK_CLOSE(math.degrees(np.angle(cp)), 53.13, 5e-3, "text: phases +-53.13 deg")
CHECK_CLOSE(math.degrees(np.angle(cm)), -53.13, 5e-3, "text: phases +-53.13 deg")

example("7.5", "The momentum wave function as a change of basis")
sigma0, k0 = 1.0, 2.0
xg = np.linspace(-20, 20, 1601)
hx = xg[1] - xg[0]
psix = qm.gaussian_packet(xg, sigma0, k0)
p_pts = np.array([1.0, 2.0, 3.0])
kernel = np.exp(-1j * np.outer(p_pts, xg)) / math.sqrt(2 * math.pi)     # <p|x>, hbar = 1
phi_sum = kernel @ psix * hx
phi_exact = (2 * sigma0**2 / math.pi) ** 0.25 * np.exp(-sigma0**2 * (p_pts - k0) ** 2)
pf, phif = qm.momentum_distribution(psix, xg, pad=4)
wts = np.abs(phif) ** 2 * (pf[1] - pf[0])
pmean = float(np.sum(pf * wts))
pspread = float(np.sqrt(np.sum((pf - pmean) ** 2 * wts)))
print("Gaussian, sigma0 = 1, k0 = 2 (hbar = 1); phi(p) = sum_j <p|x_j> psi(x_j) h")
for p_, a, b in zip(p_pts, phi_sum, phi_exact):
    print(f"  p = {p_:.0f}: sum {cfmt(a)}   closed form {b:.8f}")
print(f"FFT route (momentum_distribution): <p> = {pmean:.6f}   Delta p = {pspread:.6f}")
for a, b in zip(phi_sum, phi_exact):
    CHECK_CLOSE(abs(a - b), 0, 1e-12, "direct change of basis = closed-form phi(p)")
CHECK_CLOSE(pmean, k0, 1e-9, "<p> = hbar k0")
CHECK_CLOSE(pspread, 1 / (2 * sigma0), 1e-9, "Delta p = hbar/(2 sigma0)")

example("7.6", "sigma_z seen from the |+>, |-> basis")
S = np.array([plus.conj(), minus.conj()])          # S_mn = <m'|n>
sz_new = S @ qm.SIGMA_Z @ qm.dagger(S)
v_new = S @ v
ez_old = qm.expectation(qm.SIGMA_Z, v).real
ez_new = qm.expectation(sz_new, v_new).real
print("S = (1/sqrt2) [[1, 1], [1, -1]],  S sigma_z S^dagger =")
print("  " + str(np.rint(sz_new.real).astype(int).tolist()) + "  (= sigma_x)")
print(f"S^dagger S = 1 to 1e-15: {maxabs(qm.dagger(S) @ S - np.eye(2)) < 1e-15}")
print(f"<sigma_z> for v = (0.6, 0.8i): old basis {ez_old:+.4f}, new basis {ez_new:+.4f}")
CHECK(maxabs(sz_new - qm.SIGMA_X) < 1e-15, "S sigma_z S^dagger = sigma_x")
CHECK(maxabs(qm.dagger(S) @ S - np.eye(2)) < 1e-15, "S unitary")
CHECK_CLOSE(ez_old, 0.36 - 0.64, 1e-15, "<sigma_z> = 0.36 - 0.64")
CHECK_CLOSE(ez_new, -0.28, 1e-15, "basis-independent expectation")

# =============================================================================
# 7.2 Hermitian operators and the spectral theorem
# =============================================================================
example("7.7", "The adjoint and a Hermitian test matrix")
rng = np.random.default_rng(1)
A = rng.normal(size=(6, 6)) + 1j * rng.normal(size=(6, 6))
f6 = rng.normal(size=6) + 1j * rng.normal(size=6)
g6 = rng.normal(size=6) + 1j * rng.normal(size=6)
lhs = np.vdot(f6, A @ g6)
rhs = np.vdot(qm.dagger(A) @ f6, g6)
herm_dev = maxabs(H6 - qm.dagger(H6))
print(f"random A: <f|Ag> = <A^dagger f|g> to 1e-12: {abs(lhs - rhs) < 1e-12}   (A is not Hermitian: max|A - A^dagger| = {maxabs(A - qm.dagger(A)):.3f})")
print(f"random_hermitian(6, seed=7): H - H^dagger = 0 exactly: {herm_dev == 0.0}")
print("diagonal of H:", " ".join(f"{d.real:+.4f}" for d in np.diag(H6)))
print(f"Im H_nn = 0 exactly: {maxabs(np.diag(H6).imag) == 0.0}")
CHECK(abs(lhs - rhs) < 1e-12, "definition of the adjoint")
CHECK(maxabs(A - qm.dagger(A)) > 1, "random A is not Hermitian")
CHECK(herm_dev == 0.0, "(M + M^dagger)/2 is exactly Hermitian")
CHECK(maxabs(np.diag(H6).imag) == 0.0, "Hermitian diagonal is real")

example("7.8", "Real eigenvalues and orthogonal eigenvectors")
ev_general = np.linalg.eigvals(H6)                  # does not assume Hermitian
ev_sorted = np.sort(ev_general.real)
print("eigenvalues (general solver):", " ".join(f"{x:+.4f}" for x in ev_sorted))
print(f"max |Im E| < 1e-13: {maxabs(ev_general.imag) < 1e-13};  sum E_n = {ev_sorted.sum():+.6f},  Tr H = {np.trace(H6).real:+.6f}")
print(f"eigenvector matrix: V^dagger V = 1 to 1e-13: {maxabs(qm.dagger(V6) @ V6 - I6) < 1e-13}")
Nn = np.array([[1.0, 1.0], [0.0, 2.0]])
wn, vn = np.linalg.eig(Nn)
Rr = np.array([[0.0, 1.0], [-1.0, 0.0]])
wr = np.linalg.eigvals(Rr)
print(f"non-Hermitian [[1,1],[0,2]]: eigenvalues {sorted(wn.real)[0]:.0f}, {sorted(wn.real)[1]:.0f};  "
      f"|<v1|v2>| = {abs(np.vdot(vn[:, 0], vn[:, 1])):.8f}")
print(f"real antisymmetric [[0,1],[-1,0]]: eigenvalues {cfmt(sorted(wr, key=lambda z: z.imag)[0])}, {cfmt(sorted(wr, key=lambda z: z.imag)[1])}")
CHECK(maxabs(ev_general.imag) < 1e-13, "Hermitian: eigenvalues real")
CHECK_CLOSE(ev_sorted.sum(), np.trace(H6).real, 1e-13, "sum of eigenvalues = trace")
CHECK(np.allclose(ev_sorted, [-3.7781, -2.3690, -0.1787, 0.9220, 2.2881, 3.3366], atol=5e-5),
      "eigenvalues as DOCUMENTATION.md quotes")
CHECK(np.allclose(ev_sorted, E6, atol=1e-12), "general and Hermitian solvers agree")
CHECK(maxabs(qm.dagger(V6) @ V6 - I6) < 1e-13, "orthonormal eigenvectors")
CHECK_CLOSE(abs(np.vdot(vn[:, 0], vn[:, 1])), 1 / math.sqrt(2), 1e-12, "non-Hermitian: overlap 1/sqrt2")
CHECK(np.allclose(sorted(wr, key=lambda z: z.imag), [-1j, 1j], atol=1e-15), "antisymmetric: eigenvalues +-i")

example("7.9", "An expectation value, computed and measured")
u6 = np.ones(6, dtype=complex) / math.sqrt(6)
amps = qm.dagger(V6) @ u6
pn = np.abs(amps) ** 2
mean_spec = float(np.sum(E6 * pn))
mean_sand = qm.expectation(H6, u6).real
mean_hand = float(np.sum(H6).real / 6)
spread = qm.operator_spread(H6, u6)
rng = np.random.default_rng(2026)
N = 100_000
outcomes = rng.choice(E6, size=N, p=pn / pn.sum())
smean = float(outcomes.mean())
print("P(E_n) = |<n|u>|^2:", " ".join(f"{x:.4f}" for x in pn), f"  sum {pn.sum():.6f}")
print(f"<H> = sum E_n P(E_n) = {mean_spec:+.6f}   <u|H|u> = {mean_sand:+.6f}   (sum of all H_ij)/6 = {mean_hand:+.6f}")
print(f"Delta H = {spread:.6f};  mean of {N} simulated measurements = {smean:+.4f}")
CHECK_CLOSE(pn.sum(), 1.0, 1e-14, "probabilities sum to 1")
CHECK_CLOSE(mean_spec, mean_hand, 1e-13, "spectral mean = (sum H_ij)/6")
CHECK_CLOSE(mean_sand, mean_hand, 1e-13, "sandwich = (sum H_ij)/6")
CHECK(abs(smean - mean_hand) < 4 * spread / math.sqrt(N), "sample mean within 4 standard errors")
se = spread / math.sqrt(N)
CHECK_CLOSE(abs(smean - mean_hand), 0.0064, 5e-5, "text: sample mean off by 0.0064")
CHECK_CLOSE(se, 0.0074, 5e-5, "text: standard error 0.0074")
CHECK(0.85 < abs(smean - mean_hand) / se < 0.89, "text: 0.87 standard errors")
CHECK_CLOSE(pn[0], 0.7396, 5e-5, "text: 74% lowest level")

example("7.10", "The spectral theorem for the 6x6 matrix")
completeness = maxabs(V6 @ qm.dagger(V6) - I6)
rebuild = sum(E6[n] * np.outer(V6[:, n], V6[:, n].conj()) for n in range(6))
print("random Hermitian 6x6 (seed 7): eigenvalues", " ".join(f"{x:+.4f}" for x in E6))
print(f"completeness  max |sum |n><n| - 1| < 1e-13: {completeness < 1e-13}")
print(f"spectral theorem  max |sum E_n |n><n| - H| < 1e-13: {maxabs(rebuild - H6) < 1e-13}")
CHECK(completeness < 1e-13, "completeness")
CHECK(maxabs(rebuild - H6) < 1e-13, "H = sum E_n |n><n|")

example("7.11", "Projectors and probabilities")
P = [np.outer(V6[:, n], V6[:, n].conj()) for n in range(6)]
idem = max(maxabs(Pn @ Pn - Pn) for Pn in P)
herm = max(maxabs(Pn - qm.dagger(Pn)) for Pn in P)
cross = max(maxabs(P[m] @ P[n]) for m in range(6) for n in range(6) if m != n)
traces = [np.trace(Pn).real for Pn in P]
prob_proj = [qm.expectation(Pn, u6).real for Pn in P]
print(f"P_n^2 = P_n: {idem < 1e-14}   P_n^dagger = P_n: {herm < 1e-14}   P_m P_n = 0 (m != n): {cross < 1e-14}")
print("Tr P_n:", " ".join(f"{t:.6f}" for t in traces))
print("<u|P_n|u>:", " ".join(f"{x:.4f}" for x in prob_proj))
CHECK(idem < 1e-14 and herm < 1e-14 and cross < 1e-14, "projector algebra")
CHECK(np.allclose(traces, 1, atol=1e-14), "Tr P_n = 1")
CHECK(np.allclose(prob_proj, pn, atol=1e-14), "<u|P_n|u> = |<n|u>|^2")

example("7.12", "Functions of an operator")
theta = 0.8
w2, v2 = np.linalg.eigh(qm.SIGMA_X)
f_spec = (v2 * np.exp(1j * theta * w2)) @ qm.dagger(v2)
f_closed = math.cos(theta) * np.eye(2) + 1j * math.sin(theta) * qm.SIGMA_X
f_series = np.zeros((2, 2), dtype=complex)
term = np.eye(2, dtype=complex)
for kk in range(1, 40):
    f_series += term
    term = term @ (1j * theta * qm.SIGMA_X) / kk
elementwise = np.exp(1j * theta * qm.SIGMA_X)
print(f"exp(i 0.8 sigma_x): spectral = closed form to 1e-15: {maxabs(f_spec - f_closed) < 1e-15}; "
      f"Taylor series too: {maxabs(f_series - f_closed) < 1e-15}")
print(f"  entries: {cfmt(f_spec[0,0])} on the diagonal, {cfmt(f_spec[0,1])} off it")
print(f"elementwise np.exp: diagonal {cfmt(elementwise[0,0])}  (wrong: should be cos 0.8 = {math.cos(theta):.8f})")
Apos = H6 - (E6[0] - 1.0) * I6                       # eigenvalues >= 1
wa, va = np.linalg.eigh(Apos)
root = (va * np.sqrt(wa)) @ qm.dagger(va)
print(f"square root of A = H - (E_1 - 1): sqrt(A)^2 = A to 1e-13: {maxabs(root @ root - Apos) < 1e-13}")
CHECK(maxabs(f_spec - f_closed) < 1e-15, "spectral exp = closed form")
CHECK(maxabs(f_series - f_closed) < 1e-15, "Taylor series = closed form")
CHECK_CLOSE(abs(f_spec[0, 0] - math.cos(theta)), 0, 1e-15, "diagonal cos 0.8")
CHECK_CLOSE(abs(f_spec[0, 1] - 1j * math.sin(theta)), 0, 1e-15, "off-diagonal i sin 0.8")
CHECK_CLOSE(abs(elementwise[0, 0] - 1), 0, 1e-15, "elementwise exp gives e^0 = 1 on the diagonal")
CHECK(maxabs(root @ root - Apos) < 1e-13, "sqrt(A)^2 = A")

# =============================================================================
# 7.3 Time evolution and unitary operators
# =============================================================================
example("7.13", "The eigenvector matrix as a unitary change of basis")
S6 = qm.dagger(V6)                                    # S_mn = <m'|n>, rows are bras of eigenvectors
H_energy = S6 @ H6 @ qm.dagger(S6)
rng = np.random.default_rng(5)
a6 = rng.normal(size=6) + 1j * rng.normal(size=6)
b6 = rng.normal(size=6) + 1j * rng.normal(size=6)
print(f"S^dagger S = 1 to 1e-13: {maxabs(qm.dagger(S6) @ S6 - I6) < 1e-13}")
print(f"S H S^dagger = diag(E_1, ..., E_6) to 1e-13: {maxabs(H_energy - np.diag(E6)) < 1e-13}")
print(f"<Sa|Sb> = <a|b> to 1e-12: {abs(np.vdot(S6 @ a6, S6 @ b6) - np.vdot(a6, b6)) < 1e-12};  "
      f"|Sa| = {np.linalg.norm(S6 @ a6):.8f}, |a| = {np.linalg.norm(a6):.8f}")
CHECK(maxabs(qm.dagger(S6) @ S6 - I6) < 1e-13, "S unitary")
CHECK(maxabs(H_energy - np.diag(E6)) < 1e-13, "S H S^dagger = diag(E_n)")
CHECK(abs(np.vdot(S6 @ a6, S6 @ b6) - np.vdot(a6, b6)) < 1e-12, "inner products preserved")
CHECK_CLOSE(np.linalg.norm(S6 @ a6), np.linalg.norm(a6), 1e-13, "norm preserved")

example("7.14", "U(t) two ways")
t25 = 2.5
U25 = qm.unitary_propagator(H6, t25)
U_expm = linalg.expm(-1j * H6 * t25)
U1, U15 = qm.unitary_propagator(H6, 1.0), qm.unitary_propagator(H6, 1.5)
psi6 = np.zeros(6, dtype=complex)
psi6[0] = 1.0
print(f"U(2.5) from the eigendecomposition = scipy expm(-iHt) to 1e-12: {maxabs(U25 - U_expm) < 1e-12}")
print(f"U^dagger U = 1 to 1e-13: {maxabs(qm.dagger(U25) @ U25 - I6) < 1e-13}")
print(f"U(1) U(1.5) = U(2.5) to 1e-12: {maxabs(U1 @ U15 - U25) < 1e-12}")
print(f"U(-2.5) = U(2.5)^dagger to 1e-12: {maxabs(qm.unitary_propagator(H6, -t25) - qm.dagger(U25)) < 1e-12}")
print(f"core evolve(H, psi, t) = U(t) psi to 1e-12: {maxabs(qm.evolve(H6, psi6, t25) - U25 @ psi6) < 1e-12}")
CHECK(maxabs(U25 - U_expm) < 1e-12, "spectral U = Pade expm")
CHECK(maxabs(qm.dagger(U25) @ U25 - I6) < 1e-13, "U unitary")
CHECK(maxabs(U1 @ U15 - U25) < 1e-12, "group property")
CHECK(maxabs(qm.unitary_propagator(H6, -t25) - qm.dagger(U25)) < 1e-12, "U(-t) = U(t)^dagger")
CHECK(maxabs(qm.evolve(H6, psi6, t25) - U25 @ psi6) < 1e-12, "evolve = U psi")

example("7.15", "Eigenvalues and determinant of U(2.5)")
lam = np.linalg.eigvals(U25)
detU = np.linalg.det(U25)
det_closed = np.exp(-1j * np.trace(H6).real * t25)
print(f"every eigenvalue of U has |lambda| = 1 to 1e-13: {maxabs(np.abs(lam) - 1) < 1e-13}")
print(f"det U = {cfmt(detU)}   exp(-i Tr H t) = {cfmt(det_closed)}   (Tr H = {np.trace(H6).real:+.6f})")
CHECK(maxabs(np.abs(lam) - 1) < 1e-13, "unit-modulus eigenvalues")
CHECK(abs(detU - det_closed) < 1e-12, "det U = exp(-i Tr H t)")
CHECK_CLOSE(np.angle(detU), -0.5527, 5e-5, "text: phase -0.5527 rad")
CHECK_CLOSE(math.cos(0.5527), 0.8511, 5e-5, "text: cos 0.5527")
CHECK_CLOSE(math.sin(0.5527), 0.5250, 5e-5, "text: sin 0.5527")
lam_sorted = np.sort(np.angle(lam) % (2 * math.pi))
want_sorted = np.sort((-E6 * t25) % (2 * math.pi))
CHECK(np.allclose(lam_sorted, want_sorted, atol=1e-12), "eigenphases are -E_n t mod 2 pi")

example("7.16", "Stationary states and a Bohr frequency")
ts = np.linspace(0, 20, 401)
v0 = V6[:, 0]
dens_dev = max(maxabs(np.abs(qm.evolve(H6, v0, t)) ** 2 - np.abs(v0) ** 2) for t in ts[::40])
sup = (V6[:, 0] + V6[:, 1]) / math.sqrt(2)
Aobs = np.diag([1.0, 0, 0, 0, 0, 0]).astype(complex)       # population of basis state |1>
omega10 = E6[1] - E6[0]
T10 = 2 * math.pi / omega10
a00 = np.vdot(V6[:, 0], Aobs @ V6[:, 0]).real
a11 = np.vdot(V6[:, 1], Aobs @ V6[:, 1]).real
a01 = np.vdot(V6[:, 0], Aobs @ V6[:, 1])
mean_num = np.array([qm.expectation(Aobs, qm.evolve(H6, sup, t)).real for t in ts])
mean_formula = (a00 + a11) / 2 + np.real(a01 * np.exp(-1j * omega10 * ts))
pops = np.array([np.abs(qm.evolve(H6, psi6, t)) ** 2 for t in ts])
print(f"eigenstate |1>: |<j|psi(t)>|^2 unchanged over t in [0, 20] to 1e-13: {dens_dev < 1e-13}")
print(f"superposition (|1>+|2>)/sqrt2: Bohr frequency E_2 - E_1 = {omega10:.6f}, period {T10:.6f}")
print(f"  <A>(t) = (A_11+A_22)/2 + Re(A_12 e^(-i w t)) matches evolution at 401 times to 1e-12: "
      f"{maxabs(mean_num - mean_formula) < 1e-12}")
lo_, hi_ = (a00 + a11) / 2 - abs(a01), (a00 + a11) / 2 + abs(a01)
print(f"  A = |e_1><e_1|: <A> swings between (A_11+A_22)/2 -+ |A_12| = {lo_:.4f} and {hi_:.4f}")
CHECK(mean_num.min() >= lo_ - 1e-12 and mean_num.max() <= hi_ + 1e-12, "<A> within the predicted band")
CHECK(abs(mean_num.max() - hi_) < 1e-2 and abs(mean_num.min() - lo_) < 1e-2, "band edges reached on the grid")
print(f"start in basis vector e_1: populations add to 1 at all 401 times to 1e-13: {maxabs(pops.sum(axis=1) - 1) < 1e-13}")
CHECK(dens_dev < 1e-13, "stationary density")
CHECK_CLOSE(omega10, -2.36897062 + 3.77807692, 1e-7, "Bohr frequency from the quoted eigenvalues")
CHECK(maxabs(mean_num - mean_formula) < 1e-12, "Bohr-frequency formula")
CHECK_CLOSE(qm.expectation(Aobs, qm.evolve(H6, sup, T10)).real, qm.expectation(Aobs, sup).real, 1e-12,
            "periodic with T = 2 pi/(E_2 - E_1)")
CHECK(maxabs(pops.sum(axis=1) - 1) < 1e-13, "probability conserved")

example("7.17", "Reusing one propagator, and the Euler step that cannot")
dt, nsteps = 0.05, 400
Udt = qm.unitary_propagator(H6, dt)
state = psi6.copy()
euler = psi6.copy()
step = I6 - 1j * dt * H6
for _ in range(nsteps):
    state = Udt @ state
    euler = step @ euler
direct = qm.evolve(H6, psi6, nsteps * dt)
cn = np.abs(qm.dagger(V6) @ psi6) ** 2
euler_norm2_closed = float(np.sum(cn * (1 + (E6 * dt) ** 2) ** nsteps))
print(f"U(0.05) applied 400 times = U(20) psi to 1e-12: {maxabs(state - direct) < 1e-12};  "
      f"norm = 1 to 1e-13: {abs(np.linalg.norm(state) - 1) < 1e-13}")
print(f"Euler 1 - iH dt, 400 steps: norm^2 = {np.linalg.norm(euler)**2:.7e}   "
      f"closed form sum |c_n|^2 (1 + E_n^2 dt^2)^400 = {euler_norm2_closed:.7e}")
CHECK(maxabs(state - direct) < 1e-12, "repeated U(dt) = U(N dt)")
CHECK(abs(np.linalg.norm(state) - 1) < 1e-13, "norm conserved")
CHECK_CLOSE(np.linalg.norm(euler) ** 2, euler_norm2_closed, 1e-12, "Euler norm growth closed form")
CHECK(abs(np.max(np.abs(E6)) * dt - 0.19) < 0.005, "text: E dt = 0.19 for the fastest component")

# =============================================================================
# 7.4 The driven two-level system
# =============================================================================
example("7.18", "The rotating-wave approximation against the full drive")
Hr = qm.rabi_hamiltonian(1.0, 0.5)
er = np.linalg.eigvalsh(Hr)
print("rabi_hamiltonian(1.0, 0.5) = (1/2)[[0.5, 1], [1, -0.5]];  eigenvalues "
      f"{er[0]:+.6f}, {er[1]:+.6f}  (+-W/2, W = sqrt(1.25))")
CHECK(maxabs(Hr - 0.5 * np.array([[0.5, 1], [1, -0.5]])) == 0, "matrix as written")
CHECK(np.allclose(er, [-math.sqrt(1.25) / 2, math.sqrt(1.25) / 2], atol=1e-15), "eigenvalues +-W/2")


def full_drive(w0, rabi, t_end, n=801):
    """Interaction picture of H = hbar w0 |e><e| + hbar rabi cos(w0 t) sigma_x
    (resonant drive, no rotating-wave approximation); P_e on n times."""
    def rhs(t, y):
        cg, ce = y[0] + 1j * y[1], y[2] + 1j * y[3]
        k = rabi * math.cos(w0 * t)
        dg = -1j * k * np.exp(-1j * w0 * t) * ce
        de = -1j * k * np.exp(1j * w0 * t) * cg
        return [dg.real, dg.imag, de.real, de.imag]
    tt = np.linspace(0, t_end, n)
    sol = solve_ivp(rhs, (0, t_end), [1, 0, 0, 0], method="DOP853", rtol=1e-11, atol=1e-12, t_eval=tt)
    return tt, sol.y[2] ** 2 + sol.y[3] ** 2


print("resonant drive, Omega = 1, without the RWA (ODE solver) against Rabi's formula, 0 <= t <= 2 pi:")
print("  omega/Omega   max |P_full - P_RWA|   1 - P_full(pi)   (Omega/(4 omega))^2")
rwa_dev = []
for w0 in (10, 20, 40):
    tt, pf_ = full_drive(w0, 1.0, 2 * math.pi)
    dev = maxabs(pf_ - qm.rabi_probability(tt, 1.0, 0.0))
    miss = 1 - pf_[400]
    rwa_dev.append(dev)
    print(f"  {w0:11d}   {dev:20.4f}   {miss:14.2e}   {(1 / (4 * w0))**2:19.2e}")
    CHECK(abs(tt[400] - math.pi) < 1e-12, "sample 400 is t = pi")
    CHECK(abs(miss / (1 / (4 * w0)) ** 2 - 1) < 0.02, "1 - P(pi) = (Omega/4omega)^2 to 2%")
CHECK(1.8 < rwa_dev[0] / rwa_dev[1] < 2.2 and 1.8 < rwa_dev[1] / rwa_dev[2] < 2.2, "deviation falls as 1/omega")
CHECK(abs(rwa_dev[0] * 10 - 0.25) < 0.02, "max deviation ~ Omega/(4 omega)")

example("7.19", "Rabi's formula against numerical evolution")
t401 = np.linspace(0, 20, 401)
g = np.array([1, 0], dtype=complex)
P_num = np.array([abs(qm.evolve(Hr, g, s)[1]) ** 2 for s in t401])
P_form = qm.rabi_probability(t401, 1.0, 0.5)
W = math.sqrt(1.0 + 0.25)
tmax = math.pi / W
P_at = abs(qm.evolve(Hr, g, tmax)[1]) ** 2
Hres = qm.rabi_hamiltonian(1.0, 0.0)
P_pi = abs(qm.evolve(Hres, g, math.pi)[1]) ** 2
print(f"Omega = 1, Delta = 0.5: W = sqrt(Omega^2+Delta^2) = {W:.6f}, "
      f"P_max = Omega^2/W^2 = {1 / W**2:.4f} at t = pi/W = {tmax:.6f}")
print(f"numerical evolution = Rabi formula on 401 times to 1e-12: {maxabs(P_num - P_form) < 1e-12}")
print(f"evolved P at t = pi/W: {P_at:.8f}")
print(f"on resonance, a pi pulse (Omega t = pi): P = {P_pi:.8f}")
CHECK(maxabs(P_num - P_form) < 1e-12, "evolve = Rabi formula")
CHECK_CLOSE(W, 1.118034, 1e-6, "W = sqrt(1.25)")
CHECK_CLOSE(P_at, 0.8, 1e-12, "P_max = 0.8")
CHECK_CLOSE(tmax, 2.809926, 1e-6, "t = pi/W")
CHECK_CLOSE(P_pi, 1.0, 1e-12, "pi pulse inverts")
# independent route: the closed form of U(t) = cos(Wt/2) - i sin(Wt/2) n.sigma
nsig = (1.0 * qm.SIGMA_X + 0.5 * qm.SIGMA_Z) / W
U_closed = math.cos(W * 2.0 / 2) * np.eye(2) - 1j * math.sin(W * 2.0 / 2) * nsig
CHECK(maxabs(U_closed - qm.unitary_propagator(Hr, 2.0)) < 1e-14, "U(t) = cos(Wt/2) - i sin(Wt/2) n.sigma")
CHECK_CLOSE(abs(U_closed[1, 0] - (-1j * (1.0 / W) * math.sin(W))), 0, 1e-15, "<e|U|g> = -i (Omega/W) sin(Wt/2)")

example("7.20", "The chevron: P_max is a Lorentzian of width 2 Omega")
print("  Delta/Omega   P_max   1/(1 + (Delta/Omega)^2)   time average over 20 periods")
for d in (0.0, 0.5, 1.0, 2.0, 3.0):
    Wd = math.sqrt(1 + d * d)
    tt = np.arange(4000) * (20 * 2 * math.pi / Wd) / 4000
    Pt = qm.rabi_probability(tt, 1.0, d)
    pmax = Pt.max()
    avg = Pt.mean()
    print(f"  {d:11.1f}   {pmax:.4f}   {1 / (1 + d * d):23.4f}   {avg:.4f}")
    CHECK_CLOSE(pmax, 1 / (1 + d * d), 1e-6, "P_max Lorentzian")
    CHECK_CLOSE(avg, 0.5 / (1 + d * d), 1e-12, "time average = P_max/2")
print("  Omega   detuning where P_max = 1/2 (root finder)   FWHM")
for om in (0.5, 1.0, 2.0):
    half = optimize.brentq(lambda d: om**2 / (om**2 + d**2) - 0.5, 0, 10 * om, xtol=1e-14)
    print(f"  {om:5.1f}   {half:40.6f}   {2 * half:.6f}")
    CHECK_CLOSE(2 * half, 2 * om, 1e-12, "FWHM = 2 Omega")

example("7.21", "An avoided crossing, V = 0.3")
Vc = 0.3
eps = np.linspace(-2, 2, 4001)
Em, Ep = qm.two_level_energies(eps / 2, -eps / 2, Vc)
gap = Ep - Em
imin = int(np.argmin(gap))
num_gap = np.array([np.diff(np.linalg.eigvalsh(np.array([[e / 2, Vc], [Vc, -e / 2]])))[0] for e in eps])
print(f"avoided crossing, V = 0.3: minimum gap {gap.min():.6f} at eps = {eps[imin]:+.4f}; "
      f"gap at eps = +-2: {gap[0]:.6f}, {gap[-1]:.6f}")
print(f"closed form E+ - E- = eigvalsh gap on all 4001 points to 1e-12: {maxabs(gap - num_gap) < 1e-12}")
print(f"gap / |eps| at eps = 2: {gap[-1] / 2:.6f}")
CHECK_CLOSE(gap.min(), 2 * Vc, 1e-12, "minimum gap = 2|V|")
CHECK(abs(eps[imin]) < 1e-12, "minimum at eps = 0")
CHECK(maxabs(gap - num_gap) < 1e-12, "closed form = numerical gap")
CHECK_CLOSE(gap[-1], math.sqrt(4 + 4 * 0.09), 1e-12, "gap at eps = 2 = sqrt(4 + 4 V^2)")
CHECK(gap[-1] / 2 - 1 < 0.05, "within 5% of the diabatic |eps|")

example("7.22", "The lower eigenstate changes character")
print("   eps     weight on |2>  (eigh)   (1 + eps/sqrt(eps^2 + 4V^2))/2   mixing angle theta (deg)")
for e in (-2.0, -0.6, 0.0, 0.6, 2.0):
    w_, v_ = qm.eigenstates(np.array([[e / 2, Vc], [Vc, -e / 2]]))
    weight = abs(v_[1, 0]) ** 2
    formula = (1 + e / math.sqrt(e * e + 4 * Vc * Vc)) / 2
    th = math.degrees(math.atan2(2 * Vc, e))
    print(f"  {e:+5.1f}   {weight:22.6f}   {formula:31.6f}   {th:24.2f}")
    CHECK_CLOSE(weight, formula, 1e-12, "weight formula")
    CHECK_CLOSE(weight, math.cos(math.radians(th) / 2) ** 2, 1e-12, "weight = cos^2(theta/2)")

example("7.23", "Crossings need a symmetry: the non-crossing rule")
rng = np.random.default_rng(3)


def rsym(n):
    m = rng.normal(size=(n, n))
    return (m + m.T) / 2


A1, B1, A2, B2 = rsym(2), rsym(2), rsym(2), rsym(2)
Cc = np.zeros((4, 4))
Xc = rng.normal(size=(2, 2))
Cc[:2, 2:] = Xc
Cc[2:, :2] = Xc.T


def Hfam(lmb, cpl):
    return linalg.block_diag(A1 + lmb * B1, A2 + lmb * B2) + cpl * Cc


crossings = []
for i in range(2):
    for j in range(2):
        def fdiff(lmb, i=i, j=j):
            return np.linalg.eigvalsh(A1 + lmb * B1)[i] - np.linalg.eigvalsh(A2 + lmb * B2)[j]
        lam_grid = np.linspace(-3, 3, 601)
        dd = np.array([fdiff(l_) for l_ in lam_grid])
        for s in np.where(np.sign(dd[:-1]) != np.sign(dd[1:]))[0]:
            r = optimize.brentq(fdiff, lam_grid[s], lam_grid[s + 1], xtol=1e-14)
            a = np.zeros(4)
            a[:2] = np.linalg.eigh(A1 + r * B1)[1][:, i]
            b = np.zeros(4)
            b[2:] = np.linalg.eigh(A2 + r * B2)[1][:, j]
            crossings.append((r, abs(fdiff(r)), abs(a @ Cc @ b)))
crossings.sort()
print(f"two uncoupled 2x2 blocks, H(lambda) = A + lambda B, lambda in [-3, 3]: {len(crossings)} true crossings")
for r, g0, vab in crossings:
    gaps0 = np.diff(np.linalg.eigvalsh(Hfam(r, 0.0)))
    k = int(np.argmin(gaps0))
    print(f"  lambda = {r:+.7f}: gap < 1e-12: {gaps0[k] < 1e-12}")
    CHECK(gaps0[k] < 1e-12, "exact crossing between blocks")
    for cpl in (0.01, 0.04):
        res = optimize.minimize_scalar(lambda l_: np.diff(np.linalg.eigvalsh(Hfam(l_, cpl)))[k],
                                       bounds=(r - 0.3, r + 0.3), method="bounded", options={"xatol": 1e-10})
        pred = 2 * cpl * vab
        print(f"    coupled, c = {cpl:.2f}: minimum gap {res.fun:.6f}   2c|<a|C|b>| = {pred:.6f}")
        CHECK(abs(res.fun / pred - 1) < 1e-3, "minimum gap = 2|coupling| to 0.1%")
CHECK(len(crossings) == 2, "two crossings in the window")
gc = np.linalg.eigvalsh(np.array([[0, 0.3j], [-0.3j, 0]]))

example("7.24", "Eigenvectors are rays: an arbitrary phase changes nothing physical")
v1 = linalg.eigh(H6)[1]
w_e, v_e = np.linalg.eig(H6)
v_e = v_e[:, np.argsort(w_e.real)]
v_rot = v1 * np.exp(1j * np.array([0.0, 0.5, 1.0, 1.5, 2.0, 2.5]))
res_rot = maxabs(H6 @ v_rot - v_rot * E6)
print(f"columns multiplied by e^(i k/2), k = 0..5: still eigenvectors (max |Hv - Ev| < 1e-13: {res_rot < 1e-13})")
print(f"  but max |v_rot - v| = {maxabs(v_rot - v1):.6f}  (= |1 - e^(2.5i)| times the largest entry of column 6)")
ov = np.abs(np.sum(v1.conj() * v_e, axis=0))
proj = lambda vv: np.einsum("ik,jk->kij", vv, vv.conj())   # noqa: E731
print(f"scipy eigh vs numpy eig: |<v_eigh|v_eig>| = 1 for every column to 1e-12: {maxabs(ov - 1) < 1e-12}")
print(f"projectors |v><v| agree to 1e-12 (gauge invariant): {maxabs(proj(v1) - proj(v_e)) < 1e-12}")
CHECK(res_rot < 1e-13, "phased columns are eigenvectors")
CHECK_CLOSE(maxabs(v_rot - v1), abs(1 - np.exp(2.5j)) * maxabs(v1[:, 5]), 1e-12,
            "raw difference set by the phase of column 6 (the largest)")
CHECK(maxabs(ov - 1) < 1e-12, "same rays")
CHECK(maxabs(proj(v1) - proj(v_e)) < 1e-12, "same projectors")
CHECK(maxabs(proj(v1) - proj(v_rot)) < 1e-13, "phases drop out of projectors")

example("7.25", "Fixing the gauge")
f1 = qm.fix_eigenvector_gauge(v1)
f2 = qm.fix_eigenvector_gauge(v_e)
f3 = qm.fix_eigenvector_gauge(v_rot)
piv = np.argmax(np.abs(f1), axis=0)
pivvals = f1[piv, np.arange(6)]
print(f"after fix_eigenvector_gauge: eigh = eig to 1e-12: {maxabs(f1 - f2) < 1e-12};  "
      f"eigh = phased copy to 1e-12: {maxabs(f1 - f3) < 1e-12}")
print("largest component of each column:", " ".join(f"{z.real:.4f}" for z in pivvals),
      f" (all real: {maxabs(pivvals.imag) < 1e-15})")
s1 = qm.fix_eigenvector_gauge(np.linalg.eigh(qm.SIGMA_X)[1])
s2 = qm.fix_eigenvector_gauge(np.linalg.eig(qm.SIGMA_X)[1][:, np.argsort(np.linalg.eig(qm.SIGMA_X)[0].real)])
print(f"sigma_x (tie broken toward the first component): "
      f"({s1[0,0].real:.4f}, {s1[1,0].real:+.4f}), ({s1[0,1].real:.4f}, {s1[1,1].real:+.4f}); eigh = eig: {maxabs(s1 - s2) < 1e-12}")
CHECK(maxabs(f1 - f2) < 1e-12, "gauge-fixed eigh = eig")
CHECK(maxabs(f1 - f3) < 1e-12, "gauge-fixed phased copy = original")
CHECK(maxabs(pivvals.imag) < 1e-15 and np.all(pivvals.real > 0), "pivot real positive")
CHECK(np.allclose(s1, np.array([[1, 1], [-1, 1]]) / math.sqrt(2), atol=1e-15), "sigma_x gauge-fixed vectors")
CHECK(maxabs(s1 - s2) < 1e-12, "sigma_x: eigh = eig after gauge fixing")

example("7.26", "A degenerate eigenvalue: only the projector is defined")
Q, _ = np.linalg.qr(qm.random_hermitian(6, seed=0))
Hd = Q @ np.diag([1.0, 1.0, 2.0, 3.0, 4.0, 5.0]) @ qm.dagger(Q)
wd, vd = np.linalg.eigh(Hd)
block = vd[:, :2]
mix = np.array([[math.cos(0.4), -math.sin(0.4)], [math.sin(0.4), math.cos(0.4)]]) @ np.diag([1, np.exp(0.3j)])
block2 = block @ mix
res2 = maxabs(Hd @ block2 - block2)
gf1, gf2 = qm.fix_eigenvector_gauge(block), qm.fix_eigenvector_gauge(block2)
Pblk1, Pblk2 = block @ qm.dagger(block), block2 @ qm.dagger(block2)
print(f"eigenvalues: {' '.join(f'{x:.6f}' for x in wd)}")
print(f"a rotated basis of the E = 1 eigenspace: still eigenvectors (max |Hv - v| < 1e-13: {res2 < 1e-13})")
print(f"  gauge-fixed columns differ from eigh's by more than 0.1: {maxabs(gf1 - gf2) > 0.1}")
print(f"  projector onto the eigenspace agrees to 1e-13: {maxabs(Pblk1 - Pblk2) < 1e-13};  "
      f"its trace = {np.trace(Pblk1).real:.6f}")
CHECK(np.allclose(wd, [1, 1, 2, 3, 4, 5], atol=1e-13), "spectrum 1,1,2,3,4,5")
CHECK(res2 < 1e-13, "rotated basis spans the eigenspace")
CHECK(maxabs(gf1 - gf2) > 0.1, "gauge fixing cannot undo a rotation")
CHECK(maxabs(Pblk1 - Pblk2) < 1e-13, "eigenspace projector is basis independent")
CHECK_CLOSE(np.trace(Pblk1).real, 2.0, 1e-13, "projector trace = degeneracy")
Ptrue = Q[:, :2] @ qm.dagger(Q[:, :2])
CHECK(maxabs(Pblk1 - Ptrue) < 1e-12, "projector equals the constructed one")

# =============================================================================
print("\n--- Exercise answers")
# Ex 7.2: normalize (1+i, 2, -i): norm^2 7
w7 = np.array([1 + 1j, 2, -1j])
pr7 = np.abs(w7) ** 2 / np.vdot(w7, w7).real
print(f"Ex 7.2: |w|^2 = {np.vdot(w7, w7).real:.0f}; probabilities {pr7[0]:.6f} {pr7[1]:.6f} {pr7[2]:.6f}")
CHECK(np.allclose(pr7, [2 / 7, 4 / 7, 1 / 7], atol=1e-15), "Ex 7.2 probabilities 2/7 4/7 1/7")
# Ex 7.3: (1, e^{i alpha}, 0)/sqrt2 in |+> = (1,1,0)/sqrt2: (1 + cos alpha)/2
for al in (0.0, math.pi / 2, math.pi):
    st = np.array([1, np.exp(1j * al), 0]) / math.sqrt(2)
    pp = abs(np.vdot(np.array([1, 1, 0]) / math.sqrt(2), st)) ** 2
    CHECK_CLOSE(pp, (1 + math.cos(al)) / 2, 1e-15, "Ex 7.3 (1 + cos alpha)/2")
print("Ex 7.3: P(+) = (1 + cos alpha)/2 at alpha = 0, pi/2, pi: 1, 0.5, 0")
# Ex 7.6: sigma_y in the |+-> basis is -sigma_y
sy_new = S @ qm.SIGMA_Y @ qm.dagger(S)
print(f"Ex 7.6: S sigma_y S^dagger = -sigma_y: {maxabs(sy_new + qm.SIGMA_Y) < 1e-15}")
CHECK(maxabs(sy_new + qm.SIGMA_Y) < 1e-15, "Ex 7.6")
# Ex 7.7: sigma_x sigma_z = -i sigma_y, not Hermitian
prod = qm.SIGMA_X @ qm.SIGMA_Z
CHECK(maxabs(prod - (-1j) * qm.SIGMA_Y) < 1e-15, "Ex 7.7 sigma_x sigma_z = -i sigma_y")
CHECK(maxabs(prod - qm.dagger(prod)) > 1, "Ex 7.7 not Hermitian")
print("Ex 7.7: sigma_x sigma_z = -i sigma_y, anti-Hermitian")
# Ex 7.8: i[A, B] Hermitian for Hermitian A, B
Bh = qm.random_hermitian(6, seed=8)
icomm = 1j * qm.commutator(H6, Bh)
CHECK(maxabs(icomm - qm.dagger(icomm)) < 1e-13, "Ex 7.8 i[A,B] Hermitian")
CHECK(maxabs(np.linalg.eigvals(qm.commutator(H6, Bh)).real) < 1e-12, "Ex 7.8 [A,B] has imaginary eigenvalues")
print("Ex 7.8: i[H, B] is Hermitian; [H, B] has purely imaginary eigenvalues")
# Ex 7.9: probability of lowest level in u, and Delta H
print(f"Ex 7.9: P(E_1) = {pn[0]:.4f}, Delta H = {spread:.6f}, sqrt(sum E^2 P - <H>^2) = "
      f"{math.sqrt(np.sum(E6**2 * pn) - mean_spec**2):.6f}")
CHECK_CLOSE(spread, math.sqrt(np.sum(E6**2 * pn) - mean_spec**2), 1e-12, "Ex 7.9 Delta H two ways")
# Ex 7.10: trace and determinant
print(f"Ex 7.10: Tr H = {np.trace(H6).real:+.6f} = sum E_n {E6.sum():+.6f};  det H = {np.linalg.det(H6).real:+.6f} = prod E_n {np.prod(E6):+.6f}")
CHECK_CLOSE(np.trace(H6).real, E6.sum(), 1e-13, "Ex 7.10 trace")
CHECK_CLOSE(np.linalg.det(H6).real, np.prod(E6), 1e-12, "Ex 7.10 determinant")
# Ex 7.11: sqrt(sigma_x) = (1/2)[[1+i, 1-i],[1-i, 1+i]]
sq = np.outer(plus, plus) + 1j * np.outer(minus, minus)
want_sq = 0.5 * np.array([[1 + 1j, 1 - 1j], [1 - 1j, 1 + 1j]])
CHECK(maxabs(sq - want_sq) < 1e-15, "Ex 7.11 sqrt(sigma_x) matrix")
CHECK(maxabs(sq @ sq - qm.SIGMA_X) < 1e-15, "Ex 7.11 squares to sigma_x")
CHECK(maxabs(qm.dagger(sq) @ sq - np.eye(2)) < 1e-15, "Ex 7.11 unitary")
print("Ex 7.11: sqrt(sigma_x) = (1/2)[[1+i, 1-i], [1-i, 1+i]], squares to sigma_x, unitary")
# Ex 7.12: e^{sigma_x} = cosh 1 + sinh 1 sigma_x
ex = linalg.expm(qm.SIGMA_X)
print(f"Ex 7.12: e^sigma_x = [[{ex[0,0].real:.7f}, {ex[0,1].real:.7f}], ...];  elementwise gives [[1, {math.e:.7f}], ...]")
CHECK_CLOSE(ex[0, 0].real, math.cosh(1), 1e-14, "Ex 7.12 cosh 1")
CHECK_CLOSE(ex[0, 1].real, math.sinh(1), 1e-14, "Ex 7.12 sinh 1")
# Ex 7.13: det U and a complex eigenvalue
Hc = np.diag([1.0, 2.0 - 0.1j])
Uc = linalg.expm(-1j * Hc * 3.0)
print(f"Ex 7.13: H = diag(1, 2 - 0.1i), t = 3: |psi|^2 of the second state = {abs(Uc[1,1])**2:.6f} = e^(-0.6)")
CHECK_CLOSE(abs(Uc[1, 1]) ** 2, math.exp(-0.6), 1e-14, "Ex 7.13 decay e^{2 Im E t}")
# Ex 7.15: Euler growth factor of the fastest-growing component (largest |E_n|)
kmax = int(np.argmax(np.abs(E6)))
fac = (1 + (E6[kmax] * dt) ** 2) ** (nsteps / 2)
print(f"Ex 7.15: largest |E_n| is E_{kmax + 1} = {E6[kmax]:.4f}; |1 - i E dt|^400 = {fac:.1f}; "
      f"|<1|e_1>|^2 = {cn[kmax]:.6f}")
CHECK(kmax == 0, "Ex 7.15 the lowest level has the largest |E|")
CHECK_CLOSE(fac, math.exp(200 * math.log1p((E6[kmax] * dt) ** 2)), 1e-12, "Ex 7.15 growth factor")
CHECK(1100 < fac < 1120, "Ex 7.15 about 1110")
CHECK_CLOSE(cn[kmax] * fac**2, 1.771e5, 5e-4, "Ex 7.15 contribution 1.771e5")
CHECK(cn[kmax] * fac**2 < euler_norm2_closed * 1.01 and cn[kmax] * fac**2 > 0.9 * euler_norm2_closed,
      "Ex 7.15 the norm growth is dominated by that component")
# Ex 7.16: Crank-Nicolson (Cayley) is unitary
cay = np.linalg.solve(I6 + 0.5j * dt * H6, I6 - 0.5j * dt * H6)
cn_state = psi6.copy()
for _ in range(nsteps):
    cn_state = cay @ cn_state
print(f"Ex 7.16: Cayley step unitary to 1e-13: {maxabs(qm.dagger(cay) @ cay - I6) < 1e-13};  "
      f"after 400 steps |psi_CN - psi_exact| = {np.linalg.norm(cn_state - direct):.4f}")
CHECK(maxabs(qm.dagger(cay) @ cay - I6) < 1e-13, "Ex 7.16 Cayley unitary")
CHECK(abs(np.linalg.norm(cn_state) - 1) < 1e-12, "Ex 7.16 CN norm conserved")
CHECK(0.001 < np.linalg.norm(cn_state - direct) < 0.1, "Ex 7.16 CN has a phase error")
# Ex 7.17: Delta = Omega = 1
tm = math.pi / math.sqrt(2)
pm = qm.rabi_probability(tm, 1.0, 1.0)
tg = np.linspace(0, 6, 600001)
pg = qm.rabi_probability(tg, 1.0, 1.0)
print(f"Ex 7.17: P_max = {pm:.6f} at t = pi/sqrt2 = {tm:.6f}; grid search: {pg.max():.6f} at {tg[np.argmax(pg)]:.5f}")
CHECK_CLOSE(pm, 0.5, 1e-15, "Ex 7.17 P_max = 0.5")
CHECK_CLOSE(tm, 2.221441, 1e-6, "Ex 7.17 t = 2.221441")
CHECK(abs(tg[np.argmax(pg)] - tm) < 1e-5, "Ex 7.17 grid search agrees")
# Ex 7.18: SI pi pulse
Om = 2 * math.pi * 1e6
H_si = qm.rabi_hamiltonian(Om, 0.0, hbar=qm.HBAR)
tpi = math.pi / Om
P_si = abs(qm.evolve(H_si, g, tpi, hbar=qm.HBAR)[1]) ** 2
print(f"Ex 7.18: Omega/2pi = 1 MHz: t_pi = {tpi * 1e6:.3f} us, evolved in SI P = {P_si:.8f}")
CHECK_CLOSE(tpi * 1e6, 0.5, 1e-15, "Ex 7.18 0.500 us")
CHECK_CLOSE(P_si, 1.0, 1e-12, "Ex 7.18 full inversion in SI")
# Ex 7.19: pi/2 pulse gives (|g> - i|e>)/sqrt2
half_pulse = qm.evolve(Hres, g, math.pi / 2)
print(f"Ex 7.19: pi/2 pulse: amplitudes {cfmt(half_pulse[0])}, {cfmt(half_pulse[1])}")
CHECK(maxabs(half_pulse - np.array([1, -1j]) / math.sqrt(2)) < 1e-14, "Ex 7.19 (|g> - i|e>)/sqrt2")
# Ex 7.20: 2 pi pulse gives -|g>
full_turn = qm.evolve(Hres, g, 2 * math.pi)
print(f"Ex 7.20: 2 pi pulse: amplitudes {cfmt(full_turn[0])}, {cfmt(full_turn[1])}")
CHECK(maxabs(full_turn - np.array([-1, 0])) < 1e-14, "Ex 7.20 2 pi pulse gives -|g>")
# Ex 7.21: eps = 2V weight
e_ = 2 * Vc
wv = abs(qm.eigenstates(np.array([[e_ / 2, Vc], [Vc, -e_ / 2]]))[1][1, 0]) ** 2
print(f"Ex 7.21: eps = 2V: weight of the lower state on |2> = {wv:.6f} = (1 + 1/sqrt2)/2 = {(1 + 1 / math.sqrt(2)) / 2:.6f}")
CHECK_CLOSE(wv, (1 + 1 / math.sqrt(2)) / 2, 1e-12, "Ex 7.21 0.853553")
CHECK_CLOSE(wv, 0.853553, 1e-6, "Ex 7.21 quoted value")
# Ex 7.22: complex coupling V = 0.3i gives the same gap
Emc, Epc = qm.two_level_energies(eps / 2, -eps / 2, 0.3j)
print(f"Ex 7.22: V = 0.3i: minimum gap {np.min(Epc - Emc):.6f}")
CHECK_CLOSE(np.min(Epc - Emc), 0.6, 1e-12, "Ex 7.22 complex coupling")
CHECK(maxabs((Epc - Emc) - gap) < 1e-15, "Ex 7.22 same gap everywhere")
CHECK_CLOSE(gc[1] - gc[0], 0.6, 1e-15, "Ex 7.22 eigvalsh of [[0, 0.3i], [-0.3i, 0]]")
# Ex 7.23: far from the crossing, gap - |eps| ~ 2 V^2/|eps|
em10, ep10 = qm.two_level_energies(5.0, -5.0, Vc)
gap10 = float(ep10 - em10)
print(f"Ex 7.23: eps = 10: gap - 10 = {gap10 - 10:.6f}, 2V^2/eps = {2 * Vc**2 / 10:.6f}")
CHECK_CLOSE(gap10 - 10, 2 * Vc**2 / 10, 1e-4, "Ex 7.23 2V^2/eps")
# Ex 7.25: first-component gauge fails for a zero first component
zv = np.array([0.0, 0.6, 0.8j])
fz = qm.fix_eigenvector_gauge(zv[:, None])[:, 0]
print(f"Ex 7.25: (0, 0.6, 0.8i) gauge-fixed: ({fz[0].real:.1f}, {cfmt(fz[1])}, {cfmt(fz[2])})")
CHECK(maxabs(fz - np.array([0, -0.6j, 0.8])) < 1e-15, "Ex 7.25 pivot on the largest component")

sys.exit(book_finish(7))
